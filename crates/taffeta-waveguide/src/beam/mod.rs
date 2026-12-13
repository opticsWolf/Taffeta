//! Exact polygon beam tracing for planar waveguides.
//!
//! # Why planar waveguides make beam tracing exact
//!
//! Every surface built by [`SlabBuilder`](crate::SlabBuilder),
//! [`CascadeBuilder`](crate::CascadeBuilder) and
//! [`FacetArrayBuilder`](crate::FacetArrayBuilder) is a
//! [`Conic::plane`](taffeta_core::geometry::Conic::plane), and every grating
//! is a [`LinearGrating`](taffeta_core::phase::LinearGrating). Under planar
//! reflection, refraction, total internal reflection and linear diffraction, a
//! plane wave (one field angle and one wavelength) remains a plane wave at
//! every event. The light of one field is therefore a finite collection of
//! **beams**, each carrying a single unit direction, a planar polygon
//! cross-section, a power (and, in polarized mode, a complex 3-vector field),
//! and a re-weightable path signature. Nothing is sampled, so there is no Monte
//! Carlo noise.
//!
//! # Visibility rule
//!
//! A beam leaving surface `from` with world polygon `P` and unit direction `d`
//! is projected into a cross-section plane `(U, V)` normal to `d`. Because
//! every surface is planar, the travel distance `t_s(u, v)` from the beam's
//! departure plane to surface `s` is **affine** over `(u, v)`. Consequently:
//! - the forward half-space `{t_s >= 0}` is a half-plane;
//! - the region where surface `o` is nearer than surface `s`, `{t_o < t_s}`,
//!   is also a half-plane.
//!
//! The exact first-hit region of surface `s` is
//! `proj(aperture_s) ∩ P_uv ∩ {t_s >= 0} \ ⋃_{o ≠ s} (cand_o ∩ {t_o < t_s})`,
//! with ties (`t_o == t_s`) broken in favour of the lower surface id to match
//! [`Scene::nearest`](crate::Scene::nearest).
//!
//! Self-intersection is prevented by surface identity: every surface in a
//! planar scene has [`Rehit::Never`] (a straight beam
//! leaving a plane cannot meet that same plane again), so `from` is excluded
//! from the candidate set and `t_s >= 0` is exact even when an adjacent
//! surface touches `from` along a seam.
//!
//! For parallel-face grating slabs with no internal tilted mirrors, an
//! automatic 2-D translate-and-clip fast path (controlled by
//! [`BeamConfig::use_slab_fast_path`]) shifts each guided footprint directly in
//! plate `(x, y)` coordinates and clips against the face outline and regions,
//! matching the general 3-D visibility path to machine precision.
//!
//! # Probe-ray rule
//!
//! Each visible piece on surface `s` is lifted onto `s`'s local `(x, y)` plane
//! and split further by any [`Regional`](crate::Regional) footprints reported
//! by [`Interaction::regions`](taffeta_core::Interaction::regions). Because
//! every ray inside a beam meets `s` at the exact same angle of incidence, the
//! surface's interaction is evaluated **once per region piece** using a single
//! probe hit at an interior point of the piece (the centroid for convex
//! pieces, or the midpoint of the widest horizontal scanline interval for
//! non-convex or holed pieces), calling
//! [`Interaction::interact`](taffeta_core::Interaction::interact) with the
//! exact [`Context`] the ray tracer builds.
//!
//! # The one approximation
//!
//! Rectangular and polygonal apertures are represented **exactly**. Curved
//! apertures (`Circular`, `Elliptical`, `Annular`) are approximated by
//! equal-area regular `n`-gons whose vertex count `n` is chosen from the
//! radius (`512 <= n <= 2048`) and whose circumradius is compensated by
//! `sqrt((2π/n) / sin(2π/n))`. That keeps the relative area error below
//! `1e-12` (well below `1e-9`) and the maximum radial sagitta deviation
//! `R · (π/n)² / 6` below `~1 µm` for millimetre-scale optics.

mod aperture;
pub mod eyebox;
mod poly;
mod visibility;

use core::cmp::Ordering;

use taffeta_core::fresnel::Index;
use taffeta_core::interaction::{Branch, BranchKind, Context};
use taffeta_core::polarization::{BeamFrame, ComplexField, JonesVector, Stokes, branch_amplitudes};
use taffeta_core::snell::Side;
use taffeta_core::{Hit, Vec3};

use crate::beam::poly::{MIN_AREA, Poly2};
use crate::beam::visibility::{PlanarSurface, SlabFastPath, cross_section_basis, polygon_plane, propagate_beam};
use crate::error::{Error, Result};
use crate::scene::{Rehit, Scene, SurfaceRole};
use crate::source::SourceGrid;

/// One interaction event class `(surface_id, region_index, branch_kind)` in a
/// re-weightable [`PathSignature`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EventKey {
    /// Surface id in the scene.
    pub surface: usize,
    /// Index into the surface's [`Regional`](crate::Regional) footprints, or
    /// `None` for the default interaction (or a non-regional surface).
    pub region: Option<usize>,
    /// Branch kind taken at this event.
    pub kind: BranchKind,
}

impl EventKey {
    /// Deterministic ordering key for keeping [`PathSignature::exponents`]
    /// sorted without requiring `Ord` on `BranchKind`.
    fn sort_tuple(&self) -> (usize, usize, u8, i32, u8) {
        let region_key = self.region.map_or(0, |r| r + 1);
        let (tag, order, side) = match self.kind {
            BranchKind::Refracted => (0, 0, 0),
            BranchKind::Reflected => (1, 0, 0),
            BranchKind::TotalInternalReflection => (2, 0, 0),
            BranchKind::Transmitted => (3, 0, 0),
            BranchKind::Diffracted { order, side } => (4, order, usize::from(side == Side::Reflect) as u8),
        };
        (self.surface, region_key, tag, order, side)
    }

    fn cmp_key(&self, other: &Self) -> Ordering {
        self.sort_tuple().cmp(&other.sort_tuple())
    }
}

/// Re-weightable path signature: a sparse exponent vector over
/// `(surface, region, branch_kind)` together with the geometric area-split
/// factor along the path.
///
/// In scalar mode, when each `(surface, region, branch_kind)` has a single
/// branch weight `w(event)` (for example, a grating plate at a fixed guided
/// angle), the realized power of a beam is:
///
/// ```text
/// power = input_power * area_factor * Π_{(event, count)} w(event)^count
/// ```
///
/// This is the hook for re-weighting detector beams under new coupler
/// efficiencies without retracing the geometry.
#[derive(Debug, Clone, PartialEq)]
pub struct PathSignature {
    /// Sparse `(event, count)` exponent vector, sorted by [`EventKey`].
    pub exponents: Vec<(EventKey, u32)>,
    /// Product of geometric area fractions across all aperture and region
    /// splits along this path (independent of interaction efficiencies).
    pub area_factor: f64,
}

impl Default for PathSignature {
    fn default() -> Self {
        Self::new()
    }
}

impl PathSignature {
    /// Empty launch signature with `area_factor = 1.0`.
    #[must_use]
    pub fn new() -> Self {
        Self {
            exponents: Vec::new(),
            area_factor: 1.0,
        }
    }

    /// Multiplies [`Self::area_factor`] by a geometric split fraction.
    pub fn record_area_fraction(&mut self, fraction: f64) {
        self.area_factor *= fraction;
    }

    /// Increments the exponent count for `key`.
    pub fn record_branch(&mut self, key: EventKey) {
        match self.exponents.binary_search_by(|(k, _)| k.cmp_key(&key)) {
            Ok(idx) => self.exponents[idx].1 += 1,
            Err(idx) => self.exponents.insert(idx, (key, 1)),
        }
    }

    /// Reconstructs the beam's scalar power from `input_power`,
    /// [`Self::area_factor`], and a lookup giving the branch weight of each
    /// [`EventKey`].
    #[must_use]
    pub fn evaluate_power(&self, input_power: f64, mut weight_of: impl FnMut(&EventKey) -> f64) -> f64 {
        let mut power = input_power * self.area_factor;
        for (key, count) in &self.exponents {
            let w = weight_of(key);
            #[allow(clippy::cast_possible_wrap)]
            let exp = *count as i32;
            power *= w.powi(exp);
        }
        power
    }
}

/// Initial polarization state of a [`BeamLaunch`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum LaunchPolarization {
    /// A Jones vector written in the `(ŝ, p̂_in)` pair of the **first** surface
    /// each launched piece meets, matching
    /// [`Tracer::trace_one_polarized`](crate::Tracer::trace_one_polarized).
    Jones(JonesVector),
    /// A complex 3-vector field already written in world coordinates, matching
    /// [`Tracer::trace_one_polarized_field`](crate::Tracer::trace_one_polarized_field).
    Field(ComplexField),
}

/// Polarization state carried along a propagating [`Beam`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BeamPolarization {
    /// The complex 3-vector electric field in world coordinates (`|E|² = power`),
    /// or `None` while still carrying an unresolved launch [`JonesVector`].
    pub field: Option<ComplexField>,
    /// Unresolved launch Jones vector, converted to a world field at the first
    /// surface hit.
    pub pending_jones: Option<JonesVector>,
    /// Readout pair carried along the beam through folds.
    pub beam_frame: Option<BeamFrame>,
}

/// One plane-wave beam in flight.
#[derive(Debug, Clone, PartialEq)]
pub struct Beam {
    /// Outer boundary vertices in **world** coordinates, coplanar, convex or
    /// non-convex, on the surface the beam leaves or on the launch plane.
    pub polygon: Vec<Vec3>,
    /// Optional hole contours in **world** coordinates (for annular or
    /// obscured beams).
    pub holes: Vec<Vec<Vec3>>,
    /// Unit propagation direction in world coordinates.
    pub direction: Vec3,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Total optical power carried by the beam.
    pub power: f64,
    /// Polarization state when tracing in polarized mode.
    pub polarization: Option<BeamPolarization>,
    /// Number of interactions behind this beam.
    pub depth: u32,
    /// Number of total internal reflections behind this beam.
    pub tir_count: u32,
    /// Surface id the beam just left, or `None` at launch.
    pub from: Option<usize>,
    /// Re-weightable path signature of `(surface, region, branch_kind)` counts.
    pub signature: PathSignature,
}

impl Beam {
    /// Exact cross-section area normal to [`Self::direction`], in mm².
    #[must_use]
    pub fn cross_section_area(&self) -> f64 {
        if self.polygon.len() < 3 {
            return 0.0;
        }
        let p0 = self.polygon[0];
        let (u, v) = cross_section_basis(&self.direction);
        let outer: Vec<[f64; 2]> = self
            .polygon
            .iter()
            .map(|p| {
                let r = *p - p0;
                [r.dot(&u), r.dot(&v)]
            })
            .collect();
        let holes: Vec<Vec<[f64; 2]>> = self
            .holes
            .iter()
            .map(|h| {
                h.iter()
                    .map(|p| {
                        let r = *p - p0;
                        [r.dot(&u), r.dot(&v)]
                    })
                    .collect()
            })
            .collect();
        Poly2::with_holes(outer, holes).map_or(0.0, |p| p.area())
    }

    /// Power per unit cross-section area normal to [`Self::direction`].
    #[must_use]
    pub fn power_density(&self) -> f64 {
        let area = self.cross_section_area();
        if area > MIN_AREA { self.power / area } else { 0.0 }
    }
}

/// Limits and options for [`BeamTracer`].
#[derive(Debug, Clone, PartialEq)]
pub struct BeamConfig {
    /// Relative energy cutoff: children carrying less than
    /// `energy_cutoff * launch.power` are culled and booked into
    /// [`BeamResult::cutoff`].
    pub energy_cutoff: f64,
    /// Maximum number of interactions along one beam branch.
    pub max_depth: u32,
    /// Safety cap on the total surface–piece interactions of one
    /// [`BeamTracer::trace_field`] call; remaining beams go to `cutoff`.
    pub max_interactions: usize,
    /// Optional surface id of the eyebox detector.
    pub eyebox: Option<usize>,
    /// Whether to propagate the complex electric field and record Stokes
    /// vectors on detector beams.
    pub polarized: bool,
    /// Whether to use the 2-D translate-and-clip fast path automatically on
    /// parallel-face grating slabs with no internal tilted facets. Defaults to
    /// `true`; set to `false` to force the general 3-D visibility engine.
    pub use_slab_fast_path: bool,
}

impl Default for BeamConfig {
    fn default() -> Self {
        Self {
            energy_cutoff: 1e-12,
            max_depth: 64,
            max_interactions: 1_000_000,
            eyebox: None,
            polarized: false,
            use_slab_fast_path: true,
        }
    }
}

impl BeamConfig {
    /// Sets the relative energy cutoff.
    #[must_use]
    pub fn with_energy_cutoff(mut self, cutoff: f64) -> Self {
        self.energy_cutoff = cutoff;
        self
    }

    /// Sets the maximum interaction depth.
    #[must_use]
    pub fn with_max_depth(mut self, max_depth: u32) -> Self {
        self.max_depth = max_depth;
        self
    }

    /// Sets the maximum interaction count.
    #[must_use]
    pub fn with_max_interactions(mut self, max_interactions: usize) -> Self {
        self.max_interactions = max_interactions;
        self
    }

    /// Declares the eyebox detector surface id.
    #[must_use]
    pub fn with_eyebox(mut self, detector: usize) -> Self {
        self.eyebox = Some(detector);
        self
    }

    /// Enables or disables polarized tracing.
    #[must_use]
    pub fn with_polarized(mut self, polarized: bool) -> Self {
        self.polarized = polarized;
        self
    }

    /// Enables or disables the 2-D slab fast path for parallel-face plates.
    #[must_use]
    pub fn with_slab_fast_path(mut self, enabled: bool) -> Self {
        self.use_slab_fast_path = enabled;
        self
    }
}

/// A plane-wave launch for [`BeamTracer::trace_field`].
#[derive(Debug, Clone, PartialEq)]
pub struct BeamLaunch {
    /// Outer boundary of the launch aperture on the launch plane, in world mm.
    pub polygon: Vec<Vec3>,
    /// Optional hole contours on the launch plane, in world mm.
    pub holes: Vec<Vec<Vec3>>,
    /// Unit propagation direction in world coordinates.
    pub direction: Vec3,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Total optical power of the launched beam.
    pub power: f64,
    /// Optional polarization state for polarized tracing.
    pub polarization: Option<LaunchPolarization>,
}

impl BeamLaunch {
    /// Constructs a scalar plane-wave launch.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the polygon has fewer than 3 vertices,
    /// `direction` is zero or non-finite, `wavelength_nm` is not positive, or
    /// `power` is negative or non-finite.
    pub fn new(polygon: Vec<Vec3>, direction: Vec3, wavelength_nm: f64, power: f64) -> Result<Self> {
        if polygon.len() < 3 || !polygon.iter().all(|p| p.iter().all(|v| v.is_finite())) {
            return Err(Error::InvalidParameter(
                "launch polygon must have at least 3 finite vertices".into(),
            ));
        }
        let norm = direction.norm();
        if !(norm.is_finite() && norm > 1e-15) {
            return Err(Error::InvalidParameter(
                "launch direction must be a non-zero finite vector".into(),
            ));
        }
        crate::error::positive(wavelength_nm, "launch wavelength")?;
        crate::error::non_negative(power, "launch power")?;
        Ok(Self {
            polygon,
            holes: Vec::new(),
            direction: direction / norm,
            wavelength_nm,
            power,
            polarization: None,
        })
    }

    /// Attaches a launch [`JonesVector`], resolved in the first hit surface's
    /// `(ŝ, p̂_in)` pair.
    #[must_use]
    pub fn with_jones(mut self, state: JonesVector) -> Self {
        self.polarization = Some(LaunchPolarization::Jones(state));
        self
    }

    /// Attaches a world-frame [`ComplexField`], updating [`Self::power`] to
    /// `|field|²` to match
    /// [`Tracer::trace_one_polarized_field`](crate::Tracer::trace_one_polarized_field).
    #[must_use]
    pub fn with_field(mut self, field: ComplexField) -> Self {
        self.power = field_power(&field);
        self.polarization = Some(LaunchPolarization::Field(field));
        self
    }

    /// Builds a launch from one `(field, wavelength)` entry of a
    /// [`SourceGrid`].
    ///
    /// Uses the pupil grid's extent as the launch rectangle on the source's
    /// launch plane `(right, up)`. For a regular cell-centre grid produced by
    /// [`PupilGrid::square`](crate::PupilGrid::square), the cell half-step is
    /// restored so the polygon matches the exact `[-half_w, half_w] × [-half_h, half_h]`
    /// aperture at every grid density. The launch power is
    /// `grid.total_flux / (grid.n_fields() * grid.n_wavelengths())`, matching
    /// the sum of ray energies in `grid.rays()` for that `(field, wavelength)`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if `field` or `wavelength` is out of range,
    /// or if the pupil grid has zero spatial extent (e.g. a single point).
    pub fn from_source_grid(grid: &SourceGrid, field: usize, wavelength: usize) -> Result<Self> {
        let angles = grid.field_angles();
        let &(theta_x, theta_y) = angles
            .get(field)
            .ok_or_else(|| Error::InvalidParameter(format!("field index {field} out of range ({})", angles.len())))?;
        let &wavelength_nm = grid.wavelengths_nm.get(wavelength).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "wavelength index {wavelength} out of range ({})",
                grid.wavelengths_nm.len()
            ))
        })?;
        let (x0, x1, y0, y1) = pupil_extent(&grid.pupil.points)?;
        let right = grid.right();
        let up = grid.up;
        let direction = (grid.forward * (theta_x.cos() * theta_y.cos())
            + right * theta_x.sin()
            + up * (theta_y.sin() * theta_x.cos()))
        .normalize();
        let polygon = vec![
            grid.origin + right * x0 + up * y0,
            grid.origin + right * x1 + up * y0,
            grid.origin + right * x1 + up * y1,
            grid.origin + right * x0 + up * y1,
        ];
        #[allow(clippy::cast_precision_loss)]
        let power = grid.total_flux / (grid.n_fields() * grid.n_wavelengths()) as f64;
        Self::new(polygon, direction, wavelength_nm, power)
    }
}

/// One beam footprint recorded on a detector surface.
#[derive(Debug, Clone, PartialEq)]
pub struct DetectorBeam {
    /// Surface id of the detector in the scene.
    pub surface: usize,
    /// Outer boundary polygon in the detector surface's local `(x, y)` mm.
    pub polygon: Vec<[f64; 2]>,
    /// Optional hole contours in the detector surface's local `(x, y)` mm.
    pub holes: Vec<Vec<[f64; 2]>>,
    /// Optical power delivered by this beam footprint.
    pub power: f64,
    /// World-frame electric field removed at the detector in polarized mode.
    pub field: Option<ComplexField>,
    /// Stokes vector in the detector hit's `(ŝ, p̂_in)` pair in polarized mode.
    pub stokes: Option<Stokes>,
    /// Re-weightable path signature of `(surface, region, branch_kind)` counts.
    pub signature: PathSignature,
    /// Interaction depth when this beam reached the detector.
    pub depth: u32,
    /// Total internal reflections before arrival.
    pub tir_count: u32,
}

impl DetectorBeam {
    /// Exact area of the detector footprint (outer minus holes), in mm².
    #[must_use]
    pub fn area(&self) -> f64 {
        Poly2::with_holes(self.polygon.clone(), self.holes.clone()).map_or(0.0, |p| p.area())
    }
}

/// Result of tracing one plane-wave field with [`BeamTracer::trace_field`].
#[derive(Debug, Clone, Default, PartialEq)]
pub struct BeamResult {
    /// Total launched power.
    pub input: f64,
    /// Power removed at [`SurfaceRole::Detector`] surfaces.
    pub delivered: f64,
    /// Power removed at [`SurfaceRole::Optical`] surfaces.
    pub absorbed: f64,
    /// Power removed at [`SurfaceRole::Edge`] side walls.
    pub edge: f64,
    /// Power culled by `energy_cutoff`, `max_depth`, or `max_interactions`.
    pub cutoff: f64,
    /// Power that missed every surface and left the scene.
    pub escaped: f64,
    /// Every beam footprint delivered to a detector surface.
    pub detector_beams: Vec<DetectorBeam>,
    /// Scalar branch weights observed during the trace per [`EventKey`] (for
    /// re-weighting checks when each key has a single incidence angle).
    pub observed_weights: Vec<(EventKey, f64)>,
    /// Total beams popped and propagated from the work stack.
    pub beams_traced: usize,
    /// Number of geometric or branch splits that produced more than one piece
    /// or child beam.
    pub beams_split: usize,
    /// Number of beams culled by `energy_cutoff`, `max_depth`, or
    /// `max_interactions`.
    pub beams_culled: usize,
    /// Total surface–piece interactions evaluated.
    pub interactions: usize,
    /// Deepest interaction depth reached.
    pub max_depth: u32,
}

impl BeamResult {
    /// Sum of the five energy buckets: `delivered + absorbed + edge + cutoff + escaped`.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.delivered + self.absorbed + self.edge + self.cutoff + self.escaped
    }

    /// Unaccounted energy `input - accounted`; zero in exact arithmetic.
    #[must_use]
    pub fn imbalance(&self) -> f64 {
        self.input - self.accounted()
    }

    /// Whether the energy ledger closes within `tolerance` absolute energy.
    #[must_use]
    pub fn closes(&self, tolerance: f64) -> bool {
        self.imbalance().abs() <= tolerance
    }

    /// Looks up the scalar branch weight observed for `key`, if recorded.
    #[must_use]
    pub fn observed_weight(&self, key: &EventKey) -> Option<f64> {
        self.observed_weights
            .binary_search_by(|(k, _)| k.cmp_key(key))
            .ok()
            .map(|idx| self.observed_weights[idx].1)
    }

    /// Sum of [`DetectorBeam::stokes`] across all detector beams, or `None`
    /// for a scalar trace (or if no polarized detector beam arrived).
    #[must_use]
    pub fn stokes_total(&self) -> Option<Stokes> {
        let mut total = Stokes::default();
        let mut any = false;
        for beam in &self.detector_beams {
            if let Some(stokes) = beam.stokes {
                total.add(&stokes);
                any = true;
            }
        }
        any.then_some(total)
    }

    fn record_observed_weight(&mut self, key: EventKey, weight: f64) {
        if let Err(idx) = self.observed_weights.binary_search_by(|(k, _)| k.cmp_key(&key)) {
            self.observed_weights.insert(idx, (key, weight));
        }
    }
}

/// Exact polygon beam tracer over a planar [`Scene`].
#[derive(Debug)]
pub struct BeamTracer<'a> {
    scene: &'a Scene,
    config: &'a BeamConfig,
    planes: Vec<PlanarSurface>,
    slab_fast: Option<SlabFastPath>,
}

impl<'a> BeamTracer<'a> {
    /// Validates that every surface in `scene` is planar and precomputes its
    /// world-space plane and aperture polygons.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if any surface is curved (naming the first
    /// curved surface), or if [`BeamConfig::eyebox`] names a surface id outside
    /// `scene`.
    pub fn new(scene: &'a Scene, config: &'a BeamConfig) -> Result<Self> {
        for (id, scene_surface) in scene.surfaces().iter().enumerate() {
            if Rehit::of(&scene_surface.surface) != Rehit::Never {
                let label = scene_surface.name.as_deref().unwrap_or("<unnamed>");
                return Err(Error::InvalidParameter(format!(
                    "beam tracer requires planar surfaces only, but surface {id} ({label}) is curved"
                )));
            }
        }
        if let Some(eyebox) = config.eyebox
            && eyebox >= scene.len()
        {
            return Err(Error::InvalidParameter(format!(
                "eyebox detector id {eyebox} is outside scene of {} surfaces",
                scene.len()
            )));
        }
        let planes: Vec<PlanarSurface> = scene.surfaces().iter().map(|s| PlanarSurface::of(&s.surface)).collect();
        let slab_fast = if config.use_slab_fast_path {
            SlabFastPath::detect(scene, &planes)
        } else {
            None
        };
        Ok(Self {
            scene,
            config,
            planes,
            slab_fast,
        })
    }

    /// Whether the 2-D slab fast path is active for this scene and config.
    #[must_use]
    pub fn uses_slab_fast_path(&self) -> bool {
        self.slab_fast.is_some()
    }

    /// Traces a single plane-wave field launch through the planar scene.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a material returns a non-finite refractive
    /// index, or if polarized mode is enabled without a launch polarization.
    pub fn trace_field(&self, launch: &BeamLaunch) -> Result<BeamResult> {
        let cfg = self.config;
        let abs_cutoff = cfg.energy_cutoff * launch.power;

        let init_pol = if cfg.polarized {
            match launch.polarization {
                Some(LaunchPolarization::Jones(jones)) => Some(BeamPolarization {
                    field: None,
                    pending_jones: Some(jones),
                    beam_frame: None,
                }),
                Some(LaunchPolarization::Field(field)) => Some(BeamPolarization {
                    field: Some(field),
                    pending_jones: None,
                    beam_frame: None,
                }),
                None => {
                    return Err(Error::InvalidParameter(
                        "polarized beam trace requires BeamLaunch::polarization to be set".into(),
                    ));
                }
            }
        } else {
            None
        };

        let mut stack: Vec<Beam> = vec![Beam {
            polygon: launch.polygon.clone(),
            holes: launch.holes.clone(),
            direction: launch.direction,
            wavelength_nm: launch.wavelength_nm,
            power: launch.power,
            polarization: init_pol,
            depth: 0,
            tir_count: 0,
            from: None,
            signature: PathSignature::new(),
        }];

        let mut out = BeamResult {
            input: launch.power,
            ..BeamResult::default()
        };
        let mut branches: Vec<Branch> = Vec::with_capacity(8);

        while let Some(beam) = stack.pop() {
            if beam.power < abs_cutoff || beam.depth > cfg.max_depth || out.interactions >= cfg.max_interactions {
                out.cutoff += beam.power;
                out.beams_culled += 1;
                continue;
            }
            out.beams_traced += 1;

            let prop = self
                .slab_fast
                .as_ref()
                .and_then(|fast| {
                    fast.try_propagate(&self.planes, &beam.polygon, &beam.holes, beam.direction, beam.from)
                })
                .unwrap_or_else(|| {
                    propagate_beam(
                        self.scene,
                        &self.planes,
                        &beam.polygon,
                        &beam.holes,
                        beam.direction,
                        beam.from,
                    )
                });
            if prop.escaped_fraction > 0.0 {
                out.escaped += beam.power * prop.escaped_fraction;
            }
            if prop.edge_fraction > 0.0 {
                out.edge += beam.power * prop.edge_fraction;
            }
            if prop.pieces.len() > 1 {
                out.beams_split += prop.pieces.len() - 1;
            }

            for piece in prop.pieces {
                let piece_power = beam.power * piece.area_fraction;
                if piece_power <= 0.0 {
                    continue;
                }
                if out.interactions >= cfg.max_interactions {
                    out.cutoff += piece_power;
                    out.beams_culled += 1;
                    continue;
                }

                let id = piece.surface_id;
                let scene_surface = &self.scene.surfaces()[id];
                let surface = &scene_surface.surface;

                let Some([px, py]) = piece.local_poly.interior_point() else {
                    out.escaped += piece_power;
                    continue;
                };
                let local_dir = surface.frame.to_local_direction(beam.direction).normalize();
                let front_face = local_dir.z > 0.0;
                let local_normal = if front_face {
                    Vec3::new(0.0, 0.0, -1.0)
                } else {
                    Vec3::new(0.0, 0.0, 1.0)
                };
                let local_hit = Hit {
                    t: 0.0,
                    point: Vec3::new(px, py, 0.0),
                    normal: local_normal,
                    front_face,
                };
                let (n1, n2) = scene_surface.media(front_face, beam.wavelength_nm);
                check_indices(n1, n2)?;

                let coating = surface.interaction.coating().or(surface.coating.as_deref());
                let mut ctx = Context::new(local_dir, &local_hit, n1, n2, beam.wavelength_nm, coating);
                if cfg.polarized {
                    ctx = ctx.with_amplitudes();
                }

                branches.clear();
                surface.interaction.interact(&ctx, &mut branches);
                out.interactions += 1;
                out.max_depth = out.max_depth.max(beam.depth + 1);

                let mut piece_sig = beam.signature.clone();
                piece_sig.record_area_fraction(piece.area_fraction);

                let world_outer: Vec<Vec3> = piece
                    .local_poly
                    .outer
                    .iter()
                    .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                    .collect();
                let world_holes: Vec<Vec<Vec3>> = piece
                    .local_poly
                    .holes
                    .iter()
                    .map(|h| {
                        h.iter()
                            .map(|&[x, y]| surface.frame.to_global_point(Vec3::new(x, y, 0.0)))
                            .collect()
                    })
                    .collect();

                if cfg.polarized {
                    let global_normal = surface.frame.to_global_direction(local_normal).normalize();
                    let basis_in = taffeta_core::polarization::sp_basis_of_unit(&beam.direction, &global_normal);
                    let pol = beam.polarization.unwrap_or(BeamPolarization {
                        field: None,
                        pending_jones: None,
                        beam_frame: None,
                    });
                    let incident: ComplexField = if let Some(jones) = pol.pending_jones {
                        let scale = piece_power.max(0.0).sqrt();
                        let mut f = jones.to_field(&basis_in.0, &basis_in.1);
                        for z in f.iter_mut() {
                            *z *= scale;
                        }
                        f
                    } else {
                        let mut f = pol.field.unwrap_or_else(ComplexField::zeros);
                        let scale = piece.area_fraction.max(0.0).sqrt();
                        for z in f.iter_mut() {
                            *z *= scale;
                        }
                        f
                    };

                    let kind = surface.interaction.kind_at(&local_hit.point);
                    let mut carried = 0.0;
                    if branches.len() > 1 {
                        out.beams_split += branches.len() - 1;
                    }
                    for branch in &branches {
                        let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                        let amplitudes = branch_amplitudes(&ctx, branch, kind);
                        let pair_in = taffeta_core::polarization::turning_pair(&basis_in, &out_dir);
                        let p_leave = taffeta_core::polarization::p_out_of_unit(&pair_in.0, &out_dir, amplitudes.side);
                        let matrix = amplitudes.prt_diagonal_with(&pair_in, &p_leave);
                        let mut child_frame = pol.beam_frame.unwrap_or_else(|| BeamFrame::new(basis_in.0, basis_in.1));
                        child_frame.carry_through(&pair_in, &p_leave);
                        let child_field = matrix * incident;
                        let child_power = field_power(&child_field);
                        carried += child_power;

                        if child_power <= 0.0 {
                            continue;
                        }
                        if child_power < abs_cutoff || beam.depth + 1 > cfg.max_depth {
                            out.cutoff += child_power;
                            out.beams_culled += 1;
                            continue;
                        }
                        let mut sig = piece_sig.clone();
                        sig.record_branch(EventKey {
                            surface: id,
                            region: piece.region_index,
                            kind: branch.kind,
                        });
                        let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                        stack.push(Beam {
                            polygon: world_outer.clone(),
                            holes: world_holes.clone(),
                            direction: out_dir,
                            wavelength_nm: beam.wavelength_nm,
                            power: child_power,
                            polarization: Some(BeamPolarization {
                                field: Some(child_field),
                                pending_jones: None,
                                beam_frame: Some(child_frame),
                            }),
                            depth: beam.depth + 1,
                            tir_count: beam.tir_count + u32::from(is_tir),
                            from: Some(id),
                            signature: sig,
                        });
                    }

                    let removed = (piece_power - carried).max(0.0);
                    if removed > 0.0 {
                        match scene_surface.role {
                            SurfaceRole::Detector => {
                                let mut stokes = Stokes::from_field(&incident, &basis_in.0, &basis_in.1);
                                if piece_power > 0.0 && (removed - piece_power).abs() > 1e-15 * piece_power {
                                    let scale = removed / piece_power;
                                    stokes.s0 *= scale;
                                    stokes.s1 *= scale;
                                    stokes.s2 *= scale;
                                    stokes.s3 *= scale;
                                }
                                out.delivered += removed;
                                out.detector_beams.push(DetectorBeam {
                                    surface: id,
                                    polygon: piece.local_poly.outer,
                                    holes: piece.local_poly.holes,
                                    power: removed,
                                    field: Some(incident),
                                    stokes: Some(stokes),
                                    signature: piece_sig,
                                    depth: beam.depth,
                                    tir_count: beam.tir_count,
                                });
                            }
                            SurfaceRole::Optical => out.absorbed += removed,
                            SurfaceRole::Edge => out.edge += removed,
                        }
                    }
                } else {
                    let mut carried = 0.0;
                    if branches.len() > 1 {
                        out.beams_split += branches.len() - 1;
                    }
                    for branch in &branches {
                        let key = EventKey {
                            surface: id,
                            region: piece.region_index,
                            kind: branch.kind,
                        };
                        out.record_observed_weight(key, branch.weight);
                        let child_power = piece_power * branch.weight;
                        carried += child_power;
                        if child_power <= 0.0 {
                            continue;
                        }
                        if child_power < abs_cutoff || beam.depth + 1 > cfg.max_depth {
                            out.cutoff += child_power;
                            out.beams_culled += 1;
                            continue;
                        }
                        let out_dir = surface.frame.to_global_direction(branch.direction).normalize();
                        let mut sig = piece_sig.clone();
                        sig.record_branch(key);
                        let is_tir = branch.kind == BranchKind::TotalInternalReflection;
                        stack.push(Beam {
                            polygon: world_outer.clone(),
                            holes: world_holes.clone(),
                            direction: out_dir,
                            wavelength_nm: beam.wavelength_nm,
                            power: child_power,
                            polarization: None,
                            depth: beam.depth + 1,
                            tir_count: beam.tir_count + u32::from(is_tir),
                            from: Some(id),
                            signature: sig,
                        });
                    }

                    let removed = (piece_power - carried).max(0.0);
                    if removed > 0.0 {
                        match scene_surface.role {
                            SurfaceRole::Detector => {
                                out.delivered += removed;
                                out.detector_beams.push(DetectorBeam {
                                    surface: id,
                                    polygon: piece.local_poly.outer,
                                    holes: piece.local_poly.holes,
                                    power: removed,
                                    field: None,
                                    stokes: None,
                                    signature: piece_sig,
                                    depth: beam.depth,
                                    tir_count: beam.tir_count,
                                });
                            }
                            SurfaceRole::Optical => out.absorbed += removed,
                            SurfaceRole::Edge => out.edge += removed,
                        }
                    }
                }
            }
        }

        let _ = polygon_plane;

        Ok(out)
    }
}

/// `|E|²` of a complex 3-vector field.
#[inline]
fn field_power(field: &ComplexField) -> f64 {
    field.iter().map(|z| z.norm_sqr()).sum()
}

/// Checks that both complex refractive indices are finite.
fn check_indices(n1: Index, n2: Index) -> Result<()> {
    for (name, index) in [("n1", n1), ("n2", n2)] {
        if !(index.re.is_finite() && index.im.is_finite()) {
            return Err(taffeta_core::Error::InvalidParameter(format!(
                "{name} is not a finite index: {index}; the material has no value here"
            ))
            .into());
        }
    }
    Ok(())
}

/// Recovers the `(x0, x1, y0, y1)` spatial extent of a [`PupilGrid`](crate::PupilGrid).
///
/// For a regular cell-centre grid produced by
/// [`PupilGrid::square`](crate::PupilGrid::square) with `nx >= 2` and
/// `ny >= 2`, adds half a cell spacing on each side so the extent matches the
/// exact rectangular aperture `[-half_w, half_w] × [-half_h, half_h]`.
fn pupil_extent(points: &[taffeta_core::Vec2]) -> Result<(f64, f64, f64, f64)> {
    if points.len() < 2 {
        return Err(Error::InvalidParameter(
            "pupil grid must span a non-zero area to build a beam launch".into(),
        ));
    }
    let mut xs: Vec<f64> = points.iter().map(|p| p.x).collect();
    let mut ys: Vec<f64> = points.iter().map(|p| p.y).collect();
    xs.sort_by(f64::total_cmp);
    ys.sort_by(f64::total_cmp);
    let min_x = xs[0];
    let max_x = xs[xs.len() - 1];
    let min_y = ys[0];
    let max_y = ys[ys.len() - 1];
    if !(max_x > min_x && max_y > min_y) {
        return Err(Error::InvalidParameter(
            "pupil grid must have positive extent in both x and y".into(),
        ));
    }
    xs.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    ys.dedup_by(|a, b| (*a - *b).abs() <= 1e-12);
    if xs.len() >= 2 && ys.len() >= 2 && xs.len() * ys.len() == points.len() {
        let uniform = |vals: &[f64]| -> Option<f64> {
            #[allow(clippy::cast_precision_loss)]
            let step = (vals[vals.len() - 1] - vals[0]) / (vals.len() - 1) as f64;
            let ok = vals
                .windows(2)
                .all(|w| ((w[1] - w[0]) - step).abs() <= 1e-9 * step.max(1.0));
            ok.then_some(step)
        };
        if let (Some(dx), Some(dy)) = (uniform(&xs), uniform(&ys)) {
            return Ok((min_x - 0.5 * dx, max_x + 0.5 * dx, min_y - 0.5 * dy, max_y + 0.5 * dy));
        }
    }
    Ok((min_x, max_x, min_y, max_y))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::{Absorbing, Refractive};
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Surface};

    use crate::beam::aperture::aperture_to_poly;
    use crate::beam::eyebox::{cell_map, pupil_power, pupil_sweep};
    use crate::grating::{GuidedGrating, Regional};
    use crate::scene::SceneSurface;
    use taffeta_core::phase::LinearGrating;

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn rect_detector_beam(x0: f64, x1: f64, y0: f64, y1: f64, power: f64) -> DetectorBeam {
        DetectorBeam {
            surface: 0,
            polygon: vec![[x0, y0], [x1, y0], [x1, y1], [x0, y1]],
            holes: Vec::new(),
            power,
            field: None,
            stokes: None,
            signature: PathSignature::new(),
            depth: 1,
            tir_count: 0,
        }
    }

    #[test]
    fn rejects_curved_surface_by_name() -> Result<()> {
        let mut scene = Scene::new();
        let flat = Surface::new(Arc::new(Conic::plane()), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 1.0))?);
        scene.push(SceneSurface::new(flat, air(), air()).named("flat_face"));
        let curved = Surface::new(Arc::new(Conic::sphere(25.0)?), Arc::new(Refractive::default()))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?);
        scene.push(SceneSurface::new(curved, air(), air()).named("curved_lens"));

        let cfg = BeamConfig::default();
        let Err(err) = BeamTracer::new(&scene, &cfg) else {
            return Err(Error::InvalidParameter("curved surface must be rejected".into()));
        };
        let msg = err.to_string();
        assert!(msg.contains("curved_lens"), "error should name curved surface: {msg}");
        Ok(())
    }

    #[test]
    fn circle_polygon_intersection_matches_analytic_cases() {
        let r = 2.0_f64;
        // 1. Square fully inside disc: [-1, 1] x [-1, 1] inside r = 2 -> area = 4.
        let inside = rect_detector_beam(-1.0, 1.0, -1.0, 1.0, 1.0);
        assert!((pupil_power(&[inside], (0.0, 0.0), r) - 1.0).abs() < 1e-12);

        // 2. Square fully outside disc: [5, 7] x [5, 7] -> power = 0.
        let outside = rect_detector_beam(5.0, 7.0, 5.0, 7.0, 1.0);
        assert!(pupil_power(&[outside], (0.0, 0.0), r).abs() < 1e-12);

        // 3. Disc fully inside square [-10, 10] x [-10, 10] -> fraction = pi r^2 / 400.
        let big = rect_detector_beam(-10.0, 10.0, -10.0, 10.0, 400.0);
        let expected = core::f64::consts::PI * r * r;
        assert!((pupil_power(&[big], (0.0, 0.0), r) - expected).abs() < 1e-12);

        // 4. Half-plane cut through disc centre: [0, 10] x [-10, 10] -> half disc area.
        let half = rect_detector_beam(0.0, 10.0, -10.0, 10.0, 200.0);
        let expected_half = 0.5 * core::f64::consts::PI * r * r;
        assert!((pupil_power(&[half], (0.0, 0.0), r) - expected_half).abs() < 1e-12);

        // 5. Inscribed regular n-gon inside circle of radius r -> exact n-gon area.
        let n = 7_usize;
        let verts: Vec<[f64; 2]> = (0..n)
            .map(|k| {
                #[allow(clippy::cast_precision_loss)]
                let a = core::f64::consts::TAU * k as f64 / n as f64;
                [r * a.cos(), r * a.sin()]
            })
            .collect();
        #[allow(clippy::cast_precision_loss)]
        let ngon_area = 0.5 * n as f64 * r * r * (core::f64::consts::TAU / n as f64).sin();
        let ngon = DetectorBeam {
            surface: 0,
            polygon: verts,
            holes: Vec::new(),
            power: ngon_area,
            field: None,
            stokes: None,
            signature: PathSignature::new(),
            depth: 1,
            tir_count: 0,
        };
        assert!((pupil_power(&[ngon], (0.0, 0.0), r) - ngon_area).abs() < 1e-12);

        // 6. Parallel pupil_sweep matches pupil_power.
        let beam = rect_detector_beam(-2.0, 2.0, -2.0, 2.0, 16.0);
        let positions = vec![(0.0, 0.0), (2.0, 0.0), (10.0, 10.0)];
        let swept = pupil_sweep(std::slice::from_ref(&beam), &positions, 1.0);
        for (got, &pos) in swept.iter().zip(&positions) {
            assert!((got - pupil_power(std::slice::from_ref(&beam), pos, 1.0)).abs() < 1e-14);
        }
    }

    #[test]
    fn curved_apertures_have_area_error_below_1e_9() -> Result<()> {
        let circ = Aperture::circular(10.0);
        let poly = aperture_to_poly(&circ).ok_or_else(|| Error::InvalidParameter("circular polygon".into()))?;
        let exact = core::f64::consts::PI * 100.0;
        assert!(((poly.area() - exact) / exact).abs() < 1e-9);

        let ell = Aperture::elliptical(8.0, 5.0).decentered(2.0, -1.0);
        let epoly = aperture_to_poly(&ell).ok_or_else(|| Error::InvalidParameter("elliptical polygon".into()))?;
        let eexact = core::f64::consts::PI * 40.0;
        assert!(((epoly.area() - eexact) / eexact).abs() < 1e-9);

        let ann = Aperture::annular(3.0, 7.0);
        let apoly = aperture_to_poly(&ann).ok_or_else(|| Error::InvalidParameter("annular polygon".into()))?;
        let aexact = core::f64::consts::PI * (49.0 - 9.0);
        assert!(((apoly.area() - aexact) / aexact).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn partial_occlusion_splits_beam_exactly() -> Result<()> {
        let mut scene = Scene::new();
        let a = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::rectangular(0.5, 2.0).decentered(-0.5, 0.0));
        scene.push(SceneSurface::new(a, air(), air()).named("blocker"));
        let b = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(2.0, 2.0));
        let det = scene.push(SceneSurface::new(b, air(), air()).detector().named("det"));

        let cfg = BeamConfig::default().with_eyebox(det);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12), "ledger: {res:?}");
        assert!((res.absorbed - 0.5).abs() < 1e-12, "absorbed {}", res.absorbed);
        assert!((res.delivered - 0.5).abs() < 1e-12, "delivered {}", res.delivered);
        assert!(res.escaped.abs() < 1e-12);
        assert_eq!(res.detector_beams.len(), 1);
        assert!((res.detector_beams[0].area() - 2.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn grazing_edge_and_full_escape() -> Result<()> {
        let mut scene = Scene::new();
        let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(1.0, 1.0).decentered(2.0, 0.0));
        let det_id = scene.push(SceneSurface::new(det, air(), air()).detector());

        let cfg = BeamConfig::default().with_eyebox(det_id);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12));
        assert!(res.delivered.abs() < 1e-12);
        assert!((res.escaped - 1.0).abs() < 1e-12);
        assert!(res.detector_beams.is_empty());
        Ok(())
    }

    #[test]
    fn obscuration_subtracts_interior_hole() -> Result<()> {
        let mut scene = Scene::new();
        let mask = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::rectangular(0.5, 0.5).obscuration());
        scene.push(SceneSurface::new(mask, air(), air()).named("mask"));
        let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(5.0, 5.0));
        let det_id = scene.push(SceneSurface::new(det, air(), air()).detector());

        let cfg = BeamConfig::default().with_eyebox(det_id);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12), "ledger: {res:?}");
        assert!((res.absorbed - 0.75).abs() < 1e-12, "absorbed {}", res.absorbed);
        assert!((res.delivered - 0.25).abs() < 1e-12, "delivered {}", res.delivered);
        Ok(())
    }

    #[test]
    fn regional_two_region_splitting() -> Result<()> {
        let mut scene = Scene::new();
        let pass = Arc::new(GuidedGrating::with_table(
            Arc::new(LinearGrating::along_x(500e-6)),
            vec![],
        ));
        let regional = Regional::new(Arc::new(Absorbing))
            .region(
                Aperture::rectangular(1.0, 2.0).decentered(-1.0, 0.0),
                Arc::new(Absorbing),
            )
            .region(Aperture::rectangular(1.0, 2.0).decentered(1.0, 0.0), pass);
        let face = Surface::new(Arc::new(Conic::plane()), Arc::new(regional))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 2.0))?)
            .with_aperture(Aperture::rectangular(4.0, 4.0));
        scene.push(SceneSurface::new(face, air(), air()));
        let det = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 5.0))?)
            .with_aperture(Aperture::rectangular(4.0, 4.0));
        let det_id = scene.push(SceneSurface::new(det, air(), air()).detector());

        let cfg = BeamConfig::default().with_eyebox(det_id);
        let tracer = BeamTracer::new(&scene, &cfg)?;
        let launch = BeamLaunch::new(
            vec![
                Vec3::new(-1.0, -1.0, 0.0),
                Vec3::new(1.0, -1.0, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(-1.0, 1.0, 0.0),
            ],
            Vec3::z(),
            532.0,
            1.0,
        )?;
        let res = tracer.trace_field(&launch)?;
        assert!(res.closes(1e-12), "ledger: {res:?}");
        assert!((res.absorbed - 0.5).abs() < 1e-12, "absorbed {}", res.absorbed);
        assert!((res.delivered - 0.5).abs() < 1e-12, "delivered {}", res.delivered);
        let map = cell_map(&res.detector_beams, (-1.0, 1.0), (-1.0, 1.0), 2, 1);
        assert!((map[0] - 0.0).abs() < 1e-12);
        assert!((map[1] - 0.5).abs() < 1e-12);
        Ok(())
    }
}
