//! The tolerances of a Format 1 document as perturbations of its traced system.
//!
//! [`ToleranceModel`] reads the ISO 10110 numbers of a component or an assembly
//! once. Each callout becomes a [`Tolerance`], or a [`ToleranceFinding`] when it
//! has no effect on the rays, repeats another callout, or has no rule here.
//!
//! A build of the system is a list of numbers, one per [`Tolerance::components`],
//! in the units the callout is written in. All zeros is the nominal system, bit
//! for bit.
//!
//! The errors of an assembly come after those of its parts: how each part, cell
//! or joint sits as a rigid body, see `model/mounting.rs`.

use std::collections::BTreeMap;
use std::fmt;
use std::sync::Arc;

use taffeta_coatings::CoatingCatalogue;
use taffeta_core::aperture::ApertureShape;
use taffeta_core::geometry::SagDelta;
use taffeta_core::material::{MaterialLibrary, ShiftedMaterial, lines};
use taffeta_core::types::Vec3;
use taffeta_core::{CoordinateBreak, Geometry};
use taffeta_io::document::{
    AssemblyDocument, AssemblyTolerances, BulkTolerances, Centering, ComponentDocument, ComponentRef,
    ComponentTolerances, Datum, FormTolerances, FrameSpec, MaterialImperfections, MediumRef, PlusMinus, ShapeSpec,
    SurfaceTolerances, TestArea,
};
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{SequentialSystem, SurfacePerturbation};

use super::distribution::{Distribution, normal_quantile};
use super::shape;
use crate::document::{self, Finding};
use crate::{Error, Result};

mod mounting;

use mounting::{BodyErrors, MountError, Mounting, Site};

/// The thickness step that finds which gaps a thickness moves, in mm. Gaps are
/// linear in a thickness, so its size only has to clear the rounding.
const THICKNESS_STEP_MM: f64 = 1e-3;

/// The kind of manufacturing error a [`Tolerance`] samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ToleranceKind {
    /// Radius of curvature.
    Radius,
    /// Form code A: a curvature error stated as a sag.
    Power,
    /// Form code B: irregularity.
    Irregularity,
    /// Form code C: rotationally symmetric irregularity.
    RotationalIrregularity,
    /// Tilt of a surface about its vertex.
    Tilt,
    /// Lateral offset of a surface.
    Decenter,
    /// Axial thickness.
    Thickness,
    /// Refractive index at the d line.
    Index,
    /// Abbe number.
    AbbeNumber,
    /// Tilt of a whole part or cell about its datum point.
    MountTilt,
    /// Lateral offset of a whole part or cell.
    MountDecenter,
    /// Axial position of a whole part or cell. For a part placed by contact it
    /// is the error of the gap in front of it.
    AxialPosition,
    /// Turn of a whole part or cell about its axis.
    Roll,
    /// Lean of one cemented part against the other.
    CementWedge,
    /// Thickness of a cement layer.
    BondThickness,
}

impl ToleranceKind {
    /// Whether it is an error of putting parts together, not of making them.
    #[must_use]
    pub fn is_mounting(self) -> bool {
        matches!(
            self,
            Self::MountTilt
                | Self::MountDecenter
                | Self::AxialPosition
                | Self::Roll
                | Self::CementWedge
                | Self::BondThickness
        )
    }
}

/// Why a stated callout is not, or not fully, in the sampled tolerances.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum ToleranceFindingKind {
    /// It would change the rays, but there is no rule for it here.
    NotMapped,
    /// It does not move a ray in this model, so it is only reported.
    ReportOnly,
    /// Another callout states the same error, and that one is sampled.
    DoubleCounted,
    /// The error it allows does nothing to this surface.
    NoEffect,
    /// It is sampled, with the simplification the detail describes.
    Approximated,
    /// It is a check on other callouts, and the detail gives its result.
    Check,
    /// An inverse run gave it no share of the budget, for the reason in the
    /// detail. A model never reports this.
    NotBudgeted,
}

/// One callout that is not sampled exactly as written.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ToleranceFinding {
    /// What happened to the callout.
    pub kind: ToleranceFindingKind,
    /// Dotted path of the callout: `instances[L1].surfaces[0].tolerances.form.power_nm`.
    pub path: String,
    /// What was done and why.
    pub detail: String,
}

/// The surface shape that irregularity, form code B, is given.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum IrregularityModel {
    /// Astigmatism at a random orientation.
    #[default]
    Astigmatism,
    /// Astigmatism and primary spherical in equal parts.
    HalfAstigmatismHalfSpherical,
    /// Noll terms 5 to 11 at random, with equal expected RMS.
    LowOrderZernike,
}

/// What the height of a power callout, form code A, means on a curved surface.
///
/// The rules agree on a flat surface and part as it gets steeper.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum PowerRule {
    /// The height of a parabola over the test diameter, Δc = 8·ΔPV/D².
    #[default]
    Parabolic,
    /// The departure along the surface normal, the way a spherical-wave
    /// interferometer or a test plate at normal incidence sees it. On a sphere
    /// Δc = 4·ΔPV·(1+w)/D² with w = √(1 − (D/2R)²); other shapes with a single
    /// curvature are integrated numerically.
    SurfaceNormal,
}

/// How a centering error is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum CenteringSampling {
    /// Evenly over the disc whose radius is the limit, so the total never
    /// exceeds the callout.
    #[default]
    UniformDisc,
    /// Independently along x and y, each up to the limit. The total can then
    /// reach √2 times the callout. Meant for comparisons with other programs.
    PerAxis(Distribution),
}

/// Which elements share one draw of index and Abbe number.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MeltCorrelation {
    /// Every element has its own glass.
    #[default]
    PerElement,
    /// Elements of one glass name with the same callout come from one melt.
    PerGlass,
}

/// What becomes of the mounting and joint tolerances of an assembly.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum MountingErrors {
    /// They are sampled like every other tolerance.
    #[default]
    Sampled,
    /// They are only listed as findings, and every part sits at its nominal
    /// place. The errors of the parts are the same in both cases.
    Reported,
}

/// How a document's tolerances are turned into random draws.
#[derive(Debug, Clone, Default)]
pub struct ToleranceOptions {
    /// Distribution of radius tolerances.
    pub radius: Distribution,
    /// Distribution of thickness tolerances, and of the axial positions and
    /// bond thicknesses of an assembly.
    pub thickness: Distribution,
    /// Distribution of form amplitudes.
    pub form: Distribution,
    /// Distribution of index and Abbe-number tolerances.
    pub material: Distribution,
    /// How centering errors are drawn, those of surfaces as well as those of
    /// whole parts, cells and cement wedges.
    pub centering: CenteringSampling,
    /// Distribution of the turn of a part about its axis.
    pub roll: Distribution,
    /// Whether mounting and joint tolerances are sampled.
    pub mounting: MountingErrors,
    /// The shape of irregularity.
    pub irregularity: IrregularityModel,
    /// What the height of a power callout means on a curved surface.
    pub power: PowerRule,
    /// Which elements share a melt.
    pub melt: MeltCorrelation,
    /// Named coating stacks the document may refer to.
    pub coatings: CoatingCatalogue,
}

/// How uniform numbers become the components of a tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Draw {
    /// One value between the limits.
    Scalar(Distribution),
    /// A vector spread evenly over a disc.
    Disc,
    /// Two independent values.
    PerAxis(Distribution),
    /// An amplitude and an orientation.
    Oriented(Distribution),
    /// An amplitude and an orientation, with the amplitude as a third component.
    OrientedAndRound(Distribution),
    /// An amplitude and one normal deviate per Zernike term.
    Spectrum {
        amplitude: Distribution,
        terms: usize,
        rms: bool,
    },
}

/// Noll indices of the random spectrum, without and with primary spherical last.
const SPECTRUM: [usize; 7] = [5, 6, 7, 8, 9, 10, 11];

impl Draw {
    /// How many uniform numbers one draw takes.
    fn dimensions(self) -> usize {
        match self {
            Self::Scalar(_) => 1,
            Self::Disc | Self::PerAxis(_) | Self::Oriented(_) | Self::OrientedAndRound(_) => 2,
            Self::Spectrum { terms, .. } => 1 + terms,
        }
    }

    fn components(self) -> usize {
        match self {
            Self::Scalar(_) => 1,
            Self::Disc | Self::PerAxis(_) | Self::Oriented(_) => 2,
            Self::OrientedAndRound(_) => 3,
            Self::Spectrum { terms, .. } => terms,
        }
    }

    /// The components as fractions of the limit.
    fn sample(self, u: &[f64], out: &mut [f64]) {
        let turn = |u: f64| (std::f64::consts::TAU * u).sin_cos();
        match self {
            Self::Scalar(distribution) => out[0] = distribution.quantile(u[0]),
            Self::Disc => {
                let (sine, cosine) = turn(u[1]);
                let radius = u[0].sqrt();
                (out[0], out[1]) = (radius * cosine, radius * sine);
            }
            Self::PerAxis(distribution) => {
                (out[0], out[1]) = (distribution.quantile(u[0]), distribution.quantile(u[1]));
            }
            Self::Oriented(distribution) | Self::OrientedAndRound(distribution) => {
                let amplitude = distribution.quantile(u[0]);
                let (sine, cosine) = turn(u[1]);
                (out[0], out[1]) = (amplitude * cosine, amplitude * sine);
                if let Some(round) = out.get_mut(2) {
                    *round = amplitude;
                }
            }
            Self::Spectrum { amplitude, terms, rms } => {
                let mut spectrum = [(0, 0.0); SPECTRUM.len()];
                let spectrum = &mut spectrum[..terms];
                for (term, (&noll, &u)) in spectrum.iter_mut().zip(SPECTRUM.iter().zip(&u[1..])) {
                    *term = (noll, normal_quantile(u));
                }
                let size = if rms {
                    shape::rms(spectrum)
                } else {
                    shape::peak_to_valley(spectrum)
                };
                let scale = if size > 0.0 {
                    amplitude.quantile(u[0]) / size
                } else {
                    0.0
                };
                for (out, &(noll, c)) in out.iter_mut().zip(spectrum.iter()) {
                    // A component of 1 is the term alone at the limit.
                    *out = c
                        * scale
                        * if rms {
                            1.0
                        } else {
                            shape::peak_to_valley(&[(noll, 1.0)])
                        };
                }
            }
        }
    }

    /// The variance of each component, as a fraction of the limit squared.
    fn variances(self) -> Vec<f64> {
        let square = |distribution: Distribution| distribution.std_dev().powi(2);
        match self {
            Self::Scalar(distribution) => vec![square(distribution)],
            Self::Disc => vec![0.25; 2],
            Self::PerAxis(distribution) => vec![square(distribution); 2],
            Self::Oriented(distribution) => vec![0.5 * square(distribution); 2],
            Self::OrientedAndRound(distribution) => {
                vec![
                    0.5 * square(distribution),
                    0.5 * square(distribution),
                    square(distribution),
                ]
            }
            Self::Spectrum { terms, .. } => {
                // The scaling to a peak-to-valley has no closed form.
                const POINTS: u32 = 1024;
                let mut u = vec![0.0; self.dimensions()];
                let mut value = vec![0.0; terms];
                let mut sums = vec![0.0; terms];
                for index in 0..POINTS {
                    taffeta_core::sampling::Sequence::Sobol.fill_point(index, 0, &mut u);
                    self.sample(&u, &mut value);
                    for (sum, value) in sums.iter_mut().zip(&value) {
                        *sum += value * value;
                    }
                }
                sums.into_iter().map(|sum| sum / f64::from(POINTS)).collect()
            }
        }
    }
}

/// What one unit of a tolerance does to the system.
#[derive(Debug, Clone, PartialEq)]
enum Effect {
    Radius,
    /// Curvature change per nm of sag, in 1/mm.
    Curvature(f64),
    /// Zernike coefficients in mm per nm of sag, for each component.
    Zernike {
        norm_radius_mm: f64,
        shapes: Vec<Vec<(usize, f64)>>,
    },
    Tilt,
    Decenter,
    /// The gaps that change, and by how much per mm.
    Gaps(Vec<(usize, f64)>),
    Index,
    AbbeNumber,
    /// A motion of one of the model's bodies.
    Mount {
        body: usize,
        error: MountError,
    },
}

/// One sampled manufacturing error.
#[derive(Debug, Clone, PartialEq)]
pub struct Tolerance {
    /// Which error it is.
    pub kind: ToleranceKind,
    /// Dotted path of the callout it comes from.
    pub path: String,
    /// Rows of the system it acts on. A surface the light meets twice has two.
    /// A mounting error lists every row it moves.
    pub surfaces: Vec<usize>,
    /// Lower limit, in [`Tolerance::unit`].
    pub minus: f64,
    /// Upper limit, in [`Tolerance::unit`].
    pub plus: f64,
    /// Unit of the limits.
    pub unit: &'static str,
    draw: Draw,
    variances: Vec<f64>,
    effect: Effect,
}

impl Tolerance {
    /// How many numbers describe one draw: one for a length, two for a tilt
    /// (along x and y) or an oriented form error.
    #[must_use]
    pub fn components(&self) -> usize {
        self.draw.components()
    }

    /// How many sampling dimensions one draw takes.
    #[must_use]
    pub fn dimensions(&self) -> usize {
        self.draw.dimensions()
    }

    /// The middle of the band. A symmetric tolerance has it at zero.
    #[must_use]
    pub fn centre(&self) -> f64 {
        0.5 * (self.plus + self.minus)
    }

    /// Half the width of the band.
    #[must_use]
    pub fn half_width(&self) -> f64 {
        0.5 * (self.plus - self.minus)
    }

    /// Standard deviation of each component, in [`Tolerance::unit`].
    #[must_use]
    pub fn std_devs(&self) -> Vec<f64> {
        self.variances.iter().map(|v| v.sqrt() * self.half_width()).collect()
    }

    /// The error that `u`, one uniform number per dimension, stands for.
    ///
    /// # Panics
    /// If the slices are shorter than [`Self::dimensions`] and
    /// [`Self::components`].
    pub fn sample(&self, u: &[f64], out: &mut [f64]) {
        self.draw.sample(u, out);
        for value in out {
            *value = self.centre() + self.half_width() * *value;
        }
    }
}

/// The changes to one row that several tolerances add up to.
#[derive(Debug, Clone, Default)]
struct RowChange {
    radius_mm: f64,
    curvature: f64,
    norm_radius_mm: f64,
    zernike: Vec<(usize, f64)>,
    tilt_arcmin: [f64; 2],
    decenter_mm: [f64; 2],
    gap_mm: f64,
    index: f64,
    abbe_pct: f64,
}

/// The tolerances of one document, ready to perturb the system it describes.
#[derive(Debug, Clone)]
pub struct ToleranceModel {
    nominal: SequentialSystem,
    tolerances: Vec<Tolerance>,
    findings: Vec<ToleranceFinding>,
    build_findings: Vec<Finding>,
    reference_wavelength_nm: f64,
    mounting: Mounting,
}

impl ToleranceModel {
    /// Reads a single component. The image plane is put at its paraxial focus,
    /// for an object at infinity, and stays there when a thickness changes.
    ///
    /// # Errors
    /// The build errors of the document, a limit that is not usable, or a
    /// component without a real focus behind it.
    pub fn from_component(
        component: &ComponentDocument,
        catalogue: &MaterialLibrary,
        options: &ToleranceOptions,
    ) -> Result<Self> {
        let build = |component: &ComponentDocument| -> Result<Built> {
            let built = document::component_rows_with_coatings(component, catalogue, &options.coatings)?;
            Ok(Built {
                system: built.builder().build(&built.catalogue(catalogue))?,
                faces: (0..built.rows.len()).map(|face| Some((0, face))).collect(),
                findings: built.findings,
                placements: BTreeMap::new(),
            })
        };
        let parts = [Part {
            prefix: String::new(),
            component: component.clone(),
        }];
        let rebuild = |_: usize, changed: ComponentDocument| build(&changed);
        let reference = component.conventions.reference_wavelength_nm;
        Reader::start(build(component)?, &parts, options, &rebuild, reference)?.finish()
    }

    /// Reads an assembly and the components `load` supplies.
    ///
    /// The placement of the parts decides what a thickness moves: a part placed
    /// by contact follows the face it touches, and one with its own frame stays
    /// while the gap in front of it absorbs the change. An assembly without an
    /// image gets one at its paraxial focus.
    ///
    /// Mounting tolerances of instances, groups and cemented joints move whole
    /// parts as rigid bodies, on top of the errors the parts have. They follow
    /// the same placement rules, and come after every tolerance of the parts.
    ///
    /// # Errors
    /// The build errors of the document, a limit that is not usable, or groups
    /// that do not hold together.
    pub fn from_assembly(
        assembly: &AssemblyDocument,
        load: &dyn Fn(&ComponentRef) -> Option<ComponentDocument>,
        catalogue: &MaterialLibrary,
        options: &ToleranceOptions,
    ) -> Result<Self> {
        let build = |assembly: &AssemblyDocument| -> Result<Built> {
            let built = document::assembly_system_with_coatings(assembly, load, catalogue, &options.coatings)?;
            let part = |id: &str| assembly.instances.iter().position(|instance| instance.id == id);
            Ok(Built {
                system: built.system,
                faces: built
                    .faces
                    .iter()
                    .map(|face| {
                        face.as_ref()
                            .and_then(|face| Some((part(&face.instance)?, face.index?)))
                    })
                    .collect(),
                findings: built.findings,
                placements: built.placements,
            })
        };
        let sampled = options.mounting == MountingErrors::Sampled;
        if sampled {
            mounting::check_groups(assembly)?;
        }
        let nominal = build(assembly)?;
        let placements = nominal.placements.clone();
        let mut parts = Vec::with_capacity(assembly.instances.len());
        for instance in &assembly.instances {
            let component = document::component_of(instance, load).ok_or_else(|| {
                Error::InvalidParameter(format!(
                    "instance `{}` names a component the loader did not supply",
                    instance.id
                ))
            })?;
            parts.push(Part {
                prefix: format!("instances[{}].", instance.id),
                component,
            });
        }
        let rebuild = |part: usize, changed: ComponentDocument| {
            let mut assembly = assembly.clone();
            assembly.instances[part].component = ComponentRef::Inline {
                inline: Box::new(changed),
            };
            build(&assembly)
        };
        let reference = assembly.conventions.reference_wavelength_nm;
        let mut reader = Reader::start(nominal, &parts, options, &rebuild, reference)?;
        if !sampled {
            reader.report_mounting(assembly);
        }
        reader.assembly(assembly);
        reader.site = sampled.then_some(Site { assembly, placements });
        reader.finish()
    }

    /// The system without any error, with its image plane.
    #[must_use]
    pub fn nominal(&self) -> &SequentialSystem {
        &self.nominal
    }

    /// The sampled errors.
    #[must_use]
    pub fn tolerances(&self) -> &[Tolerance] {
        &self.tolerances
    }

    /// Every stated callout that is not sampled exactly as written.
    #[must_use]
    pub fn findings(&self) -> &[ToleranceFinding] {
        &self.findings
    }

    /// What building the nominal system could not carry exactly.
    #[must_use]
    pub fn build_findings(&self) -> &[Finding] {
        &self.build_findings
    }

    /// The document's design wavelength in nm, or the d line.
    #[must_use]
    pub fn reference_wavelength_nm(&self) -> f64 {
        self.reference_wavelength_nm
    }

    /// Length of the list of errors that describes one build.
    #[must_use]
    pub fn components(&self) -> usize {
        self.tolerances.iter().map(Tolerance::components).sum()
    }

    /// Sampling dimensions of one build.
    #[must_use]
    pub fn dimensions(&self) -> usize {
        self.tolerances.iter().map(Tolerance::dimensions).sum()
    }

    /// The same model with every limit multiplied by `factor`.
    #[must_use]
    pub fn scaled(&self, factor: f64) -> Self {
        let mut model = self.clone();
        for tolerance in &mut model.tolerances {
            tolerance.minus *= factor;
            tolerance.plus *= factor;
        }
        model
    }

    /// The surface changes that a list of errors amounts to.
    ///
    /// `errors` has [`Self::components`] entries, tolerance after tolerance, in
    /// the unit of each. Errors on one surface add up. Mounting errors become
    /// rigid motions, which are applied to the surfaces with their own errors.
    ///
    /// # Errors
    /// A list of the wrong length, or an error the surface cannot take, such as
    /// a radius change through zero.
    pub fn perturbations(&self, errors: &[f64]) -> Result<Vec<SurfacePerturbation>> {
        if errors.len() != self.components() {
            return Err(Error::InvalidParameter(format!(
                "this model has {} error components, got {}",
                self.components(),
                errors.len()
            )));
        }
        let mut changes = vec![RowChange::default(); self.nominal.len()];
        let mut bodies = vec![BodyErrors::default(); self.mounting.bodies()];
        let mut rest = errors;
        for tolerance in &self.tolerances {
            let (own, after) = rest.split_at(tolerance.components());
            rest = after;
            if let Effect::Gaps(gaps) = &tolerance.effect {
                for &(row, share) in gaps {
                    changes[row].gap_mm += share * own[0];
                }
                continue;
            }
            if let Effect::Mount { body, error } = tolerance.effect {
                bodies[body].add(error, own);
                continue;
            }
            for &row in &tolerance.surfaces {
                changes[row].add(&tolerance.effect, own);
            }
        }
        let gaps: Vec<f64> = changes.iter().map(|change| change.gap_mm).collect();
        let motions = self.mounting.motions(&bodies, &gaps)?;
        let mut perturbations = Vec::new();
        for (row, change) in changes.iter().enumerate() {
            let mut perturbation = change.perturbation(&self.nominal, row)?;
            perturbation.motion = motions.get(&row).copied();
            if !perturbation.is_noop() {
                perturbations.push(perturbation);
            }
        }
        Ok(perturbations)
    }

    /// The system built with a list of errors, see [`Self::perturbations`].
    ///
    /// # Errors
    /// Those of [`Self::perturbations`].
    pub fn system(&self, errors: &[f64]) -> Result<SequentialSystem> {
        Ok(self.nominal.try_perturbed(&self.perturbations(errors)?)?)
    }
}

impl RowChange {
    fn add(&mut self, effect: &Effect, errors: &[f64]) {
        let pair = |sum: &mut [f64; 2]| {
            sum[0] += errors[0];
            sum[1] += errors[1];
        };
        match effect {
            Effect::Radius => self.radius_mm += errors[0],
            Effect::Curvature(per_nm) => self.curvature += per_nm * errors[0],
            Effect::Zernike { norm_radius_mm, shapes } => {
                // One surface has one test diameter, so the terms simply add.
                self.norm_radius_mm = *norm_radius_mm;
                for (shape, error) in shapes.iter().zip(errors) {
                    for &(noll, per_nm) in shape {
                        match self.zernike.iter_mut().find(|(term, _)| *term == noll) {
                            Some((_, sum)) => *sum += per_nm * error,
                            None => self.zernike.push((noll, per_nm * error)),
                        }
                    }
                }
            }
            Effect::Tilt => pair(&mut self.tilt_arcmin),
            Effect::Decenter => pair(&mut self.decenter_mm),
            Effect::Gaps(_) | Effect::Mount { .. } => {}
            Effect::Index => self.index += errors[0],
            Effect::AbbeNumber => self.abbe_pct += errors[0],
        }
    }

    fn perturbation(&self, nominal: &SequentialSystem, row: usize) -> Result<SurfacePerturbation> {
        let surface = &nominal.surfaces[row];
        let mut perturbation = SurfacePerturbation::new(row);

        let mut geometry: Option<Arc<dyn Geometry>> = None;
        if self.radius_mm != 0.0 || self.curvature != 0.0 {
            geometry = shape::change_curvature(&surface.surface.geometry, |curvature| {
                let curvature = if self.radius_mm == 0.0 {
                    curvature
                } else {
                    1.0 / (1.0 / curvature + self.radius_mm)
                };
                curvature + self.curvature
            })?;
        }
        if self.zernike.iter().any(|&(_, c)| c != 0.0) {
            let base = geometry.unwrap_or_else(|| Arc::clone(&surface.surface.geometry));
            geometry = Some(Arc::new(SagDelta::from_coefficients(
                base,
                self.norm_radius_mm,
                self.zernike.clone(),
            )?));
        }
        perturbation.geometry = geometry;

        if self.tilt_arcmin != [0.0; 2] || self.decenter_mm != [0.0; 2] {
            let [x, y] = self.decenter_mm;
            perturbation.local_break = Some(CoordinateBreak::new(
                Vec3::new(x, y, 0.0),
                axis_tilt_deg(self.tilt_arcmin),
            ));
        }
        if self.gap_mm != 0.0 {
            perturbation.thickness_mm = Some(surface.thickness_mm + self.gap_mm);
        }
        if self.index != 0.0 || self.abbe_pct != 0.0 {
            perturbation.medium_after = Some(Arc::new(ShiftedMaterial::from_abbe_shift(
                Arc::clone(&surface.medium_after),
                self.index,
                self.abbe_pct,
            )?));
        }
        Ok(perturbation)
    }
}

/// The break tilts in degrees that lean the surface axis by the length of
/// `tilt_arcmin`, towards its x and y direction.
fn axis_tilt_deg(tilt_arcmin: [f64; 2]) -> Vec3 {
    let [x, y] = tilt_arcmin;
    let length = x.hypot(y);
    if length == 0.0 {
        return Vec3::zeros();
    }
    let (sine, cosine) = (length / 60.0).to_radians().sin_cos();
    let (lean_x, lean_y) = (sine * x / length, sine * y / length);
    // A break turns about x first and then about y.
    Vec3::new(-lean_y.asin().to_degrees(), lean_x.atan2(cosine).to_degrees(), 0.0)
}

/// One manufactured part and where its callouts are found.
struct Part {
    prefix: String,
    component: ComponentDocument,
}

/// A built system and the `(part, surface)` of each of its rows.
struct Built {
    system: SequentialSystem,
    faces: Vec<Option<(usize, usize)>>,
    findings: Vec<Finding>,
    /// Where the parts of an assembly are, in its root frame.
    placements: BTreeMap<String, FrameSpec>,
}

type Rebuild<'a> = &'a dyn Fn(usize, ComponentDocument) -> Result<Built>;

/// Whether a form callout bounds a height difference or an RMS height.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Measure {
    PeakToValley,
    Rms,
}

/// Walks a document and collects tolerances and findings.
struct Reader<'a> {
    parts: &'a [Part],
    options: &'a ToleranceOptions,
    rebuild: Rebuild<'a>,
    nominal: SequentialSystem,
    /// Whether the image plane was added here, and so must be held in place here.
    added_image: bool,
    faces: Vec<Option<(usize, usize)>>,
    build_findings: Vec<Finding>,
    reference_wavelength_nm: f64,
    tolerances: Vec<Tolerance>,
    /// Glass name of each index or Abbe tolerance, for [`MeltCorrelation::PerGlass`].
    glasses: Vec<(usize, String)>,
    findings: Vec<ToleranceFinding>,
    /// The assembly whose mounting errors are sampled.
    site: Option<Site<'a>>,
}

impl<'a> Reader<'a> {
    fn start(
        built: Built,
        parts: &'a [Part],
        options: &'a ToleranceOptions,
        rebuild: Rebuild<'a>,
        reference_wavelength_nm: Option<f64>,
    ) -> Result<Self> {
        for distribution in [
            options.radius,
            options.thickness,
            options.form,
            options.material,
            options.roll,
        ] {
            distribution.check()?;
        }
        if let CenteringSampling::PerAxis(distribution) = options.centering {
            distribution.check()?;
        }
        let reference_wavelength_nm = reference_wavelength_nm.unwrap_or(lines::D);
        let added_image = built.system.image_index().is_none();
        let nominal = if added_image {
            with_focus_image(built.system, reference_wavelength_nm)?
        } else {
            built.system
        };
        Ok(Self {
            parts,
            options,
            rebuild,
            nominal,
            added_image,
            faces: built.faces,
            build_findings: built.findings,
            reference_wavelength_nm,
            tolerances: Vec::new(),
            glasses: Vec::new(),
            findings: Vec::new(),
            site: None,
        })
    }

    fn finish(mut self) -> Result<ToleranceModel> {
        for part in 0..self.parts.len() {
            self.part(part)?;
        }
        let mounting = match self.site.take() {
            Some(site) => self.mounting(&site)?,
            None => Mounting::default(),
        };
        let mut model = ToleranceModel {
            nominal: self.nominal,
            tolerances: self.tolerances,
            findings: self.findings,
            build_findings: self.build_findings,
            reference_wavelength_nm: self.reference_wavelength_nm,
            mounting,
        };
        model.nominal.validate()?;
        model.try_mounting();
        Ok(model)
    }

    fn find(&mut self, kind: ToleranceFindingKind, path: impl Into<String>, detail: impl Into<String>) {
        self.findings.push(ToleranceFinding {
            kind,
            path: path.into(),
            detail: detail.into(),
        });
    }

    /// Reports a callout without a rule or without an effect on rays.
    fn list(&mut self, stated: bool, kind: ToleranceFindingKind, path: String, detail: &str) {
        if stated {
            self.find(kind, path, detail);
        }
    }

    /// Adds a tolerance unless its band is empty.
    #[allow(clippy::too_many_arguments)] // the fields of one tolerance
    fn push(
        &mut self,
        kind: ToleranceKind,
        path: &str,
        surfaces: Vec<usize>,
        [minus, plus]: [f64; 2],
        unit: &'static str,
        draw: Draw,
        effect: Effect,
    ) -> Result<bool> {
        if !(minus.is_finite() && plus.is_finite() && minus <= plus) {
            return Err(Error::InvalidParameter(format!(
                "{path}: the limits {minus} and {plus} {unit} are not an ordered pair of numbers"
            )));
        }
        if minus == 0.0 && plus == 0.0 {
            return Ok(false);
        }
        self.tolerances.push(Tolerance {
            kind,
            path: path.to_owned(),
            surfaces,
            minus,
            plus,
            unit,
            draw,
            variances: draw.variances(),
            effect,
        });
        Ok(true)
    }

    /// The rows where the light meets one surface of a part.
    fn rows_of(&self, part: usize, face: usize) -> Vec<usize> {
        (0..self.faces.len())
            .filter(|&row| self.faces[row] == Some((part, face)))
            .collect()
    }

    /// The rows after which the light crosses the medium behind `gap` of a part.
    fn rows_through(&self, part: usize, gap: usize) -> Vec<usize> {
        (0..self.faces.len().saturating_sub(1))
            .filter(|&row| match (self.faces[row], self.faces[row + 1]) {
                (Some((a, from)), Some((b, to))) => a == part && b == part && from.min(to) == gap,
                _ => false,
            })
            .collect()
    }

    fn part(&mut self, part: usize) -> Result<()> {
        use ToleranceFindingKind::{NotMapped, ReportOnly};
        let parts = self.parts;
        let Part { prefix, component } = &parts[part];
        for (face, surface) in component.surfaces.iter().enumerate() {
            let path = format!("{prefix}surfaces[{face}]");
            self.list(
                surface.coating_spec.is_some(),
                NotMapped,
                format!("{path}.coating_spec"),
                "a coating requirement has no perturbation; the nominal coating is traced",
            );
            let Some(tolerances) = &surface.tolerances else {
                continue;
            };
            let rows = self.rows_of(part, face);
            if rows.is_empty() {
                self.find(
                    ToleranceFindingKind::NoEffect,
                    format!("{path}.tolerances"),
                    "the light path does not meet this surface; only its thickness can matter",
                );
            }
            self.surface(part, face, &format!("{path}.tolerances"), tolerances, &rows)?;
        }
        self.media(part)?;
        let Some(ComponentTolerances {
            standard: _,
            general_mechanical,
            untoleranced,
            diameter_mm,
            center_thickness_mm,
            assembly_material,
            wavefront,
        }) = &component.tolerances
        else {
            return Ok(());
        };
        let path = format!("{prefix}tolerances");
        self.list(
            general_mechanical.is_some(),
            ReportOnly,
            format!("{path}.general_mechanical"),
            "a general mechanical class sets no optical tolerance",
        );
        self.list(
            untoleranced.is_some(),
            NotMapped,
            format!("{path}.untoleranced"),
            "the ISO 10110-11 defaults are not filled in; only stated tolerances are sampled",
        );
        self.list(
            diameter_mm.is_some(),
            ReportOnly,
            format!("{path}.diameter_mm"),
            "the diameter only changes the edge; clear apertures stay nominal",
        );
        self.list(
            assembly_material.is_some(),
            ReportOnly,
            format!("{path}.assembly_material"),
            "imperfections in the glass and cement do not move rays in this model",
        );
        self.list(
            wavefront.is_some(),
            NotMapped,
            format!("{path}.wavefront"),
            "a wavefront requirement on the part does not say which surface is wrong",
        );
        if let Some(band) = center_thickness_mm {
            self.centre_thickness(part, &format!("{path}.center_thickness_mm"), band)?;
        }
        Ok(())
    }

    fn surface(
        &mut self,
        part: usize,
        face: usize,
        path: &str,
        tolerances: &SurfaceTolerances,
        rows: &[usize],
    ) -> Result<()> {
        use ToleranceFindingKind::{NotMapped, ReportOnly};
        // Naming every field makes a new one a compile error here.
        let SurfaceTolerances {
            standard: _,
            to_next_mm,
            radius_mm,
            form,
            slope,
            centering,
            imperfections,
            texture,
            lidt,
        } = tolerances;
        if let Some(band) = to_next_mm {
            self.thickness(part, face, &format!("{path}.to_next_mm"), band)?;
        }
        if !rows.is_empty() {
            let radius_sampled = match radius_mm {
                Some(band) => self.radius(&format!("{path}.radius_mm"), band, rows)?,
                None => false,
            };
            if let Some(form) = form {
                self.form(part, &format!("{path}.form"), form, rows, radius_sampled)?;
            }
            if let Some(centering) = centering {
                self.centering(part, face, &format!("{path}.centering"), centering, rows)?;
            }
        }
        self.list(
            slope.is_some(),
            NotMapped,
            format!("{path}.slope"),
            "a slope tolerance has no rule that turns it into a surface shape",
        );
        self.list(
            imperfections.is_some(),
            ReportOnly,
            format!("{path}.imperfections"),
            "surface imperfections do not move rays",
        );
        self.list(
            texture.is_some(),
            ReportOnly,
            format!("{path}.texture"),
            "surface texture scatters light, which is not traced",
        );
        self.list(
            lidt.is_some(),
            ReportOnly,
            format!("{path}.lidt"),
            "a damage threshold does not move rays",
        );
        Ok(())
    }

    /// The shape shared by the rows of one surface.
    fn geometry(&self, rows: &[usize]) -> Arc<dyn Geometry> {
        Arc::clone(&self.nominal.surfaces[rows[0]].surface.geometry)
    }

    /// Samples a radius, and says whether it did.
    fn radius(&mut self, path: &str, band: &PlusMinus, rows: &[usize]) -> Result<bool> {
        let geometry = self.geometry(rows);
        let Some(curvature) = geometry.shape().as_ref().and_then(shape::base_curvature) else {
            self.find(
                ToleranceFindingKind::NotMapped,
                path,
                "this shape has no single radius to change",
            );
            return Ok(false);
        };
        if curvature == 0.0 {
            self.find(ToleranceFindingKind::NoEffect, path, "the surface is flat");
            return Ok(false);
        }
        let limits = [band.minus_or_symmetric(), band.plus];
        let radius = 1.0 / curvature;
        if limits
            .iter()
            .any(|limit| (radius + limit) * radius <= 0.0 || !limit.is_finite())
        {
            return Err(Error::InvalidParameter(format!(
                "{path}: a change of {} to {} mm takes the {radius} mm radius through zero",
                limits[0], limits[1]
            )));
        }
        let draw = Draw::Scalar(self.options.radius);
        self.push(
            ToleranceKind::Radius,
            path,
            rows.to_vec(),
            limits,
            "mm",
            draw,
            Effect::Radius,
        )
    }

    /// The diameter a form tolerance is measured over, or a finding.
    fn test_diameter(&mut self, path: &str, area: Option<&TestArea>, row: usize) -> Option<f64> {
        if let Some(area) = area {
            let centred = area.decenter_mm.is_none_or(|centre| centre == [0.0; 2]);
            let diameter = match (&area.shape, area.subaperture_diameter_mm) {
                (Some(ShapeSpec::Circle { radius_mm }), None) => Some(2.0 * radius_mm),
                (None, Some(diameter)) if !area.all_subapertures => Some(diameter),
                _ => None,
            };
            return match diameter {
                Some(diameter) if centred && diameter > 0.0 => {
                    self.find(
                        ToleranceFindingKind::Approximated,
                        format!("{path}.area"),
                        format!("the shape is sized over Ø {diameter} mm and continues smoothly outside it"),
                    );
                    Some(diameter)
                }
                _ => {
                    self.find(
                        ToleranceFindingKind::NotMapped,
                        path,
                        "form over a test area that is not one centred circle has no rule; none of it is sampled",
                    );
                    None
                }
            };
        }
        let surface = &self.nominal.surfaces[row];
        let Some(semi_diameter) = surface.semi_diameter_mm().filter(|r| *r > 0.0) else {
            self.find(
                ToleranceFindingKind::NotMapped,
                path,
                "the surface states no clear aperture, so the form error has no diameter to be sized over",
            );
            return None;
        };
        let round = surface.surface.aperture.as_ref().is_some_and(|aperture| {
            matches!(
                aperture.shape,
                ApertureShape::Circular { .. } | ApertureShape::Annular { .. }
            ) && aperture.decenter_x_mm == 0.0
                && aperture.decenter_y_mm == 0.0
        });
        if !round {
            self.find(
                ToleranceFindingKind::Approximated,
                path,
                format!(
                    "the clear aperture is not a centred circle; the form error is sized over the circle around it, \
                     Ø {} mm",
                    2.0 * semi_diameter
                ),
            );
        }
        Some(2.0 * semi_diameter)
    }

    fn form(
        &mut self,
        part: usize,
        path: &str,
        form: &FormTolerances,
        rows: &[usize],
        radius_sampled: bool,
    ) -> Result<()> {
        use ToleranceFindingKind::DoubleCounted;
        let FormTolerances {
            power_fringes,
            irregularity_fringes,
            rot_sym_fringes,
            power_nm,
            irregularity_nm,
            rot_sym_nm,
            rms_t_nm,
            rms_i_nm,
            rms_a_nm,
            test_wavelength_nm,
            area,
        } = form;
        let heights = [
            (power_fringes, power_nm, "power"),
            (irregularity_fringes, irregularity_nm, "irregularity"),
            (rot_sym_fringes, rot_sym_nm, "rot_sym"),
        ];
        let rms = [(rms_t_nm, "rms_t_nm"), (rms_i_nm, "rms_i_nm"), (rms_a_nm, "rms_a_nm")];
        let stated = heights
            .iter()
            .flat_map(|(fringes, nm, _)| [**fringes, **nm])
            .chain(rms.iter().map(|(value, _)| **value))
            .flatten();
        for value in stated.clone() {
            if !(value.is_finite() && value >= 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "{path}: a form tolerance is a height of zero or more, got {value}"
                )));
            }
        }
        if stated.count() == 0 {
            return Ok(());
        }
        let Some(diameter) = self.test_diameter(path, area.as_ref(), rows[0]) else {
            return Ok(());
        };
        for (fringes, nm, name) in heights {
            self.list(
                fringes.is_some() && nm.is_some(),
                DoubleCounted,
                format!("{path}.{name}_fringes"),
                "the same height is also stated in nm, which is the one used",
            );
        }
        let wavelength = self.parts[part]
            .component
            .conventions
            .test_wavelength_or(*test_wavelength_nm);
        let codes = form.in_nanometres(wavelength);
        let code_path = |name: &str, nm: &Option<f64>| {
            let unit = if nm.is_some() { "nm" } else { "fringes" };
            format!("{path}.{name}_{unit}")
        };

        if heights.iter().any(|(fringes, nm, _)| fringes.is_some() || nm.is_some()) {
            for (value, name) in rms {
                self.list(
                    value.is_some(),
                    DoubleCounted,
                    format!("{path}.{name}"),
                    "the surface also states peak-to-valley heights, which are the ones used",
                );
            }
            if let Some(limit) = codes.power_nm {
                let path = code_path("power", power_nm);
                self.power(&path, limit, Measure::PeakToValley, diameter, rows, radius_sampled)?;
            }
            if let Some(limit) = codes.irregularity_nm {
                let path = code_path("irregularity", irregularity_nm);
                let round = codes.rot_sym_nm.is_none();
                self.irregularity(&path, limit, Measure::PeakToValley, diameter, rows, round)?;
            }
            if let Some(limit) = codes.rot_sym_nm {
                let path = code_path("rot_sym", rot_sym_nm);
                self.spherical(&path, limit, Measure::PeakToValley, diameter, rows)?;
            }
            return Ok(());
        }

        // The three RMS values nest: total ⊇ irregularity ⊇ asymmetry. Each part
        // gets what the next smaller one leaves, so together they reach the callout.
        let remainder = |outer: f64, inner: f64| (outer * outer - inner * inner).max(0.0).sqrt();
        if let Some(limit) = *rms_a_nm {
            let path = format!("{path}.rms_a_nm");
            self.irregularity(&path, limit, Measure::Rms, diameter, rows, false)?;
        }
        if let Some(limit) = *rms_i_nm {
            let path = format!("{path}.rms_i_nm");
            match *rms_a_nm {
                Some(inner) => self.spherical(&path, remainder(limit, inner), Measure::Rms, diameter, rows)?,
                None => self.irregularity(&path, limit, Measure::Rms, diameter, rows, true)?,
            }
        }
        if let Some(limit) = *rms_t_nm {
            let path = format!("{path}.rms_t_nm");
            match rms_i_nm.or(*rms_a_nm) {
                Some(inner) => {
                    let limit = remainder(limit, inner);
                    self.power(&path, limit, Measure::Rms, diameter, rows, radius_sampled)?;
                }
                None if radius_sampled => {
                    self.power(&path, limit, Measure::Rms, diameter, rows, true)?;
                    self.irregularity(&path, limit, Measure::Rms, diameter, rows, true)?;
                }
                None => {
                    // Nothing says how the total divides, so power and irregularity share it.
                    let limit = limit / std::f64::consts::SQRT_2;
                    self.power(&path, limit, Measure::Rms, diameter, rows, false)?;
                    self.irregularity(&path, limit, Measure::Rms, diameter, rows, true)?;
                }
            }
        }
        Ok(())
    }

    /// Form code A: a curvature change whose sag over `diameter` is the callout.
    fn power(
        &mut self,
        path: &str,
        limit_nm: f64,
        measure: Measure,
        diameter: f64,
        rows: &[usize],
        radius_sampled: bool,
    ) -> Result<()> {
        if radius_sampled {
            self.find(
                ToleranceFindingKind::DoubleCounted,
                path,
                "the radius tolerance states the same error, and it is the one sampled",
            );
            return Ok(());
        }
        let geometry = self.geometry(rows);
        if geometry.shape().as_ref().and_then(shape::base_curvature).is_none() {
            self.find(
                ToleranceFindingKind::NotMapped,
                path,
                "this shape has no single curvature to change",
            );
            return Ok(());
        }
        // The height is read as a parabola's, h = Δc·D²/8, whatever the base curvature; on a
        // steep surface the axial sag changes by more (`docs/format-1.md`, fringes).
        // A parabola of height h over the disc has an RMS of h/√12.
        let per_nm = match self.options.power {
            PowerRule::Parabolic => {
                let height = match measure {
                    Measure::PeakToValley => 1.0,
                    Measure::Rms => 12.0_f64.sqrt(),
                };
                8.0 * height * 1e-6 / (diameter * diameter)
            }
            PowerRule::SurfaceNormal => {
                let Some((height, rms)) = shape::normal_departure(&geometry, diameter)? else {
                    self.find(
                        ToleranceFindingKind::NotMapped,
                        path,
                        "the surface does not reach the rim of the test diameter",
                    );
                    return Ok(());
                };
                1e-6 / match measure {
                    Measure::PeakToValley => height,
                    Measure::Rms => rms,
                }
            }
        };
        self.push(
            ToleranceKind::Power,
            path,
            rows.to_vec(),
            [-limit_nm, limit_nm],
            unit_of(measure),
            Draw::Scalar(self.options.form),
            Effect::Curvature(per_nm),
        )?;
        Ok(())
    }

    /// Form code B, in the shape the options ask for. `round` allows it a
    /// rotationally symmetric part.
    fn irregularity(
        &mut self,
        path: &str,
        limit_nm: f64,
        measure: Measure,
        diameter: f64,
        rows: &[usize],
        round: bool,
    ) -> Result<()> {
        let model = self.options.irregularity;
        if !round && model != IrregularityModel::Astigmatism {
            self.find(
                ToleranceFindingKind::Approximated,
                path,
                "primary spherical is left out of this shape: the callout excludes it or states it separately",
            );
        }
        let form = self.options.form;
        // Coefficients in mm for a height of 1 nm.
        let alone = |noll: usize| vec![(noll, 1e-6 / size(&[(noll, 1.0)], measure))];
        let (draw, shapes) = match (model, round) {
            (IrregularityModel::Astigmatism, _) | (IrregularityModel::HalfAstigmatismHalfSpherical, false) => {
                (Draw::Oriented(form), vec![alone(6), alone(5)])
            }
            (IrregularityModel::HalfAstigmatismHalfSpherical, true) => {
                let (astigmatism, spherical) = (alone(6)[0].1, alone(11)[0].1);
                let scale = 1e-6 / size(&[(6, astigmatism), (11, spherical)], measure);
                (
                    Draw::OrientedAndRound(form),
                    vec![
                        vec![(6, astigmatism * scale)],
                        vec![(5, astigmatism * scale)],
                        vec![(11, spherical * scale)],
                    ],
                )
            }
            (IrregularityModel::LowOrderZernike, _) => {
                let terms = if round { SPECTRUM.len() } else { SPECTRUM.len() - 1 };
                (
                    Draw::Spectrum {
                        amplitude: form,
                        terms,
                        rms: measure == Measure::Rms,
                    },
                    SPECTRUM[..terms].iter().map(|&noll| alone(noll)).collect(),
                )
            }
        };
        self.push(
            ToleranceKind::Irregularity,
            path,
            rows.to_vec(),
            [-limit_nm, limit_nm],
            unit_of(measure),
            draw,
            Effect::Zernike {
                norm_radius_mm: 0.5 * diameter,
                shapes,
            },
        )?;
        Ok(())
    }

    /// Form code C: primary spherical.
    fn spherical(&mut self, path: &str, limit_nm: f64, measure: Measure, diameter: f64, rows: &[usize]) -> Result<()> {
        self.push(
            ToleranceKind::RotationalIrregularity,
            path,
            rows.to_vec(),
            [-limit_nm, limit_nm],
            unit_of(measure),
            Draw::Scalar(self.options.form),
            Effect::Zernike {
                norm_radius_mm: 0.5 * diameter,
                shapes: vec![vec![(11, 1e-6 / size(&[(11, 1.0)], measure))]],
            },
        )?;
        Ok(())
    }

    fn centering(&mut self, part: usize, face: usize, path: &str, centering: &Centering, rows: &[usize]) -> Result<()> {
        use ToleranceFindingKind::{Approximated, NoEffect, NotMapped};
        let Centering {
            tilt_arcmin,
            decenter_mm,
            datum_ref,
        } = centering;
        let component = &self.parts[part].component;
        match component.datums.get(datum_ref) {
            None => {
                self.find(
                    NotMapped,
                    path,
                    format!("the datum `{datum_ref}` is not defined, so the error has no axis"),
                );
                return Ok(());
            }
            Some(Datum::SurfaceAxis { surface }) if *surface == face => {
                self.find(NoEffect, path, "the surface is its own datum, so it has no error");
                return Ok(());
            }
            Some(Datum::SurfaceAxis { surface }) => {
                let datum_moves = component
                    .surfaces
                    .get(*surface)
                    .and_then(|surface| surface.tolerances.as_ref()?.centering.as_ref())
                    .is_some_and(|own| {
                        !matches!(component.datums.get(&own.datum_ref),
                            Some(Datum::SurfaceAxis { surface: datum }) if datum == surface)
                    });
                if datum_moves {
                    self.find(
                        Approximated,
                        path,
                        format!(
                            "the datum surface {surface} has a centering error of its own; this one is taken from \
                             its nominal axis"
                        ),
                    );
                }
            }
            Some(Datum::OuterCylinder | Datum::MechanicalAxis | Datum::MountFlange) => {}
        }
        for limit in [tilt_arcmin, decenter_mm].into_iter().flatten() {
            if !(limit.is_finite() && *limit >= 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "{path}: a centering limit is zero or more, got {limit}"
                )));
            }
        }
        let geometry = self.geometry(rows);
        let spherical = shape::is_spherical(geometry.as_ref());
        let flat = spherical && geometry.paraxial_curvature() == 0.0;
        let draw = self.centering_draw();
        if let Some(limit) = *tilt_arcmin {
            let path = format!("{path}.tilt_arcmin");
            self.push(
                ToleranceKind::Tilt,
                &path,
                rows.to_vec(),
                [-limit, limit],
                "arcmin",
                draw,
                Effect::Tilt,
            )?;
        }
        if let Some(limit) = *decenter_mm {
            let path = format!("{path}.decenter_mm");
            if flat {
                self.find(NoEffect, path, "a plane looks the same when it moves sideways");
            } else if spherical && tilt_arcmin.is_some() {
                self.find(
                    ToleranceFindingKind::DoubleCounted,
                    path,
                    "on a sphere the tilt already moves the centre of curvature sideways; only the tilt is sampled",
                );
            } else {
                self.push(
                    ToleranceKind::Decenter,
                    &path,
                    rows.to_vec(),
                    [-limit, limit],
                    "mm",
                    draw,
                    Effect::Decenter,
                )?;
            }
        }
        Ok(())
    }

    fn centering_draw(&self) -> Draw {
        match self.options.centering {
            CenteringSampling::UniformDisc => Draw::Disc,
            CenteringSampling::PerAxis(distribution) => Draw::PerAxis(distribution),
        }
    }

    fn thickness(&mut self, part: usize, face: usize, path: &str, band: &PlusMinus) -> Result<()> {
        let surfaces = &self.parts[part].component.surfaces;
        if face + 1 >= surfaces.len() || surfaces[face].to_next_mm.is_none() {
            self.find(
                ToleranceFindingKind::NoEffect,
                path,
                "no surface of this part follows, so there is no thickness to change",
            );
            return Ok(());
        }
        let Some(gaps) = self.moved_gaps(part, face)? else {
            self.find(
                ToleranceFindingKind::NotMapped,
                path,
                "this thickness moves a surface sideways or reorders the light path, which a gap cannot express",
            );
            return Ok(());
        };
        let mut rows: Vec<usize> = gaps.iter().map(|&(row, _)| row).collect();
        rows.sort_unstable();
        self.push(
            ToleranceKind::Thickness,
            path,
            rows,
            [band.minus_or_symmetric(), band.plus],
            "mm",
            Draw::Scalar(self.options.thickness),
            Effect::Gaps(gaps),
        )?;
        Ok(())
    }

    /// Which gaps of the system change with one thickness, and by how much per
    /// mm. The document itself is changed and placed again, so the answer follows
    /// its placement rules. `None` when more than gaps change.
    fn moved_gaps(&self, part: usize, face: usize) -> Result<Option<Vec<(usize, f64)>>> {
        let step = |step_mm: f64| -> Result<Built> {
            let mut component = self.parts[part].component.clone();
            if let Some(thickness) = &mut component.surfaces[face].to_next_mm {
                *thickness += step_mm;
            }
            (self.rebuild)(part, component)
        };
        // Parts that already touch can only be tried thinner.
        let (changed, step_mm) = match step(THICKNESS_STEP_MM) {
            Ok(built) => (built, THICKNESS_STEP_MM),
            Err(_) => (step(-THICKNESS_STEP_MM)?, -THICKNESS_STEP_MM),
        };
        if changed.faces != self.faces {
            return Ok(None);
        }
        let snap = |share: f64| {
            let whole = share.round();
            if (share - whole).abs() < 1e-7 { whole } else { share }
        };
        let mut gaps = Vec::new();
        for (row, (new, old)) in changed.system.surfaces.iter().zip(&self.nominal.surfaces).enumerate() {
            let place = |place: Option<CoordinateBreak>| {
                let place = place.unwrap_or_default();
                (place.decenter_mm, place.tilt_deg)
            };
            let (new_place, old_place) = (place(new.break_before), place(old.break_before));
            if (new_place.0 - old_place.0).norm() > 1e-9 || (new_place.1 - old_place.1).norm() > 1e-9 {
                return Ok(None);
            }
            if self.added_image && row + 1 == changed.system.len() {
                // The document knows no image, so hold the added one where it was.
                let last = |system: &SequentialSystem| -> Result<_> { Ok(system.frames()?[row]) };
                let (new, old) = (last(&changed.system)?, last(&self.nominal)?);
                gaps.push((row, snap(-(new.origin() - old.origin()).dot(&old.axis()) / step_mm)));
            } else {
                gaps.push((row, snap((new.thickness_mm - old.thickness_mm) / step_mm)));
            }
        }
        gaps.retain(|&(_, share)| share != 0.0);
        Ok(Some(gaps))
    }

    fn centre_thickness(&mut self, part: usize, path: &str, band: &PlusMinus) -> Result<()> {
        use ToleranceFindingKind::{Check, DoubleCounted, NotMapped};
        let surfaces = &self.parts[part].component.surfaces;
        let bands: Vec<Option<&PlusMinus>> = surfaces
            .iter()
            .take(surfaces.len().saturating_sub(1))
            .map(|surface| surface.tolerances.as_ref()?.to_next_mm.as_ref())
            .collect();
        match bands.as_slice() {
            [] => self.find(NotMapped, path, "a part with one surface has no thickness"),
            [None] => self.thickness(part, 0, path, band)?,
            [Some(_)] => self.find(
                DoubleCounted,
                path,
                "the first surface states the same thickness in `to_next_mm`, which is the one sampled",
            ),
            stack if stack.iter().all(Option::is_none) => self.find(
                NotMapped,
                path,
                "the total does not say how the parts of the stack share it; state `to_next_mm` on each surface",
            ),
            stack => {
                let plus: f64 = stack.iter().flatten().map(|band| band.plus).sum();
                let minus: f64 = stack.iter().flatten().map(|band| band.minus_or_symmetric()).sum();
                let (low, high) = (band.minus_or_symmetric(), band.plus);
                let holds = plus <= high + 1e-12 && minus >= low - 1e-12;
                self.find(
                    Check,
                    path,
                    format!(
                        "the thicknesses of the parts add up to {minus:+.4} to {plus:+.4} mm, which {} the total of \
                         {low:+.4} to {high:+.4} mm; only the parts are sampled",
                        if holds { "stays inside" } else { "can exceed" }
                    ),
                );
            }
        }
        Ok(())
    }

    /// Index and Abbe-number tolerances, per gap of the part.
    fn media(&mut self, part: usize) -> Result<()> {
        let parts = self.parts;
        let Part { prefix, component } = &parts[part];
        let bulk = component.medium.tolerances();
        let bulk_path = format!("{prefix}medium.tolerances");
        if let Some(bulk) = bulk {
            self.imperfections(&bulk_path, bulk);
        }
        let mut bulk_used = false;
        for (gap, surface) in component.surfaces.iter().enumerate() {
            let Some(medium) = &surface.medium_after else {
                continue;
            };
            let own = medium.tolerances();
            let shared = bulk.filter(|_| medium.name() == component.medium.name());
            let own_path = format!("{prefix}surfaces[{gap}].medium_after.tolerances");
            if let Some(own) = own {
                self.imperfections(&own_path, own);
            }
            for (value, kind) in [
                (BulkTolerances::index as Pick, ToleranceKind::Index),
                (BulkTolerances::abbe, ToleranceKind::AbbeNumber),
            ] {
                let name = if kind == ToleranceKind::Index {
                    "delta_n"
                } else {
                    "delta_vd_pct"
                };
                let from_gap = own.and_then(value);
                let from_part = shared.and_then(value);
                bulk_used |= from_part.is_some();
                if from_gap.is_some() && from_part.is_some() {
                    self.find(
                        ToleranceFindingKind::DoubleCounted,
                        format!("{bulk_path}.{name}"),
                        format!("surface {gap} states its own value for this glass, which is the one sampled"),
                    );
                }
                let (limit, path) = match (from_gap, from_part) {
                    (Some(limit), _) => (limit, format!("{own_path}.{name}")),
                    (None, Some(limit)) => (limit, format!("{bulk_path}.{name}")),
                    (None, None) => continue,
                };
                self.medium(part, gap, medium, &path, limit, kind)?;
            }
        }
        let stated = bulk.is_some_and(|bulk| bulk.delta_n.is_some() || bulk.delta_vd_pct.is_some());
        self.list(
            stated && !bulk_used,
            ToleranceFindingKind::NoEffect,
            bulk_path,
            "no surface of the part is followed by this medium",
        );
        Ok(())
    }

    fn medium(
        &mut self,
        part: usize,
        gap: usize,
        medium: &MediumRef,
        path: &str,
        limit: f64,
        kind: ToleranceKind,
    ) -> Result<()> {
        // The document writes one signed number for a symmetric band.
        let limit = limit.abs();
        let rows = self.rows_through(part, gap);
        let Some(&first) = rows.first() else {
            self.find(
                ToleranceFindingKind::NoEffect,
                path,
                "the light path does not cross this medium inside the part",
            );
            return Ok(());
        };
        let (unit, effect, shift) = match kind {
            ToleranceKind::Index => ("", Effect::Index, [limit, 0.0]),
            _ => ("%", Effect::AbbeNumber, [0.0, limit]),
        };
        let glass = Arc::clone(&self.nominal.surfaces[first].medium_after);
        if let Err(error) = ShiftedMaterial::from_abbe_shift(glass, shift[0], shift[1]) {
            self.find(ToleranceFindingKind::NotMapped, path, error.to_string());
            return Ok(());
        }
        if self.options.melt == MeltCorrelation::PerGlass {
            let same = self.glasses.iter().find_map(|(index, glass)| {
                let other = &self.tolerances[*index];
                (glass == medium.name() && other.kind == kind && other.plus == limit).then_some(*index)
            });
            if let Some(index) = same {
                self.tolerances[index].surfaces.extend(rows);
                return Ok(());
            }
            if self
                .glasses
                .iter()
                .any(|(index, glass)| glass == medium.name() && self.tolerances[*index].kind == kind)
            {
                self.find(
                    ToleranceFindingKind::Approximated,
                    path,
                    "another part states a different limit for this glass, so the two are drawn separately",
                );
            }
        }
        let draw = Draw::Scalar(self.options.material);
        if self.push(kind, path, rows, [-limit, limit], unit, draw, effect)? {
            self.glasses.push((self.tolerances.len() - 1, medium.name().to_owned()));
        }
        Ok(())
    }

    /// Reports the parts of a glass callout that do not shift the index.
    fn imperfections(&mut self, path: &str, bulk: &BulkTolerances) {
        let BulkTolerances {
            imperfections,
            delta_n: _,
            delta_vd_pct: _,
            lot_variation_n,
            lot_variation_vd_pct,
            blank,
        } = bulk;
        self.list(
            *imperfections != MaterialImperfections::default(),
            ToleranceFindingKind::ReportOnly,
            path.to_owned(),
            "stress, bubbles, inhomogeneity and striae do not move rays in this model",
        );
        self.list(
            blank.is_some(),
            ToleranceFindingKind::ReportOnly,
            format!("{path}.blank"),
            "the raw blank is not the finished part",
        );
        for (value, name) in [
            (lot_variation_n, "lot_variation_n"),
            (lot_variation_vd_pct, "lot_variation_vd_pct"),
        ] {
            self.list(
                value.is_some(),
                ToleranceFindingKind::NotMapped,
                format!("{path}.{name}"),
                "the spread inside a delivery lot is not sampled, only the tolerance of each part",
            );
        }
    }

    /// Reports the tolerances an assembly states about itself as a whole.
    fn assembly(&mut self, assembly: &AssemblyDocument) {
        if let Some(AssemblyTolerances { wavefront: Some(_) }) = &assembly.tolerances {
            self.find(
                ToleranceFindingKind::NotMapped,
                "tolerances.wavefront",
                "a wavefront requirement on the assembly does not say which part is wrong",
            );
        }
    }
}

/// Reads one of the two sampled numbers of a glass callout.
type Pick = fn(&BulkTolerances) -> Option<f64>;

/// The two sampled numbers, as functions so one loop can handle both.
trait SampledGlass {
    fn index(&self) -> Option<f64>;
    fn abbe(&self) -> Option<f64>;
}

impl SampledGlass for BulkTolerances {
    fn index(&self) -> Option<f64> {
        self.delta_n
    }

    fn abbe(&self) -> Option<f64> {
        self.delta_vd_pct
    }
}

fn size(terms: &[(usize, f64)], measure: Measure) -> f64 {
    match measure {
        Measure::PeakToValley => shape::peak_to_valley(terms),
        Measure::Rms => shape::rms(terms),
    }
}

fn unit_of(measure: Measure) -> &'static str {
    match measure {
        Measure::PeakToValley => "nm PV",
        Measure::Rms => "nm RMS",
    }
}

/// The system with a flat image plane at its paraxial focus.
fn with_focus_image(system: SequentialSystem, wavelength_nm: f64) -> Result<SequentialSystem> {
    let paraxial = ParaxialSystem::new(&system.resolve()?, wavelength_nm)?;
    let after: f64 = system
        .surfaces
        .iter()
        .rposition(|surface| surface.role.is_optical())
        .map_or(0.0, |last| {
            let rest = &system.surfaces[last..system.len() - 1];
            rest.iter().map(|surface| surface.thickness_mm).sum()
        });
    match paraxial.bfl().map(|bfl| bfl - after) {
        Some(distance_mm) if distance_mm.is_finite() && distance_mm >= 0.0 => {
            Ok(system.with_image_plane(distance_mm, None)?)
        }
        _ => Err(Error::InvalidParameter(
            "the document states no image and the system has no focus behind its last surface to put one at".into(),
        )),
    }
}

impl fmt::Display for ToleranceFinding {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.path, self.detail)
    }
}
