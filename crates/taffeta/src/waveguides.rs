//! Waveguide builders over [`taffeta_waveguide`].
//!
//! Two convenience constructors, one per AR-combiner family:
//!
//! - [`diffractive_slab`] — a grating in-coupler and one or more grating
//!   out-couplers on the faces of a slab, from the grating period, the patch
//!   sizes and the positions;
//! - [`reflective_slab`] — a cascade of tilted partial mirrors embedded in a
//!   slab, from the mirror positions, sizes and reflectances.
//!
//! Both take a [`SlabMedia`] (the plate's material and the surrounding one) and
//! build the scene with [`SlabBuilder`] and [`CascadeBuilder`] as they are: this
//! module only fills in the grating regions, the mirror stack and the media. The
//! engines stay the waveguide crate's, so a built [`Plate`] or [`Cascade`] is
//! traced with its own [`Tracer`](taffeta_waveguide::Tracer), its own
//! [`SourceGrid`](taffeta_waveguide::SourceGrid) and its own
//! [`Eyebox`](taffeta_waveguide::Eyebox).
//!
//! # Conventions
//!
//! The slab occupies local `z ∈ [0, thickness]`, its faces are rectangles of
//! `half_width × half_height` about the local origin, and a region's centre is
//! in the face's own (x, y). A grating's order sign follows the grating vector
//! the [`taffeta_waveguide`] engine uses: with the vector along +x, the
//! in-coupler launches the guided order `+1` and the out-coupler takes `−1` of
//! its own vector. Both are the design's to set; the defaults are the ones a
//! coplanar in-coupler/out-coupler pair needs.
//!
//! A mirror is an ideal [`IdealCoating::splitter`]: its reflectance is the power
//! share it reflects, independent of angle, wavelength and polarization. A
//! designed multilayer is a [`taffeta_coatings`] stack built by the caller and
//! handed to [`MirrorPlane::coating`].
//!
//! # Reading the energy back
//!
//! A built [`Plate`] or [`Cascade`] is traced with
//! [`Tracer`](taffeta_waveguide::Tracer) and read with
//! [`Eyebox`](taffeta_waveguide::Eyebox), as in the waveguide crate's own
//! studies. One caveat belongs to the eyebox rather than to the builders: its
//! window has to be **at least the detector surface's own aperture**. A hit
//! inside the aperture but outside the window is booked twice by the
//! accumulator — once in the delivered energy and once as
//! [`Eyebox::outside`](taffeta_waveguide::Eyebox::outside) — so
//! [`Eyebox::closes`](taffeta_waveguide::Eyebox::closes) only closes when
//! nothing falls outside the window.

use std::sync::Arc;

use taffeta_core::coating::IdealCoating;
use taffeta_core::material::{Material, MaterialLibrary, Vacuum};
use taffeta_core::{Aperture, Vec2, Vec3};
use taffeta_waveguide::equal_output_reflectances;
use taffeta_waveguide::{
    Cascade, CascadeBuilder, EdgeWalls, Face, GratingSpec, MirrorSpec, Plate, SlabBuilder,
};

use crate::error::{Error, Result};

/// The two media a slab sits between.
#[derive(Debug, Clone)]
pub struct SlabMedia {
    /// The material between the faces.
    pub plate: Arc<dyn Material>,
    /// The material outside.
    pub ambient: Arc<dyn Material>,
}

impl SlabMedia {
    /// A slab of `plate` in `ambient`.
    #[must_use]
    pub fn new(plate: Arc<dyn Material>, ambient: Arc<dyn Material>) -> Self {
        Self { plate, ambient }
    }

    /// A slab of a catalogue glass in vacuum.
    ///
    /// # Errors
    /// [`Error::UnknownGlass`] when the catalogue does not hold the glass.
    pub fn of_glass(catalogue: &MaterialLibrary, glass: &str) -> Result<Self> {
        let plate = catalogue.get(glass).ok_or_else(|| Error::UnknownGlass {
            surface: 0,
            name: glass.to_string(),
            suggestion: catalogue.closest_name(glass).map(str::to_string),
        })?;
        Ok(Self::new(plate, Arc::new(Vacuum)))
    }

    /// A slab of a glass of constant index `n` in vacuum, for a study that does
    /// not want dispersion.
    #[must_use]
    pub fn of_index(n: f64) -> Self {
        Self::new(
            Arc::new(taffeta_core::material::Constant::real(
                format!("plate n={n}"),
                n,
            )),
            Arc::new(Vacuum),
        )
    }
}

/// One grating patch on a face: where it is, how big, which order it couples.
#[derive(Debug, Clone, PartialEq)]
pub struct CouplerRegion {
    /// Centre of the patch in the face's local (x, y), mm.
    pub center_mm: Vec2,
    /// Half-width of the patch along x, mm.
    pub half_width_mm: f64,
    /// Half-height of the patch along y, mm.
    pub half_height_mm: f64,
    /// Direction of the grating vector, radians from local +x.
    pub azimuth_rad: f64,
    /// The diffraction order the coupler works in.
    pub order: i32,
    /// The power share that order takes.
    pub efficiency: f64,
}

impl CouplerRegion {
    /// A patch centred at `(x, y)` mm, `half_width × half_height` mm, working in
    /// order −1 with an efficiency of 0.5.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when a size is not positive and finite or a
    /// centre is not finite.
    pub fn new(
        center_x_mm: f64,
        center_y_mm: f64,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> Result<Self> {
        let region = Self {
            center_mm: Vec2::new(center_x_mm, center_y_mm),
            half_width_mm,
            half_height_mm,
            azimuth_rad: 0.0,
            order: -1,
            efficiency: 0.5,
        };
        region.check()?;
        Ok(region)
    }

    /// Sets the grating vector's direction, radians from local +x.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the angle is not finite.
    pub fn azimuth_rad(mut self, azimuth_rad: f64) -> Result<Self> {
        if !azimuth_rad.is_finite() {
            return Err(Error::InvalidParameter(
                "a grating azimuth must be finite".into(),
            ));
        }
        self.azimuth_rad = azimuth_rad;
        Ok(self)
    }

    /// Sets the order the coupler works in and the power share it takes.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the efficiency is not inside `[0, 1]`.
    pub fn order(mut self, order: i32, efficiency: f64) -> Result<Self> {
        if !(efficiency.is_finite() && (0.0..=1.0).contains(&efficiency)) {
            return Err(Error::InvalidParameter(format!(
                "a grating efficiency is a power share in [0, 1], got {efficiency}"
            )));
        }
        self.order = order;
        self.efficiency = efficiency;
        Ok(self)
    }

    /// Checks the region against itself.
    fn check(&self) -> Result<()> {
        if !(self.center_mm.x.is_finite() && self.center_mm.y.is_finite()) {
            return Err(Error::InvalidParameter(
                "a grating patch's centre must be finite".into(),
            ));
        }
        for (name, size) in [
            ("half-width", self.half_width_mm),
            ("half-height", self.half_height_mm),
        ] {
            if !(size.is_finite() && size > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "a grating patch's {name} must be positive and finite, got {size}"
                )));
            }
        }
        Ok(())
    }

    /// The grating region this patch installs on a face of a slab whose
    /// gratings share `period_mm`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the period is not positive and finite,
    /// and the engine's own errors for the footprint.
    pub fn grating(&self, period_mm: f64) -> Result<GratingSpec> {
        self.check()?;
        let footprint = Aperture::rectangular(self.half_width_mm, self.half_height_mm)
            .decentered(self.center_mm.x, self.center_mm.y);
        Ok(GratingSpec::with_table(
            footprint,
            period_mm,
            self.azimuth_rad,
            vec![(self.order, self.efficiency)],
        )?)
    }
}

/// A diffractive slab: in-coupler on one face, out-couplers on the other.
#[derive(Debug, Clone)]
pub struct DiffractiveSlabSpec {
    /// Plate thickness in mm.
    pub thickness_mm: f64,
    /// Face half-width in mm.
    pub half_width_mm: f64,
    /// Face half-height in mm.
    pub half_height_mm: f64,
    /// The period every grating in the design shares, in mm.
    pub period_mm: f64,
    /// The in-coupler's patch.
    pub in_coupler: CouplerRegion,
    /// The face the in-coupler sits on.
    pub in_face: Face,
    /// The out-couplers, in the order they take the guided beam.
    pub out_couplers: Vec<CouplerRegion>,
    /// The face the out-couplers sit on.
    pub out_face: Face,
    /// The edge treatment of the four side walls.
    pub walls: EdgeWalls,
    /// Name prefix of the built surfaces.
    pub name: String,
}

impl DiffractiveSlabSpec {
    /// A slab of `thickness_mm` whose gratings share `period_mm`, sized 20 × 10
    /// mm, with the in-coupler on the bottom face and one out-coupler on the
    /// top.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the thickness or the period is not
    /// positive and finite.
    pub fn new(thickness_mm: f64, period_mm: f64) -> Result<Self> {
        for (name, value) in [("thickness", thickness_mm), ("grating period", period_mm)] {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "a diffractive slab needs a positive finite {name}, got {value}"
                )));
            }
        }
        Ok(Self {
            thickness_mm,
            half_width_mm: 10.0,
            half_height_mm: 5.0,
            period_mm,
            // The coplanar pair: the in-coupler launches the guided order +1,
            // the out-coupler takes −1 of its own vector.
            in_coupler: CouplerRegion::new(0.0, 0.0, 2.0, 4.0)?.order(1, 0.5)?,
            in_face: Face::Bottom,
            out_couplers: vec![CouplerRegion::new(0.0, 0.0, 6.0, 4.0)?.order(-1, 0.5)?],
            out_face: Face::Top,
            walls: EdgeWalls::absorbing(),
            name: "slab".to_string(),
        })
    }

    /// Sets the face half-sizes in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when a size is not positive and finite.
    pub fn size(mut self, half_width_mm: f64, half_height_mm: f64) -> Result<Self> {
        for (name, value) in [
            ("half-width", half_width_mm),
            ("half-height", half_height_mm),
        ] {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "a diffractive slab's {name} must be positive and finite, got {value}"
                )));
            }
        }
        self.half_width_mm = half_width_mm;
        self.half_height_mm = half_height_mm;
        Ok(self)
    }

    /// Sets the in-coupler's patch and the face it sits on.
    #[must_use]
    pub fn in_coupler(mut self, region: CouplerRegion, face: Face) -> Self {
        self.in_coupler = region;
        self.in_face = face;
        self
    }

    /// Replaces the out-couplers with one patch on `face`.
    #[must_use]
    pub fn out_coupler(mut self, region: CouplerRegion, face: Face) -> Self {
        self.out_couplers = vec![region];
        self.out_face = face;
        self
    }

    /// Appends one more out-coupler patch.
    #[must_use]
    pub fn out_coupler_region(mut self, region: CouplerRegion) -> Self {
        self.out_couplers.push(region);
        self
    }

    /// Sets the edge treatment of the four side walls.
    #[must_use]
    pub fn walls(mut self, walls: EdgeWalls) -> Self {
        self.walls = walls;
        self
    }

    /// Sets the name prefix of the built surfaces.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }
}

/// Builds a diffractive slab: the scene with its two faces, its grating regions
/// and its four edge walls.
///
/// # Errors
/// [`Error::InvalidParameter`] when a grating patch does not lie on its face,
/// and the waveguide engine's own errors for a period, a footprint or a frame.
pub fn diffractive_slab(media: &SlabMedia, spec: &DiffractiveSlabSpec) -> Result<Plate> {
    if spec.out_couplers.is_empty() {
        return Err(Error::InvalidParameter(
            "a diffractive slab needs at least one out-coupler".into(),
        ));
    }
    for (region, face, label) in core::iter::once((&spec.in_coupler, spec.in_face, "in-coupler"))
        .chain(spec.out_couplers.iter().map(|region| (region, spec.out_face, "out-coupler")))
    {
        check_on_face(region, face, spec.half_width_mm, spec.half_height_mm, label)?;
    }
    let mut builder = SlabBuilder::new(
        Arc::clone(&media.plate),
        Arc::clone(&media.ambient),
        spec.thickness_mm,
    )?
    .size(spec.half_width_mm, spec.half_height_mm)?
    .named(spec.name.clone())
    .walls(spec.walls.clone())
    .region(spec.in_face, spec.in_coupler.grating(spec.period_mm)?);
    for region in &spec.out_couplers {
        builder = builder.region(spec.out_face, region.grating(spec.period_mm)?);
    }
    Ok(builder.build()?)
}

/// A grating patch has to lie inside the face it is written on, or no ray ever
/// meets it and the design silently delivers nothing.
fn check_on_face(
    region: &CouplerRegion,
    face: Face,
    half_width_mm: f64,
    half_height_mm: f64,
    label: &str,
) -> Result<()> {
    let inside_x = region.center_mm.x.abs() + region.half_width_mm <= half_width_mm + 1e-12;
    let inside_y = region.center_mm.y.abs() + region.half_height_mm <= half_height_mm + 1e-12;
    if inside_x && inside_y {
        return Ok(());
    }
    Err(Error::InvalidParameter(format!(
        "the {label} patch centred at ({}, {}) mm reaches outside the {face:?} face of {half_width_mm} \
         × {half_height_mm} mm",
        region.center_mm.x, region.center_mm.y
    )))
}

/// One partial mirror inside a slab.
#[derive(Debug, Clone)]
pub struct MirrorPlane {
    /// Centre in the scene's global mm.
    pub center_mm: Vec3,
    /// Half-width along the mirror's local x, mm.
    pub half_width_mm: f64,
    /// Half-height along its local y, mm.
    pub half_height_mm: f64,
    /// Euler tilts about the global x, y and z axes, in degrees. The default
    /// `(0, 45, 0)` is the 45° splitter that sends a beam travelling along +z
    /// toward −x.
    pub tilt_deg: (f64, f64, f64),
    /// The stack that splits the beam; [`IdealCoating::splitter`] unless the
    /// caller replaces it.
    pub coating: Arc<dyn taffeta_core::Coating>,
}

impl MirrorPlane {
    /// A 45° splitter of `half_width × half_height` mm at `center` reflecting
    /// 30 % of the power it meets.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when a size is not positive and finite or the
    /// centre is not finite.
    pub fn new(center_mm: Vec3, half_width_mm: f64, half_height_mm: f64) -> Result<Self> {
        let mirror = Self {
            center_mm,
            half_width_mm,
            half_height_mm,
            tilt_deg: (0.0, 45.0, 0.0),
            coating: Arc::new(IdealCoating::splitter(0.3)),
        };
        mirror.check()?;
        Ok(mirror)
    }

    /// Sets the Euler tilts in degrees.
    #[must_use]
    pub fn tilted(mut self, tilt_deg: (f64, f64, f64)) -> Self {
        self.tilt_deg = tilt_deg;
        self
    }

    /// Sets the ideal reflectance, the share of the power it reflects.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the reflectance is not inside `[0, 1]`.
    pub fn reflectance(mut self, reflectance: f64) -> Result<Self> {
        if !(reflectance.is_finite() && (0.0..=1.0).contains(&reflectance)) {
            return Err(Error::InvalidParameter(format!(
                "a mirror reflectance is a power share in [0, 1], got {reflectance}"
            )));
        }
        self.coating = Arc::new(IdealCoating::splitter(reflectance));
        Ok(self)
    }

    /// Uses a coat the caller built — a [`taffeta_coatings`] stack, for one.
    #[must_use]
    pub fn coating(mut self, coating: Arc<dyn taffeta_core::Coating>) -> Self {
        self.coating = coating;
        self
    }

    /// Checks the mirror against itself.
    fn check(&self) -> Result<()> {
        if !self.center_mm.iter().all(|value| value.is_finite()) {
            return Err(Error::InvalidParameter(
                "a mirror's centre must be finite".into(),
            ));
        }
        for (name, size) in [
            ("half-width", self.half_width_mm),
            ("half-height", self.half_height_mm),
        ] {
            if !(size.is_finite() && size > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "a mirror's {name} must be positive and finite, got {size}"
                )));
            }
        }
        Ok(())
    }

    /// The engine's spec for this mirror.
    fn spec(&self) -> Result<MirrorSpec> {
        self.check()?;
        Ok(MirrorSpec::new(
            self.center_mm,
            self.half_width_mm,
            self.half_height_mm,
            self.tilt_deg,
            Arc::clone(&self.coating),
        )?)
    }
}

/// A reflective slab: a cascade of tilted partial mirrors inside a slab.
#[derive(Debug, Clone)]
pub struct ReflectiveSlabSpec {
    /// Plate thickness in mm.
    pub thickness_mm: f64,
    /// Face half-width in mm.
    pub half_width_mm: f64,
    /// Face half-height in mm.
    pub half_height_mm: f64,
    /// The mirrors, in the order the beam meets them.
    pub mirrors: Vec<MirrorPlane>,
    /// Name prefix of the built surfaces.
    pub name: String,
}

impl ReflectiveSlabSpec {
    /// A 20 × 20 × 10 mm slab of `thickness_mm` with no mirror yet.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when the thickness is not positive and
    /// finite.
    pub fn new(thickness_mm: f64) -> Result<Self> {
        if !(thickness_mm.is_finite() && thickness_mm > 0.0) {
            return Err(Error::InvalidParameter(format!(
                "a reflective slab needs a positive finite thickness, got {thickness_mm}"
            )));
        }
        Ok(Self {
            thickness_mm,
            half_width_mm: 10.0,
            half_height_mm: 10.0,
            mirrors: Vec::new(),
            name: "cascade".to_string(),
        })
    }

    /// Sets the face half-sizes in mm.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] when a size is not positive and finite.
    pub fn size(mut self, half_width_mm: f64, half_height_mm: f64) -> Result<Self> {
        for (name, value) in [
            ("half-width", half_width_mm),
            ("half-height", half_height_mm),
        ] {
            if !(value.is_finite() && value > 0.0) {
                return Err(Error::InvalidParameter(format!(
                    "a reflective slab's {name} must be positive and finite, got {value}"
                )));
            }
        }
        self.half_width_mm = half_width_mm;
        self.half_height_mm = half_height_mm;
        Ok(self)
    }

    /// Appends a mirror.
    #[must_use]
    pub fn mirror(mut self, mirror: MirrorPlane) -> Self {
        self.mirrors.push(mirror);
        self
    }

    /// Appends `count` parallel 45° splitters on a pitch, with the reflectances
    /// that make every reflected beam carry an equal share
    /// ([`equal_output_reflectances`]).
    ///
    /// `first_z_mm` is the first mirror's centre along z and `pitch_x_mm` the
    /// steps along x between mirrors — a cascade is staggered along the beam so
    /// that the beam one mirror reflects clears the next.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for a zero count, a non-finite position or a
    /// mirror size of zero.
    pub fn cascade(
        mut self,
        count: usize,
        first_z_mm: f64,
        pitch_x_mm: f64,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> Result<Self> {
        if count == 0 {
            return Err(Error::InvalidParameter(
                "a cascade needs at least one mirror".into(),
            ));
        }
        if !(first_z_mm.is_finite() && pitch_x_mm.is_finite()) {
            return Err(Error::InvalidParameter(
                "a cascade's position and pitch must be finite".into(),
            ));
        }
        for (index, reflectance) in equal_output_reflectances(count).into_iter().enumerate() {
            #[allow(clippy::cast_precision_loss)]
            let x = pitch_x_mm * index as f64;
            let mirror = MirrorPlane::new(Vec3::new(x, 0.0, first_z_mm), half_width_mm, half_height_mm)?
                .reflectance(reflectance)?;
            self.mirrors.push(mirror);
        }
        Ok(self)
    }

    /// Sets the name prefix of the built surfaces.
    #[must_use]
    pub fn named(mut self, name: impl Into<String>) -> Self {
        self.name = name.into();
        self
    }
}

/// Builds a reflective slab: the two faces and the embedded mirrors between
/// them.
///
/// # Errors
/// [`Error::InvalidParameter`] for a mirror outside the plate, and the waveguide
/// engine's own errors for a size or a frame.
pub fn reflective_slab(media: &SlabMedia, spec: &ReflectiveSlabSpec) -> Result<Cascade> {
    if spec.mirrors.is_empty() {
        return Err(Error::InvalidParameter(
            "a reflective slab needs at least one mirror".into(),
        ));
    }
    for mirror in &spec.mirrors {
        let z = mirror.center_mm.z;
        if !(z > 0.0 && z < spec.thickness_mm) {
            return Err(Error::InvalidParameter(format!(
                "a mirror at z = {z} mm is not inside a plate of {} mm",
                spec.thickness_mm
            )));
        }
    }
    let mut builder = CascadeBuilder::new(
        Arc::clone(&media.plate),
        Arc::clone(&media.ambient),
        spec.thickness_mm,
    )?
    .size(spec.half_width_mm, spec.half_height_mm)?
    .named(spec.name.clone());
    for mirror in &spec.mirrors {
        builder = builder.mirror(mirror.spec()?);
    }
    Ok(builder.build()?)
}
