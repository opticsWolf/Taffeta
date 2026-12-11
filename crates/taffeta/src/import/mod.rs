//! A design file becomes a traceable sequential system.
//!
//! [`from_zmx`] takes the text of a Zemax `.zmx` file — or [`from_model`] an
//! already-parsed [`FormatOpticalSystem`] — and returns
//!
//! ```text
//! FormatOpticalSystem ──► SequentialSystem + FieldGroup + wavelengths + ImportReport
//! ```
//!
//! # What the conversion does
//!
//! - **Units.** The reader has already applied the file's `UNIT` to every
//!   length, curvature and asphere coefficient, so the model and the system are
//!   in millimetres whatever the file declared. The four `unit_*` fixtures are
//!   the regression for that.
//! - **Rows.** The object surface becomes the [`Conjugate`] and the object
//!   medium; each surface after it becomes one [`Row`], so a row index is the
//!   file's `SURF` number minus one.
//! - **Radii, thicknesses, conics, aspheres.** A zero curvature is the plane the
//!   row model writes as `0.0`. An `EVENASPH` surface's `PARM 1` … `PARM 8` are
//!   the coefficients of r⁴ … r¹⁸ and go to [`Row::even_asphere`] behind a
//!   leading zero, because that setter's terms start at r².
//! - **Gratings.** A `DGRATING` surface becomes a row carrying
//!   [`Grating::new`] with the period its line density implies (`PARM 1` in
//!   lines per micrometre) and the order the file asks for (`PARM 2`), so the
//!   trace follows that order with `taffeta_core`'s diffractive interaction. The
//!   orders either side of it are not emitted, which is reported: a file gives
//!   no efficiency model, so the grating is ideal and sends all its power into
//!   the one order.
//! - **Glasses.** A name the catalogue holds — ignoring case, and through its
//!   aliases — is used as it is. A name it does not hold is modelled from the
//!   file's `n_d`/`V_d` hints (or as a constant index when only `n_d` is given)
//!   and reported as [`ImportWarningKind::GlassModelled`]; with neither hint the
//!   import fails with [`Error::UnknownGlass`], because turning the glass into
//!   air would silently trace another system.
//! - **Mirrors.** `GLAS MIRROR` is [`Row::mirror`], and the sequential model may
//!   or may not fold the axis after it — see *Return paths* below. A mirror
//!   returns the ray into the medium it came from, which is what the row model
//!   builds for a mirror row.
//! - **Coordinate breaks.** A `COORDBRK` surface carries no optical power, so it
//!   does not become an optical row: its tilt and decenter are folded onto the
//!   next surface's vertex ([`Row::tilt_deg`], [`Row::decenter_mm`]), which is
//!   where the sequential model applies a break. A break that carries a
//!   thickness of its own is the exception, because its gap has to run along the
//!   frame the break just turned: that surface becomes a reference row of its
//!   own ([`Row::dummy`], [`SurfaceRole::Dummy`]), which is exact. The sum of
//!   several breaks onto one vertex is reported, as it is exact only for
//!   rotations about a single axis.
//! - **Clear apertures.** A `DIAM` becomes the row's semi-diameter, a `CLAP`
//!   replaces it with the file's own [`Aperture`], and a floating aperture
//!   (`FLAP`) marks the row for
//!   [`SequentialSystem::solve_semi_diameters`].
//! - **The pupil.** `ENPD` is the entrance pupil diameter, which is what
//!   defines the pupil in a Zemax file, so it replaces the stop's clear
//!   semi-diameter with half of it; a disagreement with the file's own `DIAM` on
//!   the stop is reported. `FNUM` is carried, not applied.
//! - **The image.** A last surface that is a plane, carries no glass and is not
//!   the stop is marked [`SurfaceRole::Image`], so a back focal distance is
//!   measured from the last optical surface and a spot is read where the file
//!   puts the image.
//! - **Fields.** `FTYP 0` (`ANGLE`) is an angular field and `FTYP 1`
//!   (`OBJ_HEIGHT`) an object height. An image-height field (`FTYP 2`, `FTYP 3`)
//!   is converted to the angle whose paraxial chief ray lands at that height,
//!   `θ = atan(h / EFL)`, and reported; a theodolite angle is read as an angle
//!   pair, also reported.
//!
//! # Return paths
//!
//! Zemax writes a double pass — light that a mirror turns around, travelling
//! back through the surfaces it came through — with negative thicknesses after
//! the reflection, and a return `COORDBRK` that turns the frame so the next leg
//! carries on in the file's own axes. Both are imported as they stand:
//!
//! - a negative thickness is kept, and the stack is then written "as it says":
//!   `SequentialSystem::folds_at_mirrors` is `false`, so the rows keep the axes
//!   the file gives them and the light runs backwards along them after a mirror
//!   (`ResolvedSurface::reversed`);
//! - a break that carries a thickness becomes a reference row, so its gap runs
//!   along the frame the break turned rather than along the previous vertex's;
//! - a negative thickness before the first reflection is still refused: nothing
//!   has turned the light around, so the next surface would sit behind the ray.
//!
//! The two layouts `one_mirror_up_45deg.zmx` and `simple_fold_mirror_up.zmx` are
//! the regression for this: they import to the file's own vertex chain, and a
//! ray launched at `(x, y)` lands at `(x, y)` on the image plane, because a pair
//! of flat 45° mirrors is an afocal unit-magnification relay.
//!
//! # What it refuses
//!
//! A file the sequential model cannot trace is an error naming the surface
//! rather than a quietly different system: a negative thickness before any
//! reflection, an infinite thickness with surfaces behind it, a glass with
//! neither a catalogue entry nor an index hint, a field coordinate type this
//! crate does not name, or a surface table with nothing after the object.
//! Everything else that had to be approximated is a warning in the returned
//! [`ImportReport`], never a silent drop.
//!
//! [`Aperture`]: taffeta_core::Aperture

use std::path::Path;
use std::sync::Arc;

use taffeta_core::material::{Material, MaterialLibrary, Vacuum};
use taffeta_core::types::Vec3;
use taffeta_core::Aperture;
use taffeta_io::FormatGlass;
use taffeta_io::model::{
    FieldType, FormatOpticalSystem, FormatSurface, FormatWavelength, SurfaceType,
};
use taffeta_seq::builder::{Grating, Row, SystemBuilder};
use taffeta_seq::{Conjugate, Field, FieldGroup, SeqSurface, SequentialSystem, SurfaceRole};

pub mod glass;
pub mod report;

pub use glass::{GlassSource, ResolvedGlass, UnknownGlass};
pub use report::{ImportReport, ImportWarning, ImportWarningKind};

use crate::error::{Error, Result};

/// The pupil data a file declares.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct ImportedAperture {
    /// Entrance pupil diameter in mm (`ENPD`), when the file gives one.
    pub entrance_pupil_diameter_mm: Option<f64>,
    /// Working f-number (`FNUM`). Carried for comparison; the pupil is the
    /// entrance pupil diameter.
    pub f_number: Option<f64>,
    /// Index in the returned system's stack of the row flagged as the stop.
    pub stop_index: Option<usize>,
}

/// A design read out of a file, ready to trace.
#[derive(Debug, Clone)]
pub struct ImportedSystem {
    /// The design name the file gives, empty when it gives none.
    pub name: String,
    /// The prescription, stop and image roles included.
    pub system: SequentialSystem,
    /// The fields the file declares, converted to [`Field`]s.
    pub fields: FieldGroup,
    /// The wavelengths the file declares, in nanometres with their weights.
    pub wavelengths: Vec<FormatWavelength>,
    /// Index in [`ImportedSystem::wavelengths`] of the primary wavelength.
    pub primary_wavelength_index: usize,
    /// The pupil the file declares.
    pub aperture: ImportedAperture,
    /// Everything the conversion approximated, and everything the reader
    /// preserved instead of interpreting.
    pub report: ImportReport,
}

impl ImportedSystem {
    /// The wavelengths in nanometres, in the file's order.
    #[must_use]
    pub fn wavelengths_nm(&self) -> Vec<f64> {
        self.wavelengths.iter().map(|w| w.nanometres).collect()
    }

    /// The wavelength the file marks primary, or the first one.
    #[must_use]
    pub fn primary_wavelength_nm(&self) -> Option<f64> {
        self.wavelengths
            .get(self.primary_wavelength_index)
            .map(|w| w.nanometres)
    }
}

/// Reads a design from the text of a `.zmx` file.
///
/// # Errors
/// [`Error::Format`] when the text is not a readable sequential file, plus the
/// errors of [`from_model`].
pub fn from_zmx(text: &str, catalogue: &MaterialLibrary) -> Result<ImportedSystem> {
    let model = taffeta_io::zmx::read(text)?;
    from_model(&model, catalogue)
}

/// Reads a design from the bytes of a file, decoding them first.
///
/// Files that a Windows tool writes are UTF-16 as often as UTF-8, so the bytes
/// go through [`taffeta_io::text::decode`] rather than straight into the parser.
///
/// # Errors
/// [`Error::Decode`] when the bytes are not text, plus the errors of
/// [`from_zmx`].
pub fn from_zmx_bytes(bytes: &[u8], catalogue: &MaterialLibrary) -> Result<ImportedSystem> {
    let text = taffeta_io::text::decode(bytes)?;
    from_zmx(&text, catalogue)
}

/// Reads a design from a `.zmx` file on disk.
///
/// # Errors
/// [`Error::Io`] when the file cannot be read, plus the errors of
/// [`from_zmx_bytes`].
pub fn from_zmx_file(path: impl AsRef<Path>, catalogue: &MaterialLibrary) -> Result<ImportedSystem> {
    let path = path.as_ref();
    let bytes = std::fs::read(path).map_err(|error| Error::Io {
        path: path.display().to_string(),
        message: error.to_string(),
    })?;
    from_zmx_bytes(&bytes, catalogue)
}

/// Converts a parsed design into a sequential system, its fields and its
/// wavelengths.
///
/// The catalogue is not modified: a glass the conversion has to model is
/// registered in a copy of it under the name the file writes, so the built
/// system carries the modelled material.
///
/// # Errors
/// [`Error::InvalidParameter`] when the file is not a sequential prescription
/// this model can express — no surface after the object, a negative thickness
/// before any reflection, an infinite thickness with surfaces behind it, no
/// wavelength, an unnamed field type — [`Error::UnknownGlass`] for a glass with
/// neither a catalogue entry nor an index hint, and the builder's and core's
/// errors while the rows are built.
pub fn from_model(model: &FormatOpticalSystem, catalogue: &MaterialLibrary) -> Result<ImportedSystem> {
    let mut report = ImportReport::new();
    for warning in &model.warnings {
        report.carry(warning);
    }
    let mut catalogue = catalogue.clone();

    let Some((object_surface, rows)) = model.surfaces.split_first() else {
        return Err(Error::InvalidParameter(format!(
            "`{}` has no surfaces: a sequential system starts with an object surface",
            name_of(model)
        )));
    };
    let Some(last_surface) = rows.last() else {
        return Err(Error::InvalidParameter(format!(
            "`{}` has only its object surface, so there is nothing to trace",
            name_of(model)
        )));
    };

    let object = object_medium(object_surface, &mut catalogue, &mut report)?;
    let conjugate = conjugate_of(object_surface)?;
    let mut builder = SystemBuilder::new().with_object(object).with_conjugate(conjugate);

    let mut stop_index = None;
    let mut pending = PendingBreak::default();
    // The clear apertures the file gives with `CLAP`, one entry per row.
    let mut apertures: Vec<Option<Aperture>> = Vec::with_capacity(rows.len());
    // The file's own surface number of each row, so a warning can name it.
    let mut row_numbers: Vec<usize> = Vec::with_capacity(rows.len());
    let mut row_count = 0usize;
    // Whether the light has met a mirror: only a gap after one may be negative.
    let mut turned = false;
    for (offset, surface) in rows.iter().enumerate() {
        let number = surface_number(surface, offset + 1);
        let after = rows.len() - offset - 1;
        turned |= surface.is_mirror();
        check_thickness(surface, number, after, turned)?;
        if surface.surface_type == SurfaceType::CoordinateBreak {
            if surface.is_stop {
                report.surface(
                    number,
                    ImportWarningKind::Aperture,
                    "a `COORDBRK` surface is flagged as the stop, and a break carries no aperture,                      so no stop is recorded",
                );
            }
            pending.met(surface, number, &mut report);
            if surface.thickness_mm != 0.0 {
                // A break that carries a thickness of its own is a vertex the
                // stack has to have: its gap runs along the frame the break
                // turned, so it becomes a reference plane of its own rather
                // than a turn folded onto the next row.
                builder = builder.row(pending.take_reference_row(&mut report));
                apertures.push(None);
                row_numbers.push(number);
                row_count += 1;
            }
            continue;
        }
        let break_before = pending.take(&mut report);
        let (row, aperture) = row_for(surface, number, &mut catalogue, &mut report, break_before)?;
        if surface.is_stop {
            if stop_index.is_some() {
                report.surface(
                    number,
                    ImportWarningKind::Aperture,
                    "the file flags more than one surface as the stop; only the first is used",
                );
            } else {
                stop_index = Some(row_count);
            }
        }
        builder = builder.row(row);
        apertures.push(aperture);
        row_numbers.push(number);
        row_count += 1;
    }
    pending.finish(&mut report);
    if let Some(stop) = stop_index {
        builder = builder.with_stop(stop);
    }

    let mut system = builder.build(&catalogue)?;
    let image_plane = is_image_plane(&system.surfaces, last_surface);
    if image_plane && let Some(last) = system.surfaces.last_mut() {
        last.role = SurfaceRole::Image;
    }
    for (index, aperture) in apertures.iter().enumerate() {
        if let Some(aperture) = aperture
            && let Some(surface) = system.surfaces.get_mut(index)
        {
            surface.surface.aperture = Some(aperture.clone());
        }
    }

    // Warnings name surfaces as the file numbers them, so a reader can find the
    // line.
    let stop_number = stop_index.and_then(|row| row_numbers.get(row).copied());
    let aperture = described_aperture(model, &mut system, stop_index, stop_number, &mut report);
    let fields = fields_for(model, &system, &mut report)?;
    let wavelengths = wavelengths_of(model)?;
    let primary_wavelength_index = model
        .primary_wavelength
        .filter(|index| *index < wavelengths.len())
        .unwrap_or(0);

    Ok(ImportedSystem {
        name: model.name.clone(),
        system,
        fields,
        wavelengths,
        primary_wavelength_index,
        aperture,
        report,
    })
}

/// The name a design is displayed with.
fn name_of(model: &FormatOpticalSystem) -> String {
    if model.name.is_empty() { "the design".to_string() } else { model.name.clone() }
}

/// The surface's own `SURF` number, or its position in the file.
fn surface_number(surface: &FormatSurface, fallback: usize) -> usize {
    surface.index.unwrap_or(fallback)
}

/// The object's medium: its glass when it names one, vacuum otherwise.
fn object_medium(
    surface: &FormatSurface,
    catalogue: &mut MaterialLibrary,
    report: &mut ImportReport,
) -> Result<Arc<dyn Material>> {
    let Some(glass) = &surface.glass else {
        return Ok(Arc::new(Vacuum));
    };
    if glass.is_mirror() {
        report.system(
            ImportWarningKind::UnappliedOperand,
            "the object surface is a mirror, which a sequential object cannot be; vacuum is used",
        );
        return Ok(Arc::new(Vacuum));
    }
    let resolved = resolve_into_catalogue(glass, catalogue).map_err(|unknown| Error::UnknownGlass {
        surface: 0,
        name: unknown.name,
        suggestion: unknown.suggestion,
    })?;
    if resolved.source != GlassSource::Catalogue {
        report.system(
            ImportWarningKind::GlassModelled,
            format!(
                "the object medium `{}` is modelled from the file's hints",
                glass.name
            ),
        );
    }
    Ok(resolved.material)
}

/// Resolves a glass and, when the catalogue does not hold it, registers the
/// modelled material in the copy under the name the file writes.
fn resolve_into_catalogue(
    glass: &FormatGlass,
    catalogue: &mut MaterialLibrary,
) -> core::result::Result<ResolvedGlass, UnknownGlass> {
    let resolved = glass::resolve(glass, catalogue)?;
    if resolved.source != GlassSource::Catalogue {
        // The row model names a glass and resolves it at build time, so a
        // modelled material has to be reachable under the file's own name.
        catalogue.insert_as(&glass.name, Arc::clone(&resolved.material));
    }
    Ok(resolved)
}

/// The conjugate the object surface's thickness declares.
fn conjugate_of(surface: &FormatSurface) -> Result<Conjugate> {
    let distance_mm = surface.thickness_mm;
    if distance_mm.is_infinite() {
        return Ok(Conjugate::Infinite);
    }
    if distance_mm.is_finite() {
        if distance_mm < 0.0 {
            return Err(Error::InvalidParameter(format!(
                "the object surface is {distance_mm} mm in front of the first surface, but a finite \
                 object distance must be positive"
            )));
        }
        return Ok(Conjugate::Finite { distance_mm });
    }
    Err(Error::InvalidParameter(format!(
        "the object surface's thickness {distance_mm} is neither infinite nor a distance"
    )))
}

/// Rejects a gap the sequential model cannot follow.
///
/// `after` is how many surfaces follow this one in the file, so the last row's
/// own thickness — the image distance, which the model does not use — is not
/// checked; `turned` is whether the light has met a mirror, which is what makes
/// a negative gap the return path of a double pass rather than a vertex behind
/// a ray that is still travelling forwards.
fn check_thickness(surface: &FormatSurface, number: usize, after: usize, turned: bool) -> Result<()> {
    let thickness = surface.thickness_mm;
    if thickness < 0.0 && after > 0 && !turned {
        return Err(Error::InvalidParameter(format!(
            "surface {number}: the thickness {thickness} mm is negative, which is how a double pass \
             writes a return path, but the light has not met a mirror yet: a negative gap runs \
             against the axis, so nothing before the first reflection can have one"
        )));
    }
    if after > 0 && !thickness.is_finite() {
        return Err(Error::InvalidParameter(format!(
            "surface {number}: the thickness is infinite with {after} surface(s) after it, so the \
             stack would continue at infinity"
        )));
    }
    Ok(())
}

/// The break a `COORDBRK` surface declares: a tilt and a decenter, and the gap
/// the break surface itself carries.
#[derive(Debug, Clone, Copy, Default)]
struct Break {
    tilt_deg: Vec3,
    decenter_mm: Vec3,
    gap_mm: f64,
}

/// The breaks met since the last optical row.
#[derive(Debug, Default)]
struct PendingBreak {
    tilt_deg: Vec3,
    decenter_mm: Vec3,
    /// The gap the break surfaces themselves carry, summed.
    gap_mm: f64,
    /// How many break surfaces were folded in.
    count: usize,
}

impl PendingBreak {
    /// Adds one `COORDBRK` surface to the break the next row will carry.
    fn met(&mut self, surface: &FormatSurface, number: usize, report: &mut ImportReport) {
        let Some(break_surface) = surface.coordinate_break else {
            report.surface(
                number,
                ImportWarningKind::CoordinateBreak,
                "a `COORDBRK` surface declares no tilt or decenter, so it does nothing",
            );
            self.gap_mm += surface.thickness_mm;
            return;
        };
        if break_surface.order == taffeta_io::model::CoordinateBreakOrder::TiltThenDecenter {
            report.surface(
                number,
                ImportWarningKind::CoordinateBreak,
                "the break tilts before it decenters (PARM 6 non-zero); the row model decenters \
                 first, which differs unless the tilt is zero",
            );
        }
        self.tilt_deg += Vec3::new(
            break_surface.tilt_x_deg,
            break_surface.tilt_y_deg,
            break_surface.tilt_z_deg,
        );
        self.decenter_mm += Vec3::new(break_surface.decenter_x_mm, break_surface.decenter_y_mm, 0.0);
        self.gap_mm += surface.thickness_mm;
        // A break with no tilt and no decenter turns nothing, so folding it onto
        // a vertex is exact and it is not one of the turns the count reports.
        if break_surface.tilt_x_deg != 0.0
            || break_surface.tilt_y_deg != 0.0
            || break_surface.tilt_z_deg != 0.0
            || break_surface.decenter_x_mm != 0.0
            || break_surface.decenter_y_mm != 0.0
        {
            self.count += 1;
        }
    }

    /// Takes the accumulated break for the next row.
    fn take(&mut self, report: &mut ImportReport) -> Break {
        if self.count > 1 {
            report.system(
                ImportWarningKind::CoordinateBreak,
                format!(
                    "{} coordinate breaks were folded onto one vertex; that is exact only for \
                     rotations about a single axis",
                    self.count
                ),
            );
        }
        self.take_bare()
    }

    /// The accumulated break, with the row counter reset.
    fn take_bare(&mut self) -> Break {
        let taken = Break { tilt_deg: self.tilt_deg, decenter_mm: self.decenter_mm, gap_mm: self.gap_mm };
        *self = Self::default();
        taken
    }

    /// Takes the accumulated break and gap as a row of its own: a reference
    /// plane, which is the vertex the break turns on and the gap it runs.
    ///
    /// A break that carries a thickness has to be a vertex of the stack: its
    /// gap is measured along the frame the break has just turned, so folding
    /// the turn onto the next row would run the gap along the wrong axis.
    fn take_reference_row(&mut self, report: &mut ImportReport) -> Row {
        let break_before = self.take(report);
        let mut row = Row::new(0.0, break_before.gap_mm).dummy();
        if break_before.tilt_deg != Vec3::zeros() {
            row = row.tilt_deg(break_before.tilt_deg);
        }
        if break_before.decenter_mm != Vec3::zeros() {
            row = row.decenter_mm(break_before.decenter_mm);
        }
        row
    }

    /// Reports a break with no surface after it.
    fn finish(&mut self, report: &mut ImportReport) {
        if self.count > 0 {
            report.system(
                ImportWarningKind::CoordinateBreak,
                format!(
                    "{} coordinate break(s) at the end of the file have no surface to apply to",
                    self.count
                ),
            );
            self.count = 0;
        }
    }
}

/// One surface's row and the clear aperture the file gives it, if any.
fn row_for(
    surface: &FormatSurface,
    number: usize,
    catalogue: &mut MaterialLibrary,
    report: &mut ImportReport,
    break_before: Break,
) -> Result<(Row, Option<Aperture>)> {
    let radius_mm = if surface.curvature_per_mm == 0.0 { 0.0 } else { surface.radius_mm() };
    let mut row = Row::new(radius_mm, surface.thickness_mm).conic(surface.conic_constant);

    match surface.surface_type {
        SurfaceType::Standard | SurfaceType::CoordinateBreak => {}
        SurfaceType::EvenAsphere => {
            let coefficients = surface.even_asphere_coefficients();
            if coefficients.iter().any(|coefficient| *coefficient != 0.0) {
                // `PARM 1` is the coefficient of r⁴ and the row's terms start
                // at r², so the list is one zero longer.
                let mut terms = Vec::with_capacity(coefficients.len() + 1);
                terms.push(0.0);
                terms.extend_from_slice(&coefficients);
                row = row.even_asphere(terms);
            }
        }
        SurfaceType::DiffractionGrating => {
            let Some(grating) = surface.diffraction_grating else {
                return Err(Error::InvalidParameter(format!(
                    "surface {number}: a `DGRATING` surface needs a line density and an order, and \
                     this one carries neither, so there is no grating to trace"
                )));
            };
            let period_mm = grating.period_mm();
            row = row.grating(Grating::new(period_mm, grating.order));
            report.surface(
                number,
                ImportWarningKind::GratingOrder,
                format!(
                    "the `DGRATING` surface is traced into order {} of a {period_mm} mm period \
                     ({} lines per micrometre) only: the file gives no efficiency model, so the \
                     grating is ideal and sends all its power into that order, and the orders \
                     either side of it are not traced",
                    grating.order, grating.lines_per_um
                ),
            );
        }
        other => report.surface(
            number,
            ImportWarningKind::UnsupportedSurfaceType,
            format!(
                "the `{other}` surface is built as its conic base (radius {radius_mm} mm, conic \
                 constant {}); its profile parameters are not modelled",
                surface.conic_constant
            ),
        ),
    }

    if surface.is_mirror() {
        row = row.mirror();
    } else if let Some(glass) = &surface.glass {
        let resolved = resolve_into_catalogue(glass, catalogue).map_err(|unknown| {
            Error::UnknownGlass {
                surface: number,
                name: unknown.name,
                suggestion: unknown.suggestion,
            }
        })?;
        match &resolved.source {
            GlassSource::Catalogue => {}
            GlassSource::ModelGlass { nd, vd } => report.surface(
                number,
                ImportWarningKind::GlassModelled,
                format!(
                    "the catalogue has no `{}`, so it is modelled from the file's n_d = {nd} and \
                     V_d = {vd}",
                    glass.name
                ),
            ),
            GlassSource::ConstantIndex { index } => report.surface(
                number,
                ImportWarningKind::GlassModelled,
                format!(
                    "the catalogue has no `{}` and the file gives only n_d = {index}, so it is a \
                     constant index with no dispersion",
                    glass.name
                ),
            ),
        }
        row = row.glass(glass.name.clone());
    }

    if surface.semi_diameter_mm > 0.0 {
        row = row.semi_diameter(surface.semi_diameter_mm);
    }
    if surface.aperture_is_floating {
        row = row.solve_semi_diameter();
    }
    if break_before.tilt_deg != Vec3::zeros() {
        row = row.tilt_deg(break_before.tilt_deg);
    }
    if break_before.decenter_mm != Vec3::zeros() {
        row = row.decenter_mm(break_before.decenter_mm);
    }

    let aperture = surface.aperture.clone();
    if let Some(aperture) = &aperture
        && let taffeta_core::aperture::ApertureShape::Annular { inner_radius_mm, .. } = &aperture.shape
        && *inner_radius_mm > 0.0
    {
        report.surface(
            number,
            ImportWarningKind::Aperture,
            format!(
                "the clear aperture is an annulus from {inner_radius_mm} mm outwards; \
                 `Aperture::contains` transmits inside the ring, so a Zemax central hole is not \
                 modelled"
            ),
        );
    }
    if surface.aperture_is_floating && aperture.is_some() {
        report.surface(
            number,
            ImportWarningKind::Aperture,
            "the surface declares both a floating aperture and a clear aperture; the row is marked \
             for the footprint solve, which replaces the clear aperture",
        );
    }
    Ok((row, aperture))
}

/// Whether the last surface is the image plane the file writes.
fn is_image_plane(surfaces: &[SeqSurface], last: &FormatSurface) -> bool {
    let Some(surface) = surfaces.last() else {
        return false;
    };
    last.surface_type == SurfaceType::Standard
        && last.curvature_per_mm == 0.0
        && last.glass.is_none()
        && !last.is_stop
        && surface.role == SurfaceRole::Normal
}

/// Applies the file's entrance pupil diameter to the stop and reports the pupil.
fn described_aperture(
    model: &FormatOpticalSystem,
    system: &mut SequentialSystem,
    stop_index: Option<usize>,
    stop_number: Option<usize>,
    report: &mut ImportReport,
) -> ImportedAperture {
    let entrance_pupil_diameter_mm = model
        .entrance_pupil_diameter_mm
        .filter(|diameter| diameter.is_finite() && *diameter > 0.0);
    match (entrance_pupil_diameter_mm, stop_index) {
        (Some(diameter), Some(stop)) => {
            let radius = diameter / 2.0;
            let number = stop_number.unwrap_or(stop);
            if let Some(declared) = system.surfaces[stop].semi_diameter_mm()
                && (declared - radius).abs() > 1e-9 * radius.max(1.0)
            {
                report.surface(
                    number,
                    ImportWarningKind::Aperture,
                    format!(
                        "the stop's clear semi-diameter {declared} mm is replaced by the file's \
                         entrance pupil diameter {diameter} mm, which is what defines the pupil"
                    ),
                );
            }
            system.surfaces[stop].surface.aperture = Some(Aperture::circular(radius));
        }
        (Some(diameter), None) => report.system(
            ImportWarningKind::Aperture,
            format!(
                "the file declares an entrance pupil diameter of {diameter} mm but flags no surface \
                 as the stop, so the pupil is not attached to the stack"
            ),
        ),
        (None, Some(stop)) if system.surfaces[stop].semi_diameter_mm().is_none() => report.surface(
            stop_number.unwrap_or(stop),
            ImportWarningKind::Aperture,
            "the stop has no clear semi-diameter, so nothing defines the pupil radius",
        ),
        _ => {}
    }
    ImportedAperture {
        entrance_pupil_diameter_mm,
        f_number: model.f_number,
        stop_index,
    }
}

/// The file's field points as [`Field`]s.
fn fields_for(
    model: &FormatOpticalSystem,
    system: &SequentialSystem,
    report: &mut ImportReport,
) -> Result<FieldGroup> {
    if model.fields.is_empty() {
        report.system(
            ImportWarningKind::FieldCoordinate,
            "the file declares no field, so the on-axis field is used",
        );
        return Ok(FieldGroup::on_axis());
    }
    let kind = model.field_type.as_ref().map_or(FieldType::Angle, |f| f.kind.clone());
    let fields: Vec<Field> = match &kind {
        FieldType::Angle => model.fields.iter().map(|f| Field::angle(f.x, f.y)).collect(),
        FieldType::TheodoliteAngle => {
            report.system(
                ImportWarningKind::FieldCoordinate,
                "a theodolite field is read as a pair of angles about the x and y axes",
            );
            model.fields.iter().map(|f| Field::angle(f.x, f.y)).collect()
        }
        FieldType::ObjectHeight => model.fields.iter().map(|f| Field::height(f.x, f.y)).collect(),
        FieldType::ParaxialImageHeight | FieldType::RealImageHeight => {
            let efl = image_height_efl(model, system, &kind)?;
            report.system(
                ImportWarningKind::FieldCoordinate,
                format!(
                    "an image-height field is converted to the angle whose paraxial chief ray \
                     lands there, θ = atan(h / {efl} mm), using the paraxial focal length at the \
                     primary wavelength"
                ),
            );
            model
                .fields
                .iter()
                .map(|f| {
                    Field::angle((f.x / efl).atan().to_degrees(), (f.y / efl).atan().to_degrees())
                })
                .collect()
        }
        FieldType::Other(token) => {
            return Err(Error::InvalidParameter(format!(
                "the file declares its fields as `{token}`, which this conversion does not name"
            )));
        }
    };
    let group = FieldGroup::new(fields);
    group.check_conjugate(system.conjugate)?;
    Ok(group)
}

/// The paraxial focal length at the primary wavelength, for the image-height
/// field types.
fn image_height_efl(
    model: &FormatOpticalSystem,
    system: &SequentialSystem,
    kind: &FieldType,
) -> Result<f64> {
    let Some(primary) = model.primary_wavelength() else {
        return Err(Error::InvalidParameter(format!(
            "the file declares `{kind:?}` fields but no wavelength, so they cannot be converted to \
             angles"
        )));
    };
    let resolved = system.resolve()?;
    let paraxial = taffeta_seq::paraxial::ParaxialSystem::new(&resolved, primary.nanometres)?;
    paraxial.efl().filter(|efl| efl.is_finite() && efl.abs() > 0.0).ok_or_else(|| {
        Error::InvalidParameter(format!(
            "the file declares `{kind:?}` fields but its prescription is afocal at {} nm, so an image \
             height has no angle to convert to",
            primary.nanometres
        ))
    })
}

/// The file's wavelengths, refusing a design that declares none.
fn wavelengths_of(model: &FormatOpticalSystem) -> Result<Vec<FormatWavelength>> {
    if model.wavelengths.is_empty() {
        return Err(Error::InvalidParameter(format!(
            "`{}` declares no wavelength, so nothing can be traced",
            name_of(model)
        )));
    }
    Ok(model.wavelengths.clone())
}
