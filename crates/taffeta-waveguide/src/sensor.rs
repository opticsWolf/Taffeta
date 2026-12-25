//! A projecting sensor: what a polarization-sensitive detector measures.
//!
//! [`Eyebox::stokes_map`](crate::Eyebox::stokes_map) answers "what polarization
//! arrives": it rotates each hit's field into the detector axes and keeps all
//! of its power. This module is the opt-in alternative that answers "what does
//! a sensor read". It keeps only the field component lying *in* the detector
//! surface and books the axial rest as projected away. Nothing here runs
//! unless a caller builds a [`SensorMap`] or gives a
//! [`CoherenceDetector`](crate::CoherenceDetector) a sensor.
//!
//! # The model, in order
//!
//! For a hit with incidence angle `θ` and incident field `E = E_s ŝ + E_p p̂`,
//! where `|E|²` is the delivered *power*:
//!
//! 1. **Response** (optional, [`SensorResponse`]). A [`Coating`] between the
//!    incident medium and the sensor medium admits the fluxes `T_s`, `T_p`,
//!    with the phases of its transmission amplitudes.
//! 2. **Projection.** The field is projected on the detector plane. Without a
//!    response this is the incident field, so `s` is kept whole and `p` loses
//!    `sin²θ` of its power. With a response it is the *refracted* field, so the
//!    angle is `θ₂` inside the sensor. A response whose two media are equal and
//!    uncoated is therefore exactly the bare projection.
//! 3. **Obliquity** ([`Obliquity`]), a scalar power acceptance in `θ`.
//! 4. **Analyzer** ([`Analyzer`]), a Jones operator in the detector's own
//!    `(x, y)`, optionally different from cell to cell.
//!
//! # The cosine that is already there
//!
//! A hit's energy is power, not irradiance. An oblique beam already spreads
//! over a footprint `1/cosθ` larger, so the map carries the geometric cosine
//! without help. [`Obliquity::Cosine`] is an *extra* pixel acceptance; the
//! default is [`Obliquity::Uniform`].
//!
//! # Axes
//!
//! Analyzers and [`SensorMap::stokes_map`] use the fixed detector-local `x` and
//! `y`, whichever side the light comes from. For arrival along `+z` at normal
//! incidence that is the eyebox's rotation frame. For arrival along `−z` the
//! eyebox reads in `(x, −y)`, so its `S₂` and `S₃` have the opposite sign there.
//!
//! # Curved detectors
//!
//! A [`SensorMap`] also stands on a curved detector, for example the retina of an
//! eye model. Everything above then refers to the **tangent plane at the hit**:
//! the incidence angle, `ŝ` and `p̂`, the projection, the film, the obliquity, and
//! the axes `(x, y)` of the analyzers and Stokes vectors. How the axes are carried
//! over the surface, and which shapes are supported, is described in
//! [`sensor_surface`](crate::sensor_surface).
//!
//! The cells hold *power*. What their two axes measure is chosen with
//! [`SensorMap::with_coordinates`], and [`SensorMap::irradiance_map`] divides by
//! the true area of the surface in each cell. On a curved detector equal cells do
//! not have equal areas, so evenness has to be judged on the irradiance.
//!
//! The model is local: a cell is treated as flat, and light that a real sensor
//! would scatter from one side of the bowl to the other is not followed.
//!
//! # Interference
//!
//! In a [`SensorMap`] every hit adds its *power* response, so no two hits
//! interfere, whatever their wavelength, source point or launch state.
//! [`CoherenceDetector::with_sensor`](crate::CoherenceDetector::with_sensor)
//! applies the same model to polygon beams before their fields are summed. It
//! needs a flat detector.

use std::sync::Arc;

use taffeta_core::coating::Coating;
use taffeta_core::fresnel::{self, Index};
use taffeta_core::geometry::Geometry;
use taffeta_core::interaction::InteractionKind;
use taffeta_core::irradiance::{MapGrid, SubBin, deposit_with};
use taffeta_core::polarization::{ComplexField, JonesMatrix, JonesVector, Stokes, dot_real, sp_basis_of_unit};
use taffeta_core::surface_map::{
    LocalAxes, Meridian, azimuthal, cell_areas_mm2, corner_radius, field_angle_deg, smooth_shape,
};
use taffeta_core::{Frame, Material, Vec2, Vec3};

use crate::error::{Error, Result};
use crate::scene::{Rehit, Scene, SceneSurface, SurfaceRole};
use crate::sensor_surface::{SensorCoordinates, lift};
use crate::trace::TraceResult;

/// How far a principal transmittance may exceed one from round-off alone.
const PASSIVE_TOL: f64 = 1e-12;

/// Scalar power acceptance of a pixel against the incidence angle in the
/// incident medium, on top of the footprint's own geometric cosine.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub enum Obliquity {
    /// No angular weighting.
    #[default]
    Uniform,
    /// `cos θ`.
    Cosine,
    /// `cosⁿ θ` for a finite exponent `n ≥ 0`.
    CosinePower(f64),
}

impl Obliquity {
    /// The factor at incidence cosine `cos_i`.
    #[must_use]
    pub fn factor(self, cos_i: f64) -> f64 {
        match self {
            Self::Uniform => 1.0,
            Self::Cosine => cos_i,
            Self::CosinePower(exponent) => cos_i.powf(exponent),
        }
    }
}

/// The sensor's own interface: a coating on a sensor medium.
///
/// The stack is listed as every [`Coating`] is, from the detector's local `−z`
/// side; light arriving along local `+z` meets its front. The incident medium
/// is the scene's medium on the side the hit came from.
///
/// # Use a table for a film
///
/// A solved film (`taffeta_coatings::NavetteCoating`) is solved again for every
/// new angle. On light with many directions, give the sensor a
/// `taffeta_coatings::EntranceLut` instead: the same film, tabulated once.
///
/// - **Resolution.** 128 angle intervals and 2 nm steps are recommended. On a
///   30° cone the plane field of a single hit is then within `1.2e-4` of the solved
///   film's, and signal, Stokes map and ledger within `6e-5` of the incident power
///   (`tests/sensor_film_table.rs`). Halving both steps divides the error by about
///   four.
/// - **Media.** Tabulate from the scene's medium into [`Self::medium`]. The same
///   two media serve light from both sides.
/// - **Outside the table.** Another angle, wavelength or medium is an error, and
///   the map stays as it was. Nothing is clamped or solved silently.
///
/// A plain `CoatingLut` works only for light arriving on the front and only on a
/// medium that does not absorb. Its back side is light that *leaves* the sensor
/// medium, which is not what a sensor asks, so it refuses.
#[derive(Debug, Clone)]
pub struct SensorResponse {
    /// The interface: [`FresnelCoating`](taffeta_core::coating::FresnelCoating)
    /// for a bare sensor, or any thin-film stack.
    pub coating: Arc<dyn Coating>,
    /// The medium the light is detected in.
    pub medium: Arc<dyn Material>,
}

impl SensorResponse {
    /// `coating` on `medium`.
    #[must_use]
    pub fn new(coating: Arc<dyn Coating>, medium: Arc<dyn Material>) -> Self {
        Self { coating, medium }
    }
}

/// A passive polarization filter fixed in the detector plane.
///
/// Its operator acts on `(E_x, E_y)` in detector-local coordinates, after the
/// field has been projected on the plane.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Analyzer {
    jones: JonesMatrix,
}

impl Analyzer {
    /// An ideal linear polarizer passing the axis at `angle_rad` from detector
    /// `x` towards detector `y`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the angle is not finite.
    pub fn linear(angle_rad: f64) -> Result<Self> {
        if !angle_rad.is_finite() {
            return Err(Error::InvalidParameter("a sensor analyzer angle must be finite".into()));
        }
        Ok(Self::passing(&JonesVector::linear_at(angle_rad)))
    }

    /// An ideal analyzer passing `state` and blocking the orthogonal one.
    fn passing(state: &JonesVector) -> Self {
        let (x, y) = (state.ex, state.ey);
        Self {
            jones: JonesMatrix::new(x * x.conj(), x * y.conj(), y * x.conj(), y * y.conj()),
        }
    }

    /// An ideal analyzer passing [`JonesVector::circular_right`] (`S₃ < 0`) in
    /// the detector's `(x, y)`.
    #[must_use]
    pub fn circular_right() -> Self {
        Self::passing(&JonesVector::circular_right())
    }

    /// An ideal analyzer passing [`JonesVector::circular_left`] (`S₃ > 0`) in
    /// the detector's `(x, y)`.
    #[must_use]
    pub fn circular_left() -> Self {
        Self::passing(&JonesVector::circular_left())
    }

    /// Any passive operator on the detector-plane `(E_x, E_y)`: a leaky
    /// polarizer, or a retarder followed by one.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if an entry is not finite or the operator
    /// amplifies some state.
    pub fn from_jones(jones: JonesMatrix) -> Result<Self> {
        // Each entry alone is bounded by the maximum principal transmission.
        // Screen this first so the eigenvalue calculation cannot overflow.
        let bounded = [jones.a, jones.b, jones.c, jones.d]
            .iter()
            .all(|z| z.norm_sqr() <= 1.0 + PASSIVE_TOL);
        if !bounded || jones.transmittances().0 > 1.0 + PASSIVE_TOL {
            return Err(Error::InvalidParameter(
                "a sensor analyzer must be a finite, passive Jones operator".into(),
            ));
        }
        Ok(Self { jones })
    }

    /// The four linear analyzers of a polarimetric camera, at 0°, 45°, 90° and
    /// 135°: the channel order of [`recover_linear_stokes`].
    #[must_use]
    pub fn linear_set() -> [Self; 4] {
        [0.0_f64, 45.0, 90.0, 135.0].map(|deg| Self::passing(&JonesVector::linear_at(deg.to_radians())))
    }

    /// [`Self::linear_set`] followed by right and left circular: the channel
    /// order of [`recover_stokes`].
    #[must_use]
    pub fn full_set() -> [Self; 6] {
        let [a, b, c, d] = Self::linear_set();
        [a, b, c, d, Self::circular_right(), Self::circular_left()]
    }

    /// The operator on `(E_x, E_y)`.
    #[must_use]
    pub fn jones(&self) -> &JonesMatrix {
        &self.jones
    }

    /// The power this analyzer passes from light of detector-plane Stokes
    /// vector `stokes`, polarized or not: the first row of its Mueller matrix.
    #[must_use]
    pub fn power(&self, stokes: &Stokes) -> f64 {
        let j = &self.jones;
        // G = J†J is Hermitian, and the passed power is E†·G·E.
        let xx = j.a.norm_sqr() + j.c.norm_sqr();
        let yy = j.b.norm_sqr() + j.d.norm_sqr();
        let xy = j.a.conj() * j.b + j.c.conj() * j.d;
        0.5 * (xx + yy) * stokes.s0 + 0.5 * (xx - yy) * stokes.s1 + xy.re * stokes.s2 - xy.im * stokes.s3
    }
}

/// `[S₀, S₁, S₂]` from the four readings of [`Analyzer::linear_set`].
///
/// Linear analyzers carry no information about `S₃`, so it is not returned.
#[must_use]
pub fn recover_linear_stokes(readings: [f64; 4]) -> [f64; 3] {
    let [i0, i45, i90, i135] = readings;
    [0.5 * (i0 + i45 + i90 + i135), i0 - i90, i45 - i135]
}

/// The full Stokes vector from the six readings of [`Analyzer::full_set`].
#[must_use]
pub fn recover_stokes(readings: [f64; 6]) -> Stokes {
    let [i0, i45, i90, i135, right, left] = readings;
    Stokes {
        s0: (i0 + i45 + i90 + i135 + right + left) / 3.0,
        s1: i0 - i90,
        s2: i45 - i135,
        s3: left - right,
    }
}

/// The sensor model: a detector-plane projection with an optional response,
/// obliquity factor and analyzer. See the [module documentation](self).
#[derive(Debug, Clone, Default)]
pub struct ProjectingSensor {
    obliquity: Obliquity,
    response: Option<SensorResponse>,
    /// Row-major analyzer tile repeated over the cells; empty for none.
    analyzers: Vec<Analyzer>,
    /// Columns of the tile.
    columns: usize,
}

/// One field as the sensor sees it before its analyzer, with the power each
/// step took. The three losses and the power of `field` add up
/// to `incident`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SensorExposure {
    /// Field in detector-local `(x, y)`, after response, projection and
    /// obliquity.
    pub field: JonesVector,
    /// Power of the incident field.
    pub incident: f64,
    /// Power reflected or absorbed by the [`SensorResponse`].
    pub response_loss: f64,
    /// Power of the axial field component.
    pub projected_away: f64,
    /// Power refused by the [`Obliquity`] factor.
    pub obliquity_loss: f64,
}

impl ProjectingSensor {
    /// The bare projection: no response, no angular weighting, no analyzer.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the angular acceptance.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] for an exponent that is negative or not
    /// finite.
    pub fn with_obliquity(mut self, obliquity: Obliquity) -> Result<Self> {
        if let Obliquity::CosinePower(exponent) = obliquity {
            crate::error::non_negative(exponent, "sensor obliquity exponent")?;
        }
        self.obliquity = obliquity;
        Ok(self)
    }

    /// Sets the sensor's interface.
    #[must_use]
    pub fn with_response(mut self, response: SensorResponse) -> Self {
        self.response = Some(response);
        self
    }

    /// Puts one analyzer in front of every cell.
    #[must_use]
    pub fn with_analyzer(mut self, analyzer: Analyzer) -> Self {
        self.analyzers = vec![analyzer];
        self.columns = 1;
        self
    }

    /// Repeats a row-major tile of analyzers, `columns` wide, over the cells
    /// starting at cell `(0, 0)`: a polarimetric camera's mosaic.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the tile is empty or not rectangular.
    pub fn with_analyzer_mosaic(mut self, columns: usize, analyzers: Vec<Analyzer>) -> Result<Self> {
        if columns == 0 || analyzers.is_empty() || !analyzers.len().is_multiple_of(columns) {
            return Err(Error::InvalidParameter(format!(
                "an analyzer mosaic of {} entries cannot be {columns} columns wide",
                analyzers.len()
            )));
        }
        self.analyzers = analyzers;
        self.columns = columns;
        Ok(self)
    }

    /// The analyzer in front of cell `(ix, iy)`, if there is one.
    #[must_use]
    pub fn analyzer_at(&self, ix: usize, iy: usize) -> Option<&Analyzer> {
        if self.columns == 0 {
            return None;
        }
        let rows = self.analyzers.len() / self.columns;
        self.analyzers.get((iy % rows) * self.columns + ix % self.columns)
    }

    /// Exposes the sensor plane of `frame` to one world-frame `field`
    /// travelling along the unit `direction`, before any analyzer.
    ///
    /// On a curved detector this is the tangent plane at a hit, and `frame` has to
    /// be the local one; [`SensorMap`] builds it.
    ///
    /// `n1` is the index of the incident medium; it matters only with a
    /// [`SensorResponse`]. A coating without amplitudes contributes its power
    /// split and no phase.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the field or direction is not finite, the
    /// direction is not unit, the wavelength is not positive, or the coating
    /// refuses the query or answers with an unphysical transmittance.
    pub fn expose(
        &self,
        frame: &Frame,
        field: &ComplexField,
        direction: Vec3,
        n1: Index,
        wavelength_nm: f64,
    ) -> Result<SensorExposure> {
        self.expose_on(&LocalAxes::flat(frame), field, direction, n1, wavelength_nm)
    }

    /// [`Self::expose`] on the plane of the given axes.
    fn expose_on(
        &self,
        axes: &LocalAxes,
        field: &ComplexField,
        direction: Vec3,
        n1: Index,
        wavelength_nm: f64,
    ) -> Result<SensorExposure> {
        crate::error::positive(wavelength_nm, "sensor wavelength")?;
        let incident: f64 = field.iter().map(|z| z.norm_sqr()).sum();
        // Written so that a NaN direction is not unit.
        let is_unit = (direction.norm() - 1.0).abs() < 1e-9;
        if !(incident.is_finite() && is_unit) {
            return Err(Error::InvalidParameter(
                "a sensor needs a finite field and a unit direction".into(),
            ));
        }
        let &LocalAxes { x, y, z } = axes;
        let along = direction.dot(&z);
        let cos_i = along.abs().min(1.0);

        let (mut plane, admitted) = match &self.response {
            None => (JonesVector::new(dot_real(field, &x), dot_real(field, &y)), incident),
            Some(response) => {
                let (s_hat, p_hat) = sp_basis_of_unit(&direction, &z);
                // The in-plane axis every transmitted p̂ leans along: n̂ × ŝ with
                // n̂ against the ray.
                let normal = if along > 0.0 { -z } else { z };
                let t_hat = normal.cross(&s_hat);
                let admission = response.admission(cos_i, wavelength_nm, n1, along > 0.0)?;
                let s = dot_real(field, &s_hat) * admission.s;
                let p = dot_real(field, &p_hat) * admission.p;
                let p_plane = p * admission.tangential;
                (
                    JonesVector::new(
                        s * s_hat.dot(&x) + p_plane * t_hat.dot(&x),
                        s * s_hat.dot(&y) + p_plane * t_hat.dot(&y),
                    ),
                    s.norm_sqr() + p.norm_sqr(),
                )
            }
        };
        let projected = plane.intensity();
        let factor = self.obliquity.factor(cos_i);
        if factor != 1.0 {
            let amplitude = factor.sqrt();
            plane = JonesVector::new(plane.ex * amplitude, plane.ey * amplitude);
        }
        Ok(SensorExposure {
            field: plane,
            incident,
            response_loss: incident - admitted,
            projected_away: admitted - projected,
            obliquity_loss: projected - plane.intensity(),
        })
    }
}

/// Flux-normalized transmission into the sensor medium.
struct Admission {
    /// `√T_s` with the phase of `t_s`.
    s: Index,
    /// `√T_p` with the phase of `t_p`.
    p: Index,
    /// Tangential share of the refracted unit p field: `cosθ₂` for a
    /// transparent medium, normalized by the complex p̂'s length otherwise.
    tangential: Index,
}

impl SensorResponse {
    fn admission(&self, cos_i: f64, wavelength_nm: f64, n1: Index, front: bool) -> Result<Admission> {
        if ![n1.re, n1.im].iter().all(|index| index.is_finite()) {
            return Err(Error::InvalidParameter("sensor incident index is not finite".into()));
        }
        let n2 = self.medium.nk_checked(wavelength_nm)?;
        let power = self
            .coating
            .try_response(cos_i, wavelength_nm, n1, n2, front)
            .map_err(|error| Error::InvalidParameter(format!("sensor response: {error}")))?;
        for (channel, t) in [("s", power.ts), ("p", power.tp)] {
            if !(0.0..=1.0 + 1e-9).contains(&t) {
                return Err(Error::InvalidParameter(format!(
                    "sensor response: {channel} transmittance {t} is not in [0, 1]"
                )));
            }
        }
        let phases = self
            .coating
            .amplitudes(cos_i, wavelength_nm, n1, n2, front)
            .map_or((0.0, 0.0), |a| (a.ts.arg(), a.tp.arg()));
        let cos_t = fresnel::amplitudes(n1, n2, cos_i).cos_t;
        let sin_t = n1 / n2 * (1.0 - cos_i * cos_i).max(0.0).sqrt();
        let length = (cos_t.norm_sqr() + sin_t.norm_sqr()).sqrt();
        let admission = Admission {
            s: Index::from_polar(power.ts.sqrt(), phases.0),
            p: Index::from_polar(power.tp.sqrt(), phases.1),
            tangential: cos_t / length,
        };
        if [admission.s, admission.p, admission.tangential]
            .iter()
            .any(|z| !(z.re.is_finite() && z.im.is_finite()))
        {
            return Err(Error::InvalidParameter("sensor response is not finite".into()));
        }
        Ok(admission)
    }
}

/// The scene surface `id`, if a sensor can stand there: a detector that
/// absorbs everything and has no coating of its own.
fn absorbing_detector(scene: &Scene, id: usize) -> Option<&SceneSurface> {
    scene.surface(id).filter(|surface| {
        surface.role == SurfaceRole::Detector
            && surface.surface.interaction.kind() == InteractionKind::Absorb
            && surface.surface.coating.is_none()
            && surface.surface.interaction.coating().is_none()
    })
}

/// [`absorbing_detector`], if it is also flat.
pub(crate) fn plain_detector(scene: &Scene, id: usize) -> Result<&SceneSurface> {
    absorbing_detector(scene, id)
        .filter(|surface| Rehit::of(&surface.surface) == Rehit::Never)
        .ok_or_else(|| {
            Error::InvalidParameter(format!(
                "projecting sensor surface {id} must be a plain planar detector"
            ))
        })
}

/// Where the power sent to a [`SensorMap`] went.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SensorLedger {
    /// Power of the fields that arrived.
    pub incident: f64,
    /// Reflected or absorbed by the sensor's interface.
    pub response_loss: f64,
    /// Axial field power, which the sensor does not read.
    pub projected_away: f64,
    /// Refused by the obliquity factor.
    pub obliquity_loss: f64,
    /// Blocked by the analyzers.
    pub analyzer_loss: f64,
    /// Would have been exposed, but fell outside the map.
    pub outside: f64,
    /// Read out by the cells.
    pub recorded: f64,
}

impl SensorLedger {
    /// The sum of every destination; equal to [`Self::incident`] to round-off.
    #[must_use]
    pub fn accounted(&self) -> f64 {
        self.response_loss
            + self.projected_away
            + self.obliquity_loss
            + self.analyzer_loss
            + self.outside
            + self.recorded
    }
}

/// A grid of sensor cells accumulating polarized ray hits incoherently.
///
/// The model reads the field that arrives *before* the detector surface's own
/// interaction, so the scene's detector should be a plain absorber; a coating
/// belongs in [`SensorResponse`], not on both.
///
/// The detector may be flat or curved; see the [module documentation](self).
#[derive(Debug, Clone)]
pub struct SensorMap {
    detector: usize,
    grid: MapGrid,
    sub_bin: SubBin,
    coordinates: SensorCoordinates,
    /// The meridian of the last detector seen, for arc-length coordinates.
    meridian: Option<(Arc<dyn Geometry>, Arc<Meridian>)>,
    sensor: ProjectingSensor,
    signal: Vec<f64>,
    stokes: Vec<Stokes>,
    ledger: SensorLedger,
}

impl SensorMap {
    /// An empty map of `sensor` over `grid`, on the scene surface `detector`.
    ///
    /// # Errors
    /// The grid's own validation error, or [`Error::InvalidParameter`] if
    /// the cells cannot fit in a vector or the cell size is invalid.
    pub fn new(detector: usize, grid: MapGrid, sensor: ProjectingSensor) -> Result<Self> {
        grid.validate()?;
        crate::error::positive(grid.dx(), "sensor cell width")?;
        crate::error::positive(grid.dy(), "sensor cell height")?;
        let cells = grid
            .nx
            .checked_mul(grid.ny)
            .filter(|&count| count <= isize::MAX as usize / size_of::<Stokes>())
            .ok_or_else(|| Error::InvalidParameter("sensor grid has too many cells".into()))?;
        Ok(Self {
            detector,
            grid,
            sub_bin: SubBin::default(),
            coordinates: SensorCoordinates::default(),
            meridian: None,
            sensor,
            signal: vec![0.0; cells],
            stokes: vec![Stokes::default(); cells],
            ledger: SensorLedger::default(),
        })
    }

    /// Chooses how a hit is spread over the cells, as
    /// [`Eyebox::with_sub_bin`](crate::Eyebox::with_sub_bin) does.
    #[must_use]
    pub fn with_sub_bin(mut self, sub_bin: SubBin) -> Self {
        self.sub_bin = sub_bin;
        self
    }

    /// Chooses what the grid's two axes measure; the default is the detector's
    /// `(x, y)` in mm.
    ///
    /// The cells of [`SensorCoordinates::FieldAngle`] are in degrees, although the
    /// grid's fields are called `x_mm` and `y_mm`.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] after the first deposit, or if the point an
    /// angle is seen from is not a finite distance from the vertex.
    pub fn with_coordinates(mut self, coordinates: SensorCoordinates) -> Result<Self> {
        if self.ledger != SensorLedger::default() {
            return Err(Error::InvalidParameter(
                "a sensor map's coordinates must be set before the first deposit".into(),
            ));
        }
        self.coordinates = coordinates.validate().map_err(lift)?;
        Ok(self)
    }

    /// Adds one trace's hits on the detector.
    ///
    /// `wavelength_nm` is the traced ray's vacuum wavelength; a hit does not
    /// carry it. An unpolarized ray is two calls, one per orthogonal state.
    /// The map is untouched on an error.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector is not a plain absorber in the
    /// scene, its shape is not supported or does not suit the coordinates, a hit
    /// on it has no field (a scalar trace), or [`ProjectingSensor::expose`] refuses
    /// it.
    pub fn accumulate(&mut self, scene: &Scene, result: &TraceResult, wavelength_nm: f64) -> Result<()> {
        let detector = absorbing_detector(scene, self.detector).ok_or_else(|| {
            Error::InvalidParameter(format!(
                "projecting sensor surface {} must be a plain detector: absorbing and uncoated",
                self.detector
            ))
        })?;
        let frame = &detector.surface.frame;
        let geometry = &detector.surface.geometry;
        let flat = (Rehit::of(&detector.surface) == Rehit::Never).then(|| LocalAxes::flat(frame));
        if flat.is_none() {
            smooth_shape(geometry.as_ref()).map_err(lift)?;
        }
        let meridian = self.meridian_of(geometry)?;
        let mut exposures = Vec::with_capacity(result.detector_hits.len());
        for hit in result.detector_hits.iter().filter(|hit| hit.surface == self.detector) {
            let Some(field) = hit.field.as_ref() else {
                return Err(Error::InvalidParameter(
                    "a projecting sensor needs polarized hits; use a polarized trace".into(),
                ));
            };
            let local = frame.to_local_point(hit.point);
            let axes = match flat {
                Some(axes) => axes,
                None => LocalAxes::curved(frame, geometry.as_ref(), &local).map_err(lift)?,
            };
            let front = hit.direction.dot(&axes.z) > 0.0;
            let (n1, _) = detector.media(front, wavelength_nm);
            let exposure = self.sensor.expose_on(&axes, field, hit.direction, n1, wavelength_nm)?;
            let point = match (self.coordinates, &meridian) {
                (SensorCoordinates::FieldAngle { from_z_mm }, _) => {
                    azimuthal(&local, field_angle_deg(local.x.hypot(local.y), local.z, from_z_mm))
                }
                // A hit without an arc length is outside the map, as is its ρ.
                (SensorCoordinates::ArcLength, Some(meridian)) => meridian
                    .arc_to(&local)
                    .map_or_else(|| Vec2::new(local.x, local.y), |arc| azimuthal(&local, arc)),
                _ => Vec2::new(local.x, local.y),
            };
            exposures.push((point, exposure));
        }
        if let Some(meridian) = meridian {
            self.meridian = Some((Arc::clone(geometry), meridian));
        }
        for (point, exposure) in exposures {
            self.deposit(point, &exposure);
        }
        Ok(())
    }

    /// The meridian of `geometry`, if the coordinates are azimuthal.
    fn meridian_of(&self, geometry: &Arc<dyn Geometry>) -> Result<Option<Arc<Meridian>>> {
        if self.coordinates == SensorCoordinates::Projected {
            return Ok(None);
        }
        match &self.meridian {
            Some((known, meridian)) if Arc::ptr_eq(known, geometry) => Ok(Some(Arc::clone(meridian))),
            _ => {
                let reach = corner_radius(&self.grid);
                let meridian = Meridian::new(geometry, self.coordinates, reach).map_err(lift)?;
                Ok(Some(Arc::new(meridian)))
            }
        }
    }

    fn deposit(&mut self, point: Vec2, exposure: &SensorExposure) {
        let stokes = exposure.field.stokes();
        let ledger = &mut self.ledger;
        ledger.incident += exposure.incident;
        ledger.response_loss += exposure.response_loss;
        ledger.projected_away += exposure.projected_away;
        ledger.obliquity_loss += exposure.obliquity_loss;
        let (sensor, signal, map, nx) = (&self.sensor, &mut self.signal, &mut self.stokes, self.grid.nx);
        let inside = deposit_with(&self.grid, self.sub_bin, point, |cell, weight| {
            let part = Stokes {
                s0: stokes.s0 * weight,
                s1: stokes.s1 * weight,
                s2: stokes.s2 * weight,
                s3: stokes.s3 * weight,
            };
            let read = sensor
                .analyzer_at(cell % nx, cell / nx)
                .map_or(part.s0, |analyzer| analyzer.power(&part));
            signal[cell] += read;
            map[cell].add(&part);
            ledger.recorded += read;
            ledger.analyzer_loss += part.s0 - read;
        });
        if !inside {
            ledger.outside += stokes.s0;
        }
    }

    /// The cell grid.
    #[must_use]
    pub fn grid(&self) -> &MapGrid {
        &self.grid
    }

    /// What the grid's axes measure.
    #[must_use]
    pub fn coordinates(&self) -> SensorCoordinates {
        self.coordinates
    }

    /// The sensor model.
    #[must_use]
    pub fn sensor(&self) -> &ProjectingSensor {
        &self.sensor
    }

    /// What each cell reads, behind its analyzer, row-major `[iy·nx + ix]`.
    #[must_use]
    pub fn signal_map(&self) -> &[f64] {
        &self.signal
    }

    /// The true area in mm² of the detector surface in each cell; see
    /// [`sensor_cell_areas_mm2`](crate::sensor_cell_areas_mm2).
    ///
    /// # Errors
    /// As [`sensor_cell_areas_mm2`](crate::sensor_cell_areas_mm2).
    pub fn cell_areas_mm2(&self, scene: &Scene) -> Result<Vec<f64>> {
        let surface = scene
            .surface(self.detector)
            .ok_or_else(|| Error::InvalidParameter(format!("no surface with id {}", self.detector)))?;
        cell_areas_mm2(&surface.surface.geometry, &self.grid, self.coordinates).map_err(lift)
    }

    /// [`Self::signal_map`] per mm² of detector surface.
    ///
    /// A cell that holds none of the surface reads zero. [`SubBin::CloudInCell`]
    /// may move power over the rim of a hemisphere into such cells, or into cells
    /// with a sliver of surface; use [`SubBin::Nearest`] there.
    ///
    /// # Errors
    /// As [`Self::cell_areas_mm2`].
    pub fn irradiance_map(&self, scene: &Scene) -> Result<Vec<f64>> {
        let areas = self.cell_areas_mm2(scene)?;
        Ok(self
            .signal
            .iter()
            .zip(areas)
            .map(|(power, area)| if area > 0.0 { power / area } else { 0.0 })
            .collect())
    }

    /// The Stokes vector each cell is exposed to *in front of* its analyzer, in
    /// detector-local `(x, y)`; on a curved detector, in the axes carried to each
    /// hit.
    ///
    /// Only the in-plane field is in it, so at oblique incidence it is not the
    /// Stokes vector of the arriving wave.
    #[must_use]
    pub fn stokes_map(&self) -> &[Stokes] {
        &self.stokes
    }

    /// What every cell would read behind `analyzer` instead of its own: one
    /// channel of a sensor that measures several analyzers at the same place.
    #[must_use]
    pub fn channel(&self, analyzer: &Analyzer) -> Vec<f64> {
        self.stokes.iter().map(|stokes| analyzer.power(stokes)).collect()
    }

    /// Where the power went.
    #[must_use]
    pub fn ledger(&self) -> &SensorLedger {
        &self.ledger
    }
}
