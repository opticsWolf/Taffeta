//! Sample the primary polarized paths of a non-sequential prism for diffraction.

use core::f64::consts::TAU;

use taffeta_core::compensated::CompensatedSum;
use taffeta_core::fresnel::Index;
use taffeta_core::interaction::InteractionKind;
use taffeta_core::polarization::{ComplexField, JonesMatrix, JonesVector, as_complex, dot_real};
use taffeta_core::{Aperture, Frame, Ray, Vec2, Vec3};
use taffeta_seq::{analysis::JonesPupil, field::Field};
use taffeta_waveguide::{Rehit, Scene, SceneSurface, SurfaceRole, TraceConfig, Tracer};

use crate::{Error, Result};

/// A ridge strip on a collimated pupil. Its axis comes from the prism geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RidgeMask {
    /// Two points on the ridge, in world coordinates and mm.
    pub ridge: [Vec3; 2],
    /// Full obscured width in the launch pupil plane, perpendicular to the
    /// projected ridge, in mm. Zero disables the strip.
    pub width_mm: f64,
}

/// Configuration for sampling a collimated pupil through a prism scene.
#[derive(Debug, Clone)]
pub struct PrismPupilSpec<'a> {
    /// Launch plane. Local x/y define grid columns/rows and the input Jones
    /// axes; local +z is the direction of all launched rays.
    pub launch_frame: Frame,
    /// Number of samples on each side of the square grid.
    pub size: usize,
    /// Distance from the first to last sample centre, in mm.
    pub diameter_mm: f64,
    /// Aperture in launch-plane coordinates, in mm.
    pub aperture: Aperture,
    /// Vacuum wavelength in nm.
    pub wavelength_nm: f64,
    /// Absorbing detector on the exit side of the prism.
    pub detector: usize,
    /// Allowed primary routes, each listing the surfaces in order before the
    /// detector. For an Amici these are the two roof orders. Other paths,
    /// including ghosts, are rejected.
    pub routes: &'a [&'a [usize]],
    /// Common orthonormal transverse Jones axes on the exit side.
    pub output_axes: [Vec3; 2],
    /// Optional projected ridge strip.
    pub ridge: Option<RidgeMask>,
    /// Field label for the diffraction results.
    pub field: Field,
    /// Exit medium index and direction-cosine bandwidth on the two grid axes,
    /// set by the imaging optics that follow the prism.
    pub n_image: f64,
    /// Sagittal and tangential bandwidth, in direction cosines.
    pub bandwidth: Vec2,
}

/// One transmitted pupil sample before applying the source Jones vector.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PrismPupilSample {
    /// Interface transfer between the two common bases, including the Fresnel
    /// phases and amplitude, before propagation phase or the ridge mask.
    pub jones: JonesMatrix,
    /// Optical path difference to the first transmitted sample, in mm.
    pub opd_mm: f64,
    /// Area fraction open within the sampled pupil cell, used as an amplitude
    /// multiplier for the cell-averaged complex pupil.
    pub ridge_amplitude: f64,
}

/// Row-major primary-path prism samples and their diffraction calibration.
#[derive(Debug, Clone, PartialEq)]
pub struct PrismPupil {
    samples: Vec<Option<PrismPupilSample>>,
    size: usize,
    wavelength_nm: f64,
    field: Field,
    n_image: f64,
    bandwidth: Vec2,
}

impl PrismPupil {
    /// The grid in launch-pupil order. Obscured and vignetted samples are empty.
    #[must_use]
    pub fn samples(&self) -> &[Option<PrismPupilSample>] {
        &self.samples
    }

    /// Applies a launch polarization and the diffraction code's
    /// `exp(−2πi·OPD/λ)` propagation phase.
    ///
    /// # Errors
    /// As [`JonesPupil::new`], including when the input gives a dark pupil.
    pub fn for_polarization(&self, input: JonesVector) -> Result<JonesPupil> {
        let wavenumber = TAU / (self.wavelength_nm * 1e-6);
        let zero = JonesVector::new(Index::default(), Index::default());
        let fields: Vec<_> = self
            .samples
            .iter()
            .map(|sample| {
                sample.map_or(zero, |sample| {
                    let factor = Index::from_polar(sample.ridge_amplitude, -wavenumber * sample.opd_mm);
                    let field = input.apply(&sample.jones);
                    JonesVector::new(field.ex * factor, field.ey * factor)
                })
            })
            .collect();
        Ok(JonesPupil::new(
            self.size,
            &fields,
            self.field,
            self.wavelength_nm,
            self.n_image,
            self.bandwidth,
        )?)
    }
}

/// Trace the two input basis states through a non-sequential prism.
///
/// The returned grid is indexed on the launch plane. Use it for collimated
/// primary paths that map the entrance grid to the exit pupil without spatially
/// varying magnification. Supply an exit detector normal to the output beam
/// for a planar phase reference. The ridge is orthographically projected along
/// the launch direction onto that grid.
///
/// # Errors
/// An invalid grid, calibration, detector, route or ridge; an ambiguous
/// primary path, a non-transverse output basis, a completely dark grid,
/// or a ray trace error.
pub fn trace_prism_pupil(scene: &Scene, spec: &PrismPupilSpec<'_>) -> Result<PrismPupil> {
    let count = spec
        .size
        .checked_mul(spec.size)
        .filter(|_| spec.size >= 2)
        .ok_or_else(|| Error::InvalidParameter("invalid prism pupil grid size".into()))?;
    if ![
        spec.diameter_mm,
        spec.wavelength_nm,
        spec.n_image,
        spec.bandwidth.x,
        spec.bandwidth.y,
    ]
    .into_iter()
    .all(|value| value.is_finite() && value > 0.0)
    {
        return Err(Error::InvalidParameter("invalid prism pupil calibration".into()));
    }
    let detector = scene
        .surface(spec.detector)
        .filter(|detector| {
            detector.role == SurfaceRole::Detector
                && detector.surface.interaction.kind() == InteractionKind::Absorb
                && Rehit::of(&detector.surface) == Rehit::Never
        })
        .ok_or_else(|| Error::InvalidParameter("the prism pupil needs a planar absorbing exit detector".into()))?;
    if spec.routes.is_empty()
        || spec
            .routes
            .iter()
            .any(|route| route.is_empty() || route.iter().any(|&id| id >= scene.len() || id == spec.detector))
    {
        return Err(Error::InvalidParameter("invalid prism pupil routes".into()));
    }
    let [x_out, y_out] = spec.output_axes;
    let normal = x_out.cross(&y_out);
    if ![
        (x_out.norm_squared() - 1.0),
        (y_out.norm_squared() - 1.0),
        x_out.dot(&y_out),
    ]
    .into_iter()
    .all(|residual| residual.abs() < 1e-12)
        || normal.dot(&detector.surface.frame.axis()).abs() < 1.0 - 1e-12
    {
        return Err(Error::InvalidParameter(
            "the output axes must be orthonormal in the detector plane".into(),
        ));
    }

    let max_depth = spec.routes.iter().map(|route| route.len()).max().unwrap_or_default();
    let max_depth = u32::try_from(max_depth)
        .map_err(|_| Error::InvalidParameter("the prism route depth exceeds the trace limit".into()))?;
    let config = TraceConfig::deterministic()
        .recording(usize::MAX)
        .with_max_depth(max_depth);
    let tracer = Tracer::new(scene, &config);
    let x_in = spec.launch_frame.to_global_direction(Vec3::x());
    let y_in = spec.launch_frame.to_global_direction(Vec3::y());
    let inputs = [as_complex(&x_in), as_complex(&y_in)];
    let pitch = spec.diameter_mm / (spec.size - 1) as f64;
    let strip = spec
        .ridge
        .map(|ridge| ProjectedStrip::new(ridge, &spec.launch_frame, pitch))
        .transpose()?
        .flatten();
    let mut samples = Vec::with_capacity(count);
    let mut reference = None;
    for row in 0..spec.size {
        for column in 0..spec.size {
            let point = Vec2::new(
                column as f64 * pitch - spec.diameter_mm / 2.0,
                row as f64 * pitch - spec.diameter_mm / 2.0,
            );
            let amplitude = strip.map_or(1.0, |strip| strip.open_fraction(point));
            let sample = if amplitude > 0.0 && spec.aperture.contains(point.x, point.y) {
                let ray = Ray::new(
                    spec.launch_frame.to_global_point(Vec3::new(point.x, point.y, 0.0)),
                    spec.launch_frame.axis(),
                    spec.wavelength_nm,
                    1.0,
                )?;
                let mut columns = [[Index::default(); 2]; 2];
                let mut path_length = None;
                let mut primary_route = None;
                for (column, input) in columns.iter_mut().zip(&inputs) {
                    if let Some((route, field, opl)) = primary_column(&tracer, spec, detector, &ray, input)? {
                        if primary_route.is_some_and(|previous| previous != route)
                            || path_length.is_some_and(|previous| previous != opl)
                        {
                            return Err(Error::InvalidParameter("ambiguous primary prism path".into()));
                        }
                        *column = field;
                        path_length = Some(opl);
                        primary_route = Some(route);
                    }
                }
                path_length.map(|mut path| {
                    let reference = reference.get_or_insert(path);
                    path.add(-reference.plain());
                    path.add(-reference.compensation());
                    let [[a, c], [b, d]] = columns;
                    PrismPupilSample {
                        jones: JonesMatrix::new(a, b, c, d),
                        opd_mm: path.value(),
                        ridge_amplitude: amplitude,
                    }
                })
            } else {
                None
            };
            samples.push(sample);
        }
    }
    if reference.is_none() {
        return Err(Error::InvalidParameter(
            "no primary prism paths reached the exit pupil".into(),
        ));
    }
    Ok(PrismPupil {
        samples,
        size: spec.size,
        wavelength_nm: spec.wavelength_nm,
        field: spec.field,
        n_image: spec.n_image,
        bandwidth: spec.bandwidth,
    })
}

fn primary_column(
    tracer: &Tracer<'_>,
    spec: &PrismPupilSpec<'_>,
    detector: &SceneSurface,
    ray: &Ray,
    input: &ComplexField,
) -> Result<Option<(usize, [Index; 2], CompensatedSum)>> {
    let result = tracer.trace_one_polarized_field(ray, input, 0)?;
    let mut matches = result
        .trace
        .detector_hits
        .iter()
        .zip(&result.trace.paths)
        .filter(|(hit, _)| hit.surface == spec.detector)
        .filter_map(|(hit, path)| {
            let route = spec
                .routes
                .iter()
                .position(|ids| path.surface_ids().eq(ids.iter().copied()))?;
            Some((route, hit, path))
        });
    let Some((route, hit, path)) = matches.next() else {
        return Ok(None);
    };
    if matches.next().is_some() {
        return Err(Error::InvalidParameter("ambiguous primary prism path".into()));
    }
    let [x_out, y_out] = spec.output_axes;
    if hit.direction.dot(&x_out).abs() > 1e-10 || hit.direction.dot(&y_out).abs() > 1e-10 {
        return Err(Error::InvalidParameter(
            "the primary ray is oblique to the exit pupil".into(),
        ));
    }
    let (Some(field), Some(last)) = (hit.field, path.steps.last()) else {
        return Err(Error::InvalidParameter(
            "the primary prism path has no field or segments".into(),
        ));
    };
    let front = hit.direction.dot(&detector.surface.frame.axis()) > 0.0;
    let (index, _) = detector.media(front, spec.wavelength_nm);
    let mut opl = CompensatedSum::of(path.steps.iter().map(|s| s.n_before * s.segment_mm));
    opl.add(index.re * (hit.point - last.point).norm());
    Ok(Some((route, [dot_real(&field, &x_out), dot_real(&field, &y_out)], opl)))
}

#[derive(Clone, Copy)]
struct ProjectedStrip {
    point: Vec2,
    normal: Vec2,
    half_width: f64,
    half_span: [f64; 2],
}

impl ProjectedStrip {
    fn new(ridge: RidgeMask, frame: &Frame, pitch: f64) -> Result<Option<Self>> {
        if !ridge.width_mm.is_finite() || ridge.width_mm < 0.0 {
            return Err(Error::InvalidParameter(
                "ridge width must be finite and nonnegative".into(),
            ));
        }
        if ridge.width_mm == 0.0 {
            return Ok(None);
        }
        let [start, end] = ridge.ridge.map(|vertex| frame.to_local_point(vertex).xy());
        let tangent = end - start;
        let length = tangent.norm();
        if !length.is_finite() || length <= 1e-12 {
            return Err(Error::InvalidParameter(
                "the ridge needs a line in the launch pupil".into(),
            ));
        }
        let normal = Vec2::new(-tangent.y, tangent.x) / length;
        let span = normal.abs() * (pitch / 2.0);
        Ok(Some(Self {
            point: start,
            normal,
            half_width: ridge.width_mm / 2.0,
            half_span: [span.x.max(span.y), span.x.min(span.y)],
        }))
    }

    // The projected coordinate of a uniform square cell is the sum of two
    // uniforms. Its density is trapezoidal, triangular at 45 degrees.
    fn open_fraction(self, point: Vec2) -> f64 {
        let offset = self.normal.dot(&(point - self.point));
        let [a, b] = self.half_span;
        let cdf = |value: f64| {
            let distance = value.abs();
            let tail = if distance >= a + b {
                0.0
            } else if distance <= a - b {
                0.5 - distance / (2.0 * a)
            } else {
                (a + b - distance).powi(2) / (8.0 * a * b)
            };
            if value < 0.0 { tail } else { 1.0 - tail }
        };
        1.0 - (cdf(self.half_width - offset) - cdf(-self.half_width - offset))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_diagonal_strip_leaves_two_triangular_corners() -> Result<()> {
        let ridge = RidgeMask {
            ridge: [-Vec3::new(1.0, 1.0, 0.0), Vec3::new(1.0, 1.0, 0.0)],
            width_mm: core::f64::consts::FRAC_1_SQRT_2,
        };
        let strip = ProjectedStrip::new(ridge, &Frame::translation(Vec3::zeros())?, 1.0)?
            .ok_or_else(|| Error::InvalidParameter("expected a nonzero strip".into()))?;
        assert!((strip.open_fraction(Vec2::zeros()) - 0.25).abs() < 1e-12);
        Ok(())
    }
}
