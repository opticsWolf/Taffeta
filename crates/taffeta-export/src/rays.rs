//! Traced rays as polylines, grouped by field and wavelength.

use std::collections::BTreeMap;

use taffeta_core::material::lines;
use taffeta_core::{Ray, Vec3};
use taffeta_seq::aiming::{AimingMode, Launcher};
use taffeta_seq::analysis::{FanAxis, PupilPattern};
use taffeta_seq::field::Field;
use taffeta_seq::trace::TraceResult;
use taffeta_seq::{ResolvedSystem, SequentialSystem};
use taffeta_waveguide::{PathRecord, Scene, TraceConfig, Tracer};

/// One polyline of exact world-space ray hits, including the launch location.
#[derive(Clone, Debug)]
pub struct RayPath {
    /// Points ordered from the source to the last recorded hit.
    pub points: Vec<Vec3>,
    /// Energy carried by the segment from point `i` to point `i + 1`.
    pub segment_energy: Vec<f64>,
}

impl RayPath {
    /// Copy the sequential trace's launch point and hits in traversal order.
    pub fn from_sequential(trace: &TraceResult) -> Self {
        let points = std::iter::once(trace.start.origin)
            .chain(trace.records.iter().map(|record| record.point))
            .collect();
        Self {
            points,
            segment_energy: vec![trace.start.energy; trace.records.len()],
        }
    }

    /// Copy the waveguide path's launch point and recorded hits. A detector hit
    /// can be appended because the path record ends on its incoming segment.
    pub fn from_waveguide(ray: &Ray, path: &PathRecord, detector: Option<Vec3>) -> Self {
        let mut points = Vec::with_capacity(path.steps.len() + 2);
        let mut segment_energy = Vec::with_capacity(path.steps.len() + 1);
        let mut energy = ray.energy;
        points.push(ray.origin);
        for step in &path.steps {
            points.push(step.point);
            segment_energy.push(energy);
            energy = step.energy;
        }
        if let Some(point) = detector {
            points.push(point);
            segment_energy.push(energy);
        }
        Self { points, segment_energy }
    }
}

/// A set of rays sharing a field and wavelength.
#[derive(Clone, Debug)]
pub struct RayGroup {
    /// Index in the field label list.
    pub field: usize,
    /// Index in the wavelength list.
    pub wavelength: usize,
    /// Traced rays in this group.
    pub paths: Vec<RayPath>,
}

/// Ray groups and their controls, independent of the UI or renderer.
#[derive(Clone, Debug, Default)]
pub struct RaySet {
    /// Light-field labels in group index order.
    pub fields: Vec<String>,
    /// Wavelengths in nanometres in group index order.
    pub wavelengths_nm: Vec<f64>,
    /// Paths grouped by field and wavelength.
    pub groups: Vec<RayGroup>,
    /// Whether this set represents branched energy during waveguide travel.
    pub waveguide: bool,
}

/// Sequential ray color mode.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum RayColor {
    /// Visible wavelength to RGB.
    #[default]
    Wavelength,
    /// One RGB color per field.
    Field,
}

/// One drawable ray segment with a linear RGB color.
#[derive(Clone, Copy, Debug)]
pub struct RaySegment {
    /// Segment endpoints in world millimetres.
    pub points: [Vec3; 2],
    /// Linear RGB color.
    pub color: [f32; 3],
}

impl RaySet {
    /// Trace 9-sample meridional fans at three fields and Fraunhofer wavelengths.
    pub fn for_sequential(system: &SequentialSystem) -> Result<Self, Box<dyn std::error::Error>> {
        let system = system.resolve()?;
        let fields = if system.conjugate().is_infinite() {
            vec![Field::on_axis(), Field::angle_y(4.0), Field::angle_y(8.0)]
        } else {
            vec![
                Field::height(0.0, 0.0),
                Field::height(0.0, 4.0),
                Field::height(0.0, 8.0),
            ]
        };
        Self::fan(&system, &fields, &[lines::F, lines::D, lines::C], None)
    }

    /// Trace a meridional fan for every requested field and wavelength.
    pub fn fan(
        system: &ResolvedSystem,
        fields: &[Field],
        wavelengths: &[f64],
        pupil_radius_mm: Option<f64>,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        Self::fan_along(system, fields, wavelengths, pupil_radius_mm, FanAxis::Tangential, 9)
    }

    /// Trace a fan of `count` rays along one pupil axis for every requested
    /// field and wavelength.
    pub fn fan_along(
        system: &ResolvedSystem,
        fields: &[Field],
        wavelengths: &[f64],
        pupil_radius_mm: Option<f64>,
        axis: FanAxis,
        count: usize,
    ) -> Result<Self, Box<dyn std::error::Error>> {
        let pupils = PupilPattern::fan_points(axis, count);
        let mut groups = Vec::new();
        for (wavelength, &nm) in wavelengths.iter().enumerate() {
            let mut launcher = Launcher::new(system, nm)?.with_mode(AimingMode::Paraxial);
            if let Some(radius) = pupil_radius_mm {
                launcher = launcher.with_pupil_radius(radius);
            }
            for (field, &input) in fields.iter().enumerate() {
                let mut paths = Vec::new();
                for pupil in &pupils {
                    // A ray exactly on a fitted rim may vignette under floating
                    // point round-off; sample just inside the rim.
                    let trace = launcher.trace(input, pupil.scaled(0.98))?;
                    paths.push(RayPath::from_sequential(&trace));
                }
                groups.push(RayGroup {
                    field,
                    wavelength,
                    paths,
                });
            }
        }
        Ok(Self {
            fields: fields
                .iter()
                .map(|field| {
                    let (point, unit) = field
                        .angles_deg()
                        .map_or_else(|| (field.height_mm().unwrap_or_default(), "mm"), |point| (point, "°"));
                    if point.x == 0.0 {
                        format!("{:.1} {unit}", point.y)
                    } else {
                        format!("{:.1}, {:.1} {unit}", point.x, point.y)
                    }
                })
                .collect(),
            wavelengths_nm: wavelengths.to_vec(),
            groups,
            waveguide: false,
        })
    }

    /// Trace a fan of `count` rays for each field along `axis` and each
    /// wavelength.
    ///
    /// A field is an angle in degrees for an object at infinity, and a height in
    /// mm for an object at a finite distance.
    ///
    /// # Errors
    /// [`crate::Error::Invalid`] without a field, a wavelength or two rays, and when
    /// the engine cannot launch the rays, such as into a system without any
    /// semi-diameter.
    pub fn through(
        system: &SequentialSystem,
        fields: &[f64],
        wavelengths_nm: &[f64],
        axis: FanAxis,
        count: usize,
    ) -> crate::Result<Self> {
        if fields.is_empty() || wavelengths_nm.is_empty() || !(2..=1000).contains(&count) {
            return Err(crate::Error::Invalid(
                "rays need a field, a wavelength and a count from 2 to 1000".into(),
            ));
        }
        let system = system.resolve()?;
        let fields: Vec<Field> = fields
            .iter()
            .map(|&value| {
                let (x, y) = match axis {
                    FanAxis::Tangential => (0.0, value),
                    FanAxis::Sagittal => (value, 0.0),
                };
                if system.conjugate().is_infinite() {
                    Field::angle(x, y)
                } else {
                    Field::height(x, y)
                }
            })
            .collect();
        Self::fan_along(&system, &fields, wavelengths_nm, None, axis, count)
            .map_err(|error| crate::Error::Invalid(format!("the rays cannot be traced: {error}")))
    }

    /// Trace a waveguide launch bundle with bounded path recording.
    pub fn for_waveguide(scene: &Scene, rays: &[Ray], config: &TraceConfig) -> taffeta_waveguide::Result<Self> {
        let mut wavelengths_nm: Vec<_> = rays.iter().map(|ray| ray.wavelength_nm).collect();
        wavelengths_nm.sort_by(f64::total_cmp);
        wavelengths_nm.dedup();
        let mut groups: Vec<_> = (0..wavelengths_nm.len())
            .map(|wavelength| RayGroup {
                field: 0,
                wavelength,
                paths: Vec::new(),
            })
            .collect();
        let tracer = Tracer::new(scene, config);
        for (launch, result) in rays.iter().zip(tracer.trace(rays)?) {
            if let Ok(index) = wavelengths_nm.binary_search_by(|nm| nm.total_cmp(&launch.wavelength_nm)) {
                let paths = result
                    .paths
                    .iter()
                    .zip(result.detector_hits.iter())
                    .map(|(path, hit)| RayPath::from_waveguide(launch, path, Some(hit.point)));
                groups[index].paths.extend(paths);
            }
        }
        Ok(Self {
            fields: vec!["Launch".into()],
            wavelengths_nm,
            groups,
            waveguide: true,
        })
    }

    /// Filter paths by display controls, coalesce shared waveguide segments and
    /// return at most `cap` segments, strongest first for waveguides.
    pub fn segments(
        &self,
        fields: &[bool],
        wavelengths: &[bool],
        color: RayColor,
        floor: f64,
        cap: usize,
    ) -> Vec<RaySegment> {
        let mut output = Vec::new();
        let mut wave_segments = BTreeMap::<_, (RaySegment, f64)>::new();
        for group in self.groups.iter().filter(|g| {
            fields.get(g.field).copied().unwrap_or(false) && wavelengths.get(g.wavelength).copied().unwrap_or(false)
        }) {
            let rgb = match color {
                RayColor::Wavelength => wavelength_color(self.wavelengths_nm[group.wavelength]),
                RayColor::Field => {
                    const COLORS: [[f32; 3]; 3] = [[0.08, 0.88, 0.52], [0.98, 0.50, 0.12], [0.57, 0.47, 1.0]];
                    COLORS[group.field % COLORS.len()]
                }
            };
            for path in &group.paths {
                for (points, &energy) in path.points.windows(2).zip(&path.segment_energy) {
                    let points = [points[0], points[1]];
                    if points[0] == points[1] {
                        continue;
                    }
                    if self.waveguide {
                        if energy < floor {
                            continue;
                        }
                        let key = points.map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]);
                        let segment = RaySegment {
                            points,
                            color: energy_color(energy),
                        };
                        let old = wave_segments.entry(key).or_insert((segment, energy));
                        if old.1 < energy {
                            *old = (segment, energy);
                        }
                    } else {
                        if output.len() == cap {
                            return output;
                        }
                        output.push(RaySegment { points, color: rgb });
                    }
                }
            }
        }
        if self.waveguide {
            let mut strongest: Vec<_> = wave_segments.into_values().collect();
            strongest.sort_by(|(_, a), (_, b)| b.total_cmp(a));
            output.extend(strongest.into_iter().take(cap).map(|(segment, _)| segment));
        }
        output
    }
}

/// The colour a ray is written with in a file, gamma-encoded sRGB. Light outside
/// the visible range is grey, as it has no colour.
pub(crate) fn shown_color(wavelength_nm: f64) -> [f32; 3] {
    let rgb = wavelength_color(wavelength_nm);
    if rgb == [0.0; 3] { [0.45; 3] } else { rgb }
}

fn energy_color(energy: f64) -> [f32; 3] {
    let t = ((energy.max(1e-8).log10() + 8.0) / 8.0).clamp(0.0, 1.0) as f32;
    [0.18 + 0.75 * t, 0.20 + 0.62 * t, 0.42 - 0.26 * t]
}

fn wavelength_color(wavelength: f64) -> [f32; 3] {
    let rgb = taffeta_color::wavelength_display_rgb(wavelength);
    [rgb[0] as f32, rgb[1] as f32, rgb[2] as f32]
}
