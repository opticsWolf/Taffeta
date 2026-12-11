//! Eyebox maps: where the delivered light lands, and how even it is.
//!
//! An eye is a small aperture somewhere in front of the plate, and the two
//! numbers an AR waveguide is judged on are the fraction of the source flux
//! that reaches it (*efficiency*, `Φ_eye / Φ_in`) and how flat that flux is
//! across its area (*uniformity*, `min/max` and the nine-point ratio), per
//! field angle and per wavelength (MANIFEST §5.5). Neither collected source
//! has that: `nonseq/detector.rs` is a flat irradiance grid and Optiland's
//! detectors are sequential.
//!
//! [`Eyebox`] is the accumulator. It takes a detector surface of the
//! [`Scene`] — a plane in a [`Frame`](taffeta_core::Frame), whose local (x, y)
//! *is* the eyebox coordinate — and bins the delivered energy by field,
//! wavelength and (x, y) cell. The map is radiometric because the source
//! weights are ([`SourceGrid`]), and the metrics are ratios of those weights,
//! so the answer does not depend on the flux scale.
//!
//! The algorithm follows the beam-tracing model of
//! *Optimizing the uniformity and efficiency of AR waveguide displays with an
//! open-source beam tracing method*, Opt. Express, doi 10.1364/OE.570463
//! (cited, no code taken), which optimises exactly these two quantities over
//! an eyebox sweep.

use taffeta_core::Vec3;

use crate::error::{positive, Error, Result};
use crate::scene::Scene;
use crate::source::SourceGrid;
use crate::trace::TraceResult;

/// The fractional positions of the nine points of the ISO/ANSI uniformity
/// ratio, i.e. 10 %, 50 % and 90 % of each axis.
const NINE_POINT: [f64; 3] = [0.1, 0.5, 0.9];

/// A flatness figure of merit over an eyebox map.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Uniformity {
    /// Smallest occupied bin.
    pub min: f64,
    /// Largest bin.
    pub max: f64,
    /// `min / max`, i.e. 1.0 for a perfectly flat map; 0 when empty.
    pub min_over_max: f64,
    /// `min / max` over the nine points at 10 %, 50 % and 90 % of each axis.
    pub nine_point: f64,
    /// Bins holding any energy.
    pub occupied: usize,
    /// Total bins in the map.
    pub bins: usize,
}

impl Uniformity {
    /// Computes the metrics of one map, laid out row-major with `bins_y` rows.
    ///
    /// `min` and `max` are taken over the *occupied* bins — a completely dark
    /// corner is not a brightness variation but a different failure, and
    /// [`Uniformity::occupied`] against [`Uniformity::bins`] reports it. The
    /// nine-point ratio does count a dark sample as zero, so a comb of lit
    /// teeth among dark gaps fails it.
    #[must_use]
    pub fn of(map: &[f64], bins_x: usize, bins_y: usize) -> Self {
        let occupied = map.iter().filter(|v| **v > 0.0).count();
        let max = map.iter().copied().fold(0.0_f64, f64::max);
        let min = map.iter().filter(|v| **v > 0.0).fold(f64::INFINITY, |a, b| a.min(*b));
        let min = if occupied == 0 { 0.0 } else { min };
        let min_over_max = if max > 0.0 { min / max } else { 0.0 };
        let mut nine = Vec::with_capacity(9);
        for fy in NINE_POINT {
            for fx in NINE_POINT {
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let ix = ((fx * (bins_x.saturating_sub(1)) as f64).round() as usize).min(bins_x.saturating_sub(1));
                #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                let iy = ((fy * (bins_y.saturating_sub(1)) as f64).round() as usize).min(bins_y.saturating_sub(1));
                nine.push(map.get(iy * bins_x + ix).copied().unwrap_or(0.0));
            }
        }
        let nine_max = nine.iter().copied().fold(0.0_f64, f64::max);
        let nine_min = nine.iter().copied().fold(f64::INFINITY, f64::min);
        let nine_point = if nine_max > 0.0 { nine_min / nine_max } else { 0.0 };
        Self { min, max, min_over_max, nine_point, occupied, bins: map.len() }
    }
}

/// Delivered energy binned by field, wavelength and eyebox position.
#[derive(Debug, Clone)]
pub struct Eyebox {
    /// Surface id of the detector plane in the scene.
    pub detector: usize,
    /// Cells along the detector's local x.
    pub bins_x: usize,
    /// Cells along the detector's local y.
    pub bins_y: usize,
    /// Eyebox extent along local x, mm.
    pub extent_x_mm: (f64, f64),
    /// Eyebox extent along local y, mm.
    pub extent_y_mm: (f64, f64),
    /// Field samples.
    pub n_fields: usize,
    /// Wavelength samples.
    pub n_wavelengths: usize,
    /// `[field][λ][iy·bins_x + ix]` energies.
    bins: Vec<f64>,
    /// `[field][λ]` energy delivered to the detector, inside the extent or not.
    delivered: Vec<f64>,
    /// `[field][λ]` energy launched.
    launched: Vec<f64>,
    /// Energy delivered outside the extent.
    outside: f64,
}

impl Eyebox {
    /// An accumulator for a detector surface and a rectangular eyebox.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if a bin count is zero or an extent is
    /// empty or not finite.
    pub fn new(
        detector: usize,
        bins_x: usize,
        bins_y: usize,
        extent_x_mm: (f64, f64),
        extent_y_mm: (f64, f64),
        n_fields: usize,
        n_wavelengths: usize,
    ) -> Result<Self> {
        if bins_x == 0 || bins_y == 0 {
            return Err(Error::InvalidParameter("eyebox needs at least one bin per axis".into()));
        }
        if n_fields == 0 || n_wavelengths == 0 {
            return Err(Error::InvalidParameter("eyebox needs at least one field and wavelength".into()));
        }
        positive(extent_x_mm.1 - extent_x_mm.0, "eyebox x extent")?;
        positive(extent_y_mm.1 - extent_y_mm.0, "eyebox y extent")?;
        if !(extent_x_mm.0.is_finite()
            && extent_y_mm.0.is_finite()
            && extent_x_mm.1.is_finite()
            && extent_y_mm.1.is_finite())
        {
            return Err(Error::InvalidParameter("eyebox extent must be finite".into()));
        }
        let cells = n_fields * n_wavelengths;
        Ok(Self {
            detector,
            bins_x,
            bins_y,
            extent_x_mm,
            extent_y_mm,
            n_fields,
            n_wavelengths,
            bins: vec![0.0; cells * bins_x * bins_y],
            delivered: vec![0.0; cells],
            launched: vec![0.0; cells],
            outside: 0.0,
        })
    }

    /// An accumulator for a detector and a source grid, taking the bin counts
    /// and the eye relief from the arguments.
    ///
    /// # Errors
    /// See [`Eyebox::new`].
    pub fn from_source(
        detector: usize,
        grid: &SourceGrid,
        bins_x: usize,
        bins_y: usize,
        half_width_mm: f64,
        half_height_mm: f64,
    ) -> Result<Self> {
        let half_width_mm = positive(half_width_mm, "eyebox half-width")?;
        let half_height_mm = positive(half_height_mm, "eyebox half-height")?;
        Self::new(
            detector,
            bins_x,
            bins_y,
            (-half_width_mm, half_width_mm),
            (-half_height_mm, half_height_mm),
            grid.n_fields(),
            grid.n_wavelengths(),
        )
    }

    /// Index of the flat `[field][λ]` vector.
    fn slot(&self, field: usize, wavelength: usize) -> Option<usize> {
        if field >= self.n_fields || wavelength >= self.n_wavelengths {
            return None;
        }
        Some(field * self.n_wavelengths + wavelength)
    }

    /// The offset of one (field, λ) map in [`Eyebox::bins`].
    fn offset(&self, slot: usize) -> usize {
        slot * self.bins_x * self.bins_y
    }

    /// Bins one trace's delivered energy, using the scene to localise the
    /// detector hits.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the detector id is not in the scene.
    pub fn accumulate(&mut self, scene: &Scene, result: &TraceResult, field: usize, wavelength: usize) -> Result<()> {
        let Some(slot) = self.slot(field, wavelength) else {
            return Err(Error::InvalidParameter(format!(
                "field {field} or wavelength {wavelength} is outside the eyebox grid"
            )));
        };
        if scene.surface(self.detector).is_none() {
            return Err(Error::InvalidParameter(format!("no surface with id {}", self.detector)));
        }
        self.launched[slot] += result.input;
        for hit in &result.detector_hits {
            if hit.surface != self.detector {
                continue;
            }
            self.delivered[slot] += hit.energy;
            if let Some((ix, iy)) = scene.surface(self.detector).and_then(|s| self.bin(&s.surface.frame.to_local_point(hit.point))) {
                let offset = self.offset(slot);
                self.bins[offset + iy * self.bins_x + ix] += hit.energy;
            } else {
                self.outside += hit.energy;
            }
        }
        Ok(())
    }

    /// Bins a whole batch of traces against a source's rays.
    ///
    /// # Errors
    /// [`Error::ShapeMismatch`] if the batch and the ray list differ in
    /// length; see [`Eyebox::accumulate`].
    pub fn accumulate_batch(
        &mut self,
        scene: &Scene,
        rays: &[crate::source::SourceRay],
        results: &[TraceResult],
    ) -> Result<()> {
        if rays.len() != results.len() {
            return Err(Error::ShapeMismatch(format!(
                "{} source rays against {} results",
                rays.len(),
                results.len()
            )));
        }
        for (source_ray, result) in rays.iter().zip(results) {
            self.accumulate(scene, result, source_ray.field, source_ray.wavelength)?;
        }
        Ok(())
    }

    /// The (ix, iy) cell of a point in the detector's local frame, or `None`
    /// outside the extent.
    fn bin(&self, local: &Vec3) -> Option<(usize, usize)> {
        let (x0, x1) = self.extent_x_mm;
        let (y0, y1) = self.extent_y_mm;
        if local.x < x0 || local.x > x1 || local.y < y0 || local.y > y1 {
            return None;
        }
        #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let ix = (((local.x - x0) / (x1 - x0) * self.bins_x as f64) as usize).min(self.bins_x - 1);
        #[allow(clippy::cast_precision_loss, clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        let iy = (((local.y - y0) / (y1 - y0) * self.bins_y as f64) as usize).min(self.bins_y - 1);
        Some((ix, iy))
    }

    /// The map of one field and wavelength, row-major with [`Eyebox::bins_y`]
    /// rows.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn map(&self, field: usize, wavelength: usize) -> Result<&[f64]> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("map index outside the eyebox grid".into()))?;
        let offset = self.offset(slot);
        let len = self.bins_x * self.bins_y;
        self.bins
            .get(offset..offset + len)
            .ok_or_else(|| Error::InvalidParameter("map slice outside the accumulator".into()))
    }

    /// Total energy delivered to the detector for one field and wavelength,
    /// including hits outside the eyebox extent.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn delivered(&self, field: usize, wavelength: usize) -> Result<f64> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("delivered index outside the eyebox grid".into()))?;
        Ok(self.delivered[slot])
    }

    /// Energy launched for one field and wavelength.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn launched(&self, field: usize, wavelength: usize) -> Result<f64> {
        let slot = self
            .slot(field, wavelength)
            .ok_or_else(|| Error::InvalidParameter("launched index outside the eyebox grid".into()))?;
        Ok(self.launched[slot])
    }

    /// Energy delivered outside the eyebox extent, over the whole run.
    #[must_use]
    pub fn outside(&self) -> f64 {
        self.outside
    }

    /// `Φ_eye / Φ_in` for one field and wavelength.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn efficiency(&self, field: usize, wavelength: usize) -> Result<f64> {
        let delivered = self.delivered(field, wavelength)?;
        let launched = self.launched(field, wavelength)?;
        Ok(if launched > 0.0 { delivered / launched } else { 0.0 })
    }

    /// `Φ_eye / Φ_in` over the whole run.
    #[must_use]
    pub fn efficiency_all(&self) -> f64 {
        let delivered: f64 = self.delivered.iter().sum();
        let launched: f64 = self.launched.iter().sum();
        if launched > 0.0 { delivered / launched } else { 0.0 }
    }

    /// Uniformity of one field and wavelength.
    ///
    /// # Errors
    /// See [`Eyebox::map`].
    pub fn uniformity(&self, field: usize, wavelength: usize) -> Result<Uniformity> {
        Ok(Uniformity::of(self.map(field, wavelength)?, self.bins_x, self.bins_y))
    }

    /// Uniformity across `λ` of one field: the min/max of the per-wavelength
    /// efficiencies, which is the colour-uniformity figure a waveguide is
    /// judged on.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the field is outside the grid.
    pub fn wavelength_uniformity(&self, field: usize) -> Result<Uniformity> {
        let mut values = Vec::with_capacity(self.n_wavelengths);
        for wavelength in 0..self.n_wavelengths {
            values.push(self.efficiency(field, wavelength)?);
        }
        let max = values.iter().copied().fold(0.0_f64, f64::max);
        let min = values.iter().copied().fold(f64::INFINITY, f64::min);
        Ok(Uniformity {
            min,
            max,
            min_over_max: if max > 0.0 { min / max } else { 0.0 },
            nine_point: if max > 0.0 { min / max } else { 0.0 },
            occupied: values.iter().filter(|v| **v > 0.0).count(),
            bins: values.len(),
        })
    }

    /// Whether the delivered energy of every field and wavelength plus what
    /// landed outside the extent equals what the traces reported delivered.
    ///
    /// # Errors
    /// [`Error::InvalidParameter`] if the indices are outside the grid.
    pub fn closes(&self, tolerance: f64, reference: f64) -> bool {
        (self.delivered.iter().sum::<f64>() + self.outside - reference).abs() <= tolerance
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;

    use taffeta_core::geometry::Conic;
    use taffeta_core::interaction::Absorbing;
    use taffeta_core::material::Constant;
    use taffeta_core::{Aperture, Frame, Material, Surface};

    use crate::scene::SceneSurface;
    use crate::source::{FieldGrid, PupilGrid};
    use crate::trace::{TraceConfig, Tracer};

    fn air() -> Arc<dyn Material> {
        Arc::new(Constant::real("air", 1.0))
    }

    fn scene_with_detector() -> Result<(Scene, usize)> {
        let mut scene = Scene::new();
        let detector = scene.push(
            SceneSurface::new(
                Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                    .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 10.0))?)
                    .with_aperture(Aperture::rectangular(50.0, 50.0)),
                air(),
                air(),
            )
            .detector(),
        );
        Ok((scene, detector))
    }

    #[test]
    fn a_flat_map_has_unit_uniformity() -> Result<()> {
        let uniformity = Uniformity::of(&[1.0; 16], 4, 4);
        assert!((uniformity.min_over_max - 1.0).abs() < 1e-15);
        assert!((uniformity.nine_point - 1.0).abs() < 1e-15);
        assert_eq!(uniformity.occupied, 16);
        assert_eq!(uniformity.bins, 16);
        Ok(())
    }

    #[test]
    fn a_comb_map_is_caught_by_the_nine_point_ratio() {
        let mut map = vec![0.0; 16];
        map[5] = 1.0;
        let uniformity = Uniformity::of(&map, 4, 4);
        // One lit bin of sixteen: brightness over the lit bins is flat, but
        // every nine-point sample is dark.
        assert!((uniformity.min_over_max - 1.0).abs() < 1e-15);
        assert_eq!(uniformity.occupied, 1);
        assert_eq!(uniformity.bins, 16);
        assert!((uniformity.nine_point).abs() < 1e-15);
    }

    #[test]
    fn delivered_energy_lands_in_the_right_cell() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let grid = SourceGrid::new(Vec3::new(3.0, -2.0, 0.0), Vec3::z(), vec![532.0])?
            .with_fields(FieldGrid::axial())?
            .with_pupil(PupilGrid::point())?;
        let rays = grid.rays()?;
        let results = Tracer::new(&scene, &TraceConfig::deterministic()).trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
        let mut eyebox = Eyebox::new(detector, 5, 5, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        eyebox.accumulate_batch(&scene, &rays, &results)?;
        assert!((eyebox.efficiency(0, 0)? - 1.0).abs() < 1e-12);
        let map = eyebox.map(0, 0)?;
        assert_eq!(map.iter().filter(|v| **v > 0.0).count(), 1);
        // x = 3 mm of a [-5, 5] extent over 5 bins: bin 4; y = -2 mm: bin 1.
        assert!((map[9] - 1.0).abs() < 1e-12);
        assert!((eyebox.outside()).abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn hits_outside_the_extent_are_counted_separately() -> Result<()> {
        let (scene, detector) = scene_with_detector()?;
        let grid = SourceGrid::new(Vec3::new(30.0, 0.0, 0.0), Vec3::z(), vec![532.0])?;
        let rays = grid.rays()?;
        let results = Tracer::new(&scene, &TraceConfig::deterministic()).trace(&rays.iter().map(|r| r.ray).collect::<Vec<_>>())?;
        let mut eyebox = Eyebox::new(detector, 4, 4, (-5.0, 5.0), (-5.0, 5.0), 1, 1)?;
        eyebox.accumulate_batch(&scene, &rays, &results)?;
        assert!((eyebox.outside() - 1.0).abs() < 1e-12);
        assert!((eyebox.efficiency(0, 0)? - 1.0).abs() < 1e-12);
        assert!(eyebox.map(0, 0)?.iter().all(|v| *v == 0.0));
        Ok(())
    }
}
