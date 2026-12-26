//! Clear-aperture sizing from the ray footprint.
//!
//! A prescription's semi-diameters are either given (a lens edge a designer
//! pinned, the stop) or implied by the beam. This module does the second:
//! [`SequentialSystem::solve_semi_diameters`] traces the marginal and chief rays
//! of every field at every wavelength and writes each solved surface's clear
//! semi-diameter from the largest ray height that lands on it.
//!
//! # What is traced
//!
//! For each field the chief ray (the stop centre) and a ring of
//! [`FOOTPRINT_RING_SAMPLES`] rays on the stop edge, aimed at the **real** stop
//! with [`AimingMode::RealIterative`], so the bundle is the one the stop really
//! admits rather than its paraxial approximation. The pupil radius is the
//! paraxial entrance pupil of the same stop, so normalized radius 1 means the
//! stop edge; the ring itself is aimed a part in a million inside it, for the
//! reason `BOUNDARY_INSET` gives.
//!
//! Heights are surface-local radial distances, the same measure
//! [`taffeta_core::Aperture::max_radial_extent`] reports, so the solved value is
//! directly the clear semi-diameter the surface needs.
//!
//! # Circular and elliptical apertures
//!
//! A surface seen obliquely takes an elliptical footprint — an on-axis bundle
//! arrives as a circle in the plane perpendicular to the chief ray and lands on
//! the surface stretched along the plane of incidence — so a circle of the
//! footprint's largest radial height is conservative but loose. Where the
//! footprint is measurably elliptical the solve writes an
//! [`ApertureShape::Elliptical`] instead: the major semi-axis keeps the largest
//! radial height, and the minor one is as small as the samples allow. Both
//! numbers are scaled by the margin, and the samples that produced them are
//! inside by construction, so the ellipse is conservative in exactly the sense
//! the circle was.
//!
//! A footprint within `ROUND_FOOTPRINT` of circular stays a
//! [`ApertureShape::Circular`]: a rotationally symmetric system on axis gets the
//! same aperture it always did, to the bit.
//!
//! # One pass is enough
//!
//! An aperture never bends a ray, it only stops it, so the solved surfaces are
//! opened to their full extent while the footprint is being measured; the
//! sizes written afterwards are the footprint times the margin and therefore
//! cannot clip the rays they came from. Fixed surfaces keep their apertures, and
//! a ray a fixed aperture stops is counted in
//! [`SemiDiameterSolve::blocked`] — the solve reports the clipping instead of
//! hiding it.

use taffeta_core::Aperture;
use taffeta_core::aperture::ApertureShape;

use crate::aiming::{AimingMode, Launcher};
use crate::error::{Result, SeqError};
use crate::field::{Field, Pupil};
use crate::paraxial::ParaxialSystem;
use crate::system::SequentialSystem;

/// Number of pupil-edge rays traced per field and wavelength.
///
/// 16 is the smallest ring that samples every 22.5° of the pupil edge, which
/// covers the tangential and sagittal extremes of a centred system; a tilted or
/// decentred one still has the chief ray plus this ring.
pub const FOOTPRINT_RING_SAMPLES: usize = 16;

/// How far inside the stop edge the ring is aimed, as a fraction of the stop
/// radius.
///
/// A ray aimed at the edge exactly lands within the aimer's tolerance (1e-9 mm,
/// ~1e-10 of a 6 mm radius) on either side of the boundary, and one that lands
/// outside is vignetted by the very stop it was aimed at, so the whole bundle
/// behind the stop is lost. Aiming 1e-6 of the radius inside leaves six orders
/// of magnitude of slack and shrinks the footprint by a part in a million,
/// which the margin swallows.
const BOUNDARY_INSET: f64 = 1e-6;

/// How nearly round a footprint has to be before the solve keeps a circular
/// aperture, as a fraction of its largest radial height.
///
/// A part in a million is the part [`BOUNDARY_INSET`] gives away, so a
/// footprint that is round to the sampling's own precision stays a circle
/// rather than becoming an ellipse whose axes differ in the seventh digit.
const ROUND_FOOTPRINT: f64 = 1e-6;

/// The allowance the minor axis of an elliptical aperture carries for the ring
/// sampling, as a fraction of itself.
///
/// The ring measures the footprint every `2π/16` = 22.5°, so between two
/// samples the boundary is known only to the sagitta of its own curvature: a
/// circular one bulges `1/cos(11.25°) − 1` = 1.96 % of its radius outside the
/// chord, and an ellipse bulges a little more where its curvature is tightest
/// (the minor axis, where the radius of curvature is `a²/b`). 3 % covers that.
/// Without it the ellipse holds the samples it was fitted to and misses the
/// footprint between them by a part in 10⁴ — which is exactly the kind of quiet
/// clipping a clear aperture must not do.
const RING_ALLOWANCE: f64 = 0.03;

/// What a footprint solve found and wrote.
#[derive(Debug, Clone, PartialEq)]
pub struct SemiDiameterSolve {
    /// Solved clear semi-diameter per surface in mm, in stack order.
    ///
    /// `None` for a surface the solve left alone — a
    /// [`crate::ClearAperture::Fixed`] one — and for a solved one no ray reached.
    pub semi_diameters_mm: Vec<Option<f64>>,
    /// Number of rays launched: `(1 + FOOTPRINT_RING_SAMPLES)` per field and
    /// wavelength.
    pub rays: usize,
    /// How many of those stopped short of the image surface, i.e. were clipped
    /// by a fixed aperture or missed a surface.
    pub blocked: usize,
    /// How many solved surfaces came out elliptical rather than circular.
    ///
    /// A surface whose footprint is round to `ROUND_FOOTPRINT` keeps an
    /// [`ApertureShape::Circular`]; the rest are squeezed onto the footprint.
    pub elliptical: usize,
}

impl SemiDiameterSolve {
    /// The solved clear semi-diameter of surface `index`, when the solve set one.
    #[must_use]
    pub fn semi_diameter_mm(&self, index: usize) -> Option<f64> {
        self.semi_diameters_mm.get(index).copied().flatten()
    }

    /// The solved semi-diameters in stack order, unbounded rows excluded.
    #[must_use]
    pub fn solved(&self) -> Vec<(usize, f64)> {
        self.semi_diameters_mm
            .iter()
            .enumerate()
            .filter_map(|(index, value)| value.map(|v| (index, v)))
            .collect()
    }
}

impl SequentialSystem {
    /// Sizes every [`crate::ClearAperture::Solved`] surface from the ray footprint.
    ///
    /// The marginal and chief rays of `fields` are traced at every wavelength
    /// in `wavelengths_nm`, and each solved surface's clear semi-diameter
    /// becomes the largest ray height that reached it, times `margin`. The stop
    /// must keep a fixed semi-diameter (it defines the pupil) and is never
    /// resized; every fixed surface keeps its aperture and is left out of the
    /// report.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] without a stop, [`SeqError::StopWithoutAperture`]
    /// when the stop has no clear semi-diameter,
    /// [`SeqError::FieldConjugateMismatch`] for a field the conjugate cannot
    /// launch, [`SeqError::Analysis`] for an empty field or wavelength list, a
    /// margin below 1 (which would clip the ray it was computed from), or a
    /// stop that the design marked solved, plus the resolve and trace errors.
    pub fn solve_semi_diameters(
        &mut self,
        fields: &[Field],
        wavelengths_nm: &[f64],
        margin: f64,
    ) -> Result<SemiDiameterSolve> {
        self.check_footprint_inputs(fields, wavelengths_nm, margin)?;
        let stop = self.effective_stop().ok_or(SeqError::NoStop)?;
        self.surfaces[stop]
            .semi_diameter_mm()
            .ok_or(SeqError::StopWithoutAperture { index: stop })?;
        if self.surfaces[stop].clear_aperture.is_solved() {
            return Err(SeqError::Analysis(format!(
                "surface {stop} is the stop and defines the pupil, so it must keep a fixed \
                 semi-diameter; mark it `ClearAperture::Fixed`"
            )));
        }

        let solved: Vec<bool> = self.surfaces.iter().map(|s| s.clear_aperture.is_solved()).collect();
        // The apertures of the surfaces being measured are opened for the
        // measurement (see the module docs); the fixed ones keep theirs, so a
        // ray they stop is reported instead of quietly missing from the
        // footprint.
        let mut working = self.clone();
        for surface in &mut working.surfaces {
            if surface.clear_aperture.is_solved() {
                surface.surface.aperture = None;
            }
        }
        let working_resolved = working.resolve()?;
        let original_resolved = self.resolve()?;

        let mut maxima = vec![0.0_f64; self.surfaces.len()];
        let mut reached = vec![false; self.surfaces.len()];
        // The hits themselves, per solved surface: the ellipse needs the
        // pairing of x and y, not just the two extents.
        let mut hits: Vec<Vec<(f64, f64)>> = vec![Vec::new(); self.surfaces.len()];
        let mut rays = 0usize;
        let mut blocked = 0usize;
        let samples = footprint_samples();
        for &wavelength_nm in wavelengths_nm {
            // The pupil radius comes from the design's own stop, so normalized
            // radius 1 means the stop edge whether or not the working copy
            // differs from it.
            let entrance_pupil = ParaxialSystem::new(&original_resolved, wavelength_nm)?.entrance_pupil()?;
            let launcher = Launcher::new(&working_resolved, wavelength_nm)?
                .with_mode(AimingMode::RealIterative)
                .with_pupil_radius(entrance_pupil.semi_diameter_mm);
            for &field in fields {
                field.check_conjugate(working_resolved.conjugate())?;
                let launches = launcher.for_field(field)?;
                for &pupil in &samples {
                    rays += 1;
                    let aim = launches.aim(pupil)?;
                    if launcher.unreachable_reason(&aim).is_some() {
                        blocked += 1;
                        continue;
                    }
                    let result = crate::trace::trace(&working_resolved, &aim.ray)?;
                    if result.blocked.is_some() {
                        blocked += 1;
                    }
                    for record in &result.records {
                        if !solved[record.index] {
                            continue;
                        }
                        let height = record.local.x.hypot(record.local.y);
                        hits[record.index].push((record.local.x, record.local.y));
                        if height > maxima[record.index] {
                            maxima[record.index] = height;
                            reached[record.index] = true;
                        }
                    }
                }
            }
        }

        let mut report = vec![None; self.surfaces.len()];
        let mut elliptical = 0usize;
        for (index, surface) in self.surfaces.iter_mut().enumerate() {
            if !solved[index] || !reached[index] {
                continue;
            }
            let aperture = footprint_aperture(&hits[index], maxima[index], margin);
            if !matches!(aperture.shape, ApertureShape::Circular { .. }) {
                elliptical += 1;
            }
            report[index] = Some(aperture.max_radial_extent());
            surface.surface = surface.surface.clone().with_aperture(aperture);
        }
        Ok(SemiDiameterSolve {
            semi_diameters_mm: report,
            rays,
            blocked,
            elliptical,
        })
    }

    /// Rejects footprint inputs that cannot produce a bundle.
    fn check_footprint_inputs(&self, fields: &[Field], wavelengths_nm: &[f64], margin: f64) -> Result<()> {
        if fields.is_empty() {
            return Err(SeqError::Analysis(
                "the footprint solve needs at least one field".into(),
            ));
        }
        if wavelengths_nm.is_empty() {
            return Err(SeqError::Analysis(
                "the footprint solve needs at least one wavelength".into(),
            ));
        }
        if let Some(&bad) = wavelengths_nm.iter().find(|w| !(w.is_finite() && **w > 0.0)) {
            return Err(SeqError::Analysis(format!(
                "a wavelength must be finite and positive, got {bad}"
            )));
        }
        if !(margin.is_finite() && margin >= 1.0) {
            return Err(SeqError::Analysis(format!(
                "the margin must be finite and at least 1, got {margin}: a smaller factor would \
                 clip the marginal ray it was computed from"
            )));
        }
        Ok(())
    }
}

/// The clear aperture a footprint needs, scaled by `margin`.
///
/// `radius_mm` is the footprint's largest radial height, which is what a circle
/// would need and what the major semi-axis of the ellipse keeps. The other axis
/// is squeezed onto the samples: for a hit at `(along, across)` in the frame of
/// the two axes, the ellipse `(along/radius)² + (across/minor)² = 1` gives
/// `minor ≥ |across| / √(1 − (along/radius)²)`, so the largest such bound is the
/// smallest minor axis that keeps every sample inside. A sample sitting on the
/// major extreme (`along = radius`) has `across = 0` and forces nothing; one
/// that is merely near it is subtler, and the containment check below falls back
/// to the circle rather than trust the rounding.
///
/// The footprint is only treated as elliptical when its two axes differ by more
/// than `ROUND_FOOTPRINT` of the radius, so a round footprint keeps the
/// circular aperture it always got.
fn footprint_aperture(hits: &[(f64, f64)], radius_mm: f64, margin: f64) -> Aperture {
    let circular = Aperture::circular(radius_mm * margin);
    if hits.is_empty() || !(radius_mm.is_finite() && radius_mm > 0.0) {
        return circular;
    }
    // Which local axis carries the larger extent: that one keeps the radius,
    // the other one is the one to squeeze.
    let x_extent = hits.iter().fold(0.0_f64, |extent, hit| extent.max(hit.0.abs()));
    let y_extent = hits.iter().fold(0.0_f64, |extent, hit| extent.max(hit.1.abs()));
    let major_is_y = y_extent >= x_extent;
    let axes = |hit: &(f64, f64)| if major_is_y { (hit.1, hit.0) } else { (hit.0, hit.1) };

    let mut minor = 0.0_f64;
    for hit in hits {
        let (along, across) = axes(hit);
        let remaining = 1.0 - (along / radius_mm).powi(2);
        if remaining <= 0.0 {
            continue;
        }
        minor = minor.max(across.abs() / remaining.sqrt());
    }
    minor = minor.min(radius_mm);
    if minor >= radius_mm * (1.0 - ROUND_FOOTPRINT) {
        return circular;
    }
    // The bound is exact for the samples it came from, so it carries the
    // between-samples allowance; a sample that the `remaining <= 0` guard
    // skipped would have to sit at the circle's own edge, and rounding there is
    // not worth an aperture that clips.
    minor = (minor * (1.0 + RING_ALLOWANCE)).min(radius_mm);
    if minor >= radius_mm * (1.0 - ROUND_FOOTPRINT) {
        return circular;
    }
    let contained = hits.iter().all(|hit| {
        let (along, across) = axes(hit);
        (along / radius_mm).powi(2) + (across / minor).powi(2) <= 1.0 + 1e-12
    });
    if !contained {
        return circular;
    }
    let (semi_x, semi_y) = if major_is_y {
        (minor * margin, radius_mm * margin)
    } else {
        (radius_mm * margin, minor * margin)
    };
    Aperture::elliptical(semi_x, semi_y)
}

/// The pupil samples of one field: the chief ray, then the stop edge ring.
fn footprint_samples() -> Vec<Pupil> {
    let mut samples = Vec::with_capacity(1 + FOOTPRINT_RING_SAMPLES);
    samples.push(Pupil::on_axis());
    let edge = 1.0 - BOUNDARY_INSET;
    for k in 0..FOOTPRINT_RING_SAMPLES {
        let angle = std::f64::consts::TAU * k as f64 / FOOTPRINT_RING_SAMPLES as f64;
        samples.push(Pupil::from_polar(edge, angle));
    }
    samples
}

#[cfg(test)]
mod tests {
    // Tests are allowed to expect: a wrong number is a failed assertion.
    #![allow(clippy::expect_used, clippy::unwrap_used)]

    use std::sync::Arc;

    use taffeta_core::material::{MaterialLibrary, Vacuum};
    use taffeta_materials::presets::presets;

    use super::*;
    use crate::builder::{Row, SystemBuilder};
    use crate::system::{ClearAperture, Conjugate, SurfaceRole};

    /// The helium d line, the wavelength every test here uses.
    const D_LINE: f64 = 587.5618;

    /// The shipped presets, which hold N-BK7.
    fn catalogue() -> MaterialLibrary {
        let mut library = presets();
        library.insert(Arc::new(Vacuum));
        library
    }

    /// A plano-convex singlet with the stop on its flat front face: the marginal
    /// ray runs parallel to the axis until the curved back surface, so its
    /// height there is exactly the stop radius.
    fn singlet(stop_radius_mm: f64) -> SequentialSystem {
        SystemBuilder::new()
            .row(Row::new(0.0, 10.0).glass("N-BK7").semi_diameter(stop_radius_mm))
            .row(Row::new(-51.68, 0.0).solve_semi_diameter())
            .with_stop(0)
            .build(&catalogue())
            .expect("the singlet builds")
            .with_image_plane(95.0, Some(20.0))
            .expect("the image plane is added")
    }

    #[test]
    fn a_singlet_is_sized_to_its_marginal_ray_height() {
        let mut system = singlet(5.0);
        assert_eq!(system.surfaces[1].clear_aperture, ClearAperture::Solved);
        let report = system
            .solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.0)
            .expect("the solve runs");

        // The ring is aimed 1e-6 of the stop radius inside the edge, so the
        // height is 5 mm to within 5 nm of that; the tolerance is 1e-4 mm.
        let solved = report.semi_diameter_mm(1).expect("the back surface is sized");
        assert!(
            (solved - 5.0).abs() < 1e-4,
            "the back surface takes the marginal-ray height, got {solved}"
        );
        assert_eq!(system.surfaces[1].semi_diameter_mm(), Some(solved));
        // The stop and the image plane are fixed, so the solve leaves them be.
        assert_eq!(report.semi_diameter_mm(0), None);
        assert_eq!(report.semi_diameter_mm(2), None);
        assert_eq!(system.surfaces[0].semi_diameter_mm(), Some(5.0));
        assert_eq!(report.solved(), vec![(1, solved)]);
        assert_eq!(report.rays, 1 + FOOTPRINT_RING_SAMPLES);
        assert_eq!(report.blocked, 0, "the stop's own bundle is not clipped");
    }

    #[test]
    fn the_margin_scales_the_solved_semi_diameters() {
        let plain = singlet(5.0)
            .solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.0)
            .expect("the solve runs")
            .semi_diameter_mm(1)
            .expect("the back surface is sized");
        let with_margin = singlet(5.0)
            .solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.1)
            .expect("the solve runs")
            .semi_diameter_mm(1)
            .expect("the back surface is sized");
        assert!(
            (with_margin - 1.1 * plain).abs() < 1e-12,
            "{with_margin} is not 1.1 x {plain}"
        );
    }

    /// A plane plate 20 mm long with the stop on its front face. The front face
    /// refracts the field into `θ' = asin(sin 10° / n)` and a plane leaves the
    /// transverse offset alone afterwards, so the far side of the pupil edge
    /// ring lands at `stop + 20·tan θ'` on the back face.
    fn plate() -> SequentialSystem {
        SystemBuilder::new()
            .row(Row::new(0.0, 20.0).glass("N-BK7").semi_diameter(2.0))
            .row(Row::new(0.0, 0.0).solve_semi_diameter())
            .with_stop(0)
            .build(&catalogue())
            .expect("the plate builds")
            .with_image_plane(50.0, Some(20.0))
            .expect("the image plane is added")
    }

    #[test]
    fn an_off_axis_field_ring_sets_the_semi_diameter() {
        let axial = plate()
            .solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.0)
            .expect("the solve runs")
            .semi_diameter_mm(1)
            .expect("the back surface is sized");
        assert!(
            (axial - 2.0).abs() < 1e-4,
            "the axial field only sees the stop radius, got {axial}"
        );

        let mut system = plate();
        let report = system
            .solve_semi_diameters(&[Field::on_axis(), Field::angle_y(10.0)], &[D_LINE], 1.0)
            .expect("the solve runs");
        let field = report.semi_diameter_mm(1).expect("the back surface is sized");
        let n_bk7 = catalogue().get("N-BK7").expect("the presets hold N-BK7").n(D_LINE);
        let refracted = (10.0_f64.to_radians().sin() / n_bk7).asin();
        let hand = 2.0 + 20.0 * refracted.tan();
        assert!(
            (field - hand).abs() < 1e-5,
            "expected the hand-computed height {hand}, got {field}"
        );
        assert!(
            field > axial + 2.0,
            "the off-axis ring must dominate: axial {axial} vs field {field}"
        );
        assert_eq!(report.rays, 2 * (1 + FOOTPRINT_RING_SAMPLES));
        assert_eq!(report.blocked, 0);
    }

    #[test]
    fn a_fixed_aperture_is_never_resized_and_its_clipping_is_reported() {
        // The back face stays pinned at 1 mm while the beam needs 5 mm, so it
        // clips the ring: the solve reports the loss instead of resizing it.
        let mut system = SystemBuilder::new()
            .row(Row::new(0.0, 10.0).glass("N-BK7").semi_diameter(5.0))
            .row(Row::new(0.0, 0.0).semi_diameter(1.0))
            .with_stop(0)
            .build(&catalogue())
            .expect("the system builds")
            .with_image_plane(20.0, Some(20.0))
            .expect("the image plane is added");
        assert_eq!(system.surfaces[1].clear_aperture, ClearAperture::Fixed);
        let report = system
            .solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.0)
            .expect("the solve runs");
        assert_eq!(report.solved(), vec![]);
        assert!(report.blocked > 0, "the pinned 1 mm face must clip the ring");
        assert_eq!(system.surfaces[1].semi_diameter_mm(), Some(1.0));
        assert_eq!(system.semi_diameters_mm().len(), system.len());
    }

    #[test]
    fn the_stop_must_keep_a_fixed_semi_diameter() {
        let mut system = singlet(5.0);
        system.surfaces[0].clear_aperture = ClearAperture::Solved;
        match system.solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.0).err() {
            Some(SeqError::Analysis(reason)) => assert!(reason.contains("stop"), "{reason}"),
            other => panic!("expected an analysis error, got {other:?}"),
        }
    }

    #[test]
    fn footprint_inputs_are_checked() {
        let mut system = singlet(5.0);
        for (fields, wavelengths, margin) in [
            (Vec::new(), vec![D_LINE], 1.0),
            (vec![Field::on_axis()], Vec::new(), 1.0),
            (vec![Field::on_axis()], vec![f64::NAN], 1.0),
            (vec![Field::on_axis()], vec![D_LINE], 0.999),
        ] {
            let error = system.solve_semi_diameters(&fields, &wavelengths, margin).err();
            assert!(
                matches!(error, Some(SeqError::Analysis(_))),
                "fields {fields:?}, wavelengths {wavelengths:?}, margin {margin}: {error:?}"
            );
        }
        // A field for the wrong conjugate is reported, not reinterpreted.
        let mut finite = singlet(5.0).with_conjugate(Conjugate::Finite { distance_mm: 200.0 });
        let error = finite.solve_semi_diameters(&[Field::on_axis()], &[D_LINE], 1.0).err();
        assert!(
            matches!(error, Some(SeqError::FieldConjugateMismatch { .. })),
            "{error:?}"
        );
    }

    #[test]
    fn solved_apertures_mark_the_stack_but_not_the_stop() {
        let system = singlet(5.0).with_solved_apertures();
        assert_eq!(system.surfaces[0].role, SurfaceRole::Stop);
        assert_eq!(system.surfaces[0].clear_aperture, ClearAperture::Fixed);
        assert_eq!(system.surfaces[1].clear_aperture, ClearAperture::Solved);
        assert_eq!(
            system.surfaces[2].clear_aperture,
            ClearAperture::Fixed,
            "an image plane is not a lens edge"
        );
    }
}
