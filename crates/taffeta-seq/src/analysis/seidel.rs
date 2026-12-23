// Adapted from OpticsLab @ c17e08a, crates/optics-core/src/analysis/seidel.rs
// (MIT OR Apache-2.0), which states the Conrady/Welford surface sums; the
// aspheric term and the chromatic mapping follow Optiland 0.6.3
// `optiland/aberrations/third_order.py`, translated rather than copied.
//! Third-order (Seidel) aberration sums.
//!
//! # The rays
//!
//! Two paraxial rays carry the whole calculation, and this module traces them
//! with [`ParaxialSystem`] so that every number agrees with the first-order model
//! the rest of the crate reports:
//!
//! - the **marginal** ray, from the axial object point through the edge of the
//!   entrance pupil: height `pupil_radius_mm` at the pupil, slope `0` for an
//!   object at infinity or `pupil_radius / (d − p)` for one at `d` mm in front of
//!   the first vertex when the pupil is `p` mm there;
//! - the **chief** ray, through the *centre* of the entrance pupil at the field
//!   angle: `y₀ = p·tan θ`, `u₀ = tan θ` at the first vertex. That is the
//!   paraxial chief ray, not the real ray that would hit the real stop centre;
//!   the difference is the pupil aberration and it belongs to the real trace.
//!
//! # The convention
//!
//! The surface sums are Welford's (*Aberrations of Optical Systems*, the
//! Conrady form also written down by OpticsLab), in mm of wavefront:
//!
//! ```text
//! i = c·y + u                 ī = c·ȳ + ū          A = n·i     Ā = n·ī
//! Δ(u/n) = u′/n′ − u/n         H = n·(ȳ·u − y·ū)
//!
//! S I = −Σ A²·y·Δ(u/n)                    S IV = −Σ H²·φ/(n·n′)
//! S II = −Σ A·Ā·y·Δ(u/n)                  S V  = Σ (Ā/A)·(S III + S IV)
//! S III = −Σ Ā²·y·Δ(u/n)
//! ```
//!
//! plus, per surface, the departure of the surface from the sphere of its
//! paraxial curvature. Writing `b` for the `r⁴` coefficient of the sag and `d =
//! b − c³/8` for that departure, a surface adds `Δn·8d` to `S I` weighted `y⁴`,
//! to `S II` weighted `y³ȳ`, to `S III` weighted `y²ȳ²` and to `S V` weighted
//! `yȳ³`, where `Δn = φ/c` is the index step the surface's power implies
//! ([`Surface::paraxial_power`](taffeta_core::Surface::paraxial_power)): `n′ − n`
//! for a refracting face and `−2n` for a mirror, which is what makes a
//! paraboloid free of spherical aberration. This is Optiland's
//! `_get_conic_term` / `_quartic_coefficient`, written for the sag instead of the
//! `(k, A₄)` pair so that it covers every geometry, including an even asphere
//! whose `A₂` term moves the paraxial curvature (see `quartic_departure`).
//!
//! **Signs and normalisation.** The sums are Welford's: they are *negatives* of
//! Optiland 0.6.3's `SeidelAberrations::seidels()` for the same prescription, ray
//! normalisation and field, surface by surface — `tests/optiland_seidel.rs` pins
//! that. A positive `S I` is undercorrected spherical aberration, and the
//! wavefront coefficients follow the textbook relations
//! ([`SeidelSums::wavefront_coefficients`]): `W₀₄₀ = S I/8`, `W₁₃₁ = S II/2`,
//! `W₂₂₂ = S III/2`, `W₂₂₀ = (S III + S IV)/4`, `W₃₁₁ = S V/2`.
//!
//! Because the marginal ray is scaled to the pupil it is the `ρ⁴` coefficient of
//! the measured wavefront that `W₀₄₀` predicts, with `ρ` the normalised pupil
//! coordinate: `a_real_optical_path_difference_has_W040_spherical_aberration`
//! checks that against [`Wavefront`](crate::analysis::Wavefront) itself.
//!
//! **Mirrors.** The paraxial model traces a mirror with `n′ = n` and `φ = −2nc`
//! (the unfolded axis of [`ParaxialSystem`]), so the sums above
//! are in that convention: `S IV` uses `φ/(n·n′) = −2c/n` for a mirror, while
//! `Δ(u/n)` and `A` are the same in either convention (both are invariant under
//! the fold; see the double-pass test in `paraxial.rs`).
//!
//! # The chromatic sums
//!
//! `C I` and `C II` differentiate the system between two wavelengths
//! (`chromatic_nm`, the F and C lines by default), with `δn = n(short) − n(long)`
//! sampled in the primary medium:
//!
//! ```text
//! C I  = Σ A·y·Δ(δn/n)          C II = Σ Ā·y·Δ(δn/n)
//! ```
//!
//! Optiland reports the same two as the transverse terms `TAchC` and `TchC`, with
//! `C I = TAchC·n′u′`; `tests/optiland_seidel.rs` pins both.

use std::f64::consts::PI;

use taffeta_core::Geometry;

use crate::error::{Result, SeqError};
use crate::paraxial::ParaxialSystem;
use crate::system::ResolvedSystem;

/// The F line, 486.13 nm: the short end of the default chromatic pair.
pub const F_LINE_NM: f64 = 486.13;

/// The C line, 656.27 nm: the long end of the default chromatic pair.
pub const C_LINE_NM: f64 = 656.27;

/// Where the paraxial rays behind the sums start, and which wavelengths the
/// chromatic sums differentiate.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SeidelOptions {
    /// Semi-diameter of the entrance pupil in mm, i.e. the height the marginal
    /// ray has at the pupil. `None` takes it from the stop's paraxial image
    /// ([`ParaxialSystem::entrance_pupil`]).
    pub pupil_radius_mm: Option<f64>,
    /// `(short, long)` wavelength pair in nm for `C I` and `C II`. `None` uses
    /// [`F_LINE_NM`] and [`C_LINE_NM`].
    pub chromatic_nm: Option<(f64, f64)>,
}

/// One surface's third-order contribution and the paraxial data behind it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceSeidel {
    /// Index in the stack.
    pub index: usize,
    /// Marginal ray height at the vertex in mm.
    pub marginal_height_mm: f64,
    /// Chief ray height at the vertex in mm.
    pub chief_height_mm: f64,
    /// Marginal angle of incidence at the surface (radians).
    pub marginal_incidence: f64,
    /// Chief angle of incidence at the surface (radians).
    pub chief_incidence: f64,
    /// Spherical aberration `S I` (mm of wavefront).
    pub si: f64,
    /// Coma `S II` (mm of wavefront).
    pub sii: f64,
    /// Astigmatism `S III` (mm of wavefront).
    pub siii: f64,
    /// Petzval field curvature `S IV` (mm of wavefront).
    pub siv: f64,
    /// Distortion `S V` (mm of wavefront).
    pub sv: f64,
    /// Axial (longitudinal) colour `C I` (mm of wavefront).
    pub ci: f64,
    /// Lateral (transverse) colour `C II` (mm of wavefront).
    pub cii: f64,
}

/// The system's totals: the five monochromatic sums and the two chromatic ones.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SeidelTotal {
    /// Total spherical aberration `S I = Σ S I_k` (mm of wavefront).
    pub si: f64,
    /// Total coma `S II` (mm of wavefront).
    pub sii: f64,
    /// Total astigmatism `S III` (mm of wavefront).
    pub siii: f64,
    /// Total Petzval field curvature `S IV` (mm of wavefront).
    pub siv: f64,
    /// Total distortion `S V` (mm of wavefront).
    pub sv: f64,
    /// Total axial colour `C I` (mm of wavefront).
    pub ci: f64,
    /// Total lateral colour `C II` (mm of wavefront).
    pub cii: f64,
}

impl SeidelTotal {
    /// The five wavefront coefficients `(W₀₄₀, W₁₃₁, W₂₂₂, W₂₂₀, W₃₁₁)` in mm.
    ///
    /// The textbook relations `S I/8`, `S II/2`, `S III/2`, `(S III + S IV)/4` and
    /// `S V/2` describe the wavefront at the field the chief ray was traced for,
    /// so the field variable in `W = W₀₄₀ρ⁴ + W₁₃₁Hρ³cosφ + …` is `H = 1` at that
    /// field.
    #[must_use]
    pub fn wavefront_coefficients(&self) -> [f64; 5] {
        [
            self.si / 8.0,
            self.sii / 2.0,
            self.siii / 2.0,
            (self.siii + self.siv) / 4.0,
            self.sv / 2.0,
        ]
    }
}

/// The third-order sums of one system at one field and wavelength.
#[derive(Debug, Clone, PartialEq)]
pub struct SeidelSums {
    /// Vacuum wavelength the monochromatic sums were computed at, in nm.
    pub wavelength_nm: f64,
    /// Field angle the chief ray was traced for, in degrees.
    pub field_angle_deg: f64,
    /// Entrance-pupil semi-diameter the marginal ray was scaled to, in mm.
    pub pupil_radius_mm: f64,
    /// The chromatic pair, `(short, long)` in nm.
    pub chromatic_nm: (f64, f64),
    /// Per surface, in propagation order.
    pub surfaces: Vec<SurfaceSeidel>,
    /// The totals.
    pub total: SeidelTotal,
    /// Petzval sum `Σ φ/(n·n′)` in 1/mm.
    pub petzval_sum: f64,
    /// The Lagrange (optical) invariant `H = n(ȳu − yū)` in mm·rad.
    pub invariant: f64,
}

impl SeidelSums {
    /// Computes the sums with the default options: the pupil from the stop, the
    /// F and C lines for the chromatic pair.
    ///
    /// # Errors
    /// [`SeqError::NoStop`] and friends when the entrance pupil is undefined,
    /// [`SeqError::Analysis`] for a telecentric object space or a degenerate
    /// paraxial model, and whatever [`ParaxialSystem::new`] reports.
    pub fn compute(system: &ResolvedSystem, field_angle_deg: f64, wavelength_nm: f64) -> Result<Self> {
        Self::compute_with(system, field_angle_deg, wavelength_nm, SeidelOptions::default())
    }

    /// Computes the sums with an explicit pupil semi-diameter in mm, which is
    /// what a model whose stop carries no clear aperture needs.
    ///
    /// # Errors
    /// See [`SeidelSums::compute`].
    pub fn compute_with_pupil(
        system: &ResolvedSystem,
        field_angle_deg: f64,
        wavelength_nm: f64,
        pupil_radius_mm: f64,
    ) -> Result<Self> {
        Self::compute_with(
            system,
            field_angle_deg,
            wavelength_nm,
            SeidelOptions {
                pupil_radius_mm: Some(pupil_radius_mm),
                chromatic_nm: None,
            },
        )
    }

    /// Computes the sums with explicit options.
    ///
    /// # Errors
    /// See [`SeidelSums::compute`].
    pub fn compute_with(
        system: &ResolvedSystem,
        field_angle_deg: f64,
        wavelength_nm: f64,
        options: SeidelOptions,
    ) -> Result<Self> {
        if system.surfaces().iter().any(|s| s.medium_after.gradient().is_some()) {
            return Err(SeqError::Analysis(
                "Seidel sums count surfaces only and leave out the aberration a gradient medium \
                 adds along the way"
                    .into(),
            ));
        }
        let paraxial = ParaxialSystem::new(system, wavelength_nm)?;
        if paraxial.is_astigmatic() {
            // Seidel sums are rotational theory: one marginal and one chief
            // ray. An astigmatic system has two of each, which this analysis
            // does not model — refuse rather than sum the x meridian alone.
            return Err(SeqError::Analysis(
                "Seidel sums are rotational sums and do not apply to an astigmatic system \
                 (cylinder/biconic/toroid present)"
                    .into(),
            ));
        }
        let surfaces = paraxial.surfaces();
        let pupil_radius_mm = match options.pupil_radius_mm {
            Some(radius) => radius,
            None => paraxial.entrance_pupil()?.semi_diameter_mm,
        };
        let (chromatic_short, chromatic_long) = options.chromatic_nm.unwrap_or((F_LINE_NM, C_LINE_NM));

        let (y0, u0) = marginal_launch(&paraxial, pupil_radius_mm)?;
        let marginal = paraxial.trace(y0, u0);
        let (yc0, uc0) = chief_launch(&paraxial, field_angle_deg)?;
        let chief = paraxial.trace(yc0, uc0);
        if marginal.len() != surfaces.len() || chief.len() != surfaces.len() {
            return Err(SeqError::Analysis("the paraxial trace lost a surface".into()));
        }

        // Slopes arrive from the trace *after* each surface, so the slope in
        // front of surface i is the launch's for i = 0 and the previous
        // surface's after it.
        let short_n: Vec<f64> = std::iter::once(system.object().n(chromatic_short))
            .chain(system.surfaces().iter().map(|s| s.medium_after.n(chromatic_short)))
            .collect();
        let long_n: Vec<f64> = std::iter::once(system.object().n(chromatic_long))
            .chain(system.surfaces().iter().map(|s| s.medium_after.n(chromatic_long)))
            .collect();

        let mut rows = Vec::with_capacity(surfaces.len());
        let mut total = SeidelTotal::default();
        let mut petzval_sum = 0.0;
        let mut invariant = 0.0;
        for (index, surface) in surfaces.iter().enumerate() {
            let y = marginal[index].0;
            let u_before = if index == 0 { u0 } else { marginal[index - 1].1 };
            let u_after = marginal[index].1;
            let yb = chief[index].0;
            let ub_before = if index == 0 { uc0 } else { chief[index - 1].1 };

            let n1 = surface.n_before;
            let n2 = surface.n_after;
            let i = surface.curvature_mm * y + u_before;
            let ip = surface.curvature_mm * yb + ub_before;
            let a = n1 * i;
            let ab = n1 * ip;
            let delta = u_after / n2 - u_before / n1;
            if index == 0 {
                invariant = n1 * (yb * u_before - y * ub_before);
            }

            // The surface's departure from the sphere of its paraxial curvature,
            // as the r⁴ coefficient of the sag, and the index step its power
            // implies.
            let curvature = surface.curvature_mm;
            let geometry = &system.surfaces()[index].surface.geometry;
            let direction = system.surfaces()[index].direction_sign();
            let sag_quartic = direction * quartic_coefficient(geometry.as_ref(), curvature);
            let departure = sag_quartic - curvature * curvature * curvature / 8.0;
            let index_step = if curvature.abs() > 1.0e-12 {
                surface.power / curvature
            } else {
                n2 - n1
            };
            let aspheric = index_step * 8.0 * departure;

            let asphere_si = aspheric * y * y * y * y;
            let asphere_sii = aspheric * y * y * y * yb;
            let asphere_siii = aspheric * y * y * yb * yb;
            let asphere_sv = aspheric * y * yb * yb * yb;

            let si = -a * a * y * delta + asphere_si;
            let sii = -a * ab * y * delta + asphere_sii;
            let siii = -ab * ab * y * delta + asphere_siii;
            // The Petzval term as φ/(n·n′): identical to −c·Δ(1/n) for a
            // refracting face, and the unfolded −2c/n for a mirror.
            let petzval = surface.power / (n1 * n2);
            let siv = invariant * invariant * petzval;
            let sv = if a.abs() > 1.0e-14 {
                (ab / a) * (siii + siv) + asphere_sv
            } else {
                // An afocal surface (A = 0) carries no distortion of its own; the
                // classical form divides by A, so the term is dropped rather than
                // divided by zero. A real system has A ≠ 0 at every powered
                // surface.
                0.0
            };

            let dispersion = dispersion_of(index, n1, n2, &short_n, &long_n);
            let ci = a * y * dispersion;
            let cii = ab * y * dispersion;

            rows.push(SurfaceSeidel {
                index,
                marginal_height_mm: y,
                chief_height_mm: yb,
                marginal_incidence: i,
                chief_incidence: ip,
                si,
                sii,
                siii,
                siv,
                sv,
                ci,
                cii,
            });
            total.si += si;
            total.sii += sii;
            total.siii += siii;
            total.siv += siv;
            total.sv += sv;
            total.ci += ci;
            total.cii += cii;
            petzval_sum += petzval;
        }

        Ok(Self {
            wavelength_nm,
            field_angle_deg,
            pupil_radius_mm,
            chromatic_nm: (chromatic_short, chromatic_long),
            surfaces: rows,
            total,
            petzval_sum,
            invariant,
        })
    }

    /// The five wavefront coefficients in mm; see
    /// [`SeidelTotal::wavefront_coefficients`].
    #[must_use]
    pub fn wavefront_coefficients(&self) -> [f64; 5] {
        self.total.wavefront_coefficients()
    }

    /// Number of contributing surfaces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.surfaces.len()
    }

    /// Whether the system had no surfaces.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.surfaces.is_empty()
    }
}

/// `Δ(δn/n) = δn′/n′ − δn/n` at one surface, from the F and C line indices of the
/// media before and after it.
fn dispersion_of(index: usize, n1: f64, n2: f64, short_n: &[f64], long_n: &[f64]) -> f64 {
    let dn_after = short_n[index + 1] - long_n[index + 1];
    let dn_before = short_n[index] - long_n[index];
    dn_after / n2 - dn_before / n1
}

/// The launch `(y, u)` at the first vertex of the marginal ray through the edge
/// of the entrance pupil.
fn marginal_launch(paraxial: &ParaxialSystem, pupil_radius_mm: f64) -> Result<(f64, f64)> {
    match paraxial.conjugate() {
        crate::system::Conjugate::Infinite => Ok((pupil_radius_mm, 0.0)),
        crate::system::Conjugate::Finite { distance_mm } => {
            let pupil = paraxial.entrance_pupil_position().unwrap_or(0.0);
            let to_pupil = distance_mm - pupil;
            if !to_pupil.is_finite() || to_pupil.abs() < 1.0e-12 {
                return Err(SeqError::Analysis(
                    "the entrance pupil is at the object, so the marginal ray is undefined".into(),
                ));
            }
            let u0 = pupil_radius_mm / to_pupil;
            Ok((distance_mm * u0, u0))
        }
    }
}

/// The launch `(y, u)` at the first vertex of the chief ray through the centre of
/// the entrance pupil. On axis it is the axial ray.
fn chief_launch(paraxial: &ParaxialSystem, field_angle_deg: f64) -> Result<(f64, f64)> {
    if field_angle_deg == 0.0 {
        return Ok((0.0, 0.0));
    }
    let u0 = (field_angle_deg * PI / 180.0).tan();
    let pupil = paraxial.entrance_pupil_position()?;
    if !pupil.is_finite() {
        return Err(SeqError::Analysis(
            "the entrance pupil is at infinity, so the chief ray has no pupil centre to pass through".into(),
        ));
    }
    Ok((pupil * u0, u0))
}

/// The `r⁴` coefficient `b` of a geometry's sag along the y axis, i.e.
/// `sag(0, r) = c·r²/2 + b·r⁴ + O(r⁶)`.
///
/// `c` is the paraxial curvature the sag's `r²` term implies (for an even
/// asphere, the vertex curvature moved by its `A₂` term). Three evaluations of
/// [`Geometry::sag`] at `r`, `r/2` and `r/4` cancel the `r⁶` and `r⁸` terms
/// exactly. `r` is `3/100` of the curvature radius: the truncation left over is
/// `O((c·r)⁶) ≈ 1e-9` relative, while the cancellation in `sag − c·r²/2` costs
/// `O(ε/(c·r)²) ≈ 1e-13`, so the pair is balanced. A flat base (no curvature to
/// scale by) uses a small absolute radius, where `sag = b·r⁴` is already exact.
fn quartic_coefficient(geometry: &dyn Geometry, c: f64) -> f64 {
    let scale = if c.abs() > 1.0e-9 { 0.03 / c.abs() } else { 0.1 };
    let at = |r: f64| match geometry.sag(0.0, r) {
        Some(z) => (z - 0.5 * c * r * r) / (r * r * r * r),
        None => 0.0,
    };
    // b(r) = b + e·r² + f·r⁴, so b = (1/45)·b(r) − (4/9)·b(r/2) + (64/45)·b(r/4).
    let (b1, b2, b3) = (at(scale), at(scale / 2.0), at(scale / 4.0));
    b1 / 45.0 - 4.0 * b2 / 9.0 + 64.0 * b3 / 45.0
}

#[cfg(test)]
mod tests {
    use super::*;

    use std::sync::Arc;

    use taffeta_core::interaction::{Reflective, Refractive};
    use taffeta_core::material::{Constant, Material, Vacuum};
    use taffeta_core::{Aperture, Conic, Surface};

    use crate::system::{SeqSurface, SequentialSystem};

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    fn air() -> Arc<dyn Material> {
        Arc::new(Vacuum)
    }

    /// A glass of index 1.5 at every wavelength, so a hand calculation is exact
    /// and there is no chromatic term to fold in.
    fn glass() -> Arc<dyn Material> {
        Arc::new(Constant::real("n=1.5", 1.5))
    }

    fn face(
        radius_mm: f64,
        medium: Arc<dyn Material>,
        thickness_mm: f64,
    ) -> core::result::Result<SeqSurface, Box<dyn std::error::Error>> {
        Ok(SeqSurface::new(
            Surface::new(
                Arc::new(Conic::from_radius(radius_mm, 0.0)?),
                Arc::new(Refractive::default()),
            ),
            medium,
            thickness_mm,
        ))
    }

    /// A symmetric biconvex singlet: R = ±50 mm, 5 mm of n = 1.5, 10 mm of
    /// semi-aperture on the first face, which is also the stop.
    fn singlet() -> core::result::Result<SequentialSystem, Box<dyn std::error::Error>> {
        let mut front = face(50.0, glass(), 5.0)?;
        front.surface = front.surface.with_aperture(Aperture::circular(10.0));
        front.role = crate::system::SurfaceRole::Stop;
        let back = face(-50.0, air(), 0.0)?;
        Ok(SequentialSystem::vacuum().with(front).with(back))
    }

    #[test]
    fn a_singlet_matches_the_hand_calculation() -> TestResult {
        let system = singlet()?;
        let resolved = system.resolve()?;
        let sums = SeidelSums::compute_with_pupil(&resolved, 0.0, 587.5618, 10.0)?;

        // By hand, marginal ray at y = 10 mm, n = 1 → 1.5 → 1, R = ±50 mm, 5 mm
        // of glass, c = ±1/50:
        //   i = c·y + u                 A = n·i
        //   u′ = (n·u − y·φ)/n′         φ = (n′ − n)·c
        //   S I = −A²·y·(u′/n′ − u/n)
        let n_air: f64 = 1.0;
        let n_glass: f64 = 1.5;
        let curvature: f64 = 1.0 / 50.0;
        let mut expected_si = 0.0;
        let mut expected_petzval = 0.0;
        let (mut y, mut u, mut n_before) = (10.0, 0.0, n_air);
        for (c, n_after, gap) in [(curvature, n_glass, 5.0), (-curvature, n_air, 0.0)] {
            let incidence = c * y + u;
            let a = n_before * incidence;
            let phi = (n_after - n_before) * c;
            let u_after = (n_before * u - y * phi) / n_after;
            expected_si += -a * a * y * (u_after / n_after - u / n_before);
            // S IV counts φ/(n·n′) per surface; on axis H = 0, so the row itself
            // is zero, but the Petzval sum is the sum of the terms.
            expected_petzval += phi / (n_before * n_after);
            y += gap * u_after;
            u = u_after;
            n_before = n_after;
        }
        let relative = |actual: f64, expected: f64| (actual - expected).abs() / expected.abs().max(1.0);
        // 1e-10 mm is the fourth-order term's own accuracy (seidel::quartic_coefficient);
        // a sphere's departure is zero, so what is left is that extraction noise
        // times 8Δn·y⁴.
        assert!(
            relative(sums.total.si, expected_si) < 1e-9,
            "{} vs {expected_si}",
            sums.total.si
        );
        assert!(expected_si > 0.0, "a positive singlet is undercorrected");

        // The second face is plane, so its `r⁴` departure and its `Δ(1/n)` both
        // come from the index step; the Petzval sum is the thin-lens value
        // φ/(n·n′) for the single powered surface.
        assert!(sums.surfaces[1].siv.abs() < 1e-15, "on axis every S IV row is zero");
        assert!(
            (sums.petzval_sum - expected_petzval).abs() < 1e-15,
            "{} vs {expected_petzval}",
            sums.petzval_sum
        );
        // ... which is the thin-lens 1/(n·f) of the symmetric biconvex singlet.
        assert!((sums.petzval_sum - 1.0 / (n_glass * 50.0)).abs() < 1e-12);
        // And the total is the sum of the rows.
        let total: f64 = sums.surfaces.iter().map(|s| s.si).sum();
        assert!((sums.total.si - total).abs() < 1e-15);
        // A singlet has spherical aberration and nothing else on axis: the
        // off-axis sums carry the chief ray's height, which is zero here.
        assert_eq!(sums.total.sii, 0.0);
        assert_eq!(sums.total.siii, 0.0);
        assert_eq!(sums.total.sv, 0.0);
        Ok(())
    }

    #[test]
    fn the_wavefront_coefficients_follow_the_textbook_factors() {
        let total = SeidelTotal {
            si: 8.0,
            sii: 2.0,
            siii: 6.0,
            siv: 10.0,
            sv: 4.0,
            ci: 1.0,
            cii: 1.0,
        };
        let w = total.wavefront_coefficients();
        assert_eq!(w, [1.0, 1.0, 3.0, 4.0, 2.0]);
    }

    #[test]
    fn a_paraboloid_has_no_spherical_aberration() -> TestResult {
        // A parabolic mirror is free of spherical aberration at its focus, which
        // is the one case where the fourth-order sag term has to cancel the
        // spherical term exactly.
        for radius in [-200.0, -80.0, 400.0] {
            for conic in [0.0, -1.0] {
                let mut system = SequentialSystem::vacuum();
                let mirror = Surface::new(
                    Arc::new(Conic::from_radius(radius, conic)?),
                    Arc::new(Reflective::default()),
                )
                .with_aperture(Aperture::circular(10.0));
                system.push(
                    SeqSurface::new(mirror, air(), radius.abs() / 2.0).with_role(crate::system::SurfaceRole::Stop),
                );
                let sums = SeidelSums::compute_with_pupil(&system.resolve()?, 0.0, 587.5618, 5.0)?;
                let si = sums.total.si;
                if conic == -1.0 {
                    assert!(
                        si.abs() < 1e-12 * sums.surfaces[0].marginal_height_mm.powi(4).max(1.0),
                        "parabola S I = {si:e}"
                    );
                } else {
                    // A sphere's spherical aberration is
                    // −2n·c³y⁴ for this normalisation, i.e. 2|c|³y⁴ with the
                    // mirror's n = 1: a mirror keeps the index it reflects into.
                    let expected = -2.0 * 1.0 * (1.0 / radius).powi(3) * 5.0_f64.powi(4);
                    assert!((si - expected).abs() < 1e-9 * expected.abs(), "{si:e} vs {expected:e}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn a_chromatic_pair_of_one_wavelength_is_achromatic() -> TestResult {
        let system = singlet()?;
        let resolved = system.resolve()?;
        let sums = SeidelSums::compute_with(
            &resolved,
            0.0,
            587.5618,
            SeidelOptions {
                pupil_radius_mm: Some(10.0),
                chromatic_nm: Some((500.0, 500.0)),
            },
        )?;
        assert!(sums.total.ci.abs() < 1e-15);
        assert!(sums.total.cii.abs() < 1e-15);
        Ok(())
    }

    #[test]
    fn the_quartic_coefficient_of_a_conic_is_its_sag_term() -> TestResult {
        // sag = c·r²/2 + (1 + k)·c³·r⁴/8 + …
        for (radius, k, c) in [(50.0, 0.0, 0.02), (-200.0, -1.0, -0.005), (80.0, 2.5, 0.0125)] {
            let conic = Conic::from_radius(radius, k)?;
            let b = quartic_coefficient(&conic, c);
            let expected = (1.0 + k) * c * c * c / 8.0;
            assert!(
                (b - expected).abs() < 1e-9 * expected.abs().max(1e-12),
                "{b:e} vs {expected:e}"
            );
        }
        // A plane has no fourth-order term.
        let plane = Conic::plane();
        assert!(quartic_coefficient(&plane, 0.0).abs() < 1e-18);
        Ok(())
    }

    #[test]
    fn an_even_asphere_carries_its_fourth_order_term() -> TestResult {
        // A₂ moves the paraxial curvature and nothing else; A₄ adds `A₄·r⁴` to
        // the sag, and the departure from the *new* paraxial sphere is what the
        // sums see.
        let a2 = 1.0e-3;
        let a4 = 1.0e-6;
        let c = 0.02;
        let asphere = taffeta_core::geometry::Asphere::from_curvature(c, 0.0, vec![a2, a4])?;
        let c_par = asphere.paraxial_curvature();
        assert!((c_par - (c + 2.0 * a2)).abs() < 1e-18, "{c_par}");
        let b = quartic_coefficient(&asphere, c_par);
        // (1 + k)·c³/8 with k = 0, minus the paraxial sphere's own term.
        let expected = c * c * c / 8.0 + a4;
        assert!(
            (b - expected).abs() < 1e-9 * expected.abs().max(1e-12),
            "{b:e} vs {expected:e}"
        );
        Ok(())
    }
}
