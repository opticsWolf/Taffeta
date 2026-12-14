//! Ray differentials for first-order wavefront and footprint transport.
//!
//! Each ray carries first-order derivatives of its position and direction with
//! respect to two launch parameters `(u, v)`:
//! `(∂P/∂u, ∂P/∂v, ∂D/∂u, ∂D/∂v)` (Igehy 1999, *"Tracing ray differentials"*,
//! SIGGRAPH 1999).
//!
//! # Reduced launch representation
//!
//! For collimated beams (`∂D/∂u = ∂D/∂v = 0`) and point sources
//! (`∂P/∂u = ∂P/∂v = 0`), [`ReducedDifferential`] carries only the 6 non-zero
//! `f64` components at launch. [`RayDifferential`] tracks its active
//! [`DifferentialKind`] and keeps the collimated fast path active across planar
//! surfaces (flat mirrors, planar waveguide faces, linear gratings) without
//! promoting to full 12-`f64` transport until a curved surface or spatially
//! varying phase profile makes `∂D` non-zero.
//!
//! # Exact transport
//!
//! - **Transfer:** free-space propagation `∂P + t ∂D` followed by projection
//!   onto the surface tangent plane along `D` (Igehy 1999, eqs. 10–12).
//! - **Reflection and refraction:** exact derivatives of the vector reflection
//!   and Snell laws using the surface's [`crate::Geometry::shape_operator`]
//!   (`∂N/∂u = S · ∂P/∂u`).
//! - **Diffraction:** exact derivative of the tangential optical-momentum map
//!   `n₂ s₂,ₜ = n₁ s₁,ₜ + (λ/2π) m ∇Φ` plus the normal component from the
//!   dispersion relation, including [`crate::PhaseProfile::phase_hessian`] for
//!   spatially varying phase profiles.
//! - **Folds:** each differential records its initial beam orientation
//!   `sign((∂P/∂u × ∂P/∂v) · D)` (flipped on reflection to account for mirror
//!   handedness). A sign flip of the footprint determinant flags a caustic fold
//!   per ray.

use nalgebra::Matrix3;

use crate::frame::Frame;
use crate::interaction::{BranchKind, Interaction};
use crate::snell::Side;
use crate::surface::{Surface, SurfaceHit};
use crate::types::{Vec2, Vec3};

/// Guard threshold against division by zero at grazing incidence.
const GRAZING_EPS: f64 = 1e-12;

/// Compact 6-`f64` launch differential for collimated or point-source fields.
///
/// Promoted to full 12-`f64` transport in [`RayDifferential`] only when a
/// transfer or curved interaction makes the other pair non-zero.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ReducedDifferential {
    /// Collimated beam: non-zero positional basis `(dp_du, dp_dv)` in mm,
    /// zero directional derivatives.
    Collimated {
        /// Position derivative ∂P/∂u in world mm.
        dp_du: Vec3,
        /// Position derivative ∂P/∂v in world mm.
        dp_dv: Vec3,
    },
    /// Point source: zero positional derivatives, non-zero directional basis
    /// `(dd_du, dd_dv)` in rad (dimensionless per unit parameter).
    PointSource {
        /// Direction derivative ∂D/∂u in world coordinates.
        dd_du: Vec3,
        /// Direction derivative ∂D/∂v in world coordinates.
        dd_dv: Vec3,
    },
}

impl ReducedDifferential {
    /// Promotes this reduced launch state into a [`RayDifferential`] with its
    /// initial orientation parity established from `ray_dir`.
    #[must_use]
    #[inline]
    pub fn into_differential(self, ray_dir: &Vec3) -> RayDifferential {
        match self {
            Self::Collimated { dp_du, dp_dv } => RayDifferential::collimated(dp_du, dp_dv, ray_dir),
            Self::PointSource { dd_du, dd_dv } => RayDifferential::point_source(dd_du, dd_dv, ray_dir),
        }
    }
}

/// Which components of a [`RayDifferential`] are currently non-zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DifferentialKind {
    /// Only `(dp_du, dp_dv)` are non-zero (`dd_du = dd_dv = 0`).
    Collimated,
    /// Only `(dd_du, dd_dv)` are non-zero (`dp_du = dp_dv = 0`).
    PointSource,
    /// Both positional and directional pairs are active.
    Full,
}

/// 2-D ray footprint projected onto a detector plane, in detector-local mm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Footprint2D {
    /// First footprint basis vector ∂(x, y)/∂u on the detector, in mm.
    pub du: Vec2,
    /// Second footprint basis vector ∂(x, y)/∂v on the detector, in mm.
    pub dv: Vec2,
    /// `true` if the ray's footprint determinant flipped sign relative to its
    /// launch orientation (modulo reflection parity), indicating a caustic fold.
    pub folded: bool,
    /// `false` if the ray encountered an unsupported direction-changing
    /// interaction along its path so its differential cannot be trusted.
    pub valid: bool,
}

impl Footprint2D {
    /// Signed 2-D determinant `du.x * dv.y - du.y * dv.x`, in mm².
    #[must_use]
    #[inline]
    pub fn signed_area(&self) -> f64 {
        self.du.x * self.dv.y - self.du.y * self.dv.x
    }

    /// Unsigned footprint area `|du × dv|`, in mm².
    #[must_use]
    #[inline]
    pub fn area(&self) -> f64 {
        self.signed_area().abs()
    }
}

/// First-order ray differential state `(∂P/∂u, ∂P/∂v, ∂D/∂u, ∂D/∂v)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RayDifferential {
    /// Positional derivative ∂P/∂u in world mm.
    pub dp_du: Vec3,
    /// Positional derivative ∂P/∂v in world mm.
    pub dp_dv: Vec3,
    /// Directional derivative ∂D/∂u (unitless per parameter unit).
    pub dd_du: Vec3,
    /// Directional derivative ∂D/∂v (unitless per parameter unit).
    pub dd_dv: Vec3,
    /// Expected sign (`+1`, `-1`, or `0` if degenerate) of `(dp_du × dp_dv) · d`,
    /// flipped on every reflection to separate mirror parity from caustic folds.
    parity: i8,
    /// Active sparsity state (reduced until promoted).
    kind: DifferentialKind,
    /// `false` if an unsupported direction-changing interaction invalidated this
    /// differential rather than passing it through with a wrong answer.
    valid: bool,
}

impl RayDifferential {
    /// Creates a reduced collimated differential (`dd_du = dd_dv = 0`).
    #[must_use]
    #[inline]
    pub fn collimated(dp_du: Vec3, dp_dv: Vec3, ray_dir: &Vec3) -> Self {
        let parity = orientation_sign(&dp_du, &dp_dv, ray_dir);
        Self {
            dp_du,
            dp_dv,
            dd_du: Vec3::zeros(),
            dd_dv: Vec3::zeros(),
            parity,
            kind: DifferentialKind::Collimated,
            valid: true,
        }
    }

    /// Creates a reduced point-source differential (`dp_du = dp_dv = 0`).
    #[must_use]
    #[inline]
    pub fn point_source(dd_du: Vec3, dd_dv: Vec3, ray_dir: &Vec3) -> Self {
        let parity = orientation_sign(&dd_du, &dd_dv, ray_dir);
        Self {
            dp_du: Vec3::zeros(),
            dp_dv: Vec3::zeros(),
            dd_du,
            dd_dv,
            parity,
            kind: DifferentialKind::PointSource,
            valid: true,
        }
    }

    /// Creates a full 12-`f64` differential.
    #[must_use]
    #[inline]
    pub fn full(dp_du: Vec3, dp_dv: Vec3, dd_du: Vec3, dd_dv: Vec3, ray_dir: &Vec3) -> Self {
        let p_sign = orientation_sign(&dp_du, &dp_dv, ray_dir);
        let parity = if p_sign != 0 {
            p_sign
        } else {
            orientation_sign(&dd_du, &dd_dv, ray_dir)
        };
        Self {
            dp_du,
            dp_dv,
            dd_du,
            dd_dv,
            parity,
            kind: DifferentialKind::Full,
            valid: true,
        }
    }

    /// Builds a collimated launch differential whose transverse footprint area
    /// equals `cell_area_mm2`, using an orthonormal transverse basis `(e_u, e_v)`
    /// perpendicular to `ray_dir`.
    #[must_use]
    #[inline]
    pub fn collimated_isotropic(ray_dir: &Vec3, cell_area_mm2: f64) -> Self {
        let (eu, ev) = transverse_basis(ray_dir);
        let h = cell_area_mm2.max(0.0).sqrt();
        Self::collimated(eu * h, ev * h, ray_dir)
    }

    /// Builds a point-source launch differential whose solid angle equals
    /// `solid_angle_sr`, using an orthonormal transverse basis `(e_u, e_v)`
    /// perpendicular to `ray_dir`.
    #[must_use]
    #[inline]
    pub fn point_source_isotropic(ray_dir: &Vec3, solid_angle_sr: f64) -> Self {
        let (eu, ev) = transverse_basis(ray_dir);
        let h = solid_angle_sr.max(0.0).sqrt();
        Self::point_source(eu * h, ev * h, ray_dir)
    }

    /// Active sparsity state (`Collimated`, `PointSource`, or `Full`).
    #[must_use]
    #[inline]
    pub const fn kind(&self) -> DifferentialKind {
        self.kind
    }

    /// Whether this differential is still in its 6-`f64` reduced form.
    #[must_use]
    #[inline]
    pub const fn is_reduced(&self) -> bool {
        !matches!(self.kind, DifferentialKind::Full)
    }

    /// Current reflection-adjusted expected orientation parity (`+1`, `-1`, or `0`).
    #[must_use]
    #[inline]
    pub const fn parity(&self) -> i8 {
        self.parity
    }

    /// Whether this differential is valid (has not encountered an unsupported
    /// direction-changing interaction).
    #[must_use]
    #[inline]
    pub const fn is_valid(&self) -> bool {
        self.valid
    }

    /// Marks this differential as invalid so downstream estimators refuse to
    /// splat it rather than using a wrong footprint.
    #[inline]
    pub fn invalidate(&mut self) {
        self.valid = false;
    }

    /// Signed transverse beam cross-section area `(dp_du × dp_dv) · ray_dir` in mm².
    #[must_use]
    #[inline]
    pub fn signed_transverse_area(&self, ray_dir: &Vec3) -> f64 {
        self.dp_du.cross(&self.dp_dv).dot(ray_dir)
    }

    /// Unsigned transverse beam cross-section area `|(dp_du × dp_dv) · ray_dir|` in mm².
    #[must_use]
    #[inline]
    pub fn transverse_area(&self, ray_dir: &Vec3) -> f64 {
        self.signed_transverse_area(ray_dir).abs()
    }

    /// Returns `true` if the footprint determinant has flipped sign relative to
    /// the launch orientation (modulo mirror reflection parity).
    #[must_use]
    #[inline]
    pub fn is_folded(&self, ray_dir: &Vec3) -> bool {
        if self.parity == 0 {
            return false;
        }
        let j = self.signed_transverse_area(ray_dir);
        j * f64::from(self.parity) < 0.0
    }

    /// Propagates positional differentials through free space by distance `t`
    /// (without projecting onto a surface).
    #[inline]
    pub fn transfer_free(&mut self, t: f64) {
        match self.kind {
            DifferentialKind::Collimated => {}
            DifferentialKind::PointSource => {
                if t != 0.0 {
                    self.dp_du = self.dd_du * t;
                    self.dp_dv = self.dd_dv * t;
                    self.kind = DifferentialKind::Full;
                }
            }
            DifferentialKind::Full => {
                self.dp_du += self.dd_du * t;
                self.dp_dv += self.dd_dv * t;
            }
        }
    }

    /// Propagates differentials by distance `t` along unit ray direction `d`
    /// and projects onto the tangent plane of a surface with unit normal `n`
    /// (Igehy 1999, eqs. 10–12).
    #[inline]
    pub fn transfer(&mut self, t: f64, d: &Vec3, n: &Vec3) {
        self.transfer_free(t);
        let d_dot_n = d.dot(n);
        if d_dot_n.abs() <= GRAZING_EPS {
            return;
        }
        let inv_dn = -1.0 / d_dot_n;
        let dt_du = self.dp_du.dot(n) * inv_dn;
        let dt_dv = self.dp_dv.dot(n) * inv_dn;
        self.dp_du += d * dt_du;
        self.dp_dv += d * dt_dv;
    }

    /// Same as [`Self::transfer`], unconditionally executing the full 12-`f64`
    /// arithmetic without branching on [`DifferentialKind`]. Used for A/B
    /// representation benchmarks.
    #[inline]
    pub fn transfer_full_unbranched(&mut self, t: f64, d: &Vec3, n: &Vec3) {
        self.dp_du += self.dd_du * t;
        self.dp_dv += self.dd_dv * t;
        let d_dot_n = d.dot(n);
        if d_dot_n.abs() <= GRAZING_EPS {
            return;
        }
        let inv_dn = -1.0 / d_dot_n;
        let dt_du = self.dp_du.dot(n) * inv_dn;
        let dt_dv = self.dp_dv.dot(n) * inv_dn;
        self.dp_du += d * dt_du;
        self.dp_dv += d * dt_dv;
        self.kind = DifferentialKind::Full;
    }

    /// Propagates directional differentials across a reflection with incoming
    /// unit direction `d`, against-ray unit normal `n`, and normal differentials
    /// `dn_du = S · dp_du`, `dn_dv = S · dp_dv` (Igehy 1999, eq. 14).
    #[inline]
    pub fn reflect(&mut self, d: &Vec3, n: &Vec3, dn_du: &Vec3, dn_dv: &Vec3) {
        self.parity = -self.parity;
        if self.kind == DifferentialKind::Collimated && is_zero(dn_du) && is_zero(dn_dv) {
            return;
        }
        let d_dot_n = d.dot(n);
        let d_dn_u = self.dd_du.dot(n) + d.dot(dn_du);
        let d_dn_v = self.dd_dv.dot(n) + d.dot(dn_dv);
        self.dd_du -= (dn_du * d_dot_n + n * d_dn_u) * 2.0;
        self.dd_dv -= (dn_dv * d_dot_n + n * d_dn_v) * 2.0;
        self.kind = DifferentialKind::Full;
    }

    /// Propagates directional differentials across a refraction from `n1` into
    /// `n2` with incoming unit direction `d`, refracted unit direction `t_dir`,
    /// against-ray unit normal `n`, and normal differentials `dn_du, dn_dv`
    /// (Igehy 1999, eqs. 15–17).
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn refract(&mut self, d: &Vec3, t_dir: &Vec3, n: &Vec3, n1: f64, n2: f64, dn_du: &Vec3, dn_dv: &Vec3) {
        if self.kind == DifferentialKind::Collimated && is_zero(dn_du) && is_zero(dn_dv) {
            return;
        }
        let eta = n1 / n2;
        let cos_i = -d.dot(n);
        let cos_t = -t_dir.dot(n);
        if cos_t.abs() <= GRAZING_EPS {
            return;
        }
        let mu = eta * cos_i - cos_t;
        let scale = eta * mu / cos_t;
        let dmu_du = scale * (self.dd_du.dot(n) + d.dot(dn_du));
        let dmu_dv = scale * (self.dd_dv.dot(n) + d.dot(dn_dv));
        self.dd_du = self.dd_du * eta + dn_du * mu + n * dmu_du;
        self.dd_dv = self.dd_dv * eta + dn_dv * mu + n * dmu_dv;
        self.kind = DifferentialKind::Full;
    }

    /// Propagates directional differentials across a diffractive surface
    /// (grating or general phase profile).
    ///
    /// `grad_phi` is the order-scaled phase gradient `m · ∇Φ` in world rad/mm,
    /// and `dg_du`, `dg_dv` are its directional derivatives along `dp_du`,
    /// `dp_dv` (zero for a linear grating). `n` is the against-ray unit normal
    /// (`d · n <= 0`).
    #[allow(clippy::too_many_arguments)]
    #[inline]
    pub fn diffract(
        &mut self,
        d: &Vec3,
        d_out: &Vec3,
        n: &Vec3,
        n1: f64,
        n2: f64,
        wavelength_nm: f64,
        grad_phi: &Vec3,
        dg_du: &Vec3,
        dg_dv: &Vec3,
        side: Side,
        dn_du: &Vec3,
        dn_dv: &Vec3,
    ) {
        if side == Side::Reflect {
            self.parity = -self.parity;
        }
        if self.kind == DifferentialKind::Collimated
            && is_zero(dn_du)
            && is_zero(dn_dv)
            && is_zero(dg_du)
            && is_zero(dg_dv)
        {
            return;
        }
        let k_scale = wavelength_nm * 1e-6 / core::f64::consts::TAU;
        let d_dot_n = d.dot(n);
        let g_dot_n = grad_phi.dot(n);
        let d_t = d - n * d_dot_n;
        let g_t = grad_phi - n * g_dot_n;
        let p = d_t * n1 + g_t * k_scale;
        let p_n = n2 * d_out.dot(n);
        if p_n.abs() <= GRAZING_EPS {
            return;
        }
        let inv_pn = 1.0 / p_n;
        let inv_n2 = 1.0 / n2;

        // Differentiate p = n1 * (d - (d·n)n) + k_scale * (g - (g·n)n).
        let dd_t_u = self.dd_du - n * (self.dd_du.dot(n) + d.dot(dn_du)) - dn_du * d_dot_n;
        let dg_t_u = dg_du - n * (dg_du.dot(n) + grad_phi.dot(dn_du)) - dn_du * g_dot_n;
        let dp_k_u = dd_t_u * n1 + dg_t_u * k_scale;
        let dpn_u = -p.dot(&dp_k_u) * inv_pn;
        let new_dd_u = (dp_k_u + n * dpn_u + dn_du * p_n) * inv_n2;

        let dd_t_v = self.dd_dv - n * (self.dd_dv.dot(n) + d.dot(dn_dv)) - dn_dv * d_dot_n;
        let dg_t_v = dg_dv - n * (dg_dv.dot(n) + grad_phi.dot(dn_dv)) - dn_dv * g_dot_n;
        let dp_k_v = dd_t_v * n1 + dg_t_v * k_scale;
        let dpn_v = -p.dot(&dp_k_v) * inv_pn;
        let new_dd_v = (dp_k_v + n * dpn_v + dn_dv * p_n) * inv_n2;

        self.dd_du = new_dd_u;
        self.dd_dv = new_dd_v;
        self.kind = DifferentialKind::Full;
    }

    /// Propagates directional differentials across an ideal [`ThinLens`](crate::interaction::ThinLens)
    /// of focal length `focal_length_mm` placed in `frame`.
    ///
    /// Differentiates `ThinLens::interact`'s exact local direction-tangent map:
    /// `u' = (d_x / |d_z| - p_x / f, d_y / |d_z| - p_y / f, sign(d_z))`,
    /// `d_out = u' / |u'|`, including the `1 / |d_z|` normalization and final
    /// unit-vector normalization.
    #[inline]
    pub fn thin_lens(&mut self, frame: &Frame, d_in: &Vec3, d_out: &Vec3, focal_length_mm: f64) {
        let d_loc = frame.to_local_direction(*d_in);
        let a = d_loc.z.abs();
        if a <= 1e-15 || !focal_length_mm.is_finite() || focal_length_mm == 0.0 {
            self.valid = false;
            return;
        }
        let s = d_loc.z.signum();
        let inv_a = 1.0 / a;
        let inv_f = 1.0 / focal_length_mm;
        let d_out_loc = frame.to_local_direction(*d_out);
        // Since d_out_loc = v / |v| with v.z = s (±1), |v| = s / d_out_loc.z = 1 / |d_out_loc.z|.
        let inv_l = d_out_loc.z.abs();
        if inv_l <= GRAZING_EPS {
            self.valid = false;
            return;
        }

        let dp_u_loc = frame.to_local_direction(self.dp_du);
        let dp_v_loc = frame.to_local_direction(self.dp_dv);
        let dd_u_loc = frame.to_local_direction(self.dd_du);
        let dd_v_loc = frame.to_local_direction(self.dd_dv);

        let tx = d_loc.x * inv_a;
        let ty = d_loc.y * inv_a;

        let da_u = s * dd_u_loc.z;
        let dv_u = Vec3::new(
            (dd_u_loc.x - tx * da_u) * inv_a - dp_u_loc.x * inv_f,
            (dd_u_loc.y - ty * da_u) * inv_a - dp_u_loc.y * inv_f,
            0.0,
        );
        let new_dd_u_loc = (dv_u - d_out_loc * d_out_loc.dot(&dv_u)) * inv_l;

        let da_v = s * dd_v_loc.z;
        let dv_v = Vec3::new(
            (dd_v_loc.x - tx * da_v) * inv_a - dp_v_loc.x * inv_f,
            (dd_v_loc.y - ty * da_v) * inv_a - dp_v_loc.y * inv_f,
            0.0,
        );
        let new_dd_v_loc = (dv_v - d_out_loc * d_out_loc.dot(&dv_v)) * inv_l;

        self.dd_du = frame.to_global_direction(new_dd_u_loc);
        self.dd_dv = frame.to_global_direction(new_dd_v_loc);
        self.kind = DifferentialKind::Full;
    }

    /// Computes normal differentials `(dn_du, dn_dv)` in world coordinates at
    /// `hit` on `surface`, oriented to match `hit.global.normal`.
    ///
    /// Returns `(0, 0)` on flat surfaces or when the geometry has no defined
    /// shape operator at the hit point.
    #[must_use]
    pub fn normal_differentials(&self, surface: &Surface, hit: &SurfaceHit) -> (Vec3, Vec3) {
        let Some(s_local) = surface.geometry.shape_operator(&hit.local.point) else {
            return (Vec3::zeros(), Vec3::zeros());
        };
        if s_local == Matrix3::zeros() {
            return (Vec3::zeros(), Vec3::zeros());
        }
        let sign = if hit.local.front_face { 1.0 } else { -1.0 };
        let dp_u_loc = surface.frame.to_local_direction(self.dp_du);
        let dp_v_loc = surface.frame.to_local_direction(self.dp_dv);
        let dn_u_loc = (s_local * dp_u_loc) * sign;
        let dn_v_loc = (s_local * dp_v_loc) * sign;
        (
            surface.frame.to_global_direction(dn_u_loc),
            surface.frame.to_global_direction(dn_v_loc),
        )
    }

    /// Applies one outgoing branch interaction at `hit` on `surface` **after**
    /// [`Self::transfer`] has already moved the differential onto the hit point.
    ///
    /// Pass `(dn_du, dn_dv)` precomputed once per hit via
    /// [`Self::normal_differentials`] so branching tracers share the shape
    /// operator across all outgoing branches of the same hit.
    #[allow(clippy::too_many_arguments)]
    pub fn apply_branch(
        &mut self,
        surface: &Surface,
        hit: &SurfaceHit,
        d_in: &Vec3,
        d_out: &Vec3,
        kind: BranchKind,
        n1: f64,
        n2: f64,
        wavelength_nm: f64,
        dn_du: &Vec3,
        dn_dv: &Vec3,
    ) {
        let n = &hit.global.normal;
        match kind {
            BranchKind::Reflected | BranchKind::TotalInternalReflection => {
                self.reflect(d_in, n, dn_du, dn_dv);
            }
            BranchKind::Refracted => {
                self.refract(d_in, d_out, n, n1, n2, dn_du, dn_dv);
            }
            BranchKind::Diffracted { order, side } => {
                let m = f64::from(order);
                let diffractive = resolve_diffractive(surface.interaction.as_ref(), &hit.local.point);
                if let Some(diff) = diffractive {
                    let p_loc = hit.local.point;
                    let g_loc = diff.phase.phase_gradient(p_loc.x, p_loc.y, wavelength_nm) * m;
                    let grad_world = surface.frame.to_global_direction(g_loc);
                    let (hxx, hxy, hyy) = diff.phase.phase_hessian(p_loc.x, p_loc.y, wavelength_nm);
                    let (dg_u, dg_v) = if hxx == 0.0 && hxy == 0.0 && hyy == 0.0 {
                        (Vec3::zeros(), Vec3::zeros())
                    } else {
                        let dp_u_loc = surface.frame.to_local_direction(self.dp_du);
                        let dp_v_loc = surface.frame.to_local_direction(self.dp_dv);
                        let dgu_loc = Vec3::new(
                            m * (hxx * dp_u_loc.x + hxy * dp_u_loc.y),
                            m * (hxy * dp_u_loc.x + hyy * dp_u_loc.y),
                            0.0,
                        );
                        let dgv_loc = Vec3::new(
                            m * (hxx * dp_v_loc.x + hxy * dp_v_loc.y),
                            m * (hxy * dp_v_loc.x + hyy * dp_v_loc.y),
                            0.0,
                        );
                        (
                            surface.frame.to_global_direction(dgu_loc),
                            surface.frame.to_global_direction(dgv_loc),
                        )
                    };
                    let n_out = if side == Side::Reflect { n1 } else { n2 };
                    self.diffract(
                        d_in,
                        d_out,
                        n,
                        n1,
                        n_out,
                        wavelength_nm,
                        &grad_world,
                        &dg_u,
                        &dg_v,
                        side,
                        dn_du,
                        dn_dv,
                    );
                } else if side == Side::Reflect {
                    self.reflect(d_in, n, dn_du, dn_dv);
                } else {
                    self.refract(d_in, d_out, n, n1, n2, dn_du, dn_dv);
                }
            }
            BranchKind::Transmitted => {
                if let Some(f) = resolve_thin_lens_focal_length(surface.interaction.as_ref(), &hit.local.point) {
                    self.thin_lens(&surface.frame, d_in, d_out, f);
                } else if (d_out - d_in).norm_squared() > 1e-24 {
                    // Refuse rather than guess: an unknown Transmitted interaction
                    // changed ray direction without a differential transport law.
                    self.valid = false;
                }
            }
        }
    }

    /// Projects the positional differentials onto a detector surface's local
    /// `(x, y)` plane (assuming [`Self::transfer`] has already projected them
    /// onto the detector surface).
    #[must_use]
    #[inline]
    pub fn project_to_detector(&self, frame: &Frame, ray_dir: &Vec3) -> Footprint2D {
        let u_loc = frame.to_local_direction(self.dp_du);
        let v_loc = frame.to_local_direction(self.dp_dv);
        Footprint2D {
            du: Vec2::new(u_loc.x, u_loc.y),
            dv: Vec2::new(v_loc.x, v_loc.y),
            folded: self.is_folded(ray_dir),
            valid: self.valid,
        }
    }
}

/// Resolves the [`ThinLens`](crate::interaction::ThinLens) focal length active
/// at local hit point `p` (looking through `Regional` regions if needed).
fn resolve_thin_lens_focal_length(interaction: &dyn Interaction, local_point: &Vec3) -> Option<f64> {
    if let Some(f) = interaction.thin_lens_focal_length_mm() {
        return Some(f);
    }
    for (aperture, sub) in interaction.regions() {
        if aperture.contains(local_point.x, local_point.y) {
            return sub.thin_lens_focal_length_mm();
        }
    }
    None
}

/// Resolves the [`Diffractive`](crate::interaction::Diffractive) interaction
/// active at local hit point `p` (looking through `Regional` regions if needed).
fn resolve_diffractive<'a>(
    interaction: &'a dyn Interaction,
    local_point: &Vec3,
) -> Option<&'a crate::interaction::Diffractive> {
    if let Some(d) = interaction.diffractive() {
        return Some(d);
    }
    for (aperture, sub) in interaction.regions() {
        if aperture.contains(local_point.x, local_point.y) {
            return sub.diffractive();
        }
    }
    None
}

/// Builds an orthonormal pair `(e_u, e_v)` perpendicular to unit vector `d`
/// with `(e_u × e_v) · d = +1`.
#[must_use]
#[inline]
pub fn transverse_basis(d: &Vec3) -> (Vec3, Vec3) {
    let ref_axis = if d.x.abs() < 0.9 { Vec3::x() } else { Vec3::y() };
    let eu = (ref_axis - d * ref_axis.dot(d)).normalize();
    let ev = d.cross(&eu);
    (eu, ev)
}

#[inline]
fn orientation_sign(u: &Vec3, v: &Vec3, d: &Vec3) -> i8 {
    let j = u.cross(v).dot(d);
    if j > 0.0 {
        1
    } else if j < 0.0 {
        -1
    } else {
        0
    }
}

#[inline]
fn is_zero(v: &Vec3) -> bool {
    v.x == 0.0 && v.y == 0.0 && v.z == 0.0
}
