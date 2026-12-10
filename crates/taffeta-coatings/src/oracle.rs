// Adapted from tpt-optics @ 2169dbe, crates/tpt-optics-waveguide/src/thin_film.rs
// (MIT OR Apache-2.0), and OpticsLab @ c17e08a, crates/optics-core/src/thin_film.rs
// (MIT OR Apache-2.0).
//! An independent characteristic-matrix TMM, used only as a test oracle.
//!
//! navette is the shipping engine, so a test that compares it with itself
//! proves nothing. This is the collected tpt implementation reduced to what the
//! comparison needs: complex Snell in every layer, `η = n·cosθ` (s) or `n/cosθ`
//! (p), a 2×2 characteristic matrix per layer, and power from the amplitude
//! against the substrate's admittance. The `e^{iωt}` convention of the source
//! is kept (it conjugates the layer indices), so the oracle reads the same
//! `n + ik`, `k >= 0`, as everything else here.
//!
//! Nothing outside `#[cfg(test)]` uses this file.

use taffeta_core::fresnel::Index;

/// One layer of the oracle stack: complex index and physical thickness in nm.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Film {
    /// `n + ik`, `k >= 0` absorbing.
    pub n: Index,
    /// Physical thickness in nm.
    pub thickness_nm: f64,
}

/// Power coefficients of the oracle stack.
#[derive(Debug, Clone, Copy)]
pub(crate) struct OraclePower {
    /// s reflectance.
    pub r_s: f64,
    /// p reflectance.
    pub r_p: f64,
    /// s transmittance.
    pub t_s: f64,
    /// p transmittance.
    pub t_p: f64,
}

/// Power response of `layers` between a transparent `n0` and `ns`, at
/// `theta0` rad and `wl_nm`.
pub(crate) fn film_power(layers: &[Film], n0: f64, ns: Index, theta0: f64, wl_nm: f64) -> OraclePower {
    let (r_s, t_s) = polarisation(layers, n0, ns, theta0, wl_nm, true);
    let (r_p, t_p) = polarisation(layers, n0, ns, theta0, wl_nm, false);
    OraclePower { r_s, r_p, t_s, t_p }
}

/// Reflectance and transmittance for one polarization.
fn polarisation(layers: &[Film], n0: f64, ns: Index, theta0: f64, wl_nm: f64, s_pol: bool) -> (f64, f64) {
    let one = Index::new(1.0, 0.0);
    let i = Index::new(0.0, 1.0);
    // Snell invariant n sinθ, real because the incident medium is lossless.
    let invariant = Index::new(n0 * theta0.sin(), 0.0);
    // cosθ in a medium of index n, on the principal branch.
    let cos_in = |n: Index| (one - (invariant / n) * (invariant / n)).sqrt();
    // Tilted admittance.
    let eta = |n: Index| {
        let c = cos_in(n);
        if s_pol { n * c } else { n / c }
    };
    let k0 = core::f64::consts::TAU / wl_nm;

    let mut m = [[one, Index::new(0.0, 0.0)], [Index::new(0.0, 0.0), one]];
    for layer in layers {
        // The matrix uses the e^{iωt} convention, where absorption is n − ik.
        let n = layer.n.conj();
        let eta_j = eta(n);
        let delta = Index::new(k0 * layer.thickness_nm, 0.0) * n * cos_in(n);
        let (c, s) = (delta.cos(), delta.sin());
        let mj = [[c, i * s / eta_j], [i * eta_j * s, c]];
        m = mat_mul(&m, &mj);
    }

    let eta_0 = eta(Index::new(n0, 0.0));
    let eta_s = eta(ns.conj());
    let b = m[0][0] + m[0][1] * eta_s;
    let c = m[1][0] + m[1][1] * eta_s;
    let denom = eta_0 * b + c;
    let r = (eta_0 * b - c) / denom;
    let t = Index::new(2.0, 0.0) * eta_0 / denom;
    // Power transmittance: Re(η_s)/Re(η₀)·|t|².
    let t_power = eta_s.re / eta_0.re * t.norm_sqr();
    (r.norm_sqr(), t_power)
}

fn mat_mul(a: &[[Index; 2]; 2], b: &[[Index; 2]; 2]) -> [[Index; 2]; 2] {
    let mut out = [[Index::new(0.0, 0.0); 2]; 2];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = a[i][0] * b[0][j] + a[i][1] * b[1][j];
        }
    }
    out
}
