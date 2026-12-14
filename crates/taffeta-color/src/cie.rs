//! CIE observer and luminous-efficiency table access, cached via `OnceLock`.

use std::sync::OnceLock;

use navette::color::cie::{cmf_1931_2deg, observer as navette_observer, table as navette_table};
use navette::color::photometry::PhotometryEngine;

/// Standard CIE colorimetric observer.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub enum Observer {
    /// CIE 1931 2° standard colorimetric observer (default).
    #[default]
    Cie1931_2deg,
    /// CIE 1964 10° supplementary standard colorimetric observer.
    Cie1964_10deg,
    /// CIE 2006 2° cone-fundamental-based observer.
    Cie2006_2deg,
    /// CIE 2006 10° cone-fundamental-based observer.
    Cie2006_10deg,
}

struct OwnedCmfTable {
    wl: Vec<f64>,
    xyz: Vec<[f64; 3]>,
}

struct LefTables {
    wl: Vec<f64>,
    vp: Vec<f64>,
    engine: PhotometryEngine,
}

static CMF_1964_10DEG: OnceLock<OwnedCmfTable> = OnceLock::new();
static CMF_2006_2DEG: OnceLock<OwnedCmfTable> = OnceLock::new();
static CMF_2006_10DEG: OnceLock<OwnedCmfTable> = OnceLock::new();
static LEF_TABLES: OnceLock<LefTables> = OnceLock::new();

fn load_observer(name: &str) -> OwnedCmfTable {
    match navette_observer(name) {
        Ok((wl, xyz)) => OwnedCmfTable { wl, xyz },
        Err(err) => panic!("navette CIE observer '{name}' unavailable: {err}"),
    }
}

fn load_lef_column(key: &str, col_name: &str) -> (Vec<f64>, Vec<f64>) {
    let table = match navette_table(key) {
        Some(Ok(t)) => t,
        Some(Err(err)) => panic!("failed to parse navette CIE table '{key}': {err}"),
        None => panic!("navette CIE table '{key}' unavailable"),
    };
    let wl = match table.lambda() {
        Some(l) => l.to_vec(),
        None => panic!("navette CIE table '{key}' has no 'lambda' column"),
    };
    let vals = match table.column(col_name) {
        Some(v) => v.to_vec(),
        None => panic!("navette CIE table '{key}' has no '{col_name}' column"),
    };
    (wl, vals)
}

fn lef_tables() -> &'static LefTables {
    LEF_TABLES.get_or_init(|| {
        let (wl_p, vp) = load_lef_column("lef/CIE_sle_photopic_V.json", "V(lambda)");
        let (wl_s, vs) = load_lef_column("lef/CIE_sle_scotopic_V.json", "V'(lambda)");
        // Resample scotopic V'(λ) (380–780 nm) onto photopic V(λ)'s 1 nm grid (360–830 nm)
        // so both curves share the same length and 1 nm interval in PhotometryEngine.
        let vs_aligned: Vec<f64> = wl_p.iter().map(|&w| interp_1d(&wl_s, &vs, w)).collect();
        let engine = PhotometryEngine::new(vp.clone(), vs_aligned);
        LefTables { wl: wl_p, vp, engine }
    })
}

/// Evaluate the CIE XYZ colour-matching functions `(x̄, ȳ, z̄)` at `wavelength_nm`.
///
/// Values are linearly interpolated on navette's embedded CIE observer table
/// and return `[0.0, 0.0, 0.0]` outside the table's wavelength range.
pub fn cmf(observer: Observer, wavelength_nm: f64) -> [f64; 3] {
    match observer {
        Observer::Cie1931_2deg => {
            let (wl, xyz) = cmf_1931_2deg();
            interp_3d(wl, xyz, wavelength_nm)
        }
        Observer::Cie1964_10deg => {
            let t = CMF_1964_10DEG.get_or_init(|| load_observer("1964_10deg"));
            interp_3d(&t.wl, &t.xyz, wavelength_nm)
        }
        Observer::Cie2006_2deg => {
            let t = CMF_2006_2DEG.get_or_init(|| load_observer("2006_2deg"));
            interp_3d(&t.wl, &t.xyz, wavelength_nm)
        }
        Observer::Cie2006_10deg => {
            let t = CMF_2006_10DEG.get_or_init(|| load_observer("2006_10deg"));
            interp_3d(&t.wl, &t.xyz, wavelength_nm)
        }
    }
}

/// Evaluate the CIE photopic luminous efficiency `V(λ)` at `wavelength_nm`.
///
/// Linearly interpolated on navette's `lef/CIE_sle_photopic_V.json` table;
/// returns `0.0` outside 360–830 nm.
#[must_use]
pub fn photopic_v(wavelength_nm: f64) -> f64 {
    let t = lef_tables();
    interp_1d(&t.wl, &t.vp, wavelength_nm)
}

/// CIE standard illuminant D65 spectral power distribution `(wavelengths_nm, power)`.
///
/// Re-exports navette's embedded 1 nm table covering 300–830 nm.
#[must_use]
pub fn illuminant_d65() -> (&'static [f64], &'static [f64]) {
    navette::color::cie::illuminant_d65()
}

pub(crate) fn photometry_engine() -> &'static PhotometryEngine {
    &lef_tables().engine
}

pub(crate) fn lef_wavelengths() -> &'static [f64] {
    &lef_tables().wl
}

fn interp_3d(wl: &[f64], vals: &[[f64; 3]], x: f64) -> [f64; 3] {
    if wl.is_empty() || !x.is_finite() || x < wl[0] || x > wl[wl.len() - 1] {
        return [0.0; 3];
    }
    if x == wl[0] {
        return vals[0];
    }
    if x == wl[wl.len() - 1] {
        return vals[vals.len() - 1];
    }
    let idx = wl.partition_point(|&w| w < x);
    let t = (x - wl[idx - 1]) / (wl[idx] - wl[idx - 1]);
    let a = vals[idx - 1];
    let b = vals[idx];
    [
        a[0] + t * (b[0] - a[0]),
        a[1] + t * (b[1] - a[1]),
        a[2] + t * (b[2] - a[2]),
    ]
}

pub(crate) fn interp_1d(wl: &[f64], vals: &[f64], x: f64) -> f64 {
    if wl.is_empty() || !x.is_finite() || x < wl[0] || x > wl[wl.len() - 1] {
        return 0.0;
    }
    if x == wl[0] {
        return vals[0];
    }
    if x == wl[wl.len() - 1] {
        return vals[vals.len() - 1];
    }
    let idx = wl.partition_point(|&w| w < x);
    let t = (x - wl[idx - 1]) / (wl[idx] - wl[idx - 1]);
    vals[idx - 1] + t * (vals[idx] - vals[idx - 1])
}
