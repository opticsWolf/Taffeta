//! The ray-differential footprints of a hero trace: one per detector hit and
//! companion wavelength.
//!
//! The numbers come from `HeroTraceResult::detector_footprints`. The binding only
//! lays them out as arrays, in the row order of `HeroTraceBatch.hit_points`.

use numpy::ndarray::{Array2, Array3};
use numpy::{IntoPyArray, PyArray2, PyArray3};
use pyo3::prelude::*;
use taffeta::waveguide::hero::HeroTraceResult;

/// The footprints of every detector hit of a hero trace batch.
#[pyclass(module = "taffeta", name = "HeroFootprints", frozen)]
pub struct HeroFootprints {
    /// The number of hits that carry a footprint.
    hits: usize,
    du: Vec<f64>,
    dv: Vec<f64>,
    folded: Vec<bool>,
    valid: Vec<bool>,
}

/// Collects the footprints of a batch, hit after hit in bundle order.
///
/// A trace without differentials carries none, and gives no rows.
pub fn collect(results: &[HeroTraceResult<4>]) -> HeroFootprints {
    let mut out = HeroFootprints {
        hits: 0,
        du: Vec::new(),
        dv: Vec::new(),
        folded: Vec::new(),
        valid: Vec::new(),
    };
    for result in results {
        for footprints in result.detector_footprints() {
            out.hits += 1;
            for footprint in footprints {
                out.du.extend_from_slice(&[footprint.du.x, footprint.du.y]);
                out.dv.extend_from_slice(&[footprint.dv.x, footprint.dv.y]);
                out.folded.push(footprint.folded);
                out.valid.push(footprint.valid);
            }
        }
    }
    out
}

impl HeroFootprints {
    /// An `(hits, 4, 2)` array of one basis vector.
    fn vectors(&self, py: Python<'_>, values: &[f64]) -> Py<PyArray3<f64>> {
        // The length matches the shape by construction.
        #[allow(clippy::expect_used)]
        let array = Array3::from_shape_vec((self.hits, 4, 2), values.to_vec()).expect("two numbers a slot");
        array.into_pyarray(py).unbind()
    }

    /// An `(hits, 4)` array of one flag.
    fn flags(&self, py: Python<'_>, values: &[bool]) -> Py<PyArray2<bool>> {
        // The length matches the shape by construction.
        #[allow(clippy::expect_used)]
        let array = Array2::from_shape_vec((self.hits, 4), values.to_vec()).expect("one flag a slot");
        array.into_pyarray(py).unbind()
    }
}

#[pymethods]
impl HeroFootprints {
    /// The first basis vector on the detector, mm, shape `(hits, 4, 2)`.
    #[getter]
    fn du(&self, py: Python<'_>) -> Py<PyArray3<f64>> {
        self.vectors(py, &self.du)
    }

    /// The second basis vector on the detector, mm, shape `(hits, 4, 2)`.
    #[getter]
    fn dv(&self, py: Python<'_>) -> Py<PyArray3<f64>> {
        self.vectors(py, &self.dv)
    }

    /// Whether the footprint flipped, a caustic fold, shape `(hits, 4)`.
    #[getter]
    fn folded(&self, py: Python<'_>) -> Py<PyArray2<bool>> {
        self.flags(py, &self.folded)
    }

    /// Whether the differential can be trusted, shape `(hits, 4)`.
    #[getter]
    fn valid(&self, py: Python<'_>) -> Py<PyArray2<bool>> {
        self.flags(py, &self.valid)
    }

    /// The number of hits with footprints.
    fn __len__(&self) -> usize {
        self.hits
    }

    fn __repr__(&self) -> String {
        format!("<HeroFootprints {} hits x 4>", self.hits)
    }
}

/// Registers the class.
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<HeroFootprints>()
}
