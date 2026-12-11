//! Conversions at the boundary, and nothing else.
//!
//! Two directions only: Python arrays and tuples into the engine's own types,
//! and the engine's results back out as NumPy arrays. Nothing here computes
//! optics, which is what keeps the binding layer thin.
//!
//! Inputs are copied into owned Rust data before the GIL is released: a borrow
//! of a Python buffer cannot cross into a region where another thread may write
//! it.

use numpy::ndarray::Array2;
use numpy::{
    IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use taffeta::core::Ray;
use taffeta::core::types::Vec3;

/// A 1-D float array as a NumPy `float64` array.
pub fn array1(py: Python<'_>, values: Vec<f64>) -> Py<PyArray1<f64>> {
    values.into_pyarray(py).unbind()
}

/// A 1-D integer array as a NumPy `int64` array.
pub fn array1_i64(py: Python<'_>, values: Vec<i64>) -> Py<PyArray1<i64>> {
    values.into_pyarray(py).unbind()
}

/// A 1-D boolean array as a NumPy `bool` array.
pub fn array1_bool(py: Python<'_>, values: Vec<bool>) -> Py<PyArray1<bool>> {
    values.into_pyarray(py).unbind()
}

/// A `rows × columns` `float64` array from rows that are all the same length.
///
/// # Errors
/// [`PyValueError`] if a row's length is not `columns`.
pub fn array2(py: Python<'_>, rows: &[Vec<f64>], columns: usize) -> PyResult<Py<PyArray2<f64>>> {
    let mut flat = Vec::with_capacity(rows.len() * columns);
    for row in rows {
        if row.len() != columns {
            return Err(PyValueError::new_err(format!(
                "every row must have {columns} entries, found {}",
                row.len()
            )));
        }
        flat.extend_from_slice(row);
    }
    let array = Array2::from_shape_vec((rows.len(), columns), flat)
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
    Ok(array.into_pyarray(py).unbind())
}

/// The numbers of a 2-D array, borrowed, checked to have `columns` columns.
///
/// This is the door for an input that is consumed straight into the engine's own
/// type: no intermediate `Vec<f64>` is allocated, so a 50 000-ray batch pays one
/// copy — into the rays — rather than two.
///
/// # Errors
/// [`PyValueError`] for a shape other than `(n, columns)` or an array that is not
/// C-contiguous.
pub fn borrowed_rows<'py>(
    array: &'py PyReadonlyArray2<'_, f64>,
    columns: usize,
    what: &str,
) -> PyResult<&'py [f64]> {
    let shape = array.shape();
    if shape.len() != 2 || shape[1] != columns {
        return Err(PyValueError::new_err(format!(
            "{what} must be an (n, {columns}) float64 array, found shape {shape:?}"
        )));
    }
    array
        .as_slice()
        .map_err(|error| PyValueError::new_err(format!("{what} must be C-contiguous: {error}")))
}

/// An owned copy of a 2-D array's numbers, checked to have `columns` columns.
///
/// # Errors
/// [`PyValueError`] for a shape other than `(n, columns)` or an array that is not
/// C-contiguous.
pub fn rows2(array: &PyReadonlyArray2<'_, f64>, columns: usize, what: &str) -> PyResult<Vec<f64>> {
    Ok(borrowed_rows(array, columns, what)?.to_vec())
}

/// An owned copy of a 1-D array's numbers.
///
/// # Errors
/// [`PyValueError`] for a 2-D array or one that is not C-contiguous.
pub fn rows1(array: &PyReadonlyArray1<'_, f64>, what: &str) -> PyResult<Vec<f64>> {
    Ok(array
        .as_slice()
        .map_err(|error| PyValueError::new_err(format!("{what} must be C-contiguous: {error}")))?
        .to_vec())
}

/// A `(x, y, z)` tuple as a vector.
#[allow(clippy::needless_pass_by_value)]
pub fn vec3(value: (f64, f64, f64)) -> Vec3 {
    Vec3::new(value.0, value.1, value.2)
}

/// A batch of rays from `origins` and `directions`, `(n, 3)` each.
///
/// # Errors
/// [`PyValueError`] for mismatched shapes; the engine's own refusal of a
/// zero-length direction is [`crate::error::core`]'s.
pub fn rays(
    origins: &[f64],
    directions: &[f64],
    wavelength_nm: f64,
    energy: f64,
) -> PyResult<Vec<Ray>> {
    if origins.len() != directions.len() {
        return Err(PyValueError::new_err(format!(
            "origins has {} points against {} directions",
            origins.len() / 3,
            directions.len() / 3
        )));
    }
    let mut rays = Vec::with_capacity(origins.len() / 3);
    for (origin, direction) in origins.as_chunks::<3>().0.iter().zip(directions.as_chunks::<3>().0) {
        rays.push(
            Ray::new(
                Vec3::new(origin[0], origin[1], origin[2]),
                Vec3::new(direction[0], direction[1], direction[2]),
                wavelength_nm,
                energy,
            )
            .map_err(crate::error::core)?,
        );
    }
    Ok(rays)
}

/// The `3`-tuples a `(n, 3)` array of points becomes, as rows.
pub fn rows3(values: &[f64]) -> Vec<[f64; 3]> {
    values.as_chunks::<3>().0.to_vec()
}
