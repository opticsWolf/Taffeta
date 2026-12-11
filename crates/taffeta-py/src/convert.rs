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
use taffeta::core::nalgebra::Complex;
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

/// A `rows × columns` `float64` array from row-major values.
///
/// # Errors
/// [`PyValueError`] when `values` is not exactly `rows * columns` long.
pub fn array2_flat(
    py: Python<'_>,
    values: Vec<f64>,
    rows: usize,
    columns: usize,
    what: &str,
) -> PyResult<Py<PyArray2<f64>>> {
    if values.len() != rows * columns {
        return Err(PyValueError::new_err(format!(
            "{what} holds {} values against a {rows}×{columns} grid",
            values.len()
        )));
    }
    let array = Array2::from_shape_vec((rows, columns), values)
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
    Ok(array.into_pyarray(py).unbind())
}

/// A square complex `float64` array from row-major values.
///
/// # Errors
/// [`PyValueError`] when `values` is not exactly `side²` long.
pub fn complex2(
    py: Python<'_>,
    values: Vec<Complex<f64>>,
    side: usize,
    what: &str,
) -> PyResult<Py<PyArray2<Complex<f64>>>> {
    if values.len() != side * side {
        return Err(PyValueError::new_err(format!(
            "{what} holds {} values against a {side}×{side} grid",
            values.len()
        )));
    }
    let array = Array2::from_shape_vec((side, side), values)
        .map_err(|error| PyValueError::new_err(error.to_string()))?;
    Ok(array.into_pyarray(py).unbind())
}

/// One argument that a caller may pass as a scalar or as a 1-D float array.
///
/// The vectorised doors (`LayerStack.reflectance_at` and friends) take either,
/// which is what `CoatingLut.response` means by "broadcast": a scalar spreads
/// over the other argument, and two arrays must agree in length.
#[derive(FromPyObject)]
pub enum ScalarOrArray<'py> {
    /// A plain number.
    Scalar(f64),
    /// A 1-D `float64` array.
    Array(PyReadonlyArray1<'py, f64>),
}

impl ScalarOrArray<'_> {
    /// The numbers this argument carries, owned, ready to cross into a
    /// `Python::detach` region.
    ///
    /// # Errors
    /// [`PyValueError`] for an array that is not C-contiguous.
    pub fn values(&self, what: &str) -> PyResult<Vec<f64>> {
        match self {
            Self::Scalar(value) => Ok(vec![*value]),
            Self::Array(array) => rows1(array, what),
        }
    }
}

/// Two numeric arguments spread to one length, numpy-style.
///
/// `(3,)` against a scalar gives three of the scalar; `(3,)` against `(1,)`
/// spreads the singleton; two arrays of the same length pass through. Anything
/// else — including an empty array — is refused, because it has no answer.
///
/// # Errors
/// [`PyValueError`] when the two cannot be broadcast, naming both lengths.
pub fn broadcast(
    first: Vec<f64>,
    second: Vec<f64>,
    first_what: &str,
    second_what: &str,
) -> PyResult<(Vec<f64>, Vec<f64>)> {
    let (a, b) = (first.len(), second.len());
    if a == 0 || b == 0 {
        return Err(PyValueError::new_err(format!(
            "{first_what} and {second_what} must not be empty ({a} and {b} values)"
        )));
    }
    if a == b {
        return Ok((first, second));
    }
    if a == 1 {
        return Ok((vec![first[0]; b], second));
    }
    if b == 1 {
        return Ok((first, vec![second[0]; a]));
    }
    Err(PyValueError::new_err(format!(
        "{first_what} ({a} values) and {second_what} ({b} values) do not broadcast: \
         one must be a scalar, a single value or as long as the other"
    )))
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
