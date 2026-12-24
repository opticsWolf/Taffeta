//! Surface shapes with a changed curvature, and the size of a Zernike form error.

use std::sync::{Arc, LazyLock};

use taffeta_core::Geometry;
use taffeta_core::geometry::{Asphere, Conic, ForbesQbfs, ForbesQcon, Shape, XyPolynomial, Zernike};

use crate::Result;

/// The vertex curvature of a shape that has a single one.
pub(crate) fn base_curvature(shape: &Shape) -> Option<f64> {
    match shape {
        Shape::Conic(g) => Some(g.curvature),
        Shape::Asphere(g) => Some(g.curvature),
        Shape::XyPolynomial(g) => Some(g.curvature),
        Shape::Zernike(g) => Some(g.curvature),
        Shape::ForbesQcon(g) => Some(g.curvature),
        Shape::ForbesQbfs(g) => Some(g.curvature),
        Shape::ZernikeDeparture { base, .. } => base_curvature(base),
        Shape::Biconic(_) | Shape::Toroidal(_) | Shape::AcylindricalRoof(_) | Shape::Axicon(_) | Shape::Fresnel(_) => {
            None
        }
    }
}

/// The shape with another vertex curvature and everything else kept. `None` for
/// a shape without a single curvature.
fn with_curvature(shape: Shape, curvature: f64) -> Result<Option<Shape>> {
    Ok(Some(match shape {
        Shape::Conic(g) => Conic::from_curvature(curvature, g.conic_constant)?.into(),
        Shape::Asphere(g) => Asphere::from_curvature(curvature, g.conic_constant, g.even_coefficients)?
            .with_odd_terms(g.odd_coefficients)?
            .into(),
        Shape::XyPolynomial(g) => XyPolynomial::from_curvature(curvature, g.conic_constant, g.terms)?.into(),
        Shape::Zernike(g) => {
            Zernike::from_curvature(curvature, g.conic_constant, g.norm_radius_mm, g.coefficients)?.into()
        }
        Shape::ForbesQcon(g) => {
            ForbesQcon::from_curvature(curvature, g.conic_constant, g.r_max_mm, g.coefficients)?.into()
        }
        Shape::ForbesQbfs(g) => ForbesQbfs::from_curvature(curvature, g.r_max_mm, g.coefficients)?.into(),
        Shape::ZernikeDeparture {
            base,
            departure,
            decenter_mm,
        } => {
            let Some(base) = with_curvature(*base, curvature)? else {
                return Ok(None);
            };
            Shape::ZernikeDeparture {
                base: Box::new(base),
                departure,
                decenter_mm,
            }
        }
        Shape::Biconic(_) | Shape::Toroidal(_) | Shape::AcylindricalRoof(_) | Shape::Axicon(_) | Shape::Fresnel(_) => {
            return Ok(None);
        }
    }))
}

/// `geometry` with its vertex curvature passed through `change`.
pub(crate) fn change_curvature(
    geometry: &Arc<dyn Geometry>,
    change: impl Fn(f64) -> f64,
) -> Result<Option<Arc<dyn Geometry>>> {
    let Some(shape) = geometry.shape() else {
        return Ok(None);
    };
    let Some(curvature) = base_curvature(&shape) else {
        return Ok(None);
    };
    Ok(with_curvature(shape, change(curvature))?.map(Shape::into_geometry))
}

/// Peak-to-valley and RMS about the mean, in mm² (height per curvature), of the
/// departure that a small change of vertex curvature makes, measured along the
/// surface normal over a centred disc of `diameter` mm. `None` where the shape
/// has no single curvature or does not reach the rim.
///
/// The departure at a point is ∂z/∂c·cos θ, with θ the slope angle there. On a
/// sphere it is r²/(1+w), w = √(1 − c²r²).
pub(crate) fn normal_departure(geometry: &Arc<dyn Geometry>, diameter: f64) -> Result<Option<(f64, f64)>> {
    let semi = diameter / 2.0;
    // Small against 1/semi, so that the difference quotient is a derivative.
    let step = 1e-5 / semi;
    let (Some(less), Some(more)) = (
        change_curvature(geometry, |c| c - step)?,
        change_curvature(geometry, |c| c + step)?,
    ) else {
        return Ok(None);
    };
    let (mut low, mut high) = (0.0_f64, 0.0_f64);
    let (mut sum, mut square, mut weights) = (0.0, 0.0, 0.0);
    for ring in 0..=RADIAL {
        // Simpson's rule in ρ², exact for the parabola of the flat limit.
        let weight = match ring {
            0 | RADIAL => 1.0,
            odd if odd % 2 == 1 => 4.0,
            _ => 2.0,
        };
        let r = semi * (ring as f64 / RADIAL as f64).sqrt();
        for spoke in 0..ANGULAR {
            let (sine, cosine) = (std::f64::consts::TAU * spoke as f64 / ANGULAR as f64).sin_cos();
            let (x, y) = (r * cosine, r * sine);
            let (Some(a), Some(b), Some((slope_x, slope_y))) =
                (less.sag(x, y), more.sag(x, y), geometry.sag_gradient(x, y))
            else {
                return Ok(None);
            };
            let height = (b - a) / (2.0 * step) / (1.0 + slope_x * slope_x + slope_y * slope_y).sqrt();
            low = low.min(height);
            high = high.max(height);
            sum += weight * height;
            square += weight * height * height;
            weights += weight;
        }
    }
    let mean = sum / weights;
    Ok(Some((high - low, (square / weights - mean * mean).max(0.0).sqrt())))
}

/// Whether the shape is a plain sphere or plane, for which a lateral offset and
/// a tilt are the same error.
pub(crate) fn is_spherical(geometry: &dyn Geometry) -> bool {
    matches!(geometry.shape(), Some(Shape::Conic(conic)) if conic.conic_constant == 0.0 || conic.curvature == 0.0)
}

/// First and last Noll index the form models use.
const FIRST_NOLL: usize = 5;
const LAST_NOLL: usize = 11;

/// Radial steps, equal in ρ². An even count puts a sample on ρ² = ½, the valley
/// of primary spherical.
const RADIAL: usize = 32;
/// Angular steps. A multiple of 8 puts samples on both astigmatism axes.
const ANGULAR: usize = 72;

/// Noll 5 to 11 on a polar grid over the unit disc.
static GRID: LazyLock<Vec<[f64; LAST_NOLL - FIRST_NOLL + 1]>> = LazyLock::new(|| {
    let terms: [Option<Zernike>; LAST_NOLL - FIRST_NOLL + 1] =
        std::array::from_fn(|i| Zernike::delta(1.0, vec![(FIRST_NOLL + i, 1.0)]).ok());
    let mut grid = Vec::with_capacity(RADIAL * ANGULAR + 1);
    for ring in 0..=RADIAL {
        let rho = (ring as f64 / RADIAL as f64).sqrt();
        for step in 0..ANGULAR {
            let (sine, cosine) = (std::f64::consts::TAU * step as f64 / ANGULAR as f64).sin_cos();
            grid.push(std::array::from_fn(|i| {
                terms[i]
                    .as_ref()
                    .and_then(|term| term.sag(rho * cosine, rho * sine))
                    .unwrap_or(0.0)
            }));
            if ring == 0 {
                break;
            }
        }
    }
    grid
});

/// The height between the highest and lowest point of a sum of Zernike terms
/// over the unit disc, measured on a grid. The terms are Noll 5 to 11.
pub(crate) fn peak_to_valley(terms: &[(usize, f64)]) -> f64 {
    let (low, high) = GRID
        .iter()
        .map(|sample| {
            terms
                .iter()
                .filter_map(|&(noll, c)| Some(sample.get(noll.checked_sub(FIRST_NOLL)?)? * c))
                .sum::<f64>()
        })
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), z| {
            (low.min(z), high.max(z))
        });
    high - low
}

/// The RMS height of the same sum about its mean. Noll terms are orthonormal.
pub(crate) fn rms(terms: &[(usize, f64)]) -> f64 {
    terms.iter().map(|&(_, c)| c * c).sum::<f64>().sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_grid_finds_the_exact_height_of_the_two_standard_terms() {
        // 2√6 for astigmatism on either axis and 1.5·√5 for primary spherical.
        for noll in [5, 6] {
            assert!((peak_to_valley(&[(noll, 1.0)]) - 2.0 * 6.0_f64.sqrt()).abs() < 1e-12);
        }
        assert!((peak_to_valley(&[(11, 1.0)]) - 1.5 * 5.0_f64.sqrt()).abs() < 1e-12);
    }
}
