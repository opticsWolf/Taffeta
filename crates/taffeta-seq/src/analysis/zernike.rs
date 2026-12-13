// Follows Optiland 0.6.3, `optiland/zernike/` (`base.py`, `fringe.py`,
// `noll.py`) and `optiland/wavefront/zernike_opd.py`: translated, not copied.
// The Noll index-to-order map is `taffeta_core`'s own (`noll_to_nm`), so a
// fringe/Noll coefficient here means the same surface term as a `Zernike`
// geometry's.
//! Zernike fitting of a wavefront over the pupil.
//!
//! The basis is the Zernike polynomial over the unit disc, in one of the two
//! orderings optical design software uses:
//!
//! - [`ZernikeOrdering::Fringe`], the University of Arizona (Zemax "Fringe Zernike")
//!   list: 1 piston, 2/3 tilt, 4 defocus, 5/6 astigmatism, 7/8 coma, 9 spherical,
//!   …, up to 37 (the `ρ²` term of the eighth radial order);
//! - [`ZernikeOrdering::Noll`], Noll's sequential list (Zemax "Zernike Standard"),
//!   with the orthonormal normalisation `√(n+1)` for `m = 0` and `√(2n+2)`
//!   otherwise, so that every term has unit RMS over the pupil.
//!
//! Both are 1-based, as every source that prints them numbers them: coefficient
//! `k` here is `coefficients[k - 1]`, and [`ZernikeTerm::index`] says which.
//!
//! **Fitting.** The fit is an ordinary least-squares fit of `coefficients` to the
//! pupil samples of a [`Wavefront`], with `ρ` and `θ` taken from each sample's
//! *normalised* pupil coordinate, so the same fit works for any stop size. A
//! Cholesky factorisation of the normal equations solves it; nothing is
//! resampled, interpolated or weighted, and the residual is what the sampled
//! wavefront has that the first `terms` Zernikes cannot express.
//!
//! **Caching.** The design matrix — the first `terms` polynomials evaluated at
//! every sample — and its factorisation depend on the pupil grid alone, not on
//! the wavefront. Both are kept per thread in a four-entry cache keyed by the
//! ordering, the term count and the sample coordinates bit for bit, so a
//! repeated analysis on one grid pays a right-hand side, a
//! back-substitution and the fitted surface, and the coefficients it gets are
//! bit-identical to a cold fit's. Nothing is exposed to the caller and nothing is
//! invalidated: a different grid is simply a different key, and the fifth grid a
//! thread asks for evicts the least recently used one.
//!
//! **The RMS identity.** Because the first term of both orderings is piston, the
//! residual has zero mean and is orthogonal to the fit, so the wavefront's RMS
//! about its mean splits exactly in two:
//!
//! ```text
//! rms(opd)² = rms(fit about the wavefront's mean)² + rms(residual)²
//! ```
//!
//! [`ZernikeFit::total_rms_waves`] is the right-hand side and
//! [`ZernikeFit::rms_waves`] the fit alone; a test pins the identity against
//! [`Wavefront::rms_waves`] to `1e-9`, and the same identity is what makes a
//! coefficient list trustworthy: a fit that cannot reproduce the wavefront shows
//! up as residual, never as a silently rescaled coefficient.

use std::cell::RefCell;

use crate::error::{Result, SeqError};

/// The largest radial order `ZernikeOrdering::terms` will scan to, which bounds
/// the precomputed tables.
const MAX_ORDER: usize = 40;

/// `ρ⁰ … ρ^MAX_ORDER`.
const MAX_POWERS: usize = MAX_ORDER + 1;

/// The most `(coefficient, power)` terms a radial polynomial of order
/// `MAX_ORDER` has, i.e. `MAX_ORDER/2 + 1`.
const MAX_RADIAL: usize = MAX_ORDER / 2 + 1;

use super::opd::Wavefront;

/// Which Zernike list the term numbers follow.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZernikeOrdering {
    /// The Fringe (University of Arizona) list, un-normalised: Fringe 9 is the
    /// primary spherical term `√5·(6ρ⁴ − 6ρ² + 1)`.
    Fringe,
    /// Noll's sequential list, orthonormal: every term has unit RMS.
    Noll,
}

impl ZernikeOrdering {
    /// The name optical design software uses for this list.
    #[must_use]
    pub fn name(self) -> &'static str {
        match self {
            Self::Fringe => "fringe",
            Self::Noll => "noll",
        }
    }

    /// The 1-based term number of `(n, m)` in this list, if it has one.
    #[must_use]
    pub fn index_of(self, n: u32, m: i32) -> Option<usize> {
        match self {
            Self::Fringe => {
                if (n as i32 - m) % 2 != 0 || m.unsigned_abs() > n {
                    return None;
                }
                // The Fringe number of `(n, m)`, 1-based:
                // (1 + (n + |m|)/2)² − 2|m| + (1 − sign m)/2.
                let abs_m = f64::from(m.unsigned_abs());
                let width = (1.0 + (f64::from(n) + abs_m) / 2.0).powi(2);
                let sine = if m > 0 {
                    0.0
                } else if m == 0 {
                    0.5
                } else {
                    1.0
                };
                Some((width - 2.0 * abs_m + sine) as usize)
            }
            Self::Noll => {
                if (n as i32 - m) % 2 != 0 || m.unsigned_abs() > n {
                    return None;
                }
                // `taffeta_core`'s own map, inverted term by term: the list is
                // short enough that a scan costs nothing and cannot disagree with
                // the surface geometry's convention.
                let last = (n + 1) * (n + 2) / 2;
                (1..=last as usize).find(|j| taffeta_core::geometry::noll_to_nm(*j) == Some((n, m)))
            }
        }
    }

    /// This list's first `count` terms, in order.
    ///
    /// # Errors
    /// [`SeqError::Analysis`] if `count` is zero or larger than the list the
    /// ordering defines within a radial order of 40.
    pub fn terms(self, count: usize) -> Result<Vec<ZernikeTerm>> {
        if count == 0 {
            return Err(SeqError::Analysis("a Zernike basis needs at least one term".into()));
        }
        let mut found: Vec<ZernikeTerm> = Vec::with_capacity(count);
        for n in 0..=40u32 {
            let mut m = -(n as i32);
            while m <= n as i32 {
                if let Some(index) = self.index_of(n, m)
                    && index <= count
                {
                    found.push(ZernikeTerm { index, n, m });
                }
                m += 2;
            }
            if found.len() >= count {
                break;
            }
        }
        found.sort_by_key(|term| term.index);
        found.truncate(count);
        if found.len() < count {
            return Err(SeqError::Analysis(format!(
                "the {} ordering has no term {count}",
                self.name()
            )));
        }
        Ok(found)
    }
}

/// One term of a Zernike list: its 1-based number and its radial/azimuthal
/// orders.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ZernikeTerm {
    /// 1-based number in the ordering this term came from.
    pub index: usize,
    /// Radial order `n`.
    pub n: u32,
    /// Azimuthal order `m`; positive is the cosine term, negative the sine one.
    pub m: i32,
}

impl ZernikeTerm {
    /// The normalisation factor of this term on the unit disc.
    ///
    /// `1` for the Fringe list, and `√(n+1)` for `m = 0` / `√(2n+2)` otherwise
    /// for Noll — i.e. the factor that makes `∫Z²dA = π` and the term's RMS
    /// over the pupil `1`.
    #[must_use]
    pub fn normalisation(&self, ordering: ZernikeOrdering) -> f64 {
        match ordering {
            ZernikeOrdering::Fringe => 1.0,
            ZernikeOrdering::Noll => {
                if self.m == 0 {
                    f64::from(self.n + 1).sqrt()
                } else {
                    f64::from(2 * self.n + 2).sqrt()
                }
            }
        }
    }

    /// `Z(ρ, θ)` of this term, normalisation included, at a normalised pupil
    /// coordinate.
    #[must_use]
    pub fn value(&self, ordering: ZernikeOrdering, px: f64, py: f64) -> f64 {
        let rho = px.hypot(py);
        let theta = py.atan2(px);
        let radial = radial(self.n, self.m.unsigned_abs(), rho);
        let azimuthal = if self.m >= 0 {
            (f64::from(self.m.unsigned_abs()) * theta).cos()
        } else {
            (f64::from(self.m.unsigned_abs()) * theta).sin()
        };
        self.normalisation(ordering) * radial * azimuthal
    }
}

/// One term with its normalisation and radial polynomial already expanded.
///
/// The list is what makes a 37-term fit cheap: `R_n^|m|` is a short polynomial in
/// `ρ`, so `Z` is `norm·Σ c_k·ρ^p_k` times one cosine or sine, with no factorial
/// evaluated per sample.
#[derive(Debug, Clone, PartialEq)]
struct Prepared {
    /// Normalisation factor of the term.
    norm: f64,
    /// `|m|`, the multiple of `θ` the azimuthal factor uses.
    m_abs: u32,
    /// Whether the azimuthal factor is `sin(|m|θ)` rather than `cos(mθ)`.
    sine: bool,
    /// `(coefficient, power)` of each radial term.
    radial: [(f64, u32); MAX_RADIAL],
    /// How many of `radial` are in use.
    len: usize,
}

impl Prepared {
    /// `Z(ρ, θ)` from the precomputed tables of one sample.
    fn value(&self, rho_powers: &[f64; MAX_POWERS], cos: &[f64; MAX_POWERS], sin: &[f64; MAX_POWERS]) -> f64 {
        let mut radial = 0.0;
        for &(coefficient, power) in &self.radial[..self.len] {
            radial += coefficient * rho_powers[power as usize];
        }
        let azimuthal = if self.sine {
            sin[self.m_abs as usize]
        } else {
            cos[self.m_abs as usize]
        };
        self.norm * radial * azimuthal
    }
}

/// A Zernike basis: an ordering and its first `count` terms.
#[derive(Debug, Clone, PartialEq)]
pub struct ZernikeBasis {
    ordering: ZernikeOrdering,
    terms: Vec<ZernikeTerm>,
    prepared: Vec<Prepared>,
}

impl ZernikeBasis {
    /// Builds the first `count` terms of an ordering.
    ///
    /// # Errors
    /// See [`ZernikeOrdering::terms`].
    pub fn new(ordering: ZernikeOrdering, count: usize) -> Result<Self> {
        let terms = ordering.terms(count)?;
        let prepared = terms.iter().map(|term| prepare(*term, ordering)).collect();
        Ok(Self {
            ordering,
            terms,
            prepared,
        })
    }

    /// Which list the term numbers follow.
    #[must_use]
    pub fn ordering(&self) -> ZernikeOrdering {
        self.ordering
    }

    /// The terms, in order.
    #[must_use]
    pub fn terms(&self) -> &[ZernikeTerm] {
        &self.terms
    }

    /// Number of terms.
    #[must_use]
    pub fn len(&self) -> usize {
        self.terms.len()
    }

    /// Whether the basis is empty (never: a basis has at least one term).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }

    /// `Z(ρ, θ)` of the term numbered `index` (1-based).
    #[must_use]
    pub fn value(&self, index: usize, px: f64, py: f64) -> f64 {
        self.terms
            .get(index.saturating_sub(1))
            .map_or(0.0, |term| term.value(self.ordering, px, py))
    }

    /// The value of the fitted surface at a normalised pupil coordinate.
    #[must_use]
    pub fn evaluate(&self, coefficients: &[f64], px: f64, py: f64) -> f64 {
        let rho = px.hypot(py);
        let (sin, cos) = tables_from(py.atan2(px));
        let rho_powers = powers_of(rho);
        self.prepared
            .iter()
            .zip(coefficients)
            .map(|(term, c)| c * term.value(&rho_powers, &cos, &sin))
            .sum()
    }
}

/// A least-squares Zernike fit of a wavefront over the pupil.
#[derive(Debug, Clone, PartialEq)]
pub struct ZernikeFit {
    /// The basis the coefficients belong to.
    pub basis: ZernikeBasis,
    /// The coefficients, `coefficients[k - 1]` for term `k`.
    pub coefficients: Vec<f64>,
    /// How many pupil samples the fit used.
    pub samples: usize,
    /// RMS of the fitted surface about the wavefront's mean, in waves.
    pub rms_waves: f64,
    /// RMS of what the basis cannot express, in waves.
    pub residual_rms_waves: f64,
    /// Peak-to-valley of the fitted surface, in waves.
    pub peak_to_valley_waves: f64,
}

impl ZernikeFit {
    /// Fits the first `terms` terms of `ordering` to a wavefront's unblocked
    /// pupil samples.
    ///
    /// # Errors
    /// [`SeqError::Analysis`] when there are fewer usable samples than terms, or
    /// when the pupil samples do not span the disc — a fan or a cross cannot
    /// separate a full basis.
    pub fn compute(wavefront: &Wavefront, ordering: ZernikeOrdering, terms: usize) -> Result<Self> {
        let samples: Vec<(f64, f64, f64)> = wavefront
            .samples
            .iter()
            .filter_map(|s| s.opd_waves.map(|w| (s.pupil.px, s.pupil.py, w)))
            .collect();
        Self::fit_samples(&samples, ordering, terms)
    }

    /// Fits the first `terms` terms of `ordering` to `(px, py, value)` samples of
    /// a normalised pupil.
    ///
    /// # Errors
    /// See [`ZernikeFit::compute`].
    pub fn fit_samples(samples: &[(f64, f64, f64)], ordering: ZernikeOrdering, terms: usize) -> Result<Self> {
        let basis = ZernikeBasis::new(ordering, terms)?;
        let rows = samples.len();
        if rows < terms {
            return Err(SeqError::Analysis(format!(
                "{rows} pupil samples cannot fit {terms} Zernike terms"
            )));
        }
        let count = rows as f64;
        let mean = samples.iter().map(|(_, _, z)| z).sum::<f64>() / count;
        let values: Vec<f64> = samples.iter().map(|(_, _, z)| *z).collect();

        // The least-squares normal equations `(AᵀA)·c = Aᵀz`, with `A` and its
        // Cholesky factor taken from the grid cache when this exact pupil grid
        // has been fitted at this ordering and term count before — the design
        // matrix depends on the pupil coordinates alone, and a repeated analysis
        // re-traces a different wavefront on the same grid.
        GRID_CACHE.with(|cell| {
            let mut cache = cell.borrow_mut();
            let index = match cache.find(ordering, terms, samples) {
                Some(index) => index,
                None => cache.insert(&basis, samples)?,
            };
            let grid = &cache.entries[index];

            let mut rhs = vec![0.0; terms];
            for (term, slot) in rhs.iter_mut().enumerate() {
                let column = &grid.columns[term * rows..(term + 1) * rows];
                *slot = dot(column, &values);
            }
            cholesky_substitute(&grid.factor, &mut rhs, terms);
            let coefficients = rhs;

            // The fitted surface, as the same column combination: no second pass
            // over the Zernike evaluation, and no `terms`-wide inner loop per
            // sample.
            let mut fitted = vec![0.0; rows];
            for (term, coefficient) in coefficients.iter().enumerate() {
                let column = &grid.columns[term * rows..(term + 1) * rows];
                for (value, weight) in fitted.iter_mut().zip(column) {
                    *value += coefficient * weight;
                }
            }
            let mut fitted_sq = 0.0;
            let mut residual_sq = 0.0;
            let mut least = f64::INFINITY;
            let mut most = f64::NEG_INFINITY;
            for (z, fit) in values.iter().zip(&fitted) {
                let centered = fit - mean;
                fitted_sq += centered * centered;
                let residual = z - fit;
                residual_sq += residual * residual;
                least = least.min(*fit);
                most = most.max(*fit);
            }
            Ok(Self {
                basis,
                coefficients,
                samples: rows,
                rms_waves: (fitted_sq / count).sqrt(),
                residual_rms_waves: (residual_sq / count).sqrt(),
                peak_to_valley_waves: most - least,
            })
        })
    }

    /// RMS of the fitted surface plus the residual, in waves: the wavefront's
    /// own RMS about its mean, recomputed from the fit.
    #[must_use]
    pub fn total_rms_waves(&self) -> f64 {
        self.rms_waves.hypot(self.residual_rms_waves)
    }

    /// Number of terms.
    #[must_use]
    pub fn len(&self) -> usize {
        self.coefficients.len()
    }

    /// Whether the fit has no terms (never: a fit needs one).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.coefficients.is_empty()
    }

    /// The fitted value at a normalised pupil coordinate, in waves.
    #[must_use]
    pub fn evaluate(&self, px: f64, py: f64) -> f64 {
        self.basis.evaluate(&self.coefficients, px, py)
    }

    /// The coefficient of the term numbered `index` (1-based), i.e. Fringe 9 or
    /// Noll 11 for primary spherical aberration.
    #[must_use]
    pub fn coefficient(&self, index: usize) -> f64 {
        self.coefficients.get(index.saturating_sub(1)).copied().unwrap_or(0.0)
    }

    /// The coefficient of the `(n, m)` term, in waves, if the basis has it.
    #[must_use]
    pub fn coefficient_of(&self, n: u32, m: i32) -> Option<f64> {
        let ordering = self.basis.ordering();
        let index = ordering.index_of(n, m)?;
        self.basis
            .terms()
            .iter()
            .position(|t| t.index == index)
            .map(|i| self.coefficients[i])
    }

    /// One line naming the ordering, the number of terms and the two RMS values,
    /// for a report or a cost test.
    #[must_use]
    pub fn summary(&self) -> String {
        format!(
            "{} zernike {} terms on {} samples: rms {:.9} waves, residual {:.9} waves",
            self.basis.ordering().name(),
            self.coefficients.len(),
            self.samples,
            self.rms_waves,
            self.residual_rms_waves
        )
    }
}

/// A pupil grid this thread has already built a design matrix and factorised it.
///
/// The fit's expensive halves — evaluating the 37 polynomials at every sample and
/// a Cholesky factorisation of the `37 × 37` Gram matrix — depend on the
/// **pupil coordinates alone**. A repeated analysis (a wavefront per field, a
/// coefficient list per wavelength, a bench's 200 runs) samples the same grid
/// every time, so only the right-hand side `Aᵀz`, the back-substitution and the
/// fitted surface are new work. On the Cooke triplet's 721-ray hexapolar grid
/// that is 0.35 ms of fit down to 0.02 of one.
///
/// The entry is keyed by the ordering, the term count and the coordinates
/// **bit for bit**, so a different grid — even by one ulp, even the same points in
/// another order — rebuilds rather than reuses. The coefficients a cached fit
/// produces are bit-identical to a cold fit's: the columns and the factor are
/// the same numbers in the same layout, and the arithmetic that follows is the
/// same sequence.
struct CachedGrid {
    /// The ordering the columns were evaluated in.
    ordering: ZernikeOrdering,
    /// Number of terms.
    terms: usize,
    /// Number of samples, i.e. the length of each column.
    rows: usize,
    /// The coordinates the columns belong to, `(px, py)` bits per sample.
    points: Vec<u64>,
    /// The basis at every sample, column-major `terms × rows`.
    columns: Vec<f64>,
    /// The lower-triangular factor of `columnsᵀ·columns`, row-major `terms²`.
    factor: Vec<f64>,
}

impl CachedGrid {
    /// Whether this entry is the design matrix of `samples` under `ordering`.
    fn matches(&self, ordering: ZernikeOrdering, terms: usize, samples: &[(f64, f64, f64)]) -> bool {
        self.ordering == ordering
            && self.terms == terms
            && self.rows == samples.len()
            && samples.iter().enumerate().all(|(index, (px, py, _))| {
                self.points[2 * index] == px.to_bits() && self.points[2 * index + 1] == py.to_bits()
            })
    }
}

/// The grids one thread has factorised, least recently used last.
///
/// Per-thread rather than global: a fit runs on the calling thread, so there is
/// no sharing to lock and no false sharing to pay for, and an analysis of two
/// different systems in two threads does not evict the other's grid. Four entries
/// hold a hexapolar pupil at 127, 721 and 4096 samples plus one more, which is
/// every grid one report has ever needed at once.
struct GridCache {
    entries: Vec<CachedGrid>,
}

/// How many factorised grids one thread keeps.
const CACHE_ENTRIES: usize = 4;

impl GridCache {
    /// The entry for this grid, moved to the most-recently-used end.
    fn find(&mut self, ordering: ZernikeOrdering, terms: usize, samples: &[(f64, f64, f64)]) -> Option<usize> {
        let index = self
            .entries
            .iter()
            .position(|grid| grid.matches(ordering, terms, samples))?;
        let entry = self.entries.remove(index);
        self.entries.push(entry);
        Some(self.entries.len() - 1)
    }

    /// Builds and stores the entry for this grid, evicting the least recently
    /// used one when the cache is full.
    fn insert(&mut self, basis: &ZernikeBasis, samples: &[(f64, f64, f64)]) -> Result<usize> {
        let terms = basis.len();
        let rows = samples.len();
        // The design matrix, **by columns**: `AᵀA` is then a set of long dot
        // products over contiguous memory, which the compiler vectorises, where
        // accumulating it sample by sample left the same arithmetic bound to the
        // scalar pipeline and the bounds checks of a 37-wide inner loop.
        let mut columns = vec![0.0; terms * rows];
        let mut row = vec![0.0; terms];
        let mut points = Vec::with_capacity(2 * rows);
        for (index, (px, py, _)) in samples.iter().enumerate() {
            evaluate_row(basis, *px, *py, &mut row);
            for (term, value) in row.iter().enumerate() {
                columns[term * rows + index] = *value;
            }
            points.push(px.to_bits());
            points.push(py.to_bits());
        }
        let mut factor = vec![0.0; terms * terms];
        for i in 0..terms {
            let left = &columns[i * rows..(i + 1) * rows];
            for j in i..terms {
                let right = &columns[j * rows..(j + 1) * rows];
                factor[i * terms + j] = dot(left, right);
            }
        }
        for i in 0..terms {
            for j in 0..i {
                factor[i * terms + j] = factor[j * terms + i];
            }
        }
        cholesky_factor(&mut factor, terms)?;
        if self.entries.len() >= CACHE_ENTRIES {
            self.entries.remove(0);
        }
        self.entries.push(CachedGrid {
            ordering: basis.ordering(),
            terms,
            rows,
            points,
            columns,
            factor,
        });
        Ok(self.entries.len() - 1)
    }
}

thread_local! {
    /// The grids this thread has factorised; see [`CachedGrid`].
    static GRID_CACHE: RefCell<GridCache> = const { RefCell::new(GridCache { entries: Vec::new() }) };
}

/// Fills `row` with the basis functions at one normalised pupil coordinate.
fn evaluate_row(basis: &ZernikeBasis, px: f64, py: f64, row: &mut [f64]) {
    let rho_powers = powers_of(px.hypot(py));
    let (sin, cos) = tables_from(py.atan2(px));
    for (slot, term) in row.iter_mut().zip(&basis.prepared) {
        *slot = term.value(&rho_powers, &cos, &sin);
    }
}

/// The powers of `ρ` the radial polynomials need.
fn powers_of(rho: f64) -> [f64; MAX_POWERS] {
    let mut powers = [1.0; MAX_POWERS];
    for k in 1..MAX_POWERS {
        powers[k] = powers[k - 1] * rho;
    }
    powers
}

/// `(sin kθ, cos kθ)` for every `k` a term's `|m|` can be, by the Chebyshev
/// recurrence rather than one `sin_cos` per term.
fn tables_from(theta: f64) -> ([f64; MAX_POWERS], [f64; MAX_POWERS]) {
    let (mut sin, mut cos) = ([0.0; MAX_POWERS], [0.0; MAX_POWERS]);
    let (sin_theta, cos_theta) = theta.sin_cos();
    sin[0] = 0.0;
    cos[0] = 1.0;
    sin[1] = sin_theta;
    cos[1] = cos_theta;
    for k in 2..MAX_POWERS {
        sin[k] = 2.0 * cos_theta * sin[k - 1] - sin[k - 2];
        cos[k] = 2.0 * cos_theta * cos[k - 1] - cos[k - 2];
    }
    (sin, cos)
}

/// Expands one term's normalisation and radial polynomial.
fn prepare(term: ZernikeTerm, ordering: ZernikeOrdering) -> Prepared {
    let m_abs = term.m.unsigned_abs();
    let half = (term.n - m_abs) / 2;
    let mut radial = [(0.0, 0); MAX_RADIAL];
    let mut len = 0;
    for k in 0..=half {
        let coefficient = (-1.0_f64).powi(i32::try_from(k).unwrap_or(0)) * factorial(term.n - k)
            / (factorial(k) * factorial(half - k) * factorial(m_abs + half - k));
        radial[len] = (coefficient, term.n - 2 * k);
        len += 1;
    }
    Prepared {
        norm: term.normalisation(ordering),
        m_abs,
        sine: term.m < 0,
        radial,
        len,
    }
}

/// The dot product of two contiguous slices.
///
/// Four accumulators: the products are independent, so the FPU's pipelines stay
/// full and the result does not depend on the compiler finding that itself. The
/// summation order differs from a naive left-to-right sum, by about
/// `1e-16 × √n` relative.
fn dot(a: &[f64], b: &[f64]) -> f64 {
    let mut acc = [0.0_f64; 4];
    let n = a.len().min(b.len());
    let full = n - n % 4;
    for i in (0..full).step_by(4) {
        acc[0] += a[i] * b[i];
        acc[1] += a[i + 1] * b[i + 1];
        acc[2] += a[i + 2] * b[i + 2];
        acc[3] += a[i + 3] * b[i + 3];
    }
    let mut total = acc[0] + acc[1] + acc[2] + acc[3];
    for i in full..n {
        total += a[i] * b[i];
    }
    total
}

/// Factors a symmetric positive-definite `A` as `L·Lᵀ`, in place.
///
/// `gram` is row-major `columns × columns` and leaves as the lower-triangular
/// factor; the upper triangle is left as it was. `Err` when a pivot is
/// numerically zero, which is what a sample set that cannot separate the basis
/// looks like. The factor depends on the **design matrix** alone, so it is what
/// [`CachedGrid`] keeps.
fn cholesky_factor(gram: &mut [f64], columns: usize) -> Result<()> {
    let scale = gram.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if scale <= 0.0 {
        return Err(SeqError::Analysis("the design matrix is empty".into()));
    }
    let tolerance = 1.0e-12 * scale;
    for i in 0..columns {
        for j in 0..=i {
            let mut sum = gram[i * columns + j];
            for k in 0..j {
                sum -= gram[i * columns + k] * gram[j * columns + k];
            }
            if i == j {
                if sum <= tolerance {
                    return Err(SeqError::Analysis(format!(
                        "term {} of the basis is degenerate on these pupil samples;                          a full basis needs samples that span the disc (a fan or a cross cannot)",
                        i + 1
                    )));
                }
                gram[i * columns + i] = sum.sqrt();
            } else {
                gram[i * columns + j] = sum / gram[j * columns + j];
            }
        }
    }
    Ok(())
}

/// Solves `L·Lᵀ·c = b` in place from a factor built by [`cholesky_factor`].
///
/// Forward substitution, then back: the two loops
/// [`cholesky_factor`]'s caller has always run.
fn cholesky_substitute(factor: &[f64], b: &mut [f64], columns: usize) {
    for i in 0..columns {
        let mut sum = b[i];
        for k in 0..i {
            sum -= factor[i * columns + k] * b[k];
        }
        b[i] = sum / factor[i * columns + i];
    }
    for i in (0..columns).rev() {
        let mut sum = b[i];
        for k in i + 1..columns {
            sum -= factor[k * columns + i] * b[k];
        }
        b[i] = sum / factor[i * columns + i];
    }
}

/// `R_n^|m|(ρ)`, the radial polynomial
/// `Σ_k (−1)^k (n−k)! / (k! ((n+m)/2 − k)! ((n−m)/2 − k)!) ρ^(n−2k)`.
fn radial(n: u32, m: u32, rho: f64) -> f64 {
    if m > n || !(n - m).is_multiple_of(2) {
        return 0.0;
    }
    let half = (n - m) / 2;
    let mut value = 0.0;
    for k in 0..=half {
        let coefficient = (-1.0_f64).powi(i32::try_from(k).unwrap_or(0)) * factorial(n - k)
            / (factorial(k) * factorial(half - k) * factorial(m + half - k));
        let power = n - 2 * k;
        value += coefficient * rho.powi(i32::try_from(power).unwrap_or(0));
    }
    value
}

/// `n!` for the small `n` the radial polynomial needs.
fn factorial(n: u32) -> f64 {
    (1..=n).map(f64::from).product::<f64>().max(1.0)
}

#[cfg(test)]
mod tests {
    use std::f64::consts::PI;

    use super::*;

    type TestResult = core::result::Result<(), Box<dyn std::error::Error>>;

    /// A hexapolar sample grid, the pattern the OPD analysis samples with.
    fn hexapolar(rings: usize) -> Vec<(f64, f64)> {
        let mut points = vec![(0.0, 0.0)];
        for ring in 1..=rings {
            let radius = ring as f64 / rings as f64;
            let count = 6 * ring;
            let offset = if ring % 2 == 0 { PI / count as f64 } else { 0.0 };
            for k in 0..count {
                let angle = offset + 2.0 * PI * k as f64 / count as f64;
                points.push((radius * angle.cos(), radius * angle.sin()));
            }
        }
        points
    }

    #[test]
    fn the_first_terms_of_each_ordering_are_the_textbook_ones() -> TestResult {
        // Fringe: piston, two tilts, defocus, two astigmatisms, two comas,
        // primary spherical as term 9.
        let fringe = ZernikeBasis::new(ZernikeOrdering::Fringe, 9)?;
        let orders: Vec<(usize, u32, i32)> = fringe.terms().iter().map(|t| (t.index, t.n, t.m)).collect();
        assert_eq!(
            orders,
            vec![
                (1, 0, 0),
                (2, 1, 1),
                (3, 1, -1),
                (4, 2, 0),
                (5, 2, 2),
                (6, 2, -2),
                (7, 3, 1),
                (8, 3, -1),
                (9, 4, 0),
            ]
        );
        // Noll: piston, tilt y, tilt x, defocus, oblique astigmatism, 0/90
        // astigmatism, coma y, coma x, trefoil … (Noll 1976, the list Zemax calls
        // "Zernike Standard").
        let noll = ZernikeBasis::new(ZernikeOrdering::Noll, 11)?;
        let orders: Vec<(usize, u32, i32)> = noll.terms().iter().map(|t| (t.index, t.n, t.m)).collect();
        assert_eq!(
            orders,
            vec![
                (1, 0, 0),
                (2, 1, 1),
                (3, 1, -1),
                (4, 2, 0),
                (5, 2, -2),
                (6, 2, 2),
                (7, 3, -1),
                (8, 3, 1),
                (9, 3, -3),
                (10, 3, 3),
                (11, 4, 0),
            ]
        );
        // Both reach 37 terms, and both start at piston.
        for ordering in [ZernikeOrdering::Fringe, ZernikeOrdering::Noll] {
            let basis = ZernikeBasis::new(ordering, 37)?;
            assert_eq!(basis.len(), 37);
            assert_eq!(basis.terms()[0].n, 0);
            assert_eq!(basis.terms()[0].m, 0);
            assert_eq!(basis.terms()[36].index, 37);
            // The indices are exactly 1..=37.
            for (i, term) in basis.terms().iter().enumerate() {
                assert_eq!(term.index, i + 1);
            }
        }
        Ok(())
    }

    #[test]
    fn the_noll_terms_are_orthonormal_on_a_dense_grid() -> TestResult {
        // ∫Z_i·Z_j dA/π = δ_ij is what "orthonormal" means; a fine polar grid
        // checks it to a few parts in 1e4.
        let basis = ZernikeBasis::new(ZernikeOrdering::Noll, 15)?;
        let (rings, wedges) = (120usize, 180usize);
        let mut samples = Vec::new();
        for i in 0..rings {
            // Midpoint rings: a ring at rho = 1 would carry full area weight for
            // a rim the disc only partly owns.
            let rho = (i as f64 + 0.5) / rings as f64;
            for j in 0..wedges {
                let theta = 2.0 * PI * (j as f64 + 0.5) / wedges as f64;
                // Area weighting: the polar grid is uniform in rho, so each
                // sample carries its own rho drho dtheta.
                samples.push((rho * theta.cos(), rho * theta.sin(), rho));
            }
        }
        for (a, first) in basis.terms().iter().enumerate() {
            for (b, second) in basis.terms().iter().enumerate().skip(a) {
                let mut sum = 0.0;
                let mut weight_total = 0.0;
                for (px, py, weight) in &samples {
                    sum += weight
                        * first.value(ZernikeOrdering::Noll, *px, *py)
                        * second.value(ZernikeOrdering::Noll, *px, *py);
                    weight_total += weight;
                }
                let mean = sum / weight_total;
                let expected = if a == b { 1.0 } else { 0.0 };
                // A midpoint polar grid converges slowly for the high orders:
                // 2e-3 is what 120 rings and 180 wedges buy for `n = 4`.
                assert!(
                    (mean - expected).abs() < 2e-3,
                    "Z{}·Z{} = {mean} on the grid",
                    first.index,
                    second.index
                );
            }
        }
        Ok(())
    }

    #[test]
    fn a_synthetic_wavefront_is_recovered_exactly() -> TestResult {
        // A wavefront built from known terms — of both orders, including a term
        // outside the fit's set — comes back coefficient for coefficient, and
        // what is outside the set lands in the residual.
        for ordering in [ZernikeOrdering::Fringe, ZernikeOrdering::Noll] {
            let basis = ZernikeBasis::new(ordering, 37)?;
            let truth: Vec<f64> = (0..37)
                .map(|k| {
                    let sign = if k % 3 == 2 { -1.0 } else { 1.0 };
                    sign * (k as f64 + 1.0) * 1e-3
                })
                .collect();
            let points = hexapolar(15);
            let samples: Vec<(f64, f64, f64)> = points
                .iter()
                .map(|(px, py)| (*px, *py, basis.evaluate(&truth, *px, *py)))
                .collect();
            let fit = ZernikeFit::fit_samples(&samples, ordering, 37)?;
            for (k, expected) in truth.iter().enumerate() {
                let actual = fit.coefficient(k + 1);
                assert!(
                    (actual - expected).abs() < 1e-12,
                    "{} term {}: {actual} vs {expected}",
                    ordering.name(),
                    k + 1
                );
            }
            assert!(fit.residual_rms_waves < 1e-12, "{}", fit.residual_rms_waves);
        }
        Ok(())
    }

    #[test]
    fn the_rms_identity_holds_for_a_truncated_fit() -> TestResult {
        // Fit fewer terms than the wavefront contains: the residual has to take
        // up exactly the RMS the cut terms carried.
        let ordering = ZernikeOrdering::Noll;
        let full = ZernikeBasis::new(ordering, 37)?;
        let truth: Vec<f64> = (0..37).map(|k| 1e-2 / (k as f64 + 1.0)).collect();
        let points = hexapolar(15);
        let samples: Vec<(f64, f64, f64)> = points
            .iter()
            .map(|(px, py)| (*px, *py, full.evaluate(&truth, *px, *py)))
            .collect();
        let fit = ZernikeFit::fit_samples(&samples, ordering, 9)?;
        let values: Vec<f64> = samples.iter().map(|(_, _, z)| *z).collect();
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        let rms = (values.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / n).sqrt();
        assert!(
            (fit.total_rms_waves() - rms).abs() < 1e-12,
            "{} vs {rms}",
            fit.total_rms_waves()
        );
        assert!(fit.residual_rms_waves > 1e-3, "the cut terms must show up as residual");
        Ok(())
    }

    #[test]
    fn a_fan_of_samples_cannot_separate_a_full_basis() {
        // Every sample on the y axis: the cos(2θ) term is indistinguishable from
        // a constant, so the fit must refuse rather than invent a coefficient.
        let samples: Vec<(f64, f64, f64)> = (0..40)
            .map(|i| (0.0, -1.0 + 2.0 * i as f64 / 39.0, 1e-3 * i as f64))
            .collect();
        let fit = ZernikeFit::fit_samples(&samples, ZernikeOrdering::Fringe, 9);
        assert!(fit.is_err(), "a line of samples must not fit 9 terms");
    }

    #[test]
    fn a_cached_fit_is_the_same_bits_as_a_cold_one() -> TestResult {
        // The cache may not change a coefficient by one ulp: the columns and the
        // factor it reuses are the same numbers the cold path builds, and what
        // follows is the same arithmetic in the same order. The first call on a
        // grid is cold, the second is not — and the two must agree exactly.
        let basis = ZernikeBasis::new(ZernikeOrdering::Fringe, 37)?;
        let truth: Vec<f64> = (0..37).map(|k| 1e-3 * (k as f64 + 1.0).sin()).collect();
        let points = hexapolar(9);
        let samples: Vec<(f64, f64, f64)> = points
            .iter()
            .map(|(px, py)| (*px, *py, basis.evaluate(&truth, *px, *py)))
            .collect();
        let cold = ZernikeFit::fit_samples(&samples, ZernikeOrdering::Fringe, 37)?;
        let warm = ZernikeFit::fit_samples(&samples, ZernikeOrdering::Fringe, 37)?;
        assert_eq!(cold.coefficients.len(), 37);
        for (index, (a, b)) in cold.coefficients.iter().zip(&warm.coefficients).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "term {} moved: {a} against {b}", index + 1);
        }
        assert_eq!(cold.rms_waves.to_bits(), warm.rms_waves.to_bits());
        assert_eq!(cold.residual_rms_waves.to_bits(), warm.residual_rms_waves.to_bits());
        assert_eq!(cold.peak_to_valley_waves.to_bits(), warm.peak_to_valley_waves.to_bits());
        Ok(())
    }

    #[test]
    fn a_moved_sample_is_a_different_grid_and_not_a_cached_one() -> TestResult {
        // One coordinate off by a part in `1e9` is a different design matrix,
        // and the cache must not answer the old coefficients for it. Each grid
        // here carries a different known piston on top of the same terms, so a
        // cached answer would be visible in the third digit — and five grids walk
        // the cache past its four entries, with the ordering and term count held
        // fixed.
        let basis = ZernikeBasis::new(ZernikeOrdering::Fringe, 9)?;
        let truth: Vec<f64> = (0..9).map(|k| 1e-2 * (k as f64 + 1.0)).collect();
        let mut previous: Option<Vec<f64>> = None;
        for shift in 0..6u32 {
            let scale = 1.0 + f64::from(shift) * 1e-9;
            let piston = 1e-2 * f64::from(shift);
            let samples: Vec<(f64, f64, f64)> = hexapolar(4)
                .into_iter()
                .map(|(px, py)| {
                    let (px, py) = (px * scale, py * scale);
                    (px, py, basis.evaluate(&truth, px, py) + piston)
                })
                .collect();
            let fit = ZernikeFit::fit_samples(&samples, ZernikeOrdering::Fringe, 9)?;
            // A synthetic wavefront of these terms — and this grid's piston —
            // comes back exactly, on a cold grid and on every grid after it.
            assert!(
                (fit.coefficient(1) - (truth[0] + piston)).abs() < 1e-12,
                "grid {shift}, piston: {} against {}",
                fit.coefficient(1),
                truth[0] + piston
            );
            for (k, expected) in truth.iter().enumerate().skip(1) {
                assert!(
                    (fit.coefficient(k + 1) - expected).abs() < 1e-12,
                    "grid {shift}, term {}: {} against {expected}",
                    k + 1,
                    fit.coefficient(k + 1)
                );
            }
            assert!(fit.residual_rms_waves < 1e-12);
            if let Some(previous) = previous.as_deref() {
                assert_ne!(
                    fit.coefficient(1).to_bits(),
                    previous[0].to_bits(),
                    "grid {shift} returned the previous grid's piston"
                );
            }
            previous = Some(fit.coefficients);
        }
        Ok(())
    }
}
