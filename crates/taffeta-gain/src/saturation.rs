//! Saturation: a strong pulse uses up the gain it runs through (G4).
//!
//! # The model
//!
//! A pulse of fluence `J` in a medium of saturation fluence `J_sat` obeys
//! `dJ/dz = g·J_sat·(1 − e^(−J/J_sat))` (Frantz and Nodvik, J. Appl. Phys. 34,
//! 2346 (1963)). Through a layer of small-signal gain `G₀` this gives
//!
//! ```text
//! J_out = J_sat·ln(1 + G₀·(e^(J_in/J_sat) − 1))
//! ```
//!
//! and the medium loses `J_out − J_in`. What is stored is counted as the energy
//! this wavelength can still take, `J_stored = g·J_sat` per volume. Zero means
//! transparent, not empty. A negative value is a medium that absorbs and
//! bleaches.
//!
//! # How it is solved
//!
//! Fluence belongs to an area, so light enters as **ray tubes**: triangles of
//! three rays that share an energy ([`TubePath`]). The medium is a grid of
//! cells. A pass goes through the grid layer by layer in the direction of the
//! light:
//!
//! 1. Every tube is cut into the cells of the layer at the layer's middle, and
//!    its energy is shared out by area.
//! 2. The light in a cell is averaged over the cell and amplified by the formula
//!    above, on the mean path of the tubes that cross it.
//! 3. What the light gained leaves the cell. Both sides use the same number, so
//!    no energy is made or lost, cell by cell.
//!
//! Later passes meet the grid as earlier ones left it. So passes have to be given
//! **in the order of time**.
//!
//! # Host loss inside a layer
//!
//! Half of the host's loss acts before the gain and half after it. Without a
//! loss the layers compose exactly, however many there are. With a loss the
//! result converges to `dJ/dz = g·J_sat·(1 − e^(−J/J_sat)) − α·J` with the square
//! of the layer thickness.
//!
//! # Limits
//!
//! - Cells and tubes smooth the light over their own size. Tubes should be no
//!   larger than cells, and cells small against the beam.
//! - A tube crosses the medium once per pass, from one end to the other. Light
//!   that turns round inside, such as a zigzag path, is refused.
//! - Two passes that meet in the medium at the same moment are treated as one
//!   after the other.
//! - There is no spontaneous emission, no pumping during the pulse, and no
//!   delay in emptying the lower level.

use taffeta_core::Vec3;

use crate::error::{GainError, Result, positive};
use crate::medium::{GainMedium, GainModel};
use crate::pump::VoxelGrid;

/// Photon energy times wavelength, `h·c` in J·nm.
const HC_J_NM: f64 = 6.626_070_15e-34 * 299_792_458.0 * 1e9;

/// How a medium saturates, and the cells its stored energy is kept in.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Saturation {
    /// Saturation fluence in J/mm², a hundredth of the value in J/cm². `None`
    /// takes `hν/(σ_e + σ_a)` from the cross sections of a spectral medium.
    pub fluence_j_per_mm2: Option<f64>,
    /// Corner of the grid with the smallest coordinates, mm.
    pub corner_mm: Vec3,
    /// Size of one cell, mm. The layers lie across the element's `z`.
    pub cell_mm: Vec3,
    /// Cells along `x`, `y` and `z`.
    pub counts: [usize; 3],
}

impl Saturation {
    pub(crate) fn validate(&self, model: &GainModel) -> Result<()> {
        if let Some(fluence) = self.fluence_j_per_mm2 {
            positive(fluence, "the saturation fluence")?;
        }
        match model {
            GainModel::PerPass { .. } => {
                return Err(GainError::Unsupported(
                    "a constant factor per pass cannot saturate; give a gain per mm".into(),
                ));
            }
            GainModel::SmallSignal { .. } if self.fluence_j_per_mm2.is_none() => {
                return Err(GainError::InvalidParameter(
                    "a gain without cross sections needs a saturation fluence".into(),
                ));
            }
            _ => {}
        }
        // The grid checks its own box.
        VoxelGrid::sampled(self.corner_mm, self.cell_mm, self.counts, |_| 0.0).map(|_| ())
    }
}

/// One tube's way through the medium: where its three corner rays enter and
/// leave, in the element's frame.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TubePath {
    /// Entry points of the corner rays.
    pub from: [Vec3; 3],
    /// Exit points, in the same order.
    pub to: [Vec3; 3],
}

/// What one pass did.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PassReport {
    /// Energy entering the medium, J.
    pub input: f64,
    /// Energy leaving it, J.
    pub output: f64,
    /// Energy the light took from the store, J. Negative if it was absorbed.
    pub extracted: f64,
    /// Energy the host absorbed, J.
    pub absorbed: f64,
    /// Highest fluence of the light in a cell, on either side of the cell and
    /// across the light, J/mm².
    pub peak_fluence: f64,
}

impl PassReport {
    fn add(&mut self, other: &Self) {
        self.input += other.input;
        self.output += other.output;
        self.extracted += other.extracted;
        self.absorbed += other.absorbed;
        self.peak_fluence = self.peak_fluence.max(other.peak_fluence);
    }

    /// The sum over the time slices of a pulse. The fluences add up too.
    #[must_use]
    pub fn total(slices: &[Self]) -> Self {
        let mut sum = Self::default();
        for slice in slices {
            sum.add(slice);
        }
        sum
    }
}

/// A medium with a store of energy that light can use up.
#[derive(Debug, Clone, PartialEq)]
pub struct Amplifier {
    /// Extractable energy per cell, J/mm³.
    stored: VoxelGrid,
    saturation_fluence: f64,
    loss_per_mm: f64,
}

/// A piece of a tube in a cell of the current layer.
struct Piece {
    tube: usize,
    /// `None` outside the grid.
    cell: Option<usize>,
    share: f64,
}

impl Amplifier {
    /// A store given cell by cell in J/mm³, with the host's loss per mm.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a saturation fluence that is not
    /// positive, or a loss that is negative or not finite.
    pub fn new(stored_j_per_mm3: VoxelGrid, saturation_fluence_j_per_mm2: f64, loss_per_mm: f64) -> Result<Self> {
        positive(saturation_fluence_j_per_mm2, "the saturation fluence")?;
        if !(loss_per_mm.is_finite() && loss_per_mm >= 0.0) {
            return Err(GainError::InvalidParameter(format!(
                "the host loss must be finite and not negative, got {loss_per_mm} per mm"
            )));
        }
        Ok(Self {
            stored: stored_j_per_mm3,
            saturation_fluence: saturation_fluence_j_per_mm2,
            loss_per_mm,
        })
    }

    /// The freshly pumped store of a saturating medium, for one wavelength and a
    /// host of extinction coefficient `k`.
    ///
    /// Each cell holds the mean of `g·J_sat`, by three Gauss points per axis.
    ///
    /// # Errors
    /// [`GainError::Unsupported`] if the medium has no [`Saturation`], and as
    /// [`GainMedium::pass`].
    pub fn pumped(medium: &GainMedium, wavelength_nm: f64, k: f64) -> Result<Self> {
        let Some(saturation) = medium.saturation() else {
            return Err(GainError::Unsupported("the medium does not saturate".into()));
        };
        positive(wavelength_nm, "the wavelength")?;
        let fluence = match (saturation.fluence_j_per_mm2, medium.model()) {
            (Some(fluence), _) => fluence,
            (None, GainModel::Spectral { cross_sections, .. }) => {
                let sigma = cross_sections.at(wavelength_nm)?;
                HC_J_NM
                    / wavelength_nm
                    / positive(
                        sigma.emission_mm2 + sigma.absorption_mm2,
                        "the sum of the cross sections",
                    )?
            }
            (None, _) => {
                return Err(GainError::InvalidParameter(
                    "a gain without cross sections needs a saturation fluence".into(),
                ));
            }
        };
        let loss = medium.host_loss().per_mm(k, wavelength_nm);
        if loss < 0.0 {
            return Err(GainError::Unsupported(
                "a host with a negative extinction coefficient would amplify without using up the store".into(),
            ));
        }
        const GAUSS: [(f64, f64); 3] = [
            (-0.387_298_334_620_741_7, 5.0 / 18.0),
            (0.0, 4.0 / 9.0),
            (0.387_298_334_620_741_7, 5.0 / 18.0),
        ];
        let cell = saturation.cell_mm;
        let mut failed = None;
        let stored = VoxelGrid::sampled(saturation.corner_mm, cell, saturation.counts, |centre| {
            let mut mean = 0.0;
            for (x, u) in GAUSS {
                for (y, v) in GAUSS {
                    for (z, w) in GAUSS {
                        let point = centre + Vec3::new(x * cell.x, y * cell.y, z * cell.z);
                        match medium.gain_per_mm(&point, wavelength_nm) {
                            Ok(g) => mean += u * v * w * g,
                            Err(error) => failed = Some(error),
                        }
                    }
                }
            }
            mean * fluence
        })?;
        failed.map_or(Ok(()), Err)?;
        Self::new(stored, fluence, loss)
    }

    /// The extractable energy per cell, J/mm³.
    #[must_use]
    pub fn stored(&self) -> &VoxelGrid {
        &self.stored
    }

    /// The extractable energy of all cells, J.
    #[must_use]
    pub fn stored_energy(&self) -> f64 {
        let cell = self.stored.cell();
        self.stored.values().iter().sum::<f64>() * cell.x * cell.y * cell.z
    }

    /// The saturation fluence, J/mm².
    #[must_use]
    pub fn saturation_fluence(&self) -> f64 {
        self.saturation_fluence
    }

    /// Sends a pulse through once. `energies` holds one energy per tube, in J,
    /// and is replaced by what comes out.
    ///
    /// # Errors
    /// As [`Self::pass_in_time`].
    pub fn pass(&mut self, tubes: &[TubePath], energies: &mut [f64]) -> Result<PassReport> {
        let mut slices = [energies.to_vec()];
        let report = self.pass_in_time(tubes, &mut slices)?;
        energies.copy_from_slice(&slices[0]);
        Ok(report[0])
    }

    /// Sends a pulse through once that is cut into slices of time, the first one
    /// leading. Each slice has one energy per tube and meets what the ones before
    /// it left.
    ///
    /// This shows how the front takes more than the tail. The sum over the slices
    /// is the uncut pulse exactly while every tube stays inside one column of
    /// cells. Tubes that straddle cells mix the light of their neighbours, a
    /// little differently for front and tail; that difference goes with the size
    /// of the cells, like the smoothing itself.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if a slice does not have one finite,
    /// non-negative energy per tube, or a point is not finite.
    /// [`GainError::Unsupported`] if the corner rays do not all run the same way
    /// along `z`. The store is unchanged after an error.
    pub fn pass_in_time(&mut self, tubes: &[TubePath], slices: &mut [Vec<f64>]) -> Result<Vec<PassReport>> {
        for energies in slices.iter() {
            if energies.len() != tubes.len() || !energies.iter().all(|e| e.is_finite() && *e >= 0.0) {
                return Err(GainError::InvalidParameter(format!(
                    "{} tubes need one finite, non-negative energy each",
                    tubes.len()
                )));
            }
        }
        let forward = one_way(tubes)?;
        let mut reports: Vec<PassReport> = slices
            .iter()
            .map(|energies| PassReport {
                input: energies.iter().sum(),
                ..PassReport::default()
            })
            .collect();

        let [nx, ny, nz] = self.stored.counts();
        let (cell, corner) = (self.stored.cell(), self.stored.corner());
        let reach = tubes.iter().flat_map(|t| t.from.iter().chain(&t.to)).map(|p| p.z);
        let (low, high) = reach.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), z| (a.min(z), b.max(z)));
        #[allow(clippy::cast_precision_loss)]
        let wall = |layer: usize| corner.z + layer as f64 * cell.z;

        // The grid's layers, and one passive stretch on either side of them for
        // the part of the medium the grid does not cover.
        let mut layers: Vec<(f64, f64, Option<usize>)> = Vec::with_capacity(nz + 2);
        layers.push((low.min(wall(0)), wall(0), None));
        layers.extend((0..nz).map(|k| (wall(k), wall(k + 1), Some(k))));
        layers.push((wall(nz), high.max(wall(nz)), None));
        if !forward {
            layers.reverse();
        }

        let mut pieces = Vec::new();
        let mut runs = vec![Run::default(); tubes.len()];
        for (start, end, layer) in layers {
            if end <= start {
                continue;
            }
            pieces.clear();
            for (index, tube) in tubes.iter().enumerate() {
                runs[index] = tube.run(start, end);
                if let Some(k) = layer
                    && runs[index].path > 0.0
                {
                    let base = k * nx * ny;
                    share_out(&runs[index].triangle, (corner, cell), (nx, ny), |at, share| {
                        pieces.push(Piece {
                            tube: index,
                            cell: at.map(|c| c + base),
                            share,
                        });
                    });
                }
            }
            for (energies, report) in slices.iter_mut().zip(&mut reports) {
                self.lose(&runs, energies, report);
                if layer.is_some() {
                    self.amplify(&pieces, &runs, energies, report);
                }
                self.lose(&runs, energies, report);
            }
        }
        for (energies, report) in slices.iter().zip(&mut reports) {
            report.output = energies.iter().sum();
        }
        Ok(reports)
    }

    /// Half of the host's loss in one layer.
    fn lose(&self, runs: &[Run], energies: &mut [f64], report: &mut PassReport) {
        if self.loss_per_mm == 0.0 {
            return;
        }
        for (energy, run) in energies.iter_mut().zip(runs) {
            let lost = -*energy * (-0.5 * self.loss_per_mm * run.path).exp_m1();
            *energy -= lost;
            report.absorbed += lost;
        }
    }

    /// The gain of one layer.
    fn amplify(&mut self, pieces: &[Piece], runs: &[Run], energies: &mut [f64], report: &mut PassReport) {
        #[derive(Clone, Copy, Default)]
        struct Light {
            energy: f64,
            /// Energy times path, and energy times depth.
            path: f64,
            depth: f64,
        }
        let mut light = std::collections::BTreeMap::<usize, Light>::new();
        for piece in pieces {
            let (Some(cell), run) = (piece.cell, &runs[piece.tube]) else {
                continue;
            };
            let energy = energies[piece.tube] * piece.share;
            if energy > 0.0 {
                let here = light.entry(cell).or_default();
                here.energy += energy;
                here.path += energy * run.path;
                here.depth += energy * run.depth;
            }
        }
        let size = self.stored.cell();
        let mut growth = std::collections::BTreeMap::<usize, f64>::new();
        for (&cell, here) in &light {
            let path = here.path / here.energy;
            // The cell's area as the light sees it, foreshortened by its slant.
            let area = size.x * size.y * (here.depth / here.path);
            let stored = &mut self.stored.values_mut()[cell];
            let fluence = here.energy / area;
            let taken = extracted(
                *stored * path / self.saturation_fluence,
                fluence / self.saturation_fluence,
            );
            let joules = taken * self.saturation_fluence * area;
            *stored -= joules / (size.x * size.y * size.z);
            report.extracted += joules;
            report.peak_fluence = report
                .peak_fluence
                .max(fluence.max(fluence + taken * self.saturation_fluence));
            growth.insert(cell, joules / here.energy);
        }
        let before = energies.to_vec();
        for piece in pieces {
            if let Some(growth) = piece.cell.and_then(|cell| growth.get(&cell)) {
                energies[piece.tube] += before[piece.tube] * piece.share * growth;
            }
        }
        // A strong absorber may round a tube to a hair below zero.
        for energy in energies {
            *energy = energy.max(0.0);
        }
    }
}

/// `(J_out − J_in)/J_sat` for the logarithm `a` of the small-signal gain and
/// `u = J_in/J_sat`.
///
/// This is `ln(e^(−u) + e^a·(1 − e^(−u)))`, written so that it neither cancels
/// for weak light nor overflows for a strong store, and stays finite for a
/// strong absorber.
#[must_use]
pub fn extracted(a: f64, u: f64) -> f64 {
    let passed = -(-u).exp_m1();
    if a > 700.0 {
        // `e^a` would overflow.
        return a + (passed + (-u - a).exp()).ln();
    }
    let change = a.exp_m1() * passed;
    if change < -0.5 {
        ((-u).exp() + a.exp() * passed).ln()
    } else {
        change.ln_1p()
    }
}

/// A tube's run through one layer.
#[derive(Clone, Copy, Default)]
struct Run {
    /// Length along the light, and along `z`, mm.
    path: f64,
    depth: f64,
    /// The tube's section in the middle of its run.
    triangle: [[f64; 2]; 3],
}

impl TubePath {
    /// The part of the tube between two planes `z = start` and `z = end`.
    fn run(&self, start: f64, end: f64) -> Run {
        let mut run = Run::default();
        for corner in 0..3 {
            let (from, to) = (self.from[corner], self.to[corner]);
            let total = to - from;
            let (low, high) = (from.z.min(to.z).max(start), from.z.max(to.z).min(end));
            let depth = (high - low).max(0.0);
            run.depth += depth / 3.0;
            run.path += depth * total.norm() / total.z.abs() / 3.0;
            let middle = 0.5 * (start + end);
            let middle = if depth > 0.0 {
                0.5 * (low + high)
            } else {
                middle.clamp(from.z.min(to.z), from.z.max(to.z))
            };
            let point = from + total * ((middle - from.z) / total.z);
            run.triangle[corner] = [point.x, point.y];
        }
        run
    }
}

/// Whether the light runs along `+z`; an error unless all of it runs one way.
fn one_way(tubes: &[TubePath]) -> Result<bool> {
    let mut forward = None;
    for tube in tubes {
        for (from, to) in tube.from.iter().zip(&tube.to) {
            if !from.iter().chain(to.iter()).all(|v| v.is_finite()) {
                return Err(GainError::InvalidParameter(
                    "a tube has a corner that is not finite".into(),
                ));
            }
            let up = to.z > from.z;
            if to.z == from.z || forward.is_some_and(|f| f != up) {
                return Err(GainError::Unsupported(
                    "the light of one pass must cross the saturating medium from one end to the other along z".into(),
                ));
            }
            forward = Some(up);
        }
    }
    Ok(forward.unwrap_or(true))
}

/// Shares a triangle out over the cells of a layer: `visit(cell, share)`, with
/// `None` for the part outside the grid. The shares add up to one.
fn share_out(
    triangle: &[[f64; 2]; 3],
    (corner, cell): (Vec3, Vec3),
    (nx, ny): (usize, usize),
    mut visit: impl FnMut(Option<usize>, f64),
) {
    // In units of cells.
    let points = triangle.map(|[x, y]| [(x - corner.x) / cell.x, (y - corner.y) / cell.y]);
    let area = polygon_area(&points);
    let span = |axis: usize, count: usize| {
        let low = points.iter().map(|p| p[axis]).fold(f64::INFINITY, f64::min);
        let high = points.iter().map(|p| p[axis]).fold(f64::NEG_INFINITY, f64::max);
        #[allow(clippy::cast_precision_loss)]
        let limit = count as f64;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        (
            low.floor().clamp(0.0, limit) as usize,
            high.ceil().clamp(0.0, limit) as usize,
        )
    };
    // A focus has no area: all of it is in the cell of its centre.
    let extent = points
        .iter()
        .flat_map(|p| [(p[0] - points[0][0]).abs(), (p[1] - points[0][1]).abs()])
        .fold(0.0, f64::max);
    if area <= 1e-12 * extent * extent || area < 1e-280 {
        let centre = [0, 1].map(|axis| points.iter().map(|p| p[axis]).sum::<f64>() / 3.0);
        #[allow(clippy::cast_precision_loss)]
        let inside = centre[0] >= 0.0 && centre[0] < nx as f64 && centre[1] >= 0.0 && centre[1] < ny as f64;
        #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
        visit(inside.then(|| centre[0] as usize + nx * centre[1] as usize), 1.0);
        return;
    }
    let ((left, right), (bottom, top)) = (span(0, nx), span(1, ny));
    let (mut row, mut piece, mut spare) = (Vec::new(), Vec::new(), Vec::new());
    let mut inside = 0.0;
    for j in bottom..top {
        #[allow(clippy::cast_precision_loss)]
        clip(&points, 1, j as f64, &mut spare, &mut row);
        if row.is_empty() {
            continue;
        }
        for i in left..right {
            #[allow(clippy::cast_precision_loss)]
            clip(&row, 0, i as f64, &mut spare, &mut piece);
            let share = polygon_area(&piece) / area;
            if share > 0.0 {
                inside += share;
                visit(Some(i + nx * j), share);
            }
        }
    }
    let outside = 1.0 - inside;
    if outside > 1e-14 {
        visit(None, outside);
    }
}

/// The part of a convex polygon between `low` and `low + 1` along an axis.
fn clip(polygon: &[[f64; 2]], axis: usize, low: f64, spare: &mut Vec<[f64; 2]>, out: &mut Vec<[f64; 2]>) {
    let half = |input: &[[f64; 2]], output: &mut Vec<[f64; 2]>, wall: f64, side: f64| {
        output.clear();
        for (i, &here) in input.iter().enumerate() {
            let next = input[(i + 1) % input.len()];
            let (a, b) = (side * (here[axis] - wall), side * (next[axis] - wall));
            if a >= 0.0 {
                output.push(here);
            }
            if (a > 0.0 && b < 0.0) || (a < 0.0 && b > 0.0) {
                let t = a / (a - b);
                let mut cut = [here[0] + t * (next[0] - here[0]), here[1] + t * (next[1] - here[1])];
                cut[axis] = wall;
                output.push(cut);
            }
        }
    };
    half(polygon, spare, low, 1.0);
    half(spare, out, low + 1.0, -1.0);
}

fn polygon_area(polygon: &[[f64; 2]]) -> f64 {
    let Some(&[x0, y0]) = polygon.first() else {
        return 0.0;
    };
    polygon
        .windows(2)
        .map(|w| (w[0][0] - x0) * (w[1][1] - y0) - (w[1][0] - x0) * (w[0][1] - y0))
        .sum::<f64>()
        .abs()
        * 0.5
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn the_extraction_formula_holds_at_both_ends_and_across_its_switch() {
        // Against the textbook form where that one is well-conditioned.
        for a in [-2.0, -0.3, 0.4, 0.999, 1.001, 3.0, 8.0] {
            for u in [0.05, 0.7, 3.0, 9.0_f64] {
                let want = (1.0 + f64::exp(a) * (u.exp() - 1.0)).ln() - u;
                assert!(
                    (extracted(a, u) - want).abs() < 1e-14 * (1.0 + want.abs() + u),
                    "{a} {u}"
                );
            }
        }
        // Weak light sees G₀ − 1; strong light takes all there is.
        assert!((extracted(2.0, 1e-9) / 1e-9 - 2f64.exp_m1()).abs() < 1e-6);
        assert!((extracted(0.5, 1e-300) / 1e-300 - 0.5f64.exp_m1()).abs() < 1e-14);
        assert_eq!(extracted(2.0, 800.0), 2.0);
        assert!((extracted(-2.0, 800.0) + 2.0).abs() < 1e-15);
        // No digits lost for weak light in a strong store.
        assert!((extracted(5.0, 1e-13) / 1e-13 - 5f64.exp_m1()).abs() < 1e-8);
        // An absorber that neither the light nor the dopant opens.
        assert!((extracted(-40.0, 40.0) + 40.0 - 2f64.ln()).abs() < 1e-14);
        // Past the overflow of e^a, and no step where the branch changes.
        assert!((extracted(900.0, 1e-3) - 900.0 - (-(-1e-3f64).exp_m1()).ln()).abs() < 1e-12);
        assert!((extracted(700.0 + 1e-9, 0.1) - extracted(700.0, 0.1) - 1e-9).abs() < 1e-12);
    }

    #[test]
    fn a_triangle_is_shared_out_without_a_rest() {
        let (corner, cell) = (Vec3::new(-1.0, -1.0, 0.0), Vec3::new(0.5, 0.25, 1.0));
        let mut inside = 0.0;
        let triangle = [[-0.9, -0.8], [0.7, -0.6], [0.1, 0.95]];
        share_out(&triangle, (corner, cell), (4, 8), |at, share| {
            assert!(at.is_some());
            inside += share;
        });
        assert!((inside - 1.0).abs() < 1e-14);
        // Half of a triangle that is symmetric about the grid's edge is outside.
        let (mut inside, mut outside) = (0.0, 0.0);
        share_out(
            &[[0.5, 0.0], [1.5, 0.0], [1.0, 0.7]],
            (corner, cell),
            (4, 8),
            |at, share| {
                if at.is_some() {
                    inside += share;
                } else {
                    outside += share;
                }
            },
        );
        assert!((inside - 0.5).abs() < 1e-14 && (outside - 0.5).abs() < 1e-14);
        // A focus lands in one cell, or outside.
        let mut seen = Vec::new();
        share_out(&[[0.1, 0.1]; 3], (corner, cell), (4, 8), |at, share| {
            seen.push((at, share))
        });
        share_out(&[[5.0, 0.1]; 3], (corner, cell), (4, 8), |at, share| {
            seen.push((at, share))
        });
        assert_eq!(seen, [(Some(2 + 4 * 4), 1.0), (None, 1.0)]);
    }
}
