//! A pulse that uses up the gain it runs through: saturation in a sequential
//! system (model G4 of [`taffeta_gain`]).
//!
//! Saturation depends on the light of the whole beam at one place, so rays cannot
//! be traced one by one. A [`Pulse`] is a bundle of rays with a mesh of triangles
//! over it, and an energy per triangle. [`amplify`] traces every ray once, which
//! fixes the geometry, and then takes the pumped crossings one after the other in
//! the order the light meets them. Each crossing changes the store
//! ([`Amplifier`]) that the next one finds. Between crossings every triangle
//! loses what its corner rays lose at the surfaces.
//!
//! The energy ledger is `input + extracted = output + absorbed + surfaces +
//! clipped`.
//!
//! The limits are those of [`taffeta_gain::saturation`] and
//! [`gain`](crate::gain), and these:
//!
//! - Every pumped element has to saturate. Give one that hardly does a large
//!   saturation fluence.
//! - A triangle ends as a whole where the first of its corner rays is stopped. So
//!   an aperture cuts the beam to the size of the triangles.
//! - All rays have to meet the pumped gaps in the same order.

use taffeta_core::irradiance::TubeMesh;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Ray, Vec3};
use taffeta_gain::{Amplifier, GainError, PassReport, TubePath};

use crate::error::Result;
use crate::gain::{GainPass, SystemGain, medium_row, polarized_paths, scalar_paths};
use crate::system::ResolvedSystem;

fn invalid<T>(what: impl Into<String>) -> Result<T> {
    Err(GainError::InvalidParameter(what.into()).into())
}

/// A pulse as a bundle of rays with energies on the triangles between them.
#[derive(Debug, Clone)]
pub struct Pulse {
    rays: Vec<Ray>,
    triangles: Vec<[usize; 3]>,
    /// Joules per triangle, for every slice of time.
    slices: Vec<Vec<f64>>,
    state: Option<JonesVector>,
}

impl Pulse {
    /// A pulse whose fluence at the start points of the rays is `fluence`, in
    /// J/mm² across the light.
    ///
    /// Each triangle gets its area across the light times the mean of the fluence
    /// at the middles of its edges. The energies of the rays themselves are not
    /// used.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] if the mesh does not fit the rays, the
    /// rays differ in wavelength, or the fluence is negative or not finite.
    pub fn new(rays: Vec<Ray>, mesh: &TubeMesh, fluence: impl Fn(&Vec3) -> f64) -> Result<Self> {
        Self::meshed(rays, mesh, |rays, [a, b, c]| {
            let middle = |p: usize, q: usize| fluence(&((rays[p].origin + rays[q].origin) * 0.5));
            (middle(a, b) + middle(b, c) + middle(c, a)) / 3.0
        })
    }

    /// The same from one value of the fluence per ray. Each triangle gets the mean
    /// of its corners.
    ///
    /// # Errors
    /// As [`Self::new`], and if there is not one value per ray.
    pub fn sampled(rays: Vec<Ray>, mesh: &TubeMesh, fluence: &[f64]) -> Result<Self> {
        if fluence.len() != rays.len() {
            return invalid(format!("{} fluences do not fit {} rays", fluence.len(), rays.len()));
        }
        Self::meshed(rays, mesh, |_, corners| {
            corners.iter().map(|&v| fluence[v]).sum::<f64>() / 3.0
        })
    }

    fn meshed(rays: Vec<Ray>, mesh: &TubeMesh, mean: impl Fn(&[Ray], [usize; 3]) -> f64) -> Result<Self> {
        if mesh.n_vertices() != rays.len() || mesh.triangles().is_empty() {
            return invalid(format!(
                "a mesh of {} vertices and {} triangles does not fit {} rays",
                mesh.n_vertices(),
                mesh.triangles().len(),
                rays.len()
            ));
        }
        #[allow(clippy::float_cmp)]
        if rays.iter().any(|r| r.wavelength_nm != rays[0].wavelength_nm) {
            return invalid("all rays of a pulse need the same wavelength");
        }
        let triangles: Vec<[usize; 3]> = mesh.triangles().iter().map(|t| t.map(|v| v as usize)).collect();
        let mut energies = Vec::with_capacity(triangles.len());
        for &corners in &triangles {
            let [a, b, c] = corners.map(|v| rays[v].origin);
            let along = corners.iter().map(|&v| rays[v].direction).sum::<Vec3>().normalize();
            let area = 0.5 * (b - a).cross(&(c - a)).dot(&along).abs();
            let mean = mean(&rays, corners);
            let energy: f64 = area * mean;
            if !(energy.is_finite() && energy >= 0.0) {
                return invalid(format!(
                    "the fluence of a pulse must be finite and not negative, got {mean}"
                ));
            }
            energies.push(energy);
        }
        Ok(Self {
            rays,
            triangles,
            slices: vec![energies],
            state: None,
        })
    }

    /// The same shape scaled to a total energy in J.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for a negative or infinite energy, or a
    /// pulse without any.
    pub fn with_energy(mut self, joules: f64) -> Result<Self> {
        let scale = joules / self.energy();
        if !(scale.is_finite() && scale >= 0.0) {
            return invalid(format!("a pulse cannot be scaled to {joules} J"));
        }
        self.slices.iter_mut().flatten().for_each(|e| *e *= scale);
        Ok(self)
    }

    /// Light in one state of polarization. The surfaces then take what they take
    /// from this state. Without it they act on unpolarized light, afresh at each
    /// one, as in [`trace`](crate::trace::trace).
    #[must_use]
    pub fn with_state(mut self, state: JonesVector) -> Self {
        self.state = Some(state);
        self
    }

    /// Cuts the pulse into slices of time, the leading one first, with energies
    /// in proportion to `shares`.
    ///
    /// # Errors
    /// [`GainError::InvalidParameter`] for shares that are negative, not finite
    /// or all zero.
    pub fn in_time(mut self, shares: &[f64]) -> Result<Self> {
        let sum: f64 = shares.iter().sum();
        if !(sum.is_finite() && sum > 0.0 && shares.iter().all(|s| *s >= 0.0)) {
            return invalid("the shares of a pulse in time must be finite, not negative and not all zero");
        }
        let whole: Vec<f64> = (0..self.triangles.len())
            .map(|t| self.slices.iter().map(|s| s[t]).sum())
            .collect();
        self.slices = shares
            .iter()
            .map(|share| whole.iter().map(|e| e * share / sum).collect())
            .collect();
        Ok(self)
    }

    /// Total energy, J.
    #[must_use]
    pub fn energy(&self) -> f64 {
        self.slices.iter().flatten().sum()
    }

    /// The rays at the corners of the triangles.
    #[must_use]
    pub fn rays(&self) -> &[Ray] {
        &self.rays
    }

    /// The triangles, as indices into [`Self::rays`].
    #[must_use]
    pub fn triangles(&self) -> &[[usize; 3]] {
        &self.triangles
    }

    /// Joules per triangle, for every slice of time.
    #[must_use]
    pub fn slices(&self) -> &[Vec<f64>] {
        &self.slices
    }
}

/// One crossing of a pumped element by the whole beam.
#[derive(Debug, Clone, PartialEq)]
pub struct AmplifiedPass {
    /// The surface the crossing started from.
    pub gap: usize,
    /// The element, as an index into [`SystemGain::elements`].
    pub element: usize,
    /// What it did, for every slice of time.
    pub slices: Vec<PassReport>,
}

impl AmplifiedPass {
    /// The sum over the slices of time.
    #[must_use]
    pub fn total(&self) -> PassReport {
        PassReport::total(&self.slices)
    }
}

/// What came out of [`amplify`]. All energies in J.
#[derive(Debug, Clone)]
pub struct AmplifiedPulse {
    /// The crossings in the order of time.
    pub passes: Vec<AmplifiedPass>,
    /// Energy per triangle behind the last surface, for every slice of time. Zero
    /// where a triangle was stopped.
    pub slices: Vec<Vec<f64>>,
    /// The corner rays behind the last surface, `None` where one was stopped.
    /// Each has a third of the energy of every triangle around it, in all slices
    /// together.
    pub rays: Vec<Option<Ray>>,
    /// Energy that went in.
    pub input: f64,
    /// Energy that came out.
    pub output: f64,
    /// Energy taken from the pumped elements.
    pub extracted: f64,
    /// Energy the hosts of the pumped elements absorbed.
    pub absorbed: f64,
    /// Energy that left the path at surfaces. In a system with bulk absorption
    /// this includes what the media between the pumped elements absorbed.
    pub surfaces: f64,
    /// Energy of triangles that were stopped because a corner ray was.
    pub clipped: f64,
}

/// The freshly pumped stores of all elements of `gain`, in their order.
///
/// # Errors
/// [`SeqError::Gain`](crate::SeqError::Gain) if an element does not saturate, if
/// its gaps are filled with hosts that absorb differently, and as
/// [`Amplifier::pumped`].
pub fn pumped_stores(system: &ResolvedSystem, gain: &SystemGain, wavelength_nm: f64) -> Result<Vec<Amplifier>> {
    gain.check(system)?;
    let mut stores = Vec::with_capacity(gain.elements().len());
    for (number, element) in gain.elements().iter().enumerate() {
        let mut hosts = (0..system.len())
            .filter(|&gap| gain.element_in(gap) == Some(number))
            .map(|gap| {
                let host = medium_row(system, gap).map_or(system.object(), |row| &system.surfaces()[row].medium_after);
                system.host_extinction(host, wavelength_nm)
            });
        let k = hosts.next().unwrap_or(0.0);
        #[allow(clippy::float_cmp)]
        if hosts.any(|other| other != k) {
            return invalid(format!("the gaps of '{}' have different hosts", element.name));
        }
        stores.push(Amplifier::pumped(&element.medium, wavelength_nm, k)?);
    }
    Ok(stores)
}

/// Sends a pulse through a system whose pumped elements saturate.
///
/// `stores` holds one store per element of `gain`, as [`pumped_stores`] makes
/// them, and is left as the pulse leaves it. So a second pulse finds what the
/// first one did not take. Nothing is pumped back in between.
///
/// # Errors
/// [`SeqError::Gain`](crate::SeqError::Gain) for what the [module](self) and
/// [`gain`](crate::gain) refuse, and as [`trace`](crate::trace::trace). The
/// stores are unchanged after an error.
pub fn amplify(
    system: &ResolvedSystem,
    pulse: &Pulse,
    gain: &SystemGain,
    stores: &mut [Amplifier],
) -> Result<AmplifiedPulse> {
    if stores.len() != gain.elements().len() {
        return invalid(format!(
            "{} stores do not fit {} pumped elements",
            stores.len(),
            gain.elements().len()
        ));
    }
    let paths = pulse
        .rays
        .iter()
        .map(|ray| CornerPath::new(system, ray, pulse.state.as_ref(), gain))
        .collect::<Result<Vec<_>>>()?;
    let crossings = same_order(&paths)?;

    let mut next = stores.to_vec();
    let mut slices = pulse.slices.clone();
    let mut out = AmplifiedPulse {
        passes: Vec::with_capacity(crossings.len()),
        slices: Vec::new(),
        rays: Vec::new(),
        input: pulse.energy(),
        output: 0.0,
        extracted: 0.0,
        absorbed: 0.0,
        surfaces: 0.0,
        clipped: 0.0,
    };
    let mut live: Vec<usize> = (0..pulse.triangles.len()).collect();
    for (number, &(gap, element)) in crossings.iter().enumerate() {
        live = to_next(&pulse.triangles, live, &mut slices, &mut out, |corner| {
            paths[corner].legs.get(number).map(|leg| leg.0)
        });
        let frame = &gain.elements()[element].frame;
        let tubes: Vec<TubePath> = live
            .iter()
            .map(|&t| {
                let legs = pulse.triangles[t].map(|corner| paths[corner].legs[number].1);
                TubePath {
                    from: legs.map(|leg| frame.to_local_point(leg.from)),
                    to: legs.map(|leg| frame.to_local_point(leg.to)),
                }
            })
            .collect();
        let mut inside: Vec<Vec<f64>> = slices.iter().map(|s| live.iter().map(|&t| s[t]).collect()).collect();
        let reports = next[element].pass_in_time(&tubes, &mut inside)?;
        for (slice, energies) in slices.iter_mut().zip(&inside) {
            for (&t, energy) in live.iter().zip(energies) {
                slice[t] = *energy;
            }
        }
        for report in &reports {
            out.extracted += report.extracted;
            out.absorbed += report.absorbed;
        }
        out.passes.push(AmplifiedPass {
            gap,
            element,
            slices: reports,
        });
    }
    to_next(&pulse.triangles, live, &mut slices, &mut out, |corner| {
        paths[corner].exit.map(|exit| exit.0)
    });

    out.output = slices.iter().flatten().sum();
    if !(out.output.is_finite() && out.extracted.is_finite()) {
        return Err(GainError::Diverges("the energy of the pulse is no longer a finite number".into()).into());
    }
    let mut share = vec![0.0; pulse.rays.len()];
    for slice in &slices {
        for (corners, energy) in pulse.triangles.iter().zip(slice) {
            for &corner in corners {
                share[corner] += energy / 3.0;
            }
        }
    }
    out.rays = paths
        .iter()
        .zip(share)
        .map(|(path, energy)| path.exit.map(|(_, ray)| Ray { energy, ..ray }))
        .collect();
    out.slices = slices;
    stores.clone_from_slice(&next);
    Ok(out)
}

/// Takes the triangles from one crossing to the next, or to the exit. `kept` is
/// the part of the light a corner ray keeps on the way, `None` if it was stopped.
fn to_next(
    triangles: &[[usize; 3]],
    mut live: Vec<usize>,
    slices: &mut [Vec<f64>],
    out: &mut AmplifiedPulse,
    kept: impl Fn(usize) -> Option<f64>,
) -> Vec<usize> {
    live.retain(|&t| {
        let [a, b, c] = triangles[t].map(&kept);
        let mean = match (a, b, c) {
            (Some(a), Some(b), Some(c)) => Some((a + b + c) / 3.0),
            _ => None,
        };
        for slice in slices.iter_mut() {
            let before = slice[t];
            slice[t] = mean.map_or(0.0, |kept| before * kept);
            let lost = before - slice[t];
            if mean.is_some() {
                out.surfaces += lost;
            } else {
                out.clipped += lost;
            }
        }
        mean.is_some()
    });
    live
}

/// The way of a corner ray, without any gain.
struct CornerPath {
    /// The crossings of pumped elements, each with the part of the light that the
    /// surfaces since the crossing before have left.
    legs: Vec<(f64, GainPass)>,
    /// The same for the ray behind the last surface; `None` if it was stopped.
    exit: Option<(f64, Ray)>,
}

impl CornerPath {
    fn new(system: &ResolvedSystem, ray: &Ray, state: Option<&JonesVector>, gain: &SystemGain) -> Result<Self> {
        let ray = Ray { energy: 1.0, ..*ray };
        let (passes, trace, start, end) = if let Some(state) = state {
            let traced = polarized_paths(system, &ray, state, gain)?;
            let (start, end) = (traced.trace.power_in(), traced.trace.power());
            (traced.passes, traced.trace.trace, start, end)
        } else {
            let traced = scalar_paths(system, &ray, gain)?;
            let end = traced.trace.exit.energy;
            (traced.passes, traced.trace, 1.0, end)
        };
        let mut before = start;
        let mut kept = |now: f64| {
            let ratio = if before > 0.0 { now / before } else { 0.0 };
            before = now;
            ratio
        };
        let legs = passes.iter().map(|pass| (kept(pass.energy), *pass)).collect();
        let exit = trace.blocked.is_none().then(|| (kept(end), trace.exit));
        Ok(Self { legs, exit })
    }
}

/// The gap and element of every crossing, if all rays agree on them.
fn same_order(paths: &[CornerPath]) -> Result<Vec<(usize, usize)>> {
    let order = |path: &CornerPath| -> Vec<(usize, usize)> {
        path.legs.iter().map(|(_, leg)| (leg.gap, leg.element)).collect()
    };
    let longest = paths
        .iter()
        .max_by_key(|path| path.legs.len())
        .map(order)
        .unwrap_or_default();
    for path in paths {
        let own = order(path);
        // A stopped ray may have fewer.
        if !longest.starts_with(&own) || (path.exit.is_some() && own.len() != longest.len()) {
            return Err(
                GainError::Unsupported("the rays of a pulse meet the pumped gaps in different orders".into()).into(),
            );
        }
    }
    Ok(longest)
}
