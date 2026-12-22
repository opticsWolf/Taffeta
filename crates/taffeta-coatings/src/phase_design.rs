//! Bounded thickness optimization for phase-correcting roof coatings.

use core::cmp::Ordering;

use taffeta_core::fresnel::Index;
use taffeta_core::material::Material;
use taffeta_core::sampling::{MAX_SOBOL_DIMS, sobol_unscrambled};

use crate::coating::solve_grid;
use crate::{CoatingError, LayerSpec, LayerStack, MaterialRegistry};

/// One coherent film and its fabrication bounds.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PhaseLayer<'a> {
    /// Name in the material registry.
    pub material: &'a str,
    /// Smallest thickness, in nm.
    pub min_nm: f64,
    /// Largest thickness, in nm. Equality fixes the thickness.
    pub max_nm: f64,
}

/// A sampled band and cone for a phase-correcting reflection.
pub struct PhaseCoatingSpec<'a> {
    /// Films in order from the incident medium to the exit medium.
    pub layers: &'a [PhaseLayer<'a>],
    /// Wavelengths in nm, in strictly increasing order.
    pub wavelengths_nm: &'a [f64],
    /// Incidence cosine grid. Each cosine is used at every wavelength.
    pub incidence_cosines: &'a [f64],
    /// Incident medium, sampled at the design wavelengths.
    pub incident: &'a dyn Material,
    /// Exit medium, sampled at the design wavelengths.
    pub exit: &'a dyn Material,
    /// Desired minimum power reflectance in either polarization. The search
    /// prioritizes satisfying this floor before minimizing retardance.
    pub reflectance_floor: f64,
}

/// The best stack found, with its worst-case sampled metrics.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseCoatingDesign {
    /// Optimized coherent films in the order supplied.
    pub stack: LayerStack,
    /// Largest absolute wrapped s–p reflection retardance on the grid, in rad.
    pub max_retardance_rad: f64,
    /// Smallest power reflectance over both polarizations and the whole grid.
    pub min_reflectance: f64,
}

/// Optimize the film thicknesses of a fixed material sequence.
///
/// Each candidate is a direct Navette solve on the full angle–wavelength
/// grid. The search starts with a deterministic Sobol scan within the given
/// bounds, then refines the best candidates by bounded coordinate search.
/// The returned reflectance shows whether the floor was met. Metrics apply
/// to the sampled grid, and the search does not certify a global optimum.
///
/// # Errors
/// Returns [`CoatingError`] for unknown materials, invalid grids or layer
/// bounds, non-finite solutions, or a stack Navette cannot solve.
pub fn optimize_phase_coating(
    spec: &PhaseCoatingSpec<'_>,
    registry: &MaterialRegistry,
) -> Result<PhaseCoatingDesign, CoatingError> {
    if spec.layers.is_empty()
        || spec.layers.len() > MAX_SOBOL_DIMS
        || spec.layers.iter().any(|layer| {
            !layer.min_nm.is_finite() || !layer.max_nm.is_finite() || layer.min_nm <= 0.0 || layer.max_nm < layer.min_nm
        })
    {
        return Err(CoatingError::InvalidGrid {
            what: format!("use 1–{MAX_SOBOL_DIMS} films with finite positive thickness bounds"),
        });
    }
    if spec.wavelengths_nm.is_empty()
        || spec.incidence_cosines.is_empty()
        || spec.wavelengths_nm.iter().any(|w| !w.is_finite() || *w <= 0.0)
        || spec.wavelengths_nm.windows(2).any(|w| w[0] >= w[1])
        || spec.incidence_cosines.iter().any(|c| !(0.0 < *c && *c <= 1.0))
        || !(0.0..=1.0).contains(&spec.reflectance_floor)
    {
        return Err(CoatingError::InvalidGrid {
            what: "phase design needs positive wavelengths in increasing order, incidence cosines in (0, 1], +                   and a reflectance floor in [0, 1]"
                .into(),
        });
    }
    for layer in spec.layers {
        registry.require(layer.material)?;
    }

    let grid = DesignGrid {
        spec,
        registry,
        incidence_sines: spec
            .incidence_cosines
            .iter()
            .map(|cos| (1.0 - cos * cos).sqrt())
            .collect(),
        incident: spec.wavelengths_nm.iter().map(|&w| spec.incident.nk(w)).collect(),
        exit: spec.wavelengths_nm.iter().map(|&w| spec.exit.nk(w)).collect(),
    };
    let dimensions = spec.layers.len();
    if spec.layers.iter().all(|layer| layer.min_nm == layer.max_nm) {
        return Ok(grid.evaluate(vec![0.0; dimensions])?.design);
    }
    let mut seeds = (0..256_u32)
        .map(|index| grid.evaluate((0..dimensions).map(|dim| sobol_unscrambled(index, dim)).collect()))
        .collect::<Result<Vec<_>, _>>()?;
    seeds.push(grid.evaluate(vec![1.0; dimensions])?);
    seeds.sort_by(|a, b| grid.compare(&a.design, &b.design));
    let mut best = seeds[0].design.clone();
    for seed in seeds.into_iter().take(6) {
        let candidate = grid.refine(seed)?.design;
        if grid.compare(&candidate, &best).is_lt() {
            best = candidate;
        }
    }
    Ok(best)
}

struct Candidate {
    position: Vec<f64>,
    design: PhaseCoatingDesign,
}

struct DesignGrid<'a, 'spec> {
    spec: &'a PhaseCoatingSpec<'spec>,
    registry: &'a MaterialRegistry,
    incidence_sines: Vec<f64>,
    incident: Vec<Index>,
    exit: Vec<Index>,
}

impl DesignGrid<'_, '_> {
    fn evaluate(&self, position: Vec<f64>) -> Result<Candidate, CoatingError> {
        let stack = LayerStack::new(
            self.spec
                .layers
                .iter()
                .zip(&position)
                .map(|(layer, &u)| LayerSpec::new(layer.material, layer.min_nm + u * (layer.max_nm - layer.min_nm)))
                .collect(),
        );
        let answer = solve_grid(
            &stack,
            self.registry,
            self.spec.wavelengths_nm,
            &self.incidence_sines,
            &self.incident,
            &self.exit,
            true,
        )?;
        let mut max_retardance_rad = 0.0_f64;
        let mut min_reflectance = 1.0_f64;
        for ((&s, &p), (&rs, &rp)) in answer
            .rs_c
            .iter()
            .zip(&answer.rp_c)
            .zip(answer.rs.iter().zip(&answer.rp))
        {
            let cross = p * s.conj();
            if ![cross.re, cross.im, rs, rp].into_iter().all(f64::is_finite) {
                return Err(CoatingError::NonFinite {
                    what: "phase design reflection",
                });
            }
            let retardance = if cross.norm_sqr() == 0.0 {
                core::f64::consts::PI
            } else {
                cross.arg().abs()
            };
            max_retardance_rad = max_retardance_rad.max(retardance);
            min_reflectance = min_reflectance.min(rs).min(rp);
        }
        Ok(Candidate {
            position,
            design: PhaseCoatingDesign {
                stack,
                max_retardance_rad,
                min_reflectance,
            },
        })
    }

    fn compare(&self, a: &PhaseCoatingDesign, b: &PhaseCoatingDesign) -> Ordering {
        let shortfall = |design: &PhaseCoatingDesign| (self.spec.reflectance_floor - design.min_reflectance).max(0.0);
        shortfall(a)
            .total_cmp(&shortfall(b))
            .then_with(|| a.max_retardance_rad.total_cmp(&b.max_retardance_rad))
    }

    fn refine(&self, mut best: Candidate) -> Result<Candidate, CoatingError> {
        let mut step = 0.125;
        for _ in 0..96 {
            let mut improved = false;
            for axis in 0..best.position.len() {
                if self.spec.layers[axis].min_nm == self.spec.layers[axis].max_nm {
                    continue;
                }
                let origin = best.position.clone();
                for change in [-step, step] {
                    let mut trial = origin.clone();
                    trial[axis] = (trial[axis] + change).clamp(0.0, 1.0);
                    if trial[axis] == origin[axis] {
                        continue;
                    }
                    let candidate = self.evaluate(trial)?;
                    if self.compare(&candidate.design, &best.design).is_lt() {
                        best = candidate;
                        improved = true;
                    }
                }
            }
            if !improved {
                step *= 0.5;
                if step <= 1e-4 {
                    break;
                }
            }
        }
        Ok(best)
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use taffeta_core::material::{Constant, Vacuum};

    use super::*;

    #[test]
    fn a_fixed_stack_reports_an_unmet_reflectance_floor() -> Result<(), CoatingError> {
        let glass = Arc::new(Constant::real("glass", 1.5));
        let registry = MaterialRegistry::new().with(glass.clone());
        let layers = [PhaseLayer {
            material: "glass",
            min_nm: 50.0,
            max_nm: 50.0,
        }];
        let design = optimize_phase_coating(
            &PhaseCoatingSpec {
                layers: &layers,
                wavelengths_nm: &[530.0, 540.0],
                incidence_cosines: &[1.0],
                incident: &Vacuum,
                exit: glass.as_ref(),
                reflectance_floor: 0.9,
            },
            &registry,
        )?;
        assert_eq!(design.stack.layers()[0].thickness_nm, 50.0);
        assert!((design.min_reflectance - 0.04).abs() < 1e-12);
        assert!(design.max_retardance_rad < 1e-12);
        Ok(())
    }
}
