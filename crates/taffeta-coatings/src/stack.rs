//! The physical stack: films from the front side, in nanometres.
//!
//! A [`LayerStack`] is plain data — a material name, a physical thickness, a
//! coherence flag and an optional roughness per film. It is not a
//! `navette::structure::Structure`: that type holds `Rc<RefCell<Group>>`
//! handles for its group map and is therefore neither `Send` nor `Sync`,
//! while `taffeta_core::Coating` is. The navette structure is built from this
//! data per solve and dropped, which also keeps the group/weaver machinery of
//! navette's designer model out of the tracer's data.

use std::collections::HashMap;

use navette::structure::{Layer, LayerType, RoughnessType, Structure};
use taffeta_core::Material;
use taffeta_core::fresnel::Index;

/// Longest `(H L)^p` ladder [`LayerStack::partial_mirror`] will consider.
const MAX_PARTIAL_MIRROR_PAIRS: usize = 12;
/// Ternary-search steps in [`LayerStack::partial_mirror`]'s tuning pass.
const TERNARY_STEPS: usize = 40;

/// One film, as data.
#[derive(Debug, Clone, PartialEq)]
pub struct LayerSpec {
    /// Name the material is registered under (see [`crate::MaterialRegistry`]).
    pub material: String,
    /// Physical thickness in nm.
    pub thickness_nm: f64,
    /// Whether the film's two surfaces keep a fixed phase relation.
    /// `false` gives the incoherent (intensity) treatment of the film.
    pub coherent: bool,
    /// Interface roughness rms in nm, applied as Névot–Croce on the film's
    /// two interfaces. `None` is an ideal interface.
    pub roughness_nm: Option<f64>,
}

impl LayerSpec {
    /// A coherent film of ideal interfaces.
    #[must_use]
    pub fn new(material: impl Into<String>, thickness_nm: f64) -> Self {
        Self {
            material: material.into(),
            thickness_nm,
            coherent: true,
            roughness_nm: None,
        }
    }

    /// The same film, marked incoherent.
    #[must_use]
    pub fn incoherent(mut self) -> Self {
        self.coherent = false;
        self
    }

    /// The same film with an interface roughness rms in nm.
    #[must_use]
    pub fn with_roughness_nm(mut self, sigma_nm: f64) -> Self {
        self.roughness_nm = Some(sigma_nm);
        self
    }

    /// The navette layer for this film.
    fn to_navette(&self) -> Layer {
        let mut layer = Layer::film(self.thickness_nm, self.material.clone());
        layer.coherent = self.coherent;
        if let Some(sigma) = self.roughness_nm {
            layer.rough_type = RoughnessType::NevotCroce;
            layer.roughness = sigma;
        }
        layer
    }
}

/// An ordered stack of films, listed **from the front side**.
///
/// The stack does not know the media on either side: the incident and exit
/// indices come from the coating call, so one stack serves both faces of a
/// plate (a back-side ray sees the films reversed, see
/// `LayerStack::to_navette`).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct LayerStack {
    layers: Vec<LayerSpec>,
}

/// Wavelength of a quarter wave in a medium of index `n` at `design_nm`, in nm.
#[must_use]
pub fn quarter_wave_nm(design_nm: f64, n: f64) -> f64 {
    design_nm / (4.0 * n)
}

impl LayerStack {
    /// A stack of the given films, in order from the front.
    #[must_use]
    pub fn new(layers: Vec<LayerSpec>) -> Self {
        Self { layers }
    }

    /// The uncoated interface: two media and nothing between them.
    #[must_use]
    pub fn empty() -> Self {
        Self::default()
    }

    /// Appends a film.
    pub fn push(&mut self, layer: LayerSpec) -> &mut Self {
        self.layers.push(layer);
        self
    }

    /// The films, front first.
    #[must_use]
    pub fn layers(&self) -> &[LayerSpec] {
        &self.layers
    }

    /// Number of films.
    #[must_use]
    pub fn len(&self) -> usize {
        self.layers.len()
    }

    /// Whether there are no films (a bare interface).
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.layers.is_empty()
    }

    /// Total physical thickness in nm.
    #[must_use]
    pub fn thickness_nm(&self) -> f64 {
        self.layers.iter().map(|l| l.thickness_nm).sum()
    }

    /// The same films in the opposite order.
    #[must_use]
    pub fn reversed(&self) -> Self {
        Self {
            layers: self.layers.iter().rev().cloned().collect(),
        }
    }

    /// A single quarter-wave layer at `design_nm`: the textbook single-layer
    /// antireflection coating. On a substrate of index `n_s`, a film of index
    /// `n_f` and quarter-wave thickness reflects
    /// `((n_s − n_f²)/(n_s + n_f²))²` at normal incidence.
    #[must_use]
    pub fn quarter_wave_ar(design_nm: f64, material: &dyn Material) -> Self {
        let n = material.nk(design_nm).re;
        Self::new(vec![LayerSpec::new(material.name(), quarter_wave_nm(design_nm, n))])
    }

    /// A quarter-wave Bragg mirror `(H L)^pairs`, front film high-index.
    #[must_use]
    pub fn bragg_mirror(design_nm: f64, high: &dyn Material, low: &dyn Material, pairs: usize) -> Self {
        let (h, l) = (
            quarter_wave_nm(design_nm, high.nk(design_nm).re),
            quarter_wave_nm(design_nm, low.nk(design_nm).re),
        );
        let mut layers = Vec::with_capacity(2 * pairs);
        for _ in 0..pairs {
            layers.push(LayerSpec::new(high.name(), h));
            layers.push(LayerSpec::new(low.name(), l));
        }
        Self::new(layers)
    }

    /// A partial mirror whose design-point reflectance is `target_r`.
    ///
    /// The starting point is the shortest quarter-wave Bragg ladder `(H L)^p`
    /// whose reflectance at (`design_nm`, `angle_deg`, `n_incident` →
    /// `n_substrate`) reaches `target_r`; the ladder is coarse, so the
    /// front-most (high-index) film is then thinned away from its quarter-wave
    /// value until the reflectance lands on the target. That is the classic
    /// detuned partial mirror: the films stay quarter-wave except the outermost
    /// one, which is the tuning element.
    ///
    /// `high` and `low` are read at `design_nm` only — the search is a design
    /// point, not a spectrum — and their names, not their indices, are what the
    /// returned stack carries, so a dispersive material is later solved
    /// dispersively.
    #[must_use]
    pub fn partial_mirror(
        design_nm: f64,
        target_r: f64,
        n_incident: f64,
        n_substrate: f64,
        angle_deg: f64,
        high: &dyn Material,
        low: &dyn Material,
    ) -> Self {
        let mut registry = crate::registry::MaterialRegistry::new();
        for material in [high, low] {
            let index = material.nk(design_nm);
            registry.insert(std::sync::Arc::new(taffeta_core::material::Constant {
                name: material.name().to_string(),
                index,
            }));
        }
        let reflectance =
            |stack: &LayerStack| stack.reflectance_at(design_nm, angle_deg, n_incident, n_substrate, &registry);

        // The ladder: `(HL)^p` gets brighter as `p` grows, so the first `p`
        // that reaches the target is the shortest stack whose front film can
        // be thinned down to it. Below that, nothing detunes far enough; the
        // closest rung is all there is, and the tuning pass then finds no
        // improvement.
        let mut closest = Self::bragg_mirror(design_nm, high, low, 1);
        let mut closest_error = f64::INFINITY;
        let mut detunable = None;
        for pairs in 1..=MAX_PARTIAL_MIRROR_PAIRS {
            let candidate = Self::bragg_mirror(design_nm, high, low, pairs);
            let Some(r) = reflectance(&candidate) else {
                continue;
            };
            let error = (r - target_r).abs();
            if error < closest_error {
                closest_error = error;
                closest = candidate.clone();
            }
            if r >= target_r {
                detunable = Some(candidate);
                break;
            }
        }
        let error_of = |stack: &LayerStack| reflectance(stack).map_or(f64::INFINITY, |r| (r - target_r).abs());
        let (best, base_error) = match detunable {
            Some(stack) => {
                let error = error_of(&stack);
                (stack, error)
            }
            None => (closest.clone(), closest_error),
        };

        // The tuning element: thin the front-most film. The coarse scan finds
        // the right lobe — the response is smooth but not guaranteed monotone —
        // and a ternary search lands on the target inside it.
        let quarter = best.layers.first().map_or(0.0, |l| l.thickness_nm);
        let at = |thickness: f64| -> f64 {
            let mut probe = best.clone();
            if let Some(first) = probe.layers.first_mut() {
                first.thickness_nm = thickness;
            }
            reflectance(&probe).map_or(f64::INFINITY, |r| (r - target_r).abs())
        };
        const SCAN_STEPS: usize = 40;
        let samples: Vec<(f64, f64)> = (0..=SCAN_STEPS)
            .map(|i| {
                let thickness = quarter * i as f64 / SCAN_STEPS as f64;
                (thickness, at(thickness))
            })
            .collect();
        let Some(best_index) = samples
            .iter()
            .enumerate()
            .min_by(|a, b| a.1.1.total_cmp(&b.1.1))
            .map(|(i, _)| i)
        else {
            return best;
        };
        let last = samples.len().saturating_sub(1);
        let mut lo = samples[best_index.saturating_sub(1)].0;
        let mut hi = samples[(best_index + 1).min(last)].0;
        for _ in 0..TERNARY_STEPS {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if at(a) < at(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        let tuned = 0.5 * (lo + hi);
        let tuned_error = at(tuned);
        if tuned_error < base_error {
            let mut winner = best;
            if let Some(first) = winner.layers.first_mut() {
                first.thickness_nm = tuned;
            }
            winner
        } else {
            // The ladder rung is already as close as the tuning can get.
            best
        }
    }

    /// The unpolarized reflectance of this stack between two real indices, at
    /// `wavelength_nm` and `angle_deg` from the front side.
    ///
    /// `None` when the stack cannot be solved (a missing material, for one).
    #[must_use]
    pub fn reflectance_at(
        &self,
        wavelength_nm: f64,
        angle_deg: f64,
        n_incident: f64,
        n_substrate: f64,
        registry: &crate::registry::MaterialRegistry,
    ) -> Option<f64> {
        let coating = crate::coating::NavetteCoating::new(self.clone(), registry.clone()).with_cache_capacity(0);
        let sample = coating
            .sample(
                angle_deg.to_radians().cos(),
                wavelength_nm,
                Index::new(n_incident, 0.0),
                Index::new(n_substrate, 0.0),
                true,
            )
            .ok()?;
        Some(0.5 * (sample.rs + sample.rp))
    }

    /// The navette structure for a ray arriving on the `front` side.
    ///
    /// The rows are incident medium, the films (reversed when `front` is
    /// false), exit medium — navette's solver treats the first and last rows
    /// as half-spaces and reads their thicknesses never. Both half-spaces are
    /// zero-thickness rows whose material names are the caller's, resolved by
    /// the provider the solve is given.
    pub(crate) fn to_navette(&self, front: bool, incident: &str, exit: &str) -> Structure {
        let half_space = |material: &str, layer_type| Layer {
            material: material.to_string(),
            thickness: 0.0,
            layer_type,
            ..Layer::film(0.0, material)
        };
        let mut layers = Vec::with_capacity(self.layers.len() + 2);
        layers.push(half_space(incident, LayerType::Ambient));
        if front {
            layers.extend(self.layers.iter().map(LayerSpec::to_navette));
        } else {
            layers.extend(self.layers.iter().rev().map(LayerSpec::to_navette));
        }
        layers.push(half_space(exit, LayerType::Substrate));
        Structure::new(layers, HashMap::new())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use taffeta_core::material::Constant;

    fn tio2() -> Arc<Constant> {
        Arc::new(Constant::real("TiO2", 2.35))
    }

    fn sio2() -> Arc<Constant> {
        Arc::new(Constant::real("SiO2", 1.46))
    }

    #[test]
    fn quarter_wave_ar_has_the_textbook_thickness() {
        let mgf2 = Constant::real("MgF2", 1.38);
        let stack = LayerStack::quarter_wave_ar(550.0, &mgf2);
        assert_eq!(stack.len(), 1);
        assert_eq!(stack.layers()[0].material, "MgF2");
        assert!((stack.layers()[0].thickness_nm - 550.0 / (4.0 * 1.38)).abs() < 1e-12);
        assert!(stack.layers()[0].coherent && stack.layers()[0].roughness_nm.is_none());
    }

    #[test]
    fn bragg_mirror_alternates_from_the_front() {
        let stack = LayerStack::bragg_mirror(550.0, &*tio2(), &*sio2(), 3);
        assert_eq!(stack.len(), 6);
        let names: Vec<&str> = stack.layers().iter().map(|l| l.material.as_str()).collect();
        assert_eq!(names, vec!["TiO2", "SiO2", "TiO2", "SiO2", "TiO2", "SiO2"]);
        assert!((stack.layers()[0].thickness_nm - 550.0 / (4.0 * 2.35)).abs() < 1e-12);
        assert!((stack.thickness_nm() - 3.0 * (550.0 / (4.0 * 2.35) + 550.0 / (4.0 * 1.46))).abs() < 1e-12);
    }

    #[test]
    fn reversal_and_navette_rows() {
        let stack = LayerStack::new(vec![
            LayerSpec::new("TiO2", 58.0).with_roughness_nm(1.5),
            LayerSpec::new("SiO2", 94.0).incoherent(),
        ]);
        let back = stack.reversed();
        assert_eq!(back.layers()[0].material, "SiO2");
        assert!(stack.layers()[0].roughness_nm == Some(1.5));

        let front_rows = stack.to_navette(true, "<in>", "<out>");
        assert_eq!(front_rows.layers.len(), 4);
        assert_eq!(front_rows.layers[0].layer_type, LayerType::Ambient);
        assert_eq!(front_rows.layers[0].material, "<in>");
        assert_eq!(front_rows.layers[1].material, "TiO2");
        assert_eq!(front_rows.layers[2].material, "SiO2");
        assert_eq!(front_rows.layers[3].layer_type, LayerType::Substrate);
        assert_eq!(front_rows.layers[3].material, "<out>");

        let back_rows = stack.to_navette(false, "<in>", "<out>");
        assert_eq!(back_rows.layers[1].material, "SiO2");
        assert_eq!(back_rows.layers[2].material, "TiO2");
    }

    #[test]
    fn empty_stack_is_just_the_two_media() {
        let rows = LayerStack::empty().to_navette(true, "a", "b");
        assert_eq!(rows.layers.len(), 2);
        assert!(LayerStack::empty().is_empty());
        assert!(LayerStack::empty().thickness_nm() == 0.0);
    }

    #[test]
    fn quarter_wave_helper_is_lambda_over_4n() {
        assert!((quarter_wave_nm(532.0, 2.0) - 66.5).abs() < 1e-12);
    }
}
