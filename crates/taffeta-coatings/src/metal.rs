//! Visible-band Fresnel reflection from opaque metal mirrors.

use taffeta_core::coating::{Coating, CoatingError};
use taffeta_core::fresnel::{self, Amplitudes, Index, Power};

// Visible subsets of refractiveindex.info (CC0 1.0), converted from μm to nm.
// The films `Ag-table` and `Al-table` of taffeta-materials hold the same values
// over a wider range; a test compares them.
// Johnson and Christy (1972), doi:10.1103/PhysRevB.6.4370.
const SILVER: &[(f64, f64, f64)] = &[
    (397.4, 0.05, 2.070),
    (413.3, 0.05, 2.275),
    (430.5, 0.04, 2.462),
    (450.9, 0.04, 2.657),
    (471.4, 0.05, 2.869),
    (495.9, 0.05, 3.093),
    (520.9, 0.05, 3.324),
    (548.6, 0.06, 3.586),
    (582.1, 0.05, 3.858),
    (616.8, 0.06, 4.152),
    (659.5, 0.05, 4.483),
    (704.5, 0.04, 4.838),
];

// Rakić (1995), doi:10.1364/AO.34.004755.
const ALUMINUM: &[(f64, f64, f64)] = &[
    (364.66, 0.39877, 4.3957),
    (413.28, 0.52135, 5.0008),
    (442.80, 0.60790, 5.3676),
    (476.87, 0.72780, 5.7781),
    (516.60, 0.87340, 6.2418),
    (563.57, 1.07280, 6.7839),
    (619.93, 1.36600, 7.4052),
    (652.25, 1.57240, 7.7354),
    (688.81, 1.83010, 8.0601),
    (729.32, 2.16060, 8.3565),
];

const NO_POWER: Power = Power {
    rs: 0.0,
    rp: 0.0,
    ts: 0.0,
    tp: 0.0,
};

/// An opaque, unprotected metal mirror over 400–700 nm.
///
/// The ray reflects at the interface between its incident medium and the
/// metal. Power that enters the metal is absorbed, and there is no outgoing
/// transmitted ray. The model describes a thick deposit without a protective
/// layer. The same metal is seen from either face of the geometric interface.
///
/// Infallible coating queries clamp finite wavelengths to the visible band.
/// [`Coating::try_response`] rejects wavelengths outside it. Use a coating
/// stack to model a film of finite thickness or a protective overcoat.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MetalMirror {
    /// Silver (Ag), using the Johnson–Christy optical constants.
    Silver,
    /// Aluminum (Al), using the Rakić optical constants.
    Aluminum,
}

impl MetalMirror {
    /// Complex refractive index `n + ik` at a visible wavelength in nm.
    /// Returns `None` outside 400–700 nm or for a non-finite wavelength.
    #[must_use]
    pub fn index(self, wavelength_nm: f64) -> Option<Index> {
        if !(400.0..=700.0).contains(&wavelength_nm) {
            return None;
        }
        let table = match self {
            Self::Silver => SILVER,
            Self::Aluminum => ALUMINUM,
        };
        let right = table.partition_point(|entry| entry.0 <= wavelength_nm);
        let (w0, n0, k0) = table[right - 1];
        let (w1, n1, k1) = table[right];
        let t = (wavelength_nm - w0) / (w1 - w0);
        Some(Index::new(n0 + t * (n1 - n0), k0 + t * (k1 - k0)))
    }

    fn reflection(self, cos_i: f64, wavelength_nm: f64, n1: Index) -> Option<Amplitudes> {
        if !cos_i.is_finite() || !wavelength_nm.is_finite() || !n1.re.is_finite() || n1.re <= 0.0 || n1.im != 0.0 {
            return None;
        }
        let metal = self.index(wavelength_nm.clamp(400.0, 700.0))?;
        let mut answer = fresnel::amplitudes(n1, metal, cos_i);
        answer.ts = Index::default();
        answer.tp = Index::default();
        Some(answer)
    }
}

fn reflected_power(answer: Amplitudes) -> Power {
    Power {
        rs: answer.rs.norm_sqr(),
        rp: answer.rp.norm_sqr(),
        ..NO_POWER
    }
}

impl Coating for MetalMirror {
    fn name(&self) -> &str {
        match self {
            Self::Silver => "Silver",
            Self::Aluminum => "Aluminum",
        }
    }

    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, _n2: Index, _front: bool) -> Power {
        self.reflection(cos_i, wavelength_nm, n1)
            .map_or(NO_POWER, reflected_power)
    }

    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, _n2: Index, _front: bool) -> Option<Amplitudes> {
        self.reflection(cos_i, wavelength_nm, n1)
    }

    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        _n2: Index,
        _front: bool,
    ) -> Result<Power, CoatingError> {
        if !(400.0..=700.0).contains(&wavelength_nm) {
            return Err(CoatingError::out_of_range(
                "metal mirror wavelength must be in 400–700 nm",
            ));
        }
        self.reflection(cos_i, wavelength_nm, n1)
            .map(reflected_power)
            .ok_or_else(|| {
                CoatingError::out_of_range("metal mirror needs a finite angle and transparent incident medium")
            })
    }

    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        _n2: Index,
        _front: bool,
        out: &mut Option<Amplitudes>,
    ) -> Power {
        if let Some(answer) = self.reflection(cos_i, wavelength_nm, n1) {
            *out = Some(answer);
            reflected_power(answer)
        } else {
            NO_POWER
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_films_are_the_same_metals() -> Result<(), taffeta_materials::Error> {
        for (metal, name) in [(MetalMirror::Silver, "Ag-table"), (MetalMirror::Aluminum, "Al-table")] {
            let film = taffeta_materials::film(name)?;
            for step in 0..=600 {
                let nm = 400.0 + 0.5 * f64::from(step);
                let distance = metal.index(nm).map(|index| (index - film.nk(nm)).norm());
                assert!(distance.is_some_and(|d| d < 1e-12), "{name} {nm} nm: {distance:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn metal_presets_interpolate_and_report_their_domain() {
        assert_eq!(MetalMirror::Silver.index(548.6), Some(Index::new(0.06, 3.586)));
        assert_eq!(MetalMirror::Aluminum.index(516.60), Some(Index::new(0.87340, 6.2418)));
        let air = Index::new(1.0, 0.0);
        for metal in [MetalMirror::Silver, MetalMirror::Aluminum] {
            let mut field = None;
            let power = metal.answer(0.9, 532.0, air, air, true, &mut field);
            assert_eq!(power, metal.response(0.9, 532.0, air, air, true));
            assert!(field.is_some_and(|field| field.ts == Index::default() && field.tp == Index::default()));
            assert!(metal.try_response(0.9, 399.0, air, air, true).is_err());
            assert_eq!(
                metal.response(0.9, 399.0, air, air, true),
                metal.response(0.9, 400.0, air, air, true)
            );
        }
    }
}
