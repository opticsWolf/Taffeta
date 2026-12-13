//! What can go wrong while solving a stack.

use thiserror::Error;

/// A coating solve that could not be completed.
///
/// `taffeta_core::Coating::response` has no `Result` in its signature, so a
/// caller through the trait never sees one of these: [`crate::NavetteCoating`]
/// records the error (see its `last_error`), counts it, warns once on stderr
/// and answers with the bare-interface Fresnel split instead. Callers that
/// need the error ask [`crate::NavetteCoating::sample`], which returns it.
#[derive(Debug, Clone, PartialEq, Error)]
pub enum CoatingError {
    /// A layer names a material the registry does not hold.
    #[error("material '{name}' is not in the registry")]
    UnknownMaterial {
        /// The name as it appears in the stack.
        name: String,
    },

    /// The incident medium absorbs.
    ///
    /// navette solves against a transparent ambient: with `k != 0` on the
    /// incidence side `R = |r|^2` stops being an energy ratio and the
    /// transverse wavevector goes complex, so a real angle of incidence no
    /// longer identifies one incident wave. The coating refuses rather than
    /// silently dropping the absorption the way navette's own
    /// `sanitize_incident_index` door does.
    #[error("the incident medium absorbs (k = {k}); a stack needs a transparent ambient")]
    AbsorbingIncidentMedium {
        /// The imaginary part that was refused.
        k: f64,
    },

    /// A medium has negative `k`, i.e. optical gain.
    ///
    /// navette refuses these outright — neither solver path can represent
    /// gain, and both fabricate an ordinary loss layer instead (see
    /// `navette::smatrix::optics_core::GAIN_MEDIUM_EXPLANATION`).
    #[error("gain medium (k = {k} < 0) cannot be solved")]
    GainMedium {
        /// The offending imaginary part.
        k: f64,
    },

    /// An argument was NaN or infinite.
    #[error("non-finite {what}")]
    NonFinite {
        /// Which argument.
        what: &'static str,
    },

    /// A grid a solve or a table was asked for is unusable.
    #[error("invalid grid: {what}")]
    InvalidGrid {
        /// What is wrong with it.
        what: String,
    },

    /// navette rejected the stack, the grid or the request.
    #[error("navette refused the solve: {0}")]
    SolverRefused(String),
}

impl CoatingError {
    /// Maps one of navette's `Err(String)` messages onto a variant.
    ///
    /// navette reports its refusals as prose. The two documented refusals that
    /// have a variant here are recognised by the shared explanation constants
    /// the crate exports, so the mapping survives rewording of the message
    /// around them. Everything else becomes [`CoatingError::SolverRefused`].
    #[must_use]
    pub fn from_navette(message: impl Into<String>) -> Self {
        use navette::smatrix::optics_core as navette_core;
        let message = message.into();
        if message.contains(navette_core::GAIN_MEDIUM_EXPLANATION) || message.contains("k < 0") {
            return Self::GainMedium { k: f64::NAN };
        }
        if message.contains(navette_core::AMBIENT_DROP_EXPLANATION) {
            return Self::AbsorbingIncidentMedium { k: f64::NAN };
        }
        // "Layer 2: Material 'TiO2' not found in material provider."
        if let Some(rest) = message.split_once("Material '").map(|(_, rest)| rest)
            && let Some((name, _)) = rest.split_once('\'')
        {
            return Self::UnknownMaterial { name: name.to_string() };
        }
        Self::SolverRefused(message)
    }

    /// Whether this error was recovered from with the bare-interface split.
    #[must_use]
    pub fn is_recoverable(&self) -> bool {
        matches!(
            self,
            Self::AbsorbingIncidentMedium { .. } | Self::GainMedium { .. } | Self::UnknownMaterial { .. }
        )
    }
}

impl From<CoatingError> for taffeta_core::coating::CoatingError {
    /// The same refusal as `taffeta_core::coating::CoatingError` sees it: the
    /// coarse type that [`taffeta_core::coating::Coating::try_response`] reports
    /// through, carrying this crate's own description verbatim.
    fn from(error: CoatingError) -> Self {
        Self::solve_failed(error.to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use navette::smatrix::optics_core;

    #[test]
    fn navette_gain_refusal_is_recognised() {
        let msg = format!(
            "Solver: layer 1 has Im(n) = -1e-2. {}",
            optics_core::GAIN_MEDIUM_EXPLANATION
        );
        assert!(matches!(
            CoatingError::from_navette(msg),
            CoatingError::GainMedium { .. }
        ));
    }

    #[test]
    fn navette_ambient_refusal_is_recognised() {
        let msg = format!("the incident medium absorbs. {}", optics_core::AMBIENT_DROP_EXPLANATION);
        assert!(matches!(
            CoatingError::from_navette(msg),
            CoatingError::AbsorbingIncidentMedium { .. }
        ));
    }

    #[test]
    fn anything_else_is_a_solver_refusal() {
        let e = CoatingError::from_navette("wavelengths must be non-empty");
        assert_eq!(
            e,
            CoatingError::SolverRefused("wavelengths must be non-empty".to_string())
        );
        assert!(!e.is_recoverable());
        assert!(CoatingError::UnknownMaterial { name: "x".to_string() }.is_recoverable());
    }

    #[test]
    fn messages_are_human_readable() {
        let e = CoatingError::AbsorbingIncidentMedium { k: 0.5 };
        assert!(e.to_string().contains("k = 0.5"));
    }
}
