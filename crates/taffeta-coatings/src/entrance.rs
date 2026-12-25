//! A film table for light that enters one medium, whichever side it comes from.

use std::sync::Arc;

use taffeta_core::Material;
use taffeta_core::coating::{Coating, CoatingError as CoreCoatingError};
use taffeta_core::fresnel::{Amplitudes, Index, Power};

use crate::error::CoatingError;
use crate::lut::{CoatingLut, CoatingLutBuilder};
use crate::registry::MaterialRegistry;
use crate::stack::LayerStack;

/// Two [`CoatingLut`]s of one film, both for light going *into* `inside`.
///
/// A [`CoatingLut`] describes an interface between two fixed media: its front
/// side is light from the front medium into the back one, and its back side is
/// light the other way. A sensor is different. Its medium is always the far one,
/// also for light that arrives from behind and meets the films in reverse order.
/// One [`CoatingLut`] therefore serves a sensor from the front only. From the
/// back it refuses, and on an absorbing sensor medium it cannot be built.
///
/// This type tabulates the two arrivals a sensor has. The films are listed from
/// the front, as in every [`Coating`]:
///
/// - `front = true`: `outside → films → inside`;
/// - `front = false`: `outside → films in reverse order → inside`.
///
/// `inside` may absorb; `outside` may not.
///
/// The doors behave as those of [`CoatingLut`]: [`Coating::try_response`], which
/// a sensor asks, refuses a query outside the table. [`Coating::response`] solves
/// it exactly and counts it in [`Self::fallbacks`].
#[derive(Debug, Clone)]
pub struct EntranceLut {
    front: CoatingLut,
    back: CoatingLut,
}

impl EntranceLut {
    /// Tabulates `stack` for light from `outside` into `inside`.
    ///
    /// `configure` sets the grid and the targets, the same for both arrivals:
    ///
    /// ```no_run
    /// use taffeta_coatings::{EntranceLut, LayerStack, MaterialRegistry};
    /// use taffeta_core::material::Constant;
    /// # let (stack, registry) = (LayerStack::empty(), MaterialRegistry::new());
    /// let (air, sensor) = (Constant::real("air", 1.0), Constant::real("sensor", 4.1));
    /// let table = EntranceLut::build(stack, registry, &air, &sensor, |grid| {
    ///     grid.wavelength_range_nm(450.0, 650.0, 2.0).angle_intervals(128)
    /// })?;
    /// # Ok::<(), taffeta_coatings::CoatingError>(())
    /// ```
    ///
    /// # Errors
    /// As [`CoatingLutBuilder::build`].
    pub fn build(
        stack: impl Into<Arc<LayerStack>>,
        registry: impl Into<Arc<MaterialRegistry>>,
        outside: &dyn Material,
        inside: &dyn Material,
        configure: impl for<'a> Fn(CoatingLutBuilder<'a>) -> CoatingLutBuilder<'a>,
    ) -> Result<Self, CoatingError> {
        let (stack, registry) = (stack.into(), registry.into());
        let reversed = stack.reversed();
        let front = CoatingLut::builder(stack, Arc::clone(&registry), outside, inside);
        let back = CoatingLut::builder(reversed, registry, outside, inside);
        Ok(Self {
            front: configure(front).front_only().build()?,
            back: configure(back).front_only().build()?,
        })
    }

    /// The table for light arriving on the front, or on the back. Ask either
    /// table as `front = true`: the reversal is already in its films.
    #[must_use]
    pub fn table(&self, front: bool) -> &CoatingLut {
        if front { &self.front } else { &self.back }
    }

    /// The larger [`CoatingLut::max_error`] of the two tables.
    #[must_use]
    pub fn max_error(&self) -> f64 {
        self.front.max_error().max(self.back.max_error())
    }

    /// The larger [`CoatingLut::max_power_error`] of the two tables.
    #[must_use]
    pub fn max_power_error(&self) -> f64 {
        self.front.max_power_error().max(self.back.max_power_error())
    }

    /// Whether both tables met every target they were given.
    #[must_use]
    pub fn target_met(&self) -> bool {
        self.front.target_met() && self.back.target_met()
    }

    /// Queries answered by an exact solve, over both tables.
    #[must_use]
    pub fn fallbacks(&self) -> u64 {
        self.front.fallbacks() + self.back.fallbacks()
    }
}

impl Coating for EntranceLut {
    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power {
        self.table(front).response(cos_i, wavelength_nm, n1, n2, true)
    }

    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        Coating::amplitudes(self.table(front), cos_i, wavelength_nm, n1, n2, true)
    }

    fn try_response(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
    ) -> Result<Power, CoreCoatingError> {
        self.table(front).try_response(cos_i, wavelength_nm, n1, n2, true)
    }

    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        self.table(front).answer(cos_i, wavelength_nm, n1, n2, true, amplitudes)
    }
}
