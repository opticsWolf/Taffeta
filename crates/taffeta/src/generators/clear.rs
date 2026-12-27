//! Clear diameters for lenses whose source prints none.
//!
//! Patents rarely give diameters, and a large part of the catalogue therefore carries diameters that
//! fit the beam on the axis exactly, or none at all. No light of the field gets through the former, and
//! a lens without diameters has no size. This gives such a lens the diameters its field needs, as far as
//! the glass allows.

use taffeta_core::material::lines;
use taffeta_seq::paraxial::ParaxialSystem;
use taffeta_seq::{Field, Pupil, SequentialSystem, trace};

use super::design::entrance_radius;
use super::performance::launch;
use crate::error::Result;

/// The beam at the edge of the field is this much narrower than on the axis. Most camera lenses cut
/// it by more.
const EDGE_NARROWING: f64 = 0.3;

/// Room around the outermost ray.
const MARGIN: f64 = 1.02;

/// Whether most of the diameters are missing or just those of the beam on the axis.
///
/// `system` must have its object at infinity and its stop as the source gives it.
pub(super) fn lacks_diameters(system: &SequentialSystem, paraxial: &ParaxialSystem) -> Result<bool> {
    let entrance = entrance_radius(paraxial)?;
    let stop = system.stop_index();
    let (mut tight, mut counted) = (0, 0);
    for (index, (state, semi)) in paraxial
        .marginal_ray_y()
        .iter()
        .zip(system.semi_diameters_mm())
        .enumerate()
    {
        let beam = entrance * state.0.abs();
        if Some(index) != stop {
            counted += 1;
            tight += usize::from(semi.is_none_or(|semi| semi < 1.02 * beam));
        }
    }
    Ok(5 * tight > 3 * counted)
}

/// The clear semi-diameter each surface needs for `fields`, the last one being the edge.
///
/// Where the wanted beam is wider than the glass, the surface ends where two neighbours meet.
pub(super) fn needed(system: &SequentialSystem, fields: &[Field]) -> Result<Vec<Option<f64>>> {
    let stop = system.stop_index();
    let mut open = system.clone();
    for (index, surface) in open.surfaces.iter_mut().enumerate() {
        if Some(index) != stop {
            surface.surface.aperture = None;
        }
    }
    let resolved = open.resolve()?;
    let paraxial = ParaxialSystem::new(&resolved, lines::D)?;
    let edge = fields.iter().map(Field::magnitude).fold(f64::MIN_POSITIVE, f64::max);
    let mut heights = vec![0.0_f64; open.len()];
    for &field in fields {
        let across = match field {
            Field::Angle { x_deg, y_deg } => [x_deg, y_deg],
            Field::Height { x_mm, y_mm } => [x_mm, y_mm],
        };
        let length = across[0].hypot(across[1]);
        let towards = if length > 0.0 {
            across.map(|value| value / length)
        } else {
            [0.0, 1.0]
        };
        // The beam gets narrower along the direction of the field only.
        let cut = EDGE_NARROWING * (field.magnitude() / edge).powi(2);
        let pupils: Vec<Pupil> = std::iter::once(Pupil::on_axis())
            .chain((0..12).map(|step| {
                let rim = Pupil::from_polar(1.0, f64::from(step) * std::f64::consts::TAU / 12.0);
                let along = cut * (rim.px * towards[0] + rim.py * towards[1]);
                Pupil::new(rim.px - along * towards[0], rim.py - along * towards[1])
            }))
            .collect();
        for ray in launch(&resolved, &paraxial, field, &pupils, lines::D)?
            .into_iter()
            .flatten()
        {
            let path = trace::trace(&resolved, &ray)?;
            if !path.is_complete(&resolved) {
                continue;
            }
            for record in &path.records {
                let height = record.local.x.hypot(record.local.y);
                heights[record.index] = heights[record.index].max(height);
            }
        }
    }
    let mut clear: Vec<f64> = heights.iter().map(|height| MARGIN * height).collect();
    for index in 0..open.len().saturating_sub(1) {
        let (near, far) = (&open.surfaces[index], &open.surfaces[index + 1]);
        let gap = |height: f64| -> Option<f64> {
            let far = far.surface.geometry.sag(0.0, height)?;
            Some(near.thickness_mm + far - near.surface.geometry.sag(0.0, height)?)
        };
        let shared = clear[index].min(clear[index + 1]);
        if near.thickness_mm <= 0.0 || gap(shared).is_some_and(|gap| gap >= 0.0) {
            continue;
        }
        let (mut low, mut high) = (0.0, shared);
        for _ in 0..40 {
            let middle = 0.5 * (low + high);
            if gap(middle).is_some_and(|gap| gap >= 0.0) {
                low = middle;
            } else {
                high = middle;
            }
        }
        clear[index] = clear[index].min(low);
        clear[index + 1] = clear[index + 1].min(low);
    }
    Ok(clear
        .into_iter()
        .enumerate()
        .map(|(index, radius)| (Some(index) != stop && radius > 0.0).then_some(radius))
        .collect())
}
