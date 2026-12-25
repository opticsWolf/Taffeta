//! The operating points of a Format 1 assembly as gain for the tracers.
//!
//! [`scenarios`] turns the `scenarios` block of a document into a set of
//! [`Scenario`]s, whose elements carry the ids of the instances.
//! [`assembly_gain`] puts one of them into the sequential system that
//! [`assembly_system`](crate::document::assembly_system) built. For the waveguide
//! engine, hand a scenario to
//! [`SceneGain::from_scenario`](taffeta_waveguide::SceneGain::from_scenario) with
//! the bodies of the scene.
//!
//! The pump is stated in the frame of the instance, so it moves with the part,
//! and a part that is turned round is pumped from its other end.

use taffeta_core::{Frame, Vec3};
use taffeta_gain::{
    Across, Along, CrossSections, GainError, GainMedium, HostLoss, McCumber, Pump, Saturation, Scenario, Scenarios,
    VoxelGrid,
};
use taffeta_io::document::{AssemblyDocument, CrossSectionSpec, GainSpec, PumpAcross, PumpSpec, PumpedPart};
use taffeta_seq::{GapBody, ResolvedSystem, SeqError, SystemGain};

use crate::document::AssemblyBuild;
use crate::error::{Error, Result};
use crate::spec;

fn refused(error: GainError) -> Error {
    Error::Seq(SeqError::Gain(error))
}

fn invalid<T>(message: String) -> Result<T> {
    Err(refused(GainError::InvalidParameter(message)))
}

/// The operating points an assembly states.
///
/// # Errors
/// [`Error::Seq`] with a [`GainError`] for numbers no gain model takes, or a name
/// that is used twice.
pub fn scenarios(assembly: &AssemblyDocument) -> Result<Scenarios> {
    let mut all = Scenarios::new();
    for spec in &assembly.scenarios {
        if all.get(&spec.id).is_ok() {
            return invalid(format!("two scenarios are called '{}'", spec.id));
        }
        let mut scenario = Scenario::new();
        for part in &spec.pumped {
            if scenario.get(&part.instance).is_some() {
                return invalid(format!("scenario '{}' pumps '{}' twice", spec.id, part.instance));
            }
            scenario.insert(&part.instance, medium_of(part).map_err(refused)?);
        }
        all = all.with(&spec.id, scenario);
    }
    Ok(all)
}

/// The gain of the scenario `name` in a sequential system built from the same
/// assembly.
///
/// `resolved` is `build.system.resolve()`. Every gap between two surfaces of a
/// pumped instance is pumped, on every crossing of the light path.
///
/// # Errors
/// [`Error::Seq`] with a [`GainError`] if there is no such scenario, or it pumps
/// an instance that is not in the light path, that has no inside or that has more
/// than one medium, and as [`scenarios`].
pub fn assembly_gain(
    assembly: &AssemblyDocument,
    build: &AssemblyBuild,
    resolved: &ResolvedSystem,
    name: &str,
) -> Result<SystemGain> {
    if resolved.len() != build.faces.len() {
        return invalid(format!(
            "the system has {} surfaces and the assembly {}",
            resolved.len(),
            build.faces.len()
        ));
    }
    let scenarios = scenarios(assembly)?;
    let scenario = scenarios.get(name).map_err(refused)?;
    let mut bodies = std::collections::BTreeMap::new();
    for (instance, _) in scenario.iter() {
        bodies.insert(instance.to_owned(), body_of(build, instance)?);
    }
    Ok(SystemGain::from_scenario(resolved, scenario, &bodies)?)
}

/// The gaps inside an instance, and its frame in the coordinates of the system.
fn body_of(build: &AssemblyBuild, instance: &str) -> Result<GapBody> {
    let of = |row: usize| {
        build
            .faces
            .get(row)
            .and_then(Option::as_ref)
            .is_some_and(|face| face.instance == instance)
    };
    let gaps: Vec<usize> = (0..build.faces.len()).filter(|&row| of(row) && of(row + 1)).collect();
    let Some(&first) = gaps.first() else {
        return invalid(format!("the light does not run through an instance '{instance}'"));
    };
    if gaps
        .iter()
        .any(|&gap| build.rows[gap].medium != build.rows[first].medium)
    {
        return invalid(format!(
            "'{instance}' has more than one medium; make the pumped one an instance of its own"
        ));
    }
    let Some(placement) = build.placements.get(instance) else {
        return invalid(format!("the instance '{instance}' has no place"));
    };
    let root = Frame::translation(Vec3::new(0.0, 0.0, -build.start_z_mm))?;
    Ok(GapBody {
        frame: root.then(&spec::frame_of(placement)?),
        gaps,
    })
}

/// One pumped part as a medium.
fn medium_of(part: &PumpedPart) -> taffeta_gain::Result<GainMedium> {
    let mut medium = match &part.gain {
        GainSpec::PerPass { factor } => GainMedium::per_pass(*factor)?,
        GainSpec::SmallSignal { peak_per_mm, pump } => GainMedium::small_signal(*peak_per_mm, pump_of(pump.as_ref())?)?,
        GainSpec::Spectral {
            cross_sections,
            upper_per_mm3,
            lower_per_mm3,
            pump,
        } => GainMedium::spectral(
            cross_sections_of(cross_sections)?.into(),
            *upper_per_mm3,
            *lower_per_mm3,
            pump_of(pump.as_ref())?,
        )?,
    };
    if let Some(loss) = part.host_loss_per_mm {
        medium = medium.with_host_loss(HostLoss::PerMm(loss))?;
    }
    if let Some(saturation) = &part.saturation {
        medium = medium.with_saturation(Saturation {
            fluence_j_per_mm2: saturation.fluence_j_per_mm2,
            corner_mm: saturation.corner_mm.into(),
            cell_mm: saturation.cell_mm.into(),
            counts: saturation.counts,
        })?;
    }
    Ok(medium)
}

fn pump_of(spec: Option<&PumpSpec>) -> taffeta_gain::Result<Pump> {
    let Some(spec) = spec else {
        return Ok(Pump::flat());
    };
    if let Some(grid) = &spec.grid {
        if spec.across.is_some() || spec.absorption.is_some() {
            return Err(GainError::InvalidParameter(
                "a pump grid replaces the shapes; give one or the other".into(),
            ));
        }
        return Ok(Pump::Grid(VoxelGrid::new(
            grid.corner_mm.into(),
            grid.cell_mm.into(),
            grid.counts,
            grid.values.clone(),
        )?));
    }
    let across = match &spec.across {
        None => Across::Flat,
        Some(PumpAcross::TopHat { radius_mm, decenter_mm }) => Across::TopHat {
            radius_mm: *radius_mm,
            centre_mm: decenter_mm.unwrap_or_default(),
        },
        Some(PumpAcross::SuperGaussian {
            radius_mm,
            order,
            decenter_mm,
        }) => Across::SuperGaussian {
            radius_mm: *radius_mm,
            order: *order,
            centre_mm: decenter_mm.unwrap_or_default(),
        },
    };
    let along = spec.absorption.as_ref().map_or(Along::Flat, |a| Along::BeerLambert {
        absorption_per_mm: a.per_mm,
        direction: a.direction.into(),
        entrance_mm: a.entrance_mm.unwrap_or_default().into(),
    });
    Pump::shape(across, along)
}

fn cross_sections_of(spec: &CrossSectionSpec) -> taffeta_gain::Result<CrossSections> {
    let mm2 = |column: &[f64]| -> Vec<f64> { column.iter().map(|v| v * 100.0).collect() };
    let nm = spec.wavelength_nm.clone();
    let relation = spec
        .mccumber
        .as_ref()
        .map(|m| McCumber::new(m.zero_line_nm, m.partition_ratio, m.temperature_k))
        .transpose()?;
    match (&spec.emission_cm2, &spec.absorption_cm2, relation) {
        (Some(emission), Some(absorption), None) => CrossSections::from_cm2(nm, emission, absorption),
        (Some(emission), None, Some(relation)) => CrossSections::from_emission(nm, mm2(emission), &relation),
        (None, Some(absorption), Some(relation)) => CrossSections::from_absorption(nm, mm2(absorption), &relation),
        _ => Err(GainError::InvalidParameter(
            "give both cross sections, or one of them and `mccumber`".into(),
        )),
    }
}
