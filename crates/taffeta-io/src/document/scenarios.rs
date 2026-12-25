//! Operating points of an assembly: which parts are pumped, and how hard.
//!
//! A scenario is not part of the hardware. The same assembly has one for full
//! power and one for alignment, and without choosing one it is passive.
//!
//! All lengths are in mm in the frame of the pumped instance: `z` runs along the
//! part and the origin is the vertex of its first surface.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use super::assembly::AssemblyDocument;
use super::common::Meta;
use super::validate::Diagnostic;

/// One operating point.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ScenarioSpec {
    /// Name, unique in the assembly.
    pub id: String,
    /// Free-text description.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub description: Option<String>,
    /// The pumped parts. A part that is not listed is passive.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pumped: Vec<PumpedPart>,
    /// Reserved escape hatch.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta: Option<Meta>,
}

/// One pumped part.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PumpedPart {
    /// Id of the instance.
    pub instance: String,
    /// The gain of its medium.
    pub gain: GainSpec,
    /// Absorption of the host, per mm. Omitted means what the medium's own
    /// extinction coefficient gives; zero means none.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub host_loss_per_mm: Option<f64>,
    /// How strong light uses up the gain. Omitted means that it does not.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub saturation: Option<SaturationSpec>,
}

/// The gain of a medium.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum GainSpec {
    /// The same factor for every pass, whatever its length.
    PerPass {
        /// Energy behind the medium over energy in front of it.
        factor: f64,
    },
    /// A gain coefficient that light does not change.
    SmallSignal {
        /// Gain coefficient where the pump is one.
        peak_per_mm: f64,
        /// Shape of the pump; omitted means the same everywhere.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        pump: Option<PumpSpec>,
    },
    /// Gain from cross sections and the density of ions.
    Spectral {
        /// The cross sections.
        cross_sections: CrossSectionSpec,
        /// Ions in the upper level where the pump is one, per mm³.
        upper_per_mm3: f64,
        /// Ions in the lower level where the pump is one, per mm³.
        lower_per_mm3: f64,
        /// Shape of the pump; omitted means the same everywhere.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        pump: Option<PumpSpec>,
    },
}

impl GainSpec {
    /// The shape of the pump, when the model has one and the file states it.
    #[must_use]
    pub fn pump(&self) -> Option<&PumpSpec> {
        match self {
            Self::PerPass { .. } => None,
            Self::SmallSignal { pump, .. } | Self::Spectral { pump, .. } => pump.as_ref(),
        }
    }
}

/// The relative strength of the pump: a shape across the part times an absorption
/// along it, or a grid.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PumpSpec {
    /// The shape across `z`; omitted means the same everywhere.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub across: Option<PumpAcross>,
    /// Pump light that is absorbed on its way.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub absorption: Option<PumpAbsorption>,
    /// Values on a grid, instead of the two shapes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grid: Option<PumpGrid>,
}

/// The pump across the axis of the part.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum PumpAcross {
    /// One inside a circle, zero outside.
    TopHat {
        /// Radius of the circle.
        radius_mm: f64,
        /// Its centre in the part's `x` and `y`; omitted means the axis.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        decenter_mm: Option<[f64; 2]>,
    },
    /// `exp(-(r/radius)^order)`.
    SuperGaussian {
        /// The radius where the pump has fallen to `1/e`.
        radius_mm: f64,
        /// The order; 2 is a Gaussian.
        order: f64,
        /// The centre in the part's `x` and `y`; omitted means the axis.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        decenter_mm: Option<[f64; 2]>,
    },
}

/// Pump light that falls off by Beer and Lambert's law.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PumpAbsorption {
    /// Absorption coefficient of the pump light.
    pub per_mm: f64,
    /// Direction of the pump light. Its length does not matter.
    pub direction: [f64; 3],
    /// A point where the pump is at full strength, such as the face it enters by.
    /// Omitted means the origin of the part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub entrance_mm: Option<[f64; 3]>,
}

/// Pump values that are constant in every cell of a box and zero outside.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PumpGrid {
    /// The corner with the smallest coordinates.
    pub corner_mm: [f64; 3],
    /// Size of one cell.
    pub cell_mm: [f64; 3],
    /// Cells along x, y and z.
    pub counts: [usize; 3],
    /// One value per cell, x fastest, then y, then z.
    pub values: Vec<f64>,
}

/// Emission and absorption cross sections on a list of wavelengths.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CrossSectionSpec {
    /// Where the numbers come from.
    pub source: String,
    /// The wavelengths, rising.
    pub wavelength_nm: Vec<f64>,
    /// Emission cross section at each wavelength, cm².
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub emission_cm2: Option<Vec<f64>>,
    /// Absorption cross section at each wavelength, cm².
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub absorption_cm2: Option<Vec<f64>>,
    /// The McCumber relation, which gives the column that is left out.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mccumber: Option<McCumberSpec>,
}

/// The numbers of the McCumber relation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct McCumberSpec {
    /// Wavelength of the zero line.
    pub zero_line_nm: f64,
    /// Partition function of the lower level over that of the upper one.
    pub partition_ratio: f64,
    /// Temperature.
    pub temperature_k: f64,
}

/// How strong light uses up the gain, and the cells its store is kept in.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SaturationSpec {
    /// Saturation fluence. Omitted means what the cross sections give.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fluence_j_per_mm2: Option<f64>,
    /// The corner of the grid with the smallest coordinates.
    pub corner_mm: [f64; 3],
    /// Size of one cell.
    pub cell_mm: [f64; 3],
    /// Cells along x, y and z.
    pub counts: [usize; 3],
}

/// `E051` and `E052`.
pub(super) fn check_scenarios(doc: &AssemblyDocument, out: &mut Vec<Diagnostic>) {
    let mut names = BTreeSet::new();
    for (i, scenario) in doc.scenarios.iter().enumerate() {
        let path = format!("scenarios[{i}]");
        if scenario.id.is_empty() || !names.insert(&scenario.id) {
            out.push(Diagnostic::error(
                "E051",
                format!("{path}.id"),
                format!("scenario `{}` needs a name of its own", scenario.id),
            ));
        }
        let mut parts = BTreeSet::new();
        for (j, part) in scenario.pumped.iter().enumerate() {
            let path = format!("{path}.pumped[{j}]");
            if doc.instance(&part.instance).is_none() || !parts.insert(&part.instance) {
                out.push(Diagnostic::error(
                    "E051",
                    format!("{path}.instance"),
                    format!(
                        "`{}` is not an instance of the assembly, or is pumped twice",
                        part.instance
                    ),
                ));
            }
            for (field, message) in part_errors(part) {
                out.push(Diagnostic::error("E052", format!("{path}.{field}"), message));
            }
        }
    }
}

type FieldError = (&'static str, &'static str);

fn positive(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite() && *v > 0.0)
}

fn not_negative(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite() && *v >= 0.0)
}

fn finite(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite())
}

/// What is wrong with the numbers of a pumped part.
fn part_errors(part: &PumpedPart) -> Vec<FieldError> {
    let mut out = Vec::new();
    let mut require = |holds: bool, field, message| {
        if !holds {
            out.push((field, message));
        }
    };
    require(
        part.host_loss_per_mm.is_none_or(|loss| not_negative(&[loss])),
        "host_loss_per_mm",
        "the host loss must be finite and not negative",
    );
    match &part.gain {
        GainSpec::PerPass { factor } => require(
            not_negative(&[*factor]),
            "gain.factor",
            "the factor must be finite and not negative",
        ),
        GainSpec::SmallSignal { peak_per_mm, .. } => {
            require(finite(&[*peak_per_mm]), "gain.peak_per_mm", "the gain must be finite");
        }
        GainSpec::Spectral {
            cross_sections: table,
            upper_per_mm3,
            lower_per_mm3,
            ..
        } => {
            require(
                not_negative(&[*upper_per_mm3, *lower_per_mm3]),
                "gain",
                "the densities must be finite and not negative",
            );
            require(
                !table.source.trim().is_empty(),
                "gain.cross_sections.source",
                "say where the cross sections come from",
            );
            let columns = [&table.emission_cm2, &table.absorption_cm2];
            let given = columns.iter().filter(|c| c.is_some()).count();
            require(
                given == if table.mccumber.is_some() { 1 } else { 2 },
                "gain.cross_sections",
                "give both cross sections, or one of them and `mccumber`",
            );
            let nm = &table.wavelength_nm;
            require(
                !nm.is_empty()
                    && positive(nm)
                    && nm.windows(2).all(|w| w[0] < w[1])
                    && columns
                        .iter()
                        .filter_map(|c| c.as_ref())
                        .all(|c| c.len() == nm.len() && not_negative(c)),
                "gain.cross_sections",
                "the wavelengths must rise, with one non-negative cross section each",
            );
            require(
                table
                    .mccumber
                    .as_ref()
                    .is_none_or(|m| positive(&[m.zero_line_nm, m.partition_ratio, m.temperature_k])),
                "gain.cross_sections.mccumber",
                "the numbers of the McCumber relation must be positive",
            );
        }
    }
    if let Some(pump) = part.gain.pump() {
        require(
            pump.grid.is_none() || (pump.across.is_none() && pump.absorption.is_none()),
            "gain.pump",
            "a grid replaces the shapes; give one or the other",
        );
        let across = pump.across.as_ref().is_none_or(|shape| match shape {
            PumpAcross::TopHat { radius_mm, decenter_mm } => {
                positive(&[*radius_mm]) && finite(&decenter_mm.unwrap_or_default())
            }
            PumpAcross::SuperGaussian {
                radius_mm,
                order,
                decenter_mm,
            } => {
                positive(&[*radius_mm])
                    && order.is_finite()
                    && *order >= 1.0
                    && finite(&decenter_mm.unwrap_or_default())
            }
        });
        require(
            across,
            "gain.pump.across",
            "the radius must be positive and the order at least 1",
        );
        let absorbed = pump.absorption.as_ref().is_none_or(|a| {
            not_negative(&[a.per_mm])
                && finite(&a.direction)
                && a.direction.iter().any(|v| *v != 0.0)
                && finite(&a.entrance_mm.unwrap_or_default())
        });
        require(
            absorbed,
            "gain.pump.absorption",
            "the absorption must not be negative and the direction not zero",
        );
        let grid = pump.grid.as_ref().is_none_or(|g| {
            is_box(&g.corner_mm, &g.cell_mm, &g.counts)
                && g.counts.iter().try_fold(1usize, |n, c| n.checked_mul(*c)) == Some(g.values.len())
                && finite(&g.values)
        });
        require(
            grid,
            "gain.pump.grid",
            "the grid needs cells and one finite value for each",
        );
    }
    if let Some(saturation) = &part.saturation {
        require(
            is_box(&saturation.corner_mm, &saturation.cell_mm, &saturation.counts),
            "saturation",
            "the grid needs cells of a positive size",
        );
        require(
            saturation.fluence_j_per_mm2.is_none_or(|j| positive(&[j])),
            "saturation.fluence_j_per_mm2",
            "the saturation fluence must be positive",
        );
        require(
            match part.gain {
                GainSpec::PerPass { .. } => false,
                GainSpec::SmallSignal { .. } => saturation.fluence_j_per_mm2.is_some(),
                GainSpec::Spectral { .. } => true,
            },
            "saturation",
            "a constant factor cannot saturate, and a gain without cross sections needs `fluence_j_per_mm2`",
        );
    }
    out
}

fn is_box(corner: &[f64], cell: &[f64], counts: &[usize]) -> bool {
    finite(corner) && positive(cell) && counts.iter().all(|c| *c > 0)
}
