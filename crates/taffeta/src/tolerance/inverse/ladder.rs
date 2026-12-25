//! The values a budget may choose from, in one table.

use crate::tolerance::ToleranceKind;

/// The values that are usual on a drawing for one kind of tolerance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StandardValues {
    /// The kind of tolerance.
    pub kind: ToleranceKind,
    /// The unit the values are written in on a drawing and in Format 1.
    pub unit: &'static str,
    /// The values, loosest first. Each is a ± limit.
    pub values: &'static [f64],
    /// The value at which one tolerance costs exactly its cost weight.
    pub reference: f64,
    /// The loosest value a budget uses unless the caller allows another.
    pub loosest: f64,
    /// The tightest value a budget uses unless the caller allows another.
    pub tightest: f64,
    /// Where the values come from.
    pub source: &'static str,
}

const LENGTHS: &str = "workshop convention: a 1-2-3-5 series in mm; no standard prescribes it";
const FRINGES: &str =
    "workshop convention: a 1-2-3-5 series; ISO 10110-5 defines the callout, and these values are not taken from it";
const MOUNTS: &str = "provisional: a 1-2-3-5 series with a reference and range chosen for this program; no source for \
                      what mounts can hold or cost was used, so set your own limits and cost weights";

/// Every ladder of standard values.
///
/// The reference and the default range of each are choices of this program. The
/// rows for mounting errors are provisional, as their source says, and a budget
/// uses them only for callouts that the caller gives a rule.
pub const STANDARD_VALUES: [StandardValues; 15] = [
    StandardValues {
        kind: ToleranceKind::Radius,
        unit: "mm",
        values: &[
            10.0, 5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005,
        ],
        reference: 0.1,
        loosest: 10.0,
        tightest: 0.005,
        source: LENGTHS,
    },
    StandardValues {
        kind: ToleranceKind::Power,
        unit: "fringes",
        values: &[10.0, 5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1],
        reference: 3.0,
        loosest: 5.0,
        tightest: 0.2,
        source: FRINGES,
    },
    StandardValues {
        kind: ToleranceKind::Irregularity,
        unit: "fringes",
        values: &[2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05],
        reference: 0.5,
        loosest: 1.0,
        tightest: 0.1,
        source: FRINGES,
    },
    StandardValues {
        kind: ToleranceKind::RotationalIrregularity,
        unit: "fringes",
        values: &[2.0, 1.0, 0.5, 0.3, 0.2, 0.1, 0.05],
        reference: 0.5,
        loosest: 1.0,
        tightest: 0.1,
        source: FRINGES,
    },
    StandardValues {
        kind: ToleranceKind::Tilt,
        unit: "arcmin",
        values: &[10.0, 5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2],
        reference: 1.0,
        loosest: 5.0,
        tightest: 0.3,
        source: "workshop convention: a 1-2-3-5 series; ISO 10110-6 defines the callout, and these values are not \
                 taken from it",
    },
    StandardValues {
        kind: ToleranceKind::Decenter,
        unit: "mm",
        values: &[0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005],
        reference: 0.02,
        loosest: 0.1,
        tightest: 0.005,
        source: LENGTHS,
    },
    StandardValues {
        kind: ToleranceKind::Thickness,
        unit: "mm",
        values: &[0.5, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005],
        reference: 0.05,
        loosest: 0.2,
        tightest: 0.01,
        source: LENGTHS,
    },
    StandardValues {
        kind: ToleranceKind::Index,
        unit: "",
        values: &[0.002, 0.001, 0.0005, 0.0003, 0.0002, 0.0001],
        reference: 0.0005,
        loosest: 0.0005,
        tightest: 0.0002,
        source: "glass maker's grades: SCHOTT steps 3, 2, 1 and 0.5 are 0.0005, 0.0003, 0.0002 and 0.0001, the last for \
                 selected glasses only; 0.002 and 0.001 are ISO 12123 steps as quoted by secondary sources, not \
                 checked against the standard",
    },
    StandardValues {
        kind: ToleranceKind::AbbeNumber,
        unit: "%",
        values: &[0.8, 0.5, 0.3, 0.2, 0.1],
        reference: 0.5,
        loosest: 0.5,
        tightest: 0.2,
        source: "glass maker's grades: SCHOTT steps 3, 2, 1 and 0.5 are 0.5, 0.3, 0.2 and 0.1 %, the last for selected \
                 glasses only; 0.8 % is an ISO 12123 step as quoted by secondary sources, not checked against the \
                 standard",
    },
    StandardValues {
        kind: ToleranceKind::MountTilt,
        unit: "arcmin",
        values: &[10.0, 5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2],
        reference: 1.0,
        loosest: 5.0,
        tightest: 0.3,
        source: MOUNTS,
    },
    StandardValues {
        kind: ToleranceKind::MountDecenter,
        unit: "mm",
        values: &[0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005],
        reference: 0.02,
        loosest: 0.1,
        tightest: 0.005,
        source: MOUNTS,
    },
    StandardValues {
        kind: ToleranceKind::AxialPosition,
        unit: "mm",
        values: &[0.5, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005],
        reference: 0.05,
        loosest: 0.2,
        tightest: 0.01,
        source: MOUNTS,
    },
    StandardValues {
        kind: ToleranceKind::Roll,
        unit: "arcmin",
        values: &[120.0, 60.0, 30.0, 20.0, 10.0, 5.0, 3.0, 2.0, 1.0],
        reference: 30.0,
        loosest: 60.0,
        tightest: 5.0,
        source: MOUNTS,
    },
    StandardValues {
        kind: ToleranceKind::CementWedge,
        unit: "arcmin",
        values: &[10.0, 5.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2],
        reference: 1.0,
        loosest: 5.0,
        tightest: 0.3,
        source: MOUNTS,
    },
    StandardValues {
        kind: ToleranceKind::BondThickness,
        unit: "mm",
        values: &[0.02, 0.01, 0.005, 0.003, 0.002, 0.001],
        reference: 0.005,
        loosest: 0.005,
        tightest: 0.002,
        source: MOUNTS,
    },
];

/// The row of [`STANDARD_VALUES`] for one kind.
#[must_use]
pub fn standard_values(kind: ToleranceKind) -> &'static StandardValues {
    let row = match kind {
        ToleranceKind::Radius => 0,
        ToleranceKind::Power => 1,
        ToleranceKind::Irregularity => 2,
        ToleranceKind::RotationalIrregularity => 3,
        ToleranceKind::Tilt => 4,
        ToleranceKind::Decenter => 5,
        ToleranceKind::Thickness => 6,
        ToleranceKind::Index => 7,
        ToleranceKind::AbbeNumber => 8,
        ToleranceKind::MountTilt => 9,
        ToleranceKind::MountDecenter => 10,
        ToleranceKind::AxialPosition => 11,
        ToleranceKind::Roll => 12,
        ToleranceKind::CementWedge => 13,
        ToleranceKind::BondThickness => 14,
    };
    &STANDARD_VALUES[row]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_ladder_falls_and_holds_its_own_defaults() {
        for row in &STANDARD_VALUES {
            assert_eq!(standard_values(row.kind), row);
            assert!(row.values.windows(2).all(|pair| pair[0] > pair[1]), "{:?}", row.kind);
            for value in [row.reference, row.loosest, row.tightest] {
                assert!(row.values.contains(&value), "{:?}: {value}", row.kind);
            }
            assert!(row.tightest < row.loosest && !row.source.is_empty());
        }
    }
}
