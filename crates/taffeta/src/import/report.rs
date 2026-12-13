//! What an import could not express, in one list.
//!
//! A conversion from a `.zmx` file into a [`SequentialSystem`] is a projection:
//! the file's surface table is richer than the sequential model (multiconfig,
//! pickups, backward propagation, surface types this crate has no setter for).
//! Everything the projection had to approximate, ignore or refuse is recorded
//! here, with the surface and the file line it came from, so no data is dropped
//! in silence.
//!
//! [`SequentialSystem`]: taffeta_seq::SequentialSystem

use core::fmt;

use taffeta_io::{Warning, WarningKind};

/// What kind of data an [`ImportWarning`] is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ImportWarningKind {
    /// A surface type the sequential row model cannot build was converted to
    /// its conic base.
    UnsupportedSurfaceType,
    /// A solve was preserved in the file model but not applied.
    SolveNotApplied,
    /// A pickup was preserved but not applied.
    PickupNotApplied,
    /// An operand that can change the ray path was not applied.
    UnappliedOperand,
    /// Data the file declared inactive, or a record the reader does not read,
    /// was not used.
    IgnoredData,
    /// A glass was modelled from the file's `n_d`/`V_d` hints because the
    /// catalogue does not hold it, or as a constant index when only one hint is
    /// given.
    GlassModelled,
    /// Multiple loaded glasses matched at the winning spelling rank.
    GlassAmbiguous,
    /// No GCAT catalogue had the glass; a different catalogue supplied it.
    GlassOutsideCatalogues,
    /// The aperture the file declares differs from what the sequential model
    /// can carry, or was overridden by the file's own entrance pupil diameter.
    Aperture,
    /// A coordinate break could not be applied at the vertex the file puts it
    /// at, or carries a thickness the sequential model cannot express.
    CoordinateBreak,
    /// A field coordinate had to be interpreted to fit the sequential model.
    FieldCoordinate,
    /// A grating is traced into one diffraction order: the file gives no
    /// efficiency model, so the other orders are not emitted.
    GratingOrder,
}

impl fmt::Display for ImportWarningKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::UnsupportedSurfaceType => "surface type not modelled",
            Self::SolveNotApplied => "solve not applied",
            Self::PickupNotApplied => "pickup not applied",
            Self::UnappliedOperand => "operand not applied",
            Self::IgnoredData => "data ignored",
            Self::GlassModelled => "glass modelled",
            Self::GlassAmbiguous => "ambiguous glass",
            Self::GlassOutsideCatalogues => "glass found outside GCAT",
            Self::Aperture => "aperture adjusted",
            Self::CoordinateBreak => "coordinate break approximated",
            Self::FieldCoordinate => "field coordinate interpreted",
            Self::GratingOrder => "grating order not split",
        })
    }
}

/// One finding of an import.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ImportWarning {
    /// Index of the surface in the file's own numbering, when the finding is
    /// about one surface.
    pub surface: Option<usize>,
    /// 1-based line of the file, when the finding came from the reader.
    pub line: Option<usize>,
    /// What kind of data it is about.
    pub kind: ImportWarningKind,
    /// The surface, record and what is wrong with it.
    pub detail: String,
}

impl ImportWarning {
    /// A finding about a surface of the model.
    #[must_use]
    pub fn surface(surface: usize, kind: ImportWarningKind, detail: impl Into<String>) -> Self {
        Self {
            surface: Some(surface),
            line: None,
            kind,
            detail: detail.into(),
        }
    }

    /// A finding about the whole system.
    #[must_use]
    pub fn system(kind: ImportWarningKind, detail: impl Into<String>) -> Self {
        Self {
            surface: None,
            line: None,
            kind,
            detail: detail.into(),
        }
    }

    /// Translates one of the reader's findings into an import finding.
    ///
    /// The reader keeps the file line; the surface is not tracked per line, so
    /// a reader finding names the line only.
    #[must_use]
    pub fn from_reader(warning: &Warning) -> Self {
        let kind = match warning.kind {
            WarningKind::SolveNotInterpreted => ImportWarningKind::SolveNotApplied,
            WarningKind::PickupNotInterpreted => ImportWarningKind::PickupNotApplied,
            WarningKind::UnmodelledOperand => ImportWarningKind::UnappliedOperand,
            WarningKind::InactiveDataDropped | WarningKind::IgnoredTokens | WarningKind::DanglingIndex => {
                ImportWarningKind::IgnoredData
            }
        };
        Self {
            surface: None,
            line: Some(warning.line),
            kind,
            detail: warning.detail.clone(),
        }
    }
}

impl fmt::Display for ImportWarning {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match (self.surface, self.line) {
            (Some(surface), _) => write!(f, "Surface {surface}: {} ({})", self.detail, self.kind),
            (None, Some(line)) => write!(f, "Line {line}: {} ({})", self.detail, self.kind),
            (None, None) => write!(f, "{} ({})", self.detail, self.kind),
        }
    }
}

/// Everything an import approximated, in the order it was found.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct ImportReport {
    /// The findings, in the order the conversion met them.
    pub warnings: Vec<ImportWarning>,
}

impl ImportReport {
    /// An empty report.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Records a finding.
    pub fn push(&mut self, warning: ImportWarning) {
        self.warnings.push(warning);
    }

    /// Records a finding about a surface.
    pub fn surface(&mut self, surface: usize, kind: ImportWarningKind, detail: impl Into<String>) {
        self.push(ImportWarning::surface(surface, kind, detail));
    }

    /// Records a finding about the whole system.
    pub fn system(&mut self, kind: ImportWarningKind, detail: impl Into<String>) {
        self.push(ImportWarning::system(kind, detail));
    }

    /// Carries one of the reader's findings into the report.
    pub fn carry(&mut self, warning: &Warning) {
        self.push(ImportWarning::from_reader(warning));
    }

    /// How many findings there are.
    #[must_use]
    pub fn len(&self) -> usize {
        self.warnings.len()
    }

    /// Whether there are no findings.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.warnings.is_empty()
    }

    /// The findings about one surface.
    #[must_use]
    pub fn about(&self, surface: usize) -> Vec<&ImportWarning> {
        self.warnings.iter().filter(|w| w.surface == Some(surface)).collect()
    }
}

impl fmt::Display for ImportReport {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.warnings.is_empty() {
            return f.write_str("no findings");
        }
        for (i, warning) in self.warnings.iter().enumerate() {
            if i > 0 {
                f.write_str("\n")?;
            }
            write!(f, "{warning}")?;
        }
        Ok(())
    }
}
