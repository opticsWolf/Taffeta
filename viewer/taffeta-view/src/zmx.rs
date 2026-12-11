use std::path::Path;

use taffeta::import::{ImportWarningKind, ImportedSystem};
use taffeta::io::{FormatParseError, SurfaceType, text, zmx};

type ImportResult<T> = Result<T, Box<dyn std::error::Error>>;

/// Read a sequential Zemax file with the viewer's built-in glass catalogue.
/// Surfaces whose geometry, glass, aperture or coating cannot be represented
/// are rejected with their file surface number.
pub fn load_zmx(path: &Path) -> ImportResult<ImportedSystem> {
    if !path
        .extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("zmx"))
    {
        return Err(format!("{} is not a .zmx file", path.display()).into());
    }
    let bytes = std::fs::read(path).map_err(|error| format!("{}: {error}", path.display()))?;
    import_zmx(&bytes)
}

/// Read a Zemax byte stream. The reader decodes Windows and Unicode encodings
/// and converts the model to millimetres and nanometres.
pub fn import_zmx(bytes: &[u8]) -> ImportResult<ImportedSystem> {
    let source = text::decode(bytes)?;
    let mut model = zmx::read(&source).map_err(|error| {
        parse_error_line(&error).map_or_else(
            || error.to_string(),
            |line| at_source_line(&source, line, &error.to_string()),
        )
    })?;
    let catalogue = taffeta::materials::presets();
    for (index, surface) in model.surfaces.iter().enumerate() {
        let number = surface.index.unwrap_or(index);
        let unsupported = if !matches!(
            surface.surface_type,
            SurfaceType::Standard | SurfaceType::EvenAsphere
        ) {
            Some(format!(
                "{} geometry is outside the viewer's supported file types",
                surface.surface_type
            ))
        } else if let Some(coating) = surface
            .coating
            .as_deref()
            .filter(|name| !name.eq_ignore_ascii_case("NONE") && !name.is_empty())
        {
            Some(format!("the coating {coating} cannot be represented"))
        } else if !surface.solves.is_empty() || surface.aperture_is_floating {
            Some(
                "an aperture, solve or pickup needs to be evaluated by the originating design"
                    .into(),
            )
        } else if index == 0
            && (surface.curvature_per_mm != 0.0
                || surface.semi_diameter_mm > 0.0
                || surface.aperture.is_some()
                || surface.is_stop
                || surface.is_mirror()
                || surface.surface_type != SurfaceType::Standard)
        {
            Some("the object must be a clear reference plane".into())
        } else {
            None
        };
        if let Some(reason) = unsupported {
            return Err(format!("Surface {number}: {reason}").into());
        }
    }

    if let Some(warning) = model.warnings.first() {
        return Err(at_source_line(&source, warning.line, &warning.to_string()).into());
    }

    // ENPD describes launch rays. The importer's default would use it to
    // resize the stop, so pass it to the viewer's fan separately.
    let entrance_pupil = model.entrance_pupil_diameter_mm.take();
    if entrance_pupil.is_some_and(|diameter| !diameter.is_finite() || diameter <= 0.0) {
        return Err("The entrance pupil diameter must be positive and finite".into());
    }
    let mut imported = taffeta::import::from_model(&model, &catalogue)?;
    imported.aperture.entrance_pupil_diameter_mm = entrance_pupil;
    for warning in &imported.report.warnings {
        if warning.kind == ImportWarningKind::FieldCoordinate && model.fields.is_empty() {
            continue;
        }
        let detail =
            if warning.surface.is_none() && warning.kind == ImportWarningKind::GlassModelled {
                format!("Surface 0: {warning}")
            } else {
                warning.to_string()
            };
        return Err(detail.into());
    }
    Ok(imported)
}

fn at_source_line(source: &str, line: usize, diagnostic: &str) -> String {
    let number = source
        .lines()
        .take(line)
        .filter_map(|line| {
            let mut words = line.split_whitespace();
            let operand = words.next()?;
            operand
                .eq_ignore_ascii_case("SURF")
                .then(|| words.next())
                .flatten()
        })
        .last();
    number.map_or_else(
        || diagnostic.to_owned(),
        |surface| format!("Surface {surface}: {diagnostic}"),
    )
}

fn parse_error_line(error: &FormatParseError) -> Option<usize> {
    match *error {
        FormatParseError::MissingOperandValue { line, .. }
        | FormatParseError::InvalidFloat { line, .. }
        | FormatParseError::InvalidInteger { line, .. }
        | FormatParseError::NonFiniteNumber { line, .. }
        | FormatParseError::InvalidSurfaceIndex { line, .. }
        | FormatParseError::UnsupportedMode { line, .. }
        | FormatParseError::UnitAfterSurface { line, .. }
        | FormatParseError::UnsupportedUnit { line, .. }
        | FormatParseError::UnsupportedSurfaceType { line, .. }
        | FormatParseError::UnsupportedParameter { line, .. }
        | FormatParseError::UnsupportedAperture { line, .. }
        | FormatParseError::IgnoredSurface { line, .. }
        | FormatParseError::SyntaxError { line, .. } => Some(line),
        FormatParseError::NoSurfaces | FormatParseError::TextDecode(_) => None,
    }
}
