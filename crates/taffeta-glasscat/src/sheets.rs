//! The vendors' Excel overviews: how the sheets are laid out, and the columns of
//! Schott and Ohara. [`crate::vendors`] has the columns of the others.
//!
//! All print one glass per row under one to four header rows. Columns are found
//! by their header, not by position, so an edition with inserted columns still
//! reads correctly. A filled column whose header is not known is reported, not
//! ignored, and so is a sheet without a known layout.

use std::collections::BTreeMap;
use std::path::Path;

use calamine::{Data, Reader, Sheet, SheetVisible, open_workbook_auto};
use taffeta_materials::glass_record::{
    ClassValue, DispersionData, DispersionFormula, DnDt, DnDtReference, GlassRecord, InternalTransmittance, LineIndex,
    Source,
};

use crate::{Error, vendors};
use taffeta_materials::agf::round_sig;

/// One cell, with every kind of blank folded into `Empty`.
#[derive(Debug, Clone, PartialEq)]
pub enum Cell {
    /// Nothing, blanks, `-` or an Excel error such as `#N/A` or `#REF!`.
    Empty,
    /// A number, or text that is one.
    Number(f64),
    /// Any other text, trimmed.
    Text(String),
}

impl Cell {
    fn new(data: &Data) -> Self {
        match data {
            Data::Int(value) => Self::Number(*value as f64),
            Data::Float(value) => Self::Number(round_sig(*value)),
            Data::DateTime(value) => Self::Number(value.as_f64()),
            Data::String(text) | Data::DateTimeIso(text) | Data::DurationIso(text) => Self::text(text),
            Data::Bool(_) | Data::Error(_) | Data::Empty => Self::Empty,
        }
    }

    fn text(text: &str) -> Self {
        let text = text.trim();
        if text.is_empty() || text == "-" || text.starts_with('#') {
            return Self::Empty;
        }
        text.parse()
            .ok()
            .filter(|value: &f64| value.is_finite())
            .map_or_else(|| Self::Text(text.to_owned()), Self::Number)
    }

    pub(crate) fn number(&self) -> Option<f64> {
        match self {
            Self::Number(value) => Some(*value),
            _ => None,
        }
    }

    fn class(&self) -> Option<ClassValue> {
        match self {
            Self::Empty => None,
            Self::Number(value) => Some(ClassValue::Number(*value)),
            Self::Text(text) => Some(ClassValue::Text(text.clone())),
        }
    }

    pub(crate) fn string(&self) -> Option<String> {
        match self {
            Self::Empty => None,
            Self::Number(value) => Some(value.to_string()),
            Self::Text(text) => Some(text.clone()),
        }
    }
}

/// The glasses of one workbook and the columns that were not understood.
#[derive(Debug, Default)]
pub struct SheetRecords {
    /// The vendor the layout belongs to.
    pub vendor: String,
    /// The glasses, in sheet order.
    pub glasses: Vec<GlassRecord>,
    /// Filled columns with an unknown header, and values of an unexpected kind.
    pub findings: Vec<String>,
}

/// Read a vendor workbook. The layout is recognised by its headers.
///
/// # Errors
/// [`Error::Workbook`] if the file cannot be opened or has no known layout.
pub fn read_workbook(path: &Path, file: &str) -> Result<SheetRecords, Error> {
    let fail = |message: String| Error::Workbook {
        path: path.to_owned(),
        message,
    };
    let mut workbook = open_workbook_auto(path).map_err(|error| fail(error.to_string()))?;
    let mut out = SheetRecords::default();
    let (mut unread, mut hidden) = (Vec::new(), Vec::new());
    let sheets = workbook.sheets_metadata().to_vec();
    for Sheet { name, visible, .. } in sheets {
        // Drafts, print layouts and, at NHG, last year's data.
        if visible != SheetVisible::Visible {
            hidden.push(format!("`{}`", name.trim()));
            continue;
        }
        let range = workbook
            .worksheet_range(&name)
            .map_err(|error| fail(format!("sheet `{name}`: {error}")))?;
        let (Some((rows, columns)), true) = (range.end(), range.used_cells().next().is_some()) else {
            continue;
        };
        let grid: Vec<Vec<Cell>> = (0..=rows)
            .map(|row| {
                (0..=columns)
                    .map(|column| range.get_value((row, column)).map_or(Cell::Empty, Cell::new))
                    .collect()
            })
            .collect();
        if !read_grid(&grid, file, &name, &mut out)? {
            unread.push(format!("`{}`", name.trim()));
        }
    }
    if out.glasses.is_empty() {
        return Err(fail("no sheet has the layout of a known vendor's overview".to_owned()));
    }
    if !hidden.is_empty() {
        out.findings
            .push(format!("{file}: hidden sheets skipped: {}", hidden.join(", ")));
    }
    if !unread.is_empty() {
        out.findings
            .push(format!("{file}: no glass table recognised in {}", unread.join(", ")));
    }
    Ok(out)
}

/// The filled cells of one glass, for columns whose meaning depends on another.
pub(crate) struct Row<'a> {
    headers: &'a [(String, String)],
    cells: &'a [Cell],
    /// What follows the glass name, e.g. `(abs.)` in Hikari's `J-FK5 (abs.)`.
    pub(crate) variant: &'a str,
}

impl Row<'_> {
    /// The cell under a header; `Empty` if there is no such column.
    pub(crate) fn get(&self, header: &str) -> &Cell {
        self.headers
            .iter()
            .position(|(_, name)| name == header)
            .and_then(|column| self.cells.get(column))
            .unwrap_or(&Cell::Empty)
    }
}

/// Where a cell stands.
#[derive(Clone, Copy)]
pub(crate) struct Column<'a> {
    /// The titles above the header, joined by ` | `.
    pub(crate) group: &'a str,
    /// The column header.
    pub(crate) header: &'a str,
    /// The other cells of the glass.
    pub(crate) row: &'a Row<'a>,
    /// The column's index.
    pub(crate) at: usize,
}

impl Column<'_> {
    /// Whether a column with this header stands further left.
    fn is_after(&self, header: &str) -> bool {
        self.row.headers[..self.at].iter().any(|(_, name)| name == header)
    }
}

/// How the rows around the marker row make up a column's group and header.
#[derive(Clone, Copy, PartialEq)]
enum Titles {
    /// One group row above the headers.
    Above,
    /// Three rows of titles; the lowest filled one is the header.
    Three,
    /// Headers with a second row below that subdivides `τ` and `dn/dt` columns.
    Below,
    /// Headers only.
    Single,
}

/// One vendor's layout. It is recognised by its `marker` header and the header
/// of the name column.
struct Layout {
    vendor: &'static str,
    marker: &'static str,
    /// Column of the glass name.
    name: usize,
    /// Header of the name column, in the marker row or the one above; `None` if it is elsewhere.
    title: Option<&'static str>,
    titles: Titles,
    /// First column to read.
    first: usize,
    /// Whether the sheet is a list the glass belongs to, not a table of one property.
    list: bool,
    edition: fn(file: &str, sheet: &str, grid: &[Vec<Cell>]) -> Option<String>,
    apply: fn(&mut GlassRecord, &Column, &Cell) -> bool,
}

/// Rows to search for a marker.
const HEADER_ROWS: usize = 8;

const LAYOUTS: [Layout; 10] = [
    Layout {
        vendor: "SCHOTT",
        marker: "TAUI25/2500",
        name: 0,
        title: Some("Glass"),
        titles: Titles::Above,
        first: 1,
        list: true,
        edition: |_, _, grid| grid[0].iter().find_map(Cell::number).map(iso_date),
        apply: |glass, column, cell| schott(glass, column.group, column.header, cell),
    },
    Layout {
        vendor: "OHARA",
        marker: "RW(P)",
        name: 1,
        title: Some("Glass"),
        titles: Titles::Above,
        // A running number stands before the name.
        first: 2,
        list: true,
        edition: |file, _, _| compact_date(file),
        apply: ohara,
    },
    Layout {
        vendor: "HOYA",
        marker: "DNaOH",
        name: 2,
        title: None,
        titles: Titles::Three,
        first: 0,
        list: false,
        edition: |_, sheet, _| compact_date(sheet),
        apply: vendors::hoya,
    },
    Layout {
        vendor: "NHG",
        marker: "ROH(S)",
        name: 2,
        title: Some("Glass"),
        titles: Titles::Above,
        first: 0,
        list: true,
        edition: |_, sheet, _| compact_date(sheet),
        apply: vendors::nhg,
    },
    Layout {
        vendor: "NHG",
        marker: "n0.633",
        name: 1,
        title: Some("Type"),
        titles: Titles::Above,
        first: 0,
        list: true,
        edition: |_, _, _| None,
        apply: vendors::nhg_infrared,
    },
    Layout {
        vendor: "HIKARI",
        marker: "コードCode(d)",
        name: 0,
        title: None,
        titles: Titles::Above,
        first: 1,
        list: false,
        edition: |_, _, grid| {
            let dates = grid[0][0].string()?;
            vendors::iso_text(dates.split(',').next()?)
        },
        apply: vendors::hikari,
    },
    Layout {
        vendor: "HIKARI",
        marker: "0.389",
        name: 0,
        title: None,
        titles: Titles::Above,
        first: 1,
        list: false,
        edition: |_, _, _| None,
        apply: vendors::hikari_dn_dt,
    },
    Layout {
        vendor: "CDGM",
        marker: "K1",
        name: 0,
        title: Some("Glass"),
        titles: Titles::Below,
        first: 1,
        list: true,
        edition: |file, _, _| compact_date(file),
        apply: vendors::cdgm,
    },
    Layout {
        vendor: "CDGM",
        marker: "n14μm",
        name: 0,
        title: Some("Glass"),
        titles: Titles::Below,
        first: 1,
        list: true,
        edition: |file, _, _| compact_date(file),
        apply: vendors::cdgm,
    },
    Layout {
        vendor: "SUMITA",
        marker: "GTYPE",
        name: 2,
        title: None,
        titles: Titles::Single,
        first: 0,
        list: false,
        edition: |_, _, grid| grid[0][0].string(),
        apply: vendors::sumita,
    },
];

/// `20260126` or `202608` in a file or sheet name, as `2026-01-26` or `2026-08`.
fn compact_date(text: &str) -> Option<String> {
    text.split(|c: char| !c.is_ascii_digit())
        .find_map(|digits| match digits.len() {
            6 => Some(format!("{}-{}", &digits[..4], &digits[4..])),
            8 => Some(format!("{}-{}-{}", &digits[..4], &digits[4..6], &digits[6..])),
            _ => None,
        })
}

/// The group and header of every column.
fn headers(titles: Titles, row: usize, width: usize, text: impl Fn(usize, usize) -> String) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = Vec::with_capacity(width);
    // A title stands over its first column only.
    let mut carried = [String::new(), String::new(), String::new()];
    for column in 0..width {
        let here = text(row, column);
        let title = match titles {
            Titles::Single => (String::new(), here),
            Titles::Above => {
                let group = text(row - 1, column);
                // `Remarks` in the group row over an empty header.
                let alone = here.is_empty() && !group.is_empty();
                if !group.is_empty() {
                    carried[0] = group;
                }
                let header = if alone { carried[0].clone() } else { here };
                (carried[0].clone(), header)
            }
            Titles::Below => {
                let below = text(row + 1, column);
                if !here.is_empty() {
                    carried[0].clone_from(&here);
                }
                let subdivided = carried[0].contains(['τ']) || carried[0].contains("dn/dt");
                if subdivided && !below.is_empty() {
                    (carried[0].clone(), below)
                } else {
                    (String::new(), here)
                }
            }
            Titles::Three => {
                let mut own = [
                    text(row - 3, column),
                    text(row - 2, column),
                    text(row - 1, column),
                    here,
                ];
                // The wavelength under an index's name.
                if own[1].starts_with('n') && own[3].parse::<f64>().is_ok() {
                    own[3].clear();
                }
                match own.iter().rposition(|title| !title.is_empty()) {
                    // HOYA repeats a value with more digits in an untitled column.
                    None => out.last().cloned().unwrap_or_default(),
                    Some(lowest) => {
                        for level in 0..lowest {
                            if !own[level].is_empty() {
                                carried[level].clone_from(&own[level]);
                                carried[level + 1..].iter_mut().for_each(String::clear);
                            }
                        }
                        if lowest < 3 {
                            carried[lowest..].iter_mut().for_each(String::clear);
                        }
                        if lowest == 0 {
                            carried[0].clone_from(&own[0]);
                        }
                        let group: Vec<&str> = carried[..lowest]
                            .iter()
                            .map(String::as_str)
                            .filter(|title| !title.is_empty())
                            .collect();
                        (group.join(" | "), std::mem::take(&mut own[lowest]))
                    }
                }
            }
        };
        out.push(title);
    }
    out
}

/// Read one sheet; false if it has no known layout.
fn read_grid(grid: &[Vec<Cell>], file: &str, sheet: &str, out: &mut SheetRecords) -> Result<bool, Error> {
    let raw = |row: usize, column: usize| match grid.get(row).and_then(|row| row.get(column)) {
        Some(Cell::Text(text)) => normalise(text),
        Some(Cell::Number(value)) => value.to_string(),
        _ => String::new(),
    };
    let width = grid.iter().map(Vec::len).max().unwrap_or(0);
    let found = LAYOUTS.iter().find_map(|layout| {
        (0..HEADER_ROWS.min(grid.len()))
            .find(|&row| {
                layout.title.is_none_or(|title| {
                    // NHG heads its first columns in the group row.
                    raw(row, layout.name) == title || (row > 0 && raw(row - 1, layout.name) == title)
                }) && (0..width).any(|column| raw(row, column) == layout.marker)
            })
            .map(|row| (layout, row))
    });
    let Some((layout, header)) = found else {
        return Ok(false);
    };
    let above = match layout.titles {
        Titles::Above => 1,
        Titles::Three => 3,
        Titles::Below | Titles::Single => 0,
    };
    if header < above || (!out.vendor.is_empty() && out.vendor != layout.vendor) {
        return Ok(false);
    }
    out.vendor = layout.vendor.to_owned();

    let headers = headers(layout.titles, header, width, |row, column| {
        let text = raw(row, column);
        // Hikari's cells refer to blank ones, which Excel shows as 0.
        if layout.vendor == "HIKARI" && text == "0" {
            String::new()
        } else {
            text
        }
    });
    let edition = (layout.edition)(file, sheet, grid);

    let mut unread: BTreeMap<usize, (usize, String)> = BTreeMap::new();
    for (index, cells) in grid.iter().enumerate().skip(header + 1) {
        // NHG numbers its columns below the headers.
        let Some(Cell::Text(printed)) = cells.get(layout.name) else {
            continue;
        };
        let filled = cells.iter().filter(|cell| **cell != Cell::Empty).count();
        if filled < 3 {
            out.findings.push(format!(
                "{file} sheet `{sheet}` row {}: `{printed}` has no data",
                index + 1
            ));
            continue;
        }
        let (printed, variant) = match printed.split_once(" (") {
            Some((name, _)) if layout.vendor == "HIKARI" => (name, &printed[name.len() + 1..]),
            _ => (printed.as_str(), ""),
        };
        let mut glass = GlassRecord::new(layout.vendor, zemax_name(layout.vendor, printed));
        if glass.name != printed {
            glass.aliases.push(printed.to_owned());
        }
        if layout.list {
            glass.availability.lists.push(sheet.trim().to_owned());
        }
        glass.sources.push(Source {
            file: file.to_owned(),
            location: format!("sheet `{sheet}`, row {}", index + 1),
            edition: edition.clone(),
        });
        let row = Row {
            headers: &headers,
            cells,
            variant,
        };
        for (at, cell) in cells.iter().enumerate().skip(layout.first) {
            if *cell == Cell::Empty || at == layout.name {
                continue;
            }
            let (group, header) = &headers[at];
            let column = Column {
                group,
                header,
                row: &row,
                at,
            };
            if !(layout.apply)(&mut glass, &column, cell) {
                let example = || (0, format!("{cell:?} for {}", glass.name));
                unread.entry(at).or_insert_with(example).0 += 1;
            }
        }
        finish(&mut glass);
        // Hikari has two rows per glass in its dn/dT sheet and one in the main sheet.
        match out.glasses.iter_mut().find(|other| other.name == glass.name) {
            Some(other) => crate::merge::merge(other, glass)?,
            None => out.glasses.push(glass),
        }
    }
    out.findings.extend(unread.into_iter().map(|(at, (count, example))| {
        let (group, header) = &headers[at];
        format!("{file} sheet `{sheet}`: `{group}` / `{header}` not read in {count} rows, e.g. {example}")
    }));
    Ok(true)
}

/// The spelling of a workbook name in the vendor's Zemax catalogue.
fn zemax_name(vendor: &str, printed: &str) -> String {
    match printed.strip_prefix("SCHOTT RealView®") {
        // `SCHOTT RealView® 2.0` is `REALVIEW_2.0`.
        Some(rest) => format!("REALVIEW{}", rest.replace(' ', "_").to_uppercase()),
        // Ohara pads names for alignment, `S-FPM 2`.
        None if vendor == "OHARA" => printed.replace(' ', ""),
        None => printed.to_owned(),
    }
}

/// Put accumulated tables in order.
fn finish(glass: &mut GlassRecord) {
    glass
        .optical
        .indices
        .sort_by(|a, b| b.wavelength_nm.total_cmp(&a.wavelength_nm));
    for table in &mut glass.transmission.internal {
        table.samples.sort_by(|a, b| a[0].total_cmp(&b[0]));
    }
    for table in &mut glass.thermo_optic.dn_dt {
        table.values_1e6_per_k.sort_by(|a, b| a[0].total_cmp(&b[0]));
    }
    for table in &mut glass.thermo_optic.dv_dt {
        table.values_1e3_per_k.sort_by(|a, b| a[0].total_cmp(&b[0]));
    }
}

/// One spelling for each character that the sheets write in several ways, and
/// one blank for each run of whitespace.
fn normalise(text: &str) -> String {
    let text: String = text
        .chars()
        .map(|c| match c {
            // Full-width forms of the printable ASCII characters.
            '\u{ff01}'..='\u{ff5e}' => char::from_u32(c as u32 - 0xfee0).unwrap_or(c),
            '′' | '´' | '’' => '\'',
            '–' => '-',
            '△' | '⊿' => 'Δ',
            'υ' => 'ν',
            'µ' => 'μ',
            other => other,
        })
        .collect();
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

/// Wavelengths of the spectral lines the vendors use, nm (Schott TIE-29, Ohara catalogue).
const LINES: [(&str, f64); 25] = [
    ("2325.4", 2325.42),
    ("1970.1", 1970.09),
    ("1529.6", 1529.582),
    ("1128.6", 1128.64),
    ("1060.0", 1060.0),
    ("t", 1013.98),
    ("s", 852.11),
    ("A'", 768.195),
    ("r", 706.5188),
    ("C", 656.2725),
    ("C'", 643.8469),
    ("632.8", 632.8),
    ("D", 589.2938),
    ("d", 587.5618),
    ("e", 546.074),
    ("F", 486.1327),
    ("F'", 479.9914),
    ("He-Cd", 441.57),
    ("g", 435.8343),
    ("h", 404.6561),
    ("i", 365.0146),
    ("334.1", 334.1478),
    ("312.6", 312.5663),
    ("296.7", 296.7278),
    ("280.4", 280.4),
];

/// A line by its name or wavelength: `t`, `He-Ne`, `1530`, `1060nm`, `10.6μm`.
///
/// Vendors round line wavelengths differently, so one within half a nanometre
/// of a known line is that line. Any other is labelled with its wavelength.
pub(crate) fn line(name: &str) -> Option<(String, f64)> {
    let name = if name == "He-Ne" { "632.8" } else { name };
    if let Some((line, wavelength_nm)) = LINES.iter().find(|(line, _)| *line == name) {
        return Some(((*line).to_owned(), *wavelength_nm));
    }
    let nm = vendors::nanometres(name).filter(|nm| *nm > 100.0)?;
    let nearest = LINES
        .iter()
        .min_by(|a, b| (a.1 - nm).abs().total_cmp(&(b.1 - nm).abs()))?;
    if (nearest.1 - nm).abs() <= 0.5 {
        return Some((nearest.0.to_owned(), nearest.1));
    }
    Some((nm.to_string(), nm))
}

/// `[-40/-20 deg.C]`, `(-40~-20)` or `-30/+70` as a pair.
pub(crate) fn temperatures(text: &str) -> Option<(f64, f64)> {
    let inner = text.trim_matches(['(', ')', '[', ']']).trim_end_matches("deg.C").trim();
    let (lo, hi) = inner.split_once(['/', '~'])?;
    Some((lo.trim().parse().ok()?, hi.trim().parse().ok()?))
}

pub(crate) fn push_index(glass: &mut GlassRecord, name: &str, cell: &Cell) -> bool {
    let (Some((line, wavelength_nm)), Some(n)) = (line(name), cell.number()) else {
        return false;
    };
    match line.as_str() {
        "d" => glass.optical.n_d = glass.optical.n_d.or(Some(n)),
        "e" => glass.optical.n_e = glass.optical.n_e.or(Some(n)),
        _ => {}
    }
    let indices = &mut glass.optical.indices;
    match indices.iter_mut().find(|index| index.line == line) {
        Some(index) => index.n = n,
        None => indices.push(LineIndex { line, wavelength_nm, n }),
    }
    true
}

pub(crate) fn push_dn_dt(
    glass: &mut GlassRecord,
    reference: DnDtReference,
    name: &str,
    range: &str,
    cell: &Cell,
) -> bool {
    let (Some((line, wavelength_nm)), Some((lo, hi)), Some(value)) = (line(name), temperatures(range), cell.number())
    else {
        return false;
    };
    let tables = &mut glass.thermo_optic.dn_dt;
    match tables
        .iter_mut()
        .find(|table| table.reference == reference && table.line == line)
    {
        Some(table) => table.values_1e6_per_k.push([lo, hi, value]),
        None => tables.push(DnDt {
            reference,
            line,
            wavelength_nm,
            values_1e6_per_k: vec![[lo, hi, value]],
        }),
    }
    true
}

pub(crate) fn push_transmittance(glass: &mut GlassRecord, thickness_mm: f64, wavelength_nm: f64, cell: &Cell) -> bool {
    let Some(tau) = cell.number() else {
        return false;
    };
    let tables = &mut glass.transmission.internal;
    let sample = [wavelength_nm, tau];
    match tables.iter_mut().find(|table| table.thickness_mm == thickness_mm) {
        Some(table) => table.samples.push(sample),
        None => tables.push(InternalTransmittance {
            thickness_mm,
            samples: vec![sample],
        }),
    }
    true
}

/// Put one coefficient of a three-term Sellmeier fit in its AGF slot.
pub(crate) fn push_sellmeier(glass: &mut GlassRecord, slot: usize, cell: &Cell) -> bool {
    push_coefficient(glass, DispersionFormula::Sellmeier1, slot, cell)
}

pub(crate) fn push_coefficient(glass: &mut GlassRecord, formula: DispersionFormula, slot: usize, cell: &Cell) -> bool {
    let Some(value) = cell.number() else {
        return false;
    };
    let data = glass
        .dispersion
        .get_or_insert_with(|| DispersionData::new(formula, vec![0.0; formula.arity()]));
    let fits = data.formula == formula;
    if fits {
        data.coefficients[slot] = value;
    }
    fits
}

/// Set a numeric field; false if the cell is text.
pub(crate) fn set(field: &mut Option<f64>, cell: &Cell) -> bool {
    let value = cell.number();
    if value.is_some() {
        *field = value;
    }
    value.is_some()
}

/// Read one cell of Schott's overview. False if the column is not known.
fn schott(glass: &mut GlassRecord, group: &str, header: &str, cell: &Cell) -> bool {
    let reference = if group.starts_with("Relative temperature") {
        Some(DnDtReference::Relative)
    } else if group.starts_with("Absolute temperature") {
        Some(DnDtReference::Absolute)
    } else {
        None
    };
    if let (Some(reference), Some(bracket)) = (reference, group.find('['))
        && (header == "1060nm" || header.ends_with("-line"))
    {
        let name = header.trim_end_matches("-line");
        return push_dn_dt(glass, reference, name, &group[bracket..], cell);
    }
    if let Some((thickness, wavelength)) = header.strip_prefix("TAUI").and_then(|rest| rest.split_once('/')) {
        return match (thickness.parse(), wavelength.parse()) {
            (Ok(thickness), Ok(nm)) => push_transmittance(glass, thickness, nm, cell),
            _ => false,
        };
    }
    let partials = [
        ("P ", &mut glass.optical.relative_partial_dispersions),
        ("P' ", &mut glass.optical.relative_partial_dispersions_e),
        ("DP ", &mut glass.optical.partial_dispersion_deviations),
    ];
    for (prefix, map) in partials {
        if let (Some(lines), Some(value)) = (header.strip_prefix(prefix), cell.number()) {
            map.insert(lines.to_owned(), value);
            return true;
        }
    }
    match header {
        "nd" if group != "Refractive Indices" => set(&mut glass.optical.n_d, cell),
        "ne" if group != "Refractive Indices" => set(&mut glass.optical.n_e, cell),
        "vd" => set(&mut glass.optical.v_d, cell),
        "ve" => set(&mut glass.optical.v_e, cell),
        "nF-nC" => set(&mut glass.optical.n_f_minus_n_c, cell),
        "nF'-nC'" => set(&mut glass.optical.n_f_prime_minus_n_c_prime, cell),
        "Colour code" => colour_code(glass, cell),
        "B1" => push_sellmeier(glass, 0, cell),
        "C1" => push_sellmeier(glass, 1, cell),
        "B2" => push_sellmeier(glass, 2, cell),
        "C2" => push_sellmeier(glass, 3, cell),
        "B3" => push_sellmeier(glass, 4, cell),
        "C3" => push_sellmeier(glass, 5, cell),
        "D0" => set(&mut glass.thermo_optic.d0, cell),
        "D1" => set(&mut glass.thermo_optic.d1, cell),
        "D2" => set(&mut glass.thermo_optic.d2, cell),
        "E0" => set(&mut glass.thermo_optic.e0, cell),
        "E1" => set(&mut glass.thermo_optic.e1, cell),
        "lambda" => set(&mut glass.thermo_optic.lambda_tk_um, cell),
        // The coefficient is printed twice, once as `K`.
        "K" | "Stress optical coefficient" | "Stress Optical Coefficient" => {
            set(&mut glass.mechanical.stress_optical_1e6_per_mpa, cell)
        }
        "CR" => set_class(&mut glass.chemical.climatic_cr, cell),
        "FR" => set_class(&mut glass.chemical.stain_fr, cell),
        "SR" => set_class(&mut glass.chemical.acid_sr, cell),
        "AR" => set_class(&mut glass.chemical.alkali_ar, cell),
        "PR" => set_class(&mut glass.chemical.phosphate_pr, cell),
        "WR-J" => set_class(&mut glass.chemical.water_jogis, cell),
        "SR-J" => set_class(&mut glass.chemical.acid_jogis, cell),
        "Density" => set(&mut glass.mechanical.density_g_per_cm3, cell),
        "Tg" => set(&mut glass.thermal.transformation_c, cell),
        "T13" => set(&mut glass.thermal.annealing_point_c, cell),
        "T7.6" => set(&mut glass.thermal.softening_point_c, cell),
        "AT" => set(&mut glass.thermal.yield_point_c, cell),
        "Heat capacity (cp)" => set(&mut glass.thermal.heat_capacity_j_per_g_k, cell),
        "Heat conductivity(lambda)" => set(&mut glass.thermal.conductivity_w_per_m_k, cell),
        "alpha -30/70" => push_expansion(glass, -30.0, 70.0, 1.0, cell),
        "alpha 20/300" => push_expansion(glass, 20.0, 300.0, 1.0, cell),
        "Young's modulus (E)" => set(&mut glass.mechanical.youngs_modulus_gpa, cell),
        "Poisson ratio (μ)" => set(&mut glass.mechanical.poisson_ratio, cell),
        "Knoop hardness (HK)" => set(&mut glass.mechanical.knoop_hardness, cell),
        "Abrasion hardness (HG)" => set_class(&mut glass.mechanical.grindability_hg, cell),
        "Abrasion HG-J" => set(&mut glass.mechanical.abrasion_jogis, cell),
        "Glascode" => {
            glass.codes.glass_code = match cell {
                Cell::Number(value) => Some(format!("{value:010.3}")),
                other => other.string(),
            };
            true
        }
        "Remarks" => {
            glass.availability.remarks.extend(cell.string());
            true
        }
        "Date" => {
            glass.availability.revised = cell.number().map(iso_date);
            glass.availability.revised.is_some()
        }
        "rel. Price" => set(&mut glass.availability.relative_price, cell),
        "will become inquiry glass" => {
            glass.availability.becomes_inquiry = match cell {
                Cell::Number(value) => Some(iso_date(*value)),
                other => other.string(),
            };
            true
        }
        _ => header
            .strip_prefix('n')
            .is_some_and(|line| push_index(glass, line, cell)),
    }
}

/// Read one cell of Ohara's overview. False if the column is not known.
///
/// The group titles are not used: in the i-line and non-browning sheets they
/// stand over the wrong columns.
fn ohara(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    // The last title of the i-line sheet stands one column too far left.
    let header = match (column.header, column.group) {
        ("", "特注化時期") => column.group,
        (header, _) => header,
    };
    if let Some(at) = header.find('(')
        && temperatures(&header[at..]).is_some()
    {
        let (name, range) = header.split_at(at);
        return match (name, temperatures(range)) {
            // Expansion, printed in 10⁻⁷/K.
            ("", Some((lo, hi))) => push_expansion(glass, lo, hi, 0.1, cell),
            _ => push_dn_dt(glass, DnDtReference::Relative, name, range, cell),
        };
    }
    if let Ok(nm) = header.parse() {
        return push_transmittance(glass, 10.0, nm, cell);
    }
    // The Cauchy set A0…A5 follows the Sellmeier set A1…A3, B1…B3.
    let cauchy = ["A0", "A1", "A2", "A3", "A4", "A5"]
        .iter()
        .position(|name| *name == header);
    if let Some(slot) = cauchy
        && (slot == 0 || column.is_after("A0"))
    {
        return push_coefficient(glass, DispersionFormula::Schott, slot, cell);
    }
    let sellmeier = ["A1", "B1", "A2", "B2", "A3", "B3"]
        .iter()
        .position(|name| *name == header);
    if let Some(slot) = sellmeier {
        return push_sellmeier(glass, slot, cell);
    }
    let partials = [
        ("Δθ", &mut glass.optical.partial_dispersion_deviations),
        ("θ'", &mut glass.optical.relative_partial_dispersions_e),
        ("θ", &mut glass.optical.relative_partial_dispersions),
    ];
    for (prefix, map) in partials {
        if let (Some(lines), Some(value)) = (header.strip_prefix(prefix), cell.number()) {
            map.insert(lines.to_owned(), value);
            return true;
        }
    }
    match header {
        "Code(d)" => {
            glass.codes.glass_code = six_digits(cell);
            true
        }
        "Code(e)" => {
            glass.codes.glass_code_e = six_digits(cell);
            true
        }
        // Printed first rounded, then with more digits; the later column wins.
        "νd" => set(&mut glass.optical.v_d, cell),
        "νe" => set(&mut glass.optical.v_e, cell),
        "nF-nC" => set(&mut glass.optical.n_f_minus_n_c, cell),
        "nF'-nC'" => set(&mut glass.optical.n_f_prime_minus_n_c_prime, cell),
        "λ80" => set(&mut glass.transmission.lambda_80_nm, cell),
        "(λ70)" => set(&mut glass.transmission.lambda_70_nm, cell),
        "λ5" => set(&mut glass.transmission.lambda_5_nm, cell),
        "λ0.80" => set(&mut glass.transmission.internal_lambda_80_nm, cell),
        "λ0.05" => set(&mut glass.transmission.internal_lambda_5_nm, cell),
        "B" | "G" | "R" => {
            let slot = usize::from(header != "B") + usize::from(header == "R");
            let Some(value) = cell.number() else {
                return false;
            };
            glass.transmission.colour_contribution_bgr.get_or_insert([0.0; 3])[slot] = value;
            true
        }
        "D0" => set(&mut glass.thermo_optic.d0, cell),
        "D1" => set(&mut glass.thermo_optic.d1, cell),
        "D2" => set(&mut glass.thermo_optic.d2, cell),
        "E0" => set(&mut glass.thermo_optic.e0, cell),
        "E1" => set(&mut glass.thermo_optic.e1, cell),
        "λTK" => set(&mut glass.thermo_optic.lambda_tk_um, cell),
        "StP(℃)" => set(&mut glass.thermal.strain_point_c, cell),
        "AP(℃)" => set(&mut glass.thermal.annealing_point_c, cell),
        "Tg(℃)" => set(&mut glass.thermal.transformation_c, cell),
        "At(℃)" => set(&mut glass.thermal.yield_point_c, cell),
        "SP(℃)" => set(&mut glass.thermal.softening_point_c, cell),
        "Young's (E)" => set(&mut glass.mechanical.youngs_modulus_gpa, cell),
        "Rigidity (G)" => set(&mut glass.mechanical.shear_modulus_gpa, cell),
        "Poisson's(σ)" => set(&mut glass.mechanical.poisson_ratio, cell),
        "Knoop (Hk)" => set(&mut glass.mechanical.knoop_hardness, cell),
        "Group" => set(&mut glass.mechanical.knoop_group, cell),
        "Abrasion(Aa)" => set(&mut glass.mechanical.abrasion_jogis, cell),
        // nm/cm/10⁵ Pa is 10⁻⁶/MPa.
        "β" => set(&mut glass.mechanical.stress_optical_1e6_per_mpa, cell),
        "RW(P)" => set_class(&mut glass.chemical.water_jogis, cell),
        "RA(P)" => set_class(&mut glass.chemical.acid_jogis, cell),
        "W(S)max" => set_class(&mut glass.chemical.climatic_cr, cell),
        "W(S)min" => set_class(&mut glass.chemical.climatic_cr_min, cell),
        "SR" => set_class(&mut glass.chemical.acid_sr, cell),
        "PR" => set_class(&mut glass.chemical.phosphate_pr, cell),
        "d" => set(&mut glass.mechanical.density_g_per_cm3, cell),
        _ if header.starts_with("λ(W/(m") => set(&mut glass.thermal.conductivity_w_per_m_k, cell),
        // When the glass became a special-order one.
        "特注化時期" => {
            let since = cell.string().map(|date| format!("{header} {date}"));
            glass.availability.remarks.extend(since);
            true
        }
        _ if header.contains("-n") => {
            // `nC-nt` is keyed `C,t`.
            let lines = header
                .split_once('-')
                .and_then(|(a, b)| Some((a.strip_prefix('n')?, b.strip_prefix('n')?)));
            let (Some((a, b)), Some(value)) = (lines, cell.number()) else {
                return false;
            };
            glass.optical.partial_dispersions.insert(format!("{a},{b}"), value);
            true
        }
        _ => header
            .strip_prefix('n')
            .is_some_and(|line| push_index(glass, line, cell)),
    }
}

pub(crate) fn set_class(field: &mut Option<ClassValue>, cell: &Cell) -> bool {
    *field = cell.class();
    true
}

pub(crate) fn push_expansion(glass: &mut GlassRecord, lo: f64, hi: f64, scale: f64, cell: &Cell) -> bool {
    let Some(value) = cell.number() else {
        return false;
    };
    let rows = &mut glass.thermal.expansion_1e6_per_k;
    rows.push([lo, hi, round_sig(value * scale)]);
    true
}

/// Schott's colour code `33/29`: λ₈₀ and λ₅ in 10 nm; `*` marks λ₇₀.
fn colour_code(glass: &mut GlassRecord, cell: &Cell) -> bool {
    let Cell::Text(text) = cell else {
        return false;
    };
    let transmission = &mut glass.transmission;
    transmission.colour_code = Some(text.clone());
    let Some((high, low)) = text.trim_end_matches('*').split_once('/') else {
        return false;
    };
    // `33/--` has no λ₅: the glass transmits more than 5 % at every measured wavelength.
    let nm = |digits: &str| digits.parse::<f64>().ok().map(|tens| tens * 10.0);
    if text.ends_with('*') {
        transmission.lambda_70_nm = nm(high);
    } else {
        transmission.lambda_80_nm = nm(high);
    }
    transmission.lambda_5_nm = nm(low);
    nm(high).is_some() && (nm(low).is_some() || low == "--")
}

pub(crate) fn six_digits(cell: &Cell) -> Option<String> {
    match cell {
        Cell::Number(value) => Some(format!("{value:06}")),
        other => other.string(),
    }
}

/// An Excel serial date as `YYYY-MM-DD`.
pub(crate) fn iso_date(serial: f64) -> String {
    // Days since 0000-03-01 of the proleptic Gregorian calendar; serial 25569 is 1970-01-01.
    let days = serial.floor() as i64 - 25_569 + 719_468;
    let era = days.div_euclid(146_097);
    let day_of_era = days.rem_euclid(146_097);
    let year_of_era = (day_of_era - day_of_era / 1_460 + day_of_era / 36_524 - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let shifted_month = (5 * day_of_year + 2) / 153;
    let day = day_of_year - (153 * shifted_month + 2) / 5 + 1;
    let month = if shifted_month < 10 {
        shifted_month + 3
    } else {
        shifted_month - 9
    };
    let year = year_of_era + era * 400 + i64::from(month <= 2);
    format!("{year:04}-{month:02}-{day:02}")
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A sheet from `(group, header, value)` columns with the given header row.
    fn read(header_row: usize, columns: &[(&str, &str, &str)]) -> SheetRecords {
        let row = |pick: fn(&(&str, &str, &str)) -> String| columns.iter().map(|c| Cell::text(&pick(c))).collect();
        let mut grid: Vec<Vec<Cell>> = vec![vec![Cell::Empty; columns.len()]; header_row - 1];
        grid.push(row(|c| c.0.to_owned()));
        grid.push(row(|c| c.1.to_owned()));
        grid.push(row(|c| c.2.to_owned()));
        if header_row == 3 {
            grid[0][1] = Cell::Number(45_974.0);
        }
        let mut out = SheetRecords::default();
        let read = read_grid(&grid, "f.xlsx", "Sheet", &mut out);
        assert!(matches!(read, Ok(true)), "{read:?}");
        out
    }

    #[test]
    fn schott_columns_land_in_their_fields() {
        let relative = "Relative temperature coefficients of refractive index\n [-40/-20 deg.C]";
        let absolute = "Absolute temperature coefficients of refractive index [+20/+40 deg.C]";
        let out = read(
            3,
            &[
                ("", "Glass", "N-X1"),
                ("", "nd", "1.5"),
                ("", "Colour code", "45/37*"),
                ("Constants of dispersion formula", "B1", "1.1"),
                ("", "C3", "100"),
                (relative, "1060nm", "2.6"),
                ("", "g-line", "7.8"),
                (absolute, " e-line", "3.8"),
                ("Internal transmission", "TAUI25/2500", "0.55"),
                ("", "TAUI25/400", " "),
                ("", "TAUI25/405", "0.39"),
                ("Chemical properties", "CR", "1-2"),
                ("", "FR", "#N/A"),
                ("Refractive Indices", "  nC'", "1.49"),
                ("", "  nd", "1.50001"),
                ("Relative partial dispersion", "  P' e,d ", "0.2327"),
                ("", "  DP g,F", "0.0033"),
                ("", "Glascode", "001291.510"),
                ("", "Date", "41671"),
                ("", "Novel column", "5"),
            ],
        );
        let glass = &out.glasses[0];
        assert_eq!(out.vendor, "SCHOTT");
        assert_eq!(glass.optical.n_d, Some(1.5));
        assert_eq!(glass.transmission.lambda_70_nm, Some(450.0));
        assert_eq!(glass.transmission.lambda_80_nm, None);
        assert_eq!(
            glass.dispersion.as_ref().map(|d| d.coefficients.clone()),
            Some(vec![1.1, 0.0, 0.0, 0.0, 0.0, 100.0])
        );
        let tables = &glass.thermo_optic.dn_dt;
        assert_eq!(tables.len(), 3);
        assert_eq!(
            (tables[0].reference, tables[0].wavelength_nm),
            (DnDtReference::Relative, 1060.0)
        );
        assert_eq!(tables[1].values_1e6_per_k, [[-40.0, -20.0, 7.8]]);
        assert_eq!(
            (tables[2].reference, tables[2].line.as_str()),
            (DnDtReference::Absolute, "e")
        );
        assert_eq!(tables[2].values_1e6_per_k, [[20.0, 40.0, 3.8]]);
        assert_eq!(glass.transmission.internal[0].samples, [[405.0, 0.39], [2500.0, 0.55]]);
        assert_eq!(glass.chemical.climatic_cr, Some(ClassValue::Text("1-2".to_owned())));
        assert_eq!(glass.chemical.stain_fr, None);
        assert_eq!(glass.optical.indices.len(), 2);
        assert_eq!(glass.optical.relative_partial_dispersions_e["e,d"], 0.2327);
        assert_eq!(glass.optical.partial_dispersion_deviations["g,F"], 0.0033);
        // Leading and trailing zeros of the code survive Excel's number cells.
        assert_eq!(glass.codes.glass_code.as_deref(), Some("001291.510"));
        assert_eq!(glass.availability.revised.as_deref(), Some("2014-02-01"));
        assert_eq!(glass.sources[0].edition.as_deref(), Some("2025-11-13"));
        assert_eq!(out.findings.len(), 1);
        assert!(out.findings[0].contains("Novel column"), "{}", out.findings[0]);
    }

    #[test]
    fn ohara_columns_land_in_their_fields() {
        let out = read(
            1,
            &[
                ("", "", "4"),
                ("", "Glass ", "S-FPM 2"),
                ("", "Code(d)", "001291"),
                ("REFRACTIVE INDICES", "n1530", "1.58"),
                ("ABBE NUMBER", "νd", "67.7"),
                ("ABBE NUMBER", "νd", "67.74"),
                ("PARTIAL DISPERSIONS", "nC-nA'", "0.003"),
                ("RELATIVE PARTIAL DISPERSIONS", "θ'C',t", "0.83"),
                ("CONSTANTS  OF DISPERSION FORMULA (Sellmeier)", "A2", "0.7"),
                ("", "B2", "0.014"),
                ("CCI", "B", "0"),
                ("", "R", "0.27"),
                ("INTERNAL  TRANSMISSION  (τ／10mm Thick) ", "280", "0.1"),
                ("Δn/ΔT  relative   (10-6 K-1)", "F'(-80~-60)", "-5.3"),
                ("CTE α(10-7 K-1)", "(-30~70)", "117"),
                ("", "(-100～-90)", "100"),
                ("CHEMICAL PROPERTIES", "RW(P)", "1"),
                ("", "SR", "51.3"),
                ("COLORING", "He-Ne(-40~-20)", "1.5"),
                ("", "nF'-ne", "0.004"),
                ("SPEC. GRAVITY", "d", "4.17"),
            ],
        );
        let glass = &out.glasses[0];
        assert!(out.findings.is_empty(), "{:?}", out.findings);
        assert_eq!(
            (glass.name.as_str(), &glass.aliases[..]),
            ("S-FPM2", &["S-FPM 2".to_owned()][..])
        );
        assert_eq!(glass.codes.glass_code.as_deref(), Some("001291"));
        assert_eq!(glass.optical.indices[0].wavelength_nm, 1529.582);
        assert_eq!(glass.optical.v_d, Some(67.74));
        assert_eq!(glass.optical.partial_dispersions["C,A'"], 0.003);
        assert_eq!(glass.optical.relative_partial_dispersions_e["C',t"], 0.83);
        assert_eq!(
            glass.dispersion.as_ref().map(|d| d.coefficients[2..4].to_vec()),
            Some(vec![0.7, 0.014])
        );
        assert_eq!(glass.transmission.colour_contribution_bgr, Some([0.0, 0.0, 0.27]));
        assert_eq!(glass.transmission.internal[0].samples, [[280.0, 0.1]]);
        assert_eq!(glass.thermo_optic.dn_dt[0].line, "F'");
        assert_eq!(
            glass.thermal.expansion_1e6_per_k,
            [[-30.0, 70.0, 11.7], [-100.0, -90.0, 10.0]]
        );
        assert_eq!(glass.chemical.acid_sr, Some(ClassValue::Number(51.3)));
        // Misplaced group titles do no harm.
        assert_eq!(glass.thermo_optic.dn_dt[1].wavelength_nm, 632.8);
        assert_eq!(glass.optical.partial_dispersions["F',e"], 0.004);
        assert_eq!(glass.mechanical.density_g_per_cm3, Some(4.17));
    }

    /// A sheet from its columns, each from top to bottom.
    fn columns(file: &str, sheet: &str, columns: &[&[&str]], out: &mut SheetRecords) {
        let grid: Vec<Vec<Cell>> = (0..columns[0].len())
            .map(|row| columns.iter().map(|column| Cell::text(column[row])).collect())
            .collect();
        let read = read_grid(&grid, file, sheet, out);
        assert!(matches!(read, Ok(true)), "{read:?}");
        assert!(out.findings.is_empty(), "{:?}", out.findings);
    }

    #[test]
    fn hoya_titles_span_three_rows() {
        let gradient = "Temperature Coefficient of Refractive Index nh";
        let mut out = SheetRecords::default();
        columns(
            "h.xlsx",
            "20260126data_table1",
            &[
                &["Classification", "", "", "", "◎"],
                &["Idx", "", "", "", "1"],
                &["Glass Type", "", "", "", "FC5"],
                &["Code", "", "", "", "487-704"],
                &["Refractive Index", "nd", "", "587.562", "1.48749"],
                &["Abbe- number", "νd", "", "", "70.44"],
                &["", "", "", "", "70.436"],
                &["Constants", "A1", "", "", "-9.5"],
                &["", "A1pow", "", "", "-3"],
                &["Chemical Properties", "Water", "", "ＤW", "5"],
                &["", "Latent Scratch", "", "DNaOH", "3"],
                &["Thermal", "Expansion", "α (-30/70)", "", "93"],
                &[gradient, "Relative value dn/dT", "-40 / -20", "", "-1.6"],
                &["", "Absolute value dn/dT", "-40 / -20", "", "-3.6"],
                &[
                    "Temperature Coefficient of Abbe number dνd/dT",
                    "Relative value",
                    "0 / 20",
                    "",
                    "2",
                ],
                &[
                    "Transmittance",
                    "Internal Transmittance (5mmt)",
                    "(5mmt)",
                    "2500",
                    "0.9",
                ],
                &["", "", "", "400", "0.99"],
                &["Glass Cross Reference Index", "OHARA", "", "Glass Type", "(S-FSL5)"],
                &["", "", "", "Code", "487-702"],
            ],
            &mut out,
        );
        let glass = &out.glasses[0];
        assert_eq!((glass.vendor.as_str(), glass.name.as_str()), ("HOYA", "FC5"));
        assert_eq!(glass.sources[0].edition.as_deref(), Some("2026-01-26"));
        assert_eq!(glass.codes.glass_code.as_deref(), Some("487704"));
        assert_eq!((glass.optical.n_d, glass.optical.v_d), (Some(1.48749), Some(70.436)));
        assert_eq!(glass.dispersion.as_ref().map(|fit| fit.coefficients[1]), Some(-0.0095));
        assert_eq!(glass.chemical.water_jogis, Some(ClassValue::Number(5.0)));
        assert_eq!(glass.chemical.latent_scratch_naoh, Some(ClassValue::Number(3.0)));
        assert_eq!(glass.thermal.expansion_1e6_per_k, [[-30.0, 70.0, 9.3]]);
        let tables = &glass.thermo_optic.dn_dt;
        assert_eq!(
            (tables[0].line.as_str(), tables[0].values_1e6_per_k[0]),
            ("h", [-40.0, -20.0, -1.6])
        );
        assert_eq!(tables[1].reference, DnDtReference::Absolute);
        assert_eq!(glass.thermo_optic.dv_dt[0].values_1e3_per_k, [[0.0, 20.0, 2.0]]);
        let internal = &glass.transmission.internal[0];
        assert_eq!((internal.thickness_mm, internal.samples.len()), (5.0, 2));
        let similar = &glass.availability.similar_glasses[0];
        assert_eq!(
            (similar.vendor.as_str(), similar.code.as_deref()),
            ("OHARA", Some("487-702"))
        );
    }

    #[test]
    fn cdgm_and_nhg_share_a_vocabulary() {
        let mut out = SheetRecords::default();
        columns(
            "CDGM202609.xlsx",
            "optical glass",
            &[
                &["Glass", "", "H-K9L"],
                &["nt", "1013.98", "1.50731"],
                &["n1529.58", "", "1.50091"],
                &["K1", "", "1.03"],
                &["L3", "", "103.5"],
                &["Ps,t", "", "0.27"],
                &["P'C',s", "", "0.58"],
                &["RA(S)", "", "1"],
                &["α-30/70℃(10-7/K)", "", "76"],
                &["E(107Pa)", "", "7920"],
                &["λ80 /λ5", "", "330/-"],
                &["τ(5mm)", "2400", "0.8"],
                &["", "400", "0.999"],
                &["dn/dt relative(10-6/℃) for C'", "-60~-40", "1.3"],
                &["Relative Price", "", "10"],
            ],
            &mut out,
        );
        let glass = &out.glasses[0];
        assert_eq!(glass.sources[0].edition.as_deref(), Some("2026-09"));
        assert_eq!(glass.optical.indices[0].wavelength_nm, 1529.582);
        assert_eq!(glass.optical.relative_partial_dispersions["s,t"], 0.27);
        assert_eq!(glass.optical.relative_partial_dispersions_e["C',s"], 0.58);
        assert_eq!(glass.dispersion.as_ref().map(|fit| fit.coefficients[5]), Some(103.5));
        assert_eq!(glass.chemical.acid_surface, Some(ClassValue::Number(1.0)));
        assert_eq!(glass.thermal.expansion_1e6_per_k, [[-30.0, 70.0, 7.6]]);
        assert_eq!(glass.mechanical.youngs_modulus_gpa, Some(79.2));
        assert_eq!(
            (glass.transmission.lambda_80_nm, glass.transmission.lambda_5_nm),
            (Some(330.0), None)
        );
        assert_eq!(glass.transmission.internal[0].samples, [[400.0, 0.999], [2400.0, 0.8]]);
        assert_eq!(glass.thermo_optic.dn_dt[0].line, "C'");
        assert_eq!(glass.availability.relative_price, Some(1.0));

        let mut out = SheetRecords::default();
        columns(
            "n.xlsx",
            "NHG's optical glass 202608",
            &[
                &["", "Recommended products", "", "", "★★"],
                &["", "No.", "", "0", "1"],
                &["", "Glass", "", "1", "H-FK61"],
                &["", "Abbe-number", "υd", "3", "81.61"],
                &["", "Deviation", "△Pg,F", "4", "0.03"],
                &["", "Absolute dn/dT (10-6/℃)", "He-Ne -60～-40", "5", "-7.1"],
                &["", "Chemical Properties", "ROH(S)", "6", "2"],
                &["", "Thermal", "α-50/80℃ (10-7/℃)", "7", "140"],
                &["", "Coloration Code", "λ80(λ70)/λ5", "8", "(410)/365"],
                &["", "Reltive price", "Weight", "9", "85"],
            ],
            &mut out,
        );
        let glass = &out.glasses[0];
        assert_eq!(glass.availability.recommendation.as_deref(), Some("★★"));
        assert_eq!(glass.optical.v_d, Some(81.61));
        assert_eq!(glass.optical.partial_dispersion_deviations["g,F"], 0.03);
        assert_eq!(glass.thermo_optic.dn_dt[0].reference, DnDtReference::Absolute);
        assert_eq!(glass.thermal.expansion_1e6_per_k, [[-50.0, 80.0, 14.0]]);
        assert_eq!(
            (glass.transmission.lambda_80_nm, glass.transmission.lambda_70_nm),
            (None, Some(410.0))
        );
        assert_eq!(glass.availability.relative_price, Some(8.5));
    }

    #[test]
    fn hikaris_two_sheets_make_one_glass() {
        let mut out = SheetRecords::default();
        columns(
            "k.xlsx",
            "Data",
            &[
                &["2025-6-1, 2024-4-1", "硝種 Glass type", "0", "J-FK5"],
                &["", "コード Glass code", "コードCode(d)", "487703"],
                &["", "屈折率 Refractive index", "ｔ 1.01398", "1.47912"],
                &["", "0", "1.529582", "1.47314"],
                &["", "部分分散比 Relative partial dispersion", "C'-t/ F'-C'", "0.9424"],
                &["", "分散曲線係数 Coefficients of nine terms", "A1･λ^2", "-0.009"],
                &["", "フィッティング誤差 Fitting error", "可視域σ Visible（1E-6）", "0.3"],
                &["", "分散曲線係数 Coefficients of three terms", "Ｑ1", "81.7"],
                &[
                    "",
                    "フィッティング誤差 Fitting error",
                    "赤外域σ Infrared（1E-6）",
                    "6.7",
                ],
                &[
                    "",
                    "機械的性質 Mechanical properties",
                    "ヌープ硬さHｋ Knoop hardness",
                    "432 (4)",
                ],
                &["", "比重SG Specific gravity", "0", "2.45"],
                &["", "相対 Relative Δn/ΔT 0ºC to +20ºC （1E-6/ºC）", "d", "-1.5"],
            ],
            &mut out,
        );
        let range = "Δn/ΔT 0ºC to +20ºC （1E-6/ºC）";
        columns(
            "k.xlsx",
            "dn dT",
            &[
                &["硝種", "", "J-FK5 (rel.)", "J-FK5 (abs.)"],
                &[range, "d", "-1.5", "-2.8"],
                &["", "0.389", "-0.8", "-2.2"],
            ],
            &mut out,
        );
        assert_eq!(out.glasses.len(), 1);
        let glass = &out.glasses[0];
        assert!(glass.conflicts.is_empty(), "{:?}", glass.conflicts);
        assert_eq!(glass.sources[0].edition.as_deref(), Some("2025-06-01"));
        assert_eq!(glass.optical.indices.len(), 2);
        assert_eq!(glass.optical.relative_partial_dispersions_e["C',t"], 0.9424);
        assert_eq!(
            glass.dispersion.as_ref().and_then(|fit| fit.fit_error_visible),
            Some(3e-7)
        );
        let other = &glass.dispersion_alternatives[0];
        assert_eq!((other.coefficients[1], other.fit_error_infrared), (81.7, Some(6.7e-6)));
        assert_eq!(
            (glass.mechanical.knoop_hardness, glass.mechanical.knoop_group),
            (Some(432.0), Some(4.0))
        );
        assert_eq!(glass.mechanical.density_g_per_cm3, Some(2.45));
        let lines: Vec<_> = glass
            .thermo_optic
            .dn_dt
            .iter()
            .map(|table| (table.reference, table.line.as_str()))
            .collect();
        let (relative, absolute) = (DnDtReference::Relative, DnDtReference::Absolute);
        assert_eq!(
            lines,
            [(relative, "d"), (relative, "389"), (absolute, "d"), (absolute, "389")]
        );
    }

    #[test]
    fn sumita_columns_use_their_neighbours_and_units() {
        let mut out = SheetRecords::default();
        columns(
            "s.xlsx",
            "Ver.14.02.01",
            &[
                &["Ver 14.02.01", "No.", "1"],
                &["", "GTYPE", "434950"],
                &["46352", "", "K-CaFK95"],
                &["", "CA'", "0.359"],
                &["", "E", "718"],
                &["", "High-Range", "+50/+200"],
                &["", "a-High", "167"],
                &["", "Cp", "730"],
                &["", "C80", "33"],
                &["", "T1_thick", "3"],
                &["", "T1_300 ", "0.506"],
                &["", "abs-40/-20_1548.1", "-7.3"],
            ],
            &mut out,
        );
        let glass = &out.glasses[0];
        assert_eq!(
            (glass.name.as_str(), glass.codes.glass_code.as_deref()),
            ("K-CaFK95", Some("434950"))
        );
        assert_eq!(glass.optical.relative_partial_dispersions["C,A'"], 0.359);
        assert_eq!(glass.mechanical.youngs_modulus_gpa, Some(71.8));
        assert_eq!(glass.thermal.expansion_1e6_per_k, [[50.0, 200.0, 16.7]]);
        assert_eq!(glass.thermal.heat_capacity_j_per_g_k, Some(0.73));
        assert_eq!(glass.transmission.lambda_80_nm, Some(330.0));
        assert_eq!(glass.transmission.internal[0].samples, [[300.0, 0.506]]);
        assert_eq!(glass.transmission.internal[0].thickness_mm, 3.0);
        assert_eq!(glass.thermo_optic.dn_dt[0].reference, DnDtReference::Absolute);
    }

    #[test]
    fn lines_go_by_name_or_wavelength() {
        assert_eq!(line("1530"), Some(("1529.6".to_owned(), 1529.582)));
        assert_eq!(line("1.014μm"), Some(("t".to_owned(), 1013.98)));
        assert_eq!(line("10.6μm"), Some(("10600".to_owned(), 10_600.0)));
        assert_eq!(line("1064"), Some(("1064".to_owned(), 1064.0)));
        assert_eq!(line("x"), None);
    }

    #[test]
    fn workbook_names_match_the_zemax_catalogue() {
        assert_eq!(zemax_name("OHARA", "S-FPM 2"), "S-FPM2");
        assert_eq!(zemax_name("SCHOTT", "N-BK7"), "N-BK7");
        assert_eq!(
            zemax_name("SCHOTT", "SCHOTT RealView® 1.9 lightweight"),
            "REALVIEW_1.9_LIGHTWEIGHT"
        );
    }

    #[test]
    fn a_colour_code_may_lack_its_lower_limit() {
        let mut glass = GlassRecord::default();
        assert!(colour_code(&mut glass, &Cell::text("33/--")));
        assert_eq!(glass.transmission.lambda_80_nm, Some(330.0));
        assert_eq!(glass.transmission.lambda_5_nm, None);
        assert!(!colour_code(&mut glass, &Cell::text("clear")));
    }

    #[test]
    fn serial_dates_convert() {
        assert_eq!(iso_date(25_569.0), "1970-01-01");
        assert_eq!(iso_date(45_351.0), "2024-02-29");
        assert_eq!(iso_date(45_657.0), "2024-12-31");
    }
}
