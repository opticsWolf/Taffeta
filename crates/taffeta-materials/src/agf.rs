//! Zemax AGF catalogues, every field of every record.
//!
//! | line | fields |
//! |---|---|
//! | `CC` | catalogue comment |
//! | `NM` | name, formula, glass code, n_d, V_d, exclude-from-substitution, status, melt frequency |
//! | `GC` | glass comment |
//! | `ED` | α(−30…70 °C), α(100…300 °C), density, ΔP_g,F, ignore-expansion flag; NHG and Schott use other ranges |
//! | `CD` | dispersion coefficients, zero-padded to 8 or 10 slots |
//! | `TD` | D₀, D₁, D₂, E₀, E₁, λ_TK, reference temperature; SI units, λ in µm |
//! | `MD` | Young's modulus, Poisson's ratio, Knoop hardness, heat capacity (J/(kg·K)), conductivity |
//! | `BD` | wavelength (µm), stress-optical coefficient K, and two components with K = second − first |
//! | `OD` | relative price, CR, FR, SR, AR, PR, or the vendor's own classes in those slots |
//! | `LD` | range of the dispersion formula, µm |
//! | `IT` | wavelength (µm), internal transmittance, thickness (mm) |
//!
//! `MD` and `BD` are not in the published format description. Their slots were
//! identified by comparing Schott's AGF with Schott's own workbook, where all
//! of about 150 glasses present in both agree to the printed digits. The
//! meaning of the `ED` and `OD` slots for each vendor was found the same way.
//!
//! Catalogues mark missing values as `_`, `-`, `-1` or 0, depending on the
//! line; each becomes an absent field, not a number.
//!
//! Glasses come out as [`GlassRecord`]s, the same type the catalogue files
//! hold, and get their material from [`GlassRecord::material`].

use taffeta_core::material::MaterialLibrary;

use crate::glass_record::{
    ClassValue, DispersionData, DispersionFormula, GlassRecord, GlassStatus, InternalTransmittance, Source,
};

/// The vendors whose own use of the `ED` and `OD` slots is known.
pub const VENDORS: [&str; 7] = ["SCHOTT", "OHARA", "HOYA", "CDGM", "NHG", "HIKARI", "SUMITA"];

/// The vendor an AGF file name mentions, one of [`VENDORS`].
#[must_use]
pub fn vendor_of(file: &str) -> Option<&'static str> {
    let file = file.to_uppercase();
    VENDORS.into_iter().find(|vendor| file.contains(vendor))
}

/// Round to 12 significant digits: removes the noise of a unit conversion,
/// `0.1 · 133 = 13.3`, without touching published digits.
#[must_use]
pub fn round_sig(value: f64) -> f64 {
    format!("{value:.11e}").parse().unwrap_or(value)
}

/// The glasses of one AGF file and what could not be read.
#[derive(Debug, Default)]
pub struct AgfRecords {
    /// The glasses, in file order.
    pub glasses: Vec<GlassRecord>,
    /// Fields that were not understood, each naming its glass and line.
    pub findings: Vec<String>,
}

impl AgfRecords {
    /// The glasses as materials, scoped by vendor, and a message for each glass
    /// that has no usable dispersion formula.
    #[must_use]
    pub fn library(&self) -> (MaterialLibrary, Vec<String>) {
        let mut library = MaterialLibrary::new();
        let unusable = self
            .glasses
            .iter()
            .filter_map(|glass| glass.register(&mut library).err())
            .map(|error| error.to_string())
            .collect();
        (library, unusable)
    }
}

/// Read every record of an AGF catalogue.
#[must_use]
pub fn read_agf(vendor: &str, file: &str, text: &str) -> AgfRecords {
    let mut out = AgfRecords::default();
    let mut edition = None;
    let mut open: Option<(GlassRecord, Option<u32>)> = None;
    for (index, raw) in text.trim_start_matches('\u{feff}').lines().enumerate() {
        let line = raw.trim();
        let (key, rest) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
        let tokens: Vec<&str> = rest.split_whitespace().collect();
        let at = index + 1;
        if key == "NM" {
            out.glasses.extend(open.take().map(|(glass, _)| glass));
            let mut glass = GlassRecord::new(vendor, tokens.first().copied().unwrap_or_default());
            glass.sources.push(Source {
                file: file.to_owned(),
                location: format!("line {at}"),
                edition: edition.clone(),
            });
            let formula = name_line(&mut glass, &tokens);
            if let Some(printed) = number(&tokens, 3).filter(|value| *value < 1.0) {
                out.findings.push(format!(
                    "{file} line {at}, {}: n_d = {printed} is not an index; dropped",
                    glass.name
                ));
            }
            open = Some((glass, formula));
            continue;
        }
        if key == "CC" {
            edition = edition.or_else(|| comment(rest));
            continue;
        }
        if key.is_empty() || key.starts_with(['!', '#']) {
            continue;
        }
        let Some((glass, formula)) = open.as_mut() else {
            out.findings
                .push(format!("{file} line {at}: `{key}` before the first glass"));
            continue;
        };
        if let Err(message) = property_line(glass, *formula, key, rest, &tokens) {
            out.findings
                .push(format!("{file} line {at}, {}: {message}", glass.name));
        }
    }
    out.glasses.extend(open.map(|(glass, _)| glass));
    for glass in &mut out.glasses {
        for table in &mut glass.transmission.internal {
            table.samples.sort_by(|a, b| a[0].total_cmp(&b[0]));
        }
    }
    out
}

/// Read `NM`; returns the formula code.
fn name_line(glass: &mut GlassRecord, tokens: &[&str]) -> Option<u32> {
    // Schott writes some integers as `2.00000E+00`.
    let integer = |slot: usize| number(tokens, slot).filter(|value| value.fract() == 0.0);
    // Placeholders such as `1` are not codes.
    glass.codes.glass_code = tokens
        .get(2)
        .filter(|code| code.split('.').next().is_some_and(|digits| digits.len() == 6))
        .map(|code| (*code).to_owned());
    // Infrared glasses are opaque at the d line and carry `n_d = 1` as a filler.
    let printed = number(tokens, 3);
    glass.optical.n_d = printed.filter(|value| *value > 1.0);
    if printed != Some(1.0) {
        glass.optical.v_d = number(tokens, 4).filter(|value| *value > 0.0);
    }
    glass.availability.exclude_from_substitution = integer(5) == Some(1.0);
    glass.availability.status = match integer(6).map(|value| value as i64) {
        Some(0) => Some(GlassStatus::Standard),
        Some(1) => Some(GlassStatus::Preferred),
        Some(2) => Some(GlassStatus::Obsolete),
        Some(3) => Some(GlassStatus::Special),
        Some(4) => Some(GlassStatus::Melt),
        _ => None,
    };
    glass.availability.melt_frequency = integer(7).filter(|value| *value > 0.0).map(ClassValue::Number);
    integer(1).filter(|value| *value > 0.0).map(|value| value as u32)
}

fn property_line(
    glass: &mut GlassRecord,
    formula: Option<u32>,
    key: &str,
    rest: &str,
    tokens: &[&str],
) -> Result<(), String> {
    match key {
        "GC" => glass.availability.remarks.extend(comment(rest)),
        "CD" => glass.dispersion = Some(coefficients(formula, tokens)?),
        "LD" => {
            glass.optical.formula_range_nm = match (number(tokens, 0), number(tokens, 1)) {
                (Some(lo), Some(hi)) if 0.0 < lo && lo < hi => Some([scaled(lo, 1e3), scaled(hi, 1e3)]),
                _ => return Err(format!("`LD {rest}` is not a wavelength range")),
            };
        }
        "ED" => {
            // Schott's own workbook gives 20…300 °C for the second value.
            let upper = if glass.vendor == "SCHOTT" { 20.0 } else { 100.0 };
            let positive = |slot| number(tokens, slot).filter(|value| *value > 0.0);
            // NHG's first value is the workbook's -50…80 °C.
            let (low, high) = if glass.vendor == "NHG" {
                (-50.0, 80.0)
            } else {
                (-30.0, 70.0)
            };
            let ranges = [(0, low, high), (1, upper, 300.0)];
            glass.thermal.expansion_1e6_per_k = ranges
                .into_iter()
                .filter_map(|(slot, lo, hi)| Some([lo, hi, positive(slot)?]))
                .collect();
            glass.mechanical.density_g_per_cm3 = positive(2);
            // A zero is a value here, unless the whole line is unfilled.
            let filled = (0..3).any(|slot| positive(slot).is_some());
            if let Some(value) = number(tokens, 3).filter(|value| filled || *value != 0.0) {
                let deviations = &mut glass.optical.partial_dispersion_deviations;
                deviations.insert("g,F".to_owned(), value);
            }
            glass.thermal.ignore_expansion = number(tokens, 4).is_some_and(|value| value != 0.0);
            if tokens.iter().skip(5).any(|token| token.parse() != Ok(0.0)) {
                return Err(format!("`ED {rest}` has values past the five known slots"));
            }
        }
        "TD" => {
            let values: Vec<f64> = (0..6).filter_map(|slot| number(tokens, slot)).collect();
            // The indices are quoted at this temperature even without constants.
            glass.thermo_optic.reference_temperature_c = number(tokens, 6);
            if values.iter().all(|value| *value == 0.0) {
                return Ok(());
            }
            let [d0, d1, d2, e0, e1, lambda_tk] = values[..] else {
                return Err(format!("`TD {rest}` does not have six constants"));
            };
            let thermo = &mut glass.thermo_optic;
            (thermo.d0, thermo.d1, thermo.d2) = (Some(d0), Some(d1), Some(d2));
            (thermo.e0, thermo.e1, thermo.lambda_tk_um) = (Some(e0), Some(e1), Some(lambda_tk));
        }
        "MD" => {
            let positive = |slot| number(tokens, slot).filter(|value| *value > 0.0);
            glass.mechanical.youngs_modulus_gpa = positive(0);
            glass.mechanical.poisson_ratio = positive(1);
            glass.mechanical.knoop_hardness = positive(2);
            glass.thermal.heat_capacity_j_per_g_k = positive(3).map(|value| scaled(value, 1e-3));
            glass.thermal.conductivity_w_per_m_k = positive(4);
        }
        "BD" => {
            let mechanical = &mut glass.mechanical;
            if let Some(coefficient) = number(tokens, 1) {
                mechanical.stress_optical_1e6_per_mpa = Some(coefficient);
                mechanical.stress_optical_wavelength_nm = number(tokens, 0).map(|um| scaled(um, 1e3));
            }
            mechanical.stress_optical_components_1e6_per_mpa =
                number(tokens, 2).zip(number(tokens, 3)).map(|(a, b)| [a, b]);
        }
        "OD" => {
            // NHG's prices take its BK7 equivalent as 10, the others' as 1.
            let base = if glass.vendor == "NHG" { 0.1 } else { 1.0 };
            glass.availability.relative_price = number(tokens, 0)
                .filter(|value| *value > 0.0)
                .map(|value| scaled(value, base));
            let chemical = &mut glass.chemical;
            // The slots are named after Schott's classes. HOYA, CDGM, NHG and SUMITA
            // put their own there, which test other things.
            let cr = match glass.vendor.as_str() {
                "HOYA" => &mut chemical.water_jogis,
                _ => &mut chemical.climatic_cr,
            };
            *cr = class(tokens, 1);
            chemical.stain_fr = class(tokens, 2);
            let sr = match glass.vendor.as_str() {
                "HOYA" | "SUMITA" => &mut chemical.acid_jogis,
                "CDGM" | "NHG" => &mut chemical.acid_surface,
                _ => &mut chemical.acid_sr,
            };
            *sr = class(tokens, 3);
            chemical.alkali_ar = class(tokens, 4);
            chemical.phosphate_pr = class(tokens, 5);
        }
        "IT" => {
            let (Some(um), Some(tau), Some(thickness_mm)) = (number(tokens, 0), number(tokens, 1), number(tokens, 2))
            else {
                return Err(format!("`IT {rest}` is not a transmittance sample"));
            };
            let sample = [scaled(um, 1e3), tau];
            let tables = &mut glass.transmission.internal;
            match tables.iter_mut().find(|table| table.thickness_mm == thickness_mm) {
                Some(table) => table.samples.push(sample),
                None => tables.push(InternalTransmittance {
                    thickness_mm,
                    samples: vec![sample],
                }),
            }
        }
        _ => return Err(format!("unknown line `{key} {rest}`")),
    }
    Ok(())
}

/// The formula with its coefficients, without the zero padding.
fn coefficients(code: Option<u32>, tokens: &[&str]) -> Result<DispersionData, String> {
    let formula = code
        .and_then(DispersionFormula::from_zemax_code)
        .ok_or_else(|| format!("dispersion formula {code:?} is not known; coefficients dropped"))?;
    let values: Vec<f64> = (0..tokens.len()).filter_map(|slot| number(tokens, slot)).collect();
    let arity = formula.arity();
    if values.len() != tokens.len() || values.len() < arity {
        return Err(format!("unreadable coefficients dropped: `{}`", tokens.join(" ")));
    }
    if values[arity..].iter().any(|value| *value != 0.0) {
        return Err(format!(
            "{formula:?} takes {arity} coefficients but later slots are filled; dropped"
        ));
    }
    if values.iter().all(|value| *value == 0.0) {
        return Err("all dispersion coefficients are zero; dropped".to_owned());
    }
    Ok(DispersionData::new(formula, values[..arity].to_vec()))
}

fn number(tokens: &[&str], slot: usize) -> Option<f64> {
    tokens.get(slot)?.parse().ok().filter(|value: &f64| value.is_finite())
}

fn scaled(value: f64, factor: f64) -> f64 {
    round_sig(value * factor)
}

/// A durability class; `-1`, `_` and `-` mean not given.
fn class(tokens: &[&str], slot: usize) -> Option<ClassValue> {
    let token = *tokens.get(slot)?;
    match token.parse::<f64>() {
        Ok(value) => (value >= 0.0).then_some(ClassValue::Number(value)),
        Err(_) => token
            .contains(|c: char| c.is_ascii_digit())
            .then(|| ClassValue::Text(token.to_owned())),
    }
}

/// A comment with runs of whitespace collapsed, or nothing if it is blank.
fn comment(text: &str) -> Option<String> {
    // NHG's file is GBK-encoded, where the bytes `A1 E6` are the degree sign.
    let text = text.split_whitespace().collect::<Vec<_>>().join(" ").replace("¡æ", "℃");
    (!text.is_empty()).then_some(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "\
CC SCHOTT  April 2024
NM F2 2 620364.360 1.62004 36.37 0 1 -
GC lead\tcontaining   glass type
ED 8.200000 9.200000 3.599000 0.000200 0
CD 1.345333590E+00 9.977438710E-03 2.090731760E-01 4.704507670E-02 9.373571620E-01 1.118867640E+02 0.0E+00 0.0E+00
TD 1.510000E-06 1.560000E-08 -2.780000E-11 9.340000E-07 1.040000E-09 2.500000E-01 2.000000E+01
MD 57.00 0.22 420 557.000 0.78
BD 0.588 2.77 0.80 3.57
OD 1.2 1-2 0.0 -1.0 _ 1.3
LD 3.20000E-01 2.50000E+00
IT 4.00000E-01 9.85000E-01 2.50000E+01
IT 3.90000E-01 9.77000E-01 2.50000E+01
IT 4.00000E-01 9.94000E-01 1.00000E+01
NM BARE 2.00000E+00 1 1 60 1 2 0
ED 0 0 0 0 0 0
CD _ 1 2 3 4 5
TD 0 0 0 0 0 0 20
XX 1
";

    #[test]
    fn every_line_of_a_record_is_kept() {
        let read = read_agf("SCHOTT", "s.agf", SAMPLE);
        let f2 = &read.glasses[0];
        assert_eq!((f2.vendor.as_str(), f2.name.as_str()), ("SCHOTT", "F2"));
        assert_eq!(f2.codes.glass_code.as_deref(), Some("620364.360"));
        assert_eq!((f2.optical.n_d, f2.optical.v_d), (Some(1.62004), Some(36.37)));
        assert_eq!(f2.availability.status, Some(GlassStatus::Preferred));
        assert_eq!(f2.availability.remarks, ["lead containing glass type"]);
        assert_eq!(f2.availability.melt_frequency, None);
        assert_eq!(f2.thermal.expansion_1e6_per_k, [[-30.0, 70.0, 8.2], [20.0, 300.0, 9.2]]);
        assert_eq!(f2.mechanical.density_g_per_cm3, Some(3.599));
        assert_eq!(f2.optical.partial_dispersion_deviations["g,F"], 0.0002);
        assert_eq!(f2.dispersion.as_ref().map(|d| d.coefficients.len()), Some(6));
        assert_eq!(f2.thermo_optic.d0, Some(1.51e-6));
        assert_eq!(f2.thermo_optic.reference_temperature_c, Some(20.0));
        assert_eq!(f2.mechanical.youngs_modulus_gpa, Some(57.0));
        assert_eq!(f2.thermal.heat_capacity_j_per_g_k, Some(0.557));
        assert_eq!(f2.mechanical.stress_optical_wavelength_nm, Some(588.0));
        assert_eq!(f2.mechanical.stress_optical_components_1e6_per_mpa, Some([0.8, 3.57]));
        assert_eq!(f2.chemical.climatic_cr, Some(ClassValue::Text("1-2".to_owned())));
        assert_eq!(f2.chemical.stain_fr, Some(ClassValue::Number(0.0)));
        assert_eq!((&f2.chemical.acid_sr, &f2.chemical.alkali_ar), (&None, &None));
        assert_eq!(f2.optical.formula_range_nm, Some([320.0, 2500.0]));
        let internal = &f2.transmission.internal;
        assert_eq!(internal[0].samples, [[390.0, 0.977], [400.0, 0.985]]);
        assert_eq!((internal[1].thickness_mm, internal[1].samples.len()), (10.0, 1));
        assert_eq!(f2.sources[0].edition.as_deref(), Some("SCHOTT April 2024"));
    }

    #[test]
    fn glasses_become_materials_and_the_unusable_one_is_named() {
        let (library, unusable) = read_agf("SCHOTT", "s.agf", SAMPLE).library();
        let f2 = library
            .resolve("F2", &["SCHOTT"])
            .map(|found| found.winner.value.clone());
        let f2 = f2.unwrap_or_else(|| panic!("F2 must have loaded"));
        assert!((f2.n(587.5618) - 1.62004).abs() < 1e-5);
        assert_eq!(f2.validity_nm(), Some((320.0, 2500.0)));
        assert!(library.get("BARE").is_none());
        assert_eq!(unusable.len(), 1);
        assert!(unusable[0].contains("BARE"), "{unusable:?}");
        assert_eq!(vendor_of("Schott_Opt.AGF"), Some("SCHOTT"));
        assert_eq!(vendor_of("mine.agf"), None);
    }

    #[test]
    fn vendors_fill_the_slots_with_their_own_quantities() {
        let read = |vendor: &str| {
            let text = "NM X 2 517642 1.5168 64.2 0 1 1\nED 7.6 8.8 2.52 0 0\nOD 10 2 1 3 4 5\n";
            read_agf(vendor, "x.agf", text).glasses.remove(0)
        };
        let class = |value: f64| Some(ClassValue::Number(value));
        let hoya = read("HOYA");
        assert_eq!(
            (&hoya.chemical.water_jogis, &hoya.chemical.climatic_cr),
            (&class(2.0), &None)
        );
        assert_eq!(
            (&hoya.chemical.acid_jogis, &hoya.chemical.acid_sr),
            (&class(3.0), &None)
        );
        assert_eq!(hoya.availability.relative_price, Some(10.0));
        let nhg = read("NHG");
        assert_eq!(
            (&nhg.chemical.climatic_cr, &nhg.chemical.acid_surface),
            (&class(2.0), &class(3.0))
        );
        assert_eq!(nhg.availability.relative_price, Some(1.0));
        assert_eq!(nhg.thermal.expansion_1e6_per_k[0], [-50.0, 80.0, 7.6]);
        assert_eq!(read("SUMITA").chemical.acid_jogis, class(3.0));
        assert_eq!(read("SCHOTT").chemical.acid_sr, class(3.0));
    }

    #[test]
    fn placeholders_are_absent_and_unread_lines_are_reported() {
        let read = read_agf("SCHOTT", "s.agf", SAMPLE);
        let bare = &read.glasses[1];
        assert_eq!(bare.codes.glass_code, None);
        assert_eq!((bare.optical.n_d, bare.optical.v_d), (None, None));
        assert_eq!(bare.availability.status, Some(GlassStatus::Obsolete));
        assert!(bare.availability.exclude_from_substitution);
        assert_eq!(bare.dispersion, None);
        assert_eq!(bare.thermo_optic.reference_temperature_c, Some(20.0));
        assert_eq!(bare.thermo_optic.schott(), None);
        assert_eq!(bare.mechanical, Default::default());
        assert!(bare.optical.partial_dispersion_deviations.is_empty());
        assert_eq!(read.findings.len(), 2, "{:?}", read.findings);
        assert!(read.findings[0].contains("line 16, BARE: unreadable coefficients"));
        assert!(read.findings[1].contains("unknown line `XX 1`"));
    }
}
