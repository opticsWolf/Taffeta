//! Column meanings of the CDGM, HIKARI, HOYA, NHG and SUMITA workbooks.
//!
//! [`crate::sheets`] finds the layout and walks the cells; each function here
//! puts one cell in its field and returns false for a column it does not know.
//! Units were checked against the same vendor's AGF catalogue where both print
//! the value.

use taffeta_materials::glass_record::{
    DispersionData, DispersionFormula, DnDtReference, DvDt, GlassRecord, SimilarGlass,
};

use crate::sheets::{
    Cell, Column, iso_date, push_coefficient, push_dn_dt, push_expansion, push_index, push_sellmeier,
    push_transmittance, set, set_class, six_digits, temperatures,
};
use taffeta_materials::agf::round_sig;

/// Set a field in another unit than the printed one.
fn set_scaled(field: &mut Option<f64>, scale: f64, cell: &Cell) -> bool {
    let value = cell.number().map(|value| round_sig(value * scale));
    if value.is_some() {
        *field = value;
    }
    value.is_some()
}

fn set_text(field: &mut Option<String>, cell: &Cell) -> bool {
    *field = cell.string();
    true
}

/// A wavelength such as `2400nm`, `10.6μm` or a bare number of nanometres, in nm.
pub(crate) fn nanometres(text: &str) -> Option<f64> {
    if let Some(um) = text.strip_suffix("μm") {
        return um.trim().parse::<f64>().ok().map(|um| round_sig(um * 1e3));
    }
    text.trim_end_matches("nm").trim().parse().ok()
}

/// `C'` and `t` out of `nC'-nt`, `C'-t` or `C'_t`, `,`-joined.
fn line_pair(text: &str, separator: char) -> Option<String> {
    let (a, b) = text.split_once(separator)?;
    let name = |text: &str| {
        let text = text.trim();
        let text = text.strip_prefix('n').unwrap_or(text);
        nanometres(text)
            .filter(|_| text.ends_with("μm"))
            .map_or_else(|| text.to_owned(), |nm| nm.to_string())
    };
    let (a, b) = (name(a), name(b));
    (!a.is_empty() && !b.is_empty()).then(|| format!("{a},{b}"))
}

/// `λ80/λ5` in nm, either of which may be missing. A first value in
/// parentheses is λ70.
fn colour_pair(glass: &mut GlassRecord, seventy: bool, cell: &Cell) -> bool {
    let Some(text) = cell.string() else { return false };
    let Some((high, low)) = text.split_once('/') else {
        return false;
    };
    let nm = |text: &str| text.trim().trim_matches(['(', ')']).parse::<f64>().ok();
    let transmission = &mut glass.transmission;
    if seventy || high.trim().starts_with('(') {
        transmission.lambda_70_nm = nm(high).or(transmission.lambda_70_nm);
    } else {
        transmission.lambda_80_nm = nm(high).or(transmission.lambda_80_nm);
    }
    transmission.lambda_5_nm = nm(low).or(transmission.lambda_5_nm);
    nm(high).is_some() || nm(low).is_some()
}

/// The same for the internal transmittance.
fn internal_pair(glass: &mut GlassRecord, cell: &Cell) -> bool {
    let Some(text) = cell.string() else { return false };
    let Some((high, low)) = text.split_once('/') else {
        return false;
    };
    let nm = |text: &str| text.trim().parse::<f64>().ok();
    glass.transmission.internal_lambda_80_nm = nm(high);
    glass.transmission.internal_lambda_5_nm = nm(low);
    nm(high).is_some() || nm(low).is_some()
}

fn push_colour_contribution(glass: &mut GlassRecord, slot: usize, cell: &Cell) -> bool {
    let Some(value) = cell.number() else { return false };
    // The index is relative to blue: `B` is 0 where a vendor leaves it out.
    glass.transmission.colour_contribution_bgr.get_or_insert([0.0; 3])[slot] = value;
    true
}

/// Another vendor's glass, or its code in the next column.
fn similar(glass: &mut GlassRecord, vendor: &str, is_code: bool, cell: &Cell) -> bool {
    let Some(text) = cell.string() else { return false };
    let list = &mut glass.availability.similar_glasses;
    if !is_code {
        list.push(SimilarGlass {
            vendor: vendor.to_owned(),
            name: text,
            code: None,
        });
        return true;
    }
    match list.last_mut().filter(|entry| entry.vendor == vendor) {
        Some(entry) => {
            entry.code = Some(text);
            true
        }
        None => false,
    }
}

/// Columns that every one of these vendors heads alike. `None` if unknown.
fn common(glass: &mut GlassRecord, header: &str, cell: &Cell) -> Option<bool> {
    let optical = &mut glass.optical;
    let thermo = &mut glass.thermo_optic;
    let known = match header {
        "νd" => set(&mut optical.v_d, cell),
        "νe" => set(&mut optical.v_e, cell),
        "nF-nC" => set(&mut optical.n_f_minus_n_c, cell),
        "nF'-nC'" => set(&mut optical.n_f_prime_minus_n_c_prime, cell),
        "D0" => set(&mut thermo.d0, cell),
        "D1" => set(&mut thermo.d1, cell),
        "D2" => set(&mut thermo.d2, cell),
        "E0" => set(&mut thermo.e0, cell),
        "E1" => set(&mut thermo.e1, cell),
        "λTK" | "λTk" | "λTK(μm)" | "lambdaTK" => set(&mut thermo.lambda_tk_um, cell),
        _ => {
            if let Some(slot) = ["A0", "A1", "A2", "A3", "A4", "A5"]
                .iter()
                .position(|name| *name == header)
            {
                return Some(push_coefficient(glass, DispersionFormula::Schott, slot, cell));
            }
            let maps = [
                ("ΔP", &mut optical.partial_dispersion_deviations),
                ("P'", &mut optical.relative_partial_dispersions_e),
                ("P", &mut optical.relative_partial_dispersions),
            ];
            for (prefix, map) in maps {
                if let Some(lines) = header.strip_prefix(prefix) {
                    let lines = line_pair(lines, ',').or_else(|| line_pair(lines, '_'));
                    let (Some(lines), Some(value)) = (lines, cell.number()) else {
                        return None;
                    };
                    map.insert(lines, value);
                    return Some(true);
                }
            }
            let rest = header.strip_prefix('n')?;
            if let Some((_, second)) = rest.split_once("-n")
                && !second.is_empty()
            {
                optical
                    .partial_dispersions
                    .insert(line_pair(header, '-')?, cell.number()?);
                return Some(true);
            }
            push_index(glass, rest, cell)
        }
    };
    Some(known)
}

/// The shared vocabulary of the CDGM and NHG sheets.
fn chinese(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    let (group, header) = (column.group, column.header);
    let compact: String = header.split_whitespace().collect();
    // `He-Ne -60~-40` (NHG), or `-60~-40` under `dn/dt relative(10-6/℃) for t` (CDGM).
    if let Some((_, name)) = group.split_once("/℃) for ") {
        return push_dn_dt(glass, DnDtReference::Relative, name, header, cell);
    }
    if let Some((name, range)) = header.rsplit_once(' ')
        && temperatures(range).is_some()
    {
        let reference = if group.starts_with("Absolute") {
            DnDtReference::Absolute
        } else {
            DnDtReference::Relative
        };
        return push_dn_dt(glass, reference, name, range, cell);
    }
    // `(-40~80)℃ relative value dn/dt` over one wavelength per column.
    if let Some((range, _)) = group.split_once("℃ ").filter(|(range, _)| range.starts_with('(')) {
        return nanometres(&compact)
            .is_some_and(|nm| push_dn_dt(glass, DnDtReference::Relative, &nm.to_string(), range, cell));
    }
    if let Some(at) = group.find('τ') {
        let thickness = group[at..]
            .trim_start_matches(['τ', '('])
            .split("mm")
            .next()
            .and_then(|digits| digits.parse().ok());
        return match (thickness, nanometres(&compact)) {
            (Some(thickness), Some(nm)) => push_transmittance(glass, thickness, nm, cell),
            _ => false,
        };
    }
    if let Some(range) = compact.strip_prefix('α') {
        let range = range.split('℃').next().unwrap_or_default();
        let range = range.split("(10-7").next().unwrap_or_default();
        return temperatures(range).is_some_and(|(lo, hi)| push_expansion(glass, lo, hi, 0.1, cell));
    }
    if ["OHARA", "CDGM", "HOYA", "SUMITA", "SCHOTT"].contains(&group) {
        return similar(glass, group, header == "Code", cell);
    }
    if let Some(centre) = compact.strip_prefix('ν').and_then(|text| text.strip_suffix("μm")) {
        let centre = centre.trim_end_matches(".0");
        let Some(value) = cell.number() else { return false };
        glass.optical.infrared_abbe_numbers.insert(centre.to_owned(), value);
        return true;
    }
    if let Some(slot) = ["A", "B", "C", "D", "E", "F"].iter().position(|name| *name == header) {
        return push_coefficient(glass, DispersionFormula::Herzberger, slot, cell);
    }
    if let Some(slot) = ["K1", "L1", "K2", "L2", "K3", "L3"]
        .iter()
        .position(|name| *name == header)
    {
        return push_sellmeier(glass, slot, cell);
    }
    match compact.as_str() {
        // The name and code are repeated for readers scrolled to the right.
        "Glass" | "Type" | "No." => true,
        "Code" => {
            glass.codes.glass_code = glass.codes.glass_code.take().or_else(|| six_digits(cell));
            true
        }
        "Compostion" | "Composition" => set_text(&mut glass.chemical.composition, cell),
        "D0" if group == "Chemical Properties" => set_class(&mut glass.chemical.water_intrinsic, cell),
        "DW" => set_class(&mut glass.chemical.water_jogis, cell),
        "DA" => set_class(&mut glass.chemical.acid_jogis, cell),
        "CR" => set_class(&mut glass.chemical.climatic_cr, cell),
        "RC(S)" => set_class(&mut glass.chemical.weathering_surface, cell),
        "RA(S)" => set_class(&mut glass.chemical.acid_surface, cell),
        "ROH(S)" => set_class(&mut glass.chemical.alkali_ar, cell),
        "RP(S)" => set_class(&mut glass.chemical.phosphate_pr, cell),
        "TBlue" => set_class(&mut glass.chemical.stain_fr, cell),
        "Tg(℃)" => set(&mut glass.thermal.transformation_c, cell),
        "Ts(℃)" => set(&mut glass.thermal.yield_point_c, cell),
        "T1014.5(℃)" => set(&mut glass.thermal.strain_point_c, cell),
        "T1013(℃)" => set(&mut glass.thermal.annealing_point_c, cell),
        "T107.6(℃)" => set(&mut glass.thermal.softening_point_c, cell),
        "λ" | "λ[W/(m·K)]" | "λ(W/mK)" => set(&mut glass.thermal.conductivity_w_per_m_k, cell),
        "Cp" | "cp[J/(g·K)]" | "Cp[J/(g·K)]" | "Cp(J/gK)" => set(&mut glass.thermal.heat_capacity_j_per_g_k, cell),
        "βC" | "βd" | "βF" => push_annealing(glass, &compact, cell),
        // 10⁷ Pa is 1 kgf/mm², the usual unit of Knoop hardness.
        "HK(107Pa)" => set(&mut glass.mechanical.knoop_hardness, cell),
        "FA" => set(&mut glass.mechanical.abrasion_jogis, cell),
        "E(107Pa)" => set_scaled(&mut glass.mechanical.youngs_modulus_gpa, 0.01, cell),
        "G(107Pa)" => set_scaled(&mut glass.mechanical.shear_modulus_gpa, 0.01, cell),
        "E(GPa)" => set(&mut glass.mechanical.youngs_modulus_gpa, cell),
        "G(GPa)" => set(&mut glass.mechanical.shear_modulus_gpa, cell),
        "μ" => set(&mut glass.mechanical.poisson_ratio, cell),
        "εr" => set(&mut glass.optical.dielectric_constant, cell),
        "σb(MPa)" | "弯曲强度(Mpa)" => set(&mut glass.mechanical.flexural_strength_mpa, cell),
        "压缩强度(MPa)" => set(&mut glass.mechanical.compressive_strength_mpa, cell),
        "弯曲弹性模量(GPa)" => set(&mut glass.mechanical.flexural_modulus_gpa, cell),
        "B(10-12/Pa)" => set(&mut glass.mechanical.stress_optical_1e6_per_mpa, cell),
        "ρ(g/cm3)" => set(&mut glass.mechanical.density_g_per_cm3, cell),
        "λ80/λ5" | "λ80(λ70)/λ5" => colour_pair(glass, false, cell),
        "λ70/λ5" => colour_pair(glass, true, cell),
        "λτ80/λτ5" => internal_pair(glass, cell),
        "Δλ(%)" => set(&mut glass.transmission.solarization_percent, cell),
        "MeltFrequency" | "MeltingFrequency" => set_class(&mut glass.availability.melt_frequency, cell),
        // Both print H-K9L as 10; the AGF field is relative to it.
        "RelativePrice" | "Weight" => set_scaled(&mut glass.availability.relative_price, 0.1, cell),
        // The price by weight times the density.
        "Volume" => true,
        "ProductionMethod" => set_text(&mut glass.availability.production_method, cell),
        "Recommendedproducts" => set_text(&mut glass.availability.recommendation, cell),
        "Remarks" => {
            glass.availability.remarks.extend(cell.string());
            true
        }
        "Update" => revised(glass, cell),
        _ => common(glass, &compact, cell).unwrap_or(false),
    }
}

fn push_annealing(glass: &mut GlassRecord, header: &str, cell: &Cell) -> bool {
    let (Some(line), Some(value)) = (header.strip_prefix('β'), cell.number()) else {
        return false;
    };
    let map = &mut glass.thermo_optic.annealing_rate_index_change;
    map.insert(line.to_owned(), value);
    true
}

/// Keep the latest revision date: `20190614`, `2015-4-1` or an Excel date.
fn revised(glass: &mut GlassRecord, cell: &Cell) -> bool {
    let date = match cell {
        Cell::Number(value) if *value > 1e7 => {
            let digits = format!("{value:08}");
            Some(format!("{}-{}-{}", &digits[..4], &digits[4..6], &digits[6..]))
        }
        Cell::Number(value) => Some(iso_date(*value)),
        Cell::Text(text) => iso_text(text),
        Cell::Empty => None,
    };
    let known = date.is_some();
    glass.availability.revised = glass.availability.revised.take().max(date);
    known
}

/// `2015-4-1` as `2015-04-01`.
pub(crate) fn iso_text(text: &str) -> Option<String> {
    let mut parts = text.split('-').map(|part| part.trim().parse::<u32>().ok());
    let (year, month, day) = (parts.next()??, parts.next()??, parts.next()??);
    parts.next().is_none().then(|| format!("{year:04}-{month:02}-{day:02}"))
}

pub(crate) fn cdgm(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    chinese(glass, column, cell)
}

pub(crate) fn nhg(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    chinese(glass, column, cell)
}

/// NHG's infrared sheet heads indices with bare micrometres, `n10.6`.
pub(crate) fn nhg_infrared(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    let compact: String = column.header.split_whitespace().collect();
    let micrometres = |text: &str| text.parse::<f64>().is_ok().then(|| format!("{text}μm"));
    let header = match compact.split_once('-') {
        Some((a, b)) => {
            let part = |text: &str| text.strip_prefix('n').and_then(micrometres);
            part(a).zip(part(b)).map(|(a, b)| format!("n{a}-n{b}"))
        }
        None => ["n", "ν"].iter().find_map(|prefix| {
            compact
                .strip_prefix(prefix)
                .and_then(micrometres)
                .map(|um| format!("{prefix}{um}"))
        }),
    };
    let header = header.as_deref().unwrap_or(column.header);
    chinese(glass, &Column { header, ..*column }, cell)
}

pub(crate) fn hoya(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    let (group, header) = (column.group, column.header);
    if group.starts_with("Temperature Coefficient") && temperatures(header).is_some() {
        let reference = if group.contains("| Absolute") {
            DnDtReference::Absolute
        } else {
            DnDtReference::Relative
        };
        // `… of Refractive Index nh 404.66 (×10-6/℃) | …`, `… of Abbe number dνd/dT …`.
        if let Some((_, rest)) = group.split_once("Refractive Index n") {
            let name = rest.split_whitespace().next().unwrap_or_default();
            return push_dn_dt(glass, reference, name, header, cell);
        }
        let name = group.split_once("dν").and_then(|(_, rest)| rest.split_once('/'));
        return name.is_some_and(|(name, _)| push_dv_dt(glass, reference, name, header, cell));
    }
    if let Some((_, thickness)) = group.split_once("Internal Transmittance (") {
        let thickness = thickness.split("mm").next().and_then(|digits| digits.parse().ok());
        return match (thickness, nanometres(header)) {
            (Some(thickness), Some(nm)) => push_transmittance(glass, thickness, nm, cell),
            _ => false,
        };
    }
    if let Some((_, vendor)) = group.split_once("Cross Reference Index | ") {
        return similar(glass, vendor, header == "Code", cell);
    }
    if let Some(range) = header.strip_prefix("α ") {
        return temperatures(range).is_some_and(|(lo, hi)| push_expansion(glass, lo, hi, 0.1, cell));
    }
    // Coefficients are printed as mantissa and power of ten.
    if header.starts_with('A') && header.ends_with("pow") {
        return cell.number().is_some();
    }
    if let Some(slot) = ["A0", "A1", "A2", "A3", "A4", "A5"]
        .iter()
        .position(|name| *name == header)
    {
        let power = column.row.get(&format!("{header}pow")).number();
        return match (cell.number(), power) {
            (Some(mantissa), Some(power)) => {
                let value = Cell::Number(round_sig(mantissa * 10f64.powf(power)));
                push_coefficient(glass, DispersionFormula::Schott, slot, &value)
            }
            _ => false,
        };
    }
    match header {
        "Classification" => set_text(&mut glass.availability.recommendation, cell),
        "Idx" => true,
        "Code" => {
            glass.codes.glass_code = cell.string().map(|code| code.replace('-', ""));
            true
        }
        "DW" => set_class(&mut glass.chemical.water_jogis, cell),
        "DA" => set_class(&mut glass.chemical.acid_jogis, cell),
        "Tblue" => set_class(&mut glass.chemical.stain_fr, cell),
        "DNaOH" => set_class(&mut glass.chemical.latent_scratch_naoh, cell),
        "DSTPP" => set_class(&mut glass.chemical.latent_scratch_stpp, cell),
        "D0" if group.starts_with("Chemical") => set_class(&mut glass.chemical.water_intrinsic, cell),
        "DH" => set_class(&mut glass.chemical.climatic_cr, cell),
        "Tg" => set(&mut glass.thermal.transformation_c, cell),
        "Ts" => set(&mut glass.thermal.yield_point_c, cell),
        "T1014.5" => set(&mut glass.thermal.strain_point_c, cell),
        "T1013" => set(&mut glass.thermal.annealing_point_c, cell),
        "T107.6" => set(&mut glass.thermal.softening_point_c, cell),
        "λ" => set(&mut glass.thermal.conductivity_w_per_m_k, cell),
        "Cp" => set(&mut glass.thermal.heat_capacity_j_per_g_k, cell),
        "HK" => set(&mut glass.mechanical.knoop_hardness, cell),
        "HKrank" => set(&mut glass.mechanical.knoop_group, cell),
        "FA" => set(&mut glass.mechanical.abrasion_jogis, cell),
        "E" => set(&mut glass.mechanical.youngs_modulus_gpa, cell),
        "G" if group.starts_with("Mechanical") => set(&mut glass.mechanical.shear_modulus_gpa, cell),
        "μ" => set(&mut glass.mechanical.poisson_ratio, cell),
        "σb" => set(&mut glass.mechanical.flexural_strength_mpa, cell),
        "B" => set(&mut glass.mechanical.stress_optical_1e6_per_mpa, cell),
        "d" => set(&mut glass.mechanical.density_g_per_cm3, cell),
        "βC" | "βd" | "βF" | "βg" => push_annealing(glass, header, cell),
        "λ80" => set(&mut glass.transmission.lambda_80_nm, cell),
        "λ70" => set(&mut glass.transmission.lambda_70_nm, cell),
        "λ5" => set(&mut glass.transmission.lambda_5_nm, cell),
        "λτ80" => set(&mut glass.transmission.internal_lambda_80_nm, cell),
        "λτ5" => set(&mut glass.transmission.internal_lambda_5_nm, cell),
        "G" => push_colour_contribution(glass, 1, cell),
        "R" => push_colour_contribution(glass, 2, cell),
        "x" | "y" => {
            let Some(value) = cell.number() else { return false };
            glass.transmission.chromaticity_xy.get_or_insert([0.0; 2])[usize::from(header == "y")] = round_sig(value);
            true
        }
        "Remarks" => {
            glass.availability.remarks.extend(cell.string());
            true
        }
        "Update" => revised(glass, cell),
        _ => common(glass, header, cell).unwrap_or(false),
    }
}

fn push_dv_dt(glass: &mut GlassRecord, reference: DnDtReference, line: &str, range: &str, cell: &Cell) -> bool {
    let (Some((lo, hi)), Some(value)) = (temperatures(range), cell.number()) else {
        return false;
    };
    let tables = &mut glass.thermo_optic.dv_dt;
    match tables
        .iter_mut()
        .find(|table| table.reference == reference && table.line == line)
    {
        Some(table) => table.values_1e3_per_k.push([lo, hi, value]),
        None => tables.push(DvDt {
            reference,
            line: line.to_owned(),
            values_1e3_per_k: vec![[lo, hi, value]],
        }),
    }
    true
}

pub(crate) fn hikari(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    let (group, header) = (column.group, column.header);
    if group.contains("Relative Δn/ΔT") || group.starts_with("Δn/ΔT") {
        return hikari_dn_dt(glass, column, cell);
    }
    if group.contains("Refractive index") {
        // `t 1.01398`, or a bare wavelength in micrometres.
        let name = header.split_whitespace().next().unwrap_or_default();
        return match name.parse::<f64>() {
            Ok(um) => push_index(glass, &round_sig(um * 1e3).to_string(), cell),
            Err(_) => push_index(glass, name, cell),
        };
    }
    if group.contains("Partial dispersion") || group.contains("Relative partial") {
        let (Some(value), optical) = (cell.number(), &mut glass.optical) else {
            return false;
        };
        let (lines, map) = match header.split_once('/') {
            None => (header, &mut optical.partial_dispersions),
            Some((lines, base)) if base.contains('\'') => (lines, &mut optical.relative_partial_dispersions_e),
            Some((lines, _)) => (lines, &mut optical.relative_partial_dispersions),
        };
        let Some(lines) = line_pair(lines, '-') else {
            return false;
        };
        map.insert(lines, value);
        return true;
    }
    if group.contains("nine terms") {
        let slot = header
            .strip_prefix('A')
            .and_then(|rest| rest[..1].parse::<usize>().ok());
        return slot.is_some_and(|slot| push_coefficient(glass, DispersionFormula::Extended3, slot, cell));
    }
    if group.contains("three terms") {
        let slot = ["P1", "Q1", "P2", "Q2", "P3", "Q3"]
            .iter()
            .position(|name| *name == header);
        let (Some(slot), Some(value)) = (slot, cell.number()) else {
            return false;
        };
        let fits = &mut glass.dispersion_alternatives;
        if fits.is_empty() {
            fits.push(DispersionData::new(DispersionFormula::LorentzLorenz, vec![0.0; 6]));
        }
        fits[0].coefficients[slot] = value;
        return true;
    }
    if group.contains("Fitting error") {
        // The columns after each set of coefficients; the second set exists by then.
        let fit = glass.dispersion_alternatives.first_mut().or(glass.dispersion.as_mut());
        let (Some(fit), Some(value)) = (fit, cell.number()) else {
            return false;
        };
        let value = Some(round_sig(value * 1e-6));
        if header.contains("Visible") {
            fit.fit_error_visible = value;
        } else {
            fit.fit_error_infrared = value;
        }
        return true;
    }
    if group.contains("Similar glass type") {
        let vendor = header.split_whitespace().last().unwrap_or_default();
        return similar(glass, vendor, false, cell);
    }
    if group.contains("Internal transmittance")
        && let Some(nm) = header.strip_suffix("nm").and_then(nanometres)
    {
        return push_transmittance(glass, 10.0, nm, cell);
    }
    if group.contains("Product frequency") {
        return set_class(&mut glass.availability.melt_frequency, cell);
    }
    if group.contains("Revision") {
        return revised(glass, cell);
    }
    if group.contains("Specific gravity") {
        return set(&mut glass.mechanical.density_g_per_cm3, cell);
    }
    match header {
        "コードCode(d)" => {
            glass.codes.glass_code = six_digits(cell);
            return true;
        }
        "コードCode(e)" => {
            glass.codes.glass_code_e = six_digits(cell);
            return true;
        }
        // A rounded reciprocal.
        "1000 /νd" => return true,
        "F-C" => return set(&mut glass.optical.n_f_minus_n_c, cell),
        "F'-C'" => return set(&mut glass.optical.n_f_prime_minus_n_c_prime, cell),
        "CCI_B" => return push_colour_contribution(glass, 0, cell),
        "CCI_G" => return push_colour_contribution(glass, 1, cell),
        "CCI_R" => return push_colour_contribution(glass, 2, cell),
        _ => {}
    }
    // Headers are Japanese and English; the English part is matched.
    let has = |text: &str| header.contains(text);
    if has("Thermal expansion") {
        let (lo, hi) = if has("-30") { (-30.0, 70.0) } else { (100.0, 300.0) };
        push_expansion(glass, lo, hi, 0.1, cell)
    } else if has("Glass transformation") {
        set(&mut glass.thermal.transformation_c, cell)
    } else if has("Yield point") {
        set(&mut glass.thermal.yield_point_c, cell)
    } else if has("Strain point") {
        set(&mut glass.thermal.strain_point_c, cell)
    } else if has("Annealing point") {
        set(&mut glass.thermal.annealing_point_c, cell)
    } else if has("Softening point") {
        set(&mut glass.thermal.softening_point_c, cell)
    } else if has("Thermal conductivity") {
        set(&mut glass.thermal.conductivity_w_per_m_k, cell)
    } else if has("Specific heat") {
        set(&mut glass.thermal.heat_capacity_j_per_g_k, cell)
    } else if has("Thermal diffusivity") {
        set(&mut glass.thermal.diffusivity_1e6_m2_per_s, cell)
    } else if has("AR(S)") {
        set_class(&mut glass.chemical.acid_surface, cell)
    } else if has("PR(S)") {
        set_class(&mut glass.chemical.phosphate_pr, cell)
    } else if has("CR(S)") {
        set_class(&mut glass.chemical.climatic_cr, cell)
    } else if has("WR(P)") {
        set_class(&mut glass.chemical.water_jogis, cell)
    } else if has("AR(P)") {
        set_class(&mut glass.chemical.acid_jogis, cell)
    } else if has("Knoop") {
        // `432 (4)`: the hardness and its group.
        let text = cell.string().unwrap_or_default();
        let (hardness, class) = text.split_once('(').unwrap_or((&text, ""));
        glass.mechanical.knoop_hardness = hardness.trim().parse().ok();
        glass.mechanical.knoop_group = class.trim_end_matches(')').trim().parse().ok();
        glass.mechanical.knoop_hardness.is_some()
    } else if has("Abrasion") {
        set(&mut glass.mechanical.abrasion_jogis, cell)
    } else if has("Young's") {
        set(&mut glass.mechanical.youngs_modulus_gpa, cell)
    } else if has("Shear") {
        set(&mut glass.mechanical.shear_modulus_gpa, cell)
    } else if has("Poisson") {
        set(&mut glass.mechanical.poisson_ratio, cell)
    } else if has("Stress optical") {
        set(&mut glass.mechanical.stress_optical_1e6_per_mpa, cell)
    } else if has("Internal CC") {
        internal_pair(glass, cell)
    } else if has("λ80/λ5") {
        colour_pair(glass, false, cell)
    } else if has("λ70/λ5") {
        colour_pair(glass, true, cell)
    } else {
        common(glass, header, cell).unwrap_or(false)
    }
}

/// `Δn/ΔT -70ºC to -60ºC (…)`, one line per column. The separate sheet has a
/// relative and an absolute row per glass; the main one only relative values.
pub(crate) fn hikari_dn_dt(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    let range = column
        .group
        .split_once("Δn/ΔT")
        .and_then(|(_, rest)| rest.split_once("ºC to "))
        .and_then(|(lo, rest)| Some((lo.trim(), rest.split_once("ºC")?.0.trim())));
    let Some((lo, hi)) = range else { return false };
    let reference = match column.row.variant {
        "(abs.)" => DnDtReference::Absolute,
        "(rel.)" | "" => DnDtReference::Relative,
        _ => return false,
    };
    let name = match column.header.parse::<f64>() {
        Ok(um) => round_sig(um * 1e3).to_string(),
        Err(_) => column.header.to_owned(),
    };
    push_dn_dt(glass, reference, &name, &format!("{lo}/{hi}"), cell)
}

pub(crate) fn sumita(glass: &mut GlassRecord, column: &Column, cell: &Cell) -> bool {
    let header = column.header;
    // `T1_400` with the sample thickness in `T1_thick`.
    if let Some((table, wavelength)) = header.split_once('_')
        && matches!(table, "T1" | "T2")
    {
        let Some(thickness) = column.row.get(&format!("{table}_thick")).number() else {
            return false;
        };
        if wavelength == "thick" {
            return true;
        }
        return nanometres(wavelength).is_some_and(|nm| push_transmittance(glass, thickness, nm, cell));
    }
    // `rel-40/-20_1548.1`.
    let coefficient = [("rel", DnDtReference::Relative), ("abs", DnDtReference::Absolute)];
    for (prefix, reference) in coefficient {
        if let Some((range, name)) = header.strip_prefix(prefix).and_then(|rest| rest.split_once('_')) {
            return push_dn_dt(glass, reference, name, range, cell);
        }
    }
    // Relative partial dispersions carry no separator and no prefix.
    let over_fc = [
        ("Ct", "C,t"),
        ("CA'", "C,A'"),
        ("dC", "d,C"),
        ("eC", "e,C"),
        ("gd", "g,d"),
        ("gF", "g,F"),
        ("hg", "h,g"),
        ("ig", "i,g"),
    ];
    let over_fc_prime = [("C't", "C',t"), ("eC'", "e,C'"), ("F'e", "F',e"), ("iF'", "i,F'")];
    for (pairs, map) in [
        (&over_fc[..], &mut glass.optical.relative_partial_dispersions),
        (&over_fc_prime[..], &mut glass.optical.relative_partial_dispersions_e),
    ] {
        if let (Some((_, lines)), Some(value)) = (pairs.iter().find(|(name, _)| *name == header), cell.number()) {
            map.insert((*lines).to_owned(), value);
            return true;
        }
    }
    match header {
        "No." => true,
        "GTYPE" => {
            glass.codes.glass_code = six_digits(cell);
            true
        }
        "vd" => set(&mut glass.optical.v_d, cell),
        "ve" => set(&mut glass.optical.v_e, cell),
        "DgF" => {
            let Some(value) = cell.number() else { return false };
            let map = &mut glass.optical.partial_dispersion_deviations;
            map.insert("g,F".to_owned(), value);
            true
        }
        "HK" => set(&mut glass.mechanical.knoop_hardness, cell),
        "HKL" => set(&mut glass.mechanical.knoop_group, cell),
        "HV" => set(&mut glass.mechanical.vickers_hardness, cell),
        "Ha" => set(&mut glass.mechanical.abrasion_jogis, cell),
        // Printed in 10⁸ Pa.
        "E" => set_scaled(&mut glass.mechanical.youngs_modulus_gpa, 0.1, cell),
        "G" => set_scaled(&mut glass.mechanical.shear_modulus_gpa, 0.1, cell),
        "PO" => set(&mut glass.mechanical.poisson_ratio, cell),
        "Tg" => set(&mut glass.thermal.transformation_c, cell),
        "At" => set(&mut glass.thermal.yield_point_c, cell),
        "Low-Range" | "High-Range" => cell.string().is_some_and(|text| temperatures(&text).is_some()),
        "a-Low" | "a-High" => {
            let range = if header == "a-Low" { "Low-Range" } else { "High-Range" };
            let range = column.row.get(range).string().and_then(|text| temperatures(&text));
            range.is_some_and(|(lo, hi)| push_expansion(glass, lo, hi, 0.1, cell))
        }
        "Th" => set(&mut glass.thermal.conductivity_w_per_m_k, cell),
        "Cp" => set_scaled(&mut glass.thermal.heat_capacity_j_per_g_k, 1e-3, cell),
        "RW" => set_class(&mut glass.chemical.water_jogis, cell),
        "RA" => set_class(&mut glass.chemical.acid_jogis, cell),
        "DW" => set_class(&mut glass.chemical.climatic_cr, cell),
        "B" => set_class(&mut glass.chemical.bubble_class, cell),
        // The colour code is in 10 nm.
        "C80" => set_scaled(&mut glass.transmission.lambda_80_nm, 10.0, cell),
        "(C70)" => set_scaled(&mut glass.transmission.lambda_70_nm, 10.0, cell),
        "C05" => set_scaled(&mut glass.transmission.lambda_5_nm, 10.0, cell),
        "SG" => set(&mut glass.mechanical.density_g_per_cm3, cell),
        "PF" => set_class(&mut glass.availability.melt_frequency, cell),
        "Memo" | "Remarks" => {
            glass.availability.remarks.extend(cell.string());
            true
        }
        _ => common(glass, header, cell).unwrap_or(false),
    }
}
