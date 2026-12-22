//! Combining what several files say about one glass.
//!
//! The first record has priority. The second fills the gaps; where both have a
//! value, they agree if they are equal to the digits the coarser one prints,
//! and the finer one is kept. Anything else is a [`Conflict`]: the first value
//! stays and the second is recorded beside it.

use serde_json::{Map, Value};
use taffeta_materials::glass_record::{Conflict, GlassRecord};

/// Fields that identify a record or its provenance rather than describe the glass.
const IDENTITY: [&str; 7] = ["format", "version", "vendor", "name", "aliases", "sources", "conflicts"];

/// Merge `other` into `record`.
///
/// # Errors
/// A serialization error, which would mean the two records are not of the
/// same format.
pub fn merge(record: &mut GlassRecord, other: GlassRecord) -> Result<(), serde_json::Error> {
    let source = other
        .sources
        .iter()
        .map(|source| source.file.as_str())
        .collect::<Vec<_>>()
        .join(", ");
    let mut conflicts = std::mem::take(&mut record.conflicts);
    let mut sources = std::mem::take(&mut record.sources);
    let mut aliases = std::mem::take(&mut record.aliases);
    sources.extend(other.sources.iter().cloned());
    conflicts.extend(other.conflicts.iter().cloned());
    aliases.extend(other.aliases.iter().cloned());

    let mut kept = serde_json::to_value(&*record)?;
    let mut incoming = serde_json::to_value(other)?;
    if let Some(fields) = incoming.as_object_mut() {
        fields.retain(|key, _| !IDENTITY.contains(&key.as_str()));
    }
    let mut merger = Merger {
        source,
        conflicts: Vec::new(),
    };
    merger.values("", &mut kept, incoming);
    *record = serde_json::from_value(kept)?;
    conflicts.extend(merger.conflicts);
    aliases.sort();
    aliases.dedup();
    aliases.retain(|alias| *alias != record.name);
    (record.conflicts, record.sources, record.aliases) = (conflicts, sources, aliases);
    Ok(())
}

struct Merger {
    source: String,
    conflicts: Vec<Conflict>,
}

impl Merger {
    fn values(&mut self, path: &str, kept: &mut Value, other: Value) {
        match (&mut *kept, other) {
            (Value::Object(kept), Value::Object(other)) => {
                // Coefficients only mean something together with their formula.
                if path == "dispersion" && kept.get("formula") != other.get("formula") {
                    self.conflict(path, Value::Object(kept.clone()), Value::Object(other));
                    return;
                }
                self.objects(path, kept, other);
            }
            (Value::Array(kept), Value::Array(other)) => match path {
                "availability.remarks" | "availability.lists" => {
                    for remark in other {
                        if !kept.contains(&remark) {
                            kept.push(remark);
                        }
                    }
                }
                "transmission.internal" => self.keyed(path, kept, other, |table| vec![table["thickness_mm"].clone()]),
                "optical.indices" => {
                    self.keyed(path, kept, other, |index| vec![index["line"].clone()]);
                    kept.sort_by(|a, b| float(&b["wavelength_nm"]).total_cmp(&float(&a["wavelength_nm"])));
                }
                "thermo_optic.dn_dt" | "thermo_optic.dv_dt" => {
                    self.keyed(path, kept, other, |table| {
                        vec![table["reference"].clone(), table["line"].clone()]
                    });
                }
                "availability.similar_glasses" => {
                    self.keyed(path, kept, other, |glass| {
                        vec![glass["vendor"].clone(), glass["name"].clone()]
                    });
                }
                _ if path == "thermal.expansion_1e6_per_k"
                    || path.ends_with(".values_1e6_per_k")
                    || path.ends_with(".values_1e3_per_k") =>
                {
                    self.keyed(path, kept, other, |row| vec![row[0].clone(), row[1].clone()]);
                    kept.sort_by(|a, b| float(&a[0]).total_cmp(&float(&b[0])));
                }
                _ if path.ends_with(".samples") => {
                    self.keyed(path, kept, other, |row| vec![row[0].clone()]);
                    kept.sort_by(|a, b| float(&a[0]).total_cmp(&float(&b[0])));
                }
                _ => {
                    let agree =
                        kept.len() == other.len() && kept.iter().zip(&other).all(|(a, b)| finer(a, b).is_some());
                    if agree {
                        for (a, b) in kept.iter_mut().zip(other) {
                            if let Some(value) = finer(a, &b) {
                                *a = value;
                            }
                        }
                    } else {
                        self.conflict(path, Value::Array(kept.clone()), Value::Array(other));
                    }
                }
            },
            // A letter on the vendor's own scale; the AGF has a number code for it.
            (Value::String(_), Value::Number(_)) if path == "availability.melt_frequency" => {}
            (kept, other) => match finer(kept, &other) {
                Some(value) => *kept = value,
                None => self.conflict(path, kept.clone(), other),
            },
        }
    }

    fn objects(&mut self, path: &str, kept: &mut Map<String, Value>, other: Map<String, Value>) {
        for (key, value) in other {
            let field = if path.is_empty() {
                key.clone()
            } else {
                format!("{path}.{key}")
            };
            match kept.get_mut(&key) {
                Some(existing) => self.values(&field, existing, value),
                None => {
                    kept.insert(key, value);
                }
            }
        }
    }

    /// Merge rows that describe the same thing, by key; append the others.
    fn keyed(&mut self, path: &str, kept: &mut Vec<Value>, other: Vec<Value>, key: impl Fn(&Value) -> Vec<Value>) {
        for row in other {
            let wanted = key(&row);
            match kept.iter_mut().find(|existing| key(existing) == wanted) {
                Some(existing) => {
                    let label = wanted.iter().map(Value::to_string).collect::<Vec<_>>().join(", ");
                    self.values(&format!("{path}[{label}]"), existing, row);
                }
                None => kept.push(row),
            }
        }
    }

    fn conflict(&mut self, field: &str, kept: Value, other: Value) {
        self.conflicts.push(Conflict {
            field: field.to_owned(),
            kept,
            other,
            other_source: self.source.clone(),
        });
    }
}

fn float(value: &Value) -> f64 {
    value.as_f64().unwrap_or(f64::NAN)
}

/// The more precise of two values that agree, or `None` if they do not.
fn finer(a: &Value, b: &Value) -> Option<Value> {
    if a == b {
        return Some(a.clone());
    }
    // A class with a suffix, `4c` or `3*`, which the AGF cuts off.
    let suffixed = |text: &Value, number: &Value| {
        let digits = text.as_str()?.trim_end_matches(|c: char| !c.is_ascii_digit());
        (digits.parse().ok() == Some(number.as_f64()?)).then(|| text.clone())
    };
    if let Some(class) = suffixed(a, b).or_else(|| suffixed(b, a)) {
        return Some(class);
    }
    let (x, y) = (a.as_f64()?, b.as_f64()?);
    let (dx, dy) = (decimals(x), decimals(y));
    let half_unit = 0.5 * 10f64.powi(-dx.min(dy));
    // The slack covers values halfway between two printed digits.
    let agree = (x - y).abs() <= half_unit * (1.0 + 1e-6);
    agree.then(|| if dy > dx { b.clone() } else { a.clone() })
}

/// Digits after the decimal point in the shortest form of the value.
pub(crate) fn decimals(value: f64) -> i32 {
    let text = value.to_string();
    text.split_once('.')
        .map_or(0, |(_, digits)| i32::try_from(digits.len()).unwrap_or(i32::MAX))
}

#[cfg(test)]
mod tests {
    use serde_json::json;
    use taffeta_materials::glass_record::{DnDt, DnDtReference, InternalTransmittance, Source};

    use super::*;

    fn glass(file: &str) -> GlassRecord {
        let mut glass = GlassRecord::new("V", "G");
        glass.sources.push(Source {
            file: file.to_owned(),
            location: String::new(),
            edition: None,
        });
        glass
    }

    #[test]
    fn rounding_agrees_and_the_finer_value_stays() {
        assert_eq!(finer(&json!(0.303), &json!(0.3)), Some(json!(0.303)));
        assert_eq!(finer(&json!(1.51633), &json!(1.516_330_1)), Some(json!(1.516_330_1)));
        assert_eq!(finer(&json!(7.3), &json!(7.2)), None);
        assert_eq!(finer(&json!(1.94e-5), &json!(1.91e-5)), None);
        assert_eq!(finer(&json!("a"), &json!("b")), None);
        assert_eq!(finer(&json!("4c"), &json!(4.0)), Some(json!("4c")));
        assert_eq!(finer(&json!(3.0), &json!("3*")), Some(json!("3*")));
        assert_eq!(finer(&json!("1-2"), &json!(1.0)), None);
    }

    #[test]
    fn tables_merge_by_line_and_range() {
        let table = |values: &[[f64; 3]]| DnDt {
            reference: DnDtReference::Relative,
            line: "d".to_owned(),
            wavelength_nm: 587.5618,
            values_1e6_per_k: values.to_vec(),
        };
        let mut first = glass("a.xlsx");
        first.thermo_optic.dn_dt = vec![table(&[[0.0, 20.0, 1.5], [20.0, 40.0, 1.6]])];
        let mut second = glass("b.xlsx");
        second.thermo_optic.dn_dt = vec![
            table(&[[-20.0, 0.0, 1.4], [0.0, 20.0, 1.5], [20.0, 40.0, 1.9]]),
            DnDt {
                reference: DnDtReference::Absolute,
                ..table(&[[0.0, 20.0, 0.2]])
            },
        ];
        merge(&mut first, second).unwrap_or_else(|error| panic!("{error}"));
        let tables = &first.thermo_optic.dn_dt;
        assert_eq!(tables.len(), 2);
        assert_eq!(
            tables[0].values_1e6_per_k,
            [[-20.0, 0.0, 1.4], [0.0, 20.0, 1.5], [20.0, 40.0, 1.6]]
        );
        assert_eq!(first.conflicts.len(), 1, "{:?}", first.conflicts);
    }

    #[test]
    fn gaps_fill_and_disagreements_are_recorded() {
        let mut first = glass("new.xlsx");
        first.mechanical.density_g_per_cm3 = Some(2.51);
        first.transmission.internal = vec![InternalTransmittance {
            thickness_mm: 10.0,
            samples: vec![[400.0, 0.99], [500.0, 0.998]],
        }];
        let mut second = glass("old.agf");
        second.aliases = vec!["G 1".to_owned()];
        second.mechanical.density_g_per_cm3 = Some(2.6);
        second.mechanical.knoop_hardness = Some(610.0);
        second.transmission.internal = vec![
            InternalTransmittance {
                thickness_mm: 25.0,
                samples: vec![[400.0, 0.97]],
            },
            InternalTransmittance {
                thickness_mm: 10.0,
                samples: vec![[300.0, 0.1], [400.0, 0.95]],
            },
        ];
        merge(&mut first, second).unwrap_or_else(|error| panic!("{error}"));
        assert_eq!(first.mechanical.density_g_per_cm3, Some(2.51));
        assert_eq!(first.mechanical.knoop_hardness, Some(610.0));
        assert_eq!(
            first.transmission.internal[0].samples,
            [[300.0, 0.1], [400.0, 0.99], [500.0, 0.998]]
        );
        assert_eq!(first.transmission.internal[1].thickness_mm, 25.0);
        assert_eq!(first.aliases, ["G 1"]);
        assert_eq!(first.sources.len(), 2);
        let fields: Vec<&str> = first.conflicts.iter().map(|conflict| conflict.field.as_str()).collect();
        assert_eq!(
            fields,
            [
                "mechanical.density_g_per_cm3",
                "transmission.internal[10.0].samples[400.0]"
            ]
        );
        assert_eq!(first.conflicts[0].other, json!(2.6));
        assert_eq!(first.conflicts[0].other_source, "old.agf");
    }
}
