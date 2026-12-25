//! How old the patents behind a lens are, and which ages a search takes.

use std::fmt;

use serde_json::{Map, Value, json};

/// A patent of a catalogue lens.
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct Patent {
    /// The number as the catalogue has it, such as `US8699151`.
    pub number: String,
    /// The first filing it claims priority from: `YYYY-MM-DD`, or only the year, if known.
    pub priority: Option<String>,
    /// When it was filed, in the same form.
    pub filed: Option<String>,
    /// When it was published, in the same form, or as a range such as `1957-12-12/1958-01-30` if only
    /// the earliest and the latest possible date are known.
    pub published: Option<String>,
}

impl Patent {
    /// Joins a number with its dates, an object like those in `patent_dates` of the catalogue.
    pub(super) fn new(number: &str, dates: &Value) -> Self {
        let date = |event: &str| dates[event].as_str().map(str::to_string);
        Self {
            number: number.to_string(),
            priority: date("priority"),
            filed: date("filed"),
            published: date("published"),
        }
    }

    /// The dates in the form of the catalogue, or `None` if there are none.
    pub(super) fn dates(&self) -> Option<Value> {
        let events = [
            ("priority", &self.priority),
            ("filed", &self.filed),
            ("published", &self.published),
        ];
        let dates: Map<String, Value> = events
            .into_iter()
            .filter_map(|(event, date)| Some((event.to_string(), json!(date.as_ref()?))))
            .collect();
        (!dates.is_empty()).then_some(Value::Object(dates))
    }

    /// How old it is: by its filing date, else its publication date, else its number. A range counts
    /// by its latest date.
    #[must_use]
    pub fn age(&self) -> PatentAge {
        // A patent is published a year or more after its filing, so both fit the same limits.
        let filed = years(self.filed.as_ref()).map(|(_, year)| year + 1);
        filed
            .or_else(|| years(self.published.as_ref()).map(|(_, latest)| latest))
            .map_or_else(|| age(&self.number), of_year)
    }
}

/// The number with the year of publication, or of filing if only that is known.
impl fmt::Display for Patent {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.number)?;
        match (years(self.published.as_ref()), years(self.filed.as_ref())) {
            (Some((first, last)), _) if first < last => write!(f, " ({first}–{last})"),
            (Some((year, _)), _) => write!(f, " ({year})"),
            (None, Some((year, _))) => write!(f, " (filed {year})"),
            (None, None) => Ok(()),
        }
    }
}

/// The first and the last year of a date or a range of dates.
fn years(date: Option<&String>) -> Option<(u64, u64)> {
    let date = date?;
    let (first, last) = date.split_once('/').unwrap_or((date, date));
    let year = |date: &str| date.get(..4)?.parse().ok();
    Some((year(first)?, year(last)?))
}

/// The patents as text for a reader.
pub(super) fn listed(patents: &[Patent]) -> String {
    let patents: Vec<String> = patents.iter().map(ToString::to_string).collect();
    patents.join(", ")
}

/// How old a patent is, judged from its dates, or from its number if the catalogue has no date.
///
/// A patent lasts 20 years from its filing date, with extensions in some countries. Often only the
/// year of publication is known, so this is a first sorting and not legal advice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PatentAge {
    /// No patent is listed, or neither a date nor its number tells its age.
    Unknown,
    /// Published before 2002.
    Classic,
    /// Published from 2002 to 2006.
    Early2000s,
    /// Filed in 2006 or published in 2007, or later; may still be in force.
    Recent,
}

/// Which lenses a search takes, by the age of their patents.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Patents {
    /// No lens with a patent that may still be in force.
    #[default]
    Expired,
    /// Every lens.
    Any,
    /// Only designs first patented in 2002 or later. Those from 2007 on come first, whatever their
    /// blur; the older ones fill up the list. Most of these patents may still be in force.
    Modern,
}

impl Patents {
    /// Whether a lens with these patents is taken, and if not, why.
    pub(super) fn admit(self, patents: &[Patent]) -> Result<(), &'static str> {
        match self {
            Self::Expired if latest(patents) == PatentAge::Recent => Err("patent may still be in force"),
            Self::Modern if first(patents) < PatentAge::Early2000s => Err("no patent from 2002 or later"),
            _ => Ok(()),
        }
    }

    /// The place of a lens in the result before its blur counts: lower comes first.
    pub(super) fn rank(self, patents: &[Patent]) -> u8 {
        u8::from(self == Self::Modern && first(patents) != PatentAge::Recent)
    }
}

/// The age of the newest patent, the one that decides whether a lens may be protected.
pub(super) fn latest(patents: &[Patent]) -> PatentAge {
    let ages = || patents.iter().map(Patent::age);
    match ages().max() {
        Some(PatentAge::Recent) => PatentAge::Recent,
        // One that cannot be read could be newer than the others.
        Some(newest) if ages().all(|age| age != PatentAge::Unknown) => newest,
        _ => PatentAge::Unknown,
    }
}

/// The age of the oldest patent, the one that tells when a lens was designed.
pub(super) fn first(patents: &[Patent]) -> PatentAge {
    let ages = patents.iter().map(Patent::age);
    ages.filter(|age| *age != PatentAge::Unknown)
        .min()
        .unwrap_or(PatentAge::Unknown)
}

fn of_year(year: u64) -> PatentAge {
    match year {
        2007.. => PatentAge::Recent,
        2002..=2006 => PatentAge::Early2000s,
        _ => PatentAge::Classic,
    }
}

/// The age of one patent number, such as `US 2,645,156` or `JP2011-123456A`.
fn age(number: &str) -> PatentAge {
    // The first US patents of 2002 and 2007. The number tells when a patent was granted, which is
    // later than when it was filed.
    const FIRST_US_OF_2002: u64 = 6_334_220;
    const FIRST_US_OF_2007: u64 = 7_155_746;
    // The old number series of these offices ended before 1980.
    const OLD_SERIES: u64 = 1_600_000;
    // The first European application of 2000; about 125,000 followed in each year.
    const FIRST_EP_OF_2000: u64 = 1_000_000;
    // Russian patents passed this number after 2006.
    const RU_AFTER_2006: u64 = 2_300_000;
    let number = number.trim().to_ascii_uppercase();
    let office: String = number.chars().take_while(char::is_ascii_alphabetic).collect();
    // A kind code at the end, such as `B2`, is not part of the number.
    let digits: String = number[office.len()..]
        .trim_start()
        .trim_start_matches("PATENT ")
        .chars()
        .take_while(|c| !c.is_ascii_alphabetic())
        .filter(char::is_ascii_digit)
        .collect();
    let Ok(value) = digits.parse::<u64>() else {
        return PatentAge::Unknown;
    };
    let year_at = |start: usize| {
        digits
            .get(start..start + 4)
            .and_then(|year| year.parse::<u64>().ok())
            .filter(|year| (1950..2100).contains(year))
            .map_or(PatentAge::Unknown, of_year)
    };
    match office.as_str() {
        "US" if digits.len() >= 10 => year_at(0),
        "US" if value < FIRST_US_OF_2002 => PatentAge::Classic,
        "US" if value < FIRST_US_OF_2007 => PatentAge::Early2000s,
        "US" => PatentAge::Recent,
        // Japanese years of the Showa and Heisei eras; Heisei 18 is 2006.
        "JPS" => PatentAge::Classic,
        "JPH" => digits
            .get(..2)
            .and_then(|heisei| heisei.parse::<u64>().ok())
            .map_or(PatentAge::Unknown, |heisei| of_year(1988 + heisei)),
        // Also a bare date, such as `JP 1975-12-22`.
        "JP" | "WO" if digits.len() >= 8 => year_at(0),
        // China has given out numbers of nine digits since August 2007.
        "CN" if digits.len() == 9 => PatentAge::Recent,
        // Chinese applications start with the year; the last digit is a check digit.
        "CN" if digits.len() == 13 => year_at(0),
        // A Korean or German number starts with two digits for its kind.
        "KR" if digits.len() == 13 => year_at(2),
        "DE" if digits.len() == 12 => year_at(2),
        "EP" if value < FIRST_EP_OF_2000 => PatentAge::Classic,
        "EP" => of_year(2000 + (value - FIRST_EP_OF_2000) / 125_000),
        "RU" if value > RU_AFTER_2006 => PatentAge::Recent,
        "DE" | "GB" | "FR" | "CH" | "UK" if value < OLD_SERIES => PatentAge::Classic,
        _ => PatentAge::Unknown,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_tell_their_age() {
        for (number, expected) in [
            ("US 2,645,156", PatentAge::Classic),
            ("US6334219", PatentAge::Classic),
            ("US6334220", PatentAge::Early2000s),
            ("US7663807B2", PatentAge::Recent),
            ("US Patent 10,281,683", PatentAge::Recent),
            ("US 2016/0103302 A1", PatentAge::Recent),
            ("US20030103157", PatentAge::Early2000s),
            ("JP2011123456", PatentAge::Recent),
            ("JP 1975-12-22", PatentAge::Classic),
            ("JPS4825673", PatentAge::Classic),
            ("CN204883027", PatentAge::Recent),
            ("CN 201911186730.4", PatentAge::Recent),
            ("KR1020150147546", PatentAge::Recent),
            ("DE102005025204", PatentAge::Early2000s),
            ("DE1018236", PatentAge::Classic),
            ("EP1357414", PatentAge::Early2000s),
            ("EP2664955", PatentAge::Recent),
            ("RU2726264", PatentAge::Recent),
            ("at 34.027", PatentAge::Unknown),
        ] {
            assert_eq!(age(number), expected, "{number}");
        }
    }

    #[test]
    fn the_newest_patent_protects_and_the_oldest_dates() {
        let patents = ["US2645156", "US7663807"].map(|number| Patent::new(number, &Value::Null));
        assert_eq!(latest(&patents), PatentAge::Recent);
        assert_eq!(first(&patents), PatentAge::Classic);
        assert!(Patents::Expired.admit(&patents).is_err());
        assert!(Patents::Modern.admit(&patents).is_err());
        assert!(Patents::Modern.admit(&patents[1..]).is_ok());
        assert!(Patents::Modern.admit(&[]).is_err());
        assert!(Patents::Expired.admit(&[]).is_ok());
    }

    #[test]
    fn dates_decide_before_the_number() {
        let patent = |dates: Value| Patent::new("US7218454", &dates);
        for (dates, expected, text) in [
            (
                json!({"filed": "2004-05-17", "published": "2007-05-15"}),
                PatentAge::Early2000s,
                "US7218454 (2007)",
            ),
            (
                json!({"filed": "2006-05-17", "published": "2007-05-15"}),
                PatentAge::Recent,
                "US7218454 (2007)",
            ),
            (json!({"published": "2005"}), PatentAge::Early2000s, "US7218454 (2005)"),
            (
                json!({"published": "2001-12-12/2002-01-30"}),
                PatentAge::Early2000s,
                "US7218454 (2001–2002)",
            ),
            (
                json!({"published": "1964-06-25/1964"}),
                PatentAge::Classic,
                "US7218454 (1964)",
            ),
            (json!({"filed": "1999"}), PatentAge::Classic, "US7218454 (filed 1999)"),
            (Value::Null, PatentAge::Recent, "US7218454"),
        ] {
            let patent = patent(dates.clone());
            assert_eq!(patent.age(), expected, "{dates}");
            assert_eq!(patent.to_string(), text);
            assert_eq!(patent.dates().unwrap_or(Value::Null), dates);
        }
    }
}
