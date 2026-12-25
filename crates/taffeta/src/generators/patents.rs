//! How old the patents behind a lens are, and which ages a search takes.

/// How old a patent is, judged from its number alone.
///
/// A patent lasts 20 years from its filing date, with extensions in some countries. The number only
/// tells roughly when it was published, so this is a first sorting and not legal advice.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum PatentAge {
    /// No patent is listed, or its number does not tell its age.
    Unknown,
    /// Published before 2002.
    Classic,
    /// Published from 2002 to 2006.
    Early2000s,
    /// Published in 2007 or later; may still be in force.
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
    /// Whether a lens with these patent numbers is taken, and if not, why.
    pub(super) fn admit(self, numbers: &[String]) -> Result<(), &'static str> {
        match self {
            Self::Expired if latest(numbers) == PatentAge::Recent => Err("patent may still be in force"),
            Self::Modern if first(numbers) < PatentAge::Early2000s => Err("no patent from 2002 or later"),
            _ => Ok(()),
        }
    }

    /// The place of a lens in the result before its blur counts: lower comes first.
    pub(super) fn rank(self, numbers: &[String]) -> u8 {
        u8::from(self == Self::Modern && first(numbers) != PatentAge::Recent)
    }
}

/// The age of the newest patent, the one that decides whether a lens may be protected.
pub(super) fn latest(numbers: &[String]) -> PatentAge {
    let ages = || numbers.iter().map(|number| age(number));
    match ages().max() {
        Some(PatentAge::Recent) => PatentAge::Recent,
        // One that cannot be read could be newer than the others.
        Some(newest) if ages().all(|age| age != PatentAge::Unknown) => newest,
        _ => PatentAge::Unknown,
    }
}

/// The age of the oldest patent, the one that tells when a lens was designed.
pub(super) fn first(numbers: &[String]) -> PatentAge {
    let ages = numbers.iter().map(|number| age(number));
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
        let numbers = ["US2645156", "US7663807"].map(str::to_string);
        assert_eq!(latest(&numbers), PatentAge::Recent);
        assert_eq!(first(&numbers), PatentAge::Classic);
        assert!(Patents::Expired.admit(&numbers).is_err());
        assert!(Patents::Modern.admit(&numbers).is_err());
        assert!(Patents::Modern.admit(&numbers[1..]).is_ok());
        assert!(Patents::Modern.admit(&[]).is_err());
        assert!(Patents::Expired.admit(&[]).is_ok());
    }
}
