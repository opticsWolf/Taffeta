//! What the tests of ghost routes share.
#![allow(dead_code, unreachable_pub, clippy::expect_used)]

use taffeta_core::material::MaterialLibrary;
use taffeta_seq::analysis::GhostOptions;
use taffeta_seq::builder::{Row, SystemBuilder};
use taffeta_seq::system::SequentialSystem;

pub const NM: f64 = 587.5618;

pub fn build(rows: impl IntoIterator<Item = Row>) -> SequentialSystem {
    let builder = rows.into_iter().fold(SystemBuilder::new(), SystemBuilder::row);
    builder.build(&MaterialLibrary::new()).expect("builds")
}

pub fn all() -> GhostOptions {
    GhostOptions {
        top_k: usize::MAX,
        rings: 6,
        ..GhostOptions::default()
    }
}

pub fn close(got: f64, want: f64, tolerance: f64, what: &str) {
    assert!(
        (got - want).abs() <= tolerance * want.abs().max(1.0),
        "{what}: {got} against {want}"
    );
}

pub fn relative(got: f64, want: f64, tolerance: f64, what: &str) {
    assert!(
        got == want || (got - want).abs() <= tolerance * want.abs(),
        "{what}: {got} against {want}"
    );
}
