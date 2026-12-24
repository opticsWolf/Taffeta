//! Resolving a `.zmx` glass record against a material catalogue.
//!
//! A file names a glass three ways, in decreasing authority:
//!
//! 1. by a catalogue name (`GLAS N-BK7`), which is looked up in the
//!    [`MaterialLibrary`] — exact spelling first, then ASCII case folded. A
//!    classic name is looked up only as that classic name: `SK16` is never
//!    redirected to `N-SK16`, and `BK7` is never redirected to `N-BK7`. The
//!    only aliases a library carries are explicit ones such as `SiO2` for
//!    fused silica;
//! 2. by an index and an Abbe number (`GLAS myglass 0 0 1.62041 60.32`), from
//!    which a [`ModelGlass`] dispersion is fitted when the catalogue has no
//!    entry under the name; a classic name stays on the model;
//! 3. by nothing at all, which is an error naming the glass. Zemax's filler
//!    `GLAS myglass 0 0 1.5 40` counts as nothing: Zemax writes these numbers
//!    after every catalogue glass and never uses them. Silently turning
//!    the glass into air would trace a different system. The one exception is an
//!    unnamed `___BLANK` placeholder whose hints carry no index above 1; that
//!    is Zemax's way of writing the absence of glass, so the gap is air and
//!    the import reports the ignored placeholder.
//!
//! A model glass is a fit anchored at four spectral lines, not a measurement,
//! so a glass resolved that way is reported as [`ImportWarningKind::GlassModelled`]
//! rather than trusted quietly.
//!
//! [`ImportWarningKind::GlassModelled`]: super::ImportWarningKind::GlassModelled

use std::sync::Arc;

use taffeta_core::material::{Constant, Material, MaterialLibrary};
use taffeta_io::FormatGlass;
use taffeta_materials::{ModelGlass, NavetteMaterial};

/// The wavelength range a model glass is given, in nm.
///
/// [`ModelGlass`] is fitted at the `d`, `C`, `F` and `g` lines and is only
/// reliable across the visible; the range is declared so a trace further into
/// the infrared reports an undefined index instead of an invented one.
const MODEL_GLASS_RANGE_NM: (f64, f64) = (400.0, 700.0);

/// The index and Abbe number Zemax writes after the name of every catalogue
/// glass, whatever the glass is. They are not data.
const ZEMAX_FILLER: (f64, f64) = (1.5, 40.0);

/// Whether the numbers of a record are [`ZEMAX_FILLER`]. The first argument is
/// 1 for a model glass, whose numbers are meant even if they are these.
fn is_filler(glass: &FormatGlass) -> bool {
    let is_model = glass.arguments.first().is_some_and(|kind| kind.trim() == "1");
    !is_model && glass.index_hint() == Some(ZEMAX_FILLER.0) && glass.abbe_hint() == Some(ZEMAX_FILLER.1)
}

/// Where a material came from.
#[derive(Debug, Clone, PartialEq)]
pub enum GlassSource {
    /// The catalogue holds the name the file writes.
    Catalogue,
    /// The name is not in the catalogue, so a dispersion was fitted from the
    /// file's `n_d` and `V_d`.
    ModelGlass {
        /// Refractive index at the `d` line, from the file.
        nd: f64,
        /// Abbe number, from the file.
        vd: f64,
    },
    /// The name is not in the catalogue and the file gives only an index, so a
    /// constant-index material was made.
    ConstantIndex {
        /// The index from the file.
        index: f64,
    },
}

/// A material and where it came from.
#[derive(Debug, Clone)]
pub struct ResolvedGlass {
    /// The material to put in the catalogue's place.
    pub material: Arc<dyn Material>,
    /// How it was obtained.
    pub source: GlassSource,
}

/// A glass the conversion could not resolve.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnknownGlass {
    /// The glass name as written.
    pub name: String,
    /// A near name in the catalogue, within two edits.
    pub suggestion: Option<String>,
}

/// Whether a glass record is the unnamed-placeholder spelling of air.
///
/// `___BLANK` with `n_d = 1` or `-1` and `V_d = 0` is what some Zemax exports
/// leave on an empty gap. It is not a catalogue lookup, a nearest-index match
/// or a modelled glass: the gap stays air. Valid `___BLANK` hints are still
/// modelled under that name, never mapped.
pub(super) fn is_blank_air(glass: &FormatGlass) -> bool {
    glass.name.eq_ignore_ascii_case("___BLANK") && !glass.index_hint().is_some_and(|nd| nd.is_finite() && nd > 1.0)
}

/// Resolves a glass record against the catalogue.
///
/// # Errors
/// [`UnknownGlass`] when the catalogue has no entry under the name and the file
/// gives no index to model the glass from.
pub fn resolve(glass: &FormatGlass, catalogue: &MaterialLibrary) -> core::result::Result<ResolvedGlass, UnknownGlass> {
    if let Some(material) = catalogue.get(&glass.name) {
        return Ok(ResolvedGlass {
            material,
            source: GlassSource::Catalogue,
        });
    }
    model(glass, catalogue)
}

pub(super) fn model(
    glass: &FormatGlass,
    catalogue: &MaterialLibrary,
) -> core::result::Result<ResolvedGlass, UnknownGlass> {
    if is_filler(glass) {
        return Err(UnknownGlass {
            name: glass.name.clone(),
            suggestion: catalogue.closest_name(&glass.name).map(str::to_string),
        });
    }
    // A file that knows nothing about the glass writes zeros on the record, so a
    // hint only counts when it could be an index or an Abbe number.
    let nd = glass.index_hint().filter(|nd| nd.is_finite() && *nd > 1.0);
    let vd = glass.abbe_hint().filter(|vd| vd.is_finite() && *vd > 0.0);
    match (nd, vd) {
        (Some(nd), Some(vd)) => {
            let model = ModelGlass::new(nd, vd).map_err(|_| UnknownGlass {
                name: glass.name.clone(),
                suggestion: catalogue.closest_name(&glass.name).map(str::to_string),
            })?;
            let material: Arc<dyn Material> = Arc::new(
                NavetteMaterial::new(glass.name.clone(), model)
                    .with_validity(MODEL_GLASS_RANGE_NM.0, MODEL_GLASS_RANGE_NM.1)
                    .with_stated_nd_vd(nd, vd),
            );
            Ok(ResolvedGlass {
                material,
                source: GlassSource::ModelGlass { nd, vd },
            })
        }
        (Some(index), None) => {
            let material: Arc<dyn Material> = Arc::new(Constant::real(glass.name.clone(), index));
            Ok(ResolvedGlass {
                material,
                source: GlassSource::ConstantIndex { index },
            })
        }
        _ => Err(UnknownGlass {
            name: glass.name.clone(),
            suggestion: catalogue.closest_name(&glass.name).map(str::to_string),
        }),
    }
}
