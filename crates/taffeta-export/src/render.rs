//! PNG and PDF, rendered from the SVG drawing.
//!
//! Both need a cargo feature, `png` or `pdf`. Without it the functions exist and
//! return [`Error::MissingFeature`].
//!
//! The drawing is the one of [`crate::svg`], written in micrometres: the
//! renderer replaces arcs by cubic curves that may be 0.1 user units off, which
//! is then 1e-4 mm. The PDF page has the true size of the drawing.
//!
//! The text is set in a subset of Roboto that is part of this crate. No font of
//! the computer is used, so the output is the same everywhere. The subset has
//! Latin, Greek and common signs; other characters show as empty boxes.

use crate::error::{Error, Result};
use crate::layout::Layout;

/// The largest side of a PNG in pixels.
pub const MAX_PIXELS: u32 = 16_384;
/// The longer side of a PNG in pixels, when the caller names none.
pub const DEFAULT_PIXELS: u32 = 1600;

#[cfg(any(feature = "png", feature = "pdf"))]
const UNITS_PER_MM: f64 = 1000.0;

#[cfg(any(feature = "png", feature = "pdf"))]
macro_rules! tree {
    ($usvg:path, $layout:expr) => {{
        use $usvg as usvg;
        let mut options = usvg::Options::default();
        options.font_family = "Roboto".into();
        let fonts = options.fontdb_mut();
        fonts.load_font_data(include_bytes!("../assets/Roboto-Regular-subset.ttf").to_vec());
        usvg::Tree::from_str(&crate::svg::scaled($layout, UNITS_PER_MM), &options)
            .map_err(|error| Error::Invalid(format!("the drawing cannot be rendered: {error}")))
    }};
}

/// Draws a layout as a PNG whose longer side has `pixels` pixels.
///
/// # Errors
/// [`Error::MissingFeature`] without the feature `png`, and [`Error::Invalid`]
/// when `pixels` is not in `16..=`[`MAX_PIXELS`].
#[cfg(feature = "png")]
pub fn to_png(layout: &Layout, pixels: u32) -> Result<Vec<u8>> {
    use resvg::tiny_skia::{Pixmap, Transform};

    if !(16..=MAX_PIXELS).contains(&pixels) {
        return Err(Error::Invalid(format!(
            "the longer side of a PNG must be 16 to {MAX_PIXELS} pixels, got {pixels}"
        )));
    }
    let tree = tree!(resvg::usvg, layout)?;
    let size = tree.size();
    let scale = pixels as f32 / size.width().max(size.height());
    let side = |length: f32| ((length * scale).round() as u32).max(1);
    let mut picture = Pixmap::new(side(size.width()), side(size.height()))
        .ok_or_else(|| Error::Invalid("the drawing is too large for a PNG".into()))?;
    resvg::render(&tree, Transform::from_scale(scale, scale), &mut picture.as_mut());
    picture
        .encode_png()
        .map_err(|error| Error::Invalid(format!("the PNG cannot be encoded: {error}")))
}

/// Draws a layout as a PNG whose longer side has `pixels` pixels.
///
/// # Errors
/// [`Error::MissingFeature`]: this build has no PNG writer.
#[cfg(not(feature = "png"))]
pub fn to_png(_layout: &Layout, _pixels: u32) -> Result<Vec<u8>> {
    Err(Error::MissingFeature {
        format: "PNG",
        feature: "png",
    })
}

/// Draws a layout as a PDF of one page in true size.
///
/// # Errors
/// [`Error::MissingFeature`] without the feature `pdf`.
#[cfg(feature = "pdf")]
pub fn to_pdf(layout: &Layout) -> Result<Vec<u8>> {
    use svg2pdf::{ConversionOptions, PageOptions};

    let tree = tree!(svg2pdf::usvg, layout)?;
    // The page is measured in CSS pixels, 96 in an inch.
    svg2pdf::to_pdf(&tree, ConversionOptions::default(), PageOptions { dpi: 96.0 })
        .map_err(|error| Error::Invalid(format!("the PDF cannot be written: {error}")))
}

/// Draws a layout as a PDF of one page in true size.
///
/// # Errors
/// [`Error::MissingFeature`]: this build has no PDF writer.
#[cfg(not(feature = "pdf"))]
pub fn to_pdf(_layout: &Layout) -> Result<Vec<u8>> {
    Err(Error::MissingFeature {
        format: "PDF",
        feature: "pdf",
    })
}
