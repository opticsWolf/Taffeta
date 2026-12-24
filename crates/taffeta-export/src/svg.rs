//! SVG, with exact arcs.
//!
//! One user unit is one millimetre, and the page is as large as the drawing, so
//! a print at 100 % has the true size. The second axis of the plane points up:
//! SVG counts downwards, so its values are written with the other sign.
//!
//! # Curves
//!
//! | Shape | Written as | Error |
//! |---|---|---|
//! | sphere | an arc `A` with the radius of the cut | rounding |
//! | ellipse (`k > -1`) | an arc `A` with its two semi-axes | rounding |
//! | parabola (`k = -1`) | one quadratic Bézier curve `Q`, which is exact | rounding |
//! | hyperbola (`k < -1`), and an ellipse more than 10⁴ times larger than its arc | several `Q` | below [`CONIC_ERROR_MM`] |
//! | anything else | lines, with the error in `data-error-mm` | the layout's curve tolerance |
//!
//! Numbers are rounded to 9 decimals, so the rounding is at most 5e-10 mm.

use core::fmt::Write as _;

use taffeta_core::Vec2;

use crate::curve::{Curve, parabolas};
use crate::layout::{Kind, Label, Layout, Shape, text_width};
use crate::scene::Role;

/// The largest distance in mm between a hyperbola and what is written for it.
pub const CONIC_ERROR_MM: f64 = 1e-6;

/// Writes a layout as SVG.
#[must_use]
pub fn to_svg(layout: &Layout) -> String {
    Writer::new(layout, 1.0).write()
}

/// The same drawing with this many user units in a millimetre.
///
/// The PNG and PDF renderers turn arcs into cubic curves that may be 0.1 user
/// units off. In micrometres that is 1e-4 mm.
#[cfg(any(feature = "png", feature = "pdf"))]
pub(crate) fn scaled(layout: &Layout, units_per_mm: f64) -> String {
    Writer::new(layout, units_per_mm).write()
}

struct Writer<'a> {
    layout: &'a Layout,
    scale: f64,
    out: String,
}

/// The groups of the file, from the back to the front.
const GROUPS: [&str; 7] = ["elements", "axis", "rays", "image", "mirrors", "gratings", "apertures"];

/// The group that a shape belongs to.
fn group(kind: Kind) -> &'static str {
    match kind {
        Kind::Axis => "axis",
        Kind::Ray => "rays",
        Kind::Element(role) => match role {
            Role::Lens | Role::Plate | Role::Interface | Role::Prism => "elements",
            Role::Image | Role::Detector => "image",
            Role::Mirror | Role::Facet => "mirrors",
            Role::InCoupler | Role::Fold | Role::OutCoupler => "gratings",
            Role::Stop => "apertures",
        },
    }
}

/// Stroke, its width in line widths, and the fill.
fn style(kind: Kind) -> (&'static str, f64, &'static str) {
    match kind {
        Kind::Axis => ("#6b7280", 0.6, "none"),
        Kind::Ray => ("#b3261e", 0.6, "none"),
        Kind::Element(role) => match role {
            Role::Lens | Role::Plate => ("#1f4e79", 1.0, "#dcebf7"),
            Role::Interface | Role::Prism => ("#1f4e79", 1.0, "none"),
            Role::Mirror => ("#374151", 2.4, "none"),
            Role::Facet => ("#2563a8", 1.0, "none"),
            Role::InCoupler => ("#b45309", 2.4, "none"),
            Role::Fold => ("#7e22ce", 2.4, "none"),
            Role::OutCoupler => ("#0f766e", 2.4, "none"),
            Role::Stop => ("#111827", 3.0, "none"),
            Role::Image | Role::Detector => ("#15803d", 1.6, "none"),
        },
    }
}

impl<'a> Writer<'a> {
    fn new(layout: &'a Layout, scale: f64) -> Self {
        Self {
            layout,
            scale,
            out: String::new(),
        }
    }

    fn write(mut self) -> String {
        let layout = self.layout;
        let text = layout.text_mm;
        let small = 0.7 * text;
        let margin = 1.5 * text;
        let mut area = layout.bounds;
        for label in &layout.labels {
            let half = 0.5 * text_width(&label.text) * text;
            area.min.x = area.min.x.min(label.at.x - half);
            area.max.x = area.max.x.max(label.at.x + half);
            area.max.y = area.max.y.max(label.at.y + text);
            area.min.y = area.min.y.min(label.at.y - 0.3 * text);
        }
        let left = area.min.x - margin;
        let width = area.size().x + 2.0 * margin;
        let width = if layout.notes.is_empty() {
            width
        } else {
            width.max(30.0 * text)
        };
        let columns = ((width - 2.0 * margin) / (text_width("x") * small)).max(8.0) as usize;
        let notes: Vec<String> = layout.notes.iter().flat_map(|note| wrapped(note, columns)).collect();
        let below = if notes.is_empty() {
            0.0
        } else {
            (notes.len() as f64 * 1.4 + 0.6) * small
        };
        let top = area.max.y + margin;
        let height = area.size().y + 2.0 * margin + below;

        let view = [left, -top, width, height].map(|v| self.number(v)).join(" ");
        let _ = writeln!(self.out, r#"<?xml version="1.0" encoding="UTF-8"?>"#);
        let _ = writeln!(
            self.out,
            r#"<svg xmlns="http://www.w3.org/2000/svg" width="{}mm" height="{}mm" viewBox="{view}">"#,
            plain(width),
            plain(height),
        );
        let _ = writeln!(self.out, "<title>{}</title>", escaped(&layout.name));
        let sampled = layout.sampled_error_mm().map_or_else(String::new, |error| {
            format!(
                " Curves with data-error-mm are lines within {} mm of the surface.",
                plain(error)
            )
        });
        let _ = writeln!(
            self.out,
            "<desc>Section in mm. Circles, ellipses and parabolas are exact; hyperbolas are within {} mm.{sampled}</desc>",
            plain(CONIC_ERROR_MM)
        );
        let _ = writeln!(
            self.out,
            r##"<rect x="{}" y="{}" width="{}" height="{}" fill="#ffffff"/>"##,
            self.number(left),
            self.number(-top),
            self.number(width),
            self.number(height),
        );
        let line = text / 14.0;
        for id in GROUPS {
            let mut shapes = layout.shapes.iter().filter(|s| group(s.kind) == id).peekable();
            if shapes.peek().is_none() {
                continue;
            }
            let _ = writeln!(self.out, r#"<g id="{id}" fill="none" stroke-linejoin="round">"#);
            for shape in shapes {
                self.shape(shape, line);
            }
            self.out.push_str("</g>\n");
        }
        if !layout.labels.is_empty() {
            let _ = writeln!(
                self.out,
                r##"<g id="labels" font-family="Roboto, Arial, sans-serif" font-size="{}" fill="#111827" text-anchor="middle" stroke="#ffffff" stroke-width="{}" paint-order="stroke">"##,
                self.number(text),
                self.number(0.25 * text)
            );
            for label in &layout.labels {
                self.leader(label, line);
            }
            for label in &layout.labels {
                self.label(label);
            }
            self.out.push_str("</g>\n");
        }
        if !notes.is_empty() {
            let _ = writeln!(
                self.out,
                r##"<g id="notes" font-family="Roboto, Arial, sans-serif" font-size="{}" fill="#4b5563">"##,
                self.number(small)
            );
            let first = area.min.y - margin - 0.6 * small;
            for (i, note) in notes.iter().enumerate() {
                let y = first - i as f64 * 1.4 * small;
                let _ = writeln!(
                    self.out,
                    r#"<text x="{}" y="{}">{}</text>"#,
                    self.number(left + margin),
                    self.number(-y),
                    escaped(note)
                );
            }
            self.out.push_str("</g>\n");
        }
        self.out.push_str("</svg>\n");
        self.out
    }

    fn shape(&mut self, shape: &Shape, line: f64) {
        let (stroke, width, fill) = style(shape.kind);
        let stroke = shape
            .color
            .map_or_else(|| stroke.to_owned(), |[r, g, b]| format!("#{r:02x}{g:02x}{b:02x}"));
        let _ = write!(
            self.out,
            r#"<path stroke="{stroke}" stroke-width="{}""#,
            self.number(width * line)
        );
        if shape.closed && fill != "none" {
            let _ = write!(self.out, r#" fill="{fill}""#);
        }
        if shape.kind == Kind::Axis {
            let dashes = [9.0, 3.0, 1.5, 3.0].map(|v| self.number(v * line)).join(" ");
            let _ = write!(self.out, r#" stroke-dasharray="{dashes}""#);
        }
        let errors = shape.pieces.iter().filter_map(|piece| match piece.curve {
            Curve::Sampled { error_mm, .. } => Some(error_mm),
            _ => None,
        });
        if let Some(error) = errors.reduce(f64::max) {
            let _ = write!(self.out, r#" data-error-mm="{}""#, plain(error));
        }
        let _ = write!(self.out, r#" d="M{}"#, self.point(shape.start));
        let mut from = shape.start;
        for (i, piece) in shape.pieces.iter().enumerate() {
            let last = i + 1 == shape.pieces.len();
            if !(last && shape.closed && matches!(piece.curve, Curve::Line { .. })) {
                self.curve(from, &piece.curve);
            }
            from = piece.curve.to(from);
        }
        if shape.closed {
            self.out.push('Z');
        }
        let _ = writeln!(self.out, r#""><title>{}</title></path>"#, escaped(&shape.name));
    }

    fn curve(&mut self, from: Vec2, curve: &Curve) {
        match curve {
            Curve::Line { to } => {
                let _ = write!(self.out, " L{}", self.point(*to));
            }
            Curve::Arc { radius, ccw, to, .. } => self.arc([*radius; 2], 0.0, *ccw, *to),
            Curve::Conic {
                ellipse: Some(ellipse),
                to,
                ..
            } => {
                // The y axis is turned over, and so is the angle.
                let angle = -ellipse.direction.y.atan2(ellipse.direction.x).to_degrees();
                self.arc([ellipse.along, ellipse.across], angle, ellipse.ccw, *to);
            }
            Curve::Conic {
                control, weight, to, ..
            } => {
                for [control, to] in parabolas(from, *control, *weight, *to, CONIC_ERROR_MM) {
                    let _ = write!(self.out, " Q{} {}", self.point(control), self.point(to));
                }
            }
            Curve::Sampled { points, .. } => {
                for to in points {
                    let _ = write!(self.out, " L{}", self.point(*to));
                }
            }
        }
    }

    fn arc(&mut self, radii: [f64; 2], angle_deg: f64, ccw: bool, to: Vec2) {
        let [rx, ry] = radii.map(|r| self.number(r));
        let _ = write!(
            self.out,
            " A{rx} {ry} {} 0 {} {}",
            plain(angle_deg),
            u8::from(!ccw),
            self.point(to)
        );
    }

    fn leader(&mut self, label: &Label, line: f64) {
        if let Some(to) = label.leader {
            let from = label.leader_start(self.layout.text_mm);
            let _ = writeln!(
                self.out,
                r##"<path stroke="#9ca3af" stroke-width="{}" d="M{} L{}"/>"##,
                self.number(0.5 * line),
                self.point(from),
                self.point(to)
            );
        }
    }

    fn label(&mut self, label: &Label) {
        let _ = writeln!(
            self.out,
            r#"<text x="{}" y="{}">{}</text>"#,
            self.number(label.at.x),
            self.number(-label.at.y),
            escaped(&label.text)
        );
    }

    fn point(&self, p: Vec2) -> String {
        format!("{} {}", self.number(p.x), self.number(-p.y))
    }

    fn number(&self, mm: f64) -> String {
        plain(mm * self.scale)
    }
}

/// A number with at most 9 decimals and without an exponent.
pub(crate) fn plain(value: f64) -> String {
    let text = format!("{value:.9}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" { "0".into() } else { text.into() }
}

/// Text for the content or an attribute of XML. A character that XML does not
/// allow becomes U+FFFD.
#[must_use]
pub fn escaped(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            '\t' | '\n' | '\r' => out.push(' '),
            '\0'..='\u{1f}' | '\u{7f}'..='\u{9f}' | '\u{fffe}' | '\u{ffff}' => out.push('\u{fffd}'),
            _ => out.push(c),
        }
    }
    out
}

/// Breaks a text into lines of at most `columns` characters, at spaces.
pub(crate) fn wrapped(text: &str, columns: usize) -> Vec<String> {
    let mut lines = vec![String::new()];
    for word in text.split_whitespace() {
        if let Some(line) = lines.last_mut() {
            if line.is_empty() {
                line.push_str(word);
            } else if line.chars().count() + 1 + word.chars().count() <= columns {
                line.push(' ');
                line.push_str(word);
            } else {
                lines.push(word.to_owned());
            }
        }
    }
    lines
}
