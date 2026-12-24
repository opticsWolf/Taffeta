//! DXF for a CAD program, as release 12 (`AC1009`) text.
//!
//! Release 12 is the form that every CAD program reads, and it needs no handles
//! or dates, so the same system gives the same bytes. It has no field for the
//! unit: the numbers are millimetres, and a comment at the top says so.
//!
//! | Layer | Content |
//! |---|---|
//! | `AXIS` | the optical axis |
//! | `ELEMENTS` | outlines of the solids, mirrors, gratings, image and detectors |
//! | `APERTURES` | the stop |
//! | `RAYS` | the rays |
//! | `LABELS` | names and notes |
//!
//! Lines are `LINE` and circles are true `ARC` entities with the radius of the
//! cut. Release 12 has no ellipse and no spline: other conics are polylines
//! within the layout's curve tolerance, as are the sampled shapes.
//!
//! Lengths are rounded to 9 decimals and angles to 12, so the radius of an arc
//! is within 5e-10 mm.

use core::fmt::Write as _;

use taffeta_core::Vec2;

use crate::curve::Curve;
use crate::layout::{Kind, Layout, text_width};
use crate::scene::Role;
use crate::svg::{plain, wrapped};

/// Layer names with their colour number and line type.
const LAYERS: [(&str, u8, &str); 5] = [
    ("AXIS", 8, "CENTER"),
    ("ELEMENTS", 5, "CONTINUOUS"),
    ("APERTURES", 7, "CONTINUOUS"),
    ("RAYS", 1, "CONTINUOUS"),
    ("LABELS", 7, "CONTINUOUS"),
];

/// Writes a layout as DXF. Conics other than circles become polylines within
/// `curve_tolerance_mm`.
#[must_use]
pub fn to_dxf(layout: &Layout, curve_tolerance_mm: f64) -> String {
    let mut out = Dxf(String::new());
    out.tag(999, "Taffeta section, all lengths in millimetres");
    out.tag(999, &escaped(&layout.name));
    out.tag(0, "SECTION");
    out.tag(2, "HEADER");
    out.tag(9, "$ACADVER");
    out.tag(1, "AC1009");
    for (name, corner) in [("$EXTMIN", layout.bounds.min), ("$EXTMAX", layout.bounds.max)] {
        out.tag(9, name);
        out.point(10, corner);
    }
    out.tag(0, "ENDSEC");
    out.tables(layout);
    out.tag(0, "SECTION");
    out.tag(2, "ENTITIES");
    for shape in &layout.shapes {
        let layer = match shape.kind {
            Kind::Axis => "AXIS",
            Kind::Ray => "RAYS",
            Kind::Element(Role::Stop) => "APERTURES",
            Kind::Element(_) => "ELEMENTS",
        };
        // A ray is one polyline; the pieces of an outline are kept apart, so
        // that each arc is an entity of its own.
        if shape.kind == Kind::Ray && shape.pieces.len() > 1 {
            out.polyline(layer, &shape.flattened(curve_tolerance_mm));
            continue;
        }
        let mut from = shape.start;
        for piece in &shape.pieces {
            match &piece.curve {
                Curve::Line { to } => out.line(layer, from, *to),
                Curve::Arc {
                    center,
                    radius,
                    ccw,
                    to,
                } => out.arc(layer, *center, *radius, if *ccw { [from, *to] } else { [*to, from] }),
                curve => {
                    let mut points = vec![from];
                    points.extend(curve.flattened(from, curve_tolerance_mm));
                    out.polyline(layer, &points);
                }
            }
            from = piece.curve.to(from);
        }
    }
    let text = layout.text_mm;
    for label in &layout.labels {
        if let Some(to) = label.leader {
            out.line("LABELS", label.leader_start(text), to);
        }
        let start = label.at - Vec2::x() * 0.5 * text_width(&label.text) * text;
        out.text(&label.text, start, text);
    }
    let small = 0.7 * text;
    let columns = (layout.bounds.size().x.max(30.0 * text) / (text_width("x") * small)) as usize;
    let lowest = layout.labels.iter().map(|label| label.at.y);
    let lowest = lowest.fold(layout.bounds.min.y, f64::min);
    let mut at = Vec2::new(layout.bounds.min.x, lowest - 2.0 * text);
    for line in layout.notes.iter().flat_map(|note| wrapped(note, columns)) {
        out.text(&line, at, small);
        at.y -= 1.4 * small;
    }
    out.tag(0, "ENDSEC");
    out.tag(0, "EOF");
    out.0
}

struct Dxf(String);

impl Dxf {
    fn tag(&mut self, code: u16, value: &str) {
        let _ = write!(self.0, "{code:3}\r\n{value}\r\n");
    }

    fn number(&mut self, code: u16, value: f64) {
        let mut text = plain(value);
        if !text.contains('.') {
            text.push_str(".0");
        }
        self.tag(code, &text);
    }

    fn point(&mut self, code: u16, p: Vec2) {
        self.number(code, p.x);
        self.number(code + 10, p.y);
    }

    fn entity(&mut self, name: &str, layer: &str) {
        self.tag(0, name);
        self.tag(8, layer);
    }

    fn line(&mut self, layer: &str, from: Vec2, to: Vec2) {
        self.entity("LINE", layer);
        self.point(10, from);
        self.point(11, to);
    }

    /// An arc that runs counter-clockwise from the first end to the second.
    fn arc(&mut self, layer: &str, center: Vec2, radius: f64, ends: [Vec2; 2]) {
        self.entity("ARC", layer);
        self.point(10, center);
        self.number(40, radius);
        for (code, end) in [(50, ends[0]), (51, ends[1])] {
            let arm = end - center;
            let degrees = arm.y.atan2(arm.x).to_degrees().rem_euclid(360.0);
            let text = format!("{degrees:.12}");
            self.tag(code, &text);
        }
    }

    fn polyline(&mut self, layer: &str, points: &[Vec2]) {
        self.entity("POLYLINE", layer);
        self.tag(66, "1");
        self.point(10, Vec2::zeros());
        self.tag(70, "0");
        for &p in points {
            self.entity("VERTEX", layer);
            self.point(10, p);
        }
        self.entity("SEQEND", layer);
    }

    fn text(&mut self, text: &str, at: Vec2, height: f64) {
        self.entity("TEXT", "LABELS");
        self.point(10, at);
        self.number(40, height);
        self.tag(1, &escaped(text));
    }

    fn tables(&mut self, layout: &Layout) {
        self.tag(0, "SECTION");
        self.tag(2, "TABLES");
        self.tag(0, "TABLE");
        self.tag(2, "LTYPE");
        self.tag(70, "2");
        let dash = layout.text_mm;
        for (name, description, pattern) in [
            ("CONTINUOUS", "Solid line", &[][..]),
            (
                "CENTER",
                "Long dash, dot",
                &[dash, -0.3 * dash, 0.15 * dash, -0.3 * dash][..],
            ),
        ] {
            self.tag(0, "LTYPE");
            self.tag(2, name);
            self.tag(70, "0");
            self.tag(3, description);
            self.tag(72, "65");
            self.tag(73, &pattern.len().to_string());
            self.number(40, pattern.iter().map(|v| v.abs()).sum());
            for &part in pattern {
                self.number(49, part);
            }
        }
        self.tag(0, "ENDTAB");
        self.tag(0, "TABLE");
        self.tag(2, "LAYER");
        self.tag(70, &LAYERS.len().to_string());
        for (name, color, line_type) in LAYERS {
            self.tag(0, "LAYER");
            self.tag(2, name);
            self.tag(70, "0");
            self.tag(62, &color.to_string());
            self.tag(6, line_type);
        }
        self.tag(0, "ENDTAB");
        self.tag(0, "TABLE");
        self.tag(2, "STYLE");
        self.tag(70, "1");
        self.tag(0, "STYLE");
        self.tag(2, "STANDARD");
        self.tag(70, "0");
        self.tag(40, "0.0");
        self.tag(41, "1.0");
        self.tag(50, "0.0");
        self.tag(71, "0");
        self.tag(42, "1.0");
        self.tag(3, "txt");
        self.tag(4, "");
        self.tag(0, "ENDTAB");
        self.tag(0, "ENDSEC");
    }
}

/// Text for a DXF string.
///
/// A character outside ASCII becomes `\U+XXXX`, and `?` beyond the first plane,
/// which that form cannot name. A control character becomes a space. What
/// already looks like a code, `\U+` or `%%`, is written so that it is read back
/// as itself.
#[must_use]
pub fn escaped(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let chars: Vec<char> = text.chars().collect();
    for (i, &c) in chars.iter().enumerate() {
        let near = |step: isize| i.checked_add_signed(step).and_then(|j| chars.get(j)).copied();
        match c {
            '%' if near(1) == Some('%') || near(-1) == Some('%') => out.push_str("%%%"),
            '\\' if matches!(near(1), Some('U' | 'u' | 'M' | 'm')) && near(2) == Some('+') => {
                out.push_str("\\U+005C");
            }
            ' '..='~' => out.push(c),
            _ if c.is_control() => out.push(' '),
            _ => match u32::from(c) {
                code @ 0..=0xffff => {
                    let _ = write!(out, "\\U+{code:04X}");
                }
                _ => out.push('?'),
            },
        }
    }
    out
}
