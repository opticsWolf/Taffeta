use std::sync::Arc;

use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::button::Button;
use gpui_component::input::{Input, InputEvent, InputState};
use gpui_component::{ActiveTheme, Disableable, IconName, Selectable, Sizable};
use taffeta_view::config::{Settings, Solver};
use taffeta_view::hero::{Batch, Density, Preview, parse_response, preview};

use crate::{
    Viewer,
    colour_ui::chart_axes,
    trace_ui::{row, select},
};

const PAGE: usize = 8;
const CURVE_HEIGHT: f32 = 112.0;
const LANE: f32 = 6.5;
const HISTOGRAM: f32 = 20.0;

pub(crate) struct HeroPane {
    pub(crate) open: bool,
    count: Entity<InputState>,
    response: Entity<InputState>,
    data: Result<Arc<Preview>, String>,
    validation: Option<String>,
    page: usize,
    hovered: Option<usize>,
}

impl HeroPane {
    pub(crate) fn new(window: &mut Window, cx: &mut Context<Viewer>) -> Self {
        let default = Settings::default();
        let count = cx
            .new(|cx| InputState::new(window, cx).default_value(default.hero.batches.to_string()));
        let response =
            cx.new(|cx| InputState::new(window, cx).default_value(response_text(&default)));
        for field in [&count, &response] {
            cx.subscribe_in(
                field,
                window,
                |viewer, _, event: &InputEvent, window, cx| {
                    if matches!(event, InputEvent::Change) && viewer.hero.open {
                        let mut settings = viewer.trace.settings.clone();
                        match viewer.hero.read(&mut settings, cx) {
                            Ok(()) => {
                                viewer.hero.validation = None;
                                if settings != viewer.trace.settings {
                                    viewer.apply_trace(settings, window, cx);
                                }
                            }
                            Err(error) => {
                                viewer.hero.validation = Some(error);
                                cx.notify();
                            }
                        }
                    }
                },
            )
            .detach();
        }
        Self {
            open: false,
            count,
            response,
            data: Err("No spectral batches".into()),
            validation: None,
            page: 0,
            hovered: None,
        }
    }

    fn read(&self, settings: &mut Settings, cx: &App) -> Result<(), String> {
        settings.hero.batches = self
            .count
            .read(cx)
            .value()
            .trim()
            .parse()
            .map_err(|_| "Enter a batch count in 2–128.")?;
        if settings.hero.density == Density::Response {
            settings.hero.response = parse_response(&self.response.read(cx).value())?;
        }
        settings.hero.validate()?;
        Ok(())
    }

    pub(crate) fn sync(&self, settings: &Settings, window: &mut Window, cx: &mut Context<Viewer>) {
        self.count.update(cx, |input, cx| {
            input.set_value(settings.hero.batches.to_string(), window, cx)
        });
        self.response.update(cx, |input, cx| {
            input.set_value(response_text(settings), window, cx)
        });
    }
}

fn response_text(settings: &Settings) -> String {
    settings
        .hero
        .response
        .iter()
        .map(|(nm, p)| format!("{nm}:{p}"))
        .collect::<Vec<_>>()
        .join(" ")
}

impl Viewer {
    pub(crate) fn refresh_hero_preview(&mut self) {
        self.hero.data = preview(&self.colour.source, &self.trace.settings)
            .map(Arc::new)
            .map_err(|error| error.to_string());
        self.hero.page = self
            .hero
            .page
            .min(self.trace.settings.hero.batches.saturating_sub(1) / PAGE);
        self.hero.hovered = None;
    }

    pub(crate) fn hero_toggle(&self, cx: &Context<Self>) -> Button {
        Button::new("hero-open")
            .small()
            .outline()
            .label("Hero batches")
            .icon(IconName::Asterisk)
            .tooltip("Open the hero-wavelength schedule and sampling plot")
            .selected(self.hero.open)
            .on_click(cx.listener(|viewer, _, window, cx| {
                viewer.hero.open = !viewer.hero.open;
                viewer.sources.open = false;
                viewer.dock_maximized = false;
                if viewer.hero.open {
                    viewer.hero.sync(&viewer.trace.settings, window, cx);
                    let mut settings = viewer.trace.settings.clone();
                    settings.solver = Solver::Hero;
                    viewer.refresh_hero_preview();
                    if !viewer.trace.explicit || settings != viewer.trace.settings {
                        viewer.apply_trace(settings, window, cx);
                    }
                }
                cx.notify();
            }))
    }

    pub(crate) fn hero_pane(&self, window: &Window, cx: &mut Context<Self>) -> Stateful<Div> {
        let hero = &self.trace.settings.hero;
        let mut panel = div()
            .id("hero-pane")
            .size_full()
            .overflow_scroll()
            .flex()
            .flex_col()
            .gap_2()
            .pt_2();
        let settings = div().flex().flex_wrap().gap_3().px_3()
            .child(row("Source", "Spectrum sampled for each batch", self.source_menu("hero-source", false, cx)))
            .child(row("Wavelengths / batch", "Number of correlated wavelengths, 1–8",
                select("hero-n", hero.wavelengths, &[(1,"1"), (2,"2"), (3,"3"), (4,"4"), (5,"5"), (6,"6"), (7,"7"), (8,"8")], None, |s, n| { s.hero.wavelengths = n; s.solver = Solver::Hero; }, cx)))
            .child(div().w(px(90.0)).child(row("Batches", "Number of independent spectral packets, 2–128", Input::new(&self.hero.count).small())))
            .child(row("Density", "Probability density used to draw wavelengths",
                select("hero-density", hero.density, Density::OPTIONS, None, |s, d| { s.hero.density = d; s.solver = Solver::Hero; }, cx)))
            .child(row("Dispersion", "Split or terminate companions when directions diverge",
                select("hero-policy", hero.terminate, &[(false,"Split"), (true,"Terminate")], None, |s, d| { s.hero.terminate = d; s.solver = Solver::Hero; }, cx)))
            .child(div().w(px(144.0)).child(self.trace.seed_field()))
            .when(hero.density == Density::Response, |controls| controls.child(row("Response", "Space-separated wavelength in nm and response pairs, for example 380:0.1 780:1", Input::new(&self.hero.response).small())));
        panel = panel
            .child(settings)
            .children(self.hero.validation.as_ref().map(|error| {
                div()
                    .px_3()
                    .text_sm()
                    .text_color(cx.theme().danger)
                    .child(error.clone())
            }));
        match &self.hero.data {
            Ok(data) => panel
                .child(self.hero_chart(data.clone(), window, cx))
                .child(self.batch_table(data, cx)),
            Err(error) => panel.child(
                div()
                    .px_3()
                    .text_sm()
                    .text_color(cx.theme().danger)
                    .child(error.clone()),
            ),
        }
    }

    fn hero_chart(&self, data: Arc<Preview>, window: &Window, cx: &mut Context<Self>) -> Div {
        let theme = cx.theme();
        let colours = batch_colours(cx);
        let source = theme.chart_1;
        let density = theme.chart_2;
        let foreground = theme.foreground;
        let overview = theme.muted_foreground;
        let background = theme.muted.opacity(0.35);
        let w = (f32::from(window.viewport_size().width) - 130.0).max(240.0);
        let (lo, hi) = data.bounds;
        let x_at = move |nm: f64| (w * ((nm - lo) / (hi - lo)) as f32).clamp(0.0, w);
        let peak = data
            .curves
            .iter()
            .fold(0.0_f64, |peak, &(_, s, d)| peak.max(s).max(d))
            .max(1e-8);
        let y_max = peak * 1.05;
        let chart = data.clone();
        let curves = canvas(
            |_, _, _| {},
            move |bounds, (), window, _| {
                for (colour, sampling) in [(source, false), (density, true)] {
                    let points: Vec<_> = chart
                        .curves
                        .iter()
                        .map(|&(nm, s, d)| {
                            let value = if sampling { d } else { s };
                            bounds.origin
                                + point(
                                    px(x_at(nm)),
                                    px(CURVE_HEIGHT * (1.0 - (value / y_max) as f32)),
                                )
                        })
                        .collect();
                    stroke(window, &points, colour, 1.5);
                }
            },
        )
        .w(px(w))
        .h(px(CURVE_HEIGHT));
        let active = self.hero.hovered;
        let page = self.hero.page;
        let page_rows = data.batches.len().saturating_sub(page * PAGE).min(PAGE);
        let lanes = page_rows as f32 * LANE;
        let aggregated = data.batches.len() > PAGE;
        let strip = lanes + if aggregated { HISTOGRAM } else { 0.0 };
        let entity = cx.entity().downgrade();
        let markers = canvas(
            move |bounds, _, _| (entity, bounds),
            move |bounds, (entity, hit_bounds), window, _| {
                let at = |x, y| bounds.origin + point(px(x), px(y));
                for (lane, batch) in data.batches.iter().skip(page * PAGE).take(PAGE).enumerate() {
                    let y = LANE * (lane as f32 + 0.5);
                    let highlighted = active == Some(batch.index);
                    let colour = colours[(batch.index - 1) % colours.len()];
                    if highlighted {
                        stroke(
                            window,
                            &[at(0.0, y), at(w, y)],
                            foreground.opacity(0.18),
                            LANE,
                        );
                    }
                    for (i, &nm) in batch.wavelengths_nm.iter().enumerate() {
                        let x = x_at(nm);
                        let half = if i == 0 { 3.0 } else { 1.7 };
                        stroke(
                            window,
                            &[at(x, y - half), at(x, y + half)],
                            colour,
                            if i == 0 { 3.0 } else { 1.5 },
                        );
                    }
                }
                if aggregated {
                    let mut bins = [0_u32; 80];
                    for nm in data.batches.iter().flat_map(|batch| &batch.wavelengths_nm) {
                        let bin = ((x_at(*nm) / w) * bins.len() as f32) as usize;
                        bins[bin.min(79)] += 1;
                    }
                    let max = bins.iter().copied().max().unwrap_or(1).max(1) as f32;
                    for (i, &count) in bins.iter().enumerate() {
                        let x = w * (i as f32 + 0.5) / bins.len() as f32;
                        stroke(
                            window,
                            &[
                                at(x, strip),
                                at(x, strip - (HISTOGRAM - 3.0) * count as f32 / max),
                            ],
                            overview,
                            w / 90.0,
                        );
                    }
                }
                let rows = data.clone();
                window.on_mouse_event(move |event: &MouseMoveEvent, phase, _, cx| {
                    if phase != DispatchPhase::Bubble || !hit_bounds.contains(&event.position) {
                        return;
                    }
                    let point = event.position - hit_bounds.origin;
                    let lane = (f32::from(point.y) / LANE).floor() as usize;
                    let hover = rows
                        .batches
                        .get(page * PAGE + lane)
                        .filter(|batch| {
                            lane < page_rows
                                && batch
                                    .wavelengths_nm
                                    .iter()
                                    .any(|&nm| (x_at(nm) - f32::from(point.x)).abs() <= 7.0)
                        })
                        .map(|batch| batch.index);
                    let _ = entity.update(cx, |viewer, cx| viewer.hover_batch(hover, cx));
                });
            },
        )
        .w(px(w))
        .h(px(strip));
        let key = div()
            .flex()
            .flex_wrap()
            .gap_3()
            .text_xs()
            .child(swatch(source, (15.0, 2.0), "Source PDF"))
            .child(swatch(density, (15.0, 2.0), "Sampling PDF"))
            .child(swatch(colours[0], (3.0, 9.0), "Hero tick"))
            .child(swatch(colours[0], (2.0, 5.0), "Companion tick"))
            .when(aggregated, |key| {
                key.child(swatch(overview, (8.0, 9.0), "All batches · histogram"))
            });
        let plot = div().flex().flex_col().child(curves).child(
            div()
                .id("marker-strip")
                .bg(background)
                .child(markers)
                .on_hover(cx.listener(|viewer, entered: &bool, _, cx| {
                    if !entered {
                        viewer.hover_batch(None, cx);
                    }
                })),
        );
        div()
            .px_3()
            .flex_none()
            .child(key)
            .child(div().pl_3().child(chart_axes(
                (
                    "hero",
                    [
                        "Wavelength, in nanometres",
                        "Both continuous PDFs normalized to unit area over the plotted band",
                    ],
                ),
                plot,
                [w, CURVE_HEIGHT],
                (lo, hi),
                (0.0, y_max),
                Some(|value| {
                    if value.abs() < 1e-12 {
                        "0".into()
                    } else {
                        format!("{value:.2e}")
                    }
                }),
                cx,
            )))
            .child(
                div()
                    .text_xs()
                    .child("Wavelength (nm) · PDF (1/nm), unit area over the plotted band"),
            )
    }

    fn hover_batch(&mut self, value: Option<usize>, cx: &mut Context<Self>) {
        if self.hero.hovered != value {
            self.hero.hovered = value;
            cx.notify();
        }
    }

    fn batch_table(&self, data: &Preview, cx: &mut Context<Self>) -> Div {
        let start = self.hero.page * PAGE;
        let end = (start + PAGE).min(data.batches.len());
        let theme = cx.theme();
        let rows = data.batches[start..end].iter().map(|batch| {
            let index = batch.index;
            let active = self.hero.hovered == Some(index);
            batch_row(
                batch,
                batch_colours(cx)[(index - 1) % batch_colours(cx).len()],
            )
            .id(("hero-batch", index))
            .px_2()
            .py_1()
            .border_b_1()
            .border_color(theme.border)
            .when(active, |row| row.bg(theme.accent))
            .on_hover(cx.listener(move |viewer, inside: &bool, _, cx| {
                viewer.hover_batch(inside.then_some(index), cx)
            }))
        });
        let nav = div()
            .flex()
            .items_center()
            .gap_2()
            .child(div().flex_1().child(format!(
                "Batches {}–{} of {}",
                start + 1,
                end,
                data.batches.len()
            )))
            .children(
                [
                    ("Previous", start == 0, -1),
                    ("Next", end == data.batches.len(), 1),
                ]
                .map(|(label, disabled, delta)| {
                    Button::new(label)
                        .small()
                        .outline()
                        .label(label)
                        .icon(if delta < 0 {
                            IconName::ChevronLeft
                        } else {
                            IconName::ChevronRight
                        })
                        .tooltip("Change the displayed batch rows and plot ticks")
                        .disabled(disabled)
                        .on_click(cx.listener(move |viewer, _, _, cx| {
                            viewer.hero.page = viewer.hero.page.saturating_add_signed(delta);
                            viewer.hover_batch(None, cx);
                            cx.notify();
                        }))
                }),
            );
        div().px_3().pb_3().flex().flex_col().gap_1().flex_none()
            .child(nav).child(div().text_xs().text_color(theme.muted_foreground)
                .child("Each packet shows λ (nm) / p (1/nm) / w (per unit flux), hero first. Hover a row or tick to match it."))
            .children(rows)
    }
}

fn batch_colours(cx: &App) -> [Hsla; 6] {
    let theme = cx.theme();
    [
        theme.chart_1,
        theme.chart_2,
        theme.chart_3,
        theme.chart_4,
        theme.chart_5,
        theme.danger,
    ]
}

fn swatch(colour: Hsla, (w, h): (f32, f32), label: &'static str) -> Div {
    div()
        .flex()
        .items_center()
        .gap_1()
        .child(div().w(px(w)).h(px(h)).bg(colour))
        .child(label)
}

fn batch_row(batch: &Batch, colour: Hsla) -> Div {
    div()
        .flex()
        .items_center()
        .gap_3()
        .text_xs()
        .child(
            div()
                .w(px(40.0))
                .font_weight(FontWeight::BOLD)
                .text_color(colour)
                .child(format!("#{}", batch.index)),
        )
        .children(
            batch
                .wavelengths_nm
                .iter()
                .zip(&batch.pdf)
                .zip(&batch.weight)
                .map(|((&nm, pdf), weight)| {
                    let pdf = pdf.map_or_else(|| "delta".into(), |pdf| format!("{pdf:.2e}"));
                    div()
                        .flex_none()
                        .child(format!("{nm:.1} / {pdf} / {weight:.2e}"))
                }),
        )
}

fn stroke(window: &mut Window, points: &[Point<Pixels>], color: Hsla, width: f32) {
    if let Some((point, rest)) = points.split_first() {
        let mut path = PathBuilder::stroke(px(width));
        path.move_to(*point);
        for &point in rest {
            path.line_to(point);
        }
        if let Ok(path) = path.build() {
            window.paint_path(path, color);
        }
    }
}
