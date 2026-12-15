use std::ops::Deref;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
use std::time::{Duration, Instant};

use d3rs::axis::{AxisConfig, AxisTheme, render_axis};
use d3rs::color::D3Color;
use d3rs::contour::ContourGenerator;
use d3rs::legend::legend_from_scale;
use d3rs::scale::{LinearScale, Scale};
use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::button::{Button, ButtonVariants};
use gpui_component::resizable::{ResizablePanelGroup, resizable_panel};
use gpui_component::{ActiveTheme, Disableable, IconName, Selectable, Sizable};
use gpui_px::{ColorScale, heatmap, line};
use taffeta_view::colour::{
    ColourAnalysis, ColourRequest, Estimator, MetricGrid, Source, SourceSpectrum, White,
    analyse_configured, spectral_locus, srgb_triangle, wavelength_legend,
};
use taffeta_view::preferences::{ConfigDocument, Preferences};
use taffeta_view::presets::Preset;

use crate::{Viewer, style};

#[derive(Default)]
struct Job {
    cancelled: AtomicBool,
    done: AtomicUsize,
    total: AtomicUsize,
}

pub(crate) struct ColourPanel {
    pub(crate) open: bool,
    pub(crate) source: Source,
    estimator: Estimator,
    white: White,
    full_delta_e: bool,
    stops: f64,
    spectrum: Option<SourceSpectrum>,
    job: Option<Arc<Job>>,
    error: Option<String>,
    result: Option<ColourAnalysis>,
    image: Option<Arc<RenderImage>>,
    display_rgb: Arc<[[f64; 3]]>,
    loaded: Instant,
    elapsed: Duration,
    pub(crate) render_times: Vec<f64>,
    frame_intervals: Vec<f64>,
    hover: Option<(usize, usize)>,
}

impl ColourPanel {
    pub(crate) fn new(preset: Option<Preset>, open: bool, source: Source, loaded: Instant) -> Self {
        Self {
            open: open && preset.is_some_and(|p| !Estimator::choices(p).is_empty()),
            source,
            estimator: preset.map_or(Estimator::Nearest, Estimator::initial),
            white: White::default(),
            full_delta_e: false,
            stops: 0.0,
            spectrum: None,
            job: None,
            error: None,
            result: None,
            image: None,
            display_rgb: Arc::default(),
            loaded,
            elapsed: Duration::ZERO,
            render_times: Vec::new(),
            frame_intervals: Vec::new(),
            hover: None,
        }
    }

    pub(crate) fn pending(&self) -> bool {
        self.job.is_some()
    }

    pub(crate) fn error(&self) -> Option<&str> {
        self.error.as_deref()
    }

    pub(crate) fn source(&self) -> Source {
        self.source.clone()
    }

    pub(crate) fn drop_image(&mut self, window: &mut Window) {
        if let Some(old) = self.image.take() {
            let _ = window.drop_image(old);
        }
    }

    pub(crate) fn cancel(&mut self) {
        if let Some(job) = self.job.take() {
            job.cancelled.store(true, Relaxed);
        }
    }

    fn update_image(&mut self, window: &mut Window) {
        self.drop_image(window);
        if let Some(report) = &self.result {
            self.display_rgb = report.display_rgb(self.stops).into();
            let image =
                image::RgbaImage::from_fn(report.map.nx as u32, report.map.ny as u32, |x, y| {
                    let i = (report.map.ny - 1 - y as usize) * report.map.nx + x as usize;
                    let [r, g, b] = bytes(self.display_rgb[i]);
                    image::Rgba([b, g, r, 255])
                });
            let image = image::imageops::resize(
                &image,
                image.width() * 8,
                image.height() * 8,
                image::imageops::FilterType::Nearest,
            );
            self.image = Some(Arc::new(RenderImage::new([image::Frame::new(image)])));
        }
    }
}

impl Drop for ColourPanel {
    fn drop(&mut self) {
        self.cancel();
    }
}

impl Viewer {
    pub(crate) fn start_colour(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if self.hero.open {
            self.refresh_hero_preview();
        }
        let Some(preset) = self.preset.filter(|p| !Estimator::choices(*p).is_empty()) else {
            return;
        };
        let state = &mut self.colour;
        state.cancel();
        state.result = None;
        state.update_image(window);
        state.hover = None;
        state.error = None;
        state.render_times.clear();
        state.frame_intervals.clear();
        let started = Instant::now();
        let job = Arc::new(Job::default());
        state.job = Some(job.clone());
        if self.capture_at_start.is_some() && state.open {
            measure_trace_frames(window, cx.entity().downgrade(), job.clone(), None);
        }
        let request = ColourRequest {
            preset,
            source: state.source.clone(),
            estimator: state.estimator,
            white: state.white,
        };
        let worker_job = job.clone();
        let edited = self.model.current().waveguide();
        let settings = self.trace.explicit.then(|| self.trace.settings.clone());
        let result = cx.background_executor().spawn(async move {
            let spectrum = request
                .source
                .spectrum()
                .map_err(|error| error.to_string())?;
            let report = analyse_configured(
                request,
                settings.as_ref(),
                edited.as_ref(),
                |done, total| {
                    worker_job.total.store(total, Relaxed);
                    worker_job.done.store(done, Relaxed);
                    !worker_job.cancelled.load(Relaxed)
                },
            )
            .map_err(|error| error.to_string())?;
            Ok::<_, String>((spectrum, report, Instant::now()))
        });
        let progress = job.clone();
        cx.spawn_in(window, async move |viewer, cx| {
            while !progress.cancelled.load(Relaxed) {
                cx.background_executor()
                    .timer(Duration::from_millis(32))
                    .await;
                let pending = viewer
                    .update(cx, |viewer, cx| {
                        let pending = viewer
                            .colour
                            .job
                            .as_ref()
                            .is_some_and(|job| Arc::ptr_eq(job, &progress));
                        if pending {
                            cx.notify();
                        }
                        pending
                    })
                    .unwrap_or(false);
                if !pending {
                    break;
                }
            }
        })
        .detach();
        cx.spawn_in(window, async move |viewer, cx| {
            let result = result.await;
            let _ = cx.update(|window, cx| viewer.update(cx, |viewer, cx| {
                if !viewer.colour.job.as_ref().is_some_and(|current| Arc::ptr_eq(current, &job)) { return; }
                viewer.colour.job = None;
                match result {
                    Ok((spectrum, report, completed)) => {
                        viewer.colour.spectrum = Some(spectrum);
                        viewer.colour.result = report;
                        viewer.colour.elapsed = completed.saturating_duration_since(started);
                        viewer.colour.update_image(window);
                        if viewer.capture_at_start.is_some() {
                            let samples = &viewer.colour.render_times;
                            let mean = samples.iter().sum::<f64>() / samples.len().max(1) as f64;
                            let max = samples.iter().copied().fold(0.0, f64::max);
                            let first = completed.saturating_duration_since(viewer.colour.loaded).as_secs_f64() * 1000.0;
                            let frames = &viewer.colour.frame_intervals;
                            let cadence = if frames.is_empty() {
                                "no interval completed".into()
                            } else {
                                format!("mean {:.2} ms ({} samples)", frames.iter().sum::<f64>() / frames.len() as f64, frames.len())
                            };
                            println!("First colour map: {first:.2} ms from preset load, {:.2} ms from job start. Viewer UI render while tracing: mean {mean:.2} ms, max {max:.2} ms ({} samples). Animation-frame interval: {cadence}.", viewer.colour.elapsed.as_secs_f64()*1000.0, samples.len());
                        }
                    }
                    Err(error) => viewer.colour.error = Some(error),
                }
                cx.notify();
            }));
        }).detach();
        cx.notify();
    }

    pub(crate) fn colour_toggle(&self, cx: &mut Context<Self>) -> Option<Button> {
        self.preset.filter(|p| !Estimator::choices(*p).is_empty())?;
        Some(
            Button::new("colour-panel")
                .small()
                .outline()
                .tooltip("Open the colour analysis pane")
                .label("Colour")
                .icon(IconName::Palette)
                .selected(self.colour.open && !self.hero.open && !self.sources.open)
                .on_click(cx.listener(|viewer, _, window, cx| {
                    let was_visible =
                        viewer.colour.open && !viewer.sources.open && !viewer.hero.open;
                    viewer.sources.open = false;
                    viewer.hero.open = false;
                    viewer.dock_maximized = false;
                    viewer.colour.open = !was_visible;
                    if viewer.colour.open
                        && viewer.colour.result.is_none()
                        && !viewer.colour.pending()
                    {
                        viewer.start_colour(window, cx);
                    }
                    cx.notify();
                })),
        )
    }

    pub(crate) fn colour_dashboard(&self, window: &Window, cx: &mut Context<Self>) -> Div {
        let state = &self.colour;
        let solver = self.trace.settings.solver;
        let controlled = self.trace.explicit && self.trace.settings.coefficient().is_some();
        let estimators = self
            .preset
            .into_iter()
            .flat_map(Estimator::choices)
            .map(|&estimator| {
                use taffeta_view::config::Solver;
                let disabled = match (solver, estimator) {
                    (_, Estimator::M1) => None,
                    (Solver::Stochastic, Estimator::Kde) => {
                        Some("Shared KDE uses the hero hit estimator")
                    }
                    _ if controlled && estimator != Estimator::Nearest => {
                        Some("The control-variate beam baseline uses nearest-cell accumulation")
                    }
                    _ => None,
                };
                let selected = if solver == Solver::Beam {
                    estimator == Estimator::M1
                } else {
                    estimator == state.estimator
                };
                choice(estimator.label(), selected)
                    .disabled(disabled.is_some())
                    .when_some(disabled, Button::tooltip)
                    .on_click(cx.listener(move |v, _, window, cx| {
                        if estimator != v.colour.estimator
                            || (estimator == Estimator::M1)
                                != (v.trace.settings.solver == Solver::Beam)
                        {
                            v.colour.estimator = estimator;
                            if estimator == Estimator::M1 {
                                v.trace.settings.solver = taffeta_view::config::Solver::Beam;
                            } else if v.trace.settings.solver == taffeta_view::config::Solver::Beam
                            {
                                v.trace.settings.solver = taffeta_view::config::Solver::Hero;
                            }
                            v.start_colour(window, cx);
                        }
                    }))
            });
        let whites = White::ALL.map(|white| {
            Button::new(("white", white as usize))
                .small()
                .label(white.label())
                .tooltip("Reference white for colour differences and chromaticity")
                .outline()
                .selected(white == state.white)
                .on_click(cx.listener(move |v, _, window, cx| {
                    if white != v.colour.white {
                        v.colour.white = white;
                        v.start_colour(window, cx);
                    }
                }))
        });
        let controls = div()
            .flex()
            .flex_wrap()
            .items_center()
            .gap_4()
            .child(
                div()
                    .flex()
                    .flex_col()
                    .gap_1()
                    .text_xs()
                    .child("Source")
                    .child(self.source_menu("colour-source", false, cx)),
            )
            .child(control_group("Estimator", estimators))
            .child(control_group("White", whites));
        let status = if let Some(job) = &state.job {
            let total = job.total.load(Relaxed);
            let done = job.done.load(Relaxed).min(total);
            let message = if done == total && total > 0 {
                "Assembling colour and uncertainty…".into()
            } else {
                format!("Tracing · {}%", 100 * done / total.max(1))
            };
            div().flex().items_center().gap_3().child(message).child(
                Button::new("cancel-trace")
                    .outline()
                    .label("Cancel")
                    .icon(IconName::Close)
                    .tooltip("Stop the current colour trace")
                    .on_click(cx.listener(|v, _, _, cx| {
                        v.colour.cancel();
                        cx.notify();
                    })),
            )
        } else if let Some(error) = &state.error {
            div().text_color(cx.theme().danger).child(error.clone())
        } else if let Some(result) = &state.result {
            div().child(format!(
                "{} / {} lit cells · {:.0} ms · {}",
                result.map.summary.included_cells,
                result.map.summary.total_cells,
                state.elapsed.as_secs_f64() * 1000.0,
                result.map.summary_uncertainty.map_or_else(
                    || "M1 quadrature".into(),
                    |u| format!("{} independent hero batches", u.batches)
                )
            ))
        } else {
            div().child("Trace cancelled").child(
                Button::new("restart-trace")
                    .outline()
                    .label("Run")
                    .tooltip("Start the colour trace")
                    .on_click(cx.listener(|v, _, window, cx| v.start_colour(window, cx))),
            )
        };
        let split = state
            .result
            .as_ref()
            .zip(state.spectrum.as_ref())
            .map(|(report, spectrum)| {
                let spectra = scroll_section("colour-spectra", "Spectrum", cx)
                    .child(spectrum_card(spectrum, cx));
                let chroma = scroll_section("colour-chromaticity", "Chromaticity", cx)
                    .child(chromaticity_card(report, state.display_rgb.clone(), cx));
                let maps = scroll_section("colour-maps", "Detector maps", cx)
                    .child(self.true_colour_card(report, cx))
                    .child(self.metric_card(
                        report,
                        2,
                        "Luminance · relative Y",
                        &report.luminance,
                        None,
                        ColorScale::Inferno,
                        cx,
                    ))
                    .child(self.metric_card(
                        report,
                        3,
                        "CCT · K",
                        &report.cct,
                        None,
                        ColorScale::Coolwarm,
                        cx,
                    ));
                let differences = scroll_section("colour-differences", "Colour differences", cx)
                    .child(
                        div()
                            .flex()
                            .flex_wrap()
                            .gap_3()
                            .child(self.metric_card(
                                report,
                                0,
                                "Δu′v′",
                                &report.uv,
                                Some(0.004),
                                ColorScale::Viridis,
                                cx,
                            ))
                            .child(self.metric_card(
                                report,
                                1,
                                if state.full_delta_e {
                                    "ΔE00 · includes lightness"
                                } else {
                                    "ΔE00 · chroma only"
                                },
                                if state.full_delta_e {
                                    &report.de_full
                                } else {
                                    &report.de_chroma
                                },
                                Some(1.0),
                                ColorScale::Viridis,
                                cx,
                            )),
                    )
                    .child(summary_card(report, cx));
                let width = f32::from(window.viewport_size().width).max(240.0);
                let height = ((f32::from(window.viewport_size().height) - 82.0)
                    * if self.dock_maximized {
                        1.0
                    } else {
                        self.preferences.dock
                    }
                    - 130.0)
                    .max(220.0);
                let upper = self.colour_split(
                    "colour-upper",
                    Axis::Horizontal,
                    (spectra, chroma),
                    width,
                    |prefs| &mut prefs.colour_spectrum,
                    cx,
                );
                let lower = self.colour_split(
                    "colour-lower",
                    Axis::Horizontal,
                    (maps, differences),
                    width,
                    |prefs| &mut prefs.colour_maps,
                    cx,
                );
                self.colour_split(
                    "colour-rows",
                    Axis::Vertical,
                    (upper, lower),
                    height,
                    |prefs| &mut prefs.colour_upper,
                    cx,
                )
            });
        div()
            .size_full()
            .flex()
            .flex_col()
            .min_h_0()
            .bg(cx.theme().background)
            .text_color(cx.theme().foreground)
            .child(
                div()
                    .px_3()
                    .py_2()
                    .flex_none()
                    .flex()
                    .flex_col()
                    .gap_2()
                    .child(controls)
                    .child(status.text_xs().text_color(cx.theme().muted_foreground))
                    .children(
                        state
                            .result
                            .iter()
                            .flat_map(|report| &report.map.warnings)
                            .map(|warning| {
                                div()
                                    .text_xs()
                                    .text_color(cx.theme().warning)
                                    .child(warning.clone())
                            }),
                    ),
            )
            .children(split.map(|split| div().flex_1().min_h_0().child(split)))
    }

    fn colour_split(
        &self,
        id: &'static str,
        axis: Axis,
        (first, second): (impl IntoElement, impl IntoElement),
        total_size: f32,
        preference: fn(&mut Preferences) -> &mut f32,
        cx: &Context<Self>,
    ) -> ResizablePanelGroup {
        let mut saved = self.preferences;
        let fraction = preference(&mut saved).clamp(0.15, 0.85);
        let entity = cx.entity().downgrade();
        ResizablePanelGroup::new(id)
            .axis(axis)
            .child(
                resizable_panel()
                    .size(px(total_size * fraction))
                    .size_range(px(110.0)..Pixels::MAX)
                    .child(first),
            )
            .child(
                resizable_panel()
                    .size(px(total_size * (1.0 - fraction)))
                    .size_range(px(110.0)..Pixels::MAX)
                    .child(second),
            )
            .on_resize(move |panels, _, cx| {
                let Some(&[first, second]) = panels.read(cx).sizes().get(..2) else {
                    return;
                };
                let first = f32::from(first);
                let total = first + f32::from(second);
                if total > 0.0 {
                    let _ = entity.update(cx, |viewer, cx| {
                        *preference(&mut viewer.preferences) = first / total;
                        if let Err(error) = viewer.preferences.save() {
                            viewer.message = Some(format!("Preferences: {error}"));
                        }
                        cx.notify();
                    });
                }
            })
    }

    pub(crate) fn trace_progress(&self) -> Option<String> {
        let job = self.colour.job.as_ref()?;
        let total = job.total.load(Relaxed);
        let done = job.done.load(Relaxed).min(total);
        Some(format!("Tracing · {}%", 100 * done / total.max(1)))
    }

    fn true_colour_card(&self, report: &ColourAnalysis, cx: &mut Context<Self>) -> Div {
        let state = &self.colour;
        let grid = report.map.grid;
        let aspect = (grid.x_mm.1 - grid.x_mm.0) / (grid.y_mm.1 - grid.y_mm.0);
        let width = (126.0 * aspect).min(304.0);
        let height = width / aspect;
        card("Eyebox true colour", 340.0, cx)
            .child(
                div()
                    .h(px(154.0))
                    .flex()
                    .items_center()
                    .justify_center()
                    .children(
                        state.image.as_ref().map(|image| {
                            img(image.clone()).w(px(width as f32)).h(px(height as f32))
                        }),
                    ),
            )
            .child(
                div()
                    .flex()
                    .items_center()
                    .gap_2()
                    .text_xs()
                    .child(
                        Button::new("exposure-down")
                            .outline()
                            .label("−")
                            .tooltip("Reduce display exposure by half a stop")
                            .on_click(cx.listener(|v, _, w, cx| {
                                v.colour.stops = (v.colour.stops - 0.5).max(-6.0);
                                v.colour.update_image(w);
                                cx.notify();
                            })),
                    )
                    .child(format!("Exposure {:+.1} EV", state.stops))
                    .child(
                        Button::new("exposure-up")
                            .small()
                            .outline()
                            .icon(IconName::Plus)
                            .tooltip("Increase display exposure by half a stop")
                            .on_click(cx.listener(|v, _, w, cx| {
                                v.colour.stops = (v.colour.stops + 0.5).min(6.0);
                                v.colour.update_image(w);
                                cx.notify();
                            })),
                    )
                    .child(
                        Button::new("exposure-auto")
                            .ghost()
                            .label("Auto")
                            .tooltip("Restore automatic exposure")
                            .on_click(cx.listener(|v, _, w, cx| {
                                v.colour.stops = 0.0;
                                v.colour.update_image(w);
                                cx.notify();
                            })),
                    ),
            )
    }

    #[allow(clippy::too_many_arguments)]
    fn metric_card(
        &self,
        result: &ColourAnalysis,
        id: usize,
        title: &'static str,
        metric: &MetricGrid,
        jnd: Option<f64>,
        palette: ColorScale,
        cx: &mut Context<Self>,
    ) -> Div {
        let map = &result.map;
        let grid = map.grid;
        let [nx, ny] = [map.nx, map.ny];
        let (lo, hi) = metric
            .values
            .iter()
            .flatten()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                (lo.min(x), hi.max(x))
            });
        let lo = if id == 3 && lo.is_finite() { lo } else { 0.0 };
        let hi = if hi > lo {
            hi.max(jnd.unwrap_or(0.0))
        } else {
            lo + jnd.unwrap_or(1.0)
        };
        // Leave the bottom quarter of the chart's normalization for missing cells.
        let missing = lo - (hi - lo) / 3.0;
        let z: Vec<_> = metric.values.iter().map(|v| v.unwrap_or(missing)).collect();
        let (z_lo, z_hi) = z
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &x| {
                (lo.min(x), hi.max(x))
            });
        let palette_for_chart = palette.clone();
        let masked = D3Color::from_hex(style::rgb_hex(cx.theme().background));
        let color = ColorScale::custom(move |t| {
            let value = z_lo + t * (z_hi - z_lo);
            if value < lo - (hi - lo) * 0.01 {
                masked
            } else {
                palette_for_chart.map((value - lo) / (hi - lo))
            }
        });
        let x_step = (grid.x_mm.1 - grid.x_mm.0) / nx as f64;
        let y_step = (grid.y_mm.1 - grid.y_mm.0) / ny as f64;
        let x: Vec<_> = (0..nx).map(|i| grid.x_mm.0 + i as f64 * x_step).collect();
        let y: Vec<_> = (0..ny).map(|i| grid.y_mm.0 + i as f64 * y_step).collect();
        let w = 224.0;
        let h = (w * y_step * ny as f64 / (x_step * nx as f64)).clamp(100.0, 126.0);
        let chart = heatmap(&z, nx, ny)
            .size(w as f32 + 70.0, h as f32 + 40.0)
            .x(&x)
            .y(&y)
            .x_range(grid.x_mm.0, grid.x_mm.1)
            .y_range(grid.y_mm.0, grid.y_mm.1)
            .color_scale(color)
            .build();
        let contours = jnd.map(|threshold| {
            let samples: Vec<_> = metric
                .values
                .iter()
                .map(|v| v.unwrap_or(f64::NAN))
                .collect();
            ContourGenerator::new(nx, ny)
                .x(0.5, nx as f64 - 0.5)
                .y(0.5, ny as f64 - 0.5)
                .contour(&samples, threshold)
                .coordinates
        });
        let hitbox = canvas(
            |bounds, _, _| bounds,
            move |bounds, _, window, _| {
                if let Some(rings) = &contours {
                    let at = |x: f64, y: f64| {
                        bounds.origin
                            + point(
                                px((x * w / nx as f64) as f32),
                                px(((1.0 - y / ny as f64) * h) as f32),
                            )
                    };
                    for ring in rings {
                        for pair in ring.points.windows(2) {
                            if pair.iter().all(|p| p.x.is_finite() && p.y.is_finite()) {
                                let points = [at(pair[0].x, pair[0].y), at(pair[1].x, pair[1].y)];
                                stroke(window, &points, rgb(0xfafafa), 1.0);
                            }
                        }
                    }
                }
            },
        )
        .size_full();
        let left = AxisConfig::left().total_size();
        let plot = clipped_chart(chart.ok(), left, [w as f32, h as f32], cx).child(
            div()
                .id(("metric-hover", id))
                .absolute()
                .left_0()
                .top_0()
                .w(px(w as f32))
                .h(px(h as f32))
                .child(hitbox)
                .on_mouse_move(cx.listener(move |v, event: &MouseMoveEvent, _, cx| {
                    // The plot's bounds come from a GPUI canvas prepaint pass below.
                    if let Some(bounds) = v.colour_plot_bounds[id] {
                        let relative = event.position - bounds.origin;
                        let x =
                            ((f32::from(relative.x) as f64 / w * nx as f64) as usize).min(nx - 1);
                        let y = ((1.0 - f32::from(relative.y) as f64 / h) * ny as f64) as usize;
                        let next = Some((id, y.min(ny - 1) * nx + x));
                        if v.colour.hover != next {
                            v.colour.hover = next;
                            cx.notify();
                        }
                    }
                }))
                .on_hover(cx.listener(move |v, entered: &bool, _, cx| {
                    if !entered && v.colour.hover.is_some_and(|(chart, _)| chart == id) {
                        v.colour.hover = None;
                        cx.notify();
                    }
                }))
                .child({
                    let weak = cx.entity().downgrade();
                    canvas(
                        move |bounds, window, cx| {
                            let weak = weak.clone();
                            window.defer(cx, move |_, cx| {
                                let _ =
                                    weak.update(cx, |v, _| v.colour_plot_bounds[id] = Some(bounds));
                            });
                        },
                        |_, (), _, _| {},
                    )
                    .absolute()
                    .inset_0()
                    .size_full()
                }),
        );
        let scale = LinearScale::new().domain(lo, hi).range(0.0, 1.0);
        let strip = (0..=64).map(|i| {
            (
                lo + (hi - lo) * f64::from(i) / 64.0,
                palette.map(f64::from(i) / 64.0),
            )
        });
        let footer = self
            .colour
            .hover
            .filter(|(chart, _)| *chart == id)
            .map_or_else(
                || {
                    jnd.map_or_else(
                        || "Detector coordinates · mm".to_owned(),
                        |j| format!("JND contour · {j}"),
                    )
                },
                |(_, i)| match (metric.values[i], metric.se[i]) {
                    (Some(value), Some(se)) => format!(
                        "Cell {}, {} · {} ± {} SE",
                        i % nx + 1,
                        i / nx + 1,
                        numeric(value),
                        numeric(se)
                    ),
                    (Some(value), None) => format!(
                        "Cell {}, {} · {} · SE unavailable",
                        i % nx + 1,
                        i / nx + 1,
                        numeric(value)
                    ),
                    _ => format!("Cell {}, {} · undefined", i % nx + 1, i / nx + 1),
                },
            );
        card(title, 300.0, cx)
            .child(chart_axes(
                (
                    title,
                    ["Detector x, in millimetres", "Detector y, in millimetres"],
                ),
                plot,
                [w as f32, h as f32],
                grid.x_mm,
                grid.y_mm,
                None,
                cx,
            ))
            .child(legend_strip(strip, &scale, [lo, hi], numeric))
            .child(
                div()
                    .text_xs()
                    .text_color(cx.theme().muted_foreground)
                    .child(footer),
            )
            .when(id == 1, |card| {
                card.child(
                    div().child(
                        Button::new("toggle-lightness")
                            .outline()
                            .xsmall()
                            .label(if self.colour.full_delta_e {
                                "Show chroma only"
                            } else {
                                "Include lightness"
                            })
                            .tooltip("Include differences in lightness in the CIEDE2000 metric")
                            .on_click(cx.listener(|viewer, _, _, cx| {
                                viewer.colour.full_delta_e = !viewer.colour.full_delta_e;
                                cx.notify();
                            })),
                    ),
                )
            })
    }
}

fn measure_trace_frames(
    window: &mut Window,
    viewer: WeakEntity<Viewer>,
    job: Arc<Job>,
    previous: Option<Instant>,
) {
    window.on_next_frame(move |window, cx| {
        let now = Instant::now();
        let pending = viewer
            .update(cx, |viewer, _| {
                let pending = viewer
                    .colour
                    .job
                    .as_ref()
                    .is_some_and(|active| Arc::ptr_eq(active, &job));
                if pending && let Some(previous) = previous {
                    viewer
                        .colour
                        .frame_intervals
                        .push(now.duration_since(previous).as_secs_f64() * 1000.0);
                }
                pending
            })
            .unwrap_or(false);
        if pending {
            measure_trace_frames(window, viewer, job, Some(now));
        }
    });
    window.refresh();
}

fn scroll_section(id: &'static str, title: &'static str, cx: &App) -> Stateful<Div> {
    div()
        .id(id)
        .size_full()
        .overflow_scroll()
        .flex()
        .flex_col()
        .gap_2()
        .px_3()
        .py_2()
        .child(
            div()
                .flex_none()
                .pb_1()
                .border_b_1()
                .border_color(cx.theme().border)
                .text_sm()
                .font_weight(FontWeight::SEMIBOLD)
                .child(title),
        )
}

fn choice(label: &'static str, selected: bool) -> Button {
    Button::new(label)
        .small()
        .outline()
        .label(label)
        .selected(selected)
        .tooltip(match label {
            "Nearest" => "Put each hit in its nearest detector cell",
            "CIC" => "Spread each hit across neighboring cells with linear weights",
            "Shared KDE" => "Smooth hits with a shared kernel bandwidth",
            "M1" => "Integrate beam footprints over the detector",
            _ => "Select this estimator",
        })
}

fn control_group(label: &'static str, buttons: impl IntoIterator<Item = Button>) -> Div {
    div()
        .flex()
        .items_center()
        .gap_1()
        .text_xs()
        .child(div().pr_1().child(label))
        .children(buttons)
}

fn card(title: &'static str, width: f32, cx: &App) -> Div {
    div()
        .w(px(width))
        .flex()
        .flex_col()
        .gap_1()
        .rounded_md()
        .border_1()
        .border_color(cx.theme().border)
        .bg(cx.theme().popover)
        .p_2()
        .child(
            div()
                .text_sm()
                .font_weight(FontWeight::SEMIBOLD)
                .child(title),
        )
}

fn bytes(rgb: [f64; 3]) -> [u8; 3] {
    rgb.map(|c| (c.clamp(0.0, 1.0) * 255.0).round() as u8)
}

fn hex(colour: [f64; 3]) -> u32 {
    let [r, g, b] = bytes(colour);
    u32::from_be_bytes([0, r, g, b])
}

fn numeric(value: f64) -> String {
    if value == 0.0 {
        "0".into()
    } else if value.abs() < 0.001 {
        format!("{value:.2e}")
    } else if value.abs() < 0.1 {
        format!("{value:.4}")
    } else if value.abs() < 100.0 {
        format!("{value:.2}")
    } else {
        format!("{value:.0}")
    }
}

fn legend_strip(
    samples: impl IntoIterator<Item = (f64, D3Color)>,
    scale: &LinearScale,
    endpoints: [f64; 2],
    format: impl Fn(f64) -> String,
) -> Div {
    let colors: Vec<_> = samples.into_iter().collect();
    let ends = legend_from_scale(
        |x| {
            colors
                .iter()
                .min_by(|a, b| (a.0 - x).abs().total_cmp(&(b.0 - x).abs()))
                .map_or(D3Color::from_hex(0), |c| c.1)
        },
        &endpoints,
        format,
    );
    let mut stops = vec![];
    for pair in colors.windows(2) {
        let left = scale.scale(pair[0].0) as f32;
        let right = scale.scale(pair[1].0) as f32;
        stops.push((left, right, pair[0].1.to_rgba(), pair[1].1.to_rgba()));
    }
    div()
        .flex()
        .flex_col()
        .gap_1()
        .text_xs()
        .child(
            canvas(
                |_, _, _| {},
                move |bounds, (), window, _| {
                    for &(left, right, first, last) in &stops {
                        let segment = Bounds::new(
                            bounds.origin + point(bounds.size.width * left, px(0.0)),
                            size(
                                bounds.size.width * (right - left) + px(0.3),
                                bounds.size.height,
                            ),
                        );
                        window.paint_quad(fill(
                            segment,
                            linear_gradient(
                                90.0,
                                linear_color_stop(first, 0.0),
                                linear_color_stop(last, 1.0),
                            ),
                        ));
                    }
                },
            )
            .w_full()
            .h(px(8.0)),
        )
        .child(
            div()
                .flex()
                .justify_between()
                .children(ends.into_iter().map(|item| div().child(item.label))),
        )
}

pub(crate) fn wavelength_strip() -> Div {
    let scale = LinearScale::new().domain(380.0, 780.0).range(0.0, 1.0);
    div().w(px(220.0)).child(legend_strip(
        wavelength_legend().map(|(nm, rgb)| (nm, D3Color::from_hex(hex(rgb)))),
        &scale,
        [380.0, 780.0],
        |nm| format!("{nm:.0} nm"),
    ))
}

pub(crate) fn spectrum_card(spectrum: &SourceSpectrum, cx: &App) -> Div {
    let (x, y): (Vec<_>, Vec<_>) = spectrum.samples.iter().map(|p| (p.nm, p.density)).unzip();
    let peak = y.iter().copied().fold(0.0, f64::max);
    let plot_size = [322.0, 110.0];
    let chart = line(&x, &y)
        .size(plot_size[0] + 70.0, plot_size[1] + 40.0)
        .x_range(380.0, 780.0)
        .y_range(0.0, 1.08 * peak)
        .color(style::rgb_hex(cx.theme().foreground))
        .stroke_width(1.1)
        .theme(style::plot_theme(cx));
    let chart = spectrum
        .samples
        .iter()
        .filter(|p| p.density > peak * 1e-4)
        .fold(chart, |chart, p| {
            chart.add_series_with_x(
                &[p.nm, p.nm],
                &[0.0, p.density],
                None::<String>,
                hex(p.rgb),
                1.0,
                0.82,
            )
        });
    let left = AxisConfig::left().with_label_font_size(8.0).total_size();
    let plot = clipped_chart(chart.build().ok(), left, plot_size, cx);
    let [x, y, z] = spectrum.xyz;
    let total = x + y + z;
    let chromaticity = if total > 0.0 {
        format!("CIE x {:.4} · y {:.4}", x / total, y / total)
    } else {
        "Chromaticity unavailable".into()
    };
    card("Source spectrum · relative power / nm", 390.0, cx)
        .child(chart_axes(
            (
                "spectrum",
                [
                    "Wavelength, in nanometres",
                    "Relative power density, per nanometre",
                ],
            ),
            plot,
            plot_size,
            (380.0, 780.0),
            (0.0, 1.08 * peak),
            Some(|y| {
                if y == 0.0 {
                    "0".into()
                } else {
                    format!("{y:.3}")
                }
            }),
            cx,
        ))
        .child(
            div()
                .flex()
                .items_center()
                .gap_2()
                .text_xs()
                .child(div().size(px(13.0)).rounded_sm().bg(rgb(hex(spectrum.rgb))))
                .child(format!("Integrated sRGB · {chromaticity}")),
        )
}

// px 0.5.10 hard-codes dense ticks. Keep its plot and place d3rs axes
// around it with tick counts appropriate to compact cards.
fn clipped_chart(
    chart: Option<impl IntoElement>,
    axis_width: f32,
    [w, h]: [f32; 2],
    cx: &App,
) -> Div {
    div()
        .relative()
        .overflow_hidden()
        .w(px(w))
        .h(px(h))
        .bg(cx.theme().background)
        .child(
            div()
                .absolute()
                .left(px(-axis_width))
                .top_0()
                .children(chart),
        )
}

pub(crate) fn chart_axes(
    (id, [x_help, y_help]): (&str, [&str; 2]),
    plot: impl IntoElement,
    [w, h]: [f32; 2],
    x: (f64, f64),
    y: (f64, f64),
    y_formatter: Option<fn(f64) -> String>,
    cx: &App,
) -> Div {
    let x = LinearScale::new().domain(x.0, x.1).range(0.0, f64::from(w));
    let y = LinearScale::new().domain(y.0, y.1).range(f64::from(h), 0.0);
    let mut left = AxisConfig::left().with_ticks(3).with_label_font_size(9.0);
    if let Some(format) = y_formatter {
        left = left.with_formatter(format);
    }
    let axes = ChartAxes::new(cx);
    let bottom = AxisConfig::bottom().with_ticks(5).with_label_font_size(9.0);
    div()
        .flex()
        .pt_1()
        .child(style::hint(
            SharedString::from(format!("{id}-axis-y")),
            y_help.to_owned(),
            render_axis(&y, &left, h, &axes),
        ))
        .child(div().flex().flex_col().child(plot).child(style::hint(
            SharedString::from(format!("{id}-axis-x")),
            x_help.to_owned(),
            render_axis(&x, &bottom, w, &axes),
        )))
}

fn stroke(window: &mut Window, points: &[Point<Pixels>], color: Rgba, width: f32) {
    if let Some((first, rest)) = points.split_first() {
        let mut path = PathBuilder::stroke(px(width));
        path.move_to(*first);
        for &p in rest {
            path.line_to(p);
        }
        if let Ok(path) = path.build() {
            window.paint_path(path, color);
        }
    }
}

fn chromaticity_card(result: &ColourAnalysis, colors: Arc<[[f64; 3]]>, cx: &App) -> Div {
    let white = result.map.summary.reference_uv_prime;
    let jnd = result.map.summary.jnd_delta_uv_prime;
    let cells: Arc<[_]> = result.map.uv_prime.clone().into();
    let inset = chromaticity_inset(white, jnd, cells.clone(), colors.clone(), cx);
    let locus = spectral_locus();
    let x = LinearScale::new().domain(0.0, 0.65).range(0.0, 130.0);
    let y = LinearScale::new().domain(0.0, 0.65).range(130.0, 0.0);
    let ticks = [0.0, 0.2, 0.4, 0.6];
    let axes = ChartAxes::new(cx);
    let chart_colors = *cx.theme().deref();
    let x_axis = render_axis(
        &x,
        &AxisConfig::bottom()
            .with_tick_values(ticks.to_vec())
            .with_label_font_size(9.0),
        130.0,
        &axes,
    );
    let y_axis = render_axis(
        &y,
        &AxisConfig::left()
            .with_tick_values(ticks.to_vec())
            .with_label_font_size(9.0),
        130.0,
        &axes,
    );
    let canvas = canvas(
        |_, _, _| {},
        move |bounds, (), window, _| {
            let at = |(u, v)| bounds.origin + point(px(x.scale(u) as f32), px(y.scale(v) as f32));
            for tick in ticks {
                stroke(
                    window,
                    &[at((0.0, tick)), at((0.65, tick))],
                    chart_colors.border.into(),
                    1.0,
                );
                stroke(
                    window,
                    &[at((tick, 0.0)), at((tick, 0.65))],
                    chart_colors.border.into(),
                    1.0,
                );
            }
            stroke(
                window,
                &locus.iter().copied().map(at).collect::<Vec<_>>(),
                chart_colors.foreground.into(),
                1.5,
            );
            stroke(
                window,
                &srgb_triangle().map(at),
                chart_colors.chart_2.into(),
                1.2,
            );
            paint_chromaticity(window, &cells, &colors, at, white, (jnd, 0.5), chart_colors);
        },
    )
    .size(px(130.0));
    card("CIE 1976 u′v′", 490.0, cx)
        .child(
            div()
                .flex()
                .items_start()
                .justify_between()
                .gap_2()
                .child(div().text_xs().child("v′"))
                .child(
                    div()
                        .flex()
                        .child(style::hint(
                            "cie-y-axis",
                            "CIE v′ chromaticity, unitless",
                            y_axis,
                        ))
                        .child(div().flex().flex_col().child(canvas).child(style::hint(
                            "cie-x-axis",
                            "CIE u′ chromaticity, unitless",
                            x_axis,
                        ))),
                )
                .child(inset),
        )
        .child(
            div()
                .flex()
                .justify_between()
                .gap_2()
                .text_xs()
                .child("u′ · spectral locus")
                .child(
                    div()
                        .text_color(chart_colors.chart_2)
                        .child("sRGB triangle"),
                )
                .child(
                    div()
                        .text_color(chart_colors.chart_3)
                        .child("White + JND circle"),
                )
                .child(style::hint(
                    "cie-cells-help",
                    "Each marker represents one lit detector cell",
                    div().child("Eyebox cells"),
                )),
        )
}

fn chromaticity_inset(
    white: (f64, f64),
    jnd: f64,
    cells: Arc<[Option<(f64, f64)>]>,
    colors: Arc<[[f64; 3]]>,
    cx: &App,
) -> Div {
    let farthest = cells
        .iter()
        .flatten()
        .map(|&(u, v)| (u - white.0).abs().max((v - white.1).abs()))
        .fold(0.0, f64::max);
    let extent_jnd = (farthest / jnd + 0.25).ceil().clamp(2.0, 8.0);
    let span = extent_jnd * jnd;
    let plot = 130.0;
    let x = LinearScale::new()
        .domain(white.0 - span, white.0 + span)
        .range(0.0, plot);
    let y = LinearScale::new()
        .domain(white.1 - span, white.1 + span)
        .range(plot, 0.0);
    let chart_colors = *cx.theme().deref();
    let inset = canvas(
        |_, _, _| {},
        move |bounds, (), window, _| {
            let at = |(u, v)| bounds.origin + point(px(x.scale(u) as f32), px(y.scale(v) as f32));
            stroke(
                window,
                &[at((white.0 - span, white.1)), at((white.0 + span, white.1))],
                chart_colors.border.into(),
                1.0,
            );
            stroke(
                window,
                &[at((white.0, white.1 - span)), at((white.0, white.1 + span))],
                chart_colors.border.into(),
                1.0,
            );
            paint_chromaticity(window, &cells, &colors, at, white, (jnd, 3.0), chart_colors);
        },
    )
    .size(px(plot as f32));
    div()
        .flex()
        .flex_col()
        .items_center()
        .text_xs()
        .gap_1()
        .child(
            div()
                .overflow_hidden()
                .bg(cx.theme().background)
                .border_1()
                .border_color(chart_colors.border)
                .child(inset),
        )
        .child(format!("White inset · ±{extent_jnd:.0} JND"))
}

fn paint_chromaticity(
    window: &mut Window,
    cells: &[Option<(f64, f64)>],
    colors: &[[f64; 3]],
    at: impl Fn((f64, f64)) -> Point<Pixels>,
    white: (f64, f64),
    (jnd, marker_size): (f64, f32),
    chart_colors: gpui_component::theme::ThemeColor,
) {
    for (cell, &color) in cells.iter().zip(colors) {
        if let Some(uv) = cell {
            let p = at(*uv);
            window.paint_quad(quad(
                Bounds::new(p - point(px(2.0), px(2.0)), size(px(4.0), px(4.0))),
                px(2.0),
                rgb(hex(color)),
                px(0.65),
                chart_colors.muted_foreground,
                BorderStyle::Solid,
            ));
        }
    }
    let circle: Vec<_> = (0..=48)
        .map(|i| {
            let angle = std::f64::consts::TAU * f64::from(i) / 48.0;
            at((white.0 + jnd * angle.cos(), white.1 + jnd * angle.sin()))
        })
        .collect();
    stroke(window, &circle, chart_colors.chart_3.into(), 1.25);
    let p = at(white);
    stroke(
        window,
        &[
            p - point(px(marker_size), px(0.0)),
            p + point(px(marker_size), px(0.0)),
        ],
        chart_colors.chart_3.into(),
        1.25,
    );
    stroke(
        window,
        &[
            p - point(px(0.0), px(marker_size)),
            p + point(px(0.0), px(marker_size)),
        ],
        chart_colors.chart_3.into(),
        1.25,
    );
}

struct ChartAxes(Rgba);

impl ChartAxes {
    fn new(cx: &App) -> Self {
        Self(cx.theme().muted_foreground.into())
    }
}

impl AxisTheme for ChartAxes {
    fn axis_line_color(&self) -> Rgba {
        self.0
    }
    fn axis_label_color(&self) -> Rgba {
        self.0
    }
}

fn summary_card(report: &ColourAnalysis, cx: &App) -> Div {
    let m = &report.map.summary;
    let c = report.map.summary_uncertainty;
    let rows = [
        (
            "Max Δu′v′",
            m.max_delta_uv_prime,
            c.map(|c| c.max_delta_uv_prime),
            false,
        ),
        (
            "Mean Δu′v′",
            m.mean_delta_uv_prime,
            c.map(|c| c.mean_delta_uv_prime),
            false,
        ),
        (
            "p95 Δu′v′",
            m.p95_delta_uv_prime,
            c.map(|c| c.p95_delta_uv_prime),
            false,
        ),
        (
            "Under JND",
            m.fraction_under_jnd_uv_prime,
            c.map(|c| c.fraction_under_jnd_uv_prime),
            true,
        ),
        (
            "Min L · rel. Y",
            m.min_luminance,
            c.map(|c| c.min_luminance),
            false,
        ),
        (
            "Max L · rel. Y",
            m.max_luminance,
            c.map(|c| c.max_luminance),
            false,
        ),
    ];
    card("Eyebox summary · 95% confidence intervals", 1236.0, cx)
        .max_w_full()
        .child(
            div()
                .flex()
                .flex_wrap()
                .gap_2()
                .children(rows.into_iter().map(|(name, value, ci, percent)| {
                    let display = |x: f64| {
                        if percent {
                            format!("{:.1}%", x * 100.0)
                        } else {
                            numeric(x)
                        }
                    };
                    div()
                        .min_w(px(174.0))
                        .flex_1()
                        .p_2()
                        .rounded_sm()
                        .bg(cx.theme().muted)
                        .flex()
                        .flex_col()
                        .text_xs()
                        .child(div().text_color(cx.theme().muted_foreground).child(name))
                        .child(div().text_sm().child(display(value)))
                        .child(ci.map_or_else(
                            || "CI unavailable".into(),
                            |ci| format!("[{}, {}]", display(ci.lower_95), display(ci.upper_95)),
                        ))
                })),
        )
}
