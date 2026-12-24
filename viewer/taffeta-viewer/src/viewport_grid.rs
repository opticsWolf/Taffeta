use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::button::{Button, ButtonVariants};
use gpui_component::menu::{DropdownMenu, PopupMenuItem};
use gpui_component::{ActiveTheme, Icon, IconName, Sizable};
use taffeta_view::{Camera, CameraView, Pick, Picking, Ray, Vec2, Vec3};

use crate::{Viewer, style, viewport::RenderOptions};

const VIEWS: [CameraView; 4] = [
    CameraView::Perspective,
    CameraView::Top,
    CameraView::Side,
    CameraView::Front,
];

fn label(view: CameraView) -> &'static str {
    match view {
        CameraView::Perspective => "Perspective",
        CameraView::Top => "Top · XY",
        CameraView::Side => "Side · XZ",
        CameraView::Front => "Front · YZ",
    }
}

pub(crate) struct ViewCell {
    pub(crate) camera: Camera,
    bounds: Bounds<Pixels>,
    pub(crate) image: Option<std::sync::Arc<RenderImage>>,
    pub(crate) rendered: Option<(Camera, [u32; 2], RenderOptions)>,
    needs_fit: bool,
    pointer: Option<Point<Pixels>>,
    press: Option<Point<Pixels>>,
    hovered: Option<(usize, usize)>,
    gizmo_drag: Option<GizmoDrag>,
    gizmo_dragged: bool,
}

struct GizmoDrag {
    start: Point<Pixels>,
    last: Point<Pixels>,
}

const GIZMO_SIZE: f32 = 76.0;
const GIZMO_CENTER: f32 = GIZMO_SIZE / 2.0;
const GIZMO_ARM: f32 = 23.0;

impl ViewCell {
    pub(crate) fn defaults() -> [Self; 4] {
        VIEWS.map(|kind| Self {
            camera: Camera {
                kind,
                yaw: -1.0,
                pitch: 0.4,
                ..Camera::default()
            },
            bounds: Bounds::default(),
            image: None,
            rendered: None,
            needs_fit: true,
            pointer: None,
            press: None,
            hovered: None,
            gizmo_drag: None,
            gizmo_dragged: false,
        })
    }

    fn dimensions(&self) -> [f64; 2] {
        [self.bounds.size.width, self.bounds.size.height].map(|size| f64::from(f32::from(size)))
    }
}

#[derive(Default)]
pub(crate) struct Bench {
    count: usize,
    timings: Vec<f64>,
    first: Option<f64>,
}

impl Bench {
    fn record(&mut self, ms: f64) -> Option<f64> {
        self.count += 1;
        if self.count > 5 {
            self.timings.push(ms);
        }
        if self.timings.len() != 21 {
            return None;
        }
        self.timings.sort_by(f64::total_cmp);
        let median = self.timings[10];
        self.count = 0;
        self.timings.clear();
        Some(median)
    }
}

impl Viewer {
    pub(crate) fn invalidate_views(&mut self) {
        for cell in &mut self.cells {
            cell.rendered = None;
        }
    }

    pub(crate) fn clear_view_hover(&mut self) {
        for cell in &mut self.cells {
            cell.hovered = None;
        }
    }

    pub(crate) fn fit_all(&mut self) {
        for cell in &mut self.cells {
            cell.needs_fit = true;
            cell.hovered = None;
        }
    }

    pub(crate) fn refresh_cells(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        self.options.background = style::linear_rgb(cx.theme().background);
        self.options.grid = style::linear_rgb(cx.theme().border);
        let (centre, radius) = self.scene.bounds().unwrap_or((Vec3::zeros(), 15.0));
        let start = std::time::Instant::now();
        let mut updated = 0;
        for (index, cell) in self.cells.iter_mut().enumerate() {
            if self.maximized.is_some_and(|active| active != index) {
                continue;
            }
            let [w, h] = cell.dimensions();
            if w <= 0.0 || h <= 0.0 {
                continue;
            }
            if cell.needs_fit {
                if cell.camera.kind == CameraView::Perspective {
                    cell.camera.fit(centre, radius, w / h);
                } else {
                    cell.camera.fit_orthographic(
                        self.scene
                            .elements
                            .iter()
                            .flat_map(|part| part.mesh.vertices.iter().map(|v| v.position)),
                        w / h,
                    );
                }
                cell.needs_fit = false;
            }
            let size = [w, h]
                .map(|side| (side * f64::from(window.scale_factor())).round().max(1.0) as u32);
            let key = (cell.camera.clone(), size, self.options);
            if self.bench.is_none() && cell.rendered.as_ref() == Some(&key) {
                continue;
            }
            cell.rendered = Some(key);
            match self.viewport.render(&cell.camera, size, self.options) {
                Ok(pixels) => {
                    if let Some(buffer) = image::RgbaImage::from_raw(size[0], size[1], pixels) {
                        let frame =
                            std::sync::Arc::new(RenderImage::new([image::Frame::new(buffer)]));
                        if let Some(old) = cell.image.replace(frame) {
                            let _ = window.drop_image(old);
                        }
                    }
                    updated += 1;
                }
                Err(error) => {
                    self.message = Some(format!("Viewport: {error}"));
                    if let Some(old) = cell.image.take() {
                        let _ = window.drop_image(old);
                    }
                }
            }
        }
        if updated == 0 {
            return;
        }
        self.frame_ms = start.elapsed().as_secs_f64() * 1_000.0;
        if let Some(bench) = &mut self.bench {
            if let Some(median) = bench.record(self.frame_ms) {
                if let Some(first) = bench.first {
                    println!(
                        "Four cells: {first:.2} ms; one cell: {median:.2} ms (21 frames each)"
                    );
                    window.defer(cx, |_, cx| cx.quit());
                    self.bench = None;
                    return;
                }
                bench.first = Some(median);
                self.maximized = Some(0);
            }
            window.on_next_frame(|window, _| window.refresh());
            window.request_animation_frame();
        }
        if !self.window_capture
            && !self.colour.open
            && !self.sources.open
            && !self.hero.open
            && let Some(path) = self.capture_at_start.take()
        {
            match self.save_screenshot(&path) {
                Ok(()) => println!("Saved {}", path.display()),
                Err(error) => {
                    eprintln!("Screenshot: {error}");
                    std::process::exit(1);
                }
            }
            window.defer(cx, |_, cx| cx.quit());
        }
    }

    fn toggle_cell(&mut self, index: usize, cx: &mut Context<Self>) {
        self.maximized = (self.maximized != Some(index)).then_some(index);
        self.active_cell = index;
        cx.notify();
    }

    fn pick_cell(&self, index: usize, point: Point<Pixels>) -> Option<Pick> {
        let cell = &self.cells[index];
        let [w, h] = cell.dimensions();
        if w <= 0.0 || h <= 0.0 {
            return None;
        }
        let point = point - cell.bounds.origin;
        let [x, y] = [point.x, point.y].map(|coord| f64::from(f32::from(coord)));
        let (origin, direction) = cell
            .camera
            .screen_ray(Vec2::new(2.0 * x / w - 1.0, 1.0 - 2.0 * y / h), w / h);
        let ray = Ray::new(origin, direction, self.wavelength_nm, 1.0).ok()?;
        self.scene.pick(&ray, self.options.section).ok().flatten()
    }

    fn move_pointer(&mut self, index: usize, event: &MouseMoveEvent, cx: &mut Context<Self>) {
        let cell = &mut self.cells[index];
        let previous = cell.pointer.replace(event.position);
        if let Some(press) = cell.press {
            let delta = event.position - press;
            if f32::from(delta.x).hypot(f32::from(delta.y)) > 3.0 {
                cell.press = None;
            }
        }
        if let (Some(previous), Some(button)) = (previous, event.pressed_button) {
            let delta = event.position - previous;
            let [dx, dy] = [delta.x, delta.y].map(|coord| f64::from(f32::from(coord)));
            let height = cell.dimensions()[1].max(1.0);
            match button {
                MouseButton::Left if cell.camera.kind == CameraView::Perspective => {
                    cell.camera.orbit(-dx * 0.008, dy * 0.008)
                }
                MouseButton::Left | MouseButton::Right | MouseButton::Middle => {
                    cell.camera.pan(Vec2::new(dx, dy), height)
                }
                _ => return,
            }
            cell.hovered = None;
            cx.notify();
        } else {
            let hit = self
                .pick_cell(index, event.position)
                .map(|hit| (hit.element, hit.surface));
            if self.cells[index].hovered != hit {
                self.cells[index].hovered = hit;
                cx.notify();
            }
        }
    }

    pub(crate) fn viewport_grid(&self, cx: &mut Context<Self>) -> Stateful<Div> {
        div()
            .id("viewport-grid")
            .track_focus(&self.focus)
            .size_full()
            .flex()
            .flex_col()
            .gap(px(1.0))
            .bg(cx.theme().border)
            .on_key_down(cx.listener(|viewer, event: &KeyDownEvent, _, cx| {
                match event.keystroke.key.as_str() {
                    "f" => viewer.fit_all(),
                    "s" => viewer.toggle_section(),
                    "r" => {
                        viewer.ray_controls.visible = !viewer.ray_controls.visible;
                        viewer.refresh_rays();
                    }
                    _ => return,
                }
                cx.notify();
            }))
            .when_some(self.maximized, |grid, index| {
                grid.child(self.view_cell(index, cx))
            })
            .when(self.maximized.is_none(), |grid| {
                grid.children([[0, 1], [2, 3]].map(|row| {
                    div()
                        .flex()
                        .flex_1()
                        .min_h_0()
                        .gap(px(1.0))
                        .children(row.map(|index| self.view_cell(index, cx)))
                }))
            })
    }

    fn orientation_control(&self, index: usize, cx: &mut Context<Self>) -> Stateful<Div> {
        let camera = &self.cells[index].camera;
        let view = camera.view();
        let theme = cx.theme();
        let axes = [
            ("X", CameraView::Front, Vec3::x(), theme.danger),
            ("Y", CameraView::Side, Vec3::y(), theme.success),
            ("Z", CameraView::Top, Vec3::z(), theme.primary),
        ];
        let mut ends = Vec::with_capacity(6);
        for (axis, (label, kind, direction, mut colour)) in axes.into_iter().enumerate() {
            colour.l = if theme.is_dark() { 0.64 } else { 0.38 };
            for reversed in [true, false] {
                let direction = if reversed { -direction } else { direction };
                let projected = view.fixed_view::<3, 3>(0, 0) * direction;
                let offset = point(
                    px(GIZMO_ARM * projected.x as f32),
                    px(-GIZMO_ARM * projected.y as f32),
                );
                ends.push((
                    axis * 2 + usize::from(reversed),
                    label,
                    kind,
                    reversed,
                    colour,
                    offset,
                    projected.z,
                ));
            }
        }
        ends.sort_by(|a, b| a.6.total_cmp(&b.6));
        let spokes: Vec<_> = ends
            .iter()
            .map(|&(_, _, _, reversed, colour, offset, _)| {
                (
                    offset,
                    if reversed {
                        colour.opacity(0.52)
                    } else {
                        colour
                    },
                )
            })
            .collect();
        let lines = canvas(
            |_, _, _| {},
            move |bounds, (), window, _| {
                let centre = bounds.center();
                for &(offset, colour) in &spokes {
                    let mut path = PathBuilder::stroke(px(1.7));
                    path.move_to(centre);
                    path.line_to(centre + offset);
                    if let Ok(path) = path.build() {
                        window.paint_path(path, colour);
                    }
                }
            },
        )
        .absolute()
        .size_full();
        div()
            .id(("orientation", index))
            .absolute()
            .top_2()
            .right_2()
            .size(px(GIZMO_SIZE))
            .rounded_full()
            .border_1()
            .border_color(theme.border)
            .bg(theme.popover.opacity(0.88))
            .occlude()
            .on_mouse_down(
                MouseButton::Left,
                cx.listener(move |viewer, event: &MouseDownEvent, window, _| {
                    viewer.active_cell = index;
                    viewer.focus.focus(window);
                    let cell = &mut viewer.cells[index];
                    cell.gizmo_dragged = false;
                    cell.gizmo_drag = Some(GizmoDrag {
                        start: event.position,
                        last: event.position,
                    });
                }),
            )
            .on_mouse_move(cx.listener(move |viewer, event: &MouseMoveEvent, _, cx| {
                let cell = &mut viewer.cells[index];
                if event.pressed_button == Some(MouseButton::Left)
                    && let Some(drag) = &mut cell.gizmo_drag
                {
                    let travel = event.position - drag.start;
                    if cell.gizmo_dragged || f32::from(travel.x).hypot(f32::from(travel.y)) > 3.0 {
                        let delta = event.position - drag.last;
                        cell.gizmo_dragged = true;
                        drag.last = event.position;
                        cell.camera.enter_orbit();
                        cell.camera.orbit(
                            -0.02 * f64::from(f32::from(delta.x)),
                            0.02 * f64::from(f32::from(delta.y)),
                        );
                        cx.notify();
                    }
                }
            }))
            .on_mouse_up(
                MouseButton::Left,
                cx.listener(move |viewer, _, _, _| {
                    viewer.cells[index].gizmo_drag = None;
                }),
            )
            .on_hover(cx.listener(move |viewer, inside: &bool, _, _| {
                if !inside {
                    viewer.cells[index].gizmo_drag = None;
                }
            }))
            .child(lines)
            .children(
                ends.into_iter()
                    .map(|(id, label, kind, reversed, colour, offset, depth)| {
                        let facing = depth > 0.99;
                        let size = if facing {
                            20.0
                        } else if reversed {
                            12.0
                        } else {
                            17.0
                        };
                        let sign = if reversed { "−" } else { "+" };
                        let help = format!(
                            "View from {sign}{label}. Click the facing axis again to flip."
                        );
                        div()
                            .id(("axis", id))
                            .absolute()
                            .left(px(GIZMO_CENTER - size / 2.0) + offset.x)
                            .top(px(GIZMO_CENTER - size / 2.0) + offset.y)
                            .size(px(size))
                            .rounded_full()
                            .border_1()
                            .border_color(colour)
                            .bg(if reversed { theme.popover } else { colour })
                            .text_color(if reversed { colour } else { theme.background })
                            .text_size(px(10.0))
                            .font_weight(FontWeight::BOLD)
                            .flex()
                            .items_center()
                            .justify_center()
                            .cursor_pointer()
                            .hover(|axis| axis.border_color(theme.foreground))
                            .tooltip(move |window, cx| {
                                gpui_component::tooltip::Tooltip::new(help.clone())
                                    .build(window, cx)
                            })
                            .on_click(cx.listener(move |viewer, _, _, cx| {
                                let cell = &mut viewer.cells[index];
                                if cell.gizmo_dragged {
                                    return;
                                }
                                let camera = &mut cell.camera;
                                camera.reversed =
                                    if camera.kind == kind && camera.reversed == reversed {
                                        !reversed
                                    } else {
                                        reversed
                                    };
                                camera.kind = kind;
                                cell.hovered = None;
                                cx.notify();
                            }))
                            .children(if reversed {
                                facing.then(|| format!("−{label}"))
                            } else {
                                Some(label.to_owned())
                            })
                    }),
            )
            .child(
                div().absolute().top_0().left_0().child(
                    Button::new("reset-orientation")
                        .xsmall()
                        .ghost()
                        .icon(Icon::default().path(style::HOME_ICON))
                        .tooltip("Reset this viewport to its starting orientation and fit")
                        .on_click(cx.listener(move |viewer, _, _, cx| {
                            viewer.cells[index].camera.kind = VIEWS[index];
                            viewer.cells[index].camera.reversed = false;
                            viewer.cells[index].camera.yaw = -1.0;
                            viewer.cells[index].camera.pitch = 0.4;
                            viewer.cells[index].needs_fit = true;
                            cx.notify();
                        })),
                ),
            )
    }

    fn view_cell(&self, index: usize, cx: &mut Context<Self>) -> Div {
        let cell = &self.cells[index];
        let entity = cx.entity().downgrade();
        let view_picker = Button::new(("view-kind", index))
            .small()
            .ghost()
            .label(if cell.camera.reversed {
                format!("{} · reverse", label(cell.camera.kind))
            } else {
                label(cell.camera.kind).to_owned()
            })
            .dropdown_caret(true)
            .tooltip("Choose the camera projection")
            .dropdown_menu(move |menu, _, _| {
                VIEWS.into_iter().fold(menu, |menu, kind| {
                    let entity = entity.clone();
                    menu.item(PopupMenuItem::new(label(kind)).on_click(move |_, _, cx| {
                        let _ = entity.update(cx, |viewer, cx| {
                            let cell = &mut viewer.cells[index];
                            cell.camera.kind = kind;
                            cell.camera.reversed = false;
                            cell.needs_fit = true;
                            cell.hovered = None;
                            cx.notify();
                        });
                    }))
                })
            });
        let header = div()
            .id(("view-header", index))
            .flex()
            .items_center()
            .justify_between()
            .flex_none()
            .px_1()
            .border_b_1()
            .border_color(cx.theme().border)
            .bg(cx.theme().sidebar)
            .on_click(cx.listener(move |viewer, event: &ClickEvent, _, cx| {
                if event.click_count() == 2 {
                    viewer.toggle_cell(index, cx);
                }
            }))
            .child(view_picker)
            .child(
                div()
                    .flex()
                    .gap_1()
                    .child(
                        Button::new(("fit-cell", index))
                            .xsmall()
                            .ghost()
                            .icon(IconName::Frame)
                            .tooltip("Fit this view to the optics")
                            .on_click(cx.listener(move |viewer, _, _, cx| {
                                cx.stop_propagation();
                                viewer.cells[index].needs_fit = true;
                                cx.notify();
                            })),
                    )
                    .child(
                        Button::new(("maximize", index))
                            .small()
                            .ghost()
                            .icon(if self.maximized.is_some() {
                                IconName::Minimize
                            } else {
                                IconName::Maximize
                            })
                            .tooltip(if self.maximized.is_some() {
                                "Restore four viewports"
                            } else {
                                "Maximize this viewport"
                            })
                            .on_click(cx.listener(move |viewer, _, _, cx| {
                                cx.stop_propagation();
                                viewer.toggle_cell(index, cx);
                            })),
                    ),
            );
        let entity = cx.entity().downgrade();
        let last = cell.bounds;
        let measure = canvas(
            move |bounds, window, cx| {
                if bounds != last {
                    window.defer(cx, move |_, cx| {
                        let _ = entity.update(cx, |viewer, cx| {
                            viewer.cells[index].bounds = bounds;
                            cx.notify();
                        });
                    });
                }
            },
            |_, (), _, _| {},
        )
        .absolute()
        .size_full();
        let surface = div()
            .id(("view-surface", index))
            .absolute()
            .top_0()
            .left_0()
            .size_full()
            .on_any_mouse_down(
                cx.listener(move |viewer, event: &MouseDownEvent, window, _| {
                    let cell = &mut viewer.cells[index];
                    cell.pointer = Some(event.position);
                    cell.press = (event.button == MouseButton::Left).then_some(event.position);
                    viewer.active_cell = index;
                    viewer.focus.focus(window);
                }),
            )
            .on_mouse_up(
                MouseButton::Left,
                cx.listener(move |viewer, event: &MouseUpEvent, _, cx| {
                    if viewer.cells[index].press.take().is_some() {
                        viewer.select_pick(viewer.pick_cell(index, event.position), cx);
                        cx.notify();
                    }
                }),
            )
            .on_mouse_move(cx.listener(move |viewer, event: &MouseMoveEvent, _, cx| {
                viewer.move_pointer(index, event, cx)
            }))
            .on_hover(cx.listener(move |viewer, hovered: &bool, _, cx| {
                if !hovered {
                    let cell = &mut viewer.cells[index];
                    cell.pointer = None;
                    cell.press = None;
                    if cell.hovered.take().is_some() {
                        cx.notify();
                    }
                }
            }))
            .on_scroll_wheel(cx.listener(move |viewer, event: &ScrollWheelEvent, _, cx| {
                let steps = match event.delta {
                    ScrollDelta::Pixels(delta) => f32::from(delta.y) * 0.005,
                    ScrollDelta::Lines(delta) => delta.y * 0.12,
                };
                viewer.cells[index].camera.zoom(f64::from(steps));
                cx.notify();
            }))
            .children(
                cell.image
                    .as_ref()
                    .map(|frame| img(frame.clone()).absolute().size_full()),
            );
        let body = div()
            .flex_1()
            .min_h_0()
            .relative()
            .overflow_hidden()
            .bg(cx.theme().background)
            .child(measure)
            .child(surface)
            .child(self.orientation_control(index, cx))
            .children(cell.hovered.map(|(element, face)| {
                let element = &self.scene.elements[element];
                let face = &element.surfaces[face].name;
                let label = if element.name == *face {
                    face.clone()
                } else {
                    format!("{} · {face}", element.name)
                };
                div()
                    .absolute()
                    .top_2()
                    .left_2()
                    .rounded_sm()
                    .bg(cx.theme().popover)
                    .text_color(cx.theme().popover_foreground)
                    .px_2()
                    .py_1()
                    .child(label)
            }));
        div()
            .flex()
            .flex_col()
            .flex_1()
            .min_w_0()
            .min_h_0()
            .child(header)
            .child(body)
    }
}
