//! Taffeta desktop optical viewer.

mod optics;
mod ray_ui;
mod viewport;

use std::sync::Arc;

use gpui_kit::*;
use ray_ui::RayControls;
use taffeta_view::presets;
use taffeta_view::{Camera, Pick, Ray, RaySet, Vec2, Vec3, ViewScene};
use viewport::{Offscreen, RenderOptions, Viewport};

struct Viewer {
    camera: Camera,
    scene: ViewScene,
    wavelength_nm: f64,
    viewport: Box<dyn Viewport>,
    image: Option<Arc<RenderImage>>,
    rendered: Option<(Camera, [u32; 2], RenderOptions)>,
    options: RenderOptions,
    error: Option<String>,
    focus: FocusHandle,
    pointer: Option<Point<Pixels>>,
    press: Option<Point<Pixels>>,
    hovered: Option<(usize, usize)>,
    ray_controls: RayControls,
}

impl Viewer {
    fn new(
        mut viewport: impl Viewport + 'static,
        scene: ViewScene,
        wavelength_nm: f64,
        rays: RaySet,
        window: &Window,
        cx: &mut Context<Self>,
    ) -> Self {
        viewport.set_scene(&scene);
        let camera = Camera {
            yaw: 1.0,
            pitch: 0.4,
            ..Default::default()
        };
        let mut viewer = Self {
            camera,
            scene,
            wavelength_nm,
            viewport: Box::new(viewport),
            image: None,
            rendered: None,
            options: RenderOptions::default(),
            error: None,
            focus: cx.focus_handle(),
            pointer: None,
            press: None,
            hovered: None,
            ray_controls: RayControls::new(rays, wavelength_nm, cx),
        };
        viewer.refresh_rays();
        viewer.fit(window.viewport_size());
        viewer
    }

    fn refresh_image(&mut self, window: &mut Window) {
        let extent = window.viewport_size();
        let scaled = |value| (f32::from(value) * window.scale_factor()).round().max(1.0) as u32;
        let size = [scaled(extent.width), scaled(extent.height)];
        let key = (self.camera.clone(), size, self.options);
        if self.rendered.as_ref() == Some(&key) {
            return;
        }
        self.rendered = Some(key);
        match self.viewport.render(&self.camera, size, self.options) {
            Ok(pixels) => {
                if let Some(buffer) = image::RgbaImage::from_raw(size[0], size[1], pixels) {
                    let frame = Arc::new(RenderImage::new([image::Frame::new(buffer)]));
                    if let Some(previous) = self.image.replace(frame) {
                        let _ = window.drop_image(previous);
                    }
                    self.error = None;
                }
            }
            Err(error) => {
                eprintln!("Viewport: {error}");
                self.error = Some(error.to_string());
            }
        }
    }

    fn fit(&mut self, size: Size<Pixels>) {
        let (center, radius) = self.scene.bounds().unwrap_or((Vec3::zeros(), 15.0));
        let width = f64::from(f32::from(size.width)).max(1.0);
        let height = f64::from(f32::from(size.height)).max(1.0);
        self.camera.fit(center, radius, width / height);
    }

    fn pick(&self, point: Point<Pixels>, size: Size<Pixels>) -> Option<Pick> {
        let width = f64::from(f32::from(size.width));
        let height = f64::from(f32::from(size.height));
        if width <= 0.0 || height <= 0.0 {
            return None;
        }
        let x = f64::from(f32::from(point.x));
        let y = f64::from(f32::from(point.y));
        let ndc = Vec2::new(2.0 * x / width - 1.0, 1.0 - 2.0 * y / height);
        let (origin, direction) = self.camera.screen_ray(ndc, width / height);
        let ray = Ray::new(origin, direction, self.wavelength_nm, 1.0).ok()?;
        self.scene.pick(&ray, self.options.section).ok().flatten()
    }

    fn move_pointer(&mut self, event: &MouseMoveEvent, size: Size<Pixels>, cx: &mut Context<Self>) {
        let previous = self.pointer.replace(event.position);
        if let Some(press) = self.press {
            let delta = event.position - press;
            if f32::from(delta.x).hypot(f32::from(delta.y)) > 3.0 {
                self.press = None;
            }
        }
        if let (Some(previous), Some(button)) = (previous, event.pressed_button) {
            let delta = event.position - previous;
            let dx = f64::from(f32::from(delta.x));
            let dy = f64::from(f32::from(delta.y));
            match button {
                MouseButton::Left => self.camera.orbit(-dx * 0.008, dy * 0.008),
                MouseButton::Right | MouseButton::Middle => self.camera.pan(
                    Vec2::new(dx, dy),
                    f64::from(f32::from(size.height)).max(1.0),
                ),
                _ => return,
            }
            self.hovered = None;
            cx.notify();
        } else {
            let hit = self
                .pick(event.position, size)
                .map(|hit| (hit.element, hit.surface));
            if self.hovered != hit {
                self.hovered = hit;
                cx.notify();
            }
        }
    }

    fn toggle_section(&mut self) {
        self.options.section = self
            .options
            .section
            .is_none()
            .then(|| self.scene.section_plane());
    }
}

impl Render for Viewer {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        self.refresh_image(window);
        div()
            .id("viewport")
            .size_full()
            .relative()
            .track_focus(&self.focus)
            .on_any_mouse_down(cx.listener(|viewer, event: &MouseDownEvent, window, cx| {
                viewer.pointer = Some(event.position);
                viewer.press = (event.button == MouseButton::Left).then_some(event.position);
                viewer.focus.focus(window, cx);
            }))
            .on_mouse_up(
                MouseButton::Left,
                cx.listener(|viewer, event: &MouseUpEvent, window, cx| {
                    if viewer.press.take().is_some() {
                        viewer.options.selected = viewer
                            .pick(event.position, window.viewport_size())
                            .map(|hit| hit.element);
                        cx.notify();
                    }
                }),
            )
            .on_mouse_move(cx.listener(|viewer, event: &MouseMoveEvent, window, cx| {
                viewer.move_pointer(event, window.viewport_size(), cx);
            }))
            .on_hover(cx.listener(|viewer, hovered: &bool, _, cx| {
                if !hovered && viewer.hovered.take().is_some() {
                    cx.notify();
                }
            }))
            .on_scroll(cx.listener(|viewer, event: &ScrollEvent, _, cx| {
                let steps = match event.delta {
                    ScrollDelta::Pixels(delta) => f32::from(delta.y) * 0.005,
                    ScrollDelta::Lines(delta) => delta.y * 0.12,
                };
                viewer.camera.zoom(f64::from(steps));
                cx.notify();
            }))
            .on_key_down(cx.listener(|viewer, event: &KeyDownEvent, window, cx| {
                match event.keystroke.key.as_str() {
                    "f" => viewer.fit(window.viewport_size()),
                    "s" => viewer.toggle_section(),
                    "r" => {
                        viewer.ray_controls.visible = !viewer.ray_controls.visible;
                        viewer.refresh_rays();
                    }
                    _ => return,
                }
                cx.notify();
            }))
            .children(
                self.image
                    .as_ref()
                    .map(|frame| img(frame.clone()).size_full()),
            )
            .children(self.hovered.map(|(element, face)| {
                let element = &self.scene.elements[element];
                let name = &element.surfaces[face].name;
                let label = if element.name == *name {
                    name.clone()
                } else {
                    format!("{} · {name}", element.name)
                };
                div()
                    .absolute()
                    .top_4()
                    .left_4()
                    .rounded_sm()
                    .bg(rgb(0x151d27))
                    .text_color(rgb(0xeeeeee))
                    .px_3()
                    .py_2()
                    .child(label)
            }))
            .children(self.error.as_ref().map(|error| {
                div()
                    .absolute()
                    .top_4()
                    .left_4()
                    .text_color(rgb(0xeeeeee))
                    .child(error.clone())
            }))
            .child(
                div()
                    .absolute()
                    .bottom_4()
                    .left_4()
                    .child(self.ray_panel(cx)),
            )
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let name = match args.as_slice() {
        [] => "cooke",
        [flag, name] if flag == "--preset" => name,
        _ => return Err("Usage: taffeta-viewer [--preset cooke|cascade|facets]".into()),
    };
    let prescription = match name {
        "cooke" => presets::cooke()?,
        "cascade" => presets::cascade()?,
        "facets" => presets::facets()?,
        _ => return Err(format!("Unknown preset {name}").into()),
    };
    let scene = prescription.view()?;
    let wavelength = prescription.wavelength_nm();
    let rays = prescription.trace_rays()?;
    let title = format!("Taffeta Viewer · {name}");
    let viewport = pollster::block_on(Offscreen::new())?;
    application().with_assets(assets::Assets).run(move |cx| {
        gpui_kit::init(cx);
        let bounds = Bounds::centered(None, size(px(1100.0), px(720.0)), cx);
        let options = WindowOptions {
            window_bounds: Some(WindowBounds::Windowed(bounds)),
            titlebar: Some(TitlebarOptions {
                title: Some(title.into()),
                ..Default::default()
            }),
            ..Default::default()
        };
        gpui_kit::open_window(options, cx, move |window, cx| {
            cx.new(|cx| {
                let viewer = Viewer::new(viewport, scene, wavelength, rays, window, cx);
                viewer.focus.focus(window, cx);
                viewer
            })
        })
        .detach_and_log_err(cx);
        cx.activate(true);
    });
    Ok(())
}
