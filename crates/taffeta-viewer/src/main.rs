//! Taffeta desktop optical viewer.

mod viewport;

use std::sync::Arc;

use gpui_kit::*;
use taffeta_view::presets;
use taffeta_view::{Camera, Vec2, Vec3};
use viewport::{Offscreen, Viewport};

struct Viewer {
    camera: Camera,
    viewport: Box<dyn Viewport>,
    image: Option<Arc<RenderImage>>,
    rendered: Option<(Camera, [u32; 2])>,
    error: Option<String>,
    focus: FocusHandle,
    pointer: Option<Point<Pixels>>,
}

impl Viewer {
    fn new(viewport: impl Viewport + 'static, cx: &mut Context<Self>) -> Self {
        Self {
            camera: Camera::default(),
            viewport: Box::new(viewport),
            image: None,
            rendered: None,
            error: None,
            focus: cx.focus_handle(),
            pointer: None,
        }
    }

    fn refresh_image(&mut self, window: &mut Window) {
        let extent = window.viewport_size();
        let scaled = |value| (f32::from(value) * window.scale_factor()).round().max(1.0) as u32;
        let size = [scaled(extent.width), scaled(extent.height)];
        let key = (self.camera.clone(), size);
        if self.rendered.as_ref() == Some(&key) {
            return;
        }
        self.rendered = Some(key);
        match self.viewport.render(&self.camera, size) {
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
                viewer.focus.focus(window, cx);
            }))
            .on_mouse_move(cx.listener(|viewer, event: &MouseMoveEvent, window, cx| {
                let previous = viewer.pointer.replace(event.position);
                if let (Some(previous), Some(button)) = (previous, event.pressed_button) {
                    let delta = event.position - previous;
                    let dx = f64::from(f32::from(delta.x));
                    let dy = f64::from(f32::from(delta.y));
                    match button {
                        MouseButton::Left => viewer.camera.orbit(-dx * 0.008, dy * 0.008),
                        MouseButton::Right | MouseButton::Middle => viewer.camera.pan(
                            Vec2::new(dx, dy),
                            f64::from(f32::from(window.viewport_size().height)).max(1.0),
                        ),
                        _ => return,
                    }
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
                if event.keystroke.key.eq_ignore_ascii_case("f") {
                    let size = window.viewport_size();
                    let aspect =
                        f64::from(f32::from(size.width).max(1.0) / f32::from(size.height).max(1.0));
                    viewer.camera.fit(Vec3::zeros(), 15.0, aspect);
                    cx.notify();
                }
            }))
            .children(
                self.image
                    .as_ref()
                    .map(|frame| img(frame.clone()).size_full()),
            )
            .children(self.error.as_ref().map(|error| {
                div()
                    .absolute()
                    .top_4()
                    .left_4()
                    .text_color(rgb(0xeeeeee))
                    .child(error.clone())
            }))
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let title = match args.as_slice() {
        [] => "Taffeta Viewer".to_owned(),
        [flag, name] if flag == "--preset" => {
            let prescription = match name.as_str() {
                "cooke" => presets::cooke()?,
                "cascade" => presets::cascade()?,
                "facets" => presets::facets()?,
                _ => return Err(format!("Unknown preset {name}").into()),
            };
            let scene = prescription.view()?;
            format!(
                "Taffeta Viewer · {name} · {} elements",
                scene.elements.len()
            )
        }
        _ => return Err("Usage: taffeta-viewer [--preset cooke|cascade|facets]".into()),
    };
    let viewport = match pollster::block_on(Offscreen::new()) {
        Ok(viewport) => viewport,
        Err(error) => {
            eprintln!("Cannot initialize the viewport: {error}");
            std::process::exit(1);
        }
    };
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
                let viewer = Viewer::new(viewport, cx);
                viewer.focus.focus(window, cx);
                viewer
            })
        })
        .detach_and_log_err(cx);
        cx.activate(true);
    });
    Ok(())
}
