//! Taffeta desktop optical viewer.

mod colour_ui;
mod optics;
mod panels;
mod ray_ui;
mod viewport;

use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use colour_ui::ColourPanel;
use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::theme::{Theme, ThemeMode};
use gpui_component::tree::{TreeItem, TreeState};
use panels::{PresetSelect, Selection};
use ray_ui::RayControls;
use taffeta_view::colour::Source;
use taffeta_view::presets::Preset;
use taffeta_view::{Camera, Pick, Ray, RaySet, Vec2, Vec3, ViewScene};
use viewport::{Offscreen, RenderOptions, Viewport};

type AppResult<T> = Result<T, Box<dyn std::error::Error>>;

struct Design {
    name: String,
    preset: Option<Preset>,
    scene: ViewScene,
    wavelength_nm: f64,
    rays: RaySet,
    message: Option<String>,
    loaded: Instant,
}

impl Design {
    fn from_preset(preset: Preset) -> AppResult<Self> {
        let loaded = Instant::now();
        let system = preset.build()?;
        let scene = system.view()?;
        let wavelength_nm = system.wavelength_nm();
        let (rays, message) = match system.trace_rays() {
            Ok(rays) => (rays, None),
            Err(error) => (RaySet::default(), Some(format!("Ray trace: {error}"))),
        };
        Ok(Self {
            name: preset.label().into(),
            preset: Some(preset),
            scene,
            wavelength_nm,
            rays,
            message,
            loaded,
        })
    }

    fn from_file(path: &Path) -> AppResult<Self> {
        let loaded = Instant::now();
        let imported = taffeta_view::load_zmx(path)?;
        let resolved = imported.system.resolve()?;
        let scene = ViewScene::from_resolved(&resolved)?;
        let wavelength_nm = imported
            .primary_wavelength_nm()
            .ok_or("The prescription has no primary wavelength")?;
        let pupil_radius = imported
            .aperture
            .entrance_pupil_diameter_mm
            .map(|diameter| diameter * 0.5);
        let mut message = imported.report.warnings.first().map(ToString::to_string);
        let rays = match RaySet::fan(
            &resolved,
            imported.fields.fields(),
            &imported.wavelengths_nm(),
            pupil_radius,
        ) {
            Ok(rays) => rays,
            Err(error) => {
                message = Some(format!("Ray trace: {error}"));
                RaySet::default()
            }
        };
        let name = if imported.name.is_empty() {
            path.file_name()
                .unwrap_or(path.as_os_str())
                .to_string_lossy()
                .into_owned()
        } else {
            imported.name
        };
        Ok(Self {
            name,
            preset: None,
            scene,
            wavelength_nm,
            rays,
            message,
            loaded,
        })
    }
}

struct Viewer {
    camera: Camera,
    scene: ViewScene,
    preset: Option<Preset>,
    wavelength_nm: f64,
    viewport: Box<dyn Viewport>,
    viewport_bounds: Bounds<Pixels>,
    image: Option<Arc<RenderImage>>,
    rendered: Option<(Camera, [u32; 2], RenderOptions)>,
    options: RenderOptions,
    needs_fit: bool,
    message: Option<String>,
    frame_ms: f64,
    triangles: usize,
    ray_paths: usize,
    ray_segments: usize,
    focus: FocusHandle,
    pointer: Option<Point<Pixels>>,
    press: Option<Point<Pixels>>,
    hovered: Option<(usize, usize)>,
    ray_controls: RayControls,
    tree: Entity<TreeState>,
    tree_items: Vec<TreeItem>,
    preset_select: Entity<PresetSelect>,
    selection: Option<Selection>,
    picked: Option<Pick>,
    capture_at_start: Option<PathBuf>,
    colour: ColourPanel,
    colour_plot_bounds: [Option<Bounds<Pixels>>; 4],
}

impl Viewer {
    fn new(
        mut viewport: impl Viewport + 'static,
        design: Design,
        capture_at_start: Option<PathBuf>,
        colour_source: Option<Source>,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        viewport.set_scene(&design.scene);
        let tree_items = panels::tree_items(&design.name, &design.scene);
        let tree = panels::new_tree(tree_items.clone(), cx);
        let preset_select = panels::new_preset_select(design.preset, window, cx);
        let triangles = design
            .scene
            .elements
            .iter()
            .map(|object| object.mesh.triangles.len())
            .sum();
        let mut viewer = Self {
            camera: Camera {
                yaw: -1.0,
                pitch: 0.4,
                ..Default::default()
            },
            scene: design.scene,
            preset: design.preset,
            wavelength_nm: design.wavelength_nm,
            viewport: Box::new(viewport),
            viewport_bounds: Bounds::default(),
            image: None,
            rendered: None,
            options: RenderOptions::default(),
            needs_fit: true,
            message: design.message,
            frame_ms: 0.0,
            triangles,
            ray_paths: 0,
            ray_segments: 0,
            focus: cx.focus_handle(),
            pointer: None,
            press: None,
            hovered: None,
            ray_controls: RayControls::new(design.rays, design.wavelength_nm, cx),
            tree,
            tree_items,
            preset_select,
            selection: None,
            picked: None,
            capture_at_start,
            colour: ColourPanel::new(
                design.preset,
                colour_source.is_some(),
                colour_source.unwrap_or_default(),
                design.loaded,
            ),
            colour_plot_bounds: [None; 4],
        };
        viewer.refresh_rays();
        if viewer.colour.open || viewer.capture_at_start.is_none() {
            viewer.start_colour(window, cx);
        }
        viewer
    }

    fn load_design(&mut self, design: Design, window: &mut Window, cx: &mut Context<Self>) {
        self.triangles = design
            .scene
            .elements
            .iter()
            .map(|object| object.mesh.triangles.len())
            .sum();
        self.viewport.set_scene(&design.scene);
        self.scene = design.scene;
        self.wavelength_nm = design.wavelength_nm;
        self.preset = design.preset;
        self.colour.drop_image(window);
        self.colour = ColourPanel::new(
            self.preset,
            self.colour.open,
            self.colour.source(),
            design.loaded,
        );
        self.colour_plot_bounds = [None; 4];
        self.start_colour(window, cx);
        self.selection = None;
        self.picked = None;
        self.hovered = None;
        self.options.selected = None;
        self.options.section = self.options.section.map(|_| self.section_from_eye());
        self.message = design.message;
        self.tree_items = panels::tree_items(&design.name, &self.scene);
        self.tree
            .update(cx, |tree, cx| tree.set_items(self.tree_items.clone(), cx));
        self.ray_controls.replace(design.rays, design.wavelength_nm);
        self.refresh_rays();
        self.fit(self.viewport_bounds.size);
        window.set_window_title(&format!("Taffeta Viewer · {}", design.name));
        if self.preset.is_none() {
            self.preset_select
                .update(cx, |state, cx| state.set_selected_index(None, window, cx));
        }
    }

    fn open_drop(&mut self, files: &ExternalPaths, window: &mut Window, cx: &mut Context<Self>) {
        match files.paths() {
            [path] => match Design::from_file(path) {
                Ok(design) => self.load_design(design, window, cx),
                Err(error) => self.message = Some(format!("Could not open file: {error}")),
            },
            _ => self.message = Some("Drop one .zmx prescription at a time.".into()),
        }
        cx.notify();
    }

    fn refresh_image(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        let extent = self.viewport_bounds.size;
        if extent.width <= px(0.0) || extent.height <= px(0.0) {
            return;
        }
        if self.needs_fit {
            self.fit(extent);
            self.needs_fit = false;
        }
        let scaled = |value| (f32::from(value) * window.scale_factor()).round().max(1.0) as u32;
        let size = [scaled(extent.width), scaled(extent.height)];
        let key = (self.camera.clone(), size, self.options);
        if self.rendered.as_ref() == Some(&key) {
            return;
        }
        self.rendered = Some(key);
        let start = Instant::now();
        match self.viewport.render(&self.camera, size, self.options) {
            Ok(pixels) => {
                self.frame_ms = start.elapsed().as_secs_f64() * 1_000.0;
                if let Some(buffer) = image::RgbaImage::from_raw(size[0], size[1], pixels) {
                    let frame = Arc::new(RenderImage::new([image::Frame::new(buffer)]));
                    if let Some(previous) = self.image.replace(frame) {
                        let _ = window.drop_image(previous);
                    }
                }
            }
            Err(error) => {
                if self.capture_at_start.is_some() {
                    eprintln!("Viewport: {error}");
                    std::process::exit(1);
                }
                self.message = Some(format!("Viewport: {error}"));
                if let Some(previous) = self.image.take() {
                    let _ = window.drop_image(previous);
                }
            }
        }
        if let Some(path) = self.capture_at_start.take() {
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

    fn save_screenshot(&self, path: &Path) -> AppResult<()> {
        let image = self
            .image
            .as_ref()
            .ok_or("the viewport has no rendered frame")?;
        let (_, [width, height], _) = self.rendered.as_ref().ok_or("the frame size is unknown")?;
        let mut rgba = image.as_bytes(0).ok_or("the frame has no pixels")?.to_vec();
        for pixel in rgba.as_chunks_mut::<4>().0 {
            pixel.swap(0, 2);
        }
        if let Some(parent) = path
            .parent()
            .filter(|parent| !parent.as_os_str().is_empty())
        {
            std::fs::create_dir_all(parent)?;
        }
        image::save_buffer_with_format(
            path,
            &rgba,
            *width,
            *height,
            image::ColorType::Rgba8,
            image::ImageFormat::Png,
        )?;
        Ok(())
    }

    fn save_toolbar_screenshot(&mut self) {
        let stamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_millis();
        let label = self.preset.map_or("zmx", Preset::id);
        let path = PathBuf::from("screenshots").join(format!("{label}-{stamp}.png"));
        let captured = if self.colour.open {
            save_window_screenshot(&path)
        } else {
            self.save_screenshot(&path)
        };
        self.message = Some(match captured {
            Ok(()) => format!("Saved {}", path.display()),
            Err(error) => format!("Screenshot: {error}"),
        });
    }

    fn fit(&mut self, size: Size<Pixels>) {
        let (center, radius) = self.scene.bounds().unwrap_or((Vec3::zeros(), 15.0));
        let width = f64::from(f32::from(size.width)).max(1.0);
        let height = f64::from(f32::from(size.height)).max(1.0);
        self.camera.fit(center, radius, width / height);
    }

    fn pick(&self, point: Point<Pixels>) -> Option<Pick> {
        let bounds = self.viewport_bounds;
        let width = f64::from(f32::from(bounds.size.width));
        let height = f64::from(f32::from(bounds.size.height));
        if width <= 0.0 || height <= 0.0 {
            return None;
        }
        let point = point - bounds.origin;
        let x = f64::from(f32::from(point.x));
        let y = f64::from(f32::from(point.y));
        let ndc = Vec2::new(2.0 * x / width - 1.0, 1.0 - 2.0 * y / height);
        let (origin, direction) = self.camera.screen_ray(ndc, width / height);
        let ray = Ray::new(origin, direction, self.wavelength_nm, 1.0).ok()?;
        self.scene.pick(&ray, self.options.section).ok().flatten()
    }

    fn select_pick(&mut self, hit: Option<Pick>, cx: &mut Context<Self>) {
        self.selection = hit.map(|hit| Selection {
            element: hit.element,
            surface: Some(hit.surface),
        });
        self.picked = hit;
        self.options.selected = self.selection.map(|selection| selection.element);
        self.tree.update(cx, |tree, cx| {
            let index = self.selection.and_then(|selection| {
                let id = selection.tree_id();
                let roots = &self.tree_items;
                let root = roots.first()?;
                let _ = root.clone().expanded(true);
                if selection.surface.is_some() {
                    let _ = root.children.get(selection.element)?.clone().expanded(true);
                }
                fn visit(items: &[TreeItem], id: &str, index: &mut usize) -> Option<usize> {
                    for item in items {
                        if item.id.as_ref() == id {
                            return Some(*index);
                        }
                        *index += 1;
                        if item.is_expanded()
                            && let Some(found) = visit(&item.children, id, index)
                        {
                            return Some(found);
                        }
                    }
                    None
                }
                tree.set_items(roots.clone(), cx);
                let index = visit(roots, &id, &mut 0)?;
                tree.scroll_to_item(index, ScrollStrategy::Top);
                Some(index)
            });
            tree.set_selected_index(index, cx);
        });
    }

    fn move_pointer(&mut self, event: &MouseMoveEvent, cx: &mut Context<Self>) {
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
                    f64::from(f32::from(self.viewport_bounds.size.height)).max(1.0),
                ),
                _ => return,
            }
            self.hovered = None;
            cx.notify();
        } else {
            let hit = self
                .pick(event.position)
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
            .then(|| self.section_from_eye());
        self.hovered = None;
    }

    fn section_from_eye(&self) -> taffeta_view::SectionPlane {
        let mut section = self.scene.section_plane();
        if section.distance(self.camera.eye()) < 0.0 {
            section.normal = -section.normal;
        }
        section
    }

    fn viewport_element(&self, cx: &mut Context<Self>) -> Stateful<Div> {
        let entity = cx.entity().downgrade();
        let last = self.viewport_bounds;
        let measure = canvas(
            move |bounds, window, cx| {
                if bounds != last {
                    window.defer(cx, move |_, cx| {
                        let _ = entity.update(cx, |viewer, cx| {
                            if viewer.viewport_bounds != bounds {
                                viewer.viewport_bounds = bounds;
                                cx.notify();
                            }
                        });
                    });
                }
            },
            |_, (), _, _| {},
        )
        .absolute()
        .top_0()
        .left_0()
        .size_full();
        div()
            .id("viewport")
            .size_full()
            .relative()
            .overflow_hidden()
            .bg(rgb(0x171e28))
            .track_focus(&self.focus)
            .on_any_mouse_down(cx.listener(|viewer, event: &MouseDownEvent, window, _| {
                viewer.pointer = Some(event.position);
                viewer.press = (event.button == MouseButton::Left).then_some(event.position);
                viewer.focus.focus(window);
            }))
            .on_mouse_up(
                MouseButton::Left,
                cx.listener(|viewer, event: &MouseUpEvent, _, cx| {
                    if viewer.press.take().is_some() {
                        viewer.select_pick(viewer.pick(event.position), cx);
                        cx.notify();
                    }
                }),
            )
            .on_mouse_move(
                cx.listener(|viewer, event: &MouseMoveEvent, _, cx| viewer.move_pointer(event, cx)),
            )
            .on_hover(cx.listener(|viewer, hovered: &bool, _, cx| {
                if !hovered {
                    viewer.pointer = None;
                    if viewer.hovered.take().is_some() {
                        cx.notify();
                    }
                }
            }))
            .on_scroll_wheel(cx.listener(|viewer, event: &ScrollWheelEvent, _, cx| {
                let steps = match event.delta {
                    ScrollDelta::Pixels(delta) => f32::from(delta.y) * 0.005,
                    ScrollDelta::Lines(delta) => delta.y * 0.12,
                };
                viewer.camera.zoom(f64::from(steps));
                cx.notify();
            }))
            .on_key_down(cx.listener(|viewer, event: &KeyDownEvent, _, cx| {
                match event.keystroke.key.as_str() {
                    "f" => viewer.fit(viewer.viewport_bounds.size),
                    "s" => viewer.toggle_section(),
                    "r" => {
                        viewer.ray_controls.visible = !viewer.ray_controls.visible;
                        viewer.refresh_rays();
                    }
                    _ => return,
                }
                cx.notify();
            }))
            .child(measure)
            .children(
                self.image
                    .as_ref()
                    .map(|frame| img(frame.clone()).absolute().top_0().left_0().size_full()),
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
            .when(self.ray_controls.visible, |viewport| {
                viewport.child(
                    div()
                        .absolute()
                        .bottom_4()
                        .left_4()
                        .child(self.ray_panel(cx)),
                )
            })
    }
}

impl Render for Viewer {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let started = Instant::now();
        if self.colour.open {
            if !self.colour.pending()
                && let Some(path) = self.capture_at_start.take()
            {
                if let Some(error) = self.colour.error() {
                    eprintln!("Colour trace: {error}");
                    std::process::exit(1);
                }
                window.on_next_frame(move |window, _| {
                    window.on_next_frame(move |_, cx| {
                        match save_window_screenshot(&path) {
                            Ok(()) => println!("Saved {}", path.display()),
                            Err(error) => {
                                eprintln!("Screenshot: {error}");
                                std::process::exit(1);
                            }
                        }
                        cx.quit();
                    });
                    window.refresh();
                });
                window.request_animation_frame();
            }
        } else {
            self.refresh_image(window, cx);
        }
        let toolbar = self.toolbar(cx);
        let panels = if self.colour.open {
            self.colour_dashboard(cx).into_any_element()
        } else {
            self.layout(self.viewport_element(cx), cx)
                .into_any_element()
        };
        let content = div()
            .id("viewer")
            .size_full()
            .flex()
            .flex_col()
            .on_drop(cx.listener(|viewer, files: &ExternalPaths, window, cx| {
                viewer.open_drop(files, window, cx)
            }))
            .child(toolbar)
            .child(div().flex_1().min_h_0().child(panels))
            .when(!self.colour.open, |viewer| viewer.child(self.status(cx)));
        if self.colour.pending() && self.capture_at_start.is_some() {
            self.colour
                .render_times
                .push(started.elapsed().as_secs_f64() * 1000.0);
        }
        content
    }
}

fn save_window_screenshot(path: &Path) -> AppResult<()> {
    let pid = std::process::id();
    let window = xcap::Window::all()?
        .into_iter()
        .find(|w| {
            w.pid().is_ok_and(|owner| owner == pid)
                && w.title().is_ok_and(|t| t.starts_with("Taffeta Viewer"))
        })
        .ok_or("Could not find the Taffeta window for capture")?;
    if let Some(parent) = path.parent().filter(|p| !p.as_os_str().is_empty()) {
        std::fs::create_dir_all(parent)?;
    }
    window
        .capture_image()?
        .save_with_format(path, image::ImageFormat::Png)?;
    Ok(())
}

#[derive(Default)]
struct Args {
    preset: Option<Preset>,
    file: Option<PathBuf>,
    screenshot: Option<PathBuf>,
    colour: Option<Source>,
}

impl Args {
    fn parse() -> AppResult<Option<Self>> {
        let mut parsed = Self::default();
        let mut args = std::env::args_os().skip(1);
        while let Some(flag) = args.next() {
            match flag.to_str() {
                Some("--preset") => {
                    let name = args.next().ok_or("--preset requires a name")?;
                    parsed.preset = Some(
                        Preset::ALL
                            .into_iter()
                            .find(|preset| name == preset.id())
                            .ok_or_else(|| format!("Unknown preset {}", name.to_string_lossy()))?,
                    );
                }
                Some("--file") => {
                    parsed.file = Some(args.next().ok_or("--file requires a path")?.into());
                }
                Some("--screenshot") => {
                    parsed.screenshot =
                        Some(args.next().ok_or("--screenshot requires a path")?.into())
                }
                Some("--colour") => {
                    parsed.colour.get_or_insert(Source::default());
                }
                Some("--colour-source") => {
                    let value = args
                        .next()
                        .ok_or("--colour-source requires d65, led or laser")?;
                    parsed.colour = Some(match value.to_str() {
                        Some("d65") => Source::D65,
                        Some("led") => Source::Led,
                        Some("laser") => Source::Laser,
                        _ => return Err("--colour-source requires d65, led or laser".into()),
                    });
                }
                Some("--help" | "-h") => return Ok(None),
                _ => {
                    return Err(format!(
                        "Unknown option {}. Run with --help.",
                        flag.to_string_lossy()
                    )
                    .into());
                }
            }
        }
        if parsed.preset.is_some() && parsed.file.is_some() {
            return Err("Choose either --preset or --file.".into());
        }
        if parsed.colour.is_some()
            && (parsed.file.is_some()
                || !parsed
                    .preset
                    .is_some_and(|p| !taffeta_view::colour::Estimator::choices(p).is_empty()))
        {
            return Err("The colour dashboard requires a waveguide preset.".into());
        }
        Ok(Some(parsed))
    }
}

fn main() -> AppResult<()> {
    let Some(args) = Args::parse()? else {
        println!(
            "taffeta-viewer [--preset NAME | --file PATH] [--colour | --colour-source d65|led|laser] [--screenshot PATH]"
        );
        println!("Presets: {}", Preset::ALL.map(Preset::id).join(", "));
        return Ok(());
    };
    let design = match args.file.as_deref() {
        Some(path) => Design::from_file(path)?,
        None => Design::from_preset(args.preset.unwrap_or_default())?,
    };
    let viewport = pollster::block_on(Offscreen::new())?;
    let title = format!("Taffeta Viewer · {}", design.name);
    Application::new()
        .with_assets(gpui_component_assets::Assets)
        .run(move |cx| {
            gpui_component::init(cx);
            Theme::change(ThemeMode::Dark, None, cx);
            let height = if args.colour.is_some() { 840.0 } else { 790.0 };
            let bounds = Bounds::centered(None, size(px(1300.0), px(height)), cx);
            let options = WindowOptions {
                window_bounds: Some(WindowBounds::Windowed(bounds)),
                window_min_size: Some(size(px(780.0), px(440.0))),
                titlebar: Some(TitlebarOptions {
                    title: Some(title.into()),
                    ..Default::default()
                }),
                ..Default::default()
            };
            if let Err(error) = cx.open_window(options, move |window, cx| {
                let viewer = cx.new(|cx| {
                    let viewer =
                        Viewer::new(viewport, design, args.screenshot, args.colour, window, cx);
                    viewer.focus.focus(window);
                    viewer
                });
                cx.new(|cx| gpui_component::Root::new(viewer, window, cx))
            }) {
                eprintln!("Window: {error}");
                cx.quit();
            }
            cx.activate(true);
        });
    Ok(())
}
