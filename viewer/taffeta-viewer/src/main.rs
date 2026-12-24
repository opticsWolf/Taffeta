//! Taffeta desktop optical viewer.

mod colour_ui;
mod hero_ui;
mod inspector_ui;
mod optics;
mod panels;
mod ray_ui;
mod source_ui;
mod style;
mod trace_ui;
mod viewport;
mod viewport_grid;

use std::path::{Path, PathBuf};
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use colour_ui::ColourPanel;
use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::ActiveTheme;
use gpui_component::tree::{TreeItem, TreeState};
use panels::{PresetSelect, Selection};
use ray_ui::RayControls;
use taffeta_view::colour::Source;
use taffeta_view::editing::{History, Model};
use taffeta_view::preferences::{ConfigDocument, Preferences};
use taffeta_view::presets::Preset;
use taffeta_view::{Pick, Picking, RaySet, ViewScene};
use viewport::{Offscreen, RenderOptions, Viewport};
use viewport_grid::{Bench, ViewCell};

type AppResult<T> = Result<T, Box<dyn std::error::Error>>;

struct Design {
    name: String,
    preset: Option<Preset>,
    scene: ViewScene,
    model: Model,
    wavelength_nm: f64,
    rays: RaySet,
    message: Option<String>,
    loaded: Instant,
}

impl Design {
    fn from_preset(preset: Preset) -> AppResult<Self> {
        Self::new(
            preset.label().into(),
            Some(preset),
            Model::preset(preset.build()?),
            None,
        )
    }

    fn from_file(path: &Path) -> AppResult<Self> {
        let imported = taffeta_view::load_zmx(path)?;
        let message = imported.report.warnings.first().map(ToString::to_string);
        let name = if imported.name.is_empty() {
            path.file_name()
                .unwrap_or(path.as_os_str())
                .to_string_lossy()
                .into_owned()
        } else {
            imported.name.clone()
        };
        Self::new(name, None, Model::imported(imported)?, message)
    }

    fn new(
        name: String,
        preset: Option<Preset>,
        model: Model,
        mut message: Option<String>,
    ) -> AppResult<Self> {
        let loaded = Instant::now();
        let scene = model.view()?;
        let wavelength_nm = model.wavelength_nm();
        let rays = match model.trace() {
            Ok(rays) => rays,
            Err(error) => {
                message = Some(format!("Ray trace: {error}"));
                RaySet::default()
            }
        };
        Ok(Self {
            name,
            preset,
            model,
            scene,
            wavelength_nm,
            rays,
            message,
            loaded,
        })
    }
}

struct Viewer {
    model: History<Model>,
    name: String,
    edits: inspector_ui::Inspector,
    preferences: Preferences,
    dock_maximized: bool,
    ray_display_open: bool,
    scene: ViewScene,
    preset: Option<Preset>,
    wavelength_nm: f64,
    viewport: Box<dyn Viewport>,
    options: RenderOptions,
    cells: [ViewCell; 4],
    active_cell: usize,
    maximized: Option<usize>,
    bench: Option<Bench>,
    window_capture: bool,
    message: Option<String>,
    frame_ms: f64,
    triangles: usize,
    ray_paths: usize,
    ray_segments: usize,
    focus: FocusHandle,
    ray_controls: RayControls,
    tree: Entity<TreeState>,
    tree_items: Vec<TreeItem>,
    preset_select: Entity<PresetSelect>,
    selection: Option<Selection>,
    picked: Option<Pick>,
    capture_at_start: Option<PathBuf>,
    colour: ColourPanel,
    trace: trace_ui::TracePanel,
    sources: source_ui::SourcePanel,
    hero: hero_ui::HeroPane,
    colour_plot_bounds: [Option<Bounds<Pixels>>; 4],
}

impl Viewer {
    fn new(
        mut viewport: impl Viewport + 'static,
        design: Design,
        args: Args,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Self {
        viewport.set_scene(&design.scene);
        let tree_items = panels::tree_items(&design.name, &design.scene);
        let tree = panels::new_tree(tree_items.clone(), cx);
        let preset_select = panels::new_preset_select(design.preset, window, cx);
        let new_rgb_draft = args.show_sources && args.colour.is_none();
        let triangles = design
            .scene
            .elements
            .iter()
            .map(|object| object.mesh.triangles.len())
            .sum();
        let mut viewer = Self {
            model: History::new(design.model),
            name: design.name,
            edits: inspector_ui::Inspector::default(),
            preferences: Preferences {
                light: !cx.theme().is_dark(),
                ..Preferences::load().unwrap_or_default()
            },
            dock_maximized: false,
            ray_display_open: false,
            scene: design.scene,
            preset: design.preset,
            wavelength_nm: design.wavelength_nm,
            viewport: Box::new(viewport),
            cells: ViewCell::defaults(),
            active_cell: 0,
            maximized: (args.maximized && !args.bench).then_some(0),
            bench: args.bench.then(Bench::default),
            window_capture: args.window_capture,
            options: RenderOptions::default(),
            message: design.message,
            frame_ms: 0.0,
            triangles,
            ray_paths: 0,
            ray_segments: 0,
            focus: cx.focus_handle(),
            ray_controls: RayControls::new(design.rays, design.wavelength_nm, cx),
            tree,
            tree_items,
            preset_select,
            selection: None,
            picked: None,
            capture_at_start: args.screenshot,
            colour: ColourPanel::new(
                design.preset,
                args.colour.is_some(),
                args.colour.clone().unwrap_or_default(),
                design.loaded,
            ),
            colour_plot_bounds: [None; 4],
            trace: trace_ui::TracePanel::new(window, cx),
            sources: source_ui::SourcePanel::new(args.colour.unwrap_or_default(), window, cx),
            hero: hero_ui::HeroPane::new(window, cx),
        };
        viewer.trace.show = args.show_config;
        viewer.sources.open = args.show_sources;
        if new_rgb_draft {
            viewer.sources.new_rgb_draft(window, cx);
        }
        viewer.hero.open = args.show_hero;
        if viewer.hero.open {
            viewer.trace.explicit = true;
            if let Some(count) = args.hero_count {
                viewer.trace.settings.hero.batches = count;
                viewer.hero.sync(&viewer.trace.settings, window, cx);
            }
            viewer.refresh_hero_preview();
        }
        viewer.refresh_rays();
        if args.inspect && !viewer.scene.elements.is_empty() {
            viewer.select_surface(
                Some(Selection {
                    element: 0,
                    surface: Some(0),
                }),
                cx,
            );
        }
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
        self.model = History::new(design.model);
        self.name = design.name.clone();
        self.edits = inspector_ui::Inspector::default();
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
        self.options.selected = None;
        self.options.section = self.options.section.map(|_| self.section_from_eye());
        self.message = design.message;
        self.tree_items = panels::tree_items(&design.name, &self.scene);
        self.tree
            .update(cx, |tree, cx| tree.set_items(self.tree_items.clone(), cx));
        self.ray_controls.replace(design.rays, design.wavelength_nm);
        self.refresh_rays();
        self.fit_all();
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

    fn save_screenshot(&self, path: &Path) -> AppResult<()> {
        let cell = &self.cells[self.active_cell];
        let image = cell
            .image
            .as_ref()
            .ok_or("the viewport has no rendered frame")?;
        let (_, [width, height], _) = cell.rendered.as_ref().ok_or("the frame size is unknown")?;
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
        let captured = save_window_screenshot(&path);
        self.message = Some(match captured {
            Ok(()) => format!("Saved {}", path.display()),
            Err(error) => format!("Screenshot: {error}"),
        });
    }

    fn select_pick(&mut self, hit: Option<Pick>, cx: &mut Context<Self>) {
        let selection = hit.map(|hit| Selection {
            element: hit.element,
            surface: Some(hit.surface),
        });
        self.picked = hit;
        self.select_surface(selection, cx);
    }

    fn select_surface(&mut self, selection: Option<Selection>, cx: &mut Context<Self>) {
        self.selection = selection;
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

    fn toggle_section(&mut self) {
        self.options.section = self
            .options
            .section
            .is_none()
            .then(|| self.section_from_eye());
    }

    fn section_from_eye(&self) -> taffeta_view::SectionPlane {
        let mut section = self.scene.section_plane();
        if section.distance(self.cells[self.active_cell].camera.eye()) < 0.0 {
            section.normal = -section.normal;
        }
        section
    }
}

impl Render for Viewer {
    fn render(&mut self, window: &mut Window, cx: &mut Context<Self>) -> impl IntoElement {
        let started = Instant::now();
        self.sync_inspector(window, cx);
        let dock_open = self.colour.open || self.sources.open || self.hero.open;
        if !self.dock_maximized || !dock_open {
            self.refresh_cells(window, cx);
        }
        let capture_ready = (self.window_capture || dock_open)
            && (self.dock_maximized || self.cells[self.active_cell].image.is_some())
            && (!self.colour.open || self.sources.open || self.hero.open || !self.colour.pending());
        if capture_ready && let Some(path) = self.capture_at_start.take() {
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
        let toolbar = self.toolbar(cx);
        let dock = if self.hero.open {
            Some((
                "Hero batches",
                self.hero_pane(window, cx).into_any_element(),
            ))
        } else if self.sources.open {
            Some(("Light sources", self.source_editor(cx).into_any_element()))
        } else if self.colour.open {
            Some((
                "Colour analysis",
                self.colour_dashboard(window, cx).into_any_element(),
            ))
        } else {
            None
        };
        let panels = self.docked_layout(dock, window, cx);
        let content = div()
            .id("viewer")
            .size_full()
            .flex()
            .flex_col()
            .on_drop(cx.listener(|viewer, files: &ExternalPaths, window, cx| {
                viewer.open_drop(files, window, cx)
            }))
            .child(gpui_component::TitleBar::new().child(format!("Taffeta Viewer · {}", self.name)))
            .child(toolbar)
            .child(div().flex_1().min_h_0().child(panels))
            .when(
                !self.colour.open && !self.hero.open && !self.sources.open,
                |viewer| viewer.child(self.status(cx)),
            );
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
    light: Option<bool>,
    maximized: bool,
    window_capture: bool,
    bench: bool,
    show_config: bool,
    show_sources: bool,
    show_hero: bool,
    inspect: bool,
    check_glyphs: bool,
    hero_count: Option<usize>,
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
                Some("--light") => parsed.light = Some(true),
                Some("--dark") => parsed.light = Some(false),
                Some("--maximize") => parsed.maximized = true,
                Some("--window-screenshot") => {
                    parsed.window_capture = true;
                    parsed.screenshot = Some(
                        args.next()
                            .ok_or("--window-screenshot requires a path")?
                            .into(),
                    );
                }
                Some("--benchmark-views") => parsed.bench = true,
                Some("--trace-config") => parsed.show_config = true,
                Some("--sources") => parsed.show_sources = true,
                Some("--hero-batches") => parsed.show_hero = true,
                Some("--hero-count") => {
                    let count = args.next().ok_or("--hero-count requires a batch count")?;
                    let count: usize = count.to_str().ok_or("Invalid hero count")?.parse()?;
                    if !(2..=128).contains(&count) {
                        return Err("Hero count must be in 2–128.".into());
                    }
                    parsed.hero_count = Some(count);
                    parsed.show_hero = true;
                }
                Some("--inspect") => parsed.inspect = true,
                Some("--check-glyphs") => parsed.check_glyphs = true,
                Some("--colour") => {
                    parsed.colour.get_or_insert(Source::default());
                }
                Some("--colour-source") => {
                    let value = args
                        .next()
                        .ok_or("--colour-source requires a catalogue name")?;
                    let value = value.to_str().ok_or("Source name must be Unicode")?;
                    let library = if value.starts_with("custom:") {
                        taffeta_view::sources::SourceLibrary::load()?
                    } else {
                        Default::default()
                    };
                    parsed.colour = Some(
                        Source::from_flag(value, &library)
                            .ok_or_else(|| format!("Unknown source {value}"))?,
                    );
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
            && !parsed.show_sources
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
            "taffeta-viewer [--preset NAME | --file PATH] [--colour | --colour-source NAME] [--screenshot PATH | --window-screenshot PATH] [--light | --dark] [--maximize] [--trace-config | --inspect] [--sources | --hero-batches | --hero-count N] [--benchmark-views]"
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
        .with_assets(style::Assets)
        .run(move |cx| {
            gpui_component::init(cx);
            style::init(
                args.light
                    .unwrap_or_else(|| Preferences::load().unwrap_or_default().light),
                cx,
            );
            if args.check_glyphs {
                if !style::check_glyphs(cx) {
                    std::process::exit(1);
                }
                cx.quit();
                return;
            }
            let dock = args.colour.is_some() || args.show_sources || args.show_hero;
            let height = if dock || args.show_config {
                1030.0
            } else {
                790.0
            };
            let bounds = Bounds::centered(None, size(px(1300.0), px(height)), cx);
            let options = WindowOptions {
                window_bounds: Some(WindowBounds::Windowed(bounds)),
                window_min_size: Some(size(px(780.0), px(440.0))),
                titlebar: Some(TitlebarOptions {
                    title: Some(title.into()),
                    ..gpui_component::TitleBar::title_bar_options()
                }),
                ..Default::default()
            };
            if let Err(error) = cx.open_window(options, move |window, cx| {
                let viewer = cx.new(|cx| {
                    let viewer = Viewer::new(viewport, design, args, window, cx);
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
