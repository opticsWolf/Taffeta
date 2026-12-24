use std::borrow::Cow;
use std::collections::BTreeSet;
use std::rc::Rc;

use gpui::*;
use gpui_component::ActiveTheme;
use gpui_component::theme::{Theme, ThemeMode};
use gpui_component::tooltip::Tooltip;

pub(crate) const HOME_ICON: &str = "taffeta/home.svg";
pub(crate) const LOCK_ICON: &str = "taffeta/lock.svg";

pub(crate) struct Assets;

impl AssetSource for Assets {
    fn load(&self, path: &str) -> Result<Option<Cow<'static, [u8]>>> {
        if path == HOME_ICON {
            return Ok(Some(Cow::Borrowed(include_bytes!("../assets/home.svg"))));
        }
        if path == LOCK_ICON {
            return Ok(Some(Cow::Borrowed(include_bytes!("../assets/lock.svg"))));
        }
        gpui_component_assets::Assets.load(path)
    }

    fn list(&self, prefix: &str) -> Result<Vec<SharedString>> {
        let mut paths = gpui_component_assets::Assets.list(prefix)?;
        paths.extend(
            [HOME_ICON, LOCK_ICON]
                .into_iter()
                .filter(|path| path.starts_with(prefix))
                .map(SharedString::from),
        );
        Ok(paths)
    }
}

pub(crate) fn init(light: bool, cx: &mut App) {
    let family = ui_font(cx).unwrap_or_else(|| ".SystemUIFont".into());
    let theme = Theme::global_mut(cx);
    for (dark, palette) in [
        (true, &mut theme.dark_theme),
        (false, &mut theme.light_theme),
    ] {
        let palette = Rc::make_mut(palette);
        let token =
            |night: &'static str, day: &'static str| Some(if dark { night } else { day }.into());
        palette.name = if dark {
            "Taffeta Dark"
        } else {
            "Taffeta Light"
        }
        .into();
        palette.radius = Some(6);
        palette.radius_lg = Some(8);
        palette.font_size = Some(14.0);
        palette.font_family = Some(family.clone());
        palette.shadow = Some(false);
        let colors = &mut palette.colors;
        colors.background = token("#121923", "#F5F7FA");
        colors.foreground = token("#E7EDF5", "#172331");
        colors.sidebar = token("#182230", "#EAF0F6");
        colors.sidebar_foreground = colors.foreground.clone();
        colors.popover = token("#202D3D", "#FFFFFF");
        colors.popover_foreground = colors.foreground.clone();
        colors.border = token("#334458", "#C6D1DD");
        colors.input = colors.border.clone();
        colors.muted = token("#263548", "#E4ECF4");
        colors.muted_foreground = token("#A5B6C9", "#51677D");
        colors.accent = token("#233D56", "#D7E8FC");
        colors.accent_foreground = colors.foreground.clone();
        colors.primary = token("#83BCF6", "#245B9D");
        colors.primary_foreground = token("#132132", "#FFFFFF");
        colors.primary_hover = token("#A0CEFA", "#1B4D89");
        colors.primary_active = token("#C0E0FC", "#183B68");
        colors.ring = token("#74AFEC", "#2B68B3");
        colors.list_hover = colors.muted.clone();
        colors.list_active = colors.accent.clone();
        colors.list_active_border = colors.ring.clone();
        colors.chart_1 = token("#8FBCFA", "#2A5D96");
        colors.chart_2 = token("#6FDBBC", "#116E58");
        colors.chart_3 = token("#F3C680", "#975406");
    }
    apply(light, None, cx);
}

fn label_lines() -> impl Iterator<Item = &'static str> {
    [
        include_str!("main.rs"),
        include_str!("panels.rs"),
        include_str!("viewport_grid.rs"),
        include_str!("colour_ui.rs"),
        include_str!("hero_ui.rs"),
        include_str!("ray_ui.rs"),
        include_str!("trace_ui.rs"),
        include_str!("source_ui.rs"),
        include_str!("inspector_ui.rs"),
        include_str!("../../taffeta-view/src/config.rs"),
        include_str!("../../taffeta-view/src/editing.rs"),
        include_str!("../../../crates/taffeta-export/src/scene.rs"),
        include_str!("../../taffeta-view/src/sources.rs"),
    ]
    .into_iter()
    .flat_map(str::lines)
    .map(str::trim)
    .filter(|line| line.contains('"') && !line.is_ascii())
}

fn label_glyphs() -> BTreeSet<char> {
    label_lines()
        .flat_map(str::chars)
        .chain("Δ′·²λ°µ±".chars())
        .filter(|c| !c.is_ascii())
        .collect()
}

fn ui_font(cx: &App) -> Option<SharedString> {
    let system = cx.text_system();
    let glyphs = label_glyphs();
    let installed = system.all_font_names();
    [
        "Segoe UI",
        "Helvetica Neue",
        "DejaVu Sans",
        "Noto Sans",
        "Arial",
    ]
    .into_iter()
    .find(|name| {
        installed.iter().any(|family| *family == *name)
            && glyphs.iter().all(|&glyph| {
                system
                    .advance(system.resolve_font(&font(*name)), px(14.0), glyph)
                    .is_ok()
            })
    })
    .map(Into::into)
}

pub(crate) fn check_glyphs(cx: &App) -> bool {
    for line in label_lines() {
        println!("{line}");
    }
    let family = cx.theme().font_family.clone();
    let system = cx.text_system();
    let id = system.resolve_font(&font(family.clone()));
    let missing: String = label_glyphs()
        .into_iter()
        .filter(|&glyph| system.advance(id, px(14.0), glyph).is_err())
        .collect();
    if missing.is_empty() {
        println!("{family} covers all checked label glyphs.");
        true
    } else {
        eprintln!("{family} is missing: {missing}");
        false
    }
}

pub(crate) fn apply(light: bool, window: Option<&mut Window>, cx: &mut App) {
    Theme::change(
        if light {
            ThemeMode::Light
        } else {
            ThemeMode::Dark
        },
        window,
        cx,
    );
}

pub(crate) fn pane_header(label: impl Into<SharedString>, cx: &App) -> Div {
    div()
        .flex_none()
        .px_3()
        .py_2()
        .border_b_1()
        .border_color(cx.theme().border)
        .text_sm()
        .font_weight(FontWeight::SEMIBOLD)
        .child(label.into())
}

pub(crate) fn hint(
    id: impl Into<ElementId>,
    help: impl Into<SharedString>,
    child: impl IntoElement,
) -> Stateful<Div> {
    let help = help.into();
    div()
        .id(id)
        .tooltip(move |window, cx| Tooltip::new(help.clone()).build(window, cx))
        .child(child)
}

pub(crate) fn plot_theme(cx: &App) -> gpui_px::ChartTheme {
    let theme = cx.theme();
    gpui_px::ChartTheme {
        plot_background: theme.background.into(),
        grid_color: theme.border.into(),
        axis_line_color: theme.muted_foreground.into(),
        axis_label_color: theme.muted_foreground.into(),
        title_color: theme.foreground.into(),
        legend_text_color: theme.foreground.into(),
    }
}

pub(crate) fn rgb_hex(colour: Hsla) -> u32 {
    u32::from(Rgba::from(colour)) >> 8
}

pub(crate) fn linear_rgb(colour: Hsla) -> [f32; 3] {
    let Rgba { r, g, b, .. } = colour.into();
    [r, g, b].map(|channel| {
        if channel <= 0.04045 {
            channel / 12.92
        } else {
            ((channel + 0.055) / 1.055).powf(2.4)
        }
    })
}
