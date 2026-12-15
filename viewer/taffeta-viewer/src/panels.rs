use gpui::*;
use gpui_component::button::{Button, ButtonVariants};
use gpui_component::description_list::DescriptionList;
use gpui_component::list::ListItem;
use gpui_component::resizable::{ResizablePanelGroup, h_resizable, resizable_panel, v_resizable};
use gpui_component::scroll::ScrollableElement;
use gpui_component::select::{SearchableVec, Select, SelectEvent, SelectState};
use gpui_component::tree::{TreeItem, TreeState, tree};
use gpui_component::{ActiveTheme, IconName, IndexPath, Selectable, Sizable};
use taffeta_view::presets::Preset;
use taffeta_view::{Role, Vec3, ViewScene};

use crate::{ConfigDocument, Design, Viewer, style};

pub(crate) type PresetSelect = SelectState<SearchableVec<&'static str>>;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) struct Selection {
    pub(crate) element: usize,
    pub(crate) surface: Option<usize>,
}

impl Selection {
    pub(crate) fn tree_id(self) -> SharedString {
        self.surface
            .map_or_else(
                || format!("e/{}", self.element),
                |surface| format!("e/{}/{surface}", self.element),
            )
            .into()
    }

    fn from_tree_id(id: &str) -> Option<Self> {
        let mut parts = id.strip_prefix("e/")?.split('/');
        Some(Self {
            element: parts.next()?.parse().ok()?,
            surface: parts.next().and_then(|i| i.parse().ok()),
        })
    }
}

pub(crate) fn new_tree(items: Vec<TreeItem>, cx: &mut Context<Viewer>) -> Entity<TreeState> {
    let tree = cx.new(|cx| TreeState::new(cx).items(items));
    cx.observe(&tree, |viewer, tree, cx| {
        let selection = tree
            .read(cx)
            .selected_entry()
            .and_then(|entry| Selection::from_tree_id(entry.item().id.as_ref()));
        if viewer.selection != selection {
            viewer.selection = selection;
            viewer.options.selected = selection.map(|selection| selection.element);
            viewer.picked = None;
            cx.notify();
        }
    })
    .detach();
    tree
}

pub(crate) fn tree_items(name: &str, scene: &ViewScene) -> Vec<TreeItem> {
    let elements = scene.elements.iter().enumerate().map(|(index, element)| {
        let id = Selection {
            element: index,
            surface: None,
        }
        .tree_id();
        let faces = element.surfaces.iter().enumerate().map(|(face, surface)| {
            let id = Selection {
                element: index,
                surface: Some(face),
            }
            .tree_id();
            TreeItem::new(id, surface.name.clone())
        });
        TreeItem::new(id, element.name.clone())
            .children(faces)
            .expanded(index == 0)
    });
    vec![
        TreeItem::new("system", name.to_owned())
            .children(elements)
            .expanded(true),
    ]
}

pub(crate) fn new_preset_select(
    preset: Option<Preset>,
    window: &mut Window,
    cx: &mut Context<Viewer>,
) -> Entity<PresetSelect> {
    let items = SearchableVec::new(
        Preset::ALL
            .into_iter()
            .map(Preset::label)
            .collect::<Vec<_>>(),
    );
    let selected = preset
        .and_then(|preset| Preset::ALL.iter().position(|&item| item == preset))
        .map(IndexPath::new);
    let selector = cx.new(|cx| SelectState::new(items, selected, window, cx));
    cx.subscribe_in(
        &selector,
        window,
        |viewer, _, event: &SelectEvent<SearchableVec<&'static str>>, window, cx| {
            if let SelectEvent::Confirm(Some(label)) = event
                && let Some(preset) = Preset::ALL
                    .into_iter()
                    .find(|preset| preset.label() == *label)
                && Some(preset) != viewer.preset
            {
                match Design::from_preset(preset) {
                    Ok(design) => viewer.load_design(design, window, cx),
                    Err(error) => {
                        viewer.message =
                            Some(format!("Could not open {}: {error}", preset.label()));
                        let label = viewer.preset.map(Preset::label);
                        viewer.preset_select.update(cx, |state, cx| {
                            if let Some(label) = label {
                                state.set_selected_value(&label, window, cx);
                            } else {
                                state.set_selected_index(None, window, cx);
                            }
                        });
                    }
                }
                cx.notify();
            }
        },
    )
    .detach();
    selector
}

impl Viewer {
    pub(crate) fn docked_layout(
        &self,
        dock: Option<(&'static str, AnyElement)>,
        window: &Window,
        cx: &mut Context<Self>,
    ) -> AnyElement {
        let Some((title, content)) = dock else {
            return self.layout(self.viewport_grid(cx), cx).into_any_element();
        };
        let action = Button::new("dock-maximize")
            .xsmall()
            .ghost()
            .icon(if self.dock_maximized {
                IconName::Minimize
            } else {
                IconName::Maximize
            })
            .tooltip(if self.dock_maximized {
                "Restore docked layout"
            } else {
                "Maximize this pane"
            })
            .on_click(cx.listener(|viewer, _, _, cx| {
                viewer.dock_maximized = !viewer.dock_maximized;
                cx.notify();
            }));
        let dock = div()
            .size_full()
            .flex()
            .flex_col()
            .child(
                div()
                    .flex()
                    .justify_between()
                    .items_center()
                    .px_3()
                    .flex_none()
                    .bg(cx.theme().sidebar)
                    .text_xs()
                    .child(title)
                    .child(action),
            )
            .child(div().flex_1().min_h_0().overflow_hidden().child(content));
        if self.dock_maximized {
            return dock.into_any_element();
        }
        let height = (f32::from(window.viewport_size().height) - 48.0).max(290.0);
        let fraction = self.preferences.dock.clamp(0.25, 0.75);
        let entity = cx.entity().downgrade();
        v_resizable("auxiliary-dock")
            .child(
                resizable_panel()
                    .size_range(px(150.0)..Pixels::MAX)
                    .size(px(height * (1.0 - fraction)))
                    .child(self.layout(self.viewport_grid(cx), cx)),
            )
            .child(
                resizable_panel()
                    .size_range(px(140.0)..Pixels::MAX)
                    .size(px(height * fraction))
                    .child(dock),
            )
            .on_resize(move |panels, _, cx| {
                let [upper, lower, ..] = panels.read(cx).sizes().as_slice() else {
                    return;
                };
                let total = f32::from(*upper + *lower);
                if total > 0.0 {
                    let fraction = f32::from(*lower) / total;
                    let _ = entity.update(cx, |viewer, cx| {
                        viewer.preferences.dock = fraction;
                        if let Err(error) = viewer.preferences.save() {
                            viewer.message = Some(format!("Preferences: {error}"));
                        }
                        cx.notify();
                    });
                }
            })
            .into_any_element()
    }

    pub(crate) fn toolbar(&self, cx: &mut Context<Self>) -> Div {
        let style = Button::new("fit").small().outline();
        div()
            .flex()
            .flex_row()
            .flex_none()
            .items_center()
            .gap_2()
            .w_full()
            .px_3()
            .py_2()
            .bg(cx.theme().background)
            .child(
                div().w(px(208.0)).flex_none().child(style::hint(
                    "design-selector-help",
                    "Choose a built-in optical prescription",
                    Select::new(&self.preset_select)
                        .small()
                        .placeholder("Presets"),
                )),
            )
            .child(
                style
                    .label("Fit all")
                    .icon(IconName::LayoutDashboard)
                    .tooltip("Fit the optical system in all cameras")
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.fit_all();
                        cx.notify();
                    })),
            )
            .child(
                Button::new("section")
                    .small()
                    .outline()
                    .label("Section")
                    .icon(IconName::PanelRightClose)
                    .tooltip("Toggle a cutaway through the system")
                    .selected(self.options.section.is_some())
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.toggle_section();
                        cx.notify();
                    })),
            )
            .child(
                Button::new("rays")
                    .small()
                    .outline()
                    .label("Rays")
                    .icon(if self.ray_controls.visible {
                        IconName::Eye
                    } else {
                        IconName::EyeOff
                    })
                    .tooltip("Show or hide traced paths. Filters are in Ray tracer → Ray display.")
                    .selected(self.ray_controls.visible)
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.ray_controls.visible = !viewer.ray_controls.visible;
                        viewer.refresh_rays();
                        cx.notify();
                    })),
            )
            .children(self.colour_toggle(cx))
            .child(self.source_toggle(cx))
            .child(self.hero_toggle(cx))
            .child(
                Button::new("screenshot")
                    .small()
                    .outline()
                    .icon(IconName::File)
                    .tooltip("Save the complete viewer window as a PNG")
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.save_toolbar_screenshot();
                        cx.notify();
                    })),
            )
            .child(
                Button::new("theme")
                    .small()
                    .ghost()
                    .icon(if cx.theme().is_dark() {
                        IconName::Sun
                    } else {
                        IconName::Moon
                    })
                    .tooltip("Switch between light and dark colours")
                    .on_click(cx.listener(|viewer, _, window, cx| {
                        viewer.preferences.light = !viewer.preferences.light;
                        style::apply(viewer.preferences.light, Some(window), cx);
                        if let Err(error) = viewer.preferences.save() {
                            viewer.message = Some(format!("Preferences: {error}"));
                        }
                        cx.notify();
                    })),
            )
    }

    pub(crate) fn layout(
        &self,
        viewport: impl IntoElement,
        cx: &mut Context<Self>,
    ) -> ResizablePanelGroup {
        let theme = cx.theme();
        h_resizable("main-panes")
            .child(
                resizable_panel()
                    .size(px(212.0))
                    .size_range(px(150.0)..px(400.0))
                    .child(
                        div()
                            .size_full()
                            .bg(theme.sidebar)
                            .child(self.element_tree(cx)),
                    ),
            )
            .child(
                resizable_panel()
                    .size_range(px(225.0)..Pixels::MAX)
                    .child(viewport),
            )
            .child(
                resizable_panel()
                    .size(px(260.0))
                    .size_range(px(196.0)..px(440.0))
                    .child(
                        div()
                            .size_full()
                            .bg(theme.sidebar)
                            .child(self.inspector(cx)),
                    ),
            )
    }

    fn element_tree(&self, cx: &App) -> Div {
        div()
            .size_full()
            .flex()
            .flex_col()
            .child(style::pane_header("System", cx))
            .child(div().flex_1().min_h_0().px_2().pb_2().child(tree(
                &self.tree,
                |index, entry, _, _, cx| {
                    let indicator = match (entry.is_folder(), entry.is_expanded()) {
                        (true, true) => "▾",
                        (true, false) => "▸",
                        _ => "",
                    };
                    ListItem::new(index).child(
                        div()
                            .flex()
                            .gap_1()
                            .items_center()
                            .pl(px(12.0 * entry.depth() as f32))
                            .child(
                                div()
                                    .w(px(10.0))
                                    .text_color(cx.theme().muted_foreground)
                                    .child(indicator),
                            )
                            .child(div().truncate().child(entry.item().label.clone())),
                    )
                },
            )))
            .text_color(cx.theme().foreground)
    }

    fn inspector(&self, cx: &mut Context<Self>) -> Div {
        let theme = cx.theme();
        let selected = self.trace.show;
        let tabs = div()
            .flex()
            .gap_1()
            .children(
                [("Inspector", false), ("Ray tracer", true)].map(|(label, show)| {
                    Button::new(label)
                        .small()
                        .ghost()
                        .label(label)
                        .icon(if show {
                            IconName::Settings2
                        } else {
                            IconName::Inspector
                        })
                        .tooltip(if show {
                            "Configure the waveguide colour trace"
                        } else {
                            "Inspect the selected optic"
                        })
                        .selected(selected == show)
                        .on_click(cx.listener(move |viewer, _, _, cx| {
                            viewer.trace.show = show;
                            cx.notify();
                        }))
                }),
            );
        let finish = |panel: Stateful<Div>| {
            div()
                .size_full()
                .flex()
                .flex_col()
                .child(tabs.flex_none().px_3().py_2())
                .child(div().flex_1().min_h_0().child(panel.overflow_y_scrollbar()))
        };
        let panel = div()
            .id("inspector")
            .size_full()
            .text_color(theme.foreground)
            .p_3()
            .flex()
            .flex_col()
            .gap_3();
        if selected {
            let toggle = Button::new("ray-display")
                .small()
                .outline()
                .label("Ray display")
                .icon(if self.ray_display_open {
                    IconName::ChevronUp
                } else {
                    IconName::ChevronDown
                })
                .tooltip("Show or hide ray overlay filters")
                .on_click(cx.listener(|viewer, _, _, cx| {
                    viewer.ray_display_open = !viewer.ray_display_open;
                    cx.notify();
                }));
            return finish(
                panel
                    .child(div().flex_none().child(toggle))
                    .children(
                        self.ray_display_open
                            .then(|| div().flex_none().child(self.ray_panel(cx))),
                    )
                    .child(self.trace_form(cx).flex_none()),
            );
        }
        let Some(selection) = self.selection else {
            return finish(
                panel.child(
                    div()
                        .text_sm()
                        .text_color(theme.muted_foreground)
                        .child("Select an optical surface."),
                ),
            );
        };
        let Some(element) = self.scene.elements.get(selection.element) else {
            return finish(panel);
        };
        let panel = panel.child(
            div()
                .font_weight(FontWeight::SEMIBOLD)
                .child(element.name.clone()),
        );
        let mut details = DescriptionList::vertical().columns(1).bordered(false).item(
            "Role",
            role_name(element.role),
            1,
        );
        if let Some(face) = element.surfaces.get(selection.surface.unwrap_or(0)) {
            details = details.item("Surface", face.name.clone(), 1);
            if let Some(grating) = &face.grating
                && let Some(period) = grating.period_mm
            {
                details = details.item("Grating period (nm)", format!("{:.2}", period * 1.0e6), 1);
            }
        }
        if let Some(hit) = &self.picked {
            details = details
                .item("Hit point (mm)", coordinates(hit.point), 1)
                .item("Hit normal", coordinates(hit.normal), 1);
        }
        finish(panel.child(self.edit_form(cx).flex_none()).child(details))
    }

    pub(crate) fn status(&self, cx: &App) -> Div {
        div()
            .flex()
            .items_center()
            .gap_4()
            .text_xs()
            .bg(cx.theme().background)
            .w_full()
            .px_3()
            .py_1()
            .child(
                div()
                    .flex_1()
                    .text_color(cx.theme().muted_foreground)
                    .truncate()
                    .child(
                        self.message
                            .clone()
                            .unwrap_or_else(|| format!("{:.1} nm", self.wavelength_nm)),
                    ),
            )
            .child(div().child(format!("{:.2} ms", self.frame_ms)))
            .child(div().child(format!("{} triangles", self.triangles)))
            .child(div().child(format!(
                "{} rays · {} segments",
                self.ray_paths, self.ray_segments
            )))
    }
}

fn coordinates(point: Vec3) -> String {
    format!("{:.4}, {:.4}, {:.4}", point.x, point.y, point.z)
}

fn role_name(role: Role) -> &'static str {
    match role {
        Role::Lens => "Lens",
        Role::Mirror => "Mirror",
        Role::Stop => "Aperture stop",
        Role::Image => "Image plane",
        Role::Plate => "Waveguide plate",
        Role::InCoupler => "In-coupler",
        Role::Fold => "Fold grating",
        Role::OutCoupler => "Out-coupler",
        Role::Facet => "Facet",
        Role::Prism => "Prism interface",
        Role::Detector => "Detector",
        Role::Interface => "Optical interface",
    }
}
