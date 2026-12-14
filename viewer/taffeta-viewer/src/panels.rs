use gpui::*;
use gpui_component::button::{Button, ButtonVariants};
use gpui_component::description_list::DescriptionList;
use gpui_component::list::ListItem;
use gpui_component::resizable::{ResizablePanelGroup, h_resizable, resizable_panel};
use gpui_component::select::{SearchableVec, Select, SelectEvent, SelectState};
use gpui_component::tree::{TreeItem, TreeState, tree};
use gpui_component::{ActiveTheme, IndexPath, Selectable};
use taffeta_view::presets::Preset;
use taffeta_view::{Role, Vec3, ViewScene, ViewSurface};

use crate::{Design, Viewer};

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

#[derive(Clone, Copy)]
enum Orientation {
    Iso,
    Top,
    Side,
    AlongAxis,
}

impl Orientation {
    fn label(self) -> &'static str {
        match self {
            Self::Iso => "Iso",
            Self::Top => "Top",
            Self::Side => "Side",
            Self::AlongAxis => "Along axis",
        }
    }
}

impl Viewer {
    fn set_orientation(&mut self, orientation: Orientation) {
        let angles = match orientation {
            Orientation::Iso => (-1.0, 0.4),
            Orientation::Top => (0.0, std::f64::consts::FRAC_PI_2 - 0.001),
            Orientation::Side => (-std::f64::consts::FRAC_PI_2, 0.0),
            Orientation::AlongAxis => {
                let axis = self
                    .scene
                    .elements
                    .iter()
                    .flat_map(|e| &e.surfaces)
                    .next()
                    .map_or_else(Vec3::z, |s| s.surface.frame.axis());
                (axis.x.atan2(axis.z), axis.y.asin().clamp(-1.5698, 1.5698))
            }
        };
        (self.camera.yaw, self.camera.pitch) = angles;
        self.hovered = None;
    }

    pub(crate) fn toolbar(&self, cx: &mut Context<Self>) -> Div {
        let style = Button::new("fit").outline();
        let orientations = [
            Orientation::Iso,
            Orientation::Top,
            Orientation::Side,
            Orientation::AlongAxis,
        ];
        let views = div()
            .flex()
            .gap_1()
            .children(orientations.map(|orientation| {
                Button::new(orientation.label())
                    .ghost()
                    .label(orientation.label())
                    .on_click(cx.listener(move |viewer, _, _, cx| {
                        viewer.set_orientation(orientation);
                        cx.notify();
                    }))
            }));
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
                div()
                    .w(px(208.0))
                    .flex_none()
                    .child(Select::new(&self.preset_select).placeholder("Presets")),
            )
            .child(views)
            .child(
                style
                    .label("Fit all")
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.fit(viewer.viewport_bounds.size);
                        cx.notify();
                    })),
            )
            .child(
                Button::new("section")
                    .outline()
                    .label("Section")
                    .selected(self.options.section.is_some())
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.toggle_section();
                        cx.notify();
                    })),
            )
            .child(
                Button::new("rays")
                    .outline()
                    .label("Rays")
                    .selected(self.ray_controls.visible)
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.ray_controls.visible = !viewer.ray_controls.visible;
                        viewer.refresh_rays();
                        cx.notify();
                    })),
            )
            .children(self.colour_toggle(cx))
            .child(
                Button::new("screenshot")
                    .outline()
                    .label("Screenshot")
                    .on_click(cx.listener(|viewer, _, _, cx| {
                        viewer.save_toolbar_screenshot();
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
            .child(
                div()
                    .px_3()
                    .py_2()
                    .text_sm()
                    .font_weight(FontWeight::SEMIBOLD)
                    .child("System"),
            )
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

    fn inspector(&self, cx: &App) -> Stateful<Div> {
        let theme = cx.theme();
        let panel = div()
            .id("inspector")
            .size_full()
            .overflow_y_scroll()
            .text_color(theme.foreground)
            .p_3()
            .flex()
            .flex_col()
            .gap_3()
            .child(
                div()
                    .text_sm()
                    .font_weight(FontWeight::SEMIBOLD)
                    .child("Inspector"),
            );
        let Some(selection) = self.selection else {
            return panel.child(
                div()
                    .text_sm()
                    .text_color(theme.muted_foreground)
                    .child("Select an optical surface."),
            );
        };
        let Some(element) = self.scene.elements.get(selection.element) else {
            return panel;
        };
        let mut panel = panel.child(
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
            details = describe_surface(details, face, element.role, self.wavelength_nm);
        }
        if let Some(hit) = &self.picked {
            details = details
                .item("Hit point (mm)", coordinates(hit.point), 1)
                .item("Hit normal", coordinates(hit.normal), 1);
        }
        panel = panel.child(details);
        panel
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

fn describe_surface(
    mut list: DescriptionList,
    face: &ViewSurface,
    role: Role,
    wavelength_nm: f64,
) -> DescriptionList {
    let surface = &face.surface;
    let conic = surface.geometry.base_conic();
    let curvature = conic.map_or_else(
        || surface.geometry.paraxial_curvature(),
        |base| base.curvature,
    );
    let radius = if curvature == 0.0 {
        "Plane".into()
    } else {
        format!("{:.5} mm", curvature.recip())
    };
    list = list.item("Surface", face.name.clone(), 1).item(
        if conic.is_some() {
            "Radius"
        } else {
            "Paraxial radius"
        },
        radius,
        1,
    );
    if let Some(conic) = conic {
        list = list.item("Conic", format!("{:.5}", conic.conic_constant), 1);
    }
    for (name, coefficients) in [
        (
            "Even coefficients",
            surface.geometry.radial_coefficients().0,
        ),
        ("Odd coefficients", surface.geometry.radial_coefficients().1),
    ] {
        if !coefficients.is_empty() {
            list = list.item(
                name,
                coefficients
                    .iter()
                    .map(|value| format!("{value:.4e}"))
                    .collect::<Vec<_>>()
                    .join(", "),
                1,
            );
        }
    }
    if let Some(thickness) = face.thickness_mm {
        list = list.item("Thickness", format!("{thickness:.5} mm"), 1);
    }
    let index = face.material.n(wavelength_nm);
    let material = format!("{} · n = {index:.6}", face.material.name());
    let coating = surface
        .interaction
        .coating()
        .or(surface.coating.as_deref())
        .map_or("Bare", |coating| coating.name());
    list = list
        .item("Material", material, 1)
        .item("Coating", coating.to_owned(), 1)
        .item("Aperture", face.aperture_label(), 1);
    if let Some(grating) = &face.grating {
        if let Some(period) = grating.period_mm {
            list = list.item("Period", format!("{:.2} nm", period * 1.0e6), 1);
        }
        list = list.item(
            "Orders",
            grating
                .orders
                .iter()
                .map(i32::to_string)
                .collect::<Vec<_>>()
                .join(", "),
            1,
        );
    }
    if role == Role::Facet {
        let tilt = surface
            .frame
            .axis()
            .z
            .abs()
            .clamp(0.0, 1.0)
            .acos()
            .to_degrees();
        list = list.item("Tilt from plate normal", format!("{tilt:.2}°"), 1);
    }
    if let Some(reflectance) = face.reflectance {
        list = list.item(
            "Reflectance at normal incidence",
            format!("{:.2}%", reflectance * 100.0),
            1,
        );
    }
    list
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
