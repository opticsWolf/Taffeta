use std::time::Duration;

use gpui::*;
use gpui_component::button::Button;
use gpui_component::input::{Input, InputEvent, InputState};
use gpui_component::select::{SearchableVec, Select, SelectEvent, SelectState};
use gpui_component::{ActiveTheme, Disableable, IconName, IndexPath, Sizable};
use taffeta_view::ViewScene;
use taffeta_view::editing::{FieldValue, Parameter, material_names};

use crate::{
    Viewer,
    panels::{self, Selection},
    trace_ui::row,
};

#[derive(Default)]
pub(crate) struct Inspector {
    selected: Option<Selection>,
    fields: Vec<(FieldValue, EditControl)>,
    error: Option<String>,
    debounce: Option<Task<()>>,
}

type MaterialSelect = SearchableVec<SharedString>;

enum EditControl {
    Text(Entity<InputState>),
    Vector([Entity<InputState>; 3]),
    Material(Entity<SelectState<MaterialSelect>>),
}

impl Viewer {
    pub(crate) fn sync_inspector(&mut self, window: &mut Window, cx: &mut Context<Self>) {
        if self.edits.selected == self.selection {
            return;
        }
        self.edits.selected = self.selection;
        self.edits.fields.clear();
        self.edits.error = None;
        let Some(selection) = self.selection else {
            return;
        };
        let Some(face) = self
            .scene
            .elements
            .get(selection.element)
            .and_then(|element| element.surfaces.get(selection.surface.unwrap_or(0)))
        else {
            return;
        };
        self.edits.fields = self
            .model
            .current()
            .fields(face)
            .into_iter()
            .map(|field| {
                let parameter = field.parameter;
                let control = if matches!(parameter, Parameter::Material | Parameter::BackMaterial)
                    && field.disabled.is_none()
                {
                    let mut names: Vec<SharedString> =
                        material_names().into_iter().map(Into::into).collect();
                    let index = names
                        .iter()
                        .position(|name| name.as_ref() == field.text)
                        .unwrap_or_else(|| {
                            names.insert(0, field.text.clone().into());
                            0
                        });
                    let input = cx.new(|cx| {
                        SelectState::new(
                            SearchableVec::new(names),
                            Some(IndexPath::new(index)),
                            window,
                            cx,
                        )
                        .searchable(true)
                    });
                    cx.subscribe_in(
                        &input,
                        window,
                        move |viewer, _, event: &SelectEvent<MaterialSelect>, window, cx| {
                            if let SelectEvent::Confirm(Some(name)) = event
                                && viewer.selection == Some(selection)
                            {
                                viewer.apply_edit(selection, parameter, name.as_ref(), window, cx);
                            }
                        },
                    )
                    .detach();
                    EditControl::Material(input)
                } else if matches!(parameter, Parameter::Position | Parameter::Rotation) {
                    let mut values = field.text.split_whitespace();
                    let inputs = std::array::from_fn(|_| {
                        let initial = values.next().unwrap_or("").to_owned();
                        cx.new(|cx| InputState::new(window, cx).default_value(initial))
                    });
                    for input in &inputs {
                        let inputs = inputs.clone();
                        cx.subscribe_in(
                            input,
                            window,
                            move |viewer, _, event: &InputEvent, window, cx| {
                                if matches!(event, InputEvent::PressEnter { .. })
                                    && viewer.selection == Some(selection)
                                {
                                    let value = inputs
                                        .each_ref()
                                        .map(|input| input.read(cx).value().to_string())
                                        .join(" ");
                                    viewer.apply_edit(selection, parameter, &value, window, cx);
                                }
                            },
                        )
                        .detach();
                    }
                    EditControl::Vector(inputs)
                } else {
                    let input =
                        cx.new(|cx| InputState::new(window, cx).default_value(field.text.clone()));
                    cx.subscribe_in(
                        &input,
                        window,
                        move |viewer, input, event: &InputEvent, window, cx| {
                            if matches!(event, InputEvent::PressEnter { .. })
                                && viewer.selection == Some(selection)
                            {
                                let value = input.read(cx).value();
                                viewer.apply_edit(selection, parameter, &value, window, cx);
                            }
                        },
                    )
                    .detach();
                    EditControl::Text(input)
                };
                (field, control)
            })
            .collect();
    }

    pub(crate) fn edit_form(&self, cx: &mut Context<Self>) -> Div {
        let buttons =
            div()
                .flex()
                .gap_1()
                .child(
                    Button::new("optic-undo")
                        .small()
                        .outline()
                        .label("Undo")
                        .icon(IconName::Undo2)
                        .tooltip("Restore the previous optical prescription")
                        .disabled(self.model.previous().is_none())
                        .on_click(cx.listener(|viewer, _, window, cx| {
                            viewer.restore_optic(false, window, cx)
                        })),
                )
                .child(
                    Button::new("optic-redo")
                        .small()
                        .outline()
                        .label("Redo")
                        .icon(IconName::Redo2)
                        .tooltip("Reapply the next edit to the optical prescription")
                        .disabled(self.model.next_snapshot().is_none())
                        .on_click(cx.listener(|viewer, _, window, cx| {
                            viewer.restore_optic(true, window, cx)
                        })),
                );
        div()
            .flex()
            .flex_col()
            .gap_2()
            .child(buttons)
            .child(
                div()
                    .text_xs()
                    .text_color(cx.theme().muted_foreground)
                    .child("Press Enter to apply a field."),
            )
            .children(self.edits.error.as_ref().map(|message| {
                div()
                    .text_sm()
                    .text_color(cx.theme().danger)
                    .child(message.clone())
            }))
            .children(self.edits.fields.iter().map(|(value, input)| {
                let field = match input {
                    EditControl::Text(input) => Input::new(input)
                        .small()
                        .disabled(value.disabled.is_some())
                        .into_any_element(),
                    EditControl::Material(input) => Select::new(input).small().into_any_element(),
                    EditControl::Vector(inputs) => {
                        div()
                            .grid()
                            .grid_cols(3)
                            .gap_1()
                            .children(["X", "Y", "Z"].into_iter().zip(inputs).map(
                                |(axis, input)| {
                                    div().min_w_0().flex().flex_col().gap_1().child(axis).child(
                                        Input::new(input)
                                            .small()
                                            .disabled(value.disabled.is_some()),
                                    )
                                },
                            ))
                            .into_any_element()
                    }
                };
                row(
                    value.parameter.label(),
                    value.disabled.unwrap_or(value.help),
                    field,
                )
            }))
    }

    fn apply_edit(
        &mut self,
        selection: Selection,
        parameter: Parameter,
        value: &str,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        self.edits.error = self
            .update_optic(selection, parameter, value, window, cx)
            .err();
        cx.notify();
    }

    fn update_optic(
        &mut self,
        selection: Selection,
        parameter: Parameter,
        value: &str,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Result<(), String> {
        let element = self
            .scene
            .elements
            .get(selection.element)
            .ok_or("Select an optic.")?;
        let face = element
            .surfaces
            .get(selection.surface.unwrap_or(0))
            .ok_or("Select an optical surface.")?;
        let model = self.model.current();
        if model
            .fields(face)
            .into_iter()
            .any(|field| field.parameter == parameter && field.text == value.trim())
        {
            return Ok(());
        }
        let component = if selection.surface.is_none() {
            element
                .surfaces
                .iter()
                .map(|face| face.source_index)
                .collect()
        } else {
            Vec::new()
        };
        let (candidate, scene) = model
            .edit(face, &component, parameter, value)
            .map_err(|error| error.to_string())?;
        self.model.commit(candidate);
        self.install_edited_scene(scene, window, cx);
        Ok(())
    }

    fn restore_optic(&mut self, redo: bool, window: &mut Window, cx: &mut Context<Self>) {
        let candidate = if redo {
            self.model.next_snapshot()
        } else {
            self.model.previous()
        };
        let Some(candidate) = candidate else {
            return;
        };
        match candidate.view() {
            Ok(scene) => {
                if redo {
                    self.model.redo();
                } else {
                    self.model.undo();
                }
                self.install_edited_scene(scene, window, cx);
            }
            Err(error) => {
                self.edits.error = Some(error.to_string());
                cx.notify();
            }
        }
    }

    fn install_edited_scene(
        &mut self,
        scene: ViewScene,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        let locator = self.selection.and_then(|selection| {
            let face = self
                .scene
                .elements
                .get(selection.element)?
                .surfaces
                .get(selection.surface.unwrap_or(0))?;
            Some((face.source_index, face.region, selection.surface.is_some()))
        });
        self.triangles = scene
            .elements
            .iter()
            .map(|object| object.mesh.triangles.len())
            .sum();
        self.viewport.set_scene(&scene);
        self.scene = scene;
        self.picked = None;
        self.tree_items = panels::tree_items(&self.name, &self.scene);
        let selection = locator.and_then(|(id, region, individual)| {
            self.scene
                .elements
                .iter()
                .enumerate()
                .find_map(|(element, part)| {
                    let surface = part
                        .surfaces
                        .iter()
                        .position(|face| face.source_index == id && face.region == region)?;
                    Some(Selection {
                        element,
                        surface: individual.then_some(surface),
                    })
                })
        });
        self.tree
            .update(cx, |tree, cx| tree.set_items(self.tree_items.clone(), cx));
        self.select_surface(selection, cx);
        self.edits.selected = None;
        self.edits.fields.clear();
        self.edits.error = None;
        self.options.section = self.options.section.map(|_| self.section_from_eye());
        self.clear_view_hover();
        self.viewport.set_rays(&[]);
        self.ray_paths = 0;
        self.ray_segments = 0;
        self.invalidate_views();
        self.colour.cancel();
        self.message = Some("Updating ray paths…".into());
        let model = self.model.current().clone();
        self.edits.debounce = Some(cx.spawn_in(window, async move |viewer, cx| {
            cx.background_executor()
                .timer(Duration::from_millis(300))
                .await;
            let _ = cx.update(|window, cx| {
                viewer.update(cx, |viewer, cx| viewer.start_colour(window, cx))
            });
            let traced = cx
                .background_executor()
                .spawn(async move { model.trace().map_err(|error| error.to_string()) })
                .await;
            let _ = cx.update(|_, cx| {
                viewer.update(cx, |viewer, cx| {
                    match traced {
                        Ok(rays) => {
                            viewer.ray_controls.replace(rays, viewer.wavelength_nm);
                            viewer.message = None;
                        }
                        Err(error) => {
                            viewer
                                .ray_controls
                                .replace(Default::default(), viewer.wavelength_nm);
                            viewer.message = Some(format!("Ray trace: {error}"));
                        }
                    }
                    viewer.refresh_rays();
                    cx.notify();
                })
            });
        }));
        cx.notify();
    }
}
