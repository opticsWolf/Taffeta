use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::button::{Button, ButtonVariants};
use gpui_component::input::{Input, InputEvent, InputState};
use gpui_component::menu::{DropdownMenu, PopupMenuItem};
use gpui_component::{ActiveTheme, Disableable, Icon, IconName, Selectable, Sizable};
use taffeta_view::colour::SourceSpectrum;
use taffeta_view::preferences::ConfigDocument;
use taffeta_view::sources::{Channel, CustomSource, Source, SourceLibrary};

use crate::{Viewer, colour_ui::spectrum_card, style, trace_ui::row};

pub(crate) struct SourcePanel {
    pub(crate) open: bool,
    library: SourceLibrary,
    selected: Source,
    draft: Option<CustomSource>,
    name: Entity<InputState>,
    channels: [[Entity<InputState>; 4]; 3],
    shift: Entity<InputState>,
    preview: Result<SourceSpectrum, String>,
    message: Option<String>,
}

impl SourcePanel {
    pub(crate) fn new(source: Source, window: &mut Window, cx: &mut Context<Viewer>) -> Self {
        let (library, message) = match SourceLibrary::load() {
            Ok(library) => (library, None),
            Err(error) => (SourceLibrary::default(), Some(format!("Sources: {error}"))),
        };
        let mut input = |placeholder: &'static str| {
            let input = cx.new(|cx| InputState::new(window, cx).placeholder(placeholder));
            cx.subscribe(&input, |viewer, _, event: &InputEvent, cx| {
                if matches!(event, InputEvent::Change) && viewer.sources.draft.is_some() {
                    viewer.sources.refresh_preview(cx);
                    cx.notify();
                }
            })
            .detach();
            input
        };
        let preview = source.spectrum().map_err(|error| error.to_string());
        let mut state = Self {
            open: false,
            library,
            selected: source.clone(),
            draft: None,
            name: input("Source name"),
            channels: std::array::from_fn(|_| {
                std::array::from_fn(|i| input(if i == 2 { "Optional" } else { "" }))
            }),
            shift: input(""),
            preview,
            message,
        };
        state.select(source, window, cx);
        state
    }

    fn select(&mut self, source: Source, window: &mut Window, cx: &mut Context<Viewer>) {
        self.draft = match &source {
            Source::Custom(_, model) => Some(model.clone()),
            _ => None,
        };
        self.name.update(cx, |input, cx| {
            input.set_value(source.label().to_owned(), window, cx)
        });
        self.selected = source;
        self.populate(window, cx);
    }

    fn populate(&mut self, window: &mut Window, cx: &mut Context<Viewer>) {
        let read_only = self.read_only_rgb();
        match self.draft.as_ref().or(read_only.as_ref()) {
            Some(CustomSource::Rgb(channels)) => {
                for (channel, inputs) in channels.iter().zip(&self.channels) {
                    let values = [
                        channel.peak_nm.to_string(),
                        channel.fwhm_nm.to_string(),
                        channel
                            .red_fwhm_nm
                            .map_or_else(String::new, |width| width.to_string()),
                        channel.power.to_string(),
                    ];
                    for (input, value) in inputs.iter().zip(values) {
                        input.update(cx, |input, cx| input.set_value(value, window, cx));
                    }
                }
            }
            Some(CustomSource::Tabulated { shift_nm, .. }) => {
                self.shift.update(cx, |input, cx| {
                    input.set_value(shift_nm.to_string(), window, cx)
                });
            }
            None => (),
        }
        self.refresh_preview(cx);
    }

    fn read_only_rgb(&self) -> Option<CustomSource> {
        if matches!(self.selected, Source::Led | Source::Laser) {
            self.selected.editable_copy().ok()
        } else {
            None
        }
    }

    fn read_draft(&self, cx: &App) -> Result<CustomSource, String> {
        let draft = self
            .draft
            .as_ref()
            .ok_or("Duplicate a catalogue entry to edit it.")?;
        let numeric = |input: &Entity<InputState>, label: &str| {
            input
                .read(cx)
                .value()
                .trim()
                .parse::<f64>()
                .map_err(|_| format!("Enter a number for {label}."))
        };
        match draft {
            CustomSource::Rgb(channels) => {
                let mut channels = *channels;
                for (channel, [peak, width, red, power]) in channels.iter_mut().zip(&self.channels)
                {
                    *channel = Channel {
                        peak_nm: numeric(peak, "peak wavelength")?,
                        fwhm_nm: numeric(width, "FWHM")?,
                        red_fwhm_nm: (!red.read(cx).value().trim().is_empty())
                            .then(|| numeric(red, "red-side FWHM"))
                            .transpose()?,
                        power: numeric(power, "relative power")?,
                    };
                }
                Ok(CustomSource::Rgb(channels))
            }
            CustomSource::Tabulated { points, .. } => Ok(CustomSource::Tabulated {
                points: points.clone(),
                shift_nm: numeric(&self.shift, "the wavelength shift")?,
            }),
        }
    }

    fn refresh_preview(&mut self, cx: &App) {
        self.preview = if self.draft.is_some() {
            self.read_draft(cx).and_then(|draft| {
                Source::Custom(String::new(), draft)
                    .spectrum()
                    .map_err(|error| error.to_string())
            })
        } else {
            self.selected.spectrum().map_err(|error| error.to_string())
        };
    }

    fn next_name(&self, prefix: &str) -> String {
        let mut name = prefix.to_owned();
        let mut count = 2;
        while self.library.entries.contains_key(&name) {
            name = format!("{prefix} {count}");
            count += 1;
        }
        name
    }

    pub(crate) fn new_rgb_draft(&mut self, window: &mut Window, cx: &mut Context<Viewer>) {
        let name = self.next_name("RGB source");
        self.select(Source::Custom(name, CustomSource::default()), window, cx);
    }
}

impl Viewer {
    pub(crate) fn source_toggle(&self, cx: &mut Context<Self>) -> Button {
        Button::new("source-editor")
            .small()
            .outline()
            .label("Sources")
            .icon(IconName::Settings2)
            .tooltip("Open the light-source editor")
            .selected(self.sources.open)
            .on_click(cx.listener(|viewer, _, _, cx| {
                viewer.sources.open = !viewer.sources.open;
                viewer.hero.open = false;
                viewer.dock_maximized = false;
                cx.notify();
            }))
    }

    pub(crate) fn source_menu(
        &self,
        id: &'static str,
        editing: bool,
        cx: &Context<Self>,
    ) -> impl IntoElement {
        let active = if editing {
            &self.sources.selected
        } else {
            &self.colour.source
        };
        let label = SharedString::from(active.label().to_owned());
        let custom: Vec<_> = self
            .sources
            .library
            .entries
            .iter()
            .map(|(name, model)| Source::Custom(name.clone(), model.clone()))
            .collect();
        let entity = cx.entity().downgrade();
        Button::new(id)
            .small()
            .outline()
            .label(label)
            .dropdown_caret(true)
            .tooltip(if editing {
                "Choose a source to inspect or edit"
            } else {
                "Choose the spectrum to trace"
            })
            .dropdown_menu(move |mut menu, _, _| {
                menu = menu.label("Catalogue");
                for (index, source) in Source::catalogue()
                    .chain(custom.iter().cloned())
                    .enumerate()
                {
                    if index == Source::catalogue().count() {
                        menu = menu.separator().label("Custom sources");
                    }
                    let label = source.label().to_owned();
                    let entity = entity.clone();
                    menu = menu.item(PopupMenuItem::new(label).on_click(move |_, window, cx| {
                        let _ = entity.update(cx, |viewer, cx| {
                            if editing {
                                viewer.sources.select(source.clone(), window, cx);
                                viewer.sources.message = None;
                            } else if viewer.colour.source != source {
                                viewer.colour.source = source.clone();
                                viewer.start_colour(window, cx);
                            }
                            cx.notify();
                        });
                    }));
                }
                menu
            })
    }

    pub(crate) fn source_editor(&self, cx: &mut Context<Self>) -> Stateful<Div> {
        let editor = &self.sources;
        let editing = editor.draft.is_some();
        let saved = matches!(editor.selected, Source::Custom(..))
            && editor.library.entries.contains_key(editor.selected.label());
        let controls = div().flex().flex_wrap().gap_1().children(
            [
                ("Add RGB", "Start a custom three-channel source", false),
                ("Duplicate", "Make an editable copy of this spectrum", false),
                ("Save", "Save changes to the custom source", !editing),
                (
                    "Remove",
                    "Remove this source from your custom library",
                    !saved,
                ),
                (
                    "Use in trace",
                    "Use the draft spectrum for this trace. Save to keep it in your library.",
                    editor.preview.is_err(),
                ),
            ]
            .map(|(action, help, disabled)| {
                Button::new(action)
                    .small()
                    .outline()
                    .label(action)
                    .icon(match action {
                        "Add RGB" => IconName::Plus,
                        "Duplicate" => IconName::Copy,
                        "Remove" => IconName::Delete,
                        _ => IconName::Check,
                    })
                    .tooltip(help)
                    .disabled(disabled)
                    .on_click(cx.listener(move |viewer, _, window, cx| {
                        viewer.sources.message = viewer.source_action(action, window, cx).err();
                        cx.notify();
                    }))
            }),
        );
        let mut fields = div().flex().flex_col().gap_2().child(row(
            "Name",
            "Name of the custom catalogue entry",
            Input::new(&editor.name).small().disabled(!editing),
        ));
        let read_only = editor.read_only_rgb();
        match editor.draft.as_ref().or(read_only.as_ref()) {
            Some(CustomSource::Rgb(_)) => {
                for (i, label) in ["Red channel", "Green channel", "Blue channel"]
                    .into_iter()
                    .enumerate()
                {
                    let [peak, width, red, power] = &editor.channels[i];
                    fields = fields.child(div().id(label).child(style::pane_header(label, cx)).child(
                        div().grid().grid_cols(2).gap_2()
                            .child(row("Peak (nm)", "Peak wavelength, 1–2000 nm", Input::new(peak).small().disabled(!editing)))
                            .child(row("FWHM (nm)", "Full width at half maximum, 0.01–500 nm", Input::new(width).small().disabled(!editing)))
                            .child(row("Long-wave FWHM (nm)", "Optional long-wavelength half of the asymmetric LED profile. Leave blank for a symmetric Gaussian.", Input::new(red).small().disabled(!editing)))
                            .child(row("Relative power", "Integrated channel power, 0–1000000. Zero disables a channel.", Input::new(power).small().disabled(!editing)))
                    ));
                }
            }
            Some(CustomSource::Tabulated { .. }) => {
                fields = fields.child(row(
                    "Wavelength shift (nm)",
                    "Offset applied to every sample, −200 to 200 nm",
                    Input::new(&editor.shift).small(),
                ));
            }
            None => {
                fields = fields.child(
                    div()
                        .text_sm()
                        .text_color(cx.theme().muted_foreground)
                        .child("Catalogue source · read-only"),
                );
            }
        }
        let preview = match &editor.preview {
            Ok(spectrum) => spectrum_card(spectrum, cx),
            Err(error) => div()
                .text_sm()
                .text_color(cx.theme().danger)
                .child(error.clone()),
        };
        let section = |name, catalogue: bool, sources: Vec<Source>| {
            div()
                .flex()
                .flex_col()
                .child(style::pane_header(name, cx))
                .children(sources.into_iter().enumerate().map(|(index, source)| {
                    let selected = source == editor.selected;
                    Button::new((name, index))
                        .xsmall()
                        .ghost()
                        .w_full()
                        .label(source.label().to_owned())
                        .when(catalogue, |button| {
                            button.icon(Icon::default().path(style::LOCK_ICON))
                        })
                        .tooltip(if catalogue {
                            "Catalogue source. Duplicate to edit."
                        } else {
                            "Editable custom source"
                        })
                        .selected(selected)
                        .on_click(cx.listener(move |viewer, _, window, cx| {
                            viewer.sources.select(source.clone(), window, cx);
                            viewer.sources.message = None;
                            cx.notify();
                        }))
                }))
        };
        let list = div()
            .id("source-library")
            .w(px(177.0))
            .flex_none()
            .h_full()
            .overflow_y_scroll()
            .border_r_1()
            .border_color(cx.theme().border)
            .child(section(
                "Custom sources",
                false,
                editor
                    .library
                    .entries
                    .iter()
                    .map(|(name, model)| Source::Custom(name.clone(), model.clone()))
                    .collect(),
            ))
            .child(section("Catalogue", true, Source::catalogue().collect()));
        div()
            .id("source-editor-pane")
            .size_full()
            .flex()
            .child(list)
            .child(
                div()
                    .id("source-fields")
                    .flex_1()
                    .min_w_0()
                    .h_full()
                    .overflow_scroll()
                    .flex()
                    .flex_col()
                    .child(
                        div()
                            .p_3()
                            .flex()
                            .flex_col()
                            .gap_3()
                            .child(controls)
                            .children(editor.message.as_ref().map(|message| {
                                div()
                                    .text_color(cx.theme().danger)
                                    .text_sm()
                                    .child(message.clone())
                            }))
                            .child(
                                div()
                                    .flex()
                                    .flex_wrap()
                                    .items_start()
                                    .gap_4()
                                    .child(fields.w(px(310.0)))
                                    .child(preview),
                            ),
                    ),
            )
    }

    fn source_action(
        &mut self,
        action: &str,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Result<(), String> {
        let editor = &mut self.sources;
        match action {
            "Add RGB" | "Duplicate" => {
                if action == "Add RGB" {
                    editor.new_rgb_draft(window, cx);
                } else {
                    let name = editor.next_name(&format!("{} copy", editor.selected.label()));
                    let model = if editor.draft.is_some() {
                        editor.read_draft(cx)?
                    } else {
                        editor
                            .selected
                            .editable_copy()
                            .map_err(|error| error.to_string())?
                    };
                    editor.select(Source::Custom(name, model), window, cx);
                }
            }
            "Save" => {
                let name = editor.name.read(cx).value().trim().to_owned();
                if name.is_empty() || name.len() > 80 {
                    return Err("Enter a source name of 1–80 bytes.".into());
                }
                let model = editor.read_draft(cx)?;
                model.spectral().map_err(|error| error.to_string())?;
                let previous = editor.selected.label();
                if editor.library.entries.contains_key(&name) && previous != name {
                    return Err("That custom source name is already in use.".into());
                }
                let mut library = SourceLibrary {
                    entries: editor.library.entries.clone(),
                };
                library.entries.remove(previous);
                library.entries.insert(name.clone(), model.clone());
                library.save().map_err(|error| error.to_string())?;
                editor.library = library;
                let retrace = self.colour.source == editor.selected;
                let source = Source::Custom(name, model);
                editor.select(source.clone(), window, cx);
                if retrace {
                    self.colour.source = source;
                    self.start_colour(window, cx);
                }
            }
            "Remove" => {
                let Source::Custom(name, _) = &editor.selected else {
                    return Err("Catalogue entries are read-only.".into());
                };
                let mut library = SourceLibrary {
                    entries: editor.library.entries.clone(),
                };
                library
                    .entries
                    .remove(name)
                    .ok_or("This source has not been saved.")?;
                library.save().map_err(|error| error.to_string())?;
                editor.library = library;
                let retrace = self.colour.source == editor.selected;
                editor.select(Source::D65, window, cx);
                if retrace {
                    self.colour.source = Source::D65;
                    self.start_colour(window, cx);
                }
            }
            "Use in trace" => {
                self.colour.source = if editor.draft.is_some() {
                    let model = editor.read_draft(cx)?;
                    model.spectral().map_err(|error| error.to_string())?;
                    let name = editor.name.read(cx).value().trim().to_owned();
                    Source::Custom(
                        if name.is_empty() {
                            "RGB draft".into()
                        } else {
                            name
                        },
                        model,
                    )
                } else {
                    editor.selected.clone()
                };
                editor.open = false;
                self.colour.open = self.preset.is_some_and(|preset| {
                    !taffeta_view::colour::Estimator::choices(preset).is_empty()
                });
                self.start_colour(window, cx);
            }
            _ => return Err("Unknown source action.".into()),
        }
        Ok(())
    }
}
