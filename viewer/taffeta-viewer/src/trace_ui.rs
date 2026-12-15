use std::time::Duration;

use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::button::{Button, ButtonVariants};
use gpui_component::input::{Input, InputEvent, InputState};
use gpui_component::menu::{DropdownMenu, PopupMenuItem};
use gpui_component::tooltip::Tooltip;
use gpui_component::{ActiveTheme, Disableable, Sizable};
use taffeta_view::colour::Estimator;
use taffeta_view::config::{
    Branching, Control, ControlVariate, Domain, Merge, Settings, Solver, TracePresets,
};
use taffeta_view::preferences::ConfigDocument;

use crate::Viewer;

struct Number {
    control: Control,
    title: &'static str,
    help: &'static str,
    read: fn(&Settings) -> String,
    write: fn(&mut Settings, &str) -> bool,
}

macro_rules! number {
    ($control:ident, $title:literal, $help:literal, $field:ident) => {
        Number {
            control: Control::$control,
            title: $title,
            help: $help,
            read: |s| {
                let text = s.$field.to_string();
                if Control::$control != Control::Seed {
                    let value = s.$field as f64;
                    if value != 0.0 && !(0.001..1e5).contains(&value.abs()) {
                        return format!("{:e}", s.$field);
                    }
                }
                text
            },
            write: |s, text| match text
                .trim()
                .parse()
                .ok()
                .or_else(|| integer_exponent(text.trim())?.to_string().parse().ok())
            {
                Some(value) => {
                    s.$field = value;
                    true
                }
                None => false,
            },
        }
    };
}

fn integer_exponent(text: &str) -> Option<u64> {
    let (mantissa, exponent) = text.split_once(['e', 'E'])?;
    let (whole, fractional) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let value = format!("{whole}{fractional}").parse::<u64>().ok()?;
    let exponent = exponent
        .parse::<i32>()
        .ok()?
        .checked_sub(i32::try_from(fractional.len()).ok()?)?;
    let scale = 10_u64.checked_pow(exponent.unsigned_abs())?;
    if exponent >= 0 {
        value.checked_mul(scale)
    } else {
        value.is_multiple_of(scale).then_some(value / scale)
    }
}

const NUMBERS: [Number; 8] = [
    number!(
        Rays,
        "Launches / nodes",
        "Ray launches per batch, 1–16384, or beam quadrature nodes, 1–1024. A hero run allows up to 131072 total launches.",
        rays
    ),
    number!(
        Seed,
        "Seed",
        "Unsigned 64-bit sampling and branching seed",
        seed
    ),
    number!(
        Cutoff,
        "Energy cutoff",
        "Energy threshold, 0–1. Beam cutoff is relative to launch energy.",
        cutoff
    ),
    number!(Depth, "Max depth", "Interactions per branch, 1–1024", depth),
    number!(
        Interactions,
        "Max interactions",
        "Interactions per engine trace, 1–10000000",
        interactions
    ),
    number!(
        Window,
        "Weight window",
        "Weight ratio, 1–100. Enter 0 to turn off. Typical ratio is 5.",
        window
    ),
    number!(
        MinNm,
        "Wavelength / min (nm)",
        "Fixed wavelength or lower band bound, 1–100000 nm",
        min_nm
    ),
    number!(
        MaxNm,
        "Band max (nm)",
        "Upper wavelength bound, above the minimum and at most 100000 nm",
        max_nm
    ),
];

pub(crate) struct TracePanel {
    pub(crate) settings: Settings,
    pub(crate) explicit: bool,
    pub(crate) show: bool,
    numbers: [Entity<InputState>; NUMBERS.len()],
    presets: TracePresets,
    name: Entity<InputState>,
    selected: Option<String>,
    loaded: Option<String>,
    error: Option<String>,
    debounce: Option<Task<()>>,
}

impl TracePanel {
    pub(crate) fn seed_field(&self) -> impl IntoElement {
        row(
            "Hero seed",
            "Unsigned 64-bit sampling and branching seed",
            Input::new(&self.numbers[1]).small(),
        )
    }

    pub(crate) fn new(window: &mut Window, cx: &mut Context<Viewer>) -> Self {
        let settings = Settings::default();
        let (presets, error) = match TracePresets::load() {
            Ok(presets) => (presets, None),
            Err(error) => (
                TracePresets::default(),
                Some(format!("Trace presets: {error}")),
            ),
        };
        let numbers = std::array::from_fn(|i| {
            let desc = &NUMBERS[i];
            let input =
                cx.new(|cx| InputState::new(window, cx).default_value((desc.read)(&settings)));
            cx.subscribe_in(
                &input,
                window,
                move |viewer, input, event: &InputEvent, window, cx| {
                    if matches!(event, InputEvent::Change)
                        && viewer.trace.settings.disabled(desc.control).is_none()
                    {
                        let mut settings = viewer.trace.settings.clone();
                        if (desc.write)(&mut settings, &input.read(cx).value()) {
                            if settings != viewer.trace.settings || viewer.trace.error.is_some() {
                                viewer.apply_trace(settings, window, cx);
                            }
                        } else {
                            viewer.trace.debounce = None;
                            viewer.trace.error =
                                Some(format!("{} requires a number. {}", desc.title, desc.help));
                            cx.notify();
                        }
                    }
                },
            )
            .detach();
            input
        });
        Self {
            settings,
            explicit: false,
            show: false,
            numbers,
            presets,
            error,
            name: cx.new(|cx| InputState::new(window, cx).placeholder("Preset name")),
            selected: None,
            loaded: None,
            debounce: None,
        }
    }

    fn read_form(&self, mut settings: Settings, cx: &App) -> Result<Settings, String> {
        for (desc, input) in NUMBERS.iter().zip(&self.numbers) {
            if settings.disabled(desc.control).is_none()
                && !(desc.write)(&mut settings, &input.read(cx).value())
            {
                return Err(format!("{} requires a number. {}", desc.title, desc.help));
            }
        }
        settings.validate()?;
        Ok(settings)
    }

    fn set_form(&mut self, settings: Settings, window: &mut Window, cx: &mut Context<Viewer>) {
        self.settings = settings;
        for (desc, input) in NUMBERS.iter().zip(&self.numbers) {
            let value = (desc.read)(&self.settings);
            input.update(cx, |input, cx| input.set_value(value, window, cx));
        }
    }
}

impl Viewer {
    pub(crate) fn apply_trace(
        &mut self,
        settings: Settings,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) {
        let settings = match self.trace.read_form(settings, cx) {
            Ok(settings) => settings,
            Err(error) => {
                self.trace.debounce = None;
                self.trace.error = Some(error);
                cx.notify();
                return;
            }
        };
        self.trace.settings = settings;
        self.trace.explicit = true;
        self.trace.error = None;
        self.colour.cancel();
        self.trace.debounce = Some(cx.spawn_in(window, async move |viewer, cx| {
            cx.background_executor()
                .timer(Duration::from_millis(300))
                .await;
            let _ = cx.update(|window, cx| {
                viewer.update(cx, |viewer, cx| viewer.start_colour(window, cx))
            });
        }));
        cx.notify();
    }

    pub(crate) fn trace_form(&self, cx: &mut Context<Self>) -> Div {
        let state = &self.trace;
        let settings = &state.settings;
        let is_hero = settings.solver == Solver::Hero;
        let branching = if is_hero && settings.branching != Branching::Deterministic {
            Branching::Plain
        } else {
            settings.branching
        };
        let enabled = self
            .preset
            .is_some_and(|preset| !Estimator::choices(preset).is_empty());
        let unavailable = (!enabled).then_some("Choose a supported planar waveguide preset.");
        let disabled_reason = |control| unavailable.or_else(|| settings.disabled(control));
        let context = if !state.explicit {
            format!(
                "{} · optical preset defaults",
                self.preset.map_or("Current design", |p| p.label())
            )
        } else if let Some((name, saved)) = state
            .loaded
            .as_ref()
            .and_then(|name| state.presets.entries.get_key_value(name))
        {
            format!(
                "{name} · {}",
                if saved == settings {
                    "saved settings"
                } else {
                    "modified"
                }
            )
        } else {
            let solver = Solver::OPTIONS
                .iter()
                .find(|(solver, _)| *solver == settings.solver)
                .map_or("Solver", |(_, label)| *label);
            format!(
                "{solver} · {}",
                if *settings == Settings::defaults(settings.solver) {
                    "library defaults"
                } else {
                    "modified settings"
                }
            )
        };
        let status = self.trace_progress().unwrap_or_else(|| {
            if !enabled {
                "Choose a planar waveguide preset".into()
            } else if state.error.is_some() {
                "Check the settings below".into()
            } else {
                "Ready".into()
            }
        });
        let warning = state
            .error
            .as_deref()
            .or_else(|| self.colour.error())
            .map(|message| {
                div()
                    .text_sm()
                    .text_color(cx.theme().danger)
                    .child(message.to_owned())
            });
        let selected = state
            .selected
            .as_deref()
            .unwrap_or("Choose preset")
            .to_owned();
        let presets: Vec<_> = state.presets.entries.keys().cloned().collect();
        let empty = presets.is_empty();
        let entity = cx.entity().downgrade();
        let stored_presets = Button::new("trace-presets")
            .small()
            .outline()
            .label(selected)
            .dropdown_caret(true)
            .tooltip("Choose a saved trace configuration")
            .disabled(presets.is_empty())
            .dropdown_menu(move |menu, _, _| {
                presets.iter().fold(menu, |menu, name| {
                    let entity = entity.clone();
                    let name = name.clone();
                    menu.item(
                        PopupMenuItem::new(name.clone()).on_click(move |_, window, cx| {
                            let _ = entity.update(cx, |viewer, cx| {
                                viewer.trace.selected = Some(name.clone());
                                viewer.trace.name.update(cx, |input, cx| {
                                    input.set_value(name.clone(), window, cx)
                                });
                                cx.notify();
                            });
                        }),
                    )
                })
            });
        let fields = NUMBERS.iter().zip(&state.numbers).map(|(desc, input)| {
            let disabled = unavailable.or_else(|| settings.disabled(desc.control));
            row(
                desc.title,
                disabled.unwrap_or(desc.help),
                Input::new(input).small().disabled(disabled.is_some()),
            )
        });
        let fields = div().grid().grid_cols(2).gap_2().children(fields);
        div()
            .flex()
            .flex_col()
            .gap_2()
            .children(warning)
            .child(
                div()
                    .text_xs()
                    .text_color(cx.theme().muted_foreground)
                    .child(format!("{context} · {status}")),
            )
            .child(
                div()
                    .flex()
                    .flex_wrap()
                    .gap_1()
                    .child(crate::style::hint(
                        "trace-run-help",
                        unavailable.unwrap_or("Run the colour trace immediately"),
                        Button::new("trace-run")
                            .small()
                            .primary()
                            .label("Run")
                            .tooltip("Run the colour trace immediately")
                            .disabled(!enabled)
                            .on_click(cx.listener(|viewer, _, window, cx| {
                                viewer.trace.debounce = None;
                                match viewer.trace.read_form(viewer.trace.settings.clone(), cx) {
                                    Ok(settings) => {
                                        viewer.trace.settings = settings;
                                        viewer.trace.explicit = true;
                                        viewer.trace.error = None;
                                        viewer.start_colour(window, cx);
                                    }
                                    Err(error) => viewer.trace.error = Some(error),
                                }
                                cx.notify();
                            })),
                    ))
                    .child(
                        Button::new("trace-reset")
                            .small()
                            .outline()
                            .label("Reset defaults")
                            .tooltip("Restore the selected solver's library defaults")
                            .on_click(cx.listener(|viewer, _, window, cx| {
                                let settings = Settings::defaults(viewer.trace.settings.solver);
                                viewer.trace.loaded = None;
                                viewer.trace.set_form(settings.clone(), window, cx);
                                viewer.hero.sync(&settings, window, cx);
                                viewer.apply_trace(settings, window, cx);
                            })),
                    ),
            )
            .child(row(
                "Solver",
                unavailable.unwrap_or("Algorithm used for the waveguide colour trace"),
                select(
                    "trace-solver",
                    settings.solver,
                    Solver::OPTIONS,
                    unavailable,
                    |s, value| s.solver = value,
                    cx,
                ),
            ))
            .child(row(
                "Branching",
                disabled_reason(Control::Branching).unwrap_or("How ray branches are selected"),
                select_with(
                    "trace-branching",
                    branching,
                    Branching::OPTIONS,
                    unavailable.or_else(|| settings.disabled(Control::Branching)),
                    move |choice| {
                        !is_hero || matches!(choice, Branching::Deterministic | Branching::Plain)
                    },
                    |s, value| s.branching = value,
                    cx,
                ),
            ))
            .child(row(
                "Cutoff policy",
                disabled_reason(Control::RouletteCutoff)
                    .unwrap_or("Survive low-energy branches with compensating weight"),
                select(
                    "trace-cutoff-policy",
                    settings.roulette_cutoff,
                    &[(false, "Truncate"), (true, "Roulette")],
                    unavailable.or_else(|| settings.disabled(Control::RouletteCutoff)),
                    |s, value| s.roulette_cutoff = value,
                    cx,
                ),
            ))
            .child(row(
                "Sampling",
                disabled_reason(Control::Pseudo)
                    .unwrap_or("Point sequence for spatial and wavelength draws"),
                select(
                    "trace-sampling",
                    settings.pseudo,
                    &[(false, "Sobol"), (true, "Pseudo-random")],
                    unavailable.or_else(|| settings.disabled(Control::Pseudo)),
                    |s, value| s.pseudo = value,
                    cx,
                ),
            ))
            .child(row(
                "Merge",
                disabled_reason(Control::Merge)
                    .unwrap_or("Policy for merging overlapping beam polygons"),
                select(
                    "trace-merge",
                    settings.merge,
                    Merge::OPTIONS,
                    unavailable.or_else(|| settings.disabled(Control::Merge)),
                    |s, value| s.merge = value,
                    cx,
                ),
            ))
            .child(row(
                "Wavelength domain",
                unavailable
                    .unwrap_or("Select the source spectrum, one wavelength, or a uniform band"),
                select(
                    "trace-domain",
                    settings.domain,
                    Domain::OPTIONS,
                    unavailable,
                    |s, value| s.domain = value,
                    cx,
                ),
            ))
            .child(row(
                "Polarization",
                unavailable.unwrap_or(
                    "Propagate scalar energy or the electric field for unpolarized input",
                ),
                select(
                    "trace-polarization",
                    settings.polarized,
                    &[(false, "Scalar"), (true, "Polarized")],
                    unavailable,
                    |s, value| s.polarized = value,
                    cx,
                ),
            ))
            .child(fields)
            .child(row(
                "Control variate",
                disabled_reason(Control::ControlVariate).unwrap_or(
                    "Use a scalar beam baseline to correct the polarized stochastic estimate",
                ),
                select(
                    "trace-cv",
                    settings.control_variate,
                    ControlVariate::OPTIONS,
                    unavailable.or_else(|| settings.disabled(Control::ControlVariate)),
                    |s, value| s.control_variate = value,
                    cx,
                ),
            ))
            .child(crate::style::pane_header("Trace presets", cx))
            .child(crate::style::hint(
                "trace-stored-help",
                if empty {
                    "No trace presets have been saved."
                } else {
                    "Choose a saved trace configuration"
                },
                stored_presets,
            ))
            .child(row(
                "Preset name",
                "Name used when saving or renaming",
                Input::new(&state.name).small(),
            ))
            .child(
                div().flex().flex_wrap().gap_1().children(
                    [
                        ("Save", "Save these settings under the given name"),
                        ("Load", "Use the selected saved settings"),
                        ("Rename", "Give the selected preset the new name"),
                        ("Delete", "Delete the selected preset from this computer"),
                    ]
                    .map(|(action, help)| {
                        let disabled = action != "Save" && state.selected.is_none();
                        crate::style::hint(
                            SharedString::from(format!("trace-preset-{action}-help")),
                            if disabled {
                                "Choose a saved trace preset first."
                            } else {
                                help
                            },
                            Button::new(action)
                                .small()
                                .outline()
                                .label(action)
                                .tooltip(help)
                                .disabled(disabled)
                                .on_click(cx.listener(move |viewer, _, window, cx| {
                                    viewer.trace.error =
                                        viewer.change_trace_preset(action, window, cx).err();
                                    cx.notify();
                                })),
                        )
                    }),
                ),
            )
    }

    fn change_trace_preset(
        &mut self,
        action: &str,
        window: &mut Window,
        cx: &mut Context<Self>,
    ) -> Result<(), String> {
        let state = &mut self.trace;
        let name = state.name.read(cx).value().trim().to_owned();
        let mut presets = TracePresets {
            entries: state.presets.entries.clone(),
        };
        let selection = state.selected.clone();
        let selected = selection.as_deref().unwrap_or_default();
        if matches!(action, "Save" | "Rename") && (name.is_empty() || name.len() > 80) {
            return Err("Enter a preset name of 1–80 bytes.".into());
        }
        let next = match action {
            "Load" => {
                let settings = presets
                    .entries
                    .get(selected)
                    .cloned()
                    .ok_or("Choose a saved preset.")?;
                settings.validate()?;
                state.loaded = Some(selected.to_owned());
                state.set_form(settings.clone(), window, cx);
                self.hero.sync(&settings, window, cx);
                self.apply_trace(settings, window, cx);
                return Ok(());
            }
            "Save" => {
                if presets.entries.contains_key(&name) && selected != name {
                    return Err("That preset name is already in use.".into());
                }
                presets
                    .entries
                    .insert(name.clone(), state.read_form(state.settings.clone(), cx)?);
                Some(name)
            }
            "Rename" => {
                if presets.entries.contains_key(&name) && selected != name {
                    return Err("That preset name is already in use.".into());
                }
                let settings = presets
                    .entries
                    .remove(selected)
                    .ok_or("Choose a saved preset.")?;
                presets.entries.insert(name.clone(), settings);
                Some(name)
            }
            "Delete" => {
                presets
                    .entries
                    .remove(selected)
                    .ok_or("Choose a saved preset.")?;
                None
            }
            _ => return Err("Unknown preset action.".into()),
        };
        presets.save().map_err(|error| error.to_string())?;
        if action == "Save" || (action == "Rename" && state.loaded == selection) {
            state.loaded.clone_from(&next);
        } else if action == "Delete" && state.loaded == selection {
            state.loaded = None;
        }
        state.presets = presets;
        state.selected = next;
        Ok(())
    }
}

pub(crate) fn row(
    title: &'static str,
    help: &'static str,
    field: impl IntoElement,
) -> Stateful<Div> {
    div()
        .id(title)
        .flex()
        .flex_col()
        .gap_1()
        .text_xs()
        .tooltip(move |window, cx| Tooltip::new(help).build(window, cx))
        .child(title)
        .child(field)
}

pub(crate) fn select<T: Copy + PartialEq + 'static>(
    id: &'static str,
    value: T,
    options: &'static [(T, &'static str)],
    disabled: Option<&'static str>,
    apply: fn(&mut Settings, T),
    cx: &Context<Viewer>,
) -> impl IntoElement {
    select_with(id, value, options, disabled, |_| true, apply, cx)
}

fn select_with<T: Copy + PartialEq + 'static>(
    id: &'static str,
    value: T,
    options: &'static [(T, &'static str)],
    disabled: Option<&'static str>,
    allowed: impl Fn(T) -> bool + 'static,
    apply: fn(&mut Settings, T),
    cx: &Context<Viewer>,
) -> impl IntoElement {
    let entity = cx.entity().downgrade();
    let label = options
        .iter()
        .find(|(option, _)| *option == value)
        .map_or("Choose", |(_, label)| *label);
    Button::new(id)
        .small()
        .outline()
        .label(label)
        .dropdown_caret(true)
        .disabled(disabled.is_some())
        .when_some(disabled, Button::tooltip)
        .dropdown_menu(move |menu, _, _| {
            options.iter().fold(menu, |menu, &(value, label)| {
                let entity = entity.clone();
                let allowed = allowed(value);
                let label = if allowed {
                    label.to_owned()
                } else {
                    format!("{label} · stochastic only")
                };
                menu.item(PopupMenuItem::new(label).disabled(!allowed).on_click(
                    move |_, window, cx| {
                        let _ = entity.update(cx, |viewer, cx| {
                            let mut settings = viewer.trace.settings.clone();
                            apply(&mut settings, value);
                            viewer.apply_trace(settings, window, cx);
                        });
                    },
                ))
            })
        })
}

#[cfg(test)]
mod tests {
    use super::integer_exponent;

    #[test]
    fn integer_exponent_preserves_precision() {
        assert_eq!(integer_exponent("1e6"), Some(1_000_000));
        assert_eq!(integer_exponent("1.8446744073709551615e19"), Some(u64::MAX));
        assert_eq!(integer_exponent("1.25e1"), None);
        assert_eq!(integer_exponent("2e100"), None);
    }
}
