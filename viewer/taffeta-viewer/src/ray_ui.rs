use gpui::prelude::FluentBuilder;
use gpui::*;
use gpui_component::ActiveTheme;
use gpui_component::checkbox::Checkbox;
use gpui_component::slider::{Slider, SliderEvent, SliderState};
use taffeta_view::{RayColor, RaySegment, RaySet};

use crate::{Viewer, style};

const SEGMENT_CAP: usize = 12_000;

pub(crate) struct RayControls {
    set: RaySet,
    fields: Vec<bool>,
    wavelengths: Vec<bool>,
    color: RayColor,
    pub(crate) visible: bool,
    floor_log10: f32,
    floor: Entity<SliderState>,
}

impl RayControls {
    pub(crate) fn new(set: RaySet, primary_nm: f64, cx: &mut Context<Viewer>) -> Self {
        let floor = cx.new(|_| {
            SliderState::new()
                .min(-8.0)
                .max(0.0)
                .step(0.25)
                .default_value(-4.0)
        });
        cx.subscribe(&floor, |viewer, _, event: &SliderEvent, cx| {
            let SliderEvent::Change(value) = event;
            viewer.ray_controls.floor_log10 = value.start();
            viewer.refresh_rays();
            cx.notify();
        })
        .detach();
        let mut controls = Self {
            set: RaySet::default(),
            fields: Vec::new(),
            wavelengths: Vec::new(),
            color: RayColor::Wavelength,
            visible: true,
            floor_log10: -4.0,
            floor,
        };
        controls.replace(set, primary_nm);
        controls
    }

    pub(crate) fn replace(&mut self, set: RaySet, primary_nm: f64) {
        let closest = set
            .wavelengths_nm
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| (*a - primary_nm).abs().total_cmp(&(*b - primary_nm).abs()))
            .map(|(index, _)| index);
        self.fields = (0..set.fields.len()).map(|index| index == 0).collect();
        self.wavelengths = (0..set.wavelengths_nm.len())
            .map(|index| Some(index) == closest)
            .collect();
        self.set = set;
    }

    pub(crate) fn segments(&self) -> Vec<RaySegment> {
        if self.visible {
            self.set.segments(
                &self.fields,
                &self.wavelengths,
                self.color,
                10.0_f64.powf(f64::from(self.floor_log10)),
                SEGMENT_CAP,
            )
        } else {
            Vec::new()
        }
    }

    fn display_path_count(&self) -> usize {
        if !self.visible {
            return 0;
        }
        let threshold = if self.set.waveguide {
            10.0_f64.powf(f64::from(self.floor_log10))
        } else {
            0.0
        };
        self.set
            .groups
            .iter()
            .filter(|group| self.fields[group.field] && self.wavelengths[group.wavelength])
            .flat_map(|group| &group.paths)
            .filter(|path| {
                path.segment_energy
                    .iter()
                    .any(|&energy| energy >= threshold)
            })
            .count()
    }
}

impl Viewer {
    pub(crate) fn refresh_rays(&mut self) {
        let segments = self.ray_controls.segments();
        self.ray_paths = self.ray_controls.display_path_count();
        self.ray_segments = segments.len();
        self.viewport.set_rays(&segments);
        self.invalidate_views();
    }

    pub(crate) fn ray_panel(&self, cx: &mut Context<Self>) -> Div {
        let controls = &self.ray_controls;
        div()
            .flex()
            .flex_col()
            .gap_2()
            .p_3()
            .rounded_md()
            .bg(cx.theme().popover)
            .text_color(cx.theme().popover_foreground)
            .text_sm()
            .when(!controls.set.groups.is_empty(), |panel| {
                panel
                    .child(
                        div()
                            .flex()
                            .gap_3()
                            .children(controls.set.fields.iter().enumerate().map(
                                |(index, field)| {
                                    style::hint(
                                        ("field-help", index),
                                        "Toggle rays from this field point",
                                        Checkbox::new(("field", index))
                                            .label(field.clone())
                                            .checked(controls.fields[index])
                                            .on_click(cx.listener(
                                                move |viewer, checked: &bool, _, cx| {
                                                    viewer.ray_controls.fields[index] = *checked;
                                                    viewer.refresh_rays();
                                                    cx.notify();
                                                },
                                            )),
                                    )
                                },
                            )),
                    )
                    .child(
                        div().flex().gap_3().children(
                            controls
                                .set
                                .wavelengths_nm
                                .iter()
                                .enumerate()
                                .map(|(index, nm)| {
                                    style::hint(
                                        ("wavelength-help", index),
                                        "Toggle this wavelength in nanometres",
                                        Checkbox::new(("wavelength", index))
                                            .label(format!("{nm:.0} nm"))
                                            .checked(controls.wavelengths[index])
                                            .on_click(cx.listener(
                                                move |viewer, checked: &bool, _, cx| {
                                                    viewer.ray_controls.wavelengths[index] =
                                                        *checked;
                                                    viewer.refresh_rays();
                                                    cx.notify();
                                                },
                                            )),
                                    )
                                }),
                        ),
                    )
                    .when(controls.set.waveguide, |panel| {
                        panel
                            .child(format!(
                                "Energy floor {:.1e}",
                                10.0_f32.powf(controls.floor_log10)
                            ))
                            .child(style::hint(
                                "floor-help",
                                "Hide paths below this fraction of input energy",
                                Slider::new(&controls.floor).w(px(180.0)),
                            ))
                    })
                    .when(controls.color == RayColor::Wavelength, |panel| {
                        panel.child(style::hint(
                            "wavelength-strip-help",
                            "Examples of ray colours from 380 to 780 nm",
                            crate::colour_ui::wavelength_strip(),
                        ))
                    })
                    .when(!controls.set.waveguide, |panel| {
                        panel.child(style::hint(
                            "field-color-help",
                            "Assign ray colours by field point instead of wavelength",
                            Checkbox::new("color-by-field")
                                .label("Color by field")
                                .checked(controls.color == RayColor::Field)
                                .on_click(cx.listener(|viewer, checked: &bool, _, cx| {
                                    viewer.ray_controls.color = if *checked {
                                        RayColor::Field
                                    } else {
                                        RayColor::Wavelength
                                    };
                                    viewer.refresh_rays();
                                    cx.notify();
                                })),
                        ))
                    })
            })
    }
}
