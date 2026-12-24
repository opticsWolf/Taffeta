//! Amici pupil bridge, split-pupil MTF, and finite-ridge diffraction.

#![allow(clippy::expect_used)]

use core::f64::consts::PI;
use std::sync::Arc;

use taffeta::coatings::{CoatingLut, LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta::core::coating::CoatingSide;
use taffeta::core::fresnel::Index;
use taffeta::core::material::{Constant, Vacuum};
use taffeta::core::polarization::JonesVector;
use taffeta::core::{Aperture, Conic, Frame, Surface, Vec2, Vec3, interaction::Absorbing};
use taffeta::prism_pupil::{PrismPupilSpec, RidgeMask, trace_prism_pupil};
use taffeta::seq::analysis::{DiffractionPsf, JonesPupil, Mtf};
use taffeta::seq::field::Field;
use taffeta::waveguide::roof::N_BK7_ND;
use taffeta::waveguide::{RoofCoating, RoofPrism, RoofedFace, SceneSurface, amici_roof, amici_roof_with_coating};

#[path = "../../taffeta-waveguide/tests/support/bench.rs"]
mod bench;
use bench::{Variant, interleave, time_ms};

fn amici_routes(amici: &RoofPrism) -> [[usize; 4]; 2] {
    let entrance = amici.surface(RoofedFace::Entrance).expect("entrance");
    let exit = amici.surface(RoofedFace::Exit).expect("exit");
    let a = amici.surface(RoofedFace::RoofA).expect("roof A");
    let b = amici.surface(RoofedFace::RoofB).expect("roof B");
    [[entrance, a, b, exit], [entrance, b, a, exit]]
}

fn amici_pupil_spec<'a>(amici: &mut RoofPrism, routes: &'a [&'a [usize]]) -> taffeta::Result<PrismPupilSpec<'a>> {
    let detector = amici.scene_mut().push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(Vec3::new(-20.0, 13.0, 0.0), -Vec3::x())?)
                .with_aperture(Aperture::circular(40.0)),
            Arc::new(Vacuum),
            Arc::new(Vacuum),
        )
        .detector(),
    );
    Ok(PrismPupilSpec {
        launch_frame: Frame::from_tilts_deg(Vec3::new(13.0, -8.0, 0.0), -90.0, 0.0, 0.0)?,
        size: 64,
        diameter_mm: 8.0,
        aperture: Aperture::rectangular(8.0, 8.0),
        wavelength_nm: 532.0,
        detector,
        routes,
        output_axes: [Vec3::y(), Vec3::z()],
        ridge: None,
        field: Field::on_axis(),
        n_image: 1.0,
        bandwidth: Vec2::new(0.2, 0.2),
    })
}

#[test]
fn amici_primary_paths_make_the_split_pupil_and_ridge_diffraction() -> taffeta::Result<()> {
    let mut amici = amici_roof(30.0, 20.0)?;
    let routes = amici_routes(&amici);
    let route_slices = routes.each_ref().map(<[_; 4]>::as_slice);
    let mut spec = amici_pupil_spec(&mut amici, &route_slices)?;
    let (size, wavelength) = (spec.size, spec.wavelength_nm);
    let pitch = spec.diameter_mm / (size - 1) as f64;
    let input = JonesVector::linear_at(-PI / 4.0); // world (x + z)/√2
    let pupil = trace_prism_pupil(amici.scene(), &spec)?;
    let halves = [0, (size - 1) * size].map(|i| input.apply(&pupil.samples()[i].expect("each half transmits").jones));
    let ellipticity = halves.map(|state| state.stokes().s3 / state.intensity());
    eprintln!("Amici pupil ellipticity by half: {ellipticity:?}");
    assert!((ellipticity[1] - 0.352_472_110_744).abs() < 1e-12);
    assert!((ellipticity[0] - 0.352_472_110_744).abs() < 1e-12);
    // A mirror-symmetric input isolates the handedness reversal of the two
    // roof orders. The +45° oracle above is a different input state.
    let horizontal = [0, (size - 1) * size]
        .map(|i| JonesVector::linear_horizontal().apply(&pupil.samples()[i].expect("each half transmits").jones));
    let circular = horizontal.map(|state| state.stokes().s3 / state.intensity());
    assert!(circular[0].abs() > 0.1);
    assert!((circular[0] + circular[1]).abs() < 1e-12);
    let cross = horizontal.map(|state| state.ex * state.ey.conj());
    assert!((cross[0] + cross[1]).norm() < 1e-12);
    for (row, samples) in pupil.samples().chunks_exact(size).enumerate() {
        let half = halves[usize::from(row >= size / 2)];
        for sample in samples {
            let sample = sample.expect("all launch samples must reach the detector");
            let field = input.apply(&sample.jones);
            assert!((field.ex - half.ex).norm() < 1e-12 && (field.ey - half.ey).norm() < 1e-12);
            assert!(sample.opd_mm.abs() < 1e-12);
        }
    }

    let jones = pupil.for_polarization(input)?;
    let mtf = Mtf::diffraction_jones(&jones);
    let psf = DiffractionPsf::from_jones_pupil(&jones, 128)?;
    for k in -32..=32 {
        let theta = PI * f64::from(k) / 128.0;
        let half = (size / 2) as f64;
        let half_sum = if k == 0 {
            half
        } else {
            (half * theta).sin() / theta.sin()
        };
        let window_phase = Index::from_polar(1.0, -2.0 * half * theta);
        let sum = JonesVector::new(
            halves[0].ex + halves[1].ex * window_phase,
            halves[0].ey + halves[1].ey * window_phase,
        );
        let expected = sum.intensity() * (half_sum / size as f64).powi(2);
        assert!((psf.at(64, (64 + k) as usize) - expected).abs() < 1e-10);
    }
    let overlap = (halves[0].ex * halves[1].ex.conj() + halves[0].ey * halves[1].ey.conj()) / halves[0].intensity();
    let ideal = JonesPupil::new(
        size,
        &vec![JonesVector::linear_horizontal(); size * size],
        spec.field,
        wavelength,
        spec.n_image,
        spec.bandwidth,
    )?;
    let ideal_mtf = Mtf::diffraction_jones(&ideal);
    let lag = size / 4;
    for lag in 0..size {
        let same_half = size.saturating_sub(2 * lag);
        let across_ridge = lag.min(size - lag);
        let expected = (same_half as f64 + across_ridge as f64 * overlap).norm() / size as f64;
        assert!((mtf.tangential.values[lag] - expected).abs() < 1e-10);
        assert!((mtf.sagittal.values[lag] - ideal_mtf.sagittal.values[lag]).abs() < 1e-10);
    }
    assert!(mtf.tangential.values[lag] < ideal_mtf.tangential.values[lag]);

    spec.ridge = Some(RidgeMask {
        ridge: amici.ridge(),
        width_mm: 0.0,
    });
    assert_eq!(trace_prism_pupil(amici.scene(), &spec)?, pupil);
    let mut wide_pupil = None;
    let mut ridge_mtf = Vec::new();
    for width in [0.020, 2.0 * pitch, 8.0 * pitch] {
        spec.ridge = Some(RidgeMask {
            ridge: amici.ridge(),
            width_mm: width,
        });
        let masked = trace_prism_pupil(amici.scene(), &spec)?;
        let blocked: f64 = masked
            .samples()
            .iter()
            .map(|sample| sample.map_or(1.0, |s| 1.0 - s.ridge_amplitude))
            .sum();
        assert!((blocked * pitch / size as f64 - width).abs() < 1e-12);
        ridge_mtf.push(
            Mtf::diffraction_jones(&masked.for_polarization(input)?)
                .tangential
                .values[lag],
        );
        wide_pupil = Some(masked);
    }
    eprintln!(
        "Amici tangential MTF at lag {lag}: ideal {}, bare {}, ridge {ridge_mtf:?}",
        ideal_mtf.tangential.values[lag], mtf.tangential.values[lag]
    );
    assert!(ridge_mtf[0] < mtf.tangential.values[lag]);
    assert!(ridge_mtf.windows(2).all(|pair| pair[0] > pair[1]));

    // Isolate the obscured strip. The blocked grid is eight adjacent rows of
    // unit amplitude. Its perpendicular cut is the sampled slit transform.
    let blocked_field: Vec<_> = wide_pupil
        .expect("widest strip")
        .samples()
        .iter()
        .map(|sample| {
            let mut field = JonesVector::linear_horizontal();
            field.ex *= sample.map_or(1.0, |s| 1.0 - s.ridge_amplitude);
            field
        })
        .collect();
    let strip = JonesPupil::new(
        size,
        &blocked_field,
        spec.field,
        wavelength,
        spec.n_image,
        spec.bandwidth,
    )?;
    let spike = DiffractionPsf::from_jones_pupil(&strip, 512)?;
    let peak = spike.at(256, 256);
    for k in [1, 16, 32, 48, 64, 80] {
        let theta = PI * k as f64 / 512.0;
        let discrete = ((8.0 * theta).sin() / (8.0 * theta.sin())).powi(2);
        let sinc = ((8.0 * theta).sin() / (8.0 * theta)).powi(2);
        let actual = spike.at(256, 256 + k) / peak;
        assert!((actual - discrete).abs() < 1e-12);
        // The FFT samples point amplitudes. The rectangular cell's own
        // transform gives the continuous strip when multiplied into that DFT.
        let cell = (theta.sin() / theta).powi(2);
        assert!((actual * cell - sinc).abs() < 1e-12);
    }
    assert!(spike.at(264, 256).abs() < 1e-12);
    Ok(())
}

#[test]
fn a_phase_correcting_stack_recovers_the_amici_mtf() -> Result<(), Box<dyn std::error::Error>> {
    // Non-dispersive design indices, from glass toward air. This pair gives a
    // small |arg(rp/rs)| around 532 nm and 60 degrees in the two-film model.
    let registry = MaterialRegistry::new()
        .with(Arc::new(Constant::real("MgF2", 1.38)))
        .with(Arc::new(Constant::real("TiO2", 2.35)));
    let stack = LayerStack::new(vec![LayerSpec::new("MgF2", 68.0), LayerSpec::new("TiO2", 48.0)]);
    let direct = Arc::new(NavetteCoating::new(stack.clone(), registry.clone()));
    let glass = Constant::real("N-BK7", N_BK7_ND);
    let lut = Arc::new(
        CoatingLut::builder(stack, registry, &glass, &Vacuum)
            .angle_intervals(255)
            .wavelength_range_nm(521.0, 549.0, 2.0)
            .build()?,
    );
    let (n1, n2) = (Index::new(N_BK7_ND, 0.0), Index::new(1.0, 0.0));
    let mut worst_retardance = 0.0_f64;
    let mut worst_lut_error = 0.0_f64;
    for angle_index in 0..=10 {
        let cos_i = 0.49 + f64::from(angle_index) * 0.002;
        for wave_index in 0..=10 {
            let wavelength = 526.0 + f64::from(wave_index) * 1.2;
            let want = direct.sample(cos_i, wavelength, n1, n2, true)?;
            let got = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, true)
                .expect("incidence and wavelength are tabulated");
            let retardance = (want.rp_c * want.rs_c.conj()).arg().abs();
            worst_retardance = worst_retardance.max(retardance);
            assert!((want.rs - 1.0).abs() < 1e-12 && (want.rp - 1.0).abs() < 1e-12);
            for (table, exact) in [(got.0, want.rs_c), (got.1, want.rp_c)] {
                let phase_error = (table * exact.conj()).arg().abs();
                worst_lut_error = worst_lut_error.max(phase_error);
                assert!(phase_error < 5e-3);
                assert!((table.norm() - exact.norm()).abs() < 2e-3);
            }
        }
    }
    assert!(worst_retardance < 0.06);
    eprintln!(
        "Worst per-face retardance {worst_retardance:.8} rad, LUT reflection-phase error {worst_lut_error:.3e} rad"
    );

    let measure = |coating| -> taffeta::Result<([f64; 2], f64, f64)> {
        let mut amici = amici_roof_with_coating(30.0, 20.0, coating)?;
        let routes = amici_routes(&amici);
        let route_slices = routes.each_ref().map(<[_; 4]>::as_slice);
        let spec = amici_pupil_spec(&mut amici, &route_slices)?;
        let pupil = trace_prism_pupil(amici.scene(), &spec)?;
        let input = JonesVector::linear_at(-PI / 4.0);
        let samples = [0, (spec.size - 1) * spec.size]
            .map(|index| input.apply(&pupil.samples()[index].expect("both halves transmit").jones));
        let s3 = samples.map(|field| field.stokes().s3 / field.intensity());
        let power = samples[0].intensity();
        let mtf = Mtf::diffraction_jones(&pupil.for_polarization(input)?);
        Ok((s3, power, mtf.tangential.values[spec.size / 4]))
    };
    let bare = measure(RoofCoating::Bare)?;
    let ideal = measure(RoofCoating::IdealPhaseCorrected)?;
    let coated = measure(RoofCoating::Stack {
        coating: direct,
        side: CoatingSide::Front,
    })?;
    let table = measure(RoofCoating::Stack {
        coating: lut,
        side: CoatingSide::Front,
    })?;

    eprintln!(
        "Amici (S3/S0 by half, power, lag-16 MTF): bare {bare:?}, ideal {ideal:?}, direct {coated:?}, LUT {table:?}"
    );
    assert!((bare.2 - 0.601_083_487_181).abs() < 1e-10);
    assert!((ideal.2 - 0.75).abs() < 1e-10);
    for (s3, power, mtf) in [ideal, coated, table] {
        assert!(s3.iter().all(|value| value.abs() < 0.01));
        assert!((power - bare.1).abs() < 1e-9);
        assert!(mtf > ideal.2 - 1e-4);
    }
    assert!((coated.2 - table.2).abs() < 1e-5);
    Ok(())
}

/// F7: the Jones pupil bridge and the ridge mask. The trace is serial, so
/// there is one thread count.
#[test]
#[ignore = "F7 bench: run alone, in release"]
fn f7_jones_pupil_bridge_and_ridge_mask() -> taffeta::Result<()> {
    let mut amici = amici_roof(30.0, 20.0)?;
    let routes = amici_routes(&amici);
    let route_slices = routes.each_ref().map(<[_; 4]>::as_slice);
    let base = amici_pupil_spec(&mut amici, &route_slices)?;
    let ridge = amici.ridge();
    let scene = amici.scene();
    let input = JonesVector::linear_at(-PI / 4.0);
    // 64 samples a side repeat more often, so both sizes take about as long.
    for (size, repeats) in [(64, 16), (256, 1)] {
        let mut spec = base.clone();
        spec.size = size;
        let pitch = spec.diameter_mm / (size - 1) as f64;
        let masked = |width_mm: f64| {
            let mut spec = spec.clone();
            spec.ridge = (width_mm > 0.0).then_some(RidgeMask { ridge, width_mm });
            spec
        };
        let specs = [
            ("no_ridge", masked(0.0)),
            ("ridge_20um", masked(0.02)),
            ("ridge_8_pitches", masked(8.0 * pitch)),
        ];
        let pupils = specs
            .iter()
            .map(|(_, spec)| trace_prism_pupil(scene, spec))
            .collect::<taffeta::Result<Vec<_>>>()?;
        // The mask only removes light: a cell it does not touch is bit for bit
        // the unmasked one.
        for ((name, _), pupil) in specs.iter().zip(&pupils) {
            let (mut whole, mut part, mut dark) = (0, 0, 0);
            for (sample, plain) in pupil.samples().iter().zip(pupils[0].samples()) {
                match sample {
                    Some(sample) if sample.ridge_amplitude == 1.0 => {
                        whole += 1;
                        assert_eq!(Some(*sample), *plain);
                    }
                    Some(_) => part += 1,
                    None => dark += 1,
                }
            }
            println!("check: pupil size={size} {name} open={whole} partial={part} dark={dark}");
            assert_eq!(whole + part + dark, size * size);
            assert_eq!(part + dark == 0, *name == "no_ridge");
        }
        let variants: Vec<Variant<'_>> = specs
            .iter()
            .map(|(name, spec)| {
                let run = move || {
                    time_ms(|| {
                        for _ in 0..repeats {
                            std::hint::black_box(trace_prism_pupil(scene, spec).expect("pupil"));
                        }
                    })
                    .0
                };
                (name.to_string(), Box::new(run) as Box<dyn FnMut() -> f64 + Send>)
            })
            .collect();
        interleave(&format!("jones_pupil_trace size={size} pupils={repeats}"), 7, variants);

        let variants: Vec<Variant<'_>> = specs
            .iter()
            .zip(&pupils)
            .map(|((name, _), pupil)| {
                let run = move || {
                    time_ms(|| {
                        for _ in 0..16 * repeats {
                            std::hint::black_box(pupil.for_polarization(input).expect("jones pupil"));
                        }
                    })
                    .0
                };
                (name.to_string(), Box::new(run) as Box<dyn FnMut() -> f64 + Send>)
            })
            .collect();
        interleave(
            &format!("jones_pupil_for_polarization size={size} calls={}", 16 * repeats),
            7,
            variants,
        );
    }
    Ok(())
}
