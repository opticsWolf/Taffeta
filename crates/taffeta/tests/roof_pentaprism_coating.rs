//! Dispersive phase design and diffraction recovery on the roof pentaprism.

#![allow(clippy::expect_used)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4};
use std::sync::Arc;

use taffeta::coatings::{
    CoatingLut, LayerStack, MaterialRegistry, MetalMirror, NavetteCoating, PhaseCoatingSpec, PhaseLayer,
    optimize_phase_coating,
};
use taffeta::core::fresnel::Index;
use taffeta::core::material::{Material, Vacuum};
use taffeta::core::polarization::JonesVector;
use taffeta::core::{Aperture, CoatingSide, Conic, Frame, Ray, Surface, Vec2, Vec3, interaction::Absorbing};
use taffeta::materials::presets;
use taffeta::prism_pupil::{PrismPupilSpec, trace_prism_pupil};
use taffeta::seq::analysis::{DiffractionPsf, Mtf};
use taffeta::seq::field::Field;
use taffeta::waveguide::{
    BeamConfig, BeamLaunch, BeamTracer, CoatingDesign, RoofCoating, RoofPrism, RoofPrismBuilder, RoofedFace,
    SceneSurface, SourcePolarization, TraceConfig, Tracer,
};

const SIZE: usize = 32;

#[derive(Debug)]
struct ImageQuality {
    mtf: f64,
    strehl: f64,
    power: f64,
    ellipticity: f64,
}

fn attach_detector(roof: &mut RoofPrism) -> taffeta::Result<usize> {
    let exit = roof.surface(RoofedFace::Exit).expect("exit");
    let origin = roof.scene().surface(exit).expect("exit surface").surface.frame.origin();
    Ok(roof.scene_mut().push(
        SceneSurface::new(
            Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
                .with_frame(Frame::looking_along(origin - Vec3::x() * 15.0, -Vec3::x())?)
                .with_aperture(Aperture::circular(40.0)),
            Arc::new(Vacuum),
            Arc::new(Vacuum),
        )
        .detector(),
    ))
}

fn measure(mut roof: RoofPrism) -> taffeta::Result<Vec<ImageQuality>> {
    let [entrance, reflecting, a, b, exit] = [
        RoofedFace::Entrance,
        RoofedFace::Reflecting,
        RoofedFace::RoofA,
        RoofedFace::RoofB,
        RoofedFace::Exit,
    ]
    .map(|face| roof.surface(face).expect("fixture face"));
    let routes: &[&[usize]] = &[&[entrance, reflecting, a, b, exit], &[entrance, reflecting, b, a, exit]];
    let detector = attach_detector(&mut roof)?;
    let mut spec = PrismPupilSpec {
        launch_frame: Frame::from_tilts_deg(Vec3::new(11.0, -8.0, 0.0), -90.0, 0.0, 0.0)?,
        size: SIZE,
        diameter_mm: 6.0,
        aperture: Aperture::rectangular(6.0, 6.0),
        wavelength_nm: 532.0,
        detector,
        routes,
        output_axes: [Vec3::y(), Vec3::z()],
        ridge: None,
        field: Field::on_axis(),
        n_image: 1.0,
        bandwidth: Vec2::new(0.2, 0.2),
    };
    [524.0, 532.0, 540.0]
        .into_iter()
        .map(|wavelength| {
            spec.wavelength_nm = wavelength;
            let pupil = trace_prism_pupil(roof.scene(), &spec)?;
            assert!(pupil.samples().iter().all(Option::is_some));
            let input = JonesVector::linear_at(-FRAC_PI_4);
            let halves = [0, (SIZE - 1) * SIZE]
                .map(|i| input.apply(&pupil.samples()[i].expect("both roof orders transmit").jones));
            let diagnostic = halves.map(|state| (state.intensity(), (state.stokes().s3 / state.intensity()).abs()));
            let jones = pupil.for_polarization(input)?;
            Ok(ImageQuality {
                mtf: Mtf::diffraction_jones(&jones).tangential.values[SIZE / 4],
                strehl: DiffractionPsf::from_jones_pupil(&jones, 128)?.strehl,
                power: diagnostic[0].0.min(diagnostic[1].0),
                ellipticity: diagnostic[0].1.max(diagnostic[1].1),
            })
        })
        .collect()
}

#[test]
fn dispersive_phase_design_recovers_the_roof_pentaprism_image() -> Result<(), Box<dyn std::error::Error>> {
    let catalogue = presets();
    let glass = catalogue.get("N-BK7").expect("dispersive glass");
    let registry = MaterialRegistry::new()
        .with(catalogue.get("fused silica").expect("dispersive low-index film"))
        .with(catalogue.get("diamond").expect("dispersive high-index film"));
    for material in [
        glass.as_ref(),
        registry.require("fused silica")?.as_ref(),
        registry.require("diamond")?.as_ref(),
    ] {
        assert_ne!(material.nk(524.0), material.nk(540.0));
    }
    let layers = ["fused silica", "diamond", "fused silica", "diamond"].map(|material| PhaseLayer {
        material,
        min_nm: 8.0,
        max_nm: 150.0,
    });
    let cosine = (FRAC_PI_4 / 2.0).cos() * FRAC_1_SQRT_2;
    let wavelengths = [524.0, 526.0, 528.0, 530.0, 532.0, 534.0, 536.0, 538.0, 540.0];
    let cosines = core::array::from_fn::<_, 9, _>(|i| cosine + (i as f64 - 4.0) * 0.001);
    let spec = PhaseCoatingSpec {
        layers: &layers,
        wavelengths_nm: &wavelengths,
        incidence_cosines: &cosines,
        incident: glass.as_ref(),
        exit: &Vacuum,
        reflectance_floor: 0.999,
    };
    let design = optimize_phase_coating(&spec, &registry)?;
    let thicknesses: Vec<_> = design.stack.layers().iter().map(|layer| layer.thickness_nm).collect();
    eprintln!(
        "Pentaprism films {thicknesses:?} nm, retardance {}, min R {}",
        design.max_retardance_rad, design.min_reflectance
    );
    assert!(thicknesses.iter().all(|d| (8.0..=150.0).contains(d)));
    assert!(design.min_reflectance >= spec.reflectance_floor);
    assert!(design.max_retardance_rad < 0.10);

    let bare_coating = NavetteCoating::new(LayerStack::empty(), registry.clone());
    let direct = Arc::new(NavetteCoating::new(design.stack.clone(), registry.clone()));
    let mut sampled_retardance = 0.0_f64;
    let mut sampled_reflectance = 1.0_f64;
    for wavelength in wavelengths {
        for cos_i in cosines {
            let sample = direct.sample(cos_i, wavelength, glass.nk(wavelength), Vacuum.nk(wavelength), true)?;
            sampled_retardance = sampled_retardance.max((sample.rp_c * sample.rs_c.conj()).arg().abs());
            sampled_reflectance = sampled_reflectance.min(sample.rs).min(sample.rp);
        }
    }
    assert!((sampled_retardance - design.max_retardance_rad).abs() < 1e-12);
    assert!((sampled_reflectance - design.min_reflectance).abs() < 1e-12);
    let lut = Arc::new(
        CoatingLut::builder(design.stack, registry, glass.as_ref(), &Vacuum)
            .angle_intervals(255)
            .wavelength_range_nm(523.0, 541.0, 2.0)
            .build()?,
    );
    let mut holdout_retardance = 0.0_f64;
    for wavelength in [525.25, 529.25, 533.25, 537.25, 539.25] {
        let n1 = glass.nk(wavelength);
        for offset in [-0.0035, -0.0015, 0.0005, 0.0025] {
            let cos_i = cosine + offset;
            let n2 = Vacuum.nk(wavelength);
            let reference = bare_coating.sample(cos_i, wavelength, n1, n2, true)?;
            let exact = direct.sample(cos_i, wavelength, n1, n2, true)?;
            let table = lut
                .lookup_amplitudes(cos_i, wavelength, n1, n2, true)
                .expect("holdout is inside the LUT");
            let retardance = (exact.rp_c * exact.rs_c.conj()).arg().abs();
            holdout_retardance = holdout_retardance.max(retardance);
            assert!(retardance < 0.10 * (reference.rp_c * reference.rs_c.conj()).arg().abs());
            assert!(exact.rs.min(exact.rp) >= spec.reflectance_floor);
            for (got, want) in [(table.0, exact.rs_c), (table.1, exact.rp_c)] {
                assert!((got * want.conj()).arg().abs() < 5e-3);
                assert!((got.norm() - want.norm()).abs() < 2e-3);
            }
        }
    }
    eprintln!("Pentaprism holdout worst retardance {holdout_retardance:.8} rad");

    let build = |coating| {
        RoofPrismBuilder::pentaprism(glass.clone(), Arc::new(Vacuum), 25.0)?
            .roof_coating(coating)?
            .build()
    };
    let bare = measure(build(RoofCoating::Bare)?)?;
    let ideal = measure(build(RoofCoating::IdealPhaseCorrected)?)?;
    let coated = measure(build(RoofCoating::Stack {
        coating: direct,
        side: CoatingSide::Front,
    })?)?;
    let from_lut = measure(build(RoofCoating::Stack {
        coating: lut,
        side: CoatingSide::Front,
    })?)?;
    for (i, ((bare, ideal), (coated, from_lut))) in
        bare.iter().zip(&ideal).zip(coated.iter().zip(&from_lut)).enumerate()
    {
        eprintln!(
            "Pentaprism wavelength {}: bare {bare:?}, ideal {ideal:?}, direct {coated:?}, LUT {from_lut:?}",
            [524, 532, 540][i]
        );
        assert!((ideal.mtf - 0.75).abs() < 1e-10);
        assert!(ideal.mtf - bare.mtf > 0.05 && ideal.strehl - bare.strehl > 0.05);
        for got in [coated, from_lut] {
            assert!((got.mtf - ideal.mtf).abs() < 0.002);
            assert!((got.strehl - ideal.strehl).abs() < 0.002);
            assert!((got.power - ideal.power).abs() < 1e-9);
            assert!(got.ellipticity < 0.05);
        }
        assert!((coated.mtf - from_lut.mtf).abs() < 1e-4);
    }
    Ok(())
}

#[test]
fn silver_and_aluminum_reflectors_match_the_opaque_fresnel_model() -> Result<(), Box<dyn std::error::Error>> {
    let glass = presets().get("N-BK7").expect("dispersive glass");
    let builder = RoofPrismBuilder::pentaprism(glass.clone(), Arc::new(Vacuum), 25.0)?
        .roof_coating(RoofCoating::IdealPhaseCorrected)?;
    let build = |metal| {
        builder
            .clone()
            .reflector_coating(Arc::new(metal), CoatingSide::Front)?
            .build()
    };
    let ideal = measure(builder.clone().build()?)?;
    let input_cosine = (FRAC_PI_4 / 2.0).cos();
    for metal in [MetalMirror::Silver, MetalMirror::Aluminum] {
        let measured = measure(build(metal)?)?;
        for ((wavelength, measured), ideal) in [524.0, 532.0, 540.0].into_iter().zip(&measured).zip(&ideal) {
            let n = glass.nk(wavelength).re;
            let metal_n = metal.index(wavelength).expect("visible wavelength");
            let tangential_sq = n * n * (1.0 - input_cosine * input_cosine);
            let q_metal = (metal_n * metal_n - tangential_sq).sqrt();
            let reflection = |incident: f64, exit: Index| (incident - exit) / (incident + exit);
            let s = reflection(n * input_cosine, q_metal);
            let p = reflection(n / input_cosine, metal_n * metal_n / q_metal);
            let reflected = (s.norm_sqr() + p.norm_sqr()) / 2.0;
            let ellipticity = (s * p.conj()).im.abs() / reflected;
            assert!((measured.power - reflected * ideal.power).abs() < 1e-12);
            assert!((measured.ellipticity - ellipticity).abs() < 1e-12);
            assert!((measured.strehl - reflected * ideal.strehl).abs() < 1e-10);
            assert!((measured.mtf - ideal.mtf).abs() < 1e-10);
            assert!((0.82..0.995).contains(&reflected));
            if wavelength == 532.0 {
                eprintln!("{metal:?}: reflection {reflected:.9}, image {measured:?}");
            }
        }
    }

    let mut silver = build(MetalMirror::Silver)?;
    let mut aluminum = build(MetalMirror::Aluminum)?;
    let reflector = silver.surface(RoofedFace::Reflecting).expect("reflector");
    let detector = attach_detector(&mut silver)?;
    assert_eq!(attach_detector(&mut aluminum)?, detector);
    let ray = Ray::new(Vec3::new(11.0, -8.0, 2.0), Vec3::y(), 532.0, 1.0)?;
    let traced = Tracer::new(aluminum.scene(), &TraceConfig::deterministic()).trace_one(&ray, 0)?;
    assert!(traced.closes(1e-12));
    assert!(traced.absorbed > 0.05 && traced.delivered > 0.75);

    let launch = BeamLaunch::new(
        vec![
            Vec3::new(9.0, -8.0, -2.0),
            Vec3::new(13.0, -8.0, -2.0),
            Vec3::new(13.0, -8.0, 2.0),
            Vec3::new(9.0, -8.0, 2.0),
        ],
        Vec3::y(),
        532.0,
        1.0,
    )?;
    let config = BeamConfig::default().with_eyebox(detector).with_max_depth(5);
    let table = |roof: &RoofPrism| {
        BeamTracer::new(roof.scene(), &config)?.trace_polarized_reweight(&launch, (-10.0, 10.0), (-10.0, 10.0), 8, 8)
    };
    let design = CoatingDesign::new().with_coating(reflector, None, Arc::new(MetalMirror::Aluminum));
    let source = SourcePolarization::linear_45();
    let reweighted = table(&silver)?.evaluate(&design, source, 532.0)?;
    let retraced = table(&aluminum)?.evaluate(&CoatingDesign::new(), source, 532.0)?;
    assert!(reweighted.delivered > 0.75);
    for (got, want) in reweighted.stokes_map.iter().zip(&retraced.stokes_map) {
        for (a, b) in [
            (got.s0, want.s0),
            (got.s1, want.s1),
            (got.s2, want.s2),
            (got.s3, want.s3),
        ] {
            assert!((a - b).abs() < 1e-12);
        }
    }
    Ok(())
}
