// Tests are allowed to expect: a wrong number is a failed assertion.
#![allow(clippy::expect_used, clippy::unwrap_used)]
//! What a hero trace does per bundle, counted at each width.
//!
//! The counters live here, in wrappers around the scene's materials, coatings
//! and candidate search, so the engine carries none. Print the table with
//!
//! ```text
//! cargo test -p taffeta-waveguide --test hero_counts -- --nocapture
//! ```

mod support;

use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};

use support::air;

use taffeta_coatings::{LayerSpec, LayerStack, MaterialRegistry, NavetteCoating};
use taffeta_color::{Observer, illuminant_d65};
use taffeta_core::coating::{Coating, IdealCoating};
use taffeta_core::fresnel::{Amplitudes, Index, Power};
use taffeta_core::geometry::Conic;
use taffeta_core::interaction::Absorbing;
use taffeta_core::material::{Constant, Material};
use taffeta_core::sampling::{Sequence, SpectralLine, SpectralSource, Spectrum};
use taffeta_core::{Aperture, Frame, Ray, Surface, Vec3};
use taffeta_materials::presets;
use taffeta_waveguide::{
    BroadPhase, CascadeBuilder, FieldDomain, HeroConfig, HeroDensity, HeroImportance, MirrorSpec, PrismBuilder,
    PrismSection, PupilDomain, Scene, SceneSurface, StochasticSource, SurfaceRole, TraceConfig, Tracer,
    WavelengthDomain,
};

const BUNDLES: usize = 256;

type Counter = Arc<AtomicUsize>;

fn take(counter: &Counter) -> usize {
    counter.swap(0, Ordering::Relaxed)
}

/// Counts index lookups. A surface looks up both of its sides once for each
/// wavelength it evaluates, so two lookups are one interface evaluation.
#[derive(Debug)]
struct CountingMaterial {
    inner: Arc<dyn Material>,
    lookups: Counter,
}

impl Material for CountingMaterial {
    fn name(&self) -> &str {
        self.inner.name()
    }

    fn nk(&self, wavelength_nm: f64) -> Index {
        self.lookups.fetch_add(1, Ordering::Relaxed);
        self.inner.nk(wavelength_nm)
    }
}

/// Counts the powers a coating is asked for.
#[derive(Debug)]
struct CountingCoating {
    inner: Arc<dyn Coating>,
    calls: Counter,
}

impl Coating for CountingCoating {
    fn is_bare_fresnel(&self) -> bool {
        self.inner.is_bare_fresnel()
    }

    fn response(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Power {
        self.calls.fetch_add(1, Ordering::Relaxed);
        self.inner.response(cos_i, wavelength_nm, n1, n2, front)
    }

    fn amplitudes(&self, cos_i: f64, wavelength_nm: f64, n1: Index, n2: Index, front: bool) -> Option<Amplitudes> {
        self.inner.amplitudes(cos_i, wavelength_nm, n1, n2, front)
    }

    fn answer(
        &self,
        cos_i: f64,
        wavelength_nm: f64,
        n1: Index,
        n2: Index,
        front: bool,
        amplitudes: &mut Option<Amplitudes>,
    ) -> Power {
        self.calls.fetch_add(1, Ordering::Relaxed);
        self.inner.answer(cos_i, wavelength_nm, n1, n2, front, amplitudes)
    }
}

/// Every surface in id order, counting the searches.
#[derive(Debug)]
struct CountingSearch {
    searches: Counter,
}

impl BroadPhase for CountingSearch {
    fn name(&self) -> &'static str {
        "counting"
    }

    fn candidates(&self, surface_count: usize, _ray: &Ray, out: &mut Vec<usize>) {
        self.searches.fetch_add(1, Ordering::Relaxed);
        out.clear();
        out.extend(0..surface_count);
    }
}

#[derive(Debug, Default, Clone)]
struct Counters {
    lookups: Counter,
    mirror: Counter,
    face: Counter,
    searches: Counter,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Mirrors {
    /// Single TiO2 layers solved by navette.
    ThinFilm,
    /// Ideal splitters: the same geometry with no film to solve.
    Ideal,
}

/// The cascade of `tests/hero.rs`, four partial mirrors in a plate under an
/// eyebox detector, with everything it asks counted.
fn cascade(glass: Arc<dyn Material>, mirrors: Mirrors, counters: &Counters) -> Scene {
    let counted = |inner: Arc<dyn Material>| -> Arc<dyn Material> {
        Arc::new(CountingMaterial {
            inner,
            lookups: counters.lookups.clone(),
        })
    };
    let coating = |inner: Arc<dyn Coating>, calls: &Counter| -> Arc<dyn Coating> {
        Arc::new(CountingCoating {
            inner,
            calls: calls.clone(),
        })
    };
    let tio2: Arc<dyn Material> = Arc::new(Constant::real("TiO2", 2.35));
    let registry = Arc::new(MaterialRegistry::new().with(tio2).with(glass.clone()));
    let outside = counted(air());

    let mut builder = CascadeBuilder::new(counted(glass), outside.clone(), 2.0)
        .unwrap()
        .size(20.0, 6.0)
        .unwrap()
        .coat_faces(coating(Arc::new(IdealCoating::splitter(0.0)), &counters.face));
    let thicknesses = [35.0, 48.0, 62.0, 78.0];
    let reflectances = [0.10, 0.15, 0.20, 0.25];
    for (i, (&t_nm, &reflectance)) in thicknesses.iter().zip(&reflectances).enumerate() {
        let film: Arc<dyn Coating> = match mirrors {
            Mirrors::ThinFilm => {
                let stack = LayerStack::new(vec![LayerSpec::new("TiO2", t_nm)]);
                Arc::new(NavetteCoating::new(stack, registry.clone()))
            }
            Mirrors::Ideal => Arc::new(IdealCoating::splitter(reflectance)),
        };
        let x = -6.0 + 4.0 * i as f64;
        let spec = MirrorSpec::new(
            Vec3::new(x, 0.0, 1.0),
            1.4,
            5.0,
            (0.0, -45.0, 0.0),
            coating(film, &counters.mirror),
        )
        .unwrap();
        builder = builder.mirror(spec);
    }

    let mut scene = builder.build().unwrap().scene;
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::translation(Vec3::new(0.0, 0.0, 6.0)).unwrap())
        .with_aperture(Aperture::rectangular(16.0, 6.0));
    scene.push(
        SceneSurface::new(detector, outside.clone(), outside)
            .with_role(SurfaceRole::Detector)
            .named("eyebox"),
    );
    scene.with_broad_phase(Box::new(CountingSearch {
        searches: counters.searches.clone(),
    }))
}

/// A bare N-SF11 equilateral prism: no coating anywhere, and a dispersive
/// refraction at the first face.
fn prism(counters: &Counters) -> Scene {
    let counted = |inner: Arc<dyn Material>| -> Arc<dyn Material> {
        Arc::new(CountingMaterial {
            inner,
            lookups: counters.lookups.clone(),
        })
    };
    let outside = counted(air());
    let glass = counted(presets().get("N-SF11").unwrap());
    let section = PrismSection::equilateral(20.0).unwrap();
    let mut scene = PrismBuilder::new(glass, outside.clone(), section)
        .length_mm(20.0)
        .unwrap()
        .build()
        .unwrap()
        .scene;
    let detector = Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
        .with_frame(Frame::from_tilts_deg(Vec3::new(25.0, 4.0, 0.0), 0.0, 90.0, 0.0).unwrap())
        .with_aperture(Aperture::rectangular(25.0, 15.0));
    scene.push(
        SceneSurface::new(detector, outside.clone(), outside)
            .with_role(SurfaceRole::Detector)
            .named("prism_detector"),
    );
    scene.with_broad_phase(Box::new(CountingSearch {
        searches: counters.searches.clone(),
    }))
}

fn d65_domain() -> WavelengthDomain {
    let (lambdas, values) = illuminant_d65();
    let pairs: Vec<(f64, f64)> = lambdas.iter().copied().zip(values.iter().copied()).collect();
    let line = SpectralLine::tabulated(Spectrum::new(&pairs).unwrap(), 1.0).unwrap();
    WavelengthDomain::Spectral(SpectralSource::single(line).unwrap())
}

/// The source of the `f7_hero_n_on_a_waveguide` bench.
fn source() -> StochasticSource {
    StochasticSource::with_axes(Vec3::new(-12.0, 0.0, 1.0), Vec3::x(), Vec3::y(), 550.0)
        .unwrap()
        .with_pupil(PupilDomain::Rectangle {
            half_x_mm: 0.4,
            half_y_mm: 0.4,
        })
        .unwrap()
        .with_field(FieldDomain::Cone {
            half_angle_rad: 2.0_f64.to_radians(),
        })
        .unwrap()
        .with_wavelength(d65_domain())
        .unwrap()
        .with_sequence(Sequence::Sobol)
}

/// A beam onto the prism's left face near minimum deviation.
fn prism_source() -> StochasticSource {
    StochasticSource::with_axes(
        Vec3::new(-18.0, 5.0, 0.0),
        Vec3::new(0.95, 0.312_249_9, 0.0).normalize(),
        Vec3::z(),
        550.0,
    )
    .unwrap()
    .with_pupil(PupilDomain::Rectangle {
        half_x_mm: 0.5,
        half_y_mm: 0.5,
    })
    .unwrap()
    .with_wavelength(d65_domain())
    .unwrap()
    .with_sequence(Sequence::Sobol)
}

/// Totals over all bundles of one run.
#[derive(Debug, Default)]
struct Counts {
    searches: usize,
    interactions: usize,
    /// Interface evaluations: one per wavelength per interaction.
    evaluations: usize,
    mirror_calls: usize,
    face_calls: usize,
    /// Interactions met by a bundle still carrying all its wavelengths.
    whole: usize,
    splits: usize,
    never_split: usize,
    hits: usize,
    whole_hits: usize,
}

fn run<const N: usize>(tracer: &Tracer<'_>, source: &StochasticSource, counters: &Counters) -> Counts {
    let importance = HeroImportance::new(
        &d65_domain(),
        &HeroDensity::Color {
            observer: Observer::Cie1931_2deg,
        },
    )
    .unwrap();
    let rays = source.sample_hero_batch::<N>(BUNDLES, 4242, &importance).unwrap();
    assert!(
        rays.iter().all(|ray| ray.weights.iter().all(|&w| w > 0.0)),
        "every slot carries light, which the whole-bundle count relies on"
    );
    take(&counters.lookups);
    take(&counters.mirror);
    take(&counters.face);
    take(&counters.searches);
    let results = tracer.trace_hero(&rays, &HeroConfig::for_colour()).unwrap();

    let lookups = take(&counters.lookups);
    assert_eq!(lookups % 2, 0);
    let mut counts = Counts {
        searches: take(&counters.searches),
        evaluations: lookups / 2,
        mirror_calls: take(&counters.mirror),
        face_calls: take(&counters.face),
        ..Counts::default()
    };
    for result in &results {
        counts.interactions += result.interactions as usize;
        counts.splits += result.splits as usize;
        counts.never_split += usize::from(result.splits == 0);
        counts.hits += result.detector_hits.len();
        counts.whole_hits += result.detector_hits.iter().filter(|hit| !hit.terminated).count();
    }
    // A whole bundle is evaluated N times at a surface and a split one once.
    counts.whole = if N == 1 {
        counts.interactions
    } else {
        let extra = counts.evaluations - counts.interactions;
        assert_eq!(extra % (N - 1), 0);
        extra / (N - 1)
    };
    counts
}

fn print_row(n: usize, c: &Counts) {
    let per = |count: usize| count as f64 / BUNDLES as f64;
    println!(
        "{n:>2} {:>9.2} {:>9.2} {:>9.2} {:>9.2} {:>9.2} {:>9.2} {:>8.2} {:>6} {:>9.2} {:>9.2}",
        per(c.searches),
        per(c.interactions),
        per(c.evaluations),
        per(c.mirror_calls),
        per(c.face_calls),
        per(c.whole),
        per(c.splits),
        c.never_split,
        per(c.hits),
        per(c.whole_hits),
    );
}

#[test]
fn counts_per_bundle_at_each_width() {
    let config = TraceConfig {
        energy_cutoff: 1e-9,
        max_depth: 16,
        ..TraceConfig::default()
    };
    for mirrors in [Mirrors::ThinFilm, Mirrors::Ideal] {
        for (name, glass) in [
            (
                "flat_index",
                Arc::new(Constant::real("glass", 1.52)) as Arc<dyn Material>,
            ),
            ("n_bk7", presets().get("N-BK7").unwrap()),
        ] {
            let counters = Counters::default();
            let scene = cascade(glass, mirrors, &counters);
            let title = format!("cascade, {mirrors:?} mirrors, {name}");
            report(&title, &Tracer::new(&scene, &config), &source(), &counters);
        }
    }
    let counters = Counters::default();
    let scene = prism(&counters);
    report(
        "bare N-SF11 prism",
        &Tracer::new(&scene, &config),
        &prism_source(),
        &counters,
    );
}

/// Traces one scene at each width, prints the table and checks what must hold.
fn report(title: &str, tracer: &Tracer<'_>, source: &StochasticSource, counters: &Counters) {
    let rows = [
        (1, run::<1>(tracer, source, counters)),
        (2, run::<2>(tracer, source, counters)),
        (4, run::<4>(tracer, source, counters)),
        (8, run::<8>(tracer, source, counters)),
    ];
    println!("\n{title}, {BUNDLES} bundles, per bundle (nosplit is a count of bundles)");
    println!(" N  searches  interact  evaluate  mirror_c    face_c     whole   splits nosplit      hits whole_hit");
    for (n, counts) in &rows {
        print_row(*n, counts);
    }

    let single = &rows[0].1;
    assert!(single.interactions > 0 && single.hits > 0);
    assert_eq!(single.evaluations, single.interactions);
    for (n, counts) in &rows[1..] {
        // Each width follows each of its wavelengths through the same tree,
        // shared or not.
        assert!(counts.interactions >= single.interactions * 9 / 10, "N={n}");
        assert!(counts.interactions <= single.interactions * n * 11 / 10, "N={n}");
        assert!(counts.searches >= counts.interactions, "N={n}");
    }
}
