//! The detector's first algorithm, kept as a test oracle, and the checks and
//! timings that use it.
//!
//! [`recompute`] clears the map and sums every beam and every pair again. The
//! detector must agree with it whatever the order of the deposits.

#![allow(clippy::unwrap_used, clippy::expect_used)]

use std::sync::Arc;
use std::time::Instant;

use taffeta_core::geometry::Conic;
use taffeta_core::interaction::{Absorbing, TableEfficiency};
use taffeta_core::material::Constant;
use taffeta_core::polarization::JonesVector;
use taffeta_core::{Aperture, Frame, Material, Surface, Vec3};

use super::*;
use crate::beam::{BeamConfig, BeamLaunch, BeamTracer, MergePolicy};
use crate::plate::{EdgeWalls, Face, GratingSpec, SlabBuilder};
use crate::scene::SceneSurface;

const LAMBDA_NM: f64 = 532.0;

/// One beam with its key, as the first algorithm kept them.
struct Labeled {
    key: TraceKey,
    beam: FieldBeam,
}

/// Every beam of `trace`, labelled.
fn label(detector: &CoherenceDetector, scene: &Scene, trace: &PhasedBeamResult, tags: (usize, usize)) -> Vec<Labeled> {
    let key = TraceKey {
        wavelength_bits: trace.wavelength_nm().to_bits(),
        source_point: tags.0,
        polarization_state: tags.1,
    };
    let mut prepared = detector.nothing_prepared();
    detector.prepare(scene, trace, &mut prepared).unwrap();
    let PreparedBeams::Field(beams) = prepared.beams else {
        unreachable!("asked for fields")
    };
    beams.into_iter().map(|beam| Labeled { key, beam }).collect()
}

/// Adds `a ⊗ b† * factor` to a 2×2 coherency matrix.
fn add_outer_scaled(matrix: &mut [[Index; 2]; 2], a: &[Index; 2], b: &[Index; 2], factor: Index) {
    for i in 0..2 {
        for j in 0..2 {
            matrix[i][j] += a[i] * b[j].conj() * factor;
        }
    }
}

/// The optical path difference read once, at the overlap's centroid.
fn centroid_rule(mode: CoherenceMode, a: &FieldBeam, b: &FieldBeam, polygon: &Poly2, wavelength_nm: f64) -> Index {
    let lambda_mm = wavelength_nm * 1e-6;
    let Some(centroid) = polygon_centroid(polygon) else {
        return Index::new(0.0, 0.0);
    };
    let area = polygon.area();
    let delta_opl = a.phase.difference_mm(&b.phase, centroid);
    let weight = match mode {
        CoherenceMode::Incoherent => unreachable!("coherent mode handled above"),
        CoherenceMode::Coherent => 1.0,
        CoherenceMode::PartiallyCoherent { spectral_width_nm } => {
            gaussian_coherence_weight(delta_opl, wavelength_nm, spectral_width_nm)
        }
    };
    let phase = core::f64::consts::TAU * (delta_opl % lambda_mm) / lambda_mm;
    Index::from_polar(weight * area, phase)
}

/// Recomputes the cell maps from all beams with `rule` for each overlap.
fn recompute(
    grid: &CoherenceDetector,
    beams: &[Labeled],
    rule: impl Fn(&FieldBeam, &FieldBeam, &Poly2, f64) -> Index,
) -> (Vec<f64>, Vec<Stokes>) {
    let (nx, ny) = (grid.bins_x, grid.bins_y);
    let mut energy = vec![0.0; nx * ny];
    let mut stokes = vec![Stokes::default(); nx * ny];
    #[allow(clippy::cast_precision_loss)]
    let dx = (grid.extent_x_mm.1 - grid.extent_x_mm.0) / nx as f64;
    #[allow(clippy::cast_precision_loss)]
    let dy = (grid.extent_y_mm.1 - grid.extent_y_mm.0) / ny as f64;

    for iy in 0..ny {
        #[allow(clippy::cast_precision_loss)]
        let y0 = grid.extent_y_mm.0 + iy as f64 * dy;
        let y1 = y0 + dy;
        for ix in 0..nx {
            #[allow(clippy::cast_precision_loss)]
            let x0 = grid.extent_x_mm.0 + ix as f64 * dx;
            let x1 = x0 + dx;
            let Some(cell_poly) = Poly2::rect(x0, x1, y0, y1) else {
                continue;
            };
            let mut coherency = [[Index::new(0.0, 0.0); 2]; 2];
            let mut active: Vec<(usize, Vec<Poly2>)> = Vec::new();

            for (idx, Labeled { beam, .. }) in beams.iter().enumerate() {
                let [bx0, bx1, by0, by1] = beam.polygon.bbox();
                if bx1 <= x0 || bx0 >= x1 || by1 <= y0 || by0 >= y1 {
                    continue;
                }
                let overlap = beam.polygon.rect_overlap_area(x0, x1, y0, y1);
                if overlap <= 0.0 {
                    continue;
                }
                add_outer_scaled(&mut coherency, &beam.density, &beam.density, Index::new(overlap, 0.0));
                let clips = intersect_shapes(core::slice::from_ref(&beam.polygon), core::slice::from_ref(&cell_poly));
                if !clips.is_empty() {
                    active.push((idx, clips));
                }
            }

            for a in 0..active.len() {
                for c in (a + 1)..active.len() {
                    let (ai, a_clips) = &active[a];
                    let (ci, c_clips) = &active[c];
                    let (beam_a, beam_c) = (&beams[*ai], &beams[*ci]);
                    if beam_a.key != beam_c.key {
                        continue;
                    }
                    let wavelength_nm = f64::from_bits(beam_a.key.wavelength_bits);
                    let mut factor = Index::new(0.0, 0.0);
                    for polygon in intersect_shapes(a_clips, c_clips) {
                        factor += rule(&beam_a.beam, &beam_c.beam, &polygon, wavelength_nm);
                    }
                    let (a, c) = (&beam_a.beam.density, &beam_c.beam.density);
                    add_outer_scaled(&mut coherency, a, c, factor);
                    add_outer_scaled(&mut coherency, c, a, factor.conj());
                }
            }

            let idx = iy * nx + ix;
            energy[idx] = coherency[0][0].re + coherency[1][1].re;
            stokes[idx] = Stokes {
                s0: energy[idx],
                s1: coherency[0][0].re - coherency[1][1].re,
                s2: 2.0 * coherency[0][1].re,
                s3: -2.0 * coherency[0][1].im,
            };
        }
    }
    (energy, stokes)
}

/// Largest difference of the energy and Stokes maps, relative to each cell's
/// incoherent energy.
fn worst_difference(got: &CoherenceDetector, want: &(Vec<f64>, Vec<Stokes>), incoherent: &[f64]) -> f64 {
    let mut worst = 0.0_f64;
    for (cell, &scale) in incoherent.iter().enumerate() {
        let (g, w) = (&got.stokes_map()[cell], &want.1[cell]);
        assert_eq!(got.energy_map()[cell].to_bits(), g.s0.to_bits());
        for (g, w) in [
            (got.energy_map()[cell], want.0[cell]),
            (g.s1, w.s1),
            (g.s2, w.s2),
            (g.s3, w.s3),
        ] {
            if scale > 0.0 {
                worst = worst.max((g - w).abs() / scale);
            } else {
                assert_eq!((g, w), (0.0, 0.0), "cell {cell} is dark");
            }
        }
    }
    worst
}

fn material(n: f64) -> Arc<dyn Material> {
    Arc::new(Constant::real(format!("n{n}"), n))
}

fn detector_plane(z: f64, half: (f64, f64), centre_x: f64) -> SceneSurface {
    SceneSurface::new(
        Surface::new(Arc::new(Conic::plane()), Arc::new(Absorbing))
            .with_frame(Frame::translation(Vec3::new(0.0, 0.0, z)).unwrap())
            .with_aperture(Aperture::rectangular(half.0, half.1).decentered(centre_x, 0.0)),
        material(1.0),
        material(1.0),
    )
    .detector()
}

/// A pupil expander whose replicas overlap: every pair of beams is parallel.
fn expander() -> (Scene, usize) {
    let period = 380e-6;
    let table = |order, eta| {
        Arc::new(TableEfficiency {
            orders: vec![(order, eta)],
        })
    };
    let in_coupler = GratingSpec::new(Aperture::rectangular(2.5, 3.0), period, 0.0, vec![1], table(1, 1.0)).unwrap();
    let out_coupler = GratingSpec::new(
        Aperture::rectangular(5.0, 3.0).decentered(7.0, 0.0),
        period,
        0.0,
        vec![-1],
        table(-1, 0.3),
    )
    .unwrap();
    let mut plate = SlabBuilder::new(material(1.8), material(1.0), 1.0)
        .unwrap()
        .size(14.0, 3.0)
        .unwrap()
        .region(Face::Bottom, in_coupler)
        .region(Face::Top, out_coupler)
        .walls(EdgeWalls::absorbing())
        .build()
        .unwrap();
    let id = plate.scene.push(detector_plane(5.0, (8.0, 3.0), 7.0));
    (plate.scene, id)
}

fn config() -> BeamConfig {
    BeamConfig::default()
        .with_merge(MergePolicy::None)
        .with_piece_cutoff(false)
        .with_polarized(true)
        .with_energy_cutoff(1e-12)
        .with_max_depth(64)
}

/// One expander trace; the launch moves with `shift` and its state varies.
fn expander_trace(scene: &Scene, shift: f64, wavelength_nm: f64, state: JonesVector) -> PhasedBeamResult {
    let launch = BeamLaunch::new(
        vec![
            Vec3::new(-2.0 + shift, -1.0, -5.0),
            Vec3::new(2.0 + shift, -1.1, -5.0),
            Vec3::new(1.9 + shift, 1.0, -5.0),
            Vec3::new(-2.0 + shift, 0.9, -5.0),
        ],
        Vec3::z(),
        wavelength_nm,
        1.0,
    )
    .unwrap()
    .with_jones(state);
    let config = config();
    BeamTracer::new(scene, &config)
        .unwrap()
        .trace_field_with_phase(&launch)
        .unwrap()
}

fn empty(id: usize, mode: CoherenceMode) -> CoherenceDetector {
    CoherenceDetector::new(id, 28, 6, (0.0, 14.0), (-3.0, 3.0), mode).unwrap()
}

/// Traces and tags with interleaved keys: A, B, A, C, B, A and a second
/// wavelength under A's tags.
fn interleaved(scene: &Scene) -> Vec<(PhasedBeamResult, (usize, usize))> {
    let h = JonesVector::linear_horizontal();
    let tilted = JonesVector::new(Index::new(0.6, 0.1), Index::new(-0.3, 0.7));
    [
        (0.0, LAMBDA_NM, h, (0, 0)),
        (0.1, LAMBDA_NM, tilted, (1, 0)),
        (0.2, LAMBDA_NM, tilted, (0, 0)),
        (0.0, LAMBDA_NM, h, (0, 1)),
        (-0.1, LAMBDA_NM, h, (1, 0)),
        (0.3, LAMBDA_NM, h, (0, 0)),
        (0.3, 520.0, h, (0, 0)),
    ]
    .map(|(shift, wavelength, state, tags)| (expander_trace(scene, shift, wavelength, state), tags))
    .into()
}

const PARTIAL: CoherenceMode = CoherenceMode::PartiallyCoherent {
    spectral_width_nm: 0.05,
};

#[test]
fn incremental_deposits_equal_the_full_recompute() {
    let (scene, id) = expander();
    let traces = interleaved(&scene);
    for mode in [CoherenceMode::Coherent, PARTIAL] {
        let mut detector = empty(id, mode);
        let mut incoherent = empty(id, CoherenceMode::Incoherent);
        let mut labeled = Vec::new();
        let mut worst = 0.0_f64;
        for (trace, tags) in &traces {
            detector.accumulate(&scene, trace, tags.0, tags.1).unwrap();
            incoherent.accumulate(&scene, trace, tags.0, tags.1).unwrap();
            labeled.extend(label(&detector, &scene, trace, *tags));
            // After every call: the map is always current.
            let want = recompute(&detector, &labeled, |a, b, polygon, nm| {
                centroid_rule(mode, a, b, polygon, nm)
            });
            worst = worst.max(worst_difference(&detector, &want, incoherent.energy_map()));
        }
        assert_eq!(detector.kept_beams(), labeled.len());
        println!(
            "{mode:?}: {} beams, worst relative difference {worst:.3e}",
            labeled.len()
        );
        assert!(worst <= 1e-12, "{mode:?}: {worst:.3e}");
        // The interference is really there, across calls too.
        let modulation = detector
            .energy_map()
            .iter()
            .zip(incoherent.energy_map())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        assert!(modulation > 1e-3, "{mode:?}: {modulation:.3e}");
    }
}

#[test]
fn a_complete_group_equals_separate_deposits_and_keeps_nothing() {
    let (scene, id) = expander();
    let traces = interleaved(&scene);
    for mode in [CoherenceMode::Coherent, PARTIAL, CoherenceMode::Incoherent] {
        let mut separate = empty(id, mode);
        let mut incoherent = empty(id, CoherenceMode::Incoherent);
        for (trace, tags) in &traces {
            separate.accumulate(&scene, trace, tags.0, tags.1).unwrap();
            incoherent.accumulate(&scene, trace, 0, 0).unwrap();
        }
        let mut grouped = empty(id, mode);
        for tags in [(0, 0), (1, 0), (0, 1)] {
            let group = traces.iter().filter(|(_, t)| *t == tags).map(|(trace, _)| trace);
            grouped
                .accumulate_complete_group(&scene, group, tags.0, tags.1)
                .unwrap();
        }
        assert_eq!((grouped.kept_beams(), grouped.kept_bytes()), (0, 0));
        let want = (separate.energy.clone(), separate.stokes.clone());
        let worst = if mode == CoherenceMode::Incoherent {
            let pairs = grouped.energy.iter().zip(&separate.energy);
            pairs.map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
        } else {
            worst_difference(&grouped, &want, incoherent.energy_map())
        };
        println!("{mode:?}: grouped against separate {worst:.3e}");
        assert!(worst <= 1e-12, "{mode:?}: {worst:.3e}");
    }
}

/// Three plane waves crossing on a plain detector. Fringes are 1 to 12 µm wide.
fn crossing_traces() -> (Scene, usize, Vec<PhasedBeamResult>) {
    let mut scene = Scene::new();
    let id = scene.push(detector_plane(1.0, (5.0, 5.0), 0.0));
    let config = config();
    let traces = [(0.0, 0.0), (0.05, 0.01), (-0.3, 0.4)]
        .map(|(x, y): (f64, f64)| {
            let direction = Vec3::new(x, y, (1.0 - x * x - y * y).sqrt());
            let corners = [(-0.5, -0.4), (0.5, -0.5), (0.3, 0.5), (-0.4, 0.4)];
            let launch = BeamLaunch::new(
                // Aimed at the same spot of the detector.
                corners.map(|(u, v)| Vec3::new(u - x, v - y, 0.0)).into(),
                direction,
                LAMBDA_NM,
                1.0,
            )
            .unwrap()
            .with_jones(JonesVector::linear_45());
            let tracer = BeamTracer::new(&scene, &config).unwrap();
            tracer.trace_field_with_phase(&launch).unwrap()
        })
        .into();
    (scene, id, traces)
}

#[test]
fn crossing_beams_agree_with_the_full_recompute() {
    let (scene, id, traces) = crossing_traces();
    for mode in [
        CoherenceMode::Coherent,
        CoherenceMode::PartiallyCoherent { spectral_width_nm: 5.0 },
    ] {
        for (bins, half) in [(5, 0.6), (4, 0.01), (6, 0.0005)] {
            let grid = |mode| CoherenceDetector::new(id, bins, bins, (-half, half), (-half, half), mode).unwrap();
            let mut detector = grid(mode);
            let mut incoherent = grid(CoherenceMode::Incoherent);
            let mut labeled = Vec::new();
            for (i, trace) in traces.iter().chain(&traces).enumerate() {
                detector.accumulate(&scene, trace, i % 2, 0).unwrap();
                incoherent.accumulate(&scene, trace, 0, 0).unwrap();
                labeled.extend(label(&detector, &scene, trace, (i % 2, 0)));
            }
            let exact = recompute(&detector, &labeled, |a, b, polygon, nm| {
                detector.mutual_coherence(a, b, polygon, nm)
            });
            let worst = worst_difference(&detector, &exact, incoherent.energy_map());
            let centroid = recompute(&detector, &labeled, |a, b, polygon, nm| {
                centroid_rule(mode, a, b, polygon, nm)
            });
            let old = worst_difference(&detector, &centroid, incoherent.energy_map());
            let cell_um = 2e3 * half / f64::from(u32::try_from(bins).unwrap());
            println!("{mode:?}, {cell_um:.2} um cells: {worst:.1e}; the centroid rule was off by {old:.1e}");
            assert!(worst < 1e-12, "{worst:.3e}");
        }
    }
}

/// A digest of the maps in every mode, to compare two builds on one machine.
#[test]
#[ignore = "prints a digest; compares nothing"]
fn print_map_digest() {
    let (scene, id) = expander();
    let (crossing, crossing_id, crossing_traces) = crossing_traces();
    for mode in [CoherenceMode::Incoherent, CoherenceMode::Coherent, PARTIAL] {
        let mut parallel = empty(id, mode);
        for (trace, tags) in interleaved(&scene) {
            parallel.accumulate(&scene, &trace, tags.0, tags.1).unwrap();
        }
        let mut crossed = CoherenceDetector::new(crossing_id, 9, 7, (-0.6, 0.6), (-0.5, 0.6), mode).unwrap();
        for trace in &crossing_traces {
            crossed.accumulate(&crossing, trace, 0, 0).unwrap();
        }
        for (name, detector) in [("parallel", parallel), ("crossing", crossed)] {
            let mut hash = 0xcbf2_9ce4_8422_2325_u64;
            let stokes = detector.stokes_map().iter().flat_map(|s| [s.s0, s.s1, s.s2, s.s3]);
            for value in detector.energy_map().iter().copied().chain(stokes) {
                for byte in value.to_le_bytes() {
                    hash = (hash ^ u64::from(byte)).wrapping_mul(0x0100_0000_01b3);
                }
            }
            println!("digest {mode:?} {name}: {hash:016x}");
        }
    }
}

/// Median, smallest and largest value.
fn spread(mut values: Vec<f64>) -> (f64, f64, f64) {
    values.sort_by(f64::total_cmp);
    (values[values.len() / 2], values[0], values[values.len() - 1])
}

/// Time and memory of the first algorithm, `accumulate` and the complete-group
/// call. Tracing is not timed. The three are interleaved in every round.
#[test]
#[ignore = "timing: run alone, in release"]
fn bench_source_points() {
    const ROUNDS: usize = 7;
    let (scene, id) = expander();
    println!(
        "points beams | old ms | accumulate: ms, old/new median [min, max] | group: ms, old/new median [min, max]"
    );
    println!("             | kept beams and bytes: old and accumulate, group");
    for points in [1_usize, 16, 128] {
        #[allow(clippy::cast_precision_loss)]
        let traces: Vec<_> = (0..points)
            .map(|i| {
                let shift = 0.3 * i as f64 / points as f64;
                expander_trace(&scene, shift, LAMBDA_NM, JonesVector::linear_horizontal())
            })
            .collect();
        let mode = CoherenceMode::Coherent;
        let mut old_ms = Vec::new();
        let mut times: [Vec<f64>; 2] = Default::default();
        let mut ratios: [Vec<f64>; 2] = Default::default();
        let mut kept = [(0, 0); 2];
        // The oracle's cost grows with the square of the source points.
        for _ in 0..ROUNDS {
            let grid = empty(id, mode);
            let start = Instant::now();
            let mut labeled = Vec::new();
            for (i, trace) in traces.iter().enumerate() {
                labeled.extend(label(&grid, &scene, trace, (i, 0)));
                std::hint::black_box(recompute(&grid, &labeled, |a, b, polygon, nm| {
                    centroid_rule(mode, a, b, polygon, nm)
                }));
            }
            let old = start.elapsed().as_secs_f64() * 1e3;
            old_ms.push(old);

            for (which, kept) in kept.iter_mut().enumerate() {
                let mut detector = empty(id, mode);
                let start = Instant::now();
                for (i, trace) in traces.iter().enumerate() {
                    if which == 0 {
                        detector.accumulate(&scene, trace, i, 0).unwrap();
                    } else {
                        detector.accumulate_complete_group(&scene, [trace], i, 0).unwrap();
                    }
                }
                let new = start.elapsed().as_secs_f64() * 1e3;
                std::hint::black_box(detector.energy_map());
                times[which].push(new);
                ratios[which].push(old / new);
                *kept = (detector.kept_beams(), detector.kept_bytes());
            }
        }
        let beams: usize = traces.iter().map(|t| t.detector_beams().len()).sum();
        let [a, g] = ratios.map(spread);
        let [ta, tg] = times.map(spread);
        println!(
            "{points:6} {beams:5} | {:.3} | {:.3}, {:.2} [{:.2}, {:.2}] | {:.3}, {:.2} [{:.2}, {:.2}]",
            spread(old_ms).0,
            ta.0,
            a.0,
            a.1,
            a.2,
            tg.0,
            g.0,
            g.1,
            g.2
        );
        println!("             | {:?}, {:?}", kept[0], kept[1]);
    }
}
