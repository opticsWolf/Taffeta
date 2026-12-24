//! A6 T6: from a requirement and a yield to a tolerance budget.

#![allow(clippy::expect_used, clippy::unwrap_used)]

use serde_json::{Value, json};
use taffeta::tolerance::{
    BackFocus, BudgetAction, BudgetEntry, BudgetOutcome, BudgetRule, BudgetStatus, Design, Evaluation,
    InverseTolerancing, MeltCorrelation, Metric, MonteCarlo, NoCompensation, Requirement, ToleranceBudget,
    ToleranceFindingKind, ToleranceKind, ToleranceOptions, standard_values,
};
use taffeta_core::material::lines;
use taffeta_io::document::{AssemblyDocument, ComponentDocument, ComponentRef};
use taffeta_materials::presets::presets;
use taffeta_seq::Field;

/// Every kind a budget can hold.
const KINDS: [ToleranceKind; 9] = [
    ToleranceKind::Radius,
    ToleranceKind::Power,
    ToleranceKind::Irregularity,
    ToleranceKind::RotationalIrregularity,
    ToleranceKind::Tilt,
    ToleranceKind::Decenter,
    ToleranceKind::Thickness,
    ToleranceKind::Index,
    ToleranceKind::AbbeNumber,
];

fn surface(radius_mm: f64, tolerances: Value) -> Value {
    json!({
        "geometry": { "type": "conic", "radius_mm": radius_mm, "conic": 0.0 },
        "interaction": { "type": "refractive" },
        "aperture": { "outer": { "type": "circle", "radius_mm": 10.0 } },
        "tolerances": tolerances
    })
}

/// An N-BK7 singlet, R = 100 / -80, 5 mm thick, Ø 20 mm.
fn singlet_with(front: Value, rear: Value) -> ComponentDocument {
    let mut first = surface(100.0, front);
    first["to_next_mm"] = json!(5.0);
    first["medium_after"] = json!({ "ref": "N-BK7" });
    serde_json::from_value(json!({
        "format": "taffeta.component/1",
        "kind": "stack",
        "name": "singlet",
        "medium": { "ref": "N-BK7" },
        "surfaces": [first, surface(-80.0, rear)]
    }))
    .unwrap()
}

fn singlet() -> Design {
    Design::Component(Box::new(singlet_with(json!({}), json!({}))))
}

fn cooke_document() -> AssemblyDocument {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../taffeta-py/examples/data/cooke_toleranced.assembly.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn cooke() -> Design {
    Design::from_assembly(cooke_document(), &|_| None).unwrap()
}

/// The axial and the 5° RMS wavefront after a paraxial refocus, which is
/// quick to trace. The limits are multiples of the nominal values.
fn cooke_search(factor: f64, required_yield: f64) -> InverseTolerancing {
    let wavefront = |field| Metric::RmsWavefront {
        field,
        wavelength_nm: lines::D,
    };
    let evaluation = Evaluation::new(
        vec![wavefront(Field::on_axis()), wavefront(Field::angle_y(5.0))],
        lines::D,
    );
    let nominal = evaluation
        .measure(
            cooke()
                .model(&presets(), &ToleranceOptions::default())
                .unwrap()
                .nominal(),
        )
        .unwrap();
    let limits = nominal
        .values
        .iter()
        .map(|value| Some(Requirement::AtMost(value * factor)));
    let run = MonteCarlo {
        trials: 256,
        seed: 5,
        ..MonteCarlo::new(evaluation, limits.collect())
    };
    InverseTolerancing::new(run, required_yield)
}

fn solve(search: &InverseTolerancing, design: &Design) -> ToleranceBudget {
    search.solve(design, &presets(), &ToleranceOptions::default()).unwrap()
}

/// The focal length of the singlet, without refocusing, inside ±`limit`.
fn focal_length_search(limit: f64, required_yield: f64) -> InverseTolerancing {
    let evaluation = Evaluation::new(
        vec![Metric::FocalLength {
            wavelength_nm: lines::D,
        }],
        lines::D,
    )
    .with_compensator(NoCompensation);
    let nominal = evaluation
        .measure(
            singlet()
                .model(&presets(), &ToleranceOptions::default())
                .unwrap()
                .nominal(),
        )
        .unwrap()
        .values[0];
    let requirement = Requirement::Between(nominal - limit, nominal + limit);
    InverseTolerancing::new(MonteCarlo::new(evaluation, vec![Some(requirement)]), required_yield)
}

fn entry<'a>(budget: &'a ToleranceBudget, path: &str) -> &'a BudgetEntry {
    budget
        .entries
        .iter()
        .find(|entry| entry.path == path)
        .unwrap_or_else(|| panic!("no {path}"))
}

/// No value of `looser` is below the same value of `tighter`.
fn assert_no_tighter(looser: &ToleranceBudget, tighter: &ToleranceBudget) {
    assert_eq!(looser.entries.len(), tighter.entries.len());
    for (loose, tight) in looser.entries.iter().zip(&tighter.entries) {
        assert_eq!(loose.path, tight.path);
        assert!(
            loose.value >= tight.value,
            "{}: {} after {}",
            loose.path,
            loose.value,
            tight.value
        );
    }
}

#[test]
fn a_cooke_budget_holds_for_other_seeds() {
    let search = cooke_search(1.05, 0.9);
    let budget = solve(&search, &cooke());
    println!("{}", budget.reason);
    assert_eq!(budget.outcome, BudgetOutcome::Reached);
    assert!(budget.yielded().share.low >= 0.9);
    // It is not simply the tightest budget.
    assert!(budget.position[0] < budget.position[1], "{:?}", budget.position);
    let model = budget.design.model(&presets(), &ToleranceOptions::default()).unwrap();
    let mut run = search.run.clone();
    run.trials = 512;
    for seed in 100..110 {
        run.seed = seed;
        let share = run.run(&model).unwrap().yielded.share.value;
        println!("seed {seed}: {share:.4}");
        assert!(share >= 0.9, "seed {seed}: {share}");
    }
}

#[test]
fn a_looser_target_loosens_every_tolerance_or_leaves_it() {
    let design = cooke();
    let mut strict: Vec<ToleranceBudget> = Vec::new();
    for required_yield in [0.95, 0.7] {
        let mut before: Option<ToleranceBudget> = None;
        for (index, factor) in [1.001, 1.01, 1.02, 1.03, 1.05, 1.08, 1.12, 1.2, 1.5]
            .into_iter()
            .enumerate()
        {
            let budget = solve(&cooke_search(factor, required_yield), &design);
            println!("{required_yield} {factor}: {} at {:?}", budget.outcome, budget.position);
            if let Some(before) = &before {
                assert_no_tighter(&budget, before);
            }
            // A lower yield is a looser target too.
            match strict.get(index) {
                Some(strict) if required_yield < 0.9 => assert_no_tighter(&budget, strict),
                _ => strict.push(budget.clone()),
            }
            before = Some(budget);
        }
    }
    let ends = [&strict[0], &strict[8]].map(|budget| budget.position[0]);
    assert!(ends[0] > ends[1] + 20, "the ladder spans the path: {ends:?}");
}

/// The order also holds when the rounds run out.
#[test]
fn a_looser_target_is_no_tighter_when_the_rounds_run_out() {
    let mut before: Option<ToleranceBudget> = None;
    for limit in [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.2] {
        let mut search = focal_length_search(limit, 0.9);
        search.run.trials = 64;
        search.max_rounds = 2;
        let budget = solve(&search, &singlet());
        println!("±{limit}: {} at {:?}", budget.outcome, budget.position);
        assert!(budget.rounds.len() <= 2);
        if let Some(before) = &before {
            assert_no_tighter(&budget, before);
        }
        before = Some(budget);
    }
}

#[test]
fn every_way_to_miss_a_target_has_its_own_outcome() {
    let design = singlet();
    let mut nominal = focal_length_search(0.5, 0.9);
    nominal.run.requirements = vec![Some(Requirement::AtMost(10.0))];

    let tightest = focal_length_search(0.001, 0.9);

    // One of 64 passing builds more or less cannot show 99 %.
    let mut few = focal_length_search(50.0, 0.99);
    few.run.trials = 64;

    for (search, expected) in [
        (&nominal, BudgetOutcome::NominalMisses),
        (&tightest, BudgetOutcome::TightestMisses),
        (&few, BudgetOutcome::TooFewTrials),
    ] {
        let budget = solve(search, &design);
        println!("{}: {}", budget.outcome, budget.reason);
        assert_eq!(budget.outcome, expected);
        assert!(!budget.outcome.is_reached());
        assert_ne!(budget.outcome.is_unreachable(), budget.outcome.is_unfinished());
        // The best budget found is the tightest, and it was simulated.
        assert_eq!(budget.position[0], budget.position[1]);
        assert!(budget.yielded().share.low < search.required_yield);
        assert_eq!(budget.rounds.len(), 1);
    }
    // With 64 trials the first pass can miss by a step, and two rounds allow none.
    let mut rounds = focal_length_search(0.05, 0.9);
    rounds.run.trials = 64;
    rounds.max_rounds = 2;
    let mut trials = rounds.clone();
    trials.max_rounds = 64;
    trials.max_trials = 2 * 64 + 1;
    for (search, expected) in [
        (&rounds, BudgetOutcome::OutOfRounds),
        (&trials, BudgetOutcome::OutOfTrials),
    ] {
        let budget = solve(search, &design);
        println!("{}: {}", budget.outcome, budget.reason);
        assert_eq!(budget.outcome, expected);
        assert!(budget.outcome.is_unfinished() && budget.reason.contains("ran out"));
        assert_eq!((budget.rounds.len(), budget.trials), (2, 128));
        // The run that starts the search shows that the target is not out of reach.
        assert!(budget.rounds[0].passed && budget.position[0] < budget.position[1]);
    }
    // More effort finds it.
    trials.max_trials = 64 * 64;
    assert_eq!(solve(&trials, &design).outcome, BudgetOutcome::Reached);
}

/// Two tolerances whose budget can be worked out by hand.
///
/// The focal length changes by s₁t₁ and s₂t₂ at the limits. With costs c·r/t the
/// cheapest pair on a budget s₁²t₁² + s₂²t₂² has t₁³s₁²/(c₁r₁) = t₂³s₂²/(c₂r₂).
#[test]
fn two_tolerances_split_as_worked_out_by_hand() {
    let (front, glass) = (
        "surfaces[0].tolerances.form.power_fringes",
        "surfaces[0].medium_after.tolerances.delta_n",
    );
    let nominal_focus = {
        let n = 1.516_8_f64;
        move |c1: f64, dn: f64| {
            let (n, c2) = (n + dn, -1.0 / 80.0);
            1.0 / ((n - 1.0) * (c1 - c2 + (n - 1.0) * 5.0 * c1 * c2 / n))
        }
    };
    // Per fringe over Ø 20 mm, Δc = 8 · λ/2 / D²; per unit of index directly.
    let per_fringe = 8.0 * 546.07e-6 / 2.0 / 400.0;
    let f = nominal_focus(0.01, 0.0);
    let s1 = (nominal_focus(0.01 + per_fringe, 0.0) - f).abs();
    let s2 = (nominal_focus(0.01, 1e-5) - f).abs() / 1e-5;
    // A truncated normal at 2σ has a standard deviation of 0.4398 of its limit.
    let spread = 0.439_8;

    for (cost1, cost2) in [(1.0, 1.0), (8.0, 1.0), (1.0, 8.0)] {
        for limit in [0.05, 0.1, 0.2] {
            let mut search = focal_length_search(limit, 0.9);
            for kind in KINDS {
                search = search.with_kind(kind, BudgetRule::leave_out());
            }
            search = search
                .with_callout(front, BudgetRule::between(10.0, 0.1).with_cost(cost1))
                .with_callout(glass, BudgetRule::between(0.002, 0.0001).with_cost(cost2));
            let budget = solve(&search, &singlet());
            assert_eq!(budget.outcome, BudgetOutcome::Reached, "{}", budget.reason);
            assert_eq!(budget.entries.len(), 2);

            // By hand: the ladder pairs in the order of gain per cost, up to the first that fits.
            let row = |kind| standard_values(kind);
            let (power, index) = (row(ToleranceKind::Power), row(ToleranceKind::Index));
            let mut steps: Vec<(f64, usize)> = Vec::new();
            for (which, (row, s, cost)) in [(power, s1, cost1), (index, s2, cost2)].into_iter().enumerate() {
                for pair in row.values.windows(2) {
                    let gain = (s * spread).powi(2) * (pair[0].powi(2) - pair[1].powi(2));
                    steps.push((gain / (cost * row.reference * (1.0 / pair[1] - 1.0 / pair[0])), which));
                }
            }
            steps.sort_by(|a, b| b.0.total_cmp(&a.0));
            // 1024 trials need 940 passes, 91.8 %, which is 1.739 standard deviations of a normal.
            let mut level = [0, 0];
            let fits = |level: [usize; 2]| {
                let parts = [s1 * power.values[level[0]], s2 * index.values[level[1]]];
                1.739 * spread * parts[0].hypot(parts[1]) <= limit
            };
            for (_, which) in steps {
                if fits(level) {
                    break;
                }
                level[which] += 1;
            }
            let expected = [power.values[level[0]], index.values[level[1]]];
            let found = [entry(&budget, front).value, entry(&budget, glass).value];
            println!("costs {cost1}:{cost2}, ±{limit} mm: {found:?}, by hand {expected:?}");
            assert_eq!(found, expected);
            // The shares are those of the variances.
            let parts = [s1 * found[0], s2 * found[1]].map(|part| part * part);
            let share = parts[0] / (parts[0] + parts[1]);
            assert!((entry(&budget, front).share - share).abs() < 0.01);
            assert!((entry(&budget, front).sensitivity[0] / (s1 * found[0]) - 1.0).abs() < 0.01);
        }
    }
}

#[test]
fn the_document_is_what_was_simulated() {
    let search = cooke_search(1.05, 0.9);
    let budget = solve(&search, &cooke());
    assert!(budget.design.validate().iter().all(|diagnostic| !diagnostic.is_error()));
    let Design::Assembly { assembly, .. } = &budget.design else {
        panic!("an assembly stays one")
    };
    let text = serde_json::to_string_pretty(assembly).unwrap();
    let read: AssemblyDocument = serde_json::from_str(&text).unwrap();
    assert_eq!(&read, &**assembly);
    let model = Design::from_assembly(read, &|_| None)
        .unwrap()
        .model(&presets(), &ToleranceOptions::default())
        .unwrap();
    assert_eq!(search.run.run(&model).unwrap(), budget.confirmation);
    // The drawing says what the result says.
    let value: Value = serde_json::from_str(&text).unwrap();
    let rear = &value["instances"][2]["component"]["inline"]["surfaces"][1]["tolerances"];
    let path = "instances[C3].surfaces[1].tolerances";
    assert_eq!(
        rear["form"]["power_fringes"],
        entry(&budget, &format!("{path}.form.power_fringes")).value
    );
    assert_eq!(
        rear["centering"]["tilt_arcmin"],
        entry(&budget, &format!("{path}.centering.tilt_arcmin")).value
    );
    assert_eq!(rear["standard"], "ISO 10110");
    let shares: f64 = budget.entries.iter().map(|entry| entry.share).sum();
    assert!((shares - 1.0).abs() < 1e-12, "{shares}");
}

#[test]
fn a_dearer_tolerance_is_never_tighter() {
    let design = cooke();
    let paths: Vec<String> = solve(&cooke_search(1.05, 0.9), &design)
        .entries
        .iter()
        .filter(|entry| entry.share > 0.0)
        .map(|entry| entry.path.clone())
        .collect();
    let mut loosened = 0;
    for path in paths.iter().step_by(4) {
        let mut before = 0.0;
        for cost in [0.1, 1.0, 3.0, 30.0] {
            let mut search = cooke_search(1.05, 0.9).with_callout(path, BudgetRule::default().with_cost(cost));
            search.run.trials = 128;
            let value = entry(&solve(&search, &design), path).value;
            assert!(value >= before, "{path} at cost {cost}: {value} after {before}");
            loosened += usize::from(before > 0.0 && value > before);
            before = value;
        }
    }
    assert!(loosened > 5, "the cost weights do something: {loosened}");
}

#[test]
fn the_budget_does_not_depend_on_the_threads() {
    let on = |threads: usize| {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        pool.install(|| solve(&cooke_search(1.05, 0.9), &cooke()))
    };
    let one = on(1);
    let all = std::thread::available_parallelism().map_or(8, usize::from);
    for threads in [3, all] {
        let other = on(threads);
        assert_eq!(one.entries, other.entries);
        assert_eq!(one.confirmation, other.confirmation);
        assert_eq!(one.rounds, other.rounds);
        assert_eq!(one.design, other.design);
        assert_eq!((one.outcome, &one.reason), (other.outcome, &other.reason));
    }
}

#[test]
fn rules_fix_bound_and_leave_out() {
    let power = "surfaces[0].tolerances.form.power_fringes";
    let search = focal_length_search(0.5, 0.9)
        .with_callout(power, BudgetRule::fixed(1.7))
        .with_kind(ToleranceKind::Thickness, BudgetRule::between(0.05, 0.02))
        .with_kind(ToleranceKind::Irregularity, BudgetRule::leave_out());
    let budget = solve(&search, &singlet());
    let fixed = entry(&budget, power);
    assert_eq!(
        (fixed.value, fixed.status, fixed.allowed),
        (1.7, BudgetStatus::Fixed, None)
    );
    let thickness = entry(&budget, "surfaces[0].tolerances.to_next_mm");
    assert_eq!(thickness.allowed, Some([0.05, 0.02]));
    assert!((0.02..=0.05).contains(&thickness.value));
    assert!(
        budget
            .entries
            .iter()
            .all(|entry| entry.kind != ToleranceKind::Irregularity)
    );
    let left_out = budget
        .findings
        .iter()
        .filter(|finding| finding.kind == ToleranceFindingKind::NotBudgeted && finding.path.contains("irregularity"));
    assert_eq!(left_out.count(), 2);

    let refused = |search: InverseTolerancing| {
        let error = search
            .solve(&singlet(), &presets(), &ToleranceOptions::default())
            .unwrap_err();
        println!("{error}");
        error.to_string()
    };
    let base = || focal_length_search(0.5, 0.9);
    assert!(refused(base().with_callout("surfaces[7].tolerances.radius_mm", BudgetRule::default())).contains("[7]"));
    let between = base().with_kind(ToleranceKind::Tilt, BudgetRule::between(0.9, 0.6));
    assert!(refused(between).contains("no standard value"));
    assert!(refused(base().with_kind(ToleranceKind::Tilt, BudgetRule::default().with_cost(0.0))).contains("cost"));
    assert!(refused(base().with_kind(ToleranceKind::Tilt, BudgetRule::fixed(-1.0))).contains("positive"));
    let mut search = base();
    search.required_yield = 1.0;
    assert!(refused(search).contains("yield"));
    let mut search = base();
    search.max_rounds = 1;
    assert!(refused(search).contains("rounds"));
    let mut search = base();
    search.run.requirements = vec![None];
    assert!(refused(search).contains("requirement"));
}

/// What a document states already: a radius, a height in nm, a glass grade for
/// the whole part, an RMS form, and callouts no ray can see.
#[test]
fn stated_callouts_are_replaced_kept_or_reported() {
    let front = json!({
        "radius_mm": { "plus": 0.4 },
        "form": { "irregularity_nm": 273.035 },
        "slope": { "peak": 1.0, "unit": "mrad", "sampling_length_mm": 1.0 },
        "imperfections": { "count": 3, "grade_mm": 0.16 }
    });
    let rear = json!({ "form": { "power_nm": 819.105 } });
    let mut document = serde_json::to_value(singlet_with(front, rear)).unwrap();
    document["medium"]["tolerances"] = json!({ "delta_n": 0.001 });
    document["tolerances"] = json!({ "center_thickness_mm": { "plus": 0.1, "minus": -0.3 } });
    let design = Design::Component(Box::new(serde_json::from_value(document).unwrap()));

    let budget = solve(&focal_length_search(1.0, 0.9), &design);
    println!("{:#?}", budget.findings);
    let replaced = |path: &str| entry(&budget, path).replaced.unwrap();
    assert_eq!(replaced("surfaces[0].tolerances.radius_mm"), 0.4);
    assert!((replaced("surfaces[0].tolerances.form.irregularity_fringes") - 1.0).abs() < 1e-9);
    assert!((replaced("surfaces[1].tolerances.form.power_fringes") - 3.0).abs() < 1e-9);
    assert_eq!(replaced("medium.tolerances.delta_n"), 0.001);
    assert!((replaced("tolerances.center_thickness_mm") - 0.2).abs() < 1e-12);
    // The radius stands for the power of the front surface.
    let power = "surfaces[0].tolerances.form.power_fringes";
    assert!(budget.entries.iter().all(|entry| entry.path != power));
    // A budget value never exceeds what its own rule allows.
    assert!(entry(&budget, "surfaces[0].tolerances.radius_mm").value <= 2.0);
    for path in ["surfaces[0].tolerances.slope", "surfaces[0].tolerances.imperfections"] {
        assert!(budget.findings.iter().any(|finding| finding.path == path), "{path}");
    }
    assert!(budget.findings.iter().any(|finding| finding.detail.contains("datum A")));

    // Left out, a stated value is simulated as it stands.
    let keep = focal_length_search(1.0, 0.9).with_kind(ToleranceKind::Radius, BudgetRule::leave_out());
    let budget = solve(&keep, &design);
    let radius = entry(&budget, "surfaces[0].tolerances.radius_mm");
    assert_eq!((radius.status, radius.value), (BudgetStatus::Stated, 0.4));
    assert!(budget.entries.iter().all(|entry| entry.path != power));
}

/// One part used twice, by name, has one drawing and so one set of values.
#[test]
fn a_part_used_twice_gets_one_budget() {
    let assembly: AssemblyDocument = serde_json::from_value(json!({
        "format": "taffeta.assembly/1",
        "name": "pair",
        "instances": [
            { "id": "L1", "component": { "path": "lens.json" },
              "frame": { "decenter_mm": [0.0, 0.0, 0.0], "tilt_deg": [0.0, 0.0, 0.0] } },
            { "id": "L2", "component": { "path": "lens.json" },
              "frame": { "decenter_mm": [0.0, 0.0, 8.0], "tilt_deg": [0.0, 0.0, 0.0] } }
        ]
    }))
    .unwrap();
    let lens = singlet_with(json!({}), json!({}));
    let load = |reference: &ComponentRef| matches!(reference, ComponentRef::Path { .. }).then(|| lens.clone());
    let design = Design::from_assembly(assembly.clone(), &load).unwrap();
    assert!(Design::from_assembly(assembly, &|_| None).is_err());
    let spot = Metric::RmsSpot {
        field: Field::on_axis(),
        wavelengths_nm: vec![lines::F, lines::D, lines::C],
    };
    let evaluation = Evaluation::new(vec![spot.clone()], lines::D).with_compensator(BackFocus::best(spot));
    let options = ToleranceOptions::default();
    let nominal = evaluation
        .measure(design.model(&presets(), &options).unwrap().nominal())
        .unwrap()
        .values[0];
    let run = MonteCarlo {
        trials: 128,
        ..MonteCarlo::new(evaluation, vec![Some(Requirement::AtMost(1.02 * nominal))])
    };
    let search = InverseTolerancing::new(run, 0.8);
    let budget = search.solve(&design, &presets(), &options).unwrap();
    println!("{}", budget.reason);
    let Design::Assembly { parts, .. } = &budget.design else {
        panic!("an assembly stays one")
    };
    assert_eq!(parts.len(), 1);
    let model = budget.design.model(&presets(), &options).unwrap();
    for entry in &budget.entries {
        assert_eq!(entry.shared_with.len(), 1, "{}", entry.path);
        let paths = [&entry.path, &entry.shared_with[0]];
        let twice = model.tolerances().iter().filter(|t| paths.contains(&&t.path));
        assert_eq!(twice.count(), 2, "{}", entry.path);
    }

    // One melt behind both lenses is one draw, in one entry.
    let options = ToleranceOptions {
        melt: MeltCorrelation::PerGlass,
        ..Default::default()
    };
    let budget = search.solve(&design, &presets(), &options).unwrap();
    let index = budget.entries.iter().filter(|entry| entry.kind == ToleranceKind::Index);
    assert_eq!(index.count(), 1);
}

#[test]
fn an_asphere_gets_a_decenter_and_a_mirror_ladder_its_rules() {
    let mut document = serde_json::to_value(singlet_with(json!({}), json!({}))).unwrap();
    document["surfaces"][0]["geometry"]["conic"] = json!(-0.6);
    let design = Design::Component(Box::new(serde_json::from_value(document).unwrap()));
    let budget = solve(&focal_length_search(5.0, 0.9), &design);
    let decenters: Vec<_> = budget
        .entries
        .iter()
        .filter(|entry| entry.kind == ToleranceKind::Decenter)
        .collect();
    assert_eq!(decenters.len(), 1);
    assert_eq!(decenters[0].path, "surfaces[0].tolerances.centering.decenter_mm");
    // A tilt does not change the paraxial focal length, and the result says so.
    assert!(budget.findings.iter().any(|finding| {
        finding.kind == ToleranceFindingKind::NoEffect && finding.path.ends_with("irregularity_fringes")
    }));
    assert!(matches!(BudgetRule::default().action, BudgetAction::Vary { .. }));
}
