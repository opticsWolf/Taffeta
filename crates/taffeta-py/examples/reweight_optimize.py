"""M1c optimisation demo: trace once, optimise per-facet thin-film coatings for
a linearly s-polarized source, and verify the final design by full retrace.
"""

from __future__ import annotations

import time
import numpy as np
import taffeta


def build_facet_array(
    thicknesses_nm: list[float],
    *,
    wavelength_nm: float = 532.0,
    half_width: float = 10.0,
    half_height: float = 8.0,
    first_x: float = -3.0,
    pitch: float = 1.2,
) -> tuple[taffeta.FacetArray, int, tuple[float, float], tuple[float, float]]:
    n_plate = 1.75
    n_prism = 1.70
    momentum = 1.40
    thickness = 1.5
    eye_relief = 8.0

    glass = taffeta.Material.constant("plate", n_plate)
    prism = taffeta.Material.constant("prism", n_prism)
    air = taffeta.Material.constant("air", 1.0)
    sio2 = taffeta.Material.constant("SiO2", 1.46)
    registry = taffeta.MaterialRegistry()
    registry.insert(sio2)
    registry.insert(glass)

    facet_geom = taffeta.out_coupling_facet(momentum / n_plate)
    coatings = [
        taffeta.Coating(
            taffeta.LayerStack([taffeta.Layer("SiO2", d)]),
            registry,
        )
        for d in thicknesses_nm
    ]
    row = taffeta.FacetRow(
        first_center_mm=(first_x, 0.0, thickness / 2.0),
        step=(1.0, 0.0, 0.0),
        pitch_mm=pitch,
        normal=facet_geom.normal,
        half_length_mm=half_height,
        coatings=coatings,
    )
    array = (
        taffeta.FacetArrayBuilder(glass, air, thickness)
        .size(half_width, half_height)
        .row(row)
        .walls(taffeta.EdgeWalls.absorbing())
        .build()
    )
    array.attach(
        taffeta.IncouplingPrism(
            prism, taffeta.GuidedBeam.momentum(momentum), wavelength_nm, 0.0
        )
    )
    eye = array.add_detector(
        taffeta.Detector("eye", thickness + eye_relief, half_width, half_height)
    )
    span = pitch * (len(thicknesses_nm) - 1)
    return array, eye, (first_x, first_x + span), (-half_height, half_height)


def make_launch(
    array: taffeta.FacetArray,
    *,
    half_width: float = 10.0,
    wavelength_nm: float = 532.0,
) -> taffeta.BeamLaunch:
    d = array.input_direction
    assert d is not None
    x = -half_width
    bx, by, bz = 0.5 * d[0], 0.5 * d[1], 0.5 * d[2]
    poly = [
        (x - bx, -1.0 - by, 0.30 - bz),
        (x - bx, 1.0 - by, 0.30 - bz),
        (x - bx, 1.0 - by, 1.20 - bz),
        (x - bx, -1.0 - by, 1.20 - bz),
    ]
    return taffeta.BeamLaunch(poly, d, wavelength_nm, 1.0)


def run_demo() -> tuple[float, float, float]:
    wavelength_nm = 532.0
    n_facets = 10
    init_thicks = [30.0] * n_facets

    array, eye, extent_x, extent_y = build_facet_array(init_thicks, wavelength_nm=wavelength_nm)
    launch = make_launch(array, wavelength_nm=wavelength_nm)

    # Trace geometry ONCE with a finite cutoff; `culled_power_bound` bounds any
    # energy arriving at cut points under each candidate design.
    cfg = taffeta.BeamConfig(energy_cutoff=1e-6, max_depth=14, eyebox=eye)
    tracer = taffeta.BeamTracer(cfg)
    t0 = time.perf_counter()
    table = tracer.trace_polarized_reweight(array, launch, extent_x, extent_y, n_facets, 1)
    build_ms = (time.perf_counter() - t0) * 1e3

    glass = taffeta.Material.constant("plate", 1.75)
    sio2 = taffeta.Material.constant("SiO2", 1.46)
    registry = taffeta.MaterialRegistry()
    registry.insert(sio2)
    registry.insert(glass)
    facet_ids = array.facets
    pol = taffeta.SourcePolarization.linear_s()

    def eval_thicks(thicks: list[float]) -> taffeta.PolarizedReweightResult:
        design = taffeta.CoatingDesign()
        for fid, d in zip(facet_ids, thicks, strict=True):
            coat = taffeta.Coating(taffeta.LayerStack([taffeta.Layer("SiO2", d)]), registry)
            design.set(fid, coat)
        return table.evaluate(design, pol, wavelength_nm)

    init_res = eval_thicks(init_thicks)
    best = list(init_thicks)
    best_u = init_res.min_over_max
    eff_floor = 0.8 * init_res.efficiency
    bound_tol = 1e-4
    bound_warnings = 0

    evals = 1
    t_opt = time.perf_counter()
    for step in (15.0, 7.0, 3.0, 1.5, 0.5):
        for k in range(n_facets):
            cur = best[k]
            for delta in (-step, step):
                cand = min(120.0, max(10.0, cur + delta))
                if abs(cand - cur) < 1e-9:
                    continue
                trial = list(best)
                trial[k] = cand
                res = eval_thicks(trial)
                evals += 1
                if res.culled_power_bound > bound_tol:
                    bound_warnings += 1
                if res.efficiency >= eff_floor and res.min_over_max > best_u:
                    best = trial
                    best_u = res.min_over_max
    opt_ms = (time.perf_counter() - t_opt) * 1e3

    # Independent full polarized M1 retrace of the final design (cutoff = 0).
    opt_eval = eval_thicks(best)
    if opt_eval.culled_power_bound > bound_tol:
        print(
            f"Warning: final culled_power_bound ({opt_eval.culled_power_bound:.3e}) "
            f"exceeds tolerance ({bound_tol:.1e}); confirming via full retrace."
        )
    opt_array, opt_eye, opt_ex, opt_ey = build_facet_array(best, wavelength_nm=wavelength_nm)
    ref_cfg = taffeta.BeamConfig(
        energy_cutoff=0.0,
        max_depth=14,
        eyebox=opt_eye,
        merge="none",
        polarized=True,
    )
    ref_res = taffeta.BeamTracer(ref_cfg).trace_field(
        opt_array,
        launch.with_jones(1.0, 0.0, 0.0, 0.0),
    )
    ref_stokes = ref_res.stokes_cell_map(opt_ex, opt_ey, n_facets, 1)
    max_rel = float(
        np.max(np.abs(opt_eval.stokes_map - ref_stokes)) / max(float(np.max(ref_stokes[..., 0])), 1e-30)
    )
    deliv_diff = abs(opt_eval.delivered - ref_res.delivered)
    assert deliv_diff <= opt_eval.culled_power_bound + 1e-12

    print(
        f"Trace-once: {build_ms:.2f} ms (tree_nodes={table.tree_nodes}, cut_leaves={table.cut_leaves}, queries={table.unique_queries})\n"
        f"Coordinate search: {evals} evals in {opt_ms:.2f} ms ({opt_ms / evals:.3f} ms/eval, bound_warnings={bound_warnings})\n"
        f"Uniformity min/max (s-pol): {init_res.min_over_max:.4f} -> {best_u:.4f}\n"
        f"Efficiency: {init_res.efficiency:.4f} -> {opt_eval.efficiency:.4f}\n"
        f"Culled-tail bound: {opt_eval.culled_power_bound:.3e} (actual |reweight - retrace| = {deliv_diff:.3e})\n"
        f"Full-retrace verification max rel Stokes diff: {max_rel:.3e}"
    )
    return init_res.min_over_max, best_u, max_rel


if __name__ == "__main__":
    run_demo()
