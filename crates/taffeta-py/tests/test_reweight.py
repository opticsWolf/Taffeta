"""Pytest suite for M1c: trace once, re-weight without retracing (scalar & polarized)."""

from __future__ import annotations

import numpy as np
import pytest
import taffeta


def _build_facet_array(
    thicknesses_nm: list[float],
    material_name: str = "SiO2",
    wavelength_nm: float = 532.0,
) -> tuple[taffeta.FacetArray, int, tuple[float, float], tuple[float, float]]:
    n_plate = 1.75
    n_prism = 1.70
    momentum = 1.40
    thickness = 1.5
    half_width = 10.0
    half_height = 8.0
    first_x = -2.0
    pitch = 1.2
    eye_relief = 8.0

    glass = taffeta.Material.constant("plate", n_plate)
    prism = taffeta.Material.constant("prism", n_prism)
    air = taffeta.Material.constant("air", 1.0)
    sio2 = taffeta.Material.constant("SiO2", 1.46)
    mgf2 = taffeta.Material.constant("MgF2", 1.38)
    tio2 = taffeta.Material.constant("TiO2", 2.35)
    registry = taffeta.MaterialRegistry()
    registry.insert(sio2)
    registry.insert(mgf2)
    registry.insert(tio2)
    registry.insert(glass)

    facet_geom = taffeta.out_coupling_facet(momentum / n_plate)
    coatings = [
        taffeta.Coating(
            taffeta.LayerStack([taffeta.Layer(material_name, d)]),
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


def _facet_launch(array: taffeta.FacetArray, wavelength_nm: float = 532.0) -> taffeta.BeamLaunch:
    d = array.input_direction
    assert d is not None
    x = -10.0
    bx, by, bz = 0.5 * d[0], 0.5 * d[1], 0.5 * d[2]
    poly = [
        (x - bx, -1.0 - by, 0.30 - bz),
        (x - bx, 1.0 - by, 0.30 - bz),
        (x - bx, 1.0 - by, 1.20 - bz),
        (x - bx, -1.0 - by, 1.20 - bz),
    ]
    return taffeta.BeamLaunch(poly, d, wavelength_nm, 1.0)


def test_scalar_reweight_matches_full_retrace_on_cascade() -> None:
    n_mirrors = 12
    glass = taffeta.Material.constant("glass", 1.5)
    air = taffeta.Material.constant("air", 1.0)
    thickness = 4.0 * n_mirrors + 10.0

    def build_cascade(rs: list[float]) -> tuple[taffeta.Cascade, int]:
        b = taffeta.CascadeBuilder(glass, air, thickness).size(20.0, 5.0)
        for k, r in enumerate(rs):
            b = b.mirror(
                taffeta.MirrorSpec(
                    center_mm=(0.0, 0.0, 2.0 + 4.0 * k),
                    half_width_mm=2.0,
                    half_height_mm=4.0,
                    tilt_deg=(0.0, 45.0, 0.0),
                ).reflectance(r)
            )
        c = b.build()
        det = c.add_detector(
            taffeta.Detector("top_det", thickness + 5.0, 20.0, 5.0)
        )
        return c, det

    base_r = [0.08] * n_mirrors
    c_base, eye = build_cascade(base_r)
    launch = taffeta.BeamLaunch(
        [(-0.8, -0.8, -1.0), (0.8, -0.8, -1.0), (0.8, 0.8, -1.0), (-0.8, 0.8, -1.0)],
        (0.0, 0.0, 1.0),
        532.0,
        1.0,
    )
    cfg = taffeta.BeamConfig(energy_cutoff=0.0, max_depth=64, eyebox=eye, merge="signature")
    table = taffeta.BeamTracer(cfg).trace_scalar_reweight(c_base, launch, (-5.0, 5.0), (-5.0, 5.0), 4, 4)
    assert table.unique_monomials > 0

    new_r = [0.04 + 0.015 * k for k in range(n_mirrors)]
    design = taffeta.ScalarDesign()
    for mid, r in zip(c_base.mirrors, new_r, strict=True):
        design.set(mid, "refracted", 1.0 - r)
    eval_res = table.evaluate(design)

    # Symmetric scalar topology check: assigning non-zero weight to an untraced
    # event key absent from the table (mirror reflected branch misses top_det,
    # and diffraction order 1 was never traced) must raise WaveguideError.
    bad_scalar = taffeta.ScalarDesign()
    bad_scalar.set(c_base.mirrors[0], "reflected", 0.1)
    with pytest.raises(taffeta.WaveguideError, match="untraced event"):
        table.evaluate(bad_scalar)
    bad_diff = taffeta.ScalarDesign()
    bad_diff.set(c_base.bottom, "diffracted", 0.2, order=1, side="transmit")
    with pytest.raises(taffeta.WaveguideError, match="untraced event"):
        table.evaluate(bad_diff)

    c_new, eye_new = build_cascade(new_r)
    ref = taffeta.BeamTracer(
        taffeta.BeamConfig(energy_cutoff=0.0, max_depth=64, eyebox=eye_new, merge="none")
    ).trace_field(c_new, launch)
    ref_map = ref.cell_map((-5.0, 5.0), (-5.0, 5.0), 4, 4)

    assert abs(eval_res.delivered - ref.delivered) / ref.delivered < 1e-12
    np.testing.assert_allclose(eval_res.cell_map, ref_map, rtol=1e-12, atol=1e-15)


def test_polarized_reweight_matches_retrace_to_1e_12_and_validity_checks() -> None:
    base_thicks = [20.0 + 4.0 * k for k in range(6)]
    array, eye, extent_x, extent_y = _build_facet_array(base_thicks)
    launch = _facet_launch(array)
    cfg = taffeta.BeamConfig(energy_cutoff=0.0, max_depth=14, eyebox=eye)
    table = taffeta.BeamTracer(cfg).trace_polarized_reweight(array, launch, extent_x, extent_y, 12, 2)
    assert table.tree_nodes > 0
    assert table.unique_queries > 0
    assert not table.is_dispersive

    glass = taffeta.Material.constant("plate", 1.75)
    mgf2 = taffeta.Material.constant("MgF2", 1.38)
    registry = taffeta.MaterialRegistry()
    registry.insert(mgf2)
    registry.insert(glass)
    new_thicks = [25.0 + 6.0 * k for k in range(6)]
    design = taffeta.CoatingDesign()
    for fid, d in zip(array.facets, new_thicks, strict=True):
        design.set(fid, taffeta.Coating(taffeta.LayerStack([taffeta.Layer("MgF2", d)]), registry))

    ref_array, ref_eye, ref_ex, ref_ey = _build_facet_array(new_thicks, material_name="MgF2")
    ref_tracer = taffeta.BeamTracer(
        taffeta.BeamConfig(energy_cutoff=0.0, max_depth=14, eyebox=ref_eye, merge="none", polarized=True)
    )

    for pol, jones in [
        (taffeta.SourcePolarization.linear_s(), (1.0, 0.0, 0.0, 0.0)),
        (taffeta.SourcePolarization.linear_p(), (0.0, 0.0, 1.0, 0.0)),
        (taffeta.SourcePolarization.circular_right(), (0.7071067811865476, 0.0, 0.0, -0.7071067811865476)),
    ]:
        got = table.evaluate(design, pol, 532.0)
        ref = ref_tracer.trace_field(ref_array, launch.with_jones(*jones))
        ref_stokes = ref.stokes_cell_map(ref_ex, ref_ey, 12, 2)
        np.testing.assert_allclose(got.stokes_map, ref_stokes, rtol=1e-12, atol=1e-14)
        np.testing.assert_allclose(got.power_map, ref_stokes[..., 0], rtol=1e-12, atol=1e-14)
        assert got.dop_map.shape == (2, 12)

    # Unpolarized equals 0.5 * (s + p).
    unpol = table.evaluate(design, taffeta.SourcePolarization.unpolarized(), 532.0)
    s_res = table.evaluate(design, taffeta.SourcePolarization.linear_s(), 532.0)
    p_res = table.evaluate(design, taffeta.SourcePolarization.linear_p(), 532.0)
    np.testing.assert_allclose(unpol.stokes_map, 0.5 * (s_res.stokes_map + p_res.stokes_map), rtol=1e-12, atol=1e-14)

    # Spectral evaluation on EqualPower samples.
    src = taffeta.SpectralSource(
        [
            taffeta.SpectralLine.gaussian(460.0, 1.0, 20.0),
            taffeta.SpectralLine.gaussian(532.0, 1.0, 25.0),
            taffeta.SpectralLine.gaussian(625.0, 1.0, 20.0),
        ]
    )
    wls, ws = src.discrete_samples("equal_power", 16)
    samples = [(float(wl), float(w)) for wl, w in zip(wls, ws, strict=True)]
    spec_res = table.evaluate_spectral(design, taffeta.SourcePolarization.linear_s(), samples)
    assert not spec_res.traced_per_wavelength
    assert spec_res.xyz_map.shape == (2, 12, 3)
    assert spec_res.delivered > 0.0
    assert np.isfinite(spec_res.max_delta_uv_prime)
    assert np.isfinite(spec_res.max_chroma_delta_e2000)

    # Validity check: coating on detector surface is refused.
    bad_det = taffeta.CoatingDesign()
    bad_det.set_ideal(eye, 0.5)
    with pytest.raises(taffeta.WaveguideError, match="non-interface"):
        table.evaluate(bad_det, taffeta.SourcePolarization.linear_s(), 532.0)

    # Validity check: coating turning TIR into partial transmission is flagged.
    tir_breaker = taffeta.CoatingDesign()
    tir_breaker.set_ideal(array.top, 0.5, 0.5)
    with pytest.raises(taffeta.WaveguideError, match="TIR"):
        table.evaluate(tir_breaker, taffeta.SourcePolarization.linear_s(), 532.0)

    # Culled-tail accounting: at finite cutoff, culled_power_bound >= |reweight - retrace(0)|.
    cut_table = taffeta.BeamTracer(
        taffeta.BeamConfig(energy_cutoff=1e-4, max_depth=14, eyebox=eye)
    ).trace_polarized_reweight(array, launch, extent_x, extent_y, 12, 2)
    assert cut_table.cut_leaves > 0
    cut_eval = cut_table.evaluate(design, taffeta.SourcePolarization.linear_s(), 532.0)
    ref0 = ref_tracer.trace_field(ref_array, launch.with_jones(1.0, 0.0, 0.0, 0.0))
    assert abs(cut_eval.delivered - ref0.delivered) <= cut_eval.culled_power_bound + 1e-13


def test_reweight_optimization_example_improves_uniformity_and_matches_retrace() -> None:
    import importlib.util
    from pathlib import Path

    ex_path = Path(__file__).resolve().parent.parent / "examples" / "reweight_optimize.py"
    spec = importlib.util.spec_from_file_location("reweight_optimize", ex_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    init_u, opt_u, max_rel = mod.run_demo()
    assert opt_u > init_u * 1.5
    assert max_rel < 1e-3
