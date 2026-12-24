"""A cemented 50:50 beamsplitter cube, built from two prisms and one coated joint.

It is the catalogue's `optics.beamsplitter-cube.n-bk7-25`: two N-BK7 right-angle
halves whose shared hypotenuse carries a stack solved for half the light at 45°.

    python crates/taffeta-py/examples/beamsplitter_cube.py
"""

import numpy as np

import taffeta

#: The side of the cube, mm.
SIZE = 25.0
#: The design wavelength, nm.
NM = 587.5618


def build() -> taffeta.Assembly:
    """Two halves and the coated joint between them."""
    glass = taffeta.presets().get("N-BK7")
    assert glass is not None
    air = taffeta.Material.constant("air", 1.0)

    def half(name: str, points: list[tuple[float, float]]) -> taffeta.Prism:
        section = taffeta.PrismSection(points)
        return taffeta.PrismBuilder(glass, air, section).length_mm(SIZE).named(name).build()

    first = half("first", [(0.0, 0.0), (SIZE, 0.0), (0.0, SIZE)])
    second = half("second", [(SIZE, 0.0), (SIZE, SIZE), (0.0, SIZE)])

    tio2 = taffeta.Material.constant("TiO2", 2.35)
    sio2 = taffeta.Material.constant("SiO2", 1.46)
    registry = taffeta.MaterialRegistry()
    registry.insert(tio2)
    registry.insert(sio2)
    index = glass.n(NM)
    stack = taffeta.LayerStack.partial_mirror(NM, 0.5, index, index, 45.0, tio2, sio2)

    # Face 1 of the first half is its hypotenuse, and face 2 of the second.
    joint = taffeta.Joint.coated(taffeta.FaceRef(0, 1), taffeta.FaceRef(1, 2), taffeta.Coating(stack, registry))
    return (
        taffeta.AssemblyBuilder()
        .prism("first", first)
        .prism("second", second)
        .joint(joint.named("cement"))
        .build()
    )


def main() -> None:
    """Trace a beam into the cube and report where the light went."""
    cube = build()
    print(f"{cube!r}: joint surface {cube.surface_name(cube.joints[0][0])!r}")
    # A screen across the straight path, and one below the cube.
    through = cube.add_detector(taffeta.Detector("through", 45.0, 80.0, 80.0, tilt_y_deg=45.0))
    below = cube.add_detector(taffeta.Detector("below", -20.0, 80.0, 80.0, tilt_x_deg=-45.0))

    y, z = np.meshgrid(np.linspace(8.0, 17.0, 10), np.linspace(-4.0, 4.0, 9))
    origins = np.stack([np.full(y.size, -10.0), y.ravel(), z.ravel()], axis=1)
    directions = np.tile((1.0, 0.0, 0.0), (y.size, 1))
    batch = taffeta.Tracer(taffeta.TraceConfig.deterministic()).trace(cube, origins, directions, NM)

    total = float(batch.input.sum())
    shares = []
    for detector in (through, below):
        eyebox = taffeta.Eyebox.new(detector, 1, 1, (-80.0, 80.0), (-80.0, 80.0), 1, 1)
        eyebox.accumulate_rays(cube, batch)
        shares.append(eyebox.delivered(0, 0) / total)
    print(f"straight through {shares[0]:.4f}, turned down {shares[1]:.4f}")
    print(f"the ledger closes: {batch.closes(1e-12)}")


if __name__ == "__main__":
    main()
