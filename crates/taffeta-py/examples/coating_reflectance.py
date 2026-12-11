"""Two layer stacks, and their exact reflectance over angle and wavelength.

`LayerStack.reflectance_at` is the exact solve, vectorised over `cos θ` and `λ`:
one quarter-wave MgF₂ film on glass — a single-layer anti-reflection coating —
and a six-pair TiO₂/SiO₂ Bragg mirror, which is the same code doing the opposite
job. With matplotlib installed a figure comes with the numbers, and without it
the numbers still do.

    python crates/taffeta-py/examples/coating_reflectance.py
"""

import numpy as np

import taffeta

#: The design wavelength of both stacks, nm.
DESIGN_NM = 550.0
#: The indices: a magnesium-fluoride film, titania, silica, and the two media.
MGF2 = 1.38
TIO2 = 2.35
SIO2 = 1.46
AIR = 1.0
GLASS = 1.52
#: The Bragg mirror's quarter-wave pairs: twelve films.
BRAGG_PAIRS = 6
#: The angles of incidence the two stacks are solved at, degrees.
ANGLES_DEG = (0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 85.0)
#: The wavelengths the two stacks are swept over, nm.
WAVELENGTHS_NM = np.linspace(450.0, 700.0, 11)


def registry() -> taffeta.MaterialRegistry:
    """The films' materials, under the names the stacks use."""
    entries = taffeta.MaterialRegistry()
    for material in (
        taffeta.Material.constant("MgF2", MGF2),
        taffeta.Material.constant("TiO2", TIO2),
        taffeta.Material.constant("SiO2", SIO2),
    ):
        entries.insert(material)
    return entries


def stacks() -> tuple[taffeta.LayerStack, taffeta.LayerStack]:
    """The anti-reflection film and the Bragg mirror, from their constructors."""
    anti_reflection = taffeta.LayerStack.quarter_wave_ar(
        DESIGN_NM, taffeta.Material.constant("MgF2", MGF2)
    )
    bragg = taffeta.LayerStack.bragg_mirror(
        DESIGN_NM,
        taffeta.Material.constant("TiO2", TIO2),
        taffeta.Material.constant("SiO2", SIO2),
        BRAGG_PAIRS,
    )
    return anti_reflection, bragg


def describe(name: str, stack: taffeta.LayerStack) -> None:
    """One line: how many films, which materials, and how thick."""
    films = f"{len(stack)} film" if len(stack) == 1 else f"{len(stack)} films"
    print(
        f"{name}: {films} ({', '.join(stack.materials())}), "
        f"{stack.thickness_nm:.1f} nm in total"
    )


def main() -> None:
    """Solve both stacks over the angle and wavelength sweeps, and print them."""
    materials = registry()
    anti_reflection, bragg = stacks()
    describe("anti-reflection", anti_reflection)
    describe("bragg mirror", bragg)

    cosines = np.cos(np.radians(ANGLES_DEG))
    print(f"\nat {DESIGN_NM:.0f} nm, against angle of incidence:")
    for name, stack in (("AR", anti_reflection), ("Bragg", bragg)):
        reflectance = stack.reflectance_at(cosines, DESIGN_NM, materials, AIR, GLASS)
        transmittance = stack.transmittance_at(cosines, DESIGN_NM, materials, AIR, GLASS)
        print(f"  {name}:")
        for angle, r, t in zip(ANGLES_DEG, reflectance, transmittance):
            print(f"    {angle:5.1f} deg  R {r:.6f}  T {t:.6f}")

    print(f"\nat normal incidence, against wavelength:")
    for name, stack in (("AR", anti_reflection), ("Bragg", bragg)):
        reflectance = stack.reflectance_at(1.0, WAVELENGTHS_NM, materials, AIR, GLASS)
        print(f"  {name}:")
        for wavelength, r in zip(WAVELENGTHS_NM, reflectance):
            print(f"    {wavelength:6.1f} nm  R {r:.6f}")

    normal = float(anti_reflection.reflectance_at(1.0, DESIGN_NM, materials, AIR, GLASS)[0])
    textbook = ((AIR * GLASS - MGF2 * MGF2) / (AIR * GLASS + MGF2 * MGF2)) ** 2
    print(
        f"\nthe single film at the design point: R {normal:.8f} "
        f"against the textbook {textbook:.8f}"
    )
    peak = float(np.max(bragg.reflectance_at(1.0, WAVELENGTHS_NM, materials, AIR, GLASS)))
    print(f"the mirror's highest reflectance in the sweep: {peak:.6f}")

    plot(materials, anti_reflection, bragg)


def plot(
    materials: taffeta.MaterialRegistry,
    anti_reflection: taffeta.LayerStack,
    bragg: taffeta.LayerStack,
) -> None:
    """The same sweeps as a figure, when matplotlib is installed."""
    try:
        import matplotlib.pyplot as plt
    except ImportError:
        print("\nmatplotlib is not installed: skipping the plot (pip install matplotlib)")
        return

    fine_angles = np.linspace(0.0, 89.0, 90)
    fine_wavelengths = np.linspace(450.0, 700.0, 251)
    figure, (angle_axes, wavelength_axes) = plt.subplots(1, 2, figsize=(11.0, 4.0))
    for name, stack, style in (
        ("AR, one MgF2 film", anti_reflection, "-"),
        (f"Bragg, {BRAGG_PAIRS} pairs", bragg, "--"),
    ):
        at_design = stack.reflectance_at(
            np.cos(np.radians(fine_angles)), DESIGN_NM, materials, AIR, GLASS
        )
        angle_axes.plot(fine_angles, at_design, style, label=name)
        over_band = stack.reflectance_at(1.0, fine_wavelengths, materials, AIR, GLASS)
        wavelength_axes.plot(fine_wavelengths, over_band, style, label=name)

    angle_axes.set(
        title=f"Reflectance against angle, {DESIGN_NM:.0f} nm",
        xlabel="angle of incidence (deg)",
        ylabel="R",
        ylim=(0.0, 1.05),
    )
    wavelength_axes.set(
        title="Reflectance at normal incidence",
        xlabel="wavelength (nm)",
        ylabel="R",
        ylim=(0.0, 1.05),
    )
    for axes in (angle_axes, wavelength_axes):
        axes.legend(fontsize="small")
        axes.grid(alpha=0.3)

    figure.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
