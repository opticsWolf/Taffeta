"""Taffeta: optical design and ray tracing, in Python.

Every class and function here is a wrapper over a Rust type in one of the
Taffeta crates. Units are the engines': millimetres for lengths, nanometres for
wavelengths, degrees for the angles the builders take, radians where a name says
so.

Results that are collections come back as NumPy arrays: ray batches as
``(n, 3)`` arrays of points, spot diagrams as arrays of image coordinates, an
eyebox map as a ``(bins_y, bins_x)`` array, and a coating table's coefficients
as four arrays.

Errors mirror the Rust error enums: :class:`TaffetaError` is the umbrella
crate's own error and the base of one subclass per engine
(:class:`CoreError`, :class:`SeqError`, :class:`WaveguideError`,
:class:`CoatingError`, :class:`FormatError`, :class:`MaterialsError`). The
message is the Rust one, unchanged.
"""

import os
import pathlib
from collections import abc
from typing import Any, final

import numpy as np
import numpy.typing as npt

__version__: str

MIN_UNIFORMITY_BATCHES: int
"""Batches a uniformity error bar needs before it is calibrated (8)."""

def version() -> str:
    """The package version."""

# ---------------------------------------------------------------- exceptions

class TaffetaError(Exception):
    """A Taffeta build, import or trace step failed."""

class CoreError(TaffetaError):
    """A geometry, frame or ray call failed."""

class SeqError(TaffetaError):
    """The sequential engine refused a system, a launch or a trace."""

class WaveguideError(TaffetaError):
    """The waveguide engine refused a scene, a source or a ledger."""

class CoatingError(TaffetaError):
    """A layer stack could not be solved."""

class FormatError(TaffetaError):
    """A design file could not be read."""

class MaterialsError(TaffetaError):
    """A glass catalogue or a sample table could not be read."""

class GainError(TaffetaError):
    """A gain medium or a pump cannot be built from these numbers."""

# ------------------------------------------------------------------ sampling

class Sequence:
    """How a stochastic source or a sampled analysis draws its points.

    ``Sobol`` is Owen-scrambled and stratified over runs of ``2^m`` points from
    index zero, which is why a batch of a sampled loop is a power of two;
    ``Pseudo`` is the engine's own stream. Both are stateless and index-based,
    so a batch is bit-identical whatever the thread count.
    """

    @staticmethod
    def pseudo() -> Sequence:
        """Pseudo-random points from the engine's own stream."""

    @staticmethod
    def sobol() -> Sequence:
        """Owen-scrambled Sobol points, stratified over runs of ``2^m``."""

    def kind(self) -> str:
        """``"pseudo"`` or ``"sobol"``."""

class Spectrum:
    """A tabulated optical spectrum: ``(nm, weight)`` knots, sampled by inverse CDF.

    It stands in for a fixed wavelength or a uniform band wherever a source or a
    sampled MTF takes a wavelength distribution, so a measured LED or phosphor
    curve reaches the engine as the density it is.
    """

    def __init__(self, samples: abc.Sequence[tuple[float, float]]) -> None:
        """Strictly increasing ``(nm, weight)`` knots, at least two."""

    def bounds(self) -> tuple[float, float]:
        """The wavelength support ``(min_nm, max_nm)``."""

    def wavelengths(self) -> npt.NDArray[np.float64]:
        """The knot wavelengths, in nm."""

    def weights(self) -> npt.NDArray[np.float64]:
        """The knot weights, one per wavelength."""

    def pdf(self, wavelength_nm: float) -> float:
        """The normalized density at ``wavelength_nm``, in ``nm⁻¹``."""

    def sample(self, u: float) -> float:
        """The inverse CDF at ``u``: one wavelength in nm."""

    def __len__(self) -> int: ...

class SpectralLine:
    """One spectral emission line (or tabulated component) of a :class:`SpectralSource`."""

    @staticmethod
    def gaussian(
        centre_nm: float, fwhm_nm: float, weight: float = 1.0, cutoff: float = 3.0
    ) -> SpectralLine:
        """Symmetric Gaussian line with ``fwhm_nm`` and relative power ``weight``."""

    @staticmethod
    def lorentzian(
        centre_nm: float, fwhm_nm: float, weight: float = 1.0, cutoff: float = 3.0
    ) -> SpectralLine:
        """Symmetric Lorentzian line with ``fwhm_nm`` and relative power ``weight``."""

    @staticmethod
    def split_gaussian(
        centre_nm: float,
        fwhm_blue_nm: float,
        fwhm_red_nm: float,
        weight: float = 1.0,
        cutoff: float = 3.0,
    ) -> SpectralLine:
        """Asymmetric split-Gaussian line keeping its peak strictly at ``centre_nm``."""

    @staticmethod
    def skew_normal(
        centre_nm: float,
        fwhm_nm: float,
        skew: float,
        weight: float = 1.0,
        cutoff: float = 3.0,
    ) -> SpectralLine:
        """Azzalini skew-normal line with smooth asymmetric tail."""

    @staticmethod
    def tabulated(spectrum: Spectrum, weight: float = 1.0) -> SpectralLine:
        """Tabulated spectrum component (for measured LEDs or CIE illuminants)."""

    @property
    def centre_nm(self) -> float:
        """Nominal centre wavelength in nm."""

    @property
    def weight(self) -> float:
        """Relative optical power weight."""

    @property
    def cutoff(self) -> float:
        """Truncation half-width in FWHMs."""

    def support(self) -> tuple[float, float]:
        """Truncated wavelength support ``(min_nm, max_nm)``."""

    def shape_kind(self) -> str:
        """``"gaussian"``, ``"lorentzian"``, ``"split_gaussian"``, ``"skew_normal"`` or ``"tabulated"``."""

class SpectralSource:
    """Multi-line spectral source representing one normalized density ``S(λ)``."""

    def __init__(self, lines: abc.Sequence[SpectralLine]) -> None:
        """Builds a normalized multi-line source from one or more lines."""

    @staticmethod
    def single(line: SpectralLine) -> SpectralSource:
        """Builds a single-line spectral source."""

    @staticmethod
    def d65() -> SpectralSource:
        """Builds a CIE standard illuminant D65 spectral source (300–830 nm)."""

    def bounds(self) -> tuple[float, float]:
        """Combined wavelength support ``(min_nm, max_nm)``."""

    def pdf(self, wavelength_nm: float) -> float:
        """Normalized probability density ``S(λ)`` in ``nm⁻¹``."""

    def sample(self, u: float) -> float:
        """Inverse CDF at ``u`` in ``[0, 1)``, returning a wavelength in nm."""

    def mean_wavelength_nm(self) -> float:
        """Exact mean wavelength of the continuous density, in nm."""

    def variance_nm2(self) -> float:
        """Exact variance of the continuous density, in ``nm²``."""

    def normalized_weights(self) -> npt.NDArray[np.float64]:
        """Normalized relative power weights of each line (summing to 1)."""

    def discrete_samples(
        self,
        spacing: str = "equal_power",
        total: int | None = None,
        per_line: abc.Sequence[int] | None = None,
    ) -> tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """Generates a discrete ``(wavelengths_nm, weights)`` pair summing to 1."""

    def __len__(self) -> int: ...

def visible_wavelengths_pdf(lambda_nm: float) -> float:
    """Closed-form visible-spectrum importance PDF (Radziszewski et al. 2009) on 360–830 nm."""

def visible_wavelengths_cdf(lambda_nm: float) -> float:
    """Exact CDF corresponding to :func:`visible_wavelengths_pdf`."""

def sample_visible_wavelengths(u: float) -> tuple[float, float]:
    """Exact inverse CDF of :func:`visible_wavelengths_pdf`, returning ``(wavelength_nm, inv_pdf)``."""

def cie_xy(xyz: tuple[float, float, float]) -> tuple[float, float]:
    """CIE 1931 ``(x, y)`` chromaticity coordinates from ``(X, Y, Z)``."""

# ----------------------------------------------------------------- materials

class Material:
    """One material: a constant index, a model glass or a catalogue entry."""

    @staticmethod
    def constant(name: str, index: float, extinction: float = 0.0) -> Material:
        """An index that does not vary with wavelength; `extinction` is its `k`."""

    @staticmethod
    def vacuum() -> Material:
        """Vacuum, ``n = 1``."""

    @staticmethod
    def model_glass(name: str, nd: float, vd: float) -> Material:
        """A Schott-style model glass from its ``d``-line index and Abbe number."""

    @property
    def name(self) -> str:
        """The display name."""

    def n(self, wavelength_nm: float) -> float:
        """The real index at a vacuum wavelength in nm."""

    def nk(self, wavelength_nm: float) -> tuple[float, float]:
        """The complex index ``(n, k)`` at a vacuum wavelength in nm."""

    def bulk_extinction(self, wavelength_nm: float) -> float:
        """The extinction ``k`` for absorption along a path, at a vacuum wavelength in nm.

        A length ``L`` transmits ``exp(-4 pi k L / wavelength)``. For a catalogue
        glass it comes from the measured internal transmittance, which ``nk`` does
        not include. Otherwise it is the ``k`` of ``nk``. Outside the measured
        wavelengths it keeps the value at the nearest one.
        """

class MaterialLibrary:
    """Named materials a build resolves glass names through."""

    def __init__(self) -> None: ...
    @staticmethod
    def presets() -> MaterialLibrary:
        """The built-in presets: the glasses the reference prescriptions name."""

    @staticmethod
    def optical_materials() -> MaterialLibrary:
        """The built-in plastics, crystals, fused silicas, adhesives and liquids with a dispersion formula."""

    def extend(self, other: MaterialLibrary) -> None:
        """Adds every material of ``other``, replacing entries of the same name."""

    @staticmethod
    def from_glass_dir(path: str) -> MaterialLibrary:
        """Loads a directory of glass files, ``<root>/<vendor>/<glass>.json``."""

    def insert(self, material: Material) -> None:
        """Inserts a material under its own name."""

    def insert_as(self, name: str, material: Material) -> None:
        """Inserts a material under an explicit name."""

    def insert_index(self, name: str, index: float) -> None:
        """Inserts a wavelength-independent index under ``name``."""

    def insert_model_glass(self, name: str, nd: float, vd: float) -> None:
        """Inserts a model glass from its ``d``-line index and Abbe number."""

    def names(self) -> list[str]:
        """The names the catalogue holds, sorted."""

    def contains(self, name: str) -> bool:
        """Whether the catalogue holds the name."""

    def get(self, name: str) -> Material | None:
        """The material the name resolves to, or ``None``."""

    def closest_name(self, name: str) -> str | None:
        """The name a near miss most likely meant, or ``None``."""

    def __len__(self) -> int: ...

class AgfCatalog:
    """A parsed ``.agf`` glass catalogue."""

    @staticmethod
    def parse(text: str, vendor: str = "AGF") -> AgfCatalog:
        """Parses the text of an ``.agf`` file; ``vendor`` scopes its glasses."""

    @staticmethod
    def from_file(path: str, vendor: str | None = None) -> AgfCatalog:
        """Reads an ``.agf`` file; the vendor defaults to the one its name states."""

    def library(self) -> MaterialLibrary:
        """The glasses as a catalogue a build can resolve names through."""

    def names(self) -> list[str]:
        """The glass names in file order."""

    def findings(self) -> list[str]:
        """What could not be read, and the glasses without a usable formula."""

    def __len__(self) -> int: ...

def presets() -> MaterialLibrary:
    """The built-in presets, as a module-level function."""

def parse_agf_text(text: str, vendor: str = "AGF") -> AgfCatalog:
    """Parses the text of an ``.agf`` file into a catalogue."""

# ---------------------------------------------------------------- sequential

class Row:
    """One row of a prescription: a surface of infinite extent in local (x, y)."""

    @staticmethod
    def sphere(radius_mm: float, thickness_mm: float) -> Row:
        """A spherical (or conic, or plane) refracting row."""

    @staticmethod
    def even_asphere(
        radius_mm: float, thickness_mm: float, coefficients: abc.Sequence[float]
    ) -> Row:
        """An even-asphere row whose coefficients are the r², r⁴, … terms."""

    @staticmethod
    def mirror(radius_mm: float, thickness_mm: float) -> Row:
        """A reflecting row: the light returns into the medium it came from."""

    @staticmethod
    def grating(radius_mm: float, thickness_mm: float, period_mm: float, order: int) -> Row:
        """A plane diffractive row with a period and the order the trace follows."""

    @staticmethod
    def dummy(thickness_mm: float) -> Row:
        """A reference row that carries no optical power, only a gap."""

    def glass(self, name: str) -> Row:
        """The medium after this row, by catalogue name."""

    def index(self, index: float) -> Row:
        """The medium after this row, as a wavelength-independent index."""

    def semi_diameter(self, semi_diameter_mm: float) -> Row:
        """A fixed clear semi-diameter in mm."""

    def image(self) -> Row:
        """Makes this row the image surface, which may be curved.

        ``System.with_image_plane`` adds a flat one.
        """

    def solve_semi_diameter(self) -> Row:
        """Marks the row for the clear-aperture solve."""

    def conic(self, conic_constant: float) -> Row:
        """The conic constant."""

    def asphere(self, coefficients: abc.Sequence[float]) -> Row:
        """The even-asphere coefficients, r² first."""

    def tilt_deg(self, x_deg: float, y_deg: float, z_deg: float) -> Row:
        """A tilt of the row's frame, in degrees."""

    def decenter_mm(self, x_mm: float, y_mm: float, z_mm: float) -> Row:
        """A decenter of the row's vertex, in mm."""

    def with_grating(self, period_mm: float, order: int) -> Row:
        """The row's grating, replaced."""

    @property
    def radius_mm(self) -> float:
        """The vertex radius in mm."""

    @property
    def thickness_mm(self) -> float:
        """The gap to the next row in mm."""

class SystemBuilder:
    """Builds a :class:`System` from rows."""

    def __init__(self) -> None: ...
    def row(self, row: Row) -> SystemBuilder:
        """Appends a row."""

    def with_object_index(self, index: float) -> SystemBuilder:
        """The medium in front of the first surface, as an index."""

    def with_stop(self, index: int) -> SystemBuilder:
        """The index of the aperture stop among the rows."""

    def build(self, catalogue: MaterialLibrary) -> System:
        """Resolves the rows against a catalogue."""

class System:
    """A sequential prescription: surfaces in propagation order plus the object."""

    def with_image_plane(self, distance_mm: float, semi_diameter_mm: float | None = None) -> System:
        """The same system with a plane image surface added."""

    def with_stop(self, index: int) -> System:
        """The same system with index as its aperture stop."""

    def with_solved_apertures(self) -> System:
        """Marks every row's aperture for the footprint solve."""

    def with_bulk_absorption(self) -> System:
        """The same system with media that absorb along the path.

        Every trace and analysis of it then includes the loss inside the glass,
        from ``Material.bulk_extinction``. Off by default.
        """

    @property
    def bulk_absorption(self) -> bool:
        """Whether the media absorb along the path."""

    def without_clear_apertures(self) -> System:
        """The same system with every numeric clear aperture removed."""

    def resolve(self) -> ResolvedSystem:
        """The absolute configuration: frames, indices and directions resolved."""

    def semi_diameters_mm(self) -> list[float | None]:
        """The clear semi-diameters in mm, ``None`` where a row has none."""

    @property
    def stop_index(self) -> int | None:
        """The index of the aperture stop, if the system declares one."""

    @property
    def image_index(self) -> int | None:
        """The index of the image surface, if the system has one."""

    def __len__(self) -> int: ...

class ResolvedSystem:
    """A resolved system: absolute frames, indices and directions."""

    def paraxial(self, wavelength_nm: float) -> Paraxial:
        """The first-order model at a vacuum wavelength in nm."""

    def launcher(self, wavelength_nm: float) -> Launcher:
        """A launcher at a vacuum wavelength in nm."""

    def surface_cell_areas_mm2(
        self, grid: MapGrid, surface: int | None = None
    ) -> npt.NDArray[np.float64]:
        """The true area in mm² of a surface inside every cell, ``(ny, nx)``.

        ``surface`` is an index; the default is the image. The grid is in the
        surface's own ``(x, y)``, projected along its axis. Divide a power map by
        the areas to get the irradiance of a curved surface itself.
        """

    def __len__(self) -> int: ...

class Paraxial:
    """The first-order description of a system at one wavelength."""

    @property
    def efl_mm(self) -> float | None:
        """The effective focal length in mm, or ``None`` for an afocal system."""

    @property
    def bfl_mm(self) -> float | None:
        """The back focal length in mm, from the last optical row's vertex."""

    @property
    def f_number(self) -> float | None:
        """The paraxial f-number."""

    @property
    def working_f_number(self) -> float | None:
        """The working f-number."""

    @property
    def magnification(self) -> float | None:
        """The transverse magnification."""

    @property
    def entrance_pupil_mm(self) -> float | None:
        """The entrance pupil's diameter in mm."""

    @property
    def entrance_pupil_position_mm(self) -> float | None:
        """The entrance pupil's position in mm: positive toward the object."""

    @property
    def exit_pupil_mm(self) -> float | None:
        """The exit pupil's diameter in mm."""

    @property
    def exit_pupil_position_mm(self) -> float | None:
        """The exit pupil's position in mm: positive toward the image."""

class Field:
    """A field point: an angle in degrees or an object height in mm."""

    @staticmethod
    def on_axis() -> Field:
        """The axial field."""

    @staticmethod
    def angle(x_deg: float, y_deg: float) -> Field:
        """A field at ``x_deg`` and ``y_deg``."""

    @staticmethod
    def angle_y(y_deg: float) -> Field:
        """A field in the meridional plane at ``y_deg``."""

    @staticmethod
    def height(x_mm: float, y_mm: float) -> Field:
        """A field at an object height of ``(x_mm, y_mm)``."""

class PupilPattern:
    """A pupil sampling pattern."""

    @staticmethod
    def hexapolar(rings: int) -> PupilPattern:
        """``1 + 3·rings·(rings + 1)`` points on concentric hexagons."""

    @staticmethod
    def rectangular(nx: int, ny: int) -> PupilPattern:
        """An ``nx × ny`` rectangle in the unit pupil disc."""

    @staticmethod
    def cross(points: int) -> PupilPattern:
        """``points`` samples along both axes."""

    @staticmethod
    def sobol(points: int, seed: int) -> PupilPattern:
        """``points`` Owen-scrambled Sobol samples over the pupil disc."""

    def __len__(self) -> int: ...

class Launcher:
    """The pupil coordinate to ray mapping for one system and wavelength."""

    def __init__(self, system: ResolvedSystem, wavelength_nm: float) -> None: ...
    def with_pupil_radius(self, radius_mm: float) -> Launcher:
        """The pupil radius the launch fills, in mm."""

    def with_mode(self, mode: str) -> Launcher:
        """``"paraxial"`` or ``"real"``: how a pupil coordinate becomes a ray."""

    @property
    def wavelength_nm(self) -> float:
        """The wavelength in nm."""

    def pupil_radius_mm(self) -> float:
        """The pupil radius the launcher fills, in mm."""

class SpotDiagram:
    """The image points of one pupil pattern at one field."""

    @staticmethod
    def compute(launcher: Launcher, field: Field, pattern: PupilPattern) -> SpotDiagram:
        """Traces ``pattern`` at ``field``."""

    @property
    def rms_radius_mm(self) -> float:
        """The RMS radius about the centroid, in mm."""

    @property
    def geometric_radius_mm(self) -> float:
        """The radius of the circle that holds every point, in mm."""

    @property
    def centroid(self) -> tuple[float, float]:
        """The centroid ``(x, y)`` in mm; on a curved image, in its vertex plane."""

    @property
    def chief(self) -> tuple[float, float] | None:
        """The chief ray's image point, if it reached the image."""

    @property
    def used(self) -> int:
        """Rays that reached the image."""

    @property
    def blocked(self) -> int:
        """Rays the system stopped."""

    @property
    def x(self) -> npt.NDArray[np.float64]:
        """The image ``x`` of every ray that reached the image, mm."""

    @property
    def y(self) -> npt.NDArray[np.float64]:
        """The image ``y`` of every ray that reached the image, mm."""

    @property
    def pupil_x(self) -> npt.NDArray[np.float64]:
        """The normalised pupil ``x`` of every ray, in pupil order."""

    @property
    def pupil_y(self) -> npt.NDArray[np.float64]:
        """The normalised pupil ``y`` of every ray, in pupil order."""

class SurfaceSpot:
    """A spot measured on a curved image instead of in projection.

    A :class:`SpotDiagram` projects the hits along the image's axis on the plane of
    its vertex. This one measures them in space, and in the plane that touches the
    image at the chief ray's hit.
    """

    @staticmethod
    def compute(launcher: Launcher, field: Field, pattern: PupilPattern) -> SurfaceSpot:
        """Traces ``pattern`` at ``field``."""

    @property
    def rms_radius_mm(self) -> float:
        """The RMS distance in space from the centroid, in mm."""

    @property
    def geometric_radius_mm(self) -> float:
        """The largest distance in space from the centroid, in mm."""

    @property
    def centroid(self) -> tuple[float, float, float]:
        """The centroid ``(x, y, z)`` in the image's own frame, in mm."""

    @property
    def contact(self) -> tuple[float, float, float]:
        """Where the tangent plane touches the image, ``(x, y, z)`` in mm."""

    @property
    def slope_deg(self) -> float:
        """The angle in degrees between the tangent plane and the vertex plane."""

    @property
    def diagram(self) -> SpotDiagram:
        """The spot in the tangent plane, in mm from the contact point."""

class Wavefront:
    """The optical path difference over a pupil pattern."""

    @staticmethod
    def compute(launcher: Launcher, field: Field, pattern: PupilPattern) -> Wavefront:
        """Measures the wavefront of ``field`` over ``pattern``."""

    @property
    def rms_waves(self) -> float | None:
        """The RMS wavefront error in waves."""

    @property
    def peak_to_valley_waves(self) -> float | None:
        """The peak-to-valley wavefront error in waves."""

    @property
    def reference_radius_mm(self) -> float:
        """The reference sphere's radius in mm."""

    @property
    def opd_waves(self) -> npt.NDArray[np.float64]:
        """The OPD of every sample that was not blocked, in waves."""

    @property
    def pupil_x(self) -> npt.NDArray[np.float64]:
        """The normalised pupil ``x`` of every unblocked sample."""

    @property
    def pupil_y(self) -> npt.NDArray[np.float64]:
        """The normalised pupil ``y`` of every unblocked sample."""

class PupilFunction:
    """The complex pupil function on a square grid over the normalized pupil."""

    @staticmethod
    def compute(launcher: Launcher, field: Field, size: int) -> PupilFunction:
        """Traces the pupil of a launcher's system at a field."""

    @staticmethod
    def compute_on_surface(launcher: Launcher, field: Field, size: int) -> PupilFunction:
        """``compute`` with the frequency scale along a curved image.

        The bandwidth, and so every frequency and PSF pixel made from it, counts in
        the plane that touches the image at the chief ray's hit.
        """

    @staticmethod
    def ideal(size: int) -> PupilFunction:
        """The unaberrated reference pupil: unit amplitude, zero phase."""

    @property
    def size(self) -> int:
        """Samples across the pupil diameter."""

    @property
    def transmitting(self) -> int:
        """Samples inside the disc that transmit light."""

    @property
    def n_image(self) -> float:
        """The image-space refractive index."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength in nm."""

    @property
    def bandwidth(self) -> tuple[float, float]:
        """``(sagittal, tangential)`` direction-cosine bandwidth of the cone."""

    @property
    def momentum_per_cosine(self) -> float:
        """``n/λ`` in cycles per millimetre per unit direction cosine."""

    @property
    def samples(self) -> npt.NDArray[np.complex128]:
        """The ``size × size`` complex amplitudes, row-major."""

    @property
    def amplitude(self) -> npt.NDArray[np.float64]:
        """The ``size × size`` amplitudes ``|P|``, row-major."""

    @property
    def phase(self) -> npt.NDArray[np.float64]:
        """The ``size × size`` phases in radians, row-major."""

    @property
    def cutoff_cpmm(self) -> tuple[float, float]:
        """The diffraction cutoff ``n·bandwidth/λ``, ``(sagittal, tangential)``."""

    @property
    def frequency_step_cpmm(self) -> tuple[float, float]:
        """The frequency step of one pupil lag, ``(sagittal, tangential)``."""

class GeometricPsf:
    """The geometric (spot-density) point spread function."""

    @staticmethod
    def compute(
        launcher: Launcher, field: Field, cells: int, pattern: PupilPattern
    ) -> GeometricPsf:
        """Traces a spot diagram and bins it into ``cells × cells``."""

    @staticmethod
    def from_spot(spot: SpotDiagram, cells: int) -> GeometricPsf:
        """Bins an existing spot diagram, without tracing anything."""

    @property
    def cells(self) -> int:
        """Cells along each axis."""

    @property
    def spacing_mm(self) -> float:
        """Cell size in mm."""

    @property
    def origin(self) -> tuple[float, float]:
        """The grid's centre in image-local mm."""

    @property
    def rays(self) -> int:
        """Rays binned."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength in nm."""

    @property
    def samples(self) -> npt.NDArray[np.float64]:
        """The ``cells × cells`` fraction of the rays per cell; they sum to one."""

    @property
    def density_per_mm2(self) -> npt.NDArray[np.float64]:
        """The same grid as a density in rays per mm²."""

    def peak(self) -> float:
        """The fraction of the rays in the fullest cell."""

class DiffractionPsf:
    """The diffraction point spread function: the transform of the pupil."""

    @staticmethod
    def compute(
        launcher: Launcher, field: Field, pupil_size: int, grid_size: int
    ) -> DiffractionPsf:
        """Traces a pupil and transforms it to ``grid_size``."""

    @staticmethod
    def from_pupil(pupil: PupilFunction, grid_size: int) -> DiffractionPsf:
        """Transforms an existing pupil function."""

    @staticmethod
    def from_jones_pupil(pupil: JonesPupil, grid_size: int) -> DiffractionPsf:
        """Transforms a Jones pupil: the two field components' images added.

        ``strehl`` is then the peak against a pupil of the same open samples with
        unit amplitude, so a loss of power lowers it too.
        """

    @property
    def strehl(self) -> float:
        """The Strehl ratio: the peak intensity of the same pupil mask's limit."""

    @property
    def pupil_size(self) -> int:
        """Pupil samples across the diameter."""

    @property
    def grid_size(self) -> int:
        """The zero-padded FFT grid."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength in nm."""

    @property
    def spacing_mm(self) -> tuple[float, float]:
        """``(x, y)`` pixel spacing in mm."""

    @property
    def peak_index(self) -> tuple[int, int]:
        """The brightest pixel, ``(column, row)``."""

    @property
    def samples(self) -> npt.NDArray[np.float64]:
        """The ``grid_size × grid_size`` intensities, zero frequency at the centre."""

    def total(self) -> float:
        """The total intensity over the grid, ``grid_size²/transmitting``."""

class MtfCurve:
    """One MTF curve: its frequencies and its modulations."""

    @property
    def frequencies_cpmm(self) -> npt.NDArray[np.float64]:
        """Spatial frequencies in cycles per millimetre."""

    @property
    def values(self) -> npt.NDArray[np.float64]:
        """Modulations at those frequencies, in ``[0, 1]``."""

    @property
    def cutoff_cpmm(self) -> float:
        """The diffraction cutoff of this direction, in cycles/mm."""

    def at(self, frequency_cpmm: float) -> float:
        """The modulation at a frequency, linearly interpolated and clamped."""

    def frequency_at(self, value: float) -> float | None:
        """The frequency at which the curve first falls to ``value``."""

    def area(self) -> float:
        """The area under the curve, in cycles/mm."""

    def __len__(self) -> int: ...

class Mtf:
    """A modulation transfer function at one field and wavelength."""

    @staticmethod
    def geometric(
        launcher: Launcher,
        field: Field,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        bins: int,
        pattern: PupilPattern,
    ) -> Mtf:
        """The geometric MTF of a traced spot diagram."""

    @staticmethod
    def geometric_from_spot(
        spot: SpotDiagram,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        bins: int,
        cutoff_cpmm: tuple[float, float],
    ) -> Mtf:
        """The geometric MTF of an existing spot diagram, cutoff supplied."""

    @staticmethod
    def diffraction(pupil: PupilFunction) -> Mtf:
        """The diffraction MTF: the pupil's normalized autocorrelation."""

    @staticmethod
    def diffraction_jones(pupil: JonesPupil) -> Mtf:
        """The diffraction MTF of a polarized pupil.

        The autocorrelations of the two field components are added before the
        modulus is taken.
        """

    @staticmethod
    def diffraction_with(launcher: Launcher, field: Field, pupil_size: int) -> Mtf:
        """Traces a pupil and returns its diffraction MTF."""

    @staticmethod
    def diffraction_on_surface(launcher: Launcher, field: Field, pupil_size: int) -> Mtf:
        """The diffraction MTF with the frequencies along a curved image.

        They, and the cutoff, count in the plane that touches the image at the chief
        ray's hit.
        """

    @staticmethod
    def geometric_on_surface(
        launcher: Launcher,
        field: Field,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        bins: int,
        pattern: PupilPattern,
    ) -> Mtf:
        """The geometric MTF with the frequencies along a curved image."""

    @staticmethod
    def geometric_sampled_on_surface(
        launcher: Launcher,
        field: Field,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        sampling: SampledMtf,
        domain: MtfSampleDomain | None = None,
        target: MtfErrorTarget | None = None,
    ) -> SampledMtfResult:
        """The sampled geometric MTF with the frequencies along a curved image."""

    @staticmethod
    def frequency_grid(cutoff_cpmm: float, points: int) -> npt.NDArray[np.float64]:
        """A frequency grid from zero to the cutoff in ``points`` samples."""

    @staticmethod
    def geometric_sampled(
        launcher: Launcher,
        field: Field,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        sampling: SampledMtf,
    ) -> SampledMtfResult:
        """The sampled geometric MTF with an error bar at every frequency."""

    @staticmethod
    def geometric_sampled_with(
        launcher: Launcher,
        field: Field,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        sampling: SampledMtf,
        domain: MtfSampleDomain,
    ) -> SampledMtfResult:
        """The same over a wavelength distribution and a field patch."""

    @staticmethod
    def geometric_sampled_to_error(
        launcher: Launcher,
        field: Field,
        frequencies_cpmm: abc.Sequence[float] | npt.NDArray[np.float64],
        sampling: SampledMtf,
        domain: MtfSampleDomain,
        target: MtfErrorTarget,
    ) -> SampledMtfResult:
        """Doubling the points until every standard error is inside the target."""

    @property
    def kind(self) -> str:
        """``"geometric"`` or ``"diffraction"``."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength in nm."""

    @property
    def tangential(self) -> MtfCurve:
        """The meridional curve, along the field's own plane."""

    @property
    def sagittal(self) -> MtfCurve:
        """The orthogonal curve."""

    def at(self, frequency_cpmm: float) -> tuple[float, float]:
        """Both curves at one frequency, ``(tangential, sagittal)``."""

    def diffraction_limit(self) -> MtfCurve:
        """The diffraction-limited curve of this analysis' cutoff."""

def diffraction_limited_mtf(frequency_cpmm: float, cutoff_cpmm: float) -> float:
    """The diffraction-limited MTF of a clear circular pupil, ``2/π(φ − cosφ sinφ)``."""

class SampledMtf:
    """Work per replicate for a sampled geometric MTF.

    The estimator integrates the complex transfer function over the pupil,
    ``MTF(f) = |E[exp(i 2π f·x)]|``, rather than histogramming the spot into a
    binned LSF, so its error comes from the spread over replicates.
    """

    def __init__(
        self, points: int, scrambles: int = 8, sequence: Sequence | None = None
    ) -> None:
        """``points`` per scramble (powers of two for Sobol) and ``scrambles``."""

    @property
    def points(self) -> int:
        """Points per scramble."""

    @property
    def scrambles(self) -> int:
        """Independent scrambles, at least two."""

    @property
    def sequence(self) -> Sequence:
        """The point-sequence family."""

    @property
    def rays(self) -> int:
        """The rays one run draws: ``points * scrambles``."""

class MtfErrorTarget:
    """An absolute standard-error target for both directions at every frequency."""

    def __init__(self, standard_error: float, max_points: int) -> None:
        """The requested standard error and the cap on points per scramble."""

    @property
    def standard_error(self) -> float:
        """The requested standard error, in modulation units."""

    @property
    def max_points(self) -> int:
        """The cap on points per scramble."""

class MtfWavelengths:
    """The wavelength distribution of a sampled geometric MTF."""

    @staticmethod
    def mono() -> MtfWavelengths:
        """The launcher's nominal wavelength."""

    @staticmethod
    def band(min_nm: float, max_nm: float) -> MtfWavelengths:
        """A uniform band ``[min_nm, max_nm)``."""

    @staticmethod
    def spectrum(spectrum: Spectrum) -> MtfWavelengths:
        """A tabulated :class:`Spectrum`."""

    def kind(self) -> str:
        """``"mono"``, ``"band"`` or ``"spectrum"``."""

class MtfFieldPatch:
    """A uniform rectangular field patch centred on the requested field.

    The half-widths are degrees for an angular field and mm for a height.
    """

    def __init__(self, half_x: float, half_y: float) -> None: ...
    @property
    def half_x(self) -> float:
        """The half-width along ``x``."""

    @property
    def half_y(self) -> float:
        """The half-width along ``y``."""

class MtfSampleDomain:
    """The optional sampling dimensions of a sampled MTF, and its scramble seed.

    The default is the launcher's wavelength, no field patch and seed zero: one
    monochromatic MTF at one field. A fixed seed reproduces the samples.
    """

    def __init__(
        self,
        wavelengths: MtfWavelengths | None = None,
        field_patch: MtfFieldPatch | None = None,
        seed: int = 0,
    ) -> None: ...
    @property
    def wavelengths(self) -> MtfWavelengths:
        """The wavelength distribution."""

    @property
    def field_patch(self) -> MtfFieldPatch | None:
        """The field patch, or ``None``."""

    @property
    def seed(self) -> int:
        """The base seed of the scrambles."""

class SampledMtfResult:
    """The sampled curves, and one standard error per value."""

    @property
    def mtf(self) -> Mtf:
        """The curves, as an :class:`Mtf` of kind ``"geometric"``."""

    @property
    def frequencies_cpmm(self) -> npt.NDArray[np.float64]:
        """The frequencies the curves were sampled at."""

    @property
    def tangential(self) -> npt.NDArray[np.float64]:
        """The meridional MTF values."""

    @property
    def sagittal(self) -> npt.NDArray[np.float64]:
        """The orthogonal MTF values."""

    @property
    def tangential_standard_error(self) -> npt.NDArray[np.float64]:
        """One standard error per tangential value, in modulation units."""

    @property
    def sagittal_standard_error(self) -> npt.NDArray[np.float64]:
        """One standard error per sagittal value, in modulation units."""

    @property
    def points(self) -> int:
        """Points drawn per scramble, vignetted ones included."""

    @property
    def scrambles(self) -> int:
        """Independent scrambles."""

    @property
    def image_hits(self) -> int:
        """Sampled pupil rays that reached the image, across every scramble."""

    @property
    def target_met(self) -> bool | None:
        """Whether a requested target was met, or ``None`` for a fixed count."""

class SeidelSums:
    """The third- and fifth-order aberration sums, per surface and in total."""

    @staticmethod
    def compute(system: ResolvedSystem, field_angle_deg: float, wavelength_nm: float) -> SeidelSums:
        """The sums with the default options."""

    @staticmethod
    def compute_with_pupil(
        system: ResolvedSystem,
        field_angle_deg: float,
        wavelength_nm: float,
        pupil_radius_mm: float,
    ) -> SeidelSums:
        """The same sums with an explicit pupil semi-diameter in mm."""

    @property
    def si(self) -> float:
        """Spherical aberration."""

    @property
    def sii(self) -> float:
        """Coma."""

    @property
    def siii(self) -> float:
        """Astigmatism."""

    @property
    def siv(self) -> float:
        """Petzval field curvature."""

    @property
    def sv(self) -> float:
        """Distortion."""

    @property
    def ci(self) -> float:
        """Axial colour."""

    @property
    def cii(self) -> float:
        """Lateral colour."""

    @property
    def petzval_sum(self) -> float:
        """The Petzval sum."""

    @property
    def invariant(self) -> float:
        """The optical invariant."""

    @property
    def wavelength_nm(self) -> float:
        """The wavelength in nm."""

    @property
    def field_angle_deg(self) -> float:
        """The field angle in degrees."""

    @property
    def pupil_radius_mm(self) -> float:
        """The pupil semi-diameter in mm."""

    def surfaces(self) -> npt.NDArray[np.float64]:
        """The per-surface sums, as ``(si, sii, siii, siv, sv, ci, cii)`` rows."""

    def wavefront_coefficients(self) -> tuple[float, float, float, float, float]:
        """The five wavefront coefficients ``(W040, W131, W222, W220, W311)``."""

class ZernikeFit:
    """A Zernike fit of a wavefront."""

    @staticmethod
    def compute(wavefront: Wavefront, ordering_name: str, terms: int) -> ZernikeFit:
        """Fits the first ``terms`` terms of the named ordering."""

    @property
    def coefficients(self) -> npt.NDArray[np.float64]:
        """The fitted coefficients, term 1 first."""

    @property
    def rms_waves(self) -> float:
        """The RMS of the samples the fit was made from, in waves."""

    @property
    def residual_rms_waves(self) -> float:
        """The RMS the fit does not explain, in waves."""

    @property
    def peak_to_valley_waves(self) -> float:
        """The peak-to-valley of the samples, in waves."""

    @property
    def samples(self) -> int:
        """The number of samples fitted."""

    def term(self, index: int) -> tuple[int, int, float]:
        """One term's ``(n, m)`` and value."""

    def summary(self) -> str:
        """The one-line summary the Rust type prints."""

class TraceBatch:
    """What a batch of rays became, column by column."""

    @property
    def reach_image(self) -> npt.NDArray[np.bool_]:
        """Whether each ray reached the image."""

    @property
    def image_x(self) -> npt.NDArray[np.float64]:
        """Each ray's image ``x`` in mm, ``nan`` where it did not arrive."""

    @property
    def image_y(self) -> npt.NDArray[np.float64]:
        """Each ray's image ``y`` in mm, ``nan`` where it did not arrive."""

    @property
    def opl_mm(self) -> npt.NDArray[np.float64]:
        """Each ray's optical path length in mm."""

    @property
    def path_mm(self) -> npt.NDArray[np.float64]:
        """Each ray's geometric path length in mm."""

    @property
    def throughput(self) -> npt.NDArray[np.float64]:
        """Each ray's throughput."""

    @property
    def blocked_surface(self) -> npt.NDArray[np.int64]:
        """The surface index that stopped each ray, ``-1`` when none did."""

    @property
    def blocked_reason(self) -> list[str]:
        """Why each ray was stopped, ``""`` when it was not."""

    @property
    def tir(self) -> npt.NDArray[np.int64]:
        """Total internal reflections per ray."""

    def __len__(self) -> int: ...

class PolarizedBatch:
    """The polarized readout of a batch of rays."""

    @property
    def reach_image(self) -> npt.NDArray[np.bool_]:
        """Whether each ray reached the image."""

    @property
    def power(self) -> npt.NDArray[np.float64]:
        """Each ray's transmitted power."""

    @property
    def scalar_power(self) -> npt.NDArray[np.float64]:
        """The scalar trace's power for the same ray."""

    @property
    def transmission(self) -> npt.NDArray[np.float64]:
        """Each ray's transmission."""

    @property
    def diattenuation(self) -> npt.NDArray[np.float64]:
        """Each ray's diattenuation, ``nan`` where the engine reports none."""

    @property
    def retardance(self) -> npt.NDArray[np.float64]:
        """Each ray's retardance, ``nan`` where the engine reports none."""

    @property
    def signed_retardance(self) -> npt.NDArray[np.float64]:
        """Each ray's signed retardance, ``nan`` where the engine reports none."""

    def __len__(self) -> int: ...

def trace(
    system: ResolvedSystem,
    origins: npt.NDArray[np.float64],
    directions: npt.NDArray[np.float64],
    wavelength_nm: float,
    energy: float = 1.0,
) -> TraceBatch:
    """Traces a batch of ``(n, 3)`` rays through a resolved system."""

def trace_polarized(
    system: ResolvedSystem,
    origins: npt.NDArray[np.float64],
    directions: npt.NDArray[np.float64],
    wavelength_nm: float,
    jones: tuple[float, float] = (1.0, 0.0),
) -> PolarizedBatch:
    """Traces a batch of rays polarized, with an incident Jones vector."""

def launch(
    launcher: Launcher, field: Field, pupil_x: float, pupil_y: float
) -> tuple[float, float] | None:
    """Traces one ray through a launcher; ``(x_mm, y_mm)`` at the image or ``None``."""

# ---------------------------------------------------------------- laser gain

@final
class Pump:
    """The relative strength of the pump in an element.

    Points are in the frame of the element, whose axis is ``z``.
    """

    @staticmethod
    def flat() -> Pump:
        """The same everywhere."""

    @staticmethod
    def top_hat(radius_mm: float, centre_mm: tuple[float, float] = (0.0, 0.0)) -> Pump:
        """One inside a circle, zero outside."""

    @staticmethod
    def super_gaussian(
        radius_mm: float, order: float = 2.0, centre_mm: tuple[float, float] = (0.0, 0.0)
    ) -> Pump:
        """``exp(-(r/radius)^order)``; order 2 is a Gaussian."""

    @staticmethod
    def grid(
        corner_mm: tuple[float, float, float],
        cell_mm: tuple[float, float, float],
        values: npt.NDArray[np.float64],
    ) -> Pump:
        """Values indexed ``[x, y, z]``: constant in a cell, zero outside."""

    def absorbed(
        self,
        per_mm: float,
        direction: tuple[float, float, float] = (0.0, 0.0, 1.0),
        entrance_mm: tuple[float, float, float] = (0.0, 0.0, 0.0),
    ) -> Pump:
        """The same shape with pump light that is absorbed on its way."""

    def at(self, point_mm: tuple[float, float, float]) -> float:
        """The strength at a point of the element's frame."""

@final
class CrossSections:
    """Emission and absorption cross sections on a list of wavelengths."""

    def __init__(
        self,
        wavelengths_nm: abc.Sequence[float],
        emission_cm2: abc.Sequence[float] | None = None,
        absorption_cm2: abc.Sequence[float] | None = None,
        mccumber: tuple[float, float, float] | None = None,
    ) -> None:
        """Both columns, or one of them and ``mccumber``.

        ``mccumber`` holds the zero line in nm, the partition function of the
        lower level over that of the upper one, and the temperature in K.
        """

    @property
    def range_nm(self) -> tuple[float, float]:
        """The first and the last wavelength."""

    def at(self, wavelength_nm: float) -> tuple[float, float]:
        """Emission and absorption in cm². An error outside the list."""

@final
class GainMedium:
    """The gain of a pumped medium."""

    @staticmethod
    def per_pass(factor: float) -> GainMedium:
        """The same factor for every pass, whatever its length."""

    @staticmethod
    def small_signal(peak_per_mm: float, pump: Pump | None = None) -> GainMedium:
        """A gain coefficient where the pump is one."""

    @staticmethod
    def spectral(
        cross_sections: CrossSections,
        upper_per_mm3: float,
        lower_per_mm3: float,
        pump: Pump | None = None,
    ) -> GainMedium:
        """Gain from cross sections and the ions in the two levels where the pump is one."""

    def with_host_loss(self, per_mm: float) -> GainMedium:
        """States the absorption of the host. Zero means none.

        Without it the material's own extinction coefficient counts.
        """

    def with_saturation(
        self,
        corner_mm: tuple[float, float, float],
        cell_mm: tuple[float, float, float],
        counts: tuple[int, int, int],
        fluence_j_per_mm2: float | None = None,
    ) -> GainMedium:
        """Lets strong light use up the gain; the box of cells holds its store.

        A medium with cross sections can leave out the saturation fluence. Such a
        medium takes a whole :class:`Pulse` with :func:`amplify`; traces of single
        rays refuse it.
        """

    @property
    def saturates(self) -> bool:
        """Whether strong light uses up the gain."""

    def pass_factor(
        self,
        start_mm: tuple[float, float, float],
        end_mm: tuple[float, float, float],
        wavelength_nm: float,
        k: float = 0.0,
    ) -> float:
        """Energy behind over energy in front of a straight pass of weak light."""

def assembly_scenarios(document: AssemblyDocument) -> dict[str, dict[str, GainMedium]]:
    """The operating points an assembly document states, by name."""

@final
class SystemGain:
    """The pumped gaps of a resolved system at one operating point."""

    def __init__(
        self,
        system: ResolvedSystem,
        media: abc.Mapping[str, GainMedium],
        gaps: abc.Mapping[str, abc.Sequence[int]],
    ) -> None:
        """``media`` is the operating point, by element.

        ``gaps`` lists the gaps every element fills, one per crossing, each named
        by the surface in front of it. The element's frame is that of the surface
        in front of its first gap.
        """

    @staticmethod
    def from_assembly(
        document: AssemblyDocument, build: AssemblyBuild, system: ResolvedSystem, scenario: str
    ) -> SystemGain:
        """One operating point of an assembly document, in the system built from it."""

    @property
    def elements(self) -> list[str]:
        """The pumped elements."""

@final
class GainBatch:
    """What a batch of rays became in a system with pumped gaps."""

    @property
    def trace(self) -> TraceBatch:
        """The trace. Its throughput includes the gain."""

    @property
    def energy(self) -> npt.NDArray[np.float64]:
        """Energy of each ray behind the last surface it reached."""

    @property
    def gained(self) -> npt.NDArray[np.float64]:
        """Energy each ray took from the pumped elements."""

    @property
    def absorbed(self) -> npt.NDArray[np.float64]:
        """Energy the hosts of the pumped elements took from each ray."""

    @property
    def factor(self) -> npt.NDArray[np.float64]:
        """Product of the factors of all passes of each ray."""

    def __len__(self) -> int: ...

def trace_with_gain(
    system: ResolvedSystem,
    gain: SystemGain,
    origins: npt.NDArray[np.float64],
    directions: npt.NDArray[np.float64],
    wavelength_nm: float,
    energy: float = 1.0,
    jones: tuple[float, float] | None = None,
) -> GainBatch:
    """Traces ``(n, 3)`` rays through a system with pumped gaps.

    With ``jones``, the incident ``(s, p)`` amplitudes, the rays are traced
    polarized; a unit state stands for the given energy.
    """

@final
class Pulse:
    """A pulse as a bundle of rays with energies on the triangles between them."""

    def __init__(
        self,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
        fluence_j_per_mm2: npt.NDArray[np.float64],
        grid: tuple[int, int] | None = None,
        triangles: abc.Sequence[abc.Sequence[int]] | None = None,
    ) -> None:
        """``fluence_j_per_mm2`` has one value per ray, across the light.

        Give ``grid = (nx, ny)`` for rays in rows of ``nx``, or the ``triangles``
        as triples of ray indices.
        """

    def with_energy(self, joules: float) -> Pulse:
        """The same shape scaled to a total energy."""

    def with_jones(self, jones: tuple[float, float]) -> Pulse:
        """The same light in one state, as ``(s, p)`` amplitudes at the first surface."""

    def in_time(self, shares: abc.Sequence[float]) -> Pulse:
        """The same pulse cut into slices of time, the leading one first."""

    @property
    def energy(self) -> float:
        """Total energy, J."""

    @property
    def triangles(self) -> npt.NDArray[np.int64]:
        """The triangles, ``(m, 3)`` indices of rays."""

@final
class GainStore:
    """What is left in the saturating elements of a system.

    :func:`amplify` changes it, so a second pulse finds what the first one left.
    """

    def __init__(self, system: ResolvedSystem, gain: SystemGain, wavelength_nm: float) -> None:
        """The freshly pumped elements, all of which have to saturate."""

    def copy(self) -> GainStore:
        """A copy that later pulses do not change."""

    def energy(self, element: str) -> float:
        """Extractable energy of an element, J."""

    def density(self, element: str) -> npt.NDArray[np.float64]:
        """Extractable energy per cell, J/mm³, indexed ``[x, y, z]``."""

    def saturation_fluence(self, element: str) -> float:
        """Saturation fluence of an element, J/mm²."""

@final
class AmplifiedPass:
    """One crossing of a pumped element by a whole pulse. Energies in J."""

    @property
    def gap(self) -> int:
        """The surface the crossing started from."""

    @property
    def element(self) -> str:
        """Name of the element."""

    @property
    def input(self) -> float:
        """Energy entering the medium."""

    @property
    def output(self) -> float:
        """Energy leaving it."""

    @property
    def extracted(self) -> float:
        """Energy taken from the store."""

    @property
    def absorbed(self) -> float:
        """Energy the host absorbed."""

    @property
    def slices(self) -> npt.NDArray[np.float64]:
        """One row per slice of time.

        The columns are input, output, extracted, absorbed and the highest
        fluence in a cell in J/mm².
        """

@final
class AmplifiedPulse:
    """What came out of :func:`amplify`. Energies in J.

    ``input + extracted = output + absorbed + surfaces + clipped``.
    """

    @property
    def passes(self) -> list[AmplifiedPass]:
        """The crossings in the order of time."""

    @property
    def input(self) -> float:
        """Energy that went in."""

    @property
    def output(self) -> float:
        """Energy that came out."""

    @property
    def extracted(self) -> float:
        """Energy taken from the pumped elements."""

    @property
    def absorbed(self) -> float:
        """Energy the hosts of the pumped elements absorbed."""

    @property
    def surfaces(self) -> float:
        """Energy that left the path at surfaces."""

    @property
    def clipped(self) -> float:
        """Energy of triangles that were stopped because a corner ray was."""

    @property
    def energies(self) -> npt.NDArray[np.float64]:
        """Energy per triangle behind the last surface, one row per slice of time."""

    @property
    def origins(self) -> npt.NDArray[np.float64]:
        """Where the corner rays left the last surface, ``(n, 3)``; ``nan`` if stopped."""

    @property
    def directions(self) -> npt.NDArray[np.float64]:
        """The directions of the corner rays, ``(n, 3)``; ``nan`` if stopped."""

    @property
    def ray_energy(self) -> npt.NDArray[np.float64]:
        """Energy of the corner rays: a third of every triangle around each."""

def amplify(
    system: ResolvedSystem, pulse: Pulse, gain: SystemGain, store: GainStore
) -> AmplifiedPulse:
    """Sends a pulse through a system whose pumped elements saturate.

    ``store`` is left as the pulse leaves it. An error leaves it unchanged.
    """

@final
class GainBody:
    """Where a pumped element is in a scene."""

    def __init__(
        self,
        sides: abc.Sequence[tuple[int, str]],
        origin_mm: tuple[float, float, float] = (0.0, 0.0, 0.0),
        tilt_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
    ) -> None:
        """``sides`` lists every side of a surface that looks into the element.

        Each is ``(surface id, "front" | "back")``; front is the side of the
        surface's local -z. ``origin_mm`` and ``tilt_deg`` give the frame of the
        pump.
        """

    @staticmethod
    def of_material(
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        material: str,
        origin_mm: tuple[float, float, float] = (0.0, 0.0, 0.0),
        tilt_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
    ) -> GainBody:
        """The element whose material has this name."""

    @property
    def sides(self) -> list[tuple[int, str]]:
        """The sides that look into the element."""

@final
class SceneGain:
    """The pumped elements of a scene, for :meth:`Tracer.with_gain`."""

    def __init__(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        media: abc.Mapping[str, GainMedium],
        bodies: abc.Mapping[str, GainBody],
    ) -> None:
        """``media`` is the operating point; ``bodies`` says where the elements are."""

    def with_cutoff_headroom(self, factor: float) -> SceneGain:
        """Lowers the energy cutoff, for weak light that still has gain ahead of it."""

# ----------------------------------------------------------------- waveguide

class Face:
    """One of the two large faces of a plate."""

    @staticmethod
    def bottom() -> Face:
        """The face at local ``z = 0``."""

    @staticmethod
    def top() -> Face:
        """The face at local ``z = thickness``."""

class Edge:
    """One of the four edge faces of a rectangular slab."""

    @staticmethod
    def minus_x() -> Edge: ...
    @staticmethod
    def plus_x() -> Edge: ...
    @staticmethod
    def minus_y() -> Edge: ...
    @staticmethod
    def plus_y() -> Edge: ...
    @property
    def index(self) -> int:
        """The index of this edge in ``Plate.walls``."""

class Aperture:
    """A clear aperture in a surface's local (x, y), mm."""

    @staticmethod
    def rectangular(half_width_mm: float, half_height_mm: float) -> Aperture:
        """A rectangle about the local origin."""

    @staticmethod
    def circular(radius_mm: float) -> Aperture:
        """A disc about the local origin."""

    def decentered(self, x_mm: float, y_mm: float) -> Aperture:
        """The same shape, moved to ``(x_mm, y_mm)``."""

class GratingSpec:
    """A grating patch on a face."""

    def __init__(
        self,
        footprint: Aperture,
        period_mm: float,
        azimuth_rad: float,
        orders: abc.Sequence[tuple[int, float]],
    ) -> None:
        """A region of fixed efficiency per order."""

    @property
    def period_mm(self) -> float:
        """The grating period in mm."""

    @property
    def azimuth_rad(self) -> float:
        """The grating vector's direction, radians from local ``+x``."""

    @property
    def orders(self) -> list[int]:
        """The orders emitted besides the guided order 0."""

class EdgeWalls:
    """What the four edge walls of a plate do with the light that reaches them."""

    @staticmethod
    def open() -> EdgeWalls:
        """No walls at all: light leaving through the rim is measured as escaped."""

    @staticmethod
    def absorbing() -> EdgeWalls:
        """Blackened walls: energy stops there and is booked as edge loss."""

    @staticmethod
    def polished() -> EdgeWalls:
        """Polished walls: total internal reflection keeps the light guided."""

    @staticmethod
    def coated(coating: Coating) -> EdgeWalls:
        """All four walls carrying the same coating."""

    def edge(self, edge: Edge, behaviour: WallBehaviour) -> EdgeWalls:
        """The same walls with ``edge``'s behaviour replaced."""

    def behaviour(self, edge: Edge) -> str:
        """What one edge does, using the same labels as :attr:`WallBehaviour.kind`."""

    def open_edge(self, edge: Edge) -> EdgeWalls:
        """The same walls with ``edge`` left without one, for a part to take over."""

    def edge_is_open(self, edge: Edge) -> bool:
        """Whether one edge has no wall."""

    @property
    def is_open(self) -> bool:
        """Whether the slab outline is open, i.e. has no edge surfaces at all."""

class CoatingSide:
    """Which side of a surface a stack is listed from.

    A surface's **front** is its local ``-z`` side, the side a ray travelling
    along local ``+z`` arrives from; the stack is listed first layer first.
    """

    @staticmethod
    def front() -> CoatingSide:
        """The surface's own front: the stack is already listed from it."""

    @staticmethod
    def back() -> CoatingSide:
        """The surface's own back: the stack is listed from the far side."""

    @staticmethod
    def facing(direction: tuple[float, float, float]) -> CoatingSide:
        """The side a ray travelling along ``direction`` arrives from."""

    def flipped(self) -> CoatingSide:
        """The same side seen from the other face of the surface."""

class WallBehaviour:
    """What an edge face of a slab does with the light that reaches it."""

    @staticmethod
    def absorbing() -> WallBehaviour:
        """Blackened: the ray stops at the wall and is booked as edge loss."""

    @staticmethod
    def polished() -> WallBehaviour:
        """Polished: Fresnel refraction, or TIR above the critical angle."""

    @staticmethod
    def coated(coating: Coating, side: CoatingSide | None = None) -> WallBehaviour:
        """Coated: the split is the stack's, and the reflection stays guided.

        The stack is listed **from the plate's side** by default, which is a
        rim's inside: ``side=CoatingSide.back()`` is the reading for a stack
        written from outside the plate.
        """

    @property
    def side(self) -> CoatingSide | None:
        """The side the stack is listed from, or ``None`` for a bare wall."""

    def with_side(self, side: CoatingSide) -> WallBehaviour:
        """The same behaviour with its stack listed from ``side``."""

    @staticmethod
    def mirror() -> WallBehaviour:
        """An ideal reflector: ``R = 1`` at every angle, wavelength and polarization."""

    @staticmethod
    def coated_mirror(
        coating: Coating | CoatingLut | MetalMirror, side: CoatingSide | None = None
    ) -> WallBehaviour:
        """An opaque coated reflector. What it does not reflect is absorbed.

        The stack is listed from the inside unless ``side`` says otherwise.
        """

    @property
    def kind(self) -> str:
        """``"absorbing"``, ``"polished"``, ``"coated"``, ``"mirror"``, or ``"coated_mirror"``."""

class Detector:
    """A detector plane a plate's light can be binned on.

    It is a plane at ``z_mm`` in the plate's frame, windowed to the rectangle
    asked for, absorbing and marked as a detector. The three tilt angles turn
    the plane about its own centre in the engine's own convention, so a tilt
    about ``y`` leans the plane's normal toward ``x``.
    """

    def __init__(
        self,
        name: str,
        z_mm: float,
        half_width_mm: float,
        half_height_mm: float,
        center_x_mm: float = 0.0,
        tilt_x_deg: float = 0.0,
        tilt_y_deg: float = 0.0,
        tilt_z_deg: float = 0.0,
    ) -> None: ...
    @staticmethod
    def at(
        name: str,
        origin_mm: tuple[float, float, float],
        half_width_mm: float,
        half_height_mm: float,
        tilt_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
    ) -> Detector:
        """A detector whose centre is anywhere in the scene.

        The tilts turn the plane about that centre, as in the constructor.
        ``tilt_deg=(0, -90, 0)`` faces a beam along ``-x``, such as the exit beam of
        an Amici prism.
        """

    def with_curvature(self, radius_mm: float, conic_constant: float = 0.0) -> Detector:
        """The same detector curved to a conic of revolution about its axis.

        The vertex stays where the plane's centre was. ``radius_mm`` is positive
        when the centre of curvature lies on the detector's ``+z`` side, so light
        along ``+z`` meets a concave detector for a negative radius, as in an eye.
        A sphere is at most a hemisphere. The window is measured in the plane of the
        vertex. :class:`CoherenceDetector` and :class:`BeamTracer` need a flat one.
        """

    @property
    def radius_mm(self) -> float:
        """The radius of curvature at the vertex; infinite for a plane."""

    @property
    def conic_constant(self) -> float:
        """The conic constant; 0 for a sphere and for a plane."""

    @property
    def origin_mm(self) -> tuple[float, float, float]:
        """The centre the plane is turned about, ``(x_mm, y_mm, z_mm)``."""

    @property
    def tilt_deg(self) -> tuple[float, float, float]:
        """The Euler tilts of the plane, ``(x_deg, y_deg, z_deg)``."""

class Plate:
    """A built grating plate with the ids of its faces."""

    @property
    def bottom(self) -> int:
        """Surface id of the bottom face."""

    @property
    def top(self) -> int:
        """Surface id of the top face."""

    @property
    def thickness_mm(self) -> float:
        """The plate thickness in mm."""

    @property
    def walls(self) -> list[int]:
        """Surface ids of the edge walls, in :class:`Edge` order."""

    def wall(self, edge: Edge) -> int | None:
        """The surface id of one edge wall, or ``None`` for an open rim."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int: ...

class Cascade:
    """A built cascade with the ids of its faces and mirrors."""

    @property
    def bottom(self) -> int: ...
    @property
    def top(self) -> int: ...
    @property
    def mirrors(self) -> list[int]:
        """Surface ids of the mirrors, in insertion order."""

    @property
    def walls(self) -> list[int]: ...
    def wall(self, edge: Edge) -> int | None: ...
    def add_detector(self, detector: Detector) -> int: ...
    def __len__(self) -> int: ...

class MirrorSpec:
    """One tilted partial mirror embedded in a slab."""

    def __init__(
        self,
        center_mm: tuple[float, float, float],
        half_width_mm: float,
        half_height_mm: float,
        tilt_deg: tuple[float, float, float] = (0.0, 0.0, 0.0),
        side: CoatingSide | None = None,
    ) -> None: ...
    @property
    def side(self) -> CoatingSide:
        """The side the mirror's stack is listed from."""

    def with_side(self, side: CoatingSide) -> MirrorSpec:
        """The same mirror with its stack listed from ``side``; the geometry does not move."""

    def tilted(self, x_deg: float, y_deg: float, z_deg: float) -> MirrorSpec:
        """A tilt of the mirror's frame, in degrees."""

    def reflectance(self, reflectance: float) -> MirrorSpec:
        """A fixed reflectance, as an ideal splitter."""

    def coating(self, coating: Coating) -> MirrorSpec:
        """Uses a stack the caller built, solved exactly at every hit."""

class SlabBuilder:
    """A plate of thickness ``d`` with grating regions on its faces."""

    def __init__(self, plate: Material, ambient: Material, thickness_mm: float) -> None: ...
    def size(self, half_width_mm: float, half_height_mm: float) -> SlabBuilder:
        """The face half-width and half-height in mm."""

    def region(self, face: Face, spec: GratingSpec) -> SlabBuilder:
        """A grating region on a face."""

    def walls(self, walls: EdgeWalls) -> SlabBuilder:
        """The rim treatment; absorbing by default."""

    def coat_faces(self, coating: Coating) -> SlabBuilder:
        """Solves a stack on both large faces instead of Fresnel."""

    def coat_bottom(self, coating: Coating) -> SlabBuilder:
        """Coats the bottom face only, with a stack listed from the ambient side."""

    def coat_top(self, coating: Coating) -> SlabBuilder:
        """Coats the top face only, with a stack listed from the ambient side."""

    def named(self, name: str) -> SlabBuilder:
        """The name prefix of the built surfaces."""

    def build(self) -> Plate:
        """Builds the plate."""

class CascadeBuilder:
    """A stack of partial mirrors between two faces of a plate."""

    def __init__(self, plate: Material, ambient: Material, thickness_mm: float) -> None: ...
    def size(self, half_width_mm: float, half_height_mm: float) -> CascadeBuilder: ...
    def mirror(self, spec: MirrorSpec) -> CascadeBuilder:
        """Appends a mirror."""

    def walls(self, walls: EdgeWalls) -> CascadeBuilder: ...
    def coat_faces(self, coating: Coating) -> CascadeBuilder: ...
    def coat_bottom(self, coating: Coating) -> CascadeBuilder:
        """Coats the bottom face only, with a stack listed from the ambient side."""

    def coat_top(self, coating: Coating) -> CascadeBuilder:
        """Coats the top face only, with a stack listed from the ambient side."""

    def named(self, name: str) -> CascadeBuilder: ...
    def build(self) -> Cascade: ...

class PrismSection:
    """A closed prism section in the x–y plane, mm.

    The vertices are counter-clockwise and not repeated at the end: the polygon
    closes implicitly. The winding is not a style choice — a face's outward
    normal is ``(dy, -dx)`` of its edge, which points out of the solid only for a
    counter-clockwise section — so a clockwise one is a ``ValueError`` rather
    than a prism with its media inverted. The three classical sections are built
    by name; anything else with straight faces is the polygon itself.
    """

    def __init__(self, vertices: abc.Sequence[tuple[float, float]]) -> None:
        """A section through ``vertices``, counter-clockwise and closed implicitly."""

    @staticmethod
    def equilateral(side_mm: float) -> PrismSection:
        """The equilateral section: a base of ``side_mm`` under a 60° apex.

        Face 0 is the base, face 1 the edge that rises to the right, face 2 the
        edge that rises to the left.
        """

    @staticmethod
    def right_angle(leg_mm: float) -> PrismSection:
        """The 45–45–90 section: the right angle at the origin, hypotenuse between.

        Face 0 is the ``x`` leg, face 1 the hypotenuse, face 2 the ``y`` leg: a
        beam entering along ``+y`` leaves along ``-x``, the turn the 45°
        hypotenuse makes by total internal reflection.
        """

    @staticmethod
    def dove(bottom_mm: float, height_mm: float) -> PrismSection:
        """The Dove section: a trapezoid with both ends cut at 45°.

        The long face runs along ``y = 0``, the short one ``height_mm`` above it,
        so face 0 is the long (reflecting) face, faces 1 and 3 the two 45° ends
        and face 2 the short face.
        """

    @staticmethod
    def pentaprism(face_mm: float) -> PrismSection:
        """The pentaprism section: five working faces at 90°, 112.5° × 4.

        Face 0 is the entrance, faces 1 and 3 the two reflectors, face 2 the
        truncation between them and face 4 the exit. A beam entering face 0
        perpendicular leaves face 4 perpendicular, deviated by exactly 90°, after
        two reflections at 45°.
        """

    @property
    def vertices(self) -> list[tuple[float, float]]:
        """The vertices in order, ``(x_mm, y_mm)``."""

    @property
    def faces(self) -> int:
        """The number of side faces, one per edge."""

    @property
    def area_mm2(self) -> float:
        """The area of the section in mm²."""

    @property
    def perimeter_mm(self) -> float:
        """The perimeter of the section in mm: the working faces' total width."""

class Prism:
    """A built prism: a closed solid of plane facets, with the ids of its faces.

    Its scene is a plate's. Add a detector here, and launch and trace it through
    :class:`Tracer` exactly as a :class:`Plate` from :class:`SlabBuilder` is
    traced: the faces refract with Fresnel's reflection as a real branch, so
    total internal reflection is the true one, critical angle and all.
    """

    @property
    def faces(self) -> list[int]:
        """Surface ids of the side faces, in section vertex order."""

    def face(self, index: int) -> int:
        """The surface id of one side face, ``IndexError`` if there is none."""

    @property
    def ends(self) -> tuple[int, int]:
        """Surface ids of the two ends: the ``-z`` end first, the ``+z`` second."""

    @property
    def section(self) -> PrismSection:
        """The section the prism was built from."""

    @property
    def half_length_mm(self) -> float:
        """Half the extrusion length in mm."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int:
        """The number of surfaces in the scene: the faces, the ends, detectors."""

class PrismBuilder:
    """A section extruded along z into a closed solid of plane facets."""

    def __init__(
        self, prism_material: Material, ambient: Material, section: PrismSection
    ) -> None:
        """A prism of ``section`` in ``ambient``, extruded 20 mm along z."""

    def length_mm(self, length_mm: float) -> PrismBuilder:
        """The extrusion length along z, in mm."""

    def face(self, index: int, behaviour: WallBehaviour) -> PrismBuilder:
        """One side face's behaviour, indexed by section vertex; polished by default."""

    def ends(self, behaviour: WallBehaviour) -> PrismBuilder:
        """The behaviour of both ends; absorbing by default."""

    def named(self, name: str) -> PrismBuilder:
        """The name prefix of the built surfaces."""

    def build(self) -> Prism:
        """Builds the prism."""

class Pentaprism:
    """A pentaprism: five working faces, a constant quarter turn.

    The exit face is the entrance face carried by the same rotation, so the two
    refractions cancel exactly and the deviation is 90° for every direction in the
    acceptance cone — unlike a pair of 45° mirrors, whose deviation depends on the
    tilt of the pair. The two reflectors are mirrored: at 22.5° of incidence a beam
    inside glass is far below the critical angle.
    """

    def __init__(
        self,
        prism_material: Material,
        ambient: Material,
        face_mm: float,
        length_mm: float,
    ) -> None:
        """A pentaprism of ``face_mm`` faces, ``length_mm`` long, in ``ambient``."""

    @property
    def faces(self) -> list[int]:
        """The surface ids of the five working faces, in section edge order."""

    @property
    def ends(self) -> tuple[int, int]:
        """The surface ids of the two ends: ``-z`` first, ``+z`` second."""

    def surface(self, role: str) -> int:
        """The surface id of the face a role names.

        Roles: ``"entrance"``, ``"reflecting_a"``, ``"truncation"``,
        ``"reflecting_b"``, ``"exit"``.
        """

    @property
    def roles(self) -> list[tuple[str, int]]:
        """Every role with the surface id it names, in section edge order."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int:
        """The number of surfaces: five working faces, two ends, detectors."""

class RoofPrism:
    """A roofed prism: a solid of plane facets whose reflector is a roof.

    Roofing a reflector replaces one reflection by a half turn about the ridge, so
    the direction map's determinant goes from ``-1`` to ``+1``: the image is erected
    instead of mirrored. The roof's two halves are two total internal reflections at
    60° inside N-BK7, which is a strong retardance — a roof that has to keep the
    polarisation of its image needs P-coatings.
    """

    @property
    def faces(self) -> list[int]:
        """The surface ids of the working faces and the two roof halves."""

    def surface(self, role: str) -> int | None:
        """The surface id of the face a role names, or ``None`` without such a face.

        Roles: ``"entrance"``, ``"exit"``, ``"reflecting"``, ``"truncation"``,
        ``"roof_a"``, ``"roof_b"``. An Amici roof has no ``"reflecting"`` and no
        ``"truncation"``.
        """

    @property
    def roles(self) -> list[tuple[str, int]]:
        """Every role the prism actually has, as ``(role, surface_id)`` pairs."""

    @property
    def ridge(self) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
        """The ridge's two endpoints, mm: the line the two roof halves meet on."""

    @property
    def ridge_angle_deg(self) -> float:
        """The angle between the two roof halves: 90 by default."""

    @property
    def volume_mm3(self) -> float:
        """The solid's volume, mm³, by the divergence theorem over its facets."""

    @property
    def vertices(self) -> list[tuple[float, float, float]]:
        """The solid's corners: every face's polygon shares them, exactly."""

    def face_vertices(self, index: int) -> list[int] | None:
        """The corner indices of one face's polygon, closing implicitly."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int:
        """The number of surfaces: the facets and any detector."""

def amici_roof(leg_mm: float, length_mm: float) -> RoofPrism:
    """An Amici roof prism in N-BK7: a right-angle prism with its hypotenuse roofed.

    The two roof halves are uncoated, so their reflections are real total internal
    reflections at 60°, 18.8° inside N-BK7's critical angle.
    """

def roof_pentaprism(face_mm: float) -> RoofPrism:
    """A pentaprism with one reflector roofed, in N-BK7.

    The unroofed reflector stays a mirror, so the beam is turned by the other two
    reflections while the roof erects the image the flat reflector alone would
    mirror.
    """


class FacetSpec:
    """One plane facet embedded in a slab: a tilted partial mirror."""

    def __init__(
        self,
        center_mm: tuple[float, float, float],
        half_span_mm: float,
        half_length_mm: float,
        normal: tuple[float, float, float],
        in_plane: tuple[float, float, float],
        coating: Coating,
        side: CoatingSide | None = None,
    ) -> None: ...
    @property
    def side(self) -> CoatingSide:
        """The side the coating's stack is listed from."""

    def with_side(self, side: CoatingSide) -> FacetSpec:
        """The same facet with its coating listed from ``side``; the geometry does not move."""

    @property
    def center(self) -> tuple[float, float, float]:
        """The centre in the plate's frame, mm."""

    @property
    def half_span_mm(self) -> float:
        """The half-extent along ``in_plane``, mm."""

    @property
    def half_length_mm(self) -> float:
        """The half-extent along ``normal × in_plane``, mm."""

    @property
    def normal(self) -> tuple[float, float, float]:
        """The face normal: the coating's front points this way."""

    @property
    def in_plane(self) -> tuple[float, float, float]:
        """An in-plane direction, the axis of ``half_span_mm``."""

class FacetRow:
    """One row of parallel facets inside a slab: the stipple of a reflective guide."""

    def __init__(
        self,
        first_center_mm: tuple[float, float, float],
        step: tuple[float, float, float],
        pitch_mm: float,
        normal: tuple[float, float, float],
        half_length_mm: float,
        coatings: abc.Sequence[Coating],
        side: CoatingSide | None = None,
    ) -> None:
        """One facet per coating, in row order; the count is the list's length."""

    @property
    def side(self) -> CoatingSide:
        """The side every stack in the row is listed from."""

    def with_side(self, side: CoatingSide) -> FacetRow:
        """The same row with every stack listed from ``side``; the geometry does not move."""

    @property
    def first_center(self) -> tuple[float, float, float]:
        """The centre of the first facet in the plate's frame, mm."""

    @property
    def step(self) -> tuple[float, float, float]:
        """The direction the row steps along, unit."""

    @property
    def pitch_mm(self) -> float:
        """The centre-to-centre spacing along ``step``, mm."""

    @property
    def normal(self) -> tuple[float, float, float]:
        """The facets' shared face normal; the coating's front points this way."""

    @property
    def half_length_mm(self) -> float:
        """The half-extent across the row, mm."""

    def __len__(self) -> int:
        """How many facets the row holds."""

class GuidedBeam:
    """The guided beam an in-coupler is designed for, in whichever form it is quoted."""

    @staticmethod
    def momentum(value: float) -> GuidedBeam:
        """A beam carrying the in-plane momentum ``n sin θ`` inside the plate."""

    @staticmethod
    def angle(radians: float) -> GuidedBeam:
        """A beam at ``radians`` from the plate normal inside the plate."""

    @property
    def value(self) -> float:
        """The number the beam was quoted as: the momentum, or the angle in radians."""

    def sine(self, plate_index: float) -> float:
        """The sine of the guided angle inside a plate of ``plate_index``."""

class IncouplingPrism:
    """A prism on the outside of one end face of a plate: its in-coupler.

    It contributes one surface, the shared prism|plate interface standing in the
    end face, and ``FacetArray.attach`` puts it in place of that edge's wall. The
    prism's own entrance face is a flat window and is not modelled: the launch
    rays are quoted inside the prism.
    """

    def __init__(
        self,
        prism: Material,
        guided: GuidedBeam,
        wavelength_nm: float,
        tilt_deg: float = 0.0,
        edge: Edge | None = None,
    ) -> None:
        """A prism on ``edge`` (the ``-x`` end face by default) guiding ``guided``."""

    @property
    def edge(self) -> Edge:
        """The edge of the plate the prism sits on."""

    @property
    def guided(self) -> GuidedBeam:
        """The guided beam the launch is derived for."""

    @property
    def tilt_deg(self) -> float:
        """Wedge tilt of the interface about the plate's mid-plane, degrees."""

    @property
    def wavelength_nm(self) -> float:
        """The design wavelength, nm."""

    @property
    def outward(self) -> tuple[float, float, float]:
        """The interface's outward normal in the plate's frame, unit."""

    def launch(self, plate_index: float) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
        """The launch directions ``(input, guided)`` for a plate of ``plate_index``."""

class FacetArrayBuilder:
    """A slab whose pupil expansion is a row of tilted partial mirrors inside it."""

    def __init__(self, plate: Material, ambient: Material, thickness_mm: float) -> None: ...
    def size(self, half_width_mm: float, half_height_mm: float) -> FacetArrayBuilder: ...
    def named(self, name: str) -> FacetArrayBuilder: ...
    def facet(self, spec: FacetSpec) -> FacetArrayBuilder:
        """Appends one facet."""

    def row(self, row: FacetRow) -> FacetArrayBuilder:
        """Appends a row of parallel facets, each spanning the plate's thickness."""

    def coat_faces(self, coating: Coating) -> FacetArrayBuilder: ...
    def coat_bottom(self, coating: Coating) -> FacetArrayBuilder:
        """Coats the bottom face only, with a stack listed from the ambient side."""

    def coat_top(self, coating: Coating) -> FacetArrayBuilder:
        """Coats the top face only, with a stack listed from the ambient side."""

    def walls(self, walls: EdgeWalls) -> FacetArrayBuilder: ...
    def build(self) -> FacetArray:
        """Builds the array: no in-coupler, which is a part ``FacetArray.attach`` adds."""

class FacetArray:
    """A built facet-array waveguide, with the ids of its surfaces."""

    @property
    def bottom(self) -> int: ...
    @property
    def top(self) -> int: ...
    @property
    def facets(self) -> list[int]:
        """Surface ids of the facets, in the order they were added."""

    @property
    def coupler(self) -> int | None:
        """Surface id of the in-coupler's face, or ``None`` without a prism."""

    def attach(self, prism: IncouplingPrism) -> int:
        """Attaches an in-coupler and returns the id of its face.

        The part takes over the edge it names: its face goes in place of the wall
        standing there, keeping that wall's id, or into the slot if the edge was
        opened with ``EdgeWalls.open_edge``. The launch directions are read back
        from ``input_direction`` and ``guided_direction``.
        """

    @property
    def walls(self) -> list[int | None]:
        """Surface ids of the edge walls in ``Edge`` order, ``None`` where absent."""

    def wall(self, edge: Edge) -> int | None:
        """The surface id of one edge wall."""

    @property
    def input_direction(self) -> tuple[float, float, float] | None:
        """The direction the launch rays must have inside the prism."""

    @property
    def guided_direction(self) -> tuple[float, float, float] | None:
        """The guided beam's design direction inside the plate, unit."""

    @property
    def guided_angle_rad(self) -> float | None:
        """The guided beam's design angle from the plate normal, radians."""

    @property
    def thickness_mm(self) -> float:
        """The plate thickness, mm."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int:
        """The number of surfaces in the scene."""

class OutCouplingFacet:
    """The orientation of a facet that out-couples a guided beam to the plate normal."""

    @property
    def normal(self) -> tuple[float, float, float]:
        """The face normal, oriented against the guided beam."""

    @property
    def through(self) -> tuple[float, float, float]:
        """The in-plane direction that crosses the plate's thickness."""

    @property
    def tilt_rad(self) -> float:
        """Tilt from the plate normal, radians: half the guided angle."""

    @property
    def tilt_deg(self) -> float:
        """The same tilt in degrees."""

def out_coupling_facet(guided_sin: float) -> OutCouplingFacet:
    """The facet that out-couples a beam guided along ``+x`` to the plate normal."""

def turning_normal(
    incoming: tuple[float, float, float], outgoing: tuple[float, float, float]
) -> tuple[float, float, float]:
    """The normal of a plane that reflects ``incoming`` onto ``outgoing``."""

def equal_output_reflectances(n: int) -> list[float]:
    """Reflectances that make ``n`` cascaded mirrors deliver equal output."""

class FieldGrid:
    """A field grid: the angles the source samples."""

    @staticmethod
    def axial() -> FieldGrid:
        """The on-axis field alone."""

    @staticmethod
    def symmetric_x(half_angle_rad: float, count: int) -> FieldGrid:
        """``count`` fields spread over ``±half_angle_rad`` in x."""

    @staticmethod
    def angles(thetas_x_rad: abc.Sequence[float], thetas_y_rad: abc.Sequence[float]) -> FieldGrid:
        """Explicit ``(x, y)`` angles in radians."""

    def __len__(self) -> int: ...

class PupilGrid:
    """A pupil footprint on the launch plane."""

    @staticmethod
    def point() -> PupilGrid:
        """A single on-axis point."""

    @staticmethod
    def square(half_width_mm: float, half_height_mm: float, nx: int, ny: int) -> PupilGrid:
        """A ``nx × ny`` rectangle."""

    @staticmethod
    def disc(diameter_mm: float, rings: int) -> PupilGrid:
        """A disc sampled on ``rings`` concentric circles."""

    def __len__(self) -> int: ...

class SourceGrid:
    """A collimated field × pupil × wavelength grid."""

    def __init__(
        self,
        origin: tuple[float, float, float],
        forward: tuple[float, float, float],
        wavelengths_nm: abc.Sequence[float],
    ) -> None: ...
    def with_fields(self, fields: FieldGrid) -> SourceGrid:
        """The field grid."""

    def with_pupil(self, pupil: PupilGrid) -> SourceGrid:
        """The pupil footprint."""

    def with_total_flux(self, total_flux: float) -> SourceGrid:
        """The total flux the grid is normalised to."""

    def rays(self) -> Rays:
        """The launched rays."""

    def field_angles(self) -> list[tuple[float, float]]:
        """The field angles in radians."""

    @property
    def n_fields(self) -> int: ...
    @property
    def n_pupil(self) -> int: ...
    @property
    def n_wavelengths(self) -> int: ...
    def __len__(self) -> int: ...

class Rays:
    """The rays a source grid launches, as arrays."""

    def origins(self) -> npt.NDArray[np.float64]:
        """The ``(n, 3)`` launch points in mm."""

    def directions(self) -> npt.NDArray[np.float64]:
        """The ``(n, 3)`` unit directions."""

    def wavelengths_nm(self) -> npt.NDArray[np.float64]:
        """The vacuum wavelength of each ray, in nm."""

    def energy(self) -> npt.NDArray[np.float64]:
        """The flux weight of each ray."""

    def field_index(self) -> npt.NDArray[np.int64]:
        """The field index of each ray."""

    def wavelength_index(self) -> npt.NDArray[np.int64]:
        """The wavelength index of each ray."""

    def __len__(self) -> int: ...

class PupilDomain:
    """Where a stochastic source's pupil points land: a disc or a rectangle.

    Both maps are measure-preserving and rejection-free, so a Sobol point is
    still a stratified point after the map.
    """

    @staticmethod
    def disk(radius_mm: float) -> PupilDomain:
        """A circular pupil of ``radius_mm``, uniform in area."""

    @staticmethod
    def rectangle(half_x_mm: float, half_y_mm: float) -> PupilDomain:
        """The rectangle ``±half_x × ±half_y`` in mm."""

    def kind(self) -> str:
        """``"disk"`` or ``"rectangle"``."""

class FieldDomain:
    """Where a stochastic source's field points land: a cone or a rectangle."""

    @staticmethod
    def cone(half_angle_rad: float) -> FieldDomain:
        """A cone of half-angle ``half_angle_rad``, uniform in solid angle."""

    @staticmethod
    def rectangle(half_x_rad: float, half_y_rad: float) -> FieldDomain:
        """Angular offsets ``±half_x`` and ``±half_y`` in the source's frame."""

    def kind(self) -> str:
        """``"cone"`` or ``"rectangle"``."""

class WavelengthDomain:
    """The wavelength distribution of a stochastic source."""

    @staticmethod
    def fixed(wavelength_nm: float) -> WavelengthDomain:
        """A single vacuum wavelength, nm."""

    @staticmethod
    def band(min_nm: float, max_nm: float) -> WavelengthDomain:
        """A uniform band ``[min_nm, max_nm)``, nm."""

    @staticmethod
    def spectrum(spectrum: Spectrum) -> WavelengthDomain:
        """A tabulated :class:`Spectrum`, sampled through its inverse CDF."""

    @staticmethod
    def spectral(source: SpectralSource) -> WavelengthDomain:
        """A multi-line :class:`SpectralSource`, sampled through its continuous inverse CDF."""

    def kind(self) -> str:
        """``"fixed"``, ``"band"``, ``"spectrum"`` or ``"spectral"``."""

class HeroDensity:
    """Importance sampling density for hero-wavelength tracing."""

    @staticmethod
    def color(observer: str = "1931_2deg") -> HeroDensity:
        """Product density ``p(λ) ∝ S(λ) · (x̄ + ȳ + z̄)(λ)`` for CIE colour metrics."""

    @staticmethod
    def photometry() -> HeroDensity:
        """Product density ``p(λ) ∝ S(λ) · V(λ)`` for photometry."""

    @staticmethod
    def radiometry() -> HeroDensity:
        """Source density ``p(λ) = S(λ)`` for radiometry."""

    @staticmethod
    def response(spectrum: Spectrum) -> HeroDensity:
        """Product density ``p(λ) ∝ S(λ) · R(λ)`` for a user-supplied detector response."""

    @staticmethod
    def visible_fallback() -> HeroDensity:
        """Closed-form visible density (Radziszewski et al. 2009) on 360–830 nm."""

class HeroImportance:
    """Precomputed hero-wavelength importance sampler on a 0.1 nm grid."""

    def __init__(self, domain: WavelengthDomain, density: HeroDensity) -> None:
        """Compiles an importance sampler for ``domain`` and ``density``."""

    @staticmethod
    def visible_white() -> HeroImportance:
        """Fallback importance sampler for an unspecified flat white source on 360–830 nm."""

class HeroConfig:
    """Configuration for hero-wavelength tracing (branch-aware separation policy)."""

    @staticmethod
    def for_colour() -> HeroConfig:
        """Default configuration for colour metrics (``policy="split"``)."""

    @staticmethod
    def for_flux() -> HeroConfig:
        """Default configuration for flux-only runs (``policy="terminate"``)."""

    def with_policy(self, policy: str) -> HeroConfig:
        """Returns a new config with ``policy`` (``"split"`` or ``"terminate"``)."""

    def with_dispersion_tol(self, tol: float) -> HeroConfig:
        """Returns a new config with dispersion tolerance ``tol``."""

    @property
    def policy(self) -> str:
        """``"split"`` or ``"terminate"``."""

    @property
    def dispersion_tol(self) -> float:
        """Dispersion tolerance."""

class HeroRayBatch:
    """A batch of sampled hero-wavelength ray bundles (``N = 4`` companions)."""

    def wavelengths_nm(self) -> npt.NDArray[np.float64]:
        """Sampled wavelengths in nm, shape ``(count, 4)``."""

    def weights(self) -> npt.NDArray[np.float64]:
        """Initial per-wavelength weights, shape ``(count, 4)``."""

    def __len__(self) -> int: ...

class HeroTraceBatch:
    """Results of tracing a :class:`HeroRayBatch`."""

    def detector_footprints(self) -> HeroFootprints:
        """The ray-differential footprints of the hits, in the row order of
        ``hit_points``. Empty when the tracer carried no differentials
        (``Tracer.with_differentials``)."""

    def total_xyz(self, observer: str = "1931_2deg") -> tuple[float, float, float]:
        """Total CIE ``(X, Y, Z)`` delivered across all detector hits."""

    def total_delivered(self) -> float:
        """Total scalar energy delivered across all wavelengths and bundles."""

    def total_gained(self) -> float:
        """Total energy taken from pumped elements; see :meth:`Tracer.with_gain`."""

    def terminations(self) -> int:
        """Total number of dispersive separation events across the batch."""

    def splits(self) -> int:
        """Total number of dispersive split events across the batch."""

    def hit_count(self) -> int:
        """Total number of detector hits across all bundles."""

    def hit_wavelengths_nm(self) -> npt.NDArray[np.float64]:
        """Per-hit wavelengths in nm, shape ``(hit_count, 4)``."""

    def hit_weights(self) -> npt.NDArray[np.float64]:
        """Per-hit delivered weights, shape ``(hit_count, 4)``."""

    def hit_points(self) -> npt.NDArray[np.float64]:
        """Global hit coordinates in mm, shape ``(hit_count, 3)``."""

    def __len__(self) -> int: ...

class StochasticSource:
    """A continuous stochastic source over pupil, field and wavelength.

    Each ray takes one five-dimensional point from the sequence: two numbers
    for the pupil, two for the field angle and one for the wavelength. A batch
    of ``2^m`` Sobol rays is therefore stratified in all five dimensions at
    once, which is what makes "N rays from the source" an honest count. Every
    ``with_*`` returns a new source.
    """

    def __init__(
        self, origin: tuple[float, float, float], forward: tuple[float, float, float], wavelength_nm: float
    ) -> None:
        """A monochromatic axial source at ``origin`` looking along ``forward``."""

    @staticmethod
    def with_axes(
        origin: tuple[float, float, float],
        forward: tuple[float, float, float],
        up: tuple[float, float, float],
        wavelength_nm: float,
    ) -> StochasticSource:
        """The same with an explicit up axis."""

    def with_pupil(self, pupil: PupilDomain) -> StochasticSource:
        """The spatial pupil domain."""

    def with_pupil_axes(
        self, u_axis: tuple[float, float, float], v_axis: tuple[float, float, float]
    ) -> StochasticSource:
        """Explicit axes spanning the pupil plane, for an oblique coupling face."""

    def with_backoff(self, backoff_mm: float) -> StochasticSource:
        """A back-off distance along ``-direction`` from the pupil point, mm."""

    def with_field(self, field: FieldDomain) -> StochasticSource:
        """The angular field domain."""

    def with_wavelength(self, wavelength: WavelengthDomain) -> StochasticSource:
        """The wavelength distribution."""

    def with_sequence(self, sequence: Sequence) -> StochasticSource:
        """The point-sequence family."""

    def with_total_flux(self, total_flux: float) -> StochasticSource:
        """The total radiometric flux spread over the rays it draws."""

    @property
    def origin(self) -> tuple[float, float, float]:
        """The centre of the pupil on the launch plane, mm."""

    @property
    def forward(self) -> tuple[float, float, float]:
        """The nominal on-axis launch direction."""

    @property
    def pupil(self) -> PupilDomain:
        """The spatial pupil domain."""

    @property
    def field(self) -> FieldDomain:
        """The angular field domain."""

    @property
    def wavelength(self) -> WavelengthDomain:
        """The wavelength distribution."""

    @property
    def sequence(self) -> Sequence:
        """The point-sequence family."""

    @property
    def total_flux(self) -> float:
        """The total radiometric flux the source launches."""

    def sample_batch(self, count: int, scramble_seed: int) -> RayBatch:
        """``count`` rays under ``scramble_seed``, each carrying ``total_flux/count``."""

    def sample_hero_batch(
        self, count: int, scramble_seed: int, importance: HeroImportance
    ) -> HeroRayBatch:
        """Draws ``count`` hero-wavelength ray bundles (``N = 4``) under ``scramble_seed``."""

class CutoffPolicy:
    """What happens to a branch whose energy falls below the cutoff.

    ``roulette`` is the engine's default for a draw and removes the cutoff's
    bias floor: a sub-cutoff branch survives with probability ``E / cutoff`` and
    carries the cutoff, so the weak paths are sampled rather than dropped. A
    deterministic trace always truncates.
    """

    @staticmethod
    def truncate() -> CutoffPolicy:
        """Drop every branch below the cutoff and book its energy as cutoff."""

    @staticmethod
    def roulette() -> CutoffPolicy:
        """Play Russian roulette at the cutoff, keeping the estimate unbiased."""

    def kind(self) -> str:
        """``"truncate"`` or ``"roulette"``."""

class RouletteSampling:
    """The proposal a roulette trace draws its branches with.

    ``eyebox_aware`` is the default and follows the branches that can deliver to
    the eye exactly; ``guided`` keeps that look-ahead and consults a
    :class:`RouletteGuide` for the rest; ``plain`` draws by power everywhere.
    """

    @staticmethod
    def plain() -> RouletteSampling:
        """Draw in proportion to branch power."""

    @staticmethod
    def eyebox_aware() -> RouletteSampling:
        """Follow the deliveries the two-step look-ahead finds."""

    @staticmethod
    def guided() -> RouletteSampling:
        """Keep the look-ahead and consult a pilot-trained table for the rest."""

    def kind(self) -> str:
        """``"plain"``, ``"eyebox_aware"`` or ``"guided"``."""

class RouletteGuide:
    """A frozen table of eyebox continuation scores for guided roulette.

    A score only ever chooses a probability — the sample is re-weighted by the
    probability used — so a table of wrong numbers still converges. Unknown
    cells fall back to the ordinary draw.
    """

    def __init__(self, surfaces: int) -> None:
        """An empty table for a scene with ``surfaces`` surface ids."""

    def set_score(
        self, surface: int, kind: str, front_face: bool, cosine: float, score: float
    ) -> None:
        """One cell: a non-diffracted branch kind, its side and its incidence."""

    def set_order_score(
        self,
        surface: int,
        order: int,
        side: str,
        front_face: bool,
        cosine: float,
        score: float,
    ) -> None:
        """The same for one diffraction order: ``side`` is ``"transmit"`` or ``"reflect"``."""

class TraceConfig:
    """The limits and mode of a trace."""

    @staticmethod
    def deterministic() -> TraceConfig:
        """A deterministic configuration with the default limits."""

    @staticmethod
    def roulette(seed: int) -> TraceConfig:
        """A Russian-roulette configuration with a base seed."""

    @staticmethod
    def eyebox_aware(seed: int, detector: int) -> TraceConfig:
        """A draw that knows where the eye is: roulette with the eyebox declared."""

    def draw(self, seed: int) -> TraceConfig:
        """The same limits as a roulette draw with this base seed."""

    def recording(self, count: int) -> TraceConfig:
        """Records up to ``count`` paths per trace."""

    def with_max_depth(self, depth: int) -> TraceConfig:
        """The depth limit."""

    def with_energy_cutoff(self, cutoff: float) -> TraceConfig:
        """The energy below which a branch is dropped.

        Absolute by default, so a wide hero bundle, whose slots carry ``1 / N``
        of a ray's weight, reaches it sooner than a single-wavelength ray.
        ``with_relative_cutoff`` measures it against the launch weight instead."""

    def with_relative_cutoff(self) -> TraceConfig:
        """Measures the energy cutoff against the launch weight.

        A branch is dropped below ``energy_cutoff * launch``: the launched ray's
        energy, or for a hero bundle the launch weight of each wavelength (a
        bundle is cut when all its wavelengths are below their own level). The
        result shares then do not depend on the source power."""

    def with_bulk_absorption(self) -> TraceConfig:
        """Lets the media absorb along the path.

        The loss comes from ``Material.bulk_extinction`` and is booked as absorbed.
        Scalar, polarized and hero traces follow it, and so do control variates,
        whose control map must then absorb as well. ``BeamTracer`` and its
        re-weighting take ``BeamConfig(bulk_absorption=True)``."""

    @property
    def bulk_absorption(self) -> bool:
        """Whether the media absorb along the path."""

    def with_eyebox(self, detector: int) -> TraceConfig:
        """Declares the detector an eyebox sits on."""

    def with_cutoff_policy(self, policy: CutoffPolicy) -> TraceConfig:
        """The policy applied to a branch below the energy cutoff."""

    def with_roulette_sampling(self, sampling: RouletteSampling) -> TraceConfig:
        """The proposal a roulette trace draws with."""

    def with_seed(self, seed: int) -> TraceConfig:
        """The base seed of the per-ray streams."""

    def with_max_interactions(self, count: int) -> TraceConfig:
        """The safety cap on the interactions of one trace."""

    @property
    def mode(self) -> str:
        """``"deterministic"`` or ``"roulette"``."""

    @property
    def energy_cutoff(self) -> float:
        """The energy a branch is cut at; a fraction of the launch weight when
        ``cutoff_reference`` is ``"launch"``."""

    @property
    def cutoff_reference(self) -> str:
        """``"absolute"`` or ``"launch"``."""

    @property
    def max_depth(self) -> int:
        """The interaction limit of one branch."""

    @property
    def max_interactions(self) -> int:
        """The cap on the interactions of one trace."""

    @property
    def seed(self) -> int:
        """The base seed of the per-ray streams."""

    @property
    def eyebox(self) -> int | None:
        """The detector an eyebox sits on, or ``None`` for a plain draw."""

    @property
    def look_ahead(self) -> str:
        """``"two_surface"`` with an eyebox declared, ``"none"`` otherwise."""

    @property
    def cutoff_policy(self) -> str:
        """``"truncate"`` or ``"roulette"``: what happens below the cutoff."""

    @property
    def roulette_sampling(self) -> str:
        """``"plain"``, ``"eyebox_aware"`` or ``"guided"``."""

class UniformityMetric:
    """Which uniformity figure a target or an error bar selects."""

    @staticmethod
    def min_over_max() -> UniformityMetric:
        """``min / max`` over the occupied bins."""

    @staticmethod
    def nine_point() -> UniformityMetric:
        """``min / max`` over the nine ISO/ANSI sample points."""

    @staticmethod
    def cv() -> UniformityMetric:
        """The coefficient of variation over the occupied bins."""

    def kind(self) -> str:
        """``"min_over_max"``, ``"nine_point"`` or ``"cv"``."""

class StopRule:
    """The rule a target-error loop stops on."""

    @staticmethod
    def estimate() -> StopRule:
        """Stop on the first crossing of the standard-error estimate."""

    @staticmethod
    def conservative() -> StopRule:
        """Stop once an inflated upper bound clears the target."""

    def kind(self) -> str:
        """``"estimate"`` or ``"conservative"``."""

class StopMetric:
    """Which error a sampled target-error loop measures."""

    @staticmethod
    def map_rms() -> StopMetric:
        """The relative RMS error of the eyebox map."""

    @staticmethod
    def uniformity_relative(metric: UniformityMetric) -> StopMetric:
        """``SE(metric) / |metric|`` on the pooled map."""

    @staticmethod
    def uniformity_absolute(metric: UniformityMetric) -> StopMetric:
        """``SE(metric)`` on the pooled map, in the metric's own units."""

    def kind(self) -> str:
        """``"map_rms"``, ``"uniformity_relative"`` or ``"uniformity_absolute"``."""

    def metric(self) -> UniformityMetric | None:
        """The uniformity figure it stops on, or ``None`` for ``map_rms``."""

class TargetError:
    """A target relative error on an eyebox map, and the limits of its loop.

    ``TargetError.sampled`` is the sampled loop's form: 256-ray power-of-two
    batches, four batches before the estimate is trusted, and a 100 000-ray cap.
    Asking for a uniformity metric raises ``min_batches`` to
    :data:`MIN_UNIFORMITY_BATCHES`.
    """

    def __init__(self, rms: float) -> None:
        """A target of ``rms`` with the grid loop's defaults."""

    @staticmethod
    def sampled(rms: float) -> TargetError:
        """A target configured for the sampled loop."""

    def with_batch_rays(self, rays: int) -> TargetError:
        """The rays of one batch."""

    def with_min_batches(self, batches: int) -> TargetError:
        """The batches to trace before the estimate is trusted."""

    def with_max_rays(self, rays: int) -> TargetError:
        """The ray cap."""

    def with_max_time(self, seconds: float) -> TargetError:
        """The wall-clock cap, in seconds."""

    def with_stop_rule(self, rule: StopRule) -> TargetError:
        """The stopping rule, ``StopRule.estimate()`` by default."""

    def with_stop_metric(self, metric: StopMetric) -> TargetError:
        """The metric the sampled loop tracks, ``StopMetric.map_rms()`` by default."""

    def validate(self) -> None:
        """Checks the loop can run at all, naming the argument that cannot."""

    @property
    def rms(self) -> float:
        """The target relative RMS error, as a fraction."""

    @property
    def batch_rays(self) -> int:
        """Rays in one batch."""

    @property
    def min_batches(self) -> int:
        """Batches traced before the estimate is trusted."""

    @property
    def max_rays(self) -> int:
        """The ray cap."""

    @property
    def max_time(self) -> float | None:
        """The wall-clock cap in seconds, or ``None``."""

    @property
    def stop_rule(self) -> str:
        """``"estimate"`` or ``"conservative"``."""

    @property
    def stop_metric(self) -> StopMetric:
        """The metric the sampled loop tracks."""

class Uniformity:
    """A flatness figure of merit over an eyebox map."""

    @staticmethod
    def of(map: npt.NDArray[np.float64]) -> Uniformity:
        """The figures of one ``(bins_y, bins_x)`` map."""

    @staticmethod
    def from_irradiance(map: IrradianceMap) -> Uniformity:
        """Uniformity metrics computed directly from an ``IrradianceMap``."""

    @property
    def min(self) -> float:
        """Smallest occupied bin."""

    @property
    def max(self) -> float:
        """Largest bin."""

    @property
    def min_over_max(self) -> float:
        """``min / max``: 1.0 for a perfectly flat map, 0 when empty."""

    @property
    def nine_point(self) -> float:
        """``min / max`` over the nine ISO/ANSI sample points."""

    @property
    def cv(self) -> float:
        """The coefficient of variation over the occupied bins."""

    @property
    def occupied(self) -> int:
        """Bins holding any energy."""

    @property
    def bins(self) -> int:
        """Total bins in the map."""

class UniformityEstimate:
    """The pooled-map uniformity with leave-one-batch-out jackknife error bars.

    The figures come from the pooled mean map, not from an average of per-batch
    values, and the standard errors come from deleting each batch in turn. They
    need at least :data:`MIN_UNIFORMITY_BATCHES` batches to be worth quoting.
    """

    @property
    def value(self) -> Uniformity:
        """The pooled-map uniformity figures."""

    @property
    def min_over_max_se(self) -> float:
        """The jackknife standard error of ``min_over_max``."""

    @property
    def nine_point_se(self) -> float:
        """The jackknife standard error of ``nine_point``."""

    @property
    def cv_se(self) -> float:
        """The jackknife standard error of ``cv``."""

    @property
    def batches(self) -> int:
        """Independent batches folded into the estimate."""

    def metric_value(self, metric: UniformityMetric) -> float:
        """The pooled value of one metric."""

    def absolute_se(self, metric: UniformityMetric) -> float:
        """The jackknife standard error of one metric, or ``inf``."""

    def relative_se(self, metric: UniformityMetric) -> float:
        """``SE(metric) / |metric|``, or ``inf``."""

class WaveguideBatch:
    """What each input ray of a waveguide trace became, as arrays."""

    @property
    def input(self) -> npt.NDArray[np.float64]: ...
    @property
    def delivered(self) -> npt.NDArray[np.float64]: ...
    @property
    def gained(self) -> npt.NDArray[np.float64]:
        """Energy taken from pumped elements; see :meth:`Tracer.with_gain`."""

    @property
    def absorbed(self) -> npt.NDArray[np.float64]: ...
    @property
    def edge(self) -> npt.NDArray[np.float64]: ...
    @property
    def cutoff(self) -> npt.NDArray[np.float64]: ...
    @property
    def escaped(self) -> npt.NDArray[np.float64]: ...
    @property
    def imbalance(self) -> npt.NDArray[np.float64]:
        """``input + gained − accounted``, per ray: zero in exact arithmetic."""

    @property
    def tir_count(self) -> npt.NDArray[np.int64]: ...
    @property
    def interactions(self) -> npt.NDArray[np.int64]: ...
    @property
    def max_depth(self) -> npt.NDArray[np.int64]: ...
    @property
    def paths(self) -> list[PathRecord]:
        """Every recorded path, in trace order, each tagged with its input ray."""

    def closes(self, tolerance: float) -> bool:
        """Whether every ray's ledger closes within ``tolerance``."""

    def total_delivered(self) -> float:
        """The delivered energy over the whole batch."""

    def total_escaped(self) -> float:
        """The escaped energy over the whole batch."""

    def __len__(self) -> int: ...

class PathStep:
    """One interaction of a recorded path: where, how, and how much energy."""

    @property
    def surface(self) -> int:
        """Surface index in the scene."""

    @property
    def kind(self) -> str:
        """The branch kind, as a name."""

    @property
    def order(self) -> int | None:
        """The diffraction order, or ``None``."""

    @property
    def side(self) -> str | None:
        """``"transmit"`` or ``"reflect"`` for an order, ``None`` otherwise."""

    @property
    def energy(self) -> float:
        """Energy carried by the outgoing ray."""

    @property
    def point(self) -> tuple[float, float, float]:
        """The global hit point in mm."""

    @property
    def direction(self) -> tuple[float, float, float]:
        """The unit direction the branch left the surface in."""

    @property
    def field(self) -> tuple[complex, complex, complex] | None:
        """The field the branch carried after this step, or ``None``."""

class PathRecord:
    """The interactions one branch of a trace went through, in order.

    Opt-in through ``TraceConfig.recording(count)``: this is a Python object per
    path, not an array, because a path is a variable-length list. The three
    arrays ``surface_ids``, ``kinds`` and ``energies`` are the
    ``(surface, interaction kind, energy)`` list along the branch.
    """

    @property
    def ray(self) -> int:
        """The input ray this path belongs to."""

    @property
    def steps(self) -> list[PathStep]:
        """The steps, first interaction first."""

    @property
    def surface_ids(self) -> npt.NDArray[np.int64]:
        """The surface of each step, in order."""

    @property
    def kinds(self) -> list[str]:
        """The branch kind of each step, in order."""

    @property
    def orders(self) -> npt.NDArray[np.int64]:
        """The diffraction order of each step, ``0`` where there was none."""

    @property
    def energies(self) -> npt.NDArray[np.float64]:
        """The outgoing energy of each step, in order."""

    @property
    def points(self) -> npt.NDArray[np.float64]:
        """The hit point of each step, ``(n, 3)`` in mm."""

    def final_energy(self) -> float:
        """Energy the branch carried after the last step."""

    def tir_count(self) -> int:
        """Total-internal-reflection steps."""

    def polarized_steps(self) -> int:
        """Steps that recorded a field, which is how a polarized path says so."""

    def __len__(self) -> int: ...

class PolarizedWaveguideBatch:
    """What a batch of rays became when their *field* was traced.

    Every energy here is a field power ``|E|²``, not a scalar branch weight: at a
    coated or bare interface ``r_s`` and ``r_p`` are two operators, so the
    polarized and scalar modes answer differently by design.
    """

    @property
    def power(self) -> npt.NDArray[np.float64]:
        """``|E|²`` of each ray's resolved state."""

    @property
    def s0(self) -> npt.NDArray[np.float64]:
        """``S₀`` of each ray, ``|E|²``; NaN where the ray met nothing."""

    @property
    def s1(self) -> npt.NDArray[np.float64]:
        """``S₁`` of each ray: the linear difference along the basis axes."""

    @property
    def s2(self) -> npt.NDArray[np.float64]:
        """``S₂`` of each ray: the linear difference at 45°."""

    @property
    def s3(self) -> npt.NDArray[np.float64]:
        """``S₃`` of each ray: the circular difference."""

    @property
    def degree_of_polarization(self) -> npt.NDArray[np.float64]:
        """The degree of polarization of each ray, in ``[0, 1]``."""

    @property
    def diattenuation(self) -> npt.NDArray[np.float64]:
        """Chipman's diattenuation of each ray's accumulated matrix."""

    @property
    def retardance(self) -> npt.NDArray[np.float64]:
        """Chipman's retardance in radians."""

    @property
    def ledger(self) -> WaveguideBatch:
        """The same run as the scalar ledger; it is a copy, taken when asked."""

    def closes(self, tolerance: float) -> bool:
        """Whether every ray's ledger closes within ``tolerance``."""

    def total_delivered(self) -> float:
        """The delivered energy over the whole batch."""

    def total_escaped(self) -> float:
        """The escaped energy over the whole batch."""

    def __len__(self) -> int: ...

class RayBatch:
    """A batch of rays built once from arrays and reusable."""

    def __init__(
        self,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
        energy: float = 1.0,
    ) -> None: ...
    def origins(self) -> npt.NDArray[np.float64]:
        """The ``(n, 3)`` origins, in mm."""

    def directions(self) -> npt.NDArray[np.float64]:
        """The ``(n, 3)`` unit directions."""

    def wavelengths_nm(self) -> npt.NDArray[np.float64]:
        """The vacuum wavelength of each ray, in nm."""

    def energy(self) -> npt.NDArray[np.float64]:
        """The energy each ray carries."""

    def __len__(self) -> int: ...

class Tracer:
    """A branching tracer over one configuration."""

    def __init__(self, config: TraceConfig) -> None: ...
    def trace(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
        energy: float = 1.0,
    ) -> WaveguideBatch:
        """Traces a batch of ``(n, 3)`` rays through a scene owner.

        A ``Plate``, a ``Cascade``, a ``FacetArray`` or a ``Prism``.
        """

    def trace_rays(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron, batch: RayBatch
    ) -> WaveguideBatch:
        """Traces a batch that is already built: the engine's own call."""

    def trace_hero(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: HeroRayBatch,
        hero_config: HeroConfig | None = None,
    ) -> HeroTraceBatch:
        """Traces a batch of hero-wavelength ray bundles (``N = 4``) in scalar mode."""

    def trace_hero_polarized(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: HeroRayBatch,
        jones: tuple[float, float] = (1.0, 0.0),
        hero_config: HeroConfig | None = None,
    ) -> HeroTraceBatch:
        """Traces a batch of hero-wavelength ray bundles (``N = 4``) in polarized mode."""

    def trace_source(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron, source: SourceGrid
    ) -> WaveguideBatch:
        """Traces every ray a source grid launches, keeping its indices."""

    def trace_polarized(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
        energy: float = 1.0,
        jones: tuple[float, float] = (1.0, 0.0),
    ) -> PolarizedWaveguideBatch:
        """Traces a batch polarized: every branch carries a complex field."""

    def trace_polarized_source(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: SourceGrid,
        jones: tuple[float, float] = (1.0, 0.0),
    ) -> PolarizedWaveguideBatch:
        """Traces every ray a source grid launches polarized, keeping its indices."""

    def trace_polarized_unpolarized(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
    ) -> tuple[PolarizedWaveguideBatch, PolarizedWaveguideBatch]:
        """The two orthogonal states an unpolarized beam is decomposed into."""

    def trace_to_target(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
        eyebox: Eyebox,
        target_rms: float = 0.01,
        energy: float = 1.0,
        batch_rays: int = 25,
        min_batches: int = 16,
        max_rays: int = 100_000,
        max_time: float | None = None,
    ) -> TargetedTrace:
        """Traces batches of rays until the map's estimated error is at or below ``target_rms``.

        Each batch is an independent draw of ``batch_rays`` rays (cycled from the
        bundle when it is shorter) and is binned into a fresh copy of ``eyebox``,
        so ``eyebox`` must be an empty definition with one field and one
        wavelength — a map already in it would offset every batch. ``energy`` is
        the flux each ray carries, as in :meth:`Tracer.trace`. The configuration
        must be a draw; add ``with_eyebox`` for the look-ahead.
        """

    def trace_to_target_polarized(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        origins: npt.NDArray[np.float64],
        directions: npt.NDArray[np.float64],
        wavelength_nm: float,
        eyebox: Eyebox,
        target_rms: float = 0.01,
        energy: float = 1.0,
        jones: tuple[float, float] = (1.0, 0.0),
        batch_rays: int = 25,
        min_batches: int = 16,
        max_rays: int = 100_000,
        max_time: float | None = None,
    ) -> TargetedTrace:
        """``trace_to_target`` on the field, stopping on the map's ``S0``.

        ``jones`` is carried through every batch, so this reaches a target for one
        input state; the estimate comes from ``S0``, the energy delivered cell by
        cell, rather than from scalar branch weights.
        """

    def with_guide(self, guide: RouletteGuide) -> Tracer:
        """Supplies a frozen guide for guided roulette, skipping the pilot pass."""

    def with_gain(self, gain: SceneGain) -> Tracer:
        """Pumps elements of the scene, so light that crosses them is amplified.

        Every trace of this tracer applies the gain, except the control-variate
        one, which refuses it. A closed path that gains as much as it loses raises
        :class:`WaveguideError`.
        """

    def with_differentials(self, cell_area_mm2: float | None = None) -> Tracer:
        """Enables opt-in per-ray differential footprint propagation (L4).

        Pass ``cell_area_mm2`` for raw ray batches (``trace``, ``trace_rays``,
        ``trace_polarized``); leave ``None`` only for ``trace_source`` /
        ``trace_polarized_source``, which derive the cell area from the
        ``SourceGrid``'s ``PupilGrid``.
        """

    def with_differential_cell_area(self, cell_area_mm2: float) -> Tracer:
        """Enables opt-in ray differentials with an explicit launch cell area in mm²."""

    def with_weight_window(self, window: WeightWindowConfig) -> Tracer:
        """Enables Adjoint-Driven Russian Roulette and Splitting (M3 ADRRS)."""

    def trace_to_target_sampled_cv(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: StochasticSource,
        eyebox: Eyebox,
        target: TargetError,
        control: ControlMap,
        jones: tuple[float, float] = (1.0, 0.0),
        coeff: CvCoefficient | None = None,
    ) -> CvTrace:
        """Shared-path polarized-vs-scalar control-variate target-error trace (M2)."""

    def trace_to_target_sampled(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: StochasticSource,
        eyebox: Eyebox,
        target: TargetError,
    ) -> SampledTrace:
        """Fresh scrambled batches of a stochastic source until the target is met."""

    def trace_to_target_sampled_polarized(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: StochasticSource,
        eyebox: Eyebox,
        target: TargetError,
        jones: tuple[float, float] = (1.0, 0.0),
    ) -> SampledTrace:
        """``trace_to_target_sampled`` on the field, stopping on ``S0``."""

    def trace_sampled_positions(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: StochasticSource,
        eyeboxes: abc.Sequence[Eyebox],
        batch_rays: int,
        batches: int,
    ) -> list[SampledPosition]:
        """One sampled run evaluated at several eye-pupil positions, one ray set."""

    def trace_sampled_positions_polarized(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: StochasticSource,
        eyeboxes: abc.Sequence[Eyebox],
        batch_rays: int,
        batches: int,
        jones: tuple[float, float] = (1.0, 0.0),
    ) -> list[SampledPosition]:
        """Polarized ``trace_sampled_positions``."""

class TargetedTrace:
    """What a trace to a target error produced: the mean map and its estimate."""

    @property
    def map(self) -> npt.NDArray[np.float64]:
        """The mean map over the batches, ``(bins_y, bins_x)``."""

    @property
    def error(self) -> npt.NDArray[np.float64]:
        """The estimated standard error of the mean, per bin, as energy."""

    @property
    def relative(self) -> npt.NDArray[np.float64]:
        """The same error relative to each bin's own mean."""

    @property
    def rms(self) -> float:
        """The estimated relative RMS error over the reported bins; ``inf`` when unknown."""

    @property
    def reported_bins(self) -> int:
        """How many bins the RMS was taken over."""

    @property
    def rays(self) -> int:
        """Rays traced, ``batches × batch_rays``."""

    @property
    def pilot_rays(self) -> int:
        """Guided pilot rays included in ``rays``, excluded from the estimate."""

    @property
    def batches(self) -> int:
        """Batches traced."""

    @property
    def outcome(self) -> str:
        """Why the loop stopped: ``"met"``, ``"ray_cap"`` or ``"time_cap"``."""

    @property
    def met(self) -> bool:
        """Whether the target was met rather than capped."""

    @property
    def seconds(self) -> float:
        """Wall-clock seconds the loop took, accumulation included."""

class SampledTrace:
    """What a sampled trace to a target error produced.

    The map is the mean over the independent scrambled batches, normalized to the
    source's flux, so it is the delivered fraction cell by cell. ``error`` is the
    standard error of that mean; ``uniformity`` is the pooled-map figure with its
    jackknife bar, and ``per_batch_uniformity`` the history it came from.
    """

    @property
    def map(self) -> npt.NDArray[np.float64]:
        """The mean map over the batches, ``(bins_y, bins_x)``."""

    @property
    def error(self) -> npt.NDArray[np.float64]:
        """The estimated standard error of the mean, per bin."""

    @property
    def relative(self) -> npt.NDArray[np.float64]:
        """The same error relative to each bin's own mean."""

    @property
    def rms(self) -> float:
        """The estimated relative RMS error over the reported bins."""

    @property
    def bins(self) -> int:
        """How many bins the RMS was taken over."""

    @property
    def uniformity(self) -> UniformityEstimate:
        """The pooled-map uniformity with its jackknife error bars."""

    @property
    def per_batch_uniformity(self) -> list[Uniformity]:
        """The per-batch uniformity figures, in batch order."""

    @property
    def rays(self) -> int:
        """Rays traced across every batch, pilot included."""

    @property
    def pilot_rays(self) -> int:
        """Guided pilot rays included in ``rays``; zero unless guided ran."""

    @property
    def batches(self) -> int:
        """Independent scrambled batches traced."""

    @property
    def outcome(self) -> str:
        """Why the loop stopped: ``"met"``, ``"ray_cap"`` or ``"time_cap"``."""

    @property
    def met(self) -> bool:
        """Whether the target was met rather than capped."""

    @property
    def seconds(self) -> float:
        """Wall-clock seconds the loop took, the trace included."""

class SampledPosition:
    """One eye-pupil position's map and uniformity from ``trace_sampled_positions``.

    Every position of one call is binned from the same traced rays, and the answer
    agrees bit for bit with tracing that position on its own under the same seed.
    """

    @property
    def map(self) -> npt.NDArray[np.float64]:
        """The mean map at this position, ``(bins_y, bins_x)``."""

    @property
    def error(self) -> npt.NDArray[np.float64]:
        """The estimated standard error of the mean, per bin."""

    @property
    def relative(self) -> npt.NDArray[np.float64]:
        """The same error relative to each bin's own mean."""

    @property
    def rms(self) -> float:
        """The estimated relative RMS error over the reported bins."""

    @property
    def bins(self) -> int:
        """How many bins the RMS was taken over."""

    @property
    def uniformity(self) -> UniformityEstimate:
        """The pooled-map uniformity with its jackknife error bars."""

    @property
    def efficiency(self) -> float:
        """Mean efficiency at this position: delivered over the source's flux."""

    @property
    def batches(self) -> int:
        """Independent batches accumulated."""

class Eyebox:
    """A detector-plane accumulator: bins, efficiency and uniformity."""

    @staticmethod
    def new(
        detector: int,
        bins_x: int,
        bins_y: int,
        extent_x_mm: tuple[float, float],
        extent_y_mm: tuple[float, float],
        n_fields: int,
        n_wavelengths: int,
    ) -> Eyebox:
        """An accumulator with explicit extents."""

    @staticmethod
    def from_source(
        detector: int,
        source: SourceGrid,
        bins_x: int,
        bins_y: int,
        half_width_mm: float,
        half_height_mm: float,
    ) -> Eyebox:
        """An accumulator for a detector and a rectangular eyebox."""

    @staticmethod
    def at_positions(
        detector: int,
        positions_mm: abc.Sequence[tuple[float, float]],
        half_width_mm: float,
        half_height_mm: float,
        bins_x: int,
        bins_y: int,
    ) -> list[Eyebox]:
        """One accumulator per eye-pupil position, for the multi-position loop."""

    def with_sub_bin_spreading(self) -> Eyebox:
        """Deposits each hit over the neighbouring cells instead of the nearest."""

    def with_stokes(self) -> Eyebox:
        """Also accumulates the Stokes parameters of the delivered light."""

    def accumulate(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron, batch: WaveguideBatch
    ) -> None:
        """Bins a batch traced from a source grid."""

    def accumulate_rays(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron, batch: WaveguideBatch
    ) -> None:
        """Bins a batch traced from explicit rays, as field 0 and wavelength 0."""

    def accumulate_polarized(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron, batch: PolarizedWaveguideBatch
    ) -> None:
        """Bins a batch traced polarized, so each cell also collects a Stokes vector."""

    def accumulate_polarized_rays(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron, batch: PolarizedWaveguideBatch
    ) -> None:
        """The same for a polarized batch traced from explicit rays."""

    def xyz_map_from_hero(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: HeroTraceBatch,
        observer: str = "1931_2deg",
    ) -> npt.NDArray[np.float64]:
        """Accumulates hero-wavelength detector hits into a CIE XYZ map of shape ``(bins_y, bins_x, 3)``."""

    def colour_map_from_hero(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: HeroTraceBatch,
        config: ColourReportConfig | None = None,
    ) -> ColourMap:
        """Build a complete per-cell :class:`ColourMap` from a hero trace batch."""

    def colour_map_from_hero_batches(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batches: list[HeroTraceBatch],
        config: ColourReportConfig | None = None,
    ) -> ColourMap:
        """Build a :class:`ColourMap` with per-cell SEs and 95 % summary CIs from independent batches."""

    def stokes_map(
        self, field: int, wavelength: int
    ) -> tuple[
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
    ] | None:
        """Stokes maps in detector x/y after transport to detector-local +z."""

    def stokes_total(self, field: int, wavelength: int) -> tuple[float, float, float, float] | None:
        """The detector-frame Stokes vector summed over the cells."""

    def polarization_degree(self, field: int, wavelength: int) -> float | None:
        """The degree of polarization of everything delivered, in ``[0, 1]``."""

    def map(self, field: int, wavelength: int) -> npt.NDArray[np.float64]:
        """The map of one field and wavelength, ``(bins_y, bins_x)``."""

    def delivered(self, field: int, wavelength: int) -> float:
        """Energy delivered into the eyebox."""

    def launched(self, field: int, wavelength: int) -> float:
        """Energy launched towards the eyebox."""

    @property
    def outside(self) -> float:
        """Energy that reached the detector outside the eyebox extent."""

    def efficiency(self, field: int, wavelength: int) -> float:
        """The efficiency of one field and wavelength."""

    @property
    def efficiency_all(self) -> float:
        """The efficiency over every field and wavelength."""

    def uniformity(self, field: int, wavelength: int) -> tuple[float, float, float, float, int, int]:
        """``(min, max, min_over_max, nine_point, occupied, bins)`` of one map."""

    def closes(self, tolerance: float, reference: float) -> bool:
        """Whether every map closes against ``reference`` within ``tolerance``."""

    @property
    def bins(self) -> tuple[int, int]:
        """The bin counts ``(bins_x, bins_y)``."""

    @property
    def n_fields(self) -> int:
        """The number of field samples the accumulator holds."""

    @property
    def n_wavelengths(self) -> int:
        """The number of wavelength samples the accumulator holds."""

    def sub_bin(self) -> str:
        """How a hit is deposited into a map."""

    @property
    def grid(self) -> MapGrid:
        """The detector ``MapGrid`` matching this eyebox's extent and bin counts."""

    def irradiance_map(
        self,
        estimator: Binning | RayTubes | DifferentialEstimator | AdaptiveKde,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: SourceGrid,
        batch: WaveguideBatch,
        field: int = 0,
        wavelength: int = 0,
    ) -> IrradianceMap:
        """Reconstructs an ``IrradianceMap`` for one ``(field, wavelength)`` slot."""

    def irradiance_maps(
        self,
        estimator: Binning | RayTubes | DifferentialEstimator | AdaptiveKde,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        source: SourceGrid,
        batch: WaveguideBatch,
    ) -> list[IrradianceMap]:
        """Reconstructs one ``IrradianceMap`` per ``(field, wavelength)`` slot."""

    def irradiance_map_hero_differentials(
        self,
        estimator: DifferentialEstimator,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: HeroTraceBatch,
    ) -> IrradianceMap:
        """Reconstructs an ``IrradianceMap`` from a hero trace with ray
        differentials; each companion keeps its own footprint.

        The interpreter lock is released. Raises :class:`WaveguideError` for a
        detector the scene does not have, or hits without footprints.
        """

    def irradiance_map_differentials(
        self,
        estimator: DifferentialEstimator,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: WaveguideBatch,
    ) -> IrradianceMap:
        """Reconstructs an ``IrradianceMap`` from a differential trace batch."""

    def irradiance_map_batches(
        self,
        estimator: DifferentialEstimator,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batches: abc.Sequence[WaveguideBatch],
    ) -> BatchIrradianceEstimate:
        """Reconstructs a stochastic ``BatchIrradianceEstimate`` with 95 % Student-t CIs."""

    def irradiance_map_polarized_differentials(
        self,
        estimator: DifferentialEstimator,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batch: PolarizedWaveguideBatch,
    ) -> IrradianceMap:
        """Reconstructs an ``IrradianceMap`` from a polarized differential batch."""

    def irradiance_map_polarized_batches(
        self,
        estimator: DifferentialEstimator,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        batches: abc.Sequence[PolarizedWaveguideBatch],
    ) -> BatchIrradianceEstimate:
        """Reconstructs a stochastic ``BatchIrradianceEstimate`` from polarized batches."""

def pupil_power_from_map(
    map: IrradianceMap, centre: tuple[float, float], radius: float
) -> float:
    """Integrates an ``IrradianceMap`` over a circular eye pupil in mm."""

def pupil_sweep_from_map(
    map: IrradianceMap,
    positions: abc.Sequence[tuple[float, float]],
    radius: float,
) -> npt.NDArray[np.float64]:
    """Integrates an ``IrradianceMap`` over circular eye pupils at each position."""

# --------------------------------------------------------------- irradiance

class MapGrid:
    """A regular 2-D detector grid in detector-local millimetres."""

    def __init__(
        self,
        x_mm: tuple[float, float],
        y_mm: tuple[float, float],
        nx: int,
        ny: int,
    ) -> None: ...
    @staticmethod
    def around_points(
        points: npt.NDArray[np.float64],
        nx: int,
        ny: int,
        padding_fraction: float = 0.05,
        min_span_mm: float = 1.0,
    ) -> MapGrid:
        """Builds a square grid around an ``(n, 2)`` array of hit points in mm."""

    @property
    def x_mm(self) -> tuple[float, float]:
        """Extent along detector-local ``x`` in mm."""

    @property
    def y_mm(self) -> tuple[float, float]:
        """Extent along detector-local ``y`` in mm."""

    @property
    def nx(self) -> int:
        """Number of cells along ``x``."""

    @property
    def ny(self) -> int:
        """Number of cells along ``y``."""

    @property
    def dx(self) -> float:
        """Cell width along ``x`` in mm."""

    @property
    def dy(self) -> float:
        """Cell height along ``y`` in mm."""

    @property
    def cell_area(self) -> float:
        """Area of one cell in mm²."""

    @property
    def extent(self) -> tuple[float, float, float, float]:
        """Matplotlib-compatible ``(x_min, x_max, y_min, y_max)`` extent in mm."""

class SubBin:
    """Sub-bin deposition rule for ``Binning``."""

    @staticmethod
    def nearest() -> SubBin:
        """Deposits each hit into the single cell that contains it."""

    @staticmethod
    def cloud_in_cell() -> SubBin:
        """Bilinear cloud-in-cell deposition across four surrounding cells."""

class EnergyReport:
    """Disjoint energy accounting buckets for an ``IrradianceMap``."""

    @property
    def hit_energy(self) -> float:
        """Total energy carried by all detector hits."""

    @property
    def tube_energy(self) -> float:
        """Exact integrated energy of live ray tubes inside the grid."""

    @property
    def margin_energy(self) -> float:
        """Exact integrated energy of boundary margin strips inside the grid."""

    @property
    def unmeshed_energy(self) -> float:
        """Energy of hit rays that belonged to no non-degenerate live tube."""

    @property
    def unmeshed_rays(self) -> int:
        """Number of hit rays that belonged to no non-degenerate live tube."""

    @property
    def outside_energy(self) -> float:
        """Energy that landed outside the detector grid extent."""

    @property
    def invalid_rays(self) -> int:
        """Number of hit rays refused due to invalid ray differentials."""

    @property
    def invalid_energy(self) -> float:
        """Sum of energy over invalidated differential rays."""

class FoldReport:
    """Caustic / fold detection summary for an ``IrradianceMap``."""

    @property
    def flipped_tubes(self) -> int:
        """Number of folded tubes or folded differential hits."""

    @property
    def flipped_energy(self) -> float:
        """Total energy carried by folded tubes or hits."""

    @property
    def warn(self) -> bool:
        """Whether a caustic fold warning was raised."""

class SheetReport:
    """Ray-tube sheet and tearing statistics for an ``IrradianceMap``."""

    @property
    def sheet_count(self) -> int:
        """Number of distinct path-signature sheets that had at least one hit."""

    @property
    def live_tubes(self) -> int:
        """Total number of non-degenerate live tubes drawn across all sheets."""

    @property
    def torn_tubes(self) -> int:
        """Total number of source tubes that tore across all sheets."""

class IrradianceMap:
    """Estimated 2-D irradiance map on a ``MapGrid``."""

    @property
    def grid(self) -> MapGrid:
        """Detector grid definition."""

    @property
    def values(self) -> npt.NDArray[np.float64]:
        """Cell-centre irradiance values in energy/mm², shape ``(ny, nx)``."""

    @property
    def uncertainty(self) -> npt.NDArray[np.float64] | None:
        """Optional per-cell curvature uncertainty estimate, shape ``(ny, nx)``."""

    @property
    def corrected_values(self) -> npt.NDArray[np.float64] | None:
        """Curvature-corrected irradiance ``values - uncertainty``, shape ``(ny, nx)``."""

    @property
    def extent(self) -> tuple[float, float, float, float]:
        """Matplotlib-compatible ``(x_min, x_max, y_min, y_max)`` extent in mm."""

    @property
    def energy(self) -> float:
        """Integrated energy on the map (inside the grid)."""

    @property
    def peak(self) -> float:
        """Peak irradiance value across all cells, in energy/mm²."""

    @property
    def peak_uncertainty(self) -> float | None:
        """Signed curvature error estimate at the peak cell, or ``None``."""

    @property
    def peak_is_lower_bound(self) -> bool:
        """``True`` when ``peak`` is reported as a lower bound (always ``True`` for KDE)."""

    @property
    def energy_report(self) -> EnergyReport:
        """Disjoint energy accounting breakdown."""

    @property
    def folds(self) -> FoldReport:
        """Caustic / fold detection summary."""

    @property
    def sheets(self) -> SheetReport:
        """Ray-tube sheet and tearing summary."""

    @property
    def warnings(self) -> list[str]:
        """Diagnostic warnings emitted by the estimator."""

class BatchIrradianceEstimate:
    """Stochastic batch irradiance estimate with per-cell Student-t 95 % CIs."""

    @property
    def mean(self) -> IrradianceMap:
        """Mean irradiance map across all batches."""

    @property
    def se(self) -> npt.NDArray[np.float64]:
        """Per-cell standard error in energy/mm², shape ``(ny, nx)``."""

    @property
    def ci_half_width(self) -> npt.NDArray[np.float64]:
        """Per-cell 95 % Student-t CI half-width, shape ``(ny, nx)``."""

    @property
    def batches(self) -> int:
        """Number of independent batches accumulated."""

    @property
    def t_critical(self) -> float:
        """Two-sided 95 % Student-t critical value."""

    @property
    def energy_se(self) -> float:
        """Standard error of the total in-grid energy."""

    @property
    def energy_ci_half_width(self) -> float:
        """95 % Student-t CI half-width of the total in-grid energy."""

class Binning:
    """Histogram / cloud-in-cell binning irradiance estimator."""

    def __init__(self, mode: SubBin | None = None) -> None: ...
    @staticmethod
    def nearest() -> Binning:
        """Nearest-cell binning estimator."""

    @staticmethod
    def cloud_in_cell() -> Binning:
        """Cloud-in-cell (bilinear) binning estimator."""

    def estimate_points(
        self,
        grid: MapGrid,
        points: npt.NDArray[np.float64],
        energies: npt.NDArray[np.float64],
    ) -> IrradianceMap:
        """Estimates an irradiance map from ``(n, 2)`` hit coordinates and ``(n,)`` energies."""

class RayTubes:
    """Piecewise-linear ray-tube irradiance estimator over source-plane triangles."""

    def __init__(
        self,
        compute_uncertainty: bool = False,
        margin_warning_threshold: float = 0.05,
    ) -> None: ...
    def with_uncertainty(self, enabled: bool = True) -> RayTubes:
        """Returns a copy with curvature-based uncertainty estimation enabled."""

    def estimate_rectangular(
        self,
        grid: MapGrid,
        source_points: npt.NDArray[np.float64],
        hit_points: npt.NDArray[np.float64],
        energies: npt.NDArray[np.float64],
        nx_src: int,
        ny_src: int,
    ) -> IrradianceMap:
        """Estimates an irradiance map from a rectangular ``nx_src × ny_src`` source grid."""

class FootprintKernel:
    """Anisotropic elliptical footprint kernel for ``DifferentialEstimator``."""

    @staticmethod
    def gaussian(sigma_scale: float = 0.7, cutoff_sigma: float = 3.5) -> FootprintKernel:
        """2-D anisotropic Gaussian kernel."""

    @staticmethod
    def epanechnikov(radius_scale: float = 1.5) -> FootprintKernel:
        """Compactly supported 2-D anisotropic Epanechnikov kernel."""

class DifferentialEstimator:
    """Photon-differentials anisotropic footprint irradiance estimator (Schjøth et al. 2007)."""

    def __init__(
        self,
        kernel: FootprintKernel | None = None,
        min_sigma_cells: float = 0.35,
    ) -> None: ...
    @staticmethod
    def gaussian(sigma_scale: float = 0.7, cutoff_sigma: float = 3.5) -> DifferentialEstimator:
        """Creates a differential estimator with a custom Gaussian kernel."""

    @staticmethod
    def epanechnikov(radius_scale: float = 1.5) -> DifferentialEstimator:
        """Creates a differential estimator with an Epanechnikov kernel."""

    def with_min_sigma_cells(self, cells: float) -> DifferentialEstimator:
        """Returns a copy with the minimum principal-axis sigma floor in grid cells."""

class BandwidthRule:
    """Adaptive bandwidth selection rule for ``AdaptiveKde``."""

    @staticmethod
    def knn(k: int = 16, scale: float = 1.40) -> BandwidthRule:
        """k-nearest-neighbour adaptive bandwidth via a 2-D ``kiddo`` k-d tree."""

    @staticmethod
    def abramson(pilot_scale: float = 1.40, sensitivity: float = 0.5) -> BandwidthRule:
        """Two-stage Silverman–Abramson pilot-density square-root adaptive bandwidth."""

    @staticmethod
    def fixed_silverman(scale: float = 1.0) -> BandwidthRule:
        """Non-adaptive global Silverman bandwidth baseline."""

class BoundaryHandling:
    """Boundary treatment at the four detector edges for ``AdaptiveKde``."""

    @staticmethod
    def reflect() -> BoundaryHandling:
        """Mirror-reflects off-grid kernel indices across the four detector edges."""

    @staticmethod
    def renormalize() -> BoundaryHandling:
        """Truncates kernels at the detector edges and renormalizes in-grid weights."""

class AdaptiveKde:
    """Adaptive Gaussian KDE irradiance estimator for scattered point clouds."""

    def __init__(
        self,
        rule: BandwidthRule | None = None,
        boundary: BoundaryHandling | None = None,
        cutoff_sigma: float = 3.5,
        min_sigma_cells: float = 0.5,
        bandwidth_scale: float = 1.0,
    ) -> None: ...
    @staticmethod
    def knn(k: int = 16, scale: float = 1.40) -> AdaptiveKde:
        """Creates an adaptive KDE estimator using k-NN adaptive bandwidths."""

    @staticmethod
    def abramson(pilot_scale: float = 1.40, sensitivity: float = 0.5) -> AdaptiveKde:
        """Creates an adaptive KDE estimator using the Abramson pilot-density rule."""

    @staticmethod
    def fixed_silverman(scale: float = 1.0) -> AdaptiveKde:
        """Creates a fixed global Silverman KDE estimator (baseline)."""

    def with_boundary(self, boundary: BoundaryHandling) -> AdaptiveKde:
        """Returns a copy with the given boundary handling mode."""

    def with_cutoff_sigma(self, cutoff_sigma: float) -> AdaptiveKde:
        """Returns a copy with the given Gaussian truncation radius in sigma."""

    def with_min_sigma_cells(self, min_sigma_cells: float) -> AdaptiveKde:
        """Returns a copy with the given minimum bandwidth floor in grid-cell units."""

    def with_bandwidth_scale(self, bandwidth_scale: float) -> AdaptiveKde:
        """Returns a copy with an overall bandwidth multiplier."""

    def estimate_points(
        self,
        grid: MapGrid,
        points: npt.NDArray[np.float64],
        energies: npt.NDArray[np.float64],
    ) -> IrradianceMap:
        """Estimates an irradiance map from ``(n, 2)`` scattered hit positions and ``(n,)`` energies."""

class ProgressiveKde:
    """Probabilistic progressive-radius-shrink KDE accumulator (Knaus & Zwicker 2011; Hachisuka et al. 2008)."""

    def __init__(
        self,
        grid: MapGrid,
        base: AdaptiveKde | None = None,
        alpha: float = 0.7,
    ) -> None: ...
    def push_points(
        self,
        points: npt.NDArray[np.float64],
        energies: npt.NDArray[np.float64],
    ) -> None:
        """Accumulates one pass of hits and shrinks the kernel radius for the next pass."""

    @property
    def passes(self) -> int:
        """Number of passes accumulated so far."""

    @property
    def alpha(self) -> float:
        """Shrink exponent ``α``."""

    @property
    def next_bandwidth_scale(self) -> float:
        """Bandwidth scale multiplier that will be used on the next pass."""

    def current_map(self) -> IrradianceMap:
        """Returns the current progressive average ``IrradianceMap``."""

# ---------------------------------------------------- M2 & M3 variance tools

class WeightWindowConfig:
    """Configuration for Adjoint-Driven Russian Roulette and Splitting (M3 ADRRS)."""

    @staticmethod
    def from_guide(
        guide: RouletteGuide,
        window_size: float = 50.0,
        max_splits: int = 8,
        min_survival: float = 0.1,
        target_fraction: float = 0.50,
        target_contribution: float | None = None,
    ) -> WeightWindowConfig:
        """Creates a weight-window configuration backed by a learned ``RouletteGuide``."""

    @property
    def window_size(self) -> float:
        """Weight-window width ratio ``d_high / d_low``."""

    @property
    def max_splits(self) -> int:
        """Hard cap on copies spawned at a single splitting event."""

    @property
    def min_survival(self) -> float:
        """Defensive minimum survival probability for Russian roulette."""

    @property
    def target_fraction(self) -> float:
        """Multiplier on launch importance when ``target_contribution`` is unset."""

class ControlMap:
    """Exact per-cell control expectation ``E[g]`` on an ``Eyebox`` grid (M2)."""

    @staticmethod
    def from_irradiance_map(map: IrradianceMap, eyebox: Eyebox) -> ControlMap:
        """Builds a control map from an ``IrradianceMap`` on ``eyebox``'s grid."""

    @staticmethod
    def from_bins(
        values: npt.NDArray[np.float64], sub_bin: SubBin | None = None
    ) -> ControlMap:
        """Builds a control map from a ``(bins_y, bins_x)`` array of expected cell energies."""

    @property
    def values(self) -> npt.NDArray[np.float64]:
        """Expected cell energies, shape ``(bins_y, bins_x)``."""

    @property
    def total(self) -> float:
        """Total expected energy inside the eyebox."""

class CvCoefficient:
    """Control-variate coefficient rule ``β`` (M2)."""

    @staticmethod
    def unit() -> CvCoefficient:
        """Fixed unit coefficient ``β = 1.0``."""

    @staticmethod
    def fixed(beta: float) -> CvCoefficient:
        """Fixed scalar coefficient ``β``."""

    @staticmethod
    def pilot_optimal(pilot_batches: int = 4) -> CvCoefficient:
        """Per-cell optimal ``β`` estimated on independent pilot batches."""

class CvVarianceRatio:
    """Variance ratios ``Var(plain) / Var(cv)`` at equal ray count (M2)."""

    @property
    def map_rms(self) -> float:
        """Ratio of squared energy-weighted relative map RMS errors."""

    @property
    def efficiency(self) -> float:
        """Ratio of eyebox efficiency variances."""

    @property
    def min_over_max(self) -> float:
        """Ratio of ``min / max`` uniformity jackknife variances."""

    @property
    def nine_point(self) -> float:
        """Ratio of nine-point uniformity jackknife variances."""

    @property
    def cv(self) -> float:
        """Ratio of coefficient-of-variation uniformity jackknife variances."""

    @property
    def per_bin(self) -> npt.NDArray[np.float64]:
        """Per-cell variance ratio, shape ``(bins_y, bins_x)``."""

class CvTrace:
    """Output of a control-variate target-error trace (M2)."""

    @property
    def map(self) -> npt.NDArray[np.float64]:
        """Control-variate-corrected mean eyebox map, shape ``(bins_y, bins_x)``."""

    @property
    def error(self) -> npt.NDArray[np.float64]:
        """Per-cell standard error, shape ``(bins_y, bins_x)``."""

    @property
    def rms(self) -> float:
        """Energy-weighted relative RMS error of the CV map."""

    @property
    def plain_rms(self) -> float:
        """Plain (uncontrolled) relative RMS error at equal ray count."""

    @property
    def efficiency(self) -> float:
        """Control-variate eyebox efficiency."""

    @property
    def efficiency_se(self) -> float:
        """Standard error of ``efficiency``."""

    @property
    def plain_efficiency(self) -> float:
        """Plain (uncontrolled) eyebox efficiency."""

    @property
    def plain_efficiency_se(self) -> float:
        """Standard error of ``plain_efficiency``."""

    @property
    def variance_ratio(self) -> CvVarianceRatio:
        """Variance ratios ``Var(plain) / Var(cv)`` at equal ray count."""

    @property
    def rays(self) -> int:
        """Total rays traced (including pilot batches)."""

    @property
    def batches(self) -> int:
        """Batches accumulated (excluding pilot batches)."""

    @property
    def met(self) -> bool:
        """Whether the target error was met before hitting a cap."""

    @property
    def seconds(self) -> float:
        """Elapsed wall-clock time in seconds."""

# ----------------------------------------------------------------- coatings

class Layer:
    """One film: a material name, a physical thickness and a coherence flag."""

    def __init__(self, material: str, thickness_nm: float) -> None: ...
    def incoherent(self) -> Layer:
        """Treats the film as incoherent: intensities add, phases do not."""

    def with_roughness_nm(self, sigma_nm: float) -> Layer:
        """Névot–Croce roughness ``σ`` in nm at both interfaces."""

    @property
    def material(self) -> str:
        """The material name the film was built with."""

    @property
    def thickness_nm(self) -> float:
        """The physical thickness in nm."""

class LayerStack:
    """A stack of films, listed from the front side."""

    def __init__(self, layers: abc.Sequence[Layer]) -> None: ...
    @staticmethod
    def quarter_wave_ar(design_nm: float, material: Material) -> LayerStack:
        """A single quarter-wave anti-reflection film at ``design_nm``."""

    @staticmethod
    def bragg_mirror(
        design_nm: float, high: Material, low: Material, pairs: int
    ) -> LayerStack:
        """``pairs`` of quarter-wave high/low films, the high one first."""

    @staticmethod
    def partial_mirror(
        design_nm: float,
        target_r: float,
        n_incident: float,
        n_substrate: float,
        angle_deg: float,
        high: Material,
        low: Material,
    ) -> LayerStack:
        """A detuned partial mirror of ``target_r`` aimed at by thinning the front film."""

    def push(self, layer: Layer) -> None:
        """Appends a film."""

    def reversed(self) -> LayerStack:
        """The same stack, read from the other side."""

    @property
    def thickness_nm(self) -> float:
        """The total physical thickness in nm."""

    def materials(self) -> list[str]:
        """The material names, front first."""

    def thicknesses_nm(self) -> npt.NDArray[np.float64]:
        """The physical thicknesses, front first."""

    def reflectance_at(
        self,
        cos_theta: float | npt.NDArray[np.float64],
        wavelength_nm: float | npt.NDArray[np.float64],
        registry: MaterialRegistry,
        n_incident: float = 1.0,
        n_substrate: float = 1.0,
        front: bool = True,
    ) -> npt.NDArray[np.float64]:
        """The unpolarized reflectance ``(r_s + r_p)/2`` over arrays of cos θ and λ."""

    def transmittance_at(
        self,
        cos_theta: float | npt.NDArray[np.float64],
        wavelength_nm: float | npt.NDArray[np.float64],
        registry: MaterialRegistry,
        n_incident: float = 1.0,
        n_substrate: float = 1.0,
        front: bool = True,
    ) -> npt.NDArray[np.float64]:
        """The unpolarized transmittance ``(t_s + t_p)/2``, the same solve."""

    def __len__(self) -> int: ...

class MaterialRegistry:
    """The materials a stack's film names are resolved against."""

    def __init__(self) -> None: ...
    def insert(self, material: Material) -> None:
        """Inserts a material under its own name."""

    def insert_as(self, name: str, material: Material) -> None:
        """Inserts a material under an explicit name."""

    def names(self) -> list[str]:
        """The names the registry holds."""

    def __len__(self) -> int: ...

class CoatingSample:
    """The four power coefficients at one angle and wavelength."""

    @property
    def rs(self) -> float:
        """s reflectance."""

    @property
    def rp(self) -> float:
        """p reflectance."""

    @property
    def ts(self) -> float:
        """s transmittance."""

    @property
    def tp(self) -> float:
        """p transmittance."""

    @property
    def r(self) -> float:
        """The unpolarized reflectance."""

    @property
    def t(self) -> float:
        """The unpolarized transmittance."""

    @property
    def absorptance(self) -> float:
        """``1 − r − t``: what the stack absorbed."""

class Coating:
    """A layer stack solved exactly through navette."""

    def __init__(self, stack: LayerStack, registry: MaterialRegistry) -> None: ...
    def sample(
        self,
        cos_theta: float,
        wavelength_nm: float,
        n_incident: float,
        n_substrate: float,
        front: bool,
    ) -> CoatingSample:
        """The power coefficients at one incidence cosine and wavelength."""

    @property
    def cache_len(self) -> int:
        """How many solves the cache holds."""

    @property
    def errors(self) -> int:
        """How many solves failed."""

    def clear_cache(self) -> None:
        """Empties the cache."""

class CoatingLutBuilder:
    """A builder for a tabulated stack."""

    def wavelength_range_nm(self, first_nm: float, last_nm: float, step_nm: float) -> CoatingLutBuilder:
        """A uniform wavelength grid."""

    def angle_intervals(self, intervals: int) -> CoatingLutBuilder:
        """Uniform angle intervals between normal and grazing incidence."""

    def angles_cos(self, values: npt.NDArray[np.float64]) -> CoatingLutBuilder:
        """An explicit list of incidence cosines."""

    def target_error(self, max_amplitude_error: float) -> CoatingLutBuilder:
        """The amplitude error the refinement aims at."""

    def build(self) -> CoatingLut:
        """Builds the table."""

class CoatingLut:
    """A tabulated stack: interpolated answers without a solve per ray."""

    @staticmethod
    def builder(
        stack: LayerStack, registry: MaterialRegistry, front: Material, back: Material
    ) -> CoatingLutBuilder:
        """A builder for ``stack`` between the media ``front`` and ``back``."""

    @property
    def wavelength_range_nm(self) -> tuple[float, float]:
        """The tabulated wavelength range in nm."""

    @property
    def cos_range(self) -> tuple[float, float]:
        """The tabulated incidence-cosine range."""

    @property
    def max_error(self) -> float:
        """The worst amplitude error on the grid."""

    @property
    def max_phase_error(self) -> float:
        """The worst phase error on the grid, radians."""

    @property
    def target_met(self) -> bool:
        """Whether the refinement met every target it was given."""

    @property
    def fallbacks(self) -> int:
        """How many queries fell back to an exact solve."""

    def response(
        self,
        cos_theta: npt.NDArray[np.float64],
        wavelength_nm: npt.NDArray[np.float64],
        front: bool = True,
    ) -> tuple[
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
        npt.NDArray[np.float64],
    ]:
        """The four power coefficients over arrays of ``cos θ`` and ``λ``."""

    def sample(self, cos_theta: float, wavelength_nm: float, front: bool) -> CoatingSample:
        """The same coefficients at one angle and wavelength."""

def quarter_wave(design_nm: float, index: float) -> float:
    """The quarter-wave thickness of a material at a design wavelength."""

# ------------------------------------------------------------------ studies

class SingletSpec:
    """A singlet lens specification: focal length, glass, bending and thickness."""

    def __init__(self, focal_length_mm: float, glass: str) -> None: ...
    def bending(self, bending: float) -> SingletSpec:
        """The bending factor: ``0.0`` is equiconvex, ``1.0`` plano-convex."""

    def thickness_mm(self, center_thickness_mm: float) -> SingletSpec:
        """The centre thickness in mm."""

    def semi_diameter_mm(self, semi_diameter_mm: float) -> SingletSpec:
        """The clear semi-diameter in mm."""

    def without_image_plane(self) -> SingletSpec:
        """Leaves the image plane out."""

class Singlet:
    """A designed singlet: the radii it was solved for, and its back focal distance."""

    @staticmethod
    def design(spec: SingletSpec, catalogue: MaterialLibrary) -> Singlet:
        """Solves a specification into radii."""

    def build(self, catalogue: MaterialLibrary) -> System:
        """The sequential system the design builds."""

    @property
    def front_radius_mm(self) -> float: ...
    @property
    def back_radius_mm(self) -> float: ...
    @property
    def back_focal_distance_mm(self) -> float: ...

class AchromatSpec:
    """A cemented achromat specification: focal length, the crown and the flint."""

    def __init__(self, focal_length_mm: float, crown: str, flint: str) -> None: ...
    def thicknesses_mm(
        self, crown_thickness_mm: float, flint_thickness_mm: float
    ) -> AchromatSpec: ...
    def semi_diameter_mm(self, semi_diameter_mm: float) -> AchromatSpec: ...
    def without_image_plane(self) -> AchromatSpec: ...

class Achromat:
    """A designed achromat: its three radii and its back focal distance."""

    @staticmethod
    def design(spec: AchromatSpec, catalogue: MaterialLibrary) -> Achromat: ...
    def build(self, catalogue: MaterialLibrary) -> System: ...
    @property
    def radii_mm(self) -> tuple[float, float, float]: ...
    @property
    def back_focal_distance_mm(self) -> float: ...

def cooke_triplet_50mm(catalogue: MaterialLibrary) -> System:
    """The 50 mm f/4.5 Cooke triplet ``taffeta-seq`` ships as a reference."""

def double_gauss_100mm(catalogue: MaterialLibrary) -> System:
    """The 100 mm f/2 Double Gauss ``taffeta-seq`` ships as a reference."""

def plano_convex(
    catalogue: MaterialLibrary,
    radius_mm: float,
    semi_diameter_mm: float,
    thickness_mm: float,
    glass: str,
    image_distance_mm: float,
) -> System:
    """A plano-convex singlet from a radius, a semi-diameter and an image distance."""

def fold_mirror(fold_deg: float, semi_diameter_mm: float | None = None) -> Row:
    """A fold mirror: a tilted flat row."""

class SlabMedia:
    """The materials on each side of a slab."""

    @staticmethod
    def of_index(index: float) -> SlabMedia:
        """A plate of index ``n`` in air."""

    @staticmethod
    def of_glass(catalogue: MaterialLibrary, glass: str) -> SlabMedia:
        """A plate of a catalogue glass in air."""

class CouplerRegion:
    """A rectangular grating patch on a face."""

    def __init__(
        self, center_x_mm: float, center_y_mm: float, half_width_mm: float, half_height_mm: float
    ) -> None: ...
    def azimuth_rad(self, azimuth_rad: float) -> CouplerRegion:
        """The grating vector's direction, radians from local ``+x``."""

    def order(self, order: int, efficiency: float) -> CouplerRegion:
        """The diffracted order and its efficiency."""

class DiffractiveSlabSpec:
    """A diffractive slab: thickness, grating period, couplers, size and rim."""

    def __init__(self, thickness_mm: float, period_mm: float) -> None: ...
    def size(self, half_width_mm: float, half_height_mm: float) -> DiffractiveSlabSpec: ...
    def in_coupler(self, region: CouplerRegion, face: Face) -> DiffractiveSlabSpec: ...
    def out_coupler(self, region: CouplerRegion, face: Face) -> DiffractiveSlabSpec: ...
    def walls(self, walls: EdgeWalls) -> DiffractiveSlabSpec: ...
    def named(self, name: str) -> DiffractiveSlabSpec: ...

def diffractive_slab(media: SlabMedia, spec: DiffractiveSlabSpec) -> Plate:
    """Builds a diffractive slab from a specification."""

class MirrorPlane:
    """One partial mirror plane of a reflective slab."""

    def __init__(
        self, center_mm: tuple[float, float, float], half_width_mm: float, half_height_mm: float
    ) -> None: ...
    def tilted(self, x_deg: float, y_deg: float, z_deg: float) -> MirrorPlane: ...
    def reflectance(self, reflectance: float) -> MirrorPlane: ...

class ReflectiveSlabSpec:
    """A reflective slab: a cascade of partial mirrors between two faces."""

    def __init__(self, thickness_mm: float) -> None: ...
    def size(self, half_width_mm: float, half_height_mm: float) -> ReflectiveSlabSpec: ...
    def mirror(self, mirror: MirrorPlane) -> ReflectiveSlabSpec: ...
    def cascade(
        self,
        count: int,
        first_z_mm: float,
        pitch_x_mm: float,
        half_width_mm: float,
        half_height_mm: float,
    ) -> ReflectiveSlabSpec:
        """``count`` parallel 45° splitters on a pitch with equal output shares."""

    def named(self, name: str) -> ReflectiveSlabSpec: ...

def reflective_slab(media: SlabMedia, spec: ReflectiveSlabSpec) -> Cascade:
    """Builds a reflective slab from a specification."""

class FieldGroup:
    """A set of field points."""

    def __init__(self, fields: abc.Sequence[Field]) -> None: ...
    @staticmethod
    def on_axis() -> FieldGroup: ...
    @staticmethod
    def fan(half_field_deg: float, count: int) -> FieldGroup: ...
    def points(self) -> list[tuple[int, float, float]]:
        """The fields as ``(kind, x, y)`` rows; kind 0 is an angle, 1 a height."""

    def __len__(self) -> int: ...

class ProjectorPlacement:
    """Where a projector looks, and from how far."""

    def __init__(
        self, in_coupler_center_mm: tuple[float, float, float], forward: tuple[float, float, float]
    ) -> None: ...
    def up(self, up: tuple[float, float, float]) -> ProjectorPlacement:
        """The lens's up axis in the waveguide's frame."""

    def exit_pupil_gap_mm(self, gap_mm: float) -> ProjectorPlacement:
        """The distance from the launch plane back to the in-coupler, in mm."""

class ProjectorSource:
    """The source a projector delivers, with the numbers that explain it."""

    @property
    def exit_pupil_diameter_mm(self) -> float: ...
    @property
    def exit_pupil_distance_mm(self) -> float: ...
    def beam_angles_deg(self) -> tuple[list[float], list[float]]: ...
    @property
    def beam_angles_rad(self) -> tuple[list[float], list[float]]: ...
    def grid(self) -> SourceGrid:
        """The source grid at the in-coupler, ready for a :class:`Tracer`."""

def projector_source(
    system: System,
    fields: FieldGroup,
    wavelength_nm: float,
    pupil_rings: int,
    placement: ProjectorPlacement,
) -> ProjectorSource:
    """A projector's exit pupil and field angles as a source at a waveguide."""

# -------------------------------------------------------------- tolerancing

class Distribution:
    """The distribution of one tolerance between its limits."""

    @staticmethod
    def truncated_normal(sigmas: float = 2.0) -> Distribution:
        """A normal distribution cut off at the limits, the default.

        The limits lie ``sigmas`` standard deviations from the centre. A value
        that is not above 0 and at most 8 is refused when a model is built.
        """

    @staticmethod
    def uniform() -> Distribution:
        """Every value between the limits is equally likely."""

    @staticmethod
    def parabolic() -> Distribution:
        """A density proportional to ``1 - x²``, zero at the limits."""

    def kind(self) -> str:
        """``"truncated_normal"``, ``"uniform"`` or ``"parabolic"``."""

    @property
    def sigmas(self) -> float | None:
        """Standard deviations from the centre to a limit, for a truncated normal."""

    def quantile(self, u: float) -> float:
        """The value in ``[-1, 1]`` below which the fraction ``u`` of draws lies."""

    @property
    def std_dev(self) -> float:
        """The standard deviation, as a fraction of the limit."""

class IrregularityModel:
    """The surface shape that irregularity, form code B, is given."""

    @staticmethod
    def astigmatism() -> IrregularityModel:
        """Astigmatism at a random orientation, the default."""

    @staticmethod
    def half_astigmatism_half_spherical() -> IrregularityModel:
        """Astigmatism and primary spherical in equal parts."""

    @staticmethod
    def low_order_zernike() -> IrregularityModel:
        """Noll terms 5 to 11 at random, with equal expected RMS."""

    def kind(self) -> str:
        """The name of the constructor."""

class PowerRule:
    """What the height of a power callout, form code A, means on a curved surface.

    The rules agree on a flat surface and part as it gets steeper.
    """

    @staticmethod
    def parabolic() -> PowerRule:
        """The height of a parabola over the test diameter, the default.

        The curvature change is ``8·ΔPV/D²``.
        """

    @staticmethod
    def surface_normal() -> PowerRule:
        """The departure along the surface normal.

        On a sphere the curvature change is ``4·ΔPV·(1+w)/D²`` with
        ``w = √(1 − (D/2R)²)``. Other shapes are integrated numerically.
        """

    def kind(self) -> str:
        """``"parabolic"`` or ``"surface_normal"``."""

class CenteringSampling:
    """How a centering error is drawn."""

    @staticmethod
    def uniform_disc() -> CenteringSampling:
        """Evenly over the disc whose radius is the limit, the default."""

    @staticmethod
    def per_axis(distribution: Distribution) -> CenteringSampling:
        """Independently along x and y, each up to the limit.

        The total can then reach √2 times the callout.
        """

    def kind(self) -> str:
        """``"uniform_disc"`` or ``"per_axis"``."""

class MeltCorrelation:
    """Which elements share one draw of index and Abbe number."""

    @staticmethod
    def per_element() -> MeltCorrelation:
        """Every element has its own glass, the default."""

    @staticmethod
    def per_glass() -> MeltCorrelation:
        """Elements of one glass name with the same callout come from one melt."""

    def kind(self) -> str:
        """``"per_element"`` or ``"per_glass"``."""

class ToleranceOptions:
    """How a document's tolerances are turned into random draws."""

    def __init__(
        self,
        *,
        radius: Distribution | None = None,
        thickness: Distribution | None = None,
        form: Distribution | None = None,
        material: Distribution | None = None,
        centering: CenteringSampling | None = None,
        irregularity: IrregularityModel | None = None,
        power: PowerRule | None = None,
        melt: MeltCorrelation | None = None,
        coatings: abc.Mapping[str, LayerStack] | None = None,
        roll: Distribution | None = None,
        mounting: str = "sampled",
    ) -> None:
        """Every argument left out keeps the engine's default.

        ``coatings`` maps the coating names a document may refer to onto stacks.
        A reference that is restricted to one catalogue does not find them.

        ``mounting`` is ``"sampled"``, the default, or ``"reported"``: the
        mounting and joint tolerances of an assembly then only become findings,
        and every part sits at its nominal place.
        """

    @property
    def radius(self) -> Distribution:
        """Distribution of radius tolerances."""

    @property
    def thickness(self) -> Distribution:
        """Distribution of thickness, axial position and bond tolerances."""

    @property
    def form(self) -> Distribution:
        """Distribution of form amplitudes."""

    @property
    def material(self) -> Distribution:
        """Distribution of index and Abbe-number tolerances."""

    @property
    def centering(self) -> CenteringSampling:
        """How centering errors are drawn, those of a mounting included."""

    @property
    def irregularity(self) -> IrregularityModel:
        """The shape of irregularity."""

    @property
    def power(self) -> PowerRule:
        """What the height of a power callout means on a curved surface."""

    @property
    def melt(self) -> MeltCorrelation:
        """Which elements share a melt."""

    @property
    def roll(self) -> Distribution:
        """Distribution of the roll of parts and groups about their axis."""

    @property
    def mounting(self) -> str:
        """``"sampled"`` or ``"reported"``."""

class ToleranceFinding:
    """One callout that is not sampled, or not traced, exactly as written."""

    @property
    def kind(self) -> str:
        """What happened to it.

        From ``ToleranceModel.findings()``: ``"not_mapped"`` (it would change the
        rays, but has no rule), ``"report_only"`` (it moves no ray),
        ``"double_counted"`` (another callout states the same error),
        ``"no_effect"``, ``"approximated"`` or ``"check"``.

        From ``ToleranceBudget.findings`` also ``"not_budgeted"``: no value was
        chosen for it.

        From ``ToleranceModel.build_findings()``: ``"coating_dropped"``,
        ``"glass_ambiguous"``, ``"coating_ambiguous"``,
        ``"grating_order_single"``, ``"aperture_approximated"``,
        ``"dispersion_modelled"``, ``"medium_conflict"``, ``"cement_missing"`` or
        ``"no_image_plane"``.
        """

    @property
    def path(self) -> str:
        """Dotted path of the place in the document."""

    @property
    def detail(self) -> str:
        """What was done and why."""

class Tolerance:
    """One sampled manufacturing error."""

    @property
    def kind(self) -> str:
        """``"radius"``, ``"power"``, ``"irregularity"``,
        ``"rotational_irregularity"``, ``"tilt"``, ``"decenter"``,
        ``"thickness"``, ``"index"`` or ``"abbe_number"`` for an error of a part.

        ``"mount_tilt"``, ``"mount_decenter"``, ``"axial_position"`` or ``"roll"``
        for a part or a group in its mount, ``"cement_wedge"`` or
        ``"bond_thickness"`` for a cemented joint."""

    @property
    def path(self) -> str:
        """Dotted path of the callout it comes from."""

    @property
    def surfaces(self) -> list[int]:
        """Rows of the system it acts on. A surface the light meets twice has two."""

    @property
    def minus(self) -> float:
        """Lower limit, in ``unit``."""

    @property
    def plus(self) -> float:
        """Upper limit, in ``unit``."""

    @property
    def unit(self) -> str:
        """Unit of the limits."""

    @property
    def centre(self) -> float:
        """The middle of the band."""

    @property
    def half_width(self) -> float:
        """Half the width of the band."""

    @property
    def components(self) -> int:
        """How many numbers describe one draw: one for a length, two for a tilt."""

    @property
    def dimensions(self) -> int:
        """How many sampling dimensions one draw takes."""

    @property
    def std_devs(self) -> npt.NDArray[np.float64]:
        """Standard deviation of each component, in ``unit``."""

class ToleranceModel:
    """The tolerances of one Format 1 document, ready to perturb its system.

    A callout that is not sampled exactly as written becomes a finding. The
    ``repr`` counts the findings and ``str`` lists them.
    """

    @staticmethod
    def from_file(
        path: str | os.PathLike[str],
        catalogue: MaterialLibrary | None = None,
        options: ToleranceOptions | None = None,
        components: abc.Mapping[str, str] | None = None,
    ) -> ToleranceModel:
        """Reads a ``taffeta.component/1`` or ``taffeta.assembly/1`` file.

        ``catalogue`` defaults to the built-in presets. An assembly's component
        paths start at its own folder. ``components`` maps the names an assembly
        uses to the text of component documents, and is searched first.
        """

    @staticmethod
    def from_text(
        text: str,
        catalogue: MaterialLibrary | None = None,
        options: ToleranceOptions | None = None,
        components: abc.Mapping[str, str] | None = None,
    ) -> ToleranceModel:
        """Reads the text of a component or an assembly document.

        No file is opened: ``components`` supplies every component that the
        assembly names but does not contain.
        """

    @staticmethod
    def from_document(
        document: ComponentDocument | AssemblyDocument,
        catalogue: MaterialLibrary | None = None,
        options: ToleranceOptions | None = None,
        components: abc.Mapping[str, ComponentDocument] | None = None,
    ) -> ToleranceModel:
        """Reads a document object.

        ``components`` maps the names an assembly uses to documents. Another
        path starts at the folder the assembly was read from.
        """

    def tolerances(self) -> list[Tolerance]:
        """The sampled errors."""

    def findings(self) -> list[ToleranceFinding]:
        """Every stated callout that is not sampled exactly as written."""

    def build_findings(self) -> list[ToleranceFinding]:
        """What building the nominal system could not carry exactly."""

    @property
    def nominal(self) -> System:
        """The system without any error, with its image plane."""

    @property
    def reference_wavelength_nm(self) -> float:
        """The document's design wavelength, or the d line."""

    @property
    def components(self) -> int:
        """Length of the list of errors that describes one build."""

    @property
    def dimensions(self) -> int:
        """Sampling dimensions of one build."""

    def scaled(self, factor: float) -> ToleranceModel:
        """The same model with every limit multiplied by ``factor``."""

    def system(self, errors: abc.Sequence[float] | npt.NDArray[np.float64]) -> System:
        """The system built with a list of errors, before any refocusing.

        ``errors`` has ``components`` entries, tolerance after tolerance, in the
        unit of each. ``Trial.errors`` is such a list.
        """

class Metric:
    """A figure measured on every build."""

    @staticmethod
    def rms_spot(field: Field, wavelengths_nm: abc.Sequence[float]) -> Metric:
        """RMS spot radius about the centroid, in mm, all wavelengths together."""

    @staticmethod
    def rms_wavefront(field: Field, wavelength_nm: float) -> Metric:
        """RMS wavefront error about its mean, in waves."""

    @staticmethod
    def mtf(
        field: Field, wavelength_nm: float, frequency_cpmm: float, direction: str = "lowest"
    ) -> Metric:
        """Geometric MTF at one spatial frequency.

        ``direction`` is ``"tangential"``, ``"sagittal"`` or ``"lowest"``, the
        lower of the two.
        """

    @staticmethod
    def focal_length(wavelength_nm: float) -> Metric:
        """Effective focal length in mm."""

    @staticmethod
    def back_focus(wavelength_nm: float) -> Metric:
        """Distance from the last optical surface to the paraxial focus, in mm."""

    @staticmethod
    def boresight(field: Field, wavelength_nm: float) -> Metric:
        """Distance in mm the chief ray's image point moves from the nominal one."""

    def kind(self) -> str:
        """The name of the constructor."""

    @property
    def larger_is_better(self) -> bool:
        """Whether a larger value is a better one."""

class BackFocus:
    """Moves the image plane along the axis before a build is measured."""

    @staticmethod
    def paraxial(wavelength_nm: float) -> BackFocus:
        """Follows the paraxial focus, keeping the nominal offset from it.

        The paraxial focus does not see irregularity.
        """

    @staticmethod
    def best(metric: Metric, range_mm: float = 0.1) -> BackFocus:
        """Searches for the image position with the best value of a metric.

        ``metric`` is a spot, a wavefront or an MTF. The search starts within
        ``range_mm`` of the paraxial focus and widens by itself.
        """

    def kind(self) -> str:
        """``"paraxial"`` or ``"best"``."""

class NoCompensation:
    """Leaves the image plane where the errors put it."""

    def __init__(self) -> None:
        """There is nothing to set."""

class MetricRays:
    """The rays every build is measured with, the same for all builds."""

    def __init__(
        self,
        pupil: PupilPattern | None = None,
        aiming: str = "paraxial",
        mtf: SampledMtf | None = None,
    ) -> None:
        """Defaults: 128 Sobol pupil points and an MTF from 2 scrambles of 256.

        ``aiming`` is ``"paraxial"`` or ``"real"``. A hexapolar pattern puts a
        ring on the stop's rim, where a small error decides whether it is
        blocked, and a metric then jumps from build to build.
        """

    @property
    def aiming(self) -> str:
        """``"paraxial"`` or ``"real"``."""

    @property
    def mtf(self) -> SampledMtf:
        """Sampling of the MTF."""

    @property
    def pupil_points(self) -> int:
        """How many pupil points a spot or a wavefront is measured with."""

class Measured:
    """One measured build."""

    @property
    def values(self) -> npt.NDArray[np.float64]:
        """One value per metric."""

    @property
    def adjustment_mm(self) -> float:
        """The compensator's adjustment in mm."""

    @property
    def transmitted(self) -> float:
        """The smallest share of launched rays that reached the image."""

class Evaluation:
    """What to measure on every build, and what to adjust first."""

    def __init__(
        self,
        metrics: abc.Sequence[Metric],
        compensator: BackFocus | NoCompensation,
        rays: MetricRays | None = None,
    ) -> None:
        """The compensator has no default, because it changes every result."""

    def metrics(self) -> list[Metric]:
        """The figures to measure."""

    def measure(self, system: System) -> Measured:
        """Measures one system as its own nominal. A boresight is then zero."""

    def compensate(self, nominal: System, build: System) -> tuple[System, float]:
        """The build as it is measured, and the size of the adjustment in mm."""

class Sensitivity:
    """The effect of one component of one tolerance."""

    @property
    def tolerance(self) -> int:
        """Index into ``ToleranceModel.tolerances()``."""

    @property
    def component(self) -> int:
        """Which component of it, for a tilt or an oriented form error."""

    @property
    def at_minus(self) -> Measured | None:
        """The build with only this error, at its lower limit.

        ``None`` if it could not be measured.
        """

    @property
    def at_plus(self) -> Measured | None:
        """The same at its upper limit."""

class RssPrediction:
    """What the sensitivities predict for a random build."""

    @property
    def mean(self) -> float:
        """Expected value."""

    @property
    def std_dev(self) -> float:
        """Standard deviation: the root sum of squares of each error's own."""

    @property
    def change_at_limits(self) -> float:
        """Root sum of squares of the largest change each error makes at a limit."""

class SensitivityReport:
    """The one-at-a-time pass over a model."""

    @staticmethod
    def run(model: ToleranceModel, evaluation: Evaluation) -> SensitivityReport:
        """Measures every error of the model alone, at both of its limits."""

    @property
    def nominal(self) -> Measured:
        """The nominal build."""

    def entries(self) -> list[Sensitivity]:
        """One entry per component, in the order of the model's error list."""

    def ranking(self, metric: int) -> list[tuple[int, float]]:
        """The tolerances by the largest change they make to one metric.

        Largest first, as ``(index, change)``. An error that cannot be measured
        at a limit has an infinite change.
        """

    def order(self) -> list[int]:
        """The tolerances by their share in all metrics together, largest first."""

    def rss(self, metric: int) -> RssPrediction:
        """Adds the sensitivities up into a prediction for one metric."""

    def __len__(self) -> int: ...

class Requirement:
    """What a metric must do for a build to pass."""

    @staticmethod
    def at_most(limit: float) -> Requirement:
        """At most this value."""

    @staticmethod
    def at_least(limit: float) -> Requirement:
        """At least this value."""

    @staticmethod
    def between(low: float, high: float) -> Requirement:
        """Between two values, both allowed."""

    def is_met(self, value: float) -> bool:
        """Whether a value meets it."""

class Interval:
    """A value and the interval it lies in at the run's confidence."""

    @property
    def value(self) -> float:
        """The estimate."""

    @property
    def low(self) -> float:
        """Lower end. Minus infinity when the sample is too small to give one."""

    @property
    def high(self) -> float:
        """Upper end. Infinity when the sample is too small to give one."""

class Yield:
    """A share of passing builds, with two measures of its error."""

    @property
    def share(self) -> Interval:
        """The share with its Wilson interval, which treats trials as independent."""

    @property
    def standard_error(self) -> float:
        """Standard error from the spread between scrambles.

        It knows about the sequence. It is zero if all scrambles agree.
        """

class MetricSummary:
    """The distribution of one metric over the builds."""

    @property
    def nominal(self) -> float:
        """Its value without errors."""

    @property
    def mean(self) -> float:
        """Mean over the builds that could be measured."""

    @property
    def std_dev(self) -> float:
        """Standard deviation over the same builds."""

    @property
    def percentiles(self) -> list[tuple[float, Interval]]:
        """Each requested share and the value below which that share of builds lies.

        A build that could not be measured counts as the worst value. The
        intervals assume independent trials, which Sobol points are not.
        """

    @property
    def yielded(self) -> Yield | None:
        """The share of all builds that meet this metric's requirement."""

class Trial:
    """One random build."""

    @property
    def index(self) -> int:
        """Its number in the run."""

    @property
    def errors(self) -> npt.NDArray[np.float64]:
        """Its errors, as ``ToleranceModel.system`` takes them."""

    @property
    def measured(self) -> Measured | None:
        """What was measured, or ``None`` for a build that could not be."""

    @property
    def failure(self) -> str | None:
        """Why nothing could be measured, or ``None``."""

class MonteCarlo:
    """A Monte Carlo run over the tolerances of a model.

    A trial depends only on the seed, the number of batches and its index, so it
    can be rebuilt alone.
    """

    def __init__(
        self,
        evaluation: Evaluation,
        requirements: abc.Sequence[Requirement | None] | None = None,
        *,
        trials: int = 1024,
        batches: int = 8,
        sequence: Sequence | None = None,
        seed: int = 0,
        percentiles: abc.Sequence[float] | None = None,
        confidence: float = 0.95,
    ) -> None:
        """``requirements`` has one entry per metric, ``None`` to only report it.

        ``trials`` is a multiple of ``batches``, the number of independent
        scrambles, which is at least two. A power of two of trials per batch
        samples best. ``sequence`` defaults to Sobol, and ``percentiles`` to
        0.5, 0.9 and 0.98.
        """

    @property
    def trials(self) -> int:
        """Number of builds."""

    @property
    def batches(self) -> int:
        """Independent scrambles. Trial ``i`` belongs to batch ``i % batches``."""

    @property
    def sequence(self) -> Sequence:
        """The point-sequence family."""

    @property
    def seed(self) -> int:
        """Seed of the whole run."""

    @property
    def percentiles(self) -> list[float]:
        """Shares, from 0 to 1, at which percentiles are reported."""

    @property
    def confidence(self) -> float:
        """Confidence of the intervals."""

    def run(self, model: ToleranceModel) -> MonteCarloResult:
        """Runs every trial and sums them up, with the interpreter lock released.

        The result does not depend on the number of threads. A trial that cannot
        be measured is a build that fails, not an error.
        """

    def trial(self, model: ToleranceModel, index: int) -> Trial:
        """Builds and measures one trial alone, exactly as the run does.

        Past 32 dimensions this repeats the sensitivity pass of the run.
        """

class MonteCarloResult:
    """The result of a Monte Carlo run. ``len()`` is the number of builds."""

    @property
    def nominal(self) -> Measured:
        """The system without errors, compensated like every build."""

    @property
    def metrics(self) -> list[MetricSummary]:
        """One summary per metric."""

    @property
    def yielded(self) -> Yield:
        """The share of builds that meet every requirement."""

    @property
    def failed(self) -> int:
        """Builds that could not be measured. They fail in every yield."""

    @property
    def sobol_dimensions(self) -> int:
        """Dimensions sampled with Sobol points."""

    @property
    def pseudo_dimensions(self) -> int:
        """Dimensions sampled pseudo-randomly."""

    @property
    def finding_count(self) -> int:
        """How many findings the model had, build findings included."""

    @property
    def values(self) -> npt.NDArray[np.float64]:
        """The measured values, ``(trials, metrics)``. NaN for a failed build."""

    @property
    def errors(self) -> npt.NDArray[np.float64]:
        """The errors of every build, ``(trials, components)``."""

    @property
    def adjustments_mm(self) -> npt.NDArray[np.float64]:
        """The compensator's adjustment of every build. NaN for a failed build."""

    @property
    def transmitted(self) -> npt.NDArray[np.float64]:
        """The smallest share of rays through, per build. NaN for a failed build."""

    @property
    def measurable(self) -> npt.NDArray[np.bool_]:
        """Whether each build could be measured."""

    def failures(self) -> list[tuple[int, str]]:
        """The builds that could not be measured, and why."""

    def trial(self, index: int) -> Trial:
        """One build of the run."""

    def __len__(self) -> int: ...

# ------------------------------------------------------ tolerance budgets

class StandardValues:
    """The values that are usual on a drawing for one kind of tolerance."""

    @property
    def kind(self) -> str:
        """The kind, as :attr:`Tolerance.kind` names it."""

    @property
    def unit(self) -> str:
        """The unit of every value here: ``"mm"``, ``"fringes"``, ``"arcmin"``,
        ``"%"``, or empty for an index."""

    @property
    def values(self) -> list[float]:
        """The ± limits, loosest first."""

    @property
    def reference(self) -> float:
        """The value at which one tolerance costs exactly its cost weight."""

    @property
    def loosest(self) -> float:
        """The loosest value a budget uses by default."""

    @property
    def tightest(self) -> float:
        """The tightest value a budget uses by default."""

    @property
    def source(self) -> str:
        """Where the values come from."""

def standard_values() -> dict[str, StandardValues]:
    """The values a budget chooses from, by the kind of tolerance."""

class BudgetRule:
    """How one callout, or every callout of a kind, takes part in a budget.

    Values are ± limits in the unit of :class:`StandardValues`.
    """

    def __init__(
        self,
        loosest: float | None = None,
        tightest: float | None = None,
        *,
        cost: float = 1.0,
    ) -> None:
        """Chooses a standard value from ``loosest`` down to ``tightest``.

        ``None`` takes the default of the ladder. ``cost`` is what the tolerance
        costs at the reference value of its ladder. Half the tolerance costs
        twice as much. Only ratios between callouts matter.
        """

    @staticmethod
    def fixed(value: float) -> BudgetRule:
        """Writes this value, simulates it, and never changes it."""

    @staticmethod
    def leave_out() -> BudgetRule:
        """Does not touch the callout.

        If the document states it, it is simulated as stated. If not, the budget
        assumes that the error does not exist, and a finding says so.
        """

    @property
    def action(self) -> str:
        """``"vary"``, ``"fixed"`` or ``"leave_out"``."""

    @property
    def loosest(self) -> float | None:
        """The loosest value allowed, or ``None`` for the default."""

    @property
    def tightest(self) -> float | None:
        """The tightest value allowed, or ``None`` for the default."""

    @property
    def value(self) -> float | None:
        """The value of a fixed one."""

    @property
    def cost(self) -> float:
        """The cost weight."""

class InverseTolerancing:
    """The search for the tolerances that meet a requirement and a yield.

    All budgets lie on one path from loose to tight. The sensitivities and the
    cost weights set its order. A first pass predicts where on the path the yield
    is reached, and Monte Carlo runs confirm the place. A looser target never
    makes any tolerance tighter.
    """

    def __init__(
        self,
        run: MonteCarlo,
        required_yield: float,
        *,
        kinds: abc.Mapping[str, BudgetRule] | None = None,
        callouts: abc.Mapping[str, BudgetRule] | None = None,
        max_rounds: int = 64,
        max_trials: int | None = None,
    ) -> None:
        """``run`` holds the metrics, their limits, the compensator, the seed and
        the trials of one round.

        A budget passes when the lower end of the yield's interval reaches
        ``required_yield``. ``kinds`` has rules by :attr:`Tolerance.kind`, and
        ``callouts`` by :attr:`BudgetEntry.path`, which goes first.
        Mounting errors and joints are chosen only where a rule names their kind
        or their path; otherwise they stay as stated. Their standard values are
        provisional.
        ``max_trials`` counts the trials of all rounds. At least two rounds are
        needed.
        """

    @property
    def run(self) -> MonteCarlo:
        """The run that confirms a budget."""

    @property
    def required_yield(self) -> float:
        """The share of builds that must meet every requirement."""

    @property
    def max_rounds(self) -> int:
        """The largest number of Monte Carlo runs."""

    @property
    def max_trials(self) -> int | None:
        """The largest number of trials over all rounds, or ``None``."""

    def solve(
        self,
        document: ComponentDocument | AssemblyDocument,
        catalogue: MaterialLibrary | None = None,
        options: ToleranceOptions | None = None,
        components: abc.Mapping[str, ComponentDocument] | None = None,
    ) -> ToleranceBudget:
        """Finds the budget of a document.

        The arguments are those of :meth:`ToleranceModel.from_document`. A target
        out of reach is not an error: read :attr:`ToleranceBudget.outcome`. The
        result does not depend on the number of threads.
        """

class BudgetEntry:
    """One simulated tolerance of a budget."""

    @property
    def kind(self) -> str:
        """The kind, as :attr:`Tolerance.kind` names it."""

    @property
    def path(self) -> str:
        """Dotted path of the callout."""

    @property
    def shared_with(self) -> list[str]:
        """Further callouts with the same value: the same part used twice, or
        another part from the same melt."""

    @property
    def status(self) -> str:
        """``"budgeted"``, ``"fixed"`` by the caller, or ``"stated"`` by the
        document and left alone."""

    @property
    def value(self) -> float:
        """The ± limit in ``unit``."""

    @property
    def unit(self) -> str:
        """The unit of ``value``."""

    @property
    def replaced(self) -> float | None:
        """What the document stated before, in the same unit."""

    @property
    def allowed(self) -> tuple[float, float] | None:
        """The loosest and the tightest value it could take."""

    @property
    def cost(self) -> float | None:
        """Its cost weight, for a budgeted one."""

    @property
    def share(self) -> float:
        """Its share of the change that a build near the 90 % point sees,
        averaged over the metrics with a requirement. All shares add up to one."""

    @property
    def sensitivity(self) -> list[float]:
        """Per metric, the largest change it makes alone at either limit."""

class BudgetRound:
    """One Monte Carlo run of the search."""

    @property
    def position(self) -> int:
        """The place on the path from loose (0) to tight."""

    @property
    def expected(self) -> float:
        """The yield the first pass expected there."""

    @property
    def yielded(self) -> Yield:
        """The yield of the run."""

    @property
    def passed(self) -> bool:
        """Whether it reached the target."""

class ToleranceBudget:
    """A budget and the evidence for it.

    If the target was not reached, this is the best budget found.
    """

    @property
    def outcome(self) -> str:
        """``"reached"``; out of reach: ``"nominal_misses"`` (the design misses a
        limit without any error) or ``"tightest_misses"`` (the tightest allowed
        values miss the yield); without an answer: ``"out_of_rounds"``,
        ``"out_of_trials"`` or ``"too_few_trials"`` (one round cannot tell)."""

    @property
    def is_reached(self) -> bool:
        """Whether the budget reaches the target."""

    @property
    def is_unreachable(self) -> bool:
        """Whether the target is out of reach with the allowed values."""

    @property
    def is_unfinished(self) -> bool:
        """Whether the search stopped without an answer."""

    @property
    def reason(self) -> str:
        """The outcome in words, with its numbers."""

    @property
    def document(self) -> ComponentDocument | AssemblyDocument:
        """The document with the budget written in.

        An assembly has no folder. The components it names are in
        ``components``; the files they came from do not hold the budget.
        """

    @property
    def components(self) -> dict[str, ComponentDocument]:
        """The components that the assembly names, with the budget written in.
        Empty when every component is inside the document."""

    @property
    def model(self) -> ToleranceModel:
        """The model of ``document``, as the confirming run used it."""

    @property
    def entries(self) -> list[BudgetEntry]:
        """Every tolerance that was simulated."""

    @property
    def findings(self) -> list[ToleranceFinding]:
        """Everything that was not budgeted or not simulated as written."""

    @property
    def confirmation(self) -> MonteCarloResult:
        """The run at the values of ``document``. ``InverseTolerancing.run`` on
        ``model`` gives the same result."""

    @property
    def yielded(self) -> Yield:
        """The confirmed yield."""

    @property
    def required_yield(self) -> float:
        """The yield that was asked for."""

    @property
    def seed(self) -> int:
        """Seed of every run."""

    @property
    def rounds(self) -> list[BudgetRound]:
        """Every run of the search, in order."""

    @property
    def trials(self) -> int:
        """Trials over all rounds."""

    @property
    def position(self) -> tuple[int, int]:
        """The place of this budget on the path, and the path's last place."""

    @property
    def first_pass(self) -> int:
        """The place the first pass chose."""

    @property
    def cost(self) -> float:
        """The total cost of the budgeted values, by the cost weights."""

# --------------------------------------------------- detectors and sensors

class PhasedBeamResult:
    """A beam trace that also keeps the optical path of each detector footprint.

    It comes from :meth:`BeamTracer.trace_field_with_phase`. Footprints are
    numbered in the order of the arrays below.
    """

    @property
    def result(self) -> BeamResult:
        """The ordinary beam result, with its energy ledger. It is a copy."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength of the launch, nm."""

    def surfaces(self) -> npt.NDArray[np.int64]:
        """The detector surface each footprint lies on, shape ``(n,)``."""

    def powers(self) -> npt.NDArray[np.float64]:
        """The power of each footprint, shape ``(n,)``."""

    def directions(self) -> npt.NDArray[np.float64]:
        """The unit direction in which each footprint's light arrives.

        It is in world axes, shape ``(n, 3)``.
        """

    def fields(self) -> npt.NDArray[np.complex128]:
        """The complex field of each footprint in world axes, shape ``(n, 3)``.

        It carries the phases of the interfaces. The phase of the optical path is
        not in it, see :meth:`optical_paths_mm`.
        """

    def optical_paths_mm(self, position_mm: tuple[float, float]) -> npt.NDArray[np.float64]:
        """The optical path of each footprint at one position, mm, shape ``(n,)``.

        ``position_mm`` is in the detector's own ``(x, y)``. The path counts from
        the wavefront through the first launch vertex.
        """

    def path_difference_mm(
        self, first: int, second: int, position_mm: tuple[float, float]
    ) -> float:
        """The optical path of footprint ``first`` less that of ``second``, mm.

        The subtraction is compensated, so it is more exact than the difference of
        two values of :meth:`optical_paths_mm`. ``IndexError`` for a footprint that
        does not exist, ``ValueError`` for footprints on different detectors.
        """

    def polygon(self, index: int) -> npt.NDArray[np.float64]:
        """The outline of one footprint in the detector's ``(x, y)``, mm.

        The shape is ``(vertices, 2)``.
        """

    def slopes_per_mm(self) -> npt.NDArray[np.float64]:
        """How fast the density of each footprint falls along the detector's x
        and y, per mm, shape ``(n, 2)``.

        The density is proportional to ``exp(-(sx * x + sy * y))``. It is uniform,
        and the row zero, unless light crossed absorbing media between tilted
        faces.
        """

    def holes(self, index: int) -> list[npt.NDArray[np.float64]]:
        """The holes of one footprint, each as :meth:`polygon` gives the outline."""

    def __len__(self) -> int: ...

class Obliquity:
    """How much of the light a pixel accepts against the incidence angle.

    The footprint of an oblique beam is larger already, so the maps carry the
    geometric cosine without this. It is an extra acceptance.
    """

    @staticmethod
    def uniform() -> Obliquity:
        """No angular weighting, the default."""

    @staticmethod
    def cosine() -> Obliquity:
        """The cosine of the incidence angle."""

    @staticmethod
    def cosine_power(exponent: float) -> Obliquity:
        """The cosine to the power ``exponent``.

        An exponent that is negative or not finite is refused by
        :meth:`ProjectingSensor.with_obliquity`.
        """

    def kind(self) -> str:
        """``"uniform"``, ``"cosine"`` or ``"cosine_power"``."""

    @property
    def exponent(self) -> float | None:
        """The exponent of a cosine power."""

    def factor(self, cos_incidence: float) -> float:
        """The accepted share of the power at an incidence cosine."""

class SensorResponse:
    """The sensor's own interface: a coating on the medium the light is detected in."""

    def __init__(self, coating: Coating | CoatingLut | MetalMirror, medium: Material) -> None:
        """``coating`` on ``medium``, listed from the detector's local ``-z`` side."""

    @staticmethod
    def uncoated(medium: Material) -> SensorResponse:
        """The bare surface of ``medium``, by the Fresnel equations."""

    @staticmethod
    def tabulated(
        stack: LayerStack,
        registry: MaterialRegistry,
        outside: Material,
        medium: Material,
        wavelength_range_nm: tuple[float, float, float],
        angle_intervals: int = 128,
    ) -> SensorResponse:
        """The film ``stack`` on ``medium``, tabulated once.

        Prefer this to a :class:`Coating` when the light has many directions: a
        ``Coating`` is solved again for every new angle. ``outside`` is the scene's
        medium at the detector. Light may arrive from either side, and ``medium``
        may absorb. ``wavelength_range_nm`` is first, last and step; 2 nm steps with
        the default angles keep a hit within about 1e-4 of the solved film on a 30°
        cone. A hit outside the range is a :class:`WaveguideError`.
        """

class Analyzer:
    """A passive polarization filter fixed in the detector's own ``(x, y)``."""

    @staticmethod
    def linear(angle_rad: float) -> Analyzer:
        """An ideal linear polarizer.

        It passes the axis at ``angle_rad`` from detector x towards detector y.
        """

    @staticmethod
    def circular_right() -> Analyzer:
        """An ideal analyzer passing right circular light, ``S₃ < 0``."""

    @staticmethod
    def circular_left() -> Analyzer:
        """An ideal analyzer passing left circular light, ``S₃ > 0``."""

    @staticmethod
    def from_jones(
        matrix: abc.Sequence[abc.Sequence[complex]] | npt.NDArray[np.number],
    ) -> Analyzer:
        """Any passive operator on ``(E_x, E_y)``, as a 2×2 matrix.

        :class:`WaveguideError` if an entry is not finite or the operator amplifies
        some state.
        """

    @staticmethod
    def linear_set() -> list[Analyzer]:
        """The linear analyzers at 0°, 45°, 90° and 135°.

        This is the order :func:`recover_linear_stokes` reads.
        """

    @staticmethod
    def full_set() -> list[Analyzer]:
        """:meth:`linear_set`, then right and left circular.

        This is the order :func:`recover_stokes` reads.
        """

    def jones(self) -> npt.NDArray[np.complex128]:
        """The operator on ``(E_x, E_y)``, shape ``(2, 2)``."""

    def power(self, stokes: tuple[float, float, float, float]) -> float:
        """The power passed from light with these Stokes parameters.

        They are ``(s0, s1, s2, s3)`` in the detector plane.
        """

class ProjectingSensor:
    """A flat sensor that reads only the field lying in its own plane.

    A new one is the bare projection. Each ``with_…`` method returns a changed
    copy.
    """

    def __init__(self) -> None: ...
    def with_obliquity(self, obliquity: Obliquity) -> ProjectingSensor:
        """Sets the angular acceptance."""

    def with_response(self, response: SensorResponse) -> ProjectingSensor:
        """Sets the sensor's interface."""

    def with_analyzer(self, analyzer: Analyzer) -> ProjectingSensor:
        """Puts one analyzer in front of every cell."""

    def with_analyzer_mosaic(
        self, columns: int, analyzers: abc.Sequence[Analyzer]
    ) -> ProjectingSensor:
        """Repeats a tile of analyzers over the cells, as a polarimetric camera does.

        The tile is listed row by row, ``columns`` to a row, and starts at cell
        ``(0, 0)``.
        """

    def analyzer_at(self, ix: int, iy: int) -> Analyzer | None:
        """The analyzer in front of cell ``(ix, iy)``, if there is one."""

class SensorLedger:
    """Where the power sent to a sensor went."""

    @property
    def incident(self) -> float:
        """Power of the fields that arrived."""

    @property
    def response_loss(self) -> float:
        """Reflected or absorbed by the sensor's interface."""

    @property
    def projected_away(self) -> float:
        """Power of the axial field, which a flat sensor does not read."""

    @property
    def obliquity_loss(self) -> float:
        """Refused by the obliquity factor."""

    @property
    def analyzer_loss(self) -> float:
        """Blocked by the analyzers."""

    @property
    def outside(self) -> float:
        """Fell outside the map."""

    @property
    def recorded(self) -> float:
        """Read out by the cells."""

    @property
    def accounted(self) -> float:
        """The sum of every destination.

        It equals :attr:`incident` to round-off in a :class:`SensorMap`.
        """

class SensorCoordinates:
    """What the two axes of a sensor's cell grid measure.

    The arc length and the field angle need a surface of revolution. They draw a
    point at its azimuth around the detector's axis.
    """

    @staticmethod
    def projected() -> SensorCoordinates:
        """The detector's own ``(x, y)`` in mm, seen along its axis; the default."""

    @staticmethod
    def arc_length() -> SensorCoordinates:
        """The radius is the arc length in mm from the vertex along the surface."""

    @staticmethod
    def field_angle(from_z_mm: float) -> SensorCoordinates:
        """The radius is the angle in degrees between the vertex and the hit.

        It is seen from ``(0, 0, from_z_mm)`` of the detector's frame. The nodal
        point of an eye gives the visual angle. For light along the detector's
        ``+z`` a point in front of the detector is negative.
        """

    @property
    def kind(self) -> str:
        """``"projected"``, ``"arc_length"`` or ``"field_angle"``."""

    @property
    def from_z_mm(self) -> float | None:
        """The place a field angle is seen from, or ``None``."""

    def __eq__(self, other: object) -> bool: ...

def sensor_cell_areas_mm2(
    plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism,
    detector: int,
    grid: MapGrid,
    coordinates: SensorCoordinates | None = None,
) -> npt.NDArray[np.float64]:
    """The true area of every cell on the surface ``detector`` in mm², shape ``(ny, nx)``.

    Dividing a power map by these areas gives the irradiance of a curved surface. A
    cell past the edge of the surface counts only the part on it, and is zero
    outside. The clear window of the detector is not considered.
    """

class SensorMap:
    """A grid of sensor cells that adds up the ray hits of polarized traces.

    Every hit adds its power, so no two hits interfere. The detector may be curved
    (:meth:`Detector.with_curvature`): each hit is then read in the tangent plane
    there.
    """

    def __init__(
        self,
        detector: int,
        grid: MapGrid,
        sensor: ProjectingSensor | None = None,
        sub_bin: SubBin | None = None,
        coordinates: SensorCoordinates | None = None,
    ) -> None:
        """An empty map over ``grid`` on the scene surface ``detector``.

        Without a ``sensor`` it is the bare projection. ``sub_bin`` says how a hit
        is spread over the cells; the default is the nearest one. ``coordinates``
        says what the axes of the grid measure; the default is the detector's
        ``(x, y)``.
        """

    def accumulate(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism,
        batch: PolarizedWaveguideBatch,
        wavelength_nm: float | None = None,
    ) -> None:
        """Adds every hit of a polarized batch on the detector, without the GIL.

        A batch from a source grid knows the wavelength of each ray. For a batch
        traced from arrays, ``wavelength_nm`` has to be given. ``ValueError`` if it
        is missing, or given for a batch that has its own. The map is unchanged on
        an error.
        """

    @property
    def grid(self) -> MapGrid:
        """The cell grid."""

    @property
    def sensor(self) -> ProjectingSensor:
        """The sensor model."""

    @property
    def coordinates(self) -> SensorCoordinates:
        """What the axes of the grid measure."""

    def cell_areas_mm2(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism
    ) -> npt.NDArray[np.float64]:
        """The true area of every cell on the detector in mm², shape ``(ny, nx)``."""

    def irradiance_map(
        self, plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism
    ) -> npt.NDArray[np.float64]:
        """:meth:`signal_map` per true area of the surface, in power per mm².

        The shape is ``(ny, nx)``. A cell off the surface is zero.
        """

    def signal_map(self) -> npt.NDArray[np.float64]:
        """What each cell reads behind its analyzer, shape ``(ny, nx)``."""

    def stokes_map(self) -> npt.NDArray[np.float64]:
        """The Stokes parameters in front of the analyzers, shape ``(ny, nx, 4)``.

        The last axis is ``S₀, S₁, S₂, S₃`` in the detector's own ``(x, y)``. Only
        the field in the plane is in it, so at oblique incidence it is not the
        Stokes vector of the arriving wave.
        """

    def channel(self, analyzer: Analyzer) -> npt.NDArray[np.float64]:
        """What every cell would read behind ``analyzer`` instead of its own.

        The shape is ``(ny, nx)``.
        """

    @property
    def ledger(self) -> SensorLedger:
        """Where the power went."""

class CoherenceMode:
    """How a :class:`CoherenceDetector` sums the beams that reach one cell."""

    @staticmethod
    def incoherent() -> CoherenceMode:
        """Powers add, the default."""

    @staticmethod
    def coherent() -> CoherenceMode:
        """Fields with the same key add, with the phase of their optical paths."""

    @staticmethod
    def partially_coherent(spectral_width_nm: float) -> CoherenceMode:
        """As :meth:`coherent`, with the contrast of a Gaussian line.

        ``spectral_width_nm`` is its full width at half maximum.
        """

    def kind(self) -> str:
        """``"incoherent"``, ``"coherent"`` or ``"partially_coherent"``."""

    @property
    def spectral_width_nm(self) -> float | None:
        """The full width at half maximum of the line, nm, if there is one."""

class CoherenceLedger:
    """Where the power sent to a :class:`CoherenceDetector` with a sensor went."""

    @property
    def power(self) -> SensorLedger:
        """The same destinations as in a :class:`SensorMap`.

        Here their sum equals the incident power plus :attr:`interference`.
        """

    @property
    def interference(self) -> float:
        """Energy that interference added to all cells together.

        It is negative where interference is mostly destructive.
        """

    @property
    def accounted(self) -> float:
        """The sum of every destination less :attr:`interference`.

        It equals ``power.incident`` to round-off.
        """

class CoherenceDetector:
    """Detector cells that add up phase-resolved beams, with interference."""

    def __init__(
        self,
        detector: int,
        bins_x: int,
        bins_y: int,
        extent_x_mm: tuple[float, float],
        extent_y_mm: tuple[float, float],
        mode: CoherenceMode | None = None,
    ) -> None:
        """An empty detector on the scene surface ``detector``.

        The default mode is incoherent.
        """

    def with_sensor(self, sensor: ProjectingSensor) -> CoherenceDetector:
        """The same detector, read as a flat :class:`ProjectingSensor`.

        Each beam's field passes the sensor before the fields are summed. A new
        detector is returned. :class:`WaveguideError` after the first deposit.
        """

    def accumulate(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism,
        trace: PhasedBeamResult,
        source_point: int,
        polarization_state: int,
    ) -> None:
        """Adds one phase-resolved trace, without the GIL.

        The key of a trace is its wavelength, ``source_point`` and
        ``polarization_state``. Beams interfere only if their keys are equal; other
        beams add their powers. Keys may be used in any order. The coherent modes
        keep the beams for later calls with the same key.

        :class:`WaveguideError` if the key belongs to a completed group. The
        detector is unchanged on an error.
        """

    def accumulate_complete_group(
        self,
        plate: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism,
        traces: abc.Iterable[PhasedBeamResult],
        source_point: int,
        polarization_state: int,
    ) -> None:
        """Adds one source point and polarization state, and keeps no beams.

        ``traces`` is any iterable, a generator included. It is consumed completely
        **before** the deposit starts, so all traces of the group are in memory at
        once. If it raises, the detector is unchanged. The GIL is released for the
        deposit.

        The map gains what one :meth:`accumulate` call per trace would add.
        Wavelengths may be mixed. Each key is closed afterwards: using it again is
        a :class:`WaveguideError`, because the interference with the dropped beams
        would be missing. An empty group does nothing.
        """

    @property
    def mode(self) -> CoherenceMode:
        """The summation mode."""

    @property
    def sensor(self) -> ProjectingSensor | None:
        """The sensor model, if one was set."""

    @property
    def detector(self) -> int:
        """The scene surface of the detector."""

    @property
    def bins(self) -> tuple[int, int]:
        """The number of cells along x and y."""

    @property
    def extent_x_mm(self) -> tuple[float, float]:
        """The extent along the detector's x, mm."""

    @property
    def extent_y_mm(self) -> tuple[float, float]:
        """The extent along the detector's y, mm."""

    @property
    def kept_beams(self) -> int:
        """The number of beams kept for later calls with their keys."""

    @property
    def kept_bytes(self) -> int:
        """The bytes held by the kept beams, their polygons included."""

    def energy_map(self) -> npt.NDArray[np.float64]:
        """The energy in each cell, shape ``(bins_y, bins_x)``.

        With a sensor it is the exposure in front of the analyzers.
        """

    def stokes_map(self) -> npt.NDArray[np.float64]:
        """The Stokes parameters of each cell, shape ``(bins_y, bins_x, 4)``.

        The last axis is ``S₀, S₁, S₂, S₃``. With a sensor they are in front of the
        analyzers, in the detector's own ``(x, y)``.
        """

    def signal_map(self) -> npt.NDArray[np.float64]:
        """What each cell reads behind its own analyzer, shape ``(bins_y, bins_x)``.

        Without a sensor or an analyzer it is :meth:`energy_map`.
        """

    def channel(self, analyzer: Analyzer) -> npt.NDArray[np.float64]:
        """What every cell would read behind ``analyzer`` instead of its own.

        The shape is ``(bins_y, bins_x)``. The analyzer is fixed in the axes of
        :meth:`stokes_map`.
        """

    @property
    def total_energy(self) -> float:
        """The sum of :meth:`energy_map`."""

    @property
    def ledger(self) -> CoherenceLedger | None:
        """Where the power went, or ``None`` without a sensor."""

def recover_linear_stokes(readings: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """``S₀, S₁, S₂`` from the readings behind :meth:`Analyzer.linear_set`.

    ``readings`` has shape ``(..., 4)`` and the result ``(..., 3)``.
    """

def recover_stokes(readings: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """``S₀, S₁, S₂, S₃`` from the readings behind :meth:`Analyzer.full_set`.

    ``readings`` has shape ``(..., 6)`` and the result ``(..., 4)``.
    """

def gaussian_coherence_length_mm(wavelength_nm: float, spectral_width_nm: float) -> float:
    """The coherence length of a Gaussian line, mm.

    At this path difference the fringe contrast has fallen to ``exp(-1/2)``.
    ``spectral_width_nm`` is the full width at half maximum. A zero width gives
    infinity.
    """

def gaussian_coherence_weight(
    path_difference_mm: float, wavelength_nm: float, spectral_width_nm: float
) -> float:
    """The fringe contrast a Gaussian line leaves at a path difference, from 0 to 1."""

# --------------------------------------------- prism coatings and prism pupils

class MetalMirror:
    """An opaque, unprotected metal mirror over 400–700 nm.

    Light reflects at the interface between its own medium and the metal. What
    enters the metal is absorbed. A protective layer or a thin film needs a
    :class:`LayerStack`.

    In a trace, a wavelength outside the band uses the nearest edge of it.
    """

    @staticmethod
    def silver() -> MetalMirror:
        """Silver, from the Johnson and Christy constants."""

    @staticmethod
    def aluminum() -> MetalMirror:
        """Aluminum, from the Rakić constants."""

    def kind(self) -> str:
        """``"silver"`` or ``"aluminum"``."""

    def index(self, wavelength_nm: float) -> complex | None:
        """The index ``n + ik``, or ``None`` outside 400–700 nm."""

    def sample(
        self, cos_theta: float, wavelength_nm: float, n_incident: float = 1.0
    ) -> CoatingSample:
        """The power coefficients for light in a medium of index ``n_incident``.

        Both transmittances are 0. Raises :class:`CoatingError` outside 400–700 nm.
        """

class PhaseLayer:
    """One film of a phase design: its material and its thickness bounds."""

    def __init__(self, material: str, min_nm: float, max_nm: float) -> None:
        """Equal bounds fix the thickness."""

    @property
    def material(self) -> str:
        """The name in the :class:`MaterialRegistry`."""

    @property
    def min_nm(self) -> float:
        """The smallest thickness, nm."""

    @property
    def max_nm(self) -> float:
        """The largest thickness, nm."""

class PhaseCoatingDesign:
    """The best stack a phase design found, with its worst values on the grid."""

    @property
    def stack(self) -> LayerStack:
        """The films, in the order they were given. It is a copy."""

    @property
    def max_retardance_rad(self) -> float:
        """The largest absolute s–p phase difference on the grid, rad."""

    @property
    def min_reflectance(self) -> float:
        """The smallest power reflectance on the grid, over s and p."""

def optimize_phase_coating(
    layers: abc.Sequence[PhaseLayer],
    registry: MaterialRegistry,
    *,
    wavelengths_nm: abc.Sequence[float] | npt.NDArray[np.float64],
    incidence_cosines: abc.Sequence[float] | npt.NDArray[np.float64],
    incident: Material,
    exit: Material,
    reflectance_floor: float,
) -> PhaseCoatingDesign:
    """Searches film thicknesses for a reflection with little s–p phase difference.

    ``layers`` run from the incident medium to the exit medium. Every cosine is
    used at every wavelength, and the wavelengths must increase. The search first
    tries to reach ``reflectance_floor`` in both polarizations, then lowers the
    retardance. It is deterministic, it holds only on the grid, and it does not
    prove a global optimum.

    A missed floor is not an error: compare ``min_reflectance`` with it. Layers
    that all have equal bounds are evaluated without a search, which measures a
    finished stack on another grid.

    The GIL is released during the search. Raises :class:`CoatingError` for an
    unknown material, bad bounds or a bad grid.
    """

class RoofCoating:
    """What the two roof faces of a prism carry."""

    @staticmethod
    def bare() -> RoofCoating:
        """Polished glass with its ordinary Fresnel phases, the default."""

    @staticmethod
    def ideal_phase_corrected() -> RoofCoating:
        """A lossless reference that gives s and p the same phase."""

    @staticmethod
    def stack(
        coating: Coating | CoatingLut | MetalMirror, side: CoatingSide | None = None
    ) -> RoofCoating:
        """A coating on the glass. Light it transmits leaves the prism.

        The stack is listed from the glass unless ``side`` says otherwise.
        """

    @staticmethod
    def mirror(
        coating: Coating | CoatingLut | MetalMirror, side: CoatingSide | None = None
    ) -> RoofCoating:
        """An opaque reflector. What it does not reflect is absorbed.

        The stack is listed from the glass unless ``side`` says otherwise.
        """

    def kind(self) -> str:
        """``"bare"``, ``"ideal_phase_corrected"``, ``"stack"`` or ``"mirror"``."""

class RoofPrismBuilder:
    """Builds a :class:`RoofPrism` from a section, with coatings on its reflectors.

    Each method returns a changed copy.
    """

    def __init__(self, prism_material: Material, ambient: Material, section: PrismSection) -> None:
        """A solid 20 mm long with polished faces, absorbing ends and no roof yet."""

    @staticmethod
    def pentaprism(prism_material: Material, ambient: Material, face_mm: float) -> RoofPrismBuilder:
        """The standard roof pentaprism, with every role named.

        Its first reflector is roofed and its second is an ideal mirror.
        """

    def roof(self, face: int, ridge_angle_deg: float = 90.0) -> RoofPrismBuilder:
        """Roofs one side face of the section."""

    def length_mm(self, length_mm: float) -> RoofPrismBuilder:
        """The extrusion length along z, mm."""

    def face(self, index: int, behaviour: WallBehaviour) -> RoofPrismBuilder:
        """The behaviour of one side face. The roofed face's is that of both halves."""

    def roof_coating(self, coating: RoofCoating) -> RoofPrismBuilder:
        """The treatment of both roof halves. Call :meth:`roof` first."""

    def reflector_coating(
        self, coating: Coating | CoatingLut | MetalMirror, side: CoatingSide | None = None
    ) -> RoofPrismBuilder:
        """An opaque coating on the flat reflector of a roof pentaprism.

        The stack is listed from the glass unless ``side`` says otherwise. Raises
        ``ValueError`` if no face has the role ``"reflecting"``.
        """

    def ends(self, behaviour: WallBehaviour) -> RoofPrismBuilder:
        """The behaviour of both ends; absorbing by default."""

    def named(self, name: str) -> RoofPrismBuilder:
        """The name prefix of the built surfaces."""

    def role(self, index: int, role: str) -> RoofPrismBuilder:
        """Names the role of one side face, for :meth:`RoofPrism.surface`."""

    def build(self) -> RoofPrism:
        """Builds the prism. Raises ``ValueError`` without a roof."""

def amici_roof_with_coating(leg_mm: float, length_mm: float, coating: RoofCoating) -> RoofPrism:
    """:func:`amici_roof` with a treatment on both roof halves.

    The glass is N-BK7 at the d line, without dispersion.
    :class:`RoofPrismBuilder` takes another one.
    """

class RidgeMask:
    """The strip of the pupil that a roof's ridge blocks."""

    def __init__(
        self,
        ridge: tuple[tuple[float, float, float], tuple[float, float, float]],
        width_mm: float,
    ) -> None:
        """A strip along two points, as :attr:`RoofPrism.ridge` gives them.

        ``width_mm`` is the full blocked width in the launch plane. Zero blocks
        nothing.
        """

    @property
    def ridge(self) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
        """The two points on the ridge, mm."""

    @property
    def width_mm(self) -> float:
        """The full blocked width, mm."""

class PrismPupilSpec:
    """How to sample a collimated pupil through a prism."""

    def __init__(
        self,
        *,
        launch_origin_mm: tuple[float, float, float],
        launch_tilts_deg: tuple[float, float, float],
        size: int,
        diameter_mm: float,
        aperture: Aperture,
        wavelength_nm: float,
        detector: int,
        routes: abc.Sequence[abc.Sequence[int]],
        output_axes: tuple[tuple[float, float, float], tuple[float, float, float]],
        bandwidth: tuple[float, float],
        ridge: RidgeMask | None = None,
        field: Field | None = None,
        n_image: float = 1.0,
    ) -> None:
        """A grid of ``size × size`` rays in the launch plane.

        The tilts turn the launch plane about the global x, y and z, as in
        :class:`Detector`. The rays run along its local ``+z``. Grid columns run
        along its local x and rows along its local y.

        :param diameter_mm: first to last sample centre.
        :param aperture: the clear shape, in launch-plane coordinates.
        :param detector: an absorbing detector normal to the exit beam.
        :param routes: the allowed paths, each the surface ids in order before the
            detector. A roof has two, one per order of its halves. Other light,
            such as a ghost, is left out.
        :param output_axes: two unit vectors in the detector plane, the axes of the
            Jones vectors on the exit side.
        :param bandwidth: the span of direction cosines behind the imaging optics,
            along the grid's x and y.
        :param ridge: the strip the ridge blocks, if any.
        :param field: a label for the results, the axis by default.
        :param n_image: the index on the image side.
        """

    def with_wavelength_nm(self, wavelength_nm: float) -> PrismPupilSpec:
        """The same sampling at another wavelength."""

    def with_ridge(self, ridge: RidgeMask | None) -> PrismPupilSpec:
        """The same sampling with another ridge strip, or with none."""

    @property
    def size(self) -> int:
        """Samples on each side of the grid."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength, nm."""

    @property
    def ridge(self) -> RidgeMask | None:
        """The ridge strip, if there is one."""

class PrismPupil:
    """What a prism does to each sample of a collimated pupil.

    Every array starts with the axes ``(row, column)`` of the launch grid: rows
    along the launch plane's local y, columns along its local x.
    """

    @property
    def size(self) -> int:
        """Samples on each side of the grid."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength, nm."""

    def transmits(self) -> npt.NDArray[np.bool_]:
        """Where light arrives, shape ``(size, size)``."""

    def jones(self) -> npt.NDArray[np.complex128]:
        """The Jones matrix of each sample, shape ``(size, size, 2, 2)``.

        It takes the launch plane's ``(E_x, E_y)`` to the components along the two
        output axes. The path phase and the ridge are not in it. It is zero where
        no light arrives.
        """

    def opd_mm(self) -> npt.NDArray[np.float64]:
        """The optical path less that of the first transmitted sample, mm.

        The shape is ``(size, size)``. It is NaN where no light arrives.
        """

    def ridge_amplitude(self) -> npt.NDArray[np.float64]:
        """The part of each cell the ridge leaves open, used as an amplitude.

        The shape is ``(size, size)``. It is zero where no light arrives.
        """

    def for_polarization(self, jones: tuple[complex, complex]) -> JonesPupil:
        """The pupil field for a launch polarization ``(E_x, E_y)``.

        The components are along the launch plane's own axes. A sample is
        ``jones() @ E * ridge_amplitude() * exp(-2j*pi*opd_mm()/wavelength)``.
        Raises :class:`SeqError` if no light is left.
        """

def trace_prism_pupil(
    scene: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism, spec: PrismPupilSpec
) -> PrismPupil:
    """Traces a collimated pupil through a prism, with both input polarizations.

    The GIL is released during the trace. Raises ``ValueError`` for a bad grid,
    detector, route, ridge or output axis, for an ambiguous path, and when nothing
    arrives.
    """

class JonesPupil:
    """A polarized pupil: two field components per sample.

    :meth:`DiffractionPsf.from_jones_pupil` and :meth:`Mtf.diffraction_jones` read it.
    """

    def __init__(
        self,
        fields: npt.ArrayLike,
        wavelength_nm: float,
        bandwidth: tuple[float, float],
        *,
        field: Field | None = None,
        n_image: float = 1.0,
    ) -> None:
        """``fields`` is complex with the shape ``(size, size, 2)``.

        Rows run along pupil y and columns along pupil x. The last axis holds the
        two components, in one basis for all samples. ``bandwidth`` is the span of
        direction cosines on the image side, along x and along y. Raises
        ``ValueError`` for another shape and :class:`SeqError` for a dark pupil or
        a value that is not usable.
        """

    @property
    def size(self) -> int:
        """Samples on each side of the grid."""

    @property
    def wavelength_nm(self) -> float:
        """The vacuum wavelength, nm."""

# ------------------------------------------------------------------- import

class ImportWarning:
    """One approximation the conversion had to make."""

    @property
    def surface(self) -> int | None:
        """The file's own surface number, when the finding is about one."""

    @property
    def line(self) -> int | None:
        """The 1-based line, when the finding is about one."""

    @property
    def kind(self) -> str:
        """The finding's kind, as the engine names it."""

    @property
    def detail(self) -> str:
        """What was approximated, in words."""

class ImportReport:
    """Everything the conversion had to approximate."""

    def warnings(self) -> list[ImportWarning]:
        """Every finding, in file order."""

    def __len__(self) -> int: ...
    def is_empty(self) -> bool:
        """Whether the file was imported with nothing approximated."""

    def about(self, surface: int) -> list[ImportWarning]:
        """The findings about one surface."""

class ImportedSystem:
    """A design file, imported: the system, its fields, its wavelengths and the
    report."""

    @property
    def system(self) -> System: ...
    @property
    def fields(self) -> FieldGroup: ...
    @property
    def report(self) -> ImportReport: ...
    @property
    def wavelengths_nm(self) -> npt.NDArray[np.float64]: ...
    @property
    def primary_wavelength_index(self) -> int: ...
    @property
    def primary_wavelength_nm(self) -> float | None: ...
    @property
    def name(self) -> str: ...
    @property
    def entrance_pupil_diameter_mm(self) -> float | None: ...
    @property
    def f_number(self) -> float | None: ...
    @property
    def stop_index(self) -> int | None: ...

def load_zmx(path: str, catalogue: MaterialLibrary | None = None) -> ImportedSystem:
    """Reads a ``.zmx`` file and converts it to a sequential system."""

def load_zmx_text(text: str, catalogue: MaterialLibrary | None = None) -> ImportedSystem:
    """Converts the text of a ``.zmx`` file to a sequential system."""


class ColourWhite:
    """Reference white specification for per-cell ``Δu′v′`` and ``ΔE₀₀`` maps."""

    @staticmethod
    def map_mean() -> ColourWhite:
        """Mean XYZ of all included (non-dark) cells of the map."""

    @staticmethod
    def d65(observer: str = "1931_2deg") -> ColourWhite:
        """CIE standard illuminant D65 source white under ``observer``."""

    @staticmethod
    def source_xyz(xyz: tuple[float, float, float]) -> ColourWhite:
        """Source white XYZ (rescaled to the map's mean included Y for ``ΔE₀₀``)."""

    @staticmethod
    def explicit_xyz(xyz: tuple[float, float, float]) -> ColourWhite:
        """Explicit CIE XYZ white point in the map's own units."""

    @staticmethod
    def explicit_uv_prime(u_prime: float, v_prime: float) -> ColourWhite:
        """Explicit CIE 1976 ``(u′, v′)`` chromaticity coordinates."""

    @staticmethod
    def from_wavelength_domain(
        domain: WavelengthDomain, observer: str = "1931_2deg"
    ) -> ColourWhite:
        """Source white computed directly from a :class:`WavelengthDomain`."""


class PhotometricCalibration:
    """Photometric calibration converting traced flux to ``lux`` or ``cd/m²``."""

    def __init__(
        self,
        source_flux_w: float,
        cell_area_mm2: float | None = None,
        solid_angle_sr: float | None = None,
    ) -> None: ...

    @property
    def source_flux_w(self) -> float: ...
    @property
    def cell_area_mm2(self) -> float | None: ...
    @property
    def solid_angle_sr(self) -> float | None: ...


class ColourEstimator:
    """Spatial estimator used to reconstruct per-cell CIE XYZ from hero hits."""

    @staticmethod
    def binned(sub_bin: SubBin | None = None) -> ColourEstimator:
        """Histogram or cloud-in-cell binning (default ``SubBin.nearest()``)."""

    @staticmethod
    def adaptive_kde(kde: AdaptiveKde | None = None) -> ColourEstimator:
        """Shared-bandwidth L5 adaptive KDE across ``[X, Y, Z]``."""


class ColourReportConfig:
    """Configuration for building a :class:`ColourMap` from hero results."""

    def __init__(
        self,
        observer: str = "1931_2deg",
        white: ColourWhite | None = None,
        relative_luminance_threshold: float = 1e-6,
        jnd_delta_uv_prime: float = 0.004,
        jnd_delta_e2000: float = 1.0,
        calibration: PhotometricCalibration | None = None,
        estimator: ColourEstimator | None = None,
    ) -> None: ...

    def with_observer(self, observer: str) -> ColourReportConfig: ...
    def with_white(self, white: ColourWhite) -> ColourReportConfig: ...
    def with_calibration(
        self, calibration: PhotometricCalibration
    ) -> ColourReportConfig: ...
    def with_estimator(self, estimator: ColourEstimator) -> ColourReportConfig: ...


class ConfidenceInterval:
    """Point estimate with standard error and two-sided Student-t 95 % CI."""

    @property
    def value(self) -> float: ...
    @property
    def se(self) -> float: ...
    @property
    def half_width_95(self) -> float: ...
    @property
    def lower_95(self) -> float: ...
    @property
    def upper_95(self) -> float: ...


class ColourSummary:
    """Display-metrology colour-uniformity and luminance summary over included cells."""

    @property
    def reference_xyz(self) -> tuple[float, float, float]: ...
    @property
    def reference_xy(self) -> tuple[float, float]: ...
    @property
    def reference_uv_prime(self) -> tuple[float, float]: ...
    @property
    def max_delta_uv_prime(self) -> float: ...
    @property
    def mean_delta_uv_prime(self) -> float: ...
    @property
    def p95_delta_uv_prime(self) -> float: ...
    @property
    def fraction_under_jnd_uv_prime(self) -> float: ...
    @property
    def max_delta_e2000(self) -> float: ...
    @property
    def mean_delta_e2000(self) -> float: ...
    @property
    def p95_delta_e2000(self) -> float: ...
    @property
    def fraction_under_jnd_e2000(self) -> float: ...
    @property
    def min_luminance(self) -> float: ...
    @property
    def max_luminance(self) -> float: ...
    @property
    def mean_luminance(self) -> float: ...
    @property
    def luminance_min_over_max(self) -> float: ...
    @property
    def luminance_unit(self) -> str: ...
    @property
    def included_cells(self) -> int: ...
    @property
    def excluded_cells(self) -> int: ...
    @property
    def total_cells(self) -> int: ...
    @property
    def jnd_delta_uv_prime(self) -> float: ...
    @property
    def jnd_delta_e2000(self) -> float: ...


class ColourSummaryUncertainty:
    """95 % confidence intervals on every :class:`ColourSummary` metric."""

    @property
    def batches(self) -> int: ...
    @property
    def t_critical_95(self) -> float: ...
    @property
    def max_delta_uv_prime(self) -> ConfidenceInterval: ...
    @property
    def mean_delta_uv_prime(self) -> ConfidenceInterval: ...
    @property
    def p95_delta_uv_prime(self) -> ConfidenceInterval: ...
    @property
    def fraction_under_jnd_uv_prime(self) -> ConfidenceInterval: ...
    @property
    def max_delta_e2000(self) -> ConfidenceInterval: ...
    @property
    def mean_delta_e2000(self) -> ConfidenceInterval: ...
    @property
    def p95_delta_e2000(self) -> ConfidenceInterval: ...
    @property
    def fraction_under_jnd_e2000(self) -> ConfidenceInterval: ...
    @property
    def min_luminance(self) -> ConfidenceInterval: ...
    @property
    def max_luminance(self) -> ConfidenceInterval: ...
    @property
    def mean_luminance(self) -> ConfidenceInterval: ...
    @property
    def luminance_min_over_max(self) -> ConfidenceInterval: ...


class ColourMap:
    """Complete per-cell eyebox colour-uniformity and photometry report."""

    @property
    def nx(self) -> int: ...
    @property
    def ny(self) -> int: ...
    @property
    def extent(self) -> tuple[float, float, float, float]: ...
    @property
    def observer(self) -> str: ...
    def xyz(self) -> npt.NDArray[np.float64]: ...
    def xy(self) -> npt.NDArray[np.float64]: ...
    def uv_prime(self) -> npt.NDArray[np.float64]: ...
    def cct_k(self) -> npt.NDArray[np.float64]: ...
    def cct_valid(self) -> npt.NDArray[np.bool_]: ...
    def delta_uv_prime(self) -> npt.NDArray[np.float64]: ...
    def delta_e2000(self) -> npt.NDArray[np.float64]: ...
    def luminance(self) -> npt.NDArray[np.float64]: ...
    def excluded(self) -> npt.NDArray[np.bool_]: ...
    def display_rgb(self) -> npt.NDArray[np.float64]: ...
    @property
    def batches(self) -> int | None: ...
    @property
    def t_critical_95(self) -> float | None: ...
    def xyz_se(self) -> npt.NDArray[np.float64] | None: ...
    def u_prime_se(self) -> npt.NDArray[np.float64] | None: ...
    def v_prime_se(self) -> npt.NDArray[np.float64] | None: ...
    def delta_e2000_se(self) -> npt.NDArray[np.float64] | None: ...
    def luminance_se(self) -> npt.NDArray[np.float64] | None: ...
    @property
    def summary(self) -> ColourSummary: ...
    @property
    def summary_uncertainty(self) -> ColourSummaryUncertainty | None: ...
    @property
    def in_grid_xyz(self) -> tuple[float, float, float]: ...
    @property
    def outside_xyz(self) -> tuple[float, float, float]: ...
    @property
    def delivered_xyz(self) -> tuple[float, float, float]: ...
    @property
    def in_grid_energy(self) -> float: ...
    @property
    def outside_energy(self) -> float: ...
    @property
    def delivered_energy(self) -> float: ...
    @property
    def warnings(self) -> list[str]: ...
    def delta_e2000_against(
        self, reference: ColourMap
    ) -> npt.NDArray[np.float64]: ...

# =============================================================================
# M1c: trace once, re-weight without retracing (scalar and polarized)
# =============================================================================

class BeamConfig:
    """Configuration for :class:`BeamTracer`.

    With ``bulk_absorption`` the media absorb along the path, as
    :meth:`TraceConfig.with_bulk_absorption` does for rays. The loss is booked as
    absorbed, and the re-weighting tables of the tracer include it."""
    def __init__(
        self,
        energy_cutoff: float = 1e-12,
        max_depth: int = 64,
        max_interactions: int = 1_000_000,
        eyebox: int | None = None,
        merge: str = "auto_geometry",
        polarized: bool = False,
        use_slab_fast_path: bool = True,
        bulk_absorption: bool = False,
    ) -> None: ...
    @property
    def energy_cutoff(self) -> float: ...
    @property
    def max_depth(self) -> int: ...
    @property
    def polarized(self) -> bool: ...
    @property
    def bulk_absorption(self) -> bool:
        """Whether the media absorb along the path."""

class BeamLaunch:
    """Plane-wave launch polygon for :class:`BeamTracer`."""
    def __init__(
        self,
        polygon: list[tuple[float, float, float]],
        direction: tuple[float, float, float],
        wavelength_nm: float,
        power: float = 1.0,
    ) -> None: ...
    def with_jones(
        self, ex_re: float, ex_im: float, ey_re: float, ey_im: float
    ) -> BeamLaunch: ...
    def with_field(self, field: tuple[complex, complex, complex]) -> BeamLaunch:
        """A copy with a launch field ``(E_x, E_y, E_z)`` in world axes.

        The power becomes the squared length of the field. Unlike
        :meth:`with_jones` this needs no knowledge of the first surface, so it is
        the way to give several launches a known relative phase.
        """


class BeamResult:
    """Result of a full M1 polygon beam trace."""
    @property
    def input(self) -> float: ...
    @property
    def delivered(self) -> float: ...
    @property
    def absorbed(self) -> float: ...
    @property
    def edge(self) -> float: ...
    @property
    def cutoff(self) -> float: ...
    @property
    def escaped(self) -> float: ...
    def cell_map(
        self,
        extent_x: tuple[float, float],
        extent_y: tuple[float, float],
        nx: int,
        ny: int,
    ) -> npt.NDArray[np.float64]: ...
    def stokes_cell_map(
        self,
        extent_x: tuple[float, float],
        extent_y: tuple[float, float],
        nx: int,
        ny: int,
    ) -> npt.NDArray[np.float64]: ...

class ScalarDesign:
    """Scalar efficiencies. Each weight applies to all angles and sides of its event."""
    def __init__(self) -> None: ...
    def set(
        self,
        surface: int,
        kind: str,
        weight: float,
        region: int | None = None,
        order: int | None = None,
        side: str | None = None,
    ) -> None: ...
    def __len__(self) -> int: ...

class CoatingDesign:
    """Per-region coating design: :class:`Coating`, :class:`CoatingLut` or :class:`MetalMirror`."""
    def __init__(self) -> None: ...
    def set(
        self,
        surface: int,
        coating: Coating | CoatingLut | MetalMirror,
        region: int | None = None,
    ) -> None: ...
    def set_ideal(
        self,
        surface: int,
        reflectance: float,
        transmittance: float | None = None,
        region: int | None = None,
    ) -> None: ...
    def __len__(self) -> int: ...

class SourcePolarization:
    """Source polarization state for polarized re-weighting."""
    @staticmethod
    def linear_s() -> SourcePolarization: ...
    @staticmethod
    def linear_p() -> SourcePolarization: ...
    @staticmethod
    def linear_45() -> SourcePolarization: ...
    @staticmethod
    def linear_135() -> SourcePolarization: ...
    @staticmethod
    def circular_right() -> SourcePolarization: ...
    @staticmethod
    def circular_left() -> SourcePolarization: ...
    @staticmethod
    def unpolarized() -> SourcePolarization: ...
    @staticmethod
    def jones(
        ex_re: float, ex_im: float, ey_re: float, ey_im: float
    ) -> SourcePolarization: ...
    @staticmethod
    def stokes(s0: float, s1: float, s2: float, s3: float) -> SourcePolarization: ...
    @staticmethod
    def partially_polarized(
        dop: float, ex_re: float, ex_im: float, ey_re: float, ey_im: float
    ) -> SourcePolarization: ...

class ScalarReweightResult:
    """Eyebox map and metrics from scalar monomial re-weighting."""
    @property
    def cell_map(self) -> npt.NDArray[np.float64]: ...
    @property
    def delivered(self) -> float: ...
    @property
    def efficiency(self) -> float: ...
    @property
    def min_over_max(self) -> float: ...
    @property
    def nine_point(self) -> float: ...
    @property
    def cv(self) -> float: ...
    @property
    def nx(self) -> int: ...
    @property
    def ny(self) -> int: ...

class ScalarReweightTable:
    """Trace-once merged monomial table for fast scalar re-weighting."""
    def evaluate(self, design: ScalarDesign) -> ScalarReweightResult: ...
    @property
    def raw_detector_beams(self) -> int: ...
    @property
    def unique_monomials(self) -> int: ...
    @property
    def unique_events(self) -> int: ...
    @property
    def total_cell_entries(self) -> int: ...

class PolarizedReweightResult:
    """Stokes, power, and degree-of-polarization maps from polarized re-weighting."""
    @property
    def stokes_map(self) -> npt.NDArray[np.float64]: ...
    @property
    def power_map(self) -> npt.NDArray[np.float64]: ...
    @property
    def dop_map(self) -> npt.NDArray[np.float64]: ...
    @property
    def total_stokes(self) -> tuple[float, float, float, float]: ...
    @property
    def delivered(self) -> float: ...
    @property
    def efficiency(self) -> float: ...
    @property
    def culled_power_bound(self) -> float: ...
    @property
    def min_over_max(self) -> float: ...
    @property
    def nine_point(self) -> float: ...
    @property
    def cv(self) -> float: ...
    @property
    def nx(self) -> int: ...
    @property
    def ny(self) -> int: ...

class SpectralReweightResult:
    """Spectral CIE XYZ, power, Δu′v′, and chroma-only ΔE₀₀ maps from polarized re-weighting."""
    @property
    def xyz_map(self) -> npt.NDArray[np.float64]: ...
    @property
    def power_map(self) -> npt.NDArray[np.float64]: ...
    @property
    def chroma_delta_e2000(self) -> npt.NDArray[np.float64]: ...
    @property
    def total_xyz(self) -> tuple[float, float, float]: ...
    @property
    def delivered(self) -> float: ...
    @property
    def efficiency(self) -> float: ...
    @property
    def culled_power_bound(self) -> float: ...
    @property
    def min_over_max(self) -> float: ...
    @property
    def nine_point(self) -> float: ...
    @property
    def cv(self) -> float: ...
    @property
    def max_chroma_delta_e2000(self) -> float: ...
    @property
    def mean_chroma_delta_e2000(self) -> float: ...
    @property
    def max_delta_uv_prime(self) -> float: ...
    @property
    def mean_delta_uv_prime(self) -> float: ...
    @property
    def traced_per_wavelength(self) -> bool: ...

class PolarizedReweightTable:
    """Trace-once prefix-deduplicated Jones/Stokes re-weighting handle."""
    def evaluate(
        self,
        design: CoatingDesign,
        source_polarization: SourcePolarization,
        wavelength_nm: float | None = None,
    ) -> PolarizedReweightResult: ...
    def evaluate_spectral(
        self,
        design: CoatingDesign,
        source_polarization: SourcePolarization,
        wavelengths: list[tuple[float, float]],
        observer: str = "1931_2deg",
        colour_config: ColourReportConfig | None = None,
    ) -> SpectralReweightResult: ...
    @property
    def raw_detector_beams(self) -> int: ...
    @property
    def total_path_events(self) -> int: ...
    @property
    def tree_nodes(self) -> int: ...
    @property
    def unique_leaves(self) -> int: ...
    @property
    def cut_leaves(self) -> int: ...
    @property
    def unique_queries(self) -> int: ...
    @property
    def is_dispersive(self) -> bool: ...
    @property
    def base_wavelength_nm(self) -> float: ...

class SpectralPolarizedReweightTable:
    """Spectral polarized re-weighting handle (traces once if non-dispersive, per-λ if dispersive)."""
    def evaluate(
        self,
        design: CoatingDesign,
        source_polarization: SourcePolarization,
        observer: str = "1931_2deg",
        colour_config: ColourReportConfig | None = None,
    ) -> SpectralReweightResult: ...
    @property
    def traced_per_wavelength(self) -> bool: ...

class BeamTracer:
    """Exact polygon beam tracer and M1c trace-once handle builder."""
    def __init__(self, config: BeamConfig | None = None) -> None: ...
    def trace_field(
        self,
        scene: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        launch: BeamLaunch,
    ) -> BeamResult: ...
    def trace_field_with_phase(
        self,
        scene: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism,
        launch: BeamLaunch,
    ) -> PhasedBeamResult:
        """Traces one polarized plane wave and keeps each footprint's optical path.

        The tracer needs ``BeamConfig(merge="none", polarized=True)``, and the
        launch a polarization. Paths count from the wavefront through the first
        launch vertex. Trace each source point, wavelength and independent
        polarization state on its own.
        """

    def trace_scalar_reweight(
        self,
        scene: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        launch: BeamLaunch,
        extent_x: tuple[float, float],
        extent_y: tuple[float, float],
        nx: int,
        ny: int,
    ) -> ScalarReweightTable: ...
    def trace_polarized_reweight(
        self,
        scene: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        launch: BeamLaunch,
        extent_x: tuple[float, float],
        extent_y: tuple[float, float],
        nx: int,
        ny: int,
    ) -> PolarizedReweightTable: ...
    def trace_polarized_reweight_spectral(
        self,
        scene: Plate | Cascade | FacetArray | Prism | Pentaprism | RoofPrism | Assembly | Polyhedron,
        launch: BeamLaunch,
        wavelengths: list[tuple[float, float]],
        extent_x: tuple[float, float],
        extent_y: tuple[float, float],
        nx: int,
        ny: int,
    ) -> SpectralPolarizedReweightTable: ...

# F6 group 4: ghost analysis.

class GhostOptions:
    """What the real-ray pass of a ghost analysis traces and flags.

    The paraxial screen is on axis. ``field``, ``polarization`` and
    ``beam_radius_mm`` affect only the traced rays, not the screen's ranking.

    ``polarization`` is a pair ``(E_x, E_y)`` of any length. ``E_x`` is along the
    lens's x axis made perpendicular to the ray, and ``E_y`` is along y on the
    axis. Without it every surface acts with the mean of its s and p powers. For
    unpolarized light at steep angles, average the powers of two runs with
    orthogonal states.

    ``beam_radius_mm`` lights the lens beyond the entrance pupil. The stop blocks
    that light on the direct path, but a ghost can bring it through. Give every
    lens its clear aperture then. Powers stay fractions of the power that enters
    the pupil.

    ``fourth_order_top_k`` adds ghosts that reflect four times, which matter where
    surfaces reflect strongly. All are screened. That many are traced by score
    and, with ``trace_internal_foci``, as many again by ``internal_peak``.

    The last three are for :class:`GhostRouteAnalysis` only. ``unlisted_orders``
    follows every grating order up to that one, besides those the grating lists.
    ``wrong_order_reflections`` also combines wrong orders with reflections.
    ``extra_mirror_passes`` lets light run that many more times than the main path
    over the same gap between two mirrors.
    """

    def __init__(
        self,
        top_k: int | None = None,
        trace_internal_foci: bool | None = None,
        field: Field | None = None,
        pupil_radius_mm: float | None = None,
        rings: int | None = None,
        grid: int | None = None,
        surface_concentration_limit: float | None = None,
        polarization: tuple[complex, complex] | None = None,
        beam_radius_mm: float | None = None,
        fourth_order_top_k: int | None = None,
        unlisted_orders: int | None = None,
        wrong_order_reflections: bool | None = None,
        extra_mirror_passes: int | None = None,
    ) -> None: ...
    @property
    def top_k(self) -> int:
        """How many of the best-ranked second-order ghosts to trace."""

    @property
    def fourth_order_top_k(self) -> int:
        """How many fourth-order ghosts to trace; ``0`` leaves them out."""

    @property
    def trace_internal_foci(self) -> bool:
        """Whether to trace every second-order ghost that focuses inside an element
        too."""

    @property
    def pupil_radius_mm(self) -> float | None:
        """The entrance pupil radius in mm, ``None`` for the stop's."""

    @property
    def beam_radius_mm(self) -> float | None:
        """The radius of the light entering the lens in mm, ``None`` for the pupil's."""

    @property
    def polarization(self) -> tuple[complex, complex] | None:
        """The polarization ``(E_x, E_y)``, ``None`` for the mean of s and p."""

    @property
    def rings(self) -> int:
        """Rings of the hexapolar ray pattern in the entrance pupil."""

    @property
    def grid(self) -> int:
        """Cells along each side of an irradiance map."""

    @property
    def surface_concentration_limit(self) -> float:
        """The concentration at which a surface is reported."""

    @property
    def unlisted_orders(self) -> int:
        """Highest grating order to follow that the grating does not list."""

    @property
    def wrong_order_reflections(self) -> bool:
        """Whether to combine wrong orders with reflections."""

    @property
    def extra_mirror_passes(self) -> int:
        """How many more times than the main path light may cross a gap."""

class GhostPath:
    """The two surfaces a second-order ghost reflects at.

    ``first`` is the later surface and ``second`` the earlier one, as indices in
    the nominal system.
    """

    def __init__(self, first: int, second: int) -> None: ...
    @property
    def first(self) -> int:
        """The first reflection, at the later surface."""

    @property
    def second(self) -> int:
        """The second reflection, at the earlier surface."""

    def __eq__(self, value: object, /) -> bool: ...
    def __hash__(self) -> int: ...

class GhostFocus:
    """An axis crossing of a ghost between two surfaces."""

    @property
    def after_surface(self) -> int:
        """The surface the light left last, in the nominal system."""

    @property
    def leg(self) -> str:
        """``"outbound"``, ``"first_reflection"``, ``"return"``,
        ``"second_reflection"``, ``"between"``, ``"third_reflection"``,
        ``"second_return"``, ``"fourth_reflection"`` or ``"final"``."""

    @property
    def distance_mm(self) -> float:
        """Distance from that surface's vertex along the light, mm."""

    @property
    def in_element(self) -> bool:
        """Whether the focus lies inside an element."""

class ScreenedGhost:
    """The first-order description of one ghost, on axis."""

    @property
    def path(self) -> GhostPath:
        """Where it reflects."""

    @property
    def again(self) -> GhostPath | None:
        """Its third and fourth reflection, ``None`` for second order."""

    @property
    def reflectance(self) -> tuple[float, float]:
        """Power reflectance at the first and at the second reflection."""

    @property
    def again_reflectance(self) -> tuple[float, float] | None:
        """The same at the third and at the fourth reflection."""

    @property
    def gain(self) -> float:
        """Mean factor by which pumped elements change the power on the way to the
        image, ``1`` without any."""

    @property
    def internal_peak(self) -> float:
        """Estimated peak of its brightest focus inside an element, 1/mm² for unit
        launched power, ``0`` without one."""

    @property
    def image_radius_mm(self) -> float:
        """Paraxial beam radius at the image, mm."""

    @property
    def image_area_mm2(self) -> float:
        """Spot area at the image, mm², never smaller than the Airy disc's."""

    @property
    def image_defocus_mm(self) -> float | None:
        """Distance from the image plane to the focus, mm; ``None`` when
        collimated."""

    @property
    def foci(self) -> list[GhostFocus]:
        """Real foci after the first reflection and before the image."""

    @property
    def score(self) -> float:
        """The ranking figure, the product of the reflectances and ``gain`` over
        ``image_area_mm2``, 1/mm²."""

    def focuses_in_element(self) -> bool:
        """Whether any paraxial focus lies inside an element."""

class GhostScreen:
    """The paraxial screen of every ghost, best-ranked first, on axis.

    Arrays, ``get`` and ``len`` cover the second order.
    """

    @staticmethod
    def compute(
        system: System,
        wavelength_nm: float,
        pupil_radius_mm: float | None = None,
        fourth_order: bool = False,
        gain: SystemGain | None = None,
    ) -> GhostScreen:
        """Screens ``system`` at a vacuum wavelength in nm.

        ``gain`` pumps elements of the system; every crossing of one counts.

        Raises :class:`SeqError` for mirrors, gratings, thin lenses, gradient
        media, negative gaps, coordinate breaks, astigmatic systems or a
        missing stop, with the engine's message.
        """

    @property
    def wavelength_nm(self) -> float:
        """Vacuum wavelength, nm."""

    @property
    def pupil_radius_mm(self) -> float:
        """Radius of the entrance pupil the beam fills, mm."""

    @property
    def surfaces(self) -> int:
        """The number of refracting surfaces in front of the image."""

    @property
    def ghosts(self) -> list[ScreenedGhost]:
        """All second-order ghosts, by falling score."""

    @property
    def fourth_order(self) -> list[ScreenedGhost]:
        """The fourth-order ghosts by falling score; empty unless asked for."""

    def get(self, path: GhostPath) -> ScreenedGhost | None:
        """The ghost along ``path``, or ``None``."""

    @property
    def paths(self) -> npt.NDArray[np.int64]:
        """``(n, 2)`` of ``(first, second)`` surfaces, in rank order."""

    @property
    def reflectances(self) -> npt.NDArray[np.float64]:
        """``(n, 2)`` reflectances at the two reflections, in rank order."""

    @property
    def scores(self) -> npt.NDArray[np.float64]:
        """The scores, in rank order."""

    @property
    def image_radii_mm(self) -> npt.NDArray[np.float64]:
        """The paraxial image radii in mm, in rank order."""

    def __len__(self) -> int: ...

class GhostLight:
    """Light level of a ghost on one plane or surface.

    Irradiance is per mm² for one unit of launched power: multiply by watts.
    """

    @property
    def power(self) -> float:
        """Power arriving, as a fraction of the launched power."""

    @property
    def rms_radius_mm(self) -> float:
        """RMS radius about the centroid, mm."""

    @property
    def geometric_peak(self) -> float:
        """Peak of the ray-tube map; infinite when the rays meet in a point."""

    @property
    def diffraction_peak(self) -> float | None:
        """The diffraction limit of the peak, ``None`` far from a focus."""

    @property
    def concentration(self) -> float:
        """Peak irradiance over the mean irradiance of the launched beam."""

    def peak(self) -> float:
        """The ray-tube peak, capped by diffraction near a focus."""

class GhostStation:
    """A real-ray result at one place on a ghost's path."""

    @property
    def kind(self) -> str:
        """``"surface"`` or ``"in_element"``."""

    @property
    def surface(self) -> int | None:
        """The nominal surface index, ``None`` for a focus inside an element."""

    @property
    def leg(self) -> str:
        """The leg on which the ghost is there."""

    @property
    def focus(self) -> GhostFocus | None:
        """The focus inside an element, ``None`` for a surface."""

    @property
    def light(self) -> GhostLight:
        """The light there."""

class TracedGhost:
    """One ghost traced with real rays."""

    @property
    def path(self) -> GhostPath:
        """Where it reflects."""

    @property
    def again(self) -> GhostPath | None:
        """Its third and fourth reflection, ``None`` for second order."""

    @property
    def image(self) -> GhostLight | None:
        """The light on the image; ``None`` when no ray gets there."""

    @property
    def stations(self) -> list[GhostStation]:
        """The light on every surface after the first reflection and at every
        focus inside an element, in path order."""

class GhostFinding:
    """A place where a ghost may damage the lens."""

    @property
    def path(self) -> GhostPath:
        """The ghost."""

    @property
    def again(self) -> GhostPath | None:
        """Its third and fourth reflection, ``None`` for second order."""

    @property
    def station(self) -> GhostStation:
        """Where, and how bright it is there."""

class GhostAnalysis:
    """The screen, the traced ghosts and the damage risks found among them.

    The screen is on axis. ``GhostOptions.field`` affects only the traced rays. A finding is a place to check against the material's damage
    threshold, not a verdict.
    """

    @staticmethod
    def compute(
        system: System,
        wavelength_nm: float,
        options: GhostOptions | None = None,
        gain: SystemGain | None = None,
    ) -> GhostAnalysis:
        """Screens ``system``, then traces the ghosts ``options`` selects.

        ``gain`` pumps elements of the system, and a ghost gains on every crossing
        of one. Powers may then exceed 1.

        The interpreter lock is released during the run. Raises
        :class:`SeqError` for a system or options the engine refuses.
        """

    @property
    def screen(self) -> GhostScreen:
        """Every ghost, to first order."""

    @property
    def traced(self) -> list[TracedGhost]:
        """The traced ghosts in the screen's order, second order first."""

    @property
    def findings(self) -> list[GhostFinding]:
        """Every focus inside an element and every surface at or above the
        concentration limit, brightest first."""

def ghost_system(system: System, path: GhostPath, again: GhostPath | None = None) -> System:
    """The unfolded sequential system of one ghost, for any other analysis.

    ``again`` is the third and fourth reflection of a fourth-order ghost. Launch
    into it with the *nominal* system's :class:`Launcher`.
    """

class GhostRouteStep:
    """One surface of a :class:`GhostRoute`, and what the light does there."""

    @property
    def surface(self) -> int:
        """Row of the prescription. A surface the main path passes twice has two."""

    @property
    def event(self) -> str:
        """``"transmit"``, ``"mirror"``, ``"reflect"`` (not intended),
        ``"diffract"``, ``"pass"`` (a stop or reference plane) or ``"arrive"``."""

    @property
    def order(self) -> int | None:
        """The order taken at a grating, ``None`` elsewhere."""

    @property
    def backward(self) -> bool:
        """Whether the light arrives against the order of the prescription."""

class GhostRoute:
    """The way of one ghost from the object to the image. Routes compare and hash."""

    @property
    def steps(self) -> list[GhostRouteStep]:
        """Every surface the light meets, in order. The last is the image."""

    @property
    def reflections(self) -> list[int]:
        """The rows it reflects at without being asked to, in order."""

    @property
    def orders(self) -> list[tuple[int, int]]:
        """The gratings it passes, as ``(surface, order)``."""

    @property
    def wrong_orders(self) -> list[tuple[int, int]]:
        """The part of :attr:`orders` that is not the design's."""

    @property
    def has_known_power(self) -> bool:
        """Whether every grating on the way knows the efficiency of its order."""

    @property
    def kind(self) -> str:
        """``"reflections"``, ``"wrong_order"``, ``"wrong_order_and_reflections"``
        or ``"other_way"``: the mirrors in another order and nothing else."""

    def __eq__(self, other: object) -> bool: ...
    def __hash__(self) -> int: ...

class GhostRouteFocus:
    """A focus of a route, or one of the two focal lines of an astigmatic beam."""

    @property
    def after_step(self) -> int:
        """The step of :attr:`GhostRoute.steps` the light left last."""

    @property
    def after_surface(self) -> int:
        """The row of that step."""

    @property
    def distance_mm(self) -> float:
        """Distance along the light from where the beam's middle left that surface."""

    @property
    def point(self) -> tuple[float, float, float]:
        """Where it is, in global mm."""

    @property
    def in_element(self) -> bool:
        """Whether it lies inside an element."""

class GhostRouteSpot:
    """Where the rays of a route land on the image."""

    @property
    def centroid_mm(self) -> tuple[float, float]:
        """The centroid in the image's own frame, mm."""

    @property
    def rms_radius_mm(self) -> float:
        """RMS radius about the centroid, mm."""

    @property
    def rays(self) -> int:
        """How many of the launched rays arrive."""

class GhostRouteStation:
    """The light of a route at one place."""

    @property
    def kind(self) -> str:
        """``"surface"`` or ``"in_element"``."""

    @property
    def step(self) -> int:
        """The step on that surface, or the last one before the focus."""

    @property
    def surface(self) -> int | None:
        """The row, ``None`` for a focus inside an element."""

    @property
    def focus(self) -> GhostRouteFocus | None:
        """The focus inside an element, ``None`` for a surface."""

    @property
    def light(self) -> GhostLight:
        """The light there."""

class ScreenedGhostRoute:
    """A route as the coarse ray pattern sees it."""

    @property
    def route(self) -> GhostRoute:
        """The way of the light."""

    @property
    def power(self) -> float | None:
        """Power on the image as a fraction of the power in the entrance pupil.
        ``None`` when a grating does not know the efficiency of the order taken."""

    @property
    def spot(self) -> GhostRouteSpot | None:
        """Where the pattern lands, ``None`` when no ray of it arrives."""

    @property
    def image_area_mm2(self) -> float | None:
        """Area of the ellipse the light fills on the image, mm², never smaller than
        the Airy disc."""

    @property
    def foci(self) -> list[GhostRouteFocus]:
        """Foci and focal lines from where the light is the route's own."""

    @property
    def score(self) -> float | None:
        """The ranking figure, the power over :attr:`image_area_mm2`, 1/mm²."""

    @property
    def internal_peak(self) -> float:
        """Estimated peak of its brightest focus inside an element, 1/mm² for unit
        launched power; ``0`` without one."""

    def focuses_in_element(self) -> bool:
        """Whether any focus lies inside an element."""

class TracedGhostRoute:
    """A route traced with the full ray pattern."""

    @property
    def route(self) -> GhostRoute:
        """The way of the light."""

    @property
    def spot(self) -> GhostRouteSpot | None:
        """Where it lands on the image, ``None`` when no ray gets there."""

    @property
    def image(self) -> GhostLight | None:
        """The light on the image. ``None`` when none gets there, or when its power
        is not known."""

    @property
    def stations(self) -> list[GhostRouteStation]:
        """The light on every surface and at every focus inside an element, from
        where the light is the route's own."""

class GhostRouteFinding:
    """A place where a route may damage the system."""

    @property
    def route(self) -> GhostRoute:
        """The way of the light."""

    @property
    def station(self) -> GhostRouteStation:
        """Where, and how bright it is there."""

class GhostRouteAnalysis:
    """The ghosts of a system with mirrors, tilts, gratings or thin lenses.

    It also takes astigmatic lenses, gradient media and stops written with a
    negative gap, which :class:`GhostAnalysis` refuses, and straight lenses. A
    ghost is a :class:`GhostRoute`: unintended reflections at refracting surfaces,
    or light in the wrong order of a grating. Light a mirror lets through is lost.
    """

    @staticmethod
    def compute(
        system: System,
        wavelength_nm: float,
        options: GhostOptions | None = None,
        gain: SystemGain | None = None,
    ) -> GhostRouteAnalysis:
        """Finds every route, screens it with a coarse pattern of real rays and
        traces the best with ``options.rings``.

        ``top_k`` counts for each :attr:`GhostRoute.kind` by itself, and again for
        routes without a known power. An astigmatic system needs
        ``pupil_radius_mm``. ``gain`` pumps elements of the system. Name every gap
        such an element fills, one per crossing of the main path.
        """

    @property
    def wavelength_nm(self) -> float:
        """Vacuum wavelength, nm."""

    @property
    def pupil_radius_mm(self) -> float:
        """Radius of the entrance pupil the beam fills, mm."""

    @property
    def screened(self) -> list[ScreenedGhostRoute]:
        """Every route to the image, by falling score, those without a power last."""

    @property
    def traced(self) -> list[TracedGhostRoute]:
        """The traced ones, in the same order."""

    @property
    def findings(self) -> list[GhostRouteFinding]:
        """Every focus inside an element and every surface at or above the
        concentration limit, brightest first."""

    @property
    def gradient_gaps(self) -> list[int]:
        """Rows after which the light runs through a gradient medium. No focus was
        looked for there."""

def ghost_route_system(system: System, wavelength_nm: float, route: GhostRoute) -> System:
    """The unfolded sequential system of one route, for any other analysis.

    Launch into it with the *nominal* system's :class:`Launcher`. An order whose
    efficiency is not known carries all the light here.
    """

# F6 group 5: hero footprints.

class HeroFootprints:
    """The ray-differential footprints of the detector hits of a hero trace.

    Row ``i`` belongs to hit ``i`` of :meth:`HeroTraceBatch.hit_points`, and
    column ``k`` to companion wavelength ``k``. A terminated companion has zero
    weight in ``hit_weights``, and its footprint should be ignored.
    """

    @property
    def du(self) -> npt.NDArray[np.float64]:
        """The first basis vector on the detector, mm, shape ``(hits, 4, 2)``."""

    @property
    def dv(self) -> npt.NDArray[np.float64]:
        """The second basis vector on the detector, mm, shape ``(hits, 4, 2)``."""

    @property
    def folded(self) -> npt.NDArray[np.bool_]:
        """Whether the footprint flipped, a caustic fold, shape ``(hits, 4)``."""

    @property
    def valid(self) -> npt.NDArray[np.bool_]:
        """Whether the differential can be trusted, shape ``(hits, 4)``."""

    def __len__(self) -> int: ...

# F6 group 6: assemblies.

class HalfSpace:
    """One face of a solid given as a plane."""

    def __init__(
        self,
        normal: tuple[float, float, float],
        offset: float,
        behaviour: WallBehaviour | None = None,
        name: str | None = None,
    ) -> None:
        """The half-space ``normal · x <= offset``, mm, with the face on the plane.

        ``behaviour`` is polished by default. ``name`` labels the face.
        """

class PolyhedronBuilder:
    """Builds a ``Polyhedron`` from vertices and face loops, or from half-spaces."""

    def __init__(self, material: Material, ambient: Material) -> None:
        """A solid of ``material`` in ``ambient``, with no faces yet."""

    @staticmethod
    def from_half_spaces(
        material: Material, ambient: Material, spaces: abc.Sequence[HalfSpace]
    ) -> PolyhedronBuilder:
        """The solid that the half-spaces enclose, one face each."""

    def vertices(
        self, vertices: abc.Sequence[tuple[float, float, float]]
    ) -> PolyhedronBuilder:
        """A builder with these shared corners, mm."""

    def face(
        self,
        loop_indices: abc.Sequence[int],
        behaviour: WallBehaviour | None = None,
    ) -> PolyhedronBuilder:
        """A builder with one more face.

        Corner indices, counter-clockwise seen from outside.
        """

    def named_face(self, label: str) -> PolyhedronBuilder:
        """A builder whose last face carries ``label``."""

    def named(self, name: str) -> PolyhedronBuilder:
        """A builder whose surfaces are named after ``name``."""

    def build(self) -> Polyhedron:
        """Builds the solid."""

class Polyhedron:
    """A convex solid of plane faces in a scene."""

    @property
    def faces(self) -> list[int]:
        """Surface ids of the faces, in build order."""

    def face(self, index: int) -> int:
        """The surface id of one face."""

    @property
    def vertices(self) -> list[tuple[float, float, float]]:
        """The corners, mm."""

    def face_vertices(self, index: int) -> list[int] | None:
        """The corner indices of one face, or ``None``."""

    def surface_named(self, label: str) -> int | None:
        """The surface id of the face with this label, or ``None``."""

    @property
    def volume_mm3(self) -> float:
        """The volume in mm³."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int:
        """The number of surfaces in the scene."""

@final
class FaceRef:
    """One face of one part, by the order the parts were added in."""

    def __init__(self, part: int, index: int) -> None:
        """Face ``index`` of part ``part``, both counted from 0."""

    @staticmethod
    def end_minus(part: int) -> FaceRef:
        """The ``-z`` end of the prism ``part``."""

    @staticmethod
    def end_plus(part: int) -> FaceRef:
        """The ``+z`` end of the prism ``part``."""

    @property
    def part(self) -> int:
        """The part's index."""

    @property
    def index(self) -> int | None:
        """The face index, or ``None`` for an end."""

    @property
    def end(self) -> str | None:
        """``"minus"`` or ``"plus"`` for an end, else ``None``."""

    def __eq__(self, value: object, /) -> bool: ...
    def __hash__(self) -> int: ...

class Joint:
    """Two faces that meet, and how.

    A contact joint replaces what either part was built to do on that face,
    coatings included.
    """

    @staticmethod
    def cemented(first: FaceRef, second: FaceRef) -> Joint:
        """A bare interface between the two solids."""

    @staticmethod
    def coated(
        first: FaceRef,
        second: FaceRef,
        coating: Coating,
        side: CoatingSide | None = None,
    ) -> Joint:
        """One interface with a coating, listed from ``side``.

        ``CoatingSide.front()``, the default, is the first part's side.
        """

    @staticmethod
    def air_gap(first: FaceRef, second: FaceRef, gap_mm: float) -> Joint:
        """Two separate faces ``gap_mm`` apart along the first face's normal."""

    def named(self, name: str) -> Joint:
        """The joint with this surface name. An air gap has no surface of its own."""

class AssemblyBuilder:
    """Merges caller-positioned convex parts into one scene.

    Parts are used where they were built. Only full matching faces can be
    joined, and only declared joints are checked: overlaps elsewhere are not
    detected.
    """

    def __init__(self) -> None:
        """An assembly with no parts yet."""

    def prism(self, name: str, prism: Prism | Pentaprism) -> AssemblyBuilder:
        """A builder with one more part, where it stands."""

    def polyhedron(self, name: str, solid: Polyhedron | RoofPrism) -> AssemblyBuilder:
        """A builder with one more part, where it stands."""

    def joint(self, joint: Joint) -> AssemblyBuilder:
        """A builder with one more joint. ``build`` checks it."""

    def build(self) -> Assembly:
        """Checks every joint and builds the scene.

        Raises ``ValueError`` with the engine's message for a joint or a part
        the engine refuses.
        """

@final
class AssembledPart:
    """One part of a built ``Assembly``, with its surface ids in the scene."""

    @property
    def name(self) -> str:
        """The part's name."""

    @property
    def faces(self) -> list[int]:
        """The surface at each indexed face. A shared one is in both parts."""

    @property
    def owned_faces(self) -> list[int]:
        """The indexed faces this part owns."""

    @property
    def ends(self) -> tuple[int, int] | None:
        """A prism's ``-z`` and ``+z`` ends; ``None`` for a polyhedron."""

class Assembly:
    """Convex parts merged into one traceable scene.

    ``Tracer`` and ``Eyebox`` take it as they take a ``Prism``.
    """

    @property
    def parts(self) -> list[AssembledPart]:
        """The parts, in the order they were added."""

    @property
    def joints(self) -> list[tuple[int, int]]:
        """The surface ids of each joint's two faces.

        They are equal for a contact joint and differ for an air gap.
        """

    def surface(self, face: FaceRef) -> int | None:
        """The surface id at a part's face, or ``None``."""

    def surface_name(self, surface: int) -> str | None:
        """The name of one surface of the scene."""

    def add_detector(self, detector: Detector) -> int:
        """Adds a detector to the scene and returns its surface id."""

    def __len__(self) -> int:
        """The number of surfaces in the scene."""

# F6 group 7: Format 1 documents.

@final
class Diagnostic:
    """One finding of a structural check of a document."""

    @property
    def severity(self) -> str:
        """``"error"`` or ``"warning"``."""

    @property
    def code(self) -> str:
        """Stable code, such as ``E001`` or ``W010``."""

    @property
    def path(self) -> str:
        """Dotted path of the offending value."""

    @property
    def message(self) -> str:
        """What is wrong."""

    @property
    def is_error(self) -> bool:
        """Whether this finding blocks loading."""

    def __eq__(self, other: object, /) -> bool:
        """Whether two findings say the same."""

@final
class BuildFinding:
    """Something a build could not carry exactly."""

    @property
    def kind(self) -> str:
        """Which kind of loss, as ``ToleranceModel.build_findings`` names it."""

    @property
    def path(self) -> str:
        """Dotted path of the place."""

    @property
    def detail(self) -> str:
        """What was done instead."""

    def __eq__(self, other: object, /) -> bool:
        """Whether two findings say the same."""

@final
class ComponentBuild:
    """A component as a traceable system."""

    @property
    def system(self) -> System:
        """The component's surfaces, without an image plane, for an object at infinity."""

    @property
    def findings(self) -> list[BuildFinding]:
        """What the build could not carry exactly."""

@final
class AssemblyBuild:
    """An assembly as a traceable system."""

    @property
    def system(self) -> System:
        """Every surface in the order the light meets it."""

    @property
    def findings(self) -> list[BuildFinding]:
        """What the build could not carry exactly."""

    @property
    def faces(self) -> list[tuple[str, int] | None]:
        """Instance id and surface index of each row; ``None`` for the image."""

    @property
    def placements(self) -> dict[str, dict[str, list[float]]]:
        """Each instance's ``decenter_mm`` and ``tilt_deg`` in the root frame."""

@final
class ComponentDocument:
    """A ``taffeta.component/1`` document: one manufactured part.

    It is immutable. To edit it, change the ``dict`` of :meth:`to_dict` and read
    it back with :meth:`from_dict`.
    """

    @staticmethod
    def from_file(path: str | os.PathLike[str]) -> ComponentDocument:
        """Reads a component file.

        Raises :class:`FormatError` for a file that cannot be read or parsed, a
        misspelt key, or another ``format``.
        """

    @staticmethod
    def from_text(text: str) -> ComponentDocument:
        """Reads the text of a component document."""

    @staticmethod
    def from_dict(mapping: abc.Mapping[str, Any]) -> ComponentDocument:
        """Reads a mapping shaped like the JSON document.

        Floats arrive bit for bit. NumPy scalars and arrays are accepted. NaN
        and infinity are refused.
        """

    def to_dict(self) -> dict[str, Any]:
        """The document as a new ``dict``.

        Keys follow the order of the schema, and keys of ``meta`` and ``datums``
        are sorted. An optional field that is not set is left out. So is an
        optional field that holds its default, such as ``stop: false`` or an
        empty list. Some defaults, such as ``conic`` and ``conventions``, are
        always written.
        """

    def to_text(self, indent: int | None = 2) -> str:
        """The document as JSON text without a final line break.

        ``indent=None`` writes one line.
        """

    def write(
        self, path: str | os.PathLike[str], *, indent: int | None = 2, overwrite: bool = False
    ) -> None:
        """Writes UTF-8 with LF line ends and a final line break.

        Raises ``FileExistsError`` for an existing file unless ``overwrite``.
        """

    def validate(self) -> list[Diagnostic]:
        """The structural checks of the engine. A bad design is not an exception."""

    def build(
        self,
        catalogue: MaterialLibrary | None = None,
        coatings: abc.Mapping[str, LayerStack] | None = None,
    ) -> ComponentBuild:
        """The component as a traceable system.

        ``catalogue`` defaults to the built-in presets. ``coatings`` maps the
        coating names the document may refer to onto stacks. The materials of a
        stack are looked up by name in ``catalogue``.
        """

    @property
    def format(self) -> str:
        """``"taffeta.component/1"``."""

    @property
    def name(self) -> str:
        """The part's name."""

    @property
    def description(self) -> str | None:
        """Its free-text description."""

    def __eq__(self, other: object, /) -> bool:
        """Whether two documents hold the same values."""

@final
class AssemblyDocument:
    """A ``taffeta.assembly/1`` document: placed parts and their joints.

    It is immutable. To edit it, change the ``dict`` of :meth:`to_dict` and read
    it back with :meth:`from_dict`.

    ``components`` maps the names the assembly uses to component documents.
    ``folder`` is where relative component paths start. :meth:`from_file`
    remembers the folder of the file as the default. To keep it while editing,
    use ``AssemblyDocument.from_dict(data, folder=document.folder)``.
    """

    @staticmethod
    def from_file(path: str | os.PathLike[str]) -> AssemblyDocument:
        """Reads an assembly file and remembers its folder."""

    @staticmethod
    def from_text(text: str, folder: str | os.PathLike[str] | None = None) -> AssemblyDocument:
        """Reads the text of an assembly document."""

    @staticmethod
    def from_dict(
        mapping: abc.Mapping[str, Any], folder: str | os.PathLike[str] | None = None
    ) -> AssemblyDocument:
        """Reads a mapping shaped like the JSON document.

        See :meth:`ComponentDocument.from_dict`.
        """

    @property
    def folder(self) -> pathlib.Path | None:
        """Where relative component paths start."""

    def to_dict(self) -> dict[str, Any]:
        """The document as a new ``dict``. See :meth:`ComponentDocument.to_dict`."""

    def to_text(self, indent: int | None = 2) -> str:
        """The document as JSON text without a final line break."""

    def write(
        self, path: str | os.PathLike[str], *, indent: int | None = 2, overwrite: bool = False
    ) -> None:
        """Writes the assembly only, not its component files."""

    def validate(
        self,
        components: abc.Mapping[str, ComponentDocument] | None = None,
        folder: str | os.PathLike[str] | None = None,
    ) -> list[Diagnostic]:
        """The structural checks and the placement resolver of the engine.

        A bad design is not an exception. A component file that does not exist is
        left to the checks. One that exists and cannot be read raises
        :class:`FormatError`. The errors of each component are included, under
        ``instances[i].component``. For its warnings call
        :meth:`ComponentDocument.validate`.
        """

    def build(
        self,
        components: abc.Mapping[str, ComponentDocument] | None = None,
        folder: str | os.PathLike[str] | None = None,
        catalogue: MaterialLibrary | None = None,
        coatings: abc.Mapping[str, LayerStack] | None = None,
    ) -> AssemblyBuild:
        """The assembly as a traceable system."""

    @property
    def format(self) -> str:
        """``"taffeta.assembly/1"``."""

    @property
    def name(self) -> str:
        """The assembly's name."""

    @property
    def description(self) -> str | None:
        """Its free-text description."""

    @property
    def component_names(self) -> list[str]:
        """The names the instances refer to and do not hold inline, each once."""

    def __eq__(self, other: object, /) -> bool:
        """Whether two documents hold the same values. The folder does not count."""

@final
class Format1Export:
    """The documents one sequential system becomes."""

    @property
    def component(self) -> ComponentDocument | None:
        """The single component, when the design needs no assembly."""

    @property
    def assembly(self) -> AssemblyDocument | None:
        """The assembly, when the design needs one."""

    @property
    def components(self) -> dict[str, ComponentDocument]:
        """The component files of the assembly, by the name it uses for each."""

    @property
    def findings(self) -> list[str]:
        """What the export approximated or could not express, such as coatings."""

    def validate(self) -> None:
        """Runs the checks a loader runs. Raises for an error."""

    def write(
        self,
        folder: str | os.PathLike[str],
        file_name: str,
        *,
        overwrite: bool = False,
        indent: int | None = 2,
    ) -> list[pathlib.Path]:
        """Writes the main document and its component files.

        The main document is ``folder/file_name``; the component files go where
        the assembly's paths point. All targets are checked before the first is
        written. Returns the paths, the main document first. Raises
        ``ValueError`` for a name that would leave ``folder``.
        """

def read_document(path: str | os.PathLike[str]) -> ComponentDocument | AssemblyDocument:
    """Reads a file as whichever document its ``format`` tag names."""

def parse_document(text: str) -> ComponentDocument | AssemblyDocument:
    """Reads a text as whichever document its ``format`` tag names."""

def export_system(
    system: System,
    name: str,
    catalogue: MaterialLibrary | None = None,
    description: str | None = None,
    meta: abc.Mapping[str, Any] | None = None,
    reference_wavelength_nm: float | None = None,
    meta_on_components: bool = False,
) -> Format1Export:
    """Writes a built sequential system as Format 1 documents.

    A glass is written by name when the system was built with ``catalogue``, or
    with the presets when that is left out. Another material is written with its
    ``nd`` and ``Vd``, which gives a model glass when read back. Coatings are not
    carried; :attr:`Format1Export.findings` says so.
    """

# =============================================================================
# F9: glTF, 2-D sections and STL
# =============================================================================

@final
class ExportOptions:
    """What to show and how exactly. Every format reads what concerns it.

    ``name`` is the title in the file. ``tolerance_mm`` is the largest distance
    between a mesh and its surface (glTF, STL); ``curve_tolerance_mm`` the same
    for a curve of a section that has no exact form. ``solid`` names the only
    part to write as STEP or STL.

    ``plane`` cuts the 2-D formats: ``"yz"`` (the default), ``"xz"``, or
    ``(origin, right, up)`` in mm and as two perpendicular directions. ``labels``
    shows names, and ``pixels`` is the longer side of a PNG.

    A sequential system shows a fan of ``rays`` rays for each field and
    wavelength; 0 leaves them out. ``fields`` are angles in degrees, or object
    heights in mm for an object at a finite distance. They lie in the YZ plane,
    or in the XZ plane when ``plane`` is ``"xz"``. ``image_mm`` adds an image
    plane that far after the last surface, which a system built from a document
    lacks.

    A waveguide shows ``launch``: each ray's paths to a detector, down to 1e-4 of
    its energy. Raises ``ValueError`` for a plane that cannot be used.
    """

    def __init__(
        self,
        *,
        name: str = "System",
        tolerance_mm: float = 0.01,
        plane: str
        | tuple[tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]]
        | None = None,
        curve_tolerance_mm: float = 0.001,
        labels: bool = True,
        pixels: int = 1600,
        solid: str | None = None,
        image_mm: float | None = None,
        rays: int = 9,
        fields: abc.Sequence[float] = ...,
        wavelengths_nm: abc.Sequence[float] = ...,
        launch: RayBatch | None = None,
    ) -> None: ...

_Exportable = (
    System
    | ComponentBuild
    | AssemblyBuild
    | Plate
    | Cascade
    | FacetArray
    | Prism
    | Pentaprism
    | RoofPrism
    | Assembly
    | Polyhedron
)

def export_file(
    source: _Exportable,
    path: str | os.PathLike[str],
    options: ExportOptions | None = None,
    *,
    overwrite: bool = False,
) -> list[str]:
    """Writes a system in the format that the file ending names.

    The endings are ``.glb``, ``.gltf`` (with a ``.bin`` file beside it),
    ``.svg``, ``.png``, ``.pdf``, ``.dxf``, ``.step`` (or ``.stp``) and ``.stl``;
    :func:`export_formats` lists those of this wheel. Returns what the file leaves out, one sentence
    each: a surface the plane does not cut, rays that leave it, or a surface that
    is no part of a solid.

    Raises ``FileExistsError`` when the file is there and ``overwrite`` is false,
    ``ValueError`` for settings that cannot be used, and :class:`TaffetaError`
    for PNG or PDF in a wheel without them.
    """

def export_solids(
    source: _Exportable,
    path: str | os.PathLike[str],
    options: ExportOptions | None = None,
    *,
    overwrite: bool = False,
) -> list[pathlib.Path]:
    """Writes each solid of a system to an STL file of its own.

    STL has no names, so a CAD program reads the two lenses of a doublet in one
    file as one object. ``doublet.stl`` as the path gives ``doublet-lens-1.stl``
    and ``doublet-lens-2.stl``. Returns these files. Mirrors, the stop, the image
    plane and cement are no solids and get no file.

    Raises as :func:`export_file`, and writes nothing if one of the files exists
    and ``overwrite`` is false.
    """

def export_bytes(source: _Exportable, format: str, options: ExportOptions | None = None) -> bytes:
    """The bytes of a file, in a format such as ``"glb"``.

    Not for ``"gltf"``, which is two files.
    """

def export_text(source: _Exportable, format: str = "svg", options: ExportOptions | None = None) -> str:
    """The text of an ``"svg"`` or a ``"dxf"`` file."""

def export_formats() -> list[str]:
    """The formats that this wheel can write."""
