"""Write a cemented doublet for a viewer, a drawing and a CAD program.

The doublet is the repository's `example-doublet.assembly.json`. The files go to
a temporary folder; name another one to keep them:

    python crates/taffeta-py/examples/export_system.py [FOLDER]
"""

import sys
import tempfile
from pathlib import Path

import taffeta

#: Where the repository keeps its Format 1 examples.
DATA = Path(__file__).resolve().parents[2] / "taffeta-io" / "tests" / "data"


def write(folder: Path) -> None:
    doublet = taffeta.AssemblyDocument.from_file(DATA / "example-doublet.assembly.json")
    options = taffeta.ExportOptions(
        name=doublet.name,
        image_mm=92.0,
        fields=[0.0, 2.0],
        wavelengths_nm=[486.1327, 587.5618, 656.2725],
    )
    build = doublet.build()
    print(f"this wheel writes {', '.join(taffeta.export_formats())}")
    for name in taffeta.export_formats():
        path = folder / f"doublet.{name}"
        notes = taffeta.export_file(build, path, options, overwrite=True)
        print(f"{path.name}: {path.stat().st_size} bytes")
        for note in notes:
            print(f"  {note}")

    # One part alone, finer, as bytes.
    front = taffeta.ExportOptions(solid="L1", tolerance_mm=0.002)
    stl = taffeta.export_bytes(build, "stl", front)
    print(f"L1 within 0.002 mm: {(len(stl) - 84) // 50} triangles")


def main() -> None:
    if len(sys.argv) > 1:
        folder = Path(sys.argv[1])
        folder.mkdir(parents=True, exist_ok=True)
        write(folder)
    else:
        with tempfile.TemporaryDirectory() as folder_name:
            write(Path(folder_name))


if __name__ == "__main__":
    main()
