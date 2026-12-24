#!/usr/bin/env python3
"""Read the STEP files of the tests with OpenCASCADE, the kernel of FreeCAD.

    python -m pip install cadquery-ocp
    STEP_OUT=target/step cargo test -p taffeta-export --test step
    python scripts/step-check.py target/step

The folder has to exist. Every body must be valid. Beside a file `NAME.step` the
tests may put `NAME.txt` with a volume in mm3, the relative error it may have,
and points of the true surfaces: the body must have that volume and touch each
point within LIMIT_MM.
"""

from __future__ import annotations

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

#: The largest distance in mm of a true surface point from the body: the 1e-6 mm
#: of the fit, and a tenth for the round-off of the two kernels.
LIMIT_MM = 1.1e-6


def check(path: Path) -> tuple[str, bool]:
    from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeVertex
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape
    from OCP.BRepGProp import BRepGProp
    from OCP.gp import gp_Pnt
    from OCP.GProp import GProp_GProps
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_Reader
    from OCP.TopAbs import TopAbs_FACE, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer

    def parts(shape, kind):
        walk = TopExp_Explorer(shape, kind)
        while walk.More():
            yield walk.Current()
            walk.Next()

    reader = STEPControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        return f"{path.stem}: not readable", False
    reader.TransferRoots()
    shape = reader.OneShape()
    good = BRepCheck_Analyzer(shape).IsValid()
    text = [f"{path.stem}: {'valid' if good else 'NOT VALID'}"]
    volumes = []
    for solid in parts(shape, TopAbs_SOLID):
        props = GProp_GProps()
        BRepGProp.VolumeProperties_s(solid, props, 1e-9)
        volumes.append(props.Mass())
    faces = sum(1 for _ in parts(shape, TopAbs_FACE))
    text.append(f"{len(volumes)} solids, {faces} faces")
    good &= faces > 0 and all(volume > 0 for volume in volumes)
    beside = path.with_suffix(".txt")
    if beside.exists():
        first, *rest = beside.read_text(encoding="ascii").splitlines()
        volume, allowed = map(float, first.split())
        off = sum(volumes) / volume - 1
        good &= abs(off) <= allowed
        far = 0.0
        for line in rest:
            vertex = BRepBuilderAPI_MakeVertex(gp_Pnt(*map(float, line.split()))).Vertex()
            # The faces, not the solid: a point inside a solid has no distance.
            nearest = min(BRepExtrema_DistShapeShape(vertex, face).Value() for face in parts(shape, TopAbs_FACE))
            far = max(far, nearest)
        good &= far <= LIMIT_MM
        text.append(f"volume off by {off:.1e} (at most {allowed:.0e}), {len(rest)} points within {far:.1e} mm")
    return ", ".join(text), good


def main() -> int:
    if len(sys.argv) != 2:
        print(__doc__)
        return 2
    files = sorted(Path(sys.argv[1]).glob("*.step"))
    with ProcessPoolExecutor(max_workers=8) as pool:
        results = list(pool.map(check, files))
    for text, good in results:
        print("ok  " if good else "FAIL", text)
    bad = sum(not good for _, good in results)
    print(f"{len(files)} files, {bad} failed")
    return int(bad > 0 or not files)


if __name__ == "__main__":
    sys.exit(main())
