"""Read a cemented doublet, change it, check it, build it and write it back.

The doublet is the repository's `example-doublet.assembly.json`, two parts in
their own files. A document is immutable, so an edit goes through its `dict`.

    python crates/taffeta-py/examples/format1_documents.py
"""

import tempfile
from pathlib import Path

import taffeta

#: Where the repository keeps its Format 1 examples.
DATA = Path(__file__).resolve().parents[2] / "taffeta-io" / "tests" / "data"
#: The helium d line, nm.
NM = 587.5618


def focal_length_mm(
    assembly: taffeta.AssemblyDocument, parts: dict[str, taffeta.ComponentDocument]
) -> float:
    system = assembly.build(components=parts).system
    efl = system.resolve().paraxial(NM).efl_mm
    assert efl is not None
    return efl


def main() -> None:
    doublet = taffeta.AssemblyDocument.from_file(DATA / "example-doublet.assembly.json")
    parts = {
        name: taffeta.ComponentDocument.from_file(DATA / name) for name in doublet.component_names
    }
    front_name, rear_name = doublet.component_names
    print(f"{doublet!r} of {front_name} and {rear_name}")
    before = focal_length_mm(doublet, parts)

    # A flatter front surface and a tighter tolerance on the rear radius.
    front = parts[front_name].to_dict()
    front["surfaces"][0]["geometry"]["radius_mm"] = 63.0
    front["surfaces"][1]["tolerances"]["radius_mm"] = {"plus": 0.1, "minus": -0.1}
    edited = dict(parts)
    edited[front_name] = taffeta.ComponentDocument.from_dict(front)

    findings = doublet.validate(components=edited)
    print(f"errors: {sum(finding.is_error for finding in findings)}")
    after = focal_length_mm(doublet, edited)
    print(f"focal length {before:.3f} mm, after the change {after:.3f} mm")

    model = taffeta.ToleranceModel.from_document(doublet, components=edited)
    print(f"{len(model.tolerances())} sampled errors")

    with tempfile.TemporaryDirectory() as folder:
        for name, part in edited.items():
            part.write(Path(folder) / name)
        target = Path(folder) / "doublet.assembly.json"
        doublet.write(target)
        again = taffeta.AssemblyDocument.from_file(target).build().system
        efl = again.resolve().paraxial(NM).efl_mm
        print(f"read back from the written files: {efl:.3f} mm")


if __name__ == "__main__":
    main()
