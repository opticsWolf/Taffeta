"""Render the API reference from the package's own stubs.

The stubs are the contract: `mypy --strict` checks them, the wheel ships them as
`py.typed`, and every docstring here is the one `help()` shows. So the reference
is generated from `python/taffeta/_taffeta.pyi` rather than written twice, and
the page cannot drift from the names the wheel exports.

Nothing generated is committed — `docs/api/` is in the crate's `.gitignore` —
so the command is the deliverable:

    python crates/taffeta-py/docs/render_api_reference.py
    python crates/taffeta-py/docs/render_api_reference.py --out /tmp/taffeta-api
    python crates/taffeta-py/docs/render_api_reference.py --stdout

It also reports the one thing that can go wrong silently: a name in
`python/taffeta/__init__.py`'s `__all__` that the stub does not describe. That is
an error and exits non-zero.
"""

from __future__ import annotations

import argparse
import ast
import re
import sys
from pathlib import Path

#: `crates/taffeta-py/docs`.
DOCS = Path(__file__).resolve().parent
#: `crates/taffeta-py`.
CRATE = DOCS.parent
#: The stub the reference is built from, and the package that re-exports it.
STUB = CRATE / "python" / "taffeta" / "_taffeta.pyi"
PACKAGE = CRATE / "python" / "taffeta" / "__init__.py"
#: Where the page lands unless `--out` says otherwise.
DEFAULT_OUT = DOCS / "api"
#: The stub's own section banners: `# ---- materials`.
BANNER = re.compile(r"^# -+ (?P<title>[a-z]+)$")


def sections(text: str) -> list[tuple[int, str]]:
    """The stub's section banners, as `(line, title)` in source order."""
    found = []
    for number, line in enumerate(text.splitlines(), start=1):
        match = BANNER.match(line)
        if match is not None:
            found.append((number, match.group("title").capitalize()))
    return found


def section_of(banners: list[tuple[int, str]], line: int) -> str:
    """The section a top-level definition at `line` belongs to."""
    title = "Module"
    for banner_line, banner_title in banners:
        if banner_line <= line:
            title = banner_title
    return title


def kind_of(node: ast.FunctionDef) -> str:
    """What the decorators make this member: a property, a static method, …"""
    names = {ast.unparse(decorator) for decorator in node.decorator_list}
    if "property" in names:
        return "property"
    if "staticmethod" in names:
        return "static method"
    if "classmethod" in names:
        return "class method"
    if node.name == "__init__":
        return "constructor"
    return "method"


def parameters(node: ast.FunctionDef) -> list[str]:
    """The signature's parameters, `self`/`cls` dropped, defaults included."""
    spec = node.args
    positional = list(spec.posonlyargs) + list(spec.args)
    defaults: list[ast.expr | None] = [None] * (len(positional) - len(spec.defaults))
    defaults += list(spec.defaults)
    rendered = []
    for index, (argument, default) in enumerate(zip(positional, defaults)):
        if index == 0 and argument.arg in ("self", "cls"):
            continue
        rendered.append(one_parameter(argument, default))
    if spec.vararg is not None:
        rendered.append("*" + one_parameter(spec.vararg, None))
    for argument, default in zip(spec.kwonlyargs, spec.kw_defaults):
        rendered.append(one_parameter(argument, default))
    if spec.kwarg is not None:
        rendered.append("**" + one_parameter(spec.kwarg, None))
    return rendered


def one_parameter(argument: ast.arg, default: ast.expr | None) -> str:
    """One parameter, as it is written in the stub."""
    text = argument.arg
    if argument.annotation is not None:
        text += f": {ast.unparse(argument.annotation)}"
    if default is not None:
        text += f" = {ast.unparse(default)}"
    return text


def signature(node: ast.FunctionDef) -> str:
    """The call signature: `name(parameters) -> return`."""
    returns = f" -> {ast.unparse(node.returns)}" if node.returns is not None else ""
    return f"{node.name}({', '.join(parameters(node))}){returns}"


def member_signature(node: ast.FunctionDef, prefix: str) -> str:
    """A member as it is called: a property takes no parentheses."""
    name = f"{prefix}{node.name}"
    returns = f" -> {ast.unparse(node.returns)}" if node.returns is not None else ""
    if kind_of(node) == "property":
        return f"{name}{returns}"
    return f"{name}({', '.join(parameters(node))}){returns}"


def cell(text: str) -> str:
    """One table cell: no newlines, no pipes to split the row."""
    return " ".join(text.split()).replace("|", "\\|")


def prose(text: str) -> str:
    """A docstring as Markdown: the RST cross-reference roles become code spans."""
    return re.sub(r":(?:class|mod|func|attr):`([^`]+)`", r"`\1`", text)


def anchor(title: str) -> str:
    """The heading anchor GitHub makes for a section title."""
    return "#" + re.sub(r"[^a-z0-9 -]", "", title.lower()).replace(" ", "-")


def member_row(node: ast.FunctionDef, prefix: str) -> str:
    """One row of a class's member table."""
    docstring = ast.get_docstring(node)
    # A union type writes `Plate | Cascade`, and a raw pipe ends the table cell.
    return (
        f"| `{cell(member_signature(node, prefix))}` | {kind_of(node)} | "
        f"{cell(prose(docstring or '—'))} |"
    )


def render_class(node: ast.ClassDef) -> list[str]:
    """A class: its bases, its docstring, and a table of its members."""
    lines = [f"### `{node.name}`", ""]
    bases = [ast.unparse(base) for base in node.bases]
    if bases:
        lines += [f"*Bases: {', '.join(f'`{base}`' for base in bases)}*", ""]
    docstring = ast.get_docstring(node)
    if docstring:
        lines += [prose(docstring), ""]
    members = [item for item in node.body if isinstance(item, ast.FunctionDef)]
    if members:
        lines += ["| Member | Kind | What it does |", "|---|---|---|"]
        lines += [member_row(member, prefix=f"{node.name}.") for member in members]
        lines.append("")
    attributes = [
        item
        for item in node.body
        if isinstance(item, ast.AnnAssign) and isinstance(item.target, ast.Name)
    ]
    for attribute in attributes:
        annotation = ast.unparse(attribute.annotation)
        lines.append(f"- `{ast.unparse(attribute.target)}: {annotation}`")
    if attributes:
        lines.append("")
    return lines


def public_names() -> list[str]:
    """`__all__`, from the package rather than from the compiled module."""
    tree = ast.parse(PACKAGE.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(
            isinstance(target, ast.Name) and target.id == "__all__"
            for target in node.targets
        ):
            value = node.value
            if isinstance(value, ast.List):
                return [
                    element.value
                    for element in value.elts
                    if isinstance(element, ast.Constant) and isinstance(element.value, str)
                ]
    raise SystemExit(f"{PACKAGE} has no __all__ list")


def render(stub: Path = STUB) -> tuple[str, int, list[str]]:
    """The page, its count of documented names, and the `__all__` names it lacks."""
    text = stub.read_text(encoding="utf-8")
    tree = ast.parse(text)
    banners = sections(text)

    grouped: dict[str, list[ast.stmt]] = {}
    for node in tree.body:
        if isinstance(node, (ast.ClassDef, ast.FunctionDef, ast.AnnAssign)):
            grouped.setdefault(section_of(banners, node.lineno), []).append(node)

    documented = set()
    for node in tree.body:
        if isinstance(node, (ast.ClassDef, ast.FunctionDef)):
            documented.add(node.name)
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name):
            documented.add(node.target.id)
        elif isinstance(node, ast.Assign):
            documented.update(
                target.id for target in node.targets if isinstance(target, ast.Name)
            )

    lines = [
        "# taffeta: the API reference",
        "",
        "<!-- Generated by `crates/taffeta-py/docs/render_api_reference.py` from",
        "     `crates/taffeta-py/python/taffeta/_taffeta.pyi`. Do not edit. -->",
        "",
        "The names the wheel exports, with the docstrings it ships. Every one is a",
        "wrapper over a Rust type in the Taffeta crates: the type is the engine's, and",
        "the units are the engines' — millimetres, nanometres and degrees as the",
        "docstrings say.",
        "",
    ]
    module_docstring = ast.get_docstring(tree)
    if module_docstring:
        lines += [prose(module_docstring), ""]

    order = [title for _, title in banners]
    if "Module" in grouped:
        order = ["Module"] + order
    order += [title for title in grouped if title not in order]
    lines += ["## Contents", ""]
    for title in order:
        count = len(grouped.get(title, []))
        if count:
            lines.append(f"- [{title}]({anchor(title)}) — {count} names")
    lines.append("")

    for title in order:
        nodes = grouped.get(title, [])
        if not nodes:
            continue
        lines += [f"## {title}", ""]
        for node in nodes:
            if isinstance(node, ast.ClassDef):
                lines += render_class(node)
            elif isinstance(node, ast.FunctionDef):
                docstring = ast.get_docstring(node)
                lines += [f"### `{signature(node)}`", ""]
                if docstring:
                    lines += [prose(docstring), ""]
            elif isinstance(node, ast.AnnAssign):
                lines += [f"- `{ast.unparse(node.target)}: {ast.unparse(node.annotation)}`", ""]

    names = public_names()
    absent = [name for name in names if name not in documented]
    lines += [
        "## Every exported name",
        "",
        f"`__all__` lists {len(names)} names; the stub describes "
        f"{len(names) - len(absent)} of them.",
        "",
        "```python",
        *names,
        "```",
        "",
    ]
    return "\n".join(lines), len(documented), absent


def main(argv: list[str] | None = None) -> int:
    """Write the page, and say what it holds."""
    # The docstrings carry `θ`, `λ` and `Ω`, and a Windows console redirected to a
    # file defaults to a code page that has none of them.
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--out",
        type=Path,
        default=DEFAULT_OUT,
        help=f"the directory to write `index.md` into (default {DEFAULT_OUT})",
    )
    parser.add_argument("--stdout", action="store_true", help="print instead of writing")
    arguments = parser.parse_args(argv)

    page, documented, absent = render()
    # With `--stdout` the page is the output, so the summary goes to stderr and a
    # redirect to a file is the page and nothing else.
    summary = sys.stderr if arguments.stdout else sys.stdout
    if arguments.stdout:
        print(page)
    else:
        arguments.out.mkdir(parents=True, exist_ok=True)
        target = arguments.out / "index.md"
        target.write_text(page, encoding="utf-8", newline="\n")
        print(f"wrote {target} ({len(page.splitlines())} lines)")

    names = public_names()
    print(f"{len(names)} exported names, {documented} definitions in the stub", file=summary)
    if absent:
        print(f"not in the stub, so not in the reference: {', '.join(absent)}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
