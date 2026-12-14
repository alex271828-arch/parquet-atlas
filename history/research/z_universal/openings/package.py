"""Build one human-readable Python source file with no project imports."""

import ast
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARTS = ["orbits", "sources", "links", "grow", "lengths", "direct", "canon", "enumerate_z"]
OUT = HERE.parents[2] / "output/z-universal/openings/pass_z_equality.py"
HEADER = '''#!/usr/bin/env python3
"""Enumerate pass Z for p + u = 12, including rectangles, up to reflection.

Run python3 pass_z_equality.py --workers 6 --output result
Add --cross-check to test all expanded face systems as well.
Add --p 12 for just the unaugmented sources.
Requires Python 3.10 or later and python-flint. No data files are used.
"""
'''


def main():
    imports = set()
    modules = defaultdict(set)
    sections = []
    for mod in PARTS:
        text = (HERE / (mod + ".py")).read_text()
        if mod == "lengths":
            text = text[: text.index("@lru_cache(maxsize=8)")]
        body = ast.parse(text)
        lines = text.splitlines()
        for node in body.body:
            if isinstance(node, ast.Import):
                imports.add(ast.unparse(node))
            elif isinstance(node, ast.ImportFrom):
                if node.module not in PARTS:
                    modules[node.module].update(ast.unparse(item) for item in node.names)
            elif (
                isinstance(node, ast.If)
                and mod != "enumerate_z"
                and "__name__" in ast.unparse(node.test)
            ):
                lines = lines[: node.lineno - 1]
                break
            elif node is body.body[0] and isinstance(node, ast.Expr):
                continue
            else:
                continue
            for j in range(node.lineno - 1, node.end_lineno):
                lines[j] = ""
        doc = ast.get_docstring(body)
        source = "\n".join(lines[body.body[0].end_lineno :]).strip()
        title = f"# {len(sections) + 1}. {mod}.py\n"
        title += "\n".join("# " + line if line else "#" for line in doc.splitlines())
        sections.append(title + "\n\n\n" + source)
    header = HEADER + "\n".join(sorted(imports)) + "\n"
    header += "\n".join(
        f"from {mod} import {', '.join(sorted(items))}"
        for mod, items in sorted(modules.items())
    )
    result = "\n\n\n".join([header, *sections]) + "\n"
    compile(result, str(OUT), "exec")
    OUT.parent.mkdir(exist_ok=True, parents=True)
    OUT.write_text(result)
    print(OUT)


if __name__ == "__main__":
    main()
