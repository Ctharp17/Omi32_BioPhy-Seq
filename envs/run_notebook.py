#!/usr/bin/env python3
"""
Execute a notebook in place, recording stdout, last-expression results, and figures.

Cells run in a single in-process namespace with the notebook's directory as the working
directory, rather than through a Jupyter kernel. Kernel startup is unavailable in the
environment these notebooks were run from, and `jupyter nbconvert --execute` failed there
by leaving stale outputs in place instead of erroring.

Line magics and shell escapes are skipped. Any cell error aborts the run.

This is the single shared copy; every caller points here. The notebook is rewritten in place
with fresh outputs.
Needs `nbformat` in the env it runs under (present in BioPhy-Seq, Tharp-et-al-2026 and
structural-analysis). Run with MPLBACKEND=Agg.

Usage: python run_notebook.py <notebook.ipynb> [more.ipynb ...]
"""

import ast
import base64
import io
import os
import sys
import traceback
from contextlib import redirect_stdout
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import nbformat  # noqa: E402


def strip_magics(source: str) -> str:
    kept = []
    for line in source.split("\n"):
        stripped = line.lstrip()
        if stripped.startswith(("%", "!", "?")):
            kept.append("pass  # " + stripped)
        else:
            kept.append(line)
    return "\n".join(kept)


def capture_figures():
    outputs = []
    for num in plt.get_fignums():
        fig = plt.figure(num)
        buf = io.BytesIO()
        fig.savefig(buf, format="png", dpi=110, bbox_inches="tight")
        outputs.append(
            nbformat.v4.new_output(
                "display_data",
                data={"image/png": base64.b64encode(buf.getvalue()).decode()},
                metadata={},
            )
        )
        plt.close(fig)
    return outputs


def run_cell(source: str, namespace: dict):
    """Run one cell; return (outputs, ok)."""
    outputs = []
    code = strip_magics(source)
    if not code.strip():
        return outputs, True

    tree = ast.parse(code)
    tail_expr = None
    if tree.body and isinstance(tree.body[-1], ast.Expr):
        tail_expr = ast.Expression(tree.body.pop().value)

    buf = io.StringIO()
    try:
        with redirect_stdout(buf):
            if tree.body:
                exec(compile(tree, "<cell>", "exec"), namespace)
            result = (
                eval(compile(tail_expr, "<cell>", "eval"), namespace)
                if tail_expr is not None
                else None
            )
    except Exception:
        text = buf.getvalue()
        if text:
            outputs.append(nbformat.v4.new_output("stream", name="stdout", text=text))
        outputs.append(
            nbformat.v4.new_output(
                "error",
                ename=sys.exc_info()[0].__name__,
                evalue=str(sys.exc_info()[1]),
                traceback=traceback.format_exc().split("\n"),
            )
        )
        return outputs, False

    text = buf.getvalue()
    if text:
        outputs.append(nbformat.v4.new_output("stream", name="stdout", text=text))
    outputs.extend(capture_figures())
    if result is not None:
        outputs.append(
            nbformat.v4.new_output(
                "execute_result",
                data={"text/plain": repr(result)},
                metadata={},
                execution_count=None,
            )
        )
    return outputs, True


def run(path: Path) -> None:
    nb = nbformat.read(path, as_version=4)
    namespace = {"__name__": "__main__", "__file__": str(path)}

    # Clear first, so a cell that never runs cannot keep outputs from an earlier run.
    for cell in nb.cells:
        if cell.cell_type == "code":
            cell.outputs = []
            cell.execution_count = None

    cwd = Path.cwd()
    os.chdir(path.parent)
    count = 0
    failed = None
    try:
        for cell in nb.cells:
            if cell.cell_type != "code":
                continue
            count += 1
            outputs, ok = run_cell(cell.source, namespace)
            cell.outputs = outputs
            cell.execution_count = count
            if not ok:
                failed = count
                break
    finally:
        os.chdir(cwd)
        nbformat.write(nb, path)

    n_code = sum(1 for c in nb.cells if c.cell_type == "code")
    if failed is not None:
        raise RuntimeError(f"{path.name}: cell {failed} raised; see notebook outputs")
    print(f"{path.name}: executed {count}/{n_code} code cells")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    for arg in sys.argv[1:]:
        run(Path(arg).resolve())
