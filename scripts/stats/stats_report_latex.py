"""Statistical study: prepare the LaTeX report folder (results/stats/report/latex/, git-ignored).

What it does
    1. copies every figure of parts 1-4 into latex/figures/ as p<part>_<name>.png (the names report.tex uses);
    2. checks report.tex without compiling it (there is no local LaTeX installation): every \\includegraphics
       file exists, braces and \\begin/\\end are balanced, labels are unique, every \\ref / \\eqref has a label,
       no placeholder is left, no non-ASCII character (pdfLaTeX + inputenc would need it declared);
    3. zips the folder (report_latex.zip) for an upload to Overleaf.
Run: python scripts/stats/stats_report_latex.py
"""
from __future__ import annotations

import re
import shutil
import sys
import zipfile

from stats_common import STATS_DIR

LATEX = STATS_DIR / "report" / "latex"
PLACEHOLDERS = ["PARTFOURSUMMARY", "PARTFOURBODY", "PARTFOURANSWER", "EXACTCHANGE"]


def main() -> int:
    sys.stdout.reconfigure(encoding="utf-8")
    fig_dir = LATEX / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    n = 0
    for k in (1, 2, 3, 4):
        for f in sorted((STATS_DIR / f"part{k}").glob("fig*.png")):
            shutil.copy2(f, fig_dir / f"p{k}_{f.name}")
            n += 1
    print(f"copied {n} figures to {fig_dir}")
    tex = (LATEX / "report.tex").read_text(encoding="utf-8")
    body = re.sub(r"(?<!\\)%.*", "", tex)                      # drop comments
    problems = []
    for g in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", body):
        if not (fig_dir / g).exists():
            problems.append(f"missing figure {g}")
    if body.count("{") - body.count("\\{") != body.count("}") - body.count("\\}"):
        problems.append(f"unbalanced braces: {body.count('{')} open, {body.count('}')} close")
    for env in set(re.findall(r"\\begin\{(\w+\*?)\}", body)):
        if body.count(f"\\begin{{{env}}}") != body.count(f"\\end{{{env}}}"):
            problems.append(f"unbalanced environment {env}")
    labels = re.findall(r"\\label\{([^}]+)\}", body)
    dup = {l for l in labels if labels.count(l) > 1}
    if dup:
        problems.append(f"duplicate labels {sorted(dup)}")
    for r in set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", body)):
        if r not in labels:
            problems.append(f"undefined reference {r}")
    for p in PLACEHOLDERS:
        if p in body:
            problems.append(f"placeholder left: {p}")
    bad = sorted({c for c in body if ord(c) > 127})
    if bad:
        problems.append(f"non-ASCII characters: {''.join(bad)}")
    if body.count("$") % 2:
        problems.append("odd number of $")
    zpath = STATS_DIR / "report" / "report_latex.zip"
    with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
        z.write(LATEX / "report.tex", "report.tex")
        for f in sorted(fig_dir.glob("*.png")):
            z.write(f, f"figures/{f.name}")
    print(f"wrote {zpath}")
    print("checks: " + ("all passed" if not problems else "\n  " + "\n  ".join(problems)))
    return 1 if problems else 0


if __name__ == "__main__":
    raise SystemExit(main())
