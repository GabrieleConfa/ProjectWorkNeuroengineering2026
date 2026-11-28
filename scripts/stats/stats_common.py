"""Shared helpers of the statistical study (scripts/stats/): paths, data loading, figure style, Excel output.

The study has four parts (results in results/stats/, git-ignored):
    part 1  every quantity the solved 3D model gives per contact (stats_part1_*)
    part 2  toy experiments: other generated patients and other pierce probabilities (stats_part2_*)
    part 3  activation study with the MRG fibre model in NEURON (stats_part3_*)
    part 4  multi-contact patterns bounded by the safe charge per contact (stats_part4_*)
    plus the error budget (stats_uncertainty.py) and the report builders (stats_report_html.py, _latex.py)
This module holds what they share, so that every workbook and every figure looks the same:
    - ROOT / STATS_DIR and the loaders of the reference model (fibre profiles, viewer geometry);
    - set_style(): large fonts, thin grid, colour-blind-safe colours, 200 dpi;
    - activating_function(): the second difference of the potential along the fibre lines;
    - write_workbook(): one .xlsx per part with a README sheet (what every sheet and column means, with
      units), bold frozen headers and column widths fitted to the content.
SI units inside the code; the column names carry the reporting unit (uA, nC, kOhm, V/m^2 per uA, ...).
"""
from __future__ import annotations

import json
from pathlib import Path

import h5py
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")                     # figures are only written to files
import matplotlib.pyplot as plt          # noqa: E402

ROOT = Path(__file__).resolve().parents[2]
STATS_DIR = ROOT / "results" / "stats"
PATIENT = "UA01"
H5_PATH = ROOT / "results" / "block" / f"{PATIENT}_fibre_profiles.h5"
GEOMETRY_JS = ROOT / "results" / "viewer" / PATIENT / "geometry.js"
# Okabe-Ito colour-blind-safe palette, used for categories everywhere
OKABE_ITO = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#000000"]
FASCICLE_CMAP = "tab10"                   # 10 fascicles -> 10 distinct colours


def set_style() -> None:
    """Readable figures: 13 pt text, 15 pt titles, light grid, tight layout, 200 dpi when saved."""
    plt.rcParams.update({
        "font.size": 13, "axes.titlesize": 15, "axes.labelsize": 13, "xtick.labelsize": 12,
        "ytick.labelsize": 12, "legend.fontsize": 11, "axes.grid": True, "grid.alpha": 0.3,
        "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 100, "savefig.dpi": 200,
        "savefig.bbox": "tight", "axes.prop_cycle": matplotlib.cycler(color=OKABE_ITO),
    })


def text_overlaps(fig, min_px: float = 0.0) -> list[str]:
    """Pairs of texts of a figure whose bounding boxes overlap (titles, axis labels, tick labels, annotations,
    legends, suptitle). Two boxes count as overlapping when they intersect by more than min_px in both
    directions (display pixels at the figure dpi). Used by save() to catch unreadable figures automatically.
    """
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = []                                          # (name, bbox)

    def add(t, name):
        if t is not None and t.get_visible() and t.get_text().strip():
            items.append((name, t.get_window_extent(r)))

    for t in fig.texts:
        add(t, f"figure text '{t.get_text()[:30]}'")
    for k, ax in enumerate(fig.axes):
        if not ax.get_visible() or not ax.axison and not ax.texts:
            continue
        add(ax.title, f"ax{k} title")
        add(ax._left_title, f"ax{k} left title")
        add(ax.xaxis.label, f"ax{k} xlabel")
        add(ax.yaxis.label, f"ax{k} ylabel")
        for t in ax.texts:
            add(t, f"ax{k} text '{t.get_text()[:25]}'")
        for axis, nm in ((ax.xaxis, "xtick"), (ax.yaxis, "ytick")):
            for t in axis.get_ticklabels():
                lo, hi = sorted(axis.get_view_interval())
                if lo - 1e-9 <= _tick_pos(t, axis) <= hi + 1e-9:   # labels outside the view are not drawn
                    add(t, f"ax{k} {nm} '{t.get_text()}'")
        leg = ax.get_legend()
        if leg is not None and leg.get_visible():
            items.append((f"ax{k} legend", leg.get_window_extent(r)))
    for leg in fig.legends:
        items.append(("figure legend", leg.get_window_extent(r)))
    out = []
    for i in range(len(items)):
        for j in range(i + 1, len(items)):
            (ni, a), (nj, b) = items[i], items[j]
            dx = min(a.x1, b.x1) - max(a.x0, b.x0)
            dy = min(a.y1, b.y1) - max(a.y0, b.y0)
            if dx > min_px and dy > min_px:
                out.append(f"{ni}  x  {nj}")
    return out


def _tick_pos(t, axis) -> float:
    """Data position of a tick label (x for the x axis, y for the y axis)."""
    x, y = t.get_position()
    return x if axis.axis_name == "x" else y


def save(fig, path: Path) -> Path:
    """Save a figure (PNG, 200 dpi) and close it; prints a warning for every pair of overlapping texts."""
    path.parent.mkdir(parents=True, exist_ok=True)
    for o in text_overlaps(fig):
        print(f"OVERLAP in {path.name}: {o}", flush=True)
    fig.savefig(path)
    plt.close(fig)
    return path


def load_profiles(h5_path: Path = H5_PATH) -> dict:
    """FEM potential along every fibre line for 1 A on every contact (scripts/export_block_profiles.m).

    Returns z_m (nZ), V (contacts x fibres x nZ, V per A), contact (ids), contact_z_m, x_m, y_m, fascicle.
    """
    with h5py.File(h5_path, "r") as f:
        return {"z_m": f["z_m"][:].ravel(), "V": f["V_perA"][:].astype(np.float64),
                "contact": f["contact_id"][:].ravel().astype(int), "contact_z_m": f["contact_z_m"][:].ravel(),
                "x_m": f["x_m"][:].ravel(), "y_m": f["y_m"][:].ravel(),
                "fascicle": f["fascicle"][:].ravel().astype(int), "source": f.attrs["source"]}


def load_geometry(js_path: Path = GEOMETRY_JS) -> dict:
    """The exported viewer geometry (nerve, fascicle outlines, contacts) of the reference patient."""
    s = js_path.read_text(encoding="utf-8")
    return json.loads(s[s.index("(") + 1: s.rindex(")")])


def activating_function(V: np.ndarray, z_m: np.ndarray, spacing_m: float, cathodic: bool = True) -> np.ndarray:
    """Activating function along the fibres, second difference over one internode [V/m^2 per A].

    V: (..., nZ) potential for +1 A sampled at z_m (uniform step). AF(z) = (V(z-d) - 2 V(z) + V(z+d)) / d^2
    with d = spacing_m (the node spacing of the fibre: every node position is evaluated, as if the fibre
    could have its nodes anywhere). For a cathodic pulse the potential flips sign, so AF_cathodic = -AF:
    positive values = depolarisation (the fibre is pushed towards firing). The first and last d have NaN.
    """
    step = z_m[1] - z_m[0]
    m = int(round(spacing_m / step))
    out = np.full(V.shape, np.nan)
    out[..., m:-m] = (V[..., :-2 * m] - 2 * V[..., m:-m] + V[..., 2 * m:]) / (m * step) ** 2
    return -out if cathodic else out


def write_workbook(path: Path, sheets: dict, readme: list) -> Path:
    """Write an .xlsx: a README sheet first, then one sheet per DataFrame (bold frozen header, fitted widths).

    sheets  {sheet name: DataFrame}; readme  list of (item, description) rows shown in the README sheet.
    """
    from openpyxl.styles import Alignment, Font, PatternFill

    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame(readme, columns=["item", "description"]).to_excel(xw, sheet_name="README", index=False)
        for name, df in sheets.items():
            df.to_excel(xw, sheet_name=name[:31], index=isinstance(df.index, pd.MultiIndex) or df.index.name is not None)
        for ws in xw.book.worksheets:
            ws.freeze_panes = "B2" if ws.title != "README" else "A2"
            for c in ws[1]:
                c.font = Font(bold=True, color="FFFFFF")
                c.fill = PatternFill("solid", fgColor="1F4E79")
                c.alignment = Alignment(wrap_text=True, vertical="center")
            for col in ws.columns:
                width = max(len(str(c.value)) if c.value is not None else 0 for c in col[:200])
                ws.column_dimensions[col[0].column_letter].width = min(max(10, width + 2), 110 if ws.title == "README" else 45)
            if ws.title == "README":
                for row in ws.iter_rows(min_row=2):
                    row[1].alignment = Alignment(wrap_text=True, vertical="top")
            else:
                for row in ws.iter_rows(min_row=2):     # 4 significant digits on screen; full precision stored
                    for c in row:
                        if isinstance(c.value, float):
                            a = abs(c.value)
                            c.number_format = "0.00E+00" if 0 < a < 0.01 else ("0.000" if a < 1000 else "0")
    return path
