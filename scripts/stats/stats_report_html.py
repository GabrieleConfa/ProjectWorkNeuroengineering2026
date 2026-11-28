"""Statistical study: turn the report (results/stats/report/report.md) into one self-contained HTML file.

The Markdown report is written by hand from the spreadsheets of parts 1-4. This script converts it with
python-markdown (tables, header ids) and embeds every figure it references as a base64 data URI, so
report.html can be opened, mailed or archived alone. Both files are versioned with the results.
Run: python scripts/stats/stats_report_html.py
"""
from __future__ import annotations

import base64
import re
from pathlib import Path

import markdown

REPORT_DIR = Path(__file__).resolve().parents[2] / "results" / "stats" / "report"

CSS = """
:root { --fg: #1d232a; --muted: #5b6672; --line: #d9dee3; --bg: #ffffff; --accent: #0b5cad; --code: #f3f5f7; }
@media (prefers-color-scheme: dark) {
  :root { --fg: #e4e8ec; --muted: #a3adb8; --line: #3a424b; --bg: #15191d; --accent: #7cb4f0; --code: #222830; }
  img { background: #fff; }
}
body { background: var(--bg); color: var(--fg); font: 16px/1.55 system-ui, -apple-system, "Segoe UI", sans-serif;
       max-width: 980px; margin: 0 auto; padding: 24px 16px 80px; }
h1 { font-size: 1.9em; margin-bottom: 0.2em; }
h2 { margin-top: 2.2em; padding-bottom: 0.25em; border-bottom: 1px solid var(--line); }
h3 { margin-top: 1.6em; }
a { color: var(--accent); }
em { color: var(--muted); }
table { border-collapse: collapse; margin: 1em 0; font-size: 0.93em; display: block; overflow-x: auto; }
th, td { border: 1px solid var(--line); padding: 5px 10px; text-align: left; vertical-align: top; }
th { background: var(--code); }
code { background: var(--code); padding: 1px 4px; border-radius: 3px; font-size: 0.9em; }
img { max-width: 100%; height: auto; display: block; margin: 1.2em auto; border: 1px solid var(--line); border-radius: 4px; }
p:has(> img) { margin: 0; }
"""


def embed_images(html: str, base: Path) -> str:
    """Replace every <img src="relative/path.png"> by a data URI of that file."""
    def repl(m: re.Match) -> str:
        path = (base / m.group(1)).resolve()
        if not path.is_file():
            raise FileNotFoundError(f"figure referenced by the report not found: {path}")
        data = base64.b64encode(path.read_bytes()).decode("ascii")
        return f'src="data:image/png;base64,{data}"'
    return re.sub(r'src="([^"]+\.png)"', repl, html)


def main() -> None:
    md_text = (REPORT_DIR / "report.md").read_text(encoding="utf-8")
    body = markdown.markdown(md_text, extensions=["tables", "toc", "sane_lists"])
    body = embed_images(body, REPORT_DIR)
    title = re.search(r"^# (.+)$", md_text, re.M).group(1)
    html = (f'<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">'
            f"<title>{title}</title><style>{CSS}</style></head><body>\n{body}\n</body></html>\n")
    out = REPORT_DIR / "report.html"
    out.write_text(html, encoding="utf-8")
    print(f"wrote {out} ({out.stat().st_size / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()
