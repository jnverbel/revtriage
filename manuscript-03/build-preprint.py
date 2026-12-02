"""Build the PDF files of the preprint from the Markdown sources.

Writes, in manuscript-03/preprint/ (not versioned), the manuscript and the
supplement in English and in Spanish. Each is compiled to HTML with pandoc and
printed to PDF with the Chromium that Playwright installs (never the
browser of the system).

Run from the repository root:  python3 manuscript-03/build-preprint.py
It stops while manuscript.md is still marked as a draft; --draft builds the
files anyway, to look at them.
"""
import pathlib
import re
import subprocess
import sys

VERSION = 1
draft = "--draft" in sys.argv[1:]
here = pathlib.Path(__file__).resolve().parent
out = here / "preprint"
style = here.parent / "manuscript" / "style.css"

FILES = {
    "manuscript.md": f"nunez-2026-revtriage-reml-preprint-v{VERSION}.pdf",
    "supplement.md": f"nunez-2026-revtriage-reml-supplement-v{VERSION}.pdf",
    "manuscript-es.md": f"nunez-2026-revtriage-reml-preprint-v{VERSION}-es.pdf",
    "supplement-es.md": f"nunez-2026-revtriage-reml-suplemento-v{VERSION}-es.pdf",
}

state = {}
for name in ("manuscript.md", "manuscript-es.md"):
    lines = (here / name).read_text(encoding="utf-8").splitlines()
    found = re.findall(r"(?:Draft|Borrador|Preprint), [^.]*\.", "\n".join(lines[:12]))
    assert len(found) == 1, (name, found)
    state[name] = found[0]
wanted = rf"Preprint, versi[oó]n {VERSION}, "
pending = [f"{n}: {s}" for n, s in state.items() if not re.match(wanted, s)]
if pending and not draft:
    sys.exit("Not ready to publish, still marked as: " + "; ".join(pending))

shells = sorted(
    (pathlib.Path.home() / "Library/Caches/ms-playwright").glob(
        "chromium_headless_shell-*/chrome-headless-shell-*/chrome-headless-shell"),
    key=lambda p: int(p.parts[-3].rsplit("-", 1)[1]))
if not shells:
    sys.exit("Playwright's Chromium is missing: npx playwright install chromium")

out.mkdir(exist_ok=True)
for source, target in FILES.items():
    text = (here / source).read_text(encoding="utf-8")
    title = re.match(r"# (.+)", text).group(1)
    html = out / (pathlib.Path(source).stem + ".html")
    subprocess.run(
        ["pandoc", source, "-o", str(html), "--standalone", "--embed-resources",
         "--math-method=mathml", "--metadata", f"pagetitle={title}", "--css", str(style),
         "--css", str(here / "preprint.css")],
        cwd=here, check=True)
    subprocess.run(
        [str(shells[-1]), "--headless", "--no-pdf-header-footer",
         f"--print-to-pdf={out / target}", html.as_uri()],
        check=True, capture_output=True)
    html.unlink()
    assert (out / target).stat().st_size > 20_000, target
print(sorted(p.name for p in out.iterdir()))
if pending:
    print("DRAFT, still marked as: " + "; ".join(pending))
