"""Build the files for journal submission from manuscript.md.

Writes, in manuscript/submission/ (not versioned): the main document in Word
without embedded figures and with the figure legends at the end, the
supplement and the cover letter in Word, and each figure as NunezFigN.pdf and
.png. Run from the repository root:  python3 manuscript/build-submission.py
"""
import pathlib
import re
import shutil
import subprocess

here = pathlib.Path(__file__).resolve().parent
out = here / "submission"
out.mkdir(exist_ok=True)

text = (here / "manuscript.md").read_text(encoding="utf-8")
text, n = re.subn(r"^Preprint, version \d+, .*\n", "", text, flags=re.M)
assert n == 1, "preprint line not found"

figures = re.findall(r"^!\[Figure (\d)\]\(figures/([\w-]+)\.png\)\n", text, flags=re.M)
assert [f[0] for f in figures] == list("123456"), figures
text = re.sub(r"^!\[Figure \d\]\(figures/[\w-]+\.png\)\n\n", "", text, flags=re.M)

legends = []
def take(match):
    legends.append(match.group(0).strip())
    return ""
text, n = re.subn(r"^\*\*Figure \d\. .*?\n\n", take, text, flags=re.M | re.S)
assert n == 6, n
marker = "---\n\n## References"
assert text.count(marker) == 1
text = text.replace(marker, "## Figure legends\n\n" + "\n\n".join(legends) + "\n\n" + marker)

main = out / "manuscript-submission.md"
main.write_text(text, encoding="utf-8")
def word(source, target):
    subprocess.run(["pandoc", str(source), "-o", str(out / target), "--from", "markdown"], check=True)
word(main, "NunezManuscript.docx")
word(here / "supplement.md", "NunezSupplement.docx")
word(here / "cover-letter.md", "NunezCoverLetter.docx")
word(here / "alt-text.md", "NunezAltText.docx")
main.unlink()
for number, name in figures:
    for ext in ("pdf", "png"):
        shutil.copyfile(here / "figures" / f"{name}.{ext}", out / f"NunezFig{number}.{ext}")
print(sorted(p.name for p in out.iterdir()))
