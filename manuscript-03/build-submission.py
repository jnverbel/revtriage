"""Build the files for journal submission from manuscript.md.

Writes, in manuscript-03/submission/ (not versioned): the main document in
Word without embedded figures, with the figure legends at the end and each
table on its own page after the references, the supplement, the cover letter
and the alternative text in Word, and each figure as NunezFigN.pdf and .png.

Run from the repository root:  python3 manuscript-03/build-submission.py
It stops while the cover letter or the manuscript still hold a placeholder in
square brackets or the line that marks the text as a draft; --draft builds the
files anyway, to look at them.
"""
import pathlib
import re
import shutil
import subprocess
import sys

draft = "--draft" in sys.argv[1:]
here = pathlib.Path(__file__).resolve().parent
out = here / "submission"

text = (here / "manuscript.md").read_text(encoding="utf-8")
letter = (here / "cover-letter.md").read_text(encoding="utf-8")

# Citations are numbers in square brackets; a placeholder holds a letter.
pending = re.findall(r"\[[^\]\n]*[A-Za-z][^\]\n]*\](?!\()", letter)
pending += re.findall(r"^Draft, .*$", text, flags=re.M)
if pending and not draft:
    sys.exit("Not ready to submit, still pending: " + "; ".join(pending))

text, n = re.subn(r"^(?:Draft|Preprint, version \d+), .*\n\n?", "", text, flags=re.M)
assert n == 1, "line with the state of the text not found"

figures = re.findall(r"^!\[Figure (\d)\]\(figures/([\w-]+)\.png\)\n", text, flags=re.M)
assert [f[0] for f in figures] == list("123456"), figures
text = re.sub(r"^!\[Figure \d\]\(figures/[\w-]+\.png\)\n\n", "", text, flags=re.M)

legends = []
def take(match):
    legends.append(match.group(0).strip())
    return ""
text, n = re.subn(r"^\*\*Figure \d\. .*?\n\n", take, text, flags=re.M | re.S)
assert n == 6, n

# The journal wants every table on its own page after the reference list.
tables = []
def take_table(match):
    tables.append(match.group(0).strip())
    return ""
text, n = re.subn(r"^\*\*Table \d\. (?:(?!\*\*)[\s\S])*\*\*\n\n(?:\|.*\n)+\n?", take_table, text, flags=re.M)
assert n == 8, n
assert not re.search(r"^\|", text, flags=re.M), "a table was left in the main text"
assert not re.search(r"^!\[", text, flags=re.M), "a figure was left in the main text"

PAGE = '```{=openxml}\n<w:p><w:r><w:br w:type="page"/></w:r></w:p>\n```'
marker = "---\n\n## References"
assert text.count(marker) == 1
text = text.replace(marker, "## Figure legends\n\n" + "\n\n".join(legends) + "\n\n" + marker)
text = text.rstrip() + "\n\n" + "".join(PAGE + "\n\n" + t + "\n\n" for t in tables)

out.mkdir(exist_ok=True)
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
if pending:
    print("DRAFT, still pending: " + "; ".join(pending))
