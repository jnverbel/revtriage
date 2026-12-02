"""Arma supplement.md: la plantilla escrita a mano (supplement-template.md) con
las tablas que genera analysis/44-manuscript-figures-rule.R.

Uso, desde la raíz del repositorio:  python3 manuscript-03/build-supplement.py
"""
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
generated = (HERE / "tables-generated.md").read_text()
calibration = (HERE / "calibration-tables.md").read_text().strip()

# Bloques de tables-generated.md: cada uno empieza con una línea en negrita.
blocks, title = {}, None
order = []
for line in generated.splitlines():
    if line.startswith("**"):
        title = line.strip("*")
        while title in blocks:
            title += " (2)"
        blocks[title] = []
        order.append(title)
    elif title is not None:
        blocks[title].append(line)


def block(start: str, nth: int = 0) -> list[str]:
    hits = [t for t in order if t.startswith(start)]
    return blocks[hits[nth]]


def after(start: str) -> list[str]:
    """El bloque «The same on the validation set» que sigue al que empieza por `start`."""
    i = next(i for i, t in enumerate(order) if t.startswith(start))
    assert order[i + 1].startswith("The same on the validation set"), order[i + 1]
    return blocks[order[i + 1]]


def text(lines: list[str]) -> str:
    return "\n".join(lines).strip()


def tables(lines: list[str]) -> list[str]:
    """Separa un bloque en sus tablas (grupos de líneas seguidas)."""
    return [t for t in re.split(r"\n\s*\n", text(lines)) if t.strip()]


PI = {"pi_wald": "Normal multiplier, Wald-type error", "pi_hk": "t multiplier, HKSJ error",
      "pi_cochrane": "Decision tree"}


def rename_pi(table: str) -> str:
    for key, label in PI.items():
        table = table.replace(f"| {key} |", f"| {label} |")
    return table


sim = block("Table (generated). Simulation study.")
outside = next(l for l in sim if l.startswith("scenarios outside 3 points"))
names = {"null": "exactly null effect", "bigger": "new studies four times larger", "reversal": "new studies reverse the effect",
         "base": "model holds", "drift": "effect drifts towards the null", "pub_bias": "selected baselines"}
items = []
for item in outside.split(": ", 1)[1].split("; "):
    kind, k, i2, m, gap = re.fullmatch(r"(\w+) k=(\d+) I2=([\d.]+) m=(\d+) ([+-][\d.]+)", item).groups()
    items.append(f"| {names[kind].capitalize()} | {k} | {i2} | {m} | {gap} |")
sim_outside = "\n".join(["| Mechanism | Existing studies | True $I^2$ | New studies | Mean predicted minus observed |",
                         "|---|---|---|---|---|"] + items)

flow_lines = [l for l in block("Table 7 (generated)") if re.match(r"^  \S.*\d+\s+\d+$", l)]
assert len(flow_lines) == 5, flow_lines
flow = ["| What became of the pair | Final-set reviews | Validation reviews |", "|---|---|---|"]
labels = {"cases": "Gave cases", "a version without meta-analyses of interventions": "A version without meta-analyses of interventions",
          "analyses matched, none with a usable new study": "Analyses matched, none with a usable new study",
          "file not obtained or not recognised": "File not obtained or version not recognised",
          "no analysis matched": "No analysis matched"}
for l in flow_lines:
    label, final, validation = re.fullmatch(r"\s+(.*?)\s+(\d+)\s+(\d+)", l).groups()
    flow.append(f"| {labels[label]} | {final} | {validation} |")

analyses_validation = tables(after("Table 5 (generated)"))
fill = {
    "sim_events": "**Table S1. Simulation study, other events: mean predicted minus observed / worst scenario / AUC, by mechanism (18 scenarios each, 1 or 3 new studies).**\n\n"
                  + tables(block("Table (generated). Simulation study, other events"))[0],
    "sim_outside": sim_outside,
    "validation_useful": "**Table S2. Share of all status changes captured when only a share of the portfolio is updated: validation set.**\n\n"
                         + tables(after("Table 3 (generated)"))[0],
    "validation_sensitivity": "**Table S3. Sensitivity analyses, validation set, primary analysis.**\n\n"
                              + "\n\n".join(tables(after("Table 4 (generated)"))),
    "validation_analyses": "**Table S4. The four analyses and the prediction interval, validation set. The outcome with DerSimonian-Laird and HKSJ in every analysis was known before registration.**\n\n"
                           + analyses_validation[0] + "\n\n" + rename_pi(analyses_validation[1]),
    "final_pi": rename_pi(tables(block("Table 5 (generated)"))[1]),
    "calibration": calibration,
    "pairs_flow": "\n".join(flow),
    "oot_all": "**Table S5. The 2019 analysis against the later version: the four analyses, both outcomes, the two sets together and each apart.**\n\n"
               + tables(block("Table (generated). Out-of-time, every analysis"))[0],
    "pairs_all": "**Table S6. Pairs of versions both published after 2019: the four analyses and both outcomes.**\n\n"
                 + tables(block("Table (generated). Pairs after 2019, every analysis"))[0],
    "effect_other": "**Validation reviews.**\n\n" + text(block("Validation reviews.")) + "\n\n**Development reviews (seen before registration).**\n\n"
                    + text(block("Development reviews.")),
}
out = (HERE / "supplement-template.md").read_text()
for key, value in fill.items():
    assert out.count(f"<<{key}>>") == 1, key
    out = out.replace(f"<<{key}>>", value)
assert "<<" not in out
(HERE / "supplement.md").write_text(out)
print("supplement.md escrito:", len(out.split()), "palabras")
