"""Concatenate the report template parts into scoped/REPORT.template.md and apply the narrative
fills (scoped/template_fills.json: placeholder -> text). Then run 41_build_report.py."""
import json
from lib import HERE
def R(n): return (HERE / n).read_text().rstrip() + "\n\n"
head = R("template_part1_head.md").replace("__VERDICT_TABLE__", R("template_verdict.md").rstrip())
partA = R("template_part1b_partA.md").replace("__PARTA_READING__", R("template_partA_reading.md").rstrip())
prot = R("template_part2b_protein.md").replace("__PROTEIN_READING__", R("template_protein_reading.md").rstrip())
t = head + partA + R("template_prespec.md") + R("template_part2_layers.md") + prot + R("template_part3_tail.md")
f = HERE / "template_fills.json"
if f.exists():
    for k, v in json.loads(f.read_text()).items():
        assert k in t, k
        t = t.replace(k, v)
import re
left = sorted(set(re.findall(r"__[A-Z_0-9]+__", t)))
print("unfilled placeholders:", left)
(HERE / "REPORT.template.md").write_text(t)
