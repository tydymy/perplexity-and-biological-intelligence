"""Assemble scoped/REPORT.md from scoped/REPORT.template.md and the markdown fragments rendered
by 40_report_tables.py ({{md:<name>}} markers). No number in a table is typed by hand."""
import re
from lib import OUT, HERE

t = (HERE / "REPORT.template.md").read_text()


def sub(m):
    f = OUT / "md" / f"{m.group(1)}.md"
    return f.read_text() if f.exists() else f"*(table `{m.group(1)}` not available)*\n"


(HERE / "REPORT.md").write_text(re.sub(r"\{\{md:([A-Za-z0-9_]+)\}\}", sub, t))
print("REPORT.md written,", len(t.splitlines()), "template lines")
