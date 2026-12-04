"""Render README.md and fig_dreg.png into report.pdf (reportlab; no LaTeX on the host)."""
import os, re
from reportlab.lib.pagesizes import A4, landscape
from reportlab.platypus import SimpleDocTemplate, Paragraph, Spacer, Image, Table, TableStyle, Preformatted
from reportlab.lib.styles import getSampleStyleSheet
from reportlab.lib import colors
here = os.path.dirname(os.path.abspath(__file__))
ss = getSampleStyleSheet()
def inline(s):
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = re.sub(r"`(.+?)`", r"<font face='Courier'>\1</font>", s)
    return s
story, table = [], []
for line in open(os.path.join(here, "README.md")):
    line = line.rstrip("\n")
    if line.startswith("|"):
        if not re.match(r"^\|[-:| ]+\|$", line):
            table.append([Paragraph(inline(c.strip()), ss["BodyText"]) for c in line.strip("|").split("|")])
        continue
    if table:
        t = Table(table, repeatRows=1)
        t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.3, colors.grey), ("FONTSIZE", (0, 0), (-1, -1), 7),
                               ("VALIGN", (0, 0), (-1, -1), "TOP")]))
        story += [t, Spacer(1, 6)]; table = []
    if line.startswith("!["):
        story += [Image(os.path.join(here, "fig_dreg.png"), width=760, height=155), Spacer(1, 6)]
    elif line.startswith("# "):
        story.append(Paragraph(inline(line[2:]), ss["Title"]))
    elif line.startswith("## "):
        story.append(Paragraph(inline(line[3:]), ss["Heading2"]))
    elif line.startswith("- "):
        story.append(Paragraph("• " + inline(line[2:]), ss["BodyText"]))
    elif line.strip():
        story.append(Paragraph(inline(line), ss["BodyText"]))
SimpleDocTemplate(os.path.join(here, "report.pdf"), pagesize=landscape(A4), leftMargin=36, rightMargin=36,
                  topMargin=30, bottomMargin=30).build(story)
print("wrote report.pdf")
