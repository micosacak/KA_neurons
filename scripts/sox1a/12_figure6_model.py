"""Figure 6: working model of KA′ and KA″ development (schematic; no data are read).

Writes pub/Figure6.svg and, if rsvg-convert (librsvg) is installed, pub/Figure6.pdf and a 600 dpi pub/Figure6.png.
Font: Liberation Sans (Arial metrics).
"""
import html

W, H = 1310, 920
BLUE_B, BLUE_F = "#8493B5", "#F2F5FA"
RED_B, RED_F = "#892B45", "#FBE4E9"
LFP_B, LFP_F = "#7E3F5F", "#F2DCE7"
GREY_F = "#F3F3F3"
FONT = "Liberation Sans"

P, PP = "′", "″"  # prime, double prime

out = []
def box(x, y, w, h, stroke, fill, sw=2.2):
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="13" ry="13" '
               f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')

def text(x, y, parts, size=24, anchor="start"):
    """parts: list of (string, style) with style in '', 'i', 'b', 'bi'."""
    spans = []
    for s, st in parts:
        a = []
        if "i" in st: a.append('font-style="italic"')
        if "b" in st: a.append('font-weight="700"')
        spans.append(f'<tspan {" ".join(a)}>{html.escape(s)}</tspan>')
    out.append(f'<text x="{x}" y="{y}" font-family="{FONT}" font-size="{size}" '
               f'text-anchor="{anchor}" fill="#111">{"".join(spans)}</text>')

def bullet(x, y, r=4.2):
    out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="#111"/>')

def arrow(x1, y1, x2, y2):
    out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="#222" '
               f'stroke-width="2" marker-end="url(#ah)"/>')

# --- top row --------------------------------------------------------------
box(60, 14, 342, 174, BLUE_B, BLUE_F)
text(231, 78, [("pMN progenitor", "b")], 31, "middle")
text(231, 114, [("(", ""), ("olig2", "i"), (")", "")], 24, "middle")
text(231, 150, [("precursors: ", ""), ("gata3", "i"), (", ", ""), ("tal1", "i")], 24, "middle")

box(920, 12, 343, 174, LFP_B, LFP_F)
text(1091, 76, [("lateral floor plate", "b")], 31, "middle")
text(1091, 112, [("(", ""), ("nkx2.2a/b", "i"), (")", "")], 24, "middle")
text(1091, 148, [("precursors: ", ""), ("gata2a", "i"), (", ", ""), ("tal2", "i")], 24, "middle")

box(486, 178, 339, 174, BLUE_B, GREY_F)
text(655, 217, [("in KA neurons:", "")], 22, "middle")
text(655, 258, [("shared TF core", "b")], 30, "middle")
text(655, 296, [("gata2a, gata3", "i"), (", ", ""), ("tal1", "i"), (", ", ""), ("tal2", "i")], 23, "middle")
text(655, 331, [("sox1a/b", "i"), (", ", ""), ("nkx6.1", "i"), (", ", ""), ("insm1a", "i")], 23, "middle")

# --- arrows into the subtype boxes -----------------------------------------
arrow(213, 208, 213, 434)
arrow(1108, 208, 1108, 434)
arrow(548, 358, 380, 437)
arrow(778, 358, 946, 437)

# --- KA' ------------------------------------------------------------------
box(60, 453, 562, 242, BLUE_B, BLUE_F)
text(93, 532, [("KA" + P, "b")], 31)
rows1 = [
    [("later maturation", "")],
    [("higher: ", ""), ("gata3", "i"), (", ", ""), ("sox1a/b", "i"), (", ", ""), ("her6", "i"), (", ", ""), ("smad1", "i")],
    [("early (1 dpf) only: ", ""), ("zbtb16b", "i"), (", ", ""), ("tcf21", "i")],
]
for i, r in enumerate(rows1):
    y = 571 + i * 37
    bullet(124, y - 8)
    text(150, y, r, 24)

# --- KA'' -----------------------------------------------------------------
box(700, 453, 563, 242, RED_B, RED_F)
text(733, 515, [("KA" + PP, "b")], 31)
rows2 = [
    [("earlier maturation", "")],
    [("retains ", ""), ("foxa2", "i"), (", ", ""), ("nkx2.2a/b", "i")],
    [("higher ", ""), ("id4", "i"), (" (from 2 dpf), co-varies", "")],
    [("with ", ""), ("tal1", "i"), (" and ", ""), ("gata2a", "i")],
]
for i, r in enumerate(rows2):
    y = 552 + i * 35
    if i < 3: bullet(765, y - 8)
    text(792, y, r, 24)

# --- output ---------------------------------------------------------------
arrow(270, 702, 336, 740)
arrow(1063, 706, 999, 742)
box(209, 755, 898, 155, "#111", "#FFFFFF", 2)
text(658, 795, [("shared: GABAergic (", ""), ("gad1b", "i"), (", ", ""), ("gad2", "i"), (", ", ""),
                ("slc32a1", "i"), ("), sensory (", ""), ("pkd2l1", "i"), (", ", ""), ("pkd1l2a", "i"), (")", "")], 23, "middle")
out.append(f'<rect x="268" y="828" width="330" height="54" rx="27" fill="{BLUE_F}" stroke="{BLUE_B}" stroke-width="2"/>')
text(433, 864, [("KA" + P + ": ", "b"), ("sst1.1", "i")], 24, "middle")
out.append(f'<rect x="718" y="828" width="330" height="54" rx="27" fill="{RED_F}" stroke="{RED_B}" stroke-width="2"/>')
text(883, 864, [("KA" + PP + ": ", "b"), ("urp1", "i"), (", ", ""), ("urp2", "i")], 24, "middle")

svg = f'''<svg xmlns="http://www.w3.org/2000/svg" xml:space="preserve" width="180mm" height="{180*H/W:.2f}mm" viewBox="0 0 {W} {H}">
<defs><marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
<path d="M0,0 L10,5 L0,10 z" fill="#222"/></marker></defs>
<rect width="{W}" height="{H}" fill="#FFFFFF"/>
{chr(10).join(out)}
</svg>'''
import os, shutil, subprocess
os.makedirs("pub", exist_ok=True)
open("pub/Figure6.svg", "w", encoding="utf-8").write(svg)
if shutil.which("rsvg-convert"):
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", "pub/Figure6.pdf", "pub/Figure6.svg"], check=True)
    subprocess.run(["rsvg-convert", "-w", "4252", "-b", "white", "-o", "pub/Figure6.png", "pub/Figure6.svg"], check=True)  # 180 mm at 600 dpi
else:
    print("rsvg-convert not found: convert pub/Figure6.svg to PDF with any SVG tool (e.g. Inkscape)")
print("ok")
