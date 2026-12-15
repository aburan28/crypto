#!/usr/bin/env python3
"""Deterministic visual record for the lineage-map round (cube-root goal 3).

Generates, from one geometry source:
  fig1_lineage_map.svg   explanatory diagram (vector)
  fig1_lineage_map.png   150 dpi raster (own rasterizer; this host has no
                         matplotlib/rsvg/imagemagick/pip/node)
  REPORT.pdf             report text pages (README.md, markdown-stripped)
                         + the diagram as native vector

All values in the diagram are producer measurements, [pcc:unverified].
Stdlib only. Fixed output bytes (no timestamps beyond a fixed creation date).
"""
import os
import struct
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
W, H = 1240, 920  # diagram canvas, units == px

# ---------------------------------------------------------------- palette
INK = "#111827"
GREY = "#6b7280"
RED = "#dc2626"
BLUE = "#2563eb"
GREEN = "#059669"
ORANGE = "#d97706"
GOLD = "#ca8a04"
F_DUP = "#e5e7eb"
F_UNIQA = "#dbeafe"
F_UNIQB = "#d1fae5"
F_COMP = "#fef3c7"
F_SUPER = "#fee2e2"
F_CUT = "#fef9c3"
F_BAR1 = "#93c5fd"
F_BAR2 = "#86efac"
F_BAR3 = "#fcd34d"

# ---------------------------------------------------------------- 5x7 font
FONT = {
    'A': [14,17,17,31,17,17,17], 'B': [30,17,17,30,17,17,30],
    'C': [14,17,16,16,16,17,14], 'D': [30,17,17,17,17,17,30],
    'E': [31,16,16,30,16,16,31], 'F': [31,16,16,30,16,16,16],
    'G': [14,17,16,23,17,17,15], 'H': [17,17,17,31,17,17,17],
    'I': [14,4,4,4,4,4,14],      'J': [7,2,2,2,2,18,12],
    'K': [17,18,20,24,20,18,17], 'L': [16,16,16,16,16,16,31],
    'M': [17,27,21,21,17,17,17], 'N': [17,25,25,21,19,19,17],
    'O': [14,17,17,17,17,17,14], 'P': [30,17,17,30,16,16,16],
    'Q': [14,17,17,17,21,18,13], 'R': [30,17,17,30,20,18,17],
    'S': [15,16,16,14,1,1,30],   'T': [31,4,4,4,4,4,4],
    'U': [17,17,17,17,17,17,14], 'V': [17,17,17,17,17,10,4],
    'W': [17,17,17,21,21,27,17], 'X': [17,17,10,4,10,17,17],
    'Y': [17,17,10,4,4,4,4],     'Z': [31,1,2,4,8,16,31],
    '0': [14,17,19,21,25,17,14], '1': [4,12,4,4,4,4,14],
    '2': [14,17,1,2,4,8,31],     '3': [31,2,4,2,1,17,14],
    '4': [2,6,10,18,31,2,2],     '5': [31,16,30,1,1,17,14],
    '6': [6,8,16,30,17,17,14],   '7': [31,1,2,4,8,8,8],
    '8': [14,17,17,14,17,17,14], '9': [14,17,17,15,1,2,12],
    ' ': [0,0,0,0,0,0,0],        '.': [0,0,0,0,0,12,12],
    ',': [0,0,0,0,12,4,8],       ':': [0,12,12,0,12,12,0],
    ';': [0,12,12,0,12,4,8],     '-': [0,0,0,31,0,0,0],
    '/': [1,1,2,4,8,16,16],      '=': [0,0,31,0,31,0,0],
    '(': [2,4,8,8,8,4,2],        ')': [8,4,2,2,2,4,8],
    '[': [14,8,8,8,8,8,14],      ']': [14,2,2,2,2,2,14],
    '+': [0,4,4,31,4,4,0],       '<': [2,4,8,16,8,4,2],
    '>': [8,4,2,1,2,4,8],        '*': [0,20,8,31,8,20,0],
    "'": [4,4,8,0,0,0,0],        '!': [4,4,4,4,4,0,4],
    '?': [14,17,1,6,4,0,4],      '#': [10,31,10,10,31,10,0],
    '&': [12,18,20,8,21,18,13],  '_': [0,0,0,0,0,0,31],
    '"': [10,10,0,0,0,0,0],      '|': [4,4,4,4,4,4,4],
    '%': [25,25,2,4,8,19,19],
}
CHAR_W, CHAR_H = 5, 7

def text_width(s, scale):
    return len(s) * (CHAR_W + 1) * scale - scale

def sanitize(s):
    out = []
    for ch in s:
        if ch in FONT:
            out.append(ch)
        elif ch.islower():
            out.append(ch.upper())
        elif ch in "—–":
            out.append('-')
        elif ch in "…":
            out.append('.')
        elif ch in "±":
            out.append('+')
        elif ch in "→":
            out.append('>')
        else:
            out.append('?')
    return ''.join(out)

# ---------------------------------------------------------------- diagram
def build_diagram():
    """Return (ops, texts). ops: geometric primitives; texts: labels."""
    ops, texts = [], []

    def rect(x, y, w, h, fill, stroke, sw=1):
        ops.append(('rect', x, y, w, h, fill, stroke, sw))

    def line(x1, y1, x2, y2, color, w=1, dash=None):
        ops.append(('line', x1, y1, x2, y2, color, w, dash))

    def arrow(x1, y1, x2, y2, color, w=2):
        ops.append(('arrow', x1, y1, x2, y2, color, w))

    def text(x, y, s, scale=2, color=INK):
        texts.append((x, y, s, scale, color))

    def box(x, y, w, h, fill, stroke, lines, sw=1):
        rect(x, y, w, h, fill, stroke, sw)
        ty = y + 6
        for ln in lines:
            text(x + 8, ty, ln, 2, INK)
            ty += 16

    def chip(x, y, s, color=GREY):
        rect(x, y, text_width(s, 2) + 12, 18, "#ffffff", color, 1)
        text(x + 6, y + 3, s, 2, color)

    # title
    text(40, 16, "LINEAGE MAP: R10 HILLCLIMB (A) VS RELROOTS-THROUGH-QSPLIT (B)", 2, INK)
    text(40, 42, "CUBE-ROOT GOAL 3 ROUND 2026-12-06 - ALL VALUES [PCC:UNVERIFIED] - NO NEW MEASUREMENT", 2, GREY)

    # column headers
    text(40, 80, "PATH A: R10 HILLCLIMB (2026-11-26)", 2, BLUE)
    text(870, 80, "PATH B: LATER LINEAGE 2026-12", 2, GREEN)

    # ---- path A boxes (x=40, w=330)
    ax, aw = 40, 330
    ay = 104
    a_boxes = {}
    a_spec = [
        ('r2', ["R2 MARKOWITZ SGE LA", "(SUPERSEDED IN A BY R8)"], F_SUPER, RED, 1),
        ('r3', ["R3 PARTITION M9 + INVTAB", "(ROOT-FREE PARTITION TEST)"], F_DUP, GREY, 1),
        ('r4', ["R4 STICKELBERGER SCREEN", "(2,2): UNIQ-A, FEEDS C1"], F_UNIQA, BLUE, 2),
        ('r5', ["R5 INCIDENCE BATCH 4096/64", "(ROOT REUSE, DUP FAMILY)"], F_DUP, GREY, 1),
        ('r7', ["R7 HILBERT(8) F4 STOP", "(SUPERSEDED: B HAS NO F4)"], F_SUPER, RED, 1),
        ('r8', ["R8 ADDCHAIN WIEDEMANN LA", "UNIQ-A: FEEDS C2 (GATED)"], F_UNIQA, BLUE, 2),
        ('r9', ["R9 ZERO-MUL DEG4 SIEVE", "+ SHAREDBFAST (FEEDS C3)"], F_DUP, GREY, 1),
        ('r10', ["R10 FROB BASIS + STICK G", "CHAMPION: 1045.54G P1009"], F_UNIQA, BLUE, 2),
    ]
    for key, lines, fill, stroke, sw in a_spec:
        box(ax, ay, aw, 46, fill, stroke, lines, sw)
        a_boxes[key] = (ax, ay, aw, 46)
        ay += 54

    # ---- path B chain (x=870, w=330)
    bx, bw = 870, 330
    by = 104
    b_boxes = {}
    b_chain = [
        ('relroots', ["RELROOTS 0.774", "(ROOT REUSE, DUP FAMILY)"], F_DUP, GREY),
        ('frobsplit', ["FROBSPLIT 0.910", "(PARTIAL DUP: FROBENIUS)"], F_DUP, GREY),
        ('invtab', ["INVTAB 0.876", "(DUP: INVERSE TABLE)"], F_DUP, GREY),
        ('fdsq', ["FDSQ 0.962", "(DUP: DEG4 A1' SIEVE)"], F_DUP, GREY),
        ('divlead', ["DIVLEAD 0.946", "UNIQ-B"], F_UNIQB, GREEN),
        ('quadtab', ["QUADTAB 0.930", "UNIQ-B"], F_UNIQB, GREEN),
        ('fqkara', ["FQKARA 0.980", "UNIQ-B (KARATSUBA TOWER)"], F_UNIQB, GREEN),
        ('qsplit', ["QSPLIT+DEGSKIP 0.940", "UNIQ-B (FROZEN RUN)"], F_UNIQB, GREEN),
    ]
    for key, lines, fill, stroke in b_chain:
        box(bx, by, bw, 46, fill, stroke, lines)
        b_boxes[key] = (bx, by, bw, 46)
        by += 54
    b_group = [
        ('la', ["LASMALL+LACSCALE+RANKSKIP", "LA RANK 441.6E9->104.7E9"], F_UNIQB, GREEN),
        ('descent', ["NAGAO-NOF4 L1+C1 DESCENT", "C_L1C1 5.00E11 PER TARGET"], F_UNIQB, GREEN),
        ('counted', ["COUNTED RREF / LINEAR", "(COMPLETE-ACCT OVERLAY)"], F_UNIQB, GREEN),
    ]
    by += 8
    for key, lines, fill, stroke in b_group:
        box(bx, by, bw, 46, fill, stroke, lines)
        b_boxes[key] = (bx, by, bw, 46)
        by += 54

    # ---- middle upper: dup-link chips (no long crossing lines)
    chip(400, 110, "M4 DUP FAMILY: R5 <-> RELROOTS")
    chip(400, 138, "M1 DUP: R3/R9 <-> INVTAB")
    chip(400, 166, "M2 DUP: R9 <-> FDSQ")
    chip(400, 194, "M5 PARTIAL DUP: R10 <-> FROBSPLIT")

    # ---- middle: cut candidates
    mx, mw = 400, 440
    box(mx, 250, mw, 58, F_CUT, GOLD,
        ["C1 (TOP; RELATIONS 62 PCT):", "STICKELBERGER PARITY SCREEN +",
         "FUSED DISC/LEGENDRE SQFREE"], 2)
    box(mx, 340, mw, 58, F_CUT, GOLD,
        ["C2 (LA 6 PCT; GATED):", "ADDCHAIN SCALAR WIEDEMANN ->",
         "B LA; W8-STRUCTURE GATE FIRST"], 2)
    box(mx, 430, mw, 40, F_CUT, GOLD,
        ["C3: SHAREDBFAST BASE-RESTRICTED", "RHO PREMULT (BATCHED WITH C1)"], 1)
    box(mx, 500, mw, 40, "#f3f4f6", INK,
        ["F-ACC (EVERY ARM): CHARGE BOTH", "ROOTS_BY_INCIDENCE COUNTERS"], 1)
    text(mx, 566, "NOT PORTED: M9, M10, M11", 2, GREY)
    text(mx, 586, "M1/M2/M4/M5/M6/M13/M14/M15", 2, GREY)
    text(mx, 606, "M16/M17/M18: B FROZEN OR DUP", 2, GREY)

    # ---- arrows: A sources -> cuts
    def mid_a(key):
        x, y, w, h = a_boxes[key]
        return (x + w, y + h // 2)

    ax4 = mid_a('r4'); arrow(ax4[0], ax4[1], mx - 2, 268, BLUE, 2)
    ax8 = mid_a('r8'); arrow(ax8[0], ax8[1], mx - 2, 358, BLUE, 2)
    ax9 = mid_a('r9'); arrow(ax9[0], ax9[1], mx - 2, 444, BLUE, 2)
    # R10 -> C1 routed through the left corridor (x=386) to avoid crossings
    ax10 = mid_a('r10')
    line(ax10[0], ax10[1], 386, ax10[1], BLUE, 2)
    line(386, ax10[1], 386, 282, BLUE, 2)
    arrow(386, 282, mx - 2, 282, BLUE, 2)
    # ---- arrows: cuts -> B
    arrow(mx + mw, 279, bx - 2, 320, GOLD, 2)
    arrow(mx + mw, 369, bx - 2, b_boxes['la'][1] + 23, GOLD, 2)

    # ---- legend
    ly = 664
    text(40, ly, "LEGEND:", 2, INK)
    sw_spec = [("DUP", F_DUP, GREY), ("UNIQ-A", F_UNIQA, BLUE), ("UNIQ-B", F_UNIQB, GREEN),
               ("COMPETING", F_COMP, ORANGE), ("SUPERSEDED", F_SUPER, RED), ("CUT", F_CUT, GOLD)]
    lx = 130
    for name, fill, stroke in sw_spec:
        rect(lx, ly, 18, 14, fill, stroke, 1)
        text(lx + 24, ly - 2, name, 2, INK)
        lx += 24 + text_width(name, 2) + 26

    # ---- phase bar
    text(40, 700, "CURRENT E2E: 1.612E12 BITOPS PER P1009 (LOWER BOUND)", 2, INK)
    text(40, 718, "DIST TO RHO 0.0104 P1009 / 0.0065 P1511 [PCC:UNVERIFIED]", 2, GREY)
    py = 742
    bx0, bw_total, bh = 40, 1160, 44
    w1 = int(bw_total * 0.62); w2 = int(bw_total * 0.31); w3 = bw_total - w1 - w2
    rect(bx0, py, w1, bh, F_BAR1, BLUE, 1)
    rect(bx0 + w1, py, w2, bh, F_BAR2, GREEN, 1)
    rect(bx0 + w1 + w2, py, w3, bh, F_BAR3, ORANGE, 1)
    text(bx0 + 10, py + 6, "RELATIONS 62 PCT (EXP 0.258)", 2, INK)
    text(bx0 + w1 + 10, py + 6, "DESCENT 31 PCT (FLAT)", 2, INK)
    text(bx0 + w1 + w2 + 6, py + 6, "LA 6", 2, INK)
    text(bx0 + 10, py + 54, "^ C1 ACTS HERE (RELATIONS)", 2, BLUE)
    text(bx0 + w1 + w2 - 210, py + 54, "LA 6 PCT (EXP 0.367)", 2, ORANGE)
    text(bx0 + w1 + w2 - 210, py + 72, "0.323 WIDTH-NORM; C2 HERE", 2, ORANGE)
    arrow(bx0 + w1 + w2 + w3 // 2, py + 70, bx0 + w1 + w2 + w3 // 2, py + bh + 4, ORANGE, 2)
    text(bx0, py + 96, "SOURCES: HILLCLIMB REPORT/PROTOCOL; LANE RESULTS.TSV; QSPLIT RUN; ACTIVE.MD", 2, GREY)
    return ops, texts

# ---------------------------------------------------------------- SVG
def hex_to_rgb(c):
    c = c.lstrip('#')
    return tuple(int(c[i:i+2], 16) for i in (0, 2, 4))

def write_svg(ops, texts, path):
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
           f'<rect width="{W}" height="{H}" fill="#ffffff"/>']
    for op in ops:
        if op[0] == 'rect':
            _, x, y, w, h, fill, stroke, sw = op
            out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
        elif op[0] == 'line':
            _, x1, y1, x2, y2, color, w, dash = op
            d = f' stroke-dasharray="{dash[0]},{dash[1]}"' if dash else ''
            out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{w}"{d}/>')
        elif op[0] == 'arrow':
            _, x1, y1, x2, y2, color, w = op
            out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{w}"/>')
            import math
            ang = math.atan2(y2 - y1, x2 - x1)
            L = 10
            p1 = (x2 - L * math.cos(ang - 0.4), y2 - L * math.sin(ang - 0.4))
            p2 = (x2 - L * math.cos(ang + 0.4), y2 - L * math.sin(ang + 0.4))
            out.append(f'<polygon points="{x2},{y2} {p1[0]:.1f},{p1[1]:.1f} {p2[0]:.1f},{p2[1]:.1f}" fill="{color}"/>')
    for x, y, s, scale, color in texts:
        s = sanitize(s)
        size = 7 * scale
        out.append(f'<text x="{x}" y="{y + size - 1}" font-family="DejaVu Sans Mono, monospace" font-size="{size}" fill="{color}" xml:space="preserve">{s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")}</text>')
    out.append('</svg>')
    with open(path, 'w') as f:
        f.write('\n'.join(out) + '\n')

# ---------------------------------------------------------------- PNG
class Canvas:
    def __init__(self, w, h, bg=(255, 255, 255)):
        self.w, self.h = w, h
        self.px = bytearray(bg * (w * h))

    def set(self, x, y, rgb):
        if 0 <= x < self.w and 0 <= y < self.h:
            i = (y * self.w + x) * 3
            self.px[i:i+3] = bytes(rgb)

    def fill_rect(self, x, y, w, h, rgb):
        for yy in range(max(0, y), min(self.h, y + h)):
            row = yy * self.w * 3
            start = max(0, x)
            end = min(self.w, x + w)
            if end > start:
                self.px[row + start*3: row + end*3] = bytes(rgb) * (end - start)

    def stroke_rect(self, x, y, w, h, rgb, sw=1):
        for i in range(sw):
            self.hline(x - i, y - i, w + 2 * i, rgb)
            self.hline(x - i, y + h - 1 + i, w + 2 * i, rgb)
            self.vline(x - i, y - i, h + 2 * i, rgb)
            self.vline(x + w - 1 + i, y - i, h + 2 * i, rgb)

    def hline(self, x, y, w, rgb):
        for xx in range(x, x + w):
            self.set(xx, y, rgb)

    def vline(self, x, y, h, rgb):
        for yy in range(y, y + h):
            self.set(x, yy, rgb)

    def line(self, x1, y1, x2, y2, rgb, w=1):
        import math
        n = int(max(abs(x2 - x1), abs(y2 - y1))) + 1
        pts = [(round(x1 + (x2 - x1) * t / n), round(y1 + (y2 - y1) * t / n)) for t in range(n + 1)]
        for (xx, yy) in pts:
            for dx in range((w + 1) // 2):
                for dy in range((w + 1) // 2):
                    self.set(xx + dx, yy + dy, rgb)

    def dashed(self, x1, y1, x2, y2, rgb, dash=(4, 3)):
        import math
        dist = math.hypot(x2 - x1, y2 - y1)
        n = max(1, int(dist))
        on = True
        cnt = 0
        period = sum(dash)
        pos = 0
        for t in range(n + 1):
            xx = round(x1 + (x2 - x1) * t / n)
            yy = round(y1 + (y2 - y1) * t / n)
            if pos % period < dash[0]:
                self.set(xx, yy, rgb)
            pos += 1

    def polygon(self, pts, rgb):
        ys = [p[1] for p in pts]
        for y in range(int(min(ys)), int(max(ys)) + 1):
            xs = []
            for i in range(len(pts)):
                x1, y1 = pts[i]
                x2, y2 = pts[(i + 1) % len(pts)]
                if (y1 <= y < y2) or (y2 <= y < y1):
                    xs.append(x1 + (y - y1) * (x2 - x1) / (y2 - y1))
            xs.sort()
            for k in range(0, len(xs) - 1, 2):
                for xx in range(int(round(xs[k])), int(round(xs[k + 1])) + 1):
                    self.set(xx, y, rgb)

    def text(self, x, y, s, scale, rgb):
        s = sanitize(s)
        cx = x
        for ch in s:
            glyph = FONT.get(ch, FONT['?'])
            for r in range(CHAR_H):
                bits = glyph[r]
                for c in range(CHAR_W):
                    if bits & (1 << (CHAR_W - 1 - c)):
                        self.fill_rect(cx + c * scale, y + r * scale, scale, scale, rgb)
            cx += (CHAR_W + 1) * scale

    def write_png(self, path, dpi=150):
        raw = bytearray()
        for y in range(self.h):
            raw.append(0)
            raw += self.px[y * self.w * 3:(y + 1) * self.w * 3]

        def chunk(tag, data):
            c = struct.pack('>I', len(data)) + tag + data
            c += struct.pack('>I', zlib.crc32(tag + data) & 0xffffffff)
            return c

        ppm = int(round(dpi / 0.0254))
        png = b'\x89PNG\r\n\x1a\n'
        png += chunk(b'IHDR', struct.pack('>IIBBBBB', self.w, self.h, 8, 2, 0, 0, 0))
        png += chunk(b'pHYs', struct.pack('>IIB', ppm, ppm, 1))
        png += chunk(b'IDAT', zlib.compress(bytes(raw), 9))
        png += chunk(b'IEND', b'')
        with open(path, 'wb') as f:
            f.write(png)

def write_png(ops, texts, path):
    cv = Canvas(W, H)
    for op in ops:
        if op[0] == 'rect':
            _, x, y, w, h, fill, stroke, sw = op
            cv.fill_rect(x, y, w, h, hex_to_rgb(fill))
            cv.stroke_rect(x, y, w, h, hex_to_rgb(stroke), sw)
        elif op[0] == 'line':
            _, x1, y1, x2, y2, color, w, dash = op
            rgb = hex_to_rgb(color)
            if dash:
                cv.dashed(x1, y1, x2, y2, rgb, dash)
            else:
                cv.line(x1, y1, x2, y2, rgb, w)
        elif op[0] == 'arrow':
            _, x1, y1, x2, y2, color, w = op
            import math
            rgb = hex_to_rgb(color)
            cv.line(x1, y1, x2, y2, rgb, w)
            ang = math.atan2(y2 - y1, x2 - x1)
            L = 10
            p = [(x2, y2),
                 (x2 - L * math.cos(ang - 0.4), y2 - L * math.sin(ang - 0.4)),
                 (x2 - L * math.cos(ang + 0.4), y2 - L * math.sin(ang + 0.4))]
            cv.polygon(p, rgb)
    for x, y, s, scale, color in texts:
        cv.text(x, y, s, scale, hex_to_rgb(color))
    cv.write_png(path, 150)

# ---------------------------------------------------------------- PDF
def pdf_escape(s):
    return s.replace('\\', '\\\\').replace('(', '\\(').replace(')', '\\)')

class PDFDoc:
    def __init__(self):
        self.objects = []  # list of bytes (object body without "n 0 obj")

    def add(self, body):
        self.objects.append(body)
        return len(self.objects)  # 1-based object number

    def build(self, pages):
        # pages: list of (width, height, content_bytes)
        catalog_num = self.add(b'')  # placeholder 1
        pages_num = self.add(b'')    # placeholder 2
        font1 = self.add(b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>')
        font2 = self.add(b'<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>')
        kids = []
        for (pw, ph, content) in pages:
            stream = self.add(f'<< /Length {len(content)} >>\nstream\n'.encode() + content + b'\nendstream')
            pn = self.add(f'<< /Type /Page /Parent {pages_num} 0 R /MediaBox [0 0 {pw} {ph}] /Resources << /Font << /F1 {font1} 0 R /F2 {font2} 0 R >> >> /Contents {stream} 0 R >>'.encode())
            kids.append(pn)
        self.objects[catalog_num - 1] = f'<< /Type /Catalog /Pages {pages_num} 0 R >>'.encode()
        self.objects[pages_num - 1] = f'<< /Type /Pages /Kids [{' '.join(f'{k} 0 R' for k in kids)}] /Count {len(kids)} >>'.encode()
        out = bytearray(b'%PDF-1.4\n%\xe2\xe3\xcf\xd3\n')
        offsets = []
        for i, body in enumerate(self.objects, start=1):
            offsets.append(len(out))
            out += f'{i} 0 obj\n'.encode() + body + b'\nendobj\n'
        xref_pos = len(out)
        out += f'xref\n0 {len(self.objects) + 1}\n'.encode()
        out += b'0000000000 65535 f \n'
        for off in offsets:
            out += f'{off:010d} 00000 n \n'.encode()
        out += f'trailer\n<< /Size {len(self.objects) + 1} /Root {catalog_num} 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n'.encode()
        return bytes(out)

def text_page_content(lines, page_w=612, page_h=792, margin=46, leading=10.4):
    """Render (text, bold, size) lines onto pages; returns list of (w,h,content)."""
    pages = []
    cur = []

    def flush():
        if not cur:
            return
        parts = ['q\n']
        yy = page_h - margin
        for (ln, bold, sz) in cur:
            f = '/F2' if bold else '/F1'
            parts.append(f'BT {f} {sz} Tf 1 0 0 1 {margin} {yy} Tm ({pdf_escape(ln)}) Tj ET\n')
            yy -= leading
        parts.append('Q\n')
        pages.append((page_w, page_h, ''.join(parts).encode('latin-1', 'replace')))
        cur.clear()

    y = page_h - margin
    for ln, bold, sz in lines:
        if y - leading < margin - 10:
            flush()
            y = page_h - margin
        cur.append((ln, bold, sz))
        y -= leading
    flush()
    return pages

def readme_to_pdf_lines(readme_path, max_chars=104):
    import re
    import textwrap
    with open(readme_path, encoding='utf-8') as source:
        src = source.read()
    # The built-in PDF fonts have no Unicode mapping for these math symbols.
    src = src.translate(str.maketrans({'−': '-', '–': ' to ', '—': ' - ',
                                      'α': 'alpha', '→': ' -> ', '§': 'section '}))
    src = re.sub(r'\[([^\]]+)\]\(([^)]+)\)', r'\1', src)  # links -> text
    src = src.replace('**', '').replace('`', '').replace(r'\*', '*')
    lines = []
    for raw in src.rstrip().splitlines():
        s = raw.rstrip()
        if not s.strip():
            lines.append(('', False, 8.2))
            continue
        if s.startswith('# '):
            lines.append((s[2:].upper(), True, 12))
        elif s.startswith('## '):
            lines.append((s[3:].upper(), True, 10))
        elif s.startswith('|'):
            cells = [c.strip() for c in s.strip('|').split('|')]
            if not all(re.fullmatch(r':?-+:?', cell) for cell in cells):
                lines.extend((line, False, 7.0) for line in textwrap.wrap(' | '.join(cells), max_chars))
        elif s.startswith('- ') or s.startswith('* '):
            lines.extend((line, False, 8.2) for line in textwrap.wrap(s[2:], max_chars, initial_indent='  - ', subsequent_indent='    '))
        else:
            # greedy wrap
            words = s.split()
            cur = ''
            for w in words:
                if len(cur) + len(w) + 1 > max_chars:
                    lines.append((cur, False, 8.2))
                    cur = w
                else:
                    cur = (cur + ' ' + w).strip()
            if cur:
                lines.append((cur, False, 8.2))
    return lines

def diagram_page_content(ops, texts):
    """Diagram on a W x H page, y-down converted to y-up manually."""
    parts = ['q\n']
    for op in ops:
        if op[0] == 'rect':
            _, x, y, w, h, fill, stroke, sw = op
            r, g, b = hex_to_rgb(fill)
            parts.append(f'{r/255:.3f} {g/255:.3f} {b/255:.3f} rg\n{x} {H - y - h} {w} {h} re f\n')
            r, g, b = hex_to_rgb(stroke)
            parts.append(f'{r/255:.3f} {g/255:.3f} {b/255:.3f} RG\n{sw} w\n{x} {H - y - h} {w} {h} re S\n')
        elif op[0] == 'line':
            _, x1, y1, x2, y2, color, w, dash = op
            r, g, b = hex_to_rgb(color)
            parts.append(f'{r/255:.3f} {g/255:.3f} {b/255:.3f} RG\n{w} w\n')
            if dash:
                parts.append(f'[{dash[0]} {dash[1]}] 0 d\n')
            parts.append(f'{x1} {H - y1} m {x2} {H - y2} l S\n')
            if dash:
                parts.append('[] 0 d\n')
        elif op[0] == 'arrow':
            _, x1, y1, x2, y2, color, w = op
            import math
            r, g, b = hex_to_rgb(color)
            parts.append(f'{r/255:.3f} {g/255:.3f} {b/255:.3f} RG {r/255:.3f} {g/255:.3f} {b/255:.3f} rg\n{w} w\n')
            parts.append(f'{x1} {H - y1} m {x2} {H - y2} l S\n')
            # arrowhead in y-up coordinates: the y-down angle negates the sine
            ang = math.atan2(y2 - y1, x2 - x1)
            ay = H - y2
            L = 10
            q1 = (x2 - L * math.cos(ang - 0.4), ay + L * math.sin(ang - 0.4))
            q2 = (x2 - L * math.cos(ang + 0.4), ay + L * math.sin(ang + 0.4))
            parts.append(f'{x2} {ay} m {q1[0]:.2f} {q1[1]:.2f} l {q2[0]:.2f} {q2[1]:.2f} l f\n')
    for x, y, s, scale, color in texts:
        s = sanitize(s)
        r, g, b = hex_to_rgb(color)
        size = 7 * scale * 0.92
        baseline = H - y - 7 * scale + 1
        parts.append(f'{r/255:.3f} {g/255:.3f} {b/255:.3f} rg\n')
        # per-char positioning to keep the 6*scale grid
        cx = x
        for ch in s:
            if ch != ' ':
                parts.append(f'BT /F1 {size:.2f} Tf 1 0 0 1 {cx:.1f} {baseline:.1f} Tm ({pdf_escape(ch)}) Tj ET\n')
            cx += (CHAR_W + 1) * scale
    parts.append('Q\n')
    return ''.join(parts).encode('latin-1', 'replace')

def write_pdf(readme_path, ops, texts, path):
    doc = PDFDoc()
    tlines = readme_to_pdf_lines(readme_path)
    tpages = text_page_content(tlines)
    dpage = (W, H, diagram_page_content(ops, texts))
    pdf = doc.build(tpages + [dpage])
    with open(path, 'wb') as f:
        f.write(pdf)

def main():
    ops, texts = build_diagram()
    write_svg(ops, texts, os.path.join(HERE, 'fig1_lineage_map.svg'))
    write_png(ops, texts, os.path.join(HERE, 'fig1_lineage_map.png'))
    write_pdf(os.path.join(HERE, '..', 'README.md'), ops, texts,
              os.path.join(HERE, 'REPORT.pdf'))
    for name in ('fig1_lineage_map.svg', 'fig1_lineage_map.png', 'REPORT.pdf'):
        p = os.path.join(HERE, name)
        print(name, os.path.getsize(p), 'bytes')

if __name__ == '__main__':
    main()
