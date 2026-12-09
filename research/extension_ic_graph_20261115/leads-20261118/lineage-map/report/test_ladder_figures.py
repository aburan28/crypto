"""Regression checks for archived ladder figure geometry and output helpers."""
import re
import tempfile
import unittest
import xml.etree.ElementTree as ET
from pathlib import Path

import make_ladder_combined_figures as figures
import make_visuals as visuals


class LadderFiguresTest(unittest.TestCase):
    def test_svg_phase_markers_align_with_order_ticks(self):
        sizes = ("383", "661", "1009", "1511")
        orders = (1e3, 2e4, 9e5, 4e7)
        phases = ("relations", "linear_algebra", "descent", "front", "total")
        per_size = {}
        for i, (size, order) in enumerate(zip(sizes, orders)):
            means = {"mean_" + key: (i + 2) * (j + 1) * 1e6 for j, key in enumerate(phases)}
            per_size[size] = {"mean_l": order, **means}
        analysis = {"per_size": per_size, "exponents_in_l": {key: {"point": 0.2} for key in phases}}
        ops, texts = figures.fig2(analysis)
        root = ET.fromstring(figures.svg_page(ops, texts, 1240, 620))
        ns = "{http://www.w3.org/2000/svg}"
        ticks, markers = [], []
        for element in root:
            tag = element.tag.removeprefix(ns)
            if tag == "line":
                x1, y1, x2, y2 = (float(element.get(k)) for k in ("x1", "y1", "x2", "y2"))
                for x, y in ((x1, y1), (x2, y2)):
                    self.assertTrue(0 <= x <= 1240 and 0 <= y <= 620)
                if x1 == x2 and y2 - y1 == 6:
                    ticks.append(x1)
            elif tag == "rect":
                x, y = (float(element.get(k, "0")) for k in ("x", "y"))
                w, h = (float(element.get(k)) for k in ("width", "height"))
                self.assertTrue(0 <= x <= x + w <= 1240 and 0 <= y <= y + h <= 620)
                if w == h == 8:
                    markers.append(x + w / 2)
            elif tag == "text":
                x, y = (float(element.get(k)) for k in ("x", "y"))
                self.assertTrue(0 <= x <= 1240 and 0 <= y <= 620)
        self.assertEqual(len(set(ticks)), 4)
        self.assertEqual(len(markers), 20)
        for tick in ticks:
            self.assertEqual(sum(abs(x - tick) < 0.11 for x in markers), 5)

    def test_raster_rectangle_position_and_clipping(self):
        canvas = visuals.Canvas(8, 4)
        red, blue, white = (255, 0, 0), (0, 0, 255), (255, 255, 255)
        canvas.fill_rect(3, 1, 2, 2, red)
        canvas.fill_rect(-2, 0, 3, 1, blue)
        canvas.fill_rect(7, 3, 4, 3, blue)

        def pixel(x, y):
            i = 3 * (y * canvas.w + x)
            return tuple(canvas.px[i:i + 3])

        self.assertEqual(len(canvas.px), 8 * 4 * 3)
        for x, y, color in ((3, 1, red), (4, 2, red), (6, 1, white),
                            (0, 0, blue), (1, 0, white), (7, 3, blue)):
            self.assertEqual(pixel(x, y), color)

    def test_pdf_retains_signed_interval_endpoints(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "report.md"
            path.write_text("The slope interval is −0.031431–+0.039903.\n", encoding="utf-8")
            pages = visuals.text_page_content(visuals.readme_to_pdf_lines(path))
        self.assertEqual(len(pages), 1)
        self.assertIn(b"-0.031431 to +0.039903", pages[0][2])

    def test_pdf_page_content_references_and_stream_lengths(self):
        payloads = [b"q\nQ", b"first\nsecond\n"]
        pdf = visuals.PDFDoc().build([(100, 80, p) for p in payloads])
        objects = {int(n): body for n, body in
                   re.findall(rb"(\d+) 0 obj\n(.*?)\nendobj\n", pdf, re.S)}
        pages = [body for body in objects.values() if re.search(rb"/Type /Page\b", body)]
        self.assertEqual(len(pages), len(payloads))
        for page, expected in zip(pages, payloads):
            ref = re.search(rb"/Contents (\d+) 0 R", page)
            self.assertIsNotNone(ref)
            stream = objects[int(ref.group(1))]
            header = re.match(rb"<< /Length (\d+) >>\nstream\n", stream)
            self.assertIsNotNone(header)
            length = int(header.group(1))
            self.assertEqual(stream[header.end():header.end() + length], expected)
            self.assertEqual(stream[header.end() + length:], b"\nendstream")


if __name__ == "__main__":
    unittest.main()
