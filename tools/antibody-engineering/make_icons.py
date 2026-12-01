#!/usr/bin/env python3
"""Generate PWA icon assets from icon.svg.

Requires: cairosvg, Pillow. Run from anywhere:
    python3 tools/antibody-engineering/make_icons.py

Outputs (same directory):
    icon-180.png            Apple touch icon
    icon-192.png            PWA any
    icon-512.png            PWA any
    icon-maskable-192.png   PWA maskable (safe zone, full-bleed background)
    icon-maskable-512.png   PWA maskable
    favicon.ico             Multi-size favicon
"""
import io
import os

import cairosvg
from PIL import Image

HERE = os.path.dirname(os.path.abspath(__file__))
SVG_PATH = os.path.join(HERE, "icon.svg")


def to_png(svg_text, size):
    png = cairosvg.svg2png(
        bytestring=svg_text.encode("utf-8"),
        output_width=size,
        output_height=size,
    )
    assert png is not None, "cairosvg returned no data"
    return png


def render(svg_text, size, out_name):
    with open(os.path.join(HERE, out_name), "wb") as fh:
        fh.write(to_png(svg_text, size))


def maskable_svg():
    src = open(SVG_PATH, encoding="utf-8").read()
    src = src.replace('rx="28"', 'rx="0"')
    src = src.replace(
        '  <path d="M64 106V74"',
        '  <g transform="translate(12.8 12.8) scale(0.8)">\n  <path d="M64 106V74"',
    )
    src = src.replace(
        '  <path d="M48 104h32" stroke="#fff" stroke-width="6" stroke-linecap="round" opacity=".4"/>\n</svg>',
        '  <path d="M48 104h32" stroke="#fff" stroke-width="6" stroke-linecap="round" opacity=".4"/>\n  </g>\n</svg>',
    )
    return src


def main():
    svg = open(SVG_PATH, encoding="utf-8").read()
    render(svg, 180, "icon-180.png")
    render(svg, 192, "icon-192.png")
    render(svg, 512, "icon-512.png")
    maskable = maskable_svg()
    render(maskable, 192, "icon-maskable-192.png")
    render(maskable, 512, "icon-maskable-512.png")

    image = Image.open(io.BytesIO(to_png(svg, 64))).convert("RGBA")
    image.save(
        os.path.join(HERE, "favicon.ico"),
        sizes=[(16, 16), (32, 32), (48, 48), (64, 64)],
    )


if __name__ == "__main__":
    main()
