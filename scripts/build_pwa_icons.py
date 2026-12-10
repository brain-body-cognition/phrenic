#!/usr/bin/env python3
"""Render phrenic Lab's versioned PWA launcher icons with librsvg."""
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
source = (ROOT / "docs/assets/logos/phrenic-web-icon-dark.svg").read_text()
inner = source[source.index("<g "):source.index("</svg>")].strip()
for maskable, scale in ((False, 6.0), (True, 4.4)):
    # The 4.4x version keeps the monitor inside the maskable safe circle.
    svg = (
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 512 512">'
        '<rect width="512" height="512" fill="#0b1e33"/>'
        f'<g transform="translate(256 256) scale({scale}) translate(-32 -24)">'
        f"{inner}</g></svg>"
    )
    for size in (192, 512):
        prefix = "maskable-" if maskable else ""
        output = ROOT / "simulator/assets" / f"icon-{prefix}{size}.png"
        subprocess.run(
            ["rsvg-convert", "-w", str(size), "-h", str(size), "-o", str(output)],
            input=svg.encode(), check=True,
        )
