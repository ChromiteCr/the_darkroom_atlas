"""Decode a stock response export and compare every pixel to the D1 scan formula.

Use with the opaque unprofiled PNG test input to tools/check_mobile.cjs.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile import response
from darkroom_atlas.readout.scan import scan_inversion


def check(source: Path, export: Path):
    table = Path(response.__file__).with_name("trix.json").read_bytes()
    data = json.loads(table)
    with Image.open(source) as src, Image.open(export) as dst:
        result = np.asarray(dst)
        record = json.loads(dst.info["Atlas"])
        assert dst.info["srgb"] == 0 and result.dtype == np.uint16
        assert src.size == dst.size == (record["width"], record["height"])
        assert record["status"] == "experimental"
        assert record["tableSha256"] == hashlib.sha256(table).hexdigest()
        assert record["amounts"] == data["stock"]
        assert record["seconds"] == 480 and record["ev"] == 0
        assert record["curve"] == data["grid"][2][2][1]
        assert np.count_nonzero(result == 65535) == record["whitePixels"]

        # Compute all 65,536 possible input responses independently in Python.
        h = np.linspace(0, 1, 65536) * (10 / 400) / 0.18
        first = 10 ** data["logH"][0]
        low = h < first
        assert record["interpolation"] == response.INTERPOLATION
        density = PchipInterpolator(data["logH"], record["curve"][1:])(
            np.log10(np.maximum(first, h))
        )
        density[low] = np.interp(h[low], [0, first], record["curve"][:2])
        linear = np.minimum(scan_inversion(density, data["base"]), 1.0)
        encoded = np.where(linear < 0.0031308, linear * 12.92, 1.055 * linear ** (1 / 2.4) - 0.055)
        lut = np.rint(encoded * 65535).astype(np.int32)
        levels = np.arange(256) / 255.0
        decoder = np.where(levels < 0.04045, levels / 12.92, ((levels + 0.055) / 1.055) ** 2.4)
        maximum = 0
        for top in range(0, dst.height, 64):
            bottom = min(top + 64, dst.height)
            rgb = np.asarray(src.crop((0, top, src.width, bottom)).convert("RGB"))
            r, g, b = decoder[rgb].transpose(2, 0, 1)
            y = 0.2126 * r + 0.7152 * g + 0.0722 * b
            expected = lut[np.rint(y * 65535).astype(int)]
            maximum = max(maximum, int(np.max(abs(expected - result[top:bottom]))))
        assert maximum <= 1, maximum
        print(f"{dst.width} × {dst.height}, edit {record['revision']}, max code error {maximum}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("export", type=Path)
    args = parser.parse_args()
    check(args.source, args.export)
