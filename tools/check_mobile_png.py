"""Decode a stock response export and compare every pixel to the D1 scan formula.

Use with native opaque unprofiled grayscale or RGB PNGs, 8 or 16 bits.
"""

import argparse
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image
from scipy.interpolate import PchipInterpolator

from darkroom_atlas.mobile import response
from darkroom_atlas.mobile.integrity import _canonical
from darkroom_atlas.mobile.viewer import write_viewer
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF, scan_inversion
from tools.phone_photo_reference import crc, levels


def check(source: Path, export: Path):
    table = Path(response.__file__).with_name("trix.json").read_bytes()
    data = json.loads(table)
    with TemporaryDirectory() as directory:
        viewer = Path(directory) / "current.html"
        write_viewer(viewer)
        script = viewer.read_bytes().split(b"<script>", 1)[1].split(b"</script>", 1)[0]
    # Pillow's convert("RGB") drops low bits of RGB16 and can saturate
    # scalar gray16. Decode the actual channels before computing linear Y.
    luminance = levels(source)
    with source.open("rb") as stream:
        bits, color = stream.read(26)[24:26]
    with Image.open(export) as dst:
        result = np.asarray(dst)
        record = json.loads(dst.info["Atlas"])
        tag = "atlas-png-run-v4"
        integrity = record.pop("integrity")
        receipt = hashlib.sha256((tag + "\n" + _canonical(record)).encode()).hexdigest()
        if integrity != {"format": tag, "sha256": receipt}:
            raise ValueError("stock PNG integrity mismatch")
        if (
            dst.info.get("srgb") != 0
            or result.dtype != np.uint16
            or result.shape != luminance.shape
        ):
            raise ValueError("expected a full-size 16-bit sRGB grayscale PNG")
        fields = (
            "precision",
            "logH",
            "base",
            "exposureHash",
            "solverHash",
            "inputHash",
            "startHash",
            "illuminant",
            "exposureSeconds",
            "volumeML",
            "agitation",
            "format",
            "film",
            "units",
            "dilution",
        )
        factor = min(1, 1100 / max(dst.size))
        storage = record["preview"]["storage"]
        if (
            storage not in ("rgba8", "rgba16f")
            or record["encoding"] not in ("deflate", "deflate-stored")
            or type(record["revision"]) is not int
            or record["revision"] < 1
        ):
            raise ValueError("invalid stock PNG run")
        expected_record = {
            **{key: data[key] for key in fields},
            "version": 4,
            "input": {"decoder": "png-srgb", "bits": bits, "type": color},
            "width": dst.width,
            "height": dst.height,
            "luminanceCRC32": crc(luminance),
            "editorSha256": hashlib.sha256(script).hexdigest(),
            "scan": {"density": SCAN_D_REF, "gradient": SCAN_G_REF, "grey": SCAN_Y_REF},
            "preview": {
                "width": max(1, int(dst.width * factor + 0.5)),
                "height": max(1, int(dst.height * factor + 0.5)),
                "storage": storage,
            },
            "grain": False,
            "seed": None,
            "readout": "sRGB gray, 16 bit, tone only",
            "mode": "grid",
            "status": "experimental",
            "temperatureC": 20,
            "tableSha256": hashlib.sha256(table).hexdigest(),
            "amounts": data["stock"],
            "seconds": 480,
            "ev": 0,
            "curve": data["grid"][2][2][1],
            "interpolation": response.INTERPOLATION,
            "whitePixels": int(np.count_nonzero(result == 65535)),
        }
        if set(record) != set(expected_record) | {"revision", "encoding"}:
            raise ValueError("unexpected stock PNG fields")
        for key, expected_value in expected_record.items():
            if record[key] != expected_value:
                raise ValueError(f"stock PNG mismatch in {key}")

        # Compute all 65,536 possible input responses independently in Python.
        h = np.linspace(0, 1, 65536) * (10 / 400) / 0.18
        first = 10 ** data["logH"][0]
        low = h < first
        density = PchipInterpolator(data["logH"], record["curve"][1:])(
            np.log10(np.maximum(first, h))
        )
        density[low] = np.interp(h[low], [0, first], record["curve"][:2])
        linear = np.minimum(scan_inversion(density, data["base"]), 1.0)
        encoded = np.where(linear < 0.0031308, linear * 12.92, 1.055 * linear ** (1 / 2.4) - 0.055)
        lut = np.rint(encoded * 65535).astype(np.int32)
        maximum = 0
        for top in range(0, dst.height, 64):
            bottom = min(top + 64, dst.height)
            expected = lut[luminance[top:bottom]]
            maximum = max(maximum, int(np.max(abs(expected - result[top:bottom]))))
        if maximum > 1:
            raise ValueError(f"stock PNG maximum code error {maximum}")
        print(f"{dst.width} × {dst.height}, edit {record['revision']}, max code error {maximum}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("export", type=Path)
    args = parser.parse_args()
    check(args.source, args.export)
