"""Keep format-specific input loss separate from the renderer comparison."""

import json

import numpy as np
import pytest
from PIL import Image

from tools.check_phone_formats import (
    FORMATS,
    SURFACES,
    compare_inputs,
    generate,
    independent_input,
    nearest_rgb8,
)
from tools.check_phone_offsets import fixture
from tools.phone_photo_reference import PLAN, current_viewer, levels, sha


def test_nearest_rgb_rounds_the_entire_unsigned_domain_without_overflow():
    codes = np.arange(65536, dtype=np.uint16)
    rgb = np.tile(codes, (3, 1)).T[None, :, :]
    expected = np.rint(rgb.astype(np.float64) * 255 / 65535).astype(np.uint8)
    np.testing.assert_array_equal(nearest_rgb8(rgb), expected)
    with pytest.raises(ValueError, match="RGB16"):
        nearest_rgb8(expected)
    with pytest.raises(ValueError, match="RGB16"):
        nearest_rgb8(rgb[..., :2])


def test_decode_lossless_and_lossy_inputs_independently(tmp_path):
    rgb = nearest_rgb8(fixture())
    root = tmp_path / "pictures"
    generate(root, rgb)
    png = levels(root / "nearest.png")
    for ext in FORMATS:
        y, count = independent_input(root / f"nearest.{ext}", rgb)
        if ext == "jpg":
            assert count > 0 and np.any(y != png)
        else:
            assert count == 0
            np.testing.assert_array_equal(y, png)
    fake = tmp_path / "renamed.png"
    fake.write_bytes((root / "nearest.jpg").read_bytes())
    with pytest.raises(ValueError, match="wrong 8-bit input"):
        independent_input(fake, rgb)
    Image.fromarray(rgb).save(fake, icc_profile=b"unsupported")
    with pytest.raises(ValueError, match="wrong 8-bit input"):
        independent_input(fake, rgb)


def test_input_effect_locates_the_peak_without_rounding_away_changes():
    old = np.zeros((130, 2), dtype=np.uint16)
    new = old.copy()
    new[0, 0], new[-1, -1] = 1, 2
    lut = np.array([500, 500, 1400])
    linear = np.array([0.125, 0.126, 0.25])
    result = compare_inputs(old, new, lut, linear)
    assert result["input_changes"] == 2 and result["output_changes"] == 1
    assert result["source_effect_pct"] == 100
    assert result["source_effect_location"] == {
        "row": 129,
        "column": 1,
        "original_y_code": 0,
        "decoded_y_code": 2,
    }
    assert result["saved_effect_pct"] > 100
    with pytest.raises(ValueError, match="raster"):
        compare_inputs(old, new[:, 0], lut, linear)


def test_recorded_formats_and_surfaces_preserved_the_strip_and_download_codes():
    report = json.loads(PLAN.with_name("editor-formats-v4.json").read_bytes())
    original = json.loads(PLAN.with_name("editor-results-v4.json").read_bytes())
    assert report["editorSha256"] == sha(current_viewer()) == original["editorSha256"]
    assert report["manifestSha256"] == json.loads(PLAN.read_bytes())["files"]["phone.json"]
    assert report["controlSha256"] == original["cpu"]["precision"]["large"]["inputSha256"]
    reference = report["png16"]
    assert reference["source_effect_location"] is None
    assert reference["input_changes"] == reference["output_changes"] == 0
    assert report["webp"]["rasterSha256"] == report["png"]["rasterSha256"]
    assert report["jpg"]["rasterSha256"] != report["png"]["rasterSha256"]
    assert report["jpg"]["source_effect_pct"] > report["png"]["source_effect_pct"] > 0
    for name in ("png16", *FORMATS):
        row = report[name]
        assert row["input"]["bits"] == (16 if name == "png16" else 8)
        assert row["input"]["decoder"] == (
            "browser-rgba8" if name in ("webp", "jpg") else "png-srgb"
        )
        if name != "png16":
            assert 0 < row["output_changes"] <= row["input_changes"] <= 12_000_000
        assert row["rgba16f"]["sha256"] != row["rgba8"]["sha256"]
        assert row["rgba16f"]["preview_render_pct"] < 0.8 < row["rgba8"]["preview_render_pct"]
        for surface in SURFACES:
            receipt = row[surface]
            assert receipt["storage"] == surface
            assert receipt["workerSha256"] == reference["rgba16f"]["workerSha256"]
            assert receipt["numerical_pct"] < 1
            assert receipt["clip_mismatch_levels"] == 0
            assert receipt["export_code_error"] == 0
            assert receipt["export_render_pct"] == row["rgba16f"]["export_render_pct"] < 0.8
