"""Build and exercise the D1.5 wheel in an isolated environment without index access."""

import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
ASSETS = "darkroom_atlas/_assets/"
RUNTIME_CURVES = {
    ASSETS + f"reference/kodak/{film}/spectral-sensitivity-d0.3.csv"
    for film in ("tri-x-400", "t-max-100")
}


def check(directory: Path) -> None:
    venv = directory / "venv"
    env = os.environ.copy()
    for key in ("PYTHONPATH", "VIRTUAL_ENV", "DARKROOM_ATLAS_DATA"):
        env.pop(key, None)
    env["UV_PROJECT_ENVIRONMENT"] = str(venv)
    env["UV_OFFLINE"] = "1"

    def run(*args, cwd=ROOT):
        return subprocess.run(
            args, cwd=cwd, env=env, check=True, text=True, stdout=subprocess.PIPE
        ).stdout

    run("uv", "build", "--wheel", "--out-dir", directory)
    (wheel,) = directory.glob("*.whl")
    with ZipFile(wheel) as archive:
        assets = [path for path in archive.namelist() if path.startswith(ASSETS)]
        if {p for p in assets if p.startswith(ASSETS + "reference/")} != RUNTIME_CURVES:
            raise ValueError("wheel must include only the two film sensitivity curves")
        for path in assets:
            if archive.read(path) != (ROOT / "data" / path.removeprefix(ASSETS)).read_bytes():
                raise ValueError(f"{path}: asset differs from its source")
        mobile = ROOT / "src" / "darkroom_atlas" / "mobile"
        for path in mobile.rglob("*"):
            if path.suffix in {".json", ".html", ".js", ".css", ".wasm"}:
                name = path.relative_to(ROOT / "src").as_posix()
                if archive.read(name) != path.read_bytes():
                    raise ValueError(f"{path}: mobile asset differs from its source")
        table = json.loads(archive.read("darkroom_atlas/mobile/trix.json"))
        if table["version"] != 2 or table["status"] != "experimental":
            raise ValueError("unexpected mobile response table")
        print(
            f"{len(assets)} runtime inputs, SHA-256 {hashlib.sha256(wheel.read_bytes()).hexdigest()}"
        )

    # Install locked dependencies from the cache without resolving against a remote index.
    run("uv", "sync", "--frozen", "--no-dev", "--no-install-project", "--python", sys.executable)
    scripts = venv / ("Scripts" if os.name == "nt" else "bin")
    python = scripts / ("python.exe" if os.name == "nt" else "python")
    atlas = scripts / ("atlas.exe" if os.name == "nt" else "atlas")
    run("uv", "pip", "install", "--python", python, "--no-deps", wheel, cwd=directory)
    run("uv", "pip", "check", "--python", python, cwd=directory)
    report = run(atlas, "check-data", cwd=directory)
    print(report.strip())
    if str(venv) not in report or "_assets" not in report:
        raise ValueError("installed CLI did not use its own assets")
    viewer = directory / "preview.html"
    run(atlas, "mobile-preview", viewer, cwd=directory)
    html = viewer.read_text(encoding="utf-8")
    if "ATLAS_SCRIPT" in html or "ATLAS_TONE" in html or table["inputHash"] not in html:
        raise ValueError("installed offline editor has incomplete runtime assets")
    if "ATLAS_LOCAL" in html or not all(
        token in html for token in ("atlas-wasm", "atlas-simd", "worker-src blob:")
    ):
        raise ValueError("installed offline editor is missing its local solver")
    response = json.loads(
        run(
            atlas,
            "mobile-curve",
            "--start",
            ROOT / "docs/research/d1/d1-start-values.json",
            "--set",
            "hydroquinone=0",
            cwd=directory,
        )
    )
    for key in table.keys() - {"grid", "stock", "validation", "variants", "optics"}:
        if response[key] != table[key]:
            raise ValueError(f"installed solver differs from shipped table at {key}")
    if response["integrity"]["format"] != "atlas-strip-v1":
        raise ValueError("installed solver omitted response integrity")
    print(f"Offline editor SHA-256 {hashlib.sha256(viewer.read_bytes()).hexdigest()}")
    result = json.loads(
        run(
            atlas,
            "developer",
            "d-76",
            "--set",
            "hydroquinone=0",
            "--set",
            "potassium-bromide=250:mg/L",
            cwd=directory,
        )
    )
    if result["status"] != "experimental" or result["agents"] != ["metol"]:
        raise ValueError("unexpected developer response")
    print(f"Edited D-76, pH {result['pH']}, {result['status']}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(prefix="atlas-offline-") as temp:
        check(Path(temp).resolve())
