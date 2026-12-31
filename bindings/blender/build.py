#!/usr/bin/env python3
"""Makes the zips to install into Blender, one for each platform, with geonel's wheel inside.

    python bindings/blender/build.py --blender /path/to/blender [--platform linux-x64 ...] [--out dir]
"""
import argparse
import pathlib
import shutil
import subprocess
import sys
import tempfile

VERSION = "0.2.0"  # of geonel on PyPI
PLATFORMS = {
    "linux-x64": "manylinux_2_28_x86_64",
    "macos-arm64": "macosx_11_0_arm64",
    "macos-x64": "macosx_11_0_x86_64",
    "windows-x64": "win_amd64",
}


def main():
    here = pathlib.Path(__file__).resolve().parent
    a = argparse.ArgumentParser()
    a.add_argument("--blender", default="blender")
    a.add_argument("--platform", action="append", choices=sorted(PLATFORMS))
    a.add_argument("--out", default=str(here / "dist"))
    args = a.parse_args()
    out = pathlib.Path(args.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    for platform in args.platform or sorted(PLATFORMS):
        with tempfile.TemporaryDirectory() as tmp:
            source = pathlib.Path(tmp) / "geonel_fillet"
            shutil.copytree(here / "geonel_fillet", source, ignore=shutil.ignore_patterns("__pycache__"))
            subprocess.run([sys.executable, "-m", "pip", "download", "-q", f"geonel=={VERSION}", "--no-deps", "--only-binary=:all:",
                            "--platform", PLATFORMS[platform], "-d", str(source / "wheels")], check=True)
            wheel = next((source / "wheels").glob("*.whl"))
            manifest = source / "blender_manifest.toml"
            text = manifest.read_text(encoding="utf-8")
            add = f'platforms = ["{platform}"]\nwheels = ["./wheels/{wheel.name}"]\n'
            manifest.write_text(text.replace("[permissions]", add + "\n[permissions]"), encoding="utf-8")
            zip_path = out / f"geonel_fillet-{platform}.zip"
            subprocess.run([args.blender, "--command", "extension", "build", "--source-dir", str(source), "--output-filepath", str(zip_path)], check=True)


if __name__ == "__main__":
    main()
