#!/usr/bin/env python3
"""release.py - the command `geonel` as a download, for the system this runs on.

  release.py pack            builds it (cmake; CMAKE_ARGS adds to the configuring) and packs build/cli/geonel-<v>-<os>-<cpu>.tar.gz (.zip)
  release.py test            packs, unpacks elsewhere and runs what was unpacked
  release.py version X.Y.Z   writes the version into cli/geonel.cpp
"""
import os, pathlib, platform, re, shlex, shutil, subprocess, sys, tarfile, tempfile, zipfile

ROOT = pathlib.Path(__file__).resolve().parents[1]
SOURCE = ROOT / "cli" / "geonel.cpp"
LINE = re.compile(r'(#define GEONEL_VERSION ")([^"]*)(")')
OS = {"Darwin": "macos", "Linux": "linux", "Windows": "windows"}[platform.system()]
PRESET = {"macos": "mac", "linux": "linux", "windows": "win"}[OS]
CPU = {"x86_64": "x64", "amd64": "x64", "arm64": "arm64", "aarch64": "arm64"}[platform.machine().lower()]
EXE = "geonel.exe" if OS == "windows" else "geonel"


def version(): return LINE.search(SOURCE.read_text(encoding="utf-8"))[2]


def run(*a): subprocess.run([str(x) for x in a], cwd=ROOT, check=True)


def pack():
    more = shlex.split(os.environ.get("CMAKE_ARGS", ""))
    if OS == "linux": more.append("-DCMAKE_EXE_LINKER_FLAGS=-static-libstdc++ -static-libgcc")
    if OS == "macos": more.append("-DCMAKE_OSX_DEPLOYMENT_TARGET=11.0")
    run("cmake", "--preset", PRESET, *more)
    run("cmake", "--build", "--preset", PRESET, "--target", "geonel")
    name = f"geonel-{version()}-{OS}-{CPU}"
    out = ROOT / "build" / "cli"
    stage = out / name
    shutil.rmtree(stage, ignore_errors=True)
    stage.mkdir(parents=True)
    shutil.copy2(ROOT / "build" / PRESET / EXE, stage / EXE)
    shutil.copy2(ROOT / "LICENSE", stage / "LICENSE")
    shutil.copy2(ROOT / "cli" / "README.md", stage / "README.md")
    if OS == "windows":  # (the runtime of the compiler is linked in: its notices go along)
        top = pathlib.Path(shutil.which("clang++")).resolve().parents[1]
        found = sorted(p for p in top.rglob("*") if p.is_file() and re.match(r"(?i)(license|copying)", p.name))
        if not found: sys.exit("no license file of the compiler under %s" % top)
        (stage / "THIRD_PARTY_NOTICES").write_text("".join("=" * 78 + f"\n{p.relative_to(top).as_posix()}\n\n" + p.read_text(encoding="utf-8", errors="replace") + "\n" for p in found), encoding="utf-8")
        file = out / f"{name}.zip"
        with zipfile.ZipFile(file, "w", zipfile.ZIP_DEFLATED) as z:
            for p in sorted(stage.iterdir()): z.write(p, f"{name}/{p.name}")
    else:
        file = out / f"{name}.tar.gz"
        with tarfile.open(file, "w:gz") as t: t.add(stage, name)
    print(file)
    return file


def test():
    file = pack()
    with tempfile.TemporaryDirectory() as d:
        shutil.unpack_archive(file, d)
        exe = pathlib.Path(d) / file.name.replace(".tar.gz", "").replace(".zip", "") / EXE
        os.chmod(exe, 0o755)
        said = subprocess.run([exe, "--version"], capture_output=True, text=True, check=True).stdout.strip()
        assert said == f"geonel {version()}", said
        s = ROOT / "samples" / "geonel"
        said = subprocess.run([exe, s / "rhino8_box_mm.step", s / "rhino8_ball_mm.step", "difference", pathlib.Path(d) / "out.step"], capture_output=True, text=True, check=True).stdout
        assert "8 faces, volume 916.224196" in said, said
        said = subprocess.run([exe, "cad", "Box", "-o", pathlib.Path(d) / "box.step"], capture_output=True, text=True, check=True).stdout
        assert "solid, volume 6000" in said, said
    print("ok:", file.name)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "pack": pack()
    elif what == "test": test()
    elif what == "version" and len(sys.argv) == 3 and re.fullmatch(r"\d+\.\d+\.\d+", sys.argv[2]):
        SOURCE.write_text(LINE.sub(lambda m: m[1] + sys.argv[2] + m[3], SOURCE.read_text(encoding="utf-8")), encoding="utf-8", newline="")
    else: sys.exit(__doc__)
