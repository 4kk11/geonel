"""The package as installed: differences, fillets and chamfers have the faces of bindings/js/smoke.mjs, and the command runs."""
import pathlib
import shutil
import subprocess
import sys
import sysconfig
import tempfile

import geonel as gn

box = gn.cad.box(width=10, depth=10, height=10).shape
ball = gn.cad.sphere(center=(10, 10, 10), radius=3).shape
a, b = box.to_step(), ball.to_step()
for what, r, faces in (("difference", gn.boolean(a, b, "difference"), None), ("fillet", gn.fillet(a, radius=1, all=True), 26),
                       ("chamfer", gn.chamfer(a, distance=1, all=True), 26)):
    assert r.ok and r.step.startswith(b"ISO-10303-21") and (faces is None or r.faces == faces), (what, r.kind, r.why, r.faces)
c = gn.cad.circle(radius=5)
e = gn.cad.extrude_crv(curves=c.shapes, height=10)
assert abs(e.shape.volume - 250 * 3.141592653589793) < 1e-6, e
exe = shutil.which("geonel", path=sysconfig.get_path("scripts"))
assert exe, "the command geonel is not installed"
with tempfile.TemporaryDirectory() as d:
    out = pathlib.Path(d) / "box.step"
    said = subprocess.run([exe, "cad", "Box", "-o", str(out)], capture_output=True, text=True, check=True).stdout
    assert "solid, volume 6000" in said, said
gn.close()
print("smoke: ok", sys.version.split()[0])
