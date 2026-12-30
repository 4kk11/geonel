import os
import Rhino, json, System
D = os.path.expanduser(os.environ.get('GEONEL_DIR','~/geonel')) + '/samples/'
files = [("vase.step",33.495361673),("vase_minus_pipe_minus_ball.step",29.322861667),("freeform_minus_box.step",20.380054),("nurbs_cylinder_minus_box.step",None)]
out = []
for fn, kv in files:
    r = {"file": fn}
    doc = Rhino.RhinoDoc.CreateHeadless(None)
    try:
        r["doc_abs_tol"] = doc.ModelAbsoluteTolerance
        r["doc_units"] = str(doc.ModelUnitSystem)
        ok = doc.Import(D+fn)
        r["import_ok"] = ok
        r["doc_abs_tol_after"] = doc.ModelAbsoluteTolerance
        r["doc_units_after"] = str(doc.ModelUnitSystem)
        objs = []
        for o in doc.Objects:
            g = o.Geometry
            e = {"type": str(o.ObjectType), "geom": g.GetType().Name}
            b = None
            if isinstance(g, Rhino.Geometry.Brep): b = g
            elif isinstance(g, Rhino.Geometry.Extrusion): b = g.ToBrep()
            if b is not None:
                valid, log = b.IsValidWithLog()
                e["IsValid"] = valid
                if not valid: e["validlog"] = log[:3000]
                e["IsSolid"] = b.IsSolid
                e["IsManifold"] = b.IsManifold
                e["faces"] = b.Faces.Count
                e["edges"] = b.Edges.Count
                e["loops"] = b.Loops.Count
                e["trims"] = b.Trims.Count
                naked = []; nonman = []; maxtol = 0.0
                for ed in b.Edges:
                    maxtol = max(maxtol, ed.Tolerance)
                    v = ed.Valence
                    if v == Rhino.Geometry.EdgeAdjacency.Naked:
                        naked.append({"edge": ed.EdgeIndex, "faces": list(ed.AdjacentFaces()), "len": ed.GetLength(), "tol": ed.Tolerance})
                    elif v == Rhino.Geometry.EdgeAdjacency.NonManifold:
                        nonman.append(ed.EdgeIndex)
                e["naked_edges"] = len(naked); e["naked_detail"] = naked[:40]
                e["nonmanifold_edges"] = len(nonman)
                e["max_edge_tolerance"] = maxtol
                tols = sorted([ed.Tolerance for ed in b.Edges], reverse=True)
                e["top_edge_tols"] = tols[:5]
                e["face_surface_types"] = sorted(set(f.UnderlyingSurface().GetType().Name for f in b.Faces))
                vm = Rhino.Geometry.VolumeMassProperties.Compute(b, True, False, False, False)
                if vm:
                    e["volume"] = vm.Volume; e["volume_abs_err"] = vm.VolumeError
                    if kv: e["rel_diff"] = (vm.Volume - kv)/kv
                # tighter computation
                vm2 = Rhino.Geometry.VolumeMassProperties.Compute(b, True, False, False, False, 1e-10, 1e-12) if hasattr(Rhino.Geometry.VolumeMassProperties,'Compute') else None
                if vm2:
                    e["volume_tight"] = vm2.Volume; e["volume_tight_err"] = vm2.VolumeError
                    if kv: e["rel_diff_tight"] = (vm2.Volume - kv)/kv
            objs.append(e)
        r["objects"] = objs
    except Exception as ex:
        r["exception"] = repr(ex)
    finally:
        doc.Dispose()
    out.append(r)
