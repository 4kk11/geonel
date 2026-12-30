# Meshes of ours (M: tools/fb/fb_rhino_meshes.cpp, put in front of this) as Rhino.Geometry.Mesh: are they closed and sound to Rhino, and as large. In Rhino only; calculations alone, no document is touched.
import Rhino.Geometry as G
for n,(v,f,vol,area) in M.items():
    m=G.Mesh()
    for p in v: m.Vertices.Add(*p)
    for q in f: m.Faces.AddFace(*q)
    m.Normals.ComputeNormals(); m.Compact(); r=m.IsManifold(True); r=r if isinstance(r,tuple) else (r,)
    V=G.VolumeMassProperties.Compute(m); A=G.AreaMassProperties.Compute(m); bad=[e for e in range(m.TopologyEdges.Count) if len(m.TopologyEdges.GetConnectedFaces(e))!=2]
    print('%s: valid %s closed %s manifold %s, sides without two faces %d, solid orientation %d, volume %.9g ours %.9g, area %.9g ours %.9g'%(n,m.IsValid,m.IsClosed,r[0],len(bad),m.SolidOrientation(),V.Volume,vol,A.Area,area))
