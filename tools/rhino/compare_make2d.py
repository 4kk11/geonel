# Drawings with their hidden lines: HiddenLineDrawing of Rhino 8 beside ours (tools/fb/fb_rhino_hidden.cpp makes the STEP files and ours.jsonl, and judges rhino.txt afterwards). How to run: tools/rhino/mac_rhino.py.
# Told of each: the lengths of the lines seen and hidden, ours and Rhino's; what Rhino calls Duplicate (it lies under another line) is left out, as ours leaves it out.
import Rhino, json, collections
import Rhino.Geometry as G
V=G.Vector3d; rows=[json.loads(l) for l in open(D+'ours.jsonl')]; kept={}; out=open(D+'rhino.txt','w'); same=0
def bodies(n):   # what is in the file, blocks where they stand
    if n in kept: return kept[n]
    h=Rhino.RhinoDoc.CreateHeadless(None); h.ModelUnitSystem=Rhino.UnitSystem.Millimeters; h.Import(D+n+'.step'); r=[]
    def add(o,x):
        if isinstance(o,Rhino.DocObjects.InstanceObject):
            for q in o.InstanceDefinition.GetObjects(): add(q,x*o.InstanceXform)
            return
        g=o.Geometry.Duplicate(); g.Transform(x)
        if isinstance(g,(G.Extrusion,G.Surface)): g=g.ToBrep()
        if isinstance(g,G.Brep): r.append(g)
    for o in h.Objects: add(o,G.Transform.Identity)
    h.Dispose(); kept[n]=r; return r
for r in rows:
    L=bodies(r['name']); b=G.BoundingBox.Empty; w=Rhino.DocObjects.ViewportInfo(); p=G.HiddenLineDrawingParameters(); name='%s %d %d'%(r['name'],r['view'],r['soft'])
    for g in L: b.Union(g.GetBoundingBox(True))
    d=V(*r['d']); d.Unitize(); up=V(0,0,1) if abs(d.X)+abs(d.Y)>1e-9 else V(0,1,0); R=b.Diagonal.Length
    w.ChangeToParallelProjection(True); w.SetCameraLocation(b.Center+d*(3*R)); w.SetCameraDirection(-d); w.SetCameraUp(up); w.SetFrustum(-R,R,-R,R,R,6*R); w.SetScreenPort(0,1000,1000,0,0,1)
    p.AbsoluteTolerance=1e-5*R; p.IncludeHiddenCurves=True; p.IncludeTangentEdges=bool(r['soft']); p.IncludeTangentSeams=False; p.SetViewport(w)
    for g in L: p.AddGeometry(g,None)
    def compute(flat): p.Flatten=flat; return G.HiddenLineDrawing.Compute(p,True)
    h=compute(True)
    if h is None: print(name,'nothing'); continue
    t=collections.defaultdict(float)
    for s in h.Segments:
        if s.CurveGeometry is not None and s.ParentCurve is not None: t[str(s.SegmentVisibility)]+=s.CurveGeometry.GetLength()
    ok=abs(t['Visible']-r['seen'])<2e-4*R and abs(t['Hidden']-r['hidden'])<2e-4*R; same+=ok
    print('%-18s ours %.6g %.6g rhino %.6g %.6g duplicate %.6g%s'%(name,r['seen'],r['hidden'],t['Visible'],t['Hidden'],t['Duplicate'],'' if ok else ' DIFFERS'))
    if ok: continue
    h=compute(False); done,back=h.WorldToHiddenLine.TryGetInverse(); out.write('case %s\n'%name)   # where its lines lie in space
    for s in h.Segments:
        k=s.CurveGeometry; v=str(s.SegmentVisibility)
        if k is None or s.ParentCurve is None or v not in ('Visible','Hidden') or k.GetLength()<=0: continue
        n=max(2,min(200,int(400*k.GetLength()/R)))
        for j in range(n): q=k.PointAt(k.Domain.ParameterAt((j+0.5)/n)); q.Transform(back); out.write('%s %s %.9g %.12g %.12g %.12g\n'%(v[0],s.ParentCurve.SilhouetteType,k.GetLength()/n,q.X,q.Y,q.Z))
out.close(); print('%d drawings, %d as long as ours, %d not (fb_rhino_hidden judge tells of these)'%(len(rows),same,len(rows)-same))
