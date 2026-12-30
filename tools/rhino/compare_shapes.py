# Shapes of the fast engine read back by Rhino 8, and the same shapes built by Rhino itself (tools/fb/fb_rhino_shapes.cpp makes the files). In Rhino only.
import Rhino, json, glob, os, math
import Rhino.Geometry as G
from System.Collections.Generic import List
P=G.Point3d; V=G.Vector3d; D=os.path.expanduser(os.environ.get('GEONEL_DIR','~/geonel')) + '/build/rhino_check/'  # the folder of tools/fb/fb_rhino_shapes.cpp
ours={}
for l in open(D+'ours.jsonl'):
    r=json.loads(l); ours[r['name']]=r
def meas(b):
    a=G.AreaMassProperties.Compute(b,True,False,False,False); v=G.VolumeMassProperties.Compute(b) if b.IsSolid else None
    return (b.Faces.Count,b.IsSolid,b.IsValid,a.Area if a else None,abs(v.Volume) if v else 0.0)
def rel(a,b): return abs(a-b)/max(abs(b),1e-30) if a is not None else None
h=Rhino.RhinoDoc.CreateHeadless(None); h.ModelUnitSystem=Rhino.UnitSystem.Millimeters
print('--- read back')
for n,r in ours.items():
    if 'refused' in r: continue
    for o in list(h.Objects): h.Objects.Delete(o,True)
    ok=h.Import(D+'s_'+n+'.step'); B=[]
    for o in h.Objects:
        g=o.Geometry
        if isinstance(g,G.Extrusion): g=g.ToBrep()
        if isinstance(g,G.Brep): B.append(g)
    if len(B)!=1: print(n,'READ',ok,len(B)); continue
    m=meas(B[0]); bad=(m[1]==bool(r['open'])) or not m[2] or rel(m[3],r['area'])>1e-5 or (not r['open'] and rel(m[4],r['volume'])>1e-5)
    print(n,'BAD' if bad else 'ok','faces',m[0],'solid',m[1],'valid',m[2],'dA %.1e dV %.1e'%(rel(m[3],r['area']),rel(m[4],r['volume']) if r['volume'] else 0))
h.Dispose()
print('--- native')
def cmp(n,f):
    r=ours.get(n,{})
    try:
        bs=f()
        if bs is None: print(n,'rhino none'); return
        bs=[b for b in bs if b is not None]
        for b in bs[:3]:
            m=meas(b); print(n,'of',len(bs),'rhino faces',m[0],'solid',m[1],'valid',m[2],'area %.8g vol %.8g | ours area %.8g vol %.8g'%(m[3] or 0,m[4],r.get('area',0),r.get('volume',0)))
    except Exception as e: print(n,'ERR',str(e)[:200])
def circ(x,z,r): return G.ArcCurve(G.Circle(G.Plane(P(x,0,z),V.ZAxis),r))
def sq(a,z): return G.PolylineCurve([P(-a,-a,z),P(a,-a,z),P(a,a,z),P(-a,a,z),P(-a,-a,z)])
U=P.Unset; T=1e-4
def loft(cs,t):
    L=List[G.Curve]()
    for c in cs: L.Add(c)
    out=[]
    for b in G.Brep.CreateFromLoft(L,U,U,t,False): out.append(b.CapPlanarHoles(T) or b)
    return out
for n,t in (('normal',G.LoftType.Normal),('tight',G.LoftType.Tight),('loose',G.LoftType.Loose),('straight',G.LoftType.Straight),('uniform',G.LoftType.Uniform)):
    cmp('loft_csc_'+n,lambda: loft([circ(0,0,5),sq(4,10),circ(0,20,5)],t)); cmp('loft_ccc_'+n,lambda: loft([circ(0,0,5),circ(2,10,3),circ(0,20,6)],t))
def arc(a,b,c): return G.ArcCurve(G.Arc(P(*a),P(*b),P(*c)))
def edge():
    L=List[G.Curve]()
    for q in (((0,0,0),(5,0,2),(10,0,0)),((10,0,0),(10,5,3),(10,10,0)),((10,10,0),(5,10,1),(0,10,0)),((0,10,0),(0,5,2.5),(0,0,0))): L.Add(arc(*q))
    return [G.Brep.CreateEdgeSurface(L)]
cmp('edge_4arcs',edge)
def cham(b,pick,d):
    I=List[int]();R=List[float]()
    for e in b.Edges:
        if pick(e): I.Add(e.EdgeIndex);R.Add(d)
    return G.Brep.CreateFilletEdges(b,I,R,R,G.BlendType.Chamfer,G.RailType.DistanceFromEdge,T)
box=lambda x,y,z: G.Box(G.Plane.WorldXY,G.Interval(0,x),G.Interval(0,y),G.Interval(0,z)).ToBrep()
cmp('chamfer_box',lambda: cham(box(20,30,10),lambda e:True,2.0))
def two(e):
    m=e.PointAt(e.Domain.Mid); return m.DistanceTo(P(10,0,10))<1e-6 or m.DistanceTo(P(0,15,10))<1e-6
cmp('chamfer_two',lambda: cham(box(20,30,10),two,2.0))
cyl=G.Cylinder(G.Circle(G.Plane.WorldXY,8),12).ToBrep(True,True)
cmp('chamfer_rim',lambda: cham(cyl,lambda e:e.IsClosed,1.5))
rail=G.Curve.CreateInterpolatedCurve([P(0,0,0),P(10,8,0),P(20,0,5),P(32,4,10)],3,G.CurveKnotStyle.Chord)
def pipe(l):
    ok,t=rail.LengthParameter(rail.GetLength()/2); d=rail.Domain
    A=List[float]();R=List[float]()
    for x in (0.0,d.NormalizedParameterAt(t),1.0): A.Add(x)
    for x in (2.0,3.0,1.0): R.Add(x)
    return G.Brep.CreatePipe(rail,A,R,l,G.PipeCapMode.Flat,False,T,0.01)
cmp('pipe3_global',lambda: pipe(False)); cmp('pipe3_local',lambda: pipe(True))
r2=G.Curve.CreateInterpolatedCurve([P(0,0,0),P(3,0,6),P(0,4,12),P(2,2,20)],3,G.CurveKnotStyle.Chord)
cmp('extrude_along',lambda: [G.SumSurface.Create(circ(0,0,4),r2).ToBrep().CapPlanarHoles(T)])
el=G.Ellipse(G.Plane.WorldXY,6,9).ToNurbsCurve(); pr=G.PolylineCurve([P(0,0,10),P(4,0,8),P(6,0,0)])
cmp('railrevolve',lambda: [G.NurbsSurface.CreateRailRevolvedSurface(pr,el,G.Line(P(0,0,0),P(0,0,1)),False).ToBrep()])
tube=[G.Cylinder(G.Circle(G.Plane.WorldXY,r),12).ToBrep(False,False) for r in (8,5)]
def caps():
    ring=G.Brep.CreatePlanarBreps([circ(0,0,8),circ(0,0,5)],T); j=G.Brep.JoinBreps(tube+list(ring),T); return [b.CapPlanarHoles(T) for b in j]
cmp('cap_two_tubes',caps)
cmp('cross_circles_0',lambda: G.Brep.CreatePlanarBreps([circ(0,0,5),circ(6,0,5)],T))
def rooms():
    L=[box(20,10,8).Faces.ExtractFace(0) if False else f.DuplicateFace(False) for f in box(20,10,8).Faces]; L.append(G.PlaneSurface(G.Plane(P(8,0,0),V(0,1,0),V(0,0,1)),G.Interval(0,10),G.Interval(0,8)).ToBrep()); return G.Brep.CreateSolid(L,T)
cmp('rooms_0',rooms)
q=Rhino.RhinoDoc.CreateHeadless(None); q.ModelUnitSystem=Rhino.UnitSystem.Millimeters; q.Import(D+'s_moments.step')
for o in q.Objects:
    b=o.Geometry; m=G.VolumeMassProperties.Compute(b); c=m.Centroid; s=m.CentroidCoordinatesSecondMoments; pr_=m.CentroidCoordinatesProductMoments
    ok=m.CentroidCoordinatesPrincipalMomentsOfInertia() if hasattr(m,'CentroidCoordinatesPrincipalMomentsOfInertia') else m.CentroidCoordinatesPrincipalMoments()
    print('moments',c,'second',s,'product',pr_,'principal',[str(x) for x in ok])
q.Dispose()
k=G.Sphere(P(0,0,0),8).ToNurbsSurface(); w=k.CurvatureAt(1.0,0.0); print('ball',w.Kappa(0),w.Kappa(1),'gauss',w.Gaussian,'mean',w.Mean,'normal',w.Normal)
