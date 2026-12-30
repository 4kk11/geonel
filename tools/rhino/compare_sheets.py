# Sheets cut by sheets and curves made anew: what RhinoCommon makes of the numbers of tools/fb/fb_rhino_sheets.cpp. In Rhino only; calculations alone, no document is touched.
import Rhino.Geometry as G
from System.Collections.Generic import List
P=G.Point3d; V=G.Vector3d; T=1e-3
def poly(p): return G.PolylineCurve([P(*q) for q in p])
def wall(p,h): return G.Surface.CreateExtrusion(poly(p),V(0,0,h)).ToBrep()
def rect(x,y,z,a,b): return G.PlaneSurface(G.Plane(P(x,y,z),V.XAxis,V.YAxis),G.Interval(0,a),G.Interval(0,b)).ToBrep()
def area(b): return G.AreaMassProperties.Compute(b).Area
def cut(n,s,by):
    try:
        L=List[G.Brep]()
        for c in by: L.Add(c)
        r=s.Split(L,T); print(n+':',' '.join('%.8g'%a for a in sorted(area(b) for b in r)) if r is not None and len(r) else 'nothing')
    except Exception as e: print(n,'ERR',str(e)[:160])
plate=rect(0,0,0,10,10); I=G.Interval; box=G.Box(G.Plane.WorldXY,I(0,4),I(0,4),I(0,4)).ToBrep()
cut('L_through',plate,[wall([(5,-1,-1),(5,5,-1),(11,5,-1)],2)]); cut('L_ends_within',plate,[wall([(5,-1,-1),(5,5,-1),(8,5,-1)],2)]); cut('L_two_that_meet',plate,[wall([(5,-1,-1),(5,5,-1),(8,5,-1)],2),wall([(8,5,-1),(8,11,-1)],2)]); cut('L_corner_on_edge',plate,[wall([(5,-1,-1),(5,10,-1),(11,10,-1)],2)])
cut('box_by_plane_of_its_top',box,[rect(-1,-1,4,6,6)]); cut('box_by_part_of_its_top',box,[rect(1,1,4,2,2)]); cut('box_by_part_over_an_edge',box,[rect(2,1,4,4,2)]); cut('sheet_by_sheet_in_its_plane',plate,[rect(5,3,0,10,4)]); cut('box_by_middle_plane',box,[rect(-1,-1,2,6,6)])
step=G.Surface.CreateExtrusion(poly([(0,0,0),(6,0,0),(6,0,2),(3,0,2),(3,0,5),(0,0,5),(0,0,0)]),V(0,4,0)).ToBrep().CapPlanarHoles(T)
def slant(o,u,v,a,b): return G.PlaneSurface(G.Plane(P(*o),V(*u),V(*v)),I(0,a),I(0,b)).ToBrep()
cut('box_by_its_top_exactly',box,[rect(0,0,4,4,4)]); cut('box_by_part_up_to_an_edge',box,[rect(2,1,4,2,2)]); cut('box_by_plane_ending_at_an_edge',box,[rect(4,-1,4,3,6)]); cut('box_by_slant_through_an_edge',box,[slant((3,-1,5),(1,0,-1),(0,1,0),3,6)]); cut('step_by_plane_of_its_tread',step,[rect(-1,-1,2,9,6)]); cut('step_by_tread_going_in',step,[rect(1,-1,2,9,6)]); cut('step_by_tread_going_out',step,[rect(3,-1,2,9,6)]); cut('step_by_slant_in_the_corner',step,[slant((1,-1,4),(1,0,-1),(0,1,0),4,6)])
import math
def row(n,c,src):
    if c is None: print(n+': nothing'); return
    ok,a,ta,tb,b,sa,sb=G.Curve.GetDistancesBetweenCurves(src,c,1e-6); k=c.SegmentCount if isinstance(c,G.PolyCurve) else c.PointCount-1 if isinstance(c,G.PolylineCurve) else 1
    print(n+': %s pieces %d length %.8g off %.3g'%(type(c).__name__,k,c.GetLength(),a if ok else -1))
z=[P(0.2*i,math.sin(0.35*i*0.2)*3+(0.02 if i%2 else -0.02),0) for i in range(61)]
for t in (0.01,0.05,0.2):
    p=G.Polyline(z); k=p.ReduceSegments(t); row('reduce_%.2f (%d went)'%(t,k),p.ToPolylineCurve(),G.PolylineCurve(z))
O=G.CurveSimplifyOptions.All; q=poly([(2,0,0),(4,0,0),(4,1,0),(4,4,0),(0,4,0),(0,0,0),(2,0,0)]); row('simplify_square_with_points',q.Simplify(O,T,0.0175),q)
pc=G.PolyCurve(); pc.Append(G.LineCurve(P(0,0,0),P(4,0,0)).ToNurbsCurve()); pc.Append(G.ArcCurve(G.Arc(P(4,0,0),P(5,1,0),P(4,2,0))).ToNurbsCurve()); row('simplify_arcs_as_splines',pc.Simplify(O,T,0.0175),pc)
