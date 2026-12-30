# Curves of the fast engine held against those that RhinoCommon makes of the same numbers (tools/fb/fb_rhino_wires.cpp writes ours.json). In Rhino only; calculations
# alone, no document is touched. First run on 2026-12-24. For each: how many curves, the lengths, and how far our places are from the nearest curve of Rhino.
import Rhino, json
import Rhino.Geometry as G
from System.Collections.Generic import List
P=G.Point3d; V=G.Vector3d; ours=json.loads(OURS); T=1e-5; W=G.Plane.WorldXY   # OURS: the text of ours.json, put in front of this
def pts(l):
    r=List[P]()
    for a in l: r.Add(P(*a))
    return r
def interp(l,style=G.CurveKnotStyle.Chord): return G.Curve.CreateInterpolatedCurve(pts(l),3,style)
def line(a,b): return G.LineCurve(P(*a),P(*b))
A=[(0,0,0),(4,3,0),(8,-2,1),(13,1,0),(15,6,2)]; B=[(0,0,0),(1,4,0),(9,5,0)]; C=[(0,0,0),(6,1,0),(7,6,1),(1,5,0),(0,0,0)]
wave=interp([(0,0,0),(4,3,0),(8,-2,0),(13,1,0)]); arc=G.ArcCurve(G.Arc(W,5,1.5707963267948966)); ln=line((0,0,0),(10,0,0)); up=line((14,4,0),(14,12,0))
sq=G.PolylineCurve(pts([(0,0,0),(10,0,0),(10,6,0),(4,6,0),(4,10,0),(0,10,0),(0,0,0)])); half=G.PolyCurve(); half.Append(G.Arc(W,5,3.141592653589793)); half.Append(G.Line(P(-5,0,0),P(5,0,0)))
def off(c,d,style=G.CurveOffsetCornerStyle.Sharp): return list(c.Offset(W,d,T,style) or [])   # (d > 0: to the right of the way it runs)
E=G.CurveEnd.End; S=G.CurveExtensionStyle; N=G.BlendContinuity
def blend(a,b,c): return G.Curve.CreateBlendCurve(a,a.Domain.T1,False,c,b,b.Domain.T0,True,c)   # (the one that is told where; the one with two curves alone makes longer handles)
def middle(l): return [min(l,key=lambda c:c.GetLength())]
R={'interp5':lambda:[interp(A)],'interp3':lambda:[interp(B)],'interp2':lambda:[interp([(0,0,0),(3,4,0)])],'interp_closed':lambda:[interp(C,G.CurveKnotStyle.ChordPeriodic)],
 'parabola3':lambda:[G.NurbsCurve.CreateParabolaFromPoints(P(0,0,0),P(3,4,0),P(10,0,0))],'parabola_vertex':lambda:[G.NurbsCurve.CreateParabolaFromVertex(P(4,3,0),P(0,0,0),P(10,1,0))],'parabola_focus':lambda:[G.NurbsCurve.CreateParabolaFromFocus(P(4,3,0),P(0,0,0),P(10,1,0))],
 'offset_half_out':lambda:off(half,1),'offset_half_in':lambda:off(half,-1),'extend_smooth':lambda:[wave.Extend(E,5.0,S.Smooth)],'extend_arc':lambda:[wave.Extend(E,5.0,S.Arc)],'extend_line':lambda:[wave.Extend(E,5.0,S.Line)],
 'fillet_lines':lambda:middle(list(G.Curve.CreateFilletCurves(ln,P(9,0,0),up,P(14,5,0),2,False,True,True,T,1e-4))),'fillet_wave':lambda:middle(list(G.Curve.CreateFilletCurves(wave,wave.PointAtNormalizedLength(0.95),line((13,1,0),(8,9,0)),P(12.5,1.8,0),1,False,True,True,T,1e-4))),
 'blend_g0':lambda:[G.Curve.CreateBlendCurve(ln,up,N.Position)],'blend_g1':lambda:[blend(ln,up,N.Tangency)],'blend_g2':lambda:[blend(ln,up,N.Curvature)],'blend_wave':lambda:[blend(wave,line((20,5,0),(20,9,0)),N.Curvature)],
 'arcblend':lambda:[G.Curve.CreateArcBlend(P(10,0,0),V(1,0,0),P(14,4,0),V(0,1,0),1.0)]}
for n,c in (('wave',wave),('arc',arc),('L_sharp',sq),('L_round',sq)):
    for s,d in (('left',-1),('right',1)): R['offset_%s_%s'%(n,s)]=(lambda c=c,d=d,n=n: off(c,d,G.CurveOffsetCornerStyle.Round if n=='L_round' else G.CurveOffsetCornerStyle.Sharp))
most=0.0; bad=0; M=[]
for n,l in ours.items():   # blends of chance: worst of them all
    if not n.startswith('chance'): continue
    g=[N.Position,N.Tangency,N.Curvature]; a,b=[G.NurbsCurve.Create(False,3,pts(x)) for x in l[:2]]; c=G.Curve.CreateBlendCurve(a,a.Domain.T1,False,g[int(n[7])],b,b.Domain.T0,True,g[int(n[8])])
    far=max(P(*x).DistanceTo(c.PointAt(c.ClosestPoint(P(*x))[1])) for x in l[2])/c.GetLength(); most=max(most,far); M.append(far)
    if far>1e-6: bad+=1; print(n,'apart %.1e'%far)
print('blends of chance:',len(M),'apart by more than 1e-6:',bad,'most %.1e'%most)
for n,l in ours.items():
    if n.startswith('chance'): continue
    try: q=[x for x in R[n]() if x]
    except Exception as e: print(n,'RHINO',str(e)[:90]); continue
    if not q: print(n,'ours',len(l),'Rhino: nothing'); continue
    far=0.0; length=0.0
    for w in l:
        a=[P(*x) for x in w]; length+=sum(a[i].DistanceTo(a[i+1]) for i in range(64))
        for x in a: far=max(far,min(x.DistanceTo(c.PointAt(c.ClosestPoint(x)[1])) for c in q))
    print(n,'ours',len(l),'Rhino',len(q),'chords %.5f Rhino %.5f'%(length,sum(c.GetLength() for c in q)),'apart %.1e'%far, '' if far<1e-4 else 'start %s end %s'%(q[0].PointAtStart,q[0].PointAtEnd))
