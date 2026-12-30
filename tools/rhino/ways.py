# The ways of Rhino 8 beside ours: tools/fb/fb_rhino_ways.cpp writes what goes in and what comes out of us. How to run: tools/rhino/mac_rhino.py. Commands: tools/rhino/commands.py.
import os
exec(open(os.path.join(os.path.dirname(os.path.abspath(HERE)),'commands.py')).read())
import json, math
O={}
for l in open(D+'ways.jsonl'): r=json.loads(l); O[r['name']]=r
only=os.path.exists(D+'only') and open(D+'only').read().split()   # names of parts, to look at some alone
def part(n): return not only or n in only
def read(n):
    h=Rhino.RhinoDoc.CreateHeadless(None); h.ModelUnitSystem=Rhino.UnitSystem.Millimeters; h.Import(D+n+'.step'); g=[o.Geometry.Duplicate() for o in h.Objects]; h.Dispose()
    if len(g)!=1: print('READ',n,len(g))
    g=g[0]; return g.ToBrep() if isinstance(g,(G.Extrusion,G.Surface)) else g
def ins(n):
    r=[]; k=0
    while os.path.exists(D+'i_%s_%d.step'%(n,k)): r.append(read('i_%s_%d'%(n,k))); k+=1
    return r
def outs(n): return [read('o_%s_%d'%(n,k)) for k in range(len(O[n].get('made',[])))]
def area(b): return G.AreaMassProperties.Compute(b,True,False,False,False,1e-9,1e-9).Area
def said(b):
    if isinstance(b,G.Curve): return 'curve of length %.6f'%b.GetLength()
    return '%d faces %s%s area %.6f%s'%(b.Faces.Count,'solid' if b.IsSolid else 'open','' if b.IsValid else ' NOT VALID',area(b),' volume %.6f'%abs(b.GetVolume(1e-9,1e-9)) if b.IsSolid else '')
def ours(n): return O[n].get('refused') and 'refused: '+O[n]['refused'] or ' + '.join('%d faces %s area %.6f%s'%(m['faces'],'solid' if m['solid'] else 'open',m['area'],' volume %.6f'%m['volume'] if m['solid'] else '') for m in O[n]['made'])
def grid(b,n=24):   # places within the faces
    r=[]
    for f in b.Faces:
        u,v=f.Domain(0),f.Domain(1)
        for i in range(n+1):
            for j in range(n+1):
                a,c=u.ParameterAt(i/n),v.ParameterAt(j/n)
                if f.IsPointOnFace(a,c)!=G.PointFaceRelation.Exterior: r.append(f.PointAt(a,c))
    return r
def apart(A,B):   # the most that a place of the one is from the other
    if not A or not B: return float('nan')
    return max(max(min(b.ClosestPoint(p).DistanceTo(p) for b in Y) for x in X for p in grid(x)) for X,Y in ((A,B),(B,A)))
def beside(n,R,name=None): print(name or n,'| Rhino:',' + '.join(map(said,R)) or 'nothing','| ours:',ours(n),'| apart %.2e'%apart(R,outs(n)) if R and 'made' in O[n] else '')
U=P.Unset; T=1e-5

if part('chamfer'):
    print('--- Chamfer (command): how far the ends of the straight piece are from ours; along the curve and straight from the corner')
    for n in [n for n in O if n.startswith('ch_')]:
        c=ins(n); q=O[n]; v=show('Top',G.BoundingBox(-13,-5,0,15,13,0))
        for again in range(3):   # (a press is lost now and then)
            clear(); [add(x) for x in c]; said_,made=run('_-Chamfer _FirstDistance=%g _SecondDistance=%g _Join=_No _Trim=_Yes'%tuple(q['by']),q['pick'],v,quiet=True); L=[o.Geometry for o in Doc.Objects]
            if len(L)==3: break
        s=[x for x in L if isinstance(x,G.LineCurve) and all(min(min(y.PointAtStart.DistanceTo(e),y.PointAtEnd.DistanceTo(e)) for y in L if y is not x)<1e-6 for e in (x.PointAtStart,x.PointAtEnd))]
        if len(L)!=3 or not s: print(n,'Rhino: %d curves | ours'%len(L),q.get('ends') or q['refused']); print(said_); continue
        s=min(s,key=lambda x:x.GetLength()); e=[s.PointAtStart,s.PointAtEnd]
        if 'ends' not in q: print(n,'Rhino',[str(x) for x in e],'ours refused',q['refused']); continue
        w=[P(*x) for x in q['ends']]; k=P(*q['corner'])
        if e[0].DistanceTo(w[0])+e[1].DistanceTo(w[1])>e[1].DistanceTo(w[0])+e[0].DistanceTo(w[1]): e.reverse()
        print(n,'asked',q['by'],'| straight from the corner: Rhino %.6f %.6f, ours %.6f %.6f'%tuple(x.DistanceTo(k) for x in e+w),'| ends apart %.2e %.2e'%(e[0].DistanceTo(w[0]),e[1].DistanceTo(w[1])))

def share(c,p): t=c.ClosestPoint(p)[1]; return c.GetLength(G.Interval(c.Domain.T0,t))/c.GetLength() if t>c.Domain.T0 else 0.0
def par(c,p): return c.Domain.NormalizedParameterAt(c.ClosestPoint(p)[1])
if part('sweep2'):
    print('--- Sweep2: Rhino (Brep.CreateFromSweep, SweepTwoRail) and ours; which share of the length of rail A lies across which of rail B')
    for n in [n for n in O if n.startswith('s2_')]:
        a,b,s=ins(n[0:]); W=outs(n)
        for how,f in (('CreateFromSweep',lambda: G.Brep.CreateFromSweep(a,b,[s],False,T)),('SweepTwoRail',lambda: two.PerformSweep(a,b,[s]))):
            two=G.SweepTwoRail(); two.SweepTolerance=T; two.AngleToleranceRadians=0.001
            try: R=list(f() or [])
            except Exception as x: print(n,how,str(x)[:100]); continue
            beside(n,R,n+' '+how)
            def pairs(B):
                l=[]
                for x in B:
                    for f_ in x.Faces:
                        for d in (0,1):
                            i=f_.Domain(1-d); m=[f_.TrimAwareIsoCurve(d,i.ParameterAt(k/10)) for k in range(0,11)]; m=[y[0] for y in m if len(y)]
                            if not m: continue
                            def ends(y): return (y.PointAtStart,y.PointAtEnd) if a.PointAt(a.ClosestPoint(y.PointAtStart)[1]).DistanceTo(y.PointAtStart)<a.PointAt(a.ClosestPoint(y.PointAtEnd)[1]).DistanceTo(y.PointAtEnd) else (y.PointAtEnd,y.PointAtStart)
                            e=[ends(y) for y in m]
                            if all(a.PointAt(a.ClosestPoint(p)[1]).DistanceTo(p)<1e-3 and b.PointAt(b.ClosestPoint(q)[1]).DistanceTo(q)<1e-3 for p,q in e): l+=[(share(a,p),share(b,q),par(a,p),par(b,q)) for p,q in e]
                return l
            l=pairs(R)
            if l: print('     length A/B:',' '.join('%.3f/%.3f'%x[:2] for x in l),'most apart %.4f'%max(abs(x[0]-x[1]) for x in l),'| parameter A/B most apart %.4f'%max(abs(x[2]-x[3]) for x in l))
        l=pairs(W)
        if l: print('     ours, length: most apart %.4f'%max(abs(x[0]-x[1]) for x in l))
if part('sweep2rule'):
    print('--- Sweep2: how the section leans. Both keep it at the angle it had to the plane of the way from rail to rail and a middle direction; Rhino takes A\' + B\' as the parameters of the rails go, we the sum of the unit ones')
    def unit(v): v=V(v); v.Unitize(); return v
    def tipdir(B,pa,pb):   # the edge that goes from pa to pb: where its middle is
        y=min((e for x in B for e in x.Edges),key=lambda e:min(e.PointAtStart.DistanceTo(pa)+e.PointAtEnd.DistanceTo(pb),e.PointAtEnd.DistanceTo(pa)+e.PointAtStart.DistanceTo(pb)))
        return y.PointAtNormalizedLength(0.5)-(pa+(pb-pa)*0.5)
    for n in ('line_line','line_uneven_line','line_spline','splines','line_humped'):
        a,b,s=ins('s2_'+n); W=outs('s2_'+n); pa,pb=a.PointAtEnd,b.PointAtEnd; c=pb-pa; w=tipdir(W,pa,pb); print(n,'domains as read',a.Domain.Length,b.Domain.Length,'lengths %.3f %.3f'%(a.GetLength(),b.GetLength()))
        c0=b.PointAtStart-a.PointAtStart; m0=s.PointAtNormalizedLength(0.5)-(a.PointAtStart+c0*0.5)
        def rule(wa,wb):   # the section kept at the same angle to the plane of the chord and wa*A' + wb*B'
            def fr(t,c): x=unit(c); z=unit(V.CrossProduct(t,x)); return x,V.CrossProduct(z,x),z
            A0,A1,B0,B1=a.DerivativeAt(a.Domain.T0,1)[1],a.DerivativeAt(a.Domain.T1,1)[1],b.DerivativeAt(b.Domain.T0,1)[1],b.DerivativeAt(b.Domain.T1,1)[1]
            x,y,z=fr(A0*wa(A0)+B0*wb(B0),c0); X,Y,Z=fr(A1*wa(A1)+B1*wb(B1),c); return X*(m0*x)+Y*(m0*y)+Z*(m0*z)
        for la,lb in ((None,None),(1,1),(1,10),(10,1),(a.GetLength(),b.GetLength())):
            if la: a.Domain=G.Interval(0,la); b.Domain=G.Interval(0,lb)
            for how in ('CreateFromSweep','legacy'):
                t=G.SweepTwoRail(); t.UseLegacySweeper=how=='legacy'; t.SweepTolerance=T
                R=list((t.PerformSweep(a,b,[s]) if how=='legacy' else G.Brep.CreateFromSweep(a,b,[s],False,T)) or [])
                if not R: print('  none'); continue
                r=tipdir(R,pa,pb); u=lambda v:1/v.Length; o=lambda v:1.0
                print('  domains %s %-15s section at the end: from ours %.4f deg; from the rule of raw derivatives %.4f, of unit ones %.4f | apart %.2e'%((la,lb),how,math.degrees(V.VectorAngle(r,w)),math.degrees(V.VectorAngle(r,rule(o,o))),math.degrees(V.VectorAngle(r,rule(u,u))),apart(R,W)))
if part('sweep1'):
    print('--- Sweep1 (Brep.CreateFromSweep) and ours')
    for n in [n for n in O if n.startswith('s1_')]:
        a,s=ins(n)
        for k in (T,1e-3):
            R=[x.CapPlanarHoles(1e-3) or x for x in (G.Brep.CreateFromSweep(a,[s],False,k) or [])]; beside(n,R,n+' tolerance %g'%k)
if part('loft'):
    print('--- Loft (Brep.CreateFromLoft) and ours; closed sections given to Rhino begin where a seam of ours is')
    for n in [n for n in O if n.startswith('lo_')]:
        base,style=n.rsplit('_',1); c=ins(base); W=outs(n)
        for i,x in enumerate(c):   # a place where an edge of ours goes from section to section
            if x.IsClosed:
                e=[q.PointA for b in W for y in b.Edges if abs(y.PointAtStart.Z-y.PointAtEnd.Z)>1e-6 for q in (G.Intersect.Intersection.CurvePlane(y,G.Plane(P(0,0,x.PointAtStart.Z),V.ZAxis),1e-9) or [])]
                far=[t for t in e if (t.X<0 and t.Y<0)] or e
                if far: x.ChangeClosedCurveSeam(x.ClosestPoint(far[0])[1])
        R=[x.CapPlanarHoles(1e-3) or x for x in (G.Brep.CreateFromLoft(c,U,U,G.LoftType.Normal if style=='normal' else G.LoftType.Straight,False) or [])]; beside(n,R); print('     the sections are off the surface by: Rhino %.1e, ours %.1e'%tuple(max(min(b.ClosestPoint(q).DistanceTo(q) for b in B) for x in c for q in [x.PointAtNormalizedLength(j/50) for j in range(51)]) for B in (R,W)) if R else '')
        if base.startswith('lo_open') and style=='straight':
            for who,B in (('Rhino',R),('ours',W)):
                f=B[0].Faces[0]; d=[d for d in (0,1) if abs(f.IsoCurve(d,f.Domain(1-d).Mid).PointAtStart.Z-f.IsoCurve(d,f.Domain(1-d).Mid).PointAtEnd.Z)>1][0]; l=[]
                for j in range(11):
                    y=f.IsoCurve(d,f.Domain(1-d).ParameterAt(j/10)); q=sorted((y.PointAtStart,y.PointAtEnd),key=lambda z:z.Z); l.append((share(c[0],q[0]),share(c[1],q[1]),par(c[0],q[0]),par(c[1],q[1])))
                print('     %s: share of the length of the one / of the other:'%who,' '.join('%.3f/%.3f'%x[:2] for x in l),'most apart %.4f; share of the parameter most apart %.4f'%(max(abs(x[0]-x[1]) for x in l),max(abs(x[2]-x[3]) for x in l)))
if part('corner'):
    print('--- the corner of chamfered edges (Brep.CreateFilletEdges, chamfer, distance from the edge)')
    b=ins('ce_box')[0]; c=P(20,30,10); three=[e.EdgeIndex for e in b.Edges if min(e.PointAtStart.DistanceTo(c),e.PointAtEnd.DistanceTo(c))<1e-6]
    for n,l in (('ce_three',three),('ce_all',list(range(12)))):
        R=list(G.Brep.CreateFilletEdges(b,l,[2.0]*len(l),[2.0]*len(l),G.BlendType.Chamfer,G.RailType.DistanceFromEdge,1e-4) or []); beside(n,R)

# --- commands that want a face, an edge or a solid pressed: seen from a corner, shaded
def look(*g):
    b=G.BoundingBox.Empty
    for x in g: b.Union(x.GetBoundingBox(True))
    v=[v for v in Doc.Views if v.ActiveViewport.Name=='Perspective'][0]; q=v.ActiveViewport; q.SetCameraLocations(b.Center,b.Center+V(1.1,-1.9,1.5)*b.Diagonal.Length); q.DisplayMode=Rhino.Display.DisplayModeDescription.FindByName('Shaded') or Rhino.Display.DisplayModeDescription.GetDisplayModes()[1]; return show('Perspective',b)
def left(ids): return sorted((o.Geometry.ToBrep() if isinstance(o.Geometry,(G.Extrusion,G.Surface)) else o.Geometry for o in Doc.Objects if o.Id not in ids),key=lambda b:-area(b) if isinstance(b,G.Brep) else 0)
def tell(n,said_,ids=(),name=None):
    R=left(ids)
    if not all(isinstance(r,G.Brep) for r in R): R=[r for r in R if isinstance(r,G.Brep)]
    beside(n,R,name)
    if not R: print('    '+said_.replace('\n','\n    '))
if part('untrim'):
    print('--- Untrim (commands): everything that is there afterwards')
    a=ins('ut_plate')[0]; l=ins('ut_ell')[0]; hole=(7-3*0.7071067812,8+3*0.7071067812,6)
    for n,c,g,p in (('ut_plate_holes','_-UntrimHoles _All=_No',a,hole),('ut_plate_border','_-UntrimBorder',a,(16,4,6)),('ut_plate_all','_-UntrimAll',a,(16,4,6)),('ut_ell_all','_-UntrimAll',l,(7,2,5))):
        for k in ('_No','_Yes'):
            m=n+('_keep' if k=='_Yes' else ''); clear(); add(g); v=look(g); s_,_=run(c+' _KeepTrimObjects='+k,[p],v,enter=1,quiet=True); tell(m,s_,name=m)
    for k in ('_No','_Yes'):
        clear(); add(a); v=look(a); s_,_=run('_-Untrim _AllSimilar=_No _KeepTrimObjects='+k,[hole],v,enter=1,quiet=True); m='ut_plate_holes'+('_keep' if k=='_Yes' else ''); tell(m,s_,name='Untrim, the edge of the hole, keep'+k)
    for k in ('_No','_Yes'):
        clear(); add(a); v=look(a); s_,_=run('_-Untrim _AllSimilar=_No _KeepTrimObjects='+k,[(20,7,6)],v,enter=1,quiet=True); print('Untrim, an outer edge, keep'+k,' + '.join(map(said,left(())))); 
    l=l.Faces[[i for i,q in enumerate(l.Faces) if q.IsPlanar() and abs(q.PointAt(q.Domain(0).Mid,q.Domain(1).Mid).Z-5)<1e-6][0]].DuplicateFace(False); print('the L alone: its surface has the area %.6f'%area(l.Faces[0].UnderlyingSurface().ToBrep()))
    for c in ('_-UntrimBorder','_-UntrimAll'):
        for k in ('_No','_Yes'): clear(); add(l); v=look(l); s_,_=run(c+' _KeepTrimObjects='+k,[(7,2,5)],v,enter=1,quiet=True); print('the L alone,',c,'keep'+k,'| Rhino:',' + '.join(map(said,left(()))))
if part('beziers'):
    print('--- ConvertToBeziers (command)')
    for n in ('bz_whole','bz_net','bz_plate'):
        g=ins(n)[0]; clear(); i=add(g); Doc.Objects.Select(i); s_,made=run('_-ConvertToBeziers',enter=2,quiet=True); still=Doc.Objects.FindId(i) is not None and bool(made); R=left((i,) if still else ()); print(n,'| made',len(made),'| the first is still there' if still else '| the first is gone' if made else '| nothing changes')
        print('     Rhino areas',sorted((round(area(b),5) for b in R),reverse=True),'faces',[b.Faces.Count for b in R],'whole surfaces',[b.IsSurface for b in R],'spans',[(b.Faces[0].SpanCount(0),b.Faces[0].SpanCount(1)) for b in R]); print('     ours       ',sorted((round(m['area'],5) for m in O[n]['made']),reverse=True),'apart %.2e'%apart(R,outs(n)))
        if not made: print('     '+s_)
def lonely(b,others):   # a place on an edge of b that nothing else is near
    e=max(b.Edges,key=lambda e:e.GetLength()); return max((e.PointAtNormalizedLength(t/20) for t in range(2,19)),key=lambda p:min(o.GetBoundingBox(True).ClosestPoint(p).DistanceTo(p) for o in others))
if part('toboundary'):
    print('--- ExtrudeCrv ToBoundary (command)')
    for n in [n for n in O if n.startswith('tb_')]:
        c,t=ins(n); clear(); i=add(c); j=add(t); v=look(c,t); Doc.Objects.Select(i); p=P(3,3,10) if n.startswith('tb_inside_box') else lonely(t,[c])   # (one face is the boundary, for Rhino: an edge between two of them would be asked about)
        s_,made=run('_-ExtrudeCrv _Solid=%s _BothSides=_No _DeleteInput=_No _ToBoundary'%('_Yes' if O[n]['lids'] else '_No'),[(p.X,p.Y,p.Z)],v,quiet=True); tell(n,s_,(i,j))
if part('boss'):
    print('--- Boss and Rib (commands)')
    base,step=ins('bo_base')[0],ins('bo_step')[0]
    for n,c,g,cmd in (('bo_straight','bo_ring',base,'_-Boss _Mode=_Straight'),('bo_draft','bo_ring',base,'_-Boss _Mode=_Tapered _DraftAngle=10'),('bo_inside','bo_low',base,'_-Boss _Mode=_Straight'),('rb_ridge','rb_ridge',step,'_-Rib _Offset=_InCurvePlane _Distance=2 _Mode=_Straight'),('rb_ridge_draft','rb_ridge',step,'_-Rib _Offset=_InCurvePlane _Distance=2 _Mode=_Tapered _DraftAngle=5'),('rb_bent','rb_bent',step,'_-Rib _Offset=_NormalToCurvePlane _Distance=2'),('rb_plan','rb_plan',step,'_-Rib _Offset=_InCurvePlane _Distance=2 _Mode=_Straight'),('rb_plan_draft','rb_plan',step,'_-Rib _Offset=_InCurvePlane _Distance=2 _Mode=_Tapered _DraftAngle=5')):
        x=ins(c)[0]; clear(); i=add(x); add(g); v=look(x,g); Doc.Objects.Select(i); s_,_=run(cmd,[(12,-12,4)],v,quiet=True); tell(n,s_,(i,))
    print('  (a straight curve has no plane of its own: Rhino takes the construction plane, so a straight ridge goes with InCurvePlane; square to the plane of its curve a rib has no draft there)')
if part('points'):
    print('--- CurveThroughPt (command): the order in which the points are gone through')
    import random
    random.seed(4); sets=[('zigzag',[(0,0,0),(10,1,0),(3,2,0),(7,-1,0),(5,5,0)]),('row shuffled',[(6,0,0),(2,0,0),(8,0,0),(0,0,0),(4,0,0)]),('ring shuffled',[(round(8*math.cos(k*0.7),4),round(8*math.sin(k*0.7),4),0) for k in (4,1,6,0,3,7,2,5)])]+[('chance %d'%k,[(random.uniform(0,10),random.uniform(0,10),0) for _ in range(7)]) for k in range(6)]
    for n,q in sets:
        for how in ('order of making','reversed'):
            clear(); ids=[add(G.Point(P(*p))) for p in q]; o=list(range(len(q)))
            if how=='reversed': o.reverse()
            [Doc.Objects.Select(ids[k]) for k in o]; _,made=run('_-CurveThroughPt _Degree=3 _CurveType=_Interpolate _Closed=_No _Enter',quiet=True); c=[m.Geometry for m in made]
            if not c: print(n,'nothing',_); continue
            c=c[0]; at=sorted(range(len(q)),key=lambda k:c.ClosestPoint(P(*q[k]))[1]); g=[P(*p) for p in q]; far=max(c.PointAt(c.ClosestPoint(p)[1]).DistanceTo(p) for p in g); s_=[min(range(len(q)),key=lambda k:g[k].DistanceTo(p)) for p in G.Point3d.SortAndCullPointList(g,1e-6)]
            def greedy(o):
                r=[o[0]]; w=list(o[1:])
                while w: k=min(w,key=lambda k:g[k].DistanceTo(g[r[-1]])); r.append(k); w.remove(k)
                return r
            print(n,'picked',o,'gone through',at,'(off by %.0e)'%far,'as picked' if at==o else '','as SortAndCullPointList' if at in (s_,s_[::-1]) else 'SortAndCullPointList: %s'%s_,'| nearest next from the first picked:',greedy(o))
clear()
