import os
# Offsets, hollowed solids, moved faces, longer sheets: made by Rhino 8 of the same input, beside what the fast engine made (tools/fb/fb_rhino_edit.cpp makes the files). In Rhino only,
# in a document without a window; the open ones are left alone.
import Rhino, json, math, System
import Rhino.Geometry as G
from System.Collections.Generic import List
D=os.path.expanduser(os.environ.get('GEONEL_DIR','~/geonel')) + '/build/rhino_edit_check/'; T=1e-4; P=G.Point3d; V=G.Vector3d
ours={}
for l in open(D+'ours.jsonl'):
    r=json.loads(l); ours[r['name']]=r
h=Rhino.RhinoDoc.CreateHeadless(None)
try:
    h.ModelUnitSystem=Rhino.UnitSystem.Millimeters
    def load(n):
        for o in list(h.Objects): h.Objects.Delete(o,True)
        h.Import(D+n+'.step'); B=[]
        for o in h.Objects:
            g=o.Geometry
            if isinstance(g,G.Extrusion): g=g.ToBrep()
            if isinstance(g,G.Brep): B.append(g.DuplicateBrep())
        return B
    def meas(b):
        a=G.AreaMassProperties.Compute(b,True,False,False,False); v=G.VolumeMassProperties.Compute(b) if b.IsSolid else None
        return (b.Faces.Count,b.IsSolid,b.IsValid,a.Area if a else 0,abs(v.Volume) if v else 0.0)
    print('--- read back')
    for n,r in ours.items():
        if 'refused' in r: print(n,'refused by ours',r['refused']); continue
        B=load('o_'+n)
        if len(B)!=1: print(n,'READ',len(B)); continue
        m=meas(B[0]); da=abs(m[3]-r['area'])/r['area']; dv=abs(m[4]-r['volume'])/r['volume'] if r['volume'] else 0
        print(n,'ok' if m[2] and m[1]==(r['volume']>0) and da<1e-5 and dv<1e-5 else 'BAD','faces',m[0],'solid',m[1],'valid',m[2],'dA %.1e dV %.1e'%(da,dv))
    I=dict((n,load('i_'+n)[0]) for n in ('box','soft','ball','bump','sheet','L','pyr','rod'))
    def say(n,bs):
        r=ours.get(n,{}); bs=[b for b in (bs or []) if b is not None]
        if not bs: print(n,'rhino none | ours',r.get('refused') or 'area %.8g vol %.8g'%(r['area'],r['volume'])); return
        for b in bs[:3]:
            m=meas(b); print(n,'of',len(bs),'rhino faces',m[0],'solid',m[1],'valid',m[2],'area %.8g vol %.8g | ours'%(m[3],m[4]),r.get('refused') or 'faces %d area %.8g vol %.8g'%(r['faces'],r['area'],r['volume']))
    def run(n,f):
        try: say(n,f())
        except Exception as e: print(n,'ERR',str(e)[:160])
    def top(b,z,flat=True):
        l=List[int]()
        for f in b.Faces:
            if f.IsPlanar(1e-6):
                ok,q=f.TryGetPlane(1e-6)
                if abs(q.Origin.Z-z)<1e-6 and abs(q.ZAxis.Z)>0.999: l.Add(f.FaceIndex)
        return l
    print('--- shells')
    run('shell_soft_thick_open',lambda: G.Brep.CreateShell(I['soft'],top(I['soft'],30),2.5,T)); run('shell_soft_thin_open',lambda: G.Brep.CreateShell(I['soft'],top(I['soft'],30),1.0,T)); run('shell_ball_open',lambda: G.Brep.CreateShell(I['ball'],top(I['ball'],16),1.0,T))
    run('shell_box_open',lambda: G.Brep.CreateShell(I['box'],top(I['box'],30),1.0,T)); run('shell_box_out',lambda: G.Brep.CreateShell(I['box'],top(I['box'],30),-1.0,T)); run('shell_bump_open',lambda: G.Brep.CreateShell(I['bump'],top(I['bump'],0),0.5,T)); run('shell_pyr_open',lambda: G.Brep.CreateShell(I['pyr'],top(I['pyr'],4),0.5,T))
    print('--- offsets')
    def off(n,d,solid,extend):
        r=G.Brep.CreateOffsetBrep(I[n],d,solid,extend,T); return list(r[0]) if isinstance(r,tuple) else list(r)
    for n,i,d,s,x in (('offset_box_sharp','box',1.0,False,True),('offset_box_round','box',1.0,False,False),('offset_L_round','L',1.0,False,False),('offset_bump_sharp','bump',0.5,False,True),('offset_bump_round','bump',0.5,False,False),('offset_sheet','sheet',0.5,False,True),('offset_sheet_solid','sheet',0.5,True,True)): run(n,lambda: off(i,d,s,x))
    print('--- moved faces')
    def move(n,z,v):
        b=I[n].DuplicateBrep(); c=List[G.ComponentIndex]()
        for f in top(b,z): c.Add(G.ComponentIndex(G.ComponentIndexType.BrepFace,f))
        ok=b.TransformComponent(c,G.Transform.Translation(v),T,10.0,False)
        return [b] if ok else []
    run('move_box_up',lambda: move('box',30,V(0,0,5))); run('move_box_slant',lambda: move('box',30,V(3,0,5))); run('move_pyr_down',lambda: move('pyr',4,V(0,0,-1)))
    print('--- longer sheets')
    s=I['sheet'].Faces[0]
    for smooth in (True,False):
        for side in (G.IsoStatus.West,G.IsoStatus.South,G.IsoStatus.East,G.IsoStatus.North):
            e=I['sheet'].Surfaces[0].Extend(side,1.5,smooth); a=G.AreaMassProperties.Compute(e) if e else None; print('smooth' if smooth else 'line',side,'area %.8g'%a.Area if a else None,'|',' '.join('%.8g'%ours[k]['area'] if 'area' in ours[k] else ours[k]['refused'] for k in sorted(ours) if k.startswith('extend_'+('smooth' if smooth else 'line'))))
    print('--- frames on the sheet'); w=[0,0,0]
    for l in open(D+'frames.txt'):
        q=[float(x) for x in l.split()]; ok,u,v=s.ClosestPoint(P(*q[:3])); ok,f=s.FrameAt(u,v); w=[max(w[0],f.Origin.DistanceTo(P(*q[:3]))),max(w[1],V.VectorAngle(f.XAxis,V(*q[3:6]))),max(w[2],V.VectorAngle(f.ZAxis*(-1 if s.OrientationIsReversed else 1),V(*q[6:9])))]
    print('origin %.2g, x turned by %.3g, z by %.3g'%tuple(w))
finally:
    h.Dispose()
