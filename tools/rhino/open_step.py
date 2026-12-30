# The STEP files of tools/fb/fb_rhino_open.cpp opened in Rhino 8 (documents without a window) and held against ours.jsonl. How to run: tools/rhino/mac_rhino.py.
# Looked at: how many solids, sheets, faces, curves, points; valid; areas; free edges; lengths; closed or not; how far our places are from what Rhino has; the side a face looks to.
import Rhino, json
import Rhino.Geometry as G
P=G.Point3d; V=G.Vector3d
def flat(doc):   # everything in the document, what is in blocks where it stands
    r=[]
    def add(o,x):
        if isinstance(o,Rhino.DocObjects.InstanceObject):
            for q in o.InstanceDefinition.GetObjects(): add(q,x*o.InstanceXform)
            return
        g=o.Geometry.Duplicate(); g.Transform(x)
        if isinstance(g,G.Extrusion): g=g.ToBrep()
        if isinstance(g,G.Surface): g=g.ToBrep()
        r.append(g)
    for o in doc.Objects: add(o,G.Transform.Identity)
    return r
def rel(a,b): return abs(a-b)/max(abs(b),1e-300)
def area(b): return G.AreaMassProperties.Compute(b,True,False,False,False).Area
total=0; bad=0; worst={'area':0,'rim':0,'length':0,'face place':0,'curve place':0,'point place':0,'volume':0}; turned=[]
for line in open(D+'ours.jsonl'):
    r=json.loads(line); n=r['name']; k=r['unit']/1e-3; total+=1; say=[]
    h=Rhino.RhinoDoc.CreateHeadless(None); h.ModelUnitSystem=Rhino.UnitSystem.Millimeters
    ok=h.Import(D+n+'.step'); L=flat(h); h.Dispose()
    if not ok: say.append('import says no')
    B=[g for g in L if isinstance(g,G.Brep)]; C=[g for g in L if isinstance(g,G.Curve)]; Q=[g.Location for g in L if isinstance(g,G.Point)]; other=[type(g).__name__ for g in L if not isinstance(g,(G.Brep,G.Curve,G.Point))]
    if other: say.append('also %s'%other)
    if any(not g.IsValid for g in L): say.append('not valid')
    size=1
    def top(what,v,limit):
        worst[what]=max(worst[what],v)
        if v>limit: say.append('%s off by %.2e'%(what,v))
    S=list(r['sheets']); solids=[]
    if r['solids']:   # by volume, the sheets are the others
        for v in r['solids']:
            m=[b for b in B if b.IsSolid and rel(abs(b.GetVolume()),v*k**3)<1e-5]
            if len(m)!=1: say.append('solid of volume %.6g: %d'%(v,len(m)))
            else: top('volume',rel(abs(m[0].GetVolume()),v*k**3),1e-6); B.remove(m[0]); solids.append(m[0])
    f=sum(s['faces'] for s in S); shells=sum(s['shells'] for s in S)
    if sum(b.Faces.Count for b in B)!=f: say.append('faces %d, ours %d'%(sum(b.Faces.Count for b in B),f))
    if len(B)!=shells: say.append('sheets %d, ours %d'%(len(B),shells))
    if S and B:
        top('area',rel(sum(area(b) for b in B),sum(s['area'] for s in S)*k*k),1e-6)
        rim=sum(e.GetLength() for b in B for e in b.Edges if e.Valence==G.EdgeAdjacency.Naked); ours=sum(s['rim'] for s in S)*k
        if ours>0: top('rim',rel(rim,ours),1e-6)
        elif rim>1e-9: say.append('free edges %.6g, ours none'%rim)
        far=0; back=0; count=0
        for s in S:
            size=max(size,s['area']**0.5*k)
            for p,q in s['spots']:
                p=P(*p)*k; best=None
                for b in B:
                    t=b.ClosestPoint(p,0.0)
                    if t[0] and (best is None or t[1].DistanceTo(p)<best[0]):
                        c=t[2]; nn=t[5]; best=(t[1].DistanceTo(p),nn)
                far=max(far,best[0]/size); count+=1
                if best[1]*V(*q)<0.99: back+=1
        top('face place',far,1e-6)
        if back: turned.append('%s %d/%d'%(n,back,count)); say.append('looks the other way at %d of %d places'%(back,count))
    if len(C)!=len(r['wires']): say.append('curves %d, ours %d'%(len(C),len(r['wires'])))
    kinds=[]
    for w in r['wires']:
        if not C: break
        A=[P(*p)*k for p in w['at']]; far=[max(c.PointAt(c.ClosestPoint(p)[1]).DistanceTo(p) for p in A) for c in C]; i=far.index(min(far)); c=C[i]; l=w['length']*k
        top('curve place',far[i]/l,1e-6); top('length',rel(c.GetLength(),l),1e-6); kinds.append(type(c).__name__+('*%d'%c.SegmentCount if isinstance(c,G.PolyCurve) else '')+('' if w['pieces']==1 else ' for %d pieces'%w['pieces']))
        if c.IsClosed!=w['closed']: say.append('closed %s, ours %s'%(c.IsClosed,w['closed']))
        e=(c.PointAtStart.DistanceTo(A[0])+c.PointAtEnd.DistanceTo(A[-1]))/l
        if e>1e-6 and not c.IsClosed: say.append('runs the other way' if (c.PointAtStart.DistanceTo(A[-1])+c.PointAtEnd.DistanceTo(A[0]))/l<1e-6 else 'ends apart by %.1e'%e)
        elif e>1e-6: kinds[-1]+=' (begins elsewhere)'
    if len(Q)!=len(r['points']): say.append('points %d, ours %d'%(len(Q),len(r['points'])))
    for p in r['points']:
        if Q: top('point place',min(q.DistanceTo(P(*p)*k) for q in Q),1e-6)
    bad+=bool(say); print(n,'BAD' if say else 'ok','; '.join(say+kinds))
print('files %d, with something to say %d'%(total,bad)); print('most: '+', '.join('%s %.1e'%x for x in worst.items())); print('looking the other way:',turned or 'none')
