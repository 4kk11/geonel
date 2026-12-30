# How the command Chamfer of Rhino 8 decides where a curve is cut, in placements where that is not plain: the distance met more than once, never, on the part that is made longer, none asked for.
# How to run: python3 tools/rhino/mac_rhino.py run tools/rhino/chamfer_ways.py build/chamfer      (any folder). fb_wire_fillet.hpp (chamferWires) goes the same way; tests_fast_wire_fillet has the numbers.
import os, math
exec(open(os.path.join(os.path.dirname(os.path.abspath(HERE)),'commands.py')).read())
def line(*p): return G.LineCurve(P(*p[0],0),P(*p[1],0)) if len(p)==2 else G.PolylineCurve([P(*q,0) for q in p])
def arc(c,r,a,b):   # from the angle a to b (degrees)
    f=lambda t: P(c[0]+r*math.cos(math.radians(t)),c[1]+r*math.sin(math.radians(t)),0); return G.ArcCurve(G.Arc(f(a),f((a+b)/2),f(b)))
def spline(*p): return G.NurbsCurve.Create(False,3,[P(*q,0) for q in p])
floor=line((0,0),(-9,0))       # the corner is at 0,0 with nearly all of them
hook=arc((5,0),5,180,-120)     # out of the corner upwards, over and round: 300 degrees
wave=spline((0,0),(0,12),(4,12),(5,-6),(8,-6),(9,12),(14,12))
C=[   # name, first, second, distances, places pressed (share of the length of the first, of the second)
 ('hook 8, pressed early',hook,floor,8,2,.1,.5),('hook 8, pressed between',hook,floor,8,2,.5,.5),('hook 8, pressed late',hook,floor,8,2,.95,.5),('hook 9.999',hook,floor,9.999,2,.1,.5),('hook 10, only touched',hook,floor,10,2,.1,.5),('hook 11, never',hook,floor,11,2,.1,.5),
 ('hook 6, once near the corner, once behind the end',hook,floor,6,2,.2,.5),('wave 5, more than once, pressed early',wave,floor,5,2,.08,.5),('wave 5, pressed late',wave,floor,5,2,.95,.5),('wave 5, pressed in the middle',wave,floor,5,2,.5,.5),
 ('line 9, just all of it',line((0,0),(0,9)),floor,9,2,.5,.5),('line 8.999',line((0,0),(0,9)),floor,8.999,2,.5,.5),('line 12, longer than it is',line((0,0),(0,9)),floor,12,2,.5,.5),('both longer than they are',line((0,0),(0,9)),floor,12,15,.5,.5),
 ('arc, longer than it reaches',arc((5,0),5,180,120),floor,6,2,.5,.5),('spline, longer than it reaches',spline((0,0),(0,3),(1,5),(3,6)),floor,9,2,.5,.5),
 ('none on the first',arc((5,0),5,180,60),floor,0,2,.5,.5),('none on the second',arc((5,0),5,180,60),floor,3,0,.5,.5),('none on both',arc((5,0),5,180,60),floor,0,0,.5,.5),
 ('made longer: cut on the new part of a line',line((0,6),(0,12)),floor,2,2,.5,.5),('made longer: cut on the new part of an arc',arc((5,0),5,130,40),floor,2,2,.5,.5),('made longer: cut on the old part of an arc',arc((5,0),5,160,40),floor,4,2,.5,.5),('made longer: a spline',spline((0,3),(0,5),(1,8),(4,9)),floor,2,2,.5,.5),('made longer: a spline, cut on the old part',spline((0,3),(0,5),(1,8),(4,9)),floor,5,2,.5,.5),
 ('crossing: the far side has the distance too',line((0,-9),(0,9)),floor,3,2,.8,.5),('crossing arc',arc((5,0),5,240,60),floor,4,2,.8,.5),
 ('polyline, before its joint',line((0,0),(0,4),(4,8)),floor,3,2,.2,.5),('polyline, behind its joint, pressed before it',line((0,0),(0,4),(4,8)),floor,6,2,.2,.5),('polyline, behind its joint, pressed behind it',line((0,0),(0,4),(4,8)),floor,6,2,.8,.5),('polyline that comes back, 3',line((0,0),(0,6),(2,6),(2,1),(9,1)),floor,3,2,.1,.5)]
comb=line((0,0),(0,6),(2,6),(2,1),(9,1)); tide=spline((0,0),(0,9),(3,9),(3,0.5),(5,0.5),(5,9),(9,9),(10,2),(14,2)); fan=arc((-1,5),math.sqrt(26),math.degrees(math.atan2(-5,1)),190)   # the distance is met three times by the first, more by the second; neither comes back to the other line
C+=[('comb 3, pressed at %.2f'%k,comb,floor,3,2,k,.5) for k in (.05,.14,.17,.25,.31,.34,.36,.38,.4,.45,.5,.57,.6,.63,.65,.67,.7,.95)]+[('tide 5.5, pressed at %.2f'%k,tide,floor,5.5,2,k,.5) for k in (.03,.1,.17,.2,.25,.3,.35,.4,.45,.5,.55,.6,.7,.9)]
around=G.PolyCurve(); around.Append(line((0,0),(0,4))); around.Append(arc((0,0),4,90,20)); around.Append(line((4*math.cos(math.radians(20)),4*math.sin(math.radians(20))),(9,3)))   # out, then round the corner at the very distance, then on
C+=[('ringed 4, pressed at %.2f'%k,around,floor,4,2,k,.5) for k in (.1,.3,.5,.62,.9)]
only=os.path.exists(D+'only') and open(D+'only').read().split('\n')
for n,a,b,da,db,ka,kb in C:
    if only and not any(n.startswith(x) for x in only if x): continue
    for again in range(2):
        clear(); add(a); add(b); v=show('Top',G.BoundingBox(-13,-10,0,15,13,0)); pa,pb=a.PointAtNormalizedLength(ka),b.PointAtNormalizedLength(kb)
        said,_=run('_-Chamfer _FirstDistance=%g _SecondDistance=%g _Join=_No _Trim=_Yes'%(da,db),[(p.X,p.Y,0) for p in (pa,pb)],v,quiet=True); L=[o.Geometry for o in Doc.Objects]; same=len(L)==2 and all(any(abs(x.GetLength()-y.GetLength())<1e-9 for y in (a,b)) for x in L)
        if not same: break
    f=lambda p:'(%.6f, %.6f)'%(p.X,p.Y); print('%s | asked %g %g | %s'%(n,da,db,'nothing changes' if same else '%d curves'%len(L)))
    if same: print('     '+' / '.join(said.split('\n')[-2:])[-260:]); continue
    if n[:4] in ('comb','tide'):   # every place at the distance, and which of them it is
        f=lambda t: a.PointAt(t).DistanceTo(P.Origin)-da; many=20000; at=[a.Domain.ParameterAt(i/many) for i in range(many+1)]; R=[]
        for s,t in zip(at,at[1:]):
            if (f(s)<0)!=(f(t)<0):
                g=f(s)<0
                for _ in range(60):
                    m=(s+t)/2
                    if (f(m)<0)==g: s=m
                    else: t=m
                R.append(s)
        e=[q for x in L for q in (x.PointAtStart,x.PointAtEnd) if abs(q.DistanceTo(P.Origin)-da)<1e-6]; share=lambda t:a.GetLength(G.Interval(a.Domain.T0,t))/a.GetLength(); near=lambda h:R.index(min(R,key=h))
        print('     places at the distance (share of the length): %s | Rhino takes number %s | nearest to the press by length %d, by parameter %d, straight %d'%(' '.join('%.3f'%share(t) for t in R),near(lambda t:a.PointAt(t).DistanceTo(e[0])) if e else None,near(lambda t:abs(share(t)-ka)),near(lambda t:abs(t-a.ClosestPoint(pa)[1])),near(lambda t:a.PointAt(t).DistanceTo(pa)))); continue
    for x in L: print('     %-13s %s to %s length %.6f | the ends from 0,0: %.6f %.6f'%(type(x).__name__,f(x.PointAtStart),f(x.PointAtEnd),x.GetLength(),x.PointAtStart.DistanceTo(P.Origin),x.PointAtEnd.DistanceTo(P.Origin)))
clear()
