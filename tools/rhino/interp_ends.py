# How Rhino 8 ends a curve through points (and with it Loft, Pipe): in Rhino only. Found on 2026-12-24, true of every line of points tried here:
#   the direction at an end is that of the parabola through the three points there, its parameter the chord lengths (whatever the knots are):  v0 + (v0 - v1) h0 / (h0 + h1), v = chord / its length h
#   its size is the first chord by the first knot interval
import Rhino, math
import Rhino.Geometry as G
P=G.Point3d
def show(A,st=G.CurveKnotStyle.Uniform):
    c=G.Curve.CreateInterpolatedCurve([P(*a) for a in A],3,st).ToNurbsCurve(); k=[c.Knots[i] for i in range(c.Knots.Count)]; q=[c.Points[i].Location for i in range(c.Points.Count)]
    h0=k[3]-k[0]; h1=k[-1]-k[-4]; d0=(q[1]-q[0])*3/h0; d1=(q[-1]-q[-2])*3/h1
    print('knots',[round(x,6) for x in k]); print('  cp',[(round(x.X,6),round(x.Y,6),round(x.Z,6)) for x in q]); print('  d0',(round(d0.X,6),round(d0.Y,6),round(d0.Z,6)),'d1',(round(d1.X,6),round(d1.Y,6),round(d1.Z,6)),'dd0',c.DerivativeAt(k[0],2)[2],'dd1',c.DerivativeAt(k[-1],2)[2])
for A in ([(0,0,0),(1,0,0),(2,0,0)],[(0,0,0),(1,1,0),(2,0,0)],[(0,0,0),(1,0,0),(1,1,0)],[(0,0,0),(1,0,0),(3,0,0)],[(0,0,0),(1,0,0),(1,2,0)],[(0,0,0),(1,1,0),(2,0,0),(3,0,0)],[(0,0,0),(1,0,0),(1,1,0),(5,1,0)],[(0,0,0),(1,0,0),(1,1,0),(5,1,0),(7,7,0)]):
    print(A); show(A)
print('chord'); show([(0,0,0),(1,0,0),(1,2,0)],G.CurveKnotStyle.Chord); show([(0,0,0),(1,0,0),(1,2,0),(4,2,0)],G.CurveKnotStyle.Chord)
