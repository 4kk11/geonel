// g++ -std=c++17 -O2 -ffp-contract=off -pthread -Iinclude docs/code-cad/probe_names.cpp -o /tmp/probe_names && /tmp/probe_names
// how well do three ways of pointing at an edge survive a change of the parameters?
#include "geonel/fillet.hpp"
#include "geonel/many.hpp"
#include "geonel/make.hpp"
#include "geonel/swallow.hpp"
#include <chrono>
#include <random>
#include <cstdio>
using namespace geonel;
using S=std::string;
struct Named { Solid s; std::vector<S> n; };
static bool eq(const P3&a,const P3&b){return a.x==b.x&&a.y==b.y&&a.z==b.z;}
static bool same(const Surf&a,const Surf&b){ if(a.kind!=b.kind||a.r!=b.r||a.r2!=b.r2||a.cp.size()!=b.cp.size())return false; if(a.kind==Surf::BSpline)return eq(a.cp[0],b.cp[0])&&eq(a.cp.back(),b.cp.back()); return eq(a.f.o,b.f.o)&&eq(a.f.z,b.f.z)&&eq(a.f.x,b.f.x);}
static std::vector<S> carry(const Solid&R,std::vector<const Named*> from){ std::vector<S> o; for(auto&f:R.f){ S k="?"; for(auto*q:from) for(size_t i=0;k=="?"&&i<q->s.f.size();++i) if(same(q->s.f[i].s,f.s)) k=q->n[i]; o.push_back(k);} return o;}
static Named box(const S&id,P3 lo,P3 hi){ return {makeBox(lo,hi),{id+".bottom",id+".top",id+".front",id+".right",id+".back",id+".left"}}; }
static Named cyl(const S&id,P3 o,double r,double h){ Frame f; f.o=o; return {makeCylinder(f,r,h),{id+".bottom",id+".top",id+".side"}}; }
static ManyOptions mo(){ ManyOptions o; o.bo.merge=1; return o; }
struct P { double W=80,D=50,H=10,bx=30,by=28,rb=10; int n=3; double rh=3; double slot=0; double cx=10; };
struct Ref { S a,b; };
static std::vector<std::array<int,2>> sides(const Solid&s){ std::vector<std::array<int,2>> r(s.e.size(),{-1,-1}); for(size_t f=0;f<s.f.size();++f) for(auto&g:s.f[f].rings) for(auto&h:g.h) (r[h.e][0]<0?r[h.e][0]:r[h.e][1])=(int)f; return r;}
static P3 mid(const Edge&e){return e.c.eval(0.5*(e.t0+e.t1));}
static std::vector<int> byName(const Named&b,const Ref&r){ std::vector<int> o; auto s=sides(b.s); for(size_t e=0;e<s.size();++e) if(s[e][1]>=0){ const S&x=b.n[s[e][0]],&y=b.n[s[e][1]]; if((x==r.a&&y==r.b)||(x==r.b&&y==r.a)) o.push_back((int)e);} return o;}
static Named build(const P&p,bool round){
  Named plate=box("plate",{0,0,0},{p.W,p.D,p.H}), boss=cyl("boss",{p.bx,p.by,0},p.rb,p.H+15);
  Named b; { auto m=uniteMany({plate.s,boss.s},mo()); if(m.s.size()!=1) throw Error("x","pieces"); b.s=m.s[0]; b.n=carry(b.s,{&plate,&boss}); }
  std::vector<Named> t; for(int i=0;i<p.n;++i) t.push_back(cyl("hole["+std::to_string(i)+"]",{p.cx+i*(p.W-2*p.cx)/std::max(1,p.n-1),8,-5},p.rh,p.H+10));
  if(p.slot>0) t.push_back(box("slot",{p.slot,-5,p.H-4},{p.slot+6,p.D+5,p.H+50}));
  { std::vector<Solid> T; std::vector<const Named*> F{&b}; for(auto&x:t){T.push_back(x.s);F.push_back(&x);} auto m=subtractMany(b.s,T,mo()); if(m.s.size()!=1) throw Error("x","pieces"); Named c; c.s=m.s[0]; c.n=carry(c.s,F); b=c; }
  if(round){ std::vector<FilletPick> k; for(int e:byName(b,{"boss.side","plate.top"})) k.push_back({e,2}); if(k.empty()) throw Error("ref","the edge is gone"); FilletReport q; Solid R=fillet(b.s,k,{},&q); Named c; c.s=R; c.n=carry(R,{&b}); for(size_t f=0;f<c.n.size();++f) if(f<q.blend.size()&&q.blend[f]) c.n[f]="round"; b=c; }
  return b; }
// the truth, told by where an edge lies and not by any name
static std::vector<int> truth(const Named&b,const P&p,int what){ std::vector<int> o; const double t=1e-6; for(size_t e=0;e<b.s.e.size();++e){ bool ok=true; for(double k:{0.0,0.31,0.5,0.77,1.0}){ const Edge&E=b.s.e[e]; P3 q=E.c.eval(E.t0+k*(E.t1-E.t0)); double hx=p.cx; 
   if(what==0) ok=ok&&std::fabs(q.z-p.H)<t&&std::fabs(q.x-p.W)<t; if(what==1) ok=ok&&std::fabs(q.z-p.H)<t&&std::fabs(std::hypot(q.x-hx,q.y-8)-p.rh)<t; if(what==2) ok=ok&&std::fabs(q.z-p.H)<t&&std::fabs(q.y)<t; if(what==3) ok=ok&&std::fabs(q.z-(p.H+15))<t&&std::fabs(std::hypot(q.x-p.bx,q.y-p.by)-p.rb)<t; } if(ok)o.push_back((int)e);} return o;}
int main(){ const Ref R[4]={{"plate.top","plate.right"},{"hole[0].side","plate.top"},{"plate.top","plate.front"},{"boss.side","boss.top"}}; const char* W[4]={"right top edge","rim of the first hole","front top edge","rim of the boss"};
  P base; Named b0=build(base,true); int i0[4]; P3 p0[4]; for(int k=0;k<4;++k){ auto t=truth(b0,base,k); if(t.size()!=1){printf("base %d: %zu\n",k,t.size());return 1;} i0[k]=t[0]; p0[k]=mid(b0.s.e[t[0]]); }
  int unk=0; for(auto&n:b0.n) unk+=n=="?"; printf("base: %zu faces, %zu edges, faces without a name %d\n",b0.n.size(),b0.s.e.size(),unk);
  const char* C[5]={"width/depth/thickness","boss moved/resized","holes 3 -> 1..8","a slot added","everything"}; std::mt19937 g(7); auto u=[&](double a,double b){return std::uniform_real_distribution<>(a,b)(g);};
  long tot[3][3]={},all=0; for(int c=0;c<5;++c){ int n=0,ref=0; long good[3]={},wrong[3]={},gone[3]={}; S why; for(int it=0;it<200;++it){ P p; if(c==0||c==4){p.W=u(60,140);p.D=u(45,90);p.H=u(5,25);} if(c==1||c==4){p.bx=u(20,40);p.by=u(26,30);p.rb=u(5,12);} if(c==2||c==4)p.n=1+(int)u(0,7.99); if(c==3||c==4)p.slot=u(48,52); 
      Named b; try{b=build(p,true);}catch(const std::exception&e){++ref;why=e.what();continue;} ++n; for(auto&x:b.n) if(x=="?") ++unk;
      for(int k=0;k<4;++k){ auto t=truth(b,p,k); std::vector<int> a[3]; if(i0[k]<(int)b.s.e.size())a[0]={i0[k]}; double best=1e300; int be=-1; for(size_t e=0;e<b.s.e.size();++e){double d;closestOnCurve(b.s.e[e].c,b.s.e[e].t0,b.s.e[e].t1,p0[k],&d); if(d<best){best=d;be=(int)e;}} a[1]={be}; a[2]=byName(b,R[k]);
        for(int w=0;w<3;++w){ if(a[w]==t)++good[w]; else if(a[w].empty())++gone[w]; else ++wrong[w]; } } }
    printf("%-24s models %d refused %d %s\n",C[c],n,ref,why.c_str()); const char* N[3]={"number","near point","name"}; for(int w=0;w<3;++w){printf("   %-11s right %4ld  silently wrong %4ld  says it is gone %4ld\n",N[w],good[w],wrong[w],gone[w]);tot[w][0]+=good[w];tot[w][1]+=wrong[w];tot[w][2]+=gone[w];} all+=4*n; }
  printf("ALL %ld: number %ld/%ld/%ld near %ld/%ld/%ld name %ld/%ld/%ld; unnamed faces %d\n",all,tot[0][0],tot[0][1],tot[0][2],tot[1][0],tot[1][1],tot[1][2],tot[2][0],tot[2][1],tot[2][2],unk); (void)W;
}
