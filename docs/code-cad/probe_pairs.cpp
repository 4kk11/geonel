// g++ -std=c++17 -O1 -ffp-contract=off -pthread -Iinclude docs/code-cad/probe_pairs.cpp -o /tmp/probe_pairs && /tmp/probe_pairs samples/rhino_made/*.step
// how many edges of real parts are told by their two faces alone?
#include "geonel/step_in.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>
#include <map>
using namespace geonel;
int main(int n,char**a){ long E=0,one=0,seam=0,files=0; std::map<size_t,long> h; for(int i=1;i<n;++i){ std::ifstream f(a[i]); std::stringstream b; b<<f.rdbuf(); try{ auto L=readStep(b.str()); ++files; for(auto&x:L){ if(!x.ok) continue; const Solid&s=x.s; std::vector<std::vector<int>> of(s.e.size()); for(size_t k=0;k<s.f.size();++k)for(auto&r:s.f[k].rings)for(auto&q:r.h)of[q.e].push_back((int)k); std::map<std::pair<int,int>,long> c; for(auto&v:of){ if(v.size()!=2)continue; if(v[0]==v[1]){++seam;continue;} ++c[{std::min(v[0],v[1]),std::max(v[0],v[1])}]; } for(auto&q:c){E+=q.second; if(q.second==1)++one; h[q.second]+=q.second;} } }catch(const std::exception&){}}
 printf("files %ld edges %ld (seams %ld apart) alone %ld = %.1f%%\n",files,E,seam,one,100.0*one/E); for(auto&x:h) if(x.first<6)printf(" shared by %zu: %ld\n",x.first,x.second);}
