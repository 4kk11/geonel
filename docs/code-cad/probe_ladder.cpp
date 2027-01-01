// g++ -std=c++17 -O1 -ffp-contract=off -pthread -Iinclude docs/code-cad/probe_ladder.cpp -o /tmp/probe_ladder && /tmp/probe_ladder $(find samples -name "*.st*p")
// how far do faces alone tell the edges of parts apart? the two beside it; then the faces that its ends come to; then only a point is left
#include "geonel/step_in.hpp"
#include <cstdio>
#include <fstream>
#include <sstream>
#include <map>
#include <set>
using namespace geonel;
int main(int n,char**a){ long E=0,one=0,two=0,closed=0,rest=0,files=0,bad=0; for(int i=1;i<n;++i){ std::ifstream f(a[i]); std::stringstream b; b<<f.rdbuf(); try{ auto L=readStep(b.str()); ++files; for(auto&x:L){ if(!x.ok){++bad;continue;} const Solid&s=x.s; std::vector<std::vector<int>> of(s.e.size()); std::vector<std::set<int>> at(s.v.size()); for(size_t k=0;k<s.f.size();++k)for(auto&r:s.f[k].rings)for(auto&q:r.h){of[q.e].push_back((int)k); at[s.e[q.e].v0].insert((int)k); at[s.e[q.e].v1].insert((int)k);}
   std::map<std::pair<int,int>,std::vector<int>> c; for(size_t e=0;e<of.size();++e){auto&v=of[e]; if(v.size()==2&&v[0]!=v[1]) c[{std::min(v[0],v[1]),std::max(v[0],v[1])}].push_back((int)e);}
   for(auto&q:c){E+=q.second.size(); if(q.second.size()==1){++one;continue;} std::map<std::set<int>,int> w; auto ends=[&](int e){std::set<int> z=at[s.e[e].v0]; for(int k:at[s.e[e].v1])z.insert(k); z.erase(q.first.first);z.erase(q.first.second);return z;}; for(int e:q.second)++w[ends(e)]; for(int e:q.second){ if(w[ends(e)]==1)++two; else {++rest; if(s.e[e].v0==s.e[e].v1)++closed;} } } } }catch(const std::exception&){++bad;} }
 printf("files %ld (not read, or solids of them: %ld) edges %ld: two faces %.1f%%, and the faces at the ends %.1f%%, left for a point %.1f%% (%ld, whole rings %ld)\n",files,bad,E,100.*one/E,100.*(one+two)/E,100.*rest/E,rest,closed);}
