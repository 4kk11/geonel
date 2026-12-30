// geonel_wasm.cpp - the fast engine behind a few C functions, for WebAssembly: texts of STEP files in, the text of the
// result out (geonel/entry.hpp does the work and the checks). A program imports bindings/js/geonel_api.mjs, not this.
//
//   geonel_begin()                forgets the texts and the answer of the call before
//   geonel_text(side, p, n)       one more text for a (side 0) or b (side 1), n bytes at p; copied
//   geonel_boolean(...) geonel_many(...) geonel_split(...)    does it; the answer without the text of the file is JSON at geonel_json()
//   geonel_json / geonel_json_size, geonel_step / geonel_step_size    what was answered; valid until the next geonel_begin
// op: 0 union, 1 intersection, 2 difference.
#include "geonel/entry.hpp"
#include <emscripten/emscripten.h>
#ifdef __EMSCRIPTEN_PTHREADS__
#include <emscripten/threading.h>
#endif

namespace {
std::vector<std::string> g_text[2]; std::string g_json, g_step;
geonel::FilletWant g_want;  // the edges of the next fillet or chamfer

std::string str(const std::string& s) {
  std::string o = "\"";
  for (unsigned char c : s) { if (c == '"' || c == '\\') { o += '\\'; o += (char)c; } else if (c < 32) { char b[8]; std::snprintf(b, sizeof b, "\\u%04x", c); o += b; } else o += (char)c; }
  return o + "\""; }
std::string num(double v) { if (!std::isfinite(v)) return "null"; char b[40]; std::snprintf(b, sizeof b, "%.17g", v); return b; }
const char* yes(bool b) { return b ? "true" : "false"; }
std::string operand(const geonel::Operand& q) { return std::string("{\"read\": ") + yes(q.read) + ", \"faces\": " + std::to_string(q.faces) + ", \"volume\": " + num(q.volume) + ", \"why\": " + str(q.why) + "}"; }
std::string operands(const std::vector<geonel::Operand>& v) { std::string s = "["; for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + operand(v[i]); return s + "]"; }
template <class A> std::string common(const A& r) {
  return std::string("\"ok\": ") + yes(r.ok) + ", \"empty\": " + yes(r.empty) + ", \"kind\": " + str(r.kind) + ", \"why\": " + str(r.why) + ", \"unit\": " + str(r.unit) + ", \"unitInMetres\": " + num(r.unitInMetres) + ", \"unitStated\": " + yes(r.unitStated)
    + ", \"faces\": " + std::to_string(r.faces) + ", \"volume\": " + num(r.volume) + ", \"sums\": " + num(r.sums) + ", \"seconds\": {\"read\": " + num(r.tRead) + ", \"boolean\": " + num(r.tBool) + ", \"write\": " + num(r.tWrite) + ", \"check\": " + num(r.tCheck) + "}"; }
void tell(geonel::ManyAnswer&& r) {
  std::string p = "["; for (size_t i = 0; i < r.parts.size(); ++i) p += std::string(i ? ", " : "") + "{\"faces\": " + std::to_string(r.parts[i].faces) + ", \"volume\": " + num(r.parts[i].volume) + ", \"from\": " + std::to_string(r.parts[i].from) + ", \"side\": " + std::to_string(r.parts[i].side) + "}";
  g_json = "{" + common(r) + ", \"solids\": " + std::to_string(r.solids) + ", \"placesDiffer\": " + yes(r.placesDiffer) + ", \"touching\": " + std::to_string(r.touching) + ", \"unchecked\": " + std::to_string(r.unchecked) + ", \"a\": " + operands(r.a) + ", \"b\": " + operands(r.b) + ", \"parts\": " + p + "]}"; g_step = std::move(r.text); }
std::string point(const geonel::P3& p) { return "[" + num(p.x) + ", " + num(p.y) + ", " + num(p.z) + "]"; }
std::string points(const std::vector<geonel::P3>& v) { std::string s = "["; for (size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + point(v[i]); return s + "]"; }
// of a fillet or a chamfer: what tell() says, and what only these two say
void shaped(geonel::ManyAnswer&& r) {
  std::string e = ", \"ridges\": " + points(r.ridgeAt) + ", \"choices\": " + points(r.choiceAt) + ", \"choiceOrders\": [";
  for (size_t i = 0; i < r.choiceOrder.size(); ++i) { e += i ? ", [" : "["; for (size_t k = 0; k < r.choiceOrder[i].size(); ++k) e += (k ? ", " : "") + std::to_string(r.choiceOrder[i][k]); e += "]"; }
  e += "], \"beyond\": ";
  if (!r.beyond.any()) e += "null"; else e += std::string("{\"wider\": ") + yes(r.beyond.wider) + ", \"swallowed\": " + std::to_string(r.beyond.swallowed) + ", \"cutEdges\": " + std::to_string(r.beyond.cutEdges) + ", \"cutFaces\": " + std::to_string(r.beyond.cutFaces) + ", \"cutDeep\": " + num(r.beyond.cutDeep) + ", \"cutAt\": " + (r.beyond.cutDeep > 0 ? point(r.beyond.cutAt) : "null") + "}";
  e += ", \"fits\": ";
  if (r.fits.each.empty()) e += "null"; else { e += std::string("{\"together\": ") + yes(r.fits.together) + ", \"edges\": ["; for (size_t i = 0; i < r.fits.each.size(); ++i) { const geonel::FilletFit& f = r.fits.each[i]; e += std::string(i ? ", " : "") + "{\"edge\": " + std::to_string(f.edge) + ", \"asked\": " + num(f.asked) + ", \"radius\": " + num(f.radius) + "}"; } e += "]}"; }
  tell(std::move(r)); g_json.pop_back(); g_json += e + "}"; }
void listEdges(int solid, int placed) {
  geonel::ReadOptions O; O.placed = placed != 0; std::vector<geonel::StepSolid> v = geonel::readStep(g_text[0][0], O);
  auto no = [](const std::string& why) { g_json = std::string("{\"ok\": false, \"kind\": \"read\", \"why\": ") + str(why) + ", \"unit\": \"\", \"edges\": []}"; };
  if ((size_t)solid >= v.size()) return no("no such solid in the file: it has " + std::to_string(v.size()));
  const geonel::StepSolid& S = v[(size_t)solid]; if (!S.ok) return no(S.why);
  const std::vector<geonel::EdgeInfo> E = geonel::filletEdges(S.s); std::string l;
  for (size_t i = 0; i < E.size(); ++i) { const geonel::EdgeInfo& e = E[i]; const char* k = e.kind == 1 ? "convex" : e.kind == -1 ? "concave" : e.kind == 0 ? "smooth" : e.kind == 2 ? "seam" : "mixed";
    l += std::string(i ? ", " : "") + "{\"edge\": " + std::to_string(i) + ", \"kind\": \"" + k + "\", \"angle\": " + num(e.angle * 180 / geonel::PI) + ", \"length\": " + num(e.length) + ", \"begin\": " + point(e.a) + ", \"middle\": " + point(e.m) + ", \"end\": " + point(e.b) + ", \"faces\": [" + std::to_string(e.f0) + ", " + std::to_string(e.f1) + "]}"; }
  g_json = "{\"ok\": true, \"kind\": \"\", \"why\": \"\", \"unit\": " + str(S.s.unitInMetres > 0 ? S.s.unit : "millimetre") + ", \"edges\": [" + l + "]}"; }
void wrong(const char* why) { g_json = std::string("{\"ok\": false, \"empty\": false, \"kind\": \"input\", \"why\": ") + str(why) + "}"; g_step.clear(); }
bool opOf(int op, geonel::Op& o) { if (op < 0 || op > 2) { wrong("no such operation"); return false; } o = op == 0 ? geonel::Op::Union : op == 1 ? geonel::Op::Intersection : geonel::Op::Difference; return true; }
geonel::Limits limits(int merge) { geonel::Limits L; L.merge = merge < 0 || merge > 2 ? 1 : merge; return L; }
// (the engine tells its refusals in the answer; what is thrown past it here is std::bad_alloc of the copies)
template <class F> void guarded(F f) { try { f(); } catch (const std::exception& e) { g_text[0].clear(); g_text[1].clear(); wrong(e.what()); }
#ifdef __EMSCRIPTEN_PTHREADS__
  // a thread that stopped (a trap): Emscripten tells it here, by a throw past everything, when it was not told in a wait before
  // or somebody caught that. The module is not to be used any more, and its answer is none
  uint32_t x = 0; emscripten_futex_wait(&x, 1, 0);
#endif
}
}  // namespace

extern "C" {
#ifdef __EMSCRIPTEN_PTHREADS__
EMSCRIPTEN_KEEPALIVE int geonel_threads(int n) { geonel::par::most(n); return geonel::par::threads(); }  // (the module without threads has no such function)
#endif
EMSCRIPTEN_KEEPALIVE void geonel_begin() { g_text[0].clear(); g_text[1].clear(); g_json.clear(); g_step.clear(); g_step.shrink_to_fit(); g_want = geonel::FilletWant(); }
EMSCRIPTEN_KEEPALIVE int geonel_text(int side, const char* p, size_t n) { if (side < 0 || side > 1) return 0; try { g_text[side].emplace_back(p, n); return 1; } catch (const std::exception&) { return 0; } }
EMSCRIPTEN_KEEPALIVE void geonel_boolean(int op, int solidA, int solidB, int placed, int merge) {
  guarded([&] { geonel::Op o; if (!opOf(op, o)) return; if (g_text[0].size() != 1 || g_text[1].size() != 1 || solidA < 0 || solidB < 0) return wrong("one text for a, one for b and the numbers of the solids from 0 are expected");
    geonel::Answer r = geonel::answer(g_text[0][0], g_text[1][0], (size_t)solidA, (size_t)solidB, o, placed != 0, limits(merge));
    g_json = "{" + common(r) + ", \"solids\": " + (r.ok && !r.empty ? "1" : "0") + ", \"placesDiffer\": " + yes(r.placesDiffer[0] || r.placesDiffer[1]) + ", \"a\": [" + operand(r.a) + "], \"b\": [" + operand(r.b) + "]}"; g_step = std::move(r.text); }); }
EMSCRIPTEN_KEEPALIVE void geonel_many(int op, int placed, int merge) {
  guarded([&] { geonel::Op o; if (!opOf(op, o)) return; if (g_text[0].empty() || (o == geonel::Op::Difference && g_text[1].empty())) return wrong("a text for a is expected, for a difference one for b too"); tell(geonel::manyAnswer(g_text[0], g_text[1], o, placed != 0, limits(merge))); }); }
EMSCRIPTEN_KEEPALIVE void geonel_split(int keep, int placed, int merge) {
  guarded([&] { if (g_text[0].empty() || g_text[1].empty()) return wrong("a text for the solids and one for the cutters are expected"); tell(geonel::splitAnswer(g_text[0], g_text[1], keep > 0 ? 1 : keep < 0 ? -1 : 0, placed != 0, limits(merge))); }); }
// the edges of the next geonel_fillet or geonel_chamfer: by number (r: a radius or distance of its own, 0: the common one), or the sharp edge nearest a point
EMSCRIPTEN_KEEPALIVE void geonel_pick(int edge, double r) { g_want.edges.push_back({edge, r}); }
EMSCRIPTEN_KEEPALIVE void geonel_near(double x, double y, double z) { g_want.near.push_back({x, y, z}); }
// size: the radius (the distance); to: the radius at the other end of one edge (0: constant); fit: seconds to look for radii that do, when refused
EMSCRIPTEN_KEEPALIVE void geonel_fillet(int solid, double size, double to, int convex, int concave, double fit, int placed, int merge) {
  guarded([&] { if (g_text[0].size() != 1 || solid < 0) return wrong("one text and the number of the solid from 0 are expected"); g_want.radius = size; g_want.to = to; g_want.convex = convex != 0; g_want.concave = concave != 0; g_want.fit = fit; shaped(geonel::filletAnswer(g_text[0][0], (size_t)solid, g_want, placed != 0, limits(merge))); }); }
EMSCRIPTEN_KEEPALIVE void geonel_chamfer(int solid, double size, int convex, int concave, int placed, int merge) {
  guarded([&] { if (g_text[0].size() != 1 || solid < 0) return wrong("one text and the number of the solid from 0 are expected"); g_want.radius = size; g_want.convex = convex != 0; g_want.concave = concave != 0; shaped(geonel::chamferAnswer(g_text[0][0], (size_t)solid, g_want, placed != 0, limits(merge))); }); }
EMSCRIPTEN_KEEPALIVE void geonel_edges(int solid, int placed) {
  guarded([&] { if (g_text[0].size() != 1 || solid < 0) return wrong("one text and the number of the solid from 0 are expected"); listEdges(solid, placed); }); }
EMSCRIPTEN_KEEPALIVE const char* geonel_json() { return g_json.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_json_size() { return g_json.size(); }
EMSCRIPTEN_KEEPALIVE const char* geonel_step() { return g_step.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_step_size() { return g_step.size(); }
}
