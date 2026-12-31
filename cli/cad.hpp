// cad.hpp - `geonel cad <Command>`: the commands of the CAD (bindings/cad/commands.hpp) from the command line. Included by
// geonel.cpp, inside its namespace (the JSON, the files and the limit of time are those of the rest of the command). The
// engine is bindings/cad/geonel_cad.cpp, a unit of its own.
//
//   geonel cad <Command> [file...] [--argument value]... [-o out.step|out.stl|out.obj] [--force] [--json] [--timeout s]
//   geonel cad list [word]          the commands        geonel cad <Command> --help    its arguments
//
// A shape is a file (STEP; STL and OBJ are meshes): all that is in it, or its N-th thing (file.step#N, from 0). A face,
// an edge or a place: file.step/f2, file.step/e3, file.step@x,y,z (near a point); with =value (a radius) behind.

using cad::Json;

struct CadFiles {  // what was read, once for each file
  std::vector<std::pair<std::string, std::vector<int>>> had;
  static std::string told() { return std::string(geonel_cad_json(), geonel_cad_json_size()); }
  // the things of a file; code: 0, or the exit code with the reason
  int read(const std::string& name, std::vector<int>& ids, std::string& why) {
    for (const auto& q : had) if (q.first == name) { ids = q.second; return 0; }
    std::string text; std::error_code ec; const fs::path p = pathOf(name);
    if (!fs::is_regular_file(p, ec) || ec) { why = "no such file: " + name; return 4; }
    if (fs::file_size(p, ec) > (std::uintmax_t)256 * 1024 * 1024 || ec) { why = "the file is larger than 256 MB: " + name; return 2; }
    { std::ifstream f(p, std::ios::binary); std::ostringstream s; s << f.rdbuf(); text = s.str(); if (!f) { why = "the file cannot be read: " + name; return 4; } }
    std::string ext = p.extension().string(); for (char& ch : ext) if (ch >= 'A' && ch <= 'Z') ch = (char)(ch + 32);
    const int ok = ext == ".stl" ? geonel_cad_import(0, text.data(), text.size()) : ext == ".obj" ? geonel_cad_import(1, text.data(), text.size()) : geonel_cad_open(text.data(), text.size());
    Json r; Json::parse(told(), r); if (!ok) { why = name + ": " + r.at("why").s; return 2; }
    for (const Json& m : r.at("made").a) ids.push_back((int)m.at("id").n);
    had.push_back({name, ids}); return 0; }
};

static const Json& cadSchema() { static const Json s = [] { geonel_cad_schema(); Json j; Json::parse(CadFiles::told(), j); return j; }(); return s; }
static std::string lowered(std::string s) { for (char& c : s) if (c >= 'A' && c <= 'Z') c = (char)(c + 32); return s; }
// --bothSides and --both-sides are one
static std::string plainName(const std::string& s) { std::string r; for (char c : s) if (c != '-') r += c; return lowered(r); }

static std::string kindText(const std::string& k) {
  return k == "n" ? "number" : k == "i" ? "whole number" : k == "b" ? "true|false" : k == "p" ? "x,y,z" : k == "P" ? "\"x,y,z x,y,z ...\"" : k == "S" ? "file[#n]..." : k == "s" ? "file[#n]" : k == "C" || k == "c" ? "file[#n] or \"x,y,z x,y,z ...\"" : k == "f" || k == "F" ? "file/fN or file@x,y,z" : k == "E" ? "file/eN, file@x,y,z or a curve file" : k == "t" || k == "T" || k == "a" ? "file@x,y,z" : k == "B" ? "font file" : k == "x" ? "text" : k == "G" ? "picture (PGM)" : k == "k" ? "0,1,2 (numbers of points)" : k == "m" ? "point:x,y,z (repeated)" : "0,1,2"; }

static std::string cadUsage() {
  return "usage:\n  geonel cad <Command> [file...] [--argument value]... [-o out.step|out.stl|out.obj] [--force] [--json] [--timeout seconds]\n"
         "  geonel cad list [word]            the commands (their names are those of Rhino)\n  geonel cad <Command> --help      its arguments\n"
         "a shape is a file (file.step, or file.step#N for its N-th thing); a face, an edge or a place: file.step/f2, file.step/e3, file.step@x,y,z\n"
         "lengths are millimetres, angles degrees\n"; }

static std::string cadHelp(const Json& c) {
  std::string s = "geonel cad " + c.at("name").s + " - " + c.at("help").s + "\n";
  for (const Json& p : c.at("params").a) {
    std::string what = kindText(p.at("kind").s); if (p.at("kind").s == "e") { what.clear(); for (const Json& w : p.at("words").a) what += (what.empty() ? "" : "|") + w.s; }
    s += "  --" + p.at("name").s + " <" + what + ">"; if (p.find("default")) s += "  (default " + p.at("default").dump() + ")"; if (p.at("required").b) s += "  (needed)"; s += "\n"; }
  return s; }

static bool cadNumber(const std::string& s, double& v) { char* end = nullptr; v = std::strtod(s.c_str(), &end); return !s.empty() && !*end && std::isfinite(v); }
static std::vector<std::string> cadSplit(const std::string& s, const char* at) { std::vector<std::string> r; size_t i = 0; while (i <= s.size()) { const size_t j = std::min(s.find_first_of(at, i), s.size()); if (j > i) r.push_back(s.substr(i, j - i)); i = j + 1; } return r; }
static bool cadPoint(const std::string& s, Json& p) { std::vector<double> v; if (!numbers(s, 3, v)) return false; p = Json::array(); for (double x : v) p.push(x); return true; }

struct CadStop { int code; std::string why; };
// a place in a file: file[#n][/fK|/eK][@x,y,z][=value]
static void cadRefs(CadFiles& files, const std::string& word, char kind, Json& into) {
  std::string s = word, why; double value = 0; bool valued = false, reverse = false;
  if (!s.empty() && s.back() == '!') { reverse = true; s.pop_back(); }
  { const size_t i = s.rfind('='); double v; if (i != std::string::npos && cadNumber(s.substr(i + 1), v)) { value = v; valued = true; s.resize(i); } }
  Json near; { const size_t i = s.rfind('@'); if (i != std::string::npos && cadPoint(s.substr(i + 1), near)) s.resize(i); }
  int face = -1, edge = -1; { const size_t i = s.rfind('/'); long long k; if (i != std::string::npos && i + 2 <= s.size() && (s[i + 1] == 'f' || s[i + 1] == 'e') && wholeNumber(s.substr(i + 2), 1000000000, k)) { (s[i + 1] == 'f' ? face : edge) = (int)k; s.resize(i); } }
  long long nth = -1; { const size_t i = s.rfind('#'); long long k; if (i != std::string::npos && wholeNumber(s.substr(i + 1), 1000000, k)) { nth = k; s.resize(i); } }
  std::vector<int> ids; const int rc = files.read(s, ids, why); if (rc) throw CadStop{rc, why};
  if (nth < 0 && ids.size() != 1) throw CadStop{4, s + " holds " + std::to_string(ids.size()) + " things: say which (" + s + "#0)"};
  if (nth >= (long long)ids.size()) throw CadStop{4, "there is no thing #" + std::to_string(nth) + " in " + s};
  const int id = ids[(size_t)std::max(0ll, nth)];
  const bool bare = face < 0 && edge < 0 && near.type == Json::Null && !valued;
  if (bare) { if (kind != 'E') throw CadStop{4, word + ": a face, an edge or a place is meant (" + s + "/f0, " + s + "/e0, " + s + "@x,y,z)"}; into.push(id); return; }
  Json r = Json::object(); r.set("shape", id); if (face >= 0) r.set("face", face); if (edge >= 0) r.set("edge", edge); if (near.type != Json::Null) r.set("near", near);
  if (valued) r.set(kind == 'E' ? "radius" : "value", value); if (reverse) r.set("reverse", true); into.push(std::move(r)); }

static void cadShapes(CadFiles& files, const std::string& word, Json& into) {
  if (word.find('@') != std::string::npos || word.find("/e") != std::string::npos) {  // (an edge for a curve)
    const size_t a = word.rfind('@'), e = word.rfind("/e"); Json p; long long k;
    if ((a != std::string::npos && cadPoint(word.substr(a + 1), p)) || (e != std::string::npos && wholeNumber(word.substr(e + 2), 1000000000, k))) { cadRefs(files, word, 'E', into); return; } }
  std::string s = word, why; long long nth = -1; { const size_t i = s.rfind('#'); long long k; if (i != std::string::npos && wholeNumber(s.substr(i + 1), 1000000, k)) { nth = k; s.resize(i); } }
  std::vector<int> ids; const int rc = files.read(s, ids, why); if (rc) throw CadStop{rc, why};
  if (nth >= (long long)ids.size()) throw CadStop{4, "there is no thing #" + std::to_string(nth) + " in " + s};
  if (nth >= 0) into.push(ids[(size_t)nth]); else for (int id : ids) into.push(id); }

static bool cadPoints(const std::string& word, Json& into) { const auto l = cadSplit(word, " ;"); if (l.empty()) return false; Json r = Json::array(); for (const auto& w : l) { Json p; if (!cadPoint(w, p)) return false; r.push(std::move(p)); } for (Json& p : r.a) into.push(std::move(p)); return true; }

// one value of an argument, added to what there is of it
static void cadValue(CadFiles& files, const std::string& kind, const std::string& name, const std::string& word, Json& args) {
  auto bad = [&](const std::string& what) -> CadStop { return {4, "--" + name + ": " + what + " is expected, got '" + word + "'"}; };
  auto list = [&]() -> Json& { if (!args.find(name)) args.set(name, Json::array()); for (auto& kv : args.o) if (kv.first == name) return kv.second; return args.o.back().second; };
  double v = 0; Json p;
  if (kind == "n" || kind == "i") { if (!cadNumber(word, v)) throw bad("a number"); args.set(name, v); }
  else if (kind == "b") { if (word != "true" && word != "false") throw bad("true or false"); args.set(name, word == "true"); }
  else if (kind == "e" || kind == "x") { std::string t = word; if (kind == "x") for (size_t i = 0; (i = t.find("\\n", i)) != std::string::npos; ) t.replace(i, 2, "\n"); args.set(name, t); }
  else if (kind == "p") { if (!cadPoint(word, p)) throw bad("a point x,y,z"); args.set(name, p); }
  else if (kind == "P") { if (!cadPoints(word, list())) throw bad("points x,y,z x,y,z"); }
  else if (kind == "S" || kind == "s") cadShapes(files, word, list());
  else if (kind == "C" || kind == "c") { if (!cadPoints(word, list())) cadShapes(files, word, list()); }
  else if (kind == "f" || kind == "F" || kind == "E" || kind == "t" || kind == "T" || kind == "a") cadRefs(files, word, kind[0], list());
  else if (kind == "k" || kind == "I") { for (const auto& w : cadSplit(word, ", ")) { if (!cadNumber(w, v)) throw bad("numbers"); list().push(v); } }
  else if (kind == "m") { const auto q = cadSplit(word, ":"); if (q.size() != 2 || !cadNumber(q[0], v) || !cadPoint(q[1], p)) throw bad("point:x,y,z"); Json m = Json::object(); m.set("point", v); m.set("to", p); list().push(std::move(m)); }
  else if (kind == "G") {  // a picture, as PGM
    std::ifstream f(pathOf(word), std::ios::binary); std::string magic; int w = 0, h = 0, most = 0; auto next = [&](int& n) { std::string t; while (f >> t) { if (t[0] == '#') { std::getline(f, t); continue; } n = std::atoi(t.c_str()); return true; } return false; };
    f >> magic; if ((magic != "P2" && magic != "P5") || !next(w) || !next(h) || !next(most) || w < 2 || h < 2 || most < 1 || most > 255 || (double)w * h > 2e7) throw bad("a grey picture (PGM, P2 or P5, up to 255)");
    Json z = Json::array(); if (magic == "P5") f.get(); for (long long i = 0; i < (long long)w * h; ++i) { int n = 0; if (magic == "P5") n = f.get(); else if (!next(n)) n = -1; if (n < 0) throw bad("a whole picture"); z.push((double)n / most); }
    Json g = Json::object(); g.set("w", w); g.set("h", h); g.set("z", std::move(z)); args.set(name, std::move(g)); }
  else throw CadStop{4, "--" + name + " cannot be given on the command line"}; }

static Result cadStop(int code, const std::string& status, const std::string& kind, const std::string& why) { Obj o; o.str("status", status); if (!kind.empty()) o.str("kind", kind); o.str("why", why).b("written", false); return finish(code, o, "geonel: " + why + "\n"); }

static Result cadWrong(const std::string& msg) { Obj o; o.str("status", "usage").str("why", msg).b("written", false); return finish(4, o, "geonel: " + msg + "\n" + cadUsage()); }

// a: the arguments after "cad"
static Result cadCommand(const std::vector<std::string>& a, bool* json, double* timeout) {
  bool asJson = false, force = false, help = false; std::string out; std::vector<std::string> rest;
  double limit = 300; const Json& all = cadSchema();
  for (size_t i = 0; i < a.size(); ++i) {
    if (a[i] == "--json") asJson = true; else if (a[i] == "--force") force = true; else if (a[i] == "--help" || a[i] == "-h") help = true;
    else if ((a[i] == "-o" || a[i] == "--out") && i + 1 < a.size()) out = a[++i];
    else if (a[i] == "--timeout" && i + 1 < a.size()) { if (!cadNumber(a[++i], limit) || !(limit > 0) || limit > 86400) return cadWrong("--timeout: seconds are expected"); }
    else rest.push_back(a[i]); }
  if (json) *json = asJson; if (timeout) *timeout = limit;
  auto text = [](int code, const std::string& human) { Result r; r.code = code; r.human = human; r.json = "{\"status\": \"usage\", \"exit\": " + std::to_string(code) + "}"; return r; };
  if (rest.empty()) return text(help ? 0 : 4, cadUsage());
  if (rest[0] == "list") { const std::string word = rest.size() > 1 ? lowered(rest[1]) : ""; std::string s; for (const Json& c : all.a) if (lowered(c.at("name").s + " " + c.at("help").s).find(word) != std::string::npos) s += c.at("name").s + std::string(c.at("name").s.size() < 30 ? 30 - c.at("name").s.size() : 1, ' ') + c.at("help").s + "\n"; return text(0, s); }
  const Json* c = nullptr; for (const Json& q : all.a) if (lowered(q.at("name").s) == lowered(rest[0])) c = &q;
  if (!c) return cadWrong("cad: no command '" + rest[0] + "' (geonel cad list)");
  if (help) return text(0, cadHelp(*c));
  const std::string name = c->at("name").s; const auto& params = c->at("params").a;
  auto kindOf = [&](const Json& p) { return p.at("kind").s; };
  try {
    CadFiles files; Json args = Json::object(); std::vector<std::string> words; std::string font; bool hasFont = false;
    for (size_t i = 1; i < rest.size(); ++i) {
      if (rest[i].size() < 3 || rest[i].compare(0, 2, "--")) { words.push_back(rest[i]); continue; }
      const Json* p = nullptr; for (const Json& q : params) if (plainName(q.at("name").s) == plainName(rest[i].substr(2))) p = &q;
      if (!p) return cadWrong(name + " has no argument " + rest[i] + " (geonel cad " + name + " --help)");
      if (kindOf(*p) == "b" && (i + 1 >= rest.size() || (rest[i + 1] != "true" && rest[i + 1] != "false"))) { args.set(p->at("name").s, true); continue; }
      if (i + 1 >= rest.size()) return cadWrong(rest[i] + " needs a value");
      if (kindOf(*p) == "B") { std::ifstream f(pathOf(rest[++i]), std::ios::binary); std::ostringstream s; s << f.rdbuf(); if (!f) return cadWrong("the font file cannot be read: " + rest[i]); font = s.str(); hasFont = true; continue; }
      cadValue(files, kindOf(*p), p->at("name").s, rest[++i], args); }
    // files given by themselves: to the arguments that take shapes, in their order; the last of them takes what is left
    if (!words.empty()) {
      std::vector<const Json*> takes; for (const Json& p : params) { const std::string k = kindOf(p); if ((k == "S" || k == "s" || k == "C" || k == "c" || k == "E") && !args.find(p.at("name").s)) takes.push_back(&p); }
      std::vector<const Json*> need; for (const Json* p : takes) if (p->at("required").b) need.push_back(p); if (need.empty()) need = takes;
      if (need.empty()) return cadWrong(name + " takes no file by itself (geonel cad " + name + " --help)");
      for (size_t i = 0; i < words.size(); ++i) { const Json& p = *need[std::min(i, need.size() - 1)]; if (i >= need.size() && (kindOf(p) == "s" || kindOf(p) == "c")) return cadWrong(name + ": more files than it takes"); cadValue(files, kindOf(p), p.at("name").s, words[i], args); } }
    // what takes one thing was given a list of one
    for (const Json& p : params) { const std::string k = kindOf(p), n = p.at("name").s; for (auto& kv : args.o) if (kv.first == n && (k == "s" || k == "f" || k == "t" || k == "a" || k == "c") && kv.second.type == Json::Arr && kv.second.a.size() == 1 && kv.second.a[0].type != Json::Arr) { Json one = kv.second.a[0]; kv.second = one; } }
    if (!out.empty()) { std::error_code ec; if (!force && fs::exists(pathOf(out), ec)) return cadWrong("the output file is there already (--force replaces it): " + out); }

    Clock& ck = theClock(); const double t0 = now(); ck.arm("the command");
    if (hasFont) geonel_font(reinterpret_cast<const unsigned char*>(font.data()), font.size());
    geonel_cad(name.c_str(), args.dump().c_str()); if (hasFont) geonel_font(nullptr, 0);
    Json r; Json::parse(CadFiles::told(), r); ck.disarm();
    if (!r.at("ok").b) { const std::string k = r.at("kind").s; if (k == "argument") return cadWrong(name + ": " + r.at("why").s); return cadStop(k == "internal" || k == "memory" ? 5 : 1, "refused", k, r.at("why").s); }
    std::vector<double> ids; for (const Json& m : r.at("made").a) ids.push_back(m.at("id").n);
    bool written = false;
    if (!out.empty() && !ids.empty()) {
      std::string ext = pathOf(out).extension().string(); ext = lowered(ext); ck.arm("the file");
      std::vector<double> d = ids; if (ext == ".stl" || ext == ".obj") { d = {ext == ".obj" ? 1.0 : 0.0, 0, 0}; d.insert(d.end(), ids.begin(), ids.end()); }
      else if (ext != ".step" && ext != ".stp") { ck.disarm(); return cadWrong("-o: a .step, .stl or .obj file is expected"); }
      const int good = d.size() == ids.size() ? geonel_write(d.data(), (int)d.size()) : geonel_export(d.data(), (int)d.size());
      if (!good) { Json w; Json::parse(std::string(geonel_app_json(), geonel_app_json_size()), w); ck.disarm(); return cadStop(w.at("kind").s == "back" ? 5 : 1, "refused", w.at("kind").s, w.at("why").s); }
      const std::string file(static_cast<const char*>(geonel_data(8)), geonel_data_size(8)); ck.disarm(); std::string err; if (!writeOut(out, file, force, err)) return cadWrong(err); written = true; }
    else if (!out.empty()) return cadStop(1, "empty", "empty", name + " makes no shape: nothing to write");
    else if (!ids.empty()) return cadWrong(name + " makes " + std::to_string(ids.size()) + " shape(s): give -o a file for them");
    std::string human = "geonel: " + name + ": solved, " + std::to_string(ids.size()) + " shape(s)" + (written ? " written to " + out : "") + "\n";
    Json made = Json::array(); for (const Json& m : r.at("made").a) { const bool wire = m.at("wire").b, dot = m.at("dot").b, poly = m.at("poly").b, sheet = m.at("sheet").b; const std::string kind = poly ? "mesh" : dot ? "point" : wire ? "curve" : sheet ? "sheet" : "solid";
      Json q = Json::object(); q.set("kind", kind); if (!wire && !dot) q.set("faces", m.at("faces")); if (kind == "solid") q.set("volume", m.at("volume")); if (wire) { q.set("length", m.at("length")); q.set("closed", m.at("closed")); }
      human += "  " + kind + (kind == "solid" ? ", volume " + jnum(m.at("volume").n) : wire ? ", length " + jnum(m.at("length").n) : "") + "\n"; made.push(std::move(q)); }
    Obj o; o.str("status", "ok").str("command", name).raw("shapes", made.dump()).b("written", written).sec("seconds", now() - t0);
    if (r.find("values")) { o.raw("values", r.at("values").dump()); human += r.at("values").dump() + "\n"; }
    if (r.find("notes")) o.raw("notes", r.at("notes").dump());
    return finish(0, o, human);
  } catch (const CadStop& e) { theClock().disarm(); return cadStop(e.code, e.code == 4 ? "usage" : "unreadable", e.code == 4 ? "" : "input_unreadable", e.why); }
  catch (const std::exception& e) { theClock().disarm(); return cadStop(5, "error", "internal", e.what()); }
}
