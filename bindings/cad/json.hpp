// json.hpp - just enough JSON for the commands (cad.hpp): their arguments in, what geonel_app.cpp tells and their answers out.
#pragma once
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace cad {
struct Json {
  enum Type { Null, Bool, Num, Str, Arr, Obj } type = Null;
  bool b = false; double n = 0; std::string s; std::vector<Json> a; std::vector<std::pair<std::string, Json>> o;  // (the keys of an object stay in order)
  Json() = default;
  Json(bool v) : type(Bool), b(v) {}
  Json(double v) : type(Num), n(v) {}
  Json(int v) : type(Num), n(v) {}
  Json(const char* v) : type(Str), s(v) {}
  Json(const std::string& v) : type(Str), s(v) {}
  static Json array() { Json j; j.type = Arr; return j; }
  static Json object() { Json j; j.type = Obj; return j; }
  const Json* find(const std::string& k) const { for (const auto& p : o) if (p.first == k) return &p.second; return nullptr; }
  const Json& at(const std::string& k) const { static const Json none; const Json* j = find(k); return j ? *j : none; }
  Json& set(const std::string& k, Json v) { type = Obj; for (auto& p : o) if (p.first == k) return p.second = std::move(v); o.emplace_back(k, std::move(v)); return o.back().second; }
  Json& push(Json v) { type = Arr; a.push_back(std::move(v)); return a.back(); }

  static void quote(std::string& out, const std::string& v) {
    out += '"';
    for (unsigned char c : v) { if (c == '"' || c == '\\') { out += '\\'; out += (char)c; } else if (c < 32) { char t[8]; std::snprintf(t, sizeof t, "\\u%04x", c); out += t; } else out += (char)c; }
    out += '"'; }
  void write(std::string& out) const {
    switch (type) {
      case Null: out += "null"; break;
      case Bool: out += b ? "true" : "false"; break;
      case Num: { if (!std::isfinite(n)) { out += "null"; break; } if (std::fabs(n) < 1e15 && n == std::floor(n) && (n != 0 || !std::signbit(n))) { out += std::to_string((long long)n); break; } char t[40]; std::snprintf(t, sizeof t, "%.17g", n); out += t; break; }
      case Str: quote(out, s); break;
      case Arr: out += '['; for (size_t i = 0; i < a.size(); ++i) { if (i) out += ','; a[i].write(out); } out += ']'; break;
      case Obj: out += '{'; for (size_t i = 0; i < o.size(); ++i) { if (i) out += ','; quote(out, o[i].first); out += ':'; o[i].second.write(out); } out += '}'; break; } }
  std::string dump() const { std::string out; write(out); return out; }

  // false: this is no JSON
  static bool parse(const std::string& text, Json& out) { const char* p = text.c_str(); if (!value(p, out, 0)) return false; space(p); return !*p; }

 private:
  static void space(const char*& p) { while (*p == ' ' || *p == '\n' || *p == '\t' || *p == '\r') ++p; }
  static void utf8(std::string& s, unsigned c) { if (c < 0x80) s += (char)c; else if (c < 0x800) { s += (char)(0xc0 | (c >> 6)); s += (char)(0x80 | (c & 63)); } else if (c < 0x10000) { s += (char)(0xe0 | (c >> 12)); s += (char)(0x80 | ((c >> 6) & 63)); s += (char)(0x80 | (c & 63)); } else { s += (char)(0xf0 | (c >> 18)); s += (char)(0x80 | ((c >> 12) & 63)); s += (char)(0x80 | ((c >> 6) & 63)); s += (char)(0x80 | (c & 63)); } }
  static bool hex4(const char*& p, unsigned& u) { u = 0; for (int i = 0; i < 4; ++i, ++p) { const char c = *p; if (c >= '0' && c <= '9') u = u * 16 + (unsigned)(c - '0'); else if ((c | 32) >= 'a' && (c | 32) <= 'f') u = u * 16 + (unsigned)((c | 32) - 'a' + 10); else return false; } return true; }
  static bool string(const char*& p, std::string& s) {
    if (*p != '"') return false;
    for (++p; *p != '"'; ) {
      if ((unsigned char)*p < 32) return false;
      if (*p != '\\') { s += *p++; continue; }
      const char c = *++p; ++p;
      if (c == 'n') s += '\n'; else if (c == 't') s += '\t'; else if (c == 'r') s += '\r'; else if (c == 'b') s += '\b'; else if (c == 'f') s += '\f'; else if (c == '"' || c == '\\' || c == '/') s += c;
      else if (c == 'u') { unsigned u, v; if (!hex4(p, u)) return false; if (u >= 0xd800 && u < 0xdc00 && p[0] == '\\' && p[1] == 'u') { p += 2; if (!hex4(p, v)) return false; u = 0x10000 + ((u - 0xd800) << 10) + (v - 0xdc00); } utf8(s, u); }
      else return false; }
    ++p; return true; }
  static bool value(const char*& p, Json& j, int depth) {
    space(p); if (depth > 64) return false;
    if (*p == '"') { j.type = Str; return string(p, j.s); }
    if (*p == '[') { j.type = Arr; ++p; space(p); if (*p == ']') { ++p; return true; } for (;;) { j.a.emplace_back(); if (!value(p, j.a.back(), depth + 1)) return false; space(p); if (*p == ',') { ++p; continue; } if (*p != ']') return false; ++p; return true; } }
    if (*p == '{') { j.type = Obj; ++p; space(p); if (*p == '}') { ++p; return true; } for (;;) { space(p); j.o.emplace_back(); if (!string(p, j.o.back().first)) return false; space(p); if (*p != ':') return false; ++p; if (!value(p, j.o.back().second, depth + 1)) return false; space(p); if (*p == ',') { ++p; continue; } if (*p != '}') return false; ++p; return true; } }
    const std::string rest(p, 0, 5);
    if (rest.compare(0, 4, "true") == 0) { j = Json(true); p += 4; return true; }
    if (rest == "false") { j = Json(false); p += 5; return true; }
    if (rest.compare(0, 4, "null") == 0) { p += 4; return true; }
    if (*p != '-' && !(*p >= '0' && *p <= '9')) return false;
    char* end = nullptr; const double v = std::strtod(p, &end); if (end == p) return false; j = Json(v); p = end; return true; }
};
}  // namespace cad
