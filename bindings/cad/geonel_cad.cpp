// geonel_cad.cpp - the CAD and its commands by name (cad.hpp, commands.hpp) as one unit. For WebAssembly: the functions of
// geonel_app.cpp and three of its own. For a program of this machine (the command line): cad::run().
//
//   geonel_cad(name, json)       runs a command; 1 or 0, the answer is at geonel_cad_json
//   geonel_cad_plan(name, json)  only what it would ask of geonel_run (for app/test.mjs)
//   geonel_cad_schema()          the commands and their arguments
#include "geonel_app.cpp"
#include "commands.hpp"

namespace { std::string g_answer; }

extern "C" {
EMSCRIPTEN_KEEPALIVE const char* geonel_cad_json() { return g_answer.data(); }
EMSCRIPTEN_KEEPALIVE size_t geonel_cad_json_size() { return g_answer.size(); }
EMSCRIPTEN_KEEPALIVE int geonel_cad(const char* name, const char* text) { const cad::Json r = cad::run(name, text); g_answer = r.dump(); return r.at("ok").b; }
EMSCRIPTEN_KEEPALIVE int geonel_cad_plan(const char* name, const char* text) { const cad::Json r = cad::run(name, text, true); g_answer = r.dump(); return r.at("ok").b; }
EMSCRIPTEN_KEEPALIVE void geonel_cad_schema() { g_answer = cad::schema().dump(); }
EMSCRIPTEN_KEEPALIVE void geonel_cad_left_out() { cad::Json l = cad::Json::object(); for (const auto& q : cad::LEFT_OUT) l.set(q.first, q.second); g_answer = l.dump(); }
}
