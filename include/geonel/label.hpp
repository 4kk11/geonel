// label.hpp - the kinds of refusal of the entrance and one line of text for each (entry.hpp has the rules that choose
// the kind). Without any other header of the kernel: cli/geonel.cpp built with GEONEL_FAST_ONLY takes only this.
#pragma once
#include <string>
namespace geonel {
struct RefusalKind { const char* cat; const char* sub; };
// One line for a person (English, as the tools; docs/USAGE.md has the same in Japanese).
inline const char* label(const std::string& cat) {
  static const struct { const char* cat; const char* label; } L[] = {
    {"input_unreadable", "a solid of an input file is not read"},
    {"near_contact", "the solids nearly touch or surfaces nearly pass through one point: not decided exactly"},
    {"unsupported_config", "a placement that is not solved yet (flush curved faces, tangent edges, ...)"},
    {"not_a_solid", "the result would not be a solid (parts that touch along an edge only)"},
    {"budget", "a search ran out of its budget"},
    {"timeout", "the limit of time was reached"},
    {"output_refused", "the result is not written as a STEP file"},
    {"internal", "a check of the kernel's own did not pass"},
    {"other", "refused (no kind of the table)"},
  };
  for (const auto& l : L) if (cat == l.cat) return l.label;
  return "refused";
}
}  // namespace geonel
