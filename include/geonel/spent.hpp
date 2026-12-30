// fast/fb_spent.hpp — how much was looked at, and when to stop (used by fb_offset.hpp and fb_chamfer.hpp).
//
//   Spent s(most); s.add(k);     k more is about to be done. Past `most` in all it throws "budget", and so does every add after that: what tries one way after the other comes to its end soon
//   s.tell(e)                    the end of all the ways, where e is what the first one said: throws "budget" if it was stopped, and does nothing if every way was gone to its end
//
// Counted is what is asked for (faces that meet, places looked up), not the time: the same on every machine and with any number of threads. The counts are made on the caller's thread, before the work
// is given to others. One of them is 10 to 40 microseconds, roughly.
#pragma once
#include <string>
#include "fb.hpp"

namespace fb {
struct Spent {
  size_t n = 0, most; explicit Spent(size_t m) : most(m) {}
  bool out() const { return n > most; }
  void add(size_t k) { n += k; if (out()) throw FastError("budget", "this takes too long"); }
  void tell(const FastError& e) const { if (out()) throw FastError("budget", std::string("this takes too long and was not looked at to the end") + (e.kind == "budget" ? "" : std::string(". So far: ") + e.what())); } };
}  // namespace fb
