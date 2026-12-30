// tests_read_tol.inc — the tolerance of reading of the entrances (tb_any.hpp: readTolOfBrep, anyOfBrep,
// anySolidsOfStep). Taken in by tests_tb_any.cpp (its q(), PI, relNear(), CHECK). docs/DECISIONS.md 2026-12-22
// "読み込みの許容差を立体の大きさに合わせる".
//
// What was wrong: the reader so far (healBrep) took the simplest rational number within a quarter of its tolerance
// for every dimension, the entrances asked it with 1e-5 in the units of the file whatever the size of the solid, and a
// ball of 3 mm in a file in metres came back with the radius 2/667 m - "read", "solved", the volume 1.5e-3 off.
// Two things are put right and both are asked here: the tolerance is a part of the size of the solid, and a length
// that the file states as a decimal number (with or without noise on it) is that number at every tolerance.
//
//   known answers   a ball, a cylinder, a frustum of a cone and a torus of a few millimetres, written as files in
//                   metres, millimetres and inches (writeStep: the numbers with 17 digits, the unit stated): what is
//                   read has the radii of the file EXACTLY and the volume of the formula; the file Rhino 8 wrote in
//                   effect (a radius off by 4e-11 of itself); a length of the caller's own that is too coarse
//   degenerate      a radius at the border of the rounding (just inside and just outside a quarter of the tolerance
//                   from 3/1000; the radius 2/667 itself, which must stay 2/667); solids of the size 1e-3, 1 and 1e3
//                   of the unit, at the origin and a thousand sizes away from it; a solid with nothing to measure
//   random          dimensions with five digits, the unit, the place and the kind drawn; written, read; the referee
//                   is the formula: every radius read within a quarter of the tolerance of the file's, the volume
//                   within (tolerance x area) of the formula - the bound that a tolerance of reading means; and
//                   where the file states its lengths as decimal numbers (metres, millimetres, centimetres; not
//                   inches, not the slope of a cone) the radii EXACTLY and the volume to 1e-12
// and of the rule below the tolerance (heal.hpp: lengthNear, decimalOf - a length the file wrote as a decimal number of
// at most 12 digits is that number, whatever the tolerance): known numbers, the border of 12 digits, numbers with
// noise, the switch back (fileLengthsKept), and a radius of a real part (0.0116056680 m, ABC 00000000) that the
// simplest number within the tolerance is not.
namespace readtol {
struct Unit { const char* name; Q perMm; double metres; };
static std::vector<Unit> units() { return {{"metre", q(1, 1000), 1.0}, {"millimetre", q(1), 1e-3}, {"inch", q(5, 127), 0.0254}, {"centimetre", q(1, 10), 1e-2}}; }
// kind 0: a ball of the radius a; 1: a cylinder of the radius a and the height b; 2: the frustum of the cone of the
// slope a (radius = a x height) between the heights b and c above its tip; 3: a torus of the radii a > b. `at`: the
// centre (the foot of the axis, the tip). All in the units of the file.
struct Shape { int kind; Q a, b, c; V3 at; };
static MixedSolid make(const Shape& s) {
  const V3 z(q(0), q(0), q(1));
  switch (s.kind) {
    case 0: return toMixed(BallSolid{Sphere{s.at, s.a * s.a}});
    case 1: return toMixed(CylinderSolid{Cylinder{s.at, z, s.a * s.a}, q(0), s.b});
    case 2: return toMixed(ConeSolid{Cone{s.at, z, s.a * s.a}, s.b, s.c});
    default: return toMixed(TorusSolid{Torus{s.at, z, s.a, s.b}});
  }
}
static double volumeOf(const Shape& s) {
  const double a = s.a.toDouble(), b = s.b.toDouble(), c = s.c.toDouble();
  switch (s.kind) { case 0: return 4 * PI * a * a * a / 3; case 1: return PI * a * a * b; case 2: return PI * a * a * (c * c * c - b * b * b) / 3; default: return 2 * PI * PI * a * b * b; }
}
static double areaOf(const Shape& s) {
  const double a = s.a.toDouble(), b = s.b.toDouble(), c = s.c.toDouble();
  switch (s.kind) { case 0: return 4 * PI * a * a; case 1: return 2 * PI * a * b + 2 * PI * a * a; case 2: return PI * a * (b + c) * (c - b) * std::sqrt(1 + a * a) + PI * a * a * (b * b + c * c); default: return 4 * PI * PI * a * b; }
}
// the radii of the solid read (a MixedSolid): of the kind of the shape, as doubles and whether they are the shape's exactly
static bool radiiOf(const MixedSolid& m, const Shape& s, std::vector<std::pair<double, double>>& readAndFile, bool& exact) {
  readAndFile.clear(); exact = false; Q r;
  if (s.kind == 0) { if (m.sphs.size() != 1) return false; readAndFile.push_back({std::sqrt(m.sphs[0].r2.toDouble()), s.a.toDouble()}); exact = m.sphs[0].r2 == s.a * s.a; return true; }
  if (s.kind == 1) { if (m.cyls.size() != 1) return false; readAndFile.push_back({std::sqrt(m.cyls[0].r2.toDouble()), s.a.toDouble()}); exact = m.cyls[0].r2 == s.a * s.a; return true; }
  if (s.kind == 2) { if (m.cones.size() != 1) return false; exact = m.cones[0].k == s.a * s.a; return true; }  // (the slope is no length: asked for exactness only)
  if (m.tori.size() != 1) return false;
  readAndFile.push_back({m.tori[0].R.toDouble(), s.a.toDouble()}); readAndFile.push_back({m.tori[0].r.toDouble(), s.b.toDouble()}); exact = m.tori[0].R == s.a && m.tori[0].r == s.b; return true;
}
static Shape inUnit(int kind, const Q& f, const V3& at) {  // the four solids of a few millimetres; f: units of the file per millimetre
  switch (kind) { case 0: return {0, q(3) * f, q(0), q(0), at}; case 1: return {1, q(2) * f, q(5) * f, q(0), at}; case 2: return {2, q(1, 2), q(2) * f, q(6) * f, at}; default: return {3, q(5) * f, q(1) * f, q(0), at}; }
}
static const char* kindName(int k) { static const char* n[4] = {"ball", "cylinder", "cone", "torus"}; return n[k & 3]; }
static LooseBrep scaled(LooseBrep b, double s) {  // every length of the file's data times s, in doubles
  for (auto& v : b.verts) for (double& x : v) x *= s;
  for (auto& S : b.surfs) { for (double& x : S.o) x *= s; S.r *= s; S.r2 *= s; for (auto& p : S.pts) for (double& x : p) x *= s;
    if (S.nurbs) { auto n = std::make_shared<step_detail::Nurbs>(*S.nurbs); for (auto& c : n->cp) for (int k = 0; k < 3; ++k) c[k] *= s; for (auto& p : n->xyz) for (double& x : p) x *= s; S.nurbs = n; } }
  for (auto& C : b.curves) { for (double& x : C.o) x *= s; C.ra *= s; C.rb *= s; for (auto& g : C.guide) for (double& x : g) x *= s; }
  return b;
}
static void setEnv(const char* name, const char* value) {
#ifdef _WIN32
  _putenv_s(name, value ? value : "");
#else
  if (value) setenv(name, value, 1); else unsetenv(name);
#endif
}
struct Tally { int n = 0, mixed = 0, tb = 0, notRead = 0, exact = 0; double worstRadius = 0, worstVolume = 0, worstRel = 0; };
// one shape written as a file in a unit and read by the entrance with its defaults. wantExact: the radii must be the
// file's exactly and the volume the formula's to 1e-12 (dimensions for which nothing simpler lies within the tolerance)
static void one(const Shape& s, const Unit& u, bool wantExact, Tally& t, const char* what) {
  ++t.n; std::string text; std::vector<AnyRead> rs; LooseBrep b;
  try { text = writeStep(make(s), "part", stepLengthOf(u.metres)); b = readStep(text).at(0); rs = anySolidsOfStep(text); }
  catch (const std::exception& e) { CHECK(false); std::printf("  THROWN (%s, a %s in %s): %s\n", what, kindName(s.kind), u.name, e.what()); return; }
  CHECK(rs.size() == 1); if (rs.size() != 1) return;
  const AnyRead& r = rs[0]; const double V = volumeOf(s), tol = readTolOfBrep(b);
  CHECK(tol > 0 && relNear(tol, readRounding() * readRel() * readSizeOfBrep(b), 1e-15) && std::fabs(r.length.metres - u.metres) <= 1e-12 * u.metres);
  if (!r.ok) { ++t.notRead; if (wantExact) { CHECK(false); std::printf("  not read (%s, a %s in %s): %s | %s\n", what, kindName(s.kind), u.name, r.why.c_str(), r.tb.why.c_str()); } return; }
  const double v = anyVolume(r.solid), dv = std::fabs(v - V);
  if (r.solid.isTb()) { ++t.tb; CHECK(dv <= 1e-9 * V); if (!(dv <= 1e-9 * V)) std::printf("  as trimmed faces (%s, a %s in %s): the volume is %.3g of itself off the formula\n", what, kindName(s.kind), u.name, dv / V); return; }
  ++t.mixed; CHECK(r.tol == tol);
  std::vector<std::pair<double, double>> rr; bool exact = false; const bool have = radiiOf(r.solid.mixed(), s, rr, exact); CHECK(have); if (!have) return;
  if (exact) ++t.exact;
  for (const auto& p : rr) { const double d = std::fabs(p.first - p.second); t.worstRadius = std::max(t.worstRadius, d / (0.25 * tol)); CHECK(d <= 0.25 * tol * (1 + 1e-9) + 1e-15 * p.second); }
  // (a tolerance of reading: no dimension moves by more than a quarter of it, so the boundary moves by less than it)
  t.worstVolume = std::max(t.worstVolume, dv / (tol * areaOf(s))); t.worstRel = std::max(t.worstRel, dv / V); CHECK(dv <= tol * areaOf(s) + 1e-12 * V);
  if (wantExact) { CHECK(exact && dv <= 1e-12 * V); if (!(exact && dv <= 1e-12 * V)) std::printf("  not the file's dimensions (%s, a %s in %s): volume %.3g of itself off the formula\n", what, kindName(s.kind), u.name, dv / V); }
}
}  // namespace readtol

static void testReadTol() {
  using namespace readtol; const double t0 = now(); const std::vector<Unit> us = units(); const V3 origin(q(0), q(0), q(0));
  // ---- known answers: the four solids of a few millimetres in files in metres, millimetres and inches
  { Tally t; for (int ui = 0; ui < 3; ++ui) for (int k = 0; k < 4; ++k) one(inUnit(k, us[(size_t)ui].perMm, origin), us[(size_t)ui], true, t, "known");
    std::printf("  the tolerance of reading, known answers: %d solids (metres, millimetres, inches): %d by the reader so far (%d with the file's radii exactly), %d as trimmed faces, %d not read\n", t.n, t.mixed, t.exact, t.tb, t.notRead);
    CHECK(t.n == 12 && t.notRead == 0); }
  // the ball of 3 mm in metres, as the file that showed the error has it: the radius 4e-11 of itself off 3/1000
  { const Shape s = inUnit(0, us[0].perMm, origin); const double V = volumeOf(s);
    LooseBrep b = readStep(writeStep(make(s), "part", stepLengthOf(1.0))).at(0); int radii = 0; for (auto& S : b.surfs) if (S.kind == 2) { S.r *= 1 + 3.75e-11; ++radii; } CHECK(radii >= 1);
    { const AnyRead r = anyOfBrep(b); CHECK(r.ok && !r.solid.isTb()); if (r.ok && !r.solid.isTb()) { CHECK(r.solid.mixed().sphs.size() == 1 && r.solid.mixed().sphs[0].r2 == q(9, 1000000)); CHECK(relNear(anyVolume(r.solid), V, 1e-12)); } }
    // a length of the caller's own that is too coarse for the solid - the 1e-5 the entrances used to ask with: the
    // reader so far is not asked (it gave the radius 2/667 here), the reason is told, and whatever is read is the ball
    { const AnyRead r = anyOfBrep(b, 1e-5); CHECK(r.way.empty() && r.tol == 0 && r.why.find("too coarse") != std::string::npos);
      if (r.ok) CHECK(r.solid.isTb() && relNear(anyVolume(r.solid), V, 1e-9)); }
    // a length of the caller's own that is fine enough: used as it is
    { const AnyRead r = anyOfBrep(b, 1e-8); CHECK(r.ok && !r.solid.isTb() && r.tol == 1e-8); if (r.ok && !r.solid.isTb()) CHECK(r.solid.mixed().sphs[0].r2 == q(9, 1000000)); }
    // GEONEL_READ_ABS_TOL: the fixed length as it was (for comparing): the switch works, and is gone again after it
    { setEnv("GEONEL_READ_ABS_TOL", "1e-5"); const AnyRead r = anyOfBrep(b); setEnv("GEONEL_READ_ABS_TOL", nullptr);
      CHECK(r.tol == 1e-5); CHECK(std::getenv("GEONEL_READ_ABS_TOL") == nullptr || !*std::getenv("GEONEL_READ_ABS_TOL"));
      // (at that length too the radius is 0.003 now: 0.0030000000001 is the decimal number 0.003 with noise - lengthNear)
      CHECK(r.ok && !r.solid.isTb()); if (r.ok && !r.solid.isTb()) CHECK(r.solid.mixed().sphs.size() == 1 && r.solid.mixed().sphs[0].r2 == q(9, 1000000));
      // both switches back - GEONEL_HEAL_SIMPLEST too: the reading as it was until 2026-12-22, the radius 2/667
      { struct Off { bool was; Off() : was(heal_detail::fileLengthsKept()) { heal_detail::fileLengthsKept() = false; } ~Off() { heal_detail::fileLengthsKept() = was; } } off;
        setEnv("GEONEL_READ_ABS_TOL", "1e-5"); const AnyRead o = anyOfBrep(b); setEnv("GEONEL_READ_ABS_TOL", nullptr);
        CHECK(o.ok && !o.solid.isTb()); if (o.ok && !o.solid.isTb()) { CHECK(o.solid.mixed().sphs.size() == 1 && o.solid.mixed().sphs[0].r2 == q(4, 667 * 667));
          std::printf("  the ball of 3 mm in metres as it was read until 2026-12-22 (GEONEL_READ_ABS_TOL=1e-5, GEONEL_HEAL_SIMPLEST): radius %.12g for 0.003, volume %.3g of itself off\n", std::sqrt(o.solid.mixed().sphs[0].r2.toDouble()), std::fabs(anyVolume(o.solid) - V) / V); } }
      const AnyRead again = anyOfBrep(b); CHECK(again.ok && again.tol == readTolOfBrep(b) && relNear(anyVolume(again.solid), V, 1e-12)); } }
  // ---- degenerate
  // a radius at the border of the rounding: a quarter of the tolerance from 3/1000, a little inside and a little outside
  { const Shape s = inUnit(0, us[0].perMm, origin); const LooseBrep b0 = readStep(writeStep(make(s), "part", stepLengthOf(1.0))).at(0); const double w = 0.25 * readTolOfBrep(b0);
    for (double part : {0.9, -0.9, 1.1, -1.1, 0.999, 1.001}) {
      const double f = 1 + part * w / 0.003; const LooseBrep b = scaled(b0, f); const double x = 0.003 * f, tol = readTolOfBrep(b); const AnyRead r = anyOfBrep(b);
      CHECK(r.ok && !r.solid.isTb()); if (!r.ok || r.solid.isTb()) continue;
      const Q r2 = r.solid.mixed().sphs.at(0).r2; const double rd = std::sqrt(r2.toDouble());
      CHECK(std::fabs(rd - x) <= 0.25 * tol * (1 + 1e-9));                      // (never further than the tolerance says)
      if (std::fabs(part) < 1) CHECK(r2 == q(9, 1000000)); else CHECK(!(r2 == q(9, 1000000)));  // (inside: nothing simpler than 3/1000 is there; outside: 3/1000 is not within reach)
      CHECK(std::fabs(anyVolume(r.solid) - 4 * PI * x * x * x / 3) <= tol * 4 * PI * x * x);
    } }
  // the radius 2/667 m - what the ball of 3 mm was read as: a ball that HAS that radius keeps it
  { Tally t; one(Shape{0, q(2, 667), q(0), q(0), origin}, us[0], true, t, "2/667"); CHECK(t.mixed == 1 && t.exact == 1); }
  // solids of the size 1e-3, 1 and 1e3 of the unit, at the origin and a thousand sizes away from it
  { Tally t; int coarse = 0, coarseRead = 0;
    for (const Q& f : {q(1, 10000), q(1, 10), q(100)}) for (int far = 0; far < 2; ++far) for (int k = 0; k < 4; ++k) {
      const V3 at = far ? V3(f * q(10000), f * q(-5000), f * q(2500)) : origin; const Shape s = inUnit(k, f, at);
      one(s, us[1], true, t, far ? "sizes, far from the origin" : "sizes");
      // the same solid with the length 1e-5 given by the caller: too coarse for the size 1e-3 (the reader so far is not
      // asked), fine for the sizes 1 and 1e3 (it is asked with that length); what is read is the solid either way
      try { const LooseBrep b = readStep(writeStep(make(s))).at(0); const AnyRead r = anyOfBrep(b, 1e-5); const bool small = f == q(1, 10000);
        if (small) { ++coarse; CHECK(r.tol == 0 && r.way.empty() && r.why.find("too coarse") != std::string::npos); if (r.ok) { ++coarseRead; CHECK(relNear(anyVolume(r.solid), volumeOf(s), 1e-9)); } }
        else { CHECK(r.ok && r.tol == 1e-5); if (r.ok) CHECK(std::fabs(anyVolume(r.solid) - volumeOf(s)) <= 1e-5 * areaOf(s)); } }
      catch (const std::exception& e) { CHECK(false); std::printf("  THROWN (sizes): %s\n", e.what()); }
    }
    std::printf("  the tolerance of reading, sizes 1e-3 / 1 / 1e3 of the unit: %d solids: %d by the reader so far (%d exactly), %d as trimmed faces, %d not read; with the length 1e-5 given, the %d small ones are not asked of the reader so far (%d of them read as trimmed faces)\n", t.n, t.mixed, t.exact, t.tb, t.notRead, coarse, coarseRead);
    CHECK(t.n == 24 && t.notRead == 0 && coarse == 8); }
  // nothing to measure a solid by: refused with a reason, nothing thrown
  { bool thrown = false; AnyRead r; try { r = anyOfBrep(LooseBrep()); } catch (const std::exception&) { thrown = true; } CHECK(!thrown && !r.ok && !r.why.empty() && r.tol == 0 && readTolOfBrep(LooseBrep()) == 0 && readSizeOfBrep(LooseBrep()) == 0); }
  // ---- random: dimensions with five digits, the unit, the place, the kind
  { Tally t; std::mt19937 rng(20261222); const int N = 6 * RANDOM_N; int decimals = 0;
    auto pick = [&](int lo, int hi) { return (long long)std::uniform_int_distribution<int>(lo, hi)(rng); };
    for (int it = 0; it < N; ++it) {
      const int ui = (int)pick(0, 3); const Unit& u = us[(size_t)ui]; const Q f = u.perMm; const int kind = (int)pick(0, 3);
      auto len = [&](int lo, int hi) { return q(pick(lo, hi), 1000) * f; };  // (millimetres with three decimals, in the unit of the file)
      const V3 at(q(pick(-200000, 200000), 1000) * f, q(pick(-200000, 200000), 1000) * f, q(pick(-200000, 200000), 1000) * f);
      Shape s{kind, q(0), q(0), q(0), at};
      if (kind == 0) s.a = len(500, 60000);
      else if (kind == 1) { s.a = len(500, 60000); s.b = len(500, 60000); }
      else if (kind == 2) { s.a = q(pick(100, 3000), 1000); s.b = len(500, 20000); s.c = s.b + len(500, 40000); }
      else { s.b = len(500, 20000); s.a = s.b + len(500, 40000); }
      one(s, u, kind != 2 && ui != 2, t, "random");  // (a decimal number in the file: exactly; inches and the slope of a cone are no decimals - within the tolerance)
      if (kind != 2 && ui != 2) ++decimals;
    }
    std::printf("  the tolerance of reading, random: %d solids: %d by the reader so far (%d with the file's radii exactly), %d as trimmed faces, %d not read; a radius moved by at most %.3g of a quarter of the tolerance, the volume off the formula by at most %.3g of (tolerance x area) = %.3g of itself\n",
                t.n, t.mixed, t.exact, t.tb, t.notRead, t.worstRadius, t.worstVolume, t.worstRel);
    std::printf("  ... of them %d with lengths that are decimal numbers in the file\n", decimals);
    CHECK(t.n == N && t.notRead == 0 && t.exact >= decimals); }
  // ---- the rule below the tolerance: a decimal number of the file is that number (heal.hpp)
  { using heal_detail::decimalOf; using heal_detail::lengthNear; using heal_detail::simplestNear; Q d;
    CHECK(decimalOf(0.003, d) && d == q(3, 1000)); CHECK(decimalOf(-12.345, d) && d == q(-12345, 1000)); CHECK(decimalOf(0.0, d) && d == q(0));
    CHECK(decimalOf(0.011605668, d) && d == q(11605668, 1000000000)); CHECK(decimalOf(2500.0, d) && d == q(2500)); CHECK(decimalOf(1e-30, d) && d * q(1000000) * q(1000000) * q(1000000) * q(1000000) * q(1000000) == q(1));
    CHECK(decimalOf(123456789012.0, d) && d == q(123456789012LL)); CHECK(decimalOf(0.123456789012, d) && d == q(123456789012LL, 1000000000000LL));   // (12 digits: the border)
    CHECK(!decimalOf(0.1234567890123, d)); CHECK(!decimalOf(1234567890123.0, d));                                                                 // (13 digits)
    CHECK(!decimalOf(0.0030000000001124006, d)); CHECK(!decimalOf(0.1 + 0.2, d)); CHECK(!decimalOf(15.0 / 127, d)); CHECK(!decimalOf(std::sqrt(2.0), d));  // (noise, a sum, an inch, a root)
    CHECK(!decimalOf(std::nan(""), d) && !decimalOf(HUGE_VAL, d));
    CHECK(lengthNear(0.011605668, 1e-6) == q(11605668, 1000000000));          // (the file's number - not the simplest within the tolerance,
    CHECK(!(simplestNear(0.011605668, 1e-6) == q(11605668, 1000000000)));     //  which is another one)
    // a short decimal number with noise on it is that number - not the rational with the smallest denominator beside it
    CHECK(lengthNear(0.0030000000001124006, 1e-8) == q(3, 1000) && lengthNear(0.0030000000001124006, 2.5e-6) == q(3, 1000) && simplestNear(0.0030000000001124006, 2.5e-6) == q(2, 667));  // (Rhino's ball of 3 mm in metres)
    CHECK(lengthNear(-0.088899999999998994, 6.7e-6) == q(-889, 10000) && simplestNear(-0.088899999999998994, 6.7e-6) == q(-113, 1271));  // (a face of the plate of ABC 00000429)
    CHECK(lengthNear(0.00025000000000004, 8.5e-8) == q(1, 4000) && simplestNear(0.00025000000000004, 8.5e-8) == q(1, 3999));            // (a fillet of 0.25 mm on a part of 34 mm)
    CHECK(lengthNear(0.3000200000004, 1e-6) == q(30002, 100000));             // (the decimal at the distance of noise; 0.3 is not within the tolerance)
    CHECK(lengthNear(5.0000000435, 2.5e-6) == q(5) && lengthNear(0.011605668, 2.5e-6) == q(11605668, 1000000000));  // (noise of 1e-7 written with few digits: 5 - but no digits of a number of the file are dropped for a number one digit shorter)
    CHECK(lengthNear(0.4866996790, 1.2e-6) == q(486699679, 1000000000));      // (a coordinate that was computed, written with ten decimals: not 0.4867, 3e-7 away - ABC 00000184)
    CHECK(lengthNear(0.012610000008265138, 1.8e-7) == q(1261, 100000));       // (noise of 7e-10 of itself: a change of units; ABC 00000252)
    // ... and what is no decimal number up to noise goes by the simplest rational, as before: an inch, a third, a root
    CHECK(lengthNear(15.0 / 127, 7.5e-7) == q(15, 127) && lengthNear(1.0 / 3, 1e-6) == q(1, 3));
    { const double x = std::sqrt(2.0), w = 1e-6; const Q r = lengthNear(x, w); CHECK(r == simplestNear(x, w) && std::fabs(r.toDouble() - x) <= w); }
    { const double x = 0.0030000001, w = 1e-9; CHECK(std::fabs(lengthNear(x, w).toDouble() - x) <= w); }   // (noise beyond the tolerance: never further than the tolerance)
    CHECK(lengthNear(1e-9, 1e-8) == q(0) && lengthNear(-1e-9, 1e-8) == q(0)); // (within the tolerance of nothing: nothing)
    CHECK(lengthNear(0.1 + 0.2, 1e-9) == q(3, 10));
    // the switch back: every length the simplest within the tolerance (GEONEL_HEAL_SIMPLEST)
    { struct Off { bool was; Off() : was(heal_detail::fileLengthsKept()) { heal_detail::fileLengthsKept() = false; } ~Off() { heal_detail::fileLengthsKept() = was; } } off;
      CHECK(lengthNear(0.011605668, 1e-6) == simplestNear(0.011605668, 1e-6)); }
    CHECK(heal_detail::fileLengthsKept()); }
  // a ball with a radius of a real part (ABC 00000000: SPHERICAL_SURFACE of the radius 0.0116056680 in a file in metres),
  // at a place with as many decimals: read with that radius exactly; with the rule off, with another one within the tolerance
  { const Shape s{0, q(11605668, 1000000000), q(0), q(0), V3(q(742037705, 10000000000LL), q(-619555716, 10000000000LL), q(296465131, 10000000000LL))};
    Tally t; one(s, us[0], true, t, "a radius of a real part"); CHECK(t.mixed == 1 && t.exact == 1);
    { struct Off { bool was; Off() : was(heal_detail::fileLengthsKept()) { heal_detail::fileLengthsKept() = false; } ~Off() { heal_detail::fileLengthsKept() = was; } } off;
      Tally t2; one(s, us[0], false, t2, "a radius of a real part, the rule off"); CHECK(t2.mixed == 1);
      std::printf("  a ball of the radius 0.011605668 m: the file's radius exactly; with the rule off (as until 2026-12-22) %s, the volume %.3g of itself off\n", t2.exact ? "exactly too" : "another radius within the tolerance", t2.worstRel); } }
  std::printf("  the tolerance of reading: %.1f s\n", now() - t0);
}
