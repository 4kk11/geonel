#!/usr/bin/env python3
"""headers.py - every header of include/geonel can be taken by itself, all of them together in either order, and by two files of one program.

  headers.py [--cxx clang++] [--jobs 4]        exit 0 where all of that holds; else the first error of each. It also tells whatever is included that is
                                               neither a header of ours nor one of the C++ standard library (pthread.h, process.h: of the system)
"""
import argparse, concurrent.futures as cf, glob, os, re, subprocess, sys, tempfile
ap = argparse.ArgumentParser(); ap.add_argument("--cxx", default=os.environ.get("CXX", "c++")); ap.add_argument("--jobs", type=int, default=4); a = ap.parse_args()
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); I = os.path.join(ROOT, "include"); G = os.path.join(I, "geonel"); H = sorted(os.path.basename(p) for p in glob.glob(os.path.join(G, "*.hpp"))); bad = []
STD = set("""algorithm array atomic bitset cctype cerrno cfenv cfloat charconv chrono cinttypes climits cmath complex condition_variable cstddef cstdint cstdio cstdlib cstring deque exception
filesystem forward_list fstream functional future initializer_list iomanip ios iosfwd iostream istream iterator limits list locale map memory mutex new numeric optional ostream queue random ratio
regex set shared_mutex sstream stack stdexcept streambuf string string_view system_error thread tuple type_traits typeindex typeinfo unordered_map unordered_set utility valarray variant vector pthread.h process.h""".split())
for h in H:
    for q, n in re.findall(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]', open(os.path.join(G, h), encoding="utf-8").read(), re.M):
        if q == "<" and n not in STD: bad.append(f"{h}: takes <{n}>, which is not of the standard library")
        if q == '"' and not any(os.path.exists(os.path.join(d, n)) for d in (G,)): bad.append(f'{h}: takes "{n}", which is not here')
with tempfile.TemporaryDirectory() as d:
    def cc(name, text, *more):
        p = os.path.join(d, name + ".cpp"); open(p, "w").write(text); r = subprocess.run([a.cxx, "-std=c++17", "-I" + I, *(more or ["-fsyntax-only"]), p], capture_output=True, text=True)
        return None if r.returncode == 0 else name + ": " + next((l for l in r.stderr.splitlines() if "error" in l), r.stderr[:200])
    inc = lambda l: "".join(f'#include "geonel/{h}"\n' for h in l)
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        jobs = [ex.submit(cc, h, inc([h])) for h in H] + [ex.submit(cc, "all_a", inc(H) + "double other();\nint main() { return std::fabs(geonel::volume(geonel::makeBox(geonel::Frame(), 1, 2, 3)) + other() - 12) < 1e-12 ? 0 : 1; }\n", "-O0", "-c", "-o", os.path.join(d, "a.o")), ex.submit(cc, "all_b", inc(H[::-1]) + "double other() { return geonel::volume(geonel::makeBox(geonel::Frame(), 1, 2, 3)); }\n", "-O0", "-c", "-o", os.path.join(d, "b.o"))]
        bad += [r for r in (j.result() for j in jobs) if r]
    if not any(b.startswith("all_") for b in bad):
        exe = os.path.join(d, "both"); r = subprocess.run([a.cxx, os.path.join(d, "a.o"), os.path.join(d, "b.o"), "-pthread", "-o", exe], capture_output=True, text=True)
        if r.returncode: bad.append("two files of one program: " + (r.stderr.splitlines() or ["?"])[0])
        elif subprocess.run([exe]).returncode: bad.append("the program of two files answers wrongly")
print(f"headers: {len(H)} checked, {len(bad)} failed"); print("\n".join(bad)); sys.exit(1 if bad else 0)
