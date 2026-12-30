#!/usr/bin/env python3
"""What would the readers of trimmed B-reps refuse a solid for NEXT, if a kind of tangent edge they do not read were read?
A MEASUREMENT. Nothing here is a reading: the library is not changed, and what the patched copy "reads" is not proved.

  tb_assume_census.py build [--out build/assume]
        copies include/ to <out>/include, puts the assumptions into the COPY (exact replacements of text: when a header
        has changed there, this stops and says where), and builds tools/corpus/realcorpus_step.cpp against the copy.
  tb_assume_census.py run <kernel.jsonl> <rhino.jsonl> <result.jsonl> [--assume 1234F] [--match <regex>] [--only <regex>]
                          [--out build/assume] [--data ../corpus-data] [--jobs 3]
        every solid of <kernel.jsonl> (the records of tools/corpus/realcorpus_run.py) whose `tbread` step was refused with a
        reason that matches --match (default: the tangent edges on free-form surfaces) is read again by the patched
        tool (`tbread`, its own limit of 60 s) with the assumptions of --assume, and the last reason is recorded.
  tb_assume_census.py table <result.jsonl>

The assumptions (GEONEL_TRIAL_RAIL in the patched copy only; a letter each):
  1 2 3 4   a tangent edge along a border of a free-form surface that is no line and no circle, on a cylinder (1), a
            sphere (2), a cone (3), a torus (4): taken as a rail (the reader's own second reading for such a border in
            a PLANE) - the rows of the file are left as they are (the surface does not touch exactly), the wall is ruled
            along the other surface's gradient at every control point of the border;
  F         a tangent edge between two free-form surfaces, along a border of one of them: the same, the wall ruled
            along the other surface's normal.
  ttProve proves NOTHING of such an edge in the patched copy (it only notes that the ends of its two halves are one
  point). Everything else - the corners, tbBuild, the other proofs of ttProve, tbCheck - runs as it is.
What the numbers mean: a solid that is still refused shows the next thing in its way (an upper bound of what reading
that kind of edge would bring). A solid that reaches tbBuild meets surfaces that do not touch exactly, which the real
reading would not give it: what happens after that (a refusal, the limit of time) says little. A solid that is "read"
here is NOT read - its volume against Rhino's says only that nothing else stood in the way.
(GEONEL_TRIAL_VOID=1 in the environment: the tangent reader does not refuse a solid with a void at once.)
The files of the corpus are only read; nothing in them is run.
"""
import argparse, collections, glob, io, json, os, re, shutil, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_MATCH = r"(neither a line nor a circle, on a \w+ \(not yet\)|between two free-form surfaces \(not yet\)|not along a border of it \(not yet\)|touch in part \(not yet\)|in a way not read yet)$"


def patch(d):
    def rep(fn, old, new, count=1):
        p = os.path.join(d, fn); s = io.open(p, encoding='utf-8', newline='').read()
        if s.count(old) != count:
            sys.exit('%s: the text to replace is there %d times (expected %d): %s' % (fn, s.count(old), count, old[:90]))
        io.open(p, 'w', encoding='utf-8', newline='').write(s.replace(old, new))
    # 1: classify - a border on a curved surface that is no line and no circle: a rail in the trial
    rep('step_tb_tangent.hpp',
     "if (inPlane && !ttNoRails()) { if (stt_detail::railPass()) { ft.rail = true; return true; } stt_detail::railSeen() = true; }",
     "if (inPlane && !ttNoRails()) { if (stt_detail::railPass()) { ft.rail = true; return true; } stt_detail::railSeen() = true; }\n"
     "        if (!inPlane && std::getenv(\"GEONEL_TRIAL_RAIL\") && bs.kind >= 1 && std::strchr(std::getenv(\"GEONEL_TRIAL_RAIL\"), '0' + bs.kind)) { if (stt_detail::railPass()) { ft.rail = true; return true; } stt_detail::railSeen() = true; }")
    # 2: the rows stay as the file has them
    rep('step_tb_tangent_free.hpp',
     "      if (fr.form.kind != 0 || G.m < 3 || G.n < 2) {",
     "      if (fr.form.kind != 0 && std::getenv(\"GEONEL_TRIAL_RAIL\")) continue;\n      if (fr.form.kind != 0 || G.m < 3 || G.n < 2) {")
    # 3: the wall along the gradient of the other surface at every control point
    rep('step_tb_tangent.hpp',
     "const V3 n = fr->form.pl.n; const double nl = std::sqrt(dot(n, n).toDouble());",
     "const bool trialW = fr->form.kind != 0; const V3 n = trialW ? V3(Q(1), Q(0), Q(0)) : fr->form.pl.n; const double nl = std::sqrt(dot(n, n).toDouble());")
    rep('step_tb_tangent.hpp',
     "for (const H4& c : C) for (const Q& mu : {m0, m1}) M.h.push_back(H4{c[0] + n[0] * mu * c[3], c[1] + n[1] * mu * c[3], c[2] + n[2] * mu * c[3], c[3]});",
     "for (const H4& c : C) { V3 nc = n; if (trialW) { const V3 x = fromH(c); tt_detail::A3<Q> g; if (fr->form.kind < 0) { const D3 nd = unitD(footOn(freeD.at(fr->other), D3{{x[0].toDouble(), x[1].toDouble(), x[2].toDouble()}}).N); g = {Q::fromDouble(nd[0]), Q::fromDouble(nd[1]), Q::fromDouble(nd[2])}; } else g = tt_detail::formGrad<Q>(fr->form, {x[0], x[1], x[2]}); const double gl = std::sqrt((g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).toDouble()); const Q f = Q::fromDouble(1.0 / gl); nc = V3(Q::fromDouble((g[0] * f).toDouble()), Q::fromDouble((g[1] * f).toDouble()), Q::fromDouble((g[2] * f).toDouble())); }\n"
     "        for (const Q& mu : {m0, m1}) M.h.push_back(H4{c[0] + nc[0] * mu * c[3], c[1] + nc[1] * mu * c[3], c[2] + nc[2] * mu * c[3], c[3]}); }")
    # 4: nothing is proved of such a rail
    rep('tb_tangent.hpp',
     "if (freeA == (sp.forms[(size_t)sm.sb].kind < 0) || sp.forms[(size_t)sm.aux].kind >= 0",
     "const bool bothFreeT = std::getenv(\"GEONEL_TRIAL_RAIL\") && sp.forms[(size_t)sm.sa].kind < 0 && sp.forms[(size_t)sm.sb].kind < 0;\n      if ((!bothFreeT && freeA == (sp.forms[(size_t)sm.sb].kind < 0)) || sp.forms[(size_t)sm.aux].kind >= 0")
    rep('tb_tangent.hpp',
     "const TtForm& fG = sp.forms[(size_t)sG]; if (fG.kind != 0) throw bad(\"it runs along a border of a surface without an equation that is no line and no circle, on a surface that is no plane (not yet)\");",
     "const TtForm& fG = sp.forms[(size_t)sG]; if (fG.kind != 0 && !std::getenv(\"GEONEL_TRIAL_RAIL\")) throw bad(\"it runs along a border of a surface without an equation that is no line and no circle, on a surface that is no plane (not yet)\");\n"
     "      if (fG.kind != 0) {  // TRIAL: nothing is proved\n"
     "        const auto tcT = T.touch.find({std::min(sm.sa, sm.sb), std::max(sm.sa, sm.sb)});\n"
     "        if (tcT == T.touch.end() || tcT->second.aux != sm.aux || tcT->second.cross) throw BoolError(\"input\", \"TRIAL: what is said of two surfaces that touch is not what is seen\");\n"
     "        const bool alongT = tcT->second.nn > 0;\n"
     "        for (const auto& pr : {std::make_pair(eF.v0, alongT ? eG.v0 : eG.v1), std::make_pair(eF.v1, alongT ? eG.v1 : eG.v0)}) { const int x = top(pr.first), y = top(pr.second); if (x != y) cls[(size_t)std::max(x, y)] = std::min(x, y); }\n"
     "        if (eF.closed || eG.closed) throw bad(\"TRIAL: a closed rail\");\n"
     "        proved.insert(ka); proved.insert(kb); provedTouch.insert(tcT->first); continue;\n"
     "      }")
    # 5: free x free
    rep('step_tb_tangent.hpp',
     "if (fa && fb) { why = \"a tangent edge between two free-form surfaces (not yet)\"; return false; }",
     "if (fa && fb) { why = \"a tangent edge between two free-form surfaces (not yet)\";\n"
     "      if (std::getenv(\"GEONEL_TRIAL_RAIL\") && std::strchr(std::getenv(\"GEONEL_TRIAL_RAIL\"), 'F')) { const size_t m = pts[e].size();\n"
     "        for (int which = 0; which < 2; ++which) { const int sF = which ? sb : sa; if (!freeMates.count(sF)) freeMates[sF] = tb_detail::seamsOf(freeP.at(sF)); bool can[4] = {true, true, true, true};\n"
     "          for (int k = 0; k < 3; ++k) { const SFoot f = footOn(freeD.at(sF), pts[e][m * (size_t)(k + 1) / 4]); const double ee = 1e-6; bool on[4] = {false, false, false, false};\n"
     "            if (f.patch >= 0) { on[0] = f.v < ee; on[1] = f.u > 1 - ee; on[2] = f.v > 1 - ee; on[3] = f.u < ee; for (int sd = 0; sd < 4; ++sd) if (on[sd] && freeMates.at(sF)[(size_t)f.patch][(size_t)sd].patch >= 0) on[sd] = false; }\n"
     "            for (int sd = 0; sd < 4; ++sd) can[sd] = can[sd] && on[sd]; }\n"
     "          int side = -1; for (int sd = 0; sd < 4 && side < 0; ++sd) if (can[sd]) side = sd;\n"
     "          if (side >= 0) { ft.sF = sF; ft.sB = which ? sa : sb; ft.side = side; if (stt_detail::railPass()) { ft.rail = true; return true; } stt_detail::railSeen() = true; return false; } }\n"
     "        why = \"TRIAL: a tangent edge between two free-form surfaces, along a border of neither\"; }\n"
     "      return false; }")
    # 6: a free-form other surface has no direction and is no surface that is moved to touch
    rep('step_tb_tangent.hpp', "for (const auto& kv : freeTan) if (kindOf(kv.second.sB) != 2) ok[dirOf.at(kv.second.sB).first] = false;", "for (const auto& kv : freeTan) if (kindOf(kv.second.sB) != 2 && kindOf(kv.second.sB) >= 0) ok[dirOf.at(kv.second.sB).first] = false;")
    rep('step_tb_tangent.hpp', "for (const auto& kv : freeTan) touch.insert(kv.second.sB);", "for (const auto& kv : freeTan) if (kindOf(kv.second.sB) >= 0) touch.insert(kv.second.sB);")
    rep('step_tb_tangent.hpp', "for (const auto& kv : freeTan) touching.insert(kv.second.sB);", "for (const auto& kv : freeTan) if (kindOf(kv.second.sB) >= 0) touching.insert(kv.second.sB);")
    # 7: a void is not refused at once (GEONEL_TRIAL_VOID)
    rep('step_tb_tangent.hpp', "for (const LooseBFace& f : in0.faces) if (f.shell != 0) { why = \"a void (not yet)\"; return false; }", "for (const LooseBFace& f : in0.faces) if (f.shell != 0 && !std::getenv(\"GEONEL_TRIAL_VOID\")) { why = \"a void (not yet)\"; return false; }")
    # 8: three rows between a rail in a plane and a rail on another surface: the plane's rail takes the middle row
    rep('step_tb_tangent_free.hpp',
     "      if (other && !other->rail) { why = \"a free-form surface of three rows that touches a plane along a border that is no line and no circle, and another surface along the border across (not yet)\"; return false; }",
     "      if (other && other->form.kind != 0 && std::getenv(\"GEONEL_TRIAL_RAIL\")) other = nullptr;\n      if (other && !other->rail) { why = \"a free-form surface of three rows that touches a plane along a border that is no line and no circle, and another surface along the border across (not yet)\"; return false; }")


def build(a):
    ek = os.path.join(a.out, 'include')
    if os.path.isdir(ek):
        shutil.rmtree(ek)
    os.makedirs(a.out, exist_ok=True)
    shutil.copytree(os.path.join(HERE, '..', '..', 'include'), ek)
    patch(os.path.join(ek, 'geonel', 'exact'))
    cmd = ['clang++', '-std=c++17', '-O2', '-I' + ek, '-Wl,--stack,8388608', '-o', os.path.join(a.out, 'step.exe'), os.path.join(HERE, '..', 'corpus', 'realcorpus_step.cpp')]
    if os.name != 'nt':
        cmd = [c for c in cmd if not c.startswith('-Wl,--stack')]
    print(' '.join(cmd), flush=True)
    sys.exit(subprocess.run(cmd).returncode)


def path_of(data, key):
    top, base = key.split('/', 1); base = base.split('/')[-1]
    h = glob.glob(os.path.join(data, top, 'files', base[:8], base + '.*')) or glob.glob(os.path.join(data, '*', top, '**', base + '.*'), recursive=True)
    return h[0] if h else None


def run(a):
    rh = {}
    for l in open(a.rhino, encoding='utf-8'):
        r = json.loads(l); rh[r['file']] = r
    jobs = []
    for l in open(a.kernel, encoding='utf-8'):
        r = json.loads(l)
        if r.get('step') == 'tbread' and r['status'] == 'refused' and re.search(a.match, r.get('reason', '')) and re.search(a.only, r['file']):
            jobs.append((r['file'], r['k'], r['reason']))
    exe = os.path.abspath(os.path.join(a.out, 'step.exe'))

    def one(j):
        key, k, why = j; p = path_of(a.data, key); rec = {'file': key, 'k': k, 'before': why.split(' | ')[-1][-200:], 'assume': a.assume}
        if not p:
            rec['status'] = 'no file'; return rec
        env = dict(os.environ); env['GEONEL_TBDBG'] = '1'; env['GEONEL_TRIAL_RAIL'] = a.assume
        try:
            o = subprocess.run([exe, 'tbread', p, str(k)], capture_output=True, timeout=150, env=env).stdout.decode('utf-8', 'replace').strip().splitlines()
            t = [x for x in o if x.startswith('{')]
            rec.update(json.loads(t[-1]) if t else {'status': 'limit'})  # (the tool's own limit of 60 s of the processor: it ends without a line)
            for mark, name in (('dbg: with the borders of free-form surfaces in planes read as rails: ', 'after'), ('dbg: with the corners between two edges whose other surfaces touch there read so: ', 'after_corners')):
                x = [y for y in o if y.startswith(mark)]
                if x and rec.get('status') != 'read':
                    rec[name] = x[-1][len(mark):]
        except subprocess.TimeoutExpired:
            rec['status'] = 'limit'
        except ValueError:
            rec['status'] = 'crash'
        if rec.get('status') == 'read':
            b = (rh.get(key) or {}).get('breps') or []
            if k < len(b) and b[k].get('volume'):
                rec['rhino_volume'] = b[k]['volume']; rec['rhino_faces'] = b[k].get('faces')
        return rec

    print('%d solids' % len(jobs), flush=True)
    with open(a.result, 'w', encoding='utf-8', newline='\n') as f, ThreadPoolExecutor(a.jobs) as pool:
        for rec in pool.map(one, jobs):
            f.write(json.dumps(rec) + '\n'); f.flush()
    table(a)


def last_reason(r):
    w = r.get('after_corners') or r.get('after') or r.get('reason', '')
    w = w.split(' / with the B-spline surfaces')[-1].split(' | ')[-1]
    w = re.sub(r'^.*?(joints?\): |with tangent edges: )', '', w)
    w = re.sub(r'\([-0-9.e, ]+\)', '(P)', w)
    return re.sub(r'[0-9.]+e?[-+0-9]*', 'N', w)


def table(a):
    c = collections.Counter(); ex = collections.defaultdict(list)
    for l in open(a.result, encoding='utf-8'):
        r = json.loads(l); s = r['status']
        key = (s, 'the assumption was used' if ('after' in r or s in ('read', 'limit')) else 'refused before the assumption could be used', '' if s in ('read', 'limit') else last_reason(r)[-190:])
        c[key] += 1; ex[key].append('%s:%d' % (r['file'].split('/')[-1][:8], r['k']))
    for k, v in c.most_common():
        print('%3d | %s | %s | %s | %s' % (v, k[0], k[1], k[2], ' '.join(ex[k][:12])))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    b = sub.add_parser('build'); b.add_argument('--out', default='build/assume')
    r = sub.add_parser('run'); r.add_argument('kernel'); r.add_argument('rhino'); r.add_argument('result'); r.add_argument('--assume', default='1234F'); r.add_argument('--match', default=DEFAULT_MATCH); r.add_argument('--only', default='')
    r.add_argument('--out', default='build/assume'); r.add_argument('--data', default='../corpus-data'); r.add_argument('--jobs', type=int, default=3)
    t = sub.add_parser('table'); t.add_argument('result')
    a = ap.parse_args()
    {'build': build, 'run': run, 'table': table}[a.cmd](a)


if __name__ == '__main__':
    main()
