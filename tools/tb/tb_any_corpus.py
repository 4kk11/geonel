#!/usr/bin/env python3
"""The one reader of B-reps of trimmed faces (tb_any.hpp, tbSolidOfBrepAny) on the real-part corpus, each solid in a
process of its own (tools/tb/tb_any_step.cpp), and the comparison with the records of the two readers it is made of.

  tb_any_corpus.py run <list.jsonl> <out.jsonl> [--exe build/tb_any_step.exe] [--data ../corpus-data] [--jobs 4]
                       [--timeout 240] [--mode read|mesh] [--only-read]
  tb_any_corpus.py compare <out.jsonl> <base.jsonl> [<base2.jsonl> ...]
  tb_any_corpus.py summary <out.jsonl>

list.jsonl: records with "file" and "k" (the records of an earlier measurement of reading: the same solids).
--only-read: only the solids whose record in the list says "read" (for the mesh).
compare: every solid that a base read must be read here, with the same volume (relative 1e-9).
The files are only read; nothing in them is run. A run that is interrupted goes on where it stopped.
"""
import argparse, collections, json, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor


def load(path, key='read'):
    out = {}
    for line in open(path, encoding='utf-8'):
        if line.strip():
            r = json.loads(line)
            out[(r['file'], r['k'])] = r.get(key) or {}
    return out


def run_one(exe, data, mode, key, timeout, extra):
    args = [os.path.abspath(exe), mode, os.path.join(data, key[0]), str(key[1])] + extra
    t0 = time.time()
    try:
        p = subprocess.run(args, capture_output=True, timeout=timeout)
        text = p.stdout.decode('utf-8', 'replace').strip()
        try:
            rec = json.loads(text)
        except ValueError:
            rec = {'status': 'crash', 'returncode': p.returncode, 'partial': text[:600]}
    except subprocess.TimeoutExpired as e:
        rec = {'status': 'timeout', 'partial': (e.stdout or b'').decode('utf-8', 'replace')[:600]}
    rec['wall'] = round(time.time() - t0, 3)
    return {'file': key[0], 'k': key[1], mode: rec}


def run(a):
    todo = []
    for line in open(a.list, encoding='utf-8'):
        if line.strip():
            r = json.loads(line)
            if a.only_read and (r.get('read') or {}).get('status') != 'read':
                continue
            todo.append((r['file'], r['k']))
    done = set(load(a.out, a.mode)) if os.path.exists(a.out) else set()
    todo = [k for k in todo if k not in done]
    print('%d solids to run (%d done before)' % (len(todo), len(done)), flush=True)
    n = 0
    with open(a.out, 'a', encoding='utf-8', newline='\n') as out, ThreadPoolExecutor(a.jobs) as pool:
        for rec in pool.map(lambda k: run_one(a.exe, a.data, a.mode, k, a.timeout, a.extra), todo):
            out.write(json.dumps(rec) + '\n'); out.flush(); n += 1
            if n % 100 == 0:
                print(n, flush=True)
    print('done', flush=True)


def summary(a):
    R = load(a.out)
    print('solids %d: %s' % (len(R), dict(collections.Counter(r.get('status') for r in R.values()))))
    print('  read by: %s' % dict(collections.Counter(r.get('via') for r in R.values() if r.get('status') == 'read')))
    why = collections.Counter()
    for r in R.values():
        if r.get('status') == 'not read':
            w = r.get('why_tangent') or r.get('why') or ''
            why[('tangent: ' if r.get('why_tangent') else '') + ': '.join(w.split(': ')[:3])[:150]] += 1
    print('not read, by reason:')
    for k, v in why.most_common(40):
        print('  %4d  %s' % (v, k))
    mg = collections.Counter((r.get('merge') or {}).get('status') for r in R.values() if r.get('status') == 'read')
    print('faces in one plane put together after reading (tbMergePlanes): %s' % dict(mg))
    bad = []; ts = []; tr = []
    for k, r in R.items():
        m = r.get('merge') or {}
        if r.get('status') == 'read' and m.get('status') == 'merged':
            v0, v1 = r['solid']['volume'], m['solid']['volume']; ts.append(m['seconds']); tr.append(r['read_seconds'])
            if abs(v0 - v1) > 1e-9 * abs(v0):
                bad.append((k, v0, v1))
    if ts:
        print('  merged %d: seconds of merging, sum %.1f (median %.3f, max %.1f); of reading those solids, sum %.1f; volume changed beyond 1e-9: %d' % (len(ts), sum(ts), sorted(ts)[len(ts) // 2], max(ts), sum(tr), len(bad)))
    for b in bad[:10]:
        print('    ', b)
    secs = sorted(r['read_seconds'] for r in R.values() if r.get('status') == 'read')
    if secs:
        print('seconds of reading (wall, in the process): median %.3f, 90%% %.3f, max %.1f, sum %.0f' % (secs[len(secs) // 2], secs[int(0.9 * len(secs))], secs[-1], sum(secs)))


def compare(a):
    R = load(a.out)
    read = {k for k, r in R.items() if r.get('status') == 'read'}
    union = set()
    for path in a.base:
        B = load(path); b = {k for k, r in B.items() if r.get('status') == 'read'}; union |= b
        lost = sorted(b - read); both = b & read; off = []
        for k in both:
            v0, v1 = B[k]['solid']['volume'], R[k]['solid']['volume']
            if abs(v0 - v1) > 1e-9 * max(abs(v0), abs(v1)):
                off.append((abs(v0 - v1) / max(abs(v0), abs(v1)), k, v0, v1))
        print('%s: read there %d, of those read here %d, lost %d; volumes beyond relative 1e-9: %d; read here and not there: %d' % (os.path.basename(path), len(b), len(both), len(lost), len(off), len(read - b)))
        for k in lost[:30]:
            r = R.get(k, {})
            print('   LOST %s solid %d: %s | %s | %s' % (k[0], k[1], r.get('status'), (r.get('why') or '')[:140], (r.get('why_tangent') or '')[:140]))
        for o in sorted(off, reverse=True)[:30]:
            print('   VOLUME %.2e %s solid %d: there %.15g, here %.15g' % (o[0], o[1][0], o[1][1], o[2], o[3]))
    print('read here %d of %d; read by any of the bases %d; read here and by none of them %d' % (len(read), len(R), len(union), len(read - union)))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run')
    r.add_argument('list'); r.add_argument('out'); r.add_argument('extra', nargs='*')
    r.add_argument('--exe', default='build/tb_any_step.exe'); r.add_argument('--data', default='../corpus-data')
    r.add_argument('--jobs', type=int, default=4); r.add_argument('--timeout', type=float, default=240)
    r.add_argument('--mode', default='read'); r.add_argument('--only-read', action='store_true')
    s = sub.add_parser('summary'); s.add_argument('out')
    c = sub.add_parser('compare'); c.add_argument('out'); c.add_argument('base', nargs='+')
    a = ap.parse_args()
    {'run': run, 'summary': summary, 'compare': compare}[a.cmd](a)
