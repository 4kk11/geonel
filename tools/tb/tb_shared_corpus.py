#!/usr/bin/env python3
"""Two solids of one file that share a surface: is it ONE surface after reading? (tools/tb/tb_bool_step.cpp `shared`)

  tb_shared_corpus.py run <pairs.jsonl> <out.jsonl> [--exe build/tb_bool_step.exe] [--data ../corpus-data] [--jobs 1] [--timeout 300]
        for every pair of solids of <pairs.jsonl> (a record of tb_bool_corpus.py --mode pairs): the surfaces, one of each
        solid, that are within 1e-6 of the size of the two of each other, and whether they are the same surface exactly
  tb_shared_corpus.py table <shared.jsonl> <pairs.jsonl>
        the pairs of solids with such surfaces that are NOT one surface, against the operations of <pairs.jsonl>
  tb_shared_corpus.py diff <before.jsonl> <after.jsonl>
        two records of tb_bool_corpus.py (the same operations, read without and with the list of shared surfaces): what
        was solved and is solved, newly solved, lost; the identities of the newly solved; how far the volumes of the
        solids and of the results that were solved both times moved

The files are only read; nothing in them is run.
"""
import argparse, collections, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor


def pairs_of(name):
    seen, out = set(), []
    for line in open(name, encoding='utf-8'):
        r = json.loads(line)
        key = (r['file'], r['k'], r['k2'])
        if key not in seen:
            seen.add(key)
            out.append(key)
    return out


def run(a):
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding='utf-8'):
            r = json.loads(line)
            done.add((r['file'], r['k'], r['k2']))
    jobs = [p for p in pairs_of(a.pairs) if p not in done]
    print('%d pairs to run (%d done before)' % (len(jobs), len(done)), flush=True)

    def one(p):
        rec = {'file': p[0], 'k': p[1], 'k2': p[2]}
        try:
            out = subprocess.run([os.path.abspath(a.exe), 'shared', os.path.join(a.data, p[0]), str(p[1]), str(p[2])], capture_output=True, timeout=a.timeout).stdout
            text = out.decode('utf-8', 'replace').strip()
            try:
                rec.update(json.loads(text))
            except ValueError:
                rec.update({'status': 'crash', 'partial': text[:600]})
        except subprocess.TimeoutExpired:
            rec['status'] = 'timeout'
        return rec

    with open(a.out, 'a', encoding='utf-8', newline='\n') as out, ThreadPoolExecutor(a.jobs) as pool:
        for rec in pool.map(one, jobs):
            out.write(json.dumps(rec) + '\n')
            out.flush()
    print('done', flush=True)


def table(a):
    shared = {}
    for line in open(a.shared, encoding='utf-8'):
        r = json.loads(line)
        shared[(r['file'], r['k'], r['k2'])] = r
    ops = collections.defaultdict(list)
    for line in open(a.pairs, encoding='utf-8'):
        r = json.loads(line)
        ops[(r['file'], r['k'], r['k2'])].append(r)
    print('pairs of solids: %d, by status of the look: %s' % (len(shared), dict(collections.Counter(r.get('status') for r in shared.values()))))
    kinds = collections.Counter()
    for r in shared.values():
        for n in r.get('near', []):
            kinds[(n['kind'], n['exact'])] += 1
    print('surfaces of the two solids within 1e-6 of their size of each other, by kind and (1 the same surface exactly, 0 not, -1 not told):')
    for k, v in sorted(kinds.items()):
        print('   %-9s exact %2d: %d' % (k[0], k[1], v))
    # the pairs of solids with a surface that is all but shared
    apart = {key: [n for n in r.get('near', []) if n['exact'] != 1] for key, r in shared.items()}
    apart = {key: v for key, v in apart.items() if v}
    st = collections.Counter()
    st_all = collections.Counter()
    near3 = collections.Counter()
    for key, rs in ops.items():
        for r in rs:
            st_all[r['status']] += 1
            if key in apart:
                st[r['status']] += 1
            if r.get('triple_near'):
                near3[r['status']] += 1
    print('operations: %s' % dict(st_all))
    print('pairs of solids with at least one surface all but shared and not one: %d; their operations: %s' % (len(apart), dict(st)))
    print('operations refused at three patches two of which are all but one surface (triple_near): %s' % dict(near3))
    by = collections.Counter()
    for key, v in sorted(apart.items()):
        ks = collections.Counter(n['kind'] for n in v)
        sts = [r['status'] for r in sorted(ops.get(key, []), key=lambda r: r['op'])]
        why = ''
        for r in ops.get(key, []):
            if r['status'] != 'solved':
                why = (r.get('why') or r['status'])[-90:]
                t3 = r.get('triple_near')
                if t3:
                    why += ' | triple_near %s' % t3
                break
        worst = max(n['dev'] for n in v) / shared[key]['size']
        print('  %s %d-%d  %s  worst %.1e of the size  via %s/%s  %s  %s' % (key[0].split('/')[2], key[1], key[2], dict(ks), worst, shared[key].get('via0'), shared[key].get('via1'), sts, why))
        for s in sts:
            by[(tuple(sorted(ks)), s)] += 1
    print('by the kinds of the surfaces apart and the status of the operation: %s' % dict(by))


def diff(a):
    def load(name):
        return {(r['file'], r['k'], r['k2'], r['op']): r for r in map(json.loads, open(name, encoding='utf-8'))}
    old, new = load(a.before), load(a.after)
    assert set(old) == set(new), 'not the same operations'
    count = collections.Counter((old[k]['status'], new[k]['status']) for k in old)
    print('operations %d; before %s; after %s' % (len(old), dict(collections.Counter(r['status'] for r in old.values())), dict(collections.Counter(r['status'] for r in new.values()))))
    print('before -> after: %s' % dict(count))
    vol = lambda r, w: (r.get(w) or {}).get('volume')
    # the solids themselves: read both times? how far did their volumes move?
    moved, lost_solid, taken = [], 0, collections.Counter()
    for k in sorted(old):
        if k[3] != 0:
            continue
        o, n = old[k], new[k]
        taken[n.get('shared_taken', 0) > 0] += 1
        for w in ('solid', 'solid2'):
            vo, vn = vol(o, w), vol(n, w)
            if vo is not None and vn is None:
                lost_solid += 1
            if vo and vn is not None:
                moved.append((abs(vn - vo) / abs(vo), k, w, n.get('shared_taken', 0)))
    moved.sort(reverse=True)
    print('pairs of solids %d: with a surface taken from the list %d; solids read before and not after: %d' % (sum(taken.values()), taken[True], lost_solid))
    print('the volume of a solid, after against before (relative): the same to the last digit in %d of %d; largest %s' % (sum(1 for m in moved if m[0] == 0), len(moved), ['%.2e' % m[0] for m in moved[:5]]))
    for m in moved[:5]:
        if m[0] > 0:
            print('    %.2e  %s %d-%d %s (taken %d)' % (m[0], m[1][0].split('/')[2], m[1][1], m[1][2], m[2], m[3]))
    both = [k for k in old if old[k]['status'] == 'solved' and new[k]['status'] == 'solved']
    dv = sorted(((abs(vol(new[k], 'result') - vol(old[k], 'result')) / max(vol(old[k], 'solid'), vol(old[k], 'solid2')), k) for k in both), reverse=True)
    print('solved both times %d: the volume of the result the same to the last digit in %d; largest difference (relative to the larger solid) %s' % (len(both), sum(1 for d in dv if d[0] == 0), ['%.2e' % d[0] for d in dv[:3]]))
    for st, title in ((('refused', 'solved'), 'newly solved'), (('timeout', 'solved'), 'solved, timed out before'), (('solved', 'refused'), 'LOST (refused now)'), (('solved', 'timeout'), 'LOST (time now)'), (('solved', 'crash'), 'LOST (crash)'), (('refused', 'timeout'), 'refused before, time now'), (('refused', 'crash'), 'CRASH')):
        ks = sorted(k for k in old if (old[k]['status'], new[k]['status']) == st)
        if not ks:
            continue
        print('%s: %d' % (title, len(ks)))
        for k in ks:
            n, o = new[k], old[k]
            print('    %s %d-%d op %d  via %s/%s taken %s  %.1f s (before %.1f s)  %s' % (k[0].split('/')[2], k[1], k[2], k[3], n.get('via0'), n.get('via1'), n.get('shared_taken'), n.get('seconds') or n.get('wall') or 0, o.get('seconds') or o.get('wall') or 0, (n.get('why') or o.get('why') or '')[:150] if st[1] != 'solved' else 'volume %.6g' % vol(n, 'result')))
    # the identities of the pairs with a newly solved operation
    pairs = sorted({k[:3] for k in old if old[k]['status'] != 'solved' and new[k]['status'] == 'solved'})
    print('pairs of solids with a newly solved operation: %d' % len(pairs))
    worst = 0
    for p in pairs:
        r = [new[p + (op,)] for op in range(3)]
        if not all(x['status'] == 'solved' for x in r):
            print('    %s %d-%d: not all three solved (%s)' % (p[0].split('/')[2], p[1], p[2], [x['status'] for x in r]))
            continue
        va, vb = vol(r[0], 'solid'), vol(r[0], 'solid2')
        u, i, d = (vol(x, 'result') for x in r)
        e1, e2 = abs(u + i - va - vb) / max(va, vb), abs(d + i - va) / max(va, vb)
        worst = max(worst, e1, e2)
        print('    %s %d-%d: |A| %.9g |B| %.9g  union %.9g common %.9g difference %.9g  identities %.1e %.1e  contact %s' % (p[0].split('/')[2], p[1], p[2], va, vb, u, i, d, e1, e2, r[0].get('contact')))
    print('the identities of the newly solved, worst: %.2e' % worst)
    still = collections.Counter((new[k].get('why') or new[k]['status'])[:140] for k in old if new[k]['status'] != 'solved')
    print('not solved after, by reason:')
    for w, c in still.most_common():
        print('  %4d  %s' % (c, w))


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run'); r.add_argument('pairs'); r.add_argument('out'); r.add_argument('--exe', default='build/tb_bool_step.exe'); r.add_argument('--data', default='../corpus-data'); r.add_argument('--jobs', type=int, default=1); r.add_argument('--timeout', type=float, default=300)
    t = sub.add_parser('table'); t.add_argument('shared'); t.add_argument('pairs')
    d = sub.add_parser('diff'); d.add_argument('before'); d.add_argument('after')
    a = p.parse_args()
    {'run': run, 'table': table, 'diff': diff}[a.cmd](a)


if __name__ == '__main__':
    main()
