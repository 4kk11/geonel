#!/usr/bin/env python3
"""The Boolean of B-reps of trimmed faces (tb_boolean.hpp) on the real-part corpus: every solid that tb_step read,
with a box, three operations (union, intersection, difference), each in a process of its own (tools/tb/tb_bool_step.cpp).

  tb_bool_corpus.py run <tb_corpus.jsonl>[,<more.jsonl>...] <kernel.jsonl> <out.jsonl> [--exe build/tb_bool_step.exe]
                        [--data ../corpus-data] [--jobs 4] [--timeout 90] [--mode box|pairs|moved] [--cap 4] [--every 1]
                        [--boxes <earlier out.jsonl>]
  tb_bool_corpus.py replay <earlier out.jsonl> <out.jsonl> [--exe ...] [--data ...] [--jobs 4] [--timeout 90]
                        the same operations again (the same solids, the same boxes, the same pairs), for `compare`
  tb_bool_corpus.py summary <out.jsonl>
  tb_bool_corpus.py compare <old.jsonl> <new.jsonl>      what was solved before: still solved, with the same volume?

Several lists of solids: a solid counts as read when one of them read it.
--boxes: an earlier run of this tool; where the engine's records have no box for a solid and that run was given one,
the same box is given again (so that the two runs can be compared).
--mode pairs: two solids of one file whose boxes meet or touch (the tool's `boxes`), at most --cap pairs per file.
--mode moved: every --every-th solid and a moved copy of itself (variant 0: moved; variant 1: moved and turned).

tb_corpus.jsonl: the records of the measurement of reading (one line per solid: file, k, read.status).
kernel.jsonl: the records of the engine's own measurement (samples/realcorpus_v1_records/kernel.jsonl): where it has a
`bool` record for the same solid, the box is taken from it (the same box: the volumes can be compared), otherwise the
tool makes the box from the solid's own points in the same way.
The files are only read; nothing in them is run. A run that is interrupted goes on where it stopped.
"""
import argparse, collections, json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor


def kernel_key(path):
    # abc/files/00000000/00000000_xxx_step_000.step -> abc/00000000_xxx_step_000
    parts = path.replace('\\', '/').split('/')
    return parts[0] + '/' + os.path.splitext(parts[-1])[0]


def run_one(exe, data, job, timeout):
    args = [os.path.abspath(exe), os.path.join(data, job['file']), str(job['k']), str(job['op'])]
    if job.get('box'):
        args += ['%.17g' % x for x in job['box']]
    rec = {'file': job['file'], 'k': job['k'], 'op': job['op']}
    if job.get('mode') == 'pair':
        args = [os.path.abspath(exe), 'pair', os.path.join(data, job['file']), str(job['k']), str(job['k2']), str(job['op'])]
        rec['k2'] = job['k2']
    if job.get('mode') == 'moved':
        args = [os.path.abspath(exe), 'moved', os.path.join(data, job['file']), str(job['k']), str(job['op']), str(job['variant'])]
        rec['variant'] = job['variant']
    t0 = time.time()
    try:
        p = subprocess.run(args, capture_output=True, timeout=timeout)
        text = p.stdout.decode('utf-8', 'replace').strip()
        try:
            rec.update(json.loads(text))
        except ValueError:
            rec.update({'status': 'crash', 'returncode': p.returncode, 'partial': text[:600]})
    except subprocess.TimeoutExpired as e:
        rec.update({'status': 'timeout', 'partial': (e.stdout or b'').decode('utf-8', 'replace')[:600]})
    rec['wall'] = round(time.time() - t0, 3)
    if job.get('kernel'):
        rec['kernel'] = job['kernel']
    return rec


def run(a):
    kernel = {}
    for line in open(a.kernel, encoding='utf-8'):
        r = json.loads(line)
        if r.get('step') == 'bool':
            kernel[(r['file'], r['k'], r['arg'])] = r
    earlier = {}
    if a.boxes:
        for line in open(a.boxes, encoding='utf-8'):
            r = json.loads(line)
            if r.get('box_given') and r.get('box'):
                earlier[(r['file'], r['k'])] = r['box']
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding='utf-8'):
            r = json.loads(line)
            done.add((r['file'], r['k'], r['op'], r.get('k2', -1), r.get('variant', -1)))
    jobs = []
    read = {}
    for name in a.tb.split(','):
        for line in open(name, encoding='utf-8'):
            r = json.loads(line)
            if r['read'].get('status') == 'read':
                read[(r['file'], r['k'])] = r
    if a.mode == 'pairs':
        files = collections.defaultdict(list)
        for f, k in sorted(read):
            files[f].append(k)
        for f, ks in sorted(files.items()):
            if len(ks) < 2:
                continue
            try:
                out = subprocess.run([os.path.abspath(a.exe), 'boxes', os.path.join(a.data, f)], capture_output=True, timeout=120).stdout
                boxes = json.loads(out.decode('utf-8', 'replace'))['boxes']
            except Exception:
                continue
            n = 0
            for i in range(len(ks)):
                for j in range(i + 1, len(ks)):
                    b1, b2 = boxes[ks[i]], boxes[ks[j]]
                    if not b1 or not b2 or n >= a.cap:
                        continue
                    pad = 1e-6 * max(max(b1[3 + c] - b1[c], b2[3 + c] - b2[c]) for c in range(3))
                    if any(b1[c] > b2[3 + c] + pad or b2[c] > b1[3 + c] + pad for c in range(3)):
                        continue
                    n += 1
                    for op in (0, 1, 2):
                        if (f, ks[i], op, ks[j], -1) not in done:
                            jobs.append({'file': f, 'k': ks[i], 'k2': ks[j], 'op': op, 'mode': 'pair'})
    if a.mode == 'moved':
        for n, (f, k) in enumerate(sorted(read)):
            if n % a.every:
                continue
            for variant in (0, 1):
                for op in (0, 1, 2):
                    if (f, k, op, -1, variant) not in done:
                        jobs.append({'file': f, 'k': k, 'op': op, 'variant': variant, 'mode': 'moved'})
    for key in (sorted(read) if a.mode == 'box' else []):
        r = read[key]
        for op in (0, 1, 2):
            if (r['file'], r['k'], op, -1, -1) in done:
                continue
            job = {'file': r['file'], 'k': r['k'], 'op': op}
            kr = kernel.get((kernel_key(r['file']), r['k'], op))
            if kr:
                job['kernel'] = {'status': kr.get('status'), 'volume': (kr.get('result') or {}).get('volume'), 'volume_solid': kr.get('volume_solid'), 'volume_box': kr.get('volume_box'), 'seconds': kr.get('seconds')}
                if kr.get('box'):
                    job['box'] = kr['box']
            else:  # (the same box for the three operations of a solid, when the engine has it for one of them)
                for o2 in (0, 1, 2):
                    k2 = kernel.get((kernel_key(r['file']), r['k'], o2))
                    if k2 and k2.get('box'):
                        job['box'] = k2['box']
                        break
                if not job.get('box') and (r['file'], r['k']) in earlier:
                    job['box'] = earlier[(r['file'], r['k'])]
            jobs.append(job)
    print('%d operations to run (%d done before)' % (len(jobs), len(done)), flush=True)
    n = 0
    with open(a.out, 'a', encoding='utf-8', newline='\n') as out, ThreadPoolExecutor(a.jobs) as pool:
        for rec in pool.map(lambda j: run_one(a.exe, a.data, j, a.timeout), jobs):
            out.write(json.dumps(rec) + '\n')
            out.flush()
            n += 1
            if n % 100 == 0:
                print(n, flush=True)
    print('done', flush=True)


def replay(a):
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding='utf-8'):
            r = json.loads(line)
            done.add((r['file'], r['k'], r['op'], r.get('k2', -1), r.get('variant', -1)))
    jobs = []
    for line in open(a.earlier, encoding='utf-8'):
        r = json.loads(line)
        if (r['file'], r['k'], r['op'], r.get('k2', -1), r.get('variant', -1)) in done:
            continue
        job = {'file': r['file'], 'k': r['k'], 'op': r['op']}
        if 'k2' in r:
            job.update({'k2': r['k2'], 'mode': 'pair'})
        elif 'variant' in r:
            job.update({'variant': r['variant'], 'mode': 'moved'})
        else:
            # (the box of the earlier record, whether it was given then or made by the tool: the tool of today may make
            #  another one - the points of the edges it measures have changed since - and the volumes could not be compared)
            box = r.get('box')
            if box is None and r.get('partial'):  # (a run that was stopped by the clock: the box is in what it had written)
                m = re.search(r'"box": \[([^\]]*)\], "box_given": (true|false)', r['partial'])
                if m:
                    box = [float(x) for x in m.group(1).split(',')]
            if box:
                job['box'] = box
        if r.get('kernel'):
            job['kernel'] = r['kernel']
        jobs.append(job)
    print('%d operations to run (%d done before)' % (len(jobs), len(done)), flush=True)
    n = 0
    with open(a.out, 'a', encoding='utf-8', newline='\n') as out, ThreadPoolExecutor(a.jobs) as pool:
        for rec in pool.map(lambda j: run_one(a.exe, a.data, j, a.timeout), jobs):
            out.write(json.dumps(rec) + '\n')
            out.flush()
            n += 1
            if n % 100 == 0:
                print(n, flush=True)
    print('done', flush=True)


def summary(a):
    recs = [json.loads(line) for line in open(a.out, encoding='utf-8')]
    by = collections.defaultdict(dict)
    for r in recs:
        by[(r['file'], r['k'], r.get('k2', -1), r.get('variant', -1))][r['op']] = r
        if 'solid2' in r and 'volume_box' not in r:
            r['volume_box'] = r['solid2']['volume']  # (the second solid of a pair, or the moved copy)
    via = collections.Counter((r.get('via') or r.get('via0'), r['status']) for r in recs)
    print('by the way the solid was read: %s' % dict(via))
    if any('variant' in r for r in recs):
        print('by variant: %s' % dict(collections.Counter((r['variant'], r['status']) for r in recs)))
    st = collections.Counter(r['status'] for r in recs)
    print('operations %d, solids %d: %s' % (len(recs), len(by), dict(st)))
    for op in (0, 1, 2):
        print('  operation %d: %s' % (op, dict(collections.Counter(r['status'] for r in recs if r['op'] == op))))
    why = collections.Counter()
    for r in recs:
        if r['status'] in ('refused', 'error', 'box refused', 'not read', 'copy not read', 'crash'):
            w = r.get('why', '')
            # (the reasons by their first two parts)
            why[(r['status'], ': '.join(w.split(': ')[:4])[:230])] += 1
    print('refused, by reason:')
    for k, v in why.most_common():
        print('  %4d  [%s] %s' % (v, k[0], k[1]))
    secs = sorted(r['seconds'] for r in recs if r['status'] == 'solved')
    if secs:
        q = lambda p: secs[min(len(secs) - 1, int(p * len(secs)))]
        print('seconds of the solved operations (the Boolean alone): median %.3f, 90%% %.3f, 99%% %.3f, max %.3f; sum %.1f' % (q(0.5), q(0.9), q(0.99), secs[-1], sum(secs)))
    all3 = 0
    worst1 = worst2 = 0.0
    bad = []
    for key, ops in by.items():
        if len(ops) == 3 and all(ops[o]['status'] == 'solved' for o in (0, 1, 2)):
            all3 += 1
            va, vb = ops[0]['solid']['volume'], ops[0]['volume_box']
            u, n, d = (ops[o]['result']['volume'] for o in (0, 1, 2))
            scale = max(va, vb)
            e1, e2 = abs(u + n - va - vb) / scale, abs(d + n - va) / scale
            worst1, worst2 = max(worst1, e1), max(worst2, e2)
            if max(e1, e2) > 1e-9:
                bad.append((max(e1, e2), key))
    empties = collections.Counter((r['op'], 'empty' if r['result']['faces'] == 0 else 'not empty') for r in recs if r['status'] == 'solved')
    print('results, empty or not, by operation: %s' % dict(sorted(empties.items())))
    print('solids with all three operations solved: %d; the identities, worst (relative to the larger of the two volumes): |A u B| + |A n B| - |A| - |B|: %.2e, |A - B| + |A n B| - |A|: %.2e' % (all3, worst1, worst2))
    for e, key in sorted(bad, reverse=True)[:20]:
        print('    identity off by %.2e: %s solid %d (%d, %d)' % (e, key[0], key[1], key[2], key[3]))
    spread = max((r['result'].get('volume_spread', 0) / max(r['solid']['volume'], r['volume_box']) for r in recs if r['status'] == 'solved'), default=0)
    print('the three ways of the volume of a result, worst spread (relative): %.2e' % spread)
    # against the engine's own records
    both = 0
    diffs = []
    one = collections.Counter()
    for r in recs:
        k = r.get('kernel')
        if not k:
            continue
        ks = k.get('status') == 'solved' and k.get('volume') is not None
        ts = r['status'] == 'solved'
        one[('engine solved' if ks else 'engine not', 'here solved' if ts else 'here ' + r['status'])] += 1
        if ks and ts:
            both += 1
            scale = max(r['solid']['volume'], r['volume_box'])
            if k.get('volume_solid') is None:
                continue
            diffs.append((abs(r['result']['volume'] - k['volume']) / scale, r['file'], r['k'], r['op'], r['result']['volume'], k['volume'], abs(r['solid']['volume'] - k['volume_solid']) / scale))
    print('against the records of the engine (boolean(), the same box): %s' % dict(one))
    if diffs:
        diffs.sort(reverse=True)
        ds = sorted(d[0] for d in diffs)
        cnt = lambda t: sum(1 for d in ds if d > t)
        print('  solved by both: %d; relative difference of the volumes: median %.2e, 90%% %.2e, max %.2e; above 1e-9: %d, above 1e-6: %d' % (both, ds[len(ds) // 2], ds[int(0.9 * len(ds))], ds[-1], cnt(1e-9), cnt(1e-6)))
        for d in diffs[:15]:
            print('    %.2e  %s solid %d op %d: here %.12g, the engine %.12g (the solids themselves differ by %.2e)' % (d[0], d[1], d[2], d[3], d[4], d[5], d[6]))
        # (the engine reads a file by healing it within a tolerance: its solid is not the file's to the last digit.
        #  Where the two solids have the same volume, the results should too - unless the engine's solid was moved)
        for lo, hi in ((0, 1e-9), (1e-9, 1e-6), (1e-6, 1e-4), (1e-4, 1e9)):
            g = [d for d in diffs if lo <= d[6] < hi]
            if g:
                print('  the solids themselves differ by [%g, %g): %d operations; the results differ by at most %.2e (median %.2e), above 1e-9: %d' % (lo, hi, len(g), max(d[0] for d in g), sorted(d[0] for d in g)[len(g) // 2], sum(1 for d in g if d[0] > 1e-9)))
        for d in diffs:
            if d[6] < 1e-9 and d[0] > 1e-9:
                print('    the same volume of the solid (%.1e), another result (%.2e): %s solid %d op %d: here %.12g, the engine %.12g' % (d[6], d[0], d[1], d[2], d[3], d[4], d[5]))
    # against six cuts by planes (tbCut), for the intersections
    cut = [(abs(r['result']['volume'] - r['cuts']['volume']) / max(r['solid']['volume'], r['volume_box']), r['file'], r['k']) for r in recs if r['status'] == 'solved' and 'volume' in r.get('cuts', {})]
    cref = collections.Counter(': '.join(r['cuts']['refused'].split(': ')[:4])[:160] for r in recs if r['status'] == 'solved' and 'refused' in r.get('cuts', {}))
    if cut or cref:
        cut.sort(reverse=True)
        print('the intersections against six cuts by planes (tbCut): %d compared, the worst difference %.2e (relative), above 1e-9: %d; the cuts refused %d' % (len(cut), cut[0][0] if cut else 0, sum(1 for c in cut if c[0] > 1e-9), sum(cref.values())))
        for c in cut[:10]:
            if c[0] > 1e-9:
                print('    %.2e  %s solid %d' % c)
        for k, v in cref.most_common(6):
            print('    cuts refused %4d  %s' % (v, k))


def compare(a):
    key = lambda r: (r['file'], r['k'], r['op'], r.get('k2', -1))  # (k2: the other solid of a pair of one file)
    old = {key(json.loads(line)): json.loads(line) for line in open(a.old, encoding='utf-8')}
    new = {key(json.loads(line)): json.loads(line) for line in open(a.new, encoding='utf-8')}
    lost, worst, moved, gained, missing = [], 0.0, [], collections.Counter(), 0
    for k, o in old.items():
        n = new.get(k)
        if n is None:
            missing += 1
            continue
        if o['status'] == 'solved':
            if n['status'] != 'solved':
                lost.append((k, n['status'], n.get('why', '')[:200]))
                continue
            scale = max(o['solid']['volume'], o['volume_box'] if 'volume_box' in o else o['solid2']['volume'])
            d = abs(o['result']['volume'] - n['result']['volume']) / scale
            worst = max(worst, d)
            if d > 1e-9:
                moved.append((d, k, o['result']['volume'], n['result']['volume']))
        elif n['status'] == 'solved':
            gained[': '.join(o.get('why', o['status']).split(': ')[:3])[:150]] += 1
    solved_old = sum(1 for o in old.values() if o['status'] == 'solved')
    print('before: %d operations, %d solved. Of those: %d not in the new run, %d lost, the volumes differ by at most %.2e (relative), above 1e-9: %d' % (len(old), solved_old, missing, len(lost), worst, len(moved)))
    for x in lost[:40]:
        print('    lost: %s solid %d op %d: now %s %s' % (x[0][0], x[0][1], x[0][2], x[1], x[2]))
    for x in sorted(moved, reverse=True)[:20]:
        print('    another volume (%.2e): %s solid %d op %d: before %.12g, now %.12g' % (x[0], x[1][0], x[1][1], x[1][2], x[2], x[3]))
    print('not solved before, solved now: %d' % sum(gained.values()))
    for k, v in gained.most_common():
        print('  %4d  %s' % (v, k))
    print('solids of the new run that the old one did not have: %d operations, %s' % (sum(1 for k in new if k not in old), dict(collections.Counter(n['status'] for k, n in new.items() if k not in old))))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run')
    r.add_argument('tb'); r.add_argument('kernel'); r.add_argument('out')
    r.add_argument('--exe', default='build/tb_bool_step.exe'); r.add_argument('--data', default='../corpus-data')
    r.add_argument('--jobs', type=int, default=4); r.add_argument('--timeout', type=float, default=90)
    r.add_argument('--mode', default='box', choices=['box', 'pairs', 'moved']); r.add_argument('--cap', type=int, default=4); r.add_argument('--every', type=int, default=1); r.add_argument('--boxes', default='')
    y = sub.add_parser('replay')
    y.add_argument('earlier'); y.add_argument('out')
    y.add_argument('--exe', default='build/tb_bool_step.exe'); y.add_argument('--data', default='../corpus-data')
    y.add_argument('--jobs', type=int, default=4); y.add_argument('--timeout', type=float, default=90)
    s = sub.add_parser('summary')
    s.add_argument('out')
    c = sub.add_parser('compare')
    c.add_argument('old'); c.add_argument('new')
    a = ap.parse_args()
    run(a) if a.cmd == 'run' else replay(a) if a.cmd == 'replay' else summary(a) if a.cmd == 'summary' else compare(a)
