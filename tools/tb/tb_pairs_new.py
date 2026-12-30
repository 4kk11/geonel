#!/usr/bin/env python3
"""The list of the pairs of solids of one file, made again, and the operations that an earlier record does not have.

  tb_pairs_new.py list <tb_corpus.jsonl>[,<more>...] <kernel.jsonl> <earlier pairs.jsonl> <jobs.json> [--exe build/tb_bool_step.exe] [--data ../corpus-data]
        the solids that were read as B-reps of trimmed faces: `read` in one of the lists of tools/tb/tb_bool_corpus.py
        (one line per solid: file, k, read.status), or a `tbread` step with the status `read` in the engine's records
        (kernel.jsonl of tools/corpus/realcorpus_run.py). Every two of them in one file whose boxes meet or touch (the same
        rule as tb_bool_corpus.py --mode pairs, without a cap). Written to <jobs.json>: the pairs that the earlier
        record does not have. Printed: the numbers, and the pairs of the earlier record that the new list does not have.
  tb_pairs_new.py run <jobs.json> <out.jsonl> [--exe ...] [--data ...] [--jobs 3] [--timeout 90]
        the three operations of every pair of <jobs.json> (the same process per operation as tb_bool_corpus.py).
        A run that is interrupted goes on where it stopped.

The files are only read; nothing in them is run.
"""
import argparse, collections, glob, json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tb_bool_corpus


def make_list(a):
    read, source = set(), {}
    for name in a.tb.split(','):
        for line in open(name, encoding='utf-8'):
            r = json.loads(line)
            if r['read'].get('status') == 'read':
                read.add((r['file'], r['k']))
                source.setdefault((r['file'], r['k']), os.path.basename(name))
    paths = {}  # abc/00000000_xxx_step_000 -> abc/files/00000000/00000000_xxx_step_000.step
    for key in read:
        paths[tb_bool_corpus.kernel_key(key[0])] = key[0]
    added = []
    for line in open(a.kernel, encoding='utf-8'):
        r = json.loads(line)
        if r.get('step') == 'tbread' and r.get('status') == 'read':
            f = paths.get(r['file'])
            if f is None:
                top, base = r['file'].split('/')
                hits = glob.glob(os.path.join(a.data, top, 'files', base[:8], base + '.*'))
                if len(hits) != 1:
                    print('no file for %s' % r['file'])
                    continue
                f = os.path.relpath(hits[0], a.data).replace('\\', '/')
                paths[r['file']] = f
            if (f, r['k']) not in read:
                read.add((f, r['k']))
                source[(f, r['k'])] = 'kernel'
                added.append((f, r['k']))
    earlier = set()
    for line in open(a.earlier, encoding='utf-8'):
        r = json.loads(line)
        earlier.add((r['file'], r['k'], r['k2']))
    files = collections.defaultdict(list)
    for f, k in sorted(read):
        files[f].append(k)
    pairs, noboxes = [], []
    for f, ks in sorted(files.items()):
        if len(ks) < 2:
            continue
        try:
            out = subprocess.run([os.path.abspath(a.exe), 'boxes', os.path.join(a.data, f)], capture_output=True, timeout=120).stdout
            boxes = json.loads(out.decode('utf-8', 'replace'))['boxes']
        except Exception:
            noboxes.append(f)
            continue
        for i in range(len(ks)):
            for j in range(i + 1, len(ks)):
                b1, b2 = boxes[ks[i]], boxes[ks[j]]
                if not b1 or not b2:
                    continue
                pad = 1e-6 * max(max(b1[3 + c] - b1[c], b2[3 + c] - b2[c]) for c in range(3))
                if any(b1[c] > b2[3 + c] + pad or b2[c] > b1[3 + c] + pad for c in range(3)):
                    continue
                pairs.append((f, ks[i], ks[j]))
    new = [p for p in pairs if p not in earlier]
    gone = sorted(earlier - set(pairs))
    print('solids read: %d (from the engine\'s records and in no list: %d)' % (len(read), len(added)))
    for f, k in added:
        print('  only in the engine\'s records: %s %d (solids of the file that are read: %d)' % (f, k, len(files[f])))
    print('files without boxes: %d %s' % (len(noboxes), noboxes))
    print('pairs: %d (earlier record: %d; in both: %d; new: %d; only in the earlier record: %d)' % (len(pairs), len(earlier), len(set(pairs) & earlier), len(new), len(gone)))
    for p in gone:
        print('  only in the earlier record: %s %d-%d' % p)
    for p in new:
        print('  new: %s %d-%d (%s, %s)' % (p + (source[(p[0], p[1])], source[(p[0], p[2])])))
    json.dump([{'file': p[0], 'k': p[1], 'k2': p[2]} for p in new], open(a.jobs_file, 'w', encoding='utf-8'), indent=0)


def run(a):
    done = set()
    if os.path.exists(a.out):
        for line in open(a.out, encoding='utf-8'):
            r = json.loads(line)
            done.add((r['file'], r['k'], r['k2'], r['op']))
    jobs = []
    for p in json.load(open(a.jobs_file, encoding='utf-8')):
        for op in (0, 1, 2):
            if (p['file'], p['k'], p['k2'], op) not in done:
                jobs.append({'file': p['file'], 'k': p['k'], 'k2': p['k2'], 'op': op, 'mode': 'pair'})
    print('%d operations to run (%d done before)' % (len(jobs), len(done)), flush=True)
    with open(a.out, 'a', encoding='utf-8', newline='\n') as out, ThreadPoolExecutor(a.jobs) as pool:
        for rec in pool.map(lambda j: tb_bool_corpus.run_one(a.exe, a.data, j, a.timeout), jobs):
            out.write(json.dumps(rec) + '\n')
            out.flush()
    print('done', flush=True)


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    l = sub.add_parser('list'); l.add_argument('tb'); l.add_argument('kernel'); l.add_argument('earlier'); l.add_argument('jobs_file')
    r = sub.add_parser('run'); r.add_argument('jobs_file'); r.add_argument('out'); r.add_argument('--jobs', type=int, default=3); r.add_argument('--timeout', type=float, default=90)
    for p in (l, r):
        p.add_argument('--exe', default='build/tb_bool_step.exe'); p.add_argument('--data', default='../corpus-data')
    a = ap.parse_args()
    {'list': make_list, 'run': run}[a.cmd](a)


if __name__ == '__main__':
    main()
