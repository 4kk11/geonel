#!/usr/bin/env python3
"""fb_chain.py — runs tools/fb/fb_chain.cpp over many seeds, one process per seed (a crash or a run that does not end is caught),
and counts: per operation ok / refused (by kind) / wrong / none, crashes and timeouts, times, and which operation is refused
most after which.

  python3 tools/fb/fb_chain.py run  --bin build/chain/fb_chain_gcc --seeds 1-200 --out build/chain/gcc [--jobs 3] [--timeout 300] [--env K=V]
  python3 tools/fb/fb_chain.py sum  build/chain/gcc                     tables (markdown) of one run
  python3 tools/fb/fb_chain.py diff build/chain/gcc build/chain/clang   steps whose answer differs (time not counted)
  python3 tools/fb/fb_chain.py compare old=build/chain/a new=build/chain/b   per operation: ok / refused / wrong and times, side by side
"""
import argparse, collections, concurrent.futures as cf, os, re, signal, statistics, subprocess, sys


def seeds(text):
    out = []
    for part in text.split(','):
        a, _, b = part.partition('-')
        out += list(range(int(a), int(b or a) + 1))
    return out


def run_one(binary, seed, out, timeout, env, extra):
    path = os.path.join(out, f'{seed}.txt')
    e = dict(os.environ); e.update(env)
    with open(path, 'w') as f:
        try:
            p = subprocess.run([binary, str(seed)] + extra, stdout=f, stderr=subprocess.STDOUT, timeout=timeout, env=e)
            code = p.returncode
        except subprocess.TimeoutExpired:
            code = 'timeout'
    with open(path, 'a') as f:
        f.write(f'exit {code}\n')
    return seed, code


def cmd_run(a):
    os.makedirs(a.out, exist_ok=True)
    env = dict(kv.split('=', 1) for kv in a.env)
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        fs = [ex.submit(run_one, a.bin, s, a.out, a.timeout, env, a.extra) for s in seeds(a.seeds)]
        bad = 0
        for fut in cf.as_completed(fs):
            s, code = fut.result()
            if code not in (0, 1):
                bad += 1
                print(f'seed {s}: exit {code}', flush=True)
    print(f'done, {bad} crashed or timed out')


LINE = re.compile(r'^(\d+) (\w+) \| (.*?) \| (ok|refused|wrong|empty|none)(?: \| (.*?))?(?: # ([\d.]+) ms)?$')


def parse(path):
    steps, end = [], None
    for raw in open(path, errors='replace'):
        raw = raw.rstrip('\n')
        m = LINE.match(raw)
        if m:
            i, op, args, res, rest, ms = m.groups()
            vol = faces = None
            why = rest or ''
            if res == 'ok' and rest:
                mm = re.match(r'v (\S+) f (\d+)', rest)
                if mm:
                    vol, faces = mm.group(1), int(mm.group(2)); why = ''
            steps.append(dict(i=int(i), op=op, args=args, res=res, why=why, ms=float(ms or 0), vol=vol, faces=faces))
        elif raw.startswith('exit '):
            end = raw[5:]
    return steps, end


def load(d):
    runs = {}
    for name in os.listdir(d):
        if name.endswith('.txt'):
            runs[int(name[:-4])] = parse(os.path.join(d, name))
    return runs


def kind_of(why):
    return why.split(':', 1)[0].strip()


def cmd_sum(a):
    runs = load(a.dir)
    per = collections.defaultdict(collections.Counter)
    times = collections.defaultdict(list)
    kinds = collections.defaultdict(collections.Counter)
    after = collections.defaultdict(collections.Counter)  # (previous op that was ok) -> next op: tries, refused
    wrongs, ends = [], collections.Counter()
    wkinds = collections.defaultdict(collections.Counter)
    for seed, (steps, end) in sorted(runs.items()):
        ends[end if end in ('0', '1') else ('crash ' + str(end) if end != 'timeout' else 'timeout')] += 1
        if end not in ('0', '1'):
            last = steps[-1] if steps else None
            wrongs.append((seed, 'exit ' + str(end), (last['op'] + ' ' + last['args']) if last else 'start', 'the next step after this one'))
        prev = 'start'
        for s in steps:
            per[s['op']][s['res']] += 1
            if s['res'] in ('ok', 'refused', 'wrong'):
                times[s['op']].append(s['ms'])
            if s['res'] == 'refused':
                kinds[s['op']][kind_of(s['why'])] += 1
            if s['res'] == 'wrong':
                wkinds[s['op']][kind_of(s['why']).split(' ')[0]] += 1
                wrongs.append((seed, s['i'], s['op'] + ' ' + s['args'], s['why']))
            if s['op'] != 'start' and s['res'] != 'none':
                after[(prev, s['op'])]['tries'] += 1
                if s['res'] == 'refused':
                    after[(prev, s['op'])]['refused'] += 1
            if s['res'] == 'ok':
                prev = s['op']
    print(f'## {a.dir}: {len(runs)} chains, ends {dict(ends)}\n')
    print('| op | ok | refused | wrong | empty | none (nothing to do) | median ms | 95% ms | max ms | total s |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    order = sorted(per, key=lambda o: -sum(times[o]))
    for op in order:
        c, t = per[op], sorted(times[op])
        q = lambda f: t[min(len(t) - 1, int(f * len(t)))] if t else 0
        print(f"| {op} | {c['ok']} | {c['refused']} | {c['wrong']} | {c['empty']} | {c['none']} | {statistics.median(t) if t else 0:.1f} | {q(0.95):.1f} | {max(t) if t else 0:.0f} | {sum(t) / 1000:.1f} |")
    print('\n### refusals by kind\n')
    print('| op | kinds |')
    print('|---|---|')
    for op in order:
        if kinds[op]:
            print(f"| {op} | {', '.join(f'{k} {n}' for k, n in kinds[op].most_common())} |")
    print('\n### wrong answers by kind (spur: a ring that goes along an edge and back, not at a tip; STEP: the round trip)\n')
    print('| op | kinds |')
    print('|---|---|')
    for op in order:
        if wkinds[op]:
            print(f"| {op} | {', '.join(f'{k} {n}' for k, n in wkinds[op].most_common())} |")
    print('\n### refused share of an operation by the operation that came before it (at least 8 tries)\n')
    ops = [o for o in order if o != 'start']
    print('| before \\ next | ' + ' | '.join(ops) + ' |')
    print('|---|' + '---|' * len(ops))
    for p in ['start'] + ops:
        cells = []
        for o in ops:
            c = after.get((p, o))
            cells.append(f"{100 * c['refused'] / c['tries']:.0f}% ({c['tries']})" if c and c['tries'] >= 8 else '')
        print(f'| {p} | ' + ' | '.join(cells) + ' |')
    print(f'\n### wrong, crashed, not ended ({len(wrongs)})\n')
    for w in wrongs:
        print(f'- seed {w[0]} step {w[1]}: {w[2]} — {w[3]}')


def stats(d):
    runs = load(d)
    per = collections.defaultdict(collections.Counter); times = collections.defaultdict(list); ends = collections.Counter()
    for seed, (steps, end) in runs.items():
        ends['timeout' if end == 'timeout' else ('ok' if end in ('0', '1') else 'crash')] += 1
        for s in steps:
            per[s['op']][s['res']] += 1
            if s['res'] in ('ok', 'refused', 'wrong'):
                times[s['op']].append(s['ms'])
    return per, times, ends, len(runs)


def cmd_compare(a):
    S = [(name, *stats(d)) for name, d in (x.split('=', 1) if '=' in x else (x, x) for x in a.dirs)]
    print('| | ' + ' | '.join(n for n, *_ in S) + ' |'); print('|---|' + '---|' * len(S))
    print('| chains (not ended / crashed) | ' + ' | '.join(f"{n} ({e['timeout']} / {e['crash']})" for _, _, _, e, n in S) + ' |')
    ops = sorted({o for _, p, *_ in S for o in p if o != 'start'}, key=lambda o: -sum(sum(t[o]) for _, _, t, *_ in S))
    print('\n| op | ' + ' | '.join(f'{n}: ok / refused / wrong' for n, *_ in S) + ' | ' + ' | '.join(f'{n}: median / 95% / max ms, total s' for n, *_ in S) + ' |')
    print('|---|' + '---|' * (2 * len(S)))
    for o in ops:
        c = [f"{p[o]['ok']} / {p[o]['refused']} / {p[o]['wrong']}" for _, p, *_ in S]
        tt = []
        for _, _, t, *_ in S:
            x = sorted(t[o]); q = lambda f: x[min(len(x) - 1, int(f * len(x)))] if x else 0
            tt.append(f"{statistics.median(x) if x else 0:.1f} / {q(0.95):.0f} / {max(x) if x else 0:.0f}, {sum(x) / 1000:.1f}")
        print(f'| {o} | ' + ' | '.join(c) + ' | ' + ' | '.join(tt) + ' |')


def cmd_diff(a):
    A, B = load(a.a), load(a.b)
    n = 0
    for seed in sorted(set(A) & set(B)):
        sa, sb = A[seed][0], B[seed][0]
        for x, y in zip(sa, sb):
            ka = (x['op'], x['args'], x['res'], x['vol'], x['faces'], kind_of(x['why']))
            kb = (y['op'], y['args'], y['res'], y['vol'], y['faces'], kind_of(y['why']))
            if ka != kb:
                n += 1
                print(f'seed {seed} step {x["i"]}:\n  {ka}\n  {kb}')
                break
        else:
            if len(sa) != len(sb) or A[seed][1] != B[seed][1]:
                n += 1
                print(f'seed {seed}: {len(sa)} / {len(sb)} steps, exit {A[seed][1]} / {B[seed][1]}')
    print(f'{n} of {len(set(A) & set(B))} chains differ')


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run'); r.add_argument('--bin', required=True); r.add_argument('--seeds', required=True); r.add_argument('--out', required=True)
    r.add_argument('--jobs', type=int, default=3); r.add_argument('--timeout', type=float, default=300); r.add_argument('--env', action='append', default=[]); r.add_argument('extra', nargs='*')
    s = sub.add_parser('sum'); s.add_argument('dir')
    d = sub.add_parser('diff'); d.add_argument('a'); d.add_argument('b')
    c = sub.add_parser('compare'); c.add_argument('dirs', nargs='+')
    a = ap.parse_args()
    {'run': cmd_run, 'sum': cmd_sum, 'diff': cmd_diff, 'compare': cmd_compare}[a.cmd](a)


if __name__ == '__main__':
    main()
