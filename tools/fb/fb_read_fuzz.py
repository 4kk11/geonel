#!/usr/bin/env python3
"""fb_read_fuzz.py - drives tools/fb/fb_read_fuzz.cpp: cases in chunks, each with a time limit and a limit of memory, so that a read that does
not end, a crash and all the memory are seen too. The case that killed a chunk is written out again (FUZZ_DUMP) and the chunk goes on after it.

  python3 tools/fb/fb_read_fuzz.py <program> <samples-dir> <seed> <count> [--chunk 200] [--limit 120] [--memory-gb 4] [--out dir] [--kind k]
Prints the BAD lines and a last line of totals; the whole output of the program goes to <out>/log.txt.
"""
import argparse, os, resource, subprocess, sys, time

def main():
    a = argparse.ArgumentParser()
    a.add_argument('program'); a.add_argument('samples'); a.add_argument('seed', type=int); a.add_argument('count', type=int)
    a.add_argument('--chunk', type=int, default=200); a.add_argument('--limit', type=float, default=120); a.add_argument('--memory-gb', type=float, default=4)
    a.add_argument('--out', default='fuzz_out'); a.add_argument('--kind', type=int, default=-1); a.add_argument('--first', type=int, default=0)
    o = a.parse_args(); os.makedirs(o.out, exist_ok=True); log = open(os.path.join(o.out, 'log.txt'), 'a')
    env = dict(os.environ, FUZZ_OUT=o.out)
    def limits():
        m = int(o.memory_gb * (1 << 30))
        if 'ASAN_OPTIONS' not in os.environ: resource.setrlimit(resource.RLIMIT_AS, (m, m))
    k = o.first; tot = dict(read=0, refused=0, bad=0, killed=0); slowest = (0.0, -1); t0 = time.time()
    while k < o.count:
        end = min(o.count, k + o.chunk); args = [o.program, o.samples, str(o.seed), str(end), str(k)] + ([str(o.kind)] if o.kind >= 0 else [])
        p = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, preexec_fn=limits, text=True, errors='replace')
        last = None; done = set(); start = time.time(); timed_out = False
        try: out, _ = p.communicate(timeout=o.limit * (end - k) / 10 + o.limit)
        except subprocess.TimeoutExpired: p.kill(); out, _ = p.communicate(); timed_out = True
        log.write(out); log.flush(); lines = out.splitlines()
        for ln in lines:
            w = ln.split()
            if not w: continue
            if w[0] == 'case': last = int(w[1])
            elif w[0] == 'done':
                done.add(int(w[1])); dt = float(w[2])
                if dt > slowest[0]: slowest = (dt, int(w[1]))
                if 'ok' in w and int(w[w.index('ok') + 1]) > 0: tot['read'] += 1
                else: tot['refused'] += 1
            elif w[0] == 'BAD': tot['bad'] += 1; print(ln, flush=True)
            elif ln.startswith('==') or 'runtime error' in ln or 'AddressSanitizer' in ln or 'LeakSanitizer' in ln: print(ln, flush=True)
        if last is not None and last not in done:
            why = 'did not end in time' if timed_out else 'killed, code %d' % p.returncode
            tot['killed'] += 1; print('KILLED %d: %s (%s)' % (last, why, ' '.join(l for l in lines if l.startswith('case %d ' % last))), flush=True)
            dump = subprocess.Popen([o.program, o.samples, str(o.seed), str(last + 1), str(last)] + ([str(o.kind)] if o.kind >= 0 else []), env=dict(env, FUZZ_DUMP='1'), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, preexec_fn=limits)
            try: dump.wait(timeout=5)
            except subprocess.TimeoutExpired: dump.kill(); dump.wait()
            k = last + 1
        else: k = end
    print('cases %d..%d seed %d: read %d, refused %d, BAD %d, killed %d, slowest %.3f s (case %d), %.0f s' % (o.first, o.count, o.seed, tot['read'], tot['refused'], tot['bad'], tot['killed'], slowest[0], slowest[1], time.time() - t0), flush=True)
    return 1 if tot['bad'] or tot['killed'] else 0

if __name__ == '__main__': sys.exit(main())
