#!/usr/bin/env python3
"""slot.py - long runs of all the lanes on this machine, at most two at a time, behind the examiner (nice 10).

  slot.py [--limit 1800] [--slots 2] [--wait 7200] -- <command ...>      waits for a free place, runs the command, ends with its exit code (124: over the limit, 75: no place came free)
  slot.py --who                                                          who holds the places

For whatever takes more than about two minutes or more than one core: the corpus (tools/fb/fb_real_ops.py), random runs in numbers, app_chain, sanitizers. Not for the
examiner, nor for building and testing one suite. A place is a lock of the system on a file, held by the command as well: it is free again when both
have ended, however that comes about.
"""
import argparse, fcntl, os, signal, subprocess, sys, time
D = "/tmp/geonel-slots"
ap = argparse.ArgumentParser(); ap.add_argument("--limit", type=float, default=1800); ap.add_argument("--slots", type=int, default=2); ap.add_argument("--wait", type=float, default=7200); ap.add_argument("--who", action="store_true"); ap.add_argument("cmd", nargs=argparse.REMAINDER); a = ap.parse_args()
os.makedirs(D, exist_ok=True); cmd = a.cmd[1:] if a.cmd[:1] == ["--"] else a.cmd
def take(k):
    f = open(os.path.join(D, f"{k}.lock"), "a+")
    try: fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB); return f
    except OSError: f.close(); return None
if a.who:
    for k in range(a.slots):
        f = take(k); print(k, "free" if f else open(os.path.join(D, f"{k}.lock")).read().strip()); f and f.close()
    sys.exit(0)
if not cmd: sys.exit(__doc__)
t0 = time.time(); screen = any("app_try" in x or "try.mjs" in x for x in cmd); f = None
while not f:
    f = next((g for g in map(take, range(1 if screen else a.slots)) if g), None)   # the runs of the whole screen share the first place: several Chromes at once make each other run out of time
    if not f:
        if time.time() - t0 > a.wait: print("slot: no place came free", file=sys.stderr); sys.exit(75)
        time.sleep(3)
if time.time() - t0 > 5: print(f"slot: waited {time.time() - t0:.0f} s", file=sys.stderr)
f.seek(0); f.truncate(); f.write(f"{time.strftime('%H:%M')} pid {os.getpid()} {os.getcwd()} {' '.join(cmd)[:160]}\n"); f.flush()
p = subprocess.Popen(cmd, env={"GEONEL_THREADS": "2", **os.environ}, start_new_session=True, pass_fds=[f.fileno()], preexec_fn=lambda: os.nice(10))   # a group of its own, so that the limit ends all of it and nothing else
def end(sig=signal.SIGTERM):
    try: os.killpg(p.pid, sig)
    except (ProcessLookupError, PermissionError): pass   # (macOS: a group whose last one has ended)
for s in (signal.SIGTERM, signal.SIGINT, signal.SIGHUP): signal.signal(s, lambda *_: (end(), sys.exit(143)))
try: code = p.wait(a.limit)
except subprocess.TimeoutExpired:
    print(f"slot: over the limit of {a.limit:.0f} s", file=sys.stderr); end(); time.sleep(2); end(signal.SIGKILL); code = 124
sys.exit(code if code >= 0 else 128 - code)
