"""What every kernel of the comparison has to do. A kernel is one class with these members, put into REGISTRY
(kernels/__init__.py); docs/COMPARE.md has an example.

  id, label, family    `family`: kernels of one family (two versions of ek) are not two independent opinions
  settings             what a reader has to know (tolerance, options); goes into the records
  probe()              -> (usable, why not). Must not start anything
  start()              -> {"version": ..., "kinds": [...]}: starts a worker, warm. kinds: of bool, many, split
  request(q, limit)    -> the answer (a dict), always: a worker that dies or is late is stopped, and the next request starts another
  stop()

A request:  {"cmd": "run", "id", "kind", "op", "a": [paths], "b": [paths], "reps", "slow", "out": path}
            {"cmd": "classify", "id", "kind", "op", "a", "b", "points": path, "budget"}
                points: "x y z" a line, in metres. budget: seconds for each solid; the points after that are told as ?
  kind bool: a and b hold one solid each; op union | intersection | difference
  kind many: b holds the tools. union: of all; difference: a less all of b; intersection: what of a lies in some of b
  kind split: b holds one open surface; op "split"
The answer of `run`: status and, as far as it got, numbers in metres and milliseconds (told inside the kernel):
  status       solved | empty | refused (no answer) | invalid (an answer that is no closed solid by the kernel's own check)
               | input (an operand is not read) | timeout | crash          (`unsupported` is said by the caller, not here)
  op_ms        the operation alone, median of the repetitions (op_all); first_ms: the first run, not in the median
  checked_ms   the operation and the checks of its result (closed, valid, volume; what the entrance of the kernel does)
  read_ms, write_ms      the STEP files
  nothing      with refused: nothing came back, and the kernel does not tell "they do not meet" from "it failed"
  volume, part_volumes, solids, faces, closed, input_volumes, kind, why
The answer of `classify`: inputs: a string of 0 / 1 (? = not told) for every solid of a and b, parts: for every solid of the result,
  or null when the operation is not solved.
Before the last line ({"done": true}) a worker tells its phase ({"phase": "read" ...}) with the numbers it has: after a time limit or
a crash the caller knows how far it was. The limit counts for each phase anew.
"""
import ctypes, json, os, queue, subprocess, threading, time

STATUSES = ("solved", "empty", "refused", "invalid", "input", "timeout", "crash", "unsupported")
KINDS = ("bool", "many", "split")
ANSWERED = ("solved", "empty")


def full_speed(handle=-1):
    """Windows runs a process whose window is not in sight in its power saving mode (a minimized Rhino: 1.35 times slower, measured).
    Out of that, for one process that we started (-1: this one). Nothing of the machine or of the user's programs is changed."""
    if os.name != "nt": return True
    state = (ctypes.c_ulong * 3)(1, 1, 0); f = ctypes.WinDLL("kernel32").SetProcessInformation; f.argtypes = [ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_ulong]
    return bool(f(handle, 4, state, 12))  # (ProcessPowerThrottling; version 1, control of the execution speed, off)


class Kernel:
    id = label = family = ""; settings = {}
    def probe(self): return True, ""
    def start(self): raise NotImplementedError
    def request(self, q, limit): raise NotImplementedError
    def stop(self): pass


def follow(get, limit, alive=lambda: True):
    """the lines of one answer, put together. get(seconds) -> a dict or None. -> (answer, finished)"""
    r = {}; phase = "start"; end = time.monotonic() + limit
    while True:
        m = get(min(0.25, max(0.001, end - time.monotonic())))
        if m is None:
            if not alive():
                m = get(0.05)
                if m is None: return dict(r, status="crash", phase=phase, why="the worker ended in the phase " + phase), False
            elif time.monotonic() > end: return dict(r, status="timeout", phase=phase, why="longer than %g s in the phase %s" % (limit, phase)), False
            else: continue
        done = m.pop("done", False); phase = m.pop("phase", phase); m.pop("id", None); r.update(m)
        if done: return r, True
        end = time.monotonic() + limit


class PipeKernel(Kernel):
    """a worker that reads requests from stdin and writes JSON lines to stdout"""
    start_limit = 60
    def __init__(self): self.p = None; self.hello = None
    def command(self): raise NotImplementedError
    def encode(self, q): return json.dumps(q)
    def env(self): return None

    def _spawn(self):
        self.p = subprocess.Popen(self.command(), stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, env=self.env())
        if os.name == "nt": full_speed(int(self.p._handle))
        q = self.q = queue.Queue(); f = self.p.stdout
        def pump():
            for l in f: q.put(l)
            f.close()
        threading.Thread(target=pump, daemon=True).start()
        self.hello, ok = self._ask({"cmd": "hello", "id": "hello"}, self.start_limit)
        if not ok: self.stop(); raise RuntimeError("%s: the worker does not start (%s)" % (self.id, self.hello.get("why")))

    def _get(self, s):
        try: l = self.q.get(timeout=s)
        except queue.Empty: return None
        try: m = json.loads(l.decode("utf-8", "replace"))
        except ValueError: return None
        return m if isinstance(m, dict) else None

    def _ask(self, q, limit):
        try: self.p.stdin.write((self.encode(q) + "\n").encode("utf-8")); self.p.stdin.flush()
        except OSError: return {"status": "crash", "phase": "start", "why": "the worker is gone"}, False
        return follow(self._get, limit, lambda: self.p.poll() is None or not self.q.empty())

    def start(self):
        if self.p is None: self._spawn()
        return self.hello

    def request(self, q, limit):
        self.start(); r, ok = self._ask(q, limit)
        if not ok: self.stop()
        return r

    def stop(self):
        p, self.p = self.p, None
        if p is None: return
        try: p.stdin.close()
        except OSError: pass
        try: p.wait(0.5)
        except subprocess.TimeoutExpired: p.kill(); p.wait()


def tail(path):
    """get() for follow(): the whole lines that were added to a file"""
    st = {"at": 0, "rest": b""}; lines = []
    def get(s):
        end = time.monotonic() + s
        while True:
            if not lines:
                try:
                    with open(path, "rb") as f: f.seek(st["at"]); b = f.read()
                except OSError: b = b""
                st["at"] += len(b); st["rest"] += b; *l, st["rest"] = st["rest"].split(b"\n"); lines.extend(x for x in l if x.strip())
            if lines:
                try: return json.loads(lines.pop(0).decode("utf-8", "replace"))
                except ValueError: continue
            if time.monotonic() > end: return None
            time.sleep(0.004)
    return get
