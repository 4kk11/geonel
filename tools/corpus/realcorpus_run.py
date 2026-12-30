#!/usr/bin/env python3
"""Driver of the real-model corpus v1 (docs/REALCORPUS.md): STEP files this kernel did not make.

  python3 tools/corpus/realcorpus_run.py fetch              downloads the public archives (curl) into the data folder
  python3 tools/corpus/realcorpus_run.py select [--check]   picks the files, unpacks them, writes samples/realcorpus_v1_manifest.json
  python3 tools/corpus/realcorpus_run.py kernel [--jobs 4]  every step in its own child process (build/realcorpus_step)
                                     [--stages old|tb|all]  old: read / cut / bool as before; tb: only the steps on a
                                     B-rep of trimmed faces (tbread / tbcut / tbbool) for the solids that `read` did not
                                     take in; all (default): both
  python3 tools/corpus/realcorpus_run.py rhino              the same files through Rhino 8 (rhino-cli, tools/corpus/realcorpus_rhino.py)
  python3 tools/corpus/realcorpus_run.py merge              writes dashboard/realmodels.json and dashboard/realmodels_summary.json
  python3 tools/corpus/realcorpus_run.py pairs --records <tb_pairs.jsonl>
                                     the records of tools/tb/tb_bool_corpus.py --mode pairs (two solids of one file) without the
                                     paths of this machine -> samples/realcorpus_v1_records/tb_pairs.jsonl, which `merge` reads
                                     (with tb_pairs_rhino.jsonl of tools/tb/tb_pair_rhino.py compare --records, if it is there)

The data folder (REALCORPUS_DATA, default ../corpus-data next to the repository) is outside every git tree: nothing
downloaded is committed, only names, sizes and hashes (the manifest). The files are untrusted data: they are only
read as text by build/realcorpus_step and imported by Rhino; nothing from them is executed.
Raw records go to build/realcorpus/kernel.jsonl and rhino.jsonl; both steps skip what is recorded.
"""
import shutil
import argparse, concurrent.futures, datetime, hashlib, json, os, platform, re, signal, statistics, subprocess, sys, threading, time

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.environ.get("REALCORPUS_DATA", os.path.join(os.path.dirname(ROOT), "corpus-data"))
OUT = os.path.join(ROOT, "build", "realcorpus")
WINDOWS = os.name == "nt"
STEP = os.path.join(ROOT, "build", "realcorpus_step" + (".exe" if WINDOWS else ""))
KERNEL = os.environ.get("REALCORPUS_KERNEL", os.path.join(OUT, "kernel.jsonl"))  # (REALCORPUS_KERNEL: the records of another run)
RHINO = os.path.join(OUT, "rhino.jsonl")
MANIFEST = os.environ.get("REALCORPUS_MANIFEST", os.path.join(ROOT, "samples", "realcorpus_v1_manifest.json"))  # (REALCORPUS_MANIFEST: other files, as tools/fb/fb_fillet_unseen.py makes them)
RHINO_CLI = os.environ.get("RHINO_CLI", os.path.expanduser("~/.cargo/bin/rhino-cli"))
SEVENZIP = os.environ.get("SEVENZIP") or ("7z" if shutil.which("7z") else "7zz")  # (Homebrew's sevenzip installs 7zz)
LIMIT = 60
# how the child ends at a limit: killed by SIGPROF (processor time) / SIGALRM (clock); on Windows, where there are no
# such signals, tools/corpus/realcorpus_step.cpp ends itself with exit code 155 / 142
RC_CPU, RC_CLOCK = (155, 142) if WINDOWS else (-signal.SIGPROF, -signal.SIGALRM)
MEMORY_LIMIT_KB = 8 * 1024 * 1024   # a child that grows beyond 8 GB is stopped and recorded as "memory"
OPS = ["union", "intersection", "difference"]
AXES = ["x", "y", "z"]

# ---- what is downloaded, from where (the licences as the sources state them are in docs/REALCORPUS.md)
ARCHIVES = [
    {"key": "abc", "name": "abc_0000_step_v00.7z", "url": "https://archive.nyu.edu/rest/bitstreams/88598/retrieve",
     "listed_at": "https://deep-geometry.github.io/abc-dataset/data/step_v00.txt", "bytes": 1594129754, "md5_published": "695388be7a278c7798c8c8ae239772ac"},
    {"key": "pmi", "name": "NIST-PMI-STEP-Files.zip", "url": "https://www.nist.gov/document/nist-pmi-step-files",
     "listed_at": "https://www.mbx-if.org/home/cax/resources/", "bytes": 13976599},
    {"key": "d2mi", "name": "NIST-D2MI-Models.zip", "url": "https://www.nist.gov/document/nist-d2mi-modelszip",
     "listed_at": "https://www.mbx-if.org/home/cax/resources/", "bytes": 5463459},
]
ABC_COUNT = 500
ABC_MAX_BYTES = 2_000_000   # the first 500 STEP files by name of the ABC chunk that are at most this large
MAX_SOLIDS_READ = 20        # of a file with more solids, the first 20 are read ...
MAX_SOLIDS_OPS = 3          # ... and the first 3 that were read are cut and go through the Booleans


def archive_path(a):
    return os.path.join(DATA, "abc" if a["key"] == "abc" else "caxif", "archive", a["name"])


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_jsonl(path):
    if not os.path.exists(path):
        return []
    return [json.loads(l) for l in open(path, encoding="utf-8") if l.strip()]


def manifest():
    return json.load(open(MANIFEST, encoding="utf-8"))


def local_path(entry):
    """where the unpacked file lies in the data folder"""
    sub = {"abc": os.path.join("abc", "files"), "pmi": os.path.join("caxif", "pmi"), "d2mi": os.path.join("caxif", "d2mi")}[entry["archive"]]
    return os.path.join(DATA, sub, entry["path"])


# ------------------------------------------------------------------ fetch / select
def cmd_fetch(args):
    for a in ARCHIVES:
        p = archive_path(a)
        os.makedirs(os.path.dirname(p), exist_ok=True)
        if os.path.exists(p) and os.path.getsize(p) == a["bytes"]:
            print("have:", a["name"]); continue
        print("downloading %s (%.0f MB) from %s" % (a["name"], a["bytes"] / 1e6, a["url"]), flush=True)
        subprocess.run(["curl", "-sSL", "--fail", "--retry", "3", "-C", "-", "-o", p, a["url"]], check=True)


def abc_listing():
    a = ARCHIVES[0]
    txt = subprocess.run([SEVENZIP, "l", "-slt", archive_path(a)], capture_output=True, text=True, check=True).stdout
    files = []; p = None
    for l in txt.splitlines():
        if l.startswith("Path = "):
            p = l[7:]
        elif l.startswith("Size = ") and p and p.lower().endswith(".step"):
            files.append((p, int(l[7:])))
    return sorted(files)


def cmd_select(args):
    """The files of the corpus: the first ABC_COUNT STEP files by name of the ABC chunk that are at most ABC_MAX_BYTES
    large, and every .stp file of the two NIST archives. Unpacks them and writes the manifest (or compares with it)."""
    import zipfile
    files = []; skipped = []
    listing = abc_listing(); taken = []
    for p, s in listing:
        if len(taken) == ABC_COUNT:
            break
        (taken if s <= ABC_MAX_BYTES else skipped).append((p, s))
    dest = os.path.join(DATA, "abc", "files"); os.makedirs(dest, exist_ok=True)
    need = [p for p, s in taken if not (os.path.exists(os.path.join(dest, p)) and os.path.getsize(os.path.join(dest, p)) == s)]
    if need:
        lst = os.path.join(OUT, "abc_extract.txt"); os.makedirs(OUT, exist_ok=True)
        open(lst, "w", encoding="utf-8").write("\n".join(need) + "\n")
        subprocess.run([SEVENZIP, "x", "-y", "-o" + dest, archive_path(ARCHIVES[0]), "@" + lst], check=True, stdout=subprocess.DEVNULL)
    for p, s in taken:
        files.append({"id": "abc/" + os.path.basename(p)[:-5], "archive": "abc", "path": p.replace(os.sep, "/"), "bytes": s})  # (7z on Windows lists the paths with \)
    for a in ARCHIVES[1:]:
        dest = os.path.join(DATA, "caxif", a["key"]); os.makedirs(dest, exist_ok=True)
        with zipfile.ZipFile(archive_path(a)) as z:
            for info in sorted(z.infolist(), key=lambda i: i.filename):
                if not info.filename.lower().endswith(".stp"):
                    continue
                target = os.path.realpath(os.path.join(dest, info.filename))
                if not target.startswith(os.path.realpath(dest) + os.sep):
                    sys.exit("a path in the archive leaves the folder: " + info.filename)
                if not (os.path.exists(target) and os.path.getsize(target) == info.file_size):
                    os.makedirs(os.path.dirname(target), exist_ok=True)
                    with z.open(info) as src, open(target, "wb") as dst:
                        dst.write(src.read())
                sub = info.filename.split("/", 1)[1] if "/" in info.filename else info.filename
                files.append({"id": a["key"] + "/" + sub[:-4].replace(" ", "_"), "archive": a["key"], "path": info.filename, "bytes": info.file_size})
    for e in files:
        e["sha256"] = sha256(local_path(e))
    cur = {"corpus": "real-model corpus v1", "rule": "ABC: the first %d STEP files by path of the chunk that are at most %d bytes; NIST: every .stp file of the two archives" % (ABC_COUNT, ABC_MAX_BYTES),
           "archives": [dict({k: a[k] for k in ("key", "name", "url", "listed_at", "bytes")}, sha256=sha256(archive_path(a)), **({"md5_published": a["md5_published"]} if "md5_published" in a else {})) for a in ARCHIVES],
           "abc_skipped_by_size_limit": [[p, s] for p, s in skipped], "abc_step_files_in_chunk": len(listing), "files": files}
    if args.check and os.path.exists(MANIFEST):
        old = manifest()
        same = [(e["id"], e["sha256"]) for e in old["files"]] == [(e["id"], e["sha256"]) for e in cur["files"]]
        print("realcorpus: %d files; %s the committed manifest" % (len(files), "the same names and hashes as" if same else "DIFFERENT from"))
        if not same:
            sys.exit(1)
        return
    with open(MANIFEST, "w", encoding="utf-8", newline="\n") as f:
        f.write("{\n" + "".join(' %s: %s,\n' % (json.dumps(k), json.dumps(v)) for k, v in cur.items() if k not in ("files", "abc_skipped_by_size_limit")))
        f.write(' "abc_skipped_by_size_limit": [\n' + ",\n".join("  " + json.dumps(e) for e in cur["abc_skipped_by_size_limit"]) + "\n ],\n")
        f.write(' "files": [\n' + ",\n".join("  " + json.dumps(e) for e in files) + "\n ]\n}\n")
    print("written: %s (%d files: %d ABC, %d skipped by the size limit; %d NIST)" % (MANIFEST, len(files), len(taken), len(skipped), len(files) - len(taken)))


# ------------------------------------------------------------------ kernel
def rss_kb(p):
    """the memory the child holds now, in kB (ps; on Windows its working set, asked from the process handle)"""
    if WINDOWS:
        return win_rss_kb(p)
    try:
        return int(subprocess.run(["ps", "-o", "rss=", "-p", str(p.pid)], capture_output=True, text=True).stdout.strip() or 0)
    except ValueError:
        return 0


if WINDOWS:
    import ctypes, ctypes.wintypes

    class PROCESS_MEMORY_COUNTERS(ctypes.Structure):
        _fields_ = [("cb", ctypes.wintypes.DWORD), ("PageFaultCount", ctypes.wintypes.DWORD)] + [(n, ctypes.c_size_t) for n in (
            "PeakWorkingSetSize", "WorkingSetSize", "QuotaPeakPagedPoolUsage", "QuotaPagedPoolUsage", "QuotaPeakNonPagedPoolUsage", "QuotaNonPagedPoolUsage", "PagefileUsage", "PeakPagefileUsage")]

    _kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
    _kernel32.K32GetProcessMemoryInfo.argtypes = [ctypes.wintypes.HANDLE, ctypes.POINTER(PROCESS_MEMORY_COUNTERS), ctypes.wintypes.DWORD]
    _kernel32.K32GetProcessMemoryInfo.restype = ctypes.wintypes.BOOL
    # a child that crashes must end, not wait for someone to close a dialog (the mode is inherited by the children)
    _kernel32.SetErrorMode(0x0001 | 0x0002 | 0x8000)  # SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX | SEM_NOOPENFILEERRORBOX

    def win_rss_kb(p):
        c = PROCESS_MEMORY_COUNTERS(); c.cb = ctypes.sizeof(c)
        try:
            return c.WorkingSetSize // 1024 if _kernel32.K32GetProcessMemoryInfo(int(p._handle), ctypes.byref(c), c.cb) else 0
        except (OSError, ValueError, AttributeError):  # (the child has ended and its handle is closed)
            return 0


CHILD_ENV = dict(os.environ)


def child(argv):
    """one step in a child process. Returns the record: the child's JSON line, or timeout / crashed / memory."""
    t0 = time.time(); killed = None
    p = subprocess.Popen([STEP] + argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, encoding="utf-8", errors="replace", env=CHILD_ENV)
    out = [None, None]
    th = threading.Thread(target=lambda: out.__setitem__(slice(0, 2), p.communicate())); th.start()
    while True:
        th.join(2.0)
        if not th.is_alive():
            break
        if rss_kb(p) > MEMORY_LIMIT_KB:
            killed = "memory"; p.kill()
        elif time.time() - t0 > 8 * LIMIT + 200:
            killed = "clock"; p.kill()
    rc = p.returncode; text = out[0] or ""
    rec = {"process_wall": round(time.time() - t0, 3)}
    line = text.strip().splitlines()[-1] if text.strip() else ""
    try:
        rec.update(json.loads(line))
    except ValueError:
        if line.startswith('{"status": "solved"') or line.startswith('{"status": "read"'):
            rec["status"] = line.split('"status": "')[1].split('"')[0]; rec["measure_error"] = "died while measuring the result (%s)" % ("exit code %d" % rc if WINDOWS else "signal %d" % -rc)
            m = re.search(r'"seconds": ([0-9.]+)', line)
            if m: rec["seconds"] = float(m.group(1))
            for key in ("volume_solid", "volume_box"):
                m = re.search(r'"%s": ([-0-9.e+]+)' % key, line)
                if m: rec[key] = float(m.group(1))
        elif killed == "memory":
            rec["status"] = "memory"
        elif rc in (RC_CPU, RC_CLOCK) or killed == "clock":
            rec["status"] = "timeout"; rec["seconds"] = LIMIT; rec["limit"] = "processor time" if rc == RC_CPU else "clock"
        else:  # ("signal": the number of the signal; on Windows the exit code as it is, e.g. 3221225477 = 0xC0000005, an access violation)
            rec["status"] = "crashed"; rec["signal"] = rc if WINDOWS else -rc; rec["tail"] = (text + (out[1] or ""))[-300:]
    return rec


def run_file(entry, done, write, read_only=False, stages="all"):
    """all steps of one file, in order (what a later step needs is read from the records of the earlier ones)"""
    fid = entry["id"]; path = local_path(entry)

    def step(key, argv):
        if key in done:
            return done[key]
        rec = child(argv); rec.update({"file": fid, "step": key[1], "k": key[2], "arg": key[3]})
        write(rec); done[key] = rec
        return rec

    c = step((fid, "count", -1, -1), ["count", path])
    if c.get("status") != "ok":
        return
    read = []; left = []
    for k in range(min(c["solids"], MAX_SOLIDS_READ)):
        if stages == "tb" and (fid, "read", k, -1) not in done:
            continue  # (the steps on trimmed faces alone: only where the record of `read` is there)
        r = step((fid, "read", k, -1), ["read", path, str(k)])
        if r.get("status") == "read" and "volume" in r and "box" in r:
            read.append(k)
        elif r.get("status") in ("refused", "timeout"):
            left.append(k)
    if read_only:
        return
    if stages != "tb":
        for k in read[:MAX_SOLIDS_OPS]:
            for a in range(3):
                step((fid, "cut", k, a), ["cut", path, str(k), str(a)])
            for o in range(3):
                step((fid, "bool", k, o), ["bool", path, str(k), str(o)])
    if stages == "old":
        return
    # the solids the reader so far refused or did not end: as B-reps of trimmed faces (tb_any.hpp). The first
    # MAX_SOLIDS_OPS of a file that are read this way are cut and go through the Booleans with the box (their own
    # three: the solids above keep theirs, so that the records of the steps so far do not change)
    tb = []
    for k in left:
        r = step((fid, "tbread", k, -1), ["tbread", path, str(k)])
        if r.get("status") == "read" and "volume" in r and "box" in r:
            tb.append(k)
    for k in tb[:MAX_SOLIDS_OPS]:
        for a in range(3):
            step((fid, "tbcut", k, a), ["tbcut", path, str(k), str(a)])
        for o in range(3):
            step((fid, "tbbool", k, o), ["tbbool", path, str(k), str(o)])


def cmd_kernel(args):
    os.makedirs(OUT, exist_ok=True)
    files = manifest()["files"]
    if args.only:
        files = [e for e in files if args.only in e["id"]]
    if args.max:
        files = files[: args.max]
    kernel = KERNEL
    if args.tol:  # stage 1 only, at another tolerance of the reader, into a file of its own (the sensitivity table)
        CHILD_ENV["REALCORPUS_TOL"] = args.tol; kernel = os.path.join(OUT, "read_tol_%s.jsonl" % args.tol)
    if WINDOWS:  # (a binary that does not start - the compiler's DLLs are not on the PATH - would be recorded as a crash of every step)
        rc = subprocess.run([STEP], capture_output=True).returncode
        if rc != 2:
            sys.exit("%s does not start (exit code %d instead of 2 for its usage line; 3221225781 = 0xC0000135: a DLL of the compiler is not found - link with -static, as `make realcorpus` does, or put the compiler's bin folder on the PATH)" % (STEP, rc))
    done = {(r["file"], r["step"], r["k"], r["arg"]): r for r in read_jsonl(kernel)}
    n0 = len(done)
    if not os.path.exists(os.path.join(OUT, "load_start.txt")):
        open(os.path.join(OUT, "load_start.txt"), "w", encoding="utf-8").write("load averages: not available on Windows\n" if WINDOWS else subprocess.run(["uptime"], capture_output=True, text=True).stdout)
    print("kernel: %d files, %d steps already recorded, %d at a time" % (len(files), n0, args.jobs), flush=True)
    lock = threading.Lock(); n = [0]; t0 = time.time()
    with open(kernel, "a", encoding="utf-8", newline="\n") as f:
        def write(rec):
            with lock:
                f.write(json.dumps(rec) + "\n"); f.flush()
                if rec["status"] in ("crashed", "memory"):
                    print("  %s: %s %s k=%s arg=%s" % (rec["status"], rec["file"], rec["step"], rec["k"], rec["arg"]), flush=True)

        def one(e):
            run_file(e, done, write, read_only=bool(args.tol), stages=args.stages)
            with lock:
                n[0] += 1
                if n[0] % 10 == 0:
                    print("  %d / %d files  (%.0f s)" % (n[0], len(files), time.time() - t0), flush=True)
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
            list(ex.map(one, files))
    print("kernel: done in %.0f s, %d steps recorded" % (time.time() - t0, len(done) - n0))


# ------------------------------------------------------------------ Rhino
def rhino_call(header, timeout):
    src = header + open(os.path.join(ROOT, "tools", "corpus", "realcorpus_rhino.py"), encoding="utf-8").read()
    params = json.dumps({"source": src, "result_expression": "json.dumps(out)"})
    try:
        p = subprocess.run([RHINO_CLI, "--timeout", str(timeout), "call", "rhino.run_python", params], capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout + 30)
        d = json.loads(p.stdout)
        if not d.get("success"):
            return None, str(d.get("error") or d)[:500]
        return json.loads(d["result"]), None
    except (subprocess.TimeoutExpired, ValueError) as e:
        return None, repr(e)[:300]


def rhino_wait(tries=60):
    for _ in range(tries):
        try:
            if subprocess.run([RHINO_CLI, "ping"], capture_output=True, text=True, timeout=60).returncode == 0:
                return True
        except (subprocess.TimeoutExpired, OSError):
            pass
        time.sleep(10)
    return False


def cmd_rhino(args):
    if not rhino_wait(6):
        sys.exit("Rhino does not answer (rhino-cli ping). Start Rhino 8 with the RhinoCli plugin and run this step again.")
    files = manifest()["files"]
    if args.max:
        files = files[: args.max]
    if args.remeasure:  # files in which Rhino gave some closed solid no volume: again (the mesh volume is recorded for those now)
        recs = read_jsonl(RHINO); again = {r["file"] for r in recs if any(b.get("solid") and "volume" not in b and ("mesh_volume" not in b or ("area" not in b and "mesh_area" not in b)) and "mesh_error" not in b for b in r.get("breps", []))}
        with open(RHINO, "w", encoding="utf-8", newline="\n") as f:
            for r in recs:
                if r["file"] not in again: f.write(json.dumps(r) + "\n")
    done = {r["file"] for r in read_jsonl(RHINO)}
    todo = [e for e in files if e["id"] not in done]
    print("rhino: %d files to import, %d already recorded" % (len(todo), len(done)), flush=True)
    batch = args.batch
    os.makedirs(OUT, exist_ok=True)
    with open(RHINO, "a", encoding="utf-8", newline="\n") as f:
        while todo:
            chunk = todo[:batch]
            res, err = rhino_call("FILES=%r\nBUDGET=%d\n" % ([[e["id"], local_path(e)] for e in chunk], args.budget), args.timeout)
            if res is None or len(res) == 0:
                print("  batch of %d failed: %s" % (len(chunk), err), flush=True)
                if len(chunk) == 1:
                    f.write(json.dumps({"file": chunk[0]["id"], "error": "no answer from Rhino within %d s: %s" % (args.timeout, err)}) + "\n"); f.flush(); todo = todo[1:]
                    if not rhino_wait():
                        sys.exit("Rhino stopped answering")
                else:
                    batch = 1
                    rhino_wait()
                continue
            for r in res:
                f.write(json.dumps(r) + "\n")
            f.flush(); todo = todo[len(res):]
            if len(res) == len(chunk) and batch < args.batch:
                batch = min(args.batch, batch * 2)
            print("  %d files left" % len(todo), flush=True)


# ------------------------------------------------------------------ merge
REL_QUAD = 1e-6    # the kernel's own volumes are double-precision quadrature (about 1e-6 on the free-form path)
IDENT_REL = 1e-5   # bound of the kernel's own identities, relative to V(A) + V(B) (the same as in the pair corpus)
READ_TOL = 1e-5    # the tolerance the solids were taken in with until 2026-12-22 (tools/corpus/realcorpus_step.cpp); a record tells its own ("tol"), and that is used where it is there


def norm_reason(stage, text):
    """the reason of a refusal, made groupable: coordinates and numbers taken out"""
    t = " ".join((text or "").split())
    t = re.sub(r" near \([^)]*\)", "", t)
    t = re.sub(r"\([-0-9.e+, ]+\)", "(..)", t)
    t = re.sub(r"#\d+", "#N", t)
    t = re.sub(r"-?\d+\.\d+(e[-+]?\d+)?", "N", t)
    t = re.sub(r"\b\d+\b", "N", t)
    t = re.sub(r"\(([A-Z_]+(?:, [A-Z_]+)+)\)", lambda m: "(" + ", ".join(sorted(m.group(1).split(", "))) + ")", t)
    while t.startswith((stage or "") + ": "):
        t = t[len(stage) + 2:]
    return short_reason((stage or "?") + " | " + t)


def short_reason(key):
    """the last way that was tried says the most (the three ways of the reader are joined by ' | ')"""
    parts = key.split(" | ")
    if len(parts) > 2:
        return parts[0] + " | " + parts[1][:110] + " ... | " + parts[-1][:150]
    return key[:260]


def reason_class(t):
    """a coarse class of a refusal of the reader (by the words of the reason)"""
    if "holds no solid" in t: return "the file holds no solid"
    if "meet further away" in t or "do not pass through one point" in t or "do not cross" in t: return "the exact surfaces do not fit the file within the tolerance (a corner too far, surfaces that do not meet in one point or do not cross)"
    if "B_SPLINE" in t or "SURFACE_OF_" in t or "OFFSET_SURFACE" in t or "free-form" in t: return "a free-form, extruded, revolved or offset surface that is not taken in (mostly: trimmed free-form faces next to curved analytic faces)"
    if "TOROIDAL" in t or "torus" in t: return "a torus with edges (rounded edges: fillets)"
    if "neither a circle nor an ellipse" in t: return "an edge on a parabola, hyperbola or where a plane touches"
    if "fewer than two planes" in t: return "a corner through which fewer than two planes pass"
    if "cross outside a rational plane" in t or "curve of two curved" in t: return "an edge where two curved surfaces cross outside a plane (no torus involved)"
    return "other"


def ranked_classes(counter):
    c = {}
    for k, v in counter.items():
        e = c.setdefault(reason_class(k), {"count": 0, "example": v["example"]}); e["count"] += v["count"]
    return [dict({"class": k}, **v) for k, v in sorted(c.items(), key=lambda kv: -kv[1]["count"])]


def ranked(counter):
    return [dict(reason=k, **v) for k, v in sorted(counter.items(), key=lambda kv: -kv[1]["count"])]


UNIT_MM = {"metre": 1000.0, "meter": 1000.0, "m": 1000.0, "millimetre": 1.0, "millimeter": 1.0, "mm": 1.0, "centimetre": 10.0, "centimeter": 10.0, "cm": 10.0,
           "inch": 25.4, "in": 25.4, "foot": 304.8, "feet": 304.8, "ft": 304.8}


def units_of_step(path):
    """the length units the file declares, in mm (the kernel uses the numbers of the file as they are; Rhino converts
    to the millimetres of its document). Every entity with LENGTH_UNIT: a CONVERSION_BASED_UNIT by its name, else SI."""
    try:
        txt = open(path, "r", encoding="utf-8", errors="replace").read()
    except OSError:
        return []
    found = set()
    for m in re.finditer(r"#\d+\s*=\s*\(([^;]*?LENGTH_UNIT[^;]*?)\)\s*;", txt):
        body = m.group(1)
        c = re.search(r"CONVERSION_BASED_UNIT\s*\(\s*'([^']*)'", body)
        if c:
            found.add(UNIT_MM.get(c.group(1).strip().lower()))
            continue
        si = re.search(r"SI_UNIT\s*\(\s*(\$|\.[A-Z]+\.)\s*,\s*\.METRE\.\s*\)", body)
        if si:
            found.add({"$": 1000.0, ".MILLI.": 1.0, ".CENTI.": 10.0, ".DECI.": 100.0, ".MICRO.": 0.001}.get(si.group(1)))
    return sorted(x for x in found if x)


def scale_to_rhino(path, ratio):
    """mm per unit of the file, and how it was found. ratio: Rhino's volume / the kernel's, used only to choose among
    the units the file declares when it declares several (or none that is understood)."""
    us = units_of_step(path)
    if len(us) == 1:
        return us[0], "declared"
    import math
    cands = us or [1.0, 10.0, 25.4, 304.8, 1000.0]
    if not ratio or ratio <= 0:
        return cands[0], "guessed"
    return min(cands, key=lambda u: abs(math.log(ratio) - 3 * math.log(u))), ("chosen among the %d units the file declares" % len(us) if us else "guessed from the ratio (no unit understood)")


def compare_with_rhino(path, kernel_volumes, closed, R, read_tol, nearest=False):
    """the volumes of the solids read here against Rhino's closed solids of the same file (the same number of them),
    matched by sorted volume, in the units of the file. Returns verdict, worst relative difference, worst difference as
    a part of the bound, mm per unit of the file, how the unit was found, Rhino's volumes in the units of the file."""
    kv = sorted(kernel_volumes); rv = sorted(closed, key=lambda x: x["volume"])
    u, how = scale_to_rhino(path, sum(x["volume"] for x in rv) / sum(kv) if sum(kv) > 0 else None)
    worst = 0.0; worst_of_bound = 0.0; ok = True
    if nearest:  # fewer solids here than in Rhino: each solid read against the Rhino solid nearest in volume that is not used yet
        left = list(rv); pairs = []
        for a in kv:
            x = min(left, key=lambda y: abs(y["volume"] / u ** 3 - a)); left.remove(x); pairs.append((a, x))
    else:
        pairs = list(zip(kv, rv))
    rv = [x for _, x in pairs]
    for a, x in pairs:
        xv = x["volume"] / u ** 3; xa = x.get("area", 0.0) / u ** 2
        bound = (R.get("tol", 0.001) / u + read_tol) * xa + x.get("volume_err", 0.0) / u ** 3 + REL_QUAD * abs(a)
        rel = abs(a - xv) / max(abs(a), abs(xv), 1e-300); worst = max(worst, rel)
        worst_of_bound = max(worst_of_bound, abs(a - xv) / bound if bound > 0 else 1e300)
        if abs(a - xv) > bound:
            ok = False
    return ("agree" if ok else "DISAGREE"), worst, worst_of_bound, u, how, [x["volume"] / u ** 3 for x in rv]


MESH_REL = 2e-4    # how far the volume of Rhino's fine mesh was from Rhino's own volume at most, where both exist (measured 2026-12-03: 7.6e-5 over 5 files); used as the error of a mesh volume


def rhino_closed(br):
    """Rhino's closed valid solids with a volume. Where Rhino's VolumeMassProperties gives none for a closed valid
    solid (chamfered hexagonal heads), the volume of Rhino's own fine closed mesh of it stands in, with MESH_REL as its error."""
    out = []
    for x in br:
        if not (x.get("solid") and x.get("valid")):
            continue
        if "volume" in x:
            out.append(x)
        elif x.get("mesh_closed") and x.get("mesh_volume"):
            y = dict(x); y["volume"] = x["mesh_volume"]; y.setdefault("area", x.get("mesh_area", 0.0)); y["volume_err"] = MESH_REL * x["mesh_volume"]; y["by_mesh"] = True; out.append(y)
    return out


def dist(rels):
    rels = sorted(rels)
    return None if not rels else {"median": rels[len(rels) // 2], "p90": rels[(9 * len(rels)) // 10], "max": rels[-1], "over_1e-6": sum(1 for x in rels if x > 1e-6), "over_1e-4": sum(1 for x in rels if x > 1e-4)}


# What was looked at by hand after the run of 2026-12-03 (docs/REALCORPUS.md, "誤り"). Attached to the entries of 'wrong'.
INVESTIGATED = {
    "abc/00000500_5499914343bd4f549b38046d_step_001": "points at the KERNEL. The file holds two different solids (each: one face on a periodic rational B-spline surface, bounded by a circle and a spline curve, and two planar faces). The kernel gives both the same volume, 2.70341e-05, and that is the sum of Rhino's two volumes (2.98300e-06 + 2.405113e-05 = 2.703413e-05): each solid was taken in as the whole body of which the two are the parts. Read by trimmedSolidOfBrep ('whole solids and a formula'); the same at reader tolerance 1e-7. Reproduce: build/realcorpus_step read <file> 0 (and 1).",
    "abc/00000501_5499914343bd4f549b38046d_step_002": "probably the KERNEL, not proven. The same kind of solid from the same source document as 00000500 (one trimmed face on a periodic rational B-spline surface and two planar faces), read by the same way (trimmedSolidOfBrep); kernel 7.95723e-06, Rhino 5.69235e-06 (valid, closed, its own error estimate 1.5e-7 mm3). No third measure was made. The same at reader tolerance 1e-7. Reproduce: build/realcorpus_step read <file> 0.",
}
KERNEL_FINDINGS = [
    {"what": "boolean() returns closed results whose volume() is wrong when a plane goes exactly through the middle of some solids (caught by splitByPlane's own check: recorded as refused, stage 'verify', 7 cuts)",
     "detail": "tools/corpus/realcorpus_splitcheck.cpp runs the three Booleans with splitByPlane's block one by one and measures each result twice. In 5 of the 6 cuts that reproduce, volume() of one result is far off (even negative: -5.9e-4 for an intersection whose display mesh has the right volume 3.10e-8) while the display mesh is right: the measure is wrong, the block is about 1e10 times the solid (reachOf adds 1 unit to the reach; these files are in metres). In 1 (00000510 solid 0, cut z) the display mesh is wrong as well (intersection 3.34e-6 for a solid of 2.44e-6, difference -3.32e-6): the result itself looks wrong. With the plane moved by 1/10000 of the box all identities hold to 1e-12.",
     "reproduce": ["build/realcorpus_splitcheck <abc>/00000510/00000510_d1c0a44331fd41faa91d4c2e_step_002.step 0 2", "build/realcorpus_splitcheck <abc>/00000110/00000110_ce24e0cbec8e45c89735d148_step_002.step 3 0", "build/realcorpus_splitcheck <abc>/00000333/00000333_65da1d92ab8542f68d9f1caf_step_000.step 0 0",
                   "build/realcorpus_splitcheck <abc>/00000554/00000554_41a24c0b74a34217832f5af0_step_005.step 0 1", "(the same solid as 00000110 solid 3: 00000573 ..._step_002 solid 3 axis 0, 00000596 ..._step_002 solid 3 axis 0; 00000333 solid 1 axis 0 was refused in the run but solves in the check, where the plane lands on x = 0 exactly)"]},
    {"what": "the reader moves the volume by up to 2.4 % at its default tolerance on files in metres",
     "detail": "healBrep replaces every surface by the simplest exact one within the tolerance (1e-5 units of the file: 0.01 mm when the file is in metres, as all ABC files are). The volumes of the solids read differ from Rhino's by a median of 1.3e-4 and up to 7.3e-3 relative (files read completely), up to 2.4e-2 in the weaker comparison - all inside the bound (tolerance * area), so they count as 'agree'. Example: 00000008 solid 0: 1.05169e-05 at 1e-5, 1.05283e-05 at 1e-6, 1.05277e-05 at 1e-7, 1.05278e-05 at 1e-8; Rhino 1.05278e-05. See reader_tolerance_sensitivity."},
]


PAIRS = os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_pairs.jsonl")              # written by `pairs`
PAIRS_RHINO = os.path.join(ROOT, "samples", "realcorpus_v1_records", "tb_pairs_rhino.jsonl")  # written by tools/tb/tb_pair_rhino.py compare --records


# operations on which Rhino and the kernel differ, looked at by hand (tools/rhino/rhino_pairprobe.py, tools/tb/tb_pair_point.cpp): whose error it is
PAIRS_LOOKED_AT = {
    ("abc/00000047_1a67c6032bbd479492910b39_step_001", 1, 9, "union"): {
        "whose": "rhino",
        "finding": "(a) and (b) agree (one solid, the volume within 3.4e-7 and 5.0e-8); of 3456 points one differs: (-9.902640907599, -99.424980924869, -19.085959463195) mm, 0.02116 mm off a face of solid 9. "
                   "Rhino's IsPointInside says it is in solid 9 at the tolerance 0.001 only - not at 0.0001, 0.00001, 0.01 -, and not in the kernel's result nor in Rhino's own union at any of the four. "
                   "Half lines from the point in three directions cross solid 9 (and the result, and Rhino's union) 2, 0 and 0 times: the point is outside solid 9. One answer of IsPointInside is wrong; the result is not. "
                   "(The kernel's own tbPointInSolid refuses this point for solid 9 and for the result: a search ran out of its budget.)"},
    ("abc/00000232_5e5904b362dd41179fc77b86_step_000", 7, 8, "difference"): {
        "whose": "rhino",
        "finding": "(a) and (b) agree (one solid, the volume within 3.9e-14); of 2372 points 5 differ, all on one vertical line x = -7.78668, y = 3.94721 mm, 0.064 mm off a face of the result: Rhino's IsPointInside says not in solid 7, in solid 8, and in the result of 7 - 8 (which cannot be). The kernel: not in 7, in 8, not in the result. The kernel's exact tbPointInSolid (tools/tb/tb_pair_point.cpp) answers these points consistently with the operation; Rhino's three IsPointInside answers contradict each other. Not probed further inside Rhino (other tolerances, half lines)."},
    ("abc/00000232_5e5904b362dd41179fc77b86_step_000", 7, 9, "difference"): {
        "whose": "rhino",
        "finding": "(a) and (b) agree (one solid, the volume within 5.3e-14); of 2484 points 7 differ, on two vertical lines 0.064 mm off faces of the result: Rhino's IsPointInside says in the result of 7 - 9 at points it says are not in 7 (4 points) or in 9 (3 points). The kernel: not in the result at the points tried (one of each line and a second of one). The kernel's exact tbPointInSolid (tools/tb/tb_pair_point.cpp) answers these points consistently with the operation; Rhino's three IsPointInside answers contradict each other. Not probed further inside Rhino (other tolerances, half lines)."},
    ("abc/00000232_5e5904b362dd41179fc77b86_step_000", 12, 14, "union"): {
        "whose": "rhino",
        "finding": "(a) and (b) agree (one solid, the volume within 2.1e-11 and 2.7e-12); of 2264 points one differs: (7.995026, 0.005372, -1.267505) mm. Rhino's IsPointInside says in solid 12 and not in the union of 12 and 14 (which cannot be). The kernel: in 12, not in 14, in the result. The kernel's exact tbPointInSolid (tools/tb/tb_pair_point.cpp) answers these points consistently with the operation; Rhino's three IsPointInside answers contradict each other. Not probed further inside Rhino (other tolerances, half lines)."},
    ("abc/00000487_a7d0c851b5f24a97a7cac950_step_004", 6, 8, "union"): {
        "whose": "rhino",
        "finding": "(a) and (b) agree (one solid, the volume within 1.6e-8); of 2776 points one differs: (3.964066, -125.091987, 47.465598) mm. Rhino's IsPointInside says in the union at a point it says is in neither solid (which cannot be). The kernel: in neither, not in the result. The kernel's exact tbPointInSolid (tools/tb/tb_pair_point.cpp) answers these points consistently with the operation; Rhino's three IsPointInside answers contradict each other. Not probed further inside Rhino (other tolerances, half lines)."},
    ("abc/00000232_5e5904b362dd41179fc77b86_step_000", 7, 10, "difference"): {
        "whose": "rhino",
        "finding": "Solid 10 lies inside solid 7: the kernel's result is solid 7 with a void (two shells), its volume |7| - |10| within 8.3e-15, and Rhino reads the kernel's file with the same volume (5.7e-14); the points agree (2447, none differs). Rhino's own BooleanDifference returns an empty list (the surfaces of the two do not meet): Rhino gave no result, not another result."},
    ("abc/00000232_5e5904b362dd41179fc77b86_step_000", 7, 11, "difference"): {
        "whose": "rhino",
        "finding": "Solid 11 lies inside solid 7: the kernel's result is solid 7 with a void (two shells), its volume |7| - |11| within 2.9e-15, and Rhino reads the kernel's file with the same volume (6.7e-14); the points agree (2367, none differs). Rhino's own BooleanDifference returns an empty list (the surfaces of the two do not meet): Rhino gave no result, not another result."},
}


def pair_file_id(path):
    """abc/files/00000014/00000014_..._step_000.step (the records of tools/tb/tb_bool_corpus.py) -> the id of the manifest"""
    p = path.replace("\\", "/").split("/")
    return p[0] + "/" + os.path.splitext(p[-1])[0]


def cmd_pairs(args):
    """the records of tools/tb/tb_bool_corpus.py --mode pairs in a form that can be published: no path of this machine"""
    if not args.records: sys.exit("usage: realcorpus_run.py pairs --records <tb_pairs.jsonl of tools/tb/tb_bool_corpus.py --mode pairs>")
    ids = {e["id"] for e in manifest()["files"]}; n = 0
    with open(PAIRS, "w", encoding="utf-8", newline="\n") as f:
        for r in read_jsonl(args.records):
            if "k2" not in r: continue
            fid = pair_file_id(r["file"])
            if fid not in ids: sys.exit("not a file of the manifest: " + r["file"])
            o = {"file": fid, "k": r["k"], "k2": r["k2"], "op": OPS[r["op"]], "status": r["status"]}
            if r["status"] == "refused" or r["status"] == "error": o["stage"] = r.get("stage"); o["why"] = " ".join((r.get("why") or "").split())[:600]
            for key, src in (("volume_a", "solid"), ("volume_b", "solid2"), ("volume", "result")):
                if src in r: o[key] = r[src]["volume"]; o["faces" + key[6:]] = r[src]["faces"]
            for key in ("via0", "via1", "contact", "seconds", "wall"):
                if key in r: o[key] = r[key]
            if ":\\" in json.dumps(o) or "/Users/" in json.dumps(o): sys.exit("a path of this machine in a record: " + json.dumps(o)[:300])
            f.write(json.dumps(o) + "\n"); n += 1
    print("%d records -> %s" % (n, PAIRS))


def pairs_summary():
    """the Booleans of two solids of one file (both read as B-reps of trimmed faces), and what Rhino says of the solved ones.
    -> (the entry of realmodels.json, the row of the dashboard) or (None, None) when there are no records"""
    recs = read_jsonl(PAIRS)
    if not recs: return None, None
    st = {}
    for r in recs: st[r["status"]] = st.get(r["status"], 0) + 1
    ref = {}
    for r in recs:
        if r["status"] != "refused": continue
        e = ref.setdefault(norm_reason(r.get("stage"), r.get("why")), {"count": 0, "example": "%s solids %d and %d, %s" % (r["file"], r["k"], r["k2"], r["op"])}); e["count"] += 1
    secs = sorted(r["seconds"] for r in recs if r["status"] == "solved" and "seconds" in r)
    out = {"what": "every two solids of one file that were both read as B-reps of trimmed faces (tools/tb/tb_bool_corpus.py --mode pairs: tbBoolean of tb_boolean.hpp; union, intersection, difference; 90 s on the clock an operation). The files are the ABC files of the corpus in which at least two solids are read that way.",
           "records": "samples/realcorpus_v1_records/tb_pairs.jsonl", "operations": len(recs), "pairs": len({(r["file"], r["k"], r["k2"]) for r in recs}), "files": len({r["file"] for r in recs}),
           "solved": st.get("solved", 0), "refused": st.get("refused", 0), "timeout": st.get("timeout", 0), "other": sum(v for k, v in st.items() if k not in ("solved", "refused", "timeout")), "by_outcome": dict(sorted(st.items(), key=lambda kv: -kv[1])),
           "pass_percent": None if not recs else round(100.0 * st.get("solved", 0) / len(recs), 1),
           "solved_with_an_empty_result": sum(1 for r in recs if r["status"] == "solved" and r.get("faces") == 0),
           "seconds_of_solved": None if not secs else {"median": secs[len(secs) // 2], "p90": secs[(9 * len(secs)) // 10], "max": secs[-1]},
           "refusals": ranked(ref)}
    rh = read_jsonl(PAIRS_RHINO); row_rh = (None, None)
    if rh:
        solved = {(r["file"], r["k"], r["k2"], r["op"]) for r in recs if r["status"] == "solved"}
        rh = [r for r in rh if (r["file"], r["k"], r["k2"], r["op"]) in solved]

        def by(col):
            c = {}
            for r in rh: c[r[col][0]] = c.get(r[col][0], 0) + 1
            return dict(sorted(c.items(), key=lambda kv: -kv[1]))
        differ = [r for r in rh if r["verdict"] == "DIFFER"]; looked = lambda r: PAIRS_LOOKED_AT.get((r["file"], r["k"], r["k2"], r["op"]), {})
        no_answer = [r for r in rh if r["verdict"] == "not judged"]
        out["rhino"] = {"what": "the solved operations judged by Rhino 8 (tools/tb/tb_pair_rhino.py; the two solids and the kernel's result written as STEP files): (a) the kernel's file read by Rhino - as many valid closed solids as written, the same volume; (b) Rhino's own Boolean of the two solids - the number of solids and the volume; (c) points - in the kernel's result exactly when Rhino's IsPointInside on the two solids says so. 'differ': one of the three contradicts the kernel's result. 'confirmed': none contradicts and at least one of (a), (b), (c) gave an answer.",
                        "records": "samples/realcorpus_v1_records/tb_pairs_rhino.jsonl", "solved_operations": len(solved), "judged": len(rh), "not_sent_to_rhino": len(solved) - len(rh),
                        "confirmed": sum(1 for r in rh if r["verdict"] == "confirmed"), "differ": len(differ), "differ_and_found_to_be_rhinos_error": sum(1 for r in differ if looked(r).get("whose") == "rhino"),
                        "differ_and_found_to_be_the_kernels_error": sum(1 for r in differ if looked(r).get("whose") == "kernel"), "differ_and_not_looked_at": sum(1 for r in differ if not looked(r)), "rhino_gave_no_answer_at_all": len(no_answer),
                        "a_the_kernels_file_in_rhino": by("a"), "b_rhinos_own_boolean": by("b"), "c_points": by("c"),
                        "points_asked": sum(r.get("points_agree", 0) + r.get("points_differ", 0) for r in rh), "points_that_differ": sum(r.get("points_differ", 0) for r in rh),
                        "differ_list": [dict({k: r[k] for k in ("file", "k", "k2", "op", "a", "b", "c")}, looked_at_by_hand=looked(r) or None) for r in differ]}
        row_rh = (len(rh), out["rhino"]["confirmed"] + out["rhino"]["differ_and_found_to_be_rhinos_error"])
    row = {"cat": "all_pairs_tb", "source": "全体", "name": "4. 同じファイルの 2 立体どうしの演算（TB で読んだ立体、演算単位、1 演算 90 秒）", "operations": len(recs), "passed": out["solved"], "pass_percent": out["pass_percent"],
           "wrong_answers": None if "rhino" not in out else out["rhino"]["differ"] - out["rhino"]["differ_and_found_to_be_rhinos_error"], "timeouts": out["timeout"], "refused": out["refused"], "crashed": out["other"], "partly": None, "compared_with_rhino": row_rh[0], "agree_with_rhino": row_rh[1]}
    return out, row


def cmd_merge(args):
    man = manifest(); files = man["files"]
    K = {(r["file"], r["step"], r["k"], r["arg"]): r for r in read_jsonl(KERNEL)}
    RH = {r["file"]: r for r in read_jsonl(RHINO)}
    rows = []; wrong = []; crashes = []; timeouts = []; memory = []
    ref = {"read": {}, "cut": {}, "bool": {}, "tbread": {}, "tbcut": {}, "tbbool": {}}
    tb_unverified = []   # steps on trimmed faces that were solved (every result proved closed by tbCheck) but whose volumes are not known well enough to check the identity
    tb_all = {"read": [], "cut": [], "bool": []}   # (corpus, status-with-verdict, seconds) of the steps on trimmed faces
    tb_lone = []    # solids read as trimmed faces that Rhino has no solid for (Rhino brought in fewer solids than the file has)
    tb_rhino = []   # (corpus, file, k, relative difference, part of the bound) of the solids read as trimmed faces
    ops = {"cut": [], "bool": []}   # (corpus, status-with-verdict)
    rhino_cmp = []; weak_cmp = []

    def refusal(stage_name, rec, example):
        key = norm_reason(rec.get("stage"), rec.get("reason"))
        e = ref[stage_name].setdefault(key, {"count": 0, "example": example})
        e["count"] += 1

    def note(rec, what):
        s = rec.get("status")
        if s == "timeout": timeouts.append(what)
        elif s == "crashed": crashes.append({"what": what, "signal": rec.get("signal"), "tail": (rec.get("tail") or "")[-200:]})
        elif s in ("memory", "error"): memory.append({"what": what, "status": s, "reason": rec.get("reason")})

    for e in files:
        fid = e["id"]; corpus = "abc" if e["archive"] == "abc" else "nist"
        row = {"file": fid, "c": corpus, "kb": round(e["bytes"] / 1000)}
        c = K.get((fid, "count", -1, -1))
        if c is None:
            row["read"] = "not run"; rows.append(row); continue
        solids = []
        if c.get("status") != "ok":
            row["read"] = {"refused": "refused", "timeout": "timeout", "crashed": "crashed"}.get(c.get("status"), c.get("status"))
            row["n"] = 0
            if c.get("status") == "refused":
                refusal("read", c, fid); row["why"] = norm_reason(c.get("stage"), c.get("reason"))
            note(c, fid + " (parsing)")
        else:
            n = c["solids"]; row["n"] = n
            st = []
            for k in range(min(n, MAX_SOLIDS_READ)):
                r = K.get((fid, "read", k, -1))
                if r is None:
                    st.append("not run"); continue
                s = r.get("status")
                if s == "read" and ("volume" not in r or r.get("closed") is False):
                    s = "unmeasured" if "volume" not in r else "read, not closed"
                st.append(s)
                if s == "read":
                    solids.append((k, r))
                elif s == "refused":
                    refusal("read", r, "%s solid %d" % (fid, k))
                    row.setdefault("why", norm_reason(r.get("stage"), r.get("reason")))
                elif s == "read, not closed":
                    wrong.append({"file": fid, "solid": k, "stage": "read", "what": "the solid taken in is not closed", "evidence": "kernel (its own check)"})
                note(r, "%s solid %d (reading)" % (fid, k))
            row["n_read"] = len(solids)
            if n > MAX_SOLIDS_READ: row["n_not_tried"] = n - MAX_SOLIDS_READ
            if all(s == "read" for s in st) and n <= MAX_SOLIDS_READ: row["read"] = "read"
            elif solids: row["read"] = "partly"
            elif any(s == "timeout" for s in st): row["read"] = "timeout"
            elif any(s in ("crashed", "memory", "error") for s in st): row["read"] = "crashed"
            else: row["read"] = "refused"
            if solids:
                row["vol"] = [r["volume"] for _, r in solids]; row["faces"] = sum(r["faces"] for _, r in solids)
                row["way"] = sorted({r["way"] for _, r in solids}); row["read_s"] = round(sum(r.get("seconds", 0) for _, r in solids), 3)
        # ---- stage 2 and 3
        cut = []; boo = []
        for k, r in solids[:MAX_SOLIDS_OPS]:
            vA = r["volume"]
            for a in range(3):
                x = K.get((fid, "cut", k, a)); what = "%s solid %d cut %s" % (fid, k, AXES[a])
                if x is None:
                    cut.append("not run"); continue
                s = x.get("status")
                if s == "solved":
                    if "below" not in x or "above" not in x:
                        s = "unmeasured"
                    else:
                        res = x["below"]["volume"] + x["above"]["volume"] - vA
                        if abs(res) > IDENT_REL * abs(vA) or not x["below"]["closed"] or not x["above"]["closed"]:
                            s = "WRONG"
                            wrong.append({"file": fid, "solid": k, "stage": "cut " + AXES[a], "what": "the two parts do not add up to the solid, or a part is not closed", "volume_solid": vA, "below": x["below"], "above": x["above"], "residual": res, "evidence": "kernel (its own identity)"})
                elif s == "refused":
                    refusal("cut", x, what)
                note(x, what)
                cut.append(s); ops["cut"].append((corpus, s, x.get("seconds")))
            b = [K.get((fid, "bool", k, o)) for o in range(3)]
            v = [x["result"]["volume"] if x and x.get("status") == "solved" and "result" in x else None for x in b]
            vB = next((x["volume_box"] for x in b if x and "volume_box" in x), None)
            bad = [False, False, False]
            if vB is not None:
                tolv = IDENT_REL * (abs(vA) + vB)
                if v[0] is not None and v[1] is not None and abs(v[0] + v[1] - vA - vB) > tolv: bad[0] = bad[1] = True
                if v[1] is not None and v[2] is not None and abs(vA - v[1] - v[2]) > tolv: bad[1] = bad[2] = True
            for o in range(3):
                x = b[o]; what = "%s solid %d %s" % (fid, k, OPS[o])
                if x is None:
                    boo.append("not run"); continue
                s = x.get("status")
                if s == "solved":
                    if "result" not in x: s = "unmeasured"
                    elif bad[o] or not x["result"]["closed"]: s = "WRONG?" if x["result"]["closed"] else "WRONG"
                elif s == "refused":
                    refusal("bool", x, what)
                note(x, what)
                boo.append(s); ops["bool"].append((corpus, s, x.get("seconds")))
            if any(bad) or any(x and x.get("status") == "solved" and "result" in x and not x["result"]["closed"] for x in b):
                wrong.append({"file": fid, "solid": k, "stage": "boolean with a box", "what": "an identity fails (U + I = A + B, A - I = D) or a result is not closed", "volume_solid": vA, "volume_box": vB,
                              "union": v[0], "intersection": v[1], "difference": v[2], "residual U+I-A-B": None if v[0] is None or v[1] is None or vB is None else v[0] + v[1] - vA - vB,
                              "residual A-I-D": None if v[1] is None or v[2] is None else vA - v[1] - v[2], "closed": [None if not x or "result" not in x else x["result"]["closed"] for x in b],
                              "evidence": "kernel (its own identities; which of the three results is the wrong one is not decided)"})
        if cut: row["cut"] = cut
        if boo: row["bool"] = boo
        # ---- the same three stages on B-reps of trimmed faces (tbread / tbcut / tbbool), for the solids `read` did not take in
        tbs = []; tb_tried = 0
        if c.get("status") == "ok":
            st2 = []
            for k in range(min(c["solids"], MAX_SOLIDS_READ)):
                r0 = K.get((fid, "read", k, -1)); s0 = (r0 or {}).get("status")
                if s0 == "read" and "volume" in r0 and r0.get("closed") is not False:
                    st2.append("read"); continue
                t = K.get((fid, "tbread", k, -1))
                if t is None:
                    st2.append(s0 or "not run"); continue
                tb_tried += 1; s = t.get("status")
                if s == "read" and "volume" not in t: s = "unmeasured"
                tb_all["read"].append((corpus, s, t.get("seconds")))
                if s == "read":
                    tbs.append((k, t)); st2.append("read")
                else:
                    st2.append(s0 if s == "refused" else s)
                    if s == "refused": refusal("tbread", t, "%s solid %d" % (fid, k))
                    note(t, "%s solid %d (reading as trimmed faces)" % (fid, k))
            if tb_tried:
                row["tb_tried"] = tb_tried; row["tb_n_read"] = len(tbs)
            if tbs:
                row["tb_k"] = [k for k, _ in tbs]; row["tb_vol"] = [t["volume"] for _, t in tbs]; row["tb_way"] = sorted({t["way"] for _, t in tbs})
            n = c["solids"]
            if all(x == "read" for x in st2) and n <= MAX_SOLIDS_READ and st2: row["read_tb"] = "read"
            elif any(x == "read" for x in st2): row["read_tb"] = "partly"
            else: row["read_tb"] = row["read"]
        else:
            row["read_tb"] = row["read"]
        tcut = []; tboo = []
        for k, t in tbs[:MAX_SOLIDS_OPS]:
            vA = t["volume"]
            for a in range(3):
                x = K.get((fid, "tbcut", k, a)); what = "%s solid %d cut %s (trimmed faces)" % (fid, k, AXES[a])
                if x is None:
                    tcut.append("not run"); continue
                s = x.get("status")
                if s == "solved":
                    if "below" not in x or "above" not in x:
                        s = "unmeasured"
                    else:
                        # (the volume of a B-rep of trimmed faces is a number in doubles with its own measure of error: the
                        #  spread of the fluxes seen along x, y and z. "closed" in the record is only that spread <= 1e-6 of the
                        #  volume - every result is proved closed by tbCheck before it is returned. A residual beyond the
                        #  identity's bound AND beyond three times the spreads: wrong. Within the spreads but beyond the bound,
                        #  or a spread too large: solved, but not verified by the volumes.)
                        res = x["below"]["volume"] + x["above"]["volume"] - vA
                        sp = (t.get("volume_spread") or 0.0) + (x["below"].get("volume_spread") or 0.0) + (x["above"].get("volume_spread") or 0.0)
                        if abs(res) > IDENT_REL * abs(vA) + 3 * sp:
                            s = "WRONG"
                            wrong.append({"file": fid, "solid": k, "stage": "tbcut " + AXES[a], "what": "the two parts do not add up to the solid (B-rep of trimmed faces)", "volume_solid": vA, "below": x["below"], "above": x["above"], "residual": res, "spreads": sp, "evidence": "kernel (its own identity)"})
                        elif abs(res) > IDENT_REL * abs(vA) or not x["below"]["closed"] or not x["above"]["closed"]:
                            s = "unverified"
                            tb_unverified.append({"file": fid, "solid": k, "stage": "tbcut " + AXES[a], "what": "solved, but the volumes are not known well enough to check that the two parts add up to the solid", "volume_solid": vA, "volume_spread_solid": t.get("volume_spread"), "below": x["below"], "above": x["above"], "residual": res, "relative_residual": abs(res) / abs(vA) if vA else None, "spreads": sp})
                elif s == "refused":
                    refusal("tbcut", x, what)
                note(x, what)
                tcut.append(s); tb_all["cut"].append((corpus, s, x.get("seconds")))
            b = [K.get((fid, "tbbool", k, o)) for o in range(3)]
            v = [x["result"]["volume"] if x and x.get("status") == "solved" and "result" in x else None for x in b]
            vB = next((x["volume_box"] for x in b if x and "volume_box" in x), None)
            bad = [False, False, False]; unv = [False, False, False]
            sps = [(x["result"].get("volume_spread") or 0.0) if x and x.get("status") == "solved" and "result" in x else 0.0 for x in b]; spA = t.get("volume_spread") or 0.0
            if vB is not None:
                tolv = IDENT_REL * (abs(vA) + vB)
                if v[0] is not None and v[1] is not None:
                    d = abs(v[0] + v[1] - vA - vB)
                    if d > tolv + 3 * (spA + sps[0] + sps[1]): bad[0] = bad[1] = True
                    elif d > tolv: unv[0] = unv[1] = True
                if v[1] is not None and v[2] is not None:
                    d = abs(vA - v[1] - v[2])
                    if d > tolv + 3 * (spA + sps[1] + sps[2]): bad[1] = bad[2] = True
                    elif d > tolv: unv[1] = unv[2] = True
            for o in range(3):
                x = b[o]; what = "%s solid %d %s (trimmed faces)" % (fid, k, OPS[o])
                if x is None:
                    tboo.append("not run"); continue
                s = x.get("status")
                if s == "solved":
                    if "result" not in x: s = "unmeasured"
                    elif bad[o]: s = "WRONG?"
                    elif unv[o] or not x["result"]["closed"]:
                        s = "unverified"
                        tb_unverified.append({"file": fid, "solid": k, "stage": "tbbool " + OPS[o], "what": "solved, but the volumes are not known well enough to check the identities", "volume_solid": vA, "volume_spread_solid": spA, "volume_box": vB, "result": x["result"]})
                elif s == "refused":
                    refusal("tbbool", x, what)
                note(x, what)
                tboo.append(s); tb_all["bool"].append((corpus, s, x.get("seconds")))
            if any(bad):
                wrong.append({"file": fid, "solid": k, "stage": "tbbool (boolean with a box, trimmed faces)", "what": "an identity fails (U + I = A + B, A - I = D) beyond the spreads of the volumes", "volume_solid": vA, "volume_box": vB,
                              "union": v[0], "intersection": v[1], "difference": v[2], "residual U+I-A-B": None if v[0] is None or v[1] is None or vB is None else v[0] + v[1] - vA - vB,
                              "residual A-I-D": None if v[1] is None or v[2] is None else vA - v[1] - v[2], "evidence": "kernel (its own identities; which of the three results is the wrong one is not decided)"})
        if tcut: row["tb_cut"] = tcut
        if tboo: row["tb_bool"] = tboo
        # ---- Rhino: the independent judge of stage 1
        R = RH.get(fid)
        if R is None:
            row["rhino"] = "not run"
        elif "error" in R:
            row["rhino"] = "failed"; row["rhino_error"] = R["error"][:120]
        else:
            br = R.get("breps", []); closed = rhino_closed(br)
            row["r_n"] = R.get("count", len(br)); row["r_closed"] = len(closed); row["r_units"] = R.get("units")
            if not br: row["rhino"] = "no brep"
            elif len(closed) == R.get("count", len(br)): row["rhino"] = "closed solids"
            elif closed: row["rhino"] = "some closed"
            else: row["rhino"] = "none closed"
            if closed: row["r_vol"] = [x["volume"] for x in closed]
            if solids:
                if (row["read"] != "read" or row["rhino"] != "closed solids" or len(closed) != len(solids)) and len(closed) >= len(solids):
                    # the weaker comparison: every solid read here has a closed Rhino solid of its volume
                    verdict, worst, worst_of_bound, u, how, rvu = compare_with_rhino(local_path(e), [r["volume"] for _, r in solids], closed, R, max(r.get("tol", READ_TOL) for _, r in solids), nearest=True)
                    row["mm_per_unit"] = u; row["rel"] = worst; row["of_bound"] = round(worst_of_bound, 4); row["cmp"] = verdict + " (nearest match)"
                    if verdict != "agree":
                        wrong.append({"file": fid, "stage": "read", "what": "a solid read has no closed solid of its volume among Rhino's solids of the file (nearest match, beyond the bound)", "kernel_volumes": sorted(r["volume"] for _, r in solids), "rhino_volumes_matched_in_file_units": rvu,
                                      "rhino_volumes_all_in_file_units": sorted(x["volume"] / u ** 3 for x in closed), "relative_difference": worst, "times_the_bound": worst_of_bound, "mm_per_unit_of_file": u, "evidence": "undecided by the numbers alone; see docs/REALCORPUS.md"})
                    weak_cmp.append((corpus, verdict, worst))
                elif row["rhino"] != "closed solids" or len(closed) != len(solids): row["cmp"] = "not compared: Rhino has fewer closed valid solids (%d) than were read here (%d)" % (len(closed), len(solids))
                else:
                    verdict, worst, worst_of_bound, u, how, rvu = compare_with_rhino(local_path(e), [r["volume"] for _, r in solids], closed, R, max(r.get("tol", READ_TOL) for _, r in solids))
                    row["mm_per_unit"] = u; row["rel"] = worst; row["of_bound"] = round(worst_of_bound, 4); row["cmp"] = verdict
                    if how != "declared": row["unit_how"] = how
                    if verdict != "agree":
                        wrong.append({"file": fid, "stage": "read", "what": "the volume of the solid read differs from Rhino's beyond the bound", "kernel_volumes": sorted(r["volume"] for _, r in solids), "rhino_volumes_in_file_units": rvu,
                                      "relative_difference": worst, "times_the_bound": worst_of_bound, "mm_per_unit_of_file": u, "unit_found": how, "rhino_tolerance_mm": R.get("tol"),
                                      "evidence": "undecided by the numbers alone (two readers disagree); see docs/REALCORPUS.md for what was looked at"})
                    rhino_cmp.append((corpus, row["cmp"], worst))
            # the solids read as trimmed faces: all solids read of the file (either way) against Rhino's closed solids -
            # by sorted volume when the numbers are the same, else each against the nearest that is not used yet;
            # what is recorded is how far the solids read as trimmed faces are from theirs
            if tbs and closed and len(closed) >= len(solids) + len(tbs):
                allv = [(r["volume"], None, r.get("tol", READ_TOL)) for _, r in solids] + [(t["volume"], k, t.get("tol", 0.0)) for k, t in tbs]
                u, how = scale_to_rhino(local_path(e), sum(x["volume"] for x in closed) / sum(a for a, _, _ in allv) if sum(a for a, _, _ in allv) > 0 else None)
                rv = sorted(closed, key=lambda x: x["volume"]); pairs = []
                # (by sorted volume only when the file, Rhino and the solids read here are the same number of solids;
                #  else the nearest pairs first, each solid used once)
                whole = len(rv) == len(allv) == c["solids"] == R.get("count", len(br))
                if whole:
                    pairs = list(zip(sorted(allv), rv))
                else:
                    cand = sorted(((abs(y["volume"] / u ** 3 - a[0]) / max(abs(a[0]), abs(y["volume"] / u ** 3), 1e-300), i, j) for i, a in enumerate(allv) for j, y in enumerate(rv)))
                    ui = set(); uj = set()
                    for _, i, j in cand:
                        if i in ui or j in uj: continue
                        ui.add(i); uj.add(j); pairs.append((allv[i], rv[j]))
                # Rhino brought in fewer solids than the file has: a solid read here may be one Rhino does not have
                fewer = R.get("count", len(br)) < c["solids"] or len(closed) < c["solids"]
                worst_tb = 0.0; verdict = "agree"; lone = 0
                for (a, k, tol), x in pairs:
                    if k is None:
                        continue
                    xv = x["volume"] / u ** 3; xa = x.get("area", 0.0) / u ** 2
                    bound = (R.get("tol", 0.001) / u + tol) * xa + x.get("volume_err", 0.0) / u ** 3 + REL_QUAD * abs(a)
                    rel = abs(a - xv) / max(abs(a), abs(xv), 1e-300)
                    if abs(a - xv) > bound and fewer and not whole:
                        lone += 1; tb_lone.append({"corpus": corpus, "file": fid, "solid": k, "kernel_volume": a, "solids_in_file": c["solids"], "rhino_solids": R.get("count", len(br)), "rhino_closed": len(closed), "nearest_rhino_volume_left_in_file_units": xv})
                        continue
                    worst_tb = max(worst_tb, rel)
                    tb_rhino.append((corpus, fid, k, rel, abs(a - xv) / bound if bound > 0 else 1e300, whole))
                    if abs(a - xv) > bound:
                        verdict = "DISAGREE"
                        wrong.append({"file": fid, "solid": k, "stage": "tbread", "what": "the volume of a solid read as a B-rep of trimmed faces differs from the volume of Rhino's solid beyond the bound (%s)" % ("matched by sorted volume" if whole else "nearest match"),
                                      "kernel_volume": a, "rhino_volume_in_file_units": xv, "relative_difference": rel, "times_the_bound": abs(a - xv) / bound if bound > 0 else None, "mm_per_unit_of_file": u, "evidence": "undecided by the numbers alone"})
                row["tb_cmp"] = verdict + ("" if whole else " (nearest match)") + ("; %d with no solid of its volume in Rhino, which has fewer solids than the file" % lone if lone else ""); row["tb_rel"] = worst_tb
            elif tbs:
                row["tb_cmp"] = "not compared: Rhino has fewer closed valid solids (%d) than were read here (%d)" % (len(closed), len(solids) + len(tbs))
        rows.append(row)

    def pct(a, b):
        return None if not b else round(100.0 * a / b, 1)

    def count(xs):
        c = {}
        for x in xs: c[x] = c.get(x, 0) + 1
        return dict(sorted(c.items(), key=lambda kv: -kv[1]))

    def stage_summary(rs, corpus):
        rr = [r for r in rs if corpus in (None, r["c"])]
        s1 = count(r["read"] for r in rr)
        with_solid = [r for r in rr if r.get("n", 0) > 0]
        nsol = sum(min(r.get("n", 0), MAX_SOLIDS_READ) for r in rr); nread = sum(r.get("n_read", 0) for r in rr)
        out = {"files": len(rr), "read": {"files_read_completely": s1.get("read", 0), "pass_percent_of_all_files": pct(s1.get("read", 0), len(rr)),
                                         "files_that_hold_a_solid": len(with_solid), "pass_percent_of_files_that_hold_a_solid": pct(s1.get("read", 0), len(with_solid)),
                                         "files_by_outcome": s1, "solids_tried": nsol, "solids_read": nread, "pass_percent_of_solids": pct(nread, nsol),
                                         "solids_not_tried_beyond_the_first_%d_of_a_file" % MAX_SOLIDS_READ: sum(r.get("n_not_tried", 0) for r in rr),
                                         "ways": count(w for r in rr for w in r.get("way", []))}}
        for key in ("cut", "bool"):
            xs = [s for c, s, _ in ops[key] if corpus in (None, c)]
            secs = [t for c, s, t in ops[key] if corpus in (None, c) and s == "solved" and t is not None]
            out[key] = {"operations": len(xs), "solved_and_identities_hold": xs.count("solved"), "pass_percent": pct(xs.count("solved"), len(xs)), "by_outcome": count(xs),
                        "seconds_median_solved": None if not secs else round(statistics.median(secs), 3),
                        "files_where_every_operation_passed": sum(1 for r in rr if r.get(key) and all(s == "solved" for s in r[key])),
                        "files_with_operations": sum(1 for r in rr if r.get(key))}
        cm = [(v, rel) for c, v, rel in rhino_cmp if corpus in (None, c)]
        rels = sorted(rel for v, rel in cm if v == "agree")
        out["rhino"] = {"files_imported": sum(1 for r in rr if r.get("rhino") not in (None, "not run", "failed")), "import_failed_or_no_answer": sum(1 for r in rr if r.get("rhino") == "failed"), "not_run": sum(1 for r in rr if r.get("rhino") == "not run"),
                        "rhino_outcome": count(r.get("rhino") for r in rr),
                        "files_read_here_and_compared": len(cm), "verdicts": count(v for v, _ in cm),
                        "weaker_comparison_where_only_some_solids_were_read_or_the_numbers_of_solids_differ": {"what": "every solid read here against the closed Rhino solid of the same file nearest in volume (each used once); it can miss a wrong volume that happens to be near another solid's, and cannot invent a disagreement",
                                                                                                             "files": len([1 for c, v, _ in weak_cmp if corpus in (None, c)]), "verdicts": count(v for c, v, _ in weak_cmp if corpus in (None, c)),
                                                                                                             "relative_difference_of_agreeing": dist([w for c, v, w in weak_cmp if corpus in (None, c) and v == "agree"])},
                        "files_read_here_not_compared": count(r["cmp"] for r in rr if str(r.get("cmp", "")).startswith("not compared")),
                        "relative_difference_of_agreeing": dist(rels),
                        "kernel_refused_but_rhino_has_closed_solids": sum(1 for r in rr if r["read"] in ("refused", "timeout", "crashed") and r.get("rhino") == "closed solids"),
                        "kernel_read_but_rhino_has_no_closed_solid": sum(1 for r in rr if r["read"] in ("read", "partly") and r.get("rhino") in ("none closed", "no brep"))}
        # ---- with the solids read as B-reps of trimmed faces added (new keys only; everything above is as it was)
        nread_tb = sum(r.get("tb_n_read", 0) for r in rr); s1t = count(r.get("read_tb", r["read"]) for r in rr)
        tb = {"what": "the solids that stage 1 refused or did not end, read as B-reps of trimmed faces (tb_any.hpp: tbread), and the first %d of a file that were read so cut (tbcut) and combined with the box (tbbool). The steps so far are not changed by this." % MAX_SOLIDS_OPS,
              "read": {"solids_tried_as_trimmed_faces": sum(r.get("tb_tried", 0) for r in rr), "solids_read_as_trimmed_faces": nread_tb, "by_way": count(w for r in rr for w in r.get("tb_way", [])),
                       "by_outcome": count(s for c, s, _ in tb_all["read"] if corpus in (None, c)),
                       "solids_read_so_far": nread, "solids_read_with_trimmed_faces": nread + nread_tb, "pass_percent_of_solids_so_far": pct(nread, nsol), "pass_percent_of_solids_with_trimmed_faces": pct(nread + nread_tb, nsol),
                       "files_read_completely_so_far": s1.get("read", 0), "files_read_completely_with_trimmed_faces": s1t.get("read", 0),
                       "pass_percent_of_all_files_so_far": pct(s1.get("read", 0), len(rr)), "pass_percent_of_all_files_with_trimmed_faces": pct(s1t.get("read", 0), len(rr)), "files_by_outcome_with_trimmed_faces": s1t}}
        for key in ("cut", "bool"):
            xs = [s for c, s, _ in tb_all[key] if corpus in (None, c)]
            secs = [t for c, s, t in tb_all[key] if corpus in (None, c) and s == "solved" and t is not None]
            tb[key] = {"operations": len(xs), "solved_and_identities_hold": xs.count("solved"), "pass_percent": pct(xs.count("solved"), len(xs)), "by_outcome": count(xs), "seconds_median_solved": None if not secs else round(statistics.median(secs), 3)}
        tr = [x for x in tb_rhino if corpus in (None, x[0])]
        tb["rhino"] = {"what": "every solid read as trimmed faces against Rhino's closed solid of the same file (all solids read of the file matched by sorted volume when the numbers are the same, else by the nearest volume)",
                       "solids_compared": len(tr), "within_the_bound": sum(1 for x in tr if x[4] <= 1), "beyond_the_bound": sum(1 for x in tr if x[4] > 1), "matched_by_sorted_volume": sum(1 for x in tr if x[5]),
                       "relative_difference": dist([x[3] for x in tr]), "no_solid_of_that_volume_in_rhino_which_has_fewer_solids_than_the_file": [x for x in tb_lone if corpus in (None, x["corpus"])], "files_not_compared": sum(1 for r in rr if str(r.get("tb_cmp", "")).startswith("not compared"))}
        out["with_trimmed_faces"] = tb
        return out

    # ---- stage 1 again at other tolerances of the reader (python3 tools/corpus/realcorpus_run.py kernel --tol 1e-7): how the
    # number of files read and the distance to Rhino's volumes depend on it
    import glob
    sens = []
    for path in sorted(glob.glob(os.path.join(OUT, "read_tol_*.jsonl"))):
        name = os.path.basename(path)[9:-6]; rule = name.startswith("rel:")  # rel:1e-6: the rule of readerTolerance (step.hpp); the tolerance of each solid is in its record
        tol = name if rule else float(name); T = {(r["file"], r["step"], r["k"]): r for r in read_jsonl(path)}
        nfile = 0; nsol = 0; ntried = 0; cm = []; bad = []; outcome = {}
        for e in files:
            fid = e["id"]; c = T.get((fid, "count", -1))
            if not c or c.get("status") != "ok":
                continue
            recs = [T.get((fid, "read", k)) for k in range(min(c["solids"], MAX_SOLIDS_READ))]
            ntried += len(recs)
            for r in recs:
                st = (r or {}).get("status", "not run"); outcome[st] = outcome.get(st, 0) + 1
            good = [r for r in recs if r and r.get("status") == "read" and "volume" in r and r.get("closed")]
            nsol += len(good)
            if len(good) == len(recs) and c["solids"] <= MAX_SOLIDS_READ and recs:
                nfile += 1
                R = RH.get(fid)
                if R and "error" not in R:
                    br = R.get("breps", []); closed = rhino_closed(br)
                    if br and len(closed) == R.get("count", len(br)) == len(good):
                        verdict, worst, wob, u, how, rvu = compare_with_rhino(local_path(e), [r["volume"] for r in good], closed, R, max(r.get("tol", 0.0) for r in good) if rule else tol)
                        cm.append((verdict, worst))
                        if verdict != "agree": bad.append({"file": fid, "relative_difference": worst, "times_the_bound": wob, "kernel_volumes": sorted(r["volume"] for r in good), "rhino_volumes_in_file_units": rvu})
        sens.append({"tolerance": tol, "files_read_completely": nfile, "solids_tried": ntried, "solids_read": nsol, "solids_by_outcome": outcome, "compared_with_rhino": len(cm), "agree": sum(1 for v, _ in cm if v == "agree"),
                     "relative_difference_of_all_compared": dist([w for _, w in cm]), "disagree": bad})
    sens.sort(key=lambda x: (isinstance(x["tolerance"], str), 0 if isinstance(x["tolerance"], str) else -x["tolerance"]))

    for w in wrong:
        if w["file"] in INVESTIGATED: w["evidence"] = INVESTIGATED[w["file"]]
    by_file = {}
    for r in rows:
        if r["read"] in ("refused", "partly") and "why" in r:
            x = by_file.setdefault(r["why"], {"count": 0, "example": r["file"]}); x["count"] += 1
    for r in rows:
        if "why" in r: r["why"] = r["why"][:150]

    load = os.getloadavg() if hasattr(os, "getloadavg") else None  # (Windows has no load average)
    out = {
        "meta": {
            "title": "Real-model corpus v1 (STEP files this kernel did not make)", "generated": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"),
            "machine": platform.platform() + ", " + str(os.cpu_count()) + " cores",
            "load_average": {"at_start_of_kernel_run": (open(os.path.join(OUT, "load_start.txt"), encoding="utf-8").read().strip().split("load averages:")[-1].strip() if os.path.exists(os.path.join(OUT, "load_start.txt")) else None), "at_merge": None if load is None else [round(x, 2) for x in load]},
            "rhino": args.rhino_version,
            "corpus": {"manifest": "samples/realcorpus_v1_manifest.json", "rule": man["rule"], "files": len(files), "abc_files": sum(1 for e in files if e["archive"] == "abc"), "nist_files": sum(1 for e in files if e["archive"] != "abc"),
                       "abc_skipped_by_size_limit": len(man["abc_skipped_by_size_limit"]), "abc_size_limit_bytes": ABC_MAX_BYTES, "limit_seconds": LIMIT, "read_tolerance": READ_TOL,
                       "solids_read_per_file_at_most": MAX_SOLIDS_READ, "solids_cut_and_combined_per_file_at_most": MAX_SOLIDS_OPS},
            "definitions": {
                "stage 1, read": "per solid of the file (MANIFOLD_SOLID_BREP, BREP_WITH_VOIDS, FACETED_BREP; each once, where the part is defined - not placed by the assembly): healBrep at tolerance 1e-5, then wholeNurbsSolidOfBrep, then trimmedSolidOfBrep, as tools/corpus/stepcheck.cpp does. A file counts as read when every solid in it was taken in (and the solid is closed and has a volume); 'partly' when some were. One child process per solid, 60 s of processor time.",
                "stage 2, cut": "splitByPlane (ops.hpp) of a read solid by the plane through the middle of its bounding box, at a right angle to x, y, z: 3 operations per solid. Passed: it returned two parts, both closed, whose volumes add up to the solid's within 1e-5 of it.",
                "stage 3, boolean": "boolean() of a read solid with a box: the lower-x half of the solid's bounding box, moved by 0.0371, 0.0613, 0.0457 of the box's size in x, y, z. Union, intersection, difference solid - box: 3 operations per solid. Passed: it returned a closed result and the identities it takes part in hold (U + I = A + B, A - I = D, within 1e-5 of V_A + V_B; an identity with a missing term is not checked).",
                "refused / timeout / crashed / memory": "threw BoolError or another exception (stage and text recorded, numbers taken out for grouping) / did not end within 60 s of processor time (240 s on the clock) / the child died of another signal / the child grew beyond 8 GB and was stopped.",
                "wrong": "a solid taken in that is not closed; a volume of a read solid that differs from Rhino's beyond the bound; a cut whose parts do not add up; a Boolean whose identity fails or whose result is not closed. Every one is listed in 'wrong'.",
                "rhino": "the file imported into a headless document of Rhino 8 (its tolerance and units as the import sets them); every Brep or Extrusion: valid, closed, volume, area. Compared only when the kernel read every solid of the file, Rhino has a closed valid solid for every object and the numbers of solids are the same; solids matched by sorted volume. Rhino converts the file's unit to millimetres, the kernel keeps the numbers of the file: Rhino's volume, area and tolerance are converted back with the unit the file declares. Agree: |V_kernel - V_rhino| <= (tol_rhino + 1e-5 units of the file) * area + Rhino's reported volume error + 1e-6 * V. The bound is wide on purpose: the reader replaces every surface by the simplest exact one within its tolerance (1e-5 units of the file: 0.01 mm for a file in metres), which moves the volume by up to tolerance * area; the actual differences are in rhino.relative_difference_of_agreeing.",
            },
            "not covered": "No models from practice (Rhino models of real work: not available). Solids one at a time against a plane and against a box - not solid against solid of the same file. Only the first %d solids of a file are read and the first %d of them go through stages 2 and 3. ABC files over %d bytes are left out. The cut and the Booleans have no independent judge here (only the kernel's own volume identities); Rhino judges stage 1 only." % (MAX_SOLIDS_READ, MAX_SOLIDS_OPS, ABC_MAX_BYTES),
        },
        "overall": stage_summary(rows, None),
        "by_source": {"abc": dict(stage_summary(rows, "abc"), name="ABC Dataset, chunk 0000"), "nist": dict(stage_summary(rows, "nist"), name="NIST PMI / D2MI test cases (the CAx-IF's models)")},
        "refusal_classes_of_reading": {"per solid": ranked_classes(ref["read"]), "per file (the first solid of the file that was refused)": ranked_classes(by_file)},
        "unverified_with_trimmed_faces": tb_unverified,
        "refusals_with_trimmed_faces": {"tbread": ranked(ref["tbread"]), "tbcut": ranked(ref["tbcut"]), "tbbool": ranked(ref["tbbool"])},
        "refusals": {"read, per solid": ranked(ref["read"]), "read, per file (the first solid of the file that was refused; files not read completely)": ranked(by_file), "cut": ranked(ref["cut"]), "boolean": ranked(ref["bool"])},
        "timeouts": timeouts, "crashes": crashes, "memory_or_other_errors": memory,
        "wrong": wrong,
        "kernel_findings_looked_at_by_hand": KERNEL_FINDINGS,
        "reader_tolerance_sensitivity": {"what": "stage 1 only, run again with another tolerance of the reader (units of the file); the main run uses 1e-5. Compared with Rhino under the same rule, with that tolerance in the bound.", "runs": sens},
        "rows": rows,
    }
    pairs, pairs_row = pairs_summary()
    if pairs is not None:  # (a new key before "rows"; nothing above is changed)
        out = dict([(k, v) for k, v in out.items() if k != "rows"] + [("pairs_of_one_file_with_trimmed_faces", pairs), ("rows", rows)])
    path = os.path.join(ROOT, "dashboard", "realmodels.json")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("{\n")
        for key in out:
            if key == "rows":
                f.write(' "rows": [\n' + ",\n".join("  " + json.dumps(r, separators=(",", ":")) for r in rows) + "\n ]\n")
            else:
                f.write(" " + json.dumps(key) + ": " + json.dumps(out[key], indent=1).replace("\n", "\n ") + ",\n")
        f.write("}\n")
    # ---- one row per stage, for the dashboard
    srows = []; order = 0
    for ck, cname in ((None, "全体"), ("abc", "ABC"), ("nist", "NIST（CAx-IF）")):
        s = out["overall"] if ck is None else out["by_source"][ck]
        rr = [r for r in rows if ck in (None, r["c"])]
        rd = s["read"]
        srows.append({"cat": (ck or "all") + "_read", "order": order, "source": cname, "name": "1. 読める（ファイル単位）", "operations": s["files"], "passed": rd["files_read_completely"], "pass_percent": rd["pass_percent_of_all_files"],
                      "wrong_answers": sum(1 for w in wrong if w["stage"] == "read" and any(r["file"] == w["file"] for r in rr)), "timeouts": rd["files_by_outcome"].get("timeout", 0), "refused": rd["files_by_outcome"].get("refused", 0),
                      "crashed": rd["files_by_outcome"].get("crashed", 0), "partly": rd["files_by_outcome"].get("partly", 0), "compared_with_rhino": s["rhino"]["files_read_here_and_compared"], "agree_with_rhino": s["rhino"]["verdicts"].get("agree", 0)}); order += 1
        for key, nm in (("cut", "2. 平面で切れる（演算単位）"), ("bool", "3. 箱との演算（演算単位）")):
            x = s[key]; b = x["by_outcome"]
            srows.append({"cat": (ck or "all") + "_" + key, "order": order, "source": cname, "name": nm, "operations": x["operations"], "passed": x["solved_and_identities_hold"], "pass_percent": x["pass_percent"],
                          "wrong_answers": b.get("WRONG", 0) + b.get("WRONG?", 0), "timeouts": b.get("timeout", 0), "refused": b.get("refused", 0), "crashed": b.get("crashed", 0) + b.get("memory", 0) + b.get("error", 0), "partly": None, "compared_with_rhino": None, "agree_with_rhino": None}); order += 1
    # ---- the same with the solids read as B-reps of trimmed faces added (rows of their own: "rows_tb")
    trows = []; order = 0
    for ck, cname in ((None, "全体"), ("abc", "ABC"), ("nist", "NIST（CAx-IF）")):
        s = out["overall"] if ck is None else out["by_source"][ck]; t = s["with_trimmed_faces"]; rd = t["read"]
        trows.append({"cat": (ck or "all") + "_read_solids", "order": order, "source": cname, "name": "1. 読める立体: 今までの道", "operations": s["read"]["solids_tried"], "passed": rd["solids_read_so_far"], "pass_percent": rd["pass_percent_of_solids_so_far"]}); order += 1
        trows.append({"cat": (ck or "all") + "_read_solids_tb", "order": order, "source": cname, "name": "1. 読める立体: TB を足すと", "operations": s["read"]["solids_tried"], "passed": rd["solids_read_with_trimmed_faces"], "pass_percent": rd["pass_percent_of_solids_with_trimmed_faces"]}); order += 1
        trows.append({"cat": (ck or "all") + "_read_files", "order": order, "source": cname, "name": "1. 全部読めるファイル: 今までの道", "operations": s["files"], "passed": rd["files_read_completely_so_far"], "pass_percent": rd["pass_percent_of_all_files_so_far"]}); order += 1
        trows.append({"cat": (ck or "all") + "_read_files_tb", "order": order, "source": cname, "name": "1. 全部読めるファイル: TB を足すと", "operations": s["files"], "passed": rd["files_read_completely_with_trimmed_faces"], "pass_percent": rd["pass_percent_of_all_files_with_trimmed_faces"]}); order += 1
        for key, nm in (("cut", "2. TB で読んだ立体の切断（演算単位）"), ("bool", "3. TB で読んだ立体と箱の演算（演算単位）")):
            x = t[key]; b = x["by_outcome"]
            trows.append({"cat": (ck or "all") + "_tb" + key, "order": order, "source": cname, "name": nm, "operations": x["operations"], "passed": x["solved_and_identities_hold"], "pass_percent": x["pass_percent"],
                          "wrong_answers": b.get("WRONG", 0) + b.get("WRONG?", 0), "timeouts": b.get("timeout", 0), "refused": b.get("refused", 0), "crashed": b.get("crashed", 0) + b.get("memory", 0) + b.get("error", 0), "solved_not_verified_by_volume": b.get("unverified", 0)}); order += 1
    if pairs_row is not None: srows.append(dict(pairs_row, order=len(srows)))  # (one more row, after the nine that were there)
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, cwd=ROOT).stdout.strip()
    meta = [{"label": "測った日時", "value": out["meta"]["generated"]}, {"label": "コミット（集計時）", "value": commit}, {"label": "Rhino", "value": args.rhino_version},
            {"label": "コーパス", "value": json.dumps(out["meta"]["corpus"], ensure_ascii=False, indent=1), "type": "code", "lang": "json"},
            {"label": "定義", "value": json.dumps(out["meta"]["definitions"], ensure_ascii=False, indent=1), "type": "code", "lang": "json"},
            {"label": "入っていないもの", "value": out["meta"]["not covered"]}]
    with open(os.path.join(ROOT, "dashboard", "realmodels_summary.json"), "w", encoding="utf-8", newline="\n") as f:
        f.write(json.dumps(dict({"rows": srows, "meta": meta, "rows_tb": trows}, **({} if pairs is None else {"pairs_tb": pairs})), ensure_ascii=False, indent=1))
    for r in srows:
        print("  %-14s %-28s %4s / %4s (%s%%)  wrong %s  refused %s  timeout %s  crashed %s" % (r["source"], r["name"], r["passed"], r["operations"], r["pass_percent"], r["wrong_answers"], r["refused"], r["timeouts"], r["crashed"]))
    for r in trows:
        print("  %-14s %-40s %4s / %4s (%s%%)%s" % (r["source"], r["name"], r["passed"], r["operations"], r["pass_percent"], "" if "refused" not in r else "  wrong %s  refused %s  timeout %s  crashed %s  solved but not verified by volume %s" % (r["wrong_answers"], r["refused"], r["timeouts"], r["crashed"], r.get("solved_not_verified_by_volume", 0))))
    if pairs is not None: print("  pairs of one file (trimmed faces):", json.dumps({k: v for k, v in pairs.items() if k not in ("what", "refusals", "rhino")}, ensure_ascii=False)); print("  pairs against Rhino:", json.dumps({k: v for k, v in pairs.get("rhino", {}).items() if k != "what"}, ensure_ascii=False))
    print("  trimmed faces against Rhino:", json.dumps(out["overall"]["with_trimmed_faces"]["rhino"], ensure_ascii=False))
    print("  rhino:", json.dumps(out["overall"]["rhino"], ensure_ascii=False))
    print("  wrong: %d, crashes: %d, timeouts: %d" % (len(wrong), len(crashes), len(timeouts)))
    print("written:", path)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["fetch", "select", "kernel", "rhino", "merge", "pairs"]); ap.add_argument("--records", default="")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--max", type=int, default=0)
    ap.add_argument("--only", default="")
    ap.add_argument("--stages", choices=["old", "tb", "all"], default="all", help="kernel: the steps so far, the steps on B-reps of trimmed faces, or both")
    ap.add_argument("--tol", default="", help="kernel: stage 1 only, with this tolerance of the reader (e.g. 1e-7)")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--remeasure", action="store_true", help="rhino: import again the files in which Rhino gave a closed solid no volume")
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--budget", type=int, default=240)
    ap.add_argument("--timeout", type=int, default=900)
    ap.add_argument("--rhino-version", default="Rhino 8 (8.37.26307.15002), macOS")
    a = ap.parse_args()
    if WINDOWS:  # (a console that cannot show a character must not end the run)
        sys.stdout.reconfigure(errors="replace")
    {"fetch": cmd_fetch, "select": cmd_select, "kernel": cmd_kernel, "rhino": cmd_rhino, "merge": cmd_merge, "pairs": cmd_pairs}[a.step](a)
