#!/usr/bin/env python3
# A Rhino 8 of our own on macOS: start it, run a script in it, close it. A Rhino that somebody else opened is never touched.
#   python3 tools/rhino/mac_rhino.py run SCRIPT FOLDER [SECONDS]    start, run, print what it said (also FOLDER/SCRIPT.out), close
#   python3 tools/rhino/mac_rhino.py start | script SCRIPT FOLDER [SECONDS] | stop      the same in steps: the number of the process is kept in build/rhino.pid
# In the script D is FOLDER (with a slash at the end) and print writes to the .out file. It runs in the command line of that Rhino, so Rhino.RhinoApp.RunScript works.
# If a Rhino is running already nothing is started, unless ALONGSIDE=1 is set.
# What the commands remember (their options, the place of a menu) Rhino writes into the settings of the user: the files are kept at the start and put back at
# the end, but only if no other Rhino was there in between (a watcher looks every second): what somebody else's Rhino wrote is never overwritten. In doubt nothing is put back and the copy goes.
import os, pathlib, shutil, signal, subprocess, sys, time
APP = '/Applications/Rhino 8.app'; EXE = APP + '/Contents/MacOS/Rhinoceros'; CODE = APP + '/Contents/Resources/bin/rhinocode'
ROOT = pathlib.Path(__file__).resolve().parents[2]; KEPT = ROOT / 'build' / 'rhino.pid'
SETTINGS = pathlib.Path.home() / 'Library/Application Support/McNeel/Rhinoceros/8.0/settings'; WERE, WATCH, OTHERS = (ROOT / 'build' / n for n in ('rhino_settings', 'rhino_watch.pid', 'rhino_others'))

def forget():   # the copy goes, whatever comes: an old one must never be put back later
    KEPT.unlink(missing_ok=True); WATCH.unlink(missing_ok=True); OTHERS.unlink(missing_ok=True); shutil.rmtree(WERE, ignore_errors=True)

def watched():   # is the watcher of this start still looking?
    try: w = int(WATCH.read_text())
    except (OSError, ValueError): return False
    return 'mac_rhino.py watch' in subprocess.run(['ps', '-o', 'command=', '-p', str(w)], capture_output=True, text=True).stdout

def watch(p):
    while True:
        now = running()
        if p not in now: return   # (put_back looks for itself who is there then)
        if now - {p}: OTHERS.touch()
        time.sleep(1)

def put_back(alone):   # right after our own Rhino has ended. alone: the watcher was there up to then
    if WERE.exists():
        if alone and not OTHERS.exists() and not running():
            for f in WERE.rglob('*'):
                to = SETTINGS / f.relative_to(WERE)
                if f.is_file() and (not to.exists() or f.read_bytes() != to.read_bytes()): shutil.copy2(f, to); print('put back as it was:', to.name, file=sys.stderr)
        else: print('another Rhino was there, or may have been: the settings stay as they are', file=sys.stderr)
    forget(); return 0

def running(way=''):   # way: only those started with it
    out = subprocess.run(['ps', '-axo', 'pid=,command='], capture_output=True, text=True).stdout
    return {int(l.split(None, 1)[0]) for l in out.splitlines() if EXE in l and l.split(None, 1)[1].startswith(EXE) and way in l}

def ours():
    try: p = int(KEPT.read_text())
    except (OSError, ValueError): return None
    return p if p in running() else None

def listed(pid): return 'rhinocode_remotepipe_%d' % pid in subprocess.run([CODE, 'list'], capture_output=True, text=True, timeout=60).stdout

def start():
    if ours(): return ours()
    before = running()
    if before and os.environ.get('ALONGSIDE') != '1': sys.exit('a Rhino is running already (%s): nothing started' % ', '.join(map(str, before)))
    KEPT.parent.mkdir(exist_ok=True)
    forget()
    if SETTINGS.exists() and not before: shutil.copytree(SETTINGS, WERE)
    subprocess.run(['open', '-n', '-g', '-a', APP, '--args', '-nosplash'], check=True); end = time.time() + 180
    while time.time() < end:
        new = running('-nosplash') - before   # (one that somebody opens meanwhile from the Dock has no such word: it is not taken for ours)
        if len(new) == 1:
            p = new.pop()
            if running() - {p}: OTHERS.touch()
            if not KEPT.exists(): KEPT.write_text(str(p)); WATCH.write_text(str(subprocess.Popen([sys.executable, str(pathlib.Path(__file__).resolve()), 'watch', str(p)], start_new_session=True, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL).pid))
            if listed(p): return p
        time.sleep(3)
    sys.exit('Rhino did not answer within 180 s')

def script(path, folder, seconds=300):
    p = ours() or sys.exit('no Rhino of ours is running (start)'); folder = pathlib.Path(folder).resolve(); path = pathlib.Path(path).resolve()
    out, done, run = folder / (path.stem + '.out'), folder / (path.stem + '.done'), folder / (path.stem + '.run.py')
    for f in (out, done): f.unlink(missing_ok=True)
    run.write_text('''import traceback
_f = open(%r, 'w')
def _say(*a, **k): print(*a, file=_f, flush=True)
try: exec(compile(open(%r).read(), %r, 'exec'), {'D': %r, 'HERE': %r, 'print': _say, '__name__': '__main__'})
except BaseException: _say('FAILED ' + traceback.format_exc())
_f.close(); open(%r, 'w').close()
''' % (str(out), str(path), str(path), str(folder) + '/', str(path), str(done)))
    subprocess.run([CODE, '-r', 'rhinocode_remotepipe_%d' % p, 'script', str(run)], timeout=120, stdout=subprocess.DEVNULL); end = time.time() + seconds
    while not done.exists() and time.time() < end and p in running(): time.sleep(0.5)
    text = out.read_text() if out.exists() else ''; print(text, end='')
    if not done.exists(): print('NOT FINISHED: Rhino %s' % ('stopped' if p not in running() else 'waits, or takes longer than %d s' % seconds)); return 1
    return 1 if 'FAILED' in text else 0

def stop():
    p = ours()
    if not p: forget(); return 0   # it ended by itself, nobody knows when: nothing is put back
    alone = watched()
    run = KEPT.with_name('rhino_exit.py'); run.write_text('''import Rhino, clr
clr.AddReference('Microsoft.macOS')
import AppKit
for d in Rhino.RhinoDoc.OpenDocuments(): d.Modified = False
Rhino.RhinoApp.Wait()
for w in AppKit.NSApplication.SharedApplication.DangerousWindows:   # the document of macOS counts for itself: else it asks whether to save
    if w.WindowController is not None and w.WindowController.Document is not None: w.WindowController.Document.UpdateChangeCount(AppKit.NSDocumentChangeType.Cleared); w.DocumentEdited = False
Rhino.RhinoApp.Exit(False)
''')
    try: subprocess.run([CODE, '-r', 'rhinocode_remotepipe_%d' % p, 'script', str(run)], timeout=60, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    except subprocess.TimeoutExpired: pass
    for wait, sig in ((40, signal.SIGTERM), (20, signal.SIGKILL), (10, None)):
        end = time.time() + wait
        while p in running() and time.time() < end: time.sleep(1)
        if p not in running(): return put_back(alone)
        if sig: print('Rhino %d is still there: %s' % (p, sig.name), file=sys.stderr); os.kill(p, sig)
    return 1

if __name__ == '__main__':
    a = sys.argv[1:]
    if a[:1] == ['start']: print(start())
    elif a[:1] == ['stop']: sys.exit(stop())
    elif a[:1] == ['watch'] and len(a) == 2: watch(int(a[1]))
    elif a[:1] == ['script'] and len(a) > 2: sys.exit(script(a[1], a[2], int(a[3]) if len(a) > 3 else 300))
    elif a[:1] == ['run'] and len(a) > 2:
        start()
        try: r = script(a[1], a[2], int(a[3]) if len(a) > 3 else 300)
        finally: s = stop()
        sys.exit(r or s)
    else: sys.exit(open(__file__).read().split('import os')[0])
