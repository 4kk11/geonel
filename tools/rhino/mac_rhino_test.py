#!/usr/bin/env python3
# What mac_rhino.py does with the settings of the user, on a made-up folder and with made-up Rhinos: nothing real is started or touched.   python3 tools/rhino/mac_rhino_test.py
import importlib.util, os, pathlib, subprocess, sys, tempfile, threading, time
sys.dont_write_bytecode = True   # (no __pycache__ beside the tools)
def late(): print('FAILED: not through within 60 s', flush=True); os._exit(1)
clock = threading.Timer(60, late); clock.daemon = True; clock.start()   # (it takes less than 10: what waits for a Rhino that never comes ends here)
s = importlib.util.spec_from_file_location('m', pathlib.Path(__file__).with_name('mac_rhino.py')); m = importlib.util.module_from_spec(s); s.loader.exec_module(m)
bad = []; OURS, OTHER, LATE = 7, 9, 11
def ok(what, c): print('ok    ' if c else 'FAILED', what); c or bad.append(what)
with tempfile.TemporaryDirectory() as t:
    T = pathlib.Path(t); m.ROOT = T; m.SETTINGS = T / 'settings'; m.WERE, m.KEPT, m.WATCH, m.OTHERS = (T / n for n in ('were', 'pid', 'watch', 'others')); m.SETTINGS.mkdir(); f = m.SETTINGS / 'a.xml'
    run = set(); plain = set(); m.running = lambda way='': {p for p in run if not way or p not in plain}; m.listed = lambda p: True; eyes = []; looking = [True]; m.watched = lambda: looking[0]; real = subprocess.Popen; close = [lambda: None]
    class Eye:   # the watcher as a thread
        pid = 1
        def __init__(self, a, **k): eyes.append(threading.Thread(target=m.watch, args=(int(a[-1]),))); eyes[-1].start()
    class Sub:   # `open` starts ours; the script of stop ends it
        DEVNULL = subprocess.DEVNULL; TimeoutExpired = subprocess.TimeoutExpired; Popen = Eye
        @staticmethod
        def run(a, **k):
            if a[0] == 'open': run.add(OURS)
            else: close[0](); run.discard(OURS)
    m.subprocess = Sub; sleep = time.sleep; m.time = type('t', (), {'time': staticmethod(lambda: time.time() * 100), 'sleep': staticmethod(lambda x: sleep(x / 100))})
    m.os.kill = lambda p, sig: run.discard(p)   # (the numbers are made up: no process of this machine is ever to be sent anything)
    def begin():
        run.clear(); plain.clear(); looking[0] = True; close[0] = lambda: None; f.write_text('user 1'); p = m.start(); f.write_text('written by ours'); return p
    def gone(): [e.join() for e in eyes]; eyes.clear(); return not any(x.exists() for x in (m.WERE, m.KEPT, m.WATCH, m.OTHERS))
    begin(); m.stop(); ok('alone: put back', f.read_text() == 'user 1' and gone())
    begin(); run.add(OTHER); sleep(0.1); f.write_text('user 2'); run.discard(OTHER); sleep(0.1); m.stop(); ok('another was opened and closed meanwhile: its settings stay', f.read_text() == 'user 2' and gone())
    begin(); run.add(OTHER); sleep(0.1); m.stop(); ok('another is still open: nothing put back, no copy left', f.read_text() == 'written by ours' and gone()); f.write_text('user 2'); run.clear(); m.stop(); ok('a later stop changes nothing', f.read_text() == 'user 2')
    begin(); close[0] = lambda: run.add(LATE); m.stop(); ok('another is opened while ours closes: nothing put back', f.read_text() == 'written by ours' and gone())
    begin(); f.write_text('user 2'); run.clear(); m.stop(); ok('ours ended by itself: nothing put back', f.read_text() == 'user 2' and gone())
    begin(); looking[0] = False; f.write_text('user 2'); m.stop(); ok('the watcher is gone: nothing put back', f.read_text() == 'user 2' and gone())
    run.clear(); m.WERE.mkdir(); (m.WERE / 'a.xml').write_text('very old'); run.add(OTHER); m.os.environ['ALONGSIDE'] = '1'; f.write_text('user 2'); p = m.start(); m.stop(); ok('beside another, with an old copy lying about: nothing put back', p == OURS and f.read_text() == 'user 2' and run == {OTHER} and gone()); del m.os.environ['ALONGSIDE']
    run.clear(); plain.add(OTHER); f.write_text('user 1'); opened = Sub.run
    def both(a, **k):
        if a[0] == 'open': run.add(OTHER); threading.Timer(0.05, lambda: run.add(OURS)).start()
        else: opened(a, **k)
    Sub.run = staticmethod(both); p = m.start(); m.stop(); ok('one opened by hand just before ours is not taken for ours', p == OURS and run == {OTHER} and gone()); Sub.run = staticmethod(opened)
print('%d failed' % len(bad)); raise SystemExit(1 if bad else 0)
