"""The shared library (bindings/python/CMakeLists.txt) and the one thread on which everything in it runs.

The C window keeps shapes and answers in globals, so it is asked one thing at a time: every job that touches it goes through
call(). The thread has 8 MB of stack, as the engine is built for (the caller's thread may have much less: in a program of
another maker, on Windows)."""
from __future__ import annotations

import ctypes as C
import json
import os
import queue
import sys
import threading
from typing import Any, Callable, List, TypeVar

T = TypeVar("T")
STACK = 8 * 1024 * 1024


def _load() -> C.CDLL:
    here = os.path.dirname(os.path.abspath(__file__))
    name = "_geonel" + (".dll" if sys.platform == "win32" else ".dylib" if sys.platform == "darwin" else ".so")
    lib = C.CDLL(os.path.join(here, name))
    ptr, size, text, number, i = C.c_void_p, C.c_size_t, C.c_char_p, C.c_double, C.c_int
    for names, restype, argtypes in (
        ("geonel_json geonel_step geonel_cad_json geonel_app_json", ptr, []),
        ("geonel_json_size geonel_step_size geonel_cad_json_size geonel_app_json_size", size, []),
        ("geonel_begin geonel_cad_schema geonel_cad_left_out", None, []),
        ("geonel_text", i, [i, text, size]),
        ("geonel_boolean", None, [i, i, i, i, i]),
        ("geonel_many", None, [i, i, i]),
        ("geonel_split", None, [i, i, i]),
        ("geonel_pick", None, [i, number]),
        ("geonel_near", None, [number, number, number]),
        ("geonel_fillet", None, [i, number, number, i, i, number, i, i]),
        ("geonel_chamfer", None, [i, number, i, i, i, i]),
        ("geonel_edges", None, [i, i]),
        ("geonel_cad", i, [text, text]),
        ("geonel_cad_open", i, [text, size]),
        ("geonel_cad_import", i, [i, text, size]),
        ("geonel_cad_info geonel_cad_faces geonel_cad_edges geonel_mesh", i, [i]),
        ("geonel_write geonel_export", i, [C.POINTER(C.c_double), i]),
        ("geonel_data", ptr, [i]),
        ("geonel_data_size", size, [i]),
        ("geonel_drop", None, [i]),
        ("geonel_font", None, [text, size]),
    ):
        for n in names.split():
            f = getattr(lib, n)
            f.restype, f.argtypes = restype, argtypes
    return lib


lib = _load()

# numbers of shapes that nobody holds any more: appended by the finalizer of a Shape (on any thread, at any time, so it
# may do nothing else), dropped before the next job
dropped: List[int] = []


def told(prefix: str = "geonel_cad") -> Any:
    """What the engine answered last (on the engine's thread)."""
    p, n = getattr(lib, prefix + "_json")(), getattr(lib, prefix + "_json_size")()
    return json.loads(C.string_at(p, n).decode("utf-8", "replace"))


def data(k: int) -> bytes:
    n = lib.geonel_data_size(k)
    return C.string_at(lib.geonel_data(k), n) if n else b""


class _Job:
    __slots__ = ("run", "done", "value", "error")

    def __init__(self, run: Callable[[], Any]) -> None:
        self.run, self.done = run, threading.Event()
        self.value: Any = None
        self.error: "BaseException | None" = None


def _work(jobs: "queue.SimpleQueue[_Job]") -> None:
    while True:
        job = jobs.get()
        try:
            while dropped:
                lib.geonel_drop(dropped.pop())
            job.value = job.run()
        except BaseException as e:  # handed to the one who asked
            job.error = e
        job.done.set()
        del job  # (nothing of it is held while waiting: a shape in it would not be let go of)


_start = threading.Lock()
_jobs: "queue.SimpleQueue[_Job] | None" = None


def _queue() -> "queue.SimpleQueue[_Job]":
    global _jobs
    with _start:
        if _jobs is None:
            jobs: "queue.SimpleQueue[_Job]" = queue.SimpleQueue()
            old = threading.stack_size()
            try:
                threading.stack_size(STACK)
                threading.Thread(target=_work, args=(jobs,), name="geonel", daemon=True).start()
            finally:
                threading.stack_size(old)
            _jobs = jobs
        return _jobs


def _forked() -> None:  # the thread is not in the child
    global _jobs, _start
    _jobs, _start = None, threading.Lock()


if hasattr(os, "register_at_fork"):
    os.register_at_fork(after_in_child=_forked)


def call(run: Callable[[], T]) -> T:
    """run() on the engine's thread."""
    job = _Job(run)
    _queue().put(job)
    job.done.wait()
    if job.error is not None:
        raise job.error
    return job.value  # type: ignore[no-any-return]
