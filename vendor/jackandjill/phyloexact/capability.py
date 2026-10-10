"""Capability probe — "runs on what it can or what it must".

Probed ONCE at package import (SPEC: "Capability probe at import") and
consulted by the router; every certificate embeds the snapshot taken at its
EMIT time (``snapshot_now``: the import-time probe with the start method and
the fork class read live).  ``phyloexact.capabilities()`` returns a copy of
the import-time probe.

Probe policy (cheap, guarded):
  cores       os.cpu_count(), clamped by the cgroup-v2 ``cpu.max`` quota when
              readable (container/quota awareness).
  flint       python-flint actually importable (imported; it is light).
  torch       presence via ``importlib.util.find_spec`` only.  torch is NOT
              imported unless a GPU device node is visible: the import costs
              seconds and is pointless without a card.
  cuda        probed (guarded ``import torch``) only when /dev/nvidia* or
              nvidia-smi exists; otherwise False without the heavy import.
  gpu_mem_gb  total memory of CUDA device 0 when cuda is available.
  start_method / fork
              the multiprocessing start method THIS process runs its worker
              pools under -- the one the program fixed (set_start_method, or
              a first pool), else the platform default (fork on Linux, spawn
              on macOS / Windows) -- read WITHOUT fixing it, so a caller may
              still choose; ``fork`` is the capability CLASS the stage-2 v3
              engine and the free-kappa lane need (both drive a fork-inherited
              worker pool and refuse by name under any other start method).

Capability CLASSES (the names a refusal, a fixture, a plant or a battery
leg carries): 'flint', 'fork', 'numba', 'torch', 'cuda'; ``unlock(cap)``
is the ONE text of what unlocks each, ``have(cap)`` the capability NOW
('fork' read live, the rest the import-time snapshot).
"""
import glob
import importlib.util
import math
import os
import platform
import shutil


def _cgroup_quota_cores():
    """cgroup-v2 cpu.max quota in cores, or None if unlimited/unreadable."""
    paths = ["/sys/fs/cgroup/cpu.max"]
    try:
        for ln in open("/proc/self/cgroup"):
            parts = ln.strip().split(":")
            if len(parts) == 3 and parts[0] == "0":
                p = "/sys/fs/cgroup" + parts[2]
                # walk up: the quota may sit on an ancestor scope
                while p.startswith("/sys/fs/cgroup"):
                    paths.append(os.path.join(p, "cpu.max"))
                    p = os.path.dirname(p)
    except OSError:
        pass
    for path in paths:
        try:
            txt = open(path).read().split()
            if txt and txt[0] != "max":
                return math.ceil(int(txt[0]) / int(txt[1]))
        except (OSError, ValueError, IndexError):
            continue
    return None


def _gpu_device_visible():
    return bool(glob.glob("/dev/nvidia[0-9]*")) or shutil.which("nvidia-smi") is not None


def start_method():
    """The multiprocessing start method this process runs its worker pools
    under: the method the program fixed (``multiprocessing.set_start_method``,
    or the first pool it built), else the platform default -- the first entry
    of ``multiprocessing.get_all_start_methods()`` -- read without fixing it
    (``get_start_method(allow_none=True)``), so a caller who imports the
    package first may still choose the fork start method afterwards."""
    import multiprocessing as mp
    fixed = mp.get_start_method(allow_none=True)
    return fixed if fixed is not None else mp.get_all_start_methods()[0]


# the ONE unlock text per capability class (a refusal, a fixture, a plant
# and a battery skip row all quote it)
UNLOCK = {
    "flint": "pip install python-flint",
    "fork": "run under the 'fork' start method: multiprocessing.set_start_method('fork', force=True) before the call "
            "(force=True: a refusal's own read may already have fixed the context, and a bare set_start_method then "
            "raises 'context has already been set'; fork is the Linux default before CPython 3.14 and 'forkserver' "
            "since -- both of those and macOS / Windows' 'spawn' are read as the ONE non-fork class)",
    "numba": "pip install numba",
    "torch": "pip install torch",
    "cuda": "a CUDA host with torch",
}
# the class named in prose
CLASS_NAME = {"flint": "python-flint", "fork": "the fork start method", "numba": "numba", "torch": "torch",
              "cuda": "CUDA (torch + a CUDA device)"}


def unlock(cap):
    return UNLOCK.get(cap, f"the capability {cap!r}")


def class_name(cap):
    return CLASS_NAME.get(cap, str(cap))


def probe():
    caps = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "cores_logical": os.cpu_count() or 1,
        "cgroup_quota_cores": _cgroup_quota_cores(),
        "flint": False,
        "flint_error": None,
        "torch": importlib.util.find_spec("torch") is not None,
        "cuda": False,
        "gpu_mem_gb": None,
        "numpy": importlib.util.find_spec("numpy") is not None,
        "scipy": importlib.util.find_spec("scipy") is not None,
        # presence-only (not imported): the GM collapsed-SMC lane requires
        # the compiled kernel path (no ungraded fallback; lanes/gm.py)
        "numba": importlib.util.find_spec("numba") is not None,
    }
    q = caps["cgroup_quota_cores"]
    caps["cores"] = min(caps["cores_logical"], q) if q else caps["cores_logical"]
    # the start method as a capability CLASS: 'fork' True iff the worker pools
    # this process builds inherit their state by fork (the v3 stage-2 engine
    # and the free-kappa lane refuse by name otherwise); the method itself is
    # recorded beside it
    caps["start_method"] = start_method()
    caps["fork"] = caps["start_method"] == "fork"
    try:
        import flint  # noqa: F401  (light import; the real capability test)
        caps["flint"] = True
    except Exception as e:                                  # pragma: no cover
        caps["flint_error"] = repr(e)
    if caps["torch"] and _gpu_device_visible():
        try:                                                # pragma: no cover
            import torch
            caps["cuda"] = bool(torch.cuda.is_available())
            if caps["cuda"]:
                caps["gpu_mem_gb"] = round(
                    torch.cuda.get_device_properties(0).total_memory / 2**30, 1)
        except Exception as e:
            caps["cuda_error"] = repr(e)
    return caps


# cached at import, per SPEC
CAPABILITIES = probe()


def capabilities():
    """A copy of the import-time capability snapshot."""
    return dict(CAPABILITIES)


_BUILD = None
# the fields of the numerical BUILD record two installs must share for a
# seeded float computation (the R3 point, the R3-adequacy importance pass)
# to be BIT-reproducible between them: the numpy and scipy releases, the
# BLAS / LAPACK build numpy links, the machine and the SIMD extensions numpy
# dispatches to on this CPU (np.linalg.eigh's eigenvectors and scipy's
# special functions differ in the last ulp across these; measured)
BUILD_FIELDS = ("numpy", "scipy", "blas", "lapack", "machine", "simd")


def linalg_build():
    """The numerical build record of THIS install (BUILD_FIELDS), read once:
    numpy.__version__, scipy's version, numpy's BLAS / LAPACK build
    (numpy.show_config), platform.machine() and the SIMD extensions numpy
    found on this CPU.  A field the install cannot report is None."""
    global _BUILD
    if _BUILD is None:
        rec = {"numpy": None, "scipy": None, "blas": None, "lapack": None, "machine": platform.machine() or None, "simd": None}
        try:
            import numpy as _np
            rec["numpy"] = str(_np.__version__)
            try:
                cfg = _np.show_config(mode="dicts")
            except Exception:                                # older numpy: no dict mode
                cfg = None
            if isinstance(cfg, dict):
                bd = cfg.get("Build Dependencies") or {}
                for k in ("blas", "lapack"):
                    e = bd.get(k) or {}
                    txt = " ".join(str(e.get(f)) for f in ("name", "version") if e.get(f))
                    rec[k] = txt or None
                simd = cfg.get("SIMD Extensions") or {}
                if isinstance(simd, dict) and isinstance(simd.get("found"), (list, tuple)):
                    rec["simd"] = [str(x) for x in simd["found"]]
        except Exception:
            pass
        try:
            from importlib import metadata as _md
            rec["scipy"] = str(_md.version("scipy"))
        except Exception:
            try:
                import scipy as _sp
                rec["scipy"] = str(_sp.__version__)
            except Exception:
                pass
        _BUILD = rec
    return dict(_BUILD)


def build_desc(rec):
    """One-line text of a build record for a verifier row."""
    if not isinstance(rec, dict):
        return "build not recorded (a certificate emitted before the build record existed)"
    def _t(v, n=32):
        t = str(v)
        return t if len(t) <= n else t[:n] + "..."
    simd = rec.get("simd")
    simd_t = ",".join(_t(x, 16) for x in list(simd)[:20]) if isinstance(simd, (list, tuple)) else (_t(simd) if simd else "")
    return (f"numpy {_t(rec.get('numpy'))} / scipy {_t(rec.get('scipy'))} / {_t(rec.get('blas'), 48)} on {_t(rec.get('machine'))}"
            + (f" [{simd_t}]" if simd_t else ""))


def snapshot_now():
    """The capability snapshot a CERTIFICATE embeds, taken at EMIT time:
    the import-time snapshot with the start method and the fork class
    read live (the one capability a program changes after the import --
    multiprocessing.set_start_method after ``import phyloexact`` -- so a
    certificate records the method the emitting process ran its worker
    pools under, never the import-time reading; every other class is the
    import-time probe) and the numerical BUILD record (linalg_build: the
    install a seeded float point is bit-reproducible on; another build
    reproduces it within the verifier's stated cross-build band)."""
    caps = dict(CAPABILITIES)
    caps["start_method"] = start_method()
    caps["fork"] = caps["start_method"] == "fork"
    caps["build"] = linalg_build()
    return caps


def have(cap):
    """The capability NOW: 'fork' is read live (the start method is the one
    capability a program can change after the import; the lanes read it
    live at every call), every other class is the import-time snapshot."""
    if cap == "fork":
        return start_method() == "fork"
    return bool(CAPABILITIES.get(cap))
