"""GPU backend (optional): large-m JC exact evidence via the phylo_gpu
spectral farm kit (pins/phylo_gpu/kit, READ-ONLY, path-pinned).

Probe-gated: an absent card is an absent backend, cleanly reported --
``evidence_jc_large_m`` raises RegisterUnavailable naming the missing
capability before importing anything heavy (the kit imports torch at module
level).

CLASS-DOMAIN MARSHALING.  The kit's engines
(core_mc/core_spec/gpu_spec, GROUPS in core_mc.py) support 11 of the 15
quartet fold classes; ``_counts_by_group`` silently DROPS the rest, which
(a) crashes deep in the engine for m >= 2 and (b) can return a silently
wrong exact fraction when the drop leaves m <= 1.  Every kit call therefore
goes through ``marshal_fold_counts`` first, which searches the eight 12|34
tree automorphisms for ONE GLOBAL leaf permutation sigma mapping EVERY
present class into the kit domain (Z(sigma u) = Z(u): a tree automorphism
is a change of variables of the iid edge prior).  Examples of what a global
sigma fixes: xyzx -> xyxz and xyzy -> xyyz (swap leaves 3<->4), xyzz ->
xxyz (swap the cherries).  Byte-identical vs exact R1; re-gated in
validate.py V8.

Refusals are CLEAN and named (RegisterUnavailable, never a deep
AssertionError): xyzw (all four states distinct) has no image in the kit
domain under any automorphism; and some class COMBINATIONS (e.g. xxyz
together with xyzz, or all three of xyzx/xyzy/xyzz) admit no single global
sigma.  Per-site canonicalization -- mapping each site's class through its
own automorphism -- is NOT value-preserving (different sigmas per site is
not a change of variables; a byte-level counterexample is gated in V8) and
is deliberately not done: refusal beats a wrong exact value.

After marshaling, N and m are recomputed from the kit's OWN grouping
(``_counts_by_group``) and required to account for every input site -- the
silent-drop window is closed at the source.

HONESTY NOTE: the GPU-device execution itself is not exercised by the
shipped battery (it requires a CUDA card).  The marshaling
+ CRT + self-gate pipeline IS exercised by gate V8 through the kit's CPU
engine (core_spec.Z_spec, the byte-identity reference for
gpu_spec.Z_spec_gpu), on exactly the canonicalized classes and the refusal
case.  gpu_spec.py carries a GPU-vs-CPU byte-identity smoke selftest
(python3 gpu_spec.py on a CUDA box).
"""
import os
import math
import sys
from fractions import Fraction

from ._pins import pin_dir
from ..capability import CAPABILITIES
from ..registers import RegisterUnavailable

# the kit's class domain (core_mc.GROUPS, verbatim)
KIT_DOMAIN = frozenset([
    "xxxx", "xxyy",                          # B0
    "xxxy", "xxyx", "xxyz",                  # B1
    "xyxx", "xyyy",                          # B2
    "xyyx", "xyxy", "xyxz", "xyyz",          # B3
])
# the eight 12|34 tree automorphisms (leaf-position permutations preserving
# the split {{1,2},{3,4}}), identity first so it is preferred
TREE_AUTOS = (
    (0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2),
    (2, 3, 0, 1), (3, 2, 0, 1), (2, 3, 1, 0), (3, 2, 1, 0),
)


def _refold(lab, perm):
    m, out = {}, []
    for i in range(4):
        c = lab[perm[i]]
        if c not in m:
            m[c] = "xyzw"[len(m)]
        out.append(m[c])
    return "".join(out)


# the kit's runner files as sha-bound engine identities (lanes/_pins.py):
# the GPU farm proper, and its CPU byte-identity reference (the numpy
# engine V8 gates and the battery's farm-shaped honest certificate runs on)
KIT_RUNNERS = {
    "gpu": ("gpu_kit_gpu_spec", "GPU spectral farm",
            "gpu_spec.Z_spec_gpu (mod-p spectral farm) + CRT"),
    "cpu": ("gpu_kit_core_spec", "spectral farm kit, CPU reference engine",
            "core_spec.Z_spec (the farm's CPU byte-identity reference) + CRT"),
}
# EVERY kit module a farm value depends on -- the import-graph closure of
# the two runners (gpu_spec.py, core_spec.py), enumerated from the modules'
# own import statements, not by hand: the runners, the grouping and CRT
# modules, the kernel table (b3_5d_smart), the modular recurrence, the mod-p
# products, the spectral weights, the pattern table, the latent atoms and the
# null-space search -- each sha-pinned BY KEY (the finder hashes it at
# import: an edited kernel table is refused by name before any farm runs),
# recorded on the engine block as kit_files and checked against the pin
# table by the verifier.  Gate V8 holds this table equal to the closure.
KIT_FILE_PINS = {"gpu_spec.py": "gpu_kit_gpu_spec", "core_spec.py": "gpu_kit_core_spec",
                 "core_mc.py": "gpu_kit_core_mc", "parseval_engine.py": "gpu_kit_parseval",
                 "b3_5d_smart.py": "gpu_kit_b3_5d_smart", "b3_recurrence.py": "gpu_kit_b3_recurrence",
                 "fast_core.py": "gpu_kit_fast_core", "jc4_patterns.py": "gpu_kit_jc4_patterns",
                 "latent.py": "gpu_kit_latent", "nullspace_fast.py": "gpu_kit_nullspace_fast",
                 "w_spec.py": "gpu_kit_w_spec"}


def kit_import_closure():
    """The import-graph closure of the two runner modules over the kit
    directory's own modules, read off the files' import statements (ast):
    the set KIT_FILE_PINS must equal (gate V8 holds it)."""
    import ast
    from ._pins import read_pin_bytes, decode_python_source
    kit = pin_dir("gpu_kit")
    mods = {f[:-3] for f in os.listdir(kit) if f.endswith(".py")}
    graph = {}
    for m in mods:
        key = KIT_FILE_PINS.get(m + ".py")
        if key is not None:
            # a PINNED kit source: the bytes parsed are the bytes the pin table
            # held to its sha (read_pin_bytes: one read), never a second open
            _p, data = read_pin_bytes(key)
        else:
            # a kit file WITHOUT a pin: parsed only so that gate V8 can NAME it
            # as outside KIT_FILE_PINS (the set equality fails on it)
            with open(os.path.join(kit, m + ".py"), "rb") as fh:
                data = fh.read()
        # decoded exactly as the import system decodes it; a foreign coding
        # cookie on a kit source is refused by name (SourceEncodingRefused)
        tree = ast.parse(decode_python_source(data, f"the kit source {m}.py"))
        deps = set()
        for n in ast.walk(tree):
            if isinstance(n, ast.Import):
                deps |= {a.name.split(".")[0] for a in n.names}
            elif isinstance(n, ast.ImportFrom) and n.module:
                deps.add(n.module.split(".")[0])
        graph[m] = deps & mods
    seen, todo = set(), ["gpu_spec", "core_spec"]
    while todo:
        m = todo.pop()
        if m in seen or m not in graph:
            continue
        seen.add(m)
        todo += sorted(graph[m])
    return {m + ".py" for m in seen}


def lane_id(engine="gpu"):
    """The engine block of a farm certificate: ONE sha-bound identity (the
    runner file that evaluated the residues, resolved through the pin
    table like every other engine) plus the sha of every kit file the
    value depends on."""
    from ._pins import engine_id, pin_sha256
    key, _label, desc = KIT_RUNNERS[engine]
    return dict(engine_id(key), lane="phylo_gpu/kit", kit_dir=pin_dir("gpu_kit"),
                engine=desc, kit_engine=engine,
                kit_files={name: pin_sha256(k) for name, k in KIT_FILE_PINS.items()},
                marshaling=("15->11 fold classes via ONE GLOBAL 12|34 tree "
                            "automorphism (searched over all 8); xyzw and "
                            "non-marshalable class combinations refused by "
                            "name"))


def model_label(model_name, engine="gpu"):
    """The exact model label a farm certificate carries (bound to the
    engine identity by the verifier)."""
    return f"{model_name} ({KIT_RUNNERS[engine][1]})"


def require_cuda(caps=None):
    caps = caps or CAPABILITIES
    if not caps.get("torch"):
        raise RegisterUnavailable(
            "GPU backend needs torch (not importable)",
            "pip install torch on a CUDA box")
    if not caps.get("cuda"):
        raise RegisterUnavailable(
            "GPU backend needs a CUDA card (torch.cuda unavailable)",
            "a CUDA GPU (a large-memory data-center card for m ~ 200)")


def marshal_fold_counts(fold_counts):
    """15-class fold counts -> the kit's 11-class domain via ONE GLOBAL
    12|34 tree automorphism (value-preserving: Z(sigma u) = Z(u)).

    Returns (marshaled_counts, sigma).  Raises RegisterUnavailable naming
    the offending classes when no single automorphism maps every present
    class into the kit domain (always the case for xyzw)."""
    counts = {lab: int(n) for lab, n in fold_counts.items() if int(n)}
    present = sorted(counts)
    for sigma in TREE_AUTOS:
        if all(_refold(lab, sigma) in KIT_DOMAIN for lab in present):
            u = {}
            for lab, n in counts.items():
                lab2 = _refold(lab, sigma)
                u[lab2] = u.get(lab2, 0) + n
            return u, sigma
    bad = sorted(lab for lab in present
                 if all(_refold(lab, s) not in KIT_DOMAIN
                        for s in TREE_AUTOS))
    if bad:
        why = (f"fold class(es) {bad} ({sum(counts[b] for b in bad)} "
               f"site(s)) are outside the kit's 11-class domain under "
               f"every 12|34 tree automorphism (all-four-distinct columns "
               f"are unsupported)")
    else:
        why = (f"no single 12|34 tree automorphism maps ALL present fold "
               f"classes {present} into the kit's 11-class domain "
               f"(per-site canonicalization would change the value and is "
               f"refused on principle)")
    raise RegisterUnavailable(
        "the GPU spectral kit cannot take this dataset: " + why,
        "the CPU exact route (JC quartets, N <= 150) or register='R3'; "
        "full 15-class kit support is a v2 item")


def _kit_path():
    from ._pins import pin_path
    for key in KIT_FILE_PINS.values():
        pin_path(key)              # every kit runner file sha-verified before import
    kit = pin_dir("gpu_kit")
    if kit not in sys.path:
        sys.path.insert(0, kit)


def _evidence_jc_kit(fold_counts, engine, holdout=40, progress=None):
    """Exact JC quartet evidence through the spectral kit.

    engine: 'cpu' (core_spec.Z_spec -- numpy, the banked byte-identity
    reference for the GPU engine; used by gate V8) or 'gpu'
    (gpu_spec.Z_spec_gpu -- imports torch; the production large-m path).

    Farm design mirrors the banked brown pipeline: D = 256^N*lcm(2..N+1)^5;
    primes p = c*M+1 (M = m+1, m from the KIT'S OWN grouping) in two
    disjoint sets sized to cover D, plus a holdout set; self-gates = set
    agreement, Lemma-1 divisibility, holdout residues.
    Returns (Fraction Z, gates dict).
    """
    _kit_path()
    # the kit's runner files imported THROUGH the pin layer (the bytecode
    # law: source bytes, no cache, each pinned file held to its authority
    # as it is imported; lanes._pins.import_pinned)
    from ._pins import import_pinned
    _pe = import_pinned("parseval_engine", "gpu_kit")
    find_parseval_primes, crt_list = _pe.find_parseval_primes, _pe.crt_list
    _counts_by_group = import_pinned("core_mc", "gpu_kit")._counts_by_group
    if engine == "gpu":                                 # pragma: no cover
        Z_fn = import_pinned("gpu_spec", "gpu_kit").Z_spec_gpu     # imports torch
    else:
        Z_fn = import_pinned("core_spec", "gpu_kit").Z_spec

    u, sigma = marshal_fold_counts(fold_counts)
    N_in = sum(u.values())
    # N and m from the kit's own grouping: every site must be accounted for
    g = _counts_by_group(u)
    n0 = sum(c for _, c in g["B0"])
    nenv = sum(c for G in ("B1", "B2", "B3") for _, c in g[G])
    if n0 + nenv != N_in:                               # pragma: no cover
        raise RegisterUnavailable(
            f"kit grouping accounts for {n0 + nenv} of {N_in} sites after "
            f"canonicalization -- kit domain drift; refusing rather than "
            f"risking a wrong value",
            "re-run the CPU cross-check (core_spec.Z_spec) on this input")
    N, m = N_in, nenv
    M = max(m + 1, 2)
    Lc = 1
    for k in range(2, N + 2):
        Lc = Lc * k // math.gcd(Lc, k)
    D = (256 ** N) * (Lc ** 5)
    nprime = (D.bit_length() + 8) // 30 + 2
    primes = find_parseval_primes(M, 2 * nprime + holdout)
    if len(primes) < 2 * nprime + holdout:              # pragma: no cover
        raise RegisterUnavailable(
            f"only {len(primes)} usable 31-bit primes with M={M} | p-1 "
            f"(need {2 * nprime + holdout})",
            "a smaller locus or a larger prime bound (kit v2)")
    setA, setB = primes[0:2 * nprime:2], primes[1:2 * nprime:2]
    hold = primes[2 * nprime:2 * nprime + holdout]
    got = {}
    todo = setA + setB + hold
    for i, (p, w) in enumerate(todo):
        got[p] = int(Z_fn(u, p, w))
        if progress:
            progress(i + 1, len(todo))

    def crt_fraction(ps):
        rems = [got[p] * (D % p) % p for p, _ in ps]
        mods = [p for p, _ in ps]
        R, Mo = crt_list(rems, mods)
        if R > Mo // 2:
            R -= Mo
        return Fraction(R, D)

    frA, frB = crt_fraction(setA), crt_fraction(setB)
    gates = {
        "two_prime_sets_agree": frA == frB,
        "lemma1_denominator_divides": D % frA.denominator == 0,
        "holdout_residues_ok": all(
            frA.numerator % p * pow(frA.denominator % p, p - 2, p) % p
            == got[p] for p, _ in hold),
        "N": N, "m": m, "M": M, "primes_per_set": nprime,
        "engine": engine, "marshaling_sigma": list(sigma),
    }
    if not all(v for k, v in gates.items()
               if k.endswith(("agree", "divides", "ok"))):
        raise RuntimeError(f"spectral-farm self-gates FAILED: {gates}")
    return frA, gates


def evidence_jc_large_m(fold_counts, caps=None, holdout=40, progress=None):
    """Exact large-m JC quartet evidence on the GPU spectral farm.
    fold_counts: dict fold-label -> count (15-class; marshaled onto the
    kit's 11-class domain, xyzw refused by name).  Requires CUDA."""
    require_cuda(caps)
    return _evidence_jc_kit(fold_counts, engine="gpu", holdout=holdout,
                            progress=progress)
