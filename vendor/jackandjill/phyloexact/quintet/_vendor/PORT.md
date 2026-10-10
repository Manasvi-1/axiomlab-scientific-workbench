# Compiled port of the certified ML evaluator (fastbnb.c)

Design: compiled-port-first.  The verification receipts named below
(build invariance, fuzz / real-quintet compatibility, the gate timing runs)
are the port's own records and are NOT shipped with the package; the shipped
checks are the vendored PROVENANCE table, `--selfcheck` and gate V22.

## 1. What was ported, and why exactly this

cProfile on 3 gate100 quintets (uce-1003 / uce-1128 / uce-1893, config
`--cap 25000 --total 100000`):

* the branch-and-bound stage (`exclude_rival` -> `box_ub` -> `reduce_box` /
  `vertex_monomials` / numpy ufunc reductions) is 96-99% of wall on deciding
  loci and ~0.5 ms/box eval; across the full recorded gate100 run the stage
  split is bnb 95.7%, opt (scipy L-BFGS-B) 4.2%, setup+cert <0.2%;
* the exact-integer certificates (`exact_class_ints`/`cert_point`, the bignum
  work) cost ~0.003 s/locus — negligible.  gmpy2 was therefore NOT the lever;
  the hot loop is small-array float numpy drowned in interpreter/dispatch
  overhead (~128 x ncls arrays, ncls = 6-25 on real loci).

Port choice: a plain-C shared library `fastbnb.c`
(no new dependencies; loaded via ctypes), transcribing `box_ub` + `reduce_box`
+ `exclude_rival` statement for statement, with the branch-and-bound heap in C
and ONE ctypes call per rival.  No __int128 fast path was needed because the
hot loop contains no integer arithmetic at all (see section 5).

What deliberately STAYS in Python (both modes share this code):

* alignment handling, `TopoData` setup, `numeric_ml` (scipy multi-start
  L-BFGS-B — heuristic only),
* `snap`, `exact_class_ints`, `cert_point`, `make_anchor` — the ENTIRE
  exact-integer / directed-log certificate layer,
* adjudication logic (round budgets, tie tiers, verdict assembly).

Consequence: the leader's threshold `lb_star`, every rival's `gap_nats`, and
every anchor are BIT-IDENTICAL between `--fast` and `--no-fast` by
construction.  The compiled path can only change the internals of the
branch-and-bound search, and attain checks call BACK into the Python
`cert_point` (exact integers) through a callback.

## 2. The certified register, restated

The prototype's verdict layer is certified in the register documented in
`ml_rank.py`: IEEE-754 doubles with explicit outward padding —

* every dot product of length <= 135 with monomials in [0,1] carries
  `|err| <= K_EPS * sum|coeff|/2^16`, K_EPS = 1e-13 (~6x the standard
  gamma_n = n*u bound at n = 142, u = 2^-53);
* log sums carry 4-ulp multiplicative padding plus a flat `LOG_PAD = 1e-8`
  additive pad per sum;
* ln 2 enters only through hard rational two-sided constants (Python side);
* exact anchors: integer evaluation on the 2^-30 dyadic grid with directed
  logs (`ln_lo_int`/`ln_hi_int`) — unported, bit-identical.

The port's obligation is that every compiled quantity satisfies the SAME
padded error bounds.  Three arguments cover everything in `fastbnb.c`:

## 3. Argument I — reductions are covered for ANY summation order

Compilation flags are load-bearing and fixed in `build_fastbnb.sh`:
`-ffp-contract=off` (no FMA contraction: every `a*b+c` is two IEEE
round-to-nearest operations) and NO `-ffast-math`/`-fassociative-math`
(gcc cannot and does not reorder floating-point sums; ordered reductions
stay ordered — this is also why the build is ISA-invariant, section 6).

For recursive summation of n terms in ANY fixed association order,
`|fl(sum) - sum| <= gamma_{n-1} * sum|terms|` (Higham, Accuracy and
Stability, sec. 4.2-4.3; the bound holds for every ordering — sequential,
pairwise, blocked).  The register's K_EPS = 1e-13 exceeds gamma_134 ~ 1.49e-14
by 6.7x.  Therefore every cross-class reduction in the C code — computed in a
DIFFERENT order than numpy's BLAS/pairwise kernels — carries float error
within the SAME pad that already covered the prototype (whose BLAS order was
itself unspecified):

* form C: `uC[v] = dot8(V[v], w)` and its max/absmax scan;
* form B rounds: `u[v] = dot8(V[v], q)`, `qerr = q @ errv` (ascending),
  `const = n @ log(r0)` (ascending), `lm_ub`, `l_mid`;
* form A: `ubA = n @ log(Pmax)` (ascending);
* face reduction: `n @ inf_r`, `n @ sup_r` (ascending);
* split scores and curvature sums (heuristic only — they steer the search,
  no certified quantity depends on them; transcribed faithfully anyway).

`dot8` is a fixed 8-lane interleave (lane k takes elements c == k mod 8,
combine tree `((s0+s1)+(s2+s3))+((s4+s5)+(s6+s7))`) — one specific order,
hence covered; chosen to break FP-add latency chains (2.4x on the gemvs).

Skipped exact-zero terms (curvature `dmono` masks without bit i): adding
`+-0.0` to a partial sum s yields s unchanged (s != -0.0 case; partial sums
here start at +0.0 and stay != -0.0), so term skipping is bit-neutral, not
just pad-covered.

## 4. Argument II — the tensor-contraction V (the one real algorithm change)

The prototype computes per-box vertex values `V = M @ CfT` with the dense
128 x 128 monomial matrix M.  The port computes V by a 7-level pairwise
contraction: starting from T = CfT (index bits = mask bits), for each
variable i replace `(A, B) = (T[j], T[j|2^i])` by `(A + lo_i*B, A + hi_i*B)`.
By distributivity this is EXACTLY the same multilinear evaluation over the
reals (18x fewer flops).  Float error, per entry:

each level performs `fl(a + fl(x*b))` with x in [0,1]; by induction over
levels k, with S_k = the collapsed abs-sum of coefficients feeding the entry
(S_k <= sum_mask |CfT[mask][c]| since |x| <= 1 monotonically collapses),
`E_{k+1} <= (1+u)^2 (E_k^A + x E_k^B) + gamma_2 S_{k+1}`, giving
`E_7 <= ((1+u)^{14} - 1) * sum_mask|CfT[mask][c]| = gamma_14 * sum|C|
      ~ 1.55e-15 * sum|C|`.

The register's per-class pad is `errv[c] = K_EPS * sum_mask|CfT[mask][c]|`
with K_EPS = 1e-13: the contraction sits 64x INSIDE the pad (tighter than
the dense product's gamma_127 ~ 1.41e-14, incidentally).  Every consumer of V
(vertex max/min, pair differences, gemvs) already treats V as "exact
+- errv" — unchanged.

`monomials_c` (midpoint powers) is the prototype's own doubling construction,
op-for-op.  `Pm` accumulates ascending-mask (Argument I).

## 5. Argument III — everything else is an op-for-op transcription

All scalar formulas, constants (K_EPS, LOG_PAD, 2.02/4.04 pads, 1e-300 and
1e3*errv floors, 1e-15/1e-12 clips, 1e-12/1e-9 width tests, theta tests,
`np.clip` lo-then-hi order), branch conditions, in-place face-clamping side
effects, heap priority (max-ub, FIFO tie-break = heapq on (-ub, counter)),
first-occurrence argmax semantics, the <= 3 reduction passes, the 3 tangent
rounds, the 4-attain-check budget, and the eval accounting are transcribed
one-for-one from ml_rank.py (cross-referenced comments in fastbnb.c).
`log()` is glibc libm scalar (documented <= 1-2 ulp on x86-64), inside the
register's 4-ulp log allowance; the DIRECTED logs (`ln_lo_int`/`ln_hi_int`)
never moved to C.

There is no integer arithmetic in the compiled path (indices aside): nothing
can overflow; no detect-and-escalate hatch is required.  The exact-integer
certificates live only in Python and are shared verbatim by both modes.

## 6. Build invariance and the shipped binary

gcc with the flags above cannot vectorize ordered FP reductions, and
elementwise lane ops (add/mul/div/min/max/blend) are IEEE-identical at every
ISA level.  Measured: full-locus JSON outputs (uce-1128, 93,049 box evals)
are BIT-IDENTICAL across `-march=x86-64`, `-march=x86-64-v3`, and
`-march=native` builds (the port's build-invariance record, not shipped).  The shipped `fastbnb.so` is `-O3 -march=x86-64-v3`
(portable; `-march=native` is a legitimate local rebuild worth ~9%).

## 7. What can differ from the prototype, and why it stays sound

Reduction-order differences (Arguments I-II) move certified bounds by
O(1e-13) absolute.  Since box pruning/splitting decisions compare these
doubles against thresholds, the SEARCH PATH could in principle diverge at a
knife-edge box, changing eval counts and which certificate fires first.
Soundness is unaffected — every bound either side of the divergence is an
outward-padded theorem, so any verdict emitted in either mode is certified.
Compatibility is an empirical question, measured on 30 fuzz + 20 real
quintets (the port's fuzz and gate compatibility records, not shipped):
verdicts, surviving sets, and per-rival eval counts were IDENTICAL in every
case; `lb_star`/`gap_nats` bit-identical (shared Python); rival `sup_ub`
deltas <= ~5e-13 (the expected reduction-order noise).  `--selfcheck` now
also point-checks the compiled bounds (3,860 prototype + 3,840 compiled
point-in-bound assertions, plus |ub_c - ub_py| <= 1e-6 agreement).

## 8. Interface

* `ml_rank.py` auto-uses `fastbnb.so` when present ("engine": "fastbnb-c" in
  the output JSON); `--no-fast` forces the prototype numpy path
  ("python-numpy"); `--fast` errors out if the library is missing.
* Rebuild: `./build_fastbnb.sh` (gcc only, no Python build deps).
* The per-box C evaluator is exposed as `eval_box_c` for selfcheck/fuzz
  cross-validation (`ml_rank.eval_box_fast`).

## 9. Measured performance

The port's gate timing record (single-threaded, the shipped x86-64-v3
build; not shipped) measured the compiled evaluator against the in-process
prototype on the 20 gate quintets at the gate configuration and on the retry
tier: the branch-and-bound stage sped up by about 27x and whole calls by
25-34x (non-trivial loci 16-42x; a trivial all-surviving abstain is setup
bound and unchanged); the per-box evaluation dropped from the order of half
a millisecond (numpy) to tens of microseconds (C, 6-25 classes).  After the
port the residual cost is dominated by the untouched, shared scipy heuristic
stage.  No wall-clock figure is quoted here: walls are host facts, and the
package makes no timing claim of its own.
