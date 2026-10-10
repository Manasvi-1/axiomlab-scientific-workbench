# K2P micro-engine (exact quartet evidence, Kimura two-parameter)

This directory pins the exact-evidence engine for quartet trees under the
Kimura two-parameter (K2P) model. The `phyloexact` package wraps `engine.py`
read-only as its R1 (exact) lane: **pair mode** is the K2P evaluator,
**gate mode** is the Jukes-Cantor (JC69) evaluator. All arithmetic is exact
— `fractions.Fraction` and Python ints; no modular arithmetic, no floats
anywhere on a value path. Its purpose is to produce exact evidence values
that other layers can lean on: calibration anchors for the R3
estimate register, and single-Fraction reference values for the
exact and enclosure registers. Every value ships as one exact rational whose
denominator divides an a-priori bound.

## Mathematical basis

**Setup.** Unrooted quartet 12|34 (pendant edges e1..e4, internal edge e5),
uniform root distribution, states A, G, C, T identified with the Klein
four-group (transitions A<->G, C<->T). Per edge, the K2P transition
probabilities in spectral form are

    P_eq = (1+x+2y)/4,   P_ti = (1+x-2y)/4,   P_tv = (1-x)/4  (each of two),

so (x_e, y_e) are the two nontrivial Fourier coefficients of the edge's
substitution kernel on the Klein group. Priors are independent per edge, on
one of two domains:

- **mech** — the normalized uniform measure on {0 < x < 1, 0 < y < sqrt(x)}:
  the physical domain (y < sqrt(x) <= (1+x)/2 keeps every transition
  probability positive). Package default for `model='K2P'`.
- **rect** — Lebesgue on (0,1)^2: an unphysical certification rectangle. It
  contains y > (1+x)/2, where P_ti < 0, so evidence values there can be
  legitimately negative (explicit opt-in as `model='K2P-rect'`).

**The rationality lemma (proved).** For either prior domain, the marginal
likelihood Z(T; u) of any N-site alignment with pattern-class counts u is an
exact rational number, with an a-priori denominator bound

    pair mode:  den(Z) | 256^N · lcm(1..hi)^10,  hi = N+1 (rect), 2N+3 (mech)
    gate mode:  den(Z) | 256^N · lcm(1..N+1)^5,

and the proof is constructive: it yields the ladder recurrences, the class
reduction, the staged contraction, and the JC degeneration that the engine
implements. The four ingredients:

1. **Moment ladders.** All prior dependence enters through the single-edge
   moments K_N(a,b) = ∫ (1+x+2y)^a (1+x-2y)^b (1-x)^{N-a-b} dπ(x,y). These
   satisfy proven first-order recurrences — two diagonal ladders (`phi_line`
   / `psi_line`), column starts, an anti-diagonal sweep, and an N-shift —
   and `K_table(N, dom)` fills the full triangle {a,b >= 0, a+b <= N} in
   O(N^2) exact rational operations. `K_expand` is an independent
   cross-check by direct multinomial expansion against the raw moment
   functional M(m,k) = ∫ x^m y^k dπ; no ladder step assumes M factorizes as
   M1(m)·M2(k) (false on the mech domain). `J_ladder` is the corresponding
   Jukes-Cantor ladder J_N(m).
2. **The 36-class atom table.** The 256 site patterns fall into 36 classes
   under the model's D4 symmetry: 8 classes of size 4 and 28 of size 8.
   Certified facts (recorded in `results/gates_abc.json`): 34 distinct
   monomials occur; 256·(pattern probability) has integer coefficients with
   l1-norm <= 64, attained; the 16 cherry-constant patterns form the three
   classes B = {AAAA, AAGG, AACC} (orbit representatives); the 36 classes
   fold onto the 15 JC classes. The table ships as
   `results/atom_table.json` (per class: the monomial atom 256·p_c and the
   count-basis atom G_c, with orbit, JC fold label, B membership flag).
3. **Staged collapsed contraction.** Split the count vector u = u_B + u_A
   with u_B supported on B. The B-class atoms are confined to a rank-6
   sublattice (asserted at build time), so the base array Bse(p,q,r) lives
   on a shared 6-D cone; the mixed cone V_{u_A} carries the remaining
   classes. Four streaming stages over the (w1,w2) / (w3,w4) / w5
   projections of supp(V_{u_A}) contract everything against the K-table in
   all-integer arithmetic after clearing the K-table's common denominator;
   Z comes back as one exact `Fraction` with the 4^{-6N} normalization.
   Proved cost bound: C <= T_NB^3 T_m^2 + T_NB^2 T_m^4 + T_NB T_m^5 + T_m^5
   with T_n = (n+1)(n+2)/2, N_B = |u_B|, m = |u_A|. The theorem holds for
   ANY split with u_B supported on B, so different splits must produce
   byte-identical Z — used below as a split-independence certificate.
4. **JC gate mode.** Marginalizing the transition index is exact at the
   ladder level: K^gate_N(a,b) = J_N(a), independent of b. The SAME staged
   engine therefore runs with b-marginalized atoms (3-D base, 5-D mixed
   cone) and the J-ladder kernel, and the result equals the JC evidence of
   the folded 15-class counts. The value-level monomial route, with gate
   moments M_gate(m,k) = 1/(m+k+1), is also implemented
   (`evidence_monomial`) and used as a cross-route at small N.

## Gates (all mandatory)

The `results/…` JSON artifacts and logs cited in this section (and the
independent exact result cited below) are the ORIGIN-TREE gate records; they
do NOT ship with this pinned copy (`pins/phylo_gkz/` carries only
`realdata/`). The engine claims are re-proven live from a fresh clone by the
shipped `phyloexact.validate` gates (V3 re-runs the six pinned K2P exact
values of gate (a), both domains); the paths below are kept as the historical
receipt names.

| gate | content | status |
|---|---|---|
| (a) | the six small-case exact values (N=1 AAAA, N=1 AGCT, N=2 AAAA+AGCT; both domains) against independently derived closed forms — e.g. Z(AAAA)_rect = 103/4096, Z(AAAA)_mech = 407213/155520000 | **PASS 6/6** (results/gates_abc.json) |
| (b) | N=2 and N=3 count vectors, both domains: AAAA+AGCT, AAGG+AACC, the asymmetric AACG+CAGT, and two N=3 cases — each against an independent brute-force evaluation, and each staged value cross-checked against the monomial route | **PASS 10/10 values + 10/10 cross-routes** (results/gates_abc.json) |
| (c) | gate mode: N=1..3 staged-gate == monomial route == the JC evidence of the folded counts; the dense N=20 point u = 20·e_AAAA: staged == an independent direct 3-D route, and matches a reference value computed by a separate implementation (59-digit numerator reproduced in full; denominator matched in length, 77 digits, and stored 20-digit prefix) | **PASS** (results/gate_c_n20.json; N=20 staged in 0.07 s) |
| (d) | fresh real-data locus: a mitochondrial tRNA-Gln quartet, N=68 | **PASS with an honest wall** — see below |
| ladders | ladder fill == direct expansion on full triangles N<=6, both domains; spot entries at N=20 and N=68; the N-shift identity on the full triangle N=20→21; the gate degeneration K^gate_N(a,b) = J_N(a) on the full N=5 triangle | **PASS** (results/gates_abc.json; the N=68 tables fill in ~0.03 s for both domains together) |

## Gate (d): honest account

Data: a mitochondrial tRNA-Gln quartet (Rfam RF00005 seed alignment; Mouse
V00711 / Rat X14848 / Chicken X52392 / Xenopus M10217; split 12|34), 68
usable sites, shipped at `pins/phylo_gkz/realdata/trnaq_quartet.fasta`. The
engine's 36-class counts fold exactly to the recorded JC 15-class counts
(`pins/phylo_gkz/realdata/counts_trnaq_rf00005.json`). K2P split: **N_B = 43**
(AAAA 35, AAGG 4, AACC 4), **m = 25**.

1. **Full-locus K2P pair mode: WALLED, not attempted.** Staged cost
   C(N_B=43, m=25) = 2.03e16 exact multiply-adds (base cone 9.70e8 points,
   mixed cone 5.33e12 points). At the engine's measured 5.2-6.1e6 exact
   madds/s: ~120 years; even at ~1e9 ops/s (compiled modular arithmetic,
   which this engine deliberately does not use), 0.64 years. N = 68 total
   sites is within reach, but m = 25 mixed-class sites is far above the
   small-m requirement of the contraction. (results/trnaq_pair.json,
   `full68_wall` record.)
2. **Full locus through the gate projection (any-N route): PASS,
   byte-identical.** The N=68 dataset run in gate mode (b-marginalized
   staged contraction, J-ladder kernel) reproduces the exact JC evidence
   for 12|34 computed independently by a separate JC pipeline using
   modular/CRT arithmetic (its exact result record, not shipped)
   byte-identically: 188-digit numerator and 302-digit denominator. Work:
   3-D base 61,754 points + 5-D mixed cone 4.42M points in the array build;
   6.0e8 madds in the contraction. This is a real-data N=68
   exactness certificate for the ladder + staged-contraction +
   integerization path. (results/trnaq_gate68.json)
3. **K2P both-domain evidence on the largest prefix that fits: sites 1..16
   (an honest truncation, labeled as such in the artifact).** A probe at
   L=18 estimated 8.1e8 madds/domain, just over the 8e8 budget; L=16 was
   chosen (N_B=7, m=9; base 12,306 points; mixed cone 3,436,284 points).
   Values (results/trnaq_pair.json):
   - rect: Z = -314672935936989524005688538974833797017845318860209 /
     1255706428583969424044342088071408669059180420736580556767328037065929523200000000
     (negative — genuine, see below)
   - mech: Z = 3.956...e79 / 9.622...e111 (positive; the 80- and 112-digit
     exact fractions are in the JSON). Walls: build 43.5 s; contraction
     62.7 s (rect) / 72.9 s (mech) at ~3.8e8 madds each; both denominators
     divide the a-priori bound.
   - **Verification of these fresh numbers** (they exist nowhere else):
     (i) at L=12, a direct UNSTAGED contraction of the full 10-D lattice
     (18.9M-point V, pure `Fraction` arithmetic, no split, no
     integerization) equals the staged engine byte-identically, both
     domains (results/pair_direct_L12.log); (ii) at L=16, the
     split-independence certificate: the AAAA-only base split (N_B=6,
     m=10, 7.86M-point mixed cone) reproduces both values byte-identically
     through a different factorization (results/pair_split.log).
   - **The rect sign is a feature of the domain, not a bug:** the
     certification rectangle contains y > (1+x)/2, where P_ti < 0; at this
     count vector (odd transition multiplicities) the negative region
     dominates. On the mech domain, y < sqrt(x) <= (1+x)/2 keeps every edge
     factor positive, so Z_mech > 0 — as observed. Use the mech domain for
     physical anchors, or state the sign caveat when quoting rect values.

## Anchor scale practically reachable

Measured single-core exact-rational rates: staged contraction 5.2-6.1e6
madds/s; array builds ~1e6 dictionary-convolution ops/s. Practical
envelope:

- **K_N(a,b) ladder tables (both domains): any N.** O(N^2); the N=68
  tables fill in ~0.03 s. Denominator bounds come with the ladder for free.
- **Gate-mode (JC-projection) evidence: any realistic N.** The real N=68
  locus runs in ~5 min; the cost is JC-shaped ((N_B+1)^3 base + m-cone).
- **Full K2P pair-mode evidence (the ts/tv-resolving register, both 2-D
  domains): N ≲ ~30 total with m = |u_A| ≲ ~10, N_B ≲ ~20.** Concretely:
  keeping estimated ops/domain below ~8e8 (a 2-10 min contraction) holds
  from (N_B, m) ≈ (7, 9) — the L=16 run above, 2.5 min/domain end-to-end —
  up to about (9, 9); m = 11 pushes the mixed cone to ~2e7 points and the
  build+contract to the hour scale; m ≳ 13 and/or N_B ≳ 25 are out
  (mixed-cone memory, base-build time). Synthetic anchor count vectors can
  be CHOSEN inside this envelope; a real locus qualifies iff it is short
  AND mixed-poor.
- A compiled modular/CRT backend would buy a further ~200x and extend the
  full engine to N ≈ 40-60. It is deliberately not built: this engine stays
  in the single-Fraction exact register (no CRT reconstruction), which is
  what calibration anchors need — each anchor is one exact rational whose
  denominator divides the a-priori bound.

## Files

- `engine.py` — the library: ladders, atom table, staged contraction, gate
  mode, the monomial reference route, the cost model, FASTA/count helpers.
- `results/` — the gate artifacts (origin-tree records; NOT shipped with this
  pinned copy — see the note under "Gates"):
  - `gates_abc.json` — gates (a), (b), small-(c), and the ladder
    certification (named checks; the failure list is empty).
  - `atom_table.json` — the 36-class atom table.
  - `gate_c_n20.json` — the dense N=20 gate point.
  - `trnaq_gate68.json`, `trnaq_pair.json` — the gate (d) records.
  - `pair_direct_L12.log`, `pair_split.log`, `gate68.log`, `pair.log` —
    run logs for the cross-checks above.
