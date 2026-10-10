# L4 — the score-gap certificate (spec)

Status: SPEC + checker (`l4_check.py`). This is the ONLY tree-level
certificate consistent with the certified-inputs fence (H3): it certifies
an arithmetic fact about the assembler's own scores, never tree
correctness.

## 1. Setting

An assembler (wASTRAL, wQFM, or any weighted-quartet method) is given
quartet weights `w_q` (q ranges over the emitted weighted quartets) and
returns a tree `T̂`. Its objective for a tree `T` is the weighted quartet
score

    S(T) = Σ_q w_q · I_T(q),        I_T(q) ∈ {0,1}  (T displays quartet q).

Each computed weight `w_q` carries a certified error bound `b_q ≥ 0`
against the true/intended weight `w*_q`:

    |w*_q − w_q| ≤ b_q.

The bounds have a **register**: `proven` (exact/anchored, a theorem covers
them) or `measured-empirical` (e.g. the R3 calibration deviations, which
are *measured-empirical off-anchor* — no theorem transfers anchor-measured
error off the anchor set).

## 2. What counts as a scored candidate

**A scored candidate is a tree whose score `S(T)` the assembler actually
computed and reported in this run. The certificate quantifies over the
scored candidate set `C` ONLY. NO claim of any kind is made over unscored
tree space — not "best tree", not "global optimum", not "correct
topology". If the assembler scored 12 trees, the certificate is a
statement about those 12 trees.**

The returned tree `T̂` must itself be in `C` with a reported score.

## 3. The certificate statement

Let `C` be the scored candidates, `T̂ ∈ C` the returned tree. Define for
each rival `T ∈ C \ {T̂}` the observed gap and the error budget

    Δ(T)  = S(T̂) − S(T)
    B(T)  = Σ_{q ∈ D(T̂,T)} b_q,     D(T̂,T) = {q : I_T̂(q) ≠ I_T(q)}.

If the per-pair differing sets `D(T̂,T)` are not supplied, the checker
uses the conservative global budget `B = Σ_q b_q ≥ B(T)` (valid because
`|I_T̂(q) − I_T(q)| ≤ 1`).

**L4 certificate.** IF for every scored rival `T ∈ C \ {T̂}`

    Δ(T) > B(T)          (strict, exact rational arithmetic)

THEN for every admissible true weight vector (`|w*_q − w_q| ≤ b_q` for all
q) the true scores satisfy `S*(T̂) > S*(T)` for every scored rival — i.e.
the ranking of `T̂` above every other scored candidate is invariant to all
numeric error in the weights.

## 4. The exact arithmetic

For any rival `T`:

    S*(T̂) − S*(T) = Σ_q w*_q (I_T̂(q) − I_T(q))
                  = Δ(T) + Σ_q (w*_q − w_q)(I_T̂(q) − I_T(q)).

The perturbation term is bounded in absolute value by
`Σ_{q ∈ D(T̂,T)} b_q = B(T)` since the indicator difference vanishes off
`D(T̂,T)` and is ±1 on it. Hence `Δ(T) > B(T)` forces
`S*(T̂) − S*(T) ≥ Δ(T) − B(T) > 0`. ∎

All checker arithmetic is exact: scores, weights, and bounds enter as
decimal/rational strings and are compared as `fractions.Fraction` —
no float compare anywhere on the certificate path (rule:
no float round-trips on exact-register paths).

## 5. Register law (downgrade is explicit, never silent)

The certificate's register is the WEAKEST register among its inputs
(weaker-of-two law):

- `b_q` all **proven** → certificate register `L4-proven`:
  "ranking among scored candidates is invariant to all numeric error in
  the weights."
- any `b_q` **measured-empirical** (e.g. calibration
  deviations are measured on the R1-exact anchor set, empirical off it)
  → certificate register **downgrades to `L4-measured-empirical`**, and
  the certificate SAYS SO in its own text: the invariance statement is
  conditional on the empirical bounds actually bounding the error; no
  theorem guarantees that off-anchor. The downgrade is stamped in the
  `register` field and in `register_statement`; it is never silent and
  never omitted.
- bounds missing for any weight → NO certificate. The checker emits a
  **scope certificate** naming exactly which inputs are missing
  (vocabulary: user-facing refusals are "scope certificates").

## 6. Failure modes → scope certificates

`l4_check.py` never fails silently. If the certificate cannot issue, it
emits a scope certificate naming the shortfall:

- `gap-not-cleared`: some rival has `Δ(T) ≤ B(T)`; the scope certificate
  names the rival, its exact `Δ(T)`, `B(T)`, and the shortfall
  `B(T) − Δ(T)` as exact rationals.
- `returned-tree-not-scored`: `T̂ ∉ C`.
- `missing-bounds` / `missing-scores` / `malformed-input`: named field
  list.
- fewer than 2 scored candidates: `nothing-to-rank` (a 1-element ranking
  is vacuous; L4 refuses to dress it as a certificate).

## 7. Relation to L1 (binding, conditional language)

L4 is about the assembler's arithmetic, not about the truth. For lemma L1:
regime (a) FORM-E + limit law is VERIFIED for the pinned caterpillar shape
(asymptotic, large-N); FORM-G (explicit γ₀ on a declared region) is not
verified, so no γ₀ and no sample-complexity sentence may appear here.
Every L4 certificate carries verbatim:

> "these weights are certified per-quartet inputs; lemma L1 regime (a) is
> proven (FORM-E: expected weights asymptotically favor the true quartet
> under MSC+JC, pinned caterpillar species shape only); no claim about the
> assembled tree follows — finite-N dominance regions, the balanced species
> shape, rate statements, and quintets remain open, and tree-level language
> further waits on L2 (prove pipeline, in progress)"

An `L4-proven` certificate still certifies only ranking-invariance among
scored candidates given the weights — certified INPUTS, not certified
trees.
