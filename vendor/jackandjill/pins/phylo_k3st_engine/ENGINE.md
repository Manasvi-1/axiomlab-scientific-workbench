# K3ST micro-engine (exact quartet evidence, Kimura three-substitution-type)

This directory pins the exact-evidence engine for quartet trees under
K3ST: the Abelian group model on Z2 x Z2 with three substitution rates
alpha (transitions A<->G, C<->T), beta (transversions A<->C, G<->T) and
gamma (transversions A<->T, G<->C); K2P is beta = gamma. The `phyloexact`
package wraps `engine.py` read-only as the R1 (exact) micro lane for the
model strings `'K3ST'` / `'K3ST-phys'` / `'K3ST-rect'`. All arithmetic is
exact — `fractions.Fraction` and Python ints; no modular arithmetic, no
floats anywhere on a value path. Every value ships as one exact rational
whose denominator divides an a-priori bound.

## Mathematical basis

**Setup.** Unrooted quartet 12|34 (pendant edges e1..e4, internal edge e5),
uniform root, states A=(0,0), G=(1,0), C=(0,1), T=(1,1) in the Klein group.
The kernel is a function of the difference, so the characters diagonalize
it (Hadamard conjugation): with the per-edge spectral variables
p = exp(-2(beta+gamma)t), q = exp(-2(alpha+gamma)t), r = exp(-2(alpha+beta)t)
the transition probabilities are the four Hadamard rows

    4P(eq) = 1+p+q+r,  4P(alpha) = 1+p-q-r,  4P(beta) = 1-p+q-r,  4P(gamma) = 1-p-q+r,

which at q = r = y, p = x are the K2P factors of the pinned K2P engine
(same tree, edge and root conventions).

**The rationality lemma (proved; full statement and proof in
`phyloexact/lanes/k3st.py` and `MODELS.md`).** (i) 256 p_s is the sum over
the 64 even characters of chi(s) times a monomial with at most one of
(p_e, q_e, r_e) per edge: an integer polynomial with 64 terms of
coefficient +-1; p_s depends on s only through its translation class (64
classes of size 4, the sufficient statistic). (ii) Under any product prior
Z = 256^{-N} sum_m W_u(m) prod_e M_e(m_e) with W_u the integer atom
convolution, so Z is rational whenever the per-edge moments
M(a,b,c) = int p^a q^b r^c dpi are rational on a+b+c <= N. (iii) Two
pinned domains:

- **rect** — Lebesgue on (0,1)^3: M = 1/((a+1)(b+1)(c+1));
  den(Z) | 256^N lcm(1..N+1)^15. The certification rectangle (unphysical in
  part: Z may legitimately be negative there; explicit opt-in).
- **phys** — Lebesgue on the physical image {0<p,q,r<1: p>qr, q>pr, r>pq}
  of the rate-time orthant (the K3ST analogue of the K2P mech domain
  {y < sqrt x}); the substitution (alpha t, beta t, gamma t) -> (p,q,r) has
  Jacobian 16pqr, so M = 2/((a+b+2)(a+c+2)(b+c+2)) (closed form; gate V35
  reproduces it by sympy integration over the rate-time orthant at six
  exponent triples and by numerical integration over the region in
  (p,q,r) coordinates at two triples within the gate's stated tolerance);
  volume 1/4 per edge (rate-times iid Exponential(rate 4));
  den(Z) | 256^N lcm(1..N+2)^15.  Package default.

What is NOT rational: fixed rate ratios trace the curve (p, p^s, p^s') with
s, s' the ratio-dependent exponents (moments 1/(a+sb+s'c+1), rational iff
s, s' are), marginalizing the ratios produces logarithms, bounded-uniform
rate-time priors produce exp(-kT), non-integer Gamma shapes produce
algebraic irrationals. None is served.

## Engine routes

- `evidence_k3st(u64, dom)` — the count-basis route: site atoms as the 16
  internal-state histories of per-edge substitution TYPES, packed-key
  sequential site convolution, and the kernel table
  K_N(n_eq, n_alpha, n_beta, n_gamma) = int F_eq^.. F_alpha^.. F_beta^..
  F_gamma^.. dpi filled by exact expansion against the moment functional
  (no ladder is assumed; every entry is the definition evaluated). One
  closing `Fraction` division produces Z.
- `evidence_monomial(u64, dom)` — the Fourier route of (i)-(ii): pattern
  polynomials multiplied out, moments applied monomial by monomial; no
  internal-state sum, no kernel table. The battery's independent
  cross-route at tiny N.
- Collapse domains `'k2p-rect'`, `'k2p-mech'`, `'jc'` — the same count-basis
  contraction on the K2P sub-manifold q = r (and p = q = r) against the K2P
  engine's moment functionals: the value equals the shipped K2P (resp.
  JC69) engine's exact value byte for byte. This is the beta = gamma
  positive control against a DIFFERENT engine (ladders + staged
  contraction there; expansion + convolution here).

Reference values (all three routes agree; the collapse values are the K2P
engine's own gate (a) numbers):

    Z({AAAA:1})_rect = 103/4096          Z({AAAA:1})_phys = 93187/5159780352
    Z({AAAA:1})_k2p-rect = 103/4096      Z({AAAA:1})_k2p-mech = 407213/155520000
    Z({AAAA:1})_jc = 103/4096

## Envelope (measured, not estimated)

The cost measurement is the shipped receipt
`pins/frontier_measure/K3ST_MEASURE_n6.json` (`scripts/k3st_measure.py`,
producer block naming the package state; sha-pinned in
`phyloexact/lanes/_pins.py`; gate V36 recomputes its gate-corner and small-N
rows through this engine and checks its fence against the router). Per N it
runs one-class, two-class and five random all-distinct-class compositions
on both domains, plus at N = 5 the gate's own all-distinct corner (V35
check (e)); every row carries the packed-key support, the wall, the exact
value and the a-priori bound check. The support is domain-independent.

| N | max packed-key support OVER THE RECEIPT'S COMPOSITIONS (not over all count vectors) | calls |
|---|---|---|
| 1 | 16 | 14 |
| 2 | 256 | 14 |
| 3 | 3,680 | 14 |
| 4 | 49,984 | 14 |
| 5 | 650,240 | 16 |
| 6 | 4,475,388 | 14 |

The walls per composition and domain are in the receipt, not here. The
receipt's own fence (`fence_N_max`, the largest N at which every
composition completed within the receipt's per-call budget) covers the
router's admission envelope (enforced by the router and the lane preflight
through ONE shared feasibility test, `router.k3st_feasible`): **N <= 5**,
one site inside the receipt's fence. Beyond it the refusal names N, the
limit and the receipt. The engine is exact at any N; the support grows by
about an order of magnitude per added site at the all-distinct corner (it
is the number of distinct per-edge type-histogram vectors reachable by N
sites), and no collapse of the K2P base-cone kind is implemented here --
that is a measured wall of this micro engine, not a limit of the lemma.

## Files

- `engine.py` — the library: Klein group and Hadamard rows, translation
  classes, Fourier pattern polynomials, the moment functionals (both
  domains and the three collapse functionals), the kernel table by exact
  expansion, packed-key site convolution, the count-basis evidence, the
  monomial cross-route, the a-priori denominator bounds and a single-site
  closed form.
- `ENGINE.md` — this document.

Both files are sha-pinned by the package (`phyloexact/lanes/_pins.py`);
gate V35 exercises the engine end to end.
