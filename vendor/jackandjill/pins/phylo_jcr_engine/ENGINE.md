# JC+R micro-engine (exact quartet evidence, integer-rate JC mixtures)

This directory pins the exact-evidence engine for quartet trees under JC+R:
Jukes-Cantor with r integer rate classes on the ladder (1..r) and mixture
weights drawn from Dirichlet(1,..,1). The `phyloexact` package wraps
`engine.py` read-only as the R1 (exact) micro lane for model strings
`'JC+R'` / `'JC+R<r>'`. All arithmetic is exact — `fractions.Fraction` and
Python ints; no modular arithmetic, no floats anywhere on a value path.
Every value ships as one exact rational whose denominator divides an
a-priori bound.

## Mathematical basis

**Setup.** Unrooted quartet 12|34 (pendant edges e1..e4, internal edge e5),
uniform root, JC69 in the x-parameterization: per edge e the spectral
variable x_e = exp(-4 beta_e t_e), transition probabilities
P_same = (1+3x)/4 and P_diff = (1-x)/4, branch prior x_e ~ U(0,1) i.i.d.
over the 5 edges. A site in rate class j evolves with all rates multiplied
by j, so its spectral variables exponentiate: x_e -> x_e^j. The substitution
is exact for every real multiplier but keeps the per-site likelihood a
POLYNOMIAL in x_e only for integer multipliers — that is why the model
class pins integer rates. Mixture weights (w_1..w_r) ~ Dirichlet(1,..,1)
(uniform on the simplex, a proper prior); each site draws its class
i.i.d.; per-site likelihood for leaf pattern s:

    p_s^mix(x, w) = sum_j w_j p_s^JC(x_1^j, ..., x_5^j).

This is the exact-register analog of discrete rate heterogeneity — NOT
discrete-Gamma (+Gamma4), whose quantile-mean rates are irrational and
destroy exact rationality. JC relabeling symmetry (full S4) survives the
mixture, so the sufficient statistic is the 15-class fold count vector.

**The rationality lemma (proven).** For every count vector u (N = |u|),
every r >= 1: Z(T; u) is an exact rational with a-priori denominator bound

    den(Z) | 256^N * lcm(1..r*N+1)^5 * (N+r-1)!/(r-1)!.

The proof is constructive and the engine implements it directly — the
atom/lattice factorization

    Z = 256^{-N} sum_{(m,k)} W_u(m,k) * prod_e 1/(m_e+1) * M_w(k),
    M_w(k) = prod_j k_j! * (r-1)! / (N+r-1)!,

where the integer atoms A_c = 256 p_c^mix have per-edge exponent support
{0, 1, .., r} with all five edges of a site sharing one class index and
w-degree exactly 1, and W_u is the N-fold convolution of the atoms over
the joint (edge-exponent, class-count) lattice. `evidence_jcr` builds W_u
by sequential site convolution on packed integer keys (field widths sized
so no cross-field carry can occur) and contracts in all-integer
arithmetic after clearing the moment table's common denominator; one
closing `Fraction` division produces Z.

**Independent second route.** `evidence_split_route` computes the same Z
through a different factorization — integrate the weights analytically per
rate-class split, then contract each split's pure-x lattice separately.
Its intermediates share nothing with the main route beyond the atom
table; byte-identical agreement is the split-independence certificate the
validation battery checks.

**Reduction laws (all battery-gated).**
- r=1 IS plain JC69 (point-mass weight, unit multiplier): the engine's
  r=1 value must equal the package's JC69 R1 evidence byte-identically on
  the same data — checked as an exact oracle through two different engines.
- Degenerate corner w = e_1: conditioning all weight on class 1 reduces to
  plain JC for any r (`stretched_jc_value` at rho=1).
- N=1 decomposition: Z = (1/r) sum_j Z_JC(rho_j) — holds ONLY at N=1 (the
  shared weights and shared edge variables couple sites at N >= 2).

**Reference values** (two-route-verified closed forms; r=2, ladder (1,2)):

    Z({AAAA: 1})          = 11671/663552
    Z({AAGT: 1})          = 7741/1990656
    Z({AAAA: 1, AAGT: 1}) = 259363151/4246732800000

and the r=1 gate value Z({AAAA: 1}) = 103/4096 — the same anchor number as
the JC/K2P chain. The import-time self-check asserts the three classical
single-site JC values against the atom table before any evidence is served.

## Envelope (measured, not estimated)

The convolution support grows steeply with both N and r: the stretched
lattice reaches (r*N+1)^5 per-edge points times an (r-1)-dimensional
class-count simplex, and the measured mixture-core density tracks the
dense cap — there is no recompression collapse like the plain-JC or K2P
base cones. Measured single-core cost grid on the validation host
(worst composition per cell; the support is composition-insensitive at
matched N, walls vary mildly with coefficient size):

| r | N | support | wall (min-max over compositions) |
|---|---|---|---|
| 1 | 10 | 46,189 | 0.25-0.31 s |
| 1 | 14 | 216,567 | 2.5-3.0 s |
| 1 | 16 | 404,345 | 5.0-6.2 s |
| 1 | 18 | 704,425 | 11-14 s |
| 2 | 6 | 136,258 | 0.64-0.85 s |
| 2 | 7 | 342,060 | 2.2-2.8 s |
| 2 | 8 | 761,416 | 7.7-9.1 s |
| 2 | 9 | 1,544,272 | 20.5 s (constant composition; series stopped) |
| 3 | 4 | 72,702 | 0.24-0.34 s |
| 3 | 5 | 401,861 | 2.0-2.3 s |
| 3 | 6 | 1,633,376 | 13-14 s |

Admission envelope (enforced by the router and the lane preflight through
ONE shared feasibility test): **r <= 2, N <= 14 at r=1, N <= 8 at r=2** —
the last all-composition seconds-scale rows of the grid. Beyond the
envelope the refusal names the parameter and the limit. There is no
locus-scale exact JC+R register at any r: the measured core-density
exponents (~n^6.7 at r=2 rising to ~n^8.2 at r=4) put a tRNA-scale locus
at about 1e19 multiply-adds, 5.6-6.5 orders of magnitude beyond
feasibility, robust to basis order, fit model, and any monotone
extrapolation — the boundary ships as a scope certificate, not a wall of
silence.

## Files

- `engine.py` — the library: fold classes and integer JC atoms (built from
  first principles, with an import-time value self-check), the mixture
  atoms, sequential packed-key convolution, the evidence contraction, the
  independent split route, the denominator bound, and the reduction
  helpers.
- `ENGINE.md` — this document.

Both files are sha-pinned by the package (`phyloexact/lanes/_pins.py`);
gate V24 exercises the engine end to end.
