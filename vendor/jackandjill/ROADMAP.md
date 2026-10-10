# Known limitations and future work

See `README.md` 'Experimental features' for the interfaces that may still
change; `AMBIGUITIES.md` records the readings adopted where `SPEC.md`
leaves a choice open.

## Known limitations

1. **K2P under `register='auto'` has no seconds budget.**  Inside the exact
   pair-mode lane's (N, m, N_B) envelope `auto` IS the exact lane, whose wall
   on a 20-30-site quartet with a handful of mixed sites can be minutes to
   hours of CPU; `register='R3'` returns the graded estimate at once (GUIDE,
   'COST UNDER AUTO').  The JC69 lane has a measured auto envelope
   (`router.JC_AUTO_ENVELOPE`); K2P does not.
2. **The GM (general Markov) R3 route is withheld.**  The front door refuses
   it by name on every install: a GM point has no cross-build reproduction
   bound a verifier could check.  The GM R1 / R2 scope certificates and the
   lane's calibration discipline are served and gated.
3. **A non-editable build is refused by name.**  The package runs from its
   source tree (`pins/`, the pages and the examples beside the package
   directory); use `pip install -e .` or put the directory on `PYTHONPATH`.
   An editable install prints a setuptools deprecation notice about the
   `license` table in `pyproject.toml`; the install is unaffected.
4. **The exact adequacy route's float views are libm views.**
   `D_nats_per_site` and the per-site log-losses on the `'R1'` route of
   `px.check_adequacy` are `log(num) - log(den)` of the exact backing
   integers (good to ~1e-14 nats/site, not correctly rounded); the exact
   integers the certificate carries are what the verifier binds.  The `'R2'`
   route's views are directed roundings of certified bounds.
5. **The adequacy estimate route's reproduction bound carries an absolute
   allowance** beside the Monte-Carlo standard-error term (SPEC states the
   bound); it serves honest use, like the rest of the verifier.
6. **The hill scan's MANIFEST hashes are second reads** of the rows file and
   of `scan.py`, not the parsed / executed bytes; the sidecar checkers bind a
   scan's outputs to the caller's own witness and catch honest corruption,
   they are not a boundary against a writer of both files (GUIDE, 'THREAT
   MODEL').
7. **`examples/msc_quartet_plugin.py` mis-assigns pendant lengths on some
   histories.**  `unrooted_quartet()` returns the leaf order in which the five
   branch lengths are listed, but `MSCQuadrature` scores every history against
   fold counts read in the fixed order of `TOPO_PERM[key]`, so histories whose
   first cherry is (3,4), or whose joined leaf is the larger of the two
   remaining leaves, get pendant lengths on the wrong leaves (up to ~24 nats
   on a generic 300-site alignment).  Only the worked example is affected; no
   register lane uses it, and gate V35's identities (no-data topology
   probabilities, the theta -> 0 limit) do not see it.
8. **Pages are read as UTF-8 on any locale.**  A host whose Python runs with
   UTF-8 mode and locale coercion both disabled AND a `TMPDIR` containing
   non-ASCII bytes can still fail inside the standard library's path
   handling; set `PYTHONUTF8=1` or an ASCII `TMPDIR` there.
9. **Two measurement receipts under `pins/r2_measure/` write bare `Infinity`
   tokens** in their own wrapper fields for a one-sided leg (GUIDE, 'JSON
   CONVENTIONS'); the embedded certificates are RFC 8259 JSON.

## Future work

- A compiled fast path for the exact JC69 evaluator (the pure-Python gate
  cone is the wall under `auto` at larger m).
- An informationless-quartet gate: detect windows whose site patterns carry
  no topological signal before any evidence is computed, and label them by
  name instead of estimating them.
- Fix the MSC quartet example (item 7): permute the pendant lengths into the
  counts' reading order per split key, with a Monte-Carlo referee as its gate.
- Settle the experimental interfaces listed in `README.md`.
- A measured seconds budget for K2P under `register='auto'` (item 1).
- Re-bank the R3 calibration tables on the current estimator modules alone.
- Offer the GM R3 route once its certificate carries a reproduction bound a
  verifier on another build can check (item 2).
- Replace the remaining honest-use-scope shortcuts (items 5 and 6) by
  construction.
