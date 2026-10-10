"""Pinned artifacts + the resource-resolution layer.

Every pinned artifact resolves in order:

  (a) $PHYLOEXACT_PIN_ROOT/<relpath>  (or ``--pin-root`` on the validate
      CLI, which sets the same override),
  (b) <bundle root>/<relpath>  (the directory containing the ``phyloexact``
      package -- bundle-local data ships next to the code).

The FIRST existing path serves the bytes.  PIN_SHA256 stays the authority
regardless of which path served them: any single-file pin with a recorded
hash is content-verified on EVERY resolution (pin_path hashes the served
file each time it is asked for the path: no per-process cache on the
content check, so a file edited in place after an earlier verification in
the same process refuses on the next read), and a mismatch raises
PinIntegrityError (never a silent fallthrough to another layer -- if the
resolved copy is corrupt, validate must FAIL, gate V15).  A record that is
PARSED from the served bytes (the R3 calibration tables, lanes.r3) hashes
the very bytes it parses.  Directory pins resolve by existence only; their
per-file byte authority lives in the gates that read them.

The bytecode law: a pinned module is EXECUTED from the bytes that were
hashed.  load_pinned reads a pinned source once, holds those bytes to the
authority and compiles them itself (PinSourceLoader); the standard source
loader's cache lookup -- a __pycache__ .pyc whose header matches the
source's mtime and size is executed in place of the source, and no sha
check reads it -- is never used.  Every module under the shipped pins
tree, however it is imported (a package put on sys.path such as the R3
estimator package, the spectral kit, the K2P engine's lemma machinery; a
submodule of one), is governed by the pin layer's finder at the head of
sys.meta_path and executes through the same loader, a pinned file held to
its authority AS IT IS IMPORTED; and while any pin-layer load runs,
bytecode caching is off for the whole interpreter (bytecode_off:
sys.dont_write_bytecode set, the cache location redirected to a private
empty directory, the import caches invalidated), so the engines' own
chained loads (enclosure_v3 -> enclosure_v2 -> enclosure through
importlib.util.spec_from_file_location) compile from source too.
A pin-table MODULE that lives outside the pins tree -- the five lane
modules whose sha is the sole engine identity of their certificates
(gm_lane, r0_general_lane, adequacy_lane, free_r2_lane, jcr_r2_lane
under phyloexact/lanes/) and every other .py the pin table names,
wherever it lives -- is governed by the same finder BY PIN KEY: it is
imported as a submodule of the package (phyloexact.lanes.<x>) and still
executes through PinSourceLoader from its verified source bytes with no
bytecode cache read or written and numba's cache redirected while its
body runs (the @njit(cache=True) kernels of the GM lane compile from the
source, never from an .nbi / .nbc beside it); and the identity of such a
module is held on the LIVE OBJECT, not only on the disk bytes:
pin_path / pin_sha256 / engine_id refuse by name (hold_live_module) when
the module of that name in sys.modules was executed by any other loader,
from a bytecode cache, or from a file other than the one the pin
resolves to -- so a stale .pyc beside a lane module is neither executed
nor passed by the identity row.  Gate V36 plants a stale .pyc beside a
pinned engine, beside an R3 package module and beside a pinned lane
module, and a stale numba cache beside the GM lane, and holds the pin
layer to the SOURCE's behaviour with the standard loader as the control.

The WHOLE package under the law: the finder governs every module under the
package directory (<bundle>/phyloexact -- the lanes' computational helpers
zoo, _fastzoo, zoo_r2, r0, r1, r2, r3, jcr, _pool, saturated, the verifier,
the front door, the subpackages hill and quintet, every phyloexact.* module),
pinned or not: each is compiled from its source bytes by PinSourceLoader with
bytecode caching off while its body runs (numba's cache directory redirected
at decoration time), so no __pycache__ .pyc and no .nbi / .nbc beside any
package source is ever executed or hit -- a stale cache beside an unpinned
helper of a pinned lane (zoo.py, _fastzoo.py: the value-determining code the
adequacy and free-kappa R3 routes compute through) once changed an emitted
value with every identity row green.  The identity of the delivered code is
the source bytes actually compiled (lanes._pins.package_tree_sha hashes them;
__pycache__ is never part of the tree and can never be part of the
identity).  The boundary: the package's own entry (phyloexact/__init__.py),
lanes/__init__.py and this module execute BEFORE the finder exists and are
the law's hosts -- a stale .pyc beside one of THEM is outside what an
in-process pin layer can hold (the standard loader's own trust in a
mtime/size-matched cache); every other module of the package is governed.
The package's BY-PATH loads, which no import statement reaches the finder
for, execute through this module's loader too: the quintet subpackage's
vendored exact-register engine (quintet._load_file_module, the bytes
compiled held to its PROVENANCE table) and the shipped example plug-ins and
ship / scrub scripts the gates read by path (validate._load_source_module);
gate V36 plants a stale .pyc beside each and holds the governed load to the
source with the standard loader as the control.
Gate V36 plants a stale .pyc beside zoo.py (hky_params_from_u changed): the
governed adequacy R3 route serves the source's table, the standard loader
(the control) executes the plant, and the control's certificate is refused
by name in the governed tree.
"""
import contextlib
import importlib
import importlib.abc
import importlib.util
import json
import os
import sys
import tempfile

# (nothing of the package is imported here: this module installs the finder
# that governs every later import of the package, so it runs before any
# package module it would otherwise import through the standard loader)

# ---- the pin table: bundle-relative paths under pins/. ----
PIN_RELPATH = {
    "r0_decidability": "pins/phylo_bio/decidability.py",
    "r0_recode": "pins/phylo_bio/recode.py",
    "r1_engine": "pins/phylo_k2p_engine/engine.py",
    # the x0 adversary machinery the pinned K2P engine imports at import time
    # (its pattern polynomials / orbit tables: value-determining for the R1
    # K2P lanes), pinned so the finder holds its bytes to an authority AS IT
    # IS IMPORTED (an unpinned chained load was compiled from source but
    # never sha-checked)
    "r1_engine_x0_common": "pins/phylo_k2p_engine/x0/common.py",
    "r1_engine_md": "pins/phylo_k2p_engine/ENGINE.md",
    "jcr_engine": "pins/phylo_jcr_engine/engine.py",
    "jcr_r2_lane": "phyloexact/lanes/jcr_r2.py",
    "r2_rigor_jcr": "phyloexact/lanes/RIGOR_JCR_R2.md",
    "jcr_engine_md": "pins/phylo_jcr_engine/ENGINE.md",
    "k3st_engine": "pins/phylo_k3st_engine/engine.py",
    "k3st_engine_md": "pins/phylo_k3st_engine/ENGINE.md",
    "r2_enclosure": "pins/phylo_r2_enclosure/enclosure.py",
    "r2_rigor": "pins/phylo_r2_enclosure/RIGOR.md",
    "r2_enclosure_v2": "pins/phylo_r2_enclosure/enclosure_v2.py",
    "r2_enclosure_v3": "pins/phylo_r2_enclosure/enclosure_v3.py",
    "r2_rigor_v3": "pins/phylo_r2_enclosure/RIGOR_V3.md",
    "r2_rigor_v2": "pins/phylo_r2_enclosure/RIGOR_V2.md",
    "r2_gate_results_v3": "pins/phylo_r2_enclosure/GATE_RESULTS_V3.json",
    "r2_provenance": "pins/phylo_r2_enclosure/PROVENANCE.json",
    "r3_pkg": "pins/phylo_r3_package",
    # the R3 estimator package's value-determining modules, sha-pinned so an
    # R3 certificate carries ONE sha-bound engine identity (r3_estimator)
    # and the module graph it ran on (package_files on the engine block)
    "r3_estimator": "pins/phylo_r3_package/certified_evidence/estimator.py",
    "r3_engine": "pins/phylo_r3_package/certified_evidence/engine.py",
    "r3_models": "pins/phylo_r3_package/certified_evidence/models.py",
    "r3_prior": "pins/phylo_r3_package/certified_evidence/prior.py",
    "r3_fastlik": "pins/phylo_r3_package/certified_evidence/fastlik.py",
    "r3_fastlik_k2p": "pins/phylo_r3_package/certified_evidence/fastlik_k2p.py",
    "r3_k2p": "pins/phylo_r3_package/certified_evidence/k2p.py",
    "r3_calibration": "pins/phylo_r3_package/certified_evidence/calibration.py",
    # the served modes' remaining value-determining modules, pinned (the
    # survey engine of mode='survey', the dataset fold every mode reads, the
    # register label, the package entry that binds the names): an edited
    # survey.py once moved a front-door survey point with every identity
    # row green; bound on the R3 identity row from certificate format 0.2.1
    # (lanes.r3.R3_PACKAGE_PINS_SINCE)
    "r3_survey": "pins/phylo_r3_package/certified_evidence/survey.py",
    "r3_dataset": "pins/phylo_r3_package/certified_evidence/dataset.py",
    "r3_registers": "pins/phylo_r3_package/certified_evidence/registers.py",
    "r3_init": "pins/phylo_r3_package/certified_evidence/__init__.py",
    # the estimator package's regression-gate worker (gate V5 drives it through
    # the pool) and its README example: not certificate identity, pinned so the
    # finder holds their bytes to a sha authority on import -- NO importable
    # .py under a pins tree executes without one (the loader refuses an
    # unpinned source there by name: _PinPathFinder)
    "r3_gate": "pins/phylo_r3_package/certified_evidence/gate.py",
    "r3_readme_example": "pins/phylo_r3_package/examples/readme_example.py",
    # the R3 estimator lanes' SHIPPED calibration TABLES (the truth-graded
    # error records the R3 register's tolerances come from), sha-pinned: a
    # table is opened ONLY through the pin layer -- at production (lanes.r3)
    # and at verification (verify: the certificate's recorded calibration sha
    # is bound to THIS table's authority, never to a file the certificate
    # locates) -- so a table edited on disk refuses by name.  The JC table
    # backs every lane on the JC estimator (JC / the plug-ins / the zoo); the
    # K2P lane ships its v1 table and the v1.1 tail addendum.  The GM lane
    # ships no table (none is pinned: its record is never bound)
    "r3_calibration_table": "pins/phylo_r3_package/certified_evidence/data/calibration_v1/calibration.json",
    "r3_calibration_table_k2p": "pins/phylo_r3_package/certified_evidence/data/calibration_k2p_v1/calibration.json",
    "r3_calibration_table_k2p_v1_1": "pins/phylo_r3_package/certified_evidence/data/calibration_k2p_v1_1/calibration.json",
    # the tables BANKED ON THE SHIPPED estimator (scripts/r3_bank_calibration.py:
    # the multi-start mixture with symmetric images and a replicated importance
    # stage): the JC table 'v2' (the estimator's default) and the K2P table
    # 'k2p-v2' -- the CURRENT tables of their lanes (verify.R3_CALIBRATION_PINS:
    # the last key per lane); the three above are the previous estimator's record
    "r3_calibration_table_v2": "pins/phylo_r3_package/certified_evidence/data/calibration_v2/calibration.json",
    "r3_calibration_table_k2p_v2": "pins/phylo_r3_package/certified_evidence/data/calibration_k2p_v2/calibration.json",
    # the GM collapsed-SMC lane is package code (no vendored engine file);
    # its engine identity is the sha of the lane module that ran
    "gm_lane": "phyloexact/lanes/gm.py",
    # the R0 general-n stabilizer lane is package code too (no vendored
    # engine file): its engine identity is the sha of the lane module; the
    # pinned S_4 / S_5 decidability engine stays the cross-check identity
    "r0_general_lane": "phyloexact/lanes/r0_general.py",
    # the adequacy lane's labeled R3 route (importance sampling from the
    # declared prior) is package code: its engine identity is the sha of
    # the lane module (the exact and R2 routes carry their engines' pins
    # on every embedded digest / leg instead)
    "adequacy_lane": "phyloexact/lanes/adequacy.py",
    # the free-kappa R2 lane is package code (it drives the pinned v3 per-box
    # engine with its own transition balls, tiling, masses and assembly):
    # its certificates' engine identity is the sha of the lane module, its
    # rigor note a pin beside it
    "free_r2_lane": "phyloexact/lanes/free_r2.py",
    "free_r2_rigor": "phyloexact/lanes/RIGOR_FREE_KAPPA.md",
    "gpu_kit": "pins/phylo_gpu/kit",
    # the spectral farm kit's runner files: the GPU farm (gpu_spec.py) and
    # its CPU byte-identity reference (core_spec.py) are engine identities
    # of their own; every other module of their import closure rides as
    # kit_files (each pinned by key below)
    "gpu_kit_gpu_spec": "pins/phylo_gpu/kit/gpu_spec.py",
    "gpu_kit_core_spec": "pins/phylo_gpu/kit/core_spec.py",
    "gpu_kit_core_mc": "pins/phylo_gpu/kit/core_mc.py",
    "gpu_kit_parseval": "pins/phylo_gpu/kit/parseval_engine.py",
    # every OTHER module of the two runners' import-graph closure (the
    # kernel table, the modular recurrence, the mod-p matrix products, the
    # spectral weights, the pattern table, the latent atoms, the null-space
    # search): each a value-determining file, pinned BY KEY so the finder
    # hashes it at import and a farm certificate records its sha (lanes.gpu.
    # KIT_FILE_PINS is this closure; an edited g_kernel table once produced
    # a wrong evidence with every self-gate green and every recorded sha at
    # its pin, the module riding unpinned)
    "gpu_kit_b3_5d_smart": "pins/phylo_gpu/kit/b3_5d_smart.py",
    "gpu_kit_b3_recurrence": "pins/phylo_gpu/kit/b3_recurrence.py",
    "gpu_kit_fast_core": "pins/phylo_gpu/kit/fast_core.py",
    "gpu_kit_jc4_patterns": "pins/phylo_gpu/kit/jc4_patterns.py",
    "gpu_kit_latent": "pins/phylo_gpu/kit/latent.py",
    "gpu_kit_nullspace_fast": "pins/phylo_gpu/kit/nullspace_fast.py",
    "gpu_kit_w_spec": "pins/phylo_gpu/kit/w_spec.py",
    # the kit's moment-oracle tool: not in the runners' import closure (no
    # certificate records it), pinned so the finder governs its import from
    # the kit directory like every other module there (no unpinned importable
    # .py ships under a governed root)
    "gpu_kit_p0_moment_oracle": "pins/phylo_gpu/kit/p0_moment_oracle.py",
    "quintet_cases": "pins/phylo_quintet_real/cases",
    "quintet_phe_fasta": ("pins/phylo_quintet_real/case"
                          "s/hominoid5-mt-trnaphe.fasta"),
    "trnaq_fasta": "pins/phylo_gkz/realdata/trnaq_quartet.fasta",
    "trnaq_case": "pins/phylo_gkz/realdata/counts_trnaq_rf00005.json",
    "adequacy_direct_ref": "pins/jill/adequacy/direct_ref.py",
    "phylo_bio_dir": "pins/phylo_bio",
    "pail_demo_json": "pins/pail_demo/PAIL_DEMO_JC_R1.json",
    "pail_demo_dir": "pins/pail_demo",
    "r2_measure_dir": "pins/r2_measure",
    "r2_measure_5min": "pins/r2_measure/R2_MEASURE_5min_x32.json",
    "r2_measure_1min": "pins/r2_measure/R2_MEASURE_1min_x8.json",
    # the long-run assembly receipt (scripts/ship_long_run_assembly.py: the
    # exact assembly of a long checkpointed v3 run at the engine's own
    # GTR+Gamma4 point on the 12-site fixture; one certificate leg; gate V36)
    "r2_measure_long_12site": "pins/r2_measure/R2_MEASURE_long_assembly_12site.json",
    # the same on the pinned tRNA-Gln quartet (trnaq_fasta)
    "r2_measure_long_trnaq": "pins/r2_measure/R2_MEASURE_long_assembly_trnaq.json",
    "r2_measure_provenance": "pins/r2_measure/PROVENANCE.json",
    # the run logs the two long-run assembly receipts read their run facts off
    # (scripts/ship_run_logs.py: scrubbed of rooted paths and the host name,
    # every fact byte-identical), each under its own key, and the record of
    # the scrub that binds each log to its receipt; gate V36 re-parses the
    # SHIPPED bytes and holds the receipts to them
    "r2_measure_run_logs": "pins/r2_measure/RUN_LOGS.json",
    "r2_measure_run_log_12site": "pins/r2_measure/run_gtrg12.log",
    "r2_measure_run_log_trnaq": "pins/r2_measure/run_trnaq.log",
    # the frontier receipts (scripts/k3st_measure.py, scripts/frontier_pilots.py,
    # shipped by scripts/ship_frontier_receipts.py; read by V36)
    "frontier_measure_dir": "pins/frontier_measure",
    "k3st_measure": "pins/frontier_measure/K3ST_MEASURE_n6.json",
    "frontier_pilots": "pins/frontier_measure/FRONTIER_PILOTS.json",
    # the CPU exact JC69 lane's (N, m) wall ladder (scripts/jc_cpu_measure.py):
    # the register='auto' envelope router.JC_AUTO_ENVELOPE is read from it and
    # gate V36 re-derives that table from its rows
    "jc_cpu_measure": "pins/frontier_measure/JC_CPU_MEASURE.json",
    "frontier_measure_provenance": "pins/frontier_measure/PROVENANCE.json",
    # the R3 estimator lanes' SEED-SWEEP record (scripts/r3_seed_sweep.py): the
    # MEASURED |estimate - exact| over ten seeds per (lane, mode, budget, case)
    # on the pinned calibration cases and saturated quartets -- the ONE source
    # of every R3 tolerance a certificate prints and of the calibration regime
    # (lanes.r3.sweep_tolerances / lane_regime read it through the pin layer)
    "r3_seed_sweep": "pins/r3_calibration_sweep/R3_SEED_SWEEP.json",
    # the JC+R enclosure lane's measurement receipt (scripts/jcr_r2_measure.py,
    # shipped by scripts/ship_r2_receipts.py --prefix JCR_R2_MEASURE_; gate V36)
    # the forced exact JC+R micro engine's ceiling record (scripts/
    # ship_jcr_micro_force_ceiling.py from the engine's two script-emitted
    # measurement receipts, the host name removed): the record the verifier
    # constants JCR_MICRO_FORCE_LATTICE_MAX / JCR_MICRO_FORCE_N_MAX are bound
    # to (gate V32 holds the constants and the admitted corner cells to it)
    "jcr_micro_force_ceiling": "pins/jcr_micro_force/JCR_MICRO_FORCE_CEILING.json",
    "jcr_r2_measure_dir": "pins/jcr_r2_measure",
    "jcr_r2_measure_ladder": "pins/jcr_r2_measure/JCR_R2_MEASURE_ladder.json",
    "jcr_r2_measure_provenance": "pins/jcr_r2_measure/PROVENANCE.json",
    # the paper-parity record (scripts/make_parity_pins.py recheck re-emits it from
    # the shipped bytes; scripts/scrub_parity_banks.py is its scrub; read by V36 --
    # a tandem edit of a bank and its recorded sha fails HERE, at the pin layer)
    "parity_provenance": "pins/parity/PROVENANCE.json",
    # the certified benchmark table's record (pins/certified_table: the full
    # table and its machine-readable records, vendored byte-identical; read by
    # V26 (p) and V36): the record ITSELF is pinned here, so the rows' shas it
    # lists are bound by the pin table -- a tandem edit of a table file and its
    # recorded sha fails at the pin layer BY NAME, never at a raw path
    "certified_table_dir": "pins/certified_table",
    "certified_table_provenance": "pins/certified_table/PROVENANCE.json",
    "jill_saturated_dir": "pins/jill/saturated",
    # the large-scale scan's exact sup-ceiling / misspec-gap engine, pinned
    # BY FILE (the directory pin above is existence only): imported through
    # the pin layer by hill.scan and recorded by sha in a scan's manifest
    "jill_saturated": "pins/jill/saturated/saturated.py",
    "quintet_st_c_banked": "pins/hoatzin_quintet/st_c_uninformative.json",
    "quintet_fuzz02_fasta": "pins/hoatzin_quintet/fuzz02.fasta",
    "quintet_fuzz02_fast": "pins/hoatzin_quintet/fuzz02.fast.json",
    "quintet_fuzz02_proto": "pins/hoatzin_quintet/fuzz02.proto.json",
    # LEGACY-FORMAT FIXTURES: genuine format-0.1.0 certificates, one per
    # branch of the certificate-format window (verify._CERT_FORMAT_SINCE),
    # emitted by a 0.1.0 package (PROVENANCE.json names the emitting head); gate
    # V36 reads them through the pin layer and holds every one to a
    # version-gap refusal with no other check failing
    "cert_0_1_0_dir": "pins/cert_format_0_1_0",
    "cert_0_1_0_provenance": "pins/cert_format_0_1_0/PROVENANCE.json",
    "cert_0_1_0_R0": "pins/cert_format_0_1_0/cert_0_1_0_R0.json",
    "cert_0_1_0_R3": "pins/cert_format_0_1_0/cert_0_1_0_R3.json",
    "cert_0_1_0_adequacy_check": "pins/cert_format_0_1_0/cert_0_1_0_adequacy_check.json",
    "cert_0_1_0_pail_marginal": "pins/cert_format_0_1_0/cert_0_1_0_pail_marginal.json",
    "cert_0_1_0_pail_row": "pins/cert_format_0_1_0/cert_0_1_0_pail_row.json",
    "cert_0_1_0_prior_predictive": "pins/cert_format_0_1_0/cert_0_1_0_prior_predictive.json",
    # the JC+R enclosure lane's format-0.1.0 R2 certificate (no split digest), cut
    # from a ladder receipt a 0.1.0-labelled package emitted: the format window
    # binds this lane's format by the ENGINE identity (verify._CERT_FORMAT_SINCE_ENGINE)
    "cert_0_1_0_R2_jcr_r2_lane": "pins/cert_format_0_1_0/cert_0_1_0_R2_jcr_r2_lane.json",
    # the format-0.1.0 model-comparison compound (the branch whose format changed
    # at format 0.2.1: the headline law), emitted by the same 0.1.0 package
    "cert_0_1_0_model_comparison": "pins/cert_format_0_1_0/cert_0_1_0_model_comparison.json",
    # genuine format-0.2.0 certificates of the branches whose format
    # changed at format 0.2.1 (the model-comparison compound: its headline the
    # proper-prior log Bayes factor on every compound), emitted by a 0.2.0
    # package (PROVENANCE.json names the emitting head); gate V36 holds the
    # fixture to a version-gap refusal with no other check failing
    "cert_0_2_0_dir": "pins/cert_format_0_2_0",
    "cert_0_2_0_provenance": "pins/cert_format_0_2_0/PROVENANCE.json",
    "cert_0_2_0_model_comparison": "pins/cert_format_0_2_0/cert_0_2_0_model_comparison.json",
    "cert_0_2_0_model_grade": "pins/cert_format_0_2_0/cert_0_2_0_model_grade.json",
    # genuine format-0.2.0 certificates emitted by a 0.2.0 package (a git
    # archive of the format-0.2.0 head) whose engine / rigor
    # document / calibration-table shas are ACCEPTED PRIOR PINS (PIN_HISTORY):
    # an R1 JC69 quartet, an R1 K2P pair, a stage-1 JC69 R2 enclosure and an
    # R2-adequacy compound; gate V36 holds each to verify ok=True under this
    # verifier with the superseded-pin verdict named, and inside the window
    "cert_0_2_0_R1_JC69": "pins/cert_format_0_2_0/cert_0_2_0_R1_JC69.json",
    "cert_0_2_0_R1_K2P": "pins/cert_format_0_2_0/cert_0_2_0_R1_K2P.json",
    "cert_0_2_0_R2_JC69": "pins/cert_format_0_2_0/cert_0_2_0_R2_JC69.json",
    "cert_0_2_0_adequacy_check_R2": "pins/cert_format_0_2_0/cert_0_2_0_adequacy_check_R2.json",
    "cert_0_2_0_R2_free_kappa": "pins/cert_format_0_2_0/cert_0_2_0_R2_free_kappa.json",
    "cert_0_2_0_topology_sum_R3_N5_seed0": "pins/cert_format_0_2_0/cert_0_2_0_topology_sum_R3_N5_seed0.json",
    "cert_0_2_0_topology_sum_R3_N5_seed1": "pins/cert_format_0_2_0/cert_0_2_0_topology_sum_R3_N5_seed1.json",
    "cert_0_2_0_topology_sum_R3_N16_seed0": "pins/cert_format_0_2_0/cert_0_2_0_topology_sum_R3_N16_seed0.json",
    "cert_0_2_0_topology_sum_R3_N16_seed1": "pins/cert_format_0_2_0/cert_0_2_0_topology_sum_R3_N16_seed1.json",
    "cert_0_2_0_topology_sum_R3_N30_seed0": "pins/cert_format_0_2_0/cert_0_2_0_topology_sum_R3_N30_seed0.json",
    "cert_0_2_0_topology_sum_R3_N30_seed1": "pins/cert_format_0_2_0/cert_0_2_0_topology_sum_R3_N30_seed1.json",
    "cert_0_2_0_R2_HKY85_F81_point_v1": "pins/cert_format_0_2_0/cert_0_2_0_R2_HKY85_F81_point_v1.json",
    # genuine format-0.2.0 certificates of the kinds the rows above did not cover (PROVENANCE release_kind_fixtures)
    "cert_0_2_0_R3_JC69": "pins/cert_format_0_2_0/cert_0_2_0_R3_JC69.json",
    "cert_0_2_0_R3_K2P": "pins/cert_format_0_2_0/cert_0_2_0_R3_K2P.json",
    "cert_0_2_0_adequacy_check_R3_JC69": "pins/cert_format_0_2_0/cert_0_2_0_adequacy_check_R3_JC69.json",
    "cert_0_2_0_adequacy_check_R1_JC69": "pins/cert_format_0_2_0/cert_0_2_0_adequacy_check_R1_JC69.json",
    "cert_0_2_0_prior_predictive_JC69": "pins/cert_format_0_2_0/cert_0_2_0_prior_predictive_JC69.json",
    "cert_0_2_0_pail_marginal_R1_JC69": "pins/cert_format_0_2_0/cert_0_2_0_pail_marginal_R1_JC69.json",
    "cert_0_2_0_pail_marginal_R3_JC69": "pins/cert_format_0_2_0/cert_0_2_0_pail_marginal_R3_JC69.json",
    "cert_0_2_0_pail_row_R1": "pins/cert_format_0_2_0/cert_0_2_0_pail_row_R1.json",
    "cert_0_2_0_R0": "pins/cert_format_0_2_0/cert_0_2_0_R0.json",
    # format-0.2.0 JC-SR4 certificates on protein rows (PROVENANCE release_matrix_fixtures, ids SR4_*)
    "cert_0_2_0_mx_SR4_R1_prot": "pins/cert_format_0_2_0/cert_0_2_0_mx_SR4_R1_prot.json",
    "cert_0_2_0_mx_SR4_tsum_R1_prot": "pins/cert_format_0_2_0/cert_0_2_0_mx_SR4_tsum_R1_prot.json",
    "cert_0_2_0_mx_SR4_pail_marginal_R1_prot": "pins/cert_format_0_2_0/cert_0_2_0_mx_SR4_pail_marginal_R1_prot.json",
    "cert_0_2_0_mx_SR4_pail_row_R1_JCSR4_JC69_prot": "pins/cert_format_0_2_0/cert_0_2_0_mx_SR4_pail_row_R1_JCSR4_JC69_prot.json",
    "cert_0_2_0_mx_SR4_cmp_models_R1_JCSR4_JC69_prot": "pins/cert_format_0_2_0/cert_0_2_0_mx_SR4_cmp_models_R1_JCSR4_JC69_prot.json",
    "cert_0_2_0_mx_SR4_R2_prot": "pins/cert_format_0_2_0/cert_0_2_0_mx_SR4_R2_prot.json",
    # format-0.2.0 certificates across kinds x model spellings x inputs (PROVENANCE release_matrix_fixtures)
    "cert_0_2_0_mx_R1_JC69_xlet": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_JC69_xlet.json",
    "cert_0_2_0_mx_R0_xlet": "pins/cert_format_0_2_0/cert_0_2_0_mx_R0_xlet.json",
    "cert_0_2_0_mx_tsum_R1_JC69_xlet": "pins/cert_format_0_2_0/cert_0_2_0_mx_tsum_R1_JC69_xlet.json",
    "cert_0_2_0_mx_adequacy_R1_xlet": "pins/cert_format_0_2_0/cert_0_2_0_mx_adequacy_R1_xlet.json",
    "cert_0_2_0_mx_decidability_label_nuc": "pins/cert_format_0_2_0/cert_0_2_0_mx_decidability_label_nuc.json",
    "cert_0_2_0_mx_decidability_label_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_decidability_label_counts_named.json",
    "cert_0_2_0_mx_R1_JC69_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_JC69_counts_named.json",
    "cert_0_2_0_mx_adequacy_R1_counts_mapping_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_adequacy_R1_counts_mapping_named.json",
    "cert_0_2_0_mx_grade_R1_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_grade_R1_counts_named.json",
    "cert_0_2_0_mx_R1_k2p_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_k2p_counts_named.json",
    "cert_0_2_0_mx_R1_K2P_gate_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_K2P_gate_counts_named.json",
    "cert_0_2_0_mx_R1_K3ST_phys_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_K3ST_phys_counts_named.json",
    "cert_0_2_0_mx_R1_K3ST_rect_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_K3ST_rect_counts_named.json",
    "cert_0_2_0_mx_R1_JC_R_counts_named": "pins/cert_format_0_2_0/cert_0_2_0_mx_R1_JC_R_counts_named.json",
    "cert_0_2_0_mx_pail_row_R1_K3STphys_K3STrect": "pins/cert_format_0_2_0/cert_0_2_0_mx_pail_row_R1_K3STphys_K3STrect.json",
    "cert_0_2_0_mx_pail_row_R1_k2p_K2Pgate": "pins/cert_format_0_2_0/cert_0_2_0_mx_pail_row_R1_k2p_K2Pgate.json",
    "cert_0_2_0_mx_pail_marginal_R1_K3STphys": "pins/cert_format_0_2_0/cert_0_2_0_mx_pail_marginal_R1_K3STphys.json",
    "cert_0_2_0_mx_cmp_models_R1_k2p_jc69": "pins/cert_format_0_2_0/cert_0_2_0_mx_cmp_models_R1_k2p_jc69.json",
    "cert_0_2_0_mx_cmp_models_R1_K3STphys_K3STrect": "pins/cert_format_0_2_0/cert_0_2_0_mx_cmp_models_R1_K3STphys_K3STrect.json",
    "cert_0_2_0_mx_R3_k2p_xlet": "pins/cert_format_0_2_0/cert_0_2_0_mx_R3_k2p_xlet.json",
    "cert_0_2_0_mx_pail_row_R3_K2P_JC69_nuc": "pins/cert_format_0_2_0/cert_0_2_0_mx_pail_row_R3_K2P_JC69_nuc.json",
    "cert_0_2_0_mx_R2_HKY85_v1_nuc": "pins/cert_format_0_2_0/cert_0_2_0_mx_R2_HKY85_v1_nuc.json",
    "cert_0_2_0_mx_R2_JC69_xlet": "pins/cert_format_0_2_0/cert_0_2_0_mx_R2_JC69_xlet.json",
    "cert_0_2_0_mx_prior_predictive_k2p": "pins/cert_format_0_2_0/cert_0_2_0_mx_prior_predictive_k2p.json",
    # the GENUINELY previous-format R3 certificate (emitted at 2c9d3d5 = 3cc7c26^,
    # the last tree before the sha-bound estimator identity: no engine.sha256, no
    # engine.package_files); gate V36's 'genuinely previous-format R3' legs
    "cert_0_1_0_R3_pre_package_files": "pins/cert_format_0_1_0/cert_0_1_0_R3_pre_package_files.json",
    # the verifier's coverage matrix (scripts/ship_coverage_matrix.py): the check
    # rows of verify.py enumerated from the source and classified, the plant
    # registry and the fixtures serialised, the declared unreachable rows; gate
    # V37 holds the live enumeration and registry to it and runs every plant
    "verifier_coverage_dir": "pins/verifier_coverage",
    "verifier_coverage_matrix": "pins/verifier_coverage/COVERAGE_MATRIX.json",
    # the STAGED GM certificate (scripts/ship_gm_staged_fixture.py): the GM R3
    # certificate emitted under gate V17 (d)'s construction, recorded on an
    # install with numba so the GM lane's record row carries planted controls on
    # every install (plants fixture r3_gm_pinned); its producer block under gate
    # V36's ONE head law
    "gm_staged_certificate": "pins/verifier_coverage/GM_STAGED_CERTIFICATE.json",
    # the pinned-notes scrub record (scripts/scrub_pinned_notes.py): the
    # producing installation's run-tree citations and host-size / timing
    # claims scrubbed out of the vendored
    # engine notes and the live sibling / environment sys.path fallbacks out of
    # the vendored engines, each rewritten file bound to it by sha; gate V36
    # holds the record under the ONE head law and every scrubbed file to it
    "pinned_notes_scrub": "pins/pinned_notes_scrub/SCRUB.json",
}

# ---- THE byte authority (single-file pins).  A pin update is an
# explicit, reviewed change to this table, regenerated from the bundle
# bytes -- never hand-typed.  Directory pins carry no dir-level hash
# (see module docstring). ----
PIN_SHA256 = {
    "r0_decidability": ("4b79b0ac44d4ad00bf65185b0ea1716c22bcd7bc"
                        "63e1a8c8af21917ab35d7b51"),
    "jill_saturated": ("2e9c49b8cede7c7a63e491c35eddb4e848ad0823"
                       "80961bce36e127fa152565c3"),
    "r0_recode": ("3adeb9de3f94a893c7ac26d93b3f5a093681d330"
                  "825d522d96c0ee09c0e03192"),
    "r1_engine": ("18d044c929168a545b40c2fb74149dd7ab689e1c"
                  "ee8eb96ade905f5078427d2b"),
    "r1_engine_x0_common": ("4130f31fa39bf1f08f583333cfaba6ef75523d7c"
                            "529c22f1b0e29ac67406878a"),
    "r1_engine_md": ("337652d04bc61a775daf3ee1c75b0b92ad79cc12"
                     "8f01d826197ba2ad6dd441d9"),
    "jcr_engine": ("7902f001711cd9ab5b0837b83385b1603b2c5c1f"
                   "7dce6c0caa247018953c6d73"),
    "jcr_engine_md": ("dceab69d6f2df1d2c66757468415eb587e1f0eab"
                      "186aa8fa89aeac091efdc50b"),
    "k3st_engine": ("e1a0dfd3bbbaa0b1d51047069f989a62b703a727"
                    "90d7781fca2b506204baac1e"),
    "k3st_engine_md": ("0ea88cbc2fd86a6ca36bffac9e1b0ddfd68f6d6d"
                       "4d297874af520adddfe0fe74"),
    "r2_enclosure": ("3bd1c4581b7af9b9682254801f7daea967eebe73"
                     "515463e1621882c3c2ea848b"),
    "r2_rigor": ("9062be49afc5fcd7e45ac2b9b16e86fef7d42ad3"
                 "763f19e111e4cfba051b37dd"),
    "r2_enclosure_v2": ("a396b8ff6e426b58bd5c2f85a618a27a6fc87e14"
                        "440911bd84c6fa970f2ba7d4"),
    "r2_enclosure_v3": ("843bbb5a0eb086940759c51e0f6c1bacfa4206eb"
                        "f2028212d05ca9bd2e5108dc"),
    "r2_rigor_v3": ("b8f9641ee249b5ce7c2c7557a073f70cb45069f1"
                    "563008d5a7f6c130b9c5edac"),
    "jcr_r2_lane": ("76f5c7745db18a4860d0355a8dc48d4abca8dcae"
                   "63341e2dc01b498a5622ad69"),
    "r2_rigor_jcr": ("30c6f134cbd2a28777dcd581bd4372beba12072c"
                    "f19767b73f362b888d61a0be"),
    "r2_measure_5min": ("033fa832355483c66781ecf82c1ecbca1cbf566e"
                       "aff7526eb057298761658b77"),
    "r2_measure_1min": ("161550871910ad50aa949a838508c3e6eb588f36"
                       "698dbee41b57d06fe02c6d98"),
    "r2_measure_long_12site": ("25c810eba40c7dd800dcc054c3187b3654a776f3"
                             "1442c0a9fa3b502063440b47"),
    "r2_measure_long_trnaq": ("19148ea5240c0a50145cfd4bfa0c2705031bc71a"
                            "58bbd6c04968f4ea6daaa835"),
    "r2_measure_provenance": ("de0ce7ddf1c3bd2d634281259bebc91937f28e9d"
                            "1e2eabf26cfbd593560c0e85"),
    "r2_measure_run_logs": ("84880b76ec4b1afb8bcb2b6e71cc088240bbcaf0"
                          "cd23947d5f60c7b22184b375"),
    "r2_measure_run_log_12site": ("c12ce89f57d880190e9ca7c5f46c017752039ede"
                                "e26b119949de92779a0c73ff"),
    "r2_measure_run_log_trnaq": ("4183d8866e9c7960102488622e0936564711f52a"
                               "6ba6bde35e94d5c95bf2fb87"),
    "k3st_measure": ("943254cd1758d2141f0cd69b4072fdfe91355e13"
                   "1dffa38e7ff2f7d9fea667f2"),
    "frontier_pilots": ("7ca7071de35449f40c8af29c86e2bef15f8d9e29"
                      "ca7135ab9482ced639b9f1db"),
    "jc_cpu_measure": ("d6908d37b00ed32c36915b6b0c8850d3a5b0c5d1"
                     "627dcba47e0461cdfa8f702b"),
    "frontier_measure_provenance": ("5a7ef0b7616f1260024919459a531bfe2540b719"
                                  "2facd094cb3a8211024f38f7"),
    "r3_seed_sweep": ("3d1cee25e329429b97a10a321d7e9bcae7676420"
                    "479027b7f1a0a7835cda6f72"),
    "jcr_r2_measure_ladder": ("b7f1caff65fbbbd41d9ce591e0168a151b08839b"
                            "813b7740993c5e03ebd5827c"),
    "jcr_micro_force_ceiling": ("17502ae6ed15f307414ce769311d726f26ff1dc6"
                              "66cae4996aed47008aa25ebb"),
    "jcr_r2_measure_provenance": ("df0e874b5200fe25e2b38a96bbd00b38aace139a"
                                "45a8a4945f1acef81b74cdc6"),
    "r2_gate_results_v3": ("4502c69caf8b55115e5351616daee4e1a8a9e884"
                           "0c90a99589e03bc44ab73798"),
    "r2_rigor_v2": ("e38e57ccb91c299afd492e33040ff2c731ff65f3"
                    "09682b3eff020410cc9416ea"),
    "r2_provenance": ("9e91cfa7b8ed77aecbde7f141fb819a771f48dd9"
                      "1949b4b87d9464f1fc1e2ab9"),
    "r3_estimator": ("57d0a8894aa8a55d9043d624bb7eb7c0c32e2f04"
                     "7a3eb28bc2c1d5befd942748"),
    "r3_engine": ("cd31482ebbef01dc7867ea474ff2f36a208f746c"
                  "32cad28f4cbd310e2d3e8df2"),
    "r3_models": ("deecbfd0b957db29de67ca9275129cc15ccd8219"
                  "e82d3e38812eff4097cbf04e"),
    "r3_prior": ("aea1149541651684fd6969f17e87aa942912171d"
                 "0f1395f93b7743922430070a"),
    "r3_fastlik": ("c2f5fd60316018bf88e1e55d5dc6751e5ed0506c"
                   "99140f3aa5cd47a3344cc39e"),
    "r3_fastlik_k2p": ("b0e57c4f76a44ec5f17c193fa59cee3832c6b0d6"
                       "b7a0a2f4e01d4ab6e27c0687"),
    "r3_k2p": ("c0be04baa52b38acfde66e1e9e7250b59b5688fb"
               "09ab9f128f85c75260a37f90"),
    "r3_calibration": ("7719c1107b68a84c6da46d0c1d37713b7cb074c4"
                       "c99c08b86365fb2a3adc4057"),
    "r3_survey": ("b1d384e9017eaefe1a2e0aff7436164a088aec06"
                 "74a98608a9fd8e3b5d8f0195"),
    "r3_dataset": ("b589e050286fa20194eb4cfed9c54d1de03055cf"
                  "e66d6756bb06b96bc6aa3231"),
    "r3_registers": ("7a1fb561290f907fda3eb3935741f0f9a2b45ab7"
                    "6fd60df716f4b2165537de23"),
    "r3_init": ("02f6579bcf5928a0b03f1bdd41ddf50509da18a9"
               "46f04ad26c76c62a0febe2a1"),
    "r3_gate": ("96c2c7d0025e5cdde7fc12d00a09395553a4af0d"
                "1a325ccd319c86bb45e4fb60"),
    "r3_readme_example": ("96f839e9638c08933e46cc79b8ceb71b308b6533"
                          "321780b5e1c6d78c2bb4e621"),
    "r3_calibration_table": ("dda52afd36cc5c05d22850689846d25ff5a9e855"
                            "62e4d7526c513d567120df27"),
    "r3_calibration_table_k2p": ("bcca3e1c28e766d70417f95e3f3cdc2b0fc81e1a"
                                "660da2d912bdcac5e3af6006"),
    "r3_calibration_table_k2p_v1_1": ("66c111ee9cadd6ddab4ccb958be9c672c21f7df1"
                                     "b11af4d373018b6881eeae52"),
    "r3_calibration_table_v2": ("0592b2d962bf6a54291c3c34c44419d743e8b8b2"
                              "351350cf0ae4555582a03c5d"),
    "r3_calibration_table_k2p_v2": ("a43e0ce6205ad6baa7117f6fbeeda5ce2a4aa6ea"
                                  "f5b4986d88925e2e04c99fd6"),
    "gm_lane": ("bccf25f0018c0dfcfeed3e49351f16d1dda1b0b8"
                "d7cc54289a6ee7b2a60f89aa"),
    "r0_general_lane": ("77a52c3ca01c31f0acf09c791e0108184c02337c"
                        "157f71f6e898e3b7a5a79391"),
    "adequacy_lane": ("d92e996381b1245c8c9773c06d2651587e1d043f"
                      "76f0cc8a6b289b912dba1fae"),
    "free_r2_lane": ("10dec318ed435d10230fa8bb26cd3b16e99959e3"
                   "ae3b9b788e879e509961d7b8"),
    "free_r2_rigor": ("0813c4a0a07695fbaa5a9c1eba57c2a7b84a5e2b"
                    "65d6895e4efae5d942f06100"),
    "gpu_kit_gpu_spec": ("fc9668c1101b8b26c4e114e0abbc1bd05363a28c"
                         "772099103f47ad0a7ec68b3d"),
    "gpu_kit_core_spec": ("e3a582b1780c8d628a24afc749d9fecaada70b67"
                          "ad8807bc06338ce45e5cb6b0"),
    "gpu_kit_core_mc": ("84292866f95ec2f13cae0e63d9df149aa0aca5c2"
                        "d04e35626ffbb6133d662e29"),
    "gpu_kit_parseval": ("1a04e29a1f3e4e6437899e641adacbb27e36c5d5"
                         "cf2a4e992efab6ee5ab9be95"),
    "gpu_kit_b3_5d_smart": ("ff12cbb907d5c6e41e49c8d0a4cf8fa31eccaf60"
                            "836f570680be800536e52034"),
    "gpu_kit_b3_recurrence": ("9f19bbf49d10567e458e531887d60c3277b7e278"
                              "8feffca126cd0a082cb9472e"),
    "gpu_kit_fast_core": ("ea716e7bd676b59b3759a9d91ab28c4f4890277b"
                          "b7e234384ebcb43d4956db27"),
    "gpu_kit_jc4_patterns": ("23dd7cc2cae33cf14dd91f3db17b2261fb81b202"
                             "eef5a58f580971074878ba55"),
    "gpu_kit_latent": ("65fbba18e022172c78cf65764b29b78bb707db37"
                       "661544727909b8f912c357ee"),
    "gpu_kit_nullspace_fast": ("d63cc8eb4dd01252253969304863d390b1d3358b"
                               "b0bbd5a8e8e0776d04e919e7"),
    "gpu_kit_w_spec": ("d1b60efe4950b2d4a9269c5a64d36ae2ca972d74"
                       "2957924f27d07618150f00c4"),
    "gpu_kit_p0_moment_oracle": ("e14445707408b215b394d3761bfd8b22ce50c4af"
                                 "b22c59b00396dabab4605032"),
    "quintet_phe_fasta": ("b77078bfa3a18d8919871bf66efe85129c91a20a"
                          "651b5266580471079d8b5b45"),
    "trnaq_fasta": ("46ce802d24b35e4a5967e0524170491ade916904"
                    "fc66e9c07e40430e755cab4c"),
    "trnaq_case": ("5a1d00def0052bbd1054fd1aed9167a01daf8977"
                   "0d0e5b5777b55465ef818dbf"),
    "adequacy_direct_ref": ("b66b44ff7456b4bc1ea9620ef3f428da177b374e"
                            "7f6a174441338bf7fdca73b9"),
    "pail_demo_json": ("5806a9a5fd133d3fb5de48840419733e016c51ba"
                       "a05b8003688c0c5a55bd9262"),
    "quintet_st_c_banked": ("6ca38c97bc761751f4535ee5757f814905d21e31"
                            "768a37c56b39a0aaafdb86dc"),
    "quintet_fuzz02_fasta": ("dd123251438d70bf5c5ead5c1508544640b94275"
                             "0b2f697c797779b04e9b1baa"),
    "quintet_fuzz02_fast": ("8a7269fc39a92eff53a5e3ea14b4014ba12f8c18"
                            "31f82ae12a733f2e729ce1f4"),
    "quintet_fuzz02_proto": ("143eefe30821795e148c62aa77e342d6b302ba67"
                             "0ef0fed806815edb88caeafd"),
    "cert_0_1_0_provenance": ("07b7b7e84505d88af1e85adae6bb3aab31f55be8"
                             "7fe987abd65e491021b3c444"),
    "cert_0_1_0_R0": ("e0fe28def8c803afb2f4c6c208dd2a54baed2ac4"
                     "bb2e85955c29642c2266a252"),
    "cert_0_1_0_R3": ("671bab2ad4bdd9c2ae095bd891cefa88c78baee7"
                     "e2a65fc30ce59b7c97d72624"),
    "cert_0_1_0_adequacy_check": ("1c386f29ffea4c04504d8e1a169fa4ca4967fbe3"
                                 "6a6397a3bc22e59cb237e9a9"),
    "cert_0_1_0_pail_marginal": ("487f96b6c2c8a4489ea80ce275ab81ef4674ccca"
                                "3d0e78d1d5b80a392d1f2117"),
    "cert_0_1_0_pail_row": ("39ea650edcd4f6f5dccbbc9dd9bc75ac36a742f6"
                           "c2c8e8fc700c97f5529496e7"),
    "cert_0_1_0_prior_predictive": ("f07cbc29314152e443259654b65e5cb6f3a64516"
                                   "b362503ac84b62da4380206f"),
    "cert_0_1_0_R2_jcr_r2_lane": ("c98d48c301d4b3e2278ce202b467d5e883b369fb"
                                 "3ab575a400e7d2e27916a9cd"),
    "cert_0_1_0_model_comparison": ("02f2ed7492189686671a8cdd5676acee370bc5f3"
                                    "87bc49436648ebd9d067ff47"),
    "cert_0_2_0_provenance": ("826a91f6c2f9c4787e67b4116480b3f57fb4774f"
                             "71c6efdc0d81049f027cc064"),
    "cert_0_2_0_model_comparison": ("608eb17fea39fc4299bea477b397748076f214c2"
                                    "4d2b254c28ffd7e6cb090a6a"),
    "cert_0_2_0_model_grade": ("725a615a82eea61ab26521c6668a92d3b2086b7a"
                               "cd14d6f3a981fca6de519284"),
    "cert_0_2_0_R1_JC69": ("ba6221edb92135948be7fea649e021f5abfcae23"
                           "e8bc61474496dd6b0d07cf31"),
    "cert_0_2_0_R1_K2P": ("9c05dfb25bbd926771654f207874195add3aa23b"
                          "8c633618c02a8343df576e9b"),
    "cert_0_2_0_R2_JC69": ("d22e35336368b8b8cfe20b227187e58f6a7a121c"
                           "13090998d3109b33a8c2bf0f"),
    "cert_0_2_0_adequacy_check_R2": ("636953369c5bae05096ec44ce22b69f7a5fa13ce"
                                     "067c7dc3821fc7ea9547ef05"),
    "cert_0_2_0_R2_free_kappa": ("1e134c0762f3fa8933e378d2928194f97949038e"
                                 "09136421b684b5494ccdd49b"),
    "cert_0_2_0_topology_sum_R3_N5_seed0": ("ec309f409079fa750a821fe54e83212be1fef19c"
                                            "a849a37cb64303cc43a9c55b"),
    "cert_0_2_0_topology_sum_R3_N5_seed1": ("6d8b6aee17aac52705c33fbf6a1c2262f8c68c77"
                                            "380977e4b1c16323a1456992"),
    "cert_0_2_0_topology_sum_R3_N16_seed0": ("c4f64fa8e80344cedb9561d191e0e068112358f8"
                                             "3addd530db38973498ddb5f4"),
    "cert_0_2_0_topology_sum_R3_N16_seed1": ("f4287c10ada06fb197a16ad40283bfd4b28c4fc4"
                                             "2940520a8ee28d277d8bac4e"),
    "cert_0_2_0_topology_sum_R3_N30_seed0": ("5d8049d71682934d432a5f3ee40053ca72366398"
                                             "5aed3b33cd90f2c958762814"),
    "cert_0_2_0_topology_sum_R3_N30_seed1": ("ed8e2f310f952026dc5455a3222040c336cde25c"
                                             "6428515f52c12dcbfeafedcd"),
    "cert_0_2_0_R2_HKY85_F81_point_v1": ("d9e63c2a176fd40e3ffc377b988c82993c2a3225"
                                         "d8d5169b68ef186be1ce21b3"),
    "cert_0_2_0_R3_JC69": ("122cb3a56f7fd9ab90dc42841973897f4ad387bb"
                           "413861a7d1a00756f6b73ddb"),
    "cert_0_2_0_R3_K2P": ("e3fb05d550152b70e7ee11e72355730534f4c424"
                          "83f53c71d876c23d26484acb"),
    "cert_0_2_0_adequacy_check_R3_JC69": ("1e5637f2e25c0810e7794e283760320e27c5056f"
                                          "7cd213431fb93a2517bc7f5b"),
    "cert_0_2_0_adequacy_check_R1_JC69": ("7a4f1a9579215708912088eefbb0018b3d90c911"
                                          "4512f86535f3474aebb3299e"),
    "cert_0_2_0_prior_predictive_JC69": ("a0b161385c5dcd7e4da7b2b64a9a75af83d06290"
                                         "6368aaf39c73360b540c53f6"),
    "cert_0_2_0_pail_marginal_R1_JC69": ("c96e099e07642ad1da9e67ecdddb76813ef1a9b2"
                                         "216544174ee63a8fb6009f0b"),
    "cert_0_2_0_pail_marginal_R3_JC69": ("e26359f0b1fb66bab58e277ae5e1e9ec7fa96edf"
                                         "4b8b42de2712e23422eca054"),
    "cert_0_2_0_pail_row_R1": ("0086f47ac89405a8594fabba6d7810735be703ca"
                               "c521d62c081a1f8eca7b4f40"),
    "cert_0_2_0_R0": ("cb3a87d7a33cfa29014b12f8aa93a5bcb1e52e3f"
                      "36a1f8397819b14ceaeb213e"),
    "cert_0_2_0_mx_SR4_R1_prot": ("5c27a7d25805187515adf17783c40631a9116497"
                                 "3e9a9b9ba889ba5254546067"),
    "cert_0_2_0_mx_SR4_tsum_R1_prot": ("cf3cf72c4ce3536e271c61152d5ff953629103aa"
                                      "48dd27c486a5ac31611b54ca"),
    "cert_0_2_0_mx_SR4_pail_marginal_R1_prot": ("7260b2ff2e1bf116ea62c86255f41e0dfc61b8ba"
                                               "4bf26215c94686fcd1b45bea"),
    "cert_0_2_0_mx_SR4_pail_row_R1_JCSR4_JC69_prot": ("ab6ab6ea9390858ee794494ac95d501d2c6d34f7"
                                                     "6e81ac83628e913c32964971"),
    "cert_0_2_0_mx_SR4_cmp_models_R1_JCSR4_JC69_prot": ("d18d372ca7fbd88fdb1754dda0a24df83ed5fef7"
                                                       "26365234b8fc0ffad0fa36a7"),
    "cert_0_2_0_mx_SR4_R2_prot": ("7785e087670740566ea63b0b20e1295948d513ca"
                                 "7317fcbd493172db14274828"),
    "cert_0_2_0_mx_R1_JC69_xlet": ("00d9e3fa18e0a961156c1046ff659228bf105ffc"
                                  "b9295c388d402d37e2d4b366"),
    "cert_0_2_0_mx_R0_xlet": ("08a2f94813d9e57eb81fbd59e8575f4bc72501ec"
                             "5f0669b4023b713bce9a8cea"),
    "cert_0_2_0_mx_tsum_R1_JC69_xlet": ("dc7559a5ea1cd2f58dd90ad896714de20c25b6d5"
                                       "6a8c1d4536c288371690cb07"),
    "cert_0_2_0_mx_adequacy_R1_xlet": ("be519e843588a3725ca3945e501ae8eb9560d515"
                                      "868ae043958ff519d7ba2606"),
    "cert_0_2_0_mx_decidability_label_nuc": ("b64935ba84a70e1aa0130bed981f5206debb395f"
                                            "0db99a0b608cba96944cc490"),
    "cert_0_2_0_mx_decidability_label_counts_named": ("6d5e89b8a09c9c965971b635283830baf8df0d74"
                                                     "6caafd24bb017f8ab5c0fcf4"),
    "cert_0_2_0_mx_R1_JC69_counts_named": ("cd6354b8347859790ce4d248d64cd3049c43cdf0"
                                          "e235df0512d53eae5d30c54e"),
    "cert_0_2_0_mx_adequacy_R1_counts_mapping_named": ("b212d8831f21b03467acb451a8f54d4dadc5572b"
                                                      "e48cb2d028cb855b97bb65fe"),
    "cert_0_2_0_mx_grade_R1_counts_named": ("f80872c7070f988ee4e9bd559c5fdd03b1c3c180"
                                           "a47fa76e9bc5c22a0159907f"),
    "cert_0_2_0_mx_R1_k2p_counts_named": ("003bd63ae67506706cbdc76a77c888ecda5c5f62"
                                         "8d21b2f50deda3be236dff5b"),
    "cert_0_2_0_mx_R1_K2P_gate_counts_named": ("beae6287add5ae38bdbfc53896890a4518c092e3"
                                              "5216e846e49bc89a5bc9d8ff"),
    "cert_0_2_0_mx_R1_K3ST_phys_counts_named": ("122548e8f2f1adf62b64b242213e9f3f403913a0"
                                               "53c4143349051049e41889b0"),
    "cert_0_2_0_mx_R1_K3ST_rect_counts_named": ("75cd5640a8d8f615f63f15d26551f11e10fe9aff"
                                               "5d9dc6ae9fd41ec952f07f22"),
    "cert_0_2_0_mx_R1_JC_R_counts_named": ("db3c92892c323a97337973c44e6fcac72b3f9852"
                                          "14a370baede8d26b7f04e9f8"),
    "cert_0_2_0_mx_pail_row_R1_K3STphys_K3STrect": ("94ed52f5054cd2558f38d227acf85b4d3c1227e1"
                                                   "077f61a2518d4df2db0cb3bd"),
    "cert_0_2_0_mx_pail_row_R1_k2p_K2Pgate": ("64bc166e6cdaad216f59469dcf658880065b72fb"
                                             "2b100743d3a1b87da354a6e3"),
    "cert_0_2_0_mx_pail_marginal_R1_K3STphys": ("f8cf980dd4487fde3c71d20e530f78ab5a6e981c"
                                               "c54931f270f4b0bcc24ef681"),
    "cert_0_2_0_mx_cmp_models_R1_k2p_jc69": ("e060ded41c4ae095d0a3264a80a95191f84fd498"
                                            "5a91465fe11b4ea5668ce67f"),
    "cert_0_2_0_mx_cmp_models_R1_K3STphys_K3STrect": ("9c19a745c74b1a363837c8b797b07d4520e5ae50"
                                                     "6eb7c89a411f58951fb6d70f"),
    "cert_0_2_0_mx_R3_k2p_xlet": ("1c8f5e90bed78af98ec8a380834ec12d8123c96a"
                                 "923a506ecbd773b47017150f"),
    "cert_0_2_0_mx_pail_row_R3_K2P_JC69_nuc": ("bfa7e71b2d34630f34ce537c8c0cf1e827fbc432"
                                              "8905671a4399923debd8d776"),
    "cert_0_2_0_mx_R2_HKY85_v1_nuc": ("d9dfffae45bd7fc0cbba016fb04b83be7a661e7b"
                                     "374968982e324284c962761c"),
    "cert_0_2_0_mx_R2_JC69_xlet": ("8a25e352ff660122c1de2fc8d36e3c54b7706110"
                                  "df236cf3c943c5a6687b36d6"),
    "cert_0_2_0_mx_prior_predictive_k2p": ("7a513285a3aaf1bb0329e71e118f9ab38b13a92c"
                                          "ba2cd9622d15d0bdb9c882d6"),
    "cert_0_1_0_R3_pre_package_files": ("ed485fb8f30bbc13a8e2024e957d13f92f49f1fa"
                                       "9934a72cb687033a1a818fda"),
    "parity_provenance": ("793945b75488963b699de78c9188257a4330ee9b"
                        "bff7cae9303b719119f1c06f"),
    "gm_staged_certificate": ("190f042339fcd493d79007e986ed3a71efc01b10"
                            "ec96b91d99b59017dd55f1aa"),
    "verifier_coverage_matrix": ("cd259d4eb7f1f457abfe595cea6ee3796bfa51ae"
                               "5551cf4ddb63eb97300e8f4e"),
    "certified_table_provenance": ("4e17d35d6db03893ca5a38f737ed85ea077b2137"
                                   "22953130d85a27035c63c8dd"),
    "pinned_notes_scrub": ("2c901da34024e8a2f1aab7b0b32f7bee939331a2"
                           "4d43fa9a9b3d8b00ca4173e1"),
}


# ---- ACCEPTED PRIOR PINS: the pin table's append-only HISTORY.  A pinned
# file rewritten by a TEXT-ONLY change (the pinned-notes scrub of
# scripts/scrub_pinned_notes.py: comments, notes, the live sys.path
# fallbacks of a vendored engine -- never a value-determining line) keeps
# its previous sha256 here, dated, with the record that made the change
# and the sha that replaced it; each entry carries its CLASS ('text-only':
# comments, notes, sys.path fallbacks; 'non-value code change': refusal or
# snapshot code with every value path byte-identical) so the verdict text
# is true per entry.  A certificate that records a superseded
# sha VERIFIES against it -- the verdict 'verified against superseded pin
# <sha>, superseded <date> by a <change>', never a tamper: the
# certificates earlier packages issued under the previous bytes
# are honest certificates of the same engine.  Entries are appended, never
# removed or edited; a superseded sha is never a current authority.  Gate
# V36 holds every entry to the scrub record (sha256_before of the record's
# file for that key, sha256_after == the current authority) and holds the
# genuine format-0.2.0 fixtures (pins/cert_format_0_2_0) to a verification
# that names the superseded pin.  A sha in neither table names no pin.
PIN_HISTORY_CLASSES = ("text-only", "non-value code change", "reduction-order change", "estimator change")
# the FOUR admitted classes of a supersession.  Three VERIFY a certificate
# issued under the prior bytes: 'text-only' (comment / docstring bytes),
# 'non-value code change' (code whose every value path is byte-identical),
# 'reduction-order change' (the same sums reduced in a different order:
# every emitted float moves by at most the verifier's derived reproduction
# bound, so a certificate issued under the prior bytes verifies under law
# F1) -- never a change of estimator, seed stream or model.  The fourth,
# 'estimator change', is the class of a supersession that changed the
# ESTIMATOR (its pilot, proposal, importance stage or replicate structure)
# or what its results carry (register label, calibration version): a
# seeded run's values differ under the new bytes, so a certificate issued
# under the prior bytes is REFUSED BY NAME -- 'issued under an estimator this
# package has since replaced: its value is not reproducible by the shipped
# estimator; re-issue' (verify._pin_sha_ok / _engine_identity) -- never
# verified against the superseded sha and never read as a tamper.  The entry
# exists so the sha is RECOGNISED as a prior pin of this package (not an
# unknown engine) and the refusal names the change and its date
PIN_HISTORY_REFUSED_CLASSES = ("estimator change",)

PIN_HISTORY = {
    "r1_engine": ({"sha256": ("4830e4ce4ff0936167f1244e6d5c150be93cab0d"
                              "a5dca33d74e553a193055274"),
                   "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                   "class": "text-only", "change": "text-only change",
                   "by": ("18d044c929168a545b40c2fb74149dd7ab689e1c"
                          "ee8eb96ade905f5078427d2b")},),
    "r1_engine_md": ({"sha256": ("ee14409e972f8fd707727798881d48f9a82341ac"
                                 "c740716e0928a5d1edc42225"),
                      "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                      "class": "text-only", "change": "text-only change",
                      "by": ("65cbef15afdebbb29eaebc6245ed501fdc0f507c"
                             "62dfa2a4c4d02ea70635a57e")},
                    {"sha256": "65cbef15afdebbb29eaebc6245ed501fdc0f507c62dfa2a4c4d02ea70635a57e",
                     "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                     "class": "text-only", "change": "text-only change: the engine note names the R3 register the estimate register and the exact / enclosure registers by those words",
                     "by": "337652d04bc61a775daf3ee1c75b0b92ad79cc128f01d826197ba2ad6dd441d9"},),
    "r2_rigor": ({"sha256": ("7144c2adbf36e97560e5d2e5679e266b3448e5c7"
                             "fab5c3477c5ff0b77214832e"),
                  "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                  "class": "text-only", "change": "text-only change",
                  "by": ("9062be49afc5fcd7e45ac2b9b16e86fef7d42ad3"
                         "763f19e111e4cfba051b37dd")},),
    "gpu_kit_core_spec": ({"sha256": ("f25fbcf9bbcc3e8c6ad37b0cfe71247a37470279"
                                      "6725dbf7ec98139dea7289dd"),
                           "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                           "class": "text-only", "change": "text-only change",
                           "by": ("e3a582b1780c8d628a24afc749d9fecaada70b67"
                                  "ad8807bc06338ce45e5cb6b0")},),
    "gpu_kit_core_mc": ({"sha256": ("a37b61af2399b704a0c34866d1f82ff77c9c32f4"
                                    "afe7c7602b317a016b7f11bb"),
                         "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                         "class": "text-only", "change": "text-only change",
                         "by": ("84292866f95ec2f13cae0e63d9df149aa0aca5c2"
                                "d04e35626ffbb6133d662e29")},),
    "gpu_kit_parseval": ({"sha256": ("ac72f205f27d91866f03c0581dddfc98b22c1994"
                                     "fface3f7089b1ce687ca477f"),
                          "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                          "class": "text-only", "change": "text-only change",
                          "by": ("1a04e29a1f3e4e6437899e641adacbb27e36c5d5"
                                 "cf2a4e992efab6ee5ab9be95")},),
    "r2_provenance": ({"sha256": ("b52f2fd5fd6e3293e23d12aec308a10716fd8763"
                                  "d73714e82483f13243232993"),
                       "superseded": "2026-09-08", "record": "pinned_notes_scrub",
                       "class": "text-only", "change": "text-only change",
                       "by": ("9e91cfa7b8ed77aecbde7f141fb819a771f48dd9"
                              "1949b4b87d9464f1fc1e2ab9")},),
    # the K2P R3 calibration tables: their citations scrubbed by
    # scripts/scrub_r3_calibration_citations.py (the record is the table's
    # own 'scrub' block: table_sha256_before_scrub; the runs, anchors,
    # summaries and tolerances byte-unchanged) and re-pinned
    "r3_calibration_table_k2p": ({"sha256": ("1aaee476ff779df58893e80c7d39be1228d0370d"
                                             "2d7720d283f6c4dbfbcb7f96"),
                                  "superseded": "2026-09-08", "record": "r3_calibration_table_k2p (its own scrub block)",
                                  "class": "text-only", "change": "text-only change",
                                  "by": ("bcca3e1c28e766d70417f95e3f3cdc2b0fc81e1a"
                                         "660da2d912bdcac5e3af6006")},),
    "r3_calibration_table_k2p_v1_1": ({"sha256": ("b026c23c9447442115e5a1ede937fa62f8e550ae"
                                                  "ab734c12528b54c7a1d1499d"),
                                       "superseded": "2026-09-08", "record": "r3_calibration_table_k2p_v1_1 (its own scrub block)",
                                       "class": "text-only", "change": "text-only change",
                                       "by": ("66c111ee9cadd6ddab4ccb958be9c672c21f7df1"
                                              "b11af4d373018b6881eeae52")},),
    # the package-code lanes whose refusal / snapshot code changed with every
    # value path byte-identical: the certificates issued under the previous
    # bytes verify against the accepted prior pin with the change named
    "free_r2_lane": ({"sha256": ("a223a039fcce42e171236b552378f8995455a7a4"
                            "e8c9fdf57d123bec9a90972d"),
                   "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                   "class": "non-value code change", "change": "non-value code change: the evaluator's and the driver's default pool width read from the admitted core count instead of os.cpu_count(); every value path byte-identical (the 0.2.0 RELEASE bytes)",
                   "by": ("ca24a389794fe9d1562ff98fb7369087d1e8db82"
                        "87f8c1b353ecd239603fbd9c")},
                  {"sha256": ("ca24a389794fe9d1562ff98fb7369087d1e8db82"
                            "87f8c1b353ecd239603fbd9c"),
                   "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                   "class": "non-value code change", "change": "non-value code change: the pool width bounded by the shared pool's one width ceiling (bounded_width) at both pool sites; every value path byte-identical",
                   "by": ("05e05f84a69ec15ea3e876a2eb74e1833bc6d106"
                        "3a14e394704f278565132aed")},
                  {"sha256": ("05e05f84a69ec15ea3e876a2eb74e1833bc6d106"
                            "3a14e394704f278565132aed"),
                   "superseded": "2026-09-09", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                   "class": "non-value code change", "change": "non-value code change: the refusals carry the capability class (python-flint / the fork start method) as a keyword; every value path byte-identical",
                   "by": ("b4adf0ad632c5ec64f169b1447cd49065e611449"
                        "e2a21f1614c53a002dfe0381")},
                  {"sha256": ("b4adf0ad632c5ec64f169b1447cd49065e611449"
                            "e2a21f1614c53a002dfe0381"),
                   "superseded": "2026-09-11", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                   "class": "non-value code change", "change": "non-value code change: the start method read without fixing the multiprocessing context and the refusal quoting the one fork unlock text; every value path byte-identical",
                   "by": ("10dec318ed435d10230fa8bb26cd3b16e99959e3"
                        "ae3b9b788e879e509961d7b8")},),
    "jcr_r2_lane": ({"sha256": ("03d4996953715e85b590fa7afdc3e8d5a105afa0"
                           "b68f9cca865c955ebb014666"),
                  "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                  "class": "non-value code change", "change": "non-value code change: an intermediate whose default pool width read the admitted core count; superseded the same day by the bytes the release shipped (the current authority, the width bounded at the call site); every value path byte-identical",
                  "by": ("76f5c7745db18a4860d0355a8dc48d4abca8dcae"
                       "63341e2dc01b498a5622ad69")},),
    # the four spectral-kit modules pinned BY KEY at format 0.2.1 whose
    # format-0.2.0 bytes differ from the pinned ones: the sys.path preamble of each
    # dropped an environment / sibling-tree override (the kit directory alone
    # resolves its imports) in the same commit that scrubbed the pinned notes;
    # every value path byte-identical.  The modules were not pinned then, so
    # the scrub record's rows for them carry no pin key: the record of each
    # entry is the delivered history (a commit carries the previous bytes)
    "gpu_kit_b3_5d_smart": ({"sha256": "5e0182db5f0dbe9e48ce34d559c6a52c055a03295fee02f441edc64dcd3946d6",
                             "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                             "class": "non-value code change", "change": "non-value code change: the $PHYLOEXACT_GKZ_DIR sys.path override removed from the import preamble (the kit directory alone resolves the module's imports); every value path byte-identical (the 0.2.0 RELEASE bytes)",
                             "by": "ff12cbb907d5c6e41e49c8d0a4cf8fa31eccaf60836f570680be800536e52034"},),
    "gpu_kit_b3_recurrence": ({"sha256": "f21b889d64acff1d4be319086b5aef07e692514150c8e376e9bb5f28aba931ca",
                               "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                               "class": "non-value code change", "change": "non-value code change: the $PHYLOEXACT_GKZ_DIR sys.path override removed from the import preamble; every value path byte-identical (the 0.2.0 RELEASE bytes)",
                               "by": "7a86e273e479e7ad293c288186c07bc64a400ef7b6587f24bfb99f2aa5bf1a63"},
                              {"sha256": "7a86e273e479e7ad293c288186c07bc64a400ef7b6587f24bfb99f2aa5bf1a63",
                               "superseded": "2026-09-20",
                               "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                               "class": "text-only",
                               "change": "text-only: the module docstring's decision-rule line no longer cites an unshipped campaign document by name; every code byte identical",
                               "by": "3612a84c09866ab00a99e1e863b4d7692f83e00b1ced261fb1aa0dc9d7d3204e"},
                            {"sha256": "3612a84c09866ab00a99e1e863b4d7692f83e00b1ced261fb1aa0dc9d7d3204e",
                              "superseded": "2026-09-21",
                              "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                              "class": "text-only",
                              "change": "text-only: the module docstring's method line no longer cites an unshipped script; every code byte identical",
                              "by": "9f19bbf49d10567e458e531887d60c3277b7e2788feffca126cd0a082cb9472e"},),
    "gpu_kit_latent": ({"sha256": "d851d375756629c9cd371fa4dd062635e849a778a92e95db4fc3524ee2c0d991",
                        "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                        "class": "non-value code change", "change": "non-value code change: the $PHYLOEXACT_GKZ_DIR sys.path override removed from the import preamble; every value path byte-identical (the 0.2.0 RELEASE bytes)",
                        "by": "65fbba18e022172c78cf65764b29b78bb707db37661544727909b8f912c357ee"},),
    "gpu_kit_w_spec": ({"sha256": "32dd2e0769b5b55cf43c4b118f7c0b38211ed8c25c8642d769fb98d741a7a4f6",
                        "superseded": "2026-09-08", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                        "class": "non-value code change", "change": "non-value code change: the sibling-tree sys.path insertion replaced by the kit directory itself (which ships fast_core); every value path byte-identical (the 0.2.0 RELEASE bytes)",
                        "by": "d1b60efe4950b2d4a9269c5a64d36ae2ca972d742957924f27d07618150f00c4"},),
    "gm_lane": ({"sha256": ("26072b3b0c02d7ebf35affb1f80309f57873163a"
                             "fda5a7a784e0bdd283db87b5"),
                 "superseded": "2026-09-14", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                 "class": "non-value code change", "change": "non-value code change: the GM R3 route withheld at the front door by the module constant RELEASE_OFFERS_GM_R3 = False and the refusal's scope certificate release_unavailable(); no kernel, estimator, seed stream or calibration path touched -- every value the lane computes byte-identical",
                 "by": ("bccf25f0018c0dfcfeed3e49351f16d1dda1b0b8"
                        "d7cc54289a6ee7b2a60f89aa")},),
    "adequacy_lane": ({"sha256": ("a7a62191c02d037c5ae57e477575fe13135abdac"
                             "1269f086bfe53e97dfd1a105"),
                    "superseded": "2026-09-11", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                    "class": "non-value code change", "change": "non-value code change: the prior-predictive certificate's capability snapshot taken at emit time; every value path byte-identical",
                    "by": ("14f33fa3aea19e8e2753eae2cc767abd3e6dafe9"
                         "9fbb7dc5cbf46abe0e4f25dc")},
                   {"sha256": ("14f33fa3aea19e8e2753eae2cc767abd3e6dafe9"
                               "9fbb7dc5cbf46abe0e4f25dc"),
                    "superseded": "2026-09-12", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                    "class": "non-value code change", "change": "non-value code change: the R3 route reads the adequacy floor of router.R3_BUDGET_MIN on every path (a refusal before any draw) and flags a low effective sample size by name in the notes; every draw, table value and standard error byte-identical",
                    "by": ("6f12c26de66d4f3715b497ee5967b6ae75cc088c"
                           "78db9fb4ad3094c568ed319d")},
                   {"sha256": ("6f12c26de66d4f3715b497ee5967b6ae75cc088c"
                               "78db9fb4ad3094c568ed319d"),
                    "superseded": "2026-09-13", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                    "class": "reduction-order change", "change": "reduction-order change: the R3 route's per-class weight sums over the draws reduced PAIRWISE (numpy's 1-D sum per column) instead of by a sequential axis-0 reduction, so the verifier's reproduction bound (SPEC 'The float law', F1: depth ceil(log2 n) + c1) is derived from the reduction actually performed; the draws, the log-weights, the ESS and every exact-route value byte-identical, each predictive / MC standard error moved by ulps (measured: below 1e-13 relative) -- a certificate issued under the prior bytes verifies under law F1",
                    "by": ("264dcc2b7041948e832851f7121ba73ba92dff91"
                           "8ef647f1ac2dc30b599b335d")},
                   {"sha256": ("264dcc2b7041948e832851f7121ba73ba92dff91"
                               "8ef647f1ac2dc30b599b335d"),
                    "superseded": "2026-09-14", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                    "class": "non-value code change", "change": "non-value code change: the prior predictive's zero-site dataset block hoisted into the module constant PRIOR_PREDICTIVE_DATASET_BLOCK (the producer copies it; the verifier holds a certificate's block EXACTLY equal to it); every emitted byte of every certificate identical",
                    "by": ("f175775fe221554bcf5d7af173590dc09ef4826d"
                           "9ffacd89efe7fa27c89c3aa4")},
                     {"sha256": "f175775fe221554bcf5d7af173590dc09ef4826d9ffacd89efe7fa27c89c3aa4",
                      "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                      "class": "non-value code change", "change": "non-value code change: the labeled route's refusals name the served MODELS (r3_served_models: HKY85, GTR+Gamma4-Yang, JC69) instead of family codes; every value path byte-identical",
                      "by": "33e7a97b7d3cebf4e292881fad379bf49b0ac628922f453114e2a26107e7b85e"},
                     {"sha256": "33e7a97b7d3cebf4e292881fad379bf49b0ac628922f453114e2a26107e7b85e",
                      "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                      "class": "non-value code change", "change": "non-value code change: the lane's module version is jill-adequacy/v3 and its register-law statement says the labeled route's numbers are ESTIMATES that never feed an exact-register claim (REGISTER_LAW_TEXTS keeps v2's statement verbatim so a v2 certificate verifies against its own); every value path byte-identical",
                      "by": "19aa8139a2a1ed477547b03bccab42eb1eccabbde85bc6f1893178419ec50543"},
                     {"sha256": "19aa8139a2a1ed477547b03bccab42eb1eccabbde85bc6f1893178419ec50543",
                      "superseded": "2026-09-18", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                      "class": "non-value code change", "change": "non-value code change: the labeled route's low-ESS note names the reproduction ceiling and the prior-draw envelope; the site-pattern discrepancy's note prints no analytic noise floor and the fold-class routes' note prints the chi-square noise scale as a range (noise_scale_note / SITE_PATTERN_NOISE_NOTE); notes only -- every table, predictive, discrepancy value and seeded pass is unchanged",
                      "by": "58377a9a9f963c5e221efd022f752547fd921aa1b5ba0b9f2562368dcb16431b"},
                     {"sha256": "58377a9a9f963c5e221efd022f752547fd921aa1b5ba0b9f2562368dcb16431b",
                      "superseded": "2026-09-19", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                      "class": "non-value code change", "change": "non-value code change: register='auto' at px.check_adequacy takes the router's own 'auto' decision (ONE call site; route SELECTION only: the exact route where that decision is the exact register, else the labeled route with the router's route note carried) -- every route's tables, predictive values, discrepancies and seeded passes are byte-identical to the previous bytes', so every certificate issued under them verifies unchanged",
                      "by": "8381171bfe5be700c047d338921cdb43b7cf6b67233746d8ab5e17b432cba7c7"},
                     {"sha256": "8381171bfe5be700c047d338921cdb43b7cf6b67233746d8ab5e17b432cba7c7",
                     "superseded": "2026-09-19", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                     "class": "non-value code change", "change": "non-value code change: one word of the auto route note ('the enclosure route' for the R2 unlock); notes only -- every table, predictive value, discrepancy and seeded pass unchanged",
                     "by": "323cbd7b46866f23f08a1115f9a7943e9bb9fcb9db584c3f7af0b6b87c12e62f"},
                     {"sha256": "323cbd7b46866f23f08a1115f9a7943e9bb9fcb9db584c3f7af0b6b87c12e62f",
                     "superseded": "2026-09-19", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                     "class": "non-value code change", "change": "non-value code change: under register='auto' a family with no labeled adequacy route (K2P) is refused with the EXACT register's own reason and unlock, as before the auto-decision change (refusal text only; every served route's tables, values and seeded passes unchanged)",
                     "by": "cf8d7a768db88fbdd2b7b2f05fbc7e7a0f7d63652c56828aa5d552c13d98835c"},
                    {"sha256": "cf8d7a768db88fbdd2b7b2f05fbc7e7a0f7d63652c56828aa5d552c13d98835c",
                     "superseded": "2026-09-21", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                     "class": "text-only", "change": "text-only: the prior predictive's refusal of the recoded label 'JC-SR4' names the right unlock (pass model='JC69'; no rows exist to recode) -- a message string; every value path byte-identical",
                     "by": "d92e996381b1245c8c9773c06d2651587e1d043f76f0cc8a6b289b912dba1fae"},),
    "r3_estimator": ({"sha256": "03de8ae1b5e24701b8745eca9f65e3ab9fa0ad07e3dcfa944969bb0c562ac80d",
                     "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                     "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- estimator.py: REPLICATES, the replicate fields of EvidenceResult / SurveyResult and their certificate, the symmetries handed to the engine",
                     "by": "57d0a8894aa8a55d9043d624bb7eb7c0c32e2f047a3eb28bc2c1d5befd942748"},),
    "r3_engine": ({"sha256": "27b9fb022932bd61b20b7e835c2c5e1d82cf320b53ad1916c6c8f5f22b254c13",
                  "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                  "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- engine.py: quartet_symmetries, mixture_pilot, rqmc_is_mixture, replicated_is, estimate_v1 / estimate_v2 rewritten",
                  "by": "cd31482ebbef01dc7867ea474ff2f36a208f746c32cad28f4cbd310e2d3e8df2"},),
    "r3_models": ({"sha256": "52cdba060e208dd29d5e4d28ff7102d43551079cf69aa549dbb7eebfa5233352",
                  "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                  "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- models.py: the JC69 model hands the tree's automorphisms (meta['symmetries']) to the estimator",
                  "by": "deecbfd0b957db29de67ca9275129cc15ccd8219e82d3e38812eff4097cbf04e"},),
    "r3_prior": ({"sha256": "a06bca54426f48c93b5e5776eba988be1acc7bd793f8d8595e8ceb9ac51b4b97",
                 "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                 "class": "non-value code change", "change": "non-value code change: BetaPrior refuses non-finite, non-positive and above-SHAPE_MAX shapes by name at construction (an OverflowError of the exact-copy attempt caught); every admitted prior's value path byte-identical",
                 "by": "aea1149541651684fd6969f17e87aa942912171d0f1395f93b7743922430070a"},),
    "r3_k2p": ({"sha256": "bd0abf04536b6b6c901f242ff8110c262c2ba952b6a2719f5749b965bae77964",
               "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
               "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- k2p.py: the K2P model hands the automorphisms on its 2E-cube to the estimator and declares calibration_key 'k2p-v2' (the table banked on this estimator)",
               "by": "c0be04baa52b38acfde66e1e9e7250b59b5688fb09ab9f128f85c75260a37f90"},),
    "r3_calibration": ({"sha256": "2edee3ac212c89aae06403cc111176b79ca05d7a9a62890a588c143f178c2af4",
                       "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                       "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- calibration.py: the default calibration version is 'v2' and 'k2p-v2' is registered (the tables banked on this estimator; the previous tables kept as the previous estimator's record)",
                       "by": "7719c1107b68a84c6da46d0c1d37713b7cb074c4c99c08b86365fb2a3adc4057"},),
    "r3_survey": ({"sha256": "9b0aa680590b9ef106f2acaa697218f65b8a4037a8fee9dbcaca096cfd10f197",
                  "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                  "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- survey.py: the batched engine's chains multi-start per window, the symmetric images as components, the importance stage in replicate blocks",
                  "by": "b1d384e9017eaefe1a2e0aff7436164a088aec0674a98608a9fd8e3b5d8f0195"},),
    "r3_registers": ({"sha256": "83cba08e17d3e72855aab378b0201c93c5d6a89f262f362cea591ea33aa2893c",
                     "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                     "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- registers.py: the register label the estimator writes on its records is 'R3-estimate' (the vocabulary: an ESTIMATE, never an exact or enclosure claim)",
                     "by": "7a1fb561290f907fda3eb3935741f0f9a2b45ab76fd60df716f4b2165537de23"},),
    "r3_init": ({"sha256": "728818785d56e584dcfda27209c11ada6b90d7231203d5b96f2d337f09916d46",
                "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                "class": "estimator change", "change": "estimator change: the R3 estimator's pilot became a multi-start defensive mixture over the modes it finds AND their images under the tree's automorphisms, its importance stage a deterministic mixture run as independent scrambled replicates whose spread every result carries; a seeded run's values differ from the previous bytes', so a certificate issued under them is refused by name (re-issue) -- __init__.py: the package docstring and version (0.3.0) of the changed estimator",
                "by": "02f6579bcf5928a0b03f1bdd41ddf50509da18a946f04ad26c76c62a0febe2a1"},),
    "r3_gate": ({"sha256": "60dfbf9d2146c0e248e020b3cf9b52cef3da786851a52693efebdf60121065ce",
                "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                "class": "non-value code change", "change": "non-value code change: the regression gate's default calibration version read from calibration.DEFAULT_VERSION and its texts naming the re-banked table; the gate computes no certificate value",
                "by": "96c2c7d0025e5cdde7fc12d00a09395553a4af0d1a325ccd319c86bb45e4fb60"},),
    "r3_readme_example": ({"sha256": "2713907ad73b82d5903427b8a3098dfc1ab5de6eeb9e6b8b44b0fe40d7ee1675",
                          "superseded": "2026-09-17", "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                          "class": "text-only", "change": "text-only change: the README example's printed register label and replicate fields",
                          "by": "96f839e9638c08933e46cc79b8ceb71b308b6533321780b5e1c6d78c2bb4e621"},),
    "r0_recode": ({"sha256": "f77a86e54fc55603e5b285805d97527885b84f6a31b6f3f4b885230ca2e73373",
                  "superseded": "2026-09-21",
                  "record": "the delivered history (a commit of it carries the previous bytes at the pin's path)",
                  "class": "text-only",
                  "change": "text-only: the module docstring states how the tables were checked and that the 6-state engine is not shipped, without campaign vocabulary or a reference to an unshipped design document; every code byte identical",
                  "by": "3adeb9de3f94a893c7ac26d93b3f5a093681d330825d522d96c0ee09c0e03192"},),
}


def pin_history(key):
    """The accepted prior pins of ``key`` (oldest first), () for a pin
    whose bytes never changed."""
    return tuple(PIN_HISTORY.get(key, ()))


def superseded_pin(key, sha):
    """The HISTORY entry of ``key`` whose sha256 is ``sha`` (an accepted
    prior pin of that key), else None.  A sha equal to the current
    authority is not superseded (None): callers read the current table
    first."""
    if not isinstance(sha, str):
        return None
    for e in pin_history(key):
        if e["sha256"] == sha:
            return e
    return None


def superseded_refused(entry):
    """True when the HISTORY entry's class is one whose prior certificates
    are REFUSED by name (PIN_HISTORY_REFUSED_CLASSES: an estimator change),
    not verified against the superseded sha."""
    return isinstance(entry, dict) and entry.get("class") in PIN_HISTORY_REFUSED_CLASSES


def superseded_refusal(entry):
    """The ONE refusal text for a certificate issued under a prior pin of a
    REFUSED class (an estimator change)."""
    return (f"issued under superseded pin {entry['sha256']}, superseded {entry['superseded']} by an ESTIMATOR CHANGE the pin "
            f"table declares as: {entry['change']} (record {entry['record']}) -- the certificate's values were produced by an "
            "estimator this package has since replaced and are not reproducible by the shipped estimator: REFUSED BY NAME (not a "
            "tamper); re-issue the certificate with the current package")


def superseded_verdict(entry):
    """The ONE verdict text a verifier row carries for a certificate
    verified against an accepted prior pin."""
    # the class / change text is the pin table's DECLARED classification of
    # the supersession (a maintainer's record carried in the delivered history
    # and held there by gate V36 -- blob, chain, admitted class name); the
    # verifier does not re-derive it from the two byte strings, and the row
    # says so rather than print it as its own finding
    return (f"verified against superseded pin {entry['sha256']}, superseded {entry['superseded']}; the pin table "
            f"DECLARES this supersession as: {entry['change']} (record {entry['record']}) -- a declared classification "
            "carried in the delivered history, not re-derived by this verifier from the two byte strings")


def pin_sha_status(key, sha):
    """('current', None) when ``sha`` is the pin's current authority,
    ('superseded', entry) when it is an accepted prior pin of ``key``,
    (None, None) when it names neither."""
    if isinstance(sha, str) and PIN_SHA256.get(key) == sha:
        return "current", None
    e = superseded_pin(key, sha)
    if e is not None:
        return "superseded", e
    return None, None


class PinIntegrityError(RuntimeError):
    """A resolved pinned artifact does not match its recorded sha256
    authority.  NEVER caught-and-fallen-through: a corrupt local copy must
    fail validate (gate V15), never be papered over."""


_PIN_ROOT_OVERRIDE = None


def _canon(path):
    """The ONE spelling the pin layer COMPARES and KEYS paths by:
    os.path.realpath (symlinks resolved, absolute, normalised).  Every
    governed-root test, every pinned-file table key, every candidate the
    finder examines (the '' entry's cwd included) and every live-module /
    verified-bytes record goes through it, ON BOTH SIDES.  Comparing
    os.path.abspath spellings once left a governed tree reached through a
    symlinked spelling ungoverned under the other one: a pin root registered
    as /var/... while the interpreter's cwd read /private/var/... (macOS
    temporary directories are symlinks), so a sourceless .pyc in the
    governed directory EXECUTED through the '' entry; a symlinked install
    prefix or bind-mounted home is the same case on any platform.  The
    spelling a caller registers or passes is kept for path CONSTRUCTION
    (resolve_pin, pin_dir: the paths handed back read as the caller gave
    them); identity is decided on the canonical form only."""
    return os.path.realpath(path)


def set_pin_root(path):
    """Set (or clear, with None) the --pin-root override; takes precedence
    over $PHYLOEXACT_PIN_ROOT."""
    global _PIN_ROOT_OVERRIDE
    _PIN_ROOT_OVERRIDE = os.path.abspath(path) if path else None


_PIN_ROOT_ENV = {}      # the environment's pin root, made absolute ONCE at first read (like the override)


def _pin_root():
    """The pin root: the --pin-root override, else $PHYLOEXACT_PIN_ROOT made
    ABSOLUTE against the cwd at its FIRST read and kept (a relative root once
    resolved against whatever the cwd was at each later call, so the
    governed table and the path construction could disagree after a chdir)."""
    if _PIN_ROOT_OVERRIDE:
        return _PIN_ROOT_OVERRIDE
    env = os.environ.get("PHYLOEXACT_PIN_ROOT")
    if not env:
        return None
    if env not in _PIN_ROOT_ENV:
        _PIN_ROOT_ENV[env] = os.path.abspath(env)
    return _PIN_ROOT_ENV[env]


def bundle_root():
    """Layer (b): the directory containing the phyloexact package."""
    return os.path.dirname(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))))


def resolve_pin(key):
    """Resolution order (a) pin-root, (b) bundle-local.
    First EXISTING path wins; no sha check here (see pin_path)."""
    rel = PIN_RELPATH[key]
    root = _pin_root()
    if root:
        p = os.path.join(root, rel)
        if os.path.exists(p):
            return p
    return os.path.join(bundle_root(), rel)


def resolve_rel(relpath):
    """Resolution order (a) pin-root, (b) bundle-local for a bundle-relative
    path a pinned RECORD lists (a vendored bank, dataset or table file named
    in a PROVENANCE.json): the file is served from the same layer order as
    the record, so a copy staged under --pin-root is the one read AND the
    one sha-checked against the record -- never a bundle-local read behind
    a pin-root record.  No sha check here: the record that lists the path
    carries the file's authority, and the record itself is a pinned file."""
    root = _pin_root()
    if root:
        p = os.path.join(root, relpath)
        if os.path.exists(p):
            return p
    return os.path.join(bundle_root(), relpath)


# the (key, abspath) pairs whose content check last passed -- a record of
# what was verified, NEVER a cache the content check consults: every
# pin_path call re-hashes the served file (a table edited in place after an
# earlier verification in the same process once served unhashed)
_VERIFIED = {}


def verify_pin_bytes(key, path, data):
    """Hold ``data`` (the bytes read from ``path`` for pin ``key``) to the
    pin table's sha256 authority; raises PinIntegrityError on a mismatch.
    The ONE content check of the pin layer: pin_path applies it to the
    served file on every resolution, and a reader that parses a pinned
    record applies it to the very bytes it parses (lanes.r3)."""
    import hashlib
    want = PIN_SHA256.get(key)
    if want is None:
        return
    got = hashlib.sha256(data).hexdigest()
    if got != want:
        raise PinIntegrityError(
            f"pin integrity failure for {key!r}: sha256 mismatch "
            f"at {path} (served {got[:16]}..., authority "
            f"{want[:16]}...).  The pin's recorded sha256 is the "
            f"authority regardless of which resolution layer "
            f"(pin-root / bundle-local) served the bytes; "
            f"refusing to proceed on corrupt data.")
    _VERIFIED[(key, _canon(path))] = True


def read_pin_bytes(key):
    """(path, bytes) of a pinned FILE: the bytes read once and held to the
    sha256 authority BEFORE they are returned, so a caller parses exactly
    the bytes that were verified (never a second read of the path)."""
    p = resolve_pin(key)
    with open(p, "rb") as f:
        data = f.read()
    verify_pin_bytes(key, p, data)
    return p, data


# the dotted name of the vendored quintet tree: never importable through the
# import system (see _PinPathFinder.find_spec)
VENDORED_QUINTET_PACKAGE = "phyloexact.quintet._vendor"


def json_pin(key):
    """The JSON record a pin names, parsed from the bytes read_pin_bytes held
    to the sha256 authority -- ONE read: the object parsed is the object
    that was hashed (never json.load(open(pin_path(key))), a second open of
    the path after the hash)."""
    return json.loads(read_pin_bytes(key)[1])


def pinned_text(key):
    """The text of a pinned file, decoded from the sha-held bytes (one read)."""
    return read_pin_bytes(key)[1].decode("utf-8", errors="replace")


class SourceEncodingRefused(PinIntegrityError):
    """A Python source whose DECLARED encoding (PEP 263 cookie / BOM, read
    the way the interpreter reads it) is not utf-8: refused by name.  Under
    a cookie naming another codec (unicode_escape, utf-7, latin-1, a rot13-
    like codec ...) the interpreter executes text that a utf-8 reading of
    the same bytes does not show -- an escaped newline inside a comment
    becomes a statement -- so 'the bytes parsed == the bytes executed' holds
    only when the parse decodes exactly as the import system does AND the
    codec is the one every reader of the file assumes."""


# the source encodings a governed / measured Python file may declare: utf-8,
# with or without the BOM (tokenize.detect_encoding names the BOM form
# 'utf-8-sig'); every other declared codec is refused by name
SOURCE_ENCODINGS_ADMITTED = ("utf-8", "utf-8-sig")


def source_declared_encoding(data):
    """The source encoding the INTERPRETER will use for ``data`` (bytes):
    tokenize.detect_encoding -- the import system's own PEP 263 / PEP 3120
    reader (the BOM, then a coding cookie on line 1 or 2) -- normalised
    through codecs.lookup.  Raises SourceEncodingRefused when the
    declaration itself is invalid (an unknown codec, a BOM contradicting the
    cookie): the interpreter would refuse the file too, and a verifier must
    not read it as utf-8 either."""
    import codecs
    import io
    import tokenize
    try:
        enc, _lines = tokenize.detect_encoding(io.BytesIO(data).readline)
    except SyntaxError as exc:
        raise SourceEncodingRefused(f"declared source encoding INVALID ({exc}) -- refused by name (the interpreter refuses the file too)") from None
    try:
        return codecs.lookup(enc).name
    except LookupError:                                   # pragma: no cover (detect_encoding looks it up first)
        raise SourceEncodingRefused(f"the source declares an unknown encoding {enc!r} -- refused by name") from None


def decode_python_source(data, what="the source"):
    """Decode Python source BYTES exactly as the import system does --
    tokenize.detect_encoding for the codec (BOM and PEP 263 cookie) and
    importlib.util.decode_source for the text (BOM stripped, universal
    newlines) -- and REFUSE BY NAME a declared encoding that is not utf-8
    (SOURCE_ENCODINGS_ADMITTED).  The ONE decoder of every place the package
    parses Python source that an interpreter also executes (the pin finder's
    loader, the receipt script binding and its helper canon, the gates' AST
    reads of shipped modules): what is parsed is what would run, and a file
    that asks the interpreter to read it under another codec never reaches a
    parse or an exec."""
    if isinstance(data, str):
        # TEXT already decoded by a caller: the law is a property of THIS
        # decoder, not of its call graph -- the text's own first two lines are
        # read for a PEP 263 cookie exactly as the interpreter would read them
        # (the text re-encoded as utf-8 through tokenize.detect_encoding) and a
        # declared codec that is not utf-8 is refused by name here too
        head = "\n".join(data.split("\n", 2)[:2]).encode("utf-8", errors="replace")
        enc = source_declared_encoding(head)
        if enc not in SOURCE_ENCODINGS_ADMITTED:
            raise SourceEncodingRefused(f"declared source encoding {enc!r} (a PEP 263 coding cookie in decoded text) refused by "
                                        f"name -- only utf-8 is admitted; the file: {what}")
        return data
    enc = source_declared_encoding(data)
    if enc not in SOURCE_ENCODINGS_ADMITTED:
        raise SourceEncodingRefused(f"declared source encoding {enc!r} (a PEP 263 coding cookie) refused by name -- only utf-8 is "
                                    f"admitted; under another codec the interpreter executes text a utf-8 reading does not show (an "
                                    f"escaped newline inside a comment becomes a statement); the file: {what}")
    try:
        return importlib.util.decode_source(data)
    except (SyntaxError, UnicodeDecodeError) as exc:
        raise SourceEncodingRefused(f"source bytes that do not decode as utf-8 ({type(exc).__name__}: {str(exc)[:120]}) -- refused by name; the file: {what}") from None


def pinned_fasta(key, taxa=None):
    """A phyloexact.Dataset parsed from a pinned FASTA fixture's sha-held
    bytes (Dataset.from_fasta_text over read_pin_bytes: the rows are the
    bytes that were hashed)."""
    from ..dataset import Dataset as _DS
    p, data = read_pin_bytes(key)
    return _DS.from_fasta_text(data.decode("utf-8", errors="replace"), taxa=taxa, source=p)


def live_module_name(key):
    """The dotted module name a package-code pin is imported under
    (phyloexact/lanes/gm.py -> 'phyloexact.lanes.gm'); None for a pin that
    is not a .py under the package tree (a vendored engine is loaded under
    its own phyloexact_pin_<key> name by load_pinned and held there)."""
    rel = PIN_RELPATH.get(key, "")
    if not rel.endswith(".py") or not rel.startswith("phyloexact/"):
        return None
    return rel[:-3].replace("/", ".")


def hold_live_module(key, path=None):
    """The identity law on the LIVE OBJECT: when the module a package-code
    pin names is present in sys.modules, it must have been executed by the
    pin layer's source loader (PinSourceLoader) with no bytecode cache
    (__cached__ None) from the very file the pin resolves to (``path``:
    resolve_pin(key)) -- a module the standard loader executed (from a
    __pycache__ .pyc whose header matches the source), one imported before
    the finder governed it, or one executing from another copy than the
    file whose bytes are hashed, refuses by name (PinIntegrityError).  A
    module not yet imported is not held (nothing executed); the on-disk
    sha check is pin_path's own.  Called on every pin_path / pin_sha256 /
    engine_id so the verifier's identity rows (they read the pin through
    these) and the lanes' own lane_id() blocks decide on the object that
    RAN, never on the disk bytes alone."""
    name = live_module_name(key)
    if name is None:
        return None
    mod = sys.modules.get(name)
    if mod is None:
        return None
    path = _canon(path or resolve_pin(key))
    loader = getattr(mod, "__loader__", None)
    f = getattr(mod, "__file__", None)
    cached = getattr(mod, "__cached__", "unset")
    ok = (isinstance(loader, PinSourceLoader) and cached is None and bool(f) and _canon(f) == path
          and _EXECUTED.get(id(mod)) == path)
    if not ok:
        # the loader class first: a verifier row carries this text truncated
        raise PinIntegrityError(
            f"pin layer: the live module {name!r} (pin {key!r}) was executed by {type(loader).__name__}, not by "
            f"the pin layer's source loader from the pinned file (__cached__ {cached!r}, file {f}, pin resolves "
            f"to {path}); the identity of a pinned module is the object that RAN, never the disk bytes alone -- "
            f"refusing a module whose executed bytes the pin layer did not serve")
    return mod


def pin_path(key):
    """Resolve a pinned FILE and enforce the sha256 authority (when one is
    recorded) on EVERY call -- the served file is hashed each time, never
    a per-process cache.  The authority applies to WHICHEVER path served
    the bytes.  For a package-code module pin the LIVE module (when
    imported) is held to the pin layer's loader too (hold_live_module)."""
    p = resolve_pin(key)
    if PIN_SHA256.get(key) is not None:
        with open(p, "rb") as f:
            data = f.read()
        verify_pin_bytes(key, p, data)
    hold_live_module(key, p)
    return p


def pin_dir(key):
    """Resolve a pinned DIRECTORY (existence-based; no dir-level hash)."""
    return resolve_pin(key)


_MODULES = {}

# ---- the bytecode law (module docstring): the pin layer's loader, its
# finder and the caching-off context ----
_BYTECODE_STATE = {"depth": 0, "saved": None, "prefix": None}


def _private_pycache_prefix():
    """A per-process, freshly created, EMPTY directory the interpreter is
    pointed at for bytecode caches while a pin load runs (sys.pycache_prefix,
    PEP 3147 lookups go there and find nothing): no .pyc beside a source
    file on the host is consulted, and with sys.dont_write_bytecode set
    none is written anywhere."""
    p = _BYTECODE_STATE["prefix"]
    if p is None or not os.path.isdir(p):
        p = tempfile.mkdtemp(prefix="phyloexact-nocache-")
        _BYTECODE_STATE["prefix"] = p
        # removed when the interpreter exits (an empty directory per process
        # once accumulated in the temp directory forever)
        import atexit
        import shutil
        atexit.register(shutil.rmtree, p, True)
    return p


@contextlib.contextmanager
def bytecode_off():
    """Bytecode caching OFF for every import and module execution inside the
    block (re-entrant): sys.dont_write_bytecode set, the interpreter's cache
    location redirected to a private empty directory -- so a cached .pyc
    beside a source file, one whose header matches the source's mtime and
    size, is never read by the standard source loader -- numba's cache
    directory redirected there too (the jitted kernels of a pinned module
    compile from its source in this process, never from an on-disk cache
    beside it), and the import system's directory caches invalidated on
    entry and on exit.  The pinned
    engines' own chained loads (enclosure_v3 -> enclosure_v2 -> enclosure
    through importlib.util.spec_from_file_location, their documented
    behaviour) run inside it and compile from source.  Restored on exit."""
    st = _BYTECODE_STATE
    if st["depth"] == 0:
        # numba's on-disk cache of a jitted function (an index and machine
        # code under __pycache__ beside the source, keyed on the source's
        # mtime and size like a .pyc) is the same class of unhashed cache:
        # while a pin load runs, its cache directory is the private one too
        # (numba.config.CACHE_DIR is read when a cache=True function is
        # decorated, i.e. while the pinned module's body executes).  numba
        # is imported BEFORE the redirection so its own modules are not
        # compiled from source needlessly; absent numba, nothing to do.
        nb = sys.modules.get("numba")
        if nb is None and importlib.util.find_spec("numba") is not None:
            import numba as nb
        prefix = _private_pycache_prefix()
        st["saved"] = (sys.dont_write_bytecode, sys.pycache_prefix,
                       nb, (nb.config.CACHE_DIR if nb is not None else None))
        sys.dont_write_bytecode = True
        sys.pycache_prefix = prefix
        if nb is not None:
            nb.config.CACHE_DIR = os.path.join(prefix, "numba")
        importlib.invalidate_caches()
    st["depth"] += 1
    try:
        yield
    finally:
        st["depth"] -= 1
        if st["depth"] == 0:
            sys.dont_write_bytecode, sys.pycache_prefix, nb, cache_dir = st["saved"]
            if nb is not None:
                nb.config.CACHE_DIR = cache_dir
            st["saved"] = None
            importlib.invalidate_caches()


# the modules this loader EXECUTED, by object identity -> the file whose
# bytes were compiled: a private record hold_live_module reads beside the
# module's own attributes (a module body cannot forge its entry here by
# setting __loader__ / __cached__ on itself)
_EXECUTED = {}


class PinSourceLoader(importlib.abc.Loader):
    """The ONE loader of the pin layer: a module is executed from its SOURCE
    bytes, read once and compiled here -- never a cached .pyc, never the
    standard source loader's mtime/size-matched cache lookup -- and, when
    the file is a pinned key, the very bytes compiled are held to the pin
    table's authority first (verify_pin_bytes): an edited pinned module
    refuses at import BY NAME.  __cached__ is None on every module it
    executes; the module body runs with bytecode caching off; the module
    is recorded in _EXECUTED by object identity."""

    def __init__(self, fullname, path, key=None, is_pkg=False):
        self.name = fullname
        self.path = path
        self.key = key
        self._is_pkg = is_pkg

    def create_module(self, spec):
        return None

    def get_filename(self, fullname=None):
        return self.path

    def is_package(self, fullname=None):
        return self._is_pkg

    def get_data(self, path):
        with open(path, "rb") as f:
            return f.read()

    def get_source(self, fullname=None):
        return decode_python_source(self.get_data(self.path), f"the governed module {self.path}")

    def get_code(self, fullname=None):
        # ONE read; the pinned bytes held to the authority; the bytes DECODED
        # as the import system decodes them with a non-utf-8 declared codec
        # refused by name (SourceEncodingRefused, a PinIntegrityError: a
        # governed module carrying a foreign coding cookie refuses at import);
        # the TEXT so decoded is what is compiled -- never the raw bytes, whose
        # cookie the compiler would honour on its own
        data = self.get_data(self.path)
        if self.key is not None:
            verify_pin_bytes(self.key, self.path, data)
        text = decode_python_source(data, f"the governed module {self.path}")
        return compile(text, self.path, "exec", dont_inherit=True)

    def exec_module(self, module):
        code = self.get_code(module.__name__)
        module.__file__ = self.path
        module.__cached__ = None
        _EXECUTED[id(module)] = _canon(self.path)
        with bytecode_off():
            exec(code, module.__dict__)


def package_root():
    """The package directory (<bundle root>/phyloexact): every module under
    it is governed by the finder (the WHOLE package under the bytecode law)."""
    return os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _governed_roots():
    """The directory TREES the pin layer governs (every directory under
    them): the package directory itself (<bundle root>/phyloexact: every
    phyloexact.* module, pinned or not), <bundle root>/pins, the bundle's
    own scripts/ and examples/ trees (the producer helpers the ship scripts
    import by bare name) and, when a pin root is set, <pin root>/pins.  The
    BUNDLE ROOT is governed as ONE DIRECTORY -- its own top level, the
    directory a PYTHONPATH= install puts on sys.path (a sourceless flint.pyc
    planted there once shadowed python-flint inside the verifier process)
    -- and NOT as a tree (_governed_toplevel_dirs): an unrelated subtree of
    it (a virtual environment created inside the unpacked directory, its
    site-packages with numpy's extension modules; a build/ directory) is
    not the package's and is left to the standard finders -- governing the
    whole tree once refused numpy's own .so modules in such a venv.  The
    pin-table MODULES outside these trees are governed by pin key
    (_pinned_module_files)."""
    memo = (bundle_root(), _pin_root())
    if memo not in _GOVERNED_ROOTS:
        roots = [package_root(), os.path.join(bundle_root(), "pins"),
                 os.path.join(bundle_root(), "scripts"), os.path.join(bundle_root(), "examples")]
        if memo[1]:
            roots.append(os.path.join(memo[1], "pins"))
        # BOTH spellings kept: the canonical form (realpath) AND the form as
        # registered (abspath) -- the UNION law of _governed is never less
        # strict than either (a symlink planted INSIDE a governed tree
        # pointing out is governed under its governed spelling; a governed
        # tree reached through a symlink is governed under its real one)
        both = []
        for x in roots:
            for f in (_canon(x), os.path.abspath(x)):
                if f not in both:
                    both.append(f)
        _GOVERNED_ROOTS[memo] = tuple(both)
    return list(_GOVERNED_ROOTS[memo])


_GOVERNED_ROOTS = {}
_GOVERNED_TOPLEVEL = {}


def _governed_toplevel_dirs():
    """The directories governed AS ONE DIRECTORY (their own top level, not
    their subtrees): the bundle root, in both spellings."""
    b = bundle_root()
    if b not in _GOVERNED_TOPLEVEL:
        both = []
        for f in (_canon(b), os.path.abspath(b)):
            if f not in both:
                both.append(f)
        _GOVERNED_TOPLEVEL[b] = tuple(both)
    return list(_GOVERNED_TOPLEVEL[b])


# the module file forms that carry NO source: a legacy sourceless .pyc, an
# extension module (.so / .pyd) -- under a governed directory the finder
# REFUSES them by name (the standard FileFinder once served plantmod.pyc from
# pins/phylo_k2p_engine/x0 and a flint.pyc from the bundle root past the pin
# layer, invisible to the tree identity); the package ships no such module
# under the import system (its one .so, the quintet hot loop, is loaded
# through ctypes by path and bound by the vendored PROVENANCE table)
def _sourceless_suffixes():
    import importlib.machinery as _m
    return tuple(_m.BYTECODE_SUFFIXES) + tuple(_m.EXTENSION_SUFFIXES)


_PINNED_MODULE_FILES = {}


def _pinned_module_files():
    """{canonical path (_canon): pin key} of every pin-table entry that is a .py --
    under the bundle root and, when a pin root is set, under the pin root
    -- wherever it lives (the package-code lane pins under phyloexact/lanes
    included): the files the finder governs BY KEY.  Memoised per (bundle
    root, pin root) pair; the table is the pin table itself, never a scan."""
    roots = (bundle_root(), _pin_root())
    if roots not in _PINNED_MODULE_FILES:
        table = {}
        for key, rel in PIN_RELPATH.items():
            if not rel.endswith(".py"):
                continue
            for root in roots:
                if root:
                    table[_canon(os.path.join(root, rel))] = key
        _PINNED_MODULE_FILES[roots] = table
    return _PINNED_MODULE_FILES[roots]


def _governed(path):
    """True for a path under a governed TREE (a directory or a file there),
    for the bundle root ITSELF and a file or directory DIRECTLY in it (its
    top level, never a deeper subtree), and for a FILE the pin table names
    (a module governed by key) -- the UNION law: governed when EITHER the
    path's canonical spelling (_canon: realpath) OR its spelling as given
    (abspath) qualifies (the roots kept in both spellings), never less
    strict than either."""
    forms = {_canon(path), os.path.abspath(path)}
    roots = _governed_roots()
    tops = _governed_toplevel_dirs()
    return (any(ap == r or ap.startswith(r + os.sep) for ap in forms for r in roots)
            or any(ap == t or os.path.dirname(ap) == t for ap in forms for t in tops)
            or bool(forms & set(_pinned_module_files())))


def _under_pins_tree(path):
    """True for a file under <bundle root>/pins or <pin root>/pins (either
    spelling, as _governed compares)."""
    forms = {_canon(path), os.path.abspath(path)}
    trees = [os.path.join(bundle_root(), "pins")] + ([os.path.join(_pin_root(), "pins")] if _pin_root() else [])
    trees = {t_ for t in trees for t_ in (_canon(t), os.path.abspath(t))}
    return any(ap.startswith(t + os.sep) for ap in forms for t in trees)


def _pin_key_of(path):
    """The pin key whose relpath the file is (under the bundle root or the
    pin root), else None -- compared on the canonical spelling (_canon)."""
    ap = _canon(path)
    roots = [bundle_root()] + ([_pin_root()] if _pin_root() else [])
    for key, rel in PIN_RELPATH.items():
        for root in roots:
            if ap == _canon(os.path.join(root, rel)):
                return key
    return None


def _under_vendored_quintet(path):
    """True iff ``path`` lies under the package's vendored quintet engine
    directory (phyloexact/quintet/_vendor), on the canonical spelling."""
    vd = _canon(os.path.join(package_root(), "quintet", "_vendor"))
    cp = _canon(path)
    return cp == vd or cp.startswith(vd + os.sep)


class _PinPathFinder(importlib.abc.MetaPathFinder):
    """Governs every module whose source file lies under the package
    directory (every phyloexact.* module: the WHOLE package under the
    bytecode law) or under the shipped pins tree (_governed_roots) however
    it is imported -- a package or module put on sys.path (the R3 estimator
    package, the spectral kit, the K2P engine's lemma machinery) or a
    submodule of one -- AND every module the pin table names wherever it
    lives (the package-code lane pins phyloexact.lanes.{gm, r0_general,
    adequacy, free_r2, jcr_r2}, governed by key: _pinned_module_files):
    the spec's loader is PinSourceLoader, so
    the module executes from its source bytes with no bytecode cache read
    or written and a pinned file is held to its authority as it is
    imported.  Installed once at the head of sys.meta_path (fork and spawn
    children inherit it through this module; lanes/__init__ imports this
    module first, so no lane module is imported before the finder governs
    it); inert for every other path."""

    def find_spec(self, fullname, path=None, target=None):
        if fullname == VENDORED_QUINTET_PACKAGE or fullname.startswith(VENDORED_QUINTET_PACKAGE + "."):
            # the vendored quintet engines (ml_rank, quintet_engine, qe_*) load
            # ONLY through phyloexact.quintet's own file loaders, which bind
            # every vendored file to its PROVENANCE sha and dlopen the compiled
            # library from a verified private copy; the import system's side
            # door to the same files (a namespace package, no __init__) would
            # hand out the RAW module whose _load_fastlib dlopens the vendored
            # .so by path with no hash -- refused by name
            raise ImportError(f"pin layer: {fullname!r} is not importable -- the vendored quintet engines load only through "
                              "phyloexact.quintet.engine() / a3() (PROVENANCE-bound, the compiled library from a verified "
                              "private copy); the namespace-package side door is refused by name", name=fullname)
        name = fullname.rpartition(".")[2]
        dirs = list(path) if path is not None else list(sys.path)
        pinned = _pinned_module_files()
        for d in dirs:
            if not isinstance(d, str):
                continue
            if d == "":
                # the '' entry (the interpreter's cwd: `python -c`, the REPL,
                # stdin) is the current directory, exactly as the standard
                # PathFinder reads it -- a bundle root reached that way is
                # governed too (a fake flint.pyc at the bundle root once ran
                # through the '' entry)
                try:
                    d = os.getcwd()
                except OSError:
                    continue
            pkg_init = os.path.join(d, name, "__init__.py")
            mod_py = os.path.join(d, name + ".py")
            # a directory under a governed tree, or a candidate FILE the pin
            # table names (a lane module governed by key, wherever it lives)
            # -- every comparison on the CANONICAL spelling (_canon: the cwd
            # the '' entry reads is a resolved path, the roots may have been
            # registered through a symlink)
            if not (_governed(d) or _canon(mod_py) in pinned or _canon(pkg_init) in pinned):
                continue
            for cand_ in (pkg_init, mod_py):
                if os.path.isfile(cand_) and _under_pins_tree(cand_) and _pin_key_of(cand_) is None:
                    # a source under a PINS tree with no sha authority of its own:
                    # refused by name (pin it or do not ship it) -- the finder
                    # never executes bytes under pins/ it cannot hold to a pin
                    raise PinIntegrityError(
                        f"pin layer: the module {fullname!r} resolves to {cand_}, a source under the pins tree that the pin "
                        "table does not name (no sha authority): refused by name -- every importable .py under pins/ is a "
                        "single-file pin")
            for cand_ in (pkg_init, mod_py):
                if os.path.isfile(cand_) and _under_vendored_quintet(cand_):
                    # the vendored quintet engines' files reached under ANY module name (a caller's sys.path entry
                    # pointing into phyloexact/quintet/_vendor and a bare `import ml_rank`): the same side door as
                    # the namespace package above -- the raw module would dlopen the vendored .so by path with no
                    # hash -- refused by name; they load only through phyloexact.quintet.engine() / a3()
                    raise ImportError(f"pin layer: {fullname!r} resolves to {cand_}, a vendored quintet engine file -- importable "
                                      "only through phyloexact.quintet.engine() / a3() (PROVENANCE-bound, the compiled library from "
                                      "a verified private copy); the bare-name side door is refused by name", name=fullname)
            if os.path.isfile(pkg_init):
                loader = PinSourceLoader(fullname, pkg_init, _pin_key_of(pkg_init), is_pkg=True)
                spec = importlib.util.spec_from_loader(fullname, loader, origin=pkg_init, is_package=True)
                spec.submodule_search_locations = [os.path.join(d, name)]
                spec.has_location = True
                spec.cached = None
                return spec
            if os.path.isfile(mod_py):
                loader = PinSourceLoader(fullname, mod_py, _pin_key_of(mod_py))
                spec = importlib.util.spec_from_loader(fullname, loader, origin=mod_py)
                spec.has_location = True
                spec.cached = None
                return spec
            if _governed(d):
                # no source for the name under a governed directory: a
                # SOURCELESS module there -- a legacy .pyc or an extension
                # module as a FILE (d/name.<pyc|so>) or as a PACKAGE
                # (d/name/__init__.<pyc|so> with no __init__.py) -- is refused
                # by name, never left to the standard FileFinder (which serves
                # it from bytecode the pin layer never hashed: a plantmod.pyc
                # under the K2P engine's x0 directory, a flint/__init__.pyc at
                # the bundle root once ran that way)
                for suf in _sourceless_suffixes():
                    for cand, form in ((os.path.join(d, name + suf), "file"),
                                       (os.path.join(d, name, "__init__" + suf), "package")):
                        if os.path.isfile(cand):
                            raise PinIntegrityError(
                                f"pin layer: the module {fullname!r} resolves under the governed directory {d} to a "
                                f"SOURCELESS {form} {os.path.relpath(cand, d)} (no {name}.py / {name}/__init__.py "
                                f"beside it): the pin layer executes source bytes only and refuses a legacy bytecode "
                                f"or extension module there by name")
        return None


def _install_finder():
    if not any(isinstance(f, _PinPathFinder) for f in sys.meta_path):
        sys.meta_path.insert(0, _PinPathFinder())


# the interpreter's STARTUP HOOK modules: site.py imports them from sys.path
# before any package code runs -- a sourceless sitecustomize.pyc planted at the
# bundle root (the directory a PYTHONPATH= install puts on sys.path) executed
# at interpreter start, before this finder existed, and patched the verifier
# while every later check passed
_STARTUP_HOOK_MODULES = ("sitecustomize", "usercustomize")


def _startup_hook_files_on_path():
    """[(sys.path entry, file)] of every startup-hook module FILE that a
    governed root ON sys.path holds -- decided on the FILESYSTEM, never on
    interpreter state the hook itself could rewrite: <root>/<hook>.py, any
    importlib.machinery bytecode / extension suffix, or a package directory
    <root>/<hook>/ (the '' entry read as the cwd)."""
    import importlib.machinery as _m
    sufs = [".py"] + list(_m.BYTECODE_SUFFIXES) + list(_m.EXTENSION_SUFFIXES)
    found = []
    seen = set()
    for entry in list(sys.path):
        if not isinstance(entry, str):
            continue
        d = entry
        if d == "":
            try:
                d = os.getcwd()
            except OSError:
                continue
        try:
            if not os.path.isdir(d) or not _governed(d):
                continue
        except Exception:
            continue
        cd = _canon(d)
        if cd in seen:
            continue
        seen.add(cd)
        for name in _STARTUP_HOOK_MODULES:
            for suf in sufs:
                f = os.path.join(d, name + suf)
                if os.path.isfile(f):
                    found.append((entry, f))
            pkg = os.path.join(d, name)
            if os.path.isdir(pkg):
                found.append((entry, pkg + os.sep))
    return found


def _toplevel_violations():
    """[(entry, why)] of the bundle root's OWN TOP LEVEL entries the law
    refuses, read off the FILESYSTEM: any bytecode / extension-suffix FILE
    there (a sourceless module importable from the root by every finder,
    before this one exists), and any module or directory there whose name
    SHADOWS a standard-library module (sys.stdlib_module_names: a planted
    tempfile.pyc or encodings/ at the root of a PYTHONPATH= install is
    imported IN PLACE OF the standard library at interpreter start -- the
    encodings package by Py_Initialize itself -- before any package code
    runs).  The package ships no such entry; its own top level is markdown,
    pyproject.toml and the phyloexact / pins / scripts / examples trees."""
    root = bundle_root()
    if not os.path.isdir(os.path.join(root, "pins")):
        return []                                 # not a bundle layout (no pins tree beside the package): nothing to scan
    sufs = _sourceless_suffixes()
    std = set(getattr(sys, "stdlib_module_names", ()))
    bad = []
    try:
        entries = sorted(os.listdir(root))
    except OSError:
        return []
    for entry in entries:
        p = os.path.join(root, entry)
        stem = entry.split(".", 1)[0]
        if os.path.isfile(p) or os.path.islink(p):
            if entry.endswith(sufs):
                bad.append((entry, "a sourceless module file (bytecode / extension) at the bundle root: importable from "
                                   "the root ahead of the pin layer"))
            elif entry.endswith(".py") and stem in std:
                bad.append((entry, f"a module at the bundle root shadowing the standard-library module {stem!r}"))
        elif os.path.isdir(p) and entry in std:
            bad.append((entry, f"a directory at the bundle root shadowing the standard-library module {entry!r} (imported "
                               "in place of it at interpreter start when the root is on sys.path)"))
    return bad


def _refuse_toplevel_violations():
    """Raise PinIntegrityError BY NAME on the first _toplevel_violations()
    entry: the in-process arm (the package refuses to run beside a planted
    top-level module; it cannot un-run one the interpreter already imported
    -- the witness of record is the delivered files' tree sha hashed
    OUTSIDE the interpreter, which such a file changes)."""
    bad = _toplevel_violations()
    if bad:
        entry, why = bad[0]
        raise PinIntegrityError(
            f"pin layer: {entry!r} at the bundle root {bundle_root()} is {why}; the package ships no such entry -- "
            f"remove it and start a fresh interpreter; refusing to run beside it ({len(bad)} such entr"
            f"{'y' if len(bad) == 1 else 'ies'} found)")


def _refuse_governed_startup_hooks():
    """Raise PinIntegrityError BY NAME when a startup hook module
    (sitecustomize / usercustomize) lies under a governed root -- decided on
    the FILESYSTEM first (a hook file or package under any governed root that
    is a sys.path entry: the hook cannot hide from a directory listing the
    package itself performs... short of patching os, which is why the
    witness of record against a planted hook is the tree of the delivered
    files hashed OUTSIDE the interpreter), and on sys.modules second (a hook
    loaded from under a governed root by any other route).  The package
    cannot un-run a hook, so it refuses to run beside one.  A hook installed
    elsewhere (the interpreter's own site directories) is not the package's
    concern."""
    on_disk = _startup_hook_files_on_path()
    if on_disk:
        entry, f = on_disk[0]
        raise PinIntegrityError(
            f"pin layer: a startup hook module file {f} lies under a governed directory that is a sys.path entry "
            f"({entry!r}): the interpreter runs sitecustomize / usercustomize from there at start, before the package "
            f"is imported and outside every identity check (whatever sys.modules says now -- a hook can erase its own "
            f"traces); the package ships no such file -- remove it and start a fresh interpreter; refusing to run "
            f"beside a startup hook planted in the governed tree ({len(on_disk)} such file(s) found)")
    for name in _STARTUP_HOOK_MODULES:
        mod = sys.modules.get(name)
        if mod is None:
            continue
        spec = getattr(mod, "__spec__", None)
        origin = getattr(mod, "__file__", None) or (getattr(spec, "origin", None) if spec else None)
        if not origin or not isinstance(origin, str):
            continue
        try:
            governed = _governed(origin)
        except Exception:
            governed = False
        if governed:
            raise PinIntegrityError(
                f"pin layer: the interpreter's startup hook module {name!r} was loaded from {origin}, under a directory "
                f"the pin layer governs (the bundle root, the package, the pins tree or the pin root): it ran before "
                f"the package was imported and outside every identity check -- remove it (the package ships no "
                f"{name}) and start a fresh interpreter; refusing to run beside a startup hook planted in the governed tree")


class BundleLayoutError(ImportError):
    """The package directory has no source tree around it (no pinned bundle
    beside it): a non-editable install or a package directory copied alone."""


def _refuse_without_bundle():
    """phyloexact runs from its SOURCE TREE: the pinned bundle (pins/) lives
    beside the package directory under one bundle root and is bound by
    content.  A package directory installed ALONE into site-packages (a
    non-editable build) or copied alone has no bundle beside it -- refused
    HERE by name, at import, before the finder would govern a directory that
    is not the bundle's (site-packages, with other projects' extension
    modules in it) and before a front door would die on a missing pinned
    file.  The pin-root layer stages ALTERNATIVE copies of pinned files; it
    never relocates the bundle, so it does not lift this refusal."""
    b = bundle_root()
    pins_dir = os.path.join(b, "pins")
    probe = os.path.join(b, PIN_RELPATH["r3_pkg"])
    if os.path.isdir(pins_dir) and os.path.isdir(probe):
        return
    raise BundleLayoutError(
        f"phyloexact runs from its source tree, and none surrounds this copy: the pinned bundle "
        f"{pins_dir} ({'absent' if not os.path.isdir(pins_dir) else 'present but without ' + PIN_RELPATH['r3_pkg']}) "
        f"is not beside the package directory {package_root()}.  A non-editable install (pip install <dir>, a "
        f"wheel) or a package directory copied alone cannot carry the bundle.  Use the tree itself: "
        f"`pip install -e <tree>` (editable) or put <tree> on PYTHONPATH / sys.path (the unpacked tarball, "
        f"anywhere) -- README.md, 'Install'.")


_refuse_without_bundle()
_install_finder()
_refuse_governed_startup_hooks()
_refuse_toplevel_violations()


def pin_loaded(mod, under=None):
    """Hold a module to the bytecode law: executed by PinSourceLoader with
    no bytecode cache (__cached__ None) from a file under ``under`` (a
    governed directory; the pins tree, or a pin-table module file
    governed by key, when None).  Raises PinIntegrityError
    naming the module otherwise -- a same-named module found earlier on
    sys.path, one imported before the pin layer governed it, or one the
    standard source loader executed from a cache."""
    f = getattr(mod, "__file__", None)
    loader = getattr(mod, "__loader__", None)
    okf = bool(f) and (_governed(f) if under is None
                       else _canon(f).startswith(_canon(under) + os.sep))
    if not (isinstance(loader, PinSourceLoader) and getattr(mod, "__cached__", "unset") is None and okf):
        raise PinIntegrityError(
            f"pin layer: module {getattr(mod, '__name__', mod)!r} was not executed by the pin layer's source "
            f"loader from the pinned tree (loader {type(loader).__name__}, __cached__ "
            f"{getattr(mod, '__cached__', None)!r}, file {f}); refusing a module whose executed bytes the "
            f"pin layer did not serve")
    return mod


def import_pinned(fullname, dir_key):
    """Import ``fullname`` -- a package that lives on the pinned directory
    ``dir_key`` (its top-level name a child of that directory), or a
    submodule of one -- THROUGH the pin layer: the directory is put on
    sys.path (once), the import runs with bytecode caching off under the
    finder, and the module returned -- and every already-imported module of
    its package -- is held to the bytecode law (pin_loaded: executed by
    PinSourceLoader from under a governed pins tree, no bytecode cache): an
    import the finder did not govern refuses by name, never a raw sys.path
    import."""
    pkg = pin_dir(dir_key)
    top = fullname.partition(".")[0]
    prior_top = sys.modules.get(top)
    if prior_top is not None:
        where = getattr(prior_top, "__file__", None) or ""
        # the pinned package is imported ONCE per process, from the bundle's
        # pins tree or a pin root's (a root set later re-resolves files, never
        # re-executes code): a module of the name that the pin layer's loader
        # executed from under a governed pins tree is the pinned package
        ours = bool(where) and (_canon(where).startswith(_canon(pkg) + os.sep) or _under_pins_tree(where)
                                or isinstance(getattr(prior_top, "__loader__", None), PinSourceLoader))
        if not ours:
            # a FOREIGN module of the pinned package's top-level name is already
            # imported in this interpreter (a user's own `certified_evidence`):
            # the pinned package cannot be loaded beside it under that name --
            # said BY NAME, never a raw attribute error from inside a lane and
            # never the user's module handed to the lane
            raise BundleLayoutError(
                f"pin layer: a module named {top!r} is already imported in this interpreter from "
                f"{where or '<no file>'!s}, which is not the pinned {top!r} package under {pkg}; the pinned estimator "
                f"package is imported under its documented top-level name {top!r} and cannot share it -- unload or rename "
                f"the other module (del sys.modules[{top!r}]) before calling this lane")
    if pkg not in sys.path:
        sys.path.insert(0, pkg)
    with bytecode_off():
        mod = importlib.import_module(fullname)
    # a package is imported ONCE per process: the modules are held to have
    # been executed by the pin layer's loader from the governed pins tree
    # (the bundle's, or a pin root's when one was set at the import) -- a pin
    # root set later re-resolves FILES (pin_path, pin_sha256) but never
    # re-executes code, exactly as before the finder
    top = fullname.partition(".")[0]
    for name, m in list(sys.modules.items()):
        if m is not None and (name == top or name.startswith(top + ".")):
            pin_loaded(m)
    return mod


_ABSENT = object()


def load_pinned(key, modname=None, private_imports=()):
    """Import a pinned single-file module under a phyloexact-unique name,
    executed from the hashed SOURCE bytes: the file is resolved through the
    pin layer, its bytes read ONCE, held to the recorded authority and
    compiled and executed as read (PinSourceLoader) -- never a cached .pyc
    (the standard source loader's mtime/size-matched cache lookup is not
    used), and while the module body runs bytecode caching is off for every
    load it performs itself, so the enclosure engines' chained
    spec_from_file_location loads compile from source too.  A module it
    imports from under the pins tree is governed by the finder.

    ``private_imports``: GENERIC top-level names the pinned module imports
    for its own machinery (the exact JC69 / K2P engine's ``import common``
    of its x0 lemma module).  Such a name is never left in the interpreter's
    namespace: the caller's module of that name (if any) is set aside while
    the pinned module executes -- so the engine binds ITS module, imported
    through the finder from the pinned bytes, never a user's -- then the
    engine's module is re-registered under its private pin name
    (private_module_name) and the caller's entry restored (or the name left
    unbound); the sys.path entries the module inserted under the pins tree
    are withdrawn again, so a later ``import common`` in the session finds
    the user's own module.  The engine keeps its reference: nothing of its
    behaviour changes."""
    modname = modname or f"phyloexact_pin_{key}"
    if modname in _MODULES:
        return _MODULES[modname]
    path = resolve_pin(key)
    loader = PinSourceLoader(modname, path, key)
    spec = importlib.util.spec_from_loader(modname, loader, origin=path)
    spec.cached = None
    mod = importlib.util.module_from_spec(spec)
    stashed = {name: sys.modules.pop(name, _ABSENT) for name in private_imports}
    path_before = list(sys.path)
    sys.modules[modname] = mod
    try:
        try:
            loader.exec_module(mod)
        except BaseException:
            sys.modules.pop(modname, None)
            raise
    finally:
        for name, prev in stashed.items():
            got = sys.modules.get(name, _ABSENT)
            if got is not _ABSENT and got is not prev:
                # the module the pinned engine imported for itself: private
                sys.modules[private_module_name(got, name)] = got
                sys.modules.pop(name, None)
            if prev is not _ABSENT:
                sys.modules[name] = prev
        if private_imports:
            # withdraw the pins-tree directories the module put on sys.path
            # for those imports (its `sys.path.insert(0, x0)`): the engine
            # holds its modules; the session's import path is the caller's
            added = [d for d in sys.path if d not in path_before]
            for d in added:
                if isinstance(d, str) and _under_pins_tree(os.path.join(d, "x")):
                    try:
                        sys.path.remove(d)
                    except ValueError:
                        pass
    _MODULES[modname] = mod
    return mod


def private_module_name(module, name=None):
    """The private sys.modules name of a module a pinned engine imported for
    itself under a generic name: 'phyloexact_pin_<its own pin key>' when the
    file is a pin of its own (x0/common.py is r1_engine_x0_common), else
    'phyloexact_pin_private_<name>'."""
    key = None
    try:
        key = _pin_key_of(getattr(module, "__file__", None) or "")
    except Exception:
        key = None
    return f"phyloexact_pin_{key}" if key else f"phyloexact_pin_private_{name or getattr(module, '__name__', 'module')}"


def pin_sha256(key):
    """Content hash of the RESOLVED pinned file, computed from the bytes on
    disk on EVERY call and held to the recorded authority whenever one
    exists (verify_pin_bytes): never a per-process cache -- a pinned
    module edited in place after an earlier verification in the same
    process was once served as 'equal to its pin' from a memo.  A
    package-code module pin's LIVE module is held to the pin layer's
    loader too (hold_live_module): the sha of the disk bytes is reported
    only for a module that executed from them."""
    import hashlib
    _p, data = read_pin_bytes(key)
    hold_live_module(key, _p)
    return hashlib.sha256(data).hexdigest()


def engine_id(key):
    """Auditable engine identifier: the pin KEY (the PIN_RELPATH /
    PIN_SHA256 entry the engine resolves through), its resolved path and
    its content hash -- a verifier binds a certificate to the pinned engine
    by the key and the sha, never by the producer's absolute path."""
    return {"pin": key, "path": pin_path(key), "sha256": pin_sha256(key)}


# ---- the ONE definition of 'the tree of the delivered files' ----
# names git never tracks in this package (its .gitignore and the repository's:
# run by-products the battery writes into the caller's cwd, the bytecode and
# tool cache DIRECTORIES).  No file SUFFIX is excluded: an honest interpreter
# writes bytecode only inside __pycache__ (excluded by name; the pin layer's
# own caches live under its private prefix outside the tree), so a stray
# sourceless .pyc / .pyo / .so planted anywhere under a governed root -- a
# sitecustomize.pyc at the bundle root once ran at interpreter start with the
# tree identity pristine because '.pyc' was excluded here -- CHANGES the tree
# sha and the tree-identity rows name it.
_TREE_EXCLUDE_NAMES = frozenset({"__pycache__", ".git", ".pytest_cache", ".cache", ".DS_Store",
                                 "VALIDATION_REPORT.json", "PAPER_PARITY_RESULTS.json", "selftest_results.json"})
# an editable install's metadata directory (<name>.egg-info, written by
# setuptools into the source directory while it builds; the in-tree build
# backend removes it again) is a by-product, never part of the tree identity
_TREE_EXCLUDE_SUFFIXES = (".egg-info",)
# a virtual environment created INSIDE the unpacked directory (python -m venv
# .venv: a supported layout for the import finder) is an installation
# by-product, never a delivered file: a directory that carries pyvenv.cfg is
# excluded from the tree identity and from every copy of 'the delivered files'
VENV_MARKER = "pyvenv.cfg"


def tree_excluded(dirpath, name):
    """The ONE predicate of 'not part of the delivered files' for an entry
    ``name`` of directory ``dirpath``: a by-product / cache name
    (_TREE_EXCLUDE_NAMES), an editable install's metadata directory
    (_TREE_EXCLUDE_SUFFIXES), or a virtual environment (a directory carrying
    VENV_MARKER).  package_tree_sha, the battery's staged copies and the
    install-route legs all read it."""
    if name in _TREE_EXCLUDE_NAMES or name.endswith(_TREE_EXCLUDE_SUFFIXES):
        return True
    full = os.path.join(dirpath, name)
    return os.path.isdir(full) and not os.path.islink(full) and os.path.isfile(os.path.join(full, VENV_MARKER))


def tree_copy_ignore(dirpath, names):
    """shutil.copytree ignore= callable: the entries tree_excluded names."""
    return {n for n in names if tree_excluded(dirpath, n)}


def _git_blob_sha1(data):
    import hashlib
    h = hashlib.sha1()
    h.update(b"blob %d\0" % len(data))
    h.update(data)
    return h.hexdigest()


def _git_tree_sha1(dirpath):
    """(sha1 hex, entry count) of the git TREE object of a directory computed
    from the files as git hashes them; None for a directory with no
    tracked-shape file (git records no empty tree)."""
    import hashlib
    entries = []
    for name in os.listdir(dirpath):
        if tree_excluded(dirpath, name):
            continue
        full = os.path.join(dirpath, name)
        if os.path.islink(full):
            target = os.readlink(full).encode("utf-8")
            entries.append((name, b"120000", _git_blob_sha1(target), False))
        elif os.path.isdir(full):
            sub = _git_tree_sha1(full)
            if sub is not None:
                entries.append((name, b"40000", sub, True))
        elif os.path.isfile(full):
            mode = b"100755" if os.stat(full).st_mode & 0o111 else b"100644"
            with open(full, "rb") as f:
                entries.append((name, mode, _git_blob_sha1(f.read()), False))
    if not entries:
        return None
    # git orders entries by name with a directory's name compared as name + '/'
    entries.sort(key=lambda e: (e[0] + "/") if e[3] else e[0])
    body = b"".join(mode + b" " + name.encode("utf-8") + b"\0" + bytes.fromhex(sha) for name, mode, sha, _d in entries)
    h = hashlib.sha1()
    h.update(b"tree %d\0" % len(body))
    h.update(body)
    return h.hexdigest()


def package_tree_sha(root=None):
    """The git tree sha1 of the shipped package recomputed from the DELIVERED
    FILES alone (blob and tree objects hashed as git hashes them, the run
    by-products and caches of _TREE_EXCLUDE_NAMES / _TREE_EXCLUDE_SUFFIXES
    left out): the ONE definition of 'the tree of the delivered files'.
    Nothing that executes lies outside it: under the finder every
    phyloexact.* module and every pinned module is compiled from its source
    bytes, so __pycache__ (a .pyc, a numba .nbi / .nbc) is never part of the
    tree and can never be part of the identity -- the identity of the
    delivered code is the source bytes actually compiled.
    On a clean checkout it equals `git rev-parse HEAD:<package relpath>`
    (gate V36 holds the two equal when a repository is present and the
    package is clean); without a repository it is the value a tarball user
    quotes for the delivered package (`python3 -m phyloexact.validate
    --tree-sha`).  Nothing shipped can name this value for the tree that
    contains it, so no record carries it: a record's package_git_tree names
    the tree of the head the record's producer ran from, and gate V36 holds
    that head to resolve with that tree in the delivered history."""
    return _git_tree_sha1(os.path.abspath(root or bundle_root()))


def scratch_dir():
    """Writable working dir for lane by-products (R2 checkpoints, temp
    cases).  NEVER inside a source lane.  Per USER (the uid in the name,
    mode 0700): a fixed shared name once made a second user's lane writes
    fail on a host where another user owned it; $PHYLOEXACT_WORK_DIR
    overrides it (a battery that wants its own)."""
    d = os.environ.get("PHYLOEXACT_WORK_DIR")
    if not d:
        uid = os.getuid() if hasattr(os, "getuid") else os.getpid()
        d = os.path.join(tempfile.gettempdir(), f"phyloexact-work-{uid}")
    os.makedirs(d, mode=0o700, exist_ok=True)
    return d
