# Blade — BootLoops patches: Wolfram-free compiled toolchain and CLI drivers

Blade is a block-triangular-form IBP reduction package by Xin Guan, Xiao Liu,
Yan-Qing Ma and Wen-Hao Wu, Comput. Phys. Commun. 310 (2025) 109538
[arXiv:2405.14621], implementing the search strategy of X. Liu and Y.-Q. Ma
[arXiv:1801.10523] and X. Guan, X. Liu and Y.-Q. Ma [arXiv:1912.09294]. Upstream
lives at [gitee.com/multiloop-pku/blade](https://gitee.com/multiloop-pku/blade) under
the MIT license — the upstream `LICENSE.md` ships intact in this repository, and
`THIRD_PARTY.md` (also upstream, intact) carries the notices for the SymEngine CMake
macros and for Tiziano Peraro's FiniteFlow (T. Peraro, JHEP 07 (2019) 031
[arXiv:1905.08019]; JHEP 12 (2016) 030 [arXiv:1608.01902];
<https://github.com/peraro/finiteflow>, MIT), the library that Blade's
`src/fflow_interface` builds on and that every executable added here links against.
The bundled CalcLoop add-on is by Yan-Qing Ma (MIT, <https://gitlab.com/yqma/CalcLoop>).
We thank the Blade and FiniteFlow authors; nothing below changes their algorithms.

This repository is upstream commit `c0a06cb` ("Propagate MaxDegree to recmod") plus
our four patches. Upstream drives FiniteFlow through
Mathematica's MathLink; these patches let the compiled reduction toolchain build and
run on a machine with no Wolfram installation at all.

## What changed vs upstream, and why

**1. No-Wolfram build.** Upstream's CMake requires `fflowmlink.so` at configure
time (`find_path`) — a MathLink artifact that only exists where Mathematica is
installed — even though the path is only used to emit the `install.m` convenience
file. The build now accepts the configured directory as given and points at a local
FiniteFlow checkout. The `FiniteFlow.m` lookup — likewise only used for
`install.m` — is no longer `REQUIRED`: when the file is absent the configure
proceeds and `install.m` simply omits the `$BLFiniteFlowPath` line (only the
optional Mathematica layer reads it). (`CMakeLists.txt`, `install.in.txt`.)

**2. fflowC extension wrappers + `fflowcli` + `dumppoints`.** The Wolfram-free
driver surface:

- `src/fflow_interface/fflowC.cc` / `include/fflow_interface/fflowC.hh` — line-by-line
  transcriptions of the MathLink wrappers in FiniteFlow's `fflowmlink.cc` (line
  numbers cited per function against FiniteFlow commit `278344c`,
  [github.com/peraro/finiteflow](https://github.com/peraro/finiteflow)), with the
  `MLGet*`/`MLPut*` traffic replaced by plain C arguments and return values. The
  installers pin the later FiniteFlow commit `b951bf7`; line numbers in
  `fflowmlink.cc` differ there, but the transcribed functions are unchanged in
  substance. The
  underlying fflow `Session` calls are unchanged. Deliberate failure-contract change
  vs the upstream wrappers (which print "failed" and/or `exit(0)`): every wrapper
  returns a nonzero status (or negative count) on failure and never exits or prints
  on the success path — callers must check.
- `src/fflow_interface/fflowcli.cc` — a command-line interface over those wrappers,
  so a non-Wolfram driver process can build, feed, and drain FiniteFlow graphs.
- `src/fflow_interface/dumppoints.cc` — dumps fflow sample points from a degrees
  file, replacing the `FFNewDummyGraph`/`FFLoadDegrees`/`FFDumpSamplePoints`
  Wolfram-side call in `BLSolve/SolveSemiBL.wl` (`BLDumpSamplePoints`). Verified
  against the Wolfram-side `BLDumpSamplePoints` output.
- Both new executables are wired into the CMake build and install alongside
  `recmod` and `dynamicrr`.

**3. `fflowcli_stream` — streaming/resumable `evalmany` plus subgraph build
modes.** A sibling binary compiled from its own translation units
(`src/fflow_interface/fflowcli_stream.cc` + `fflowC_stream.cc`; the latter
`#include`s `fflowC.cc` verbatim, so the shared wrappers stay in exact parity).
No stock target changes and `fflowcli` remains the default driver. Only
`evalmany` differs; its output bytes on the success path are identical to stock
(verified by an 8-case byte-identity battery: plain/`--take`/non-homogeneous
runs, resume from a truncated partial, and both subgraph modes, each compared
against stock `fflowcli` output):

- Streaming write: fixed-size result rows are written per evaluation chunk
  (`--chunk N`, default 2×nthreads) with timestamped progress lines, so a
  killed or failed run leaves a valid partial file. `--resume` validates the
  partial (header + last-complete-row cross-check against the points file),
  truncates a torn tail, and continues.
- `--subgraph`: after the full build + learn, the solver is restricted to the
  transitive support of the union of the points-file needed-output flag bits
  (composed through `--take`) via `reset_needed` → re-learn →
  `mark_and_sweep_eqs` → `delete_unneeded_eqs`; per-thread evaluation residency
  then scales with the support rather than the full system. Needed outputs are
  remapped from the restricted indexing so the file bytes match stock.
  `--dump-sysinfo F` persists the restricted solver info plus a full-layout
  sidecar (`F.fullmap`).
- `--load-sysinfo F`: rebuild parsing only the recorded support (FiniteFlow's
  `json.cc` has_info path), so the build phase never materializes the full
  system. Requires the same `--homog` flag the info was dumped under. The
  has_info path is unused upstream and mis-sizes the solver's verification
  arrays when entered directly (solver init is skipped); the wrapper
  pre-initializes the solver from the JSON header before `load_info` instead of
  patching libfflow.
- The extension wrappers behind these modes
  (`fflowml_solver_{stats,needed_vars,reset_needed,mark_and_sweep,delete_unneeded,dump_info}_st`,
  `fflowml_alg_json_sparse_system_with_info_st`) live in `fflowC_stream.cc`,
  transcribed from `fflowmlink.cc` like the section-2 wrappers and under the
  same failure contract. A silent `mark_and_sweep_eqs` no-op (possible when the
  elimination-dependency record is empty, since `reset_needed` clears it and
  only a re-learn refills it) is reported as a failure instead of passing
  through.

**4. `auto_install` for unattended builds.** Upstream's installer is interactive (it
prompts for a sudo password) and is designed to clone upstream Blade into a fresh
directory. For unattended container builds, this fork's `auto_install` builds the
local tree, runs non-interactively (as root or with passwordless sudo; otherwise
it prints the command to re-run, `sudo ./auto_install`, and exits nonzero),
installs wget/bzip2, and exits non-zero if any step fails. (The macOS variant,
`auto_install_macos`, was contributed upstream by Xiang Li; our change to it only
pins the FiniteFlow download to a fixed commit.)

The Mathematica package layer (`Blade.wl`, `BL*/`) ships unmodified from upstream:
the port removes the Wolfram dependency from the compiled toolchain, not from the
optional notebook interface.

## Status

- Upstream pin: `c0a06cb`.
- Build dependencies: FiniteFlow, FLINT, GMP, MPFR (see `install.in.txt` and
  `auto_install`); `install.in.txt` carries placeholders (`/path/to/finiteflow`
  for the FiniteFlow checkout, `/path/to/gmp-mpfr-flint/prefix` for the
  dependency prefix) for the site-local paths.
- This repository is the reference copy of the port (the engine). A separate
  Python driver layer lives in `tools/blade` of the main BootLoops repository
  (listed in its toolkit roster, `toolkit/ours/README.md`), not here.
- The generated file `cmake/cmake_uninstall.cmake` that upstream commits (a
  `configure_file` output carrying an absolute build path) is not shipped here;
  the build regenerates it from `cmake/cmake_uninstall.cmake.in`.
- `sample_install.md` (upstream's walkthrough): the FLINT download URL is
  corrected; a `.gitignore` covers the in-tree build products.
- These patches are MIT-licensed; upstream is welcome to adopt any of them.
- This repository is a single snapshot: upstream `c0a06cb` with the patches
  applied. Upstream's own history lives at gitee.com/multiloop-pku/blade.

## Third-party files in `cmake/`

Blade's `cmake/` directory holds helper files that the Blade authors took from other
projects. Their `THIRD_PARTY.md` lists one of them (`cmake/LibFindMacros.cmake`, with
the SymEngine notice); the other four name their source in their first comment line
but are not listed there. All six files under `cmake/` are the Blade authors' own
vendoring: each is byte-identical to the file in their repository at the base commit
`c0a06cb` and at their current `main` (gitee.com/multiloop-pku/blade, compared
2026-10-01), and none of our patches touches them. Because we leave the Blade authors'
`THIRD_PARTY.md` as they wrote it, this section records the origin, license and
copyright holder of each file.

**From SymEngine** (the SymEngine Development Team,
<https://github.com/symengine/symengine>, directory `cmake/`; MIT License, Copyright
(c) 2013-2017 SymEngine Development Team; the notice is reproduced in
`THIRD_PARTY.md`). Compared against SymEngine's release tags and its `main` branch at
commit `84066f3`:

- `cmake/FindFLINT.cmake` — SymEngine's file as it stood from v0.1.0 (commit
  `5341651`) through v0.11.0, plus the first-line comment "Taken from symengine".
  SymEngine's current file adds a FLINT version check.
- `cmake/FindGMP.cmake` — SymEngine's v0.1.0 file (commit `5341651`) with the lines
  that look up the C++ binding `gmpxx` removed by the Blade authors (the file says
  "modified by X.G").
- `cmake/FindMPFR.cmake` — SymEngine's file, unchanged from v0.1.0 through `main`,
  plus the first-line comment (the comment says "modified by X.G", but the body is
  identical to SymEngine's).
- `cmake/LibFindMacros.cmake` — SymEngine's file as it stood from v0.2.0 (commit
  `8235c0c`) through v0.7.0, plus the first-line comment; listed in
  `THIRD_PARTY.md`. SymEngine's current file lets its two functions take extra
  search paths.

`cmake/FindFFLOW.cmake` was written by the Blade authors on the same pattern and is
covered by Blade's `LICENSE.md`.

**From the CMake community wiki** (Kitware):

- `cmake/cmake_uninstall.cmake.in` — the uninstall-target recipe at
  <https://gitlab.kitware.com/cmake/community/-/wikis/doc/cmake/recipe/AddUninstallTarget>
  (the file's own first line gives this address; the same snippet appears in the
  wiki's FAQ under "Can I do 'make uninstall' with CMake?"). Blade's copy is the
  recipe's earlier form (uppercase commands, `EXEC_PROGRAM`,
  `@CMAKE_CURRENT_BINARY_DIR@`), as the page read on the former cmake.org wiki in
  2016; the page today uses `execute_process` and `@CMAKE_BINARY_DIR@` and also
  removes symbolic links. The recipe credits the CMake mailing-list archives and names
  no individual author. The wiki's FAQ ("What is its license?") states that the
  snippets on the wiki are provided under the same license as CMake, the BSD 3-Clause
  License, Copyright 2000-2026 Kitware, Inc. and Contributors
  (<https://gitlab.kitware.com/cmake/cmake/-/raw/master/LICENSE.rst>); the former
  cmake.org wiki, where the recipe was first published, labeled its content Creative
  Commons Attribution 2.5. The BSD 3-Clause notice:

```
Copyright 2000-2026 Kitware, Inc. and Contributors

Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions
are met:

* Redistributions of source code must retain the above copyright
  notice, this list of conditions and the following disclaimer.

* Redistributions in binary form must reproduce the above copyright
  notice, this list of conditions and the following disclaimer in the
  documentation and/or other materials provided with the distribution.

* Neither the name of Kitware, Inc. nor the names of Contributors
  may be used to endorse or promote products derived from this
  software without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

## License

Blade is Copyright (c) 2022 Xin Guan, Xiao Liu, Yan-Qing Ma and Wen-Hao Wu and is
distributed under the MIT License; the upstream `LICENSE.md` ships intact in this
repository, as does upstream's `THIRD_PARTY.md` with the notices for the SymEngine
CMake macro (Copyright (c) 2013-2017 SymEngine Development Team, MIT) and for the
FiniteFlow-derived code in `src/fflow_interface` (Copyright (c) 2019 Tiziano
Peraro, MIT). The other third-party files under `cmake/` (three more SymEngine
Find modules and the Kitware uninstall recipe), which `THIRD_PARTY.md` does not
list, are recorded in the section "Third-party files in `cmake/`" above. CalcLoop
under `BLAddOns/BladeIBP/CalcLoop/` is Copyright (C) 2022
Yan-Qing Ma, MIT, with its own `LICENSE.md`. The four patches described above and
the new source files `src/fflow_interface/fflowcli.cc`, `fflowcli_stream.cc`,
`fflowC_stream.cc` and `dumppoints.cc` are Copyright (c) 2026 Anthropic, PBC
and are released under the same MIT License; they were created by Matthew D. Schwartz,
with the code written by Claude (Anthropic) under his supervision; the same holds
for the marked "fflowC extension wrappers" section appended to
`src/fflow_interface/fflowC.cc` and declared in `include/fflow_interface/fflowC.hh`.
This is not an officially supported Anthropic product; it is maintained by
Matthew D. Schwartz (https://www.bootloops.ai).
The wrappers in those files and in that section that are transcribed from
FiniteFlow's `fflowmlink.cc` remain under Tiziano Peraro's copyright and MIT
notice. FiniteFlow itself is not bundled. The upstream `LICENSE.md` and
`THIRD_PARTY.md` are in this repository; the main BootLoops repository carries its
own LICENSE, NOTICE and THIRD_PARTY.md covering the Python driver layer
(tools/blade).
