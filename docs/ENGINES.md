# Runtime and engine setup

Run these commands from the repository root on Linux x86_64. Python 3.12 is the
tested Python version. Windows users should use WSL2 Ubuntu for the scientific
suite. The standalone AxiomLab application requires only Python 3.11+.

## Python installation

```sh
python3 workbench.py setup --simulation
.venv/bin/python -m pip check
.venv/bin/python workbench.py doctor
```

`setup` creates `.venv`, installs the published artifacts allowed by the exact
version and SHA-256 locks, and checks dependency compatibility. `--simulation`
adds msprime, tskit and numba. The lock files do not install system development
headers, native engines, CUDA, or optional `moments-popgen`. `setup --pari`
adds the cypari2 and cysignals wheels pinned in `requirements-pari.lock` for
CPython 3.12 on Linux x86_64; it still requires a separate `gp` executable.
Internet access to the Python package index is needed on a cold installation.

## Engine map

| Component | Source / build instructions | How the toolkit finds it |
|---|---|---|
| Julia 1.11 or newer | [Julia downloads](https://julialang.org/downloads/); Julia 1.11.7 was used for the counterweight delivery run | `julia` on `PATH`; abacus also accepts `ABACUS_JULIA` |
| PARI/GP and cypari2 | [PARI/GP](https://pari.math.u-bordeaux.fr/download.html), [cypari2](https://cypari2.readthedocs.io/en/latest/installation.html); see abacus's [GUIDE](../vendor/bootloops/tools/abacus/GUIDE.md) | `gp` on `PATH`, `cypari2` importable by the same Python interpreter |
| Kira / FireFly | [Kira README](../vendor/kira/README.rst), [patch notes](../vendor/kira/PATCHES.md); Meson/Ninja build | `kira` on `PATH`; `BOOTLOOPS_KIRA_TOOLS` for the Python utilities |
| Fermat | Obtain separately from the source identified by the [upstream engine catalog](../vendor/bootloops/toolkit/external/TOOLS.md); its own terms apply | `fer64` on `PATH` or `FERMATPATH` |
| Blade / FiniteFlow | [Blade README](../vendor/blade/README.md), [patch notes](../vendor/blade/PATCHES.md), supplied `auto_install` scripts | `BLADE_BIN_DIR`, holding `fflowcli` and companion binaries |
| AMFlow.cpp | [README](../vendor/amflow-cpp/README.md), [BUILD](../vendor/amflow-cpp/BUILD.md); CMake build | `AMFLOW_CLI` or `amflow_cli` on `PATH`; `AMFLOW_CPP_SRC` for source-inspection tests |
| Eichler.jl | [README](../vendor/bootloops/upgrades/Eichler.jl/README.md) | `ABACUS_EICHLER_PROJECT` for abacus; otherwise the per-tool project paths |
| SOFIA.jl | [README](../vendor/bootloops/upgrades/SOFIA.jl/README.md) | Its Julia project and documented module entry points |
| Leviathan / OSCAR | [README](../vendor/bootloops/upgrades/leviathan/README.md) | Its Julia project; OSCAR must be installed |
| FORM, msolve, Singular, GiNaC and other optional oracles | [Authoritative upstream catalog](../vendor/bootloops/toolkit/external/TOOLS.md) and each package's GUIDE | The executable names or environment variables documented by that package |

The six source directories are already side by side under `vendor/`. Do not
download a replacement engine into an existing pinned directory. Build in a
working copy to preserve the byte-identical source inventory:

```sh
mkdir -p build
cp -R vendor/amflow-cpp build/amflow-cpp-src
cmake -S build/amflow-cpp-src -B build/amflow-cpp-build -DAMFLOW_BUILD_DRIVER=ON
cmake --build build/amflow-cpp-build -j 4
ctest --test-dir build/amflow-cpp-build --output-on-failure -j 4
```

The AMFlow build requires the native headers/libraries listed in its README;
full integral calculations also require Kira and Fermat. This is the upstream
build recipe, not a claim that those binaries were built in this delivery.

For Kira, likewise copy `vendor/kira` to `build/kira-src`, install the development
dependencies from its README, then use `meson setup build/kira-build
build/kira-src -Djemalloc=true` and `meson compile -C build/kira-build`. Meson
may fetch additional subprojects, whose versions and licenses need to be
recorded for any binary distribution. Review Blade's installer and prerequisites
before running it in a copied source directory.

On Ubuntu, PARI/GP and its development files are available through `pari-gp` and
`libpari-dev` packages. For the tested wheel platform, run `python3 workbench.py
setup --pari`. Other platforms may need a cypari2 source build with PARI headers
and Python/C compiler headers, using the cypari2 installation guide above;
the provided wheel-only lock intentionally does not permit an unverified
artifact for another platform.

This delivery built PARI/GP 2.19.0 from its official source archive, checked
against the published SHA-256
`f317b9722eb5d9094a60303774f066f3a83e3ec1f170be8546c44d7583f30b6d`.
The separate build used `./Configure --prefix=<local-runtime> --with-readline=no`,
`make -j4 all`, and `make install`, with `<local-runtime>/bin` added to PATH.
The installed engine is not bundled in the source archive. Its arithmetic
controls and the remaining real-data refusal are recorded in the delivery logs.

## Julia batteries

The runner can instantiate Julia package environments in disposable copies:

```sh
.venv/bin/python workbench.py test counterweight --prepare-julia --timeout 600
.venv/bin/python workbench.py test abacus --prepare-julia --timeout 900
```

The first command requires Julia. The second additionally requires PARI/GP and
cypari2. Abacus's own selftest prepares its Eichler project. Julia packages and
binary artifacts are fetched into Julia's normal depot, not vendored here.
The `counterweight` environment and test passed in this delivery. Other Julia
engine integration paths are only covered when the logs say they executed.

## JaCKandJill

JaCKandJill is a separate Python project, outside the 50-package toolkit manifest.
Its self-certification suite and optional GPU dependencies are described in its
[README](../vendor/jackandjill/README.md) and [GUIDE](../vendor/jackandjill/GUIDE.md).
Run in a copy so generated output cannot change the pinned snapshot:

```sh
cp -R vendor/jackandjill build/jackandjill-src
cd build/jackandjill-src
../../.venv/bin/python -m phyloexact.validate --report validation.json
```

The guide lists further tiers and capability-specific checks. A fast-tier result
does not validate every numerical method or GPU execution.

## Recheck coverage

```sh
.venv/bin/python workbench.py doctor
.venv/bin/python workbench.py test --prepare-julia --timeout 900 --require-complete
```

`doctor` checks presence, not numerical correctness. The strict battery command
also needs the real data listed in [DATA_REQUIREMENTS.md](DATA_REQUIREMENTS.md).
If `/proc/self/stat` does not identify the Python process correctly, amflow-kit
and seedling are marked `BLOCKED_PLATFORM`; run those checks on a conventional
Linux host. Do not remove that check to claim coverage.

The Dockerfile provides the Python CLI environment. It does not provide these
native engines or reference banks; the image build was not tested here.
