# Install the benchmark environments

This guide installs the environments of the [November study](archive/2026-11.md)
and its October reruns. The current CCL settings benchmark builds three other
environments with `scripts/setup.sh`; see the
[README](../README.md#environments).

The November study uses separate environments for CCL, the adjacent CoCoA build,
and the Firecrown replay. Run the CCL commands in a fresh Bash shell with
Conda installed. The repository scripts use Bash's `source`, so run them
in the shell where the corresponding Conda base is active.

## Build CCL PR #1296

From the root of `CCL-benchmark`, create the Python 3.12 base once and
activate it.

```bash
conda env create --file=ccldev.yml
conda activate ccldev
```

[set_installation_options.sh](../set_installation_options.sh) selects CCL
PR #1296 at commit `647ad4a401f646dec13cebcf32dd0b4d2164eb6b`. To reuse
an existing PR checkout, set `CCL_PATH` there to its path. Relative paths
are resolved from `CCL-benchmark`. Setup clones the selected source if it
is absent and checks the revision before preparing the environment. A
checkout at the wrong revision must be corrected before setup proceeds.

```bash
source setup_ccl.sh
source compile_ccl.sh
source start_ccl.sh
```

| File | Role |
|---|---|
| [ccldev.yml](../ccldev.yml) | Pinned Conda dependencies, including FAST-PT, GSL, FFTW, and build tools |
| [setup_ccl.sh](../setup_ccl.sh) | Verify or prepare the selected CCL source and create the private `.local` Python environment |
| [compile_ccl.sh](../compile_ccl.sh) | Build the native module against Conda's libraries, register the CCL checkout in `.local`, and verify the import path |
| [start_ccl.sh](../start_ccl.sh) | Activate the private Python environment |
| [stop_ccl.sh](../stop_ccl.sh) | Leave the private environment, keeping the Conda base active |

The pinned [CCL PR #1296](https://github.com/LSSTDESC/CCL/pull/1296) provides
the full-sky, bin-averaged transforms with the `theta_max` argument. The
LSST Y1 driver checks the revision and that API before running.

On later sessions, activate the Conda base and source the start script.
The reproduction guides also invoke `.local/bin/python` directly.

```bash
conda activate ccldev
source start_ccl.sh
```

To leave the private environment, run `source stop_ccl.sh`.

## Activate the adjacent CoCoA build

Native exports and timings use the compiled CoCoA installation under
`code_comparison/cocoa/Cocoa`, with the LSST Y1 project and its native
interface built. The Roman-Real accuracy reruns also require the compiled
`roman_real` project interface in that same checkout.
See the [recorded revisions and binary hash](archive/2026-11.md#version-provenance).
Use the environment configured for that checkout. The recorded runs use a
Python 3.11 Conda base named `cocoapy311`. In a separate Bash shell, from
`code_comparison/cocoa/Cocoa`:

```bash
conda activate cocoapy311
source start_cocoa.sh
```

The export and timing scripts verify that the loaded interface belongs to
this checkout. To reproduce matched CCL from the saved CoCoA vectors and
input tables, the CCL environment is sufficient.
[LSST Y1 reproduction guide](../cocoa_comparison/accuracy/README.md).

## Install the isolated Firecrown replay

The 540-bandpower replay runs the original factory in its own environment.
The setup command, the pinned factory revision, and the documented
import-only adjustments are in the
[forecast reproduction guide](../cocoa_comparison/accuracy/FORECAST.md#reproduce-the-forecast-comparison).
