[![CI](https://github.com/myhsia/dmrg4oqs/actions/workflows/ci.yaml/badge.svg?branch=main)](https://github.com/myhsia/dmrg4oqs/actions)
[![License](https://img.shields.io/github/license/myhsia/dmrg4oqs)](LICENSE)

Reference dynamics for the spin-boson system: HEOM and MPS/tDMRG
===============================================================

Two independent numerical references for the spin-boson model, used to
cross-check a companion memory-kernel project:

- **HEOM** — hierarchical equations of motion for linear coupling (`qutip`'s
  `OhmicEnvironment` + `HEOMSolver`) and an extended hierarchy for quadratic
  coupling (`extended_deom.py`).
- **MPS / tDMRG** — the joint system-plus-bath state evolved as a matrix
  product state (two-site TDVP) and reduced to populations, coherences, and
  auto-/cross-correlation functions.

This repository is the single source of truth for the **non-sensitive shared
pieces** as well: the quantum primitives (`qutils.py`), the config/data IO
helpers (`fsutils.py`), the plotting grid (`pltools.py`), and the parameter
files under `source/config/`.  The private companion `mkct4oqs` repository (the
memory-kernel code) links to these rather than duplicating them.

Bath and model
--------------

The Ohmic spectral density is

    J(w) = pi * lambd / wC * w * exp(-w / wC)

discretized with Gauss-Legendre modes.  For tDMRG the quantum modes are rotated
to a one-dimensional chain by a Lanczos tridiagonalization and the
finite-temperature bath is a thermofield-double purification.  The four bath
cases are `QHM` (quantum harmonic), `QAH` (quantum anharmonic), `CHM` (classical
harmonic) and `CAH` (classical anharmonic); the classical cases use a per-mode
squeezed thermal state (a classical bath is not a quantum Gibbs state).

Layout
------

All code lives under `source/`, the working directory for every driver (paths
such as `./config` and `./output` are relative to it):

    source/
      reference.py                    # HEOM / extended-DEOM reference dynamics
      dmrg.py                    # MPS/tDMRG reference dynamics
      FIG0@corrmat.py            # 4x4 C_ij(t) pages (synced from mkct4oqs)
      FIG4@robustness.py         # target-dmrg@<prefix>.pdf figure (synced from mkct4oqs)
      environment.yaml           # conda environment (`dmrg`)
      requirements.txt
      config/                    # parameter files (shared, non-sensitive)
      library/
        extended_deom.py         # extended DEOM for quadratic coupling
        qutils.py fsutils.py pltools.py
        dmrg/                    # MPS/tDMRG implementation + regression suite

Install
-------

    conda env create -f source/environment.yaml
    conda activate dmrg

(`qutip` has no wheel on the pinned interpreter yet, so it is built from source
on the first environment creation.)

Run
---

From `source/` with the environment active:

```bash
python reference.py                             # HEOM reference -> output/data/<prefix>/
python dmrg.py A-base_line                 # four cases -> output/data/A-base_line/
python FIG0@corrmat.py -ref ../../mkct4oqs/source/output/data
python FIG4@robustness.py -ref ../../mkct4oqs/source/output/data
python library/dmrg/validation.py          # regression suite (ED references)
```

`dmrg.py` flags: `-case qhm|qah|chm|cah|all`, `-geometry auto|chain|star`,
`-N`, `-nmax`, `-chi`, `-dt`, `-dtau`, `-wmax_factor`, `-tag`.  Use the default
two-site engine (the single-site variant is numerically wrong).

Continuous integration
----------------------

- `.github/workflows/ci.yaml` — byte-compile, the tDMRG regression suite, and a
  HEOM import check.
Heavy data are generated on the HPC cluster (with the frozen binary), not by CI;
`bash tools/release-data.sh --release` publishes the verified seven-scenario data as a
`data-YYYYMMDD` release when asked, and `bash tools/fetch-data.sh` retrieves it.

License
-------

MIT; see [`LICENSE`](LICENSE).
