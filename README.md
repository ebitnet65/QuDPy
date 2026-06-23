# QuDPy: Quantum Dynamics in Python

A Python package for simulating nonlinear optical spectroscopic responses of open quantum systems using model Hamiltonians. QuDPy combines the quantum dynamics engine of [QuTiP](https://qutip.org/) with the Feynman diagram automation of [UFSS](https://github.com/peterarose/ufss) to compute essentially any n-th order optical response function.

**Reference:** S. A. Shah, H. Li, E. R. Bittner, C. Silva, A. Piryatinski, *QuDPy: A Python-based tool for computing ultrafast non-linear optical responses*, Computer Physics Communications **292**, 108891 (2023). [https://doi.org/10.1016/j.cpc.2023.108891](https://doi.org/10.1016/j.cpc.2023.108891)

---

## Overview

Nonlinear optical spectroscopy — particularly two-dimensional coherence spectroscopy (2DCS) — provides a powerful window into quantum dynamics in complex systems. Interpreting these experiments requires accurate quantum dynamical simulations. QuDPy provides a flexible, scriptable platform to:

- Define arbitrary model Hamiltonians (closed or open quantum systems)
- Specify optical response pathways via double-sided Feynman diagrams
- Propagate the density matrix through Liouville pathways using the Lindblad master equation
- Compute and visualize linear and nonlinear (2D) spectra

---

## Installation

```bash
pip install qudpy
```

Dependencies are installed automatically: `qutip`, `ufss`, `numpy`, `matplotlib`.

To install from source:

```bash
git clone https://github.com/ebitnet65/QuDPy.git
cd QuDPy
pip install -e .
```

---

## Package Structure

```
qudpy/
├── Classes.py          # Core System class
├── plot_functions.py   # Plotting utilities for spectra
└── __init__.py
examples/
├── example1.py         # Two coupled two-level systems (2DCS)
├── example2.py         # Dicke model (cavity QED) steady-state + 2DCS
└── notebooks/          # Jupyter notebook versions of examples
```

---

## Quick Start

### 1. Define the system

```python
from qutip import *
import numpy as np
from qudpy.Classes import System

hbar = 0.658211951  # eV·fs

# Two coupled two-level systems
E1, E2 = 2.0, 2.1       # eV
j = -0.3 / hbar          # coupling
a = tensor(destroy(2), qeye(2))
b = tensor(qeye(2), destroy(2))
H = hbar * (E1/hbar * a.dag()*a + E2/hbar * b.dag()*b)
H += hbar * j * (a.dag()*b + b.dag()*a)

mu = (a.dag() + a) + (b.dag() + b)   # dipole operator
A  = a + b                             # lowering operator

# Lindblad collapse operators (thermal bath at 300 K)
kappa = 0.1
kT    = 300 * 8.617e-5                 # eV
c_ops = [np.sqrt(kappa * (1/(np.exp(E1/kT)-1) + 1)) * a,
         np.sqrt(kappa * (1/(np.exp(E2/kT)-1) + 1)) * b]

rho0 = tensor(fock_dm(2, 0), fock_dm(2, 0))   # ground state

sys = System(H=H, rho=rho0, a=A, u=mu, c_ops=c_ops, diagonalize=True)
```

### 2. Generate Feynman diagrams

```python
import ufss

DG = ufss.DiagramGenerator()
DG.set_phase_discrimination([(0,1),(1,0),(1,0)])   # rephasing
DG.efield_times = [np.array([-1, 1])] * 4
[R3, R1, R2] = DG.get_diagrams([0, 100, 200, 300])
rephasing = [R1, R2, R3]
```

### 3. Compute the 2D coherence spectrum

```python
time_delays = [100, 10, 100]   # fs: t1, t_pop, t2
scan_id     = [0, 2]           # scan t1 and t2

response_list = []
for diagram in rephasing:
    states, t1, t2, dipole = sys.coherence2d(
        time_delays, diagram, scan_id, r=1, parallel=True)
    response_list.append(1j * dipole)

spectra_list, extent, f1, f2 = sys.spectra(
    np.imag(response_list), resolution=1)
```

### 4. Plot

```python
import qudpy.plot_functions as pf

pf.silva_plot(spectra_list, scan_range=extent,
              labels=['E emission (eV)', 'E absorption (eV)'],
              title_list=['R1', 'R2', 'R3'],
              color_map='PuOr', plot_quadrant='4')
```

---

## Core API

### `System` class

```python
sys = System(n, H, rho, a, u, c_ops, e_ops, tlist, diagonalize)
```

| Parameter | Description |
|-----------|-------------|
| `H` | System Hamiltonian (QuTiP `Qobj`) |
| `rho` | Initial density matrix |
| `a` | Lowering operator |
| `u` | Dipole operator |
| `c_ops` | List of Lindblad collapse operators |
| `diagonalize` | If `True`, transforms H, operators into eigenbasis at initialization |

#### Methods

**`coherence2d(time_delays, diagram, scan_id, r, parallel)`**
Computes the nonlinear response for a single double-sided Feynman diagram by propagating the density matrix through all interactions and free-evolution periods. Two time delays (specified by `scan_id`) are scanned to produce a 2D time-domain signal, which can then be Fourier transformed to give the 2D spectrum.

- `time_delays`: list of time delays between interactions (fs)
- `diagram`: a single diagram in UFSS format
- `scan_id`: two-element list of indices into `time_delays` to scan
- `r`: time resolution (steps per fs)
- `parallel`: use QuTiP parallel map for the outer time loop

Returns: `(final_states, t1_array, t2_array, dipole_array)`

**`linear_spec(scan_time, diagram, resolution)`**
Computes the linear (first-order) absorption spectrum via Fourier transform of the dipole response.

**`pop_study(pop_time_list, pop_index, time_delays, diagram, scan_id, r, parallel)`**
Sweeps over a list of population times and returns 2D coherence spectra for each, useful for studying population-time dynamics.

**`diagram_donkey(interaction_times, diagrams, r)`**
Propagates and plots the density matrix for a list of diagrams at specified interaction times. Useful for visualization and pedagogical purposes.

**`spectra(dipoles, resolution)`**
Converts a list of time-domain dipole signals to 2D spectra via 2D FFT.

---

### Plot functions (`qudpy.plot_functions`)

| Function | Description |
|----------|-------------|
| `silva_plot` | Full-featured 2D spectral plot: real, imaginary, and absolute value panels per diagram; optional quadrant selection, log scaling, diagonal lines |
| `multiplot` | Grid of 2D spectral panels |
| `plot` | Single 2D spectral panel |
| `pop_plot` | Grid of 2D panels for population-time series |
| `log_scale` | Signed log scaling helper for 2D arrays |

---

## Examples

### Example 1 — Two coupled two-level systems
Computes rephasing (R1–R3) and non-rephasing (R4–R6) third-order 2D coherence spectra for a dimer with thermal relaxation at 300 K. See `examples/example1.py` or `examples/notebooks/example1.ipynb`.

### Example 2 — Dicke model (cavity QED)
Explores the superradiant phase transition in a Dicke model (N spins coupled to a single cavity mode). Computes steady-state properties vs. coupling strength, Wigner functions of the cavity field, and 2D coherence spectra at a fixed coupling. See `examples/example2.py` or `examples/notebooks/example2-Dicke-model.ipynb`.

---

## Physical Background

QuDPy evaluates optical response functions by propagating the density matrix ρ along Liouville pathways defined by double-sided Feynman diagrams. Each interaction with the light field is represented as a superoperator action on ρ:

| Diagram symbol | Action |
|----------------|--------|
| `Ku` | `a† ρ` (ket-side upward) |
| `Kd` | `a ρ` (ket-side downward) |
| `Bu` | `ρ a` (bra-side upward) |
| `Bd` | `ρ a†` (bra-side downward) |

Between interactions, ρ evolves under the Lindblad master equation via QuTiP's `mesolve`. The macroscopic polarization (and hence the spectroscopic signal) is obtained from `Tr(μ ρ(t))`.

Diagram topologies are generated automatically by UFSS given a phase-matching (or phase-cycling) condition.

---

## Dependencies

| Package | Role |
|---------|------|
| [QuTiP](https://qutip.org/) | Quantum dynamics: `mesolve`, `steadystate`, operators |
| [UFSS](https://github.com/peterarose/ufss) | Double-sided Feynman diagram generation |
| NumPy | Numerical arrays and FFT |
| Matplotlib | Plotting |

---

## License

MIT License. See `LICENSE` for details.

---

## Authors

S. A. Shah, H. Li, **E. R. Bittner** (University of Houston), C. Silva (Georgia Tech), A. Piryatinski (Los Alamos National Laboratory)
