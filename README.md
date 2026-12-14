# Aerodynamic Topology Optimization at Ultra-Low Reynolds Numbers ($Re = 1000$)

![Python](https://img.shields.io/badge/Python-3.9%2B-blue.svg)
![CFD](https://img.shields.io/badge/CFD-Phase--Field%20%7C%20ANSYS%20Fluent-teal.svg)
![HPC](https://img.shields.io/badge/HPC-MPI%20Batch%20Automation-orange.svg)
![License](https://img.shields.io/badge/License-MIT-green.svg)

Computational post-processing, HPC workflow orchestration, and geometric extraction pipeline developed for the Bachelor's Thesis: **"Aerodynamic Topology Optimization at Ultra-Low Reynolds Numbers Using a Phase-Field Approach"** (Karlsruhe Institute of Technology / Universitat Politècnica de Catalunya).

---

## Overview & Motivation

At ultra-low Reynolds numbers ($Re \approx 1000$), typical of Micro Air Vehicles (MAVs) and insect-scale flight, thick laminar boundary layers and early flow separation severely degrade the performance of conventional streamlined airfoils (e.g., NACA 4-digit series). 

Using a diffuse-interface **Phase-Field** formulation coupled with incompressible Navier–Stokes flow, this research explores unconstrained topological designs that maximize the lift-to-drag ratio ($L/D$) under a fixed solid volume constraint. Cross-validation in **ANSYS Fluent** confirmed that the discovered non-intuitive topologies (such as *Garcke-type* cambered filaments, *Wedge* forebodies, and multi-element *Slat* configurations) achieve roughly **double the aerodynamic efficiency ($L/D$)** of conventional NACA baselines at equivalent effective incidence angles.

---

## Repository Scope & Intellectual Property Notice

> **Note on Proprietary Solver Source Code:**  
> The core C/C++ multiphysics solver (**PACE3D**, developed at the Institute for Applied Materials – Microstructure Modelling and Simulation, KIT) is proprietary institutional software and is **not** included in this repository.  
> 
> In the thesis, custom C extensions were implemented inside the solver to:
> 1. Formulate a pressure-driven target lift sensitivity ($J_{\text{lift}}$) projected onto the virtual lift vector $\mathbf{e}_L = (-\sin\alpha, \cos\alpha)$.
> 2. Implement inline MPI-reduced aerodynamic telemetry (`aerodynamics_log.csv`) integrating interfacial pressure and viscous stresses: $\mathbf{F} = \int_\Omega (-p\nabla\varphi + 2\mu\mathbf{D}\nabla\varphi)\,dV$.
> 3. Introduce a staggered time-stepping decoupling scheme (`countersize` modulo gating) to freeze topological updates while the Navier–Stokes pressure field converges.
> 
> This repository hosts the **author's original Python automation, data auditing, binary field integration, and geometric extraction pipeline** built around the solver, along with a sanitized configuration template.

---

## Pipeline Architecture

```text
[HPC Solver: Phase-Field + Navier-Stokes]
       │
       ├──► aerodynamics_log.csv ──► [1. data_harvester.py] ──► simulation_summary.csv
       │                                (Filters transients, detects Von Kármán shedding,
       │                                 audits numerical stability & maps peak frames)
       │
       └──► *.phi_Fluid.p3s      ──► [2. hpc_pipeline_orchestrator.py]
                                        ├──► Isoline CLI (phi = 0.5)
                                        ├──► [3. contour_extractor.py] ──► airfoil_normalized.dat
                                        └──► [4. compute_true_aoa.py]  ──► Effective True AoA
```

---

## Repository Structure

```text
├── scripts/
│   ├── data_harvester.py             # Recursive log auditor, Von Kármán averager & CSV builder
│   ├── hpc_pipeline_orchestrator.py  # Batch controller for HPC contour extraction & AoA evaluation
│   ├── contour_extractor.py          # phi = 0.5 level-set extraction & unit-chord normalization
│   ├── compute_true_aoa.py           # Geometric chord detection & effective Angle of Attack solver
│   ├── binary_field_integrator.py    # Raw binary (.p3s) decoder & interfacial force integrator
│   └── frame_index_recalculator.py   # Frame index alignment utility for early-terminated runs
├── docs/
│   └── sample_simulation.infile      # Sanitized multiphysics & objective-weight configuration template
├── requirements.txt
└── README.md
```

---

## Key Scripts & Capabilities

* **`scripts/data_harvester.py`**: Traverses hundreds of parametric simulation folders, parses objective function weights ($c_1, c_2, c_4, c_{\text{lift}}$) and domain aspect ratios from `.infile` configs, discards the initial $25\%$ setup transient, distinguishes steady vs. periodic Von Kármán vortex-shedding regimes, and compiles a master dataset while protecting manual annotations.
* **`scripts/hpc_pipeline_orchestrator.py`**: Automates post-processing on Linux HPC nodes by reading the master CSV, invoking level-set extraction on the peak-efficiency frame (with automatic backward frame fallback), and chaining geometry normalization and incidence calculation.
* **`scripts/contour_extractor.py`**: Extracts the $\varphi = 0.5$ solid-fluid boundary without smoothing away multi-element slots or sharp trailing-edge features, normalizes coordinates to $[0, 1]$, and exports Selig/XFLR5-compatible `.dat` profiles for CAD/CFD meshing.
* **`scripts/compute_true_aoa.py`**: Accounts for optimizer-induced body rotation by averaging $0.5\%$ chord slices at the leading and trailing edges to compute the true aerodynamic incidence ($\alpha_{\text{true}} = \alpha_{\text{wind}} - \theta_{\text{chord}}$).
* **`scripts/binary_field_integrator.py`**: Standalone binary reader capable of inferring floating-point precision (`float32`/`float64`), byte header offsets, and ghost-cell halos directly from raw `.p3s` dumps to reconstruct force histories for legacy runs.

---

## Quick Start

1. **Install dependencies:**
   ```bash
   pip install -r requirements.txt
   ```
2. **Harvest simulation metrics & audit stability:**
   ```bash
   python3 scripts/data_harvester.py
   ```
3. **Extract normalized airfoil contours and compute effective AoA:**
   ```bash
   python3 scripts/hpc_pipeline_orchestrator.py
   ```

---

## Citation

If you reference this methodology or computational pipeline, please cite:

```bibtex
@thesis{utwet2026phasefield,
  author  = {Author Name},
  title   = {Aerodynamic Topology Optimization at Ultra-Low Reynolds Numbers Using a Phase-Field Approach},
  school  = {Karlsruhe Institute of Technology (KIT) / Universitat Politècnica de Catalunya (UPC)},
  year    = {2026},
  type    = {Bachelor's Thesis}
}
```
