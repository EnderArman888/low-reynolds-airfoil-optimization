# Aerodynamic Topology Optimization at Ultra-Low Reynolds Numbers (Re = 1000)

Post-processing, data auditing, and HPC workflow automation scripts developed for my Bachelor's Thesis on 2D aerodynamic topology optimization using a diffuse-interface Phase-Field approach (Karlsruhe Institute of Technology / Universitat Politècnica de Catalunya).

## Project Context

At ultra-low Reynolds numbers ($Re \approx 1000$), thick laminar boundary layers and early flow separation severely degrade the performance of conventional airfoils such as standard NACA profiles. Using a Phase-Field formulation coupled with incompressible Navier–Stokes flow, this project explores unconstrained solid topologies that maximize the lift-to-drag ratio ($L/D$) under a fixed volume constraint.

Cross-validation of the extracted geometries in **ANSYS Fluent** confirmed that the resulting non-intuitive designs (such as *Garcke-type* cambered filaments, *Wedge* forebodies, and multi-element *Slat* configurations) roughly double the aerodynamic efficiency ($L/D$) of conventional NACA baselines at equivalent effective angles of attack.

## Workflow Architecture

```text
[Phase-Field + Navier-Stokes Solver]
       │
       ├──► aerodynamics_log.csv ──► [data_harvester.py] ──► simulation_summary.csv
       │                                (Filters transients, detects Von Kármán shedding,
       │                                 audits stability & maps peak timesteps to frames)
       │
       └──► *.phi_Fluid.p3s      ──► [hpc_pipeline_orchestrator.py]
                                        ├──► Level-set extraction (phi = 0.5)
                                        ├──► [contour_extractor.py] ──► airfoil_normalized.dat
                                        └──► [compute_true_aoa.py]  ──► Effective True AoA
