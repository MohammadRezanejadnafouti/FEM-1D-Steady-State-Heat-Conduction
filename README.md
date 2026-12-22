# FEM-1D-Steady-State-Heat-Conduction
Python implementations of the finite element method (FEM) for 1D steady-state heat conduction, including mixed Dirichlet–Neumann boundary conditions, mesh refinement, and convergence analysis based on Fish and Belytschko (2007), Problems 5.1 and 5.2.
# 1D Steady-State Heat Conduction Using FEM

## Overview

This repository provides Python implementations of the finite element
method (FEM) for one-dimensional steady-state heat conduction with
a uniform heat source and mixed Dirichlet and Neumann boundary conditions.

## Problem 5.1 — Finite Element Solution

File: `fem_1d_steady_heat_conduction.py`

- Two linear finite elements
- Element stiffness matrix and load vector formulation
- Global matrix assembly
- Application of boundary conditions
- Comparison of numerical and analytical temperature distributions
- Temperature gradient and heat flux computation

## Problem 5.2 — Mesh Refinement and Convergence Analysis

File: `fem_1d_heat_conduction_mesh_refinement.py`

- Uniform meshes with 2, 4, 8, and 16 linear elements
- Comparison of FEM and analytical solutions
- Evaluation of the natural boundary heat flux error
- Investigation of convergence under mesh refinement

## Problem Parameters

- Domain length: 20 m
- Thermal conductivity: 5 W/(m·K)
- Uniform heat source: 100 W/m
- Dirichlet boundary condition: T(0) = 0 °C
- Neumann boundary condition: q(20) = 0

## Convergence Results

| Number of elements | Element length (m) | Boundary heat flux error (W/m²) |
| --- | --- | --- |
| 2 | 10.00 | 500.0 |
| 4 | 5.00 | 250.0 |
| 8 | 2.50 | 125.0 |
| 16 | 1.25 | 62.5 |

The boundary heat flux error decreases by approximately 50%
when the element size is halved, demonstrating first-order
convergence for the evaluated boundary heat flux.

## Requirements

- Python
- NumPy
- Matplotlib

## How to Run

```bash
pip install numpy matplotlib
python fem_1d_steady_heat_conduction.py
python fem_1d_heat_conduction_mesh_refinement.py
```

## Reference

Fish, J., & Belytschko, T. (2007).
*A First Course in Finite Elements*. John Wiley & Sons.
Chapter 5, Problems 5.1 and 5.2.

DOI: https://doi.org/10.1002/9780470510858

## Author

Mohammad Rezanejadnafouti  
Department of Civil Engineering  
Case Western Reserve University  
Email: mxr861@case.edu
