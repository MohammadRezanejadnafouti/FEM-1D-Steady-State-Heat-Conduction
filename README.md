# FEM-1D-Steady-State-Heat-Conduction
Python implementation of the finite element method (FEM) for 1D steady-state heat conduction with a uniform heat source and mixed Dirichlet–Neumann boundary conditions, validated against the analytical solution from Fish and Belytschko (2007), Problem 5.1.
# 1D Steady-State Heat Conduction Using FEM

## Overview

This repository provides a Python implementation of the finite element
method (FEM) for one-dimensional steady-state heat conduction with a
uniform heat source and mixed Dirichlet and Neumann boundary conditions.

## Problem Description

- Domain length: 20 m
- Thermal conductivity: 5 W/(m·K)
- Uniform heat source: 100 W/m
- Number of elements: 2
- Element type: Linear two-node element
- Dirichlet boundary condition: T(0) = 0 °C
- Neumann boundary condition: q(20) = 0

## Numerical Method

- Element stiffness matrix and load vector formulation
- Global matrix assembly
- Application of boundary conditions
- Solution of the linear system of equations
- Comparison with the analytical solution

## Results

The code computes and plots:

- Temperature distribution
- Temperature gradient
- Comparison between FEM and analytical solutions

## Requirements

- Python
- NumPy
- Matplotlib

## How to Run

```bash
pip install numpy matplotlib
python fem_1d_steady_heat_conduction.py
```

## Reference

Fish, J., & Belytschko, T. (2007).
*A First Course in Finite Elements*. John Wiley & Sons.
Chapter 5, Problem 5.1, p. 123.

DOI: https://doi.org/10.1002/9780470510858

## Author

Mohammad Rezanejadnafouti  
Department of Civil Engineering  
Case Western Reserve University  
Email: mxr861@case.edu
