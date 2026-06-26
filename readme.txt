Sequential Search Model Replication in R
=======================================

This repository contains a single R script that replicates the MATLAB implementation of the homogeneous Weitzman sequential search model discussed in Ursu, Seiler, and Honka's work on empirical sequential search models.

The project focuses on reproducing the simulation and estimation logic in R, while keeping the model notation close to the original MATLAB structure. The code is intended for research, learning, and replication purposes.


Project Summary
---------------

The script estimates a Weitzman-style sequential search model in which consumers inspect products one at a time, decide whether to continue searching, and finally choose the best searched alternative. The model separates pre-search utility, post-search utility, search costs, search order, stopping behavior, and final product choice.

The current implementation:

- Simulates consumer-level search and purchase data.
- Computes reservation values, or Z-values, for each product.
- Supports three Z-value solution methods:
  - Newton-Raphson method
  - lookup-table approximation
  - contraction mapping
- Uses a kernel-smoothed likelihood to approximate discontinuous search and choice rules.
- Estimates preference and search-cost parameters with BFGS optimization.
- Saves Monte Carlo estimation results to a CSV file.


Repository Contents
-------------------

This repository is designed around one main R file.

Suggested structure:

    .
    |-- README.txt
    |-- main.R

If your R script has a different file name, replace main.R in the instructions below with the actual file name.


Requirements
------------

The code requires R and the following R package:

    matrixStats

The script automatically checks whether matrixStats is installed and attempts to install it if missing.


How to Run
----------

From the repository folder, run:

    Rscript main.R

Alternatively, open the R script in RStudio and run the full file.

By default, the script uses:

    METHOD_TO_USE = "newton"
    S_ITER        = 5
    D_DRAWS       = 100
    N_CONS        = 1000
    N_PROD        = 5
    TRUE_PARAM    = c(1, 0.7, 0.5, 0.3, -3)

These values can be changed directly at the top of the R script.


Main Code Components
--------------------

1. Setup and Settings

   Loads matrixStats and defines the simulation, estimation, and kernel-smoothing parameters.

2. Z-Value Calculation

   Implements the reservation-value calculation used in the Weitzman search framework. The code includes three solver options:

   - solve_z_newton(): Newton-Raphson solver; this is the default and recommended option.
   - solve_z_lookup(): lookup-table interpolation method.
   - solve_z_contraction(): contraction-mapping method.

3. Simulation

   simWeitz_R() generates artificial consumer search data. It creates product alternatives, outside options, pre-search shocks, post-search shocks, search behavior, and final purchase choices.

4. Kernel Likelihood

   liklWeitz_kernel_1() and liklWeitz_kernel_2() evaluate the simulated kernel likelihood. The likelihood smooths the search-order, stopping, starting, and choice rules so that the objective function can be optimized numerically.

5. Estimation Loop

   The main loop simulates data across multiple seeds, estimates the model parameters using optim(..., method = "BFGS"), prints progress to the console, and stores results.

6. Output

   After estimation, the script prints average results and saves a CSV file with the following columns:

    Beta1, Beta2, Beta3, Beta4, LogC, NegLL, Conv

   The default output file name is:

    Results_Weitz_Kernel_newton_NotationCorrected.csv


Replication Notes
-----------------

This is an R replication of MATLAB code for a sequential search model. The goal is to reproduce the model structure, simulation logic, reservation-value calculation, and likelihood-based estimation procedure in R.

Exact numerical equality with MATLAB output is not guaranteed. Differences can arise from random-number generation, numerical solvers, optimization routines, and floating-point behavior across MATLAB and R.

The script is heavily annotated to make the relationship between the economic model and the implementation clear. Variable names such as delta, mu, epsilon, u_post, z, searched, and tran are kept close to the notation used in the search-model literature.


Reference
---------

Ursu, Raluca, Stephan Seiler, and Elisabeth Honka. "The Sequential Search Model: A Framework for Empirical Research." The paper provides a unified treatment of the empirical implementation, identification, and estimation of Weitzman-style sequential search models.


Disclaimer
----------

This repository is for academic replication and learning purposes. It is not an official implementation by the original paper authors. Please cite the original paper when using this code or adapting it for research.

