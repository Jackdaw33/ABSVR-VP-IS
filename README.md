# ABSVR-VP-IS

This repository contains the MATLAB implementation of the **ABSVR-VP-IS** method and the numerical examples.

ABSVR-VP-IS stands for **Active Bayesian Support Vector Regression with Vicinity Pooling and Importance Sampling**. The method is developed for efficient rare-event reliability analysis, especially for problems involving expensive performance-function evaluations such as finite element models.

## Contents

The main files are:

    ABSVR-VP-IS/
    ├── Code_main.m          # Main function / main script
    ├── TDProb.m             # Problem definition file
    ├── BSVR/                # Bayesian support vector regression code
    └── ...

## Main Function

Run the following MATLAB file to start the analysis:

    Code_main.m

## Problem Definition

Engineering problems can be defined or modified in:

    TDProb.m

Users can edit this file to define their own limit-state functions, random variables, distribution parameters, and reliability-analysis settings.

## BSVR Code

The programs in the `BSVR` folder are from the following Bayesian support vector regression toolboxes:

- Bayesian epsilon Support Vector Regression toolbox  
  https://www.researchgate.net/publication/344871888_Bayesian_epsilon_Support_Vector_Regression_toolbox

- Bayesian Least Square Support Vector Regression toolbox  
  https://www.researchgate.net/publication/344871952_Bayesian_Least_Square_Support_Vector_Regression_toolbox

These toolboxes are associated with the following paper:

https://doi.org/10.1016/j.ress.2020.107286

## Requirements

- MATLAB
- Required MATLAB toolboxes depending on your local implementation and examples

## How to Run

1. Clone or download this repository.
2. Open MATLAB and set the repository folder as the current working directory.
3. Run:

    Code_main

## Notes

- 

## Citation

If you use this code in your research, please cite the following paper:

Zheng, W., Yuan, X., Bao, X., Valdebenito, M. A., & Faes, M. G. R.  
Active Bayesian support vector regression with importance sampling for rare event reliability analysis.  
Reliability Engineering & System Safety, 2026, 112896.  
https://doi.org/10.1016/j.ress.2026.112896


## License

This code is released for academic and research purposes only. Please cite the associated paper if you use this code in your research.
