Here is the procedure to get along the long and boring journey to get the correct critical exponents in 2D Ising model using Wolff (cluster) method.
Simulation of the grids are done with C, while analysis is with Python code.
Each C script is equivalent, but the fastest is Ising_cluster_opt.c (large lattices can last several hours otherwise)


File list and instruction for ISING ANALYSIS

CRITICAL EXPONENTS ANALYSIS
Generate data for given (L, beta) with Ising_cluster_opt.exe ---> b{beta}_L{L}_{n}_opt.dat
Take b{beta}_L{L}_{n}_opt.dat and use suscettibilità.py, select useful range (avoid data for exponent beta)---> creates dictionary osservabili_new.pkl
Use plots.py to look at the whole data
Find the approximate beta_peak and chi_max and check for outliers around the beta_peak
in range_fit_outliers.py, make a list of ouliers that are automatically removed
in range_fit_outliers.py, insert filters to make good fits for every single range ---> L{L}_all_ranges.txt
use fit_opt_par.py to fit opt parameters in each of L{L}_all_ranges.txt ----> opt_par_L{L}.txt
from L{L}_all_ranges.txt select best L{L} ranges and list them ----> opt_par_best_range.txt
    use fit_err_sist.py to compute sistematic error for each  L ----> err_sist.txt
    use err_tot.py to sum error from err_sist.txt and opt_par_best_range.txt ----> fit_parabolic_results.txt
fit the points (beta_peak, chi_max) in fit_parabolic_results.txt with fit_crit_parameters.py

BETA EXPONENT ANALYSIS
