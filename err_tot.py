import numpy as np

'''somma in quadratura errore fit da opt_par_best_range.txt ed errore sisteematico da "err_sist.txt"'''

with open(".\opt_par_results\opt_par_best_range2.txt", "r") as f:
    chi_max, beta_peak, err_fit_chi_max, err_fit_beta_peak=np.loadtxt(f).T

#print(f"{err_fit_beta_peak}")
with open(".\File_PY\err_sist.txt", "r") as f:
    err_sist_beta_peak, err_sist_chi_max=np.loadtxt(f, usecols=(3,4)).T
#print(f"{err_sist_beta_peak}")

err_tot_beta_peak=np.sqrt(err_fit_beta_peak**2 + err_sist_beta_peak**2)
err_tot_chi_max=np.sqrt(err_fit_chi_max**2 + err_sist_chi_max**2)

filename="fit_parabolic_results_tot2.txt"
with open(f"{filename}", "w") as f:
    print("#beta_peak, err_tot_beta_peak, chi_max, err_tot_chi_max\n", file=f)
    for i in range(len(beta_peak)):
        print(f"{beta_peak[i]}, {err_tot_beta_peak[i]}, {chi_max[i]}, {err_tot_chi_max[i]}", file=f)