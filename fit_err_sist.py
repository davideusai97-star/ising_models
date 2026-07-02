import numpy as np
import matplotlib.pyplot as plt
from dataclasses import dataclass

'''Prende i valori dei parametri ottimali (forniti da fit_opt_par) per diverse L e ne calcola l'errore sistematico
Compila il txt err_sist.txt'''

@dataclass
class peak_struct:
  size: int
  beta_peak: float
  chi_peak: float

beta_crit_vals={}
chi_max_vals={}

dim=[20,40,60,80,100,120,140,160]

for L in dim:     #read the proper file for each lattice_size
  with open(f".\opt_par_results\opt_par_L{L}.txt", "r") as f:
    chi_max_vals[L], beta_crit_vals[L] = np.loadtxt(f, comments='#', usecols=(1,2)).T

errsist_beta_crit=[]        #arrays of sistematic errors for different sizes
errsist_chi_max=[]

with open(".\File_PY\err_sist.txt", "w") as f:        #print header in result file
  print("#size\t\t\terr_sist_beta_crit\t\t\terr_sist_chi_max\t\t\tscarto_beta\t\t\tscarto_chi", file=f)

for i in range(8):
  L=dim[i]
  errsist_beta_crit.append(np.std(beta_crit_vals[L]))
  errsist_chi_max.append(np.std(chi_max_vals[L]))

  #plt.scatter(np.arange(0,len(beta_crit_vals[L])),beta_crit_vals[L])     ????????????????????
  #plt.show()

  scarto_beta=np.max(np.abs(beta_crit_vals[L]-np.mean(beta_crit_vals[L])))
  scarto_chi=np.max(np.abs(chi_max_vals[L]-np.mean(chi_max_vals[L])))

  with open(".\File_PY\err_sist.txt", "a") as f:
    print(f"{dim[i]}\t{errsist_beta_crit[i]}\t{errsist_chi_max[i]}\t{scarto_beta}\t{scarto_chi}", file=f)
