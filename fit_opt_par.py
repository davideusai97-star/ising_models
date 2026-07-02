import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import pickle
import numpy as np
from scipy.stats import chi2
from dataclasses import dataclass

'''Selezionando dim, scorre sulla lista dei range ottimali .\X2_range\L{dim}_all_ranges.txt (leggibilità aumentata) e fa
un fit per ogni range selezionato. Salva tutti i dati dei parameetri ottimali in .\opt_par_results\opt_par_L{dim} '''

@dataclass
class range_struct:
    size: int
    beta_min: float
    beta_max: float

#tabella degli outliers eventuali
@dataclass
class outliers:
    outliers_L: int
    outliers_beta: float

outlier_points=[]            #list of outliers
outlier_points.append(outliers(60, 0.4334999999999997))
outlier_points.append(outliers(80, 0.43609999999999965))
outlier_points.append(outliers(100, 0.43609999999999965))
num_outliers=len(outlier_points)

dim=160                  #CAMBIARE QUI per analizzare diverse lunghezze, una alla volta
chi_max_vals=[]

# CARICAMENTO DATI
with open(".\osservabili_new.pkl", "rb") as f:
    data = pickle.load(f)

with open(f".\X2_range\L{dim}_all_ranges.txt", "r") as f:
    X2, ndof, beta_min, beta_max, asymmetry=np.loadtxt(f, delimiter=",").T    # .T makes the transpose matrix

#costruzione struttura dei range per diverse grandezze secondo "best_range_X2.txt"
plot_range=[]
for i in range(len(X2)):
    plot_range.append(range_struct(dim, beta_min[i], beta_max[i]))

#lettura dei dati da "osservabili.pkl"
chi=data["chi"]
err_chi=data["err_chi"]
c=data["c"]
magnetizzazioni_media=data["magnetizzazioni_media"]
magnetizzazioni_abs_media=data["magnetizzazioni_abs_media"]
err_magnetizzazioni_media=data["err_magnetizzazioni_media"]
err_magnetizzazioni_abs_media=data["err_magnetizzazioni_abs_media"]

with open(f".\opt_par_results\opt_par_L{dim}.txt", "w") as f:
    print("#L\t\t\tchi_max\t\t\tbeta_crit\t\t\tb\t\t\td_chi_max\t\t\td_beta_crit\t\t\td_b\n", file=f)      #header
for j in range(len(plot_range)):
    L=plot_range[j].size
    #creates y and x values for plots
    beta_vals=np.array(sorted(chi[L].keys()))  # valori x
    for out in outlier_points:      #controlla se ci sono outlier da togliere da beta_vals
        if L == out.outliers_L:
            beta_vals = beta_vals[beta_vals != out.outliers_beta]
    chi_vals=np.array([chi[L][beta] for beta in beta_vals])  # valori y, outlier tolti automaticamente
    err_chi_vals=np.array([err_chi[L][beta] for beta in beta_vals]) # errori su y

    # definisce RANGE DI FITTING
    beta_min=plot_range[j].beta_min
    beta_max=plot_range[j].beta_max
    mask=(beta_vals>=beta_min)&(beta_vals<=beta_max)
    beta_vals_fit=beta_vals[mask]       #cuts fitting range masking beta_vals (w/o outliers)
    chi_vals_fit=chi_vals[mask]
    err_chi_vals_fit=err_chi_vals[mask]

    # FITTING
    def poly(x,a,b,c):
        return a+b*(x-c)**2  # a= chi_max, c=beta_crit

    p0 = [max(chi_vals), -100, beta_vals[np.argmax(chi_vals)]]
    parametri,covarianza=curve_fit(poly,beta_vals_fit,chi_vals_fit,p0=p0,sigma=err_chi_vals_fit,absolute_sigma=True)
    chi_max,b,beta_crit=parametri
    err_chi_max,err_b,err_beta_crit=np.sqrt(np.diag(covarianza))  # errori casuali sui parametri dati dal fit. 
    chi_max_vals.append(chi_max)

    with open(f".\opt_par_results\opt_par_L{dim}.txt", "a") as f:
        print(f"{plot_range[j].size}     {chi_max}    {beta_crit}  {b}  {err_chi_max}   {err_beta_crit}    {err_b}\n", file=f)
    # GLI ERRORI SISTEMATICI SUI PARAMETRI VANNO CALCOLATI CONSIDERANDO LA VARIAZIONE DEI VALORI DEI PARAMETRI AL CAMBIARE DEL FIT RANGE (BETA)

    # PLOT DEL FIT
    x_fit=np.linspace(beta_vals_fit.min(), beta_vals_fit.max(), 300)
    y=poly(x_fit,*parametri)
    plt.errorbar(beta_vals,chi_vals,yerr=err_chi_vals,fmt='o',capsize=3,markersize=3,label="Dati",zorder=1)
    plt.plot(x_fit,y,'r-',label="Fit",linewidth=2,zorder=2)
    plt.legend()
    plt.title(r"Fit di $\chi'$ per"f" L={L}")
    plt.xlabel(r"$\beta$")
    plt.ylabel(r"$\chi'$")
    plt.show()

    # PLOT RESIDUI
    y_fit=poly(beta_vals_fit,*parametri)
    residui=y_fit-chi_vals_fit
    plt.scatter(beta_vals_fit,residui,s=15)
    plt.xlabel(r"$\beta$")
    plt.ylabel("Residui")
    plt.title(f"L={L}")
    plt.show()

    # CHI QUADRO
    N_data=len(chi_vals_fit)
    N_param=len(parametri)
    chi_quadro=np.sum((residui/err_chi_vals_fit)**2)
    chi_quadro_atteso=N_data-N_param
    chi_quadro_ridotto=chi_quadro/chi_quadro_atteso
    print("chi_quadro =",chi_quadro)
    print("chi quadro atteso =",chi_quadro_atteso)
    print("chi quadro ridotto =",chi_quadro_ridotto)

# PARAMETRI ED ERRORI
print("beta_pk = ",beta_crit)
print("err casuale beta_pk = ",err_beta_crit)
print("chi_max = ",chi_max)
print("err casuale chi_max = ",err_chi_max)

p_value = 1 - chi2.cdf(chi_quadro, chi_quadro_atteso)
print("p valore =",p_value)