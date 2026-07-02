import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import pickle
import numpy as np
from scipy.stats import chi2

from dataclasses import dataclass

@dataclass
class ising_range:
    LATTICE_SIZE: int
    beta_min: float
    beta_max: float
    beta_peak: float
    step: float

L20=ising_range(20, 0.416, 0.429, 0.41999999999999954, 0.0001)    
L40=ising_range(40, 0.4254, 0.4375, 0.4306999999999994, 0.0001)
L60=ising_range(60, 0.431 , 0.4365, 0.43419999999999964, 0.0001)
L80=ising_range(80, 0.433 ,0.439, 0.4355999999999997, 0.0001)
L100=ising_range(100, 0.434, 0.439, 0.4365999999999997, 0.0001)
L120=ising_range(120, 0.436, 0.439, 0.43739999999999984, 0.0001)
L140=ising_range(140, 0.4365, 0.440, 0.43769999999999987, 0.0001)
L160=ising_range(160, 0.435, 0.440, 0.43819999999999965, 0.0001)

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

#definisco il generico vettore del range completo
range_struct=np.array([L20, L40, L60, L80, L100, L120, L140, L160])
#seleziono la grandezza su cui voglio fare l'analisi dell'intervallo
dim=7       #ad ed. [1] equivale a L=40
upper_X2=1.05       #upper limit to good X2
lower_X2=0.95
min_accept_ndof=18      #lower limit for ndof
max_cut=60      #numero massimo delle iterazioni di taglio del range (combinazioni di range = max_cut**2)
                #più è alto, più è antisimmetrico il range, trova più combinazioni
                #abbassalo se ci sono troppe ripetizioni di range simili e X2 simili
                #alzalo se vuoi più precisione
max_accept_asymm=1        #must be positive (in units of steps):
                            #max difference between left range and right range respect to beta_peak

L=range_struct[dim].LATTICE_SIZE
chi_max_vals=[]

# CARICAMENTO DATI
with open(".\osservabili_new.pkl", "rb") as f:
    data = pickle.load(f)

#estrae gli array di dati dal dizionario
chi=data["chi"]
err_chi=data["err_chi"]
c=data["c"]
magnetizzazioni_media=data["magnetizzazioni_media"]
magnetizzazioni_abs_media=data["magnetizzazioni_abs_media"]
err_magnetizzazioni_media=data["err_magnetizzazioni_media"]
err_magnetizzazioni_abs_media=data["err_magnetizzazioni_abs_media"]

#definisco funzione di fitting
def poly(x,a,b,c):
    return a+b*(x-c)**2  # a= chi_max, c=beta_crit

#collego il dizionario al generico array, così da poter controllare quali
#valori prenderò quando poi taglio i punti estremali
filename= f".\X2_range\L{L}_all_ranges_tab.txt"    #nome del file in cui stamperò

beta_vals=np.array(sorted(chi[L].keys()))  # valori x
for i in range(num_outliers):
    if L==outlier_points[i].outliers_L: beta_vals = beta_vals[beta_vals != outlier_points[i].outliers_beta]     #remove eventual outliers

chi_vals=np.array([chi[L][beta] for beta in beta_vals])  # valori y
err_chi_vals=np.array([err_chi[L][beta] for beta in beta_vals]) # errori su y

with open(filename, "w") as f:  # Open the file in write mode
    print(f"#\tfilters: {lower_X2}< X2_rid <{upper_X2} \t with min {min_accept_ndof} ndof\n#\tinclude peak at {range_struct[dim].beta_peak} with max {max_cut} left/right cuts, max asymmetry {max_accept_asymm}", file=f)
    #print(f"#removed beta outliers: {outlier_points[2]}", file=f)
    print(f"\n\n#X2/ndof          X2_rid_fluct             range beta         pvalue\n", file=f)  # header
    

    #faccio variare il RANGE DI FITTING, calcolando le possibili combinazioni di step
    for i in range(max_cut):
        #print("_"*20, file=f)               #aiuta a vedere le ripetizioni e settare max_cut
        for j in range(max_cut):
            lower_bound_beta=range_struct[dim].beta_min + i*range_struct[dim].step
            upper_bound_beta=range_struct[dim].beta_max - j*range_struct[dim].step
            if upper_bound_beta <= lower_bound_beta: break   #controllo di intersezione bound
            mask=(beta_vals>=lower_bound_beta)&(beta_vals<=upper_bound_beta) #definisco l'intervallo in cui cercare
            beta_vals_fit=beta_vals[mask]
            chi_vals_fit=chi_vals[mask]
            if len(chi_vals_fit)<1: break
            err_chi_vals_fit=err_chi_vals[mask]

            p0 = [max(chi_vals), -100, beta_vals[np.argmax(chi_vals)]]
            try:
                parametri,covarianza=curve_fit(poly,beta_vals_fit,chi_vals_fit,p0=p0,sigma=err_chi_vals_fit,absolute_sigma=True)
                chi_max,b,beta_crit=parametri
                err_chi_max,err_b,err_beta_crit=np.sqrt(np.diag(covarianza))  # errori casuali sui parametri dati dal fit. 
                chi_max_vals.append(chi_max)

                # GLI ERRORI SISTEMATICI SUI PARAMETRI VANNO CALCOLATI CONSIDERANDO
                # LA VARIAZIONE DEI VALORI DEI PARAMETRI AL CAMBIARE DEL FIT RANGE (BETA)
                #INSERT FIRST PLOT LINES!!!!!!!!!!!!!!! (later, for visual plot)

                # PLOT RESIDUI
                y_fit=poly(beta_vals_fit,*parametri)
                residui=y_fit-chi_vals_fit

                #INSERTING SECOND PLOT LINES!!!!!!!11 (later, for visual plot)

                # CHI QUADRO
                X2=np.sum((residui/err_chi_vals_fit)**2)
                ndof=len(chi_vals_fit)-len(parametri)
                if ndof<=0: break
                try:
                    X2_rid=X2/ndof
                    X2_rid_fluct=np.sqrt(2/ndof)
                except (RuntimeWarning, ZeroDivisionError):  #finds a division by zero
                    break
                
                pvalue=1-chi2.cdf(X2, ndof)

                #richiedo che il picco sia interno al range
                if (lower_bound_beta<=range_struct[dim].beta_peak)&(upper_bound_beta>=range_struct[dim].beta_peak):
                    asymmetry=(range_struct[dim].beta_peak-(lower_bound_beta+upper_bound_beta)/2)*1000
                    #implemento dei filtri per valori accettabili
                    if (X2_rid<=upper_X2)&(X2_rid>=lower_X2)&(ndof>=min_accept_ndof)&(np.abs(asymmetry)<=max_accept_asymm):
                        print(f"{X2_rid:.4f},           {X2_rid_fluct},         {lower_bound_beta:.4f},      {upper_bound_beta:.4f},           {pvalue}", file=f)
            except (RuntimeError, ValueError, TypeError):  # curve_fit fails to converge
                continue  # skip this fit and move on
            
#ISSUE: CONCEPTUAL
    #CERTO, I RANGE SIMMETRICI SONO BELLISSIMI, MA SIAMO SICURI CHE SIA DAVVERO NECESSARIO?
    #IL FIT VERREBBE MEGLIO SE NON CI ACCANISSIMO CON LA SIMMETRIA
    #free the asymmetry! free the skewness!

''' 

PARAMETRI ED ERRORI
#print("beta_pk = ",beta_crit)
#print("err casuale beta_pk = ",err_beta_crit)
#print("chi_max = ",chi_max)
#print("err casuale chi_max = ",err_chi_max)

#p_value = 1 - chi2.cdf(chi_quadro, chi_quadro_atteso)
#print("p valore =",p_value)

# FIRST PLOT LINES
x_fit=np.linspace(beta_vals_fit.min(), beta_vals_fit.max(), 300)
y=poly(x_fit,*parametri)
plt.errorbar(beta_vals,chi_vals,yerr=err_chi_vals,fmt='o',capsize=3,markersize=3,label="Dati",zorder=1)
plt.plot(x_fit,y,'r-',label="Fit",linewidth=2,zorder=2)
plt.legend()
plt.title(r"Fit di $\chi'$ per"f" L={L}")
plt.xlabel(r"$\beta$")
plt.ylabel(r"$\chi'$")
plt.show()'''


'''SECOND PLOT LINES
plt.scatter(beta_vals_fit,residui,s=15)
plt.xlabel(r"$\beta$")
plt.ylabel("Residui")
plt.title(f"L={L}")
plt.show()
'''