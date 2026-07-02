import matplotlib.pyplot as plt
import numpy as np
import pickle

'''
plotta le variabili dal file osservabili.pkl
'''

dim=[20,40,60,80,100,120,140,160]

# CARICAMENTO DATI
with open(".\osservabili_new.pkl", "rb") as f:
    data = pickle.load(f)

chi=data["chi"]
err_chi=data["err_chi"]
c=data["c"]
magnetizzazioni_media=data["magnetizzazioni_media"]
magnetizzazioni_abs_media=data["magnetizzazioni_abs_media"]
err_magnetizzazioni_media=data["err_magnetizzazioni_media"]
err_magnetizzazioni_abs_media=data["err_magnetizzazioni_abs_media"]

# GRAFICI

beta_peak=[]      # array delle beta dei picchi

# Suscettività
for L in dim:
    beta_vals=sorted(chi[L].keys()) # ordina i beta in modo crescente
    chi_vals=[chi[L][beta]/100 for beta in beta_vals] # legge le chi per i valori di beta precedentemente ordinati 
    err_chi_vals=[err_chi[L][beta]/100 for beta in beta_vals]   #   legge gli errori associati alla chi in L a temperatura beta
    plt.errorbar(beta_vals,chi_vals,yerr=err_chi_vals,fmt='o',capsize=3,markersize=2,label=f"L={L}")

    beta_max = max(chi[L], key=lambda beta: chi[L][beta])
    beta_peak.append(beta_max)
    
#plt.ylim(0, 0.5)       #manual zooming upon interested curve
plt.xlabel(r"$\beta$")
plt.ylabel(r"$\chi'/10^2$")
#plt.xlim(0.431,0.44)
plt.legend()
plt.show()

# Calore specifico
for L in dim:
    beta_vals=sorted(c[L].keys())
    c_vals=[c[L][beta] for beta in beta_vals]
    plt.scatter(beta_vals,c_vals,label=f"L={L}",s=10)

plt.xlabel(r"$\beta$")
plt.ylabel("C")
plt.legend()
plt.show()

# Magnetizzazione media
for L in dim:
    beta_vals=sorted(magnetizzazioni_media[L].keys())
    m_vals=[1e4*magnetizzazioni_media[L][beta] for beta in beta_vals] 
    err_vals=[1e4*err_magnetizzazioni_media[L][beta] for beta in beta_vals]
    plt.errorbar(beta_vals,m_vals,yerr=err_vals,fmt='o',capsize=3,markersize=4,label=f"L={L}") 
    
plt.xlabel(r"$\beta$")
plt.ylabel(r"$\langle m \rangle \cdot 10^4$")
plt.legend()
plt.show()

# Magnetizzazione assoluta media
for L in dim:
    beta_vals=sorted(magnetizzazioni_abs_media[L].keys())
    m_abs_vals=[magnetizzazioni_abs_media[L][beta] for beta in beta_vals] 
    err_vals=[err_magnetizzazioni_abs_media[L][beta] for beta in beta_vals]
    plt.errorbar(beta_vals,m_abs_vals,yerr=err_vals,fmt='o',capsize=3,markersize=3,label=f"L={L}") 
    
plt.xlabel(r"$\beta$")
plt.ylabel(r"$\langle |m| \rangle$")
plt.legend()
plt.show()

print(f"{beta_peak}")