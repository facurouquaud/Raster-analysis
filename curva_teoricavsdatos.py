import numpy as np
import matplotlib.pyplot as plt

# ── Curva teórica ─────────────────────────────────────────────────
x_teoria = np.load(r"C:\Users\Luis1\Downloads\N_array.npy")
y_teoria  = np.load(r"C:\Users\Luis1\Downloads\rastmax_sigma_vs_n_L_600_fwhm_300_SBR_19_av_sigma_array.npy")

# ── Datos experimentales ──────────────────────────────────────────
rep_data = {
     260: {'N': [ 282,  288,  220], 'std': [ 8.85,  9.90, 10.80]},
     500: {'N': [ 551,  647,  478], 'std': [ 7.50,  6.42,  7.25]},
    1000: {'N': [ 990,  895, 1036], 'std': [ 5.89,  6.20,  6.18]},
    1500: {'N': [1589, 1699, 1509], 'std': [ 6.30,  4.69,  6.09]},
    2000: {'N': [1792, 1890, 2162], 'std': [ 4.00,  4.90,  4.24]},
    2500: {'N': [2689, 2667, 2350], 'std': [ 3.20,  3.90,  4.09]},
}

N_mean, N_err, std_mean, std_err = [], [], [], []
for v in rep_data.values():
    N_arr   = np.array(v['N'],   dtype=float)
    std_arr = np.array(v['std'], dtype=float)
    N_mean.append(np.mean(N_arr))
    N_err.append(np.std(N_arr,   ddof=1) if len(N_arr) > 1 else 0)
    std_mean.append(np.mean(std_arr))
    std_err.append(np.std(std_arr, ddof=1) if len(std_arr) > 1 else 0)

N_mean, N_err     = np.array(N_mean),   np.array(N_err)
std_mean, std_err = np.array(std_mean), np.array(std_err)

# ── Plot ──────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 5))

ax.plot(x_teoria, y_teoria, label='Teórico (RASTMAX)', color='steelblue', lw=2)
ax.errorbar(N_mean, std_mean,
            xerr=N_err, yerr=std_err,
            fmt='o', color='tomato', capsize=4, capthick=1.5,
            elinewidth=1.5, markersize=6, zorder=5,
            label='Experimental (media ± std)')

ax.set_xlabel('N (fotones)')
ax.set_ylabel('std 2D mín (nm)')
ax.set_title('RASTMAX — std 2D vs N')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
#%%
# ── Curva teórica RASTED ──────────────────────────────────────────
import numpy as np
import matplotlib.pyplot as plt

# ── Curva teórica RASTED ──────────────────────────────────────────
x_teoria = np.load(r"C:\Users\Luis1\Downloads\rast\N_array.npy")
y_teoria  = np.load(r"C:\Users\Luis1\Downloads\rast\rasted_sigma_vs_n_L_200_fwhm_100_SBR_23_av_sigma_array.npy")

# ── Datos experimentales RASTED ───────────────────────────────────
# N=200 y N=500 tienen múltiples rondas → combinadas en un solo grupo
rasted = {
    
     150: {'N': [ 175,  144,  142],
           'std': [4.60, 4.60, 4.55]},
     200: {'N': [   223,  228,  170],
           'std': [ 4.70, 4.20, 4.23]},
     300: {'N': [ 311,  324,  272],
           'std': [3.55, 4.20, 3.85]},
     400: {'N': [323,432,477],
           'std': [3.7,2.9,3.8]},
     500: {'N': [ 554,  520,  432],
           'std': [3.9, 2.70, 2.91]},
     600: {'N': [ 660,  539,  570],
           'std': [2.32, 3.30, 2.80 ]},
     
   }

N_mean, N_err, std_mean, std_err = [], [], [], []
for v in rasted.values():
    Na = np.array(v['N'],   dtype=float)
    sa = np.array(v['std'], dtype=float)
    N_mean.append(np.mean(Na));   N_err.append(np.std(Na,   ddof=1) if len(Na) > 1 else 0)
    std_mean.append(np.mean(sa)); std_err.append(np.std(sa, ddof=1) if len(sa) > 1 else 0)

N_mean, N_err     = np.array(N_mean),   np.array(N_err)
std_mean, std_err = np.array(std_mean), np.array(std_err)

# ── Plot ──────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 5))

ax.plot(x_teoria, y_teoria, color='seagreen', lw=2, label='Teórico (RASTED)')
ax.errorbar(N_mean, std_mean, xerr=N_err, yerr=std_err,
            fmt='s', color='seagreen', capsize=4, capthick=1.5,
            elinewidth=1.5, markersize=6, zorder=5,
            markerfacecolor='white', markeredgewidth=1.8,
            label='RASTED exp. (media ± std)')

ax.set_xlabel('N (fotones)')
ax.set_ylabel('std 2D mín (nm)')
ax.set_title('RASTED — std 2D vs N')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

#%%
import numpy as np
import matplotlib.pyplot as plt

# ── Curva teórica RASTMIN (SBR=28) ───────────────────────────────
x_teoria = np.load(r"C:\Users\Luis1\Downloads\rast\rastmin_N_array.npy")
y_teoria  = np.load(r"C:\Users\Luis1\Downloads\rast\rastmin_sigma_vs_n_L_100_fwhm_350_SBR_13_av_sigma_array.npy")

# ── Datos experimentales RASTMIN ──────────────────────────────────
rastmin = {
     200: {'N': [ 127,  138,  148], 'std': [5.09, 6.30, 5.6]},
     300: {'N': [ 359,  315,  316], 'std': [3.90, 3.70, 4.20]},
     500: {'N': [ 457,  489,  528], 'std': [3.10, 2.90, 2.50]},
    1000: {'N': [1009, 1112],       'std': [2.10, 2.70]},   # 2 reps completas
    1500: {'N': [1358, 1215, 1759], 'std': [1.65, 1.80, 1.70]},
    2500: {'N': [3500, 2200, 2804], 'std': [1.20, 1.50, 1.20]},
}

N_mean, N_err, std_mean, std_err = [], [], [], []
for v in rastmin.values():
    Na = np.array(v['N'],   dtype=float)
    sa = np.array(v['std'], dtype=float)
    N_mean.append(np.mean(Na));   N_err.append(np.std(Na,   ddof=1) if len(Na) > 1 else 0)
    std_mean.append(np.mean(sa)); std_err.append(np.std(sa, ddof=1) if len(sa) > 1 else 0)

N_mean, N_err     = np.array(N_mean),   np.array(N_err)
std_mean, std_err = np.array(std_mean), np.array(std_err)

# ── Plot ──────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 5))

ax.plot(x_teoria, y_teoria, color='steelblue', lw=2, label='Teórico (RASTMIN)')
ax.errorbar(N_mean, std_mean, xerr=N_err, yerr=std_err,
            fmt='o', color='steelblue', capsize=4, capthick=1.5,
            elinewidth=1.5, markersize=6, zorder=5,
            markerfacecolor='white', markeredgewidth=1.8,
            label='RASTMIN exp. (media ± std)')

ax.set_xlabel('N (fotones)')
ax.set_ylabel('std 2D mín (nm)')
ax.set_title('RASTMIN — std 2D vs N')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()
#%%
import numpy as np
import matplotlib.pyplot as plt

# ── Curva teórica RASTMIN ─────────────────────────────────────────
x_teoria = np.load(r"C:\Users\Luis1\Downloads\rast\rastmin_N_array.npy")
y_CRB    = np.load(r"C:\Users\Luis1\Downloads\rast\rastmin_sigma_vs_n_L_100_SBR_13_av_sigma_array.npy")

# ── Banda de estabilización ───────────────────────────────────────
sigma_stab = 1.5   # nm — ajustar si cambia
y_total    = np.sqrt(y_CRB**2 + sigma_stab**2)

# ── Datos experimentales RASTMIN ──────────────────────────────────
rastmin = {
     200: {'N': [ 127,  138,  148], 'std': [5.09, 6.30, 5.6]},
     300: {'N': [ 359,  315,  316], 'std': [3.90, 3.70, 4.20]},
     500: {'N': [ 457,  489,  528], 'std': [3.10, 2.90, 2.50]},
    1000: {'N': [1009, 1112],       'std': [2.10, 2.70]},   # 2 reps completas
    1500: {'N': [1358, 1215, 1759], 'std': [1.65, 1.80, 1.70]},
    2500: {'N': [3500, 2200, 2804], 'std': [1.20, 1.50, 1.20]},
}

N_mean, N_err, std_mean, std_err = [], [], [], []
for v in rastmin.values():
    Na = np.array(v['N'],   dtype=float)
    sa = np.array(v['std'], dtype=float)
    N_mean.append(np.mean(Na));   N_err.append(np.std(Na,   ddof=1) if len(Na) > 1 else 0)
    std_mean.append(np.mean(sa)); std_err.append(np.std(sa, ddof=1) if len(sa) > 1 else 0)

N_mean, N_err     = np.array(N_mean),   np.array(N_err)
std_mean, std_err = np.array(std_mean), np.array(std_err)

# ── Plot ──────────────────────────────────────────────────────────
fig, ax = plt.subplots(figsize=(7, 5))

# Banda σ_CRB → σ_total
ax.fill_between(x_teoria, y_CRB, y_total,
                color='steelblue', alpha=0.2,
                label=f'σ_stab = {sigma_stab} nm')

# Curva σ_CRB
ax.plot(x_teoria, y_CRB,   color='steelblue', lw=2, label='σ_CRB (RASTMIN)')

# Curva σ_total
ax.plot(x_teoria, y_total, color='steelblue', lw=1.5, ls='--',
        label='σ_total = √(σ_CRB² + σ_stab²)')

# Datos experimentales
ax.errorbar(N_mean, std_mean, xerr=N_err, yerr=std_err,
            fmt='o', color='steelblue', capsize=4, capthick=1.5,
            elinewidth=1.5, markersize=6, zorder=5,
            markerfacecolor='white', markeredgewidth=1.8,
            label='RASTMIN exp. (media ± std)')

ax.set_xlabel('N (fotones)')
ax.set_ylabel('std 2D mín (nm)')
ax.set_title('RASTMIN — std 2D vs N')
ax.legend()
ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()