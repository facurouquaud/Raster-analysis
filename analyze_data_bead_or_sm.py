#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Sun Mar 14 17:30:14 2021

@author: Luciano A. Masullo

Script to analyze an experiment of a SM or a fluorescent bead being localized
sequentially. It is useful for calibration measurements to test CRB. It could 
be used for tracking as well.

Input: experimental PSF (averaged image), n_array stack
Output: localizations and 2D histogram

"""
"""
Created on May 2023

@author: Florencia Edorna

Trabaje sobre la versatilidad del codigo para simular el rastreo con un minimo (RASTMIN)
o con un maximo (RASTMAX).

Agregue que se genere un TXT con los resultados y parametros relevantes de la simulación efectuada. 

Agregue el grafico de std_x_array y std_y_array para filtrar los datos y tomar una ventana de frames que minimice el desvio estandar. 

"""


# import os 
# path = os.getcwd() # get current directory 
# wdir = os.path.abspath(os.path.join(path, os.pardir)) # gets parent directory 
# os.chdir(wdir)
import sys
import os
path = os.getcwd() # get current directory 
wdir = os.path.abspath(os.path.join(path, os.pardir)) # gets parent directory 
os.chdir(wdir)
# Asegura que el directorio del script esté en sys.path
script_dir = os.path.dirname(os.path.abspath(__file__))
if script_dir not in sys.path:
    sys.path.append(script_dir)

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from skimage import io
import tools.colormaps as cmaps
import tools.tools_analysis as tools_an
import time
from datetime import datetime

plt.close('all')





#%% Define experimental parameters 
# SBR = 20
# L = 600 # in nm #600
# K = 6 # total number of excitations is K^2 (this is a different notation than original or p minflux)
# roi = 600 # in nm , it's the search area, could be different than L  #600
# large_fov = 300 # in nm, it's the area of interest of the PSF, such that roi_max <= large_fov - 2L

# # input the experimental pixel value of the PSF
# px_exp = 10 # in nm 

# # experimental pixel value for the fit
# px_fit = 1 # in nm

# # experimental value for the p_array
# px_p = 1 # in nm

# # minimum number of photons N per localizations, less than N_min are discarded
# N_min = 100
# window = 20# El valor de la ventana se toma en función de cuantos frames queremos informar. Si queremos verlo sin filtro window = # frame

# # init and end frame to crop the acq data if desired (0, None) for no cropping
# initial_frame = 0
# end_frame = 50



#(rastmin) 

SBR = 13
L = 100 # in nm #600
K = 6 # total number of excitations is K^2 (this is a different notation than original or p minflux)
roi = 100 # in nm , it's the search area, could be different than L  #600
large_fov = 300 # in nm, it's the area of interest of the PSF, such that roi_max <= large_fov - 2L

# input the experimental pixel value of the PSF
px_exp = 10 # in nm 

# experimental pixel value for the fit
px_fit = 1 # in nm

# experimental value for the p_array
px_p = 1 # in nm

# minimum number of photons N per localizations, less than N_min are discarded
N_min = 100
window = 10# El valor de la ventana se toma en función de cuantos frames queremos informar. Si queremos verlo sin filtro window = # frame

# init and end frame to crop the acq data if desired (0, None) for no cropping
initial_frame = 0
end_frame = 50



#%% Folders
# Select data folder
data_folder = r"C:\Users\Luis1\Downloads\Rast"
#data_day_folder = "\\021126"
data_day_folder = "\\021216"

# PSF
psf_filename = r'/AVG-PSF.tif' 
# n stack
# %%
n_stack = "\\RASTMIN_L100nm_dwt4ms_6x6_2_200frames.msr - NI PCIe6353 #0 {7}"

n_stack_filename = n_stack + '.tif'

save_data = True

#Cambiar segun la PSF
psf_type = 'full doughnut' 
#psf_type = 'paraboloid'

# Create results folder
sub_folder = data_folder + data_day_folder + r'/Resultados'
results_folder = sub_folder + n_stack

try:
    os.mkdir(sub_folder)
except OSError:
    print ("Creation of the directory %s failed" % path)
else:
    print ("Successfully created the directory %s " % path)


try:
    os.mkdir(results_folder)
except OSError:
    print ("Creation of the directory %s failed" % path)
else:
    print ("Successfully created the directory %s " % path)

    
#%% PSF load 

# open tiff stack with exp psf

filename = data_folder + data_day_folder + psf_filename 
psffile = filename
im = io.imread(psffile)
imarray = np.array(im)
psf_exp = imarray.astype(float)

# plot experimental PSF

size_nm = np.size(psf_exp, axis=0) * px_exp
extent = [0, size_nm, 0, size_nm]

fig, ax = plt.subplots()
psfexpfig = ax.imshow(psf_exp, interpolation='None', cmap=cmaps.parula, extent=extent, vmax=np.max(psf_exp), vmin=np.min(psf_exp))
ax.set_title('Experimental PSF')
ax.set_ylabel('y (nm)')
ax.set_xlabel('x (nm)')
cbar = fig.colorbar(psfexpfig, ax=ax)
cbar.ax.set_ylabel('Counts')
figname = results_folder + '/1 - Experimental PSF.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1)
    
#%% PSF Fit
# fit the psf with a polynomial function (paraboloid-like, 4th degree)

# psf_exp = psf_exp - 1.7
popt, pcov, psf_fit, xx_fit, yy_fit = tools_an.psf_fit(psf_exp, px_exp, px_fit)

# popt, pcov, psf_fit, xx_fit, yy_fit = tools_an.psf_fit(psf_exp, px_exp, px_fit, pol_order, fit_type='full doughnut')


psf_params = popt[2:] # take all coefficients except the center

# plot fitted PSF

fig, ax = plt.subplots()
psffitfig = ax.imshow(psf_fit, interpolation='None', cmap=cmaps.parula, extent=extent, vmax=np.max(psf_exp), vmin=np.min(psf_exp))
ax.set_ylabel('y (nm)')
ax.set_xlabel('x (nm)')
ax.set_title('PSF fit.pdf')
cbar = fig.colorbar(psffitfig, ax=ax)
cbar.ax.set_ylabel('Counts')
figname = results_folder + '/2 - PSF fit.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 

#%% Position of the PSF center

# min for full doughnut, max for paraboloid
   
if psf_type == 'paraboloid':          
    ind = np.unravel_index(np.argmax(psf_fit), psf_fit.shape)
    pos = tools_an.index_to_space(ind, size_nm, px_fit)

# if psf_type == 'full doughnut':
#     ind = np.unravel_index(np.argmin(psf_fit), psf_fit.shape)
#     pos = tools_an.index_to_space(ind, size_nm, px_fit)

if psf_type== 'full doughnut':
    aux_size = psf_fit.shape[0]
    central_area = 200 # Obliga a buscar el minimo en el centro de la PSF dona, descartando los bordes. 
    psf_reduced = psf_fit[int(aux_size/2-central_area/2):int(aux_size/2+central_area/2),
                              int(aux_size/2-central_area/2):int(aux_size/2+central_area/2)]
        
    ind_min = np.unravel_index(np.argmin(psf_reduced), psf_reduced.shape)
    pos = tools_an.index_to_space(ind_min, central_area, px_fit) + np.array([aux_size/2-central_area/2, aux_size/2-central_area/2]) 

    
# minimum (green)
ax.scatter(pos[0], pos[1], c='#00ff00', edgecolor='k')
# (x0, y0) from the fit 
x0, y0 = popt[0], popt[1]          
ax.scatter(x0, y0, c='#e377c2', edgecolor='k')
    

#%% Plot 1D cuts

fig, ((ax1, ax2), (ax3, ax4)) = plt.subplots(2, 2)

px_fit = 1
xx_fit = np.arange(0, size_nm, px_fit)
yy_fit = np.arange(0, size_nm, px_fit)
xx_exp = np.arange(0, size_nm, px_exp)
yy_exp = np.arange(0, size_nm, px_exp)

x_cut_fit = psf_fit[int(np.shape(psf_fit)[0]/2), :]
x_cut_exp = psf_exp[int(np.shape(psf_exp)[0]/2), :]

y_cut_fit = psf_fit[:, int(np.shape(psf_fit)[0]/2)][::-1]
y_cut_exp = psf_exp[:, int(np.shape(psf_exp)[0]/2)][::-1]

diag_cut_fit = psf_fit.diagonal()
diag_cut_exp = psf_exp.diagonal()

antidiag_cut_fit = np.flipud(psf_fit).diagonal()
antidiag_cut_exp = np.flipud(psf_exp).diagonal()

xx_diag_fit = np.linspace(0, size_nm * np.sqrt(2), int(size_nm/px_fit))
xx_diag_exp = np.linspace(0, size_nm * np.sqrt(2), int(size_nm/px_exp))

ax1.plot(xx_fit, x_cut_fit)
ax1.plot(xx_exp, x_cut_exp)
ax2.plot(yy_fit, y_cut_fit)
ax2.plot(yy_exp, y_cut_exp)
ax3.plot(xx_diag_fit, diag_cut_fit)
ax3.plot(xx_diag_exp, diag_cut_exp)
ax4.plot(xx_diag_fit, antidiag_cut_fit)
ax4.plot(xx_diag_exp, antidiag_cut_exp)
ax.set_title('Fitted PSF - 1D cuts.pdf')
ax1.set(xlabel='x (nm)', ylabel='Intensity')
ax2.set(xlabel='y (nm)', ylabel='Intensity')
ax3.set(xlabel='diag1 (nm)', ylabel='Intensity')
ax4.set(xlabel='diag2 (nm)', ylabel='Intensity')
    
plt.tight_layout()

figname = results_folder + '/2 b - Fitted PSF - 1D cuts.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 

#%% Define extended FOV centered on the PSF minimum
# This FOV will in turn limit the maximum possible ROI chosen, max_ROI = large_fov - 2L.

# calculate vector needed to go from (x0, y0) of the fit to the actual position of the minimum     
correction_vec = pos - np.array([popt[0], popt[1]])

x_large = np.arange(0, large_fov)
y_large = np.arange(0, large_fov)[::-1]
xx_large, yy_large = np.meshgrid(x_large, y_large)

corrected_center = np.array([large_fov/2, large_fov/2]) - correction_vec
params = np.append(corrected_center, psf_params)

psf = tools_an.poly_func_doughnut((xx_large, yy_large), *params).reshape((np.size(x_large), np.size(y_large)))
# tools_an.poly_func((xx_large, yy_large), *params).reshape((np.size(x_large), np.size(y_large)))

fig, ax = plt.subplots()

maxROI = Rectangle((L, L), large_fov - 2*L, large_fov - 2*L, fill=None, ls='--', alpha=1, label='L')
ax.add_patch(maxROI)

chosenROI = Rectangle((large_fov/2 - roi/2, large_fov/2 - roi/2), roi, roi, fill=None, ls='-', alpha=1, label='roi')
ax.add_patch(chosenROI)

Lrectangle = Rectangle((large_fov/2 - L/2, large_fov/2 - L/2), L, L, fill=None, ls='-.', alpha=1, label='FOV')
ax.add_patch(Lrectangle)

psffitfig = ax.imshow(psf, interpolation='None', cmap=cmaps.parula, extent=extent, vmax=np.max(psf_exp), vmin=np.min(psf_exp))
ax.set_title('PSF fov and max ROI')
ax.set_ylabel('y (nm)')
ax.set_xlabel('x (nm)')
ax.legend()
cbar = fig.colorbar(psffitfig, ax=ax)
cbar.ax.set_ylabel('Counts')

#%% Create array of expositions 

x_exc = np.arange(0, K) * L/K + (L/K)/2
y_exc = np.arange(0, K)[::-1] * L/K + (L/K)/2

# y_exc is reversed to match cartesian convention, (L/K)/2 is added to place the excitation position in the center of the step (px in acquired image)
# i.e. [  10.  30.  50.  70.  90. 110.] for a L = 120 nm configuration

xx_exc, yy_exc = np.meshgrid(x_exc, y_exc)

plt.figure('Excitation positions')
plt.plot(xx_exc, yy_exc, 'ko')
plt.title('Excitation positions')
plt.gca().set_aspect('equal', adjustable='box')

figname = results_folder + '/3 - Excitation positions.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 

#%% Create array of psfs (copies of the same psf, displaced) and array of p

p_array, psf_array = tools_an.generate_p_array(psf_params, correction_vec, xx_exc, yy_exc, L, roi, SBR, px_p, psf_type='full doughnut')


fig, ax = plt.subplots(K, K)
for i in range(K):
    for j in range(K):
        ax[i, j].imshow(psf_array[i, j])
        ax[i, j].axis('off')
plt.axis('off')       
figname = results_folder + '/4 - Array of PSF.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1)  
        

fig, ax = plt.subplots(K, K)
for i in range(K):
    for j in range(K):
        ax[i, j].imshow(p_array[i, j])
        ax[i, j].axis('off')          
figname = results_folder + '/5 - Array of p.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 

#%% Data pre-analysis

# load n_array (exp image of K x K)

im = io.imread(data_folder + data_day_folder + n_stack_filename)
imarray = np.array(im)
n_array_stack = imarray.astype(np.int64)

# if desired, manually discard initial frames, [0:] -> no frames discarded

n_array_stack = n_array_stack[initial_frame:end_frame]

#%% Localization analysis
    
# calculate localizations and N total photons for each measurement
    
r0_array = np.zeros((n_array_stack.shape[0], 2))
N = np.zeros(n_array_stack.shape[0])
fail_counter = 0
size = p_array.shape[2]
likelihood_array = np.zeros((n_array_stack.shape[0], size, size))


for i in range(n_array_stack.shape[0]):
    indrec, pos_estimator, likelihood = tools_an.mle_rastmin(n_array_stack[i], p_array, SBR) # Eq (7) of "A common framework for single-molecule localization using sequential structured illumination"
    r0_array[i, :] = pos_estimator
    N[i] = np.sum(n_array_stack[i])
    likelihood_array[i] = likelihood
    
    
    # filter false localizations

    if np.any(pos_estimator > roi-2) or np.any(pos_estimator < 2):
        print('Warning: failed localization')
        print('index of failed localization is', i)
        fail_counter += 1
        r0_array[i, :] = [np.nan, np.nan]

print('Frames efectivos: ', len(r0_array))
print('Failed localizations:', fail_counter)        

# r0_array
r0_array_raw = r0_array.copy() # make a copy of the "raw" r0_array to save 
r0_array = r0_array[N>N_min, :] # filter by photon number
r0_array = r0_array[~np.isnan(r0_array)] # filter false localizations
r0_array = r0_array.reshape(int(np.size(r0_array)/2), 2)
print('localizations', np.shape(r0_array)[0])
print('initial_frame', initial_frame)
print('end_frame', end_frame)

# Save likelihood_array
# if save_data:
#     tifffile.imwrite(results_folder + '/likelihood_array.tif', likelihood_array, dtype=np.float32)

# Plot N histogram  
plt.figure('7 - N histogram')
counts, *_  = plt.hist(N, bins=20)
plt.title('N histogram')
plt.text(np.mean(N), np.max(counts), 'N average = ' + str(np.around(np.mean(N), 1)))
figname = results_folder + '/7 - N histogram.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 
    
    
# Plot histograms for r0_array (X and Y separately)

# Histogram r0_X
# plt.figure('8 - r0_array X histogram')
# counts_x, *_ = plt.hist(r0_array[:, 0], bins=20)
# plt.title('r0_array X histogram')
# plt.text(np.mean(r0_array[:, 0]), np.max(counts_x), 'r0_X average = ' + str(np.around(np.mean(r0_array[:, 0]), 1)))
# figname = results_folder + '/8 - r0_array X histogram.pdf'
# if save_data:
#     plt.savefig(figname, format='pdf')
#     time.sleep(.1) 

# # Histogram r0_Y
# plt.figure('9 - r0_array X histogram')
# counts_y, *_ = plt.hist(r0_array[:, 1], bins=20)
# plt.title('r0_array Y histogram')
# plt.text(np.mean(r0_array[:, 1]), np.max(counts_y), 'r0_Y average = ' + str(np.around(np.mean(r0_array[:, 1]), 1)))
# figname = results_folder + '/9 - r0_array Y histogram.pdf'
# if save_data:
#     plt.savefig(figname, format='pdf')
#     time.sleep(.1) 

#%% Plot results as scatter plot and 2D histogram

plt.figure('10 - Scatter plot')
plt.scatter(r0_array[:, 0], r0_array[:, 1])
plt.title('Scatter plot')
plt.xlim([0, roi])
plt.ylim([0, roi])
plt.xlabel('x (nm)')
plt.ylabel('y (nm)')
plt.gca().set_aspect('equal', adjustable='box')
figname = results_folder + '/10 - Scatter plot.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1)  


t = 2.7  # segundos por frame
tiempos = np.arange(len(r0_array[:, 0])) * t
plt.figure('11 - Scatter plot with time encoding', figsize=(7, 7))
plt.scatter(r0_array[:, 0], r0_array[:, 1], c=tiempos, cmap='rainbow')
# plt.title('Scatter plot with time encoding')
plt.xlim([0, 25])
plt.ylim([0, 25])
plt.xlabel('x (nm)')
plt.ylabel('y (nm)')
plt.grid()
plt.gca().set_aspect('equal', adjustable='box')
# color_bar = plt.colorbar(label = 'Time[s]')
# color_bar.solids.set(alpha = 1)
figname = results_folder + '/11 - Scatter plot with time encoding.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 


binsize = 3
bins = np.arange(0, roi+binsize, binsize)
plt.figure('12 - 2D histogram')
plt.hist2d(r0_array[:, 0], r0_array[:, 1], bins=bins)
plt.title('D histogram')
plt.xlim([0, roi])
plt.ylim([0, roi])
figname = results_folder + '/12 - 2D histogram.pdf'
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 


plt.figure('13 - x localization vs t', figsize=(8, 6))
plt.plot(tiempos, r0_array[:, 0])
plt.title('x localization vs t')
figname = results_folder + '/13 - x vs t.pdf'
plt.xlabel('Time (s)')
plt.ylabel('x (nm)')
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 


plt.figure('14 - y localization vs t', figsize=(8, 6))
plt.plot(tiempos, r0_array[:, 1])
plt.title('y localization vs t')
figname = results_folder + '/14 - y vs t.pdf'
plt.xlabel('Time (s)')
plt.ylabel('y (nm)')
if save_data:
    plt.savefig(figname, format='pdf')
    time.sleep(.1) 
    
# Data
Nmean = np.mean(N)
x_std = np.std(r0_array[:, 0])
y_std = np.std(r0_array[:, 1])
std_2d = np.sqrt(1 / 2) * np.sqrt(x_std**2 + y_std**2)
std_mean = np.mean(std_2d)

print('x std:', x_std)
print('y std:', y_std)
print('N mean:', round(Nmean))
print('Mean std 2D: ', std_mean)

#%% Filtrado por ventana de frames. 
# Obteniendo el min std, corregir los valores de initial_frame y end_frame para informar el mejor std de la medición

# Validar que window no sea mayor que el tamaño del array
if window > len(r0_array[:, 0]):
    raise ValueError("El tamaño de la ventana no puede ser mayor que el tamaño del array.")

N_crop = N[N>N_min] 

# Crear arrays para guardar los valores de std
std_x_array = np.zeros(len(r0_array[:, 0]) - window + 1)
std_y_array = np.zeros(len(r0_array[:, 0]) - window + 1)
N_mean_window = np.zeros(len(r0_array[:, 0]) - window + 1)


# Calcular los valores de desviación estándar
for i in range(len(r0_array[:, 0]) - window + 1):  # Limitar el índice para no salir del array
    std_x_array[i] = np.std(r0_array[i:window + i, 0])
    std_y_array[i] = np.std(r0_array[i:window + i, 1])
    N_mean_window[i] = np.mean(N_crop[i:window + i])
    
# Calcular los valores de desviación estándar
for i in range(len(r0_array[:, 0]) - window + 1):  # Limitar el índice para no salir del array
    std_x_array[i] = np.std(r0_array[i:window + i, 0])
    std_y_array[i] = np.std(r0_array[i:window + i, 1])

# Calcular std 2D y guardar todos los valores posibles
std_2d_array = np.sqrt(1 / 2) * np.sqrt(std_x_array**2 + std_y_array**2)

# Encontrar el mínimo de std y su índice
min_std_value = np.min(std_2d_array)
min_std_index = np.argmin(std_2d_array)
N_mean_window_final = N_mean_window[min_std_index]

print(f"Valor mínimo de std 2D para una ventana de {window}: {round(min_std_value, 3)}")
print(f"Valor medio de N para dicha ventana: {round(N_mean_window_final, 3)}")
print(f"Índice del mínimo std 2D: {min_std_index}")

# # Graficar los resultados
# fig, ax = plt.subplots(3, 1, figsize=(8, 10))

# ax[0].plot(std_x_array, '*-', label='σx')
# ax[0].set_title('σx')
# ax[0].set_ylabel('σ (nm)')
# ax[0].set_xlabel('Índice i')

# ax[1].plot(std_y_array, '*-', label='σy', color='orange')
# ax[1].set_title('σy')
# ax[1].set_ylabel('σ (nm)')
# ax[1].set_xlabel('Índice i')

# ax[2].plot(std_2d_array, '*-', label='σ 2D', color='green')
# ax[2].set_title('σ 2D')
# ax[2].set_ylabel('σ (nm)')
# ax[2].set_xlabel('Índice i')

# plt.tight_layout()
# plt.show()


#%% Save

save_param = np.array([SBR, L, K, roi, large_fov, px_exp])
std_data = np.array([std_mean])
Nmean_data = np.array([Nmean])

if save_data:
    data = open(results_folder + "/datos.txt","w") 
    data.write(str(datetime.now()))
    data.write("\n")
    data.write("\n")
    data.write('Analisis con archivo PSF: ')
    data.write(str(data_folder + data_day_folder + psf_filename))
    data.write("\n")
    data.write("\n")
    data.write('Datos N array stack: ')
    data.write(str(data_folder + data_day_folder + n_stack_filename))
    data.write("\n")
    data.write("\n")
    data.write('Parametros usados (en orden SBR, L, K, roi, large_fov, px_exp):  ')
    data.write("\n")
    data.write(str(save_param))
    data.write("\n")
    data.write("\n")
    data.write("psf_type: ")
    data.write(str(psf_type))
    data.write("\n")
    data.write("\n")
    data.write("initial_frame: ")
    data.write(str(initial_frame))
    data.write("\n")
    data.write("\n")
    data.write("end_frame: ")
    data.write(str(end_frame))
    data.write("\n")
    data.write("\n")
    data.write("X mean: ") 
    data.write(str(np.mean(r0_array[:, 0])))
    data.write("\n") 
    data.write("X std: ") 
    data.write(str(np.std(r0_array[:, 0])))
    data.write("\n") 
    data.write("\n") 
    data.write("Y mean: ") 
    data.write(str(np.mean(r0_array[:, 1]))) 
    data.write("\n")
    data.write("Y std: ") 
    data.write(str(np.std(r0_array[:, 1])))
    data.write("\n") 
    data.write("\n") 
    data.write("N mean: ") 
    data.write(str(np.mean(N)))
    
    data.close() 
    time.sleep(.1)
    
if save_data: 
    folder_save = results_folder
    np.savetxt(folder_save + "/std.txt", std_data) 
    np.savetxt(folder_save + "/N_mean.txt", Nmean_data) 
    
# %% plot image with gaussians


def generate_gaussian_array(r0_array, N, M, sigma):
    # Initialize the NxM array
    gaussian_array = np.zeros((N, M))
    
    # Generate the coordinate grid
    x = np.arange(N)
    y = np.arange(M)
    x, y = np.meshgrid(x, y)
    
    # Calculate the Gaussian distribution for each coordinate
    for (x0, y0) in r0_array:
        gaussian_array += np.exp(-((x - x0)**2 + (y - y0)**2) / (2 * sigma**2))
    
    # Normalize the Gaussian array
    gaussian_array /= np.sum(gaussian_array)
    
    return gaussian_array



sigma = 3  # width of the Gaussian distribution
px_size_sr_image_nm = sigma*1
image_size_nm = np.max([np.max(r0_array[:,0]), np.max(r0_array[:,1])]) + 37
N, M = int(image_size_nm/px_size_sr_image_nm), int(image_size_nm/px_size_sr_image_nm)  # dimensions of the array

gaussian_array = generate_gaussian_array(r0_array/px_size_sr_image_nm, N, M, sigma)

plt.figure()
plt.imshow(np.flip(gaussian_array, axis=0), cmap='magma')
plt.title('Pixel size = '+str(px_size_sr_image_nm)+' nm')


#%%
# Para medir distancias
# from math import dist
# a = (422, 490)
# b = (391, 422)

# plt.savefig(results_folder + '/B3_RASTMIN_20nm_rendergaussiano.svg')


#%%
# import numpy as np
# import matplotlib.pyplot as plt
# from scipy.optimize import curve_fit

# # Definimos la función de suma de dos gaussianas
# def double_gaussian(x, A1, mu1, sigma1, A2, mu2, sigma2):
#     return A1 * np.exp(-(x - mu1)**2 / (2 * sigma1**2)) + A2 * np.exp(-(x - mu2)**2 / (2 * sigma2**2))

# # Histograma de datos
# data = r0_array[:, 0]
# bins = np.arange(250, 350, 2)
# counts, edges = np.histogram(data, bins=bins)
# centers = (edges[:-1] + edges[1:]) / 2

# # Estimación inicial de parámetros [A1, mu1, sigma1, A2, mu2, sigma2]
# p0 = [max(counts), centers[np.argmax(counts)], 2, max(counts)//2, centers[np.argmin(abs(counts - max(counts)//2))], 2]
# # p0 = [max(counts), 295, 2, max(counts)//2, 307, 2]

# # Ajuste
# popt, _ = curve_fit(double_gaussian, centers, counts, p0=p0)

# # Parámetros obtenidos
# A1, mu1, sigma1, A2, mu2, sigma2 = popt

# # Distancia entre picos
# distancia = abs(mu1 - mu2)

# # Gráfico
# x_fit = np.linspace(centers[0], centers[-1], 500)
# y_fit = double_gaussian(x_fit, *popt)

# plt.figure(figsize=(8, 5))
# plt.hist(data, bins=bins, alpha=0.5)
# plt.plot(x_fit, y_fit, 'r--')
# # plt.axvline(mu1, color='blue', linestyle=':', label=f'Pico 1: {mu1:.2f}')
# # plt.axvline(mu2, color='green', linestyle=':', label=f'Pico 2: {mu2:.2f}')
# plt.title(f'Distancia entre picos: {distancia:.2f}')
# plt.xlabel('Valor')
# plt.ylabel('Frecuencia')
# plt.tight_layout()
# plt.show()







