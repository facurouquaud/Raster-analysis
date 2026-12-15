import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
import tifffile
from scipy import optimize as opt

from natsort import natsorted
from copy import deepcopy
from scipy.ndimage import gaussian_filter


plt.close('all')
SHOULD_SHOW_PLOTS = False
MEAS_PSF_PX_SIZE_NM = 22.2    # Con que tamaño de pixel fue tomada la imagen.
FINAL_PSF_PX_SIZE_NM = 10    # El tamaño de pixel de la imagen del fit.
FINAL_PSF_SIZE_NM = 400     # fov 


folder_data = r"C:\Users\Luis1\Downloads\Rast\201126"
data_day_folder = '\psfs'
POWER_STED = '300mW'
data = folder_data + data_day_folder 
datafolderpath = Path(data)

def prepare_grid(side_x, side_y, step):
    x_axis = np.arange(0, side_x, step)
    y_axis = np.arange(0, side_y, step)
    x_grid, y_grid = np.meshgrid(x_axis, y_axis)
    grid = np.vstack((x_grid.ravel(), y_grid.ravel()))
    return grid

def parab_determinant(
    c11: float,
    c20: float,
    c02: float
):
    return 4 * c20 * c02 - c11**2

def parab_analytical_min(
    c10: float,
    c01: float,
    c11: float,
    c20: float,
    c02: float
):
    determinant = parab_determinant(c11, c20, c02)
    min_coords_fit = (
        (-2 * c10 * c02 + c01 * c11) / determinant,
        (-2 * c01 * c20 + c10 * c11) / determinant
        )
    return min_coords_fit

def custom_gauss(coord1, coord2, bckg, coeff00, coeff10, coeff01, coeff11, coeff20, coeff02):
    parab = coeff00 + coeff10 * coord1 + coeff01 * coord2 + coeff11 * coord1 * coord2 + coeff20 * coord1**2 + coeff02 * coord2**2
    return bckg + np.exp(-parab)

def gauss_func(grid, bckg, coeff00, coeff10, coeff01, coeff11, coeff20, coeff02):
    x, y = grid
    return custom_gauss(x, y, bckg, coeff00, coeff10, coeff01, coeff11, coeff20, coeff02).ravel()

def gauss_fit(image):
    rows, cols = np.indices(image.shape) * MEAS_PSF_PX_SIZE_NM
    grid_forfit = prepare_grid(image.shape[1] * MEAS_PSF_PX_SIZE_NM, image.shape[0] * MEAS_PSF_PX_SIZE_NM, MEAS_PSF_PX_SIZE_NM)
    smooth_img = gaussian_filter(image, sigma=3)
    center_guess = (
        np.sum(image * cols) / np.sum(image),
        np.sum(image * rows) / np.sum(image),
    )
    var_guess = (
        np.sum(image * cols * cols)  / np.sum(image) - center_guess[0]**2,
        np.sum(image * rows * rows)  / np.sum(image) - center_guess[1]**2
    )
    bckg_guess = smooth_img[0, 0]
    coeff20_guess = 1 / (2 * var_guess[0])
    coeff02_guess = 1 / (2 * var_guess[1])
    coeff00_guess = coeff20_guess * center_guess[0]**2 + coeff02_guess * center_guess[1]**2 - np.log(np.max(smooth_img))
    coeff10_guess = -2 * coeff20_guess * center_guess[0]
    coeff01_guess = -2 * coeff02_guess * center_guess[1]
    coeff11_guess = 0

    p0 = [
        bckg_guess,
        coeff00_guess,
        coeff10_guess,
        coeff01_guess,
        coeff11_guess,
        coeff20_guess,
        coeff02_guess,
    ]
    fitted_coeff, cov = opt.curve_fit(gauss_func, grid_forfit, image.ravel(), p0)
    fitted_psf = np.reshape(gauss_func(grid_forfit, *fitted_coeff), (image.shape[1], image.shape[0]))
    return fitted_coeff, fitted_psf

tiff_list = []
fit_result_list = []
psf_ampl_list = []
for filepath in natsorted(datafolderpath.iterdir()):
    if filepath.is_file():
        if filepath.suffix == '.tif':
            # print(f"Opening image {filepath.name}")
            tiffimage = tifffile.imread(filepath)
            tiff_list.append(deepcopy(tiffimage))
            fit_result, psf = gauss_fit(tiffimage)
            print(f"{filepath.name} → FWHM in x: {2.35 * np.sqrt(1 / (2 * fit_result[5]))} nm")
            # print(f"FWHM in y: {2.35 * np.sqrt(1 / (2 * fit_result[6]))} nm")
            fit_result_list.append(fit_result)
            psf_max_coord = parab_analytical_min(*fit_result[2:])
            psf_max_value = custom_gauss(*psf_max_coord, *fit_result)
            psf_ampl_list.append(psf_max_value - fit_result[0])
            
            if SHOULD_SHOW_PLOTS:
                # Preparing plots
                maxint = np.max(tiffimage)
                fig, axs = plt.subplots(1, 3, figsize=(10, 5))
                fig.canvas.manager.set_window_title(f'File {filepath.stem}')
            
                # Experimental dona with numerical minimum and center of the fit marked
                axs[0].imshow(tiffimage, cmap='gray', origin="lower", vmin=0, vmax=maxint)
                axs[0].set_title('Raw image', fontsize=12)
                axs[0].set_ylabel('y [px]', fontsize=14)
                axs[0].set_xlabel('x [px]', fontsize=14)
            
                # Fitted dona
                axs[1].imshow(psf, cmap='gray', origin="lower", vmin=0, vmax=maxint)
                axs[1].set_title('Fit', fontsize=12)
                axs[1].set_ylabel('y [px]', fontsize=14)
                axs[1].set_xlabel('x [px]', fontsize=14)
                
                axs[2].imshow((psf - tiffimage) / (np.sqrt(tiffimage + 1)), cmap='gray', origin="lower", vmin=0, vmax=maxint)
                axs[2].set_title('Residuals', fontsize=12)
                axs[2].set_ylabel('y [px]', fontsize=14)
                axs[2].set_xlabel('x [px]', fontsize=14)
            
                plt.tight_layout()
          
if SHOULD_SHOW_PLOTS:
    plt.show()
    
final_bckg = np.mean([fit_param[0] for fit_param in fit_result_list])
final_ampl = np.mean(psf_ampl_list)
final_quad_param = (
    np.mean([fit_param[4] for fit_param in fit_result_list]),
    np.mean([fit_param[5] for fit_param in fit_result_list]),
    np.mean([fit_param[6] for fit_param in fit_result_list])
)
final_c00 = (final_quad_param[0] + final_quad_param[1] + final_quad_param[2]) * (FINAL_PSF_SIZE_NM / 2)**2 - np.log(final_ampl)
final_c10 = -2 * final_quad_param[1] * (FINAL_PSF_SIZE_NM / 2) - final_quad_param[0] * (FINAL_PSF_SIZE_NM / 2)
final_c01 = -2 * final_quad_param[2] * (FINAL_PSF_SIZE_NM / 2) - final_quad_param[0] * (FINAL_PSF_SIZE_NM / 2)

# grid_forfinal_psf = prepare_grid(FINAL_PSF_SIZE_NM, FINAL_PSF_SIZE_NM, 1)
# final_psf = np.reshape(gauss_func(grid_forfinal_psf, final_bckg, final_c00, final_c10, final_c01, *final_quad_param), (FINAL_PSF_SIZE_NM, FINAL_PSF_SIZE_NM))
x_axis = np.arange(0, FINAL_PSF_SIZE_NM, FINAL_PSF_PX_SIZE_NM)
shape_px = len(x_axis)

grid_forfinal_psf = prepare_grid(FINAL_PSF_SIZE_NM, FINAL_PSF_SIZE_NM, FINAL_PSF_PX_SIZE_NM)
final_psf = np.reshape(
    gauss_func(grid_forfinal_psf, final_bckg, final_c00, final_c10, final_c01, *final_quad_param),
    (shape_px, shape_px)
)

print('Power STED', POWER_STED)
print(f"Final FWHM in x: {2.35 * np.sqrt(1 / (2 * final_quad_param[1]))} nm")
print(f"Final FWHM in y: {2.35 * np.sqrt(1 / (2 * final_quad_param[2]))} nm")
print(f"Final SBR: {(np.sum(final_psf) / (final_psf.shape[1] * final_psf.shape[0]) - final_bckg) / final_bckg}")

fwhm_x = 2.35 * np.sqrt(1 / (2 * final_quad_param[1]))
fwhm_y = 2.35 * np.sqrt(1 / (2 * final_quad_param[2]))

# Guardar en un archivo de texto
with open(folder_data + '/-FWHM_' + POWER_STED + '.txt', "w") as file:
    file.write(f"{fwhm_x:.2f}\t{fwhm_y:.2f}\n")

plt.imshow(final_psf, cmap='inferno', origin="lower")
plt.tight_layout()
plt.show()

np.save(data + '/RASTED_PSF_STED' + POWER_STED + '.npy', final_psf)


import tifffile

tifffile.imwrite(data + '/RASTED_PSF_STED' + POWER_STED + '.tif', final_psf.astype(np.float32))

#%%
# Lista con los parámetros cuadráticos de cada ajuste
quad_params = [fit_param[5] for fit_param in fit_result_list]

# Calcular FWHM para cada uno
fwhm_values = [2.35 * np.sqrt(1 / (2 * p)) for p in quad_params]

# Calcular promedio y desvío estándar
fwhm_std = np.std(fwhm_values, ddof=1)  # ddof=1 para desvío estándar muestral

print("Desvío estándar del FWHM:", fwhm_std)

# Guardar en un archivo de texto
with open(folder_data + '/-std_FWHM_' + POWER_STED + '.txt', "w") as file:
    file.write(f"{fwhm_std:.2f}")

