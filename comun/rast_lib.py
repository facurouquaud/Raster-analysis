# -*- coding: utf-8 -*-
"""
rast_lib.py  -  funciones comunes del analisis de RASTMIN / RASTMAX / RASTED.

No hace falta correr este archivo: lo usan los scripts de cada tecnica.

Contenido
---------
Lectura de datos
    read_msr(path)              lee un .msr de Imspector (formato OBF)
    cargar_stack(path, canal)   stack (frames, K, K) desde .tif o .msr
    cargar_psf(path, ...)       PSF desde .tif, .npy o .msr (promedio + recorte)
PSF y modelo
    psf_fit_v2                  ajuste de la PSF (dona o gaussiana) y su centro
    generate_p_array_v2         probabilidades p_k(x, y) de los K*K haces
Estimacion
    mle_v2                      maxima verosimilitud (Ec. 7), todos los frames juntos
    on_level, measure_sbr       nivel encendido y SBR por bleaching
    on_frames                   criterio de frames validos
    on_frames_detalle           idem, con el motivo de descarte de cada frame
    sigma_estimators            sigma_diff (recomendado), sigma_all, sigma_detr
    crb_from_p                  cota de Cramer-Rao con el mismo modelo
    estimar_cero                cero imperfecto de la dona (con el SBR fijo) por verosimilitud
Convenciones
    K = haces POR LADO (K*K en total). L = lado del area barrida [nm].
    Posiciones de los haces: x_i = (i + 1/2) L/K. Pixel del modelo: 1 nm.
    sigma 2D = sqrt((sigma_x^2 + sigma_y^2)/2), igual que la CRB.
"""
import struct, zlib
import numpy as np
from scipy import optimize as opt
from scipy.ndimage import gaussian_filter

# ======================================================================= lectura .msr


_DT = {0x01: np.uint8, 0x02: np.int8, 0x04: np.uint16, 0x08: np.int16,
       0x10: np.uint32, 0x20: np.int32, 0x40: np.float32, 0x80: np.float64,
       0x400: np.uint64, 0x800: np.int64}


def read_msr(path):
    b = open(path, 'rb').read()
    if b[:10] != b'OMAS_BF\n\xff\xff':
        raise ValueError('no es un archivo OBF/MSR')
    version, first, dlen = struct.unpack_from('<IQI', b, 10)
    pos = first
    out = []
    while pos:
        if b[pos:pos+16] != b'OMAS_BF_STACK\n\xff\xff':
            raise ValueError('cabecera de stack invalida en %d' % pos)
        p = pos + 16
        fmt_ver, rank = struct.unpack_from('<II', b, p); p += 8
        res = struct.unpack_from('<15I', b, p); p += 60
        lens = struct.unpack_from('<15d', b, p); p += 120
        offs = struct.unpack_from('<15d', b, p); p += 120
        dt, comp, clev, nlen, dlen = struct.unpack_from('<IIIII', b, p); p += 20
        reserved, data_len, next_pos = struct.unpack_from('<QQQ', b, p); p += 24
        name = b[p:p+nlen].decode('utf-8', 'replace'); p += nlen
        p += dlen                                   # descripcion
        raw = b[p:p+data_len]
        if comp:
            raw = zlib.decompress(raw)
        shape = tuple(res[:rank])[::-1]            # OBF: la primera dimension es la mas rapida
        arr = np.frombuffer(raw, dtype=_DT[dt])
        n = int(np.prod(shape)) if shape else 0
        arr = arr[:n].reshape(shape) if n else arr
        out.append(dict(name=name, data=arr, res=res[:rank], len_m=lens[:rank],
                        off_m=offs[:rank], dtype=_DT[dt]))
        pos = next_pos
    return out


# ======================================================================= PSF, modelo, estimacion



# ---------------------------------------------------------------- funciones de PSF

def poly_func_doughnut(grid, x0, y0, σ_x, σ_y, A, b, *c):
    """Igual a tools_analysis.poly_func_doughnut (modelo de la dona)."""
    x, y = grid
    gaussian = A * np.exp(-((x-x0)**2/(2*σ_x)**2 + (y-y0)**2/(2*σ_y)**2))
    c_size = int(np.sqrt(len(c)))
    c = np.array(c).reshape(c_size, c_size)
    q = np.polynomial.polynomial.polyval2d((x - x0), (y - y0), c)
    return (gaussian * q + b).ravel()


def gauss_func(grid, x0, y0, σ_x, σ_y, A, b):
    """Gaussiana eliptica (ejes x, y) + fondo b. Para RASTMAX y RASTED."""
    x, y = grid
    return (A * np.exp(-(x-x0)**2/(2*σ_x**2) - (y-y0)**2/(2*σ_y**2)) + b).ravel()


def _grid(size_nm, px):
    x = np.arange(0, size_nm, px)
    y = np.arange(0, size_nm, px)[::-1]        # convencion cartesiana
    return np.meshgrid(x, y)


def psf_fit_v2(psf_exp, px_exp, px_fit=1, fit_type='full doughnut', pol_order=2,
               central_area=200):
    """
    Ajusta la PSF experimental.

    fit_type = 'full doughnut' -> mismo modelo que tools_analysis.psf_fit (RASTMIN)
    fit_type = 'gaussian'      -> gaussiana + fondo (RASTMAX, RASTED)

    Devuelve un dict con:
      model  : funcion del modelo
      params : parametros sin el centro (lo que antes era psf_params = popt[2:])
      popt   : todos los parametros
      b      : fondo ajustado (mismas unidades que la imagen)
      center : posicion [nm] del minimo (dona) o maximo (gaussiana) de la PSF
      correction_vec : center - (x0, y0) del ajuste
      psf_fit: PSF ajustada con pixel px_fit
    """
    size_nm = psf_exp.shape[0] * px_exp
    xx, yy = _grid(size_nm, px_exp)

    if fit_type == 'full doughnut':
        p0i = np.zeros((pol_order+1)**2)
        p0i[0] = np.min(psf_exp)
        p0i[2] = 0.02
        p0i[2*(pol_order+1)] = 0.02
        fwhm = 350
        p0 = np.append([size_nm/2, size_nm/2, fwhm/2.35, fwhm/2.35, 0.18, 0.1], p0i)
        popt, _ = opt.curve_fit(poly_func_doughnut, (xx, yy), psf_exp.ravel(),
                                p0=p0, maxfev=20000)
        model = poly_func_doughnut
        b = popt[5]

    elif fit_type == 'gaussian':
        # centro de masa como punto de partida
        w = np.clip(psf_exp - np.median(psf_exp), 0, None)
        x0i, y0i = np.sum(w*xx)/np.sum(w), np.sum(w*yy)/np.sum(w)
        p0 = [x0i, y0i, size_nm/8, size_nm/8, psf_exp.max()-psf_exp.min(),
              max(psf_exp.min(), 1e-3)]
        popt, _ = opt.curve_fit(gauss_func, (xx, yy), psf_exp.ravel(), p0=p0,
                                maxfev=20000)
        popt[2:4] = np.abs(popt[2:4])
        model = gauss_func
        b = popt[5]
    else:
        raise ValueError('fit_type debe ser "full doughnut" o "gaussian"')

    xf, yf = _grid(size_nm, px_fit)
    psf_fit = model((xf, yf), *popt).reshape(xf.shape)

    # centro: minimo de la dona (buscado en la zona central) o maximo de la gaussiana
    if fit_type == 'full doughnut':
        n = psf_fit.shape[0]
        ca = int(central_area/px_fit)
        sl = slice(n//2 - ca//2, n//2 + ca//2)
        sub = psf_fit[sl, sl]
        i, j = np.unravel_index(np.argmin(sub), sub.shape)
        i, j = i + n//2 - ca//2, j + n//2 - ca//2
    else:
        i, j = np.unravel_index(np.argmax(psf_fit), psf_fit.shape)
    center = np.array([xf[i, j], yf[i, j]])

    # pico de la PSF por encima del fondo: es la unidad en la que se expresa el cero de la dona
    pico = float(psf_fit.max() - b)

    return dict(model=model, params=popt[2:], popt=popt, b=b, center=center,
                correction_vec=center - popt[:2], psf_fit=psf_fit, pico=pico,
                fit_type=fit_type, size_nm=size_nm)


# ---------------------------------------------------------------- modelo p

def excitation_positions(K, L):
    """Igual que en analyze_data: centro de cada 'pixel' de lado L/K."""
    x_exc = np.arange(0, K) * L/K + (L/K)/2
    y_exc = np.arange(0, K)[::-1] * L/K + (L/K)/2
    return np.meshgrid(x_exc, y_exc)


def generate_p_array_v2(fit, K, L, roi, SBR, px=1, bkg_mode='fit', cero=0.0):
    """
    Genera p_array (K, K, size, size) y psf_array.

    bkg_mode = 'fit' : resta el fondo b del ajuste (CORRECTO: el fondo real
                       ya esta representado por el SBR).
    bkg_mode = 'min' : resta np.min de cada PSF dentro del ROI (version vieja).
    cero     : cero imperfecto de la dona, como fraccion del pico de la PSF
               (fit['pico']). Se suma a la intensidad de cada haz en todo el ROI:
                   I_k(x, y) = [PSF(x - x_k, y - y_k) - b]_+  +  cero * pico
               0 = dona con cero perfecto (y es lo que corresponde a una gaussiana).
    """
    xx_exc, yy_exc = excitation_positions(K, L)
    xx, yy = _grid(roi, px)
    size = xx.shape[0]
    psf_array = np.zeros((K, K, size, size), dtype=np.float64)

    for i in range(K):
        for j in range(K):
            x0, y0 = np.array([xx_exc[i, j], yy_exc[i, j]]) - fit['correction_vec'] + (roi-L)/2
            params = np.append([x0, y0], fit['params'])
            psf_ij = fit['model']((xx, yy), *params).reshape(size, size)
            if bkg_mode == 'fit':
                psf_ij = psf_ij - fit['b']
            elif bkg_mode == 'min':
                psf_ij = psf_ij - np.min(psf_ij)
            else:
                raise ValueError("bkg_mode debe ser 'fit' o 'min'")
            psf_array[i, j] = np.clip(psf_ij, 0, None) + cero*fit['pico']

    norm_psf = np.sum(psf_array, axis=(0, 1))
    p_array = (SBR/(SBR + 1)) * psf_array/norm_psf + (1/(SBR + 1)) * (1/K**2)
    return p_array, psf_array


# ---------------------------------------------------------------- estimador

def mle_v2(n_stack, p_array, px_nm=1.0, logp=None):
    """
    MLE (Eq. 7 del paper) para todos los frames de una vez.
    n_stack: (frames, K, K). Devuelve posiciones (frames, 2) en nm, con
    x = j*px, y = (size-1-i)*px (misma grilla que la usada para generar p).
    logp: opcional, np.log(p_array).reshape(K*K, -1) precalculado.
    """
    K2 = p_array.shape[0] * p_array.shape[1]
    size = p_array.shape[2]
    if logp is None:
        logp = np.log(p_array.reshape(K2, -1))
    n = n_stack.reshape(n_stack.shape[0], K2).astype(np.float64)
    L = n @ logp
    k = np.argmax(L, axis=1)
    i, j = np.divmod(k, size)
    return np.stack([j*px_nm, (size - 1 - i)*px_nm], axis=1)


# ---------------------------------------------------------------- sigmas

def sigma_estimators(r, window=15):
    """
    r: (n, 2) localizaciones en nm (ya filtradas).
    Devuelve dict con sigma 2D = sqrt((σx² + σy²)/2) para cada metodo.
    """
    out = {}
    n = len(r)
    s2 = lambda a, b: np.sqrt(0.5*(a**2 + b**2))

    out['all'] = s2(np.std(r[:, 0], ddof=1), np.std(r[:, 1], ddof=1))

    d = np.diff(r, axis=0)
    out['diff'] = s2(np.std(d[:, 0], ddof=1), np.std(d[:, 1], ddof=1)) / np.sqrt(2)

    t = np.arange(n)
    res = [r[:, k] - np.polyval(np.polyfit(t, r[:, k], 1), t) for k in range(2)]
    out['detr'] = s2(np.std(res[0], ddof=2), np.std(res[1], ddof=2))

    # metodo viejo: minimo sobre ventanas deslizantes, np.std con ddof=0
    if n >= window:
        w = [s2(np.std(r[i:i+window, 0]), np.std(r[i:i+window, 1]))
             for i in range(n - window + 1)]
        out['legacy_minwin'] = np.min(w)
    else:
        out['legacy_minwin'] = np.nan

    # incerteza relativa de cada estimador (dos ejes, n frames). Las diferencias
    # consecutivas estan correlacionadas (-1/2), por eso sigma_diff tiene ~22 % mas de error.
    out['rel_err_all'] = 1/np.sqrt(4*(n-1)) if n > 1 else np.nan
    out['rel_err'] = np.sqrt(3/(8*(n-1))) if n > 1 else np.nan      # de sigma_diff
    out['n'] = n
    return out


# ---------------------------------------------------------------- frames "on" y SBR

def on_level(N):
    """Nivel de fotones con la molecula encendida (robusto a bleaching)."""
    nz = N[N > 0]
    if len(nz) == 0:
        return np.nan
    return float(np.median(nz[nz > 0.5*np.percentile(nz, 90)]))


def measure_sbr(N, min_frames=2):
    """
    SBR medido con los frames posteriores al bleaching:
    fondo = mediana de los frames no nulos con N < 0.25*N_on.
    (Los frames con N = 0 son relleno: la adquisicion ya habia terminado.)
    Devuelve (SBR, fondo_por_frame, n_frames_de_fondo) o (nan, nan, 0).
    """
    Non = on_level(N)
    nz = N[N > 0]
    off = nz[nz < 0.25*Non]
    if len(off) < min_frames:
        return np.nan, np.nan, len(off)
    bkg = float(np.median(off))
    return (Non - bkg)/bkg, bkg, len(off)


def on_frames_detalle(N, SBR, N_min=100, k_bkg=3.0, frac_local=0.6, w_local=7):
    """
    Igual que on_frames, pero devuelve tambien por que se descarta cada frame
    y los umbrales usados (para graficar la traza de N).
    Devuelve dict con:
      valido      : bool por frame
      motivo      : texto por frame ('' si es valido): 'N < N_min', 'N < 3 x fondo',
                    'caida local' (N < frac_local x mediana movil)
      umbral_fondo: k_bkg * fondo (numero)
      mediana_loc : mediana movil por frame (nan donde no se calcula)
      N_on, fondo
    """
    N = np.asarray(N, float)
    N_on = on_level(N)
    bkg = N_on/(SBR + 1)
    c1 = N > N_min
    c2 = N > k_bkg*bkg
    ok = c1 & c2
    motivo = np.array([''] * len(N), dtype=object)
    motivo[~c1] = 'N < N_min'
    motivo[c1 & ~c2] = 'N < %g x fondo' % k_bkg
    mediana_loc = np.full(len(N), np.nan)
    valido = np.zeros(len(N), dtype=bool)
    idx = np.where(ok)[0]
    if len(idx):
        Nok = N[idx]
        h = w_local//2
        loc = np.array([np.median(Nok[max(0, i-h):i+h+1]) for i in range(len(Nok))])
        good = Nok > frac_local*loc
        mediana_loc[idx] = loc
        valido[idx[good]] = True
        motivo[idx[~good]] = 'caida local'
    return dict(valido=valido, motivo=motivo, umbral_fondo=k_bkg*bkg,
                mediana_loc=mediana_loc, frac_local=frac_local, N_on=N_on, fondo=bkg)


def on_frames(N, SBR, N_min=100, k_bkg=3.0, frac_local=0.6, w_local=7):
    """
    Frames validos (molecula encendida TODO el frame). Reemplaza a elegir
    initial_frame / end_frame a mano. Condiciones:
      1. N > N_min (como antes)
      2. N > k_bkg * fondo, con fondo = N_on/(SBR+1)  -> no es solo fondo
      3. N > frac_local * mediana movil de N (ventana w_local frames)
         -> descarta frames donde la molecula se apago a mitad del frame
            (bleaching o blinking). Como los K^2 haces se recorren en
            secuencia, esos frames dan una posicion corrida (vimos ~100 nm).
    El detalle de por que se descarta cada frame esta en on_frames_detalle.
    """
    return on_frames_detalle(N, SBR, N_min, k_bkg, frac_local, w_local)['valido']


# ---------------------------------------------------------------- CRB

def crb_from_p(p_array, N, px_nm=1.0):
    """
    σ_CRB(x, y) = sqrt(tr(F^-1)/2) con F = N Σ_k ∇p_k ∇p_k^T / p_k,
    usando el mismo p_array que el estimador. Sin prior.
    Devuelve un mapa (size, size) para N fotones.
    """
    K2 = p_array.shape[0] * p_array.shape[1]
    p = p_array.reshape(K2, *p_array.shape[2:])
    dpdy, dpdx = np.gradient(p, -px_nm, px_nm, axis=(1, 2))
    Fxx = np.sum(dpdx**2/p, axis=0)
    Fyy = np.sum(dpdy**2/p, axis=0)
    Fxy = np.sum(dpdx*dpdy/p, axis=0)
    det = Fxx*Fyy - Fxy**2
    return np.sqrt((Fxx + Fyy)/(2*det)) / np.sqrt(N)


# ======================================================================= carga de datos

def cargar_stack(path, canal='{7}'):
    """
    Devuelve el stack (frames, K, K) en float.
    .tif : exportado de Imspector (ya es un solo canal).
    .msr : se busca el stack cuyo nombre termina en `canal` (RASTMIN/RASTMAX: '{7}').
    """
    if path.lower().endswith('.msr'):
        st = [s for s in read_msr(path) if s['name'].endswith(canal)]
        if not st:
            raise ValueError('No hay un stack %s en %s' % (canal, path))
        d = st[0]['data']
        if d.ndim == 4:          # (frames, z, y, x)
            d = d[:, 0]
        return d.astype(float)
    import tifffile
    return tifffile.imread(path).astype(float)


def cargar_psf(path, canal='{7}', recorte_px=90, busqueda_px=15):
    """
    Devuelve la PSF como imagen 2D (pixel 10 nm).
    .tif / .npy : se usa tal cual (AVG-PSF.tif, RASTED_PSF_STED300mW.npy).
    .msr        : promedio de todos los frames y recorte de recorte_px x recorte_px
                  centrado en el minimo de la dona (buscado a +/- busqueda_px del centro).
    """
    if path.lower().endswith('.npy'):
        return np.load(path).astype(float)
    if path.lower().endswith('.msr'):
        st = cargar_stack(path, canal)
        avg = st.mean(0)
        sm = gaussian_filter(avg, 3)
        c0, w = avg.shape[0]//2, busqueda_px
        i, j = np.unravel_index(np.argmin(sm[c0-w:c0+w, c0-w:c0+w]), (2*w, 2*w))
        i += c0 - w; j += c0 - w
        h = recorte_px//2
        return avg[i-h:i+h, j-h:j+h]
    import tifffile
    return tifffile.imread(path).astype(float)


def estimar_cero(n_on, fit, K, L, roi, SBR, grid=None, devolver_perfil=False):
    """
    Cero imperfecto de la dona en un stack, con el SBR FIJO (medido por bleaching
    o box plot). Para cada valor de la grilla arma p, localiza cada frame valido
    (maximo sobre la posicion) y suma la log-verosimilitud. El maximo, refinado con
    una parabola, es el cero estimado (fraccion del pico de la PSF).
    Devuelve (cero, error) con error = 1/sqrt(-curvatura).
    Con devolver_perfil=True devuelve (cero, error, grid, logL).

    Por que hace falta el SBR fijo: fondo y cero residual reparten fotones casi
    igual entre los 36 haces dentro del ROI, asi que los datos solos solo fijan su
    suma. Con el SBR medido por otro lado, lo que sobra es el cero.
    """
    if grid is None:
        grid = np.linspace(0, 0.2, 41)
    x = n_on.reshape(len(n_on), -1).astype(np.float64)
    ll = []
    for e in grid:
        p, _ = generate_p_array_v2(fit, K, L, roi, SBR, 1, 'fit', cero=e)
        ll.append(np.max(x @ np.log(p.reshape(K*K, -1)), axis=1).sum())
    ll = np.array(ll)
    k = int(np.argmax(ll))
    if k == 0 or k == len(grid) - 1:
        # maximo en el borde de la grilla (p. ej. cero = 0): se devuelve el borde, sin error
        res = (float(grid[k]), np.nan)
    else:
        a, b, _ = np.polyfit(grid[k-1:k+2], ll[k-1:k+2], 2)
        res = (float(grid[k]), np.nan) if a >= 0 else (float(-b/(2*a)), float(1/np.sqrt(-2*a)))
    return res + (grid, ll) if devolver_perfil else res
