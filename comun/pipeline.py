# -*- coding: utf-8 -*-
"""
pipeline.py  -  los tres pasos del analisis, comunes a las tres tecnicas.

No se corre directamente: cada carpeta de tecnica (rastmin/, rastmax/, rasted/)
tiene sus scripts paso1_..., paso2_..., paso3_... que llaman a estas funciones
con su propio config.py.

    paso1_analizar_stacks : localiza cada stack de puntos.csv y calcula sigma, N, SBR y CRB
                            -> resultados/tabla_stacks.csv (+ figuras de diagnostico)
    paso2_curva_teorica   : sigma_CRB(N) con la PSF de referencia y el SBR de la curva
                            -> resultados/curva_crb.csv
    paso3_figura          : promedia los stacks de cada punto y grafica contra la curva
                            -> resultados/puntos_resultado.csv, figura_sigma_vs_N.png/.pdf

    analizar_stack        : el analisis de UN stack (lo usan paso 1 y estudiar_stack)
    estudiar_stack        : estudio detallado de un archivo cualquiera (este o no en puntos.csv)
                            -> resultados/estudios/<archivo>/ (figuras, resumen.txt, localizaciones.csv)
"""
import os, csv
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
import rast_lib as rl

AZUL, CELESTE, TINTA, GRIS = '#257de0', '#9fc6f0', '#191919', '#666666'
GRILLA_SBR = np.array([3, 4, 5, 6, 8, 10, 12, 14, 17, 20, 23, 27, 32, 40])  # redondeo del SBR (RASTMAX, RASTED)
GRILLA_CERO = np.linspace(0, 0.2, 41)   # cero de la dona, fraccion del pico (RASTMIN)


# ----------------------------------------------------------------- utilidades

def _ruta(base, rel):
    return rel if os.path.isabs(rel) else os.path.join(base, rel)


def leer_puntos(cfg, base):
    """puntos.csv: una fila por stack -> columnas punto, fecha, archivo."""
    filas = list(csv.DictReader(open(_ruta(base, cfg.ARCHIVO_PUNTOS), encoding='utf-8')))
    for f in filas:
        f['punto'] = int(f['punto'])
        f['ruta'] = os.path.join(base, cfg.CARPETA_DATOS, f['fecha'], f['archivo'])
        if not os.path.exists(f['ruta']):
            raise FileNotFoundError('No encuentro el stack: ' + f['ruta'])
    return filas


def _snap(valor, grilla):
    return float(grilla[np.argmin(np.abs(np.log(grilla/valor)))])


def _psf_fit(cfg, base, fecha, cache):
    if fecha not in cache:
        ruta = _ruta(base, cfg.PSF_POR_FECHA[fecha])
        psf = rl.cargar_psf(ruta, cfg.CANAL)
        tipo = 'full doughnut' if cfg.TIPO_PSF == 'dona' else 'gaussian'
        cache[fecha] = (rl.psf_fit_v2(psf, cfg.PX_PSF_NM, 1, tipo), psf, ruta)
    return cache[fecha]


def config_con_cambios(cfg, cambios):
    """Copia de config con algunos valores cambiados (p. ej. {'L': 150, 'ROI': 150}), sin tocar config.py."""
    import types
    nuevo = types.SimpleNamespace(**{k: getattr(cfg, k) for k in dir(cfg) if not k.startswith('_')})
    for k, v in (cambios or {}).items():
        if not hasattr(nuevo, k):
            raise KeyError('config.py no tiene el parametro %s' % k)
        setattr(nuevo, k, v)
    return nuevo


def estudiar_desde_puntos(cfg, base, nombres, mostrar=True):
    """Estudio detallado de stacks de puntos.csv, dados por su nombre de archivo."""
    filas = {f['archivo']: f for f in leer_puntos(cfg, base)}
    for nombre in nombres:
        if nombre not in filas:
            raise KeyError('%s no esta en puntos.csv' % nombre)
        estudiar_stack(cfg, base, filas[nombre]['ruta'], fecha=filas[nombre]['fecha'], mostrar=False)
    if mostrar:
        plt.show()


def _nombre_limpio(archivo):
    return os.path.splitext(os.path.basename(archivo))[0].replace('#', '').replace('{', '').replace('}', '')


def _carpeta_resultados(cfg, base):
    out = _ruta(base, cfg.CARPETA_RESULTADOS)
    os.makedirs(out, exist_ok=True)
    return out


# ----------------------------------------------------------------- analisis de un stack

def analizar_stack(n, fit, cfg, sbr_respaldo=None, sbr=None, cero=None, modelos=None,
                   perfil_cero=False):
    """
    Analiza UN stack (frames, K, K) con la PSF ya ajustada `fit`. Es el nucleo comun
    de paso 1 y de estudiar_stack: los dos dan exactamente lo mismo.

    sbr_respaldo : SBR a usar si el stack no tiene bleaching (el de la fecha)
    sbr, cero    : si se pasan, se usan esos valores en lugar de medirlos/estimarlos
    modelos      : dict para reusar modelos p ya calculados (opcional)
    Devuelve un dict con todo lo calculado (ver el final de la funcion).
    """
    if modelos is None:
        modelos = {}
    N = n.reshape(len(n), -1).sum(1)

    # --- SBR: el SBR verdadero, (N_on - fondo)/fondo
    sbr_bleach, fondo, n_fondo = rl.measure_sbr(N)
    if sbr is not None:
        sbr_usado, origen = float(sbr), 'elegido a mano'
    elif np.isfinite(sbr_bleach):
        sbr_usado, origen = sbr_bleach, 'stack'
    elif sbr_respaldo is not None:
        sbr_usado, origen = sbr_respaldo, 'mediana del dia'
    else:
        raise ValueError('El stack no tiene frames de fondo (bleaching) para medir el SBR: '
                         'indicalo a mano (SBR = ...) o agrega la fecha en SBR_RESPALDO.')
    redondear = getattr(cfg, 'REDONDEAR_SBR', True) and sbr is None
    sbr_modelo = _snap(sbr_usado, GRILLA_SBR) if redondear else float(sbr_usado)

    # --- frames validos (con el motivo de descarte de cada frame)
    det = rl.on_frames_detalle(N, sbr_modelo, cfg.N_MIN)
    validos = det['valido'].copy()
    motivo = det['motivo'].copy()
    validos[:cfg.DESCARTAR_PRIMEROS] = False
    motivo[:cfg.DESCARTAR_PRIMEROS] = 'shutter'

    # --- cero imperfecto de la dona (solo RASTMIN), con el SBR ya fijo
    modo_cero = getattr(cfg, 'MODO_CERO', 'ninguno')
    perfil = None
    if cero is not None:
        cero_usado, err_cero = float(cero), np.nan
    elif modo_cero == 'por_stack':
        if perfil_cero:
            cero_usado, err_cero, g, ll = rl.estimar_cero(n[validos], fit, cfg.K, cfg.L, cfg.ROI,
                                                         sbr_modelo, GRILLA_CERO, devolver_perfil=True)
            perfil = (g, ll)
        else:
            cero_usado, err_cero = rl.estimar_cero(n[validos], fit, cfg.K, cfg.L, cfg.ROI,
                                                   sbr_modelo, GRILLA_CERO)
    elif modo_cero == 'fijo':
        cero_usado, err_cero = float(cfg.CERO_DONA), np.nan
    else:
        cero_usado, err_cero = 0.0, np.nan

    clave = (id(fit), round(sbr_modelo, 4), round(cero_usado, 5))
    if clave not in modelos:
        p, _ = rl.generate_p_array_v2(fit, cfg.K, cfg.L, cfg.ROI, sbr_modelo, 1, 'fit', cero=cero_usado)
        modelos[clave] = (p, rl.crb_from_p(p, 1.0))
    p, crb1 = modelos[clave]

    # --- localizacion (todos los frames) y filtro de borde
    r = rl.mle_v2(n, p)
    borde = np.any((r < cfg.BORDE_NM) | (r > cfg.ROI - cfg.BORDE_NM), axis=1)
    usar = validos & ~borde
    motivo[validos & borde] = 'borde del ROI'

    out = dict(N=N, r=r, validos=validos, usar=usar, motivo=motivo, detalle=det,
               sbr_bleach=sbr_bleach, fondo=fondo, sbr_modelo=sbr_modelo, origen=origen,
               modo_cero=modo_cero, cero=cero_usado, err_cero=err_cero, perfil_cero=perfil,
               p=p, crb1=crb1, aviso='')
    if usar.sum() < cfg.MIN_FRAMES:
        out['aviso'] = 'menos de %d frames usados' % cfg.MIN_FRAMES
        return out

    rk = r[usar]
    s = rl.sigma_estimators(rk)
    pos = rk.mean(0)
    i = int(np.clip(round(crb1.shape[0] - 1 - pos[1]), 1, crb1.shape[0] - 2))
    j = int(np.clip(round(pos[0]), 1, crb1.shape[1] - 2))
    Nm = float(N[usar].mean())
    out.update(sigma=s, pos=pos, N_medio=Nm, pixel=(i, j), crb=float(crb1[i, j]/np.sqrt(Nm)))
    return out


# ----------------------------------------------------------------- paso 1

def paso1_analizar_stacks(cfg, base, figuras_por_stack=True):
    out = _carpeta_resultados(cfg, base)
    diag = os.path.join(out, 'diagnostico'); os.makedirs(diag, exist_ok=True)
    filas = leer_puntos(cfg, base)
    psfs, modelos, filas_out = {}, {}, []

    # figura de control de las PSF usadas
    for fecha in sorted({f['fecha'] for f in filas}):
        fit, psf, ruta = _psf_fit(cfg, base, fecha, psfs)
        fig, ax = plt.subplots(1, 2, figsize=(8, 3.6))
        s = psf.shape[0]*cfg.PX_PSF_NM
        ax[0].imshow(psf, extent=[0, s, 0, s]); ax[0].set_title('PSF medida ' + fecha, fontsize=9)
        ax[1].imshow(fit['psf_fit'], extent=[0, s, 0, s]); ax[1].set_title('ajuste', fontsize=9)
        ax[1].plot(*fit['center'], '+', c='r', ms=12)
        plt.tight_layout(); plt.savefig(os.path.join(diag, 'PSF_%s.png' % fecha), dpi=80); plt.close(fig)

    for f in filas:
        fit, _, ruta_psf = _psf_fit(cfg, base, f['fecha'], psfs)
        n = rl.cargar_stack(f['ruta'], cfg.CANAL)
        a = analizar_stack(n, fit, cfg, sbr_respaldo=getattr(cfg, 'SBR_RESPALDO', {}).get(f['fecha']),
                           modelos=modelos)
        N, usar = a['N'], a['usar']
        fila = dict(punto=f['punto'], fecha=f['fecha'], archivo=f['archivo'],
                    frames=len(N), frames_validos=int(a['validos'].sum()), frames_usados=int(usar.sum()),
                    SBR_bleaching=a['sbr_bleach'], SBR_modelo=a['sbr_modelo'], origen_SBR=a['origen'],
                    fondo_por_frame=a['fondo'], psf=os.path.relpath(ruta_psf, base))
        if a['modo_cero'] != 'ninguno':
            fila.update(cero_dona=a['cero'], error_cero=a['err_cero'])
        if a['aviso']:
            fila['aviso'] = a['aviso']
            filas_out.append(fila); print('AVISO', f['archivo'], fila['aviso']); continue

        s, pos, crb = a['sigma'], a['pos'], a['crb']
        fila.update(N_medio=a['N_medio'], x_medio=float(pos[0]), y_medio=float(pos[1]),
                    sigma_diff=s['diff'], error_sigma_diff=s['diff']*s['rel_err'],
                    sigma_todos=s['all'], sigma_recta=s['detr'],
                    sigma_CRB=crb, sigma_sobre_CRB=s['diff']/crb, aviso='')
        filas_out.append(fila)
        print('punto %d  %-48s N=%6.0f  sigma=%5.2f +- %4.2f nm  CRB=%5.2f  SBR=%5.2f (%s)%s  frames %d/%d' %
              (f['punto'], f['archivo'][:48], a['N_medio'], s['diff'], s['diff']*s['rel_err'], crb,
               a['sbr_modelo'], a['origen'],
               ('  cero=%.1f %%' % (100*a['cero'])) if a['modo_cero'] != 'ninguno' else '',
               usar.sum(), len(N)))

        if figuras_por_stack:
            rk = a['r'][usar]
            t = np.arange(len(N))
            fig, ax = plt.subplots(3, 1, figsize=(7, 6.5), sharex=True)
            ax[0].plot(t, N, '.-', c=GRIS, ms=3); ax[0].plot(t[usar], N[usar], 'o', c=AZUL, ms=4)
            ax[0].axhline(cfg.N_MIN, c='r', lw=0.8); ax[0].set_ylabel('N')
            ax[0].set_title('%s  (gris: todos; azul: usados)' % f['archivo'][:60], fontsize=8)
            ax[1].plot(t[usar], rk[:, 0], 'o-', ms=3); ax[1].set_ylabel('x (nm)')
            ax[2].plot(t[usar], rk[:, 1], 'o-', ms=3); ax[2].set_ylabel('y (nm)'); ax[2].set_xlabel('frame')
            plt.tight_layout()
            plt.savefig(os.path.join(diag, 'punto%d_%s.png' % (f['punto'], _nombre_limpio(f['archivo']))),
                        dpi=70)
            plt.close(fig)

    claves = []
    for fo in filas_out:
        for k in fo:
            if k not in claves:
                claves.append(k)
    ruta = os.path.join(out, 'tabla_stacks.csv')
    with open(ruta, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=claves); w.writeheader(); w.writerows(filas_out)
    print('\nGuardado:', ruta)
    return filas_out


# ----------------------------------------------------------------- estudio detallado de un archivo

COLOR_MOTIVO = {'': AZUL, 'shutter': '#9c9c9c', 'N < N_min': '#e0442b', 'N < 3 x fondo': '#f47230',
                'caida local': '#f2a600', 'borde del ROI': '#a35bd6'}


def _resolver_archivo(cfg, base, ruta, fecha):
    """Acepta ruta absoluta, relativa a la carpeta de la tecnica, o solo el nombre (busca en datos/<fecha>)."""
    candidatos = [ruta, os.path.join(base, ruta)]
    if fecha:
        candidatos.append(os.path.join(base, cfg.CARPETA_DATOS, fecha, ruta))
    for c in candidatos:
        if os.path.exists(c):
            return os.path.abspath(c)
    raise FileNotFoundError('No encuentro el archivo. Probe:\n  ' + '\n  '.join(candidatos))


def estudiar_stack(cfg, base, archivo, fecha=None, psf=None, sbr=None, cero=None,
                   guardar=True, mostrar=True):
    """
    Estudio detallado de UN archivo (.tif o .msr), este o no en puntos.csv.

    archivo : ruta completa, ruta relativa a la carpeta de la tecnica, o solo el nombre
              (entonces se busca en datos/<fecha>/)
    fecha   : clave de PSF_POR_FECHA / SBR_RESPALDO en config.py (opcional si se da psf y el
              stack tiene bleaching o se da sbr)
    psf     : ruta de una PSF (.tif, .npy o .msr) para usar en lugar de la de la fecha
    sbr     : SBR a usar en lugar del medido por bleaching
    cero    : cero de la dona a usar en lugar del estimado (solo RASTMIN)
    guardar : guarda figuras, resumen.txt y localizaciones.csv en
              resultados/estudios/<nombre del archivo>/
    mostrar : abre las figuras (plt.show) al terminar

    Hace exactamente el mismo analisis que el paso 1 (analizar_stack) y ademas grafica:
      1. PSF medida, ajuste, residuo, cortes 1D y la geometria (ROI, L, haces)
      2. Modelo: p_k de los K x K haces
      3. Traza: N por frame con el motivo de cada descarte y los umbrales; x(t), y(t)
      4. Localizaciones: dispersion en el tiempo, histograma 2D, histograma de N,
         mapa de CRB, conteos medidos vs modelo en cada haz y perfil del cero
    """
    ruta = _resolver_archivo(cfg, base, archivo, fecha)
    nombre = _nombre_limpio(ruta)

    # --- PSF
    if psf is not None:
        ruta_psf = _ruta(base, psf)
    elif fecha is not None and fecha in cfg.PSF_POR_FECHA:
        ruta_psf = _ruta(base, cfg.PSF_POR_FECHA[fecha])
    else:
        raise ValueError('Indica la PSF (PSF = ruta) o una FECHA que este en PSF_POR_FECHA de config.py.')
    psf_exp = rl.cargar_psf(ruta_psf, cfg.CANAL)
    tipo = 'full doughnut' if cfg.TIPO_PSF == 'dona' else 'gaussian'
    fit = rl.psf_fit_v2(psf_exp, cfg.PX_PSF_NM, 1, tipo)

    # --- analisis (identico al del paso 1)
    n = rl.cargar_stack(ruta, cfg.CANAL)
    sbr_resp = getattr(cfg, 'SBR_RESPALDO', {}).get(fecha) if fecha else None
    a = analizar_stack(n, fit, cfg, sbr_respaldo=sbr_resp, sbr=sbr, cero=cero, perfil_cero=True)
    N, r, usar, motivo, det = a['N'], a['r'], a['usar'], a['motivo'], a['detalle']
    t = np.arange(len(N))

    # --- resumen en texto
    lin = ['Archivo: ' + ruta, 'PSF:     ' + ruta_psf,
           'Frames:  %d en total, %d usados' % (len(N), usar.sum())]
    for m in ['shutter', 'N < N_min', 'N < 3 x fondo', 'caida local', 'borde del ROI']:
        k = int(np.sum(motivo == m))
        if k:
            lin.append('         %3d descartados por %s' % (k, m))
    lin.append('N_on = %.0f   fondo (bleaching) = %s' % (det['N_on'], '%.1f' % a['fondo'] if np.isfinite(a['fondo']) else 'sin frames de fondo'))
    lin.append('SBR = %.2f (%s)%s' % (a['sbr_modelo'], a['origen'],
               '   SBR por bleaching = %.2f' % a['sbr_bleach'] if np.isfinite(a['sbr_bleach']) else ''))
    if a['modo_cero'] != 'ninguno' or cero is not None:
        lin.append('Cero de la dona = %.2f %% %s' % (100*a['cero'], '+- %.2f %%' % (100*a['err_cero'])
                                                    if np.isfinite(a['err_cero']) else ''))
    if a['aviso']:
        lin.append('AVISO: ' + a['aviso'])
    else:
        s = a['sigma']
        lin += ['N medio (frames usados) = %.0f' % a['N_medio'],
                'Posicion media = (%.1f, %.1f) nm' % tuple(a['pos']),
                'sigma_diff  = %.2f +- %.2f nm   (el de la figura)' % (s['diff'], s['diff']*s['rel_err']),
                'sigma_todos = %.2f nm   (sin restar deriva)' % s['all'],
                'sigma_recta = %.2f nm   (restando una recta)' % s['detr'],
                'sigma minimo en ventanas de 15 (metodo viejo) = %s' % ('%.2f nm' % s['legacy_minwin']
                                                                      if np.isfinite(s['legacy_minwin']) else '-'),
                'sigma_CRB   = %.2f nm   ->  sigma/CRB = %.2f' % (a['crb'], s['diff']/a['crb'])]
    texto = '\n'.join(lin)
    print('\n' + texto + '\n')

    figs = {}
    L, ROI, K, px = cfg.L, cfg.ROI, cfg.K, cfg.PX_PSF_NM
    size = psf_exp.shape[0]*px
    ext = [0, size, 0, size]
    cx, cy = fit['center']

    # ===== 1. PSF
    fig = plt.figure(figsize=(12, 7.5)); figs['1_PSF'] = fig
    fig.suptitle('PSF  -  ' + os.path.basename(ruta_psf), fontsize=10)
    vmin, vmax = psf_exp.min(), psf_exp.max()
    psf_fit_px = fit['model'](rl._grid(size, px), *fit['popt']).reshape(psf_exp.shape)
    for k, (img, tit) in enumerate([(psf_exp, 'PSF medida'), (psf_fit_px, 'Ajuste'),
                                    (psf_exp - psf_fit_px, 'Residuo (medida - ajuste)')]):
        ax = fig.add_subplot(2, 3, k + 1)
        im = ax.imshow(img, extent=ext, cmap='viridis' if k < 2 else 'RdBu_r',
                       vmin=vmin if k < 2 else -np.abs(img).max(), vmax=vmax if k < 2 else np.abs(img).max())
        ax.plot(cx, cy, '+', c='r', ms=12); ax.set_title(tit, fontsize=9)
        ax.set_xlabel('x (nm)'); ax.set_ylabel('y (nm)'); plt.colorbar(im, ax=ax, fraction=0.046)
    # cortes 1D por el centro
    xs = np.arange(0, size, px)
    i0 = int(np.clip(round((size - px - cy)/px), 0, psf_exp.shape[0] - 1))
    j0 = int(np.clip(round(cx/px), 0, psf_exp.shape[1] - 1))
    fino = fit['psf_fit']; xf = np.arange(fino.shape[0])
    ifn = int(np.clip(round(fino.shape[0] - 1 - cy), 0, fino.shape[0] - 1)); jfn = int(np.clip(round(cx), 0, fino.shape[1] - 1))
    ax = fig.add_subplot(2, 3, 4)
    ax.plot(xs, psf_exp[i0, :], 'o', ms=3, c=GRIS, label='medida'); ax.plot(xf, fino[ifn, :], '-', c=AZUL, label='ajuste')
    ax.axvline(cx, c='r', lw=0.6); ax.axhline(fit['b'], c=GRIS, ls=':', lw=0.8, label='fondo b')
    ax.set_title('Corte en x por el centro', fontsize=9); ax.set_xlabel('x (nm)'); ax.legend(fontsize=7)
    ax = fig.add_subplot(2, 3, 5)
    ax.plot(xs[::-1], psf_exp[:, j0], 'o', ms=3, c=GRIS, label='medida'); ax.plot(xf[::-1], fino[:, jfn], '-', c=AZUL, label='ajuste')
    ax.axvline(cy, c='r', lw=0.6); ax.axhline(fit['b'], c=GRIS, ls=':', lw=0.8)
    ax.set_title('Corte en y por el centro', fontsize=9); ax.set_xlabel('y (nm)')
    # geometria: ROI, L y haces sobre la PSF ajustada
    ax = fig.add_subplot(2, 3, 6)
    ax.imshow(fino, extent=[0, fino.shape[1], 0, fino.shape[0]], cmap='viridis')
    x0r, y0r = cx - ROI/2, cy - ROI/2
    ax.add_patch(plt.Rectangle((x0r, y0r), ROI, ROI, fill=False, ec='w', lw=1.2, label='ROI'))
    xe, ye = rl.excitation_positions(K, L)
    ax.plot((xe + x0r + (ROI - L)/2).ravel(), (ye + y0r + (ROI - L)/2).ravel(), '.', c='r', ms=4, label='haces')
    m = max(ROI, 300)
    ax.set_xlim(cx - m, cx + m); ax.set_ylim(cy - m, cy + m)
    ax.set_title('ROI %d nm y %d x %d haces (L = %d nm)' % (ROI, K, K, L), fontsize=9)
    ax.legend(fontsize=7, loc='upper right')
    fig.tight_layout()

    # ===== 2. Modelo p_k
    fig, axs = plt.subplots(K, K, figsize=(8, 8)); figs['2_modelo_p'] = fig
    fig.suptitle('Modelo p_k(x, y) de cada haz  (SBR %.2f%s)' % (a['sbr_modelo'],
                 ', cero %.1f %%' % (100*a['cero']) if a['cero'] else ''), fontsize=10)
    for i in range(K):
        for j in range(K):
            axs[i, j].imshow(a['p'][i, j], extent=[0, ROI, 0, ROI], vmin=0, vmax=a['p'].max())
            axs[i, j].set_xticks([]); axs[i, j].set_yticks([])
    fig.tight_layout()

    # ===== 3. Traza
    fig, axs = plt.subplots(3, 1, figsize=(10, 8), sharex=True); figs['3_traza'] = fig
    fig.suptitle(os.path.basename(ruta), fontsize=9)
    ax = axs[0]
    ax.plot(t, N, '-', c='#d0d0d0', lw=0.8, zorder=1)
    for m, col in COLOR_MOTIVO.items():
        sel = motivo == m
        if sel.any():
            ax.plot(t[sel], N[sel], 'o', ms=4, c=col, zorder=3,
                    label=('usados (%d)' % sel.sum()) if m == '' else '%s (%d)' % (m, sel.sum()))
    ax.axhline(cfg.N_MIN, c='#e0442b', lw=0.8, ls='--')
    ax.axhline(det['umbral_fondo'], c='#f47230', lw=0.8, ls='--')
    ax.plot(t, det['frac_local']*det['mediana_loc'], c='#f2a600', lw=0.8, ls='--')
    ax.set_ylabel('N (fotones por frame)')
    ax.set_title('Lineas: N_min (rojo), 3 x fondo (naranja), %.1f x mediana movil (amarillo)' % det['frac_local'],
                 fontsize=8)
    ax.legend(fontsize=7, ncol=3, loc='upper right')
    for k, lab in enumerate(['x (nm)', 'y (nm)']):
        ax = axs[k + 1]
        ax.plot(t, r[:, k], '.', c='#d0d0d0', ms=4, label='todos los frames')
        ax.plot(t[usar], r[usar, k], 'o-', c=AZUL, ms=3, lw=0.8, label='usados')
        if not a['aviso']:
            ax.axhline(a['pos'][k], c=TINTA, lw=0.6, ls=':')
        ax.set_ylabel(lab); ax.set_ylim(-0.03*ROI, 1.03*ROI)
    axs[1].legend(fontsize=7, loc='upper right'); axs[2].set_xlabel('frame')
    fig.tight_layout()

    # ===== 4. Localizaciones
    fig = plt.figure(figsize=(12, 7.5)); figs['4_localizaciones'] = fig
    fig.suptitle(os.path.basename(ruta), fontsize=9)
    rk = r[usar]
    ax = fig.add_subplot(2, 3, 1)
    if len(rk):
        sc = ax.scatter(rk[:, 0], rk[:, 1], c=t[usar], cmap='viridis', s=14)
        plt.colorbar(sc, ax=ax, fraction=0.046, label='frame')
        if not a['aviso']:
            ax.plot(*a['pos'], 'x', c='r', ms=10)
    ax.set_xlim(0, ROI); ax.set_ylim(0, ROI); ax.set_aspect('equal')
    ax.set_title('Localizaciones usadas (color = tiempo)', fontsize=9); ax.set_xlabel('x (nm)'); ax.set_ylabel('y (nm)')
    ax = fig.add_subplot(2, 3, 2)
    if len(rk) and not a['aviso']:
        w = max(6*a['sigma']['all'], 10)
        h = ax.hist2d(rk[:, 0], rk[:, 1], bins=20, range=[[a['pos'][0] - w, a['pos'][0] + w],
                                                         [a['pos'][1] - w, a['pos'][1] + w]], cmap='viridis')
        plt.colorbar(h[3], ax=ax, fraction=0.046); ax.set_aspect('equal')
    ax.set_title('Histograma 2D (zoom)', fontsize=9); ax.set_xlabel('x (nm)'); ax.set_ylabel('y (nm)')
    ax = fig.add_subplot(2, 3, 3)
    ax.hist(N[N > 0], bins=25, color='#d0d0d0', label='todos (N > 0)')
    ax.hist(N[usar], bins=25, color=AZUL, alpha=0.8, label='usados')
    if not a['aviso']:
        ax.axvline(a['N_medio'], c=TINTA, lw=0.8)
    ax.set_title('Histograma de N', fontsize=9); ax.set_xlabel('N'); ax.legend(fontsize=7)
    ax = fig.add_subplot(2, 3, 4)
    Nref = a['N_medio'] if not a['aviso'] else 1000
    im = ax.imshow(a['crb1']/np.sqrt(Nref), extent=[0, ROI, 0, ROI], cmap='magma_r',
                   vmax=np.nanpercentile(a['crb1']/np.sqrt(Nref), 95))
    plt.colorbar(im, ax=ax, fraction=0.046, label='nm')
    if not a['aviso']:
        ax.plot(*a['pos'], 'x', c='c', ms=10)
    ax.set_title('Mapa de CRB a N = %.0f' % Nref, fontsize=9); ax.set_xlabel('x (nm)'); ax.set_ylabel('y (nm)')
    if not a['aviso']:
        i, j = a['pixel']
        medido = (n[usar].sum(0)/n[usar].sum()).reshape(K, K)
        modelo = a['p'][:, :, i, j]
        ax = fig.add_subplot(2, 3, 5)
        mx = max(medido.max(), modelo.max())
        im = ax.imshow(np.hstack([medido, np.full((K, 1), np.nan), modelo]), vmin=0, vmax=mx, cmap='viridis')
        plt.colorbar(im, ax=ax, fraction=0.046)
        ax.set_title('Fraccion de fotones por haz\nmedida (izq) vs modelo en la posicion media (der)', fontsize=8)
        ax.set_xticks([]); ax.set_yticks([])
    ax = fig.add_subplot(2, 3, 6)
    if a['perfil_cero'] is not None:
        g, ll = a['perfil_cero']
        ax.plot(100*g, ll - ll.max(), 'o-', ms=3, c=AZUL); ax.axvline(100*a['cero'], c=TINTA, lw=0.8)
        ax.set_ylim(max((ll - ll.max()).min(), -50), 2)
        ax.set_title('Perfil de verosimilitud del cero', fontsize=9); ax.set_xlabel('cero de la dona (%)')
        ax.set_ylabel('log L - max')
    else:
        ax.axis('off')
        ax.text(0, 1, texto, fontsize=7, va='top', family='monospace', transform=ax.transAxes)
    fig.tight_layout()

    # --- guardar
    if guardar:
        carpeta = os.path.join(_carpeta_resultados(cfg, base), 'estudios', nombre)
        os.makedirs(carpeta, exist_ok=True)
        for k, f in figs.items():
            f.savefig(os.path.join(carpeta, k + '.png'), dpi=110)
        with open(os.path.join(carpeta, 'resumen.txt'), 'w', encoding='utf-8') as fh:
            fh.write(texto + '\n')
        with open(os.path.join(carpeta, 'localizaciones.csv'), 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh); w.writerow(['frame', 'N', 'x_nm', 'y_nm', 'usado', 'motivo_descarte'])
            for k in range(len(N)):
                w.writerow([k, '%.0f' % N[k], '%.0f' % r[k, 0], '%.0f' % r[k, 1], int(usar[k]), motivo[k]])
        print('Guardado en:', carpeta)
    if mostrar:
        plt.show()
    else:
        for f in figs.values():
            plt.close(f)
    a.update(texto=texto, figuras=figs, fit=fit)
    return a


# ----------------------------------------------------------------- paso 2

def paso2_curva_teorica(cfg, base):
    out = _carpeta_resultados(cfg, base)
    ruta = _ruta(base, cfg.CURVA_PSF)
    psf = rl.cargar_psf(ruta, cfg.CANAL)
    tipo = 'full doughnut' if cfg.TIPO_PSF == 'dona' else 'gaussian'
    fit = rl.psf_fit_v2(psf, cfg.PX_PSF_NM, 1, tipo)
    cero = getattr(cfg, 'CURVA_CERO', 0.0)
    p, _ = rl.generate_p_array_v2(fit, cfg.K, cfg.L, cfg.ROI, cfg.CURVA_SBR, 1, 'fit', cero=cero)
    crb1 = rl.crb_from_p(p, 1.0)
    c = crb1.shape[0]//2
    N = np.logspace(2, 3.65, 60)
    crb = crb1[c, c]/np.sqrt(N)
    tot = np.sqrt(crb**2 + cfg.SIGMA_STAB**2)
    ruta_out = os.path.join(out, 'curva_crb.csv')
    with open(ruta_out, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh); w.writerow(['N', 'sigma_CRB_nm', 'sigma_total_nm'])
        for a, b, d in zip(N, crb, tot):
            w.writerow(['%.1f' % a, '%.4f' % b, '%.4f' % d])
    print('CRB en el centro del ROI: %.2f nm a N=1000 (PSF %s, SBR %.2f, cero %.1f %%)' %
          (crb1[c, c]/np.sqrt(1000), os.path.relpath(ruta, base), cfg.CURVA_SBR, 100*cero))
    print('Guardado:', ruta_out)
    return N, crb, tot


# ----------------------------------------------------------------- paso 3

def calcular_puntos(cfg, base):
    out = _ruta(base, cfg.CARPETA_RESULTADOS)
    tabla = [r for r in csv.DictReader(open(os.path.join(out, 'tabla_stacks.csv'), encoding='utf-8'))]
    puntos = {}
    for r in tabla:
        if r.get('sigma_diff') in (None, ''):
            continue
        puntos.setdefault(int(r['punto']), []).append(r)
    filas = []
    for k in sorted(puntos):
        g = puntos[k]
        N = np.array([float(r['N_medio']) for r in g]); s = np.array([float(r['sigma_diff']) for r in g])
        c = np.array([float(r['sigma_CRB']) for r in g])
        filas.append(dict(punto=k, n_stacks=len(g), N_medio=N.mean(), N_std=N.std(ddof=1) if len(g) > 1 else 0,
                          sigma_medio=s.mean(), sigma_std=s.std(ddof=1) if len(g) > 1 else 0,
                          sigma_sobre_CRB_medio=float(np.mean(s/c)),
                          stacks=' | '.join(r['fecha'] + '/' + r['archivo'] for r in g)))
    return filas, tabla


def paso3_figura(cfg, base, mostrar=True):
    out = _ruta(base, cfg.CARPETA_RESULTADOS)
    filas, tabla = calcular_puntos(cfg, base)
    curva = np.array([[float(x) for x in r] for r in list(csv.reader(open(os.path.join(out, 'curva_crb.csv'))))[1:]])
    Nt, crb, tot = curva[:, 0], curva[:, 1], curva[:, 2]

    fig, a = plt.subplots(figsize=(6.6, 5))
    a.fill_between(Nt, crb, tot, color=TINTA, alpha=0.12, lw=0, label='σ_stab = %.1f nm' % cfg.SIGMA_STAB)
    a.plot(Nt, crb, '-', c=TINTA, lw=2, label=cfg.ETIQUETA_CURVA)
    a.plot(Nt, tot, '--', c=TINTA, lw=1.2, label='σ_total = √(σ_CRB² + σ_stab²)')
    if cfg.MOSTRAR_STACKS:
        Ns = [float(r['N_medio']) for r in tabla if r.get('sigma_diff')]
        Ss = [float(r['sigma_diff']) for r in tabla if r.get('sigma_diff')]
        a.plot(Ns, Ss, 'o', c=CELESTE, ms=4, mec='white', mew=0.5, label='cada stack', zorder=3)
    P = np.array([[f['N_medio'], f['N_std'], f['sigma_medio'], f['sigma_std']] for f in filas])
    a.errorbar(P[:, 0], P[:, 2], xerr=P[:, 1], yerr=P[:, 3], fmt='o', c=AZUL, ms=8, capsize=4,
               elinewidth=1.3, capthick=1.3, mec='white', mew=1, zorder=5,
               label='media ± desvío de los stacks de cada punto')
    a.set_xscale('log'); a.set_yscale('log')
    a.set_xlim(*cfg.EJE_N); a.set_ylim(*cfg.EJE_SIGMA)
    a.set_xlabel('N (fotones por localización)'); a.set_ylabel('σ de localización 2D (nm)')
    a.set_title(cfg.TECNICA, loc='left', fontweight='bold')
    a.grid(True, which='both', alpha=0.15); a.legend(fontsize=7.5, loc='lower left', frameon=False)
    plt.tight_layout()
    for ext in ('png', 'pdf'):
        plt.savefig(os.path.join(out, 'figura_sigma_vs_N.' + ext), dpi=150)

    ruta = os.path.join(out, 'puntos_resultado.csv')
    with open(ruta, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(filas[0].keys())); w.writeheader()
        for f in filas:
            w.writerow({k: ('%.3f' % v if isinstance(v, float) else v) for k, v in f.items()})
    for f in filas:
        print('punto %d: N = %6.0f ± %4.0f   sigma = %5.2f ± %4.2f nm   sigma/CRB = %.2f  (%d stacks)' %
              (f['punto'], f['N_medio'], f['N_std'], f['sigma_medio'], f['sigma_std'],
               f['sigma_sobre_CRB_medio'], f['n_stacks']))
    print('Guardado:', ruta, 'y figura_sigma_vs_N.png/.pdf')
    if mostrar:
        plt.show()
    return filas
