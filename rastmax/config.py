# -*- coding: utf-8 -*-
"""
config.py - parametros de RASTMAX. Es el UNICO archivo que hace falta editar.
Todas las rutas son relativas a esta carpeta (rastmax/).
"""
TECNICA = 'RASTMAX'

# ---- geometria de la adquisicion
K = 6               # haces POR LADO (K*K = 36 en total)
L = 600             # lado del area barrida [nm]
ROI = 600           # region donde se busca la molecula [nm] (= L)
CANAL = '{7}'       # solo se usa si los datos son .msr

# ---- PSF (una por fecha; pixel 10 nm)
TIPO_PSF = 'gaussiana'      # 'gaussiana' (centro = maximo) o 'dona' (centro = minimo)
PX_PSF_NM = 10
PSF_POR_FECHA = {
    '021126': 'datos/021126/AVG-PSF.tif',
    '261026': 'datos/261026/AVG-PSF.tif',
    '301026': 'datos/301026/AVG-PSF.tif',
}

# ---- SBR
MODO_SBR = 'bleaching'      # se mide en cada stack con los frames posteriores al bleaching
# Si el stack no tiene bleaching se usa la mediana de su dia. Estas medianas se
# calcularon con TODOS los stacks medidos ese dia (no solo los de esta carpeta).
SBR_RESPALDO = {'021126': 12.11, '261026': 30.82, '301026': 14.41}

# ---- seleccion de frames
N_MIN = 100                 # fotones minimos por frame
DESCARTAR_PRIMEROS = 3      # frames iniciales descartados (vibracion del shutter); 0 = ninguno
BORDE_NM = 2                # se descartan localizaciones a menos de 2 nm del borde del ROI
MIN_FRAMES = 5              # un stack necesita al menos 5 frames usados

# ---- datos y resultados
CARPETA_DATOS = 'datos'
ARCHIVO_PUNTOS = 'puntos.csv'        # que stacks forman cada punto
CARPETA_RESULTADOS = 'resultados'

# ---- curva teorica y figura
CURVA_PSF = 'datos/301026/AVG-PSF.tif'   # PSF de referencia para la curva
CURVA_SBR = 14                            # SBR medido (mediana de RASTMAX)
ETIQUETA_CURVA = 'σ_CRB, PSF 301026 y SBR 14'
SIGMA_STAB = 1.5                          # nm, banda de estabilizacion
EJE_N = (90, 4500)
EJE_SIGMA = (0.5, 15)
MOSTRAR_STACKS = False                    # True: dibuja tambien cada stack
