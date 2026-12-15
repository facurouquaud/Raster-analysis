# -*- coding: utf-8 -*-
"""
config.py - parametros de RASTED. Es el UNICO archivo que hace falta editar.
Todas las rutas son relativas a esta carpeta (rasted/).
"""
TECNICA = 'RASTED'

# ---- geometria de la adquisicion
K = 6               # haces POR LADO (K*K = 36 en total)
L = 150             # lado del area barrida [nm]
ROI = 150           # region donde se busca la molecula [nm] (= L)
CANAL = '{0}'       # solo se usa si los datos son .msr

# ---- PSF (una por fecha; pixel 10 nm)
TIPO_PSF = 'gaussiana'      # 'gaussiana' (centro = maximo) o 'dona' (centro = minimo)
PX_PSF_NM = 10
PSF_POR_FECHA = {        # PSF STED ya procesada con fitpsf.py (pixel 10 nm)
    '131126': 'datos/131126/RASTED_PSF_STED300mW.npy',
    '181126': 'datos/181126/RASTED_PSF_STED300mW.npy',
    '191126': 'datos/191126/RASTED_PSF_STED300mW.npy',
    '201126': 'datos/201126/RASTED_PSF_STED300mW.npy',
}

# ---- SBR
MODO_SBR = 'bleaching'      # se mide en cada stack con los frames posteriores al bleaching
# Si el stack no tiene bleaching se usa la mediana de su dia. Estas medianas se
# calcularon con TODOS los stacks medidos ese dia (no solo los de esta carpeta).
SBR_RESPALDO = {'131126': 21.35, '181126': 16.37, '191126': 19.81, '201126': 17.89}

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
CURVA_PSF = 'datos/191126/RASTED_PSF_STED300mW.npy'   # PSF de referencia para la curva
CURVA_SBR = 20                            # SBR medido (mediana de RASTED)
ETIQUETA_CURVA = 'σ_CRB, PSF 191126 y SBR 20'
SIGMA_STAB = 1.5                          # nm, banda de estabilizacion
EJE_N = (90, 4500)
EJE_SIGMA = (0.5, 15)
# Nota: el ultimo punto (puntos.csv, punto 4) se armo con los 3 stacks de MENOR sigma
# con N entre 550 y 1000, no con el criterio de menor sigma/CRB de los demas puntos.
MOSTRAR_STACKS = False                    # True: dibuja tambien cada stack
