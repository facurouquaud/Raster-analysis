# -*- coding: utf-8 -*-
"""
config.py - parametros de RASTMIN (mediciones 'feas'). Es el UNICO archivo que hace falta editar.
Todas las rutas son relativas a esta carpeta (rastmin/).
"""
TECNICA = 'RASTMIN'

# ---- geometria de la adquisicion
K = 6               # haces POR LADO (K*K = 36 en total)
L = 100             # lado del area barrida [nm]
ROI = 100           # region donde se busca la molecula [nm] (= L)
CANAL = '{7}'       # canal del .msr con los conteos 6x6

# ---- PSF: se lee el .msr de 16 frames, se promedia y se recorta a 900 nm
#      alrededor del minimo de la dona (no hace falta exportar nada desde Fiji)
TIPO_PSF = 'dona'
PX_PSF_NM = 10
PSF_POR_FECHA = {'mediciones_feas': 'datos/mediciones_feas/PSFXY_16frame_1-8um_MIN.msr'}

# ---- SBR: el SBR de siempre, (N_on - fondo)/fondo.
# Si un stack tiene frames de fondo despues del bleaching, se mide ahi. Las mediciones
# 'feas' no tienen bleaching, asi que se usa el SBR del box plot de RASTMIN: 12.9
# (IQR 11.2-15.3, n = 20), redondeado a 13.
SBR_RESPALDO = {'mediciones_feas': 13.0}
REDONDEAR_SBR = False       # usar el SBR tal cual (RASTMAX y RASTED lo redondean a una grilla)

# ---- cero imperfecto de la dona
# El modelo agrega a cada haz una intensidad constante CERO * pico de la PSF.
#   'por_stack': se estima en cada stack por verosimilitud, con el SBR fijo (recomendado:
#                el cero cambia de un stack a otro, 3.6-6.8 %, mas que su error, 0.1-0.4 %)
#   'fijo'     : se usa CERO_DONA en todos los stacks
#   'ninguno'  : cero perfecto (modelo viejo; subestima la CRB y sesga sigma)
MODO_CERO = 'por_stack'
CERO_DONA = 0.049           # solo para MODO_CERO = 'fijo': mediana de los 15 stacks

# ---- seleccion de frames
N_MIN = 100
DESCARTAR_PRIMEROS = 3      # frames iniciales descartados (vibracion del shutter); 0 = ninguno
BORDE_NM = 2
MIN_FRAMES = 5

# ---- datos y resultados
CARPETA_DATOS = 'datos'
ARCHIVO_PUNTOS = 'puntos.csv'
CARPETA_RESULTADOS = 'resultados'

# ---- curva teorica y figura
CURVA_PSF = 'datos/mediciones_feas/PSFXY_16frame_1-8um_MIN.msr'
CURVA_SBR = 13.0            # SBR del box plot
CURVA_CERO = 0.049          # mediana del cero estimado en los 15 stacks (IQR 4.3-6.3 %)
ETIQUETA_CURVA = 'σ_CRB, PSF del día, SBR 13, cero de la dona 4.9 %'
SIGMA_STAB = 1.5
EJE_N = (150, 4500)
EJE_SIGMA = (0.3, 12)
MOSTRAR_STACKS = False
