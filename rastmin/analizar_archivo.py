# -*- coding: utf-8 -*-
"""
ANALIZAR UN ARCHIVO SUELTO - para mirar en detalle una medicion (por ejemplo, la del dia),
sin que tenga que estar en puntos.csv ni en la carpeta datos/.

Hace el mismo analisis que el paso 1 (mismos criterios, mismo modelo, mismo sigma) y
muestra todas las figuras:
  1_PSF            PSF medida, ajuste, residuo, cortes en x e y, ROI y posiciones de los haces
  2_modelo_p       p_k(x, y) de cada haz
  3_traza          N por frame, coloreado segun por que se descarto cada frame
                   (shutter, N < N_min, N < 3 x fondo, caida local, borde), con los umbrales;
                   x(t) e y(t) de todos los frames y de los usados
  4_localizaciones dispersion (color = tiempo), histograma 2D, histograma de N, mapa de CRB,
                   fraccion de fotones por haz medida vs modelo, perfil del cero (RASTMIN)
e imprime un resumen (frames descartados por motivo, SBR, cero, N, sigma, CRB).

Uso: completar las opciones de abajo y correr con F5 en Spyder.
Se guarda todo en resultados/estudios/<nombre del archivo>/ (figuras, resumen.txt y
localizaciones.csv con frame, N, x, y, usado y motivo de descarte).
"""
import os, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, '..', 'comun'))
import config
import pipeline

# ---- que archivo (.tif exportado o .msr de Imspector)
# Ruta completa, p. ej. r'C:\Users\Luis1\Desktop\hoy\medicion_3.msr', o relativa a esta carpeta.
ARCHIVO = r'datos/mediciones_feas/N1000_C_RASTMIN_L100nm_dwt15ms_6x6_70uW.msr'

# ---- con que PSF y SBR de respaldo
FECHA = 'mediciones_feas'         # una fecha de PSF_POR_FECHA en config.py (usa esa PSF y su SBR_RESPALDO), o None
PSF = None               # ruta de la PSF del dia (.tif, .npy o .msr). Si se da, se usa en lugar de la de FECHA

# ---- valores a mano (None = como en el paso 1)
SBR = None               # None: por bleaching del stack (o SBR_RESPALDO de FECHA). Un numero: se usa ese
CERO = None              # solo RASTMIN. None: se estima. Un numero (fraccion: 0.05 = 5 %): se usa ese

# ---- cambios de config.py solo para este archivo, sin tocar config.py
# p. ej. si la medicion del dia tiene otro L:  CAMBIOS_CONFIG = {'L': 150, 'ROI': 150}
CAMBIOS_CONFIG = {}

GUARDAR = False         # guarda figuras y tablas en resultados/estudios/<archivo>/

cfg = pipeline.config_con_cambios(config, CAMBIOS_CONFIG)
resultado = pipeline.estudiar_stack(cfg, AQUI, ARCHIVO, fecha=FECHA, psf=PSF, sbr=SBR, cero=CERO,
                                    guardar=GUARDAR, mostrar=True)
# 'resultado' queda en el explorador de variables de Spyder: N, r (posiciones), usar, motivo, sigma...
