# -*- coding: utf-8 -*-
"""
PASO 1 - Analiza cada stack listado en puntos.csv.

Para cada stack: carga los conteos, mide el SBR, elige los frames validos, localiza
(MLE), calcula sigma (std de diferencias consecutivas / sqrt(2)) y la CRB en la
posicion y el N de ese stack.

Sale:  resultados/tabla_stacks.csv          una fila por stack
       resultados/diagnostico/*.png         N, x, y por frame de cada stack y las PSF
Correr en Spyder con F5 (o: python paso1_analizar_stacks.py). Tarda ~10-60 s.

ESTUDIO DETALLADO: poniendo nombres de archivo en ESTUDIAR, despues del paso 1 se hace el
estudio completo de esos stacks (PSF y ajuste, cortes, modelo p, traza de N con lo que se
descarto y por que, x(t), y(t), dispersion, histogramas, mapa de CRB, conteos medidos vs
modelo...). Las figuras se abren y se guardan en resultados/estudios/<archivo>/.
Para un archivo que NO esta en puntos.csv (una medicion del dia), usar analizar_archivo.py.
"""
import os, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, '..', 'comun'))
import config
import pipeline

FIGURAS_POR_STACK = True      # False: no guarda los diagnosticos simples (mas rapido)

# Stacks de puntos.csv para estudiar en detalle (nombre tal cual figura en puntos.csv).
# Ejemplo: ESTUDIAR = ['RASTED_L150nm_dwt3ms_3_6x6.msr - NI PCIe6353 #0 {0}.tif']
ESTUDIAR = []
SOLO_ESTUDIAR = False         # True: no corre el paso 1 de todos los stacks, solo los estudios

if not SOLO_ESTUDIAR:
    pipeline.paso1_analizar_stacks(config, AQUI, figuras_por_stack=FIGURAS_POR_STACK)
if ESTUDIAR:
    pipeline.estudiar_desde_puntos(config, AQUI, ESTUDIAR)
