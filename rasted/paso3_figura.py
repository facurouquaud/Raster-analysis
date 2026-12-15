# -*- coding: utf-8 -*-
"""
PASO 3 - Promedia los stacks de cada punto (columna 'punto' de puntos.csv) y grafica
sigma vs N contra la curva del paso 2. Necesita haber corrido los pasos 1 y 2.

Sale:  resultados/puntos_resultado.csv       N y sigma de cada punto (media ± desvio)
       resultados/figura_sigma_vs_N.png/.pdf
"""
import os, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, '..', 'comun'))
import config
import pipeline

pipeline.paso3_figura(config, AQUI, mostrar=True)
