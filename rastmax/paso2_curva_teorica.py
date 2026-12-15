# -*- coding: utf-8 -*-
"""
PASO 2 - Curva teorica sigma_CRB(N), con la PSF de referencia y el SBR de config.py
(CURVA_PSF, CURVA_SBR), evaluada en el centro del ROI. Agrega la curva
sigma_total = sqrt(sigma_CRB^2 + SIGMA_STAB^2) para la banda de estabilizacion.

Sale:  resultados/curva_crb.csv
"""
import os, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, '..', 'comun'))
import config
import pipeline

pipeline.paso2_curva_teorica(config, AQUI)
