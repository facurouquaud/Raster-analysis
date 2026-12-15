# -*- coding: utf-8 -*-
"""Corre los pasos 1, 2 y 3 seguidos."""
import os, sys
AQUI = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, AQUI)
sys.path.insert(0, os.path.join(AQUI, '..', 'comun'))
import config
import pipeline

pipeline.paso1_analizar_stacks(config, AQUI)
pipeline.paso2_curva_teorica(config, AQUI)
pipeline.paso3_figura(config, AQUI, mostrar=True)
