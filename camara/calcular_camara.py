# -*- coding: utf-8 -*-
"""
calcular_camara.py - puntos experimentales y curva CRB de la CAMARA, con el codigo de
Giovanni (carpeta '../codigo CRB camara (Giovanni)'), en el mismo formato que las
otras tecnicas, para graficarlos juntos.

Lee (sin modificarlos):
  sigma_exp.xlsx           N total y sigma de cada molecula (12 moleculas, de a 3 por punto)
  prob_arr_forcam_MLE.npy  modelo p de la camara (5 x 5 pixeles de 112 nm, grilla de 1 nm)
Calcula, igual que cam_CRB_curve.py:
  - cada punto = media de 3 moleculas consecutivas; barras = np.std (como en su codigo)
  - SBR(N) = N / fondo(N) - 1, con fondo(N) = 0.0811 N + 36.95 (su ajuste)
  - sigma_CRB(N) en el centro, con la misma formula (equivalente a la de rast_lib.crb_from_p)
  La curva de cam_CRB_curve.npy solo llega a N = 500; aca se calcula de 100 a ~4470,
  y en el tramo comun coincide exactamente con la suya.
Sale: resultados/puntos_resultado.csv y resultados/curva_crb.csv
"""
import os, csv
import numpy as np
import openpyxl

AQUI = os.path.dirname(os.path.abspath(__file__))
GIO = os.path.join(AQUI, '..', 'codigo CRB camara (Giovanni)')

SIGMA = 'sigma custom fit'      # columna del Excel: 'sigma custom fit' o 'sigma picasso'
MOL_POR_PUNTO = 3
DDOF = 0                        # 0 = np.std como en el codigo de Giovanni; 1 = como las otras tecnicas
SIGMA_STAB = 1.5                # para la columna sigma_total (banda), igual que las otras tecnicas
M_BCKG, Q_BCKG = 0.08110981, 36.94920377
PX = 5                          # pixeles por lado del modelo


def sbr_camara(N):
    return N/(M_BCKG*N + Q_BCKG) - 1


def crb_centro(p, N):
    """sigma_CRB en el centro del modelo para N fotones (formula de crb_map de Giovanni)."""
    s = sbr_camara(N)
    c = p.shape[2]//2
    q = p[:, :, c-3:c+4, c-3:c+4]                       # alcanza con un entorno del centro
    q = q*(s/(s + 1)) + 1/PX**2*(1/(s + 1))
    dpdy, dpdx = np.gradient(q, -1, 1, axis=(2, 3))
    A = (dpdx**2/q).sum((0, 1)); B = (dpdy**2/q).sum((0, 1))
    C = (dpdx*dpdy/q).sum((0, 1)); D = ((dpdx**2 + dpdy**2)/q).sum((0, 1))
    return float((np.sqrt(1/(2*N))*np.sqrt(D/(A*B - C**2)))[3, 3])


if __name__ == '__main__':
    out = os.path.join(AQUI, 'resultados'); os.makedirs(out, exist_ok=True)

    # --- puntos
    ws = openpyxl.load_workbook(os.path.join(GIO, 'sigma_exp.xlsx'), data_only=True).active
    filas = list(ws.iter_rows(values_only=True))
    col = {k: i for i, k in enumerate(filas[0])}
    datos = [(float(r[col['ph tot']]), float(r[col[SIGMA]])) for r in filas[1:] if r[0] is not None]
    with open(os.path.join(out, 'puntos_resultado.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['punto', 'n_stacks', 'N_medio', 'N_std', 'sigma_medio', 'sigma_std'])
        for k in range(len(datos)//MOL_POR_PUNTO):
            g = np.array(datos[k*MOL_POR_PUNTO:(k + 1)*MOL_POR_PUNTO])
            w.writerow([k + 1, MOL_POR_PUNTO, '%.3f' % g[:, 0].mean(), '%.3f' % g[:, 0].std(ddof=DDOF),
                        '%.3f' % g[:, 1].mean(), '%.3f' % g[:, 1].std(ddof=DDOF)])
            print('punto %d: N = %6.0f +- %4.0f   sigma = %5.2f +- %4.2f nm' %
                  (k + 1, g[:, 0].mean(), g[:, 0].std(ddof=DDOF), g[:, 1].mean(), g[:, 1].std(ddof=DDOF)))

    # --- curva
    p = np.load(os.path.join(GIO, 'prob_arr_forcam_MLE.npy'))
    ref = np.load(os.path.join(GIO, 'cam_CRB_curve.npy'))
    dif = max(abs(crb_centro(p, n) - s)/s for n, s in zip(ref[0, ::10], ref[1, ::10]))
    print('Control contra cam_CRB_curve.npy (N 100-500): diferencia maxima %.1e' % dif)
    N = np.logspace(2, 3.65, 60)
    crb = np.array([crb_centro(p, n) for n in N])
    with open(os.path.join(out, 'curva_crb.csv'), 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh); w.writerow(['N', 'sigma_CRB_nm', 'sigma_total_nm'])
        for a, b in zip(N, crb):
            w.writerow(['%.1f' % a, '%.4f' % b, '%.4f' % np.sqrt(b**2 + SIGMA_STAB**2)])
    print('CRB a N = 1000: %.2f nm' % crb_centro(p, 1000))
    print('Guardado en', out)
