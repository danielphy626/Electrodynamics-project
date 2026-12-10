# -*- coding: utf-8 -*-
"""Datos de las Secciones 3 y 4 del informe (Electrodinámica II).

Ejecuta replica_mosing_mom.py SIN MODIFICARLO (runpy) y reutiliza sus funciones y
clases (MoM, tira, StripArray, make, yagi, mom, gain_fb, nec_run, barrido, ...).
Los estudios complementarios solo llaman a esas funciones con otros parámetros.

Uso, desde la raíz del repositorio:
    python informe/scripts/generar_resultados.py   # ~5 min, escribe informe/datos/
    python informe/scripts/generar_figuras.py      # figuras PDF en informe/figuras/
Requiere numpy>=2, matplotlib y PyNEC (pip install PyNEC).
"""
import contextlib, io, json, pathlib, runpy, sys, time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RAIZ = pathlib.Path(__file__).resolve().parents[2]
FIG, DAT = RAIZ/'informe'/'figuras', RAIZ/'informe'/'datos'
FIG.mkdir(parents=True, exist_ok=True)
DAT.mkdir(parents=True, exist_ok=True)
T0 = time.time()


def log(msg):
    sys.__stdout__.write(f'[{time.time() - T0:6.1f} s] {msg}\n')
    sys.__stdout__.flush()


# 1) Notebook original. plt.show() cierra sus figuras; solo se exporta el esquema
#    de la Yagi (dibujar_yagi) tal cual, con un lienzo algo menor para el PDF.
def _show(*args, **kwargs):
    for num in plt.get_fignums():
        f = plt.figure(num)
        if any(ax.get_title(loc='left').startswith('(a) Yagi') for ax in f.axes):
            f.set_size_inches(10.0, 4.32)
            f.savefig(FIG/'yagi_geometria.pdf', bbox_inches='tight')
    plt.close('all')


plt.show = _show
salida = io.StringIO()
with contextlib.redirect_stdout(salida):
    g = runpy.run_path(str(RAIZ/'replica_mosing_mom.py'), run_name='__main__')
(DAT/'salida_notebook.txt').write_text(salida.getvalue(), encoding='utf-8')
log('notebook ejecutado sin cambios')

StripArray, make, yagi, mom, gain_fb = (g[k] for k in ('StripArray', 'make', 'yagi', 'mom', 'gain_fb'))
nec_run, barrido, W, C0 = g['nec_run'], g['barrido'], g['W'], g['C0']
tira, tira_onda, con_gen, rmsmA = g['tira'], g['tira_onda'], g['con_generador'], g['rmsmA']
y3, arr3, a3, Z3 = g['y3'], g['arr3'], g['a3'], g['Z3']
R = {}      # escalares citados en el texto  -> resultados.json
C = {}      # curvas para las figuras        -> curvas.npz


def cplx(z):
    return [float(np.real(z)), float(np.imag(z))]


def por_tira(arr):
    ids = np.array([r[0] for r in arr.rt])
    return [np.where(ids == s)[0] for s in range(len(arr.strips))]


def irms_mA(v):
    return float(1e3*np.sqrt(np.mean(np.abs(v)**2)))


# 2a) S1: error de las ecs. (11)-(12) con celdas cuadradas, como en el notebook,
#     extendido a λ/40 y λ/80 con las mismas funciones (av_discr_gf, delta_psi)
def errores_s1(frac):
    a = 2*np.pi/frac
    filas = []
    for i, j in g['pares']:
        X, Y_ = np.float64(i*a), np.float64(j*a)
        r = np.hypot(X, Y_)
        st = g['av_discr_gf'](X, Y_, a, a, a, a)
        ex = st + g['delta_psi'](X, Y_, a)
        cerca = st + (-1j if r == 0 else (np.exp(-1j*r) - 1)/r)
        lejos = None if r == 0 else float(100*abs(np.exp(-1j*r)/r - ex)/abs(ex))
        filas.append([i, j, float(100*abs(cerca - ex)/abs(ex)), lejos])
    return filas


R['S1'] = {str(f): errores_s1(f) for f in (10, 20, 40, 80)}
R['S1_kd2_12'] = {str(f): float(100*(2*np.pi/f)**2/12) for f in (10, 20, 40, 80)}
log('S1')

# 2b) Curvas de la réplica (mismas llamadas que el notebook) para las figuras
C['ls'], C['Y_G'], C['Y_PM'] = g['ls'], g['Y'][True], g['Y'][False]
for k, v in g['ref'].items():
    C['ref_' + k] = v
C['lf'] = g['lf']
C['rcs_G'] = np.array([g['rcs'](l, True) for l in g['lf']])
C['rcs_PM'] = np.array([g['rcs'](l, False) for l in g['lf']])
for quitar in (True, False):
    for th in (0, 30, 60):
        m, a = tira_onda(th, sin_cos=quitar)
        C[f'fig5_{int(quitar)}_{th}'] = np.vstack([m.x, np.abs(a)])
for L in (0.25, 0.5, 1.0, 1.5, 2.0):
    m = tira(L, L/37.1, 74, C0, galerkin=False)
    a = m.resolver(m.onda_plana())
    C[f's4_{L}'] = np.vstack([m.x/L, np.abs(a), np.unwrap(np.angle(a))])
C['s4_lr'], C['s4_tot'], C['s4_re'], C['s4_im'] = (np.array(g[k]) for k in ('lr', 'tot', 're_', 'im_'))
C['jx10'], C['jx20'], C['jy20'] = g['jx10'], g['jx20'], g['jy20']
R['placa'] = dict(a10=float(g['m10'].a), b10=float(g['m10'].b))
for lado in (0.5, 1.0):
    _, jx, jy = g['resolver_placa'](lado, 20)
    C[f's5_cx_{lado}'], C[f's5_cy_{lado}'] = g['en_centros'](jx, jy)
log('curvas de la réplica')

# S3: curvas de convergencia y errores de I_RMS frente a N = 160 (tira de 2λ)
C['s3_Ns'], C['s3_Ng'] = np.arange(10, 41), np.arange(8, 41, 8)
for G in (True, False):
    for th in (0, 30, 60):
        C[f's3_onda_{int(G)}_{th}'] = np.array([rmsmA(tira_onda(th, G, N)[1]) for N in C['s3_Ns']])
    for k in (1, 2, 3, 4):
        C[f's3_gen_{int(G)}_{k}'] = np.array([rmsmA(con_gen(k, N, G)[1]) for N in C['s3_Ng']])
for k in (1, 2, 3, 4):
    for N in (40, 80):
        m, a = con_gen(k, N)
        C[f's3_I_{k}_{N}'] = np.vstack([np.r_[0, m.x, 2], np.r_[0, np.abs(a), 0]])
s3 = {}
for G in (True, False):
    for th in (0, 30, 60):
        s3[f'{int(G)}_onda_{th}'] = {N: rmsmA(tira_onda(th, G, N)[1]) for N in (20, 40, 160)}
    for k in (1, 2, 3, 4):
        s3[f'{int(G)}_gen_{k}'] = {N: rmsmA(con_gen(k, N, G)[1]) for N in (24, 40, 160)}
R['S3'] = {k: {str(N): float(x) for N, x in v.items()} for k, v in s3.items()}
log('S3')

# 2c) Yagi de 3 elementos (solución arr3, a3 del notebook)
idx = por_tira(arr3)
fe = [arr3.feed_index(s) for s in range(3)]
x_, y_, d_ = (np.array([r[k] for r in arr3.rt]) for k in (1, 2, 3))
C['yagi_x'], C['yagi_id'], C['yagi_a'] = x_, np.array([r[0] for r in arr3.rt]), a3
R['yagi_I'] = [dict(I_mA=float(1e3*abs(a3[i])), fase=float(np.degrees(np.angle(a3[i])))) for i in fe]
R['yagi_irms'] = [irms_mA(a3[ix]) for ix in idx]
Ymat = np.zeros((3, 3), complex)
for s in range(3):                       # admitancias de cortocircuito entre los 3 centros
    Ymat[:, s] = arr3.solve_gap(s)[0][fe]
R['Zmat'] = [[cplx(z) for z in fila] for fila in np.linalg.inv(Ymat)]
R['fasores'] = {lado: [cplx(np.sum(a3[ix]*d_[ix]*np.exp(sg*2j*np.pi*y_[ix]))) for ix in idx]
                for lado, sg in (('frente', 1), ('espalda', -1))}

R['elementos'] = {}                      # cada elemento aislado: generador y onda plana (S4)
for nombre, L in (('reflector', 0.50), ('activo', 0.47), ('director', 0.43)):
    N = make([dict(L=L, y=0.0)])[0]['N']
    m = tira(L, W, N, C0, galerkin=True)
    i0 = m.resolver(m.onda_plana())[N//2 - 1]
    R['elementos'][nombre] = dict(L=L, N=N, Z=cplx(mom([dict(L=L, y=0.0)])[2]),
                                  I_onda_mA=float(1e3*abs(i0)), fase_onda=float(np.degrees(np.angle(i0))))


def hpbw(D, i0):
    """Ancho a -3 dB alrededor del índice i0 de una curva muestreada cada 1°."""
    c, k1, k2 = D[i0] - 3.0, i0, i0
    while D[k1] > c:
        k1 -= 1
    while D[k2] > c:
        k2 += 1
    a1 = k1 + (c - D[k1])/(D[k1 + 1] - D[k1])
    a2 = k2 - 1 + (c - D[k2 - 1])/(D[k2] - D[k2 - 1])
    return float(a2 - a1)


D_xy, D_yz, n_xy, n_yz = g['D_xy'], g['D_yz'], g['n_xy'], g['n_yz']
C['D_xy'], C['D_yz'], C['G_xy'], C['G_yz'] = D_xy, D_yz, n_xy['gain'], n_yz['gain']
C['phi'], C['th'] = g['phi'], g['th']
R['hpbw'] = dict(E_mom=hpbw(D_xy, 90), H_mom=hpbw(D_yz, 270),
                 E_nec=hpbw(n_xy['gain'], 90), H_nec=hpbw(n_yz['gain'], 270))
R['mom_yagi'] = dict(Z=cplx(Z3), D=float(g['G3']), FB=float(g['FB3']), n=int(arr3.n),
                     prad_pin=float(arr3.radiated_power(a3)/g['Pin3']))
R['nec_yagi'] = dict(Z=cplx(n_xy['Zin']), G=float(n_xy['gain'][90]),
                     FB=float(n_xy['gain'][90] - n_xy['gain'][270]))
log('Yagi base')

# 2d) NEC-2: dipolo, segmentación y radio equivalente del hilo (a = w/4 por defecto)
R['dipolo'] = dict(l=[float(x) for x in g['ls5']], mom=[cplx(z) for z in g['Zm']],
                   nec=[cplx(z) for z in g['Zn']],
                   res_mom=float(g['resonancia'](g['ls5'], g['Zm'])),
                   res_nec=float(g['resonancia'](g['ls5'], g['Zn'])))
R['nec_seg'] = {str(s): cplx(nec_run(y3, seg_per_lambda=s)['Zin']) for s in (31, 51, 81)}
R['nec_radio'] = {f'{q:.2f}': cplx(nec_run(y3, a=q*W)['Zin']) for q in (0.20, 0.25, 0.30)}
log('NEC extra')


# 2e) Convergencia de la Yagi con el tamaño de celda, Galerkin y PM
def yagi_caso(strips, galerkin=True, tresh=3.5):
    arr = StripArray(strips, w=W, galerkin=galerkin, tresh=tresh)
    a, Z = arr.solve_gap(1)
    D, FB = gain_fb(arr, a)
    return dict(n=int(arr.n), Z=cplx(Z), D=float(D), FB=float(FB),
                irms=[irms_mA(a[ix]) for ix in por_tira(arr)])


R['conv'] = {}
for cpl in (20, 30, 40, 60, 80, 120, 160):
    for G in (True, False):
        R['conv'][f'{int(G)}_{cpl}'] = yagi_caso(make(y3, cell=1/cpl), G)
    log(f'convergencia {cpl} celdas/λ')

# 2f) Celda del generador: solo se refina el activo (reflector y director a λ/80)
base = make(y3)
R['gap'] = {}
for Na in (10, 16, 24, 32, 38, 48, 64, 96, 128):
    for G in (True, False):
        s = [dict(base[0]), dict(base[1], N=Na), dict(base[2])]
        dip = StripArray([dict(L=0.47, y=0.0, N=Na)], w=W, galerkin=G).solve_gap(0)[1]
        R['gap'][f'{int(G)}_{Na}'] = dict(yagi=yagi_caso(s, G)['Z'], dipolo=cplx(dip))
    log(f'celda del generador, N_activo = {Na}')

# 2g) Umbral de la aproximación híbrida (λ/80, Galerkin); 1e9 = ec. (11) en toda la matriz
R['tresh'] = {}
for tr in (0.0, 1.5, 2.5, 3.5, 4.0, 4.5, 5.0, 5.01, 5.5, 6.0, 10.0, 1e9):
    R['tresh'][str(tr)] = yagi_caso(make(y3), True, tresh=tr)
    log(f'tresh = {tr}')
# Empates: términos escalares de una misma tira a distancia nominal exacta τ·d
R['empates'] = {}
k0 = 2*np.pi
for tr in (3.5, 4.0, 5.0, 10.0):
    cerca = lejos = 0                    # misma aritmética que StripArray.matrix / psi_dyn
    for si, xi, _, di in arr3.rt:
        for sj, xj, _, dj in arr3.rt:
            Di, Dj = k0*di, k0*dj
            for oi, oj in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
                r = abs((k0*xi + oi*Di/2) - (k0*xj + oj*Dj/2))
                if si == sj and abs(r/max(Di, Dj) - tr) < 1e-6:
                    lejos, cerca = lejos + (r > tr*max(Di, Dj)), cerca + (r <= tr*max(Di, Dj))
    Zt = StripArray(make(y3), w=W, tresh=tr).matrix()
    R['empates'][str(tr)] = dict(cerca=int(cerca), lejos=int(lejos),
                                 asimetria=float(np.linalg.norm(Zt - Zt.T)/np.linalg.norm(Zt)))

# 2g') NEC-2 con el radio equivalente de una tira con corriente uniforme en el ancho:
#      Galerkin promedia en ambas celdas (GMD = w e^{-3/2}); PM en el eje (w/2 e^{-1})
for nombre, q in (('gal', np.exp(-1.5)), ('pm', 0.5*np.exp(-1.0))):
    R[f'nec_aeq_{nombre}'] = dict(q=float(q), Z=cplx(nec_run(y3, a=q*W)['Zin']))
Zd = np.array([nec_run([dict(L=l, y=0)], a=np.exp(-1.5)*W, feed=0)['Zin'] for l in g['ls5']])
R['dipolo']['nec_aeq_gal'] = [cplx(z) for z in Zd]
R['dipolo']['res_nec_aeq_gal'] = float(g['resonancia'](g['ls5'], Zd))
log('NEC con radio equivalente')

# 2h) Paramétricos: los del notebook (7.1-7.3) y la longitud del reflector (misma función barrido)
C['R_sr'], C['R_f'], C['R_n'] = g['R_ref'], g['R_f'], g['R_n']
C['R_Lr'] = barrido(np.round(np.arange(0.46, 0.5601, 0.01), 3), lambda v: yagi(Lr=v))
log('barrido de la longitud del reflector')

# 2i) Pérdidas (Leontovich): Z_in, eficiencia, directividad y ganancia G = D + 10 log10(η)
MU0, f0, Rs_l = g['MU0'], g['f0'], np.asarray(g['Rs'])
R['perdidas'] = []
for k, r in enumerate(Rs_l):
    arr, a, Z = mom(y3, Zs=r*(1 + 1j))
    Pin = 0.5*np.real(np.conj(a[arr.feed_index(1)]))
    eta = arr.radiated_power(a)/Pin
    D, FB = gain_fb(arr, a)
    fila = dict(Rs=float(r), Z=cplx(Z), eta=float(eta), D=float(D), FB=float(FB),
                G=float(D + 10*np.log10(eta)), eta_dip=float(g['eff']['Dipolo 0,47λ'][k]))
    if r <= 1:
        n = nec_run(y3, pattern='xy', sigma=np.pi*f0*MU0/r**2)
        fila.update(Z_nec=cplx(n['Zin']), G_nec=float(n['gain'][90]), eta_nec=float(g['eff_nec'][k]))
    R['perdidas'].append(fila)
log('pérdidas')


def _json(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


(DAT/'resultados.json').write_text(json.dumps(R, indent=1, default=_json, ensure_ascii=False),
                                   encoding='utf-8')
np.savez_compressed(DAT/'curvas.npz', **C)
log('resultados.json y curvas.npz escritos')
