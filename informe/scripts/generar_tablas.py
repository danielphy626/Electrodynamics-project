# -*- coding: utf-8 -*-
"""Tablas LaTeX del informe a partir de informe/datos/ (ver generar_resultados.py)."""
import json, pathlib
import numpy as np

RAIZ = pathlib.Path(__file__).resolve().parents[2]
DAT, TAB = RAIZ/'informe'/'datos', RAIZ/'informe'/'tablas'
TAB.mkdir(exist_ok=True)
R = json.loads((DAT/'resultados.json').read_text(encoding='utf-8'))
# Valores publicados en S1 (material suplementario de Mosig, tablas A y B)
S1_PUB = {'10': ([3.47, 1.65, 1.75, 2.86, 3.26, 3.38, 3.27, 3.35, 3.33],
                 [None, 9.34, 5.31, 3.18, 3.26, 3.29, 3.31, 3.33, 3.33]),
          '20': ([0.86, 0.39, 0.40, 0.52, 0.60, 0.70, 0.80, 0.83, 0.80],
                 [None, 9.81, 5.31, 0.71, 0.75, 0.78, 0.80, 0.81, 0.81])}


def n(x, d=2):
    return f'{x:.{d}f}'.replace('.', ',')


def m(x, d=2):
    return f'${n(x, d)}$'


def z(c, d=2):
    r, x = c
    return f'${n(r, d)} {"+" if x >= 0 else "-"} j{n(abs(x), d)}$'


def pol(mag, ang, d=2):
    return f'${n(mag, d)}\\,\\angle\\,{n(ang, 1)}^\\circ$'


def auto(x):
    return n(x, 3) if abs(x) < 1 else n(x, 2)


def escribir(nombre, filas):
    (TAB/f'{nombre}.tex').write_text('\n'.join(' & '.join(f) + r' \\' for f in filas) + '\n', encoding='utf-8')
    print('tabla', nombre)


# T1. S1: error de (11) y (12) con celdas cuadradas
filas = []
for k, (i, j, *_ ) in enumerate(R['S1']['10']):
    fila = [f'$({i},{j})$']
    for f in ('10', '20', '40', '80'):
        _, _, ce, le = R['S1'][f][k]
        if f in S1_PUB:
            pc, pl = S1_PUB[f][0][k], S1_PUB[f][1][k]
            fila += [f'{n(ce)} ({n(pc)})', '--' if le is None else f'{n(le)} ({n(pl)})']
        else:
            fila += [auto(ce), '--' if le is None else auto(le)]
    filas.append(fila)
filas.append([r'\midrule $(k_0a)^2/12$']
             + [rf'\multicolumn{{2}}{{c}}{{{auto(R["S1_kd2_12"][f])}}}' for f in ('10', '20', '40', '80')])
escribir('tab_s1', filas)

# T3. S3: error de I_RMS (%) frente a N = 160 y diferencia Galerkin-PM con N = 40
S3 = R['S3']
filas = []
for clave, txt in (('onda_0', r'Onda plana, $\theta=0^\circ$'), ('onda_30', r'Onda plana, $\theta=30^\circ$'),
                   ('onda_60', r'Onda plana, $\theta=60^\circ$'), ('gen_1', r'Generador en $x=l/8$'),
                   ('gen_2', r'Generador en $x=l/4$'), ('gen_3', r'Generador en $x=3l/8$'),
                   ('gen_4', r'Generador en $x=l/2$')):
    Nc = '20' if clave.startswith('onda') else '24'
    fila = [txt]
    for G in ('1', '0'):
        v = S3[f'{G}_{clave}']
        fila += [f'${100*(v[N] - v["160"])/v["160"]:+.2f}$'.replace('.', ',') for N in (Nc, '40')]
    g40, p40 = S3[f'1_{clave}']['40'], S3[f'0_{clave}']['40']
    fila.append(f'${100*(p40 - g40)/g40:+.2f}$'.replace('.', ','))
    filas.append(fila)
escribir('tab_s3', filas)

# T4. Dipolo aislado: MoM de tiras frente a NEC-2 con dos radios equivalentes
d = R['dipolo']
filas = [[m(l), z(a, 1), z(b, 1), z(c, 1)] for l, a, b, c in zip(d['l'], d['mom'], d['nec'], d['nec_aeq_gal'])]
filas.append([r'\midrule Resonancia ($X_{\mathrm{in}}=0$)', f'${n(d["res_mom"], 4)}\\lambda$',
              f'${n(d["res_nec"], 4)}\\lambda$', f'${n(d["res_nec_aeq_gal"], 4)}\\lambda$'])
escribir('tab_dipolo', filas)

# T5. Yagi de 3 elementos: MoM de tiras frente a NEC-2
mo, ne, hp = R['mom_yagi'], R['nec_yagi'], R['hpbw']
filas = [[r'$Z_{\mathrm{in}}$ ($\Omega$)', z(mo['Z']), z(ne['Z']), z(R['nec_aeq_gal']['Z'])],
         [r'$D$ hacia $+y$ (dBi)', m(mo['D']), m(ne['G']), '--'],
         [r'F/B (dB)', m(mo['FB']), m(ne['FB']), '--'],
         [r'Ancho de haz a $-3$ dB, plano E', f'${n(hp["E_mom"], 1)}^\\circ$', f'${n(hp["E_nec"], 1)}^\\circ$', '--'],
         [r'Ancho de haz a $-3$ dB, plano H', f'${n(hp["H_mom"], 1)}^\\circ$', f'${n(hp["H_nec"], 1)}^\\circ$', '--'],
         [r'$P_{\mathrm{rad}}/P_{\mathrm{in}}$', m(mo['prad_pin'], 5), '--', '--'],
         [r'Incógnitas', m(mo['n'], 0), '$75$ segmentos', '$75$ segmentos']]
escribir('tab_yagi', filas)

# T6. Elementos: aislados (generador y onda plana normal, como S4) y dentro de la Yagi
filas = []
Ia = R['yagi_I'][1]
for k, (clave, nom, y) in enumerate((('reflector', 'Reflector', -0.25), ('activo', 'Activo', 0.0),
                                     ('director', 'Director', 0.20))):
    e, I = R['elementos'][clave], R['yagi_I'][k]
    rel = (I['fase'] - Ia['fase'] + 180) % 360 - 180
    filas.append([nom, m(e['L']), m(y), z(e['Z'], 1), pol(e['I_onda_mA'], e['fase_onda']),
                  pol(I['I_mA'], I['fase']), f'${n(rel, 1)}^\\circ$', m(R['yagi_irms'][k])])
escribir('tab_elementos', filas)

# T7. Contribución de cada elemento al campo lejano hacia ±y: sum(alpha_i d_i e^{±j k0 y_i}) en mA·λ
filas = []
F = {k: [complex(*c) for c in v] for k, v in R['fasores'].items()}
for k, nom in enumerate(('Reflector', 'Activo', 'Director')):
    filas.append([nom] + [pol(1e3*abs(F[s][k]), np.degrees(np.angle(F[s][k]))) for s in ('frente', 'espalda')])
tf, te = sum(F['frente']), sum(F['espalda'])
filas.append([r'\midrule Suma'] + [pol(1e3*abs(t), np.degrees(np.angle(t))) for t in (tf, te)])
filas.append([r'$20\log_{10}|\Sigma_{+y}/\Sigma_{-y}|$', rf'\multicolumn{{2}}{{c}}{{{m(20*np.log10(abs(tf)/abs(te)))} dB}}'])
escribir('tab_fasores', filas)

# T8. Convergencia de la Yagi con malla uniforme
filas = []
for c in (20, 30, 40, 60, 80, 120, 160):
    G, P = R['conv'][f'1_{c}'], R['conv'][f'0_{c}']
    filas.append([m(c, 0), m(G['n'], 0), z(G['Z']), z(P['Z']), m(G['D']), m(P['D']), m(G['FB']), m(P['FB'])])
escribir('tab_convergencia', filas)

# T9. Umbral tau de la aproximación híbrida (Yagi, λ/80, Galerkin)
filas = []
for k, v in R['tresh'].items():
    tau = float(k)
    t = r'$\infty$ (solo ec. (11))' if tau > 1e6 else m(tau, 2 if tau == 5.01 else 1)
    em = R['empates'].get(k)
    emp = f'{em["cerca"]} / {em["lejos"]}' if em else ('0 / 0' if tau in (1.5, 2.5, 4.5, 5.01, 5.5) else '--')
    if tau == 0:
        filas.append([t, r'\multicolumn{3}{c}{sin solución física: $|Z_{\mathrm{in}}| \sim 10^{30}\ \Omega$}', ''])
        continue
    filas.append([t, z(v['Z'], 3), m(v['D'], 3), m(v['FB']), emp])
escribir('tab_umbral', filas)

# T10. Pérdidas con Leontovich: MoM (tiras, Zs sobre la corriente total) y NEC-2 (hilo con σ)
filas = []
for p in R['perdidas']:
    rl = (1 - p['eta'])*p['Z'][0]
    fila = [m(p['Rs'], 3), m(100*p['eta']), m(100*p['eta_dip']), m(p['Z'][0]), m(p['G']), m(p['FB'])]
    if 'Z_nec' in p:
        rln = (1 - p['eta_nec'])*p['Z_nec'][0]
        fila += [m(100*p['eta_nec']), m(p['Z_nec'][0]), m(p['G_nec']), m(rl/rln, 3)]
    else:
        fila += ['--']*4
    filas.append(fila)
escribir('tab_perdidas', filas)
