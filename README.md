# Proyecto de Electrodinámica II — Método de los Momentos (MPIE) y Antena Yagi-Uda

**Integrantes:** Ángel Almonacid, Tomás Aparicio, Sergio Cifuentes, Daniel, Danny Perilla

Este proyecto implementa un solver electromagnético basado en la **Ecuación Integral de Potencial Mixto (MPIE)** resuelta mediante el **Método de los Momentos (MoM)** con funciones base *rooftop* en 2D/tiras metálicas planas. El trabajo se divide en dos bloques principales:

1. **Réplica y validación de Mosig (2024):** Reproducción de los resultados del artículo *Roger F. Harrington and the Method of Moments, Part 2: Electrodynamics* (J. R. Mosig, *IEEE Antennas & Propagation Magazine*, vol. 66, n.º 2, pp. 24–34, abril de 2024) y de su material suplementario (`DynamicPlate.m`), incorporando las integrales analíticas de la Parte 1 (electrostática).
2. **Extensión a antena Yagi-Uda con tiras metálicas:** Generalización del solver a múltiples tiras paralelas de distinta longitud alimentadas mediante un generador concentrado (*delta-gap*), cálculo de campo lejano, directividad, relación frente/espalda (F/B), estudios paramétricos de diseño y pérdidas óhmicas mediante la condición de contorno de **Leontovich**, con soporte opcional de validación cruzada frente a **NEC-2** (`PyNEC`).

---

## Descripción física y numérica de la simulación

### 1. Formulación MPIE y funciones de Green discretas
* **Discretización:** Las superficies conductoras planas en $z = 0$ se dividen en celdas rectangulares sobre las que se definen funciones de expansión tipo *rooftop* (en $x$ e $y$ para placas, o longitudinales en $x$ para tiras).
* **Aproximación dinámica (`DynMoM`):**
  * En **campo lejano** ($r > 3.5 \cdot \text{tamaño}$), la función de Green dinámica se evalúa directamente como $e^{-jk_0 r}/r$ (ec. 20).
  * En **campo cercano**, se extrae la singularidad estática $1/R$ mediante la identidad de Mosig (ec. 19): la parte singular se integra sobre la celda fuente (y sobre la celda de prueba en Galerkin) y la corrección regular $(e^{-jk_0 r} - 1)/r$ (con límite $-j$ en $r \to 0$) se suma en el centro.
* **Esquemas de prueba:**
  * **Galerkin:** Integración analítica exacta (`av_discr_gf` en [green_functions.py](src/green_functions.py)) basada en las primitivas dobles de la Parte 1, o cuadratura de Gauss-Legendre $4\times 4$ (`psi_stat` en [green_functions.py](src/green_functions.py)) en el solver `StripArray`.
  * **Point Matching (PM):** Evaluación puntual en el centro de la celda de prueba (`discr_gf`).

### 2. Excitaciones y observables
* **Onda plana:** Vector de excitación con incidencia $(\theta, \varphi)$ y polarización $\alpha$, usado para dispersión en tiras y placas y cálculo de sección recta de retrodispersión (RCS).
* **Generador concentrado (*delta-gap*):** Voltaje $V = 1\text{ V}$ aplicado en el *rooftop* central ($e_I = (4\pi j / \eta_0) V$), permitiendo obtener la impedancia de entrada $Z_{in} = V/\alpha_I$ y admitancia $Y_{in} = 1/Z_{in}$.
* **Campo lejano y directividad:** Cada *rooftop* actúa como un dipolo elemental de momento $d_i \alpha_i$. Integrando la densidad de potencia radiada $U(\theta, \varphi)$ sobre toda la esfera se obtiene $P_{rad}$, la directividad en dBi y la relación frente/espalda ($+y$ frente a $-y$).
* **Pérdidas por condición de Leontovich:** Se incorpora impedancia superficial $Z_s = R_s(1 + j)$ en la diagonal de la matriz $\mathbf{Z}$, evaluando la eficiencia de radiación $\eta = P_{rad} / P_{in}$ frente a la resistencia superficial $R_s$.

---

## Estructura del proyecto

```text
Electrodynamics-project/
├── main.py                                 # Punto de entrada CLI para ejecutar todas o algunas secciones
├── pyproject.toml                          # Metadatos del proyecto y dependencias
├── requirements.txt                        # Dependencias (numpy, matplotlib; PyNEC opcional)
├── README.md                               # Documentación del proyecto y resultados
├── src/
│   ├── __init__.py
│   ├── constants.py                        # Constantes físicas (ETA0, C0, MU0) y parámetros nominales
│   ├── green_functions.py                  # Primitivas analíticas, DynMoM y cuadratura Gauss 4x4
│   ├── mom_solver.py                       # Clase MoM generalizada (rooftops x/y, tira, placa, J_placa)
│   ├── strip_array.py                      # Clase StripArray para arreglos Yagi-Uda, campo lejano y ganancia
│   ├── nec_reference.py                    # Wrapper opcional para validación cruzada con PyNEC (NEC-2)
│   ├── plotting.py                         # Configuración de Matplotlib y guardado automático en outputs/
│   └── experiments/
│       ├── __init__.py
│       ├── mosig_validation.py             # Figs. 3–7, S1, S3–S5 de Mosig (2024) y Zin Yagi analítico
│       ├── yagi_geometry.py                # Esquema a escala de la Yagi-Uda y detalle de rooftops
│       ├── yagi_analysis.py                # Validación de dipolo, corrientes y diagramas E/H de la Yagi 3-el
│       ├── yagi_parametric.py              # Barridos: separación reflector, frecuencia y n.º elementos
│       └── leontovich_losses.py            # Eficiencia de radiación con pérdidas superficiales de Leontovich
├── outputs/                                # Carpeta con las 18 gráficas generadas (.png)
├── replica_mosing_mom.py                   # Script original exportado desde Colab (referencia)
├── Harrington_Electrostática-Electrodinámica.pdf
└── Roger_F._Harrington_and_the_Method_of_Moments_Part_2_Electrodynamics.pdf
```

---

## Requisitos e instalación

* Python $\ge 3.10$ (probado en Python 3.11.14 en el entorno Conda `gltb`).
* `numpy` ($\ge 1.24$) y `matplotlib` ($\ge 3.7$).
* `PyNEC` (opcional; si no está disponible en el entorno, el código desactiva automáticamente la curva de referencia NEC-2 y ejecuta toda la simulación MoM).

Instalación rápida con `pip`:

```bash
pip install -r requirements.txt
```

---

## Ejecución

Para ejecutar todas las simulaciones y generar las 18 gráficas en `outputs/`:

```bash
python main.py
```

Opciones disponibles en línea de comandos:

```bash
# Ejecutar una sección específica: all | mosig | geometry | yagi | parametric | losses
python main.py --section yagi

# Especificar otra carpeta de salida
python main.py --output-dir mis_graficas

# Mostrar las ventanas interactivas de matplotlib además de guardar en disco
python main.py --show
```

---

## Gráficas generadas en `outputs/` y resultados principales

### Parte 1 — Réplica de Mosig (2024) y material suplementario (`--section mosig`)
* `outputs/mosig_fig3_admitancia.png`: Admitancia de entrada $Y_{in}$ del dipolo de tira ($l/w = 74.2/2, N = 40$) con Galerkin y PM frente a la curva del artículo y los puntos de Harrington (error RMS $\approx 0.0024\text{ mS}$ en $\text{Re}(Y_{in})$ y $0.0025\text{ mS}$ en $\text{Im}(Y_{in})$).
* `outputs/mosig_fig4_rcs.png`: Sección recta de retrodispersión normalizada $\sigma/\lambda^2$ a incidencia normal.
* `outputs/mosig_fig5_incidencia_oblicua.png`: Corriente $|I|$ en tira de $2\lambda$ para $\theta = 0^\circ, 30^\circ, 60^\circ$ (comparando la convención sin $\cos\theta$ con las ecs. 23).
* `outputs/mosig_fig6_placa_10x10_cortes.png`: Cortes de $|J_x|/H_0$ en placa $\lambda\times\lambda$ ($10\times 10$).
* `outputs/mosig_fig7_placa_20x20_3d.png`: Mapas 3D (barras y superficie) de $|J_x|/H_0$ y $|J_y|/H_0$ en placa $\lambda\times\lambda$ ($20\times 20$).
* `outputs/mosig_s3_convergencia.png` y `outputs/mosig_s3_corrientes_n40_n80.png`: Estudio de convergencia (S3) en tira de $2\lambda$ con onda plana y generador concentrado.
* `outputs/mosig_s4_tira_corriente_fase.png` y `outputs/mosig_s4_tira_rms_longitud.png`: Magnitud, fase y corriente RMS frente a longitud eléctrica $L/\lambda$ (S4).
* `outputs/mosig_s5_placa_05lam_vectores.png` y `outputs/mosig_s5_placa_1lam_vectores.png`: Campos vectoriales $\text{Re}(\mathbf{J})$ e $\text{Im}(\mathbf{J})$ en escala lineal y logarítmica para placas $\lambda/2\times\lambda/2$ y $\lambda\times\lambda$ (S5).
* Además se imprimen en consola los valores de autoadmitancia de celda unitaria (`2.9732` Galerkin, `3.5255` PM), la tabla de errores S1 ($\lambda/10$ y $\lambda/20$) y la validación cruzada `Zin = 38.76 + 13.45j Ω` del solver analítico frente a `StripArray`.

### Parte 2 — Antena Yagi-Uda de tiras metálicas (`geometry`, `yagi`, `parametric`, `losses`)
* `outputs/yagi_00_esquema_geometria.png`: Planta a escala de la Yagi-Uda de 3 tiras ($L_r=0.50\lambda$, $L_d=0.47\lambda$, $L_{dir}=0.43\lambda$, $s_r=0.25\lambda$, $s_d=0.20\lambda$, $w=0.01\lambda$) y detalle de celdas *rooftop* y generador en el elemento activo ($N=38$).
* `outputs/yagi_01_corrientes_3el.png`: Distribución de corriente $|I(x)|$ en reflector, elemento activo y director.
* `outputs/yagi_02_diagrama_radiacion.png`: Diagramas polares de directividad (dBi) en plano E ($xy$) y plano H ($yz$). Para el diseño base: $Z_{in} = 38.8 + 13.4j\,\Omega$, ganancia $= 8.38\text{ dBi}$ y relación frente/espalda $\text{F/B} = 14.7\text{ dB}$.
* `outputs/yagi_03_barrido_reflector.png`: Barrido de separación reflector-activo $s_r/\lambda \in [0.10, 0.40]$ (máxima ganancia $8.43\text{ dBi}$ en $s_r = 0.200\lambda$; máximo $\text{F/B} = 23.2\text{ dB}$ en $s_r = 0.100\lambda$).
* `outputs/yagi_04_respuesta_frecuencia.png`: Respuesta en frecuencia normalizada $f/f_0 \in [0.90, 1.10]$ (banda con $\text{F/B} \ge 10\text{ dB}$ entre $f/f_0 = 0.94$ y $1.02$).
* `outputs/yagi_05_numero_elementos.png`: Ganancia frente al número total de elementos (de $5.57\text{ dBi}$ con 2 elementos hasta $12.77\text{ dBi}$ con 8 elementos).
* `outputs/yagi_06_perdidas_leontovich.png`: Eficiencia de radiación frente a resistencia superficial $R_s$ (condición de Leontovich) comparando la Yagi-Uda de 3 elementos y el dipolo aislado de $0.47\lambda$, con referencias de cobre a $300\text{ MHz}$ ($4.52\text{ m}\Omega$) y $10\text{ GHz}$ ($26.1\text{ m}\Omega$).
