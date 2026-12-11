"""Constantes físicas y parámetros de referencia para las simulaciones MoM."""

import numpy as np

# Constantes electromagnéticas en el vacío
ETA0 = 120.0 * np.pi          # Impedancia característica del espacio libre (Ω)
C0 = 3e8                      # Velocidad de la luz usada en la réplica de Mosig (m/s)
MU0 = 4e-7 * np.pi            # Permeabilidad magnética del vacío (H/m)

# Parámetros nominales para las simulaciones de la antena Yagi-Uda (λ = 1 m)
F_MHZ = 299.792458            # Frecuencia tal que λ = c / f = 1 m en NEC-2
W_DEFAULT = 0.01              # Ancho estándar de las tiras metálicas (en λ)
CELL_DEFAULT = 0.0125         # Tamaño de celda MoM estándar (≈ λ/80)
A_EQ_DEFAULT = W_DEFAULT / 4  # Radio de hilo equivalente a tira de ancho w (a = w/4)

# Paleta de colores consistente para gráficas comparativas
COLOR_MOM = "#1f6fb4"
COLOR_NEC = "#d1495b"
