"""Punto de entrada principal para ejecutar las simulaciones y generar las gráficas."""

import argparse
from pathlib import Path
import time

from src.experiments.leontovich_losses import run_leontovich_losses
from src.experiments.mosig_validation import run_mosig_validation
from src.experiments.yagi_analysis import run_yagi_analysis
from src.experiments.yagi_geometry import dibujar_yagi
from src.experiments.yagi_parametric import run_yagi_parametric
from src.plotting import configure_matplotlib


def parse_args():
    parser = argparse.ArgumentParser(
        description="Simulación electromagnética MoM (MPIE): réplica de Mosig (2024) y antena Yagi-Uda."
    )
    parser.add_argument(
        "--section",
        choices=["all", "mosig", "geometry", "yagi", "parametric", "losses"],
        default="all",
        help="Sección de la simulación a ejecutar (por defecto: all).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("outputs"),
        help="Carpeta donde se guardarán las gráficas generadas (por defecto: outputs).",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Muestra las gráficas en pantalla además de guardarlas en disco.",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    configure_matplotlib(interactive=args.show)
    args.output_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.perf_counter()
    if args.section in ("all", "mosig"):
        run_mosig_validation(args.output_dir, show=args.show)
    if args.section in ("all", "geometry"):
        dibujar_yagi(args.output_dir, show=args.show)
    if args.section in ("all", "yagi"):
        run_yagi_analysis(args.output_dir, show=args.show)
    if args.section in ("all", "parametric"):
        run_yagi_parametric(args.output_dir, show=args.show)
    if args.section in ("all", "losses"):
        run_leontovich_losses(args.output_dir, show=args.show)

    dt = time.perf_counter() - t0
    pngs = sorted(args.output_dir.glob("*.png"))
    print(f"\nSimulación completada en {dt:.1f} s. Gráficas en '{args.output_dir}': {len(pngs)} archivos.")


if __name__ == "__main__":
    main()
