"""Utilidades compartidas de configuración y guardado de gráficas."""

from pathlib import Path
import matplotlib.pyplot as plt


def configure_matplotlib(interactive=False):
    """Configura el estilo global de matplotlib."""
    if not interactive:
        plt.switch_backend("Agg")
    plt.rcParams.update({"figure.dpi": 110, "axes.grid": True, "grid.alpha": 0.3})


def save_or_show(fig, output_dir, filename, show=False, dpi=150):
    """Guarda la figura en output_dir/filename y opcionalmente la muestra."""
    out_path = Path(output_dir) / filename
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    if show:
        plt.show()
    else:
        plt.close(fig)
    return out_path
