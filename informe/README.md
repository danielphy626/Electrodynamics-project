# Informe del proyecto (Secciones 3 y 4)

- `EDII_Project_Report.pdf` y `.tex`: informe completo. Las Secciones 1 y 2 están transcritas del PDF del equipo; las Secciones 3 (Resultados) y 4 (Análisis y discusión) son nuevas.
- `datos/`: salida del notebook sin cambios (`salida_notebook.txt`), valores citados en el texto (`resultados.json`) y curvas de las figuras (`curvas.npz`).
- `figuras/` y `tablas/`: generadas por los scripts a partir de `datos/`.
- `overleaf/`: el informe con la estructura multiarchivo del proyecto de Overleaf del grupo (`0_main.tex`, `DO NOT CHANGE/packages.tex`, `1_title.tex` ... `6_conclusions.tex`, `references.bib` y `figuras/`). Compila con pdfLaTeX o XeLaTeX. `0_main.tex`, `3_introduction.tex` y `4_methodology.tex` son los del grupo sin cambios; `5_data_analysis_discussion.tex` y `figuras/` se regeneran con `python informe/scripts/exportar_overleaf.py`.

## Regenerar

Desde la raíz del repositorio, con `numpy>=2`, `matplotlib` y `PyNEC` (`pip install PyNEC`):

```bash
python informe/scripts/generar_resultados.py   # ejecuta replica_mosing_mom.py sin modificarlo (~2 min)
python informe/scripts/generar_figuras.py
python informe/scripts/generar_tablas.py
```

`generar_resultados.py` ejecuta el script del notebook con `runpy` y, para los estudios complementarios, llama a sus mismas funciones (`StripArray`, `make`, `yagi`, `mom`, `barrido`, `nec_run`, ...) con otros parámetros.

Compilar con XeLaTeX (en Overleaf: Menu → Compiler → XeLaTeX) o con `tectonic EDII_Project_Report.tex` desde esta carpeta.
