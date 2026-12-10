# Informe del proyecto (Secciones 3 y 4)

- `EDII_Project_Report.pdf` y `.tex`: informe completo. Las Secciones 1 y 2 están transcritas del PDF del equipo; las Secciones 3 (Resultados) y 4 (Análisis y discusión) son nuevas.
- `datos/`: salida del notebook sin cambios (`salida_notebook.txt`), valores citados en el texto (`resultados.json`) y curvas de las figuras (`curvas.npz`).
- `figuras/` y `tablas/`: generadas por los scripts a partir de `datos/`.
- `overleaf/`: Secciones 3 y 4 listas para la plantilla multiarchivo del grupo (`5_data_analysis_discussion.tex`, sin macros propias ni archivos de tablas) y las referencias nuevas (`referencias_nuevas.bib`). Se regenera con `python informe/scripts/exportar_overleaf.py`; los requisitos están en la cabecera del `.tex`.

## Regenerar

Desde la raíz del repositorio, con `numpy>=2`, `matplotlib` y `PyNEC` (`pip install PyNEC`):

```bash
python informe/scripts/generar_resultados.py   # ejecuta replica_mosing_mom.py sin modificarlo (~2 min)
python informe/scripts/generar_figuras.py
python informe/scripts/generar_tablas.py
```

`generar_resultados.py` ejecuta el script del notebook con `runpy` y, para los estudios complementarios, llama a sus mismas funciones (`StripArray`, `make`, `yagi`, `mom`, `barrido`, `nec_run`, ...) con otros parámetros.

Compilar con XeLaTeX (en Overleaf: Menu → Compiler → XeLaTeX) o con `tectonic EDII_Project_Report.tex` desde esta carpeta.
