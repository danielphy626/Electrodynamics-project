# -*- coding: utf-8 -*-
"""Exporta las Secciones 3 y 4 para la plantilla multiarchivo del grupo (Overleaf).

Lee informe/EDII_Project_Report.tex y escribe informe/overleaf/5_data_analysis_discussion.tex
sin macros propias: inserta las filas de informe/tablas/, cambia \\code, \\inn, \\rms y \\pcraw
por comandos estándar, usa rutas figuras/<nombre> y evita >{...} en las columnas de tabular
(con babel en español, '>' puede estar activo).
Uso, desde la raíz del repositorio:  python informe/scripts/exportar_overleaf.py
"""
import pathlib, re

INF = pathlib.Path(__file__).resolve().parents[1]
tex = (INF/'EDII_Project_Report.tex').read_text(encoding='utf-8')
c = tex[tex.index(r'\section{Resultados'):tex.index(r'\section{Conclusiones}')].rstrip() + '\n'

c = re.sub(r'\\tabla\{(\w+)\}',
           lambda m: (INF/'tablas'/f'{m.group(1)}.tex').read_text(encoding='utf-8').rstrip('\n'), c)
c = re.sub(r'\\code\{([^{}]*)\}',
           lambda m: r'\texttt{' + m.group(1).replace(r'\_', r'\_\allowbreak{}') + '}', c)
c = re.sub(r'\\inn(?![A-Za-z])', lambda m: r'\mathrm{in}', c)
c = re.sub(r'\\rms(?![A-Za-z])', lambda m: r'\mathrm{RMS}', c)
c = re.sub(r'\\pcraw(?![A-Za-z])', lambda m: r'\%', c)
c = c.replace('«', '``').replace('»', "''")
c = c.replace(r'>{\raggedright\arraybackslash}p{', 'p{')
c = re.sub(r'(\\includegraphics(?:\[[^\]]*\])?)\{([^}/]+)\}',
           lambda m: m.group(1) + '{figuras/' + m.group(2) + '}', c)

restos = sorted(set(re.findall(r'\\(tabla|code|inn|rms|pcraw)(?![A-Za-z])', c)))
assert not restos, f'quedan macros propias: {restos}'

cabecera = r"""% =====================================================================
% Secciones 3 y 4 para 5_data_analysis_discussion.tex (plantilla del grupo).
% Generado por informe/scripts/exportar_overleaf.py a partir de EDII_Project_Report.tex.
% Requisitos en el proyecto:
%  1. packages.tex: amsmath, amssymb, graphicx, booktabs e icomma (coma decimal en
%     modo matemático). Recomendado: babel con la opción es-tabla ("Tabla" en vez de "Cuadro").
%  2. Carpeta figuras/ (13 PDF de informe/figuras/) en la raíz del proyecto.
%  3. 3_introduction.tex: \label{eq:cerca} en la ec. (11), \label{eq:lejos} en la (12)
%     y \label{eq:campolejano} en la (14).
%  4. references.bib: claves harrington, mosig2, mosig1, mosigsup, nec, pynec, balanis y
%     viezbicke (las seis últimas están en referencias_nuevas.bib).
% =====================================================================
"""
OUT = INF/'overleaf'
OUT.mkdir(exist_ok=True)
(OUT/'5_data_analysis_discussion.tex').write_text(cabecera + c, encoding='utf-8')
print('escrito', OUT/'5_data_analysis_discussion.tex', f'({len(c.splitlines())} líneas)')
