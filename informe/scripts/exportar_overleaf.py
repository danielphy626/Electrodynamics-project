# -*- coding: utf-8 -*-
"""Exporta las Secciones 3 y 4 para la plantilla multiarchivo del grupo (Overleaf).

Lee informe/EDII_Project_Report.tex y escribe informe/overleaf/5_data_analysis_discussion.tex
sin macros propias: inserta las filas de informe/tablas/, cambia \\code, \\inn, \\rms y \\pcraw
por comandos estándar, usa rutas figuras/<nombre>, evita >{...} en las columnas de tabular
(con babel en español, '>' puede estar activo), adopta las etiquetas y claves del grupo y
escribe los decimales de modo matemático con punto. Copia las figuras a overleaf/figuras/.
El resto de archivos de informe/overleaf/ (packages.tex, 1_title.tex, ...) se editan a mano.
Uso, desde la raíz del repositorio:  python informe/scripts/exportar_overleaf.py
"""
import pathlib, re, shutil

INF = pathlib.Path(__file__).resolve().parents[1]
tex = (INF/'EDII_Project_Report.tex').read_text(encoding='utf-8')
c = tex[tex.index(r'\section{Resultados'):tex.index(r'\section{Conclusiones}')].rstrip() + '\n'

c = re.sub(r'\\tabla\{(\w+)\}',
           lambda m: (INF/'tablas'/f'{m.group(1)}.tex').read_text(encoding='utf-8').rstrip('\n'), c)
c = re.sub(r'\\code\{([^{}]*)\}',
           lambda m: r'\texttt{' + m.group(1).replace(r'\_', r'\_\allowbreak{}') + '}', c)
c = re.sub(r'\\inn(?![A-Za-z])', lambda m: r'\mathrm{in}', c)
c = re.sub(r'\\rms(?![A-Za-z])', lambda m: r'\mathrm{RMS}', c)
c = re.sub(r'\\pcraw(?![A-Za-z])', lambda m: r'{\char37}', c)   # "%" sin el espacio de babel
c = c.replace('«', '``').replace('»', "''")
c = c.replace(r'>{\raggedright\arraybackslash}p{', 'p{')
c = re.sub(r'(\\includegraphics(?:\[[^\]]*\])?)\{([^}/]+)\}',
           lambda m: m.group(1) + '{figuras/' + m.group(2) + '}', c)

# Etiquetas de 3_introduction.tex y claves de references.bib del grupo
ETIQUETAS = {'eq:cerca': 'eq:psi_cerca', 'eq:lejos': 'eq:psi_lejos', 'eq:campolejano': 'eq:campo_lejano'}
CLAVES = {'harrington': 'Harrington1968', 'mosig2': 'Mosig2024', 'mosig1': 'Mosig2024Parte1',
          'mosigsup': 'Mosig2024Suplemento', 'nec': 'Burke1981', 'pynec': 'PyNEC',
          'balanis': 'Balanis2016', 'viezbicke': 'Viezbicke1976'}
c = re.sub(r'\\(eqref|ref)\{([^}]+)\}', lambda m: f'\\{m.group(1)}{{{ETIQUETAS.get(m.group(2), m.group(2))}}}', c)
c = re.sub(r'\\cite\{([^}]+)\}',
           lambda m: r'\cite{' + ','.join(CLAVES[k.strip()] for k in m.group(1).split(',')) + '}', c)


# Decimales en modo matemático con punto, como en 3_introduction y 4_methodology:
# babel en español lo imprime como coma. Los pares de celdas "(i,j)" no se tocan.
def decimales(seg):
    seg = re.sub(r'\((\d+),(\d+)\)', r'(\1@PAR@\2)', seg)
    seg = re.sub(r'(\d),(\d)', r'\1.\2', seg)
    return seg.replace('@PAR@', ',')


c = re.sub(r'\\begin\{equation\}.*?\\end\{equation\}|\$[^$]+\$', lambda m: decimales(m.group(0)), c, flags=re.S)

restos = sorted(set(re.findall(r'\\(tabla|code|inn|rms|pcraw)(?![A-Za-z])', c)))
assert not restos, f'quedan macros propias: {restos}'

cabecera = r"""% =====================================================================
% 5_data_analysis_discussion.tex: Secciones 3 (Resultados) y 4 (Análisis y discusión).
% Generado por informe/scripts/exportar_overleaf.py a partir de EDII_Project_Report.tex.
% Usa las etiquetas de 3_introduction.tex (eq:psi_cerca, eq:psi_lejos, eq:campo_lejano),
% las claves de references.bib y las figuras de la carpeta figuras/. Los paquetes
% necesarios están en DO NOT CHANGE/packages.tex.
% =====================================================================
"""
OUT = INF/'overleaf'
(OUT/'figuras').mkdir(parents=True, exist_ok=True)
(OUT/'5_data_analysis_discussion.tex').write_text(cabecera + c, encoding='utf-8')
for f in sorted((INF/'figuras').glob('*.pdf')):
    shutil.copyfile(f, OUT/'figuras'/f.name)
print('escrito', OUT/'5_data_analysis_discussion.tex', f'({len(c.splitlines())} líneas) y figuras/')
