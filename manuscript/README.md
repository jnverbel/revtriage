# Manuscrito

Borrador del artículo, en inglés (el idioma de la revista de destino,
*Research Synthesis Methods*).

- `manuscript.md`: texto, con las tablas y las figuras enlazadas.
- `supplement.md`: material suplementario (hiperparámetros, flujo de la prueba
  hacia adelante, lista TRIPOD).
- `manuscript-es.md` y `supplement-es.md`: traducción del autor al español. La
  versión de referencia es la inglesa; todo cambio se hace primero allí.
- `figures/`: figuras en PNG (300 ppp) y PDF. Se regeneran con
  `Rscript analysis/28-manuscript-figures.R`, que solo lee resultados ya
  guardados.
- `table1-sets.csv`: la tabla descriptiva de los tres conjuntos.
- `calibration-tables.md`: las tablas detrás de las figuras de calibración; las escribe el mismo programa y se copian en la sección S6 del suplemento.

Para leerlo en Word: `pandoc manuscript.md -o manuscript.docx` desde esta
carpeta. Para leerlo en el navegador, con las figuras incrustadas:
`pandoc manuscript.md -o manuscript.html --standalone --embed-resources --math-method=mathml --metadata pagetitle=manuscript --css style.css`.
El PDF se saca imprimiendo ese HTML desde el navegador.
Ni el `.docx`, ni el `.html`, ni el `.pdf` se versionan.

## Archivos para la revista

`python3 manuscript/build-submission.py` (desde la raíz) arma en
`manuscript/submission/`, que no se versiona, lo que pide *Research Synthesis
Methods*: el manuscrito en Word sin figuras incrustadas y con las leyendas al
final, el suplemento, la carta de presentación (`cover-letter.md`), el texto
alternativo de las figuras (`alt-text.md`) y cada figura en archivo aparte.
Las normas de la revista están resumidas en
`docs/2026-11-30-normas-revista.md`.

## Pendiente antes de enviar

- Las 14 referencias se cotejaron el 30-11-2026 contra Crossref y contra los
  PDF de `referencias/` (datos bibliográficos y lo que el texto les atribuye).
  Las cifras de la muestra de Takwoingi (65 revisiones, 40 con cambio, AUC
  0,72) están en su apéndice en línea, que se leyó en el navegador y no tiene
  copia local.
- Ajustar al formato de la revista (extensión, estilo de citas, resumen).
