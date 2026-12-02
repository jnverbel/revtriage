# Manuscrito del tercer artículo

Borrador del artículo que extiende el cálculo al análisis que Cochrane
recomienda hoy (REML y la regla de decisión de Hartung-Knapp-Sidik-Jonkman) y
lo evalúa con el protocolo 03 (`protocol/PROTOCOL-03-ANALYSIS-RULE.md`,
registrado en <https://osf.io/uprbg>). Está en inglés, el idioma de la revista
de destino, *Research Synthesis Methods*.

- `manuscript.md`: texto, con las tablas y las figuras enlazadas.
- `manuscript-es.md` y `supplement-es.md`: traducción al español. La versión
  de referencia es la inglesa; todo cambio se hace primero allí. El suplemento
  en español no lo arma ningún programa: si `supplement.md` cambia, se
  actualiza a mano.
- `supplement.md`: material suplementario. No se edita a mano: lo arma
  `python3 manuscript-03/build-supplement.py` (desde la raíz) con
  `supplement-template.md`, que sí se escribe a mano, y las tablas generadas.
- `figures/`: figuras en PNG (300 ppp) y PDF.
- `alt-text.md`: texto alternativo de las figuras, que la revista exige.
- `cover-letter.md`: carta de presentación. Lleva entre corchetes lo que solo
  se sabe el día del envío (la fecha y el DOI del preprint).
- `table1-sets.csv`, `tables-generated.md` y `calibration-tables.md`: las
  tablas del artículo y del suplemento tal como salen de los resultados
  guardados. Las cifras de `manuscript.md` se copian de ahí o de los
  registros de `logs/`.
- `logs/`: copia de los registros de las corridas del protocolo 03 (desarrollo
  y conjuntos sellados), con el commit y la hora de cada una. Solo traen
  cifras agregadas. Los originales están en `analysis/data/logs/`, que no se
  versiona.
- `build-preprint.py` y `preprint.css`: arman los PDF del preprint en
  `preprint/`, que no se versiona, con el Chromium de Playwright. Se detiene
  mientras el texto siga marcado como borrador; `--draft` para ensayar.

Las figuras y esas tablas se regeneran con
`Rscript analysis/44-manuscript-figures-rule.R`, que solo lee resultados ya
guardados en `analysis/data/` y no vuelve a abrir ningún conjunto sellado.

Para leerlo en el navegador, desde esta carpeta:
`pandoc manuscript.md -o manuscript.html --standalone --embed-resources --math-method=mathml --metadata pagetitle=manuscript --css ../manuscript/style.css`.
Para Word: `pandoc manuscript.md -o manuscript.docx`. Ni el `.html` ni el
`.docx` se versionan.

## Archivos para la revista

`python3 manuscript-03/build-submission.py` (desde la raíz) arma en
`manuscript-03/submission/`, que no se versiona, lo que pide *Research
Synthesis Methods*: el manuscrito en Word sin figuras incrustadas, con las
leyendas al final y cada tabla en su página tras las referencias; el
suplemento, la carta de presentación y el texto alternativo en Word; y cada
figura en archivo aparte. Se detiene mientras la carta tenga algo entre
corchetes o el manuscrito conserve la línea que lo marca como borrador; con
`--draft` los arma igual, para mirarlos.
