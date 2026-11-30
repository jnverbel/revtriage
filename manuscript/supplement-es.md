# Material suplementario

Traducción del autor al español. Preprint, versión 2.

## S1. Hiperparámetros fijados en el software

| | Desenlaces binarios | Otros desenlaces |
|---|---|---|
| Distribución previa Beta sobre la proporción verdadera de varianza entre estudios | Beta(1,103; 3,049) | Beta(1,226; 1,178) |
| Mezcla de la razón señal/ruido, proporciones | 0,483; 0,468; 0,049 | 0,758; 0,238; 0,004 |
| Mezcla de la razón señal/ruido, varianzas | 0,497; 6,630; 44,71 | 3,769; 18,97; 252,1 |
| Cola de discordancia, proporción e inflación | 0,0203; 4,928 | 0,0203; 4,928 |

Cuadratura de la integral, por dimensión:

| Dimensión | Regla | Puntos |
|---|---|---|
| Proporción verdadera de varianza entre estudios | Regla del punto medio en (0; 0,999); los pesos son el producto normalizado de la distribución previa Beta y la verosimilitud gamma de Q | 30 |
| Logaritmo de la escala de varianza de los estudios nuevos | Gauss-Hermite, nodos en 0 y en más o menos la raíz cuadrada de 3 desviaciones estándar, pesos 4/6, 1/6, 1/6; un solo nodo cuando los estudios existentes no tienen dispersión | 3 |
| Estimación combinada de los estudios nuevos | 81 puntos equiprobables de la componente normal central y 20 puntos equiespaciados sobre más o menos cuatro desviaciones estándar infladas; cada punto se pondera por la probabilidad de su celda (entre los puntos medios de los puntos vecinos) bajo la mezcla de las componentes y de la cola de discordancia | 101 |
| Q interna de los estudios nuevos | Cinco cuantiles equiprobables de la aproximación gamma; degenerada en cero para un solo estudio nuevo | 5 |

Con varios estudios nuevos, el análisis actualizado se evalúa 45.450 veces; con un solo estudio nuevo, 9.090 veces. La malla forma parte de la definición fija del método: cambiarla mueve los resultados en el tercer decimal.

## S2. Flujo de la comprobación hacia adelante en el tiempo (revisiones de desarrollo y de validación)

| Paso | Metanálisis |
|---|---|
| Publicados hasta noviembre de 2019, con tres o más estudios, sin estudios repetidos, en 470 revisiones con una versión posterior leída | 2.831 |
| Ningún análisis candidato en la versión posterior | 27 |
| El mejor candidato conserva menos del 80 % de los estudios | 743 |
| Candidatos empatados | 507 |
| Cambio de escala entre versiones | 15 |
| Ningún estudio nuevo | 675 |
| Análisis posterior ya usado por un emparejamiento mejor | 30 |
| **Casos** | **834** (245 revisiones) |

En el 74 % de los casos el análisis posterior conservó los números de comparación y de desenlace de 2019; en el 87 % conservó todos los estudios; en el 28 % al menos un estudio conservado tenía un efecto modificado.

## S3. Lista de comprobación TRIPOD

El método no es un modelo de regresión ajustado al desenlace, así que los ítems sobre la construcción del modelo se aplican a sus hiperparámetros y a los comparadores.

| Ítem | Dónde |
|---|---|
| 1 Título | Título |
| 2 Resumen | Resumen |
| 3a Antecedentes, 3b objetivos | Sección 1 |
| 4a Fuente de los datos, 4b fechas | Sección 2.6 |
| 5a Contexto, 5b elegibilidad | Sección 2.6 |
| 6a Desenlace, 6b enmascaramiento | Sección 2.6: el desenlace se calcula, no se juzga |
| 7a Predictores, 7b enmascaramiento | Secciones 2.1, 2.2 y 2.7 |
| 8 Tamaño muestral | Sección 2.6: todos los metanálisis elegibles; Tabla 1 |
| 9 Datos faltantes | Sección 2.6: se excluyen los estudios sin efecto, error estándar, año o tamaño |
| 10a-10d Análisis, modelo, medidas | Secciones 2.2 a 2.4, 2.7 y 2.8 |
| 10e Actualización del modelo | Ninguna: nada se reajustó después de la validación |
| 11 Grupos de riesgo | Tabla 3: 10 %, 20 % y 30 % superiores |
| 12 Diferencias entre los datos de desarrollo y de validación | Tabla 1 |
| 13a Flujo, 13b características, 13c comparación | Tabla 1; S2; S5 |
| 14 Desarrollo del modelo | Sección 2.4; S1 |
| 15 Especificación del modelo | Secciones 2.2 y 2.3; S1; el paquete de R |
| 16 Rendimiento | Tablas 2 a 9; Figuras 1 a 6; S6 |
| 17 Actualización del modelo | No aplica |
| 18 Limitaciones | Sección 4.5 |
| 19a, 19b Interpretación | Secciones 4.1 a 4.4 |
| 20 Implicaciones | Sección 4.6 |
| 21 Información suplementaria | Este archivo; el repositorio |
| 22 Financiación | Declaraciones |

## S4. Mecanismos generadores de datos del estudio de simulación

Cada réplica genera un metanálisis existente de $k$ estudios y $m$ estudios nuevos.

- *Tamaños.* $n_i$ log-normal con mediana 150 y desviación estándar logarítmica 0,8, y como mínimo 20.
- *Varianzas intraestudio.* $v_i = 4u_i/n_i$, con $u_i$ log-normal con media logarítmica 0 y desviación estándar logarítmica 0,25.
- *Varianza entre estudios.* $\tau^2$ fijada de modo que la $I^2$ verdadera, respecto a la varianza intraestudio típica, sea 0, 0,3 o 0,6.
- *Efectos verdaderos.* $\theta_i = \mu + \tau e_i$ con $e_i$ normal estándar, e $y_i \sim N(\theta_i, v_i)$.
- *Efecto medio.* $\mu$ es la razón señal/ruido del análisis existente, extraída de la mezcla de tres componentes de S1 para otros desenlaces, multiplicada por el error estándar de ese análisis.

Factores: $k \in \{3, 6, 15\}$, $I^2 \in \{0, 0.3, 0.6\}$ (verdadera), $m \in \{1, 3\}$, cruzados con los mecanismos siguientes (18 escenarios cada uno); el primero también se corre con $m \in \{6, 10\}$.

| Mecanismo | Desviación respecto a lo anterior |
|---|---|
| El modelo se cumple | Ninguna. La cola de discordancia del método no se simula |
| Efectos de estudio de colas pesadas | $e_i$ sigue una distribución $t$ con 3 grados de libertad, escalada a varianza unitaria |
| El efecto deriva hacia el valor nulo | Los estudios nuevos se centran en $0.6\mu$ |
| Los estudios nuevos invierten el efecto | En el 10 % de las réplicas los estudios nuevos se centran en $-\mu$ |
| Efectos fuertes | Razón señal/ruido normal con desviación estándar 6 |
| Efecto exactamente nulo | $\mu = 0$ |
| Varianzas intraestudio ruidosas | Desviación estándar logarítmica de $u_i$ de 0,8 |
| Estudios nuevos cuatro veces más grandes | Tamaños de los estudios nuevos multiplicados por 4 |
| Metanálisis de partida seleccionados | Un estudio existente que no es significativo se conserva con probabilidad 0,3; los estudios nuevos no se seleccionan |
| Eventos raros | Datos binarios con un riesgo en el grupo control del 5 %; los efectos son logaritmos de la razón de momios (odds ratio) de tablas de 2 por 2, sumando 0,5 cuando una celda es cero y volviendo a generar los estudios sin eventos; distribuciones previas para desenlaces binarios |

Estimando: si cambia el estado del análisis de Wald de DerSimonian-Laird. Métodos: el método a nivel de estudio con sus distribuciones previas fijas, y la fórmula con la varianza de la heterogeneidad fijada en su estimación. Rendimiento: media de la frecuencia predicha menos la observada con su error estándar de Monte Carlo (como máximo 0,011), error por deciles, AUC y puntuación de Brier, por escenario; 2.000 réplicas cada uno.

## S5. Flujo de la evaluación registrada hacia adelante en el tiempo (revisiones del conjunto final)

| Paso | Metanálisis |
|---|---|
| Publicados hasta noviembre de 2019, con tres o más estudios, sin estudios repetidos, en 190 revisiones con una versión posterior leída (de 192 identificadas) | 1.244 |
| Ningún análisis candidato en la versión posterior | 19 |
| El mejor candidato conserva menos del 80 % de los estudios | 459 |
| Candidatos empatados | 224 |
| Cambio de escala entre versiones | 1 |
| Ningún estudio nuevo | 179 |
| Estudio nuevo inutilizable | 1 |
| Análisis posterior ya usado por un emparejamiento mejor | 18 |
| **Casos** | **343** (90 revisiones) |

En el 50 % de los casos el análisis posterior conservó los números de comparación y de desenlace de 2019; en el 80 % conservó todos los estudios; en el 24 % al menos un estudio conservado tenía un efecto modificado. La receta reprodujo los efectos de 2019 en el 100 % de 11.471 filas binarias y 5.772 continuas.

## S6. Tablas de las figuras de calibración

Los grupos son fracciones de igual tamaño de los casos ordenados por probabilidad predicha; los intervalos son binomiales exactos.

**Figura 1A. Conjunto final, no significativos en el metanálisis de partida (deciles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 330 | 0,0 % | 0,0 % (0,0 a 1,1) |
| 2 | 329 | 0,0 % | 0,3 % (0,0 a 1,7) |
| 3 | 330 | 0,0 % | 0,3 % (0,0 a 1,7) |
| 4 | 329 | 0,2 % | 0,3 % (0,0 a 1,7) |
| 5 | 330 | 2,4 % | 2,4 % (1,1 a 4,7) |
| 6 | 329 | 8,8 % | 7,0 % (4,5 a 10,3) |
| 7 | 329 | 18,3 % | 12,5 % (9,1 a 16,5) |
| 8 | 330 | 29,0 % | 26,1 % (21,4 a 31,2) |
| 9 | 329 | 42,6 % | 33,7 % (28,6 a 39,1) |
| 10 | 330 | 62,8 % | 58,5 % (53,0 a 63,9) |

**Figura 1B. Conjunto final, significativos en el metanálisis de partida (deciles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 189 | 0,2 % | 0,0 % (0,0 a 1,9) |
| 2 | 189 | 0,5 % | 0,5 % (0,0 a 2,9) |
| 3 | 188 | 1,3 % | 0,5 % (0,0 a 2,9) |
| 4 | 189 | 2,7 % | 1,1 % (0,1 a 3,8) |
| 5 | 188 | 5,0 % | 4,8 % (2,2 a 8,9) |
| 6 | 189 | 8,3 % | 4,2 % (1,8 a 8,2) |
| 7 | 188 | 12,3 % | 11,2 % (7,0 a 16,6) |
| 8 | 189 | 16,8 % | 13,8 % (9,2 a 19,5) |
| 9 | 188 | 23,1 % | 28,2 % (21,9 a 35,2) |
| 10 | 189 | 34,7 % | 39,7 % (32,7 a 47,0) |

**Figura 4. Vida útil a 2 años, conjunto final (deciles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 762 | 0,0 % | 0,3 % (0,0 a 0,9) |
| 2 | 761 | 0,1 % | 0,3 % (0,0 a 0,9) |
| 3 | 761 | 0,3 % | 0,3 % (0,0 a 0,9) |
| 4 | 761 | 0,6 % | 0,4 % (0,1 a 1,1) |
| 5 | 762 | 1,0 % | 1,2 % (0,5 a 2,2) |
| 6 | 761 | 1,8 % | 1,3 % (0,6 a 2,4) |
| 7 | 761 | 3,2 % | 2,0 % (1,1 a 3,2) |
| 8 | 761 | 5,3 % | 3,9 % (2,7 a 5,6) |
| 9 | 761 | 9,3 % | 8,1 % (6,3 a 10,3) |
| 10 | 762 | 20,1 % | 20,5 % (17,7 a 23,5) |

**Figura 4. Vida útil a 5 años, conjunto final (deciles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 605 | 0,1 % | 0,2 % (0,0 a 0,9) |
| 2 | 604 | 0,5 % | 0,3 % (0,0 a 1,2) |
| 3 | 604 | 1,1 % | 1,0 % (0,4 a 2,1) |
| 4 | 604 | 2,0 % | 2,0 % (1,0 a 3,4) |
| 5 | 604 | 3,2 % | 2,8 % (1,6 a 4,5) |
| 6 | 604 | 4,8 % | 5,3 % (3,7 a 7,4) |
| 7 | 604 | 7,3 % | 6,5 % (4,6 a 8,7) |
| 8 | 604 | 11,0 % | 10,3 % (8,0 a 13,0) |
| 9 | 604 | 17,1 % | 16,4 % (13,5 a 19,6) |
| 10 | 604 | 32,0 % | 33,3 % (29,5 a 37,2) |

**Figura 4. Vida útil a 10 años, conjunto final (deciles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 375 | 0,3 % | 0,3 % (0,0 a 1,5) |
| 2 | 374 | 1,4 % | 1,6 % (0,6 a 3,5) |
| 3 | 374 | 2,8 % | 4,0 % (2,3 a 6,5) |
| 4 | 374 | 4,4 % | 4,5 % (2,7 a 7,2) |
| 5 | 374 | 6,2 % | 8,0 % (5,5 a 11,3) |
| 6 | 374 | 8,4 % | 5,9 % (3,7 a 8,8) |
| 7 | 374 | 11,5 % | 9,9 % (7,1 a 13,4) |
| 8 | 374 | 16,4 % | 18,4 % (14,6 a 22,8) |
| 9 | 374 | 23,9 % | 24,3 % (20,1 a 29,0) |
| 10 | 375 | 41,4 % | 41,6 % (36,6 a 46,8) |

**Figura 5A. Evaluación registrada hacia adelante en el tiempo, revisiones del conjunto final (quintiles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 69 | 0,0 % | 0,0 % (0,0 a 5,2) |
| 2 | 68 | 1,2 % | 4,4 % (0,9 a 12,4) |
| 3 | 69 | 7,0 % | 2,9 % (0,4 a 10,1) |
| 4 | 68 | 19,8 % | 19,1 % (10,6 a 30,5) |
| 5 | 69 | 45,5 % | 49,3 % (37,0 a 61,6) |

**Figura 5C. Comprobación no planeada hacia adelante en el tiempo, revisiones de desarrollo y de validación (quintiles).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 167 | 0,0 % | 0,0 % (0,0 a 2,2) |
| 2 | 167 | 1,1 % | 3,0 % (1,0 a 6,8) |
| 3 | 166 | 6,5 % | 9,0 % (5,1 a 14,5) |
| 4 | 167 | 19,3 % | 16,2 % (10,9 a 22,6) |
| 5 | 167 | 44,0 % | 52,7 % (44,8 a 60,5) |
