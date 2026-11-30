# Predecir si una actualización cambiará la significación estadística de un metanálisis: desarrollo y validación registrada en revisiones Cochrane

Javier Núñez

Investigador independiente, Colombia. ORCID 0009-0003-9770-4986.
Correspondencia: jnverbel@gmail.com

Traducción del autor al español. La versión de referencia es la inglesa: en caso de discrepancia prevalece el texto en inglés. Preprint, versión 2, sin revisión por pares.

---

## Resumen

Las revisiones sistemáticas se desactualizan, y la capacidad para actualizarlas es limitada. En 2009 se propuso priorizar las revisiones según la probabilidad de que estudios nuevos, de los que solo se conoce el tamaño muestral, cambien la significación estadística de un metanálisis; esa propuesta no se había evaluado a gran escala. Derivamos esa probabilidad sin simulación. El metanálisis existente entra estudio por estudio, y el cálculo integra sobre la incertidumbre de la varianza entre estudios, contrae el efecto esperado de los estudios futuros hacia el valor nulo y sigue la reestimación de la heterogeneidad en la actualización. Sus hiperparámetros se estimaron una sola vez en la mitad de las revisiones de una instantánea de 2019 de la Cochrane Database of Systematic Reviews; ninguno se ajusta al cambio de significación. Con un protocolo registrado antes de abrir los datos, en un conjunto sellado de 941 revisiones (5.181 metanálisis), el área bajo la curva ROC (AUC) fue 0,877 (IC del 95 % 0,864 a 0,889), 0,029 por encima de un modelo logístico ajustado al desenlace y 0,262 por encima de la única ecuación de predicción publicada; las frecuencias predicha y observada fueron 14,3 % y 12,8 %. Actualizar la quinta parte de los metanálisis con mayor probabilidad captó el 65 % de los cambios. Frente a las versiones que 90 de esas revisiones publicaron después de 2019, el AUC fue 0,869 (0,815 a 0,919). Sin ninguna búsqueda, la probabilidad de un cambio en un plazo de 2 a 10 años tuvo un AUC de 0,80 a 0,86. El método predice un evento estadístico, no un cambio de las conclusiones, y no se traslada a los intervalos de Hartung-Knapp.

**Palabras clave:** actualización de revisiones sistemáticas; metanálisis; predicción; heterogeneidad; priorización de la investigación; revisiones sistemáticas vivas.

---

## Puntos destacados

**Lo que ya se sabe**

- Que una revisión necesite actualizarse depende en parte de si los estudios nuevos cambiarían su resultado.
- Dos herramientas abordan el problema, una probabilidad simulada (2009) y una ecuación de predicción (2013); ninguna se validó a gran escala.

**Lo que es nuevo**

- Una probabilidad, calculada sin simulación, de que los estudios nuevos, conocidos solo por su tamaño, cambien la significación estadística de un metanálisis, en ambas direcciones y con heterogeneidad incierta.
- Se evaluó con un protocolo registrado en 941 revisiones Cochrane selladas, hacia adelante en el tiempo y por simulación; se cumplieron las cuatro hipótesis.

**Impacto potencial para los lectores de RSM ajenos al campo de los autores**

- Los grupos de revisión pueden ordenar sus prioridades de actualización a partir de un diagrama de bosque y una lista de estudios nuevos, antes de cualquier extracción de datos.
- El artículo indica dónde falla el método: no predice cambios en las conclusiones y no se aplica a los intervalos de Hartung-Knapp.

---

## 1. Introducción

Una revisión sistemática es una instantánea. Shojania y colaboradores estimaron que cerca de una cuarta parte de las revisiones muestran una señal de actualización dentro de los dos años siguientes a su publicación [1]. Actualizar es costoso, y las guías sobre cuándo hacerlo piden a los editores sopesar la vigencia de la pregunta, la aparición de estudios nuevos y la posibilidad de que esos estudios cambien los hallazgos [2]. El último de estos factores es el que puede cuantificarse antes de hacer cualquier trabajo.

Tres líneas de trabajo lo abordan. Sutton y colaboradores simularon estudios nuevos de tamaño conocido a partir de la distribución predictiva del metanálisis existente y registraron con qué frecuencia el resultado combinado se volvía significativo; llamaron al resultado la potencia del metanálisis actualizado, mantuvieron la varianza entre estudios fija en su estimación, consideraron solo metanálisis de partida no significativos y evaluaron el enfoque en 12 revisiones [3]. Langan y colaboradores trazaron las regiones de un gráfico de embudo en las que un único estudio nuevo cambiaría la conclusión, un recurso gráfico sin probabilidad asociada y, como señalan los autores, sin extensión a varios estudios nuevos [4]. Takwoingi y colaboradores ajustaron una ecuación logística con dos predictores, la razón entre la información estadística nueva y la existente y el número de estudios nuevos, en 65 revisiones de las cuales 40 cambiaron, y comunicaron un área bajo la curva ROC (AUC) aparente de 0,72 sin muestra de prueba; en esas mismas revisiones, la potencia simulada de Sutton et al. no predijo los cambios de conclusiones [5]. Una cuarta línea predice un cambio de las conclusiones declaradas de la revisión a partir de características de la revisión y de su actualización, con AUC entre 0,71 y 0,80 en muestras de hasta 256 pares de revisiones [6, 7].

En un preprint anterior implementamos las cinco señales estadísticas de actualización publicadas entre 1999 y 2007 y las reprodujimos sobre metanálisis longitudinales y sobre versiones consecutivas de revisiones Cochrane [8]. Dos de sus hallazgos motivan el presente trabajo. El método de Sutton et al., definido solo para metanálisis no significativos, no pudo aplicarse en 12 de 17 revisiones longitudinales, la mayoría de las cuales ya eran significativas. Y las tres señales que pudieron contrastarse con cambios de conclusiones registrados tuvieron una sensibilidad de 0,21 como máximo.

Lo que falta es una versión de la cantidad de Sutton que (a) esté definida sea cual sea la significación actual del metanálisis, (b) no trate como conocida la varianza de la heterogeneidad, lo cual importa porque casi la mitad de los metanálisis Cochrane la estiman en exactamente cero, (c) pueda calcularse sin simulación, mediante cuadratura determinista de un integrando analítico, y (d) se haya probado en discriminación y calibración en suficientes revisiones como para decir hasta qué punto es fiable. Este artículo aporta las cuatro.

También planteamos una pregunta que el trabajo anterior no plantea: ¿qué tan bien puede darse la probabilidad en el momento en que se publica una revisión, cuando no existe ninguna búsqueda de estudios nuevos? A la respuesta la llamamos la vida útil del metanálisis.

## 2. Métodos

La evaluación siguió un protocolo registrado en el Open Science Framework antes de abrir el conjunto final de revisiones (<https://osf.io/n28ah>, versión 1.0, 29 de noviembre de 2026). La sección 2.11 enumera lo que se había visto antes del registro. La comunicación sigue TRIPOD [9] (Suplemento S3).

### 2.1 La cantidad

Un metanálisis de efectos aleatorios existente tiene $k \ge 2$ estudios con efectos $y_i$, errores estándar $s_i$ y tamaños muestrales $n_i$. Su estimación combinada $\hat\mu_0$ y su error estándar provienen del método de DerSimonian-Laird [10], y su estado es si el intervalo de Wald $\hat\mu_0 \pm z_{1-\alpha/2}\,\mathrm{se}(\hat\mu_0)$ excluye un umbral $\theta_0$ (el valor nulo, salvo que se indique otra cosa). Una búsqueda ha identificado $m$ estudios nuevos, de los que solo se conocen los tamaños muestrales $n^*_1,\dots,n^*_m$. La cantidad de interés es

$$ p = \Pr\{\text{status of the analysis of all } k+m \text{ studies} \ne \text{status of the existing analysis}\}, $$

donde el análisis actualizado reestima la varianza entre estudios. Está definida en ambas direcciones: un análisis no significativo puede ganar significación, y uno significativo puede perderla.

### 2.2 Modelo

*Heterogeneidad.* Sea $c_0 = \sum w_i - \sum w_i^2/\sum w_i$ con $w_i = 1/s_i^2$, y sea $s^2 = (k-1)/c_0$ la varianza intraestudio típica. La varianza entre estudios verdadera $\tau^2$ se expresa como la proporción verdadera $\rho = \tau^2/(\tau^2 + s^2)$, que recibe una distribución previa Beta. Su verosimilitud es la de la $Q$ de Cochran, aproximada por una distribución gamma ajustada a la media y la varianza exactas de $Q$ dado $\tau^2$ [11]. La distribución posterior de $\rho$ se evalúa en 30 puntos.

*Efecto verdadero.* Dado $\tau^2$, la estimación por mínimos cuadrados generalizados $\hat\mu(\tau^2)$ tiene varianza $v(\tau^2)$. Siguiendo la construcción que van Zwet, Schwab y Senn aplicaron a ensayos individuales [12], la razón señal/ruido del efecto combinado verdadero tiene como distribución previa una mezcla de media cero de tres distribuciones normales, aquí aplicada a estimaciones combinadas. La distribución posterior del efecto verdadero es entonces una mezcla de normales que contrae $\hat\mu(\tau^2)$ hacia el valor nulo, con más fuerza en los metanálisis de partida débiles.

*Estudios nuevos.* La varianza muestral de un estudio nuevo de tamaño $n^*_j$ es $u/n^*_j$, donde $\log u$ es normal con media igual a la mediana de $\log(n_i s_i^2)$ en los estudios existentes y desviación estándar igual a su desviación absoluta mediana escalada dividida entre $\sqrt{m}$; tres nodos de cuadratura recogen esta incertidumbre. Dados el efecto verdadero y $\tau^2$, la estimación combinada de efecto fijo $\bar y^*$ de los estudios nuevos es normal. Con probabilidad 0,02 su desviación estándar se infla por un factor de 4,9: esta cola representa actualizaciones en las que la evidencia nueva es discordante con la anterior por razones ajenas al modelo.

### 2.3 Cálculo sin simulación

Dados $\bar y^*$ y el estadístico de Cochran interno $Q^*$ de los estudios nuevos, todo lo del análisis actualizado queda determinado. El estadístico actualizado es

$$ Q_{\text{upd}} = Q + Q^* + \frac{W W^*}{W + W^*}\,(\bar y^* - \bar y)^2, $$

con $W$ y $W^*$ los pesos totales de efecto fijo y $\bar y$ la estimación de efecto fijo de los estudios existentes; de ahí se sigue el valor reestimado $\hat\tau^2_{\text{upd}} = \max\{0, (Q_{\text{upd}} - (k+m-1))/c_{\text{upd}}\}$ y, con él, la estimación actualizada, su error estándar y su estado. La probabilidad es, por tanto, la integral de una función indicadora sobre $\rho$, la escala de varianza $u$, $\bar y^*$ y $Q^*$. Todas las densidades del integrando tienen expresión analítica, y la integral se evalúa por cuadratura determinista, no por simulación: no es una expresión de forma cerrada. Las reglas son una regla del punto medio en 30 puntos para $\rho$; tres nodos de Gauss-Hermite para $\log u$; para $\bar y^*$, 81 puntos equiprobables de su componente normal central más 20 puntos equiespaciados sobre el rango de la cola de discordancia, cada uno ponderado por la probabilidad de su celda bajo la mezcla; y cinco cuantiles equiprobables de la aproximación gamma para $Q^*$, que es degenerada en cero cuando $m = 1$. Eso da 30 por 3 por 101 por 5, es decir, 45.450 evaluaciones del análisis actualizado (Suplemento S1). La única aproximación además de la malla es sustituir los estudios nuevos por su estimación combinada al calcular su contribución a la estimación actualizada; el cálculo es exacto para un solo estudio nuevo. Tarda unas pocas centésimas de segundo. Frente a una simulación de fuerza bruta del mismo modelo que genera cada estudio y vuelve a correr el análisis, la correlación de las dos probabilidades en 150 casos de desarrollo (20.000 réplicas cada uno) fue 0,9989.

La misma integral da la probabilidad de cualquier evento definido sobre la estimación actualizada y su error estándar. Además del cambio de estado comunicamos cuatro: un desplazamiento de la estimación de al menos el 50 % de su magnitud, un cambio de signo, una estimación actualizada fuera del intervalo del 95 % original, y «cualquier señal» (cambio de estado o desplazamiento), la señal cuantitativa de Shojania et al. [1].

### 2.4 Hiperparámetros

Tres conjuntos de hiperparámetros están fijados en el software. Se estimaron una sola vez, en las revisiones de desarrollo (sección 2.6), por separado para los desenlaces binarios y para los demás:

- la distribución previa Beta sobre $\rho$, por verosimilitud marginal de $Q$ en los metanálisis existentes: Beta(1,10; 3,05) para desenlaces binarios y Beta(1,23; 1,18) para el resto;
- la mezcla de tres componentes sobre la razón señal/ruido, ajustada a los valores $z$ de los metanálisis existentes;
- la cola de discordancia (proporción 0,020, inflación 4,93), por máxima verosimilitud sobre la estimación combinada de los estudios nuevos.

Ninguno se ajustó al cambio de significación. Los dos primeros usan solo los metanálisis de partida. El tercero usa datos posteriores al corte: los efectos de los estudios nuevos, aunque no si el estado cambió. En este sentido, el método no es un modelo de predicción entrenado con su objetivo, pero tampoco está libre de información empírica. El modelo de llegada de la sección 2.5 es una regresión ajustada en desarrollo al número de estudios nuevos.

### 2.5 Vida útil

Cuando no se ha hecho ninguna búsqueda, el número de estudios nuevos dentro de un horizonte de $h$ años se predice mediante una regresión binomial negativa sobre la historia del metanálisis: estudios en los últimos 5 y 10 años, años desde el estudio más reciente, antigüedad del metanálisis, número de estudios existentes, estudios de toda la revisión en los últimos 5 años y año calendario. La probabilidad de vida útil es la suma, para 1 a 8 o más estudios nuevos, de la probabilidad de ese número multiplicada por $p$ calculada con esa cantidad de estudios, cuyos tamaños son los cuantiles de los tamaños existentes multiplicados por un factor de crecimiento (la razón mediana entre el tamaño mediano de los estudios nuevos y el de los existentes). La regresión y el factor se ajustaron en desarrollo. Los casos de vida útil difieren de los de la sección 2.6: el corte es cualquier año calendario desde el año del tercer estudio hasta el año anterior a la publicación de la revisión menos el horizonte, de modo que todo el horizonte se haya observado, y se conservan los metanálisis que no recibieron ningún estudio nuevo.

### 2.6 Datos y diseño

*Fuente.* Los datos a nivel de estudio de la Cochrane Database of Systematic Reviews compilados por Schwab, Kreiliger y Held: revisiones seleccionadas el 11 de noviembre de 2019, CC-BY 4.0 [13]. Tras excluir los estudios sin efecto finito, error estándar, año de publicación o tamaño muestral, quedaron 404.475 registros de estudios de 6.307 revisiones y 120.237 metanálisis. Los efectos son logaritmos de la razón de momios (odds ratio) para desenlaces binarios, diferencias de medias estandarizadas para desenlaces continuos y la estimación comunicada para los desenlaces de varianza inversa genérica. Los pocos desenlaces analizados a partir de datos de participantes individuales (59 de los casos del conjunto final) se tratan como binarios.

*División.* Las revisiones, no los metanálisis, se asignaron mediante un hash del identificador de la revisión a los conjuntos de desarrollo (50 %), de validación (20 %) y final (30 %).

*Casos.* Para cada metanálisis sin estudios repetidos se eligió por hash un año de corte entre los años con al menos tres estudios publicados hasta el corte y al menos uno en los cinco años siguientes. Los estudios hasta el corte forman el análisis existente; los de los cinco años siguientes forman la actualización. Este es el diseño retrospectivo de Sutton et al.: se retiran los estudios más recientes y se vuelven a añadir.

*Desenlace.* Un cambio de estado al nivel del 5 % entre los análisis de DerSimonian-Laird existente y actualizado. Se calcula, no se juzga.

*Evaluación hacia adelante en el tiempo.* El diseño retrospectivo reutiliza estudios que los autores de la revisión ya habían elegido. Para probar el método hacia adelante, los metanálisis tal como estaban publicados en noviembre de 2019 se emparejaron con los datos de análisis de una versión de la misma revisión publicada después. Los archivos de datos de las versiones posteriores se obtuvieron a mano de la Cochrane Library y no se redistribuyen. Los efectos de ambas versiones se recalcularon a partir de los datos brutos con una sola receta, que reprodujo los efectos de 2019 en el 100 % de las filas comparadas (27.046 binarias y 11.599 continuas en la comprobación no planeada; 11.471 y 5.772 en la evaluación registrada). Un metanálisis de 2019 con tres o más estudios se emparejó, por nombre de estudio, con el análisis posterior del mismo tipo que conservaba la mayor parte de sus estudios; debía conservarse al menos el 80 %, con un único candidato, y cada análisis posterior se usó una sola vez. Un caso es un par emparejado con al menos un estudio nuevo. Se calcularon dos desenlaces: «según el modelo» (los estudios de 2019 más los nuevos) y «según lo publicado» (todo el análisis posterior, con las correcciones y eliminaciones que los autores hicieron en estudios ya incluidos). Las reglas se fijaron antes de calcular cualquier desenlace.

### 2.7 Comparadores

1. *Modelo logístico simple*, ajustado al desenlace en desarrollo y congelado: distancia de $|z|$ al valor crítico, estado actual, su interacción, logaritmo del crecimiento en participantes, logaritmo del número de estudios nuevos y logaritmo del número de estudios existentes. Es el comparador más fuerte, ya que se entrena con el desenlace.
2. *Takwoingi et al.*, con los coeficientes publicados (0,1207; 0,4101 para el logaritmo de la razón de pesos, como especifica el apéndice web de ese artículo, y 0,1836 por estudio nuevo) y la razón de pesos calculada a partir de los tamaños muestrales. Su intercepto refleja una muestra en la que cambió el 62 % de las revisiones, por lo que solo se compara su discriminación.
3. *Fórmula a nivel de resumen*: la misma probabilidad calculada a partir de la estimación combinada, su error estándar y el número de estudios, integrando sobre la heterogeneidad pero sin datos a nivel de estudio.
4. *Cercanía al umbral*: la distancia de $|z|$ al valor crítico, como referencia mínima.

Para los eventos distintos del cambio de estado, el comparador es un modelo logístico ajustado a cada evento en desarrollo, con las variables del modelo simple más $\log(1+|z|)$ e $I^2$.

### 2.8 Medidas y análisis

La discriminación se midió con el AUC, global y por dirección. La calibración se midió con el error por deciles (la diferencia absoluta media entre la probabilidad predicha media y la frecuencia observada en diez grupos de igual tamaño), con la calibración global en cada dirección y con gráficos por deciles. La pendiente de calibración logística se da solo por completitud, porque en desarrollo dependía de cómo se recortaban las probabilidades cercanas a cero. La exactitud global se midió con la puntuación de Brier. La utilidad se midió como la proporción de todos los cambios de estado captados cuando se actualiza solo el 10 %, el 20 % o el 30 % de un portafolio. Los intervalos de confianza son intervalos de percentiles de 2.000 remuestreos bootstrap de revisiones completas; las diferencias entre métodos se remuestrearon de forma conjunta.

### 2.9 Hipótesis registradas

- **H1.** El AUC del método supera al del modelo logístico simple: el intervalo del 95 % de la diferencia excluye el cero.
- **H2.** Error por deciles inferior a 0,03 y calibración global dentro de 3 puntos porcentuales en cada dirección.
- **H3.** El AUC supera al de la ecuación de Takwoingi en al menos 0,15.
- **H4 (secundaria).** H1 y calibración global dentro de 3 puntos en la evaluación hacia adelante en el tiempo de las revisiones del conjunto final.

Se preespecificaron cinco análisis de sensibilidad: el intervalo de Hartung-Knapp-Sidik-Jonkman [14] en lugar del intervalo de Wald; ventanas de actualización de 3 y 10 años; al menos cinco estudios existentes; tipo de desenlace y número de estudios nuevos; y metanálisis solo de ensayos aleatorizados.

### 2.10 Estudio de simulación

Un estudio de simulación, planificado con el marco ADEMP [15], examinó si la probabilidad es exacta cuando los datos se generan como el método supone y cómo se degrada cuando no es así. Cruzó 3, 6 y 15 estudios existentes, una $I^2$ verdadera de 0, 0,3 y 0,6 y 1 o 3 estudios nuevos con diez mecanismos generadores de datos (Suplemento S4), más 6 y 10 estudios nuevos con el mecanismo base: 198 escenarios de 2.000 réplicas cada uno. El comparador fue la forma cerrada del enfoque de heterogeneidad fija de Sutton et al. El método no se modificó después de la simulación.

### 2.11 Lo que se había visto antes del registro

El conjunto de desarrollo se usó libremente a lo largo de ocho rondas de diseño. El conjunto de validación se puntuó una sola vez con el método congelado. La simulación, el análisis de otros cambios y la vida útil se habían corrido en desarrollo, y los scripts finales se ensayaron una vez en validación. La comprobación hacia adelante en el tiempo en revisiones de desarrollo y de validación no estaba planeada y se corrió antes del registro. El conjunto final se construyó diez minutos después de que el registro recibiera su sello de tiempo y se analizó una sola vez.

### 2.12 Análisis post hoc

Se añadieron dos análisis después de abrir el conjunto final, en respuesta a comentarios de revisión, sobre las puntuaciones ya guardadas; no están en el protocolo. El primero agrega a nivel de revisión: una revisión se puntúa por la probabilidad de que al menos uno de sus metanálisis cambie, $1 - \prod (1 - p_j)$, y por el mayor $p_j$, frente a si alguno de ellos cambió. El segundo describe dónde se aparta el desenlace de Hartung-Knapp-Sidik-Jonkman del desenlace de Wald.

### 2.13 Software

El método está implementado en el paquete de R `revtriage` (funciones `p_status_change()` y `p_update_changes()`). El código del análisis está en el mismo repositorio.

## 3. Resultados

### 3.1 Los tres conjuntos

Los conjuntos eran similares por construcción (Tabla 1). El caso típico es un metanálisis pequeño: cuatro estudios existentes, un estudio nuevo y un aumento del 41 % en participantes. En el 45 % de los casos la varianza de la heterogeneidad se estimó en cero. Cerca del 13 % de las actualizaciones cambiaron el estado.

**Tabla 1. Características de los casos.**

| | Desarrollo | Validación | Final |
|---|---|---|---|
| Revisiones | 1.525 | 648 | 941 |
| Metanálisis (casos) | 8.251 | 3.166 | 5.181 |
| Desenlace binario, % | 68,2 | 67,6 | 66,2 |
| Estudios existentes, mediana (RIC) | 4 (3 a 5) | 4 (3 a 6) | 4 (3 a 5) |
| Participantes existentes, mediana (RIC) | 563 (267 a 1.357) | 592 (284 a 1.524) | 623 (295 a 1.369) |
| Estudios nuevos, mediana (RIC) | 1 (1 a 3) | 1 (1 a 3) | 1 (1 a 3) |
| Crecimiento en participantes, mediana % | 42 | 42 | 41 |
| Heterogeneidad estimada en cero, % | 44,4 | 45,0 | 44,6 |
| Significativos en el metanálisis de partida, % | 35,5 | 36,4 | 36,4 |
| Cambios de estado, % | 13,0 | 13,1 | 12,8 |
| Ganaron significación, % de los no significativos | 14,7 | 16,1 | 14,1 |
| Perdieron significación, % de los significativos | 10,0 | 7,8 | 10,4 |

### 3.2 Análisis principal en el conjunto final

Se cumplieron las tres hipótesis principales (Tabla 2, Figuras 1 y 2). El AUC fue 0,877, 0,029 por encima del modelo logístico ajustado al desenlace y 0,262 por encima de la ecuación de Takwoingi (Figura 2). Usar datos a nivel de estudio en lugar del resumen combinado añadió 0,018 (0,010 a 0,027). El método sobrepredijo en 2,3 puntos porcentuales cuando el metanálisis de partida no era significativo y en 0,1 puntos cuando lo era (Figura 1).

**Tabla 2. Discriminación y calibración en el conjunto final (5.181 metanálisis, 941 revisiones, 661 cambios de estado) y en el conjunto de validación. La columna de validación procede del ensayo de los scripts finales, con su propio bootstrap; las estimaciones son las de la pasada original de validación y los intervalos difieren de ella en el tercer decimal.**

| | Conjunto final (IC del 95 %) | Conjunto de validación (IC del 95 %) |
|---|---|---|
| AUC, método a nivel de estudio | 0,877 (0,864 a 0,889) | 0,889 (0,872 a 0,904) |
| AUC, ganar significación | 0,890 (0,876 a 0,903) | 0,896 (0,879 a 0,911) |
| AUC, perder significación | 0,848 (0,822 a 0,873) | 0,832 (0,782 a 0,874) |
| AUC, modelo logístico simple | 0,848 (0,833 a 0,863) | 0,863 (0,842 a 0,883) |
| AUC, fórmula a nivel de resumen | 0,859 (0,845 a 0,873) | 0,854 (0,833 a 0,873) |
| AUC, cercanía al umbral | 0,818 (0,800 a 0,835) | 0,819 (0,795 a 0,840) |
| AUC, ecuación de Takwoingi | 0,615 (0,593 a 0,638) | 0,629 (0,599 a 0,658) |
| **H1.** Diferencia con el modelo simple | **0,029 (0,020 a 0,037)** | 0,026 (0,014 a 0,038) |
| **H3.** Diferencia con Takwoingi | **0,262 (0,235 a 0,287)** | 0,260 (0,229 a 0,290) |
| Puntuación de Brier, método / modelo simple | 0,083 / 0,088 | 0,081 / 0,086 |
| **H2.** Error por deciles, método | **0,016 (0,012 a 0,025)** | 0,015 (0,010 a 0,026) |
| Error por deciles, modelo simple | 0,006 (0,006 a 0,018) | 0,014 (0,012 a 0,028) |
| **H2.** Predicho menos observado, ganar | **+0,023 (0,012 a 0,034)** | +0,008 (-0,006 a 0,022) |
| **H2.** Predicho menos observado, perder | **+0,001 (-0,013 a 0,014)** | +0,025 (0,008 a 0,040) |
| Media predicha / observada | 14,3 % / 12,8 % | 14,5 % / 13,1 % |
| Pendiente de calibración (piso 1e-4 / 1e-2) | 0,98 / 1,07 | 1,06 / 1,15 |

![Figura 1](figures/fig1-calibration-final.png)

**Figura 1. Calibración en el conjunto final.** Probabilidad predicha media y frecuencia observada de un cambio de estado por deciles de los casos, con intervalos binomiales del 95 %. A, metanálisis que no eran significativos y podían ganar significación; B, metanálisis que eran significativos y podían perderla. Los rótulos de la figura están en inglés.

![Figura 2](figures/fig2-roc-final.png)

**Figura 2. Discriminación en el conjunto final.** Curvas ROC del método a nivel de estudio y de los cuatro comparadores.

### 3.3 Utilidad

Ordenar por el método y actualizar el 20 % superior de los metanálisis captó el 65,4 % de todos los cambios de estado, frente al 61,3 % del modelo simple, el 57,6 % de la cercanía al umbral y el 30,7 % de la ecuación de Takwoingi (Tabla 3, Figura 3). En el 10 % superior, el método y el modelo simple fueron indistinguibles.

**Tabla 3. Proporción de todos los cambios de estado captados cuando se actualiza una fracción de los metanálisis (conjunto final).**

| Orden según | 10 % superior | 20 % superior | 30 % superior |
|---|---|---|---|
| Método a nivel de estudio | 39,0 % | 65,4 % | 82,9 % |
| Modelo logístico simple | 38,9 % | 61,3 % | 77,2 % |
| Fórmula a nivel de resumen | 38,1 % | 62,9 % | 79,0 % |
| Cercanía al umbral | 35,6 % | 57,6 % | 72,9 % |
| Ecuación de Takwoingi | 16,3 % | 30,7 % | 43,9 % |
| Al azar | 10,0 % | 20,0 % | 30,0 % |
| Mejor posible | 78,4 % | 100 % | 100 % |

![Figura 3](figures/fig3-usefulness-final.png)

**Figura 3. Utilidad en el conjunto final.** Proporción de todos los cambios de estado captados frente a la proporción de metanálisis actualizados, ordenando según cada método.

### 3.4 Análisis de sensibilidad

La ventaja sobre el modelo simple se mantuvo en las ocho filas de la Tabla 4 que conservan el desenlace de Wald (cuatro de los cinco análisis preespecificados), entre 0,019 y 0,039 de AUC, con todos los intervalos excluyendo el cero (Tabla 4). Con el intervalo de Hartung-Knapp-Sidik-Jonkman el método perdió su ventaja y su calibración: sobrepredijo las ganancias en 7,0 puntos e infrapredijo las pérdidas en 15,1.

**Tabla 4. Análisis de sensibilidad en el conjunto final.**

| Análisis | Casos | Cambios | AUC | Diferencia con el modelo simple (IC del 95 %) | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|
| Ventana de actualización de 3 años | 4.774 | 569 | 0,893 | 0,031 (0,023 a 0,039) | +0,017 / +0,006 |
| Ventana de actualización de 10 años | 5.468 | 749 | 0,870 | 0,026 (0,018 a 0,034) | +0,024 / 0,000 |
| Al menos 5 estudios existentes | 1.922 | 208 | 0,901 | 0,032 (0,018 a 0,047) | 0,000 / +0,011 |
| Desenlaces binarios | 3.432 | 405 | 0,871 | 0,023 (0,011 a 0,035) | +0,019 / 0,000 |
| Otros desenlaces | 1.749 | 256 | 0,885 | 0,039 (0,024 a 0,055) | +0,033 / +0,003 |
| Un estudio nuevo | 2.685 | 268 | 0,902 | 0,037 (0,024 a 0,051) | +0,023 / +0,002 |
| Varios estudios nuevos | 2.496 | 393 | 0,847 | 0,021 (0,008 a 0,033) | +0,023 / 0,000 |
| Solo ensayos aleatorizados | 1.394 | 189 | 0,884 | 0,019 (0,002 a 0,035) | +0,030 / -0,003 |
| Intervalo de Hartung-Knapp-Sidik-Jonkman | 5.181 | 793 | 0,736 | -0,006 (-0,017 a 0,006) | +0,070 / -0,151 |

### 3.5 Vida útil

Sin ninguna búsqueda, la probabilidad de un cambio de estado en 2, 5 y 10 años tuvo un AUC de 0,859, 0,834 y 0,800 en el conjunto final, entre 0,05 y 0,06 por encima de la cercanía al umbral por sí sola, con frecuencias medias predichas y observadas a menos de medio punto porcentual (Tabla 5, Figura 4). Conocer los estudios nuevos y sus tamaños elevó el AUC a 0,90 a 0,97; la diferencia es lo que aporta una búsqueda.

**Tabla 5. Vida útil en el conjunto final.**

| | 2 años | 5 años | 10 años |
|---|---|---|---|
| Casos / revisiones | 7.613 / 1.130 | 6.041 / 987 | 3.742 / 709 |
| Ningún estudio nuevo dentro del horizonte, observado / predicho | 66,5 % / 66,0 % | 44,0 % / 46,4 % | 31,4 % / 34,0 % |
| Cambios de estado, observados / predichos | 3,8 % / 4,2 % | 7,8 % / 7,9 % | 11,9 % / 11,7 % |
| AUC sin búsqueda (IC del 95 %) | 0,859 (0,838 a 0,880) | 0,834 (0,817 a 0,852) | 0,800 (0,779 a 0,821) |
| AUC, cercanía al umbral | 0,805 | 0,781 | 0,740 |
| Diferencia (IC del 95 %) | 0,054 (0,037 a 0,070) | 0,053 (0,039 a 0,067) | 0,060 (0,045 a 0,074) |
| AUC con búsqueda | 0,967 | 0,931 | 0,903 |
| Error por deciles | 0,005 | 0,005 | 0,010 |

![Figura 4](figures/fig4-shelf-life-final.png)

**Figura 4. Vida útil en el conjunto final.** Calibración de la probabilidad de un cambio de estado en 2, 5 y 10 años, calculada sin búsqueda. Deciles de los casos con intervalos binomiales del 95 % (valores en el Suplemento S6).

### 3.6 Cambios distintos de la significación

El mismo cálculo, sin reajustar nada, ordenó los otros cuatro eventos al menos tan bien como un modelo logístico ajustado a cada uno de ellos (Tabla 6). Sobrepredijo los cuatro en 0,6 a 2,6 puntos porcentuales. «Fuera del intervalo original» fue un evento raro y sus estimaciones son imprecisas.

**Tabla 6. Otros cambios del análisis actualizado (conjunto final).**

| Evento | Observado | Predicho | AUC, método | AUC, modelo ajustado al evento | Diferencia (IC del 95 %) | Error por deciles |
|---|---|---|---|---|---|---|
| La estimación se desplaza un 50 % o más | 31,1 % | 33,4 % | 0,882 | 0,872 | 0,010 (0,006 a 0,013) | 0,024 |
| Inversión del signo | 9,1 % | 10,4 % | 0,898 | 0,887 | 0,011 (0,006 a 0,016) | 0,015 |
| Fuera del intervalo del 95 % original | 1,7 % | 2,3 % | 0,741 | 0,681 | 0,060 (0,004 a 0,114) | 0,008 |
| Cualquier señal (estado o desplazamiento) | 40,4 % | 43,0 % | 0,851 | 0,835 | 0,016 (0,011 a 0,020) | 0,027 |

### 3.7 Evaluación hacia adelante en el tiempo

*Evaluación planeada en revisiones del conjunto final (H4).* De las 192 revisiones del conjunto final con una versión posterior al corte, se obtuvieron los archivos de datos de 190 (una versión posterior había sido retirada y otra no ofrecía datos de análisis). De 1.244 metanálisis publicados hasta 2019 con tres o más estudios, 343 de 90 revisiones formaron casos (Suplemento S5); 459 se excluyeron por conservar menos del 80 % de sus estudios, 224 por candidatos empatados, 179 por no tener ningún estudio nuevo, 19 por no tener candidato, 18 por compartir un análisis posterior y 2 por otras razones. Los archivos se leyeron y puntuaron una sola vez.

El AUC fue 0,869 (0,815 a 0,919), 0,042 (0,017 a 0,066) por encima del modelo simple, y las frecuencias predicha y observada fueron 14,7 % y 15,2 % (Tabla 7, Figura 5). Lo predicho menos lo observado fue -0,005 para las ganancias (198 casos) y -0,004 para las pérdidas (145 casos). Se cumplió H4. La muestra es pequeña: los intervalos de la calibración global alcanzan de 4 a 7 puntos en cada dirección, y el error por deciles fue 0,034. Con el desenlace según lo publicado, que incluye las modificaciones de los autores a estudios existentes (24 % de los casos), el AUC fue 0,825 y el método infrapredijo en 2,8 puntos (-6,7 a 0,9). Para los demás eventos los AUC fueron de 0,84 a 0,92, con los desplazamientos y las inversiones de signo sobrepredichos en 4 puntos.

Al combinar los casos planeados y los no planeados, como especifica el protocolo (1.177 metanálisis, 335 revisiones), el AUC fue 0,870 (0,843 a 0,895), 0,052 (0,032 a 0,073) por encima del modelo simple, y lo predicho menos lo observado fue -0,015 (-0,034 a 0,004).

*Comprobación no planeada en revisiones de desarrollo y de validación.* De 2.831 metanálisis publicados hasta 2019 en 470 revisiones con una versión posterior, 834 de 245 revisiones formaron casos (Suplemento S2); 743 se excluyeron por conservar menos del 80 % de sus estudios, 507 por candidatos empatados, 675 por no tener ningún estudio nuevo, 30 por compartir un análisis posterior, 27 por no tener candidato y 15 por un cambio de escala. Los archivos llegaron en dos tandas, y la primera se puntuó antes de descargar la segunda.

El AUC fue 0,870 (0,839 a 0,900), 0,057 (0,031 a 0,086) por encima del modelo simple, y el método infrapredijo en 2,0 puntos (Tabla 7, Figura 5). La segunda tanda reprodujo la primera. Cuando el desenlace incluía las correcciones de los autores a estudios que ya estaban en la revisión, lo que ocurrió en el 28 % de los casos, el método infrapredijo en 3,5 puntos.

**Tabla 7. Evaluación hacia adelante en el tiempo: metanálisis tal como estaban publicados en noviembre de 2019 frente a una versión posterior de la misma revisión. La primera columna es la evaluación registrada; las demás son la comprobación no planeada en revisiones de desarrollo y de validación.**

| | Revisiones del conjunto final (planeada) | Otras revisiones, todas | Primera tanda | Segunda tanda | Solo revisiones de validación |
|---|---|---|---|---|---|
| Casos / revisiones | 343 / 90 | 834 / 245 | 475 / 140 | 359 / 105 | 234 / 72 |
| Observado / predicho | 15,2 % / 14,7 % | 16,2 % / 14,2 % | 16,2 % / 14,6 % | 16,2 % / 13,6 % | 16,2 % / 13,3 % |
| AUC, método (IC del 95 %) | 0,869 (0,815 a 0,919) | 0,870 (0,839 a 0,900) | 0,870 (0,825 a 0,909) | 0,871 (0,819 a 0,916) | 0,878 (0,822 a 0,928) |
| AUC, modelo simple | 0,827 | 0,814 | 0,814 | 0,810 | 0,830 |
| Diferencia (IC del 95 %) | 0,042 (0,017 a 0,066) | 0,057 (0,031 a 0,086) | 0,056 (0,027 a 0,086) | 0,061 (0,013 a 0,114) | 0,048 (-0,003 a 0,107) |
| AUC, Takwoingi | 0,676 | 0,643 | 0,609 | 0,689 | 0,575 |
| Predicho menos observado (IC del 95 %) | -0,004 (-0,044 a 0,033) | -0,020 (-0,043 a 0,003) | -0,016 (-0,047 a 0,015) | -0,025 (-0,063 a 0,009) | -0,030 (-0,068 a 0,008) |
| *Desenlace según lo publicado* |  | | | | |
| AUC, método (IC del 95 %) | 0,825 (0,758 a 0,883) | 0,849 (0,814 a 0,881) | 0,844 (0,795 a 0,887) | 0,856 (0,806 a 0,901) | 0,822 (0,754 a 0,880) |
| Diferencia con el modelo simple | 0,057 (0,031 a 0,086) | 0,042 (0,016 a 0,071) | 0,040 (0,008 a 0,074) | 0,049 (0,002 a 0,096) | 0,017 (-0,031 a 0,072) |
| Predicho menos observado | -0,028 (-0,067 a 0,009) | -0,035 (-0,061 a -0,012) | -0,033 (-0,066 a -0,001) | -0,039 (-0,079 a -0,003) | -0,068 (-0,114 a -0,026) |

![Figura 5](figures/fig5-out-of-time.png)

**Figura 5. Evaluación hacia adelante en el tiempo.** A y B, evaluación registrada en revisiones del conjunto final; C y D, comprobación no planeada en revisiones de desarrollo y de validación. Calibración por quintiles de los casos y curvas ROC con el AUC entre corchetes.

Los casos son un subconjunto seleccionado: el 71 % de los metanálisis elegibles (el 72 % en la evaluación planeada) se excluyeron, sobre todo porque el análisis se había reorganizado entre versiones o no había recibido ningún estudio, y no puede valorarse lo que el método habría hecho con ellos. Las frecuencias observadas (15,2 % y 16,2 %) no son comparables con la del diseño retrospectivo (12,8 %), porque aquí la actualización es todo lo añadido entre dos versiones (dos estudios nuevos en la mediana, frente a uno) y no los estudios de una ventana de cinco años.

### 3.8 Estudio de simulación

Con el mecanismo base, el método sobrepredijo en 1,2 puntos porcentuales en promedio, y se mantuvo dentro de 3 puntos en 184 de 198 escenarios (Tabla 8, Figura 6). De los 14 escenarios que quedaron fuera de los 3 puntos, todos menos uno tenían tres estudios nuevos. El fallo fue mayor cuando el efecto verdadero era exactamente nulo y el metanálisis existente era pequeño: el método sobrepredijo hasta en 13 puntos con tres estudios existentes y hasta en 7 con seis, y la fórmula de heterogeneidad fija hasta en 15. En los otros nueve escenarios el error estuvo entre 3,0 y 4,7 puntos, sobre todo con deriva hacia el valor nulo y con metanálisis de partida seleccionados de tres o seis estudios y sin heterogeneidad verdadera. Los metanálisis de partida seleccionados (con sesgo de publicación), los eventos raros y hasta diez estudios nuevos no lo hicieron fallar. Su AUC fue mayor que el de la fórmula de heterogeneidad fija en 186 de 198 escenarios.

**Tabla 8. Estudio de simulación: 198 escenarios de 2.000 réplicas. Los dos peores valores mostrados como +0,030 son 0,0304 y 0,0305, justo fuera de los 3 puntos.**

| Mecanismo generador de datos | Escenarios | Media de predicho menos observado | Peor escenario | Dentro de 3 puntos | AUC, método | AUC, heterogeneidad fija |
|---|---|---|---|---|---|---|
| El modelo se cumple (1 a 10 estudios nuevos) | 36 | +0,012 | +0,030 | 97 % | 0,884 | 0,866 |
| Efectos de estudio de colas pesadas | 18 | +0,010 | +0,030 | 100 % | 0,910 | 0,892 |
| El efecto deriva hacia el valor nulo | 18 | +0,013 | +0,047 | 83 % | 0,875 | 0,825 |
| Los estudios nuevos invierten el efecto | 18 | -0,008 | -0,032 | 94 % | 0,859 | 0,810 |
| Efectos fuertes | 18 | +0,012 | +0,032 | 94 % | 0,957 | 0,949 |
| Efecto exactamente nulo | 18 | +0,030 | +0,130 | 72 % | 0,891 | 0,807 |
| Varianzas intraestudio ruidosas | 18 | +0,008 | +0,024 | 100 % | 0,896 | 0,872 |
| Estudios nuevos cuatro veces más grandes | 18 | +0,007 | +0,024 | 100 % | 0,887 | 0,865 |
| Metanálisis de partida seleccionados | 18 | +0,013 | +0,046 | 89 % | 0,910 | 0,877 |
| Eventos raros | 18 | +0,011 | +0,030 | 94 % | 0,908 | 0,879 |

![Figura 6](figures/fig6-simulation.png)

**Figura 6. Estudio de simulación.** Media de la frecuencia predicha menos la observada de un cambio de estado en cada escenario, por mecanismo generador de datos, para el método a nivel de estudio y para la fórmula con la varianza de la heterogeneidad fijada en su estimación. Las líneas discontinuas marcan 3 puntos porcentuales.

### 3.9 Análisis post hoc

*Nivel de revisión.* Las 941 revisiones del conjunto final contenían una mediana de 4 metanálisis (rango intercuartílico de 2 a 7), y en el 41,4 % al menos uno cambió de estado. Puntuar una revisión por la probabilidad de que al menos uno de sus metanálisis cambie dio un AUC de 0,882 (0,862 a 0,902), frente a 0,862 del modelo simple agregado de la misma forma (diferencia 0,020, 0,010 a 0,031) y 0,770 del número de metanálisis de la revisión (Tabla 9). Tratando como independientes los metanálisis de una revisión, las frecuencias predichas y observadas en quintiles de las revisiones fueron 2/1, 19/16, 44/39, 68/61 y 91/90 %. Actualizar el 20 % de las revisiones con mayor puntuación captó el 43 % de las revisiones con algún cambio.

**Tabla 9. Agregación a nivel de revisión en el conjunto final (941 revisiones; post hoc).**

| Puntuación de la revisión | AUC para cualquier cambio de estado (IC del 95 %) |
|---|---|
| Probabilidad de que al menos un metanálisis cambie, método | 0,882 (0,862 a 0,902) |
| Mayor probabilidad entre sus metanálisis, método | 0,860 (0,837 a 0,882) |
| Probabilidad de que al menos uno cambie, modelo simple | 0,862 (0,840 a 0,884) |
| Mayor probabilidad, modelo simple | 0,842 (0,816 a 0,866) |
| Metanálisis más cercano al umbral | 0,812 (0,785 a 0,838) |
| Número de metanálisis de la revisión | 0,770 (0,740 a 0,799) |
| Mayor puntuación de Takwoingi | 0,704 (0,671 a 0,737) |

*Hartung-Knapp-Sidik-Jonkman.* Las dos definiciones discrepan primero sobre el análisis existente: el 36,4 % de los metanálisis de partida eran significativos con el intervalo de Wald y el 25,1 % con el otro, y 713 de los 1.886 metanálisis de partida significativos con el intervalo de Wald (38 %) no eran significativos con Hartung-Knapp-Sidik-Jonkman. Estos tenían una mediana de tres estudios, para los cuales el valor crítico es 4,30 en lugar de 1,96. Para ellos el método da la probabilidad de perder significación (media del 17,1 %), mientras que con la otra definición solo pueden ganarla, y el 51,6 % la ganó. La discriminación frente al desenlace de Hartung-Knapp-Sidik-Jonkman aumentó con el número de estudios existentes, de 0,675 con tres a 0,887 con once o más, cuando los dos intervalos casi coinciden.

## 4. Discusión

### 4.1 Hallazgos principales

La probabilidad de que un conjunto de estudios nuevos, de los que solo se conoce el tamaño, cambie la significación estadística de un metanálisis puede calcularse sin simulación y es exacta. En 5.181 metanálisis de 941 revisiones Cochrane que no se habían tocado antes de registrar un protocolo, discriminó mejor que un modelo logístico entrenado con el propio desenlace, y mucho mejor que la única ecuación publicada para esta tarea; sus probabilidades quedaron a unos dos puntos porcentuales de las frecuencias observadas. Se sostuvo en los análisis de sensibilidad que conservan el intervalo de Wald, frente a versiones posteriores de las revisiones y en 184 de 198 escenarios simulados. Combinada con un modelo de cómo llegan los estudios, da una probabilidad de cambio utilizable en el momento en que se publica una revisión.

### 4.2 Relación con trabajos anteriores

La cantidad es la de Sutton et al. [3]. Lo que este artículo le añade es un cálculo determinista para cualquier número de estudios nuevos, las dos direcciones, la incertidumbre de la varianza de la heterogeneidad y una evaluación. Las dos últimas están ligadas. Con una varianza entre estudios fija, el cálculo está mal calibrado, porque en casi la mitad de estos metanálisis la estimación es cero mientras que el valor verdadero no lo es; durante el desarrollo, integrar sobre ella aportó la mayor parte de la ganancia en calibración, y entrar los estudios uno por uno, la ganancia en discriminación sobre la fórmula a nivel de resumen (0,018 de AUC en el conjunto final).

La ecuación de Takwoingi ordenó estas actualizaciones solo un poco mejor que el azar (AUC 0,615). La comparación es justa con la tarea, pero no con la intención de esa herramienta: se construyó para predecir cambios de conclusiones en una muestra en la que cambió el 62 % de las revisiones, y no tiene ningún término para la cercanía del resultado actual al umbral, que por sí sola da un AUC de 0,818.

### 4.3 ¿Por qué no el modelo logístico?

Un modelo logístico con seis términos quedó a 0,029 del método en el conjunto final, estuvo mejor calibrado por deciles y captó tantos cambios como el método en la décima parte superior. Tres cosas los separan. Primero, el modelo logístico se entrena con el evento en datos del mismo diseño, y su calibración es la de esos datos. En la evaluación registrada hacia adelante en el tiempo, donde la actualización se define de otra forma, la ventaja del método fue 0,042 (0,017 a 0,066), y 0,052 (0,032 a 0,073) en todos los casos hacia adelante en el tiempo, frente a 0,029 (0,020 a 0,037) en el diseño retrospectivo. Los intervalos se solapan: la ventaja se mantuvo hacia adelante en el tiempo, y no podemos afirmar que creciera. Segundo, el modelo logístico predice un evento con un umbral. El método dio los otros cuatro eventos de la Tabla 6 sin reajustar nada, mientras que cada comparador tuvo que ajustarse a su propio evento, y admite cualquier umbral de decisión y nivel de significación, aunque aquí solo se evaluó el valor nulo al 5 %. Tercero, en el nivel en que deciden los editores, la revisión, la ventaja se mantuvo (sección 3.9). El modelo logístico es, con todo, un resumen justo de hasta dónde llega la información simple: la cercanía al umbral y la cantidad de evidencia nueva llevan la mayor parte de la señal.

### 4.4 Lo que la probabilidad no es

Predice un evento estadístico. En una comprobación exploratoria frente a los cambios de conclusiones registrados por Bashir, Dunn y Surian [7] en 92 revisiones enlazables fuera del conjunto final (22 cambios), la mayor probabilidad entre los metanálisis de una revisión tuvo un AUC de 0,65 (0,52 a 0,78) para un cambio de conclusiones, no mejor que contar los ensayos nuevos (0,71); el cambio real de significación de esos metanálisis tampoco lo predijo (0,55). Las conclusiones cambian por razones que el cálculo no ve: nuevos daños, nuevos comparadores, certeza de la evidencia. La probabilidad es un insumo de una decisión que las guías ya plantean como multifactorial [2], y el paquete mantiene los desencadenantes cualitativos separados de ella.

### 4.5 Limitaciones

*Sobrepredice ligeramente.* En 1,5 puntos en conjunto en el conjunto final, en 2,3 cuando el metanálisis de partida no es significativo y en cerca de un punto a lo largo de la simulación. Se cumplió el criterio registrado de 3 puntos, pero el intervalo para la dirección «ganar» llega a 3,4. En validación el exceso mayor estuvo en la otra dirección (2,5 puntos para las pérdidas, 0,8 para las ganancias), así que no lo corregimos.

*Un modelo ajustado está mejor calibrado por deciles.* El modelo logístico simple tuvo un error por deciles de 0,006 frente a 0,016. Está ajustado a la tasa de eventos de estos datos; el método no lo está, y por eso mismo puede usarse fuera de ellos.

*Sin ventaja en la parte más alta.* En el 10 % de los metanálisis con mayor probabilidad, el método captó tantos cambios como el modelo simple.

*Solo DerSimonian-Laird e intervalos de Wald.* Con intervalos de Hartung-Knapp-Sidik-Jonkman las probabilidades son erróneas en ambas direcciones. La razón principal no es el cálculo de la actualización sino el punto de partida: con tres o cuatro estudios, el valor crítico de la distribución $t$ es 4,30 o 3,18, de modo que más de un tercio de los análisis significativos con el intervalo de Wald no son significativos con el otro, y el método los asigna a la dirección equivocada (sección 3.9). Una versión para ese intervalo redefiniría el evento. Con un estudio nuevo, su estimación de la varianza sigue siendo una función de la estimación nueva, así que la construcción se extiende; con varios, depende de su dispersión bajo pesos de efectos aleatorios, que los dos resúmenes usados aquí no determinan, y haría falta una aproximación adicional. No hemos hecho ninguna de las dos cosas. La máxima verosimilitud restringida es otro asunto. El cálculo se apoya en que el estimador de DerSimonian-Laird es una función explícita de $Q$, lo que hace del análisis actualizado una función de la estimación combinada y de la $Q$ interna de los estudios nuevos. La estimación por máxima verosimilitud restringida no tiene esa forma y tendría que resolverse en cada punto de la malla, con una reducción distinta de los estudios nuevos. Por tanto, el método describe el análisis que comunican la mayoría de las revisiones Cochrane publicadas, no el que recomiendan las guías actuales.

*Efectos nulos y metanálisis pequeños.* La simulación localizó el fallo principal: un efecto verdaderamente nulo con pocos estudios existentes, donde el método sobrepredice hasta en 13 puntos con tres estudios y en 7 con seis.

*Modificaciones de estudios existentes.* El método predice la consecuencia de añadir estudios. Cuando los autores también corrigieron o eliminaron estudios ya incluidos, lo que ocurrió en el 24 % de los casos de la evaluación registrada hacia adelante en el tiempo, infrapredijo en 2,8 puntos (-6,7 a 0,9); en la comprobación no planeada, 28 % y 3,5 puntos (-6,1 a -1,2).

*El diseño es retrospectivo, y en parte también lo es la comprobación hacia adelante en el tiempo.* Los estudios nuevos son los que los autores de la revisión incluyeron más tarde, con los tamaños que comunicaron, no lo que habría encontrado una búsqueda en el corte. Solo las revisiones que se actualizaron entran en la evaluación hacia adelante en el tiempo.

*Alcance.* Revisiones Cochrane de intervenciones; logaritmos de odds ratio y diferencias de medias estandarizadas. Otras medidas de efecto usan las mismas distribuciones previas sin haber sido evaluadas.

*Las muestras hacia adelante en el tiempo son pequeñas.* La registrada tiene 343 metanálisis y 52 cambios; confirma la discriminación y acota la calibración global solo a unos 5 puntos.

*Análisis no planeados.* La comprobación hacia adelante en el tiempo en revisiones de desarrollo y de validación no estaba en el protocolo, y el 72 % de sus casos procede de revisiones cuyos metanálisis de 2019 informaron los hiperparámetros.

### 4.6 Uso

Un grupo de revisión necesita, para cada metanálisis de interés, el efecto, el error estándar y el tamaño de cada estudio incluido, que da un diagrama de bosque, y los tamaños muestrales de los estudios candidatos encontrados por una búsqueda o un servicio de vigilancia. No hace falta extraer datos. Donde no existe búsqueda, la versión de vida útil necesita solo los años de publicación de los estudios incluidos. Ordenar un portafolio según cualquiera de las dos, y avanzar por él de arriba abajo, capta cerca de dos tercios de los cambios de estado con una quinta parte del trabajo. Los editores actualizan revisiones, no diagramas de bosque. Cuando una revisión tiene desenlaces principales preespecificados, la probabilidad debe calcularse para ellos. Cuando no los tiene, la probabilidad de que al menos un metanálisis cambie ordenó las revisiones mejor que la mayor probabilidad individual (sección 3.9); crece con el número de metanálisis, lo cual es apropiado para la pregunta «¿cambiará algo en esta revisión?» y no para «¿cambiará su resultado principal?». Estos datos no identifican los desenlaces principales, así que la segunda pregunta no se evaluó. Los umbrales a partir de los cuales actúa un grupo son cuestión de capacidad, no del método, y no proponemos ninguno.

## 5. Conclusión

Una pregunta que los editores se han hecho de manera informal durante décadas, si es probable que los estudios nuevos cambien el resultado, tiene una respuesta sin simulación que puede leerse en un diagrama de bosque y una lista de tamaños muestrales. Es exacta en revisiones Cochrane que nunca había visto, hacia adelante en el tiempo y bajo la mayoría de las violaciones que pudimos simular; no es una predicción de cambios en las conclusiones.

---

## Declaraciones

**Registro.** Open Science Framework, <https://osf.io/n28ah>, registrado el 29 de noviembre de 2026 a las 20:19 hora local (UTC-5; 30 de noviembre, 01:19 UTC), antes de construir el conjunto final.

**Análisis fuera del protocolo.** La comprobación hacia adelante en el tiempo en revisiones de desarrollo y de validación (sección 3.7) y los análisis post hoc de la sección 3.9.

**Desviaciones del protocolo.** Para la evaluación hacia adelante en el tiempo de las revisiones del conjunto final se usó la versión más reciente de cada revisión, como se registró; la comprobación no planeada anterior había usado la primera versión posterior al corte (30 de 481 revisiones tenían más de una). No pudieron obtenerse los archivos de datos de dos de las 192 revisiones: la versión posterior de una había sido retirada, y la de la otra no ofrecía datos de análisis para descargar.

**Contribuciones del autor (CRediT).** Javier Núñez: conceptualización, metodología, software, análisis formal, investigación, curación de datos, visualización, redacción (borrador original, revisión y edición).

**Uso de IA generativa.** Claude (Anthropic; familia de modelos Claude 5, usada a través de Claude Code) se usó en noviembre de 2026 para escribir y probar código, correr los análisis bajo la dirección del autor y redactar y editar el texto y las figuras a partir de los datos del autor. Está disponible en <https://claude.com>. El autor dirigió el trabajo, revisó todo el código, los resultados y el texto, y es responsable de ellos.

**Declaración de financiación.** Este trabajo no recibió ninguna subvención específica de organismos de financiación de los sectores comercial o sin ánimo de lucro.

**Conflictos de intereses.** El autor declara no tener ninguno.

**Declaración ética.** El estudio usó datos agregados publicados de revisiones sistemáticas; no se requirió aprobación ética.

**Declaración de disponibilidad de datos.** Los datos de origen son públicos [13]. El paquete de R, los scripts de análisis y las tablas derivadas están disponibles en <https://github.com/jnverbel/revtriage> con licencia MIT. El protocolo registrado y su sello de tiempo están en <https://osf.io/n28ah>. Los archivos de datos de análisis de las versiones de revisiones Cochrane publicadas después de 2019 se descargaron de la Cochrane Library y no pueden redistribuirse; se proporcionan la lista de revisiones y los scripts que leen los archivos.

---

## Referencias

1. Shojania KG, Sampson M, Ansari MT, Ji J, Doucette S, Moher D. How quickly do systematic reviews go out of date? A survival analysis. *Ann Intern Med* 2007;147:224-233. doi:10.7326/0003-4819-147-4-200708210-00179
2. Garner P, Hopewell S, Chandler J, et al. When and how to update systematic reviews: consensus and checklist. *BMJ* 2016;354:i3507. doi:10.1136/bmj.i3507
3. Sutton AJ, Donegan S, Takwoingi Y, Garner P, Gamble C, Donald A. An encouraging assessment of methods to inform priorities for updating systematic reviews. *J Clin Epidemiol* 2009;62:241-251. doi:10.1016/j.jclinepi.2008.04.005
4. Langan D, Higgins JPT, Gregory W, Sutton AJ. Graphical augmentations to the funnel plot assess the impact of additional evidence on a meta-analysis. *J Clin Epidemiol* 2012;65:511-519. doi:10.1016/j.jclinepi.2011.10.009
5. Takwoingi Y, Hopewell S, Tovey D, Sutton AJ. A multicomponent decision tool for prioritising the updating of systematic reviews. *BMJ* 2013;347:f7191. doi:10.1136/bmj.f7191
6. Bashir R, Surian D, Dunn AG. The risk of conclusion change in systematic review updates can be estimated by learning from a database of published examples. *J Clin Epidemiol* 2019;110:42-49. doi:10.1016/j.jclinepi.2019.02.015
7. Bashir R, Dunn AG, Surian D. A rule-based approach for automatically extracting data from systematic reviews and their updates to model the risk of conclusion change. *Res Synth Methods* 2021;12:216-225. doi:10.1002/jrsm.1473
8. Núñez J. Five published signals for updating meta-analyses, applied and evaluated: an exploratory and confirmatory study of when they work and when they can be used at all. Preprint. Zenodo; 2026. doi:10.5281/zenodo.22050351
9. Collins GS, Reitsma JB, Altman DG, Moons KGM. Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement. *BMJ* 2015;350:g7594. doi:10.1136/bmj.g7594
10. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177-188. doi:10.1016/0197-2456(86)90046-2
11. Biggerstaff BJ, Tweedie RL. Incorporating variability in estimates of heterogeneity in the random effects model in meta-analysis. *Stat Med* 1997;16:753-768.
12. van Zwet E, Schwab S, Senn S. The statistical properties of RCTs and a proposal for shrinkage. *Stat Med* 2021;40:6107-6117. doi:10.1002/sim.9173
13. Schwab S, Kreiliger G, Held L. Assessing treatment effects and publication bias across different specialties in medicine: a meta-epidemiological study. *BMJ Open* 2021;11:e045942. doi:10.1136/bmjopen-2020-045942. Data: <https://osf.io/xjv9g/>.
14. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. *BMC Med Res Methodol* 2014;14:25. doi:10.1186/1471-2288-14-25
15. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med* 2019;38:2074-2102. doi:10.1002/sim.8086
