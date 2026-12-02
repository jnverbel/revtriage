# Predicción de un cambio de significación estadística cuando los metanálisis se actualizan con máxima verosimilitud restringida y el intervalo de Hartung-Knapp-Sidik-Jonkman: una evaluación registrada en revisiones Cochrane

Javier Núñez

Investigador independiente, Colombia. ORCID 0009-0003-9770-4986.
Correspondencia: jnverbel@gmail.com

Traducción del autor al español. La versión de referencia es la inglesa: en caso de discrepancia prevalece el texto en inglés. Preprint, versión 1, 2 de diciembre de 2026. Sin revisión por pares.

---

## Resumen

Cochrane estima ahora la varianza entre estudios por máxima verosimilitud restringida (REML) y recomienda el intervalo de Hartung-Knapp-Sidik-Jonkman (HKSJ) cuando esa estimación es mayor que cero y hay más de dos estudios. Un cálculo publicado de la probabilidad de que estudios nuevos, de los que solo se conoce el tamaño, cambien la significación estadística de un metanálisis se construyó para el análisis de DerSimonian-Laird y no se traslada a este. Lo extendemos siguiendo el análisis recomendado en cada punto de su integral numérica, con su modelo sin cambios y sin ajustar nada al nuevo desenlace. Con un protocolo registrado antes de calcular cualquier desenlace del conjunto sellado bajo ese análisis, en 941 revisiones Cochrane (5.181 metanálisis, 756 cambios) el área bajo la curva ROC (AUC) fue 0,902 (IC del 95 % 0,893 a 0,911): 0,050 (0,040 a 0,060) por encima de un modelo logístico y 0,019 (0,012 a 0,025) por encima de un bosque aleatorio, ambos ajustados al desenlace, y 0,144 (0,130 a 0,159) por encima del cálculo publicado. Las frecuencias predicha y observada fueron 15,6 % y 14,6 %, con las ganancias de significación sobrepredichas en 1,7 puntos. Actualizar la quinta parte con mayor probabilidad captó el 70 % de los cambios. Frente a las versiones publicadas después de 2019 (162 revisiones) el AUC fue 0,893 (0,863 a 0,922), a la par del bosque aleatorio; una muestra menor de pares de versiones no pudo separar los métodos. Se cumplieron las cinco hipótesis registradas. De 3.282 metanálisis significativos con tres o más estudios en 1.524 revisiones, el 24 % no era significativo con el análisis recomendado. El método predice un evento estadístico, no un cambio de las conclusiones.

**Palabras clave:** actualización de revisiones sistemáticas; metanálisis; máxima verosimilitud restringida; Hartung-Knapp-Sidik-Jonkman; predicción; priorización de la investigación.

---

## Puntos destacados

**Lo que ya se sabe**

- Un cálculo publicado da la probabilidad de que estudios nuevos, de los que solo se conoce el tamaño, cambien la significación estadística de un metanálisis analizado con DerSimonian-Laird y un intervalo de tipo Wald.
- Cochrane estima ahora la heterogeneidad por máxima verosimilitud restringida y recomienda el intervalo de Hartung-Knapp-Sidik-Jonkman cuando la heterogeneidad estimada es mayor que cero y hay más de dos estudios; las probabilidades publicadas fallan frente a un desenlace definido con el intervalo HKSJ.

**Lo que es nuevo**

- El cálculo se extiende a ese análisis sin ajustar nada al nuevo desenlace. En 941 revisiones Cochrane selladas, con un protocolo registrado, superó a un modelo logístico, a un bosque aleatorio y al cálculo publicado.
- En los metanálisis Cochrane con tres o más estudios, uno de cada cuatro resultados significativos no es significativo con el análisis recomendado.

**Impacto potencial para los lectores de RSM ajenos al campo de los autores**

- Los grupos que adopten el análisis recomendado pueden ordenar sus prioridades de actualización a partir de un diagrama de bosque y de los tamaños de los estudios nuevos, antes de cualquier extracción de datos.
- El artículo indica dónde es más débil la extensión: las ganancias de significación se sobrepredicen ligeramente y, después de 2019, un bosque aleatorio rinde igual.

---

## 1. Introducción

Las revisiones sistemáticas se desactualizan, y la capacidad para actualizarlas es limitada [1,2]. Una manera de fijar prioridades es preguntar, para cada metanálisis, qué tan probable es que los estudios hallados en una búsqueda nueva cambien su resultado. Sutton y colaboradores propusieron estimar por simulación la probabilidad de que estudios nuevos, de los que solo se conocen los tamaños muestrales, cambien la significación estadística de un metanálisis [3]. Un artículo anterior, un preprint en revisión, derivó esa probabilidad sin simulación y la evaluó con un protocolo registrado en revisiones Cochrane [4]; lo llamamos el método publicado o el cálculo publicado. Ese método, como la propuesta que formaliza, se construyó para el análisis que ejecutaba Review Manager 5: la estimación de DerSimonian-Laird de la varianza entre estudios y un intervalo de confianza de tipo Wald [5].

Desde entonces Cochrane ha cambiado ese análisis: en enero de 2025 se introdujeron nuevos métodos de efectos aleatorios en RevMan [6]. La varianza entre estudios se estima ahora por defecto por máxima verosimilitud restringida (REML) [7,8,9], y está disponible el intervalo de Hartung-Knapp-Sidik-Jonkman (HKSJ) [10,11]. El intervalo por defecto sigue siendo el de tipo Wald, pero RevMan insta a los autores a usar HKSJ cuando la varianza entre estudios estimada es mayor que cero y hay más de dos estudios [7], y la guía explicativa de Cochrane recomienda exactamente esa regla [12]. La llamamos el árbol de decisión. Sus dos ramas evitan las debilidades conocidas de cada intervalo: el intervalo de tipo Wald es demasiado estrecho cuando la heterogeneidad se estima a partir de pocos estudios, y el intervalo HKSJ puede ser más estrecho que el de tipo Wald cuando la estimación de la heterogeneidad es cero y es muy ancho con dos estudios [7,13,14].

El cambio importa para lo que significa un cambio de estado. En 689 metanálisis Cochrane con tres o más estudios, el 25,1 % de los resultados que eran significativos con el análisis de DerSimonian-Laird no lo eran con HKSJ [13]; en 114 metanálisis de efectos aleatorios significativos en cáncer avanzado la proporción fue 29,8 % [15]. Con el árbol de decisión el intervalo también cambia de tipo cuando la estimación de la heterogeneidad cruza el cero, de modo que una actualización puede cambiar el estado de un metanálisis cambiando el intervalo que se usa. El artículo anterior comunicó que sus probabilidades no se trasladan: frente al desenlace definido con HKSJ en todos los análisis, su AUC en el conjunto final bajó de 0,877 a 0,736, y la calibración falló en ambas direcciones [4]. Lo señaló como una limitación y lo dejó abierto.

Las herramientas que anticipan el resultado de una actualización, como la potencia condicional de un metanálisis actualizado [16] y los cálculos de potencia para el metanálisis de efectos aleatorios [17], se desarrollaron para una prueba basada en la distribución normal, con la estimación de DerSimonian-Laird de la heterogeneidad. En búsquedas en PubMed y en la web, que no fueron sistemáticas, no encontramos ningún método que prediga un cambio de estado con REML o con el intervalo HKSJ, ni ningún estudio que aplicara el árbol de decisión completo a un conjunto grande de metanálisis publicados.

Este artículo hace tres cosas. Extiende el cálculo al análisis recomendado sin cambiar su modelo ni sus hiperparámetros y sin ajustar nada al nuevo desenlace (secciones 2.1 a 2.3). Evalúa la extensión con un protocolo registrado antes de que se hubiera calculado cualquier desenlace de las revisiones selladas bajo ese análisis, frente a un modelo logístico, un bosque aleatorio y el cálculo publicado, con dos evaluaciones sobre versiones publicadas después de 2019 (secciones 2.4 a 2.8). Y describe lo que el árbol de decisión hace con la significación de los metanálisis Cochrane tal como estaban en 2019 (sección 3.1).

---

## 2. Métodos

La evaluación siguió un protocolo registrado en el Open Science Framework antes de abrir los conjuntos sellados (<https://osf.io/uprbg>, versión 1.0, 1 de diciembre de 2026). La sección 2.10 enumera lo que se había visto antes del registro. La comunicación sigue TRIPOD+AI [18] (Suplemento S3).

### 2.1 La cantidad y el análisis que se sigue

Un metanálisis de efectos aleatorios existente tiene $k$ estudios con efectos $y_i$, errores estándar $s_i$ y tamaños muestrales $n_i$. Una búsqueda ha identificado $m$ estudios nuevos, de los que solo se conocen los tamaños muestrales $n^*_1, \dots, n^*_m$. El estado de un análisis es si su intervalo de confianza del 95 % excluye el valor nulo. La cantidad de interés es

$$ p = \Pr\{\text{status of the analysis of all } k+m \text{ studies} \ne \text{status of the existing analysis}\}, $$

en ambas direcciones: un análisis no significativo puede ganar significación y uno significativo puede perderla. En el método publicado ambos análisis son de DerSimonian-Laird con un intervalo de tipo Wald. Aquí ambos siguen el árbol de decisión.

*Varianza entre estudios.* $\hat\tau^2$ es la estimación REML, definida como el maximizador global de la verosimilitud restringida sobre $\tau^2 \ge 0$.

*Intervalos.* Con pesos $w_i = 1/(s_i^2 + \hat\tau^2)$, $W = \sum w_i$ y $\hat\mu = \sum w_i y_i / W$ sobre los $K$ estudios de un análisis, el intervalo de tipo Wald es $\hat\mu \pm z_{0.975}/\sqrt{W}$, y el intervalo HKSJ es

$$ \hat\mu \pm t_{K-1,\,0.975}\,\sqrt{\frac{\sum w_i (y_i - \hat\mu)^2}{(K-1)\,W}} . $$

El factor de varianza $\sum w_i (y_i - \hat\mu)^2/(K-1)$ no se trunca en uno. RevMan tampoco lo trunca, lo cual comprobamos en análisis publicados que usaron HKSJ (secciones 2.9 y 3.9).

*Árbol de decisión.* El intervalo HKSJ se usa cuando $\hat\tau^2 > 0$, de forma estricta, y $K > 2$; en otro caso, el intervalo de tipo Wald. Todos los casos de este estudio tienen al menos tres estudios existentes, así que el intervalo lo decide si $\hat\tau^2$ es cero, en el metanálisis de partida y de nuevo en la actualización.

### 2.2 El modelo, sin cambios

El modelo generador y sus hiperparámetros son los del método publicado [4], y aquí solo los resumimos. La varianza entre estudios verdadera se expresa como una proporción $\rho = \tau^2/(\tau^2 + s^2)$ de la varianza intraestudio típica $s^2$, con una distribución previa Beta y la verosimilitud de la $Q$ de Cochran aproximada por una distribución gamma [19]; su distribución posterior se evalúa en 30 puntos. Dado $\tau^2$, la razón señal/ruido del efecto combinado verdadero tiene como distribución previa una mezcla de media cero de tres distribuciones normales, que contrae el efecto esperado de los estudios futuros hacia el valor nulo [20]. La varianza muestral de un estudio nuevo de tamaño $n^*_j$ es $v^*_j = u/n^*_j$, y la incertidumbre de $u$ la recogen tres nodos de cuadratura. Con probabilidad 0,02 la estimación combinada de los estudios nuevos se extrae de una distribución 4,9 veces más ancha, que representa evidencia discordante. Los hiperparámetros se estimaron una sola vez en las revisiones de desarrollo, por separado para los desenlaces binarios y para los demás, a partir de los metanálisis de partida y de la estimación combinada de los estudios nuevos; ninguno se ajustó a un cambio de significación bajo ningún análisis, y ninguno se reestimó para este artículo.

La probabilidad es la integral de una función indicadora sobre $\rho$, $u$, la estimación combinada de efecto fijo $\bar y^*$ de los estudios nuevos y su estadístico de Cochran interno $Q^*$, evaluada por cuadratura determinista en una malla de 30 por 3 por 101 por 5 puntos: hasta 45.450 evaluaciones del análisis actualizado (9.090 con un estudio nuevo, para el cual $Q^*$ es cero).

### 2.3 La extensión

Lo que cambia es el análisis actualizado evaluado en cada uno de esos puntos. En el método publicado está disponible en forma cerrada, porque la estimación de DerSimonian-Laird del análisis actualizado es una función exacta de $(\bar y^*, Q^*)$. Con REML y HKSJ no lo es, y la extensión lo resuelve en cada punto.

*Lo que aportan los estudios nuevos.* Para un valor candidato $t$ de la varianza entre estudios del análisis actualizado, sean $w_i(t) = 1/(s_i^2 + t)$ y $\omega_j(t) = 1/(v^*_j + t)$ los pesos de los estudios existentes y de los nuevos. La estimación combinada, la verosimilitud restringida y su derivada, y la suma de cuadrados de HKSJ dependen de los efectos no observados $y^*_j$ de los estudios nuevos mediante sumas de la forma $\sum_j \omega_j(t)\,y^*_j$, $\sum_j \omega_j(t)\,(y^*_j - \bar y^*)^2$ y $\sum_j \omega_j(t)^2\,(y^*_j - \bar y^*)^2$. Con un estudio nuevo, o con estudios nuevos de igual tamaño, estas son funciones exactas de $(\bar y^*, Q^*)$, y el cálculo sigue el modelo salvo el error de la malla (Suplemento S1, Proposición 1). Con estudios nuevos de tamaños desiguales no lo son, y cada una se sustituye por una cantidad con la misma esperanza: la primera por $\bar y^* \sum_j \omega_j(t)$, y las otras dos por $Q^*$ multiplicada por la razón entre las esperanzas de la suma exacta y de $Q^*$ (Proposición 2). Los sustitutos están acotados: para la suma de cuadrados interna de los estudios nuevos que entra en HKSJ, el error es como máximo $(\sqrt R - 1)/(\sqrt R + 1)$ veces $Q^*$, donde $R$ es la razón entre el mayor y el menor de los estudios nuevos (Proposición 3). Estas cotas valen para los ingredientes, no para la probabilidad; el error de la probabilidad se mide en la sección 3.8.

*REML.* La verosimilitud restringida puede tener más de un máximo local, y una iteración iniciada en un valor puede detenerse en el equivocado. El solucionador recorre la derivada de la verosimilitud restringida en una malla de múltiplos de la varianza intraestudio típica, con cuatro puntos por década; cada cambio de signo de positivo a negativo encierra un máximo local, que se localiza con la variante de Illinois de la regla de falsa posición; el cero es candidato cuando la derivada en cero no es positiva; y se devuelve el candidato con mayor verosimilitud restringida. Como la malla se define en múltiplos de la varianza intraestudio típica, la estimación no depende de la escala de los efectos.

*Intervalo y cambio de intervalo.* Con el $\hat\tau^2$ actualizado, el cálculo forma la estimación actualizada, la semiamplitud del intervalo de tipo Wald, la semiamplitud HKSJ con el factor de varianza sin truncar y el cuantil $t$ con $k + m - 1$ grados de libertad, y aplica el árbol de decisión. El metanálisis de partida se analiza con la misma regla, de modo que el evento compara cosas comparables.

*Propiedades.* La probabilidad no cambia cuando se invierten los signos de los efectos, cuando los efectos y los errores estándar se multiplican por una constante positiva, ni cuando se reordenan los estudios. Dos decisiones lo garantizan: REML como máximo global en una malla sin escala, y «mayor que cero» como desigualdad estricta, sin tolerancia absoluta.

*Costo.* En cada punto de la malla se resuelve un problema REML. En un ejemplo con cinco estudios existentes y dos nuevos, el cálculo publicado tardó 0,03 segundos y la extensión 0,3 segundos en un computador personal.

El mismo código da la probabilidad con REML y el intervalo de tipo Wald, con REML o DerSimonian-Laird y HKSJ en todos los análisis, y la de un cambio en si el intervalo de predicción [21] excluye el valor nulo; estos son análisis secundarios (sección 2.8). El intervalo de predicción es el que comunica RevMan: $\hat\mu \pm c\,\sqrt{\hat\tau^2 + \mathrm{se}(\hat\mu)^2}$, con el cuantil normal y el error estándar de tipo Wald, o con el cuantil $t$ con $K - 1$ grados de libertad y el error estándar HKSJ, según lo decida el árbol de decisión (Suplemento S1).

### 2.4 Datos y diseño

*Fuente.* Los datos a nivel de estudio de la Cochrane Database of Systematic Reviews compilados por Schwab, Kreiliger y Held: revisiones seleccionadas el 11 de noviembre de 2019, CC-BY 4.0 [22], con la escala de análisis del artículo anterior: logaritmos de la razón de momios (odds ratio) para desenlaces binarios, diferencias de medias estandarizadas para desenlaces continuos y la estimación comunicada para los desenlaces de varianza inversa genérica. Los pocos desenlaces analizados a partir de datos de participantes individuales (59 de los casos del conjunto final) se tratan como binarios.

*División.* La del artículo anterior, sin cambios: las revisiones se asignaron mediante un hash del identificador de la revisión a los conjuntos de desarrollo (50 %), de validación (20 %) y final (30 %).

*Casos.* Los del artículo anterior: para cada metanálisis sin estudios repetidos se eligió por hash un año de corte entre los años con al menos tres estudios publicados hasta el corte y al menos uno en los cinco años siguientes. Los estudios hasta el corte forman el análisis existente; los de los cinco años siguientes forman la actualización.

*Desenlace.* Un cambio de estado al nivel del 5 % entre el análisis existente y el actualizado, cada uno analizado con REML y el árbol de decisión. Se calcula, no se juzga.

*Lo que se mantuvo sellado.* La extensión se diseñó solo con el conjunto de desarrollo. Los conjuntos de validación y final se habían abierto para el artículo anterior, con otro desenlace; para este estudio no se había calculado, antes del registro, ningún desenlace con REML ni con el árbol de decisión, ninguna probabilidad de la extensión ni ningún comparador en ninguno de los dos (sección 2.10). El conjunto final es la evaluación principal. El conjunto de validación se abrió en la misma sesión y se comunica a su lado como réplica, sin ningún criterio asociado.

### 2.5 Evaluaciones sobre versiones publicadas después de 2019

El diseño retrospectivo reutiliza estudios que los autores de la revisión ya habían elegido. Dos diseños prueban el cálculo hacia adelante en el tiempo. Los datos de análisis de las versiones posteriores los descargó a mano el autor de la Cochrane Library y no se redistribuyen.

*El análisis de 2019 frente a la versión posterior.* El diseño y los casos son los del artículo anterior [4]: cada metanálisis con tres o más estudios tal como estaba publicado en noviembre de 2019 se emparejó, por nombre de estudio, con el análisis del mismo tipo de una versión publicada después que conservaba la mayor parte de sus estudios (al menos el 80 %, con un único candidato, y cada análisis posterior usado una sola vez); un caso es un par emparejado con al menos un estudio nuevo. Las reglas de emparejamiento se escribieron antes de ver cualquier desenlace y no se cambiaron. Se calcularon dos desenlaces: «según el modelo» (los estudios de 2019 más los nuevos) y «según lo publicado» (todo el análisis posterior, con las correcciones y eliminaciones hechas a estudios ya incluidos). Hubo 234 casos de 72 revisiones de validación y 343 casos de 90 revisiones del conjunto final. La hipótesis se decide con los dos conjuntos juntos, sobre el desenlace según el modelo; cada conjunto y el desenlace según lo publicado se comunican sin ningún criterio asociado.

*Pares de versiones publicadas ambas después de 2019.* Ninguna de las dos versiones está en los datos de 2019, así que ambas se leyeron de los archivos de Cochrane, con la versión anterior de cada par como metanálisis de partida y las mismas reglas de emparejamiento. Un archivo se asignó a una versión por las fechas que lleva sellado, con una regla fijada y comprobada en archivos de revisiones de desarrollo. La lectura y el emparejamiento se escribieron y ensayaron en los 70 pares de revisiones de desarrollo y se registraron en el repositorio antes de leer cualquier dato de estudios de un par de una revisión de validación o del conjunto final. Los 91 pares de revisiones de validación y del conjunto final se evaluaron juntos, una sola vez. Se esperaban pocos casos, y el resultado se comunica sin ningún criterio asociado.

*Seguimiento prospectivo.* El registro se compromete a aplicar el mismo código congelado a cada versión nueva de las revisiones de los datos de 2019 publicada en los 12 y en los 24 meses posteriores al registro, y a comunicar cada una en un plazo de seis meses como adenda, sea cual sea el resultado. No forma parte de este artículo.

### 2.6 Lo que el árbol de decisión hace con los resultados publicados

Cada metanálisis de las revisiones de validación y del conjunto final con dos o más estudios y sin estudios repetidos, tal como estaba en los datos de 2019, se analizó de cuatro maneras: DerSimonian-Laird con el intervalo de tipo Wald, REML con el árbol de decisión, REML con HKSJ en todos los análisis y, fuera del protocolo, REML con el intervalo de tipo Wald. Comunicamos la proporción de resultados significativos que no son significativos con el árbol, y la inversa, por número de estudios y tipo de desenlace. Este análisis es descriptivo y no lleva ninguna hipótesis.

### 2.7 Comparadores

Todos se ajustaron o se fijaron con los casos de desarrollo y se congelaron. Las sumas de verificación de sus predicciones en esos casos se registraron en el commit registrado, y cada script de evaluación los vuelve a ajustar y se detiene si una suma de verificación no se reproduce.

1. *Modelo logístico*, ajustado al desenlace: la distancia del metanálisis de partida al valor crítico en la escala normal y en la escala $t$, qué intervalo usó el metanálisis de partida, su estado, sus interacciones, el logaritmo del crecimiento en participantes y los logaritmos del número de estudios nuevos y existentes.
2. *Bosque aleatorio* [23], ajustado al desenlace con `ranger` [24]: 1.000 árboles, bosque de probabilidad, tamaño mínimo de nodo 20, con 22 variables calculables antes de la extracción de datos (el tamaño, la estimación, la heterogeneidad, las distancias y los estados del metanálisis de partida, y los estudios nuevos solo por su tamaño).
3. *Método publicado*: `p_status_change()` con sus valores por defecto (DerSimonian-Laird, tipo Wald), sin cambios, puntuado frente al nuevo desenlace.
4. *Cercanía al umbral*: menos la distancia del metanálisis de partida al valor crítico de la regla, como referencia mínima.

Los dos modelos ajustados se entrenan con el desenlace; el cálculo no.

### 2.8 Medidas, hipótesis y otros análisis

La discriminación se midió con el AUC, global y por dirección. La calibración se midió con el error por deciles (la diferencia absoluta media entre la probabilidad predicha media y la frecuencia observada en diez grupos de igual tamaño), con la calibración global en cada dirección (media predicha menos observada) y con gráficos por deciles; la pendiente de calibración logística se da solo por completitud. La exactitud global se midió con la puntuación de Brier, y la utilidad con la proporción de todos los cambios de estado captados cuando se actualiza el 10 %, el 20 % o el 30 % de un portafolio. Los intervalos de confianza son intervalos de percentiles de 2.000 remuestreos bootstrap de revisiones completas; las diferencias entre métodos se remuestrearon de forma conjunta.

Las hipótesis registradas, para el análisis principal (REML y el árbol de decisión), fueron:

- **H1.** El AUC supera al del modelo logístico: el intervalo del 95 % de la diferencia queda por encima de cero.
- **H2.** Error por deciles inferior a 0,03 en todos los casos, y calibración global dentro de 3 puntos porcentuales en cada dirección (estimaciones puntuales).
- **H3.** El AUC supera al del método publicado en más de 0,05: el intervalo del 95 % de la diferencia queda por encima de 0,05.
- **H4 (secundaria).** El AUC supera al del bosque aleatorio: el intervalo del 95 % de la diferencia queda por encima de cero.
- **H5 (secundaria).** En la evaluación del análisis de 2019 frente a la versión posterior, con las revisiones de validación y del conjunto final juntas y el desenlace según el modelo, el AUC supera al del modelo logístico (intervalo por encima de cero) y la probabilidad predicha media queda a menos de 3 puntos porcentuales de la frecuencia observada.

H1 a H4 se deciden en el conjunto final. H1 a H3 son las hipótesis principales, cada una evaluada por separado, sin ajuste: se dice que la extensión está respaldada solo si se cumplen las tres.

Se preespecificaron cinco análisis de sensibilidad en el conjunto final: el desenlace con el factor de varianza de HKSJ truncado en uno, que algunos programas aplican y el cálculo no; tipo de desenlace; un estudio nuevo, varios, y varios con tamaños dentro y más allá de un factor de cinco (donde el cálculo es exacto y donde es más aproximado); al menos cinco estudios existentes; y solo ensayos aleatorizados. Otros tres análisis fueron secundarios: REML con el intervalo de tipo Wald, REML con HKSJ en todos los análisis y DerSimonian-Laird con HKSJ en todos los análisis. El cambio de estado del intervalo de predicción fue secundario y descriptivo.

### 2.9 Estudio de simulación y reproducción de RevMan

Un estudio de simulación, planificado con el marco ADEMP [25], usó los diez mecanismos generadores de datos del artículo anterior (Suplemento S4): 3, 6 y 15 estudios existentes, una $I^2$ verdadera de 0, 0,3 y 0,6 y 1 o 3 estudios nuevos, cruzados con los mecanismos, más 6 y 10 estudios nuevos con el mecanismo base: 198 escenarios de 600 réplicas. El estimando fue el cambio de estado con cada análisis; el comparador fue el método publicado puntuado frente al mismo desenlace. El método no se modificó después de esta corrida.

El cálculo también se comparó con una simulación exacta de su propio modelo, que genera cada estudio nuevo y vuelve a correr el análisis, en 400 casos de desarrollo con 4.000 extracciones cada uno. El solucionador REML se comparó con `metafor` [26] en 300 metanálisis actualizados.

Para comprobar que el análisis que seguimos es el que ejecuta RevMan, leímos los paquetes de datos de 147 versiones posteriores de revisiones de desarrollo y de validación, que registran el método de cada análisis y las cifras que calculó RevMan, y recalculamos todos los análisis que usaron REML o HKSJ. De los paquetes de las revisiones de validación solo se usaron los campos que registran el método.

### 2.10 Lo que se había visto antes del registro

El conjunto de desarrollo se usó libremente. En él la extensión tuvo un AUC de 0,893 (0,884 a 0,901), 0,040 por encima del modelo logístico y 0,023 por encima del bosque aleatorio, ambos validados de forma cruzada por revisión, y 0,124 por encima del método publicado; el error por deciles fue 0,014 y la calibración global +0,016 (ganar) y -0,004 (perder). Se habían corrido el estudio de simulación, la comparación con la simulación exacta, la reproducción de RevMan y la descripción del árbol en revisiones de desarrollo. Todos los scripts se habían ensayado en desarrollo, incluidos los dos diseños hacia adelante en el tiempo: en los 600 casos de 173 revisiones de desarrollo emparejadas con una versión posterior, el AUC fue 0,876 (0,837 a 0,912), 0,039 (0,010 a 0,068) por encima del modelo logístico; en los pares posteriores a 2019 de revisiones de desarrollo hubo 101 casos con 8 cambios de estado, y el cálculo predijo más cambios de los que ocurrieron (media predicha menos observada +0,148, 0,037 a 0,250); una revisión explicaba 6,6 de los 22,9 cambios predichos y ninguno de los observados. El cambio de estado del intervalo de predicción se había evaluado en desarrollo (AUC de 0,865 a 0,889, pérdidas infrapredichas en cerca de 4 puntos), y los scripts del seguimiento prospectivo se habían ensayado en revisiones de desarrollo con las versiones publicadas desde noviembre de 2019 como si fueran una ventana (662 casos; AUC 0,858, 0,812 a 0,898).

Del artículo anterior, los casos de los conjuntos de validación y final existían y se habían puntuado con el método publicado, y el desenlace con DerSimonian-Laird y HKSJ en todos los análisis se conocía en ambos, junto con el rendimiento del método publicado frente a él.

Antes del registro también estimamos, solo con revisiones de desarrollo, con qué frecuencia se cumplirían las hipótesis en un conjunto del tamaño del conjunto final: en 1.000 conjuntos de 941 revisiones extraídos con reemplazo, H1, H3 y H4 se cumplieron en todos y H2 en el 99,7 %, o en el 96,7 % cuando se añadió la incertidumbre de los valores de desarrollo; con la calibración de las ganancias desplazada en +0,007, como se había desplazado entre el conjunto de desarrollo y el final para el método publicado, H2 se cumplió en el 92,3 % y el 85,8 %. Por tanto, las hipótesis no se fijaron a ciegas respecto del resultado probable. Lo que el registro fija es que ni el método ni los umbrales podían ajustarse después de abrir los conjuntos sellados.

### 2.11 Software

La extensión está en el paquete de R `revtriage`: `p_status_change()` admite `estimator = "REML"` e `interval = "cochrane"`, `"hksj"` o `"wald"`. Los análisis se corrieron en R 4.6.1 con `ranger` 0.18.0. El código del análisis está en el mismo repositorio. El código se escribió y los análisis se corrieron con la ayuda de una herramienta de IA generativa bajo la dirección del autor (véanse las Declaraciones).

---

## 3. Resultados

### 3.1 Lo que el árbol de decisión hace con los resultados publicados

Las 1.524 revisiones del conjunto final con un metanálisis de dos o más estudios contenían 14.326 de esos metanálisis sin estudios repetidos, 8.684 de ellos con tres o más estudios. (La evaluación de la sección 3.3 usa las 941 de estas revisiones que dan un caso, lo cual exige tres estudios existentes y uno nuevo en cinco años.) De los 3.282 con tres o más estudios que eran significativos con el análisis de RevMan 5, 797 (24,3 %) no eran significativos con el árbol de decisión; el 0,7 % de los no significativos pasó a ser significativo (Tabla 1, Figura 1). En las revisiones de validación las cifras fueron 522 de 2.154 (24,2 %) y 0,7 %, y en las revisiones de desarrollo, vistas antes del registro, 1.218 de 5.159 (23,6 %).

La pérdida fue mayor con tres estudios (37,5 %) y disminuyó a medida que se acumulaban estudios, hasta 2,8 % con veinte o más. Con dos estudios el árbol conserva el intervalo de tipo Wald y nada cambió; si también allí se hubiera usado REML con HKSJ, se habría perdido el 77,3 % de los resultados significativos de dos estudios. El estimador por sí solo importó poco: con REML y el intervalo de tipo Wald se perdió el 3,7 % de los resultados significativos con tres o más estudios. La pérdida fue mayor para los desenlaces continuos y otros (30,8 %) que para los binarios (19,7 %). La estimación REML fue mayor que cero, de modo que el árbol usa HKSJ, en el 56,5 % de los metanálisis con tres o más estudios. En las revisiones de validación y de desarrollo la proporción de resultados significativos perdidos fue del 24,2 % y del 23,6 % (Figura 1, Suplemento S8).

**Tabla 1. Lo que el árbol de decisión hace con la significación de los metanálisis tal como estaban en 2019: revisiones del conjunto final. «Perdidos» es la proporción de los resultados significativos con el análisis de RevMan 5 (DerSimonian-Laird, tipo Wald) que no son significativos con el otro análisis; «ganados» es la proporción de los no significativos que sí lo son.**

| Estudios | Metanálisis | Significativos, análisis de RevMan 5 | Significativos, árbol de decisión | Perdidos con el árbol | Ganados con el árbol | Perdidos con REML y HKSJ en todos los análisis | Perdidos con REML y Wald |
|---|---|---|---|---|---|---|---|
| 2 | 5.642 | 23,5 % | 23,5 % | 0,0 % | 0,0 % | 77,3 % | 0,0 % |
| 3 | 2.700 | 29,3 % | 18,7 % | 37,5 % | 0,5 % | 56,2 % | 4,0 % |
| 4 | 1.710 | 33,5 % | 22,6 % | 33,6 % | 0,6 % | 41,6 % | 4,5 % |
| 5 | 1.057 | 35,1 % | 25,2 % | 29,6 % | 0,7 % | 33,2 % | 5,7 % |
| 6 a 9 | 1.966 | 43,0 % | 36,3 % | 16,8 % | 1,0 % | 18,3 % | 3,4 % |
| 10 a 19 | 982 | 53,1 % | 48,3 % | 9,8 % | 0,9 % | 10,9 % | 2,3 % |
| 20 o más | 269 | 67,3 % | 66,2 % | 2,8 % | 2,3 % | 2,8 % | 1,7 % |
| Todos | 14.326 | 32,2 % | 26,9 % | 17,3 % | 0,4 % | 44,4 % | 2,7 % |
| Tres o más | 8.684 | 37,8 % | 29,1 % | 24,3 % | 0,7 % | 31,2 % | 3,7 % |

![Figura 1](figures/fig1-rule-effect.png)

**Figura 1. Lo que el árbol de decisión hace con los resultados publicados.** Proporción de los metanálisis significativos con el análisis de RevMan 5 que no son significativos con REML y el árbol de decisión, por número de estudios, en las revisiones de cada conjunto. La línea discontinua es la proporción perdida cuando se usa REML con el intervalo HKSJ en todos los metanálisis, en todas las revisiones.

### 3.2 Los tres conjuntos

Los tres conjuntos fueron similares (Tabla 2). En el conjunto final, el 26,7 % de los casos eran significativos en el metanálisis de partida con el árbol de decisión, frente al 36,4 % con el análisis de RevMan 5, y el 14,6 % cambió de estado, frente al 12,8 %. El desenlace fue el mismo con ambos análisis en el 87,7 % de los casos.

**Tabla 2. Los casos de los tres conjuntos.**

| | Desarrollo | Validación | Final |
|---|---|---|---|
| Revisiones | 1.525 | 648 | 941 |
| Metanálisis (casos) | 8.251 | 3.166 | 5.181 |
| Desenlace binario | 68,2 % | 67,6 % | 66,2 % |
| Estudios existentes, mediana (RIC) | 4 (3 a 5) | 4 (3 a 6) | 4 (3 a 5) |
| Estudios nuevos, mediana (RIC) | 1 (1 a 3) | 1 (1 a 3) | 1 (1 a 3) |
| Estimación REML mayor que cero en el metanálisis de partida | 53,3 % | 53,6 % | 53,8 % |
| Significativos en el metanálisis de partida, análisis de RevMan 5 | 35,5 % | 36,4 % | 36,4 % |
| Significativos en el metanálisis de partida, árbol de decisión | 26,4 % | 28,5 % | 26,7 % |
| Cambios de estado, análisis de RevMan 5 | 13,0 % | 13,1 % | 12,8 % |
| Cambios de estado, árbol de decisión | 14,3 % (1.177) | 13,5 % (426) | 14,6 % (756) |
| Ganaron significación, de los no significativos | 14,6 % | 14,5 % | 15,0 % |
| Perdieron significación, de los significativos | 13,4 % | 10,9 % | 13,6 % |
| Mismo desenlace con ambos análisis | 87,8 % | 88,2 % | 87,7 % |

### 3.3 Análisis principal en el conjunto final

No se excluyó ningún caso: se calcularon un desenlace y una probabilidad para los 5.181. El AUC de la extensión fue 0,902 (IC del 95 % 0,893 a 0,911), frente a 0,852 del modelo logístico, 0,884 del bosque aleatorio y 0,758 del método publicado (Tabla 3). Se cumplieron las cuatro hipótesis que se deciden en este conjunto:

- **H1.** La diferencia con el modelo logístico fue 0,050 (0,040 a 0,060).
- **H2.** El error por deciles fue 0,014, y la calibración global fue +0,017 para las ganancias de significación y -0,009 para las pérdidas.
- **H3.** La diferencia con el método publicado fue 0,144 (0,130 a 0,159).
- **H4.** La diferencia con el bosque aleatorio fue 0,019 (0,012 a 0,025).

En conjunto el cálculo predijo que el 15,6 % cambiaría, frente al 14,6 % observado. Las ganancias de significación se sobrepredijeron: 16,7 % predicho frente a 15,0 % observado, un exceso de 1,7 puntos cuyo intervalo excluye el cero (0,8 a 2,6). El exceso estuvo en los deciles superiores (Figura 2A). Las pérdidas se predijeron en 12,7 % frente a 13,6 % observado (-0,9 puntos; -2,7 a 0,7); en los dos deciles más altos el cálculo las infrapredijo (Figura 2B, Suplemento S6). Las pendientes de calibración fueron 0,96 y 1,21. El error por deciles del modelo logístico fue 0,013 y el del bosque 0,018; las puntuaciones de Brier fueron 0,083 para el cálculo, 0,094 para el modelo logístico y 0,088 para el bosque. Las curvas ROC están en la Figura 3.

El conjunto de validación replicó la discriminación con menos precisión: AUC 0,882 (0,866 a 0,897), con diferencias de 0,044 (0,030 a 0,057) con el modelo logístico, 0,015 (0,005 a 0,025) con el bosque y 0,124 (0,105 a 0,146) con el método publicado. La calibración global fue +0,015 para las ganancias y +0,017 para las pérdidas, dentro de la tolerancia. No replicó el patrón de calibración entre las pérdidas. En los dos deciles más altos de los metanálisis de partida significativos, donde el conjunto final mostró infrapredicción (29,2 % predicho frente a 36,2 % observado, y 41,5 % frente a 51,8 %), el conjunto de validación mostró sobrepredicción (29,5 % frente a 20,0 %, y 42,4 % frente a 31,9 %); sus pendientes de calibración fueron 0,81 y 0,74. Su error por deciles, 0,019, estuvo por encima del del modelo logístico (0,012) y del bosque (0,015), y la discriminación entre los metanálisis de partida significativos fue menor (0,788, frente a 0,855 en el conjunto final). Estos deciles contienen cerca de 90 casos cada uno en el conjunto de validación y 138 en el conjunto final. Los dos conjuntos coinciden en que las pérdidas se predicen dentro de la tolerancia en promedio y discrepan en la dirección del error donde la probabilidad es más alta.

**Tabla 3. Análisis principal: REML y el árbol de decisión. Las diferencias son las del AUC de la extensión con cada comparador.**

| | Conjunto final (IC del 95 %) | Conjunto de validación (IC del 95 %) |
|---|---|---|
| Casos / revisiones / cambios de estado | 5.181 / 941 / 756 | 3.166 / 648 / 426 |
| AUC, cálculo extendido | 0,902 (0,893 a 0,911) | 0,882 (0,866 a 0,897) |
| AUC, ganar significación | 0,917 (0,907 a 0,926) | 0,903 (0,888 a 0,917) |
| AUC, perder significación | 0,855 (0,828 a 0,880) | 0,788 (0,741 a 0,835) |
| AUC, modelo logístico | 0,852 (0,839 a 0,865) | 0,838 (0,818 a 0,857) |
| AUC, bosque aleatorio | 0,884 (0,873 a 0,894) | 0,867 (0,849 a 0,883) |
| AUC, método publicado | 0,758 (0,743 a 0,773) | 0,757 (0,735 a 0,779) |
| AUC, cercanía al umbral | 0,749 (0,729 a 0,769) | 0,736 (0,708 a 0,765) |
| H1. Diferencia con el modelo logístico | 0,050 (0,040 a 0,060) | 0,044 (0,030 a 0,057) |
| H3. Diferencia con el método publicado | 0,144 (0,130 a 0,159) | 0,124 (0,105 a 0,146) |
| H4. Diferencia con el bosque aleatorio | 0,019 (0,012 a 0,025) | 0,015 (0,005 a 0,025) |
| Puntuación de Brier: cálculo / logístico / bosque | 0,083 / 0,094 / 0,088 | 0,085 / 0,091 / 0,087 |
| H2. Error por deciles | 0,014 | 0,019 |
| H2. Predicho menos observado, ganar | +0,017 (+0,008 a +0,026) | +0,015 (+0,002 a +0,027) |
| H2. Predicho menos observado, perder | -0,009 (-0,027 a +0,007) | +0,017 (-0,006 a +0,038) |
| Media predicha / observada | 15,6 % / 14,6 % | 15,0 % / 13,5 % |

![Figura 2](figures/fig2-calibration-final.png)

**Figura 2. Calibración en el conjunto final, por dirección.** Probabilidad predicha media y frecuencia observada de un cambio de estado por décimas de los casos, con intervalos binomiales del 95 %. A: metanálisis de partida no significativos con el árbol de decisión (ganancias). B: metanálisis de partida significativos (pérdidas).

![Figura 3](figures/fig3-roc-final.png)

**Figura 3. Discriminación en el conjunto final.** Curvas ROC del cálculo extendido y de los cuatro comparadores para un cambio de estado con REML y el árbol de decisión.

### 3.4 Utilidad

Actualizar el 20 % de los metanálisis con mayor probabilidad captó el 70,1 % de todos los cambios de estado en el conjunto final, frente al 62,4 % con el modelo logístico, el 66,1 % con el bosque aleatorio y el 39,9 % con el método publicado (Tabla 4, Figura 4). Cuando se actualizó hasta el 30 % del portafolio, el método publicado ordenó peor que la distancia del metanálisis de partida al valor crítico.

**Tabla 4. Proporción de todos los cambios de estado captados cuando solo se actualiza una parte del portafolio: conjunto final.**

| Orden según | 10 % superior | 20 % superior | 30 % superior |
|---|---|---|---|
| Cálculo extendido | 42,6 % | 70,1 % | 85,1 % |
| Modelo logístico | 38,1 % | 62,4 % | 77,6 % |
| Bosque aleatorio | 41,7 % | 66,1 % | 82,1 % |
| Método publicado | 20,2 % | 39,9 % | 57,1 % |
| Cercanía al umbral | 29,9 % | 48,5 % | 62,0 % |
| Al azar | 10,0 % | 20,0 % | 30,0 % |
| Mejor posible | 68,5 % | 100,0 % | 100,0 % |

![Figura 4](figures/fig4-usefulness-final.png)

**Figura 4. Utilidad en el conjunto final.** Proporción de todos los cambios de estado captados frente a la proporción de metanálisis actualizados, cuando se actualizan en orden decreciente de cada puntuación.

### 3.5 Análisis de sensibilidad

El AUC de la extensión estuvo por encima del de los dos modelos ajustados en todos los subgrupos preespecificados del conjunto final (Tabla 5). Fue más alto con un estudio nuevo (0,923), donde el cálculo es exacto, y más bajo con varios estudios nuevos cuyos tamaños diferían en más de un factor de cinco (0,845), donde es más aproximado; en este conjunto el modelo logístico y el bosque cayeron tanto como él allí, así que la cifra más baja refleja casos más difíciles además de la aproximación. La calibración global se mantuvo dentro de 3 puntos en todos los subgrupos menos uno: entre los metanálisis de ensayos aleatorizados solamente, las pérdidas de significación se infrapredijeron en 4,0 puntos. Truncar el factor de varianza de HKSJ en uno cambió el desenlace en el 1,3 % de los casos y bajó el AUC a 0,897. En el conjunto de validación (Suplemento S5) el bosque fue mejor en un subgrupo, varios estudios nuevos con tamaños más allá de un factor de cinco (0,839 frente a 0,828), y la calibración global quedó fuera de 3 puntos en tres celdas: las pérdidas con un estudio nuevo (+0,031), y las ganancias (+0,033) y las pérdidas (-0,042) con varios estudios nuevos más allá de un factor de cinco.

**Tabla 5. Análisis de sensibilidad preespecificados, conjunto final, análisis principal.**

| Análisis | Casos | Cambios | AUC, cálculo | AUC, logístico | AUC, bosque | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|---|
| Desenlaces binarios | 3.432 | 457 | 0,897 | 0,850 | 0,879 | +0,014 / -0,007 |
| Otros desenlaces | 1.749 | 299 | 0,909 | 0,853 | 0,891 | +0,024 / -0,013 |
| Un estudio nuevo | 2.685 | 308 | 0,923 | 0,867 | 0,901 | +0,015 / -0,017 |
| Varios estudios nuevos | 2.496 | 448 | 0,878 | 0,835 | 0,863 | +0,020 / -0,003 |
| Varios, tamaños dentro de un factor de 5 | 1.673 | 271 | 0,893 | 0,855 | 0,879 | +0,022 / -0,009 |
| Varios, tamaños más allá de un factor de 5 | 823 | 177 | 0,845 | 0,799 | 0,830 | +0,014 / +0,009 |
| Cinco o más estudios existentes | 1.922 | 251 | 0,920 | 0,852 | 0,899 | +0,000 / +0,004 |
| Solo ensayos aleatorizados | 1.394 | 229 | 0,909 | 0,867 | 0,905 | +0,014 / -0,040 |
| Factor de varianza de HKSJ truncado en uno en el desenlace | 5.181 | 750 | 0,897 | | | +0,022 / -0,018 |

### 3.6 Otros análisis y el intervalo de predicción

La extensión discriminó mejor que el modelo logístico y el bosque en cada uno de los tres análisis secundarios (Tabla 6). Con HKSJ en todos los análisis, tanto con REML como con DerSimonian-Laird, el AUC fue 0,909 y 0,907 y el del método publicado cayó a 0,738 y 0,736. Con REML y el intervalo de tipo Wald el desenlace se parece al del método publicado, que alcanzó 0,859; la extensión estuvo 0,020 (0,013 a 0,027) por encima de él. El intervalo, no el estimador, es lo que el método publicado no puede seguir.

Para un cambio en si el intervalo de predicción excluye el valor nulo, el AUC fue de 0,878 a 0,894 en el conjunto final. Las pérdidas se infrapredijeron entre 2,6 y 5,0 puntos, lo cual en dos de las tres variantes queda fuera del umbral usado para el intervalo de confianza; comunicamos este evento como descriptivo y no recomendamos el cálculo para él.

**Tabla 6. Los cuatro análisis en el conjunto final. El método publicado es DerSimonian-Laird con el intervalo de tipo Wald, puntuado frente a cada desenlace. El desenlace de la última fila se conocía para este conjunto antes del registro (sección 2.10).**

| Análisis | Significativos en el metanálisis de partida | Cambios de estado | AUC, cálculo (IC del 95 %) | Diferencia con el logístico | Diferencia con el bosque | Diferencia con el método publicado | Error por deciles | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|---|---|---|
| REML, árbol de decisión (principal) | 26,7 % | 756 (14,6 %) | 0,902 (0,893 a 0,911) | 0,050 (0,040 a 0,060) | 0,019 (0,012 a 0,025) | 0,144 (0,130 a 0,159) | 0,014 | +0,017 / -0,009 |
| REML, tipo Wald | 35,7 % | 675 (13,0 %) | 0,879 (0,868 a 0,890) | 0,029 (0,019 a 0,038) | 0,022 (0,014 a 0,030) | 0,020 (0,013 a 0,027) | 0,017 | +0,026 / -0,003 |
| REML, HKSJ en todos los análisis | 25,3 % | 794 (15,3 %) | 0,909 (0,900 a 0,917) | 0,041 (0,031 a 0,050) | 0,019 (0,013 a 0,024) | 0,171 (0,156 a 0,187) | 0,015 | +0,016 / +0,006 |
| DerSimonian-Laird, HKSJ en todos los análisis | 25,1 % | 793 (15,3 %) | 0,907 (0,898 a 0,915) | 0,035 (0,026 a 0,044) | 0,017 (0,012 a 0,023) | 0,171 (0,156 a 0,187) | 0,015 | +0,017 / +0,005 |

### 3.7 Versiones publicadas después de 2019

*El análisis de 2019 frente a la versión posterior.* En los 577 casos de 162 revisiones de validación y del conjunto final, con el desenlace según el modelo, hubo 90 cambios de estado. El AUC de la extensión fue 0,893 (0,863 a 0,922), 0,064 (0,032 a 0,096) por encima del modelo logístico, y predijo 15,4 % frente a 15,6 % observado (-0,002; -0,027 a +0,023): se cumplió H5 (Tabla 7, Figura 5). El bosque estuvo a la par (diferencia 0,009; -0,007 a 0,026), y la ventaja sobre el método publicado fue menor que en el diseño retrospectivo (0,053; 0,021 a 0,091). Cada conjunto por separado dio una discriminación similar con intervalos más anchos; la probabilidad predicha media estuvo 2,9 puntos por debajo de la frecuencia observada en las revisiones de validación y 1,6 puntos por encima en las revisiones del conjunto final. En las revisiones de validación las pérdidas de significación se infrapredijeron en 5,5 puntos (-11,1 a -0,4).

Frente al desenlace según lo publicado, que incluye las correcciones que los autores hicieron a estudios ya incluidos en la revisión, hubo 105 cambios: los dos desenlaces difirieron en 21 de los 577 casos, 18 de ellos cambios que ocurrieron solo según lo publicado. El AUC fue 0,859 (0,819 a 0,895) y el cálculo infrapredijo en 2,8 puntos (-5,7 a -0,2). El cálculo predice el efecto de añadir estudios, no de corregirlos.

Los tres análisis secundarios están en el Suplemento S7. Con los dos conjuntos juntos y el desenlace según el modelo, la extensión estuvo por encima del modelo logístico en cada uno (diferencias de 0,035 a 0,047, con intervalos por encima de cero) y a la par del bosque con HKSJ en todos los análisis. En las revisiones del conjunto final por separado, con HKSJ en todos los análisis, estuvo a la par de ambos modelos ajustados: la diferencia con el modelo logístico fue 0,005 (-0,026 a 0,040) con REML y 0,018 (-0,011 a 0,056) con DerSimonian-Laird.

**Tabla 7. El análisis de 2019 frente a la versión posterior: análisis principal. H5 se decide con los dos conjuntos juntos, desenlace según el modelo.**

| | Revisiones de validación y del conjunto final | Revisiones de validación | Revisiones del conjunto final |
|---|---|---|---|
| Revisiones | 162 | 72 | 90 |
| *Desenlace según el modelo* | | | |
| Casos / cambios de estado | 577 / 90 | 234 / 39 | 343 / 51 |
| AUC, cálculo extendido (IC del 95 %) | 0,893 (0,863 a 0,922) | 0,898 (0,855 a 0,936) | 0,896 (0,852 a 0,932) |
| AUC, logístico / bosque / publicado | 0,829 / 0,883 / 0,839 | 0,830 / 0,883 / 0,843 | 0,829 / 0,885 / 0,841 |
| Diferencia con el modelo logístico | 0,064 (0,032 a 0,096) | 0,068 (0,026 a 0,113) | 0,066 (0,022 a 0,116) |
| Diferencia con el bosque aleatorio | 0,009 (-0,007 a 0,026) | 0,014 (-0,009 a 0,040) | 0,011 (-0,012 a 0,035) |
| Diferencia con el método publicado | 0,053 (0,021 a 0,091) | 0,055 (0,005 a 0,108) | 0,055 (0,009 a 0,110) |
| Predicho menos observado (IC del 95 %) | -0,002 (-0,027 a +0,023) | -0,029 (-0,064 a +0,008) | +0,016 (-0,021 a +0,049) |
| Ganancias de significación | +0,002 (-0,034 a +0,039) | -0,012 (-0,056 a +0,037) | +0,012 (-0,043 a +0,063) |
| Pérdidas de significación | -0,010 (-0,041 a +0,022) | -0,055 (-0,111 a -0,004) | +0,023 (-0,015 a +0,060) |
| *Desenlace según lo publicado* | | | |
| Casos / cambios de estado | 577 / 105 | 234 / 45 | 343 / 60 |
| AUC, cálculo extendido (IC del 95 %) | 0,859 (0,819 a 0,895) | 0,886 (0,837 a 0,929) | 0,845 (0,784 a 0,896) |
| AUC, logístico / bosque / publicado | 0,797 / 0,848 / 0,801 | 0,830 / 0,863 / 0,811 | 0,770 / 0,837 / 0,798 |
| Diferencia con el modelo logístico | 0,063 (0,029 a 0,100) | 0,055 (0,014 a 0,098) | 0,074 (0,025 a 0,131) |
| Diferencia con el bosque aleatorio | 0,011 (-0,005 a 0,029) | 0,023 (0,001 a 0,047) | 0,008 (-0,015 a 0,032) |
| Diferencia con el método publicado | 0,058 (0,028 a 0,094) | 0,075 (0,026 a 0,131) | 0,047 (0,009 a 0,094) |
| Predicho menos observado (IC del 95 %) | -0,028 (-0,057 a -0,002) | -0,055 (-0,089 a -0,018) | -0,011 (-0,052 a +0,025) |
| Ganancias de significación | -0,020 (-0,060 a +0,019) | -0,047 (-0,091 a -0,001) | -0,002 (-0,063 a +0,049) |
| Pérdidas de significación | -0,043 (-0,081 a -0,004) | -0,065 (-0,130 a -0,006) | -0,027 (-0,081 a +0,025) |

![Figura 5](figures/fig5-out-of-time.png)

**Figura 5. El análisis de 2019 frente a la versión posterior, revisiones de validación y del conjunto final juntas.** Probabilidad predicha media y frecuencia observada de un cambio de estado con REML y el árbol de decisión por quintos de los casos, con intervalos binomiales del 95 %. A: desenlace según el modelo (los estudios de 2019 más los nuevos). B: desenlace según lo publicado (todo el análisis posterior).

*Pares de versiones publicadas ambas después de 2019.* De los 91 pares, de 77 revisiones, 29 dieron casos; en 19 no se obtuvo un archivo o no se reconoció su versión, en 19 no se emparejó ningún análisis, en 19 ningún análisis emparejado tenía un estudio nuevo utilizable, y en 5 una versión no tenía ningún metanálisis de intervenciones. Los 29 pares, de 26 revisiones, dieron 145 casos con 25 cambios de estado. El AUC de la extensión fue 0,883 (0,749 a 0,967), frente a 0,910 del modelo logístico (diferencia -0,027; -0,116 a 0,052), 0,864 del bosque (0,019; -0,037 a 0,074) y 0,870 del método publicado (0,013; -0,073 a 0,083). Predijo 14,4 % frente a 17,2 % observado (-0,029; -0,085 a +0,018). Con el desenlace según lo publicado hubo 29 cambios, un AUC de 0,854 (0,732 a 0,946), una diferencia con el modelo logístico de -0,041 (-0,118 a 0,034) y una infrapredicción de 5,6 puntos (-15,6 a +1,7). La puntuación de Brier del cálculo (0,100) no fue mejor que la del modelo logístico (0,098). Los tres análisis secundarios dieron el mismo panorama (Suplemento S7). Esta muestra no puede separar los métodos, y en ella la extensión no rindió mejor que el modelo logístico.

### 3.8 Simulación y el cálculo frente a su propio modelo

Frente a una simulación exacta de su propio modelo en 400 casos de desarrollo, la diferencia absoluta media de la probabilidad con el árbol de decisión fue de 0,002 a 0,003 con un estudio nuevo y de 0,005 a 0,006 con varios, y la correlación fue 0,999. Con varios estudios nuevos creció con la razón entre el mayor y el menor: 0,004 hasta una razón de 5, 0,007 de 5 a 15, y 0,015 por encima de 15, con una mayor diferencia individual de 0,078 (Suplemento S2). El solucionador REML coincidió con `metafor` en 300 metanálisis actualizados con una diferencia de hasta el 0,2 % de la mediana de la varianza intraestudio, con el mismo estado en todos.

En el estudio de simulación la extensión se mantuvo dentro de 3 puntos porcentuales en 181 de 198 escenarios, y el método publicado, puntuado frente al mismo desenlace, en 147 (Tabla 8, Figura 6). La extensión tuvo el AUC más alto en 196 escenarios y la mejor puntuación de Brier en 197. Los mayores errores estuvieron donde el efecto verdadero era exactamente nulo y el metanálisis existente era pequeño (sobrepredicción de hasta 7,8 puntos con tres estudios existentes y tres nuevos) y donde los estudios nuevos eran cuatro veces más grandes que los existentes (infrapredicción de hasta 6,0 puntos). Con 6 o 10 estudios nuevos con el mecanismo base el AUC bajó a 0,879 y 0,869, y 3 de los 18 escenarios quedaron fuera de 3 puntos. Con REML y el intervalo de tipo Wald la sobrepredicción con un efecto exactamente nulo fue mayor, de hasta 13,1 puntos (Suplemento S4). Con 600 réplicas el error estándar de Monte Carlo de una frecuencia observada llegó hasta 0,020 y un decil contiene 60 réplicas, así que los errores por deciles de la Tabla 8 están inflados por el ruido de Monte Carlo y un escenario apenas fuera de 3 puntos puede estar dentro de ellos.

**Tabla 8. Estudio de simulación: 198 escenarios de 600 réplicas, cambio de estado con REML y el árbol de decisión.**

| Mecanismo generador de datos | Escenarios | Media de predicho menos observado | Peor escenario | Dentro de 3 puntos | Error por deciles | AUC, extensión | AUC, método publicado | Método publicado: media de predicho menos observado | Método publicado: peor escenario |
|---|---|---|---|---|---|---|---|---|---|
| El modelo se cumple (1 a 10 estudios nuevos) | 36 | +0,005 | -0,038 | 92 % | 0,035 | 0,896 | 0,797 | -0,018 | -0,107 |
| Efectos de estudio de colas pesadas | 18 | +0,003 | +0,023 | 100 % | 0,023 | 0,921 | 0,832 | -0,010 | -0,081 |
| El efecto deriva hacia el valor nulo | 18 | +0,010 | +0,035 | 89 % | 0,029 | 0,892 | 0,794 | -0,005 | -0,055 |
| Los estudios nuevos invierten el efecto | 18 | -0,009 | -0,041 | 83 % | 0,029 | 0,881 | 0,783 | -0,023 | -0,084 |
| Efectos fuertes | 18 | +0,005 | +0,027 | 100 % | 0,025 | 0,958 | 0,886 | -0,026 | -0,119 |
| Efecto exactamente nulo | 18 | +0,020 | +0,078 | 67 % | 0,027 | 0,917 | 0,859 | +0,041 | +0,139 |
| Varianzas intraestudio ruidosas | 18 | +0,001 | +0,026 | 100 % | 0,025 | 0,895 | 0,806 | -0,009 | -0,082 |
| Estudios nuevos cuatro veces más grandes | 18 | -0,005 | -0,060 | 89 % | 0,032 | 0,894 | 0,793 | -0,016 | -0,075 |
| Metanálisis de partida seleccionados | 18 | +0,008 | +0,032 | 94 % | 0,024 | 0,921 | 0,807 | -0,020 | -0,119 |
| Eventos raros | 18 | +0,005 | +0,026 | 100 % | 0,022 | 0,915 | 0,860 | +0,003 | +0,031 |

![Figura 6](figures/fig6-simulation.png)

**Figura 6. Estudio de simulación.** Media de la frecuencia predicha menos la observada de un cambio de estado con REML y el árbol de decisión en cada escenario, por mecanismo generador de datos, para el cálculo extendido y para el método publicado. Las líneas discontinuas marcan 3 puntos porcentuales.

### 3.9 Reproducción de RevMan

De los 147 paquetes de datos leídos, 78 registraban el método de cada análisis, y 7 de ellos, todos de revisiones de desarrollo, usaron REML o HKSJ en algún análisis. Recalculamos sus 98 análisis, de 6 revisiones. En los 98 la estimación combinada coincidió con la de RevMan dentro del 1 % de la semiamplitud del intervalo, y la varianza entre estudios dentro de 0,0001. En los 63 análisis que usaron HKSJ (62 con DerSimonian-Laird y uno con REML) la semiamplitud del intervalo coincidió dentro del 1 % con la fórmula de HKSJ de la sección 2.1 y en ninguno con la fórmula de tipo Wald. En 21 de ellos el factor de varianza era menor que uno, donde el truncamiento ensancharía el intervalo: los 21 coincidieron con el factor sin truncar y 5 con el truncado. En los 35 análisis con REML y el intervalo de tipo Wald la semiamplitud coincidió con la fórmula de tipo Wald en todos. Cuatro de los análisis comunicaron un intervalo de predicción, y los cuatro coincidieron con el multiplicador $t$ con $K - 1$ grados de libertad sobre el error estándar de HKSJ.

Lo que esta comprobación respalda es la fórmula de HKSJ y la ausencia de truncamiento. Dice poco sobre REML: los 36 análisis que lo usaron tenían una mediana de dos estudios, y el solucionador se comprobó en cambio frente a `metafor` (sección 3.8). El único análisis que combinó REML con HKSJ tenía dos estudios y una estimación nula de la varianza entre estudios, un caso en el que el árbol de decisión recomienda el intervalo de tipo Wald: el árbol es una recomendación que los autores pueden no seguir. No pudimos comprobar en análisis publicados cómo decide RevMan que una estimación es mayor que cero cuando insta a usar HKSJ; el cálculo usa una desigualdad estricta.

---

## 4. Discusión

### 4.1 Hallazgos principales

Un cálculo construido para el análisis de DerSimonian-Laird se extendió al análisis que Cochrane recomienda ahora cambiando solamente el análisis que sigue. Nada en él se ajustó al nuevo desenlace. En revisiones selladas respecto de su diseño, discriminó mejor que un modelo logístico y un bosque aleatorio ajustados a ese desenlace, y mucho mejor que el cálculo que extiende, y sus probabilidades quedaron dentro de la tolerancia registrada. Se cumplieron las cinco hipótesis registradas. El conjunto de validación replicó la discriminación, aunque no el patrón de calibración entre las pérdidas de significación.

El resultado descriptivo se sostiene por sí solo. Entre los metanálisis Cochrane con tres o más estudios, cerca del 24 % de los resultados que son significativos con el análisis de RevMan 5 no son significativos con el árbol de decisión, y la cifra fue la misma en tres conjuntos de revisiones disjuntos. Un grupo que pase al análisis recomendado verá cambiar una parte de sus resultados significativos sin ninguna evidencia nueva, sobre todo en metanálisis de tres a cinco estudios.

### 4.2 Relación con trabajos anteriores

IntHout y colaboradores hallaron que el 25,1 % de 315 metanálisis Cochrane significativos con tres o más estudios no era significativo con HKSJ aplicado a la estimación de DerSimonian-Laird [13], y Siemens y colaboradores el 29,8 % de 114 en cáncer avanzado [15]. Nuestra cifra para HKSJ en todos los metanálisis con tres o más estudios, con la estimación REML, es más alta (31,2 % de 3.282 en las revisiones del conjunto final), y el árbol de decisión, al conservar el intervalo de tipo Wald cuando la estimación de la heterogeneidad es cero, la lleva a 24,3 %. La contribución aquí es la escala, la regla tal como la enuncia Cochrane y el desglose por número de estudios.

En cuanto a la predicción, el artículo anterior había mostrado que las probabilidades publicadas fallan frente al desenlace de HKSJ [4]. Este artículo cierra esa limitación para el intervalo de confianza. No la cierra para el intervalo de predicción, para el cual las pérdidas de significación se infrapredijeron.

### 4.3 ¿Un cálculo o un modelo ajustado?

El bosque aleatorio quedó a 0,019 del cálculo en el conjunto final y estuvo a la par con él en las versiones publicadas después de 2019. Un lector puede preguntar por qué no usar el bosque. Tres razones favorecen el cálculo. No se ajusta a ningún desenlace, de modo que no necesita un conjunto de entrenamiento de metanálisis actualizados y analizados de la nueva manera, que pocos grupos tienen: solo 7 de los 78 paquetes de datos que registraban su método habían usado REML o HKSJ. Es el mismo cálculo con cada análisis, escogido mediante dos argumentos, mientras que un modelo ajustado debe reajustarse para cada uno. Y su error se entiende: es exacto con un estudio nuevo, y con varios su aproximación está medida y sus ingredientes están acotados. En contra, el bosque es un competidor justo donde existe un conjunto grande de actualizaciones pasadas, y los resultados posteriores a 2019 no muestran al cálculo por delante de él.

### 4.4 Lo que la probabilidad no es

Es la probabilidad de un evento estadístico con un análisis declarado. No es la probabilidad de que cambien las conclusiones de una revisión: una comprobación exploratoria en revisiones de desarrollo no encontró ningún vínculo utilizable entre la probabilidad y los cambios de conclusiones registrados, y no afirmamos nada sobre ellos. Predice el efecto de añadir estudios, no de las correcciones que los autores hacen a estudios ya incluidos, que es la razón por la que infrapredijo el desenlace según lo publicado.

### 4.5 Limitaciones

*Los conjuntos sellados no estaban intactos.* Se habían abierto para el artículo anterior con otro desenlace, y para el desenlace de HKSJ con DerSimonian-Laird se conocía en ellos el rendimiento del método publicado. No se había calculado en ellos ningún desenlace con REML ni con el árbol de decisión ni ninguna probabilidad de la extensión, y las hipótesis, los umbrales y el código se registraron antes de hacerlo. Las hipótesis tampoco se fijaron sin conocer los resultados de desarrollo, de modo que era probable que se cumplieran; su valor es que nada podía ajustarse después.

*Pocas revisiones usan todavía el análisis.* El intervalo por defecto en RevMan sigue siendo el de tipo Wald, y los nuevos métodos no eran obligatorios cuando se leyeron los paquetes de datos. El desenlace es el análisis recomendado aplicado por nosotros a cada metanálisis, no el análisis que cada revisión eligió. Los análisis publicados que pudimos recalcular confirman la fórmula de HKSJ; son demasiado pocos y demasiado pequeños para confirmar nuestras estimaciones REML o el punto en que RevMan considera que una estimación es mayor que cero.

*La calibración no es perfecta.* Las ganancias de significación se sobrepredijeron en 1,7 puntos en el conjunto final y en 1,5 en el de validación, con intervalos que excluyen el cero. En los deciles superiores de los metanálisis de partida significativos las pérdidas se infrapredijeron en el conjunto final y se sobrepredijeron en el de validación, de modo que la calibración donde la probabilidad de una pérdida es más alta no está establecida. En el conjunto de validación el error por deciles estuvo por encima del de los dos modelos ajustados. Entre los ensayos aleatorizados solamente, las pérdidas se infrapredijeron en 4,0 puntos en el conjunto final.

*Después de 2019 la evidencia es más escasa.* La evaluación frente a versiones posteriores tiene 90 cambios de estado; en ella el bosque estuvo a la par del cálculo, y también el modelo logístico en las revisiones del conjunto final cuando se usa HKSJ en todos los análisis. Los pares de versiones publicadas ambas después de 2019 dieron 25 cambios de estado, con intervalos demasiado anchos para separar los métodos, y allí el modelo logístico estuvo numéricamente por delante. En el ensayo en revisiones de desarrollo el cálculo sobrepredijo en ese diseño; en los pares sellados no lo hizo.

*La aproximación con estudios nuevos desiguales.* El error de la probabilidad está medido, no acotado. Es pequeño en promedio pero llegó a 0,078 en uno de 400 casos, y la discriminación fue menor donde los estudios nuevos diferían más en tamaño.

*Simulación.* El cálculo sobrepredice cuando el efecto verdadero es exactamente nulo y el metanálisis es pequeño, y con seis o diez estudios nuevos 3 de 18 escenarios quedaron fuera de 3 puntos.

*Alcance.* Revisiones Cochrane de intervenciones, con cortes retrospectivos. Se examinaron tres colecciones abiertas de metanálisis ajenas a Cochrane para una validación externa y ninguna pudo usarse: una no tiene tamaños de estudio, una contiene 16 metanálisis y una publica resultados por metanálisis, no por estudio.

*Un solo autor.* El método, los comparadores y la evaluación son del mismo autor. Los comparadores se especificaron en el protocolo registrado y se congelaron con sumas de verificación, y el código es público.

### 4.6 Uso

Un grupo que analice sus revisiones con REML y el árbol de decisión puede llamar a `p_status_change(yi, sei, ni, n_new, outcome, estimator = "REML", interval = "cochrane")` con los estudios existentes y los tamaños de los nuevos. La probabilidad ordena los metanálisis para su actualización; debe leerse teniendo presente la dirección, ya que un metanálisis pequeño que es significativo con el análisis anterior puede ser ya no significativo con el nuevo antes de añadir ningún estudio. El seguimiento registrado comunicará cómo rinde el mismo código en las versiones publicadas en los dos años posteriores al registro.

---

## 5. Conclusión

La probabilidad de que estudios nuevos cambien la significación estadística de un metanálisis puede calcularse para el análisis que Cochrane recomienda ahora, sin reajustar nada, siguiendo ese análisis dentro del cálculo. Con un protocolo registrado, superó a los modelos ajustados al desenlace en el conjunto final sellado y quedó a la par del bosque aleatorio frente a las versiones publicadas después de 2019. Estuvo calibrada dentro de la tolerancia registrada, con una pequeña sobrepredicción de las ganancias de significación; la calibración de las pérdidas en las probabilidades más altas difirió entre los dos conjuntos sellados. Sigue siendo una predicción de un evento estadístico.

---

## Declaraciones

**Registro.** Open Science Framework, <https://osf.io/uprbg>, registrado el 1 de diciembre de 2026 a las 13:35 hora local (UTC-5; 18:35 UTC), antes de abrir los conjuntos de validación y final para este estudio. El registro está bajo embargo y se hará público con el preprint.

**Análisis fuera del protocolo.** Resultados descriptivos que el protocolo no enumera: la proporción de resultados significativos perdidos con REML y el intervalo de tipo Wald y la proporción de estimaciones REML mayores que cero (sección 3.1 y Tabla 2); los cambios de estado con el análisis de RevMan 5 y la proporción de casos con el mismo desenlace en ambos análisis (Tabla 2); la concordancia entre los dos desenlaces de la sección 3.7; los análisis de sensibilidad repetidos en el conjunto de validación (Suplemento S5); y el desglose por razón de tamaños de la comparación con la simulación exacta (Suplemento S2), hecho antes del registro.

**Desviaciones del protocolo.** El protocolo establece que los conjuntos sellados se abren desde el commit registrado. Se abrieron desde un commit dos commits posterior; los commits intermedios solo cambian el archivo del protocolo (la versión congelada) y un documento sobre el seguimiento, y ningún script difiere entre los dos. El registro de un paso, el que reconstruyó los casos de la sección 2.5 para las revisiones del conjunto final después de abrir los conjuntos, no guarda su commit; ese script es el mismo en el commit registrado y en el código público. Para las versiones publicadas después de 2019 el protocolo pide todas las medidas de su sección 8; los scripts registrados imprimen lo predicho frente a lo observado por quintos en lugar de las tablas de deciles por dirección, y no calculan la proporción de cambios de estado captada, así que esas dos no se comunican para esas versiones.

**Seguimiento prospectivo.** El registro se compromete a evaluar el mismo código en las versiones publicadas hasta el 1 de diciembre de 2027 y hasta el 1 de diciembre de 2028, y a comunicar cada una en un plazo de seis meses como adenda al registro.

**Contribuciones del autor (CRediT).** Javier Núñez: conceptualización, metodología, software, análisis formal, investigación, curación de datos, visualización, redacción (borrador original, revisión y edición).

**Uso de IA generativa.** Claude (Anthropic; familia de modelos Claude 5, incluido Claude Fable 5.2, usada a través de la herramienta Claude Code) se usó en noviembre y diciembre de 2026 para escribir y probar código, correr los análisis bajo la dirección del autor y redactar y editar el texto y las figuras a partir de los datos del autor. Está disponible en <https://claude.com>. El autor dirigió el trabajo, revisó todo el código, los resultados y el texto, y es responsable de ellos.

**Declaración de financiación.** Este trabajo no recibió ninguna subvención específica de organismos de financiación de los sectores comercial o sin ánimo de lucro.

**Conflictos de intereses.** El autor declara no tener ninguno.

**Declaración ética.** El estudio usó datos agregados publicados de revisiones sistemáticas; no se requirió aprobación ética.

**Declaración de disponibilidad de datos.** Los datos de origen son públicos [22]. El paquete de R, los scripts de análisis y las tablas derivadas están disponibles en <https://github.com/jnverbel/revtriage> con licencia MIT y archivados en Zenodo (versión 0.2.0, doi:10.5281/zenodo.24763832). Los registros de las corridas sobre los conjuntos de desarrollo y sellados, con el commit y la hora de cada una, están en `manuscript-03/logs/` de ese repositorio. Los identificadores de commit que dan el registro y esos archivos son los del repositorio privado de desarrollo del autor; el repositorio público contiene el mismo código sin las notas de desarrollo, por lo que sus identificadores difieren, y su README da el árbol de Git del código del paquete en el commit registrado, con el que puede comprobarse el contenido. El protocolo registrado y su sello de tiempo están en <https://osf.io/uprbg>. Los archivos de datos de análisis de las versiones de revisiones Cochrane publicadas después de 2019 se descargaron a mano de la Cochrane Library y no pueden redistribuirse; se proporcionan las listas de versiones y los scripts que leen los archivos.

---

## Referencias

1. Shojania KG, Sampson M, Ansari MT, Ji J, Doucette S, Moher D. How quickly do systematic reviews go out of date? A survival analysis. *Ann Intern Med* 2007;147:224-233. doi:10.7326/0003-4819-147-4-200708210-00179
2. Garner P, Hopewell S, Chandler J, et al. When and how to update systematic reviews: consensus and checklist. *BMJ* 2016;354:i3507. doi:10.1136/bmj.i3507
3. Sutton AJ, Donegan S, Takwoingi Y, Garner P, Gamble C, Donald A. An encouraging assessment of methods to inform priorities for updating systematic reviews. *J Clin Epidemiol* 2009;62:241-251. doi:10.1016/j.jclinepi.2008.04.005
4. Núñez J. Predicting whether an update will change the statistical significance of a meta-analysis: development and registered validation in Cochrane reviews. Preprint. Zenodo; 2026. doi:10.5281/zenodo.24684314
5. DerSimonian R, Laird N. Meta-analysis in clinical trials. *Control Clin Trials* 1986;7:177-188. doi:10.1016/0197-2456(86)90046-2
6. Cochrane. RevMan release notes. RevMan Knowledge Base. Consultado el 1 de diciembre de 2026. <https://documentation.cochrane.org/revman-kb/revman-release-notes-342261851.html>
7. Deeks JJ, Higgins JPT, Altman DG, McKenzie JE, Veroniki AA, Simmonds M, editors. Chapter 10: Analysing data and undertaking meta-analyses (last updated November 2026). In: Higgins JPT, Thomas J, Chandler J, Cumpston M, Li T, Page MJ, Welch VA, editors. *Cochrane Handbook for Systematic Reviews of Interventions*. Version 6.5.1. Cochrane; 2026. <https://www.cochrane.org/handbook>
8. Veroniki AA, Jackson D, Viechtbauer W, et al. Methods to estimate the between-study variance and its uncertainty in meta-analysis. *Res Synth Methods* 2016;7:55-79. doi:10.1002/jrsm.1164
9. Langan D, Higgins JPT, Jackson D, et al. A comparison of heterogeneity variance estimators in simulated random-effects meta-analyses. *Res Synth Methods* 2019;10:83-98. doi:10.1002/jrsm.1316
10. Hartung J, Knapp G. A refined method for the meta-analysis of controlled clinical trials with binary outcome. *Stat Med* 2001;20:3875-3889. doi:10.1002/sim.1009
11. Sidik K, Jonkman JN. A simple confidence interval for meta-analysis. *Stat Med* 2002;21:3153-3159. doi:10.1002/sim.1262
12. Cochrane Methods Support Unit. Simplified methods explainer: random-effects meta-analysis methods for intervention reviews. Cochrane; 2025. Consultado el 1 de diciembre de 2026. <https://methods.cochrane.org/sites/methods.cochrane.org/files/uploads/news/final_-re-methods-explainer.pdf>
13. IntHout J, Ioannidis JPA, Borm GF. The Hartung-Knapp-Sidik-Jonkman method for random effects meta-analysis is straightforward and considerably outperforms the standard DerSimonian-Laird method. *BMC Med Res Methodol* 2014;14:25. doi:10.1186/1471-2288-14-25
14. Röver C, Knapp G, Friede T. Hartung-Knapp-Sidik-Jonkman approach and its modification for random-effects meta-analysis with few studies. *BMC Med Res Methodol* 2015;15:99. doi:10.1186/s12874-015-0091-1
15. Siemens W, Meerpohl JJ, Rohe MS, Buroh S, Schwarzer G, Becker G. Reevaluation of statistically significant meta-analyses in advanced cancer patients using the Hartung-Knapp method and prediction intervals: a methodological study. *Res Synth Methods* 2022;13:330-341. doi:10.1002/jrsm.1543
16. Roloff V, Higgins JPT, Sutton AJ. Planning future studies based on the conditional power of a meta-analysis. *Stat Med* 2013;32:11-24. doi:10.1002/sim.5524
17. Jackson D, Turner R. Power analysis for random-effects meta-analysis. *Res Synth Methods* 2017;8:290-302. doi:10.1002/jrsm.1240
18. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ* 2024;385:e078378. doi:10.1136/bmj-2023-078378
19. Biggerstaff BJ, Tweedie RL. Incorporating variability in estimates of heterogeneity in the random effects model in meta-analysis. *Stat Med* 1997;16:753-768.
20. van Zwet E, Schwab S, Senn S. The statistical properties of RCTs and a proposal for shrinkage. *Stat Med* 2021;40:6107-6117. doi:10.1002/sim.9173
21. Higgins JPT, Thompson SG, Spiegelhalter DJ. A re-evaluation of random-effects meta-analysis. *J R Stat Soc Ser A Stat Soc* 2009;172:137-159. doi:10.1111/j.1467-985X.2008.00552.x
22. Schwab S, Kreiliger G, Held L. Assessing treatment effects and publication bias across different specialties in medicine: a meta-epidemiological study. *BMJ Open* 2021;11:e045942. doi:10.1136/bmjopen-2020-045942. Data: <https://osf.io/xjv9g/>.
23. Breiman L. Random forests. *Mach Learn* 2001;45:5-32. doi:10.1023/A:1010933404324
24. Wright MN, Ziegler A. ranger: a fast implementation of random forests for high dimensional data in C++ and R. *J Stat Softw* 2017;77(1). doi:10.18637/jss.v077.i01
25. Morris TP, White IR, Crowther MJ. Using simulation studies to evaluate statistical methods. *Stat Med* 2019;38:2074-2102. doi:10.1002/sim.8086
26. Viechtbauer W. Conducting meta-analyses in R with the metafor package. *J Stat Softw* 2010;36(3). doi:10.18637/jss.v036.i03
