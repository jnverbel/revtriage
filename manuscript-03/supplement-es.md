# Material suplementario

Predicción de un cambio de significación estadística cuando los metanálisis se actualizan con máxima verosimilitud restringida y el intervalo de Hartung-Knapp-Sidik-Jonkman: una evaluación registrada en revisiones Cochrane.

## S1. Qué es exacto y qué es aproximado en el cálculo

### Notación

- Análisis existente: $k$ estudios con estimaciones $y_i$ y varianzas $v_i = s_i^2$.
- Estudios nuevos: $m$ estudios con estimaciones $y^*_j$ y varianzas $v^*_j$. En el modelo, $v^*_j$ es inversamente proporcional al tamaño $n^*_j$, de modo que $R = \max_j v^*_j / \min_j v^*_j = n^*_{\max}/n^*_{\min}$.
- Pesos para una varianza entre estudios $t \ge 0$: $w_i(t) = 1/(v_i + t)$ y $\omega_j(t) = 1/(v^*_j + t)$. Se escribe $A(t) = \sum_j \omega_j(t)$ y $W(t) = \sum_i w_i(t) + A(t)$.
- Resumen de efecto fijo de los estudios nuevos: $\bar y^* = \sum_j \omega_j(0)\,y^*_j / A(0)$ y $Q^* = \sum_j \omega_j(0)\,(y^*_j - \bar y^*)^2$.
- Análisis actualizado: $\hat\tau^2$ (DerSimonian-Laird o REML), $\hat\mu = \sum w\,y / W$ con pesos en $t = \hat\tau^2$, y semiancho del intervalo
  - de tipo Wald: $z_{1-\alpha/2} / \sqrt{W(\hat\tau^2)}$;
  - HKSJ, sin truncar: $t_{k+m-1,\,1-\alpha/2}\,\sqrt{S(\hat\tau^2) / \big((k+m-1)\,W(\hat\tau^2)\big)}$, con $S(t)$ la suma ponderada de cuadrados alrededor de $\hat\mu$;
  - árbol de decisión: HKSJ si $\hat\tau^2 > 0$ y hay más de dos estudios; de tipo Wald en otro caso.
- Evento: el estado del intervalo actualizado frente al umbral difiere del estado del análisis existente, analizado con la misma regla.
- Modelo predictivo (el del método publicado): dadas la heterogeneidad verdadera $\tau^2$ y el efecto $\theta$, los $y^*_j$ son normales independientes con media $\theta$ y varianza $v^*_j + \tau^2$; con una probabilidad pequeña la desviación de $\bar y^*$ respecto de su centro se multiplica por un factor (evidencia discordante), sin tocar las desviaciones internas.

El cálculo integra sobre $(\tau^2, \bar y^*, Q^*)$ y, en cada punto, evalúa el análisis actualizado como función de $(\bar y^*, Q^*)$.

### Proposición 1: casos exactos

**Enunciado.** Si hay un solo estudio nuevo ($m = 1$) o todos los estudios nuevos tienen la misma varianza, entonces, para los seis análisis (DerSimonian-Laird o REML; de tipo Wald, HKSJ o el árbol de decisión) y para el intervalo de predicción:

1. el análisis actualizado es una función determinista de $(\bar y^*, Q^*)$;
2. bajo el modelo, $\bar y^*$ y $Q^*$ son independientes dadas $(\theta, \tau^2)$, y $Q^*$ sigue exactamente la distribución gamma que usa el cálculo.

Por tanto, la probabilidad calculada coincide con la del modelo, salvo el error de la integración numérica.

**Demostración.** Con $m = 1$ no hay dispersión interna ($Q^* = 0$, $\bar y^* = y^*_1$) y no hay nada que probar. Con varianzas iguales $v^*$, todos los pesos nuevos valen $\omega(t) = 1/(v^* + t)$ y $\bar y^*$ es la media aritmética. Para cualquier $t$ y cualquier $\mu$:

- $\sum_j \omega_j(t)\,y^*_j = m\,\omega(t)\,\bar y^*$;
- $\sum_j \omega_j(t)\,(y^*_j - \mu)^2 = \omega(t)\,\big[v^* Q^* + m(\bar y^* - \mu)^2\big]$;
- $\sum_j \omega_j(t)^2\,(y^*_j - \mu)^2 = \omega(t)^2\,\big[v^* Q^* + m(\bar y^* - \mu)^2\big]$.

La estimación combinada, la $Q$ de DerSimonian-Laird, la verosimilitud restringida y su derivada, y la suma de cuadrados de HKSJ dependen de los estudios nuevos solo a través de estas tres sumas y, por tanto, de $(\bar y^*, Q^*)$. Las expresiones del código se reducen a ellas cuando las varianzas son iguales (los cocientes de esperanzas de la Proposición 2 valen $\omega(t)\,v^*$ y $\omega(t)^2 v^*$). Para la parte 2, la media y la suma de cuadrados de normales con la misma varianza son independientes, y $Q^* = (1 + \tau^2/v^*)\,\chi^2_{m-1}$, una distribución gamma de forma $(m-1)/2$: la que resulta de igualar la media y la varianza de $Q^*$, que es como la construye el cálculo. $\blacksquare$

**Observación.** Con DerSimonian-Laird, $\hat\tau^2$ es una función exacta de $(\bar y^*, Q^*)$ con cualesquiera tamaños, porque la $Q$ total se descompone sin error en la de los estudios existentes, la interna de los estudios nuevos y un término entre grupos.

### Proposición 2: qué se aproxima cuando los tamaños difieren

**Enunciado.** Con varianzas distintas, el cálculo sustituye tres cantidades que $(\bar y^*, Q^*)$ no determinan:

| Cantidad exacta | Sustituto | Dónde entra |
|---|---|---|
| $\sum_j \omega_j(t)\,y^*_j$ | $A(t)\,\bar y^*$ | estimación combinada (todos los análisis) |
| $\sum_j \omega_j(t)\,(y^*_j - \bar y^*)^2$ | $Q^*\,r_1(t)$ | HKSJ y la verosimilitud restringida |
| $\sum_j \omega_j(t)^2\,(y^*_j - \bar y^*)^2$ | $Q^*\,r_2(t)$ | derivada de la verosimilitud restringida |

con $r_p(t) = \sum_j \omega_j(t)^p d_j \big/ \sum_j \omega_j(0)\,d_j$ y $d_j = \mathrm{E}\big[(y^*_j - \bar y^*)^2\big]$ dada la heterogeneidad verdadera. Cada sustituto:

1. tiene la misma esperanza que la cantidad exacta para todo $t$ fijo;
2. coincide con ella cuando las varianzas son iguales; los dos primeros, además, cuando $t = 0$.

**Demostración.** (1) $\sum_j \omega_j(t)\,y^*_j - A(t)\,\bar y^*$ es una combinación lineal de los $y^*_j$ cuyos coeficientes suman cero, de modo que su esperanza dado $\theta$ es nula. Para las otras dos, $\mathrm{E}[Q^*] = \sum_j \omega_j(0)\,d_j$ por la definición de $d_j$, así que $\mathrm{E}[Q^*\,r_p(t)] = \sum_j \omega_j(t)^p d_j$, la esperanza de la cantidad exacta. (2) Con varianzas iguales es la Proposición 1. Con $t = 0$, los $\omega_j(0)$ son los pesos de efecto fijo: la primera fila es la definición de $\bar y^*$ y la segunda la de $Q^*$ ($r_1(0) = 1$). La tercera fila interviene solo al resolver REML. $\blacksquare$

Las sumas de cuadrados alrededor de la estimación combinada $\hat\mu$ se desarrollan alrededor de $\bar y^*$; los términos cruzados son lineales en los $y^*_j - \bar y^*$ y se sustituyen, como en la primera fila, por su esperanza, que es cero.

**Consecuencia.** Con DerSimonian-Laird y el intervalo de tipo Wald (el método publicado) actúa solo la primera fila. Los análisis nuevos añaden la segunda y la tercera, y por eso su error con tamaños muy desiguales es algo mayor.

### Proposición 3: cotas de los sustitutos

**Enunciado.** Para todo $t \ge 0$ y cualesquiera datos:

1. Suma interna (HKSJ): $\big|\sum_j \omega_j(t)\,(y^*_j - \bar y^*)^2 - Q^*\,r_1(t)\big| \le \dfrac{\sqrt R - 1}{\sqrt R + 1}\;Q^*$.
2. Estimación combinada: la diferencia entre la exacta y la calculada, con el mismo $t$, cumple $\big|\hat\mu_{\text{exacta}} - \hat\mu_{\text{calculada}}\big| \le \dfrac{A(t)}{W(t)} \cdot \dfrac{R - 1}{2} \cdot \sqrt{Q^*/A(0)}$.
3. Suma de la derivada de la verosimilitud restringida: $\big|\sum_j \omega_j(t)^2 (y^*_j - \bar y^*)^2 - Q^*\,r_2(t)\big| \le \Big(\dfrac{b(t)}{v^*_{\min} + t} - \dfrac{a(t)}{v^*_{\max} + t}\Big) Q^*$, con $a(t) = v^*_{\min}/(v^*_{\min}+t)$ y $b(t) = v^*_{\max}/(v^*_{\max}+t)$.

Las tres cotas se anulan cuando $R = 1$ o cuando los estudios nuevos coinciden entre sí ($Q^* = 0$).

**Demostración.** Sea $g_j = \omega_j(t)/\omega_j(0) = v^*_j/(v^*_j + t)$, creciente en $v^*_j$, de modo que $a(t) \le g_j \le b(t)$.

(1) $\sum_j \omega_j(t)(y^*_j - \bar y^*)^2 = \sum_j g_j\,\omega_j(0)(y^*_j - \bar y^*)^2$ queda entre $a(t)\,Q^*$ y $b(t)\,Q^*$. Como $d_j \ge 0$, $r_1(t)$ es un promedio ponderado de los $g_j$ y también queda entre $a(t)$ y $b(t)$. La diferencia es como máximo $(b(t) - a(t))\,Q^*$, y $b(t) - a(t) = t\,(v^*_{\max} - v^*_{\min}) / \big((v^*_{\min}+t)(v^*_{\max}+t)\big)$ es máxima en $t = \sqrt{v^*_{\min} v^*_{\max}}$, donde vale $(\sqrt R - 1)/(\sqrt R + 1)$.

(2) La diferencia de las estimaciones es $\frac{A(t)}{W(t)}(\bar y^*_t - \bar y^*)$, con $\bar y^*_t$ la media de los estudios nuevos con pesos $\omega_j(t)$. Si $\pi_j = \omega_j(0)/A(0)$ y $\bar g = \sum_j \pi_j g_j$, entonces $\bar y^*_t - \bar y^* = \sum_j \pi_j \frac{g_j - \bar g}{\bar g}(y^*_j - \bar y^*)$, porque $\sum_j \pi_j (y^*_j - \bar y^*) = 0$. Por la desigualdad de Cauchy-Schwarz, su valor absoluto es como máximo $\frac{\mathrm{sd}_\pi(g)}{\bar g}\sqrt{Q^*/A(0)}$. La desviación estándar de una variable en $[a, b]$ es como máximo $(b-a)/2$ y $\bar g \ge a$, así que $\frac{\mathrm{sd}_\pi(g)}{\bar g} \le \frac{b(t) - a(t)}{2\,a(t)} = \frac{t\,(v^*_{\max} - v^*_{\min})}{2\,v^*_{\min}(v^*_{\max} + t)} \le \frac{R-1}{2}$.

(3) Como (1), con $\omega_j(t)^2/\omega_j(0) = g_j\,\omega_j(t)$, que queda entre $a(t)/(v^*_{\max}+t)$ y $b(t)/(v^*_{\min}+t)$. $\blacksquare$

**Lectura.** Con el estudio nuevo más grande cuatro veces el más pequeño ($R = 4$), la suma interna de HKSJ se aparta como máximo en un tercio de $Q^*$; con $R = 2$, en un 17 %. Son cotas del peor caso sobre los ingredientes, no sobre la probabilidad.

### Propiedades que se cumplen por construcción

Para los seis análisis, la probabilidad no cambia al invertir los signos de las estimaciones y del umbral, al multiplicar estimaciones, errores estándar y umbral por una constante positiva, ni al reordenar los estudios. Dos decisiones lo garantizan: REML se define como el máximo global de la verosimilitud restringida sobre $t \ge 0$, hallado mediante un barrido en múltiplos de la varianza intraestudio típica, y no como el punto final de una iteración; y «varianza entre estudios mayor que cero» es estrictamente $\hat\tau^2 > 0$, sin ninguna tolerancia absoluta. Las tres invariancias se prueban en el paquete.

### Lo que no se demuestra

- **Una cota de la probabilidad.** Solo hay cotas de los ingredientes y la medición de S2. La probabilidad cambia únicamente en los casos en que el intervalo actualizado está más cerca del umbral que la perturbación.
- **La distribución de $Q^*$ y su independencia de $\bar y^*$ con tamaños desiguales.** El cálculo usa una distribución gamma con la media y la varianza correctas y trata $\bar y^*$ y $Q^*$ como independientes. Ambas cosas son exactas con tamaños iguales o sin heterogeneidad verdadera; en general son aproximaciones, incluidas en la medición de S2.
- **Que el barrido de REML encuentre siempre todos los máximos.** Usa cuatro puntos por década; dos máximos locales a menos de un cuarto de década de distancia podrían tomarse por uno, y el buscador de raíces podría detenerse entonces en el mínimo entre ellos. El solucionador se prueba en el paquete frente a una búsqueda exhaustiva en una malla de 3.000 puntos en 60 metanálisis simulados, y coincidió con `metafor` en 300 metanálisis actualizados del conjunto de desarrollo (sección 3.8 del artículo).
- **El intervalo de predicción.** La Proposición 1 lo cubre, pero no está en el paquete: solo en el código del análisis. Es $\hat\mu \pm z_{1-\alpha/2}\sqrt{\hat\tau^2 + 1/W(\hat\tau^2)}$ con el error estándar de tipo Wald y $\hat\mu \pm t_{K-1,\,1-\alpha/2}\sqrt{\hat\tau^2 + S(\hat\tau^2)/((K-1)\,W(\hat\tau^2))}$ con el error estándar de HKSJ, para un análisis de $K$ estudios; con el árbol de decisión se usa el segundo cuando $\hat\tau^2 > 0$ y $K > 2$.

## S2. El cálculo frente a una simulación exacta de su propio modelo

En 400 casos de desarrollo, con 4.000 extracciones cada uno (error de Monte Carlo de hasta 0,008), cada estudio nuevo se extrajo del modelo y se volvió a correr el análisis.

| | Un estudio nuevo | Varios estudios nuevos |
|---|---|---|
| Diferencia absoluta media, entre análisis | 0,002 a 0,003 | 0,005 a 0,006 |
| Sesgo medio | | -0,001 a +0,002 |

En los 400 casos la correlación entre el cálculo y la simulación fue 0,999.

REML con el árbol de decisión, varios estudios nuevos, según la razón entre el mayor y el menor:

| Razón de tamaños | Casos | Diferencia absoluta media | Mayor diferencia |
|---|---|---|---|
| hasta 2 | 55 | 0,0035 | 0,022 |
| 2 a 5 | 77 | 0,0037 | 0,023 |
| 5 a 15 | 42 | 0,0073 | 0,025 |
| más de 15 | 26 | 0,0147 | 0,078 |

Con un solo estudio nuevo la diferencia es del orden del error de Monte Carlo, como predice la Proposición 1. En el conjunto de desarrollo, el 47 % de los casos tiene varios estudios nuevos.

## S3. Lista de comprobación TRIPOD+AI

Las unidades de este estudio son metanálisis de revisiones Cochrane, no pacientes, y el método evaluado es un cálculo que no se ajusta a ningún desenlace, así que varios ítems no aplican o aplican a sus hiperparámetros fijos, que son los del método publicado (referencia 4), y a los comparadores. Los ítems marcados D se refieren al desarrollo del modelo y los marcados E a la evaluación.

| Ítem | Dónde |
|---|---|
| 1 Título | Título |
| 2 Resumen | Resumen |
| 3a Antecedentes y justificación | Sección 1 |
| 3b Población objetivo, finalidad prevista y usuarios | Secciones 1 y 4.6: grupos que fijan prioridades para actualizar revisiones |
| 3c Desigualdades en salud | No aplica: las unidades son metanálisis |
| 4 Objetivos | Sección 1, último párrafo |
| 5a Fuentes de datos | Secciones 2.4 y 2.5 |
| 5b Fechas | Sección 2.4 (revisiones seleccionadas el 11 de noviembre de 2019; años de corte y ventanas de cinco años); sección 2.5 (versiones publicadas después de 2019) |
| 6a Contexto | Sección 2.4: revisiones Cochrane de intervenciones |
| 6b Elegibilidad | Sección 2.4 (casos); sección 2.5 (reglas de emparejamiento) |
| 6c Tratamientos | No aplica |
| 7 Preparación de los datos | Sección 2.4 (escala del análisis); sección 2.5 (una sola receta para los efectos de ambas versiones); S7 |
| 8a Desenlace y horizonte temporal | Secciones 2.1 y 2.4: cambio de estado al añadir los estudios de los cinco años siguientes |
| 8b, 8c Evaluadores del desenlace y enmascaramiento | No aplica: el desenlace se calcula, no se juzga |
| 9a Elección de los predictores (D) | Sección 2.2 y referencia 4 para el cálculo; sección 2.7 para los comparadores |
| 9b Definición de los predictores | Secciones 2.1 y 2.7 |
| 9c Evaluadores de los predictores | No aplica |
| 10 Tamaño del estudio | Sección 2.4: todos los metanálisis elegibles de las revisiones reservadas; sección 2.10 (con qué frecuencia se cumplirían las hipótesis en un conjunto de ese tamaño) |
| 11 Datos faltantes | Sección 3.3: no se excluyó ningún caso; S7 para las versiones publicadas después de 2019 |
| 12a Cómo se usaron los datos (D) | Secciones 2.4 y 2.10 |
| 12b Tratamiento de los predictores (D) | Secciones 2.2, 2.3 y 2.7 |
| 12c Tipo de modelo, pasos de construcción, ajuste (D) | Secciones 2.2 y 2.3: nada se ajustó al desenlace y ningún hiperparámetro se reestimó; sección 2.7 para los comparadores |
| 12d Heterogeneidad entre conglomerados | Sección 2.8: intervalos a partir de remuestreos de revisiones completas; sección 3.5 para los subgrupos |
| 12e Medidas de rendimiento | Sección 2.8 |
| 12f Actualización del modelo (E) | Ninguna: nada se reajustó ni se recalibró |
| 12g Cómo se calcularon las predicciones (E) | Secciones 2.3 y 2.11: el paquete de R en el commit registrado |
| 13 Desequilibrio de clases | No se usó ningún método para el desequilibrio de clases |
| 14 Equidad | No aplica a metanálisis; el rendimiento por tipo de desenlace y por diseño está en la sección 3.5 |
| 15 Salida del modelo (D) | Sección 2.1: una probabilidad; sin umbral de clasificación |
| 16 Diferencias entre los datos de desarrollo y de evaluación | Sección 2.4 (misma fuente y mismas reglas, división por un hash de la revisión); Tabla 2 |
| 17 Aprobación ética | Declaraciones |
| 18a Financiación, 18b conflictos de intereses | Declaraciones |
| 18c Protocolo, 18d registro | Declaraciones; sección 2 |
| 18e Disponibilidad de los datos, 18f disponibilidad del código | Declaraciones |
| 19 Participación de pacientes y del público | Ninguna |
| 20a Flujo | Tabla 2; S7 |
| 20b Características, 20c comparación con los datos de desarrollo (E) | Tabla 2 |
| 21 Número de unidades y de eventos del desenlace en cada análisis | Tablas 2, 3 y 5 a 7 |
| 22 Modelo completo (D) | Secciones 2.2 y 2.3; S1; referencia 4; el paquete de R |
| 23a Rendimiento con intervalos de confianza, subgrupos clave | Tablas 3 a 8; Figuras 2 a 6; S5 a S7. Los análisis de subgrupos son estimaciones puntuales |
| 23b Heterogeneidad del rendimiento entre conglomerados | No se examinó más allá del remuestreo de revisiones completas |
| 24 Actualización del modelo (E) | Ninguna |
| 25 Interpretación | Secciones 4.1 a 4.4 |
| 26 Limitaciones | Sección 4.5 |
| 27a Datos de entrada deficientes o no disponibles (D), 27b interacción del usuario (D) | Sección 4.6: las entradas son los estudios existentes y los tamaños de los nuevos, pasados a una sola función |
| 27c Próximos pasos | Secciones 4.5 y 4.6; el seguimiento prospectivo registrado está en la sección 2.5 y en las Declaraciones |

## S4. Estudio de simulación

Los mecanismos generadores de datos son los del artículo anterior (su Suplemento S4). Cada réplica genera un metanálisis existente de $k$ estudios y $m$ estudios nuevos: tamaños log-normales con mediana 150 y desviación estándar logarítmica 0,8, y como mínimo 20; varianzas intraestudio $v_i = 4u_i/n_i$ con $u_i$ log-normal (desviación estándar logarítmica 0,25); $\tau^2$ fijada de modo que la $I^2$ verdadera sea 0, 0,3 o 0,6; efectos verdaderos normales alrededor de una media extraída de la distribución previa de la razón señal/ruido. Factores: $k \in \{3, 6, 15\}$, $I^2 \in \{0, 0.3, 0.6\}$ verdadera, $m \in \{1, 3\}$, cruzados con diez mecanismos (18 escenarios cada uno); el primero también se corre con $m \in \{6, 10\}$.

| Mecanismo | Desviación respecto a lo anterior |
|---|---|
| El modelo se cumple | Ninguna. La cola de discordancia del método no se simula |
| Efectos de estudio de colas pesadas | Los efectos de estudio siguen una distribución $t$ con 3 grados de libertad, escalada a varianza unitaria |
| El efecto deriva hacia el valor nulo | Los estudios nuevos se centran en 0,6 veces el efecto medio |
| Los estudios nuevos invierten el efecto | En el 10 % de las réplicas los estudios nuevos se centran en menos el efecto medio |
| Efectos fuertes | Razón señal/ruido normal con desviación estándar 6 |
| Efecto exactamente nulo | Efecto medio igual a cero |
| Varianzas intraestudio ruidosas | Desviación estándar logarítmica de $u_i$ de 0,8 |
| Estudios nuevos cuatro veces más grandes | Tamaños de los estudios nuevos multiplicados por 4 |
| Metanálisis de partida seleccionados | Un estudio existente que no es significativo se conserva con probabilidad 0,3; los estudios nuevos no se seleccionan |
| Eventos raros | Datos binarios con un riesgo en el grupo control del 5 %; distribuciones previas para desenlaces binarios |

Estimandos: si el estado cambia con REML y el árbol de decisión (Tabla 8 del artículo), con el intervalo de tipo Wald y con HKSJ en todos los análisis, y si cambia el estado del intervalo de predicción. Métodos: el cálculo extendido con cada análisis, y el método publicado puntuado frente al árbol de decisión. Rendimiento: media de la frecuencia predicha menos la observada (error estándar de Monte Carlo de como máximo 0,020), error por deciles, AUC y puntuación de Brier, por escenario; 600 réplicas cada uno.

**Tabla S1. Estudio de simulación, otros eventos: media de predicho menos observado / peor escenario / AUC, por mecanismo (18 escenarios cada uno, 1 o 3 estudios nuevos).**

| Mecanismo generador de datos | REML, tipo Wald | REML, HKSJ en todos los análisis | Intervalo de predicción, árbol de decisión |
|---|---|---|---|
| El modelo se cumple | +0,013 / +0,031 / 0,907 | +0,001 / -0,033 / 0,929 | +0,007 / +0,021 / 0,896 |
| Efectos de estudio de colas pesadas | +0,011 / +0,031 / 0,916 | +0,001 / -0,042 / 0,927 | +0,001 / +0,026 / 0,888 |
| El efecto deriva hacia el valor nulo | +0,011 / +0,040 / 0,880 | +0,012 / +0,057 / 0,901 | -0,002 / -0,026 / 0,880 |
| Los estudios nuevos invierten el efecto | -0,012 / -0,047 / 0,857 | -0,007 / -0,055 / 0,890 | -0,010 / -0,038 / 0,886 |
| Efectos fuertes | +0,010 / +0,019 / 0,958 | +0,003 / +0,016 / 0,960 | +0,009 / +0,056 / 0,909 |
| Efecto exactamente nulo | +0,031 / +0,131 / 0,885 | +0,017 / +0,085 / 0,923 | +0,007 / +0,042 / 0,961 |
| Varianzas intraestudio ruidosas | +0,007 / +0,035 / 0,890 | -0,001 / -0,041 / 0,905 | +0,000 / -0,031 / 0,878 |
| Estudios nuevos cuatro veces más grandes | +0,003 / +0,022 / 0,886 | -0,006 / -0,086 / 0,903 | -0,007 / -0,076 / 0,841 |
| Metanálisis de partida seleccionados | +0,013 / +0,051 / 0,905 | +0,009 / +0,027 / 0,928 | -0,005 / +0,035 / 0,897 |
| Eventos raros | +0,010 / +0,038 / 0,906 | +0,001 / +0,033 / 0,921 | +0,004 / +0,024 / 0,907 |

Escenarios fuera de 3 puntos porcentuales con el árbol de decisión, en orden decreciente de error (mecanismo, estudios existentes, $I^2$ verdadera, estudios nuevos, media de predicho menos observado):

| Mecanismo | Estudios existentes | $I^2$ verdadera | Estudios nuevos | Media de predicho menos observado |
|---|---|---|---|---|
| Efecto exactamente nulo | 3 | 0,0 | 3 | +0,078 |
| Estudios nuevos cuatro veces más grandes | 3 | 0,0 | 3 | -0,060 |
| Efecto exactamente nulo | 3 | 0,3 | 3 | +0,057 |
| Efecto exactamente nulo | 6 | 0,0 | 3 | +0,051 |
| Efecto exactamente nulo | 3 | 0,6 | 3 | +0,043 |
| Los estudios nuevos invierten el efecto | 6 | 0,0 | 3 | -0,041 |
| Efecto exactamente nulo | 6 | 0,3 | 3 | +0,039 |
| El modelo se cumple | 3 | 0,0 | 6 | -0,038 |
| El modelo se cumple | 3 | 0,6 | 10 | +0,037 |
| Efecto exactamente nulo | 6 | 0,6 | 3 | +0,037 |
| Estudios nuevos cuatro veces más grandes | 3 | 0,3 | 3 | -0,036 |
| El modelo se cumple | 3 | 0,3 | 6 | -0,035 |
| El efecto deriva hacia el valor nulo | 6 | 0,0 | 3 | +0,035 |
| Los estudios nuevos invierten el efecto | 3 | 0,0 | 3 | -0,034 |
| El efecto deriva hacia el valor nulo | 3 | 0,6 | 3 | +0,033 |
| Metanálisis de partida seleccionados | 6 | 0,3 | 3 | +0,032 |
| Los estudios nuevos invierten el efecto | 6 | 0,6 | 1 | -0,031 |

## S5. Conjunto de validación

El conjunto de validación se abrió en la misma sesión que el conjunto final y no lleva ningún criterio asociado.

**Tabla S2. Proporción de todos los cambios de estado captados cuando solo se actualiza una parte del portafolio: conjunto de validación.**

| Orden según | 10 % superior | 20 % superior | 30 % superior |
|---|---|---|---|
| Cálculo extendido | 42,0 % | 66,0 % | 81,5 % |
| Modelo logístico | 38,7 % | 61,3 % | 74,6 % |
| Bosque aleatorio | 40,6 % | 65,0 % | 78,4 % |
| Método publicado | 21,6 % | 41,3 % | 56,8 % |
| Cercanía al umbral | 29,3 % | 49,8 % | 62,7 % |
| Al azar | 10,0 % | 20,0 % | 30,0 % |
| Mejor posible | 74,3 % | 100,0 % | 100,0 % |

**Tabla S3. Análisis de sensibilidad, conjunto de validación, análisis principal.**

| Análisis | Casos | Cambios | AUC, cálculo | AUC, logístico | AUC, bosque | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|---|
| Desenlaces binarios | 2.140 | 259 | 0,876 | 0,838 | 0,867 | +0,018 / +0,027 |
| Otros desenlaces | 1.026 | 167 | 0,889 | 0,838 | 0,865 | +0,008 / -0,002 |
| Un estudio nuevo | 1.677 | 178 | 0,910 | 0,853 | 0,885 | +0,005 / +0,031 |
| Varios estudios nuevos | 1.489 | 248 | 0,848 | 0,819 | 0,845 | +0,028 / +0,004 |
| Varios, tamaños dentro de un factor de 5 | 990 | 152 | 0,857 | 0,840 | 0,847 | +0,025 / +0,023 |
| Varios, tamaños más allá de un factor de 5 | 499 | 96 | 0,828 | 0,778 | 0,839 | +0,033 / -0,042 |
| Cinco o más estudios existentes | 1.207 | 137 | 0,885 | 0,836 | 0,876 | +0,017 / +0,018 |
| Solo ensayos aleatorizados | 848 | 119 | 0,874 | 0,844 | 0,852 | +0,021 / +0,013 |
| Factor de varianza de HKSJ truncado en uno en el desenlace | 3.166 | 439 | 0,873 | | | +0,017 / -0,004 |

Con el factor truncado, el desenlace es el mismo que sin truncar en el 98,5 % de los casos.

**Tabla S4. Los cuatro análisis y el intervalo de predicción, conjunto de validación. El desenlace con DerSimonian-Laird y HKSJ en todos los análisis se conocía antes del registro.**

| Análisis | Significativos en el metanálisis de partida | Cambios de estado | AUC, cálculo (IC del 95 %) | Diferencia con el logístico | Diferencia con el bosque | Diferencia con el método publicado | Error por deciles: cálculo / logístico / bosque | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|---|---|---|
| REML, árbol de decisión (principal) | 28,5 % | 426 (13,5 %) | 0,882 (0,866 a 0,897) | 0,044 (0,030 a 0,057) | 0,015 (0,005 a 0,025) | 0,124 (0,105 a 0,146) | 0,019 / 0,012 / 0,015 | +0,015 / +0,017 |
| REML, tipo Wald | 36,0 % | 407 (12,9 %) | 0,878 (0,862 a 0,894) | 0,025 (0,013 a 0,037) | 0,023 (0,014 a 0,033) | 0,021 (0,012 a 0,030) | 0,019 / 0,016 / 0,010 | +0,015 / +0,019 |
| REML, HKSJ en todos los análisis | 27,4 % | 472 (14,9 %) | 0,893 (0,877 a 0,908) | 0,036 (0,024 a 0,049) | 0,011 (0,003 a 0,019) | 0,146 (0,126 a 0,167) | 0,016 / 0,021 / 0,012 | +0,009 / +0,010 |
| DerSimonian-Laird, HKSJ en todos los análisis | 27,1 % | 473 (14,9 %) | 0,896 (0,882 a 0,911) | 0,030 (0,019 a 0,043) | 0,008 (0,000 a 0,015) | 0,150 (0,129 a 0,172) | 0,014 / 0,023 / 0,017 | +0,010 / +0,005 |

| Intervalo de predicción | Excluye el valor nulo en el metanálisis de partida | Cambios de estado | AUC | Error por deciles | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|
| Multiplicador normal, error de tipo Wald | 24,6 % | 398 | 0,854 | 0,022 | +0,007 / -0,035 |
| Multiplicador t, error de HKSJ | 19,1 % | 446 | 0,880 | 0,019 | -0,001 / -0,048 |
| Árbol de decisión | 20,2 % | 410 | 0,868 | 0,019 | +0,005 / -0,033 |

Intervalo de predicción, conjunto final:

| Intervalo de predicción | Excluye el valor nulo en el metanálisis de partida | Cambios de estado | AUC | Error por deciles | Predicho menos observado, ganar / perder |
|---|---|---|---|---|---|
| Multiplicador normal, error de tipo Wald | 23,1 % | 632 | 0,878 | 0,005 | +0,012 / -0,045 |
| Multiplicador t, error de HKSJ | 17,5 % | 649 | 0,894 | 0,015 | +0,008 / -0,026 |
| Árbol de decisión | 18,9 % | 645 | 0,891 | 0,005 | +0,008 / -0,050 |

## S6. Tablas de las figuras de calibración

**Figura 2A. Conjunto final, no significativos en el metanálisis de partida (décimas).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 380 | 0,0 % | 0,0 % (0,0 a 1,0) |
| 2 | 380 | 0,0 % | 0,0 % (0,0 a 1,0) |
| 3 | 380 | 0,0 % | 0,3 % (0,0 a 1,5) |
| 4 | 379 | 0,0 % | 0,0 % (0,0 a 1,0) |
| 5 | 380 | 1,0 % | 1,3 % (0,4 a 3,0) |
| 6 | 380 | 6,0 % | 4,2 % (2,4 a 6,7) |
| 7 | 379 | 15,2 % | 13,2 % (10,0 a 17,0) |
| 8 | 380 | 27,7 % | 22,4 % (18,3 a 26,9) |
| 9 | 380 | 44,0 % | 40,8 % (35,8 a 45,9) |
| 10 | 380 | 72,8 % | 67,4 % (62,4 a 72,1) |

**Figura 2B. Conjunto final, significativos en el metanálisis de partida (décimas).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 139 | 0,2 % | 0,7 % (0,0 a 3,9) |
| 2 | 138 | 0,6 % | 0,0 % (0,0 a 2,6) |
| 3 | 138 | 1,6 % | 0,7 % (0,0 a 4,0) |
| 4 | 138 | 3,3 % | 4,3 % (1,6 a 9,2) |
| 5 | 139 | 5,8 % | 4,3 % (1,6 a 9,2) |
| 6 | 138 | 9,1 % | 9,4 % (5,1 a 15,6) |
| 7 | 138 | 14,4 % | 10,1 % (5,7 a 16,4) |
| 8 | 138 | 20,9 % | 18,1 % (12,1 a 25,6) |
| 9 | 138 | 29,2 % | 36,2 % (28,2 a 44,8) |
| 10 | 139 | 41,5 % | 51,8 % (43,2 a 60,3) |

**Conjunto de validación, no significativos en el metanálisis de partida (décimas).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 227 | 0,0 % | 0,4 % (0,0 a 2,4) |
| 2 | 226 | 0,0 % | 0,0 % (0,0 a 1,6) |
| 3 | 226 | 0,0 % | 0,4 % (0,0 a 2,4) |
| 4 | 227 | 0,0 % | 0,0 % (0,0 a 1,6) |
| 5 | 226 | 0,9 % | 1,3 % (0,3 a 3,8) |
| 6 | 226 | 5,2 % | 5,8 % (3,1 a 9,6) |
| 7 | 227 | 13,8 % | 11,9 % (8,0 a 16,8) |
| 8 | 226 | 26,6 % | 23,5 % (18,1 a 29,5) |
| 9 | 226 | 42,4 % | 39,4 % (33,0 a 46,1) |
| 10 | 227 | 70,8 % | 62,1 % (55,5 a 68,4) |

**Conjunto de validación, significativos en el metanálisis de partida (décimas).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 91 | 0,1 % | 1,1 % (0,0 a 6,0) |
| 2 | 90 | 0,5 % | 2,2 % (0,3 a 7,8) |
| 3 | 90 | 1,2 % | 0,0 % (0,0 a 4,0) |
| 4 | 90 | 2,9 % | 2,2 % (0,3 a 7,8) |
| 5 | 90 | 5,4 % | 4,4 % (1,2 a 11,0) |
| 6 | 90 | 9,0 % | 10,0 % (4,7 a 18,1) |
| 7 | 90 | 13,6 % | 13,3 % (7,1 a 22,1) |
| 8 | 90 | 20,5 % | 23,3 % (15,1 a 33,4) |
| 9 | 90 | 29,5 % | 20,0 % (12,3 a 29,8) |
| 10 | 91 | 42,4 % | 31,9 % (22,5 a 42,5) |

**Figura 5A. Revisiones de validación y del conjunto final, hacia adelante en el tiempo, desenlace según el modelo (quintos).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 116 | 0,0 % | 0,0 % (0,0 a 3,1) |
| 2 | 115 | 0,8 % | 0,9 % (0,0 a 4,7) |
| 3 | 115 | 5,1 % | 7,0 % (3,1 a 13,2) |
| 4 | 115 | 19,2 % | 16,5 % (10,3 a 24,6) |
| 5 | 116 | 51,6 % | 53,4 % (44,0 a 62,8) |

**Figura 5B. Revisiones de validación y del conjunto final, hacia adelante en el tiempo, desenlace según lo publicado (quintos).**

| Grupo | Casos | Media predicha | Observado (IC del 95 %) |
|---|---|---|---|
| 1 | 116 | 0,0 % | 2,6 % (0,5 a 7,4) |
| 2 | 115 | 0,8 % | 2,6 % (0,5 a 7,4) |
| 3 | 115 | 5,1 % | 7,0 % (3,1 a 13,2) |
| 4 | 115 | 19,2 % | 22,6 % (15,3 a 31,3) |
| 5 | 116 | 51,6 % | 56,0 % (46,5 a 65,2) |

## S7. Flujo de las evaluaciones sobre versiones publicadas después de 2019

La salida completa de cada corrida está en los registros, en `manuscript-03/logs/` del repositorio: para cada análisis, desenlace y grupo, el AUC por dirección, las puntuaciones de Brier, el error por deciles, las pendientes de calibración y lo predicho frente a lo observado por quintos.

**El análisis de 2019 frente a la versión posterior.** Los casos son los del artículo anterior, reconstruidos con el mismo código para que lleven los efectos de los estudios nuevos y comparados con la copia almacenada: los mismos casos, los mismos valores. En las revisiones del conjunto final, 1.244 metanálisis con tres o más estudios y sin estudios repetidos, en 190 revisiones con una versión posterior leída, dieron 343 casos de 90 revisiones; el resto no tuvo ningún análisis candidato en la versión posterior (19), tuvo un mejor candidato que conservaba menos del 80 % de los estudios (459), candidatos empatados (224), un cambio de escala (1), ningún estudio nuevo (179), un estudio nuevo inutilizable (1), o un análisis posterior ya usado por un emparejamiento mejor (18). Las revisiones de validación dieron 234 casos de 72 revisiones; su flujo se presenta, junto con el de las revisiones de desarrollo, en el Suplemento S2 del artículo anterior.

**Tabla S5. El análisis de 2019 frente a la versión posterior: los cuatro análisis, ambos desenlaces, los dos conjuntos juntos y cada uno por separado.**

| Análisis | Desenlace | Revisiones | Casos / cambios | AUC, cálculo (IC del 95 %) | Diferencia con el logístico | Diferencia con el bosque | Diferencia con el método publicado | Predicho menos observado (IC del 95 %) |
|---|---|---|---|---|---|---|---|---|
| REML, árbol de decisión (principal) | Según el modelo | Ambos conjuntos | 577 / 90 | 0,893 (0,863 a 0,922) | 0,064 (0,032 a 0,096) | 0,009 (-0,007 a 0,026) | 0,053 (0,021 a 0,091) | -0,002 (-0,027 a +0,023) |
| REML, árbol de decisión (principal) | Según el modelo | Revisiones de validación | 234 / 39 | 0,898 (0,855 a 0,936) | 0,068 (0,026 a 0,113) | 0,014 (-0,009 a 0,040) | 0,055 (0,005 a 0,108) | -0,029 (-0,064 a +0,008) |
| REML, árbol de decisión (principal) | Según el modelo | Revisiones del conjunto final | 343 / 51 | 0,896 (0,852 a 0,932) | 0,066 (0,022 a 0,116) | 0,011 (-0,012 a 0,035) | 0,055 (0,009 a 0,110) | +0,016 (-0,021 a +0,049) |
| REML, árbol de decisión (principal) | Según lo publicado | Ambos conjuntos | 577 / 105 | 0,859 (0,819 a 0,895) | 0,063 (0,029 a 0,100) | 0,011 (-0,005 a 0,029) | 0,058 (0,028 a 0,094) | -0,028 (-0,057 a -0,002) |
| REML, árbol de decisión (principal) | Según lo publicado | Revisiones de validación | 234 / 45 | 0,886 (0,837 a 0,929) | 0,055 (0,014 a 0,098) | 0,023 (0,001 a 0,047) | 0,075 (0,026 a 0,131) | -0,055 (-0,089 a -0,018) |
| REML, árbol de decisión (principal) | Según lo publicado | Revisiones del conjunto final | 343 / 60 | 0,845 (0,784 a 0,896) | 0,074 (0,025 a 0,131) | 0,008 (-0,015 a 0,032) | 0,047 (0,009 a 0,094) | -0,011 (-0,052 a +0,025) |
| REML, tipo Wald | Según el modelo | Ambos conjuntos | 577 / 91 | 0,881 (0,839 a 0,917) | 0,047 (0,021 a 0,075) | 0,029 (0,008 a 0,050) | 0,023 (0,011 a 0,039) | -0,015 (-0,040 a +0,009) |
| REML, tipo Wald | Según el modelo | Revisiones de validación | 234 / 44 | 0,900 (0,845 a 0,944) | 0,041 (-0,004 a 0,090) | 0,032 (-0,006 a 0,072) | 0,028 (0,009 a 0,051) | -0,054 (-0,091 a -0,017) |
| REML, tipo Wald | Según el modelo | Revisiones del conjunto final | 343 / 47 | 0,870 (0,809 a 0,922) | 0,054 (0,024 a 0,093) | 0,031 (0,008 a 0,055) | 0,018 (-0,001 a 0,040) | +0,012 (-0,021 a +0,043) |
| REML, tipo Wald | Según lo publicado | Ambos conjuntos | 577 / 103 | 0,834 (0,786 a 0,879) | 0,046 (0,022 a 0,074) | 0,024 (0,002 a 0,046) | 0,020 (0,008 a 0,034) | -0,036 (-0,062 a -0,011) |
| REML, tipo Wald | Según lo publicado | Revisiones de validación | 234 / 48 | 0,857 (0,784 a 0,914) | 0,030 (-0,016 a 0,076) | 0,036 (-0,003 a 0,077) | 0,025 (0,007 a 0,048) | -0,071 (-0,111 a -0,034) |
| REML, tipo Wald | Según lo publicado | Revisiones del conjunto final | 343 / 55 | 0,820 (0,737 a 0,883) | 0,060 (0,030 a 0,098) | 0,017 (-0,012 a 0,041) | 0,014 (-0,002 a 0,034) | -0,012 (-0,049 a +0,021) |
| REML, HKSJ en todos los análisis | Según el modelo | Ambos conjuntos | 577 / 101 | 0,887 (0,859 a 0,915) | 0,035 (0,009 a 0,064) | 0,009 (-0,008 a 0,028) | 0,087 (0,047 a 0,131) | -0,011 (-0,038 a +0,015) |
| REML, HKSJ en todos los análisis | Según el modelo | Revisiones de validación | 234 / 44 | 0,887 (0,844 a 0,927) | 0,073 (0,037 a 0,113) | 0,027 (0,005 a 0,051) | 0,112 (0,056 a 0,181) | -0,034 (-0,071 a +0,005) |
| REML, HKSJ en todos los análisis | Según el modelo | Revisiones del conjunto final | 343 / 57 | 0,890 (0,850 a 0,930) | 0,005 (-0,026 a 0,040) | -0,003 (-0,025 a 0,021) | 0,066 (0,014 a 0,125) | +0,005 (-0,032 a +0,038) |
| REML, HKSJ en todos los análisis | Según lo publicado | Ambos conjuntos | 577 / 107 | 0,837 (0,796 a 0,873) | 0,030 (-0,001 a 0,064) | 0,007 (-0,013 a 0,028) | 0,083 (0,045 a 0,129) | -0,021 (-0,053 a +0,007) |
| REML, HKSJ en todos los análisis | Según lo publicado | Revisiones de validación | 234 / 46 | 0,838 (0,770 a 0,895) | 0,053 (0,001 a 0,101) | 0,022 (-0,003 a 0,048) | 0,105 (0,040 a 0,176) | -0,042 (-0,082 a +0,001) |
| REML, HKSJ en todos los análisis | Según lo publicado | Revisiones del conjunto final | 343 / 61 | 0,839 (0,782 a 0,889) | 0,013 (-0,026 a 0,059) | -0,003 (-0,029 a 0,024) | 0,065 (0,017 a 0,121) | -0,007 (-0,050 a +0,027) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según el modelo | Ambos conjuntos | 577 / 100 | 0,890 (0,862 a 0,918) | 0,040 (0,016 a 0,068) | 0,006 (-0,010 a 0,024) | 0,102 (0,065 a 0,146) | -0,007 (-0,033 a +0,018) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según el modelo | Revisiones de validación | 234 / 44 | 0,887 (0,845 a 0,927) | 0,067 (0,029 a 0,109) | 0,013 (-0,009 a 0,040) | 0,127 (0,070 a 0,192) | -0,029 (-0,068 a +0,009) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según el modelo | Revisiones del conjunto final | 343 / 56 | 0,895 (0,855 a 0,932) | 0,018 (-0,011 a 0,056) | 0,002 (-0,019 a 0,025) | 0,080 (0,032 a 0,135) | +0,008 (-0,025 a +0,039) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según lo publicado | Ambos conjuntos | 577 / 105 | 0,843 (0,803 a 0,880) | 0,030 (-0,001 a 0,061) | 0,006 (-0,012 a 0,025) | 0,099 (0,061 a 0,143) | -0,016 (-0,044 a +0,012) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según lo publicado | Revisiones de validación | 234 / 46 | 0,843 (0,776 a 0,900) | 0,050 (-0,003 a 0,098) | 0,010 (-0,015 a 0,036) | 0,117 (0,050 a 0,186) | -0,037 (-0,077 a +0,003) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según lo publicado | Revisiones del conjunto final | 343 / 59 | 0,845 (0,787 a 0,895) | 0,014 (-0,018 a 0,056) | 0,003 (-0,020 a 0,029) | 0,083 (0,037 a 0,138) | -0,001 (-0,039 a +0,031) |

En las revisiones de validación, el error por deciles del análisis principal, con el desenlace según el modelo, fue 0,045 (modelo logístico 0,032, bosque 0,064); con los dos conjuntos juntos fue 0,024.

**Pares de versiones publicadas ambas después de 2019** (91 pares de 77 revisiones de validación y del conjunto final):

| Qué ocurrió con el par | Revisiones del conjunto final | Revisiones de validación |
|---|---|---|
| Una versión sin metanálisis de intervenciones | 4 | 1 |
| Análisis emparejados, ninguno con un estudio nuevo utilizable | 8 | 11 |
| Dieron casos | 14 | 15 |
| Archivo no obtenido o versión no reconocida | 11 | 8 |
| Ningún análisis emparejado | 9 | 10 |

**Tabla S6. Pares de versiones publicadas ambas después de 2019: los cuatro análisis y ambos desenlaces.**

| Análisis | Desenlace | Revisiones | Casos / cambios | AUC, cálculo (IC del 95 %) | Diferencia con el logístico | Diferencia con el bosque | Diferencia con el método publicado | Predicho menos observado (IC del 95 %) |
|---|---|---|---|---|---|---|---|---|
| REML, árbol de decisión (principal) | Según el modelo | Ambos conjuntos | 145 / 25 | 0,883 (0,749 a 0,967) | -0,027 (-0,116 a 0,052) | 0,019 (-0,037 a 0,074) | 0,013 (-0,073 a 0,083) | -0,029 (-0,085 a +0,018) |
| REML, árbol de decisión (principal) | Según lo publicado | Ambos conjuntos | 145 / 29 | 0,854 (0,732 a 0,946) | -0,041 (-0,118 a 0,034) | 0,000 (-0,056 a 0,057) | 0,016 (-0,053 a 0,088) | -0,056 (-0,156 a +0,017) |
| REML, tipo Wald | Según el modelo | Ambos conjuntos | 145 / 24 | 0,853 (0,696 a 0,939) | -0,002 (-0,059 a 0,065) | 0,026 (-0,022 a 0,083) | 0,043 (-0,004 a 0,105) | -0,037 (-0,124 a +0,040) |
| REML, tipo Wald | Según lo publicado | Ambos conjuntos | 145 / 26 | 0,831 (0,679 a 0,931) | 0,016 (-0,052 a 0,078) | -0,002 (-0,066 a 0,072) | 0,035 (-0,005 a 0,104) | -0,050 (-0,163 a +0,042) |
| REML, HKSJ en todos los análisis | Según el modelo | Ambos conjuntos | 145 / 20 | 0,883 (0,725 a 0,958) | -0,021 (-0,143 a 0,078) | 0,018 (-0,057 a 0,104) | 0,017 (-0,067 a 0,091) | +0,000 (-0,064 a +0,054) |
| REML, HKSJ en todos los análisis | Según lo publicado | Ambos conjuntos | 145 / 28 | 0,859 (0,752 a 0,940) | -0,022 (-0,111 a 0,059) | -0,002 (-0,067 a 0,052) | 0,018 (-0,043 a 0,071) | -0,055 (-0,155 a +0,019) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según el modelo | Ambos conjuntos | 145 / 23 | 0,883 (0,750 a 0,961) | -0,001 (-0,096 a 0,086) | 0,010 (-0,061 a 0,079) | 0,049 (-0,031 a 0,129) | -0,018 (-0,079 a +0,042) |
| DerSimonian-Laird, HKSJ en todos los análisis | Según lo publicado | Ambos conjuntos | 145 / 30 | 0,836 (0,699 a 0,930) | -0,032 (-0,131 a 0,047) | -0,009 (-0,073 a 0,047) | 0,022 (-0,052 a 0,076) | -0,066 (-0,169 a +0,012) |

Para el análisis principal, con el desenlace según el modelo, la media de la frecuencia predicha menos la observada fue -0,014 (-0,071 a +0,036) para las ganancias de significación (89 casos) y -0,052 (-0,209 a +0,072) para las pérdidas (56 casos); las puntuaciones de Brier fueron 0,0997 para el cálculo, 0,0980 para el modelo logístico y 0,1040 para el bosque; el error por deciles fue 0,040 (modelo logístico 0,061, bosque 0,054).

## S8. Lo que el árbol de decisión hace con los resultados publicados: revisiones de validación y de desarrollo

**Revisiones de validación.**

| Estudios | Metanálisis | Significativos, análisis de RevMan 5 | Significativos, árbol de decisión | Perdidos con el árbol (de los significativos) | Ganados con el árbol (de los no significativos) | Perdidos con REML y HKSJ en todos los análisis | Perdidos con REML y Wald |
|---|---|---|---|---|---|---|---|
| 2 | 3.435 | 25,3 % | 25,3 % | 0,0 % | 0,0 % | 74,1 % | 0,0 % |
| 3 | 1.865 | 29,5 % | 18,7 % | 37,9 % | 0,5 % | 55,0 % | 4,2 % |
| 4 | 1.038 | 33,9 % | 24,9 % | 28,1 % | 0,7 % | 37,8 % | 3,1 % |
| 5 | 661 | 39,3 % | 30,4 % | 23,1 % | 0,2 % | 27,3 % | 4,6 % |
| 6 a 9 | 1.105 | 46,2 % | 36,1 % | 22,7 % | 0,8 % | 24,5 % | 6,3 % |
| 10 a 19 | 675 | 53,3 % | 49,2 % | 9,4 % | 1,9 % | 9,4 % | 2,5 % |
| 20 o más | 170 | 71,2 % | 68,8 % | 3,3 % | 0,0 % | 3,3 % | 2,5 % |
| Todos | 8.949 | 33,8 % | 28,2 % | 17,3 % | 0,4 % | 43,5 % | 3,0 % |
| Tres o más | 5.514 | 39,1 % | 30,0 % | 24,2 % | 0,7 % | 31,1 % | 4,2 % |
| Tres o más, desenlaces binarios | 3.638 | 36,6 % | 29,6 % | 20,4 % | 0,7 % | 27,8 % | 3,5 % |
| Tres o más, otros desenlaces | 1.876 | 43,9 % | 30,9 % | 30,5 % | 0,7 % | 36,5 % | 5,3 % |

La estimación REML fue mayor que cero en el 50,5 % de todos estos metanálisis y en el 56,8 % de los que tienen tres o más estudios.

**Revisiones de desarrollo (vistas antes del registro).**

| Estudios | Metanálisis | Significativos, análisis de RevMan 5 | Significativos, árbol de decisión | Perdidos con el árbol (de los significativos) | Ganados con el árbol (de los no significativos) | Perdidos con REML y HKSJ en todos los análisis | Perdidos con REML y Wald |
|---|---|---|---|---|---|---|---|
| 2 | 8.954 | 23,3 % | 23,3 % | 0,0 % | 0,0 % | 76,6 % | 0,0 % |
| 3 | 4.397 | 27,7 % | 18,8 % | 34,0 % | 0,8 % | 53,9 % | 3,1 % |
| 4 | 2.743 | 31,6 % | 21,9 % | 32,1 % | 0,7 % | 41,2 % | 4,7 % |
| 5 | 1.705 | 35,5 % | 25,9 % | 27,8 % | 0,5 % | 33,4 % | 4,5 % |
| 6 a 9 | 3.060 | 42,9 % | 34,8 % | 19,7 % | 0,5 % | 21,8 % | 4,7 % |
| 10 a 19 | 1.565 | 56,6 % | 51,6 % | 9,8 % | 1,3 % | 10,6 % | 3,0 % |
| 20 o más | 424 | 63,0 % | 61,6 % | 3,7 % | 2,5 % | 3,7 % | 1,9 % |
| Todos | 22.848 | 31,7 % | 26,7 % | 16,8 % | 0,4 % | 44,3 % | 2,8 % |
| Tres o más | 13.894 | 37,1 % | 28,8 % | 23,6 % | 0,7 % | 31,2 % | 3,9 % |
| Tres o más, desenlaces binarios | 9.474 | 33,2 % | 27,5 % | 19,0 % | 0,8 % | 27,3 % | 2,1 % |
| Tres o más, otros desenlaces | 4.420 | 45,5 % | 31,8 % | 30,9 % | 0,5 % | 37,2 % | 6,6 % |

La estimación REML fue mayor que cero en el 49,2 % de todos estos metanálisis y en el 55,3 % de los que tienen tres o más estudios.
