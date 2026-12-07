# Informe — Laboratorio 4, Cálculo Numérico
**Sistema frontal de junio 2023 en el Maule**

Estudiantes: Daniel Navarrete y Elias Gonzalez · Sección 2 · Profesor: Juan Cabezas Contardo

Todos los resultados provienen de los scripts de `src/` (4 decimales). Tiempo en la Tabla 1: horas desde las 00:00 del 22 de junio; en la Tabla 2: días desde el 22 de junio.

---

## Pregunta 1 — Recuperar el dato perdido (Newton)

### 1.1 Tabla de diferencias divididas (nodos 39, 42, 45, 51, 54)

| i | xᵢ [h] | f[xᵢ] [mm] | orden 1 | orden 2 | orden 3 | orden 4 |
|---|---|---|---|---|---|---|
| 0 | 39 | 74,4000 | 0,9000 | −0,0778 | 0,0213 | −0,0024 |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | −0,0145 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51 | 90,6000 | 2,0667 | | | |
| 4 | 54 | 96,8000 | | | | |

Fórmula: f[xᵢ,…,xᵢ₊ₖ] = (f[xᵢ₊₁,…,xᵢ₊ₖ] − f[xᵢ,…,xᵢ₊ₖ₋₁]) / (xᵢ₊ₖ − xᵢ). Ejemplo: f[39,42] = (77,1 − 74,4)/(42 − 39) = 0,9000 mm/h.


**Interpretación:** los nodos no son equiespaciados, hay saltos de 3 y 6 h, por eso se dividen por la distancia real entre nodos y no por h, ademas las diferencias de orden alto son muy pequeñas: la lluvia acumulada es casi suave en esta ventana.

### 1.2 Elección de la fórmula y P(48)

|t − x₀| = |48 − 39| = 9 h y |t − x₄| = |48 − 54| = 6 h, así que t = 48 está **más cerca de x₄ = 54**: corresponde la fórmula **regresiva**:

N(t) = f[x₄] + f[x₃,x₄](t−x₄) + f[x₂,x₃,x₄](t−x₄)(t−x₃) + f[x₁,…,x₄](t−x₄)(t−x₃)(t−x₂) + f[x₀,…,x₄](t−x₄)(t−x₃)(t−x₂)(t−x₁)

Reemplazomos en t = 48:

N(48) = 96,8 + 2,0667·(−6) + 0,0037·(−6)(−3) + (−0,0145)·(−6)(−3)(3) + (−0,0024)·(−6)(−3)(3)(6)
= 96,8 − 12,4000 + 0,0667 − 0,7833 − 0,7733 = **82,9100 mm**

**¿Cambia con la otra fórmula?** No, debido a la unicidad, por 5 nodos pasa un único polinomio de grado ≤ 4; la fórmula progresiva da 74,4 + 8,1 − 4,2 + 3,45 + 1,16 = 82,9100 mm (diferencia numérica ~10⁻¹⁴ mm). La elección solo cambia la comodidad: la regresiva usa factores (t − xᵢ) más pequeños cerca de x₄ y acumula menos error de redondeo.

**Interpretación:** se estima que a las 00:00 del 24 de junio llevaban acumulados 82,9100 mm.

### 1.3 Estimación del error con el nodo t = 57

Con x₅ = 57 (P = 102,2 mm) la diferencia dividida de orden 5 es f[x₀,…,x₅] = 1,7147·10⁻⁴ (aparece como 0,0002 al redondear a 4 decimales).

Error estimado ≈ f[x₀,…,x₅]·(t−x₀)(t−x₁)(t−x₂)(t−x₃)(t−x₄)
= 1,7147·10⁻⁴ · (9)(6)(3)(−3)(−6) = 1,7147·10⁻⁴ · 2916 = **+0,5000 mm**

**Interpretación:** el término predice que el valor verdadero estaría ≈ 0,5 mm *por encima* de N(48), es decir, cerca de 83,41 mm.

### 1.4 Error real

- Error real (real − estimado) = 82,4 − 82,9100 = −0,5100 mm
- Error absoluto = 0,5100 mm
- Error relativo = 0,5100 / 82,4 = **0,6189 %**

**Comparación:** la magnitud coincide casi exacto (0,5100 vs 0,5000 mm; razón −1,02), pero el **signo es opuesto**: el estimador anticipaba que el real sería mayor y fue menor.

**Hipótesis que no se cumple:** la fórmula del error supone que f es suficientemente derivable (f⁽ⁿ⁺¹⁾ continua y acotada, aproximadamente constante en el intervalo). La lluvia acumulada es un fenómeno por ráfagas: la intensidad cambia bruscamente entre lecturas (p. ej. 45 → 51 h sube 2,03 mm/h y 42 → 45 h solo 0,43 mm/h), así que las derivadas de orden alto no son pequeñas ni estables. Además el término de orden 5 usa un solo nodo extra, que es una aproximación gruesa de f⁽⁵⁾(ξ)/5!; que acierte en magnitud pero no en signo es consistente con esto. Todos los errores son del orden de 0,5 mm sobre ~83 mm (< 1 %), pero ese signo no es confiable.

---

## Pregunta 2 — Peak de la crecida (Vandermonde y Lagrange)

### 2.1 Sistema de Vandermonde (nodos 0, 1, 2, 3)

P₃(t) = a₃t³ + a₂t² + a₁t + a₀, con AX = B:

| t³ | t² | t | 1 | | Q(t) [m³/s] |
|---|---|---|---|---|---|
| 0 | 0 | 0 | 1 | | 1.072,99 |
| 1 | 1 | 1 | 1 | | 3.442,50 |
| 8 | 4 | 2 | 1 | | 5.481,77 |
| 27 | 9 | 3 | 1 | | 5.210,95 |

Solución: a₃ = −329,9750; a₂ = 824,8050; a₁ = 1.874,6800; a₀ = 1.072,9900

**P₃(t) = −329,9750 t³ + 824,8050 t² + 1.874,6800 t + 1.072,9900** [m³/s]

**Interpretación:** a₀ = Q(0) porque en t = 0 solo queda el término independiente; el coeficiente cúbico negativo hace que la curva suba y luego baje, como un hidrograma.

### 2.2 Forma de Lagrange y verificación en t = 2,5

P₃(t) = Σ Qᵢ·Lᵢ(t), con Lᵢ(t) = Π_{j≠i} (t − tⱼ)/(tᵢ − tⱼ).

Pesos en t = 2,5: L₀ = 0,0625; L₁ = −0,3125; L₂ = 0,9375; L₃ = 0,3125 (suman 1).

P₃(2,5) = 1.072,99·0,0625 + 3.442,50·(−0,3125) + 5.481,77·0,9375 + 5.210,95·0,3125
= 67,0619 − 1.075,7813 + 5.139,1594 + 1.628,4219 = **5.758,8619 m³/s**

Vandermonde: −329,9750·15,625 + 824,8050·6,25 + 1.874,6800·2,5 + 1.072,99 = **5.758,8619 m³/s**. Ambas formas coinciden (diferencia ~10⁻¹² m³/s).

**Interpretación:** son el mismo polinomio escrito en bases distintas; Lagrange evita resolver el sistema, Vandermonde entrega los coeficientes para derivar.

### 2.3 Peak con grado 3

P₃′(t) = −989,9250 t² + 1.649,6100 t + 1.874,6800 = 0

Discriminante = 1.649,6100² − 4(−989,9250)(1.874,6800) = 10.144.383,5481 → √ = 3.185,0249

t = (−1.649,6100 ± 3.185,0249) / (2·(−989,9250)) → t₁ = −0,7755 d; **t₂ = 2,4419 d**

**Raíz elegida:** t₂, porque está dentro del rango de los datos [0, 3] y P₃″(t₂) = −3.185,0249 < 0 (máximo). t₁ = −0,7755 es anterior al temporal (antes del 22 de junio) y es un mínimo (P₃″ > 0): solo es artefacto del polinomio.

- **t\* = 2,4419 días** → 0,4419·24 ≈ 10,6 h → **24 de junio de 2023, ≈ 10:36 GMT** (≈ 06:36 hora de Chile continental en invierno, UTC−4).
- **Q_max = P₃(t\*) = 5.764,2986 m³/s**

**Interpretación:** el peak se estima en la mañana del 24 de junio y es ~5 % mayor que el mayor promedio diario de la tabla (5.481,77 m³/s del 24 jun), lo que tiene sentido: un máximo instantáneo supera al promedio del día.

### 2.4 Grado 2 con S = {1, 2, 3}

P₂(t) = −1.155,0450 t² + 5.504,4050 t − 906,8600; P₂′(t) = 0 → t = 5.504,4050 / (2·1.155,0450) = **2,3828 d** → **24 de junio, ≈ 09:11 GMT**; Q_max = P₂(t\*) = **5.650,9958 m³/s**.

| Polinomio | t\* [d] | Fecha y hora (GMT) | Q_max [m³/s] | Tipo |
|---|---|---|---|---|
| Grado 3, S = {0,1,2,3} | 2,4419 | 24-06-2023 10:36 | 5.764,2986 | interpolación |
| Grado 2, S = {1,2,3} | 2,3828 | 24-06-2023 09:11 | 5.650,9958 | interpolación |

Diferencias: 0,0592 d ≈ 1,42 h en el instante y 113,3027 m³/s en el caudal (≈ 2 %).

**Interpolación o extrapolación:** ambos son **interpolación**, porque t\* queda dentro del rango de sus nodos ([0, 3] y [1, 3] respectivamente). El de grado 2 está más cerca del borde de su intervalo y usa menos información, por eso lo consideramos menos fiable.

---

## Pregunta 3 — Tasas de variación

### 3.1 P′(t) con diferencia central de 3 puntos, h = 3 h

Fórmula: P′(t) ≈ [P(t+h) − P(t−h)] / (2h)

| t [h] | P(t+h) [mm] | P(t−h) [mm] | P′(t) [mm/h] |
|---|---|---|---|
| 6 | 23,6 | 1,4 | 3,7000 |
| 18 | 53,0 | 36,7 | 2,7167 |
| 30 | 70,7 | 55,8 | 2,4833 |
| 54 | 102,2 | 90,6 | 1,9333 |
| 78 | 149,7 | 122,7 | 4,5000 |

Ejemplo: P′(78) = (149,7 − 122,7)/(2·3) = 4,5000 mm/h.

**Interpretación:** la lluvia fue más intensa en **t = 78 h (25 de junio, 06:00)** con 4,5000 mm/h, mientras que el resto del evento estuvo entre 1,9 y 3,7 mm/h.

### 3.2 P′(78) con h = 1 h

P′(78) ≈ [P(79) − P(77)]/(2·1) = (148,7 − 141,5)/2 = **3,6000 mm/h** (con h = 3 h: 4,5000 mm/h; diferencia 0,9000 mm/h).

**Cuál representa mejor:** el de **h = 1 h**. El error de truncamiento de la fórmula central es O(h²) y depende de P‴, que aquí es grande porque la lluvia se concentra en ráfagas: entre 75 y 78 h cayeron 25,5 mm pero entre 78 y 81 h solo 1,5 mm, con h = 3 h el resultado promedia una ventana de 6 h (75–81 h) que incluye el momento más intenso y lo contamina; con h = 1 h la ventana es de 2 h y es más local. Contra: con pasos tan pequeños los datos se vuelven más sensibles al redondeo, pero aquí los datos tienen 1 decimal y 3,6000 vs 4,5000 mm/h es una diferencia real, no de redondeo.

### 3.3 Intensidad máxima sobre Talca

4,5000 mm/h = 0,0045 m/h; Superficie = 232 km² = 232·10⁶ m²

Volumen por hora = 0,0045 m/h · 232.000.000 m² = **1.044.000 m³/h** (≈ 290 m³/s)

**Interpretación:** en el momento más intenso caían unos 290 m³/s de agua sobre la comuna. Si se usara el valor de h = 1 h (3,6 mm/h) serían 835.200 m³/h.

### 3.4 Q′(t) del río Maule, h = 1 día

Fórmula: Q′(t) ≈ [Q(t+1) − Q(t−1)] / 2

| t [días] | Fecha | Q(t+1) [m³/s] | Q(t−1) [m³/s] | Q′(t) [(m³/s)/día] |
|---|---|---|---|---|
| 1 | 23 jun | 5.481,77 | 1.072,99 | 2.204,3900 |
| 2 | 24 jun | 5.210,95 | 3.442,50 | 884,2250 |
| 3 | 25 jun | 3.530,83 | 5.481,77 | −975,4700 |
| 4 | 26 jun | 2.414,46 | 5.210,95 | −1.398,2450 |
| 5 | 27 jun | 1.980,53 | 3.530,83 | −775,1500 |
| 6 | 28 jun | 1.658,59 | 2.414,46 | −377,9350 |
| 7 | 29 jun | 1.457,81 | 1.980,53 | −261,3600 |

- **Subió más rápido:** t = 1 (23 de junio), +2.204,3900 (m³/s)/día.
- **Bajó más rápido:** t = 4 (26 de junio), −1.398,2450 (m³/s)/día.
- **Cambio de signo:** entre t = 2 y t = 3 (24 → 25 de junio), de +884,2250 a −975,4700.

**Relación con el peak de la Pregunta 2:** el máximo de Q ocurre donde Q′ = 0, y por tanto entre t = 2 y t = 3. Interpolando linealmente Q′ entre esos días, el cero queda en t ≈ 2 + 884,2250/(884,2250 + 975,4700) = 2,4755 d, muy cerca del t\* = 2,4419 d obtenido con el polinomio (≈ 0,8 h de diferencia). Las dos vías independientes coinciden en que el peak fue el 24 de junio.

---

## Pregunta 4 — Volumen evacuado (Newton-Cotes por tramos)

V = ∫₀¹² Q(t) dt, h = 1 día = 86.400 s, nodos Q₀,…,Q₁₂ de la Tabla 2. 1 Mm³ = 10⁶ m³.

Sumas auxiliares: Q₀ + Q₁₂ = 2.561,35; ΣQ₁…Q₁₁ = 29.416,72; Σ impares (Q₁,Q₃,…,Q₁₁) = 15.589,57; Σ pares interiores (Q₂,…,Q₁₀) = 13.827,15 (todo en m³/s).

### 4.1 Trapecio (12 tramos)
V = h·[(Q₀ + Q₁₂)/2 + ΣQ₁…Q₁₁] = 86.400·[1.280,675 + 29.416,72] = 86.400·30.697,395 = 2,6523·10⁹ m³ = **2.652,2549 Mm³**

### 4.2 Simpson 1/3 (6 bloques de 2 tramos)
V = (h/3)·[Q₀ + Q₁₂ + 4·Σimpares + 2·Σpares] = 28.800·[2.561,35 + 4·15.589,57 + 2·13.827,15] = 28.800·92.573,93 = 2,6661·10⁹ m³ = **2.666,1292 Mm³**

| Bloque | [0,2] | [2,4] | [4,6] | [6,8] | [8,10] | [10,12] |
|---|---|---|---|---|---|---|
| Aporte [Mm³] | 585,3531 | 859,8643 | 436,8730 | 290,0938 | 234,7724 | 259,1726 |

### 4.3 Simpson 3/8 (4 bloques de 3 tramos)
Cada bloque: (3h/8)·(Qₐ + 3Qₐ₊₁ + 3Qₐ₊₂ + Qₐ₊₃) con 3h/8 = 32.400 s. Ej. [0,3]: 32.400·(1.072,99 + 3·3.442,50 + 3·5.481,77 + 5.210,95) = 32.400·33.056,75 = 1.071,0387 Mm³.

| Bloque | [0,3] | [3,6] | [6,9] | [9,12] |
|---|---|---|---|---|
| Aporte [Mm³] | 1.071,0387 | 810,8861 | 410,1574 | 374,1325 |

V = **2.666,2148 Mm³**

### 4.4 Newton-Cotes cerrada n = 4 (Boole, 3 bloques de 4 tramos)
Cada bloque: (2h/45)·(7Qₐ + 32Qₐ₊₁ + 12Qₐ₊₂ + 32Qₐ₊₃ + 7Qₐ₊₄) con 2h/45 = 3.840 s. Ej. [0,4]: 3.840·(7·1.072,99 + 32·3.442,50 + 12·5.481,77 + 32·5.210,95 + 7·3.530,83) = 3.840·374.918,38 = 1.439,6866 Mm³.

| Bloque | [0,4] | [4,8] | [8,12] |
|---|---|---|---|
| Aporte [Mm³] | 1.439,6866 | 725,8538 | 494,4228 |

V = **2.659,9633 Mm³**

### Resumen

| Regla | Volumen [Mm³] | Dif. vs Simpson 1/3 |
|---|---|---|
| Trapecio | 2.652,2549 | −0,52 % |
| Simpson 1/3 | 2.666,1292 | — |
| Simpson 3/8 | 2.666,2148 | +0,003 % |
| Newton-Cotes n = 4 | 2.659,9633 | −0,23 % |

**Interpretación:** las cuatro reglas dan ≈ 2.650–2.666 Mm³ (diferencia máxima 0,5 %). El trapecio queda por debajo porque aproxima por rectas una curva cóncava en el peak.

### 4.5 Exceso sobre el caudal base

- V_base = 268,15 m³/s · 12 · 86.400 s = 278,0179 Mm³
- Exceso = 2.666,1292 − 278,0179 = **2.388,1113 Mm³**
- Capacidad de Colbún = 1.544 Mm³ → 2.388,1113 / 1.544 = **154,6704 %**

**Interpretación:** el agua extra que llevó el Maule en 12 días equivale a ~1,5 veces el embalse Colbún lleno.

---

## Pregunta 5 — Volúmenes llovidos y análisis crítico

### 5.1 Volumen sobre Talca
P(96) = 155,8 mm = 0,1558 m; Área = 232 km² = 2,32·10⁸ m²

V = 0,1558 m · 232.000.000 m² = **36.145.600 m³** → 36.145.600 / 2.500 = **14.458,24 piscinas olímpicas**

**Interpretación:** unas 14.458 piscinas olímpicas cayeron sobre la comuna en 4 días.

### 5.2 Lluvia diaria (23 y 24 de junio)

Lluvia del 23 = P(48) − P(24); lluvia del 24 = P(72) − P(48), con P(24) = 54,6 y P(72) = 114,8 mm.

| P(48) usado | P(48) [mm] | 23-jun [mm] | 24-jun [mm] |
|---|---|---|---|
| Estimado (Preg. 1) | 82,9100 | 28,3100 | 31,8900 |
| Real | 82,4000 | 27,8000 | 32,4000 |
| Cambio (real − estimado) | −0,5100 | −0,5100 | +0,5100 |

**Interpretación:** el error de P(48) pasa con signo contrario a cada día (lo que sobra a uno falta al otro) y se cancela en el total de 2 días (60,2000 mm en ambos casos).

### 5.3 Teorema Fundamental del Cálculo

Como i(t) = P′(t), el Teorema Fundamental dice ∫₀⁹⁶ i(t) dt = ∫₀⁹⁶ P′(t) dt = P(96) − P(0) = 155,8 − 0 = 155,8 mm. Numéricamente, la suma de i·Δt con las intensidades medias de cada tramo de 3 h también da 155,8000 mm (verificado en `p5_volumenes.py`).

**Relación con P3 y P4:** en la Pregunta 3 derivamos (P → i = P′, Q → Q′); en la Pregunta 4 integramos (Q → V). Derivar e integrar son operaciones inversas: integrar la intensidad devuelve la lluvia acumulada, y el volumen del río es la acumulación del caudal, igual que P es la acumulación de i, además, el volumen de 5.1 (36,1 Mm³) es mucho menor que el que evacuó el Maule (≈ 2.666 Mm³) porque el río drena una cuenca mucho más grande que la comuna de Talca, y no solo recibe lluvia sino también deshielo y aportes de la cordillera.

### 5.4 ¿Qué volumen de la Pregunta 4 es más confiable?

Nos parece más confiable **Simpson 1/3 (2.666,1292 Mm³)**, es de orden O(h⁴) y el trapecio solo O(h²), y por eso subestima ~0,5 % en un hidrograma con un peak marcado. Simpson 3/8 (mismo orden) coincide con él a 0,003 %, lo que respalda el valor. Boole es teóricamente de mayor orden, pero necesita derivadas de orden 6 pequeñas, y el hidrograma sube de 268 a 5.482 m³/s en tres días, así que esa mejora no se cumple aquí (da −0,23 %), además la Tabla 2 son promedios diarios modelados, no mediciones instantáneas, por lo que la incertidumbre de los datos (≈ 0,5 % o más) es comparable a la diferencia entre reglas: no tiene sentido buscar más precisión que esa.

## Prompts utilizados

Durante el desarrollo del laboratorio se utilizaron herramientas de inteligencia artificial como apoyo para comprender algunos procedimientos y revisar la redacción y organizar la documentación. En cuanto a la resolución de los ejercicios, se recurrió a estas herramientas únicamente en las Preguntas 2 y 4. Las demás preguntas fueron desarrolladas sin asistencia de IA.

Las respuestas obtenidas fueron revisadas y contrastadas con los cálculos propios y la ejecución de los programas.

| N.º | Pregunta e inciso | Herramienta y modelo | Prompt (textual o reconstruido) | Qué se usó de la respuesta | Cómo se verificó |
|---|---|---|---|---|---|
| 1 | Pregunta 1 | No se utilizó IA | — | — | — |
| 2 | Pregunta 2 | Claude (Anthropic) | ¿como debo resolver la pregunta 2 utilizando los metodos de Vandermonde y Lagrange? explica el procedimiento para construir el polinomio, verificarlo y encontrar el peak de la crecida mediante su derivada, tambien ¿que resultados deberia esperar? | Se utilizó la explicación del procedimiento para construir el sistema de Vandermonde, verificar el polinomio mediante Lagrange y calcular el máximo a partir de la derivada. | Se evaluaron ambas expresiones en t = 2,5 para comprobar que coincidieran. También se revisaron las raíces de la derivada y la segunda derivada para identificar el máximo dentro del intervalo de los datos. |
| 3 | Pregunta 3 | No se utilizó IA | — | — | — |
| 4 | Pregunta 4 | Claude (Anthropic) | hola otra vez, ¿podrias explicarme esta seccion del trabajo, pregunta 4? no logro entender como desarrollarla, podrias realizar un paso a paso porfavor | Se utilizó la explicación paso a paso para comprender la aplicación de las reglas de integración numérica y el desarrollo de los cálculos. | Se revisaron las fórmulas y los resultados obtenidos mediante los scripts, comprobando las operaciones y las conversiones de unidades. |
| 5 | Pregunta 5 | No se utilizó IA | — | — | — |
| 6 | Revisión del informe y README | Gemini (Google) | Buenas, estoy haciendo un laboratorio de computacion numerica, podrias revisar la ortografia de los siguientes archivos porfavor, son el informe y el readme | Se utilizaron sugerencias para mejorar la ortografía, la redacción y la claridad de algunos apartados. | Se revisaron las sugerencias y se corrigieron los errores detectados, contrastando la información con los resultados obtenidos mediante los programas. |
| 7 | Revisión de comentarios del código | Gemini (Google) | te enviare el código de mi trabajo, porfa, revisa los comentarios y comenta si hay que realizar algun cambio o si estos se llegan a comprender | Se utilizaron sugerencias para hacer los comentarios más claros y ordenados, manteniendo su relación con el funcionamiento del código. | Se revisaron los comentarios modificados y se comprobó que describieran correctamente las instrucciones del código. |


