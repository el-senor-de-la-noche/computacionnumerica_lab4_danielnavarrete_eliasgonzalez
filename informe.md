# Informe — Laboratorio 4, Cálculo Numérico
**Sistema frontal de junio 2023 en el Maule**

Estudiantes: Daniel Navarrete y Elias Gonzalez · Sección 2 · Profesor: Juan Cabezas Contardo

Todos los resultados provienen de los scripts de `src/` (4 decimales). Tiempo en la Tabla 1: horas desde las 00:00 del 22 de junio; en la Tabla 2: días desde el 22 de junio.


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



## Pregunta 2 — Peak de la crecida (Vandermonde y Lagrange)


## Pregunta 3 — Tasas de variación


## Pregunta 4 — Volumen evacuado (Newton-Cotes por tramos)


## Pregunta 5 — Volúmenes llovidos y análisis crítico


## Prompts utilizados