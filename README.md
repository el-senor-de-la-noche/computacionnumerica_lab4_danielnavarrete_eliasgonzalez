# Laboratorio 4 — Cálculo Numérico: sistema frontal de junio 2023 en el Maule

- **Estudiantes:** Daniel Navarrete y Elias Gonzalez
- **Sección:** 2
- **Profesor:** Juan Cabezas Contardo

## 1. Descripción del problema y de los datos

Entre el 22 y el 26 de junio de 2023 un sistema frontal con río atmosférico dejó lluvias intensas en la zona centro-sur de Chile. Se aplican interpolación y diferenciación e integración numérica a dos registros de ese evento:

- **Tabla 1 (`data/lluvia_talca.csv`):** lluvia acumulada P(t) en Talca [mm], cada 3 h desde las 00:00 del 22 de junio (t en horas). Falta el dato de t = 48 h (sensor caído). Fuente: reanálisis ERA5 vía Open-Meteo (estimación de modelo, no estación DMC).
- **Tabla 2 (`data/caudal_maule.csv`):** caudal medio diario Q(t) del río Maule cerca de Constitución [m³/s], del 15 de junio al 15 de julio (t en días desde el 22 de junio). Fuente: GloFAS vía Open-Meteo, fechas en GMT.

Los métodos (diferencias divididas, Vandermonde, Lagrange, fórmulas de 3 puntos y Newton-Cotes) están implementados a mano en `src/`.


## 2. Estructura del repositorio




## 3. Cómo ejecutar


## 4. Herramientas de IA utilizadas