# Laboratorio 4 — Cálculo Numérico: sistema frontal de junio 2023 en el Maule

- **Estudiantes:** Daniel Navarrete y Elias González
- **Sección:** 2
- **Profesor:** Juan Cabezas Contardo

## 1. Descripción del problema y de los datos

Entre el 22 y el 26 de junio de 2023 un sistema frontal con río atmosférico dejó lluvias intensas en la zona centro-sur de Chile. Se aplican interpolación y diferenciación e integración numérica a dos registros de ese evento:

- **Tabla 1 (`data/lluvia_talca.csv`):** lluvia acumulada P(t) en Talca [mm], cada 3 h desde las 00:00 del 22 de junio (t en horas). Falta el dato de t = 48 h (sensor caído). Fuente: reanálisis ERA5 vía Open-Meteo (estimación de modelo, no estación DMC).
- **Tabla 2 (`data/caudal_maule.csv`):** caudal medio diario Q(t) del río Maule cerca de Constitución [m³/s], del 15 de junio al 15 de julio (t en días desde el 22 de junio). Fuente: GloFAS vía Open-Meteo, fechas en GMT.

Los métodos (diferencias divididas, Vandermonde, Lagrange, fórmulas de 3 puntos y Newton-Cotes) están implementados a mano en `src/`.


## 2. Estructura del repositorio

```
computacionnumerica_lab4_NOMBRE/
├── README.md
├── informe.md              # respuestas por pregunta + Prompts utilizados
├── requirements.txt
├── .gitignore
├── data/
│   ├── lluvia_talca.csv
│   └── caudal_maule.csv
├── src/
│   ├── p1_newton.py
│   ├── p2_vandermonde_lagrange.py
│   ├── p3_derivacion.py
│   ├── p4_integracion.py
│   └── p5_volumenes.py
└── results/                # tablas (.md/.csv) y gráficos (.png) generados
```

## 3. Cómo ejecutar
Requiere tener **Python 3.10 o superior**.

```bash
# entorno virtual
python -m venv .venv
source .venv/bin/activate       

# dependencias
pip install -r requirements.txt

# un comando por pregunta (desde la raíz del repositorio)
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```
Cada uno de los script imprime sus resultados por consola y escribe las tablas y gráficos en `results/`.

## 4. Herramientas de IA utilizadas

- Claude(Anthropic): Se utilizó como apoyo para comprender y desarrollar los procedimientos de las preguntas 2 y 4.
- Gemini (Google): Se utilizó como apoyo para revisar la redacción del informe, mejorar la claridad de algunas explicaciones y ordenar algunos comentarios del código.


Las herramientas de IA se utilizaron como apoyo, mientras que los cálculos y resultados fueron revisados mediante la ejecución de los programas.