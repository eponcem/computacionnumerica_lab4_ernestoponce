# Evaluación Cálculo Numérico  Sistema frontal de junio 2023 en el Maule (Laboratorio 4)

- **Estudiante:** Ernesto Ponce
- **Sección:** 2
- **Asignatura:** Computación / Cálculo Numérico (Temas 4 y 5: Interpolación, Diferenciación e Integración Numérica)

---

## 1. Descripción del problema y de los datos

Entre el 22 y el 26 de junio de 2023 un sistema frontal asociado a un río atmosférico descargó lluvias intensas sobre la zona centro-sur de Chile, provocando una crecida histórica del río Maule y la evacuación de cerca de 1.800 personas en Constitución. Este laboratorio aplica métodos numéricos implementados desde cero (interpolación de Newton con diferencias divididas, sistema de Vandermonde, forma de Lagrange, diferenciación central de 3 puntos e integración cerrada de Newton-Cotes por bloques) sobre dos registros reales del evento:

- **`data/lluvia_talca.csv` (Tabla 1):** lluvia acumulada $P(t)$ en $\text{mm}$ para Talca (modelo ERA5, Open-Meteo) registrada cada $3\text{ h}$ desde las 00:00 del 22 de junio ($t = 0\text{ h}$) hasta las 00:00 del 26 de junio ($t = 96\text{ h}$), con 33 lecturas y un dato faltante por falla del sensor en $t = 48\text{ h}$ (24 de junio a las 00:00 h). Se cuenta además con lecturas horarias adicionales $P(77) = 141,5\text{ mm}$ y $P(79) = 148,7\text{ mm}$, y la superficie comunal de Talca ($232\text{ km}^2$).
- **`data/caudal_maule.csv` (Tabla 2):** caudal medio diario $Q(t)$ en $\text{m}^3/\text{s}$ del río Maule cerca de Constitución (modelo GloFAS, Open-Meteo) durante 31 días consecutivos, desde el 15 de junio ($t = -7\text{ días}$) hasta el 15 de julio de 2023 ($t = 23\text{ días}$), midiendo $t = 0$ el 22 de junio.

---

## 2. Estructura del repositorio

```text
computacionnumerica_lab4_ernestoponce/
├── README.md
├── informe.md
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
└── results/
    ├── p1_tabla_diferencias_divididas.csv
    ├── p1_interpolacion_newton.png
    ├── p2_comparacion_peaks.csv
    ├── p2_peak_crecida.png
    ├── p3_tabla_intensidad_lluvia.csv
    ├── p3_tabla_variacion_caudal.csv
    ├── p3_tasas_variacion.png
    ├── p4_tabla_volumenes.csv
    ├── p4_integracion_caudal.png
    ├── p5_tabla_lluvia_diaria.csv
    └── p5_lluvia_diaria_talca.png
```

---

## 3. Cómo ejecutar

- **Versión de Python recomendada:** Python 3.10 o superior (probado en Python 3.14.4).
- **Instalación de dependencias** (ejecutar desde la raíz del repositorio):

```bash
pip install -r requirements.txt
```

- **Comandos para ejecutar cada script** (desde la raíz del repositorio; cada script imprime el desarrollo numérico con 4 decimales y unidades, y regenera sus tablas y gráficos en `results/`):

```bash
python src/p1_newton.py
python src/p2_vandermonde_lagrange.py
python src/p3_derivacion.py
python src/p4_integracion.py
python src/p5_volumenes.py
```


---

## 4. Herramientas de IA utilizadas

- **Google Antigravity Orchestrator Carbon :** Retroalimentacion sobre conceptos de interpolación, diferenciación e Integración Numérica y Sugerencias para que el markdown se viera mas profesional (detalle en *Prompts utilizados* de `informe.md`).
- **Google Antigravity  Claude Opus 5.5 :** revisión del proyecto en general es decir respecto a la rúbrica decirme que correcciones deberia realizar (detalle en *Prompts utilizados* de `informe.md`).
