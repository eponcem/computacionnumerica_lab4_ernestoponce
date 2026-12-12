import csv
import os
import sys
import matplotlib.pyplot as plt

DIR_SRC = os.path.dirname(os.path.abspath(__file__))
if DIR_SRC not in sys.path:
    sys.path.insert(0, DIR_SRC)

from p1_newton import calcular_diferencias_divididas, evaluar_newton_regresivo, leer_lluvia


def obtener_rutas():
    carpeta_raiz = os.path.dirname(DIR_SRC)
    ruta_datos = os.path.join(carpeta_raiz, "data", "lluvia_talca.csv")
    ruta_resultados = os.path.join(carpeta_raiz, "results")
    os.makedirs(ruta_resultados, exist_ok=True)
    return ruta_datos, ruta_resultados


def guardar_resumen_csv(filas, ruta_salida):
    encabezado = ["Concepto / Dia", "Con P(48) estimado", "Con P(48) real", "Diferencia (real - est)", "Unidades"]
    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezado)
        for fila in filas:
            escritor.writerow(fila)


def generar_grafico(lluvia_diaria_est, lluvia_diaria_real, ruta_img):
    dias = ["22 jun\n(0 a 24 h)", "23 jun\n(24 a 48 h)", "24 jun\n(48 a 72 h)", "25 jun\n(72 a 96 h)"]
    x = [0, 1, 2, 3]
    ancho = 0.35

    plt.figure(figsize=(8.8, 4.8))
    b1 = plt.bar([xi - ancho / 2 for xi in x], lluvia_diaria_est, width=ancho,
                 color="#1f77b4", label="Usando P(48) estimado (82.9100 mm)")
    b2 = plt.bar([xi + ancho / 2 for xi in x], lluvia_diaria_real, width=ancho,
                 color="#2ca02c", label="Usando P(48) real (82.4000 mm)")

    for barra in b1:
        val = barra.get_height()
        plt.text(barra.get_x() + barra.get_width() / 2.0, val + 0.7, f"{val:.2f}",
                 ha="center", va="bottom", fontsize=8.5)
    for barra in b2:
        val = barra.get_height()
        plt.text(barra.get_x() + barra.get_width() / 2.0, val + 0.7, f"{val:.2f}",
                 ha="center", va="bottom", fontsize=8.5)

    plt.title("Pregunta 5: Lluvia diaria en Talca (22 al 25 de junio de 2023)")
    plt.xlabel("Dia del evento")
    plt.ylabel("Lluvia diaria [mm]")
    plt.xticks(x, dias)
    plt.ylim(0, max(lluvia_diaria_est + lluvia_diaria_real) + 8)
    plt.grid(True, axis="y", linestyle=":", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(ruta_img, dpi=150)
    plt.close()


def main():
    ruta_datos, ruta_resultados = obtener_rutas()
    datos = leer_lluvia(ruta_datos)

    print("=" * 72)
    print("PREGUNTA 5: VOLUMENES LLOVIDOS SOBRE TALCA Y ANALISIS CRITICO")
    print("=" * 72)

    p0 = datos[0]
    p24 = datos[24]
    p72 = datos[72]
    p96 = datos[96]

    superficie_km2 = 232.0
    superficie_m2 = superficie_km2 * 1_000_000.0
    lamina_m = p96 * 0.001
    volumen_talca_m3 = lamina_m * superficie_m2
    volumen_talca_mm3 = volumen_talca_m3 / 1_000_000.0

    volumen_piscina_m3 = 2500.0
    cantidad_piscinas = volumen_talca_m3 / volumen_piscina_m3

    print("\n5.1 Volumen total de agua llovida sobre la comuna de Talca (4 dias):")
    print(f"  P(96) = {p96:.4f} mm = {lamina_m:.4f} m (m³/m²)")
    print(f"  Superficie Talca = {superficie_km2:.4f} km² = {superficie_m2:.4f} m²")
    print(f"  Volumen total    = {volumen_talca_m3:.4f} m³ ({volumen_talca_mm3:.4f} Mm³)")
    print(f"  Piscinas olimpicas (2500 m³ c/u) = {cantidad_piscinas:.4f} piscinas olimpicas")

    nodos_s = [39, 42, 45, 51, 54]
    valores_s = [datos[t] for t in nodos_s]
    tabla_p1 = calcular_diferencias_divididas(nodos_s, valores_s)
    p48_est = evaluar_newton_regresivo(nodos_s, tabla_p1, 48.0)
    p48_real = 82.4

    lluvia_22 = p24 - p0
    lluvia_23_est = p48_est - p24
    lluvia_24_est = p72 - p48_est
    lluvia_23_real = p48_real - p24
    lluvia_24_real = p72 - p48_real
    lluvia_25 = p96 - p72

    cambio_23 = lluvia_23_real - lluvia_23_est
    cambio_24 = lluvia_24_real - lluvia_24_est

    print("\n5.2 Lluvia diaria el 23 y 24 de junio (P(48) estimado vs real):")
    print(f"  P(24) = {p24:.4f} mm | P(72) = {p72:.4f} mm")
    print(f"  P(48) estimado = {p48_est:.4f} mm | P(48) real = {p48_real:.4f} mm")
    print(f"  23 de junio (24 a 48 h): estimado = {lluvia_23_est:.4f} mm | real = {lluvia_23_real:.4f} mm | cambio = {cambio_23:+.4f} mm")
    print(f"  24 de junio (48 a 72 h): estimado = {lluvia_24_est:.4f} mm | real = {lluvia_24_real:.4f} mm | cambio = {cambio_24:+.4f} mm")
    print(f"  Suma 23 + 24 junio     : estimado = {lluvia_23_est + lluvia_24_est:.4f} mm | real = {lluvia_23_real + lluvia_24_real:.4f} mm (sin cambio)")

    tiempos_ordenados = sorted(datos.keys())
    integral_intensidad = 0.0
    for k in range(len(tiempos_ordenados) - 1):
        t_a = tiempos_ordenados[k]
        t_b = tiempos_ordenados[k + 1]
        dt = float(t_b - t_a)
        i_media = (datos[t_b] - datos[t_a]) / dt
        integral_intensidad = integral_intensidad + i_media * dt

    print("\n5.3 Verificacion del Teorema Fundamental del Calculo:")
    print(f"  P(96) - P(0)                  = {p96 - p0:.4f} mm")
    print(f"  Suma integral de i(t) dt      = {integral_intensidad:.4f} mm")
    print(f"  Diferencia                    = {abs((p96 - p0) - integral_intensidad):.4e} mm")

    filas_csv = [
        ["Volumen total Talca (4 dias)", f"{volumen_talca_m3:.4f}", f"{volumen_talca_m3:.4f}", "0.0000", "m3"],
        ["Equivalente en piscinas olimpicas", f"{cantidad_piscinas:.4f}", f"{cantidad_piscinas:.4f}", "0.0000", "piscinas olimpicas"],
        ["Lluvia 22 de junio (0 a 24 h)", f"{lluvia_22:.4f}", f"{lluvia_22:.4f}", "0.0000", "mm"],
        ["Lluvia 23 de junio (24 a 48 h)", f"{lluvia_23_est:.4f}", f"{lluvia_23_real:.4f}", f"{cambio_23:+.4f}", "mm"],
        ["Lluvia 24 de junio (48 a 72 h)", f"{lluvia_24_est:.4f}", f"{lluvia_24_real:.4f}", f"{cambio_24:+.4f}", "mm"],
        ["Lluvia 25 de junio (72 a 96 h)", f"{lluvia_25:.4f}", f"{lluvia_25:.4f}", "0.0000", "mm"],
        ["Suma 23 y 24 de junio", f"{lluvia_23_est + lluvia_24_est:.4f}", f"{lluvia_23_real + lluvia_24_real:.4f}", "0.0000", "mm"],
    ]
    ruta_csv_out = os.path.join(ruta_resultados, "p5_tabla_lluvia_diaria.csv")
    ruta_img_out = os.path.join(ruta_resultados, "p5_lluvia_diaria_talca.png")
    guardar_resumen_csv(filas_csv, ruta_csv_out)
    generar_grafico(
        [lluvia_22, lluvia_23_est, lluvia_24_est, lluvia_25],
        [lluvia_22, lluvia_23_real, lluvia_24_real, lluvia_25],
        ruta_img_out,
    )

    print(f"\nArchivos guardados en:\n  - {ruta_csv_out}\n  - {ruta_img_out}")


if __name__ == "__main__":
    main()
