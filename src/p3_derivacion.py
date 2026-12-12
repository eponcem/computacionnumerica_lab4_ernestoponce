import csv
import os
import numpy as np
import matplotlib.pyplot as plt


def obtener_rutas():
    carpeta_raiz = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ruta_lluvia = os.path.join(carpeta_raiz, "data", "lluvia_talca.csv")
    ruta_caudal = os.path.join(carpeta_raiz, "data", "caudal_maule.csv")
    ruta_resultados = os.path.join(carpeta_raiz, "results")
    os.makedirs(ruta_resultados, exist_ok=True)
    return ruta_lluvia, ruta_caudal, ruta_resultados


def leer_lluvia(ruta_csv):
    datos = {}
    with open(ruta_csv, mode="r", encoding="utf-8") as archivo:
        lector = csv.reader(archivo)
        next(lector)
        for fila in lector:
            t = int(fila[0])
            if fila[1].strip() != "":
                datos[t] = float(fila[1])
    return datos


def leer_caudal(ruta_csv):
    datos = {}
    with open(ruta_csv, mode="r", encoding="utf-8") as archivo:
        lector = csv.reader(archivo)
        next(lector)
        for fila in lector:
            fecha = fila[0].strip()
            t = int(fila[1])
            q = float(fila[2])
            datos[t] = (fecha, q)
    return datos


def derivada_central_3puntos(f_anterior, f_siguiente, h):
    return (f_siguiente - f_anterior) / (2.0 * h)


def guardar_csv(encabezado, filas, ruta_salida):
    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezado)
        for fila in filas:
            escritor.writerow(fila)


def generar_grafico(tiempos_p, derivadas_p, dp78_h1, dias_q, fechas_q, derivadas_q, ruta_img):
    fig, ejes = plt.subplots(1, 2, figsize=(12, 4.8))

    ax1 = ejes[0]
    barras = ax1.bar([str(t) for t in tiempos_p], derivadas_p, color="#1f77b4", width=0.55,
                     label="Formula central h = 3 h")
    ax1.scatter(["78"], [dp78_h1], color="#d62728", s=110, zorder=5,
                label=f"t = 78 h con h = 1 h ({dp78_h1:.4f} mm/h)")
    for b, val in zip(barras, derivadas_p):
        ax1.text(b.get_x() + b.get_width() / 2.0, val + 0.12, f"{val:.4f}",
                 ha="center", va="bottom", fontsize=8.5)
    ax1.set_title("Intensidad de lluvia en Talca, $P'(t)$")
    ax1.set_xlabel("Tiempo t [h]")
    ax1.set_ylabel("Intensidad $P'(t)$ [mm/h]")
    ax1.set_ylim(0, max(derivadas_p) + 0.9)
    ax1.grid(True, axis="y", linestyle=":", alpha=0.6)
    ax1.legend(fontsize=8.5)

    ax2 = ejes[1]
    colores_q = ["#2ca02c" if v >= 0 else "#d62728" for v in derivadas_q]
    etiquetas_x = [f"{d}\n({f})" for d, f in zip(dias_q, fechas_q)]
    ax2.bar(etiquetas_x, derivadas_q, color=colores_q, width=0.58)
    ax2.axhline(0.0, color="black", linewidth=1.0)
    ax2.axvline(1.5, color="#ff7f0e", linestyle="--", linewidth=1.5,
                label="Cambio de signo (entre t=2 y t=3)")
    for idx, val in enumerate(derivadas_q):
        offset = 80 if val >= 0 else -160
        ax2.text(idx, val + offset, f"{val:.1f}", ha="center", va="bottom" if val >= 0 else "top", fontsize=8)
    ax2.set_title("Tasa de variacion del caudal del Maule, $Q'(t)$")
    ax2.set_xlabel("Dia t [dias] (h = 1 dia)")
    ax2.set_ylabel("$Q'(t)$ [(m³/s)/dia]")
    ax2.set_ylim(min(derivadas_q) - 420, max(derivadas_q) + 420)
    ax2.grid(True, axis="y", linestyle=":", alpha=0.6)
    ax2.legend(fontsize=8.5)

    plt.tight_layout()
    plt.savefig(ruta_img, dpi=150)
    plt.close()


def main():
    ruta_lluvia, ruta_caudal, ruta_resultados = obtener_rutas()
    lluvia = leer_lluvia(ruta_lluvia)
    caudal = leer_caudal(ruta_caudal)

    print("=" * 72)
    print("PREGUNTA 3: TASAS DE VARIACION (DIFERENCIACION NUMERICA)")
    print("=" * 72)

    tiempos_p = [6, 18, 30, 54, 78]
    h_lluvia = 3.0
    derivadas_p = []
    filas_p_csv = []

    print("\n3.1 Intensidad de lluvia P'(t) con formula central (h = 3 h):")
    print("{:>6} | {:>11} | {:>11} | {:>13}".format("t [h]", "P(t-3) [mm]", "P(t+3) [mm]", "P'(t) [mm/h]"))
    print("-" * 50)
    for t in tiempos_p:
        p_ant = lluvia[t - 3]
        p_sig = lluvia[t + 3]
        dp = derivada_central_3puntos(p_ant, p_sig, h_lluvia)
        derivadas_p.append(dp)
        filas_p_csv.append([t, f"{h_lluvia:.1f}", f"{p_ant:.4f}", f"{p_sig:.4f}", f"{dp:.4f}"])
        print(f"{t:>6d} | {p_ant:>11.4f} | {p_sig:>11.4f} | {dp:>13.4f}")

    idx_max_p = derivadas_p.index(max(derivadas_p))
    t_max_p = tiempos_p[idx_max_p]
    i_max_p = derivadas_p[idx_max_p]
    print(f"-> Mayor intensidad en la tabla: t = {t_max_p} h (25 jun, 06:00 h) con P'({t_max_p}) = {i_max_p:.4f} mm/h")

    p_77 = 141.5
    p_79 = 148.7
    h_horario = 1.0
    dp78_h1 = derivada_central_3puntos(p_77, p_79, h_horario)
    dif_h = dp78_h1 - i_max_p
    dif_pct = (dif_h / i_max_p) * 100.0
    filas_p_csv.append([78, f"{h_horario:.1f}", f"{p_77:.4f}", f"{p_79:.4f}", f"{dp78_h1:.4f}"])

    print("\n3.2 Comparacion en t = 78 h con paso h = 1 h (dato horario adicional):")
    print(f"  P(77) = {p_77:.4f} mm, P(79) = {p_79:.4f} mm")
    print(f"  P'(78) con h = 1 h: (148.7 - 141.5) / (2 * 1) = {dp78_h1:.4f} mm/h")
    print(f"  P'(78) con h = 3 h:                             {i_max_p:.4f} mm/h")
    print(f"  Diferencia (h=1 menos h=3): {dif_h:+.4f} mm/h ({dif_pct:+.4f} %)")

    area_talca_km2 = 232.0
    area_talca_m2 = area_talca_km2 * 1_000_000.0
    factor_mm_a_m = 0.001
    caudal_lluvia_m3_h = i_max_p * factor_mm_a_m * area_talca_m2

    print("\n3.3 Conversion de la mayor intensidad del inciso 1 a m³/h sobre Talca:")
    print(f"  i_max = {i_max_p:.4f} mm/h = {i_max_p * factor_mm_a_m:.6f} m³/ (m² * h)")
    print(f"  Superficie Talca = {area_talca_km2:.4f} km² = {area_talca_m2:.4f} m²")
    print(f"  Volumen por hora = {caudal_lluvia_m3_h:.4f} m³/h ({caudal_lluvia_m3_h / 1e6:.4f} Mm³/h)")

    dias_q = [1, 2, 3, 4, 5, 6, 7]
    h_caudal = 1.0
    derivadas_q = []
    fechas_q = []
    filas_q_csv = []

    print("\n3.4 Tasa de variacion del caudal Q'(t) con formula central (h = 1 dia):")
    print("{:>8} | {:>6} | {:>13} | {:>13} | {:>19}".format(
        "t [dias]", "Fecha", "Q(t-1) [m³/s]", "Q(t+1) [m³/s]", "Q'(t) [(m³/s)/dia]"))
    print("-" * 70)
    for t in dias_q:
        fecha = caudal[t][0]
        q_ant = caudal[t - 1][1]
        q_sig = caudal[t + 1][1]
        dq = derivada_central_3puntos(q_ant, q_sig, h_caudal)
        fechas_q.append(fecha)
        derivadas_q.append(dq)
        filas_q_csv.append([t, fecha, f"{q_ant:.4f}", f"{q_sig:.4f}", f"{dq:.4f}"])
        print(f"{t:>8d} | {fecha:>6} | {q_ant:>13.4f} | {q_sig:>13.4f} | {dq:>19.4f}")

    serie_q = np.array([caudal[d][1] for d in range(0, 9)])
    grad_np = np.gradient(serie_q, 1.0)[1:8]
    diff_np = float(np.max(np.abs(np.array(derivadas_q) - grad_np)))

    idx_subida = derivadas_q.index(max(derivadas_q))
    idx_bajada = derivadas_q.index(min(derivadas_q))
    t_cruce_lineal = 2.0 + derivadas_q[1] / (derivadas_q[1] - derivadas_q[2])

    print(f"\n  -> Dia de subida mas rapida: t = {dias_q[idx_subida]} ({fechas_q[idx_subida]}), Q' = {derivadas_q[idx_subida]:+.4f} (m³/s)/dia")
    print(f"  -> Dia de bajada mas rapida: t = {dias_q[idx_bajada]} ({fechas_q[idx_bajada]}), Q' = {derivadas_q[idx_bajada]:+.4f} (m³/s)/dia")
    print(f"  -> Cambio de signo de Q'(t): entre t = 2 (24 jun, +{derivadas_q[1]:.4f}) y t = 3 (25 jun, {derivadas_q[2]:.4f})")
    print(f"  -> Estimacion lineal del cero de Q'(t): t ~= {t_cruce_lineal:.4f} dias (coherente con peak P2 en t* = 2.4419 dias)")
    print(f"  -> Verificacion NumPy (diferencia maxima respecto a np.gradient): {diff_np:.4e}")

    ruta_p_csv = os.path.join(ruta_resultados, "p3_tabla_intensidad_lluvia.csv")
    ruta_q_csv = os.path.join(ruta_resultados, "p3_tabla_variacion_caudal.csv")
    ruta_img = os.path.join(ruta_resultados, "p3_tasas_variacion.png")

    guardar_csv(["t [h]", "h [h]", "P(t-h) [mm]", "P(t+h) [mm]", "P'(t) [mm/h]"], filas_p_csv, ruta_p_csv)
    guardar_csv(["t [dias]", "Fecha", "Q(t-1) [m3/s]", "Q(t+1) [m3/s]", "Q'(t) [(m3/s)/dia]"], filas_q_csv, ruta_q_csv)
    generar_grafico(tiempos_p, derivadas_p, dp78_h1, dias_q, fechas_q, derivadas_q, ruta_img)

    print(f"\nArchivos guardados en:\n  - {ruta_p_csv}\n  - {ruta_q_csv}\n  - {ruta_img}")


if __name__ == "__main__":
    main()
