import csv
import os
import numpy as np
import matplotlib.pyplot as plt


def obtener_rutas():
    carpeta_raiz = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ruta_datos = os.path.join(carpeta_raiz, "data", "caudal_maule.csv")
    ruta_resultados = os.path.join(carpeta_raiz, "results")
    os.makedirs(ruta_resultados, exist_ok=True)
    return ruta_datos, ruta_resultados


def leer_caudal_tramo(ruta_csv, t_inicio=0, t_fin=12):
    tiempos = []
    fechas = []
    caudales = []
    with open(ruta_csv, mode="r", encoding="utf-8") as archivo:
        lector = csv.reader(archivo)
        next(lector)
        for fila in lector:
            fecha = fila[0].strip()
            t = int(fila[1])
            q = float(fila[2])
            if t_inicio <= t <= t_fin:
                tiempos.append(t)
                fechas.append(fecha)
                caudales.append(q)
    return tiempos, fechas, caudales


def regla_trapecio_tramos(q, h):
    total = 0.0
    bloques = []
    for i in range(len(q) - 1):
        aporte = (h / 2.0) * (q[i] + q[i + 1])
        bloques.append((i, i + 1, aporte))
        total = total + aporte
    return total, bloques


def regla_simpson_13_bloques(q, h):
    total = 0.0
    bloques = []
    for i in range(0, len(q) - 1, 2):
        aporte = (h / 3.0) * (q[i] + 4.0 * q[i + 1] + q[i + 2])
        bloques.append((i, i + 2, aporte))
        total = total + aporte
    return total, bloques


def regla_simpson_38_bloques(q, h):
    total = 0.0
    bloques = []
    for i in range(0, len(q) - 1, 3):
        aporte = (3.0 * h / 8.0) * (q[i] + 3.0 * q[i + 1] + 3.0 * q[i + 2] + q[i + 3])
        bloques.append((i, i + 3, aporte))
        total = total + aporte
    return total, bloques


def regla_newton_cotes_n4_bloques(q, h):
    total = 0.0
    bloques = []
    for i in range(0, len(q) - 1, 4):
        aporte = (2.0 * h / 45.0) * (
            7.0 * q[i]
            + 32.0 * q[i + 1]
            + 12.0 * q[i + 2]
            + 32.0 * q[i + 3]
            + 7.0 * q[i + 4]
        )
        bloques.append((i, i + 4, aporte))
        total = total + aporte
    return total, bloques


def guardar_tabla_csv(filas, ruta_salida):
    encabezado = ["Metodo / Concepto", "Bloques / Detalle", "Volumen [m3]", "Volumen [Mm3]"]
    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezado)
        for fila in filas:
            escritor.writerow(fila)


def generar_grafico(tiempos, fechas, q, q_base, v_mm3_dict, v_exceso_mm3, colbun_mm3, ruta_img):
    fig, ejes = plt.subplots(1, 2, figsize=(12.5, 5.0))

    ax1 = ejes[0]
    q_base_vec = [q_base] * len(tiempos)
    ax1.plot(tiempos, q, "o-", color="#1f77b4", linewidth=2.0, label="Caudal medio diario Q(t)")
    ax1.plot(tiempos, q_base_vec, "--", color="#7f8c8d", linewidth=1.6,
             label=f"Caudal base sin temporal ({q_base:.2f} m³/s)")
    ax1.fill_between(tiempos, 0, q_base_vec, color="#bdc3c7", alpha=0.5, label="Volumen base (278.0179 Mm³)")
    ax1.fill_between(tiempos, q_base_vec, q, color="#3498db", alpha=0.35, label="Volumen en exceso del temporal")
    ax1.set_title("Hidrograma del rio Maule (22 jun al 4 jul, t = 0..12)")
    ax1.set_xlabel("Dias desde el 22 de junio (t [dias])")
    ax1.set_ylabel("Caudal Q(t) [m³/s]")
    ax1.set_xticks(tiempos)
    ax1.set_xticklabels([f"{t}\n{f}" for t, f in zip(tiempos, fechas)], fontsize=7.5, rotation=35)
    ax1.grid(True, linestyle=":", alpha=0.6)
    ax1.legend(fontsize=8.2)

    ax2 = ejes[1]
    etiquetas = [
        "Trapecio\n(12 tr.)",
        "Simpson 1/3\n(6 blq.)",
        "Simpson 3/8\n(4 blq.)",
        "N-C n=4\n(3 blq.)",
        "Exceso\n(S1/3-base)",
        "Embalse\nColbun",
    ]
    valores = [
        v_mm3_dict["Trapecio"],
        v_mm3_dict["Simpson 1/3"],
        v_mm3_dict["Simpson 3/8"],
        v_mm3_dict["Newton-Cotes n=4"],
        v_exceso_mm3,
        colbun_mm3,
    ]
    colores = ["#4e79a7", "#59a14f", "#76b7b2", "#edc948", "#e15759", "#9c755f"]
    barras = ax2.bar(etiquetas, valores, color=colores, width=0.58)
    for b, val in zip(barras, valores):
        ax2.text(b.get_x() + b.get_width() / 2.0, val + 35, f"{val:.2f}",
                 ha="center", va="bottom", fontsize=8.0, fontweight="bold")
    ax2.tick_params(axis="x", labelsize=8.5)
    ax2.set_title("Volumenes en Mm³: reglas de Newton-Cotes y Colbun")
    ax2.set_ylabel("Volumen [Mm³]")
    ax2.set_ylim(0, max(valores) + 320)
    ax2.grid(True, axis="y", linestyle=":", alpha=0.6)

    plt.tight_layout()
    plt.savefig(ruta_img, dpi=150)
    plt.close()


def main():
    ruta_datos, ruta_resultados = obtener_rutas()
    tiempos, fechas, q = leer_caudal_tramo(ruta_datos, t_inicio=0, t_fin=12)

    h_segundos = 86400.0
    millon = 1_000_000.0

    print("=" * 74)
    print("PREGUNTA 4: INTEGRACION DE NEWTON-COTES POR TRAMOS (t = 0 a t = 12 dias)")
    print("=" * 74)
    print(f"Cantidad de nodos: {len(q)} (12 tramos), paso h = {h_segundos:.4f} s")

    v_trap, _ = regla_trapecio_tramos(q, h_segundos)
    v_trap_mm3 = v_trap / millon

    fn_np_trap = getattr(np, "trapezoid", getattr(np, "trapz", None))
    v_trap_np = float(fn_np_trap(q, dx=h_segundos))

    print("\n4.1 Regla del Trapecio (12 tramos):")
    print(f"  V_trapecio = {v_trap:.4f} m³ = {v_trap_mm3:.4f} Mm³")
    print(f"  Verificacion NumPy ({fn_np_trap.__name__}): diferencia = {abs(v_trap - v_trap_np):.4e} m³")

    v_s13, bloques_s13 = regla_simpson_13_bloques(q, h_segundos)
    v_s13_mm3 = v_s13 / millon
    print("\n4.2 Regla de Simpson 1/3 (6 bloques de 2 tramos):")
    for a, b, val in bloques_s13:
        print(f"  Bloque [{a:2d}, {b:2d}]: {val:16.4f} m³ = {val / millon:10.4f} Mm³")
    print(f"  TOTAL Simpson 1/3 = {v_s13:.4f} m³ = {v_s13_mm3:.4f} Mm³")

    v_s38, bloques_s38 = regla_simpson_38_bloques(q, h_segundos)
    v_s38_mm3 = v_s38 / millon
    print("\n4.3 Regla de Simpson 3/8 (4 bloques de 3 tramos):")
    for a, b, val in bloques_s38:
        print(f"  Bloque [{a:2d}, {b:2d}]: {val:16.4f} m³ = {val / millon:10.4f} Mm³")
    print(f"  TOTAL Simpson 3/8 = {v_s38:.4f} m³ = {v_s38_mm3:.4f} Mm³")

    v_nc4, bloques_nc4 = regla_newton_cotes_n4_bloques(q, h_segundos)
    v_nc4_mm3 = v_nc4 / millon
    print("\n4.4 Formula cerrada de Newton-Cotes n = 4 (3 bloques de 4 tramos):")
    for a, b, val in bloques_nc4:
        print(f"  Bloque [{a:2d}, {b:2d}]: {val:16.4f} m³ = {val / millon:10.4f} Mm³")
    print(f"  TOTAL Newton-Cotes n=4 = {v_nc4:.4f} m³ = {v_nc4_mm3:.4f} Mm³")

    q_base = 268.15
    duracion_segundos = 12.0 * h_segundos
    v_base = q_base * duracion_segundos
    v_base_mm3 = v_base / millon

    v_exceso = v_s13 - v_base
    v_exceso_mm3 = v_exceso / millon

    capacidad_colbun_mm3 = 1544.0
    porcentaje_colbun = (v_exceso_mm3 / capacidad_colbun_mm3) * 100.0
    razon_colbun = v_exceso_mm3 / capacidad_colbun_mm3

    print("\n4.5 Volumen en exceso del temporal y comparacion con Embalse Colbun:")
    print(f"  Volumen Simpson 1/3 (inciso 2)  = {v_s13_mm3:.4f} Mm³")
    print(f"  Volumen base (268.15 m³/s * 12d)= {v_base:.4f} m³ = {v_base_mm3:.4f} Mm³")
    print(f"  Volumen en exceso               = {v_exceso:.4f} m³ = {v_exceso_mm3:.4f} Mm³")
    print(f"  Capacidad Embalse Colbun        = {capacidad_colbun_mm3:.4f} Mm³")
    print(f"  Porcentaje respecto a Colbun    = {porcentaje_colbun:.4f} % ({razon_colbun:.4f} veces su capacidad)")

    filas_csv = [
        ["Regla del Trapecio", "12 tramos de 1 dia", f"{v_trap:.4f}", f"{v_trap_mm3:.4f}"],
        ["Regla de Simpson 1/3", "6 bloques de 2 tramos", f"{v_s13:.4f}", f"{v_s13_mm3:.4f}"],
        ["Regla de Simpson 3/8", "4 bloques de 3 tramos", f"{v_s38:.4f}", f"{v_s38_mm3:.4f}"],
        ["Newton-Cotes cerrada n=4 (Boole)", "3 bloques de 4 tramos", f"{v_nc4:.4f}", f"{v_nc4_mm3:.4f}"],
        ["Volumen base sin temporal", "268.15 m3/s por 12 dias", f"{v_base:.4f}", f"{v_base_mm3:.4f}"],
        ["Volumen en exceso (S1/3 - base)", f"{porcentaje_colbun:.4f} % de Colbun", f"{v_exceso:.4f}", f"{v_exceso_mm3:.4f}"],
    ]
    ruta_csv_out = os.path.join(ruta_resultados, "p4_tabla_volumenes.csv")
    ruta_img_out = os.path.join(ruta_resultados, "p4_integracion_caudal.png")
    guardar_tabla_csv(filas_csv, ruta_csv_out)

    v_mm3_dict = {
        "Trapecio": v_trap_mm3,
        "Simpson 1/3": v_s13_mm3,
        "Simpson 3/8": v_s38_mm3,
        "Newton-Cotes n=4": v_nc4_mm3,
    }
    generar_grafico(tiempos, fechas, q, q_base, v_mm3_dict, v_exceso_mm3, capacidad_colbun_mm3, ruta_img_out)

    print(f"\nArchivos guardados en:\n  - {ruta_csv_out}\n  - {ruta_img_out}")


if __name__ == "__main__":
    main()
