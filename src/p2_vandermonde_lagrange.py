import csv
import math
import os
import numpy as np
import matplotlib.pyplot as plt


def obtener_rutas():
    carpeta_raiz = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ruta_datos = os.path.join(carpeta_raiz, "data", "caudal_maule.csv")
    ruta_resultados = os.path.join(carpeta_raiz, "results")
    os.makedirs(ruta_resultados, exist_ok=True)
    return ruta_datos, ruta_resultados


def leer_caudal(ruta_csv):
    datos = {}
    with open(ruta_csv, mode="r", encoding="utf-8") as archivo:
        lector = csv.reader(archivo)
        next(lector)
        for fila in lector:
            t = int(fila[1])
            q = float(fila[2])
            datos[t] = q
    return datos


def armar_matriz_vandermonde(nodos_t):
    n = len(nodos_t)
    grado = n - 1
    matriz = []
    for t in nodos_t:
        fila = []
        for potencia in range(grado, -1, -1):
            fila.append(float(t) ** potencia)
        matriz.append(fila)
    return matriz


def eliminacion_gaussiana(A, b):
    n = len(b)
    M = [fila[:] for fila in A]
    v = b[:]

    for k in range(n):
        fila_pivote = k
        max_val = abs(M[k][k])
        for i in range(k + 1, n):
            if abs(M[i][k]) > max_val:
                max_val = abs(M[i][k])
                fila_pivote = i

        if fila_pivote != k:
            M[k], M[fila_pivote] = M[fila_pivote], M[k]
            v[k], v[fila_pivote] = v[fila_pivote], v[k]

        for i in range(k + 1, n):
            factor = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] = M[i][j] - factor * M[k][j]
            v[i] = v[i] - factor * v[k]

    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        suma = 0.0
        for j in range(i + 1, n):
            suma = suma + M[i][j] * x[j]
        x[i] = (v[i] - suma) / M[i][i]

    return x


def evaluar_polinomio(coeficientes, t):
    grado = len(coeficientes) - 1
    resultado = 0.0
    for i, c in enumerate(coeficientes):
        potencia = grado - i
        resultado = resultado + c * (t ** potencia)
    return resultado


def evaluar_lagrange(x_nodos, y_nodos, t):
    n = len(x_nodos)
    bases = []
    resultado = 0.0
    for i in range(n):
        li = 1.0
        for j in range(n):
            if i != j:
                li = li * (t - x_nodos[j]) / (x_nodos[i] - x_nodos[j])
        bases.append(li)
        resultado = resultado + y_nodos[i] * li
    return resultado, bases


def convertir_t_a_fecha_hora(t_dias):
    dias_enteros = int(math.floor(t_dias))
    dia_junio = 22 + dias_enteros
    horas_totales = (t_dias - dias_enteros) * 24.0
    horas = int(math.floor(horas_totales))
    minutos = round((horas_totales - horas) * 60.0)
    if minutos == 60:
        horas += 1
        minutos = 0
    return f"{dia_junio} de junio de 2023 a las {horas:02d}:{minutos:02d} h", horas_totales


def guardar_resumen_csv(filas, ruta_salida):
    encabezado = [
        "Modelo",
        "Nodos S [dias]",
        "t* [dias]",
        "Fecha y hora aproximada",
        "Caudal maximo [m3/s]",
        "Tipo de calculo",
    ]
    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezado)
        for fila in filas:
            escritor.writerow(fila)


def generar_grafico(datos, coef_p3, coef_p2, t_star3, q_max3, t_star2, q_max2, p3_25, ruta_img):
    t_datos = [0, 1, 2, 3, 4]
    q_datos = [datos[t] for t in t_datos]

    t_curva3 = np.linspace(0.0, 3.0, 200)
    q_curva3 = [evaluar_polinomio(coef_p3, float(tv)) for tv in t_curva3]

    t_curva2 = np.linspace(1.0, 3.0, 150)
    q_curva2 = [evaluar_polinomio(coef_p2, float(tv)) for tv in t_curva2]

    plt.figure(figsize=(9, 5.2))
    plt.scatter(t_datos[:4], q_datos[:4], color="#2c3e50", s=70, zorder=5, label="Nodos Tabla 2 (22 al 25 jun)")
    plt.scatter([4], [datos[4]], color="#95a5a6", s=55, zorder=4, label="Dato siguiente (26 jun, t = 4)")
    plt.plot(t_curva3, q_curva3, "-", color="#1f77b4", linewidth=2.2, label="Polinomio cubico $P_3(t)$ en S={0,1,2,3}")
    plt.plot(t_curva2, q_curva2, "--", color="#ff7f0e", linewidth=2.0, label="Polinomio cuadratico $P_2(t)$ en S={1,2,3}")

    plt.scatter([2.5], [p3_25], color="#9467bd", marker="D", s=65, zorder=6,
                label=f"Verificacion t=2.5: {p3_25:.4f} m³/s")
    plt.scatter([t_star3], [q_max3], color="#d62728", marker="*", s=180, zorder=7,
                label=f"Peak $P_3$: t*={t_star3:.4f} d, Q={q_max3:.4f} m³/s")
    plt.scatter([t_star2], [q_max2], color="#2ca02c", marker="^", s=95, zorder=7,
                label=f"Peak $P_2$: t*={t_star2:.4f} d, Q={q_max2:.4f} m³/s")

    plt.title("Pregunta 2: Estimacion del peak de crecida del rio Maule (Vandermonde y Lagrange)")
    plt.xlabel("Tiempo t [dias] desde el 22 de junio de 2023 (t = 0)")
    plt.ylabel("Caudal medio diario Q(t) [m³/s]")
    plt.xticks([0, 1, 2, 3, 4], ["0\n(22 jun)", "1\n(23 jun)", "2\n(24 jun)", "3\n(25 jun)", "4\n(26 jun)"])
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.legend(fontsize=8.5)
    plt.tight_layout()
    plt.savefig(ruta_img, dpi=150)
    plt.close()


def main():
    ruta_datos, ruta_resultados = obtener_rutas()
    datos = leer_caudal(ruta_datos)

    print("=" * 72)
    print("PREGUNTA 2: VANDERMONDE, LAGRANGE Y PEAK DE CRECIDA DEL RIO MAULE")
    print("=" * 72)

    nodos_s = [0, 1, 2, 3]
    q_s = [datos[t] for t in nodos_s]

    A = armar_matriz_vandermonde(nodos_s)
    coef_p3 = eliminacion_gaussiana(A, q_s)
    a3, a2, a1, a0 = coef_p3

    coef_np = np.linalg.solve(np.array(A), np.array(q_s))
    diff_np = float(np.max(np.abs(np.array(coef_p3) - coef_np)))

    print("\n2.1 Sistema AX = B (4x4) con matriz de Vandermonde:")
    for i in range(4):
        fila_str = "  ".join(f"{val:6.1f}" for val in A[i])
        print(f"  [ {fila_str} ] * [ a_{3-i} ] = [ {q_s[i]:9.4f} ]")
    print("\nSolucion (Eliminacion Gaussiana propia):")
    print(f"  a_3 = {a3:.4f} (m³/s)/dia^3")
    print(f"  a_2 = {a2:.4f} (m³/s)/dia^2")
    print(f"  a_1 = {a1:.4f} (m³/s)/dia")
    print(f"  a_0 = {a0:.4f} m³/s")
    print(f"  P_3(t) = ({a3:.4f})*t^3 + ({a2:.4f})*t^2 + ({a1:.4f})*t + ({a0:.4f})")
    print(f"  Verificacion NumPy (diferencia maxima): {diff_np:.4e}")

    t_verif = 2.5
    p3_vandermonde = evaluar_polinomio(coef_p3, t_verif)
    p3_lagrange, bases_l = evaluar_lagrange(nodos_s, q_s, t_verif)

    print("\n2.2 Verificacion en t = 2.5 dias (Vandermonde vs Lagrange):")
    for i, li in enumerate(bases_l):
        print(f"  L_{i}(2.5) = {li:.4f}   ->  Q({nodos_s[i]}) * L_{i}(2.5) = {q_s[i] * li:.4f} m³/s")
    print(f"  P_3(2.5) por Vandermonde = {p3_vandermonde:.4f} m³/s")
    print(f"  P_3(2.5) por Lagrange    = {p3_lagrange:.4f} m³/s")
    print(f"  Diferencia absoluta      = {abs(p3_vandermonde - p3_lagrange):.4e} m³/s")

    A_cuad = 3.0 * a3
    B_cuad = 2.0 * a2
    C_cuad = a1
    discriminante = B_cuad ** 2 - 4.0 * A_cuad * C_cuad

    raiz_1 = (-B_cuad - math.sqrt(discriminante)) / (2.0 * A_cuad)
    raiz_2 = (-B_cuad + math.sqrt(discriminante)) / (2.0 * A_cuad)

    print("\n2.3 Derivada P_3'(t) = 0 y determinacion del peak:")
    print(f"  P_3'(t) = ({A_cuad:.4f})*t^2 + ({B_cuad:.4f})*t + ({C_cuad:.4f}) = 0")
    print(f"  Discriminante = {discriminante:.4f}, sqrt(Delta) = {math.sqrt(discriminante):.4f}")
    for idx, r in enumerate([raiz_1, raiz_2], start=1):
        p_seg = 6.0 * a3 * r + 2.0 * a2
        p_val = evaluar_polinomio(coef_p3, r)
        tipo = "MAXIMO local" if p_seg < 0 else "MINIMO local"
        en_rango = "DENTRO de [0, 3]" if 0.0 <= r <= 3.0 else "FUERA de [0, 3]"
        print(f"  Raiz {idx}: t = {r:.4f} dias | P_3''(t) = {p_seg:.4f} ({tipo}) | {en_rango} | P_3(t) = {p_val:.4f} m³/s")

    t_star3 = raiz_1 if (0.0 <= raiz_1 <= 3.0 and (6.0 * a3 * raiz_1 + 2.0 * a2) < 0) else raiz_2
    q_max3 = evaluar_polinomio(coef_p3, t_star3)
    fecha_hora_3, horas_3 = convertir_t_a_fecha_hora(t_star3)

    print(f"\n  -> Raiz fisica elegida: t* = {t_star3:.4f} dias (2 dias + {horas_3:.4f} h)")
    print(f"  -> Caudal maximo P_3(t*) = {q_max3:.4f} m³/s")
    print(f"  -> Fecha y hora aprox.   = {fecha_hora_3}")

    nodos_s2 = [1, 2, 3]
    q_s2 = [datos[t] for t in nodos_s2]
    A2 = armar_matriz_vandermonde(nodos_s2)
    coef_p2 = eliminacion_gaussiana(A2, q_s2)
    b2, b1, b0 = coef_p2

    t_star2 = -b1 / (2.0 * b2)
    q_max2 = evaluar_polinomio(coef_p2, t_star2)
    fecha_hora_2, horas_2 = convertir_t_a_fecha_hora(t_star2)

    tipo_p3 = "Interpolacion" if 0.0 <= t_star3 <= 3.0 else "Extrapolacion"
    tipo_p2 = "Interpolacion" if 1.0 <= t_star2 <= 3.0 else "Extrapolacion"

    print("\n2.4 Polinomio de grado 2 en S = {1, 2, 3} y comparacion:")
    print(f"  P_2(t) = ({b2:.4f})*t^2 + ({b1:.4f})*t + ({b0:.4f})")
    print(f"  P_2'(t) = ({2.0 * b2:.4f})*t + ({b1:.4f}) = 0  ->  t*_2 = {t_star2:.4f} dias (2 dias + {horas_2:.4f} h)")
    print(f"  Caudal maximo P_2(t*_2) = {q_max2:.4f} m³/s")
    print(f"  Fecha y hora aprox.     = {fecha_hora_2}")
    print(f"  Diferencia en tiempo (P_3 - P_2): {t_star3 - t_star2:+.4f} dias ({(t_star3 - t_star2) * 24:.4f} h)")
    print(f"  Diferencia en caudal (P_3 - P_2): {q_max3 - q_max2:+.4f} m³/s")
    print(f"  Clasificacion: P_3 es {tipo_p3} (t* en [0,3]); P_2 es {tipo_p2} (t*_2 en [1,3]).")

    ruta_csv_out = os.path.join(ruta_resultados, "p2_comparacion_peaks.csv")
    ruta_img_out = os.path.join(ruta_resultados, "p2_peak_crecida.png")
    filas_resumen = [
        ["Grado 3 (Cubico)", "{0, 1, 2, 3}", f"{t_star3:.4f}", fecha_hora_3, f"{q_max3:.4f}", tipo_p3],
        ["Grado 2 (Cuadratico)", "{1, 2, 3}", f"{t_star2:.4f}", fecha_hora_2, f"{q_max2:.4f}", tipo_p2],
    ]
    guardar_resumen_csv(filas_resumen, ruta_csv_out)
    generar_grafico(datos, coef_p3, coef_p2, t_star3, q_max3, t_star2, q_max2, p3_vandermonde, ruta_img_out)
    print(f"\nArchivos guardados en:\n  - {ruta_csv_out}\n  - {ruta_img_out}")


if __name__ == "__main__":
    main()
