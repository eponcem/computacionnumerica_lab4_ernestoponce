import csv
import os
import numpy as np
import matplotlib.pyplot as plt


def obtener_rutas():
    carpeta_raiz = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ruta_datos = os.path.join(carpeta_raiz, "data", "lluvia_talca.csv")
    ruta_resultados = os.path.join(carpeta_raiz, "results")
    os.makedirs(ruta_resultados, exist_ok=True)
    return ruta_datos, ruta_resultados


def leer_lluvia(ruta_csv):
    datos = {}
    with open(ruta_csv, mode="r", encoding="utf-8") as archivo:
        lector = csv.reader(archivo)
        next(lector)
        for fila in lector:
            t = int(fila[0])
            valor_str = fila[1].strip()
            if valor_str != "":
                datos[t] = float(valor_str)
    return datos


def calcular_diferencias_divididas(x, y):
    n = len(x)
    tabla = []
    for i in range(n):
        fila = [0.0] * n
        fila[0] = y[i]
        tabla.append(fila)

    for j in range(1, n):
        for i in range(n - j):
            numerador = tabla[i + 1][j - 1] - tabla[i][j - 1]
            denominador = x[i + j] - x[i]
            tabla[i][j] = numerador / denominador

    return tabla


def evaluar_newton_progresivo(x, tabla, t):
    n = len(x)
    resultado = tabla[0][0]
    producto = 1.0
    for j in range(1, n):
        producto = producto * (t - x[j - 1])
        resultado = resultado + tabla[0][j] * producto
    return resultado


def evaluar_newton_regresivo(x, tabla, t):
    n = len(x)
    resultado = tabla[n - 1][0]
    producto = 1.0
    for j in range(1, n):
        producto = producto * (t - x[n - j])
        resultado = resultado + tabla[n - 1 - j][j] * producto
    return resultado


def guardar_tabla_csv(x, tabla, ruta_salida):
    n = len(x)
    encabezado = ["i", "t [h]", "f[x_i] [mm]"]
    for orden in range(1, n):
        encabezado.append(f"Orden {orden} [mm/h^{orden}]")

    with open(ruta_salida, mode="w", newline="", encoding="utf-8") as archivo:
        escritor = csv.writer(archivo)
        escritor.writerow(encabezado)
        for i in range(n):
            fila = [i, x[i]]
            for j in range(n):
                if j < n - i:
                    fila.append(f"{tabla[i][j]:.6f}")
                else:
                    fila.append("")
            escritor.writerow(fila)


def generar_grafico(datos, nodos_s, tabla_s, p48_est, p48_real, ruta_img):
    t_contexto = [t for t in sorted(datos.keys()) if 33 <= t <= 63]
    p_contexto = [datos[t] for t in t_contexto]

    t_curva = np.linspace(39.0, 54.0, 200)
    p_curva = [evaluar_newton_regresivo(nodos_s, tabla_s, float(tv)) for tv in t_curva]

    plt.figure(figsize=(9, 5))
    plt.plot(t_contexto, p_contexto, "o--", color="#7f8c8d", alpha=0.6, label="Registro Talca (cada 3 h)")
    plt.plot(t_curva, p_curva, "-", color="#1f77b4", linewidth=2.2, label="Polinomio de Newton grado 4, $N_4(t)$")
    plt.scatter(nodos_s, [datos[t] for t in nodos_s], color="#1f77b4", s=65, zorder=5, label="Nodos soporte S")
    plt.scatter([48], [p48_est], color="#d62728", s=90, marker="s", zorder=6,
                label=f"Estimacion $N_4(48) = {p48_est:.4f}$ mm")
    plt.scatter([48], [p48_real], color="#2ca02c", s=95, marker="^", zorder=6,
                label=f"Valor real $P(48) = {p48_real:.4f}$ mm")

    plt.title("Pregunta 1: Recuperacion de P(48) con Interpolacion de Newton (grado 4)")
    plt.xlabel("Tiempo t [h] desde las 00:00 del 22 de junio de 2023")
    plt.ylabel("Lluvia acumulada P(t) [mm]")
    plt.grid(True, linestyle=":", alpha=0.6)
    plt.legend()
    plt.tight_layout()
    plt.savefig(ruta_img, dpi=150)
    plt.close()


def main():
    ruta_datos, ruta_resultados = obtener_rutas()
    datos = leer_lluvia(ruta_datos)

    nodos_s = [39, 42, 45, 51, 54]
    valores_s = [datos[t] for t in nodos_s]
    t_eval = 48.0

    print("=" * 70)
    print("PREGUNTA 1: INTERPOLACION DE NEWTON (DATO PERDIDO EN t = 48 h)")
    print("=" * 70)

    tabla_4 = calcular_diferencias_divididas(nodos_s, valores_s)
    print("\n1.1 Tabla de diferencias divididas (orden 4, nodos no equiespaciados):")
    print(f"{'i':>2} | {'x_i [h]':>7} | {'Orden 0':>10} | {'Orden 1':>10} | {'Orden 2':>10} | {'Orden 3':>10} | {'Orden 4':>10}")
    print("-" * 74)
    for i in range(len(nodos_s)):
        celdas = []
        for j in range(len(nodos_s)):
            if j < len(nodos_s) - i:
                celdas.append(f"{tabla_4[i][j]:10.4f}")
            else:
                celdas.append(f"{'':>10}")
        print(f"{i:>2} | {nodos_s[i]:>7d} | " + " | ".join(celdas))

    dist_x0 = abs(t_eval - nodos_s[0])
    dist_x4 = abs(t_eval - nodos_s[-1])
    p48_regresiva = evaluar_newton_regresivo(nodos_s, tabla_4, t_eval)
    p48_progresiva = evaluar_newton_progresivo(nodos_s, tabla_4, t_eval)

    print("\n1.2 Eleccion de formula y estimacion de P(48):")
    print(f"Distancia a x_0 = 39 h: |48 - 39| = {dist_x0:.4f} h")
    print(f"Distancia a x_4 = 54 h: |48 - 54| = {dist_x4:.4f} h")
    print("-> t = 48 h esta mas cerca de x_4 = 54 h: corresponde formula de Newton REGRESIVA.")
    print(f"Estimacion Newton regresiva : N_4(48) = {p48_regresiva:.4f} mm")
    print(f"Verificacion Newton progresiva: N_4(48) = {p48_progresiva:.4f} mm")
    print(f"Diferencia entre ambas formulas: {abs(p48_regresiva - p48_progresiva):.4e} mm")

    residuos = [abs(evaluar_newton_regresivo(nodos_s, tabla_4, xk) - yk) for xk, yk in zip(nodos_s, valores_s)]
    print(f"Verificacion NumPy (residuo maximo en los 5 nodos soporte): {float(np.max(residuos)):.4e} mm")

    nodos_6 = [39, 42, 45, 51, 54, 57]
    valores_6 = [datos[t] for t in nodos_6]
    tabla_5 = calcular_diferencias_divididas(nodos_6, valores_6)
    dd_orden_5 = tabla_5[0][5]

    producto_nodal = 1.0
    for xk in nodos_s:
        producto_nodal = producto_nodal * (t_eval - xk)

    error_estimado = dd_orden_5 * producto_nodal

    print("\n1.3 Estimacion del error agregando t = 57 h (P(57) = 102.2000 mm):")
    print(f"f[54, 57]                 = {tabla_5[4][1]:.4f} mm/h")
    print(f"f[51, 54, 57]             = {tabla_5[3][2]:.4f} mm/h^2")
    print(f"f[45, 51, 54, 57]         = {tabla_5[2][3]:.4f} mm/h^3")
    print(f"f[42, 45, 51, 54, 57]     = {tabla_5[1][4]:.4f} mm/h^4")
    print(f"f[39, 42, 45, 51, 54, 57] = {dd_orden_5:.6f} mm/h^5 (a 4 decimales: {dd_orden_5:.4f} mm/h^5)")
    print(f"Producto nodal (48-x_0)...(48-x_4) = {producto_nodal:.4f} h^5")
    print(f"Error estimado E_est(48)  = {error_estimado:+.4f} mm")

    p48_real = 82.4
    resto_real = p48_real - p48_regresiva
    error_absoluto = abs(p48_real - p48_regresiva)
    error_relativo = error_absoluto / abs(p48_real)

    print("\n1.4 Comparacion con el dato real de respaldo P(48) = 82.4000 mm:")
    print(f"Resto real P_real(48) - N_4(48) = {resto_real:+.4f} mm")
    print(f"Error absoluto |P_real - N_4|   = {error_absoluto:.4f} mm")
    print(f"Error relativo                  = {error_relativo:.4f} ({error_relativo * 100:.4f} %)")
    print(f"Comparacion: magnitud casi igual ({abs(error_estimado):.4f} vs {error_absoluto:.4f} mm), signo OPUESTO.")

    ruta_csv_out = os.path.join(ruta_resultados, "p1_tabla_diferencias_divididas.csv")
    ruta_img_out = os.path.join(ruta_resultados, "p1_interpolacion_newton.png")
    guardar_tabla_csv(nodos_6, tabla_5, ruta_csv_out)
    generar_grafico(datos, nodos_s, tabla_4, p48_regresiva, p48_real, ruta_img_out)
    print(f"\nArchivos guardados en:\n  - {ruta_csv_out}\n  - {ruta_img_out}")


if __name__ == "__main__":
    main()
