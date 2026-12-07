"""
Laboratorio 4 - Calculo Numerico
P1 - Recuperar el dato perdido (Interpolacion de Newton, nodos no equiespaciados)

Integrantes : Daniel Navarrete, Elias Gonzalez
Seccion     : 2
Profesor    : Juan Cabezas Contardo
"""
import csv
import os

import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)


def leer_lluvia():
    d = {}
    with open(os.path.join(ROOT, "data", "lluvia_talca.csv")) as f:
        for r in csv.DictReader(f):
            if r["P_mm"] != "":
                d[int(r["t_h"])] = float(r["P_mm"])
    return d


def tabla_dd(x, y):
    """Tabla de diferencias divididas: tabla[k][i] = f[x_i, ..., x_{i+k}]."""
    n = len(x)
    tabla = [list(y)]
    for k in range(1, n):
        col = [(tabla[k - 1][i + 1] - tabla[k - 1][i]) / (x[i + k] - x[i])
               for i in range(n - k)]
        tabla.append(col)
    return tabla


def newton_progresivo(x, tabla, t):
    """N(t) = f[x0] + f[x0,x1](t-x0) + ... (diagonal superior)."""
    res, prod = 0.0, 1.0
    for k in range(len(x)):
        res += tabla[k][0] * prod
        prod *= (t - x[k])
    return res


def newton_regresivo(x, tabla, t):
    """N(t) = f[xn] + f[x_{n-1},xn](t-xn) + ... (diagonal inferior)."""
    n = len(x) - 1
    res, prod = 0.0, 1.0
    for k in range(n + 1):
        res += tabla[k][n - k] * prod
        prod *= (t - x[n - k])
    return res


def imprimir_tabla(x, y, tabla):
    print(f"{'i':>2} {'x_i':>5} {'f[xi]':>10} {'orden1':>10} {'orden2':>10} {'orden3':>10} {'orden4':>10}")
    for i in range(len(x)):
        fila = f"{i:>2} {x[i]:>5}"
        for k in range(len(x)):
            if i < len(x) - k:
                fila += f" {tabla[k][i]:>10.4f}"
        print(fila)


def tabla_markdown(x, tabla):
    n = len(x)
    lineas = ["| i | x_i [h] | f[x_i] | orden 1 | orden 2 | orden 3 | orden 4 |",
              "|---|---|---|---|---|---|---|"]
    for i in range(n):
        celdas = [str(i), str(x[i])]
        for k in range(n):
            celdas.append(f"{tabla[k][i]:.4f}" if i < n - k else "")
        lineas.append("| " + " | ".join(celdas) + " |")
    return "\n".join(lineas)


if __name__ == "__main__":
    d = leer_lluvia()
    t = 48
    P_real = 82.4

    # --- Inciso 1 ---
    S = [39, 42, 45, 51, 54]
    y = [d[s] for s in S]
    tabla = tabla_dd(S, y)
    print("== P1.1 Tabla de diferencias divididas (nodos 39,42,45,51,54) ==")
    imprimir_tabla(S, y, tabla)

    # --- Inciso 2 ---
    print("\n== P1.2 ==")
    print(f"|t-x0| = {abs(t - S[0])} h   |t-x4| = {abs(t - S[-1])} h  -> t=48 esta mas cerca de x4=54 (formula regresiva)")
    Pa = newton_progresivo(S, tabla, t)
    Pb = newton_regresivo(S, tabla, t)
    print(f"P(48) progresiva = {Pa:.4f} mm")
    print(f"P(48) regresiva  = {Pb:.4f} mm")
    print(f"Diferencia entre formulas = {abs(Pa - Pb):.2e} mm (mismo polinomio unico)")

    # --- Inciso 3 ---
    print("\n== P1.3 Estimacion del error con el nodo t=57 ==")
    S6 = S + [57]
    y6 = [d[s] for s in S6]
    tabla6 = tabla_dd(S6, y6)
    f5 = tabla6[5][0]
    prod = 1.0
    for xi in S:
        prod *= (t - xi)
    E_est = f5 * prod
    print(f"f[x0..x5] = {f5:.6e}")
    print(f"prod (t-xi), i=0..4 = {prod:.4f}")
    print(f"Error estimado = {E_est:.4f} mm")

    # --- Inciso 4 ---
    print("\n== P1.4 ==")
    E_real = P_real - Pa
    print(f"Error real (real - estimado) = {E_real:.4f} mm")
    print(f"Error absoluto = {abs(E_real):.4f} mm")
    print(f"Error relativo = {abs(E_real) / P_real * 100:.4f} %")
    print(f"Error estimado (inciso 3)    = {E_est:.4f} mm  | signo real {'+' if E_real > 0 else '-'}, signo estimado {'+' if E_est > 0 else '-'}")
    print(f"Razon real/estimado = {E_real / E_est:.4f}")

    # ---------------- results/ (tablas) ----------------
    with open(os.path.join(RESULTS, "p1_tabla_diferencias_divididas.md"), "w", encoding="utf-8") as f:
        f.write("# P1.1 Tabla de diferencias divididas (orden 4)\n\n")
        f.write(tabla_markdown(S, tabla) + "\n\n")
        f.write("# Tabla con el nodo adicional t = 57 (orden 5)\n\n")
        f.write(tabla_markdown(S6, tabla6) + "\n")
    with open(os.path.join(RESULTS, "p1_tabla_diferencias_divididas.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["i", "x_i_h", "f_xi", "orden1", "orden2", "orden3", "orden4"])
        for i in range(len(S)):
            w.writerow([i, S[i]] + [f"{tabla[k][i]:.6f}" if i < len(S) - k else "" for k in range(len(S))])
    with open(os.path.join(RESULTS, "p1_resumen.md"), "w", encoding="utf-8") as f:
        f.write("| Concepto | Valor |\n|---|---|\n")
        f.write(f"| P(48) estimado (Newton grado 4) | {Pa:.4f} mm |\n")
        f.write(f"| Error estimado (nodo t=57) | {E_est:.4f} mm |\n")
        f.write(f"| P(48) real | {P_real:.4f} mm |\n")
        f.write(f"| Error real (real - estimado) | {E_real:.4f} mm |\n")
        f.write(f"| Error absoluto | {abs(E_real):.4f} mm |\n")
        f.write(f"| Error relativo | {abs(E_real) / P_real * 100:.4f} % |\n")

    # ---------------- Grafico ----------------
    ts = [39 + i * 0.1 for i in range(0, 151)]
    plt.figure("P1 - Interpolacion de Newton", figsize=(8, 5))
    plt.plot(ts, [newton_regresivo(S, tabla, u) for u in ts], label="Polinomio de Newton (grado 4)")
    plt.scatter(S, y, color="k", zorder=3, label="Nodos")
    plt.scatter([57], [d[57]], color="gray", marker="s", zorder=3, label="Nodo extra t=57")
    plt.scatter([48], [Pa], color="red", marker="x", s=90, zorder=4, label=f"P(48) estimado = {Pa:.4f} mm")
    plt.scatter([48], [P_real], color="green", marker="o", s=50, zorder=4, label=f"P(48) real = {P_real:.1f} mm")
    plt.xlabel("t [h]")
    plt.ylabel("P(t) [mm]")
    plt.title("P1 - Reconstruccion de la lluvia acumulada en Talca (t=48 h)")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p1_interpolacion_newton.png"), dpi=150)
    plt.show()
