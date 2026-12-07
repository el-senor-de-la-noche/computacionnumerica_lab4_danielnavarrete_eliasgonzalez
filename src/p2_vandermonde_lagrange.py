"""
Laboratorio 4 - Calculo Numerico
P2 - Peak de la crecida del Maule (Vandermonde y Lagrange)

Integrantes : Daniel Navarrete, Elias Gonzalez
Seccion     : 2
Profesor    : Juan Cabezas Contardo
"""
import csv
import math
import os
from datetime import datetime, timedelta

import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
RESULTS = os.path.join(ROOT, "results")
os.makedirs(RESULTS, exist_ok=True)


def leer_caudal():
    d = {}
    with open(os.path.join(ROOT, "data", "caudal_maule.csv")) as f:
        for r in csv.DictReader(f):
            d[int(r["t_dias"])] = float(r["Q_m3s"])
    return d


def resolver_gauss(A, B):
    """Eliminacion gaussiana con pivoteo parcial."""
    n = len(A)
    M = [A[i][:] + [B[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        for i in range(k + 1, n):
            m = M[i][k] / M[k][k]
            for j in range(k, n + 1):
                M[i][j] -= m * M[k][j]
    X = [0.0] * n
    for i in range(n - 1, -1, -1):
        X[i] = (M[i][n] - sum(M[i][j] * X[j] for j in range(i + 1, n))) / M[i][i]
    return X


def vandermonde(nodos, valores):
    """Devuelve (coeficientes [a_0..a_n], matriz A)."""
    n = len(nodos)
    A = [[x ** (n - 1 - j) for j in range(n)] for x in nodos]  # columnas: x^(n-1) ... 1
    print("Matriz A (columnas t^%d ... t^0):" % (n - 1))
    for fila, b in zip(A, valores):
        print("  " + "  ".join(f"{v:>8.1f}" for v in fila) + f" | {b:>10.2f}")
    X = resolver_gauss(A, valores)
    return X[::-1], A


def evaluar(coef, t):
    return sum(c * t ** k for k, c in enumerate(coef))


def lagrange(nodos, valores, t):
    total = 0.0
    for i, xi in enumerate(nodos):
        L = 1.0
        for j, xj in enumerate(nodos):
            if j != i:
                L *= (t - xj) / (xi - xj)
        total += valores[i] * L
    return total


def fecha(t_dias):
    return datetime(2023, 6, 22, 0, 0) + timedelta(days=t_dias)


def matriz_md(A, B):
    n = len(A)
    cab = " | ".join(f"t^{n - 1 - j}" for j in range(n))
    l = [f"| {cab} | Q(t) [m3/s] |", "|" + "---|" * (n + 1)]
    for fila, b in zip(A, B):
        l.append("| " + " | ".join(f"{v:.0f}" for v in fila) + f" | {b:.2f} |")
    return "\n".join(l)


if __name__ == "__main__":
    d = leer_caudal()

    # --- Inciso 1 ---
    S = [0, 1, 2, 3]
    Q = [d[s] for s in S]
    print("== P2.1 Sistema de Vandermonde 4x4 ==")
    a, A4 = vandermonde(S, Q)
    print(f"a3 = {a[3]:.4f}\na2 = {a[2]:.4f}\na1 = {a[1]:.4f}\na0 = {a[0]:.4f}")
    print(f"P3(t) = {a[3]:.4f} t^3 + {a[2]:.4f} t^2 + {a[1]:.4f} t + {a[0]:.4f}")

    # --- Inciso 2 ---
    print("\n== P2.2 Lagrange vs Vandermonde en t=2.5 ==")
    tv = 2.5
    pv = evaluar(a, tv)
    pl = lagrange(S, Q, tv)
    print(f"P3(2.5) Vandermonde = {pv:.4f} m3/s")
    print(f"P3(2.5) Lagrange    = {pl:.4f} m3/s")
    print(f"Diferencia = {abs(pv - pl):.2e}")

    # --- Inciso 3 ---
    print("\n== P2.3 Peak con grado 3 ==")
    A_, B_, C_ = 3 * a[3], 2 * a[2], a[1]
    disc = B_ ** 2 - 4 * A_ * C_
    r1 = (-B_ + math.sqrt(disc)) / (2 * A_)
    r2 = (-B_ - math.sqrt(disc)) / (2 * A_)
    print(f"P3'(t) = {A_:.4f} t^2 + {B_:.4f} t + {C_:.4f}")
    print(f"Discriminante = {disc:.4f}")
    print(f"Raices: t1 = {r1:.4f} d, t2 = {r2:.4f} d")
    for r in (r1, r2):
        seg = 6 * a[3] * r + 2 * a[2]
        print(f"  t={r:.4f}: P3''={seg:.4f} -> {'maximo' if seg < 0 else 'minimo'}; "
              f"{'dentro' if 0 <= r <= 3 else 'fuera'} de [0,3]")
    ts = [r for r in (r1, r2) if 6 * a[3] * r + 2 * a[2] < 0][0]
    qs = evaluar(a, ts)
    print(f"t* = {ts:.4f} d  -> {fecha(ts):%d-%m-%Y %H:%M} (GMT)")
    print(f"Q max = P3(t*) = {qs:.4f} m3/s")

    # --- Inciso 4 ---
    print("\n== P2.4 Peak con grado 2, nodos {1,2,3} ==")
    S2 = [1, 2, 3]
    Q2 = [d[s] for s in S2]
    b, A3 = vandermonde(S2, Q2)
    print(f"P2(t) = {b[2]:.4f} t^2 + {b[1]:.4f} t + {b[0]:.4f}")
    t2 = -b[1] / (2 * b[2])
    q2 = evaluar(b, t2)
    print(f"P2'(t)=0 -> t* = {t2:.4f} d -> {fecha(t2):%d-%m-%Y %H:%M} (GMT)")
    print(f"Q max = P2(t*) = {q2:.4f} m3/s")
    print(f"Diferencia de instante: {abs(ts - t2):.4f} d = {abs(ts - t2) * 24:.2f} h")
    print(f"Diferencia de caudal  : {abs(qs - q2):.4f} m3/s")
    print(f"Grado 3 con nodos [0,3]: t*={ts:.4f} -> {'interpolacion' if 0 <= ts <= 3 else 'extrapolacion'}")
    print(f"Grado 2 con nodos [1,3]: t*={t2:.4f} -> {'interpolacion' if 1 <= t2 <= 3 else 'extrapolacion'}")

    # ---------------- results/ (tablas) ----------------
    with open(os.path.join(RESULTS, "p2_vandermonde.md"), "w", encoding="utf-8") as f:
        f.write("# P2.1 Sistema AX = B (grado 3, nodos 0,1,2,3)\n\n")
        f.write(matriz_md(A4, Q) + "\n\n")
        f.write("| Coeficiente | Valor |\n|---|---|\n")
        for k in (3, 2, 1, 0):
            f.write(f"| a{k} | {a[k]:.4f} |\n")
        f.write("\n# P2.4 Sistema grado 2 (nodos 1,2,3)\n\n")
        f.write(matriz_md(A3, Q2) + "\n\n")
        f.write("| Coeficiente | Valor |\n|---|---|\n")
        for k in (2, 1, 0):
            f.write(f"| a{k} | {b[k]:.4f} |\n")
    with open(os.path.join(RESULTS, "p2_peak.md"), "w", encoding="utf-8") as f:
        f.write("| Polinomio | t* [dias] | Fecha y hora (GMT) | Q max [m3/s] | Tipo |\n|---|---|---|---|---|\n")
        f.write(f"| Grado 3, S={{0,1,2,3}} | {ts:.4f} | {fecha(ts):%d-%m-%Y %H:%M} | {qs:.4f} | interpolacion |\n")
        f.write(f"| Grado 2, S={{1,2,3}} | {t2:.4f} | {fecha(t2):%d-%m-%Y %H:%M} | {q2:.4f} | interpolacion |\n")
        f.write(f"\nVerificacion en t=2.5: Vandermonde = {pv:.4f} m3/s; Lagrange = {pl:.4f} m3/s\n")

    # ---------------- Grafico ----------------
    xs = [i * 0.01 for i in range(0, 301)]
    plt.figure("P2 - Peak de la crecida", figsize=(8, 5))
    plt.plot(xs, [evaluar(a, u) for u in xs], label="P3(t) (nodos 0-3)")
    xs2 = [1 + i * 0.01 for i in range(0, 201)]
    plt.plot(xs2, [evaluar(b, u) for u in xs2], "--", label="P2(t) (nodos 1-3)")
    plt.scatter(S, Q, color="k", zorder=3, label="Q diario (nodos)")
    plt.scatter([ts], [qs], color="red", marker="*", s=150, zorder=4, label=f"Peak P3: t*={ts:.4f} d, {qs:.1f} m3/s")
    plt.scatter([t2], [q2], color="orange", marker="*", s=150, zorder=4, label=f"Peak P2: t*={t2:.4f} d, {q2:.1f} m3/s")
    plt.xlabel("t [dias desde 22-jun]")
    plt.ylabel("Q(t) [m3/s]")
    plt.title("P2 - Peak de la crecida del Maule")
    plt.grid(alpha=0.3)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p2_peak_crecida.png"), dpi=150)
    plt.show()
