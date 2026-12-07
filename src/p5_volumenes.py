"""
Laboratorio 4 - Calculo Numerico
P5 - Volumenes llovidos sobre Talca y analisis critico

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
SUPERFICIE_M2 = 232e6      # 232 km2
PISCINA_M3 = 2500.0        # piscina olimpica


def leer_lluvia():
    d = {}
    with open(os.path.join(ROOT, "data", "lluvia_talca.csv")) as f:
        for r in csv.DictReader(f):
            if r["P_mm"] != "":
                d[int(r["t_h"])] = float(r["P_mm"])
    return d


def newton_eval(x, y, t):
    """Interpolacion de Newton (diferencias divididas), autocontenida."""
    n = len(x)
    coef = list(y)
    for k in range(1, n):
        for i in range(n - 1, k - 1, -1):
            coef[i] = (coef[i] - coef[i - 1]) / (x[i] - x[i - k])
    res = coef[-1]
    for i in range(n - 2, -1, -1):
        res = res * (t - x[i]) + coef[i]
    return res


if __name__ == "__main__":
    P = leer_lluvia()

    # --- Inciso 1 ---
    print("== P5.1 Volumen total llovido sobre Talca ==")
    P96 = P[96]
    V = P96 / 1000 * SUPERFICIE_M2
    piscinas = V / PISCINA_M3
    print(f"P(96) = {P96} mm = {P96 / 1000:.4f} m ; area = {SUPERFICIE_M2:,.0f} m2")
    print(f"V = {V:,.4f} m3")
    print(f"Piscinas olimpicas = {piscinas:,.4f}")

    # --- Inciso 2 ---
    print("\n== P5.2 Lluvia diaria 23 y 24 de junio ==")
    S = [39, 42, 45, 51, 54]
    P48_est = newton_eval(S, [P[s] for s in S], 48)
    P48_real = 82.4
    filas = []
    for nombre, p48 in (("estimado", P48_est), ("real", P48_real)):
        d23 = p48 - P[24]
        d24 = P[72] - p48
        filas.append((nombre, p48, d23, d24))
        print(f"P(48) {nombre} = {p48:.4f} mm | 23-jun = P(48)-P(24) = {d23:.4f} mm | 24-jun = P(72)-P(48) = {d24:.4f} mm")
    c23 = filas[1][2] - filas[0][2]
    c24 = filas[1][3] - filas[0][3]
    print(f"Cambio 23-jun (real - estimado) = {c23:+.4f} mm")
    print(f"Cambio 24-jun (real - estimado) = {c24:+.4f} mm")
    print(f"Suma 23+24 = {P[72] - P[24]:.4f} mm (P(48) se cancela)")

    # --- Inciso 3 ---
    print("\n== P5.3 Verificacion: P(96)-P(0) = integral de i(t) ==")
    Pv = dict(P)
    Pv[48] = P48_real
    tt = list(range(0, 97, 3))
    total = 0.0
    for a, b in zip(tt[:-1], tt[1:]):
        i_tramo = (Pv[b] - Pv[a]) / (b - a)   # intensidad media del tramo [mm/h]
        total += i_tramo * (b - a)
    print(f"Suma de intensidad media * dt = {total:.4f} mm")
    print(f"P(96) - P(0)                  = {P[96] - P[0]:.4f} mm")

    # ---------------- results/ (tablas) ----------------
    with open(os.path.join(RESULTS, "p5_volumenes.md"), "w", encoding="utf-8") as f:
        f.write("## P5.1 Volumen total llovido sobre Talca\n\n| Concepto | Valor |\n|---|---|\n")
        f.write(f"| P(96) | {P96:.4f} mm |\n| Superficie | {SUPERFICIE_M2:,.0f} m2 |\n")
        f.write(f"| Volumen | {V:,.4f} m3 |\n| Piscinas olimpicas (2.500 m3) | {piscinas:,.4f} |\n\n")
        f.write("## P5.2 Lluvia diaria\n\n| P(48) usado | P(48) [mm] | 23-jun [mm] | 24-jun [mm] |\n|---|---|---|---|\n")
        for nombre, p48, d23, d24 in filas:
            f.write(f"| {nombre} | {p48:.4f} | {d23:.4f} | {d24:.4f} |\n")
        f.write(f"| cambio (real - estimado) | {P48_real - P48_est:+.4f} | {c23:+.4f} | {c24:+.4f} |\n\n")
        f.write("## P5.3 Teorema Fundamental\n\n| Concepto | Valor |\n|---|---|\n")
        f.write(f"| Suma de i(t)*dt | {total:.4f} mm |\n| P(96) - P(0) | {P[96] - P[0]:.4f} mm |\n")

    # ---------------- Grafico 1: lluvia acumulada ----------------
    ts = sorted(P.keys())
    plt.figure("P5 - Lluvia acumulada", figsize=(8, 4.5))
    plt.plot(ts, [P[t] for t in ts], "o-", ms=3, label="Datos Tabla 1")
    plt.scatter([48], [P48_est], color="red", marker="x", s=80, zorder=4, label=f"P(48) estimado = {P48_est:.2f} mm")
    plt.scatter([48], [P48_real], color="green", s=45, zorder=4, label="P(48) real = 82,40 mm")
    plt.xlabel("t [h]")
    plt.ylabel("P(t) [mm]")
    plt.title("Lluvia acumulada en Talca")
    plt.grid(alpha=0.3)
    plt.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p5_lluvia_acumulada.png"), dpi=150)

    # ---------------- Grafico 2: lluvia por dia ----------------
    dias = ["22-jun", "23-jun", "24-jun", "25-jun"]
    acum_est = {0: 0.0, 24: P[24], 48: P48_est, 72: P[72], 96: P[96]}
    acum_real = {0: 0.0, 24: P[24], 48: P48_real, 72: P[72], 96: P[96]}
    llov_est = [acum_est[h + 24] - acum_est[h] for h in (0, 24, 48, 72)]
    llov_real = [acum_real[h + 24] - acum_real[h] for h in (0, 24, 48, 72)]
    x = range(4)
    plt.figure("P5 - Lluvia por dia", figsize=(8, 4.5))
    plt.bar([i - 0.2 for i in x], llov_est, 0.4, label="con P(48) estimado")
    plt.bar([i + 0.2 for i in x], llov_real, 0.4, label="con P(48) real")
    plt.xticks(list(x), dias)
    plt.ylabel("Lluvia diaria [mm]")
    plt.title("Lluvia por dia")
    plt.grid(alpha=0.3, axis="y")
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p5_lluvia_por_dia.png"), dpi=150)

    plt.show()
