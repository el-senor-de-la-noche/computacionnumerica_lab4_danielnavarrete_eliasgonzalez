"""
Laboratorio 4 - Calculo Numerico
P3 - Tasas de variacion (diferenciacion numerica, formula central de 3 puntos)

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
SUPERFICIE_M2 = 232e6  # 232 km2


def leer(nombre, kx, ky):
    d = {}
    with open(os.path.join(ROOT, "data", nombre)) as f:
        for r in csv.DictReader(f):
            if r[ky] != "":
                d[int(r[kx])] = float(r[ky])
    return d


def derivada_central(f, t, h):
    """f'(t) ~ [f(t+h) - f(t-h)] / (2h)."""
    return (f[t + h] - f[t - h]) / (2 * h)


if __name__ == "__main__":
    P = leer("lluvia_talca.csv", "t_h", "P_mm")
    Q = leer("caudal_maule.csv", "t_dias", "Q_m3s")

    # --- Inciso 1 ---
    print("== P3.1 P'(t), h = 3 h ==")
    tiempos = [6, 18, 30, 54, 78]
    res = {}
    print(f"{'t [h]':>6} {'P(t+h)':>8} {'P(t-h)':>8} {'P_prime [mm/h]':>15}")
    for t in tiempos:
        res[t] = derivada_central(P, t, 3)
        print(f"{t:>6} {P[t + 3]:>8.1f} {P[t - 3]:>8.1f} {res[t]:>15.4f}")
    tmax = max(res, key=res.get)
    print(f"Mayor intensidad: t = {tmax} h con {res[tmax]:.4f} mm/h")

    # --- Inciso 2 ---
    print("\n== P3.2 P'(78) con h = 1 h (dato adicional) ==")
    P_h = dict(P)
    P_h[77], P_h[79] = 141.5, 148.7
    d1 = derivada_central(P_h, 78, 1)
    d3 = res[78]
    print(f"h = 1 h: (148.7 - 141.5)/2 = {d1:.4f} mm/h")
    print(f"h = 3 h: (P(81)-P(75))/6   = {d3:.4f} mm/h")
    print(f"Diferencia = {abs(d3 - d1):.4f} mm/h")

    # --- Inciso 3 ---
    print("\n== P3.3 Conversion a m3/h sobre Talca ==")
    i = res[tmax]
    vol_h = i / 1000 * SUPERFICIE_M2
    print(f"{i:.4f} mm/h = {i / 1000:.6f} m/h; area = {SUPERFICIE_M2:.0f} m2")
    print(f"Caudal de lluvia = {vol_h:,.4f} m3/h  ({vol_h / 3600:,.4f} m3/s)")

    # --- Inciso 4 ---
    print("\n== P3.4 Q'(t), h = 1 dia ==")
    dq = {}
    print(f"{'t [d]':>6} {'Q(t+1)':>10} {'Q(t-1)':>10} {'Q_prime [(m3/s)/d]':>20}")
    for t in range(1, 8):
        dq[t] = derivada_central(Q, t, 1)
        print(f"{t:>6} {Q[t + 1]:>10.2f} {Q[t - 1]:>10.2f} {dq[t]:>20.4f}")
    sube = max(dq, key=dq.get)
    baja = min(dq, key=dq.get)
    print(f"Subio mas rapido: dia t = {sube} ({dq[sube]:.4f} (m3/s)/dia)")
    print(f"Bajo mas rapido : dia t = {baja} ({dq[baja]:.4f} (m3/s)/dia)")
    for t in range(1, 7):
        if dq[t] * dq[t + 1] < 0:
            print(f"Q' cambia de signo entre t = {t} y t = {t + 1} ({dq[t]:.2f} -> {dq[t + 1]:.2f})")

    # ---------------- results/ (tablas) ----------------
    with open(os.path.join(RESULTS, "p3_tabla_P_prima.md"), "w", encoding="utf-8") as f:
        f.write("| t [h] | P(t+h) [mm] | P(t-h) [mm] | P'(t) [mm/h] |\n|---|---|---|---|\n")
        for t in tiempos:
            f.write(f"| {t} | {P[t + 3]:.1f} | {P[t - 3]:.1f} | {res[t]:.4f} |\n")
        f.write(f"\nP'(78) con h = 1 h: {d1:.4f} mm/h (con h = 3 h: {d3:.4f} mm/h)\n")
        f.write(f"\nMayor intensidad: {i:.4f} mm/h = {vol_h:,.4f} m3/h sobre Talca\n")
    with open(os.path.join(RESULTS, "p3_tabla_Q_prima.md"), "w", encoding="utf-8") as f:
        f.write("| t [dias] | Q(t+1) [m3/s] | Q(t-1) [m3/s] | Q'(t) [(m3/s)/dia] |\n|---|---|---|---|\n")
        for t in range(1, 8):
            f.write(f"| {t} | {Q[t + 1]:.2f} | {Q[t - 1]:.2f} | {dq[t]:.4f} |\n")
    with open(os.path.join(RESULTS, "p3_derivadas.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["serie", "t", "derivada", "unidad"])
        for t in tiempos:
            w.writerow(["P_prima_h3", t, f"{res[t]:.4f}", "mm/h"])
        w.writerow(["P_prima_h1", 78, f"{d1:.4f}", "mm/h"])
        for t in range(1, 8):
            w.writerow(["Q_prima", t, f"{dq[t]:.4f}", "(m3/s)/dia"])

    # ---------------- Grafico 1: intensidad de la lluvia ----------------
    tt = [t for t in range(3, 94, 3) if (t - 3) in P and (t + 3) in P]
    plt.figure("P3 - Intensidad de la lluvia", figsize=(8, 4.5))
    plt.plot(tt, [derivada_central(P, t, 3) for t in tt], "o-", color="tab:blue", label="P'(t), h = 3 h")
    plt.scatter(tiempos, [res[t] for t in tiempos], color="red", zorder=3, label="Puntos pedidos")
    plt.scatter([78], [d1], color="green", marker="s", zorder=4, label=f"P'(78), h = 1 h = {d1:.2f}")
    plt.xlabel("t [h]")
    plt.ylabel("i(t) = P'(t) [mm/h]")
    plt.title("P3 - Intensidad de la lluvia en Talca")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p3_intensidad_lluvia.png"), dpi=150)

    # ---------------- Grafico 2: velocidad de cambio del caudal ----------------
    plt.figure("P3 - Q'(t) del Maule", figsize=(8, 4.5))
    plt.axhline(0, color="k", lw=0.8)
    plt.bar(list(dq.keys()), list(dq.values()),
            color=["tab:red" if v > 0 else "tab:blue" for v in dq.values()])
    plt.xlabel("t [dias desde 22-jun]")
    plt.ylabel("Q'(t) [(m3/s)/dia]")
    plt.title("P3 - Velocidad de cambio del caudal del Maule")
    plt.grid(alpha=0.3, axis="y")
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p3_Q_prima.png"), dpi=150)

    plt.show()
