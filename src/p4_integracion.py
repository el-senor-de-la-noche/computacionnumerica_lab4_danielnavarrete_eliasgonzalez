"""
Laboratorio 4 - Calculo Numerico
P4 - Volumen evacuado por el Maule (Newton-Cotes compuesto por bloques)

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
H = 86400.0  # 1 dia en segundos
MM3 = 1e6


def leer_caudal():
    d = {}
    with open(os.path.join(ROOT, "data", "caudal_maule.csv")) as f:
        for r in csv.DictReader(f):
            d[int(r["t_dias"])] = float(r["Q_m3s"])
    return d


def trapecio(q, h):
    return sum(h / 2 * (q[i] + q[i + 1]) for i in range(len(q) - 1))


def simpson13(q, h):
    return sum(h / 3 * (q[i] + 4 * q[i + 1] + q[i + 2]) for i in range(0, len(q) - 1, 2))


def simpson38(q, h):
    return sum(3 * h / 8 * (q[i] + 3 * q[i + 1] + 3 * q[i + 2] + q[i + 3])
               for i in range(0, len(q) - 1, 3))


def boole(q, h):
    return sum(2 * h / 45 * (7 * q[i] + 32 * q[i + 1] + 12 * q[i + 2] + 32 * q[i + 3] + 7 * q[i + 4])
               for i in range(0, len(q) - 1, 4))


if __name__ == "__main__":
    d = leer_caudal()
    q = [d[t] for t in range(0, 13)]  # t = 0..12 -> 13 nodos
    print("Nodos Q(t), t=0..12 [m3/s]:", q)
    print(f"h = {H:.0f} s\n")

    V = {"trapecio": trapecio(q, H), "simpson13": simpson13(q, H),
         "simpson38": simpson38(q, H), "boole": boole(q, H)}
    nombres = {
        "trapecio": "P4.1 Trapecio (12 tramos)",
        "simpson13": "P4.2 Simpson 1/3 (6 bloques)",
        "simpson38": "P4.3 Simpson 3/8 (4 bloques)",
        "boole": "P4.4 Newton-Cotes n=4 / Boole (3 bloques)",
    }
    for k, v in V.items():
        print(f"{nombres[k]:<45}: V = {v:,.4f} m3 = {v / MM3:,.4f} Mm3")

    bl13 = [H / 3 * (q[i] + 4 * q[i + 1] + q[i + 2]) / MM3 for i in range(0, 12, 2)]
    bl38 = [3 * H / 8 * (q[i] + 3 * q[i + 1] + 3 * q[i + 2] + q[i + 3]) / MM3 for i in range(0, 12, 3)]
    blb = [2 * H / 45 * (7 * q[i] + 32 * q[i + 1] + 12 * q[i + 2] + 32 * q[i + 3] + 7 * q[i + 4]) / MM3
           for i in range(0, 12, 4)]
    print("\nAportes por bloque [Mm3]:")
    print("Simpson 1/3:", [round(x, 4) for x in bl13])
    print("Simpson 3/8:", [round(x, 4) for x in bl38])
    print("Boole      :", [round(x, 4) for x in blb])

    # --- Inciso 5 ---
    print("\n== P4.5 Exceso sobre caudal base ==")
    base_q = 268.15
    V_base = base_q * 12 * H
    exceso = V["simpson13"] - V_base
    colbun = 1544.0  # Mm3
    pct = exceso / MM3 / colbun * 100
    print(f"V_Simpson1/3 = {V['simpson13'] / MM3:,.4f} Mm3")
    print(f"V_base = {base_q} * 12 * 86400 = {V_base:,.4f} m3 = {V_base / MM3:,.4f} Mm3")
    print(f"Exceso = {exceso / MM3:,.4f} Mm3")
    print(f"Exceso / Colbun = {pct:.4f} %  (Colbun = {colbun} Mm3)")

    # ---------------- results/ (tablas) ----------------
    ref = V["simpson13"]
    with open(os.path.join(RESULTS, "p4_volumenes.md"), "w", encoding="utf-8") as f:
        f.write("| Regla | Bloques | Volumen [m3] | Volumen [Mm3] | Dif. vs Simpson 1/3 [%] |\n|---|---|---|---|---|\n")
        info = [("Trapecio", "12 tramos", "trapecio"), ("Simpson 1/3", "6 bloques de 2", "simpson13"),
                ("Simpson 3/8", "4 bloques de 3", "simpson38"), ("Newton-Cotes n=4", "3 bloques de 4", "boole")]
        for nom, bl, k in info:
            f.write(f"| {nom} | {bl} | {V[k]:,.4f} | {V[k] / MM3:,.4f} | {(V[k] - ref) / ref * 100:+.4f} |\n")
        f.write("\n## P4.5 Exceso sobre caudal base\n\n")
        f.write("| Concepto | Valor |\n|---|---|\n")
        f.write(f"| V Simpson 1/3 | {ref / MM3:,.4f} Mm3 |\n")
        f.write(f"| V base (268,15 m3/s x 12 d) | {V_base / MM3:,.4f} Mm3 |\n")
        f.write(f"| Exceso | {exceso / MM3:,.4f} Mm3 |\n")
        f.write(f"| Capacidad Colbun | {colbun:,.4f} Mm3 |\n")
        f.write(f"| Exceso / Colbun | {pct:.4f} % |\n")
    with open(os.path.join(RESULTS, "p4_aportes_por_bloque.md"), "w", encoding="utf-8") as f:
        for nom, lst, ini, paso in (("Simpson 1/3", bl13, 0, 2), ("Simpson 3/8", bl38, 0, 3), ("Newton-Cotes n=4", blb, 0, 4)):
            f.write(f"### {nom}\n\n| Bloque | Aporte [Mm3] |\n|---|---|\n")
            for j, x in enumerate(lst):
                f.write(f"| [{ini + j * paso}, {ini + (j + 1) * paso}] | {x:.4f} |\n")
            f.write("\n")

    # ---------------- Grafico 1: hidrograma ----------------
    ts = list(range(13))
    plt.figure("P4 - Hidrograma", figsize=(8, 4.5))
    plt.plot(ts, q, "o-", label="Q(t)")
    plt.fill_between(ts, q, alpha=0.25)
    plt.axhline(base_q, color="gray", ls="--", label="Caudal base 268,15 m3/s")
    plt.xlabel("t [dias desde 22-jun]")
    plt.ylabel("Q [m3/s]")
    plt.title("Hidrograma y area integrada (0-12 d)")
    plt.grid(alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p4_hidrograma.png"), dpi=150)

    # ---------------- Grafico 2: volumen por regla ----------------
    etiquetas = ["Trapecio", "Simpson 1/3", "Simpson 3/8", "NC n=4"]
    vals = [V[k] / MM3 for k in ("trapecio", "simpson13", "simpson38", "boole")]
    plt.figure("P4 - Volumen por regla", figsize=(8, 4.5))
    plt.bar(etiquetas, vals, color=["tab:blue", "tab:orange", "tab:green", "tab:red"])
    plt.ylim(min(vals) - 20, max(vals) + 10)
    for j, v in enumerate(vals):
        plt.text(j, v + 1, f"{v:,.2f}", ha="center")
    plt.ylabel("Volumen [Mm3]")
    plt.title("Volumen segun cada regla")
    plt.grid(alpha=0.3, axis="y")
    plt.tight_layout()
    plt.savefig(os.path.join(RESULTS, "p4_volumen_por_regla.png"), dpi=150)

    plt.show()
