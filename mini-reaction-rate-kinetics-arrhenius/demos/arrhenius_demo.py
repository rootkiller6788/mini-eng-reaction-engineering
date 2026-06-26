#!/usr/bin/env python3
"""
Arrhenius Plot Demo

Generates an Arrhenius plot visualization using standard output
that can be piped to gnuplot or similar tools.

Usage:
    python arrhenius_demo.py | gnuplot -p
    python arrhenius_demo.py > data.txt

This demonstrates:
  - Arrhenius linearity (ln(k) vs 1/T)
  - Effect of activation energy on slope
  - Non-Arrhenius curvature (modified Arrhenius, m != 0)
"""

import math
import sys

R = 8.314462618  # J/(mol*K)

def arrhenius_k(T, A, Ea):
    return A * math.exp(-Ea / (R * T))

def arrhenius_k_modified(T, A, Ea, m):
    return A * (T ** m) * math.exp(-Ea / (R * T))

def main():
    temps = [280 + i * 5 for i in range(25)]  # 280-400 K

    print("# Arrhenius Plot Demo Data")
    print("# Columns: T(K)  1/T(K^-1)  ln(k)_Ea=50  ln(k)_Ea=100  ln(k)_Ea=200  ln(k)_modified")
    print()

    # Three activation energies (kJ/mol)
    Ea_values = [50e3, 100e3, 200e3]
    A_values  = [1e10, 1e13, 1e16]

    dataset = []
    for T in temps:
        row = [T, 1.0/T]
        for i, Ea in enumerate(Ea_values):
            k = arrhenius_k(T, A_values[i], Ea)
            row.append(math.log(k))
        # Modified: m = 1.5 (curved Arrhenius plot)
        k_mod = arrhenius_k_modified(T, 1e8, 80e3, 1.5)
        row.append(math.log(k_mod))
        dataset.append(row)

    for row in dataset:
        print("  ".join(f"{v:.6f}" for v in row))

    print()
    print("# Arrhenius fit summary:")
    print(f"# R_gas = {R:.4f} J/(mol*K)")
    for i, Ea in enumerate(Ea_values):
        print(f"# Ea = {Ea/1000:.0f} kJ/mol, A = {A_values[i]:.1e}, "
              f"Arrhenius number at 300K = {Ea/(R*300):.1f}")

if __name__ == "__main__":
    main()
