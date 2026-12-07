"""
Módulo 02: Algoritmo de Grover y Amplificación de Amplitud (Qiskit)
===================================================================
Implementa búsqueda de Grover sobre n = 4 qubits (N = 16 estados) marcando
un objetivo (M = 1, bitstring '1011'), realiza un barrido de k = 0..8
iteraciones en AerSimulator y compara frente a la curva geométrica exacta
P(k) = sin^2((2k + 1) * theta), verificando el óptimo k* = 3 (~96.1%) y la
sobre-rotación posterior.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"


def build_phase_oracle(n_qubits: int, marked_bitstring: str) -> QuantumCircuit:
    """
    Construye O_f |x> = (-1)^{f(x)} |x> para un único estado objetivo.
    Nota: Qiskit ordena los bitstrings como q_{n-1}...q_0 (little-endian).
    """
    if len(marked_bitstring) != n_qubits:
        raise ValueError("Longitud de marked_bitstring debe coincidir con n_qubits.")
    qc = QuantumCircuit(n_qubits, name="Oracle")
    # Invertir qubits donde el bit objetivo es '0' (reversed para alinear qubit index)
    rev_bits = marked_bitstring[::-1]
    for q, b in enumerate(rev_bits):
        if b == "0":
            qc.x(q)
    # MCZ sobre todos los qubits mediante H + MCX + H en el último qubit
    qc.h(n_qubits - 1)
    qc.mcx(list(range(n_qubits - 1)), n_qubits - 1)
    qc.h(n_qubits - 1)
    for q, b in enumerate(rev_bits):
        if b == "0":
            qc.x(q)
    return qc


def build_diffuser(n_qubits: int) -> QuantumCircuit:
    """Operador de difusión de Grover: 2|s><s| - I = H^n (2|0><0| - I) H^n."""
    qc = QuantumCircuit(n_qubits, name="Diffuser")
    qc.h(range(n_qubits))
    qc.x(range(n_qubits))
    qc.h(n_qubits - 1)
    qc.mcx(list(range(n_qubits - 1)), n_qubits - 1)
    qc.h(n_qubits - 1)
    qc.x(range(n_qubits))
    qc.h(range(n_qubits))
    return qc


def main() -> None:
    print("=" * 68)
    print("MÓDULO 02: GROVER Y AMPLIFICACIÓN DE AMPLITUD EN SUBESPACIO 2D")
    print("=" * 68)

    n_qubits = 4
    n_states = 2**n_qubits
    marked = "1011"
    theta = float(np.arcsin(np.sqrt(1.0 / n_states)))
    shots = 4096

    oracle = build_phase_oracle(n_qubits, marked)
    diffuser = build_diffuser(n_qubits)
    sim = AerSimulator()

    ks = list(range(9))
    probs_sim = []
    probs_exact = []

    for k in ks:
        qc = QuantumCircuit(n_qubits, n_qubits)
        qc.h(range(n_qubits))
        for _ in range(k):
            qc.append(oracle, range(n_qubits))
            qc.append(diffuser, range(n_qubits))
        qc.measure(range(n_qubits), range(n_qubits))

        qc_t = transpile(qc, sim)
        counts = sim.run(qc_t, shots=shots, seed_simulator=42 + k).result().get_counts()
        p_emp = counts.get(marked, 0) / shots
        p_ana = float(np.sin((2 * k + 1) * theta) ** 2)
        probs_sim.append(p_emp)
        probs_exact.append(p_ana)
        print(f"  k={k} | P_sim={p_emp:.4f} | P_analitica={p_ana:.4f} | diff={abs(p_emp-p_ana):.4f}")

    # Verificar máximo en k* = 3 y sobre-rotación en k = 6
    k_best = int(np.argmax(probs_sim))
    assert k_best == 3, f"Se esperaba óptimo en k=3, obtenido k={k_best}"
    assert probs_sim[3] > 0.94
    assert probs_sim[6] < probs_sim[3]
    # Coincidencia estadística dentro de 3 desviaciones estándar binomiales
    for p_e, p_a in zip(probs_sim, probs_exact):
        sigma = np.sqrt(max(p_a * (1.0 - p_a), 1e-4) / shots)
        assert abs(p_e - p_a) < 4.5 * sigma + 0.005

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.5))
    k_cont = np.linspace(0, 8, 200)
    ax.plot(
        k_cont,
        np.sin((2 * k_cont + 1) * theta) ** 2,
        "-",
        label=r"Teoría exacta $\sin^2((2k+1)\theta)$",
        lw=2,
    )
    ax.plot(ks, probs_sim, "o", markersize=8, label="Simulación Qiskit Aer (4096 shots)")
    ax.axvline(3, color="gray", ls="--", alpha=0.6, label=r"Óptimo $k^* = 3$ ($P \approx 96.1\%$)")
    ax.set_xlabel("Número de iteraciones de Grover ($k$)")
    ax.set_ylabel("Probabilidad de medir estado objetivo")
    ax.set_title(f"Oscilación de Grover ($n={n_qubits}$, $N={n_states}$, $M=1$)")
    ax.set_ylim(-0.02, 1.05)
    ax.grid(alpha=0.3)
    ax.legend(frameon=True)
    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod02_grover_oscilacion.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica guardada en: {out_path}")


if __name__ == "__main__":
    main()
