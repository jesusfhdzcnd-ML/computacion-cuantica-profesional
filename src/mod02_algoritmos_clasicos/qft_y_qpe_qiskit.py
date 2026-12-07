"""
Módulo 02: Transformada Cuántica de Fourier (QFT) y Estimación de Fase (QPE)
=============================================================================
Implementa explícitamente QFT, QFT^-1 y QPE en Qiskit 1.x/2.x sobre AerSimulator.
Verifica:
  1. Caso diádico exacto: phi = 5/16 con t = 4 qubits -> probabilidad = 1.0.
  2. Caso no diádico: phi = 1/3 con t = 6 qubits -> pico en 21/64,
     error < 2^-t y probabilidad del pico >= 4/pi^2 (~0.4053).
"""

from __future__ import annotations

import sys

import numpy as np
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


def build_qft_circuit(n_qubits: int, inverse: bool = False) -> QuantumCircuit:
    """
    Construye la QFT (o QFT^dagger) sobre `n_qubits` en orden estándar de registro.
    """
    qc = QuantumCircuit(n_qubits, name="IQFT" if inverse else "QFT")
    if not inverse:
        for target in range(n_qubits - 1, -1, -1):
            qc.h(target)
            for control in range(target):
                k = target - control + 1
                qc.cp(2.0 * np.pi / (2**k), control, target)
        for i in range(n_qubits // 2):
            qc.swap(i, n_qubits - 1 - i)
    else:
        for i in range(n_qubits // 2):
            qc.swap(i, n_qubits - 1 - i)
        for target in range(n_qubits):
            for control in range(target):
                k = target - control + 1
                qc.cp(-2.0 * np.pi / (2**k), control, target)
            qc.h(target)
    return qc


def build_qpe_circuit(num_counting: int, phase_phi: float) -> QuantumCircuit:
    """
    Construye el circuito QPE para U = P(2*pi*phi) actuando sobre el autoestado |1>.
    Los qubits [0 .. num_counting-1] son el registro de conteo; el qubit
    `num_counting` es el registro de estado inicializado en |1>.
    """
    qc = QuantumCircuit(num_counting + 1, num_counting)
    target_qubit = num_counting

    # Preparar autoestado |1> de la compuerta de fase P(theta)|1> = e^{i theta}|1>
    qc.x(target_qubit)
    qc.h(range(num_counting))

    # Potencias controladas U^{2^j}: en convención little-endian de Qiskit,
    # el qubit j representa el bit de peso 2^j.
    angle = 2.0 * np.pi * phase_phi
    for j in range(num_counting):
        qc.cp(angle * (2**j), j, target_qubit)

    # Aplicar IQFT en el registro de conteo
    iqft = build_qft_circuit(num_counting, inverse=True)
    qc.append(iqft, range(num_counting))
    qc.measure(range(num_counting), range(num_counting))
    return qc


def run_qpe_experiment(
    num_counting: int, phase_phi: float, shots: int = 4096
) -> tuple[str, float, float]:
    """Ejecuta QPE en AerSimulator y devuelve (bitstring_top, phi_est, prob_top)."""
    sim = AerSimulator()
    qc = build_qpe_circuit(num_counting, phase_phi)
    # Transpilación ligera para descomponer la subrutina IQFT
    from qiskit import transpile

    qc_t = transpile(qc, sim)
    result = sim.run(qc_t, shots=shots, seed_simulator=42).result()
    counts = result.get_counts()

    top_bits, top_count = max(counts.items(), key=lambda kv: kv[1])
    # En Qiskit, los bitstrings tienen qubit más significativo a la izquierda
    m_est = int(top_bits, 2)
    phi_est = m_est / (2**num_counting)
    prob_top = top_count / shots
    return top_bits, phi_est, prob_top


def main() -> None:
    print("=" * 68)
    print("MÓDULO 02: TRANSFORMADA CUÁNTICA DE FOURIER Y ESTIMACIÓN DE FASE")
    print("=" * 68)

    # Caso 1: Fase diádica exacta phi = 5/16 = 0.3125 (binario 0101)
    bits1, est1, prob1 = run_qpe_experiment(num_counting=4, phase_phi=5.0 / 16.0)
    print(
        f"[Caso 1: Diádico]    phi=5/16=0.312500 | bitstring={bits1} | "
        f"phi_est={est1:.6f} | P={prob1:.4f}"
    )
    assert bits1 == "0101"
    assert np.isclose(est1, 5.0 / 16.0, atol=1e-12)
    assert np.isclose(prob1, 1.0, atol=1e-12)

    # Caso 2: Fase no diádica phi = 1/3 con t = 6 qubits
    t = 6
    phi_true = 1.0 / 3.0
    bits2, est2, prob2 = run_qpe_experiment(num_counting=t, phase_phi=phi_true, shots=8192)
    err2 = abs(est2 - phi_true)
    bound_prob = 4.0 / (np.pi**2)
    print(
        f"[Caso 2: No diádico] phi=1/3={phi_true:.6f} | bitstring={bits2} "
        f"(m={int(bits2, 2)}/64) | phi_est={est2:.6f} | err={err2:.6f} | P={prob2:.4f}"
    )
    assert err2 < 2.0 ** (-t)
    assert prob2 >= bound_prob - 0.02  # Cota teórica 4/pi^2 ~ 0.4053

    print("\n[OK] QFT y QPE verificados correctamente en Qiskit Aer.")


if __name__ == "__main__":
    main()
