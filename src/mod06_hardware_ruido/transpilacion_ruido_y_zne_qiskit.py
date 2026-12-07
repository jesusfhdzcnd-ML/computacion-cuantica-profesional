"""
Módulo 06: Transpilación Física, Modelo de Ruido y Mitigación ZNE (Qiskit)
==========================================================================
1. Construye un modelo de ruido realista en Qiskit Aer (depolarizing 1Q/2Q,
   relajación térmica T1/T2 y ReadoutError del 2%).
2. Compara transpilación sobre topología lineal de 5 qubits con
   optimization_level=0 vs optimization_level=3.
3. Aplica mitigación de lectura (inversión de matriz de confusión) y
   Zero-Noise Extrapolation (ZNE) mediante folding unitario (lambda = 1, 3, 5)
   sobre un circuito de paridad cuyo valor ideal <Z_0 Z_1 Z_2 Z_3> = +1.0,
   verificando la reducción del sesgo respecto al valor ideal.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from qiskit import QuantumCircuit, transpile
from qiskit.transpiler import CouplingMap
from qiskit_aer import AerSimulator
from qiskit_aer.noise import (
    NoiseModel,
    ReadoutError,
    depolarizing_error,
    thermal_relaxation_error,
)

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"


def build_realistic_noise_model() -> NoiseModel:
    """Modelo de ruido superconductor realista con 1Q, 2Q, T1/T2 y lectura."""
    noise_model = NoiseModel()
    t1 = 80e3  # 80 us en ns
    t2 = 60e3  # 60 us en ns
    t_1q = 40.0
    t_2q = 250.0

    err_1q = depolarizing_error(0.001, 1).compose(thermal_relaxation_error(t1, t2, t_1q))
    err_2q = depolarizing_error(0.015, 2).compose(
        thermal_relaxation_error(t1, t2, t_2q).tensor(thermal_relaxation_error(t1, t2, t_2q))
    )

    noise_model.add_all_qubit_quantum_error(err_1q, ["rz", "sx", "x", "rx", "ry", "h"])
    noise_model.add_all_qubit_quantum_error(err_2q, ["cx"])

    p_ro = 0.02
    ro_err = ReadoutError([[1.0 - p_ro, p_ro], [p_ro, 1.0 - p_ro]])
    noise_model.add_all_qubit_readout_error(ro_err)
    return noise_model


def build_benchmark_core(n_qubits: int = 4) -> QuantumCircuit:
    """
    Construye un circuito unitario U * U^dagger de 4 qubits con acoplamiento
    no local (0<->3, 1<->2) para poner a prueba routing y mitigación.
    Valor ideal de <Z_0 Z_1 Z_2 Z_3> = +1.0.
    """
    u = QuantumCircuit(n_qubits)
    for layer in range(2):
        for q in range(n_qubits):
            u.ry(0.45 + 0.2 * layer, q)
        u.cx(0, 3)
        u.cx(1, 2)
        u.cx(0, 2)
        u.cx(1, 3)

    core = QuantumCircuit(n_qubits, name="Core")
    core.compose(u, inplace=True)
    core.compose(u.inverse(), inplace=True)
    return core


def parity_expectation_from_probs(probs: np.ndarray, n_qubits: int) -> float:
    """Calcula <Z^{\otimes n}> a partir del vector de probabilidades en {0..2^n-1}."""
    exp_val = 0.0
    for idx, p in enumerate(probs):
        parity = bin(idx).count("1") % 2
        exp_val += p * (1.0 if parity == 0 else -1.0)
    return float(exp_val)


def counts_to_probs(counts: dict[str, int], n_qubits: int) -> np.ndarray:
    """Convierte diccionario de conteos Qiskit a vector de probabilidades de tamaño 2^n."""
    total = sum(counts.values())
    probs = np.zeros(2**n_qubits, dtype=np.float64)
    for bitstr, cnt in counts.items():
        probs[int(bitstr, 2)] = cnt / total
    return probs


def calibrate_readout_matrix(sim: AerSimulator, n_qubits: int, shots: int = 4096) -> np.ndarray:
    """Calibra la matriz de confusión de lectura M (2^n x 2^n) con circuitos base."""
    dim = 2**n_qubits
    cal_circuits = []
    for state_idx in range(dim):
        qc = QuantumCircuit(n_qubits, n_qubits)
        bits = format(state_idx, f"0{n_qubits}b")[::-1]
        for q, b in enumerate(bits):
            if b == "1":
                qc.x(q)
        qc.measure(range(n_qubits), range(n_qubits))
        cal_circuits.append(qc)

    res = sim.run(cal_circuits, shots=shots, seed_simulator=100).result()
    m_mat = np.zeros((dim, dim), dtype=np.float64)
    for j in range(dim):
        m_mat[:, j] = counts_to_probs(res.get_counts(j), n_qubits)
    return m_mat


def fold_circuit(core_transpiled: QuantumCircuit, scale_factor: int) -> QuantumCircuit:
    """
    Folding global sin optimizar: U -> U (U^dagger U)^k donde lambda = 2k + 1.
    """
    assert scale_factor % 2 == 1 and scale_factor >= 1
    k = (scale_factor - 1) // 2
    n_qubits = core_transpiled.num_qubits
    qc = QuantumCircuit(n_qubits, n_qubits)
    qc.compose(core_transpiled, inplace=True)
    inv_core = core_transpiled.inverse()
    # Las barreras impiden que el transpilador o simulador fusione y cancele
    # algebraicamente los pares U^dagger U: en ZNE queremos mantener intacta la
    # secuencia física plegada para escalar el ruido efectivo por un factor lambda = 2k + 1.
    for _ in range(k):
        qc.barrier()
        qc.compose(inv_core, inplace=True)
        qc.barrier()
        qc.compose(core_transpiled, inplace=True)
    qc.measure(range(n_qubits), range(n_qubits))
    return qc


def main() -> None:
    print("=" * 68)
    print("MÓDULO 06: TRANSPILACIÓN EN TOPOLOGÍA LINEAL, RUIDO Y ZNE")
    print("=" * 68)

    n_qubits = 4
    core = build_benchmark_core(n_qubits)
    cmap = CouplingMap.from_line(n_qubits)
    basis_gates = ["rz", "sx", "x", "cx"]

    # Comparación de niveles de transpilación
    t_lv0 = transpile(core, basis_gates=basis_gates, coupling_map=cmap, optimization_level=0, seed_transpiler=42)
    t_lv3 = transpile(core, basis_gates=basis_gates, coupling_map=cmap, optimization_level=3, seed_transpiler=42)
    cx_0 = t_lv0.count_ops().get("cx", 0)
    cx_3 = t_lv3.count_ops().get("cx", 0)
    print(
        f"[Transpilación Lineal] opt_level=0: depth={t_lv0.depth()}, CX={cx_0} | "
        f"opt_level=3: depth={t_lv3.depth()}, CX={cx_3}"
    )
    assert cx_3 <= cx_0

    # Usamos optimization_level=1 antes del folding para compilar al coupling map lineal
    # preservando el bloque unitario (optimization_level=3 detectaría U*U^dagger = I
    # y colapsaría todo el circuito a profundidad 0, eliminando la señal de prueba).
    core_for_noise = transpile(core, basis_gates=basis_gates, coupling_map=cmap, optimization_level=1, seed_transpiler=42)
    noise_model = build_realistic_noise_model()
    sim_noisy = AerSimulator(noise_model=noise_model)

    # 1. Calibración de matriz de lectura
    m_ro = calibrate_readout_matrix(sim_noisy, n_qubits, shots=4096)
    m_ro_inv = np.linalg.inv(m_ro)

    # 2. Barrido ZNE para lambda in {1, 3, 5}
    lambdas = np.array([1.0, 3.0, 5.0])
    shots = 16384
    raw_vals = []
    rem_vals = []

    for lam in lambdas:
        qc_folded = fold_circuit(core_for_noise, int(lam))
        # Ejecutar sin re-optimizar los pliegues
        counts = sim_noisy.run(qc_folded, shots=shots, seed_simulator=42 + int(lam)).result().get_counts()
        p_raw = counts_to_probs(counts, n_qubits)
        p_rem = np.clip(m_ro_inv @ p_raw, 0.0, 1.0)
        p_rem /= np.sum(p_rem)

        e_raw = parity_expectation_from_probs(p_raw, n_qubits)
        e_rem = parity_expectation_from_probs(p_rem, n_qubits)
        raw_vals.append(e_raw)
        rem_vals.append(e_rem)
        print(f"  lambda={int(lam)} | <Z^4>_raw={e_raw:.4f} | <Z^4>_REM={e_rem:.4f}")

    # Extrapolación lineal y cuadrática (Richardson) a lambda = 0
    coef_lin = np.polyfit(lambdas, rem_vals, 1)
    zne_linear = float(np.polyval(coef_lin, 0.0))
    # Richardson exacta para (1, 3, 5) -> 0
    zne_quad = float(np.polyval(np.polyfit(lambdas, rem_vals, 2), 0.0))

    ideal_val = 1.0
    bias_raw = abs(ideal_val - raw_vals[0])
    bias_rem = abs(ideal_val - rem_vals[0])
    bias_zne_lin = abs(ideal_val - zne_linear)
    bias_zne_quad = abs(ideal_val - zne_quad)

    print(f"\n  Valor Ideal:              {ideal_val:.4f}")
    print(f"  Crudo (lambda=1):         {raw_vals[0]:.4f} (sesgo={bias_raw:.4f})")
    print(f"  Mitigación Lectura (REM): {rem_vals[0]:.4f} (sesgo={bias_rem:.4f})")
    print(f"  REM + ZNE Lineal:         {zne_linear:.4f} (sesgo={bias_zne_lin:.4f})")
    print(f"  REM + ZNE Richardson:     {zne_quad:.4f} (sesgo={bias_zne_quad:.4f})")

    assert bias_rem < bias_raw
    assert min(bias_zne_lin, bias_zne_quad) < bias_rem

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    lam_grid = np.linspace(0.0, 5.2, 100)
    ax.plot(lambdas, raw_vals, "o--", color="gray", label="Crudo (sin mitigación)")
    ax.plot(lambdas, rem_vals, "s", color="navy", markersize=8, label="Con Mitigación de Lectura (REM)")
    ax.plot(lam_grid, np.polyval(coef_lin, lam_grid), "-", color="teal", lw=1.8, label=f"ZNE Lineal -> {zne_linear:.3f}")
    ax.plot(
        lam_grid,
        np.polyval(np.polyfit(lambdas, rem_vals, 2), lam_grid),
        "--",
        color="crimson",
        lw=1.8,
        label=f"ZNE Richardson -> {zne_quad:.3f}",
    )
    ax.scatter([0.0], [ideal_val], color="gold", edgecolor="black", s=120, zorder=6, label="Valor Ideal (1.000)")
    ax.set_xlabel(r"Factor de escala de ruido $\lambda$")
    ax.set_ylabel(r"Valor esperado $\langle Z_0 Z_1 Z_2 Z_3 \rangle$")
    ax.set_title("Mitigación de Errores: REM + Zero-Noise Extrapolation (ZNE)")
    ax.set_xlim(-0.2, 5.4)
    ax.grid(alpha=0.3)
    ax.legend(frameon=True)
    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod06_zne_mitigacion.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica ZNE guardada en: {out_path}")


if __name__ == "__main__":
    main()
