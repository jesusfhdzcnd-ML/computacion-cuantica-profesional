"""
Módulo 01: Canales Cuánticos, Matriz de Choi y Métricas de Distancia
====================================================================
Implementa mapas CPTP mediante operadores de Kraus y verifica explícitamente
la positividad completa y preservación de traza mediante el isomorfismo de
Choi-Jamiołkowski. Calcula fidelidad de Uhlmann, distancia de traza y simula
la decoherencia continua bajo T1 (Amplitude Damping) y T_phi (Phase Damping).
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import sqrtm

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"

I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def amplitude_damping_channel(gamma: float) -> list[np.ndarray]:
    """Operadores de Kraus para relajación energética |1> -> |0> (T1)."""
    k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(1.0 - gamma)]], dtype=np.complex128)
    k1 = np.array([[0.0, np.sqrt(gamma)], [0.0, 0.0]], dtype=np.complex128)
    return [k0, k1]


def phase_damping_channel(lam: float) -> list[np.ndarray]:
    """Operadores de Kraus para dephasing puro (T_phi)."""
    k0 = np.array([[1.0, 0.0], [0.0, np.sqrt(1.0 - lam)]], dtype=np.complex128)
    k1 = np.array([[0.0, 0.0], [0.0, np.sqrt(lam)]], dtype=np.complex128)
    return [k0, k1]


def depolarizing_channel(p: float) -> list[np.ndarray]:
    """Operadores de Kraus para el canal depolarizante de 1 qubit."""
    k0 = np.sqrt(1.0 - 0.75 * p) * I2
    c = np.sqrt(0.25 * p)
    return [k0, c * X, c * Y, c * Z]


def apply_kraus(rho: np.ndarray, kraus_ops: list[np.ndarray]) -> np.ndarray:
    """Aplica el canal E(rho) = sum_k K_k rho K_k^dagger."""
    out = np.zeros_like(rho, dtype=np.complex128)
    for k in kraus_ops:
        out += k @ rho @ k.conj().T
    return out


def choi_matrix(kraus_ops: list[np.ndarray]) -> np.ndarray:
    """
    Construye la matriz de Choi J(E) = (I x E)(|Omega><Omega|)
    donde |Omega> = |00> + |11> (no normalizado).
    """
    d = kraus_ops[0].shape[0]
    omega = np.zeros((d * d, 1), dtype=np.complex128)
    for i in range(d):
        basis_ii = np.zeros((d, d), dtype=np.complex128)
        basis_ii[i, i] = 1.0
        omega += basis_ii.reshape(-1, 1)
    rho_omega = omega @ omega.conj().T

    # Aplicar (I x K_k) a |Omega><Omega|
    j_mat = np.zeros((d * d, d * d), dtype=np.complex128)
    id_d = np.eye(d, dtype=np.complex128)
    for k in kraus_ops:
        op = np.kron(id_d, k)
        j_mat += op @ rho_omega @ op.conj().T
    return j_mat


def verify_cptp(kraus_ops: list[np.ndarray], name: str) -> None:
    """Verifica completitud de Kraus y positividad de la matriz de Choi."""
    d = kraus_ops[0].shape[0]
    completeness = sum(k.conj().T @ k for k in kraus_ops)
    tp_err = float(np.linalg.norm(completeness - np.eye(d)))

    j_mat = choi_matrix(kraus_ops)
    min_eval = float(np.min(np.linalg.eigvalsh(0.5 * (j_mat + j_mat.conj().T))))
    # Traza parcial sobre el sistema de salida (ejes 1 y 3) debe dar I_d
    j_tensor = j_mat.reshape(d, d, d, d)
    tr_out = np.einsum("aibj->ab", j_tensor[:, :, :, :]).copy()
    # Mejor explícito: Tr_B(J)_{a,b} = sum_i J_{(a,i),(b,i)}
    tr_b = np.trace(j_tensor, axis1=1, axis2=3)
    choi_tp_err = float(np.linalg.norm(tr_b - np.eye(d)))

    print(
        f"  Canal {name:<22s} | ||sum K^dag K - I||={tp_err:.2e} | "
        f"min_eig(Choi)={min_eval:+.2e} | ||Tr_B(J)-I||={choi_tp_err:.2e}"
    )
    assert tp_err < 1e-12
    assert min_eval >= -1e-12
    assert choi_tp_err < 1e-12


def trace_distance(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Distancia de traza D(rho, sigma) = 0.5 * ||rho - sigma||_1."""
    diff = 0.5 * ((rho - sigma) + (rho - sigma).conj().T)
    svals = np.linalg.svd(diff, compute_uv=False)
    return float(0.5 * np.sum(svals))


def uhlmann_fidelity(rho: np.ndarray, sigma: np.ndarray) -> float:
    """Fidelidad de Uhlmann F(rho, sigma) = (Tr sqrt(sqrt(rho) sigma sqrt(rho)))^2."""
    sqrt_rho = sqrtm(rho)
    inner = sqrt_rho @ sigma @ sqrt_rho
    inner = 0.5 * (inner + inner.conj().T)
    # Estabilidad numérica ante autovalores ~ -1e-16
    evals = np.linalg.eigvalsh(inner)
    evals = np.clip(evals, 0.0, None)
    return float(np.sum(np.sqrt(evals)) ** 2)


def simulate_t1_t2_decay() -> None:
    """Simula decaimiento temporal bajo T1 y T_phi y verifica desigualdades."""
    t1 = 40.0  # microsegundos
    t_phi = 60.0  # microsegundos
    t2_expected = 1.0 / (1.0 / (2.0 * t1) + 1.0 / t_phi)

    plus = np.array([[0.5, 0.5], [0.5, 0.5]], dtype=np.complex128)
    times = np.linspace(0.0, 120.0, 121)

    pop_1 = np.zeros_like(times)
    coh_01 = np.zeros_like(times)
    fidelities = np.zeros_like(times)
    trace_dists = np.zeros_like(times)

    for idx, t in enumerate(times):
        gamma = 1.0 - np.exp(-t / t1)
        lam = 1.0 - np.exp(-2.0 * t / t_phi)
        rho_t = apply_kraus(plus, amplitude_damping_channel(gamma))
        rho_t = apply_kraus(rho_t, phase_damping_channel(lam))

        pop_1[idx] = float(np.real(rho_t[1, 1]))
        coh_01[idx] = float(np.abs(rho_t[0, 1]))
        f_val = uhlmann_fidelity(plus, rho_t)
        d_val = trace_distance(plus, rho_t)
        fidelities[idx] = f_val
        trace_dists[idx] = d_val

        # Verificar desigualdades de Fuchs-van de Graaf
        assert 1.0 - np.sqrt(f_val) - 1e-9 <= d_val <= np.sqrt(max(0.0, 1.0 - f_val)) + 1e-9

    # Verificar tasa analítica de coherencia |rho_01(t)| = 0.5 * exp(-t / T2)
    coh_analytic = 0.5 * np.exp(-times / t2_expected)
    max_coh_err = float(np.max(np.abs(coh_01 - coh_analytic)))
    print(f"\n[Decoherencia T1={t1} us, T_phi={t_phi} us -> T2={t2_expected:.2f} us]")
    print(f"  Error máximo |rho_01(t)| vs 0.5*exp(-t/T2): {max_coh_err:.2e}")
    assert max_coh_err < 1e-12

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.plot(times, pop_1, label=r"Población $\rho_{11}(t) = \frac{1}{2}e^{-t/T_1}$", lw=2)
    ax.plot(times, coh_01, label=r"Coherencia $|\rho_{01}(t)| = \frac{1}{2}e^{-t/T_2}$", lw=2)
    ax.plot(times, fidelities, "--", label=r"Fidelidad $F(|+\rangle, \rho(t))$", lw=1.8)
    ax.plot(times, trace_dists, ":", label=r"Distancia de traza $D(|+\rangle, \rho(t))$", lw=2)
    ax.set_xlabel("Tiempo $t$ ($\\mu$s)")
    ax.set_ylabel("Magnitud adimensional")
    ax.set_title("Dinámica de Canales CPTP: Relajación $T_1$ y Dephasing $T_2$")
    ax.grid(alpha=0.3)
    ax.legend(frameon=True)
    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod01_canales_coherencia.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"  Gráfica guardada en: {out_path}")


def main() -> None:
    print("=" * 68)
    print("MÓDULO 01: CANALES CUÁNTICOS (KRAUS, CHOI, UHLMANN Y TRAZA)")
    print("=" * 68)
    verify_cptp(amplitude_damping_channel(0.35), "AmplitudeDamping(0.35)")
    verify_cptp(phase_damping_channel(0.42), "PhaseDamping(0.42)")
    verify_cptp(depolarizing_channel(0.25), "Depolarizing(0.25)")
    simulate_t1_t2_decay()
    print("\n[OK] Verificación CPTP y simulación de canales completadas.")


if __name__ == "__main__":
    main()
