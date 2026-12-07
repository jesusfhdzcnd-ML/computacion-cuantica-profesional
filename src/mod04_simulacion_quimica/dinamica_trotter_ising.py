"""
Módulo 04: Simulación Dinámica por Fórmulas Producto de Lie-Trotter-Suzuki
==========================================================================
Compara la evolución temporal exacta exp(-i H t) del modelo 1D de Ising en
campo transverso (L = 6 qubits) contra:
  - Trotter de primer orden S_1(t/r)^r -> error O(1/r)
  - Trotter-Suzuki simétrico de segundo orden S_2(t/r)^r -> error O(1/r^2)
Verifica mediante ajuste log-log las pendientes teóricas -1 y -2 y grafica
el error de estado y la evolución de la magnetización local <Z_0(t)>.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import expm

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"

I2 = np.eye(2, dtype=np.complex128)
X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def kron_n(ops: list[np.ndarray]) -> np.ndarray:
    """Producto tensorial de una lista de operadores de 1 qubit."""
    res = ops[0]
    for op in ops[1:]:
        res = np.kron(res, op)
    return res


def build_tfim_terms(n_qubits: int, j_coupling: float, h_field: float) -> tuple[np.ndarray, np.ndarray]:
    """
    Construye H_ZZ = -J sum Z_i Z_{i+1} y H_X = -h sum X_i en 1D (fronteras abiertas).
    """
    dim = 2**n_qubits
    h_zz = np.zeros((dim, dim), dtype=np.complex128)
    h_x = np.zeros((dim, dim), dtype=np.complex128)

    for i in range(n_qubits - 1):
        ops = [I2] * n_qubits
        ops[i] = Z
        ops[i + 1] = Z
        h_zz += -j_coupling * kron_n(ops)

    for i in range(n_qubits):
        ops = [I2] * n_qubits
        ops[i] = X
        h_x += -h_field * kron_n(ops)

    return h_zz, h_x


def trotter_step_order1(h_zz: np.ndarray, h_x: np.ndarray, dt: float) -> np.ndarray:
    """Paso S_1(dt) = exp(-i H_ZZ dt) exp(-i H_X dt)."""
    return expm(-1.0j * h_zz * dt) @ expm(-1.0j * h_x * dt)


def trotter_step_order2(h_zz: np.ndarray, h_x: np.ndarray, dt: float) -> np.ndarray:
    """Paso simétrico S_2(dt) = exp(-i H_X dt/2) exp(-i H_ZZ dt) exp(-i H_X dt/2)."""
    u_x_half = expm(-1.0j * h_x * (0.5 * dt))
    u_zz = expm(-1.0j * h_zz * dt)
    return u_x_half @ u_zz @ u_x_half


def main() -> None:
    print("=" * 68)
    print("MÓDULO 04: ESCALAMIENTO TROTTER-SUZUKI EN ISING TRANSVERSO 1D")
    print("=" * 68)

    n_qubits = 6
    j_coupling = 1.0
    h_field = 0.8
    t_total = 3.0

    h_zz, h_x = build_tfim_terms(n_qubits, j_coupling, h_field)
    h_total = h_zz + h_x

    # Estado inicial |000000>
    psi0 = np.zeros(2**n_qubits, dtype=np.complex128)
    psi0[0] = 1.0
    psi_exact = expm(-1.0j * h_total * t_total) @ psi0

    steps_list = np.array([4, 8, 16, 32, 64, 128])
    err_o1 = []
    err_o2 = []

    for r in steps_list:
        dt = t_total / float(r)
        s1 = trotter_step_order1(h_zz, h_x, dt)
        s2 = trotter_step_order2(h_zz, h_x, dt)
        psi_1 = np.linalg.matrix_power(s1, int(r)) @ psi0
        psi_2 = np.linalg.matrix_power(s2, int(r)) @ psi0

        e1 = float(np.linalg.norm(psi_exact - psi_1))
        e2 = float(np.linalg.norm(psi_exact - psi_2))
        err_o1.append(e1)
        err_o2.append(e2)
        print(f"  r={r:3d} (dt={dt:.4f}) | err_O1={e1:.3e} | err_O2={e2:.3e}")

    # Ajuste de pendiente en escala log-log (asintótico en r >= 16)
    slope_1 = float(np.polyfit(np.log(steps_list[2:]), np.log(err_o1[2:]), 1)[0])
    slope_2 = float(np.polyfit(np.log(steps_list[2:]), np.log(err_o2[2:]), 1)[0])
    print(f"\n  Pendiente log-log Trotter Orden 1: {slope_1:.3f} (teórico: -1.000)")
    print(f"  Pendiente log-log Trotter Orden 2: {slope_2:.3f} (teórico: -2.000)")
    assert abs(slope_1 - (-1.0)) < 0.08
    assert abs(slope_2 - (-2.0)) < 0.08

    # Evolución de magnetización local <Z_0(t)> exacta vs Trotter O2 (r=12)
    z0_op = kron_n([Z] + [I2] * (n_qubits - 1))
    times = np.linspace(0.0, t_total, 49)
    mag_exact = []
    mag_trot = []
    dt_fixed = times[1] - times[0]
    u_step_ex = expm(-1.0j * h_total * dt_fixed)
    u_step_o2 = trotter_step_order2(h_zz, h_x, dt_fixed)
    psi_ex_t = psi0.copy()
    psi_tr_t = psi0.copy()
    for _ in times:
        mag_exact.append(float(np.real(np.vdot(psi_ex_t, z0_op @ psi_ex_t))))
        mag_trot.append(float(np.real(np.vdot(psi_tr_t, z0_op @ psi_tr_t))))
        psi_ex_t = u_step_ex @ psi_ex_t
        psi_tr_t = u_step_o2 @ psi_tr_t

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))
    ax1.loglog(steps_list, err_o1, "o-", lw=2, label=f"Orden 1 (pendiente = {slope_1:.2f})")
    ax1.loglog(steps_list, err_o2, "s-", lw=2, label=f"Orden 2 (pendiente = {slope_2:.2f})")
    ax1.set_xlabel("Número de pasos de Trotter ($r$)")
    ax1.set_ylabel(r"Error de estado $\|\,|\psi_{\mathrm{exact}}\rangle - |\psi_{\mathrm{Trotter}}\rangle\,\|_2$")
    ax1.set_title("Convergencia Trotter-Suzuki ($L=6, t=3.0$)")
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend(frameon=True)

    ax2.plot(times, mag_exact, "-", lw=2.2, label="Evolución exacta")
    ax2.plot(times[::2], mag_trot[::2], "o", markersize=5, label=r"Trotter Orden 2 ($\Delta t=0.0625$)")
    ax2.set_xlabel("Tiempo $t$ ($J^{-1}$)")
    ax2.set_ylabel(r"Magnetización local $\langle Z_0(t) \rangle$")
    ax2.set_title("Dinámica de Espín en Modelo de Ising Transverso")
    ax2.grid(alpha=0.3)
    ax2.legend(frameon=True)

    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod04_trotter_scaling.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica guardada en: {out_path}")


if __name__ == "__main__":
    main()
