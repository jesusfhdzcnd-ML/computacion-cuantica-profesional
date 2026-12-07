"""
Módulo 06: Ecuación Maestra de Lindblad y Control de Pulsos DRAG en Transmon
===========================================================================
Simula un qutrit Transmon (niveles |0>, |1>, |2>) mediante integración directa
de la ecuación maestra de Lindblad (GKSL) con scipy.integrate.solve_ivp:
  1. Compara un pulso pi (compuerta X) Gaussiano puro vs pulso DRAG
     (Omega_Q = -(beta/alpha) * d(Omega_I)/dt), verificando supresión drástica
     de la fuga al nivel |2> y mayor fidelidad en |1>.
  2. Simula relajación T1 y espectroscopia de Ramsey T2* con detuning.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"

# Operadores de qutrit en la base {|0>, |1>, |2>}
A_OP = np.array(
    [
        [0.0, 1.0, 0.0],
        [0.0, 0.0, np.sqrt(2.0)],
        [0.0, 0.0, 0.0],
    ],
    dtype=np.complex128,
)
ADAG_OP = A_OP.conj().T
N_OP = ADAG_OP @ A_OP
ANHARM_OP = 0.5 * (ADAG_OP @ ADAG_OP @ A_OP @ A_OP)  # diag(0, 0, 1)


def lindblad_rhs(
    rho: np.ndarray,
    h_mat: np.ndarray,
    jump_ops: list[tuple[float, np.ndarray]],
) -> np.ndarray:
    """Calcula d(rho)/dt = -i[H, rho] + sum_k gamma_k (L rho L^dag - 0.5{L^dag L, rho})."""
    drho = -1.0j * (h_mat @ rho - rho @ h_mat)
    for gamma, l_op in jump_ops:
        if gamma <= 0.0:
            continue
        ld_l = l_op.conj().T @ l_op
        drho += gamma * (l_op @ rho @ l_op.conj().T - 0.5 * (ld_l @ rho + rho @ ld_l))
    return drho


def make_hann_envelope(t_gate: float) -> tuple:
    """
    Envolvente suave Raised-Cosine (Hann): Omega_I(t) = (pi/t_g) * (1 - cos(2*pi*t/t_g)).
    Tanto la amplitud como su derivada se anulan exactamente en t=0 y t=t_gate,
    evitando artefactos de borde y permitiendo que DRAG con beta=1.0 anule en
    primer orden la componente espectral en la transición |1> <-> |2>.
    """
    amp = np.pi / t_gate

    def omega_i(t: float) -> float:
        if t < 0.0 or t > t_gate:
            return 0.0
        return float(amp * (1.0 - np.cos(2.0 * np.pi * t / t_gate)))

    def d_omega_i(t: float) -> float:
        if t < 0.0 or t > t_gate:
            return 0.0
        return float(amp * (2.0 * np.pi / t_gate) * np.sin(2.0 * np.pi * t / t_gate))

    return omega_i, d_omega_i


def simulate_x_gate(
    use_drag: bool,
    t_gate: float = 10.0,
    alpha: float = -2.0 * np.pi * 0.25,
    beta: float = 1.0,
    t1: float = 50_000.0,
    t_phi: float = 70_000.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Integra la evolución de |0> bajo un pulso pi (Hann puro vs DRAG completo) en ns.
    DRAG completo (Motzoi et al., PRL 2009):
      - Cuadratura: Omega_Q(t) = -(beta / alpha) * d(Omega_I)/dt.
        Al integrar por partes int e^{i alpha t}(Omega_I - i Omega_Q) dt con
        Omega_I(0)=Omega_I(t_g)=0, se obtiene (1 - beta)*FT{Omega_I}(alpha),
        anulando a primer orden la transición de fuga |1> -> |2> para beta = 1.
      - Compensación AC-Stark en |1>: delta(t) = -0.5 * Omega_I(t)^2 / alpha,
        que contrarresta la repulsión de nivel virtual entre |1> y |2> (alpha < 0).
    """
    omega_i, d_omega_i = make_hann_envelope(t_gate)
    jump_ops = [(1.0 / t1, A_OP), (2.0 / t_phi, N_OP)]
    proj_1 = np.diag([0.0, 1.0, 0.0]).astype(np.complex128)

    def rhs(t: float, rho_flat: np.ndarray) -> np.ndarray:
        rho = rho_flat.reshape(3, 3)
        oi = omega_i(t)
        oq = -(beta / alpha) * d_omega_i(t) if use_drag else 0.0
        delta_ac = (-0.5 * (oi**2) / alpha) if use_drag else 0.0
        h_t = (
            alpha * ANHARM_OP
            + delta_ac * proj_1
            + 0.5 * oi * (A_OP + ADAG_OP)
            + 0.5 * oq * 1.0j * (ADAG_OP - A_OP)
        )
        return lindblad_rhs(rho, h_t, jump_ops).reshape(-1)

    rho0 = np.zeros((3, 3), dtype=np.complex128)
    rho0[0, 0] = 1.0
    t_eval = np.linspace(0.0, t_gate, 201)
    sol = solve_ivp(
        rhs,
        (0.0, t_gate),
        rho0.reshape(-1),
        t_eval=t_eval,
        method="RK45",
        rtol=1e-8,
        atol=1e-10,
    )
    rhos = sol.y.T.reshape(-1, 3, 3)
    p0 = np.real(rhos[:, 0, 0])
    p1 = np.real(rhos[:, 1, 1])
    p2 = np.real(rhos[:, 2, 2])
    return t_eval, p0, p1, p2


def simulate_ramsey(
    delta_mhz: float = 0.08,
    t1: float = 50.0,
    t_phi: float = 35.0,
    t_max_us: float = 60.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Simula experimento de Ramsey (pi/2 - espera tau - pi/2) en microsegundos
    con detuning Delta en el subespacio {|0>, |1>}.
    """
    delta = 2.0 * np.pi * delta_mhz  # rad/us
    jump_ops = [(1.0 / t1, A_OP), (2.0 / t_phi, N_OP)]
    h_idle = delta * N_OP

    # Rotación pi/2 ideal sobre {|0>, |1>}
    rx_half = np.eye(3, dtype=np.complex128)
    rx_half[:2, :2] = np.array([[1.0, -1.0j], [-1.0j, 1.0]]) / np.sqrt(2.0)

    rho_after_first = rx_half @ np.diag([1.0, 0.0, 0.0]) @ rx_half.conj().T

    def rhs(_t: float, rho_flat: np.ndarray) -> np.ndarray:
        return lindblad_rhs(rho_flat.reshape(3, 3), h_idle, jump_ops).reshape(-1)

    taus = np.linspace(0.0, t_max_us, 241)
    sol = solve_ivp(
        rhs,
        (0.0, t_max_us),
        rho_after_first.reshape(-1),
        t_eval=taus,
        method="RK45",
        rtol=1e-8,
        atol=1e-10,
    )
    rhos_wait = sol.y.T.reshape(-1, 3, 3)
    p1_ramsey = np.zeros_like(taus)
    for i, r_w in enumerate(rhos_wait):
        r_final = rx_half @ r_w @ rx_half.conj().T
        p1_ramsey[i] = float(np.real(r_final[1, 1]))

    t2_eff = 1.0 / (1.0 / (2.0 * t1) + 1.0 / t_phi)
    envelope = 0.5 * (1.0 + np.exp(-taus / t2_eff))
    return taus, p1_ramsey, envelope


def main() -> None:
    print("=" * 68)
    print("MÓDULO 06: LINDBLAD EN TRANSMON — PULSOS DRAG Y RAMSEY T2")
    print("=" * 68)

    t_g, p0_g, p1_g, p2_g = simulate_x_gate(use_drag=False)
    t_d, p0_d, p1_d, p2_d = simulate_x_gate(use_drag=True)

    leak_gauss = float(p2_g[-1])
    leak_drag = float(p2_d[-1])
    fid_gauss = float(p1_g[-1])
    fid_drag = float(p1_d[-1])

    print(
        f"  [Pulso Hann sin DRAG]  P(|1>)={fid_gauss:.6f} | "
        f"Fuga P(|2>)={leak_gauss:.4e}"
    )
    print(
        f"  [Pulso DRAG (beta=1)]  P(|1>)={fid_drag:.6f} | "
        f"Fuga P(|2>)={leak_drag:.4e}"
    )
    suppression = leak_gauss / max(leak_drag, 1e-12)
    print(f"  Factor de supresión de fuga con DRAG: {suppression:.1f}x")

    assert leak_drag < 0.2 * leak_gauss
    assert fid_drag > fid_gauss
    assert fid_drag > 0.995

    taus, p1_ramsey, envelope = simulate_ramsey()
    print(f"  [Ramsey] P(|1>) inicial={p1_ramsey[0]:.4f}, final (60 us)={p1_ramsey[-1]:.4f}")
    assert abs(p1_ramsey[0] - 1.0) < 1e-6

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.5))

    ax1.semilogy(t_g, np.maximum(p2_g, 1e-7), "--", color="darkorange", lw=2, label="Fuga $|2\\rangle$ (Sin DRAG)")
    ax1.semilogy(t_d, np.maximum(p2_d, 1e-7), "-", color="crimson", lw=2, label="Fuga $|2\\rangle$ (DRAG)")
    ax1.semilogy(t_d, p1_d, ":", color="navy", lw=2, label="Población $|1\\rangle$ (DRAG)")
    ax1.set_xlabel("Tiempo $t$ (ns)")
    ax1.set_ylabel("Población")
    ax1.set_title("Supresión de Fuga a $|2\\rangle$ mediante DRAG ($t_g=10$ ns)")
    ax1.set_ylim(1e-6, 1.5)
    ax1.grid(True, which="both", alpha=0.3)
    ax1.legend(frameon=True)

    ax2.plot(taus, p1_ramsey, lw=1.8, label="Franjas de Ramsey $P(|1\\rangle)$")
    ax2.plot(taus, envelope, "k--", lw=1.4, label=r"Envolvente $\frac{1}{2}(1 + e^{-\tau/T_2})$")
    ax2.set_xlabel("Tiempo de espera $\\tau$ ($\\mu$s)")
    ax2.set_ylabel("Probabilidad $P(|1\\rangle)$")
    ax2.set_title("Interferometría de Ramsey ($T_1=50\\,\\mu$s, $T_\\phi=35\\,\\mu$s)")
    ax2.grid(alpha=0.3)
    ax2.legend(frameon=True)

    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod06_transmon_drag_y_ramsey.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica Lindblad/DRAG guardada en: {out_path}")


if __name__ == "__main__":
    main()
