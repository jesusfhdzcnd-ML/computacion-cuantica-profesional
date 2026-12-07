"""
Módulo 03: Quantum Signal Processing (QSP) y QSVT desde Cero (NumPy/SciPy)
==========================================================================
1. Verifica la síntesis exacta de polinomios de Chebyshev T_d(x) con fases nulas.
2. Optimiza numéricamente fases simétricas de QSP (grado impar d = 11) para
   aproximar la función signo suavizada f(x) = 0.85 * tanh(4x).
3. Construye un block-encoding unitario explícito U_A de una matriz Hermítica
   aleatoria 4x4 (||A||_2 < 1), ejecuta la secuencia QSVT completa (incluyendo
   proyección de parte real vía combinación +/- phi) y verifica que el bloque
   superior izquierdo coincide con el polinomio matricial Re[P](A) y aproxima f(A).
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"

Z_MAT = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)


def rot_z(phi: float) -> np.ndarray:
    """Matriz exp(i * phi * Z)."""
    return np.array(
        [[np.exp(1.0j * phi), 0.0], [0.0, np.exp(-1.0j * phi)]], dtype=np.complex128
    )


def signal_w(x: float) -> np.ndarray:
    """Operador de señal QSP W(x) = [[x, i*sqrt(1-x^2)], [i*sqrt(1-x^2), x]]."""
    s = np.sqrt(max(0.0, 1.0 - x * x))
    return np.array([[x, 1.0j * s], [1.0j * s, x]], dtype=np.complex128)


def eval_qsp_scalar(phases: np.ndarray, x: float) -> complex:
    """Evalúa P(x) = U_phi(x)[0, 0] para el vector de fases `phases`."""
    u = rot_z(float(phases[0]))
    w = signal_w(x)
    for phi in phases[1:]:
        u = u @ w @ rot_z(float(phi))
    return complex(u[0, 0])


def expand_symmetric_phases(half_phases: np.ndarray, degree: int) -> np.ndarray:
    """
    Construye un vector de fases simétrico phi_k = phi_{d-k} de longitud d+1.
    """
    if degree % 2 == 1:
        # d+1 es par: [a_0, ..., a_m, a_m, ..., a_0]
        return np.concatenate([half_phases, half_phases[::-1]])
    return np.concatenate([half_phases[:-1], [half_phases[-1]], half_phases[:-1][::-1]])


def verify_chebyshev() -> None:
    """Verifica que fases nulas producen exactamente T_d(x)."""
    xs = np.linspace(-1.0, 1.0, 41)
    for d in (4, 7):
        phases = np.zeros(d + 1)
        p_vals = np.array([np.real(eval_qsp_scalar(phases, float(x))) for x in xs])
        cheb_vals = np.cos(d * np.arccos(np.clip(xs, -1.0, 1.0)))
        err = float(np.max(np.abs(p_vals - cheb_vals)))
        print(f"  [Chebyshev T_{d}] error máximo vs cos({d} arccos(x)): {err:.2e}")
        assert err < 1e-12


def optimize_qsp_phases(
    target_fn, degree: int = 11, n_grid: int = 60
) -> np.ndarray:
    """
    Encuentra fases simétricas QSP para que Re[P(x)] aproxime `target_fn(x)`.
    Usa nodos de Chebyshev en [-1, 1] y optimización L-BFGS-B.
    """
    assert degree % 2 == 1, "Esta rutina asume grado impar para función impar."
    k = np.arange(n_grid)
    xs = np.cos((2 * k + 1) * np.pi / (2 * n_grid))
    targets = target_fn(xs)
    half_len = (degree + 1) // 2

    def loss(half_phases: np.ndarray) -> float:
        phases = expand_symmetric_phases(half_phases, degree)
        preds = np.array([np.real(eval_qsp_scalar(phases, float(x))) for x in xs])
        return float(np.mean((preds - targets) ** 2))

    # Inicialización estándar cercana a (pi/4, 0, ..., 0, -pi/4) o aleatoria acotada
    rng = np.random.default_rng(42)
    best_res = None
    for trial in range(5):
        if trial == 0:
            init = np.zeros(half_len)
            init[0] = np.pi / 4.0
        else:
            init = rng.uniform(-0.6, 0.6, size=half_len)
        res = minimize(loss, init, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-12})
        if best_res is None or res.fun < best_res.fun:
            best_res = res

    assert best_res is not None
    phases_opt = expand_symmetric_phases(best_res.x, degree)
    print(f"  [Síntesis QSP d={degree}] MSE en nodos de Chebyshev = {best_res.fun:.3e}")
    return phases_opt


def build_hermitian_block_encoding(a_mat: np.ndarray) -> np.ndarray:
    """
    Construye el (1, 1, 0)-block-encoding unitario exacto de una matriz Hermítica A
    con ||A||_2 <= 1:
        U_A = [[A, sqrt(I - A^2)], [sqrt(I - A^2), -A]]
    """
    n = a_mat.shape[0]
    evals, evecs = np.linalg.eigh(a_mat)
    assert np.all(np.abs(evals) <= 1.0 + 1e-12), "Se requiere ||A||_2 <= 1."
    sqrt_term = (evecs * np.sqrt(np.clip(1.0 - evals**2, 0.0, None))) @ evecs.conj().T
    top = np.hstack([a_mat, sqrt_term])
    bot = np.hstack([sqrt_term, -a_mat])
    u_a = np.vstack([top, bot])
    assert np.allclose(u_a.conj().T @ u_a, np.eye(2 * n), atol=1e-12)
    return u_a


def qsvt_circuit_matrix(u_a: np.ndarray, phases_qsp: np.ndarray) -> np.ndarray:
    """
    Ejecuta la secuencia QSVT asociada a W(x) sobre el block-encoding U_A.
    Como U_A = [[A, S], [S, -A]] satisface:
      W_eff = -i * (e^{i pi/4 Z_anc} @ U_A @ e^{i pi/4 Z_anc})
    aplicamos esta relación exacta en cada paso sobre la ancilla del block-encoding.
    """
    dim = u_a.shape[0]
    n = dim // 2
    id_n = np.eye(n, dtype=np.complex128)
    z_anc = np.kron(Z_MAT, id_n)

    def anc_rot(phi: float) -> np.ndarray:
        return np.cos(phi) * np.eye(dim) + 1.0j * np.sin(phi) * z_anc

    # Identidad exacta entre el operador de señal W(x) en SU(2) y el block-encoding
    # reflexivo U_A = [[A, S], [S, -A]]:
    #   e^{i(pi/4)Z} W(x) e^{i(pi/4)Z} = i * [[x, s], [s, -x]] = i * R(x)
    # Por ello W_eff = -i * e^{i(pi/4)Z_anc} U_A e^{i(pi/4)Z_anc} reproduce exactamente
    # la dinámica de W(lambda_j) de forma simultánea en cada subespacio propio de A.
    w_from_ua = -1.0j * (anc_rot(np.pi / 4.0) @ u_a @ anc_rot(np.pi / 4.0))

    u_total = anc_rot(float(phases_qsp[0]))
    for phi in phases_qsp[1:]:
        u_total = u_total @ w_from_ua @ anc_rot(float(phi))
    return u_total


def main() -> None:
    print("=" * 68)
    print("MÓDULO 03: QUANTUM SIGNAL PROCESSING (QSP) Y QSVT DESDE CERO")
    print("=" * 68)
    verify_chebyshev()

    # Función objetivo impar acotada en [-1, 1]
    target_fn = lambda x: 0.85 * np.tanh(4.0 * x)
    degree = 11
    phases = optimize_qsp_phases(target_fn, degree=degree)

    # Verificar error máximo de aproximación polinomial en [-1, 1]
    xs_dense = np.linspace(-1.0, 1.0, 201)
    p_real_vals = np.array([np.real(eval_qsp_scalar(phases, float(x))) for x in xs_dense])
    target_vals = target_fn(xs_dense)
    poly_approx_err = float(np.max(np.abs(p_real_vals - target_vals)))
    print(f"  Error máx |Re[P(x)] - 0.85*tanh(4x)| en [-1, 1]: {poly_approx_err:.4e}")
    assert poly_approx_err < 0.08

    # Construir matriz Hermítica 4x4 aleatoria con ||A||_2 < 1
    rng = np.random.default_rng(7)
    m_rand = rng.normal(size=(4, 4)) + 1.0j * rng.normal(size=(4, 4))
    a_herm = 0.5 * (m_rand + m_rand.conj().T)
    a_herm = 0.9 * a_herm / np.linalg.norm(a_herm, ord=2)
    evals, evecs = np.linalg.eigh(a_herm)

    u_a = build_hermitian_block_encoding(a_herm)
    # Truco LCU con 1 ancilla adicional para proyectar la parte real Re[P](A):
    # Como U_{-phi} conjuga el polinomio de entrada (0,0) a P*(x) (vía Z U_phi* Z),
    # la combinación lineal 0.5 * (U_phi + U_{-phi}) cancela exactamente la parte
    # imaginaria i*Im[P](A) y deja el polinomio real puro Re[P](A) en el bloque (0,0).
    u_plus = qsvt_circuit_matrix(u_a, phases)
    u_minus = qsvt_circuit_matrix(u_a, -phases)
    block_qsvt = 0.5 * (u_plus[:4, :4] + u_minus[:4, :4])

    # Polinomio matricial exacto Re[P](A) calculado vía diagonalización espectral
    p_eigs = np.array([np.real(eval_qsp_scalar(phases, float(lam))) for lam in evals])
    p_matrix_exact = (evecs * p_eigs) @ evecs.conj().T
    f_matrix_target = (evecs * target_fn(evals)) @ evecs.conj().T

    qsvt_vs_poly_err = float(np.linalg.norm(block_qsvt - p_matrix_exact, ord=2))
    qsvt_vs_target_err = float(np.linalg.norm(block_qsvt - f_matrix_target, ord=2))
    print(f"  ||QSVT_block(A) - Re[P](A)||_2 = {qsvt_vs_poly_err:.3e}")
    print(f"  ||QSVT_block(A) - f(A)||_2     = {qsvt_vs_target_err:.3e}")
    assert qsvt_vs_poly_err < 1e-11
    assert qsvt_vs_target_err < 0.08

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.plot(xs_dense, target_vals, "k--", lw=2, label=r"Objetivo $f(x) = 0.85 \tanh(4x)$")
    ax.plot(xs_dense, p_real_vals, lw=2, label=f"Polinomio QSP (grado $d={degree}$)")
    qsvt_eigs = np.real(np.linalg.eigvalsh(0.5 * (block_qsvt + block_qsvt.conj().T)))
    ax.scatter(
        np.sort(evals),
        np.sort(qsvt_eigs),
        color="crimson",
        zorder=5,
        s=65,
        label=r"Autovalores transformados por QSVT ($\lambda_j \mapsto \mathrm{Re}[P](\lambda_j)$)",
    )
    ax.set_xlabel("Valor propio / señal $x \\in [-1, 1]$")
    ax.set_ylabel("Respuesta transformada")
    ax.set_title("QSP y QSVT: Transformación Polinomial Espectral de una Matriz 4x4")
    ax.grid(alpha=0.3)
    ax.legend(frameon=True)
    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod03_qsp_qsvt.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica QSP/QSVT guardada en: {out_path}")


if __name__ == "__main__":
    main()
