"""
Módulo 05: Quantum Kernel Methods, Parameter-Shift y Barren Plateaus
====================================================================
Parte A:
  - Verifica exactamente la Parameter-Shift Rule vs diferencias finitas.
  - Entrena un clasificador Kernel Ridge con ZZ-Feature Map cuántico de 2 qubits
    sobre un dataset no lineal (círculos concéntricos) y valida exactitud > 90%.
Parte B:
  - Demuestra empíricamente el fenómeno de Barren Plateaus midiendo la varianza
    del gradiente Var[dC/dtheta_0] para n = 2, 4, 6, 8 qubits:
      * Observable global Z^{otimes n} con circuito profundo L = 2n -> decaimiento exponencial.
      * Observable local Z_0 con circuito superficial L = 2 -> varianza no colapsa.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pennylane as qml
from pennylane import numpy as pnp

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"


def verify_parameter_shift() -> None:
    """Compara gradiente exacto parameter-shift vs diferencias finitas centrales."""
    dev = qml.device("default.qubit", wires=2)

    @qml.qnode(dev)
    def circuit(theta: float) -> float:
        qml.RY(theta, wires=0)
        qml.CNOT(wires=[0, 1])
        qml.RZ(0.7 * theta, wires=1)
        return qml.expval(qml.PauliZ(0) @ qml.PauliZ(1))

    theta_val = 0.83
    # Parameter-shift manual para un parámetro con dos apariciones: usamos qml.grad
    # y verificamos además sobre circuito de parámetro único simple
    @qml.qnode(dev)
    def single_param(theta: float) -> float:
        qml.RX(0.4, wires=0)
        qml.RY(theta, wires=0)
        qml.CNOT(wires=[0, 1])
        return qml.expval(qml.PauliZ(0) @ qml.PauliZ(1))

    g_shift = 0.5 * (float(single_param(theta_val + np.pi / 2)) - float(single_param(theta_val - np.pi / 2)))
    eps = 1e-6
    g_fd = (float(single_param(theta_val + eps)) - float(single_param(theta_val - eps))) / (2.0 * eps)
    diff = abs(g_shift - g_fd)
    print(f"[Parameter-Shift] grad_shift={g_shift:.8f} | grad_FD={g_fd:.8f} | diff={diff:.2e}")
    assert diff < 1e-7


def run_quantum_kernel_classifier() -> None:
    """Clasifica círculos concéntricos mediante Quantum Kernel Ridge Regression."""
    rng = np.random.default_rng(123)

    def make_circles(n_samples: int) -> tuple[np.ndarray, np.ndarray]:
        n_half = n_samples // 2
        angles_in = rng.uniform(0, 2 * np.pi, n_half)
        r_in = 0.45 + rng.normal(0, 0.06, n_half)
        x_in = np.column_stack([r_in * np.cos(angles_in), r_in * np.sin(angles_in)])

        angles_out = rng.uniform(0, 2 * np.pi, n_samples - n_half)
        r_out = 1.15 + rng.normal(0, 0.08, n_samples - n_half)
        x_out = np.column_stack([r_out * np.cos(angles_out), r_out * np.sin(angles_out)])

        x = np.vstack([x_in, x_out])
        y = np.concatenate([-np.ones(n_half), np.ones(n_samples - n_half)])
        perm = rng.permutation(n_samples)
        return x[perm], y[perm]

    x_train, y_train = make_circles(40)
    x_test, y_test = make_circles(30)

    dev = qml.device("default.qubit", wires=2)

    def feature_map(x: np.ndarray) -> None:
        for _ in range(2):
            qml.Hadamard(wires=0)
            qml.Hadamard(wires=1)
            qml.RZ(2.0 * float(x[0]), wires=0)
            qml.RZ(2.0 * float(x[1]), wires=1)
            qml.IsingZZ(2.0 * float(x[0] * x[1]), wires=[0, 1])

    @qml.qnode(dev)
    def state_vec(x: np.ndarray) -> np.ndarray:
        feature_map(x)
        return qml.state()

    psi_train = np.array([state_vec(x) for x in x_train])
    psi_test = np.array([state_vec(x) for x in x_test])

    # Matriz de Gram K_ij = |<phi(x_i)|phi(x_j)>|^2
    k_train = np.abs(psi_train @ psi_train.conj().T) ** 2
    k_test = np.abs(psi_test @ psi_train.conj().T) ** 2

    reg = 1e-2
    alpha = np.linalg.solve(k_train + reg * np.eye(len(x_train)), y_train)
    preds = np.sign(k_test @ alpha)
    acc = float(np.mean(preds == y_test))
    print(f"[Quantum Kernel Classifier] Exactitud en test (círculos concéntricos): {acc * 100:.1f}%")
    assert acc >= 0.90


def measure_barren_plateaus() -> None:
    """Mide Var[dC/dtheta_0] vs n qubits para observable global vs local."""
    rng = np.random.default_rng(42)
    qubit_counts = [2, 4, 6, 8]
    n_samples = 60

    var_global = []
    var_local = []

    print("\n[Barren Plateaus] Varianza de dC/dtheta_0 sobre 60 muestras aleatorias:")
    for n in qubit_counts:
        dev = qml.device("default.qubit", wires=n)

        # Observable global Z_0 Z_1 ... Z_{n-1}
        obs_global = qml.PauliZ(0)
        for q in range(1, n):
            obs_global = obs_global @ qml.PauliZ(q)
        obs_local = qml.PauliZ(0)

        def build_qnode(depth: int, obs):
            @qml.qnode(dev, diff_method="adjoint")
            def qnode(weights: np.ndarray) -> float:
                for q in range(n):
                    qml.RY(np.pi / 4.0, wires=q)
                for l in range(depth):
                    for q in range(n):
                        qml.RY(weights[l, q, 0], wires=q)
                        qml.RZ(weights[l, q, 1], wires=q)
                    for q in range(n - 1):
                        qml.CZ(wires=[q, q + 1])
                return qml.expval(obs)

            return qnode

        qn_global = build_qnode(depth=2 * n, obs=obs_global)
        qn_local = build_qnode(depth=2, obs=obs_local)
        grad_g_fn = qml.grad(qn_global, argnums=0)
        grad_l_fn = qml.grad(qn_local, argnums=0)

        grads_g = []
        grads_l = []
        for _ in range(n_samples):
            w_g = pnp.array(rng.uniform(-np.pi, np.pi, size=(2 * n, n, 2)), requires_grad=True)
            w_l = pnp.array(rng.uniform(-np.pi, np.pi, size=(2, n, 2)), requires_grad=True)
            grads_g.append(float(grad_g_fn(w_g)[0, 0, 0]))
            grads_l.append(float(grad_l_fn(w_l)[0, 0, 0]))

        vg = float(np.var(grads_g))
        vl = float(np.var(grads_l))
        var_global.append(vg)
        var_local.append(vl)
        print(f"  n={n} | Var_global(L={2*n})={vg:.3e} | Var_local(L=2)={vl:.3e}")

    # Verificar que la varianza global cae drásticamente con n
    assert var_global[-1] < 0.05 * var_global[0]
    assert var_local[-1] > 10.0 * var_global[-1]

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    ax.semilogy(
        qubit_counts,
        var_global,
        "o-",
        color="crimson",
        lw=2,
        label=r"Costo Global $Z^{\otimes n}$ + Circuito Profundo ($L=2n$)",
    )
    ax.semilogy(
        qubit_counts,
        var_local,
        "s-",
        color="teal",
        lw=2,
        label=r"Costo Local $Z_0$ + Circuito Superficial ($L=2$)",
    )
    ax.set_xlabel("Número de qubits ($n$)")
    ax.set_ylabel(r"$\mathrm{Var}[\partial_{\theta_0} C(\theta)]$")
    ax.set_title("Barren Plateaus: Colapso Exponencial vs. Paisaje Entrenable")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(frameon=True)
    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod05_barren_plateaus.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica de Barren Plateaus guardada en: {out_path}")


def main() -> None:
    print("=" * 68)
    print("MÓDULO 05: PARAMETER-SHIFT, QUANTUM KERNELS Y BARREN PLATEAUS")
    print("=" * 68)
    verify_parameter_shift()
    run_quantum_kernel_classifier()
    measure_barren_plateaus()


if __name__ == "__main__":
    main()
