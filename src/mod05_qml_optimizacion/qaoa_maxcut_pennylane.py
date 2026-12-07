"""
Módulo 05: QAOA para Max-Cut en Grafo de 6 Vértices (PennyLane)
==============================================================
Resuelve Max-Cut en un grafo no trivial de 6 nodos y 8 aristas usando QAOA
con p = 1, 2, 3 capas en PennyLane (default.qubit).
Compara la energía esperada y el ratio de aproximación alpha = <C> / C_max
frente a la enumeración exacta de los 2^6 = 64 cortes posibles.
"""

from __future__ import annotations

import sys

import numpy as np
import pennylane as qml
from scipy.optimize import minimize

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


# Grafo de 6 nodos, 8 aristas (con triángulos y ciclos para no ser bipartito)
EDGES = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 4),
    (4, 5),
    (5, 0),
    (0, 2),
    (3, 5),
]
N_NODES = 6


def exact_maxcut(n_nodes: int, edges: list[tuple[int, int]]) -> tuple[int, set[str]]:
    """Enumeración exacta de los 2^n cortes para hallar C_max y cortes óptimos."""
    best_cut = -1
    opt_strings: set[str] = set()
    for mask in range(1 << n_nodes):
        bits = format(mask, f"0{n_nodes}b")
        cut_val = sum(1 for u, v in edges if bits[u] != bits[v])
        if cut_val > best_cut:
            best_cut = cut_val
            opt_strings = {bits}
        elif cut_val == best_cut:
            opt_strings.add(bits)
    return best_cut, opt_strings


def build_cost_hamiltonian(edges: list[tuple[int, int]]) -> qml.Hamiltonian:
    """H_C = sum_{(u,v) in E} 0.5 * (I - Z_u Z_v), cuyo máximo es C_max."""
    coeffs = []
    ops = []
    for u, v in edges:
        coeffs.append(0.5)
        ops.append(qml.Identity(u))
        coeffs.append(-0.5)
        ops.append(qml.PauliZ(u) @ qml.PauliZ(v))
    return qml.Hamiltonian(coeffs, ops)


def main() -> None:
    print("=" * 68)
    print("MÓDULO 05: QAOA PARA MAX-CUT EN GRAFO DE 6 VÉRTICES")
    print("=" * 68)

    c_max, opt_bitstrings = exact_maxcut(N_NODES, EDGES)
    print(f"Grafo: {N_NODES} nodos, {len(EDGES)} aristas | C_max exacto = {c_max}")
    print(f"Número de cortes óptimos (de 64): {len(opt_bitstrings)}")

    dev = qml.device("default.qubit", wires=N_NODES)
    h_cost = build_cost_hamiltonian(EDGES)

    ratios = []
    rng = np.random.default_rng(42)

    for p_layers in (1, 2, 3):

        def qaoa_ansatz(params: np.ndarray) -> None:
            gammas = params[:p_layers]
            betas = params[p_layers:]
            for w in range(N_NODES):
                qml.Hadamard(wires=w)
            for layer in range(p_layers):
                # exp(-i gamma_l H_C): cada arista aporta exp(+i gamma/2 Z_u Z_v)
                for u, v in EDGES:
                    qml.IsingZZ(-float(gammas[layer]), wires=[u, v])
                # exp(-i beta_l sum X_i)
                for w in range(N_NODES):
                    qml.RX(2.0 * float(betas[layer]), wires=w)

        @qml.qnode(dev)
        def expected_cut(params: np.ndarray) -> float:
            qaoa_ansatz(params)
            return qml.expval(h_cost)

        @qml.qnode(dev)
        def state_probs(params: np.ndarray) -> np.ndarray:
            qaoa_ansatz(params)
            return qml.probs(wires=range(N_NODES))

        # Varios reinicios con rampa tipo adiabática para evitar mínimos locales
        best_val = -1e9
        best_params = None
        for trial in range(4):
            if trial == 0:
                init_g = np.linspace(0.2, 0.8, p_layers)
                init_b = np.linspace(0.7, 0.2, p_layers)
                x0 = np.concatenate([init_g, init_b])
            else:
                x0 = rng.uniform(0.0, np.pi, size=2 * p_layers)

            res = minimize(
                lambda prm: -float(expected_cut(prm)),
                x0=x0,
                method="BFGS",
                options={"maxiter": 120},
            )
            val = -float(res.fun)
            if val > best_val:
                best_val = val
                best_params = res.x

        assert best_params is not None
        probs = np.asarray(state_probs(best_params))
        opt_prob = sum(float(probs[int(b, 2)]) for b in opt_bitstrings)
        alpha = best_val / c_max
        ratios.append(alpha)
        print(
            f"  QAOA p={p_layers} | <C>={best_val:.4f} / {c_max} | "
            f"ratio alpha={alpha:.4f} | P(corte óptimo)={opt_prob:.4f}"
        )

    assert ratios[1] >= ratios[0] - 1e-4
    assert ratios[2] >= ratios[1] - 1e-4
    assert ratios[-1] > 0.85
    print("\n[OK] QAOA optimizado correctamente: mejora monotónica de alpha con p.")


if __name__ == "__main__":
    main()
