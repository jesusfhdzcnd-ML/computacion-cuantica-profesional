"""
Módulo 01: Simulador Tensorial desde Cero (NumPy)
=================================================
Implementa un simulador de vectores de estado almacenando el estado como un
tensor de rango n de forma (2, 2, ..., 2) en orden big-endian (qubit 0 es el eje 0).
Incluye:
  - Aplicación de compuertas de 1 y 2 qubits por contracción tensorial (O(2^n)).
  - Traza parcial, entropía de von Neumann y descomposición de Schmidt vía SVD.
  - Verificación exacta del protocolo de teleportación cuántica en las 4 ramas.
"""

from __future__ import annotations

import sys
from typing import Iterable, Sequence

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


# Compuertas elementales estándar (2x2 y 4x4)
I2 = np.eye(2, dtype=np.complex128)
X_GATE = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=np.complex128)
Y_GATE = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=np.complex128)
Z_GATE = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=np.complex128)
H_GATE = np.array([[1.0, 1.0], [1.0, -1.0]], dtype=np.complex128) / np.sqrt(2.0)
CNOT_GATE = np.array(
    [
        [1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 0.0, 1.0, 0.0],
    ],
    dtype=np.complex128,
)


class TensorStatevectorSimulator:
    """Simulador de estado puro mediante contracción tensorial local."""

    def __init__(self, n_qubits: int) -> None:
        if n_qubits < 1:
            raise ValueError("n_qubits debe ser >= 1.")
        self.n_qubits = n_qubits
        self.state = np.zeros((2,) * n_qubits, dtype=np.complex128)
        self.state[(0,) * n_qubits] = 1.0

    def reset(self) -> None:
        """Reinicia el registro al estado |0...0>."""
        self.state.fill(0.0)
        self.state[(0,) * self.n_qubits] = 1.0

    def set_single_qubit_state(self, qubit: int, ket: np.ndarray) -> None:
        """Inicializa un sistema de 1 qubit o reemplaza qubit si está factorizado."""
        ket = np.asarray(ket, dtype=np.complex128)
        ket = ket / np.linalg.norm(ket)
        if self.n_qubits == 1:
            self.state = ket.reshape((2,))
            return
        # Construimos el estado producto asumiendo otros qubits en |0>
        # Para inicialización arbitraria en qubit 0 (útil en teleportación)
        other_shape = (2,) * (self.n_qubits - 1)
        rest = np.zeros(other_shape, dtype=np.complex128)
        rest[(0,) * (self.n_qubits - 1)] = 1.0
        axes = list(range(self.n_qubits))
        axes.remove(qubit)
        full = np.tensordot(ket, rest, axes=0)
        # Mover eje 0 a la posición `qubit`
        self.state = np.moveaxis(full, 0, qubit)

    def apply_1q(self, gate: np.ndarray, target: int) -> None:
        """Aplica una compuerta 2x2 al qubit `target` sin construir matrices 2^n."""
        # Contracción local O(2^n) en lugar de producto matricial denso O(4^n):
        # tensordot contrae el índice columna (1) de `gate` con el eje `target` del
        # estado de forma (2,)*n (convención big-endian: eje 0 = qubit 0).
        # El nuevo eje 0 resultante se devuelve a la posición `target` con moveaxis.
        updated = np.tensordot(gate, self.state, axes=([1], [target]))
        self.state = np.moveaxis(updated, 0, target)

    def apply_2q(self, gate_4x4: np.ndarray, q0: int, q1: int) -> None:
        """Aplica una compuerta 4x4 sobre (q0, q1) por contracción tensorial."""
        if q0 == q1:
            raise ValueError("Los qubits objetivo deben ser distintos.")
        # Remodelamos la unitaria 4x4 a tensor (out_0, out_1, in_0, in_1) de forma (2,2,2,2)
        # para contraer únicamente los dos índices de entrada (2, 3) con (q0, q1).
        gate_tensor = gate_4x4.reshape(2, 2, 2, 2)
        updated = np.tensordot(gate_tensor, self.state, axes=([2, 3], [q0, q1]))
        self.state = np.moveaxis(updated, [0, 1], [q0, q1])

    def apply_cnot(self, control: int, target: int) -> None:
        """Aplica una compuerta CNOT(control -> target)."""
        self.apply_2q(CNOT_GATE, control, target)

    def statevector(self) -> np.ndarray:
        """Devuelve el vector de estado plano de longitud 2^n."""
        return self.state.reshape(-1)

    def measure_projective_branch(
        self, qubits: Sequence[int], outcome_bits: Sequence[int]
    ) -> tuple[float, np.ndarray]:
        """
        Proyecta los qubits dados al bitstring `outcome_bits` sin colapsar
        permanentemente el simulador, devolviendo (probabilidad, estado_colapsado).
        """
        slicer: list[int | slice] = [slice(None)] * self.n_qubits
        for q, b in zip(qubits, outcome_bits):
            slicer[q] = int(b)
        post = self.state[tuple(slicer)]
        prob = float(np.sum(np.abs(post) ** 2))
        if prob > 1e-15:
            post = post / np.sqrt(prob)
        return prob, post


def partial_trace(state_tensor: np.ndarray, keep_qubits: Iterable[int]) -> np.ndarray:
    """
    Calcula la matriz de densidad reducida rho_A = Tr_B(|psi><psi|)
    mediante contracción directa de índices en B.
    """
    n_qubits = state_tensor.ndim
    keep = sorted(keep_qubits)
    trace_out = [q for q in range(n_qubits) if q not in keep]
    # Reordenar ejes: primero keep, luego trace_out
    perm = keep + trace_out
    psi_perm = np.transpose(state_tensor, axes=perm)
    dim_a = 2 ** len(keep)
    dim_b = 2 ** len(trace_out)
    psi_mat = psi_perm.reshape(dim_a, dim_b)
    rho_a = psi_mat @ psi_mat.conj().T
    return rho_a


def von_neumann_entropy(rho: np.ndarray) -> float:
    """Entropía de von Neumann S(rho) = -Tr(rho log2 rho) en bits."""
    evals = np.linalg.eigvalsh(0.5 * (rho + rho.conj().T))
    evals = evals[evals > 1e-14]
    return float(-np.sum(evals * np.log2(evals)))


def schmidt_decomposition(
    state_tensor: np.ndarray, subsystem_a: Sequence[int]
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Descomposición de Schmidt |psi> = sum_i s_i |u_i>_A |v_i>_B vía SVD.
    Devuelve (valores_singulares s, U, Vh).
    """
    n_qubits = state_tensor.ndim
    sub_a = sorted(subsystem_a)
    sub_b = [q for q in range(n_qubits) if q not in sub_a]
    psi_perm = np.transpose(state_tensor, axes=sub_a + sub_b)
    psi_mat = psi_perm.reshape(2 ** len(sub_a), 2 ** len(sub_b))
    u, s, vh = np.linalg.svd(psi_mat, full_matrices=False)
    s = s[s > 1e-12]
    return s, u[:, : len(s)], vh[: len(s), :]


def verify_bell_and_ghz() -> None:
    """Verifica entrelazamiento y valores de Schmidt en Bell y GHZ-4."""
    # 1. Par de Bell |Phi+>
    sim_bell = TensorStatevectorSimulator(2)
    sim_bell.apply_1q(H_GATE, 0)
    sim_bell.apply_cnot(0, 1)
    rho_0 = partial_trace(sim_bell.state, [0])
    s_bell, _, _ = schmidt_decomposition(sim_bell.state, [0])
    ent_bell = von_neumann_entropy(rho_0)
    print(f"[Bell |Phi+>] S(rho_0) = {ent_bell:.6f} bits, Schmidt = {np.round(s_bell, 6)}")
    assert np.isclose(ent_bell, 1.0, atol=1e-12)
    assert np.allclose(s_bell, [1 / np.sqrt(2), 1 / np.sqrt(2)], atol=1e-12)

    # 2. Estado GHZ de 4 qubits: (|0000> + |1111>) / sqrt(2)
    sim_ghz = TensorStatevectorSimulator(4)
    sim_ghz.apply_1q(H_GATE, 0)
    for target in (1, 2, 3):
        sim_ghz.apply_cnot(0, target)
    rho_01 = partial_trace(sim_ghz.state, [0, 1])
    s_ghz, _, _ = schmidt_decomposition(sim_ghz.state, [0, 1])
    ent_ghz = von_neumann_entropy(rho_01)
    print(f"[GHZ-4]       S(rho_01) = {ent_ghz:.6f} bits, Schmidt = {np.round(s_ghz, 6)}")
    assert np.isclose(ent_ghz, 1.0, atol=1e-12)
    assert np.allclose(s_ghz, [1 / np.sqrt(2), 1 / np.sqrt(2)], atol=1e-12)


def verify_quantum_teleportation() -> None:
    """
    Verifica el protocolo completo de teleportación cuántica de un estado
    arbitrario |psi> en las 4 ramas de medición (m0, m1) in {0, 1}^2.
    Qubit 0: estado a teleportar |psi>
    Qubit 1: mitad de Alice del par de Bell
    Qubit 2: mitad de Bob del par de Bell
    """
    theta, phi = 1.13, 0.77
    psi_target = np.array(
        [np.cos(theta / 2.0), np.exp(1.0j * phi) * np.sin(theta / 2.0)],
        dtype=np.complex128,
    )

    sim = TensorStatevectorSimulator(3)
    sim.set_single_qubit_state(0, psi_target)

    # Crear par de Bell entre qubits 1 y 2
    sim.apply_1q(H_GATE, 1)
    sim.apply_cnot(1, 2)

    # Medición de Bell de Alice sobre qubits (0, 1)
    sim.apply_cnot(0, 1)
    sim.apply_1q(H_GATE, 0)

    print("\n[Teleportación Cuántica] Verificando las 4 ramas de Bell:")
    total_prob = 0.0
    for m0 in (0, 1):
        for m1 in (0, 1):
            prob, bob_state = sim.measure_projective_branch([0, 1], [m0, m1])
            total_prob += prob
            # Corrección clásica de Bob: X^{m1} seguido de Z^{m0}
            corrected = bob_state.copy()
            if m1 == 1:
                corrected = X_GATE @ corrected
            if m0 == 1:
                corrected = Z_GATE @ corrected
            fidelity = float(np.abs(np.vdot(psi_target, corrected)) ** 2)
            print(
                f"  Rama (m0={m0}, m1={m1}) -> prob={prob:.4f}, "
                f"fidelidad tras corrección Z^{m0} X^{m1} = {fidelity:.10f}"
            )
            assert np.isclose(prob, 0.25, atol=1e-12)
            assert np.isclose(fidelity, 1.0, atol=1e-12)

    assert np.isclose(total_prob, 1.0, atol=1e-12)


def main() -> None:
    print("=" * 68)
    print("MÓDULO 01: SIMULADOR TENSORIAL, SCHMIDT Y TELEPORTACIÓN CUÁNTICA")
    print("=" * 68)
    verify_bell_and_ghz()
    verify_quantum_teleportation()
    print("\n[OK] Todas las verificaciones tensoriales y de teleportación pasaron.")


if __name__ == "__main__":
    main()
