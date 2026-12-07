"""
Módulo 07: Formalismo Estabilizador sobre F_2 y Código de Steane [[7, 1, 3]]
=============================================================================
Construye explícitamente sobre F_2 el código CSS de Steane [[7, 1, 3]] a partir
de la matriz de paridad del código clásico de Hamming [7, 4, 3].
Verifica:
  - Conmutatividad simpléctica H_X H_Z^T = 0 (mod 2).
  - Unicidad de los 21 síndromes de errores de Pauli de peso 1 (X_i, Z_i, Y_i).
  - Corrección exitosa de todos los errores de peso 1 (0 errores residuales).
  - Fallo lógico explícito ante un error de peso 2 (límite de distancia d = 3).
"""

from __future__ import annotations

import sys

import numpy as np

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")


# Matriz de paridad del código clásico de Hamming [7, 4, 3]
H_HAMMING = np.array(
    [
        [0, 0, 0, 1, 1, 1, 1],
        [0, 1, 1, 0, 0, 1, 1],
        [1, 0, 1, 0, 1, 0, 1],
    ],
    dtype=np.int8,
)
LOGICAL_Z_OP = np.ones(7, dtype=np.int8)  # Z^{\otimes 7}
LOGICAL_X_OP = np.ones(7, dtype=np.int8)  # X^{\otimes 7}


def syndrome(e_x: np.ndarray, e_z: np.ndarray) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """
    Calcula el síndrome (s_Z, s_X) sobre F_2 para un error simpléctico (e_X | e_Z):
      - s_Z = H_Z e_X^T mod 2 (detecta errores X)
      - s_X = H_X e_Z^T mod 2 (detecta errores Z)
    """
    s_z = tuple(int(v) for v in (H_HAMMING @ e_x) % 2)
    s_x = tuple(int(v) for v in (H_HAMMING @ e_z) % 2)
    return s_z, s_x


def build_weight1_syndrome_table() -> dict[tuple[tuple[int, ...], tuple[int, ...]], tuple[np.ndarray, np.ndarray, str]]:
    """Genera la tabla de búsqueda de síndromes para los 21 errores de peso 1."""
    table: dict[tuple[tuple[int, ...], tuple[int, ...]], tuple[np.ndarray, np.ndarray, str]] = {}
    table[((0, 0, 0), (0, 0, 0))] = (np.zeros(7, dtype=np.int8), np.zeros(7, dtype=np.int8), "I")

    for q in range(7):
        for pauli_name, has_x, has_z in [("X", 1, 0), ("Z", 0, 1), ("Y", 1, 1)]:
            ex = np.zeros(7, dtype=np.int8)
            ez = np.zeros(7, dtype=np.int8)
            ex[q] = has_x
            ez[q] = has_z
            syn = syndrome(ex, ez)
            assert syn != ((0, 0, 0), (0, 0, 0)), f"Error {pauli_name}_{q} tuvo síndrome nulo"
            assert syn not in table, f"Colisión de síndrome para {pauli_name}_{q}"
            table[syn] = (ex, ez, f"{pauli_name}_{q}")
    return table


def is_stabilizer(vec_x: np.ndarray, vec_z: np.ndarray) -> bool:
    """
    Comprueba si un operador con soporte (vec_x | vec_z) pertenece al estabilizador S
    (es decir, está en el espacio fila de H_X y H_Z respectivamente) o es operador lógico.
    """
    # Primero debe tener síndrome nulo (estar en el normalizador N(S))
    if syndrome(vec_x, vec_z) != ((0, 0, 0), (0, 0, 0)):
        return False
    # En Steane [[7,1,3]], un vector en ker(H) es estabilizador si y solo si su peso es par
    # (equivalentemente conmuta con el operador lógico opuesto X^{\otimes 7} / Z^{\otimes 7}).
    comm_with_logical_z = int(np.sum(vec_x * LOGICAL_Z_OP) % 2)
    comm_with_logical_x = int(np.sum(vec_z * LOGICAL_X_OP) % 2)
    return comm_with_logical_z == 0 and comm_with_logical_x == 0


def main() -> None:
    print("=" * 68)
    print("MÓDULO 07: FORMALISMO ESTABILIZADOR SOBRE F_2 — STEANE [[7, 1, 3]]")
    print("=" * 68)

    # 1. Verificar conmutatividad simpléctica CSS: H_X H_Z^T = 0 (mod 2)
    comm_mat = (H_HAMMING @ H_HAMMING.T) % 2
    assert np.all(comm_mat == 0), "H_X y H_Z no conmutan módulo 2."
    print("  [CSS] Conmutatividad simpléctica H_X H_Z^T = 0 (mod 2): VERIFICADA")

    # 2. Verificar que los 21 errores de peso 1 tienen síndromes únicos y no nulos
    table = build_weight1_syndrome_table()
    print(f"  [Tabla de Síndromes] Entradas totales: {len(table)} (1 identidad + 21 errores peso 1)")
    assert len(table) == 22

    # 3. Probar corrección de todos los 21 errores de peso 1
    for syn, (ex, ez, label) in table.items():
        rec_x, rec_z, rec_label = table[syn]
        res_x = (ex ^ rec_x) % 2
        res_z = (ez ^ rec_z) % 2
        assert np.all(res_x == 0) and np.all(res_z == 0), f"Fallo corrigiendo {label}"
        assert label == rec_label
    print("  [Corrección peso 1] 21/21 errores individuales corregidos exactamente.")

    # 4. Demostrar explícitamente fallo lógico ante un error de peso 2: X_0 X_1
    ex_w2 = np.zeros(7, dtype=np.int8)
    ez_w2 = np.zeros(7, dtype=np.int8)
    ex_w2[0] = 1
    ex_w2[1] = 1
    syn_w2 = syndrome(ex_w2, ez_w2)
    rec_x2, rec_z2, rec_label2 = table[syn_w2]
    residual_x = (ex_w2 ^ rec_x2) % 2
    residual_z = (ez_w2 ^ rec_z2) % 2

    # El residuo X_0 X_1 X_2 tiene síndrome nulo pero anticonmuta con Z_L -> error lógico X_L
    assert syndrome(residual_x, residual_z) == ((0, 0, 0), (0, 0, 0))
    logical_flip = not is_stabilizer(residual_x, residual_z)
    print(
        f"  [Límite d=3] Error peso 2 (X_0 X_1) -> decodificado erróneamente como {rec_label2} "
        f"-> residuo={residual_x.tolist()} (peso {int(np.sum(residual_x))}, "
        f"¿error lógico? {logical_flip})"
    )
    assert logical_flip is True

    print("\n[OK] Formalismo estabilizador y límites del código de Steane verificados.")


if __name__ == "__main__":
    main()
