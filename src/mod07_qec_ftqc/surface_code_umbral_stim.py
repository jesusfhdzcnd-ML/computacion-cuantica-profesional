"""
Módulo 07: Simulación de Umbral del Surface Code Rotado (Stim + PyMatching)
===========================================================================
Simula memoria cuántica Z en el Surface Code rotado [[d^2, 1, d]] para
distancias d in {3, 5, 7} con d rondas de extracción de síndrome bajo ruido
de circuito completo (resets, Clifford 1Q/2Q, idling y mediciones).
Decodifica con Minimum-Weight Perfect Matching (PyMatching), verifica la
inversión de jerarquía por debajo y por encima del umbral p_th, estima p_th
y guarda la gráfica en outputs/mod07_surface_code_threshold.png.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pymatching
import stim

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

OUTPUT_DIR = Path(__file__).resolve().parents[2] / "outputs"


def simulate_surface_code_point(
    distance: int, physical_error: float, shots: int, seed: int
) -> tuple[float, float]:
    """
    Genera el circuito Stim de memoria Z, muestrea `shots` trayectorias y
    decodifica con PyMatching. Devuelve (tasa_error_logico, error_estandar).
    """
    circuit = stim.Circuit.generated(
        "surface_code:rotated_memory_z",
        rounds=distance,
        distance=distance,
        after_clifford_depolarization=physical_error,
        after_reset_flip_probability=physical_error,
        before_measure_flip_probability=physical_error,
        before_round_data_depolarization=physical_error,
    )
    # Detector Error Model (DEM): traduce los fallos físicos de circuito a eventos
    # de detección (paridad XOR de estabilizadores entre rondas t y t-1).
    # `decompose_errors=True` descompone errores correlacionados que disparan >2
    # detectores (hiperaristas, como errores Y) en aristas X/Z independientes para
    # que el decodificador MWPM (PyMatching) pueda resolver un grafo estándar.
    dem = circuit.detector_error_model(decompose_errors=True)
    matcher = pymatching.Matching.from_detector_error_model(dem)

    sampler = circuit.compile_detector_sampler(seed=seed)
    det_events, actual_obs = sampler.sample(shots=shots, separate_observables=True)
    predicted_obs = matcher.decode_batch(det_events)

    num_errors = int(np.sum(np.any(predicted_obs != actual_obs, axis=1)))
    p_l = num_errors / shots
    se = float(np.sqrt(max(p_l * (1.0 - p_l), 1.0 / (shots**2)) / shots))
    return p_l, se


def main() -> None:
    print("=" * 68)
    print("MÓDULO 07: UMBRAL DEL SURFACE CODE ROTADO (STIM + PYMATCHING)")
    print("=" * 68)

    distances = [3, 5, 7]
    phys_probs = [0.002, 0.004, 0.006, 0.008, 0.010, 0.012]
    shots = 20_000

    results: dict[int, list[float]] = {d: [] for d in distances}
    errors: dict[int, list[float]] = {d: [] for d in distances}

    for d in distances:
        print(f"\n  Distancia d = {d} ({shots} shots por punto):")
        for idx, p in enumerate(phys_probs):
            p_l, se = simulate_surface_code_point(
                distance=d, physical_error=p, shots=shots, seed=1000 * d + idx
            )
            results[d].append(p_l)
            errors[d].append(se)
            print(f"    p_phys={p:.3f} -> p_L={p_l:.5f} +/- {se:.5f}")

    # Cruce de umbral p_th: por debajo de p_th, aumentar d suprime exponencialmente
    # el error lógico (p_L ~ (p/p_th)^{(d+1)/2}); por encima de p_th, añadir más
    # qubits físicos introduce más fallos de los que el código corrige y p_L empeora.
    assert results[7][0] < results[5][0] < results[3][0], (
        "Por debajo del umbral (p=0.002) debe cumplirse p_L(7) < p_L(5) < p_L(3)."
    )
    assert results[7][1] < results[5][1] < results[3][1], (
        "Por debajo del umbral (p=0.004) debe cumplirse p_L(7) < p_L(5) < p_L(3)."
    )
    # Verificar inversión por encima del umbral (p = 0.012)
    assert results[7][-1] > results[3][-1], (
        "Por encima del umbral (p=0.012) debe cumplirse p_L(7) > p_L(3)."
    )

    # Estimar punto de cruce entre d=3 y d=7 mediante interpolación lineal de la diferencia
    diff_37 = np.array(results[3]) - np.array(results[7])
    p_th_est = None
    for i in range(len(phys_probs) - 1):
        if diff_37[i] >= 0.0 and diff_37[i + 1] < 0.0:
            w = diff_37[i] / (diff_37[i] - diff_37[i + 1])
            p_th_est = phys_probs[i] + w * (phys_probs[i + 1] - phys_probs[i])
            break
    assert p_th_est is not None
    print(f"\n  Umbral estimado (cruce d=3 vs d=7): p_th ~ {p_th_est * 100:.2f}%")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(figsize=(8, 4.8))
    colors = {3: "tab:blue", 5: "tab:orange", 7: "crimson"}
    for d in distances:
        ax.errorbar(
            phys_probs,
            results[d],
            yerr=errors[d],
            fmt="o-",
            lw=2,
            capsize=3,
            color=colors[d],
            label=f"Surface Code $d={d}$",
        )
    ax.axvline(p_th_est, color="gray", ls="--", alpha=0.7, label=f"Umbral $p_{{\\mathrm{{th}}}} \\approx {p_th_est*100:.2f}\\%$")
    ax.set_yscale("log")
    ax.set_xlabel("Tasa de error físico por compuerta/medición ($p$)")
    ax.set_ylabel("Tasa de error lógico ($p_L$)")
    ax.set_title("Umbral de Tolerancia a Fallos: Surface Code Rotado + MWPM")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(frameon=True)
    fig.tight_layout()
    out_path = OUTPUT_DIR / "mod07_surface_code_threshold.png"
    fig.savefig(out_path, dpi=150)
    plt.close(fig)
    print(f"\n[OK] Gráfica de umbral guardada en: {out_path}")


if __name__ == "__main__":
    main()
