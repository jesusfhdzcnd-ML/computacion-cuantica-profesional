"""
Runner Maestro: Ejecuta y Verifica los 13 Scripts de la Guía
============================================================
Ejecuta en orden todos los scripts de los módulos 01 a 07 usando el mismo
intérprete Python actual, mide los tiempos de ejecución, reporta fallos con
diagnóstico completo y devuelve código de salida 0 solo si todos pasan.
"""

from __future__ import annotations

import subprocess
import sys
import time
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]

SCRIPTS = [
    "src/mod01_fundamentos/simulador_tensorial.py",
    "src/mod01_fundamentos/canales_cuanticos.py",
    "src/mod02_algoritmos_clasicos/qft_y_qpe_qiskit.py",
    "src/mod02_algoritmos_clasicos/grover_amplitud_qiskit.py",
    "src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py",
    "src/mod04_simulacion_quimica/dinamica_trotter_ising.py",
    "src/mod04_simulacion_quimica/vqe_h2_pennylane.py",
    "src/mod05_qml_optimizacion/qaoa_maxcut_pennylane.py",
    "src/mod05_qml_optimizacion/qml_kernel_y_barren_plateaus.py",
    "src/mod06_hardware_ruido/lindblad_y_pulsos_drag.py",
    "src/mod06_hardware_ruido/transpilacion_ruido_y_zne_qiskit.py",
    "src/mod07_qec_ftqc/estabilizadores_steane_codigo.py",
    "src/mod07_qec_ftqc/surface_code_umbral_stim.py",
]

EXPECTED_OUTPUTS = [
    "outputs/mod01_canales_coherencia.png",
    "outputs/mod02_grover_oscilacion.png",
    "outputs/mod03_qsp_qsvt.png",
    "outputs/mod04_trotter_scaling.png",
    "outputs/mod04_vqe_h2_curva.png",
    "outputs/mod05_barren_plateaus.png",
    "outputs/mod06_transmon_drag_y_ramsey.png",
    "outputs/mod06_zne_mitigacion.png",
    "outputs/mod07_surface_code_threshold.png",
]


def main() -> int:
    print("=" * 72)
    print("EJECUCIÓN COMPLETA: GUÍA PROFESIONAL DE COMPUTACIÓN CUÁNTICA")
    print(f"Intérprete: {sys.executable}")
    print("=" * 72)

    results: list[tuple[str, bool, float]] = []
    t_global_start = time.perf_counter()

    for rel_path in SCRIPTS:
        script_path = ROOT / rel_path
        print(f"\n>>> Ejecutando {rel_path} ...")
        t0 = time.perf_counter()
        proc = subprocess.run(
            [sys.executable, str(script_path)],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        dt = time.perf_counter() - t0
        ok = proc.returncode == 0
        results.append((rel_path, ok, dt))

        if proc.stdout:
            print(proc.stdout.rstrip())
        if not ok:
            print(f"[FALLO] {rel_path} terminó con código {proc.returncode}")
            if proc.stderr:
                print("--- STDERR ---")
                print(proc.stderr.rstrip())

    total_dt = time.perf_counter() - t_global_start

    print("\n" + "=" * 72)
    print("RESUMEN DE VERIFICACIÓN")
    print("=" * 72)
    passed = 0
    for rel_path, ok, dt in results:
        status = "PASS" if ok else "FAIL"
        if ok:
            passed += 1
        print(f"  [{status}] {rel_path:<56s} ({dt:5.2f} s)")

    print("\nVerificando gráficas generadas:")
    missing_outputs = []
    for out_rel in EXPECTED_OUTPUTS:
        out_path = ROOT / out_rel
        exists = out_path.is_file() and out_path.stat().st_size > 0
        size_kb = out_path.stat().st_size / 1024.0 if exists else 0.0
        tag = "OK" if exists else "MISSING"
        print(f"  [{tag}] {out_rel:<45s} ({size_kb:6.1f} KB)")
        if not exists:
            missing_outputs.append(out_rel)

    print(f"\nTotal scripts: {passed}/{len(SCRIPTS)} pasaron | Tiempo total: {total_dt:.2f} s")
    if passed == len(SCRIPTS) and not missing_outputs:
        print("[ÉXITO] Toda la suite y todas las figuras fueron verificadas.")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
