"""
Compilador del Manual de Estudio en PDF (LaTeX / pdflatex)
=========================================================
Ejecuta pdflatex dos veces desde pdf/ para resolver tabla de contenidos,
lista de figuras y referencias cruzadas, verifica errores o referencias
indefinidas en el log y exporta el PDF final en:
  pdf/Manual_Estudio_Computacion_Cuantica_para_Fisicos.pdf
"""

from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__file__).resolve().parents[1]
PDF_DIR = ROOT / "pdf"
BUILD_DIR = PDF_DIR / "build"
TEX_FILE = "manual_estudio_computacion_cuantica.tex"
OUT_PDF_NAME = "Manual_Estudio_Computacion_Cuantica_para_Fisicos.pdf"


def run_pdflatex(pass_num: int) -> None:
    """Ejecuta una pasada de pdflatex en modo nonstop."""
    cmd = [
        "pdflatex",
        "-interaction=nonstopmode",
        "-halt-on-error",
        f"-output-directory={BUILD_DIR.name}",
        TEX_FILE,
    ]
    print(f">>> Ejecutando pdflatex (pasada {pass_num}/2) ...")
    proc = subprocess.run(
        cmd,
        cwd=str(PDF_DIR),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    if proc.returncode != 0:
        print(proc.stdout[-3000:])
        print(proc.stderr)
        raise RuntimeError(f"pdflatex falló en pasada {pass_num} con código {proc.returncode}")


def check_log(log_path: Path) -> None:
    """Revisa el log de compilación para verificar ausencia de errores o citas rotas."""
    text = log_path.read_text(encoding="utf-8", errors="replace")
    undefined_refs = [
        line for line in text.splitlines()
        if "LaTeX Warning: Reference" in line
        or "There were undefined references" in line
        or "File `" in line and "not found" in line
    ]
    overfulls = [line for line in text.splitlines() if "Overfull \\hbox" in line]
    pages_line = [line for line in text.splitlines() if "Output written on" in line]

    if pages_line:
        print(f"  {pages_line[-1].strip()}")
    print(f"  Warnings de referencias/archivos faltantes: {len(undefined_refs)}")
    for w in undefined_refs:
        print(f"    [WARN] {w}")
    print(f"  Overfull hbox detectados: {len(overfulls)}")
    for ov in overfulls[:10]:
        print(f"    [HBOX] {ov}")

    if undefined_refs:
        raise RuntimeError("Se encontraron referencias indefinidas o archivos faltantes en el log.")


def main() -> int:
    if shutil.which("pdflatex") is None:
        print("[ERROR] pdflatex no está disponible en PATH.")
        return 1

    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    run_pdflatex(1)
    run_pdflatex(2)

    built_pdf = BUILD_DIR / TEX_FILE.replace(".tex", ".pdf")
    final_pdf = PDF_DIR / OUT_PDF_NAME
    if not built_pdf.is_file():
        raise FileNotFoundError(f"No se generó {built_pdf}")

    shutil.copy2(built_pdf, final_pdf)
    log_path = BUILD_DIR / TEX_FILE.replace(".tex", ".log")
    check_log(log_path)

    size_kb = final_pdf.stat().st_size / 1024.0
    print(f"\n[OK] PDF generado correctamente: {final_pdf} ({size_kb:.1f} KB)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
