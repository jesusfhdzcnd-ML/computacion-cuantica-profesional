# Guía del Código Fuente (`src/`)

Esta carpeta contiene **13 scripts ejecutables y autocontenidos** organizados en 7 módulos temáticos. Cada script verifica sus propios resultados mediante aserciones matemáticas y físicas (`assert`) y genera gráficas en [`../outputs/`](../outputs/).

---

## Arquitectura por Módulos

| Carpeta | SDK Principal | Scripts | Qué aprenderás leyendo el código |
| :--- | :--- | :--- | :--- |
| `mod01_fundamentos/` | `NumPy`, `SciPy` | `simulador_tensorial.py`<br>`canales_cuanticos.py` | Contracción tensorial $\mathcal{O}(2^n)$, traza parcial, SVD de Schmidt, teleportación, Kraus, matriz de Choi y fidelidad de Uhlmann. |
| `mod02_algoritmos_clasicos/` | `Qiskit`, `Qiskit Aer` | `qft_y_qpe_qiskit.py`<br>`grover_amplitud_qiskit.py` | QFT manual sin wrappers frágiles, QPE diádica y no-diádica ($\ge 4/\pi^2$), oráculo MCZ y oscilación geométrica de Grover. |
| `mod03_algoritmos_modernos/` | `NumPy`, `SciPy` | `qsp_y_qsvt_desde_cero.py` | Síntesis de fases QSP simétricas vía L-BFGS-B, block-encoding unitario y transformación espectral QSVT de matrices Hermíticas. |
| `mod04_simulacion_quimica/` | `NumPy`, `SciPy`, `PennyLane` | `dinamica_trotter_ising.py`<br>`vqe_h2_pennylane.py` | Escalamiento $\mathcal{O}(1/r)$ vs $\mathcal{O}(1/r^2)$ en TFIM, ansatz UCCSD en $\text{H}_2$ reducido $\mathbb{Z}_2$ y precisión química ($<1.6\text{ mHa}$). |
| `mod05_qml_optimizacion/` | `PennyLane`, `NumPy`, `SciPy` | `qaoa_maxcut_pennylane.py`<br>`qml_kernel_y_barren_plateaus.py` | QAOA Max-Cut ($p=1,2,3$), Parameter-Shift Rule, Quantum Kernel Ridge y colapso exponencial de gradientes en Barren Plateaus. |
| `mod06_hardware_ruido/` | `SciPy`, `Qiskit Aer` | `lindblad_y_pulsos_drag.py`<br>`transpilacion_ruido_y_zne_qiskit.py` | Integración RK45 de Lindblad en qutrit transmon, supresión de fuga DRAG + AC-Stark, Ramsey $T_2$, transpilación y mitigación REM + ZNE. |
| `mod07_qec_ftqc/` | `NumPy`, `Stim`, `PyMatching` | `estabilizadores_steane_codigo.py`<br>`surface_code_umbral_stim.py` | Álgebra simpléctica sobre $\mathbb{F}_2$ en Steane $[[7,1,3]]$, detectores espacio-temporales en `Stim` y umbral Surface Code con MWPM. |

---

## Convención de Orden de Qubits (Muy Importante)

Al estudiar y combinar múltiples SDKs, presta atención al orden de los bits:
- **`NumPy` y `PennyLane` (Big-Endian):** El qubit `0` corresponde al **bit más significativo** (eje `0` del tensor o primer factor del producto tensorial $|q_0 q_1 \dots q_{n-1}\rangle$). Por ejemplo, $|10\rangle$ tiene índice `2`.
- **`Qiskit` (Little-Endian en bitstrings y registros):** Al imprimir conteos (`counts`), el qubit `0` aparece en el **extremo derecho** del string (`q_{n-1}...q_1 q_0`). Por ello, en `grover_amplitud_qiskit.py` y `transpilacion_ruido_y_zne_qiskit.py` verás inversiones explícitas (`[::-1]`) al mapear bitstrings a índices de qubit.

---

## Cómo Leer y Extender los Scripts

1. Abre primero el manual teórico correspondiente en [`../docs/`](../docs/) para dominar las ecuaciones.
2. Lee los comentarios internos del script (explican la correspondencia exacta entre cada ecuación y la línea de código).
3. Ejecuta un script individual desde la raíz del proyecto:
   ```powershell
   .\.venv\Scripts\python.exe src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py
   ```
4. Prueba a resolver los **Ejercicios de Nivel Investigador** al final de cada capítulo modificando parámetros o extendiendo funciones existentes.
