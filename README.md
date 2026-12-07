# Guía Profesional de Computación Cuántica para Físicos

[![Python 3.11](https://img.shields.io/badge/Python-3.11-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![Qiskit](https://img.shields.io/badge/Qiskit-2.x%20%2B%20Aer-6929C4?logo=qiskit&logoColor=white)](https://www.ibm.com/quantum/qiskit)
[![PennyLane](https://img.shields.io/badge/PennyLane-0.45%2B-000000)](https://pennylane.ai/)
[![Stim](https://img.shields.io/badge/Stim%20%2B%20PyMatching-QEC-0F6B66)](https://github.com/quantumlib/Stim)
[![Verify Suite](https://github.com/jesusfhdzcnd-ML/computacion-cuantica-profesional/actions/workflows/verify.yml/badge.svg)](https://github.com/jesusfhdzcnd-ML/computacion-cuantica-profesional/actions/workflows/verify.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

Manual avanzado, riguroso y completamente ejecutable diseñado para **físicos, matemáticos e ingenieros** con formación en mecánica cuántica, álgebra lineal y Python científico que buscan dar el salto hacia el dominio profesional y la especialización en **Computación e Información Cuántica (QIC)**.

---

## ¿Para quién es este repositorio?

La mayoría de los recursos introductorios se quedan en compuertas básicas de 2 qubits, mientras que los artículos de *arXiv* asumen soltura inmediata en canales CPTP, QSVT, *barren plateaus*, ecuación de Lindblad y códigos de superficie. Este proyecto cierra esa brecha combinando **tres pilares**:

1. **Rigor de posgrado en español:** 8 manuales teóricos en [`docs/`](docs/) con derivaciones completas, literatura seminal y ejercicios de nivel investigador.
2. **Código multi-SDK verificado:** 13 simulaciones profesionales en [`src/`](src/) usando el estándar industrial de cada subcampo (`NumPy/SciPy` para fundamentos y QSVT, `Qiskit + Aer` para circuitos y ruido, `PennyLane` para VQE/QML, `Stim + PyMatching` para QEC).
3. **Manual de Estudio Offline (PDF de 39 páginas):** Diseñado para estudiar lejos de la computadora o en tablet/papel, con formulario de bolsillo y **16 problemas resueltos paso a paso con metodología y métodos alternativos**.

---

## Dos Formas de Estudiar

| Modalidad | Recurso principal | Ideal para |
| :--- | :--- | :--- |
| **Estudio Offline (Papel / Tablet)** | [`pdf/Manual_Estudio_Computacion_Cuantica_para_Fisicos.pdf`](pdf/Manual_Estudio_Computacion_Cuantica_para_Fisicos.pdf) | Repasar teoría, practicar demostraciones a mano y dominar los 16 problemas resueltos por múltiples vías. |
| **Práctica en Código (Multi-SDK)** | [`docs/`](docs/) + [`src/`](src/) + [`scripts/run_all.py`](scripts/run_all.py) | Experimentar numéricamente, modificar parámetros físicos y extender algoritmos hasta proyectos Capstone. |

---

## Galería Visual de Resultados Verificados

Todas las figuras se generan automáticamente al ejecutar [`scripts/run_all.py`](scripts/run_all.py) y validan leyes físicas o cotas teóricas mediante aserciones internas:

| QSP / QSVT desde cero (Módulo 03) | Disociación de $\mathrm{H}_2$ por VQE (Módulo 04) |
| :---: | :---: |
| ![QSP y QSVT](outputs/mod03_qsp_qsvt.png) | ![VQE H2](outputs/mod04_vqe_h2_curva.png) |
| *Síntesis polinomial ($d=11$) de $0.85\tanh(4x)$ y transformación espectral exacta ($\sim 10^{-15}$) sobre matriz $4\times 4$.* | *Ansatz UCCSD en PennyLane igualando FCI exacto por debajo de la precisión química ($<1.6\text{ mHa}$).* |

| Barren Plateaus: Global vs. Local (Módulo 05) | Control de Transmon y Pulsos DRAG (Módulo 06) |
| :---: | :---: |
| ![Barren Plateaus](outputs/mod05_barren_plateaus.png) | ![DRAG y Ramsey](outputs/mod06_transmon_drag_y_ramsey.png) |
| *Colapso exponencial de $\mathrm{Var}[\partial_{\theta_0}C]$ para observable global $Z^{\otimes n}$ frente a paisaje entrenable local.* | *Integración Lindblad en qutrit: supresión de fuga a $\lvert 2\rangle$ en $6.8\times$ con DRAG e interferometría de Ramsey $T_2$.* |

| Mitigación REM + ZNE Richardson (Módulo 06) | Umbral del Surface Code Rotado (Módulo 07) |
| :---: | :---: |
| ![ZNE Mitigación](outputs/mod06_zne_mitigacion.png) | ![Surface Code Threshold](outputs/mod07_surface_code_threshold.png) |
| *Reducción del sesgo de $\langle Z^{\otimes 4}\rangle$ de $0.4103$ (crudo) a $0.0599$ mediante lectura + folding $\lambda\in\{1,3,5\}$.* | *Simulación de $20\,000$ trayectorias/punto ($d=3,5,7$) con `Stim + PyMatching`: cruce en $p_{\mathrm{th}} \approx 0.66\%$.* |

---

## ¿Por qué un físico tiene ventaja estratégica aquí?

| Tu formación en Física | Su traducción en Computación Cuántica |
| :--- | :--- |
| Mecánica Cuántica (postulados, espines, Ehrenfest) | Espacios de Hilbert $(\mathbb{C}^2)^{\otimes n}$, matrices de densidad, POVMs, canales CPTP |
| Álgebra Lineal y Teoría de Grupos | Grupo de Pauli $\mathcal{P}_n$, grupo de Clifford, formalismo estabilizador sobre $\mathbb{F}_2$, QSVT |
| Sistemas Abiertos / Mecánica Estadística | Ecuación maestra de Lindblad (GKSL), tiempos $T_1, T_2$, ruido depolarizante y mitigación |
| Materia Condensada / Química Cuántica | Mapeos fermión-a-qubit (Jordan-Wigner, Bravyi-Kitaev), Trotter-Suzuki, VQE, QPE |
| Electrodinámica / Óptica Cuántica / RMN | Circuit QED (transmons), Hamiltonianos dependientes del tiempo, RWA, pulsos DRAG |
| Transiciones de Fase / Percolación / Modelos de Ising | Códigos de superficie (*Surface Codes*), umbrales de tolerancia a fallos y decodificación MWPM |

---

## Estructura del Repositorio

```text
computacion-cuantica-profesional/
├── .github/workflows/verify.yml        # CI automático en Python 3.11 (ejecuta los 13 módulos)
├── docs/                               # Manuales teóricos por módulo (01 a 08) en Markdown
├── src/                                # Códigos ejecutables y comentados por módulo (ver src/README.md)
│   ├── mod01_fundamentos/              # Simulador tensorial propio + canales Kraus/Choi/Uhlmann
│   ├── mod02_algoritmos_clasicos/      # QFT/QPE y oscilación geométrica de Grover (Qiskit)
│   ├── mod03_algoritmos_modernos/      # QSP + Block-Encoding + QSVT desde cero (NumPy/SciPy)
│   ├── mod04_simulacion_quimica/       # Escalamiento Trotter-Suzuki e H2 VQE (PennyLane)
│   ├── mod05_qml_optimizacion/         # QAOA Max-Cut, Quantum Kernel y Barren Plateaus
│   ├── mod06_hardware_ruido/           # Lindblad + DRAG en transmon + transpilación y ZNE
│   └── mod07_qec_ftqc/                 # Código Steane [[7,1,3]] en F_2 + umbral Surface Code
├── outputs/                            # 9 gráficas científicas generadas y verificadas
├── pdf/
│   ├── Manual_Estudio_Computacion_Cuantica_para_Fisicos.pdf  # Manual offline compilado (39 págs.)
│   ├── manual_estudio_computacion_cuantica.tex               # Fuente maestro LaTeX
│   └── capitulos/                      # Capítulos modulares LaTeX + Apéndice Formulario
├── scripts/
│   ├── run_all.py                      # Runner maestro que verifica los 13 scripts y sus gráficas
│   └── build_pdf.py                    # Compilador automático LaTeX (pdflatex x2 + chequeo de log)
├── CONTRIBUTING.md                     # Guía para aportar erratas, soluciones alternativas o código
├── LICENSE                             # Licencia MIT
├── pyproject.toml
└── requirements.txt
```

---

## Currículo Completo (Módulos 01–08)

| Módulo | Manual Teórico | Códigos Ejecutables | Stack Principal |
| :--- | :--- | :--- | :--- |
| **01. Fundamentos e Información Cuántica** | [`docs/01_fundamentos_informacion_cuantica.md`](docs/01_fundamentos_informacion_cuantica.md) | [`simulador_tensorial.py`](src/mod01_fundamentos/simulador_tensorial.py)<br>[`canales_cuanticos.py`](src/mod01_fundamentos/canales_cuanticos.py) | `NumPy`, `SciPy`, `Matplotlib` |
| **02. Algoritmos Fundamentales y Complejidad** | [`docs/02_algoritmos_fundamentales_y_complejidad.md`](docs/02_algoritmos_fundamentales_y_complejidad.md) | [`qft_y_qpe_qiskit.py`](src/mod02_algoritmos_clasicos/qft_y_qpe_qiskit.py)<br>[`grover_amplitud_qiskit.py`](src/mod02_algoritmos_clasicos/grover_amplitud_qiskit.py) | `Qiskit`, `Qiskit Aer` |
| **03. Algoritmos Modernos y QSVT** | [`docs/03_algoritmos_modernos_qsvt.md`](docs/03_algoritmos_modernos_qsvt.md) | [`qsp_y_qsvt_desde_cero.py`](src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py) | `NumPy`, `SciPy` |
| **04. Simulación Cuántica y Química** | [`docs/04_simulacion_cuantica_y_quimica.md`](docs/04_simulacion_cuantica_y_quimica.md) | [`dinamica_trotter_ising.py`](src/mod04_simulacion_quimica/dinamica_trotter_ising.py)<br>[`vqe_h2_pennylane.py`](src/mod04_simulacion_quimica/vqe_h2_pennylane.py) | `PennyLane`, `NumPy`, `SciPy` |
| **05. Quantum Machine Learning y Optimización** | [`docs/05_qml_y_optimizacion.md`](docs/05_qml_y_optimizacion.md) | [`qaoa_maxcut_pennylane.py`](src/mod05_qml_optimizacion/qaoa_maxcut_pennylane.py)<br>[`qml_kernel_y_barren_plateaus.py`](src/mod05_qml_optimizacion/qml_kernel_y_barren_plateaus.py) | `PennyLane`, `NumPy`, `SciPy` |
| **06. Hardware, Control y Mitigación de Ruido** | [`docs/06_hardware_control_y_ruido.md`](docs/06_hardware_control_y_ruido.md) | [`lindblad_y_pulsos_drag.py`](src/mod06_hardware_ruido/lindblad_y_pulsos_drag.py)<br>[`transpilacion_ruido_y_zne_qiskit.py`](src/mod06_hardware_ruido/transpilacion_ruido_y_zne_qiskit.py) | `SciPy`, `Qiskit`, `Qiskit Aer` |
| **07. Corrección de Errores y FTQC** | [`docs/07_correccion_errores_y_ftqc.md`](docs/07_correccion_errores_y_ftqc.md) | [`estabilizadores_steane_codigo.py`](src/mod07_qec_ftqc/estabilizadores_steane_codigo.py)<br>[`surface_code_umbral_stim.py`](src/mod07_qec_ftqc/surface_code_umbral_stim.py) | `NumPy`, `Stim`, `PyMatching` |
| **08. Especialización, Carrera y Capstones** | [`docs/08_guia_especializacion_y_carrera.md`](docs/08_guia_especializacion_y_carrera.md) | 6 proyectos Capstone propuestos | Todos los anteriores |

---

## Hoja de Ruta Sugerida (24–36 Semanas)

1. **Fase 1 — Lenguaje Cuántico y Formalismo Operacional (Semanas 1–6):** Módulos 01 y 02. Dominar canales CPTP, matriz de Choi, complejidad (`BQP`, `QMA`), QFT, QPE y Grover. Construir simuladores tensoriales propios antes de depender de SDKs.
2. **Fase 2 — Unificación Algorítmica y Simulación Física (Semanas 7–16):** Módulos 03 y 04. Dominar Block-Encoding, QSP/QSVT, mapeos fermiónicos, Trotter-Suzuki y VQE/QPE respecto al estándar de precisión química ($1.6\text{ mHa}$).
3. **Fase 3 — Realidad Física, Ruido, QML Crítico y Tolerancia a Fallos (Semanas 17–26):** Módulos 05, 06 y 07. Entender *barren plateaus*, dinámica abierta de Lindblad, pulsos DRAG, mitigación ZNE, formalismo estabilizador y umbral en códigos de superficie con `Stim` + `PyMatching`.
4. **Fase 4 — Especialización y Proyecto Capstone (Semanas 27–36):** Módulo 08. Elegir una línea principal (QEC/FTQC, Hardware/Control, Algoritmos/QSVT, Simulación/Química, Compilación/HPC o QML teórico) y completar un proyecto Capstone reproducible.

---

## Instalación y Ejecución

Se recomienda **Python 3.11** para garantizar binarios precompilados estables de `qiskit-aer`, `stim` y `pymatching`.

### Windows (PowerShell)

```powershell
git clone https://github.com/jesusfhdzcnd-ML/computacion-cuantica-profesional.git
cd computacion-cuantica-profesional

py -3.11 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\pip.exe install -r requirements.txt

# Verificar los 13 scripts y regenerar las 9 gráficas en outputs/
.\.venv\Scripts\python.exe scripts/run_all.py
```

### Linux / macOS

```bash
git clone https://github.com/jesusfhdzcnd-ML/computacion-cuantica-profesional.git
cd computacion-cuantica-profesional

python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -r requirements.txt

python scripts/run_all.py
```

### Ejecutar un módulo individual o recompilar el PDF

```powershell
.\.venv\Scripts\python.exe src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py
.\.venv\Scripts\python.exe src/mod07_qec_ftqc/surface_code_umbral_stim.py

# Recompilar el PDF offline (requiere LaTeX / pdflatex instalado)
.\.venv\Scripts\python.exe scripts/build_pdf.py
```

---

## Convenciones Matemáticas

- **Orden de qubits:** En `NumPy`/`PennyLane`, el qubit `0` es el bit más significativo (big-endian $|q_0 q_1 \dots q_{n-1}\rangle$); en `Qiskit`, los bitstrings impresos siguen convención little-endian ($|q_{n-1}\dots q_1 q_0\rangle$). Consulta [`src/README.md`](src/README.md) para ver cómo se mapean entre sí.
- **Unidades:** Unidades atómicas ($\text{Ha}, a_0$) en química cuántica; $\hbar = 1$ en dinámica Hamiltoniana y control de pulsos (frecuencias en $\text{MHz}/\text{GHz}$ en transmons).
- **Entropía:** La entropía de von Neumann $S(\rho) = -\mathrm{Tr}(\rho \log_2 \rho)$ se expresa en **bits** (base 2), de modo que un par de Bell tiene $S(\rho_A) = 1\text{ bit}$.

---

## Contribuir y Licencia

Las contribuciones para mejorar explicaciones, corregir erratas matemáticas, aportar métodos alternativos de resolución o sumar nuevos experimentos son bienvenidas. Lee [`CONTRIBUTING.md`](CONTRIBUTING.md) antes de abrir un *Pull Request*.

Este proyecto se distribuye bajo la licencia [**MIT**](LICENSE).
