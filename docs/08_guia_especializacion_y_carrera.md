# Módulo 08: Guía Estratégica de Especialización, Carrera y Proyectos Capstone

Tras recorrer los fundamentos matemáticos, algorítmicos, físicos y tolerantes a fallos de la computación cuántica, este módulo está diseñado para ayudarte a **elegir una especialidad de alto impacto** aprovechando tu perfil como físico egresado.

---

## 1. Mapa de las 6 Áreas Principales de Especialización

### Área A: Algoritmos Cuánticos, QSVT y Teoría de la Complejidad
- **Qué haces día a día:** Diseñar algoritmos en modelos Block-Encoding/QSVT/Qubitization, demostrar cotas inferiores de consulta, realizar estimación de recursos FTQC (conteo exacto de qubits lógicos y compuertas $T$ / Toffoli para problemas industriales reales).
- **Herramientas y formalismo clave:** Análisis funcional, polinomios de Chebyshev, teoría de la complejidad (`BQP`, `QMA`), QSP/QSVT, compilación aritmética, estimadores de recursos (Qualtran, Bartiq, Azure Quantum Resource Estimator).
- **Encaje para un físico:** Ideal si te apasiona la física matemática, el álgebra lineal abstracta y las demostraciones rigurosas.
- **Dónde se trabaja:** Equipos de investigación en algoritmos (Google Quantum AI, IBM Quantum, Riverlane, Quantinuum, Xanadu, Alice & Bob, grupos de CS/Física Teórica en universidades).

### Área B: Corrección de Errores Cuánticos (QEC) y Arquitectura FTQC
- **Qué haces día a día:** Diseñar nuevos códigos (qLDPC, códigos de flujo/Floquet), desarrollar decodificadores rápidos (MWPM, Union-Find, BP+OSD, decodificadores neuronales en FPGA/ASIC), simular umbrales bajo ruido realista y optimizar protocolos de *Lattice Surgery* y cultivo de estados mágicos.
- **Herramientas y formalismo clave:** `Stim`, `PyMatching`, `ldpc`, álgebra sobre $\mathbb{F}_2$, homología celular, física estadística de vidrios de espín, C++/Rust para decodificadores en tiempo real.
- **Encaje para un físico:** **Una de las áreas con mayor demanda industrial actual.** Todo fabricante de hardware necesita físicos de QEC porque el cuello de botella de la industria ya no es hacer 100 qubits ruidosos, sino lograr qubits lógicos por debajo del umbral.

### Área C: Hardware Cuántico, Física de Dispositivos y Control Óptimo
- **Qué haces día a día:** Modelar Hamiltonianos de cQED, trampas de iones, pinzas de Rydberg o puntos cuánticos; diseñar compuertas de dos qubits rápidas con baja fuga; modelar sistemas abiertos (Lindblad/Redfield); calibrar pulsos en laboratorio (DRAG, CR, CZ adiabáticas) o diseñar control óptimo (GRAPE / CRAB).
- **Herramientas y formalismo clave:** Electrodinámica cuántica de circuitos, óptica cuántica, teoría de perturbaciones dependiente del tiempo (Schrieffer-Wolff), `QuTiP`, `Qiskit Dynamics`, simuladores EM (Ansys HFSS para superconductores), instrumentación RF/láser.
- **Encaje para un físico:** La transición más natural para físicos experimentales, de estado sólido o de óptica cuántica.

### Área D: Simulación Cuántica, Química Computacional y Ciencia de Materiales
- **Qué haces día a día:** Formular Hamiltonianos moleculares o de materia condensada (Hubbard, modelos de espín, química catalítica como FeMoco o baterías), combinar métodos clásicos avanzados (DMRG/Tensor Networks, DFT, CCSD(T)) con subrutinas cuánticas (QPE, Trotterización avanzada, *Sample-Based Quantum Diagonalization*), y benchmarking de precisión química.
- **Herramientas y formalismo clave:** Segunda cuantización, mapeos fermiónicos, química cuántica (`PySCF` en Linux/WSL, `OpenFermion`, `PennyLane`), redes tensoriales (`ITensor` / `TeNPy`), estimación de recursos químicos.
- **Encaje para un físico:** Excelente para físicos de materia condensada, física atómica/molecular o física computacional.

### Área E: Compiladores Cuánticos, Mitigación de Errores y HPC Híbrido
- **Qué haces día a día:** Optimizar pases de transpilación, síntesis de circuitos (Clifford+$T$, síntesis KAK), particionamiento de circuitos (*circuit cutting*), simuladores de redes tensoriales en GPU (`cuQuantum`), y orquestación híbrida CPU-GPU-QPU en centros de supercómputo.
- **Herramientas y formalismo clave:** `Qiskit` transpiler plugins, `TKET`, `Catalyst`/MLIR, `CUDA-Q`, C++/Python, teoría de grafos y optimización combinatoria para *routing*.
- **Encaje para un físico:** Ideal si te gusta la física computacional, el cómputo de alto rendimiento (HPC) y la ingeniería de software profunda.

### Área F: Quantum Machine Learning (QML) y Optimización Variacional
- **Qué haces día a día:** Investigar expresividad, generalización, geometría de circuitos parametrizados (QML equivariante), relación entre algoritmos variacionales y simulabilidad clásica (*dequantization* / *g-sim*), y heurísticas QAOA / cuántico-inspiradas para optimización.
- **Herramientas y formalismo clave:** `PennyLane`, `JAX`, álgebras de Lie dinámicas, teoría de aprendizaje estadístico, diseño unitario de Haar (*t-designs*).
- **Encaje para un físico:** Recomendable abordarla desde un **enfoque teórico crítico** (conectando con álgebras de Lie y redes tensoriales), evitando el "hype" superficial de aplicar PQC sin análisis de *barren plateaus* ni de simulabilidad clásica.

---

## 2. Matriz Comparativa de Decisión

| Área | Demanda Industria (2025–2030) | Peso Teoría vs. Software vs. Lab | Riesgo de "Hype" / Saturación | Puerta de entrada recomendada |
| :--- | :--- | :--- | :--- | :--- |
| **A. Algoritmos / QSVT** | Media-Alta (roles muy selectivos) | 75% Teoría / 25% Software | Bajo | PhD o publicaciones en estimación de recursos |
| **B. QEC / FTQC** | **Muy Alta (crítica)** | 50% Teoría / 50% Software | Muy Bajo | Contribuir a decodificadores (`Stim`/qLDPC) |
| **C. Hardware / Control** | **Muy Alta** | 40% Teoría / 30% SW / 30% Lab | Muy Bajo | Simulación cQED / Rydberg + pulso óptimo |
| **D. Simulación / Materiales** | Alta (Farma, Energía, Química) | 55% Teoría / 45% Software | Medio | Benchmarks híbridos DMRG/Tensor + QPE |
| **E. Compiladores / HPC** | Alta (Empresas de Stack & Cloud) | 20% Teoría / 80% Software | Muy Bajo | C++/Python + `cuQuantum` / transpiler passes |
| **F. QML / Optimización** | Media (muy competitiva) | 50% Teoría / 50% Software | **Alto** (si falta rigor) | Análisis de *barren plateaus* y simetrías |

---

## 3. Academia vs. Industria: Cómo Posicionarte como Físico Egresado

- **Si apuntas a Posgrado (Maestría/Doctorado):** Usa tu formación para producir un artículo o tesis con resultados numéricos/analíticos claros en QEC, control óptimo o simulación de muchos cuerpos. Un repositorio público reproducible en GitHub vale más que diez certificados de cursos introductorios.
- **Si apuntas directamente a la Industria (Quantum Software / QEC / Control Engineer):**
  1. Domina Python profesional (testing, tipado, perfilado numérico) y nociones de C++ o Rust.
  2. Elige **un** proyecto Capstone profundo de la sección siguiente y llévalo a calidad de publicación o librería open-source.
  3. Aprende a leer y reproducir resultados de *arXiv* (`quant-ph`) de forma semanal.

---

## 4. Proyectos Capstone Profesionales (Uno por Área)

Elige **uno** tras completar los Módulos 01–07 y desarróllalo en 4–6 semanas como pieza central de tu portafolio:

1. **Capstone A (Algoritmos / QSVT):** *Solucionador de Ecuación de Poisson 1D con QSVT*. Construye el block-encoding explícito de la matriz Laplaciana tridiagonal discreta $A$, sintetiza fases QSP para $P(x) \approx \delta/x$ con grado $d \ge 25$, resuelve $Au = f$ en `NumPy`/`Qiskit` y grafica el error relativo frente al número de condición $\kappa(N)$ al escalar la malla.
2. **Capstone B (QEC / FTQC):** *Comparativa de Umbral y Huella de Recursos: Surface Code vs. Código Bivariate Bicycle qLDPC*. Implementa un estudio en `Stim` comparando el Surface Code rotado bajo ruido anisotrópico (sesgado en $Z$) usando código estándar vs. XZZX, o implementa un decodificador BP+OSD sobre un código CSS qLDPC pequeño midiendo tasa de error lógico por ronda.
3. **Capstone C (Hardware / Control):** *Diseño de Compuerta Entrelazante CZ de Alta Fidelidad en Dos Transmons Acoplados*. Modela dos qutrits transmon con acoplador sintonizable en ecuación de Lindblad, optimiza la envolvente del pulso mediante gradiente (*GRAPE* con `scipy.optimize` o `JAX`) para lograr fidelidad de compuerta $\mathcal{F} > 99.9\%$ en $< 50\text{ ns}$ con fuga $< 10^{-4}$.
4. **Capstone D (Simulación / Química):** *Estudio de Precisión Química en Cadena de Hidrógeno $\text{H}_4$ (Geometría Cuadrada Fuertemente Correlacionada)*. Implementa mapeo Jordan-Wigner + reducción por simetrías, compara VQE-HEA vs. ADAPT-VQE frente a FCI exacto en el régimen de fuerte correlación estática (donde Hartree-Fock falla gravemente), y estima el número de shots realistas con agrupación QWC.
5. **Capstone E (Compiladores / HPC):** *Simulador de Redes Tensoriales (MPS) con SVD Truncada*. Extiende `simulador_tensorial.py` del Módulo 01 a un simulador *Matrix Product State* (MPS) con compresión por dimensión de enlace máxima $\chi_{\max}$, simulando un circuito de 40 qubits de baja entrelazabilidad y midiendo fidelidad frente a $\chi_{\max}$.
6. **Capstone F (QML Teórico):** *Clasificador Cuántico Equivariante bajo Simetría de Permutación o Rotación*. Construye un PQC invariante bajo un grupo discreto $G$ (e.g. simetría de intercambio de qubits $S_n$ usando generadores simétricos), mide la dimensión de su Álgebra de Lie Dinámica y demuestra empíricamente la ausencia de *barren plateaus* exponenciales frente a un ansatz genérico sin simetría.

---

## 5. Bibliografía Definitiva y Ecosistema Científico

### Libros de Texto Fundamentales
1. M. A. Nielsen & I. L. Chuang, *Quantum Computation and Quantum Information* (Cambridge).
2. J. Watrous, *The Theory of Quantum Information* (Cambridge) — Rigor matemático puro.
3. A. Kitaev, A. Shen & M. Vyalyi, *Classical and Quantum Computation* (AMS).
4. M. Schuld & F. Petruccione, *Machine Learning with Quantum Computers* (Springer).
5. D. A. Lidar & T. A. Brun (Eds.), *Quantum Error Correction* (Cambridge).

### Revistas, Conferencias y Recursos Vivos
- **Preprints diarios:** `arXiv:quant-ph` (imprescindible crear alertas por palabras clave).
- **Revistas top:** *PRX Quantum*, *Quantum* (open access, muy alto nivel técnico), *Physical Review A / Letters*, *npj Quantum Information*, *Nature Physics*.
- **Conferencias clave:** **QIP** (Quantum Information Processing — referencia mundial en teoría/algoritmos/QEC), **TQC** (Theory of Quantum Computation), **QCE** (IEEE Quantum Week — ingeniería y sistemas), **APS March Meeting** (hardware y física).
