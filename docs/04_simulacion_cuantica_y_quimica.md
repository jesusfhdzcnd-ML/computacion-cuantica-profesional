# Módulo 04: Simulación Cuántica, Materia Condensada y Química Cuántica

**Códigos asociados:**
- [`src/mod04_simulacion_quimica/dinamica_trotter_ising.py`](../src/mod04_simulacion_quimica/dinamica_trotter_ising.py)
- [`src/mod04_simulacion_quimica/vqe_h2_pennylane.py`](../src/mod04_simulacion_quimica/vqe_h2_pennylane.py)

---

## 1. La Promesa Original de Feynman

Simular la dinámica de $N$ cuerpos cuánticos fuertemente correlacionados o resolver la ecuación de Schrödinger electrónica molecular exige en general un espacio de Fock de dimensión exponencial en $N$. La **simulación cuántica** es el área donde la ventaja física es más natural: mapear grados de libertad fermiónicos o de espín a qubits y evolucionar o estimar espectros directamente en Hilbert.

---

## 2. Mapeos Fermión-a-Qubit

En segunda cuantización, un Hamiltoniano electrónico o de Hubbard se escribe en términos de operadores de creación y aniquilación fermiónicos $\{a_p^\dagger, a_q\}$:
$$H = \sum_{p,q} h_{pq} a_p^\dagger a_q + \frac{1}{2}\sum_{p,q,r,s} h_{pqrs} a_p^\dagger a_q^\dagger a_s a_r$$
Los fermiones obedecen relaciones de anticonmutación canónicas $\{a_p, a_q^\dagger\} = \delta_{pq}$, $\{a_p, a_q\} = 0$, mientras que los operadores de espín/Pauli en sitios distintos **conmutan**. Debemos elegir un isomorfismo de álgebras que preserve la anticonmutación no local:

1. **Transformación de Jordan-Wigner (JW):** Almacena la ocupación del orbital $j$ directamente en el qubit $j$, y codifica la paridad acumulada en una cadena de $Z$:
   $$a_j^\dagger = \left(\bigotimes_{k=0}^{j-1} Z_k\right) \otimes \frac{X_j - iY_j}{2}, \qquad a_j = \left(\bigotimes_{k=0}^{j-1} Z_k\right) \otimes \frac{X_j + iY_j}{2}$$
   - *Ventaja:* Localidad de ocupación ($n_j = \frac{I - Z_j}{2}$).
   - *Desventaja:* Peso de Pauli (longitud de cadena) $\mathcal{O}(N)$ en general.
2. **Transformación de Bravyi-Kitaev (BK):** Almacena sumas parciales binarias de paridades en una estructura de árbol de Fenwick, reduciendo el peso de Pauli de cada operador fermiónico a $\mathcal{O}(\log N)$.
3. **Reducción por simetrías $\mathbb{Z}_2$ (*Qubit Tapering*):** Simetrías discretas exactas del Hamiltoniano molecular (conservación de paridad del número de electrones $N_\uparrow, N_\downarrow$, simetría de grupo puntual) corresponden a operadores de Pauli que conmutan con todo $H$. Tras diagonalizarlos mediante Clifford, los qubits correspondientes se fijan a $\pm 1$ y se eliminan del problema. Por ejemplo, el $\text{H}_2$ en base mínima STO-3G (4 espín-orbitales) se reduce exactamente de 4 qubits a **2 qubits** (O'Malley et al., *PRX* 2016).

---

## 3. Simulación Dinámica: Fórmulas Producto de Lie-Trotter-Suzuki

Para un Hamiltoniano $k$-local $H = \sum_{m=1}^{M} H_m$ donde cada $e^{-i H_m t}$ es fácil de implementar pero $[H_a, H_b] \neq 0$, aproximamos $U(t) = e^{-iHt}$ dividiendo $t$ en $r$ pasos de tamaño $\Delta t = t/r$:

### 3.1 Fórmulas de primer y segundo orden

- **Trotter de orden 1 ($S_1$):**
  $$S_1(\Delta t) = \prod_{m=1}^{M} e^{-i H_m \Delta t}, \qquad \|e^{-iH\Delta t} - S_1(\Delta t)\|_2 = \mathcal{O}(\Delta t^2)$$
  Al repetir $r$ pasos, el error acumulado escala como $r \cdot \mathcal{O}((t/r)^2) = \mathcal{O}(t^2 / r)$.
- **Trotter-Suzuki simétrico de orden 2 ($S_2$):**
  $$S_2(\Delta t) = \left(\prod_{m=1}^{M} e^{-i H_m \Delta t / 2}\right)\left(\prod_{m=M}^{1} e^{-i H_m \Delta t / 2}\right)$$
  Por simetría de inversión temporal ($S_2(-\Delta t)S_2(\Delta t) = I$), los términos pares en $\Delta t$ se cancelan, dejando error local $\mathcal{O}(\Delta t^3)$ y error global:
  $$\left\|e^{-iHt} - S_2(t/r)^r\right\|_2 = \mathcal{O}\!\left(\frac{t^3}{r^2}\right)$$

**Teorema de Escalamiento por Conmutadores (Childs et al., *PRX* 2021):** El error de Trotter no depende simplemente de la norma $\sum_m \|H_m\|$, sino de **conmutadores anidados** $\alpha_{\text{comm}} = \sum_{m_1, m_2, \dots} \|[H_{m_1}, [H_{m_2}, \dots]]\|$. Para Hamiltonianos locales en redes (Ising, Heisenberg, Hubbard), estos conmutadores cancelan la mayoría de términos, haciendo que Trotter supere en práctica a estimaciones pesimistas de LCU/QSVT en sistemas de escala intermedia.

---

## 4. Estimación de Estado Fundamental: VQE frente a QPE

### 4.1 El estándar físico: Precisión Química

En química cuántica, el objetivo de referencia es la **precisión química** (*chemical accuracy*):
$$\Delta E_{\text{chem}} = 1.6 \times 10^{-3}\text{ Ha} \approx 1.0\text{ kcal/mol} \approx 43.5\text{ meV}$$
(necesaria para predecir tasas de reacción a temperatura ambiente dentro de un orden de magnitud vía $e^{-\Delta E / k_B T}$).

### 4.2 Variational Quantum Eigensolver (VQE) — Era NISQ

Basado en el principio variacional de Rayleigh-Ritz:
$$E(\vec{\theta}) = \langle\psi(\vec{\theta})|H|\psi(\vec{\theta})\rangle \ge E_0$$
Un circuito parametrizado $|\psi(\vec{\theta})\rangle = U(\vec{\theta})|\psi_{\text{HF}}\rangle$ prepara estados de prueba mientras un optimizador clásico minimiza la energía medida en la base de Pauli $H = \sum_l c_l P_l$.

- **Ansätze inspirados en física (UCCSD):** *Unitary Coupled Cluster* con excitaciones simples y dobles:
  $$U(\vec{\theta}) = \exp\!\big(T(\vec{\theta}) - T^\dagger(\vec{\theta})\big), \qquad T = T_1 + T_2$$
  Respeta simetrías (número de partículas, espín), evita regiones estériles del espacio de Hilbert, pero produce circuitos profundos tras trotterización.
- **Hardware-Efficient Ansätze (HEA):** Capas alternadas de rotaciones locales y entrelazamiento nativo del chip. Poca profundidad, pero propensos a *Barren Plateaus* y violación de simetrías si no se restringen.
- **Limitación real de VQE:** El **costo de muestreo (shot noise)**. Para estimar $\langle H \rangle$ con precisión $\varepsilon$ cuando $H = \sum_l c_l P_l$, se requieren $\mathcal{O}\!\big((\sum_l |c_l|)^2 / \varepsilon^2\big)$ mediciones (mitigable mediante agrupación por conmutatividad qubit-wise o *Classical Shadows*).

### 4.3 QPE para Química Cuántica — Era FTQC

En computadoras tolerantes a fallos, QPE sobre un operador de evolución $U = e^{-iHt}$ (o mejor, sobre la *quantum walk* $W = e^{i\arccos(H/\alpha)}$ en Qubitization) proyecta un estado inicial con solapamiento $\gamma = |\langle\psi_0|\psi_{\text{init}}\rangle|$ directamente al autoestado fundamental con costo $\mathcal{O}(1/\varepsilon)$ en precisión (y $\mathcal{O}(1/\gamma^2)$ repeticiones, o $\mathcal{O}(1/\gamma)$ con amplificación de amplitud). El reto para físicos de materiales y químicos teóricos es diseñar estados iniciales clásicos (DMRG/MPS, CASSCF) con solapamiento no exponencialmente pequeño $\gamma$.

---

## 5. Explicación de los Códigos del Módulo

1. [`dinamica_trotter_ising.py`](../src/mod04_simulacion_quimica/dinamica_trotter_ising.py): Simula la dinámica cuántica del modelo de Ising 1D en campo transverso ($L=6$ qubits) comparando exponenciación matricial exacta (`scipy.linalg.expm`) frente a Trotter orden 1 y Trotter-Suzuki orden 2. Realiza un estudio de convergencia para $r \in \{4, 8, 16, 32, 64, 128\}$ pasos, verifica mediante regresión log-log las pendientes teóricas $-1$ y $-2$ y grafica tanto el escalamiento de error como la evolución de la magnetización local $\langle Z_0(t)\rangle$ en `outputs/mod04_trotter_scaling.png`.
2. [`vqe_h2_pennylane.py`](../src/mod04_simulacion_quimica/vqe_h2_pennylane.py): Construye en `PennyLane` el Hamiltoniano efectivo exacto de 2 qubits (Bravyi-Kitaev con reducción $\mathbb{Z}_2$, STO-3G) de la molécula de $\text{H}_2$ en 6 distancias internucleares ($0.50\text{ \AA}$ a $2.50\text{ \AA}$). Optimiza un ansatz UCCSD exacto para 2 qubits usando gradientes `param_shift`, verifica la diagonalización exacta (FCI) mediante `np.linalg.eigh` y comprueba que el error VQE está muy por debajo de la precisión química ($1.6\text{ mHa}$), guardando la curva de energía potencial en `outputs/mod04_vqe_h2_curva.png`.

---

## 6. Ejercicios de Nivel Investigador

1. **Agrupación de términos conmutantes (QWC):** Toma un Hamiltoniano molecular de 4 qubits (e.g. $\text{H}_2$ sin tapering o $\text{LiH}$ reducido) y escribe una rutina que agrupe sus cadenas de Pauli en conjuntos que conmutan qubit a qubit (*qubit-wise commuting*), midiendo cuánto reduce la varianza total del estimador de energía.
2. **Transición de fase cuántica en TFIM:** Usa `dinamica_trotter_ising.py` para diagonalizar el Hamiltoniano de Ising transverso variando la razón $h/J \in [0.2, 2.0]$ con $L=10$ qubits. Calcula el gap de energía $E_1 - E_0$ y la entropía de entrelazamiento de mitad de cadena $S(\rho_{L/2})$ en el punto crítico $h/J = 1$.
3. **ADAPT-VQE:** Implementa una versión mínima de ADAPT-VQE (Grimsley et al., *Nat. Commun.* 2019) que elija iterativamente de un pool de operadores $\{X_0 Y_1, Y_0 X_1, Z_0 Y_1, \dots\}$ aquel con mayor gradiente $| \langle [H, A_k] \rangle |$.

---

## Referencias Esenciales

- S. McArdle, S. Endo, A. Aspuru-Guzik, S. C. Benjamin & X. Yuan, *Quantum computational chemistry*, Rev. Mod. Phys. **92**, 015003 (2020).
- P. J. J. O'Malley et al., *Scalable Quantum Simulation of Molecular Energies*, Phys. Rev. X **6**, 031007 (2016).
- A. M. Childs, Y. Su, M. C. Tran, N. Wiebe & S. Zhu, *Theory of Trotter Error with Commutator Scaling*, Phys. Rev. X **11**, 011020 (2021).
- B. Bauer, S. Bravyi, M. Motta & G. K.-L. Chan, *Quantum Algorithms for Quantum Chemistry and Quantum Materials Science*, Chem. Rev. **120**, 12685 (2020).
