# Módulo 01: Fundamentos de Información Cuántica y Formalismo Operacional

**Códigos asociados:**
- [`src/mod01_fundamentos/simulador_tensorial.py`](../src/mod01_fundamentos/simulador_tensorial.py)
- [`src/mod01_fundamentos/canales_cuanticos.py`](../src/mod01_fundamentos/canales_cuanticos.py)

---

## 1. De la Mecánica Cuántica Tradicional a la Información Cuántica

En física teórica solemos pensar en estados puros $|\psi\rangle \in \mathcal{H}$ evolucionando unitariamente bajo la ecuación de Schrödinger $i\partial_t |\psi\rangle = H|\psi\rangle$, con observables autoadjuntos $O = O^\dagger$ medidos mediante proyectores espectrales. En **Computación e Información Cuántica (QIC)**, dos cambios de paradigma son fundamentales:

1. **Discretización y estructura tensorial:** El espacio de Hilbert de $n$ qubits es $\mathcal{H} = (\mathbb{C}^2)^{\otimes n} \cong \mathbb{C}^{2^n}$. Toda la riqueza computacional emerge de la estructura de producto tensorial y la imposibilidad de factorizar estados genéricos (entrelazamiento).
2. **Sistemas abiertos y operaciones generales:** Un procesador cuántico real nunca está aislado. Los estados son operadores de densidad $\rho \in \mathcal{D}(\mathcal{H})$, las mediciones son **POVMs** y la evolución física más general posible es un **canal cuántico (mapa CPTP)**, no una matriz unitaria.

---

## 2. Estados Mixtos, Traza Parcial y Descomposición de Schmidt

### 2.1 Operadores de densidad y traza parcial

Un operador de densidad $\rho \in \mathcal{L}(\mathcal{H})$ satisface:
1. Hermiticidad: $\rho = \rho^\dagger$.
2. Semidefinición positiva: $\rho \succeq 0$ ($\langle\psi|\rho|\psi\rangle \ge 0\ \forall |\psi\rangle$).
3. Traza unitaria: $\mathrm{Tr}(\rho) = 1$.

Para un sistema bipartito $\mathcal{H}_{AB} = \mathcal{H}_A \otimes \mathcal{H}_B$ en estado $\rho_{AB}$, el estado reducido accesible a un observador en $A$ se obtiene mediante la **traza parcial**:
$$\rho_A = \mathrm{Tr}_B(\rho_{AB}) = \sum_{j} (I_A \otimes \langle j|_B)\, \rho_{AB}\, (I_A \otimes |j\rangle_B)$$
La traza parcial es el único mapa lineal que preserva todos los valores esperados locales: $\mathrm{Tr}(O_A \rho_A) = \mathrm{Tr}((O_A \otimes I_B)\rho_{AB})$ para todo observable $O_A$ en $A$.

### 2.2 Descomposición de Schmidt y Purificación

**Teorema (Descomposición de Schmidt):** Todo estado puro bipartito $|\psi\rangle_{AB} \in \mathcal{H}_A \otimes \mathcal{H}_B$ admite una representación biorthonormal:
$$|\psi\rangle_{AB} = \sum_{i=1}^{r} \sqrt{\lambda_i}\, |u_i\rangle_A \otimes |v_i\rangle_B$$
donde $\lambda_i > 0$, $\sum_i \lambda_i = 1$, $\{|u_i\rangle_A\}$ y $\{|v_i\rangle_B\}$ son conjuntos ortonormales y $r \le \min(\dim\mathcal{H}_A, \dim\mathcal{H}_B)$ es el **rango de Schmidt**.

En álgebra matricial, si remodelamos el vector de amplitudes $\psi_{ij}$ en una matriz $\Psi \in \mathbb{C}^{d_A \times d_B}$, la descomposición de Schmidt **es exactamente la Descomposición en Valores Singulares (SVD)** $\Psi = U \Sigma V^\dagger$, con $\sqrt{\lambda_i} = \sigma_i(\Psi)$.

Consecuencias inmediatas:
- $|\psi\rangle_{AB}$ es separable (estado producto) si y solo si $r = 1$.
- Los espectros de $\rho_A$ y $\rho_B$ coinciden exactamente en sus autovalores no nulos $\{\lambda_i\}$.
- **Purificación:** Todo estado mixto $\rho_A$ con descomposición espectral $\sum_i \lambda_i |u_i\rangle\langle u_i|$ puede verse como el marginal de un estado puro $|\psi\rangle_{AB} = \sum_i \sqrt{\lambda_i}|u_i\rangle_A|i\rangle_B$ en un espacio ampliado ("Iglesia del Espacio de Hilbert Mayor", John Smolin).

### 2.3 Entropía de von Neumann

Para un estado $\rho$, la entropía de von Neumann mide la incertidumbre clásica/cuántica (o el entrelazamiento si $\rho = \rho_A$ proviene de un estado puro global):
$$S(\rho) = -\mathrm{Tr}(\rho \log_2 \rho) = -\sum_{i} \lambda_i \log_2 \lambda_i$$
Para el par de Bell $|\Phi^+\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$, $\rho_A = \frac{1}{2}I$, por lo que $S(\rho_A) = 1\text{ bit}$ (entrelazamiento maximal de un par de qubits, $1\text{ ebit}$).

---

## 3. Mediciones Generalizadas (POVMs)

Las mediciones proyectivas (PVM) requieren proyectores ortogonales $P_m P_n = \delta_{mn} P_m$. Cuando un sistema interactúa con una ancilla y se mide la ancilla proyectivamente, la estadística efectiva sobre el sistema se describe mediante un **POVM (Positive Operator-Valued Measure)**: una familia de operadores $\{E_m\}_{m}$ tales que:
$$E_m \succeq 0, \qquad \sum_m E_m = I, \qquad p(m) = \mathrm{Tr}(E_m \rho)$$
El teorema de **Neumark** garantiza que todo POVM puede implementarse como una medición proyectiva en un espacio de Hilbert dilatado $\mathcal{H} \otimes \mathcal{H}_{\text{anc}}$. Los POVMs permiten tareas imposibles con PVMs locales, como la discriminación inequívoca de estados no ortogonales (e.g., $|0\rangle$ vs $|+\rangle$).

---

## 4. Dinámica Abierta: Mapas CPTP, Kraus, Choi y Stinespring

Una transformación física válida $\mathcal{E}: \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_B)$ debe mapear estados válidos a estados válidos, incluso cuando $\mathcal{E}$ actúa solo sobre una parte de un sistema entrelazado con una referencia $R$. Esto exige dos condiciones:
1. **Preservación de traza (TP):** $\mathrm{Tr}(\mathcal{E}(\rho)) = \mathrm{Tr}(\rho)$.
2. **Positividad Completa (CP):** $(\mathcal{I}_R \otimes \mathcal{E})(\rho_{RA}) \succeq 0$ para todo $\rho_{RA} \succeq 0$ y toda dimensión de $R$.

> **Nota clásica para físicos:** La transposición $\rho \mapsto \rho^T$ es positiva (preserva autovalores), pero **no** es completamente positiva: aplicada a un subsistema de $|\Phi^+\rangle\langle\Phi^+|$ produce autovalor $-1/2$ (criterio de Peres-Horodecki de separabilidad).

### 4.1 Tres representaciones equivalentes de un canal CPTP

1. **Representación de suma de operadores (Kraus):**
   $$\mathcal{E}(\rho) = \sum_{k=1}^{r} K_k \rho K_k^\dagger, \qquad \sum_{k=1}^{r} K_k^\dagger K_k = I_A$$
   Aquí $r \le d_A d_B$ es el rango de Kraus.
2. **Isomorfismo de Choi-Jamiołkowski:**
   Definimos el estado maximalmente entrelazado no normalizado $|\Omega\rangle = \sum_{i=0}^{d_A-1} |i\rangle_R |i\rangle_A$ (o normalizado $|\Phi^+\rangle = \frac{1}{\sqrt{d_A}}|\Omega\rangle$). La **matriz de Choi** es:
   $$J(\mathcal{E}) = (\mathcal{I}_R \otimes \mathcal{E})(|\Omega\rangle\langle\Omega|) = \sum_{i,j} |i\rangle\langle j|_R \otimes \mathcal{E}(|i\rangle\langle j|)$$
   **Teorema de Choi:** $\mathcal{E}$ es CP $\iff J(\mathcal{E}) \succeq 0$, y es TP $\iff \mathrm{Tr}_B(J(\mathcal{E})) = I_R$. Además, los autovectores de $J(\mathcal{E})$ reconstruyen directamente un conjunto mínimo de operadores de Kraus.
3. **Dilatación de Stinespring:**
   Todo canal CPTP equivale a acoplar el sistema a un entorno $E$ en estado puro $|0\rangle_E$, aplicar una evolución unitaria conjunta $U_{AE}$ y trazar el entorno:
   $$\mathcal{E}(\rho) = \mathrm{Tr}_E\!\left(U (\rho \otimes |0\rangle\langle 0|_E) U^\dagger\right)$$

### 4.2 Canales fundamentales de ruido en hardware

- **Amplitude Damping ($T_1$, relajación energética):** Modela emisión espontánea $|1\rangle \to |0\rangle$ con probabilidad $\gamma = 1 - e^{-t/T_1}$:
  $$K_0 = \begin{pmatrix} 1 & 0 \\ 0 & \sqrt{1-\gamma} \end{pmatrix}, \qquad K_1 = \begin{pmatrix} 0 & \sqrt{\gamma} \\ 0 & 0 \end{pmatrix}$$
- **Phase Damping / Dephasing ($T_\phi$, pérdida de coherencia sin intercambio de energía):**
  $$K_0 = \begin{pmatrix} 1 & 0 \\ 0 & \sqrt{1-\lambda} \end{pmatrix}, \qquad K_1 = \begin{pmatrix} 0 & 0 \\ 0 & \sqrt{\lambda} \end{pmatrix}$$
  Decae los términos fuera de la diagonal $\rho_{01} \mapsto \sqrt{1-\lambda}\,\rho_{01}$. Junto con $T_1$, define el tiempo de coherencia transversal $\frac{1}{T_2} = \frac{1}{2T_1} + \frac{1}{T_\phi}$.
- **Canal Depolarizante ($\mathcal{D}_p$):** Reemplaza el estado por el estado maximalmente mixto $I/d$ con probabilidad $p$:
  $$\mathcal{D}_p(\rho) = (1-p)\rho + p\frac{I}{2} = \left(1 - \frac{3p}{4}\right)\rho + \frac{p}{4}(X\rho X + Y\rho Y + Z\rho Z)$$

---

## 5. Métricas de Distancia y Fidelidad

Para comparar estados cuánticos (e.g. estado ideal vs. estado ruidoso), las dos métricas estándar son:

- **Distancia de traza:**
  $$D(\rho, \sigma) = \frac{1}{2}\|\rho - \sigma\|_1 = \frac{1}{2}\mathrm{Tr}\sqrt{(\rho - \sigma)^\dagger(\rho - \sigma)}$$
  Tiene interpretación operacional directa: la probabilidad óptima de distinguir $\rho$ de $\sigma$ en un solo disparo (*Helstrom bound*) es $\frac{1}{2}(1 + D(\rho,\sigma))$.
- **Fidelidad de Uhlmann-Jozsa:**
  $$F(\rho, \sigma) = \left(\mathrm{Tr}\sqrt{\sqrt{\rho}\,\sigma\,\sqrt{\rho}}\right)^2$$
  Cuando $\rho = |\psi\rangle\langle\psi|$ es puro, se simplifica a $F(|\psi\rangle, \sigma) = \langle\psi|\sigma|\psi\rangle$. Ambas métricas están relacionadas por las desigualdades de **Fuchs-van de Graaf**:
  $$1 - \sqrt{F(\rho,\sigma)} \le D(\rho,\sigma) \le \sqrt{1 - F(\rho,\sigma)}$$

---

## 6. Compuertas Universales y Arquitectura de Simuladores

### 6.1 Conjuntos universales y Teorema de Solovay-Kitaev

El conjunto continuo $SU(2^n)$ se puede generar exactamente con compuertas arbitrarias de 1 qubit más $\mathrm{CNOT}$. En arquitectura discreta (y sobre todo en computación tolerante a fallos), usamos conjuntos finitos universales como **Clifford + $T$**:
$$\mathcal{G}_{\text{Clifford}} = \langle H, S, \mathrm{CNOT}\rangle, \qquad T = \begin{pmatrix} 1 & 0 \\ 0 & e^{i\pi/4} \end{pmatrix}$$
El **Teorema de Solovay-Kitaev** demuestra que cualquier compuerta $U \in SU(2)$ puede aproximarse con precisión $\varepsilon$ usando una secuencia de longitud $\mathcal{O}(\log^c(1/\varepsilon))$ ($c \approx 3.97$, y $\mathcal{O}(\log(1/\varepsilon))$ con síntesis moderna tipo Ross-Selinger) de elementos de un conjunto finito denso cerrado bajo inversos.

### 6.2 Simulación Tensorial vs. Matricial Ingenua

Construir matrices unitarias $2^n \times 2^n$ para aplicar una compuerta de 1 qubit cuesta $\mathcal{O}(4^n)$ memoria y tiempo. En cambio, un vector de estado $|\psi\rangle$ puede almacenarse como un **tensor de rango $n$** de forma `(2, 2, ..., 2)`. Aplicar una compuerta de $k$ qubits solo contrae $k$ índices locales (complejidad $\mathcal{O}(2^{n+k})$ en tiempo y $\mathcal{O}(2^n)$ en memoria), exactamente la base de los simuladores de vectores de estado profesionales y el punto de partida hacia redes tensoriales (MPS / PEPS).

---

## 7. Explicación de los Códigos del Módulo

1. [`simulador_tensorial.py`](../src/mod01_fundamentos/simulador_tensorial.py): Implementa desde cero `TensorStatevectorSimulator` sin formar nunca matrices $2^n \times 2^n$. Calcula trazas parciales por contracción de tensores, entropía de von Neumann, descomposición de Schmidt vía SVD y verifica el protocolo completo de **teleportación cuántica** en las 4 ramas de medición de Bell (con fidelidad $1.000000$).
2. [`canales_cuanticos.py`](../src/mod01_fundamentos/canales_cuanticos.py): Implementa los canales de *Amplitude Damping*, *Phase Damping* y *Depolarizing*, construye sus matrices de Choi $J(\mathcal{E})$, verifica numéricamente positividad completa y preservación de traza, calcula fidelidad de Uhlmann y distancia de traza, y grafica la evolución de poblaciones y coherencias bajo $T_1, T_2$ en `outputs/mod01_canales_coherencia.png`.

---

## 8. Ejercicios de Nivel Investigador

1. **Reconstrucción de Kraus desde Choi:** Modifica `canales_cuanticos.py` para tomar la matriz de Choi $J(\mathcal{E})$ del canal depolarizante, diagonalizarla ($J = \sum_k \mu_k |v_k\rangle\langle v_k|$) y reconstruir operadores de Kraus mínimos $\tilde{K}_k = \sqrt{\mu_k}\,\mathrm{unvec}(|v_k\rangle)$. Verifica que producen exactamente el mismo canal $\sum_k \tilde{K}_k \rho \tilde{K}_k^\dagger$ aunque las $\tilde{K}_k$ difieran de las originales por una isometría unitaria.
2. **Descomposición de Schmidt y Ley de Área:** Usa `schmidt_decomposition` en `simulador_tensorial.py` para comparar la entropía de entrelazamiento bipartita de: (a) un estado GHZ de 10 qubits, (b) un estado W de 10 qubits y (c) un estado aleatorio de Haar de 10 qubits. Verifica que el estado aleatorio satura la cota de **Page** $S(\rho_A) \approx n_A - \frac{2^{n_A - n_B}}{2\ln 2}$.
3. **Límite de velocidad en simulador tensorial:** Extiende `TensorStatevectorSimulator` para soportar compuertas controladas arbitrarias y mide el tiempo de ejecución hasta $n = 22$ qubits en un circuito de capas entrelazantes. Analiza el cuello de botella de ancho de banda de memoria vs. FLOPs.
4. **Fuchs-van de Graaf empírico:** Genera 500 pares de matrices de densidad aleatorias (estados de Ginibre trazados) y grafica $D(\rho,\sigma)$ frente a $\sqrt{1 - F(\rho,\sigma)}$ comprobando las cotas superior e inferior.

---

## Referencias Esenciales

- M. A. Nielsen & I. L. Chuang, *Quantum Computation and Quantum Information* (10th Anniv. Ed., Cambridge University Press, 2010) — Caps. 2, 8, 9 y 11.
- J. Watrous, *The Theory of Quantum Information* (Cambridge University Press, 2018) — Tratamiento matemático definitivo de canales CPTP, normas de diamante y métricas.
- J. Preskill, *Lecture Notes for Ph219/CS219: Quantum Information* (Caltech) — Caps. 2 y 3 (Sistemas abiertos y Kraus/Choi).
