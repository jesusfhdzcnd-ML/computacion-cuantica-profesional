# Módulo 03: Algoritmos Modernos — Block-Encoding, QSP y QSVT

**Código asociado:**
- [`src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py`](../src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py)

---

## 1. La Gran Unificación de los Algoritmos Cuánticos

Durante dos décadas, los algoritmos cuánticos parecían trucos aislados: QFT/QPE para periodicidad, Grover para búsqueda, caminatas cuánticas para grafos, HHL para sistemas lineales. A partir de 2016–2019 (Low & Chuang; Gilyén, Su, Low & Wiebe), surgió un marco algebraico unificador: **Quantum Signal Processing (QSP)** y su generalización matricial **Quantum Singular Value Transformation (QSVT)**.

QSVT permite aplicar **polinomios arbitrarios $P(A)$** a los valores singulares (o autovalores) de una matriz general $A$ incrustada en una unitaria, alcanzando complejidad óptima en casi todos los algoritmos conocidos:
- **Simulación Hamiltoniana:** $P(H) \approx e^{-iHt}$ mediante expansión de Jacobi-Anger (complejidad $\mathcal{O}(\alpha t + \frac{\log(1/\varepsilon)}{\log\log(1/\varepsilon)})$, óptima y aditiva).
- **Inversión matricial (HHL mejorado):** $P(A) \approx A^{-1}$ con dependencia exponencialmente mejor en la precisión $\mathcal{O}(\kappa \log(\kappa/\varepsilon))$ frente al $\mathcal{O}(\kappa^2/\varepsilon)$ original de HHL con QPE.
- **Búsqueda de Grover de punto fijo:** $P(x) \approx \mathrm{sgn}(x)$ aplicado al proyector del subespacio marcado.
- **Proyección al estado fundamental:** Filtro de paso bajo / función escalón sobre el espectro de $H$ con gap $\Delta$.

---

## 2. Combinación Lineal de Unitarias (LCU) y Block-Encoding

Un Hamiltoniano o matriz $A$ no suele ser unitario. Para procesarlo en un circuito unitario lo incrustamos en el bloque superior izquierdo de una unitaria más grande $U_A$.

### 2.1 Definición formal de Block-Encoding

Decimos que una unitaria $U_A$ de $(n + a)$ qubits es un $(\alpha, a, \varepsilon)$-**block-encoding** de una matriz $A \in \mathbb{C}^{2^n \times 2^n}$ si:
$$\left\| A - \alpha (\langle 0|^{\otimes a} \otimes I_n)\, U_A\, (|0\rangle^{\otimes a} \otimes I_n) \right\|_2 \le \varepsilon$$
Es decir, en forma matricial por bloques:
$$U_A = \begin{pmatrix} A/\alpha & * \\ * & * \end{pmatrix}$$
Para que $U_A$ pueda ser unitaria, necesariamente $\|A/\alpha\|_2 \le 1$, por lo que $\alpha \ge \|A\|_2$ actúa como factor de reescalamiento. Si $A$ es Hermítica con $\|A\|_2 \le 1$ ($\alpha=1, a=1$), existe una dilatación unitaria exacta:
$$U_A = \begin{pmatrix} A & \sqrt{I - A^2} \\ \sqrt{I - A^2} & -A \end{pmatrix}$$

### 2.2 LCU (Linear Combination of Unitaries)

¿Cómo se construye un block-encoding en la práctica, por ejemplo para un Hamiltoniano físico $H = \sum_{l=0}^{L-1} c_l U_l$ (con $c_l > 0$ y $U_l$ cadenas de Pauli)? Mediante el método **LCU** (Childs & Wiebe, 2012):
1. **PREPARE:** Prepara en $a = \lceil \log_2 L \rceil$ ancillas el estado de pesos:
   $$\mathrm{PREP}|0\rangle^{\otimes a} = \sum_{l=0}^{L-1} \sqrt{\frac{c_l}{\alpha}} |l\rangle, \qquad \alpha = \sum_{l=0}^{L-1} c_l$$
2. **SELECT:** Aplica $U_l$ condicionado al estado $|l\rangle$ de las ancillas:
   $$\mathrm{SEL} = \sum_{l=0}^{L-1} |l\rangle\langle l| \otimes U_l$$
3. **Despreparar:** Se verifica inmediatamente que:
   $$(\langle 0|^{\otimes a} \otimes I)\, \mathrm{PREP}^\dagger\, \mathrm{SEL}\, \mathrm{PREP}\, (|0\rangle^{\otimes a} \otimes I) = \sum_{l=0}^{L-1} \frac{c_l}{\alpha} U_l = \frac{H}{\alpha}$$
Por tanto, $U_H = \mathrm{PREP}^\dagger\,\mathrm{SEL}\,\mathrm{PREP}$ es un $(\alpha, a, 0)$-block-encoding exacto de $H$.

---

## 3. Quantum Signal Processing (QSP) en $SU(2)$

Consideremos un único qubit cuyo operador de señal depende de un parámetro escalar $x \in [-1, 1]$:
$$W(x) = \begin{pmatrix} x & i\sqrt{1 - x^2} \\ i\sqrt{1 - x^2} & x \end{pmatrix} = \exp\!\big(i \arccos(x)\, X\big)$$
Intercalando rotaciones de fase controlables $e^{i\phi_k Z}$ definimos la secuencia QSP de grado $d$ parametrizada por $\vec{\phi} = (\phi_0, \phi_1, \dots, \phi_d) \in \mathbb{R}^{d+1}$:
$$U_{\vec{\phi}}(x) = e^{i\phi_0 Z} \prod_{k=1}^{d} \Big( W(x)\, e^{i\phi_k Z} \Big) = \begin{pmatrix} P(x) & i Q(x)\sqrt{1-x^2} \\ i Q^*(x)\sqrt{1-x^2} & P^*(x) \end{pmatrix}$$

### 3.1 Teorema de Realizabilidad QSP (Low & Chuang, 2017)

**Teorema:** Existe un vector de fases $\vec{\phi} \in \mathbb{R}^{d+1}$ que genera el par $(P(x), Q(x))$ si y solo si:
1. $\deg(P) \le d$, $\deg(Q) \le d - 1$.
2. $P$ tiene paridad $d \bmod 2$ y $Q$ tiene paridad $(d-1) \bmod 2$.
3. Identidad de unitariedad en $[-1, 1]$: $|P(x)|^2 + (1 - x^2)|Q(x)|^2 = 1$ para todo $x \in [-1, 1]$.

**Caso notable (Polinomios de Chebyshev):** Si $\phi_0 = \phi_1 = \dots = \phi_d = 0$, entonces $U_{\vec{0}}(x) = W(x)^d$. Como $W(x) = e^{i\theta X}$ con $\cos\theta = x$, obtenemos exactamente:
$$W(x)^d = \begin{pmatrix} \cos(d\theta) & i\sin(d\theta) \\ i\sin(d\theta) & \cos(d\theta) \end{pmatrix} = \begin{pmatrix} T_d(x) & i U_{d-1}(x)\sqrt{1-x^2} \\ i U_{d-1}(x)\sqrt{1-x^2} & T_d(x) \end{pmatrix}$$
donde $T_d(x)$ y $U_{d-1}(x)$ son los **polinomios de Chebyshev** de primera y segunda especie.

En aplicaciones reales queremos aproximar una función objetivo $f(x)$ (por ejemplo $\mathrm{sgn}(x)$, $1/x$ fuera de $[-\delta, \delta]$, o $e^{-itx}$) con un polinomio real $P_{\text{real}}(x) = \mathrm{Re}[P(x)]$ acotado ($|P_{\text{real}}(x)| < 1$ en $[-1, 1]$). Existen algoritmos clásicos eficientes (descomposición de factores de Fourier/Chebyshev o optimización L-BFGS sobre ángulos simétricos) que encuentran $\vec{\phi}$ en tiempo polinomial en $d$.

---

## 4. Quantum Singular Value Transformation (QSVT)

¿Cómo pasamos de un escalar $x \in [-1, 1]$ en $SU(2)$ a una matriz arbitraria $A \in \mathbb{C}^{M \times N}$?

Sea $U$ un block-encoding de $A$ definido por los proyectores ortogonales $\Pi, \tilde{\Pi}$ tales que $A = \tilde{\Pi} U \Pi$ (en el caso cuadrado estándar, $\Pi = \tilde{\Pi} = |0\rangle\langle 0|^{\otimes a} \otimes I_n$). Por el **Teorema del Descomposición de Espacios Coseno-Seno (CS Decomposition / Jordan's Lemma)**:
La acción de $U$ y de las reflexiones de fase $\Pi_\phi = e^{i\phi(2\Pi - I)}$ y $\tilde{\Pi}_\phi = e^{i\phi(2\tilde{\Pi} - I)}$ se descompone en una **suma directa de subespacios bidimensionales independientes**, uno por cada valor singular $\sigma_j \in [0, 1]$ de la SVD $A = \sum_j \sigma_j |w_j\rangle\langle v_j|$!

En cada subespacio $j$, $\tilde{\Pi}_\phi U \Pi_{\phi'}$ actúa exactamente igual que una secuencia QSP con parámetro $x = \sigma_j$. Como consecuencia directa (**Teorema Fundamental de QSVT**, Gilyén et al. 2019):

Para un grado impar $d$:
$$\tilde{\Pi}\, U_{\vec{\phi}}\, \Pi = \sum_{j} P(\sigma_j)\, |w_j\rangle\langle v_j| = P^{(SV)}(A)$$
Para un grado par $d$:
$$\Pi\, U_{\vec{\phi}}\, \Pi = \sum_{j} P(\sigma_j)\, |v_j\rangle\langle v_j|$$

Cada aplicación alternada de $U$ y $U^\dagger$ separada por rotaciones controladas por un único qubit ancilla (de fase $2\phi_k$) incrementa en $1$ el grado polinomial. Esto implica que **con solo 1 ancilla adicional sobre el block-encoding**, podemos transformar todo el espectro de $A$ en paralelo con una profundidad lineal en el grado $d$ del polinomio.

### 4.1 Tabla resumen de aplicaciones QSVT

| Algoritmo | Función objetivo $f(x)$ | Grado polinomial $d$ | Complejidad resultante |
| :--- | :--- | :--- | :--- |
| **Simulación Hamiltoniana** | $\cos(tx), \sin(tx)$ vía Jacobi-Anger | $\mathcal{O}\!\big(t + \frac{\log(1/\varepsilon)}{\log\log(1/\varepsilon)}\big)$ | Óptima en $t$ y $\varepsilon$ |
| **Sistemas Lineales (QLSP)** | $\frac{\delta}{x}$ para $\lvert x \rvert \ge \delta = 1/\kappa$ | $\mathcal{O}(\kappa \log(\kappa/\varepsilon))$ | Exponencialmente mejor en $\varepsilon$ que HHL |
| **Amplificación de Amplitud** | $\mathrm{sgn}(x)$ cerca de $0$ | $\mathcal{O}(\frac{1}{\sqrt{a}}\log(1/\varepsilon))$ | Búsqueda de punto fijo sin sobre-rotación |
| **Proyector al Estado Base** | $\Theta(\mu - x)$ (filtro escalón) | $\mathcal{O}(\frac{\alpha}{\Delta}\log(1/\varepsilon))$ | Prepara estado fundamental si $\langle\psi_0 \vert \phi_{\text{init}}\rangle = \Omega(1)$ |

---

## 5. Explicación del Código del Módulo

[`qsp_y_qsvt_desde_cero.py`](../src/mod03_algoritmos_modernos/qsp_y_qsvt_desde_cero.py) implementa QSP y QSVT completamente desde cero en `NumPy/SciPy`:
1. **Verificación de Chebyshev:** Comprueba que $\vec{\phi} = \vec{0}$ reproduce exactamente $T_d(x)$ con error $< 10^{-12}$.
2. **Síntesis numérica de fases QSP:** Usa `scipy.optimize.minimize` (L-BFGS-B con fases simétricas para garantizar parte real pura y paridad impar) para aproximar una función filtro sigmoidal $f(x) = 0.85\tanh(6x)$ de grado $d=11$.
3. **Block-Encoding y QSVT matricial:** Construye explícitamente el block-encoding unitario $U_A$ de una matriz Hermítica aleatoria $4 \times 4$ con espectro en $(-1, 1)$, aplica la secuencia alternada QSVT sobre el circuito ampliado $8 \times 8$ y verifica que el bloque superior izquierdo coincide con el polinomio matricial $P(A)$ con error espectral $< 10^{-5}$.
4. Genera la gráfica comparativa del polinomio objetivo, la aproximación QSP y la coincidencia de valores singulares en `outputs/mod03_qsp_qsvt.png`.

---

## 6. Ejercicios de Nivel Investigador

1. **Inversión matricial QSVT ($A^{-1}$):** Modifica `qsp_y_qsvt_desde_cero.py` para sintetizar un polinomio impar de grado $d=21$ que aproxime $f(x) = \frac{1}{2\kappa x}$ en el dominio $[-1, -\frac{1}{\kappa}] \cup [\frac{1}{\kappa}, 1]$ para $\kappa = 4$. Aplica QSVT a una matriz Hermítica bien condicionada $A$ y resuelve $A|x\rangle = |b\rangle$.
2. **Simulación Hamiltoniana por Jacobi-Anger:** Usando la identidad $e^{-itx} = J_0(t) + 2\sum_{k\ge 1} (-i)^k J_k(t) T_k(x)$, encuentra las fases QSP para $\cos(tx)$ (par) y $\sin(tx)$ (impar) con $t=3$, combínalas vía LCU de 1 ancilla y compara contra `scipy.linalg.expm(-1j * A * t)`.
3. **Simetría de fases y estabilidad numérica:** Investiga por qué los algoritmos ingenuos de extracción de raíces polinomiales en QSP sufren inestabilidad numérica para grados $d > 30$, y por qué la parametrización de fases simétricas (Dong, Meng, Whaley & Lin, *PRA* 2021) resuelve el problema hasta $d > 1000$.

---

## Referencias Esenciales

- J. M. Martyn, Z. M. Rossi, A. K. Tan & I. L. Chuang, *Grand Unification of Quantum Algorithms*, PRX Quantum **2**, 040203 (2021) — El tutorial definitivo para físicos sobre QSP y QSVT.
- A. Gilyén, Y. Su, G. H. Low & N. Wiebe, *Quantum singular value transformation and beyond: exponential improvements for quantum matrix arithmetics*, STOC 2019 (arXiv:1806.01838).
- G. H. Low & I. L. Chuang, *Optimal Hamiltonian Simulation by Quantum Signal Processing*, PRL **118**, 010501 (2017).
- Y. Dong, X. Meng, K. B. Whaley & L. Lin, *Efficient phase-factor evaluation in quantum signal processing*, PRA **103**, 042419 (2021).
