# Módulo 02: Algoritmos Fundamentales y Complejidad Cuántica

**Códigos asociados:**
- [`src/mod02_algoritmos_clasicos/qft_y_qpe_qiskit.py`](../src/mod02_algoritmos_clasicos/qft_y_qpe_qiskit.py)
- [`src/mod02_algoritmos_clasicos/grover_amplitud_qiskit.py`](../src/mod02_algoritmos_clasicos/grover_amplitud_qiskit.py)

---

## 1. Modelo de Circuitos y Teoría de la Complejidad Cuántica

Un algoritmo cuántico uniforme es una familia de circuitos $\{C_n\}$ generados en tiempo polinomial clásico por una máquina de Turing, con profundidad y número de compuertas $\mathrm{poly}(n)$, actuando sobre $|0\rangle^{\otimes n}$ (más ancillas) y seguidos de una medición en la base computacional.

### 1.1 Clases de complejidad fundamentales

- **`P` y `BPP`:** Problemas decidibles en tiempo polinomial determinista (`P`) o probabilista con error acotado $\le 1/3$ (`BPP`).
- **`BQP` (Bounded-Error Quantum Polynomial Time):** Lenguajes decidibles por una familia uniforme de circuitos cuánticos de tamaño $\mathrm{poly}(n)$ con probabilidad de error $\le 1/3$ (amplificable exponencialmente a $2^{-\mathrm{poly}(n)}$ por repetición mayoritaria). Se sabe que:
  $$\mathsf{P} \subseteq \mathsf{BPP} \subseteq \mathsf{BQP} \subseteq \mathsf{PP} \subseteq \mathsf{PSPACE}$$
- **`NP` vs. `BQP`:** No se cree que $\mathsf{NP} \subseteq \mathsf{BQP}$. La creencia estándar respaldada por separación con oráculo (BBBV) es que `BQP` y `NP` son incomparables: existen problemas en `BQP` que parecen fuera de la jerarquía polinomial (como *Forrelation*), y problemas `NP`-completos para los que la computación cuántica solo aporta aceleración cuadrática (Grover), no exponencial.
- **`QMA` (Quantum Merlin-Arthur):** El análogo cuántico de `NP`/`MA`, donde el testigo (*witness*) es un estado cuántico $|\psi\rangle$ y el verificador es un circuito `BQP`. El problema **Local Hamiltonian** ($k$-local Hamiltonian, encontrar si el estado fundamental tiene energía $\le a$ o $\ge b$ con $b-a \ge 1/\mathrm{poly}(n)$) es `QMA`-completo (Kitaev, 1999). Este resultado es crucial para los físicos: **ni siquiera una computadora cuántica tolerante a fallos puede encontrar en tiempo polinomial el estado fundamental de un Hamiltoniano genérico en el peor caso.**

### 1.2 Complejidad de Consultas (Query Complexity)

Cuando analizamos algoritmos frente a un oráculo $O_f |x\rangle|y\rangle = |x\rangle|y \oplus f(x)\rangle$, contamos el número de llamadas a $O_f$. La complejidad de consultas permite demostraciones rigurosas de cotas inferiores (método polinomial de Beals et al. y método del adversario de Ambainis) sin depender de hipótesis abiertas como $\mathsf{P} \neq \mathsf{NP}$.

---

## 2. Transformada Cuántica de Fourier (QFT) y Problema del Subgrupo Oculto

### 2.1 Definición y factorización producto

La QFT sobre $\mathbb{Z}_{2^n}$ es el operador unitario:
$$\mathrm{QFT}_{2^n}|x\rangle = \frac{1}{\sqrt{2^n}} \sum_{k=0}^{2^n - 1} e^{2\pi i x k / 2^n} |k\rangle$$
Escribiendo $x = x_0 2^{n-1} + x_1 2^{n-2} + \dots + x_{n-1}$ y denotando fracciones binarias $0.x_a x_{a+1}\dots = \sum_{m} x_{a+m} 2^{-m-1}$, la QFT factoriza exactamente como un estado producto:
$$\mathrm{QFT}_{2^n}|x_0 x_1 \dots x_{n-1}\rangle = \frac{1}{\sqrt{2^n}} \bigotimes_{j=0}^{n-1} \left(|0\rangle + e^{2\pi i (0.x_{n-1-j}\dots x_{n-1})}|1\rangle\right)$$
Esta factorización permite implementar la QFT con $\mathcal{O}(n^2)$ compuertas (Hadamards + rotaciones de fase controladas $R_k = \mathrm{diag}(1, e^{2\pi i / 2^k})$ + permutación SWAP al final), frente a las $\mathcal{O}(n 2^n)$ operaciones de la FFT clásica. Además, con aproximación truncando rotaciones con $k > \mathcal{O}(\log(n/\varepsilon))$, la profundidad baja a $\mathcal{O}(n \log n)$.

> **Matiz profesional importante:** La QFT no permite leer las $2^n$ amplitudes de Fourier de un vector arbitrario (el cuello de botella sigue siendo la medición); su poder reside en detectar **periodicidades globales** en interferencia constructiva.

### 2.2 Problema del Subgrupo Oculto (HSP)

Dada una función $f: G \to S$ constante en las clases laterales (*cosets*) de un subgrupo oculto $H \le G$ y distinta entre clases distintas, hallar generadores de $H$.
- Para **grupos abelianos finitos** ($G = \mathbb{Z}_N$, $\mathbb{Z}_2^n$, etc.), la QFT sobre $G$ resuelve el HSP en tiempo polinomial $\mathrm{poly}(\log|G|)$. Esto unifica los algoritmos de **Deutsch-Jozsa**, **Bernstein-Vazirani**, **Simon** y **Shor**.
- Para **grupos no abelianos** ($S_n$ asociado a isomorfismo de grafos, o grupo diedral $D_N$ asociado a *Lattice Shortest Vector Problem*), la QFT estándar falla o requiere mediciones entrelazadas difíciles.

---

## 3. Estimación de Fase Cuántica (QPE) y Algoritmo de Shor

### 3.1 QPE como espectroscopia cuántica

Dado un operador unitario $U$ y un autoestado $|\psi\rangle$ tal que $U|\psi\rangle = e^{2\pi i \phi}|\psi\rangle$ con $\phi \in [0, 1)$:
1. Preparamos un registro de conteo de $t$ qubits en $|+\rangle^{\otimes t}$ y el registro de estado en $|\psi\rangle$.
2. Aplicamos potencias controladas $U^{2^j}$ desde cada qubit de conteo $j$:
   $$\frac{1}{\sqrt{2^t}} \sum_{k=0}^{2^t-1} e^{2\pi i \phi k} |k\rangle \otimes |\psi\rangle$$
3. Aplicamos $\mathrm{QFT}^\dagger$ al registro de conteo y medimos un entero $m \in \{0, \dots, 2^t-1\}$, estimando $\hat{\phi} = m / 2^t$.

**Análisis de precisión:**
- Si $\phi = m_0 / 2^t$ es una fracción diádica exacta, $\Pr(m = m_0) = 1$.
- Si $\phi$ **no** es diádica, sea $\delta = \phi - m/2^t$. La probabilidad de medir el entero $m$ es:
  $$\Pr(m) = \frac{1}{2^{2t}} \frac{\sin^2(\pi 2^t \delta)}{\sin^2(\pi \delta)}$$
  Para el entero más cercano $m^*$ ($|\delta| \le 2^{-(t+1)}$), se cumple $\Pr(m^*) \ge \frac{4}{\pi^2} \approx 0.4053$. Usando $t = n + \lceil \log_2(2 + \frac{1}{2\epsilon}) \rceil$ qubits de conteo, obtenemos $|\hat{\phi} - \phi| \le 2^{-n}$ con probabilidad $\ge 1 - \epsilon$.

### 3.2 Algoritmo de Shor (Factorización)

La factorización de un entero compuesto $N$ se reduce probabilísticamente (Miller/Euler) a encontrar el **orden multiplicativo** $r$ de un entero coprimo $a \pmod N$: el menor $r \ge 1$ tal que $a^r \equiv 1 \pmod N$.
El operador multiplicación modular $U_a |y\rangle = |ay \bmod N\rangle$ tiene autoestados:
$$|u_s\rangle = \frac{1}{\sqrt{r}} \sum_{k=0}^{r-1} e^{-2\pi i s k / r} |a^k \bmod N\rangle, \qquad U_a |u_s\rangle = e^{2\pi i s / r} |u_s\rangle$$
Como $\frac{1}{\sqrt{r}}\sum_{s=0}^{r-1}|u_s\rangle = |1\rangle$, basta inicializar el registro objetivo en $|1\rangle$ y ejecutar QPE sobre $U_a$. La salida $\hat{\phi} \approx s/r$ se convierte en la fracción racional $s/r$ mediante el **algoritmo de fracciones continuas** en tiempo clásico $\mathcal{O}(\log^3 N)$. El cuello de botella práctico del algoritmo de Shor en hardware real es la aritmética modular reversible (multiplicadores de Beauregard/Gidney), que requiere $\sim 2n$ a $3n$ qubits lógicos y $\mathcal{O}(n^3)$ compuertas $T$.

---

## 4. Algoritmo de Grover y Amplificación de Amplitud

### 4.1 Geometría en el subespacio bidimensional

Supongamos un espacio de búsqueda de dimensión $N = 2^n$ con $M$ soluciones marcadas ($M \ll N$). Definimos los estados normalizados ortogonales:
$$|\alpha\rangle = \frac{1}{\sqrt{N - M}} \sum_{x \notin \text{sol}} |x\rangle, \qquad |\beta\rangle = \frac{1}{\sqrt{M}} \sum_{x \in \text{sol}} |x\rangle$$
El estado uniforme inicial $|s\rangle = H^{\otimes n}|0\rangle^{\otimes n}$ vive exactamente en el plano real $\mathrm{span}\{|\alpha\rangle, |\beta\rangle\}$:
$$|s\rangle = \cos(\theta)\,|\alpha\rangle + \sin(\theta)\,|\beta\rangle, \qquad \sin\theta = \sqrt{\frac{M}{N}}$$
Una iteración de Grover $G = D \cdot O_f$ combina dos reflexiones:
1. **Oráculo de fase:** $O_f = I - 2\sum_{x \in \text{sol}}|x\rangle\langle x|$ refleja respecto a $|\alpha\rangle$.
2. **Difusor de inversión sobre la media:** $D = 2|s\rangle\langle s| - I$ refleja respecto a $|s\rangle$.

El producto de dos reflexiones en un plano es una **rotación por ángulo $2\theta$** hacia $|\beta\rangle$. Tras $k$ iteraciones:
$$G^k |s\rangle = \cos\!\big((2k+1)\theta\big)\,|\alpha\rangle + \sin\!\big((2k+1)\theta\big)\,|\beta\rangle$$
La probabilidad de éxito es $P(k) = \sin^2((2k+1)\theta)$, alcanzando su máximo cerca de:
$$k^* = \left\lfloor \frac{\pi}{4\theta} \right\rfloor \approx \frac{\pi}{4}\sqrt{\frac{N}{M}}$$
Si se ejecutan demasiadas iteraciones, el vector rota más allá de $|\beta\rangle$ (*sobre-rotación* o *soufflé problem*).

### 4.2 Optimalidad (Cota BBBV) y Amplificación de Amplitud

Bennett, Bernstein, Brassard y Vazirani (1997) probaron que **cualquier** algoritmo cuántico de búsqueda no estructurada necesita $\Omega(\sqrt{N/M})$ consultas al oráculo; Grover es asintóticamente óptimo (y exacto hasta constantes multiplicativas, Zalka 1999).

**Generalización — Amplificación de Amplitud (Brassard et al., 2002):** Si un algoritmo cuántico $\mathcal{A}$ prepara $\mathcal{A}|0\rangle = \sqrt{1-a}|\Psi_{\text{bad}}\rangle + \sqrt{a}|\Psi_{\text{good}}\rangle$, podemos reemplazar $H^{\otimes n}$ por $\mathcal{A}$ y definir el operador $Q = -\mathcal{A} S_0 \mathcal{A}^\dagger S_\chi$, reduciendo el número de repeticiones necesarias de $\mathcal{O}(1/a)$ (clásico) a $\mathcal{O}(1/\sqrt{a})$. Combinada con QPE sobre $Q$, produce **Quantum Amplitude Estimation (QAE)**, logrando convergencia $\mathcal{O}(1/\varepsilon)$ frente al $\mathcal{O}(1/\varepsilon^2)$ de Monte Carlo clásico (aceleración cuadrática en finanzas, física estadística e integración numérica).

---

## 5. Explicación de los Códigos del Módulo

1. [`qft_y_qpe_qiskit.py`](../src/mod02_algoritmos_clasicos/qft_y_qpe_qiskit.py): Construye de forma explícita y modular la QFT directa/inversa y el circuito QPE en `Qiskit` (sin depender de wrappers susceptibles a cambios de versión) y los simula en `AerSimulator`. Verifica tanto una fase diádica exacta ($\phi = 5/16$, probabilidad $1.0$) como una fase no diádica ($\phi = 1/3$ con $t=6$ qubits de conteo, comprobando que la probabilidad del pico supera la cota teórica $4/\pi^2$ y el error de estimación es $< 2^{-t}$).
2. [`grover_amplitud_qiskit.py`](../src/mod02_algoritmos_clasicos/grover_amplitud_qiskit.py): Implementa el oráculo multi-controlado `MCZ` y el difusor de Grover para $n=4$ qubits ($N=16$), realiza un barrido de $k=0,\dots,8$ iteraciones en `AerSimulator` (4096 shots) y compara punto a punto las probabilidades empíricas contra la curva analítica exacta $\sin^2((2k+1)\theta)$, graficando la oscilación y la sobre-rotación en `outputs/mod02_grover_oscilacion.png`.

---

## 6. Ejercicios de Nivel Investigador

1. **QFT aproximada bajo ruido:** Modifica `build_qft_circuit` en `qft_y_qpe_qiskit.py` para truncar las rotaciones controladas $R_k$ con $k > k_{\max}$. Encuentra el $k_{\max}$ mínimo que mantiene la fidelidad de QPE para $\phi = 1/3$ con $t=8$ qubits por encima de $0.99$.
2. **Búsqueda con $M$ desconocido / Fixed-Point Search:** Implementa la variante de **Grover de Punto Fijo** (Yoder, Low & Chuang, *PRL* 2014) usando fases no iguales a $\pi$ (que conectan directamente con QSP del Módulo 03) para evitar el problema de sobre-rotación cuando $M/N$ no se conoce exactamente.
3. **Fracciones continuas para Shor:** Escribe una función clásica usando `fractions.Fraction.limit_denominator(N)` que tome las salidas de QPE de un operador modular simulado para $N = 15, a = 7$ y $N = 21, a = 2$, extraiga el periodo $r$ y calcule $\gcd(a^{r/2} \pm 1, N)$ para obtener los factores primos.
4. **Cota de complejidad en QPE paralelo vs. secuencial:** Compara la profundidad de circuito de QPE estándar frente a **Iterative QPE (IQPE)** de Kitaev usando un único qubit ancilla con medición y retroalimentación clásica (*mid-circuit measurement*).

---

## Referencias Esenciales

- R. Cleve, A. Ekert, C. Macchiavello & M. Mosca, *Quantum algorithms revisited*, Proc. R. Soc. Lond. A 454, 339–354 (1998) — La formulación unificada de QPE y algoritmos cuánticos.
- C. H. Bennett, E. Bernstein, G. Brassard & U. Vazirani, *Strengths and Weaknesses of Quantum Computing*, SIAM J. Comput. 26, 1510–1523 (1997) — Cota inferior $\Omega(\sqrt{N})$.
- A. Yu. Kitaev, A. H. Shen & M. N. Vyalyi, *Classical and Quantum Computation* (AMS, 2002) — Formalización de `BQP` y `QMA`-completitud de Local Hamiltonian.
- G. Brassard, P. Høyer, M. Mosca & A. Tapp, *Quantum Amplitude Amplification and Estimation*, Contemp. Math. 305 (2002).
