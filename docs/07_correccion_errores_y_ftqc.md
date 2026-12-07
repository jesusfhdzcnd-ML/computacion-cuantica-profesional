# Módulo 07: Corrección de Errores Cuánticos (QEC) y Computación Tolerante a Fallos (FTQC)

**Códigos asociados:**
- [`src/mod07_qec_ftqc/estabilizadores_steane_codigo.py`](../src/mod07_qec_ftqc/estabilizadores_steane_codigo.py)
- [`src/mod07_qec_ftqc/surface_code_umbral_stim.py`](../src/mod07_qec_ftqc/surface_code_umbral_stim.py)

---

## 1. De la Imposibilidad Aparente a la Discretización de Errores

A primera vista, la QEC parece imposible por tres razones: (1) el **Teorema de No-Clonación** prohíbe copiar $|\psi\rangle \mapsto |\psi\rangle|\psi\rangle|\psi\rangle$; (2) los errores físicos son **continuos** (rotaciones arbitrarias $e^{-i\epsilon \vec{n}\cdot\vec{\sigma}}$); (3) medir un estado cuántico **colapsa** la superposición.

La solución descansa en dos principios fundamentales:
1. **Codificación en subespacio entrelazado + medición de paridad (síndrome):** No medimos los qubits lógicos, sino operadores colectivos de paridad (e.g., $Z_1 Z_2$) que revelan el *error* sin revelar el *estado lógico*.
2. **Discretización de errores:** Todo operador de 1 qubit se expande en la base de Pauli $\{I, X, Y, Z\}$:
   $$E|\psi\rangle_L = (\alpha_I I + \alpha_X X + \alpha_Y Y + \alpha_Z Z)|\psi\rangle_L$$
   Cuando medimos los estabilizadores del síndrome, **la medición proyecta el error continuo** aleatoriamente sobre uno de los operadores discretos de Pauli $\{I, X, Y, Z\}$. Si podemos corregir $X$ y $Z$ (y por tanto $Y = iXZ$), ¡corregimos automáticamente cualquier rotación continua!

---

## 2. Formalismo de Estabilizadores y Representación Simpléctica

### 2.1 Grupo de Pauli y Subgrupo Estabilizador

El grupo de Pauli de $n$ qubits $\mathcal{P}_n$ consta de productos tensoriales de $\{I, X, Y, Z\}$ con fases globales $\{\pm 1, \pm i\}$. Un **código estabilizador** $[[n, k, d]]$ codifica $k$ qubits lógicos en $n$ qubits físicos con distancia $d$ mediante un subgrupo abeliano $\mathcal{S} < \mathcal{P}_n$ tal que $-I \notin \mathcal{S}$, generado por $n - k$ operadores independientes que conmutan entre sí:
$$\mathcal{S} = \langle g_1, g_2, \dots, g_{n-k} \rangle, \qquad \mathcal{C} = \{ |\psi\rangle \in (\mathbb{C}^2)^{\otimes n} : g_i |\psi\rangle = +|\psi\rangle\ \forall i \}$$
- **Operadores lógicos y Normalizador:** Un error $E \in \mathcal{P}_n$ que anticonmuta con al menos un generador $g_i$ cambia el síndrome y es detectable. Los operadores en el normalizador $\mathcal{N}(\mathcal{S}) \setminus \mathcal{S}$ conmutan con todos los estabilizadores pero actúan de forma no trivial dentro de $\mathcal{C}$: son los **operadores lógicos** $\bar{X}_j, \bar{Z}_j$.
- **Distancia $d$:** Es el peso mínimo (número de qubits donde actúa de forma no trivial) de cualquier operador en $\mathcal{N}(\mathcal{S}) \setminus \mathcal{S}$. Un código de distancia $d$ detecta hasta $d-1$ errores y corrige hasta $t = \lfloor (d-1)/2 \rfloor$ errores arbitrarios.

### 2.2 Álgebra Lineal sobre $\mathbb{F}_2$ (Formato Simpléctico)

Salvo la fase global, todo operador de Pauli $P \propto \bigotimes_{j=0}^{n-1} X_j^{x_j} Z_j^{z_j}$ se representa como un vector binario de longitud $2n$:
$$v(P) = (x_0, \dots, x_{n-1} \mid z_0, \dots, z_{n-1}) \in \mathbb{F}_2^{2n}$$
Dos operadores de Pauli $P_1, P_2$ conmutan si y solo si su producto interno simpléctico sobre $\mathbb{F}_2$ es cero:
$$v(P_1) \Lambda v(P_2)^T = x_1 \cdot z_2 + z_1 \cdot x_2 \equiv 0 \pmod 2, \qquad \Lambda = \begin{pmatrix} 0 & I_n \\ I_n & 0 \end{pmatrix}$$
Así, los $n-k$ generadores estabilizadores forman una matriz de comprobación de paridad binaria $H = [H_X \mid H_Z]$ de tamaño $(n-k) \times 2n$ con $H \Lambda H^T = 0 \pmod 2$, y el síndrome de un error $e = (e_X \mid e_Z)$ es simplemente $s = H \Lambda e^T \pmod 2$.

### 2.3 Teorema de Gottesman-Knill

El **Grupo de Clifford** $\mathcal{C}_n$ es el normalizador del grupo de Pauli ($\mathcal{C}_n = \{U : U \mathcal{P}_n U^\dagger = \mathcal{P}_n\}$), generado por $\{H, S, \mathrm{CNOT}\}$. Para evolucionar un estado estabilizador bajo compuertas Clifford basta actualizar las $n$ filas de generadores en la tabla binaria $2n \times (2n+1)$ (*Tableau*, Aaronson & Gottesman, 2004). **Consecuencia:** cualquier circuito Clifford con entradas en la base computacional y mediciones de Pauli es simulable clásicamente en tiempo polinomial $\mathcal{O}(n^2)$ — lo que permite simular millones de disparos de códigos QEC de miles de qubits con **`Stim`**.

---

## 3. Códigos CSS y el Código de Steane $[[7, 1, 3]]$

Un código **Calderbank-Shor-Steane (CSS)** separa los generadores en puramente tipo $X$ y puramente tipo $Z$:
$$H = \begin{pmatrix} H_X & 0 \\ 0 & H_Z \end{pmatrix}, \qquad H_X H_Z^T \equiv 0 \pmod 2$$
Esto equivale a construir el código cuántico a partir de dos códigos lineales clásicos $C_1, C_2$ tales que $C_2^\perp \subseteq C_1$.

El **Código de Steane $[[7, 1, 3]]$** usa la matriz de comprobación de paridad del código clásico de Hamming $[7, 4, 3]$ para ambos bloques ($H_X = H_Z = H_{\text{Hamming}}$):
$$H_{\text{Hamming}} = \begin{pmatrix} 0 & 0 & 0 & 1 & 1 & 1 & 1 \\ 0 & 1 & 1 & 0 & 0 & 1 & 1 \\ 1 & 0 & 1 & 0 & 1 & 0 & 1 \end{pmatrix}$$
Posee $3$ estabilizadores $X$ y $3$ estabilizadores $Z$ ($6$ generadores para $7$ qubits $\implies k = 1$ qubit lógico), distancia $d = 3$ (corrige cualquier error arbitrario de 1 qubit) y **todas sus compuertas Clifford ($\bar{H}, \bar{S}, \overline{\mathrm{CNOT}}$) son transversales** (aplicar la compuerta qubit a qubit implementa la operación lógica sin propagar errores dentro de un mismo bloque).

---

## 4. Códigos de Superficie (*Surface Codes*) y Decodificación MWPM

El código de Steane requiere conectividad no local en un chip 2D si escala mediante concatenación. En cambio, el **Surface Code** (Kitaev, Bravyi, Fowler et al. 2012) es un código topológico definido en una red planar 2D con **interacciones estrictamente a primeros vecinos**:

- **Surface Code Rotado $[[d^2, 1, d]]$:** Usa $d^2$ qubits de datos y $d^2 - 1$ qubits de medida (ancillas), totalizando $2d^2 - 1$ qubits físicos por qubit lógico.
- **Estabilizadores locales de peso 4 (y peso 2 en los bordes):** Plaquitas alternadas de tipo $X^{\otimes 4}$ y $Z^{\otimes 4}$ en un tablero de ajedrez.
- **Operadores lógicos topológicos:** $\bar{Z}_L$ es una cadena de operadores $Z$ que cruza de arriba a abajo; $\bar{X}_L$ es una cadena de operadores $X$ que cruza de izquierda a derecha. Para causar un error lógico indetectable, los errores deben percolar formando una cadena de longitud $\ge d$ a través de todo el chip.

### 4.1 Detección en Espacio-Tiempo y MWPM

En presencia de ruido de circuito (donde las propias mediciones y CNOTs de extracción del síndrome fallan), repetimos los ciclos de síndrome $d$ rondas. En lugar de mirar un síndrome aislado, definimos **Detectores**: la paridad XOR entre el resultado de un estabilizador en la ronda $t$ y la ronda $t-1$. Un error en un qubit de datos dispara un par de detectores en el mismo instante (arista espacial); un error de medición dispara un par de detectores entre $t-1$ y $t$ (arista temporal).

El decodificador **Minimum-Weight Perfect Matching (MWPM)** (`PyMatching`) construye un grafo ponderado de detectores donde el peso de cada arista es $-\ln(p_e / (1-p_e))$ y encuentra el emparejamiento de peso mínimo que conecta los eventos de detección en pares (o al borde del chip), infiriendo la clase de homología más probable del error.

---

## 5. Tolerancia a Fallos (FTQC): Umbrales, Eastin-Knill y la Frontera Actual

### 5.1 Teorema del Umbral (Threshold Theorem)

Si la tasa de error físico por compuerta $p$ es menor que un **umbral crítico** $p_{\text{th}}$ ($p < p_{\text{th}}$), y la arquitectura es tolerante a fallos (ningún fallo físico único puede multiplicarse en más de un error por bloque de código), entonces la tasa de error lógico $p_L$ decrece **exponencialmente** con la distancia $d$:
$$p_L \propto \left(\frac{p}{p_{\text{th}}}\right)^{(d+1)/2}$$
Para el Surface Code bajo ruido estándar de circuito, $p_{\text{th}} \approx 0.6\% - 1.0\%$. En términos de física estadística, este umbral corresponde exactamente a la transición de fase orden-desorden de un **modelo de vidrio de espín de Ising aleatorio 3D ($\pm J$ Random-Bond Ising Model)** a lo largo de la línea de Nishimori (Dennis et al., *J. Math. Phys.* 2002).

### 5.2 Teorema de Eastin-Knill, Lattice Surgery y Estados Mágicos

- **Teorema de Eastin-Knill (2009):** Ningún código QEC puede implementar un conjunto **universal** de compuertas de forma transversal. Por ejemplo, el Surface Code tiene $\overline{\mathrm{CNOT}}$ y $\bar{H}$ transversales (o por cirugía), pero **no** $T$ transversal.
- **Lattice Surgery:** En lugar de mover qubits lógicos, las operaciones entrelazantes como $\overline{\mathrm{CNOT}}$ se implementan fusionando y dividiendo los bordes de parches adyacentes del Surface Code mediante mediciones de frontera $Z_L \otimes Z_L$ o $X_L \otimes X_L$.
- **Destilación de Estados Mágicos (Magic State Distillation):** Para implementar la compuerta no-Clifford $T$, preparamos múltiples copias ruidosas del estado mágico $|A\rangle = T|+\rangle = \frac{1}{\sqrt{2}}(|0\rangle + e^{i\pi/4}|1\rangle)$ y usamos protocolos Clifford (como el código $[[15, 1, 3]]$ de Bravyi-Kitaev) para destilar estados de fidelidad arbitrariamente alta, inyectándolos por teleportación de compuerta. En arquitecturas FTQC de primera generación, las "fábricas de estados mágicos" consumen una fracción enorme de los qubits físicos totales (aunque avances recientes de *Magic State Cultivation*, Gidney et al. 2024, están reduciendo drásticamente este costo).

### 5.3 La Frontera Actual: Códigos qLDPC

El Surface Code tiene tasa de codificación asintótica cero ($k/n = 1/d^2 \to 0$). Los códigos **Quantum Low-Density Parity Check (qLDPC)** —especialmente los códigos *Bivariate Bicycle* (Bravyi et al., *Nature* 2024) y los códigos hipergráficos/tanner cuánticos asintóticamente buenos (Panteleev & Kalachev 2022)— logran **tasa constante** ($k = \Theta(n)$) y distancia creciente ($d = \Theta(\sqrt{n})$ o $\Theta(n)$) con estabilizadores de peso acotado, reduciendo la sobrecarga de qubits físicos en un factor de $10\times$ a cambio de requerir conectividad de medio alcance (ideal para átomos neutros reconfigurables o acopladores de largo alcance en superconductores).

---

## 6. Explicación de los Códigos del Módulo

1. [`estabilizadores_steane_codigo.py`](../src/mod07_qec_ftqc/estabilizadores_steane_codigo.py): Construye explícitamente el código de Steane $[[7, 1, 3]]$ sobre $\mathbb{F}_2$, verifica la condición simpléctica $H_X H_Z^T \equiv 0 \pmod 2$, genera la tabla de síndromes completa para los 21 errores de Pauli de peso 1 verificando unicidad, demuestra la corrección exacta de errores aleatorios de peso 1 y exhibe explícitamente la falla lógica ante un error de peso 2 (límite de $d=3$).
2. [`surface_code_umbral_stim.py`](../src/mod07_qec_ftqc/surface_code_umbral_stim.py): Usa `Stim` y `PyMatching` para simular circuitos completos de memoria $Z$ en Surface Code rotado ($d \in \{3, 5, 7\}$, $r = d$ rondas, ruido a nivel de circuito en resets, compuertas Clifford, inactividad y mediciones). Muestrea 20,000 trayectorias por punto, decodifica con MWPM, verifica la inversión de jerarquía por debajo y por encima del umbral ($p_L(d=7) < p_L(d=3)$ para $p < p_{\text{th}}$), estima numéricamente $p_{\text{th}}$ y guarda la gráfica clásica de cruce de umbral en `outputs/mod07_surface_code_threshold.png`.

---

## 7. Ejercicios de Nivel Investigador

1. **Decodificador BP+OSD para qLDPC:** Investiga la estructura de un código *Bivariate Bicycle* $[[72, 12, 6]]$ y comprende por qué MWPM no aplica directamente (los errores pueden disparar $>2$ detectores, formando hipergrafos) requiriendo Belief Propagation + Ordered Statistics Decoding (BP+OSD).
2. **Transversalidad de Clifford en Steane:** Verifica simbólicamente en `estabilizadores_steane_codigo.py` que aplicar $H^{\otimes 7}$ intercambia el subespacio de estabilizadores $X$ y $Z$ dejando $\mathcal{S}$ invariante, y transforma $\bar{X} = X^{\otimes 7} \leftrightarrow \bar{Z} = Z^{\otimes 7}$.
3. **Sesgo de ruido (Biased Noise & XZZX Surface Code):** Modifica `surface_code_umbral_stim.py` usando `"surface_code:rotated_memory_x"` vs. ruido altamente sesgado hacia Pauli $Z$ (típico en qubits *cat* o Kerr-cat), e investiga cómo el código XZZX (Bonilla Ataides et al., *Nat. Commun.* 2021) eleva el umbral por encima del $1\% - 2\%$.

---

## Referencias Esenciales

- D. Gottesman, *Stabilizer Codes and Quantum Error Correction*, Tesis Doctoral Caltech (1997, arXiv:quant-ph/9705052).
- A. G. Fowler, M. Mariantoni, J. M. Martinis & A. N. Cleland, *Surface codes: Towards practical large-scale quantum computation*, Phys. Rev. A **86**, 032324 (2012).
- E. Dennis, A. Kitaev, A. Landahl & J. Preskill, *Topological quantum memory*, J. Math. Phys. **43**, 4452 (2002).
- C. Gidney, *Stim: a fast stabilizer circuit simulator*, Quantum **5**, 497 (2021).
- S. Bravyi et al., *High-threshold and low-overhead fault-tolerant quantum memory*, Nature **627**, 778–782 (2024).
