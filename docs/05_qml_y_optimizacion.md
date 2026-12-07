# Módulo 05: Quantum Machine Learning (QML) y Optimización Combinatoria

**Códigos asociados:**
- [`src/mod05_qml_optimizacion/qaoa_maxcut_pennylane.py`](../src/mod05_qml_optimizacion/qaoa_maxcut_pennylane.py)
- [`src/mod05_qml_optimizacion/qml_kernel_y_barren_plateaus.py`](../src/mod05_qml_optimizacion/qml_kernel_y_barren_plateaus.py)

---

## 1. Circuitos Cuánticos Parametrizados (PQC) y Diferenciación Exacta

Un PQC define un estado dependiente de parámetros clásicos $U(\vec{\theta})|0\rangle$ y una función de costo:
$$f(\vec{\theta}) = \langle 0 | U^\dagger(\vec{\theta})\, O\, U(\vec{\theta}) | 0 \rangle$$

### 1.1 Derivación exacta de la Parameter-Shift Rule

Consideremos una compuerta parametrizada por un generador $G$ con dos únicos autovalores $\pm r$ (para rotaciones de Pauli $G = P/2$, $r = 1/2$):
$$U_j(\theta) = e^{-i \theta G} = \cos(r\theta) I - i\frac{\sin(r\theta)}{r} G$$
Si absorbemos el circuito previo en $|\psi\rangle$ y el posterior junto con $O$ en $\tilde{O}$, el valor esperado respecto a $\theta$ es una función trigonométrica de frecuencia $2r$:
$$g(\theta) = \langle\psi| U_j^\dagger(\theta)\,\tilde{O}\, U_j(\theta) |\psi\rangle = A + B\cos(2r\theta) + C\sin(2r\theta)$$
Derivando analíticamente respecto a $\theta$ y usando identidades trigonométricas para un desplazamiento $s$ cualquiera, vemos inmediatamente que para $r = 1/2$ y $s = \pi/2$:
$$\frac{\partial g(\theta)}{\partial \theta} = -B\sin\theta + C\cos\theta = \frac{g(\theta + \pi/2) - g(\theta - \pi/2)}{2}$$
**Relevancia experimental:** A diferencia de diferencias finitas $\frac{g(\theta+\epsilon)-g(\theta)}{\epsilon}$ que amplifican el ruido estadístico (*shot noise*) por $1/\epsilon$, la *Parameter-Shift Rule* es **exacta** incluso en hardware ruidoso usando evaluaciones macroscópicas a $\pm \pi/2$.

---

## 2. Optimización Combinatoria: QAOA y Conexión Adiabática

### 2.1 Mapeo QUBO / Max-Cut a Hamiltonianos de Ising

Dado un grafo $G = (V, E)$, el problema **Max-Cut** busca particionar $V$ en dos conjuntos $S, \bar{S}$ maximizando el número de aristas que cruzan el corte. Asignando variables de espín clásico $z_i \in \{+1, -1\}$, la función objetivo es:
$$C(z) = \sum_{(i,j)\in E} \frac{1 - z_i z_j}{2}$$
Promoviendo $z_i \mapsto Z_i$ obtenemos directamente un **Hamiltoniano de Ising antiferromagnético** sin campo transverso:
$$H_C = \sum_{(i,j)\in E} \frac{I - Z_i Z_j}{2}$$

### 2.2 Quantum Approximate Optimization Algorithm (QAOA)

Introducido por Farhi, Goldstone & Gutmann (2014), QAOA puede entenderse como una **trotterización parametrizada de la evolución cuántica adiabática** desde el estado fundamental $|+\rangle^{\otimes n}$ del mezclador $H_M = \sum_i X_i$ hacia $H_C$:
$$|\vec{\gamma}, \vec{\beta}\rangle = \prod_{l=1}^{p} \left(e^{-i\beta_l H_M} e^{-i\gamma_l H_C}\right) |+\rangle^{\otimes n}$$
Para $p \to \infty$, QAOA recupera el teorema adiabático y converge al óptimo exacto. En profundidad baja ($p = 1, 2, 3$), el valor esperado $\langle H_C \rangle$ aumenta monótonamente con $p$, aunque demostrar ventajas cuánticas asintóticas frente a heurísticas clásicas (como Goemans-Williamson o *Simulated Annealing*) sigue siendo un problema abierto activo.

---

## 3. Modelos de Aprendizaje: Quantum Feature Maps y Kernels

### 3.1 Mapeo al Espacio de Hilbert y Teorema del Representante

Un mapa de características cuántico (*Quantum Feature Map*) codifica un dato clásico $x \in \mathbb{R}^d$ en un estado cuántico $|\phi(x)\rangle = U_\phi(x)|0\rangle^{\otimes n}$. Un clasificador lineal en ese espacio de Hilbert de dimensión exponencial $w \cdot \rho(x)$ (donde $\rho(x) = |\phi(x)\rangle\langle\phi(x)|$) define un **Quantum Kernel**:
$$K(x, x') = \mathrm{Tr}(\rho(x)\rho(x')) = |\langle \phi(x) | \phi(x') \rangle|^2 = |\langle 0 | U_\phi^\dagger(x') U_\phi(x) | 0 \rangle|^2$$
Por el **Teorema del Representante**, la optimización de un SVM o Kernel Ridge sobre los datos de entrenamiento depende **exclusivamente** de la matriz de Gram $K_{ij} = K(x_i, x_j)$ y garantiza una función de pérdida **convexa** (sin mínimos locales espurios ni *barren plateaus* durante el entrenamiento clásico, aunque sí puede sufrir concentración exponencial del kernel si el feature map es demasiado expresivo).

### 3.2 Data Re-uploading

Pérez-Salinas et al. (2020) demostraron que alternar bloques de codificación de datos $S(x)$ y capas entrenables $W(\vec{\theta})$ permite incluso a un solo qubit actuar como aproximador universal de funciones mediante series de Fourier trigonométricas $\sum_\omega c_\omega(\vec{\theta}) e^{i\omega x}$.

---

## 4. Análisis Crítico: Barren Plateaus y "Dequantization"

Un físico profesional debe abordar el QML con escepticismo científico riguroso. Los dos resultados teóricos que dominan el campo actualmente son:

### 4.1 Teorema de Barren Plateaus (McClean et al., 2018; Cerezo et al., 2021)

Si un PQC es suficientemente profundo/expresivo como para formar aproximadamente un **2-diseño unitario** respecto a la medida de Haar en $SU(2^n)$ (e.g., ansätze *hardware-efficient* genéricos con profundidad $L = \mathcal{O}(\mathrm{poly}(n))$), entonces el gradiente tiene media cero y varianza **exponencialmente pequeña** en el número de qubits $n$:
$$\mathbb{E}_{\vec{\theta}}\!\left[\partial_{\theta_k} C(\vec{\theta})\right] = 0, \qquad \mathrm{Var}_{\vec{\theta}}\!\left[\partial_{\theta_k} C(\vec{\theta})\right] \in \mathcal{O}\!\left(2^{-b n}\right)$$
Además, **Cerezo et al. (2021)** probaron que incluso circuitos superficiales ($L = \mathcal{O}(1)$) sufren *barren plateaus* si la función de costo es **global** (como $O = I - |0\rangle\langle 0|^{\otimes n}$ o $Z^{\otimes n}$), mientras que costos **locales** ($O = \sum_i Z_i$) en circuitos superficiales evitan el colapso exponencial ($\mathrm{Var} \in \Omega(1/\mathrm{poly}(n))$).

Consecuencia fatal: estimar un gradiente exponencialmente pequeño con *shot noise* requiere $2^{\mathcal{O}(n)}$ mediciones, destruyendo cualquier ventaja cuántica. Incluso métodos sin gradientes (Nelder-Mead, COBYLA) sufren la misma concentración exponencial del paisaje (*cost concentration*).

### 4.2 Simulación Clásica y "Dequantization"

Cuando un circuito variacional tiene baja entrelazabilidad o una estructura de álgebra de Lie dinámica de dimensión polinomial (*g-sim*, Fontana et al. / Cerezo et al. 2023), a menudo **carece de barren plateaus precisamente porque es simulable clásicamente** en redes tensoriales o en la representación adjunta del álgebra de Lie. Por ello, los diseños prometedores buscan simetrías específicas del problema (QML geométrico / equivariante) o protocolos con ventaja criptográfica demostrada (como el problema de Liu, Arunachalam & Temme, *Nature Physics* 2021 basado en logaritmo discreto).

---

## 5. Explicación de los Códigos del Módulo

1. [`qaoa_maxcut_pennylane.py`](../src/mod05_qml_optimizacion/qaoa_maxcut_pennylane.py): Define un grafo no trivial de 6 vértices y 8 aristas, calcula por fuerza bruta los $2^6 = 64$ cortes para obtener $C_{\max}$ exacto, implementa QAOA en `PennyLane` (`default.qubit`) para profundidades $p = 1, 2, 3$ y optimiza $(\vec{\gamma}, \vec{\beta})$, verificando el aumento del ratio de aproximación $\alpha = \langle C \rangle / C_{\max}$ con $p$ y la probabilidad de muestrear cortes óptimos.
2. [`qml_kernel_y_barren_plateaus.py`](../src/mod05_qml_optimizacion/qml_kernel_y_barren_plateaus.py):
   - Verifica numéricamente la *Parameter-Shift Rule* frente a diferencias finitas centrales (con error $< 10^{-7}$).
   - Entrena un clasificador **Quantum Kernel Ridge** usando un ZZ-Feature Map de 2 qubits sobre un problema no linealmente separable (círculos concéntricos), logrando exactitud $> 90\%$ en test.
   - Mide empíricamente $\mathrm{Var}[\partial_{\theta_0} C]$ para $n \in \{2, 4, 6, 8\}$ qubits contrastando el régimen de **Barren Plateau exponencial** (observable global $Z^{\otimes n}$, circuito profundo) frente al régimen entrenable (observable local $Z_0$, circuito superficial), guardando la gráfica en `outputs/mod05_barren_plateaus.png`.

---

## 6. Ejercicios de Nivel Investigador

1. **Concentración de Quantum Kernels:** Extiende el ZZ-Feature Map de `qml_kernel_y_barren_plateaus.py` a $n = 2, 4, 6, 8, 10$ qubits y calcula la varianza fuera de la diagonal $\mathrm{Var}_{x \neq x'}[K(x, x')]$. Verifica que también sufre concentración exponencial cuando el feature map es altamente entrelazado, y prueba *projected quantum kernels* (Huang et al., *Nat. Commun.* 2021) como remedio.
2. **QAOA con Mezcladores XY (Hard Constraints):** Modifica `qaoa_maxcut_pennylane.py` para resolver un problema con restricción de peso de Hamming fijo (e.g. *Max-k-Cut* o selección de portafolio con $\sum Z_i = \text{const}$) reemplazando $H_M = \sum X_i$ por el mezclador XY $\sum (X_i X_j + Y_i Y_j)$ que preserva el subespacio válido.
3. **Espectro de Fourier de PQC:** Implementa un circuito de *data re-uploading* de 1 qubit con $L = 1, 2, 4$ capas y calcula la Transformada Discreta de Fourier de la función aprendida $f(x)$, verificando la regla de Schuld et al. (*PRA* 2021): el grado máximo de frecuencia accesible crece linealmente con el número de codificaciones de $x$.

---

## Referencias Esenciales

- E. Farhi, J. Goldstone & S. Gutmann, *A Quantum Approximate Optimization Algorithm*, arXiv:1411.4028 (2014).
- M. Schuld & F. Petruccione, *Machine Learning with Quantum Computers* (Springer, 2021).
- J. R. McClean et al., *Barren plateaus in quantum neural network training landscapes*, Nat. Commun. **9**, 4812 (2018).
- M. Cerezo et al., *Cost function dependent barren plateaus in shallow parametrized quantum circuits*, Nat. Commun. **12**, 1791 (2021).
- M. Larocca et al., *A Review of Barren Plateaus in Variational Quantum Computing*, Nat. Rev. Phys. (2025) / arXiv:2405.00781.
