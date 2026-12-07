# Módulo 06: Hardware Cuántico, Control de Pulsos, Sistemas Abiertos y Mitigación de Errores

**Códigos asociados:**
- [`src/mod06_hardware_ruido/lindblad_y_pulsos_drag.py`](../src/mod06_hardware_ruido/lindblad_y_pulsos_drag.py)
- [`src/mod06_hardware_ruido/transpilacion_ruido_y_zne_qiskit.py`](../src/mod06_hardware_ruido/transpilacion_ruido_y_zne_qiskit.py)

---

## 1. Panorama Físico de las Plataformas de Hardware

Un qubit lógico es un concepto abstracto; un qubit físico es un subsistema de dos niveles aislado dentro de un sistema cuántico de muchos niveles o modos. Ninguna plataforma domina hoy todos los ejes simultáneamente:

| Plataforma | Codificación $\lvert 0\rangle, \lvert 1\rangle$ | Tiempo 2Q-gate | Fidelidad 2Q típica | Conectividad | Reto físico principal |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Superconductores (Transmon)** | Niveles anarmónicos de unión Josephson (cQED) | $20 - 200\text{ ns}$ | $99.0\% - 99.8\%$ | Plana local (heavy-hex / grid) | Fugas a $\lvert 2\rangle$, TLS, diafonía, criogenia |
| **Iones Atrapados ($^{171}\text{Yb}^+, ^{40}\text{Ca}^+$)** | Estados hiperfinos / ópticos + modos fonónicos | $10 - 200\,\mu\text{s}$ | $99.5\% - 99.9\%$ | All-to-all (por cadena) o QCCD | Velocidad de compuertas, calentamiento de modos |
| **Átomos Neutros (Rydberg)** | Niveles hiperfinos + excitación Rydberg en pinzas ópticas | $0.2 - 1\,\mu\text{s}$ | $99.3\% - 99.5\%$ | Reconfigurable dinámicamente | Pérdida de átomos, tasas de reloj, láseres |
| **Espines en Silicio (Dots)** | Espín electrónico / nuclear en puntos cuánticos | $10 - 100\text{ ns}$ | $99.0\% - 99.6\%$ | Local 1D/2D muy densa | Variabilidad nanométrica (*valley splitting*), carga $1/f$ |
| **Fotónica (MBQC / GKP)** | Modos dual-rail o estados GKP en cavidades ópticas | $\sim\text{ns}$ (reloj) | Medición probabilística | Reconfigurable por fibra | Pérdidas fotónicas y fuentes deterministas |

---

## 2. Ecuación Maestra de Lindblad (GKSL)

Cuando un sistema $S$ interactúa débilmente con un baño térmico Markoviano sin memoria (aproximaciones de Born-Markov y secular/RWA), la evolución temporal continua de su matriz de densidad $\rho(t)$ viene dada por la ecuación de **Gorini-Kossakowski-Sudarshan-Lindblad (GKSL)**:
$$\frac{d\rho}{dt} = \mathcal{L}(\rho) = -i[H(t), \rho] + \sum_{k} \gamma_k \left( L_k \rho L_k^\dagger - \frac{1}{2}\{L_k^\dagger L_k, \rho\} \right)$$
donde $H(t)$ es el Hamiltoniano de control (y deriva) y $L_k$ son los operadores de salto (*jump operators*) con tasas $\gamma_k \ge 0$:
- **Relajación energética ($T_1$):** $L_1 = a$ (operador de bajada) con tasa $\gamma_1 = 1/T_1$.
- **Dephasing puro ($T_\phi$):** $L_\phi = a^\dagger a$ (o $\sigma_z / \sqrt{2}$ para un qubit) con tasa $\gamma_\phi$.

### 2.1 Representación en Espacio de Liouville (Superoperadores)

Para integración numérica o análisis espectral de $\mathcal{L}$, es habitual vectorizar $\rho \mapsto |\rho\rangle\!\rangle \in \mathbb{C}^{d^2}$ (orden por filas o columnas) usando la identidad $\mathrm{vec}(ABC) = (C^T \otimes A)\mathrm{vec}(B)$ (en orden por columnas):
$$\hat{\mathcal{L}} = -i(I \otimes H - H^T \otimes I) + \sum_k \gamma_k \left( L_k^* \otimes L_k - \frac{1}{2} I \otimes L_k^\dagger L_k - \frac{1}{2}(L_k^\dagger L_k)^T \otimes I \right)$$
Así, para un generador independiente del tiempo, $\rho(t) = \mathrm{unvec}(e^{\hat{\mathcal{L}}t}|\rho(0)\rangle\!\rangle)$ es un canal CPTP exacto para todo $t \ge 0$.

---

## 3. Física de Control de Pulsos en Transmons (cQED)

Un qubit **Transmon** es un oscilador anarmónico de Cooper-pair box en el régimen $E_J / E_C \gg 1$ (insensible a ruido de carga), descrito como un oscilador de Duffing truncado a $d=3$ o $4$ niveles ($|0\rangle, |1\rangle, |2\rangle, \dots$):
$$H_0 = \omega_{01} a^\dagger a + \frac{\alpha}{2} a^\dagger a^\dagger a a$$
donde $\omega_{01}/2\pi \approx 5\text{ GHz}$ y la anarmonicidad es **negativa y pequeña**: $\alpha / 2\pi \approx -200\text{ a }-300\text{ MHz}$.

### 3.1 Marco rotante, RWA y el problema de fuga (*leakage*)

Al aplicar un pulso de microondas resonante a $\omega_d = \omega_{01}$ con envolventes en fase $\Omega_I(t)$ y cuadratura $\Omega_Q(t)$, y transformar al marco rotante bajo la Aproximación de Onda Rotante (RWA):
$$H_{\text{rot}}(t) = \frac{\alpha}{2} a^\dagger a^\dagger a a + \frac{\Omega_I(t)}{2}(a + a^\dagger) + \frac{\Omega_Q(t)}{2} i(a^\dagger - a)$$
Como $|\alpha|$ es finito (~250 MHz), un pulso corto ($t_g \approx 15\text{--}20\text{ ns}$) tiene un espectro de Fourier amplio que excita la transición $|1\rangle \leftrightarrow |2\rangle$ desplazada en frecuencia por $\alpha$. Esto produce dos errores graves:
1. **Fuga fuera del subespacio computacional:** población atrapada en $|2\rangle$ (que no puede corregirse con errores estándar de Pauli en qubit).
2. **Error de fase AC-Stark:** acoplamiento virtual con $|2\rangle$ desplaza la frecuencia de $|1\rangle$.

### 3.2 Pulsos DRAG (Derivative Removal by Adiabatic Gate)

Motzoi, Gambetta, Merkel & Wilhelm (*PRL* 2009) diseñaron la técnica estándar en toda la industria superconductora: añadir una componente en cuadratura proporcional a la derivada temporal de la envolvente principal:
$$\Omega_Q(t) = -\frac{\beta}{\alpha} \frac{d\Omega_I(t)}{dt}$$
En primera orden de la transformación de Schrieffer-Wolff dependiente del tiempo, este término introduce una interferencia destructiva espectral justo a la frecuencia de transición $\omega_{12} = \omega_{01} + \alpha$, suprimiendo la fuga $P(|2\rangle)$ en uno o dos órdenes de magnitud.

### 3.3 Caracterización experimental: Rabi, Ramsey ($T_2^*$) y Eco de Hahn ($T_2$)

- **Oscilaciones de Rabi:** Barrido de amplitud/duración de pulso resonante para calibrar pulsos $\pi$ ($X$) y $\pi/2$.
- **Interferometría de Ramsey:** Secuencia $\frac{\pi}{2} - \tau_{\text{espera}} - \frac{\pi}{2}$ con un *detuning* $\Delta$: mide $P(|1\rangle) \propto e^{-\tau/T_2^*} \cos(\Delta\tau)$, extrayendo simultáneamente errores de frecuencia y el tiempo de coherencia $T_2^*$ (sensible a ruido lento quasi-estático).
- **Eco de Hahn:** Insertar un pulso $\pi$ en $\tau/2$ invierte el sentido de acumulación de fase del ruido estático, cancelando fluctuaciones lentas y recuperando el tiempo intrínseco $T_2 \ge T_2^*$.

---

## 4. Compilación (Transpilación) y Mitigación de Errores (QEM)

### 4.1 Transpilación a Hardware Real

Un circuito lógico abstracto debe compilarse a:
1. **Conjunto de compuertas nativas** del chip (e.g. $\{R_Z, \sqrt{X}, X, \mathrm{ECR}\}$ o $\{R_Z, \sqrt{X}, \mathrm{CX}\}$).
2. **Grafo de acoplamiento (*Coupling Map*):** Insertar redes de `SWAP` (cada `SWAP` = 3 `CX`!) para interactuar qubits no adyacentes mediante algoritmos heurísticos (SABRE).
3. **Optimización algebraica y de pulso:** Cancelación de `CX` adyacentes, fusión de rotaciones de 1 qubit (descomposición $ZYZ$ / KAK de 2 qubits). Reducir el conteo de compuertas de 2 qubits es crítico porque su error ($\sim 10^{-2}$) domina frente al de 1 qubit ($\sim 10^{-3}$).

### 4.2 Técnicas principales de Mitigación de Errores (Era NISQ)

A diferencia de la **Corrección de Errores (QEC)** que corrige disparo a disparo en tiempo real, la **Mitigación de Errores (QEM)** reduce el sesgo en el *valor esperado* $\langle O \rangle$ a costa de un aumento exponencial en el número de shots (varianza):

1. **Mitigación de Errores de Lectura (REM):** Calibrar la matriz de confusión clásica $M_{y|x} = \Pr(\text{medir } y \mid \text{estado } x)$ e invertirla $p_{\text{ideal}} \approx M^{-1} p_{\text{ruidoso}}$ (o vía *M3* localmente en subespacios).
2. **Zero-Noise Extrapolation (ZNE):** Evaluar $\langle O \rangle(\lambda)$ a niveles de ruido escalados artificialmente $\lambda = 1, 3, 5, \dots$ mediante **unitary folding** ($U \mapsto U (U^\dagger U)^k$ o plegado local de compuertas 2Q), y extrapolar al límite sin ruido $\lambda \to 0$ (extrapolación lineal, exponencial o polinomial de Richardson).
3. **Probabilistic Error Cancellation (PEC):** Descomponer la inversa del mapa de ruido $\mathcal{E}^{-1} = \sum_i \eta_i \mathcal{C}_i$ como combinación cuasi-probabilística ($\sum |\eta_i| = \gamma \ge 1$) de operaciones ideales implementables, muestrear circuitos aleatorios con signo y reescalar por el factor de muestreo $\gamma^{2D}$, que crece exponencialmente con la profundidad $D$ (cota fundamental de información de Takagi et al. / Tsubouchi et al.).

---

## 5. Explicación de los Códigos del Módulo

1. [`lindblad_y_pulsos_drag.py`](../src/mod06_hardware_ruido/lindblad_y_pulsos_drag.py): Implementa un integrador de la ecuación maestra de Lindblad (`scipy.integrate.solve_ivp`) para un qutrit Transmon realista ($\alpha/2\pi = -250\text{ MHz}$, $t_g = 20\text{ ns}$, $T_1 = 50\,\mu\text{s}$, $T_\phi = 70\,\mu\text{s}$). Compara una compuerta $X$ con pulso Gaussiano puro frente a **DRAG**, verificando una supresión drástica de la fuga $P(|2\rangle)$ y mayor fidelidad en $|1\rangle$. Además, simula experimentos de decaimiento $T_1$ y franjas de Ramsey $T_2^*$, generando `outputs/mod06_transmon_drag_y_ramsey.png`.
2. [`transpilacion_ruido_y_zne_qiskit.py`](../src/mod06_hardware_ruido/transpilacion_ruido_y_zne_qiskit.py): Construye un modelo de ruido realista en `Qiskit Aer` (errores depolarizantes de 1Q y 2Q + relajación térmica $T_1/T_2$ + error de lectura del 2%), compara la transpilación sobre una topología lineal de 5 qubits (`optimization_level=0` vs. `3`), aplica mitigación de matriz de lectura y **ZNE con folding global ($\lambda \in \{1, 3, 5\}$) y extrapolación de Richardson**, demostrando la reducción cuantitativa del error frente al valor ideal y guardando `outputs/mod06_zne_mitigacion.png`.

---

## 6. Ejercicios de Nivel Investigador

1. **Barrido de parámetro DRAG y pulso Coseno-Plano:** En `lindblad_y_pulsos_drag.py`, realiza un barrido del parámetro $\beta \in [0, 1.2]$ evaluando la fidelidad promedio de compuerta (no solo sobre $|0\rangle$, sino sobre los 6 estados cardinales $\{|0\rangle, |1\rangle, |+\rangle, |-\rangle, |+i\rangle, |-i\rangle\}$) para encontrar el $\beta^*$ óptimo que minimiza simultáneamente fuga y error de fase AC-Stark.
2. **Eco de Hahn vs. Ramsey con ruido $1/f$:** Añade un término de *detuning* estocástico cuasi-estático $\delta\omega$ muestreado de una distribución Gaussiana a cada trayectoria del simulador de transmon. Muestra que promediar 100 trayectorias da un decaimiento Gaussiano $e^{-(t/T_2^*)^2}$ en Ramsey, pero el Eco de Hahn recupera la coherencia exponencial.
3. **PEC vs. ZNE:** Implementa Probabilistic Error Cancellation (PEC) de 1 qubit para invertir un canal depolarizante conocido $\mathcal{D}_p$ en `NumPy` y verifica cómo la varianza del estimador escala como $\gamma^2 = \left(\frac{1 + p/2}{1 - p}\right)^2$ por cada capa ruidosa.

---

## Referencias Esenciales

- P. Krantz et al., *A quantum engineer's guide to superconducting qubits*, Appl. Phys. Rev. **6**, 021318 (2019).
- F. Motzoi, J. M. Gambetta, P. Rebentrost & F. K. Wilhelm, *Simple Pulses for Elimination of Leakage in Weakly Nonlinear Qubits*, PRL **103**, 110501 (2009).
- Z. Cai et al., *Quantum error mitigation*, Rev. Mod. Phys. **95**, 045005 (2023).
- H.-P. Breuer & F. Petruccione, *The Theory of Open Quantum Systems* (Oxford University Press, 2002).
