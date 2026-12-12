# Informe Laboratorio 4. Cálculo Numérico: Sistema frontal de junio 2023 en el Maule

| Campo | Información |
| :--- | :--- |
| **Nombre** | Ernesto Ponce |
| **Sección** | 2 |
| **Repositorio** | `computacionnumerica_lab4_ernestoponce` |
| **Tema** | Tema 4 (Interpolación) y Tema 5 (Diferenciación e Integración Numérica) |

---

## Pregunta 1. Recuperar el dato perdido (Interpolación de Newton)

El sensor de Talca no registró la lluvia acumulada a las 00:00 del 24 de junio ($t = 48\text{ h}$). Se reconstruye el valor faltante mediante un polinomio interpolante de Newton de grado 4 usando los 5 nodos $S = \{39, 42, 45, 51, 54\}\text{ h}$ de la Tabla 1.

### 1.1 Tabla de diferencias divididas hasta orden 4

**Fórmula utilizada:**  
Como falta $t = 48\text{ h}$, los nodos $S = \{39, 42, 45, 51, 54\}\text{ h}$ **no son equiespaciados** (los saltos son $3\text{ h}, 3\text{ h}, 6\text{ h}$ y $3\text{ h}$), por lo que corresponde usar diferencias divididas de Newton:

$$f[x_i] = P(x_i), \qquad f[x_i, \dots, x_{i+k}] = \frac{f[x_{i+1}, \dots, x_{i+k}] - f[x_i, \dots, x_{i+k-1}]}{x_{i+k} - x_i}$$

**Reemplazo de valores paso a paso:**
- **Orden 1** $[\text{mm/h}]$:
  - $f[39, 42] = \frac{77,1000 - 74,4000}{42 - 39} = \frac{2,7000}{3} = 0,9000\text{ mm/h}$
  - $f[42, 45] = \frac{78,4000 - 77,1000}{45 - 42} = \frac{1,3000}{3} = 0,4333\text{ mm/h}$ (exacto: $13/30$)
  - $f[45, 51] = \frac{90,6000 - 78,4000}{51 - 45} = \frac{12,2000}{6} = 2,0333\text{ mm/h}$ (exacto: $61/30$)
  - $f[51, 54] = \frac{96,8000 - 90,6000}{54 - 51} = \frac{6,2000}{3} = 2,0667\text{ mm/h}$ (exacto: $31/15$)
- **Orden 2** $[\text{mm/h}^2]$:
  - $f[39, 42, 45] = \frac{0,433333 - 0,900000}{45 - 39} = \frac{-0,466667}{6} = -0,0778\text{ mm/h}^2$ (exacto: $-7/90$)
  - $f[42, 45, 51] = \frac{2,033333 - 0,433333}{51 - 42} = \frac{1,600000}{9} = 0,1778\text{ mm/h}^2$ (exacto: $8/45$)
  - $f[45, 51, 54] = \frac{2,066667 - 2,033333}{54 - 45} = \frac{0,033333}{9} = 0,0037\text{ mm/h}^2$ (exacto: $1/270$)
- **Orden 3** $[\text{mm/h}^3]$:
  - $f[39, 42, 45, 51] = \frac{0,177778 - (-0,077778)}{51 - 39} = \frac{0,255556}{12} = 0,0213\text{ mm/h}^3$ (exacto: $23/1080$)
  - $f[42, 45, 51, 54] = \frac{0,003704 - 0,177778}{54 - 42} = \frac{-0,174074}{12} = -0,0145\text{ mm/h}^3$ (exacto: $-47/3240$)
- **Orden 4** $[\text{mm/h}^4]$:
  - $f[39, 42, 45, 51, 54] = \frac{-0,014506 - 0,021296}{54 - 39} = \frac{-0,035802}{15} = -0,0024\text{ mm/h}^4$ (exacto: $-29/12150 \approx -0,002387$)

**Resultado (Tabla de diferencias divididas de orden 4):**

| $i$ | $x_i\text{ [h]}$ | $f[x_i]\text{ [mm]}$ | Orden 1 $[\text{mm/h}]$ | Orden 2 $[\text{mm/h}^2]$ | Orden 3 $[\text{mm/h}^3]$ | Orden 4 $[\text{mm/h}^4]$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 39 | 74,4000 | 0,9000 | -0,0778 | 0,0213 | -0,0024 |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | -0,0145 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | | |
| 3 | 51 | 90,6000 | 2,0667 | | | |
| 4 | 54 | 96,8000 | | | | |

**Interpretación:** Las diferencias de primer orden muestran un aumento brusco en la tasa media de precipitación justo al cruzar el tramo sin dato (de $0,4333\text{ mm/h}$ en $[42, 45]\text{ h}$ a $2,0333\text{ mm/h}$ en $[45, 51]\text{ h}$), reflejando la llegada de un pulso lluvioso más intenso alrededor de la medianoche del 24 de junio.

---

### 1.2 Elección de fórmula de Newton (progresiva o regresiva) y estimación de $P(48)$

**Elección de fórmula:**  
Comparamos la distancia de $t = 48\text{ h}$ a los extremos del conjunto $S$:
- Distancia a $x_0 = 39\text{ h}$: $|48 - 39| = 9,0000\text{ h}$.
- Distancia a $x_4 = 54\text{ h}$: $|48 - 54| = 6,0000\text{ h}$.

Como $6,0000\text{ h} < 9,0000\text{ h}$, el punto $t = 48\text{ h}$ está más cerca de $x_4 = 54\text{ h}$, por lo que corresponde escribir la **fórmula de Newton regresiva** (usando la diagonal inferior de la tabla):

$$N_4(t) = f[x_4] + f[x_3, x_4](t - x_4) + f[x_2, x_3, x_4](t - x_4)(t - x_3) + f[x_1, x_2, x_3, x_4](t - x_4)(t - x_3)(t - x_2) + f[x_0, x_1, x_2, x_3, x_4](t - x_4)(t - x_3)(t - x_2)(t - x_1)$$

Reemplazando los coeficientes de la diagonal inferior de la tabla (mostrados a 4 decimales):

$$N_4(t) = 96,8000 + 2,0667\,(t - 54) + 0,0037\,(t - 54)(t - 51) - 0,0145\,(t - 54)(t - 51)(t - 45) - 0,0024\,(t - 54)(t - 51)(t - 45)(t - 42) \quad [\text{mm}]$$

**Reemplazo de valores en $t = 48\text{ h}$** (conservando precisión completa en los coeficientes intermedios para evitar errores de arrastre):
- Factores nodales:
  - $(48 - 54) = -6\text{ h}$
  - $(48 - 54)(48 - 51) = (-6)(-3) = 18\text{ h}^2$
  - $(48 - 54)(48 - 51)(48 - 45) = (18)(3) = 54\text{ h}^3$
  - $(48 - 54)(48 - 51)(48 - 45)(48 - 42) = (54)(6) = 324\text{ h}^4$
- Evaluación término a término:

$$N_4(48) = 96,8000 + \left(\frac{31}{15}\right)(-6) + \left(\frac{1}{270}\right)(18) + \left(-\frac{47}{3240}\right)(54) + \left(-\frac{29}{12150}\right)(324)$$

$$N_4(48) = 96,8000 - 12,4000 + 0,0667 - 0,7833 - 0,7733 = \mathbf{82,9100\text{ mm}}$$

**Resultado:** $\mathbf{P(48) \approx 82,9100\text{ mm}}$.

**¿Cambiaría el resultado si se usara la fórmula progresiva? Justificación:**  
**No cambia.** Al evaluar la fórmula de Newton progresiva desde $x_0 = 39\text{ h}$ sobre los mismos 5 nodos se obtiene exactamente el mismo valor $N_4(48) = 82,9100\text{ mm}$ (diferencia $0,0000\text{ mm}$). Esto se debe al **Teorema de Unicidad del Polinomio Interpolante**: por 5 nodos distintos pasa un único polinomio de grado $\le 4$, y las formas progresiva y regresiva son simplemente reordenamientos algebraicos equivalentes del mismo polinomio (la elección del extremo más cercano solo importa si se truncara a menor grado o para controlar redondeos intermedios).

**Interpretación:** La interpolación estima que a las 00:00 del 24 de junio se habían acumulado $82,9100\text{ mm}$ en Talca, un valor físicamente coherente entre $P(45) = 78,4000\text{ mm}$ y $P(51) = 90,6000\text{ mm}$.

---

### 1.3 Estimación del error agregando el nodo $t = 57\text{ h}$

**Fórmula utilizada:**  
Incorporamos $x_5 = 57\text{ h}$ con $P(57) = 102,2000\text{ mm}$ para estimar el resto de interpolación de grado 4 mediante el siguiente término de Newton:

$$E_{\text{est}}(t) \approx f[x_0, x_1, x_2, x_3, x_4, x_5]\prod_{i=0}^{4}(t - x_i)$$

**Reemplazo de valores (nueva diagonal en la tabla de diferencias divididas):**
- $f[54, 57] = \frac{102,2000 - 96,8000}{57 - 54} = \frac{5,4000}{3} = 1,8000\text{ mm/h}$
- $f[51, 54, 57] = \frac{1,800000 - 2,066667}{57 - 51} = \frac{-0,266667}{6} = -0,0444\text{ mm/h}^2$ (exacto: $-2/45$)
- $f[45, 51, 54, 57] = \frac{-0,044444 - 0,003704}{57 - 45} = \frac{-0,048148}{12} = -0,0040\text{ mm/h}^3$ (exacto: $-13/3240$)
- $f[42, 45, 51, 54, 57] = \frac{-0,004012 - (-0,014506)}{57 - 42} = \frac{0,010494}{15} = 0,0007\text{ mm/h}^4$ (exacto: $17/24300$)
- $f[39, 42, 45, 51, 54, 57] = \frac{0,00069959 - (-0,00238683)}{57 - 39} = \frac{0,00308642}{18} = \frac{1}{5832} \approx 0,000171\text{ mm/h}^5$ ($0,0002\text{ mm/h}^5$ a 4 decimales)

| $i$ | $x_i\text{ [h]}$ | Orden 0 $[\text{mm}]$ | Orden 1 | Orden 2 | Orden 3 | Orden 4 | Orden 5 $[\text{mm/h}^5]$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0 | 39 | 74,4000 | 0,9000 | -0,0778 | 0,0213 | -0,0024 | 0,0002 *(1/5832)* |
| 1 | 42 | 77,1000 | 0,4333 | 0,1778 | -0,0145 | 0,0007 | |
| 2 | 45 | 78,4000 | 2,0333 | 0,0037 | -0,0040 | | |
| 3 | 51 | 90,6000 | 2,0667 | -0,0444 | | | |
| 4 | 54 | 96,8000 | 1,8000 | | | | |
| 5 | 57 | 102,2000 | | | | | |

- Producto nodal en $t = 48\text{ h}$:

$$\prod_{i=0}^{4}(48 - x_i) = (48 - 39)(48 - 42)(48 - 45)(48 - 51)(48 - 54) = (9)(6)(3)(-3)(-6) = 2916,0000\text{ h}^5$$

- Estimación del error (usando la fracción exacta $1/5832$ antes de redondear):

$$E_{\text{est}}(48) = \left(\frac{1}{5832}\text{ mm/h}^5\right)(2916\text{ h}^5) = \mathbf{+0,5000\text{ mm}}$$

**Resultado:** $\mathbf{E_{\text{est}}(48) = +0,5000\text{ mm}}$.

**Interpretación:** El término de error predice una corrección positiva de $+0,5000\text{ mm}$ (equivalente a un grado 5 que subiría la estimación a $83,4100\text{ mm}$), señalando una incertidumbre esperada cercana a medio milímetro.

---

### 1.4 Error absoluto y relativo con $P_{\text{real}}(48) = 82,4\text{ mm}$, comparación e hipótesis

**Fórmulas utilizadas:**

$$E_{\text{real}} = P_{\text{real}}(48) - N_4(48), \qquad e_{\text{abs}} = |P_{\text{real}}(48) - N_4(48)|, \qquad e_{\text{rel}} = \frac{|P_{\text{real}}(48) - N_4(48)|}{|P_{\text{real}}(48)|}$$

**Reemplazo de valores:**
- Resto real (con signo, misma convención que $R_4(t) = f(t) - N_4(t)$):
  $$E_{\text{real}} = 82,4000\text{ mm} - 82,9100\text{ mm} = \mathbf{-0,5100\text{ mm}}$$
- Error absoluto:
  $$e_{\text{abs}} = |82,4000 - 82,9100| = \mathbf{0,5100\text{ mm}}$$
- Error relativo:
  $$e_{\text{rel}} = \frac{0,5100\text{ mm}}{82,4000\text{ mm}} = \mathbf{0,0062} \quad (\mathbf{0,6189\%})$$

**Comparación en magnitud y signo:**  
- **Magnitud:** El error estimado ($|E_{\text{est}}| = 0,5000\text{ mm}$) y el error real ($e_{\text{abs}} = 0,5100\text{ mm}$) coinciden notablemente en orden de magnitud (difieren en solo $0,0100\text{ mm}$, menos de un $2\%$).
- **Signo:** Tienen **signos opuestos**. La fórmula de error dio un resto estimado positivo ($+0,5000\text{ mm}$, sugiriendo que $N_4(48)$ subestimaba el dato), mientras que el resto real fue negativo ($-0,5100\text{ mm}$), pues $N_4(48) = 82,9100\text{ mm}$ en realidad **sobreestimó** el registro real de $82,4000\text{ mm}$.

**Suavidad de la lluvia acumulada y alcance de la estimación**  
Si $P$ tiene cinco derivadas continuas en el intervalo, el resto de grado 4 puede escribirse como $R_4(t)=\frac{P^{(5)}(\xi)}{5!}\prod_{i=0}^{4}(t-x_i)$ para algún $\xi$ del intervalo. Las lecturas cada tres horas dejan sin resolver cómo varió la lluvia entre ellas, por lo que esa suavidad es una hipótesis del modelo. Al añadir el nodo de $57\text{ h}$, el valor interpolado en $48\text{ h}$ sube $0,5000\text{ mm}$. El dato recuperado muestra que la corrección necesaria era bajar $0,5100\text{ mm}$. El nodo adicional permitió estimar la magnitud del error, pero en este caso predijo el signo opuesto.

![Interpolación de Newton en P1](results/p1_interpolacion_newton.png)

---

## Pregunta 2. ¿Cuándo y cuánto fue el peak de la crecida? (Vandermonde y Lagrange)

Se modela el caudal medio diario del río Maule cerca de Constitución en los 4 nodos $S = \{0, 1, 2, 3\}\text{ días}$ (22 al 25 de junio de 2023), con $Q(0) = 1072,9900$, $Q(1) = 3442,5000$, $Q(2) = 5481,7700$ y $Q(3) = 5210,9500\text{ m}^3/\text{s}$.

### 2.1 Sistema $AX = B$ de $4 \times 4$ con la matriz de Vandermonde

**Fórmula utilizada:**  
Evaluamos $P_3(t) = a_3 t^3 + a_2 t^2 + a_1 t + a_0$ en cada nodo $t_i \in \{0, 1, 2, 3\}$ formando el sistema $AX = B$:

$$\begin{bmatrix} 0^3 & 0^2 & 0 & 1 \\ 1^3 & 1^2 & 1 & 1 \\ 2^3 & 2^2 & 2 & 1 \\ 3^3 & 3^2 & 3 & 1 \end{bmatrix} \begin{bmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{bmatrix} = \begin{bmatrix} 1072,9900 \\ 3442,5000 \\ 5481,7700 \\ 5210,9500 \end{bmatrix} \implies \begin{bmatrix} 0 & 0 & 0 & 1 \\ 1 & 1 & 1 & 1 \\ 8 & 4 & 2 & 1 \\ 27 & 9 & 3 & 1 \end{bmatrix} \begin{bmatrix} a_3 \\ a_2 \\ a_1 \\ a_0 \end{bmatrix} = \begin{bmatrix} 1072,9900 \\ 3442,5000 \\ 5481,7700 \\ 5210,9500 \end{bmatrix}$$

**Desarrollo (Eliminación Gaussiana):**  
De la fila 1 se obtiene de inmediato $a_0 = 1072,9900\text{ m}^3/\text{s}$. Restando $a_0$ a las ecuaciones 2, 3 y 4:
1. $a_3 + a_2 + a_1 = 2369,5100$
2. $8a_3 + 4a_2 + 2a_1 = 4408,7800 \implies 4a_3 + 2a_2 + a_1 = 2204,3900$
3. $27a_3 + 9a_2 + 3a_1 = 4137,9600 \implies 9a_3 + 3a_2 + a_1 = 1379,3200$

Restando (1) de (2) y (2) de (3): $3a_3 + a_2 = -165,1200$ y $5a_3 + a_2 = -825,0700$, de donde $2a_3 = -659,9500 \implies a_3 = -329,9750$, luego $a_2 = -165,1200 - 3(-329,9750) = 824,8050$, y finalmente $a_1 = 2369,5100 - (-329,9750) - 824,8050 = 1874,6800$.

**Resultado:**
- $a_3 = \mathbf{-329,9750\text{ (m}^3/\text{s})/\text{día}^3}$
- $a_2 = \mathbf{824,8050\text{ (m}^3/\text{s})/\text{día}^2}$
- $a_1 = \mathbf{1874,6800\text{ (m}^3/\text{s})/\text{día}}$
- $a_0 = \mathbf{1072,9900\text{ m}^3/\text{s}}$

$$P_3(t) = -329,9750\,t^3 + 824,8050\,t^2 + 1874,6800\,t + 1072,9900 \quad [\text{m}^3/\text{s}]$$

**Interpretación:** El coeficiente cúbico negativo ($a_3 = -329,9750$) y el cuadrático positivo ($a_2 = 824,8050$) reproducen la rápida aceleración inicial de la crecida del 22 al 24 de junio seguida de un cambio de concavidad y descenso posterior.

---

### 2.2 Polinomio en forma de Lagrange y verificación en $t = 2,5\text{ días}$

**Fórmula utilizada:**

$$P_3(t) = \sum_{i=0}^{3} Q(t_i)\,L_i(t), \qquad L_i(t) = \prod_{\substack{j=0 \\ j \neq i}}^{3} \frac{t - t_j}{t_i - t_j}$$

Polinomios base para $S = \{0, 1, 2, 3\}$:
- $L_0(t) = \frac{(t - 1)(t - 2)(t - 3)}{(0 - 1)(0 - 2)(0 - 3)} = -\frac{(t - 1)(t - 2)(t - 3)}{6}$
- $L_1(t) = \frac{t(t - 2)(t - 3)}{(1 - 0)(1 - 2)(1 - 3)} = \frac{t(t - 2)(t - 3)}{2}$
- $L_2(t) = \frac{t(t - 1)(t - 3)}{(2 - 0)(2 - 1)(2 - 3)} = -\frac{t(t - 1)(t - 3)}{2}$
- $L_3(t) = \frac{t(t - 1)(t - 2)}{(3 - 0)(3 - 1)(3 - 2)} = \frac{t(t - 1)(t - 2)}{6}$

Reemplazando los caudales de la Tabla 2, el polinomio en forma de Lagrange queda:

$$P_3(t) = -1072,9900\,\frac{(t-1)(t-2)(t-3)}{6} + 3442,5000\,\frac{t(t-2)(t-3)}{2} - 5481,7700\,\frac{t(t-1)(t-3)}{2} + 5210,9500\,\frac{t(t-1)(t-2)}{6} \quad [\text{m}^3/\text{s}]$$

**Reemplazo de valores en $t = 2,5\text{ días}$:**
- **Por Vandermonde:**
  $$P_3(2,5) = -329,9750(2,5)^3 + 824,8050(2,5)^2 + 1874,6800(2,5) + 1072,9900$$
  $$P_3(2,5) = -5155,8594 + 5155,0313 + 4686,7000 + 1072,9900 = \mathbf{5758,8619\text{ m}^3/\text{s}}$$
- **Por Lagrange:**
  - $L_0(2,5) = -\frac{(1,5)(0,5)(-0,5)}{6} = 0,0625 \implies Q(0)L_0(2,5) = 67,0619\text{ m}^3/\text{s}$
  - $L_1(2,5) = \frac{(2,5)(0,5)(-0,5)}{2} = -0,3125 \implies Q(1)L_1(2,5) = -1075,7812\text{ m}^3/\text{s}$
  - $L_2(2,5) = -\frac{(2,5)(1,5)(-0,5)}{2} = 0,9375 \implies Q(2)L_2(2,5) = 5139,1594\text{ m}^3/\text{s}$
  - $L_3(2,5) = \frac{(2,5)(1,5)(0,5)}{6} = 0,3125 \implies Q(3)L_3(2,5) = 1628,4219\text{ m}^3/\text{s}$
  $$P_3(2,5) = 67,0619 - 1075,7812 + 5139,1594 + 1628,4219 = \mathbf{5758,8619\text{ m}^3/\text{s}}$$

**Resultado:** Ambas formas entregan exactamente $\mathbf{P_3(2,5) = 5758,8619\text{ m}^3/\text{s}}$ (diferencia numérica $1,8190 \times 10^{-12}\text{ m}^3/\text{s}$).

**Interpretación:** La igualdad exacta valida tanto la solución del sistema de Vandermonde como la construcción de los pesos de Lagrange, y ya muestra que a mitad del 24 de junio el caudal supera los $5481,7700\text{ m}^3/\text{s}$ registrados como promedio diario.

---

### 2.3 Derivación de $P_3(t)$, raíz física, peak y fecha/hora aproximada

**Fórmula utilizada:**  
Derivamos $P_3(t)$ e igualamos a cero para localizar los puntos críticos, resolviendo la ecuación cuadrática con $t = \frac{-B \pm \sqrt{B^2 - 4AC}}{2A}$:

$$P_3'(t) = 3a_3 t^2 + 2a_2 t + a_1 = -989,9250\,t^2 + 1649,6100\,t + 1874,6800 = 0$$

**Reemplazo de valores:**
- Discriminante:
  $$\Delta = (1649,6100)^2 - 4(-989,9250)(1874,6800) = 2.721.213,1521 + 7.423.170,3960 = 10.144.383,5481$$
  $$\sqrt{\Delta} = 3185,0249\text{ (m}^3/\text{s})/\text{día}^2$$
- Raíces:
  - $t_1 = \frac{-1649,6100 - 3185,0249}{2(-989,9250)} = \frac{-4834,6349}{-1979,8500} = \mathbf{2,4419\text{ días}}$
  - $t_2 = \frac{-1649,6100 + 3185,0249}{2(-989,9250)} = \frac{1535,4149}{-1979,8500} = \mathbf{-0,7755\text{ días}}$

**Elección de la raíz con sentido físico:**  
Se elige **$t^* = 2,4419\text{ días}$** por dos argumentos simultáneos:
1. **Dominio físico e interpolación:** $t_1 = 2,4419\text{ días} \in [0, 3]$ (entre el 24 y 25 de junio, durante el máximo de la crecida), mientras que $t_2 = -0,7755\text{ días} \notin [0, 3]$ cae fuera del intervalo de ajuste (21 de junio, previo al temporal).
2. **Criterio de la segunda derivada:** $P_3''(t) = -1979,8500\,t + 1649,6100$. En $t_1 = 2,4419\text{ días}$, $P_3''(2,4419) = -3185,0249 < 0$ (**máximo local**), mientras que en $t_2 = -0,7755\text{ días}$, $P_3''(-0,7755) = +3185,0249 > 0$ (mínimo local espurio).

**Caudal máximo y conversión a fecha/hora:**
- Caudal en el peak:
  $$P_3(2,4419) = -329,9750(2,4419)^3 + 824,8050(2,4419)^2 + 1874,6800(2,4419) + 1072,9900 = \mathbf{5764,2986\text{ m}^3/\text{s}}$$
- Conversión a fecha y hora (tomando $t = 0$ como las 00:00 del 22 de junio):
  - Parte entera: $2\text{ días} \implies \text{24 de junio de 2023}$.
  - Parte fraccionaria: $0,44191979 \times 24\text{ h} = 10,6061\text{ h} = 10\text{ h y } 0,6061 \times 60\text{ min} = 36,36\text{ min} \approx \mathbf{10:36\text{ h}}$.

**Resultado:** Instante del peak $\mathbf{t^* = 2,4419\text{ días}}$ (**24 de junio de 2023 a las 10:36 h aprox.**) con caudal máximo $\mathbf{P_3(t^*) = 5764,2986\text{ m}^3/\text{s}}$. *(Nota: si cada promedio diario de la Tabla 2 se centrara a las 12:00 h de su día calendario, la referencia horaria se desplazaría +12 h, es decir, hacia las 22:36 h del 24 de junio. Además, la fuente indica que las fechas de GloFAS están en hora GMT; en hora de Chile continental (UTC−4 en junio) las 10:36 GMT corresponden a las 06:36 h del 24 de junio).*

**Interpretación:** El modelo cúbico ubica el máximo del río Maule durante el 24 de junio con un caudal casi $21,5$ veces mayor que el caudal previo al temporal ($268,1500\text{ m}^3/\text{s}$), explicando la magnitud de las evacuaciones en Constitución.

---

### 2.4 Polinomio de grado 2 en $S = \{1, 2, 3\}$, comparación e interpolación/extrapolación

**Fórmula utilizada:**  
Ajustamos $P_2(t) = b_2 t^2 + b_1 t + b_0$ sobre los 3 nodos $S = \{1, 2, 3\}$ ($Q(1)=3442,5000$, $Q(2)=5481,7700$, $Q(3)=5210,9500\text{ m}^3/\text{s}$):

$$\begin{bmatrix} 1 & 1 & 1 \\ 4 & 2 & 1 \\ 9 & 3 & 1 \end{bmatrix} \begin{bmatrix} b_2 \\ b_1 \\ b_0 \end{bmatrix} = \begin{bmatrix} 3442,5000 \\ 5481,7700 \\ 5210,9500 \end{bmatrix}$$

**Reemplazo y solución:**
- $b_2 = -1155,0450\text{ (m}^3/\text{s})/\text{día}^2$, $b_1 = 5504,4050\text{ (m}^3/\text{s})/\text{día}$, $b_0 = -906,8600\text{ m}^3/\text{s}$.
- $P_2(t) = -1155,0450\,t^2 + 5504,4050\,t - 906,8600\text{ m}^3/\text{s}$.
- Derivando: $P_2'(t) = -2310,0900\,t + 5504,4050 = 0 \implies t^*_2 = \frac{5504,4050}{2310,0900} = \mathbf{2,3828\text{ días}}$ (máximo pues $P_2''(t) = -2310,0900 < 0$).
- Caudal máximo: $P_2(2,3828) = \mathbf{5650,9958\text{ m}^3/\text{s}}$.
- Fecha y hora: $2\text{ días} + 0,382766 \times 24\text{ h} = 2\text{ días y } 9,1864\text{ h} \approx$ **24 de junio de 2023 a las 09:11 h aprox.**

| Modelo | Nodos $S\text{ [días]}$ | Instante $t^*\text{ [días]}$ | Fecha y hora aprox. | Caudal máximo $[\text{m}^3/\text{s}]$ | Tipo de cálculo |
| :--- | :---: | :---: | :--- | :---: | :---: |
| Grado 3 ($P_3$) | $\{0, 1, 2, 3\}$ | 2,4419 | 24 jun 2023, 10:36 h | 5764,2986 | Interpolación ($t^* \in [0, 3]$) |
| Grado 2 ($P_2$) | $\{1, 2, 3\}$ | 2,3828 | 24 jun 2023, 09:11 h | 5650,9958 | Interpolación ($t^*_2 \in [1, 3]$) |

**Comparación y clasificación:**  
Ambos polinomios coinciden en ubicar el peak la mañana del 24 de junio con una diferencia de apenas $0,0592\text{ días}$ ($1,4197\text{ h}$) y $113,3027\text{ m}^3/\text{s}$ ($\approx 2,0\%$), siendo $P_3$ ligeramente mayor porque incorpora la fuerte pendiente de ascenso desde $t = 0$. **Ambos cálculos son interpolación**, pues tanto $t^* = 2,4419 \in [0, 3]$ como $t^*_2 = 2,3828 \in [1, 3]$ caen estrictamente dentro del intervalo comprendido por sus nodos soporte.

![Estimación del peak de crecida en P2](results/p2_peak_crecida.png)

---

## Pregunta 3. Tasas de variación (Diferenciación numérica)

### 3.1 Tabla de intensidad de lluvia $P'(t)$ con fórmula central de 3 puntos ($h = 3\text{ h}$)

**Fórmula utilizada:**

$$P'(t) \approx \frac{P(t + h) - P(t - h)}{2h}, \qquad h = 3\text{ h} \implies 2h = 6\text{ h}$$

**Reemplazo de valores y tabla de resultados:**

| $t\text{ [h]}$ | Fecha y hora | $P(t - 3)\text{ [mm]}$ | $P(t + 3)\text{ [mm]}$ | Desarrollo $\frac{P(t+3) - P(t-3)}{6}$ | $P'(t)\text{ [mm/h]}$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 6 | 22 jun, 06:00 | 1,4000 | 23,6000 | $(23,6000 - 1,4000) / 6$ | **3,7000** |
| 18 | 22 jun, 18:00 | 36,7000 | 53,0000 | $(53,0000 - 36,7000) / 6$ | **2,7167** |
| 30 | 23 jun, 06:00 | 55,8000 | 70,7000 | $(70,7000 - 55,8000) / 6$ | **2,4833** |
| 54 | 24 jun, 06:00 | 90,6000 | 102,2000 | $(102,2000 - 90,6000) / 6$ | **1,9333** |
| 78 | 25 jun, 06:00 | 122,7000 | 149,7000 | $(149,7000 - 122,7000) / 6$ | **4,5000** |

**Resultado:** Entre los instantes evaluados, la lluvia fue más intensa en **$\mathbf{t = 78\text{ h}}$ (25 de junio a las 06:00 h)**, con $\mathbf{P'(78) = 4,5000\text{ mm/h}}$.

**Interpretación:** La serie refleja dos pulsos lluviosos fuertes en Talca, uno al inicio del evento ($3,7000\text{ mm/h}$ el 22 jun a las 06:00) y otro aún más intenso la madrugada del 25 de junio ($4,5000\text{ mm/h}$). Entre ambos hubo un periodo de lluvia más moderada.

---

### 3.2 Cálculo de $P'(78)$ con $h = 1\text{ h}$ y efecto del tamaño de paso $h$

**Fórmula utilizada:**  
Usando el registro horario adicional de la Tabla 1 ($P(77) = 141,5000\text{ mm}$ y $P(79) = 148,7000\text{ mm}$) en la misma fórmula central con $h = 1\text{ h}$:

$$P'(78) \approx \frac{P(79) - P(77)}{2(1\text{ h})}$$

**Reemplazo de valores:**

$$P'(78)_{h=1} = \frac{148,7000\text{ mm} - 141,5000\text{ mm}}{2,0000\text{ h}} = \frac{7,2000\text{ mm}}{2,0000\text{ h}} = \mathbf{3,6000\text{ mm/h}}$$

**Resultado:** Con $h = 1\text{ h}$ se obtiene $\mathbf{3,6000\text{ mm/h}}$, valor que es $0,9000\text{ mm/h}$ ($20,0000\%$) menor que los $4,5000\text{ mm/h}$ obtenidos con $h = 3\text{ h}$.

**¿Cuál representa mejor la intensidad a las 06:00 del 25 de junio y por qué?**  
El valor con **$h = 1\text{ h}$ ($3,6000\text{ mm/h}$)** representa mejor la intensidad instantánea a las 06:00 h por dos razones: primero, la fórmula central de 3 puntos tiene un **error de truncamiento de orden $O(h^2)$** ($E_T = -\frac{h^2}{6}P'''(\xi)$), por lo que reducir el paso de $h = 3\text{ h}$ a $h = 1\text{ h}$ disminuye el factor $h^2$ en **9 veces** sin que el error de redondeo de los datos (cada lectura tiene $\pm 0,05\text{ mm}$, así que en el peor caso $(0,05 + 0,05)\text{ mm}/(2 \cdot 1\text{ h}) = \pm 0,05\text{ mm/h}$, muy inferior a la diferencia de $0,9000\text{ mm/h}$ observada) alcance a contaminar el resultado; segundo, por la **naturaleza de los datos**, entre $t = 75$ y $t = 77\text{ h}$ cayó un chubasco violento de $18,8000\text{ mm}$ en $2\text{ h}$ ($\sim 9,4\text{ mm/h}$) mientras que entre $t = 79$ y $t = 81\text{ h}$ solo cayeron $1,0000\text{ mm}$. La ventana ancha de $6\text{ h}$ ($h = 3\text{ h}$, de 03:00 a 09:00) promedia ese aguacero previo e infla artificialmente el valor en $t = 78\text{ h}$, mientras que $h = 1\text{ h}$ (05:00 a 07:00) refleja con mayor fidelidad la tasa real justo a las 06:00 h.

---

### 3.3 Conversión de la mayor intensidad del inciso 1 a $\text{m}^3/\text{h}$ sobre Talca

**Fórmula utilizada:**  
Como $1\text{ mm} = 0,001\text{ m}^3/\text{m}^2$ y $1\text{ km}^2 = 10^6\text{ m}^2$:

$$\dot{V} = i_{\max} \cdot \left(0,001\text{ }\frac{\text{m}^3}{\text{m}^2\cdot\text{mm}}\right) \cdot A_{\text{Talca}}$$

**Reemplazo de valores:**
- $i_{\max} = P'(78)_{h=3} = 4,5000\text{ mm/h} \implies 0,0045\text{ m}^3/(\text{m}^2\cdot\text{h})$
- $A_{\text{Talca}} = 232,0000\text{ km}^2 = 232.000.000,0000\text{ m}^2$

$$\dot{V} = 0,0045\text{ }\frac{\text{m}^3}{\text{m}^2\cdot\text{h}} \times 232.000.000,0000\text{ m}^2 = \mathbf{1.044.000,0000\text{ m}^3/\text{h}}$$

**Resultado.** Al aplicar la intensidad de $4,5000\text{ mm/h}$ a toda la superficie de Talca, se estima un volumen de lluvia por hora de $\mathbf{1.044.000,0000\text{ m}^3/\text{h}}$.

**Interpretación.** Si la intensidad media entre las 03:00 y las 09:00 del 25 de junio fue uniforme en los $232\text{ km}^2$ de la comuna, el volumen por hora equivale a $417,6000$ piscinas olímpicas de $2500\text{ m}^3$ cada una.

---

### 3.4 Tabla de variación de caudal $Q'(t)$ con fórmula central ($h = 1\text{ día}$)

**Fórmula utilizada:**

$$Q'(t) \approx \frac{Q(t + 1) - Q(t - 1)}{2(1\text{ día})}, \qquad \text{en } (\text{m}^3/\text{s})/\text{día}$$

**Reemplazo de valores y tabla de resultados:**

| $t\text{ [días]}$ | Fecha | $Q(t - 1)\text{ [m}^3/\text{s]}$ | $Q(t + 1)\text{ [m}^3/\text{s]}$ | Desarrollo $\frac{Q(t+1) - Q(t-1)}{2}$ | $Q'(t)\text{ [(m}^3/\text{s})/\text{día]}$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 1 | 23 jun | 1072,9900 | 5481,7700 | $(5481,7700 - 1072,9900) / 2$ | **2204,3900** |
| 2 | 24 jun | 3442,5000 | 5210,9500 | $(5210,9500 - 3442,5000) / 2$ | **884,2250** |
| 3 | 25 jun | 5481,7700 | 3530,8300 | $(3530,8300 - 5481,7700) / 2$ | **-975,4700** |
| 4 | 26 jun | 5210,9500 | 2414,4600 | $(2414,4600 - 5210,9500) / 2$ | **-1398,2450** |
| 5 | 27 jun | 3530,8300 | 1980,5300 | $(1980,5300 - 3530,8300) / 2$ | **-775,1500** |
| 6 | 28 jun | 2414,4600 | 1658,5900 | $(1658,5900 - 2414,4600) / 2$ | **-377,9350** |
| 7 | 29 jun | 1980,5300 | 1457,8100 | $(1457,8100 - 1980,5300) / 2$ | **-261,3600** |

**Resultados y relación con la Pregunta 2:**
- **Día en que el río subió más rápido:** **$t = 1\text{ día}$ (23 de junio)**, con $Q'(1) = \mathbf{+2204,3900\text{ (m}^3/\text{s})/\text{día}}$.
- **Día en que el río bajó más rápido:** **$t = 4\text{ días}$ (26 de junio)**, con $Q'(4) = \mathbf{-1398,2450\text{ (m}^3/\text{s})/\text{día}}$.
- Las diferencias centrales pasan de $+884,2250$ a $-975,4700\ (\mathrm{m}^3/\mathrm{s})/\text{día}$ entre el 24 y el 25 de junio. El cambio de signo es coherente con un máximo entre los días 2 y 3. Al interpolar linealmente esas dos tasas se obtiene un cero en $t \approx 2,4755\text{ días}$. En ese mismo intervalo se ubican los máximos de P2 ($2,4419\text{ días}$ con el cúbico y $2,3828\text{ días}$ con el cuadrático). Las tres estimaciones usan los mismos promedios diarios, por lo que la hora del máximo depende del modelo elegido.

**Interpretación:** El hidrograma del Maule es marcadamente asimétrico: la crecida sube con casi un $58\%$ más de rapidez ($+2204,3900\text{ (m}^3/\text{s})/\text{día}$) de lo que desciende en su día de mayor vaciado ($-1398,2450\text{ (m}^3/\text{s})/\text{día}$).

![Tasas de variación en P3](results/p3_tasas_variacion.png)

---

## Pregunta 4. ¿Cuántos metros cúbicos evacuó el Maule? (Integración de Newton-Cotes por tramos)

Se calcula el volumen $V = \int_{0}^{12} Q(t)\,dt$ entre el 22 de junio ($t = 0$) y el 4 de julio ($t = 12$), utilizando los 13 nodos con paso temporal $h = 1\text{ día} = 86.400,0000\text{ s}$ y expresando todos los volúmenes en millones de metros cúbicos ($\text{Mm}^3 = 10^6\text{ m}^3$).

### 4.1 Regla del Trapecio aplicada en 12 tramos

**Fórmula utilizada:**

$$V_{\text{Trap}} = \sum_{i=0}^{11} \frac{h}{2}\bigl(Q_i + Q_{i+1}\bigr) = \frac{h}{2}\left(Q_0 + 2\sum_{i=1}^{11} Q_i + Q_{12}\right), \qquad \frac{h}{2} = 43.200,0000\text{ s}$$

**Reemplazo de valores:**
- Suma de nodos interiores ($t = 1$ a $t = 11$):
  $$\sum_{i=1}^{11} Q_i = 3442,50 + 5481,77 + 5210,95 + 3530,83 + 2414,46 + 1980,53 + 1658,59 + 1457,81 + 1329,45 + 1376,21 + 1533,62 = 29.416,7200\text{ m}^3/\text{s}$$
- Combinación trapezoidal:
  $$V_{\text{Trap}} = 43.200\text{ s} \times \bigl(1072,99 + 2(29.416,72) + 1488,36\bigr)\text{ m}^3/\text{s} = 43.200 \times 61.394,7900 = 2.652.254.928,0000\text{ m}^3$$

**Resultado:** $\mathbf{V_{\text{Trap}} = 2652,2549\text{ Mm}^3}$ ($2.652.254.928,0000\text{ m}^3$).

**Interpretación:** La regla del Trapecio entrega el volumen más bajo de los cuatro métodos porque las rectas secantes cortan por debajo de la concavidad negativa alrededor del peak de la crecida.

---

### 4.2 Regla de Simpson 1/3 en 6 bloques de 2 tramos

**Fórmula utilizada:**

$$V_{S1/3} = \sum_{k=0}^{5} \frac{h}{3}\bigl(Q_{2k} + 4Q_{2k+1} + Q_{2k+2}\bigr), \qquad \frac{h}{3} = 28.800,0000\text{ s}$$

**Reemplazo por bloque:**
- $[0, 2]$: $28.800\,(1072,99 + 4\cdot 3442,50 + 5481,77) = 585.353.088,0000\text{ m}^3 = 585,3531\text{ Mm}^3$
- $[2, 4]$: $28.800\,(5481,77 + 4\cdot 5210,95 + 3530,83) = 859.864.320,0000\text{ m}^3 = 859,8643\text{ Mm}^3$
- $[4, 6]$: $28.800\,(3530,83 + 4\cdot 2414,46 + 1980,53) = 436.872.960,0000\text{ m}^3 = 436,8730\text{ Mm}^3$
- $[6, 8]$: $28.800\,(1980,53 + 4\cdot 1658,59 + 1457,81) = 290.093.760,0000\text{ m}^3 = 290,0938\text{ Mm}^3$
- $[8, 10]$: $28.800\,(1457,81 + 4\cdot 1329,45 + 1376,21) = 234.772.416,0000\text{ m}^3 = 234,7724\text{ Mm}^3$
- $[10, 12]$: $28.800\,(1376,21 + 4\cdot 1533,62 + 1488,36) = 259.172.640,0000\text{ m}^3 = 259,1726\text{ Mm}^3$

$$V_{S1/3} = 585,3531 + 859,8643 + 436,8730 + 290,0938 + 234,7724 + 259,1726 = \mathbf{2666,1292\text{ Mm}^3}$$

**Resultado:** $\mathbf{V_{S1/3} = 2666,1292\text{ Mm}^3}$ ($2.666.129.184,0000\text{ m}^3$).

**Interpretación:** Al ajustar parábolas de grado 2 en bloques cortos de 2 días, Simpson 1/3 recupera $+13,8743\text{ Mm}^3$ respecto al Trapecio, concentrando más del $54\%$ del volumen total en los primeros 4 días ($[0, 4]$).

---

### 4.3 Regla de Simpson 3/8 en 4 bloques de 3 tramos

**Fórmula utilizada:**

$$V_{S3/8} = \sum_{k=0}^{3} \frac{3h}{8}\bigl(Q_{3k} + 3Q_{3k+1} + 3Q_{3k+2} + Q_{3k+3}\bigr), \qquad \frac{3h}{8} = 32.400,0000\text{ s}$$

**Reemplazo por bloque:**
- $[0, 3]$: $32.400\,(1072,99 + 3\cdot 3442,50 + 3\cdot 5481,77 + 5210,95) = 1.071.038.700,0000\text{ m}^3 = 1071,0387\text{ Mm}^3$
- $[3, 6]$: $32.400\,(5210,95 + 3\cdot 3530,83 + 3\cdot 2414,46 + 1980,53) = 810.886.140,0000\text{ m}^3 = 810,8861\text{ Mm}^3$
- $[6, 9]$: $32.400\,(1980,53 + 3\cdot 1658,59 + 3\cdot 1457,81 + 1329,45) = 410.157.432,0000\text{ m}^3 = 410,1574\text{ Mm}^3$
- $[9, 12]$: $32.400\,(1329,45 + 3\cdot 1376,21 + 3\cdot 1533,62 + 1488,36) = 374.132.520,0000\text{ m}^3 = 374,1325\text{ Mm}^3$

$$V_{S3/8} = 1071,0387 + 810,8861 + 410,1574 + 374,1325 = \mathbf{2666,2148\text{ Mm}^3}$$

**Resultado:** $\mathbf{V_{S3/8} = 2666,2148\text{ Mm}^3}$ ($2.666.214.792,0000\text{ m}^3$).

**Interpretación:** Simpson 3/8 prácticamente coincide con Simpson 1/3 (diferencia de solo $0,0856\text{ Mm}^3$, un $0,0032\%$), confirmando la estabilidad de las reglas de orden $O(h^4)$ sobre este hidrograma.

---

### 4.4 Fórmula cerrada de Newton-Cotes de $n = 4$ (Regla de Boole) en 3 bloques de 4 tramos

**Fórmula utilizada:**

$$V_{NC4} = \sum_{k=0}^{2} \frac{2h}{45}\bigl(7Q_{4k} + 32Q_{4k+1} + 12Q_{4k+2} + 32Q_{4k+3} + 7Q_{4k+4}\bigr), \qquad \frac{2h}{45} = 3.840,0000\text{ s}$$

**Reemplazo por bloque:**
- $[0, 4]$: $3.840\,(7\cdot 1072,99 + 32\cdot 3442,50 + 12\cdot 5481,77 + 32\cdot 5210,95 + 7\cdot 3530,83) = 1.439.686.579,2000\text{ m}^3 = 1439,6866\text{ Mm}^3$
- $[4, 8]$: $3.840\,(7\cdot 3530,83 + 32\cdot 2414,46 + 12\cdot 1980,53 + 32\cdot 1658,59 + 7\cdot 1457,81) = 725.853.849,6000\text{ m}^3 = 725,8538\text{ Mm}^3$
- $[8, 12]$: $3.840\,(7\cdot 1457,81 + 32\cdot 1329,45 + 12\cdot 1376,21 + 32\cdot 1533,62 + 7\cdot 1488,36) = 494.422.848,0000\text{ m}^3 = 494,4228\text{ Mm}^3$

$$V_{NC4} = 1439,6866 + 725,8538 + 494,4228 = \mathbf{2659,9633\text{ Mm}^3}$$

**Resultado:** $\mathbf{V_{NC4} = 2659,9633\text{ Mm}^3}$ ($2.659.963.276,8000\text{ m}^3$).

**Interpretación:** La regla de grado 4 arroja un valor intermedio entre Trapecio y Simpson ($6,1659\text{ Mm}^3$ debajo de Simpson 1/3), evidenciando que en bloques anchos de 4 días la ponderación menor del nodo central ($12$ frente a $32$ en los adyacentes) responde sensiblemente a la forma aguda del peak en $t = 2$.

---

### 4.5 Volumen en exceso atribuible al temporal y comparación con el embalse Colbún

**Fórmulas utilizadas:**

$$V_{\text{base}} = Q_{\text{base}} \cdot (12\text{ días} \times 86.400\text{ s/día}), \qquad V_{\text{exceso}} = V_{S1/3} - V_{\text{base}}, \qquad \%_{\text{Colbún}} = \frac{V_{\text{exceso}}}{V_{\text{Colbún}}} \times 100\%$$

**Reemplazo de valores:**
- Volumen base sin temporal ($Q_{\text{base}} = 268,1500\text{ m}^3/\text{s}$ durante $12 \times 86.400 = 1.036.800,0000\text{ s}$):
  $$V_{\text{base}} = 268,1500\text{ m}^3/\text{s} \times 1.036.800,0000\text{ s} = 278.017.920,0000\text{ m}^3 = 278,0179\text{ Mm}^3$$
- Volumen en exceso (restando al resultado de Simpson 1/3, inciso 2):
  $$V_{\text{exceso}} = 2666,1292\text{ Mm}^3 - 278,0179\text{ Mm}^3 = \mathbf{2388,1113\text{ Mm}^3}$$
- Comparación con la capacidad del embalse Colbún ($V_{\text{Colbún}} = 1544,0000\text{ Mm}^3$):
  $$\%_{\text{Colbún}} = \frac{2388,1113\text{ Mm}^3}{1544,0000\text{ Mm}^3} \times 100\% = \mathbf{154,6704\%} \quad (1,5467\text{ veces su capacidad})$$

**Tabla resumen de volúmenes (Pregunta 4):**

| Regla / Concepto | Bloques aplicados | Orden del error | Volumen $[\text{m}^3]$ | Volumen $[\text{Mm}^3]$ |
| :--- | :--- | :---: | :---: | :---: |
| Trapecio | 12 tramos de 1 día | $O(h^2)$ | 2.652.254.928,0000 | **2652,2549** |
| Simpson 1/3 | 6 bloques de 2 tramos | $O(h^4)$ | 2.666.129.184,0000 | **2666,1292** |
| Simpson 3/8 | 4 bloques de 3 tramos | $O(h^4)$ | 2.666.214.792,0000 | **2666,2148** |
| Newton-Cotes $n = 4$ (Boole) | 3 bloques de 4 tramos | $O(h^6)$ | 2.659.963.276,8000 | **2659,9633** |
| Volumen base sin temporal | $268,15\text{ m}^3/\text{s} \times 12\text{ días}$ | | 278.017.920,0000 | **278,0179** |
| **Exceso del temporal (S1/3 − base)** | **154,6704 % del embalse Colbún** | | **2.388.111.264,0000** | **2388,1113** |

**Interpretación.** El exceso estimado que pasó por el río en esos 12 días equivale al $154,6704\%$ de la capacidad de Colbún y la supera en $844,1113\text{ Mm}^3$. Para estimar cuánto de la crecida habría podido retener el embalse harían falta el espacio disponible al inicio, los caudales de entrada y las descargas durante el temporal.

![Integración del caudal del río Maule en P4](results/p4_integracion_caudal.png)

---

## Pregunta 5. Metros cúbicos llovidos sobre Talca y análisis crítico

### 5.1 Volumen total de agua llovida sobre Talca en los 4 días y piscinas olímpicas

**Fórmulas utilizadas:**

$$V_{\text{Talca}} = P(96) \cdot \left(0,001\text{ }\frac{\text{m}^3}{\text{m}^2\cdot\text{mm}}\right) \cdot A_{\text{Talca}}, \qquad N_{\text{piscinas}} = \frac{V_{\text{Talca}}}{2.500,0000\text{ m}^3/\text{piscina}}$$

**Reemplazo de valores:**
- $P(96) = 155,8000\text{ mm} = 0,1558\text{ m}^3/\text{m}^2$
- $A_{\text{Talca}} = 232,0000\text{ km}^2 = 232.000.000,0000\text{ m}^2$
- Volumen total:
  $$V_{\text{Talca}} = 0,1558\text{ m} \times 232.000.000,0000\text{ m}^2 = \mathbf{36.145.600,0000\text{ m}^3} \quad (36,1456\text{ Mm}^3)$$
- Equivalencia en piscinas olímpicas de $2.500\text{ m}^3$:
  $$N_{\text{piscinas}} = \frac{36.145.600,0000\text{ m}^3}{2.500,0000\text{ m}^3/\text{piscina}} = \mathbf{14.458,2400\text{ piscinas olímpicas}}$$

**Resultado:** Cayeron $\mathbf{36.145.600,0000\text{ m}^3}$ ($36,1456\text{ Mm}^3$) sobre la comuna de Talca, equivalentes a $\mathbf{14.458,2400\text{ piscinas olímpicas}}$.

**Interpretación:** Aunque $36,1456\text{ Mm}^3$ representa apenas un $1,51\%$ del exceso evacuado por toda la cuenca del Maule en Constitución ($2388,1113\text{ Mm}^3$), se concentra sobre una única comuna de $232\text{ km}^2$, generando una lámina media de casi $15,6\text{ cm}$ de agua en 4 días.

---

### 5.2 Lluvia diaria del 23 y 24 de junio con $P(48)$ estimado vs real

**Fórmulas utilizadas:**  
El 23 de junio abarca desde $t = 24\text{ h}$ ($P(24) = 54,6000\text{ mm}$) hasta $t = 48\text{ h}$, y el 24 de junio abarca desde $t = 48\text{ h}$ hasta $t = 72\text{ h}$ ($P(72) = 114,8000\text{ mm}$):

$$\Delta P_{23\text{ jun}} = P(48) - P(24), \qquad \Delta P_{24\text{ jun}} = P(72) - P(48)$$

**Reemplazo de valores:**
- **Con $P(48)_{\text{est}} = 82,9100\text{ mm}$ (Pregunta 1):**
  - 23 de junio: $82,9100 - 54,6000 = \mathbf{28,3100\text{ mm}}$
  - 24 de junio: $114,8000 - 82,9100 = \mathbf{31,8900\text{ mm}}$
- **Con $P(48)_{\text{real}} = 82,4000\text{ mm}$ (respaldo):**
  - 23 de junio: $82,4000 - 54,6000 = \mathbf{27,8000\text{ mm}}$
  - 24 de junio: $114,8000 - 82,4000 = \mathbf{32,4000\text{ mm}}$

| Día (intervalo horario) | Con $P(48)$ estimado $[\text{mm}]$ | Con $P(48)$ real $[\text{mm}]$ | Cambio (real − estimado) $[\text{mm}]$ |
| :--- | :---: | :---: | :---: |
| 23 de junio ($24$ a $48\text{ h}$) | 28,3100 | 27,8000 | **-0,5100** |
| 24 de junio ($48$ a $72\text{ h}$) | 31,8900 | 32,4000 | **+0,5100** |
| **Suma 23 + 24 de junio ($24$ a $72\text{ h}$)** | **60,2000** | **60,2000** | **0,0000** |

**Resultado:** Al reemplazar la estimación por el dato real, el 23 de junio **disminuye en $0,5100\text{ mm}$** (de $28,3100$ a $27,8000\text{ mm}$) y el 24 de junio **aumenta en $+0,5100\text{ mm}$** (de $31,8900$ a $32,4000\text{ mm}$).

**Interpretación:** Un error en el nodo frontera $P(48)$ no altera el total acumulado de los dos días ($60,2000\text{ mm}$), sino que transfiere exactamente esos $0,5100\text{ mm}$ de un día al día contiguo con signos opuestos.

![Lluvia diaria en Talca en P5](results/p5_lluvia_diaria_talca.png)

---

### 5.3 Relación con el Teorema Fundamental del Cálculo, la Pregunta 3 y la Pregunta 4

**Fórmula y explicación:**  
La intensidad de lluvia $i(t)$ $[\text{mm/h}]$ se define como la tasa instantánea de cambio de la lluvia acumulada, es decir, $i(t) = P'(t)$. Por lo tanto, $P(t)$ es una antiderivada (primitiva) de $i(t)$, y al aplicar la segunda parte del **Teorema Fundamental del Cálculo (Regla de Barrow)** entre $t = 0\text{ h}$ y $t = 96\text{ h}$ se cumple:

$$\int_{0}^{96} i(t)\,dt = \int_{0}^{96} P'(t)\,dt = P(96) - P(0) = 155,8000\text{ mm} - 0,0000\text{ mm} = \mathbf{155,8000\text{ mm}}$$

**Relación con las Preguntas 3 y 4:**  
En la **Pregunta 3** diferenciamos la lluvia acumulada $P(t)$, en mm, para estimar la intensidad $i(t)$ en mm/h. En la **Pregunta 4** integramos el caudal medio diario $Q(t)$, en $\mathrm{m}^3/\mathrm{s}$, para estimar el volumen que pasó por el río. Como $t$ se mide en días, convertimos el paso de integración a segundos. Esto da $V(12)-V(0) = \left(86\,400\,\mathrm{s}/\text{día}\right)\int_0^{12}Q(t)\,dt$, en $\mathrm{m}^3$.

---

### 5.4 Volumen más confiable de la Pregunta 4 (en no más de 6 líneas)

1. Elijo **Simpson 1/3**, que estima $2666,1292\text{ Mm}^3$ usando bloques de dos días.
2. Para un caudal suave, el error compuesto es $O(h^2)$ en trapecio y $O(h^4)$ en ambas reglas de Simpson.
3. Simpson 3/8 da $2666,2148\text{ Mm}^3$, a solo $0,0856\text{ Mm}^3$ de Simpson 1/3.
4. La regla de Boole alcanza $O(h^6)$ si el caudal es suficientemente suave en sus bloques de cuatro días.
5. Los promedios diarios ocultan las variaciones dentro de cada día. El error real de cada regla queda indeterminado.
6. Prefiero Simpson 1/3 por sus bloques cortos y por la cercanía entre las dos estimaciones de Simpson.

---

## Prompts utilizados

El borrador inicial se preparó con Gemini en Antigravity y se revisó con Claude usando la rúbrica. Codex comprobó la ejecución de los scripts, ayudó a corregir algunos pasajes del informe y preparó las siete consultas de repaso y las comprobaciones propuestas de la tabla.

| N° | Pregunta e inciso | Herramienta y modelo | Prompt (textual) | Qué usó de la respuesta | Cómo lo verificó |
| :-: | :--- | :--- | :--- | :--- | :--- |
| 1 | P1.2, P3.1 y P4.1 · Conceptos | Antigravity Orchestrator Carbon | Tu rol va a ser el de un profesor de Computación Numérica. Sé súper directo con la materia y con las dudas que te vaya planteando. ¿Me puedes refrescar la memoria con interpolación, derivación e integración usando un ejemplo del PDF para cada una? | La relación entre cada método y el dato que pide el ejercicio. En P1 se estima la lluvia acumulada que falta a las 48 h. En P3 se calcula qué tan rápido aumenta esa lluvia. En P4 se acumula el caudal para obtener cuánta agua pasó por el río. | Revisa las unidades de tus tres resultados. En P1, el dato recuperado conserva los **mm** de la tabla. En P3, dividir un cambio de lluvia por horas da **mm/h**. En P4, multiplicar caudal en **m³/s** por segundos da **m³**. |
| 2 | P1.4 · Error de interpolación | Antigravity Orchestrator Carbon | Al agregar el nodo de 57 horas me da +0,50 mm, pero con el dato del respaldo me da −0,51 mm. ¿Qué estoy comparando en cada resta? | La estimación original, **82,91 mm**, es el punto de partida de ambas restas. Una compara ese valor con el del polinomio de grado 5 y la otra lo compara con el dato recuperado. | Calcula **83,41 − 82,91 = +0,50 mm** y **82,40 − 82,91 = −0,51 mm**. El primer signo indica que el nuevo polinomio subió la estimación. El segundo indica que el dato real estaba por debajo de la estimación original. |
| 3 | P3.1 · Tabla en Markdown | Antigravity Orchestrator Carbon | ¿Cómo ordeno la tabla en Markdown para que se vean las dos lecturas que usé y se entienda de dónde sale la intensidad? | La propuesta de separar en columnas el instante central, la lectura anterior, la posterior y la operación. Así se puede seguir una fila completa sin abrir el código. | Abre la vista previa y sigue la fila de **78 h**. Deben verse **122,7 mm** a las 75 h y **149,7 mm** a las 81 h. Comprueba que la operación divide la diferencia por las **6 h** transcurridas y da **4,5 mm/h**. |
| 4 | P2.3 · Máximo del caudal | Antigravity Orchestrator Carbon | Al igualar la derivada a cero me salen dos raíces. ¿Cómo decido cuál corresponde al máximo del río? | Los dos pasos para elegir la raíz. Primero se mira si cae en el intervalo entre los días 0 y 3. Después se revisa si la curva tiene un máximo en ese punto. | Ubica las raíces **−0,7755** y **2,4419 días** respecto del intervalo $[0,3]$. Solo la segunda queda dentro. Sustitúyela en $P_3''(t)=-1979,85t+1649,61$ y comprueba que el resultado es negativo. |
| 5 | P3.2 · Paso de la derivada | Antigravity Orchestrator Carbon | Si estoy calculando la intensidad a las 06:00 en ambos casos, ¿por qué cambia el resultado cuando uso un paso de una hora en vez de tres? | La explicación de que ambas estimaciones están centradas a las 06:00, pero una recoge la lluvia caída durante **dos horas** y la otra durante **seis horas**. | Con los datos de 05:00 a 07:00, calcula **(148,7 − 141,5) ÷ 2 = 3,6 mm/h**. Con los de 03:00 a 09:00, calcula **(149,7 − 122,7) ÷ 6 = 4,5 mm/h**. Así puedes explicar la diferencia usando las lecturas del PDF. |
| 6 | P4.2 · Unidades de integración | Antigravity Orchestrator Carbon | La tabla avanza de un día en un día, pero el caudal está en m³/s. ¿En qué parte de la fórmula de Simpson entran los 86.400 segundos? | La conversión se aplica al paso $h$. En Simpson 1/3, el factor que multiplica los tres caudales de cada bloque es **86.400 ÷ 3 = 28.800 segundos**. | Recalcula el primer bloque con los tres primeros caudales: **28.800 × (1.072,99 + 4 × 3.442,50 + 5.481,77) = 585.353.088 m³**. Compáralo con el valor del bloque $[0,2]$ en P4.2. |
| 7 | P1 a P5 · Revisión final | Antigravity Claude Opus 5.5 | ¿Puedes revisar mi informe con la pauta del profe y decirme si falta algún inciso, alguna unidad o algún archivo antes de entregar? | Dos cosas concretas para revisar antes de entregar: que el informe responda los **21 incisos** y que el profesor pueda abrir desde GitHub los archivos que se mencionan en el README. | Cuenta los apartados de P1 a P5: deben ser **4 + 4 + 4 + 5 + 4 = 21**. Luego abre GitHub e intenta entrar al informe, a un script y a su gráfico. Anota lo que encuentres, incluso si algún archivo todavía está solo en tu computador. |
