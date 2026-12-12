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
