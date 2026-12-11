# Absorción reactiva de CO₂ en columnas empacadas

**Proyecto semestral IIQ2003 Fenómenos de Transporte — Pontificia Universidad Católica de Chile, 2026-2**

Modelo matemático y computacional **1-D no estacionario** de una columna empacada en contracorriente
donde una solución acuosa de monoetanolamina (MEA) absorbe el CO₂ de un gas de combustión. El modelo
extiende el modelo estacionario de Khan et al. [4] incorporando los términos de acumulación, se
verifica contra una solución analítica y se valida contra la corrida experimental T22 de
Tontiwachwuthikul et al. [5].

---

## Contenido

1. [Descripción y relevancia](#1-descripción-y-relevancia)
2. [Sistema físico modelado](#2-sistema-físico-modelado)
3. [Modelo matemático](#3-modelo-matemático)
4. [Método numérico](#4-método-numérico)
5. [Independencia de grilla](#5-independencia-de-grilla)
6. [Cómo ejecutar el código](#6-cómo-ejecutar-el-código)
7. [Resultados e implicancias físicas](#7-resultados-e-implicancias-físicas)
8. [Limitaciones](#8-limitaciones)
9. [Declaración de uso de inteligencia artificial](#9-declaración-de-uso-de-inteligencia-artificial)
10. [Referencias](#10-referencias)

---

## 1. Descripción y relevancia

El CO₂ es el principal gas de efecto invernadero emitido por la actividad humana y proviene
mayoritariamente de la quema de combustibles fósiles para generar energía. Chile emitió 79 millones
de toneladas de CO₂, equivalentes a 4,16 toneladas por habitante [1]. El sector energía concentró el
76 % de las emisiones de gases de efecto invernadero del país en 2022, y el 68 % de ellas se ubica en
las regiones de Antofagasta, Valparaíso, Metropolitana y Biobío [2], [3]. El país se comprometió a
alcanzar la carbono neutralidad a más tardar en 2050 [2].

La **captura post-combustión** retiene el CO₂ de los gases de chimenea antes de que lleguen a la
atmósfera. Entre las tecnologías disponibles, la absorción reactiva con MEA en columnas empacadas es
la más desarrollada para gases de combustión [4]. En la columna, el CO₂ se transfiere a una película
líquida, reacciona con la MEA y libera calor; el aumento de temperatura modifica la cinética, la
difusividad y la solubilidad, por lo que la transferencia de masa y la de energía están fuertemente
acopladas.

En Chile, 14 de las 28 centrales a carbón que operaban en 2019 ya habían cerrado a diciembre de
2025 [6]. Las fuentes de CO₂ que seguirán existiendo, como las centrales térmicas que permanezcan en
operación y la industria (cemento, refinerías), deberán reducir sus emisiones sin detener su
operación, y la captura con aminas es una de las alternativas.

**Aporte del modelo a la sustentabilidad:**

- Predice la eficiencia de captura según las condiciones de operación, lo que permite dimensionar la
  altura de relleno y el caudal de solvente para una fuente dada.
- Al ser transiente, predice cuánto cae la captura y cuánto tarda en recuperarse cuando la fuente
  cambia su carga, algo que un modelo estacionario no puede responder.

---

## 2. Sistema físico modelado

Columna de 6,6 m de altura y 0,1 m de diámetro, rellena con monturas Berl cerámicas de 12,7 mm,
operando en contracorriente a ~1 atm (corrida T22 [5]). El gas de combustión entra por el fondo y
sube; la solución de MEA entra por el tope y baja.

![Esquema del sistema](figuras/0_esquema_sistema.png)

*Figura 0. Esquema del sistema modelado (`figuras/0_esquema_sistema.png`). Izquierda: columna con
sus dos fases, entradas, salidas y condiciones de borde en z = 0 y z = Z. Derecha: volumen de control
de altura Δz con los flujos convectivos de masa y energía de cada fase (G_I·Y, G·c_p,G·T_G, u_L·C_B,
u_L·ρ_L·c_p,L·T_L), la transferencia de CO₂ a través de la interfase (a_w·N_A), el consumo de MEA
(b·a_w·N_A), el calor transferido del gas al líquido (h_G·a_w·(T_G − T_L)) y el calor de absorción
((−ΔH_abs)·a_w·N_A). Abajo: condición inicial. La simbología es la misma de las ecuaciones de la
sección 3.*

| Variable de estado | Significado | Unidad |
|---|---|---|
| Y(z, t) | Razón molar CO₂/inertes en el gas | mol/mol |
| C_B(z, t) | Concentración de MEA libre en el líquido | mol/m³ |
| T_G(z, t) | Temperatura del gas | K |
| T_L(z, t) | Temperatura del líquido | K |

La coordenada z se mide desde el fondo de la columna. Cada fase recibe su condición de borde en el
extremo por donde entra; las concentraciones y temperaturas de salida son resultados del modelo.

**Fenómenos considerados:** convección de ambas fases, transferencia de CO₂ gas–líquido con
reacción química rápida en la película líquida (teoría de dos películas), transferencia de calor
gas–líquido y liberación del calor de absorción.

**Supuestos:**

| # | Supuesto | Justificación |
|---|---|---|
| S1 | Modelo unidimensional en z | Columna esbelta (razón altura/diámetro 66:1) |
| S2 | Flujo pistón en ambas fases (dispersión axial opcional) | Péclet axial grande; validado en [4] |
| S3 | Flujo de inertes G_I y de líquido u_L constantes en z | El aire no se absorbe; se usa la razón molar Y, válida para gas concentrado |
| S4 | Teoría de dos películas, reacción rápida en la película líquida | Número de Hatta Ha ≈ 50 ≫ 3 |
| S5 | Reacción CO₂ + 2 MEA → carbamato irreversible, sin presión de equilibrio de CO₂ | Válido para carga α < 0,5 [4] |
| S6 | Operación adiabática a presión constante | Columna aislada; caída de presión despreciable |
| S7 | Sin evaporación de agua | Simplificación del modelo de referencia [4] |
| S8 | Holdups h_L y ε_G constantes | Solo se perturba el gas; h_L depende del caudal de líquido [13] |

---

## 3. Modelo matemático

Balances sobre una rebanada de columna de altura Δz, en el límite Δz → 0:

$$\varepsilon_G c_I \frac{\partial Y}{\partial t} + G_I \frac{\partial Y}{\partial z} = -\,a_w N_A$$

$$h_L \frac{\partial C_B}{\partial t} - u_L \frac{\partial C_B}{\partial z} = -\,b\, a_w N_A$$

$$\varepsilon_G c_G c_{p,G} \frac{\partial T_G}{\partial t} + G\, c_{p,G} \frac{\partial T_G}{\partial z} = -\,h_G a_w (T_G - T_L)$$

$$h_L \rho_L c_{p,L} \frac{\partial T_L}{\partial t} - u_L \rho_L c_{p,L} \frac{\partial T_L}{\partial z} = h_G a_w (T_G - T_L) + (-\Delta H_{abs})\, a_w N_A$$

El primer término de cada ecuación es la acumulación y el segundo la convección (con signo negativo
en el líquido, que baja). El flux interfacial combina las resistencias de ambas películas:

$$N_A = \frac{p_A}{1/k_G + H/(E\, k_L^0)}, \qquad p_A = \frac{P\,Y}{1+Y}$$

donde E es el factor de mejora por reacción de Wellek et al. [12]. Las relaciones constitutivas
provienen de Khan et al. [4]: cinética de Hikita et al. [7], constante de Henry de Danckwerts [8],
viscosidad de Weiland et al. [9], difusividad de CO₂ de Versteeg y van Swaaij [10] y coeficientes de
transferencia de Onda et al. [11]. La difusividad de MEA se calcula con Snijder et al. [14] y el
holdup de líquido (h_L ≈ 0,092) con la correlación de Fu et al. [13].

**Condiciones de borde** (flujo pistón): Y(0, t) = Y_in, T_G(0, t) = T_G,in, C_B(Z, t) = C_B,in,
T_L(Z, t) = T_L,in. Con dispersión axial se usan condiciones de Danckwerts.

**Condición inicial** (partida en frío): columna llena de solvente sin cargar y gas sin CO₂,
Y(z, 0) = 0, C_B(z, 0) = C_B,in, T_G(z, 0) = T_G,in, T_L(z, 0) = T_L,in.

En estado estacionario las ecuaciones se reducen exactamente al modelo de Khan et al. [4].

---

## 4. Método numérico

Se usa el **método de líneas**: la altura se discretiza con volúmenes finitos y queda un sistema de
ecuaciones diferenciales ordinarias en el tiempo, que se integra con un método implícito.

### 4.1 Discretización espacial

- **Grilla:** N celdas uniformes de ancho Δz = Z/N, con las incógnitas en los centros de celda
  z_i = (i − ½)Δz. El vector de estado tiene 4N incógnitas:
  **u** = [Y₁…Y_N, C_B,1…C_B,N, T_G,1…T_G,N, T_L,1…T_L,N].
- **Convección con esquema *upwind* de primer orden.** La derivada en z se aproxima con la celda de
  donde viene el fluido: la de abajo para el gas, (φ_i − φ_{i−1})/Δz, y la de arriba para el líquido,
  (φ_{i+1} − φ_i)/Δz. Las ecuaciones son hiperbólicas (la información viaja en la dirección del
  flujo), y un esquema centrado produciría oscilaciones sin sentido físico en los frentes de
  concentración empinados del fondo. *Upwind* es monótono, a costa de ser de primer orden y de
  introducir una difusión numérica del orden de u·Δz/2.
- **Forma conservativa.** Los balances se escriben como diferencia de flujos en las caras de cada
  celda, de modo que lo que sale de una celda entra exactamente a la vecina y la masa se conserva a
  nivel discreto:

$$\frac{dY_i}{dt} = \frac{1}{\varepsilon_G c_{I,i}}\left[-\,\frac{F_{i+1/2} - F_{i-1/2}}{\Delta z} - a_w N_{A,i}\right], \qquad F_{i+1/2} = G_I\, Y_i - \varepsilon_G c_I D_G\,\frac{Y_{i+1} - Y_i}{\Delta z}$$

- **Condiciones de borde.** Se imponen sobre el flujo de la cara de entrada (F_{1/2} = G_I·Y_in para
  el gas; análogo en el tope para el líquido), que es la forma de Danckwerts. En la cara de salida
  solo hay convección. Con dispersión nula se recupera la condición de flujo pistón.
- **Términos fuente.** El flux N_A se evalúa celda a celda con el estado local. Como el factor de
  mejora depende del CO₂ en la interfase, C_Ai se obtiene con 12 iteraciones de punto fijo
  amortiguado (factor 0,5).

### 4.2 Integración temporal

El sistema es **rígido**: el gas responde en segundos (velocidad intersticial ~0,8 m/s) y el líquido
en minutos (tiempo de residencia h_L·Z/u_L ≈ 3,8 min). Un método explícito exigiría, por la condición
CFL, pasos de ~0,04 s con N = 200. Por eso se usa **BDF** (`scipy.integrate.solve_ivp`,
`method="BDF"`), implícito y de orden variable, que es estable con pasos grandes, con tolerancias
relativas de 10⁻⁵–10⁻⁶.

Para acelerar el cálculo se entrega el **patrón disperso del Jacobiano**: cada ecuación de la celda i
depende solo de las celdas i − 1, i e i + 1 de su misma variable y de las otras tres variables de la
celda i. Con esto, el estado estacionario con N = 200 se obtiene en menos de 1 s.

### 4.3 Estado estacionario

Se obtiene integrando el problema transiente hasta 4000 s, muy por sobre el tiempo de residencia del
líquido. Esto evita el método de tiro que requiere el problema estacionario en contracorriente, donde
el gas tiene su condición en un extremo y el líquido en el otro.

### 4.4 Protecciones numéricas

- Los términos E_∞ − 1 y E₁ − 1 se acotan inferiormente para evitar divisiones por cero.
- El sumidero de MEA se multiplica por C_B/(C_B + 1 mol/m³). Mientras haya MEA no cambia el resultado,
  pero impide C_B < 0 si la carga se acerca a 0,5, donde el modelo deja de ser válido.

### 4.5 Verificación

En el caso límite de control por la película gaseosa (isotérmico, k_G·a_w constante), el balance de
CO₂ tiene solución exacta:

$$\ln\frac{Y}{Y_{in}} + (Y - Y_{in}) = -\frac{k_G a_w P}{G_I}\, z$$

| N | 25 | 50 | 100 | 200 | 400 |
|---|---|---|---|---|---|
| Error máximo relativo | 10,4 % | 5,99 % | 3,08 % | 1,51 % | 0,68 % |

El orden de convergencia observado es **0,99**, el esperado para *upwind*: la discretización y las
condiciones de borde están correctamente implementadas.

![Verificación analítica](figuras/1_verificacion_analitica.png)

*Figura 1 (`figuras/1_verificacion_analitica.png`). Izquierda: perfil de CO₂ analítico y numérico
con N = 25 y 100. Derecha: error máximo frente al número de celdas, con pendiente 1 como referencia.*

---

## 5. Independencia de grilla

Se resolvió el caso T22 completo con N = 25, 50, 100, 200 y 400 celdas y se compararon tres variables
de salida con la grilla más fina:

- **MEA libre a la salida** (fondo de la columna), que resume el CO₂ absorbido;
- **temperatura máxima del líquido**, que resume el balance de energía;
- **fracción de CO₂ en el gas en z = 2,2 m**, ubicada en el frente de absorción, donde el perfil es
  más empinado y la difusión numérica de *upwind* pesa más.

**Criterio de convergencia:** desviación relativa menor a **2 %** respecto de N = 400 en las tres
variables. Se adopta la grilla más gruesa que lo cumple.

| N | MEA libre a la salida [mol/m³] | T_L máxima [°C] | y_CO₂ en z = 2,2 m [%] | Desviación máxima vs N = 400 | ¿Cumple? | Tiempo [s] |
|---|---|---|---|---|---|---|
| 25 | 357,5 | 47,02 | 4,227 | 15,95 % | No | 0,2 |
| 50 | 355,4 | 47,05 | 3,929 | 7,77 % | No | 0,2 |
| 100 | 354,6 | 47,06 | 3,769 | 3,41 % | No | 0,3 |
| 200 | 354,2 | 47,06 | 3,687 | 1,15 % | **Sí** | 0,5 |
| 400 | 354,0 | 47,06 | 3,645 | — | — | 1,0 |

En todos los casos la variable que limita es la fracción de CO₂ en el frente; la MEA de salida y la
temperatura máxima cambian menos de 0,5 % y 0,05 % desde N = 50.

**Se adopta N = 200** para los perfiles estacionarios: es la grilla más gruesa que cumple el
criterio, con un costo menor a 1 s. El notebook aplica el criterio automáticamente (sección 6.2). Para
el escenario transiente se usa N = 100, porque ahí solo se siguen variables de salida (eficiencia,
MEA y temperatura a la salida), que ya están convergidas con esa grilla. Si se requiriera menos error
en el frente, el paso natural es un esquema de segundo orden con limitador (MUSCL).

![Independencia de grilla](figuras/2_independencia_grilla.png)

*Figura 2 (`figuras/2_independencia_grilla.png`). Desviación relativa de cada variable respecto de
N = 400; la línea punteada marca el criterio de 2 %.*

---

## 6. Cómo ejecutar el código

### Requisitos

| Componente | Versión probada | Mínima recomendada |
|---|---|---|
| Python | 3.13 y 3.14 | 3.10 |
| NumPy | 2.5.3 | 1.24 |
| SciPy | 1.18.1 | 1.10 |
| Matplotlib | 3.11.2 | 3.7 |
| Jupyter | — | cualquiera (Notebook, JupyterLab o VS Code) |

Instalación de las librerías:

```bash
pip install -r requirements.txt
```

### Estructura del repositorio

```
.
├── README.md
├── requirements.txt
├── modelo.ipynb                 # modelo, resolución numérica, cálculos y figuras
├── datos/
│   └── T22_experimental.csv     # datos experimentales de la corrida T22 (validación)
├── figuras/                     # figuras de resultados (se regeneran al ejecutar el notebook)
│   ├── 0_esquema_sistema.png
│   ├── 1_verificacion_analitica.png
│   ├── 2_independencia_grilla.png
│   ├── 3_validacion_T22.png
│   ├── 4_transiente_cambio_carga.png
│   └── 5_mapa_y_z_t.png
└── utilidades/
    └── esquema_sistema.py       # genera el esquema del sistema (Figura 0)
```

### Ejecución

1. Clonar o descargar el repositorio y abrir una terminal en su carpeta raíz.
2. Instalar las librerías con `pip install -r requirements.txt`.
3. Abrir `modelo.ipynb` en Jupyter, JupyterLab o VS Code **desde la carpeta raíz**: las rutas
   `datos/` y `figuras/` son relativas.
4. Ejecutar **todas las celdas en orden, de arriba hacia abajo** (*Run All*). El orden importa: la
   función `crear_parametros` usa funciones definidas en la sección 3, y el caso base `p0` se crea en
   la sección 5.
5. El cálculo completo toma ~10 s. Los resultados numéricos se imprimen bajo las celdas de la
   sección 6, y las figuras 1 a 5 se guardan en `figuras/` (sección 7).

El esquema del sistema (Figura 0) es independiente del modelo. Para regenerarlo:

```bash
python utilidades/esquema_sistema.py figuras/0_esquema_sistema.png
```

### Secciones del notebook

| Sección | Tipo | Contenido |
|---|---|---|
| 1. Importar módulos | Utilidades | Librerías |
| 2. Parámetros de entrada | Funciones | Diccionario `PARAMETROS_BASE` (corrida T22) y función `crear_parametros` |
| 3. Propiedades | Funciones | Correlaciones de propiedades, coeficientes de Onda, factor de mejora y flux N_A |
| 4. Clase `Absorbedor` | Funciones | Grilla, lado derecho del sistema de EDO, Jacobiano y resolución con BDF |
| 5. Configuración y datos | Utilidades | Estilo de figuras, lectura de `datos/T22_experimental.csv` y caso base `p0` |
| 6. Cálculos | Cálculo | 6.1 verificación, 6.2 independencia de grilla, 6.3 validación, 6.4 escenario transiente |
| 7. Resultados | Visualización | Una celda por figura (1 a 5) |

### Funciones principales

| Función o método | Qué hace | Devuelve |
|---|---|---|
| `crear_parametros(base=None, **cambios)` | Arma el diccionario de parámetros a partir del caso base, aplica cambios y calcula los derivados (Y_in, C_B,in, h_L, ε_G) | Diccionario de parámetros |
| `flux_CO2(p, Y, CB, TG, TL)` | Calcula propiedades locales, coeficientes de Onda, factor de mejora y flux interfacial en cada celda | N_A, a_w, h_G, E |
| `Absorbedor(p, N)` | Crea la grilla de N celdas para los parámetros `p` | Objeto del solucionador |
| `Absorbedor.rhs(t, u)` | Lado derecho del sistema de EDO discretizado | du/dt (4N valores) |
| `Absorbedor.resolver(t_final, u0, t_eval)` | Integra en el tiempo con BDF desde la condición inicial (por defecto, partida en frío) | Objeto `solve_ivp` |
| `Absorbedor.estado_estacionario(t_final)` | Integra hasta un tiempo largo y entrega el estado final | Vector de estado estacionario |
| `Absorbedor.separar(u)` | Divide el vector de estado en Y, C_B, T_G y T_L | Cuatro arreglos de largo N |
| `Y_analitico_pelicula_gas(p, z, K)` | Solución exacta del caso de verificación | Y(z) |

### Cómo simular otros casos

Los parámetros se modifican creando una variante con `crear_parametros`, nunca editando el
diccionario directamente (los parámetros derivados quedarían desactualizados):

```python
p1 = crear_parametros(p0, y_in=0.12)               # gas de una central a carbón (12 % CO2)
p2 = crear_parametros(p0, h_L_fijo=0.050)          # otro holdup de líquido
a = Absorbedor(p1, N=200)
u = a.estado_estacionario()
Y, CB, TG, TL = a.separar(u)
```

Un cambio de carga se simula asignando una función a `perturbacion`, como en la sección 6.4:

```python
a = Absorbedor(p0, N=100)
a.perturbacion = lambda t: ({"G_I": 1.2 * p0["G_I"]} if t >= 1800 else {})
sol = a.resolver(5400)
```

---

## 7. Resultados e implicancias físicas

### 7.1 Validación contra la corrida T22

| Variable | Modelo | Experimental [5] | RMSE |
|---|---|---|---|
| Eficiencia de captura | 99,9 % | ~100 % | — |
| MEA libre a la salida | 354 mol/m³ | ~330 mol/m³ | 183 mol/m³ |
| Temperatura máxima del líquido | 47,1 °C | 47 °C | 4,3 °C |
| CO₂ en el gas (perfil completo) | — | — | 1,1 puntos % |

![Validación T22](figuras/3_validacion_T22.png)

*Figura 3 (`figuras/3_validacion_T22.png`). Perfiles estacionarios de CO₂ en el gas, MEA libre y
temperatura del líquido frente a los datos de T22 (`datos/T22_experimental.csv`).*

**Implicancias físicas:**

- **La absorción ocurre casi entera en los primeros ~3 m desde el fondo.** Ahí el gas tiene más CO₂
  y la fuerza impulsora es mayor; la parte alta de la columna funciona como "pulido" y lleva el CO₂ a
  casi cero.
- **El máximo de temperatura está en el fondo** porque ahí se absorbe la mayor parte del CO₂ y se
  libera su calor de reacción. El líquido se calienta ~28 °C. Como la cinética aumenta con la
  temperatura, este calentamiento acelera la reacción justo donde más se necesita.
- **El modelo subpredice el CO₂ en el gas entre z = 1 y 2 m y sobrepredice T_L cerca de z = 1 m**,
  igual que el modelo de Khan et al. [4]. Ambos errores se atribuyen a no modelar la evaporación de
  agua, que en la realidad retira parte del calor de reacción.

**Implicancias para la sustentabilidad:** el modelo reproduce la captura, el consumo de solvente y
el calentamiento de una columna real con un error moderado, por lo que sirve para evaluar cuánta
altura de relleno y cuánto solvente se necesitan para capturar el CO₂ de una fuente dada. El solvente
cargado debe regenerarse con calor, y esa energía es el principal costo de la captura con aminas:
dimensionar bien el caudal de solvente evita gastar energía de más, que a su vez generaría emisiones.

### 7.2 Escenario transiente

Partida en frío y, a los 30 min, aumento de 10 % del flujo de gas (aumento de carga de la fuente).

| Variable a la salida | Antes del paso | Nuevo estado estacionario |
|---|---|---|
| Eficiencia de captura | 99,89 % | 99,73 % |
| MEA libre | 354 mol/m³ | ~95 mol/m³ |
| Temperatura del líquido | 47,1 °C | 49,8 °C |
| Carga máxima del solvente | — | 0,484 |

![Respuesta transiente](figuras/4_transiente_cambio_carga.png)

*Figura 4 (`figuras/4_transiente_cambio_carga.png`). Eficiencia de captura, MEA libre y temperatura
del líquido a la salida durante la partida y el cambio de carga (línea punteada).*

![Mapa del frente de absorción](figuras/5_mapa_y_z_t.png)

*Figura 5 (`figuras/5_mapa_y_z_t.png`). CO₂ en el gas en función de la altura y del tiempo.*

**Implicancias físicas:**

- **La captura casi no cae, pero la columna queda al borde de su capacidad.** La carga del solvente
  llega a 0,484, muy cerca del límite estequiométrico de 0,5: con un aumento mayor de carga, la MEA se
  agotaría y la captura caería bruscamente.
- **La columna tarda ~15 min en adaptarse**, varias veces el tiempo de residencia del líquido.
- **El frente de absorción se desplaza hacia arriba** después del paso (Figura 5): al llegar más CO₂,
  se consume más MEA en el fondo y la zona de absorción activa ocupa más altura de relleno.

**Implicancias para la sustentabilidad:**

- El **margen de solvente** es la variable de diseño crítica para una columna que debe seguir los
  cambios de carga de una central o industria. Operar con poco margen arriesga liberar CO₂ ante un
  aumento de carga; operar con mucho margen obliga a regenerar más solvente y gastar más energía.
- Como la columna se adapta en ~15 min, puede acompañar cambios de carga graduales sin perder
  eficiencia. Los cambios abruptos son los que exigen sobredimensionar el solvente o controlar su
  caudal activamente.

---

## 8. Limitaciones

- La reacción se supone irreversible y sin presión de equilibrio de CO₂: el modelo no es válido para
  cargas cercanas o superiores a 0,5.
- No se modela la evaporación de agua, lo que causa la sobrepredicción local de T_L.
- El holdup de líquido proviene de una correlación ajustada para otro relleno (anillos Pall) [13] y
  se usa fuera de su rango de Reynolds; afecta solo la dinámica, no el estado estacionario.
- No se considera la capacidad térmica del relleno sólido, por lo que la respuesta térmica real sería
  más lenta.
- Algunos parámetros del relleno (a_t, ε) y la difusividad de MEA provienen de tablas y correlaciones
  generales.
- Los datos experimentales de T22 se digitalizaron a mano de las figuras de Khan et al. [4], con una
  precisión aproximada de ±3 % de la escala.

---

## 9. Declaración de uso de inteligencia artificial

<!-- BORRADOR: el grupo debe revisar y ajustar este texto para que refleje con exactitud cómo usó la IA. -->

En este proyecto se utilizó Claude (Anthropic), un asistente de inteligencia artificial, como apoyo
en las siguientes tareas:

- Discusión de la formulación del modelo: extensión del modelo estacionario de Khan et al. [4] a un
  modelo transiente, supuestos y condiciones de borde.
- Implementación del código en Python: discretización con volúmenes finitos, integración con BDF,
  verificación analítica y análisis de independencia de grilla.
- Redacción de comentarios del código y de este README.

Todas las decisiones de modelamiento, los parámetros y los resultados fueron revisados por el grupo.
El código se verificó contra una solución analítica y se validó contra datos experimentales
publicados [5], y las referencias citadas fueron consultadas directamente por el grupo.

---

## 10. Referencias

[1] Datosmacro.com, "Chile – Emisiones de CO₂," 2025. [En línea]. Disponible en:
https://datosmacro.expansion.com/energia-y-medio-ambiente/emisiones-co2/chile

[2] Ministerio del Medio Ambiente, "Chile avanza en la actualización de sus escenarios de emisiones
para orientar la acción climática hacia 2035," mma.gob.cl, 6 oct. 2026.

[3] Ministerio del Medio Ambiente, "Resultados regionales – Sistema Nacional de Inventarios de Gases
de Efecto Invernadero (SNI Chile)." [En línea]. Disponible en:
https://snichile.mma.gob.cl/resultados-regionales/

[4] F. M. Khan, V. Krishnamoorthi y T. Mahmud, "Modelling reactive absorption of CO₂ in packed
columns for post-combustion carbon capture applications," *Chem. Eng. Res. Des.*, vol. 89, no. 9,
pp. 1600–1608, 2011, doi: 10.1016/j.cherd.2010.09.020.

[5] P. Tontiwachwuthikul, A. Meisen y C. J. Lim, "CO₂ absorption by NaOH, monoethanolamine and
2-amino-2-methyl-1-propanol solutions in a packed column," *Chem. Eng. Sci.*, vol. 47, no. 2,
pp. 381–390, 1992.

[6] El Mostrador, "Descarbonización: un plan que dista de ser ejemplar," 17 feb. 2026. [En línea].
Disponible en: https://www.elmostrador.cl/juego-limpio/2026/02/17/descarbonizacion-un-plan-que-dista-de-ser-ejemplar/

[7] H. Hikita, S. Asai, H. Ishikawa y M. Honda, "The kinetics of reactions of carbon dioxide with
monoethanolamine, diethanolamine and triethanolamine by a rapid mixing method," *Chem. Eng. J.*,
vol. 13, pp. 7–12, 1977.

[8] P. V. Danckwerts, *Gas-Liquid Reactions*. Nueva York: McGraw-Hill, 1970.

[9] R. H. Weiland, J. C. Dingman y D. B. Cronin, "Density and viscosity of some partially carbonated
aqueous alkanolamine solutions and their blends," *J. Chem. Eng. Data*, vol. 43, no. 3,
pp. 378–382, 1998.

[10] G. F. Versteeg y W. P. M. van Swaaij, "Solubility and diffusivity of acid gases (CO₂, N₂O) in
aqueous alkanolamine solutions," *J. Chem. Eng. Data*, vol. 33, no. 1, pp. 29–34, 1988.

[11] K. Onda, H. Takeuchi y Y. Okumoto, "Mass transfer coefficients between gas and liquid phases in
packed columns," *J. Chem. Eng. Jpn.*, vol. 1, no. 1, pp. 56–62, 1968, doi: 10.1252/jcej.1.56.

[12] R. M. Wellek, R. J. Brunson y F. H. Law, "Enhancement factors for gas absorption with
second-order irreversible chemical reaction," *Can. J. Chem. Eng.*, vol. 56, pp. 181–186, 1978.

[13] Y. Fu, J. Bao, R. Singh, C. Wang y Z. Xu, "Investigation of countercurrent flow profile and
liquid holdup in random packed column with local CFD data," *Chem. Eng. Sci.*, vol. 221,
p. 115693, 2020, doi: 10.1016/j.ces.2020.115693.

[14] E. D. Snijder, M. J. M. te Riele, G. F. Versteeg y W. P. M. van Swaaij, "Diffusion coefficients
of several aqueous alkanolamine solutions," *J. Chem. Eng. Data*, vol. 38, no. 3, pp. 475–480, 1993.
