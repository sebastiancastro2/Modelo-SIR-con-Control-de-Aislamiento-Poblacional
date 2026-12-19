# Modelo SIR con control de aislamiento poblacional

Proyecto del curso **MA4703 Control Óptimo: Teoría y Laboratorio** (FCFM, Universidad de Chile, primavera 2026).

En el contexto de la pandemia de COVID-19 se estudia el aislamiento poblacional como medida no farmacéutica para controlar un brote. Calibramos un modelo SIR con datos de 2020 de la Región Metropolitana y formulamos problemas de control óptimo para decidir **cuánto aislar y cuándo**. Los problemas se resuelven con el principio del máximo de Pontryagin (método directo y shooting) y con la ecuación de Hamilton-Jacobi-Bellman.

📄 [Informe del proyecto (PDF)](documentos/informe.pdf) · 🖼️ [Póster (alta resolución)](documentos/poster.jpg)

<p align="center"><a href="documentos/poster.jpg"><img src="figuras/poster_vista_previa.jpg" width="600"></a></p>

## Modelo

Con $S$ e $I$ como proporciones de susceptibles e infectados, y $u(t) \in [0,1]$ como la fracción en que el aislamiento reduce los contactos:

$$
\begin{aligned}
\dot S &= -(1-u)\,\beta S I, \\
\dot I &= (1-u)\,\beta S I - \gamma I,
\end{aligned}
\qquad R_e(t) = (1-u(t))\,\frac{\beta}{\gamma}\,S(t).
$$

Se estudian tres funcionales de costo con horizonte $T = 365$ días:

| | Funcional | Idea |
|---|---|---|
| $J_1$ | $\displaystyle\int_0^T \big(I + u^2\big)\,dt$ | Infectados vs. costo del aislamiento |
| $J_2$ | $\displaystyle\int_0^T \big(I + 0.1\,u^2 + 100\,v^2\big)\,dt,\quad v = \dot u,\ \lvert v\rvert \le 0.05$ | El aislamiento no puede cambiar bruscamente |
| $J_3$ | $\displaystyle\int_0^T \big(I + u^2 + 1000\max(I - 0.1,\,0)^2\big)\,dt$ | Penaliza superar $I_{max} = 0.1$ |

## Contenido

Todo el trabajo está en [`proyecto_aislamiento_poblacional.ipynb`](proyecto_aislamiento_poblacional.ipynb):

1. **Dinámica del SIR**: simulación sin control y verificación numérica de resultados teóricos (tamaño final de la epidemia, pico de infectados, relación $R_e \approx 1 + r/\gamma$ con la tasa de crecimiento $r$).
2. **Datos de Chile**: construcción de $I(t)$ a partir de los casos acumulados, calibración de $\beta$ e $I_0$ por mínimos cuadrados en escala logarítmica (Optim.jl) y comparación de estrategias de aislamiento: constante, por tramos y bang-bang con umbrales.
3. **Control óptimo vía PMP** para $J_1$, $J_2$ y $J_3$, cada uno resuelto de dos maneras:
   - método directo (colocación + Ipopt) con [OptimalControl.jl](https://github.com/control-toolbox/OptimalControl.jl);
   - método de shooting indirecto: sistema estado-coestado obtenido con PMP y resolución de $p(T) = 0$ con NonlinearSolve.jl.
4. **HJB**: esquema upwind en diferencias finitas sobre $(S, \ln I)$ para la función valor de $J_1$, extracción del control en lazo cerrado $u^*(t,S,I)$ y comparación con el método directo.

## Resultados principales

**Calibración.** Con $\gamma = 1/14$ y datos hasta el 10 de junio de 2020 se obtiene $\beta \approx 0.134$, $R_0 \approx 1.88$ e $I_0 \approx 2.7 \times 10^{-4}$. Después de la ventana de calibración, los datos se separan del escenario sin aislamiento.

<p align="center"><img src="figuras/calibracion_region_metropolitana.png" width="550"></p>

**Estrategias simples** (300 días, parámetros calibrados):

| Estrategia | Pico de $I$ | Día del pico | Contagiados en total |
|---|---|---|---|
| Sin aislamiento | 0.132 | 126 | 75.9 % |
| $u = 0.2$ | 0.063 | 196 | 56.3 % |
| $u = 0.4$ | 0.003 | — | 3.0 % |
| Aislamiento solo entre los días 30 y 90 ($u = 0.6$) | 0.129 | 204 | 75.0 % |
| Bang-bang con umbrales | 0.066 | 94 | 63.1 % |

Un aislamiento temporal solo atrasa el brote: al levantarlo quedan casi todos los susceptibles.

<p align="center"><img src="figuras/escenarios_aislamiento.png" width="600"></p>

**Control óptimo.** El método directo y el shooting convergen al mismo costo óptimo:

| | $J^*$ directo | $J^*$ shooting | $u$ máximo | Resultado |
|---|---|---|---|---|
| $J_1$ | 10.4750 | 10.4747 | ≈ 0.055 | Control débil: el pico de $I$ baja de 0.132 a 0.119 y los contagiados acumulados de 75.9 % a 73.5 % |
| $J_2$ | 6.7087 | 6.7087 | ≈ 0.46 | Mantiene $R_e \approx 1$ entre los días ~100 y 200 y deja menos de 10 % de contagiados al día 365, pero $R_e(T) \approx 1.38$: la epidemia se pospone más allá del horizonte |
| $J_3$ | 10.6761 | 10.6761 | ≈ 0.136 | El pico de infectados queda en 0.101, justo sobre $I_{max} = 0.1$; acumulado de 71.7 % |

<p align="center"><img src="figuras/control_optimo_suavizado.png" width="650"><br><em>Solución para J₂: aislamiento óptimo, infectados y número reproductivo efectivo.</em></p>

**HJB.** El control en lazo cerrado obtenido de la función valor reproduce el resultado del método directo: el costo simulado es $J = 10.4755$, frente a $J^* = 10.4750$, y la aproximación de la función valor da $V(0, S_0, I_0) \approx 10.568$.

<p align="center"><img src="figuras/hjb_control_feedback.png" width="650"><br><em>Control óptimo en lazo cerrado u*(S, I) en distintos tiempos y trayectoria óptima (blanco).</em></p>

## Estructura

```
├── proyecto_aislamiento_poblacional.ipynb   # notebook con todo el desarrollo
├── documentos/
│   ├── informe.pdf                          # informe del proyecto
│   └── poster.jpg                           # póster científico
├── datos/
│   └── Covid-19.csv                         # casos confirmados acumulados por comuna
├── figuras/                                 # figuras y vista previa del póster para este README
└── Project.toml                             # dependencias de Julia
```

## Cómo ejecutarlo

Requiere Julia ≥ 1.10 (se desarrolló con Julia 1.12) y Jupyter con el kernel [IJulia](https://github.com/JuliaLang/IJulia.jl).

```bash
git clone https://github.com/sebastiancastro2/Modelo-SIR-con-Control-de-Aislamiento-Poblacional.git
cd Modelo-SIR-con-Control-de-Aislamiento-Poblacional
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Luego abre el notebook desde la carpeta del repositorio. La primera celda activa el entorno del proyecto. La resolución de HJB tarda unos 3 minutos.

## Datos

Casos confirmados acumulados por comuna, publicados por el Ministerio de Ciencia, Tecnología, Conocimiento e Innovación de Chile ([Datos-COVID19](https://github.com/MinCiencia/Datos-COVID19), producto 1).

## Autores

- Sebastián Castro
- María José Ganora
