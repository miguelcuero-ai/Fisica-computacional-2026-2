# Proyecto Final — Transiciones de fase y atascos fantasma en el flujo vehicular

Simulación del **autómata celular de Nagel-Schreckenberg (NaSch)** en una vía circular para estudiar la transición entre flujo libre y flujo congestionado: densidad crítica, diagrama fundamental (flujo *J* frente a densidad *ρ*), fluctuaciones del flujo y propagación de atascos fantasma.

- **Núcleo numérico propio en Fortran 90** (`src/nasch.f90`), compilado con **F2PY** y llamado desde Python.
- **Python** (NumPy y Matplotlib) para condiciones iniciales, barridos, gráficas y verificación.
- **Autor:** Miguel Dair Cuero Palomeque (202421947). Curso de Física.

## Estructura de la carpeta

```
Proyecto_Final/
├── README.md              este archivo
├── src/
│   └── nasch.f90          núcleo en Fortran: reglas de NaSch, medición de J y Var(J)
├── nasch_py.py            interfaz en Python hacia el núcleo (condiciones iniciales, simulate, spacetime)
├── verify.py              pruebas PASS/FAIL del enunciado
├── figuras.py             reproduce TODAS las figuras del informe y la tabla de resultados
├── figuras/               figuras generadas por figuras.py (PNG)
├── notebook/              versión interactiva para Google Colab (opcional)
└── informe/
    ├── informe.tex        fuente del informe en LaTeX
    └── informe.pdf        informe compilado
```

## Requisitos

| Herramienta | Para qué | Notas |
|---|---|---|
| Python ≥ 3.9 | todo el código en Python | |
| NumPy, Matplotlib | cálculo y gráficas | `pip install numpy matplotlib` |
| `gfortran` | compilar el núcleo | Linux: `sudo apt install gfortran`; macOS: `brew install gcc` |
| `meson`, `ninja` | los necesita F2PY con Python ≥ 3.12 | `pip install meson ninja` |
| LaTeX (pdfLaTeX, paquete `babel` en español) | solo para recompilar el informe | opcional |

Funciona en Linux, macOS y Google Colab. En Windows se recomienda WSL o Colab.

## Cómo compilar

Desde la carpeta `Proyecto_Final/`:

```bash
python -m numpy.f2py -c src/nasch.f90 -m nasch_f
```

Esto genera en la carpeta actual una librería `nasch_f.cpython-<versión>-<plataforma>.so` (en Windows, `.pyd`) que importa `nasch_py.py`. Hay que **recompilar cada vez que se modifique `src/nasch.f90`**. Si se usa Colab y se reinicia el entorno, hay que compilar de nuevo.

## Cómo ejecutar

Todos los comandos se ejecutan desde `Proyecto_Final/`, después de compilar.

**1. Verificación (PASS/FAIL).** Tarda unos segundos.

```bash
python verify.py
```

Debe terminar con `Resultado: 11 de 11 PASS`. El código de salida es 0 si todas las pruebas pasan y 1 si alguna falla. Las pruebas son:

| # | Prueba | Qué comprueba |
|---|---|---|
| 1 | Librería | `nasch_f` compilada, más reciente que el `.f90` y cargada desde esta carpeta |
| 2 | Conservación de la masa | *N* constante y vehículos dentro de la vía |
| 3 | Exclusión | ninguna celda con dos vehículos (*xᵢ ≠ xⱼ*) |
| 4 | Velocidades válidas | 0 ≤ *v* ≤ *v*max, incluso con *p* = 1 (Regla 3 con *v* = 0) |
| 5 | Pasos a mano | tres pasos calculados a mano (frontera periódica, frenado, Regla 3) |
| 6 | Chequeo interno de Fortran | `run` con verificación en cada paso |
| 7 | Límite determinista | *p* = 0: error máximo \|*J*num − *J*teo\| < 10⁻³ |
| 8 | Densidad crítica | el máximo de *J* (*p* = 0) cae cerca de 1/(*v*max+1) |
| 9 | Capacidad destruida | con *p* > 0, *J*max < *v*max/(*v*max+1) y decrece al subir *p* |
| 10 | Transición | Var(*J*) tiene un pico interior para cada *p* > 0 |
| 11 | Atascos fantasma | mismo *ρ* < *ρ*c: sin ruido no hay vehículos detenidos, con ruido sí |

**2. Figuras del informe.** Tarda unos minutos.

```bash
python figuras.py
```

Guarda en `figuras/` las cinco figuras del informe y escribe en pantalla el error del límite determinista, los valores de la convergencia de red y la tabla de densidad crítica y pérdida de capacidad. Con `python figuras.py --rapido` se hace una prueba breve con menos puntos y réplicas (esas figuras **no** son las del informe).

| Archivo | Contenido | Figura del informe |
|---|---|---|
| `fig1_limite_p0.png` | *J*(*ρ*) para *p* = 0 frente a la solución analítica | 1 |
| `fig2_diagrama_fundamental.png` | *J*(*ρ*) para *p* = 0, 0.1, 0.3 y 0.5 | 2 |
| `fig3_varianza.png` | Var(*J*) frente a *ρ* | 3 |
| `fig4_convergencia.png` | *J* frente a la longitud *L* de la vía | 4 |
| `fig5_espaciotiempo.png` | diagramas espacio-tiempo con *p* = 0 y *p* = 0.3 | 5 |

**3. Informe.** Se compila con pdfLaTeX; las figuras se leen de `figuras/`.

```bash
cd informe
pdflatex informe.tex
pdflatex informe.tex      # segunda pasada para las referencias cruzadas
```

**4. Google Colab (opcional).** En una celda:

```python
!git clone https://github.com/<usuario>/<repositorio>.git
%cd <repositorio>/Proyecto_Final
!pip -q install meson ninja
!python -m numpy.f2py -c src/nasch.f90 -m nasch_f 2>&1 | tail -n 3
!python verify.py
!python figuras.py
```

La versión interactiva con texto explicativo en cada celda está en `notebook/`.

## Descripción de cada archivo

| Archivo | Descripción |
|---|---|
| `src/nasch.f90` | Módulo `nasch` con tres rutinas. `set_seed` fija la semilla del generador aleatorio. `step` aplica un paso de tiempo: calcula todos los huecos con las posiciones del instante *t* y luego las cuatro reglas (actualización paralela). `run` evoluciona el sistema, descarta el transitorio y mide *J* medio y Var(*J*) en el estado estacionario; con `chk = 1` verifica en cada paso que no haya colisiones ni velocidades inválidas. |
| `nasch_py.py` | Funciones en Python: `init_config` (condiciones iniciales uniformes), `paso` (un paso en Fortran), `simulate` (simulación completa; devuelve ρ, *J*, Var(*J*) y el indicador de verificación), `spacetime` (matriz espacio-tiempo) y `J_teorico` (flujo analítico para *p* = 0). |
| `verify.py` | Ejecuta las 11 pruebas PASS/FAIL descritas arriba. |
| `figuras.py` | Reproduce las cinco figuras del informe y la tabla de resultados. |
| `informe/informe.tex` | Fuente del informe (artículo corto en LaTeX). |

## Modelo y parámetros

Vía circular de *L* celdas con frontera periódica. Cada vehículo *i* tiene posición *xᵢ* y velocidad entera *vᵢ* ∈ {0, …, *v*max}. Con δ*xᵢ* = (*x*ᵢ₊₁ − *xᵢ*) mod *L* (el hueco real es δ*xᵢ* − 1), cada paso aplica en paralelo:

1. **Aceleración:** *v* ← min(*v* + 1, *v*max)
2. **Frenado de seguridad:** *v* ← min(*v*, δ*x* − 1)
3. **Factor humano:** *v* ← max(*v* − δ*v*, 0), con δ*v* = 1 con probabilidad *p*
4. **Movimiento:** *x* ← (*x* + *v*) mod *L*

Parámetros por defecto: *v*max = 5, *L* = 1000, *p* ∈ {0, 0.1, 0.3, 0.5}. Todas las magnitudes son adimensionales: posición en celdas, tiempo en pasos, densidad en vehículos/celda y flujo en vehículos/paso. Para *p* = 0 el flujo analítico es *J* = *ρ v*max si *ρ* ≤ *ρ*c y *J* = 1 − *ρ* si *ρ* > *ρ*c, con *ρ*c = 1/(*v*max + 1). Los parámetros de cada cálculo (*T*trans, *T*meas, réplicas, mallas) están al inicio de `figuras.py` y en la Tabla 1 del informe.

## Notas técnicas

- **Reproducibilidad:** las simulaciones usan semillas fijas (`seed` en `simulate`). El generador de números aleatorios de Fortran es el del compilador, así que los números pueden diferir ligeramente entre versiones de `gfortran`; las conclusiones no cambian.
- **`int32`:** F2PY exige que `x` y `v` sean `int32` para modificarlos en sitio, por eso `init_config` los convierte.
- **Nombre `chk`:** el argumento de verificación de `run` no puede llamarse `check` porque es palabra reservada de F2PY.
- **Correcciones al enunciado:** la Regla 2 usa `min` (con `max` habría colisiones), la Regla 3 usa `max(v − δv, 0)` para evitar velocidades negativas, y el hueco real es δ*x* − 1 calculado módulo *L*.

## Referencias principales

- K. Nagel y M. Schreckenberg, *A cellular automaton model for freeway traffic*, J. Phys. I France **2**, 2221 (1992).
- A. Schadschneider y M. Schreckenberg, *Cellular automaton models and traffic flow*, J. Phys. A: Math. Gen. **26**, L679 (1993).
- A. Schadschneider, *Statistical mechanics of traffic flow*, Physica A **285**, 101 (2000).

La lista completa está en el informe.
