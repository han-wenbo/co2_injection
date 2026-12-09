# Presentation guide: the models, the solvers and the safe-injection study

Everything needed to understand the project and to present it in 20 minutes.
All numbers were recomputed with the code in this repository on 2026-12-07.

**What is where.** The models, solvers, validation, animations and the
sequential/parallel comparison are code in this repository. The *largest safe
injection rates* (section 8.4) and the *sensitivity tables* (8.6, 8.8) are not
produced by a script in the repository: they were computed for this guide with
the existing model, using the few lines in appendix A.

Contents

1. [The problem in one minute](#1-the-problem-in-one-minute)
2. [The equation](#2-the-equation)
3. [All parameters](#3-all-parameters)
4. [From the equation to one formula per cell](#4-from-the-equation-to-one-formula-per-cell)
5. [The solvers](#5-the-solvers)
6. [Validation: is the code right?](#6-validation-is-the-code-right)
7. [The simulations](#7-the-simulations)
8. [The safe-injection study](#8-the-safe-injection-study)
9. [1D model vs. 2D model](#9-1d-model-vs-2d-model)
10. [Why and how the 2D model applies to real sites](#10-why-and-how-the-2d-model-applies-to-real-sites)
11. [Sequential vs. parallel](#11-sequential-vs-parallel)
12. [A 20-minute talk, slide by slide](#12-a-20-minute-talk-slide-by-slide)
13. [Questions to expect](#13-questions-to-expect)
14. [Appendix](#appendix-a--how-the-safe-rate-numbers-were-computed)

---

## 1. The problem in one minute

* CO₂ is pumped into a **saline aquifer**: a layer of porous sandstone, here
  1500 m deep and 100 m thick, whose pores are already full of salty water (brine).
* There is no free space. The injected volume only fits because brine and rock
  can be squeezed a tiny bit. So the **pressure rises** at the well and the rise
  spreads outwards.
* Above the aquifer lies the **caprock**, a tight layer that keeps the CO₂ down.
  If the pressure gets too high, the rock **fractures** and the storage leaks.
* **Question of the project:** how does the pressure evolve in space and time,
  does it stay below the fracture limit, and how much CO₂ per year can be
  injected safely?

  A number that shows why pressure, not space, is the limit: 20 years at 1 Mt/yr
  is 28.6 million m³ of CO₂. That is only 0.06 % of the pore volume of our
  50 km × 50 km aquifer, and it still raises the pressure at the well by 2.3 MPa.

---

## 2. The equation

From the project slides (1D):

$$
\phi\, c_t\, \frac{\partial p}{\partial t} = \frac{\partial}{\partial x}\left( \frac{k}{\mu}\, \frac{\partial p}{\partial x} \right) + q
$$

In 2D (map view, seen from above) the flow term gets a second direction:

$$
\phi\, c_t\, \frac{\partial p}{\partial t} = \frac{\partial}{\partial x}\left( \frac{k}{\mu}\, \frac{\partial p}{\partial x} \right) + \frac{\partial}{\partial y}\left( \frac{k}{\mu}\, \frac{\partial p}{\partial y} \right) + q
$$

It is a **volume balance** for every small piece of rock. Each term is
"m³ of fluid per m³ of rock per second" (unit 1/s):

| term | name | plain words |
|---|---|---|
| $\phi c_t\, \partial p/\partial t$ | storage | extra fluid that is being packed into the pores because the pressure rises |
| $\partial_x\big(\frac{k}{\mu}\partial_x p\big)$ | flow | fluid arriving from the neighbouring rock minus fluid leaving (Darcy's law) |
| $q$ | source | fluid pushed in by a well; zero everywhere else |

**Darcy's law** is the physics inside the flow term: fluid moves from high to
low pressure, and the flow per unit area is

$$
u = -\frac{k}{\mu}\, \frac{\partial p}{\partial x} \qquad [\text{m/s}]
$$

Faster through permeable rock (large $k$), slower for a thick fluid (large $\mu$).

**Diffusion form.** For uniform rock, divide by $\phi c_t$:

$$
\frac{\partial p}{\partial t} = D\, \frac{\partial^2 p}{\partial x^2} + \frac{q}{\phi c_t},
\qquad
D = \frac{k}{\phi\, \mu\, c_t} \approx 0.99\ \text{m}^2/\text{s}
$$

This is the heat equation: pressure spreads like heat in a metal bar. After a
time $t$ the pressure signal has reached about $\sqrt{8Dt}$: 16 km after one
year, 71 km after 20 years.

**What the model does not contain.** It is a *single-phase* model: one fluid,
one pressure. It does not track where the CO₂ plume is. The fluid that moves is
almost entirely brine, which is why $\mu$ is the brine viscosity. The CO₂
density is used once, to turn the injected mass into a volume.

---

## 3. All parameters

All values are in `co2sim/parameters.py`; sources and literature ranges for
each are in [parameters.md](parameters.md). They describe a *typical* deep
sandstone aquifer, not one specific site.

### 3.1 Coefficients of the equation

| symbol | name | value | plain words |
|---|---|---|---|
| $p$ | pressure | unknown, in Pa | what we solve for; 1 MPa = 10 bar |
| $\phi$ | porosity | 0.20 | share of the rock that is pore space: 20 % holes, 80 % solid |
| $c_t$ | total compressibility | $10^{-9}$ 1/Pa | how much rock and brine "give" when squeezed: raising the pressure by 1 MPa makes room for 0.1 % more fluid in the pores |
| $k$ | permeability | 100 mD = $9.87\cdot10^{-14}$ m² | how easily fluid passes *through* the rock (sponge: large; brick: small). May vary in space: $k(x)$, $k(x,y)$ |
| $\mu$ | viscosity of the brine | $5\cdot10^{-4}$ Pa·s | how thick the fluid is (water: thin; honey: thick). About half of water at room temperature, because it is about 50 °C underground |
| $q$ | source | 1/s | injected volume per volume of rock per second; comes from the wells |

### 3.2 Wells (the source term)

| symbol | name | value | plain words |
|---|---|---|---|
| $\dot m$ | injection rate | 1 Mt/yr per well = 31.7 kg/s | about the size of the Sleipner project in Norway |
| $\rho_{\mathrm{CO_2}}$ | CO₂ density underground | 700 kg/m³ | at 15 MPa and 50 °C the CO₂ is dense, almost like a liquid |
| $Q = \dot m/\rho_{\mathrm{CO_2}}$ | volume rate | 0.0453 m³/s = 3 911 m³/day | what the model actually uses |
| | injection time | year 0 to year 20 | then the pump is switched off; we simulate 40 years to see the recovery |

### 3.3 Geometry and grid

| symbol | name | 1D | 2D |
|---|---|---|---|
| $L$ | size of the modelled area | 50 km | 50 km × 50 km |
| $H$ | thickness of the aquifer | 100 m | 100 m |
| $W$ | width of the strip | 5 km | – |
| $N$ | number of cells | 251 | 201 × 201 = 40 401 |
| $\Delta x$ ($\Delta y$) | cell size | 199 m | 249 m × 249 m |
| $A$ | area of the face between two cells | $W H = 5\cdot10^{5}$ m² | $\Delta y\, H = 2.49\cdot10^{4}$ m² |
| $V$ | volume of a cell | $9.96\cdot10^{7}$ m³ | $6.19\cdot10^{6}$ m³ |
| $z$ | depth | 1500 m | 1500 m |

The number of cells is odd so that the well sits exactly in the middle cell.

### 3.4 Initial pressure and safety limit

| symbol | name | value | plain words |
|---|---|---|---|
| $\rho_w$ | brine density | 1050 kg/m³ | sets the natural pressure |
| $g$ | gravity | 9.81 m/s² | |
| $p_0 = \rho_w g z$ | natural pressure | 15.45 MPa | weight of the 1500 m column of brine above; the pressure before any injection |
| $G_{\mathrm{frac}}$ | fracture-pressure gradient | 17 kPa/m | the pressure that cracks the rock grows by 17 kPa per metre of depth |
| $p_{\mathrm{frac}} = G_{\mathrm{frac}} z$ | fracture pressure | 25.5 MPa | the rock cracks here |
| $s$ | safety factor | 0.9 | stay below 90 % of the fracture pressure (US EPA rule for CO₂ wells) |
| $p_{\max} = s\, p_{\mathrm{frac}}$ | safety limit | 22.95 MPa | the red line in the plots |
| $\Delta p_{\max} = p_{\max} - p_0$ | allowed rise | 7.50 MPa | how much the pressure may rise above natural |

### 3.5 Quantities of the discrete model (defined in section 4)

| symbol | name | 1D value | 2D value | plain words |
|---|---|---|---|---|
| $\Delta p = p - p_0$ | overpressure | – | – | the pressure rise; this is what the code stores |
| $T$ | transmissibility | $4.95\cdot10^{-7}$ m³/(Pa·s) | $1.97\cdot10^{-8}$ m³/(Pa·s) | m³ per second that cross a face per Pa of pressure difference |
| $S$ | storage coefficient | 0.0199 m³/Pa | $1.24\cdot10^{-3}$ m³/Pa | m³ that must flow into a cell to raise its pressure by 1 Pa |
| $Q_i$ | well term | 0.0453 m³/s in the well cell | same | volume injected into cell $i$ per second |
| $\Delta t$ | time step | 0.14 days (explicit), 18.3 days (implicit) | 0.11 days, 18.3 days | length of one step in time |

### 3.6 Parameters of the scenarios

| scenario | setting |
|---|---|
| sealing fault | $k = 10^{-18}$ m², a hundred thousand times less permeable than the sandstone |
| 1D fault | 5 km to the right of the well, 400 m wide |
| 2D fault | 2 km east of the well, 30 km long, one cell wide (fluid can flow around its ends) |
| 2D channel | two faults over the full height, 4 km apart, the well in the middle |
| 2D heterogeneous | random smooth field: $\log_{10} k$ varies by ±0.5 around 100 mD, patches of about 8 cells (2 km), fixed seed. The field ranges from 0.2 mD to 3 900 mD |
| 2D multi-well | four wells on the corners of a 4 km square, 1 Mt/yr each |
| boundary | *open*: the aquifer continues beyond the edge, pressure stays $p_0$ there. *closed*: the edge is sealed |

---

## 4. From the equation to one formula per cell

The full derivation, step by step, is in [derivation.md](derivation.md). This
section is the short version.

### 4.1 Overpressure

The natural pressure $p_0$ is the same everywhere and never changes, so we
subtract it and solve for the rise $\Delta p = p - p_0$. The equation for
$\Delta p$ is exactly the same, and the start is simply $\Delta p = 0$
everywhere. $p_0$ is added back only for plotting and for the safety check.

### 4.2 Cells (finite volumes)

Cut the aquifer into cells. Each cell stores one number, its overpressure.

```
       face 0       face 1       face 2       face 3
[cell 0]  |  [cell 1]  |  [cell 2]  |  [cell 3]  |  [cell 4]
                             ↑ well
```

Cells talk to each other only through the **faces** between them.

### 4.3 Flow through a face: transmissibility $T$

$$
\text{flow from cell } a \text{ to cell } b = T\, (\Delta p_a - \Delta p_b) \quad [\text{m}^3/\text{s}],
\qquad
T = \frac{k}{\mu}\cdot\frac{A}{d}
$$

$A$ is the area of the face, $d$ the distance between the two cell centres
($\Delta x$). The sign gives the direction: if the neighbour has the higher
pressure, fluid comes in. $T$ is large when the rock is permeable, the fluid is
thin, the face is big and the centres are close.

In 2D there are two kinds of faces:

$$
T^x = \frac{k}{\mu}\cdot\frac{\Delta y\, H}{\Delta x}, \qquad T^y = \frac{k}{\mu}\cdot\frac{\Delta x\, H}{\Delta y}
$$

With square cells both equal $kH/\mu$.

**Harmonic mean.** When two neighbouring cells have different permeabilities,
the face uses

$$
k_{\text{face}} = \frac{2\, k_a\, k_b}{k_a + k_b}
$$

Fluid must pass through both half cells one after the other, so the tighter one
decides. Example: cells with 100 mD and 0.001 mD give 0.002 mD, not 50 mD. This
is what makes a thin fault block the flow.

### 4.4 Storage coefficient $S$

$$
S = \phi \cdot c_t \cdot V
$$

$V$ is the volume of the cell, $\phi V$ the pore space in it, and $c_t$ the
extra fraction that can be squeezed in per Pa. So $S$ is the number of m³ that
must flow into the cell to raise its pressure by 1 Pa. A large cell is like a
wide bucket: the same inflow raises its level less.

### 4.5 The well

A well lies in one cell and adds $Q = \dot m / \rho_{\mathrm{CO_2}}$ m³ per
second to it while the pump runs. All other cells have $Q_i = 0$.

### 4.6 Boundaries

* **Closed:** no face to the outside, so no flow ($T_b = 0$).
* **Open:** the outside has $\Delta p = 0$ and lies half a cell away, so the
  edge cell gets one more face with $T_b = \frac{k}{\mu}\frac{A}{\Delta x/2} = 2T$
  and the inflow $T_b\,(0 - \Delta p_i)$.

### 4.7 One equation per cell

**1D**

$$
S_i\, \frac{d \Delta p_i}{dt} =
T_{i-1/2}\, (\Delta p_{i-1} - \Delta p_i) + T_{i+1/2}\, (\Delta p_{i+1} - \Delta p_i) - T_{b,i}\, \Delta p_i + Q_i(t)
$$

**2D** (cell $(i,j)$, four neighbours)

$$
S_{ij}\, \frac{d \Delta p_{ij}}{dt} =
T^x_{i-1/2,j} (\Delta p_{i-1,j} - \Delta p_{ij}) + T^x_{i+1/2,j} (\Delta p_{i+1,j} - \Delta p_{ij})
+ T^y_{i,j-1/2} (\Delta p_{i,j-1} - \Delta p_{ij}) + T^y_{i,j+1/2} (\Delta p_{i,j+1} - \Delta p_{ij})
- T_{b,ij}\, \Delta p_{ij} + Q_{ij}(t)
$$

In words: *storage × how fast the pressure rises = what flows in from each
neighbour + what the well adds*. The index $i \pm 1/2$ means "the face between
cell $i$ and cell $i \pm 1$".

### 4.8 Matrix form

Put all cell values into one vector $\Delta\mathbf p$:

$$
\mathbf S\, \frac{d \Delta\mathbf p}{dt} = -\mathbf L\, \Delta\mathbf p + \mathbf Q(t)
$$

* $\mathbf S$: diagonal matrix of the storage coefficients.
* $\mathbf L$: the **flow matrix**. Row $i$ has the sum of the cell's face
  transmissibilities on the diagonal and $-T$ in the column of each neighbour.
  $(\mathbf L\, \Delta\mathbf p)_i$ is the net flow *out of* cell $i$.
* $\mathbf L$ is **sparse**: 1D, 251 × 251 with 751 non-zeros (three diagonals);
  2D, 40 401 × 40 401 with 201 201 non-zeros (five diagonals).

### 4.9 Two properties the study relies on

* **Conservation.** Summing all cell equations, every interior face appears
  twice with opposite signs and cancels. With closed boundaries the stored
  volume equals the injected volume exactly. The tests check this.
* **Linearity.** The equation is linear in $\Delta p$ and $Q$. Doubling the
  rate doubles $\Delta p$ everywhere, and the rise caused by several wells is
  the sum of the rises of each well alone (superposition).

---

## 5. The solvers

A solver takes the pressures at time $t_n$ and returns them at $t_{n+1} = t_n + \Delta t$.
All three come from one formula, the $\theta$-method: evaluate the flow as a
mix of old and new pressures with weight $\theta$ on the new ones.

$$
\left( \frac{\mathbf S}{\Delta t} + \theta\, \mathbf L \right) \Delta\mathbf p^{n+1}
= \left( \frac{\mathbf S}{\Delta t} - (1-\theta)\, \mathbf L \right) \Delta\mathbf p^{n} + \theta\, \mathbf Q^{n+1} + (1-\theta)\, \mathbf Q^{n}
$$

| $\theta$ | method | flow computed with | work per step | error in time | stable |
|---|---|---|---|---|---|
| 0 | explicit Euler | old pressures | one pass over the cells | $\propto \Delta t$ | only for small $\Delta t$ |
| 1 | backward (implicit) Euler | new pressures | solve a linear system | $\propto \Delta t$ | always |
| ½ | Crank–Nicolson | average of old and new | solve a linear system | $\propto \Delta t^2$ | always, but can oscillate |

### 5.1 Explicit Euler

$$
\Delta p_i^{\,n+1} = \Delta p_i^{\,n} + \frac{\Delta t}{S_i}
\Big[\, T\,(\Delta p_{i-1}^{\,n} - \Delta p_i^{\,n}) + T\,(\Delta p_{i+1}^{\,n} - \Delta p_i^{\,n}) + Q_i^{\,n} \Big]
$$

In 2D the bracket also has the terms for the cell above and the cell below.

* Superscript $n$ = old value (start of the step), $n+1$ = new value.
* **Every cell reads only old values and writes its own new value.** Like a
  photo: all cells look at the same photo of the start of the step.
* The bracket is the net inflow in m³/s; times $\Delta t$ it is a volume;
  divided by $S$ it is a pressure change.

  Toy example (9 cells, $T = 1$, $S = 1$, $\Delta t = 0.2$, $Q = 10$ in the middle):

```
 end of step 1   0  0  0     0     2.00  0     0     0  0
 end of step 2   0  0  0     0.40  3.20  0.40  0     0  0
 end of step 3   0  0  0.08  0.88  4.08  0.88  0.08  0  0
```

The pressure moves one cell further per step.

**Stability limit.** If $\Delta t$ is too large, a cell gives away so much in
one step that it ends up below its neighbours, overshoots back, and the error
grows without bound. The step is safe when

$$
\Delta t \le \frac{S_i}{\text{sum of the transmissibilities of all faces of cell } i}
\quad\Longrightarrow\quad
\Delta t \le \frac{\Delta x^2}{2D}\ (1\text{D}), \qquad \Delta t \le \frac{\Delta x^2}{4D}\ (2\text{D})
$$

| | limit in the interior | limit of the whole grid (open edges) | steps for 40 years |
|---|---|---|---|
| 1D, 251 cells | 0.233 days | 0.155 days | 104 649 |
| 2D, 201 × 201 | 0.181 days | 0.121 days | 134 217 |

The code uses 0.9 × the limit. Halving the cell size divides the limit by four.

### 5.2 Backward Euler (the default)

The flow is computed with the *new* pressures, which are not known yet. So all
cells must be found together by solving the linear system

$$
\left( \frac{\mathbf S}{\Delta t} + \mathbf L \right) \Delta\mathbf p^{n+1} = \frac{\mathbf S}{\Delta t}\, \Delta\mathbf p^{n} + \mathbf Q^{n+1}
$$

* The matrix on the left never changes. It is **factorised once** (sparse LU,
  `scipy.sparse.linalg.splu`); every step is then only a cheap substitution.
* Stable for any $\Delta t$. We use 0.05 years (18.3 days): 800 steps for 40
  years instead of more than 100 000.

### 5.3 Crank–Nicolson

Same system with $\theta = ½$. More accurate per step (error $\propto \Delta t^2$),
but it can wiggle near the well when the step is large, because the well is
switched on suddenly. That is why the run scripts use backward Euler by default.

### 5.4 The three methods on the same problem

1D, 1001 cells, 5 years, compared with the exact solution (`validate.py`, laptop):

| method | $\Delta t$ | steps | run time | relative error |
|---|---|---|---|---|
| explicit Euler | 0.14 days | 13 003 | 0.072 s | $7\cdot10^{-6}$ |
| backward Euler | 18.3 days | 100 | 0.002 s | $1.3\cdot10^{-3}$ |
| backward Euler | 1.83 days | 1 000 | 0.017 s | $1.4\cdot10^{-4}$ |
| Crank–Nicolson | 18.3 days | 100 | 0.002 s | $2.1\cdot10^{-4}$ |
| Crank–Nicolson | 1.83 days | 1 000 | 0.018 s | $1.6\cdot10^{-5}$ |

Explicit is simple and accurate but needs thousands of tiny steps. Implicit
takes 100 large steps and is already accurate to 0.1 %.

### 5.5 The parallel explicit solver

`co2sim/parallel.py` contains the explicit update written as a loop over the
cells and compiled with Numba, once for one core and once for several cores.
Results are in section 11.

---

## 6. Validation: is the code right?

Two exact solutions exist for a single well in an infinitely large uniform aquifer.

**1D** (line source):

$$
\Delta p(x,t) = \frac{Q\,\mu}{A\,k} \left[ \sqrt{\frac{D t}{\pi}}\; e^{-x^2/(4Dt)} - \frac{|x|}{2}\, \mathrm{erfc}\!\left( \frac{|x|}{2\sqrt{Dt}} \right) \right]
$$

**2D** (Theis 1935, the classic formula of well hydraulics; $r$ = distance from the well, $E_1$ = exponential integral):

$$
\Delta p(r,t) = \frac{Q\,\mu}{4\pi\, k\, H}\; E_1\!\left( \frac{r^2}{4Dt} \right)
$$

| check | result |
|---|---|
| 1D vs. exact, after 1 / 5 / 10 years | relative error $1.3\cdot10^{-3}$ / $2.7\cdot10^{-4}$ / $1.3\cdot10^{-4}$ |
| 2D vs. Theis, 1–15 km from the well, after 1 / 3 years | $9.0\cdot10^{-4}$ / $1.2\cdot10^{-3}$ |
| halve the cell size (800 m → 50 m) | error drops by 4 each time: order 2.00 |
| halve the time step, backward Euler | error drops by 2: order 1.00 |
| halve the time step, Crank–Nicolson | error drops by 4: order 2.00 |
| closed aquifer: stored volume = injected volume | exact for all three methods (test) |
| two wells = sum of each well alone | exact (test) |
| parallel solver = sequential solver | relative difference $5\cdot10^{-14}$ |

28 automatic tests pass (`python -m pytest`). Figures: `results/validation_1d.png`,
`results/validation_2d.png`, `results/convergence.png`.

---

## 7. The simulations

Common settings: 1 Mt/yr per well for 20 years, 40 years simulated, backward
Euler with $\Delta t$ = 0.05 years. `python run_1d.py` and `python run_2d.py`
open a window that animates the pressure while it is being computed, with
sliders for rate, injection time, permeability and porosity.

| scenario | what it shows |
|---|---|
| 1D open | one well in a 50 km strip; pressure leaves through both ends |
| 1D closed | both ends sealed: nothing can leave, the whole strip is pumped up |
| 1D sealing fault | a wall 5 km to the right: the pressure piles up between well and fault |
| 2D single | one well in the centre: circular pressure cone |
| 2D fault | a 30 km wall 2 km east of the well: the cone is squeezed against it and flows around its ends |
| 2D channel | the well between two walls 4 km apart: fluid can only go north or south |
| 2D heterogeneous | realistic patchy rock: the cone is no longer round |
| 2D multi-well | four wells: their cones overlap and add up |

What every run shows: the pressure at the well rises fast at first, then more
slowly; the rise spreads outwards; when the pump stops at year 20 the pressure
falls back towards $p_0$.

---

## 8. The safe-injection study

### 8.1 Where the limit comes from

Slides: [safety_limit_1_derivation.png](safety_limit_1_derivation.png),
[safety_limit_2_check.png](safety_limit_2_check.png).

| step | formula | value |
|---|---|---|
| 1. weight of the rock above (overburden stress) | $\sigma_v = \rho_r\, g\, z$ | 22.6 kPa/m × 1500 m ≈ 33.9 MPa |
| 2. natural pore pressure | $p_0 = \rho_w\, g\, z$ | 1050 × 9.81 × 1500 = 15.45 MPa |
| 3. fracture pressure (Eaton's method, used in the USGS report) | $p_{\mathrm{frac}} = \dfrac{\nu}{1-\nu}(\sigma_v - p_0) + p_0$ | 0.54 × (33.9 − 15.45) + 15.45 ≈ 25.4 MPa |
| 4. the same as a gradient | $G_{\mathrm{frac}} = p_{\mathrm{frac}}/z$ | ≈ 17 kPa/m |
| 5. safety limit | $p_{\max} = s\, G_{\mathrm{frac}}\, z$ | 0.9 × 17 kPa/m × 1500 m = 22.95 MPa |
| 6. allowed rise | $\Delta p_{\max} = p_{\max} - p_0$ | 22.95 − 15.45 = 7.50 MPa |

Symbols: $\rho_r \approx 2300$ kg/m³ rock density; $\nu \approx 0.35$ Poisson's
ratio of the rock (how much it widens sideways when pressed from above);
$s = 0.9$ from the US EPA rule for CO₂ injection wells (40 CFR 146.88(a)).

Steps 1–4 are the justification for the value 17 kPa/m; the code only stores
$G_{\mathrm{frac}}$, $s$, $\rho_w$ and $z$ and computes steps 5 and 6. The
literature range for $G_{\mathrm{frac}}$ is 12.9–22.3 kPa/m, so 17 is a middle
value. The limit is 1.49 × $p_0$; Zhou et al. (2008) use almost the same
criterion (rise ≤ 50 % of $p_0$).

### 8.2 The criterion

The simulation gives one pressure per cell $i$ and time step $n$: $p_i^{\,n} = p_0 + \Delta p_i^{\,n}$.
The injection is **safe** if the pressure stays below the limit in every cell
at every time step:

$$
\max_{i,\,n}\ p_i^{\,n} \le p_{\max}
\quad\Longleftrightarrow\quad
\max_{i,\,n}\ \Delta p_i^{\,n} \le \Delta p_{\max} = 7.50\ \text{MPa}
$$

In the viewer the limit is the red dashed line; if it is exceeded, the title
turns red and the cells above the limit are drawn in red.

### 8.3 From "safe or not" to "how much": the largest safe rate

Because the model is linear (section 4.9), multiplying the rate by a factor
multiplies the pressure rise everywhere by the same factor. So **one**
simulation with rate $Q$ is enough:

$$
Q_{\max} = Q \cdot \frac{\Delta p_{\max}}{\max_{i,\,n} \Delta p_i^{\,n}}
$$

Checked: re-running four scenarios at their $Q_{\max}$ gives a peak pressure of
22.9500 MPa each time, exactly the limit. The formula holds for a fixed
schedule (here 20 years of constant injection) and fixed well positions.

### 8.4 Results

1 Mt/yr per well for 20 years. In every case the peak is in a well cell at the
end of the injection (the last step with the pump on).

| scenario | peak rise | peak pressure | safe at 1 Mt/yr? | limit first exceeded | largest safe rate per well |
|---|---|---|---|---|---|
| 1D open | 5.33 MPa | 20.78 MPa | yes | – | 1.41 Mt/yr |
| 1D closed | 7.61 MPa | 23.06 MPa | **no** | after 19.6 years | 0.99 Mt/yr |
| 1D sealing fault | 9.58 MPa | 25.03 MPa | **no** | after 11.3 years | 0.78 Mt/yr |
| 2D single | 2.30 MPa | 17.75 MPa | yes | – | 3.26 Mt/yr |
| 2D single, closed edges | 2.62 MPa | 18.07 MPa | yes | – | 2.86 Mt/yr |
| 2D fault | 2.98 MPa | 18.43 MPa | yes | – | 2.51 Mt/yr |
| 2D channel | 8.01 MPa | 23.46 MPa | **no** | after 14.5 years | 0.94 Mt/yr |
| 2D heterogeneous | 1.26 MPa | 16.71 MPa | yes | – | 5.96 Mt/yr |
| 2D multi-well (4 wells) | 4.26 MPa | 19.71 MPa | yes | – | 1.76 Mt/yr (7.05 in total) |

**Main message:** the same rate is safe in one geological setting and unsafe in
another. Whether the pressure can escape decides, not the rate alone.

### 8.5 Reading the results

* **A wall doubles what it reflects.** A sealing fault acts like a mirror: the
  pressure that would have crossed it comes back. The 2D fault case equals the
  single well plus a mirror-image well 4 km away: 2.30 + 0.70 = 2.99 MPa
  (simulated: 2.98).
* **Wells add up (superposition).** In the four-well case each well feels its
  own rise plus the rise of the other three at its position:
  2.30 + 2 × 0.70 (two wells 4 km away) + 0.57 (one well 5.7 km away) = 4.26 MPa,
  exactly the simulated peak. Each well may therefore inject only 1.76 instead
  of 3.26 Mt/yr, but the site as a whole takes 7.05 instead of 3.26 Mt/yr.
* **A channel turns 2D into 1D.** Between two walls 4 km apart the fluid can
  only go two ways, as in the 1D model. A 1D strip of width 4 km gives 6.66 MPa;
  the 2D channel gives 8.01 MPa, the extra 1.35 MPa being the crowding of the
  flow right at the well, which 1D cannot see.
* **A closed box fills up.** With sealed edges the average rise is simply
  injected volume ÷ (φ c_t × aquifer volume): 5.7 MPa in the 1D strip
  (5 km × 50 km), 0.57 MPa in the 2D area (50 km × 50 km), which is ten times
  larger. That is why "closed" is fatal in 1D and mild in 2D.
* **Where you drill matters.** In the heterogeneous case the well happens to sit
  in a patch of 320 mD rock (the field's median is 82 mD), so the pressure
  escapes easily and the peak is the lowest of all. A well in a tight patch
  would give the opposite.

### 8.6 What the safe rate depends on

2D single well, open boundary, one parameter changed at a time:

| parameter | values | largest safe rate [Mt/yr] | rule |
|---|---|---|---|
| permeability $k$ | 30 / **100** / 300 mD | 1.03 / **3.26** / 9.78 | about proportional to $k$ |
| thickness $H$ | 50 / **100** / 250 m | 1.63 / **3.26** / 8.16 | proportional to $H$ |
| brine viscosity $\mu$ | **0.5** / 0.8 mPa·s | **3.26** / 2.06 | proportional to $1/\mu$ |
| porosity $\phi$ | 0.10 / **0.20** / 0.30 | 3.26 / **3.26** / 3.29 | almost no effect |
| compressibility $c_t$ | 0.5 / **1** / 2 × 10⁻⁹ 1/Pa | 3.26 / **3.26** / 3.32 | almost no effect |
| injection time | 10 / **20** / 30 years | 3.32 / **3.26** / 3.26 | almost no effect after 10 years |

(bold = default.) The safe rate of an open aquifer is set by $kH/\mu$: how
easily the fluid gets away. Storage ($\phi c_t$) only sets *how fast* the
pressure builds up, not how high it finally gets: in our open 50 km area the
pressure near the well has almost reached a steady state after about 10 years,
in which inflow and outflow balance. In a closed aquifer it is the other way
round: nothing gets away, and $\phi c_t$ × volume decides (section 8.5).

### 8.7 Checks by hand

* **1D, steady state.** Half of $Q$ flows to each end, 25 km away:
  $\Delta p_{\text{well}} = \dfrac{Q \mu L}{4 k A} = 5.73$ MPa. The simulation
  reaches 5.33 MPa after 20 years; the steady state of the discrete model
  (solve $\mathbf L\, \Delta\mathbf p = \mathbf Q$) is exactly 5.73 MPa.
* **2D, steady state** (Thiem's formula, rough): $\Delta p \approx \dfrac{Q\mu}{2\pi k H} \ln\dfrac{R}{r}$
  with $R$ = 25 km (distance to the open edge) and $r$ ≈ 50 m gives 2.27 MPa;
  the simulation gives 2.30 MPa. The formula also shows why the safe rate
  goes with $kH/\mu$.
* **Closed, volume balance:** see 8.5; simulated mean rise 5.70 and 0.57 MPa.

### 8.8 Limits of the study

* **Cell average, not borehole pressure.** The value in a well's cell is the
  average over a 249 m cell, which corresponds to the pressure about 50 m from
  the well. In 2D this value depends on the cell size:

  | cell size | peak rise in the well cell | largest safe rate |
  |---|---|---|
  | 495 m | 2.05 MPa | 3.67 Mt/yr |
  | 249 m (default) | 2.30 MPa | 3.26 Mt/yr |
  | 125 m | 2.55 MPa | 2.94 Mt/yr |

  Each halving adds $\frac{Q\mu}{2\pi kH}\ln 2 = 0.25$ MPa, as the theory of a
  point well predicts. Away from the well the solution does not change (that is
  what the comparison with Theis shows). In 1D the well-cell value does not
  depend on the cell size at all (5.331 MPa from 397 m down to 50 m cells). So
  the 2D rates are "safe for the rock from about 50 m outwards"; the pressure in
  the borehole itself is higher and would need a well model (Peaceman).
* **Single phase.** Near the well the pores contain CO₂, which is about ten
  times less viscous than brine; we use the brine value everywhere.
* **Perfect seals above and below.** No pressure leaks through the caprock.
  This is on the safe side: real caprock lets a little pressure bleed off.
* **Open boundary at 25 km.** The pressure footprint after 20 years (71 km) is
  larger than the domain, so the open edge helps a little: 0.12 MPa (5 %) less
  than in a 100 km domain.
* **Typical values, not a site.** $G_{\mathrm{frac}}$ alone ranges from 12.9 to
  22.3 kPa/m in the literature; with 12.9 kPa/m the allowed rise would be
  1.96 MPa instead of 7.5 MPa, and the safe rate of the single 2D well would
  drop from 3.26 to 0.86 Mt/yr.
* **Not done:** searching for the best well positions.

---

## 9. 1D model vs. 2D model

| | 1D | 2D |
|---|---|---|
| picture | a strip, 50 km long, 5 km wide | a map, 50 km × 50 km, seen from above |
| pressure depends on | $x$, $t$ | $x$, $y$, $t$ |
| neighbours of a cell | 2 | 4 |
| a well is | a wall of injection across the whole 5 km width | a point on the map |
| the fluid can escape | left or right | in every direction |
| unknowns | 251 | 40 401 |
| flow matrix | 3 diagonals | 5 diagonals |
| explicit stability | $\Delta t \le \Delta x^2/(2D)$ | $\Delta t \le \Delta x^2/(4D)$ |
| exact solution | line source ($\mathrm{erfc}$) | Theis ($E_1$) |
| rise at the well grows like | $\sqrt{t}$ | $\ln t$ |
| can represent | open/closed ends, a fault across the strip | several wells anywhere, faults of any length, patchy rock, any outline |
| cost of a 40-year run (implicit, laptop) | 0.007 s | 1.6 s |

**Same rate, different pressure.** Rise in the well cell, 1 Mt/yr:

| time | 1D | 2D |
|---|---|---|
| 1 year | 1.44 MPa | 1.87 MPa |
| 5 years | 3.21 MPa | 2.16 MPa |
| 10 years | 4.37 MPa | 2.26 MPa |
| 20 years (pump stops) | 5.33 MPa | 2.30 MPa |
| 21 years | 3.91 MPa | 0.42 MPa |
| 25 years | 2.29 MPa | 0.14 MPa |
| 40 years | 0.36 MPa | 0.003 MPa |

Rise at the end of the injection, by distance from the well:

| distance | 1D | 2D |
|---|---|---|
| well cell | 5.33 MPa | 2.30 MPa |
| 1 km | 5.10 MPa | 1.20 MPa |
| 5 km | 4.21 MPa | 0.61 MPa |
| 10 km | 3.12 MPa | 0.36 MPa |
| 20 km | 1.04 MPa | 0.10 MPa |

**Why.** In 1D all the fluid must pass through the same cross-section
(5 km × 100 m) for ever, like water in a pipe. In 2D the fluid spreads over a
circle that keeps growing: at distance $r$ it passes through an area
$2\pi r H$, so the further out, the easier. Hence:

* 2D rises much less in the long run and almost stops rising ($\ln t$ instead of $\sqrt{t}$).
* 2D is *sharper*: a narrow peak at the well, low everywhere else. 1D is a
  broad hill: after 20 years the rise is above 1 MPa out to 20 km, in 2D only
  out to 1.5 km.
* 2D recovers much faster after shut-in: one time step later half of the peak
  is gone.
* In the first year 2D is *higher*, because the fluid has to squeeze out of one
  small cell in 2D but starts across the full 5 km width in 1D.

  **When 1D is the right model.** When the geology really is a corridor: the 2D
  channel scenario behaves like the 1D model (section 8.5). 1D is also where we
  validated the method, the convergence orders and the three time-stepping
  schemes, because runs take milliseconds.

  **Consequence for safety.** The largest safe rate is 1.41 Mt/yr in 1D and
  3.26 Mt/yr in 2D for the same rock. Choosing the wrong dimension changes the
  answer by more than a factor of two.

---

## 10. Why and how the 2D model applies to real sites

**Why a map view is the right simplification.**

1. *Aquifers are thin and wide.* 100 m thick, tens of kilometres across: a
   sheet of paper. Across the thickness the pressure evens out quickly
   ($H^2/D \approx 3$ hours with our values; longer if the rock is tighter in
   the vertical direction, but still far from years), sideways it takes years.
   So one pressure value per map position is enough; the third dimension adds
   almost nothing for the pressure.
2. *Wells are points on a map.* Only 2D gives the pressure cone around a well
   and its slow, logarithmic growth. This is the same physics as the Theis
   solution, the standard tool of well hydraulics, and our code reproduces it
   to 0.1 %.
3. *The things that decide safety are map features.* Where the wells are, where
   the faults run and how long they are, where the rock is tight, where the
   aquifer ends. Section 8 showed these change the safe rate from 0.9 to
   6 Mt/yr. None of them can be described in 1D.
4. *Far from the well a single-phase model is appropriate*: the pores there
   hold only brine. Zhou & Birkholzer (2011) estimate the size of the pressure
   build-up of large storage projects with the same diffusion picture
   (diffusivity $D$, footprint $\sqrt{8Dt}$).

   **How it would be used for a real site.** The code already takes these inputs:

| real data | where it goes |
|---|---|
| permeability map from wells and seismic surveys | `permeability`: an array $k(x,y)$, one value per cell |
| mapped faults | cells with $k = 10^{-18}$ m² (`add_fault_2d`) |
| planned wells: positions, rates, start and stop years | list of `Well` objects |
| is the formation connected to a larger aquifer or sealed? | `boundary="open"` or `"closed"` |
| depth, thickness, porosity, fluid properties, fracture gradient | `AquiferParameters` |

and answers the questions a site screening asks:

* Does the pressure stay below the fracture limit everywhere, for the whole project?
* What is the largest safe rate? (one run, by linearity)
* How many wells, and how far apart? (superposition: each well's map is computed once and added)
* How far does the pressure rise reach, e.g. to another operator's site or to an old well?
* How long until the pressure is back to normal after shut-in?

**What a real study would add.** Thickness and depth that vary over the map; a
well model for the borehole pressure; the CO₂ plume near the well (two-phase
flow); slow leakage through the caprock; uncertainty of the rock data. Our
model is the first, fast screening step, not the final design tool.

---

## 11. Sequential vs. parallel

**What can run in parallel.** In an explicit step every cell reads old values
and writes only its own new value. Cells do not depend on each other within a
step, so different cores can update different rows at the same time and the
result is identical. The time steps stay one after the other. The implicit
methods are not parallelised: they solve one system for all cells together.

**How.** `co2sim/parallel.py`: the update as a loop over the cells, compiled by
Numba twice from the same function, once for one core and once with `prange`
(the cores share the rows).

**Machine.** One node of the iris cluster: 2 × Intel Xeon Gold 6132 = 28 cores.

**The real simulation** (2D, 201 × 201, 30 years), run time in seconds:

| solver | cores | run time [s] |
|---|---|---|
| explicit, NumPy | 1 | 38.0 |
| explicit, compiled loop | 1 | 15.5 |
| explicit, parallel | 1 | 9.3 |
| explicit, parallel | 2 | 4.0 |
| explicit, parallel | 4 | 2.1 |
| explicit, parallel | 16 | 1.6 |
| implicit (backward Euler) | 1 | 3.9 |

**Speed-up of one step on the iris node** (compared with the fastest one-core run):

| grid | 2 cores | 4 | 8 | 16 | 28 |
|---|---|---|---|---|---|
| 201 × 201 | 2.5 | 4.5 | 6.0 | 5.9 | 4.3 |
| 801 × 801 | 1.9 | 3.8 | 8.4 | 16.0 | 22.1 |
| 3201 × 3201 | 1.9 | 2.4 | 3.6 | 5.3 | 5.3 |

**What it says.**

* Same pressures as the sequential solver (difference $5\cdot10^{-14}$).
* Tiny problems get slower: with 251 cells a step takes 2 µs on one core; the
  parallel step takes 5–17 µs, because starting the threads costs a fixed time.
* Medium grids scale best: 22× on 28 cores.
* Very large grids stop near 5×; the likely reason is that all cores share the
  same memory connection (not verified).
* The method matters as much as the cores: the implicit solver on one core
  (3.9 s) is as fast as the explicit one on two cores (4.0 s).

  Full tables and the figure: README, section "Sequential vs. parallel";
  `results/benchmark_iris.png`.

---

## 12. A 20-minute talk, slide by slide

| # | slide | time | show | say |
|---|---|---|---|---|
| 1 | The problem | 1.5 min | sketch: well, aquifer, caprock | Pores are full; injecting raises the pressure; too much pressure cracks the caprock. Question: how high, how far, how much is safe? |
| 2 | The equation | 2 min | PDE with the three terms coloured | It is a volume balance: stored = flowed in + injected. Darcy's law. It is a diffusion equation with $D \approx 1$ m²/s. |
| 3 | Realistic parameters | 1.5 min | table of 3.1–3.4 | Typical sandstone, values from the USGS report and Zhou et al.; 1 Mt/yr is the Sleipner scale; limit = 90 % of fracture pressure = 22.95 MPa. |
| 4 | Discretisation | 2.5 min | cells and faces; $T$, $S$; the update formula | Each cell stores one number. Flow through a face = $T$ × pressure difference. Pressure change = net inflow ÷ $S$. Harmonic mean for faults. |
| 5 | Time stepping | 2 min | table of section 5; stability formula | Explicit: simple, but $\Delta t \le \Delta x^2/2D$ → 100 000 steps. Implicit: one linear system per step, factorised once → 800 steps. |
| 6 | Validation | 1 min | `validation_1d.png`, `convergence.png` | Matches the exact solutions to 0.1 %; error falls with $\Delta x^2$ as theory says. |
| 7 | 1D results | 1.5 min | live `python run_1d.py`; switch to closed, then fault | Open is safe, closed and fault are not: same rate, different outcome. |
| 8 | 2D model | 2 min | live `python run_2d.py --scenario channel`, then multi-well | Four neighbours instead of two. Wells are points, faults are lines, rock can be patchy. |
| 9 | 1D vs. 2D | 1.5 min | the two tables of section 9 | 2D spreads in all directions: lower, sharper, $\ln t$ instead of $\sqrt t$. The channel shows when 1D is right. |
| 10 | Safe injection | 2.5 min | limit derivation; table 8.4 | Linear model → one run gives the largest safe rate. 0.8 to 6 Mt/yr depending on the geology. Wells add up. |
| 11 | Sequential vs. parallel | 1.5 min | `benchmark_iris.png` | Explicit step is independent per cell → `prange`. 22× on 28 cores for medium grids; small grids slower; the method matters as much as the cores. |
| 12 | Limits and conclusion | 0.5 min | three bullets | Single phase, cell-average pressure, typical values. Geology decides whether an injection is safe. |

Total: 20 minutes. If time is short, shorten slides 6 and 11, not 9 and 10.

Before the talk: open the two viewer windows in advance (they start paused);
the first parallel run compiles for a few seconds, so do not time it live.

---

## 13. Questions to expect

**Where is the CO₂ in the model?** Nowhere explicitly. We model the pressure of
the fluid in the pores, which is almost all brine. The CO₂ enters as an
injected volume. Tracking the plume needs a two-phase model.

**Why finite volumes?** Each face flow is added to one cell and subtracted from
its neighbour, so no fluid is lost or created; and rock that changes from cell
to cell is handled naturally by the face transmissibility.

**Why the harmonic mean?** Two half cells in a row act like two resistors in
series: the larger resistance dominates.

**Why is the explicit time step so small?** In one step a cell can only talk to
its direct neighbours. If the step is longer than the time pressure needs to
cross a cell ($\Delta x^2/2D$), the update overshoots and the errors grow.

**Why is backward Euler stable?** The new pressures are a weighted average
that includes the new neighbours; nothing can overshoot, whatever the step.

**Why not always Crank–Nicolson, if it is more accurate?** With large steps it
oscillates near a well that is switched on suddenly.

**Why did you not parallelise the implicit solver?** It solves one coupled
system; the factorisation and substitution are not a simple independent loop.
Parallel sparse solvers exist but are a different project.

**Why does porosity hardly change the safe rate?** In an open aquifer the
pressure near the well approaches a steady state that depends on $kH/\mu$.
Porosity and compressibility only set how fast it gets there. In a closed
aquifer they decide everything.

**Does the safe rate depend on the grid?** In 1D no. In 2D the well-cell value
rises by 0.25 MPa per halving of the cell size, because a point well has a
logarithmic peak; the pressure away from the well does not change. Section 8.8.

**Why 90 %?** It is the US EPA rule for CO₂ injection wells.

**Why is the speed-up more than the number of cores in places, and only 5× on
large grids?** Likely cache and memory effects: each core brings its own
cache, and all cores share one memory connection. We did not verify this.

**Is the linear scaling exact?** For this model yes, we re-ran at $Q_{\max}$
and hit the limit to four decimals. It would no longer hold if permeability
depended on pressure.

---

## Appendix A – How the safe-rate numbers were computed

Run from the project folder. It uses only existing code; change the settings
for the other scenarios.

```python
import numpy as np
import run_2d
from co2sim.parameters import MPA

model, solver, end_time = run_2d.build_simulation(run_2d.Settings(scenario="channel", rate=1.0))
allowed_rise = model.params.max_safe_pressure - model.params.initial_pressure   # 7.5 MPa

overpressure, peak = np.zeros(model.shape), 0.0
for step in range(round(end_time / solver.dt)):
    overpressure = solver.step(overpressure, step * solver.dt)
    peak = max(peak, overpressure.max())        # largest rise in any cell at any time step

print(f"peak rise {peak / MPA:.2f} MPa -> largest safe rate {1.0 * allowed_rise / peak:.2f} Mt/yr")
# peak rise 8.01 MPa -> largest safe rate 0.94 Mt/yr
```

## Appendix B – Glossary

| term | meaning |
|---|---|
| aquifer | layer of porous rock filled with water |
| brine | salty water in the pores |
| caprock | tight layer on top that keeps the CO₂ down |
| overpressure $\Delta p$ | pressure above the natural pressure $p_0$ |
| Darcy's law | flow is proportional to the pressure difference |
| transmissibility $T$ | flow through a face per unit of pressure difference |
| storage coefficient $S$ | volume a cell takes up per unit of pressure rise |
| diffusivity $D$ | how fast pressure spreads, $k/(\phi\mu c_t)$ |
| finite-volume method | cut the domain into cells and balance what flows in and out of each |
| explicit / implicit | flow computed with the old / the new pressures |
| stability limit | largest time step for which the explicit method does not blow up |
| sparse matrix | matrix that is almost all zeros; only the non-zeros are stored |
| LU factorisation | splitting a matrix once so that every later solve is cheap |
| superposition | the effect of several wells is the sum of the effects of each |
| sealing fault | thin wall of almost impermeable rock |
| speed-up | one-core time ÷ time on $n$ cores |
