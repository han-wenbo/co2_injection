# Sequential model

```
       face 0       face 1       face 2       face 3
[cell 0]  |  [cell 1]  |  [cell 2]  |  [cell 3]  |  [cell 4]
                             ↑ well
```

* The place where CO2 is injected is cut into cells; time is divided into discrete slots.
* In every slot a certain amount of CO2 is injected into the centre cell, cell 2, and then spreads to both sides.
* CO2 flows from where the pressure is high to where it is low. Because CO2 is only ever injected into cell 2, the CO2 always spreads from it to both sides.
* What I want: the pressure of every cell at every moment.

## Amount of CO2 that spreads between two cells

The amount that spreads is determined by the pressure difference and the transmissibility $T$. $T$ describes how much CO2 flows from the high-pressure cell to the low-pressure cell per unit of time when the pressure difference is 1 unit.

$$
T = \frac{k}{\mu}\cdot\frac{A}{\Delta x}
$$

```
    ← Δx →
  ┌───────┬───────┬───────┐
  │ cell 0│ cell 1│ cell 2│
  └───────┴───────┴───────┘
          ↑
    the face between two cells; its area is A
```

$k$: permeability, how easily water passes through the rock.

* Like a sponge: large, connected holes, $k$ is large, fluid passes through easily
* Like a brick: small or unconnected holes, $k$ is small, fluid can hardly pass through
* In the program it is 100 mD (millidarcy), a fairly permeable sandstone

$\mu$: viscosity, how thick the fluid is.

* Water is thin: $\mu$ is small, it flows easily
* Honey is thick: $\mu$ is large, it flows slowly
* In the program it is $5\times10^{-4}\ \text{Pa}\cdot\text{s}$ (the value for brine), about half that of water at room temperature (it is hot underground, so the brine is thinner)

So, let the length of a time slot be $\Delta t$ and write $p_i$ for the pressure of cell $i$.

$$
\underbrace{T\,(p_1 - p_{2})}_{\text{how much flows per second, m}^3/\text{s}} \times\ \Delta t
$$

is the amount of CO2 that flows from cell 2 to cell 1 in one slot.

## Pressure change

The pressure gained or lost in this slot is determined by two things:

* how much CO2 has to flow in to raise the pressure by 1 MPa, written $S$
* how much CO2 flowed in, written $F$

So:

$$
p_i^{new} = p_i + \frac{F}{S}
$$

Consider $F$ for cell 1: the pressure of cell 0 is lower than its own and the pressure of cell 2 is higher, so both the inflow and the outflow of this slot count; $F$ is their difference.

$$
F = \Delta t \left[ T\,(p_{i-1}^{n} - p_{i}^{n}) + T\,(p_{i+1}^{n} - p_{i}^{n}) \right]
$$

### S: storage coefficient

$$
S = \underbrace{\text{cell volume}}_{\text{the whole block of rock}} \times \underbrace{\phi}_{\text{the share that is pore space}} \times \underbrace{c_t}_{\text{extra fraction that can be squeezed in per 1 Pa}}
$$

$\phi = 0.20$: porosity. 20 % of the rock is pore space, which fluid can pass through; 80 % is solid rock.

$c_t$ (compressibility): the pores are already full; this is the extra fraction that can still be squeezed in when the pressure is raised.

## Example

```
 end of step 1 (t = 0.2)   0  0  0    0    2.00  0    0    0 0
 end of step 2 (t = 0.4)   0  0  0    0.40 3.20  0.40 0    0 0
 end of step 3 (t = 0.6)   0  0  0.08 0.88 4.08  0.88 0.08 0 0
```

Notes:

* One step means one time slot passes; in one time slot every cell passes pressure on once.
* First the old values are used to update the other cells, then each cell's own value is overwritten with the new one.

## 2D

$$
p^{new} = p + \frac{\Delta t}{S}\Big[\,T\,(p_{\text{left}} - p) + T\,(p_{\text{right}} - p) + T\,(p_{\text{above}} - p) + T\,(p_{\text{below}} - p) + Q\,\Big]
$$













1. Motivation+Problem
   - 
