# [Continuum-kinematics-inspired peridynamics](@id expl_cki)

Continuum-kinematics-inspired peridynamics gives more freedom in specifying material parameters [Javili2019](@cite).
Besides the bonds, a point also interacts with two and three of its neighbors at once.
These one-, two- and three-neighbor interactions describe line, area and volume elements.
The internal body force density is the sum of all three types of interactions [Javili2019](@cite):

```math
\bar{\boldsymbol{B}}_{\mathrm{int}} = \bar{\boldsymbol{B}}_{\mathrm{int}}^{|} + \bar{\boldsymbol{B}}_{\mathrm{int}}^{||} + \bar{\boldsymbol{B}}_{\mathrm{int}}^{|||} \; .
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Internal body force density | $\bar{\boldsymbol{B}}_{\mathrm{int}}$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^2\mathrm{s}^2}\right]$ |
| Contributions of one-, two- and three-neighbor interactions | $\bar{\boldsymbol{B}}_{\mathrm{int}}^{\vert}$ , $\bar{\boldsymbol{B}}_{\mathrm{int}}^{\vert\vert}$ , $\bar{\boldsymbol{B}}_{\mathrm{int}}^{\vert\vert\vert}$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^2\mathrm{s}^2}\right]$ |

## One-neighbor interactions

```@raw html
<img src="https://github.com/kaipartmann/Peridynamics.jl/assets/68582683/0380b1b8-4527-4f38-a20e-435a6f1c8ba1" width="250"/>
```

One-neighbor interactions are identical to the bonds in [bond-based](@ref expl_bb) peridynamics, but the forces are calculated slightly differently.
Each interaction contributes equally, independent of the distance between the points.
This is achieved with *effective volumes*, which are defined for each discrete point $\boldsymbol{X}_k$ based on the *neighborhood volume*
```math
V^{\mathcal{H}}_k = \beta_k \, \frac {4} {3} \, \pi \, \delta^3 \; .
```

Here, $\beta_k\in [0,1]$ is the *surface effect factor*, which accounts for incomplete neighborhoods near the surface (see figure below), with $\beta_k = 1$ inside the body.

```@raw html
<img src="https://github.com/kaipartmann/Peridynamics.jl/assets/68582683/b899c8d3-e358-4d4d-b52f-13b6c0af747b" width="350"/>
```

The neighborhood volume is distributed equally on all $N^{N1}_k$ one-neighbor interactions, which gives the effective one-neighbor volume
```math
\hat{V}^{N1}_k = \frac{V^{\mathcal{H}}_k}{N^{N1}_k}
```
The internal body force density depends on the relative length measures $L^{|}$ (reference) and $l^{|}$ (current):
```math
    \bar{\boldsymbol{B}}_{\mathrm{int}}^{|} = \int_{\mathcal{H}^{|}(\boldsymbol{X})} C_1 \left( \frac{l^{|}}{L^{|}} - 1 \right) \frac{\boldsymbol{\Delta x}^{|}}{l^{|}} \; \mathrm{d}\hat{V}^{|}
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Neighborhood volume | $V^{\mathcal{H}}_k$ | $[\mathrm{m}^3]$ |
| Surface effect factor   |     $\beta_k\in [0,1]$      | $[-]$ |
| Effective one-neighbor volume   |  $\hat{V}^{N1}_k$                 | $[\mathrm{m}^3]$ |
| Number of one-neighbor interactions   |      $N^{N1}_k$      | $[-]$ |
| Elastic parameter | $C_1$ |      $[\frac{\mathrm{kg}}{\mathrm{m}^5\mathrm{s}^2}]$ |
| Relative length measures | $L^{\vert}$, $l^{\vert}$ | $[\mathrm{m}]$ |


## Two-neighbor interactions

```@raw html
<img src="https://github.com/kaipartmann/Peridynamics.jl/assets/68582683/5b340634-7c3f-4ddf-a056-06c31564077c" width="250"/>
```

Two-neighbor interactions are triangles formed by $\boldsymbol{X}$ and two neighbors $\boldsymbol{X}^{|}$ and $\boldsymbol{X}^{||}$.
Their contribution depends on the change of the triangle area, which is described by the relative area measures:

```math
    A^{||}=\left| \boldsymbol{\Delta X}^{|} \times \boldsymbol{\Delta X}^{||} \right| \; , \qquad a^{||}=\left| \boldsymbol{\Delta x}^{|} \times \boldsymbol{\Delta x}^{||} \right| \; , \qquad \boldsymbol{a}^{||}= \boldsymbol{\Delta x}^{|} \times \boldsymbol{\Delta x}^{||} \; .
```

With the number of two-neighbor interactions $N^{N2}_k$, the effective two-neighbor volume is
```math
    \hat{V}^{N2}_k = \frac{\left(V^{\mathcal{H}}_k\right)^2}{N^{N2}_k}
```
and the internal body force density with the elastic parameter $C_2$ is

```math
    \bar{\boldsymbol{B}}_{\mathrm{int}}^{||} =
2 \, C_2 \int_{\mathcal{H}^{||}(\boldsymbol{X})} \left( \frac{a^{||}}{A^{||}} - 1 \right)
\frac{\boldsymbol{\Delta x}^{||} \times \boldsymbol{a}^{||}}{a^{||}} \; \mathrm{d}\hat{V}^{||} \; .
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Relative area measures | $A^{\vert\vert}$, $a^{\vert\vert}$, $\boldsymbol{a}^{\vert\vert}$ | $[\mathrm{m}^2]$ |
| Effective two-neighbor volume   |  $\hat{V}^{N2}_k$  | $[\mathrm{m}^6]$ |
| Number of two-neighbor interactions   |      $N^{N2}_k$      | $[-]$ |
| Elastic parameter | $C_2$ |      $[\frac{\mathrm{kg}}{\mathrm{m}^9\mathrm{s}^2}]$ |

## Three-neighbor interactions

```@raw html
<img src="https://github.com/kaipartmann/Peridynamics.jl/assets/68582683/e908c804-a6d4-4bf6-b75a-988f33989213" width="250"/>
```

Three-neighbor interactions are tetrahedra formed by $\boldsymbol{X}$ and three neighbors $\boldsymbol{X}^{|}$, $\boldsymbol{X}^{||}$ and $\boldsymbol{X}^{|||}$.
Their contribution depends on the change of the tetrahedron volume, which is described by the relative volume measures:

```math
V^{|||} = \left(\boldsymbol{\Delta X}^{|} \times \boldsymbol{\Delta X}^{||}\right) \cdot \boldsymbol{\Delta X}^{|||}  \;,\qquad
    v^{|||} = \left(\boldsymbol{\Delta x}^{|} \times \boldsymbol{\Delta x}^{||}\right) \cdot \boldsymbol{\Delta x}^{|||}  \;.
```
The effective three-neighbor volume is
```math
    \hat{V}^{N3}_k = \frac{ \left(V^{\mathcal{H}}_k\right)^3}{N^{N3}_k} \; .
```
With the elastic parameter $C_3$, the internal body force density is

```math
\bar{\boldsymbol{B}}_{\mathrm{int}}^{|||} =
3 \, C_3 \int_{\mathcal{H}^{|||}(\boldsymbol{X})} \left( \frac{\left|{v^{|||}}\right|}{\left|{V^{|||}}\right|} - 1 \right)
\frac{\left(\boldsymbol{\Delta x}^{||} \times \boldsymbol{\Delta x}^{|||}\right) v^{|||}}{\left|{v^{|||}}\right|} \; \mathrm{d}\hat{V}^{|||}
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Relative volume measures | $V^{\vert\vert\vert}$, $v^{\vert\vert\vert}$ | $[\mathrm{m}^3]$ |
| Effective three-neighbor volume |  $\hat{V}^{N3}_k$ | $[\mathrm{m}^9]$ |
| Number of three-neighbor interactions |      $N^{N3}_k$      | $[-]$ |
| Elastic parameter | $C_3$ |      $[\frac{\mathrm{kg}}{\mathrm{m}^{13}\mathrm{s}^2}]$ |
