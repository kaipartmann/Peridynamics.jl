# [Damage in peridynamics formulations](@id expl_dmg)

In peridynamics, fracture is modeled with breaking bonds [Silling2005](@cite).
A bond breaks irreversibly once its bond strain exceeds the *critical bond strain*.
A broken bond carries no force anymore, which creates a crack surface.

## Bond-based formulation

The pairwise force function is multiplied by the *bond failure function* $d_b$, which is $d_b=1$ if the bond between $\boldsymbol{X}$ and $\boldsymbol{X}'$ is intact and $d_b=0$ if it is broken:
```math
 \boldsymbol{f} = d_b \, C_b \, \varepsilon_b \, \boldsymbol{n}
```

## State-based formulation

The kernel function $\omega$ is replaced by the damaged kernel function in all quantities, so that broken bonds are no longer taken into account:
```math
 \omega_d = d_b \, \omega
```


## Continuum-kinematics-inspired formulation

There is one failure function for each type of interaction.
One-neighbor interactions are the bonds, so the bond failure function $d_b$ is used:
```math
    \bar{\boldsymbol{B}}_{\mathrm{int}}^{|} = \int_{\mathcal{H}^{|}(\boldsymbol{X})} d_b C_1 \left( \frac{l^{|}}{L^{|}} - 1 \right) \frac{\boldsymbol{\Delta x}^{|}}{l^{|}} \; \mathrm{d}\hat{V}^{|}
```
A two-neighbor interaction fails if one of its two bonds is broken, which is described by the two-neighbor failure function $d^{||}$:
```math
    \bar{\boldsymbol{B}}_{\mathrm{int}}^{||} =
2 \, C_2 \int_{\mathcal{H}^{||}(\boldsymbol{X})} d^{||} \left( \frac{a^{||}}{A^{||}} - 1 \right)
\frac{\boldsymbol{\Delta x}^{||} \times \boldsymbol{a}^{||}}{a^{||}} \; \mathrm{d}\hat{V}^{||}
```
Accordingly, a three-neighbor interaction fails if one of its three bonds is broken, described by the three-neighbor failure function $d^{|||}$:
```math
\bar{\boldsymbol{B}}_{\mathrm{int}}^{|||} =
3 \, C_3 \int_{\mathcal{H}^{|||}(\boldsymbol{X})} d^{|||} \left( \frac{\left|{v^{|||}}\right|}{\left|{V^{|||}}\right|} - 1 \right)
\frac{\left(\boldsymbol{\Delta x}^{||} \times \boldsymbol{\Delta x}^{|||}\right) v^{|||}}{\left|{v^{|||}}\right|} \; \mathrm{d}\hat{V}^{|||}
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Bond failure function |      $d_b \in \{0;1\}$      | $[-]$ |
| Two-neighbor failure function |      $d^{\vert\vert} \in \{0;1\}$      | $[-]$ |
| Three-neighbor failure function |      $d^{\vert\vert\vert} \in \{0;1\}$      | $[-]$ |
