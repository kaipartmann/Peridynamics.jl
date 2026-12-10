# [Bond-based peridynamics](@id expl_bb)

The bond-based formulation is the first and simplest peridynamic model [Silling2000](@cite), also called *prototype microelastic brittle* (PMB) model [Silling2005](@cite).
Each bond acts like a spring between two material points.
Its force is described by the *pairwise force function* $\boldsymbol{f}$, which depends only on the strain of the bond and points in its direction:

```math
 \boldsymbol{f} = C_b \, \varepsilon_b \, \boldsymbol{n} \; .
```

The *bond constant* corresponds to the spring stiffness and follows for a spherical neighborhood from the bulk modulus $K$ [Silling2005](@cite):
```math
C_b = \frac{18 \, K}{\pi \, \delta^4} \;
```
The *bond strain* is the relative change of the bond length [Silling2005a](@cite)
```math
\varepsilon_b = \frac{l-L}{L}
```
with the bond lengths $L =\left|\boldsymbol{\Delta X}\right|$ (reference) and $l =\left|\boldsymbol{\Delta x}\right|$ (current).
The direction vector is the unit vector of the current bond:
```math
\boldsymbol{n} = \frac{\boldsymbol{\Delta x}}{l}
```

The internal body force density is the sum of the pairwise forces of all bonds:

```math
\bar{\boldsymbol{B}}_{\mathrm{int}}(t,\boldsymbol{X}) = \int_{\mathcal{H}(\boldsymbol{X})} \boldsymbol{f} \; \mathrm{d}V' \; .
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Pairwise force function | $\boldsymbol{f}$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^5\mathrm{s}^2}\right]$ |
| Bond constant [Silling2005](@cite) |  $C_b$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^5\mathrm{s}^2}\right]$ |
| Bond strain | $\varepsilon_b$ |      $[-]$ |
| Bond in reference configuration |      $\boldsymbol{\Delta X}$     | $[\mathrm{m}]$ |
| Bond in current configuration |      $\boldsymbol{\Delta x}$     | $[\mathrm{m}]$ |
| Bond length in reference configuration |      $L$     | $[\mathrm{m}]$ |
| Bond length in current configuration |      $l$     | $[\mathrm{m}]$ |
| Direction vector |      $\boldsymbol{n}$      | $[-]$ |
| Volume of point $\boldsymbol{X}'$ | $V'$ | $\left[\mathrm{m}^3\right]$
| Internal body force density | $\bar{\boldsymbol{B}}_{\mathrm{int}}$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^2\mathrm{s}^2}\right]$ |
