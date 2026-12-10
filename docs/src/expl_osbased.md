# [Ordinary state-based peridynamics](@id expl_osb)

In ordinary state-based peridynamics, also called *linear peridynamic solid* (LPS) [Silling2007](@cite), the force of a bond also depends on the deformation of all other bonds in the neighborhood.
This allows two material parameters, the bulk modulus $K$ and the shear modulus $G$, and thus any Poisson's ratio.
The formulation is called *ordinary*, because the force vector states are parallel to the bond.
The internal body force density is
```math
\bar{\boldsymbol{B}}_{\mathrm{int}}(t,\boldsymbol{X}) = \int_{\mathcal{H}(\boldsymbol{X})} \left( \boldsymbol{t}(t,\boldsymbol{X},\boldsymbol{X}') - \boldsymbol{t}(t,\boldsymbol{X}',\boldsymbol{X}) \right) \mathrm{d}V' \; ,
```
with the force vector states $\boldsymbol{t}(t,\boldsymbol{X},\boldsymbol{X}')$ and $\boldsymbol{t}(t,\boldsymbol{X}',\boldsymbol{X})$ [Silling2007](@cite).

First, the *weighted volume* is calculated, which only depends on the reference configuration and normalizes the following quantities:
```math
m(\boldsymbol{X}) = \int_{\mathcal{H}(\boldsymbol{X})} \omega \, | \boldsymbol{\Delta X} |^2 \, \mathrm{d} V' \; .
```
Here, $\omega$ is the *kernel function*, also called *influence function*, which weights the neighbors [Silling2007](@cite).
The *dilatation* is a nonlocal measure of the volume change around $\boldsymbol{X}$:
```math
\theta(t,\boldsymbol{X}) = \frac{3}{m(\boldsymbol{X})} \int_{\mathcal{H}(\boldsymbol{X})} \omega \, | \boldsymbol{\Delta X} | \, \left( |\boldsymbol{\Delta x}|-|\boldsymbol{\Delta X}| \right) \mathrm{d} V' \; .
```
With these quantities, the force vector state is
```math
\boldsymbol{t}(t,\boldsymbol{X},\boldsymbol{X}') = \left[ \frac{3 \, K \, \theta(t,\boldsymbol{X})}{m(\boldsymbol{X})} \, \omega \, | \boldsymbol{\Delta X} | + \frac{15 \, G}{m(\boldsymbol{X})} \, \omega \, \left( |\boldsymbol{\Delta x}|-|\boldsymbol{\Delta X}| - \frac{\theta(t,\boldsymbol{X}) \, |\boldsymbol{\Delta X}|}{3} \right) \right] \frac{\boldsymbol{\Delta x}}{|\boldsymbol{\Delta x}|} \; .
```
The first term describes the volume change and is controlled by $K$, the second term the change of shape, controlled by $G$ [Silling2007](@cite).

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Internal body force density | $\bar{\boldsymbol{B}}_{\mathrm{int}}$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^2\mathrm{s}^2}\right]$ |
| Force vector state | $\boldsymbol{t}$ | $\left[\frac{\mathrm{kg}}{\mathrm{m}^5\mathrm{s}^2}\right]$ |
| Volume of point $\boldsymbol{X}'$ | $V'$ | $\left[\mathrm{m}^3\right]$
| Bond in reference configuration |      $\boldsymbol{\Delta X}$     | $[\mathrm{m}]$ |
| Bond in current configuration |      $\boldsymbol{\Delta x}$     | $[\mathrm{m}]$ |
| Bond length in reference configuration |      $\left\|\boldsymbol{\Delta X}\right\|$     | $[\mathrm{m}]$ |
| Bond length in current configuration |      $\left\|\boldsymbol{\Delta x}\right\|$     | $[\mathrm{m}]$ |
| Kernel function (influence function) | $\omega$ |      $[-]$ |
| Weighted volume |  $m$ | $\left[\mathrm{m}^5\right]$ |
| Dilatation | $\theta$ |      $[-]$ |
| Shear modulus |      $G$      | $\left[\frac{\mathrm{kg}}{\mathrm{m}\mathrm{s}^2}\right]$ |
| Bulk modulus |      $K$      | $\left[\frac{\mathrm{kg}}{\mathrm{m}\mathrm{s}^2}\right]$ |
