# [Non-ordinary state-based peridynamics](@id expl_nosb)

Non-ordinary state-based formulations extend [state-based peridynamics](@ref expl_osb), as the force vector states do not have to be parallel to the bonds.
Here, the local continuum consistent correspondence formulation is considered [Silling2007](@cite).
Its idea is to approximate the deformation gradient from the bonds, to calculate the stress with any classical material model and to convert the stress into force vector states.

The *shape tensor* is symmetric and positive definite and describes the neighborhood in the reference configuration:
```math
\boldsymbol{K}(\boldsymbol{X}) = \int_{\mathcal{H}(\boldsymbol{X})} \omega \, \boldsymbol{\Delta X} \otimes \boldsymbol{\Delta X} \; \mathrm{d}V' \; .
```
Here, $\omega$ is the kernel function (influence function), which weights the neighbors.
The approximated deformation gradient compares the current with the reference bonds [Silling2007](@cite):
```math
\bar{\boldsymbol{F}}(t,\boldsymbol{X}) = \left(\int_{\mathcal{H}(\boldsymbol{X})} \omega \, \boldsymbol{\Delta x} \otimes \boldsymbol{\Delta X} \; \mathrm{d}V'\right) \boldsymbol{K}^{-1}(\boldsymbol{X}) \; .
```

The first Piola-Kirchhoff stress tensor follows from the strain energy density $\Psi$ of a classical material model:
```math
\boldsymbol{P}(t,\boldsymbol{X}) = \frac{\partial \Psi}{\partial \bar{\boldsymbol{F}}} \; .%= \boldsymbol{F} \boldsymbol{S} \; .
```

Finally, the force vector state is calculated [Silling2007](@cite) and used as described in [Basics of peridynamics theory](@ref expl_pd_basics):
```math
\boldsymbol{t}(t,\boldsymbol{X},\boldsymbol{X}') = \omega \, \boldsymbol{P}(t,\boldsymbol{X}) \, \boldsymbol{K}^{-1}(\boldsymbol{X}) \, \boldsymbol{\Delta X} \; .
```

| Quantity | Symbol |      Unit |
|:--------|:-------------|:------------|
| Bond in reference configuration |      $\boldsymbol{\Delta X}$     | $[\mathrm{m}]$ |
| Bond in current configuration |      $\boldsymbol{\Delta x}$     | $[\mathrm{m}]$ |
| Kernel function (influence function) | $\omega$ |      $[-]$ |
| Volume of point $\boldsymbol{X}'$ | $V'$ | $\left[\mathrm{m}^3\right]$
| Shape tensor | $\boldsymbol{K}$ |      $\left[\mathrm{m}^5\right]$ |
| Approximated deformation gradient |      $\bar{\boldsymbol{F}}$     | $[-]$ |
| Strain energy density |      $\Psi$     | $\left[\frac{\mathrm{kg}}{\mathrm{m}\mathrm{s}^2}\right]$ |
| First Piola-Kirchhoff stress tensor |   $\boldsymbol{P}$  | $\left[\frac{\mathrm{kg}}{\mathrm{m}\mathrm{s}^2}\right]$ |
| Force vector state |      $\boldsymbol{t}$     | $\left[\frac{\mathrm{kg}}{\mathrm{m}^5\mathrm{s}^2}\right]$ |
