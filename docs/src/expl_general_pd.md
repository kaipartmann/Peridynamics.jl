# [Basics of peridynamics theory](@id expl_pd_basics)

Peridynamics is a nonlocal continuum mechanics formulation introduced by Silling [Silling2000](@cite).
It uses integrals instead of spatial derivatives, which remain valid at discontinuities such as cracks.
Therefore, crack propagation and fragmentation can be modeled without special treatment, even with large displacements.
Overviews are given in [Diehl2019,Javili2019Review,Madenci2014](@cite).

```@raw html
<img src="https://github.com/kaipartmann/Peridynamics.jl/assets/68582683/728da1f0-4750-4ab6-a430-9b206e475577" width="300"/>
```

The body is discretized by material points, each representing a small volume.
Each point interacts with all points within its *neighborhood* or *point family* $\mathcal{H}$, a sphere with the radius $\delta$, called the *horizon*.
This interaction over a finite distance is what makes peridynamics *nonlocal*.
The interaction of the point $\boldsymbol{X}$ with its neighbor $\boldsymbol{X}'$ is called *bond*.

Bond in the reference (undeformed) configuration:
```math
\boldsymbol{\Delta X} = \boldsymbol{X}' - \boldsymbol{X} \; .
```
Bond in the current (deformed) configuration, with the current positions $\boldsymbol{x}$ and $\boldsymbol{x}'$:
```math
\boldsymbol{\Delta x} = \boldsymbol{x}' - \boldsymbol{x} \; .
```

The motion of each point is described by the balance of linear momentum
```math
\varrho_0 \, \ddot{\boldsymbol{U}}(t,\boldsymbol{X}) = \bar{\boldsymbol{B}}_{\mathrm{int}}(t,\boldsymbol{X}) + \bar{\boldsymbol{B}}_{\mathrm{ext}}(t,\boldsymbol{X}) \; ,
```
with

- the density in the reference configuration $\varrho_0$,
- the acceleration $\ddot{\boldsymbol{U}}$,
- the *internal body force density* $\bar{\boldsymbol{B}}_{\mathrm{int}}$, i.e. all forces of the neighbors acting on $\boldsymbol{X}$,
- the *external body force density* $\bar{\boldsymbol{B}}_{\mathrm{ext}}$.

The material formulations differ in how $\bar{\boldsymbol{B}}_{\mathrm{int}}$ is calculated.
In state-based peridynamics, it is defined as
```math
\bar{\boldsymbol{B}}_{\mathrm{int}}(t,\boldsymbol{X}) = \int_{\mathcal{H}(\boldsymbol{X})} \left( \boldsymbol{t}(t,\boldsymbol{X},\boldsymbol{X}') - \boldsymbol{t}(t,\boldsymbol{X}',\boldsymbol{X}) \right) \mathrm{d}V' \; ,
```
with the *force vector states* $\boldsymbol{t}(t,\boldsymbol{X},\boldsymbol{X}')$ and $\boldsymbol{t}(t,\boldsymbol{X}',\boldsymbol{X})$, which describe the force of the bond seen from both points.

The following material formulations are explained in this documentation:

- [Bond-based](@ref expl_bb), also *prototype microelastic brittle* (PMB) [Silling2000,Silling2005](@cite): each bond acts like a spring, both force vector states have the same value and opposite direction. Only one material parameter, which restricts the Poisson's ratio [Silling2007,Trageser2020](@cite).
- [Ordinary state-based](@ref expl_osb), also *linear peridynamic solid* (LPS) [Silling2007](@cite): the force of a bond also depends on the deformation of all other bonds in the neighborhood. Force vector states are parallel to the bond, but not of same value.
- Non-ordinary state-based: force vector states are not parallel to the bond, e.g. the [local continuum consistent correspondence formulation](@ref expl_nosb), which uses a material model from classical continuum mechanics.
- [Continuum-kinematics-inspired peridynamics](@ref expl_cki) [Javili2019](@cite): additional interactions of a point with two and three neighbors at once.
