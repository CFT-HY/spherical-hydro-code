# Spherical hydro code

Inspired by code used in:
https://journals.aps.org/prd/abstract/10.1103/PhysRevD.54.7163

This and 3D version of this code used in:
https://arxiv.org/abs/1511.04527
https://arxiv.org/abs/1704.05871

# Usage

Usage: hydro \<parameter file\> [optional output file name] [optional 2> error output file name]
Data extraction from .dat file: path/to/file/extract.py \<.dat output file\>
\<interval between records to extract\> [optional prefix for saved filenames]
[optional bool informing E parameter was saved]

## Input files

There are three default input files provided. One is for the `BAG`
model (see below) with dimensionful damping (see below), which is located at
`spherical-hydro-code/run/BAG/dimensionful/input-test-new`.

There are two for the default EIKR model (see below). One is using
dimensionless damping (see below) and is located at
`spherical-hydro-code/run/EIKR/dimensionless/input-test-new`.
There is another one using dimensionful damping located at
`spherical-hydro-code/run/EIKR/dimensionful/input-test-new`.
There are additional old input files which can be converted to
the new format in `spherical-hydro-code/run/EIKR/dimension*/old-files/`

## The EIKR model 

Under normal compilation the potential is
$$V_B(\phi, T) = \frac{1}{2} \gamma(T^2 - T_0^2)\phi^2
- \frac{1}{3}\alpha T \phi^3 +\frac{1}{4}\lambda\phi^4\text. $$

where, in the code:

* $\gamma$ is `p.gamma`
* $T_0$ is `p.T0`
* $\alpha$ is `p.alpha`
* $\lambda$ is `p.lambda`

We renormalise so the potential energy is zero at zero temperature and
in the broken phase minimum $\phi_b(T)$:
$$V(\phi, T) = V_B(\phi,T) -  V_B(\phi_b(0),0) \text, $$
and in the code $V_B(\phi_b(0),0)$ is `p.V0`.

The pressure is given by
$$
p =  a T^4 - V(\phi, T) 
$$
and the internal energy is found through
$$
\epsilon = T\frac{\partial p}{\partial T} - p
$$
$$
\epsilon = 3 a T^4 + V(\phi, T) - T \frac{\partial V}{\partial T}
$$
with $a = (\pi^2/90)g_* \f$ and \f$ g_*$ the effective degrees
of freedom.

In the code:
* `f.p` is the pressure
* The fluid energy density `f.E` is related to $\epsilon$ by a
  gamma factor (`f.W`),  thus: $E = W \epsilon$
* $V(\phi, T)$ is Vf()
* $\dfrac{\partial V}{\partial T}$ is VTf()
* $a$ is `p.gdeg` and $g_*$ is `p.gstar`


Also present in the code is the variable `f.kappa` which is given by
$$
\kappa=1+\dfrac{PW}{E}
$$

We follow Relativistic Numerical Hydrodynamics by
Wilson and Mathews to evolve the fluid. However, we define the
internal energy $\epsilon$ differently:
* $\epsilon= \rho_\text{WM} (1 + \epsilon_\text{WM})$

where the subscript WM indicates a variable given in Wilson and Mathews.

This then leads to:
* $E= D_\text{WM} + E_\text{WM}$
* $\dfrac{\kappa-1}{\Gamma_\text{WM}-1}=\dfrac{E_\text{WM}}{E}$

## The BAG model

Alternatively we can compile with the `BAG` compiler flag to use the
bag model for the equation of state and the potential.

We have the potential
$$
 V_A(\phi)=\frac{1}{2}\gamma \phi^2 - \frac{1}{3}\alpha \phi^3 +
  \frac{1}{4} \lambda \phi^4\text,
$$
where, in the code:

* $\gamma$ is `p.gamma`
* $\alpha$ is `p.alpha`
* $\lambda$ is `p.lambda`

We normalise the potential to be zero in the broken phase minima
$\phi_b$, 
$$
V_B(\phi)= V_A(\phi) - V_A(\phi_b)\text.
$$
and in the code $V_A(\phi_b)$ is `p.V0`.

In the bag model the effective degrees of freedom vary with $\phi$
and so $a \rightarrow a(\phi)$.
$$
p =  a(\phi) T^4 - V_B(\phi) 
$$
$$
\epsilon = 3a(\phi) T^4 + V_B(\phi)
$$
with
$$
  a(\phi)= a_0 - \Delta V\left[3 \left(\frac{\phi}{\phi_b}\right)^2 -
    2 \left(\frac{\phi}{\phi_b}\right)^3\right]
$$
and $\Delta V = V_B(0) - V_B(\phi)$ the potential energy
difference between the two states. For our potential $\Delta V$ is
`-p.V0`. We have $a_0= (\pi^2/90)g_*$.

We can group all terms that depend on $\phi$ into a temperature
dependent potential
$$
V(\phi,T) = V_B(\phi) - (a(\phi) - a_0) T^4\text,
$$
with
$$
p =  a_0 T^4 - V(\phi,T) 
$$
$$
\epsilon = 3a_0 T^4 + V(\phi, T) - T \frac{\partial V}{\partial T}\text.
$$

In the code:
* `f.p` is the pressure
* The fluid energy density `f.E` is related to $\epsilon$ by a
  gamma factor (`f.W`),  thus: $E = W \epsilon$
* $V(\phi, T)$ is Vf()
* $\dfrac{\partial V}{\partial T}$ is VTf()
* $ a_0$ is `p.gdeg` and $ g_*$ is `p.gstar`

## Dimensionless vs dimensionful friction parameter

The fluid is coupled to the field through a dissipative term proportional
to field gradient.
$$
\left[ \partial_\mu T^{\mu\nu}\right]_\text{field}=
-\left[ \partial_\mu T^{\mu\nu}\right]_\text{fluid}=
\eta U^\mu \partial_\mu \phi \partial^\nu \phi
$$
with $T^{\mu \nu}$ the energy momentum tensor and $\eta$
the friction parameter.

The default choice for the friction parameter is that $\eta$ is a
dimensionful constant set by `C` in the input parameter file.

This can be changed using the `-DDIMENSIONLESS` compiler flag. Then
$$
\eta = \tilde{\eta} \frac{\phi^2}{T}
$$
with $\tilde{\eta}$ a constant set by `C` in the input parameter file.

## Order of evolution:

This is non unique and can be modified. This was settled on as it
appears to have good energy conservation.

1. Scalar field is evolved [evolve_field()]
2. Temperature, pressure and $\kappa$ calculated [eq_of_state()]
3. Update $E$ and $Z$ with field-fluid interaction terms
     [evolve_hydro()]
4. Update $Z$ with pressure acceleration [evolve_hydro()]
5. Update covariant 4-velocity spatial terms $U_i$ [evolve_hydro()]
6. Update contravariant 3-velocity  $V^i$ [evolve_hydro()]
7. Update $E$ with PdV work terms [evolve_hydro()]
8. Advection of $E$ and $Z$ [advect_E() & advect_Z()]
9. Find temperature again [find_Ta()]

## Scalar field fluctuations

Scalar field fluctuations can be introduced as Langevin noise as proposed by Eriksson and Laine
(https://doi.org/10.1088/1475-7516/2025/09/027). The variance is given by
$$\Omega = 2T\eta .$$
The variance can be mitigated by the noise factor `p.noise` which can be set as an input parameter.
For the variance of the scalar field fluctuations as given use $1$ and use $0$ to turn them off.
Other positive values can be utilised as well to scale the variance as desired.
The seed `p.seed` can be set to time or a number.

## Compilation

### Compilation flags:

* `-DSCALAR`: compile without the fluid.

* `-DDIMENSIONLESS`: Switch between dimensionless and dimensionful
damping couplings.

* `-DBAG` : Use bag model for equation of state/potential instead of
EIKR formalism.

* `-DVANLEER` Use Van Leer advection insted of donor cell.

* `-DINFOMAX` Only evolve up to a maximum index of the fields based on where
we estimate the wall to be (for a performance gain).
Note that this can cause problems for strong transition strenghts.

* `-DWITH_E` Adds energy density to output.

* `-DDIM=[1,2,3]` Dimension of the used geometry which are respectively Cartesian, polar and spherical. 

* `-DPERIODIC_BC` Use periodic boundary conditions instead of reflective. Only for DIM=1.

* `-DRIEMANN` Riemann problem: specify Tin, interior temperature to heated blob.
