# Dimensionless Case 1 receptor-binding model

`run_Drosophila_receptor_binding.m` accepts the same physical parameters and
returns the same physical outputs as before. Only the internal integration is
dimensionless. This is a change of units, not a change to the model or a
quasi-steady-state approximation.

## Relation to the supplementary material

This full six-species scaling was chosen for this implementation; it is not
a dimensionless system reproduced verbatim from the supplement.

- Section 4.1, pp. 7-8, Eqs. (9)-(10), scales a generic BMP transport/decay
  equation using system length and inverse decay rate. Its dimensionless
  diffusion coefficient is `DB/(delta*L^2)`. Our length/time scaling has the
  same form, with `L` taken as the simulated half-circumference.
- Section 4.2, pp. 8-9, gives Case 1 in dimensional form; it does not supply
  an explicit nondimensionalization of all six coupled Case 1 species.
- Section 7.2, p. 39, Eqs. (35)-(38), scales the local SBP/receptor subsystem
  using receptor concentration and the slow surface-protein degradation rate
  `delta=deltaE+deltaD`. It also makes a fast-reaction reduction for a local
  bifurcation analysis with BMP treated as a parameter. This is a different
  subsystem from the spatial Case 1 problem. Its concentration scale is not
  our chosen receptor dissociation constant.

## Scales

Choose the half-circumference, free-BMP decay time, and receptor dissociation
constant as scales:

\[
L_0=L_{\rm tot},\qquad t_0=1/\delta_B,\qquad C_0=k_{-5}/k_5.
\]

For the current script these are 275 micrometers, 1 minute, and
166.6667 nM. Define

\[
\xi=x/L_0,\quad \theta=t/t_0,\quad
(b,i,j,r,s,g)=(B,I,BI,BR,S,TG)/C_0.
\]

All six species use the same concentration scale. Free receptors are
`rho-r`, where `rho=Rtot/C0`. The unreflected domain is `0 < xi < 1`,
from the ventral to the dorsal midline. Zero-flux boundary conditions are
unchanged.

## Dimensionless coefficients

| Physical quantity | Dimensionless quantity |
| --- | --- |
| Diffusion coefficient `D` | `d = D*t0/L0^2` |
| Bimolecular rate `k2`, `k3`, `k5` | `a = k*C0*t0` |
| Reverse rate `k_2`, `k_3`, `k_5` | `beta = k_reverse*t0` |
| First-order decay `decB`, `decS`, `decTG` | `mu = decay*t0` |
| Production rate `qB`, `phi_S`, `phi_T` | `q = production*t0/C0` |
| Tolloid concentration | `ell = tld_conc/C0` |
| Tolloid cleavage constant | `a_lambda = lambda_tld*C0*t0` |
| Total receptors | `rho = Rtot/C0` |

In particular, `mu_B=1` and `a5=beta5`. The BMP source is computed first
in physical units:

\[
q_B^{\rm phys}=V_{\rm ratio}\frac{\phi_D\phi_W}{\phi_D+\phi_W},
\]

then multiplied by `t0/C0`. It is zero when both production rates are zero.
Let `hD` and `hS` denote the existing dorsal and Sog-band masks. The source
interfaces become `150/L0` and `50/L0`; the existing grid-index rounding
is retained. These physical source boundaries remain model assumptions.
Write `ell(xi)=(tld_conc/C0)*hD`.

## Equations solved

With `j` denoting the dimensionless BMP-inhibitor complex:

\[
\begin{aligned}
\partial_\theta b &= d_B\partial_{\xi\xi}b+q_Bh_D
 -a_3bi+\beta_3j-a_5b(\rho-r)+\beta_5r
 +a_\lambda\ell j-\mu_Bb,\\
\partial_\theta i &= d_I\partial_{\xi\xi}i
 -a_3bi+\beta_3j+a_2sg-\beta_2i,\\
\partial_\theta j &= d_{BI}\partial_{\xi\xi}j
 +a_3bi-\beta_3j-a_\lambda\ell j,\\
\partial_\theta r &= a_5b(\rho-r)-\beta_5r,\\
\partial_\theta s &= d_S\partial_{\xi\xi}s+q_Sh_S
 -a_2sg+\beta_2i-\mu_Ss,\\
\partial_\theta g &= d_{TG}\partial_{\xi\xi}g+q_Th_D
 -a_2sg+\beta_2i+a_\lambda\ell j-\mu_{TG}g.
\end{aligned}
\]

The same cell-centered finite difference stencil is used with `dxi=1/n`.
For example, `dB/dxi^2 = DB*t0/(L0/n)^2`, which is exactly the original
diffusion coefficient multiplied by the time scale. Receptors do not diffuse.
All initial concentrations are zero.

## Calling the solver

Keep editing the physical parameter values in the run script. The usual call
returns concentrations in nM, position in micrometers and time in minutes:

```matlab
[BR,S,BI,B,X,T] = run_Drosophila_receptor_binding(n,tRange,parameters);
```

To inspect the dimensionless solution:

```matlab
[BR,S,BI,B,X,T,nd] = run_Drosophila_receptor_binding(n,tRange,parameters);
% nd.state: unreflected solution, columns [b i j r s g], n columns each
% nd.time: theta
% nd.position: xi, from ventral to dorsal midline
% nd.parameters: dimensionless coefficients used by the RHS
% nd.scales: physical concentration, time and length scales
```

Physical states equal `nd.state*nd.scales.concentration_nM`; physical time
equals `nd.time*nd.scales.time_min`. The concentration outputs retain the
existing reflection around the dorsal midline.

The scales require positive `Ltot`, `decB`, `k5` and `k_5`. Zero values for
these parameters would require another choice of scales. Nondimensionalizing
does not remove the separation between fast binding and slow transport, so
the integration still uses the stiff solver `ode15s`. Absolute tolerance is
scaled by `1/C0` to preserve the previous physical concentration tolerance.

## Verification

The dimensionless solver was compared with saved dimensional solutions at
55 nodes through 3600 minutes and at 11 nodes through 60 minutes with altered
`decB`, `k5` and `Ltot`. The largest differences across returned concentrations
were 5.62e-8 and 1.17e-8 nM, respectively. This verifies the change of units;
it does not establish agreement with the published figure. The original
source-interface rounding is performed before scaling to avoid shifting an
interface through floating-point rounding at half-grid positions.
