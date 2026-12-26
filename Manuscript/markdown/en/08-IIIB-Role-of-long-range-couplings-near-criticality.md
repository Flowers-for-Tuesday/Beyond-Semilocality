---
bibliography: ../../tex/v2.0/references.bib
---

## B. Role of long-range couplings near criticality

<a id="sec-spatial"></a>

To isolate the effect of long-range couplings on density predictions, we start from the full NRC functional and progressively shorten its range while keeping the uniform stiffness fixed. From Eq. [(24)](05-IIC-Nonlocal-response-correction.md#eq-realspace) we obtain the real-space stiffness matrix $K_{ij}(r)$. The shortest distance between two sites on the ring is $d_\ell=\min(\ell,L-\ell)$, where $\ell$ is the difference between their site indices.

Following the definition of range in Sec. [II.B](04-IIB-Critical-constraints-on-finite-range-functionals.md#sec-range), we retain only off-diagonal elements with $0<d_\ell\le R$. By Eq. [(13)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-range), the truncated stiffness correction can be written as

<a id="eq-truncation"></a>

$$
\Delta K_R(q;r)
=\sum_{0<d_\ell\le R}K_{i+\ell,i}(r)
\bigl[\cos(q\ell)-1\bigr]
\tag{37}
$$

This truncation preserves $\Delta K_R(0;r)=0$ and hence leaves the uniform equation of state and the static response function at zero wave vector, $\chi(0;g)$, unchanged. At each reference density, we replace the full nonlocal correction kernel with $W_R(q;r_*)=\Delta K_R(q;r_*)/[h'(r_*)]^2$ and solve for the density self-consistently. We take the retained off-diagonal elements and their density derivatives directly from full NRC without refitting.

To separate the effects of long-range couplings and higher-order terms on the accuracy of density predictions, we retain all couplings and truncate the density expansion at first order. This gives

<a id="eq-quad"></a>

$$
\boldsymbol{\rho}_{\mathrm{quad}}
=r\mathbf{1}+\lambda\chi\boldsymbol{v}
\tag{38}
$$

where $r=r(g)$. Equation [(38)](#eq-quad) and full NRC give the same first-order density change. Their predictions differ through terms of second and higher order in the density expansion.

We fix the amplitude of the two-mode modulation in Eq. [(35)](07-IIIA-Weak-field-error-scaling.md#eq-mixed) at $\lambda=5\times10^{-4}$ and use background fields $g=0.60,0.92,1,1.08,1.40$. We truncate the range at $R=1,2,4,8$ for the Ising chain and $R=1,3,4$ for the Potts chain.

Figure [3](07-IIIA-Weak-field-error-scaling.md#fig-accuracy)(c) shows the prediction errors for the 256-site Ising ring at different background fields. At $g=0.60$, retaining only couplings within eight lattice spacings reduces the relative error to $0.000040\%$. At the critical field $g=1$, however, extending the range from $R=4$ to $R=8$ reduces the relative error only from $37.24\%$ to $35.35\%$. We observe similar behavior on the 16-site Potts ring [Fig. [3](07-IIIA-Weak-field-error-scaling.md#fig-accuracy)(d)]. This contrast agrees with the analysis in Sec. [II.B](04-IIB-Critical-constraints-on-finite-range-functionals.md#sec-range). Away from criticality, finite-range couplings can approximate the long-wavelength stiffness well. At criticality, extending the coupling range by a few lattice spacings still fails to capture the wave-vector dependence of the stiffness accurately.

How much does restoring all long-range couplings in NRC improve accuracy at criticality? Retaining all couplings and computing the density to first order using Eq. [(38)](#eq-quad) reduces the relative errors at $g=1$ to $0.0302\%$ for the Ising chain and $0.0354\%$ for the Potts chain. These errors are about three orders of magnitude smaller than those for the finite-range truncations. Solving the full NRC functional self-consistently further reduces the errors to $0.0149\%$ and $0.00794\%$, respectively.

As Eq. [(25)](05-IIC-Nonlocal-response-correction.md#eq-tails) indicates, the long-range couplings are weak but decay slowly with distance, so their combined contribution to the long-wavelength stiffness is large. For the weak modulation considered here at the critical field, restoring the exact long-wavelength stiffness removes most of the density error. Including density changes of second and higher order reduces the error further.
