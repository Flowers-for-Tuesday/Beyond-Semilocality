---
bibliography: ../../tex/v2.0/references.bib
---

## C. Nonlocal response correction

<a id="sec-nrc"></a>

In Eq. [(9)](03-IIA-Spin-models-and-static-response.md#eq-expansion), the LDA gives the correct energy and first derivative at the uniform state but assigns the same stiffness $K(0;r)$ to all wave vectors. To recover the stiffness at each wave vector, we need only supplement the second-order energy with the term

<a id="eq-correction"></a>

$$
G^{(2)}[\boldsymbol{\eta};r]=\frac{1}{2L}\sum_{q\ne0}
\Delta K(q;r)|\eta_q|^2
\tag{19}
$$

In Eq. [(15)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-delta), $\Delta K(q;r)$ excludes the uniform stiffness already accounted for by the LDA. The static response of the uniform chain uniquely determines this correction, which requires no additional fitting parameters.

To extend Eq. [(19)](#eq-correction) to general nonuniform density profiles, we introduce a smooth density map $u_i=h(\rho_i)$ and choose a reference density $r_*[\boldsymbol{\rho}]$ that varies smoothly with the trial density. For each uniform density $r$ considered, we require $r_*[r\mathbf{1}]=r$ and $h'(r)\ne0$. Let $u_q$ denote the Fourier components of $u_i$. We can then write the nonlocal response correction (NRC) functional as

<a id="eq-nrc-general"></a>

$$
\begin{aligned}
F_{\mathrm{NRC}}[\boldsymbol{\rho}]
={}&F_{\mathrm{LDA}}[\boldsymbol{\rho}]\\
&+\frac{1}{2L[h'(r_*)]^2}
\sum_{q\ne0}\Delta K(q;r_*)|u_q|^2\\
&+\mathcal{R}[\boldsymbol{\rho}]
\end{aligned}
\tag{20}
$$

where $\mathcal R$ is a smooth correction whose energy expansion starts at third order. In a uniform state, all Fourier components $u_q$ at nonzero wave vectors vanish. Both the nonlocal correction and its first variation therefore vanish, leaving the uniform energy and equation of state unchanged.

Let $\rho_i=r+\eta_i$. For $q\ne0$, we have $u_q=h'(r)\eta_q+O(\|\boldsymbol{\eta}\|^2)$, so that in $|u_q|^2$ the factor $[h'(r)]^2$ cancels the corresponding factor in the denominator of Eq. [(20)](#eq-nrc-general). As long as the nonlocal correction kernel $W(q;r)=\Delta K(q;r)/[h'(r)]^2$ is continuous in $r$, changes in the reference density do not affect the second-order energy. We thus obtain

<a id="eq-match"></a>

$$
K_{\mathrm{NRC}}(q;r)
=K(0;r)+\Delta K(q;r)=K(q;r)
\tag{21}
$$

This relation holds for all $q$, including zero. Given the exact equation of state and static response of the uniform chain, NRC therefore restores the exact linear response at every wave vector.

The linear response leaves some freedom in the choice of $h$ and $r_*$. We choose both quantities according to the symmetries of each model and set $\mathcal R=0$.

In the TFIM, reversing the sign of $\rho_i$ independently at any site leaves the internal energy functional unchanged [@mao_testing_2021]. We therefore use the squared density $u_i=\rho_i^2$ and the root-mean-square density $r_*=(L^{-1}\sum_i\rho_i^2)^{1/2}$. For $r_*>0$, the corrected functional is

<a id="eq-nrcising"></a>

$$
F_{\mathrm{NRC}}^{\mathrm{I}}=F_{\mathrm{LDA}}^{\mathrm{I}}
+\frac{1}{8Lr_*^2}\sum_{q\ne0}
\Delta K_{\mathrm{I}}(q;r_*)|u_q|^2
\tag{22}
$$

In the Potts chain, the transverse-field operator has eigenvalues $1,-1/2,-1/2$, so no unitary transformation can reverse its sign. We use the density itself and its spatial mean $\bar\rho=L^{-1}\sum_i\rho_i$, which gives

<a id="eq-nrcpotts"></a>

$$
F_{\mathrm{NRC}}^{\mathrm{P}}=F_{\mathrm{LDA}}^{\mathrm{P}}
+\frac{1}{2L}\sum_{q\ne0}
\Delta K_{\mathrm{P}}(q;\bar\rho)|\rho_q|^2
\tag{23}
$$

To examine how the coupling strength between sites varies with distance, we take the inverse Fourier transform of the stiffness,

<a id="eq-realspace"></a>

$$
K_{ij}(r)=\frac{1}{L}\sum_q e^{iq(i-j)}K(q;r)
\tag{24}
$$

The LDA contributes only the diagonal term $K(0;r)\delta_{ij}$ to the stiffness matrix. The off-diagonal elements thus come entirely from the nonlocal response correction. In the thermodynamic limit, the inverse Fourier transforms of the nonanalytic terms in Eq. [(12)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-critical) give the asymptotic behavior of the critical stiffness matrix elements at large site separations $\ell=|i-j|$,

<a id="eq-tails"></a>

$$
K_{ij}^{\mathrm{I}}(r_c)\sim-\frac{\pi}{2\ell\log^2\ell},
\qquad
K_{ij}^{\mathrm{P}}(r_c)\sim-\frac{C_{\mathrm{P}}}{\ell^{7/5}}
\tag{25}
$$

where $C_{\mathrm{P}}>0$. At criticality, the long-range couplings in both models decay slowly with distance. The coupling between any two distant sites is weak, yet many such couplings can make a large combined contribution to the stiffness. In the numerical experiments below, we progressively shorten the range of the functional at fixed uniform stiffness to examine how long-range couplings affect the accuracy of density predictions.
