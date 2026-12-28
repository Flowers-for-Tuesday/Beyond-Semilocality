---
bibliography: ../../tex/v2.0/references.bib
---

## B. Critical constraints on finite-range functionals

<a id="sec-range"></a>

When the density varies slowly in space, a natural way to improve the LDA is to consider density differences between adjacent sites.
For the TFIM, the generalized gradient approximation (GGA) proposed by Mao et al. takes the form [@mao_testing_2021]

<a id="eq-gga"></a>

$$
F_{\mathrm{GGA}}=F_{\mathrm{LDA}}+
J_{\mathrm{eff}}\sum_i(\rho_i^2-\rho_{i+1}^2)^2
\tag{10}
$$

where $J_{\mathrm{eff}}=0.35$ was determined by fitting ground-state energies. Using squared densities ensures that changing the sign of the density at any one site leaves the energy unchanged.
We set $\rho_i=r+\eta_i$ and retain terms to first order in $\boldsymbol{\eta}$.
Comparing the resulting second-order energy with Eq. [(9)](03-IIA-Spin-models-and-static-response.md#eq-expansion) gives

<a id="eq-kgga"></a>

$$
K_{\mathrm{GGA}}(q;r)=K(0;r)+32J_{\mathrm{eff}}r^2\sin^2(q/2)
\tag{11}
$$

This gradient correction vanishes for a uniform density. For a slowly varying density, it is proportional to $q^2$.

Figure [1](#fig-stiffness) shows what happens as the gap closes in the TFIM. At $g=0.92$, the exact solution and the GGA yield the same finite stiffness at $q=0$ and agree closely at small $q$. At $g=1$, both give zero uniform stiffness, yet their long-wavelength stiffnesses differ markedly.

<a id="fig-stiffness"></a>

![Figure 1. Long-wavelength stiffness of the infinite Ising chain](figures/fig-1-stiffness.png)

**Figure 1** Long-wavelength stiffness of the infinite Ising chain. The solid curves show the exact stiffness obtained from the static response function in the thermodynamic limit using Eq. [(8)](03-IIA-Spin-models-and-static-response.md#eq-stiffness-response). Details of the calculation are given in [Sec. A of the Supplemental Material](12-Supplemental-Material.md#sec-a). The dashed curves show the nearest-neighbor GGA results from Eq. [(11)](#eq-kgga). At each field strength, the two give the same uniform stiffness. At $g=1$, the GGA severely underestimates the energy cost of long-wavelength density fluctuations.

This discrepancy arises from the long-wavelength behavior of the static response function $\chi(q;1)$ at criticality. In both models, the scaling dimension $x_\varepsilon$ of the energy density determines how rapidly density correlations decay with distance. For the Ising chain, $x_\varepsilon=1$, and $\chi_{\mathrm I}(q;1)$ diverges logarithmically. For the Potts chain, $x_\varepsilon=4/5$, and $\chi_{\mathrm P}(q;1)$ exhibits a power-law divergence proportional to $|q|^{-2/5}$ [@vongehlen1986; @lencses_excited_2014]. For the derivation, see [Sec. B of the Supplemental Material](12-Supplemental-Material.md#sec-b).

Since $K=1/\chi$, the critical stiffnesses in the thermodynamic limit have the following asymptotic forms as $|q|\to0$,

<a id="eq-critical"></a>

$$
\begin{aligned}
K_{\mathrm{I}}(q;r_c)&\sim\frac{\pi}{\log(\Lambda/|q|)},\\
K_{\mathrm{P}}(q;r_c)&\sim A_{\mathrm{P}}|q|^{2/5}
\end{aligned}
\tag{12}
$$

where $r_c$ is the critical density of the respective model, $\Lambda$ is a microscopic wave-vector scale, and $A_{\mathrm{P}}>0$. The two critical stiffnesses approach zero in different ways, but both decay more slowly than $q^2$. This explains the discrepancy in Fig. [1](#fig-stiffness). Although the nearest-neighbor GGA gives the correct uniform stiffness at criticality, its long-wavelength stiffness is proportional to $q^2$. It therefore underestimates the energy cost of long-wavelength density fluctuations.

Can we reproduce the exact stiffness by extending the range of the functional while keeping it finite?

We define the spatial range of a functional as the largest separation between sites for which $K_{ij}$ can be nonzero at uniform density. We denote this separation by $R$. This definition also applies to functionals containing products of densities at multiple sites.
After Fourier transformation, the coupling between two sites separated by $\ell$ contributes a term proportional to $\cos(\ell q)$ to the stiffness.
Adding the $R=0$ contribution, $K(0;r)$, we find that any translationally invariant functional of range $R$ satisfies

<a id="eq-range"></a>

$$
\begin{aligned}
K_R(q;r)-K(0;r)
&=2\sum_{\ell=1}^R b_\ell(r)[1-\cos(\ell q)]\\
&=q^2\sum_{\ell=1}^R\ell^2 b_\ell(r)+O(q^4)
\end{aligned}
\tag{13}
$$

Conversely, Eq. [(13)](#eq-range) gives the condition under which a finite-range functional can reproduce the exact stiffness at every wave vector.
Suppose that at the critical density $r_c$, the exact stiffness $K(q;r_c)$ can be represented for all wave vectors $q$ by a single even trigonometric polynomial of degree at most $R$. Suppose also that $R$ remains fixed as the system size increases. We can then construct the functional

<a id="eq-finite-example"></a>

$$
F_R[\boldsymbol{\rho}]=F_{\mathrm{LDA}}[\boldsymbol{\rho}]
+\frac12\sum_i\sum_{\ell=1}^{R} b_\ell(r_c)
(\rho_i-\rho_{i+\ell})^2
\tag{14}
$$

The added term vanishes for any uniform density. Since the LDA already gives the correct uniform stiffness, the second derivatives of the added term supply exactly the missing contribution $K(q;r_c)-K(0;r_c)$.
This functional of range $R$ therefore reproduces the static response function of the critical state at every wave vector. Where the stiffness $K$ vanishes, it also reproduces the divergence of $\chi$. Quantum criticality alone does not require long-range couplings. Whether they are needed depends on how the critical stiffness varies with the wave vector.

Even if a finite-range functional cannot reproduce the exact stiffness at every wave vector, it may accurately predict the density changes induced by a long-wavelength field. Away from criticality, the correlation length is finite and $\chi(0;g)$ is finite and nonzero. The exact stiffness then has an analytic expansion in even powers of the wave vector about $q=0$. For any fixed finite $R$, the stiffness in Eq. [(13)](#eq-range) has an expansion of the same form. Matching the coefficient of $q^2$ therefore reduces the long-wavelength stiffness error from $O(q^2)$ to $O(q^4)$. This explains why, away from criticality, finite-range functionals often predict the induced density-wave amplitude accurately when the field wavelength is much longer than the correlation length.

Although a functional of fixed finite range cannot reproduce the critical stiffness of either model exactly, the two forms of nonanalyticity may lead to different prediction errors in the two models.

So far we have considered the limit $q\to0$ at the critical point. To compare density prediction errors in the two models near criticality, we now approach the critical point from either side of the transition while holding $q\xi$ at a nonzero constant. The modulation wavelength thus remains comparable to the correlation length $\xi$.

In the critical crossover regime, the uniform stiffness $K(0;r)$ is still positive. The LDA, for example, gives the exact uniform stiffness but neglects the wave-vector-dependent part of the stiffness,

<a id="eq-delta"></a>

$$
\Delta K(q;r)=K(q;r)-K(0;r)
\tag{15}
$$

In the linear-response limit, the amplitude of the density wave induced by a field of wave vector $q$ is inversely proportional to the stiffness. Thus, if a finite-range functional gives a stiffness $K_R(q;r)>0$, the relative error in the density-wave amplitude is

<a id="eq-relative-response"></a>

$$
\epsilon_R(q;r)
=\frac{|K_R(q;r)-K(q;r)|}{K_R(q;r)}
\tag{16}
$$

Substituting the LDA stiffness $K(0;r)$ into Eq. [(16)](#eq-relative-response) gives $\epsilon_{\mathrm{LDA}}=|\Delta K(q;r)|/K(0;r)$. For the Ising chain, let $m=|g-1|$. At fixed $q\xi$, $\chi_{\mathrm I}(0;g)$ and $\chi_{\mathrm I}(q;g)$ share the same logarithmically divergent term. The uniform stiffness is therefore of order $1/\log(1/m)$, whereas the stiffness correction $\Delta K$ is only of order $1/\log^2(1/m)$. It follows that

<a id="eq-lda-ising-error"></a>

$$
\epsilon_{\mathrm{LDA}}^{\mathrm I}
=O\!\left(\frac{1}{\log(1/m)}\right)
\tag{17}
$$

For the Potts chain, the leading term in the stiffness already depends on the wave vector. Both $\Delta K$ and the uniform stiffness are of order $\xi^{-2/5}$, so that

<a id="eq-lda-potts-error"></a>

$$
\epsilon_{\mathrm{LDA}}^{\mathrm P}
\simeq\left|\mathcal K_\pm(q\xi)-1\right|
\tag{18}
$$

where $\mathcal K_\pm$ are the stiffness scaling functions on the two sides of the transition and satisfy $\mathcal K_\pm(0)=1$. The scaling relations are derived in [Sec. B of the Supplemental Material](12-Supplemental-Material.md#sec-b).

Thus, when the modulation wavelength is comparable to the correlation length, the relative LDA error in the Ising chain slowly vanishes as $m\to0$. In the Potts chain, it generally approaches a nonzero value. A finite-range functional may therefore predict the induced density-wave amplitude accurately in the Ising chain even if it describes the wave-vector dependence of the stiffness poorly. In the Potts chain, neglecting $\Delta K$ introduces an error in the leading term of the stiffness and may thus lead to larger density prediction errors.
