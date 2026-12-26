---
bibliography: ../../tex/v2.0/references.bib
---

## D. Second-order response and residual error

<a id="sec-secondorder"></a>

Different forms of the NRC functional can restore the exact linear response yet predict different higher-order changes in the density. Given the static response function at each background field, which parts of the second-order density change can we determine?

Consider an external field $g_i=g+\lambda v_i$ on a finite periodic chain. Keeping the spatial profile $\boldsymbol v$ fixed, we expand the density in powers of the modulation amplitude $\lambda$,

<a id="eq-response"></a>

$$
\boldsymbol{\rho}=r\mathbf{1}+\lambda\boldsymbol{a}+\lambda^2\boldsymbol{b}+O(\lambda^3),
\qquad \boldsymbol{a}=\chi\boldsymbol{v}
\tag{26}
$$

Here $a_i$ and $b_i$ are the first- and second-order coefficients in the density expansion, respectively. The corresponding first- and second-order density changes are $\lambda a_i$ and $\lambda^2 b_i$ at site $i$. If an approximate functional gives the correct density in the uniform background field, the density error after applying the modulation is

<a id="eq-error"></a>

$$
\boldsymbol{\rho}_{\mathrm{app}}-\boldsymbol{\rho}
=\lambda(\chi_{\mathrm{app}}-\chi)\boldsymbol{v}+O(\lambda^2)
\tag{27}
$$

By Eq. [(21)](05-IIC-Nonlocal-response-correction.md#eq-match), the first-order density error of NRC vanishes for any modulation profile. Thus, given the exact equation of state and static response function of the uniform chain, the density error at fixed ring length $L$ and background field $g$ is $O(\lambda^2)$.

To identify the source of the residual error, we substitute Eq. [(26)](#eq-response) into Eq. [(5)](03-IIA-Spin-models-and-static-response.md#eq-euler) and retain terms through second order in $\lambda$.
Defining the third derivatives of the functional at uniform density by $T_{ijk}=\partial^3F/\partial\rho_i\partial\rho_j\partial\rho_k$, we obtain

<a id="eq-nonlinear"></a>

$$
b_i=-\frac12\sum_{jkl}\chi_{ij}T_{jkl}a_k a_l
\tag{28}
$$

The stiffness matrix at a single uniform density does not determine all the third derivatives $T_{ijk}$ of the functional. However, knowing how the static response function varies with the uniform background field suffices to determine the second-order change in the mean density of the chain.

To distinguish changes in the mean density from the redistribution of density among sites, we decompose $b_i$ into a uniform component $\bar b=L^{-1}\sum_i b_i$ and a nonuniform component $b_{i,\perp}=b_i-\bar b$. The root-mean-square values of the second-order coefficient $b_i$ and its nonuniform component $b_{i,\perp}$ over all sites are, respectively,

<a id="eq-r2"></a>

$$
R_2=\operatorname{rms}_i b_i,
\qquad
R_{2,\perp}=\operatorname{rms}_i(b_{i,\perp})
\tag{29}
$$

Let $E(g,\lambda)$ denote the ground-state energy in the modulated field. The static response to a given field profile $\boldsymbol v$ is

<a id="eq-projected"></a>

$$
\chi_v(g)
=\frac{\boldsymbol{v}^{\mathsf{T}}\chi(g)\boldsymbol{v}}{L}
=-\frac{1}{L}
\left.\frac{\partial^2 E(g,\lambda)}{\partial\lambda^2}
\right|_{\lambda=0}
\tag{30}
$$

The mean density, in turn, is $\bar\rho=-L^{-1}\partial_g E$. If the ground-state energy $E(g,\lambda)$ is sufficiently smooth in $g$ and $\lambda$, we can interchange the order of $\partial_g$ and $\partial_\lambda^2$. Using $\bar b=\tfrac12\partial_\lambda^2\bar\rho|_{\lambda=0}$ and the orthogonality of the uniform and nonuniform components, we obtain

<a id="eq-slope"></a>

$$
\bar b=\frac12\frac{d\chi_v}{dg},
\qquad
R_2^2=\frac14\left(\frac{d\chi_v}{dg}\right)^2
+R_{2,\perp}^2
\tag{31}
$$

Equation [(31)](#eq-slope) holds for the exact functional and for approximate functionals that satisfy the smoothness condition. Matching $\chi_v$ at a single field strength does not ensure that its slope is correct. NRC reproduces $\chi_v(g)$ exactly throughout the range of uniform fields considered and therefore also gives its exact derivative with respect to the background field. Hence

<a id="eq-uniform-cancellation"></a>

$$
\bar b^{\mathrm{NRC}}=\bar b,
\qquad
b_i^{\mathrm{NRC}}-b_i
=b_{i,\perp}^{\mathrm{NRC}}-b_{i,\perp}
\tag{32}
$$

However large the second-order change in the mean density, it cancels exactly when we calculate the NRC prediction error. The residual second-order density error comes entirely from the error in predicting the nonuniform component $b_{i,\perp}$.
