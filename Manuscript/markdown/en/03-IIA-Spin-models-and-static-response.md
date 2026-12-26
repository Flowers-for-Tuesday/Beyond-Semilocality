---
bibliography: ../../tex/v2.0/references.bib
---

# II. THEORETICAL FRAMEWORK

<a id="sec-theory"></a>

## A. Spin models and static response

Consider a one-dimensional periodic chain of $L$ sites at zero temperature.
We set both the lattice spacing and the exchange coupling strength to 1. At site $i$, the external field $g_i$ couples to the operator $O_i$. The Hamiltonian and the corresponding density are

<a id="eq-density"></a>

$$
H[\boldsymbol{g}]=H_{\mathrm{int}}-\sum_i g_i O_i,\qquad
\rho_i=\langle O_i\rangle=-\frac{\partial E_0}{\partial g_i}
\tag{1}
$$

where $E_0$ is the ground-state energy. The last equality follows from the Hellmann–Feynman theorem [@wu_linking_2006; @alcaraz_density_2007].

In terms of Pauli matrices, the TFIM Hamiltonian is

<a id="eq-ising"></a>

$$
H_{\mathrm{I}}=-\sum_i \sigma_i^z\sigma_{i+1}^z-\sum_i g_i\sigma_i^x
\tag{2}
$$

Here $O_i=\sigma_i^x$, and the density is the transverse magnetization $\langle\sigma_i^x\rangle\in[-1,1]$ [@mao_testing_2021].
For the three-state Potts chain, the Hamiltonian is

<a id="eq-potts"></a>

$$
\begin{aligned}
H_{\mathrm{P}}={}&-\tfrac12\sum_i(Z_i Z_{i+1}^\dagger+Z_i^\dagger Z_{i+1}) \\
&-\tfrac12\sum_i g_i(X_i+X_i^\dagger)
\end{aligned}
\tag{3}
$$

where $Z|a\rangle=e^{2\pi ia/3}|a\rangle$ and $X|a\rangle=|(a+1)\bmod 3\rangle$ for $a=0,1,2$.
The operator coupled to the field is $O_i=(X_i+X_i^\dagger)/2$, and the corresponding density $\langle X_i+X_i^\dagger\rangle/2$ lies in the interval $[-1/2,1]$.

In the thermodynamic limit, increasing the uniform positive transverse field $g$ drives both chains through a continuous quantum phase transition from the ordered phase to the paramagnetic phase at $g_c=1$ [@pfeuty1970; @wu1982; @vongehlen1986]. Although the transverse density is not the order parameter of the transition, its critical fluctuations reflect those of the energy density. We can therefore compare the response of the same physical quantity in two universality classes.

We separate the ground-state energy into the internal energy and the energy of coupling to the external field. The Legendre–Fenchel transform of $E_0$ gives [@lieb1983]

<a id="eq-legendre"></a>

$$
\begin{aligned}
F[\boldsymbol{\rho}]&=\sup_{\boldsymbol{g}}\bigl\{E_0[\boldsymbol{g}]+\boldsymbol{g}\cdot\boldsymbol{\rho}\bigr\},\\
E_0[\boldsymbol{g}]&=\min_{\boldsymbol{\rho}}\bigl\{F[\boldsymbol{\rho}]-\boldsymbol{g}\cdot\boldsymbol{\rho}\bigr\}
\end{aligned}
\tag{4}
$$

The first equation defines the internal energy functional $F$, which is independent of the external field. The second identifies the density that minimizes the total energy in a given field as the ground-state density.
If the minimum lies in the interior of the density domain and the functional is differentiable there, the density satisfies

<a id="eq-euler"></a>

$$
\frac{\partial F}{\partial\rho_i}=g_i
\tag{5}
$$

In a uniform field, we denote the ground-state energy per site by $e(g)=E_0[g\mathbf{1}]/L$ and the uniform density by $r(g)=-e'(g)$, where $\mathbf{1}$ is the vector with all entries equal to 1. On any interval where $r(g)$ is strictly monotonic in the field strength, we can invert this relation to obtain the field $g(r)$ as a function of density. The internal energy per site and its derivative are then

<a id="eq-hom"></a>

$$
f_{\mathrm{hom}}(r)=e(g(r))+g(r)r,\qquad f_{\mathrm{hom}}'(r)=g(r)
\tag{6}
$$

For the TFIM, the gap $2|g-1|$ closes at $g_c$, where $e_{\mathrm I}=-4/\pi$ and $r_c=2/\pi$ [@pfeuty1970]. For the Potts chain, we obtain the uniform equation of state numerically.

Applying Eq. [(6)](#eq-hom) site by site to a nonuniform system gives the local density approximation [@alcaraz_density_2007; @mao_testing_2021],

<a id="eq-lda"></a>

$$
F_{\mathrm{LDA}}[\boldsymbol{\rho}]=\sum_i f_{\mathrm{hom}}(\rho_i),\qquad
\rho_i^{\mathrm{LDA}}=r(g_i)
\tag{7}
$$

Given the exact internal energy per site $f_{\mathrm{hom}}(r)$ of the uniform chain, the LDA yields the correct energy and density in any uniform field. In Eq. [(7)](#eq-lda), however, the density at each site depends only on the field at that site.

The effect of a change in the field at site $j$ on the density at site $i$ is described by the static response function $\chi_{ij}=\partial\rho_i/\partial g_j$. Differentiating both sides of Eq. [(5)](#eq-euler) with respect to the density gives the Hessian of the internal energy functional, $K_{ij}=\partial^2 F/\partial\rho_i\partial\rho_j$. Near a uniform state, $\delta\boldsymbol{\rho}=\chi\delta\boldsymbol{g}$ and $\delta\boldsymbol{g}=K\delta\boldsymbol{\rho}$.

By translational symmetry, the elements of both the static response matrix and the Hessian depend only on the separation between sites. The Fourier transform diagonalizes both matrices, so we can invert them separately at each wave vector. We use $\eta_q=\sum_j e^{-iqj}\eta_j$ with $q=2\pi n/L$ and a factor of $1/L$ in the inverse transform. When the static response matrix is invertible, we have

<a id="eq-hessian"></a>

$$
K(q;r)=\frac{1}{\chi(q;g(r))},\qquad
K(0;r)=\frac{dg}{dr}=f_{\mathrm{hom}}''(r)
\tag{8}
$$

For a small density variation $\boldsymbol{\eta}$, the internal energy has the expansion

<a id="eq-expansion"></a>

$$
\begin{aligned}
F[r\mathbf{1}+\boldsymbol{\eta}]={}&L\,f_{\mathrm{hom}}(r)+g(r)\sum_i\eta_i\\
&+\frac{1}{2L}\sum_q K(q;r)|\eta_q|^2
+O(\|\boldsymbol{\eta}\|^3)
\end{aligned}
\tag{9}
$$

For a density wave with zero spatial mean, the first-order term vanishes. At fixed amplitude, a larger $K(q;r)$ means that exciting the density wave costs more energy and that the chain responds more weakly to a field of the corresponding wavelength. We refer to $K(q;r)$ as the density-wave stiffness, or simply the stiffness. We call its value at zero wave vector the uniform stiffness.

The LDA assigns the same stiffness $K(0;r)$ to all wave vectors. To test this approximation, it suffices to calculate the static response of the uniform chain at each wave vector [@kubo1957]. For the TFIM, we use the Jordan–Wigner and Bogoliubov transformations to evaluate the contribution of two-quasiparticle excitations [@pfeuty1970]. For the Potts chain, we perform exact diagonalization (ED) in the zero-charge sector with even charge-conjugation parity and then solve the projected equation in the appropriate momentum sector. The calculations of the ground-state energy and static response in a uniform field for both models are given in [Sec. A of the Supplemental Material](12-Supplemental-Material.md#sec-a).

