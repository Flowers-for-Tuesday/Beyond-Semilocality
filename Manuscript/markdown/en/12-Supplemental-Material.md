---
bibliography: ../../tex/v2.0/references.bib
---

# Supplemental Material

<a id="sec-a"></a>

## A. Static response of the spin chains

Constructing the NRC functional in the main text requires the equation of state and the static response function $\chi(q;g)$ of the uniform chain. Following the notation of [Sec. II.A](03-IIA-Spin-models-and-static-response.md#sec-theory) in the main text, we consider a uniform field $g$ applied to a periodic chain of $L$ sites. We assume a nondegenerate ground state $|0\rangle$ with energy $E_0$. Defining $O_q=\sum_j e^{-iqj}O_j$ for $q=2\pi n/L$, we have

$$
e(g)=E_0/L,\qquad
r(g)=-e'(g)=\langle0|O_{q=0}|0\rangle/L,\qquad
f_{\mathrm{hom}}(r)=e(g)+gr
\tag{A1}
$$

Let $Q=I-|0\rangle\langle0|$ and $G=Q(H-E_0)^{-1}_{\perp}Q$, where the inverse is taken only on the subspace orthogonal to the ground state. Differentiating the ground-state eigenvalue equation with respect to the local field $g_j$ gives $Q|\partial_{g_j}0\rangle=GO_j|0\rangle$. Translation and inversion symmetry yield the following expressions for the elements of the static response matrix and their Fourier transform [@kubo1957]

$$
\begin{aligned}
\chi_{ij}&=2\operatorname{Re}\langle0|O_i G O_j|0\rangle,\\
\chi(q;g)&=\frac{2}{L}\langle0|O_{-q}G O_q|0\rangle\\
&=\frac{2}{L}\sum_{n>0}
\frac{|\langle n|O_q|0\rangle|^2}{E_n-E_0}
\end{aligned}
\tag{A2}
$$

In the even-parity ground state of the TFIM at positive transverse field, the Jordan–Wigner fermions obey antiperiodic boundary conditions. The allowed wave vectors are $k=(2m+1)\pi/L$ [@pfeuty1970]. We define

$$
\begin{gathered}
A_k=g-\cos k,\qquad B_k=\sin k,\qquad
D_k=\sqrt{A_k^2+B_k^2},\\
(\cos\theta_k,\sin\theta_k)=(A_k,B_k)/D_k
\end{gathered}
\tag{A3}
$$

The Bogoliubov transformation gives a quasiparticle excitation energy of $2D_k$. From the ground-state energy and its derivatives with respect to the field, we obtain

$$
e_{\mathrm I,L}=-\frac1L\sum_k D_k,\qquad
r_{\mathrm I,L}=\frac1L\sum_k\frac{A_k}{D_k},\qquad
\chi_{\mathrm I,L}(0;g)=\frac1L\sum_k\frac{B_k^2}{D_k^3}
\tag{A4}
$$

When the density operator $\sigma_j^x=1-2c_j^\dagger c_j$ acts on the ground state, the only excited states it generates are two-quasiparticle states. For a pair with wave vectors $k$ and $-k-q$, the squared modulus of the matrix element of $O_q$ is $4\sin^2[(\theta_k+\theta_{k+q})/2]$. Accounting for the fact that the sum over all $k$ counts each pair twice, we reduce Eq. (A2) to

$$
\chi_{\mathrm I,L}(q;g)=\frac1L\sum_k
\frac{1-(A_kA_{k+q}-B_kB_{k+q})/(D_kD_{k+q})}
{D_k+D_{k+q}}
\tag{A5}
$$

At $q=0$, Eq. (A5) reproduces the result in Eq. (A4) for $\chi_{\mathrm I,L}(0;g)$.

For the three-state Potts chain, we perform exact diagonalization (ED) in the zero-charge sector with even charge-conjugation parity. The ground state gives the uniform equation of state through Eq. (A1). To avoid the sum over excited states in Eq. (A2), we solve the following linear equation in the momentum sector containing $O_q|0\rangle$,

$$
\begin{aligned}
(H-E_0+|0\rangle\langle0|)|x_q\rangle
&=QO_q|0\rangle,\\
\chi_{\mathrm P,L}(q;g)
&=\frac{2}{L}\operatorname{Re}
\langle0|O_{-q}|x_q\rangle
\end{aligned}
\tag{A6}
$$

The ground-state projector on the left ensures a unique solution. At $q=0$, the projector $Q$ on the right removes the ground-state component $Lr|0\rangle$. For $q\ne0$, translational symmetry ensures that $O_q|0\rangle$ is already orthogonal to the ground state. We can thus evaluate $\chi_{\mathrm P,L}(q;g)$ directly without computing the individual excited states.


<a id="sec-b"></a>

## B. Critical scaling of the stiffness

The analysis of finite-range functionals in Sec. II.B of the main text uses two results for each model. We first derive the long-wavelength stiffness at criticality and then determine how the stiffness correction scales near the critical point.

<a id="sec-b-critical"></a>

In the thermodynamic limit, we replace the sum in Eq. (A5), $L^{-1}\sum_k$, by the integral $\int_{-\pi}^{\pi}dk/(2\pi)$. At the Ising critical point $g=1$, the low-energy dispersion satisfies $D_k\simeq |k|$. In the interval $|q|\ll |k|\ll1$, the integrand approaches $1/|k|$. Adding the contributions from both sides of the gapless point gives

$$
\chi_{\mathrm I}(q;1)
=\frac{1}{\pi}\log(\Lambda/|q|)+O(1)
$$

where $\Lambda$ is a microscopic wave-vector scale.

The different long-wavelength divergences of the two static response functions follow from the scaling of density correlations. At criticality, the connected correlation function of the density operator has the long-distance form [@sondhi_continuous_1997; @zou_conformal_2020; @lencses_excited_2014]

<a id="eq-correlator"></a>

$$
\langle O(x,\tau)O(0,0)\rangle_c
\sim \frac{A}{(x^2+c^2\tau^2)^{x_\varepsilon}}
\tag{B1}
$$

where $\tau$ is imaginary time, $c$ is the excitation velocity, and $x_\varepsilon$ is the scaling dimension of the energy density.

Fourier transformation of the connected correlation function in space followed by integration over imaginary time gives $\chi(q;1)$. Oscillations of the Fourier factor effectively cut off contributions from distances beyond $1/|q|$. The singular part of $\chi(q;1)$ is therefore proportional to the radial integral $\int_a^{1/|q|}du\,u^{1-2x_\varepsilon}$, where $u=\sqrt{x^2+c^2\tau^2}$ and $a$ is a microscopic cutoff length.

In the Ising chain, $x_\varepsilon=1$ gives a logarithmic divergence, in agreement with Eq. (A5). In the Potts chain, $x_\varepsilon=4/5$ gives the power-law divergence $\chi_{\mathrm P}(q;1)\propto |q|^{-2/5}$. Taking the reciprocal of $\chi(q;1)$ yields the critical stiffnesses in Eq. [(12)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-critical) of the main text.

<a id="sec-b-crossover"></a>

Near criticality, the relative LDA density error depends on the size of the stiffness correction $\Delta K$ compared with the uniform stiffness $K(0;r)$. To compare the two models, we approach the critical point from either side of the transition at a fixed nonzero value of $q\xi$.

For the Ising chain, let $m=|g-1|$. Since $\xi\propto m^{-1}$ [@pfeuty1970], we can write $q=ms$ and hold $s$ fixed. In Eq. (A5), the region $m,|q|\ll |k|\ll1$ contributes the same leading term to $\chi_{\mathrm I}(0;g)$ and $\chi_{\mathrm I}(ms;g)$, namely $\pi^{-1}\log(1/m)$. The logarithmic divergences cancel in the difference, and contributions from momenta far from the gapless point vanish as $q\to0$.

To evaluate the remaining difference, we use the low-energy approximation $D_k\simeq\sqrt{k^2+m^2}$ and introduce an imaginary frequency $\omega$. We can then write the low-energy contribution to Eq. (A5) as

$$
I(q)=2\int\frac{d\omega\,dk}{(2\pi)^2}
\frac{\omega^2+k(k+q)-m^2}
{(\omega^2+k^2+m^2)
[\omega^2+(k+q)^2+m^2]}
\tag{B2}
$$

We denote the two factors in the denominator by $U,V$ and combine them using the Feynman parameter identity

$$
\frac{1}{UV}=\int_0^1dx\,[xU+(1-x)V]^{-2}
$$

A shift of the integration variable brings the mass term in the denominator to the form $m^2+x(1-x)q^2$. We evaluate $I(0)-I(q)$ using the same ultraviolet cutoff for both integrals and then remove the cutoff to obtain

$$
\chi_{\mathrm I}(0;g)-\chi_{\mathrm I}(ms;g)
\longrightarrow
\frac{1}{2\pi}\int_0^1dx\,
\log[1+x(1-x)s^2]
$$

Since $K=1/\chi$, dividing the difference on the left by $\chi_{\mathrm I}(0;g)\chi_{\mathrm I}(ms;g)$ gives the stiffness correction. Using the logarithmically divergent term common to both response functions, we obtain

<a id="eq-crossover"></a>

$$
\log^2(1/m)\,\Delta K_{\mathrm I}(ms;r)
\longrightarrow
\frac{\pi}{2}\int_0^1 dx\,
\log[1+x(1-x)s^2]
\tag{B3}
$$

Thus, at fixed $q\xi$, the uniform stiffness of the Ising chain is of order $1/\log(1/m)$, whereas the stiffness correction is only of order $1/\log^2(1/m)$.

For the Potts chain, the correlation length obeys $\xi\propto |g-1|^{-5/6}$ [@lencses_excited_2014]. At $q=0$, the correlation length cuts off the radial integral associated with Eq. (B1), giving

$$
\chi_{\mathrm P}(0;g)
\propto\int_a^\xi du\,u^{-3/5}
\propto\xi^{2/5}
$$

Measuring spatial coordinates in units of $\xi$ makes the Fourier factor depend on the wave vector through the dimensionless variable $q\xi$. Single-parameter scaling then gives

<a id="eq-pottscross"></a>

$$
K_{\mathrm P}(q;r)
\simeq K_{\mathrm P}(0;r)\mathcal K_\pm(q\xi),
\qquad
K_{\mathrm P}(0;r)\propto\xi^{-2/5}
\tag{B4}
$$

where $\mathcal K_\pm(0)=1$ and the two signs distinguish the two sides of the transition.

Equations (B3) and (B4) show that the stiffness correction vanishes faster than the uniform stiffness in the Ising chain. In the Potts chain, the two quantities scale in the same way. Substituting these results into the relative LDA density error $\epsilon_{\mathrm{LDA}}=|\Delta K|/K(0;r)$ gives Eqs. [(17)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-lda-ising-error) and [(18)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-lda-potts-error) of the main text.


<a id="sec-c"></a>

## C. Variational solution of the NRC functional

In Eqs. [(22)](05-IIC-Nonlocal-response-correction.md#eq-nrcising) and [(23)](05-IIC-Nonlocal-response-correction.md#eq-nrcpotts) of the main text, varying the density at a single site changes the local value $u_i=h(\rho_i)$. It also changes the reference density $r_*$ and hence the nonlocal correction kernel. Both contributions enter the variation of the total energy.

In both models, $h(r_*)=L^{-1}\sum_i h(\rho_i)$. For $h'(r_*)\ne0$, we have

$$
\frac{\partial r_*}{\partial\rho_i}
=\frac{h'(\rho_i)}{Lh'(r_*)}
$$

Let $W(q;r_*)=\Delta K(q;r_*)/[h'(r_*)]^2$ and define

$$
P_i=\frac1L\sum_{q\ne0}
W(q;r_*)u_qe^{iqi},
\qquad
B=\frac1{2L}\sum_{q\ne0}
\partial_{r_*}W(q;r_*)|u_q|^2
\tag{C1}
$$

Differentiating the total energy $\mathcal E=F_{\mathrm{NRC}}-\sum_i g_i\rho_i$ and using $f'_{\mathrm{hom}}(\rho_i)=g(\rho_i)$ gives the Euler equations

$$
s_i=\frac{\partial\mathcal E}{\partial\rho_i}
=g(\rho_i)-g_i+h'(\rho_i)P_i
+\frac{h'(\rho_i)}{Lh'(r_*)}B=0
\tag{C2}
$$

For the Ising chain, $h(\rho)=\rho^2$, so the last two terms sum to $2\rho_iP_i+\rho_i B/(Lr_*)$. Evaluating $B$ requires differentiating both the numerator and the denominator of $W=\Delta K_{\mathrm I}/(4r_*^2)$. For the Potts chain, $h(\rho)=\rho$, and the last two terms sum to $P_i+B/L$.

In Eq. (C1), $B$ is a weighted sum of the squared moduli of the Fourier components at nonzero wave vectors. Near a uniform reference state, it first enters the Euler equations at second order. Holding the reference density fixed during the variation would omit this term’s contribution to the second-order change in the mean density.

We interpolate the data from Sec. A to avoid recalculating the equation of state and static response function of the uniform chain at every iteration. For each ring length, we work on an interval where $r(g)$ is strictly monotonic. Using the uniform stiffness $K(0;r)=dg/dr$ as the slope at each node, we construct a piecewise cubic Hermite interpolant of $g(r)$. Integrating the interpolated $g(r)$ gives $f_{\mathrm{hom}}(r)$, with the integration constant fixed by Eq. (A1).

For each wave vector, we interpolate $\Delta K(q;r)$ with a cubic spline and differentiate the same spline to obtain the derivative with respect to the reference density.

Starting from the LDA density $\rho_i^{(0)}=r(g_i)$, we minimize the total energy with L-BFGS-B subject to the density bounds. Each time we update the trial density, we recompute $r_*$, $u_q$, and $W$ before evaluating the energy gradient from Eqs. (C1) and (C2).

Near the minimum, we refine the density by solving the Euler equations for all sites simultaneously. We use the maximum absolute residual $\max_i|s_i|$ to check convergence to a self-consistent solution.


<a id="sec-d"></a>

## D. Second-order density response

In the external field $g_i=g+\lambda v_i$, we expand the density as $\rho_i=r+\lambda a_i+\lambda^2 b_i+O(\lambda^3)$. In [Sec. III.D](10-IIID-Critical-suppression-and-finite-size-scaling.md#sec-discovery) of the main text, we compare the second-order coefficients $b_i$ and $b_i^{\mathrm{NRC}}$ obtained from the spin chain and the NRC functional, respectively. We describe the two calculations in turn.

For finite rings small enough for exact diagonalization, perturbation theory gives the second-order coefficient $b_i$ directly. Let $B_i=O_i-rI$ and $V=\sum_i v_iB_i$. After subtraction of a constant, the perturbation is $-\lambda V$, with $\langle0|V|0\rangle=0$.

We use the operator $G$ defined in Sec. A to compute the first- and second-order corrections to the wave function in turn. Their components orthogonal to the ground state are

$$
|u\rangle=GV|0\rangle,\qquad
|w\rangle=GV|u\rangle
\tag{D1}
$$

Evaluating the density in the normalized ground state gives

$$
\begin{aligned}
a_i&=2\operatorname{Re}\langle0|B_i|u\rangle,\\
b_i&=\langle u|B_i|u\rangle
+2\operatorname{Re}\langle0|B_i|w\rangle
\end{aligned}
\tag{D2}
$$

In $\langle u|B_i|u\rangle$, the term $-r\langle u|u\rangle$ arises from normalization of the ground state. To evaluate Eq. (D1), we solve a projected equation of the form (A6) twice, first with right-hand side $QV|0\rangle$ and then with $QV|u\rangle$.

For longer Ising rings, we use a matrix polar decomposition to compute $b_i$ directly without constructing the many-body ground and excited states.

The matrix $M_0$ has diagonal entries $g$, superdiagonal entries $-1$, and boundary entry $(M_0)_{L1}=1$. All other entries vanish. Write $D_v=\operatorname{diag}(v_i)$ and $M=M_0+\lambda D_v$, and define

$$
P=(M^{\mathsf T}M)^{1/2},
\qquad J=MP^{-1}
$$

In the even-parity sector, $E_0=-\operatorname{Tr}P$. Differentiation with respect to the local field gives $\rho_i=J_{ii}$.

We use the subscripts $0,1,2$ for the coefficients in the expansions of $P$ and $J$ in powers of $\lambda$. Matching coefficients of equal powers in $P^2=M^{\mathsf T}M$ and $JP=M$ gives

$$
\begin{aligned}
P_0P_1+P_1P_0
&=M_0^{\mathsf T}D_v+D_vM_0,\\
P_0P_2+P_2P_0
&=D_v^2-P_1^2,\\
J_1&=(D_v-J_0P_1)P_0^{-1},\\
J_2&=-(J_1P_1+J_0P_2)P_0^{-1}
\end{aligned}
\tag{D3}
$$

In the eigenbasis of $P_0$, we divide each matrix element on the right-hand sides of the first two equations by the corresponding sum $D_k+D_{k'}$. This gives $P_1$ and $P_2$ in succession. The last two equations then yield $J_1$ and $J_2$. Returning to the site basis, we obtain $a_i=(J_1)_{ii}$ and $b_i=(J_2)_{ii}$.

For Potts rings with lengths ranging from $L=24$ to $128$, we compute the ground-state density $\rho_i(\lambda)$ using DMRG with periodic boundary conditions and bond dimensions of 96–192 [@white1992].

To extract the second-order coefficient $b_i$, we choose a step size $\delta=0.5L^{-6/5}$ and calculate the ground-state densities at positive and negative modulation amplitudes. We evaluate the central difference at two step sizes and extrapolate according to

$$
\begin{aligned}
b_i(\delta)
&=\frac{\rho_i(\delta)+\rho_i(-\delta)-2\rho_i(0)}
{2\delta^2},\\
b_i^{\mathrm{ext}}
&=\frac{4b_i(\delta)-b_i(2\delta)}{3}
\end{aligned}
\tag{D4}
$$

The central difference cancels all odd-order terms in the density expansion. Extrapolation then removes the $O(\delta^2)$ truncation error. The finite bond dimension and the numerical precision of the ground-state densities still limit the accuracy of $b_i^{\mathrm{ext}}$.

To obtain the NRC coefficient $b_i^{\mathrm{NRC}}$, we expand the Euler equations of Sec. C in powers of the modulation amplitude. For the zero-mean modulations used in the main text, the Fourier components of the first-order coefficient $a_i$ satisfy $a_q=\chi(q;g)v_q$. Since the first-order density change has zero spatial mean, the reference density $r_*$ first changes at second order.

At second order, the term containing $B$ in Eq. (C2) contributes equally at all sites and hence affects only the uniform component. By Eq. [(31)](06-IID-Second-order-response-and-residual-error.md#eq-slope) of the main text, the second-order coefficient in the expansion of the mean density satisfies

$$
\bar b^{\mathrm{NRC}}=\frac12\frac{d\chi_v}{dg}
$$

At nonzero wave vectors, $u_q$ starts at first order. Changes in the reference density therefore first affect $P_i$ at third order. To compute the nonuniform component of $b_i^{\mathrm{NRC}}$, it suffices to set $r_*=r$ and expand $g(\rho_i)$ and $h'(\rho_i)P_i$ in Eq. (C2) through second order.

Write $(\mathcal Da)_q=\Delta K(q;r)a_q$ and let $[a^2]_q$ denote the Fourier component of $a_i^2$. For $q\ne0$, substituting the density map for each model gives

$$
\begin{aligned}
b_q^{\mathrm{NRC,I}}
={}&-\frac{\chi_{\mathrm I}(q;g)}2
\left\{
\left[\partial_r K_{\mathrm I}(0;r)
+\frac{\Delta K_{\mathrm I}(q;r)}r\right]
[a^2]_q
+\frac2r[a(\mathcal D_{\mathrm I}a)]_q
\right\},\\
b_q^{\mathrm{NRC,P}}
={}&-\frac{\chi_{\mathrm P}(q;g)}2
\,\partial_r K_{\mathrm P}(0;r)[a^2]_q
\end{aligned}
\tag{D5}
$$

In the Potts chain, $h(\rho)=\rho$, so the nonuniform component of $b_i^{\mathrm{NRC}}$ arises solely from the nonlinearity of the uniform equation of state $g(r)$. In the Ising chain, $h(\rho)=\rho^2$, and the squared density introduces two additional terms involving the stiffness correction.

Taking the inverse Fourier transform of Eq. (D5) allows us to compare $b_{i,\perp}^{\mathrm{NRC}}$ with $b_{i,\perp}$ site by site. We then use Eq. [(40)](10-IIID-Critical-suppression-and-finite-size-scaling.md#eq-c2) of the main text to calculate the error coefficient $C_2$.
