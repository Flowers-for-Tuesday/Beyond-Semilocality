---
bibliography: ../../tex/v2.0/references.bib
---

# Supplemental Material

<a id="sec-a"></a>

## A. Static response of the spin chains

The NRC functional in the main text requires the equation of state of the uniform chain and its static response at each wave vector. Following the notation of [Sec. II.A](03-IIA-Spin-models-and-static-response.md#sec-theory) of the main text, consider a uniform field $g$ applied to a periodic chain of $L$ sites. Assume a nondegenerate ground state $|0\rangle$ with energy $E_0$. Writing $O_q=\sum_j e^{-iqj}O_j$ with $q=2\pi n/L$, we have

$$
e(g)=E_0/L,\qquad
r(g)=-e'(g)=\langle0|O_{q=0}|0\rangle/L,\qquad
f_{\mathrm{hom}}(r)=e(g)+gr
\tag{A1}
$$

Let $Q=I-|0\rangle\langle0|$ and $G=Q(H-E_0)^{-1}_{\perp}Q$, where the inverse is restricted to the subspace orthogonal to the ground state. Differentiating the ground-state eigenvalue equation with respect to the local field $g_j$ gives $Q|\partial_{g_j}0\rangle=GO_j|0\rangle$. Using translation and inversion symmetry, we can write the static response as [@kubo1957]

$$
\begin{aligned}
\chi_{ij}&=2\operatorname{Re}\langle0|O_i G O_j|0\rangle,\\
\chi(q;g)&=\frac{2}{L}\langle0|O_{-q}G O_q|0\rangle\\
&=\frac{2}{L}\sum_{n>0}
\frac{|\langle n|O_q|0\rangle|^2}{E_n-E_0}
\end{aligned}
\tag{A2}
$$

For the TFIM in a positive transverse field, the Jordan–Wigner fermions obey antiperiodic boundary conditions in the even-parity ground state. The allowed wave vectors are $k=(2m+1)\pi/L$ [@pfeuty1970]. We define

$$
\begin{gathered}
A_k=g-\cos k,\qquad B_k=\sin k,\qquad
D_k=\sqrt{A_k^2+B_k^2},\\
(\cos\theta_k,\sin\theta_k)=(A_k,B_k)/D_k
\end{gathered}
\tag{A3}
$$

After the Bogoliubov transformation, the quasiparticle excitation energy is $2D_k$. The ground-state energy and its derivatives with respect to the field give

$$
e_{\mathrm I,L}=-\frac1L\sum_k D_k,\qquad
r_{\mathrm I,L}=\frac1L\sum_k\frac{A_k}{D_k},\qquad
\chi_{\mathrm I,L}(0;g)=\frac1L\sum_k\frac{B_k^2}{D_k^3}
\tag{A4}
$$

Acting on the ground state, the density operator $\sigma_j^x=1-2c_j^\dagger c_j$ produces only two-quasiparticle states in addition to the ground state itself. For a pair of quasiparticles with wave vectors $k$ and $-k-q$, the squared modulus of the matrix element of $O_q$ is $4\sin^2[(\theta_k+\theta_{k+q})/2]$. Since the sum over all $k$ counts each pair twice, Eq. (A2) reduces to

$$
\chi_{\mathrm I,L}(q;g)=\frac1L\sum_k
\frac{1-(A_kA_{k+q}-B_kB_{k+q})/(D_kD_{k+q})}
{D_k+D_{k+q}}
\tag{A5}
$$

At $q=0$, Eq. (A5) reduces to the uniform static response in Eq. (A4).

For the three-state Potts chain, we perform exact diagonalization (ED) in the zero-charge sector with even charge-conjugation parity. We use the ground state to obtain the uniform equation of state in Eq. (A1). To avoid summing over all excited states in Eq. (A2), we solve a linear equation in the momentum sector containing $O_q|0\rangle$,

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

The ground-state projector in the first line ensures a unique solution. At $q=0$, the projector $Q$ on the right-hand side removes the ground-state component $Lr|0\rangle$. For $q\ne0$, translational symmetry ensures that $O_q|0\rangle$ is orthogonal to the ground state. This procedure gives the static response at each wave vector without explicitly computing all excited states.


<a id="sec-b"></a>

## B. Critical scaling of the stiffness

We derive the long-wavelength stiffness at criticality and the stiffness correction near criticality for both models. These results underlie the analysis of finite-range functionals in Sec. II.B of the main text.

<a id="sec-b-critical"></a>

In the thermodynamic limit, the sum in Eq. (A5) becomes an integral, with $L^{-1}\sum_k$ replaced by $\int_{-\pi}^{\pi}dk/(2\pi)$. At the Ising critical point $g=1$, the low-energy dispersion satisfies $D_k\simeq |k|$. In the interval $|q|\ll |k|\ll1$, the integrand approaches $1/|k|$. Adding the contributions from both sides of the gapless point gives

$$
\chi_{\mathrm I}(q;1)
=\frac{1}{\pi}\log(\Lambda/|q|)+O(1)
$$

where $\Lambda$ is a microscopic wave-vector scale.

The scaling of density correlations also explains the difference between the long-wavelength responses of the two models. At criticality, the connected correlation function of the density operator has the long-distance form [@sondhi_continuous_1997; @zou_conformal_2020; @lencses_excited_2014]

<a id="eq-correlator"></a>

$$
\langle O(x,\tau)O(0,0)\rangle_c
\sim \frac{A}{(x^2+c^2\tau^2)^{x_\varepsilon}}
\tag{B1}
$$

where $\tau$ is imaginary time, $c$ is the excitation velocity, and $x_\varepsilon$ is the scaling dimension of the energy density.

The static response is obtained by Fourier transformation in space and integration over imaginary time. Oscillations of the Fourier factor effectively cut off long-distance contributions at distances of order $1/|q|$. The singular part of the response is therefore proportional to the radial integral $\int_a^{1/|q|}du\,u^{1-2x_\varepsilon}$, where $u=\sqrt{x^2+c^2\tau^2}$ and $a$ is a microscopic cutoff length.

For the Ising chain, $x_\varepsilon=1$ gives a logarithmic divergence, in agreement with Eq. (A5). For the Potts chain, $x_\varepsilon=4/5$ gives the power-law divergence $\chi_{\mathrm P}(q;1)\propto |q|^{-2/5}$. Taking the reciprocals of these responses yields the critical stiffnesses of the two models in Eq. [(12)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-critical) of the main text.

<a id="sec-b-crossover"></a>

We next consider the vicinity of the critical point. The relative LDA density error depends on the size of the stiffness correction $\Delta K$ relative to the uniform stiffness $K(0;r)$. To compare the scaling behavior of the two models, we hold $q\xi$ at a nonzero constant as we approach the critical point from either side of the transition.

For the Ising chain, let $m=|g-1|$. Since $\xi\propto m^{-1}$ [@pfeuty1970], we can set $q=ms$ and hold $s$ fixed. In Eq. (A5), the region $m,|q|\ll |k|\ll1$ contributes the same leading term $\pi^{-1}\log(1/m)$ to the uniform response and the response at nonzero wave vector. In their difference, the logarithmic divergences cancel, and contributions from momenta far from the gapless point vanish as $q\to0$.

To evaluate this difference, we use the low-energy approximation $D_k\simeq\sqrt{k^2+m^2}$ and introduce an imaginary frequency $\omega$. The low-energy contribution to Eq. (A5) then takes the form

$$
I(q)=2\int\frac{d\omega\,dk}{(2\pi)^2}
\frac{\omega^2+k(k+q)-m^2}
{(\omega^2+k^2+m^2)
[\omega^2+(k+q)^2+m^2]}
\tag{B2}
$$

Denoting the two factors in the denominator by $U,V$, we use the Feynman parameter identity

$$
\frac{1}{UV}=\int_0^1dx\,[xU+(1-x)V]^{-2}
$$

to combine them. After a shift of the integration variable, the mass term in the denominator becomes $m^2+x(1-x)q^2$. Evaluating $I(0)-I(q)$ with a common ultraviolet cutoff and then removing the cutoff gives

$$
\chi_{\mathrm I}(0;g)-\chi_{\mathrm I}(ms;g)
\longrightarrow
\frac{1}{2\pi}\int_0^1dx\,
\log[1+x(1-x)s^2]
$$

Dividing this difference by the product of the two response functions yields the scaling relation for the stiffness correction,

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

When we measure spatial coordinates in units of $\xi$, the wave vector enters the Fourier factor through the dimensionless variable $q\xi$. Single-parameter scaling then gives

<a id="eq-pottscross"></a>

$$
K_{\mathrm P}(q;r)
\simeq K_{\mathrm P}(0;r)\mathcal K_\pm(q\xi),
\qquad
K_{\mathrm P}(0;r)\propto\xi^{-2/5}
\tag{B4}
$$

where $\mathcal K_\pm(0)=1$ and the two signs distinguish the two sides of the transition.

Equations (B3) and (B4) show that the stiffness correction vanishes faster than the uniform stiffness in the Ising chain, whereas the two quantities scale in the same way in the Potts chain. Substituting these results into the relative LDA density error $\epsilon_{\mathrm{LDA}}=|\Delta K|/K(0;r)$ gives Eqs. [(17)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-lda-ising-error) and [(18)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-lda-potts-error) of the main text.


<a id="sec-c"></a>

## C. Variational solution of the NRC functional

In Eqs. [(22)](05-IIC-Nonlocal-response-correction.md#eq-nrcising) and [(23)](05-IIC-Nonlocal-response-correction.md#eq-nrcpotts) of the main text, varying the density at one site changes both the local value $u_i=h(\rho_i)$ and, through the reference density $r_*$, the nonlocal correction kernel. The variation of the total energy must include both contributions.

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

In Eq. (C1), $B$ is a weighted sum of the squared moduli of the Fourier components at nonzero wave vectors. Near a uniform reference state, it first contributes to the Euler equations at second order. Holding the reference density fixed during the variation would omit its contribution to the second-order density response.

To avoid repeatedly computing the uniform equation of state and static response, we interpolate the data obtained in Sec. A. For each ring length, we work on an interval where $r(g)$ is strictly monotonic. Using the uniform stiffness $K(0;r)=dg/dr$ as the slope at each node, we construct a piecewise cubic Hermite interpolant of $g(r)$. Integrating the interpolated $g(r)$ gives $f_{\mathrm{hom}}(r)$, with the integration constant fixed by Eq. (A1).

At each wave vector, we interpolate $\Delta K(q;r)$ with a cubic spline. Differentiating the same spline gives the derivative of the stiffness correction with respect to the reference density.

Starting from the LDA density $\rho_i^{(0)}=r(g_i)$, we use L-BFGS-B to minimize the total energy within the allowed density range. After each update of the trial density, we recalculate $r_*$, $u_q$, and $W$ and then evaluate the energy gradient from Eqs. (C1) and (C2).

Near the energy minimum, we solve the Euler equations for all sites simultaneously to obtain the self-consistent density. We check convergence using the maximum absolute residual $\max_i|s_i|$.


<a id="sec-d"></a>

## D. Second-order density response

In the external field $g_i=g+\lambda v_i$, we expand the density as $\rho_i=r+\lambda a_i+\lambda^2 b_i+O(\lambda^3)$. In [Sec. III.D](10-IIID-Critical-suppression-and-finite-size-scaling.md#sec-discovery) of the main text, we compare the second-order coefficients $b_i$ and $b_i^{\mathrm{NRC}}$ obtained from the spin chain and the NRC functional, respectively. Here we describe how we calculate each coefficient.

For finite rings accessible to exact diagonalization, we can obtain the second-order density response directly from perturbation theory. Let $B_i=O_i-rI$ and $V=\sum_i v_iB_i$. After subtracting a constant, the perturbation is $-\lambda V$, with $\langle0|V|0\rangle=0$.

Using $G$ defined in Sec. A, we successively compute the parts of the first- and second-order wave function corrections orthogonal to the ground state,

$$
|u\rangle=GV|0\rangle,\qquad
|w\rangle=GV|u\rangle
\tag{D1}
$$

Evaluating the density expectation value in the normalized ground state gives

$$
\begin{aligned}
a_i&=2\operatorname{Re}\langle0|B_i|u\rangle,\\
b_i&=\langle u|B_i|u\rangle
+2\operatorname{Re}\langle0|B_i|w\rangle
\end{aligned}
\tag{D2}
$$

In $\langle u|B_i|u\rangle$, the term $-r\langle u|u\rangle$ comes from ground-state normalization. To evaluate Eq. (D1), we need only solve a projected equation of the form (A6) twice, with right-hand sides $QV|0\rangle$ and $QV|u\rangle$, respectively.

For longer Ising rings, matrix polar decomposition gives the second-order density response directly without explicit construction of the many-body ground and excited states.

Let $M_0$ have diagonal entries $g$, superdiagonal entries $-1$, and boundary entry $(M_0)_{L1}=1$, with all other entries zero. Write $D_v=\operatorname{diag}(v_i)$ and $M=M_0+\lambda D_v$, and define

$$
P=(M^{\mathsf T}M)^{1/2},
\qquad J=MP^{-1}
$$

In the even-parity sector, $E_0=-\operatorname{Tr}P$. Differentiation with respect to the local field gives $\rho_i=J_{ii}$.

We use subscripts $0,1,2$ to label the coefficients in the expansions of $P$ and $J$ in powers of $\lambda$. Equating like powers on both sides of $P^2=M^{\mathsf T}M$ and $JP=M$ gives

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

In the eigenbasis of $P_0$, we divide each matrix element on the right-hand sides of the first two equations by $D_k+D_{k'}$ to obtain $P_1$ and $P_2$ in succession. The last two equations then give $J_1$ and $J_2$. In the site basis, we obtain $a_i=(J_1)_{ii}$ and $b_i=(J_2)_{ii}$.

For Potts rings with $L=24$ to $128$, we calculate the ground-state density $\rho_i(\lambda)$ using DMRG with periodic boundary conditions and bond dimensions of 96–192 [@white1992].

To extract the second-order density response, we choose a step size $\delta=0.5L^{-6/5}$ and compute the ground-state densities at positive and negative modulation amplitudes. Central differences at two step sizes followed by extrapolation give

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

The central difference cancels the odd-order responses, and extrapolation removes the $O(\delta^2)$ truncation error. The accuracy of the resulting second-order coefficient $b_i^{\mathrm{ext}}$ is still limited by the finite bond dimension and the numerical precision of the ground-state densities.

Having obtained the second-order response of the spin chain, we calculate that of the NRC functional from the Euler equations in Sec. C. For the zero-mean field modulations used in the main text, the first-order density response $a_q=\chi(q;g)v_q$ has no uniform component. The reference density $r_*$ therefore first changes at second order.

The term containing $B$ in Eq. (C2) contributes equally at all sites at second order and thus affects only the uniform component. By Eq. [(31)](06-IID-Second-order-response-and-residual-error.md#eq-slope) of the main text, the uniform second-order component of NRC satisfies

$$
\bar b^{\mathrm{NRC}}=\frac12\frac{d\chi_v}{dg}
$$

Since $u_q$ at nonzero wave vectors starts at first order, changes in the reference density first affect $P_i$ at third order. To obtain the nonuniform second-order response, it therefore suffices to set $r_*=r$ and expand $g(\rho_i)$ and $h'(\rho_i)P_i$ in Eq. (C2) through second order.

Write $(\mathcal Da)_q=\Delta K(q;r)a_q$ and let $[a^2]_q$ denote the Fourier component of $a_i^2$. For $q\ne0$, substituting the density maps for the two models gives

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

For the Potts chain, $h(\rho)=\rho$, so the only nonlinear term contributing to the nonuniform second-order response comes from the uniform equation of state $g(r)$. For the Ising chain, $h(\rho)=\rho^2$, and the use of the squared density introduces two additional terms involving the stiffness correction.

Taking the inverse Fourier transform of Eq. (D5) allows us to compare the nonuniform second-order response of NRC with that of the spin chain site by site. We then use Eq. [(40)](10-IIID-Critical-suppression-and-finite-size-scaling.md#eq-c2) of the main text to calculate the error coefficient $C_2$.
