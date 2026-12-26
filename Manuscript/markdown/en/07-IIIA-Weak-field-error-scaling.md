---
bibliography: ../../tex/v2.0/references.bib
---

# III. NUMERICAL RESULTS

<a id="sec-numerics"></a>

We apply a nonuniform external field $g_i=g+\lambda v_i$ to a finite periodic chain. We construct the NRC functional using only the equation of state and static response of the uniform chain of the same length. We compare the self-consistent density $\rho_i^{\mathrm{app}}$ with the benchmark density $\rho_i$ obtained by solving the spin model directly. We define the absolute and relative density errors as

<a id="eq-errors"></a>

$$
d=\operatorname{rms}_i(\rho_i^{\mathrm{app}}-\rho_i),\qquad
\epsilon=\frac{d}{\operatorname{rms}_i(\rho_i-r(g))}
\tag{33}
$$

where $r(g)$ is the uniform density for the same ring length. Dividing the absolute density error by the root-mean-square induced density facilitates comparisons of accuracy across background fields and modulation amplitudes.

In the first three experiments, we use $L=64,128,256$ for the Ising chain and $L=12,14,16$ for the Potts chain. We calculate the uniform equation of state and static response as described in [Sec. A of the Supplemental Material](12-Supplemental-Material.md#sec-a). In nonuniform fields, we obtain the benchmark densities by singular value decomposition for the Ising chain and by exact diagonalization with all momentum sectors retained for the Potts chain.

As shown in Fig. [2](#fig-nrc), we start from the LDA density $\rho_i^{(0)}=r(g_i)$ and minimize the total energy $\mathcal E=F_{\mathrm{NRC}}-\sum_i g_i\rho_i$ using L-BFGS-B. At each density update, we also update the reference density $r_*$ and the nonlocal correction kernel $W(q;r_*)$. Near the minimum, we refine the solution by solving the Euler equations $s_i=\partial\mathcal E/\partial\rho_i=0$. In the first three experiments, the maximum absolute residual $\max_i|s_i|$ of every NRC solution was below $2\times10^{-14}$. The full variational equations and the interpolation and solution methods are given in [Sec. C of the Supplemental Material](12-Supplemental-Material.md#sec-c).

<a id="fig-nrc"></a>

<p align="center">
  <img src="figures/fig-2-nrc.png" alt="Figure 2. Self-consistent solution procedure for the NRC functional" width="88%" style="max-width: 100%; height: auto;">
</p>

**Figure 2** Self-consistent calculation of the NRC density. Here $n$ is the iteration number and $\varepsilon_{\mathrm{tol}}$ is the convergence tolerance for the Euler equation residuals.

## A. Weak-field error scaling

According to Eq. [(27)](06-IID-Second-order-response-and-residual-error.md#eq-error), at fixed background field and modulation profile, an error in the linear response to that profile gives a leading absolute density error proportional to $\lambda$. For NRC, the error is $O(\lambda^2)$. To test this prediction, we assume $d\simeq A\lambda^p$ in the weak-field regime and perform a linear fit on a log-log scale,

<a id="eq-log-fit"></a>

$$
\log d=c+p\log\lambda
\tag{34}
$$

The slope $p$ is the error scaling exponent. To test the linear response at different wavelengths simultaneously, we superpose the first and third harmonics to form a two-mode field. With $t_i=2\pi i/L$, the profile before normalization is

<a id="eq-mixed"></a>

$$
v_i^{\mathrm{mix}}=\cos(t_i+0.25)+0.62\sin(3t_i-0.4)
\tag{35}
$$

In all calculations below, we subtract the spatial mean of the modulation profile and then normalize it to $\max_i|v_i|=1$. Thus $g$ is the spatial mean of the external field and $\lambda$ is its maximum absolute deviation from that mean.

For the Ising chain, we compare NRC with the LDA and the nearest-neighbor GGA of Eq. [(10)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-gga). For the Potts chain, in addition to the LDA, we use Eq. [(13)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-range) to construct two short-range functionals, R1 and R2, with ranges $R=1$ and $R=2$, respectively. They take the form

<a id="eq-short-range"></a>

$$
\begin{aligned}
F_R[\boldsymbol{\rho}]={}&F_{\mathrm{LDA}}[\boldsymbol{\rho}]\\
&+\frac12\sum_i\sum_{\ell=1}^{R}
b_\ell\!\left(\frac{\rho_i+\rho_{i+\ell}}{2}\right)
(\rho_i-\rho_{i+\ell})^2
\end{aligned}
\tag{36}
$$

At each uniform density, we select wave vectors $q=2\pi n/L$ for which $n$ is a positive even integer no greater than $L/2$. We fit the stiffness in Eq. [(13)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-range), $K_R(q;r)$, to the exact stiffness by minimizing the sum of squared relative errors. This determines the coupling coefficients $b_\ell(r)$ in Eq. [(36)](#eq-short-range). This fit excludes both the first and third harmonics of the two-mode field, allowing an independent test of how well the short-range functionals predict the density response at these wave vectors.

We choose background fields $g=0.92$ and $1.08$ on opposite sides of the critical field. At each field, we apply the first harmonic $\cos(t_i+0.25)$ and the two-mode modulation of Eq. [(35)](#eq-mixed) separately. For each profile, we halve the modulation amplitude $\lambda$ seven times in succession, starting at $0.008$, and recompute the benchmark density at each amplitude. We determine the error scaling exponent $p$ from an equally weighted linear fit on a log-log scale using the four smallest amplitudes.

Panels (a) and (b) of Fig. [3](#fig-accuracy) show the results for the two-mode field at $g=0.92$. In both models, the density errors of the LDA and the short-range functionals decrease approximately linearly with decreasing modulation amplitude, whereas the NRC error is approximately proportional to the amplitude squared. Varying the ring length, background field, and modulation profile gives 12 cases per model, all of which follow the same pattern. The fitted NRC exponent $p$ differs from 2 by less than $8\times10^{-5}$ for the Ising chain and $5\times10^{-4}$ for the Potts chain. For all local and short-range functionals, the fitted exponents differ from 1 by less than $7\times10^{-5}$.

All 24 results agree with Eq. [(27)](06-IID-Second-order-response-and-residual-error.md#eq-error). The local and short-range functionals tested retain a first-order density error, whereas the residual NRC error begins at second order.

<a id="fig-accuracy"></a>

![Figure 3. Errors in the predicted density induced by a two-mode field](figures/fig-3-accuracy.png)

**Figure 3** Errors in the predicted density induced by the two-mode field of Eq. [(35)](#eq-mixed). (a), (b) Absolute errors at $g=0.92$. The numbers in parentheses are the slopes of log-log fits to the four smallest amplitudes. R1 and R2 in (b) are short-range Potts functionals fitted to the stiffness. (c), (d) Relative errors at $\lambda=5\times10^{-4}$ for NRC truncated at different ranges without refitting, the linear-response prediction, and full NRC. Shading marks the critical field $g_c=1$.
