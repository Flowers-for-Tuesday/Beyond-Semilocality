---
bibliography: ../../tex/v2.0/references.bib
---

## D. Critical suppression and finite-size scaling

<a id="sec-discovery"></a>

Once NRC eliminates the first-order density error, how does the residual second-order error vary with the background field? By Eq. [(31)](06-IID-Second-order-response-and-residual-error.md#eq-slope), the contribution of the uniform component to $R_2^2$ is $\bar b^2=\tfrac14(d\chi_v/dg)^2$. On a finite ring, if $\chi_v$ varies smoothly with the background field, its derivative vanishes at the peak, and so does $\bar b$. The second-order density change then comes entirely from the nonuniform component. On either side of the peak, where $\chi_v$ varies rapidly with $g$, the uniform component may dominate.

From Eqs. [(32)](06-IID-Second-order-response-and-residual-error.md#eq-uniform-cancellation) and [(33)](07-IIIA-Weak-field-error-scaling.md#eq-errors), the second-order coefficient of the absolute NRC density error is

<a id="eq-c2"></a>

$$
\begin{aligned}
C_2(g,L)
&=\lim_{\lambda\to0}\frac{d_{\mathrm{NRC}}}{\lambda^2}\\
&=\operatorname{rms}_i\!\left(b_i^{\mathrm{NRC}}-b_i\right)\\
&=\operatorname{rms}_i\!\left(b_{i,\perp}^{\mathrm{NRC}}-b_{i,\perp}\right)
\end{aligned}
\tag{40}
$$

Thus, $R_{2,\perp}$ measures the magnitude of the nonuniform component $b_{i,\perp}$, while $C_2$ measures the error in the NRC prediction of this component. Comparing $R_2$ and $R_{2,\perp}$ also reveals the contribution of the uniform component.

For the Ising chain, we calculate the second-order coefficient $b_i$ in the density expansion directly by matrix polar decomposition. For Potts rings with $L=24$ to 128, we use the density matrix renormalization group (DMRG) with periodic boundary conditions and bond dimensions of 96–192 [@white1992]. We then compute second differences from the densities at positive, negative, and zero modulation amplitudes and extrapolate the results. We obtain the NRC coefficient $b_i^{\mathrm{NRC}}$ by solving the variational equations order by order. Details are given in [Sec. D of the Supplemental Material](12-Supplemental-Material.md#sec-d).

Figure [4](#fig-critical) shows that under the two-mode field, $\chi_v$ has a smooth peak near criticality in both chains. The root-mean-square value of the second-order coefficient, $R_2$, has a maximum on each side of this peak. On the 256-site Ising ring, these maxima occur at $g=0.98821$ and $1.01077$. At these maxima, the contribution of $\bar b^2$ to $R_2^2$ is approximately $96\%$ and $93\%$, respectively. On the 64-site Potts ring, the corresponding fraction is about $97\%$ at both peaks. Thus, the uniform component accounts for most of the second-order density change at both peaks.

<a id="fig-critical"></a>

![Figure 4. $\chi_v$, the root-mean-square second-order coefficient, and the NRC error coefficient under a two-mode field](figures/fig-4-critical.png)

**Figure 4** Static response and second-order coefficients as functions of the background field under the two-mode modulation of Eq. [(35)](07-IIIA-Weak-field-error-scaling.md#eq-mixed). (a), (b) Static response $\chi_v$. (c), (d) Root-mean-square values of the second-order coefficient $b_i$ (denoted by $R_2$) and its nonuniform component $b_{i,\perp}$ (denoted by $R_{2,\perp}$), together with the second-order coefficient $C_2$ of the absolute NRC density error. Each curve in the lower panels is normalized by its own value at $g_c=1$. Dashed lines mark $g_c$ and a ratio of 1.

After subtracting the second-order change in the mean density, do we still see suppression of the nonuniform component near criticality? For comparison, we divide each curve in panels (c) and (d) of Fig. [4](#fig-critical) by its value at $g_c$. We take the ratio of the smaller of the two peak heights to the value of the same quantity at the critical field. On the 256-site Ising ring, the ratio for $R_2$ is 4.26. After removal of the uniform component, the ratio for $R_{2,\perp}$ drops to 2.14. On the 64-site Potts ring, the corresponding ratio falls from 3.77 to 2.04. The uniform component thus accentuates the two peaks, while the nonuniform component itself is also suppressed near criticality.

In the Potts chain, the ratio of the smaller peak height of $R_2$ to $R_2(g_c)$ increases as the ring length grows. At $L=24$ the ratio is 1.12, and at $L=128$ it reaches 8.38. Thus, larger rings exhibit stronger suppression near criticality. As the ring length increases, the two peak positions $g_-<g_c<g_+$ approach the critical field. A natural conjecture is that the peaks occur at fields where the correlation length is comparable to the ring length. If so, the relation $\xi\propto|g-g_c|^{-\nu}$ implies [@fisher1972]

<a id="eq-scaling"></a>

$$
|g_\pm-g_c|\sim A_\pm L^{-1/\nu}
\tag{41}
$$

<a id="tab-fits"></a>

**Table II** Effective scaling exponents for the distances $1-g_-$ and $g_+-1$ of the left and right peaks from the critical field and for the peak separation $W$. We denote these exponents by $p_-$, $p_+$, and $p_W$, respectively. The fits use 13 ring lengths for the Ising chain and 8 for the Potts DMRG calculations. Each exponent applies to the range of ring lengths listed in the table.

| Model | Observable | $L$ | $p_-$ | $p_+$ | $p_W$ |
| :--- | ---: | ---: | ---: | ---: | ---: |
| TFIM | $R_2$ | 256–32768 | 1.007 | 0.991 | 0.999 |
| TFIM | $C_2$ | 256–32768 | 1.036 | 1.022 | 1.029 |
| Potts DMRG | $R_2$ | 32–128 | 1.306 | 1.088 | 1.209 |
| Potts DMRG | $C_2$ | 32–128 | 1.254 | 1.249 | 1.251 |

To test the scaling relation in Eq. [(41)](#eq-scaling), we examine the peak positions of $R_2$ and $C_2$ separately. We fit the distances of the two peaks from the critical field and the peak separation $W=g_+-g_-$ to $AL^{-p}$ with equal weights on a log-log scale. As Table [II](#tab-fits) shows, all three scaling exponents for $R_2$ in the Ising chain agree closely with the theoretical value $1/\nu=1$. The exponents for $C_2$ are also close to this value. For Potts rings with $L=32$ to 128, the two exponents for $R_2$, $p_-$ and $p_+$, still differ, but the peak separation exponent $p_W=1.209$ agrees well with the theoretical value $1/\nu=6/5$. Over the same range of ring lengths, the two exponents for $C_2$, $p_-$ and $p_+$, agree closely with each other. The peak separation exponent of 1.251 is also close to the theoretical prediction. These results lend some support to the conjecture that the peak separation decreases as $L^{-1/\nu}$.
