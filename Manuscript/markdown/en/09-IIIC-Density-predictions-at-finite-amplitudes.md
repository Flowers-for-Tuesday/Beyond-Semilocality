---
bibliography: ../../tex/v2.0/references.bib
---

## C. Density predictions at finite amplitudes

As the modulation amplitude increases, higher-order contributions to the density become more apparent. Different functionals can reproduce the exact linear response. How much further can the two NRC functionals chosen in Eqs. [(22)](05-IIC-Nonlocal-response-correction.md#eq-nrcising) and [(23)](05-IIC-Nonlocal-response-correction.md#eq-nrcpotts) improve density predictions?

In addition to varying the modulation amplitude, we consider fields with different spatial profiles. The first harmonic and the two-mode field used in the preceding two sections contain only one or two wavelengths. A step field is constant on each half of the ring, yet many Fourier components are needed to describe the abrupt changes at the boundaries. We choose modulations of equal magnitude and opposite sign on the two halves. In addition to this step field, we examine the third harmonic $\cos(3t_i-0.4)$ and a smooth wave packet localized in one region of the ring. Before subtraction of the spatial mean and normalization, the packet has the form

<a id="eq-packet"></a>

$$
v_i^{\mathrm{pkt}}=\exp\!\left[-\frac{2\sin^2[\pi(i/L-0.35)]}{(0.2\pi)^2}\right]
\tag{39}
$$

We increase the modulation amplitude to $\lambda=0.005,0.02,0.06$. Together with the five background fields in Sec. [III.B](08-IIIB-Role-of-long-range-couplings-near-criticality.md#sec-spatial) and the three ring lengths for each model, these amplitudes give 45 combinations of field, amplitude, and ring length per profile. We refer to each parameter combination together with its profile as a field configuration. Since the relative performance of the local and short-range functionals varies with the field, we select the one with the smallest relative error for each configuration as the basis for comparison. Thus, in Table [I](#tab-fields), $n$ counts a configuration only if NRC outperforms all the comparison functionals in the same field.

<a id="tab-fields"></a>

**Table I** Median relative density error $\epsilon$ in percent. The alternatives to NRC are LDA and GGA for the Ising chain and LDA, R1, and R2 for the Potts chain. The “Best alternative” columns give the median of the minimum errors obtained by these functionals for each field configuration. The count $n$ gives the number of configurations for which the NRC error is strictly below this minimum. There are 45 configurations per profile and 225 per model.

| Profile | TFIM Best alternative | TFIM NRC | TFIM $n$ | Potts Best alternative | Potts NRC | Potts $n$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| First harmonic | 0.832 | 0.0667 | 43 | 23.53 | 0.214 | 40 |
| Third harmonic | 4.664 | 0.157 | 45 | 4.96 | 0.187 | 37 |
| Mixed | 2.582 | 0.135 | 44 | 22.24 | 0.294 | 39 |
| Packet | 0.781 | 0.124 | 44 | 21.21 | 0.300 | 39 |
| Step | 4.224 | 0.0826 | 44 | 23.30 | 0.158 | 40 |
| All | 2.582 | 0.113 | 220 | 13.31 | 0.228 | 195 |

[Table data (CSV)](tables/table-I-fields.csv)

Table [I](#tab-fields) shows that in both models, NRC gives a lower median relative error than the best alternative for all five profiles. For the step field, for example, the median error falls from $4.224\%$ to $0.0826\%$ in the Ising chain and from $23.30\%$ to $0.158\%$ in the Potts chain. The improvement observed for sinusoidal modulations thus persists for fields containing many wavelengths.

The individual field configurations reveal different limitations of NRC in the two models. For the Ising chain, the median relative error over all 225 configurations falls from $2.582\%$ to $0.113\%$, with NRC giving the smallest error in 220 configurations. In the remaining 5 configurations, all at $g=1$ and $\lambda=0.06$, the GGA is more accurate. Thus, as the modulation amplitude increases near the critical field, the accuracy of the linear response alone no longer tells us which functional predicts the density more accurately.

For the Potts chain, the overall median error falls from $13.31\%$ to $0.228\%$. NRC outperforms the LDA in all 225 configurations and gives the smallest error in 195 of them. In the remaining 30 configurations, all at $g=0.60$, R2 gives the smallest error. This agrees with the observation in the preceding section. At this background field, the weak-field error on the 16-site Potts ring was only $0.0186\%$ even after directly truncating the couplings beyond four lattice spacings.

NRC reduces the median relative error more in the Potts chain. This is qualitatively consistent with the analysis in Sec. [II.B](04-IIB-Critical-constraints-on-finite-range-functionals.md#sec-range). In the critical crossover regime, the stiffness correction in the Potts chain is of the same order as the uniform stiffness. In the Ising chain, an additional logarithmic factor suppresses the correction relative to the uniform stiffness, and their ratio slowly vanishes as the critical point is approached. At finite modulation amplitudes, higher-order response also affects density predictions. Thus, even though NRC restores the exact linear response, it need not give the smallest error for every field configuration.
