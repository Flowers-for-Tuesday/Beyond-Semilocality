---
bibliography: ../../tex/v2.0/references.bib
---

# IV. CONCLUSIONS

We examined how quantum criticality constrains the range of density functionals in the transverse-field Ising chain and the three-state quantum Potts chain. We used the static response function of the uniform chain to construct a nonlocal response correction (NRC) functional.

Although exchange interactions in both models are confined to nearest neighbors, both exact density functionals require long-range couplings at criticality. Our analysis explains why functionals of fixed finite range fail at the critical point in both models. Their stiffness is analytic and cannot reproduce the nonanalytic behavior of the exact critical stiffness.

To recover the wave-vector dependence omitted by the LDA, we introduced the stiffness correction $\Delta K(q;r)=K(q;r)-K(0;r)$. NRC preserves the exact uniform equation of state and restores the exact stiffness at every wave vector. In all 24 weak-field numerical experiments, NRC eliminated the first-order error in the predicted density.

By truncating the nonlocal correction kernel, we examined how long-range couplings affect density predictions near criticality. For a two-mode field with $g=1$ and $\lambda=5\times10^{-4}$, restoring long-range couplings reduced the relative error on the 256-site Ising ring from $37.24\%$ to $0.0149\%$ and on the 16-site Potts ring from $31.30\%$ to $0.00794\%$. Even at first order, restoring long-range couplings eliminated most of the density error. These results indicate that an accurate description of the critical long-wavelength stiffness is key to improving density predictions in the critical regime. At finite modulation amplitudes, we examined 225 field configurations per model. NRC gave the smallest error in 220 Ising configurations and 195 Potts configurations.

NRC reproduces $\chi_v(g)$ exactly throughout the range of uniform fields considered. It therefore also gives the exact second-order coefficient in the expansion of the mean density, $\bar b=\tfrac12\,d\chi_v/dg$. The residual second-order density error comes entirely from the nonuniform component. Under the two-mode field, $\chi_v$ peaks near the critical field in both models, while the root-mean-square value of the second-order coefficient, $R_2$, has a maximum on each side of this peak. The second-order change in the mean density accentuates the two peaks. After we subtract this change, both the root-mean-square value of the nonuniform component, $R_{2,\perp}$, and the NRC error coefficient $C_2$ remain suppressed near the critical field. The relative suppression is stronger for $C_2$. This difference suggests that quantum criticality may impose further constraints on higher-order terms in the density expansion and their approximation by density functionals.

The static response function of the uniform chain provides a basis for constructing nonlocal density functionals and for identifying when approximate functionals fail near criticality and where their errors originate. Future work could examine how quantum criticality constrains higher-order changes in the density and whether these constraints can help reduce the residual density error while preserving the exact linear response.
