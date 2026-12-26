---
bibliography: ../../tex/v2.0/references.bib
---

# I. INTRODUCTION

Density functional theory (DFT) expresses the ground-state energy of an interacting electron system as a functional of the electron density [@hohenberg1964; @kohn_self-consistent_1965].
Approximations to the exchange-correlation energy, such as the local density approximation (LDA) and the generalized gradient approximation (GGA), have made DFT widely applicable to first-principles calculations of molecules and solids [@perdew_generalized_1996].
How accurate are these local and semilocal approximations when the length scale of density variations is comparable to the correlation length of the system? To improve these approximations, we first need to understand when they fail and the physical reasons for their failure.

Quantum spin chains are well suited to this question. The transverse field plays the role of the external potential, and the transverse spin polarization conjugate to it acts as a generalized density (hereafter simply the density) [@libero_spin-distribution_2003; @wu_linking_2006; @alcaraz_density_2007]. The separation between the sites coupled by the functional provides a measure of its range. A similar approach has been applied to the Hubbard model [@cronin_machine_2025].

Previous studies have shown that quantum criticality affects the accuracy of approximate functionals. Mao et al. [@mao_testing_2021] found that the closing of the excitation gap limits the range of field strengths over which local density functionals remain accurate. Costa et al. [@costa_deep_2023] found that near criticality, the accuracy of a nonlocal functional is particularly sensitive to the system size used to train it. As the system approaches the critical point, the correlation length grows. Even a field that varies little between adjacent sites can then change appreciably over one correlation length [@sondhi_continuous_1997]. We ask how quantum criticality constrains the range of a density functional.

We study the transverse-field Ising model (TFIM) and the three-state quantum Potts chain. Both models have microscopic exchange interactions confined to nearest neighbors, yet they belong to different universality classes. Consider a weak field modulation of amplitude $\lambda$ and wave vector $q$. Throughout this work, we measure lengths in units of the lattice spacing and take $q$ in the first Brillouin zone $(-\pi,\pi]$. The induced density wave has amplitude $\lambda\chi(q)$, where $\chi(q)$ is the static response function. We call its reciprocal, $K(q)=1/\chi(q)$, the density-wave stiffness. We show below how the wave-vector dependence of the stiffness determines how far the couplings in the functional must extend.

We show that, in the thermodynamic limit, a translationally invariant functional of fixed finite range can reproduce the exact static response function at every wave vector if and only if the exact stiffness $K(q)$ is an even trigonometric polynomial of finite degree. At criticality, however, the long-wavelength stiffnesses of the two models obey $K_{\mathrm I}(q;r_c)\sim\pi/\log(\Lambda/|q|)$ and $K_{\mathrm P}(q;r_c)\sim A_{\mathrm P}|q|^{2/5}$, respectively.
A functional of fixed finite range therefore underestimates the long-wavelength stiffness at criticality, reducing the accuracy of its density predictions.

The static response function $\chi(q)$ determines the stiffness of the uniform chain at each wave vector, whereas the LDA retains only the uniform stiffness $K(0)$. Drawing on methods for constructing electronic kinetic energy functionals [@wang1992; @mi_nonlocal_2018; @moldabekov_imposing_2023], we introduce the stiffness correction $\Delta K(q)=K(q)-K(0)$ to construct a nonlocal response correction (NRC) functional. This functional preserves the exact uniform equation of state and restores the exact linear response, eliminating the first-order density error in weak fields.

We further show that the NRC functional gives the exact second-order change in the mean density of the chain. The residual second-order density error therefore comes entirely from the nonuniform component. In numerical experiments, we examine separately how the range of the functional and the higher-order terms in the density expansion affect prediction accuracy. We also study how the error near criticality varies with the field modulation and system size.
