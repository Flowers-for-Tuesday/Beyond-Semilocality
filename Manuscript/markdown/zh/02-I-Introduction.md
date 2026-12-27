---
bibliography: ../../tex/v2.0/references.bib
---

# **I. INTRODUCTION**

密度泛函理论（DFT）将相互作用电子体系的基态能量表示为电子密度的泛函 [@hohenberg1964; @kohn_self-consistent_1965]。局域密度近似（LDA）和广义梯度近似（GGA）等交换关联能近似，是 DFT 得以广泛应用于第一性原理计算的重要基础 [@perdew_generalized_1996]。LDA 仅依赖于局域密度，而 GGA 进一步考虑密度的空间梯度。然而，这些局域和半局域近似并非总是适用。例如，周期性绝缘体的精确交换关联核在长波极限下发散，而通常的局域和半局域近似无法再现这一行为 [@ghosez_long-wavelength_1997]。理解精确泛函在何种条件下需要非局域密度信息，对于改进这些近似具有重要意义。

格点多体模型为研究这一问题提供了便利。基于均匀格点模型的精确解，已有研究构造并检验了强关联体系的局域密度泛函 [@schonhammer_density-functional_1995; @lima_density_2003]，并将 DFT 推广到了量子自旋体系，其中外场及与之共轭的自旋期望值分别充当外势和广义密度 [@libero_spin-distribution_2003; @wu_linking_2006; @alcaraz_density_2007]。在格点体系中，泛函的作用范围可以通过其所耦合的格点间距来衡量。近年来在机器学习密度泛函领域中，具有可调作用范围的近似泛函被相继提出，用以研究非局域密度信息对泛函预测精度的影响 [@lubasch_systematic_2016; @nelson_machine-learning_2021; @cronin_machine_2025]。

量子临界性对泛函作用范围的影响尤为值得关注。横场 Ising 链中的研究表明，尽管最近邻 GGA 显著提高了 LDA 的精度，两种近似的误差分布仍与体系的临界现象密切相关 [@mao_testing_2021]。基于深度学习的非局域泛函研究也发现，训练所采用的系统尺寸对预测精度的影响在临界点附近尤为明显 [@costa_deep_2023]。随着体系接近连续量子相变，关联长度不断增长，即使相邻格点之间的场强变化很小，外场在一个关联长度内也可能发生显著变化 [@sondhi_continuous_1997]。这些研究提出了一个值得进一步探讨的问题：量子临界性究竟如何约束密度泛函的作用范围？

静态响应理论为我们分析泛函的空间结构及改进近似泛函提供了直接依据。在无轨道密度泛函理论中，均匀电子气的静态响应已被广泛用于约束非局域动能泛函的构造 [@wang1992; @wang_orbital-free_1999; @mi_nonlocal_2018]。对非均匀体系的计算也表明，这一约束有助于准确预测密度响应 [@moldabekov_imposing_2023]。这为我们利用均匀体系的静态响应分析有限范围泛函的局限，并构造相应的非局域修正提供了依据。

本文选取横场 Ising 模型（TFIM）和三态量子 Potts 链作为研究对象。两个模型的微观交换作用均局限于最近邻格点，但属于不同的临界普适类。在 [Sec. II A](03-IIA-Spin-models-and-static-response.md#sec-theory) 和 [Sec. II B](04-IIB-Critical-constraints-on-finite-range-functionals.md#sec-range) 中，我们将自旋 DFT 应用于这两个模型，给出固定有限范围的泛函能够再现完整线性响应的充要条件，并进一步分析临界刚度的不同形式如何影响有限范围泛函的密度预测精度。

在 [Sec. II C](05-IIC-Nonlocal-response-correction.md#sec-nrc) 中，我们利用均匀链的静态响应构造非局域响应修正（NRC）泛函，在保留精确均匀状态方程的同时恢复精确线性响应，并在 [Sec. II D](06-IID-Second-order-response-and-residual-error.md#sec-secondorder) 中进一步考察线性响应的精确性对二阶密度响应的约束，分析 NRC 剩余误差的来源。[Sec. III](07-IIIA-Weak-field-error-scaling.md#sec-numerics) 通过数值实验检验了上述理论结果，考察了泛函作用范围和外场调制对密度预测精度的影响，并揭示了剩余高阶密度误差在临界场附近的行为。
