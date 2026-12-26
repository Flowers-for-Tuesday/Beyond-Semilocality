---
bibliography: ../../tex/v2.0/references.bib
---

## B. Role of long-range couplings near criticality

<a id="sec-spatial"></a>

为了单独考察长程耦合对密度预测的影响，我们从完整的 NRC 泛函出发，在保持均匀刚度不变的条件下，逐步缩短泛函的作用范围。根据式 [(24)](05-IIC-Nonlocal-response-correction.md#eq-realspace) 得到实空间刚度矩阵 $K_{ij}(r)$，记环上两格点的最短距离为 $d_\ell=\min(\ell,L-\ell)$，其中 $\ell$ 为格点指标之差。

按照第 [II.B](04-IIB-Critical-constraints-on-finite-range-functionals.md#sec-range) 节对作用范围的定义，仅保留 $0<d_\ell\le R$ 的非对角元，并相应调整对角元，使刚度矩阵各行元素之和仍为 $K(0;r)$。由式 [(13)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-range) 可将截断后的刚度修正写为

<a id="eq-truncation"></a>

$$
\Delta K_R(q;r)
=\sum_{0<d_\ell\le R}K_{i+\ell,i}(r)
\bigl[\cos(q\ell)-1\bigr]
\tag{37}
$$

这一截断保持 $\Delta K_R(0;r)=0$，因而不改变均匀状态方程和均匀响应。我们在各参考密度下以 $W_R(q;r_*)=\Delta K_R(q;r_*)/[h'(r_*)]^2$ 替代完整的非局域修正核，自洽求解密度。保留的非对角元及其密度导数均取自完整 NRC，不作重新拟合。

为区分长程耦合与高阶响应各自的贡献，我们还考察保留全部耦合的线性响应预测

<a id="eq-quad"></a>

$$
\boldsymbol{\rho}_{\mathrm{quad}}
=r\mathbf{1}+\lambda\chi\boldsymbol{v}
\tag{38}
$$

其中 $r=r(g)$。式 [(38)](#eq-quad) 与完整 NRC 具有相同的线性响应，两者的预测差异来自二阶及更高阶响应。

我们固定式 [(35)](07-IIIA-Weak-field-error-scaling.md#eq-mixed) 中双模调制的振幅为 $\lambda=5\times10^{-4}$，取背景场 $g=0.60,0.92,1,1.08,1.40$。Ising 链的截断范围取 $R=1,2,4,8$，Potts 链取 $R=1,3,4$。这里直接截断非局域修正核，上一节则为给定的作用范围重新拟合耦合系数。例如，在 $g=1.40$ 处，将 12 和 14 格点 Potts 环的非局域修正核直接截断至 $R=2$ 会导致某些波矢下的刚度为负，而具有相同作用范围的拟合泛函 R2 仍保持稳定。

图 [3](07-IIIA-Weak-field-error-scaling.md#fig-accuracy)（c）给出了 256 格点 Ising 环在不同背景场下的预测误差。在 $g=0.60$ 处，仅保留八个晶格间距以内的耦合，相对误差便可降至 $0.000040\%$。相比之下，在临界场 $g=1$ 处，即使将作用范围由 $R=4$ 扩大至 $R=8$，相对误差也仅由 $37.24\%$ 降至 $35.35\%$。这一明显差异与第 [II.B](04-IIB-Critical-constraints-on-finite-range-functionals.md#sec-range) 节的分析一致：远离临界点时，有限范围耦合可以较好地近似长波刚度，而在临界点处，仅增加几项近邻耦合仍无法准确描述刚度随波矢的变化。

在 16 格点 Potts 环上也能观察到类似现象［图 [3](07-IIIA-Weak-field-error-scaling.md#fig-accuracy)（d）］。当作用范围为 $R=4$ 时，$g=0.60$ 处的相对误差仅为 $0.0186\%$，而在 $g=1$ 处增至 $31.30\%$。在 $g=1.40$ 处，相同截断范围下的误差仍达 $25.31\%$，说明即使与临界场的距离相同，截断误差在相变两侧也可能相差很大。

那么，恢复 NRC 的全部长程耦合能在多大程度上改善临界点处的预测精度？对于上述两个模型，当保留全部耦合时，仅采用式 [(38)](#eq-quad) 给出的线性响应预测，Ising 链和 Potts 链在 $g=1$ 处的相对误差便分别降至 $0.0302\%$ 和 $0.0354\%$，相比有限范围截断降低了约三个数量级。进一步自洽求解完整 NRC 泛函后，误差分别降至 $0.0149\%$ 和 $0.00794\%$。

结合式 [(25)](05-IIC-Nonlocal-response-correction.md#eq-tails) 可见，长程耦合虽弱，却随格点间距缓慢衰减，因而对长波刚度的总贡献仍很大。在临界场下施加上述弱调制时，恢复精确的长波刚度就能消除大部分密度误差，计入高阶响应后误差进一步减小。
