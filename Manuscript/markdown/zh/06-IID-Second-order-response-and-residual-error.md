---
bibliography: ../../tex/v2.0/references.bib
---

## D. Second-order response and residual error

<a id="sec-secondorder"></a>

不同形式的 NRC 泛函都能恢复精确线性响应，却可能给出不同的高阶密度变化。那么，已知各个背景场下的静态响应函数，能确定二阶密度变化的哪些部分？

考虑有限周期链上的外场 $g_i=g+\lambda v_i$。固定空间波形 $\boldsymbol v$，将密度按调制振幅 $\lambda$ 展开为

<a id="eq-response"></a>

$$
\boldsymbol{\rho}=r\mathbf{1}+\lambda\boldsymbol{a}+\lambda^2\boldsymbol{b}+O(\lambda^3),
\qquad \boldsymbol{a}=\chi\boldsymbol{v}
\tag{26}
$$

其中 $a_i$ 和 $b_i$ 分别为密度展开的一阶和二阶系数。相应地，$\lambda a_i$ 和 $\lambda^2 b_i$ 分别表示格点 $i$ 处的一阶和二阶密度变化。若近似泛函在均匀背景场下给出正确的密度，则施加调制后的密度误差为

<a id="eq-error"></a>

$$
\boldsymbol{\rho}_{\mathrm{app}}-\boldsymbol{\rho}
=\lambda(\chi_{\mathrm{app}}-\chi)\boldsymbol{v}+O(\lambda^2)
\tag{27}
$$

由式 [(21)](05-IIC-Nonlocal-response-correction.md#eq-match) 可知，NRC 对任意波形的一阶密度误差均为零。因此，当均匀链的状态方程和静态响应函数均精确，且环长 $L$ 和背景场 $g$ 固定时，密度误差为 $O(\lambda^2)$。

为了进一步确定剩余误差的来源，我们将式 [(26)](#eq-response) 代入式 [(5)](03-IIA-Spin-models-and-static-response.md#eq-euler)，并保留至 $\lambda$ 的二阶项。
在均匀密度处定义泛函的三阶导数 $T_{ijk}=\partial^3F/\partial\rho_i\partial\rho_j\partial\rho_k$，得到

<a id="eq-nonlinear"></a>

$$
b_i=-\frac12\sum_{jkl}\chi_{ij}T_{jkl}a_k a_l
\tag{28}
$$

仅知道某一均匀密度下的刚度矩阵，还不足以确定泛函的全部三阶导数 $T_{ijk}$。不过，只要知道静态响应函数如何随均匀背景场变化，就能确定全链平均密度的二阶变化。

为区分平均密度的变化和格点间的密度重新分布，我们将 $b_i$ 分解为均匀分量 $\bar b=L^{-1}\sum_i b_i$ 和非均匀分量 $b_{i,\perp}=b_i-\bar b$。二阶系数 $b_i$ 及其非均匀分量 $b_{i,\perp}$ 在各格点上的均方根分别为

<a id="eq-r2"></a>

$$
R_2=\operatorname{rms}_i b_i,
\qquad
R_{2,\perp}=\operatorname{rms}_i(b_{i,\perp})
\tag{29}
$$

记 $E(g,\lambda)$ 为调制场下的基态能量。体系对给定外场波形 $\boldsymbol v$ 的静态响应为

<a id="eq-projected"></a>

$$
\chi_v(g)
=\frac{\boldsymbol{v}^{\mathsf{T}}\chi(g)\boldsymbol{v}}{L}
=-\frac{1}{L}
\left.\frac{\partial^2 E(g,\lambda)}{\partial\lambda^2}
\right|_{\lambda=0}
\tag{30}
$$

另一方面，平均密度为 $\bar\rho=-L^{-1}\partial_g E$。当基态能量 $E(g,\lambda)$ 关于 $g$ 和 $\lambda$ 足够光滑时，可以交换 $\partial_g$ 与 $\partial_\lambda^2$ 的次序。由 $\bar b=\tfrac12\partial_\lambda^2\bar\rho|_{\lambda=0}$ 及均匀分量与非均匀分量的正交性，得到

<a id="eq-slope"></a>

$$
\bar b=\frac12\frac{d\chi_v}{dg},
\qquad
R_2^2=\frac14\left(\frac{d\chi_v}{dg}\right)^2
+R_{2,\perp}^2
\tag{31}
$$

式 [(31)](#eq-slope) 对精确泛函和满足光滑性条件的近似泛函均成立。在某一场强下匹配 $\chi_v$ 并不能保证其斜率也正确。NRC 在所考察的均匀场强范围内准确再现了 $\chi_v(g)$，因而也能准确给出它对背景场的导数。于是

<a id="eq-uniform-cancellation"></a>

$$
\bar b^{\mathrm{NRC}}=\bar b,
\qquad
b_i^{\mathrm{NRC}}-b_i
=b_{i,\perp}^{\mathrm{NRC}}-b_{i,\perp}
\tag{32}
$$

无论平均密度的二阶变化有多大，它在计算 NRC 的预测误差时都恰好相消。剩余的二阶密度误差完全来自对非均匀分量 $b_{i,\perp}$ 的预测偏差。
