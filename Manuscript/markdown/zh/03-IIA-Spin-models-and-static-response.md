---
bibliography: ../../tex/v2.0/references.bib
---

# II. THEORETICAL FRAMEWORK

<a id="sec-theory"></a>

## A. Spin models and static response

考虑零温下含 $L$ 个格点的一维周期链。
令晶格间距和交换耦合强度均为 1。设格点 $i$ 处的外场 $g_i$ 与算符 $O_i$ 耦合，则体系的哈密顿量以及相应的密度为

<a id="eq-density"></a>

$$
H[\boldsymbol{g}]=H_{\mathrm{int}}-\sum_i g_i O_i,\qquad
\rho_i=\langle O_i\rangle=-\frac{\partial E_0}{\partial g_i}
\tag{1}
$$

其中 $E_0$ 为基态能量。后一个等式由 Hellmann–Feynman 定理得到 [@wu_linking_2006; @alcaraz_density_2007]。

用 Pauli 矩阵表示，TFIM 的哈密顿量为

<a id="eq-ising"></a>

$$
H_{\mathrm{I}}=-\sum_i \sigma_i^z\sigma_{i+1}^z-\sum_i g_i\sigma_i^x
\tag{2}
$$

此时 $O_i=\sigma_i^x$，密度就是横向磁化 $\langle\sigma_i^x\rangle\in[-1,1]$ [@mao_testing_2021]。
对于三态 Potts 链，哈密顿量写为

<a id="eq-potts"></a>

$$
\begin{aligned}
H_{\mathrm{P}}={}&-\tfrac12\sum_i(Z_i Z_{i+1}^\dagger+Z_i^\dagger Z_{i+1}) \\
&-\tfrac12\sum_i g_i(X_i+X_i^\dagger)
\end{aligned}
\tag{3}
$$

其中 $Z|a\rangle=e^{2\pi ia/3}|a\rangle$，$X|a\rangle=|(a+1)\bmod 3\rangle$，$a=0,1,2$。
与外场耦合的算符为 $O_i=(X_i+X_i^\dagger)/2$，对应密度 $\langle X_i+X_i^\dagger\rangle/2$ 的取值范围为 $[-1/2,1]$。

在热力学极限下，随着横场 $g$ 增大，两种自旋链都在 $g_c=1$ 处发生从有序相到顺磁相的连续量子相变 [@pfeuty1970; @wu1982; @vongehlen1986]。我们将基态能量分为体系的内部能量和外场耦合能。对 $E_0$ 作 Legendre–Fenchel 变换，可将这一关系写为 [@lieb1983]

<a id="eq-legendre"></a>

$$
\begin{aligned}
F[\boldsymbol{\rho}]&=\sup_{\boldsymbol{g}}\bigl\{E_0[\boldsymbol{g}]+\boldsymbol{g}\cdot\boldsymbol{\rho}\bigr\},\\
E_0[\boldsymbol{g}]&=\min_{\boldsymbol{\rho}}\bigl\{F[\boldsymbol{\rho}]-\boldsymbol{g}\cdot\boldsymbol{\rho}\bigr\}
\end{aligned}
\tag{4}
$$

第一式定义了与外场无关的内部能量泛函 $F$，第二式表明，给定外场后，使总能量最小的密度就是基态密度。
若极小值位于密度定义域内部，且泛函在该处可微，则密度满足

<a id="eq-euler"></a>

$$
\frac{\partial F}{\partial\rho_i}=g_i
\tag{5}
$$

在均匀场下，记每格点的基态能量为 $e(g)=E_0[g\mathbf{1}]/L$，均匀密度为 $r(g)=-e'(g)$，其中 $\mathbf{1}$ 为各分量均为 1 的向量。在 $r(g)$ 随场强严格单调变化的区间内，可以由均匀密度反解出场强 $g(r)$，从而得到每格点的内部能量及其导数

<a id="eq-hom"></a>

$$
f_{\mathrm{hom}}(r)=e(g(r))+g(r)r,\qquad f_{\mathrm{hom}}'(r)=g(r)
\tag{6}
$$

对于 TFIM，能隙 $2|g-1|$ 在 $g_c$ 处闭合，此时 $e_{\mathrm I}=-4/\pi$，$r_c=2/\pi$ [@pfeuty1970]。Potts 链的均匀状态方程则由数值计算得到。

将式 [(6)](#eq-hom) 逐格点应用于非均匀体系，就得到局域密度近似 [@alcaraz_density_2007; @mao_testing_2021]，

<a id="eq-lda"></a>

$$
F_{\mathrm{LDA}}[\boldsymbol{\rho}]=\sum_i f_{\mathrm{hom}}(\rho_i),\qquad
\rho_i^{\mathrm{LDA}}=r(g_i)
\tag{7}
$$

只要已知均匀链每格点的精确内部能量 $f_{\mathrm{hom}}(r)$，LDA 就能给出任意均匀场下的正确能量和密度。然而，式 [(7)](#eq-lda) 中每个格点的密度仅由该处的外场决定。

静态响应矩阵的元素 $\chi_{ij}=\partial\rho_i/\partial g_j$ 描述格点 $j$ 处的场强变化对格点 $i$ 处密度的影响。反过来，将式 [(5)](#eq-euler) 两边对 $\rho_j$ 求导，得到 $\partial g_i/\partial\rho_j=\partial^2 F/\partial\rho_i\partial\rho_j$。这些二阶导数组成刚度矩阵 $K$，其元素记为 $K_{ij}$。在均匀态附近，$\delta\boldsymbol{\rho}=\chi\delta\boldsymbol{g}$，$\delta\boldsymbol{g}=K\delta\boldsymbol{\rho}$。

由于平移对称性，矩阵 $\chi$ 和 $K$ 的元素都只依赖格点间距。作傅里叶变换后，两个矩阵均为对角矩阵，可以对每个波矢分别求逆。取 $\eta_q=\sum_j e^{-iqj}\eta_j$，其中 $q=2\pi n/L$。记 $\chi(q;g)$ 为波矢 $q$ 下的静态响应函数。当 $\chi$ 可逆时，有

<a id="eq-stiffness-response"></a>

$$
K(q;r)=\frac{1}{\chi(q;g(r))},\qquad
K(0;r)=\frac{dg}{dr}=f_{\mathrm{hom}}''(r)
\tag{8}
$$

对于微小的密度变化 $\boldsymbol{\eta}$，内部能量可展开为

<a id="eq-expansion"></a>

$$
\begin{aligned}
F[r\mathbf{1}+\boldsymbol{\eta}]={}&L\,f_{\mathrm{hom}}(r)+g(r)\sum_i\eta_i\\
&+\frac{1}{2L}\sum_q K(q;r)|\eta_q|^2
+O(\|\boldsymbol{\eta}\|^3)
\end{aligned}
\tag{9}
$$

对于空间平均值为零的密度波，一阶项消失。要激发振幅相同的密度波，$K(q;r)$ 越大，所需的能量就越多。反过来，若固定弱外场的调制振幅，$K(q;r)$ 越大，诱导密度波的振幅就越小。下文将 $K(q;r)$ 称为密度波的刚度，简称刚度。零波矢对应的刚度 $K(0;r)$ 称为均匀刚度。

LDA 对所有波矢均取相同的刚度 $K(0;r)$。要检验这一近似，只需计算均匀链的静态响应函数 $\chi(q;g)$ [@kubo1957]。对 TFIM，我们利用 Jordan–Wigner 和 Bogoliubov 变换求得双准粒子激发的贡献 [@pfeuty1970]。对 Potts 链，我们在零电荷、电荷共轭为偶的扇区内作精确对角化（ED），再在相应的动量扇区求解投影方程。两种模型的基态能量和 $\chi(q;g)$ 的计算方法见[补充材料第 A 节](12-Supplemental-Material.md#sec-a)。

