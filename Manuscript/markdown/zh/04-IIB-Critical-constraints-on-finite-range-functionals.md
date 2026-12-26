---
bibliography: ../../tex/v2.0/references.bib
---

## B. Critical constraints on finite-range functionals

<a id="sec-range"></a>

当密度随位置缓慢变化时，从相邻格点的密度差入手改进 LDA 是一个自然的选择。
对于 TFIM，Mao 等人提出的广义梯度近似（GGA）具有如下形式 [@mao_testing_2021]，

<a id="eq-gga"></a>

$$
F_{\mathrm{GGA}}=F_{\mathrm{LDA}}+
J_{\mathrm{eff}}\sum_i(\rho_i^2-\rho_{i+1}^2)^2
\tag{10}
$$

其中 $J_{\mathrm{eff}}=0.35$ 由基态能量拟合确定。采用密度的平方可以保证单独改变任一格点上密度的符号时能量不变，第 [II.C](05-IIC-Nonlocal-response-correction.md#sec-nrc) 节将进一步讨论这一对称性。
令 $\rho_i=r+\eta_i$，保留 $\boldsymbol{\eta}$ 的一阶项，密度平方之差为 $2r(\eta_i-\eta_{i+1})$。
将所得的二阶能量与式 [(9)](03-IIA-Spin-models-and-static-response.md#eq-expansion) 比较，得到

<a id="eq-kgga"></a>

$$
K_{\mathrm{GGA}}(q;r)=K(0;r)+32J_{\mathrm{eff}}r^2\sin^2(q/2)
\tag{11}
$$

对均匀密度，这一梯度修正项为零。对缓慢变化的密度，新增修正项正比于 $q^2$。

图 [1](#fig-stiffness) 展示了 TFIM 能隙闭合时发生的变化。在 $g=0.92$ 处，精确解和 GGA 在 $q=0$ 处给出相同的有限刚度，在小 $q$ 区域也很接近。到了 $g=1$，两者给出的均匀刚度都为零，长波刚度却相差很大。

<a id="fig-stiffness"></a>

![图 1　无限长 Ising 链的长波刚度](figures/fig-1-stiffness.png)

**图 1**　无限长 Ising 链的长波刚度。实线为精确刚度，由热力学极限下的静态响应按式 [(8)](03-IIA-Spin-models-and-static-response.md#eq-hessian) 求得，具体计算见[补充材料第 A 节](12-Supplemental-Material.md#sec-a)。虚线为式 [(11)](#eq-kgga) 给出的最近邻 GGA 结果。在每个场强下，两者给出的均匀刚度相同。在 $g=1$ 处，GGA 严重低估了激发长波密度起伏所需的能量。

这一差异源于临界点处静态响应的长波行为。在两个模型中，能量密度的标度维数 $x_\varepsilon$ 决定了密度关联随距离衰减的快慢。Ising 链的 $x_\varepsilon=1$，静态响应呈对数发散，与精确解一致。Potts 链的 $x_\varepsilon=4/5$，静态响应则呈幂律发散 $\chi_{\mathrm P}(q;1)\propto |q|^{-2/5}$ [@vongehlen1986; @lencses_excited_2014]。具体推导见[补充材料第 B 节](12-Supplemental-Material.md#sec-b)。

由 $K=1/\chi$ 可知，在热力学极限下，两种模型的临界刚度在 $|q|\to0$ 时分别满足

<a id="eq-critical"></a>

$$
\begin{aligned}
K_{\mathrm{I}}(q;r_c)&\sim\frac{\pi}{\log(\Lambda/|q|)},\\
K_{\mathrm{P}}(q;r_c)&\sim A_{\mathrm{P}}|q|^{2/5}
\end{aligned}
\tag{12}
$$

其中 $r_c$ 为各自的临界密度，$\Lambda$ 是微观波矢尺度，$A_{\mathrm{P}}>0$。两个模型的临界刚度以不同的方式趋于零，但都比 $q^2$ 衰减得慢。这就解释了图 [1](#fig-stiffness) 中的差异。最近邻 GGA 虽然在临界点处给出了正确的均匀刚度，但其长波刚度正比于 $q^2$，因而低估了激发长波密度起伏所需的能量。

这自然引出了一个问题：如果我们逐步扩大泛函的作用范围，能否在某个有限范围内精确再现体系的刚度？

我们将均匀密度下 $K_{ij}$ 可以非零的最大格点间距 $R$ 定义为泛函的作用范围。即使泛函包含多个格点密度的乘积，这一定义也适用。
作傅里叶变换后，相距 $\ell$ 的两个格点之间的耦合对刚度的贡献正比于 $\cos(\ell q)$。
如果泛函对任意均匀密度都能再现 $f_{\mathrm{hom}}(r)$，那么对均匀密度 $r$ 求二阶导数也必然得到正确的 $K(0;r)$。
因此，任何作用范围为 $R$ 的平移不变泛函都有

<a id="eq-range"></a>

$$
\begin{aligned}
K_R(q;r)-K(0;r)
&=2\sum_{\ell=1}^R b_\ell(r)[1-\cos(\ell q)]\\
&=q^2\sum_{\ell=1}^R\ell^2 b_\ell(r)+O(q^4)
\end{aligned}
\tag{13}
$$

反过来，式 [(13)](#eq-range) 也给出了有限作用范围足以再现完整线性响应的条件。
假设在临界密度 $r_c$ 处，精确刚度 $K(q;r_c)$ 在整个布里渊区内恰好是次数不超过 $R$ 的偶三角多项式，且 $R$ 不随系统尺寸增大。此时可以构造泛函

<a id="eq-finite-example"></a>

$$
F_R[\boldsymbol{\rho}]=F_{\mathrm{LDA}}[\boldsymbol{\rho}]
+\frac12\sum_i\sum_{\ell=1}^{R} b_\ell(r_c)
(\rho_i-\rho_{i+\ell})^2
\tag{14}
$$

对任意均匀密度，新增项都为零。由于 LDA 已给出正确的均匀刚度，新增项的二阶导数恰好补足 $K(q;r_c)-K(0;r_c)$。
因此，这个作用范围为 $R$ 的泛函能够再现临界态的完整线性响应，包括刚度 $K$ 为零时静态响应的发散。

例如，若 $K(q;r_c)=2b(1-\cos q)$，其中 $b>0$，则即使 $\chi(q)$ 按 $q^{-2}$ 发散，也只需最近邻耦合。因此，量子临界性本身并不必然要求泛函具有长程耦合，关键在于临界刚度对波矢的具体依赖形式。

不过，有限范围泛函无法精确再现刚度，并不意味着它不能准确描述长波响应。远离临界点时，体系具有有限的关联长度，且均匀静态响应有限、非零，精确刚度在 $q=0$ 附近具有解析的偶次幂展开。对于任意固定的有限 $R$，式 [(13)](#eq-range) 中的刚度也具有相同的展开形式。因此，只要匹配 $q^2$ 项的系数，就能将长波刚度误差从 $O(q^2)$ 降至 $O(q^4)$。这也就解释了为什么在非临界区，当外场波长远大于关联长度时，有限范围泛函通常能够较好地描述密度响应。

在临界点处，两个模型均满足 $K(0;r_c)=0$。对于作用范围固定且耦合系数有限的泛函，由式 [(13)](#eq-range) 可知，$K_R(q;r_c)$ 至多为 $q^2$ 量级，因此当 $q\to0$ 时，两个模型均有 $K_R(q;r_c)/K(q;r_c)\to0$。这意味着，即使有限范围泛函能够精确再现均匀临界态的能量和密度，也仍会低估长波密度波的刚度。

尽管两个模型的临界刚度均无法由固定有限范围的泛函精确再现，但不同的非解析形式可能使有限范围泛函在两个模型中表现出不同的预测精度。

上文讨论的是临界点处 $q\to0$ 的情形。为进一步比较两个模型在临界点附近的密度预测误差，我们从相变两侧分别接近临界点，同时保持 $q\xi$ 为非零的常数，使外场调制波长始终与关联长度 $\xi$ 保持固定比例。

在这一临界交叉区域内，均匀刚度 $K(0;r)$ 仍为正。以 LDA 为例，它给出了精确的均匀刚度，但忽略了刚度随波矢变化的部分

<a id="eq-delta"></a>

$$
\Delta K(q;r)=K(q;r)-K(0;r)
\tag{15}
$$

对于波矢为 $q$ 的弱外场，诱导密度波的振幅与刚度成反比。因此，当有限范围泛函给出的刚度 $K_R(q;r)>0$ 时，线性响应下密度波振幅的相对误差为

<a id="eq-relative-response"></a>

$$
\epsilon_R(q;r)
=\frac{|K_R(q;r)-K(q;r)|}{K_R(q;r)}
\tag{16}
$$

将 LDA 的刚度 $K(0;r)$ 代入式 [(16)](#eq-relative-response)，得到 $\epsilon_{\mathrm{LDA}}=|\Delta K(q;r)|/K(0;r)$。因此，LDA 在临界点附近的预测精度取决于刚度修正相对于均匀刚度的大小。相关标度关系的具体推导见[补充材料第 B 节](12-Supplemental-Material.md#sec-b)。

对于 Ising 链，令 $m=|g-1|$。当 $q\xi$ 固定时，均匀响应与非零波矢下的响应具有相同的对数发散项。因此，均匀刚度为 $1/\log(1/m)$ 量级，而刚度修正 $\Delta K$ 仅为 $1/\log^2(1/m)$ 量级，从而有

<a id="eq-lda-ising-error"></a>

$$
\epsilon_{\mathrm{LDA}}^{\mathrm I}
=O\!\left(\frac{1}{\log(1/m)}\right)
\tag{17}
$$

对于 Potts 链，刚度的主导项就随波矢变化，$\Delta K$ 与均匀刚度同为 $\xi^{-2/5}$ 量级，因而

<a id="eq-lda-potts-error"></a>

$$
\epsilon_{\mathrm{LDA}}^{\mathrm P}
\simeq\left|\mathcal K_\pm(q\xi)-1\right|
\tag{18}
$$

其中 $\mathcal K_\pm$ 为相变两侧的刚度标度函数，满足 $\mathcal K_\pm(0)=1$。

可见，当外场的调制波长与关联长度相当时，Ising 链的 LDA 相对误差随 $m\to0$ 缓慢趋于零，而 Potts 链的 LDA 相对误差一般趋于一个非零值。因此，即使有限范围泛函未能准确描述刚度随波矢的变化，仍可能较好地预测 Ising 链的密度响应。对于 Potts 链，忽略 $\Delta K$ 会使刚度的主导项出现偏差，因而可能导致更大的密度预测误差。