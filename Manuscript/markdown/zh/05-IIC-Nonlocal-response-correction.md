---
bibliography: ../../tex/v2.0/references.bib
---

## C. Nonlocal response correction

<a id="sec-nrc"></a>

式 [(9)](03-IIA-Spin-models-and-static-response.md#eq-expansion) 中，LDA 给出了正确的均匀态能量和一阶导数，但对所有波矢均取相同的刚度 $K(0;r)$。要恢复各个波矢下的刚度，只需在二阶能量中补入

<a id="eq-correction"></a>

$$
G^{(2)}[\boldsymbol{\eta};r]=\frac{1}{2L}\sum_{q\ne0}
\Delta K(q;r)|\eta_q|^2
\tag{19}
$$

式 [(15)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-delta) 中的 $\Delta K(q;r)$ 已扣除 LDA 包含的均匀刚度。这一修正由均匀链的静态响应唯一确定，无需额外拟合参数。

为将式 [(19)](#eq-correction) 推广到一般的非均匀密度分布，我们引入光滑的密度映射 $u_i=h(\rho_i)$，并选取随试探密度光滑变化的参考密度 $r_*[\boldsymbol{\rho}]$。对所考察的每个均匀密度 $r$，我们要求 $r_*[r\mathbf{1}]=r$ 且 $h'(r)\ne0$。记 $u_q$ 为 $u_i$ 的傅里叶分量，非局域响应修正（NRC）泛函可写为

<a id="eq-nrc-general"></a>

$$
\begin{aligned}
F_{\mathrm{NRC}}[\boldsymbol{\rho}]
={}&F_{\mathrm{LDA}}[\boldsymbol{\rho}]\\
&+\frac{1}{2L[h'(r_*)]^2}
\sum_{q\ne0}\Delta K(q;r_*)|u_q|^2\\
&+\mathcal{R}[\boldsymbol{\rho}]
\end{aligned}
\tag{20}
$$

其中 $\mathcal R$ 为光滑修正项，其能量展开从三阶开始。在均匀态下，非零波矢对应的傅里叶分量 $u_q$ 均为零。因此，非局域修正及其一阶变分均为零，均匀态能量和状态方程保持不变。

令 $\rho_i=r+\eta_i$。当 $q\ne0$ 时，$u_q=h'(r)\eta_q+O(\|\boldsymbol{\eta}\|^2)$，故 $|u_q|^2$ 中的因子 $[h'(r)]^2$ 与式 [(20)](#eq-nrc-general) 分母中的相应因子抵消。只要非局域修正核 $W(q;r)=\Delta K(q;r)/[h'(r)]^2$ 关于 $r$ 连续，参考密度的变化就不影响二阶能量。于是

<a id="eq-match"></a>

$$
K_{\mathrm{NRC}}(q;r)
=K(0;r)+\Delta K(q;r)=K(q;r)
\tag{21}
$$

该式对包括零波矢在内的所有 $q$ 均成立。因此，只要均匀链的状态方程和静态响应精确，NRC 就能恢复各个波矢下的精确线性响应。

线性响应并未唯一确定 $h$ 和 $r_*$。下面根据两个模型各自的对称性选取这两个量，并取 $\mathcal R=0$。

在 TFIM 中，独立翻转任意格点上 $\rho_i$ 的符号，内部能量泛函保持不变 [@mao_testing_2021]。因此，我们采用平方密度 $u_i=\rho_i^2$ 和均方根密度 $r_*=(L^{-1}\sum_i\rho_i^2)^{1/2}$。当 $r_*>0$ 时，修正后的泛函为

<a id="eq-nrcising"></a>

$$
F_{\mathrm{NRC}}^{\mathrm{I}}=F_{\mathrm{LDA}}^{\mathrm{I}}
+\frac{1}{8Lr_*^2}\sum_{q\ne0}
\Delta K_{\mathrm{I}}(q;r_*)|u_q|^2
\tag{22}
$$

Potts 链的横场算符有三个本征值 $1,-1/2,-1/2$，不存在使该算符变号的幺正变换。我们直接采用密度及其空间平均值 $\bar\rho=L^{-1}\sum_i\rho_i$，得到

<a id="eq-nrcpotts"></a>

$$
F_{\mathrm{NRC}}^{\mathrm{P}}=F_{\mathrm{LDA}}^{\mathrm{P}}
+\frac{1}{2L}\sum_{q\ne0}
\Delta K_{\mathrm{P}}(q;\bar\rho)|\rho_q|^2
\tag{23}
$$

为考察格点间的耦合强度如何随距离变化，我们对刚度作傅里叶逆变换

<a id="eq-realspace"></a>

$$
K_{ij}(r)=\frac{1}{L}\sum_q e^{iq(i-j)}K(q;r)
\tag{24}
$$

由于 LDA 对刚度矩阵的贡献仅为对角元 $K(0;r)\delta_{ij}$，非对角元完全来自非局域响应修正。在热力学极限下，对式 [(12)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-critical) 中两个模型在临界点处的非解析项作傅里叶逆变换，可以得到刚度矩阵元随格点间距 $\ell=|i-j|$ 增大的渐近形式

<a id="eq-tails"></a>

$$
K_{ij}^{\mathrm{I}}(r_c)\sim-\frac{\pi}{2\ell\log^2\ell},
\qquad
K_{ij}^{\mathrm{P}}(r_c)\sim-\frac{C_{\mathrm{P}}}{\ell^{7/5}}
\tag{25}
$$

其中 $C_{\mathrm{P}}>0$。可见，在临界点处，两个模型的长程耦合都随格点间距缓慢衰减。相距较远的两个格点之间的耦合虽弱，但许多这样的耦合对刚度的总贡献仍可能很大。在后续数值实验中，我们将保持均匀刚度不变，逐步缩短泛函的作用范围，考察长程耦合对密度预测精度的影响。
