---
bibliography: ../../tex/v2.0/references.bib
---

# III. NUMERICAL RESULTS

<a id="sec-numerics"></a>

在有限周期链上施加非均匀外场 $g_i=g+\lambda v_i$。我们仅用相同环长下均匀链的状态方程和静态响应构造 NRC 泛函，将自洽求得的密度 $\rho_i^{\mathrm{app}}$ 与直接求解自旋模型得到的基准密度 $\rho_i$ 比较。定义绝对密度误差和相对密度误差为

<a id="eq-errors"></a>

$$
d=\operatorname{rms}_i(\rho_i^{\mathrm{app}}-\rho_i),\qquad
\epsilon=\frac{d}{\operatorname{rms}_i(\rho_i-r(g))}
\tag{33}
$$

其中 $r(g)$ 为同一环长下的均匀密度。将绝对密度误差除以诱导密度的均方根，便于比较不同背景场和调制振幅下的预测精度。

前三项实验中，Ising 链取 $L=64,128,256$，Potts 链取 $L=12,14,16$。均匀链的状态方程和静态响应按[补充材料第 A 节](12-Supplemental-Material.md#sec-a) 计算。非均匀场下，Ising 链的基准密度由奇异值分解得到，Potts 链则在保留全部动量扇区的条件下作精确对角化。

如图 [2](#fig-nrc) 所示，我们从 LDA 密度 $\rho_i^{(0)}=r(g_i)$ 出发，用 L-BFGS-B 方法最小化总能量 $\mathcal E=F_{\mathrm{NRC}}-\sum_i g_i\rho_i$。每次更新密度时，参考密度 $r_*$ 和非局域修正核 $W(q;r_*)$ 也随之更新。在极小值附近进一步求解欧拉方程 $s_i=\partial\mathcal E/\partial\rho_i=0$。前三项实验中，NRC 解的最大绝对残差 $\max_i|s_i|$ 均小于 $2\times10^{-14}$。完整变分方程、插值和求解方法见[补充材料第 C 节](12-Supplemental-Material.md#sec-c)。

<a id="fig-nrc"></a>

<p align="center">
  <img src="figures/fig-2-nrc.png" alt="图 2　NRC 泛函的自洽求解流程" width="88%" style="max-width: 100%; height: auto;">
</p>

**图 2**　NRC 密度的自洽求解。$n$ 为迭代步数，$\varepsilon_{\mathrm{tol}}$ 为欧拉方程残差的收敛容差。

## A. Weak-field error scaling

根据式 [(27)](06-IID-Second-order-response-and-residual-error.md#eq-error)，固定背景场和调制波形时，若泛函对该波形的线性响应存在误差，绝对密度误差的首项正比于 $\lambda$，而 NRC 的误差为 $O(\lambda^2)$。为检验这一预言，我们在弱场下取 $d\simeq A\lambda^p$，在双对数坐标下作线性拟合

<a id="eq-log-fit"></a>

$$
\log d=c+p\log\lambda
\tag{34}
$$

斜率 $p$ 即为误差标度指数。为同时检验不同波长下的线性响应，我们将一次和三次谐波叠加为双模外场。令 $t_i=2\pi i/L$，归一化前的波形为

<a id="eq-mixed"></a>

$$
v_i^{\mathrm{mix}}=\cos(t_i+0.25)+0.62\sin(3t_i-0.4)
\tag{35}
$$

以下各组计算均先减去调制波形的空间平均值，再归一化至 $\max_i|v_i|=1$，使得 $g$ 表示外场的空间平均值，$\lambda$ 表示外场偏离这一平均值的最大幅度。

对于 Ising 链，我们将 NRC 与 LDA 及式 [(10)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-gga) 中的最近邻 GGA 进行比较。对于 Potts 链，除 LDA 外，我们还根据式 [(13)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-range) 构造了两种短程泛函 R1 和 R2，其作用范围分别为 $R=1$ 和 $R=2$，具体形式为

<a id="eq-short-range"></a>

$$
\begin{aligned}
F_R[\boldsymbol{\rho}]={}&F_{\mathrm{LDA}}[\boldsymbol{\rho}]\\
&+\frac12\sum_i\sum_{\ell=1}^{R}
b_\ell\!\left(\frac{\rho_i+\rho_{i+\ell}}{2}\right)
(\rho_i-\rho_{i+\ell})^2
\end{aligned}
\tag{36}
$$

在每个均匀密度下，我们选取波矢 $q=2\pi n/L$，其中 $n$ 为不超过 $L/2$ 的正偶数。通过最小化式 [(13)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-range) 中的刚度 $K_R(q;r)$ 与精确刚度之间的相对误差平方和，确定式 [(36)](#eq-short-range) 中的耦合系数 $b_\ell(r)$。这样，双模外场中的一次和三次谐波均未参与拟合，可以独立检验短程泛函对这些波矢下密度响应的预测能力。

我们在临界场两侧取 $g=0.92$ 和 $1.08$，分别施加一次谐波 $\cos(t_i+0.25)$ 和式 [(35)](#eq-mixed) 中的双模调制。对于每种波形，将调制振幅 $\lambda$ 从 $0.008$ 起连续减半七次，并在各个振幅下重新计算基准密度。选取最小的四个振幅进行等权双对数线性拟合，以确定误差标度指数 $p$。

图 [3](#fig-accuracy)（a）、（b）给出了 $g=0.92$ 时双模外场下的计算结果。对于两个模型，LDA 和短程泛函的密度误差均随调制振幅近似线性减小，而 NRC 的密度误差则近似正比于调制振幅的平方。进一步改变环长、背景场和调制波形，两个模型各有 12 组计算，均呈现相同的规律。Ising 链和 Potts 链中 NRC 的拟合指数 $p$ 与 2 的偏差分别小于 $8\times10^{-5}$ 和 $5\times10^{-4}$，而所有局域和短程泛函的拟合指数与 1 的偏差均小于 $7\times10^{-5}$。

这 24 组结果均与式 [(27)](06-IID-Second-order-response-and-residual-error.md#eq-error) 一致。所考察的局域和短程泛函仍有一阶密度误差，而 NRC 的剩余误差从二阶开始。

<a id="fig-accuracy"></a>

![图 3　双模外场下诱导密度的预测误差](figures/fig-3-accuracy.png)

**图 3**　双模外场［式 [(35)](#eq-mixed)］下诱导密度的预测误差。（a）、（b）$g=0.92$ 时的绝对误差，括号内为最小的四个振幅对应的双对数拟合斜率，其中（b）中的 R1 和 R2 为通过刚度拟合得到的 Potts 短程泛函。（c）、（d）$\lambda=5\times10^{-4}$ 时的相对误差，比较不同作用范围下未经重新拟合的 NRC 截断结果、线性响应预测及完整 NRC 的结果。阴影标出临界场 $g_c=1$。
