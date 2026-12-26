---
bibliography: ../../tex/v2.0/references.bib
---

# Supplemental Material

<a id="sec-a"></a>

## A. Static response of the spin chains

构造正文中的 NRC 泛函，需要知道均匀链的状态方程和静态响应函数 $\chi(q;g)$。沿用正文[第 II.A 节](03-IIA-Spin-models-and-static-response.md#sec-theory)的记号，考虑均匀场 $g$ 下含 $L$ 个格点的周期链。设基态 $|0\rangle$ 非简并，能量为 $E_0$。记 $O_q=\sum_j e^{-iqj}O_j$，其中 $q=2\pi n/L$，则

$$
e(g)=E_0/L,\qquad
r(g)=-e'(g)=\langle0|O_{q=0}|0\rangle/L,\qquad
f_{\mathrm{hom}}(r)=e(g)+gr
\tag{A1}
$$

令 $Q=I-|0\rangle\langle0|$，$G=Q(H-E_0)^{-1}_{\perp}Q$，其中只在与基态正交的子空间内求逆。将基态本征方程对格点场强 $g_j$ 求导，得到 $Q|\partial_{g_j}0\rangle=GO_j|0\rangle$。利用平移和反演对称性，可将静态响应矩阵的元素及其傅里叶变换写为 [@kubo1957]

$$
\begin{aligned}
\chi_{ij}&=2\operatorname{Re}\langle0|O_i G O_j|0\rangle,\\
\chi(q;g)&=\frac{2}{L}\langle0|O_{-q}G O_q|0\rangle\\
&=\frac{2}{L}\sum_{n>0}
\frac{|\langle n|O_q|0\rangle|^2}{E_n-E_0}
\end{aligned}
\tag{A2}
$$

在正横场下，TFIM 的基态具有偶宇称。在这一扇区内，Jordan–Wigner 费米子满足反周期边界条件，允许的波矢为 $k=(2m+1)\pi/L$ [@pfeuty1970]。记

$$
\begin{gathered}
A_k=g-\cos k,\qquad B_k=\sin k,\qquad
D_k=\sqrt{A_k^2+B_k^2},\\
(\cos\theta_k,\sin\theta_k)=(A_k,B_k)/D_k
\end{gathered}
\tag{A3}
$$

经 Bogoliubov 变换，准粒子的激发能为 $2D_k$。由基态能量及其对场强的导数可得

$$
e_{\mathrm I,L}=-\frac1L\sum_k D_k,\qquad
r_{\mathrm I,L}=\frac1L\sum_k\frac{A_k}{D_k},\qquad
\chi_{\mathrm I,L}(0;g)=\frac1L\sum_k\frac{B_k^2}{D_k^3}
\tag{A4}
$$

密度算符 $\sigma_j^x=1-2c_j^\dagger c_j$ 作用于基态时，产生的激发态只有双准粒子态。对于波矢分别为 $k$ 和 $-k-q$ 的一对准粒子，$O_q$ 的矩阵元模方为 $4\sin^2[(\theta_k+\theta_{k+q})/2]$。由于对所有 $k$ 求和时每对准粒子都被计入两次，式（A2）可化为

$$
\chi_{\mathrm I,L}(q;g)=\frac1L\sum_k
\frac{1-(A_kA_{k+q}-B_kB_{k+q})/(D_kD_{k+q})}
{D_k+D_{k+q}}
\tag{A5}
$$

当 $q=0$ 时，式（A5）还原为式（A4）中 $\chi_{\mathrm I,L}(0;g)$ 的表达式。

对于三态 Potts 链，我们在零电荷、电荷共轭为偶的扇区内作精确对角化（ED），由所得基态按式（A1）求出均匀状态方程。为避免在式（A2）中对所有激发态求和，我们在 $O_q|0\rangle$ 所属的动量扇区内求解线性方程

$$
\begin{aligned}
(H-E_0+|0\rangle\langle0|)|x_q\rangle
&=QO_q|0\rangle,\\
\chi_{\mathrm P,L}(q;g)
&=\frac{2}{L}\operatorname{Re}
\langle0|O_{-q}|x_q\rangle
\end{aligned}
\tag{A6}
$$

方程左端的基态投影算符保证解的唯一性。当 $q=0$ 时，右端的投影算符 $Q$ 扣除了基态分量 $Lr|0\rangle$。当 $q\ne0$ 时，由平移对称性可知，$O_q|0\rangle$ 已与基态正交。这样便可直接求得 $\chi_{\mathrm P,L}(q;g)$，无需逐一计算激发态。


<a id="sec-b"></a>

## B. Critical scaling of the stiffness

正文第 II.B 节对有限范围泛函的分析用到了两个模型的临界标度关系。本节先推导临界点处的长波刚度，再考察临界点附近刚度修正的标度行为。

<a id="sec-b-critical"></a>

在热力学极限下，式（A5）中的求和 $L^{-1}\sum_k$ 变为积分 $\int_{-\pi}^{\pi}dk/(2\pi)$。在 Ising 链的临界点 $g=1$ 处，低能色散满足 $D_k\simeq |k|$。当 $|q|\ll |k|\ll1$ 时，被积函数趋近于 $1/|k|$。将无隙点两侧的贡献相加，得到

$$
\chi_{\mathrm I}(q;1)
=\frac{1}{\pi}\log(\Lambda/|q|)+O(1)
$$

其中 $\Lambda$ 为微观波矢尺度。

两个模型的静态响应函数在长波极限下以不同的方式发散。这一差异可由密度关联函数的标度性质来解释。在临界点处，密度算符的连通关联函数在长距离下满足 [@sondhi_continuous_1997; @zou_conformal_2020; @lencses_excited_2014]

<a id="eq-correlator"></a>

$$
\langle O(x,\tau)O(0,0)\rangle_c
\sim \frac{A}{(x^2+c^2\tau^2)^{x_\varepsilon}}
\tag{B1}
$$

其中 $\tau$ 为虚时间，$c$ 为激发速度，$x_\varepsilon$ 为能量密度的标度维数。

将连通关联函数对空间作傅里叶变换，再对虚时间积分，即得 $\chi(q;1)$。由于傅里叶因子的振荡，长距离贡献在 $1/|q|$ 附近被有效截断。因此，$\chi(q;1)$ 的奇异部分正比于径向积分 $\int_a^{1/|q|}du\,u^{1-2x_\varepsilon}$，其中 $u=\sqrt{x^2+c^2\tau^2}$，$a$ 为微观截断长度。

对于 Ising 链，$x_\varepsilon=1$，上述积分呈对数发散，与式（A5）的结果一致。对于 Potts 链，$x_\varepsilon=4/5$，对应的幂律发散为 $\chi_{\mathrm P}(q;1)\propto |q|^{-2/5}$。对 $\chi(q;1)$ 取倒数，即得正文式 [(12)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-critical) 中两个模型的临界刚度。

<a id="sec-b-crossover"></a>

在临界点附近，LDA 的相对密度误差取决于刚度修正 $\Delta K$ 相对于均匀刚度 $K(0;r)$ 的大小。为比较两个模型的标度行为，我们将 $q\xi$ 固定为非零常数，从相变两侧分别趋近临界点。

对于 Ising 链，令 $m=|g-1|$。由于 $\xi\propto m^{-1}$ [@pfeuty1970]，可取 $q=ms$ 并固定 $s$。在式（A5）中，波矢区间 $m,|q|\ll |k|\ll1$ 对 $\chi_{\mathrm I}(0;g)$ 和 $\chi_{\mathrm I}(ms;g)$ 的贡献具有相同的主导项 $\pi^{-1}\log(1/m)$。两者相减时，对数发散项相消，远离无隙点的波矢对差值的贡献也随 $q\to0$ 消失。

为计算这一差值，我们在低能区采用近似 $D_k\simeq\sqrt{k^2+m^2}$，并引入虚频 $\omega$。于是，式（A5）的低能贡献可写为

$$
I(q)=2\int\frac{d\omega\,dk}{(2\pi)^2}
\frac{\omega^2+k(k+q)-m^2}
{(\omega^2+k^2+m^2)
[\omega^2+(k+q)^2+m^2]}
\tag{B2}
$$

将分母中的两个因子记为 $U,V$，利用下列 Feynman 参数公式合并分母

$$
\frac{1}{UV}=\int_0^1dx\,[xU+(1-x)V]^{-2}
$$

平移积分变量后，分母中的质量项变为 $m^2+x(1-x)q^2$。对两个积分采用相同的紫外截断，求出差值 $I(0)-I(q)$ 后再移去截断，得到

$$
\chi_{\mathrm I}(0;g)-\chi_{\mathrm I}(ms;g)
\longrightarrow
\frac{1}{2\pi}\int_0^1dx\,
\log[1+x(1-x)s^2]
$$

由 $K=1/\chi$ 可知，将上式左端的差值除以 $\chi_{\mathrm I}(0;g)\chi_{\mathrm I}(ms;g)$，即得刚度修正。利用两个静态响应函数共有的对数发散项，得到

<a id="eq-crossover"></a>

$$
\log^2(1/m)\,\Delta K_{\mathrm I}(ms;r)
\longrightarrow
\frac{\pi}{2}\int_0^1 dx\,
\log[1+x(1-x)s^2]
\tag{B3}
$$

因此，在 $q\xi$ 固定时，Ising 链的均匀刚度为 $1/\log(1/m)$ 量级，而刚度修正仅为 $1/\log^2(1/m)$ 量级。

对于 Potts 链，关联长度满足 $\xi\propto |g-1|^{-5/6}$ [@lencses_excited_2014]。当 $q=0$ 时，式（B1）对应的径向积分在关联长度处截断，因此

$$
\chi_{\mathrm P}(0;g)
\propto\int_a^\xi du\,u^{-3/5}
\propto\xi^{2/5}
$$

以 $\xi$ 为长度单位后，波矢仅通过无量纲变量 $q\xi$ 进入傅里叶因子。由单参数标度可得

<a id="eq-pottscross"></a>

$$
K_{\mathrm P}(q;r)
\simeq K_{\mathrm P}(0;r)\mathcal K_\pm(q\xi),
\qquad
K_{\mathrm P}(0;r)\propto\xi^{-2/5}
\tag{B4}
$$

其中 $\mathcal K_\pm(0)=1$，正负号分别对应相变的两侧。

由式（B3）和式（B4）可知，在 Ising 链中，刚度修正比均匀刚度更快地趋于零。在 Potts 链中，两者的标度行为相同。将上述结果代入 LDA 的相对密度误差表达式 $\epsilon_{\mathrm{LDA}}=|\Delta K|/K(0;r)$，即得正文式 [(17)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-lda-ising-error) 和 [(18)](04-IIB-Critical-constraints-on-finite-range-functionals.md#eq-lda-potts-error)。


<a id="sec-c"></a>

## C. Variational solution of the NRC functional

在正文式 [(22)](05-IIC-Nonlocal-response-correction.md#eq-nrcising) 和 [(23)](05-IIC-Nonlocal-response-correction.md#eq-nrcpotts) 中，改变一个格点的密度会改变该处的 $u_i=h(\rho_i)$，也会改变参考密度 $r_*$，进而影响非局域修正核。对总能量作变分时，必须同时计入这两种贡献。

两个模型的参考密度均满足 $h(r_*)=L^{-1}\sum_i h(\rho_i)$。当 $h'(r_*)\ne0$ 时，有

$$
\frac{\partial r_*}{\partial\rho_i}
=\frac{h'(\rho_i)}{Lh'(r_*)}
$$

令 $W(q;r_*)=\Delta K(q;r_*)/[h'(r_*)]^2$，并记

$$
P_i=\frac1L\sum_{q\ne0}
W(q;r_*)u_qe^{iqi},
\qquad
B=\frac1{2L}\sum_{q\ne0}
\partial_{r_*}W(q;r_*)|u_q|^2
\tag{C1}
$$

对总能量 $\mathcal E=F_{\mathrm{NRC}}-\sum_i g_i\rho_i$ 求导，并利用 $f'_{\mathrm{hom}}(\rho_i)=g(\rho_i)$，得到欧拉方程

$$
s_i=\frac{\partial\mathcal E}{\partial\rho_i}
=g(\rho_i)-g_i+h'(\rho_i)P_i
+\frac{h'(\rho_i)}{Lh'(r_*)}B=0
\tag{C2}
$$

对于 Ising 链，$h(\rho)=\rho^2$，欧拉方程中最后两项之和为 $2\rho_iP_i+\rho_i B/(Lr_*)$。计算 $B$ 时，须对 $W=\Delta K_{\mathrm I}/(4r_*^2)$ 的分子和分母同时求导。对于 Potts 链，$h(\rho)=\rho$，最后两项之和为 $P_i+B/L$。

式（C1）中的 $B$ 是各非零波矢下傅里叶分量模方的加权和。在均匀参考态附近，这一项从二阶起才对欧拉方程有贡献。若在变分时固定参考密度，就会漏掉这一项对平均密度二阶变化的贡献。

为避免在每次迭代中重新计算均匀链的状态方程和静态响应函数，我们对第 A 节所得的数据作插值。对于每个环长，我们选取 $r(g)$ 严格单调的区间，以各节点处的均匀刚度 $K(0;r)=dg/dr$ 为斜率，对 $g(r)$ 作分段三次 Hermite 插值。对插值后的 $g(r)$ 积分得到 $f_{\mathrm{hom}}(r)$，积分常数由式（A1）确定。

对于每个波矢，我们对 $\Delta K(q;r)$ 作三次样条插值，再对同一样条求导，得到刚度修正对参考密度的导数。

我们以 LDA 密度 $\rho_i^{(0)}=r(g_i)$ 为初值，用 L-BFGS-B 方法在允许的密度范围内最小化总能量。每次更新试探密度后，先重新计算 $r_*$、$u_q$ 和 $W$，再由式（C1）和式（C2）求能量梯度。

在能量极小值附近，我们进一步联立求解各格点的欧拉方程，得到自洽密度，并用最大绝对残差 $\max_i|s_i|$ 检验收敛性。


<a id="sec-d"></a>

## D. Second-order density response

在外场 $g_i=g+\lambda v_i$ 下，将密度展开为 $\rho_i=r+\lambda a_i+\lambda^2 b_i+O(\lambda^3)$。正文[第 III.D 节](10-IIID-Critical-suppression-and-finite-size-scaling.md#sec-discovery)比较了自旋链和 NRC 泛函分别给出的二阶系数 $b_i$ 和 $b_i^{\mathrm{NRC}}$。下面依次说明两者的计算方法。

对于可作精确对角化的有限环，我们用微扰展开直接求出二阶系数 $b_i$。令 $B_i=O_i-rI$，$V=\sum_i v_iB_i$。扣除常数项后，微扰为 $-\lambda V$，且 $\langle0|V|0\rangle=0$。

利用第 A 节定义的算符 $G$，依次求出波函数的一阶和二阶修正。其中与基态正交的部分分别为

$$
|u\rangle=GV|0\rangle,\qquad
|w\rangle=GV|u\rangle
\tag{D1}
$$

用归一化后的基态计算密度期望值，得到

$$
\begin{aligned}
a_i&=2\operatorname{Re}\langle0|B_i|u\rangle,\\
b_i&=\langle u|B_i|u\rangle
+2\operatorname{Re}\langle0|B_i|w\rangle
\end{aligned}
\tag{D2}
$$

在 $\langle u|B_i|u\rangle$ 中，$-r\langle u|u\rangle$ 一项来自基态的归一化。计算式（D1）只需求解两次形如式（A6）的投影方程，右端依次取 $QV|0\rangle$ 和 $QV|u\rangle$。

对于较长的 Ising 环，我们利用矩阵极分解直接计算 $b_i$，无需显式构造多体基态和激发态。

矩阵 $M_0$ 的对角元为 $g$，上副对角元为 $-1$，边界元满足 $(M_0)_{L1}=1$，其余矩阵元均为零。记 $D_v=\operatorname{diag}(v_i)$，$M=M_0+\lambda D_v$，并令

$$
P=(M^{\mathsf T}M)^{1/2},
\qquad J=MP^{-1}
$$

在偶宇称扇区内，$E_0=-\operatorname{Tr}P$。对格点场强求导，得到 $\rho_i=J_{ii}$。

用下标 $0,1,2$ 表示 $P$ 和 $J$ 按 $\lambda$ 展开的各阶系数。分别比较 $P^2=M^{\mathsf T}M$ 和 $JP=M$ 两边的同阶项，得到

$$
\begin{aligned}
P_0P_1+P_1P_0
&=M_0^{\mathsf T}D_v+D_vM_0,\\
P_0P_2+P_2P_0
&=D_v^2-P_1^2,\\
J_1&=(D_v-J_0P_1)P_0^{-1},\\
J_2&=-(J_1P_1+J_0P_2)P_0^{-1}
\end{aligned}
\tag{D3}
$$

在 $P_0$ 的本征基中，将前两个方程右端的各矩阵元除以相应的本征值之和 $D_k+D_{k'}$，即可依次求出 $P_1$ 和 $P_2$。再由后两个方程求出 $J_1$ 和 $J_2$。回到格点基，得到 $a_i=(J_1)_{ii}$ 和 $b_i=(J_2)_{ii}$。

对于 $L=24$ 至 $128$ 的 Potts 环，我们在周期边界条件下用 DMRG 计算基态密度 $\rho_i(\lambda)$，键维数取 96–192 [@white1992]。

为提取二阶系数 $b_i$，我们取差分步长 $\delta=0.5L^{-6/5}$，分别计算正、负调制振幅下的基态密度。用两种步长计算中心差分，再作外推，得到

$$
\begin{aligned}
b_i(\delta)
&=\frac{\rho_i(\delta)+\rho_i(-\delta)-2\rho_i(0)}
{2\delta^2},\\
b_i^{\mathrm{ext}}
&=\frac{4b_i(\delta)-b_i(2\delta)}{3}
\end{aligned}
\tag{D4}
$$

中心差分消去了密度展开中的奇数阶项，进一步外推消去了 $O(\delta^2)$ 的截断误差。所得二阶系数 $b_i^{\mathrm{ext}}$ 的精度仍受有限键维数和基态密度数值精度的限制。

为求出 NRC 泛函给出的二阶系数 $b_i^{\mathrm{NRC}}$，我们将第 C 节的欧拉方程按调制振幅展开。对于正文采用的零均值调制，一阶系数 $a_i$ 的傅里叶分量满足 $a_q=\chi(q;g)v_q$。由于一阶密度变化的空间平均值为零，参考密度 $r_*$ 从二阶起才发生变化。

式（C2）中含 $B$ 的项对各格点的二阶贡献相同，因而只影响均匀分量。由正文式 [(31)](06-IID-Second-order-response-and-residual-error.md#eq-slope) 可知，平均密度展开中的二阶系数满足

$$
\bar b^{\mathrm{NRC}}=\frac12\frac{d\chi_v}{dg}
$$

对于非零波矢，$u_q$ 的展开从一阶开始，因此参考密度的变化到三阶才会影响 $P_i$。求 $b_i^{\mathrm{NRC}}$ 的非均匀分量时，只需在 $r_*=r$ 下将式（C2）中的 $g(\rho_i)$ 和 $h'(\rho_i)P_i$ 展开到二阶。

记 $(\mathcal Da)_q=\Delta K(q;r)a_q$，用 $[a^2]_q$ 表示 $a_i^2$ 的傅里叶分量。当 $q\ne0$ 时，分别代入两个模型的密度映射，得到

$$
\begin{aligned}
b_q^{\mathrm{NRC,I}}
={}&-\frac{\chi_{\mathrm I}(q;g)}2
\left\{
\left[\partial_r K_{\mathrm I}(0;r)
+\frac{\Delta K_{\mathrm I}(q;r)}r\right]
[a^2]_q
+\frac2r[a(\mathcal D_{\mathrm I}a)]_q
\right\},\\
b_q^{\mathrm{NRC,P}}
={}&-\frac{\chi_{\mathrm P}(q;g)}2
\,\partial_r K_{\mathrm P}(0;r)[a^2]_q
\end{aligned}
\tag{D5}
$$

对于 Potts 链，$h(\rho)=\rho$，因此 $b_i^{\mathrm{NRC}}$ 的非均匀分量完全来自均匀状态方程 $g(r)$ 的非线性。对于 Ising 链，$h(\rho)=\rho^2$，采用平方密度还会引入两项与刚度修正有关的贡献。

对式（D5）作傅里叶逆变换，即可逐格点比较 $b_{i,\perp}^{\mathrm{NRC}}$ 和 $b_{i,\perp}$。再由正文式 [(40)](10-IIID-Critical-suppression-and-finite-size-scaling.md#eq-c2) 计算误差系数 $C_2$。
