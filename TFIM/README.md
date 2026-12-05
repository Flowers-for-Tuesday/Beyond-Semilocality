# 横场 Ising 链上的四个密度泛函实验

这套实验研究空间非均匀横场如何改变局部横向磁化，以及完整均匀响应核在接近量子临界点时能恢复多少预测精度。模型、变量及式号沿用 [THEORY.md](../THEORY.md)。

| 实验 | 主要问题 | 可核查的输出 |
|---|---|---|
| [Experiment 1](<Experiment 1/README.md>) | 同一外场下，三种泛函分别预测得多准？ | 逐格点密度、诱导密度误差及能量误差 |
| [Experiment 2](<Experiment 2/README.md>) | NRC 的绝对密度误差是否从一阶变为二阶？ | 减半斜率、拟合区间、独立差分及网格加密检查 |
| [Experiment 3](<Experiment 3/README.md>) | 哪一部分改善对临界区尤其重要？ | 短程截断、低动量重拟合、完整二次模型与 NRC 的配对对照 |
| [Experiment 4](<Experiment 4/README.md>) | 指定精度后，允许多强的场、能接近临界点多远？ | 波形分辨的幅度边界、固定幅度的临界距离扫描 |

## 共用数值约定

取零温、周期自旋链、$J=1$、$g_i>0$，研究 $\rho_i=\langle\sigma_i^x\rangle$。有限链基态位于偶宇称扇区。每个链长 $N$ 独立建表，均匀能量、磁化率和非均匀基准使用相同的反周期费米子边界。式（2.5）、（2.6）、（2.17）的积分均换成 $k=2\pi(j+1/2)/N$ 的离散平均，密度调制动量则为 $q=2\pi n/N$。有限链的 $g_0=1$ 表示热力学临界场位置，链长提供红外截断。

**精确基准。** 对每个非均匀场构造实矩阵 $T$，对角元为 $g_i$，上邻对角元为 $-1$，跨边界元 $T_{N,1}=+1$。若 $T=U\Sigma V^\mathsf{T}$，则 $E_0=-\mathrm{Tr}\,\Sigma$，$\rho_i=(UV^\mathsf{T})_{ii}$。这些非均匀 Jordan–Wigner（JW）结果仅用于评价。所有近似的输入来自均匀链。

**三个泛函。** LDA 逐点取 $\rho_{\rm hom}(g_i)$。GGA 在 LDA 能量上加入 $0.35\sum_i(\rho_i^2-\rho_{i+1}^2)^2$。NRC 对平方密度的 Fourier 分量加入式（4.10）的核差 $\Delta K=1/\chi(q)-1/\chi(0)$，每次能量求值都按当前密度的均方根更新参考背景，梯度保留式（4.18e）的核导数项。核差的零动量分量恒为零。

**数值精度。** 在 $0.02\le g\le2.4$ 的均匀参考场区间以 0.002 为步长建表，并插入试验背景。用带精确斜率 $1/\chi(0)$ 的三次 Hermite 插值反演 $g(\rho)$，积分并用精确均匀能量固定常数。用三次样条表示 $\Delta K(q;r)$ 及其导数。由 LDA 密度出发，以带密度盒约束的 L-BFGS-B 求解，再以均匀 Hessian 预条件迭代精修 Euler 残差，必要时对残差作有界最小二乘精修。接受的非线性解要求内部梯度无穷范数小于 $3\times10^{-13}$。实验 2 检查插值、梯度和 Hessian，实验 4 在代表性场上检查多初值与局部曲率。有限幅度结果描述求得的驻点，未作全局极小值证明。

**误差读法。** 记 $d=\mathrm{RMS}(\rho_{\rm app}-\rho_{\rm JW})$，$s=\mathrm{RMS}(\rho_{\rm JW}-\rho_{\rm hom}(g_0))$。CSV 中的 `abs_rms` 是 $d$，`relative` 是 $d/s$，例如 `0.01` 表示诱导密度的 1%。`energy_error_per_site` 为带符号的 $(E_{\rm app}-E_{\rm JW})/N$。`residual` 为内部驻点梯度无穷范数，`iterations` 合计优化迭代与精修步数（后备最小二乘按函数求值次数计）。误差阶数检验使用绝对误差 $d$。

## 复现

四种测试波形定义在 $x=i/N,\ t=2\pi x$ 上。余弦场取 $\cos t$，混合场取 $\cos(t+0.3)+0.65\cos(3t-0.4)+0.4\sin(5t)$，局域峰取 $\exp[-2\sin^2(\pi(x-0.35))/(2\pi\times0.065)^2]$，阶跃场在前、后半链分别取 $+1,-1$。各离散波形先减去样本均值，再除以最大绝对值，最后施加 $g_i=g_0+\lambda v_i$。

在仓库根目录运行以下命令。四个脚本可单独执行，使用同一份 [numerics.py](numerics.py)，结果写回各自的实验目录。运行时限制 BLAS 为单线程。

~~~powershell
python -m pip install -r TFIM/requirements.txt
python "TFIM/Experiment 1/run.py"
python "TFIM/Experiment 2/run.py"
python "TFIM/Experiment 3/run.py"
python "TFIM/Experiment 4/run.py"
~~~
