# 三态量子 Potts 链的数值实验

四组实验共用 [THEORY.md 第 5 章](../THEORY.md) 的周期铁磁链、横场密度 $O_i=(X_i+X_i^\dagger)/2$ 和临界横场 $g_c=1$。

| 实验 | 研究问题 | 独立核对 |
|---|---|---|
| [Experiment 0](<Experiment 0/README.md>) | 基态、横场密度、相变和临界谱 | 小链全矩阵、精确能量和文献临界指数 |
| [Experiment 1](<Experiment 1/README.md>) | 匹配完整均匀 Hessian 后，弱场密度误差是否降阶？ | 用非均匀场重新对角化，检查幅度减半时的绝对误差 |
| [Experiment 2](<Experiment 2/README.md>) | NRC 在哪些外场中给出更准确的密度？这种优势有多少来自临界长程响应？ | 同场非均匀 ED、核截断与完整二次模型、三个低动量的固定范围误差下界 |
| [Experiment 3](<Experiment 3/README.md>) | 能否由零模与第一动量模的泛函曲率反推热临界指数？ | 改变拟合尺寸窗口，并用留出的 $L=17,18$ 检验预测 |

实验 2 的 400 个非均匀外场中，NRC 在 374 个场上给出最小密度误差。在 $L=18$，全动量稳定的两格距核经最优重拟合后，三个低动量的最坏响应误差在临界场仍为 22.51%。[密度预测与临界长程响应](<Experiment 2/README.md>)

实验 3 将零模与第一动量模的逆曲率差直接拟合为 $D_1(L)=A L^p$。在 $L=8$ 至 18 的主窗口，斜率 $p=\alpha/\nu=0.3928$，比标准值 $2/5$ 低约 1.80%。[幂律拟合与尺寸检验](<Experiment 3/README.md>)

## 共享计算约定

各实验均采用与外场相容的电荷扇区。实验 1、2 在 $Q=0$ 扇区保留非均匀场所需的全部动量。实验 2 进一步利用电荷共轭对称性，用 $L=8,10,12,14$ 的非均匀基态检验密度，再以平移分块把均匀核的比较延伸至 $L=16,18$。实验 3 在临界场分别求解零模与第一动量模。实验 0 提供独立的能量、密度和热响应基准。

**均匀输入。** 对每个 $(L,g)$ 求 $E_0,|0\rangle$ 与 $r=\langle O_i\rangle$。在基态正交补上解 $(H-E_0)|u\rangle=(O_0-r)|0\rangle$，再计算 $\chi_{j0}=2\operatorname{Re}\langle0|O_j|u\rangle$。对这一列作 Fourier 变换得到 $K(q)=1/\chi(q)$。各链长分别建表。实验 1 在步长 0.04 的公共表上加密。实验 2 独立计算同一场区间 $0.44\le g\le1.56$ 的两层网格，细网格的基础步长为 0.0025。[公共均匀数据](uniform/) · [实验 2 的 ED 观测](<Experiment 2/ed/>) · [公共 ED 求解器](response_ed.py)

**变分预测。** 均匀内部能量为 $f(r)=E_0/L+gr$。用均匀节点上的精确斜率 $dg/dr=K(0)$ 插值 $f'(r)=g(r)$，再积分并固定能量常数。LDA 取 $\sum_i f(\rho_i)$。Potts NRC 按理论式（5.21）采用直接密度、算术平均背景 $\bar\rho$ 和 $\Delta K(q;\bar\rho)=K(q;\bar\rho)-K(0;\bar\rho)$。对核样条求导，保留 $\partial_{\bar\rho}\Delta K$ 的梯度项。固定范围泛函见实验 2。所有模型从 LDA 初值出发，在建表区间内最小化同一外场下的总能量，再精修 Euler 方程，接受的内点驻点满足梯度最大绝对值小于 $3\times10^{-12}$。结果针对均匀稳定分支附近的解。[泛函实现](density_functional.py)

**如何读误差。** `absolute` 为 $\mathrm{RMS}(\rho_{\rm pred}-\rho_{\rm ED})$，`relative` 将它除以实际诱导密度 $\mathrm{RMS}(\rho_{\rm ED}-r_0)$。例如 `relative=0.02` 对应诱导密度的 2%。标度实验拟合绝对误差。

**与 Experiment 0 交叉核对。** 在 $g=1$ 及共有的 $L=8,10,12$ 上，全动量求解器与实验 0 的平移分块结果比较，每格点能量和横场密度的最大差异分别为 $1.6\times10^{-15}$ 和 $1.4\times10^{-14}$。由响应方程求出的 $\chi(0)$ 与实验 0 的独立场差分结果相差至多 $3.1\times10^{-11}$。

## 复现

在仓库根目录运行以下命令。实验 2 默认读取随附 ED 观测，重做变分求解、误差比较、独立核查和制图。实验 2 的原始 ED 与实验 3 的全量 ED 均支持 CUDA 和 CPU。实验 2 的重算入口见该实验报告。实验 3 也可在命令后加 `--fit-only`，直接用随附曲率表重做拟合。

~~~powershell
python -m pip install -r "Potts/Experiment 0/requirements.txt"
python "Potts/Experiment 1/run.py"
python "Potts/Experiment 2/run.py"
python -m pip install -r "Potts/Experiment 3/requirements.txt"
python "Potts/Experiment 3/run.py"
~~~
