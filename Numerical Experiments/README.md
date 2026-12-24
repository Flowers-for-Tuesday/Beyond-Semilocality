# NRC 数值实验

每项实验先给出 TFIM，再给出三态 Potts。图表均按相同顺序排列。

| 科学问题 | TFIM | Potts |
|---|---|---|
| [一 · 一阶误差是否消失](<Experiment 1/README.md>) | 12 组均为二阶 | 12 组均为二阶 |
| [二 · 空间非局域性是否关键](<Experiment 2/README.md>) | 最大尺寸临界场四格距截断误差 37.24%，完整核 0.0149% | 31.30% 降至 0.00794% |
| [三 · 不同外场下是否改善](<Experiment 3/README.md>) | 220/225 场最优 | 195/225 场最优 |
| [四 · 临界抑制与峰位标度](<Experiment 4/README.md>) | 响应左右峰指数 1.007、0.991 | 大环左右峰指数 1.306、1.088，峰距指数 1.209 |

## 共同约定

周期链取 $J=1,\ g_c=1$。令 $g_i=g+\lambda v_i$，离散波形去均值并归一化到 $\max_i|v_i|=1$。混合场统一取 $v\propto\cos(t+0.25)+0.62\sin(3t-0.4)$，$t=2\pi i/L$。每个尺寸只用同尺寸均匀链构造泛函，非均匀精确密度仅用于评价。具体泛函见[理论第 4、5 章](<../Theoretical Models/THEORY.md>)。

- **TFIM** 取 $\rho_i=\langle\sigma_i^x\rangle$，偶宇称 Jordan–Wigner（JW）解作基准。NRC 用平方密度和均方根背景。短程对照 GGA 的系数为 0.35。
- **Potts** 取 $\rho_i=\langle(X_i+X_i^\dagger)/2\rangle$，有限场基准为零电荷、共轭偶扇区精确对角化（ED）。NRC 用直接密度和算术平均背景。R1、R2 分别用一、两格距的键项，在均匀链正动量偶数模上重拟合刚度，保持 $K(0)$。

前三个实验共用 TFIM 的 $L=64,128,256$ 和 Potts 的 $L=12,14,16$。绝对误差 $d=\mathrm{RMS}(\rho_{\rm pred}-\rho_{\rm exact})$，相对误差 $\epsilon=d/\mathrm{RMS}(\rho_{\rm exact}-r_0)$，$r_0$ 为同尺寸在 $g$ 的均匀密度。CSV 以小数存储相对误差，图表使用百分数。有限场求解保留核对背景的导数，结果针对求得的驻点。实验四单独取弱场极限并扩展尺寸。

## 复现

计算与制图在 cqa1 的 Linux 环境完成，使用 Python 3.12、NumPy、SciPy、Matplotlib、threadpoolctl 和双精度。ED 使用 PyTorch 与 RTX 6000D。由本目录执行以下命令可从随附数据重建统计表与图片。

~~~bash
python summarize.py
python "Experiment 4/analyze.py"
~~~

重算时先执行下列命令，再执行上面的汇总命令。建议将 BLAS 线程数设为 1。

~~~bash
python finite.py
python "Experiment 4/response.py"
python "Experiment 4/control.py"
~~~

[finite.py](finite.py) 复用 [TFIM 求解器](../TFIM/numerics.py)、[Potts 泛函](../Potts/density_functional.py)及[均匀 ED 表和求解器](<../Potts/Experiment 2/>)，重新计算全部非均匀基准。实验四的原始扫描与补算见[数据说明](<Experiment 4/README.md>)。原模型目录保留为计算依赖和历史记录。
