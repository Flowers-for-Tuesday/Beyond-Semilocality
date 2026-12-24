# 实验四 · 临界误差抑制与双峰标度

**系统自身的二阶响应就能出现跨临界场双峰。** TFIM 的精确解直接显示中心抑制。Potts 小环精确解出现两峰，但中心仍高于较低峰，中心抑制的证据来自大环 DMRG。两模型的误差峰与系统响应峰均有偏移，泛函的高阶项仍会影响误差形状。

![上排为响应与误差，下排为乘以理论幂次后的左右距离和峰距](critical.png)

## 1　脱离泛函后，临界抑制是否仍存在？

固定第 1、3 模的[混合场](../README.md)，逐尺寸先取弱场极限。直接从 Hamiltonian 计算

$$
b_i=\left.\tfrac12\partial_\lambda^2\rho_i\right|_0,\qquad
R_2=\mathrm{RMS}(b),\qquad R_{2,\perp}=\mathrm{RMS}(b-\bar b).
$$

[独立扫描](response.py) 不读取任何泛函预测。总响应包含均匀分量，而完整 Hessian 匹配已固定 NRC 的二阶均匀分量，因此同时看去均值响应。再[单独计算](control.py)绝对密度误差系数 $C_2=\lim_{\lambda\to0}d/\lambda^2$。图中上排各曲线除以自身的临界值，寻峰使用原值。以两侧较低的实测内峰除以临界值，只有比值超过 1 才称为中心抑制。

- **TFIM** 在 $L=256$，$R_2$ 两峰位于 0.98821、1.01077，较低峰为中心的 4.26 倍。去均值后仍为 2.14 倍。$C_2$ 的两峰位于 0.99120、1.00816，较低峰为中心的 9.04 倍。
- **Potts** 精确对角化在 $L=10$ 至 19 的六个尺寸均找到两峰，$R_2$ 的比值从 0.366 增至 0.823。大环 DMRG 在 $L=24,64,128$ 分别为 1.12、3.77、8.38。$L=64$ 时去均值后仍为 2.04 倍，$C_2$ 为 4.27 倍。此时 $R_2$ 和 $C_2$ 的最低采样点分别在 0.9975 和 1.002，不能把中心抑制等同于谷底恰在 $g_c$。

## 2　单侧峰位是否满足 $|g_\pm-g_c|\sim L^{-1/\nu}$？

若 $\xi\sim |g-1|^{-\nu}$ 且峰位满足 $\xi\sim L$，则两侧场距应各自按 $L^{-1/\nu}$ 缩小。分别对 $1-g_-$、$g_+-1$ 和峰距 $W=g_+-g_-$ 等权拟合 $\log y=\log A-p\log L$。指数自由，左右独立。图中下排将场距乘以 $L^{1/\nu}$，符合预期幂律时应呈水平线。

| 模型与计算 | 观测量 | 尺寸 | 预期 | 左峰 $p_-$ | 右峰 $p_+$ | 峰距 $p_W$ |
|---|---|---|---:|---:|---:|---:|
| TFIM 精确 JW | $R_2$ | 256–32768 | 1 | 1.007 | 0.991 | 0.999 |
| TFIM | NRC $C_2$ | 256–32768 | 1 | 1.036 | 1.022 | 1.029 |
| Potts 精确 ED | $R_2$ | 10–19 | 1.2 | 1.531 | 0.356 | 1.226 |
| Potts DMRG | $R_2$ | 32–128 | 1.2 | 1.306 | 1.088 | 1.209 |
| Potts DMRG | NRC $C_2$ | 32–128 | 1.2 | 1.254 | 1.249 | 1.251 |

**TFIM 的精确响应支持单侧标度。Potts 大环支持峰距标度，尚不能确认两个单侧指数都等于 1.2。** 两侧相反的尺寸漂移在相加后部分抵消。NRC 误差本身也有可见偏差。这里固定 Fourier 模序，探针波长随 $L$ 增长，未直接测量 $\xi$，不能仅凭指数锁定唯一机制。

## 计算与数据

- **TFIM** 由有限环 [JW 极分解](<../../TFIM/Experiment 5/response_scan/jw_response.py>)直接取二阶系数。13 个尺寸各用同一组 303 个物理场点，$10^{-6}\le |g-1|\le0.12$ 并含中心。在左右转向点的相邻区间直接重算优化，正负动量显式共轭配对。
- **Potts ED** 用[平移动量分块的投影逆](<../../Potts/Experiment 3/response_scan/ed_scan.py>)。令 $B_i=O_i-r_0$、$V=\sum_i v_iB_i$、$G=(H-E_0)^{-1}_{\perp}$、$u=GV|0\rangle$，则 $b_i=\langle u|B_i|u\rangle+2\operatorname{Re}\langle0|B_iGV|u\rangle$。重算 $L=10,12,14,16$ 全部场，$L=18,19$ 复用原扫描并补算中心和峰区。基态与投影方程残差分别低于 $2\times10^{-13}$ 和 $3\times10^{-13}$。
- **Potts DMRG** 为有限键维近似。重新处理[原始周期环密度](<../../Potts/Experiment 3/response_scan/raw/>)的加密网格，9 个尺寸各增加 4 个峰区中点。用 $\delta=0.5/L^{6/5}$ 和 $2\delta$ 的正负场二阶差分外推，保留允许的 $0,\pm2,\pm4,\pm6$ 模。总键维 96–192。NRC 对照接续[原数据](<../../Potts/Experiment 3/response_scan/reference.csv>)，以 $\delta=0.25/L^{6/5}$ 补算 $L=96,128$ 及 $L=64$ 中心区。两条大环曲线沿用共同的 32–128 拟合窗口，24 单列。Potts 均用实测内峰及相邻两点二次插值，端点不计峰。指数是有限尺寸有效值，末位不代表物理精度。

[独立响应](response.csv) · [NRC 对照](nrc.csv) · [峰位和相邻场点](peaks.csv) · [拟合](fits.csv) · [汇总与复现](../README.md)

已附 [ED](ed_extra.csv)、[DMRG](dmrg_extra.csv) 和 [NRC](control_extra.csv) 补算表。如需在 Linux 上重新生成这三张表，在本目录执行下列命令。编译命令适用于本次采用的 NumPy ILP64 OpenBLAS 环境。

~~~bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
scan="../../Potts/Experiment 3/response_scan"
lib=$(python -c 'import numpy,pathlib; print(pathlib.Path(numpy.__file__).resolve().parents[1]/"numpy.libs")')
g++ -O3 -march=native -std=c++17 "$scan/../dmrg/ring.cpp" "$scan/blas64.cpp" "$lib"/libscipy_openblas64*.so -Wl,-rpath,"$lib" -o "$scan/ring"
python refine_potts.py ed
python refine_potts.py dmrg
python extend_nrc.py
~~~
