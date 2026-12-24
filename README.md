# PolarBB84 综合采集与分析工具

> **designed by laowang**

面向偏振调制诱骗态 BB84 量子光源的一体化**在线示波调试、TDC 数据采集与离线性能分析**平台。当前版本已全面重构为高性能 Python（PyQt5 + NumPy/SciPy + Matplotlib）工程，统一由 `run_pbb84.py`（或 Windows 便携版 `PBB84.exe`）启动，未连接 TDC 硬件时亦可完整运行全部离线分析功能。

---

## 目录

- [1. 快速开始](#1-快速开始)
- [2. 核心算法与物理计算说明](#2-核心算法与物理计算说明)
  - [2.1 偏振夹角与 0°–360° 合成方向角计算](#21-偏振夹角与-0360-合成方向角计算)
  - [2.2 二维邦加球（Stokes $S_1\text{–}S_2$ 赤道面投影）](#22-二维邦加球stokes-s_1texts_2-赤道面投影)
  - [2.3 偏振相关损耗（PDL）计算](#23-偏振相关损耗pdl计算)
  - [2.4 SDV 模式效应（Pattern Effect）处理流程与指标](#24-sdv-模式效应pattern-effect处理流程与指标)
- [3. 功能面板总览](#3-功能面板总览)
- [4. 文件命名规范与通用参数](#4-文件命名规范与通用参数)

---

## 1. 快速开始

### 方式一：Windows EXE 便携版（推荐）

1. 从本仓库 [Releases](https://github.com/Increcrazer/polarBB84-tool/releases) 下载 `PBB84-Windows-x64.zip` 并完整解压至可写目录，双击 `PBB84.exe` 启动。
2. 在窗口顶部选择**工作/数据目录**。
3. 在线采集需安装 Swabian 官方 Time Tagger Software 及驱动（自动检测官方安装路径或 `TIMETAGGER_INSTALL_PATH`）；未安装 SDK 时自动进入离线模式，支持全部离线分析与模拟示波器。

### 方式二：Python 源码运行

```bash
pip install -r requirements.txt
python run_pbb84.py
```

---

## 2. 核心算法与物理计算说明

### 2.1 偏振夹角与 0°–360° 合成方向角计算

在 `PNRL数据处理` 与 `PNRL投影` 面板中，四路 TDC 通道固定对应 BB84 两组共轭偏振测量基：

| 通道 | 测量基 | 对应偏振态 |
| :---: | :---: | :---: |
| CH1 / CH2 | Z 基（线偏振基） | $P$（CH1 主峰） / $N$（CH2 主峰） |
| CH3 / CH4 | X 基（对角/圆偏振基） | $R$（CH3 主峰） / $L$（CH4 主峰） |

#### 步骤 1：效率校准与基内自动延时对齐
1. **探测效率校准**：首先对四路原始直方图计数按通道探测效率 $\eta_k$ 归一化：
   $$C_k(t) = \frac{C_k^{\text{raw}}(t)}{\eta_k}, \qquad k \in \{1,2,3,4\}$$
2. **多周期鲁棒自动延时对齐**（`estimate_basis_delay_ps`）：
   - **相位梳粗对齐**：将同基两路波形按单周期 $T = 1/f$ 折叠并做循环互相关 + 抛物线亚采样插值，求得周期内高精度相位差 $\Delta\phi$；
   - **整数周期消歧**：在多周期偏移范围内搜索整数周期数 $m$，最小化主峰脉冲在正交端口上的跨通道泄漏率，即使 CH1/CH2 或 CH3/CH4 之间存在数十个周期的延时差也能准确对齐；
   - **亚 bin 线性插值**：利用估计或手动输入的 $\Delta t_{12}, \Delta t_{34}$，通过线性插值对齐次通道得到 $C_2'(t) = C_2(t + \Delta t_{12})$ 与 $C_4'(t) = C_4(t + \Delta t_{34})$。
3. **门宽积分**：在合成波形 $C_1 + C_2'$ 与 $C_3 + C_4'$ 上寻峰，对每个完整落入重叠区间的脉冲在门宽 $W$ 内积分，得到四路门宽光子数 $I_1, I_2, I_3, I_4$。

#### 步骤 2：跨基时间配对
在 Z 基与 X 基之间，通过最大化两基归一化偏振度 $|I_1 - I_2|/(I_1 + I_2)$ 与 $|I_3 - I_4|/(I_3 + I_4)$ 的负相关性（Z 基纯态在 X 基上应表现为 50:50 均分），自动估计跨基时间偏移 $\Delta t_{34\text{-}12}$，并以双向最近邻匹配（时间容差 $\le \min(\max(5\Delta t,\; 0.42T),\; T/2)$）建立脉冲级一一配对。

#### 步骤 3：双通道偏振夹角与 0°–360° 展开
单基两路门宽计数直接给出到本基极点的夹角（范围 $0^\circ \sim 180^\circ$）：

$$\theta_{12} = 2\arctan\!\sqrt{\frac{I_2}{I_1}}, \qquad \theta_{34} = 2\arctan\!\sqrt{\frac{I_4}{I_3}}$$

单靠单基无法区分互补基的两个正交态（例如在 CH12 上，$R$ 与 $L$ 态均满足 $I_1 \approx I_2 \Rightarrow \theta_{12} \approx 90^\circ$）。当勾选「展开 90°/270°」时，利用配对后的互补基计数大小决定角度符号，将半圆展开至完整的 $0^\circ \sim 360^\circ$：

- **CH12（Z 基视角）**：若 $I_4 > I_3$，则令 $\theta_{12} \leftarrow (-\theta_{12}) \bmod 360^\circ$，四态位于 $P: 0^\circ,\; R: 90^\circ,\; N: 180^\circ,\; L: 270^\circ$；
- **CH34（X 基视角）**：若 $I_1 > I_2$，则令 $\theta_{34} \leftarrow (-\theta_{34}) \bmod 360^\circ$，四态位于 $R: 0^\circ,\; N: 90^\circ,\; L: 180^\circ,\; P: 270^\circ$。

#### 步骤 4：合成方向角与态间夹角统计
在极点（$0^\circ / 180^\circ$）附近，由于有限消光比与暗计数，$\sqrt{I_{\min}/I_{\max}} \ge 0$ 存在单侧非负截断；而在互补基的赤道区（$90^\circ / 270^\circ$）附近，强度比对角度变化最敏感且无截断。因此，程序将**各态在其互补基上测得的角度**统一变换到 CH12 坐标系中构成「合成角度」：

- $R, L$ 态：直接取 CH12 的 $\theta_{12}$；
- $P, N$ 态：取 CH34 的 $\theta_{34}$ 并旋转 $+90^\circ$，即 $\theta_{\text{comb}} = (\theta_{34} + 90^\circ) \bmod 360^\circ$。

对每个已识别偏振态（排除 `?` 态）的样本角集合 $\{\theta_j\}_{j=1}^{N}$，采用**圆周统计（Circular Statistics）**计算平均方向角 $\bar{\theta}$ 与圆周标准差 $\sigma_\theta$：

$$R e^{i\bar{\theta}} = \frac{1}{N}\sum_{j=1}^{N} e^{i\theta_j}, \qquad \bar{\theta} = \arg\!\left(\frac{1}{N}\sum_{j=1}^{N} e^{i\theta_j}\right) \bmod 360^\circ, \qquad \sigma_\theta = \sqrt{-2\ln R}$$

任意两态 $a, b \in \{P, R, N, L\}$（如 $P\text{–}R,\; R\text{–}N,\; N\text{–}L,\; L\text{–}P,\; P\text{–}N,\; R\text{–}L$）之间的夹角取圆周较小角（$0^\circ \sim 180^\circ$）：

$$\Delta\theta_{ab} = \left|\big(\bar{\theta}_a - \bar{\theta}_b + 180^\circ\big) \bmod 360^\circ - 180^\circ\right|$$

---

### 2.2 二维邦加球（Stokes $S_1\text{–}S_2$ 赤道面投影）

在 `PNRL投影` 面板的第四幅子图「Stokes 真实偏振投影」中，程序直接利用四通道时间配对且完成效率校准的门宽光子数 $(I_1, I_2, I_3, I_4)$ 计算每个脉冲的归一化 Stokes 参量：

$$S_1 = \frac{I_1 - I_2}{I_1 + I_2} \in [-1, 1], \qquad S_2 = \frac{I_3 - I_4}{I_3 + I_4} \in [-1, 1]$$

以 $S_1$（$N \to P$ 轴）为横坐标、$S_2$（$L \to R$ 轴）为纵坐标绘制在单位圆 $S_1^2 + S_2^2 \le 1$ 内的散点图，即为**三维邦加球（Poincaré Sphere）在 $S_1\text{–}S_2$ 赤道面上的正交投影（二维邦加球）**：

- **理想四态位置**：$P = (+1, 0)$，$N = (-1, 0)$，$R = (0, +1)$，$L = (0, -1)$；
- **径向距离 $r = \sqrt{S_1^2 + S_2^2}$**：直观反映赤道面偏振分量大小。若光源存在未补偿的第三维分量 $|S_3| = \sqrt{1 - S_1^2 - S_2^2}$（例如椭圆偏振成分）或系统消光比劣化，散点会从单位圆边界向圆心内缩；
- **方位角 $\phi = \operatorname{atan2}(S_2, S_1)$**：反映四态在赤道面上的实际夹角与正交度；
- **簇团离散度**：反映脉冲间的偏振稳定性与调制抖动；
- **独立着色**：散点颜色由四通道阈值分类结果（`P / N / R / L / ?`）决定，与 $(S_1, S_2)$ 的坐标符号解耦，便于排查误判脉冲。

---

### 2.3 偏振相关损耗（PDL）计算

在 `PNRL数据处理` 面板中，PDL 用于衡量四个偏振态之间的输出光强不均衡程度。对已完成探测效率归一化（$C_k = C_k^{\text{raw}} / \eta_k$）的四通道波形，在当前分析门宽 $W$ 内分别计算每种偏振态在**对应测量基两端口上的平均门宽光子数之和**：

$$P_{\text{sum}} = \overline{I}_{P,1} + \overline{I}_{P,2}, \qquad N_{\text{sum}} = \overline{I}_{N,1} + \overline{I}_{N,2}$$
$$R_{\text{sum}} = \overline{I}_{R,3} + \overline{I}_{R,4}, \qquad L_{\text{sum}} = \overline{I}_{L,3} + \overline{I}_{L,4}$$

取四态平均总光子数的最大值与最小值，按光学损耗定义给出门宽内 PDL（单位：dB）：

$$\text{PDL}\;(\text{dB}) = 10\log_{10}\!\left(\frac{\max(P_{\text{sum}}, N_{\text{sum}}, R_{\text{sum}}, L_{\text{sum}})}{\min(P_{\text{sum}}, N_{\text{sum}}, R_{\text{sum}}, L_{\text{sum}})}\right)$$

> **提示**：PDL 对各通道探测效率高度敏感，测试前应准确输入 `ch1效率 ~ ch4效率`，避免将探测端效率不平衡误计为光源本征 PDL。

---

### 2.4 SDV 模式效应（Pattern Effect）处理流程与指标

`SDV模式效应` 面板位于 `SDV数据处理` 之后，支持**自动同步 `SDV数据处理` 页已载入数据**，也支持**独立选择单个或多个 `SDV-*.csv` 文件合并统计**，并可自由指定分析阶数 $k \in \{0, 1, 2, 3, 4, 5\}$（分别对应 $2,\; 6,\; 18,\; 54,\; 162,\; 486$ 种模式）。

#### 处理流程
1. **寻峰与门宽积分**：根据系统重频 $f$ 与 bin 宽 $\Delta t$ 自动计算周期与寻峰间距，以每个脉冲峰位为中心在 $\pm\lfloor W/2 \rfloor$（共 $2\lfloor W/2 \rfloor + 1$ bins）内积分，得到单脉冲光子数序列 $y_n$。
2. **连续空脉冲（V 态）自动补齐**：当脉冲间出现 $2T \sim 50T$ 的时间空隙（如连续真空态未触发峰值检测）时，按整数周期在空隙中等距插入采样位置并积分，确保时间槽序号连续不漂移。
3. **三态自动聚类（S / D / V）**：对 $\log_{10}(\max(y_n, 1))$ 执行确定性一维 3-means 聚类，按类中心由低到高自动标注为 `V`（真空态）、`D`（诱骗态）、`S`（信号态）。
4. **起始序列对齐（可选）**：若勾选「按起始状态序列对齐」（如 PRBS 起始特征串 `SSSSSVDVSVVDSS`），程序在聚类序列中自动检索对齐起点并截取指定最大脉冲数（默认 `8192`，`0` 表示全部）；若数据不含该序列则自动按全部脉冲统计。
5. **$k$ 阶滑动模式分组**：对长度为 $k+1$ 的连续窗口 $p = x_{n-k}\cdots x_{n-1}x_n$（其中前驱 $x_{n-k},\dots,x_{n-1} \in \{S, D, V\}$，当前目标态 $x_n \in \{S, D\}$）进行高速单趟分组统计。

#### 核心指标（对齐 Trefilov *et al.*, *Optica Quantum* 3(5), 417–431, 2025）
1. **全序列设定均值 $\langle \text{setting} \rangle$**：
   严格按照 Trefilov *et al.* Eq. (1a) / (E1a)，使用**整条序列中全部该设定态脉冲**（包含前 $k$ 个无完整前驱的脉冲）的算术平均值作为基准：
   $$\langle S \rangle = \frac{1}{N_S^{\text{all}}}\sum_{n \in \text{all } S} y_n, \qquad \langle D \rangle = \frac{1}{N_D^{\text{all}}}\sum_{n \in \text{all } D} y_n$$
2. **Trefilov 相对偏差（Relative Difference）与最大绝对相对偏差**：
   对每个模式 $p$（设其样本均值为 $\langle p \rangle$，对应当前态的全序列均值为 $\langle \text{setting} \rangle$）：
   $$\delta_p = \frac{\langle p \rangle - \langle \text{setting} \rangle}{\langle \text{setting} \rangle} \times 100\%$$
   各态汇总指标取最大绝对相对偏差（Trefilov Max Abs Relative Difference）：
   $$\delta_{\max}^{(S)} = \max_{p \text{ 以 } S \text{ 结尾}} |\delta_p|, \qquad \delta_{\max}^{(D)} = \max_{p \text{ 以 } D \text{ 结尾}} |\delta_p|$$
3. **纯连续态基准偏差（Deviation Percentage）**：
   以全同连续模式 $S\cdots S$（或 $D\cdots D$）的均值 $\langle b \rangle$ 为归一化基准，计算归一化均值 $\langle p \rangle / \langle b \rangle$ 及相对偏差 $(\langle p \rangle - \langle b \rangle)/\langle b \rangle \times 100\%$。
4. **散粒噪声修正标准差（Shot-noise corrected Normalized Std）**：
   设模式 $p$ 样本方差为 $s_p^2$，扣除泊松散粒噪声方差 $\langle p \rangle$ 后得到本征强度相对涨落：
   $$\sigma_{\text{corr}} = \frac{\sqrt{\max(s_p^2 - \langle p \rangle,\; 0)}}{\langle p \rangle}$$
5. **可视化与导出**：
   - 默认采用**左右并排双图**：左侧为以 $S\cdots S$ 归一化后的光子计数分布曲线（自动在首尾补齐零计数尾箱并锚定至 $y = 0$，经保长高斯平滑无浮空、高阶不闪退），右侧为 Trefilov 相对偏差柱状图（附标准误误差棒，高阶自动标注最大偏差模式）；
   - 一键导出高分辨率 **PNG / PDF** 图像与完整 **CSV 统计表**。

---

## 3. 功能面板总览

| 面板 | 核心功能 |
| :--- | :--- |
| **Scope setting** | 连接/断开 Swabian Time Tagger、自定义 TDC 通道映射（不再写死 1–5 通道）、Trigger Level / Dead Time / Delay / Binwidth 设置、官方同步倍频（EventDivider）配置与 1 Hz 实时计数率监控 |
| **Scope 示波器** | 自由选择任意 1–4 通道绘制实时波形；支持上下限双滑块缩放、对数/线性切换；拖动双阈值线实时计算偏振对比度或 SDV 强度对比度并实时标注 `P/N/R/L/?` 或 `S/D/V/?`；支持灵活保存 `LD-*.csv`、`SDV-*.csv` 或四通道 `CH1~4-*.csv` |
| **LD数据处理** | 计算激光器脉冲 3 dB / 20 dB 脉宽平均值、测量重频与频率标准差 |
| **SDV数据处理** | 拖动阈值线即时重算；自动标注 `S / D / V / ?`；统计 3 dB / 20 dB 脉宽、10%–90% 上升/下降相关宽度、峰值变异系数、S/D 与 S/V 峰值/门宽对比度及自动最优门宽寻优 |
| **SDV模式效应** | 0–5 阶任意阶数强度关联/模式效应分析（详见 [2.4 节](#24-sdv-模式效应pattern-effect处理流程与指标)） |
| **PNRL数据处理** | 支持自动估算并对齐 CH2/CH4 延时；左 PN / 右 RL 四子图直接拖动绿/紫阈值线实时重算；输出四态 3 dB / 20 dB 脉宽、主/次通道变异系数、峰值/门宽对比度、误码率、**PDL** 及最优门宽扫描 |
| **PNRL投影** | 同屏展示 CH12 Theta 向量、CH34 Theta 向量、合成角度（含均值/标准差/态间夹角表）以及 **Stokes $(S_1, S_2)$ 二维邦加球投影**（详见 [2.1](#21-偏振夹角与-0360-合成方向角计算)–[2.2 节](#22-二维邦加球stokes-s_1texts_2-赤道面投影)） |
| **门宽分析** | 联动展示 PNRL 与 SDV 自动门宽扫描下的误码率/消光比曲线与光子数占比曲线，并标出最优门宽 |
| **SDVPNRL数据处理1 / 2** | Z 基与 X 基四通道粗/细延时对齐后叠加还原强度态，联合识别 12 种强度×偏振量子态（`SP/SN/SR/SL/DP/DN/DR/DL/V` 等），输出联合对比度、误码率、各态门宽光子数与变异系数，并支持保存还原后的 SDV 数据 |

---

## 4. 文件命名规范与通用参数

### 数据文件命名约定
- **LD 面板**：输入 `xx`，读取 `LD-xx.csv`（也支持直接输入完整文件名或路径）
- **SDV 面板 / SDV模式效应**：输入 `xx`，读取 `SDV-xx.csv`（模式效应页支持多选 CSV 合并统计）
- **PNRL / SDVPNRL 面板**：输入 `xx`，读取 `CH1-xx.csv` ~ `CH4-xx.csv`

### 常用参数建议
- **频率**：系统重复频率（如 `1.25 GHz`）
- **寻峰间距**：一般取 $0.9 \times T / \Delta t$（例如 `1.25 GHz` 重频、`16 ps` bin 宽时，单周期 50 bins，寻峰间距取 `45`）
- **门宽**：模拟接收端时间滤波门宽（单位：bins），支持手动输入或自动寻优
- **延时**：CH2 相对 CH1、CH4 相对 CH3 的时间偏移（单位：ps），可在 PNRL 面板点击「自动算延时」一键求得
- **效率**：CH1–CH4 探测端相对探测效率，用于准确计算对比度、偏振夹角、Stokes 投影及 PDL
