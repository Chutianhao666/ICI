# 把问题限定为双径

研究对象为同一终端的一条可追踪直达径和一条主导反射径。固定两径，估计相对时延及差分多普勒。局部信息分析条件为已进入双径拟合，不能推出检测成功率。研究不承诺恢复其他到达径，也不默认两个时刻看到同一组反射体。

## 单个前导的条件化基准

运行 MATLAB 或 Octave 函数 prach_pair_bound。该函数使用 839 长的共轭 ZC 根对 1、838，零循环移位，根序列经 DFT 后映射到 4096 点频谱中心的连续 839 个子载波。采样率 5.12 MHz，有效观察时间 0.8 ms。理想循环延迟，已知发射波形，忽略 CP、接收滤波和其他用户，白噪声。归一化有效样本平均功率为 1，直射径每支路增益模为 1，直射径样本 SNR 为 5 dB。两支路各自有未知复增益，相位差各取 16 个均匀角，合计 256 组。单个突发内没有额外任意时变相位。

令 d 为公共时延，τ 为两径相对时延，f 为公共频偏，ν 为径间频差。每支路信号均值为

$$
h_{0r}s(t-d)e^{j2\pi ft}+h_{1r}s(t-d-\tau)e^{j2\pi(f+\nu)t}.
$$

公共频偏可通过酉变换把真值平移到零，但其导数仍在干扰参数中。对两路增益的复线性列空间做正交投影，按实参数叠加各支路的 Fisher 信息，逆矩阵的对角元开平方得到局部标准差下界。对每组初相单独计算，再报告中位数。程序用中心差分校验两个导数，并在一组相位上独立投影复核频差下界。

| 相对时延 | 反射径相对功率 | 真实频差 | 时延差标准差下界中位数 | 频差标准差下界中位数 |
|---|---|---|---|---|
| 280 ns | −8.7 dB | −100 Hz | 21.89 ns | 11.16 Hz |
| 100 ns | −8.7 dB | −100 Hz | 29.70 ns | 30.04 Hz |
| 280 ns | +3 dB | −100 Hz | 8.80 ns | 4.74 Hz |
| 100 ns | +3 dB | −100 Hz | 11.91 ns | 12.05 Hz |

这是理想模型下局部无偏估计的下界，不代表实际算法已达到该精度，也不衡量补偿后波形的对齐误差。与多时隙 DM-RS 实验的带宽、时间长度、SNR 和接收支路数不同，不可直接比较。单前导和多时隙观测的秩条件应分别推导。

## 如何区分文献证据

- [Meneghello 等，IEEE WiMob 2023](https://github.com/francescamen/Wi-Fi-multipath-parameter-estimation/blob/HEAD/Matlab_code/data_generation.m) 的多径比较代码固定 L=2，80 MHz、4 接收天线、15 dB，扫时延差和到达角。说明专门分析双径分辨有明确先例。
- [无线毫米波波束扫描多径估计研究](https://ieeexplore.ieee.org/document/10683217) 的[公开 SAGE 实现](https://github.com/NigusNigus/mmwave-sage-multipath-estimation)包含直达径和两个反射点，估计时延、角度及增益。代码将真实径数交给估计器，使用 28 GHz、100 MHz 采样、收发两端四阵元和 20 dB。代码存在不代表已核实论文的逐径精度。
- [Agrawal 与 Kadlimatti，IEEE CCNC 2026](https://doi.org/10.1109/CCNC65079.2026.11366337) 的[公开全文](https://github.com/tanay-28/Embedded-pilot-code-aided-delay-Doppler-domain-channel-estimation/blob/HEAD/Embedded_Pilot_Code_Aided_Delay_Doppler_Domain_Channel_Estimation.pdf)式 (4) 和图 3、4 使用 1.92 MHz、四抽头合成 OTFS 信道，时延栅格约 521 ns。等能量比较中约 14 dB 达到千分之一误码率，未给出四个连续时延均精确到若干纳秒的结论。
- [Jeknić 等，2026 预印本摘要](https://arxiv.org/abs/2602.18086) 从双径时延差的 CRLB 和旁瓣泄漏两方面评估分辨性。与本项目一样，需要将局部估计界与实际误选峰的误差分开讨论。
