# ICI

高速铁路 OFDM 双径估计研究。此处仅发布合成信号实验、复验程序和研究记录，不含线路数据。

## 双径估计基线

在 MATLAB 或 Octave 中将当前目录切到 [doppler/beat/efim](doppler/beat/efim)，运行 `check_table_ii`。程序独立计算每个频差的有限时延下界，并给出固定导频在 1000 Hz 的秩下降反例。MC 列来自先前的局部拟合，不能当作实用接收机。数学基准采用两径功率和定义 SNR，几何实验采用直射径 SNR。

- [原始信号 EFIM](doppler/beat/efim/efim_raw.m) 通过实数雅可比矩阵列投影消去其余参数。
- [接收机比较](doppler/beat/efim/receiver_check.m) 在 300 个配对窗口上比较真值、功率和矩阵初始化，再用同一算法连续细化。
- [几何与 ICI 对照](doppler/beat/efim/blind_sweep.m) 对每个频点复用相同随机序列。只模拟梳状导频发射。
- [900 MHz 基线](doppler/beat/efim/lowband.m) 和 [双径失配](doppler/beat/efim/third_grid.m) 检查载频和第三径影响。

用 `run_study('full')` 可重新生成基线 MATLAB 实验的 CSV，会覆盖同名结果。然后运行 `python summarize.py` 汇总误差、生成图表。试验平台为 GNU Octave 9.4 单线程。Python 汇总依赖 NumPy、pandas 和 Matplotlib。不同实现的随机序列、运行时间可能有差异。NR 符号位置为研究假设。
