# ICI

高速铁路 OFDM 双径估计研究。此处仅发布合成信号实验、复验程序和研究记录，不含线路数据。

## 高速铁路非连续上行导频条件下近时延双径可辨识性分析与参数估计

[研究衔接与铁路验证 PDF](doppler/beat/efim/bridge_report.pdf) · [三个及以上活跃时隙的定理](doppler/beat/efim/paired_rank.md) · [查新与出处](doppler/beat/efim/evidence) · [配对结果](doppler/beat/efim/bridge_summary.csv)

中国 5G-R 上行频谱场景：NR n1，1965–1975 MHz（中心频率 1970 MHz），10 MHz 信道带宽。采用 n1 支持的 30 kHz SCS，最大配置 24 RB；仿真用户分配 6 PRB，其中每个 DM-RS 符号有 36 个 comb-2 导频。主模型使用 512 点 FFT 和 15.36 MHz 采样率。列车速度 500 km/h，基站几何与第一篇铁路研究保持同类设置。研究共同消除直达径运动后的相对时延和差分多普勒。实验在同一批 DM-RS 观测上比较固定零频差和估计频差两种模型。当前为 6 PRB 导频观测模型，未填充数据 RE 或其余 PRB，不等同于满载 PUSCH，也未运行 PRACH 到 PUSCH 的端到端仿真。30 kHz 是本研究选用的 NR n1 合法 numerology，不声称是所有 5G-R 网络唯一的强制 SCS。全文查新仍待完成。

在 doppler/beat/efim 的副本中运行以下命令。默认每种配置 200 个随机窗口。200 个窗口跨布局复用随机输入，不能把多布局记录当作额外独立样本。

```matlab
paired_rank_test();
track_passage();
for k=1:3
    bridge_trial(k,200);
end
rail_prior(200);
```

随后运行 `python bridge_summary.py`。列 zero 表示将差分多普勒固定为零，free 表示全范围联合搜索，prior 只对初始搜索施加直达径几何约束，细化仍然自由。gain_low_ns 和 gain_high_ns 是相对 zero 的 RMSE 改善量逐项 95% 配对自助置信区间，cap_count 是到达迭代上限的样本数。所有样本均计入统计。误差和 NMSE 采用相同导频上的干净信号作为参照，NMSE 没有外推含义。

| case_id | 信道配置 |
|---|---|
| 1–3 | 280 ns 受控双径，弱反射零频差、弱反射与强反射 −100 Hz |
| 4–7 | 反射点按几何反算后固定。依次为 280 ns / −100 Hz、280 ns / −1000 Hz、100 ns / −1000 Hz 以及最后一组降低至 5 dB。其余 15 dB |
| 8–9 | 三径与四径压力测试，按指定的 280 ns 反射径计误差 |
| 10 | TDL-D 的功率时延谱加合成散射，只计导频重构误差，无唯一指定的目标径 |

三个布局均从第 0 个时隙开始。0246 和 0146 的首尾时刻相同，0123 连续分配的跨度更短。轨旁反射体的位置为检验物理可行性而选，不用于估计线路发生概率。测试实际运行于单线程 Octave 9.4。未用保密数据或原始投稿材料作为仿真输入。

## 900 MHz 上行非连续时隙实验

[中文报告](doppler/beat/efim/slot_report.pdf) · [命题与证明](doppler/beat/efim/rank_proof.md) · [分组结果](doppler/beat/efim/slot_summary.csv) · [仿真代码](doppler/beat/efim)

350 km/h，四个活跃时隙各放两个导频。保持导频数和首尾时间不变，从 0246 改成 0146，相当于只挪动一个活跃时隙。475–525 Hz 区间内，完整网格加联合细化的时延 RMSE 从 10.50 ns 降到 4.78 ns。在 100–450 Hz 区间，两个布局的差异没有明确统计证据。连续四时隙 0123 的观测跨度更短，单列为对照。全部结论限定于给定的合成信道和采样假设。

![不同频段和活跃时隙的时延误差](doppler/beat/efim/slot_holdout.png)

进入 doppler/beat/efim，在 MATLAB 或 Octave 中运行以下命令。第一行可单独运行以验证理论。各脚本会覆盖同名结果，建议在副本中运行。

```matlab
slot_test(); rank_design();
slot_mc(400,0); slot_mc(400,1);
slot_full(0,400); slot_full(1,400);
slot_holdout(400);
```

再运行 `python slot_summary.py` 检查配对、计算置信区间并作图。统计按每个频段 400 组配对窗口重采样 5000 次。区间为逐项百分位区间，未做多重比较校正。各布局复用同一批随机输入。表中 slots 字段应按文本读取，保留开头的零。

| 文件 | 作用 |
|---|---|
| rail_slots.m、phase_rank.m | 正常 CP 下的导频时刻和全初相投影判据 |
| slot_test.m、rank_design.m | 500 Hz 正时延极限检查和额外 1900 组非对称布局测试 |
| slot_mc.m | 分层粗搜，模式 0 恒幅，模式 1 反射径首尾相差 4 dB |
| slot_full.m | 同一批 500 Hz 样本，完整网格与逐符号相位连续细化，含非约束功率拟合对照 |
| slot_holdout.m | 使用新随机种子、连续频差、随机时延和随机漂移的独立验证 |

两个频段均采用均匀采样，不代表线路发生概率。示例假定同一终端、相同频率资源及可共同处理的跨时隙路径。时隙跨度、调度可选性和实际业务下的信道稳定性尚待核验。该研究没有使用原始投稿文件或真实业务数据作为仿真输入。

## 双径估计基线

在 MATLAB 或 Octave 中将当前目录切到 [doppler/beat/efim](doppler/beat/efim)，运行 `check_table_ii`。程序独立计算每个频差的有限时延下界，并给出固定导频在 1000 Hz 的秩下降反例。MC 列来自先前的局部拟合，不能当作实用接收机。数学基准采用两径功率和定义 SNR，几何实验采用直射径 SNR。

- [原始信号 EFIM](doppler/beat/efim/efim_raw.m) 通过实数雅可比矩阵列投影消去其余参数。
- [接收机比较](doppler/beat/efim/receiver_check.m) 在 300 个配对窗口上比较真值、功率和矩阵初始化，再用同一算法连续细化。
- [几何与 ICI 对照](doppler/beat/efim/blind_sweep.m) 对每个频点复用相同随机序列。只模拟梳状导频发射。
- [900 MHz 基线](doppler/beat/efim/lowband.m) 和 [双径失配](doppler/beat/efim/third_grid.m) 检查载频和第三径影响。

用 `run_study('full')` 可重新生成基线 MATLAB 实验的 CSV，会覆盖同名结果。然后运行 `python summarize.py` 汇总误差、生成图表。试验平台为 GNU Octave 9.4 单线程。Python 汇总依赖 NumPy、pandas 和 Matplotlib。不同实现的随机序列、运行时间可能有差异。NR 符号位置为研究假设。
