# ICI

高速铁路 OFDM 双径估计研究。此处仅发布合成信号实验、复验程序和研究记录，不含线路数据。

## 中国 5G-R 上行参数分支

当前分支 `china-5gr-uplink-10mhz` 将铁路双径仿真的射频与 NR numerology 调整为中国 5G-R 上行参考配置：

- 上行频段：1965–1975 MHz，中心频率 1970 MHz。
- NR 信道带宽：10 MHz。
- 子载波间隔：30 kHz。
- 10 MHz / 30 kHz 对应 24 个 RB（3GPP TS 38.104）。
- 仿真 UE 局部占用 6 PRB，梳状间隔 2，每个 DM-RS 符号 36 个导频 RE。
- FFT：512；采样率：15.36 MHz；正常 CP：首符号 44 点，其余 36 点。
- 列车速度：500 km/h；当前几何下直达径多普勒约 +907.86 Hz。

注意：此模型将 6-PRB 导频用户嵌入 10-MHz / 24-PRB NR 载波，但其余 RE 置零。它是导频参数估计仿真，不是满载多用户 PUSCH，也没有模拟其他用户造成的 ICI。旧版 2.1-GHz/256-FFT 的 CSV 与图表不能作为本分支新参数的结果。

在 GNU Octave 或 MATLAB 中进入 `doppler/beat/efim`，先运行单组小样本检查：

```matlab
bridge_trial(2,20);
```

确认无报错后再运行完整布局：

```matlab
for k=1:3
    bridge_trial(k,200);
end
python bridge_summary.py
```

`bridge_summary.py` 还需要本分支对应的 `rail_prior` 输出文件；如果只先运行小样本，不能直接运行完整汇总。完整 200-trial 结果应重新生成，不得沿用旧 CSV。

## 原研究说明

研究主线为高速铁路非连续上行导频条件下近时延双径可辨识性分析与参数估计。算法和可辨识性推导保持不变；本分支只调整载频、系统带宽、FFT/采样率与 CP 配置。