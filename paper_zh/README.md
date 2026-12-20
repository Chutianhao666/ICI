> 早期中文稿，研究多时隙 DM-RS。当前主线见[仓库首页](../README.md)。现有图片可直接用本目录 data 下的表重绘。以下涉及旧 MATLAB 仿真的复现步骤应在[完整快照](https://github.com/Chutianhao666/ICI/tree/f642c34b212a7018b5c4730a7b65bd0c51b373de)中执行。

# 高速铁路非连续上行导频条件下近时延双径可辨识性分析与参数估计

[PDF 阅读版](HSR_two_path_zh.pdf) · [可编辑 Word](HSR_two_path_zh.docx) · [中文源稿](manuscript.md) · [仿真代码与记录](https://github.com/Chutianhao666/ICI/tree/f642c34b212a7018b5c4730a7b65bd0c51b373de/doppler/beat/efim/)

本文仅研究两条主导路径。第 3 节给出单侧极限和时隙判据，第 4 节推导投影分数，第 5 节区分固定零频差、自由频差、加入局部几何约束的初值三种情况。采用合成波形，没有使用保密线路数据。文中使用接入后 PUSCH DM-RS 的导频位置，没有仿真 PRACH 到 PUSCH 的端到端接收链路。

## 核对正文和原始记录

下表中的源文件均位于 [doppler/beat/efim](https://github.com/Chutianhao666/ICI/tree/f642c34b212a7018b5c4730a7b65bd0c51b373de/doppler/beat/efim/)。

| 正文 | 对应文件和选择条件 |
|---|---|
| 定理 1 | [解析证明](https://github.com/Chutianhao666/ICI/blob/f642c34b212a7018b5c4730a7b65bd0c51b373de/doppler/beat/efim/paired_rank.md)、paired_rank_test.m、phase_rank.m、paired_rank.csv |
| 命题 2 | general_model.m、general_score.m、general_check.m、check.csv。归一化分母取 1 与显式投影能量的较大者 |
| 图 1 | figures.py 按 efim_raw.m 的实雅可比投影重新计算，时间中心初相为 π，频差为 −1000 Hz |
| 表 1 | bridge_model.m、rail_slots.m、beat_model.m |
| 表 2 | bridge_summary.csv 中 0146 的第 1 至 4 组，对比 zero 与 free |
| 表 3 与图 2 左 | bridge_summary.csv 中第 6 和第 7 组。图 2 左对应 rail_prior.csv 第 6 组，显示 0 至 32 ns 的累积概率，不删去尾部样本 |
| 表 4 与图 2 右 | slot_holdout.csv 与 slot_summary.csv，取 near 和 low 两组的 fit。配对差值以 0246 为基准 |
| 初始化比较 | slot_full_0.csv 与 slot_summary.csv，取 constant 的 full、power、fit、power_fit |
| 静止反射点经过时间 | track_passage.m、track_passage.csv 中 100 ns、500 km/h 的行 |

## 从仓库记录再生成

在本目录运行以下命令。第一条只使用已经保存的记录并计算图 1 和图 2，第二条将源稿编译为 Word 和 PDF。需 Python 3、NumPy、pandas、Matplotlib、python-docx、Pandoc、LibreOffice 的 soffice 命令和 Noto CJK 字体。本次使用 Pandoc 3.1.11.1。不同平台字体可能改变分页。

    python figures.py
    python build.py

仿真入口为 MATLAB 兼容函数。若要从波形开始复核，建议在副本内切换至 doppler/beat/efim 目录运行下列函数。它们会重新写入同名 CSV。既有入口中的其他信道配置只用于仓库内独立对照，本文只引用表中注明的双径记录。不同运行环境的随机数流和实现可能影响有限样本结果。

    paired_rank_test()
    general_check()
    for k = 1:3
        bridge_trial(k,200)
    end
    rail_prior(200)
    track_passage()
    slot_holdout(400)
    for k = 0:1
        slot_full(k,400)
        slot_mc(400,k)
    end

再从该目录执行 python bridge_summary.py 和 python slot_summary.py，最后返回本目录重新生成插图。表格以中文源稿中的四舍五入值为准，不会随新仿真自动刷新。主场景两布局的配对置信区间由 figures.py 对 rail_prior.csv 按窗口编号重采样计算，随机种子为 72138。

## 投稿前需要复核

- [查新记录](https://github.com/Chutianhao666/ICI/blob/f642c34b212a7018b5c4730a7b65bd0c51b373de/doppler/beat/efim/evidence/README.md) 保存了检索范围与限制。部分近期预印本依据题录和摘要，需核对全文、版本以及与定理 1 的重合范围。文稿不宣称首创。
- 两径在整个观测窗内可见，模型中的独立未知相位描述了保守的接收条件。仿真包含导频间 ICI，未测试满载业务的邻道数据干扰。几何约束初始化假定直射方向和速度已知。
- 文中结果支持条件性的时隙选择结论。若进一步主张估计器本身比已有方法更优，需另加同模型、同先验与同搜索预算下的对照。
