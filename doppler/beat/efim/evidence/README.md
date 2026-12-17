# 研究边界与查新记录

采用题目 **《高速铁路非连续上行导频条件下近时延双径可辨识性分析与参数估计》**。现有证据支持继续研究其中的局部秩和信息量问题。检索深度不足以证明首次提出。

## 最可能重叠的三类工作

| 相邻工作与来源 | 摘要可确认的内容 | 对本工作的约束 |
|---|---|---|
| [Shang 等，2D Coprime Pilots for Delay-Doppler Sensing in OFDM-ISAC Systems](https://arxiv.org/abs/2610.11172) | 已用广义 Bézout 恒等式推导二维时频互素条件及唯一性，进一步优化感知互信息 | 重叠风险最高。避免宣称首个互素导频条件。重点比较含逐符号未知相位的双径局部信息与相干二维全局唯一性 |
| [Wu 等，Sparse Array-Inspired Frame Structure Design for 5G NR ISAC](https://arxiv.org/abs/2611.09544) | 时隙和 PRB 稀疏布局、差分阵列及距离速度模糊 | 将阵列布局搬到 NR、0146 这组 Golomb 尺均不宜作为首创 |
| [Pesavento，Ambiguity Analysis and Design of Sparse Arrays via Generalized Vandermonde Rank Conditions](https://arxiv.org/abs/2606.00360) | 用广义 Vandermonde 阵的秩分析稀疏阵列多源模糊 | 需进一步核查是否可由已有多源、合流阵列秩结论直接推出。本文投影后包含 t 乘三角函数的导数列 |
| [He、Liu、Wang，Two-Point Resolution in Spectral Super-Resolution](https://arxiv.org/abs/2605.04601) | 单快拍、相对相位影响双点稳定分辨 | 不能把相对初相影响分辨能力作为新意。本文研究多时刻局部信息，不能声称改进全局分辨界 |
| [Wang 等，WiDFS 3.0](https://arxiv.org/abs/2508.12614) 与 [PowerSense](https://arxiv.org/abs/2511.22144) | 自参考相关消随机相位、功率域估计已有具体做法 | 消公共相位、相关矩阵、功率特征本身贡献有限。当前功率域对照只实现本地拟合，不是这两篇系统的复现 |
| [Peloso 等，随机业务下的多频段测速](https://arxiv.org/abs/2604.06790) 与 [Chen、Su，OTFS 多普勒模糊估计](https://arxiv.org/abs/2601.20827) | 间歇采样下的速度模糊、成对相位和整数模糊恢复 | 本文限定为同一上行资源内的相对时延信息。不能笼统声称首次利用不规则采样解除多普勒模糊 |

**可辩护的增量** 见[配对导频定理](../paired_rank.md)。在两径增益恒定、每个符号公共相位自由、公共定时未知的局部模型下，给出时隙重复条件、对全部初相的干扰参数秩和正时延单侧信息极限之间的关系。提出一个具体的判别例子，全部导频时刻的相干单频混叠周期相同，局部信息性质却不同。这是区分研究对象的例子，不能证明与上表所有工作不重叠。算法采用变量投影、松弛拟合和迭代细化，不宜单独主张新原理。

## 铁路依据

- [Zhang 等，2014，铁路丘陵测量](https://doi.org/10.1155/2014/875345)。本轮依据已有研究记录中对表 3 前两径的转述，使用 280 ns、−8.7 dB 作为受控参照。未独立重新取得原表。+3 dB、车站与丘陵附加径的设定和频差搭配属于压力测试。
- [Zhou 等，371 km/h LTE-R 测量与时延多普勒模型](https://arxiv.org/abs/2509.25854)。摘要区分百毫秒量级准平稳区间与毫秒量级的系数准不变区间，后者来自仿真分析。没有保证任意 3.32 或 6.64 ms 窗口增益不变。
- [Zhou 等，5G-R 窄波束射线追踪](https://arxiv.org/abs/2510.19401)。高架、路堑、车站的传播特性随场景和波束宽度变化。支持按场景分组，不能证明其中任何一个场景必为双径。
- [Charbonnier 等，FRMCS 城市铁路射线追踪](https://arxiv.org/abs/2506.16236)。考虑沿线金属支柱等近轨散射体。仅为几何建模动机，实验中的静止点没有指认为具体实物。
- [Sionna v1.2.1 的 TDL-D 参数](https://github.com/NVlabs/sionna/blob/v1.2.1/src/sionna/phy/channel/tr38901/models/TDL-D.json) 已核对。采用 TR 38.901 的功率时延表和自建 16 正弦散射近似，非标准完整实现。TDL-D 是通用 LOS 失配测试。
- [srsRAN PUSCH DM-RS 符号掩码](https://github.com/srsran/srsRAN_Project/blob/main/lib/scheduler/support/pusch/pusch_dmrs_symbol_mask.cpp) 的公开源码，参照 TS 38.211 表 6.4.1.1.3-3。Type A 单符号、首个符号 2、附加位置 pos1、覆盖到时隙尾的配置可得到 2、11。该映射不保证铁路调度具有某个跨时隙分配，不能把候选时隙图案称为现网配置。

## 查新覆盖

本轮对 [InsightArxiv 数据镜像](https://github.com/xmkxabc/InsightArxiv) 的 354 个非连续日期文件按编号去重，日期从 2025-03-21 到 2026-12-08。280338 条跨学科元数据经宽筛（预设五个种子编号，未出现在当次镜像中的种子另查缓存）保留 577 条。对相关题名再抽取摘要核对，未逐篇阅读全文。目录中保存日期、预筛规则和候选题名，不含论文全文。另查了此前缓存的铁路摘要。镜像日期不等于首发日期，题名和版本以原始页面为准。

IEEE Xplore、arXiv 原站、Crossref 和 OpenAlex 本轮直接访问受限。以上预印本按镜像摘要引用，不推断其正式出版状态。优先复核检索式包括 “confluent Vandermonde sparse sampling identifiability”, “nonuniform sinusoid sampling Fisher information unknown phase”, “coprime pilot delay Doppler ambiguity”, “coalescing multipath differential Doppler CRB” 和 “noncoherent OFDM multipath delay rank”。仍需核实经典非均匀采样、阵列秩和非相干估计文献，尤其是论文正文及其引文链。
