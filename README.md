# ICI · 高速铁路上行双径估计

研究 PRACH 的时延差和差分多普勒何时能用于后续 MsgA-PUSCH。这里仅使用合成信号，未上传私有线路数据、原始论文附件或 TP-ACR 私有工程。

## 当前工作 · 跨段频差一致性

[中文研究报告 PDF](slot_value/early/consistency.pdf) · [推导与复现说明](slot_value/early/consistency.md) · [算法代码](slot_value/early/consistency.py) · [独立验证数据](slot_value/early/normalized.csv)

**关键结果**　稳定时希望放行，路径改变时希望拒绝。在弱反射、名义时延差 282.813 ns 的合成场景中，统一门限下的归一化检验在稳定时放行 97.31%，频差变化 400 Hz 时仍放行 33.94%。弱反射缩短到 100 ns 时稳定通过率只有 22.36%。这项工作评估提前输出的风险，尚未验证实网收益。

![强弱反射组的共享比例](slot_value/early/consistency.png)

## 参考材料

- [早期估计实验](slot_value/early/) · [中文报告](slot_value/early/report.pdf) · [仿真模型](slot_value/early/model.py) · [接收机](slot_value/early/receiver.py)
- [铁路参数与六篇全文核对](slot_value/fulltext/) · [历史检索记录](slot_value/literature/)
- [第一篇相干双径频率重估的 MATLAB 参考接口](frequency_reference/) · [多时隙研究中文初稿](paper_zh/)

### 第一次运行

使用 Python 3.12，在仓库根目录执行以下命令。完整复现会更新相应目录的结果文件，运行时间随设备变化。

```bash
python -m pip install -r requirements.txt
# 快速检查，约数十秒，不改写正式结果
bash slot_value/early/reproduce_consistency.sh --quick
# 当前主实验，含独立复测、计时和画图
bash slot_value/early/reproduce_consistency.sh
# 可选，复核上一轮早期估计基线
bash slot_value/early/reproduce.sh
```

PDF 为静态研究记录。中文画图建议安装 Noto Sans CJK。旧稿编辑和插图还需 python-docx、pandas 与 LibreOffice。建议把后续改动集中在 `slot_value/early/`。其中 model.py 生成波形，receiver.py 拟合候选，guarded.py 排除单段缺径，consistency.py 检验频率变化。

## 历史版本

早期多时隙估计、近径重开、整时隙盲搜索和对应结果已经移出主线。旧稿、绘图输入和可独立运行的参考接口保留在主分支。完整旧项目可在 [archive/pre-consistency-f642c34](https://github.com/Chutianhao666/ICI/tree/f642c34b212a7018b5c4730a7b65bd0c51b373de) 查阅。在独立目录恢复旧版可运行

```bash
git fetch origin --tags
git worktree add --detach ../ICI-before-cleanup archive/pre-consistency-f642c34
```
