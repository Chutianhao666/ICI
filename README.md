# ICI · 高速铁路上行双径估计

研究 PRACH 的时延差和差分多普勒何时能用于后续 MsgA-PUSCH。这里仅使用合成信号，未上传私有线路数据、原始论文附件或 TP-ACR 私有工程。

- [早期估计实验](slot_value/early/) · [中文报告](slot_value/early/report.pdf) · [仿真模型](slot_value/early/model.py) · [接收机](slot_value/early/receiver.py)
- [铁路参数与六篇全文核对](slot_value/fulltext/) · [历史检索记录](slot_value/literature/)
- [第一篇相干双径频率重估的 MATLAB 参考接口](frequency_reference/) · [多时隙研究中文初稿](paper_zh/)

### 第一次运行

使用 Python 3.12，在仓库根目录执行以下命令。完整复现会更新相应目录的结果文件，运行时间随设备变化。

```bash
python -m pip install -r requirements.txt
cd slot_value/early
OPENBLAS_NUM_THREADS=1 python checks.py
bash reproduce.sh
```

### 历史版本

早期多时隙估计、近径重开、整时隙盲搜索和对应结果已经移出主线。旧稿、绘图输入和可独立运行的参考接口保留在主分支。完整旧项目可在 [archive/pre-consistency-f642c34](https://github.com/Chutianhao666/ICI/tree/f642c34b212a7018b5c4730a7b65bd0c51b373de) 查阅。在独立目录恢复旧版可运行

```bash
git fetch origin --tags
git worktree add --detach ../ICI-before-cleanup archive/pre-consistency-f642c34
```
