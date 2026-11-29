# deep-Sep 复现执行清单

> 照此清单可完整重跑本机已验证的复现流程。所有数字为 RTX 3060 Laptop 实测。
> 固定路径：解释器 `C:\Python310e\python.exe`，DIAMOND `C:\tools\diamond2118\diamond.exe`。

---

## 阶段 0 · 环境（一次性）

| # | 动作 | 验收 | 状态 |
|---|---|---|---|
| 0.1 | 绿色版 Python 3.10.11 解压到 `C:\Python310e`，启用 site + 安装 pip | `python -c "import sys;print(sys.version)"` 输出 3.10.11 | ✅ |
| 0.2 | `python310._pth` 加入仓库根目录与 `prediction` 目录 | `import metrics` / `from creat_ORF import *` 不报错 | ✅ |
| 0.3 | 安装 biopython 1.81 / numpy 1.24.3 / pandas 1.5.3 / tqdm / transformers 4.29.2 / scikit-learn 1.3.2 | 6 个包均可 import | ✅ |
| 0.4 | 安装 torch 2.0.1+cu118 | `torch.cuda.is_available() == True` | ✅ |
| 0.5 | DIAMOND 2.1.8 解压到 `C:\tools\diamond2118` | `diamond version` 输出 2.1.8 | ✅ |
| 0.6 | 从作者 Google Drive 下载 `model/`（2.05 GB） | 4 项齐全：tokenizer、checkpoint-11007、best_checkpoint.pth.tar、diamond/db.dmnd | ✅ |
| 0.7 | 运行 `.\run_deepsep.ps1 -Check` | `24 / 24 checks passed` | ✅ |

---

## 阶段 1 · 修复代码（11 处，见复现报告第 6 节）

| # | 文件 | 关键改动 | 状态 |
|---|---|---|---|
| 1.1 | `prediction/homology.py` | `analysis()` 改按行读取（逗号截断 ID 的致命 bug） | ✅ |
| 1.2 | `prediction/homology.py` | `db_path` 改仓库相对路径 + 环境变量 | ✅ |
| 1.3 | `prediction/main.py` | 模型/tmp 路径改基于 `__file__` 的绝对路径 | ✅ |
| 1.4 | `prediction/main.py` | `-threads`（默认 8）、`-batch_size`（默认 128） | ✅ |
| 1.5 | `test.py` | `ori_ORF` 缺列回退；`-batch_size` | ✅ |
| 1.6 | `test.py` / `main.py` | `load_state_dict(strict=False)` | ✅ |
| 1.7 | `prediction/main.py` | 新增 `DEEPSEP_SKIP_DIAMOND` / `DEEPSEP_FIXED_ORF` 开关 | ✅ |

> 原始未改版备份：`_orig\deepSep-main\`；差异随时可查：`C:\Python310e\python.exe _diff_report.py`

---

## 阶段 2 · 准备数据

| # | 动作 | 验收 | 状态 |
|---|---|---|---|
| 2.1 | 按 `test_sample.csv` 的 accession 从 NCBI 取回 5 条 contig 到 `小样本\` | 5 个 fasta，合计 230,084 bp | ✅ |
| 2.2 | 合并成一个 FASTA（`run_batch.ps1` 自动完成） | `small_batch.fasta` 有 5 条记录 | ✅ |

具体 accession：`JAHIND010000034.1`(73,063) / `JADGBQ010000007.1`(51,025) / `CAINZI010000006.1`(27,661) / `CAINZI010000087.1`(75,580) / `JADFVQ010000354.1`(2,755)

---

## 阶段 3 · 模型层校验

```powershell
cd G:\研究生进组\deepSep-main代码
C:\Python310e\python.exe test.py -k 3 -max_length 300 -test_df test_sample.csv `
  -tokenizer model/tokenizer -pretrained_model model/checkpoint-11007 `
  -finetuned_model model -output_path test_output -hidden_size 768
```

**验收**：`test_output\test_performance.txt` 中 9 项指标 = 1.000，混淆矩阵 TN=5 / FP=0 / FN=0 / TP=5。
（n=10，仅用于确认权重正确，不代表论文性能）

---

## 阶段 4 · 端到端两跑（消融设计）

| # | 命令 | 预期 | 状态 |
|---|---|---|---|
| 4.1 | `.\run_batch.ps1 -FastaDir .\小样本 -SkipDiamond` | 候选 2497 → 阳性 86，约 22 s | ✅ |
| 4.2 | `.\run_batch.ps1 -FastaDir .\小样本` | 候选 2497 → 阳性 86 → 最终 5，约 283 s | ✅ |

**消融结论**：同源过滤剔除 81/86 = **94.2%**。

---

## 阶段 5 · 金标准核验

```powershell
C:\Python310e\python.exe verify_reproduction.py
```

**验收**：TP=5, FP=0, FN=0，Precision = Recall = F1 = 1.000，退出码 0，生成 `复现核验结果.csv`。
（脚本遍历金标准，能发现"漏检"，旧版 `_verify.py` 不能）

---

## 阶段 6 · 同源库覆盖度（独立证据）

```powershell
C:\Python310e\python.exe verify_db_coverage.py
```

数据源：`文献\补充材料\deep-Sep\supp_DataS1_known_selenoprotein_seqs.txt`（20 物种 / 298 条）

**验收**：≥30% 同一性覆盖 ≥95%（实测 95.6%）；=100% 仅约 4%（实测 3.7%，说明测试物种未泄漏进库）。

---

## 阶段 7 · 改进版候选生成 A/B

```powershell
.\run_batch.ps1 -FastaDir .\小样本 -SkipDiamond -FixedORF
```

| 指标 | 原版 | 改进版 |
|---|---|---|
| 候选数 | 2,497 | 5,513 |
| 模型阳性 | 86 | 131 |
| 金标准 Sec 位点阳性 | 5/5 | 5/5 |
| 输出坐标 | 反向互补坐标（负链） | 真实基因组坐标 |

**注意**：对比时不能用坐标数值直接比——金标准沿用原版的反向互补坐标约定。应以**模型输入窗口（TGA+300 nt）**作为等价判据。

---

## 阶段 8 · 产出

| 文件 | 内容 |
|---|---|
| `复现报告.md` | 完整报告（结果、消融、覆盖度、代码问题、方法学发现） |
| `复现核验结果.csv` | 逐条 TP/FP/FN 对照 |
| `dbcoverage_summary.csv` / `dbcoverage_report.txt` | 298 条已知硒蛋白的库覆盖明细 |
| `results_full_5contig.csv` | 完整流程最终结果（5 条） |
| `results_skiptiamond_5contig.csv` | 仅模型基线（86 条） |
| `results_fixedorf_5contig.csv` | 改进版仅模型结果（131 条） |

---

## 常见问题

| 现象 | 原因 | 处理 |
|---|---|---|
| `final_results.csv` 只有表头 | 未应用 1.1 修复 | 检查 `analysis()` 是否按行读取 |
| 推理慢 9 倍 | `batch_size` 用了 1024 | 用 `-batch_size 128` |
| 结果条数被放大（如 131→503） | 多 Sec 导致 header 重复 | 用已修复的 `creat_ORF_fixed.py`（header 带 `_tga{pos}`） |
| VS Code 报 `No module named 'transformers'` | 解释器选成系统 3.12 | 选 `C:\Python310e\python.exe`，或用 `.vscode\launch.json` 的配置 |
| 每次多花 90 s | DIAMOND 重新加载 1.38 GB 库 | 多条 contig 合并成一次运行 |
