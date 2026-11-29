# deep-Sep 本地版复现报告

**结论：在 5 条 contig / 230,084 bp 的小样本上复现 deep-Sep 全流程，输出 5 个预测与金标准坐标逐条一致（TP=5, FP=0, FN=0，Precision = Recall = F1 = 1.000）；模型层在 10 条带标签样本上 9 项指标全部为 1.000；同源过滤剔除了模型阳性中的 94.2%。**

> 复现范围：推理链路（候选生成 → Transformer 推理 → DIAMOND 同源过滤），**不含微调训练**。
> 原版权重与数据库来自作者 Google Drive，未做任何改动。

---

## 1. 复现范围与环境

| 项目 | 内容 |
|---|---|
| 代码 | `ZhangBioLab/deepSep`（GitHub main 分支） |
| 论文 | deep-Sep: a deep learning-based method for fast and accurate prediction of selenoprotein genes in bacteria（mSystems, 2025） |
| 测试数据 | 仓库 `test_sample.csv` 的 5 条正样本，按 header 中的 accession 从 NCBI 取回原始 contig（共 230,084 bp） |
| 硬件 | RTX 3060 Laptop（6 GB 显存）/ Windows |

| 组件 | 版本 |
|---|---|
| Python | 3.10.11 (x64) |
| torch | 2.0.1+cu118（CUDA 可用） |
| transformers | 4.29.2 |
| numpy / pandas / biopython / scikit-learn | 1.24.3 / 1.5.3 / 1.81 / 1.3.2 |
| DIAMOND | 2.1.8 |
| 作者权重 | `tokenizer` + `checkpoint-11007` + `best_checkpoint.pth.tar` + `db.dmnd`（共 2.05 GB） |

---

## 2. 结果一：模型层（`test.py`，n=10，5 正 5 负）

```
test_loss 0.001   TN=5  FP=0  FN=0  TP=5
sensitivity 1.000  specificity 1.000  accuracy 1.000  MCC 1.000
AUC 1.000  precision 1.000  recall 1.000  f1 1.000  AUPRC 1.000
```

> 样本量仅 10 条，指标只用于确认权重加载与推理正确，**不能代表论文性能**。

## 3. 结果二：端到端（5 条 contig 合并为一次运行）

```
2497 个候选  →  模型阳性 86 个  →  DIAMOND 同源过滤  →  最终 5 个
```

| contig | 长度 | 金标准坐标 | 本次预测 | 链/框 | 结论 |
|---|---|---|---|---|---|
| CAINZI010000006.1 | 27,661 bp | 9703–10024 | 9703–10024 | +2 | TP |
| CAINZI010000087.1 | 75,580 bp | 40345–40669 | 40345–40669 | −2 | TP |
| JADFVQ010000354.1 | 2,755 bp | 2477–2755 | 2477–2755 | −3 | TP |
| JADGBQ010000007.1 | 51,025 bp | 49273–49591 | 49273–49591 | +2 | TP |
| JAHIND010000034.1 | 73,063 bp | 55028–55349 | 55028–55349 | +3 | TP |

**TP = 5，FP = 0，FN = 0，Precision = Recall = F1 = 1.000。**

## 4. 结果三：同源过滤的贡献（消融）

| 流程 | 阳性数 | 说明 |
|---|---|---|
| 仅模型（跳过 DIAMOND） | 86 | 含大量假阳性 |
| 模型 + 同源过滤 | 5 | **剔除 81 个（94.2%）** |

耗时：仅模型 22.1 s；完整流程 283.2 s（其中 DIAMOND 加载 1.38 GB 库为固定开销约 90 s）。

---

## 5. 结果四：同源库覆盖度（新增分析）

数据来源：作者补充材料 `supp_DataS1_known_selenoprotein_seqs.txt`（20 个测试物种、**298 条已知硒蛋白**）。把 U 换成 X 后作为查询比对 `db.dmnd`。

| best-hit 同一性阈值 | 命中数 | 占比 |
|---|---|---|
| ≥30% | 285 | 95.6% |
| ≥50% | 237 | 79.5% |
| ≥70% | 124 | 41.6% |
| ≥90% | 27 | 9.1% |
| =100% | 11 | 3.7% |

中位同一性 66.6%，13 条完全无命中。

**解读**：
- 低阈值端覆盖 95.6% → 远缘同源信号充足，同源过滤（`--id 20 -e 1e-2`）有据可依；
- 高阈值端仅 3.7% → **测试物种的已知硒蛋白基本没有被原样收录进同源库**，说明评估集与库基本独立，不存在明显的数据泄漏；
- 这同时解释了为什么过滤器既有效、又不是"轻松走过场"。

---

## 6. 代码审查：复现必需的 11 处修复

| # | 位置 | 问题 | 后果 |
|---|---|---|---|
| 1 | `prediction/homology.py` `analysis()` | `pd.read_csv` 读回 qseqid，而 NCBI contig 描述含逗号 | **ID 被截断 → `isin` 永不匹配 → `final_results.csv` 永远为空**，且不报错 |
| 2 | `prediction/homology.py` `diamond_func()` | `db_path` 写死作者个人 Linux 路径 | 本地必崩 |
| 3 | `prediction/main.py` | `'../model/...'` 相对路径、`tmp` 依赖 cwd | 必须在特定目录运行 |
| 4 | `prediction/main.py` | `threads=160` 写死 | 小机器过度开线程 |
| 5 | `prediction/main.py` / `test.py` | `batch_size=1024` 写死 | 6 GB 显存峰值 10.4 GB，**慢 9 倍**（6.3 ms/条 → 57.8 ms/条） |
| 6 | `test.py` | 读取 `df['ori_ORF']`，仓库自带 csv 无此列 | 直接 KeyError |
| 7 | `test.py` / `main.py` | `load_state_dict` 严格模式 | `position_ids` 常量 buffer 报 Missing key |
| 8 | `prediction/main.py` | 无快速模式 | 新增 `DEEPSEP_SKIP_DIAMOND`、`DEEPSEP_FIXED_ORF` 开关 |
| 9 | `C:\Python310e\python310._pth` | 绿色版 Python 不自动加脚本目录 | 所有 import 崩 |
| 10 | `prediction/creat_ORF_fixed.py` | 允许多 Sec 后，同一 ORF 内多个 TGA 产生**相同 header** | `main.py` 按 header 做 `isin` → 结果行数放大（131 条变 503 条）。已在 header 中加入 `_tga{位置}` 并去重 |
| 11 | `prediction/creat_ORF_fixed.py` | ORF 列由字符串拼 split 构造 | `sequence` 末尾混入换行符（301 而非 300 nt） |

第 1 条最关键：不修则程序"看起来成功"，最终结果却是空文件；任何使用 NCBI MAG 序列的人都会踩到。

---

## 7. 方法学发现

### 7.1 `test_sample.csv` 的负链坐标是反向互补坐标

原版 `creat_ORF.py` 负链坐标未换算回基因组坐标。实测发现**金标准本身就沿用了这个约定**：

- `CAINZI010000087.1`（75,580 bp）金标准 40345–40669，而 `75,580 − 40,345 = 35,235`，正是改进版输出的真实基因组终点；
- `JADFVQ010000354.1`（2,755 bp）金标准 2477–2755，换算后基因组坐标为 1–278，与改进版输出 `ORF 3–278` 对应。

**含义**：原版代码的"坐标 bug"在论文自身的评估流程里是自洽的（评估与预测用同一套坐标），但对**只想拿结果去定位基因的用户**是陷阱——负链基因会指错位置。

### 7.2 改进版候选生成器（`creat_ORF_fixed.py`）的表现

| 指标 | 原版 | 改进版 |
|---|---|---|
| 候选数 | 2,497 | 5,513 |
| 模型阳性 | 86 | 131 |
| 金标准 Sec 位点是否为阳性 | 5/5 | **5/5**（用模型输入窗口比对，与坐标无关） |
| 输出坐标 | 反向互补坐标（负链） | **真实基因组坐标** |
| 15 nt 自检用例 | — | `MKUG`, 坐标 1–15 ✓ |

结论：改进版**不损失检出**，但会改变 ORF 边界（起点前移），因此坐标与金标准数值不同——这不是漏检，而是坐标系与起始密码子集合不同所致。

### 7.3 其它局限

1. `creat_ORF.py` 把 TGA 当终止符 → 含 2 个 Sec 的蛋白被截断（合成数据实测：原版多 Sec 候选 0 条，改进版 245 条）。
2. 起始密码子只认 ATG/GTG/TTG，未含 ATT/ATC/ATA/CTG，不校验 RBS。
3. 预测路径只取 `argmax`，丢弃 softmax 概率，无法按置信度筛选。

---

## 8. 下一步

1. 用 Table S2 的 14 条新硒蛋白做独立验证（需先把物种名映射到 assembly，含 MAG，成功率不确定）。
2. 在多 Sec 硒蛋白（FdhF 类）上量化"TGA 作终止符"造成的漏检。
3. 给 `utils.py` 增加 `pre_value` 列，分析"模型置信度 vs 是否通过同源过滤"。

---

## 附录：复现命令

```powershell
# 环境体检（24 项）
.\run_deepsep.ps1 -Check

# 模型层指标
cd deepSep-main代码
C:\Python310e\python.exe test.py -k 3 -max_length 300 -test_df test_sample.csv `
  -tokenizer model/tokenizer -pretrained_model model/checkpoint-11007 `
  -finetuned_model model -output_path test_output -hidden_size 768

# 仅模型（消融基线，22 s）
cd ..
.\run_batch.ps1 -FastaDir .\小样本 -SkipDiamond

# 完整流程（283 s）
.\run_batch.ps1 -FastaDir .\小样本

# 金标准核验（TP/FP/FN）
C:\Python310e\python.exe verify_reproduction.py

# 同源库覆盖度
C:\Python310e\python.exe verify_db_coverage.py
```
