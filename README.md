# deep-Sep 复现（含自训练模型）· Reproduction & Verification

> **简小淳** · 广东海洋大学 食品科学与工程学院
> 📄 [完整报告 PDF](docs/repro-and-training-report.pdf)

对 [ZhangBioLab/deepSep](https://github.com/ZhangBioLab/deepSep)（mSystems 2025）的**独立复现**：
在 5 条真实 NCBI contig 上跑通「候选生成 → Transformer 推理 → DIAMOND 同源过滤」全链路，
给出金标准核验、消融实验与同源库覆盖度分析，修复了若干代码缺陷；
并在此之外**自行训练了一个基于 DNABERT 的序列分类模型**（验证集 F1 0.909 / AUROC 0.987）。

**两条主结论**

1. **端到端复现**：5 条 contig 上的 5 个预测与金标准坐标逐条一致（TP=5, FP=0, FN=0）。
2. **自训练模型**：15,000/15,000 训练、3,000/3,000 验证，第 35 轮验证准确率 **91.52%**、
   F1 **0.909**、AUROC **0.987**（验证集参与选轮，独立测试集仍待测定）。

> 本仓库**不包含**上游源码、作者模型权重，以及自训练模型的训练代码与数据划分文件。
> 详见 [NOTICE.md](NOTICE.md)。

---

## 结果速览

### 端到端复现（5 条 contig / 230,084 bp）

```
2497 个候选  →  作者模型阳性 86  →  DIAMOND 同源过滤  →  最终 5 个
TP = 5    FP = 0    FN = 0    Precision = Recall = F1 = 1.000
```

| contig | 长度 | 金标准坐标 | 本次预测 | 链/框 |
|---|---|---|---|---|
| CAINZI010000006.1 | 27,661 bp | 9703–10024 | 9703–10024 | +2 |
| CAINZI010000087.1 | 75,580 bp | 40345–40669 | 40345–40669 | −2 |
| JADFVQ010000354.1 | 2,755 bp | 2477–2755 | 2477–2755 | −3 |
| JADGBQ010000007.1 | 51,025 bp | 49273–49591 | 49273–49591 | +2 |
| JAHIND010000034.1 | 73,063 bp | 55028–55349 | 55028–55349 | +3 |

逐条对照见 [`results/verification.csv`](results/verification.csv)。
负链坐标沿用样例中反向互补序列的计数方式（与上游代码一致）。

### 自训练模型（DNABERT 3-mer + 线性二分类头）

| 数据集 | 正样本 | 负样本 | 正样本家族 | 负样本组装 |
|---|---|---|---|---|
| 训练集 | 15,000 | 15,000 | 70 | 46 |
| 验证集 | 3,000 | 3,000 | 30 | 9 |

| 轮次 | 准确率 | 精确率 | 召回率 | F1 | AUROC |
|---|---|---|---|---|---|
| 第 20 轮（验证损失最低） | 91.43% | 97.84% | 84.73% | 0.908 | 0.985 |
| 第 35 轮（早停） | **91.52%** | **98.33%** | 84.47% | **0.909** | **0.987** |

- 正样本：BSepDB 标注的 Sec 位点对应 TGA，取其下游最多 300 nt
- 负样本：NCBI RefSeq 注释编码区的终止 TGA，取下游 300 nt（候选池 50,000 条）
- 采样：家族内打乱、按家族轮流取样，最大训练家族占正样本 5.27%（791/15,000）
- 隔离：训练/验证的正样本家族不重叠，负样本组装无交叉，无完全相同输入序列
- 训练：RTX 5070 Ti、AdamW、batch 64、初始学习率 1e-6；第 20 轮后连续 15 轮未改善，第 35 轮早停

**该结果的两条已知局限（报告中已写明）**

1. **验证集参与了选轮与早停**，因此上述指标偏乐观，独立测试集上的性能尚未测定。
2. 验证集中有 **1,707 条正样本短于 300 nt**，而负样本全为 300 nt，模型可能利用长度差异。

### 消融：同源过滤的贡献

| 流程 | 阳性数 |
|---|---|
| 仅模型（跳过 DIAMOND） | 86 |
| 模型 + 同源过滤 | **5** |

→ 同源过滤剔除 **81/86 = 94.2%** 的模型阳性。

### 同源库覆盖度（独立证据）

用作者补充材料 `supp_DataS1`（20 个测试物种、**298 条已知硒蛋白**）反查 `db.dmnd`：

| best-hit 同一性 | 命中占比 |
|---|---|
| ≥30% | **95.6%**（285/298） |
| ≥90% | 9.1%（27/298） |
| =100% | **3.7%**（11/298） |

中位同一性 66.6%，13 条完全无命中。解读：远缘同源信号充足（过滤器有依据），
而测试物种几乎未被原样收录（**无明显数据泄漏**）。

---

## 复现过程中发现的 4 个问题

| # | 位置 | 问题 | 影响 |
|---|---|---|---|
| 1 | `prediction/homology.py` `analysis()` | 用 `pd.read_csv` 读回 qseqid，而 NCBI contig 描述**含逗号** | ID 被截断 → `isin` 永不匹配 → **`final_results.csv` 永远为空且不报错** |
| 2 | `test_sample.csv` 坐标约定 | 负链坐标是**反向互补坐标系**，不是基因组坐标 | 与上游代码同源，但用户拿结果定位负链基因会指错位置 |
| 3 | `prediction/main.py` | `batch_size=1024` 写死 | 6 GB 显存下峰值 10.4 GB，**慢 9 倍**（6.3 → 57.8 ms/条） |
| 4 | `prediction/creat_ORF.py` | 把 TGA 当终止符；起始密码子仅 ATG/GTG/TTG | 含 2 个 Sec 的蛋白被截断（合成数据实测：多 Sec 候选 0 条） |

问题 1 最严重：不修则程序"看起来成功"，最终结果却是空文件——任何使用 NCBI MAG 序列的人都会踩到。
另有 7 处硬编码/兼容性问题（作者个人 Linux 路径、`../model` 相对路径、`threads=160`、`ori_ORF` 缺列、
`position_ids` 不兼容等），一并包含在补丁中。

---

## 快速开始（复现部分）

```bash
# 1) 克隆上游（本仓库不含源码）
git clone https://github.com/ZhangBioLab/deepSep.git
cd deepSep

# 2) 应用修复补丁
git apply -p1 ../deepsep-repro/patches/deepsep-runtime-fixes.patch

# 3) 下载模型权重与 DIAMOND 库（2.05 GB，见上游 README 的 Google Drive 链接）
#    放置为 deepSep/model/{tokenizer,checkpoint-11007,best_checkpoint.pth.tar,diamond/db.dmnd}

# 4) 下载 5 条金标准 contig
python ../deepsep-repro/scripts/fetch_contigs.py --out ../contigs

# 5) 运行（PowerShell）
pwsh ../deepsep-repro/scripts/run_batch.ps1 -FastaDir ../contigs -SkipDiamond   # 仅模型，约 22 s
pwsh ../deepsep-repro/scripts/run_batch.ps1 -FastaDir ../contigs                # 完整流程，约 283 s

# 6) 金标准核验
python ../deepsep-repro/scripts/verify_reproduction.py
```

环境：Python 3.10.11 / torch 2.0.1+cu118 / transformers 4.29.2 / biopython 1.81 / DIAMOND 2.1.8。
完整环境搭建与排错见 [`docs/environment.md`](docs/environment.md)。

> 自训练模型的训练代码、`processed/split_summary.json` 与 `model_output/`（`training_config.json`、`history.csv`）
> **未包含在本仓库**；其数据构造、划分方式与逐轮指标已在 [报告 PDF](docs/repro-and-training-report.pdf) 第 2 页完整记录，可来信索取原始文件。

---

## 目录结构

```
├── docs/
│   ├── repro-and-training-report.pdf  完整报告（复现 + 自训练模型，2 页）
│   ├── reproduction-report.md         复现部分详细报告
│   ├── checklist.md                   8 阶段可勾选清单 + 验收标准
│   └── environment.md                 环境搭建过程与 5 类排错
├── patches/
│   └── deepsep-runtime-fixes.patch   3 个文件、+53/-14，已验证可干净应用
├── scripts/
│   ├── fetch_contigs.py         按 accession 从 NCBI 取回 5 条 contig
│   ├── verify_reproduction.py   金标准核验（TP/FP/FN，含漏检检测）
│   ├── verify_db_coverage.py    298 条已知硒蛋白的同源库覆盖度
│   ├── run_batch.ps1            多 FASTA 合并成一次运行（省 DIAMOND 固定开销）
│   ├── run_deepsep.ps1          单文件运行 / 环境体检
│   ├── check_env.py             24 项环境体检
│   └── creat_ORF_fixed.py       改进版候选生成（负链坐标、多 Sec、窗口切片）
└── results/
    ├── final_results_5contigs.csv   完整流程输出（5 条）
    ├── model_only_86.csv            仅模型基线（86 条）
    ├── verification.csv             逐条核验
    └── dbcoverage_summary.csv       298 条覆盖明细
```

---

## 与上游的关系

- 上游仓库**没有 LICENSE 文件**，因此本仓库不转载其源码，只以 **diff 补丁** 形式提供修复。
- 模型权重与 `db.dmnd` 版权归原作者，未包含在本仓库，需从上游 README 的链接获取。
- 测试序列为 NCBI 公开数据，通过 `fetch_contigs.py` 按 accession 获取，不提交到仓库。
- 自训练模型的数据来源为 BSepDB 与 NCBI RefSeq，其标注与序列版权归各自数据库所有。

## 引用

```
Zhang Y, et al. deep-Sep: a deep learning-based method for fast and accurate
prediction of selenoprotein genes in bacteria. mSystems, 2025.
doi:10.1128/msystems.01258-24
```
