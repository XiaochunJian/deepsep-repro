# deep-Sep 本地复现与验证 · Reproduction & Verification

对 [ZhangBioLab/deepSep](https://github.com/ZhangBioLab/deepSep)（mSystems 2025）的**独立复现**：在 5 条真实 NCBI contig 上跑通「候选生成 → Transformer 推理 → DIAMOND 同源过滤」全链路，并给出金标准核验、消融实验、同源库覆盖度分析与若干代码缺陷的修复。

**结果：5/5 精确命中金标准，假阳性 0、漏检 0（Precision = Recall = F1 = 1.000）。**

> 本仓库**不包含**上游源码与模型权重，只提供我自己的脚本、分析、结果和一份可应用的最小修复补丁。详见 [NOTICE.md](NOTICE.md)。

---

## 结果速览

### 端到端（5 条 contig / 230,084 bp）

```
2497 个候选  →  模型阳性 86  →  DIAMOND 同源过滤  →  最终 5 个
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

### 模型层（`test.py`，n=10：5 正 5 负）

sensitivity / specificity / accuracy / MCC / AUC / precision / recall / F1 / AUPRC **全部 1.000**，混淆矩阵 TN=5 FP=0 FN=0 TP=5。
样本量小，仅用于确认权重与推理正确，不代表论文性能。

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
| ≥30% | **95.6%** |
| ≥90% | 9.1% |
| =100% | **3.7%** |

中位同一性 66.6%，13 条完全无命中。解读：远缘同源信号充足（过滤器有依据），而测试物种几乎未被原样收录（**无明显数据泄漏**）。

---

## 复现过程中发现的 4 个问题

| # | 位置 | 问题 | 影响 |
|---|---|---|---|
| 1 | `prediction/homology.py` `analysis()` | 用 `pd.read_csv` 读回 qseqid，而 NCBI contig 描述**含逗号** | ID 被截断 → `isin` 永不匹配 → **`final_results.csv` 永远为空且不报错** |
| 2 | `test_sample.csv` 坐标约定 | 负链坐标是**反向互补坐标系**，不是基因组坐标 | 与上游代码同源，但用户拿结果定位负链基因会指错位置 |
| 3 | `prediction/main.py` | `batch_size=1024` 写死 | 6 GB 显存下峰值 10.4 GB，**慢 9 倍**（6.3 → 57.8 ms/条） |
| 4 | `prediction/creat_ORF.py` | 把 TGA 当终止符；起始密码子仅 ATG/GTG/TTG | 含 2 个 Sec 的蛋白被截断（合成数据实测：多 Sec 候选 0 条） |

问题 1 最严重：不修则程序"看起来成功"，最终结果却是空文件——任何使用 NCBI MAG 序列的人都会踩到。
另有 7 处硬编码/兼容性问题（作者个人 Linux 路径、`../model` 相对路径、`threads=160`、`ori_ORF` 缺列、`position_ids` 不兼容等），一并包含在补丁中。

---

## 快速开始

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

---

## 目录结构

```
├── docs/
│   ├── reproduction-report.md   完整报告（结果、消融、覆盖度、代码问题）
│   ├── checklist.md             8 阶段可勾选清单 + 验收标准
│   └── environment.md           环境搭建过程与 5 类排错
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

## 引用

```
Zhang Y, et al. deep-Sep: a deep learning-based method for fast and accurate
prediction of selenoprotein genes in bacteria. mSystems, 2025.
doi:10.1128/msystems.01258-24
```
