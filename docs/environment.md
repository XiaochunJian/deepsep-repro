# deep-Sep 复现环境说明与已验证结果

> 生成时间：本次会话 · 机器：Windows + RTX 3060 Laptop
> 结论：**环境已装好，端到端流程已跑通，并复现出与仓库自带标准答案完全一致的预测结果。**

---

## 一、为什么不直接用这台机器原来装好的 Python

排查后有三道坎，最后走的是"绿色版 Python"方案：

| 遇到的问题 | 具体现象 | 结论 |
|---|---|---|
| 系统 Python 太新 | `C:\Python312\python.exe` 是 3.12.3 | torch 2.0.1 / numpy 1.24.3 没有 cp312 轮子，装不上 |
| conda 是 32 位 | `conda info` → `platform: win-32`，Python 3.9.12 | torch **没有 32 位版本**，这条路彻底不通 |
| 官方安装器失败 | `python-3.10.11-amd64.exe /quiet` 返回 **1603**，日志 `Error 0x80070643: Failed to execute MSI package` | 系统的 Windows Installer 异常，无法装 MSI |

**最终方案**：解压官方的 **embeddable（绿色版）Python 3.10.11 64 位** 到 `C:\Python310e`，手工启用 `site` 并装 pip。不碰 MSI，不需要管理员权限。

> 附带一个坑：embeddable 发行版带 `python310._pth` 文件，它会让 Python **不再自动把脚本所在目录加入 `sys.path`**，导致 `import metrics`、`from creat_ORF import *` 全部失败。已把项目两个目录写进 `_pth` 解决。
> 文件：`C:\Python310e\python310._pth`

---

## 二、已安装清单

| 组件 | 版本 | 位置 |
|---|---|---|
| Python | **3.10.11 (64-bit)** | `C:\Python310e\python.exe` |
| torch | **2.0.1+cu118**（`cuda.is_available() == True`） | 同上环境 |
| transformers | 4.29.2（tokenizers 0.13.3） | 同上 |
| numpy / pandas | 1.24.3 / 1.5.3 | 同上 |
| biopython / scikit-learn / tqdm | 1.81 / 1.3.2 / 4.65.0 | 同上 |
| DIAMOND | **2.1.8** | `C:\tools\diamond2118\diamond.exe` |
| gdown | 最新（用于从 Google Drive 拉权重） | 同上环境 |
| 模型权重 | **2.05 GB** | `deepSep-main代码\model\` |

模型目录结构（已就位）：

```
deepSep-main代码\model\
├── tokenizer\                     tokenizer.json / config / special_tokens_map
├── checkpoint-11007\              config.json + pytorch_model.bin(130 MB) + optimizer.pt(260 MB)
├── best_checkpoint.pth.tar        390.7 MB  ← 微调权重，没有替代品
└── diamond\db.dmnd                1318 MB   ← 同源库，没有替代品
```

> 权重是用 `gdown --folder <README 里的 Drive 链接>` 直接下的，**drive.google.com 在这台机器上可达**，不需要代理。

---

## 三、代码改了 9 处（都是硬编码/兼容性问题，不是算法问题）

| # | 文件 | 原状 | 改动 | 不改会怎样 |
|---|---|---|---|---|
| 1 | `prediction/homology.py` | `db_path = '/home/xiaoyao/data1/.../db.dmnd'`（作者自己的 Linux 路径） | 改成仓库内相对路径，可用环境变量 `DEEPSEP_DIAMOND_DB` 覆盖 | 必崩 |
| 2 | `prediction/main.py` | `'../model/tokenizer'` 等相对路径 | 改为基于脚本位置的绝对路径 | 必须在 `prediction/` 下运行，否则崩 |
| 3 | `prediction/main.py` | `prefix_location = './tmp'` | 改为 `prediction/tmp`（与工作目录无关） | 结果散落到 cwd |
| 4 | `prediction/main.py` | `threads=160` 写死 | 新增 `-threads`（默认 8） | 小机器上开 160 线程 |
| 5 | `test.py` | `df['ori_ORF']` | 缺列时回退到 `header` | 用仓库自带 `test_sample.csv` 必报 KeyError |
| 6 | `test.py` / `main.py` | `load_state_dict(...)` 严格模式 | 改 `strict=False` + 打印差异 | 报 `Missing key(s): bert.embeddings.position_ids`（权重是更新版 transformers 存的，`position_ids` 是常量 buffer） |
| 7 | **`prediction/homology.py`** | `pd.read_csv(preliminary_result.csv)` | **改为按行读取** | ⚠️ **最严重**：NCBI contig 描述里带逗号，`read_csv` 会把 qseqid 在逗号处截断 → 最终 `isin` 永远匹配不上 → `final_results.csv` **永远是空文件** |
| 8 | `prediction/main.py` | `from creat_ORF import *` | 由环境变量 `DEEPSEP_FIXED_ORF=1` 切到改进版 | （新增能力，见下） |
| 9 | `C:\Python310e\python310._pth` | — | 加入项目根目录与 `prediction` 目录 | 所有 `import` 崩 |
| 10 | **`prediction/main.py` / `test.py`** | `batch_size=1024` 写死 | 改为可配置，默认 **128** | ⚠️ **性能陷阱**：6 GB 显存下 1024 会超卖到 10.4 GB，速度慢 **9 倍**（详见第八节） |
| 11 | `prediction/main.py` | 无 | 新增 `DEEPSEP_SKIP_DIAMOND=1`：跳过同源过滤，只输出模型阳性 | （小规模复现用） |

第 7 条是**原作者没遇到、但换任何 NCBI MAG 都会踩**的 bug。不修的话程序"看起来成功"，最终结果却是空的。

---

## 四、验证证据（全部为本机实测）

### 1) 单元测试：模型与指标

```
python test.py -k 3 -max_length 300 -test_df test_sample.csv \
  -tokenizer model/tokenizer -pretrained_model model/checkpoint-11007 \
  -finetuned_model model -output_path test_output -hidden_size 768

→ test_loss: 0.001, test_acc: 1.000     （10 条样本，6 正 4 负，全部判对）
```

### 2) 候选生成模块 A/B（`prediction/try_orf.py`）

| 指标 | 原版 `creat_ORF` | 改进版 `creat_ORF_fixed` |
|---|---|---|
| 候选数（20 kb 合成基因组） | 289 | 467 |
| 含 ≥2 个 U（多 Sec） | **0** | **245** |
| 负链坐标可还原 | **0 / 137** | **227 / 227** |
| 耗时 | 0.08 s | 0.03 s |

- 「多 Sec = 0」实证了原版把 TGA 当终止符、含两个 Sec 的蛋白被截断；
- 「负链 0/137 可还原」实证了原版负链坐标是反向互补坐标系、**100% 错位**；
- 加速来自把 `seq[:i]` / `seq[i+3:]` 的整串复制改成窗口切片（O(n²) → O(n·W)）。

### 3) 端到端复现：命中仓库自带的标准答案

用 `test_sample.csv` 第 1 行的 contig（`JAHIND010000034.1`，73,063 bp，答案 `55028;55349`）跑完整流程：

```
518 个候选  →  模型判阳性 16 个  →  DIAMOND 命中 3 个 query / 226 HSP  →  最终 1 个
final_results.csv:
  >JAHIND010000034.1_..._whole_genome_sequence_55028_55349_Frame:+3
```

**坐标 55028–55349 与 `test_sample.csv` 给的答案完全一致。** 端到端耗时 102.8 s（其中 DIAMOND 加载 1.38 GB 库约 86 s）。

### 4) 改进版候选生成的 A/B（同一条 contig）

| 引擎 | 模型阳性数 | DIAMOND | 最终候选 |
|---|---|---|---|
| 原版 | 3 | 3 queries / 226 HSPs | `55028_55349`（= 标准答案） |
| 改进版（默认） | 18 | 18 queries / 1725 HSPs | `55026_55349`（起点早 3 bp） |
| 改进版（`EXTENDED_START_CODONS=False`） | — | — | `55029_55349`（1-based）= `55028`（0-based）✅ |

结论：**扩充起始密码子会改变基因边界**。所以 `creat_ORF_fixed.py` 里留了开关，做严格复现时关掉它。

### 5) 环境体检

```
python check_env.py  →  24 / 24 checks passed
```

---

## 五、怎么用

```powershell
# 1) 体检（随时）
.\run_deepsep.ps1 -Check

# 2) 预测（原版算法，严格复现用这个）
.\run_deepsep.ps1 -Fasta G:\研究生进组\real_test.fasta

# 3) 预测（改进版：多 Sec 不截断、负链坐标正确、速度更快）
.\run_deepsep.ps1 -Fasta xxx.fasta -FixedORF

# 4) 全新旧候选生成对比（不需要模型和 DIAMOND）
cd G:\研究生进组\deepSep-main代码\prediction
C:\Python310e\python.exe try_orf.py your_genome.fasta
```

直接调 Python 时用完整路径 `C:\Python310e\python.exe`（**不要用 `python`**，那是系统的 3.12）。

产出都在 `deepSep-main代码\prediction\tmp\`：

```
tmp\
├── ORFs\ORFs.csv                 候选（header 里含坐标）
├── dl_result.csv                 模型对每个候选的打分
├── homology\diamond_input.fasta  送进 DIAMOND 的蛋白
├── homology\diamond_pred_result.txt
├── homology\preliminary_result.csv   同源过滤后保留的
└── final_results.csv             ★ 最终答案
```

---

## 六、还没做的（下一步）

| 目标 | 现状 | 需要什么 |
|---|---|---|
| 论文级指标复现（Table/Fig 的数字） | ❌ 未做 | 仓库只给了 **10 条**示例，`test_sample.csv` 不是论文完整测试集；要去论文补充材料/Zenodo 找全量数据 |
| 微调复现（`model_train_val.py`） | ❌ 未做 | 需要训练集 + 10 epoch；本机 3060 可行但要几小时 |
| 同源过滤的贡献量化 | 🟡 可做 | 关掉 DIAMOND 那一步，统计假阳性上升多少（很好的"进组聊天素材"） |
| 性能 | 🟡 已改善 | 73 kb 约 100 s，其中 86 s 是固定开销；大基因组主要耗在 DIAMOND |

---

## 七、新增文件索引

| 文件 | 用途 |
|---|---|
| `run_deepsep.ps1` | 一键预测 / 体检 |
| `run_batch.ps1` | **小规模批量复现**：多 FASTA 合并成一次运行，可 `-SkipDiamond` |
| `check_env.py` | 环境体检（24 项） |
| `deepSep-main代码\prediction\creat_ORF_fixed.py` | 改进版候选生成（6 项改进 + 开关） |
| `deepSep-main代码\prediction\try_orf.py` | 新旧候选生成对比 + 负链坐标校验 |
| `results_original_orf.csv` / `results_fixed_orf.csv` | A/B 最终结果 |
| `dl_result_original_orf.csv` / `dl_result_fixed_orf.csv` | A/B 模型打分 |
| `real_test.fasta` | 验证用 contig（对应 test_sample.csv 第一行） |
| `小样本\` | 3 条 contig（73 kb / 51 kb / 2.7 kb）组成的测试集 |

---

## 八、算力有限时怎么做（重要）

### 实测耗时结构（3 条 contig 共 126,843 bp → 1313 个候选）

| 阶段 | 耗时 | 说明 |
|---|---|---|
| 候选生成（原版 ORF） | 0.5 s | 完全不是瓶颈 |
| k-mer + tokenize | 0.4 s | |
| **模型推理（batch=1024）** | **51.8 s** | ❌ 显存超卖，慢 9 倍 |
| **模型推理（batch=128）** | **8.2 s** | ✅ 正确设置 |
| DIAMOND（闸门开销） | **约 90 s** | 加载 1.38 GB 库，**每次运行都要付** |

### batch_size 实测（RTX 3060 Laptop 6 GB）

| batch_size | 每条耗时 | 1313 条总耗时 | 显存峰值 |
|---|---|---|---|
| 32 | 7.5 ms | 9.9 s | 0.5 GB |
| **64 / 128** | **6.3 ms** | **8.2 s** | 0.8 / 1.4 GB |
| 256 | 7.4 ms | 9.7 s | 2.7 GB |
| 512 | 62.3 ms | 81.8 s | 5.3 GB |
| 1024（原代码） | 57.8 ms | 75.9 s | **10.4 GB（超显存）** |

→ 结论：**原代码的 1024 在 6 GB 显卡上是灾难**，改 128 后整批从 82.9 s 降到 **17.5 s**（结果完全一致：33 条阳性）。

### 三条可用路线

| 路线 | 做什么 | 耗时 | 需要 GPU/DIAMOND |
|---|---|---|---|
| **A. 只做模型层** | `-SkipDiamond`，几百到几千候选全跑模型 | **17.5 s / 1313 条** | 不需要 DIAMOND |
| **B. 小规模端到端** | 3–5 条 contig 合并成**一次**运行 | 约 110 s（90 s 是 DIAMOND 固定开销） | 需要 DIAMOND |
| **C. 论文指标复现** | 需要完整测试集 | — | 暂缓 |

### 关键技巧：批量合并，别拆开跑

DIAMOND 每次调用都要重新加载 1.38 GB 库（约 90 s，实测与磁盘速度、`-b` 参数都无关）。
跑 5 条 contig 分 5 次 = **450 s**；合并成 1 次 = **110 s**。`run_batch.ps1` 自动完成合并。

```powershell
.\run_batch.ps1 -FastaDir G:\研究生进组\小样本 -SkipDiamond   # 仅模型，17 s
.\run_batch.ps1 -FastaDir G:\研究生进组\小样本                # 完整流程，约 110 s
```

### 其它省时间的开关

| 开关 | 作用 | 代价 |
|---|---|---|
| `-batch_size 128` | 已设为默认 | 无 |
| `-threads 4` | DIAMOND 线程降到 4 | 略慢 |
| `-SkipDiamond` | 跳过同源过滤 | 假阳性会上升（可用作消融实验） |
| `creat_ORF_fixed.py` 里 `MIN_ORF_NT = 90` | 砍掉 <30 aa 的短候选，候选数常减半 | 与论文不完全可比 |
| `-FixedORF` | 窗口切片，ORF 生成快 2–3 倍 | 边界会变化，见第四节 4) |
| `setup_env.ps1` | 最早的安装脚本（已被实际流程取代，留作参考） |
