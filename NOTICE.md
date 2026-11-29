# NOTICE · 归属与授权说明

## 1. 本仓库包含什么

本项目是 **独立复现**（independent reproduction），包含：

- 我编写的脚本（`scripts/`，除特别注明外均为原创）
- 我整理的文档与实验记录（`docs/`）
- 我运行产生的实验结果（`results/`）
- 一份**最小修复补丁**（`patches/deepsep-runtime-fixes.patch`，3 个文件，+53/−14）

## 2. 本仓库不包含什么

| 内容 | 归属 | 说明 |
|---|---|---|
| deep-Sep 源码 | © ZhangBioLab 及论文作者 | 上游仓库**未提供 LICENSE 文件**，默认保留所有权利，故本仓库不转载源码 |
| 模型权重（`tokenizer`、`checkpoint-11007`、`best_checkpoint.pth.tar`） | © 原作者 | 共约 670 MB，需从上游 README 提供的 Google Drive 链接获取 |
| 同源比对库 `db.dmnd` | © 原作者 | 1.38 GB，同上 |
| `supp_DataS1` 等补充材料 | © 原作者 / 期刊 | 未随仓库分发，使用者需自行从论文补充材料获取 |
| 测试序列（5 条 contig） | NCBI 公开数据 | 通过 `scripts/fetch_contigs.py` 按 accession 下载，不提交到仓库 |

## 3. 补丁的性质

`patches/deepsep-runtime-fixes.patch` 是对上游源码的**最小差分修改**，用于：

1. 修正使 `final_results.csv` 恒为空的 ID 解析缺陷；
2. 将硬编码的个人路径改为可配置；
3. 修正与新版 transformers 的权重加载兼容性。

提供形式为 diff（而非完整文件），目的是便于上游审阅与合并，不构成对上游源码的再分发。若上游作者对本补丁有任何异议，请联系我，我会立即移除该文件。

**本补丁已通过验证**：在 `git clone` 的上游 main 分支上 `git apply -p1` 可干净应用，应用后 3 个文件内容与我的测试版本逐字节一致。

## 4. 使用限制

- 本仓库的脚本与文档采用 MIT 许可（见 [LICENSE](LICENSE)）。
- 复现结果（`results/`）仅供学术交流。
- 若要用于论文或正式发表，请引用原论文，并遵守上游仓库的使用条件。

## 5. 联系

如发现结论有误或希望讨论，欢迎开 Issue。
