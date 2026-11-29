# -*- coding: utf-8 -*-
"""
creat_ORF_fixed.py  —  deep-Sep 候选生成模块（改进版，可与原 creat_ORF.py 互换）

用法（只改一行）：
    在 prediction/main.py 第 8 行把
        from creat_ORF import *
    改成
        from creat_ORF_fixed import *
    接口 / 返回列名 / 输出文件名全部保持一致，其余代码不用动。

改进项（每项都有开关，方便和原版 A/B 对比）：

    ① FIX_STRAND_COORD     负链坐标换算回原始基因组坐标（原来是反向互补坐标系）
    ② TGA_AS_STOP_IN_ORF   False → 允许一个 ORF 内出现多个 Sec，不再被第二个 TGA 截断
    ③ START_CODONS         起始密码子扩充：+ ATT / ATC / ATA / CTG
    ③b CHECK_RBS           可选的 Shine-Dalgarno（RBS）软校验
    ④ UP_WINDOW/DOWN_WINDOW  窗口化切片，消掉 seq[:i] / seq[i+3:] 的 O(n^2) 内存复制
    ⑤ 序列统一转大写，兼容 soft-masked（小写）基因组

注意：如果要做"和论文数字严格可比"的复现，把 ② 设为 True（退回原版行为）。
"""

import os
import warnings

import pandas as pd
from Bio.Seq import Seq

# ============================ 开关区（按需修改） ============================
FIX_STRAND_COORD = True       # ① 负链坐标换算成原始基因组坐标
TGA_AS_STOP_IN_ORF = False    # ② False=允许多个 Sec；True=原版行为（TGA 即终止）
CHECK_RBS = False             # ③b 是否要求起始密码子上游 13 nt 内有 RBS 样序列
UPPERCASE_SEQ = True          # ⑤ 小写软屏蔽序列也能识别

UP_WINDOW = 3000              # ④ 上游最多回看的碱基数（=1000 aa，足够覆盖绝大多数硒蛋白）
MAX_ORF_NT = 6000             # ORF 最大长度上限（=2000 aa），防止读穿到下一个基因
MIN_ORF_NT = 0                # 最短 ORF 过滤；建议做加速时设为 90，会砍掉大量垃圾候选
FEATURE_LEN = 300             # 喂给模型的下游窗口长度（必须与模型 max_length 一致）
RBS_WINDOW = 13               # ③b 起始密码子上游检查范围
# ==========================================================================

# 起始密码子（原始方向，5'->3'）。细菌常见起始：ATG/GTG/TTG/ATT/ATC/ATA/CTG
# 起始密码子。实测：加上 EXTRA 会让 ORF 起点往前多读 1 个密码子（边界改变），
# 想和论文/原始注释严格一致时，把 EXTENDED_START_CODONS 设为 False。
_BASE_START_CODONS = ('ATG', 'GTG', 'TTG')                      # 原版只认这三个
_EXTRA_START_CODONS = ('ATT', 'ATC', 'ATA', 'CTG')              # 细菌里也存在
EXTENDED_START_CODONS = True
START_CODONS = _BASE_START_CODONS + (_EXTRA_START_CODONS if EXTENDED_START_CODONS else ())

# 原版把密码子倒着判断，所以这里直接由正方向推导，避免手工写错
_START_REV = frozenset(c[::-1] for c in START_CODONS)
_TERM_STOP_REV = frozenset(c[::-1] for c in ('TAA', 'TAG'))        # 只认 TAA/TAG 终止
_ALL_STOP_REV = frozenset(c[::-1] for c in ('TAA', 'TAG', 'TGA'))  # 三个都算终止

_TERM_STOP = ('TAA', 'TAG')
_ALL_STOP = ('TAA', 'TAG', 'TGA')


# ---------------------------- 上游 / 下游 ----------------------------

def _find_upstream(up, stop_rev_set):
    """
    从紧贴 TGA 的上游窗口里，倒着找起始密码子。
    up: 以 TGA 为右边界、长度 <= UP_WINDOW 的片段（原方向）
    stop_rev_set: 倒写形式的终止密码子集合，用来界定搜索边界
    返回: 从起始密码子开始、到 TGA 前一碱基为止的片段；找不到返回 None
    """
    if len(up) < 3:
        return None

    p1 = up[::-1]                      # 倒过来，让"往上找"变成"往后找"

    # 第一步：找最近的上游同框终止密码子，作为搜索边界
    region = p1
    for i in range(0, len(p1) - 2, 3):
        if p1[i:i + 3] in stop_rev_set:
            region = p1[:i]
            break

    # 第二步：在边界内找最靠上游的起始密码子（= 最长的 ORF）
    last = -1
    for i in range(0, len(region) - 2, 3):
        if region[i:i + 3] in _START_REV:
            last = i + 3

    if last < 0:
        return None
    return region[:last][::-1]


def _find_downstream(down, stop_set, max_len):
    """从 TGA 下游往后读，读到第一个终止密码子为止（含终止密码子）。"""
    seq = down[:max_len]
    for i in range(0, len(seq) - 2, 3):
        if seq[i:i + 3] in stop_set:
            return seq[:i + 3]
    return seq[:len(seq) // 3 * 3]     # 没读到终止就按 3 的倍数截断，保持读码框


def _has_rbs(seq, start, window=RBS_WINDOW, max_mm=1):
    """检查 start 上游 window bp 内是否存在 AGGAGG 样 Shine-Dalgarno 序列（容错 max_mm）。"""
    region = seq[max(0, start - window):start].upper()
    sd = 'AGGAGG'
    n = len(sd)
    if len(region) < n:
        return False
    for off in range(len(region) - n + 1):
        sub = region[off:off + n]
        if sum(a != b for a, b in zip(sub, sd)) <= max_mm:
            return True
    return False


# ---------------------------- 翻译 ----------------------------

def translate(orf):
    """把 ORF 翻成蛋白：末尾终止符去掉，其余 TGA 一律记作 U（硒代半胱氨酸）。"""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        aa = str(Seq(orf).translate())
    if aa.endswith('*'):
        aa = aa[:-1]
    return aa.replace('*', 'U')


# ---------------------------- 单条序列扫描 ----------------------------

def ORF_Frame(seq, sid, sign, genome_len):
    """
    在一条序列上扫出所有"合格"的 TGA 候选。
    seq: 待扫描的序列（正链传原序列，负链传反向互补序列）
    sign: '+' 或 '-'
    genome_len: 原始基因组长度，负链坐标换算时要用
    返回: [(id, genome_start, genome_end, sign, frame, orf, aa_seq, t_seq), ...]
           坐标为 1-based、闭区间，已在原始基因组坐标系下
    """
    result = []

    # ② 决定 TGA 算不算终止符
    stop_up = _ALL_STOP_REV if TGA_AS_STOP_IN_ORF else _TERM_STOP_REV
    stop_down = _ALL_STOP if TGA_AS_STOP_IN_ORF else _TERM_STOP

    for frame in (1, 2, 3):
        for i in range(frame - 1, len(seq) - 2, 3):
            if seq[i:i + 3] != 'TGA':
                continue

            # ④ 只切窗口，不再复制整条序列
            up = seq[max(0, i - UP_WINDOW):i]
            upstream = _find_upstream(up, stop_up)
            if upstream is None:
                continue

            down = seq[i + 3:i + 3 + MAX_ORF_NT]
            downstream = _find_downstream(down, stop_down, MAX_ORF_NT)

            orf = upstream + 'TGA' + downstream
            if len(orf) < MIN_ORF_NT:
                continue

            orf_start = i - len(upstream)          # 0-based, 闭
            orf_end = i + 3 + len(downstream)      # 0-based, 开

            if CHECK_RBS and not _has_rbs(seq, orf_start):
                continue

            # ① 坐标换算
            if sign == '-':
                g_start = genome_len - orf_end + 1
                g_end = genome_len - orf_start
            else:
                g_start = orf_start + 1
                g_end = orf_end

            # 模型输入：TGA 之后 300 nt（不含 TGA）
            t_seq = seq[i + 3:i + 3 + FEATURE_LEN]

            # TGA 的基因组坐标（1-based）。必须进 header：允许多 Sec 后，
            # 同一个 ORF 内的多个 TGA 会产生相同的 (start,end)，若不加 TGA 坐标，
            # header 就会重复，而 main.py 用 header 做 isin 关联 → 结果行数被放大。
            tga_g = (genome_len - (i + 3) + 1) if sign == '-' else (i + 1)

            result.append((sid, g_start, g_end, sign, frame, tga_g, orf, translate(orf), t_seq))

    return result


# ---------------------------- 输出 ----------------------------

def write_to_file(all_results, save_path):
    rows, nt_fasta_data, nr_fasta_data = [], [], []
    seen = set()

    for one_seq in all_results:
        for orf_id, orf_start, orf_end, sign, frame, tga_g, orf, aa_seq, t_seq in one_seq:
            # header 里带上 TGA 坐标，保证每个候选唯一（否则多 Sec 会造成 header 重复）
            header = f'>{orf_id}_{orf_start}_{orf_end}_tga{tga_g}_Frame:{sign}{frame}'
            key = (header, t_seq)
            if key in seen:
                continue
            seen.add(key)
            # 直接构造列，避免原版"字符串拼接后再 split"导致 t_seq 末尾带上换行符
            rows.append([header, orf, aa_seq, t_seq.strip()])
            nt_fasta_data.append(f'{header}\n{orf}\n')
            nr_fasta_data.append(f'{header}\n{aa_seq}\n')
    whole_result = pd.DataFrame(rows, columns=['header', 'nt', 'nr', 'sequence'])
    whole_result.to_csv(os.path.join(save_path, 'ORFs.csv'), index=False)

    with open(os.path.join(save_path, 'ORFs_NT.fasta'), 'w', encoding='utf-8') as f:
        f.writelines(nt_fasta_data)
    with open(os.path.join(save_path, 'ORFs_NR.fasta'), 'w', encoding='utf-8') as f:
        f.writelines(nr_fasta_data)

    return whole_result


def creat_ORF_main_func(records, save_path):
    """入口：records 是 Bio.SeqIO.parse 得到的记录列表。"""
    if not os.path.exists(save_path):
        os.makedirs(save_path)

    all_results = []
    for record in records:
        sequence = str(record.seq)
        if UPPERCASE_SEQ:                       # ⑤ soft-masked 基因组也能扫
            sequence = sequence.upper()
        sid = str(record.description).replace(' ', '_')
        genome_len = len(sequence)

        all_results.append(ORF_Frame(sequence, sid, '+', genome_len))

        rc = str(Seq(sequence).reverse_complement())
        all_results.append(ORF_Frame(rc, sid, '-', genome_len))

    return write_to_file(all_results, save_path)


# ---------------------------- 自检 ----------------------------

if __name__ == '__main__':
    # 手工构造的 15 nt 例子：ATG AAA TGA GGG TAA
    demo = 'ATGAAATGAGGGTAA'
    hits = ORF_Frame(demo, 'demo_contig', '+', len(demo))
    for h in hits:
        print('id      :', h[0])
        print('genome  :', h[1], '-', h[2], '(1-based)')
        print('frame   :', h[3], h[4])
        print('tga pos :', h[5], '(1-based)')
        print('orf     :', h[6])
        print('protein :', h[7])
        print('feature :', h[8], f'({len(h[8])} nt)')
        print('-' * 40)

    # 负链坐标换算自检
    demo_rc = str(Seq(demo).reverse_complement())
    print('revcomp =', demo_rc)
    for h in ORF_Frame(demo_rc, 'demo_contig', '-', len(demo)):
        print('neg-strand genome coords:', h[1], '-', h[2], '| tga:', h[5], '| orf:', h[6], '|', h[7])
