# -*- coding: utf-8 -*-
"""
verify_db_coverage.py —— 用论文补充材料里的「已知硒蛋白序列」反向验证同源库 db.dmnd

数据来源：文献/补充材料/deep-Sep/supp_DataS1_known_selenoprotein_seqs.txt
         （论文 20 个测试物种中的全部已知硒蛋白，298 条蛋白序列，U = 硒代半胱氨酸）

逻辑：如果 db.dmnd 确实是论文所用的同源库，那么把不含 U 的已知硒蛋白当查询去比对，
      应该能为绝大多数序列找到pident 很高的自身（或近缘）命中。

用法：
    python verify_db_coverage.py                # 全量 298 条
    python verify_db_coverage.py --limit 50     # 只测前 50 条（快速验证）

产出：dbcoverage_query.fasta / dbcoverage.txt / dbcoverage_summary.csv
"""
import argparse
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, 'deepSep-main代码')
DATAS1 = os.path.join(HERE, '文献', '补充材料', 'deep-Sep', 'supp_DataS1_known_selenoprotein_seqs.txt')
DIAMOND = r'C:\tools\diamond2118\diamond.exe'
DB = os.path.join(REPO, 'model', 'diamond', 'db.dmnd')


def parse_datas1(path):
    """返回 [(organism, protein, seq)]，序列中的 U 保留（写入查询时再换成 X）"""
    recs = []
    org = '?'
    name = None
    buf = []
    with open(path, encoding='utf-8', errors='replace') as f:
        for raw in f:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('##'):
                continue
            if line.startswith('#'):
                org = line.lstrip('# ').strip()
                continue
            if line.startswith('>'):
                if name and buf:
                    recs.append((org, name, ''.join(buf)))
                name = line[1:].strip()
                buf = []
                continue
            buf.append(line)
    if name and buf:
        recs.append((org, name, ''.join(buf)))
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--limit', type=int, default=0, help='只取前 N 条（0=全部）')
    ap.add_argument('--pident', type=float, default=90.0, help='判定命中的最低 pident')
    ap.add_argument('--threads', type=int, default=4)
    args = ap.parse_args()

    if not os.path.exists(DATAS1):
        print('[X] 找不到补充材料: %s' % DATAS1)
        return 2
    if not os.path.exists(DIAMOND):
        print('[X] 找不到 DIAMOND: %s' % DIAMOND)
        return 2
    if not os.path.exists(DB):
        print('[X] 找不到同源库: %s' % DB)
        return 2

    recs = parse_datas1(DATAS1)
    if args.limit:
        recs = recs[:args.limit]
    orgs = sorted({r[0] for r in recs})
    print('DataS1 解析: %d 条蛋白序列，来自 %d 个物种' % (len(recs), len(orgs)))
    lens = [len(r[2]) for r in recs]
    print('序列长度: 最短 %d aa，中位 %d aa，最长 %d aa' % (min(lens), sorted(lens)[len(lens) // 2], max(lens)))
    print()

    qpath = os.path.join(HERE, 'dbcoverage_query.fasta')
    with open(qpath, 'w', encoding='utf-8') as f:
        for i, (org, name, seq) in enumerate(recs):
            # DIAMOND 不接受 U（硒代半胱氨酸），换成 X（未知残基）
            clean = re.sub(r'[^ACDEFGHIKLMNPQRSTVWYX]', 'X', seq.upper().replace('U', 'X'))
            f.write('>q%d|%s|%s\n%s\n' % (i, org.replace(' ', '_'), name.replace(' ', '_'), clean))
    print('查询文件: %s (%d 条)' % (qpath, len(recs)))

    out = os.path.join(HERE, 'dbcoverage.txt')
    cmd = [DIAMOND, 'blastp', '--db', DB, '-q', qpath, '--out', out,
           '--outfmt', '6', 'qseqid', 'pident', 'length', 'evalue',
           '--threads', str(args.threads), '--id', '30', '-e', '1e-5',
           '--max-target-seqs', '1', '--quiet']
    print('运行 DIAMOND（加载 1.38 GB 库需要约 90 秒）...')
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        print('[X] DIAMOND 失败: %s' % (r.stderr[-500:] or r.returncode))
        return 1

    best = {}
    with open(out, encoding='utf-8', errors='replace') as f:
        for line in f:
            c = line.rstrip('\n').split('\t')
            if len(c) < 2:
                continue
            q, pident = c[0], float(c[1])
            if q not in best or pident > best[q]:
                best[q] = pident

    hit, miss = [], []
    for i, (org, name, seq) in enumerate(recs):
        q = 'q%d|%s|%s' % (i, org.replace(' ', '_'), name.replace(' ', '_'))
        p = best.get(q)
        (hit if (p is not None and p >= args.pident) else miss).append((org, name, p))

    total = len(recs)
    print()
    print('======== 同源库覆盖度 ========')
    print('  已知硒蛋白序列      : %d' % total)
    print('  命中 (pident >= %.0f%%): %d' % (args.pident, len(hit)))
    print('  未命中/偏低         : %d' % len(miss))
    print('  覆盖率              : %.1f%%' % (100.0 * len(hit) / total if total else 0))
    print()

    # 多阈值分布：同源过滤真正依赖的是远缘同源（--id 20），
    # 而"是否原样泄漏进库"要看高同一性端。
    vals = [best[q] for q in best]
    print('======== best-hit pident 分布（判断"库覆盖"与"数据泄漏"）========')
    print('  %-10s %6s %8s' % ('阈值', '条数', '占比'))
    for t in (30, 40, 50, 60, 70, 80, 90, 95, 99, 100):
        n = sum(1 for v in vals if v >= t)
        print('  %-10s %6d %7.1f%%' % ('>= %d%%' % t, n, 100.0 * n / total if total else 0))
    if vals:
        vals_sorted = sorted(vals)
        print('  中位 %.1f%%  最大 %.1f%%  完全无命中 %d 条'
              % (vals_sorted[len(vals_sorted) // 2], max(vals), total - len(vals)))
    print('  解读：高阈值(>=90%)占比低 → 测试物种序列未被原样收录进同源库；')
    print('        低阈值(>=30%)占比高 → 远缘同源信号充足，同源过滤有依据。')
    print()

    per_org = {}
    for org, name, p in hit + miss:
        d = per_org.setdefault(org, {'hit': 0, 'all': 0})
        d['all'] += 1
        if (org, name, p) in hit:
            d['hit'] += 1
    print('按物种：')
    for org in sorted(per_org):
        d = per_org[org]
        print('  %-52s %3d/%-3d' % (org[:52], d['hit'], d['all']))

    if miss:
        print()
        print('未命中清单（前 20 条）：')
        for org, name, p in miss[:20]:
            print('  %-40s %-28s pident=%s' % (org[:40], name[:28], p))

    summ = os.path.join(HERE, 'dbcoverage_summary.csv')
    import csv as _csv
    with open(summ, 'w', newline='', encoding='utf-8-sig') as f:
        wr = _csv.writer(f)
        wr.writerow(['organism', 'protein', 'best_pident', 'verdict'])
        for org, name, p in hit:
            wr.writerow([org, name, p, 'HIT'])
        for org, name, p in miss:
            wr.writerow([org, name, p if p is not None else '', 'MISS'])
    print()
    print('明细: %s' % summ)
    return 0


if __name__ == '__main__':
    sys.exit(main())
