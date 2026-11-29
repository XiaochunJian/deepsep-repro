# -*- coding: utf-8 -*-
"""
verify_reproduction.py —— 用 test_sample.csv 的金标准核对 deep-Sep 的端到端预测

与旧版 _verify.py 的区别：旧版只遍历「预测结果」，无法发现漏检；
本脚本遍历「金标准」，输出 TP / FP / FN 完整混淆矩阵，并给出退出码。

用法：
    python verify_reproduction.py
    python verify_reproduction.py --pred <final_results.csv> --gold <test_sample.csv>

退出码：0 = TP=全部金标准 且 FP=0；1 = 存在漏检或假阳性。
"""
import argparse
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, 'deepSep-main代码')

ACC_RE = re.compile(r'([A-Z]{2,6}\d{6,}\.\d+)')
COORD_RE = re.compile(r'_(\d+)_(\d+)(?:_tga\d+)?_Frame:([+-]\d+)')


def load_gold(path):
    """从 test_sample.csv 读取正样本金标准：accession -> [(start, end, 家族)]"""
    gold = {}
    with open(path, encoding='utf-8') as f:
        for row in csv.DictReader(f):
            if str(row.get('label', '')).strip() != '1':
                continue
            parts = row['header'].split(';')
            if len(parts) < 5:
                continue
            acc = None
            for p in parts:
                m = ACC_RE.search(p)
                if m:
                    acc = m.group(1)
                    break
            if not acc:
                continue
            try:
                s, e = int(parts[-2]), int(parts[-1])
            except ValueError:
                continue
            gold.setdefault(acc, []).append((s, e, parts[0].lstrip('>')))
    return gold


def load_pred(path):
    """读取 final_results.csv：返回 [{acc, s, e, strand, frame, nU, aa_len, raw}]"""
    out = []
    if not os.path.exists(path):
        return out
    with open(path, encoding='utf-8') as f:
        for row in csv.DictReader(f):
            h = row['header']
            acc = h.lstrip('>').split('_')[0]
            m = COORD_RE.search(h)
            if not m:
                continue
            out.append({
                'acc': acc,
                's': int(m.group(1)),
                'e': int(m.group(2)),
                'strand': m.group(3),
                'nU': row['nr'].count('U'),
                'aa_len': len(row['nr']),
                'raw': h,
            })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--gold', default=os.path.join(REPO, 'test_sample.csv'))
    ap.add_argument('--pred', default=os.path.join(REPO, 'prediction', 'tmp', 'final_results.csv'))
    ap.add_argument('--out', default=os.path.join(HERE, '复现核验结果.csv'))
    args = ap.parse_args()

    gold = load_gold(args.gold)
    pred = load_pred(args.pred)

    gold_flat = [(acc, s, e, fam) for acc, v in gold.items() for (s, e, fam) in v]
    print('金标准（label=1）: %d 条，来自 %d 条 contig' % (len(gold_flat), len(gold)))
    print('本次预测        : %d 条' % len(pred))
    print()

    used = set()
    rows = []
    tp = 0
    for acc, s, e, fam in sorted(gold_flat):
        hit = None
        for i, p in enumerate(pred):
            if i in used:
                continue
            if p['acc'] == acc and p['s'] == s and p['e'] == e:
                hit = (i, p)
                break
        if hit:
            used.add(hit[0])
            tp += 1
            rows.append([acc, '%d-%d' % (s, e), '%d-%d' % (hit[1]['s'], hit[1]['e']),
                         hit[1]['strand'], fam, 'TP'])
        else:
            # 同一 contig 上有预测但坐标不符 -> 记为坐标错配（仍算 FN）
            near = [p for p in pred if p['acc'] == acc]
            note = 'FN'
            if near:
                note = 'FN(坐标不符: ' + ';'.join('%d-%d' % (p['s'], p['e']) for p in near) + ')'
            rows.append([acc, '%d-%d' % (s, e), '-', '-', fam, note])

    fp_list = [p for i, p in enumerate(pred) if i not in used]

    hdr = ['contig', '金标准', '预测', '链框', '家族', '判定']
    w = [22, 12, 12, 6, 12, 6]
    print(''.join(h.ljust(x) for h, x in zip(hdr, w)))
    print('-' * 76)
    for r in rows:
        print(''.join(str(c).ljust(x) for c, x in zip(r, w)))
    print('-' * 76)
    for p in fp_list:
        print(''.join(str(c).ljust(x) for c, x in zip(
            [p['acc'], '-', '%d-%d' % (p['s'], p['e']), p['strand'], '?', 'FP'], w)))

    print()
    print('======== 混淆矩阵 ========')
    print('  金标准总数 (P)  : %d' % len(gold_flat))
    print('  预测总数        : %d' % len(pred))
    print('  TP 命中         : %d' % tp)
    print('  FP 假阳性       : %d' % len(fp_list))
    print('  FN 漏检         : %d' % (len(gold_flat) - tp))
    rec = tp / len(gold_flat) if gold_flat else 0.0
    prec = tp / len(pred) if pred else 0.0
    print('  Recall (召回率) : %.3f' % rec)
    print('  Precision(精确率): %.3f' % prec)
    print('  F1              : %.3f' % (2 * prec * rec / (prec + rec) if prec + rec else 0.0))

    with open(args.out, 'w', newline='', encoding='utf-8-sig') as f:
        wr = csv.writer(f)
        wr.writerow(hdr)
        wr.writerows(rows)
        for p in fp_list:
            wr.writerow([p['acc'], '-', '%d-%d' % (p['s'], p['e']), p['strand'], '?', 'FP'])
    print()
    print('逐条对照已写入: %s' % args.out)

    bad = (len(fp_list) > 0) or (tp < len(gold_flat))
    print('结论: ' + ('✗ 存在偏差' if bad else '✓ 全部命中且无假阳性'))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
