# -*- coding: utf-8 -*-
"""
fetch_contigs.py —— 从 NCBI 取回复现用的 5 条金标准 contig

测试序列为 NCBI 公开数据，本仓库不提交 FASTA，只提交 accession 清单
（data/contigs.txt），用本脚本按需下载，保证可复现且不违反数据分发惯例。

用法：
    python fetch_contigs.py                 # 下载到 ./contigs/
    python fetch_contigs.py --out ../contigs --verify

依赖：仅标准库 urllib（无需 biopython）
"""
import argparse
import os
import sys
import time
import urllib.request

EFETCH = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
          '?db=nuccore&id={acc}&rettype=fasta&retmode=text')

# accession, 期望长度
TARGETS = [
    ('CAINZI010000006.1', 27661),
    ('CAINZI010000087.1', 75580),
    ('JADFVQ010000354.1', 2755),
    ('JADGBQ010000007.1', 51025),
    ('JAHIND010000034.1', 73063),
]


def fetch(acc, out_path, retries=3):
    url = EFETCH.format(acc=acc)
    for i in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                data = r.read().decode('ascii', errors='replace')
            if not data.startswith('>'):
                raise ValueError('返回内容不是 FASTA')
            with open(out_path, 'w', encoding='ascii') as f:
                f.write(data if data.endswith('\n') else data + '\n')
            return data
        except Exception as e:
            if i == retries - 1:
                raise
            print('    重试 %d/%d: %s' % (i + 1, retries, e))
            time.sleep(3)


def seq_len(path):
    with open(path, encoding='ascii', errors='replace') as f:
        return sum(len(line.strip()) for line in f if not line.startswith('>'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', default='contigs', help='输出目录（默认 ./contigs）')
    ap.add_argument('--verify', action='store_true', help='校验长度与预期一致')
    ap.add_argument('--force', action='store_true', help='已存在也重新下载')
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    total = 0
    bad = 0
    for acc, expect in TARGETS:
        path = os.path.join(args.out, acc + '.fasta')
        if os.path.exists(path) and not args.force:
            n = seq_len(path)
            print('{:<22} 已存在  {:>9,} bp'.format(acc, n))
        else:
            print('{:<22} 下载中...'.format(acc), end='', flush=True)
            fetch(acc, path)
            n = seq_len(path)
            print('\r{:<22} {:>9,} bp'.format(acc, n))
        total += n
        if args.verify and n != expect:
            print('    [!] 长度与预期不符：期望 %d，实际 %d' % (expect, n))
            bad += 1

    print('-' * 40)
    print('共 %d 条，合计 %s bp' % (len(TARGETS), format(total, ',')))
    if args.verify:
        print('长度校验：%s' % ('全部一致' if bad == 0 else '%d 条不一致' % bad))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
