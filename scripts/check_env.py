# -*- coding: utf-8 -*-
"""
check_env.py - environment self-check for deep-Sep reproduction

USAGE
    python check_env.py

Exit code 0 = ready for the ORF stage (creat_ORF).
Some failures (model weights, diamond) are expected before you download them.
"""

import importlib
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = []


def add(ok, label, hint=''):
    RESULTS.append((ok, label, hint))
    print('[%s] %s' % ('OK  ' if ok else 'FAIL', label))
    if hint and not ok:
        print('       -> %s' % hint)


def info(label):
    print('[ -- ] %s' % label)


print('=' * 52)
print('  deep-Sep environment check')
print('  python %s' % sys.version.split()[0])
print('=' * 52)

# ---------------------------------------------------------------- 1. packages
print('\n-- python packages')
MODULES = [
    ('Bio', 'biopython'),
    ('numpy', 'numpy'),
    ('pandas', 'pandas'),
    ('tqdm', 'tqdm'),
    ('transformers', 'transformers'),
    ('sklearn', 'scikit-learn'),
    ('torch', 'torch'),
]
for mod, pkg in MODULES:
    try:
        m = importlib.import_module(mod)
        v = getattr(m, '__version__', '?')
        add(True, '%-14s %s' % (pkg, v))
    except Exception as e:
        add(False, '%-14s MISSING (%s)' % (pkg, type(e).__name__),
            'pip install %s -i https://pypi.tuna.tsinghua.edu.cn/simple' % pkg)

try:
    import torch
    if torch.cuda.is_available():
        add(True, 'torch.cuda  available (%s)' % torch.cuda.get_device_name(0))
    else:
        info('torch.cuda  not available - CPU build is fine for quick tests')
except Exception:
    pass

# ---------------------------------------------------------------- 2. repo
print('\n-- repository files')
REPO = None
for cand in ('deepSep-main代码', 'deepSep-main', 'deepSep', 'deepSep-main代码'):
    p = os.path.join(HERE, cand)
    if os.path.isdir(p):
        REPO = p
        break
add(REPO is not None, 'repo folder: %s' % REPO,
    'put check_env.py in the same parent folder as the cloned deepSep repo')

REQUIRED = [
    'test.py',
    'metrics.py',
    'requirements.txt',
    'test_sample.csv',
    'prediction/creat_ORF.py',
    'prediction/main.py',
    'prediction/homology.py',
    'prediction/data_loader.py',
    'prediction/utils.py',
]
if REPO:
    for rel in REQUIRED:
        add(os.path.exists(os.path.join(REPO, rel)), '  %s' % rel,
            'file missing - re-download the repository')

# ---------------------------------------------------------------- 3. model dir
print('\n-- model files (from the Google Drive link in README)')
MODEL_ITEMS = [
    ('model/tokenizer', 'dir'),
    ('model/checkpoint-11007', 'dir'),
    ('model/best_checkpoint.pth.tar', 'file'),
    ('model/diamond/db.dmnd', 'file'),
]
if REPO:
    for rel, kind in MODEL_ITEMS:
        p = os.path.join(REPO, rel)
        ok = os.path.isdir(p) if kind == 'dir' else os.path.isfile(p)
        add(ok, '  %s' % rel,
            'download it and place it at %s' % p)

# ---------------------------------------------------------------- 4. diamond
print('\n-- external tools')
_CANDIDATES = [
    os.environ.get('DEEPSEP_DIAMOND', ''),
    r'C:\tools\diamond2118\diamond.exe',
    r'C:\tools\diamond\diamond.exe',
]
diamond_path = shutil.which('diamond')
if not diamond_path:
    for c in _CANDIDATES:
        if c and os.path.isfile(c):
            diamond_path = c
            break
add(diamond_path is not None, 'diamond: %s' % (diamond_path or 'NOT FOUND'),
    'install DIAMOND and pass it via -diamond_program_path')

# ---------------------------------------------------------------- 5. smoke test
print('\n-- smoke test')
fixed = os.path.join(REPO or '', 'prediction', 'creat_ORF_fixed.py')
if REPO and os.path.isfile(fixed):
    sys.path.insert(0, os.path.join(REPO, 'prediction'))
    try:
        import creat_ORF_fixed as f
        hits = f.ORF_Frame('ATGAAATGAGGGTAA', 'demo', '+', 15)
        ok = (len(hits) == 1 and hits[0][1] == 1 and hits[0][2] == 15
              and hits[0][6] == 'MKUG')
        add(ok, 'creat_ORF_fixed: 15 nt demo -> %s' % (
            hits[0][6] if hits else 'no hit'),
            'expected protein MKUG with coords 1-15')
    except Exception as e:
        add(False, 'creat_ORF_fixed: %s: %s' % (type(e).__name__, e),
            'needs biopython + pandas installed')
else:
    info('creat_ORF_fixed.py not found - skipped (optional)')

# ---------------------------------------------------------------- summary
passed = sum(1 for r in RESULTS if r[0])
total = len(RESULTS)
print('\n' + '=' * 52)
print('  %d / %d checks passed' % (passed, total))
failed = [r for r in RESULTS if not r[0]]
if failed:
    print('  remaining issues (%d):' % len(failed))
    for _, label, hint in failed:
        print('   - %s' % label.strip())
        if hint:
            print('     %s' % hint)
else:
    print('  everything looks good.')
print('=' * 52)

sys.exit(0 if not failed else 1)
