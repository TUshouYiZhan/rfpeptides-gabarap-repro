#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
final_report.py -- merge AF2 confidence, geometric agreement and Rosetta energy
into one candidate table plus a human readable evaluation sheet.

Usage:
  python final_report.py --af2 af2_summary.tsv --geom rmsd_all.csv \
                         --map map.tsv --out-dir 10_final

Inputs
  --af2       af2_report.py output. Recognised columns (aliases ok):
              name|sample, iptm|ipTM, pep|pepLD, ipae_n|iPAE_n|iPAE归一,
              ptm|pTM, plddt|pLDDT, dG, size
  --geom      geom_rmsd.py output (rmsd_all.csv)
  --map       map.tsv: tag <tab> design_pdb <tab> peptide_sequence  (seq used here)
  --clusters  optional clusters.tsv (not required; dG/size come from --af2 if present)

Outputs (in --out-dir)
  final_candidates.tsv   every candidate, all metrics, grade
  candidates.fa          sequences that PASS
  打分评价.md             per-candidate narrative evaluation

Criteria (edit TH below to change)
  ipTM >= 0.70  and  pepLD >= 80  and  iPAE_n <= 0.25  and  rms_core <= 2.0
"""

import os
import re
import sys
import argparse

try:
    sys.stdout.reconfigure(encoding='utf-8', errors='replace')
except Exception:
    pass


TH = dict(iptm=0.70, pepld=80.0, ipae=0.25, rmsc=2.0)

ALIAS = {
    'iptm': ['iptm', 'ipTM'],
    'pepld': ['pep', 'pepLD', 'pep_lddt'],
    'ipae': ['ipae_n', 'iPAE_n', 'iPAE归一', 'ipae_norm'],
    'ptm': ['ptm', 'pTM'],
    'plddt': ['plddt', 'pLDDT'],
    'dg': ['dG', 'dg'],
    'size': ['size', 'n_members'],
    'name': ['name', 'sample', 'tag'],
}


def read_tsv(path):
    rows = []
    if not path or not os.path.isfile(path):
        return rows
    fh = open(path, 'r', errors='ignore')
    header = None
    for line in fh:
        line = line.replace('\ufeff', '').rstrip('\n').rstrip('\r')
        if not line:
            continue
        parts = line.split('\t')
        if header is None:
            header = [p.strip() for p in parts]
            continue
        rows.append(dict(zip(header, [p.strip() for p in parts])))
    fh.close()
    return rows


def gv(d, key):
    """get value with alias support"""
    for k in ALIAS.get(key, [key]):
        if k in d and str(d[k]).strip() != '':
            return str(d[k]).strip()
    return ''


def fnum(d, key, default=None):
    v = gv(d, key)
    if v == '':
        return default
    try:
        return float(v)
    except ValueError:
        return default


def rank_of(values, target, higher_better):
    vals = [v for v in values if v is not None]
    if target is None or not vals:
        return None
    better = sum(1 for v in vals if (v > target if higher_better else v < target))
    return better + 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--af2', required=True)
    ap.add_argument('--geom', required=True)
    ap.add_argument('--map', default='')
    ap.add_argument('--clusters', default='')
    ap.add_argument('--out-dir', required=True)
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)

    af2 = read_tsv(args.af2)
    geom = read_tsv(args.geom)

    # tag -> sequence from map.tsv (tag, design_pdb, seq)
    cmap = {}
    if args.map and os.path.isfile(args.map):
        fh = open(args.map, 'r', errors='ignore')
        for line in fh:
            line = line.replace('\ufeff', '').rstrip('\n').rstrip('\r')
            if not line or line.startswith('#'):
                continue
            c = line.split('\t')
            if len(c) >= 3:
                cmap[c[0].strip()] = c[2].strip()
        fh.close()

    geom_by_tag = {}
    for r in geom:
        if r.get('note', '') == 'ok':
            geom_by_tag[r.get('tag', '').strip()] = r

    rows = []
    for r in af2:
        name = gv(r, 'name')
        if not name:
            continue
        tag = name.split('_')[0]
        g = geom_by_tag.get(tag, {})

        dg = fnum(r, 'dg')
        if dg is None:
            m = re.search(r'dG(-?\d+(?:\.\d+)?)', name)
            if m:
                dg = float(m.group(1))
        size = fnum(r, 'size')
        if size is None:
            m = re.search(r'_n(\d+)$', name)
            if m:
                size = float(m.group(1))

        rows.append(dict(
            tag=tag, name=name, seq=cmap.get(tag, ''),
            dG=dg, size=size,
            iptm=fnum(r, 'iptm'), pepld=fnum(r, 'pepld'), ipae=fnum(r, 'ipae'),
            ptm=fnum(r, 'ptm'), plddt=fnum(r, 'plddt'),
            rmsc=fnum(g, 'rms_core'), r12=fnum(g, 'rms_all12'),
            share=fnum(g, 'res1_share_pct'),
            maxdev=fnum(g, 'max_dev'), maxres=g.get('max_res', ''),
        ))

    all_iptm = [r['iptm'] for r in rows]
    all_pepld = [r['pepld'] for r in rows]
    all_ipae = [r['ipae'] for r in rows]
    all_rmsc = [r['rmsc'] for r in rows]
    all_dg = [r['dG'] for r in rows]

    for r in rows:
        r['r_iptm'] = rank_of(all_iptm, r['iptm'], True)
        r['r_pepld'] = rank_of(all_pepld, r['pepld'], True)
        r['r_ipae'] = rank_of(all_ipae, r['ipae'], False)
        r['r_rmsc'] = rank_of(all_rmsc, r['rmsc'], False)
        r['r_dg'] = rank_of(all_dg, r['dG'], False)

        n = 0
        passed = []
        if r['iptm'] is not None and r['iptm'] >= TH['iptm']:
            n += 1
            passed.append('ipTM')
        if r['pepld'] is not None and r['pepld'] >= TH['pepld']:
            n += 1
            passed.append('pepLD')
        if r['ipae'] is not None and r['ipae'] <= TH['ipae']:
            n += 1
            passed.append('iPAE')
        if r['rmsc'] is not None and r['rmsc'] <= TH['rmsc']:
            n += 1
            passed.append('rms')
        r['npass'] = n
        r['passed'] = '+'.join(passed) if passed else '-'
        r['verdict'] = 'PASS' if n == 4 else ''

        if n == 4:
            r['grade'] = 'A'
        elif n == 3 and (r['rmsc'] or 999) <= 3.0:
            r['grade'] = 'B'
        elif n >= 2:
            r['grade'] = 'C'
        else:
            r['grade'] = 'D'

    gorder = {'A': 0, 'B': 1, 'C': 2, 'D': 3}
    rows.sort(key=lambda r: (gorder[r['grade']],
                             r['rmsc'] if r['rmsc'] is not None else 999))

    # ---------- final_candidates.tsv ----------
    out1 = os.path.join(args.out_dir, 'final_candidates.tsv')
    cols = ['tag', 'seq', 'dG', 'ipTM', 'pepLD', 'iPAE_n', 'rms_core', 'rms_all12',
            'res1_share', 'max_dev', 'max_res', 'cluster_n',
            'rank_dG', 'rank_ipTM', 'rank_pepLD', 'rank_iPAE', 'rank_rms',
            'passed', 'grade', 'verdict']

    def fmt(v, n=2):
        if v is None:
            return ''
        if isinstance(v, float):
            return ('%.*f' % (n, v))
        return str(v)

    with open(out1, 'w', encoding='utf-8') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            vals = [r['tag'], r['seq'], fmt(r['dG']), fmt(r['iptm'], 3), fmt(r['pepld'], 2),
                    fmt(r['ipae'], 4), fmt(r['rmsc']), fmt(r['r12']), fmt(r['share'], 1),
                    fmt(r['maxdev']), str(r['maxres'] or ''), fmt(r['size'], 0),
                    str(r['r_dg'] or ''), str(r['r_iptm'] or ''), str(r['r_pepld'] or ''),
                    str(r['r_ipae'] or ''), str(r['r_rmsc'] or ''), r['passed'], r['grade'], r['verdict']]
            fh.write('\t'.join(vals) + '\n')

    # ---------- candidates.fa ----------
    out2 = os.path.join(args.out_dir, 'candidates.fa')
    npass = 0
    with open(out2, 'w', encoding='utf-8') as fh:
        for r in rows:
            if r['verdict'] == 'PASS' and r['seq']:
                npass += 1
                fh.write('>%s|dG=%s|ipTM=%.3f|pepLD=%.1f|iPAE=%.3f|rms_core=%.2f\n%s\n'
                         % (r['tag'], fmt(r['dG']), r['iptm'] or 0, r['pepld'] or 0,
                            r['ipae'] or 0, r['rmsc'] or 0, r['seq']))

    # ---------- markdown ----------
    out3 = os.path.join(args.out_dir, '打分评价.md')
    with open(out3, 'w', encoding='utf-8') as fh:
        w = fh.write
        w('# 候选打分评价\n\n')
        w('候选规模：%d 条（聚类代表）\n\n' % len(rows))
        w('判据：`ipTM >= %.2f` 且 `肽段 pLDDT >= %.0f` 且 `iPAE 归一 <= %.2f` 且 `肽链核心 Cα rmsd <= %.1f Å`\n\n'
          % (TH['iptm'], TH['pepld'], TH['ipae'], TH['rmsc']))
        w('几何 rmsd 定义为：以靶点链 Cα 做 Kabsch 叠合后，肽链各残基 Cα 的欧氏距离；'
          '核心 rmsd 取残基 3–10，`末端占比` 为首残基误差占全部平方误差的百分比。\n\n')

        w('## 一、总体\n\n')
        w('| 级别 | 含义 | 条数 |\n|---|---|---|\n')
        for g, desc in [('A', '四项全过，直接列为最终候选'),
                        ('B', '三项过且几何优，列为次选'),
                        ('C', '两项过，仅记录'),
                        ('D', '一项或零项，淘汰')]:
            w('| %s | %s | %d |\n' % (g, desc, sum(1 for r in rows if r['grade'] == g)))
        w('\n**通过全部四项的序列：%d 条。**\n\n' % npass)

        if rows:
            b = rows[0]
            w('## 二、最佳候选\n\n')
            w('**%s**  `%s`\n\n' % (b['tag'], b['seq'] or '（序列缺失）'))
            w('| 指标 | 值 | 排名/%d | 判据 |\n|---|---|---|---|\n' % len(rows))
            w('| ddG | %s kcal/mol | %s | 越负越好 |\n' % (fmt(b['dG']), b['r_dg']))
            w('| ipTM | %.3f | %s | ≥ %.2f |\n' % (b['iptm'] or 0, b['r_iptm'], TH['iptm']))
            w('| 肽段 pLDDT | %.1f | %s | ≥ %.0f |\n' % (b['pepld'] or 0, b['r_pepld'], TH['pepld']))
            w('| iPAE 归一 | %.3f | %s | ≤ %.2f |\n' % (b['ipae'] or 0, b['r_ipae'], TH['ipae']))
            w('| 核心 rmsd | %.2f Å | %s | ≤ %.1f |\n' % (b['rmsc'] or 0, b['r_rmsc'], TH['rmsc']))
            w('| 全段 rmsd | %.2f Å | — | 参考 |\n' % (b['r12'] or 0))
            w('| 末端占比 | %.1f%% | — | 越高越说明差异来自末端假象 |\n\n' % (b['share'] or 0))

        w('## 三、逐条评价\n\n')
        for r in rows:
            w('### %s · `%s` · %s 级（通过 %s）\n\n' % (r['tag'], r['seq'] or '（序列缺失）', r['grade'], r['passed']))
            w('| 指标 | 值 | 排名/%d | 判据 | 结论 |\n|---|---|---|---|---|\n' % len(rows))
            w('| ddG | %s | %s | 越负越好 | %s |\n'
              % (fmt(r['dG']), r['r_dg'],
                 '优' if (r['dG'] or 0) < -25 else ('可' if (r['dG'] or 0) < -20 else '弱')))
            w('| ipTM | %.3f | %s | ≥ %.2f | %s |\n'
              % (r['iptm'] or 0, r['r_iptm'], TH['iptm'],
                 '过' if (r['iptm'] or 0) >= TH['iptm'] else '**未过**'))
            w('| 肽段 pLDDT | %.1f | %s | ≥ %.0f | %s |\n'
              % (r['pepld'] or 0, r['r_pepld'], TH['pepld'],
                 '过' if (r['pepld'] or 0) >= TH['pepld'] else '**未过**'))
            w('| iPAE 归一 | %.3f | %s | ≤ %.2f | %s |\n'
              % (r['ipae'] or 0, r['r_ipae'], TH['ipae'],
                 '过' if (r['ipae'] or 0) <= TH['ipae'] else '**未过**'))
            w('| 核心 rmsd | %.2f Å | %s | ≤ %.1f | %s |\n'
              % (r['rmsc'] or 0, r['r_rmsc'], TH['rmsc'],
                 '过' if (r['rmsc'] or 0) <= TH['rmsc'] else '**未过**'))
            w('\n**评价**：%s\n\n---\n\n' % comment_for(r))

    print('final_report: %d candidates, %d PASS' % (len(rows), npass))
    for g in ['A', 'B', 'C', 'D']:
        print('  grade %s : %d' % (g, sum(1 for r in rows if r['grade'] == g)))
    if rows:
        b = rows[0]
        print('  top      : %s %s dG=%s ipTM=%.3f pepLD=%.1f iPAE=%.3f rms_core=%.2f'
              % (b['tag'], b['seq'], fmt(b['dG']), b['iptm'] or 0,
                 b['pepld'] or 0, b['ipae'] or 0, b['rmsc'] or 0))
    print('written: %s' % out1)
    print('written: %s' % out2)
    print('written: %s' % out3)


def comment_for(r):
    parts = []
    if r['verdict'] == 'PASS':
        parts.append('四项判据全部通过，是本轮筛选中可直接列为最终候选的序列。')
    else:
        miss = []
        if (r['iptm'] or 0) < TH['iptm']:
            miss.append('界面置信度不足（ipTM %.3f < %.2f）' % (r['iptm'] or 0, TH['iptm']))
        if (r['pepld'] or 0) < TH['pepld']:
            miss.append('肽段自身折不出来（pLDDT %.1f < %.0f）' % (r['pepld'] or 0, TH['pepld']))
        if (r['ipae'] or 0) > TH['ipae']:
            miss.append('肽相对靶点的位置不确定（iPAE %.3f > %.2f）' % (r['ipae'] or 0, TH['ipae']))
        if (r['rmsc'] or 999) > TH['rmsc']:
            miss.append('与设计构象差距大（核心 %.2f Å > %.1f Å）' % (r['rmsc'] or 0, TH['rmsc']))
        parts.append('未通过：' + '；'.join(miss) + '。')

    if r['share'] is not None and r['share'] > 40:
        parts.append('该条偏差有 %.0f%% 集中在首残基，主要是线性肽表示把环拆开造成的假象；'
                     '扣除后残基 3–10 的实际偏差为 %.2f Å，是几何一致性最好的一批。'
                     % (r['share'], r['rmsc'] or 0))
    elif r['share'] is not None and r['share'] < 10:
        parts.append('偏差在肽链上分布均匀（首残基仅占 %.0f%%），属真实结构分歧而非末端假象。'
                     % r['share'])

    if (r['iptm'] or 0) >= 0.85 and (r['rmsc'] or 0) > 5:
        parts.append('**反例价值**：ipTM 很高但与设计几何相差 %.1f Å，说明 AF2 确信的"复合物形成"'
                     '并非我们设计的那个构象——这是"高置信度不等于设计正确"的直接证据。'
                     % (r['rmsc'] or 0))

    if (r['dG'] or 0) < -30 and (r['rmsc'] or 999) > 5:
        parts.append('ddG 极好而几何很差，提示 Rosetta 力场可能低估了这类界面的构象代价。')

    return ''.join(parts)


if __name__ == '__main__':
    main()
