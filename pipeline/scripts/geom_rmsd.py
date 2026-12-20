#!/usr/bin/env python3
"""
geom_rmsd.py -- geometric agreement between a designed model and an AF2 prediction.

For each tag:
  1. align the AF2 model onto the design model using the TARGET chain (Kabsch)
  2. measure per-residue Ca distance of the PEPTIDE chain
  3. report rms over all / without residue 1 / core 3-10, plus res1 share

No model is involved: pure numpy geometry.

Usage:
  python geom_rmsd.py --map map.tsv --af2-dir <fold_dir> --out rmsd_all.csv
  map.tsv columns (tab): tag <tab> design_pdb_path

Outputs (in the directory of --out):
  rmsd_all.csv     one row per tag
  dev_curves.tsv   per-residue deviations (for plotting)

Only numpy is required. PDB files are parsed by fixed columns, so no Biopython.
"""

import sys
import os
import glob
import argparse
import numpy as np

AA3 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}


def read_pdb_ca(path):
    """Return {chain: [(resseq, icode, resname, xyz), ...]} keeping CA atoms only."""
    data = {}
    try:
        fh = open(path, 'r', errors='ignore')
    except IOError:
        return data
    for line in fh:
        if not line.startswith('ATOM'):
            continue
        if line[12:16].strip() != 'CA':
            continue
        ch = line[21]
        try:
            resseq = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        rn = line[17:20].strip()
        data.setdefault(ch, []).append((resseq, line[26], rn, xyz))
    fh.close()
    # sort by residue number, drop duplicates
    out = {}
    for ch, lst in data.items():
        seen = set()
        clean = []
        for r in sorted(lst, key=lambda t: (t[0], t[1])):
            if r[0] in seen:
                continue
            seen.add(r[0])
            clean.append(r)
        out[ch] = clean
    return out


def split_chains(ca):
    """Return (peptide_chain, target_chain) = (fewest residues, most residues)."""
    if not ca:
        return None, None
    order = sorted(ca.keys(), key=lambda c: len(ca[c]))
    pep = order[0]
    tgt = order[-1]
    if pep == tgt:
        return pep, None
    return pep, tgt


def seq_of(rows):
    return ''.join(AA3.get(r[2], 'X') for r in rows)


def find_offset(sa, sb):
    """Smallest |b_i - a_(i+k)| over shifts k, so that b[j] ~ a[j+k]."""
    best_k, best_score = 0, -1
    la = len(sa)
    for k in range(-la + 1, la):
        score = 0
        for j in range(len(sb)):
            i = j + k
            if 0 <= i < la and sa[i] == sb[j] and sa[i] != 'X':
                score += 1
        if score > best_score:
            best_score, best_k = score, k
    return best_k, best_score


def kabsch(P, Q):
    """Rotation R minimising ||Pc @ R.T - Qc|| given centered Pc, Qc."""
    H = P.T @ Q
    try:
        U, S, Vt = np.linalg.svd(H)
    except np.linalg.LinAlgError:
        return None
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R


def pair_models(dpdb, apdb, npep):
    """Align on target, return per-residue peptide distances (or None + reason)."""
    dca = read_pdb_ca(dpdb)
    aca = read_pdb_ca(apdb)
    if not dca or not aca:
        return None, 'empty'

    dpep, dtgt = split_chains(dca)
    apep, atgt = split_chains(aca)
    if dpep is None or apep is None:
        return None, 'no_chain'
    if dtgt is None or atgt is None:
        return None, 'single_chain'

    dpep_rows = dca[dpep]
    apep_rows = aca[apep]
    if len(dpep_rows) < npep or len(apep_rows) < npep:
        return None, 'short_peptide(%d/%d)' % (len(dpep_rows), len(apep_rows))

    # ---- target: match residues by sequence offset ----
    dt_rows = dca[dtgt]
    at_rows = aca[atgt]
    k, score = find_offset(seq_of(dt_rows), seq_of(at_rows))
    if score < max(20, 0.5 * min(len(dt_rows), len(at_rows))):
        return None, 'no_seq_match(%d)' % score

    dmap = dict((r[0], r[3]) for r in dt_rows)
    P, Q = [], []
    for j, row in enumerate(at_rows):
        i = j + k
        if 0 <= i < len(dt_rows):
            rid = dt_rows[i][0]
            if rid in dmap:
                P.append(dmap[rid])
                Q.append(row[3])
    if len(P) < 30:
        return None, 'few_common_target(%d)' % len(P)

    P = np.array(P, dtype=float)
    Q = np.array(Q, dtype=float)
    Pc = P - P.mean(axis=0)
    Qc = Q - Q.mean(axis=0)
    R = kabsch(Pc, Qc)
    if R is None:
        return None, 'kabsch_failed'
    align_rms = float(np.sqrt(((Pc @ R.T - Qc) ** 2).sum(axis=1).mean()))

    # ---- peptide: move the DESIGN peptide into the AF2 frame, then compare ----
    dp = np.array([r[3] for r in dpep_rows[:npep]], dtype=float)
    ap = np.array([r[3] for r in apep_rows[:npep]], dtype=float)
    dp_rot = (dp - P.mean(axis=0)) @ R.T + Q.mean(axis=0)

    devs = np.sqrt(((dp_rot - ap) ** 2).sum(axis=1))
    return (devs, align_rms, len(P)), 'ok'


def rms(arr):
    a = np.asarray(arr, dtype=float)
    if a.size == 0:
        return float('nan')
    return float(np.sqrt((a ** 2).mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--map', required=True, help='map.tsv: tag <tab> design_pdb')
    ap.add_argument('--af2-dir', required=True, help='colabfold fold output directory')
    ap.add_argument('--out', required=True, help='output rmsd_all.csv')
    ap.add_argument('--npep', type=int, default=12)
    args = ap.parse_args()

    outdir = os.path.dirname(os.path.abspath(args.out))
    if outdir and not os.path.isdir(outdir):
        os.makedirs(outdir)

    # index AF2 pdbs by tag (filename starts with "<tag>_")
    af2_files = sorted(glob.glob(os.path.join(args.af2_dir, '**', '*unrelaxed_rank_001*.pdb'), recursive=True))
    if not af2_files:
        af2_files = sorted(glob.glob(os.path.join(args.af2_dir, '*.pdb')))
    by_tag = {}
    for f in af2_files:
        base = os.path.basename(f)
        for tag in [base.split('_unrelaxed')[0]]:
            by_tag[tag] = f
    # also allow 2-token fallback (tag may contain underscores)
    tags_in_dir = sorted(by_tag.keys(), reverse=True)

    rows = []
    fh = open(args.map, 'r', errors='ignore')
    entries = []
    for line in fh:
        line = line.replace('\ufeff', '').rstrip('\n').rstrip('\r')
        if not line or line.startswith('#'):
            continue
        parts = line.split('\t')
        if len(parts) < 2:
            continue
        entries.append((parts[0].strip(), parts[1].strip()))
    fh.close()

    curves = []
    for tag, dpdb in entries:
        af2 = by_tag.get(tag)
        if af2 is None:
            cand = [f for f in af2_files if os.path.basename(f).startswith(tag + '_')]
            af2 = cand[0] if cand else None
        if af2 is None:
            rows.append((tag, '', '', '', '', '', '', '', 'af2_missing'))
            continue
        if not os.path.isfile(dpdb):
            rows.append((tag, '', '', '', '', '', '', '', 'design_missing'))
            continue
        res, note = pair_models(dpdb, af2, args.npep)
        if res is None:
            rows.append((tag, '', '', '', '', '', '', '', note))
            continue
        devs, align_rms, ncom = res
        n = len(devs)
        sq = devs ** 2
        tot = float(sq.sum())
        r12 = rms(devs)
        r_no1 = rms(devs[1:]) if n > 2 else float('nan')
        lo = min(2, n)
        hi = min(10, n)
        r_core = rms(devs[lo:hi]) if hi > lo else float('nan')
        share = 100.0 * sq[0] / tot if tot > 0 else 0.0
        imax = int(np.argmax(devs))
        rows.append((
            tag,
            '%.2f' % r12,
            '%.2f' % r_no1,
            '%.2f' % r_core,
            '%.1f' % share,
            '%.2f' % devs[imax],
            str(imax + 1),
            '%.2f' % align_rms,
            'ok',
        ))
        curves.append((tag, devs))

    header = 'tag\trms_all12\trms_no_res1\trms_core\tres1_share_pct\tmax_dev\tmax_res\ttarget_align_rms\tnote\n'
    with open(args.out, 'w') as fh:
        fh.write(header)
        for r in rows:
            fh.write('\t'.join(r) + '\n')

    curve_path = os.path.join(outdir, 'dev_curves.tsv')
    with open(curve_path, 'w') as fh:
        fh.write('tag\t' + '\t'.join('r%d' % (i + 1) for i in range(args.npep)) + '\n')
        for tag, devs in curves:
            fh.write(tag + '\t' + '\t'.join('%.2f' % v for v in devs) + '\n')

    ok = [r for r in rows if r[8] == 'ok']
    print('geom_rmsd: %d entries, %d ok, %d failed' % (len(rows), len(ok), len(rows) - len(ok)))
    if ok:
        core = sorted(float(r[3]) for r in ok)
        print('  rms_core   min %.2f  median %.2f  max %.2f' % (core[0], core[len(core) // 2], core[-1]))
        share = sorted(float(r[4]) for r in ok)
        print('  res1_share min %.1f%%  median %.1f%%  max %.1f%%' % (share[0], share[len(share) // 2], share[-1]))
    for r in rows:
        if r[8] != 'ok':
            print('  [skip] %-12s %s' % (r[0], r[8]))
    print('written: %s' % args.out)
    print('written: %s' % curve_path)


if __name__ == '__main__':
    main()
