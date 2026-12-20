#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Physical scoring for cyclic peptide designs (PyRosetta, CPU).

Computes interface metrics with Rosetta InterfaceAnalyzerMover and writes one
TSV row per structure, plus a few distribution statistics at the end.

Usage
-----
    python calc_metrics.py <input_dir_or_glob> <out.tsv> [--limit N]

Examples
--------
    python calc_metrics.py in/ out/metrics.tsv
    python calc_metrics.py "final/structures/*.pdb" out/metrics.tsv
    python calc_metrics.py in/ out/test.tsv --limit 5

Output columns
--------------
file                input file name
peptide             peptide chain id (the chain with the fewest residues)
chain_ids           all chain ids found in the file
n_res               peptide length
ring_CN             distance between the first N and the last C of the peptide
                    (a closed ring is ~1.33 A; >3 A means the ring opened)
dG_separated        interface dG after separating the partners, kcal/mol
                    (more negative = tighter; use for RANKING only)
dG_centroid         centroid-mode dG, an independent cross-check
dSASA_int           SASA buried at the interface, A^2 (larger = more contact)
nres_interface      number of interface residues
dhbond_unsat        change in unsatisfied H-bond donors/acceptors on binding
                    (lower / more negative = better satisfied interface)
packstat            interface packing statistic, 0-1 (higher = better packed)
complex_sasa        SASA of the whole complex, A^2
note                IAM_failed / ring_open / empty

Important limitation
--------------------
SAP (spatial aggregation propensity) and CMS (contact molecular surface) are
NOT available in PyRosetta 2024.39: neither 'sap' nor
'contact_molecular_surface' exists as a score term in that build.  dSASA_int
is therefore reported as a coarse stand-in for interface contact, and the two
missing metrics must be declared as not computed in any write-up.

Do NOT compare dG_separated against published thresholds such as
ddG < -30 / -40 / -50 kcal/mol.  The supplementary material of the reference
paper does not state the exact ddG protocol, so the absolute values are not on
the same scale.  Use this table for ranking, which is also how the reference
paper used ddG internally.
"""

import argparse
import glob
import math
import os
import sys
import time

NAN = float('nan')

INIT_FLAGS = '-beta_nov16 -mute all -ex1 -ex2 -ignore_unrecognized_res'


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------

def safe(fn):
    """Call fn(), return NAN on any exception."""
    try:
        return fn()
    except Exception:
        return NAN


def pick(obj, *names, **kw):
    """Try several method names, return the first that works.

    Different PyRosetta builds expose different attribute names for the same
    quantity, so every accessor is looked up defensively.
    """
    default = kw.get('default', NAN)
    for name in names:
        fn = getattr(obj, name, None)
        if fn is None:
            continue
        try:
            return fn()
        except Exception:
            continue
    return default


def fmt(value):
    if value is None:
        return ''
    if isinstance(value, float):
        if math.isnan(value):
            return 'nan'
        return '%.3f' % value
    return str(value)


# --------------------------------------------------------------------------
# PDB parsing (fixed columns, no external dependency)
# --------------------------------------------------------------------------

def parse_chains(path):
    """Return {chain_id: number_of_residues} for ATOM records only."""
    chain_res = {}
    with open(path, 'r', errors='ignore') as fh:
        for line in fh:
            if not line.startswith('ATOM'):
                continue
            chain = line[21]
            key = (line[22:26], line[26])
            chain_res.setdefault(chain, set()).add(key)
    return dict((c, len(v)) for c, v in chain_res.items())


def pick_peptide(chains):
    """The peptide is the chain with the fewest residues."""
    if not chains:
        return None
    return sorted(chains.items(), key=lambda kv: (kv[1], kv[0]))[0][0]


def ring_gap(path, peptide):
    """Distance between the first residue N and the last residue C."""
    residues = {}
    with open(path, 'r', errors='ignore') as fh:
        for line in fh:
            if not line.startswith('ATOM'):
                continue
            if line[21] != peptide:
                continue
            key = (line[22:26], line[26])
            name = line[12:16].strip()
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            residues.setdefault(key, {})[name] = xyz
    keys = sorted(residues.keys())
    if not keys:
        return NAN
    first = residues[keys[0]]
    last = residues[keys[-1]]
    if 'N' not in first or 'C' not in last:
        return NAN
    a = first['N']
    b = last['C']
    return math.sqrt(sum((a[i] - b[i]) ** 2 for i in range(3)))


def peptide_sequence(path, peptide):
    """One-letter sequence of the given chain, from ATOM records."""
    three2one = {
        'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
        'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
        'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
        'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
    }
    order = []
    seen = {}
    with open(path, 'r', errors='ignore') as fh:
        for line in fh:
            if not line.startswith('ATOM'):
                continue
            if line[21] != peptide:
                continue
            key = (line[22:26], line[26])
            if key in seen:
                continue
            seen[key] = line[17:20].strip()
            order.append(key)
    return ''.join(three2one.get(seen[k], 'X') for k in order)


# --------------------------------------------------------------------------
# Rosetta scoring
# --------------------------------------------------------------------------

def make_mover(pyrosetta, peptide, others):
    from pyrosetta.rosetta.protocols.analysis import InterfaceAnalyzerMover
    iam = InterfaceAnalyzerMover('%s_%s' % (peptide, ''.join(others)))
    iam.set_pack_separated(True)
    iam.set_compute_interface_sc(True)
    return iam


def one_pose(pyrosetta, iam, path, chains, peptide, seq):
    pose = pyrosetta.pose_from_file(path)
    iam.apply(pose)

    row = {}
    row['dG_separated'] = pick(iam, 'get_interface_dG', 'get_interface_dg')
    row['dG_centroid'] = pick(iam, 'get_centroid_dG')
    row['dSASA_int'] = pick(iam, 'get_interface_delta_sasa', 'get_interface_sasa')
    row['nres_interface'] = pick(
        iam, 'get_num_interface_residues', 'get_num_interface_residues_interface', default=NAN)
    row['dhbond_unsat'] = pick(
        iam, 'get_interface_delta_hbond_unsat', 'get_interface_delta_unsat_hbonds')
    row['packstat'] = pick(iam, 'get_interface_packstat')
    row['complex_sasa'] = pick(iam, 'get_complexed_sasa')
    row['seq'] = seq
    return row


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------

COLUMNS = [
    'file', 'peptide', 'chain_ids', 'n_res', 'seq', 'ring_CN',
    'dG_separated', 'dG_centroid', 'dSASA_int', 'nres_interface',
    'dhbond_unsat', 'packstat', 'complex_sasa', 'note',
]


def collect_inputs(spec):
    if os.path.isdir(spec):
        files = sorted(glob.glob(os.path.join(spec, '*.pdb')))
    else:
        files = sorted(glob.glob(spec))
    return [f for f in files if os.path.isfile(f)]


def main():
    ap = argparse.ArgumentParser(description='Rosetta interface metrics for designs')
    ap.add_argument('inputs', help='directory of .pdb files, or a quoted glob')
    ap.add_argument('out', help='output TSV path')
    ap.add_argument('--limit', type=int, default=0, help='only process the first N files')
    args = ap.parse_args()

    files = collect_inputs(args.inputs)
    if not files:
        sys.stderr.write('No input files matched: %s\n' % args.inputs)
        return 2
    if args.limit and args.limit > 0:
        files = files[:args.limit]

    import pyrosetta
    pyrosetta.init(INIT_FLAGS)

    print('PyRosetta   : %s' % pyrosetta.version())
    print('scorefunction: beta_nov16')
    print('files       : %d' % len(files))
    print('')
    sys.stdout.flush()

    out_dir = os.path.dirname(os.path.abspath(args.out))
    if out_dir and not os.path.isdir(out_dir):
        os.makedirs(out_dir)

    started = time.time()
    rows = []
    ok = 0
    failed = 0

    for idx, path in enumerate(files, 1):
        name = os.path.basename(path)
        try:
            chains = parse_chains(path)
            if not chains:
                raise RuntimeError('no ATOM records')
            peptide = pick_peptide(chains)
            others = [c for c in sorted(chains) if c != peptide]
            ring = ring_gap(path, peptide)
            seq = peptide_sequence(path, peptide)

            iam = make_mover(pyrosetta, peptide, others)
            row = one_pose(pyrosetta, iam, path, chains, peptide, seq)

            note = ''
            if isinstance(row['dG_separated'], float) and math.isnan(row['dG_separated']):
                note = 'IAM_failed'
            if not math.isnan(ring) and ring > 3.0:
                note = (note + ';ring_open').lstrip(';')

            record = {
                'file': name,
                'peptide': peptide,
                'chain_ids': ''.join(sorted(chains)),
                'n_res': chains[peptide],
                'seq': seq,
                'ring_CN': ring,
                'dG_separated': row['dG_separated'],
                'dG_centroid': row['dG_centroid'],
                'dSASA_int': row['dSASA_int'],
                'nres_interface': row['nres_interface'],
                'dhbond_unsat': row['dhbond_unsat'],
                'packstat': row['packstat'],
                'complex_sasa': row['complex_sasa'],
                'note': note,
            }
            rows.append(record)
            ok += 1
            print('[%d/%d] %-52s %s  dG=%s' % (
                idx, len(files), name[:52], seq, fmt(record['dG_separated'])))
        except Exception as exc:
            failed += 1
            rows.append(dict((c, '') for c in COLUMNS))
            rows[-1]['file'] = name
            rows[-1]['note'] = 'ERROR:%s' % str(exc)[:60]
            print('[%d/%d] %-52s FAILED %s' % (idx, len(files), name[:52], exc))
        sys.stdout.flush()

    with open(args.out, 'w') as fh:
        fh.write('\t'.join(COLUMNS) + '\n')
        for r in rows:
            fh.write('\t'.join(fmt(r.get(c, '')) for c in COLUMNS) + '\n')

    elapsed = time.time() - started
    print('')
    print('rows written    : %d  (ok %d, failed %d)' % (len(rows), ok, failed))
    print('elapsed         : %.1f s  (%.2f s per structure)' % (
        elapsed, elapsed / max(1, len(rows))))

    vals = [r['dG_separated'] for r in rows
            if isinstance(r['dG_separated'], float) and not math.isnan(r['dG_separated'])]
    if vals:
        vals.sort()
        print('dG_separated    : min %.2f  median %.2f  max %.2f kcal/mol' % (
            vals[0], vals[len(vals) // 2], vals[-1]))
        print('  (more negative = tighter; use for RANKING only,')
        print('   do NOT compare to published thresholds)')
    rings = [r['ring_CN'] for r in rows
             if isinstance(r['ring_CN'], float) and not math.isnan(r['ring_CN'])]
    if rings:
        rings.sort()
        print('ring C-N        : min %.3f  max %.3f A  (>3 A means opened)' % (
            rings[0], rings[-1]))
    print('table           : %s' % os.path.abspath(args.out))
    return 0


if __name__ == '__main__':
    sys.exit(main())
