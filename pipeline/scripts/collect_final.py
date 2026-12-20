#!/usr/bin/env python
"""
collect_final.py  <run_dir> <final_dir>

Builds the final report of a pipeline run.

Layout produced by pipeline.sh, per round directory
<run_dir>/NN_roundK/:

    mpnnin/<base>.pdb                  backbone handed to ProteinMPNN
    mpnnout/<base>/<base>_b0_d0.fa     MPNN design (header has confidence)
    mpnnout/<base>/<base>_b0_d0.cif
    relaxin/<base>_b0_d0.pdb
    relaxout/<base>_b0_d0_relaxed.pdb  FastRelax output  <-- what we want

Outputs in <final_dir>:
    summary.tsv      one row per design
    sequences.fa     peptide sequences only
    structures/      copies of the relaxed complexes

Changes in v2 (2026-12-07)
---------------------------
1. We now iterate over  mpnnout/<base>/  instead of globbing  **/*_relaxed.pdb.
   Reason: conv_batch copies the previous round's  *_relaxed.pdb  into
   mpnnin/ keeping its suffix, so a recursive glob reported every structure
   twice (once from mpnnin/, once from relaxout/).  That doubled the table
   and mixed sidechain-stripped copies (about 1060 atoms) with real relax
   output (about 2120 atoms).
2. The .fa file is looked up inside the matching mpnnout/<base>/ directory
   rather than by basename glob, so the accumulated round suffixes
   ( _relaxed_b0_d0_relaxed_b0_d0 ) no longer prevent the match.  This is
   what made the confidence / recovery columns come out empty before.
3. Empty values are written as an empty field instead of '-', and a design
   whose ring is open gets note=ring_open.

Pure standard library, ASCII only (the server also has a python 2.7 binary
on PATH; a stray non-ASCII byte would break py_compile there).
"""

import glob
import os
import re
import shutil
import sys

AA3 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}

HEADER = [
    'target', 'round', 'backbone', 'design', 'peptide', 'n_res',
    'ring_CN_A', 'atoms_total', 'confidence', 'recovery', 'note', 'path',
]


def read_pdb(path):
    """Return {chain: [ [resnum, icode, resname, {atomname: (x,y,z)}], ...]}.

    Residues are grouped in file order; a new group starts whenever the
    (resnum, icode, resname) triple changes.
    """
    chains = {}
    with open(path, 'r', errors='ignore') as fh:
        for line in fh:
            if not (line.startswith('ATOM  ') or line.startswith('HETATM')):
                continue
            try:
                resnum = int(line[22:26])
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            atom = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21:22]
            icode = line[26:27]
            lst = chains.setdefault(chain, [])
            if (not lst) or lst[-1][0] != resnum or lst[-1][1] != icode \
                    or lst[-1][2] != resname:
                lst.append([resnum, icode, resname, {}])
            if atom not in lst[-1][3]:
                lst[-1][3][atom] = (x, y, z)
    return chains


def dist3(a, b):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2) ** 0.5


def fa_meta(fa_path):
    """confidence / recovery from the MPNN fasta header, or (None, None)."""
    try:
        with open(fa_path, 'r', errors='ignore') as fh:
            head = fh.readline().strip()
    except OSError:
        return None, None
    conf = rec = None
    m = re.search(r'confidence\s*=\s*([-+0-9.eE]+)', head)
    if m:
        conf = m.group(1)
    m = re.search(r'(?:sequence_)?recovery\s*=\s*([-+0-9.eE]+)', head)
    if m:
        rec = m.group(1)
    return conf, rec


def first_fa(mpnnout_dir):
    hits = sorted(glob.glob(os.path.join(mpnnout_dir, '*.fa')))
    return hits[0] if hits else None


def relaxed_of(relaxout_dir, base):
    """All relaxed pdbs that belong to this mpnnout/<base> directory.

    A plain glob would also match the next round's longer names
    (base_b0_d0_relaxed_b0_d0_relaxed.pdb), so the suffix is matched with an
    exact regular expression instead: _b<N>_d<N>_relaxed.pdb and nothing else.
    """
    if not os.path.isdir(relaxout_dir):
        return []
    pat = re.compile(r'^' + re.escape(base) + r'_b\d+_d\d+_relaxed\.pdb$')
    hits = []
    for name in sorted(os.listdir(relaxout_dir)):
        if pat.match(name):
            hits.append(os.path.join(relaxout_dir, name))
    return hits


def design_tag(base, relaxed_path):
    """b0_d0 style tag taken from the relaxed file name."""
    name = os.path.basename(relaxed_path)
    if name.startswith(base):
        name = name[len(base):]
    name = name.lstrip('_')
    if name.endswith('_relaxed.pdb'):
        name = name[:-len('_relaxed.pdb')]
    elif name.endswith('.pdb'):
        name = name[:-len('.pdb')]
    return name or 'b0_d0'


def backbone_of(base):
    """Strip every accumulated _b{N}_d{N} block from the mpnnin name."""
    return re.split(r'_b\d+_d\d+', base)[0]


def main():
    if len(sys.argv) < 3:
        sys.exit('usage: collect_final.py <run_dir> <final_dir>')

    run_dir = sys.argv[1].rstrip('/')
    final_dir = sys.argv[2].rstrip('/')
    target = os.path.basename(run_dir)

    if not os.path.isdir(run_dir):
        sys.exit('collect_final: no such run dir: %s' % run_dir)

    struct_dir = os.path.join(final_dir, 'structures')
    os.makedirs(struct_dir, exist_ok=True)

    rows = []
    seqs = []
    ring_vals = []
    warned_dup = set()

    round_dirs = sorted(glob.glob(os.path.join(run_dir, '*_round*')))
    if not round_dirs:
        print('WARN: no *_round* directory under %s' % run_dir)

    for rd in round_dirs:
        if not os.path.isdir(rd):
            continue
        m = re.search(r'_round(\d+)$', rd)
        rnd = int(m.group(1)) if m else 0

        mpnnout = os.path.join(rd, 'mpnnout')
        relaxout = os.path.join(rd, 'relaxout')
        if not os.path.isdir(mpnnout):
            print('WARN: round %d has no mpnnout/ (MPNN not finished?)' % rnd)
            continue

        bases = sorted(b for b in os.listdir(mpnnout)
                       if os.path.isdir(os.path.join(mpnnout, b)))

        for base in bases:
            mdir = os.path.join(mpnnout, base)
            fa = first_fa(mdir)
            conf, rec = fa_meta(fa) if fa else (None, None)

            relaxed_list = relaxed_of(relaxout, base)
            if not relaxed_list:
                print('WARN: round %d  %s  has no relaxed pdb (relax failed?)'
                      % (rnd, base))
                continue

            for relaxed in relaxed_list:
                chains = read_pdb(relaxed)
                if not chains:
                    print('WARN: empty pdb: %s' % relaxed)
                    continue

                # peptide chain = the one with the fewest residues
                pep_chain = min(chains, key=lambda c: len(chains[c]))
                pep = chains[pep_chain]
                if len(pep) < 2:
                    continue

                atoms_total = sum(len(r[3]) for lst in chains.values() for r in lst)
                seq = ''.join(AA3.get(r[2].upper(), 'X') for r in pep)

                n_first = pep[0][3].get('N')
                c_last = pep[-1][3].get('C')
                ring = None
                if n_first and c_last:
                    ring = dist3(c_last, n_first)

                note = ''
                if ring is None:
                    note = 'no_N_or_C'
                elif ring > 3.0:
                    note = 'ring_open'
                    print('WARN: ring open (%.2f A): %s' % (ring, relaxed))

                tag = design_tag(base, relaxed)
                backbone = backbone_of(base)

                key = (rnd, backbone, tag)
                if key in warned_dup:
                    note = (note + ';dup').lstrip(';')
                warned_dup.add(key)

                rows.append([
                    target, str(rnd), backbone, tag, seq, str(len(pep)),
                    ('%.3f' % ring) if ring is not None else '',
                    str(atoms_total),
                    conf if conf is not None else '',
                    rec if rec is not None else '',
                    note, relaxed,
                ])
                seqs.append((
                    '%s|round%d|%s|%s' % (target, rnd, backbone, tag), seq,
                ))
                if ring is not None:
                    ring_vals.append(ring)

                dst = os.path.join(
                    struct_dir, '%s_r%d_%s.pdb' % (backbone, rnd, tag))
                try:
                    shutil.copy2(relaxed, dst)
                except OSError as exc:
                    print('WARN: copy failed %s -> %s (%s)' % (relaxed, dst, exc))

    tsv = os.path.join(final_dir, 'summary.tsv')
    with open(tsv, 'w') as fh:
        fh.write('\t'.join(HEADER) + '\n')
        for r in rows:
            fh.write('\t'.join(r) + '\n')

    fa_out = os.path.join(final_dir, 'sequences.fa')
    with open(fa_out, 'w') as fh:
        for name, seq in seqs:
            fh.write('>%s\n%s\n' % (name, seq))

    print('')
    print('designs collected : %d' % len(rows))
    print('rounds found      : %d' % len(round_dirs))
    if ring_vals:
        print('ring C-N          : min %.3f  max %.3f  mean %.3f A'
              % (min(ring_vals), max(ring_vals),
                 sum(ring_vals) / len(ring_vals)))
        bad = sum(1 for v in ring_vals if v > 3.0)
        print('ring open (>3 A)  : %d' % bad)
    else:
        print('ring C-N          : no value')
    print('summary           : %s' % tsv)
    print('sequences         : %s' % fa_out)
    print('structures        : %s' % struct_dir)


if __name__ == '__main__':
    main()
