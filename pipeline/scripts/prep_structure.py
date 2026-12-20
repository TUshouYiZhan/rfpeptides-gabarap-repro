#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prep_structure.py —— 统一结构预处理

把 RFD3 / ProteinMPNN / FastRelax 的任意输出，统一整成"能喂给下一步"的干净 PDB：
  · 只保留 ATOM 行（丢掉 HETATM、水、配体）
  · 去掉氢原子（Rosetta relax 后会有大量 H，MPNN 不需要）
  · 去掉 OXT（环肽没有游离 C 端，留着会干扰环化约束）
  · 链间插 TER

用法:
    python prep_structure.py  in.(cif|cif.gz|pdb)  out.pdb

支持输入格式:
    .cif / .cif.gz / .mmcif  —— 从 _atom_site 循环里取
    .pdb                     —— 直接读定长列
"""
import sys
import gzip
import os


def read_lines(path):
    if path.endswith('.gz'):
        with gzip.open(path, 'rt', errors='ignore') as f:
            return f.read().splitlines()
    with open(path, errors='ignore') as f:
        return f.read().splitlines()


# ---------------- mmCIF ----------------
def cif_to_atoms(path):
    lines = read_lines(path)

    cols, start = None, None
    for i, l in enumerate(lines):
        s = l.strip()
        if s.startswith('_atom_site.'):
            if cols is None:
                cols = []
            cols.append(s.split('.', 1)[1])
            start = i
        elif cols is not None:
            break
    if not cols:
        sys.exit('[prep] 错误: %s 里找不到 _atom_site 循环' % path)

    idx = {n: i for i, n in enumerate(cols)}
    need = ['group_PDB', 'label_atom_id', 'label_comp_id', 'label_asym_id',
            'label_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z', 'type_symbol']
    for k in need:
        if k not in idx:
            sys.exit('[prep] 错误: %s 缺少字段 %s' % (path, k))

    atoms = []
    for l in lines[start + 1:]:
        f = l.split()
        if not f or f[0] not in ('ATOM', 'HETATM'):
            break
        if f[idx['group_PDB']] != 'ATOM':
            continue
        try:
            atoms.append(dict(
                name=f[idx['label_atom_id']].strip('"'),
                resn=f[idx['label_comp_id']].strip('"'),
                chain=f[idx['label_asym_id']],
                resi=int(f[idx['label_seq_id']]),
                x=float(f[idx['Cartn_x']]),
                y=float(f[idx['Cartn_y']]),
                z=float(f[idx['Cartn_z']]),
                elem=f[idx['type_symbol']].strip('"').upper(),
            ))
        except (ValueError, IndexError):
            continue
    if not atoms:
        sys.exit('[prep] 错误: %s 解析出 0 个原子' % path)
    return atoms


# ---------------- PDB ----------------
def pdb_to_atoms(path):
    atoms = []
    for l in read_lines(path):
        if not l.startswith('ATOM'):
            continue
        name = l[12:16].strip()
        elem = l[76:78].strip().upper()
        if not elem:  # 有些文件不写 element 列，从名字推
            elem = name.lstrip('0123456789')[0:1].upper()
        try:
            atoms.append(dict(
                name=name,
                resn=l[17:20].strip(),
                chain=l[21].strip() or 'A',
                resi=int(l[22:26]),
                x=float(l[30:38]),
                y=float(l[38:46]),
                z=float(l[46:54]),
                elem=elem,
            ))
        except ValueError:
            continue
    if not atoms:
        sys.exit('[prep] 错误: %s 里没有 ATOM 行' % path)
    return atoms


# ---------------- 写 PDB ----------------
def write_pdb(atoms, out):
    lines = []
    prev_chain = None
    ser = 0
    for a in atoms:
        if prev_chain is not None and a['chain'] != prev_chain:
            lines.append('TER')
        prev_chain = a['chain']
        ser += 1
        nm = a['name']
        nm4 = nm[:4] if len(nm) >= 4 else ' ' + nm.ljust(3)
        lines.append(
            'ATOM  %5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s'
            % (ser, nm4, a['resn'][:3], a['chain'][:1], a['resi'],
               a['x'], a['y'], a['z'], 1.00, 0.00, a['elem'][:2])
        )
    lines.append('TER')
    lines.append('END')
    with open(out, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def main():
    if len(sys.argv) < 3:
        sys.exit('用法: python prep_structure.py  in.(cif|cif.gz|pdb)  out.pdb')
    src, dst = sys.argv[1], sys.argv[2]
    if not os.path.exists(src):
        sys.exit('[prep] 错误: 输入不存在 %s' % src)

    if src.lower().endswith('.pdb'):
        atoms = pdb_to_atoms(src)
    else:
        atoms = cif_to_atoms(src)

    n_in = len(atoms)
    # 去掉氢、去掉 OXT
    keep = [a for a in atoms
            if a['elem'] != 'H' and a['name'] != 'OXT']
    n_h = sum(1 for a in atoms if a['elem'] == 'H')
    n_oxt = sum(1 for a in atoms if a['name'] == 'OXT' and a['elem'] != 'H')

    if not keep:
        sys.exit('[prep] 错误: 过滤后 0 个原子')
    write_pdb(keep, dst)

    chains = {}
    for a in keep:
        chains.setdefault(a['chain'], set()).add(a['resi'])
    desc = ', '.join('%s=%d残基/%d原子' % (c, len(r), sum(1 for a in keep if a['chain'] == c))
                     for c, r in sorted(chains.items()))
    print('[prep] %s -> %s  (总 %d 原子, 丢 H %d / OXT %d)  %s'
          % (os.path.basename(src), os.path.basename(dst), n_in, n_h, n_oxt, desc))


if __name__ == '__main__':
    main()
