#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
run_relax.py -- 环肽/蛋白复合物 FastRelax（按 scripts/fast_relax.xml 复刻）

协议（与 fast_relax.xml 一致）:
  打分函数 beta_nov16:
      arg_cation_pi x3, approximate_buried_unsat_penalty x5,
      coordinate/atom_pair/dihedral/angle/metalbinding_constraint 各 x1
  TaskOperations:
      全部 RestrictToRepacking（固定序列，不设计）
      界面靶点残基(8A内) RestrictToRepackingRLT
      非界面靶点残基    PreventRepackingRLT
  Movers:
      PeptideCyclizeMover(链 A 选择器)       <- 真正建立 C-N 共价键
      FastRelax(repeats=3, dfpmin_armijo_nonmonotone)
  MoveMap:
      jump 0；肽链 bb+chi 自由；界面靶点 chi 自由/bb 固定；其余靶点 bb+chi 全固定

用法:
    python run_relax.py <input.pdb> [--chain A] [--repeats 3] [--outdir DIR]

输出: <input>_relaxed.pdb，并打印 C-N: d0 -> d_pcm -> d1 A
      环闭合成功的标志是 d1 落在 1.32~1.34 A。
"""

import os
import sys
import math
import argparse


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('pdb')
    ap.add_argument('--chain', default='A')
    ap.add_argument('--repeats', type=int, default=3)
    ap.add_argument('--outdir', default=None)
    ap.add_argument('--iface-cut', type=float, default=8.0)
    args = ap.parse_args()

    src = os.path.abspath(args.pdb)
    outdir = args.outdir or os.path.dirname(src)
    base = os.path.basename(src)
    if base.endswith('.pdb'):
        base = base[:-4]
    dst = os.path.join(outdir, base + '_relaxed.pdb')

    import pyrosetta
    from pyrosetta import pose_from_pdb, create_score_function, MoveMap
    from pyrosetta.rosetta.core.scoring import ScoreType
    from pyrosetta.rosetta.core.pack.task import TaskFactory
    from pyrosetta.rosetta.core.pack.task.operation import (
        OperateOnResidueSubset, RestrictToRepacking,
        RestrictToRepackingRLT, PreventRepackingRLT)
    from pyrosetta.rosetta.core.select.residue_selector import (
        ResidueIndexSelector, ChainSelector)
    from pyrosetta.rosetta.protocols.relax import FastRelax
    from pyrosetta.rosetta.protocols.cyclic_peptide import PeptideCyclizeMover

    pyrosetta.init(extra_options='-beta_nov16 -mute all -ex1 -ex2 '
                                  '-ignore_unrecognized_res -no_optH false')

    pose = pose_from_pdb(src)
    n = pose.total_residue()
    pinfo = pose.pdb_info()
    pep = [i for i in range(1, n + 1) if pinfo.chain(i) == args.chain]
    if len(pep) < 4:
        sys.exit('链 %s 上的残基太少(%d)' % (args.chain, len(pep)))
    pepset = set(pep)
    tgt = [i for i in range(1, n + 1) if i not in pepset]
    first, last = pep[0], pep[-1]

    def cn_dist():
        a = pose.residue(first).xyz('N')
        b = pose.residue(last).xyz('C')
        return math.sqrt((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2)

    d0 = cn_dist()

    # --- 界面靶点（与肽链任意原子 <8A）---
    pep_xyz = []
    for i in pep:
        r = pose.residue(i)
        for ai in range(1, r.natoms() + 1):
            xyz = r.xyz(ai)
            pep_xyz.append((xyz.x, xyz.y, xyz.z))
    cut2 = args.iface_cut * args.iface_cut
    ints, nons = [], []
    for t in tgt:
        r = pose.residue(t)
        hit = False
        for ai in range(1, r.natoms() + 1):
            xyz = r.xyz(ai)
            px, py, pz = xyz.x, xyz.y, xyz.z
            for qx, qy, qz in pep_xyz:
                dx = px - qx
                if dx > args.iface_cut or dx < -args.iface_cut:
                    continue
                dy = py - qy
                if dy > args.iface_cut or dy < -args.iface_cut:
                    continue
                dz = pz - qz
                if dz > args.iface_cut or dz < -args.iface_cut:
                    continue
                if dx * dx + dy * dy + dz * dz < cut2:
                    hit = True
                    break
            if hit:
                break
        (ints if hit else nons).append(t)

    # --- 打分函数 ---
    sfxn = create_score_function('beta_nov16')
    for name, w in (('arg_cation_pi', 3.0),
                    ('approximate_buried_unsat_penalty', 5.0),
                    ('coordinate_constraint', 1.0),
                    ('atom_pair_constraint', 1.0),
                    ('dihedral_constraint', 1.0),
                    ('angle_constraint', 1.0),
                    ('metalbinding_constraint', 1.0)):
        try:
            sfxn.set_weight(getattr(ScoreType, name), w)
        except Exception as e:
            print('[warn] set_weight %s: %s' % (name, e))

    # --- TaskOperations ---
    tf = TaskFactory()
    tf.push_back(RestrictToRepacking())
    if ints:
        tf.push_back(OperateOnResidueSubset(
            RestrictToRepackingRLT(),
            ResidueIndexSelector(','.join(str(i) for i in ints))))
    if nons:
        tf.push_back(OperateOnResidueSubset(
            PreventRepackingRLT(),
            ResidueIndexSelector(','.join(str(i) for i in nons))))

    # --- MoveMap ---
    mm = MoveMap()
    mm.set_bb(False)
    mm.set_chi(False)
    mm.set_jump(False)
    for i in pep:
        mm.set_bb(i, True)
        mm.set_chi(i, True)
    for i in ints:
        mm.set_chi(i, True)

    # --- PeptideCyclizeMover：真正建立环化的 C-N 共价键 ---
    pcm = PeptideCyclizeMover()
    sel = ChainSelector(args.chain)
    # 方法名以 PyRosetta 2024.39 实测为准：PeptideCyclizeMover 上是 set_selector
    for _m in ('set_selector', 'set_residue_selector'):
        if hasattr(pcm, _m):
            try:
                getattr(pcm, _m)(sel)
                print('[pcm] selector set via %s(%s)' % (_m, args.chain))
                break
            except Exception as e:
                print('[warn] pcm.%s: %s' % (_m, e))
    pcm.apply(pose)
    d_pcm = cn_dist()

    # --- FastRelax ---
    relax = FastRelax(sfxn, args.repeats)
    try:
        relax.set_movemap(mm)
    except Exception as e:
        print('[warn] set_movemap: %s' % e)
    try:
        relax.set_task_factory(tf)
    except Exception as e:
        print('[warn] set_task_factory: %s' % e)
    relax.apply(pose)

    d1 = cn_dist()
    pose.dump_pdb(dst)
    print('%-40s C-N: %.3f -> %.3f -> %.3f A  (pcm + relax x%d)  -> %s'
          % (base, d0, d_pcm, d1, args.repeats, os.path.basename(dst)))


if __name__ == '__main__':
    main()
