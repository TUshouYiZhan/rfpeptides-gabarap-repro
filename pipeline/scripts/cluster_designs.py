#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
RFpeptides 复现 —— 候选去冗余聚类 (paper Stage 5)

原理:
    1. 每条设计的"坐标"是相对该设计自己的靶点摆放的, 全局坐标系不同
       -> 先用链 B (靶点, 115 残基) 的 Cα 做 Kabsch 叠合, 把所有设计
          搬到同一个参考坐标系 (以第一条设计的靶点为参照)
    2. 环肽没有固定起点, sequence 从不同位置 "下剪刀" 得到不同写法
       -> 比较两条肽时, 枚举全部 n 种循环排列, 取 rmsd 最小者
    3. 贪心聚类: 按 dG 从好到差遍历, 与已有簇代表比 rmsd,
       < threshold 就归入该簇, 否则新建一簇
       (所以每簇的代表天然是该簇 dG 最好的那条)

用法:
    python cluster_designs.py <structures_dir> <metrics.tsv> <out_dir> [threshold]

示例:
    python cluster_designs.py \
        ~/rfpeptides/pipeline/runs/gabarap/final/structures \
        ~/rfpeptides/test_downstream/out/metrics_all.tsv \
        ~/rfpeptides/cluster_out 0.5
"""
import sys
import os
import glob
import time

import numpy as np

AA3to1 = {
    'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C',
    'GLN': 'Q', 'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I',
    'LEU': 'L', 'LYS': 'K', 'MET': 'M', 'PHE': 'F', 'PRO': 'P',
    'SER': 'S', 'THR': 'T', 'TRP': 'W', 'TYR': 'Y', 'VAL': 'V',
}

PEP_CHAIN = "A"
TGT_CHAIN = "B"


def read_ca_and_seq(path):
    """读 PDB, 返回 {chain: [(resi, resn, [x,y,z]), ...]} 按残基去重"""
    chains = {}
    seen = set()
    with open(path, errors="ignore") as fh:
        for line in fh:
            if not line.startswith("ATOM"):
                continue
            if line[16] not in (" ", "A"):          # 只留主构象
                continue
            if line[12:16].strip() != "CA":
                continue
            ch = line[21]
            key = (ch, line[22:27])
            if key in seen:
                continue
            seen.add(key)
            try:
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                continue
            chains.setdefault(ch, []).append((line[22:27].strip(), line[17:20].strip(), xyz))
    return chains


def kabsch_rt(P, Q):
    """求把 P 叠合到 Q 的旋转矩阵 R 与两个质心"""
    pc = P.mean(axis=0)
    qc = Q.mean(axis=0)
    Pc = P - pc
    Qc = Q - qc
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, pc, qc


def apply_rt(X, R, pc, qc):
    return (X - pc) @ R.T + qc


def cyclic_min_rmsd(A, B):
    """A, B: (n,3) 已同一坐标系; 枚举 B 的 n 种循环排列, 返回最小 rmsd"""
    n = A.shape[0]
    best = 1e9
    for k in range(n):
        Bk = np.roll(B, -k, axis=0)
        d = A - Bk
        r = float(np.sqrt((d * d).sum(axis=1).mean()))
        if r < best:
            best = r
            if best < 1e-6:
                break
    return best


def read_metrics(path):
    """metrics_all.tsv -> {basename: dG_separated}"""
    dg = {}
    with open(path, errors="ignore") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        try:
            i_file = header.index("file")
        except ValueError:
            i_file = 0
        try:
            i_dg = header.index("dG_separated")
        except ValueError:
            i_dg = 6
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= max(i_file, i_dg):
                continue
            try:
                dg[p[i_file]] = float(p[i_dg])
            except ValueError:
                dg[p[i_file]] = float("nan")
    return dg


def main():
    if len(sys.argv) < 4:
        print(__doc__)
        sys.exit(1)

    sdir = os.path.expanduser(sys.argv[1])
    mpath = os.path.expanduser(sys.argv[2])
    odir = os.path.expanduser(sys.argv[3])
    thresh = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5

    os.makedirs(odir, exist_ok=True)
    t0 = time.time()

    files = sorted(glob.glob(os.path.join(sdir, "*.pdb")))
    print("structures dir : %s" % sdir)
    print("pdb found      : %d" % len(files))
    dg = read_metrics(mpath)
    print("metrics rows   : %d" % len(dg))
    print("threshold      : %.3f A" % thresh)
    print()

    data = []
    skipped = []
    ref_tgt = None

    for f in files:
        name = os.path.basename(f)
        ch = read_ca_and_seq(f)
        if PEP_CHAIN not in ch or TGT_CHAIN not in ch:
            skipped.append((name, "missing chain A/B"))
            continue
        pep = np.array([r[2] for r in ch[PEP_CHAIN]], dtype=float)
        tgt = np.array([r[2] for r in ch[TGT_CHAIN]], dtype=float)
        if len(pep) != 12 or len(tgt) != 115:
            skipped.append((name, "npep=%d ntgt=%d" % (len(pep), len(tgt))))
            continue
        if ref_tgt is None:
            ref_tgt = tgt.copy()
        R, pc, qc = kabsch_rt(tgt, ref_tgt)
        pep_al = apply_rt(pep, R, pc, qc)
        seq1 = "".join(AA3to1.get(r[1], "X") for r in ch[PEP_CHAIN])
        data.append({
            "name": name,
            "pep": pep_al,
            "dg": dg.get(name, float("nan")),
            "seq": seq1,
        })

    print("used           : %d" % len(data))
    if skipped:
        print("skipped        : %d  (first 3: %s)" % (len(skipped), skipped[:3]))
    print()

    if not data:
        print("no usable structure, abort")
        sys.exit(1)

    # 按 dG 从好(负)到差排序, nan 放最后
    order = sorted(
        range(len(data)),
        key=lambda i: (np.isnan(data[i]["dg"]), data[i]["dg"]),
    )

    clusters = []
    for idx in order:
        pep_i = data[idx]["pep"]
        placed = False
        for c in clusters:
            r = cyclic_min_rmsd(pep_i, data[c["rep"]]["pep"])
            if r < thresh:
                c["members"].append(idx)
                c["rmsd"].append(r)
                placed = True
                break
        if not placed:
            clusters.append({"rep": idx, "members": [idx], "rmsd": [0.0]})

    # 按代表 dG 排序
    clusters.sort(key=lambda c: (np.isnan(data[c["rep"]]["dg"]), data[c["rep"]]["dg"]))

    # ---- 输出 ----
    members_tsv = os.path.join(odir, "members.tsv")
    with open(members_tsv, "w", encoding="utf-8") as fh:
        fh.write("cluster\tfile\tdG_separated\tseq\tcluster_size\n")
        for ci, c in enumerate(clusters, 1):
            for m in c["members"]:
                fh.write("%d\t%s\t%.3f\t%s\t%d\n" % (
                    ci, data[m]["name"], data[m]["dg"], data[m]["seq"], len(c["members"])))

    clusters_tsv = os.path.join(odir, "clusters.tsv")
    with open(clusters_tsv, "w", encoding="utf-8") as fh:
        fh.write("cluster\tn_members\trep_file\trep_dG\trep_seq\tbest_member_dG\tworst_member_dG\tmax_rmsd_in_cluster\tmembers\n")
        for ci, c in enumerate(clusters, 1):
            dgs = [data[m]["dg"] for m in c["members"] if not np.isnan(data[m]["dg"])]
            fh.write("%d\t%d\t%s\t%.3f\t%s\t%.3f\t%.3f\t%.3f\t%s\n" % (
                ci,
                len(c["members"]),
                data[c["rep"]]["name"],
                data[c["rep"]]["dg"],
                data[c["rep"]]["seq"],
                min(dgs) if dgs else float("nan"),
                max(dgs) if dgs else float("nan"),
                max(c["rmsd"]),
                ";".join(data[m]["name"].replace("_b0_d0.pdb", "") for m in c["members"]),
            ))

    reps_fa = os.path.join(odir, "cluster_reps.fa")
    with open(reps_fa, "w", encoding="utf-8") as fh:
        for ci, c in enumerate(clusters, 1):
            fh.write(">cluster%d|n=%d|dG=%.2f|%s\n%s\n" % (
                ci, len(c["members"]), data[c["rep"]]["dg"],
                data[c["rep"]]["name"].replace("_b0_d0.pdb", ""),
                data[c["rep"]]["seq"]))

    # ---- 屏幕汇总 ----
    sizes = np.array([len(c["members"]) for c in clusters])
    print("=" * 70)
    print("clusters       : %d" % len(clusters))
    print("largest cluster: %d members" % int(sizes.max()))
    print("singletons     : %d" % int((sizes == 1).sum()))
    print("elapsed        : %.1f s" % (time.time() - t0))
    print("=" * 70)
    print()
    print("%-8s %-6s %-8s %-14s %s" % ("cluster", "n", "dG", "seq", "rep"))
    print("-" * 70)
    for ci, c in enumerate(clusters[:25], 1):
        print("%-8d %-6d %-8.2f %-14s %s" % (
            ci, len(c["members"]), data[c["rep"]]["dg"], data[c["rep"]]["seq"],
            data[c["rep"]]["name"].replace("_b0_d0.pdb", "")))
    if len(clusters) > 25:
        print("... (%d more)" % (len(clusters) - 25))
    print()
    print("written:")
    for p in (clusters_tsv, members_tsv, reps_fa):
        print("  %s" % p)


if __name__ == "__main__":
    main()
