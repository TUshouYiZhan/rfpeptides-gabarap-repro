#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ColabFold 结果汇总与判读

用法:
    python af2_report.py <fold_dir> [--npep 12] [--out af2_summary.tsv]

读取 colabfold_batch 输出目录里的 *_scores_rank_001*.json，提取:
    pLDDT(整体) / pepLD(肽段) / tgtLD(靶点段) / pTM / ipTM / iPAE(A) / iPAE归一

判据（来自本项目四路对照标定）:
    ipTM >= 0.70  且  肽段 pLDDT >= 80  且  iPAE归一 <= 0.25   -> PASS

若样本名里带 dG（形如 xxx_dG-32.33_n5），会自动并入表格并给出两榜排名。
"""
import os
import sys
import glob
import json
import argparse
import numpy as np

CRIT_IPTM = 0.70
CRIT_PLDDT = 80.0
CRIT_IPAE = 0.25


def parse_name(fname):
    """从文件名里抠出 dG 和簇大小（如果有）"""
    base = os.path.basename(fname).split("_scores_")[0]
    dg, n = None, None
    for tok in base.split("_"):
        if tok.startswith("dG"):
            try:
                dg = float(tok[2:])
            except ValueError:
                pass
        elif tok.startswith("n") and tok[1:].isdigit():
            n = int(tok[1:])
    return base, dg, n


def one(scores_json, npep):
    with open(scores_json, encoding="utf-8") as fh:
        d = json.load(fh)
    pl = np.array(d["plddt"], dtype=float)
    pae = np.array(d["pae"], dtype=float) if "pae" in d else None
    n = min(npep, len(pl))
    pep = float(pl[:n].mean())
    tgt = float(pl[n:].mean()) if len(pl) > n else float("nan")
    if pae is not None and pae.shape[0] == len(pl):
        ipa = float(pae[:n, n:].mean())
    else:
        ipa = float("nan")
    return dict(
        n_res=len(pl), plddt=float(pl.mean()), pep=pep, tgt=tgt,
        ptm=float(d.get("ptm", 0.0)), iptm=float(d.get("iptm", 0.0)),
        ipae_A=ipa, ipae_n=ipa / 32.0,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fold_dir")
    ap.add_argument("--npep", type=int, default=12)
    ap.add_argument("--out", default="af2_summary.tsv")
    args = ap.parse_args()

    pats = [os.path.join(args.fold_dir, "**", "*scores_rank_001*.json"),
            os.path.join(args.fold_dir, "*scores_rank_001*.json")]
    files = []
    for p in pats:
        files += glob.glob(p, recursive=True)
    files = sorted(set(files))
    if not files:
        print("在 %s 里没找到 *_scores_rank_001*.json" % args.fold_dir)
        print("检查: ls %s | head" % args.fold_dir)
        sys.exit(1)

    rows = []
    for f in files:
        name, dg, n = parse_name(f)
        try:
            m = one(f, args.npep)
        except Exception as e:
            print("跳过 %s (%s)" % (os.path.basename(f), e))
            continue
        m.update(name=name, dG=dg, size=n,
                 done=os.path.exists(os.path.join(os.path.dirname(f), name + ".done.txt")))
        ok = (m["iptm"] >= CRIT_IPTM and m["pep"] >= CRIT_PLDDT
              and (np.isnan(m["ipae_n"]) or m["ipae_n"] <= CRIT_IPAE))
        m["verdict"] = "PASS" if ok else "fail"
        rows.append(m)

    if not rows:
        print("没有可用结果")
        sys.exit(1)

    # ---- 两榜排名 ----
    by_iptm = sorted(rows, key=lambda r: -r["iptm"])
    for i, r in enumerate(by_iptm, 1):
        r["rank_iptm"] = i
    with_dg = [r for r in rows if r["dG"] is not None]
    if with_dg:
        for i, r in enumerate(sorted(with_dg, key=lambda r: r["dG"]), 1):
            r["rank_dG"] = i
    else:
        for r in rows:
            r["rank_dG"] = None

    # ---- 打印 ----
    print("=" * 108)
    print("样本数 %d ｜ 肽段取前 %d 位 ｜ 判据 ipTM>=%.2f & pepLD>=%.0f & iPAE<=%.2f"
          % (len(rows), args.npep, CRIT_IPTM, CRIT_PLDDT, CRIT_IPAE))
    print("=" * 108)
    print("%-26s %3s %7s %7s %7s %6s %6s %8s %8s  %s"
          % ("sample", "n", "pLDDT", "pepLD", "tgtLD", "pTM", "ipTM",
             "iPAE(A)", "iPAE_n", "结论"))
    print("-" * 108)
    for r in by_iptm:
        mark = "PASS" if r["verdict"] == "PASS" else "  . "
        print("%-26s %3d %7.2f %7.2f %7.2f %6.3f %6.3f %8.2f %8.4f  %s"
              % (r["name"][:26], r["n_res"], r["plddt"], r["pep"], r["tgt"],
                 r["ptm"], r["iptm"], r["ipae_A"], r["ipae_n"], mark))

    npass = sum(1 for r in rows if r["verdict"] == "PASS")
    print("-" * 108)
    print("PASS %d / %d" % (npass, len(rows)))

    # ---- 分布速览 ----
    ipt = np.array([r["iptm"] for r in rows])
    pep = np.array([r["pep"] for r in rows])
    ipa = np.array([r["ipae_n"] for r in rows if not np.isnan(r["ipae_n"])])
    print("\n[分布]")
    print("  ipTM    : min %.3f  median %.3f  max %.3f"
          % (ipt.min(), float(np.median(ipt)), ipt.max()))
    print("  肽 pLDDT: min %.1f  median %.1f  max %.1f"
          % (pep.min(), float(np.median(pep)), pep.max()))
    if len(ipa):
        print("  iPAE 归一: min %.3f  median %.3f  max %.3f"
              % (ipa.min(), float(np.median(ipa)), ipa.max()))

    # ---- 两榜一致性 ----
    if with_dg and len(with_dg) >= 5:
        a = np.array([r["rank_dG"] for r in with_dg], dtype=float)
        b = np.array([r["rank_iptm"] for r in with_dg], dtype=float)

        def rank(v):
            o = np.argsort(v)
            rk = np.empty_like(v)
            rk[o] = np.arange(1, len(v) + 1)
            return rk
        ra, rb = rank(a), rank(b)
        rho = float(np.corrcoef(ra, rb)[0, 1])
        print("\n[两榜一致性] dG 排名 vs ipTM 排名  Spearman rho = %.3f  (n=%d)"
              % (rho, len(with_dg)))
        print("  |rho|>0.7 -> 两者说同一件事, 可用 ddG 代替 AF2 省算力")
        print("  0.4-0.7   -> 部分独立, AF2 只验两端")
        print("  <0.4      -> 正交, 两条榜都要算")

    # ---- 写表 ----
    with open(args.out, "w", encoding="utf-8", newline="") as fh:
        cols = ["name", "n_res", "plddt", "pep", "tgt", "ptm", "iptm",
                "ipae_A", "ipae_n", "verdict", "dG", "size",
                "rank_iptm", "rank_dG"]
        fh.write("\t".join(cols) + "\n")
        for r in by_iptm:
            fh.write("\t".join(
                ("%.4f" % r[c]) if isinstance(r[c], float) else str(r[c])
                for c in cols) + "\n")
    print("\nwritten: %s" % args.out)


if __name__ == "__main__":
    main()
