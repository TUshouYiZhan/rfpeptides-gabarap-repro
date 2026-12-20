#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
聚类结果可视化（matplotlib 版）-> 多张 PNG

用法:
    python viz_clusters_mpl.py <clusters.tsv> [out_dir] [--dpi 200]

输入 clusters.tsv 由 cluster_designs.py 生成，按列位置读取:
    0 cluster  1 n  2 rep_file  3 rep_dG  4 rep_seq
    5 dG_min   6 dG_max  7 max_rmsd  8 members(;分隔)

产出（默认在当前目录的 clusters_fig/ 下）:
    01_cluster_sizes.png      簇大小分布
    02_dGs_vs_size.png        簇大小 vs 代表 dG 散点  (核心图)
    03_cumulative.png         累积覆盖曲线
    04_dG_distribution.png    代表 dG 分布
    05_top20_dG_range.png     Top20 簇的 dG 范围（误差棒）
    06_overview.png           2x2 总览
"""
import os
import sys
import csv
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

C = {"blue": "#3b7dd8", "red": "#c0392b", "green": "#2f9e63",
     "orange": "#e08a00", "gray": "#8a95a1", "dark": "#12395f"}


# ---------- 中文字体 ----------
def setup_font():
    prefer = ["WenQuanYi Micro Hei", "WenQuanYi Zen Hei", "Noto Sans CJK SC",
              "Noto Sans CJK JP", "Source Han Sans SC", "SimHei",
              "Microsoft YaHei", "Arial Unicode MS"]
    have = set()
    for f in font_manager.fontManager.ttflist:
        have.add(f.name)
    for name in prefer:
        if name in have:
            plt.rcParams["font.sans-serif"] = [name, "DejaVu Sans"]
            plt.rcParams["axes.unicode_minus"] = False
            return name
    return None


FONT = setup_font()


def T(zh, en):
    """有中文字体用中文，否则用英文"""
    return zh if FONT else en


# ---------- 读取 ----------
def load(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        next(rd, None)
        for r in rd:
            if len(r) < 9:
                continue
            try:
                rows.append(dict(
                    ci=int(r[0]), n=int(r[1]),
                    rep=r[2], dg=float(r[3]), seq=r[4],
                    dg_min=float(r[5]), dg_max=float(r[6]),
                    rmsd=float(r[7]),
                    members=[x for x in r[8].split(";") if x]))
            except (ValueError, IndexError):
                continue
    return rows


def spearman(xs, ys):
    def rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        rk = [0.0] * len(v)
        i = 0
        while i < len(order):
            j = i
            while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                rk[order[k]] = avg
            i = j + 1
        return rk
    rx, ry = rank(xs), rank(ys)
    n = len(rx)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return num / (dx * dy) if dx and dy else 0.0


# ---------- 各图 ----------
def fig_sizes(rows, path, dpi):
    sizes = sorted((r["n"] for r in rows), reverse=True)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    a = ax[0]
    a.hist(sizes, bins=range(1, max(sizes) + 2), color=C["blue"],
           edgecolor="white", linewidth=0.5)
    a.set_yscale("log")
    a.set_xlabel(T("簇大小（成员数）", "cluster size (members)"))
    a.set_ylabel(T("簇数（对数）", "number of clusters (log)"))
    a.set_title(T("簇大小分布  （共 %d 簇）" % len(rows),
                  "cluster size distribution (n=%d)" % len(rows)),
                fontsize=11, color=C["dark"], fontweight="bold")
    a.grid(axis="y", alpha=0.25, ls=":")

    a = ax[1]
    top = sorted(rows, key=lambda r: -r["n"])[:20]
    lab = ["c%d" % r["ci"] for r in top]
    val = [r["n"] for r in top]
    a.barh(range(len(val))[::-1], val, color=C["blue"], height=0.72)
    a.set_yticks(range(len(val))[::-1])
    a.set_yticklabels(lab, fontsize=8)
    a.set_xlabel(T("成员数", "members"))
    a.set_title(T("前 20 大簇", "top 20 largest clusters"),
                fontsize=11, color=C["dark"], fontweight="bold")
    a.grid(axis="x", alpha=0.25, ls=":")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def fig_scatter(rows, path, dpi):
    xs = [r["n"] for r in rows]
    ys = [r["dg"] for r in rows]
    rho = spearman(xs, ys)

    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 5.0),
                                  gridspec_kw={"width_ratios": [1.35, 1]})

    ax.scatter(xs, ys, s=[18 + 12 * math.sqrt(n) for n in xs],
               c=C["blue"], alpha=0.55, edgecolors="white", linewidths=0.4)

    best = min(rows, key=lambda r: r["dg"])
    big = max(rows, key=lambda r: r["n"])
    ylo, yhi = min(ys), max(ys)
    pad = (yhi - ylo) * 0.14 or 1.0
    ax.set_ylim(ylo - pad, yhi + pad)
    xhi = max(xs)
    ax.set_xlim(0.2, xhi * 1.45)

    for r, col, tag, dx, ha in ((best, C["red"], "best dG", 18, "left"),
                                (big, C["orange"], "largest", -18, "right")):
        ax.scatter([r["n"]], [r["dg"]], s=110, facecolors="none",
                   edgecolors=col, linewidths=2.0, zorder=5)
        ax.annotate("c%d  n=%d\ndG=%.2f" % (r["ci"], r["n"], r["dg"]),
                    (r["n"], r["dg"]),
                    textcoords="offset points", xytext=(dx, 16), ha=ha,
                    fontsize=8.5, color=col, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.28", fc="white",
                              ec=col, lw=0.8, alpha=0.9),
                    arrowprops=dict(arrowstyle="-", color=col, lw=1.0,
                                    shrinkA=0, shrinkB=4),
                    annotation_clip=False, zorder=6)

    if ylo - pad < 0 < yhi + pad:
        ax.axhline(0, color=C["gray"], lw=0.8, ls="--")
    ax.set_xlabel(T("簇大小（成员数）", "cluster size (members)"))
    ax.set_ylabel(T("簇代表 dG (kcal/mol)", "cluster representative dG (kcal/mol)"))
    ax.set_title(T("(a) 簇大小 vs 能量      Spearman rho = %.3f" % rho,
                   "(a) cluster size vs dG      Spearman rho = %.3f" % rho),
                 fontsize=10.5, color=C["dark"], fontweight="bold")
    ax.grid(alpha=0.25, ls=":")

    # 分箱箱线图：簇大小 -> dG
    bins = [(1, 1), (2, 3), (4, 7), (8, 999)]
    labels, datas = [], []
    for lo, hi in bins:
        d = [r["dg"] for r in rows if lo <= r["n"] <= hi]
        if d:
            labels.append("%d" % lo if lo == hi else ("%d-%d" % (lo, hi) if hi < 999 else ">=%d" % lo))
            datas.append(d)
    if datas:
        common = dict(patch_artist=True, widths=0.55, showfliers=True,
                      medianprops=dict(color=C["dark"], lw=1.6),
                      flierprops=dict(marker="o", ms=3, alpha=0.4,
                                      markerfacecolor=C["gray"],
                                      markeredgecolor="none"))
        try:                      # matplotlib >= 3.9
            bp = ax2.boxplot(datas, tick_labels=labels, **common)
        except TypeError:         # 老版本
            bp = ax2.boxplot(datas, labels=labels, **common)
        for patch in bp["boxes"]:
            patch.set_facecolor(C["blue"])
            patch.set_alpha(0.45)
            patch.set_edgecolor(C["blue"])
        for i, d in enumerate(datas, 1):
            ax2.text(i, max(d), " n=%d" % len(d), fontsize=7.5,
                     color=C["gray"], ha="center", va="bottom")
    ax2.set_xlabel(T("簇大小分组", "cluster size bin"))
    ax2.set_ylabel(T("代表 dG (kcal/mol)", "representative dG (kcal/mol)"))
    ax2.set_title(T("(b) 按簇大小分组看能量", "(b) dG by cluster-size bin"),
                  fontsize=10.5, color=C["dark"], fontweight="bold")
    ax2.grid(axis="y", alpha=0.25, ls=":")

    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return rho


def fig_cumulative(rows, path, dpi):
    sizes = sorted((r["n"] for r in rows), reverse=True)
    tot = float(sum(sizes))
    acc, run = [], 0
    for v in sizes:
        run += v
        acc.append(100.0 * run / tot)
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.plot(range(1, len(acc) + 1), acc, color=C["green"], lw=2.0)
    ax.fill_between(range(1, len(acc) + 1), 0, acc, color=C["green"], alpha=0.12)
    for k in (10, 40, 100):
        if k <= len(acc):
            ax.axvline(k, color=C["gray"], lw=0.7, ls=":")
            ax.plot([k], [acc[k - 1]], "o", color=C["orange"], ms=5, zorder=4)
            ax.annotate("top%d = %.1f%%" % (k, acc[k - 1]), (k, acc[k - 1]),
                        textcoords="offset points", xytext=(8, -14), fontsize=8.5,
                        color=C["orange"])
    ax.set_xlabel(T("簇排名（按大小）", "cluster rank (by size)"))
    ax.set_ylabel(T("累积覆盖 %", "cumulative coverage %"))
    ax.set_ylim(0, 103)
    ax.set_title(T("累积覆盖曲线 —— 判断结构多样性",
                   "cumulative coverage - structural diversity"),
                 fontsize=11, color=C["dark"], fontweight="bold")
    ax.grid(alpha=0.25, ls=":")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)
    return acc


def fig_dg(rows, path, dpi):
    dgs = [r["dg"] for r in rows]
    fig, ax = plt.subplots(figsize=(7.4, 4.2))
    ax.hist(dgs, bins=30, color=C["red"], alpha=0.8, edgecolor="white", linewidth=0.5)
    ax.axvline(sum(dgs) / len(dgs), color=C["dark"], lw=1.2, ls="--",
               label=T("均值 %.2f" % (sum(dgs) / len(dgs)),
                       "mean %.2f" % (sum(dgs) / len(dgs))))
    ax.set_xlabel(T("簇代表 dG (kcal/mol)", "cluster representative dG (kcal/mol)"))
    ax.set_ylabel(T("簇数", "number of clusters"))
    ax.set_title(T("各簇代表 dG 分布", "distribution of cluster rep dG"),
                 fontsize=11, color=C["dark"], fontweight="bold")
    ax.legend(fontsize=9, frameon=False)
    ax.grid(axis="y", alpha=0.25, ls=":")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def fig_top_range(rows, path, dpi):
    top = sorted(rows, key=lambda r: r["dg"])[:20]
    y = list(range(len(top)))[::-1]
    fig, ax = plt.subplots(figsize=(7.8, 6.0))
    for i, r in zip(y, top):
        ax.plot([r["dg_min"], r["dg_max"]], [i, i], color=C["gray"], lw=1.6, zorder=1)
        ax.plot([r["dg"]], [i], "o", color=C["red"], ms=6, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(["c%d (n=%d)" % (r["ci"], r["n"]) for r in top], fontsize=8)
    ax.set_xlabel(T("dG (kcal/mol)", "dG (kcal/mol)"))
    ax.set_title(T("Top 20 簇：代表 dG 与簇内 dG 范围",
                   "top 20 clusters: rep dG and in-cluster range"),
                 fontsize=11, color=C["dark"], fontweight="bold")
    ax.grid(axis="x", alpha=0.25, ls=":")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def fig_overview(rows, path, dpi, rho, acc):
    fig, axes = plt.subplots(2, 2, figsize=(13, 9))
    sizes = sorted((r["n"] for r in rows), reverse=True)

    a = axes[0][0]
    a.hist(sizes, bins=range(1, max(sizes) + 2), color=C["blue"],
           edgecolor="white", linewidth=0.5)
    a.set_yscale("log")
    a.set_xlabel(T("簇大小", "cluster size"))
    a.set_ylabel(T("簇数（对数）", "clusters (log)"))
    a.set_title(T("(a) 簇大小分布", "(a) cluster size distribution"),
                fontsize=10, color=C["dark"], fontweight="bold")

    a = axes[0][1]
    a.plot(range(1, len(acc) + 1), acc, color=C["green"], lw=2.0)
    a.fill_between(range(1, len(acc) + 1), 0, acc, color=C["green"], alpha=0.12)
    a.set_xlabel(T("簇排名", "cluster rank"))
    a.set_ylabel(T("累积 %", "cumulative %"))
    a.set_ylim(0, 103)
    a.set_title(T("(b) 累积覆盖", "(b) cumulative coverage"),
                fontsize=10, color=C["dark"], fontweight="bold")

    a = axes[1][0]
    xs = [r["n"] for r in rows]
    ys = [r["dg"] for r in rows]
    a.scatter(xs, ys, s=16, c=C["blue"], alpha=0.55, edgecolors="none")
    a.set_xlabel(T("簇大小", "cluster size"))
    a.set_ylabel(T("代表 dG", "rep dG"))
    a.set_title(T("(c) 大小 vs 能量   rho=%.3f" % rho,
                  "(c) size vs dG   rho=%.3f" % rho),
                fontsize=10, color=C["dark"], fontweight="bold")

    a = axes[1][1]
    a.hist([r["dg"] for r in rows], bins=30, color=C["red"], alpha=0.85,
           edgecolor="white", linewidth=0.5)
    a.set_xlabel(T("代表 dG", "rep dG"))
    a.set_ylabel(T("簇数", "clusters"))
    a.set_title(T("(d) 代表 dG 分布", "(d) rep dG distribution"),
                fontsize=10, color=C["dark"], fontweight="bold")

    for row in axes:
        for a in row:
            a.grid(alpha=0.22, ls=":")
    fig.tight_layout()
    fig.savefig(path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


# ---------- 主流程 ----------
def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    src = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[2].startswith("-") else "clusters_fig"
    dpi = 200
    if "--dpi" in sys.argv:
        dpi = int(sys.argv[sys.argv.index("--dpi") + 1])

    rows = load(src)
    if not rows:
        print("没读到数据: %s" % src)
        sys.exit(1)
    os.makedirs(out, exist_ok=True)

    sizes = [r["n"] for r in rows]
    total = sum(sizes)

    print("=" * 60)
    print("字体  : %s" % (FONT if FONT else "无中文字体 -> 图内用英文标签"))
    print("簇数  : %d" % len(rows))
    print("总设计: %d" % total)
    print("最大簇: %d (c%d)" % (max(sizes), max(rows, key=lambda r: r["n"])["ci"]))
    print("单例簇: %d" % sum(1 for r in rows if r["n"] == 1))
    print("=" * 60)

    fig_sizes(rows, os.path.join(out, "01_cluster_sizes.png"), dpi)
    rho = fig_scatter(rows, os.path.join(out, "02_dGs_vs_size.png"), dpi)
    acc = fig_cumulative(rows, os.path.join(out, "03_cumulative.png"), dpi)
    fig_dg(rows, os.path.join(out, "04_dG_distribution.png"), dpi)
    fig_top_range(rows, os.path.join(out, "05_top20_dG_range.png"), dpi)
    fig_overview(rows, os.path.join(out, "06_overview.png"), dpi, rho, acc)

    print("Spearman rho (簇大小 vs dG) = %.3f" % rho)
    for k in (10, 40, 100):
        if k <= len(acc):
            print("  top%-3d 簇覆盖 %.1f%%" % (k, acc[k - 1]))
    print("-" * 60)
    for f in sorted(os.listdir(out)):
        p = os.path.join(out, f)
        print("  %-28s %7.1f KB" % (f, os.path.getsize(p) / 1024.0))
    print("目录: %s" % os.path.abspath(out))


if __name__ == "__main__":
    main()
