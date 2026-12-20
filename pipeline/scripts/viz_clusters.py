#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
聚类结果可视化 -> 单文件 HTML（零第三方依赖）

用法:
    python viz_clusters.py <clusters.tsv> [out.html]

输入 clusters.tsv 由 cluster_designs.py 生成，按列位置读取:
    0 cluster  1 n  2 rep_file  3 rep_dG  4 rep_seq
    5 dG_min   6 dG_max  7 max_rmsd  8 members(;分隔)

产出:
    out.html  —— 浏览器打开, 含簇大小分布、dG 分布、Top 簇表格
"""
import os
import sys
import csv
import html

# ---------- 读取 ----------
def load(path):
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd, [])
        for r in rd:
            if len(r) < 9:
                continue
            try:
                rows.append(dict(
                    ci=int(r[0]), n=int(r[1]), rep=r[2],
                    dg=float(r[3]), seq=r[4],
                    dg_min=float(r[5]), dg_max=float(r[6]),
                    rmsd=float(r[7]),
                    members=[x for x in r[8].split(";") if x],
                ))
            except (ValueError, IndexError):
                continue
    return header, rows


# ---------- SVG 条形图 ----------
def bars(items, title, width=820, height=260, color="#3b7dd8"):
    """items: [(label, value), ...]  支持负值（0 线自动定位）"""
    if not items:
        return "<p>（无数据）</p>"
    n = len(items)
    vals = [v for _, v in items]
    hi = max(max(vals), 0.0)
    lo = min(min(vals), 0.0)
    span = (hi - lo) or 1.0
    pad_l, pad_r, pad_t, pad_b = 60, 16, 30, 58
    plot_w = width - pad_l - pad_r
    plot_h = height - pad_t - pad_b
    step = plot_w / float(n)
    bw = max(2.0, step * 0.72)

    def ypos(v):
        return pad_t + plot_h * (hi - v) / span

    y0 = ypos(0.0)
    s = ['<svg viewBox="0 0 %d %d" width="100%%" style="max-width:%dpx;display:block">'
         % (width, height, width)]
    s.append('<text x="%d" y="18" font-size="12.5" fill="#333" font-weight="600">%s</text>'
             % (6, html.escape(title)))
    # 坐标轴
    s.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#c8c8c8" stroke-width="1"/>'
             % (pad_l - 4, y0, width - pad_r, y0))
    s.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="#c8c8c8" stroke-width="1"/>'
             % (pad_l - 4, pad_t, pad_l - 4, pad_t + plot_h))
    for i in range(1, 4):
        yy = pad_t + plot_h * i / 4.0
        s.append('<line x1="%d" y1="%.1f" x2="%d" y2="%.1f" stroke="#f0f0f0" stroke-width="1"/>'
                 % (pad_l, yy, width - pad_r, yy))
    # 柱子
    for i, (lab, v) in enumerate(items):
        x = pad_l + i * step + (step - bw) / 2.0
        yv = ypos(v)
        top = min(yv, y0)
        hh = max(abs(yv - y0), 0.8)
        s.append('<rect x="%.1f" y="%.1f" width="%.1f" height="%.1f" fill="%s" opacity="0.85"/>'
                 % (x, top, bw, hh, color))
        if n <= 30:
            s.append('<text x="%.1f" y="%.1f" font-size="9" fill="#666" text-anchor="middle">%s</text>'
                     % (x + bw / 2.0, pad_t + plot_h + 15, html.escape(str(lab))))
    # 刻度值
    s.append('<text x="%d" y="%d" font-size="9" fill="#888" text-anchor="end">%g</text>'
             % (pad_l - 8, pad_t + 9, hi))
    s.append('<text x="%d" y="%.1f" font-size="9" fill="#888" text-anchor="end">%g</text>'
             % (pad_l - 8, pad_t + plot_h + 3, lo))
    s.append("</svg>")
    return "\n".join(s)


# ---------- 主流程 ----------
def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)
    src = sys.argv[1]
    dst = sys.argv[2] if len(sys.argv) > 2 else os.path.splitext(src)[0] + "_viz.html"

    header, rows = load(src)
    if not rows:
        print("没读到数据，检查列数（应 >= 9）：%s" % src)
        sys.exit(1)

    rows.sort(key=lambda r: r["ci"])
    sizes = [r["n"] for r in rows]
    total = sum(sizes)

    # 1. 簇大小分布（按 n 降序）
    by_size = sorted(rows, key=lambda r: -r["n"])
    size_items = [("c%d" % r["ci"], r["n"]) for r in by_size[:40]]

    # 2. 各簇代表 dG
    dg_items = [("c%d" % r["ci"], r["dg"]) for r in rows[:60]]

    # 3. 累积覆盖曲线数据
    acc, run = [], 0
    for v in sorted(sizes, reverse=True):
        run += v
        acc.append(100.0 * run / total)

    print("=" * 62)
    print("clusters        : %d" % len(rows))
    print("总设计数         : %d" % total)
    print("最大簇           : %d 条 (cluster %d)" % (by_size[0]["n"], by_size[0]["ci"]))
    print("单例簇           : %d 个" % sum(1 for r in rows if r["n"] == 1))
    print("平均簇大小       : %.2f" % (total / len(rows)))
    print("前 10 簇覆盖     : %.1f%% (%d 条)" % (100.0 * sum(sizes[:10]) / total, sum(sizes[:10])))
    print("前 50 簇覆盖     : %.1f%% (%d 条)" % (100.0 * sum(sizes[:50]) / total, sum(sizes[:50])))
    print("=" * 62)

    H = []
    H.append("<!DOCTYPE html><html lang='zh-CN'><head><meta charset='utf-8'>")
    H.append("<title>聚类结果 · %s</title>" % html.escape(os.path.basename(src)))
    H.append("""<style>
body{font-family:"Microsoft YaHei",system-ui,sans-serif;margin:0;padding:26px 34px;
     color:#1f2328;line-height:1.65;background:#fff}
h1{font-size:21px;color:#12395f;border-bottom:2.5px solid #12395f;padding-bottom:7px;margin:0 0 18px}
h2{font-size:14px;color:#12395f;border-bottom:1px solid #c9d6e2;padding-bottom:4px;margin:26px 0 10px}
.kpis{display:flex;flex-wrap:wrap;gap:12px;margin:14px 0 6px}
.kpi{border:1px solid #d7dee6;border-radius:8px;padding:10px 16px;min-width:118px;background:#f8fafc}
.kpi .v{font-size:20px;font-weight:700;color:#12395f;line-height:1.2}
.kpi .l{font-size:11px;color:#6b7683}
table{border-collapse:collapse;width:100%;font-size:12px;margin:10px 0 16px}
th{background:#e7eef6;border:1px solid #b8c9db;padding:6px 8px;text-align:left;color:#12395f}
td{border:1px solid #cfd9e3;padding:5px 8px;vertical-align:top}
tr:nth-child(even) td{background:#fafbfc}
code{font-family:Consolas,monospace;font-size:11.5px;background:#eef2f6;padding:1px 4px;border-radius:3px}
.tip{background:#fff8e6;border-left:4px solid #e0a800;padding:9px 14px;margin:14px 0;font-size:12.5px}
</style></head><body>""")

    H.append("<h1>聚类结果 · %s</h1>" % html.escape(os.path.basename(src)))

    H.append("<div class='kpis'>")
    for v, l in [(len(rows), "簇数"), (total, "总设计"),
                 (by_size[0]["n"], "最大簇"),
                 (sum(1 for r in rows if r["n"] == 1), "单例簇"),
                 ("%.2f" % (total / len(rows)), "平均簇大小"),
                 ("%.0f%%" % (100.0 * sum(sizes[:10]) / total), "前10簇覆盖")]:
        H.append("<div class='kpi'><div class='v'>%s</div><div class='l'>%s</div></div>" % (v, l))
    H.append("</div>")

    H.append("<h2>1 · 簇大小分布（前 40 大簇）</h2>")
    H.append(bars(size_items, "成员数", height=250))

    H.append("<h2>2 · 各簇代表 dG（kcal/mol，越负越好）</h2>")
    H.append(bars(dg_items, "代表 dG", height=250, color="#c0392b"))

    # 累积覆盖
    cov_items = [("top%d" % (i + 1), v) for i, v in enumerate(acc[:60])]
    H.append("<h2>3 · 累积覆盖：前 N 个簇占全部设计的百分比</h2>")
    H.append(bars(cov_items, "累积覆盖 %", height=230, color="#2f9e63"))
    H.append("<div class='tip'>读法：曲线越早接近 100%%，说明结构越集中在少数几簇。"
             "若前 10 簇就占了 30%% 以上，说明「取前 600 条按 dG」里有大量近亲重复。</div>")

    H.append("<h2>4 · Top 30 簇明细（按成员数）</h2>")
    H.append("<table><tr><th>簇</th><th>成员数</th><th>代表</th><th>代表 dG</th>"
             "<th>序列</th><th>簇内 dG 范围</th><th>簇内最大 rmsd (Å)</th></tr>")
    for r in by_size[:30]:
        H.append("<tr><td>c%d</td><td>%d</td><td><code>%s</code></td><td>%.2f</td>"
                 "<td><code>%s</code></td><td>%.2f ~ %.2f</td><td>%.3f</td></tr>"
                 % (r["ci"], r["n"], html.escape(r["rep"].replace("_b0_d0.pdb", "_relaxed.pdb")),
                    r["dg"], html.escape(r["seq"]), r["dg_min"], r["dg_max"], r["rmsd"]))
    H.append("</table>")

    H.append("<h2>5 · 下一步该喂给 AF2 的候选</h2>")
    H.append("<p>按 dG 排序，取<b>每簇代表</b>（而不是原始 800 条），建议前 <b>%d</b> 个簇：</p>"
             % min(60, len(rows)))
    H.append("<table><tr><th>#</th><th>代表</th><th>序列</th><th>dG</th><th>簇大小</th></tr>")
    picked = sorted(rows, key=lambda r: r["dg"])[:min(60, len(rows))]
    for i, r in enumerate(picked, 1):
        H.append("<tr><td>%d</td><td><code>%s</code></td><td><code>%s</code></td>"
                 "<td>%.2f</td><td>%d</td></tr>"
                 % (i, html.escape(r["rep"].replace("_b0_d0.pdb", "_relaxed.pdb")),
                    html.escape(r["seq"]), r["dg"], r["n"]))
    H.append("</table>")

    H.append("<p style='color:#888;font-size:11.5px;margin-top:26px'>"
             "生成自 %s ｜ cluster_designs.py 阈值 0.5 Å ｜ 环肽 Cα rmsd，枚举 12 种循环排列</p>"
             % html.escape(os.path.basename(src)))
    H.append("</body></html>")

    with open(dst, "w", encoding="utf-8") as fh:
        fh.write("\n".join(H))
    print("written: %s  (%d bytes)" % (dst, os.path.getsize(dst)))

    # 顺便打印 reps.fa 路径提示
    fa = os.path.join(os.path.dirname(src), "cluster_reps.fa")
    if os.path.exists(fa):
        print("代表序列: %s" % fa)


if __name__ == "__main__":
    main()
