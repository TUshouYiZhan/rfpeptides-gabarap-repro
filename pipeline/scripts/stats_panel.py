#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Statistics for the 20 cyclic-peptide positive controls."""
import sys, math, csv
import numpy as np
from scipy import stats

path = sys.argv[1] if len(sys.argv) > 1 else "panel_geom.tsv"
rows = []
with open(path, encoding="utf-8") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r.get("note") != "ok":
            continue
        try:
            rows.append(r)
        except Exception:
            pass

def col(name):
    return np.array([float(r[name]) for r in rows], dtype=float)

n = len(rows)
print("N ok = %d / total lines" % n)
ids = [r["id"] for r in rows]

for key in ("rms_all", "rms_core", "rms_core3", "rms_term", "cryst_CN", "af2_CN",
            "cryst_CACA", "af2_CACA", "max_dev", "pepLDDT", "ipTM", "iPAE_n"):
    v = col(key)
    v = v[~np.isnan(v)]
    if len(v) == 0:
        print("%-12s all nan" % key); continue
    print("%-12s n=%2d  mean %7.3f  median %7.3f  min %7.3f  max %7.3f  sd %7.3f" %
          (key, len(v), v.mean(), np.median(v), v.min(), v.max(), v.std(ddof=1)))

print("\n== per-peptide ==")
print("%-6s %5s %7s %7s %7s %7s %8s %8s %8s %8s" % ("id", "L", "crystCN", "af2CN", "core", "term", "maxDev", "ipTM", "pepLD", "iPAE_n"))
for r in rows:
    print("%-6s %5s %7s %7.2f %7.2f %7.2f %8s %8.3f %8.2f %8.3f" % (
        r["id"], r["pep_len"], r["cryst_CN"], float(r["af2_CN"]), float(r["rms_core"]),
        float(r["rms_term"]), r["max_dev"], float(r["ipTM"]), float(r["pepLDDT"]), float(r["iPAE_n"])))

core = col("rms_core"); term = col("rms_term"); op = col("af2_CN")
cryst_cn = col("cryst_CN"); ln = col("pep_len").astype(float)
allv = col("rms_all"); core3 = col("rms_core3")
iptm = col("ipTM"); pepld = col("pepLDDT"); ipae = col("iPAE_n")

mask = ~np.isnan(core)
print("\n== tests (H0: mean core RMSD = 2.0 A threshold) ==")
tt = stats.ttest_1samp(core[mask], 2.0)
print("one-sample t vs 2.0 A: t=%.3f p=%.4g" % (tt.statistic, tt.pvalue))
print("core <= 2.0 A: %d/%d (%.1f%%)" % ((core[mask] <= 2.0).sum(), mask.sum(), 100*(core[mask] <= 2.0).mean()))
print("core <= 1.0 A: %d/%d (%.1f%%)" % ((core[mask] <= 1.0).sum(), mask.sum(), 100*(core[mask] <= 1.0).mean()))
print("core <= 1.5 A: %d/%d (%.1f%%)" % ((core[mask] <= 1.5).sum(), mask.sum(), 100*(core[mask] <= 1.5).mean()))

m2 = mask & ~np.isnan(term)
print("\n== paired: terminal RMSD vs core RMSD ==")
try:
    w = stats.wilcoxon(term[m2], core[m2])
    print("Wilcoxon signed-rank: stat=%.1f p=%.4g  (term mean %.2f, core mean %.2f)" %
          (w.statistic, w.pvalue, term[m2].mean(), core[m2].mean()))
    tt2 = stats.ttest_rel(term[m2], core[m2])
    print("paired t: t=%.3f p=%.4g" % (tt2.statistic, tt2.pvalue))
except Exception as e:
    print("paired test failed:", e)

print("\n== correlation: opening (AF2 C-N) vs core error ==")
m3 = mask & ~np.isnan(op)
rho, p = stats.spearmanr(op[m3], core[m3])
print("Spearman rho(af2_CN, rms_core) = %.3f  p=%.4g (n=%d)" % (rho, p, m3.sum()))
dCN = op - cryst_cn
rho2, p2 = stats.spearmanr(dCN[m3], core[m3])
print("Spearman rho(deltaCN, rms_core) = %.3f  p=%.4g" % (rho2, p2))

print("\n== correlation: peptide length vs core error ==")
rho3, p3 = stats.spearmanr(ln[mask], core[mask])
print("Spearman rho(length, rms_core) = %.3f  p=%.4g (n=%d)" % (rho3, p3, mask.sum()))

print("\n== correlation: AF2 confidence vs core error ==")
for nm, v in (("ipTM", iptm), ("pepLDDT", pepld), ("iPAE_n", ipae)):
    mm = mask & ~np.isnan(v)
    if mm.sum() >= 3:
        r_, p_ = stats.spearmanr(v[mm], core[mm])
        print("Spearman rho(%s, rms_core) = %.3f p=%.4g (n=%d)" % (nm, r_, p_, mm.sum()))

print("\n== opened vs closed groups (AF2 C-N > 3 A = opened) ==")
g1 = core[mask & (op > 3.0)]
g0 = core[mask & (op <= 3.0)]
print("opened: n=%d mean=%.2f median=%.2f ; closed: n=%d mean=%.2f median=%.2f" %
      (len(g1), g1.mean() if len(g1) else float("nan"), np.median(g1) if len(g1) else float("nan"),
       len(g0), g0.mean() if len(g0) else float("nan"), np.median(g0) if len(g0) else float("nan")))
if len(g1) and len(g0):
    u = stats.mannwhitneyu(g1, g0, alternative="two-sided")
    print("Mann-Whitney U: stat=%.1f p=%.4g" % (u.statistic, u.pvalue))

print("\n== one-sample: core RMSD below 2 A? (one-sided) ==")
try:
    w2 = stats.wilcoxon(core[mask] - 2.0, alternative="less")
    print("Wilcoxon signed-rank (core<2): stat=%.1f p=%.4g" % (w2.statistic, w2.pvalue))
except Exception as e:
    print("wox failed:", e)
