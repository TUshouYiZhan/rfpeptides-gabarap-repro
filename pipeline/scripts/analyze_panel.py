#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Analyze known cyclic peptide positive controls:
  crystal structure (CIF) vs ColabFold AF2 prediction (PDB + scores json).

Usage:
  python analyze_panel.py --manifest panel20.tsv --cif-dir cif --fold-dir fold --out panel_geom.tsv
"""
import os, sys, glob, json, math, argparse
import numpy as np

ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


# ---------------- parsing ----------------
def parse_cif(path):
    cols, rows, in_atoms = [], [], False
    for line in open(path, errors="ignore"):
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".")[1]); in_atoms = True; continue
        if in_atoms:
            if line.startswith("_") or line.startswith("#") or line.startswith("loop_"):
                if rows:
                    break
                continue
            if line.startswith("ATOM") or line.startswith("HETATM"):
                p = line.rstrip("\n").split()
                if len(p) >= len(cols):
                    rows.append(p[:len(cols)])
    idx = {c: i for i, c in enumerate(cols)}
    chains = {}
    for p in rows:
        if p[idx["group_PDB"]] != "ATOM":
            continue
        alt = p[idx.get("label_alt_id", 0)] if "label_alt_id" in idx else "?"
        if alt not in (".", "?", ""):
            continue
        ch = p[idx["label_asym_id"]]
        rs = p[idx["label_seq_id"]]
        comp = p[idx["label_comp_id"]]
        atom = p[idx["label_atom_id"]]
        xyz = (float(p[idx["Cartn_x"]]), float(p[idx["Cartn_y"]]), float(p[idx["Cartn_z"]]))
        chains.setdefault(ch, {}).setdefault(rs, {"comp": comp, "atoms": {}})["atoms"][atom] = xyz
    return chains


def chain_list(resdict):
    """ordered list of (label_seq_id, oneletter, atoms)"""
    out = []
    for rs in sorted(resdict, key=lambda s: (0, int(s)) if s.isdigit() else (1, s)):
        c = resdict[rs]["comp"]
        out.append((rs, ONE.get(c, "X"), resdict[rs]["atoms"]))
    return out


def parse_pdb(path):
    chains = {}
    for line in open(path, errors="ignore"):
        if not line.startswith("ATOM"):
            continue
        ch = line[21]
        rs = line[22:26].strip()
        ic = line[26].strip()
        resn = line[17:20].strip()
        atom = line[12:16].strip()
        alt = line[16]
        if alt not in (" ", ""):
            continue
        x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
        key = rs + ic
        chains.setdefault(ch, {}).setdefault(key, {"comp": resn, "atoms": {}})["atoms"][atom] = (x, y, z)
    return chains


def pdb_list(chains, ch):
    out = []
    for k in sorted(chains[ch], key=lambda s: int("".join(c for c in s if c.isdigit()) or 0)):
        out.append((k, ONE.get(chains[ch][k]["comp"], "X"), chains[ch][k]["atoms"]))
    return out


# ---------------- alignment ----------------
def needle(a, b, match=2, mismatch=-1, gap=-2):
    n, m = len(a), len(b)
    dp = np.zeros((n + 1, m + 1), dtype=np.int32)
    bt = np.zeros((n + 1, m + 1), dtype=np.int8)
    dp[:, 0] = np.arange(n + 1) * gap
    dp[0, :] = np.arange(m + 1) * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = dp[i - 1, j - 1] + (match if a[i - 1] == b[j - 1] else mismatch)
            u = dp[i - 1, j] + gap
            l = dp[i, j - 1] + gap
            if s >= u and s >= l:
                dp[i, j] = s; bt[i, j] = 0
            elif u >= l:
                dp[i, j] = u; bt[i, j] = 1
            else:
                dp[i, j] = l; bt[i, j] = 2
    i, j, pairs = n, m, []
    while i > 0 or j > 0:
        d = bt[i, j]
        if i > 0 and j > 0 and d == 0:
            pairs.append((i - 1, j - 1)); i -= 1; j -= 1
        elif i > 0 and (j == 0 or d == 1):
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs


def kabsch(P, Q):
    """return R,t so that P @ R.T + t ~= Q"""
    Pc = P.mean(axis=0); Qc = Q.mean(axis=0)
    H = (P - Pc).T @ (Q - Qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = Qc - Pc @ R.T
    return R, t


def rms(a, b):
    a = np.asarray(a); b = np.asarray(b)
    d = a - b
    return float(np.sqrt((d * d).sum(axis=1).mean()))


def ca(lst):
    return np.array([a.get("CA") for _, _, a in lst], dtype=float)


def find_pep_chain(chains, pep_seq):
    for ch, resd in chains.items():
        lst = chain_list(resd)
        if len(lst) == len(pep_seq) and "".join(x[1] for x in lst) == pep_seq:
            return ch, lst
    return None, None


def find_target_chain(chains, pep_ch, tgt_seq):
    """longest non-peptide chain; return ch, list, mapped pairs vs tgt_seq"""
    best = None
    for ch, resd in chains.items():
        if ch == pep_ch:
            continue
        lst = chain_list(resd)
        if best is None or len(lst) > len(best[1]):
            best = (ch, lst)
    if best is None:
        return None, None
    ch, lst = best
    seq = "".join(x[1] for x in lst)
    pairs = needle(seq, tgt_seq, match=2, mismatch=-1, gap=-2)
    # pairs: (idx_in_crystal, idx_in_af2_target_seq) on matched positions
    m = [(i, j) for i, j in pairs if seq[i] == tgt_seq[j]]
    return ch, lst, m


def runs(path):
    """yield sequence for a fasta/a3m"""
    hdr, buf = None, []
    for line in open(path, errors="ignore"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if hdr is not None:
                yield hdr, "".join(buf)
            hdr, buf = line[1:], []
        elif not line.startswith("#"):
            buf.append(line)
    if hdr is not None:
        yield hdr, "".join(buf)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--cif-dir", required=True)
    ap.add_argument("--fold-dir", required=True)
    ap.add_argument("--out", default="panel_geom.tsv")
    args = ap.parse_args()

    rows = []
    for line in open(args.manifest, encoding="utf-8"):
        if line.startswith("id\t"):
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 6:
            continue
        rows.append(dict(id=parts[0], pep_len=int(parts[1]), pep_seq=parts[2],
                         tgt_len=int(parts[3]), tgt_seq=parts[4], ring_CN=float(parts[5])))
    if not rows:
        sys.exit("empty manifest")

    fold = args.fold_dir
    out = []
    for r in rows:
        pid = r["id"]
        row = dict(id=pid, pep_len=r["pep_len"], tgt_len=r["tgt_len"],
                   pep_seq=r["pep_seq"],
                   cryst_CN=float("nan"), cryst_CACA=float("nan"),
                   af2_CN=float("nan"), af2_CACA=float("nan"),
                   rms_all=float("nan"), rms_core=float("nan"), rms_core3=float("nan"),
                   rms_term=float("nan"), max_dev=float("nan"), max_res=-1,
                   n_pairs=0, pepLDDT=float("nan"), tgtLDDT=float("nan"),
                   pTM=float("nan"), ipTM=float("nan"), iPAE_A=float("nan"), iPAE_n=float("nan"),
                   note="")
        try:
            cif = parse_cif(os.path.join(args.cif_dir, pid + ".cif"))
            pep_cands = []
            for ch, resd in cif.items():
                lst = chain_list(resd)
                if len(lst) == len(r["pep_seq"]) and "".join(x[1] for x in lst) == r["pep_seq"]:
                    pep_cands.append((ch, lst))
            if not pep_cands:
                row["note"] = "pep_chain_not_found"; out.append(row); continue

            # AF2 prediction files
            pats = [os.path.join(fold, "**", pid + "_*unrelaxed_rank_001*.pdb"),
                    os.path.join(fold, pid + "_*unrelaxed_rank_001*.pdb"),
                    os.path.join(fold, "**", "**", pid + "_*unrelaxed_rank_001*.pdb")]
            cand = []
            for p in pats:
                cand += glob.glob(p, recursive=True)
            cand = sorted(set(cand))
            if not cand:
                row["note"] = "no_af2_pdb"; out.append(row); continue
            af2_pdb = parse_pdb(cand[0])
            af2_pep_ch = None; af2_tgt_ch = None
            for ch, resd in af2_pdb.items():
                if len(resd) == r["pep_len"] and af2_pep_ch is None:
                    af2_pep_ch = ch
            for ch, resd in af2_pdb.items():
                if ch == af2_pep_ch:
                    continue
                if len(resd) >= r["pep_len"]:
                    af2_tgt_ch = ch
            if af2_pep_ch is None or af2_tgt_ch is None:
                row["note"] = "af2_chain_not_found"; out.append(row); continue
            af2_pep = pdb_list(af2_pdb, af2_pep_ch)
            af2_tgt = pdb_list(af2_pdb, af2_tgt_ch)

            row["af2_CN"] = float(math.dist(af2_pep[0][2]["N"], af2_pep[-1][2]["C"]))
            row["af2_CACA"] = float(math.dist(af2_pep[0][2]["CA"], af2_pep[-1][2]["CA"]))
            ap_pep = ca(af2_pep)

            # try every (crystal peptide chain, crystal target chain) pair and
            # keep the one whose target superposition gives the lowest peptide RMSD
            best = None
            for pep_ch, pep_lst in pep_cands:
                for ch, resd in cif.items():
                    if ch == pep_ch:
                        continue
                    lst = chain_list(resd)
                    seq = "".join(x[1] for x in lst)
                    pairs = needle(seq, r["tgt_seq"], match=2, mismatch=-1, gap=-2)
                    m = [(i, j) for i, j in pairs
                         if seq[i] == r["tgt_seq"][j] and "CA" in lst[i][2]]
                    if len(m) < 20:
                        continue
                    P = np.array([lst[i][2]["CA"] for i, j in m], dtype=float)
                    Q = np.array([af2_tgt[j][2]["CA"] for i, j in m], dtype=float)
                    R, t = kabsch(P, Q)
                    cry_tr = ca(pep_lst) @ R.T + t
                    n = min(len(cry_tr), len(ap_pep))
                    d = np.linalg.norm(cry_tr[:n] - ap_pep[:n], axis=1)
                    sc = float(np.sqrt((d * d).mean()))
                    if best is None or sc < best[0]:
                        best = (sc, pep_ch, pep_lst, ch, len(m), cry_tr, d, n)
            if best is None:
                row["note"] = "tgt_chain_not_found"; out.append(row); continue
            _, pep_ch, pep_lst, tgt_ch, npairs, cry_tr, d, n = best
            row["n_pairs"] = npairs
            first, last = pep_lst[0], pep_lst[-1]
            row["cryst_CN"] = float(math.dist(first[2]["N"], last[2]["C"]))
            row["cryst_CACA"] = float(math.dist(first[2]["CA"], last[2]["CA"]))
            row["rms_all"] = rms(cry_tr[:n], ap_pep[:n])
            lo, hi = (2, n - 2) if n >= 9 else (1, n - 1)
            row["rms_core"] = rms(cry_tr[lo:hi], ap_pep[lo:hi])
            row["rms_core3"] = rms(cry_tr[2:n - 2], ap_pep[2:n - 2]) if n >= 10 else float("nan")
            term = [d[0], d[n - 1]]
            row["rms_term"] = float(np.sqrt(np.mean(np.square(term))))
            k = int(np.argmax(d))
            row["max_dev"] = float(d[k]); row["max_res"] = k + 1

            # scores json
            spats = [os.path.join(fold, "**", pid + "_*scores_rank_001*.json"),
                     os.path.join(fold, pid + "_*scores_rank_001*.json"),
                     os.path.join(fold, "**", "**", pid + "_*scores_rank_001*.json")]
            sc = []
            for p in spats:
                sc += glob.glob(p, recursive=True)
            sc = sorted(set(sc))
            if sc:
                j = json.load(open(sc[0], encoding="utf-8"))
                pl = np.array(j["plddt"], dtype=float)
                npep = r["pep_len"]
                row["pepLDDT"] = float(pl[:npep].mean()) if len(pl) >= npep else float("nan")
                row["tgtLDDT"] = float(pl[npep:].mean()) if len(pl) > npep else float("nan")
                row["pTM"] = float(j.get("ptm", float("nan")))
                row["ipTM"] = float(j.get("iptm", float("nan")))
                pae = j.get("pae")
                if pae is not None:
                    pae = np.array(pae, dtype=float)
                    if pae.ndim == 2 and pae.shape[0] > npep:
                        ipa = float(pae[:npep, npep:].mean())
                        row["iPAE_A"] = ipa
                        row["iPAE_n"] = ipa / 32.0
            row["note"] = "ok"
        except Exception as ex:
            row["note"] = "ERR:" + type(ex).__name__ + ":" + str(ex)[:60]
        out.append(row)

    cols = ["id", "pep_len", "tgt_len", "pep_seq", "cryst_CN", "cryst_CACA",
            "af2_CN", "af2_CACA", "rms_all", "rms_core", "rms_core3", "rms_term",
            "max_dev", "max_res", "n_pairs", "pepLDDT", "tgtLDDT", "pTM", "ipTM",
            "iPAE_A", "iPAE_n", "note"]
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("\t".join(cols) + "\n")
        for r in out:
            vals = []
            for c in cols:
                v = r.get(c, "")
                if isinstance(v, float):
                    vals.append("%.3f" % v if not math.isnan(v) else "nan")
                else:
                    vals.append(str(v))
            f.write("\t".join(vals) + "\n")
    print("wrote %d rows -> %s" % (len(out), args.out))
    for r in out:
        print(r["id"], r["note"], "rms_core=%.2f" % r["rms_core"] if not math.isnan(r["rms_core"]) else "rms_core=nan")


if __name__ == "__main__":
    main()
