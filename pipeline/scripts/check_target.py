#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
check_target.py —— 在跑 Stage1 之前校验 RFD3 输入 JSON。

能提前抓到的错误（这些错误会让 Stage1 空跑 6 小时才报 0 个骨架）：
  * JSON 语法错误 / 顶层结构不对
  * input 指向的结构文件不存在、打不开、里面没有原子
  * contig 里的链在结构里不存在、残基范围超出结构
  * select_hotspots 里的残基或原子名在结构里不存在
  * cyclic_chains 与 contig 组件顺序推出来的链号不一致（写错不报错，只是静默不环化）
  * 路径含非 ASCII 字符（RFD3 的 Hydra 会抛 LexerNoViableAltException）

用法:
  python3 check_target.py targets/gabarap.json
  python3 check_target.py my_own.json

退出码: 0 = 通过（可能有警告）  2 = 有致命错误
兼容 Python 3.6+（CentOS 7 自带 3.6.8）
"""

import sys
import os
import re
import json
import gzip

NEED = ("input", "contig")
OPT = ("cyclic_chains", "select_hotspots", "dialect")


# --------------------------------------------------------------------------- #
#  读取结构文件（mmCIF / CIF.GZ / PDB），返回
#      residues = { label_chain: { label_seq_id: {"comp":..., "auth":..., "atoms": set()} } }
#      chain_alias = { auth_chain: set(label_chain) }
# --------------------------------------------------------------------------- #
def read_structure(path):
    residues = {}
    alias = {}
    n_atoms = 0

    if path.lower().endswith((".cif", ".cif.gz", ".mmcif")):
        opener = gzip.open if path.lower().endswith(".gz") else open
        cols = []
        with opener(path, "rt", errors="ignore") as fh:
            for line in fh:
                if line.startswith("_atom_site."):
                    cols.append(line.strip()[len("_atom_site."):])
                    continue
                if not cols:
                    continue
                if not line.startswith(("ATOM", "HETATM")):
                    if line.startswith("#"):
                        break
                    continue
                f = line.split()
                if len(f) < len(cols):
                    continue
                rec = dict(zip(cols, f))
                if rec.get("group_PDB") != "ATOM":
                    continue
                lch = rec.get("label_asym_id", "")
                ach = rec.get("auth_asym_id", lch) or lch
                lseq = rec.get("label_seq_id", ".") or "."
                aseq = rec.get("auth_seq_id", lseq) or lseq
                if not lseq.isdigit():
                    continue
                n_atoms += 1
                d = residues.setdefault(lch, {}).setdefault(
                    int(lseq), {"comp": rec.get("label_comp_id", "?"),
                                "auth": aseq, "atoms": set()})
                d["atoms"].add(rec.get("label_atom_id", ""))
                alias.setdefault(ach, set()).add(lch)

    elif path.lower().endswith((".pdb", ".ent")):
        opener = gzip.open if path.lower().endswith(".gz") else open
        with opener(path, "rt", errors="ignore") as fh:
            for line in fh:
                if not line.startswith("ATOM"):
                    continue
                ch = line[21]
                resi = line[22:26].strip()
                if not resi.lstrip("-").isdigit():
                    continue
                n_atoms += 1
                d = residues.setdefault(ch, {}).setdefault(
                    int(resi), {"comp": line[17:20].strip(),
                                "auth": resi, "atoms": set()})
                d["atoms"].add(line[12:16].strip())
                alias.setdefault(ch, set()).add(ch)
    else:
        raise ValueError("不支持的结构格式（只认 .cif/.cif.gz/.pdb）: %s" % path)

    return residues, alias, n_atoms


# --------------------------------------------------------------------------- #
#  解析 contig，推出各组件对应的链号
#     dialect 2: 逗号分隔, 例如 "12,/0,A3-117"
#     dialect 1: 空格分隔, 例如 "12-18 0 A1-113 0"
#   组件按出现顺序依次分配链号 A, B, C, ...
# --------------------------------------------------------------------------- #
def parse_contig(contig, dialect):
    sep = r"," if str(dialect) == "2" else r"\s+"
    parts = [p for p in re.split(sep, contig.strip()) if p]
    out = []
    letter = 0
    for p in parts:
        # 断点只有两种写法：dialect 2 的 "/0" 和 dialect 1 的 "0"
        # 注意不能把裸数字 "12"（= 从头设计 12 个残基）误判成断点
        if re.match(r"^/?0$", p):
            continue
        ch = chr(ord("A") + letter)
        letter += 1
        if re.match(r"^\d+(-\d+)?$", p):
            out.append((ch, p, "de_novo"))
        else:
            m = re.match(r"^([A-Za-z])(-?\d+)-(-?\d+)$", p)
            if m:
                out.append((ch, p, "from_input", m.group(1),
                            int(m.group(2)), int(m.group(3))))
            else:
                m = re.match(r"^([A-Za-z])(-?\d+)$", p)
                if m:
                    out.append((ch, p, "from_input", m.group(1),
                                int(m.group(2)), int(m.group(2))))
                else:
                    out.append((ch, p, "unknown"))
    return out


# --------------------------------------------------------------------------- #
def check_one(spec_name, spec, errs, warns, notes):
    tag = "[%s] " % spec_name

    for k in NEED:
        if k not in spec:
            errs.append(tag + '缺少必需字段 "%s"' % k)
    if any("缺少必需字段" in e for e in errs if e.startswith(tag)):
        return

    # ---- input ----
    inp = str(spec["input"])
    if "__RFP_ROOT__" in inp:
        errs.append(tag + "input 里还有未展开的占位符 __RFP_ROOT__ —— "
                         "先运行 bash install.sh（它会替换成真实路径）")
        return
    if not os.path.isfile(inp):
        errs.append(tag + 'input 指向的文件不存在: %s' % inp)
        return
    if re.search(r"[^\x20-\x7e]", inp):
        errs.append(tag + "input 路径含非 ASCII 字符，RFD3 会抛 Hydra 异常: %s" % inp)
        return

    try:
        residues, alias, n_atoms = read_structure(inp)
    except Exception as e:
        errs.append(tag + "读不了结构文件: %s (%s)" % (inp, e))
        return
    if n_atoms == 0:
        errs.append(tag + "结构文件里没有 ATOM 记录: %s" % inp)
        return
    notes.append(tag + "结构: %s（%d 个原子，链 %s）"
                 % (os.path.basename(inp), n_atoms, ", ".join(sorted(residues))))

    # ---- contig ----
    dialect = spec.get("dialect", 2)
    comps = parse_contig(str(spec["contig"]), dialect)
    if not comps:
        errs.append(tag + "contig 解析不出任何组件: %s" % spec["contig"])
        return
    notes.append(tag + "contig 链路映射: " + "  ".join(
        "%s<-%s" % (c[0], c[1]) for c in comps))

    denovo = [c for c in comps if c[2] == "de_novo"]
    if not denovo:
        warns.append(tag + "contig 里没有发现「纯数字」组件，可能不是从头设计肽段")
    elif len(denovo) > 1:
        errs.append(tag + "contig 里有多于一个从头设计组件: %s"
                    % ", ".join(c[1] for c in denovo))

    for c in comps:
        if c[2] != "from_input":
            continue
        src_ch, lo, hi = c[3], c[4], c[5]
        if src_ch not in residues:
            if src_ch in alias:
                src_ch = sorted(alias[src_ch])[0]
            else:
                errs.append(tag + "contig 引用的链 %s 在结构里不存在（可用: %s）"
                            % (c[3], ", ".join(sorted(residues))))
                continue
        have = sorted(residues[src_ch])
        miss = [r for r in range(lo, hi + 1) if r not in residues[src_ch]]
        if miss:
            errs.append(tag + "contig 里链 %s 的残基 %d-%d 有 %d 个在结构里不存在（结构范围 %d-%d）"
                        % (c[3], lo, hi, len(miss), have[0], have[-1]))

    # ---- cyclic_chains ----
    cyc = spec.get("cyclic_chains")
    if cyc:
        if isinstance(cyc, str):
            cyc = [cyc]
        if denovo:
            want = denovo[0][0]
            if want not in cyc:
                warns.append(tag + "cyclic_chains=%s 与 contig 推出来的肽链号 %s 不一致"
                             " —— 不会报错，但肽不会被环化" % (cyc, want))
            else:
                notes.append(tag + "环化链: %s（与 contig 一致）" % want)
    else:
        warns.append(tag + "没有 cyclic_chains 字段 —— 这是线性肽设计，不是环肽")

    # ---- hotspots ----
    hs = spec.get("select_hotspots")
    if hs:
        if not isinstance(hs, dict):
            errs.append(tag + "select_hotspots 必须是 {链残基: 原子名} 的字典")
            return
        for key, atoms in hs.items():
            m = re.match(r"^([A-Za-z])?(-?\d+)$", str(key))
            if not m:
                errs.append(tag + "hotspot 键格式不对（应形如 A48）: %s" % key)
                continue
            ch = m.group(1) or sorted(residues)[0]
            rid = int(m.group(2))
            if ch not in residues:
                if ch in alias:
                    ch = sorted(alias[ch])[0]
                else:
                    errs.append(tag + "hotspot %s 的链 %s 在结构里不存在" % (key, ch))
                    continue
            if rid not in residues[ch]:
                errs.append(tag + "hotspot %s 的残基 %d 在结构里不存在" % (key, rid))
                continue
            comp = residues[ch][rid]["comp"]
            auth = residues[ch][rid]["auth"]
            for a in re.split(r"[,\s]+", str(atoms).strip()):
                if not a:
                    continue
                if a not in residues[ch][rid]["atoms"]:
                    errs.append(tag + "hotspot %s 在 %s %d(%s) 里没有原子 %s（有: %s）"
                                % (key, ch, rid, comp, a,
                                   ",".join(sorted(residues[ch][rid]["atoms"]))))
            notes.append(tag + "hotspot %s -> %s%d（auth %s）"
                         % (key, comp, rid, auth))
    else:
        notes.append(tag + "没有 select_hotspots，RFD3 将自由选择结合位点")


# --------------------------------------------------------------------------- #
def main():
    # 中文输出：Python 3.7+ 可以直接改 stdout 编码；3.6 靠 LANG 环境
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

    if len(sys.argv) < 2:
        print(__doc__)
        return 2
    path = sys.argv[1]

    print("=" * 66)
    print("  靶点配置校验: %s" % path)
    print("=" * 66)

    if not os.path.isfile(path):
        print("[ERROR] 文件不存在: %s" % path)
        return 2

    if re.search(r"[^\x20-\x7e]", os.path.abspath(path)):
        print("[ERROR] 配置文件路径含非 ASCII 字符，请放到纯英文路径下")
        return 2

    try:
        # utf-8-sig 同时兼容「带 BOM」和「不带 BOM」两种写法
        # （Windows 记事本 / PowerShell Set-Content -Encoding UTF8 都会写 BOM）
        with open(path, "r", encoding="utf-8-sig") as fh:
            data = json.load(fh)
    except Exception as e:
        print("[ERROR] JSON 解析失败: %s" % e)
        return 2

    if not isinstance(data, dict):
        print("[ERROR] 顶层必须是 {任务名: {...}} 形式的字典")
        return 2

    errs, warns, notes = [], [], []
    for name, spec in data.items():
        if name.startswith("global_"):
            continue
        if not isinstance(spec, dict):
            errs.append("[%s] 任务体必须是字典" % name)
            continue
        check_one(name, spec, errs, warns, notes)

    for n in notes:
        print("  OK   " + n)
    for w in warns:
        print("  WARN " + w)
    for e in errs:
        print("  FAIL " + e)

    print("-" * 66)
    if errs:
        print("  结果: 不通过（%d 个致命错误，%d 个警告）" % (len(errs), len(warns)))
        print("  修好上面的 FAIL 再跑 Stage1，否则会白跑几小时。")
        return 2
    print("  结果: 通过（%d 个警告）" % len(warns))
    if warns:
        print("  警告不影响运行，但请确认是你要的行为。")
    return 0


if __name__ == "__main__":
    sys.exit(main())
