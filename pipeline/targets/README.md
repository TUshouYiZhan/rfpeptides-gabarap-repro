# 靶点配置说明（换靶点看这一份）

`run_target.sh` 需要一个 **RFD3 输入 JSON**。有两种给法：

```bash
# ① 约定路径：targets/<名字>.json
bash run_target.sh gabarap

# ② 任意位置：用 --json 指过去（推荐，配置文件可以放在自己工作目录）
bash run_target.sh mdm2 --json ~/my_work/mdm2.json

# ③ 只校验不运行（改完 JSON 先来这一步）
bash run_target.sh mdm2 --json ~/my_work/mdm2.json --check
```

`--json` 给了之后，`targets/` 目录就不再参与；输出还是落在 `output/<名字>/`，
`<名字>` 取第一个位置参数（不写就用 JSON 的文件名）。

---

## 换靶点就三步

### 第 1 步：把结构文件放好

```bash
mkdir -p ~/rfpeptides/targets_data
cp /path/to/4hfz.cif ~/rfpeptides/targets_data/
```

`.cif`、`.cif.gz`、`.pdb` 都支持（大结构优先用 cif，pdb 有 80 字符行宽问题）。

### 第 2 步：写 JSON 并校验

```json
{
  "mdm2_test": {
    "dialect": 2,
    "input": "<RFP_ROOT>/targets_data/4hfz.cif",
    "contig": "12,/0,A25-109",
    "cyclic_chains": ["A"]
  }
}
```

```bash
bash run_target.sh mdm2 --json ~/my_work/mdm2.json --check
```

校验通过会打印类似：

```
  OK   [mdm2_test] 结构: 4hfz.cif（1234 个原子，链 A）
  OK   [mdm2_test] contig 链路映射: A<-12  B<-A25-109
  OK   [mdm2_test] 环化链: A（与 contig 一致）
  OK   [mdm2_test] hotspot A50 -> LYS50（auth 48）
  ----------------------------------------------------------------
  结果: 通过（0 个警告）
```

**这一步能提前抓到的错误**（都是会让 Stage1 白跑几小时的）：

| 检查项 | 举例 |
|---|---|
| JSON 语法 / 顶层结构 | 少个逗号、顶层不是 `{任务名:{...}}` |
| input 文件存在 | 路径打错、忘了上传 |
| 结构里有原子 | 文件是空的、下载不完整 |
| contig 的链存在 | 写了 `B3-117` 但结构里只有 A 链 |
| contig 的残基范围有效 | 写了 `A3-200` 但结构只到 117 位 |
| hotspot 残基存在 | `A9001` 不存在 |
| **hotspot 原子名存在** | Leu 写 `NZ`（Leu 没有 NZ，会列出该残基真实原子名） |
| **环化链与 contig 一致** | `cyclic_chains:["B"]` 但 contig 顺序推出肽是 A → **不会报错，肽只是不环化** |
| 路径非 ASCII | 中文路径会让 Hydra 抛 `LexerNoViableAltException` |

最后两条是最阴的——RFD3 自己不报错，只是结果不对。校验器会把它们抓出来。

### 第 3 步：先跑 1 条试水，再放量

```bash
bash run_target.sh mdm2 --json ~/my_work/mdm2.json --n-backbones 1 --rounds 1 --to 2
ls ~/rfpeptides/output/mdm2/01_backbone/*.cif.gz
grep -h "C-N:" ~/rfpeptides/output/mdm2/*/relaxout/relax.log
```

第 2 条命令应该看到 1 个 `.cif.gz`；第 3 条应该看到 `C-N: x -> 1.32~1.34 A`。

都对了再放量：

```bash
nohup bash run_target.sh mdm2 --json ~/my_work/mdm2.json \
      --n-backbones 200 --rounds 4 --jobs 4 --threads 7 --top 40 \
      > ~/rfpeptides/output/mdm2.log 2>&1 &
```

---

## contig 怎么写

三段式，逗号分隔（`dialect: 2`）：

```
"12,/0,A25-109"
  │  │   └── 从 input 取链 A 的第 25–109 位（靶点）
  │  └────── 两段之间无共价键。漏掉会把肽和靶点连成一条融合蛋白
  └───────── 新建一条 12 残基的肽；写 12-18 表示长度在 12–18 之间随机
```

**装配后的链号按 contig 顺序重新分配**：第一个组件 → 链 A，第二个 → 链 B。

| contig | 装配后肽 | 装配后靶点 | `cyclic_chains` 该写 |
|---|---|---|---|
| `12,/0,A25-109` | A | B | `["A"]` |
| `A25-109,/0,12` | B | A | `["B"]` |

写错不会报错，**只是肽不被环化**——`--check` 会警告这一条。

---

## 可选：热点

```json
"select_hotspots": {
  "A50": "NZ",
  "A53": "CD1,CD2",
  "A54": "OH"
}
```

- key = **结构文件里的链 + 残基号**（用 `label_seq_id`，不是 PyMOL 显示的 `auth_seq_id`）
- value = 原子名，可用 `--check` 打印出来的残基类型对照：

| 残基 | 常用原子 |
|---|---|
| Lys | `NZ` |
| Arg | `CZ`、`NH1,NH2` |
| Tyr | `OH` |
| Phe / Trp | `CZ` / `CZ2,CZ3` |
| Leu / Ile / Val | `CD1,CD2` / `CD1` / `CG1,CG2` |
| Asp / Glu | `OD1,OD2` / `OE1,OE2` |
| Ser / Thr | `OG` / `OG1` |
| His | `ND1,NE2` |

不要热点就整段删掉——RFD3 会自己在靶点表面找位点。

---

## 编号陷阱（最容易出错的一条）

mmCIF 里每个残基有两套编号：

- `label_seq_id`：按文件里出现的顺序从 1 数
- `auth_seq_id`：作者自己的编号（PyMOL 界面显示的是这个）

**RFD3 内部一律用 `label_seq_id`。** 写错不报错，只会静默偏移 2 位之类。

好消息：`--check` 会把两套编号同时打出来，直接对照就行：

```
  OK   [gab_hps] hotspot A48 -> LYS48（auth 46）
```

看到「`A48` 是 `LYS`、auth 46」就知道当前用的是 label 编号；如果你本来想指 auth 46，就说明该写 `A46`。

---

## 一个现成的模板

`gabarap.json` 是跑通过 800 条设计、200 条 AF2 验证的版本，可以直接抄：

```json
{
  "gab_hps": {
    "dialect": 2,
    "input": "<RFP_ROOT>/targets/data/7ZKR.cif",
    "contig": "12,/0,A3-117",
    "cyclic_chains": ["A"],
    "select_hotspots": {
      "A48": "NZ", "A50": "NZ", "A51": "OH",
      "A52": "CD1,CD2", "A62": "CZ", "A65": "CD1,CD2"
    }
  }
}
```

---

## 靶点选择建议

| 标准 | 建议 |
|---|---|
| 长度 | 100–200 残基（RFD3 计算量随长度增长） |
| 分辨率 | ≤ 2.5 Å |
| 链数 | 越少越好，最好只有一条 |
| 表面 | 有凹槽或疏水 patch；完全平坦的表面难度大 |
| 已知位点 | 最好有天然肽段/小分子复合物，方便定义热点和做正对照 |

参考难度排序（本论文的经验）：深凹槽（MCL1 / MDM2）< 开放浅沟（GABARAP）< 平坦表面（RbtA）。

**推荐第二个靶点：MDM2，PDB 4HFZ**（p53 转导域结合在一条 α 螺旋槽里，与 GABARAP 的浅沟互补，可检验方法对不同口袋形状的适用性）。
