# RFpeptides 澶嶇幇锛欸ABARAP 鐜偨浠庡ご璁捐锛堣绠楅儴鍒嗭級

瀵?*De novo design of macrocyclic peptide binders*
锛圧ettie, Juergens, Adebomi et al., **Nature Chemical Biology** 2025, 21, 1948鈥?956,
doi: [10.1038/s41589-025-01929-w](https://doi.org/10.1038/s41589-025-01929-w)锛?涓?**RFpeptides** 娴佺▼鐨勭嫭绔嬭绠楀鐜般€?
浠ヤ汉 **GABARAP**锛堣嚜鍣浉鍏宠泲鐧斤紝PDB [7ZKR](https://www.rcsb.org/structure/7ZKR) 閾?A锛変负闈剁偣锛屼粠闈剁偣缁撴瀯鍑哄彂锛?璧板畬 7 涓绠楅樁娈碉細

```
RFD3 楠ㄦ灦鐢熸垚  鈫? ProteinMPNN 搴忓垪璁捐 鈫?FastRelax 鐜寲绮句慨 脳4 杞? 鈫? PyRosetta 鐗╃悊鎵撳垎
      鈫? 缁撴瀯鑱氱被  鈫? ColabFold / AlphaFold2 鑷唇鎬ч獙璇? 鈫? 鍑犱綍涓€鑷存€? 鈫? 鏈€缁堝€欓€夎瘎浠?```

> 鈿狅笍 **鏈粨搴撳彧鍋氬埌"璁＄畻鍊欓€?銆傛病鏈夋箍瀹為獙**锛堝悎鎴?/ SPR / 鏅朵綋瀛︼級銆?> 閫氳繃鍏ㄩ儴鍒ゆ嵁鍙唬琛?鑷唇 + 鐪嬭捣鏉ュ悎鐞?锛?*涓嶇瓑浜庤繖鏉¤偨鐪熺殑鑳界粨鍚?*銆?
---

## 缁撴灉涓€瑙?
| 闃舵 | 鍐呭 | 瑙勬ā | 缁撴灉 |
|---|---|---|---|
| 0 闈剁偣鍑嗗 | GABARAP锛孭DB 7ZKR 閾?A锛屽垹鍘婚摼 B 璁功鑲?| 115 娈嬪熀锛坙abel 3鈥?17锛?| 6 涓?hotspot 浣嶇偣 |
| 1 楠ㄦ灦鐢熸垚 | RFD3 1.0.0锛堝唴缃幆褰㈢浉瀵逛綅缃紪鐮侊級 | 200 涓?12-鑲界幆鐘堕鏋?+ GABARAP 澶嶅悎鐗?| 鍗曟潯 5鈥? 鍒嗛挓锛?8 鏍?CPU锛?|
| 2 搴忓垪璁捐 | ProteinMPNN 鈫?FastRelax 脳4 杞?| 200 脳 4 = **800 鏉¤璁?* | 鐜棴鍚?**800/800**锛孋鈥揘 = 1.327鈥?.330 脜 |
| 3 鐗╃悊鎵撳垎 | PyRosetta `InterfaceAnalyzerMover` | 800 鏉?| 745 鏉?dG < 0锛?5 鏉￠潪璐熷墧闄わ級 |
| 4 鑱氱被鍘诲啑浣?| 闈剁偣鍙犲悎鍚庤偨閾?C伪 RMSD锛岃椽蹇?0.5 脜 | 800 鈫?**342 绨?* | 鏈€澶х皣 30 鏉★紝鍗曚緥 176 涓?|
| 5 鑷唇鎬ч獙璇?| ColabFold AF2-multimer v3锛堝眬閮?UniRef30 MSA锛?| 40 涓皣浠ｈ〃 | 2 鏉¤繃 ipTM / 鑲?pLDDT / iPAE 涓夐」 |
| 6 鍑犱綍涓€鑷存€?| 闈剁偣鍙犲悎鍚庤璁?vs AF2 鐨勮偨閾?C伪 鍋忓樊 | 40 鏉?| 1 鏉?`rms_core 鈮?2 脜` |
| 7 鏈€缁堣瘎浠?| 鍥涢」鍒ゆ嵁 + 鎺掑簭 | 40 鏉?| **1 鏉?PASS锛坈001锛?*锛歚DGYYDIVTGEII` |

**鍞竴閫氳繃鍥涙潯鍒ゆ嵁鐨勫€欓€?*锛圼final_candidates.tsv](results/tables/final_candidates.tsv)锛夛細

| tag | 搴忓垪 | dG (kcal/mol) | ipTM | 鑲?pLDDT | iPAE 褰掍竴 | 鏍稿績 rmsd (脜) | 绾у埆 |
|---|---|---|---|---|---|---|---|
| **c001** | `DGYYDIVTGEII` | **鈭?2.33** | 0.880 | 88.49 | 0.1814 | 0.81 | **A锛圥ASS锛?* |
| c040 | `EGILDLETGEIY` | 鈭?3.27 | 0.900 | 90.68 | 0.1558 | 8.74 | C |

> c040 璇存槑浜?*涓轰粈涔堜笉鑳藉彧鐪?AlphaFold 缃俊搴?*锛氬畠鐨?ipTM / pLDDT / iPAE 閮芥瘮 c001 濂斤紝
> 浣?AF2 棰勬祴鍑烘潵鐨勮偨鍜岃璁℃瀯璞″樊浜?8.74 脜銆傚繀椤诲彔鍔犲嚑浣曚竴鑷存€ц繖涓€鍏炽€?> 鍚屾椂锛宒G 鎺掑悕涓?ipTM 鎺掑悕鍦?40 鏉′笂 **Spearman 蟻 = 鈭?.05**锛氫袱濂楁寚鏍囧嚑涔庢浜わ紝璋佷篃涓嶈兘鏇夸唬璋併€?
鍒ゆ嵁锛?
| 鎸囨爣 | 鍒ゆ嵁 | 鍚箟 |
|---|---|---|
| `ipTM` | 鈮?0.70 | AF2 瀵?鐣岄潰鐩稿浣嶇疆"鐨勭疆淇″害 |
| 鑲芥 `pLDDT` | 鈮?80 | 杩欐潯鑲借嚜韬兘涓嶈兘鎶樻垚纭畾缁撴瀯 |
| `iPAE 褰掍竴` | 鈮?0.25 | 鑲矫楅澏鐐瑰尯鍧?PAE 鍧囧€?梅 32锛堣鏂?GABARAP 鐢?0.13锛?|
| 鑲介摼鏍稿績 C伪 `rmsd` | 鈮?2.0 脜 | 闈剁偣鍙犲悎鍚庯紝AF2 棰勬祴 vs 璁捐鏋勮薄锛堟畫鍩?3鈥?0锛?|

---

## 浠撳簱缁撴瀯

```
.
鈹溾攢鈹€ README.md                    鏈枃浠?鈹溾攢鈹€ LICENSE                      MIT锛堜唬鐮侊級
鈹溾攢鈹€ CITATION.cff                 寮曠敤淇℃伅
鈹溾攢鈹€ pipeline/                    鈽?鍙墽琛屾祦绋嬶紙绉嶅瓙锛?鈹?  鈹溾攢鈹€ bootstrap.sh             浠庨浂閲嶅缓鐜锛? 涓?conda env + 鏉冮噸锛堝彲閫?UniRef30锛?鈹?  鈹溾攢鈹€ install.sh               鎶婅剼鏈儴缃插埌宸ヤ綔鏍?$HOME/rfpeptides
鈹?  鈹溾攢鈹€ run_target.sh            涓冮樁娈典富鎺э紙鏂偣缁窇銆侀澏鐐规牎楠屻€佸苟琛岃皟搴︼級
鈹?  鈹溾攢鈹€ README.md                鍙傛暟 / 杈撳嚭鐩綍 / FAQ / 涓庤鏂囩殑宸窛
鈹?  鈹溾攢鈹€ scripts/                 11 涓?Python 鑴氭湰锛堣涓嬶級
鈹?  鈹溾攢鈹€ targets/                 闈剁偣 JSON + 鑷甫 7ZKR.cif + 鎹㈤澏鐐硅鏄?鈹?  鈹斺攢鈹€ ...
鈹溾攢鈹€ results/                     杞婚噺缁撴灉锛堣〃鏍?/ 鍥?/ 澶存潯鍊欓€夌粨鏋勶級
鈹?  鈹溾攢鈹€ README.md                鈽?姣忓紶琛ㄦ瘡涓€鍒楁槸浠€涔堟剰鎬?鈹?  鈹溾攢鈹€ tables/                  800 鏉℃墦鍒嗐€佽仛绫汇€?0 鏉?AF2 涓庢渶缁堟帓鍚?鈹?  鈹溾攢鈹€ structures/top2/         c001 / c040 鐨勮璁＄粨鏋?+ AF2 棰勬祴缁撴瀯
鈹?  鈹斺攢鈹€ figures/                 c001 / c040 鐨?PyMOL 娓叉煋鍥?鈹溾攢鈹€ docs/                        鐜閲嶅缓鎵嬪唽锛圞B锛夈€佹枃妗ｇ储寮?鈹溾攢鈹€ env/                         3 涓?conda 鐜鐨?pip / conda 蹇収锛堢函鏂囨湰锛?鈹斺攢鈹€ .github/workflows/ci.yml     bash -n + py_compile + JSON 鏍￠獙
```

`pipeline/scripts/` 涓€瑙堬細

| 鑴氭湰 | 浣滅敤 |
|---|---|
| `check_target.py` | 闈剁偣 JSON 9 绫婚妫€锛坈ontig/閾?缂栧彿/hotspot锛?|
| `prep_structure.py` | CIF 鈫?PDB 娓呮礂锛堝幓 OXT銆佸幓姘€佸姞 TER锛?|
| `run_relax.py` | PyRosetta 鐜寲 + FastRelax锛坄PeptideCyclizeMover` + beta_nov16锛?|
| `calc_metrics.py` | `InterfaceAnalyzerMover`锛歞G_separated銆乨SASA_int銆佺晫闈㈡畫鍩烘暟绛?|
| `cluster_designs.py` | 闈剁偣鍙犲悎 + 寰幆鎺掑垪鏋氫妇 + 0.5 脜 璐績鑱氱被 |
| `af2_report.py` | 姹囨€?ColabFold 鐨?pLDDT / PAE / pTM / ipTM 鈫?琛?|
| `geom_rmsd.py` | 璁捐 vs AF2 鐨勮偨閾?C伪 鍋忓樊锛坮ms_all12 / rms_core / res1_share锛?|
| `final_report.py` | 鍚堝苟鍏ㄩ儴鎸囨爣 鈫?鍒嗙骇 鈫?`final_candidates.tsv` / `鎵撳垎璇勪环.md` |
| `collect_final.py` | 姹囨€诲悇杞?sequence / confidence / recovery |
| `viz_clusters.py` | 鑱氱被缁撴灉 HTML 鍥?|
| `viz_clusters_mpl.py` | 鑱氱被缁撴灉 6 寮?matplotlib PNG |

---

## 蹇€熷紑濮?
瑕佹眰锛歀inux锛堝湪 CentOS 7.6 / glibc 2.17 / 28 鐗╃悊鏍?/ 1 TB 鍐呭瓨 / **鏃?GPU** 涓婂疄娴嬶級锛?绾?15 GB 纾佺洏锛堜笉鍚暟鎹簱锛涘甫鏁版嵁搴?鈮?600 GB锛夛紝闇€瑕佸缃戙€?
```bash
git clone <repo-url> rfpeptides-gabarap-repro
cd rfpeptides-gabarap-repro/pipeline

# 1) 寤虹幆澧冿紙Miniconda + PyRosetta + RFD3/torch CPU + ColabFold + 鏉冮噸锛夆€斺€?绾?1鈥? 灏忔椂
bash bootstrap.sh
#    闇€瑕佸仛 AF2 鑷唇鎬ч獙璇佹椂锛岃繛 UniRef30 涓€璧疯锛?02.9 GB 涓嬭浇 鈫?580 GB 纾佺洏锛?1鈥? 灏忔椂锛?#    bash bootstrap.sh --with-db
#    宸叉湁鍒鐨?UniRef30 搴擄紙瑙ｅ帇+寤虹储寮曡繃锛夊彲鐩存帴澶嶇敤锛屼笉涓嬭浇锛?#    bash bootstrap.sh --with-db --db-src=$HOME/old_root/db
#    宸叉湁鍘嬬缉鍖咃紙uniref30_2302.tar.gz锛?02,918,187,842 B锛変篃鍙斁 $RFP_ROOT/db/ 鍐嶈窇 --with-db锛屼細璺宠繃涓嬭浇

# 2) 鏍￠獙闈剁偣
bash run_target.sh gabarap --check

# 3) 鍐掔儫娴嬭瘯锛堢害 15 鍒嗛挓锛岄獙璇侀€氳矾锛涗笉璺?AF2锛?bash run_target.sh gabarap --n-backbones 4 --rounds 2 --top 8 --to 4

# 4) 姝ｅ紡璺戯紙绾?21 灏忔椂鍚?AF2锛氶鏋?6.5 h + 鍥涜疆 4.2 h + 鎵撳垎 18 min + AF2 10 h / 40 鏉★級
nohup bash run_target.sh gabarap --n-backbones 200 --rounds 4 --jobs 4 --threads 7 \
      > output/gabarap.log 2>&1 &
```

- 榛樿宸ヤ綔鏍圭洰褰?**`$HOME/rfpeptides`**锛坄export RFP_ROOT=$HOME/your_root` 鍙敼锛夈€?- 杈撳嚭鍦?`$HOME/rfpeptides/output/gabarap/`锛岀洰褰曞惈涔夎 [pipeline/README.md](pipeline/README.md)銆?- 鎹㈤澏鐐癸細鍐欎竴涓?JSON锛宍bash run_target.sh mdm2 --json ~/my_work/mdm2.json --check`锛岃
  [pipeline/targets/README.md](pipeline/targets/README.md)銆?
> **娉ㄦ剰**锛歚7ZKR` 閾?A 鍦?PDBe 涓湁涓ゅ缂栧彿锛歚auth_seq_id` 1鈥?15 涓?`label_seq_id` 3鈥?17銆?> RFD3 鐨?contig 鐢?**label**锛坄A3-117`锛夛紝hotspot 涔熷啓 label锛坄A48/A50/A51/A52/A62/A65`锛夈€?> 璁烘枃姝ｆ枃鐢?auth 缂栧彿锛?6/48/49/50/60/63锛夛紝SI 鐢?label銆傚啓閿欐椂 RFD3 **涓嶄細鎶ラ敊锛屽彧浼氶潤榛樺亸绉?2 涓畫鍩?*鈥斺€?> `check_target.py` 涓撻槻杩欎竴鏉°€?
---

## 澶嶇幇瑕嗙洊搴︼紙涓庤鏂?Stage 瀵圭収锛?
| 璁烘枃 Stage | 鏈粨搴?| 璇存槑 |
|---|---|---|
| 0 闈剁偣鍑嗗 | 鉁?| GABARAP / 7ZKR 閾?A / 6 涓?hotspot |
| 1 楠ㄦ灦鐢熸垚锛圧Fdiffusion + 鐜舰缂栫爜锛?| 鉁?绛変环 | **RFD3 1.0.0** 鍐呯疆鍚屼竴濂?cyclic relative-position encoding锛堝畼鏂规枃妗ｅ啓鏄?follows RFpeptides锛?|
| 2 ProteinMPNN + FastRelax 脳4 杞?| 鉁?鍚?| beta_nov16銆乤rg_cation_pi 脳3銆乣PeptideCyclizeMover` + FastRelax repeats=3 |
| 3 AfCycDesign 鑷唇鎬ч獙璇?| 鈿狅笍 鏇夸唬 | **ColabFold / AF2-multimer v3**锛堢嚎鎬ц偨琛ㄧず锛屾棤鐜舰缂栫爜锛夛紱鍙獙 top 40 绨囦唬琛?|
| 4 ddG / SAP / CMS | 鈿狅笍 閮ㄥ垎 | PyRosetta 2024.39 鏃?`sap`銆乣contact_molecular_surface` 鎵撳垎椤?鈫?鍙湁 dG + 鐣岄潰鍑犱綍 |
| 5 鑱氱被鍘诲啑浣欙紙0.5 脜锛?| 鉁?鍚?| 闈剁偣鍙犲悎 + 12 绉嶅惊鐜帓鍒楀彇鏈€灏?C伪 RMSD锛岃椽蹇冭仛绫?|
| 6鈥? 鍚堟垚 / SPR / 瀹氶噺 / 鏅朵綋 | 鉂?| 鏃犲疄楠屾潯浠?|
| 10 MSA 鍥為【鎬ч獙璇?| 鉂?| 鍙敤 colabfold_search 鐨?MSA 琛?|

**瑙勬ā宸窛**锛氳鏂?20,000 楠ㄦ灦 脳 4 杞?= 80,000 璁捐锛涙湰浠撳簱 200 脳 4 = 800锛?*鎭板ソ 1%**锛?婕忔枟姣斾緥涓庤鏂囦竴鑷达紙璁烘枃 80,000 鈫?335 鈫?80 绨?鈫?13 鍚堟垚 鈫?6 缁撳悎 鈫?2 楂樹翰鍜岋級銆?
---

## 鏁版嵁 / 鏉冮噸 / 鏁版嵁搴擄紙涓嶈繘 git锛?
| 椤圭洰 | 澶у皬 | 鑾峰彇鏂瑰紡 |
|---|---|---|
| RFD3 鏉冮噸 `rfd3_latest.ckpt` | 2.5 GB | `foundry install rfd3 --checkpoint-dir ckpt/`锛坆ootstrap 鑷姩鍋氾級 |
| ProteinMPNN 鏉冮噸 | 6鈥?1 MB | `foundry install proteinmpnn ligandmpnn solublempnn` |
| conda 鐜锛坧yro / rfd3 / cf锛?| 鈮?11 GB | `bootstrap.sh` 閲嶅缓锛堝揩鐓ц `env/`锛?|
| UniRef30 2302锛圓F2 鐨?MSA 鐢級 | 102.9 GB 鍘嬬缉 鈫?鈮?580 GB | `bootstrap.sh --with-db`锛堜笅杞藉苟寤虹储寮曪級锛涙垨 `--db-src=/old/db` 澶嶇敤锛涙垨鎶?tar.gz 鏀惧埌 `$RFP_ROOT/db/` 鍐嶈窇锛堣烦杩囦笅杞斤級 |
| 800 鏉?relaxed PDB | 鈮?136 MB | 鍦ㄦ湇鍔″櫒 `$RFP_ROOT/pipeline/runs/gabarap/`锛屾垨閲嶈窇 Stage1鈥? |
| 涓や釜鏂囨。 PDF | 0.5 + 0.6 MB | 鏈殢浠撳簱鍙戝竷锛堝惈鍐呴儴鍦板潃锛岃 docs/README.md锛?|

**鍗曞簭鍒楁ā寮忕殑 AF2 涓嶅彲鐢?*锛氫笉涓嬭浇 MSA 鐩存帴 `--msa-mode single_sequence` 鏃讹紝
鐪熷疄鏅朵綋澶嶅悎鐗?9HGD 鐨?ipTM锛?.060锛夊弽鑰屼綆浜庡€欓€夛紙0.07鈥?.11锛夛紝鏂规硶姣棤鍖哄垎鍔涖€?鍥犳 Stage5 蹇呴』甯?UniRef30 MSA锛沗--skip-af2` 鍙互璺宠繃杩欎竴姝ャ€?
瀵圭収缁勶紙鏍″噯鍏艰礋瀵圭収锛屽潎涓哄悓涓€濂?AF2 璁剧疆锛夛細

| 鏍锋湰 | ipTM | 鑲?pLDDT | 璇存槑 |
|---|---|---|---|
| POS 9HGD锛堢湡瀹炴櫠浣?GAB_D23锛?| 0.890 | 鈥?| 闃虫€у鐓?|
| NEG scrambled锛堟墦涔卞簭锛?| 0.820 | 鈥?| 鍙潬 ipTM 涓嶅鈥斺€旀墦涔卞簭涔熻兘 0.82 |
| BAD锛堝樊璁捐锛?| 0.310鈥?.350 | 30鈥?8 | 闃存€?|
| c001锛堟渶缁堝€欓€夛級 | 0.880 | 88.5 | 鍗曢」涓庨槼鎬х浉褰擄紝浣嗗嚑浣?rmsd 0.81 脜 |

---

## 寮曠敤

璁烘枃锛?
> Rettie, S., Juergens, D., Adebomi, V. et al. *De novo design of macrocyclic peptide binders.*
> Nature Chemical Biology **21**, 1948鈥?956 (2025). https://doi.org/10.1038/s41589-025-01929-w

鏈粨搴撶殑寮曠敤瑙?[CITATION.cff](CITATION.cff)銆?
## 璁稿彲涓庤嚧璋?
- 鏈粨搴撲唬鐮侊細MIT锛堣 [LICENSE](LICENSE)锛夈€?- 绗笁鏂瑰伐鍏峰悇鏈夎嚜宸辩殑璁稿彲锛?  - **PyRosetta** 鈥斺€?瀛︽湳鍏嶈垂銆佸晢鐢ㄩ渶璐拱璁稿彲锛圠ICENSE.PyRosetta.md锛夈€?  - **RoseTTAFold / RFdiffusion / RF3 / rc-foundry** 鈥斺€?BSD-3锛圧osettaCommons锛夈€?  - **ProteinMPNN** 鈥斺€?MIT銆?  - **ColabFold / AlphaFold** 鈥斺€?Apache 2.0 / CC-BY-4.0銆?  - **PDB 7ZKR** 鈥斺€?缁撴瀯鏁版嵁 CC0銆?- 璁烘枃鍘熸枃涓?SI 鏈殢浠撳簱鍒嗗彂锛涜閫氳繃 DOI 鑾峰彇銆?