# 基礎データ（公開の重みの学習に使った表）

*English summary: processed rows of the six open datasets used to train the published weights (no CC BY-SA, no non-commercial data). Each part keeps the license of its source (SMRT: Apache 2.0; HSM2, Weber, MCaRT, Wiczling group: CC BY 4.0; Zhang et al.: CC0 1.0). Since 0.2 there are also rank-only rows for the optional graph model (MassBank records under CC BY 4.0 / CC0 1.0, and a USGS public-domain method table); the tree model does not read them. Keep `../../ATTRIBUTION.md` and `../../LICENSES/Apache-2.0.txt` when you redistribute these files. Formats: CSV / gzip CSV / JSON only (no pickle).*

公開の重み（`weights/`）は、この表だけから作りました。元のファイル（約 400 MB）を取り直さなくても学習し直せるように、学習に使う行を小さな表にして同梱しています。作り直しの手順は `../README.md` の「元のデータから作り直す」。

0.2 での変更：Wiczling グループの行の掃除（下の「こちらで変えたこと」）、化合物の特徴量にイオン化の基の表（16 列）を追加、グラフのモデルだけが使う「順番だけに使う出所」の表（`rank_*`）を追加。

## ファイル

| ファイル | 中身 | 大きさ |
|---|---|---|
| `methods.csv` | 1 行 = 1 つの分析法（1,130）。出所・カラム（一般名と `weights/columns.json` の id）・カラムの性質（HSM の H〜D・logkEB）・固定相の種類・寸法・温度・流量・死時間・pH・アセトニトリルの割合・添加剤の印・勾配の表（JSON）か等組成の割合・補正を固定するか・注記 | 0.5 MB |
| `rows.csv.gz` | 1 行 = 1 つの測定（192,300）。`method_id`・`ck`（化合物の鍵＝InChIKey の前半 14 文字）・`rt_min`（勾配の保持時間、分）か `logk_iso`（等組成の log10 k）。**並びは学習の時の並び**（変えると木がわずかに変わる） | 1.9 MB |
| `compounds.csv.gz` | 1 行 = 1 つの化合物（83,890。木の学習の行にある物 80,972 と、順番だけに使う出所にだけある物 2,918）。標準の SMILES と、`js/features.js` で計算した特徴量：記述子 41（`d_`、小数 4 桁）・官能基の数 56（`g_`）・イオン化の規則ごとの数 30（`ion_`）とイオン化の基の表 16（`ion_tab_pka_1〜8`・`ion_tab_type_1〜8`、0.2 から）・512 ビットの指紋（`fp`、16 進。予測の幅の分割に使う） | 14.8 MB |
| `stock.csv` | ページのストックの化合物 102 種（こちらで作った名前 → 構造の表と、その特徴量） | 0.05 MB |
| `wiczling_removed.csv.gz` | 0.2 の掃除で外した Wiczling グループの行（5,940 行・168 化合物。`method_id`・`ck`・`rt_min`・`reason`＝下の規則の番号。`235` は規則 2・3・5 のすべてに当たった物）。`scripts/build_from_raw.py` は既定でこの表のとおりに外す | 0.04 MB |
| `rank_methods.csv` | 順番だけに使う出所の分析法（19。MassBank の CC BY 4.0・CC0 1.0 の記録の 17 と、USGS の 2）。形は `methods.csv` と同じ。カラムは一般名（記録の文から HSM2 の近い物を選んだ物は `column_match` が `approx`、決められない物は C18 の中央値で `none`） | 0.01 MB |
| `rank_rows.csv.gz` | 順番だけに使う出所の測定（5,587 行・3,601 化合物）。形は `rows.csv.gz` と同じ。**木のモデルは読まない**（`train/gpu/` のグラフのモデルだけが、同じ分析法の中の溶出の順番として使う） | 0.07 MB |
| `rank_massbank_records.csv.gz` | MassBank の行のもとの記録の一覧（51,910 記録。`method_id`・`ck`・`accession`（記録の番号）・`license`（記録の LICENSE 欄の値））。記録ごとの著作者は、MassBank の配布物の各記録の AUTHORS 欄で分かる。出典の表示のための表で、学習の道具は読まない | 0.2 MB |
| `names.csv.gz` | 名前の索引の材料（出所の表の名前と構造のまま 845 行。こちらの表・Weber ら・Wiczling グループ・Zhang ら） | 0.01 MB |
| `names_manual.tsv`・`names_weber.tsv` | こちらで書いた名前 → SMILES の表（ストックと HSM2 の試験溶質、Weber らの化合物） | 小 |
| `names_exclude.tsv` | 名前と構造が合わないので、名前の索引に載せない名前（Wiczling グループの元の表の 4 件） | 小 |
| `retention_form.json` | 保持の式の定数（アセトニトリル: Weber らの等組成の実測に当てはめ、メタノール: Wiczling グループの勾配時間を変えた測定で決めた） | 小 |

## 出所ごとの行の数

| 出所 | ライセンス | 分析法 | 測定 | 化合物 | 中身 |
|---|---|---|---|---|---|
| METLIN SMRT（`smrt_figshare`） | Apache 2.0 | 1 | 79,955 | 79,888 | 勾配 1 条件の保持時間 |
| HSM2 database（`hsm2_mendeley`） | CC BY 4.0 | 551 | 8,816 | 15 | カラム 551 本 × 試験溶質 16 の log k（パラメータからの再構成。独立の実測ではない） |
| Weber ら（`weber_isocratic_mendeley`） | CC BY 4.0 | 126 | 5,996 | 105 | 等組成の log k（割合 × 温度。繰り返しは平均） |
| MCaRT（`mcart_msd_zenodo`） | CC BY 4.0 | 8 | 3,614 | 474 | 4 カラム × 2 緩衝液の勾配の保持時間 |
| Wiczling グループ（`wiczling_osf`） | CC BY 4.0 | 418 | 85,181 | 259 | 5 カラム × pH・溶媒・温度・勾配時間を変えた保持時間（0.1 は 92,593 行・283 化合物。下の掃除で減った） |
| Zhang ら（`zhang2024_scidb`） | CC0 1.0 | 26 | 8,738 | 341 | 26 の勾配の分析法の保持時間（Dataset 10 は入れていない＝評価専用） |
| 合計（木の学習） | | 1,130 | 192,300 | 80,972 | |
| MassBank（`massbank_free`、`rank_*` の表） | 記録ごとに CC BY 4.0 か CC0 1.0 | 17 | 5,478 | 3,596 | 記録に付いた保持時間。グラフのモデルが順番だけに使う |
| USGS TM 5-A12（`usgs_tm5a12`、`rank_*` の表） | 米国政府の作成物（公有） | 2 | 109 | 109 | 分析法の表の保持時間。グラフのモデルが順番だけに使う |

## こちらで変えたこと（CC BY 4.0・Apache 2.0 の「変更の表示」）

- 単位の変換（SMRT の秒 → 分、保持係数 → log10）、印の付いた値・候補のピークがあいまいな組・正でない保持係数の除外、同じ条件の繰り返しの平均（Weber）、カラム外の時間の補正（Wiczling）。
- 構造から特徴量を計算した（RDKit.js 2025.3.4 と `js/features.js`）。化合物は InChIKey の前半 14 文字でまとめた（立体異性体は同じ化合物）。
- **Wiczling グループの行の掃除（0.2 から）**：1) 同定できない 10 化合物（背景のイオンを拾っている物、検出したイオンが構造と合わない物、名前と構造が合わない物、ほかの出所の実測から大きく外れる物。`scripts/build_from_raw.py` の `WZ_DROP_METID`）の行 1,472 を外した。2)〜6) 物理的に一貫しない行 5,940 を外した（勾配時間だけ違う行の lkw がそろわない、中性の形なのに pH で lkw が動く、疎水的なのに勾配の前に出る、疎水性から見てありえない強い保持、酸の pH の向きが合わない。規則の中身は `build_from_raw.py` の `clean_wiczling`）。外した行の表が `wiczling_removed.csv.gz`。
  - 外す行は、元の非公開の作業の時点のイオン化の規則で決めたので、今の規則で数え直すと少し違います（`--reclean` で今の規則で決め直せる。この道具を作った PC では 6,002 行、同じ行は 5,448）。同梱の重みの再現のため、既定は表のとおりに外します。
- **MassBank・USGS の行（0.2 から。グラフのモデルの順番の学習だけ）**：MassBank は、記録の LICENSE 欄が CC BY 4.0 か CC0 1.0 の記録だけを使い（継承つき・非営利限定・その他のライセンスの記録は使っていない）、記録の測定条件の文から分析法（カラムの近い一般名・寸法・勾配・流量・添加剤）をこちらで書き起こし、記録の構造（SMILES）から特徴量を計算した。USGS は、Techniques and Methods 5-A12 の Table 1・2 の保持時間を、化合物名から構造に対応づけた（構造の対応づけに継承つきの名前の表を使った 16 行は入れていない）。死時間・pH はこちらの見積もり。
- 測定条件の整理：勾配の表の再平衡の区間を落とした、添加剤からの pH の見積もり、死時間と装置の遅れの見積もり（SMRT）。見積もりは `methods.csv` の `note` に書いた。
- **カラムの製品名とメーカー名は載せていません。** カラムは「固定相の種類＋HSM2 データベースの番号」の一般名（例 `C18 No.5`）と、`weights/columns.json` の id で表します。HSM2 の表に無いカラム（MCaRT の 4 本）は、同じ固定相の中央値の値です。
- SMRT の測定条件（カラムの種類・寸法・勾配・流量・ギ酸）は、SMRT の論文（doi:10.1038/s41467-019-13680-7）に書かれた条件を、RepoRT（CC BY-SA 4.0、https://github.com/michaelwitting/RepoRT ）の記録 0186 の記載を経由して読み、こちらの形で書いた個別の事実の値です。論文の本文との 1 項目ずつの照合は、まだしていません。死時間・装置の遅れ・pH はこちらの見積もりです。RepoRT の保持値・構造は、どの行にも入っていません（SMRT の保持値と構造は SMRT v1 から）。

## ライセンス

こちらで整えた部分（表の組み方・特徴量・こちらで作った表）は、重みと同じ CC BY 4.0 で配ります（リポジトリの直下の `LICENSE-DATA.md`）。元のデータには、元のライセンスがそのまま及びます（上の表。SMRT は Apache 2.0、CC BY の物は CC BY 4.0、CC0 の物は CC0）。表をまとめて、または抜き出して配る時は：

- 出典の表示（`../../ATTRIBUTION.md`）を付ける。
- `rows.csv.gz` の `method_id=smrt` の保持時間は、SMRT v1 の秒を分に直し、有効な構造を持つ行を選んだ物です。`compounds.csv.gz` は複数の出所の構造をまとめ、特徴量を足した物です。行の出所は、`rows.csv.gz` の `ck` と `methods.csv` の `method_id`・`source` をつなぐと分かります（同じ構造が複数の出所に出ることがあります）。この 2 つのファイル（や、その抜き出し）を配る時は、Apache License 2.0 の文（`../../LICENSES/Apache-2.0.txt`）と、上の「こちらで変えたこと」を一緒に付けてください（SMRT の配布物に NOTICE のファイルはありません）。

これは事実の整理で、法律の意見ではありません。
