# 出典（TLC・分液・緩衝液 0.1）

*English: sources behind the coefficients and tables in `weights/` and the reference values in `tests/`. Our own contributions (fitted coefficients, compiled tables, reference values) are offered under CC BY 4.0; upstream material keeps its original terms. All data used for fitting allow commercial use without share-alike terms. A few literature values (buffer pKa values, salt solubility limits read from a figure) are factual values used with citation; they are not licensed by us. No share-alike (SA) or non-commercial (NC) data were used.*

こちらが許諾できる物（当てはめた係数、まとめた表、照合用の値）は CC BY 4.0 で提供します。元のデータには、それぞれの配布元の条件が引き続きかかります。係数・表を配る時は、このページを一緒に付けてください。

| 用途 | 出典 | ライセンス | こちらで変えたこと |
|---|---|---|---|
| TLC の傾き n と外れの幅、ジクロロメタン／メタノールの c の式、カラムの帯の式（S・R0・R1） | **Discovery_of_column_chromatography**（Xu ら、GitHub の woshixuhao/Discovery_of_column_chromatography。TLC は Xu ら, *Chem* 8, 3202–3214 (2022)、doi:[10.1016/j.chempr.2022.08.008](https://doi.org/10.1016/j.chempr.2022.08.008) の測定）の `TLC_dataset.xlsx`・`dataset_1013.xlsx`・`dataset_25g_1218.xlsx`・`dataset_4+4g_1020.xlsx` | [Apache-2.0](LICENSES/Apache-2.0.txt) | 同じ化合物・同じ溶媒比で TLC とカラムを突き合わせ、式の係数を当てはめた。元のデータそのものは、このリポジトリには入っていない。カラムの製品名は使っていない |
| 構造から TLC の c を出す一次式（ヘキサン／酢酸エチルほか） | **TLCexp**（Gao, 2026、Zenodo、doi:[10.5281/zenodo.18467289](https://doi.org/10.5281/zenodo.18467289)）の文献の行 | CC BY 4.0 | 記述子の一次式を当てはめた。ロボット測定の行は、溶媒の列の取り違え（ヘキサンが `Water`）があるので、上の Apache-2.0 の元のファイルを使った |
| 溶媒の Abraham の係数（`solvents.json`） | **Abraham Solvent Master Dataset**（figshare、doi:[10.6084/m9.figshare.25898476](https://doi.org/10.6084/m9.figshare.25898476)） | CC0 1.0 | 分液の 7 溶媒とオクタノールの行を写した |
| 溶質の Abraham 記述子の推算式（`solute_model.json`） | **Compounds with known Abraham descriptors**（Bradley ら、figshare、doi:[10.6084/m9.figshare.1176994](https://doi.org/10.6084/m9.figshare.1176994)） | CC BY 4.0 | 記述子の一次式（リッジ回帰）を当てはめた |
| log P・pKa の実測の表（`measured.json`）、例の化合物の実測の値、イオンの分配の下がり幅（オクタノール） | **log P・pKa・log D の集成**（Bertsch ら, 2024、Zenodo、doi:[10.5281/zenodo.13208946](https://doi.org/10.5281/zenodo.13208946)） | CC BY 4.0 | 110 化合物の中性の log P と pKa を、RDKit の正規の SMILES で引ける表にした |
| 溶媒の密度（`solvents.json` の `rho`） | **BigSolDB 2.2**（Krasnov ら、Zenodo、doi:[10.5281/zenodo.22648301](https://doi.org/10.5281/zenodo.22648301)）の密度の表の、論文の DOI つきの行（行ごとの DOI は `rhoSrc`） | CC BY 4.0 | 25 °C 前後の値を 1 つずつ選んだ。表に無い 2 溶媒は代表値（`rhoSrc` にそう書いた） |
| 照合だけ（値は表に入れていない） | **SAMPL8**（Zenodo、doi:[10.5281/zenodo.7535037](https://doi.org/10.5281/zenodo.7535037)） | 非コードの資料は CC BY 4.0 | 酢酸エチル・MTBE と水の分配の実測と、計算を比べた |
| 構造の読み込み、記述子、官能基の判定 | RDKit.js（@rdkit/rdkit 2025.3.4）。リポジトリの `vendor/rdkit/` | BSD 3-Clause（同梱の部品の表示は `vendor/rdkit/THIRD_PARTY_NOTICES.md`） | — |

## 文献の数値（こちらの CC BY の許諾の対象ではない）

次の値は、論文・記事に載っている事実の数値を、出典を書いて使っています。図・表・本文は写していません。

| 値 | 出典 |
|---|---|
| 緩衝剤の pKa（25 °C・イオン強度 0。`buffers.json`） | Goldberg, Kishore, Lennen, *J. Phys. Chem. Ref. Data* 31, 231–370 (2002)、doi:[10.1063/1.1416902](https://doi.org/10.1063/1.1416902)。ギ酸・TFA は代表値。原典との 1 つずつの照合はまだ |
| 緩衝塩が有機溶媒と混ぜた時に析出する境目（`buffers.json` の `precip`）、水の密度 | Schellinger, Carr, *LCGC North America* 22(6), 544–548 (2004)。表 I と図 1 から読み取った値（±1 % ほど） |
| 式（Soczewiński の関係、Henderson–Hasselbalch、Davies の式、Van Slyke の緩衝能、McGowan の体積） | Soczewiński, *Anal. Chem.* 41, 179 (1969)、doi:[10.1021/ac60270a035](https://doi.org/10.1021/ac60270a035)／Snyder, *Anal. Chem.* 46, 1384 (1974)、doi:[10.1021/ac60347a052](https://doi.org/10.1021/ac60347a052)／Still, Kahn, Mitra, *J. Org. Chem.* 43, 2923 (1978)、doi:[10.1021/jo00408a041](https://doi.org/10.1021/jo00408a041)／Abraham, McGowan, *Chromatographia* 23, 243 (1987)。式は教科書の一般の形を自分で書いた |

## そのほか

- pKa の規則（`pka_rules.js`）の代表値・補正は、教科書の水準の値をこちらで書いた物（MIT）。商用のデータベースの値、Dimorphite-DL の pKa の表（元が商用のデータベース）は使っていません。
- 例の化合物の日本語名、試薬の相手（塩酸・ナトリウムなど）の名前は、こちらで付けた物です。
- 分子を名前で探す表（体験ページにある物。継承つきの CC BY-SA 4.0 のデータを含む）と、ページの画面・器具の絵・映像は、このリポジトリには入っていません。
- このモデルは、非営利限定（NC）・改変禁止（ND）・継承（SA）のデータ、Xu らの 2025 年の論文（CC BY-NC-ND）の式と図、装置・試薬の会社の表を使っていません。
- 元の作者・権利者がこのモデルを推奨していることを示すものではありません。
