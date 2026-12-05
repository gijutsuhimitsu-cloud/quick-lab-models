# 出典（IR スペクトルの予測 0.1）

*English: data sources used to train and fit the weights in `weights/`, the tables inside `js/`, and the reference values in `tests/`. Our own contributions (trained weights, fitted coefficients, position tables, reference values) are offered under CC BY 4.0; upstream material keeps its original terms. When you redistribute the weights, keep this attribution. All sources used for training and fitting allow commercial use without share-alike terms. One share-alike dataset (the CC BY-SA part of the Chemotion Repository) was used only to check the model; no value from it is in the weights, coefficients or tables.*

こちらが許諾できる物（学習済みの重み、当てはめた係数、位置の表、照合用の値）は CC BY 4.0 で提供します。元のデータには、それぞれの配布元の条件が引き続きかかります。重みを配る時は、このページを一緒に付けてください。

| 用途 | 出典 | ライセンス | こちらで変えたこと |
|---|---|---|---|
| 教師データの振動の計算 | **AIMNet2**（Anstine, Zubatyuk, Isayev, *Chem. Sci.* 16, 10228 (2025)、doi:[10.1039/D4SC08572H](https://doi.org/10.1039/D4SC08572H)）。プログラムと重みは計算に使っただけで、このリポジトリには入っていない | MIT | 14,953 分子の配座の最適化、調和振動の位置と強さの計算 |
| ネットワークの事前学習 | **IBM の IR・NMR データ**（Zipoli, Alberts, Laino, *Sci. Data* (2025)、doi:[10.1038/s41597-025-05729-8](https://doi.org/10.1038/s41597-025-05729-8)、データ doi:[10.5281/zenodo.15669241](https://doi.org/10.5281/zenodo.15669241)） | [CDLA-Permissive-2.0](LICENSES/CDLA-Permissive-2.0.txt) | スペクトルを 721 点にそろえて学習に使った。データそのものは、このリポジトリには入っていない |
| 振動数と強さの倍率の校正 | **QM9S**（Zou ら, *Nat. Comput. Sci.* (2023)、doi:[10.1038/s43588-023-00550-y](https://doi.org/10.1038/s43588-023-00550-y)、データ doi:[10.6084/m9.figshare.24235333](https://doi.org/10.6084/m9.figshare.24235333)）と、元の **QM9**（Ramakrishnan ら, 2014） | CC BY 4.0 | 結合の種類ごとの倍率を当てはめた |
| 教師データの分子の一部（構造） | **BigSolDB 2.2**（Krasnov ら、doi:[10.5281/zenodo.22648301](https://doi.org/10.5281/zenodo.22648301)） | CC BY 4.0 | 溶質・溶媒の構造を教師の分子に加えた |
| 測り方の補正の係数の当てはめ | **Van Bramer & Bastin** の ATR スペクトル（figshare collection 6754047） | CC BY 4.0 | 721 点にそろえて当てはめに使った |
| 同上 | **Chemotion Repository**（KIT、DOI 10.14272/…）のスペクトルのうち、CC BY・CC0 の分 | CC BY 4.0・CC0 1.0 | 同上 |
| C≡C・末端 ≡C–H・ピロール型 N–H のずれ、C=O の位置の目安、X–H の位置、位置の誤差の確かめ、`tests/reference_xh.json` の分子（構造） | Daniel Lowe, **Chemical reactions from US patents (1976–Sep 2016)**（figshare 5104873）から拾った IR のピークの一覧 | CC0 1.0 | 実施例の文から IR のピークを抜き出し、名前から構造を作った |
| 同上 | ***Beilstein Journal of Organic Chemistry*** の本文と補足資料、***Arkivoc***（2019 年以後の CC BY の論文）から拾った IR のピークの一覧 | CC BY 4.0 | 同上 |
| 確かめ（係数・重み・表には入れていない） | **Chemotion Repository** のスペクトルのうち、CC BY-SA の分 | CC BY-SA 4.0 | スペクトルの形の近さを測るのに使った。候補の採否を決める時に、この成績を見ている |
| 構造の読み込み、官能基の判定 | RDKit.js（@rdkit/rdkit 2025.3.4）。リポジトリの `vendor/rdkit/` | BSD 3-Clause（同梱の部品の表示は `vendor/rdkit/THIRD_PARTY_NOTICES.md`） | — |

- CDLA-Permissive-2.0 は、データを使って得た結果（学習したモデルなど）に条件を付けません（3.1 条）。原文を `LICENSES/` に置きました。
- このモデルは、非営利限定（NC）・改変禁止（ND）のデータ、NIST の標準参照データ、SDBS を使っていません。継承（SA）のデータは、上に書いた確かめにだけ使いました。
- 分子を名前で探す表と、サイトのページの絵・映像は、このリポジトリには入っていません。
- 元の作者・権利者がこのモデルを推奨していることを示すものではありません。
