# グラフのモデル（GPU、任意）

*English summary: optional path to train the small graph neural network (GINE, width 128 × 4 layers, 2.1 MB float32) that `js/gnn_model.js` runs in the browser, distilled from two larger teacher GNNs. Needs a CUDA GPU and PyTorch (no Python RDKit: graphs are built on your PC with the bundled RDKit.js, exactly as in the browser). On one NVIDIA L4 the production step took about 30 minutes and the 4-fold cross-validation about 1.5 hours. Since 0.2 the graph model also learns the elution order within each method from rank-only rows (MassBank records under CC BY 4.0 / CC0 1.0, and a USGS public-domain method table); the tree model does not use those rows. The 0.2 graph-model weights in `weights/` were trained with exactly these scripts and this repository's data (Google Cloud, one NVIDIA L4, 2026-12-08).*

**0.2 の重みの作り方**：`weights/gnn_free.*` は、この写しの道具とデータで、下の手順をそのまま動かして作りました（2026-12-08。段 1〜3 は手元の PC、段 4・5 は Google Cloud の NVIDIA L4 1 枚。段 4 は約 28 分）。

## 何が良くなるか

木のモデル（`model_free.json`）に、分子ごとの表現 `z` を作る小さなグラフのモデルを足すと、学習に使っていない分子の精度が上がります。元の作業の交差検証（化合物のかたまりの 4 分割、継承つきのデータを含む版）では、保持時間の誤差が SMRT 4.7 → 3.1%、MCaRT 7.3 → 6.0%、Zhang 6.5 → 5.4%（Wiczling 10.0 → 9.8% は差なし）。これは 0.1 のころの数字です。

0.2（基礎データ＋順番だけに使う出所の版 K）の交差検証の数字：
保持時間の誤差（化合物ごとの平均）が、木 → グラフのモデルで SMRT 4.54 → 3.17%、MCaRT 7.09 → 6.06%、Zhang 6.10 → 4.58%、Wiczling 7.29 → 6.89%（Wiczling は差がはっきりしない）。この写しの段 5 の結果で、表と数え方は [../../MODEL_CARD.md](../../MODEL_CARD.md) の「グラフのモデル」。

## 順番だけに使う出所（0.2 から）

`base_data/rank_methods.csv`・`rank_rows.csv.gz` の行（MassBank の CC BY 4.0・CC0 1.0 の記録の 17 の分析法と、USGS の分析法の表の 2 つ）は、グラフのモデルだけが使います。

- これらの分析法は、死時間・装置の遅れ・カラムが確かでないので、保持時間から逆算した lkw との差の損失には使いません。同じ分析法の中で 2 行ずつ「どちらが後に出るか」だけを当てます（`--rank_w 0.15 --rank_src massbank_free,usgs_tm5a12`。lkw の差が 0.1 より大きい対だけ）。
- 木のモデル（`python train/run.py`）は、これらの行を読みません（`run.py` の行の数・重みは、この行が無い時と同じ）。
- 蒸留の組（`gen_aug.py`）には、これらの化合物も入ります（ほかのカラム・pH での教師の予測を写すため）。これらの分析法は、組の条件には選びません。
- グラフ用の予測の幅（`train_uncertainty_gnn.py`）の学習からも外します（`meta.json` の `rank_src`。環境変数 `CHROM_UNC_DROP_SRC` で変えられます）。
- 使わない時（0.1 と同じ作り）は、`RANK_SRC= bash run_gpu.sh` のように空にします。

**元の非公開の作業（サイトのページのグラフのモデル）のデータとの違い**（この写しで段 1 を動かして比べた。2026-12-08）。このため、この写しの重みとサイトのページの重みは、予測が少し違います：

- 行：この写しは 197,887 行（木の 192,300 ＋ 順番だけの 5,587）。元の作業は USGS の行が 16 多い 197,903 行（その 16 行は、構造の対応づけに継承つきの名前の表を使っていたので、この写しには入れていない）。木の行は、並び・目的変数まで同じ。
- 化合物の特徴量：MassBank だけにある 3 化合物が違う（この写しは CC BY・CC0 の記録の構造から計算し直した）。ほかは同じ。
- 交差検証の 4 分割（`foldc_free`）：かたまりの作り方は同じだが、元の作業は、この写しに入れていない化合物も含む表の上で分けたので、約 17% の化合物で分割が違う。上の交差検証の数字は、この写しの分割での値。本番用の重み（`run_gpu.sh`、`--all 1`）は分割を使わない。

0.2 では、ほかに 1 つ直しました。記述子の入力を、学習の化合物での最小〜最大に留めます（`manifest.json` の `norm.d_lo`・`d_hi`。ブラウザ側の `js/gnn_model.js` も同じ）。学習に 1 個も無かった基を持つ分子で、予測が端に張り付くのを防ぐためです。

## 必要な物

- CUDA の GPU（元の作業では NVIDIA L4、24 GB）と PyTorch 1.13 以上（CUDA 版。途中の `best.pt` を `weights_only=True` で、重みだけとして読むため）。numpy。
- Python の RDKit は要りません。グラフは手元の PC で、ブラウザと同じコード（`js/graph_features.js` ＋ 同梱の RDKit.js）で作ります。
- 先に、同じ名前で `python train/run.py` を済ませておく（分析法ごとの補正・予測の幅の 4 分割・木の重みを使います）。

## 手順

`models/hplc-retention/` で（名前は `free` の例）：

| 段 | どこで | コマンド | 中身 | 時間の目安 |
|---|---|---|---|---|
| 1 | 手元 | `python train/gpu/export_graph_data.py free` | 学習の表を `train/work/free/gpu_data/` に書き出す（`rows.npz`・`meta.json`・`compounds.tsv`）。順番だけに使う出所の行も、後ろに足す | 1〜2 分 |
| 2 | 手元 | `node train/gpu/graphs_js.cjs train/work/free/gpu_data` と `python train/gpu/graphs_js_to_npz.py train/work/free/gpu_data` | 全部の化合物の分子グラフ（原子 8 個・結合 3 個の番号の特徴量）→ `graphs_js.npz` | 数分 |
| 3 | 手元 | `python train/gpu/gen_aug.py train/work/free/gpu_data 12 free` | 蒸留の「分子 × 条件」の組（化合物あたり 12。学習データの分析法 2/3 ＋ HSM2 のカラム × ランダムな pH・溶媒・温度 1/3）→ `aug.npz`。0.2 の重みは、評価用の 10% の化合物を組に入れない、この形で作った（末尾に `all` を付けると入る） | 1 分 |
| 4 | GPU | `train/gpu/` の中身と `gpu_data/` を GPU の計算機に写し、`GROUP=free DATA=gpu_data RUNS=runs bash run_gpu.sh` | 教師（幅 256・5 層）2 本 → 組の予測 → 小さいモデル（幅 128・4 層）の蒸留と書き出し（`runs/final/`）。教師と小さいモデルには順番の損失が付く（`RANK_SRC`） | L4 で約 28 分 |
| 5 | GPU（任意） | `GROUP=free DATA=gpu_data RUNS=runs bash run_gpu_cv.sh` | 化合物の 4 分割の交差検証（精度の数字と、グラフ用の予測の幅に要る） | L4 で約 1 時間 25 分 |
| 6 | 手元 | `node train/gpu/check_gnn.cjs <runs/final>` | JavaScript の推論と PyTorch の予測の照合（元の作業では lkw の差 2e-6） | 数秒 |
| 7 | 手元 | `node train/gpu/make_gnn_export.cjs <runs/final> train/out/free/weights` | `gnn_free.json`・`gnn_free.bin`・`gnn_free_weights.json`・`stock_z_free.json` を重みのフォルダに置き、pH の向きなどを確かめる | 数秒 |
| 8 | 手元（任意） | `python train/gpu/train_uncertainty_gnn.py gSD free <gpu_data> <runs> train/out/free/weights` | グラフ用の予測の幅 `uncertainty_free_gnn.json`（段 5 の結果から） | 約 2 分 |

この写しの GPU の時間（2026-12-08、L4 1 枚）：本番用の手順（段 4）約 28 分、交差検証（段 5）約 1 時間 25 分。VM の起動と写しを含めて約 2 時間でした（元の作業では、段 4 が約 60〜70 分、段 5 が約 2 時間）。お金のかかる計算機を借りる時は、先に費用の見込みを確かめてください。

## ページでの使い方

`js/gnn_model.js`（推論）と `js/graph_features.js`（RDKit.js の分子 → グラフ）が読みます。

```js
var gnn = ChromGNN.create(gnnManifest /* gnn_free.json */, gnnWeightsArrayBuffer /* gnn_free.bin */);
var P = ChromRetention.create(model, columns, uncertaintyGnn /* uncertainty_free_gnn.json か uncertainty_free.json */, gnn);
// ストックの化合物: 事前計算の z を付ける（鍵は InChIKey の全体）
stock.compounds.forEach(function (c) { var z = stockZ.z[String(c.inchikey || c.name)]; if (z) c.z = Float32Array.from(z); });
// 利用者が足した分子: P.embed(compound, ChromGraph.fromSmiles(RDKit, smiles)) で z を 1 回だけ計算する
```

- 配るのは `gnn_free.json`・`gnn_free.bin`（数値だけ）と `stock_z_free.json` です。GPU の上で途中に保存される `best.pt` などの PyTorch の点検用のファイルは、中身が pickle の形式なので配りません（`docs/MODEL_LAYOUT.md` の決まり。手元で読み直す時も、信頼できる自分のファイルだけを読む）。
- `z` の無い化合物は、自動で木のモデルになります。グラフのモデルの `group`（`--group` の値）と、木の重みの `meta.name` が同じでないと、`create` が止まります。
- 出口の形は木のモデルと同じ物理の式で、酸・塩基の pH の向きは必ず守られます（イオン化の量の係数が正になる作り）。

## ファイル

| ファイル | 中身 | どこで |
|---|---|---|
| `export_graph_data.py` | 学習の表の書き出し | 手元の CPU（この写しで実行した） |
| `graphs_js.cjs`・`graphs_js_to_npz.py` | 分子グラフ（ブラウザと同じコード） | 手元（実行した） |
| `gen_aug.py` | 蒸留の組 | 手元（実行した） |
| `train_teacher.py` | 教師・小さいモデルの学習、組の予測、ブラウザ用の書き出し（`--export 1`） | GPU（実行した） |
| `run_gpu.sh`・`run_gpu_cv.sh` | GPU の上の手順 | GPU（実行した） |
| `check_gnn.cjs`・`make_gnn_export.cjs` | JavaScript との照合、重みのフォルダへの書き出し | 手元（実行した） |
| `train_uncertainty_gnn.py` | グラフ用の予測の幅 | 手元（実行した） |
