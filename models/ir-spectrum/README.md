# IR スペクトルの予測（0.1）

*English summary: predicts the infrared spectrum (400–4000 cm⁻¹, 5 cm⁻¹ grid) of a neutral organic molecule from its SMILES, with band assignments down to the atoms that produce each band. A small graph neural network (0.8 MB of weights) emits a few peaks per bond and per hydrogen-bearing atom; 47 fitted coefficients then turn those gas-phase harmonic peaks into a liquid/solid ATR spectrum. O–H and N–H stretching bands of alcohols, phenols, chain secondary amides and alkyl amines are placed at positions determined from measured peak lists. It runs in the browser or Node with no build step and no server, about 3 ms per molecule. Same calculation and weights as the page at https://gijutsu-himitsu.com/lab/ir-predictor/simulate/ (2026-12-05). Typical position errors on held-out condensed-phase peak lists: C≡N ±13, ester C=O ±17, ketone C=O ±22, amide C=O ±27 cm⁻¹; anchored O–H / N–H bands ±50–90 cm⁻¹; other hydrogen-bonded X–H bands often exceed ±100 cm⁻¹. Whole-spectrum similarity to measured ATR spectra averages 0.79 (cosine after 10 cm⁻¹ smoothing). Retraining scripts are **not** included yet. Code MIT, weights CC BY 4.0.*

分子の構造（SMILES）から、液体・固体を ATR で測った時の赤外スペクトルと、主な帯がどの原子から出るかを予測します。測る前に「どこに何が出るはずか」を見るための道具です。サイトの [IR予測シミュレーター](https://gijutsu-himitsu.com/lab/ir-predictor/simulate/)（2026-12-05 の版）と、同じ重み・同じ計算です。

## できること

- 400〜4000 cm⁻¹（5 cm⁻¹ 刻み、721 点）のスペクトル。測り方は ATR（液体・固体。実測で当てはめた係数）、透過（KBr・液膜。仮）、希薄溶液（仮）、気相（補正なし）。
- 帯ごとの帰属（官能基の名前と、その波数での割合）と、その帯を出す原子の番号。
- 学習の範囲の外（塩・双性イオン・同位体・学習していない元素など）の注意。
- 1 分子あたり約 3 ミリ秒。重みは 0.8 MB。サーバーには何も送りません。

## 当たり方の目安

| 帯 | 位置の差の平均 / cm⁻¹ |
|---|---|
| C≡N | ±13 |
| エステルの C=O | ±17 |
| カルボン酸の C=O | ±19 |
| ケトンの C=O | ±22 |
| アミドの C=O | ±27 |
| 実測で位置を決めた O–H・N–H（アルコール・鎖のアミド） | ±50〜65 |
| 同（フェノール・アルキルアミン。確かめた分子が少ない） | ±65〜90 |
| そのほかの水素結合する O–H・N–H（カルボン酸・ラクタム・アニリン型のアミンなど） | ±100 を超えることが多い |

学習に使っていない液体・固体の実測のピークの一覧（特許・論文）での値です。スペクトル全体の形の近さ（10 cm⁻¹ でならしたコサイン類似度）は、実測の ATR に対して平均 0.79。強さは相対値で、1 本ずつは 2 倍ほどずれることがあります。くわしくは [MODEL_CARD.md](MODEL_CARD.md)。

**向かない物**：塩・双性イオン・金属錯体・高分子・ラジカル・同位体。重原子 35 個程度までの中性の有機分子（H・B・C・N・O・F・Si・P・S・Cl・Br・I）が対象です。1500 cm⁻¹ より下（指紋領域）は、帯の数と大まかな位置の目安です。結晶形・濃度・水分で変わる分は予測できません。最後は実測で確かめてください。

## 使い方

### Node（18 以上。ほかに入れる物はありません）

```js
const path = require('path');
const RD = path.resolve('vendor/rdkit');                                   // リポジトリの直下から
const RDKit = await require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) });
const IR = require('./models/ir-spectrum/js/ir_spectrum.js').loadNode();   // weights/ を読む

const r = IR.predict(RDKit, 'CCOC(=O)c1ccccc1', { mode: 'atr' });          // mode: atr・transmission・solution・gas
r.absorbance;    // Float32Array(721)。最も強い帯を 1 にした相対の吸光度。波数は IR.wavenumbers()
r.peaks;         // [{ wavenumber, relative, strength, assignment: [{ label, fraction }], group, atoms }]
r.anchors;       // 実測で位置を決めた X–H の帯 [{ group, kind, nu }]
r.carbonyl;      // 単一のアミド・エステルの C=O の位置の目安 { name, wavenumber } か null
r.warnings;      // 学習の範囲の外などの注意
```

全部を通した例：`node examples/node_example.cjs "CC(=O)Nc1ccc(O)cc1" atr`。

### ブラウザ

```html
<script src="../../vendor/rdkit/RDKit_minimal.js"></script>
<script src="js/irgraph.js"></script>
<script src="js/irpeak.js"></script>
<script src="js/ir_peak_conditions.js"></script>
<script src="js/ir_page.js"></script>
<script src="js/ir_carbonyl.js"></script>
<script src="js/ir_spectrum.js"></script>
<script>
  Promise.all([initRDKitModule({ locateFile: f => '../../vendor/rdkit/' + f }), IrSpectrum.load('weights/')]).then(([RDKit, IR]) => {
    const r = IR.predict(RDKit, 'CC(=O)NC');
  });
</script>
```

図を描く見本は [examples/browser.html](examples/browser.html)。

## 中身

| フォルダ | 中身 |
|---|---|
| `js/` | 推論（MIT）。`irgraph.js`（分子のグラフ）、`irpeak.js`（帯を出すネットワーク）、`ir_peak_conditions.js`（測り方の補正、C–H の帯の形、X–H の位置）、`ir_carbonyl.js`（C=O の位置の目安）、`ir_page.js`（帯の拾い出し・帰属・注意・実測の読み込みと形の近さ）、`ir_spectrum.js`（呼び出し口） |
| `weights/` | `ir_peak_f16.json`（ネットワークの重み、float16）、`ir_conditions_peak.json`（測り方の補正の係数 47 個）。CC BY 4.0 |
| `tests/` | 学習側（Python）の計算との照合：`node tests/check.cjs` |
| `examples/` | Node とブラウザの、いちばん短い例 |

**学び直しの道具は、まだ入っていません。** 重みは、計算（AIMNet2）で作った約 1.5 万分子の教師と、約 17 万分子の計算スペクトルでの事前学習から作っていて、作り直すには GPU と数十 GB のデータが要ります。手元の実測で合わせ直したい時にいちばん効くのは、測り方の補正の係数（`weights/ir_conditions_peak.json`、47 個）です。意味は [MODEL_CARD.md](MODEL_CARD.md) に書きました。

## ライセンス

プログラムは MIT、重みと照合用の値は CC BY 4.0（リポジトリの直下の `LICENSE`・`LICENSE-DATA.md`）。出典は [ATTRIBUTION.md](ATTRIBUTION.md)。
