# TLC → フラッシュカラム・分液・緩衝液（0.1）

*English summary: small, transparent models for three everyday organic-lab decisions, computed in the browser or Node with no server. (1) TLC → flash column: Rf versus solvent ratio (hexane/ethyl acetate, dichloromethane/methanol and others) from the Soczewiński relation log k = c − n log φ, with slopes and error bands fitted on robot-measured TLC data; converts one or two measured spots into other ratios, and predicts where bands elute on a silica column (in column volumes) from a fit of TLC against measured flash runs. A structure-only starting estimate is included but is deliberately wide. (2) Liquid–liquid extraction: log D in seven organic solvents versus aqueous pH from Abraham solvation equations (solute descriptors estimated from structure), rule-based or measured pKa, ionisation with site–site coupling, counter-ions of salts, and n-fold extraction/wash. (3) Buffers: weigh-out amounts for a target pH with Davies activity correction, pH from weighed amounts, buffer capacity, and salt precipitation limits in methanol/acetonitrile/THF. Same code and tables as the page at https://gijutsu-himitsu.com/lab/workup/ (2026-12-05). Retraining scripts are not included. Code MIT, fitted coefficients and tables CC BY 4.0 (some cited literature values are facts used with attribution; see ATTRIBUTION.md).*

TLC の結果から、フラッシュカラムの条件、分液でどちらの層に行くか、緩衝液の作り方までを見積もる、小さな計算の部品と表です。サイトの [TLC・分液・緩衝液](https://gijutsu-himitsu.com/lab/workup/)（2026-12-05 の版）と、同じ計算・同じ表です。

大きな学習済みのネットワークではなく、教科書の式に、公開データで当てはめた係数と小さな表を組み合わせた物です。どの数字がどこから来たかを、追える形にしてあります。

## できること

**TLC → フラッシュカラム**
- 溶媒比と Rf の関係（log k = c − n log φ）。ヘキサン／酢酸エチル、ジクロロメタン／メタノールは傾きと外れの幅を実測から決めた組。ヘキサン／ジクロロメタン、ヘキサン／アセトン、トルエン／酢酸エチルは仮の傾き。
- 実測 1〜2 点（原点・先端に張り付いた板も向きつきで使う）から、ほかの溶媒比の Rf と幅。
- 構造だけからの出発の見込み（幅が広い。順番の目安）。
- カラムで帯が出る位置（CV）、試料の量による帯の広がり、勾配溶離、分かれるかの判定と、勧める溶媒比・シリカの量。

**分液**
- 7 溶媒（酢酸エチル・ジクロロメタン・クロロホルム・MTBE・ジエチルエーテル・ヘキサン・トルエン）と水の、pH ごとの log D。
- pKa は官能基の規則（部位どうしの効き合いを含む）か、実測の表（110 化合物）。塩の形（塩酸塩・TFA 塩・ナトリウム塩など）は相手を外して読み、相手の量を水層の pH に入れる。
- 抽出・洗浄を n 回した時に有機層へ行く割合、水層の pH を量の釣り合いで解く、逆抽出に要る酸・塩基の量。

**緩衝液**
- 目標の pH・濃度にする秤量（リン酸・酢酸アンモニウム・ギ酸アンモニウム・炭酸水素アンモニウム・クエン酸・Tris、ギ酸・酢酸・TFA の添加）。Davies の式で活量を補正。
- 秤量から pH を出す、緩衝能、有機溶媒（メタノール・アセトニトリル・THF）を混ぜた時に塩が析出する境目。

1 回の計算はミリ秒以下。サーバーには何も送りません。

## 当たり方の目安

| 項目 | 目安（約 7 割が入る幅） |
|---|---|
| TLC：実測 1 点から、溶媒比を 2 倍まで変えた時の Rf | ヘキサン／酢酸エチル ±0.08、ジクロロメタン／メタノール ±0.05 |
| TLC：同じく 2〜4 倍 | ±0.18、±0.07 |
| TLC：構造だけから（ヘキサン／酢酸エチル） | Rf で ±0.22。2 つの化合物の順番は 88 % で合う |
| カラム：帯の始まり（CV） | 約 7 割が 1.3 倍以内 |
| 分液：オクタノール／水の log D（pKa と log P が実測の時の、電離の扱いの確かめ） | 約 9 割が ±1.1（297 化合物） |

くわしくは [MODEL_CARD.md](MODEL_CARD.md)。**どれも実験の前の目安です。** 特に構造だけからの見込み（TLC の Rf、規則の pKa、計算の log P）は外れることがあり、手元の実測 1 点を入れると大きく良くなります。

**向かない物**：アミノ修飾・ジオール修飾のシリカ、逆相の TLC、勾配の細かい装置の違い、ペプチドや高分子、金属錯体。水と混ざる溶媒（DMF・DMSO・THF など）が多くて二層にならない時の分液。

## 使い方

### Node（18 以上。ほかに入れる物はありません）

```js
const path = require('path');
const RD = path.resolve('vendor/rdkit');                                    // リポジトリの直下から
const RDKit = await require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) });
const W = require('./models/tlc-workup/js/tlc_workup.js').loadNode();       // 部品と weights/ を読む

const c = W.describe(RDKit, 'O=C(O)c1ccccc1');     // 構造 → 成分（log P・pKa・Abraham の記述子・TLC の点数）。c.error があれば読めない
const oct = W.data.solvents.octanol;
W.lle.logD(c, W.solvent('etoac'), oct, 7);          // 酢酸エチル／水、pH 7 の log D
W.lle.inOrganic(Math.pow(10, 0.5), 1, 3, 'extract'); // D = 10^0.5、同じ体積で 3 回抽出 → 有機層へ行く割合

const pair = W.pair('hex_ea');
const cv = W.tlc.curve(pair, 'hex_ea', c, [{ phi: 0.3, rf: 0.35 }], true);  // 実測 1 点（酢酸エチル 30 % で Rf 0.35）
W.tlc.predict(pair, cv, 0.2);                       // → { rf, lo, hi }
W.tlc.flash([{ id: 'x', cv }], { type: 'iso', phi: 0.2 }, 0.02).bands;     // 帯の始まり・終わり（CV）

W.buf.solvePair(W.buffer('phos_k'), 0.025, 7.0, W.data.buffers.A_DH);       // リン酸カリウム 25 mM・pH 7.0 の秤量
```

全部を通した例：`node examples/node_example.cjs "CC(C)NCC(O)COc1cccc2ccccc12.Cl"`。

### ブラウザ

部品を `<script>` で読み、`weights/` の JSON を fetch して `TlcWorkup.fromData(parts, data)` を呼びます。`pka_rules.js` と `features.js` はどちらも `ChromFeatures` の名前で出るので、`pka_rules.js` を先に読んで別の名前に取っておきます。見本は [examples/browser.html](examples/browser.html)（このフォルダを HTTP で配って開く）。

## 中身

| フォルダ | 中身 |
|---|---|
| `js/` | 計算（MIT）。`tlc_model.js`（TLC とカラム）、`lle_model.js`（分液）、`buffer_model.js`（緩衝液）、`chem.js`（構造から成分の値を作る）、`abraham.js`（Abraham の式）、`pka_rules.js`（pKa の規則 6.1）、`features.js`（記述子と官能基の数）、`parent.js`（電荷つき・塩の形をそろえる）、`tlc_workup.js`（呼び出し口） |
| `weights/` | 当てはめた係数と小さな表（CC BY 4.0。出典は ATTRIBUTION.md）。`tlc_fit.json`（溶媒の組ごとの傾き・幅、構造から c を出す一次式）、`solute_model.json`（Abraham の溶質の記述子を構造から出す一次式）、`solvents.json`（溶媒の Abraham の係数・密度・イオンの下がり幅）、`measured.json`（log P・pKa の実測 110 化合物）、`compounds.json`（例の 35 化合物）、`buffers.json`（緩衝剤の pKa・式量・析出の境目） |
| `tests/` | `node tests/check.cjs`：体験ページの部品とデータで計算した値（`reference.json`、47 分子）と同じになるか、手で計算できる例（140 項目）、pKa の規則と塩の形（45 項目） |
| `examples/` | Node とブラウザの、いちばん短い例 |

`js/` の 8 つの部品は、体験ページの物と同じファイルです（`features.js`・`pka_rules.js` の頭のライセンスの参照先の 1 行だけ直しました）。コメントの中に出てくる別のファイルの名前（`tools/…`・`research/…` など）は作者の手元の作業記録で、このリポジトリには入っていません。

**学び直しの道具は、まだ入っていません。** 係数は、上の公開データに一次式を当てはめただけの小さな物です（当てはめ方は [MODEL_CARD.md](MODEL_CARD.md)）。手元に合わせたい時にいちばん効くのは、TLC の実測を 1〜2 点入れること、pKa・log P を実測で上書きすること（成分の `pKaList`・`logP` を書き換える）です。

## ライセンス

プログラムは MIT、係数・表と照合用の値は CC BY 4.0（リポジトリの直下の `LICENSE`・`LICENSE-DATA.md`）。出典と、こちらの許諾の対象にならない値（文献の数値）は [ATTRIBUTION.md](ATTRIBUTION.md)。
