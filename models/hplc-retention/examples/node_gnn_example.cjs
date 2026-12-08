// グラフのモデル（任意）を足して使う例（Node）。models/hplc-retention/ で実行：
//   node examples/node_gnn_example.cjs
//   node examples/node_gnn_example.cjs "CC(C)Cc1ccc(cc1)C(C)C(=O)O"
// 同じ分子・同じ条件で、決定木のモデルだけの予測と、グラフのモデルを足した予測を並べる。
'use strict';
const fs = require('fs'), path = require('path');
const HERE = path.join(__dirname, '..');
const ChromRetention = require(path.join(HERE, 'js', 'retention_model.js'));
const ChromFeatures = require(path.join(HERE, 'js', 'features.js'));
const ChromGNN = require(path.join(HERE, 'js', 'gnn_model.js'));
const ChromGraph = require(path.join(HERE, 'js', 'graph_features.js'));
const initRDKitModule = require(path.join(HERE, '..', '..', 'vendor', 'rdkit', 'RDKit_minimal.js'));
const W = (f) => path.join(HERE, 'weights', f);
const read = (f) => JSON.parse(fs.readFileSync(W(f), 'utf8'));

(async () => {
  const model = read('model_free.json'), columns = read('columns.json'), unc = read('uncertainty_free.json');
  // グラフのモデル：並びと正規化（gnn_free.json）と重み（gnn_free.bin、float32 の並び）
  const buf = fs.readFileSync(W('gnn_free.bin'));
  const gnn = ChromGNN.create(read('gnn_free.json'), buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength));
  const P = ChromRetention.create(model, columns, read('uncertainty_free_gnn.json'), gnn);   // 4 つ目がグラフのモデル（幅はグラフ用）
  const T = ChromRetention.create(model, columns, unc);        // 比べるための木だけの物

  const RDKit = await initRDKitModule();
  const smiles = process.argv[2] || 'CC(C)Cc1ccc(cc1)C(C)C(=O)O';   // 既定はイブプロフェン
  const mol = RDKit.get_mol(smiles);
  if (!mol || !mol.is_valid()) { console.error('SMILES を読めません: ' + smiles); process.exit(1); }
  mol.remove_hs_in_place();
  const f = ChromFeatures.compute(RDKit, mol); mol.delete();
  const compound = { desc: f.desc, groups: f.groups, ion: f.ion };
  P.embed(compound, ChromGraph.fromSmiles(RDKit, smiles));      // compound.z を 1 回だけ作る（構造を変えた時だけ作り直す）

  const col = columns.defaults[0];
  const base = { organic: 'acn', tempC: 35, length_mm: 150, id_mm: 4.6, particle_um: 5, flow: 1.0, gradient: [[0, 0.05], [20, 0.95], [25, 0.95]] };
  console.log('分子: ' + smiles + '\nカラム: ' + col.name + '、勾配 5→95%（20 分）\n');
  for (const pH of [2.8, 7.0]) {
    const cond = Object.assign({ pH }, base);
    const g = P.predictRetention(compound, col.id, cond);
    const t = T.predictRetention({ desc: f.desc, groups: f.groups, ion: f.ion }, col.id, cond);
    console.log('pH ' + pH.toFixed(1) + '  木だけ tR = ' + t.tR.toFixed(2) + ' 分  グラフのモデル（' + g.model + '）tR = ' + g.tR.toFixed(2) + ' 分（7 割の幅 ' + g.uncertainty.tR68.map(v => v.toFixed(2)).join('〜') + ' 分）');
  }
})();
