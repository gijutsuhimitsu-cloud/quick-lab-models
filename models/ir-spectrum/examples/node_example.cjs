// SPDX-License-Identifier: MIT
// いちばん短い使い方（Node 18 以上）: node examples/node_example.cjs [SMILES] [atr|transmission|solution|gas]
'use strict';
const path = require('path');
const RD = path.resolve(__dirname, '..', '..', '..', 'vendor', 'rdkit');

(async () => {
  const RDKit = await require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) });
  const IR = require('../js/ir_spectrum.js').loadNode();
  const smiles = process.argv[2] || 'CC(=O)Nc1ccc(O)cc1', mode = process.argv[3] || 'atr';

  const r = IR.predict(RDKit, smiles, { mode });
  if (!r.ok) { console.log(r.warnings); return; }
  console.log(r.smiles, '/', r.mode, '/ 重みの版', IR.version);
  for (const w of r.warnings) console.log('注意:', w.t);
  console.log('波数/cm-1\t強さ\t帰属');
  for (const p of r.peaks.filter(x => x.relative >= 0.06)) {
    console.log(Math.round(p.wavenumber) + '\t' + p.strength + '\t' + p.assignment.slice(0, 2).map(a => a.label + ' ' + Math.round(100 * a.fraction) + '%').join('、'));
  }
  for (const a of r.anchors) console.log('実測で決めた位置:', a.group, a.kind, a.nu, 'cm-1');
  if (r.carbonyl) console.log(r.carbonyl.name + 'の C=O の位置の目安:', r.carbonyl.wavenumber, 'cm-1');

  // スペクトルそのもの（721 点、400〜4000 cm^-1）
  const w = IR.wavenumbers(), top = [...r.absorbance].map((v, j) => [v, w[j]]).sort((x, y) => y[0] - x[0])[0];
  console.log('最も強い所:', top[1], 'cm-1');
})();
