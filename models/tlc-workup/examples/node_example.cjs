// SPDX-License-Identifier: MIT
// いちばん短い使い方（Node 18 以上）。このモデルのフォルダで:
//   node examples/node_example.cjs "O=C(O)c1ccccc1"
'use strict';
const path = require('path');
const RD = path.join(__dirname, '..', '..', '..', 'vendor', 'rdkit');
const W = require(path.join(__dirname, '..', 'js', 'tlc_workup.js')).loadNode();
const smi = process.argv[2] || 'O=C(O)c1ccccc1';

require(path.join(RD, 'RDKit_minimal.js'))({ locateFile: f => path.join(RD, f) }).then(R => {
  const c = W.describe(R, smi);
  if (c.error) { console.log('読めない構造:', c.error); process.exit(1); }
  console.log('構造', c.can, ' log P', c.logP, '(' + c.logPsrc + ')', ' pKa', c.pKaList.map(s => (s.type === 'acid' ? '酸 ' : '塩基 ') + s.value).join('、') || 'なし', '(' + c.pKsrc + ')');

  // 分液：酢酸エチル／水（同じ体積）で、水層の pH ごとの log D と、2 回抽出した時に有機層へ行く割合
  const oct = W.data.solvents.octanol, et = W.solvent('etoac');
  for (const pH of [2, 7, 10]) {
    const D = Math.pow(10, W.lle.logD(c, et, oct, pH));
    console.log('  pH ' + pH + '：log D（酢酸エチル）' + Math.log10(D).toFixed(2) + '、2 回の抽出で有機層へ ' + (100 * W.lle.inOrganic(D, 1, 2, 'extract')).toFixed(0) + ' %');
  }

  // TLC：ヘキサン／酢酸エチル。構造だけからの見込み（幅が広い）と、実測 1 点（酢酸エチル 30 % で Rf 0.35）からの換算
  const pair = W.pair('hex_ea');
  const s = W.tlc.curve(pair, 'hex_ea', c, [], true), m = W.tlc.curve(pair, 'hex_ea', c, [{ phi: 0.3, rf: 0.35 }], true);
  const show = cv => [0.1, 0.2, 0.3, 0.5].map(phi => { const p = W.tlc.predict(pair, cv, phi); return Math.round(phi * 100) + ' %→' + p.rf.toFixed(2) + '（' + p.lo.toFixed(2) + '〜' + p.hi.toFixed(2) + '）'; }).join('  ');
  console.log('  TLC 構造だけ:', show(s));
  console.log('  TLC 実測 1 点から:', show(m));

  // フラッシュカラム：実測 1 点の線で、酢酸エチル 20 % の均一濃度、試料はシリカの 2 %
  const fl = W.tlc.flash([{ id: 'x', cv: m }], { type: 'iso', phi: 0.2 }, 0.02);
  console.log('  カラム（20 %）：帯は ' + fl.bands[0].v1.toFixed(1) + '〜' + fl.bands[0].v2.toFixed(1) + ' CV');

  // 緩衝液：リン酸カリウム 25 mM・pH 7.0 を 500 mL
  const b = W.buf.solvePair(W.buffer('phos_k'), 0.025, 7.0, W.data.buffers.A_DH);
  console.log('  緩衝液 500 mL：' + b.items.map(it => { const a = W.buf.amount(it, 0.5); return a.name + ' ' + a.value.toFixed(3) + ' ' + a.unit; }).join(' ＋ '));
});
