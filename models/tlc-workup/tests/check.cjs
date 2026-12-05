/* TLC・分液・緩衝液 0.1 の照合。使い方（このモデルのフォルダで）: node tests/check.cjs
   1) js/ と weights/ から計算した値が、体験ページの部品とデータで計算した値（tests/reference.json）と合うか
   2) 計算の部品の検算（check_models.cjs：手で計算できる例）
   3) 構造を読む部品の検算（check_chem.cjs：pKa の規則・塩の形）
   どれかが外れたら終了コード 1。RDKit.js はリポジトリの vendor/rdkit/ を使う。 */
'use strict';
const path = require('path'), fs = require('fs'), { spawnSync } = require('child_process');
const W = require(path.join(__dirname, '..', 'js', 'tlc_workup.js')).loadNode();
const compute = require(path.join(__dirname, 'compute.cjs'));
const ref = JSON.parse(fs.readFileSync(path.join(__dirname, 'reference.json'), 'utf8')).rows;
let bad = 0;
function same(a, b, where) {
  if (typeof a === 'number' && typeof b === 'number') { if (Math.abs(a - b) > 1e-9 * Math.max(1, Math.abs(b))) { bad++; console.log('NG  ' + where + ': ' + a + '（照合 ' + b + '）'); } return; }
  if (a && b && typeof a === 'object' && typeof b === 'object') {
    const ks = new Set(Object.keys(a).concat(Object.keys(b)));
    for (const k of ks) same(a[k], b[k], where + '.' + k);
    return;
  }
  if (a !== b) { bad++; console.log('NG  ' + where + ': ' + JSON.stringify(a) + '（照合 ' + JSON.stringify(b) + '）'); }
}
require(path.join(__dirname, '..', '..', '..', 'vendor', 'rdkit', 'RDKit_minimal.js'))().then(R => {
  const got = compute(W, R);
  if (got.length !== ref.length) { bad++; console.log('NG  行の数', got.length, ref.length); }
  got.forEach((g, i) => same(g, ref[i], g.smiles));
  console.log((bad ? 'NG  ' : 'ok  ') + '体験ページと同じ値：' + ref.length + ' 分子（log P・pKa・Abraham の記述子・7 溶媒 × 3 pH の log D・TLC の Rf）');
  for (const f of ['check_models.cjs', 'check_chem.cjs']) {
    const r = spawnSync(process.execPath, [path.join(__dirname, f)], { encoding: 'utf8' });
    const ng = (r.stdout || '').split('\n').filter(l => l.startsWith('NG'));
    const n = (r.stdout || '').split('\n').filter(l => l.startsWith('ok')).length;
    if (r.status !== 0) { bad++; console.log('NG  ' + f + '\n' + ng.join('\n') + (r.stderr || '')); } else console.log('ok  ' + f + '：' + n + ' 項目');
  }
  console.log(bad ? '\n外れ ' + bad + ' 件' : '\n全部合った');
  process.exit(bad ? 1 : 0);
});
