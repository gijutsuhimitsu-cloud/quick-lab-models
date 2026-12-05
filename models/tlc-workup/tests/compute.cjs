/* 照合に使う値を計算する（check.cjs と、照合の値を作る時の両方で使う）。
   W は tlc_workup.js の fromData / loadNode が返す物。R は RDKit.js。 */
'use strict';
const EXTRA = [
  'O=C([O-])c1ccccc1.[Na+]',            // 塩の形（安息香酸ナトリウム）
  'CC(C)NCC(O)COc1cccc2ccccc12.Cl',     // 塩酸塩（プロプラノロール）
  'Nc1ccccc1', 'C1CNCCN1', 'OC(=O)CCC(=O)O', 'COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC',
  'CCN(CC)CC(=O)Nc1c(C)cccc1C', 'On1nnc2ccccc12', 'CCCCCCCCCCO', 'O=[N+]([O-])c1ccc(O)cc1',
  'CCO.c1ccccc1', 'not-a-smiles'
];
const r4 = x => (typeof x === 'number' ? +x.toPrecision(10) : x);
module.exports = function compute(W, R) {
  const out = [];
  const pair = W.pair('hex_ea'), oct = W.data.solvents.octanol;
  const smiles = W.data.compounds.list.map(c => c.smiles).concat(EXTRA);
  for (const smi of smiles) {
    const d = W.describe(R, smi);
    if (d.error) { out.push({ smiles: smi, error: d.error }); continue; }
    const row = { smiles: smi, can: d.can, logP: r4(d.logP), logPsrc: d.logPsrc, pKsrc: d.pKsrc,
      pKa: d.pKaList.map(s => [s.type, r4(s.value)]), abr: Object.fromEntries(Object.entries(d.abr).map(([k, v]) => [k, r4(v)])),
      score: r4(d.score), logD: {} };
    for (const sv of W.data.solvents.lle) row.logD[sv.id] = [2, 7, 10].map(pH => r4(W.lle.logD(d, sv, oct, pH)));
    const cv = W.tlc.curve(pair, 'hex_ea', d, [], true);
    if (cv) row.rf_hex_ea = [0.1, 0.3, 0.6].map(phi => { const p = W.tlc.predict(pair, cv, phi); return p ? r4(p.rf) : null; });
    out.push(row);
  }
  return out;
};
