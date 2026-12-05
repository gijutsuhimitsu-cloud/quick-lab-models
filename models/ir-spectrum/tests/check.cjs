// SPDX-License-Identifier: MIT
// JavaScript の予測が、学習側（Python）の計算と合うかを確かめる。
//   1) reference_peaks.json.gz：176 分子の帯（位置・強さ・群）と 3 条件のスペクトル（X–H の位置と C–H の補正を入れる前の描き方）
//   2) reference_ch.json：ATR の脂肪族 C–H の帯の形の補正
//   3) reference_xh.json：実測で決めた X–H の位置（対象かどうか・位置・強さ、置いたあとの波形）
//   4) 呼び出し口（js/ir_spectrum.js）が通しで動くか
// 使い方: node tests/check.cjs   （models/ir-spectrum/ で。Node 18 以上）
'use strict';
const fs = require('fs'), path = require('path'), zlib = require('zlib');
const ROOT = path.resolve(__dirname, '..');
const RD = path.resolve(ROOT, '..', '..', 'vendor', 'rdkit');
const initRDKit = require(path.join(RD, 'RDKit_minimal.js'));
const G = require(path.join(ROOT, 'js', 'irgraph.js'));
const PK = require(path.join(ROOT, 'js', 'irpeak.js'));
const PC = require(path.join(ROOT, 'js', 'ir_peak_conditions.js'));
const PG = require(path.join(ROOT, 'js', 'ir_page.js'));
const IR = require(path.join(ROOT, 'js', 'ir_spectrum.js'));
const readJson = f => JSON.parse(fs.readFileSync(path.join(__dirname, f), 'utf8'));

(async () => {
  const RDKit = await initRDKit({ locateFile: f => path.join(RD, f) });
  const S = IR.loadNode(), M = S.model, C = S.conditions;
  const fail = [];
  const res = {};

  // 1) 帯とスペクトル
  const ref = JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(__dirname, 'reference_peaks.json.gz'))).toString('utf8'));
  const worst = { nu: 0, amp: 0, gas: 0, neat: 0, solution: 0 };
  let groupMismatch = 0;
  const off = { chEnvelope: false, xhAnchor: false }, times = [];
  for (const r of ref.refs) {
    const t0 = process.hrtime.bigint();
    const g = G.fromSmiles(RDKit, r.smi), p = PK.peaks(M, g), gid = PC.assign(C, p, PC.groups(RDKit, C, r.smi));
    const sp = { gas: PC.render(C, p, gid, 'gas'), neat: PC.render(C, p, gid, 'neat', off), solution: PC.render(C, p, gid, 'solution') };
    times.push(Number(process.hrtime.bigint() - t0) / 1e6);
    if (p.nu.length !== r.nu.length) { fail.push('peak count ' + r.smi); continue; }
    let ma = 0, da = 0;
    for (let i = 0; i < r.nu.length; i++) {
      worst.nu = Math.max(worst.nu, Math.abs(p.nu[i] - r.nu[i]));
      da = Math.max(da, Math.abs(p.amp[i] - r.amp[i])); ma = Math.max(ma, r.amp[i]);
      if (gid[i] !== r.gid[i]) groupMismatch++;
    }
    worst.amp = Math.max(worst.amp, da / ma);
    for (const m of ['gas', 'neat', 'solution']) {
      let mx = 0, err = 0;
      for (let j = 0; j < r[m].length; j++) { mx = Math.max(mx, r[m][j]); err = Math.max(err, Math.abs(sp[m][j] - r[m][j])); }
      worst[m] = Math.max(worst[m], err / mx);
    }
  }
  times.sort((a, b) => a - b);
  if (groupMismatch) fail.push('group mismatch ' + groupMismatch);
  if (!(worst.nu < 0.05 && worst.amp < 1e-3 && worst.gas < 1e-3 && worst.neat < 1e-3 && worst.solution < 1e-3)) fail.push('spectra ' + JSON.stringify(worst));
  res.peaks = { molecules: ref.refs.length, group_mismatch: groupMismatch, worst, predict_ms_median: +times[times.length >> 1].toFixed(2) };

  // 2) C–H の帯の形
  let worstCh = 0;
  for (const f of readJson('reference_ch.json')) {
    const g = G.fromSmiles(RDKit, f.smiles), p = PK.peaks(M, g), gid = PC.assign(C, p, PC.groups(RDKit, C, f.smiles));
    const base = PC.render(C, p, gid, 'neat', off), pred = PC.render(C, p, gid, 'neat', { xhAnchor: false });
    const active = !!PC.perPeak(C, p, gid, 'neat', { xhAnchor: false }).chEnvelope;
    if (active !== f.active) fail.push('C–H active ' + f.smiles);
    if (!f.corrected) continue;
    const scale = Math.max(...f.baseline);
    for (let k = 0; k <= 40; k++) {
      const j = (2800 + 5 * k - 400) / 5;
      worstCh = Math.max(worstCh, Math.abs(pred[j] - f.corrected[k]) / scale, Math.abs(base[j] - f.baseline[k]) / scale);
    }
  }
  if (!(worstCh < 5e-4)) fail.push('C–H envelope ' + worstCh);
  res.ch_envelope = { worst_relative_error: worstCh };

  // 3) X–H の位置
  const fx = readJson('reference_xh.json');
  const key = v => JSON.stringify(v), order = (a, b) => key(a) < key(b) ? -1 : key(a) > key(b) ? 1 : 0;
  let mismatch = 0, inDomain = 0, worstXh = 0;
  for (const [smiles, want] of fx.classes) {
    const grp = PC.groups(RDKit, C, smiles);
    const got = grp && grp.xh ? grp.xh.map(x => [x.group, x.kind, x.atr, x.trans, x.gain]).sort(order) : null;
    if (got) inDomain++;
    if (key(got) !== key(want ? want.sort(order) : null)) { mismatch++; if (mismatch <= 3) fail.push('X–H class ' + smiles); }
  }
  for (const w of fx.waves) {
    const g = G.fromSmiles(RDKit, w.smiles), p = PK.peaks(M, g), gid = PC.assign(C, p, PC.groups(RDKit, C, w.smiles));
    const on = { chEnvelope: false, xhTrans: !!w.trans };
    const base = PC.render(C, p, gid, 'neat', off), pred = PC.render(C, p, gid, 'neat', on), q = PC.perPeak(C, p, gid, 'neat', on);
    if (!w.active) { if (q.xh) fail.push('X–H should be inactive ' + w.smiles); continue; }
    for (let nu = 2700, k = 0; nu <= 3800; nu += 5, k++) {
      const j = (nu - 400) / 5;
      worstXh = Math.max(worstXh, Math.abs(base[j] - w.base[k]) / w.scale, Math.abs(pred[j] - w.new[k]) / w.scale);
      if (Math.abs(PG.contributions(q, nu).tot - pred[j]) > 1e-5 * w.scale) fail.push('attribution ' + w.smiles + ' ' + nu);
    }
  }
  if (!(worstXh < 5e-4)) fail.push('X–H waves ' + worstXh);
  res.xh = { molecules: fx.classes.length, in_domain: inDomain, class_mismatch: mismatch, waves: fx.waves.length, worst_relative_error: worstXh };

  // 4) 呼び出し口
  const e = S.predict(RDKit, 'CCO'), a = S.predict(RDKit, 'CC(=O)NC', { mode: 'transmission' }), b = S.predict(RDKit, 'CCOC(=O)c1ccccc1');
  if (!(e.ok && e.anchors.length === 1 && e.anchors[0].nu === 3340)) fail.push('predict ethanol');
  if (!(a.ok && a.anchors[0].nu === 3300 && a.carbonyl && a.carbonyl.wavenumber > 1600)) fail.push('predict N-methylacetamide');
  if (!(b.ok && b.anchors.length === 0 && b.carbonyl && b.peaks.some(pk => pk.group === 'CO_ESTER'))) fail.push('predict ethyl benzoate');
  if (S.predict(RDKit, 'not a smiles').ok) fail.push('bad smiles');
  if (!S.predict(RDKit, '[Na+].[Cl-]').warnings.length) fail.push('salt warning');
  res.entry = { ethanol_OH: e.anchors[0] && e.anchors[0].nu, amide_NH: a.anchors[0] && a.anchors[0].nu, ester_CO: b.carbonyl && b.carbonyl.wavenumber, version: S.version };

  res.pass = fail.length === 0;
  if (fail.length) res.fail = fail.slice(0, 12);
  console.log(JSON.stringify(res, null, 1));
  if (fail.length) process.exitCode = 1;
})().catch(err => { console.error(err); process.exitCode = 1; });
