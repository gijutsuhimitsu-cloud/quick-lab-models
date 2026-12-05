// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリの直下の LICENSE。
// IR スペクトルの予測の呼び出し口。SMILES から、400〜4000 cm^-1（5 cm^-1 刻み、721 点）のスペクトルと、帯の帰属を返す。
// 中身は irgraph.js（分子のグラフ）→ irpeak.js（結合・水素ごとの帯）→ ir_peak_conditions.js（測り方の補正）→ ir_page.js（帯の拾い出しと帰属）。
//
//   Node:    const IR = require('./js/ir_spectrum.js').loadNode();          // weights/ を読む
//   Browser: IrSpectrum.load('weights/').then(function (IR) { ... });        // 先に js/ の 5 つを <script> で読む
//   const r = IR.predict(RDKit, 'CCOC(=O)c1ccccc1', { mode: 'atr' });        // RDKit は RDKit.js（vendor/rdkit）の初期化済みの物
//   r.absorbance  Float32Array(721)  最も強い帯を 1 にした相対の吸光度
//   r.peaks       [{ wavenumber, relative, strength, assignment: [{ label, fraction }], group, atoms }]
//   r.anchors     実測で位置を決めた X–H の帯 [{ group, kind, nu }]（無ければ []）
//   r.carbonyl    単一のアミド・エステルの C=O の位置の目安 { name, wavenumber }（無ければ null）
//   r.warnings    学習の範囲の外などの注意 [{ lv, t, d }]
// mode: 'atr'（液体・固体の ATR。既定）・'transmission'（KBr・液膜。仮）・'solution'（希薄溶液。仮）・'gas'（補正なし）
(function (root) {
  'use strict';
  var isNode = typeof module !== 'undefined' && module.exports;
  var G = isNode ? require('./irgraph.js') : root.IrGraph;
  var PK = isNode ? require('./irpeak.js') : root.IrPeak;
  var PC = isNode ? require('./ir_peak_conditions.js') : root.IrPeakCond;
  var PG = isNode ? require('./ir_page.js') : root.IrPage;
  var CO = isNode ? require('./ir_carbonyl.js') : root.IrCarbonyl;
  var MODES = { atr: 'neat', transmission: 'neat_trans', solution: 'solution', gas: 'gas' };
  var GRID = { start: 400, step: 5, n: 721 };

  function make(weights, conditions) {
    var M = PK.load(weights), C = PC.load(conditions);
    var version = (conditions.meta && conditions.meta.version) || '';

    function predict(RDKit, smiles, opt) {
      var name = (opt && opt.mode) || 'atr', mode = MODES[name];
      if (!mode) throw new Error('ir_spectrum: mode は atr・transmission・solution・gas のどれか（' + name + '）');
      var warnings = PG.domainCheck(RDKit, smiles);
      var g = G.fromSmiles(RDKit, smiles);
      if (!g) return { ok: false, mode: name, warnings: warnings.length ? warnings : [{ lv: 'no', t: '構造を読めません', d: 'SMILES を確かめてください。' }] };
      g.hints = PG.labelHints(RDKit, smiles);
      var p = PK.peaks(M, g), gid = PC.assign(C, p, PC.groups(RDKit, C, smiles)), S, q;
      if (mode === 'neat_trans') {   // 透過：ATR の予測から侵入深さの効き (1000/ν)^1 を外す
        var o = { chEnvelope: false, xhTrans: true };
        S = PG.atrToTrans(PC.render(C, p, gid, 'neat', o));
        q = PC.perPeak(C, p, gid, 'neat', o);
        q.beta = Math.max(0, C.modes.neat.beta - PG.ATR_TRANS_EXP);
      } else { S = PC.render(C, p, gid, mode); q = PC.perPeak(C, p, gid, mode); }
      var A = PG.normalize(S);
      var peaks = PG.findPeaks(A).map(function (pk) {
        var a = PG.assign(p, gid, C.groups, q, g, pk.nu);
        return { wavenumber: pk.nu, relative: pk.rel, strength: PG.strengthWord(pk.rel),
                 assignment: a.parts.map(function (x) { return { label: x.label, fraction: x.frac }; }),
                 group: a.parts.length ? C.groups[gid[a.parts[0].i]] : 'NONE', atoms: a.atoms };
      }).sort(function (x, y) { return y.wavenumber - x.wavenumber; });
      var m = RDKit.get_mol(smiles), can = smiles, carbonyl = null;
      try {
        can = m.get_smiles();
        var type = CO.classify(RDKit, m), nu = CO.estimate(type, mode, S, q, gid, C.gid);
        if (nu !== null) carbonyl = { name: type.name, wavenumber: nu };
      } finally { m.delete(); }
      return { ok: true, smiles: can, mode: name, grid: GRID, raw: S, absorbance: A, peaks: peaks, anchors: q.xh || [], carbonyl: carbonyl, warnings: warnings };
    }
    function wavenumbers() { var w = new Float32Array(GRID.n); for (var j = 0; j < GRID.n; j++) w[j] = GRID.start + GRID.step * j; return w; }
    return { predict: predict, wavenumbers: wavenumbers, grid: GRID, version: version, model: M, conditions: C };
  }

  function loadNode(dir) {
    var fs = require('fs'), path = require('path');
    dir = dir || path.join(__dirname, '..', 'weights');
    var read = function (f) { return JSON.parse(fs.readFileSync(path.join(dir, f), 'utf8')); };
    return make(read('ir_peak_f16.json'), read('ir_conditions_peak.json'));
  }
  function load(base) {
    base = (base || 'weights/').replace(/\/?$/, '/');
    var get = function (f) { return fetch(base + f).then(function (r) { if (!r.ok) throw new Error(f + ' ' + r.status); return r.json(); }); };
    return Promise.all([get('ir_peak_f16.json'), get('ir_conditions_peak.json')]).then(function (x) { return make(x[0], x[1]); });
  }

  var api = { make: make, loadNode: loadNode, load: load, MODES: Object.keys(MODES) };
  if (isNode) module.exports = api; else root.IrSpectrum = api;
})(typeof self !== 'undefined' ? self : this);
