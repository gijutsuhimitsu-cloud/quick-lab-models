// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリ直下の LICENSE。
// TLC → フラッシュカラム・分液・緩衝液：呼び出し口（0.1）。
//   部品（tlc_model.js・lle_model.js・buffer_model.js・chem.js ほか）と重み（weights/*.json）をまとめて、
//   体験ページ（https://gijutsu-himitsu.com/lab/workup/）と同じ順で成分を作る。
//
// Node:
//   const W = require('./tlc_workup.js').loadNode();          // 部品と weights/ を読む
//   const R = await require('../../../vendor/rdkit/RDKit_minimal.js')();
//   const c = W.describe(R, 'O=C(O)c1ccccc1');               // 構造 → 成分（log P・pKa・Abraham の記述子・TLC の見込みの点数）
//   W.lle.logD(c, W.solvent('etoac'), W.data.solvents.octanol, 7)
//
// ブラウザ: examples/browser.html を見る（部品を <script> で読み、weights/ を fetch して TlcWorkup.fromData(parts, data)）。
(function (root) {
  'use strict';
  var WEIGHTS = ['buffers', 'compounds', 'measured', 'solute_model', 'solvents', 'tlc_fit'];
  var VERSION = '0.1';

  function strip(o) { var c = {}; Object.keys(o).forEach(function (k) { if (k !== '_meta') c[k] = o[k]; }); return c; }

  // parts = { F: features.js, P: pka_rules.js, Par: parent.js, A: abraham.js, Chem: chem.js, tlc, lle, buf }
  // data  = weights/*.json を読んだ物（キーは WEIGHTS の名前）
  function fromData(parts, data) {
    var D = {};
    WEIGHTS.forEach(function (k) { if (!data[k]) throw new Error('weights/' + k + '.json がない'); D[k] = strip(data[k]); });
    var presetCan = null;

    function canon(R, smi) { var m = null; try { m = R.get_mol(smi); return m && m.is_valid() ? m.get_smiles() : null; } catch (e) { return null; } finally { if (m) m.delete(); } }

    // 構造（SMILES）→ 成分。体験ページの「分子を追加」と同じ順：
    //   1) 一覧（weights/compounds.json）にある分子なら、一覧の値（実測の log P・pKa が入っている物がある）
    //   2) 実測の表（weights/measured.json）にある分子なら、log P と pKa を実測に置き換える
    //   3) どちらでもなければ、規則の pKa と Crippen の log P
    // 返り値の logPsrc は crippen / logd（実測）、pKsrc は rule / logd / rep（代表値）。error があれば読めなかった（parse・mixture・large）。
    function describe(R, smi) {
      var d = parts.Chem.describe(R, smi, { F: parts.F, A: parts.A, solute: D.solute_model, fit: D.tlc_fit, P: parts.P, Par: parts.Par });
      if (d.error) return d;
      if (!presetCan) { presetCan = {}; D.compounds.list.forEach(function (c) { var k = canon(R, c.smiles); if (k) presetCan[k] = c; }); }
      var pre = presetCan[d.can];
      if (pre) {
        // 一覧の値を写す。塩の形（相手つき）で入れた時は、相手（d.ctr）は入力の物を残す
        return Object.assign({}, d, { id: pre.id, name: pre.name, logP: pre.logP, pKaList: pre.pKaList.map(function (x) { return Object.assign({}, x); }),
          cpl: pre.cpl || null, abr: pre.abr, perm: !!pre.perm, score: pre.score, scoreDM: pre.scoreDM, logPsrc: pre.logPsrc, pKsrc: pre.pKsrc });
      }
      d.logPsrc = 'crippen'; d.pKsrc = 'rule';
      var ms = D.measured.table[d.can];
      if (ms) {
        if (ms[0] != null) { d.logP = ms[0]; d.logPsrc = 'logd'; }
        // 同じ種類（酸・塩基）の部位のうち、規則の値がいちばん近い物を実測の値に置き換える。
        // 同じ種類の部位が 2 つ並ぶ対称な分子（効き合いでつながる）は、部位の値＝見かけの値 ± log 2 にして 2 つともそろえる
        var ty = ms[2] === 'a' ? 'acid' : 'base';
        var same = d.pKaList.map(function (s, i) { return [s.type === ty ? Math.abs(s.value - ms[1]) : Infinity, i]; })
          .filter(function (x) { return isFinite(x[0]); }).sort(function (a, b) { return a[0] - b[0]; });
        if (same.length) {
          var s0 = d.pKaList[same[0][1]], twin = same.length > 1 ? d.pKaList[same[1][1]] : null;
          var linked = twin && d.cpl && s0.id != null && twin.id != null && (d.cpl[s0.id + '_' + twin.id] || d.cpl[twin.id + '_' + s0.id]);
          if (linked && Math.abs(s0.value - twin.value) < 0.3) { var v = +(ms[1] + (ty === 'acid' ? 0.301 : -0.301)).toFixed(2); s0.value = v; twin.value = v; }
          else s0.value = ms[1];
        } else d.pKaList.unshift({ value: ms[1], type: ty });
        d.pKaList.sort(function (a, b) { return (a.type === 'acid' ? a.value : 14 - a.value) - (b.type === 'acid' ? b.value : 14 - b.value); });
        d.pKsrc = 'logd';
      }
      return d;
    }

    return {
      VERSION: VERSION, data: D, tlc: parts.tlc, lle: parts.lle, buf: parts.buf, chem: parts.Chem, describe: describe,
      compound: function (id) { return D.compounds.list.find(function (c) { return c.id === id; }); },
      solvent: function (id) { return D.solvents.lle.find(function (s) { return s.id === id; }); },
      buffer: function (id) { return D.buffers.systems.find(function (s) { return s.id === id; }); },
      pair: function (id) { return D.tlc_fit.pairs[id]; }
    };
  }

  // Node だけ：同じフォルダの部品と ../weights/ を読む
  function loadNode(weightsDir) {
    var path = require('path'), fs = require('fs'), here = __dirname, W = weightsDir || path.join(here, '..', 'weights');
    var parts = {
      F: require(path.join(here, 'features.js')), P: require(path.join(here, 'pka_rules.js')), Par: require(path.join(here, 'parent.js')),
      A: require(path.join(here, 'abraham.js')), Chem: require(path.join(here, 'chem.js')),
      tlc: require(path.join(here, 'tlc_model.js')), lle: require(path.join(here, 'lle_model.js')), buf: require(path.join(here, 'buffer_model.js'))
    };
    var data = {};
    WEIGHTS.forEach(function (k) { data[k] = JSON.parse(fs.readFileSync(path.join(W, k + '.json'), 'utf8')); });
    return fromData(parts, data);
  }

  var api = { VERSION: VERSION, WEIGHTS: WEIGHTS, fromData: fromData, loadNode: loadNode };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.TlcWorkup = api;
})(typeof self !== 'undefined' ? self : this);
