// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリの直下の LICENSE。
// 測る条件の補正を、ピークの並び（irpeak.js）に掛けてスペクトルを描く。
// 式は、係数を当てはめた Python の側（群の決め方と描き方）と同じ。
// 突き合わせは tests/check.cjs。
//
//   var C = IrPeakCond.load(json);                          // weights/ir_conditions_peak.json
//   var grp = IrPeakCond.groups(RDKit, C, smiles);          // 原子・結合の群（グラフと同じ原子の番号）
//   var gid = IrPeakCond.assign(C, peaks, grp);             // ピークごとの群の番号
//   var S = IrPeakCond.render(C, peaks, gid, 'neat');       // Float32Array(721)、400〜4000 cm^-1、5 cm^-1 刻み
//   条件：'neat'＝液体・固体（ATR、実測で当てはめた係数）、'solution'＝希薄溶液（仮の値）、'gas'＝気相（補正なし、FWHM 18）
//   var notes = IrPeakCond.notes(C, peaks, gid, 'neat');   // 掛けた補正の一覧（群・原子・ずらし・幅・強さ）
(function (root) {
  'use strict';

  var GRID0 = 400, GSTEP = 5, GN = 721;
  var GROUP_NAMES = {
    CH: 'C–H 伸縮（sp³・sp²）', CH_AR: '芳香族の C–H 伸縮', CH_SP: '末端 ≡C–H', CH_ALD: 'アルデヒドの C–H',
    OH_ALC: 'アルコールの O–H（水素結合）', OH_PHE: 'フェノールの O–H（水素結合）', OH_ACID: 'カルボン酸の O–H（二量体）',
    NH_AMIDE: 'アミド・スルホンアミドの N–H', NH_AMINE: 'アミンの N–H', NH_PYR: 'ピロール・インドール型の N–H', NH_AZOLE: 'アゾール・ピリドン型の N–H（広い帯）',
    CO_ACID: 'カルボン酸の C=O', CO_AMIDE: 'アミドの C=O', CO_ESTER: 'エステルの C=O', CO_OTHER: 'C=O（ケトン・アルデヒドなど）',
    CN: 'C≡N（脂肪族）', CN_AR: 'C≡N（芳香族）', SO: 'スルホキシドの S=O', SO2: 'SO₂', NO2: 'ニトロ', CC: 'C≡C（内部）', CC_TERM: 'C≡C（末端）',
    CUM: '累積二重結合（アジド・イソシアネートなど）',
  };

  function load(js) {
    if (js.format !== 'ir-conditions-peak-v1') throw new Error('ir_peak_conditions: 形式が違う ' + js.format);
    var C = { names: js.names, groups: js.groups, gid: {}, donors: js.donors, accept: js.accept, shiftH: js.shift_h, split: js.split,
              gain: js.gain, windows: js.windows, smarts: js.smarts, modes: {}, modeNames: js.mode_names, fitted: js.fitted, meta: js.meta };
    js.groups.forEach(function (g, i) { C.gid[g] = i; });
    Object.keys(js.modes).forEach(function (m) {
      if (!js.modes[m]) { C.modes[m] = null; return; }
      var v = {};
      js.names.forEach(function (k, i) { v[k] = js.modes[m][i]; });
      C.modes[m] = v;
    });
    return C;
  }

  function canonMol(RDKit, smiles) {
    // irgraph.js と同じ作り方（正規化 SMILES に直して読み、H を除く）→ 原子の番号がグラフと一致する
    var m = RDKit.get_mol(smiles);
    if (!m) return null;
    var can = RDKit.get_mol(m.get_smiles());
    m.delete();
    if (!can) return null;
    can.remove_hs_in_place();
    return can;
  }

  function matches(RDKit, mol, smarts) {
    var q = RDKit.get_qmol(smarts);
    if (!q) return [];
    var js = mol.get_substruct_matches(q);
    q.delete();
    var arr = JSON.parse(js || '[]');
    if (!Array.isArray(arr)) arr = arr && arr.atoms ? [arr] : [];
    return arr.map(function (x) { return x.atoms; });
  }

  // 係数を当てはめた Python の側の群の決め方と同じ。返り値 { agrp: [n], bgrp: {"i_j": 群} }（i < j）
  function groups(RDKit, C, smiles) {
    var mol = canonMol(RDKit, smiles);
    if (!mol) return null;
    try {
      var J = JSON.parse(mol.get_json()), Mo = J.molecules[0], dA = J.defaults.atom, dB = J.defaults.bond, ext = {}, i, k;
      (Mo.extensions || []).forEach(function (e) { if (e.name === 'rdkitRepresentation') ext = e; });
      var atoms = Mo.atoms || [], bonds = Mo.bonds || [], n = atoms.length;
      var z = [], nH = [], aro = new Uint8Array(n), aroB = {};
      for (i = 0; i < n; i++) {
        z.push(atoms[i].z === undefined ? dA.z : atoms[i].z);
        nH.push(atoms[i].impHs === undefined ? dA.impHs : atoms[i].impHs);
      }
      (ext.aromaticAtoms || []).forEach(function (a) { aro[a] = 1; });
      (ext.aromaticBonds || []).forEach(function (b) { aroB[b] = 1; });
      var nbrs = [], dbl = [];   // 隣の原子、芳香族でない二重結合（相手の原子）
      for (i = 0; i < n; i++) { nbrs.push([]); dbl.push([]); }
      bonds.forEach(function (B, bi) {
        var p = B.atoms[0], q = B.atoms[1], bo = B.bo === undefined ? dB.bo : B.bo;
        nbrs[p].push(q); nbrs[q].push(p);
        if (bo === 2 && !aroB[bi]) { dbl[p].push(q); dbl[q].push(p); }
      });
      var agrp = [];
      for (i = 0; i < n; i++) agrp.push(z[i] === 6 && nH[i] > 0 ? (aro[i] ? 'CH_AR' : 'CH') : 'NONE');
      var S = C.smarts, M = function (key) { return matches(RDKit, mol, S[key]); };
      ['OH_ALC', 'OH_PHE', 'OH_ACID'].forEach(function (g) { M(g).forEach(function (mt) { agrp[mt[0]] = g; }); });
      M('NH_ANY').forEach(function (mt) { agrp[mt[0]] = 'NH_AMINE'; });
      M('NH_AMIDE').forEach(function (mt) { agrp[mt[0]] = 'NH_AMIDE'; });
      var rings = ext.atomRings || [];
      M('NH_AROM').forEach(function (mt) {
        var a = mt[0];
        var azole = rings.some(function (r) {
          return r.indexOf(a) >= 0 && r.length <= 6 && r.some(function (j) { return j !== a && z[j] === 7 && aro[j]; });
        });
        var lactam = nbrs[a].some(function (nb) { return z[nb] === 6 && dbl[nb].some(function (o) { return z[o] === 8 || z[o] === 16; }); });
        agrp[a] = (azole || lactam) ? 'NH_AZOLE' : 'NH_PYR';
      });
      M('CH_SP').forEach(function (mt) { agrp[mt[0]] = 'CH_SP'; });
      if (S.CH_ALD) M('CH_ALD').forEach(function (mt) { agrp[mt[0]] = 'CH_ALD'; });   // アルデヒドの C–H（2026-11-29 に分けた）
      var bgrp = {};
      var setb = function (a, b, g, force) { var key = Math.min(a, b) + '_' + Math.max(a, b); if (force || !(key in bgrp)) bgrp[key] = g; };
      M('CO_ANY').forEach(function (mt) { setb(mt[0], mt[1], 'CO_OTHER'); });
      [['CO_ESTER', 'CO_ESTER'], ['CO_AMIDE', 'CO_AMIDE'], ['CO_ACID', 'CO_ACID'], ['CN', 'CN'], ['SO', 'SO']].forEach(function (x) {
        M(x[0]).forEach(function (mt) { setb(mt[0], mt[1], x[1], true); });
      });
      M('SO2').forEach(function (mt) { setb(mt[0], mt[1], 'SO2', true); setb(mt[0], mt[2], 'SO2', true); });
      M('NO2').forEach(function (mt) { setb(mt[0], mt[1], 'NO2', true); setb(mt[0], mt[2], 'NO2', true); });
      M('CC').forEach(function (mt) { setb(mt[0], mt[1], 'CC', true); });
      M('CC_TERM').forEach(function (mt) { setb(mt[0], mt[1], 'CC_TERM', true); });
      M('CN_AR').forEach(function (mt) { setb(mt[1], mt[2], 'CN_AR', true); });
      for (i = 0; i < n; i++) {   // 累積二重結合：芳香族でない二重結合を 2 本持つ C・N
        if ((z[i] === 6 || z[i] === 7) && dbl[i].length === 2) for (k = 0; k < 2; k++) setb(i, dbl[i][k], 'CUM', true);
      }
      // neutral sp3 CH2/CH3, with any oxygen bearing H excluded for the whole molecule.
      var alkylHs = new Uint8Array(n);
      if (!matches(RDKit, mol, '[#8;H1,H2]').length) {
        [2, 3].forEach(function (nh) {
          matches(RDKit, mol, '[#6;^3;+0;H' + nh + ']').forEach(function (mt) { alkylHs[mt[0]] = nh; });
        });
      }
      var charged = false, seen = new Uint8Array(n), stack = n ? [0] : [], reached = 0;
      for (i = 0; i < n; i++) if ((atoms[i].chg === undefined ? dA.chg : atoms[i].chg) !== 0) charged = true;
      if (n) seen[0] = 1;
      while (stack.length) { var cur = stack.pop(); reached++; nbrs[cur].forEach(function (nb) { if (!seen[nb]) { seen[nb] = 1; stack.push(nb); } }); }
      var xh = (charged || reached !== n) ? null : xhAnchor(function (s) { return matches(RDKit, mol, s); }, agrp, aro, nbrs);
      return { agrp: agrp, bgrp: bgrp, n: n, alkylHs: alkylHs, xh: xh };
    } finally { mol.delete(); }
  }

  // X–H の帯の位置を実測で決めた値に置く（2026-12-05、MODEL_CARD.md の「X–H の位置」）。
  // 対象は確かめた範囲だけ：中性・単一分子で、H を持つ N・O・S が 1 個だけの分子。
  //   アルコールの O–H：ATR 3340・透過 3370 に、水素結合の相手の種類の差を足す（C=O あり +75、エーテルだけ +40、アミン・芳香族の N あり −60）。
  //   鎖（環の外）の第二級アミド型の N–H：アミド 3300、アニリド 3320、カルバメート 3350。強さは 0.5 倍。
  // 分子ごとのモデルの位置は、実測の位置と相関がなかった（アルコール 327 分子で r = −0.03）ので使わない。
  // 突き合わせは tests/check.cjs（tests/reference_xh.json）。
  // 12/05 夜に広げた範囲：
  //   供与体が 2 個以上でも、全部がアルコールの O–H か鎖のアミド型 N–H なら当てる（ジオール・ジアミド・ヒドロキシアミド）。
  //   対象外の供与体（酸・アミン・ラクタム・[nH] など）が 1 個でも混ざる分子には当てない（外部のスペクトルで悪くなった）。
  //   供与体が 1 個のフェノール：3395（透過）／3265（ATR）＋ オルトに C=O・C=N −165、N の受容体 −145、オルト 2 置換 +115、オルトにエーテル −30、オルト以外の C=O −80。
  //   供与体が 1 個のアルキルアミン：NH₂ 3365、ジアルキルの NH 3330。アニリン型・ジアリールは良くならなかったので当てない。
  var XH = {
    OH_ATR: 3340, OH_TRANS: 3370, OH_CARBONYL: 75, OH_ETHER: 40, OH_N: -60,
    NH: { amide: 3300, anilide: 3320, carbamate: 3350 }, NH_GAIN: 0.5,
    PHE_TRANS: 3395, PHE_ATR: -130, PHE_ORTHO_HB: -165, PHE_N: -145, PHE_ORTHO2: 115, PHE_ORTHO_ETHER: -30, PHE_CARBONYL: -80,
    AMINE: { alkylamine: 3365, dialkylamine: 3330 },
  };
  var XH_N_ACC = '[NX3;H0;!$(NC=[O,S,N]);!$(N-a);!$(N-[SX4])]';
  // 返り値：当てる供与体の配列 [{ group, atom, atr, trans, gain, kind }]。対象外は null
  function xhAnchor(M, agrp, aro, nbrs) {
    var donors = M('[#7,#8,#16;!H0]').map(function (mt) { return mt[0]; });
    if (!donors.length) return null;
    var has = function (s) { return M(s).length > 0; };
    var hitAt = function (a, s) { return M(s).some(function (mt) { return mt[0] === a; }); };
    var carbonyl = has('[CX3]=[OX1]'), nAcc = has(XH_N_ACC) || has('[nX2]');
    var list = [];
    for (var k = 0; k < donors.length; k++) {
      var a = donors[k];
      if (agrp[a] === 'OH_ALC') {
        var ether = has('[OX2H0;!$(OC=O)]([#6])[#6]');
        var off = (carbonyl ? XH.OH_CARBONYL : ether ? XH.OH_ETHER : 0) + (nAcc ? XH.OH_N : 0);
        list.push({ group: 'OH_ALC', atom: a, atr: XH.OH_ATR + off, trans: XH.OH_TRANS + off, gain: 1,
                    kind: nAcc ? 'n' : carbonyl ? 'carbonyl' : ether ? 'ether' : 'none' });
      } else if (agrp[a] === 'NH_AMIDE') {
        if (hitAt(a, '[NX3;H1](C=O)C=O') || hitAt(a, '[NX3;H1]S(=O)(=O)') || hitAt(a, '[NX3;H1]C(=O)[NX3]')) return null;
        var kind = hitAt(a, '[NX3;H1]!@C(=O)[OX2]') ? 'carbamate' : hitAt(a, '[NX3;H1]!@C(=O)[#6,#1]') ?
          (nbrs[a].some(function (nb) { return aro[nb]; }) ? 'anilide' : 'amide') : null;
        if (!kind) return null;
        list.push({ group: 'NH_AMIDE', atom: a, atr: XH.NH[kind], trans: XH.NH[kind], gain: XH.NH_GAIN, kind: kind });
      } else if (donors.length === 1 && agrp[a] === 'OH_PHE') {
        var orthoHb = has('[OX2H1]c:c-[$([CX3]=O),$([N+](=O)[O-]),$([CX3]=N)]'), ortho2 = M('[OX2H1]c:c(-[!#1])').length >= 2;
        var t = XH.PHE_TRANS + (orthoHb ? XH.PHE_ORTHO_HB : 0) + (nAcc ? XH.PHE_N : 0) + (ortho2 ? XH.PHE_ORTHO2 : 0) +
          (has('[OX2H1]c:c-[OX2H0]') ? XH.PHE_ORTHO_ETHER : 0) + (carbonyl && !orthoHb ? XH.PHE_CARBONYL : 0);
        list.push({ group: 'OH_PHE', atom: a, atr: t + XH.PHE_ATR, trans: t, gain: 1, kind: orthoHb ? 'phenol_hb' : ortho2 ? 'phenol_hindered' : 'phenol' });
      } else if (donors.length === 1 && agrp[a] === 'NH_AMINE') {
        var am = hitAt(a, '[NX3;H2][CX4]') ? 'alkylamine' : hitAt(a, '[NX3;H1]([CX4])[CX4]') ? 'dialkylamine' : null;
        if (!am) return null;
        list.push({ group: 'NH_AMINE', atom: a, atr: XH.AMINE[am], trans: XH.AMINE[am], gain: 1, kind: am });
      } else return null;
    }
    return list;
  }

  // peak_table() と同じ：水素のピークは ν > 2600 の伸縮だけ群に入れる、結合のピークは群の窓の中だけ
  function assign(C, p, grp) {
    var P = p.nu.length, gid = new Int32Array(P), G = C.gid, W = C.windows;
    for (var i = 0; i < P; i++) {
      var nu = p.nu[i];
      if (p.isH[i]) {
        var g = grp.agrp[p.ownA[i]];
        if ((g === 'CH' || g === 'CH_AR' || g === 'CH_SP' || g === 'CH_ALD') && nu > 2600 && G[g] !== undefined) gid[i] = G[g];
        else if (C.donors.indexOf(g) >= 0 && nu > 2600) gid[i] = G[g];
      } else {
        var a = p.ownA[i], b = p.ownB[i], gb = grp.bgrp[Math.min(a, b) + '_' + Math.max(a, b)];
        if (gb && W[gb] && W[gb][0] <= nu && nu <= W[gb][1]) gid[i] = G[gb];
      }
    }
    if (grp.alkylHs) Object.defineProperty(gid, 'alkylHs', { value: grp.alkylHs });
    if (grp.xh) Object.defineProperty(gid, 'xh', { value: grp.xh });
    return gid;
  }

  // ピークごとの位置・幅・強さ・形（render_batch() と同じ）
  function perPeak(C, p, gid, mode, options) {
    var P = p.nu.length, out = { nu: new Float32Array(P), w: new Float32Array(P), a: new Float32Array(P), gauss: new Uint8Array(P), beta: 0 };
    var v = C.modes[mode], G = C.gid, i, k;
    if (!v) {   // 気相：補正なし（教師と同じローレンツ FWHM 18）
      for (i = 0; i < P; i++) { out.nu[i] = p.nu[i]; out.w[i] = 18; out.a[i] = p.amp[i]; }
      return out;
    }
    var gname = C.groups;
    for (i = 0; i < P; i++) {
      var g = gname[gid[i]], nu = p.nu[i];
      var s = (p.isH[i] && nu > 2600) ? 1 : v.s_fp;
      if (g === 'CH' || g === 'CH_AR' || g === 'CH_ALD') s = v.s_CH;
      var d = 0, w = v.fwhm0, gg = 1, gauss = 0;
      if (C.donors.indexOf(g) >= 0 && (g + '_d') in v) { d = v[g + '_d']; w = v[g + '_w']; gg = v[g + '_g']; gauss = 1; }
      if ((C.accept.indexOf(g) >= 0 || C.shiftH.indexOf(g) >= 0) && (g + '_d') in v) d = v[g + '_d'];
      if (C.split[g] && (C.split[g] + '_d') in v) d = v[C.split[g] + '_d'];
      if (C.gain[g] && C.gain[g] in v) gg *= v[C.gain[g]];
      if (g === 'CH' && 'CH_AL_w' in v) w = v.CH_AL_w;
      out.nu[i] = nu * s + d; out.w[i] = w; out.a[i] = p.amp[i] * gg; out.gauss[i] = gauss;
    }
    out.beta = v.beta;
    // 実測で決めた X–H の位置（液体・固体だけ。options.xhAnchor === false で前の描き方、options.xhTrans で透過の値）
    var xh = gid.xh;
    if (mode === 'neat' && xh && (!options || options.xhAnchor !== false)) {
      var byAtom = {}, shown = [];
      xh.forEach(function (x) { byAtom[x.atom] = x; });
      for (i = 0; i < P; i++) {
        var x = p.isH[i] ? byAtom[p.ownA[i]] : null;
        if (!x || gid[i] !== G[x.group]) continue;
        var target = options && options.xhTrans ? x.trans : x.atr;
        out.nu[i] = target; out.a[i] *= x.gain;
        if (!shown.some(function (s) { return s.group === x.group && s.kind === x.kind && s.nu === target; })) shown.push({ group: x.group, kind: x.kind, nu: target });
      }
      if (shown.length) out.xh = shown;   // ページの説明用（群・種類・位置。同じ物は 1 つに）
    }
    if (mode === 'neat' && gid.alkylHs && (!options || options.chEnvelope !== false)) {
      out.chEnvelope = alkylEnvelope(out, p, gid, G.CH);
    }
    return out;
  }

  // 41 discrete 5 cm^-1 bins. Moments and areas are computed after ATR weighting.
  var CH_FIRST = 2800, CH_N = 41, CH_MIX = 0.25;
  function chTaper(nu) { return Math.max(0, Math.min(1, (100 - Math.abs(nu - 2900)) / 15)); }

  function chMoments(center) {
    var area = 0, m1 = 0, m2 = 0;
    for (var j = 0; j < CH_N; j++) {
      var nu = CH_FIRST + 5 * j, x = (nu - 2900) / 100;
      var v = chTaper(nu) * Math.exp(-0.5 * Math.pow((nu - center) / 12, 2));
      area += v; m1 += x * v; m2 += x * x * v;
    }
    return [m1 / area, m2 / area];
  }
  var chCenters = [2860, 2922, 2873, 2958].map(chMoments);

  function singleEnvelope(m1, m2) {
    // The truncated Gaussian has density proportional to taper * exp(b*x + c*x²).
    // The Jacobian of its moments is the covariance matrix of x and x².
    var variance = m2 - m1 * m1, b = m1 / variance, c = -0.5 / variance;
    var profile = new Float64Array(CH_N);
    for (var iter = 0; iter < 18; iter++) {
      var t0 = 0, t1 = 0, t2 = 0, t3 = 0, t4 = 0;
      for (var j = 0; j < CH_N; j++) {
        var nu = CH_FIRST + j * 5, x = (nu - 2900) / 100, xx = x * x;
        var z = chTaper(nu) * Math.exp(b * x + c * xx);
        profile[j] = z;
        t0 += z; t1 += z * x; t2 += z * xx; t3 += z * x * xx; t4 += z * xx * xx;
      }
      t1 /= t0; t2 /= t0; t3 /= t0; t4 /= t0;
      var e1 = t1 - m1, e2 = t2 - m2;
      if (Math.max(Math.abs(e1), Math.abs(e2)) < 1e-10) {
        for (j = 0; j < CH_N; j++) profile[j] /= t0;
        return profile;
      }
      var v11 = t2 - t1 * t1, v12 = t3 - t1 * t2, v22 = t4 - t2 * t2;
      var det = v11 * v22 - v12 * v12;
      b -= (v22 * e1 - v12 * e2) / det;
      c -= (v11 * e2 - v12 * e1) / det;
    }
    throw new Error('C–H envelope moment matching did not converge');
  }

  function alkylEnvelope(q, p, gid, chId) {
    var peakArea = new Float64Array(q.a.length), areas = [0, 0], old = new Float64Array(CH_N);
    for (var i = 0; i < q.a.length; i++) {
      var nh = gid.alkylHs[p.ownA[i]];
      if (gid[i] !== chId || !p.isH[i] || !nh || !(q.a[i] > 0)) continue;
      var gamma = q.w[i] / 2;
      for (var j = 0; j < CH_N; j++) {
        var nu = CH_FIRST + j * 5, x = nu - q.nu[i];
        var intensity = q.a[i] * gamma / (Math.PI * (x * x + gamma * gamma));
        var part = intensity * Math.pow(1000 / nu, q.beta) * chTaper(nu);
        peakArea[i] += part; old[j] += part;
      }
      areas[nh - 2] += peakArea[i];
    }
    var total = areas[0] + areas[1];
    if (!total) return null;
    var target = [0, 0];
    for (var k = 0; k < 2; k++) {
      for (var n = 0; n < 2; n++) target[k] += areas[n] * (chCenters[2*n][k] + chCenters[2*n+1][k]) / (2*total);
    }
    return { shape: singleEnvelope(target[0], target[1]), old: old, total: total, peakArea: peakArea, beta: q.beta };
  }

  function contributions(q, nu) {
    var values = new Float64Array(q.nu.length), total = 0, atr = Math.pow(1000 / nu, q.beta || 0);
    var env = q.chEnvelope, taper = chTaper(nu), profile = 0;
    if (env && taper && q.beta === env.beta) {
      var pos = (nu - CH_FIRST) / 5, low = Math.floor(pos), frac = pos - low;
      profile = (1-frac) * env.shape[low] + frac * env.shape[low+1];
    }
    for (var i = 0; i < q.nu.length; i++) {
      if (!(q.a[i] > 0)) continue;
      var x = nu - q.nu[i], w = q.w[i], value;
      if (q.gauss[i]) {
        var sig = w / 2.3548;
        value = q.a[i] * Math.exp(-0.5 * (x/sig) * (x/sig)) / (sig * Math.sqrt(2*Math.PI));
      } else {
        var g = w / 2;
        value = q.a[i] * (g / Math.PI) / (x*x + g*g);
      }
      value *= atr;
      if (env && env.peakArea[i] && taper && q.beta === env.beta) {
        value += CH_MIX * (env.peakArea[i] * profile - value * taper);
      }
      values[i] = value; total += value;
    }
    return { c: values, tot: total };
  }

  function render(C, p, gid, mode, options) {
    var q = perPeak(C, p, gid, mode, options), S = new Float32Array(GN), P = q.nu.length, j;
    for (var i = 0; i < P; i++) {
      var a = q.a[i];
      if (!(a > 0)) continue;
      var c = q.nu[i], w = q.w[i];
      if (q.gauss[i]) {
        var sig = w / 2.3548, norm = a / (sig * Math.sqrt(2 * Math.PI));
        for (j = 0; j < GN; j++) { var x = (GRID0 + GSTEP * j - c) / sig; S[j] += norm * Math.exp(-0.5 * x * x); }
      } else {
        var gam = w / 2, ln = a * gam / Math.PI;
        for (j = 0; j < GN; j++) { var y = GRID0 + GSTEP * j - c; S[j] += ln / (y * y + gam * gam); }
      }
    }
    if (q.beta) for (j = 0; j < GN; j++) S[j] *= Math.pow(1000 / (GRID0 + GSTEP * j), q.beta);
    var env = q.chEnvelope;
    if (env) for (j = 0; j < CH_N; j++) S[(CH_FIRST-GRID0)/GSTEP+j] += CH_MIX * (env.total * env.shape[j] - env.old[j]);
    return S;
  }

  // 掛けた補正の一覧（ページで「なぜこの位置か」を見せる）
  function notes(C, p, gid, mode) {
    var v = C.modes[mode], res = {};
    if (!v) return [];
    var q = perPeak(C, p, gid, mode);
    for (var i = 0; i < gid.length; i++) {
      if (!gid[i]) continue;
      var g = C.groups[gid[i]], r = res[g] || (res[g] = { group: g, name: GROUP_NAMES[g] || g, atoms: [], shift: 0, fwhm: q.w[i], gain: 0, n: 0 });
      [p.ownA[i], p.ownB[i]].forEach(function (a) { if (r.atoms.indexOf(a) < 0) r.atoms.push(a); });
      r.shift += q.nu[i] - p.nu[i]; r.gain += p.amp[i] > 0 ? q.a[i] / p.amp[i] : 1; r.n++;
    }
    return Object.keys(res).map(function (k) {
      var r = res[k];
      return { group: r.group, name: r.name, atoms: r.atoms, shift: r.shift / r.n, fwhm: r.fwhm, gain: r.gain / r.n };
    });
  }

  var api = { load: load, groups: groups, assign: assign, render: render, notes: notes, perPeak: perPeak, canonMol: canonMol,
              contributions: contributions, GROUP_NAMES: GROUP_NAMES, GRID_START: GRID0, GRID_STEP: GSTEP, GRID_N: GN };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.IrPeakCond = api;
})(typeof self !== 'undefined' ? self : this);
