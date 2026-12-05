// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリの直下の LICENSE。
// IR 予測のページの決まり（画面に依らない部分。Node でも動く。サイトのページと同じ決まり）。
//   ピークの拾い出し・ピークの帰属と原子の寄与・測る前の赤札・重ねる帯（ダイヤ・CO₂・溶媒）・
//   手元の実測の読み込み（CSV・TSV・JCAMP-DX）と格子への直し・形の近さ・学習の範囲の確かめ
(function (root) {
  'use strict';

  var G0 = 400, GS = 5, GN = 721;
  var ELEM_Z = [6, 7, 8, 16, 9, 17, 35, 53, 15, 5, 14, 34, 1, 11, 19, 33];
  var SYM = { 1: 'H', 5: 'B', 6: 'C', 7: 'N', 8: 'O', 9: 'F', 11: 'Na', 14: 'Si', 15: 'P', 16: 'S', 17: 'Cl', 19: 'K', 33: 'As', 34: 'Se', 35: 'Br', 53: 'I' };
  var OK_Z = { 1: 1, 5: 1, 6: 1, 7: 1, 8: 1, 9: 1, 14: 1, 15: 1, 16: 1, 17: 1, 35: 1, 53: 1 };   // 教師（AIMNet2）を作った元素

  // 重ねる帯（cm^-1）。ダイヤの吸収帯は atr_ftir のページ（lib/presets.js）と同じ値
  var BANDS = {
    diamond: { name: 'ダイヤ ATR 結晶の吸収帯', ranges: [[1900, 2400]] },
    co2: { name: '大気の CO₂', ranges: [[2280, 2390], [640, 690]] },
    water: { name: '大気の水蒸気（細かい線）', ranges: [[3500, 3950], [1350, 1900]] },
  };
  // 溶媒の強い吸収（目安。液膜・溶液セルで光がほとんど通らない所。教科書の表の値）
  // 2026-11-29：外部レビューの指摘で、MeCN の C–H、D₂O の広い O–D と低い波数の秤動、DMSO の C–S、THF の環の伸縮を足し、名前の書き方をそろえた
  var SOLVENTS = {
    CHCl3: { name: 'CHCl₃（クロロホルム）', ranges: [[3000, 3040], [1200, 1240], [660, 800]] },
    CCl4: { name: 'CCl₄（四塩化炭素）', ranges: [[720, 820]] },
    DMSO: { name: 'DMSO（ジメチルスルホキシド）', ranges: [[2900, 3010], [1400, 1440], [1000, 1070], [940, 960], [670, 710]] },
    D2O: { name: 'D₂O（重水）', ranges: [[2150, 2750], [1150, 1250], [400, 750]] },
    MeCN: { name: 'MeCN（アセトニトリル）', ranges: [[2940, 3010], [2240, 2270], [1360, 1460], [1030, 1050], [910, 930]] },
    THF: { name: 'THF（テトラヒドロフラン）', ranges: [[2840, 3000], [1040, 1090], [900, 920]] },
  };
  var ATR_TRANS_EXP = 1.0;   // ATR → 透過の換算の指数（侵入深さが波長に比例するので 1。当てはめた β の 1.5 ではない）
  // X–H の伸縮とみなす下限の波数（元素ごと）。P–H 2280〜2440、Si–H 2100〜2250、S–H 2550〜2600、B–H 2350〜2600 の伸縮を、変角と取り違えない
  var XH_STRETCH_MIN = { C: 2600, N: 2600, O: 2600, S: 2350, B: 2000, P: 1950, Si: 1900 };

  var LABEL = {
    CH: 'C–H 伸縮（sp³・sp²）', CH_AR: '芳香環の C–H 伸縮', CH_SP: '末端 ≡C–H 伸縮', CH_ALD: 'アルデヒドの C–H 伸縮',
    OH_ALC: 'O–H 伸縮（アルコール、水素結合で広い）', OH_PHE: 'O–H 伸縮（フェノール、水素結合で広い）', OH_ACID: 'O–H 伸縮（カルボン酸の二量体、非常に広い）',
    NH_AMIDE: 'N–H 伸縮（アミド・スルホンアミド）', NH_AMINE: 'N–H 伸縮（アミン）', NH_PYR: 'N–H 伸縮（ピロール・インドール型）', NH_AZOLE: 'N–H 伸縮（アゾール・ピリドン型、非常に広い）',
    CO_ACID: 'C=O 伸縮（カルボン酸）', CO_AMIDE: 'C=O 伸縮（アミド I）', CO_ESTER: 'C=O 伸縮（エステル）', CO_OTHER: 'C=O 伸縮（ケトン・アルデヒドなど）',
    CN: 'C≡N 伸縮', CN_AR: 'C≡N 伸縮（芳香族）', SO: 'S=O 伸縮（スルホキシド）', SO2: 'SO₂ 伸縮', NO2: 'NO₂ 伸縮',
    CC: 'C≡C 伸縮（内部。対称に近いと弱い）', CC_TERM: 'C≡C 伸縮（末端）', CUM: '累積二重結合の非対称伸縮（アジド・イソシアネートなど）',
  };
  // 表示だけの帰属の細分（補正の群は変えない。補正の係数は群ごとに当てはめてあるため）。RDKit の SMARTS で分子ごとに 1 回決める
  //   結合：C=O の種類（環の中・無水物・カルバメート・尿素・酸塩化物・イミド）、C=C、C=N、P=O、Si–O、C–O
  //   水素：アルデヒド・アルケンの C–H、第二級アミドの N–H 変角（アミド II）、CH₂・CH₃ の変角、芳香環の C–H の面外変角
  //   [SMARTS, 言葉, 結合の 2 原子の番号, 波数の窓]（窓の外の帯＝その結合の別の振動には付けない）。上ほど優先
  var HINT_BONDS = [
    ['[#6X3;a](=[OX1])', 'C=O 伸縮（環の中のカルボニル：ピリドン・クマリンなど）', [0, 1], [1550, 1950]],
    ['[CX3](=[OX1])[OX2][CX3]=[OX1]', 'C=O 伸縮（酸無水物、2 本に分かれる）', [0, 1], [1700, 1950]],
    ['[NX3][CX3](=[OX1])[OX2]', 'C=O 伸縮（カルバメート・ウレタン）', [1, 2], [1600, 1850]],
    ['[NX3][CX3](=[OX1])[NX3]', 'C=O 伸縮（尿素）', [1, 2], [1550, 1800]],
    ['[CX3](=[OX1])[Cl,Br]', 'C=O 伸縮（酸ハロゲン化物）', [0, 1], [1700, 1950]],
    ['[CX3](=[OX1])[NX3][CX3]=[OX1]', 'C=O 伸縮（イミド、2 本に分かれる）', [0, 1], [1600, 1850]],
    ['[CX3;!a]=[CX3;!a]', 'C=C 伸縮', [0, 1], [1550, 1720]],
    ['[CX3]=[NX2]', 'C=N 伸縮', [0, 1], [1550, 1720]],
    ['[PX4]=[OX1]', 'P=O 伸縮', [0, 1], [1100, 1350]],
    ['[Si][OX2]', 'Si–O 伸縮', [0, 1], [950, 1150]],
    ['[CX3](=[OX1])[OX2]', 'C–O 伸縮（エステル・カルボン酸の C(=O)–O）', [0, 2], [1150, 1350]],
    ['[CX4][OX2]', 'C–O 伸縮', [0, 1], [1000, 1300]],
  ];
  //   [SMARTS, 言葉, 水素の付いた原子の番号, 波数の下限, 上限]
  var HINT_H = [
    // アミド II：モデルの N–H 変角は 1650〜1710 に出ることが多い（実測の液体・固体は 1510〜1570）。窓は広めにとる
    ['[NX3H1]([#6])[CX3]=[OX1]', 'アミド II（N–H 変角と C–N 伸縮）', 0, 1300, 1750],
    ['[CX3H1,CX3H2;!a;!$(C=O)]=[#6]', '=C–H 伸縮（アルケン）', 0, 2950, 3200],
    ['[CX4;H2,H3]', 'CH₂・CH₃ の変角', 0, 1300, 1500],
    ['[cH]', '芳香環の C–H 面外変角（置換の型で位置が変わる）', 0, 650, 950],
    ['[cH]', '芳香環の C–H 面内変角', 0, 1000, 1300],
  ];
  function labelHints(RDKit, smiles) {
    var out = { bond: {}, h: {} }, m = null;
    try {
      var m0 = RDKit.get_mol(smiles);
      if (!m0) return out;
      m = RDKit.get_mol(m0.get_smiles()); m0.delete();
      if (!m) return out;
      m.remove_hs_in_place();   // irgraph.js と同じ原子の番号
      var hits = function (s) {
        var q = RDKit.get_qmol(s); if (!q) return [];
        var js = m.get_substruct_matches(q); q.delete();
        var arr = JSON.parse(js || '[]'); if (!Array.isArray(arr)) arr = arr && arr.atoms ? [arr] : [];
        return arr.map(function (x) { return x.atoms; });
      };
      HINT_BONDS.forEach(function (h) {
        hits(h[0]).forEach(function (mt) {
          var a = mt[h[2][0]], b = mt[h[2][1]], key = Math.min(a, b) + '_' + Math.max(a, b);
          if (!(key in out.bond)) out.bond[key] = [h[1], h[3][0], h[3][1]];
        });
      });
      HINT_H.forEach(function (h) {
        hits(h[0]).forEach(function (mt) { var a = mt[h[2]]; (out.h[a] = out.h[a] || []).push([h[1], h[3], h[4]]); });
      });
    } catch (e) { /* 帰属の細分は無くても描ける */ } finally { if (m) m.delete(); }
    return out;
  }
  var BOND_CH = { 0: '–', 1: '=', 2: '≡', 3: ':', 4: '–' };

  // ---------- スペクトルの扱い ----------
  function grid(j) { return G0 + GS * j; }
  function idx(nu) { return Math.round((nu - G0) / GS); }
  function maxOf(S) { var m = 0; for (var j = 0; j < S.length; j++) if (S[j] > m) m = S[j]; return m; }
  function normalize(S) { var m = maxOf(S), o = new Float32Array(S.length); if (m > 0) for (var j = 0; j < S.length; j++) o[j] = S[j] / m; return o; }
  // 透過率（%）：最も強い帯で 10 %T（A = 1）になるように置く
  function toT(Arel) { var o = new Float32Array(Arel.length); for (var j = 0; j < Arel.length; j++) o[j] = 100 * Math.pow(10, -Arel[j]); return o; }
  // 透過（KBr・液膜）：ATR に当てはめた予測から、ATR の侵入深さの効き (1000/ν)^1 を外す。
  // 当てはめた β（1.5、範囲の上限）で割ると高い波数が強くなりすぎる（ピークの一覧の強さの印〈KBr・液膜〉で大小の一致 0.680。指数 1 なら 0.723）
  function atrToTrans(S, b) { var e = b === undefined ? ATR_TRANS_EXP : b, o = new Float32Array(S.length); for (var j = 0; j < S.length; j++) o[j] = S[j] / Math.pow(1000 / grid(j), e); return o; }

  // 極大を拾う：高さ（最大に対する割合）と、両側の谷からの高さ（突出度）で絞る。放物線で位置を細かくする
  function findPeaks(S, opt) {
    opt = opt || {};
    var minRel = opt.minRel || 0.04, minProm = opt.minProm || 0.025, m = maxOf(S), out = [], j;
    if (!(m > 0)) return out;
    for (j = 1; j < S.length - 1; j++) {
      if (!(S[j] >= S[j - 1] && S[j] > S[j + 1]) || S[j] < minRel * m) continue;
      var lo = S[j], hi = S[j], k;
      for (k = j - 1; k >= 0 && S[k] <= S[j]; k--) if (S[k] < lo) lo = S[k];
      var leftMin = lo;
      lo = S[j];
      for (k = j + 1; k < S.length && S[k] <= S[j]; k++) if (S[k] < lo) lo = S[k];
      var prom = S[j] - Math.max(leftMin, lo);
      if (prom < minProm * m) continue;
      var a = S[j - 1], b = S[j], c = S[j + 1], den = a - 2 * b + c, off = den !== 0 ? 0.5 * (a - c) / den : 0;
      if (off > 0.5 || off < -0.5) off = 0;
      out.push({ nu: grid(j) + off * GS, j: j, rel: b / m, prom: prom / m });
      void hi;
    }
    out.sort(function (x, y) { return y.rel - x.rel; });
    return out;
  }
  function strengthWord(rel) { return rel >= 0.6 ? '強' : rel >= 0.25 ? '中' : '弱'; }

  // Rendering and assignment use the same redistribution of each alkyl peak's area.
  var conditions = typeof module !== 'undefined' && module.exports ? require('./ir_peak_conditions.js') : root.IrPeakCond;
  var contributions = conditions.contributions;

  // 帰属：その波数で寄与の大きいピークから、群の名前（無ければ持ち主の原子と結合）と、原子・結合の強調
  function assign(p, gid, groupNames, q, graph, nu) {
    var r = contributions(q, nu), order = [], i;
    for (i = 0; i < r.c.length; i++) if (r.c[i] > 0) order.push(i);
    order.sort(function (a, b) { return r.c[b] - r.c[a]; });
    var atomW = new Float64Array(graph.n), bondSel = {}, parts = [], acc = 0;
    for (var k = 0; k < order.length && acc < 0.85 * r.tot; k++) {
      i = order[k];
      var f = r.c[i] / r.tot;
      if (f < 0.06 && parts.length) break;
      acc += r.c[i];
      if (p.isH[i]) atomW[p.ownA[i]] += f; else { atomW[p.ownA[i]] += f / 2; atomW[p.ownB[i]] += f / 2; bondSel[p.ownA[i] + '_' + p.ownB[i]] = 1; }
      parts.push({ i: i, frac: f, label: peakLabel(p, gid, groupNames, graph, i) });
    }
    var merged = [];
    parts.forEach(function (x) {
      var e = merged.filter(function (m) { return m.label === x.label; })[0];
      if (e) e.frac += x.frac; else merged.push({ label: x.label, frac: x.frac, i: x.i });
    });
    merged.sort(function (a, b) { return b.frac - a.frac; });
    var atoms = [], mx = 0;
    for (i = 0; i < graph.n; i++) if (atomW[i] > mx) mx = atomW[i];
    for (i = 0; i < graph.n; i++) if (atomW[i] >= 0.25 * mx && atomW[i] > 0) atoms.push(i);
    var bonds = [];
    for (var q2 = 0; q2 < graph.nb; q2++) {
      var A = graph.a[q2], B = graph.b[q2];
      if (bondSel[A + '_' + B] || bondSel[B + '_' + A] || (atoms.indexOf(A) >= 0 && atoms.indexOf(B) >= 0 && (bondSel[A + '_' + B] || bondSel[B + '_' + A]))) bonds.push(q2);
    }
    return { nu: nu, parts: merged, atoms: atoms, bonds: bonds, atomWeight: atomW, total: r.tot };
  }

  function elemSym(graph, i) { var e = graph.atom[i * 8]; return SYM[ELEM_Z[e]] || '?'; }

  // graph.hints（labelHints の結果）があれば、表示の言葉を細かくする。無くても描ける
  function peakLabel(p, gid, groupNames, graph, i) {
    var g = groupNames[gid[i]], H = graph.hints || { bond: {}, h: {} }, nu = p.nu[i], k;
    if (p.isH[i]) {
      var a = p.ownA[i], el = elemSym(graph, a), hs = H.h[a] || [];
      for (k = 0; k < hs.length; k++) if (nu >= hs[k][1] && nu <= hs[k][2]) return hs[k][0];
      if (g && g !== 'NONE' && LABEL[g]) return LABEL[g];
      return nu > (XH_STRETCH_MIN[el] || 2600) ? el + '–H 伸縮' : el + '–H の変角';
    }
    var A = p.ownA[i], B = p.ownB[i], hb = H.bond[Math.min(A, B) + '_' + Math.max(A, B)];
    if (hb && nu >= hb[1] && nu <= hb[2] && (!g || g === 'NONE' || /^CO_/.test(g))) return hb[0];
    if (g && g !== 'NONE' && LABEL[g]) return LABEL[g];
    var bt = 0;
    for (var q = 0; q < graph.nb; q++) if ((graph.a[q] === A && graph.b[q] === B) || (graph.a[q] === B && graph.b[q] === A)) { bt = graph.bond[q * 3]; break; }
    if (bt === 3) return '芳香環の骨格振動（環の ' + elemSym(graph, A) + '–' + elemSym(graph, B) + '）';
    var s = [elemSym(graph, A), elemSym(graph, B)].sort().join(BOND_CH[bt] || '–');
    return s + ' を含む骨格振動（伸縮と変角の混ざり）';
  }

  // ---------- 学習の範囲 ----------
  // mol は RDKit.js の分子。返り値 [{lv:'no'|'edge', t, d}]
  // 電荷を持つ原子のうち、ふつうの中性分子の書き方で出る物（ニトロ・アジド・ジアゾ・N-オキシド・イソニトリル）。これ以外が残れば双性イオンなど
  var NEUTRAL_CHARGE_SMARTS = ['[N+](=O)[O-]', '[N-]=[N+]=[N,C]', '[N+]=[N-]', '[#7+][O-]', '[C-]#[N+]'];
  function domainCheck(RDKit, smiles) {
    var out = [], m = null;
    try {
      m = RDKit.get_mol(smiles);
      if (!m || (m.is_valid && !m.is_valid())) return [{ lv: 'no', t: '構造を読めません', d: 'SMILES か名前を確かめてください。' }];
      var J = JSON.parse(m.get_json()), M0 = J.molecules[0], dA = J.defaults.atom, atoms = M0.atoms || [];
      var bad = {}, heavy = 0, chg = 0, rad = 0, iso = 0, charged = [];
      atoms.forEach(function (a, i) {
        var z = a.z === undefined ? dA.z : a.z, c = a.chg === undefined ? dA.chg : a.chg;
        if (z !== 1) heavy++;
        if (!OK_Z[z]) bad[SYM[z] || ('Z=' + z)] = 1;
        chg += c;
        if (c) charged.push(i);
        if (a.nRad) rad++;
        if (a.isotope) iso++;
      });
      var frags = (m.get_smiles().match(/\./g) || []).length + 1;
      // 同位体（重水素など）：H を除くと軽い水素と同じに読まれ、C–D・O–D の低い波数へのずれ（約 1/√2）が出ない
      if (iso || /\[\d+[A-Z]/.test(smiles)) out.push({ lv: 'no', t: '同位体（重水素など）を含む', d: '同位体の質量の違いは計算に入らない。CDCl₃ を入れても CHCl₃ として描く（C–D・O–D の帯は約 1/√2 倍の低い波数に出るはず）。' });
      if (Object.keys(bad).length) out.push({ lv: 'no', t: '学習していない元素がある（' + Object.keys(bad).join('・') + '）', d: '学習データは H・B・C・N・O・F・Si・P・S・Cl・Br・I の分子だけ。この元素の周りの帯は当てにならない。' });
      if (frags > 1) out.push({ lv: 'no', t: '分子が 2 つ以上に分かれている（塩・混合物）', d: '1 つの中性分子として予測する道具。塩は対イオンとの相互作用で帯が大きく変わる。' });
      else if (chg !== 0) out.push({ lv: 'no', t: '全体に電荷がある', d: '学習データは中性の分子だけ。イオンの帯は当てにならない。' });
      else if (charged.length) {
        var ok = {};
        NEUTRAL_CHARGE_SMARTS.forEach(function (s) {
          var q = RDKit.get_qmol(s); if (!q) return;
          var arr = JSON.parse(m.get_substruct_matches(q) || '[]'); q.delete();
          (Array.isArray(arr) ? arr : [arr]).forEach(function (x) { (x.atoms || []).forEach(function (i) { ok[i] = 1; }); });
        });
        if (charged.some(function (i) { return !ok[i]; })) out.push({ lv: 'no', t: '分子の中に電荷の組がある（双性イオンなど）', d: '学習データは電荷を分けない書き方の分子だけ。カルボキシラート（COO⁻）やアンモニウム（NH₃⁺）の帯は当てにならない。' });
      }
      if (rad) out.push({ lv: 'no', t: 'ラジカルがある', d: '学習データは閉殻の分子だけ。' });
      if (heavy > 50) out.push({ lv: 'edge', t: '大きい分子（重原子 ' + heavy + ' 個）', d: '学習データの分子は重原子 35 個程度まで。官能基の帯の位置は使えるが、指紋領域の並びは目安。' });
      else if (heavy < 2) out.push({ lv: 'edge', t: 'とても小さい分子', d: '気体の小分子は回転の細い線を伴い、ここで描く形と違う。' });
      return out;
    } catch (e) {
      return [{ lv: 'no', t: '構造を読めません', d: 'SMILES か名前を確かめてください。' }];
    } finally { if (m) m.delete(); }
  }
  // 状態で形が変わる構造（測り方によって出す）：固体のアミノ酸（双性イオン）、エノール（ケト形との平衡）
  function stateHints(RDKit, smiles) {
    var out = { aminoAcid: false, enol: false }, m = null;
    try {
      m = RDKit.get_mol(smiles);
      if (!m) return out;
      var has = function (s) { var q = RDKit.get_qmol(s); if (!q) return false; var r = JSON.parse(m.get_substruct_matches(q) || '[]'); q.delete(); return Array.isArray(r) ? r.length > 0 : !!(r && r.atoms); };
      out.aminoAcid = has('[NX3;H2,H1;!$(NC=O);!$(Na)][CX4][CX3](=O)[OX2H1]') || has('[NX3;H2,H1;!$(NC=O);!$(Na)][CX4][CX4][CX3](=O)[OX2H1]');
      out.enol = has('[OX2H1][CX3;!a]=[CX3;!a]');
    } catch (e) { /* 無くても描ける */ } finally { if (m) m.delete(); }
    return out;
  }

  // ---------- 測る前の赤札 ----------
  // ctx = { mode, crystal:'diamond'|'other', solvent: key|'' , peaks:[findPeaks の結果], groupsPresent:{群:1}, domain:[...] }
  function flags(ctx) {
    var out = (ctx.domain || []).slice(), g = ctx.groupsPresent || {};
    var inR = function (nu, rs) { return rs.some(function (r) { return nu >= r[0] && nu <= r[1]; }); };
    var triple = ['CN', 'CN_AR', 'CC', 'CC_TERM', 'CUM'].filter(function (k) { return g[k]; });
    if (ctx.mode === 'neat' && ctx.crystal === 'diamond') {   // ATR だけ（透過・溶液・気相に結晶は無い）
      var hit = ctx.peaks.filter(function (pk) { return inR(pk.nu, BANDS.diamond.ranges) && pk.rel >= 0.02; });
      if (hit.length || triple.length) {
        var weak = hit.length && hit.every(function (pk) { return pk.rel < 0.15; });
        out.push({ lv: weak || !hit.length ? 'no' : 'edge', t: 'ダイヤ ATR の吸収帯（1900〜2400 cm⁻¹）と重なる',
                   d: (hit.length ? hit.map(function (pk) { return Math.round(pk.nu) + ' cm⁻¹（' + strengthWord(pk.rel) + '）'; }).join('、') + ' がダイヤ自身の吸収の中にある。' : 'C≡N・C≡C・N=C=O などの帯がダイヤ自身の吸収の中に来る。') +
                      (weak || !hit.length ? '弱い帯は差し引きの残りに埋もれやすい。' : '') + 'ZnSe か Ge の結晶なら、この帯域に自身の吸収がない。',
                   fix: 'crystal', link: 'atr' });
      }
    }
    if (g.OH_ALC || g.OH_PHE || g.OH_ACID || g.NH_AMIDE || g.NH_AMINE || g.NH_PYR || g.NH_AZOLE) {
      out.push({ lv: 'edge', t: 'O–H・N–H の帯は状態で大きく動く',
                 d: ctx.mode === 'gas' ? '気相では水素結合がなく、鋭い帯になる。液体・固体ではこの位置から 100〜700 cm⁻¹ 低波数へずれ、広がる。' :
                    '水素結合の強さ（濃度・結晶形・水分）で、位置が ±100 cm⁻¹ ほど、幅も数倍変わる。ここでは実測で決めた平均的なずれと幅で描いている。' });
    }
    var co2 = ctx.peaks.filter(function (pk) { return (inR(pk.nu, [BANDS.co2.ranges[0]]) && pk.rel >= 0.05) || (inR(pk.nu, [[660, 675]]) && pk.rel >= 0.2); });
    if (co2.length) out.push({ lv: 'edge', t: '大気の CO₂（2350・667 cm⁻¹）と重なる', d: co2.map(function (pk) { return Math.round(pk.nu) + ' cm⁻¹'; }).join('、') + ' の帯が CO₂ の吸収と重なる。試料を測る直前にバックグラウンドを取り直すか、試料室を乾いた窒素で置き換える。' });
    if (ctx.solvent && SOLVENTS[ctx.solvent]) {
      var S = SOLVENTS[ctx.solvent], sh = ctx.peaks.filter(function (pk) { return inR(pk.nu, S.ranges) && pk.rel >= 0.15; });
      if (sh.length) out.push({ lv: 'edge', t: S.name + ' の吸収と重なる', d: sh.map(function (pk) { return Math.round(pk.nu) + ' cm⁻¹'; }).join('、') + ' は溶媒の強い吸収の中。溶媒を替えるか、薄いセル・ATR で確かめる。' });
    }
    var st = ctx.state || {};
    if (st.aminoAcid && ctx.mode !== 'gas' && ctx.mode !== 'solution') out.push({ lv: 'no', t: '固体のアミノ酸は双性イオン', d: '固体では COOH と NH₂ が COO⁻ と NH₃⁺ になり、1700 cm⁻¹ 付近の C=O は消えて 1600・1400 付近に COO⁻ の帯が出る。ここでは中性の形で描いているので、実測と大きく違う。' });
    if (st.enol) out.push({ lv: 'edge', t: 'エノール（C=C–OH）はケト形と行き来する', d: '液体・固体では多くがケト形（C=O）になり、描いた O–H・C=C の帯と違うことがある。' });
    if (ctx.salt) out.push({ lv: 'no', t: '塩の名前で選んだが、中性の分子で予測している', d: '「' + ctx.salt + '」の帯は、塩（イオン）では C=O・O–H・N–H の帯が大きく変わる。ここで描くのは対イオンを除いた中性の分子。' });
    if (ctx.mode === 'solution') out.push({ lv: 'info', t: '希薄溶液の補正は仮の値', d: '溶液の実測で決めていない。液体・固体（ATR）に当てはめた係数から、一定の規則で作った。' });
    if (ctx.mode === 'neat_trans') out.push({ lv: 'info', t: '透過（KBr・液膜）の強さは仮の値', d: 'ATR に当てはめた予測から、侵入深さの効き（波長に比例）を外して描いた。透過の実測では当てはめていない。' });
    if (g.CC && !g.CC_TERM) out.push({ lv: 'info', t: '内部の C≡C は見えないことがある', d: '両側が似た置換基だと双極子がほとんど変わらず、IR ではごく弱い（ラマンでは強い）。' });
    return out;
  }

  // ---------- 手元の実測の読み込み ----------
  var SQZ = { '@': 0 }, DIF = { '%': 0 }, DUP = { s: 9 };
  'ABCDEFGHI'.split('').forEach(function (c, i) { SQZ[c] = i + 1; SQZ[c.toLowerCase()] = -(i + 1); });
  'JKLMNOPQR'.split('').forEach(function (c, i) { DIF[c] = i + 1; DIF[c.toLowerCase()] = -(i + 1); });
  'STUVWXYZ'.split('').forEach(function (c, i) { DUP[c] = i + 1; });
  function isStart(c) { return c in SQZ || c in DIF || c in DUP || '+-0123456789.'.indexOf(c) >= 0; }
  function jTokens(line) {
    var toks = [], i = 0, n = line.length;
    while (i < n) {
      var c = line[i];
      if (!isStart(c)) { i++; continue; }
      var j = i + 1;
      while (j < n && (/[0-9.]/.test(line[j]) || ('+-0123456789.'.indexOf(c) >= 0 && /[Ee]/.test(line[j]) && j + 1 < n && /[+-]/.test(line[j + 1])))) j += /[Ee]/.test(line[j]) ? 2 : 1;
      toks.push(line.slice(i, j)); i = j;
    }
    return toks;
  }
  function jDecode(toks) {
    var vals = [], lastMode = 'abs', lastDelta = 0, x = parseFloat(toks[0]);
    for (var k = 1; k < toks.length; k++) {
      var t = toks[k], c = t[0], rest = t.slice(1), d;
      if ('+-0123456789.'.indexOf(c) >= 0) { vals.push(parseFloat(t)); lastMode = 'abs'; }
      else if (c in SQZ) { d = SQZ[c]; vals.push(parseFloat((d < 0 ? '-' : '') + Math.abs(d) + rest)); lastMode = 'abs'; }
      else if (c in DIF) { d = DIF[c]; lastDelta = parseFloat((d < 0 ? '-' : '') + Math.abs(d) + rest); vals.push((vals.length ? vals[vals.length - 1] : 0) + lastDelta); lastMode = 'dif'; }
      else if (c in DUP) { var cnt = parseInt(String(DUP[c]) + rest, 10); for (var r = 0; r < cnt - 1; r++) vals.push(lastMode === 'dif' ? vals[vals.length - 1] + lastDelta : vals[vals.length - 1]); }
    }
    return { x: x, vals: vals, dif: lastMode === 'dif' };
  }
  function parseJcamp(text) {
    var meta = {}, lines = [], mode = null;
    var rows = text.split(/\r?\n/);
    for (var r = 0; r < rows.length; r++) {
      var line = rows[r].split('$$')[0].replace(/\s+$/, '');
      if (line.indexOf('##') === 0) {
        var m = /^##\s*([^=]+)=\s*(.*)$/.exec(line);
        if (!m) continue;
        var key = m[1].replace(/[\s_\-/]/g, '').toUpperCase(), val = m[2].trim();
        if (key === 'XYDATA' || key === 'XYPOINTS' || key === 'PEAKTABLE' || key === 'DATATABLE') {
          if (lines.length && mode) break;
          var v = val.replace(/\s/g, '');
          mode = key === 'XYDATA' ? 'XYDATA' : (key === 'DATATABLE' ? (v.indexOf('++') >= 0 ? 'XYDATA' : 'XYPOINTS') : key);
          continue;
        }
        if (key === 'END' && lines.length) break;
        if (!(key in meta)) meta[key] = val;
      } else if (mode && line.trim()) lines.push(line);
    }
    var f = function (k, d) { return (k in meta && /^[-+]?[\d.]+(?:[eE][-+]?\d+)?$/.test(meta[k].trim())) ? parseFloat(meta[k]) : d; };
    var xf = f('XFACTOR', 1), yf = f('YFACTOR', 1), xs = [], ys = [];
    if (mode === 'XYDATA') {
      var n = f('NPOINTS'), fx = f('FIRSTX'), lx = f('LASTX'), dx = f('DELTAX');
      if (dx === undefined && n && fx !== undefined && lx !== undefined && n > 1) dx = (lx - fx) / (n - 1);
      var prevDif = false;
      lines.forEach(function (ln) {
        var tk = jTokens(ln);
        if (tk.length < 2) return;
        var d = jDecode(tk);
        if (prevDif && ys.length) { xs.pop(); ys.pop(); }
        d.vals.forEach(function (v, k) { xs.push(d.x * xf + k * (dx || 0)); ys.push(v * yf); });
        prevDif = d.dif;
      });
      // 行の先頭の X は丸めて書かれることが多い（3997.453 → 3997）。点の数が NPOINTS と合うか、行の X が波数でない時は FIRSTX + k·DELTAX に置き直す
      if (xs.length && fx !== undefined && dx && (ys.length === n || Math.abs(xs[0] - fx) > 2 * Math.abs(dx))) xs = ys.map(function (_, k) { return fx + k * dx; });
    } else if (mode === 'XYPOINTS' || mode === 'PEAKTABLE') {
      var nums = [];
      lines.forEach(function (ln) { (ln.match(/[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?/g) || []).forEach(function (s) { nums.push(parseFloat(s)); }); });
      for (var q = 0; q + 1 < nums.length; q += 2) { xs.push(nums[q] * xf); ys.push(nums[q + 1] * yf); }
    }
    return { x: xs, y: ys, xunits: meta.XUNITS || '', yunits: meta.YUNITS || '', title: meta.TITLE || '', format: 'JCAMP-DX', mode: mode || '' };
  }
  function parseTable(text) {
    var xs = [], ys = [], skipped = 0;
    text.split(/\r?\n/).forEach(function (ln) {
      var s = ln.trim();
      if (!s || s[0] === '#') return;
      var parts = s.split(/[,;\t ]+/).filter(Boolean);
      if (parts.length < 2) { skipped++; return; }
      var a = Number(parts[0]), b = Number(parts[1]);
      if (!isFinite(a) || !isFinite(b)) { skipped++; return; }
      xs.push(a); ys.push(b);
    });
    return { x: xs, y: ys, xunits: '', yunits: '', title: '', format: 'CSV/TSV', skipped: skipped };
  }
  function parseSpectrum(text) {
    if (/##\s*JCAMP/i.test(text) || /##\s*XYDATA/i.test(text)) return parseJcamp(text);
    return parseTable(text);
  }
  // 縦軸の種類を当てる：'A'（吸光度）か 'T'（透過率）。単位の表示が無ければ値の並びから
  function guessYKind(d) {
    var yu = (d.yunits || '').toUpperCase();
    if (yu.indexOf('TRANS') >= 0 || yu.indexOf('%T') >= 0) return 'T';
    if (yu.indexOf('ABS') >= 0 || yu.indexOf('KUBELKA') >= 0) return 'A';
    var y = d.y.slice().sort(function (a, b) { return a - b; }), n = y.length;
    if (!n) return 'A';
    var med = y[Math.floor(n / 2)], mx = y[n - 1];
    if (mx > 5 && med > 0.5 * mx) return 'T';           // % 透過率（大部分が上の方にある）
    if (mx <= 1.05 && med > 0.6) return 'T';             // 0〜1 の透過率
    return 'A';
  }
  // 格子（400〜4000、5 cm^-1）の吸光度（最大を 1）と、測った範囲の印に直す
  function toGrid(d, yKind, opt) {
    var x = d.x.slice(), y = d.y.slice(), i;
    var xu = (d.xunits || '').toUpperCase();
    if (xu.indexOf('MICRO') >= 0 || /^\s*(UM|µM)\s*$/.test(xu) || (x.length && Math.max.apply(null, x) < 30)) for (i = 0; i < x.length; i++) x[i] = 1e4 / x[i];
    var A = y.slice();
    if (yKind === 'T') {
      var mx = Math.max.apply(null, y), sc = mx > 1.5 ? 100 : 1;
      for (i = 0; i < y.length; i++) A[i] = -Math.log10(Math.max(y[i] / sc, 1e-3));
    }
    var pts = x.map(function (v, k) { return [v, A[k]]; }).filter(function (p) { return isFinite(p[0]) && isFinite(p[1]); }).sort(function (a, b) { return a[0] - b[0]; });
    var out = new Float32Array(GN), mask = new Uint8Array(GN);
    if (pts.length < 5) return { A: out, mask: mask, n: 0 };
    var k = 0;
    for (var j = 0; j < GN; j++) {
      var nu = grid(j);
      if (nu < pts[0][0] || nu > pts[pts.length - 1][0]) continue;
      while (k < pts.length - 2 && pts[k + 1][0] < nu) k++;
      var p0 = pts[k], p1 = pts[k + 1], t = p1[0] > p0[0] ? (nu - p0[0]) / (p1[0] - p0[0]) : 0;
      out[j] = p0[1] + t * (p1[1] - p0[1]); mask[j] = 1;
    }
    if (opt && opt.baseline) {   // ベースラインを引く（下側の包絡：±150 cm⁻¹ の最小を 75 cm⁻¹ でならす。傾いた ATR の下地や散乱の持ち上がり）
      var w = 30, lo2 = new Float32Array(GN), bl = new Float32Array(GN);
      for (j = 0; j < GN; j++) { if (!mask[j]) continue; var mm = Infinity; for (var t = Math.max(0, j - w); t <= Math.min(GN - 1, j + w); t++) if (mask[t] && out[t] < mm) mm = out[t]; lo2[j] = mm; }
      for (j = 0; j < GN; j++) { if (!mask[j]) continue; var acc = 0, c = 0; for (var t2 = Math.max(0, j - 15); t2 <= Math.min(GN - 1, j + 15); t2++) if (mask[t2]) { acc += lo2[t2]; c++; } bl[j] = acc / c; }
      for (j = 0; j < GN; j++) if (mask[j]) out[j] -= bl[j];
    }
    // 0〜1 にそろえる最小・最大は、450〜3950 で CO₂（2280〜2390）を除いた所だけで決める（CO₂ のとげや低い波数の端の雑音で全体がつぶれないように）
    var mn = Infinity, mxA = -Infinity;
    for (j = 0; j < GN; j++) {
      var nu2 = grid(j);
      if (!mask[j] || nu2 < 450 || nu2 > 3950 || (nu2 >= 2280 && nu2 <= 2390)) continue;
      if (out[j] < mn) mn = out[j]; if (out[j] > mxA) mxA = out[j];
    }
    if (!(mxA > mn)) { mn = 0; mxA = 1; }
    for (j = 0; j < GN; j++) out[j] = mask[j] ? Math.max(-0.2, Math.min(1.5, (out[j] - mn) / (mxA - mn))) : 0;
    return { A: out, mask: mask, n: pts.length, range: [pts[0][0], pts[pts.length - 1][0]] };
  }
  // 形の近さ：10 cm^-1 のガウスでならした cosine（係数の当てはめと同じ物差し。450 未満と CO₂ の 2300〜2390 を除く）
  function smooth(S) {
    var s = 2, half = 8, ker = [], tot = 0, t, j, o = new Float32Array(S.length);
    for (t = -half; t <= half; t++) { var v = Math.exp(-0.5 * (t / s) * (t / s)); ker.push(v); tot += v; }
    for (j = 0; j < S.length; j++) { var acc = 0; for (t = -half; t <= half; t++) { var q = j + t; if (q >= 0 && q < S.length) acc += S[q] * ker[t + half]; } o[j] = acc / tot; }
    return o;
  }
  function similarity(pred, meas, mask) {
    var a = smooth(pred), b = smooth(meas), ab = 0, aa = 0, bb = 0;
    for (var j = 0; j < GN; j++) {
      var nu = grid(j);
      if (!mask[j] || nu < 450 || (nu >= 2300 && nu <= 2390)) continue;
      ab += a[j] * b[j]; aa += a[j] * a[j]; bb += b[j] * b[j];
    }
    return aa > 0 && bb > 0 ? ab / Math.sqrt(aa * bb) : null;
  }
  // 2 つの分子の差（B − A）から、消える帯・増える帯を拾う。
  // 2026-11-29：前は A と B を別々に最大 1 にしてから引いたので、強い C=O が増えると、変わらない芳香環や C–H まで「減る帯」に出た。
  // いまは 1 分子あたりの強さ（予測の km/mol）のまま引き、2 つのうち大きい方の最大で割る（同じ物質量どうしの比べ）
  function diffPeaks(SA, SB) {
    var m = Math.max(maxOf(SA), maxOf(SB)) || 1, d = new Float32Array(GN), neg = new Float32Array(GN), j;
    for (j = 0; j < GN; j++) { d[j] = (SB[j] - SA[j]) / m; neg[j] = -d[j]; }
    var up = findPeaks(d, { minRel: 0.15, minProm: 0.08 }).filter(function (p) { return d[p.j] > 0.12; });
    var down = findPeaks(neg, { minRel: 0.15, minProm: 0.08 }).filter(function (p) { return neg[p.j] > 0.12; });
    return { d: d, up: up.slice(0, 8), down: down.slice(0, 8) };
  }

  var api = { G0: G0, GS: GS, GN: GN, BANDS: BANDS, SOLVENTS: SOLVENTS, LABEL: LABEL, grid: grid, idx: idx, maxOf: maxOf, normalize: normalize, toT: toT,
              atrToTrans: atrToTrans, findPeaks: findPeaks, strengthWord: strengthWord, contributions: contributions, assign: assign, peakLabel: peakLabel,
              domainCheck: domainCheck, stateHints: stateHints, labelHints: labelHints, flags: flags, ATR_TRANS_EXP: ATR_TRANS_EXP, XH_STRETCH_MIN: XH_STRETCH_MIN, parseSpectrum: parseSpectrum, parseJcamp: parseJcamp, parseTable: parseTable, guessYKind: guessYKind,
              toGrid: toGrid, similarity: similarity, smooth: smooth, diffPeaks: diffPeaks };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.IrPage = api;
})(typeof self !== 'undefined' ? self : this);
