// SPDX-License-Identifier: MIT
// TLC・分液・緩衝液：構造（SMILES）から、計算に使う成分の値を作る。道具（Node）とページ（ブラウザ）で同じファイルを使う。
//   describe(RDKit, smiles, deps) → {smiles, mw, logP, tpsa, hbd, hba, abr:{E,S,A,B,V}, pKaList, tags, perm, score, scoreDM}
//   deps = {F: ChromFeatures（features.js）, A: SolAbraham（abraham.js）, solute: abraham_solute_model.json, fit: TLW_FIT（tlc_fit.js）,
//           P: pKa の規則（lib/chem/pka_rules.js。あれば pKa はこちらから）, Par: ChromParent（lib/chem/parent.js。あれば電荷つき・塩の形を受け付ける）}
// pKa は官能基ごとの代表値（features.js の規則）。実測ではないので、ページでは利用者が上書きできる。
(function (root) {
  'use strict';

  var AMINE = { amine_primary: 1, amine_secondary: 1, amine_tertiary: 1, amine_protonated: 1, amidine: 1, guanidine: 1 };
  var WEAKB = { aniline: 1, aminopyridine_n: 1, diazine_n: 1, pyridine_n: 1, imidazole_n: 1, azole_n_other: 1 };
  var COOH = { cooh_alpha_amino: 1, cooh_conjugated: 1, cooh_any: 1 };
  var STRONG = { sulfonic_acid: 1, phosphoric_acid: 1, phosphoric_acid_2: 1 };
  var PHENOL = { phenol: 1, nitrophenol: 1 };

  function linear(m, x) {
    var y = m.b;
    for (var j = 0; j < m.w.length; j++) { var sd = m.sd[j]; if (sd > 0) y += m.w[j] * (x[j] - m.mean[j]) / sd; }
    return y;
  }

  // 規則ごとの部位の数 → pKa の一覧と札
  function sites(F, ion) {
    var list = [], tags = {}, perm = false, mod = 0;
    F.ION.forEach(function (g, i) {
      var n = ion[i] || 0;
      if (!n) return;
      var name = g[0], kind = g[2], pk = g[3];
      if (kind === 'perm+') { perm = true; tags.permanent_cation = 1; return; }
      if (kind === 'mod') { mod += n; return; }
      for (var k = 0; k < Math.min(n, 3); k++) list.push({ value: pk, type: kind, group: name });
      if (AMINE[name]) tags.amine = 1;
      if (WEAKB[name]) tags.weak_base = 1;
      if (COOH[name]) tags.carboxylic_acid = 1;
      if (STRONG[name]) tags.strong_acid = 1;
      if (PHENOL[name]) tags.phenol = 1;
    });
    // features.js の第 5 版（2026-11-29、逆相 HPLC のページのモデルと同じ規則）は、規則ごとの数 30 個のうしろに
    // 「置換基で補正した基の表」（pKa 8 個＋種類 8 個。酸 −1・塩基 +1・空き 0）を付けて返す。あれば、pKa はその表から取る。
    //   補正：芳香環の置換基（Hammett の σ × ρ）、オルト位・カルボン酸の α 位の差、近くの O・N・F によるアミンの低下、規則に無い酸の基
    var n0 = F.ION.length, G = (ion.length - n0) >> 1;
    if (G > 0) {
      list = [];
      for (var k = 0; k < G; k++) { var ty = ion[n0 + G + k]; if (ty) list.push({ value: +(+ion[n0 + k]).toFixed(2), type: ty < 0 ? 'acid' : 'base' }); }
    } else {
      // 古い形（表なし）：近くの O・N・F で脂肪族アミンの pKa が下がる分（規則 amine_beta_hetero）だけ直す
      for (var i = 0; i < list.length && mod > 0; i++) {
        if (list[i].type === 'base' && /^amine_(primary|secondary|tertiary)$/.test(list[i].group)) { list[i].value = +(list[i].value - 1.5).toFixed(2); mod--; }
      }
    }
    // 効きの強い順（酸は pKa の小さい順、塩基は大きい順）に 4 つまで
    list.sort(function (a, b) { return (a.type === 'acid' ? a.value : 14 - a.value) - (b.type === 'acid' ? b.value : 14 - b.value); });
    list = list.slice(0, 4);
    if (!list.length && !perm) tags.neutral = 1;
    return { list: list, tags: Object.keys(tags), perm: perm };
  }

  // このページだけの追加の基（features.js の規則に無い酸。features.js は逆相 HPLC のモデルの写しなので、そちらは書き換えない）。
  //   後処理でよく出る N–OH の酸：縮合の添加剤（HOBt・HOAt）、N-ヒドロキシイミド（NHS）、ヒドロキサム酸。
  //   pKa は代表値（HOBt 約 4.6、NHS 約 6.0、ヒドロキサム酸 約 9。出典との照合はまだ）
  var EXTRA = [
    ['[OX2H1][nX3]', 4.6],
    ['[OX2H1][NX3]([CX3]=O)[CX3]=O', 6.0],
    ['[OX2H1][NX3;!$(N([CX3]=O)[CX3]=O)][CX3]=O', 9.0]
  ];
  var _xq = null;
  function extraSites(RDKit, mol) {
    if (!_xq || _xq.R !== RDKit) _xq = { R: RDKit, q: EXTRA.map(function (x) { var q = RDKit.get_qmol(x[0]); if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + x[0]); return q; }) };
    var out = [];
    EXTRA.forEach(function (x, i) {
      var s = mol.get_substruct_matches(_xq.q[i]);
      if (!s || s === '{}' || s === '[]') return;
      var a = JSON.parse(s), seen = {};
      (Array.isArray(a) ? a : [a]).forEach(function (m) { if (m && m.atoms) seen[m.atoms[0]] = 1; });
      Object.keys(seen).slice(0, 2).forEach(function (a) { out.push({ value: x[1], type: 'acid', atom: +a, rule: 'n_hydroxy' }); });
      if (i === 0 && Object.keys(seen).length) out.azole = true;
    });
    return out;
  }

  // ---- 部位の位置（原子）と、部位どうしの効き合い ----
  // features.js の表は「規則ごとの数」から作るので、どの原子の基かが分からない。ここで規則をもう一度当てて原子を決め、
  //   (1) 同じ原子が 2 つの規則に当たった時は 1 つにする（例：2,4-ジアミノピリミジンの環の N は aminopyridine_n と diazine_n の両方に当たる）
  //   (2) 同じ符号の部位が近い時に、2 つ目が電離しにくい分（pKa の単位）を、結合の数から決める
  // 効き合いの値は、よく知られた二塩基・二酸の pKa の差に合わせた目安（ピペラジン 9.7／5.4、エチレンジアミン 9.9／6.9、ピラジン・ピリミジンの 2 段目、
  //   マロン酸 2.9／5.7、コハク酸 4.2／5.6、フタル酸 2.9／5.4。出典との照合はまだ）
  var SUB = { cooh_any: ['cooh_alpha_amino', 'cooh_conjugated'], phenol: ['nitrophenol'], aryl_sulfonamide_nh: ['acyl_sulfonamide'], pyridine_n: ['aminopyridine_n', 'diazine_n'], azole_n_other: ['imidazole_n'], amidine: ['guanidine'] };
  var AROM_N = { aminopyridine_n: 1, diazine_n: 1, pyridine_n: 1, imidazole_n: 1, azole_n_other: 1 };
  var _iq = null;
  function firstAtoms(mol, q) {
    var s = mol.get_substruct_matches(q);
    if (!s || s === '{}' || s === '[]') return [];
    var a = JSON.parse(s), seen = {};
    (Array.isArray(a) ? a : [a]).forEach(function (m) { if (m && m.atoms) seen[m.atoms[0]] = 1; });
    return Object.keys(seen).map(Number).sort(function (x, y) { return x - y; });
  }
  function bondGraph(mol) {
    var L = String(mol.get_molblock()).split(/\r?\n/);
    if (!L[3] || /V3000/.test(L[3])) return null;
    var na = parseInt(L[3].slice(0, 3), 10), nb = parseInt(L[3].slice(3, 6), 10), adj = [], i;
    if (!(na > 0)) return null;
    for (i = 0; i < na; i++) adj.push([]);
    for (i = 0; i < nb; i++) { var ln = L[4 + na + i] || '', a1 = parseInt(ln.slice(0, 3), 10) - 1, a2 = parseInt(ln.slice(3, 6), 10) - 1; if (adj[a1] && adj[a2]) { adj[a1].push(a2); adj[a2].push(a1); } }
    return adj;
  }
  function bondDist(adj, a, b) {
    if (a === b) return 0;
    var d = {}, q = [a], h = 0; d[a] = 0;
    while (h < q.length) { var x = q[h++]; for (var k = 0; k < adj[x].length; k++) { var y = adj[x][k]; if (d[y] == null) { d[y] = d[x] + 1; if (y === b) return d[y]; q.push(y); } } }
    return null;
  }
  // 効き合いの値（2026-11-30、実務者の 5 回目で直した）：見かけの pKa の差 ΔpK から、同じ部位が 2 つあることによる差（2 log 2 ≈ 0.6）を引いた分。
  //   前の値は、この 0.6 を引かずに決めていて、コハク酸が 4.30／6.90（教科書 4.21／5.64）、エチレンジアミンが 10.1／5.5（9.93／6.85）と出ていた。
  //   合わせた値（教科書の値として覚えている物。出典との照合はまだ）：
  //     酸  シュウ酸 1.25／4.27（結合 1）、マロン酸 2.85／5.70（2）、コハク酸 4.21／5.64（3）、グルタル酸 4.34／5.42（4）、アジピン酸 4.41／5.41（5）、
  //         フタル酸 2.95／5.41・cis-シクロヘキサン-1,2-ジカルボン酸 4.34／6.76（3。間の結合が環の中＝向きが固定）
  //     塩基 エチレンジアミン 9.93／6.85（3、道 1 本）、ピペラジン 9.73／5.35（3、道 2 本）、DABCO 8.8／3.0（3、道 3 本）、
  //         1,3-ジアミノプロパン 10.55／8.88（4）、1,4-ジアミノブタン 10.8／9.35（5）
  //   d＝部位の原子の間の結合の数、paths＝その長さの道の数、ring＝道の途中の結合が環の中か
  function couplingOf(sa, sb, d, paths, ring) {
    if (sa.type !== sb.type || d == null) return 0;
    if (sa.type === 'base') {
      if (AROM_N[sa.rule] && AROM_N[sb.rule] && d <= 3) return 6.5;        // 同じ環の中の N どうし
      if (d <= 1) return 6;
      if (d === 2) return 5;
      if (d === 3) return paths >= 3 ? 5.2 : paths === 2 ? 3.8 : 2.5;
      return d === 4 ? (paths >= 2 ? 2 : 1.1) : d === 5 ? 0.85 : d === 6 ? 0.4 : d === 7 ? 0.3 : d <= 9 ? 0.2 : 0;
    }
    return d <= 1 ? 2.4 : d === 2 ? 2.25 : d === 3 ? (ring ? 1.9 : 0.85) : d === 4 ? 0.5 : d === 5 ? 0.45 : d === 6 ? 0.3 : d <= 8 ? 0.2 : 0;
  }
  // 2 つの原子の間の最短の道：長さ d、その長さの道の数、道の途中（両端の原子を除く）の結合が環の中にあるか
  function pathInfo(adj, a, b) {
    if (a === b) return { d: 0, paths: 1, ring: false };
    var dist = {}, cnt = {}, q = [a], h = 0; dist[a] = 0; cnt[a] = 1;
    while (h < q.length) { var x = q[h++]; for (var k = 0; k < adj[x].length; k++) { var y = adj[x][k]; if (dist[y] == null) { dist[y] = dist[x] + 1; cnt[y] = 0; q.push(y); } if (dist[y] === dist[x] + 1) cnt[y] += cnt[x]; } }
    if (dist[b] == null) return { d: null, paths: 0, ring: false };
    // 道を 1 本たどって、途中の結合が環の中か（その結合を外しても、両端がつながっているか）
    var path = [b], cur = b;
    while (cur !== a) { var nx = adj[cur].filter(function (y) { return dist[y] === dist[cur] - 1; })[0]; path.push(nx); cur = nx; }
    var ring = false;
    for (var i = 1; i + 2 < path.length; i++) if (ringBond(adj, path[i], path[i + 1])) ring = true;
    return { d: dist[b], paths: cnt[b], ring: ring };
  }
  function ringBond(adj, u, v) {
    var seen = {}, q = [u], h = 0; seen[u] = 1;
    while (h < q.length) { var x = q[h++]; for (var k = 0; k < adj[x].length; k++) { var y = adj[x][k]; if (x === u && y === v) continue; if (y === v) return true; if (!seen[y]) { seen[y] = 1; q.push(y); } } }
    return false;
  }
  // 戻り値: {list: [{value, type, id}]（効きの強い順に 4 つまで）, cpl: {'i_j': 値} か null}。原子が決められない時は null（前の出し方に戻る）
  function siteTopology(RDKit, F, mol, ion, extra) {
    var n0 = F.ION.length, G = (ion.length - n0) >> 1;
    if (!(G > 0)) return null;
    if (!_iq || _iq.R !== RDKit) _iq = { R: RDKit, q: F.ION.map(function (g) { var q = RDKit.get_qmol(g[1]); if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + g[0]); return q; }) };
    var at = {}, ok = true;
    F.ION.forEach(function (g, i) { at[g[0]] = firstAtoms(mol, _iq.q[i]); });
    Object.keys(SUB).forEach(function (k) { var rm = {}; SUB[k].forEach(function (s) { at[s].forEach(function (a) { rm[a] = 1; }); }); at[k] = at[k].filter(function (a) { return !rm[a]; }); });
    F.ION.forEach(function (g, i) { if ((g[2] === 'acid' || g[2] === 'base') && at[g[0]].length !== (ion[i] | 0)) ok = false; });
    if (!ok) return null;
    var sites = [], k = 0;
    F.ION.forEach(function (g, i) {              // features.js の ionTable と同じ並び（規則の順、規則ごとに 3 つまで、合計 G 個まで）
      if (g[2] !== 'acid' && g[2] !== 'base') return;
      for (var rep = 1; rep <= 3; rep++) if ((ion[i] | 0) >= rep && k < G) { sites.push({ value: +(+ion[n0 + k]).toFixed(2), type: g[2], rule: g[0], atom: at[g[0]][rep - 1] }); k++; }
    });
    for (; k < G; k++) if (ion[n0 + G + k]) sites.push({ value: +(+ion[n0 + k]).toFixed(2), type: ion[n0 + G + k] < 0 ? 'acid' : 'base', rule: 'extra', atom: null });
    (extra || []).forEach(function (x) { sites.push({ value: x.value, type: x.type, rule: x.rule, atom: x.atom }); });
    if (extra && extra.azole) sites = sites.filter(function (x) { return !(x.type === 'base' && x.value <= 2.5 && AROM_N[x.rule]); });
    return finishSites(mol, sites);
  }
  // 同じ原子の重なりを除き、効きの強い順に 4 つまでにして、近い部位の効き合い（cpl）を付ける
  function finishSites(mol, sites) {
    // 同じ原子・同じ種類の部位は、効きの強い方だけ残す
    var best = {}, keep = [];
    sites.forEach(function (s) {
      if (s.atom == null) { keep.push(s); return; }
      var key = s.type + s.atom, b = best[key];
      if (!b) { best[key] = s; keep.push(s); }
      else if (s.type === 'base' ? s.value > b.value : s.value < b.value) { keep[keep.indexOf(b)] = s; best[key] = s; }
    });
    keep.sort(function (a, b) { return (a.type === 'acid' ? a.value : 14 - a.value) - (b.type === 'acid' ? b.value : 14 - b.value); });
    keep = keep.slice(0, 4);
    var adj = bondGraph(mol), cpl = {}, any = false;
    keep.forEach(function (s, i) { s.id = i; });
    if (adj) for (var i = 0; i < keep.length; i++) for (var j = i + 1; j < keep.length; j++) {
      if (keep[i].atom == null || keep[j].atom == null) continue;
      var pi = pathInfo(adj, keep[i].atom, keep[j].atom), c = couplingOf(keep[i], keep[j], pi.d, pi.paths, pi.ring);
      if (c > 0) { cpl[i + '_' + j] = c; any = true; }
    }
    return { list: keep.map(function (s) { return { value: s.value, type: s.type, id: s.id }; }), cpl: any ? cpl : null };
  }
  // pKa の規則（lib/chem/pka_rules.js＝逆相 HPLC の「pH と荷電・log D」の画面と同じ規則 6.1）から、原子つきの基の一覧を作る（2026-11-30、第 13 版）。
  //   features.js（保持と TLC のモデルの入力に使う写し）の規則より、β 位に O・N・F を持つアミン、2-アミノピリミジン類、アスピリン型、サリチル酸の 2 段目、
  //   ジニトロフェノール、α-ハロ酢酸などが実測に近い（chromatography/logd_review_20261129/判定と対応_20261129.md）。
  //   β 位どうしのアミンの組は、ここでは両方に同じ差だけを付け（pair: 'sym'）、2 つ目が電離しにくい分は効き合い（couplingOf）に任せる
  function sitesFromRules(RDKit, P, mol, extra) {
    var r = P.ionSites(RDKit, mol, { pair: 'sym' }), tags = {};
    var sites = r.sites.map(function (x) { return { value: x.pKa, type: x.kind, rule: x.rule, atom: x.atom }; });
    sites.forEach(function (x) {
      if (AMINE[x.rule]) tags.amine = 1;
      if (WEAKB[x.rule]) tags.weak_base = 1;
      if (COOH[x.rule]) tags.carboxylic_acid = 1;
      if (STRONG[x.rule]) tags.strong_acid = 1;
      if (PHENOL[x.rule]) tags.phenol = 1;
    });
    (extra || []).forEach(function (x) { sites.push({ value: x.value, type: x.type, rule: x.rule, atom: x.atom }); });
    if (extra && extra.azole) sites = sites.filter(function (x) { return !(x.type === 'base' && x.value <= 2.5 && AROM_N[x.rule]); });
    if (extra && extra.length) tags.n_hydroxy_acid = 1;
    if (r.perm) tags.permanent_cation = 1;
    if (!sites.length && !r.perm) tags.neutral = 1;
    var t = finishSites(mol, sites);
    return { list: t.list, cpl: t.cpl, tags: Object.keys(tags), perm: r.perm > 0 };
  }

  // ---- 塩の形（「.」でつないだ SMILES）：相手として知っている物を外して、主の分子だけを計算に使う（2026-11-30）----
  // 相手の量は、水層の pH の計算に入れる（第 14 版）。3 つ目が、相手 1 つが水層の電荷の釣り合いに入る形：
  //   数＝強い酸の陰イオン・金属の陽イオンの電荷（塩酸 −1、ナトリウム +1、カルシウム +2）、{wa: [pKa…]}＝弱い酸（段ごとの pKa）、{nT: 1}＝アンモニア、null＝水（pH に効かない）
  //   弱い酸の pKa は、水の中の代表値（教科書の値。出典との照合はまだ）。硫酸は 1 段目を強い酸（−3 と置く）、2 段目を 1.99。
  //   向きを書いていないブテン二酸（フマル酸かマレイン酸か分からない）は、フマル酸の値を使う
  var COUNTER = [['Cl', '塩酸', -1], ['[Cl-]', '塩酸', -1], ['Br', '臭化水素酸', -1], ['[Br-]', '臭化水素酸', -1], ['I', 'ヨウ化水素酸', -1], ['[I-]', 'ヨウ化水素酸', -1],
    ['[Na+]', 'ナトリウム', 1], ['[K+]', 'カリウム', 1], ['[Li+]', 'リチウム', 1], ['[Cs+]', 'セシウム', 1], ['[Ca+2]', 'カルシウム', 2], ['[Mg+2]', 'マグネシウム', 2],
    ['O', '水（水和物）', null], ['N', 'アンモニア', { nT: 1 }], ['OC(=O)C(F)(F)F', 'トリフルオロ酢酸', { wa: [0.5] }], ['CS(O)(=O)=O', 'メタンスルホン酸', -1],
    ['Cc1ccc(cc1)S(O)(=O)=O', 'p-トルエンスルホン酸', -1], ['OS(=O)(=O)c1ccccc1', 'ベンゼンスルホン酸', -1], ['OS(O)(=O)=O', '硫酸', { wa: [-3, 1.99] }], ['O[N+]([O-])=O', '硝酸', -1],
    ['OP(O)(O)=O', 'リン酸', { wa: [2.15, 7.20, 12.35] }], ['CC(O)=O', '酢酸', { wa: [4.76] }], ['OC=O', 'ギ酸', { wa: [3.75] }],
    ['OC(=O)C(O)=O', 'シュウ酸', { wa: [1.25, 4.27] }], ['OC(=O)C=CC(O)=O', 'フマル酸・マレイン酸', { wa: [3.03, 4.44] }], ['OC(=O)/C=C/C(O)=O', 'フマル酸', { wa: [3.03, 4.44] }], ['OC(=O)/C=C\\C(O)=O', 'マレイン酸', { wa: [1.92, 6.23] }],
    ['[O-]C(=O)/C=C/C(O)=O', 'フマル酸', { wa: [3.03, 4.44] }], ['[O-]C(=O)/C=C/C([O-])=O', 'フマル酸', { wa: [3.03, 4.44] }], ['[O-]C(=O)/C=C\\C(O)=O', 'マレイン酸', { wa: [1.92, 6.23] }], ['[O-]C(=O)/C=C\\C([O-])=O', 'マレイン酸', { wa: [1.92, 6.23] }],
    ['OC(=O)CCC(O)=O', 'コハク酸', { wa: [4.21, 5.64] }], ['OC(=O)CC(O)(CC(O)=O)C(O)=O', 'クエン酸', { wa: [3.13, 4.76, 6.40] }], ['OC(C(O)C(O)=O)C(O)=O', '酒石酸', { wa: [2.98, 4.34] }]];
  var _cq = null;
  // 1 つの部分を読んで、電荷のない形の SMILES（can）、書いたままの形の SMILES（raw）、原子の数を返す。
  //   電荷を消す時に二重結合の向き（E/Z）が落ちるので、向きで見分ける相手（フマル酸・マレイン酸のイオン）は、raw で照らす
  function neutralCan(RDKit, Par, text) {
    var m = null, n = null;
    try { m = RDKit.get_mol(text); if (!m || (m.is_valid && !m.is_valid())) return null; n = Par.neutralized(RDKit, m); var u = n || m; return { can: u.get_smiles(), raw: m.get_smiles(), atoms: u.get_num_atoms() }; }
    catch (e) { return null; } finally { if (n) try { n.delete(); } catch (e) {} if (m) try { m.delete(); } catch (e) {} }
  }
  // 戻り値：{main（主の分子の、電荷のない形の SMILES）, names（相手の名前）, list: [{name, eff, n（主の分子 1 つあたりの数）}], M（主の分子の数）}
  function splitSalt(RDKit, Par, smiles) {
    if (!_cq || _cq.R !== RDKit) { _cq = { R: RDKit, map: {} }; var dm = {}; COUNTER.forEach(function (c) { var x = neutralCan(RDKit, Par, c[0]); if (!x) return;
      // dm＝相手が 1 つ増えた時の式量の増え。同じ名前の最初の行（電荷のない書き方。金属は H と入れ替わる分を引く）から出す
      if (dm[c[1]] === undefined) { var t = inputTotals(RDKit, c[0]); dm[c[1]] = t ? +(t.amw - (typeof c[2] === 'number' && c[2] > 0 ? 1.008 * c[2] : 0)).toFixed(3) : 0; }
      var v = { name: c[1], eff: c[2], dm: dm[c[1]] }; _cq.map[x.raw] = v; if (!_cq.map[x.can]) _cq.map[x.can] = v; }); }      // can は、表で先に出た物を残す（向きの落ちた形が、向きを書かない行を上書きしないように）
    var parts = smiles.split('.').map(function (p) { return neutralCan(RDKit, Par, p); });
    if (parts.some(function (p) { return !p; })) return null;
    var mains = {}, ctrs = {};
    parts.forEach(function (p) {
      var c = _cq.map[p.raw] || _cq.map[p.can];
      if (c) { if (!ctrs[c.name]) ctrs[c.name] = { name: c.name, eff: c.eff, dm: c.dm, n: 0, can: p.can, atoms: p.atoms }; ctrs[c.name].n++; }
      else { if (!mains[p.can]) mains[p.can] = 0; mains[p.can]++; }
    });
    var keys = Object.keys(mains), main, M;
    if (keys.length > 1) return null;
    if (keys.length === 1) { main = keys[0]; M = mains[main]; }
    else {
      // 全部が「相手」の表にある時（酢酸ナトリウムなど）：炭素を含むいちばん大きい部分を主にする
      var org = Object.keys(ctrs).map(function (k) { return ctrs[k]; }).filter(function (c) { return /[Cc]/.test(c.can.replace(/Cl|Cs|Ca/g, '')); }).sort(function (a, b) { return b.atoms - a.atoms; })[0];
      if (!org) return null;
      main = org.can; M = org.n; delete ctrs[org.name];
    }
    var list = Object.keys(ctrs).map(function (k) { return { name: ctrs[k].name, eff: ctrs[k].eff, dm: ctrs[k].dm, n: ctrs[k].n / M }; });
    return { main: main, names: list.map(function (x) { return x.name; }), list: list, M: M };
  }
  // 入れた SMILES の全体の、式量と、書かれた電荷の合計
  function inputTotals(RDKit, text) {
    var m = null;
    try {
      m = RDKit.get_mol(text); if (!m || (m.is_valid && !m.is_valid())) return null;
      var j = JSON.parse(m.get_json()), q = 0, d0 = (j.defaults && j.defaults.atom && j.defaults.atom.chg) || 0;
      j.molecules[0].atoms.forEach(function (a) { q += a.chg === undefined ? d0 : a.chg; });
      return { amw: JSON.parse(m.get_descriptors()).amw, charge: q };
    } catch (e) { return null; } finally { if (m) try { m.delete(); } catch (e) {} }
  }
  // 相手の量を、分子 1 つあたりの形（lle_model.js の comp.ctr）にする。
  //   z は、強い酸の陰イオン・金属の陽イオンの電荷の合計。常に電荷をもつ分子（第四級）は、計算の側が「対の陰イオンが一緒にいる」と置いているので、
  //   書かれた陰イオンのうち、その対になる 1 つ分は z から外す（塩化テトラメチルアンモニウムの Cl⁻ は、z に入れない）
  function counterOf(sp, perm, tot, mw) {
    var p = perm ? 1 : 0, z = 0, nT = 0, wa = [], parts = [], dmSum = 0;
    sp.list.forEach(function (x) {
      if (typeof x.eff === 'number') z += x.eff * x.n; else if (x.eff && x.eff.wa) wa.push({ n: x.n, pK: x.eff.wa }); else if (x.eff && x.eff.nT) nT += x.eff.nT * x.n;
      parts.push({ name: x.name, n: +x.n.toFixed(3), eff: x.eff === undefined ? null : x.eff, dm: x.dm || 0 }); dmSum += (x.dm || 0) * x.n;
    });
    var qw = tot ? tot.charge / sp.M : 0;
    var z0 = p - (p > 0 && qw > 0 ? Math.min(p, qw) : 0), mwIn = tot ? +(tot.amw / sp.M).toFixed(2) : mw;
    z += z0;
    // z0・mw0 は、相手の数を手で直した時に出し直すための元（lle_model.js の ctrApply）
    return { z: +z.toFixed(4), nT: +nT.toFixed(4), wa: wa, mwIn: mwIn, parts: parts, z0: z0, mw0: +(mwIn - dmSum).toFixed(3) };
  }

  var CH_ACID = ['[CX4;!H0]([F,Cl,Br,I])[F,Cl,Br,I]', '[CX2H1]#[CX2]'], _aq = null;
  function describe(RDKit, smiles, deps) {
    var F = deps.F, A = deps.A, P = deps.P && deps.P.ionSites ? deps.P : null, Par = deps.Par || null, input = smiles, salt = null, changed = false, sp = null;
    if (/\./.test(smiles)) {
      // 塩の形：相手（塩酸・TFA・ナトリウムなど）を外した 1 つの分子にできる時だけ受け付ける
      sp = Par ? splitSalt(RDKit, Par, smiles) : null;
      if (!sp) return { error: 'mixture' };
      smiles = sp.main; salt = sp.names;
    }
    var m = null;
    try { m = RDKit.get_mol(smiles); } catch (e) { m = null; }
    if (!m || (m.is_valid && !m.is_valid())) { if (m) m.delete(); return { error: 'parse' }; }
    // 電荷を付けて描いた酸・塩基（アニリニウム、安息香酸イオンなど）は、電荷のない形に直してから計算する（lib/chem/parent.js。同じ物質は、どちらで入れても同じ結果）
    if (Par) { var nm = null; try { nm = Par.neutralized(RDKit, m); } catch (e) { nm = null; } if (nm) { m.delete(); m = nm; changed = true; } }
    var c, can, d;
    var extra = [], topo = null, ruled = null, chAcid = false;
    try {
      c = F.compute(RDKit, m); can = m.get_smiles(); d = JSON.parse(m.get_descriptors()); extra = extraSites(RDKit, m);
      if (!_aq || _aq.R !== RDKit) _aq = { R: RDKit, q: CH_ACID.map(function (x) { var q = RDKit.get_qmol(x); if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + x); return q; }) };
      chAcid = _aq.q.some(function (q) { return firstAtoms(m, q).length > 0; });
      if (P) ruled = sitesFromRules(RDKit, P, m, extra); else topo = siteTopology(RDKit, F, m, c.ion, extra);
    } finally { m.delete(); }
    if (changed || salt) smiles = can;
    if (d.NumHeavyAtoms > 80) return { error: 'large' };
    var x97 = c.desc.concat(c.groups), x127 = x97.concat(c.ion.slice(0, F.ION.length));      // TLC の一次式に入るのは、規則ごとの数 30 個だけ
    var abr = A.predictSolute(deps.solute, x97);
    // 水素結合の供与体になる H（N–H・O–H・S–H）が無い分子は、Abraham の A（水素結合の酸性）を 0 にする（2026-11-30、第 13 版）。
    //   A は定義から 0 のはずだが、一次式の推算は 0.03〜0.08 と出て、A の係数が大きい溶媒（ジクロロメタン・クロロホルム・ヘキサン・トルエン。オクタノールとの差が約 −3）で
    //   log P が 0.1〜0.25 低く出ていた。炭素の H が酸性の物（クロロホルム型・末端アルキン。A が 0.1 前後ある）は、推算の値を残す
    if (d.NumHBD === 0 && !chAcid) abr.A = 0;
    var V = A.mcgowanV(RDKit, smiles);
    var s = ruled ? { list: ruled.list, tags: ruled.tags, perm: ruled.perm } : sites(F, c.ion);
    if (!ruled && extra.length) {       // このページだけの追加の基を足して、効きの強い順に並べ直す
      // N–OH の付いたアゾール（HOBt・HOAt の類）は、環の N を塩基に数えない（共役酸の pKa は 1 より低く、塩酸で洗っても水層へ行かない）
      if (extra.azole) s.list = s.list.filter(function (x) { return !(x.type === 'base' && x.value <= 2.5); });
      s.list = s.list.concat(extra).sort(function (a, b) { return (a.type === 'acid' ? a.value : 14 - a.value) - (b.type === 'acid' ? b.value : 14 - b.value); }).slice(0, 4);
      s.tags = s.tags.filter(function (t) { return t !== 'neutral'; }); if (s.tags.indexOf('n_hydroxy_acid') < 0) s.tags.push('n_hydroxy_acid');
    }
    // 部位の位置が決められた時は、そちらの一覧（同じ原子の重なりを除き、近い部位の効き合い cpl を付けた物）を使う
    var cpl = null;
    if (ruled) cpl = ruled.cpl; else if (topo) { s.list = topo.list; cpl = topo.cpl; }
    var out = {
      smiles: smiles, can: can, mw: +d.amw.toFixed(2), logP: +d.CrippenClogP.toFixed(2), tpsa: +d.tpsa.toFixed(1),
      hbd: d.NumHBD, hba: d.NumHBA, pKaList: s.list, cpl: cpl, tags: s.tags, perm: s.perm,
      abr: V == null ? null : { E: +abr.E.toFixed(3), S: +abr.S.toFixed(3), A: +abr.A.toFixed(3), B: +abr.B.toFixed(3), V: +V.toFixed(4) }
    };
    if (changed) { out.changed = true; out.input = input; }
    if (salt) { out.salt = salt; out.input = input; out.ctr = counterOf(sp, out.perm, inputTotals(RDKit, input), out.mw); }
    if (deps.fit) {
      out.score = +linear(deps.fit.feat, x127).toFixed(3);
      if (deps.fit.feat_dcm_meoh) out.scoreDM = +linear(deps.fit.feat_dcm_meoh, x127).toFixed(3);
    }
    return out;
  }

  var api = { describe: describe, sites: sites, linear: linear };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.TLWChem = api;
})(typeof self !== 'undefined' ? self : this);
