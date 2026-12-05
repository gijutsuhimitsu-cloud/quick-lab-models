// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリ直下の LICENSE。
// 化合物の特徴量。学習（Node）とページ（ブラウザ）で同じファイルを使う。
// 入力は RDKit.js（@rdkit/rdkit 2025.3.4-1.0.0、BSD-3-Clause）の分子オブジェクト。
// 並びを変えたら、モデルを学習し直すこと（FEATURE_VERSION を上げる）。
(function (root) {
  'use strict';
  var FEATURE_VERSION = 2;

  // RDKit.js の get_descriptors() から使う 41 個（43 個のうち exactmw と NumUnspecifiedAtomStereoCenters を外した物。NumAtoms は最後に入っている）
  var DESC = ['amw', 'lipinskiHBA', 'lipinskiHBD', 'NumRotatableBonds', 'NumHBD', 'NumHBA', 'NumHeavyAtoms',
    'NumHeteroatoms', 'NumAmideBonds', 'FractionCSP3', 'NumRings', 'NumAromaticRings', 'NumAliphaticRings',
    'NumSaturatedRings', 'NumHeterocycles', 'NumAromaticHeterocycles', 'NumSaturatedHeterocycles',
    'NumAliphaticHeterocycles', 'NumSpiroAtoms', 'NumBridgeheadAtoms', 'NumAtomStereoCenters',
    'labuteASA', 'tpsa', 'CrippenClogP', 'CrippenMR', 'chi0v', 'chi1v', 'chi2v', 'chi3v', 'chi4v',
    'chi0n', 'chi1n', 'chi2n', 'chi3n', 'chi4n', 'hallKierAlpha', 'kappa1', 'kappa2', 'kappa3', 'Phi', 'NumAtoms'];

  // 官能基の数（SMARTS）。名前, SMARTS
  var GROUPS = [
    ['carboxylic_acid', '[CX3](=O)[OX2H1,OX1-]'],
    ['phenol', '[c][OX2H1,OX1-]'],
    ['alcohol', '[CX4][OX2H1]'],
    ['amine_primary_aliph', '[NX3;H2;!$(N-[a]);!$(N-[C,S,P]=[O,S,N])]'],
    ['amine_secondary_aliph', '[NX3;H1;!$(N-[a]);!$(N-[C,S,P]=[O,S,N]);!$(N-[N,O])]([#6])[#6]'],
    ['amine_tertiary_aliph', '[NX3;H0;!$(N-[a]);!$(N-[C,S,P]=[O,S,N]);!$(N-[N,O])]([#6])([#6])[#6]'],
    ['aniline_n', '[NX3;!$(N-[C,S,P]=[O,S,N])]-[c]'],
    ['quaternary_n', '[NX4+]'],
    ['pyridine_n', '[nX2;r6]'],
    ['azole_n', '[nX2;r5]'],
    ['aromatic_nh', '[nX3;H1]'],
    ['amidine_guanidine', '[NX3][CX3]=[NX2]'],
    ['amide', '[CX3](=O)[NX3]'],
    ['sulfonamide', '[SX4](=O)(=O)[NX3]'],
    ['sulfonic_acid', '[SX4](=O)(=O)[OX2H1,OX1-]'],
    ['sulfate_phosphate', '[S,P](=O)([OX2H1,OX1-])[OX2]'],
    ['phosphorus', '[P]'],
    ['nitro', '[$([NX3](=O)=O),$([NX3+](=O)[O-])]'],
    ['nitrile', '[CX2]#[NX1]'],
    ['ketone', '[#6][CX3](=O)[#6]'],
    ['aldehyde', '[CX3H1](=O)[#6]'],
    ['ester', '[#6][CX3](=O)[OX2][#6]'],
    ['ether', '[OD2]([#6;!$(C=O)])[#6;!$(C=O)]'],
    ['carbamate_urea', '[NX3][CX3](=O)[OX2,NX3]'],
    ['thiol', '[SX2H1]'],
    ['thioether', '[SX2]([#6])[#6]'],
    ['sulfone_sulfoxide', '[$([SX4](=O)(=O)([#6])[#6]),$([SX3](=O)([#6])[#6])]'],
    ['thiocarbonyl', '[CX3]=[SX1]'],
    ['fluorine', '[F]'],
    ['chlorine', '[Cl]'],
    ['bromine', '[Br]'],
    ['iodine', '[I]'],
    ['cf3', '[CX4](F)(F)F'],
    ['aromatic_c', '[c]'],
    ['aromatic_o_s', '[o,s]'],
    ['sp3_c', '[CX4]'],
    ['methyl', '[CX4H3]'],
    ['methylene', '[CX4H2]'],
    ['alkene', '[CX3]=[CX3]'],
    ['alkyne', '[CX2]#[CX2]'],
    ['carbonyl_any', '[CX3]=[OX1]'],
    ['hydroxyl_any', '[OX2H1]'],
    ['nh_any', '[#7;!H0]'],
    ['n_any', '[#7]'],
    ['o_any', '[#8]'],
    ['s_any', '[#16]'],
    ['positive', '[+;!$([N+](=O)[O-]);!$([n+][O-]);!$([N+][O-])]'],
    ['negative', '[-;!$([O-][N+]=O);!$([O-][n+]);!$([O-][N+])]'],
    ['tetrazole', 'c1nnn[nX3H1,nX2]1'],
    ['enol_acidic_ch', '[OX2H1][CX3]=[CX3]'],
    ['n_oxide', '[$([#7+][OX1-]),$([#7]=[OX1]);!$([NX3](=O)=O);!$([NX3+](=O)[O-])]'],
    ['fused_aromatic_atom', '[c;R2]'],
    ['long_chain', '[CX4H2][CX4H2][CX4H2][CX4H2]'],
    ['tert_butyl_like', '[CX4]([CH3])([CH3])[CH3]'],
    ['ortho_oh_carbonyl', '[OX2H1]c:c[CX3]=O'],
    ['halo_aromatic', 'c[F,Cl,Br,I]']
  ];

  // ---- イオン化する官能基（特徴量の第 2 版）----
  // 規則ごとの部位の数を数える。その pH での電荷への換算は retention_model.js（規則の種類と pKa は係数ファイルの meta.ion_rules）。
  // [名前, SMARTS, 'acid'|'base'|'perm+', 代表的な pKa（塩基は共役酸の pKa）]
  var NOAMIDE = '!$(N-[C,S,P]=[O,S,N]);!$(N-[N,O])';
  var ION = [
    ['sulfonic_acid', '[SX4](=O)(=O)[OX2H1,OX1-]', 'acid', -1.0],
    ['phosphoric_acid', '[PX4](=O)([OX2H1,OX1-])', 'acid', 1.8],
    ['phosphoric_acid_2', '[PX4](=O)([OX2H1,OX1-])[OX2H1,OX1-]', 'acid', 6.5],          // 2 段目の解離（P 原子ごとに 1 回）
    ['cooh_alpha_amino', '[CX3](=O)([OX2H1,OX1-])[CX4][NX3,NX4+;!$(N-C=O)]', 'acid', 2.3],
    ['cooh_conjugated', '[CX3](=O)([OX2H1,OX1-])[c,$([CX3]=[CX3])]', 'acid', 4.1],
    ['cooh_any', '[CX3](=O)[OX2H1,OX1-]', 'acid', 4.6],                  // 上の 2 つを引いた数を使う
    ['tetrazole', '[nX3H1,nX2-]1nnnc1', 'acid', 4.9],
    ['acyl_sulfonamide', '[SX4](=O)(=O)[NX3H1]C(=O)', 'acid', 4.5],
    ['enol_vinylogous_acid', '[OX2H1,OX1-][CX3]=[CX3][CX3,SX4]=O', 'acid', 4.6],
    ['aryl_sulfonamide_nh', '[SX4](=O)(=O)[NX3H1]c', 'acid', 7.2],
    ['nitrophenol', '[OX2H1,OX1-;$(Oc:c[$([NX3](=O)=O),$([NX3+](=O)[O-])]),$(Oc1ccc([$([NX3](=O)=O),$([NX3+](=O)[O-])])cc1)]', 'acid', 7.2],   // オルトかパラにニトロ基（O 原子ごとに 1 回）
    ['imide', '[CX3](=O)[NX3H1][CX3](=O)', 'acid', 8.8],
    ['thiol', '[SX2H1,SX1-]', 'acid', 9.5],
    ['phenol', '[OX2H1,OX1-]c', 'acid', 10.0],                             // ニトロフェノールを引いた数を使う
    ['sulfonamide_nh2', '[SX4](=O)(=O)[NX3H2]', 'acid', 10.1],
    ['guanidine', '[CX3](=[NX2,NX3+])([NX3])[NX3]', 'base', 13.0],                 // 中心の C ごとに 1 回。グアニジン 13.6・アルギニン 12.5 の間
    ['amidine', '[CX3;!$(C([#7])([#7])[#7]);!r5;!r6](=[NX2;!$(N-[O,N])])[NX3;!$(N-C=O)]', 'base', 11.0],
    ['amine_primary', '[NX3;H2;!$(N-[a]);' + NOAMIDE + '][CX4]', 'base', 9.8],
    ['amine_secondary', '[NX3;H1;!$(N-[a]);' + NOAMIDE + ']([CX4])[CX4]', 'base', 10.3],
    ['amine_tertiary', '[NX3;H0;!$(N-[a]);' + NOAMIDE + ']([CX4])([CX4])[CX4]', 'base', 9.3],
    ['amine_protonated', '[NX4+;!H0;!$([N+]-[O-])]', 'base', 10.0],                        // プロトン化した形で描かれたアミン（永久電荷ではない）
    ['amine_beta_hetero', '[NX3;!$(N-[a]);' + NOAMIDE + ']([CX4])[CX4][CX4][OX2,F,$([NX3]),$(C#N)]', 'mod', -1.5],  // 近くの O・N・F で pKa が下がる分
    ['aniline', '[NX3;' + NOAMIDE + ';!$(N(c)c)]c', 'base', 4.6],
    ['aminopyridine_n', '[nX2;r6]:c-[NX3;' + NOAMIDE + ']', 'base', 7.0],
    ['diazine_n', '[nX2;r6;$(n:c:n),$(n:n),$(n1ccncc1)]', 'base', 1.5],
    ['pyridine_n', '[nX2,$([nX3+;!H0]);r6]', 'base', 5.2],                            // 上の 2 つを引いた数を使う
    // 2026-11-26: プリン・キサンチン（イミダゾールに、環に N を持つ 6 員環が縮合した物。カフェインの共役酸の pKa は約 0.6）は外して azole_n_other に回す
    ['imidazole_n', '[nX2;r5;!$(n1:c:n:c2:c:1:n:*:*:*:2);!$(n1:c:n:c2:c:1:*:n:*:*:2);!$(n1:c:n:c2:c:1:*:*:n:*:2);!$(n1:c:n:c2:c:1:*:*:*:n:2)]:c:[nX3;r5]', 'base', 6.8],
    ['azole_n_other', '[nX2;r5]', 'base', 2.0],                         // イミダゾールを引いた数を使う
    ['quaternary_n', '[NX4+;H0;!$([N+]-[O-])]', 'perm+', 0],                              // 水素を持たない物だけ（本当の第四級）
    ['pyridinium', '[nX3+;H0;!$([n+]-[O-])]', 'perm+', 0]
  ];
  var _qi = null;
  function ionQueries(RDKit) {
    if (_qi && _qi.R === RDKit) return _qi.list;
    var list = ION.map(function (g) {
      var q = RDKit.get_qmol(g[1]);
      if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + g[0]);
      return q;
    });
    _qi = { R: RDKit, list: list };
    return list;
  }
  function countSites(mol, q) {
    var s = mol.get_substruct_matches(q);
    if (!s || s === '{}' || s === '[]') return 0;
    var a = JSON.parse(s);
    if (!Array.isArray(a)) return a && a.atoms ? 1 : 0;
    var seen = {};                       // 同じ先頭の原子は 1 回だけ数える
    a.forEach(function (m) { seen[m.atoms[0]] = 1; });
    return Object.keys(seen).length;
  }
  function ionCounts(RDKit, mol) {
    var qs = ionQueries(RDKit), c = {};
    ION.forEach(function (g, i) { c[g[0]] = countSites(mol, qs[i]); });
    c.cooh_any = Math.max(0, c.cooh_any - c.cooh_alpha_amino - c.cooh_conjugated);
    c.phenol = Math.max(0, c.phenol - c.nitrophenol);
    c.aryl_sulfonamide_nh = Math.max(0, c.aryl_sulfonamide_nh - c.acyl_sulfonamide);
    c.pyridine_n = Math.max(0, c.pyridine_n - c.aminopyridine_n - c.diazine_n);
    c.azole_n_other = Math.max(0, c.azole_n_other - c.imidazole_n);
    c.amidine = Math.max(0, c.amidine - c.guanidine);            // グアニジンはアミジンの検索にも当たるので引く
    return ION.map(function (g) { return c[g[0]]; });
  }


  // ---- 特徴量の第 5 版（2026-11-29）：規則の pKa を、置換基で補正する ----
  // 規則ごとの数（30 個）のうしろに、補正ずみの基の表（pKa 8 個＋種類 8 個。酸 −1・塩基 +1・空き 0）を付けて compound.ion として返す。
  // モデルの入力に入るのは前の 30 個だけ。うしろの 16 個は、retention_model.js の ionFeatures（学習側は scripts/ionfeat.py の groups_any）が電荷の計算に使う。
  // 補正：芳香環の置換基（Hammett の σ × ρ。メタ・パラ）、オルト位・カルボン酸の α 位の経験的な差、規則に無い酸の基（キサンチンの N–H、1,3-ジカルボニルの C–H）。
  // σ と差の値は教科書の値（出典つきの照合はまだ。research/gemini_v5_review_20261129.md）。
  // MAX_GROUPS・MAX_REP・BETA_SHIFT・アミンの名前は、scripts/ionfeat.py と同じ値にしておく。
  var ION_MAX_GROUPS = 8, ION_MAX_REP = 3, ION_BETA_SHIFT = -1.5, ION_AMINES = ['amine_primary', 'amine_secondary', 'amine_tertiary'];
  var H_NITRO = '[$([NX3](=O)=O),$([NX3+](=O)[O-])]';
  var H_SUB = [                    // 名前, SMARTS（先頭が環に付く原子）, σm, σp, σp−
    ['no2', H_NITRO, 0.71, 0.78, 1.27], ['cn', '[CX2]#N', 0.56, 0.66, 1.00], ['cf3', '[CX4](F)(F)F', 0.43, 0.54, 0.65],
    ['cl', 'Cl', 0.37, 0.23, 0.19], ['br', 'Br', 0.39, 0.23, 0.25], ['f', 'F', 0.34, 0.06, -0.03], ['i', 'I', 0.35, 0.18, 0.27],
    ['coor', '[CX3](=O)[OX2,OX1-]', 0.37, 0.45, 0.68], ['co', '[CX3;!$(C(=O)[O,N])]=O', 0.38, 0.50, 0.84], ['conh2', '[CX3](=O)[NX3]', 0.28, 0.36, 0.61],
    ['so2', '[SX4](=O)(=O)', 0.60, 0.72, 1.05], ['or', '[OX2;H0]', 0.12, -0.27, -0.26], ['oh', '[OX2H1]', 0.12, -0.37, -0.37],
    ['amine', '[NX3;+0;!$(N-[C,S]=O);!$(N=O)]', -0.16, -0.66, -0.66], ['nhac', '[NX3;$(N-C=O)]', 0.21, 0.00, 0.00],
    ['alkyl', '[CX4;!$(C(F)(F)F)]', -0.07, -0.17, -0.17], ['aryl', 'c', 0.06, -0.01, 0.02]
  ];
  var H_NOTNITROPH = '!$(Oc:c' + H_NITRO + ');!$(Oc1ccc(' + H_NITRO + ')cc1)';
  var H_SITES = [                  // 規則, 基の SMARTS（先頭が数える原子・最後が環の原子）, ρ, パラ位に使う σ（3: σp、4: σp−）, 環の中の経路, オルト位の差, 環の N の位置ごとの差
    { rule: 'cooh_conjugated', site: '[CX3;$(C(=O)[OX2H1,OX1-])]-!@c', rho: 1.0, sp: 3, ar: '[c,n]',
      ortho: { oh: -1.2, cl: -1.3, br: -1.35, f: -0.9, i: -1.3, no2: -2.0, alkyl: -0.3, or: -0.1, coor: -1.25, cf3: -1.0, amine: 0.3 } },
    { rule: 'phenol', site: '[OX2H1,OX1-;' + H_NOTNITROPH + ']-!@c', rho: 2.2, sp: 4, ar: '[c,n]',
      ortho: { cl: -1.5, br: -1.5, f: -1.3, i: -1.5, co: -1.6, coor: -0.2, or: 0.0, alkyl: 0.3, oh: -0.5, cn: -3.0, cf3: -1.6, no2: 0, conh2: -1.5, amine: 0.2 }, aza: { o: 0, m: -1.3, p: 0 } },
    { rule: 'aniline', site: '[NX3;' + NOAMIDE + ';!$(N(c)c)]-!@c', rho: 2.9, sp: 4, ar: '[c,n]',
      ortho: { cl: -1.95, br: -2.0, f: -1.4, i: -2.0, alkyl: -0.2, or: -0.1, no2: -4.9, coor: -2.4, cn: -3.6, cf3: -2.0, co: -2.4, conh2: -1.6, oh: 0.1 }, aza: { o: -5, m: -4, p: -5 } },
    { rule: 'pyridine_n', site: '[nX2;r6;!$(n:c:n);!$(n:n);!$(n1ccncc1);!$(n:c-[NX3;' + NOAMIDE + '])]', rho: 5.9, sp: 3, ar: 'c',
      ortho: { cl: -4.5, br: -4.3, f: -5.6, i: -3.4, cn: -5.5, or: -1.9, alkyl: 0.75, coor: -3.0, conh2: -3.1, aryl: -0.7, cf3: -4.6, nhac: -1.1, co: -2.6, no2: -6, so2: -5, oh: -4.5 } }
  ];
  var H_ALPHA = { rule: 'cooh_any', site: '[CX3;$(C(=O)[OX2H1,OX1-]);!$(C[CX4][NX3,NX4+;!$(N-C=O)])]-[CX4]',
    d: { oh: -0.8, or: -1.2, cl: -1.8, br: -1.7, f: -2.0, aryl: -0.3, co: -2.0, cn: -2.1, coor: -1.7, nhac: -0.9, conh2: -1.0, cf3: -1.5 } };
  var H_EXTRA = [                  // 規則に無い酸の基
    ['[nX3H1;r5]1:c:n:c2:c:1:c(=O):n:c(=O):n:2', 8.8], ['[nX3H1;r5]1:c:n:c2:c:1:n:c(=O):n:c:2=O', 8.8],
    ['[CX4H1](C(=O)[NX3])C(=O)[NX3]', 4.5]
  ];
  var _hq = null;
  function hammettQueries(RDKit) {
    if (_hq && _hq.R === RDKit) return _hq;
    var Q = function (s) { var q = RDKit.get_qmol(s); if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + s); return q; };
    var o = { R: RDKit, sites: [], alpha: null, extra: [] };
    H_SITES.forEach(function (S) {
      var e = { S: S, q: Q(S.site), pos: [], aza: null };
      H_SUB.forEach(function (v) {
        e.pos.push({ o: (S.ortho[v[0]] !== undefined) ? Q(S.site + ':c-!@' + v[1]) : null, m: Q(S.site + ':' + S.ar + ':c-!@' + v[1]), p: Q(S.site + ':' + S.ar + ':' + S.ar + ':c-!@' + v[1]) });
      });
      if (S.aza) e.aza = { o: Q(S.site + ':[nX2]'), m: Q(S.site + ':c:[nX2]'), p: Q(S.site + ':c:c:[nX2]') };
      o.sites.push(e);
    });
    o.alpha = { q: Q(H_ALPHA.site), pos: H_SUB.map(function (v) { return (H_ALPHA.d[v[0]] !== undefined) ? Q(H_ALPHA.site + '-' + v[1]) : null; }) };
    o.extra = H_EXTRA.map(function (x) { return [Q(x[0]), x[1]]; });
    _hq = o;
    return o;
  }
  function matchAtoms(mol, q) {
    var s = mol.get_substruct_matches(q);
    if (!s || s === '{}' || s === '[]') return [];
    var a = JSON.parse(s);
    if (!Array.isArray(a)) return (a && a.atoms) ? [a.atoms] : [];
    return a.map(function (m) { return m.atoms; });
  }
  function sitePairs(mol, q) {      // （基の原子, 置換基の原子）の組ごとに 1 回。戻り値は基の原子の番号の並び
    var seen = {}, out = [];
    matchAtoms(mol, q).forEach(function (a) { var k = a[0] + '_' + a[a.length - 1]; if (!seen[k]) { seen[k] = 1; out.push(a[0]); } });
    return out;
  }
  function ionShifts(RDKit, mol) {
    var H = hammettQueries(RDKit), shift = {}, extra = [];
    var finish = function (sites, lo, hi) {
      var sh = [];
      Object.keys(sites).forEach(function (k) { var x = Math.max(lo, Math.min(hi, +sites[k].toFixed(2))); if (Math.abs(x) >= 0.25) sh.push(x); });
      sh.sort(function (a, b) { return a - b; });
      return sh;
    };
    H.sites.forEach(function (e) {
      var S = e.S, sites = {}, n = 0;
      matchAtoms(mol, e.q).forEach(function (a) { if (!(a[0] in sites)) { sites[a[0]] = 0; n++; } });
      if (!n) return;
      H_SUB.forEach(function (v, j) {
        var P = e.pos[j];
        if (P.o) sitePairs(mol, P.o).forEach(function (s) { if (s in sites) sites[s] += S.ortho[v[0]]; });
        sitePairs(mol, P.m).forEach(function (s) { if (s in sites) sites[s] += -S.rho * v[2]; });
        sitePairs(mol, P.p).forEach(function (s) { if (s in sites) sites[s] += -S.rho * v[S.sp]; });
      });
      if (e.aza) ['o', 'm', 'p'].forEach(function (k) { sitePairs(mol, e.aza[k]).forEach(function (s) { if (s in sites) sites[s] += S.aza[k]; }); });
      var sh = finish(sites, -6, 4);
      if (sh.length) shift[S.rule] = sh;
    });
    var sites = {}, n = 0;
    matchAtoms(mol, H.alpha.q).forEach(function (a) { if (!(a[0] in sites)) { sites[a[0]] = 0; n++; } });
    if (n) {
      H_SUB.forEach(function (v, j) { if (H.alpha.pos[j]) sitePairs(mol, H.alpha.pos[j]).forEach(function (s) { if (s in sites) sites[s] += H_ALPHA.d[v[0]]; }); });
      var sh = finish(sites, -3, 4);
      if (sh.length) shift[H_ALPHA.rule] = sh;
    }
    H.extra.forEach(function (x) {
      var seen = {};
      matchAtoms(mol, x[0]).forEach(function (a) { seen[a[0]] = 1; });
      Object.keys(seen).forEach(function () { extra.push(x[1]); });
    });
    return { shift: shift, extra: extra };
  }
  // 補正ずみの基の表（pKa 8 個＋種類 8 個）。並べ方は scripts/ionfeat.py の groups と同じ（規則の順、規則ごとに 3 つまで、合計 8 つまで）
  function ionTable(RDKit, mol, counts) {
    var hs = ionShifts(RDKit, mol), pk = [], ty = [], i, rep;
    var names = ION.map(function (g) { return g[0]; });
    var beta = counts[names.indexOf('amine_beta_hetero')] > 0;
    for (i = 0; i < ION.length; i++) {
      var t = ION[i][2], c = counts[i] | 0, sh = hs.shift[ION[i][0]] || [];
      if (t !== 'acid' && t !== 'base') continue;
      for (rep = 1; rep <= ION_MAX_REP; rep++) {
        if (c >= rep && pk.length < ION_MAX_GROUPS) {
          pk.push(+(ION[i][3] + (sh[rep - 1] || 0) + ((ION_AMINES.indexOf(ION[i][0]) >= 0 && beta) ? ION_BETA_SHIFT : 0)).toFixed(2));
          ty.push(t === 'acid' ? -1 : 1);
        }
      }
    }
    hs.extra.forEach(function (p) { if (pk.length < ION_MAX_GROUPS) { pk.push(p); ty.push(-1); } });
    while (pk.length < ION_MAX_GROUPS) { pk.push(0); ty.push(0); }
    return pk.concat(ty);
  }

  var FP_BITS = 512, FP_RADIUS = 2;
  var _q = null;

  function queries(RDKit) {
    if (_q && _q.R === RDKit) return _q.list;
    var list = GROUPS.map(function (g) {
      var q = RDKit.get_qmol(g[1]);
      if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + g[0]);
      return q;
    });
    _q = { R: RDKit, list: list };
    return list;
  }

  function countMatches(mol, q) {
    var s = mol.get_substruct_matches(q);
    if (!s || s === '{}' || s === '[]') return 0;
    var a = JSON.parse(s);
    return Array.isArray(a) ? a.length : (a && a.atoms ? 1 : 0);
  }

  // mol -> {desc:[41], groups:[56], ion:[規則ごとの数], fp:"0101..."(512)}
  // 呼ぶ前に mol.remove_hs_in_place() で明示の水素を外しておくこと（学習側と同じ）。
  function compute(RDKit, mol) {
    var d = JSON.parse(mol.get_descriptors());
    // 小数 4 桁に丸める（学習データの特徴量と同じ桁。丸めないと、木のしきい値の近くで、ストックの化合物と同じ分子でも予測がずれる）
    var desc = DESC.map(function (k) { var v = d[k]; return (typeof v === 'number' && isFinite(v)) ? +v.toFixed(4) : 0; });
    var qs = queries(RDKit);
    var groups = qs.map(function (q) { return countMatches(mol, q); });
    var fp = mol.get_morgan_fp(JSON.stringify({ radius: FP_RADIUS, nBits: FP_BITS }));
    var ic = ionCounts(RDKit, mol);
    return { desc: desc, groups: groups, ion: ic.concat(ionTable(RDKit, mol, ic)), fp: fp };      // ion：規則ごとの数 30 個＋補正ずみの基の表 16 個（第 5 版）
  }

  function names() {
    return DESC.concat(GROUPS.map(function (g) { return 'g_' + g[0]; }));
  }

  var api = { FEATURE_VERSION: FEATURE_VERSION, DESC: DESC, GROUPS: GROUPS, ION: ION, ionCounts: ionCounts, ionTable: ionTable, ionShifts: ionShifts, ION_TABLE: 2 * ION_MAX_GROUPS, FP_BITS: FP_BITS, FP_RADIUS: FP_RADIUS, compute: compute, names: names };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.ChromFeatures = api;
})(typeof self !== 'undefined' ? self : this);
