// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリの直下の LICENSE。
// 化合物の特徴量。学習（Node）とページ（ブラウザ）で同じファイルを使う。
// 入力は RDKit.js（@rdkit/rdkit 2025.3.4-1.0.0、BSD-3-Clause）の分子オブジェクト。
// 並びを変えたら、モデルを学習し直すこと（FEATURE_VERSION を上げる）。
//
// ★ 2026-11-30（版 K）：「pH と荷電・log D」の画面の規則（11/29 深夜に分かれて直した 6.1〜6.4）を、保持の予測モデルにも入れて 1 つにした。
//   ページの保持の予測と log D の画面は、このファイルと同じ中身を使う。規則の数（ion の前の 30 個）の並びは第 6 版のまま。
//   それまでの経緯（logD の画面だけで使っていた時）：
//   分けた理由と中身：元の非公開の作業の見直しの記録（RULES_VERSION '6.1'。直したのは pKa の規則だけ）
//   - diazine_n：となりにアミノ基を持つ環の N は aminopyridine_n だけで数える（2-アミノピリミジン類の二重計上）
//   - アミンの β 位の補正を、分子全体の印から、N ごとの補正にした（第一級アミンにも効く。β-O −0.7、モルホリン型はさらに −0.9、β-F・CF3・CN、
//     β 位どうしのアミンの組は高い方 −0.3・低い方 −4.0）
//   - 置換基の表：エステルの O（アシルオキシ）をアルコキシと分けた（oac）
//   - 1 つの置換基を、オルト・メタ・パラのうち 1 つの位置でだけ数える（5 員環で 2 回数えていた）
//   - H_EXTRA の 1,3-ジアミドの C–H は環の中だけ、キノロンの 3-カルボン酸の補正は環に N がある物だけ
//   - サリチル酸型のフェノール（+3.4）、ベンゼン環に付いたスルホンアミドの N–H（+1.2）、ニトロ基 2 つ以上のフェノール、α 位の補正の下限（−3 → −4.3）
// 2026-11-30（RULES_VERSION '6.2'。第 2 回の再監査。記録は元の非公開の作業の中）
//   - ionCounts：規則の重なりを数の引き算でなく原子で外す（ionSites と同じ。アシルスルホンアミドとスルホンアニリドが同じ分子にあると片方が消えていた）
//   - β 位どうしのアミンの組：高い方・低い方を、足す前の見積もりと相手の数で決める（順で結果が変わっていた。ジエチレントリアミンは中央の N が低い方）
//   - 環の N のとなりの炭素に付くグアニジン −3.5（ファモチジン 10.5 → 7.0）
// 2026-11-30 午後（RULES_VERSION '6.3'。実務者 5 人の採点の指摘。記録は元の非公開の作業の中）
//   - 環の中のアミジン（amidine_cyclic。ION が 31 個になった）、N が環の中にあるアニリンの置換基の補正、弱い芳香族の塩基を環の種類で、
//     複素環に付くサルファ剤を環の種類で、環の中の N-アシルスルホンアミド、C=C に付くカルボン酸、ピラジン、バルビツール酸型、
//     2 つ目のイミド・ビグアニド（H_SECOND）、N–OH・B–OH の酸（H_EXTRA）、スルホンアミドの N のとなりのピリジン
//   - 値はどれも代表値で、出典つきの照合はまだ
(function (root) {
  'use strict';
  var FEATURE_VERSION = 2, RULES_VERSION = '6.4';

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
  // 2026-11-29（第 6 版）：N にニトロ・シアノ・スルホニルが付いたグアニジン・アミジン（ネオニコチノイド、シメチジン、ファモチジンの側鎖）は塩基に数えない
  var NOEWG = '!$(C~[#7]-[$([NX3](=O)=O),$([NX3+](=O)[O-])]);!$(C~[#7]-C#N);!$(C~[#7]-[SX4](=O)=O)';
  var ION = [
    ['sulfonic_acid', '[SX4](=O)(=O)[OX2H1,OX1-]', 'acid', -1.0],
    ['phosphoric_acid', '[PX4](=O)([OX2H1,OX1-])', 'acid', 1.8],
    ['phosphoric_acid_2', '[PX4](=O)([OX2H1,OX1-])[OX2H1,OX1-]', 'acid', 6.5],          // 2 段目の解離（P 原子ごとに 1 回）
    ['cooh_alpha_amino', '[CX3](=O)([OX2H1,OX1-])[CX4][NX3,NX4+;!$(N-C=O)]', 'acid', 2.3],
    ['cooh_conjugated', '[CX3](=O)([OX2H1,OX1-])[c,$([CX3]=[CX3])]', 'acid', 4.1],
    ['cooh_any', '[CX3](=O)[OX2H1,OX1-]', 'acid', 4.6],                  // 上の 2 つを引いた数を使う
    ['tetrazole', '[$([nX3H1,nX2-]1nnnc1),$([nX3H1,nX2-]1nncn1)]', 'acid', 4.9],                 // 第 6 版：2H 形（c1nn[nH]n1。サルタン類はこの形で書かれることが多い）も数える
    ['acyl_sulfonamide', '[SX4](=O)(=O)[NX3H1]C(=O)', 'acid', 4.5],
    ['enol_vinylogous_acid', '[OX2H1,OX1-;$(O[CX3]=[CX3][CX3,SX4]=O),$(Oc:[cR1]:c=O)]', 'acid', 4.6],   // 第 6 版：芳香環の中の形（4-ヒドロキシクマリン＝ワルファリン、4-ヒドロキシ-2-ピリドン）も。間の炭素が縮合の位置の物（5-ヒドロキシフラボン）は除く
    ['aryl_sulfonamide_nh', '[SX4](=O)(=O)[NX3H1]c', 'acid', 7.2],
    ['nitrophenol', '[OX2H1,OX1-;$(Oc:c[$([NX3](=O)=O),$([NX3+](=O)[O-])]),$(Oc1ccc([$([NX3](=O)=O),$([NX3+](=O)[O-])])cc1)]', 'acid', 7.2],   // オルトかパラにニトロ基（O 原子ごとに 1 回）
    ['imide', '[#7X3H1]([#6X3]=O)[#6X3]=O', 'acid', 8.8],                    // 第 6 版：芳香環の形（ウラシル・チミン）も。N–H ごとに 1 回
    ['thiol', '[SX2H1,SX1-]', 'acid', 9.5],
    ['phenol', '[OX2H1,OX1-;!$(Oc:[cR1]:c=O)]c', 'acid', 10.0],                             // ニトロフェノールを引いた数を使う
    ['sulfonamide_nh2', '[SX4](=O)(=O)[NX3H2]', 'acid', 10.1],
    ['guanidine', '[CX3;' + NOEWG + '](=[NX2,NX3+])([NX3])[NX3]', 'base', 13.0],                 // 中心の C ごとに 1 回。グアニジン 13.6・アルギニン 12.5 の間
    // 6.4（2026-11-30、版 K）：鎖のアミジン（環の外）と、環の中のアミジン（C と 2 つの N が同じ環にある。DBU、2-イミダゾリン＝ナファゾリン 10.4・トラゾリン 10.3）を 1 つの規則に。
    //   環の中の物は、N に芳香環が付く物（クロザピン・クロルジアゼポキシドの C=N–Ar、3.7〜4.8）を外す。規則の数は 30 のまま（保持モデルの入力の並びを変えない）
    ['amidine', '[$([CX3;!r5;!r6](=[NX2;!$(N-[O,N])])[NX3;!$(N-C=O)]),$([CX3](=@[NX2;!$(N-a);!$(N-[O,N])])@[NX3;!$(N-a);!$(N-[C,S]=O)]);!$(C([#7])([#7])[#7]);' + NOEWG + ']', 'base', 11.0],
    ['amine_primary', '[NX3;H2;!$(N-[a]);' + NOAMIDE + '][CX4]', 'base', 9.8],
    ['amine_secondary', '[NX3;H1;!$(N-[a]);' + NOAMIDE + ']([CX4])[CX4]', 'base', 10.3],
    ['amine_tertiary', '[NX3;H0;!$(N-[a]);' + NOAMIDE + ']([CX4])([CX4])[CX4]', 'base', 9.3],
    ['amine_protonated', '[NX4+;!H0;!$([N+]-[O-])]', 'base', 10.0],                        // プロトン化した形で描かれたアミン（永久電荷ではない）
    ['amine_beta_hetero', '[NX3;!$(N-[a]);' + NOAMIDE + ']([CX4])[CX4][CX4][OX2,F,$([NX3]),$(C#N)]', 'mod', -1.5],  // 近くの O・N・F で pKa が下がる分
    ['aniline', '[NX3;' + NOAMIDE + ';!$(N(c)c)]c', 'base', 4.6],
    ['aminopyridine_n', '[nX2;r6]:c-[NX3;' + NOAMIDE + ']', 'base', 7.0],
    ['diazine_n', '[nX2;r6;$(n:c:n),$(n:n),$(n1ccncc1);!$(n:c-[NX3;' + NOAMIDE + '])]', 'base', 1.5],      // 6.1：となりにアミノ基がある N は aminopyridine_n の方で数える
    ['pyridine_n', '[nX2,$([nX3+;!H0]);r6]', 'base', 5.2],                            // 上の 2 つを引いた数を使う
    // 2026-11-26: プリン・キサンチン（イミダゾールに、環に N を持つ 6 員環が縮合した物。カフェインの共役酸の pKa は約 0.6）は外して azole_n_other に回す
    ['imidazole_n', '[nX2;r5;!$(n1:c:n:c2:c:1:n:*:*:*:2);!$(n1:c:n:c2:c:1:*:n:*:*:2);!$(n1:c:n:c2:c:1:*:*:n:*:2);!$(n1:c:n:c2:c:1:*:*:*:n:2);!$(n:n)]:c:[nX3;r5;!$(n:n)]', 'base', 6.8],   // 第 6 版：N–N の結合を持つ環（トリアゾール・テトラゾール）は外す
    ['azole_n_other', '[nX2;r5;!$(n(:n):n);!$(n:n:n)]', 'base', 2.0],                         // イミダゾールを引いた数を使う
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
  // 6.2（2026-11-30）：規則の重なりを、数の引き算ではなく原子で外す（ionSites と同じ ION_SUB）。
  //   前は数を引いていたので、重ならない基どうし（アシルスルホンアミドとスルホンアニリド、アミジンとグアニジン）が 1 つの分子にあると、片方が消えた
  function ionCounts(RDKit, mol) {
    var qs = ionQueries(RDKit), at = {};
    ION.forEach(function (g, i) { var seen = {}; matchAtoms(mol, qs[i]).forEach(function (a) { seen[a[0]] = 1; }); at[g[0]] = seen; });
    Object.keys(ION_SUB).forEach(function (k) { ION_SUB[k].forEach(function (r) { Object.keys(at[r]).forEach(function (a) { delete at[k][a]; }); }); });
    return ION.map(function (g) { return Object.keys(at[g[0]]).length; });
  }


  // ---- 特徴量の第 5 版（2026-11-29）：規則の pKa を、置換基で補正する。同じ日の第 6 版で、規則の抜けを直した（上の ION の「第 6 版」の行と、下の H_FIX・H_EXTRA）----
  // 第 6 版の値の確かめ：よく知られた薬・農薬の pKa の表（元の非公開の作業の中。文献値は記憶から入れた物で、出典つきの照合はまだ）
  // 規則ごとの数（30 個）のうしろに、補正ずみの基の表（pKa 8 個＋種類 8 個。酸 −1・塩基 +1・空き 0）を付けて compound.ion として返す。
  // モデルの入力に入るのは前の 30 個だけ。うしろの 16 個は、retention_model.js の ionFeatures（学習側は train/lib/ionfeat.py の groups_any）が電荷の計算に使う。
  // 補正：芳香環の置換基（Hammett の σ × ρ。メタ・パラ）、オルト位・カルボン酸の α 位の経験的な差、規則に無い酸の基（キサンチンの N–H、1,3-ジカルボニルの C–H）。
  // σ と差の値は教科書の値（出典つきの照合はまだ）。
  // MAX_GROUPS・MAX_REP・BETA_SHIFT・アミンの名前は、train/lib/ionfeat.py と同じ値にしておく。
  var ION_MAX_GROUPS = 8, ION_MAX_REP = 3, ION_BETA_SHIFT = -1.5, ION_AMINES = ['amine_primary', 'amine_secondary', 'amine_tertiary'];
  var H_NITRO = '[$([NX3](=O)=O),$([NX3+](=O)[O-])]';
  var H_SUB = [                    // 名前, SMARTS（先頭が環に付く原子）, σm, σp, σp−
    ['no2', H_NITRO, 0.71, 0.78, 1.27], ['cn', '[CX2]#N', 0.56, 0.66, 1.00], ['cf3', '[CX4](F)(F)F', 0.43, 0.54, 0.65],
    ['cl', 'Cl', 0.37, 0.23, 0.19], ['br', 'Br', 0.39, 0.23, 0.25], ['f', 'F', 0.34, 0.06, -0.03], ['i', 'I', 0.35, 0.18, 0.27],
    ['coor', '[CX3](=O)[OX2,OX1-]', 0.37, 0.45, 0.68], ['co', '[CX3;!$(C(=O)[O,N])]=O', 0.38, 0.50, 0.84], ['conh2', '[CX3](=O)[NX3]', 0.28, 0.36, 0.61],
    ['so2', '[SX4](=O)(=O)', 0.60, 0.72, 1.05], ['or', '[OX2;H0;!$(O-[C,S,P]=O)]', 0.12, -0.27, -0.26], ['oh', '[OX2H1]', 0.12, -0.37, -0.37],
    ['oac', '[OX2;H0;$(O-[CX3]=O)]', 0.39, 0.31, 0.31],                    // 6.1：アシルオキシ（エステルの O）。アルコキシと逆に、電子を引く
    ['amine', '[NX3;+0;!$(N-[C,S]=O);!$(N=O)]', -0.16, -0.66, -0.66], ['nhac', '[NX3;$(N-C=O)]', 0.21, 0.00, 0.00],
    ['alkyl', '[CX4;!$(C(F)(F)F)]', -0.07, -0.17, -0.17], ['aryl', 'c', 0.06, -0.01, 0.02]
  ];
  var H_NOTNITROPH = '!$(Oc:c' + H_NITRO + ');!$(Oc1ccc(' + H_NITRO + ')cc1);!$(Oc:[cR1]:c=O)';
  var H_SITES = [                  // 規則, 基の SMARTS（先頭が数える原子・最後が環の原子）, ρ, パラ位に使う σ（3: σp、4: σp−）, 環の中の経路, オルト位の差, 環の N の位置ごとの差
    { rule: 'cooh_conjugated', site: '[CX3;$(C(=O)[OX2H1,OX1-])]-!@c', rho: 1.0, sp: 3, ar: '[c,n]',
      ortho: { oh: -1.2, cl: -1.3, br: -1.35, f: -0.9, i: -1.3, no2: -2.0, alkyl: -0.3, or: -0.1, oac: -0.6, coor: -1.25, cf3: -1.0, amine: 0.3 } },
    { rule: 'phenol', site: '[OX2H1,OX1-;' + H_NOTNITROPH + ']-!@c', rho: 2.2, sp: 4, ar: '[c,n]',
      ortho: { cl: -1.5, br: -1.5, f: -1.3, i: -1.5, co: -1.6, coor: -0.2, or: 0.0, alkyl: 0.3, oh: -0.5, cn: -3.0, cf3: -1.6, no2: 0, conh2: -1.5, amine: 0.2 }, aza: { o: 0, m: -1.3, p: 0 } },
    { rule: 'aniline', site: '[NX3;' + NOAMIDE + ';!$(N(c)c)]-c', rho: 2.9, sp: 4, ar: '[c,n]',          // 6.3：N が環の中にある物（インドリン、ヒドロクロロチアジド）にも置換基の補正を掛ける（前は -!@c で外れていた）
      ortho: { cl: -1.95, br: -2.0, f: -1.4, i: -2.0, alkyl: -0.2, or: -0.1, no2: -4.9, coor: -2.4, cn: -3.6, cf3: -2.0, co: -2.4, conh2: -1.6, oh: 0.1, so2: -4.0 }, aza: { o: -5, m: -4, p: -5 } },
    { rule: 'pyridine_n', site: '[nX2;r6;!$(n:c:n);!$(n:n);!$(n1ccncc1);!$(n:c-[NX3;' + NOAMIDE + '])]', rho: 5.9, sp: 3, ar: 'c',
      ortho: { cl: -4.5, br: -4.3, f: -5.6, i: -3.4, cn: -5.5, or: -1.9, alkyl: 0.75, coor: -3.0, conh2: -3.1, aryl: -0.7, cf3: -4.6, nhac: -1.1, co: -2.6, no2: -6, so2: -5, oh: -4.5 } }
  ];
  var H_ALPHA = { rule: 'cooh_any', site: '[CX3;$(C(=O)[OX2H1,OX1-]);!$(C[CX4][NX3,NX4+;!$(N-C=O)])]-[CX4]',
    d: { oh: -0.8, or: -1.2, cl: -1.8, br: -1.7, f: -2.0, aryl: -0.3, co: -2.0, cn: -2.1, coor: -1.7, nhac: -0.9, conh2: -1.0, cf3: -1.5 } };
  var H_EXTRA = [                  // 規則に無い酸の基
    ['[nX3H1;r5]1:c:n:c2:c:1:c(=O):n:c(=O):n:2', 8.8], ['[nX3H1;r5]1:c:n:c2:c:1:n:c(=O):n:c:2=O', 8.8],
    ['[CX4H1;R]([CX3;R](=O)[NX3;R])[CX3;R](=O)[NX3;R]', 4.5],                 // 6.1：環の中だけ（フェニルブタゾン型）。鎖のマロンアミドの C–H は酸に数えない
    // 第 6 版
    ['[nX3H1;r5;$(n(:n):n),$(n:n:n);!$(n1nnnc1);!$(n1nncn1)]', 8.4],        // 1,2,3-トリアゾールの N–H（ベンゾトリアゾール 8.2）
    ['[nX3H1;r5]:c-[SX3]=O', 8.8],                                           // 2-スルフィニルベンズイミダゾールの N–H（オメプラゾール類）
    ['[nX3H1;r6;$(n(:c=O):c:[nX2]);!$(n(:c=O):c=O)]', 9.2],                  // ピリミジノン・プリノンの N–H（グアニン・ヒポキサンチン・アロプリノール）
    // 6.3（2026-11-30）：N–OH・B–OH の酸（値は代表値。出典つきの照合はまだ）
    ['[OX2H1][NX3]([CX3]=O)[CX3]=O', 6.0],                                   // N-ヒドロキシイミド（NHS 6.0、N-ヒドロキシフタルイミド 7）
    ['[OX2H1][NX3;!$(N(C=O)C=O)][CX3]=O', 9.0],                              // ヒドロキサム酸（ベンゾヒドロキサム酸 8.8）
    ['[OX2H1][nX3]:[nX2]:[nX2]', 4.6],                                       // 1-ヒドロキシベンゾトリアゾール（HOBt 4.6）
    ['[BX3]([OX2H1])[OX2H1]', 8.8]                                           // ボロン酸（フェニルボロン酸 8.8）
  ];
  // 第 6 版：規則ごとの、構造による差（先頭が数える原子）。H_SITES の規則（pyridine_n・cooh_conjugated）は同じ原子の表に足す
  var H_AMINE_A = '[NX3;!$(N-[a]);' + NOAMIDE + '][CX4][CX3;!$(C(=O)[OX2H1,OX1-])]=O';       // α 位がカルボニル（アミド・エステル・ケトン。リドカイン 7.9、ブプロピオン 8.2、ペプチドの N 末端）
  // 6.1：アミンの β 位（N–C–C–X）の補正を、N ごとに付ける（前は分子全体に 1 つの印で、第一級アミンには当たらなかった）。
  // 規則の基準の値（9.8・10.3・9.3）は薬のアミンの代表値なので、差は小さめに置く：エタノールアミン 9.5、プロプラノロール 9.5、モルホリン 8.5、
  // 2,2,2-トリフルオロエチルアミン 5.7、3-アミノプロピオニトリル 7.8、プロカインアミド 9.2（β 位がアミドの N）
  var H_AM = '[NX3;!$(N-[a]);' + NOAMIDE + ']';
  var H_BETA = [
    [H_AM + '[CX4][CX4][OX2]', -0.7], [H_AM + '([CX4][CX4][OX2])[CX4][CX4][OX2]', -0.7], [H_AM + '1[CX4][CX4][OX2][CX4][CX4]1', -0.9],
    [H_AM + '[CX4][CX4;!$(C(F)(F)F)]F', -1.0], [H_AM + '[CX4][CX4](F)(F)F', -4.0], [H_AM + '[CX4][CX4]C#N', -2.0],
    [H_AM + '[CX4][CX4][NX3;$(N-[a]),$(N-[C,S,P]=[O,S,N])]', -0.5],                    // β 位が、塩基でない N（アニリン型・アミド）
    [H_AM + '1[CX4][CX4][NX3;$(N-[a])][CX4][CX4]1', -0.9],                             // N-アリールピペラジン（N-フェニルピペラジン 8.9）
    [H_AM + '1[CX4][CX4][NX3;$(N-[C,S,P]=[O,S,N])][CX4][CX4]1', -2.0]                  // N-アシルピペラジン（7.9）
  ];
  var H_FIX = [
    ['imidazole_n', [['[nX2;r5;$(n1:c:[nX3]:c2:c:c:c:c:c12)]', -1.3],                 // ベンズイミダゾール 5.5
                     ['[nX2;r5]:c-[SX3]=O', -5.0],                                     // 2-スルフィニル（オメプラゾール類）
                     ['[nX2;r5]:c-[NX3]-[CX3]=O', -1.2],                               // 2-カルバマート（カルベンダジム 4.3）
                     ['[nX2;r5]:c-' + H_NITRO, -4.2], ['[nX2;r5]:c:c-' + H_NITRO, -4.2],   // ニトロイミダゾール（メトロニダゾール 2.6）
                     ['[nX2;r5]:c-[Cl,Br]', -3.0], ['[nX2;r5]:c:c-[Cl,Br]', -3.0]]],
    ['aminopyridine_n', [['[nX2;r6;$(n:c:n),$(n:n),$(n1ccncc1)]', -3.2],              // 環にもう 1 つ N（2-アミノピリミジン 3.5）
                         ['[nX2;r6;$(n1:c:n:c:n:c:1)]', -3.2],                         // 1,3,5-トリアジン（さらに下がる）
                         ['[nX2;r6]:[c,n]:[c,n]:c-[NX3;' + NOAMIDE + ']', 3.3],        // パラ位にもアミノ基（トリメトプリム 7.1、メラミン 5.0）
                         ['[nX2;r6]:c-[Cl,Br,F]', -2.5],                               // 隣にハロゲン（アトラジン 1.7）
                         ['[nX2;r6]:c-[NX3;' + NOAMIDE + ']-c', -1.0]]],               // アニリノ（2-アニリノピリミジン）
    ['pyridine_n', [['[nX2;r6]:c-[CH2]-[SX3]=O', -4.2],                                // オメプラゾール類のピリジン（4.0）
                    ['[nX2;r6]:c-[NX3]-[SX4](=O)=O', -2.6]]],                          // 6.3：となりにスルホンアミドの N（スルファピリジンのピリジン 2.6 前後）
    ['cooh_conjugated', [['[CX3;$(C(=O)[OX2H1,OX1-])]-!@c(:c:n):c=O', 2.0],          // キノロンの 3-カルボン酸（6.0〜6.2）。6.1：環に N がある物だけ（クマリン・クロモンの 3-カルボン酸は外す）
                         ['[CX3;$(C(=O)[OX2H1,OX1-])]-[CX3]=[CX3]', 0.5]]],           // 6.3：C=C に付く物（アクリル酸 4.25、クロトン酸 4.69、ソルビン酸 4.76、ケイ皮酸 4.44。前は安息香酸と同じ 4.1）
    // 6.3（2026-11-30）：弱い芳香族の塩基（azole_n_other の 2.0）を環の種類で分ける。値は代表値（出典つきの照合はまだ）
    ['azole_n_other', [['[nX2;r5]:o', -5.0],                                           // イソキサゾール −3、フラザン（O のとなりの N）
                       ['[nX2;r5;!$(n:o)]:c:o', -1.2],                                 // オキサゾール 0.8
                       ['[nX2;r5;!$(n:o)]:c:o:n', -3.0], ['[nX2;r5;!$(n:o)](:n):c:o', -3.0],   // オキサジアゾール（塩基性はほぼ無い）
                       ['[nX2;r5;!$(n:s)]:c:s', 0.5],                                  // チアゾール 2.5
                       ['[nX2;r5;!$(n:s)](:n):c:s', -3.0], ['[nX2;r5]:s', -4.0],       // チアジアゾール・イソチアゾール
                       ['[nX2;r5;!$(n:s)]:c(-[NX3;' + NOAMIDE + ']):s', 3.0],           // 2-アミノチアゾール 5.4
                       ['[nX2;r5]:[nX3;r5]-c', -1.5]]],                                // N-アリールピラゾール（1-フェニルピラゾール 0.4 前後）
    ['diazine_n', [['[nX2;r6;$(n1ccncc1)]', -0.9]]],                                   // 6.3：ピラジン 0.6（2 つの N を別に数えるので、1 つあたりを下げる）
    ['amidine', [['[CX3](=[NX2]-a)[NX3]', -3.0],                                       // 6.3：C=N に芳香環が付くアミジン（N,N'-ジフェニルアセトアミジン 8 前後）
                 ['[CX3;R](=[NX2;R]-a)[NX3]', -4.3]]],                                // 6.3：さらに環の中の物（クロザピン 3.7、クロルジアゼポキシド 4.8。前は 11）
    ['acyl_sulfonamide', [['[SX4;R](=O)(=O)[NX3H1;R][CX3;R]=O', -2.7]]],               // 6.3：環の中の物（サッカリン 1.6〜2.2、アセスルファム 2.0。前は 4.5）
    ['imide', [['[#7X3H1;r6]1[#6](=O)[#7][#6](=O)[#6][#6]1=O', -1.4]]],                  // 6.3：バルビツール酸型（フェノバルビタール 7.4。2 つ目の N–H は下の H_SECOND）
    ['guanidine', [['[CX3]~[#7]-[CX3]=O', -5.0], ['[CX3]~[#7]-c', -2.5],              // アシルグアニジン、アリールグアニジン
                   ['[CX3]~[#7]-c(:[nX2])', -3.5]]],                                    // 6.2：環の N のとなりの炭素に付く物（2-グアニジノチアゾール。ファモチジン 6.8。前は 10.5）
    ['amine_primary', [[H_AMINE_A, -1.8]].concat(H_BETA)], ['amine_secondary', [[H_AMINE_A, -1.8]].concat(H_BETA)], ['amine_tertiary', [[H_AMINE_A, -1.8]].concat(H_BETA)],
    // 6.1
    ['phenol', [['[OX2H1,OX1-]c:c-[CX3](=O)[OX2H1,OX1-]', 3.4]]],                      // サリチル酸型（分子内の水素結合。2 段目は 13 以上）
    ['aryl_sulfonamide_nh', [['[SX4](=O)(=O)[NX3H1]-c1ccccc1', 1.2],                   // N がベンゼン環に付く物（スルホンアニリド 8〜9）
                             // 6.3：複素環に付くサルファ剤を環の種類で分ける（前は一律 7.2）。値は代表値
                             ['[SX4](=O)(=O)[NX3H1]-[c;r5;$(c:o),$(c:n:o)]', -1.6],   // イソキサゾリル（スルファメトキサゾール 5.7、スルフイソキサゾール 5.0）
                             ['[SX4](=O)(=O)[NX3H1]-[c;r5;$(c(:n:n):s)]', -1.9],      // 1,3,4-チアジアゾリル（スルファメチゾール 5.4）
                             ['[SX4](=O)(=O)[NX3H1]-c1:n:c:c:c:c:1', 1.2],            // 2-ピリジル（スルファピリジン 8.4）
                             ['[SX4](=O)(=O)[NX3H1]-c1:n:c:c:c:n:1', -0.7]]],         // 2-ピリミジニル（スルファジアジン 6.5）
                                                                                        // 2026-11-30：「ソタロール 8.3」は外した。集成ではソタロールの 8.29 は塩基（アミン）で、log D の実測もその向き。スルホンアミドは 9.7 前後とみられる（未照合）
    ['nitrophenol', [['[OX2H1,OX1-]c1c(' + H_NITRO + ')cc(' + H_NITRO + ')cc1', -3.1],  // 2,4-ジニトロフェノール 4.1
                     ['[OX2H1,OX1-]c1c(' + H_NITRO + ')cccc1' + H_NITRO, -3.5]]]         // 2,6-ジニトロフェノール 3.7（ピクリン酸は両方で 0.6）
  ];
  // β 位どうしのアミンの組：高い方と低い方に分ける。[高い方, 低い方] の差。鎖（エチレンジアミン 9.9・6.9）と、道が 2 本ある環（ピペラジン 9.7・5.4、1,4-ジメチルピペラジン 8.4・3.8）
  var H_PAIR = H_AM + '[CX4][CX4]' + H_AM, H_PAIR_CHAIN = [0, -3.2], H_PAIR_RING = [-0.8, -4.6];
  // 6.3：[規則, 2 つの基をつなぐ SMARTS（先頭と最後が基の原子）, 2 つ目に足す差]。バルビツール酸・ウラシルの 2 つ目のイミド（11〜13）、ビグアニド（メトホルミン 12.4・約 3）
  var H_SECOND = [['imide', '[#7X3H1]-,:[#6X3](=O)-,:[#7X3H1]', 3.5],
                  ['guanidine', '[CX3](~[#7])(~[#7])~[#7]~[CX3;$(C(~[#7])(~[#7])~[#7])]', -9.5]];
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
    o.fix = H_FIX.map(function (f) {
      var smarts = null; ION.forEach(function (g) { if (g[0] === f[0]) smarts = g[1]; });
      if (!smarts) throw new Error('H_FIX の規則が無い: ' + f[0]);
      return { rule: f[0], q: Q(smarts), list: f[1].map(function (x) { return [Q(x[0]), x[1]]; }) };
    });
    o.pair = Q(H_PAIR);
    o.second = H_SECOND.map(function (s) { var smarts = null; ION.forEach(function (g) { if (g[0] === s[0]) smarts = g[1]; }); return { rule: s[0], q: Q(smarts), pair: Q(s[1]), d: s[2] }; });
    o.amines = ION_AMINES.map(function (r) { var g = null; ION.forEach(function (x) { if (x[0] === r) g = x; }); return { rule: r, base: g[3], q: Q(g[1]) }; });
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
  // 基の原子ごとの補正（maps[規則][原子] = 差）と、規則に無い酸の基（extraAtoms）。opt.pair が 'sym' の時は、β 位どうしのアミンの組の両方に「高い方」の差を付ける
  //   （部位どうしの効き合いを、呼ぶ側が別に計算する時のため。TLC・分液のページ）
  function shiftMaps(RDKit, mol, opt) {
    var H = hammettQueries(RDKit), maps = {}, lim = {}, extraAtoms = [], symPair = !!(opt && opt.pair === 'sym');
    H.sites.forEach(function (e) {
      var S = e.S, sites = {}, n = 0, nS = 0;
      matchAtoms(mol, e.q).forEach(function (a) { nS = a.length; if (!(a[0] in sites)) { sites[a[0]] = 0; n++; } });
      if (!n) return;
      // 6.1：1 つの置換基（環に付く原子で見分ける）は、基 1 つにつき 1 つの位置でだけ数える。オルト → メタ → パラの順
      // （5 員環では同じ置換基がメタとパラの両方の道で見つかる。置換基の最後の原子で見分けていたので、原子が複数ある置換基も重なりうる）
      var used = {};
      var each = function (q, nPath, fn) {
        if (!q) return;
        matchAtoms(mol, q).forEach(function (a) { var k = a[0] + '_' + a[nS + nPath]; if (!used[k] && (a[0] in sites)) { used[k] = 1; fn(a[0]); } });
      };
      H_SUB.forEach(function (v, j) { each(e.pos[j].o, 1, function (s) { sites[s] += S.ortho[v[0]]; }); });
      H_SUB.forEach(function (v, j) { each(e.pos[j].m, 2, function (s) { sites[s] += -S.rho * v[2]; }); });
      H_SUB.forEach(function (v, j) { each(e.pos[j].p, 3, function (s) { sites[s] += -S.rho * v[S.sp]; }); });
      if (e.aza) ['o', 'm', 'p'].forEach(function (k) { sitePairs(mol, e.aza[k]).forEach(function (s) { if (s in sites) sites[s] += S.aza[k]; }); });
      maps[S.rule] = sites; lim[S.rule] = [-6, 4];
    });
    var sites = {}, n = 0;
    matchAtoms(mol, H.alpha.q).forEach(function (a) { if (!(a[0] in sites)) { sites[a[0]] = 0; n++; } });
    if (n) {
      H_SUB.forEach(function (v, j) { if (H.alpha.pos[j]) sitePairs(mol, H.alpha.pos[j]).forEach(function (s) { if (s in sites) sites[s] += H_ALPHA.d[v[0]]; }); });
      maps[H_ALPHA.rule] = sites; lim[H_ALPHA.rule] = [-4.3, 4];      // 6.1：下限を −3 から −4.3 に（トリフルオロ酢酸 0.3、トリクロロ酢酸 0.7。前は 1.6 で止まっていた）
    }
    // 第 6 版：規則ごとの、構造による差（1 つの差は、基の原子ごとに 1 回）
    H.fix.forEach(function (f) {
      var st = maps[f.rule];
      if (!st) {
        st = {}; var k = 0;
        matchAtoms(mol, f.q).forEach(function (a) { if (!(a[0] in st)) { st[a[0]] = 0; k++; } });
        if (!k) return;
        maps[f.rule] = st; lim[f.rule] = [-8, 4];
      }
      f.list.forEach(function (x) {
        var seen = {};
        matchAtoms(mol, x[0]).forEach(function (a) { if (!seen[a[0]] && (a[0] in st)) { seen[a[0]] = 1; st[a[0]] += x[1]; } });
      });
    });
    // 6.1：β 位どうしのアミンの組（N–C–C–N）。1 つ目のプロトンはほぼそのまま付き、2 つ目は大きく付きにくくなるので、
    // いまの見積もりが高い方に H_PAIR_HI、低い方に H_PAIR_LO を足す（独立に解離すると置く式の中で、1 価の形が広い pH で主になるようにする）
    var where = {}, est = function (a) { var w = where[a]; return w ? w.base + maps[w.rule][a] : null; };
    H.amines.forEach(function (A) {
      var st = maps[A.rule];
      if (!st) { st = {}; var k = 0; matchAtoms(mol, A.q).forEach(function (a) { if (!(a[0] in st)) { st[a[0]] = 0; k++; } }); if (k) { maps[A.rule] = st; lim[A.rule] = [-8, 4]; } }
      Object.keys(maps[A.rule] || {}).forEach(function (a) { where[a] = { rule: A.rule, base: A.base }; });
    });
    var pairs = {};
    matchAtoms(mol, H.pair).forEach(function (a) {
      var x = a[0], y = a[a.length - 1], key = Math.min(x, y) + '_' + Math.max(x, y);
      if (!where[x] || !where[y]) return;
      if (!pairs[key]) pairs[key] = { x: Math.min(x, y), y: Math.max(x, y), n: 0 };
      pairs[key].n++;
    });
    // 6.2：高い方・低い方は、足す前の見積もり（snap）で決める（前は足しながら比べたので、組を見る順で結果が変わった。対称なトリエチレンテトラミンが非対称になった）。
    //   相手の多い N（鎖の中央。ジエチレントリアミンの第二級 N）は、どの組でも低い方にする（実測 9.9・9.1・4.3：プロトンは先に両端へ付き、中央は最後）
    var snap = {}, deg = {};
    Object.keys(pairs).forEach(function (key) { var p = pairs[key]; [p.x, p.y].forEach(function (a) { deg[a] = (deg[a] || 0) + 1; if (!(a in snap)) snap[a] = est(a); }); });
    Object.keys(pairs).forEach(function (key) {
      var p = pairs[key], d = p.n > 1 ? H_PAIR_RING : H_PAIR_CHAIN;
      var hi = deg[p.x] !== deg[p.y] ? (deg[p.x] < deg[p.y] ? p.x : p.y) : (snap[p.x] >= snap[p.y] ? p.x : p.y), lo = hi === p.x ? p.y : p.x;
      maps[where[hi].rule][hi] += d[0]; maps[where[lo].rule][lo] += symPair ? d[0] : d[1];
    });
    // 6.3：同じ種類の基が 1 つの原子（C=O・N）を挟んで並ぶ時は、2 つ目を付きにくくする（H_SECOND）
    H.second.forEach(function (s) {
      var pr = matchAtoms(mol, s.pair); if (!pr.length) return;
      var st = maps[s.rule];
      if (!st) { st = {}; var k = 0; matchAtoms(mol, s.q).forEach(function (a) { if (!(a[0] in st)) { st[a[0]] = 0; k++; } }); if (!k) return; maps[s.rule] = st; lim[s.rule] = [-8, 4]; }
      lim[s.rule] = [Math.min(lim[s.rule][0], -12), Math.max(lim[s.rule][1], 6)];
      var done = {};
      pr.forEach(function (a) { var x = a[0], y = a[a.length - 1]; if (!(x in st) || !(y in st) || done[x] || done[y]) return; st[Math.max(x, y)] += s.d; done[x] = done[y] = 1; });
    });
    H.extra.forEach(function (x) {
      var seen = {};
      matchAtoms(mol, x[0]).forEach(function (a) { if (!seen[a[0]]) { seen[a[0]] = 1; extraAtoms.push({ atom: a[0], pKa: x[1] }); } });
    });
    return { maps: maps, lim: lim, extraAtoms: extraAtoms };
  }
  // 1 つの基の差：範囲に収め、0.25 より小さい差は 0 にする（表の作り方と同じ）
  function shiftOf(M, rule, atom) {
    var st = M.maps[rule]; if (!st || !(atom in st)) return 0;
    var x = Math.max(M.lim[rule][0], Math.min(M.lim[rule][1], +st[atom].toFixed(2)));
    return Math.abs(x) >= 0.25 ? x : 0;
  }
  function ionShifts(RDKit, mol) {
    var M = shiftMaps(RDKit, mol), shift = {};
    Object.keys(M.maps).forEach(function (r) {
      var sh = [];
      Object.keys(M.maps[r]).forEach(function (a) { var x = shiftOf(M, r, a); if (x) sh.push(x); });
      sh.sort(function (a, b) { return a - b; });
      if (sh.length) shift[r] = sh;
    });
    return { shift: shift, extra: M.extraAtoms.map(function (x) { return x.pKa; }) };
  }
  // 基の一覧を、原子つきで返す（6.1。表は「規則ごとの数」から作るので、どの原子の基かが分からない。部位どうしの距離を使うページのため）。
  //   戻り値：{sites: [{rule, kind: 'acid'|'base', atom, pKa}], perm: 永久の正電荷の数}。規則の重なりは、数の引き算ではなく原子で外す。数の上限（同じ規則 3 個・合計 8 個）は掛けない
  var ION_SUB = { cooh_any: ['cooh_alpha_amino', 'cooh_conjugated'], phenol: ['nitrophenol'], aryl_sulfonamide_nh: ['acyl_sulfonamide'], pyridine_n: ['aminopyridine_n', 'diazine_n'], azole_n_other: ['imidazole_n'], amidine: ['guanidine'] };
  function ionSites(RDKit, mol, opt) {
    var qs = ionQueries(RDKit), at = {}, M = shiftMaps(RDKit, mol, opt), out = [], perm = 0;
    ION.forEach(function (g, i) { var seen = {}, list = []; matchAtoms(mol, qs[i]).forEach(function (a) { if (!seen[a[0]]) { seen[a[0]] = 1; list.push(a[0]); } }); at[g[0]] = list; });
    Object.keys(ION_SUB).forEach(function (k) { var rm = {}; ION_SUB[k].forEach(function (r) { at[r].forEach(function (a) { rm[a] = 1; }); }); at[k] = at[k].filter(function (a) { return !rm[a]; }); });
    ION.forEach(function (g) {
      if (g[2] === 'perm+') { perm += at[g[0]].length; return; }
      if (g[2] !== 'acid' && g[2] !== 'base') return;
      at[g[0]].forEach(function (a) { out.push({ rule: g[0], kind: g[2], atom: a, pKa: +(g[3] + shiftOf(M, g[0], a)).toFixed(2) }); });
    });
    M.extraAtoms.forEach(function (x) { out.push({ rule: 'extra', kind: 'acid', atom: x.atom, pKa: x.pKa }); });
    return { sites: out, perm: perm };
  }
  // 補正ずみの基の表（pKa 8 個＋種類 8 個）。並べ方は train/lib/ionfeat.py の groups と同じ（規則の順、規則ごとに 3 つまで、合計 8 つまで）
  function ionTable(RDKit, mol, counts) {
    var hs = ionShifts(RDKit, mol), pk = [], ty = [], i, rep;
    var names = ION.map(function (g) { return g[0]; });
    var beta = false;        // 6.1：β 位の補正は ionShifts の中で N ごとに付ける（H_BETA・H_PAIR）。分子全体の印（amine_beta_hetero の数）は使わない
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

  var api = { FEATURE_VERSION: FEATURE_VERSION, RULES_VERSION: RULES_VERSION, DESC: DESC, GROUPS: GROUPS, ION: ION, ionCounts: ionCounts, ionTable: ionTable, ionShifts: ionShifts, ionSites: ionSites, ION_TABLE: 2 * ION_MAX_GROUPS, FP_BITS: FP_BITS, FP_RADIUS: FP_RADIUS, compute: compute, names: names };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.ChromFeatures = api;
})(typeof self !== 'undefined' ? self : this);
