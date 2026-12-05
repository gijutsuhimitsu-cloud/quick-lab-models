/* 入力した構造を、計算の基準にする形（電荷を付けて描いた酸・塩基を、電荷の無い形に直した物）にそろえる（2026-11-29）。
   「pH と荷電・log D」の画面（logd.html）と、確かめの道具（Node）が同じ物を使う。ブラウザの中だけで計算する。
   - 同じ物質を、遊離の形で描いても、プロトンの付いた形・外れた形で描いても、同じ結果になるようにするための部品。
     例：[NH3+]c1ccccc1 → Nc1ccccc1、O=C([O-])c1ccccc1 → O=C(O)c1ccccc1、[NH3+]CC(=O)[O-] → NCC(=O)O
   - 直すのは、水素を持つ正の N・O・S（プロトンを外す）と、負の O・S・N（プロトンを付ける）だけ。
     となり合う正と負（ニトロ基、N-オキシド、スルホキシドの S+–O−、アジドなど）は、中性の基の書き方なので触らない。
   - 水素を持たない正の N（第四級アンモニウム、N-アルキルピリジニウム）は永久の電荷。規則（features.js の perm+）が数える。
   - それ以外に残った電荷（ホスホニウム、スルホニウム、炭素の負電荷など）は「規則に無い電荷」として数えて返す（odd）。画面は、中性とは扱わず、log D を出さない。
   - RDKit.js の同梱の版（2025.3.4）には電荷をそろえる機能が入っていないので、get_json() の原子の電荷と水素の数を書き換えて読み直す。
     二重結合の向き（E/Z）は、書き換えた時に落ちることがある（log P・pKa の計算には使っていない）。互変異性は、入力した形のまま（そろえない）。 */
(function (root, factory) {
  if (typeof module === 'object' && module.exports) module.exports = factory();
  else root.ChromParent = factory();
})(typeof self !== 'undefined' ? self : this, function () {
  'use strict';
  var SM = {
    pos: '[#7,#8,#16;+1;!H0;!$([+]~[-])]',                                   // プロトンを外せる正の原子
    neg: '[#8,#16,#7;-1;!$([-]~[+])]',                                       // プロトンを付けられる負の原子
    oddPos: '[+;!$([+]~[-]);!$([NX4+;H0]);!$([nX3+;H0])]',                   // 直した後に残る、規則（第四級の N）で数えない正電荷
    oddNeg: '[-;!$([-]~[+])]',                                               // 直した後に残る負電荷
    carbon: '[#6]'
  };
  var _q = null;
  function queries(R) {
    if (_q && _q.R === R) return _q;
    var o = { R: R };
    Object.keys(SM).forEach(function (k) { var q = R.get_qmol(SM[k]); if (!q || !q.is_valid()) throw new Error('SMARTS が読めない: ' + k); o[k] = q; });
    _q = o; return o;
  }
  function firstAtoms(mol, q) {
    var s = mol.get_substruct_matches(q);
    if (!s || s === '{}' || s === '[]') return [];
    var a = JSON.parse(s), seen = {}, out = [];
    (Array.isArray(a) ? a : [a]).forEach(function (m) { if (m && m.atoms && !seen[m.atoms[0]]) { seen[m.atoms[0]] = 1; out.push(m.atoms[0]); } });
    return out;
  }
  function parse(R, text) {
    var m = null; try { m = R.get_mol(text); } catch (e) { m = null; }
    if (m && m.is_valid && !m.is_valid()) { m.delete(); m = null; }
    return m || null;
  }
  // 電荷の無い形に直した分子を返す（直す所が無ければ null）。戻り値の分子は呼んだ側が delete する
  function neutralized(R, mol) {
    var Q = queries(R), pos = firstAtoms(mol, Q.pos), neg = firstAtoms(mol, Q.neg);
    if (!pos.length && !neg.length) return null;
    var j = JSON.parse(mol.get_json()), M = j.molecules[0], d = (j.defaults && j.defaults.atom) || {};
    var fix = function (i, dh) { var a = M.atoms[i]; a.chg = 0; a.impHs = Math.max(0, (a.impHs === undefined ? (d.impHs || 0) : a.impHs) + dh); };
    pos.forEach(function (i) { fix(i, -1); }); neg.forEach(function (i) { fix(i, +1); });
    return parse(R, JSON.stringify(j));
  }
  /* 文字（SMILES）から、画面が持つ 1 分子ぶんの情報を作る。
     戻り値：{ok: false, code: 'parse' | 'multi' | 'big' | 'small'} か、
            {ok: true, input（入れた文字）, smiles（基準の形の SMILES。同じ分子かどうかはこれで見る）, changed（電荷を直したか）,
             clogp, perm（永久の正電荷の数）, odd: {pos, neg}（規則に無い電荷の数）, rule: [{kind, pKa, rule}], svg, heavy} */
  function analyze(R, F, PC, text, opt) {
    opt = opt || {};
    text = String(text || '').trim();
    if (!text || /\s/.test(text)) return { ok: false, code: 'parse' };
    if (text.indexOf('.') >= 0) return { ok: false, code: 'multi' };
    var mol = parse(R, text); if (!mol) return { ok: false, code: 'parse' };
    var Q = queries(R), base = null, out;
    try {
      mol.remove_hs_in_place();
      base = neutralized(R, mol);
      var m = base || mol;
      if (base) base.remove_hs_in_place();
      var f = F.compute(R, m), heavy = f.desc[F.DESC.indexOf('NumHeavyAtoms')], carbon = firstAtoms(m, Q.carbon).length > 0;
      if (heavy > (opt.maxHeavy || 80)) return { ok: false, code: 'big' };
      if (heavy < 2 || !carbon) return { ok: false, code: 'small' };
      var g = PC.groups(F, f.ion), can = text, svg = '';
      try { can = m.get_smiles(); } catch (e) {}
      if (opt.svg !== false) try { svg = m.get_svg(300, 200); } catch (e) {}
      var perm = g.perm, oddPos = firstAtoms(m, Q.oddPos).length, oddNeg = firstAtoms(m, Q.oddNeg).length;
      out = { ok: true, input: text, smiles: can, changed: !!base, clogp: f.desc[F.DESC.indexOf('CrippenClogP')], perm: perm, odd: { pos: oddPos, neg: oddNeg },
        rule: g.groups.map(function (x) { return { kind: x.kind, pKa: x.pKa, rule: x.rule }; }), svg: svg, heavy: heavy };
    } finally { if (base) try { base.delete(); } catch (e) {} try { mol.delete(); } catch (e) {} }
    return out;
  }
  return { SMARTS: SM, neutralized: neutralized, analyze: analyze, parse: parse };
});
