// SPDX-License-Identifier: MIT
// 緩衝液：計算の部品（画面を持たない）。
//   pH の式       Henderson–Hasselbalch（多価の酸は全部の段を同時に解く）。pH は水素イオンの活量、濃度の比には pKa' を使う
//   活量の補正    Davies の式  log γ = −A z² (√I/(1+√I) − 0.3 I)、A = 0.509（25 °C）
//   緩衝能        β = 2.303 [ [H⁺] + [OH⁻] + Σ C·(Σ j² α_j − (Σ j α_j)²) ]   （Van Slyke の式を多価に広げた形）
//   析出          混ぜた後の濃度 C·(1 − B/100) と、溶解度の上限（Schellinger & Carr 2004）を比べる
(function (root) {
  'use strict';
  var KW = 1e-14;
  // Davies の式が使えるのは、イオン強度 0.5 mol/L 程度まで。それより上は 0.5 の時の値で止める（式のままだと、約 1.9 mol/L で符号が逆になる。2026-11-29）
  var I_MAX = 0.5;
  function fI(I) { I = Math.min(I, I_MAX); var s = Math.sqrt(I); return s / (1 + s) - 0.3 * I; }

  // 段ごとの pKa'（濃度の比に使う値）。z0 は全部プロトンが付いた形の電荷
  function pKaEff(pKa, z0, A, I) { return pKa.map(function (p, i) { return p + A * (2 * (z0 - i) - 1) * fI(I); }); }
  // プロトンを j 個失った形の割合 α_j（j = 0..N）
  function alphas(pk, pH) {
    var t = [1], s = 1;
    for (var i = 0; i < pk.length; i++) { t.push(t[i] * Math.pow(10, pH - pk[i])); s += t[i + 1]; }
    return t.map(function (v) { return v / s; });
  }
  function hConc(pH, A, I) { var g = Math.pow(10, -A * fI(I)); return { h: Math.pow(10, -pH) / g, oh: KW / Math.pow(10, -pH) / g }; }

  // 対になる 2 つの試薬を混ぜる型（リン酸塩・クエン酸塩・Tris）。C は mol/L
  function solvePair(sys, C, pH, A) {
    var N = sys.pKa.length, I = C, out = null;
    for (var it = 0; it < 8; it++) {
      var pk = pKaEff(sys.pKa, sys.z0, A, I), al = alphas(pk, pH), w = hConc(pH, A, I);
      var nb = 0, zsum = 0, z2 = 0;
      al.forEach(function (a, j) { var z = sys.z0 - j; nb += (N - j) * a; zsum += z * a; z2 += z * z * a; });
      var nform = nb + (w.h - w.oh) / C;                      // 試薬が持ち込むプロトンの数（緩衝剤 1 個あたり）
      var counter = Math.abs(C * zsum + w.h - w.oh);          // 対イオン（1 価）の濃度
      I = 0.5 * (C * z2 + counter + w.h + w.oh);
      out = { pk: pk, al: al, nform: nform, I: I, h: w.h, oh: w.oh };
    }
    var F = sys.forms, items = [], ok = false;
    for (var i = 0; i + 1 < F.length; i++) {
      var a = F[i], b = F[i + 1];
      if (out.nform <= a.h + 1e-9 && out.nform >= b.h - 1e-9) {
        var xa = (out.nform - b.h) / (a.h - b.h);
        if (a.titrant) { items.push({ form: b, mol: C }); items.push({ form: a, mol: C * xa * (a.h - b.h) }); }
        else { items.push({ form: a, mol: C * xa }); items.push({ form: b, mol: C * (1 - xa) }); }
        ok = true; break;
      }
    }
    out.items = items; out.ok = ok; out.totals = [{ pKa: out.pk, z0: sys.z0, C: C }];
    return out;
  }

  // 塩を溶かして、酸かアンモニアで pH を合わせる型（酢酸アンモニウムなど）。C は塩の濃度（mol/L）
  function solveSalt(sys, C, pH, A) {
    var I = C, r = null, N = sys.pKa.length;
    for (var it = 0; it < 8; it++) {
      var pk = pKaEff(sys.pKa, sys.z0, A, I), pkN = sys.pKaN + A * fI(I), al = alphas(pk, pH), w = hConc(pH, A, I);
      var q = 0; al.forEach(function (a, j) { q += j * a; });               // 酸の 1 個あたりの負の電荷
      var aN = 1 / (1 + Math.pow(10, pH - pkN));                           // NH₄⁺ でいる割合
      var x = (C * aN + w.h - w.oh) / q - C, y = 0;                        // 足す酸
      if (!(x >= 0) || !sys.acid) { x = 0; y = (C * q + w.oh - w.h) / aN - C; }   // 足すアンモニア
      var z2 = 0; al.forEach(function (a, j) { z2 += j * j * a; });
      I = 0.5 * ((C + x) * z2 + (C + y) * aN + w.h + w.oh);
      r = { pk: pk, pkN: pkN, al: al, x: x, y: y, I: I, h: w.h, oh: w.oh };
    }
    r.ok = r.x >= 0 && r.y >= -1e-12;
    r.items = [{ form: sys.salt, mol: C }];
    if (r.x > 1e-9) r.items.push({ form: sys.acid, mol: r.x });
    if (r.y > 1e-9) r.items.push({ form: sys.base, mol: r.y });
    r.totals = [{ pKa: r.pk, z0: sys.z0, C: C + r.x }, { pKa: [r.pkN], z0: 1, C: C + Math.max(0, r.y) }];
    return r;
  }
  // 塩だけを溶かした時の pH
  function naturalPH(sys, C, A) {
    var lo = 1, hi = 13;
    for (var i = 0; i < 40; i++) {
      var mid = (lo + hi) / 2, I = C, pk = pKaEff(sys.pKa, sys.z0, A, I), pkN = sys.pKaN + A * fI(I), al = alphas(pk, mid), w = hConc(mid, A, I);
      var q = 0; al.forEach(function (a, j) { q += j * a; });
      var bal = C / (1 + Math.pow(10, mid - pkN)) + w.h - C * q - w.oh;     // 正なら、まだ酸性側
      if (bal > 0) lo = mid; else hi = mid;
    }
    return (lo + hi) / 2;
  }
  // 秤量した量から pH を解く型（2026-12-02。HPLC の移動相は、pH 計で合わせずに秤量だけで作ることが多い、という指摘から）。
  //   parts は [{form, mol}]（mol は mol/L）。form は、その緩衝剤の試薬（forms の 1 つ、または salt・acid・base）。
  //   電荷の釣り合い  [H⁺] − [OH⁻] + （塩の対イオン）+ Σ C·（平均の電荷）= 0  を pH について解く。活量は Davies の式（上の型と同じ）
  function solveMix(sys, parts, A) {
    var N = sys.pKa.length, Ca = 0, Cn = 0, cat = 0, an = 0, x = 0, y = 0, items = [];
    parts.forEach(function (p) {
      var c = p.mol; if (!(c > 0)) return;
      items.push({ form: p.form, mol: c });
      if (sys.kind === 'salt') { if (p.form === sys.salt) { Ca += c; Cn += c; } else if (p.form === sys.acid) { Ca += c; x += c; } else if (p.form === sys.base) { Cn += c; y += c; } }
      else if (p.form.titrant) an += c;                                    // 塩酸：H⁺ と Cl⁻
      else { Ca += c; var q = N - p.form.h - sys.z0; if (q > 0) cat += c * q; else an -= c * q; }   // 塩の対イオン（K⁺・Na⁺ など、1 価）
    });
    var I = Ca + Cn, r = null;
    for (var it = 0; it < 12; it++) {
      var pk = pKaEff(sys.pKa, sys.z0, A, I), pkN = sys.pKaN != null ? sys.pKaN + A * fI(I) : null, lo = 0, hi = 14, mid, al, w, aN;
      for (var k = 0; k < 50; k++) {
        mid = (lo + hi) / 2; al = alphas(pk, mid); w = hConc(mid, A, I);
        var zs = 0; al.forEach(function (a, j) { zs += (sys.z0 - j) * a; });
        aN = pkN != null ? 1 / (1 + Math.pow(10, mid - pkN)) : 0;
        if (w.h - w.oh + cat - an + Ca * zs + Cn * aN > 0) lo = mid; else hi = mid;      // 正なら、まだ酸性側
      }
      var z2 = 0; al.forEach(function (a, j) { z2 += (sys.z0 - j) * (sys.z0 - j) * a; });
      I = 0.5 * (w.h + w.oh + cat + an + Ca * z2 + Cn * aN);
      r = { pH: mid, pk: pk, pkN: pkN, al: al, I: I, h: w.h, oh: w.oh, x: x, y: y };
    }
    r.ok = items.length > 0; r.items = items;
    r.totals = [{ pKa: r.pk, z0: sys.z0, C: Ca }];
    if (Cn > 0) r.totals.push({ pKa: [r.pkN], z0: 1, C: Cn });
    return r;
  }
  // 酸だけを足す型（ギ酸 0.1 % など）。pct は体積 %
  function solveAdditive(sys, pct) {
    var C = pct / 100 * sys.neat.M, h;
    if (sys.strong) h = C;
    else { var Ka = Math.pow(10, -sys.pKa[0]); h = (-Ka + Math.sqrt(Ka * Ka + 4 * Ka * C)) / 2; }
    return { C: C, pH: -Math.log10(h), I: h, items: [{ form: sys.neat, mol: C }], ok: true, totals: [{ pKa: sys.pKa, z0: 0, C: C }] };
  }

  // 緩衝能（mol L⁻¹ pH⁻¹）。only を真にすると、水の分（[H⁺] + [OH⁻]）を入れず、緩衝剤の分だけを返す
  function capacity(totals, pH, only) {
    var h = Math.pow(10, -pH), b = only ? 0 : h + KW / h;
    totals.forEach(function (t) {
      var al = alphas(t.pKa, pH), m1 = 0, m2 = 0;
      al.forEach(function (a, j) { m1 += j * a; m2 += j * j * a; });
      b += t.C * (m2 - m1 * m1);
    });
    return 2.303 * b;
  }

  // 溶解度の上限（混ぜた後の液の中の濃度、mM）。pts は [%B, mM] の並び。点の間は対数で直線、外側は端の傾きで延ばす
  function interp(pts, B) {
    var n = pts.length, i;
    if (B <= pts[0][0]) i = 0; else if (B >= pts[n - 1][0]) i = n - 2;
    else for (i = 0; i < n - 2; i++) if (B <= pts[i + 1][0]) break;
    var a = pts[i], b = pts[i + 1], s = (Math.log10(b[1]) - Math.log10(a[1])) / (b[0] - a[0]);
    return Math.pow(10, Math.log10(a[1]) + s * (B - a[0]));
  }
  function limit(data, sys, orgId, pH, B) {
    var p = sys.precip, T = data.precip[orgId];
    if (!p || !T) return Infinity;
    var v;
    if (p.type === 'phos') {
      var lo = interp(T.k3, B), hi = interp(T.k7, B), t = Math.min(1, Math.max(0, (pH - 3) / 4));
      v = Math.pow(10, Math.log10(lo) * (1 - t) + Math.log10(hi) * t);
    } else { if (!T[p.key]) return Infinity; v = interp(T[p.key], B); }
    return Math.min(v * p.factor, 2000);
  }
  // 緩衝液（水側の濃度 C mM）と有機溶媒を、0 から maxB % まで混ぜる道筋を調べる
  function precipPath(data, sys, orgId, pH, CmM, maxB) {
    var worst = 0, first = null, at = 0;
    for (var B = 0; B <= maxB + 1e-9; B += 0.5) {
      var c = CmM * (1 - B / 100), L = limit(data, sys, orgId, pH, B), r = c / L;
      if (r > worst) { worst = r; at = B; }
      if (first == null && r > 1) first = B;
    }
    var Lm = limit(data, sys, orgId, pH, maxB);
    // 上限に達した所（比 1.00）は「注意」にする（2026-11-30。前は 1 を超えた時だけで、ちょうど上限の時は「確認」だった）
    return { ratio: worst, at: at, first: first, verdict: worst >= 0.995 ? 'no' : worst > 0.7 ? 'edge' : 'ok',
      // 上限の 7 割に収まる濃度。比は濃度に比例するので、いちばん厳しい所の比から出す（前は、最大の割合の所だけを見ていた。2026-11-29）
      safeC: isFinite(Lm) && worst > 0 ? 0.7 * CmM / worst : Infinity, limitAtMax: Lm };
  }

  function amount(item, volL) {
    var mol = item.mol * volL;
    return item.form.mw ? { name: item.form.name, value: mol * item.form.mw, unit: 'g' } : { name: item.form.name, value: mol / item.form.M * 1000, unit: 'mL' };
  }

  var api = { KW: KW, I_MAX: I_MAX, fI: fI, pKaEff: pKaEff, alphas: alphas, solvePair: solvePair, solveSalt: solveSalt, naturalPH: naturalPH, solveMix: solveMix, solveAdditive: solveAdditive,
    capacity: capacity, interp: interp, limit: limit, precipPath: precipPath, amount: amount };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.TLWBuf = api;
})(typeof self !== 'undefined' ? self : this);
