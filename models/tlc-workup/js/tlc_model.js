// SPDX-License-Identifier: MIT
// TLC → フラッシュカラム：計算の部品（画面を持たない）。
//   TLC:    log k = c − n·log10(φ)、k = (1 − Rf)/Rf、φ は極性の溶媒の体積分率（Soczewiński 1969 の形）
//   カラム: 帯の始まり = S / Rf、帯の終わり = 始まり × r(w)、r(w) = R0 + R1·w（w は 試料 / シリカ の質量比）
//           体積の単位は CV。ここでは 1 CV = シリカ 1 g あたり CV_ML_PER_G mL と置く。
//           S・R0・R1 は、ロボット測定の TLC と 4〜25 g のカラムの溶出（Apache-2.0）を突き合わせて決めた（tools/fit_flash.py）。
(function (root) {
  'use strict';
  var CV_ML_PER_G = 1.4;      // 1 CV と置く体積（mL / g）。一般の見積もり
  var S = 1.43;               // 帯の始まり（CV）× Rf。4 g・8 g のカラムで 2.0〜2.1 mL/g、25 g で 1.5 mL/g
  var S_SCATTER = 1.3;        // 始まりの外れ（約 7 割がこの倍率の中）
  var R0 = 1.6, R1 = 24;      // 帯の終わり / 始まり。量を 0.4〜3.8 % で変えた実測の中央値に合わせた一次式
  var W_MAX = 0.04;           // 式を合わせた量の上限
  var SIZES = [4, 12, 25, 40, 80, 120, 220, 330];

  function clamp(x, a, b) { return x < a ? a : x > b ? b : x; }
  function rm(rf) { return Math.log10((1 - rf) / rf); }
  function rfOf(c, n, phi) { return 1 / (1 + Math.pow(10, c - n * Math.log10(phi))); }

  // 実測 1 点から比を変えた時の外れの幅（|ΔRf| の約 7 割）。r = |log2(φ/φ1)|
  function band1(pair, r) {
    var b = pair.band68 || [0.108, 0.231, 0.231];              // 検証していない組は、酢酸エチルの値の 1.3 倍
    var xs = [0, 0.75, 1.5, 2.5], ys = [0.03, b[0], b[1], Math.max(b[1], b[2] == null ? b[1] : b[2])];
    if (r >= xs[3]) return ys[3];
    for (var i = 1; i < 4; i++) if (r <= xs[i]) return ys[i - 1] + (ys[i] - ys[i - 1]) * (r - xs[i - 1]) / (xs[i] - xs[i - 1]);
    return ys[3];
  }

  // 成分 1 つの「溶媒比 → Rf」の線。meas は [{phi, rf}]（この溶媒の組・この固定相で測った物）
  function curve(pair, pairKey, comp, meas, canStruct) {
    // 原点（Rf 0.02 以下）と先端（0.98 以上）の実測も捨てない。数字としては端の値（0.02・0.98）に置き、cens に向きを残す
    //   'lo'＝原点：実際の保持はこれ以上（図の Rf は上限）。'hi'＝先端：実際の保持はこれ以下（図の Rf は下限）
    var n0 = pair.n, all = (meas || []).filter(function (m) { return m.phi > 0 && m.phi <= 1 && m.rf >= 0 && m.rf <= 1; })
      .map(function (m) { return { phi: m.phi, rf: clamp(m.rf, 0.02, 0.98), cens: m.rf <= 0.02 ? 'lo' : m.rf >= 0.98 ? 'hi' : null }; });
    var pts = all.filter(function (m) { return !m.cens; });
    var byPhi = function (a, b) { return a.phi - b.phi; };
    var los = all.filter(function (m) { return m.cens === 'lo'; }).sort(byPhi), his = all.filter(function (m) { return m.cens === 'hi'; }).sort(byPhi);
    var loTop = los.length ? los[los.length - 1] : null, hiLow = his.length ? his[0] : null, extra = null;      // 原点のうち、いちばん強い溶媒比の板。先端のうち、いちばん弱い溶媒比の板
    if (!pts.length && all.length) {
      if (loTop && hiLow && hiLow.phi > loTop.phi * 1.05) {
        // 原点の板と先端の板の両方がある（2026-11-29）：実際の線はその間を通るので、2 つの端の値を結ぶ（数字は当てにならない。cens: 'both'）
        pts = [loTop, hiLow]; extra = { cens: 'both', loose: true };
      } else {
        // 端の実測が片方だけの時：原点なら、いちばん強い溶媒比の板（そこでも動かなかった）を使う。先端なら、いちばん弱い溶媒比の板
        var p = loTop || hiLow;
        return { mode: 'one', c: rm(p.rf) + n0 * Math.log10(p.phi), n: n0, pts: [p], cens: p.cens };
      }
    } else if (pts.length === 1) {
      // 中の実測 1 点と、端の実測がある時（2026-11-29）：1 点からの線が端の実測と食い違う（原点の板で Rf 0.02 より上、先端の板で 0.98 より下になる）なら、
      //   端の値（0.02・0.98）を「これ以上は傾いている」という 2 点目として使う。食い違わない時は、中の 1 点だけを使う
      var p0 = pts[0], c0 = rm(p0.rf) + n0 * Math.log10(p0.phi), add = [];
      if (loTop && loTop.phi < p0.phi * 0.95 && rfOf(c0, n0, loTop.phi) > 0.021) add.push(loTop);
      if (hiLow && hiLow.phi > p0.phi * 1.05 && rfOf(c0, n0, hiLow.phi) < 0.979) add.push(hiLow);
      if (add.length) { pts = pts.concat(add); extra = { bound: add.map(function (m) { return { phi: m.phi, cens: m.cens }; }), loose: true }; }
    }
    if (pts.length >= 2) {
      pts = pts.slice().sort(byPhi);
      var p1 = pts[0], p2 = pts[pts.length - 1], L = Math.log10(p2.phi / p1.phi), n = n0, rev = false;
      if (Math.abs(L) > 0.1) { var ms = -(rm(p2.rf) - rm(p1.rf)) / L; rev = ms < 0; n = clamp(0.5 * ms + 0.5 * n0, 0.4, 3); }   // 測った傾きは半分だけ寄せる。rev＝極性の溶媒を増やしたのに Rf が下がっている（入れ違いの疑い）
      // 端の実測を 2 点目に使った時：傾きは、端の値に届く最小の傾き（測った傾きをそのまま。式の傾きより緩くはしない）。線は、中の実測の点を通す
      var real = pts;
      if (extra && extra.bound) { n = clamp(Math.max(ms, n0), 0.4, 3); rev = false; real = pts.filter(function (p) { return !p.cens; }); }
      var c = 0; real.forEach(function (p) { c += rm(p.rf) + n * Math.log10(p.phi); }); c /= real.length;
      var out = { mode: 'two', c: c, n: n, pts: pts, rev: rev };
      if (extra) { out.cens = extra.cens || null; out.bound = extra.bound || null; out.loose = true; }
      return out;
    }
    if (pts.length === 1) return { mode: 'one', c: rm(pts[0].rf) + n0 * Math.log10(pts[0].phi), n: n0, pts: pts };
    if (comp && comp.manualC != null) return { mode: 'manual', c: comp.manualC, n: n0, pts: [], sd: 0.3 };
    var map = pair.map;
    if (canStruct && map && comp) {
      var c0 = null;
      if (map.own) { if (comp.scoreDM != null) c0 = comp.scoreDM; }
      else if (comp.score != null) c0 = map.a + map.b * comp.score;
      if (c0 != null) return { mode: 'struct', c: c0, n: n0, pts: [], sd: map.sd68 };
    }
    return { mode: 'none' };
  }

  // その溶媒比での Rf と、約 7 割が入る幅
  function predict(pair, cv, phi) {
    if (!cv || cv.mode === 'none') return null;
    phi = clamp(phi, 0.005, 1);
    var rf = rfOf(cv.c, cv.n, phi), lo, hi;
    if (cv.mode === 'struct' || cv.mode === 'manual') { lo = rfOf(cv.c + cv.sd, cv.n, phi); hi = rfOf(cv.c - cv.sd, cv.n, phi); }
    else {
      var s;
      if (cv.mode === 'one') s = band1(pair, Math.abs(Math.log2(phi / cv.pts[0].phi)));
      else {
        var a = cv.pts[0].phi, b = cv.pts[cv.pts.length - 1].phi;
        if (phi >= a && phi <= b) s = 0.04;
        else s = Math.max(0.04, 0.8 * band1(pair, Math.abs(Math.log2(phi / (phi < a ? a : b)))));
        if (cv.loose) s = Math.max(s, 0.12);        // 端の実測（原点・先端）を点として使った線は、幅を広く取る
      }
      lo = clamp(rf - s, 0.005, 0.995); hi = clamp(rf + s, 0.005, 0.995);
    }
    return { rf: rf, lo: lo, hi: hi };
  }

  // 目標の Rf になる溶媒比
  function phiFor(cv, rf) {
    if (!cv || cv.mode === 'none') return null;
    return Math.pow(10, (cv.c - rm(rf)) / cv.n);
  }

  function widthRatio(w) { return R0 + R1 * clamp(w, 0, 0.06); }

  // 溶離の組み立て: {type:'iso', phi} か {type:'grad', phi0, phi1, len（CV）, hold（CV）}
  function phiAt(prog, v) {
    if (prog.type !== 'grad') return prog.phi;
    var t = (v - (prog.hold || 0)) / prog.len;
    return prog.phi0 + (prog.phi1 - prog.phi0) * clamp(t, 0, 1);
  }
  // 帯の端（倍率 mult）がカラムを出る体積（CV）。勾配は、組成の変化が移動相と同じ速さでカラムを進むと置いて積分する
  function elute(cv, prog, mult, vmax) {
    vmax = vmax || 60;
    if (prog.type !== 'grad') return Math.min(vmax, mult / rfOf(cv.c, cv.n, clamp(prog.phi, 0.005, 1)));
    var z = 0, v = 0, dv = 0.02;
    while (z < 1 && v < vmax) {
      var phi = clamp(phiAt(prog, v - z), 0.005, 1);
      z += dv * rfOf(cv.c, cv.n, phi) / mult;        // 1/(1+k) = Rf/mult
      v += dv;
    }
    return v;
  }

  // 成分ごとの帯（CV）と、隣どうしの判定
  //   comps: [{id, cv（curve の結果）}], w: 試料 / シリカ
  function flash(comps, prog, w) {
    var r = widthRatio(w), bands = [];
    comps.forEach(function (c) {
      if (!c.cv || c.cv.mode === 'none') return;
      var v1 = elute(c.cv, prog, S), v2 = elute(c.cv, prog, S * r);
      bands.push({ id: c.id, v1: v1, v2: v2, lo: v1 / S_SCATTER, hi: v2 * S_SCATTER, off: v2 >= 59.9 });
    });
    bands.sort(function (a, b) { return a.v1 - b.v1; });
    var pairs = [];
    for (var i = 0; i + 1 < bands.length; i++) {
      var g = bands[i + 1].v1 / bands[i].v2;       // 次の帯の始まり / 前の帯の終わり
      pairs.push({ a: bands[i].id, b: bands[i + 1].id, gap: g, verdict: g >= 1.1 ? 'ok' : g >= 0.9 ? 'edge' : 'no' });
    }
    return { bands: bands, pairs: pairs, r: r };
  }

  // 目的物の両隣と分かれる、いちばん多い量（w）。分かれない時は 0
  function maxLoad(comps, prog, targetId) {
    var best = 0;
    for (var w = 0.002; w <= W_MAX + 1e-9; w += 0.002) {
      var f = flash(comps, prog, w), ok = true;
      f.pairs.forEach(function (p) { if ((p.a === targetId || p.b === targetId) && p.verdict !== 'ok') ok = false; });
      if (ok) best = w; else break;
    }
    return best;
  }

  // 均一濃度で、目的物の Rf が 0.15〜0.40 に入る溶媒比のうち、両隣との間が開く物。
  // 間（次の帯の始まり / 前の帯の終わり）が 1.25 を超えたら、それ以上は求めず Rf 0.3 に近い方を選ぶ
  function recommend(pair, comps, targetId, w) {
    var t = comps.filter(function (c) { return c.id === targetId; })[0];
    if (!t || !t.cv || t.cv.mode === 'none') return null;
    // 実測がある時は、実測の割合から 4 倍より離れた比は勧めない（式を確かめた範囲の外）
    var best = null, lo = 0.005, hi = 1, far = false;
    if (t.cv.pts && t.cv.pts.length) { var ps = t.cv.pts.map(function (p) { return p.phi; }); lo = Math.max(lo, Math.min.apply(null, ps) / 4); hi = Math.min(hi, Math.max.apply(null, ps) * 4); }
    for (var i = 0; i <= 80; i++) {
      var phi = Math.pow(10, -2 + 2 * i / 80), rf = rfOf(t.cv.c, t.cv.n, phi);
      if (rf < 0.15 || rf > 0.40) continue;
      if (phi < lo - 1e-9 || phi > hi + 1e-9) { far = true; continue; }
      var f = flash(comps, { type: 'iso', phi: phi }, w), g = 99;
      f.pairs.forEach(function (p) { if (p.a === targetId || p.b === targetId) g = Math.min(g, p.gap); });
      var score = (g === 99 ? 1.25 : Math.min(g, 1.25)) * 2 - Math.abs(rf - 0.3);
      if (!best || score > best.score + 1e-9) best = { phi: phi, rf: rf, gap: g === 99 ? null : g, score: score };
    }
    if (!best) { var p3 = phiFor(t.cv, 0.3), pc = clamp(p3, lo, hi); best = { phi: pc, rf: rfOf(t.cv.c, t.cv.n, pc), gap: null, out: p3 > 1 || p3 < 0.005, far: far || p3 < lo || p3 > hi }; }
    return best;
  }

  // 載せる量が決まっていない時の、試料 ÷ シリカ（2.5 %）。両隣と分かれる上限が出ない時（どの量でも分かれない）にも使う
  var W_DEFAULT = 0.025;
  function gramsFor(crude, wmax) { return pickSize(crude / (wmax > 0 ? wmax : W_DEFAULT)) || SIZES[SIZES.length - 1]; }
  // 勧める条件（均一濃度）を、いまのつまみの位置によらずに決める。
  //   同じ入力なら、何度出しても同じ答えになる（「勧める割合にする」を押した後も変わらない）。fixedGrams を渡した時は、シリカの量は動かさない
  function plan(pair, comps, targetId, crude, fixedGrams) {
    // 少ない量（0.5 %）から始める：目的物の Rf が 0.3 に近い割合で分かれるなら、それを先に選ぶ（Rf を下げて流す量を増やす解より、ふつうの条件を優先する）
    //   手順は 1 回だけ：割合は少ない量（0.5 %）で決め、シリカは、その割合で隣と分かれる上限の量から決める（回して詰めると、Rf を下げて本数を増やす解へ流れるため）
    var rec = recommend(pair, comps, targetId, fixedGrams ? crude / fixedGrams : 0.005);
    if (!rec) return null;
    var wmax = maxLoad(comps, { type: 'iso', phi: rec.phi }, targetId), grams = fixedGrams || gramsFor(crude, wmax);
    return { rec: rec, grams: grams, w: crude / grams, wmax: wmax };
  }

  // 使う溶媒の量（mL）。最後の帯の終わり＋1 CV まで流すと置く。平衡化の分（eq CV、始めの組成）を足す
  function solventUse(prog, vEnd, grams, eq) {
    var cvml = CV_ML_PER_G * grams, strong = 0, total = 0, dv = 0.05;
    for (var v = 0; v < vEnd + 1; v += dv) { strong += phiAt(prog, v) * dv; total += dv; }
    var p0 = prog.type === 'grad' ? prog.phi0 : prog.phi;
    strong += p0 * (eq || 0); total += (eq || 0);
    return { total: total * cvml, strong: strong * cvml, weak: (total - strong) * cvml, cvml: cvml };
  }

  function pickSize(grams) { for (var i = 0; i < SIZES.length; i++) if (SIZES[i] >= grams) return SIZES[i]; return null; }

  var api = { CV_ML_PER_G: CV_ML_PER_G, S: S, S_SCATTER: S_SCATTER, R0: R0, R1: R1, W_MAX: W_MAX, SIZES: SIZES,
    rm: rm, rfOf: rfOf, band1: band1, curve: curve, predict: predict, phiFor: phiFor, widthRatio: widthRatio,
    phiAt: phiAt, elute: elute, flash: flash, maxLoad: maxLoad, recommend: recommend, solventUse: solventUse, pickSize: pickSize, plan: plan, gramsFor: gramsFor, W_DEFAULT: W_DEFAULT };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.TLWTlc = api;
})(typeof self !== 'undefined' ? self : this);
