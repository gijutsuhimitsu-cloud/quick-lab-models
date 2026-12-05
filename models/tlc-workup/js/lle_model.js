// SPDX-License-Identifier: MIT
// 分液：計算の部品（画面を持たない）。
//   中性の形の分配  log P(溶媒) = log P(オクタノール) + [Abraham の式(溶媒) − Abraham の式(オクタノール)]
//   pH              部位ごとの電離を、形（どの部位が電離しているか）を全部数えて出す。
//                   同じ符号の部位が近い時は、2 つ目が電離しにくい分（comp.cpl、pKa の単位）を引く。cpl が無ければ、部位ごとに独立
//   分配比          D = P × Σ（その形の割合 × 10^(−ion × (|正味の電荷| + ZW × 正と負の対の数))）   ion は溶媒ごとの「イオンの形の log P の下がり幅」。
//                   正味の電荷が 2 の形は、1 の形の 2 倍だけ（log で）有機層へ行きにくいと置く（仮の置き方）。
//                   正と負を 1 つずつもつ形（両性イオン）は、正味の電荷が 0 なので、電荷 2 つ分ではなく ZW 個分だけ下げる（下の ZW）
//   n 回の操作      抽出: 有機層へ 1 − (1 + D·R)^(−n)     洗浄: 有機層に残る (D·R/(1 + D·R))^n     R = V有機 / V水
//   水層の pH       成分の量（mmol）が分かる時は、水層の電荷の釣り合いから 1 回ごとに解く（washBalance）
(function (root) {
  'use strict';
  function abr(s, d) { return s.c + s.e * d.E + s.s * d.S + s.a * d.A + s.b * d.B + s.v * d.V; }

  // その pH での、形の一覧。p＝割合、q＝電荷をもつ部位の数、z＝正味の電荷、zp・zm＝正・負の数（常に電荷をもつ物は +1 を足す）
  var MAXS = 6;
  function pairC(cpl, a, b) { return (cpl && a.id != null && b.id != null && (cpl[a.id + '_' + b.id] || cpl[b.id + '_' + a.id])) || 0; }
  function states(comp, pH) {
    var S = (comp.pKaList || []).slice(0, MAXS), n = S.length, cpl = comp.cpl || null, perm = comp.perm ? 1 : 0, out = [], lws = [], top = -Infinity;
    for (var mask = 0; mask < (1 << n); mask++) {
      var lw = 0, zp = perm, zm = 0;
      for (var i = 0; i < n; i++) {
        if (!(mask & (1 << i))) continue;
        if (S[i].type === 'acid') { lw += pH - S[i].value; zm++; } else { lw += S[i].value - pH; zp++; }
        for (var j = 0; j < i; j++) if ((mask & (1 << j)) && S[j].type === S[i].type) lw -= pairC(cpl, S[i], S[j]);
      }
      lws.push(lw); if (lw > top) top = lw;
      out.push({ q: zp + zm, z: zp - zm, zp: zp, zm: zm });
    }
    var Z = 0; lws.forEach(function (lw) { Z += Math.pow(10, lw - top); });
    out.forEach(function (o, k) { o.p = Math.pow(10, lws[k] - top) / Z; });
    return out;
  }
  // 中性の形でいる割合（電荷をもつ部位が 1 つも無い形）
  function fNeutral(comp, pH) { return comp.perm ? 0 : states(comp, pH)[0].p; }
  // 水層にいる分子 1 つあたりの、正味の電荷の平均
  function meanCharge(comp, pH) { var z = 0; states(comp, pH).forEach(function (s) { z += s.p * s.z; }); return z; }
  // 中性の形の log P（水 → その溶媒）。構造が無い成分は、オクタノールの値のまま
  //   comp.cal = {solv, d}：その溶媒での実測 1 点に合わせた時のずれ（log の単位）。同じ溶媒の時だけ足す。
  //   中性の形にもイオンの形にも同じだけ効くので、log D はどの pH でも d だけ動く（高さを実測に合わせる）
  //   2026-11-29（レビューの指摘）：cal = {solv, F（%）, pH, R}：測った点そのものを持ち、ずれは使うたびに出し直す
  //   （あとで log P・pKa を直しても、測った点には合ったままになる）。前の版の URL の {solv, d} も読める
  function logP0(comp, solv, oct) { return !comp.abr ? comp.logP : comp.logP + abr(solv.abr, comp.abr) - abr(oct, comp.abr); }
  // 両性イオン（正と負を 1 つずつもつ形）の下がり幅：電荷 1 つ分（ion）の ZW 倍。
  //   α-アミノ酸のオクタノール／水の log D（フェニルアラニン −1.38、ロイシン −1.52、トリプトファン −1.06、グリシン −3.21、アラニン −2.85。よく引かれる値で、出典との照合はまだ）と、
  //   中性の形の log P の計算値（Crippen）の差が 2.0〜2.3 桁 → 3.3 × 0.65 ≒ 2.1。ほかの溶媒にも同じ倍率を使う（仮の置き方）
  var ZW = 0.65;
  function ionLog(comp, solv, pH) {      // log10 Σ（形の割合 × イオンの形の下がり）
    var sum = 0;
    states(comp, pH).forEach(function (s) { sum += s.p * Math.pow(10, -solv.ion * (Math.abs(s.z) + ZW * Math.min(s.zp, s.zm))); });
    return Math.log10(Math.max(sum, 1e-300));
  }
  // 1 回振った後に有機層にあった割合 F（0〜1）と、体積の比 R = V有機 / V水 から、分配比 D の対数
  function logDfromFraction(F, R) { return Math.log10(F / (1 - F) / R); }
  function calShift(comp, solv, oct) {
    var c = comp.cal;
    if (!c || !solv.id || c.solv !== solv.id) return 0;
    if (c.R > 0 && c.F > 0 && c.F < 100 && c.pH != null) return logDfromFraction(Math.min(99.5, Math.max(0.5, c.F)) / 100, c.R) - (logP0(comp, solv, oct) + ionLog(comp, solv, c.pH));
    return c.d || 0;
  }
  function logPs(comp, solv, oct) { return logP0(comp, solv, oct) + calShift(comp, solv, oct); }
  function logD(comp, solv, oct, pH) { return logPs(comp, solv, oct) + ionLog(comp, solv, pH); }
  // その pH で、両性イオンの形（正と負を両方もつ形）でいる割合
  function fZwitter(comp, pH) { var z = 0; states(comp, pH).forEach(function (s) { if (s.zp > 0 && s.zm > 0) z += s.p; }); return z; }
  // n 回の操作のあと、有機層にある割合。op: 'extract'（水層から抽出して有機層を合わせる）か 'wash'（有機層を水層で洗う）
  function inOrganic(D, R, n, op) {
    var x = D * R;
    return op === 'wash' ? Math.pow(x / (1 + x), n) : 1 - Math.pow(1 + x, -n);
  }
  function frac(comp, solv, oct, pH, o) { return inOrganic(Math.pow(10, logD(comp, solv, oct, pH)), o.R, o.n, o.op); }

  // pH 0〜14 を 0.1 刻みで調べる。keep: 'org'（目的物を有機層に残す）か 'aq'（水層へ移す）
  //   戻り値: 目的物と不純物が両方とも 95 % 以上分かれる pH の帯、いちばん良い pH、不純物ごとの帯
  function windows(target, imps, solv, oct, o) {
    var keep = o.keep || 'org', ok = [], per = imps.map(function () { return []; }), tOK = [], tArr = [], sArr = [];
    for (var i = 0; i <= 140; i++) {
      var pH = i / 10, ft = frac(target, solv, oct, pH, o), t = keep === 'org' ? ft : 1 - ft, all = t >= 0.95, sum = 0;
      tOK.push(t >= 0.95); tArr.push(t);
      imps.forEach(function (c, k) {
        var fi = frac(c, solv, oct, pH, o), s = keep === 'org' ? 1 - fi : fi;
        per[k].push(t >= 0.95 && s >= 0.95);
        if (s < 0.95) all = false;
        sum += s;
      });
      ok.push(all); sArr.push(imps.length ? sum / imps.length : 0);
    }
    // いちばん良い pH：まず目的物が残ること（95 % 以上。届かない時は、いちばん多く残る所から 2 % 以内）。
    //   その中で、ほかの成分が平均でいちばん多く移る所。次に、目的物がいちばん多く残る所。同じなら pH 7 に近い所。
    //   （動かせない成分が 1 つあるだけで、目的物を失う pH を選ぶことがないように、目的物を先に見る）
    //   2026-11-30（実務者の 5 回目）：pKa・log P の外れ（規則の pKa で中央値 0.3、log D で 0.2〜0.7）に耐えるように、
    //   その pH の前後 0.5 の 3 点のうち悪い方の値で比べる（前は 95 % の境目ぎりぎりの pH を勧めることがあった）
    var tMax = Math.max.apply(null, tArr), thr = tMax >= 0.95 ? 0.95 : tMax - 0.02, best = null;
    var lo3 = function (a, j) { return Math.min(a[Math.max(0, j - 5)], a[j], a[Math.min(140, j + 5)]); };
    for (var j = 0; j <= 140; j++) {
      if (tArr[j] < thr - 1e-12) continue;
      var sc = Math.round(lo3(sArr, j) * 200) / 200, tr = Math.round(lo3(tArr, j) * 500) / 500, d7 = Math.abs(j / 10 - 7);
      if (!best || sc > best.score + 1e-9 || (Math.abs(sc - best.score) <= 1e-9 && (tr > best.tr + 1e-9 || (Math.abs(tr - best.tr) <= 1e-9 && d7 < best.d7 - 1e-9)))) best = { pH: j / 10, score: sc, tr: tr, d7: d7, t: tArr[j], tMax: tMax };
    }
    function ranges(a) {
      var out = [], s = null;
      for (var i = 0; i <= 140; i++) { if (a[i] && s == null) s = i; if ((!a[i] || i === 140) && s != null) { out.push([s / 10, (a[i] ? i : i - 1) / 10]); s = null; } }
      return out;
    }
    return { all: ranges(ok), target: ranges(tOK), per: per.map(ranges), best: best };
  }

  // 層の密度と上下。cos: {vol（全体に対する体積の割合 0〜0.6）, rho, logP（水 → 溶媒）}。体積は足し算で近似する
  function layers(solv, aqRho, R, cos) {
    var Vo = R, Va = 1, vc = 0, co = 0, ca = 0, kf = 0;
    if (cos && cos.vol > 0) {
      vc = cos.vol / (1 - cos.vol) * (Vo + Va);
      var K = Math.pow(10, cos.logP);
      kf = K * Vo / (K * Vo + Va);            // 混ざる溶媒のうち有機層へ行く割合（最初の 1 回）
      co = vc * kf; ca = vc * (1 - kf);
    }
    var rhoO = (Vo * solv.rho + co * (cos ? cos.rho : 0)) / (Vo + co), rhoA = (Va * aqRho + ca * (cos ? cos.rho : 0)) / (Va + ca);
    return { rhoO: rhoO, rhoA: rhoA, orgOnTop: rhoO < rhoA, diff: Math.abs(rhoO - rhoA), cosToOrg: kf, volO: Vo + co, volA: Va + ca };
  }
  // 有機層を水で n 回洗ったあと、混ざる溶媒が有機層に残る割合
  // 有機溶媒が水に溶ける量（水 100 mL に溶ける g。20〜25 °C の、よく引かれる代表値。**出典との照合はまだ**）。
  //   洗うたびに新しい水層が溶媒で飽和すると置いた上限の見積もり。食塩水では溶ける量が減る（入れていない）。水が有機層へ溶ける分も入れていない
  var SOL_IN_WATER = { etoac: 8.3, dcm: 1.3, chcl3: 0.8, mtbe: 4.2, et2o: 6.9, hexane: 0.001, toluene: 0.05 };
  // 戻り値：{g100（水 100 mL に溶ける g）, ml（水層の合計 vaTotal mL に溶ける有機溶媒の mL。有機層の量 voTotal を超えない）, frac（voTotal に対する割合）}。表に無い溶媒は null
  function solventLoss(solvId, rho, voTotal, vaTotal) {
    var g = SOL_IN_WATER[solvId];
    if (g == null || !(rho > 0) || !(voTotal > 0) || !(vaTotal > 0)) return null;
    var ml = Math.min(voTotal, g / rho * vaTotal / 100);
    return { g100: g, ml: ml, frac: ml / voTotal };
  }
  function cosolventLeft(logP, R, n) { var x = Math.pow(10, logP) * R; return Math.pow(x / (1 + x), n); }

  // 有機層（体積 vo）を、水層で順に洗う。steps: [{pH, va（1 回の水層の体積）, n（回数）}, ...]
  //   戻り値（どれも、最初に有機層にあった量を 1 とする割合）:
  //     before[k] その段に入る時に有機層にある分、stepFr[k] その段で有機層に残る割合（入った分に対して）、
  //     toAq[k] その段の水層へ移る分、left 最後に有機層に残る分
  function sequence(comp, solv, oct, steps, vo) {
    //   逆抽出（steps[k].back = {pH, vo, n}）：その段の水層（合わせた体積 va × n）の pH を変え、新しい有機溶媒 vo で n 回抽出し直す。
    //     backOrg[k] 抽出し直した有機層へ来る分、backAq[k] 水層に残る分（どちらも最初の量に対して。逆抽出の無い段は null）。
    //     pH を変えるのに足す酸・塩基の体積は入れていない
    var cum = 1, before = [], stepFr = [], toAq = [], backOrg = [], backAq = [];
    steps.forEach(function (s) {
      var fr = frac(comp, solv, oct, s.pH, { R: vo / s.va, n: s.n, op: 'wash' }), aq = cum * (1 - fr);
      before.push(cum); stepFr.push(fr); toAq.push(aq); cum *= fr;
      if (s.back && s.back.vo > 0 && s.back.n >= 1) {
        var fb = frac(comp, solv, oct, s.back.pH, { R: s.back.vo / (s.va * s.n), n: s.back.n, op: 'extract' });
        backOrg.push(aq * fb); backAq.push(aq * (1 - fb));
      } else { backOrg.push(null); backAq.push(null); }
    });
    return { before: before, stepFr: stepFr, toAq: toAq, left: cum, backOrg: backOrg, backAq: backAq };
  }
  // その pH の水層で、成分 1 mol が使う酸・塩基の量（mol）。
  //   kind 'acid'：水層が酸。塩基の部位が H+ を受け取る分。kind 'base'：水層が塩基。酸の部位が H+ を出す分
  //   正味で数える（2026-11-29）：分子の中で酸の部位から塩基の部位へ H+ が移っただけの形（両性イオン）は、水層の酸・塩基を使わない
  function equivalents(comp, pH, kind) {
    var e = 0, perm = comp.perm ? 1 : 0;
    states(comp, pH).forEach(function (s) { var net = s.zp - perm - s.zm; e += s.p * Math.max(0, kind === 'acid' ? net : -net); });
    return e;
  }

  // ---- 水層の pH を、電荷の釣り合いで解く ----
  // aq＝水層の中身（mol/L）：na・cl（強い塩基・強い酸の対イオン）、cT（炭酸の全濃度。pKa 6.35・10.33）、nT（アンモニアの全濃度。pKa 9.25）。
  //   例：1 M 塩酸 {cl: 1}、1 M NaOH {na: 1}、飽和 NaHCO₃ 水 {na: 1, cT: 1}、飽和 NH₄Cl 水 {cl: 5, nT: 5}、水 {}。活量の補正はしない
  //   CO2MAX＝水に溶けていられる CO₂ の上限（mol/L）。1 気圧の CO₂ と釣り合う濃度（25 °C で約 0.033。代表値）
  var KW = 1e-14, KC1 = Math.pow(10, -6.352), KC2 = Math.pow(10, -10.329), KN = Math.pow(10, -9.245), CO2MAX = 0.033;
  function aqCharge(aq, pH) {          // 水層の中身だけの正味の電荷（mol/L）。0 になる pH が、その液だけの pH
    var h = Math.pow(10, -pH), c = h - KW / h + (aq.na || 0) - (aq.cl || 0);
    if (aq.nT) c += aq.nT * h / (h + KN);
    // wa＝弱い酸（多価でもよい）：[{c（mol/L）, pK: [pKa1, pKa2, …]}]。例：クエン酸 {c: 0.52, pK: [3.13, 4.76, 6.40]}
    if (aq.wa) aq.wa.forEach(function (a) { var t = 1, s = 1, m = 0; a.pK.forEach(function (pk, k) { t *= Math.pow(10, -pk) / h; s += t; m += (k + 1) * t; }); c -= a.c * m / s; });
    if (aq.cT) {
      // 炭酸：酸が入って溶けた CO₂ が CO2MAX を超える分は、気体になって抜けると置く（分液ロートのガス抜き）。
      //   抜けた後は、溶けた CO₂ が CO2MAX のままの式になる（境目でつながる）。これが無いと、重曹が酸を中和しきる所が出ない
      var d = h * h + KC1 * h + KC1 * KC2;
      if (aq.cT * h * h / d > CO2MAX) c -= CO2MAX * (KC1 / h + 2 * KC1 * KC2 / (h * h));
      else c -= aq.cT * (KC1 * h + 2 * KC1 * KC2) / d;
    }
    return c;
  }
  // 1 回振った時の pH と、成分ごとの有機層の割合。items: [{comp, mmol（系にある量。分からなければ null）}]、vo・va は mL
  //   成分のイオンは、水層にいる分だけを電荷の釣り合いに入れる（有機層へ行ったイオンの対イオンは数えない）
  //   常に電荷をもつ物（第四級アンモニウム）の +1 は、対の陰イオン（Br⁻ など、強い酸の陰イオンと置く）が一緒にいるので、釣り合いには入れない
  // ---- 塩の相手（塩酸・ナトリウムなど）の量を、電荷の釣り合いに入れる（2026-11-30、第 14 版）----
  // comp.ctr＝分子 1 つあたりの相手（chem.js が、塩の形の SMILES から作る）：
  //   z   強い酸の陰イオン・金属の陽イオンの電荷の合計（塩酸塩 1 つで −1、ナトリウム塩 1 つで +1）
  //   wa  弱い酸の相手 [{n（分子 1 つあたりの数）, pK: [pKa1, …]}]（酢酸・クエン酸・硫酸の 2 段目など）
  //   nT  アンモニアの数（アンモニウム塩）
  // 置き方：
  //   - 相手は、最初に振った時に、全部が水層へ移る（弱い酸の相手が有機層へ分配する分は入れていない）。
  //   - ただし、成分のイオンの形が有機層にいる分は、反対の符号の相手を同じ数だけ連れている（イオン対）と置き、その相手は水層の釣り合いから外す。
  //     これを入れないと、脂溶性の高いアミンの塩酸塩で、Cl⁻ だけが水層に残った形になり、pH が低く出すぎる。
  //     連れて行く数は、相手の数まで（相手の無い成分・相手を使い切った成分は、前と同じ式）。
  //   - 洗う操作では、水層へ移った相手は、その水層と一緒に除かれる。次に振る時は、有機層のイオン対が連れている分だけが残る。
  //     抽出の操作（成分が水層にいる）では、相手は水層に残り続ける。
  function waDeprot(pK, h) { var t = 1, s = 1, m = 0; pK.forEach(function (pk, k) { t *= Math.pow(10, -pk) / h; s += t; m += (k + 1) * t; }); return m / s; }
  function ctrOf(comp, mmol) {            // その量（mmol）の成分が持つ相手の量。相手が無ければ null
    var t = comp && comp.ctr;
    if (!t || !(mmol > 0) || !(t.z || t.nT || (t.wa && t.wa.length))) return null;
    return { q: (t.z || 0) * mmol, nT: (t.nT || 0) * mmol, wa: (t.wa || []).map(function (a) { return { mmol: a.n * mmol, pK: a.pK }; }) };
  }
  // 相手の量（mmol）が、その pH の水層で持つ電荷（mmol）。q は強い酸・金属の分（pH によらない）
  function poolCharge(p, pH) {
    if (!p) return 0;
    var h = Math.pow(10, -pH), x = p.q || 0;
    if (p.nT) x += p.nT * h / (h + KN);
    (p.wa || []).forEach(function (a) { x -= a.mmol * waDeprot(a.pK, h); });
    return x;
  }
  // 分子 1 つあたりの相手（comp.ctr）が、その pH で持つ電荷。量の照合（水層の酸・塩基が足りるか）に使う
  function ctrPerMol(ctr, pH) { return ctr ? poolCharge({ q: ctr.z || 0, nT: ctr.nT || 0, wa: (ctr.wa || []).map(function (a) { return { mmol: a.n, pK: a.pK }; }) }, pH) : 0; }
  // 相手の数（parts[k].n）を手で直した後に、z・wa・nT・式量を出し直す（第 15 版）。parts[k] = {name, n, eff（chem.js の COUNTER の 3 つ目）, dm（1 つ増えた時の式量の増え）}、
  //   z0＝相手によらない分（第四級の対の陰イオンの分）、mw0＝相手を除いた式量
  function ctrApply(t) {
    if (!t || !t.parts || t.mw0 == null) return t;
    var z = t.z0 || 0, nT = 0, wa = [], mw = t.mw0;
    t.parts.forEach(function (p) {
      var e = p.eff, n = p.n > 0 ? p.n : 0;
      if (typeof e === 'number') z += e * n; else if (e && e.wa) { if (n > 0) wa.push({ n: n, pK: e.wa }); } else if (e && e.nT) nT += e.nT * n;
      mw += (p.dm || 0) * n;
    });
    t.z = +z.toFixed(4); t.nT = +nT.toFixed(4); t.wa = wa; t.mwIn = +mw.toFixed(2);
    return t;
  }
  // 成分に付かない酸・塩基（反応から持ち込む分。mmol）を、水層の中身（mol/L）に足す（第 15 版）。add = {na, cl, cT, nT, wa: [{mmol, pK}]}（どれも mmol）
  function mixAq(aq, add, va) {
    if (!add || !aq) return aq;
    return { na: (aq.na || 0) + (add.na || 0) / va, cl: (aq.cl || 0) + (add.cl || 0) / va, cT: (aq.cT || 0) + (add.cT || 0) / va, nT: (aq.nT || 0) + (add.nT || 0) / va,
      wa: (aq.wa || []).concat((add.wa || []).map(function (a) { return { c: a.mmol / va, pK: a.pK }; })) };
  }
  // その分が、その pH の水層（va mL）で持つ電荷（mmol）。正なら、その pH にするのに酸が要る
  function addCharge(add, pH, va) { var h = Math.pow(10, -pH); return add ? (aqCharge(mixAq({}, add, va), pH) - (h - KW / h)) * va : 0; }
  // 有機層にいる分の、分子 1 つあたりの正味の電荷（常に電荷をもつ分を除く）
  function orgCharge(comp, solv, pH) {
    var perm = comp.perm ? 1 : 0, sw = 0, sz = 0;
    states(comp, pH).forEach(function (s) { var w = s.p * Math.pow(10, -solv.ion * (Math.abs(s.z) + ZW * Math.min(s.zp, s.zm))); sw += w; sz += w * (s.z - perm); });
    return sw > 0 ? sz / sw : 0;
  }
  // 有機層のイオン対が連れて行く相手の電荷（mmol。相手と反対の符号で返す）。aqF＝成分が水層にいる割合
  function dragOf(it, solv, pH, aqF) {
    var q = it.ctr ? it.ctr.q : 0;
    if (!q || !solv) return 0;
    var d = it.mmol * (1 - aqF) * orgCharge(it.comp, solv, pH);
    return q * d < 0 ? (d > 0 ? Math.min(d, -q) : Math.max(d, -q)) : 0;
  }
  function contact(items, solv, oct, aq, vo, va) {
    var R = vo / va;
    function f(pH) {
      var c = aqCharge(aq, pH);
      items.forEach(function (it) {
        if (!(it.mmol > 0)) return;
        var D = Math.pow(10, logD(it.comp, solv, oct, pH)), aqF = 1 / (1 + D * R);
        c += it.mmol * aqF / va * (meanCharge(it.comp, pH) - (it.comp.perm ? 1 : 0));       // mmol/mL = mol/L
        if (it.ctr) c += (poolCharge(it.ctr, pH) + dragOf(it, solv, pH, aqF)) / va;
      });
      return c;
    }
    var lo = -2, hi = 16;
    for (var k = 0; k < 60; k++) { var mid = (lo + hi) / 2; if (f(mid) > 0) lo = mid; else hi = mid; }
    var pH = (lo + hi) / 2;
    var org = items.map(function (it) { var x = Math.pow(10, logD(it.comp, solv, oct, pH)) * R; return x / (1 + x); });
    // 振った後の相手の行き先：org＝有機層のイオン対が連れている分、aq＝水層にある分
    var ctr = items.map(function (it, i) {
      if (!it.ctr || !(it.mmol > 0)) return null;
      var dr = dragOf(it, solv, pH, 1 - org[i]);
      return { org: dr ? { q: -dr, nT: 0, wa: [] } : null, aq: { q: it.ctr.q + dr, nT: it.ctr.nT, wa: it.ctr.wa } };
    });
    return { pH: pH, org: org, ctr: ctr };
  }
  function withCtr(items) { return items.map(function (it) { return { comp: it.comp, mmol: it.mmol, ctr: it.ctr !== undefined ? it.ctr : ctrOf(it.comp, it.mmol) }; }); }
  function addPool(sum, p) { if (!p) return; sum.q += p.q || 0; sum.nT += p.nT || 0; (p.wa || []).forEach(function (a) { if (a.mmol > 0) sum.wa.push({ mmol: a.mmol, pK: a.pK }); }); }
  // 有機層（vo）を、同じ水層（va）で n 回洗う。aq が null の時は、pH は fixedPH に保たれると置く（前と同じ計算）。
  //   戻り値: fr[i]＝n 回のあと有機層に残る割合、pHs＝1 回ごとの水層の pH、
  //           ctr[i]＝n 回のあと有機層に残っている相手（次の段へ渡す）、aqCtr＝この段の水層（n 回ぶん）へ移った相手の合計
  //   items[i].ctr を渡さなければ、comp.ctr と量から作る（最初の段）。null を渡すと、相手なし
  //   add＝成分に付かない酸・塩基（mmol）。1 回目の水層に全部入り、その水層と一緒に除かれると置く
  function washBalance(items, solv, oct, aq, fixedPH, vo, va, n, add) {
    var fr = items.map(function () { return 1; }), pHs = [], cur = withCtr(items), aqCtr = { q: 0, nT: 0, wa: [] };
    for (var r = 0; r < n; r++) {
      var c = aq ? contact(cur, solv, oct, r === 0 ? mixAq(aq, add, va) : aq, vo, va) : { pH: fixedPH, org: cur.map(function (it) { var x = Math.pow(10, logD(it.comp, solv, oct, fixedPH)) * vo / va; return x / (1 + x); }) };
      pHs.push(c.pH);
      c.org.forEach(function (o, i) {
        fr[i] *= o; if (cur[i].mmol > 0) cur[i].mmol *= o;
        // pH を保つと置いた段（aq が無い）でも、相手はこの水層で除かれると置く
        if (cur[i].ctr) { addPool(aqCtr, c.ctr && c.ctr[i] ? c.ctr[i].aq : cur[i].ctr); cur[i].ctr = c.ctr && c.ctr[i] ? c.ctr[i].org : null; }
      });
    }
    return { fr: fr, pHs: pHs, ctr: cur.map(function (it) { return it.ctr || null; }), aqCtr: aqCtr };
  }
  // 水層（va）から、新しい有機溶媒（1 回 vo）で n 回抽出する。水層の中身 aq が分かり、成分の量が分かる時は、1 回ごとに水層の pH を解く
  //   （成分が有機層へ抜けると、水層の pH が動く）。aq が null の時は、pH は fixedPH に保たれると置く。
  //   戻り値: fr[i]＝n 回のあと有機層（合わせた物）にある割合、pHs＝1 回ごとの水層の pH
  //   add＝成分に付かない酸・塩基（mmol）。水層に残り続ける
  function extractBalance(items, solv, oct, aq, fixedPH, vo, va, n, add) {
    var left = items.map(function () { return 1; }), pHs = [], cur = withCtr(items); aq = mixAq(aq, add, va);
    for (var r = 0; r < n; r++) {
      var c = aq ? contact(cur, solv, oct, aq, vo, va) : { pH: fixedPH, org: cur.map(function (it) { var x = Math.pow(10, logD(it.comp, solv, oct, fixedPH)) * vo / va; return x / (1 + x); }) };
      pHs.push(c.pH);
      c.org.forEach(function (o, i) { left[i] *= 1 - o; if (cur[i].mmol > 0) cur[i].mmol *= 1 - o; if (cur[i].ctr && c.ctr && c.ctr[i]) cur[i].ctr = c.ctr[i].aq; });
    }
    return { fr: left.map(function (x) { return 1 - x; }), pHs: pHs };
  }
  // 段を重ねる（成分をまとめて）。steps: [{pH, va, n, aq（水層の中身。null なら pH を保つ）, back}]、mmols[i]＝最初に有機層にある量（null 可）
  //   戻り値: per[i]＝成分ごとの {before, stepFr, toAq, left, backOrg, backAq}（sequence と同じ意味）、pHs[k]＝その段の 1 回ごとの pH
  //   add＝成分に付かない酸・塩基（mmol）。最初の段の 1 回目の水層に入る
  function sequenceAll(comps, mmols, solv, oct, steps, vo, add) {
    var per = comps.map(function () { return { before: [], stepFr: [], toAq: [], backOrg: [], backAq: [], left: 1 }; }), cum = comps.map(function () { return 1; }), pHs = [], carry = null, aqCtr = [], back = [];
    steps.forEach(function (s, k) {
      // 塩の相手：最初の段は comp.ctr から作り、次の段からは、前の段のあと有機層に残った分を渡す
      var items = comps.map(function (c, i) { var it = { comp: c, mmol: mmols[i] > 0 ? mmols[i] * cum[i] : null }; if (carry) it.ctr = carry[i]; return it; });
      var w = washBalance(items, solv, oct, s.aq || null, s.pH, vo, s.va, s.n, k === 0 ? add : null);
      pHs.push(w.pHs); carry = w.ctr; aqCtr.push(w.aqCtr);
      var aqvs = comps.map(function (c, i) { var fr = w.fr[i], aqv = cum[i] * (1 - fr), p = per[i]; p.before.push(cum[i]); p.stepFr.push(fr); p.toAq.push(aqv); cum[i] *= fr; return aqv; });
      // 逆抽出（2026-11-30、実務者の 5 回目）：水層の中身が分かる段（試薬のボタン）は、量の釣り合いで解く（backRun）。
      //   前は、入れた pH に保たれると置いていた（アミンを pH 9 で取り出すと 99 % と出たが、塩基を足して pH 9 にしただけでは、
      //   遊離のアミンが有機層へ抜けるたびに pH が下がり、約 4 % しか移らない）
      var bin = null, b = null;
      if (s.back && s.back.vo > 0 && s.back.n >= 1) {
        bin = backInput(comps, mmols, aqvs, s, k === 0 ? add : null, w.aqCtr);
        b = backRun(bin, s.back.pH, solv, oct, s.back.vo, s.back.n);
      }
      back.push(bin ? { input: bin, pHs: b.pHs, need: b.need, balanced: b.balanced } : null);
      comps.forEach(function (c, i) {
        var p = per[i];
        if (b) { p.backOrg.push(aqvs[i] * b.fr[i]); p.backAq.push(aqvs[i] * (1 - b.fr[i])); } else { p.backOrg.push(null); p.backAq.push(null); }
      });
    });
    per.forEach(function (p, i) { p.left = cum[i]; });
    return { per: per, pHs: pHs, aqCtr: aqCtr, back: back };      // aqCtr[k]＝その段の水層へ移った、塩の相手の合計。back[k]＝逆抽出の pH の動きと、合わせるのに要る酸・塩基
  }
  // ---- 逆抽出：段の水層（va × n を合わせた物）の pH を変えて、新しい有機溶媒で抽出し直す ----
  // 置き方：水層に強い酸（塩酸）か強い塩基（NaOH）を足して、抽出の前に、入れた pH にする（足す量 need は、その時の電荷の釣り合いから出す）。
  //   そのあと 1 回ごとに、水層の電荷の釣り合いから pH を解く（成分が有機層へ抜けると、水層の pH が動く）。足す酸・塩基の体積は入れていない。
  //   水層の中身が分からない段（pH を自分で入れた段）と、成分の量が無い時は、pH は入れた値に保たれる（前と同じ）。
  // backInput：その段の水層の中身。comps・mmols（最初の量）・aqvs（その段の水層へ移った割合）・s（段）・add（持ち込んだ酸・塩基）・pool（塩の相手）
  function backInput(comps, mmols, aqvs, s, add, pool) {
    var V = s.va * s.n, aq = null;
    if (s.aq) {
      aq = mixAq(s.aq, add, V);
      aq = { na: aq.na || 0, cl: aq.cl || 0, cT: aq.cT || 0, nT: aq.nT || 0, wa: aq.wa || [] };
      if (pool) {
        aq = { na: aq.na + Math.max(0, pool.q || 0) / V, cl: aq.cl + Math.max(0, -(pool.q || 0)) / V, cT: aq.cT, nT: aq.nT + (pool.nT || 0) / V,
          wa: aq.wa.concat((pool.wa || []).filter(function (a) { return a.mmol > 0; }).map(function (a) { return { c: a.mmol / V, pK: a.pK }; })) };
      }
    }
    return { comps: comps, mm: comps.map(function (c, i) { return mmols[i] > 0 ? mmols[i] * aqvs[i] : null; }), aq: aq, V: V };
  }
  // backRun：その pH にしてから、有機溶媒 vo で n 回抽出する。戻り値 {fr[i]（水層にあった分のうち、有機層へ移った割合）, pHs, need（mmol。正なら酸、負なら塩基を足す）, balanced}
  function backRun(bin, pH, solv, oct, vo, n) {
    var known = bin.aq && bin.mm.some(function (m) { return m > 0; });
    if (!known) {
      var need0 = null;
      if (bin.aq) need0 = aqCharge(bin.aq, pH) * bin.V;
      return { fr: bin.comps.map(function (c) { return frac(c, solv, oct, pH, { R: vo / bin.V, n: n, op: 'extract' }); }), pHs: [pH], need: need0, balanced: false };
    }
    var c0 = aqCharge(bin.aq, pH);
    bin.comps.forEach(function (c, i) { if (bin.mm[i] > 0) c0 += bin.mm[i] / bin.V * (meanCharge(c, pH) - (c.perm ? 1 : 0)); });
    var aq = { na: (bin.aq.na || 0) + Math.max(0, -c0), cl: (bin.aq.cl || 0) + Math.max(0, c0), cT: bin.aq.cT || 0, nT: bin.aq.nT || 0, wa: bin.aq.wa || [] };
    var items = bin.comps.map(function (c, i) { return { comp: c, mmol: bin.mm[i], ctr: null }; }), left = items.map(function () { return 1; }), pHs = [];
    for (var r = 0; r < n; r++) {
      var ct = contact(items, solv, oct, aq, vo, bin.V);
      pHs.push(ct.pH);
      ct.org.forEach(function (o, i) { left[i] *= 1 - o; if (items[i].mmol > 0) items[i].mmol *= 1 - o; });
    }
    return { fr: left.map(function (x) { return 1 - x; }), pHs: pHs, need: c0 * bin.V, balanced: true };
  }
  // 水層の酸・塩基が足りるか。items: [{mmol（最初に有機層にある量）, toAq（その段の水層へ移る割合）, eq（equivalents の値）}]
  //   need = Σ mmol·toAq·eq（水層へ移って電離する分）＋ extra（塩の相手が使う分。相手が酸・塩基を持ち込む時は負）、have = 濃度（mmol/mL）× 1 回の体積 × 回数
  function capacity(items, conc, va, n, extra) {
    var need = extra || 0;
    items.forEach(function (x) { need += x.mmol * x.toAq * x.eq; });
    need = Math.max(0, need);
    var have = conc * va * n;
    return { need: need, have: have, ratio: have > 0 ? need / have : Infinity, verdict: need > have ? 'no' : need > 0.5 * have ? 'edge' : 'ok' };
  }

  var api = { abr: abr, fNeutral: fNeutral, logPs: logPs, logD: logD, inOrganic: inOrganic, frac: frac, windows: windows, layers: layers, cosolventLeft: cosolventLeft, solventLoss: solventLoss, SOL_IN_WATER: SOL_IN_WATER, sequence: sequence, equivalents: equivalents, capacity: capacity, logDfromFraction: logDfromFraction,
    states: states, meanCharge: meanCharge, aqCharge: aqCharge, contact: contact, washBalance: washBalance, sequenceAll: sequenceAll,
    ZW: ZW, ionLog: ionLog, logP0: logP0, calShift: calShift, fZwitter: fZwitter, extractBalance: extractBalance,
    ctrOf: ctrOf, poolCharge: poolCharge, ctrPerMol: ctrPerMol, orgCharge: orgCharge, ctrApply: ctrApply, mixAq: mixAq, addCharge: addCharge, backInput: backInput, backRun: backRun };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.TLWLle = api;
})(typeof self !== 'undefined' ? self : this);
