// SPDX-License-Identifier: MIT
// Copyright (c) 2026 技術の秘密 (gijutsu-himitsu.com)。ライセンス文はリポジトリの直下の LICENSE。
// IR の「ピークの並び」のモデル（peak_v3、ピークの出発点つき）の推論（純 JS、Float32Array）。入力は irgraph.js のグラフ。
// 式は、学習側（Python、ピークの出発点つき、単分子の調和振動の出力）と同じ。突き合わせは tests/check.cjs。
//
//   var M = IrPeak.load(json);            // ir_peak_f16.json（学習側が書き出す。float16 を base64）
//   var p = IrPeak.peaks(M, graph);       // { nu, amp: Float32Array(P), ownA, ownB: Int32Array(P), isH: Uint8Array(P), nb, nh }
//   ピークは結合ごとに 3 本（結合の並び順）、続けて水素の付いた原子ごとに 3 本（原子の番号順）。ownA === ownB なら原子のピーク。
//   位置 ν = 400 + 3700·sigmoid(logit(出発点) + u)、強さ A = softplus(v)（km/mol）。幅と条件の補正は ir_peak_conditions.js。
//
// 土台：原子の埋め込み（8 特徴の和）→ GIN-E 残差 L 層（SiLU、LayerNorm）→ LN。
// 頭：結合 [h_a + h_b, h_a * h_b, 結合の埋め込み] → MLP → (u, v, w)×3、水素の付いた原子 [h_i, 水素の数の埋め込み] → MLP → (u, v, w)×3。
// 出発点：結合の種類と両端の元素の表（累積二重結合・S=O は場合分け）、水素の付いた原子は元素と C の混成（irpeak.py の anchors()）。
(function (root) {
  'use strict';

  function b64Bytes(b64) {
    if (typeof atob === 'function') {
      var str = atob(b64), n = str.length, bytes = new Uint8Array(n);
      for (var i = 0; i < n; i++) bytes[i] = str.charCodeAt(i);
      return bytes;
    }
    return new Uint8Array(Buffer.from(b64, 'base64'));
  }

  function f16ToF32(u16) {
    var out = new Float32Array(u16.length);
    for (var i = 0; i < u16.length; i++) {
      var h = u16[i], s = (h & 0x8000) ? -1 : 1, e = (h >> 10) & 0x1f, f = h & 0x3ff;
      if (e === 0) out[i] = s * f * Math.pow(2, -24);
      else if (e === 31) out[i] = f ? NaN : s * Infinity;
      else out[i] = s * (1 + f / 1024) * Math.pow(2, e - 15);
    }
    return out;
  }

  function decode(t) {
    var b = b64Bytes(t.f16 || t.f32);
    var buf = b.buffer.slice(b.byteOffset, b.byteOffset + b.byteLength);
    return t.f16 ? f16ToF32(new Uint16Array(buf)) : new Float32Array(buf);
  }

  function softplus(x) { return x > 20 ? x : Math.log1p(Math.exp(x)); }
  function silu(x) { return x / (1 + Math.exp(-x)); }
  function sigmoid(x) { return 1 / (1 + Math.exp(-x)); }

  function load(js) {
    if (js.format !== 'irpeak-f16-v1') throw new Error('irpeak: 形式が違う ' + js.format);
    var T = {};
    Object.keys(js.tensors).forEach(function (k) { T[k] = { shape: js.tensors[k].shape, data: decode(js.tensors[k]) }; });
    return { d: js.d, L: js.L, PB: js.n_bond_peaks, PH: js.n_h_peaks, mode: js.mode, nu0: js.nu0, span: js.nu_span,
             EL: js.el, hKeys: js.h_anchor_keys, meta: js.meta, T: T };
  }

  // y(n×out) = x(n×in) W^T + b   （W は PyTorch の (out, in)）
  function linear(x, n, inD, W, b, outD) {
    var y = new Float32Array(n * outD);
    for (var i = 0; i < n; i++) {
      var xo = i * inD, yo = i * outD;
      for (var o = 0; o < outD; o++) {
        var s = b ? b[o] : 0, wo = o * inD;
        for (var k = 0; k < inD; k++) s += x[xo + k] * W[wo + k];
        y[yo + o] = s;
      }
    }
    return y;
  }

  function layerNorm(x, n, d, g, b) {
    var y = new Float32Array(n * d);
    for (var i = 0; i < n; i++) {
      var o = i * d, mu = 0, v = 0, k;
      for (k = 0; k < d; k++) mu += x[o + k];
      mu /= d;
      for (k = 0; k < d; k++) { var t = x[o + k] - mu; v += t * t; }
      var inv = 1 / Math.sqrt(v / d + 1e-5);
      for (k = 0; k < d; k++) y[o + k] = (x[o + k] - mu) * inv * g[k] + b[k];
    }
    return y;
  }

  function encode(M, g) {
    var d = M.d, n = g.n, T = M.T, i, k, l, j;
    var h = new Float32Array(n * d);
    for (i = 0; i < n; i++) {
      for (k = 0; k < 8; k++) {
        var E = T['atom_emb.' + k + '.weight'].data, row = g.atom[i * 8 + k] * d;
        for (j = 0; j < d; j++) h[i * d + j] += E[row + j];
      }
    }
    var nb = g.nb, e = new Float32Array(d);
    for (l = 0; l < M.L; l++) {
      var agg = new Float32Array(n * d);
      for (var q = 0; q < nb; q++) {
        for (j = 0; j < d; j++) e[j] = 0;
        for (k = 0; k < 3; k++) {
          var BE = T['bond_emb.' + l + '.' + k + '.weight'].data, br = g.bond[q * 3 + k] * d;
          for (j = 0; j < d; j++) e[j] += BE[br + j];
        }
        var A = g.a[q], Bn = g.b[q];
        for (j = 0; j < d; j++) {
          agg[Bn * d + j] += silu(h[A * d + j] + e[j]);   // a → b
          agg[A * d + j] += silu(h[Bn * d + j] + e[j]);   // b → a
        }
      }
      var x = new Float32Array(n * d);
      for (i = 0; i < n * d; i++) x[i] = h[i] + agg[i];
      x = layerNorm(x, n, d, T['ln.' + l + '.weight'].data, T['ln.' + l + '.bias'].data);
      x = linear(x, n, d, T['w1.' + l + '.weight'].data, T['w1.' + l + '.bias'].data, d);
      for (i = 0; i < n * d; i++) x[i] = silu(x[i]);
      x = linear(x, n, d, T['w2.' + l + '.weight'].data, T['w2.' + l + '.bias'].data, d);
      for (i = 0; i < n * d; i++) h[i] += x[i];
    }
    return layerNorm(h, n, d, T['lnf.weight'].data, T['lnf.bias'].data);
  }

  // PeakHead の MLP：Linear → SiLU → Linear → SiLU → Linear（nn.Sequential の 0・2・4 番）
  function headMlp(M, prefix, z, n, din) {
    var T = M.T, hid = T[prefix + 'mlp.0.bias'].data.length, out = T[prefix + 'mlp.4.bias'].data.length, i;
    var y = linear(z, n, din, T[prefix + 'mlp.0.weight'].data, T[prefix + 'mlp.0.bias'].data, hid);
    for (i = 0; i < y.length; i++) y[i] = silu(y[i]);
    y = linear(y, n, hid, T[prefix + 'mlp.2.weight'].data, T[prefix + 'mlp.2.bias'].data, hid);
    for (i = 0; i < y.length; i++) y[i] = silu(y[i]);
    return linear(y, n, hid, T[prefix + 'mlp.4.weight'].data, T[prefix + 'mlp.4.bias'].data, out);
  }

  // 出発点（logit の空間）。irpeak.py の anchors() と同じ決まり
  function anchors(M, g, idxH) {
    var T = M.T, EL = M.EL, n = g.n, nb = g.nb, q, i, k;
    var lut = T.bond_lut.data, hl = T.h_lut.data, cum = T.cum_u.data, so2 = T.so2_u.data, so = T.so_u.data;
    var el = new Int32Array(n);
    for (i = 0; i < n; i++) el[i] = g.atom[i * 8];
    var nDbl = new Int32Array(n), nTri = new Int32Array(n), dO = new Int32Array(n);
    for (q = 0; q < nb; q++) {
      var bt = g.bond[q * 3], a = g.a[q], b = g.b[q];
      if (bt === 1) { nDbl[a]++; nDbl[b]++; if (el[b] === EL.O) dO[a]++; if (el[a] === EL.O) dO[b]++; }
      if (bt === 2) { nTri[a]++; nTri[b]++; }
    }
    var u0b = new Float32Array(nb * 3);
    for (q = 0; q < nb; q++) {
      var t = g.bond[q * 3], A = g.a[q], B = g.b[q], src = lut, off = ((el[A] * 17 + el[B]) * 5 + t) * 3;
      var cnA = el[A] === EL.C || el[A] === EL.N, cnB = el[B] === EL.C || el[B] === EL.N;
      if (t === 1 && ((cnA && nDbl[A] >= 2) || (cnB && nDbl[B] >= 2))) { src = cum; off = 0; }
      var isSO = t === 1 && ((el[A] === EL.S && el[B] === EL.O) || (el[B] === EL.S && el[A] === EL.O));
      if (isSO) { var sAt = el[A] === EL.S ? A : B; src = nDbl[sAt] >= 2 ? so2 : so; off = 0; }
      for (k = 0; k < 3; k++) u0b[q * 3 + k] = src[off + k];
    }
    var keys = M.hKeys, u0h = new Float32Array(idxH.length * 3);
    for (var r = 0; r < idxH.length; r++) {
      i = idxH[r];
      var e = el[i], cls = keys.indexOf('other');
      ['N', 'O', 'S', 'P', 'Si', 'B'].forEach(function (nm) { if (e === EL[nm]) cls = keys.indexOf(nm); });
      if (e === EL.C) {
        cls = keys.indexOf('C_sp3');
        if (nDbl[i] > 0) cls = keys.indexOf('C_sp2');
        if (g.atom[i * 8 + 4] > 0) cls = keys.indexOf('C_ar');
        if (dO[i] > 0) cls = keys.indexOf('C_ald');
        if (nTri[i] > 0) cls = keys.indexOf('C_sp');
      }
      for (k = 0; k < 3; k++) u0h[r * 3 + k] = hl[cls * 3 + k];
    }
    return { u0b: u0b, u0h: u0h };
  }

  function peaks(M, g) {
    var d = M.d, T = M.T, n = g.n, nb = g.nb, md = M.mode, i, j, k, q;
    var h = encode(M, g);
    var idxH = [];
    for (i = 0; i < n; i++) if (g.atom[i * 8 + 3] > 0) idxH.push(i);
    var u0 = anchors(M, g, idxH);
    // 結合の頭
    var zb = new Float32Array(nb * 3 * d);
    for (q = 0; q < nb; q++) {
      var A = g.a[q], B = g.b[q], o = q * 3 * d;
      for (j = 0; j < d; j++) { var ha = h[A * d + j], hb = h[B * d + j]; zb[o + j] = ha + hb; zb[o + d + j] = ha * hb; }
      for (k = 0; k < 3; k++) {
        var HE = T['head_bond_emb.' + k + '.weight'].data, br = g.bond[q * 3 + k] * d;
        for (j = 0; j < d; j++) zb[o + 2 * d + j] += HE[br + j];
      }
    }
    var ob = headMlp(M, 'bond_heads.' + md + '.', zb, nb, 3 * d);
    // 水素の付いた原子の頭
    var nh = idxH.length, zh = new Float32Array(nh * 2 * d), HEm = T['h_emb.weight'].data;
    for (var r = 0; r < nh; r++) {
      i = idxH[r];
      var row = g.atom[i * 8 + 3] * d;
      for (j = 0; j < d; j++) { zh[r * 2 * d + j] = h[i * d + j]; zh[r * 2 * d + d + j] = HEm[row + j]; }
    }
    var oh = nh ? headMlp(M, 'h_heads.' + md + '.', zh, nh, 2 * d) : new Float32Array(0);
    var P = nb * M.PB + nh * M.PH;
    var nu = new Float32Array(P), amp = new Float32Array(P), ownA = new Int32Array(P), ownB = new Int32Array(P), isH = new Uint8Array(P);
    var p = 0;
    for (q = 0; q < nb; q++) for (k = 0; k < M.PB; k++, p++) {
      var base = (q * M.PB + k) * 3;
      nu[p] = M.nu0 + M.span * sigmoid(ob[base] + u0.u0b[q * 3 + k]);
      amp[p] = softplus(ob[base + 1]);
      ownA[p] = g.a[q]; ownB[p] = g.b[q];
    }
    for (r = 0; r < nh; r++) for (k = 0; k < M.PH; k++, p++) {
      var bh = (r * M.PH + k) * 3;
      nu[p] = M.nu0 + M.span * sigmoid(oh[bh] + u0.u0h[r * 3 + k]);
      amp[p] = softplus(oh[bh + 1]);
      ownA[p] = idxH[r]; ownB[p] = idxH[r]; isH[p] = 1;
    }
    return { nu: nu, amp: amp, ownA: ownA, ownB: ownB, isH: isH, nb: nb, nh: nh, n: n };
  }

  var api = { load: load, peaks: peaks, encode: encode, GRID_START: 400, GRID_STEP: 5, GRID_N: 721 };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.IrPeak = api;
})(typeof self !== 'undefined' ? self : this);
