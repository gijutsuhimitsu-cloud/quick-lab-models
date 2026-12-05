/* 計算の部品の検算（体験ページで使っている物を、このリポジトリの置き方に合わせて写した）。使い方: node tests/check_models.cjs
   手で計算できる例と比べる。外れたら終了コード 1。 */
'use strict';
const path = require('path'), fs = require('fs');
const L = p => { const [dir, f] = p.split('/'); if (dir === 'data') { const o = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'weights', f.replace(/\.js$/, '.json')), 'utf8')); delete o._meta; return o; } return require(path.join(__dirname, '..', 'js', f)); };
const T = L('core/tlc_model.js'), E = L('core/lle_model.js'), B = L('core/buffer_model.js');
const BUF = L('data/buffers.js'), SOLV = L('data/solvents.js'), COMP = L('data/compounds.js'), FIT = L('data/tlc_fit.js');
let bad = 0;
const near = (name, got, want, tol) => { const ok = Math.abs(got - want) <= tol; if (!ok) bad++; console.log((ok ? 'ok  ' : 'NG  ') + name + ': ' + (+got.toFixed(4)) + '（期待 ' + want + ' ± ' + tol + '）'); };
const sys = id => BUF.systems.find(s => s.id === id), comp = id => COMP.list.find(c => c.id === id), sv = id => SOLV.lle.find(s => s.id === id);

// ---- TLC
const pair = FIT.pairs.hex_ea;
const c1 = T.curve(pair, 'hex_ea', null, [{ phi: 0.3, rf: 0.35 }], true);
near('TLC 1 点（30 % で 0.35）→ 20 % の Rf', T.predict(pair, c1, 0.2).rf, 1 / (1 + Math.pow(10, Math.log10(0.65 / 0.35) + pair.n * Math.log10(0.3 / 0.2))), 1e-9);
near('TLC 1 点 → 同じ比での幅', T.predict(pair, c1, 0.3).hi - 0.35, 0.03, 1e-9);
near('TLC Rf 0.3 になる比', T.rfOf(c1.c, c1.n, T.phiFor(c1, 0.3)), 0.3, 1e-9);
const c2 = T.curve(pair, 'hex_ea', null, [{ phi: 0.1, rf: 0.2 }, { phi: 0.4, rf: 0.6 }], true);
const nMeas = -(T.rm(0.6) - T.rm(0.2)) / Math.log10(4);
near('TLC 2 点：傾きは半分だけ寄せる', c2.n, 0.5 * nMeas + 0.5 * pair.n, 1e-9);
// 原点・先端の実測を捨てない（構造からの見込みに戻らない）
const cz = T.curve(pair, 'hex_ea', { score: 0 }, [{ phi: 0.3, rf: 0 }], true), ct = T.curve(pair, 'hex_ea', { score: 0 }, [{ phi: 0.1, rf: 1 }], true);
if (cz.mode !== 'one' || cz.cens !== 'lo' || ct.mode !== 'one' || ct.cens !== 'hi') { bad++; console.log('NG  原点・先端の実測', cz.mode, cz.cens, ct.mode, ct.cens); } else console.log('ok  TLC：原点（Rf 0）・先端（Rf 1）の実測を、向きつきで使う');
near('TLC 原点の実測 → 同じ比での Rf は 0.02', T.predict(pair, cz, 0.3).rf, 0.02, 1e-9);
// 端の実測と中の実測が混ざる時（2026-11-29）：1 点からの線が端の実測と食い違えば、端の値を「これ以上は傾いている」2 点目に使い、線は中の実測を通す
const cm = T.curve(pair, 'hex_ea', null, [{ phi: 0.1, rf: 0 }, { phi: 0.4, rf: 0.3 }], true);
if (cm.mode !== 'two' || cm.cens || !cm.bound) { bad++; console.log('NG  端の実測と食い違う時は、端の値を 2 点目に使う', cm.mode, cm.cens); } else console.log('ok  TLC：中の実測 1 点が原点の実測と食い違う時は、傾きを端の値に合わせる');
near('TLC 中の実測と原点の実測 → 中の点は通る', T.predict(pair, cm, 0.4).rf, 0.3, 1e-9);
near('TLC 中の実測と原点の実測 → 原点の板では 0.02 以下', Math.min(0.02, T.predict(pair, cm, 0.1).rf), T.predict(pair, cm, 0.1).rf, 1e-9);
// 食い違わない時（原点の板が十分に弱い溶媒比）は、中の 1 点だけを使う
const cm2 = T.curve(pair, 'hex_ea', null, [{ phi: 0.01, rf: 0 }, { phi: 0.4, rf: 0.3 }], true);
if (cm2.mode !== 'one' || cm2.cens) { bad++; console.log('NG  食い違わない端の実測は使わない', cm2.mode); } else console.log('ok  TLC：食い違わない端の実測があっても、中の実測 1 点から');
// 原点の板と先端の板だけの時は、その間を結ぶ（cens: both）
const cb = T.curve(pair, 'hex_ea', null, [{ phi: 0.1, rf: 0 }, { phi: 0.5, rf: 1 }], true), rb = T.predict(pair, cb, Math.sqrt(0.05)).rf;
if (cb.mode !== 'two' || cb.cens !== 'both' || !(rb > 0.3 && rb < 0.7)) { bad++; console.log('NG  原点と先端の両方', cb.mode, cb.cens, rb); } else console.log('ok  TLC：原点の板と先端の板だけの時は、間を結ぶ（間の割合で Rf ' + rb.toFixed(2) + '）');
// 勧める条件は、同じ入力なら同じ答え（つまみの位置によらない）。その割合・そのシリカで出し直しても変わらない
const cA = T.curve(pair, 'hex_ea', null, [{ phi: 0.3, rf: 0.35 }], true), cB = T.curve(pair, 'hex_ea', null, [{ phi: 0.3, rf: 0.18 }], true), cs = [{ id: 0, cv: cA }, { id: 1, cv: cB }];
const pl1 = T.plan(pair, cs, 0, 0.2, null), pl2 = T.plan(pair, cs, 0, 0.2, null);
near('勧める条件：出し直しても同じ割合', pl2.rec.phi, pl1.rec.phi, 1e-12);
near('勧める条件：その割合で分かれる上限から決めたシリカと合う', T.gramsFor(0.2, T.maxLoad(cs, { type: 'iso', phi: pl1.rec.phi }, 0)), pl1.grams, 1e-9);
if (!(pl1.rec.rf >= 0.15 && pl1.rec.rf <= 0.40)) { bad++; console.log('NG  勧める Rf が範囲の外', pl1.rec.rf); } else console.log('ok  勧める条件：Rf ' + pl1.rec.rf.toFixed(2) + '、' + (pl1.rec.phi * 100).toFixed(0) + ' %、シリカ ' + pl1.grams + ' g');
const cF = T.curve(pair, 'hex_ea', null, [{ phi: 0.3, rf: 0.95 }], true), plF = T.plan(pair, [{ id: 0, cv: cF }], 0, 0.2, null);
if (!(plF.rec.phi >= 0.3 / 4 - 1e-9 && plF.rec.far)) { bad++; console.log('NG  実測から 4 倍より離れた割合を勧めた', plF.rec.phi, plF.rec.far); } else console.log('ok  勧める条件：実測の割合から 4 倍までで止める（' + (plF.rec.phi * 100).toFixed(1) + ' %）');
const fl = T.flash([{ id: 'a', cv: c1 }], { type: 'iso', phi: 0.3 }, 0.025);
near('カラム：帯の始まり（Rf 0.35）', fl.bands[0].v1, 1.43 / 0.35, 1e-6);
near('カラム：帯の終わり（量 2.5 %）', fl.bands[0].v2, 1.43 * 2.2 / 0.35, 1e-6);
const g0 = T.elute(c1, { type: 'grad', phi0: 0.3, phi1: 0.3, len: 10, hold: 0 }, 1.43);
near('カラム：傾きのない勾配は均一濃度と同じ', g0, 1.43 / 0.35, 0.03);
const g1 = T.elute(c1, { type: 'grad', phi0: 0.05, phi1: 0.6, len: 10, hold: 0 }, 1.43);
console.log('    勾配 5 → 60 %（10 CV）での帯の始まり', g1.toFixed(2), 'CV（均一 5 % なら', (1.43 / T.rfOf(c1.c, c1.n, 0.05)).toFixed(1), 'CV）');
if (!(g1 > 1.43 && g1 < 1.43 / T.rfOf(c1.c, c1.n, 0.05))) { bad++; console.log('NG  勾配の値が範囲の外'); }

// ---- 分液
const oct = SOLV.octanol, ba = comp('benzoic_acid'), bn = comp('benzylamine'), am = comp('benzylbenzamide');
const octS = { abr: oct, ion: SOLV.octIon };
near('安息香酸：中性の割合（pH 4.2）', E.fNeutral(ba, 4.2), 0.5, 1e-9);
near('安息香酸：オクタノールの log D（pH 7）', E.logD(ba, octS, oct, 7), Math.log10(Math.pow(10, 1.95) / (1 + Math.pow(10, 2.8)) + Math.pow(10, 1.95 - 3.3) * (1 - 1 / (1 + Math.pow(10, 2.8)))), 1e-9);
near('抽出 3 回（D·R = 1）', E.inOrganic(1, 1, 3, 'extract'), 1 - 1 / 8, 1e-12);
near('洗浄 3 回（D·R = 9）', E.inOrganic(9, 1, 3, 'wash'), Math.pow(0.9, 3), 1e-12);
const et = sv('etoac'), o = { R: 1, n: 2, op: 'wash', keep: 'org' };
console.log('    酢酸エチルでの log P（中性）: 安息香酸', E.logPs(ba, et, oct).toFixed(2), ' ベンジルアミン', E.logPs(bn, et, oct).toFixed(2), ' アミド', E.logPs(am, et, oct).toFixed(2));
console.log('    有機層に残る割合（洗浄 2 回）: pH 1 → 酸', E.frac(ba, et, oct, 1, o).toFixed(3), 'アミン', E.frac(bn, et, oct, 1, o).toFixed(3), 'アミド', E.frac(am, et, oct, 1, o).toFixed(3),
  '| pH 8.3 → 酸', E.frac(ba, et, oct, 8.3, o).toFixed(3), 'アミン', E.frac(bn, et, oct, 8.3, o).toFixed(3), '| pH 13 → 酸', E.frac(ba, et, oct, 13, o).toFixed(3), 'アミン', E.frac(bn, et, oct, 13, o).toFixed(3));
const w = E.windows(am, [ba, bn], et, oct, o);
console.log('    分かれる pH の帯: 両方', JSON.stringify(w.all), '酸だけ', JSON.stringify(w.per[0]), 'アミンだけ', JSON.stringify(w.per[1]), 'いちばん良い pH', w.best.pH, w.best.score.toFixed(3));
if (!(E.frac(ba, et, oct, 1, o) > 0.9 && E.frac(ba, et, oct, 10, o) < 0.1 && E.frac(bn, et, oct, 1, o) < 0.1 && E.frac(am, et, oct, 7, o) > 0.9)) { bad++; console.log('NG  酸・塩基の向きがおかしい'); }
const ly = E.layers(sv('dcm'), 0.997, 1, null), ly2 = E.layers(et, 0.997, 1, null);
if (ly.orgOnTop || !ly2.orgOnTop) { bad++; console.log('NG  上下の層'); } else console.log('ok  層：ジクロロメタンは下、酢酸エチルは上');
const dmf = SOLV.cosolv.find(c => c.id === 'dmf');
console.log('    DMF：酢酸エチル層を水で 3 回洗った後に残る割合', E.cosolventLeft(E.abr(et.abr, dmf.d), 1, 3).toFixed(4));
// 段を重ねる：塩酸で 2 回 → 重曹水で 2 回。段ごとの割合の掛け算と、行き先の合計が 1 になること
const steps = [{ pH: 0, va: 50, n: 2 }, { pH: 8.3, va: 50, n: 2 }], oo = k => ({ R: 1, n: steps[k].n, op: 'wash' });
[['アミド', am], ['安息香酸', ba], ['ベンジルアミン', bn]].forEach(x => {
  const q = E.sequence(x[1], et, oct, steps, 50), f0 = E.frac(x[1], et, oct, 0, oo(0)), f1 = E.frac(x[1], et, oct, 8.3, oo(1));
  near('段を重ねる：' + x[0] + 'が最後に有機層に残る分', q.left, f0 * f1, 1e-12);
  near('段を重ねる：' + x[0] + 'の行き先の合計', q.toAq[0] + q.toAq[1] + q.left, 1, 1e-12);
});
const qa = E.sequence(am, et, oct, steps, 50), qb = E.sequence(ba, et, oct, steps, 50), qn = E.sequence(bn, et, oct, steps, 50);
console.log('    塩酸 → 重曹水のあと有機層に残る: アミド', qa.left.toFixed(3), '安息香酸', qb.left.toFixed(4), 'ベンジルアミン', qn.left.toFixed(4));
if (!(qa.left > 0.9 && qb.left < 0.05 && qn.left < 0.05 && qn.toAq[0] > 0.9 && qb.toAq[1] > 0.9)) { bad++; console.log('NG  段を重ねた時の行き先'); }
// 逆抽出：塩酸で洗った水層（50 mL × 2）を pH 13 にして、酢酸エチル 50 mL × 2 で抽出し直す → ベンジルアミンが戻る。行き先の合計は 1 のまま
const sb = [{ pH: 0, va: 50, n: 2, back: { pH: 13, vo: 50, n: 2 } }], qbk = E.sequence(bn, et, oct, sb, 50);
near('逆抽出：ベンジルアミンの行き先の合計', qbk.left + qbk.backOrg[0] + qbk.backAq[0], 1, 1e-12);
near('逆抽出：抽出し直した有機層へ来る分', qbk.backOrg[0], qbk.toAq[0] * E.frac(bn, et, oct, 13, { R: 50 / 100, n: 2, op: 'extract' }), 1e-12);
if (!(qbk.backOrg[0] > 0.5 && E.sequence(am, et, oct, sb, 50).backOrg[0] < 0.02)) { bad++; console.log('NG  逆抽出の向き', qbk.backOrg[0]); } else console.log('ok  逆抽出：アミンは抽出し直した有機層へ（' + qbk.backOrg[0].toFixed(3) + '）、アミドは来ない');
// 電荷の数：塩基の部位が 2 つ（pKa 9 と 8、離れていて効き合い無し）。pH 0 では 2 価で、log D = log P − 2 × ion
const di = { logP: 3, abr: null, pKaList: [{ value: 9, type: 'base', id: 0 }, { value: 8, type: 'base', id: 1 }], cpl: null };
near('2 価の陽イオン：pH 0 の log D', E.logD(di, et, oct, 0), 3 - 2 * et.ion, 1e-3);
near('2 価の陽イオン：pH 14 の log D（中性）', E.logD(di, et, oct, 14), 3, 1e-4);
// 効き合い：同じ 2 つの部位に 4 の効き合い（ピペラジンの類）。pH 6 では 1 価が主で、2 価は 10^(8−4−6) = 1 % ほど
const dc = Object.assign({}, di, { cpl: { '0_1': 4 } }), stq = E.states(dc, 6), pq2 = stq[3].p, pq1 = stq[1].p + stq[2].p;
near('効き合い：2 価の割合 ÷ 1 価の割合', pq2 / pq1, Math.pow(10, 9 + 8 - 4 - 12) / (Math.pow(10, 3) + Math.pow(10, 2)), 1e-9);
near('効き合い無しなら、中性の割合は部位ごとの積', E.fNeutral(di, 8.5), (1 / (1 + Math.pow(10, 0.5))) * (1 / (1 + Math.pow(10, -0.5))), 1e-12);
near('当量：2 価になる pH では 2', E.equivalents(di, 0, 'acid'), 2, 1e-6);
// 水層の pH：液だけの時（1 M 塩酸 0、1 M NaOH 14、飽和 NaHCO₃ 水 8.34、水 7）
const solo = aq => E.contact([], et, oct, aq, 50, 50).pH;
near('水層の pH：1 M 塩酸', solo({ cl: 1 }), 0, 0.001); near('水層の pH：1 M NaOH', solo({ na: 1 }), 14, 0.001);
near('水層の pH：1 mol/L の NaHCO₃', solo({ na: 1, cT: 1 }), (6.352 + 10.329) / 2, 0.01); near('水層の pH：水', solo({}), 7, 0.001);
// 安息香酸 2 g（16.4 mmol）を、NaHCO₃ 10 mL（10 mmol）で 1 回 → 塩基が足りず pH は下がり、酸が有機層に残る。100 mL なら pH は 8 前後で、ほぼ移る
const baM = 2000 / ba.mw, w10 = E.washBalance([{ comp: ba, mmol: baM }], et, oct, { na: 1, cT: 1 }, 8.3, 50, 10, 1), w100 = E.washBalance([{ comp: ba, mmol: baM }], et, oct, { na: 1, cT: 1 }, 8.3, 50, 100, 1);
console.log('    安息香酸 2 g × NaHCO₃ 10 mL：pH ' + w10.pHs[0].toFixed(2) + '、有機層に残る ' + (w10.fr[0] * 100).toFixed(0) + ' % ｜ 100 mL：pH ' + w100.pHs[0].toFixed(2) + '、残る ' + (w100.fr[0] * 100).toFixed(1) + ' %');
// 10 mmol の重曹では 16.4 mmol のうち最大 10 mmol（61 %）しか移らないので、有機層に残るのは 39 % 以上。重曹が少し残る分だけ多い
if (!(w10.pHs[0] > 6 && w10.pHs[0] < 7.5 && w10.fr[0] >= 0.39 && w10.fr[0] < 0.55 && w100.pHs[0] > 7 && w100.fr[0] < 0.03)) { bad++; console.log('NG  水層の pH の釣り合い（重曹が足りない時）'); } else console.log('ok  水層の pH の釣り合い：足りない時は pH が下がり、移りきらない分（4 割以上）が有機層に残る');
// 量が分からない時・pH を保つと置いた時は、前と同じ計算
near('pH を保つと置いた時は、前の式と同じ', E.washBalance([{ comp: ba, mmol: null }], et, oct, null, 8.3, 50, 50, 2).fr[0], E.frac(ba, et, oct, 8.3, { R: 1, n: 2, op: 'wash' }), 1e-12);
// 水だけで洗う：安息香酸 1 g を水 50 mL で洗っても、pH は酸の側へ動いて、ほとんど移らない
const ww = E.washBalance([{ comp: ba, mmol: 1000 / ba.mw }], et, oct, {}, 7, 50, 50, 1);
if (!(ww.pHs[0] < 4 && ww.fr[0] > 0.9)) { bad++; console.log('NG  水だけで洗う時', ww.pHs[0], ww.fr[0]); } else console.log('ok  水だけで洗う：pH ' + ww.pHs[0].toFixed(2) + ' に下がり、安息香酸の ' + (ww.fr[0] * 100).toFixed(0) + ' % は有機層に残る');
// 実測 1 点に合わせる：pH 8.3・1 : 1・1 回で有機層に 30 % あった → その条件の計算は 30 % になり、ほかの pH の log D も同じだけ動く
const d0 = E.logDfromFraction(0.30, 1) - E.logD(ba, et, oct, 8.3), baC = Object.assign({}, ba, { cal: { solv: et.id, d: d0 } });
near('実測に合わせる：同じ条件の割合', E.frac(baC, et, oct, 8.3, { R: 1, n: 1, op: 'extract' }), 0.30, 1e-9);
near('実測に合わせる：別の pH の log D も同じだけ動く', E.logD(baC, et, oct, 2) - E.logD(ba, et, oct, 2), d0, 1e-9);
near('実測に合わせる：別の溶媒には使わない', E.logD(baC, sv('dcm'), oct, 2) - E.logD(ba, sv('dcm'), oct, 2), 0, 1e-12);
// 酸・塩基の量：安息香酸（pKa 4.20）は pH 8.3 でほぼ 1 当量、pH 4.2 で 0.5 当量。アミド（部位なし）は 0
near('当量：安息香酸、pH 4.2 の塩基の水層', E.equivalents(ba, 4.2, 'base'), 0.5, 1e-9);
near('当量：安息香酸、pH 8.3', E.equivalents(ba, 8.3, 'base'), 1 / (1 + Math.pow(10, 4.2 - 8.3)), 1e-12);
near('当量：アミド', E.equivalents(am, 0, 'acid') + E.equivalents(am, 14, 'base'), 0, 1e-12);
// 安息香酸 2 g（16.4 mmol）を、1 mol/L の重曹水 10 mL × 1 回 → 足りない。50 mL × 2 回 → 足りる
const mmolBA = 2000 / ba.mw, cap1 = E.capacity([{ mmol: mmolBA, toAq: 1, eq: 1 }], 1, 10, 1), cap2 = E.capacity([{ mmol: mmolBA, toAq: 1, eq: 1 }], 1, 50, 2);
near('量の照合：要る量（安息香酸 2 g）', cap1.need, 2000 / 122.12, 0.01);
if (cap1.verdict !== 'no' || cap2.verdict !== 'ok') { bad++; console.log('NG  量の照合の判定', cap1.verdict, cap2.verdict); } else console.log('ok  量の照合：10 mL × 1 回は足りない、50 mL × 2 回は足りる');

// ---- 緩衝液
const A = BUF.A_DH, pk = sys('phos_k');
const r = B.solvePair(pk, 0.025, 7.0, A);
// 手計算：I ≈ 0.055 のとき pKa2' = 7.198 − 3·0.509·f(I)
const fI = B.fI(r.I), pk2 = 7.198 - 3 * A * fI, ratio = Math.pow(10, 7.0 - pk2);
near('リン酸 25 mM・pH 7.0：K₂HPO₄ の割合', r.items[1].mol / 0.025, ratio / (1 + ratio), 0.002);
near('リン酸 25 mM・pH 7.0：イオン強度', r.I, 0.5 * (r.items[0].mol * 1 + r.items[1].mol * 4 + r.items[0].mol + 2 * r.items[1].mol), 0.0005);
const am1 = r.items.map(it => B.amount(it, 0.5));
console.log('    500 mL の秤量:', am1.map(a => a.name + ' ' + a.value.toFixed(3) + ' ' + a.unit).join(' ＋ '), '（I =', r.I.toFixed(3) + '）');
const r2 = B.solvePair(pk, 0.02, 2.5, A);
console.log('    リン酸 20 mM・pH 2.5（1 L）:', r2.items.map(it => { const a = B.amount(it, 1); return a.name + ' ' + a.value.toFixed(3) + ' ' + a.unit; }).join(' ＋ '));
near('リン酸 pH 2.5：2 つの試薬の和は濃度に等しい', r2.items[0].mol + r2.items[1].mol, 0.02, 1e-9);
const aa = sys('amm_acetate'), s1 = B.solveSalt(aa, 0.01, 5.0, A);
const pkA = 4.756 - A * B.fI(s1.I), aN = 1, alA = 1 / (1 + Math.pow(10, pkA - 5));
near('酢酸アンモニウム 10 mM・pH 5.0：足す酢酸（mM）', s1.x * 1000, ((0.01 * aN + s1.h) / alA - 0.01) * 1000, 0.02);
near('酢酸アンモニウム 10 mM だけを溶かした pH', B.naturalPH(aa, 0.01, A), 7.0, 0.05);
const s2 = B.solveSalt(aa, 0.01, 9.0, A);
console.log('    酢酸アンモニウム 10 mM・pH 9.0: アンモニア', (s2.y * 1000).toFixed(2), 'mM（酸', (s2.x * 1000).toFixed(2), '）');
near('ギ酸 0.1 % の pH', B.solveAdditive(sys('fa'), 0.1).pH, 2.68, 0.03);
near('TFA 0.1 % の pH', B.solveAdditive(sys('tfa'), 0.1).pH, 1.88, 0.03);
near('緩衝能の最大（pH = pKa）/ C', B.capacity([{ pKa: [4.756], z0: 0, C: 0.01 }], 4.756) / 0.01, 0.576, 0.005);
near('緩衝能（pKa ± 1）/ C', B.capacity([{ pKa: [4.756], z0: 0, C: 0.01 }], 5.756) / 0.01, 0.19, 0.005);
near('析出の上限：リン酸カリウム pH 7・アセトニトリル 70 %', B.limit(BUF, pk, 'mecn', 7, 70), 20, 0.01);
near('析出の上限：リン酸カリウム pH 7・メタノール 80 %', B.limit(BUF, pk, 'meoh', 7, 80), 15, 0.01);
near('析出の上限：リン酸カリウム pH 3・アセトニトリル 75.1 %', B.limit(BUF, pk, 'mecn', 3, 75.1), 30, 0.01);
const p1 = B.precipPath(BUF, pk, 'mecn', 7, 25, 80), p2 = B.precipPath(BUF, pk, 'mecn', 7, 25, 60), p3 = B.precipPath(BUF, aa, 'mecn', 5, 10, 95);
console.log('    リン酸カリウム 25 mM・pH 7：アセトニトリル 80 % まで →', p1.verdict, '（いちばん厳しい所', p1.at, '%、比', p1.ratio.toFixed(2) + '）｜60 % まで →', p2.verdict, '｜酢酸アンモニウム 10 mM・95 % まで →', p3.verdict, p3.ratio.toFixed(2));
if (p1.verdict === 'ok' || p2.verdict !== 'ok' || p3.verdict === 'no') { bad++; console.log('NG  析出の判定'); }

// ---- 2026-11-29 のレビューで直した所
// 両性イオン：正味の電荷 0 の形は、電荷 2 つ分ではなく ZW 個分だけ下げる（フェニルアラニン：log P 0.64、pKa 酸 2.3・塩基 9.8 → pH 6.5 で 0.64 − 3.3 × 0.65）
const phe = { logP: 0.64, abr: null, pKaList: [{ type: 'acid', value: 2.3 }, { type: 'base', value: 9.8 }] };
near('両性イオン（フェニルアラニン）の log D（オクタノール、pH 6.5）', E.logD(phe, octS, oct, 6.5), 0.64 - 3.3 * E.ZW, 0.01);
near('両性イオン：pH 6.5 の水層で使う塩基（正味）', E.equivalents(phe, 6.5, 'base'), 0, 0.001);
near('両性イオン：pH 13 の水層で使う塩基', E.equivalents(phe, 13, 'base'), 1, 0.001);
near('両性イオン：pH 0 の水層で使う酸', E.equivalents(phe, 0, 'acid'), 1, 0.01);
near('部位が 1 つの成分は、前と同じ（安息香酸 pH 7 のオクタノール log D）', E.logD({ logP: 1.87, abr: null, pKaList: [{ type: 'acid', value: 4.2 }] }, octS, oct, 7), 1.87 + Math.log10(1 / (1 + Math.pow(10, 2.8)) + Math.pow(10, -3.3) * Math.pow(10, 2.8) / (1 + Math.pow(10, 2.8))), 1e-9);
// 常に電荷をもつ成分（第四級アンモニウム）は、水層の pH を動かさない
near('第四級アンモニウム 0.4 mmol を水 50 mL に → pH 7', E.contact([{ comp: { logP: 1, abr: null, pKaList: [], perm: true }, mmol: 0.4 }], sv('etoac'), oct, {}, 50, 50).pH, 7, 0.01);
// 抽出の操作：水 50 mL に安息香酸 500 mg（4.09 mmol）、酢酸エチル 50 mL × 2。水層の pH は酸の側へ動き、ほぼ全部が有機層へ移る
const xb = E.extractBalance([{ comp: ba, mmol: 500 / ba.mw }], sv('etoac'), oct, {}, 7, 50, 50, 2), xf = E.extractBalance([{ comp: ba, mmol: null }], sv('etoac'), oct, null, 7, 50, 50, 2);
if (!(xb.pHs[0] > 3 && xb.pHs[0] < 4.2 && xb.fr[0] > 0.99 && xf.fr[0] < 0.5)) { bad++; console.log('NG  抽出の時の水層の pH', xb.pHs, xb.fr, xf.fr); } else console.log('ok  抽出：安息香酸 500 mg ＋ 水 → 1 回目の pH ' + xb.pHs[0].toFixed(2) + '、有機層へ ' + (xb.fr[0] * 100).toFixed(1) + ' %（pH 7 に保つと置くと ' + (xf.fr[0] * 100).toFixed(1) + ' %）');
near('抽出：pH を保つ時は、前の式と同じ', xf.fr[0], E.frac(ba, sv('etoac'), oct, 7, { R: 1, n: 2, op: 'extract' }), 1e-12);
// 実測 1 点に合わせる：測った点（割合・pH・体積の比）を持つ。log P をあとで直しても、測った点に合ったまま
const bc = Object.assign({}, ba, { cal: { solv: 'etoac', F: 90, pH: 3.1, R: 1 } }), bc2 = Object.assign({}, bc, { logP: ba.logP + 1 });
near('実測 1 点：その条件の 1 回の割合は実測と同じ', E.frac(bc, sv('etoac'), oct, 3.1, { R: 1, n: 1, op: 'wash' }), 0.9, 1e-9);
near('実測 1 点：log P を直しても、測った点に合ったまま', E.frac(bc2, sv('etoac'), oct, 3.1, { R: 1, n: 1, op: 'wash' }), 0.9, 1e-9);
near('実測 1 点：前の版の形（ずれ d だけ）も読める', E.logPs(Object.assign({}, ba, { cal: { solv: 'etoac', d: 0.5 } }), sv('etoac'), oct) - E.logPs(ba, sv('etoac'), oct), 0.5, 1e-12);
// Davies の式は、イオン強度 0.5 mol/L で止める
near('Davies：イオン強度 2 mol/L は 0.5 の時の値', B.fI(2), Math.sqrt(0.5) / (1 + Math.sqrt(0.5)) - 0.15, 1e-12);
// 緩衝能：緩衝剤の分だけ（水の分を入れない）
near('緩衝能（緩衝剤の分だけ）：最大は 2.303 × C / 4', B.capacity([{ pKa: [4.756], z0: 0, C: 0.01 }], 4.756, true) / 0.01, 2.303 / 4, 1e-9);
// 析出：上限の 7 割に収まる濃度は、いちばん厳しい所の比から
const p95 = B.precipPath(BUF, pk, 'mecn', 7, 25, 95);
near('析出：安全な濃度 = 0.7 × 濃度 ÷ いちばん厳しい比', p95.safeC, 0.7 * 25 / p95.ratio, 1e-9);
near('析出：その濃度で出し直すと、比は 0.7', B.precipPath(BUF, pk, 'mecn', 7, p95.safeC, 95).ratio, 0.7, 1e-6);
// 有機溶媒が水層へ溶けて減る分（第 13 版）
{
  const EL = L('core/lle_model.js'), s1 = EL.solventLoss('etoac', 0.894, 50, 150);
  near('溶ける分：酢酸エチル 50 mL を水 合計 150 mL で洗うと、約 13.9 mL が溶ける', s1.ml, 8.3 / 0.894 * 1.5, 1e-9);
  near('溶ける分：その割合は 28 %', s1.frac, 0.2785, 0.001);
  near('溶ける分：有機層の量を超えない（酢酸エチル 5 mL、水 200 mL）', EL.solventLoss('etoac', 0.894, 5, 200).ml, 5, 1e-9);
  near('溶ける分：ヘキサンはほぼ 0', EL.solventLoss('hexane', 0.655, 50, 150).frac, 0, 0.001);
  near('溶ける分：表に無い溶媒は出さない', EL.solventLoss('octanol', 0.82, 50, 150) === null ? 0 : 1, 0, 0);
}
// 塩の相手（塩酸・ナトリウムなど）の量を、水層の pH の釣り合いに入れる（第 14 版）
{
  const EL = L('core/lle_model.js'), et = sv('etoac'), oct = SOLV.octanol, W = {};
  const neu = ctr => ({ logP: 1, pKaList: [], ctr: ctr });      // 電離しない成分に、相手だけを付けた物（手で計算できる）
  const c02 = -Math.log10(0.02);
  near('塩：強い酸の相手 1 mmol が水 50 mL に入ると pH は −log 0.02', EL.contact([{ comp: neu({ z: -1 }), mmol: 1, ctr: EL.ctrOf(neu({ z: -1 }), 1) }], et, oct, W, 50, 50).pH, c02, 1e-6);
  near('塩：金属の相手 1 mmol なら 14 − それ', EL.contact([{ comp: neu({ z: 1 }), mmol: 1, ctr: EL.ctrOf(neu({ z: 1 }), 1) }], et, oct, W, 50, 50).pH, 14 - c02, 1e-6);
  const Ka = Math.pow(10, -4.76), hAc = (-Ka + Math.sqrt(Ka * Ka + 4 * Ka * 0.02)) / 2, ac = neu({ z: 0, wa: [{ n: 1, pK: [4.76] }] });
  near('塩：酢酸の相手 1 mmol / 50 mL は、0.02 M の酢酸の pH', EL.contact([{ comp: ac, mmol: 1, ctr: EL.ctrOf(ac, 1) }], et, oct, W, 50, 50).pH, -Math.log10(hAc), 1e-4);
  const w2 = EL.washBalance([{ comp: neu({ z: -1 }), mmol: 1 }], et, oct, W, 7, 50, 50, 2);
  near('塩：洗う時、相手は 1 回目の水層で除かれる（1 回目の pH）', w2.pHs[0], c02, 1e-6);
  near('塩：洗う時、2 回目の水層は水のまま', w2.pHs[1], 7, 1e-6);
  near('塩：洗った水層へ移った相手の合計は −1 mmol', w2.aqCtr.q, -1, 1e-9);
  const e2 = EL.extractBalance([{ comp: neu({ z: -1 }), mmol: 1 }], et, oct, W, 7, 50, 50, 2);
  near('塩：抽出の時、相手は水層に残り続ける（2 回目の pH も同じ）', e2.pHs[1], c02, 1e-6);
  // アミンの塩酸塩 ＝ 遊離のアミン ＋ 同じ量の塩酸（有機層のイオン対が少ない時は、ほぼ同じ pH）
  const am = { logP: 1, pKaList: [{ type: 'base', value: 9 }] }, amS = Object.assign({ ctr: { z: -1 } }, am);
  const pS = EL.washBalance([{ comp: amS, mmol: 1 }], et, oct, W, 7, 50, 50, 1).pHs[0], pF = EL.washBalance([{ comp: am, mmol: 1 }], et, oct, { cl: 0.02 }, 7, 50, 50, 1).pHs[0];
  near('塩：アミンの塩酸塩と、遊離のアミン ＋ 同じ量の塩酸は、ほぼ同じ pH', pS, pF, 0.1);
  near('塩：その pH は酸性（遊離のアミンだけなら塩基性）', pS < 6 && EL.washBalance([{ comp: am, mmol: 1 }], et, oct, W, 7, 50, 50, 1).pHs[0] > 8 ? 1 : 0, 1, 0);
  // 有機層のイオン対が連れて行く相手：水層の分と合わせると、元の数になる。連れて行くのは相手の数まで
  const fat = { logP: 8, pKaList: [{ type: 'base', value: 9 }], ctr: { z: -1 } }, cf = EL.contact([{ comp: fat, mmol: 1, ctr: EL.ctrOf(fat, 1) }], sv('dcm'), oct, W, 50, 50);
  near('塩：有機層のイオン対の相手 ＋ 水層の相手 ＝ 元の数', (cf.ctr[0].org ? cf.ctr[0].org.q : 0) + cf.ctr[0].aq.q, -1, 1e-9);
  near('塩：脂溶性の高いアミンの塩酸塩は、相手の大半を有機層へ連れて行く（水層の pH は 2 より高い）', cf.pH > 2 && cf.ctr[0].org && cf.ctr[0].org.q < -0.5 ? 1 : 0, 1, 0);
  near('塩：相手の無い成分は ctrOf が null', EL.ctrOf(am, 1) === null ? 1 : 0, 1, 0);
  near('塩：分子 1 つの相手の電荷（塩酸、pH 7）', EL.ctrPerMol({ z: -1 }, 7), -1, 1e-12);
  near('塩：分子 1 つの相手の電荷（酢酸、pH 14 では −1）', EL.ctrPerMol({ wa: [{ n: 1, pK: [4.76] }] }, 14), -1, 1e-6);
  near('塩：分子 1 つの相手の電荷（アンモニア、pH 0 では +1）', EL.ctrPerMol({ nT: 1 }, 0), 1, 1e-6);
  near('塩：量の照合に、相手が使う分を足す', EL.capacity([], 1, 50, 1, 1).need, 1, 1e-12);
  near('塩：相手が持ち込む分は引く（0 より小さくしない）', EL.capacity([{ mmol: 1, toAq: 1, eq: 1 }], 1, 50, 1, -1.5).need, 0, 1e-12);
  const sq = EL.sequenceAll([neu({ z: -1 })], [1], et, oct, [{ pH: 7, va: 50, n: 1, aq: W }, { pH: 7, va: 50, n: 1, aq: W }], 50);
  near('塩：段を重ねた時、相手は最初の段だけ（2 段目の pH は 7）', sq.pHs[1][0], 7, 1e-6);
  near('塩：段ごとの、水層へ移った相手（1 段目 −1、2 段目 0）', sq.aqCtr[0].q - sq.aqCtr[1].q, -1, 1e-9);
}
// 相手の数を手で直す、反応から持ち込む酸・塩基（第 15 版）
{
  const EL = L('core/lle_model.js'), et = sv('etoac'), oct = SOLV.octanol, W = {}, c02 = -Math.log10(0.02);
  const t = EL.ctrApply({ z0: 0, mw0: 234.34, parts: [{ name: '塩酸', n: 1.5, eff: -1, dm: 36.46 }, { name: '水（水和物）', n: 1, eff: null, dm: 18.015 }] });
  near('当量：塩酸 1.5 個にすると z は −1.5', t.z, -1.5, 1e-9);
  near('当量：式量は、相手の分だけ増える（234.34 + 1.5 × 36.46 + 18.015）', t.mwIn, 234.34 + 1.5 * 36.46 + 18.015, 0.01);
  const t2 = EL.ctrApply({ z0: 1, mw0: 74.15, parts: [{ name: '酢酸', n: 0, eff: { wa: [4.76] }, dm: 60.05 }] });
  near('当量：数を 0 にした弱い酸は、相手に数えない（第四級の分 z0 は残る）', t2.wa.length === 0 && t2.z === 1 ? 1 : 0, 1, 0);
  near('持ち込み：強い酸 1 mmol の電荷は −1 mmol', EL.addCharge({ cl: 1 }, 7, 50), -1, 1e-9);
  near('持ち込み：炭酸カリウム 1 mmol は、pH 0 にするのに酸が 2 mmol 要る', EL.addCharge({ na: 2, cT: 1 }, 0, 50), 2, 1e-3);
  const w = EL.washBalance([], et, oct, W, 7, 50, 50, 2, { cl: 1 });
  near('持ち込み：強い酸 1 mmol、水 50 mL で洗うと 1 回目は pH −log 0.02', w.pHs[0], c02, 1e-6);
  near('持ち込み：2 回目の水層は水のまま', w.pHs[1], 7, 1e-6);
  near('持ち込み：抽出の時は、水層に残り続ける', EL.extractBalance([], et, oct, W, 7, 50, 50, 2, { cl: 1 }).pHs[1], c02, 1e-6);
  const Kb = 1e-14 / Math.pow(10, -10.329), x = (-Kb + Math.sqrt(Kb * Kb + 4 * Kb * 0.02)) / 2;
  near('持ち込み：炭酸カリウム 1 mmol / 水 50 mL は、0.02 M の炭酸塩の pH（約 11.3）', EL.washBalance([], et, oct, W, 7, 50, 50, 1, { na: 2, cT: 1 }).pHs[0], 14 + Math.log10(x), 0.02);
  near('持ち込み：強い酸 1 mmol は、1 M NaOH 水 50 mL をほとんど動かさない', EL.washBalance([], et, oct, { na: 1 }, 14, 50, 50, 1, { cl: 1 }).pHs[0], 14 + Math.log10(0.98), 1e-4);
  const sq = EL.sequenceAll([{ logP: 1, pKaList: [] }], [1], et, oct, [{ pH: 7, va: 50, n: 1, aq: W }, { pH: 7, va: 50, n: 1, aq: W }], 50, { cl: 1 });
  near('持ち込み：段を重ねた時は、最初の段だけ', sq.pHs[0][0] < 2 && Math.abs(sq.pHs[1][0] - 7) < 1e-6 ? 1 : 0, 1, 0);
  near('持ち込み：pH を自分で入れた段（水層の中身なし）では、効かない', EL.washBalance([], et, oct, null, 5, 50, 50, 1, { cl: 1 }).pHs[0], 5, 0);
}

// ---- 2026-11-30（実務者の 5 回目）で直した所
// 逆抽出を量の釣り合いで解く：4-フェニルブチルアミン 2.01 mmol をジクロロメタン 30 mL から 1 M 塩酸 15 mL × 2 で取り、pH 9 にして 15 mL × 3 で抽出し直す。
//   塩基は「抽出の前に pH 9 にする」分だけ足すので、遊離のアミンが抜けると pH が下がり、少ししか移らない。pH 12 なら全部移る
{
  const pba = comp('phenylbutylamine'), bz = comp('benzophenone'), dcm = sv('dcm');
  const run = pH => E.sequenceAll([pba, bz], [2.01, 0.27], dcm, oct, [{ pH: 0, va: 15, n: 2, aq: { cl: 1 }, back: { pH: pH, vo: 15, n: 3 } }], 30, null);
  const r9 = run(9), r12 = run(12), b9 = r9.per[0].backOrg[0] / r9.per[0].toAq[0], b12 = r12.per[0].backOrg[0] / r12.per[0].toAq[0];
  if (!(b9 < 0.15 && b12 > 0.95 && r9.back[0].balanced && r9.back[0].pHs[2] < 8)) { bad++; console.log('NG  逆抽出の量の釣り合い', b9, b12, r9.back[0]); }
  else console.log('ok  逆抽出：pH 9 にしてから抽出すると ' + (b9 * 100).toFixed(1) + ' %（3 回目の pH ' + r9.back[0].pHs[2].toFixed(1) + '）、pH 12 なら ' + (b12 * 100).toFixed(1) + ' %。要る塩基 ' + (-r9.back[0].need).toFixed(1) + ' mmol');
  near('逆抽出：pH 9 にするのに要る塩基は、塩酸 30 mmol から、水層にいるアミンの分を引いた量に近い', -r9.back[0].need, 30 - 2.01 * r9.per[0].toAq[0] * (1 - 1 / (1 + Math.pow(10, 10.43 - 9))), 0.3);
  // 量が分からない時は、前と同じ（pH を保つ）
  const r0 = E.sequenceAll([pba, bz], [null, null], dcm, oct, [{ pH: 0, va: 15, n: 2, aq: { cl: 1 }, back: { pH: 9, vo: 15, n: 3 } }], 30, null);
  near('逆抽出：量が無い時は pH を保つ（前の式）', r0.per[0].backOrg[0] / r0.per[0].toAq[0], E.frac(pba, dcm, oct, 9, { R: 15 / 30, n: 3, op: 'extract' }), 1e-9);
}
// 勧める pH：前後 0.5 でも目的物が残る所を選ぶ（ナプロキセンを水層から酢酸エチル 30 mL × 3 で取る。前は 95 % の境目の pH 6.8）
{
  const nap = comp('naproxen'), bzp = comp('benzophenone'), w = E.windows(nap, [bzp], sv('etoac'), oct, { R: 30 / 50, n: 3, op: 'extract', keep: 'org' });
  const tLo = w.best ? E.frac(nap, sv('etoac'), oct, w.best.pH + 0.5, { R: 30 / 50, n: 3, op: 'extract' }) : 0;      // pKa が 0.5 低くても（pH が 0.5 高いのと同じ）残るか
  if (!(w.best && w.best.t > 0.999 && tLo > 0.99 && w.best.pH < 6.5)) { bad++; console.log('NG  勧める pH の余裕', w.best); } else console.log('ok  勧める pH：ナプロキセンの抽出で pH ' + w.best.pH + '（' + (w.best.t * 100).toFixed(1) + ' %）');
}
// 析出：上限にちょうど達した所は「注意」
if (B.precipPath(BUF, pk, 'mecn', 7, 25, 80).verdict !== 'no') { bad++; console.log('NG  上限に達したら注意'); } else console.log('ok  析出：上限にちょうど達した所（リン酸カリウム 25 mM・アセトニトリル 80 %）は「注意」');
// ---- 秤量から pH を出す（2026-12-02）
{
  const A = BUF.A_DH;
  // 行って戻る：pH から出した秤量を入れると、元の pH に戻る
  [['phos_k', 0.025, 7.0], ['phos_k', 0.01, 2.5], ['phos_na', 0.05, 11.5], ['citrate', 0.02, 4.5], ['tris', 0.05, 8.0]].forEach(c => {
    const s = sys(c[0]), fwd = B.solvePair(s, c[1], c[2], A), back = B.solveMix(s, fwd.items, A);
    near('秤量 → pH：' + s.name + ' ' + c[1] * 1000 + ' mM pH ' + c[2] + ' に戻る', back.pH, c[2], 1e-6);
    near('　同じイオン強度', back.I, fwd.I, 1e-9);
  });
  [['amm_acetate', 0.01, 4.5], ['amm_acetate', 0.01, 9.5], ['amm_formate', 0.01, 3.5], ['amm_bicarb', 0.01, 9.5]].forEach(c => {
    const s = sys(c[0]), fwd = B.solveSalt(s, c[1], c[2], A), back = B.solveMix(s, fwd.items, A);
    near('秤量 → pH：' + s.name + ' pH ' + c[2] + ' に戻る', back.pH, c[2], 1e-6);
  });
  // 塩だけを溶かした pH（naturalPH は反復なしのイオン強度 = C。差は小さい）
  const sa = sys('amm_acetate');
  near('秤量 → pH：酢酸アンモニウムだけ 10 mM', B.solveMix(sa, [{ form: sa.salt, mol: 0.01 }], A).pH, B.naturalPH(sa, 0.01, A), 0.01);
  // 手で計算できる例：ギ酸 2.5 mM ＋ ギ酸アンモニウム 2.5 mM。活量なしなら h(2.5 + h) = Ka(2.5 − h)、Ka = 10^−3.745 → h = 0.1586 mM、pH 3.800
  const sf = sys('amm_formate'), mx = [{ form: sf.acid, mol: 0.0025 }, { form: sf.salt, mol: 0.0025 }];
  const Ka = Math.pow(10, -3.745) * 1000, hh = (-(2.5 + Ka) + Math.sqrt((2.5 + Ka) * (2.5 + Ka) + 4 * Ka * 2.5)) / 2;
  near('秤量 → pH：ギ酸 2.5 ＋ ギ酸アンモニウム 2.5 mM（活量なし、手計算）', B.solveMix(sf, mx, 0).pH, -Math.log10(hh / 1000), 1e-3);
  const g = B.solveMix(sf, mx, A);
  near('　活量つきは、手計算から 0.05 以内', g.pH, -Math.log10(hh / 1000), 0.05);
  near('　イオン強度は約 2.7 mM', g.I * 1000, 2.5 + hh, 0.1);
  // 強い酸だけ：Tris なしで塩酸 10 mM → pH = −log(γ·0.01)
  const st = sys('tris'), hc = B.solveMix(st, [{ form: st.forms[0], mol: 0.01 }], A);
  near('秤量 → pH：塩酸 10 mM だけ', hc.pH, 2 + A * B.fI(0.01), 1e-4);
  // 何も入っていない
  if (B.solveMix(sf, [{ form: sf.salt, mol: 0 }], A).ok) { bad++; console.log('NG  何も入っていない時は ok = false'); } else console.log('ok  秤量 → pH：何も入っていない時は出さない');
}
console.log(bad ? '\n外れ ' + bad + ' 件' : '\n全部合った');
process.exit(bad ? 1 : 0);
