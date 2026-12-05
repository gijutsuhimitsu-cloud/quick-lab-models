// 構造を読む部品（js/chem.js・pka_rules.js・parent.js）の検算。使い方: node tests/check_chem.cjs
// 期待の値は、規則が出すはずの値（実測そのものではない）。
const fs = require('fs'), path = require('path'), V = path.join(__dirname, '..', 'js');
const F = require(path.join(V, 'features.js')), A = require(path.join(V, 'abraham.js')), Chem = require(path.join(V, 'chem.js'));
const P = require(path.join(V, 'pka_rules.js')), Par = require(path.join(V, 'parent.js')), E = require(path.join(V, 'lle_model.js'));
const solute = JSON.parse(fs.readFileSync(path.join(__dirname, '..', 'weights', 'solute_model.json'), 'utf8'));
let bad = 0;
const ok = (name, cond, got) => { if (!cond) bad++; console.log((cond ? 'ok  ' : 'NG  ') + name + (got !== undefined ? '：' + got : '')); };
require(path.join(__dirname, '..', '..', '..', 'vendor', 'rdkit', 'RDKit_minimal.js'))().then(R => {
  const d = s => Chem.describe(R, s, { F, A, solute, P, Par });
  const pk = x => x.pKaList.map(s => s.type[0] + s.value).join(' ');
  // 段階的な pKa（部位どうしの効き合いを入れた見かけの値）：平均の電荷が 0.5 ずつ変わる pH
  const steps = x => { const c = { pKaList: x.pKaList, cpl: x.cpl }, at = t => { let lo = -5, hi = 19; for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (E.meanCharge(c, m) > t) lo = m; else hi = m; } return +((lo + hi) / 2).toFixed(2); }; return [at(1.5), at(0.5)]; };      // 塩基 2 つの時：平均の電荷が 1.5 と 0.5 になる pH
  let x;
  // --- pKa の規則 6.1
  x = d('CC(C)NCC(O)COc1cccc2ccccc12'); ok('プロプラノロール：β 位の OH の補正は −0.7（9.6）', pk(x) === 'b9.6', pk(x));
  x = d('NCC(F)(F)F'); ok('2,2,2-トリフルオロエチルアミン：第一級アミンにも β 位の補正が効く（5.8）', pk(x) === 'b5.8', pk(x));
  // 効き合いは、2 log 2 を引いた値（2026-11-30）。ピペラジンは結合 3 つの道が 2 本なので 3.8
  x = d('C1CNCCN1'); ok('ピペラジン：部位の値は 9.5・9.5、効き合い 3.8', pk(x) === 'b9.5 b9.5' && x.cpl && x.cpl['0_1'] === 3.8, pk(x) + ' ' + JSON.stringify(x.cpl));
  let st = steps(x); ok('ピペラジン：段階的な pKa は 9.8・5.4 前後（実測 9.73・5.35）', Math.abs(st[1] - 9.8) <= 0.15 && Math.abs(st[0] - 5.4) <= 0.15, st.join('・'));
  x = d('NCCN'); st = steps(x); ok('エチレンジアミン：段階的な pKa は 10.1・7.0 前後（実測 9.93・6.85）', x.cpl && x.cpl['0_1'] === 2.5 && Math.abs(st[1] - 10.1) <= 0.15 && Math.abs(st[0] - 7.0) <= 0.15, st.join('・') + ' ' + JSON.stringify(x.cpl));
  const stepsA = y => { const c = { pKaList: y.pKaList, cpl: y.cpl }, at = t => { let lo = -5, hi = 19; for (let i = 0; i < 60; i++) { const m = (lo + hi) / 2; if (-E.meanCharge(c, m) < t) lo = m; else hi = m; } return +((lo + hi) / 2).toFixed(2); }; return [at(0.5), at(1.5)]; };      // 酸 2 つの時：平均の電荷が −0.5 と −1.5 になる pH
  x = d('OC(=O)CCC(=O)O'); st = stepsA(x); ok('コハク酸：効き合い 0.85、段階的な pKa は 4.3・5.75 前後（実測 4.21・5.64）', x.cpl && x.cpl['0_1'] === 0.85 && Math.abs(st[0] - 4.3) <= 0.15 && Math.abs(st[1] - 5.75) <= 0.15, st.join('・') + ' ' + JSON.stringify(x.cpl));
  x = d('OC(=O)c1ccccc1C(=O)O'); ok('フタル酸：間の結合が環の中なので、効き合い 1.9', x.cpl && x.cpl['0_1'] === 1.9, JSON.stringify(x.cpl));
  x = d('COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC'); ok('トリメトプリム：環の N は 7.0 と 3.8（同じ N を 2 つの規則で数えない）', pk(x) === 'b7 b3.8 b-1.4 b-1.4', pk(x));
  x = d('CC(=O)Oc1ccccc1C(=O)O'); ok('アスピリン：3.5', pk(x) === 'a3.5', pk(x));
  x = d('OC(=O)c1ccccc1O'); ok('サリチル酸：2 段目は 13 以上', x.pKaList.length === 2 && x.pKaList[1].value >= 13, pk(x));
  x = d('CNC(=O)C(C)C(=O)NC'); ok('鎖のマロンアミド：酸に数えない', x.pKaList.length === 0, pk(x) || '部位なし');
  x = d('CCN(CC)CC(=O)Nc1c(C)cccc1C'); ok('リドカイン：7.5', pk(x) === 'b7.5', pk(x));
  x = d('On1nnc2ccccc12'); ok('HOBt：N–OH の酸（このページで足した 4.6）が残り、環の N は塩基に数えない', pk(x) === 'a4.6', pk(x));
  // --- 電荷つきの形・塩の形
  const a = d('Nc1ccccc1'), b = d('[NH3+]c1ccccc1');
  ok('アニリンとアニリニウム：同じ結果（pKa・log P・構造）', pk(a) === pk(b) && a.logP === b.logP && a.can === b.can && b.changed === true && !a.changed, pk(b) + ' logP ' + b.logP);
  const c1 = d('O=C(O)c1ccccc1'), c2 = d('O=C([O-])c1ccccc1.[Na+]');
  ok('安息香酸と安息香酸ナトリウム：同じ結果。相手はナトリウム', pk(c1) === pk(c2) && c1.logP === c2.logP && c1.mw === c2.mw && c2.salt.join() === 'ナトリウム', pk(c2) + ' 塩 ' + c2.salt);
  x = d('CC(C)NCC(O)COc1cccc2ccccc12.Cl'); ok('プロプラノロール塩酸塩：相手（塩酸）を外す', pk(x) === 'b9.6' && x.salt.join() === '塩酸', pk(x) + ' 塩 ' + x.salt);
  x = d('CCN(CC)CC.OC(=O)C(F)(F)F'); ok('トリエチルアミンの TFA 塩：相手（トリフルオロ酢酸）を外す', pk(x) === 'b9.3' && x.salt.join() === 'トリフルオロ酢酸', pk(x) + ' 塩 ' + x.salt);
  x = d('CC(=O)[O-].[Na+]'); ok('酢酸ナトリウム：酢酸として読む', pk(x) === 'a4.6' && x.can === 'CC(=O)O', x.can + ' ' + pk(x));
  x = d('CCO.c1ccccc1'); ok('混合物（エタノールとベンゼン）：受け付けない', x.error === 'mixture', x.error);
  x = d('CCO.CCO.Cl'); ok('同じ分子が 2 つと塩酸：1 つの分子として受け付ける', !x.error && x.can === 'CCO', x.error || x.can);
  x = d('C[N+](C)(C)CCO.[Cl-]'); ok('コリン塩化物：第四級は電荷を消さない（常に電荷をもつ）', !x.error && x.perm === true && x.salt.join() === '塩酸', 'perm ' + x.perm + ' 塩 ' + x.salt);
  x = d('[O-][n+]1ccccc1'); ok('ピリジン N-オキシド：中性の基の書き方として扱う', !x.error && !x.changed && x.perm === false, 'perm ' + x.perm);
  // --- Abraham の A：水素結合の供与体になる H が無い分子は 0
  x = d('CCOC(=O)c1ccccc1'); ok('安息香酸エチル：A は 0', x.abr.A === 0, 'A ' + x.abr.A);
  x = d('CCN(CC)CC'); ok('トリエチルアミン：A は 0', x.abr.A === 0, 'A ' + x.abr.A);
  x = d('OCc1ccccc1'); ok('ベンジルアルコール：A は 0 にしない', x.abr.A > 0.2, 'A ' + x.abr.A);
  x = d('ClC(Cl)c1ccccc1'); ok('炭素の H が酸性の物（ジクロロメチル）：推算の値を残す', x.abr.A > 0, 'A ' + x.abr.A);
  // --- 塩の相手の量（第 14 版）：分子 1 つあたりの形（z＝強い酸・金属の電荷、wa＝弱い酸、nT＝アンモニア、mwIn＝入れた形の式量）
  const ct = s => d(s).ctr, wa = c => c.wa.map(a => a.n + ':' + a.pK.join('/')).join(' ');
  x = ct('CCN(CC)CC(=O)Nc1c(C)cccc1C.Cl'); ok('リドカイン塩酸塩：塩酸 1 つ（z −1）、式量 270.8', x.z === -1 && !x.wa.length && Math.abs(x.mwIn - 270.8) < 0.05 && x.parts[0].n === 1, JSON.stringify(x));
  ok('遊離のリドカイン：相手なし', d('CCN(CC)CC(=O)Nc1c(C)cccc1C').ctr === undefined, String(d('CCN(CC)CC(=O)Nc1c(C)cccc1C').ctr));
  ok('電荷で書いても、分子で書いても同じ（[NH3+]…[Cl-] と N….Cl）', JSON.stringify(ct('[NH3+]Cc1ccccc1.[Cl-]')) === JSON.stringify(ct('NCc1ccccc1.Cl')), JSON.stringify(ct('[NH3+]Cc1ccccc1.[Cl-]')));
  x = ct('O=C([O-])c1ccccc1.[Na+]'); ok('安息香酸ナトリウム：z +1、式量 144.1', x.z === 1 && Math.abs(x.mwIn - 144.1) < 0.05, JSON.stringify(x));
  x = ct('[Na+].[Na+].[O-]C(=O)CC(=O)[O-]'); ok('マロン酸二ナトリウム：z +2', x.z === 2 && x.parts[0].n === 2, JSON.stringify(x));
  x = ct('NCc1ccccc1.NCc1ccccc1.OS(O)(=O)=O'); ok('ベンジルアミン 1/2 硫酸塩：硫酸 0.5 個（1 段目は強い酸、2 段目 1.99）', x.z === 0 && wa(x) === '0.5:-3/1.99' && Math.abs(x.mwIn - 156.2) < 0.05, JSON.stringify(x));
  x = ct('CCN(CC)CC.OC(=O)C(F)(F)F'); ok('TFA 塩：弱い酸（pKa 0.5）として入る', x.z === 0 && wa(x) === '1:0.5', JSON.stringify(x));
  x = ct('O=C(O)c1ccccc1.N'); ok('アンモニウム塩：アンモニア 1 つ', x.nT === 1 && x.z === 0, JSON.stringify(x));
  x = ct('C[N+](C)(C)CCO.[Cl-]'); ok('コリン塩化物：Cl⁻ は第四級の対なので、z に入れない', x.z === 0 && !x.wa.length, JSON.stringify(x));
  x = ct('C[N+](C)(C)C.CC(=O)[O-]'); ok('テトラメチルアンモニウム酢酸塩：酢酸（弱い酸）＋ z +1', x.z === 1 && wa(x) === '1:4.76', JSON.stringify(x));
  x = ct('CCO.O'); ok('水和物：pH に効く相手なし。式量は水の分だけ増える', x.z === 0 && !x.wa.length && !x.nT && Math.abs(x.mwIn - 64.08) < 0.05, JSON.stringify(x));
  x = ct('CN1CCC[C@H]1c1cccnc1.OC(=O)/C=C\\C(O)=O'); ok('マレイン酸塩：向きを書いた時はマレイン酸の値（1.92・6.23）', x && wa(x) === '1:1.92/6.23', JSON.stringify(x));
  // --- 相手の数を手で直すための元（第 15 版）：式量の増え dm、相手を除いた式量 mw0。直さなければ、出し直しても同じ値
  x = ct('CCN(CC)CC(=O)Nc1c(C)cccc1C.Cl'); ok('リドカイン塩酸塩：塩酸 1 つの式量 36.46、相手を除くと 234.34', Math.abs(x.parts[0].dm - 36.46) < 0.01 && Math.abs(x.mw0 - 234.34) < 0.02 && x.parts[0].eff === -1, x.parts[0].dm + ' ' + x.mw0);
  { const y = E.ctrApply(JSON.parse(JSON.stringify(x))); ok('出し直しても同じ（z・式量）', y.z === x.z && Math.abs(y.mwIn - x.mwIn) < 0.011, y.z + ' ' + y.mwIn); y.parts[0].n = 2; E.ctrApply(y); ok('塩酸を 2 つにすると z −2、式量 307.26', y.z === -2 && Math.abs(y.mwIn - 307.26) < 0.03, y.z + ' ' + y.mwIn); }
  x = ct('O=C([O-])c1ccccc1.[Na+]'); ok('安息香酸ナトリウム：ナトリウム 1 つで式量は 21.98 増える（H と入れ替わる）', Math.abs(x.parts[0].dm - 21.98) < 0.01 && Math.abs(x.mw0 - 122.12) < 0.02, x.parts[0].dm + ' ' + x.mw0);
  x = ct('C[N+](C)(C)CCO.[Cl-]'); ok('コリン塩化物：出し直しても z は 0（第四級の対の分 z0 = +1）', x.z0 === 1 && E.ctrApply(JSON.parse(JSON.stringify(x))).z === 0, 'z0 ' + x.z0);
  // --- 部品が無い時は、前の出し方に戻る（道具の互換）
  x = Chem.describe(R, 'O=C(O)c1ccccc1', { F, A, solute }); ok('pKa の規則の部品を渡さない時：前の規則で出る', pk(x) === 'a4.1', pk(x));
  x = Chem.describe(R, 'CCO.Cl', { F, A, solute }); ok('電荷をそろえる部品を渡さない時：「.」は受け付けない', x.error === 'mixture', x.error);
  console.log(bad ? '\n外れ ' + bad + ' 件' : '\n全部合った'); process.exit(bad ? 1 : 0);
});
