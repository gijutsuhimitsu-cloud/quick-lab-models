# SPDX-License-Identifier: MIT
"""基礎データ（base_data/）を、配布元から自分で取得した元のファイルから作り直す（任意。約 10 分。SMRT の 8 万分子の特徴量の計算が大半）。
  python train/scripts/build_from_raw.py --raw <元のファイルのフォルダ> [--out train/work/base_from_raw]
  そのあと: python train/scripts/compare_base_data.py train/work/base_from_raw   （同梱の base_data/ と比べる）
元のファイルの置き方（取得の手順は README.md の「元のデータから作り直す」）:
  <raw>/smrt_figshare/SMRT_dataset.csv・SMRT_dataset.sdf
  <raw>/hsm2_mendeley/HSM2_Database.xlsx
  <raw>/weber_isocratic_mendeley/RetentionData
  <raw>/mcart_msd_zenodo/enamine_480.csv
  <raw>/wiczling_osf/<zqtj7・qbv7j・2mcnw・y6s8p・evuj9>/（OSF の各記録の zip を展開した物。1-*.csv・4-compounds-names.csv・5-smiles.csv）
  <raw>/zhang2024_scidb/Dataset NN.xlsx（学習に使うのは下の ZHANG_COLUMN にある番号。Dataset 10 は評価専用なので読まない）
カラムは、製品名ではなく weights/columns.json の id（HSM2 データベースの番号）で対応づけてある（下の表）。
同梱の表（こちらで作った物）はそのまま使う: names_manual.tsv・names_weber.tsv（名前 → 構造）、names_exclude.tsv、retention_form.json。
0.2（版 K）から、Wiczling グループの行の掃除（同定できない 10 化合物、物理的に一貫しない行。下の WZ_DROP_METID と clean_wiczling）を入れた。
掃除の判定に使うイオン化の規則の数は、公開の重みを作った時（2026-11-29）の物で、いまの js/features.js（規則 6.4）とは一部の化合物で違う。
そのため既定では、同梱の base_data/wiczling_removed.csv.gz（その時に外した行の一覧）で外す（同梱の rows.csv.gz と同じ行になる）。
--reclean を付けると、いまの規則で判定し直す（外す行が少し変わる。違いの数を表示する）。
順番だけに使う出所（rank_methods.csv・rank_rows.csv.gz・rank_massbank_records.csv.gz。MassBank・USGS）は、この道具では作らない（同梱の物をそのまま写す）。
"""
import os, sys, re, json, glob, argparse, shutil, collections
import numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from lib import common as C
from lib.table import feature_names

# ---- カラムの対応（weights/columns.json の id。match: exact＝同じ製品、approx＝同じ固定相の粒径違いなどの値を使った）
SMRT_COLUMN = ("hsm2_5", "exact")
WEBER_COLUMN = ("hsm2_404", "approx")
WICZLING_COLUMN = {"zqtj7": ("hsm2_406", "exact"), "qbv7j": ("hsm2_303", "exact"), "2mcnw": ("hsm2_304", "exact"),
                   "y6s8p": ("hsm2_484", "exact"), "evuj9": ("hsm2_405", "exact")}           # この順に読む（学習の並び）
_Z = {"hsm2_521": "exact", "hsm2_267": "exact", "hsm2_93": "approx", "hsm2_404": "approx"}
ZHANG_COLUMN = {n: (c, _Z[c]) for n, c in {
    "01": "hsm2_521", "02": "hsm2_93", "04": "hsm2_267", "05": "hsm2_404", "06": "hsm2_521", "07": "hsm2_93", "08": "hsm2_93", "09": "hsm2_267",
    "11": "hsm2_404", "12": "hsm2_93", "14": "hsm2_521", "15": "hsm2_93", "16": "hsm2_521", "17": "hsm2_267", "18": "hsm2_267", "19": "hsm2_93",
    "20": "hsm2_521", "21": "hsm2_267", "23": "hsm2_521", "24": "hsm2_93", "25": "hsm2_521", "26": "hsm2_521", "27": "hsm2_521", "28": "hsm2_521",
    "29": "hsm2_93", "30": "hsm2_93"}.items()}
# MCaRT の 4 カラムは銘柄の記載が無いので、HSM2 の同じ固定相の中央値（列の名前の先頭 → 固定相、死時間）
MCART_COLUMN = {"C18": ("C18", 0.63, "C18（HSM2 の C18 の中央値。銘柄は配布元に記載なし）"),
                "CN": ("CN", 0.73, "シアノ（HSM2 のシアノの中央値。銘柄は配布元に記載なし）"),
                "Phen": ("Phenyl", 0.83, "フェニル（HSM2 のフェニルの中央値。銘柄は配布元に記載なし）"),
                "AQ": ("C18", 0.83, "C18 の水系対応型（HSM2 の C18 の中央値。銘柄は配布元に記載なし）")}
HSM_COLS = ["H", "A", "B", "C", "V", "D"]
NOTE = {
    "smrt_figshare": "METLIN SMRT。カラムの種類（C18、50 × 2.1 mm、1.8 µm）・勾配・流量・0.1% ギ酸は、SMRT の論文（Domingo-Almenara ほか, Nat. Commun. 10, 5811 (2019), doi:10.1038/s41467-019-13680-7）に書かれた測定条件（事実の記載。値は、その条件を記録した公開のメタデータから写した。論文の本文との 1 項目ずつの照合はしていない）。"
                     "t0 = 1.35 分は保持されない化合物の山（1.3〜1.7 分）から、装置の遅れ 3.8 分は溶出の始まり（約 8.2 分）からのこちらの見積もり。pH 3.0 は添加剤からの見積もり",
    "hsm2_mendeley": "HSM2 データベースのカラムのパラメータと試験溶質のパラメータから再構成した log k（独立の実測ではない）。条件は HSM の標準条件（50% アセトニトリル／リン酸緩衝液 pH 2.8、35 °C）とみなした",
    "weber_isocratic_mendeley": "アセトニトリル／10 mM リン酸（pH 2.1 は見積もり）。割合は体積分率の列を使った。同じ条件の繰り返しは log k の平均",
    "mcart_msd_zenodo": "5 分の 5〜85% アセトニトリルの勾配（配布元の README）。t0 は「調整前 − 調整後」の差。pH は緩衝液からの見積もり。印（*）の付いた値は外した",
    "wiczling_osf": "勾配の遅れ td・死時間 to は配布元の記載の値（遅れは勾配の表に入れてある）。保持時間は RT − te（カラム外の時間）。pH は公称値",
}
# SMRT の測定条件（論文 doi:10.1038/s41467-019-13680-7 に書かれた事実。値はその条件を記録した公開のメタデータから写し、論文の本文との照合はしていない。カラムは C18 50 × 2.1 mm・1.8 µm、0.1% ギ酸の水／アセトニトリル、
# 勾配 0〜3 分 5%、5 分 50%、20 分 85%、23 分 85%。死時間 1.35 分と装置の遅れ 3.8 分は、こちらがデータの分布から見積もった値）
SMRT_METHOD = dict(length_mm=50, id_mm=2.1, particle_um=1.8, temp_C=np.nan, flow_mL_min=0.1, t0_min=1.35, pH_weak=3.0, frac_acn=1.0,
                   add_formic=1, add_acetic=0, add_tfa=0, add_ammonium=0, add_basic=0, add_phosphate=0,
                   gradient=json.dumps([[0, 0.05], [3, 0.05], [5, 0.5], [20, 0.85], [23, 0.85]]), isocratic_phi=np.nan)


# ---- Wiczling グループの行の掃除（0.2 から）----
# 同じ質量の別の山・背景のイオン・雑音を拾った行が、C18 以外のカラムの予測を崩していた。
# 1) 同定できない化合物は、全部のカラムで外す（METID。OSF の表の化合物の番号）
WZ_DROP_METID = {
    28: "naphthalene: ESI でほとんどイオン化せず、死時間すぐあとの背景のイオン（同じ m/z）を拾っている",
    294: "resorcinol: 1 回の実験に高さ 2,000〜3,500 の雑音の山が 3〜5 本",
    87: "bretylium tosylate（負イオン）: 検出したのはトシル酸の陰イオンで、構造（ブレチリウム）と合わない",
    194: "名前と構造が合わない", 289: "名前と構造が合わない", 301: "名前と構造が合わない",
    # C18・アセトニトリル・pH 3.5 以下で、ほかの出所の実測とのずれが、ふつうのずれ（+0.28）から 1 以上（イオン化する物は 1.5 以上）外れる。
    # どのカラムでも同じように外れるので一貫性の検査に掛からない＝同定の誤り
    3: "benzophenone: Weber の C18 3.37 に対して 1.50（山が 2 つに分かれる）",
    184: "butylparaben: Weber の C18 2.91 に対して 1.82（エチルパラベンより弱く出る）",
    29: "propylparaben: Weber の C18 2.48 に対して 1.63",
    199: "fluconazole: ほかの公開データの C18 1.06 に対して 3.32",
}
# 5) の上限の線: Wiczling 以外の公開データで、logP の帯ごとの見かけの lkw の 99.5% 点に合わせた
LOGP_BOUND = (1.39, 5.01, 1.0)        # lkw > 傾き × logP + 切片 + 余裕 は、逆相では物理的にありえない強さ（イオン化すると保持は下がるので酸・塩基にも使える）


def clean_wiczling(R, md, comp):
    """Wiczling の行（method_id が wz_ で始まる）のうち、物理的に一貫しない物を外す。R: 測定の表、md: 分析法の表、comp: {ck: 特徴量（ion は規則の数 30 が先頭）}
      2) 同じ化合物・カラム・溶媒・pH・温度で、勾配時間（30・90・270 分）だけ違う行の見かけの lkw がそろわない（中央値から 0.7 超。2 行なら 0.5 超）
      3) 95% 以上中性の行は、pH・勾配時間によらず同じ lkw のはず（化合物・カラム・溶媒・温度の組で 4 行以上、中央値から 0.7 超）
      4) 中性で疎水的（logP > 2）なのに、勾配が届く前（初めの有機溶媒の割合のまま）に出る
      5) 疎水性（logP）から見てありえないほど強い保持（LOGP_BOUND）
      6) 酸だけを持つ化合物で、pH を上げた時の lkw の動きがイオン化の向きと合わない系列が半分以上（その化合物の Wiczling の行を全部外す）
    戻り値: (残す行, 外した行の表〈method_id, ck, rt_min, reason〉)"""
    from lib import chromlib2 as c2, ionfeat
    mrow = md.set_index("method_id")
    isw = R["method_id"].str.startswith("wz_").values
    w = R[isw].copy().reset_index()
    y = np.full(len(w), np.nan)
    for mid, ix in w.groupby("method_id").indices.items():
        m = mrow.loc[mid]
        par = c2.PAR["acn" if m["frac_acn"] >= 0.5 else "meoh"]
        y[ix] = c2.lkw_from_gradient(w["rt_min"].values[ix], m["t0_min"], json.loads(m["gradient"]), par, 0.0, n=800, iters=40)
    w["y"] = y
    for k in ("column_id", "frac_acn", "pH_weak", "temp_C"):
        w[k] = w["method_id"].map(mrow[k])
    td = w["method_id"].map(lambda m: json.loads(mrow.loc[m, "gradient"])[0][0]).values
    nr = len(ionfeat.rules())
    Cn = np.array([list(comp[c]["ion"])[:nr] for c in w["ck"]], float)      # 掃除は規則の代表の pKa のまま（補正ずみの表は使わない）
    pka, typ, perm = ionfeat.groups(Cn)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        F = ionfeat.features(pka, typ, perm, w["pH_weak"].values.astype(float), ionfeat.CAP_NO_GROUP)
    neu = F[:, ionfeat.NAMES.index("ion_logneutral")] > np.log10(0.95)
    lp = w["ck"].map(lambda c: comp[c]["d"][23]).values.astype(float)      # CrippenClogP
    g = w.groupby(["ck", "column_id", "frac_acn", "pH_weak", "temp_C"])["y"]
    n2 = g.transform("size").values
    dev2 = (w["y"] - g.transform("median")).abs().values
    f2 = ((n2 >= 3) & (dev2 > 0.7)) | ((n2 == 2) & (dev2 > 0.5))
    n3 = np.zeros(len(w)); dev3 = np.zeros(len(w))
    wn = w[neu]
    g3 = wn.groupby(["ck", "column_id", "frac_acn", "temp_C"])["y"]
    n3[neu] = g3.transform("size").values
    dev3[neu] = (wn["y"] - g3.transform("median")).abs().values
    f3 = neu & (n3 >= 4) & (dev3 > 0.7)
    f4 = neu & (lp > 2) & (w["rt_min"].values < td)
    b, a, mg = LOGP_BOUND
    f5 = w["y"].values > b * lp + a + mg
    # 6) 系列＝化合物 × カラム × 溶媒、pH の水準ごとの中央値。2)〜5) で残った行で見る
    #   6a: 水準が 3 つ以上あり、pH を上げたのに 0.7 より大きく上がる対がある
    #   6b: いちばん低い pKa が 5.5 以下で、pKa+2〜pKa+5 の水準の中央値が、pKa−1 以下の水準の中央値から 0.3 も下がらない
    R6 = ionfeat.rules()
    k6 = [str(r[1]) for r in R6]
    a6 = np.array([k == "acid" for k in k6]); o6 = np.array([k not in ("acid", "mod") for k in k6])
    p6 = np.array([float(r[2]) for r in R6])
    acid_only = (Cn[:, a6].sum(1) > 0) & (Cn[:, o6].sum(1) == 0)
    pk6 = np.where(Cn[:, a6] > 0, p6[a6][None, :], np.inf).min(1)
    keep5 = ~(f2 | f3 | f4 | f5)
    w6 = w[keep5 & acid_only].assign(pk=pk6[keep5 & acid_only])
    cnt = {}
    for (ck, _, _), g6 in w6.groupby(["ck", "column_id", "frac_acn"]):
        lv = g6.groupby(g6["pH_weak"].round(1))["y"].median().sort_index()
        v, ph, pk = lv.values, lv.index.values, float(g6["pk"].iloc[0])
        c6 = cnt.setdefault(ck, [0, 0, 0, 0])
        if len(v) >= 3:
            c6[0] += 1
            c6[1] += max(v[j] - v[i] for i in range(len(v)) for j in range(i + 1, len(v))) > 0.7
        ne, io_ = v[ph <= pk - 1.0], v[(ph >= pk + 2.0) & (ph <= pk + 5.0)]
        if pk <= 5.5 and len(ne) and len(io_):
            c6[2] += 1
            c6[3] += (np.median(ne) - np.median(io_)) < 0.3
    bad6 = {ck for ck, (an, ab, bn, bb) in cnt.items() if (an > 0 and ab / an >= 0.5) or (bn >= 2 and bb / bn >= 0.5)}
    f6 = keep5 & w["ck"].isin(bad6).values
    bad = f2 | f3 | f4 | f5 | f6
    rem = w[bad][["method_id", "ck", "rt_min"]].copy()
    rem["reason"] = ["".join(t for t, f in zip(("2", "3", "4", "5", "6"), (f2[i], f3[i], f4[i], f5[i], f6[i])) if f) for i in np.where(bad)[0]]
    C.log("Wiczling の掃除: 行 %d のうち %d を外した（2) %d・3) %d・4) %d・5) %d・6) %d、6) の化合物 %d）" % (len(w), bad.sum(), f2.sum(), f3.sum(), f4.sum(), f5.sum(), f6.sum(), len(bad6)))
    return R.drop(index=w["index"].values[bad]).reset_index(drop=True), rem.reset_index(drop=True)


def drop_listed(R, rem):
    """同梱の一覧（method_id, ck, rt_min）の行を外す。同じ組が 2 行ある時は、一覧の行の数だけ外す"""
    key = lambda t: list(zip(t["method_id"], t["ck"], [repr(float(x)) for x in t["rt_min"]]))
    need = collections.Counter(key(rem))
    keep = np.ones(len(R), bool)
    for i, k in enumerate(key(R)):
        if need.get(k, 0) > 0:
            need[k] -= 1; keep[i] = False
    left = sum(need.values())
    if left:
        raise SystemExit("wiczling_removed.csv.gz の %d 行が、作った表に見つからない（元のファイルの版が違うかもしれない）" % left)
    return R[keep].reset_index(drop=True)


def phase_norm(p):
    p = str(p).strip()
    if p in ("C18", "C30", "C28"):
        return "C18"
    if p in ("C8", "CN", "EP", "F"):
        return p
    if p.lower() == "phenyl":
        return "Phenyl"
    if p in ("C4", "C5", "C3", "C1"):
        return "short"
    return "other"


def featurize(name, rows, work, sdf=None):
    """rows: [(id, smiles)] → {id: 特徴量}"""
    out = os.path.join(work, name + ".jsonl")
    if sdf:
        C.node("featurize.cjs", "sdf", sdf, out, "PUBCHEM_COMPOUND_CID")
    else:
        p = os.path.join(work, name + ".tsv")
        with open(p, "w", encoding="utf-8", newline="\n") as f:
            for i, s in rows:
                f.write("%s\t%s\n" % (i, s))
        C.node("featurize.cjs", "tsv", p, out)
    res = {}
    for line in open(out, encoding="utf-8"):
        r = json.loads(line)
        if r.get("ok") and r.get("inchikey"):
            res[r["id"]] = r
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--out", default=os.path.join(C.WORK, "base_from_raw"))
    ap.add_argument("--reclean", action="store_true", help="Wiczling の掃除を、いまの js/features.js の規則で判定し直す（既定は同梱の一覧で外す）")
    A = ap.parse_args()
    RAW, OUT = os.path.abspath(A.raw), os.path.abspath(A.out)
    work = os.path.join(OUT, "_features")
    os.makedirs(work, exist_ok=True)
    rp = lambda *a: os.path.join(RAW, *a)
    desc, grp, ion = feature_names()

    # ---- 構造の特徴量（Node + RDKit.js）
    man = pd.read_csv(os.path.join(C.BASE, "names_manual.tsv"), sep="\t", dtype=str, keep_default_na=False)
    web = pd.read_csv(os.path.join(C.BASE, "names_weber.tsv"), sep="\t", dtype=str, keep_default_na=False)
    mc = pd.read_csv(rp("mcart_msd_zenodo", "enamine_480.csv"))
    wz_dirs = sorted(d for d in glob.glob(rp("wiczling_osf", "*")) if os.path.exists(os.path.join(d, "5-smiles.csv")))
    wsm = pd.read_csv(os.path.join(wz_dirs[0], "5-smiles.csv"))
    zfiles = sorted(p for p in glob.glob(rp("zhang2024_scidb", "Dataset *.xlsx")) if os.path.basename(p)[8:10] in ZHANG_COLUMN)
    import openpyxl
    zsmi = []
    for p in zfiles:
        R = list(openpyxl.load_workbook(p, read_only=True, data_only=True)["RT"].iter_rows(values_only=True))
        hd = [("" if c is None else str(c).replace("\n", " ")) for c in R[0]]
        i_smi = next(i for i, h in enumerate(hd) if "SMILES" in h)
        zsmi += [str(r[i_smi]).replace("\xa0", "").strip() for r in R[1:] if r[i_smi]]
    zsmi = list(dict.fromkeys(zsmi))
    C.log("構造の特徴量を計算する（SMRT の SD ファイルが大半）")
    f_smrt = featurize("smrt", None, work, sdf=rp("smrt_figshare", "SMRT_dataset.sdf"))
    f_man = featurize("manual", list(zip(man["name"], man["smiles"])), work)
    f_web = featurize("weber", list(zip(web["id"], web["smiles"])), work)
    f_mc = featurize("mcart", [("mcart_%d" % i, s) for i, s in enumerate(mc["Smiles"])], work)
    f_wz = featurize("wiczling", [(str(int(a)), str(b).strip()) for a, b in zip(wsm["METID"], wsm["Smiles"])], work)
    f_zh = featurize("zhang", [(s, s) for s in zsmi], work)

    comp = {}

    def reg(r):
        ck = r["inchikey"][:14]
        if ck not in comp:
            comp[ck] = r
        return ck

    methods, rows = [], []
    hsm = pd.read_excel(rp("hsm2_mendeley", "HSM2_Database.xlsx"), sheet_name="Column Parameters").iloc[:, :15]
    hsm["Name"] = hsm["Name"].astype(str).str.strip()
    hsm["phase"] = hsm["Phase"].map(phase_norm)
    for c in HSM_COLS + ["kEB"]:
        hsm[c] = pd.to_numeric(hsm[c], errors="coerce")
    first = hsm.drop_duplicates("Name").set_index("Name")              # 同じ名前の行が 2 つある時は、先の行の値（学習の時と同じ）
    byid = {"hsm2_%s" % i: n for i, n in zip(hsm["ID"], hsm["Name"])}
    means = hsm.groupby("phase")[HSM_COLS + ["kEB"]].median()
    cols = {c["id"]: c["name"] for c in json.load(open(os.path.join(C.WEIGHTS, "columns.json"), encoding="utf-8"))["columns"]}

    def colrec(cid, match):
        row = first.loc[byid[cid]]
        return dict(column_id=cid, column_name=cols[cid], column_match=match, phase=row["phase"], **{c: float(row[c]) for c in HSM_COLS}, logkEB=float(np.log10(row["kEB"])))

    def add_method(src, mid, col, note, **kw):
        base = dict(method_id=mid, source=src, **col)
        base.update(kw)
        base.setdefault("fixed_cal", 0)
        base["exclude"] = 0
        base["note"] = note
        methods.append(base)

    # 1. SMRT（Apache 2.0）
    smrt = pd.read_csv(rp("smrt_figshare", "SMRT_dataset.csv"), sep=";")
    add_method("smrt_figshare", "smrt", colrec(*SMRT_COLUMN), NOTE["smrt_figshare"], **SMRT_METHOD)
    for cid, rt in zip(smrt["pubchem"].astype(str), smrt["rt"]):
        r = f_smrt.get(cid)
        if r is not None:
            rows.append(("smrt", reg(r), rt / 60.0, np.nan))
    # 2. HSM2（CC BY 4.0）: 551 カラム × 試験溶質 16、等組成 50% アセトニトリル（パラメータからの再構成）
    name2ck = {nm.lower(): reg(r) for nm, r in f_man.items()}
    sol = pd.read_excel(rp("hsm2_mendeley", "HSM2_Database.xlsx"), sheet_name="Solute Parameters")
    sol = sol.rename(columns={sol.columns[0]: "name"})
    sol_rows = [(name2ck[str(s["name"]).lower()], [float(s[c]) for c in ["h", "b", "a", "k", "v", "d"]]) for _, s in sol.iterrows() if str(s["name"]).lower() in name2ck]
    eb = name2ck["ethylbenzene"]
    for _, c in hsm.iterrows():
        if not np.isfinite(c["kEB"]) or c[HSM_COLS].isna().any():
            continue
        mid = "hsm2_%s" % c["ID"]
        col = colrec("hsm2_%s" % first.loc[c["Name"], "ID"], "exact")
        note = NOTE["hsm2_mendeley"]
        if col["column_id"] != mid:
            note += "。注意：このカラムは HSM2 の表で同じ名前の行が 2 つあり、学習ではカラムの性質の値（H〜D・logkEB）に、同じ名前の先の行（%s）の値が入っている（再現のためそのまま。保持の値はこのカラム自身の値から再構成）" % col["column_id"]
        col.update(column_id=mid, column_name=cols[mid], column_match="exact" if col["column_id"] == mid else "exact_same_name_first")
        add_method("hsm2_mendeley", mid, col, note, length_mm=np.nan, id_mm=np.nan, particle_um=np.nan, temp_C=35.0, flow_mL_min=np.nan, t0_min=np.nan,
                   pH_weak=2.8, frac_acn=1.0, add_formic=0, add_acetic=0, add_tfa=0, add_ammonium=0, add_basic=0, add_phosphate=1, gradient="", isocratic_phi=0.5)
        lk = float(np.log10(c["kEB"]))
        rows.append((mid, eb, np.nan, lk))
        colp = [float(c[x]) for x in HSM_COLS]
        for ck, sp in sol_rows:
            rows.append((mid, ck, np.nan, lk + float(np.dot(sp, colp))))
    # 2b. Weber（CC BY 4.0）: 105 化合物 × 割合 × 温度
    wd = pd.read_csv(rp("weber_isocratic_mendeley", "RetentionData"), header=None, names=["cid", "w", "phi", "temp", "k"])
    wd = wd[wd["k"] > 0]
    wd["logk"] = np.log10(wd["k"])
    wg = wd.groupby(["cid", "phi", "temp"], as_index=False)["logk"].mean()
    wcol = colrec(*WEBER_COLUMN)
    for (phi, temp), s in wg.groupby(["phi", "temp"]):
        mid = "weber_p%05.3f_T%d" % (phi, temp)
        add_method("weber_isocratic_mendeley", mid, dict(wcol), NOTE["weber_isocratic_mendeley"] + "。カラムの性質は、HSM2 の表で同じ固定相の粒径違いの製品の値（%s）を使った" % wcol["column_name"],
                   length_mm=50, id_mm=2.1, particle_um=1.7, temp_C=float(temp), flow_mL_min=0.35, t0_min=np.nan, pH_weak=2.1, frac_acn=1.0,
                   add_formic=0, add_acetic=0, add_tfa=0, add_ammonium=0, add_basic=0, add_phosphate=1, gradient="", isocratic_phi=float(phi))
        for cid, lk in zip(s["cid"], s["logk"]):
            r = f_web.get(str(int(cid)))
            if r is not None:
                rows.append((mid, reg(r), np.nan, float(lk)))
    # 2c. MCaRT（CC BY 4.0）: 480 化合物 × 4 カラム × 2 緩衝液
    for colname in mc.columns[1:]:
        c, buf = colname.split("-")
        ph, t0, cname = MCART_COLUMN[c]
        mid = "mcart_%s_%s" % (c, buf)
        col = dict(column_id="", column_name=cname, column_match="none", phase=ph, **{k: float(means.loc[ph, k]) for k in HSM_COLS}, logkEB=float(np.log10(means.loc[ph, "kEB"])))
        add_method("mcart_msd_zenodo", mid, col, NOTE["mcart_msd_zenodo"], length_mm=np.nan, id_mm=np.nan, particle_um=np.nan, temp_C=40.0, flow_mL_min=0.4, t0_min=t0,
                   pH_weak=2.0 if buf == "TFA" else 6.8, frac_acn=1.0, add_formic=0, add_acetic=0, add_tfa=int(buf == "TFA"), add_ammonium=int(buf == "NH4"),
                   add_basic=0, add_phosphate=0, gradient=json.dumps([[0, 0.05], [5, 0.85]]), isocratic_phi=np.nan)
        for i, v in enumerate(mc[colname].astype(str)):
            if "*" in v:
                continue
            try:
                rt = float(v)
            except ValueError:
                continue
            r = f_mc.get("mcart_%d" % i)
            if r is not None and np.isfinite(rt):
                rows.append((mid, reg(r), rt, np.nan))
    # 2d. Wiczling グループ（OSF、CC BY 4.0）: 300 化合物 × 5 カラム × 84 実験
    for oid, (cid_, match) in WICZLING_COLUMN.items():
        fs = sorted(glob.glob(rp("wiczling_osf", oid, "1-*.csv")))
        if not fs:
            C.log("Wiczling %s が無い（飛ばす）" % oid); continue
        d = pd.read_csv(fs[0])
        d = d[np.isfinite(d["RT"]) & np.isfinite(d["Area"])]
        d = d.sort_values(["METID", "EXPID", "Area"], ascending=[True, True, False])
        top = d.groupby(["METID", "EXPID"]).head(2).copy()
        top["rank"] = top.groupby(["METID", "EXPID"]).cumcount()
        a1 = top[top["rank"] == 0].set_index(["METID", "EXPID"])
        a2 = top[top["rank"] == 1].set_index(["METID", "EXPID"])[["RT", "Area"]].rename(columns={"RT": "RT2", "Area": "Area2"})
        a1 = a1.join(a2)
        amb = (a1["Area2"] > 0.5 * a1["Area"]) & ((a1["RT2"] - a1["RT"]).abs() > 0.3)      # 候補のピークが 2 本あって決められない組は外す
        a1 = a1[~amb].reset_index()
        col = colrec(cid_, match)
        for exp, s in a1.groupby("EXPID"):
            r0 = s.iloc[0]
            mid = "wz_%s_%02d" % (oid, int(exp))
            buf = "bicarb" if r0["pHs"] in (6.8, 10.5) else "acetate" if r0["pHs"] in (4.9, 5.8) else "formate"
            add_method("wiczling_osf", mid, dict(col), NOTE["wiczling_osf"], length_mm=50, id_mm=3.0, particle_um=2.5, temp_C=float(r0["Temp"]), flow_mL_min=float(r0["F"]),
                       t0_min=float(r0["to"]), pH_weak=float(r0["pHs"]), frac_acn=1.0 if str(r0["Mod"]).strip() == "ACN" else 0.0,
                       add_formic=0, add_acetic=0, add_tfa=0, add_ammonium=int(buf != "bicarb"), add_basic=int(buf == "bicarb"), add_phosphate=0,
                       gradient=json.dumps([[float(r0["td"]), float(r0["fio"])], [float(r0["td"] + r0["tg"]), float(r0["fik"])]]), isocratic_phi=np.nan, fixed_cal=1)
            for metid, rt in zip(s["METID"], s["RT"] - r0["te"]):
                if int(metid) in WZ_DROP_METID:                              # 1) 同定できない化合物（0.2 から）
                    continue
                r = f_wz.get(str(int(metid)))
                if r is not None:
                    rows.append((mid, reg(r), float(rt), np.nan))
    # 2e. Zhang ら（CC0）
    for p in zfiles:
        nn = os.path.basename(p)[8:10]
        wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
        S = [[("" if c is None else str(c).replace("\n", " ").strip()) for c in r] for r in wb["LC setups"].iter_rows(values_only=True)]
        kv = {r[0]: r[1] for r in S if r and r[0]}
        dims = [float(x) for x in re.findall(r"[\d.]+", kv.get("Column dimensions", ""))][:3]
        L, ID = max(dims[0], dims[1]), min(dims[0], dims[1])
        A_, B_ = kv.get("Mobile phase A", ""), kv.get("Mobile phase B", "")
        phiA = 0.1 if "methanol=90:10" in A_.replace(" ", "").lower() else 0.0
        gi = next(i for i, r in enumerate(S) if r and r[0].startswith("Gradient"))
        g = []
        for r in S[gi + 1:]:
            try:
                g.append((float(r[1]), float(r[2]), float(r[3])))
            except (ValueError, IndexError):
                pass
        bmax = max(x[2] for x in g); im = max(i for i, x in enumerate(g) if x[2] == bmax)
        prog = [[t, round(phiA + (1 - phiA) * b / 100.0, 4)] for t, _, b in g[:im + 1]]
        al = A_.lower()
        pH = 6.8 if "ammonium acetate" in al and "formic" not in al else 2.7 if ("0.1% formic" in al and "ammonium" not in al) else 3.0 if "0.1% formic" in al else 3.7
        col = colrec(*ZHANG_COLUMN[nn])
        note = "A: %s / B: %s。pH は添加剤からの見積もり。死時間は表の記載" % (A_[:60], B_[:40])
        if col["column_match"] == "approx":
            note += "。カラムの性質は、HSM2 の表で同じ固定相の粒径違いの製品の値（%s）を使った" % col["column_name"]
        add_method("zhang2024_scidb", "zhang_%s" % nn, col, note, length_mm=L, id_mm=ID, particle_um=dims[2],
                   temp_C=float(kv.get(next(k for k in kv if k.startswith("Column temperature")), "nan")), flow_mL_min=g[0][1], t0_min=float(kv["Dead time (min)"]),
                   pH_weak=pH, frac_acn=1.0 if "acetonitrile" in B_.lower() else 0.0, add_formic=int("formic" in al), add_acetic=0, add_tfa=0,
                   add_ammonium=int("ammonium" in al), add_basic=0, add_phosphate=0, gradient=json.dumps(prog), isocratic_phi=np.nan)
        R = list(wb["RT"].iter_rows(values_only=True))
        hd = [("" if c is None else str(c).replace("\n", " ")) for c in R[0]]
        i_smi = next(i for i, h in enumerate(hd) if "SMILES" in h); i_rt = next(i for i, h in enumerate(hd) if h.startswith("RT"))
        for r in R[1:]:
            try:
                rt = float(r[i_rt])
            except (TypeError, ValueError):
                continue
            ft = f_zh.get(str(r[i_smi]).replace("\xa0", "").strip()) if r[i_smi] else None
            if ft is not None:
                rows.append(("zhang_%s" % nn, reg(ft), rt, np.nan))

    # ---- 書き出し（同梱の base_data/ と同じ形）
    os.makedirs(OUT, exist_ok=True)
    order = ["method_id", "source", "column_id", "column_name", "column_match", "phase"] + HSM_COLS + ["logkEB", "length_mm", "id_mm", "particle_um", "temp_C", "flow_mL_min",
             "t0_min", "pH_weak", "frac_acn", "add_formic", "add_acetic", "add_tfa", "add_ammonium", "add_basic", "add_phosphate", "gradient", "isocratic_phi", "fixed_cal", "exclude", "note"]
    pd.DataFrame(methods)[order].to_csv(os.path.join(OUT, "methods.csv"), index=False, encoding="utf-8", lineterminator="\n")
    R = pd.DataFrame(rows, columns=["method_id", "ck", "rt_min", "logk_iso"])
    pre = sorted(set(R["ck"]))
    # イオン化の規則の数と補正ずみの基の表は、標準の SMILES から数え直す（公開の重みを作った時と同じ。SD ファイルの構造から数えると、2 化合物で 1 つずれる）
    C.log("イオン化の規則の数と基の表を、標準の SMILES から数え直す")
    f_can = featurize("canonical", [(ck, comp[ck]["smiles"]) for ck in pre], work)
    for ck in pre:
        comp[ck] = dict(comp[ck], ion=f_can[ck]["ion"])
    # Wiczling の掃除（0.2 から）
    from lib import table as TB
    TB.load_par()
    mdf = pd.DataFrame(methods)
    _, rem_new = clean_wiczling(R, mdf, comp)
    p_rem = os.path.join(C.BASE, "wiczling_removed.csv.gz")
    rem_old = pd.read_csv(p_rem, float_precision="round_trip", dtype={"method_id": str, "ck": str}) if os.path.exists(p_rem) else None
    if rem_old is not None:
        ko = collections.Counter(zip(rem_old["method_id"], rem_old["ck"], rem_old["rt_min"].map(repr)))
        kn = collections.Counter(zip(rem_new["method_id"], rem_new["ck"], rem_new["rt_min"].map(repr)))
        C.log("掃除の判定: 同梱の一覧 %d 行、いまの規則 %d 行（一覧だけ %d・いまの規則だけ %d）" % (sum(ko.values()), sum(kn.values()), sum((ko - kn).values()), sum((kn - ko).values())))
    if A.reclean or rem_old is None:
        R, rem = clean_wiczling(R, mdf, comp)
    else:
        R, rem = drop_listed(R, rem_old), rem_old
    rem.to_csv(os.path.join(OUT, "wiczling_removed.csv.gz"), index=False, encoding="utf-8", lineterminator="\n", compression=dict(method="gzip", mtime=0))
    R.to_csv(os.path.join(OUT, "rows.csv.gz"), index=False, encoding="utf-8", lineterminator="\n", compression=dict(method="gzip", mtime=0))
    used = sorted(set(R["ck"]))
    from lib.table import ION_TAB
    # 順番だけに使う出所の化合物（同梱の rank_rows.csv.gz）も、化合物の表に入れる（同梱の compounds.csv.gz から写す）
    p_rr, su = os.path.join(C.BASE, "rank_rows.csv.gz"), set(used)
    rk = [ck for ck in sorted(set(pd.read_csv(p_rr, dtype={"ck": str})["ck"])) if ck not in su] if os.path.exists(p_rr) else []
    T = pd.DataFrame([[ck, comp[ck]["smiles"]] + comp[ck]["d"] + comp[ck]["g"] + comp[ck]["ion"] + [1, comp[ck]["fp"]] for ck in used],
                     columns=["ck", "smiles"] + ["d_" + x for x in desc] + ["g_" + x for x in grp] + ["ion_" + x for x in list(ion) + ION_TAB] + ["ion_ok", "fp"])
    if rk:
        B0 = pd.read_csv(os.path.join(C.BASE, "compounds.csv.gz"), float_precision="round_trip", dtype={"ck": str, "smiles": str, "fp": str}, keep_default_na=False)
        T = pd.concat([T, B0[B0["ck"].isin(rk)]], ignore_index=True).sort_values("ck", kind="stable").reset_index(drop=True)
    for f in ["rank_methods.csv", "rank_rows.csv.gz", "rank_massbank_records.csv.gz"]:
        if os.path.exists(os.path.join(C.BASE, f)):
            shutil.copyfile(os.path.join(C.BASE, f), os.path.join(OUT, f))
    T.to_csv(os.path.join(OUT, "compounds.csv.gz"), index=False, encoding="utf-8", lineterminator="\n", compression=dict(method="gzip", mtime=0))
    st = [[nm, r["smiles"], r["inchikey"]] + r["d"] + r["g"] + r["ion"] for nm, r in f_man.items() if nm not in ("arginie", "p-nitrophenol")]
    pd.DataFrame(st, columns=["name", "smiles", "inchikey"] + ["d_" + x for x in desc] + ["g_" + x for x in grp] + ["ion_" + x for x in list(ion) + ION_TAB]).to_csv(
        os.path.join(OUT, "stock.csv"), index=False, encoding="utf-8", lineterminator="\n")
    # 名前の索引の材料（出所の表の名前と構造のまま）
    nm = [(n, s, "stock") for n, s in zip(man["name"], man["smiles"])] + [(n, s, "weber") for n, s in zip(web["name"], web["smiles"])]
    for d in sorted(glob.glob(rp("wiczling_osf", "*"))):
        fn, fs_ = os.path.join(d, "4-compounds-names.csv"), os.path.join(d, "5-smiles.csv")
        if os.path.exists(fn) and os.path.exists(fs_):
            a, b = pd.read_csv(fn), pd.read_csv(fs_)
            key = [c for c in a.columns if c in b.columns]
            ncol = [c for c in a.columns if "name" in c.lower()]; scol = [c for c in b.columns if "smiles" in c.lower()]
            mm = a.merge(b, on=key[0])
            nm += [(n, s, "wiczling") for n, s in zip(mm[ncol[0]], mm[scol[0]])]
            break
    R0 = list(openpyxl.load_workbook(zfiles[0], read_only=True, data_only=True)["RT"].iter_rows(values_only=True))
    hd = [("" if c is None else str(c).replace("\n", " ")) for c in R0[0]]
    i_smi = next(i for i, h in enumerate(hd) if "SMILES" in h); i_nm = next((i for i, h in enumerate(hd) if "name" in h.lower()), None)
    if i_nm is not None:
        nm += [(r[i_nm], str(r[i_smi]).replace("\xa0", "").strip(), "zhang") for r in R0[1:] if r[i_smi] and r[i_nm]]
    pd.DataFrame(nm, columns=["name", "smiles", "source"]).to_csv(os.path.join(OUT, "names.csv.gz"), index=False, encoding="utf-8", lineterminator="\n",
                                                                compression=dict(method="gzip", mtime=0))
    for f in ["names_manual.tsv", "names_weber.tsv", "names_exclude.tsv", "retention_form.json"]:
        shutil.copyfile(os.path.join(C.BASE, f), os.path.join(OUT, f))
    C.log("できた: 分析法 %d、測定 %d、化合物 %d（うち順番だけの出所の化合物 %d）→ %s" % (len(methods), len(R), len(T), len(rk), OUT))


if __name__ == "__main__":
    main()
