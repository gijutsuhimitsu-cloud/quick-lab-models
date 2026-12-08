# SPDX-License-Identifier: MIT
"""同梱の基礎データ（base_data/）を読む。

  methods.csv       1 行 = 1 つの分析法（カラムの性質・溶媒・勾配か等組成の割合・死時間・pH・温度）
  rows.csv.gz       1 行 = 1 つの測定（method_id, ck, rt_min または logk_iso）。並びは学習の時の並びのまま（並びが変わると木がわずかに変わる）
  compounds.csv.gz  1 行 = 1 つの化合物（ck = InChIKey の前半 14 文字）。js/features.js で計算した特徴量（記述子 41・官能基 56・イオン化の規則 30・
                    補正ずみの基の表 16〈pKa 8 個 ion_tab_pka_*・種類 8 個 ion_tab_type_*。酸 −1・塩基 +1・空き 0〉・指紋）
  rank_methods.csv・rank_rows.csv.gz  順番だけに使う出所（MassBank の CC BY・CC0 の記録、USGS TM 5-A12）の分析法と測定。形は methods.csv・rows.csv.gz と同じ。
                    グラフのモデル（train/gpu/）だけが読む。木のモデル（run.py）は読まない
  rank_massbank_records.csv.gz  MassBank の行のもとの記録（method_id・ck・accession・license）。出典の表示のための表で、学習の道具は読まない
小数は「round_trip」で読む（書いた値と 1 ビットも違わない値に戻すため）。
"""
import os, re, json
import numpy as np, pandas as pd
from . import common as C


ION_TAB = ["tab_pka_%d" % (i + 1) for i in range(8)] + ["tab_type_%d" % (i + 1) for i in range(8)]      # 補正ずみの基の表の列（ion_ のうしろ）


def feature_names():
    """js/features.js の DESC・GROUPS・ION の名前（並びは特徴量の並び）"""
    js = open(os.path.join(C.JS, "features.js"), encoding="utf-8").read()
    seg = lambda key: js[js.index(key):js.index("];", js.index(key))]
    desc = re.findall(r"'([A-Za-z0-9]+)'", seg("var DESC = ["))
    grp = re.findall(r"\['([a-z0-9_]+)',\s*'", seg("var GROUPS = ["))
    ion = re.findall(r"\['([a-z0-9_+]+)',\s*.*?,\s*'(?:acid|base|mod|perm\+)'", seg("var ION = ["))
    return desc, grp, ion


def read_csv(path, **kw):
    return pd.read_csv(path, float_precision="round_trip", encoding="utf-8", **kw)


def load_methods(path):
    md = read_csv(path, dtype={"method_id": str, "source": str, "column_id": str, "column_name": str, "gradient": str, "note": str})
    md["column_id"] = md["column_id"].fillna("")
    return md


def compounds_from_frame(T, desc, grp, ion):
    """compounds.csv の形の表 → {ck: dict(smiles, d, g, ion, ion_ok, fp)}"""
    D = T[["d_" + x for x in desc]].to_numpy(np.float64)
    G = T[["g_" + x for x in grp]].to_numpy(np.float64)
    I = T[["ion_" + x for x in list(ion) + ION_TAB]].to_numpy(np.float64)      # 規則ごとの数 30 ＋ 補正ずみの基の表 16
    ok = T["ion_ok"].to_numpy(int)
    comp = {}
    for i, (ck, smi, fp) in enumerate(zip(T["ck"], T["smiles"], T["fp"])):
        comp[ck] = dict(smiles=smi, d=D[i], g=G[i], ion=I[i], ion_ok=bool(ok[i]), fp=fp)
    return comp


def load_base(base=None):
    """→ (methods, rows, comp)"""
    base = base or C.BASE
    desc, grp, ion = feature_names()
    md = load_methods(os.path.join(base, "methods.csv"))
    rows = read_csv(os.path.join(base, "rows.csv.gz"), dtype={"method_id": str, "ck": str})
    T = read_csv(os.path.join(base, "compounds.csv.gz"), dtype={"ck": str, "smiles": str, "fp": str}, keep_default_na=False)
    want = ["ck", "smiles"] + ["d_" + x for x in desc] + ["g_" + x for x in grp] + ["ion_" + x for x in list(ion) + ION_TAB] + ["ion_ok", "fp"]
    if list(T.columns) != want:
        raise SystemExit("base_data/compounds.csv.gz の列が js/features.js の並びと合わない（特徴量の並びを変えたら、build_from_raw.py で作り直す）")
    return md, rows, compounds_from_frame(T, desc, grp, ion)


def load_rank(base=None):
    """順番だけに使う出所の (methods, rows)。無ければ空の表"""
    base = base or C.BASE
    pm, pr = os.path.join(base, "rank_methods.csv"), os.path.join(base, "rank_rows.csv.gz")
    if not (os.path.exists(pm) and os.path.exists(pr)):
        return None, None
    return load_methods(pm), read_csv(pr, dtype={"method_id": str, "ck": str})


def columns_table():
    return json.load(open(os.path.join(C.WEIGHTS, "columns.json"), encoding="utf-8"))


def load_par():
    from . import chromlib2 as c2
    return c2.load_par(os.path.join(C.BASE, "retention_form.json"))
