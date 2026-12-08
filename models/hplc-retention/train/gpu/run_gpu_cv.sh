#!/bin/bash
# SPDX-License-Identifier: MIT
# GPU の計算機の中で回す（任意）: 化合物のかたまりの 4 分割での交差検証。グラフのモデルの精度の数字と、予測の幅（train_uncertainty_gnn.py）に要る。
# 2026-12-08 に、この写しを GCP の NVIDIA L4 1 枚で動かして約 1 時間 25 分（元の作業では約 2 時間）。aug.npz は run_gpu.sh と同じ物（分割ごとに、外した化合物の組は使わない）。
#   分割 k ごとに: 教師 2 本（分割 k の化合物を学習に使わない）→ 組を予測 → 小さいモデル（蒸留つき）。止める時期は選ばず、最後の周の重み。
#   GROUP=free DATA=gpu_data RUNS=runs bash run_gpu_cv.sh
# できる物: $RUNS/gSD_<GROUP>_f<k>_s0/pred.npy（その分割の外の予測）。手元で train_uncertainty_gnn.py gSD <GROUP> <DATA> <RUNS> <重みのフォルダ>。
set -e
cd "$(dirname "$0")"
PY="${PYTHON:-python3}"
G="${GROUP:-free}"; D="${DATA:-gpu_data}"; O="${RUNS:-runs}"
C=(--data "$D" --group "$G" --model gnn --graphs graphs_js.npz --select last)   # 配列にして、空白を含むパスでも分かれないように
# 0.2（版 K）から: 順番だけに使う出所（MassBank の CC BY・CC0 の記録、USGS）の行は、同じ分析法の中の順番だけを当てる（重み 0.15）。
# RANK_SRC= （空）にすると使わない（0.1 と同じ作り）
RANK_SRC="${RANK_SRC-massbank_free,usgs_tm5a12}"; RW=(); [ -n "$RANK_SRC" ] && RW=(--rank_w 0.15 --rank_src "$RANK_SRC")
for k in ${FOLDS:-0 1 2 3}; do
  for s in 0 1; do
    [ -f "$O/teach_${G}_f${k}_s$s/result.json" ] || "$PY" train_teacher.py "${C[@]}" "${RW[@]}" --fold $k --seed $s --epochs 40 --out "$O/teach_${G}_f${k}_s$s"
  done
  mkdir -p "$O/teach_${G}_f$k"
  "$PY" train_teacher.py "${C[@]}" --fold $k --aug "$D/aug.npz" --predict "$O/teach_${G}_f${k}_s0,$O/teach_${G}_f${k}_s1" --out "$O/teach_${G}_f$k"
  [ -f "$O/gSD_${G}_f${k}_s0/result.json" ] || "$PY" train_teacher.py "${C[@]}" "${RW[@]}" --fold $k --seed 0 --hid 128 --layers 4 --head 256 --epochs 30 --aug "$D/aug.npz" \
    --aug_y "$O/teach_${G}_f$k/aug_pred.npy" --aug_n 250000 --aug_w 0.5 --out "$O/gSD_${G}_f${k}_s0"
  date > "$O/DONE_f$k"
done
