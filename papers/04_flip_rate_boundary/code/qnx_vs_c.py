#!/usr/bin/env python3
"""对外稿支撑实验：c（40 拍路径通量）与 1-Q_NX(K)（终点净位移）的换算。
Q_NX(K) 按 co-ranking 口径：同一批点，拉伸前 vs 拉伸到 ST 后的 K 近邻集合交集比例。
c 直接取 115 的实测值（同种子同参数）。
"""
import os
import sys
import json
import importlib.util as _iu
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
PAP = os.path.dirname(HERE)
DATA = os.path.join(PAP, "data")
sys.path.insert(0, HERE)

sp = _iu.spec_from_file_location("m115", os.path.join(HERE, "115_第二变量.py"))
M = _iu.module_from_spec(sp)
sp.loader.exec_module(M)

K = M.K
ST = 10.0

D = json.load(open(os.path.join(DATA, "115_第二变量.json"), encoding="utf-8"))
C = {r["name"]: r["c"] for r in D["rows"]}

rows = []
print("通量 vs 净位移：%d 组（K=%d、ST=%g）" % (len(M.GEOS), K, ST))
print("  %-12s %8s %8s %8s %8s" % ("件", "c(通量)", "1-Q_NX", "比值", "回返数"))
for name, gen in M.GEOS:
    P0 = gen(3000)
    P = (P0 - P0.mean(0)) / P0.std()
    _, _, Vt = np.linalg.svd(P - P.mean(0), full_matrices=False)
    u = Vt[0]
    Q = P + (ST - 1.0) * np.outer(P @ u, u)
    NP = cKDTree(P).query(P, k=K + 1)[1][:, 1:]
    NQ = cKDTree(Q).query(Q, k=K + 1)[1][:, 1:]
    inter = np.array([len(np.intersect1d(NP[i], NQ[i], assume_unique=False)) for i in range(len(P))])
    qnx = float((inter / K).mean())
    net = 1.0 - qnx
    c = C[name]
    rows.append({"name": name, "c": c, "qnx": qnx, "net": net, "ratio": c / net if net > 1e-9 else None})
    print("  %-12s %8.4f %8.4f %8.2f %8.2f" % (name, c, net, c / net, c * K / 1.0 * 0 + (c - net) * K))

cv = np.array([r["c"] for r in rows]); nv = np.array([r["net"] for r in rows])
print("\ncorr(c, 1-Q_NX) = %+.3f" % float(np.corrcoef(cv, nv)[0, 1]))
print("c / (1-Q_NX)：中位 %.2f、范围 %.2f–%.2f"
      % (float(np.median(cv / nv)), float((cv / nv).min()), float((cv / nv).max())))
print("c 全部高于净位移：%s" % bool(np.all(cv > nv)))

out = {"rows": rows, "K": K, "ST": ST,
       "corr": float(np.corrcoef(cv, nv)[0, 1]),
       "ratio_median": float(np.median(cv / nv)),
       "ratio_min": float((cv / nv).min()), "ratio_max": float((cv / nv).max())}
fp = os.path.join(DATA, "qnx_vs_c.json")
json.dump(out, open(fp, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
print("JSON：%s" % fp)
