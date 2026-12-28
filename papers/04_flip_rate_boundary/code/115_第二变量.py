#!/usr/bin/env python3
"""115 同 s3 同 q3、c 却差 0.17：第二变量是谁。

114 把全部误差压到螺旋族。105 的表里有一对现成的反例：
  薄管 w=0.30  s2=0.7381 s3=0.479 q3=0.404  c=0.8351
  螺旋 w=0.050 s2=0.7136 s3=0.477 q3=0.347  c=0.6646
s3 差 0.002、q3 差 0.057，c 差 0.17。s3 与 q3 都分不开这一对。

这一节在同一批几何上把 t_loc=s_perp/λ1（局部"横向散布 / 近邻间距"）一起量出来，
看它能不能分开——若能，c_2s 的层项就该换参数化，而不是继续用 s3。
"""
import os
import sys
import json
import numpy as np
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import importlib.util as _iu

_sp = _iu.spec_from_file_location("c63", os.path.join(HERE, "63_c判据.py"))
C63 = _iu.module_from_spec(_sp)
_sp.loader.exec_module(C63)

K = C63.K
N = 3000
C2D = np.array(C63.C2D_2M)
W3 = np.array(C63.W_S3)


def helix_band(n, w, sd=7):
    rng = np.random.default_rng(sd)
    t = rng.uniform(0, 4 * np.pi, n)
    T = np.c_[-np.sin(t), np.cos(t), np.full(n, 0.6)]
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    Nv = np.c_[-np.cos(t), -np.sin(t), np.zeros(n)]
    B = np.cross(T, Nv)
    a = rng.uniform(0, 2 * np.pi, n)
    r = w * np.sqrt(rng.uniform(0, 1, n))
    return np.c_[np.cos(t), np.sin(t), 0.6 * t] + (r * np.cos(a))[:, None] * Nv + (r * np.sin(a))[:, None] * B


def thin_tube3d(n, w, R=3.0, sd=9):
    rng = np.random.default_rng(sd)
    t = rng.uniform(-2.0, 2.0, n)
    th = rng.uniform(0, 2 * np.pi, n)
    r = R + w * rng.uniform(-1.0, 1.0, n)
    return np.c_[t, r * np.cos(th), r * np.sin(th)]


def band2d(n, w, R=3.0, sd=8):
    rng = np.random.default_rng(sd)
    t = rng.uniform(0, 2 * np.pi, n)
    r = R + w * rng.uniform(-1.0, 1.0, n)
    return np.c_[r * np.cos(t), r * np.sin(t), np.zeros(n)]


def plane(n, sd=73):
    rng = np.random.default_rng(sd)
    return np.c_[rng.uniform(-1, 1, n), rng.uniform(-1, 1, n), rng.normal(scale=0.008, size=n)]


def tloc(P, u, k=K):
    """t_loc = s_perp / λ1：横向散布相对近邻间距的倍数。"""
    sp = float(C63._s_perp(P, u, k))
    tr = cKDTree(P)
    d1, _ = tr.query(P, k=2)
    lam1 = float(d1[:, 1].mean())
    return sp, lam1, sp / lam1


def tu_of(P, u, k=K):
    """t_u = 横向散布 / 沿 u 方向的邻域散布。t_loc 用 3D 邻距当分母，此处换成沿轴邻距。"""
    sp = float(C63._s_perp(P, u, k))
    proj = P @ u
    tr = cKDTree(P)
    _, idx = tr.query(P, k=k + 1)
    idx = idx[:, 1:]
    su = float(np.mean([proj[idx[i]].std() for i in range(len(P))]))
    return sp, su, sp / su


def aloc(P, u, k=K):
    """a_loc = mean|v1·u|：局部第一主方向与拉伸轴的对齐度。
    薄管沿 x 展、u 就是 x → a_loc≈1；螺旋的物质切向 T 与 z 轴夹角恒 0.515 → a_loc≈0.51。"""
    tr = cKDTree(P)
    _, idx = tr.query(P, k=k + 1)
    idx = idx[:, 1:]
    vals = np.empty(len(P))
    for i in range(len(P)):
        nb = P[idx[i]] - P[idx[i]].mean(0)
        w_, v_ = np.linalg.eigh(nb.T @ nb)
        vals[i] = abs(v_[:, -1] @ u)
    return float(vals.mean()), float(vals.std())


GEOS = ([("螺旋 w=%.3f" % w, lambda n, w=w: helix_band(n, w)) for w in (0.003, 0.012, 0.030, 0.050, 0.120, 0.200)]
        + [("薄管 w=%.2f" % w, lambda n, w=w: thin_tube3d(n, w)) for w in (0.05, 0.15, 0.30, 0.60)]
        + [("环带 w=%.2f" % w, lambda n, w=w: band2d(n, w)) for w in (0.05, 0.40)]
        + [("平面", lambda n: plane(n))])


def main(argv):
    rows = []
    print("115 同 s3 同 q3 的第二变量：%d 组（n=%d、K=%d）" % (len(GEOS), N, K))
    for name, gen in GEOS:
        P0 = gen(N)
        P = (P0 - P0.mean(0)) / P0.std()
        _, _, Vt = np.linalg.svd(P - P.mean(0), full_matrices=False)
        u = Vt[0]
        s2 = float(C63._s2(P))
        s3, q3 = C63._s3_q3(P, u, k=K)
        sp, lam1, tl = tloc(P, u)
        sp2, su, tu = tu_of(P, u)
        al, al_sd = aloc(P, u)
        c = float(C63._c_meas(P, u, k=K))
        a, kk, x0 = C2D
        c2d = float(a / (1 + np.exp(-kk * (s2 - x0))))
        w_ = 1.0 / (1.0 + np.exp(W3[0] * (s3 - W3[1])))
        c2s = float(c2d * (1 - w_ * q3 ** 2))
        rows.append({"name": name, "s2": s2, "s3": float(s3), "q3": float(q3),
                     "s_perp": sp, "lam1": lam1, "t_loc": tl, "sigma_u": su, "t_u": tu,
                     "a_loc": al, "a_loc_sd": al_sd,
                     "c": c, "c2d": c2d,
                     "c2s": c2s, "d": c - c2s})
        print("  %-12s s2=%.4f s3=%.3f q3=%.3f t_u=%.2f a_loc=%.3f±%.3f c=%.4f c2s=%.4f d=%+.4f"
              % (name, s2, s3, q3, tu, al, al_sd, c, c2s, rows[-1]["d"]))

    # 找 s3/q3 都相近但 c 差大的对，看 t_loc
    print("\n--- 同 (s3,q3) 异 c：候选对 ---")
    pairs = []
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            a, b = rows[i], rows[j]
            if abs(a["s3"] - b["s3"]) < 0.06 and abs(a["q3"] - b["q3"]) < 0.10:
                pairs.append({"a": a["name"], "b": b["name"],
                              "ds3": abs(a["s3"] - b["s3"]), "dq3": abs(a["q3"] - b["q3"]),
                              "dc": abs(a["c"] - b["c"]),
                              "d_tloc": abs(a["t_loc"] - b["t_loc"]),
                              "t_loc_a": a["t_loc"], "t_loc_b": b["t_loc"]})
    pairs.sort(key=lambda x: -x["dc"])
    for p in pairs[:6]:
        print("  %-12s vs %-12s |Δs3|=%.3f |Δq3|=%.3f |Δc|=%.3f   t_loc %.2f vs %.2f（差 %.2f）"
              % (p["a"], p["b"], p["ds3"], p["dq3"], p["dc"], p["t_loc_a"], p["t_loc_b"], p["d_tloc"]))

    # t_loc 与残差的相关
    tl = np.array([r["t_loc"] for r in rows]); dd = np.array([r["d"] for r in rows])
    s3v = np.array([r["s3"] for r in rows]); q3v = np.array([r["q3"] for r in rows])
    def corr(x, y):
        return float(np.corrcoef(x, y)[0, 1])
    print("\n--- 相关性（n=%d） ---" % len(rows))
    tuv = np.array([r["t_u"] for r in rows])
    alv = np.array([r["a_loc"] for r in rows])
    print("  corr(t_loc,d)=%+.3f  corr(t_u,d)=%+.3f  corr(s3,d)=%+.3f  corr(q3,d)=%+.3f  corr(a_loc,d)=%+.3f"
          % (corr(tl, dd), corr(tuv, dd), corr(s3v, dd), corr(q3v, dd), corr(alv, dd)))
    s2v = np.array([r["s2"] for r in rows])
    print("  corr(a_loc,s2)=%+.3f  corr(a_loc,c)=%+.3f  corr(s2,c)=%+.3f"
          % (corr(alv, s2v), corr(alv, np.array([r["c"] for r in rows])), corr(s2v, np.array([r["c"] for r in rows]))))
    # 只用 t_loc 单变量拟合 d
    A = np.c_[np.ones(len(tl)), tl]
    co, *_ = np.linalg.lstsq(A, dd, rcond=None)
    res = dd - A @ co
    print("  d ≈ %.4f + %.4f·t_loc  残差 RMSE %.4f（原 d 的 RMSE %.4f）"
          % (co[0], co[1], float(np.sqrt((res ** 2).mean())), float(np.sqrt((dd ** 2).mean()))))
    A2 = np.c_[np.ones(len(tuv)), tuv]
    co2, *_ = np.linalg.lstsq(A2, dd, rcond=None)
    res2 = dd - A2 @ co2
    print("  d ≈ %.4f + %.4f·t_u    残差 RMSE %.4f" % (co2[0], co2[1], float(np.sqrt((res2 ** 2).mean()))))

    # 二维：c_2s 再用 a_loc 修正，看能否把 d 打散
    # 物理：拉伸沿 u 时，沿物质方向的分量只有 a_loc 倍 → 等效拉伸 f_eff = 1+(f-1)*a_loc
    cV = np.array([r["c"] for r in rows])
    cU = 1.0 - (1.0 - cV) ** 1.0  # 占位，下面直接做幂修正扫描
    print("\n--- c_2s 的 a_loc 幂修正扫描（c = c_2s / a_loc^p，p 扫 0..0.8）---")
    best = None
    for pp in np.arange(0.0, 0.85, 0.05):
        pred = np.array([r["c2s"] for r in rows]) / np.power(alv, pp)
        rm = float(np.sqrt(((cV - pred) ** 2).mean()))
        mx = float(np.max(np.abs(cV - pred)))
        if best is None or rm < best[1]:
            best = (float(pp), rm, mx)
        print("  p=%.2f  RMSE %.4f  max %.4f" % (pp, rm, mx))
    print("  最优 p=%.2f  RMSE %.4f  max %.4f（改前 RMSE %.4f）"
          % (best[0], best[1], best[2], float(np.sqrt(((cV - np.array([r['c2s'] for r in rows])) ** 2).mean()))))

    out = {"rows": rows, "pairs": pairs, "K": K, "N": N}
    fp = os.path.join(ROOT, "输出", "115_第二变量.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("JSON：%s" % fp)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
