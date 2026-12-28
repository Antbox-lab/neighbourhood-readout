#!/usr/bin/env python3
"""112 n × ST 标定面：采样设置（点数 n、终点拉伸 ST）怎样把 c 从 C2D(s2) 拉开。

不给新公式，先量三件事：
  1) 固定 n，c 随 ST 怎么走（是幂律还是饱和）；
  2) 固定 ST，c 随 n 怎么走；
  3) 两者能否写成 c = C2D(s2) · h(ST) · g(n)（对数可加），还是必须带交互项（=不可分，只能插值）。

口径：STEPS 固定 40（拍数不变，c 的上界才恒为 39），K=12，标量标准化，沿全局 PCA1。
用法：python3 脚本/112_n与ST标定.py [--quick]
"""
import os
import sys
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import importlib.util as _iu

_sp = _iu.spec_from_file_location("c63", os.path.join(HERE, "63_c判据.py"))
C63 = _iu.module_from_spec(_sp)
_sp.loader.exec_module(C63)

K = C63.K
STEPS = 40
NS = [800, 1500, 3000, 6000, 12000]
STS = [5.0, 10.0, 20.0, 40.0, 80.0]
C2D = np.array(C63.C2D_2M)          # (cmax, k, x0)
ST_REF = 40.0
N_REF = 3000


def g_iso(n, rng):
    return rng.normal(size=(n, 3))


def g_helix(n, rng, w=0.05):
    t = rng.uniform(0, 4 * np.pi, n)
    T = np.c_[-np.sin(t), np.cos(t), np.full(n, 0.6)]
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    N = np.c_[-np.cos(t), -np.sin(t), np.zeros(n)]
    B = np.cross(T, N)
    a = rng.uniform(0, 2 * np.pi, n)
    r = w * np.sqrt(rng.uniform(0, 1, n))
    return np.c_[np.cos(t), np.sin(t), 0.6 * t] + (r * np.cos(a))[:, None] * N + (r * np.sin(a))[:, None] * B


def g_shell(n, rng, R=1.25, sig=0.02):
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return v * R + rng.normal(scale=sig, size=(n, 3))


GEOS = [("各向同性", g_iso), ("螺旋带.05", g_helix), ("薄壳.02", g_shell)]


def run(ns, sts):
    rows = []
    for gname, gen in GEOS:
        for n in ns:
            rng = np.random.default_rng(112 + n)
            P0 = gen(n, rng)
            P = (P0 - P0.mean(0)) / P0.std()
            _, _, Vt = np.linalg.svd(P - P.mean(0), full_matrices=False)
            u = Vt[0]
            s2 = float(C63._s2(P))
            for ST in sts:
                c = float(C63._c_meas(P, u, k=K, steps=STEPS, stretch=ST))
                cmax, kk, x0 = C2D
                c2d = float(cmax / (1 + np.exp(-kk * (s2 - x0))))
                rows.append({"geo": gname, "n": n, "ST": ST, "s2": s2,
                             "c": c, "c2d": c2d,
                             "resid": c / c2d if c2d > 0 else float("nan")})
                print("  %-10s n=%-6d ST=%-5.1f s2=%.4f c=%.4f c2d=%.4f r=%.4f"
                      % (gname, n, ST, s2, c, c2d, rows[-1]["resid"]))
    return rows


def fit_additive(rows):
    """log resid = a + b·log(ST/40) + g·log(n/3000)  —— 可分（无交互）。"""
    X, y = [], []
    for r in rows:
        if not np.isfinite(r["resid"]) or r["resid"] <= 0:
            continue
        X.append([1.0, np.log(r["ST"] / ST_REF), np.log(r["n"] / N_REF)])
        y.append(np.log(r["resid"]))
    X = np.array(X)
    y = np.array(y)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    res = y - pred
    return {"coef": [float(v) for v in coef], "rmse_log": float(np.sqrt((res ** 2).mean())),
            "max_abs_log": float(np.abs(res).max())}


def fit_interact(rows):
    """再加一项 log(ST)·log(n) 交互，看残差掉多少。"""
    X, y = [], []
    for r in rows:
        if not np.isfinite(r["resid"]) or r["resid"] <= 0:
            continue
        ls, ln = np.log(r["ST"] / ST_REF), np.log(r["n"] / N_REF)
        X.append([1.0, ls, ln, ls * ln])
        y.append(np.log(r["resid"]))
    X = np.array(X)
    y = np.array(y)
    coef, *_ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    res = y - pred
    return {"coef": [float(v) for v in coef], "rmse_log": float(np.sqrt((res ** 2).mean())),
            "max_abs_log": float(np.abs(res).max())}


def per_geo_slope(rows):
    """每个几何：log c 对 log ST 的斜率（固定 n 内）、log c 对 log n 的斜率（固定 ST 内）。"""
    out = []
    for gname, _ in GEOS:
        sub = [r for r in rows if r["geo"] == gname]
        ns = sorted({r["n"] for r in sub})
        sts = sorted({r["ST"] for r in sub})
        sl_st, sl_n = [], []
        for n in ns:
            xs = [np.log(r["ST"] / ST_REF) for r in sub if r["n"] == n]
            ys = [np.log(r["c"]) for r in sub if r["n"] == n]
            if len(set(xs)) > 1:
                A = np.c_[np.ones(len(xs)), xs]
                co, *_ = np.linalg.lstsq(A, ys, rcond=None)
                sl_st.append(float(co[1]))
        for ST in sts:
            xs = [np.log(r["n"] / N_REF) for r in sub if r["ST"] == ST]
            ys = [np.log(r["c"]) for r in sub if r["ST"] == ST]
            if len(set(xs)) > 1:
                A = np.c_[np.ones(len(xs)), xs]
                co, *_ = np.linalg.lstsq(A, ys, rcond=None)
                sl_n.append(float(co[1]))
        out.append({"geo": gname, "slope_ST": sl_st, "slope_n": sl_n,
                    "s2_by_n": {str(r["n"]): round(r["s2"], 4) for r in sub}})
    return out


def main(argv):
    quick = "--quick" in argv
    ns = [N_REF] if quick else NS
    sts = [10.0, ST_REF, 80.0] if quick else STS
    print("112 n×ST 标定面：%d 几何 × %d n × %d ST，STEPS=%d" % (len(GEOS), len(ns), len(sts), STEPS))
    rows = run(ns, sts)
    fa = fit_additive(rows)
    print("\n可分拟合 log r = a + b·log(ST/40) + g·log(n/3000)：%s  rmse=%.4f"
          % (np.round(fa["coef"], 4).tolist(), fa["rmse_log"]))
    fi = None
    if not quick:
        fi = fit_interact(rows)
        print("加交互项 log(ST)·log(n)：%s  rmse=%.4f  残差降 %.1f%%"
              % (np.round(fi["coef"], 4).tolist(), fi["rmse_log"],
                 100 * (1 - fi["rmse_log"] / fa["rmse_log"])))
    out = {"rows": rows, "fit_additive": fa, "fit_interact": fi,
           "per_geo": per_geo_slope(rows), "K": K, "STEPS": STEPS,
           "ns": ns, "sts": sts, "c2d": C2D.tolist()}
    tag = "quick" if quick else "full"
    fp = os.path.join(os.path.dirname(HERE), "输出", "112_n与ST标定_%s.json" % tag)
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("JSON：%s" % fp)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
