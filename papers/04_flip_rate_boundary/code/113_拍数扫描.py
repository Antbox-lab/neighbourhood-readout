#!/usr/bin/env python3
"""113 拍数扫描：c 是计数（随 STEPS−1 线性涨）还是强度量（趋于极限 / 每单位拉伸）。

c = mean(root)/k，root 是第 1..STEPS−1 拍的累计新邻居数，所以 c 的硬上界就是 STEPS−1（108）。
这一节只问一件事：**换拍数，c 是跟着拍数涨，还是趋于一个与拍数无关的极限？**

若趋于极限 → 那个极限才是 c 的强度量，现在的 40 拍读数只是它的一个采样，量纲口径要换。
若线性 → c 就是计数，必须始终带 STEPS 报告。

口径：K=12、标量标准化、沿全局 PCA1；ST∈{10,40} 各扫一遍（步长=(ST−1)/(STEPS−1) 由两者共同决定）。
"""
import os
import sys
import json
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import importlib.util as _iu

_sp = _iu.spec_from_file_location("c63", os.path.join(HERE, "63_c判据.py"))
C63 = _iu.module_from_spec(_sp)
_sp.loader.exec_module(C63)

K = C63.K
N = 3000
STEPSS = [5, 10, 20, 40, 80, 160]
STS = [10.0, 40.0]
C2D = np.array(C63.C2D_2M)


def g_iso(n, rng):
    return rng.normal(size=(n, 3))


def g_helix(n, rng, w=0.05):
    t = rng.uniform(0, 4 * np.pi, n)
    T = np.c_[-np.sin(t), np.cos(t), np.full(n, 0.6)]
    T /= np.linalg.norm(T, axis=1, keepdims=True)
    Nn = np.c_[-np.cos(t), -np.sin(t), np.zeros(n)]
    B = np.cross(T, Nn)
    a = rng.uniform(0, 2 * np.pi, n)
    r = w * np.sqrt(rng.uniform(0, 1, n))
    return np.c_[np.cos(t), np.sin(t), 0.6 * t] + (r * np.cos(a))[:, None] * Nn + (r * np.sin(a))[:, None] * B


def g_shell(n, rng, R=1.25, sig=0.02):
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    return v * R + rng.normal(scale=sig, size=(n, 3))


GEOS = [("各向同性", g_iso), ("螺旋带.05", g_helix), ("薄壳.02", g_shell)]


def sat(M, A, tau):
    return A * (1.0 - np.exp(-M / tau))


def run():
    rows = []
    for gname, gen in GEOS:
        rng = np.random.default_rng(113 + N)
        P0 = gen(N, rng)
        P = (P0 - P0.mean(0)) / P0.std()
        _, _, Vt = np.linalg.svd(P - P.mean(0), full_matrices=False)
        u = Vt[0]
        s2 = float(C63._s2(P))
        for ST in STS:
            for steps in STEPSS:
                c = float(C63._c_meas(P, u, k=K, steps=steps, stretch=ST))
                M = steps - 1
                rows.append({"geo": gname, "ST": ST, "steps": steps, "M": M, "s2": s2, "c": c,
                             "c_per_tick": c / M,
                             "c_per_stretch": c / (ST - 1.0),
                             "c_ratio_to_40": float("nan")})
                print("  %-10s ST=%-4g steps=%-4d M=%-4d c=%.4f  c/M=%.4f  c/(ST-1)=%.4f"
                      % (gname, ST, steps, M, c, rows[-1]["c_per_tick"], rows[-1]["c_per_stretch"]))
    # 补一列：相对 40 拍的比值
    for r in rows:
        ref = next((x["c"] for x in rows if x["geo"] == r["geo"] and x["ST"] == r["ST"] and x["steps"] == 40), None)
        if ref:
            r["c_ratio_to_40"] = r["c"] / ref
    return rows


def fit_laws(rows):
    """每个 (geo, ST)：拟饱和律 A(1−e^{−M/τ}) 与幂律 c=M^p·A'，报残差。"""
    out = []
    for gname, _ in GEOS:
        for ST in STS:
            sub = sorted([r for r in rows if r["geo"] == gname and r["ST"] == ST], key=lambda x: x["M"])
            M = np.array([r["M"] for r in sub], float)
            y = np.array([r["c"] for r in sub], float)
            rec = {"geo": gname, "ST": ST, "c_at_40": next(r["c"] for r in sub if r["M"] == 39)}
            try:
                po, _ = curve_fit(sat, M, y, p0=[y.max() * 1.2, 30.0], maxfev=20000)
                pred = sat(M, *po)
                rec["sat"] = {"A": float(po[0]), "tau": float(po[1]),
                              "rmse": float(np.sqrt(((y - pred) ** 2).mean())),
                              "c_inf": float(po[0])}
            except Exception as e:
                rec["sat"] = {"error": str(e)}
            A = np.c_[np.ones(len(M)), np.log(M)]
            co, *_ = np.linalg.lstsq(A, np.log(y), rcond=None)
            pred = np.exp(A @ co)
            rec["power"] = {"A": float(np.exp(co[0])), "p": float(co[1]),
                            "rmse": float(np.sqrt(((y - pred) ** 2).mean()))}
            out.append(rec)
    return out


def main(argv):
    print("113 拍数扫描：3 几何 × ST{10,40} × STEPS{%s}，n=%d" % (STEPSS, N))
    rows = run()
    fits = fit_laws(rows)
    print("\n=== 拟合 ===")
    for f in fits:
        s = f["sat"]; p = f["power"]
        print("  %-10s ST=%-4g 饱和 A=%.3f tau=%.1f rmse=%.4f | 幂律 p=%.3f rmse=%.4f | c(40)=%.4f"
              % (f["geo"], f["ST"], s.get("A", float("nan")), s.get("tau", float("nan")),
                 s.get("rmse", float("nan")), p["p"], p["rmse"], f["c_at_40"]))
    out = {"rows": rows, "fits": fits, "K": K, "N": N, "stepss": STEPSS, "sts": STS, "c2d": C2D.tolist()}
    fp = os.path.join(os.path.dirname(HERE), "输出", "113_拍数.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("JSON：%s" % fp)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
