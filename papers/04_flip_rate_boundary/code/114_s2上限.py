#!/usr/bin/env python3
"""114 s2 单变量的解释力上限：固定 s2 时 c 能散多宽。

不问"换个形状能不能更准"，先问"单靠 s2 最多能有多准"。
做法：把已有口径的样本并起来（105 的 38 格 + 112 在 ST=10 的 15 格），
对每个样本取 s2±W 窗口内所有样本的残差 d=c−c_2s，量这一窗的 sd——
那就是"在该 s2 附近、换一个几何，读数会差多少"，也是任何 s2-单变量函数的不可约误差。

若不可约 sd ≈ 0.03，则现在的 RMSE 0.0339 已到顶，重拟形状没有空间；
若不可约 sd ≈ 0.07+，则 0.0339 是"样本挤在 s2≈0.71 窄区"的假象，换形状也救不回来。
"""
import os
import sys
import json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import importlib.util as _iu

_sp = _iu.spec_from_file_location("c63", os.path.join(HERE, "63_c判据.py"))
C63 = _iu.module_from_spec(_sp)
_sp.loader.exec_module(C63)

C2D = np.array(C63.C2D_2M)
W3 = np.array(C63.W_S3)


def c2d(s2):
    a, k, x0 = C2D
    return a / (1.0 + np.exp(-k * (s2 - x0)))


def w_of(s3):
    return 1.0 / (1.0 + np.exp(W3[0] * (s3 - W3[1])))



def make_cloud(g, n):
    """复现 112 的三族点云（种子 112+n），标准化口径同 judge。"""
    rng = np.random.default_rng(112 + n)
    if g == "各向同性":
        P0 = rng.normal(size=(n, 3))
    elif g == "螺旋带.05":
        w = 0.05
        t = rng.uniform(0, 4 * np.pi, n)
        T = np.c_[-np.sin(t), np.cos(t), np.full(n, 0.6)]
        T /= np.linalg.norm(T, axis=1, keepdims=True)
        Nn = np.c_[-np.cos(t), -np.sin(t), np.zeros(n)]
        B = np.cross(T, Nn)
        a = rng.uniform(0, 2 * np.pi, n)
        r = w * np.sqrt(rng.uniform(0, 1, n))
        P0 = np.c_[np.cos(t), np.sin(t), 0.6 * t] + (r * np.cos(a))[:, None] * Nn + (r * np.sin(a))[:, None] * B
    elif g == "薄壳.02":
        v = rng.normal(size=(n, 3))
        v /= np.linalg.norm(v, axis=1, keepdims=True)
        P0 = v * 1.25 + rng.normal(scale=0.02, size=(n, 3))
    else:
        raise KeyError(g)
    return (P0 - P0.mean(0)) / P0.std()


def load_samples():
    rows = []
    # 105：38 格，已有 d 与族信息
    for r in json.load(open(os.path.join(ROOT, "输出", "105_层项.json"), encoding="utf-8"))["rows"]:
        rows.append({"src": "105", "name": r["case"], "s2": r["s2"], "s3": r["s3"], "q3": r["q3"],
                     "c": r["c"], "c2s": r["predD"], "d": r["c"] - r["predD"]})
    # 112：只取 ST=10（ST 会额外放大 c，混进来会污染散布）；s3/q3 现场重算（json 未存）
    for r in json.load(open(os.path.join(ROOT, "输出", "112_n与ST标定_full.json"), encoding="utf-8"))["rows"]:
        if r["ST"] != 10.0:
            continue
        P = make_cloud(r["geo"], r["n"])
        _, _, Vt = np.linalg.svd(P - P.mean(0), full_matrices=False)
        s3, q3 = C63._s3_q3(P, Vt[0], k=C63.K)
        s3, q3 = float(s3), float(q3)
        rows.append({"src": "112", "name": "%s n=%d" % (r["geo"], r["n"]), "s2": r["s2"], "s3": s3,
                     "q3": q3, "c": r["c"],
                     "c2s": float(c2d(r["s2"]) * (1.0 - w_of(s3) * q3 ** 2)), "d": float("nan")})
    for r in rows:
        if r["d"] != r["d"]:
            r["d"] = r["c"] - r["c2s"]
    return rows


def main(argv):
    rows = load_samples()

    print("样本 %d 件（105: %d、112: %d）"
          % (len(rows), sum(1 for r in rows if r["src"] == "105"), sum(1 for r in rows if r["src"] == "112")))
    print("s2 范围 %.3f–%.3f，残差 d 范围 %+.3f–%+.3f"
          % (min(r["s2"] for r in rows), max(r["s2"] for r in rows),
             min(r["d"] for r in rows), max(r["d"] for r in rows)))

    # 1) 局部窗口散布：每个样本取 s2±W 内其他样本的 d 的 sd
    W = 0.035
    loc = []
    s2s = np.array([r["s2"] for r in rows])
    ds = np.array([r["d"] for r in rows])
    for i, r in enumerate(rows):
        m = (np.abs(s2s - r["s2"]) <= W)
        m[i] = False
        if m.sum() >= 2:
            loc.append({"name": r["name"], "s2": r["s2"], "d": r["d"], "k": int(m.sum()),
                        "sd": float(ds[m].std(ddof=1)), "span": float(ds[m].max() - ds[m].min())})
    sd_med = float(np.median([x["sd"] for x in loc]))
    span_med = float(np.median([x["span"] for x in loc]))
    print("\n局部窗口 W=±%.3f：%d 件有邻居；残差 sd 中位 %.4f、span 中位 %.4f"
          % (W, len(loc), sd_med, span_med))

    # 2) 按 s2 分箱（宽 0.05）
    bins = []
    edges = np.arange(0.05, 0.85, 0.05)
    for lo in edges:
        sub = [r for r in rows if lo <= r["s2"] < lo + 0.05]
        if not sub:
            continue
        d = np.array([r["d"] for r in sub])
        bins.append({"lo": round(float(lo), 2), "n": len(sub), "c_mean": float(np.mean([r["c"] for r in sub])),
                     "d_mean": float(d.mean()), "d_sd": float(d.std(ddof=1)) if len(d) > 1 else float("nan"),
                     "d_max": float(d.max()), "d_min": float(d.min()),
                     "geos": sorted({r["name"].split(" ")[0] for r in sub})})
    print("\n--- s2 分箱（宽 0.05） ---")
    for b in bins:
        print("  [%.2f,%.2f) n=%-2d c=%.3f  d 均%+.3f sd=%.3f 跨度%+.3f..%+.3f  族:%s"
              % (b["lo"], b["lo"] + 0.05, b["n"], b["c_mean"], b["d_mean"], b["d_sd"],
                 b["d_min"], b["d_max"], ",".join(b["geos"])[:46]))

    # 3) 全域 RSS：现行 c_2s 在全部样本上的 RMSE
    dd = np.array([r["d"] for r in rows])
    print("\n全样本 RMSE %.4f、max %.4f" % (float(np.sqrt((dd ** 2).mean())), float(np.abs(dd).max())))

    # 4) s2 窄区（0.69–0.74，现有拟合集的集中区）内的 RMSE
    m = np.array([0.69 <= r["s2"] <= 0.74 for r in rows])
    d2 = np.array([r["d"] for r in rows])[m]
    print("窄区 s2∈[0.69,0.74]：%d 件、RMSE %.4f  ← 现在的 0.0339 读数来自这里"
          % (int(m.sum()), float(np.sqrt((d2 ** 2).mean()))))

    # 5) 不可约误差估计：窗内 sd 的均方根（pairs 风格的期望 rmse）
    sd_all = np.array([x["sd"] for x in loc])
    print("\n若 s2 单变量已用尽，期望 RMSE ≈ 窗口 sd 的均方根 = %.4f（中位 %.4f）"
          % (float(np.sqrt((sd_all ** 2).mean())), sd_med))

    # 6) 分族：螺旋（1D 薄带）vs 其余
    def is_helix(r):
        return "螺旋" in r["name"]
    hx = [r for r in rows if is_helix(r)]
    rest = [r for r in rows if not is_helix(r)]
    dh = np.array([r["d"] for r in hx]); dr = np.array([r["d"] for r in rest])
    print("\n--- 分族 ---")
    print("  螺旋族 %d 件：RMSE %.4f、d 均 %+.4f、范围 %+.3f..%+.3f"
          % (len(hx), float(np.sqrt((dh ** 2).mean())), float(dh.mean()), dh.min(), dh.max()))
    print("  其余   %d 件：RMSE %.4f、d 均 %+.4f、范围 %+.3f..%+.3f"
          % (len(rest), float(np.sqrt((dr ** 2).mean())), float(dr.mean()), dr.min(), dr.max()))
    # 低 s2（<0.60）全在螺旋/环带，看系统性符号
    low = [r for r in rows if r["s2"] < 0.60]
    print("  s2<0.60 的 %d 件：d 全为正？%s（%s）"
          % (len(low), all(r["d"] > 0 for r in low),
             ", ".join("%s %+.3f" % (r["name"].split(" ")[0], r["d"]) for r in low)))

    out = {"rows": rows, "helix_rmse": float(np.sqrt((dh ** 2).mean())),
           "rest_rmse": float(np.sqrt((dr ** 2).mean())),
           "helix_n": len(hx), "rest_n": len(rest), "local": loc, "bins": bins, "W": W,
           "sd_median": sd_med, "span_median": span_med,
           "rmse_all": float(np.sqrt((dd ** 2).mean())), "max_all": float(np.abs(dd).max()),
           "rmse_narrow": float(np.sqrt((d2 ** 2).mean())),
           "irreducible_rmse": float(np.sqrt((sd_all ** 2).mean()))}
    fp = os.path.join(ROOT, "输出", "114_s2上限.json")
    with open(fp, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    print("JSON：%s" % fp)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
