# -*- coding: utf-8 -*-
"""63 节：c 判据工具

给定任意点云，输出：
  loc_dim   12 近邻 PCA 参与比（判薄厚 / 判维度）
  s_perp    12 近邻沿 PCA1 之外方向的散布中位数
  t_loc     sqrt(2 * s_perp * n)
  family    按 loc_dim 分档：1D薄管 / 2D / 3D+
  c_pred    用该族的 Hill 参数算出的预测值
  c_meas    实测（沿 PCA1 拉 S=10 倍，翻面率 / K）
  status    正常 / 亚薄管（w/lambda<1，预测偏高）

用法：
  python3 63_c判据.py <点云.npy>
  from 63_c判据 import judge
"""
import sys
import math
import numpy as np
from scipy.spatial import cKDTree

K, STEPS, ST = 12, 40, 10.0
# 74 节：68 的 T0=0.3891 是 T/T.mean() 后的相对量，脱离这批数据不成立，
# 所以 t_loc 的 Hill 从工具撤掉，3D 也改走 loc_dim（或 w/lambda）。
HILL_W_3D = (3.373, 1.276, 0.9449)   # (a, u0, cmax)，73 节：40 格 R2 0.99807
LOGI_3D = (18.185, 2.2282)
# 83 节：跨族横轴换 s2=σ2/σ1（四族 14 格合并，RMSE 0.0589、max 0.1164）
S2_CURVE = (1.10, 7.8084, 0.6179)              # 83 节：四族合并 RMSE 0.059、max 0.116
# 72 节：三档（0.002/0.755）撤回——过渡是连续斜坡，硬三档 RMSE 0.152、最大偏 0.44。
# 精确闭式是 w/lambda 的 Hill（R2 0.9995），但 w 在 w<lambda 时测不出来，
# 只给点云时退到 logistic(loc_dim)，精度约 0.05。
C_MAX = 0.7941
HILL_W = (2.109, 2.188)      # (a, u0)，自变量 u = w/lambda
LOGI_LD = (10.6831, 1.5422)  # (k, x0)，c = C_MAX/(1+exp(-k(ld-x0)))，72f 固定 cm 版
# 96 节：两机制并合 c = C2D(s2)*(1-q3^2)，薄层 25 格 RMSE 0.029、max 0.079。
# 只用 q3<0.02 的 16 格拟合 C2D；cmax 顶到 1.2 上界，s2>0.75 为外推区。
# 109：s2=sigma2/sigma1<=1 是硬上界，故 cmax 的物理含义是 c(s2=1) 而非自由参数；
#      实测 c(1) 随 K 变（K=6 1.016 / K=12 0.976 / K=48 0.85），报 cmax 须带 K。
C2D_2M = (1.2000, 8.901, 0.6435)   # (cmax, k, x0)
Q3_TILT = 0.40                     # q3 超过此值：拉伸主轴近乎垂直切平面，c 会被压低
# 105 节：厚族残差不是"缺一个 +0.12 的加性层项"，而是 (1-q3^2) 在厚层上不该整乘——
# q3 大有两个来源：取向失配（薄层，该惩罚）与层厚本身（厚层，不该惩罚）。
# w(s3)=1/(1+exp(k(s3-s0)))，薄层 w→1、厚层 w→0。k,s0 在 38 格上拟合。
# 效果：全部 38 格 RMSE 0.0647→0.0339；留出 6 格 0.0734→0.0277；排除左端 36 格 0.0274。
W_S3 = (18.219, 0.1608)            # (k, s0)，s3=s0 处 w=0.5


def _loc_dim(P, k=K):
    tr = cKDTree(P)
    _, idx = tr.query(P, k=k + 1)
    idx = idx[:, 1:]
    v = []
    for i in range(len(P)):
        A = P[idx[i]] - P[idx[i]].mean(0)
        ev = np.clip(np.linalg.eigvalsh(A.T @ A / len(A)), 1e-14, None)
        v.append(ev.sum() ** 2 / (ev ** 2).sum())
    return float(np.mean(v))


def _s_perp(P, u, k=K):
    tr = cKDTree(P)
    _, idx = tr.query(P, k=k + 1)
    sq = []
    for i in range(len(P)):
        Q = P[idx[i]] - P[idx[i]].mean(0)
        proj = Q @ u
        perp = Q - np.outer(proj, u)
        sq.append(np.sqrt((perp ** 2).sum(1).mean()))
    return float(np.median(sq))


def _c_meas(P, u, k=K, steps=STEPS, stretch=ST):
    n = len(P)
    proj = P @ u
    seen = [set() for _ in range(n)]
    root = np.zeros(n, int)
    prev = None
    for s in range(steps):
        f = 1.0 + (stretch - 1.0) * s / (steps - 1)
        Q = P + (f - 1.0) * np.outer(proj, u)
        _, idx = cKDTree(Q).query(Q, k=k + 1)
        idx = idx[:, 1:]
        if prev is None:
            for i in range(n):
                seen[i] |= set(idx[i].tolist())
            prev = idx
            continue
        for i in range(n):
            cur = set(idx[i].tolist())
            root[i] += len((cur - set(prev[i].tolist())) - seen[i])
            seen[i] |= cur
        prev = idx
    return float(np.mean(root) / k)


def _s2(P, k=K):
    """12 近邻协方差第二/第一奇异值比（83）。"""
    tr = cKDTree(P)
    _, idx = tr.query(P, k=k + 1)
    idx = idx[:, 1:]
    vals = []
    for i in range(len(P)):
        nb = P[idx[i]] - P[idx[i]].mean(0)
        sv = np.linalg.svd(nb, compute_uv=False)
        if sv[0] > 1e-12:
            vals.append(sv[1] / sv[0])
    return float(np.mean(vals))


def _s3_q3(P, u, k=K):
    """96 节：s3=σ3/σ1 与 q3=mean((法向·拉伸方向)^2)。"""
    tr = cKDTree(P)
    _, idx = tr.query(P, k=k + 1)
    idx = idx[:, 1:]
    s3v, q3v = [], []
    for i in range(len(P)):
        nb = P[idx[i]] - P[idx[i]].mean(0)
        w_, v_ = np.linalg.eigh(nb.T @ nb)
        sv = np.sqrt(np.clip(w_, 1e-18, None))
        if sv[-1] > 1e-12:
            s3v.append(sv[0] / sv[-1])
        q3v.append(float((v_[:, 0] @ u) ** 2))
    return float(np.mean(s3v)) if s3v else 0.0, float(np.mean(q3v))


def judge(P, axis=None, k=K, w=None, stretch=ST):
    P = np.asarray(P, float)
    # 68 节：改成标量标准化。逐列会改变各向异性，薄管被加厚，c 失真。
    P = (P - P.mean(0)) / P.std()
    U, S, Vt = np.linalg.svd(P - P.mean(0), full_matrices=False)
    u = Vt[0] if axis is None else np.asarray(axis, float) / np.linalg.norm(axis)
    ld = _loc_dim(P, k)
    sp = _s_perp(P, u, k)
    n = len(P)
    t = float(np.sqrt(2 * sp * n))
    tr = cKDTree(P)
    d1, _ = tr.query(P, k=2)
    lam1 = float(d1[:, 1].mean())
    # 72 节：骨架门先过（ld=1.000 六档全同，最稳）；再看有没有 w。
    # 注意 Hill(w/lam) 只对面型成立——双圆 w 也大，但它是骨架，必须被 ld 拦下。
    if ld < 1.30:
        fam = "1D骨架"
        c_pred = 0.002
        if n < 1500:
            st = ("1D 骨架（ld=%.3f）但 n=%d 偏少：71b 的 ld=1.000 是 n>=4000 测的，"
                  "点稀时实测可达 0.1-0.2" % (ld, n))
        else:
            st = "1D 骨架（ld=%.3f）：c≈0.002，不吃厚度（71b）" % ld
    elif w is not None and ld < 2.20:
        v = float(w) / lam1
        a, u0 = HILL_W
        c_pred = C_MAX * v ** a / (v ** a + u0 ** a)
        fam = "Hill_w"
        st = "2D 面 + w 已知：Hill(w/lam)，R2 0.9995，max 0.014（72）"
    elif ld < 2.20:
        # 83 节：横轴由 loc_dim 换成 s2=σ2/σ1，四族（螺旋/环带/薄管/环面）共用一条曲线。
        cm, kk2, x02 = S2_CURVE
        s2 = _s2(P, k)
        c_pred = min(cm / (1 + np.exp(-kk2 * (s2 - x02))), 1.0)
        fam = "logi_s2"
        st = ("只给点云：logistic(s2=σ2/σ1) s2=%.3f → %.3f，"
              "四族合并 RMSE 0.059、max 0.116（83）。近退化 2D 面附近 s2 会偏高" %
              (s2, c_pred))
    elif w is not None:
        v = float(w) / lam1
        a, u0, cm3 = HILL_W_3D
        c_pred = cm3 * v ** a / (v ** a + u0 ** a)
        fam = "Hill_w3"
        st = "3D 体 + w 已知：Hill(w/lam)，R2 0.9981，max 0.016（73）"
    else:
        kk3, x03 = LOGI_3D
        c_pred = 0.9449 / (1 + np.exp(-kk3 * (ld - x03)))
        fam = "logi_ld3"
        s2 = _s2(P, k)
        cm, kk2, x02 = S2_CURVE
        alt = min(cm / (1 + np.exp(-kk2 * (s2 - x02))), 1.0)
        st = ("3D 体、只给点云：logistic(loc_dim) %.3f（RMSE 0.063、max 0.32，74）；"
              "s2=%.3f 的曲线给 %.3f（83，跨族更稳）" % (c_pred, s2, alt))
    c_meas = _c_meas(P, u, k, stretch=stretch)
    try:
        s2v = _s2(P, k)
    except Exception:
        s2v = float("nan")
    # 96 节：两机制预测（仅薄层 s3<0.2 有支撑；厚族缺 +0.12 的加性项）
    try:
        s3v, q3v = _s3_q3(P, u, k)
    except Exception:
        s3v, q3v = float("nan"), float("nan")
    c2m = float("nan")
    if s2v == s2v:                                     # NaN-safe
        cm2, k2, x02 = C2D_2M
        c2m = float(min(cm2 / (1 + np.exp(-k2 * (s2v - x02))) * (1 - q3v ** 2), 1.0))
    # 105 节：c_2s = C2D(s2)*(1-w(s3)*q3^2)，厚层把 q3 惩罚收起。这是现在的默认读数。
    c2s = float("nan")
    if s2v == s2v and s3v == s3v and q3v == q3v:
        cm2, k2, x02 = C2D_2M
        kw3, sh3 = W_S3
        w_s3 = 1.0 / (1.0 + math.exp(kw3 * (s3v - sh3)))
        c2s = float(min(cm2 / (1 + math.exp(-k2 * (s2v - x02))) * (1 - w_s3 * q3v ** 2), 1.0))
    # 厚体层时 c_2m 仍是有效读数，只是带宽变大（±0.15），不置 nan——见 100 节边界
    note = ""
    if q3v == q3v and q3v > Q3_TILT:
        note = ("；q3=%.2f（拉伸主轴近乎垂直局部切平面）：本点云的 c 会被压低，"
                "按 logi_s2 读会偏高约 0.1–0.2，看 c_2s" % q3v)
    if s3v == s3v and s3v >= 0.20:
        note += ("；s3=%.2f 属厚体层：按 c_2s 读（105：厚层把 q3 惩罚收起），"
                "c_2m 是旧式、会低约 0.13" % s3v)
    if s3v == s3v and 0.45 <= s3v <= 0.55:
        note += ("；s3=%.2f 落在 0.45–0.55 带：螺旋 w=0.050 与螺旋 w=0.200 同为 s3≈0.48，"
                 "实测 c 差 0.21（105），本带 c_2s 误差可达 ±0.12" % s3v)
    # 110 节：随机族 s2 硬顶 0.784，故 s2>0.85 已出可达域，c 在规则构型上不连续，读数不可与随机族比较。
    # 112 节：ST 是主因子，体/壳 b≈0.30、薄带 b≈0.02；默认 ST=10，改 ST 须按族乘 (ST/10)^b。
    if stretch != ST:
        note += ("；ST=%g（默认 %g）：c 随 ST 幂律漂移（112：体/壳 b≈0.30、薄带 b≈0.02），"
                 "本案若按 ST=%g 读数，须乘 (%.3g/%.3g)^b 才能与默认档比较"
                 % (stretch, ST, stretch, stretch, ST))
    if s2v == s2v and s2v > 0.85:
        note += ("；s2>0.85 已超出随机族可达上限 0.784（110：260 个随机点云最大 0.784），"
                 "该点属规则/近规则构型，c 在此不连续（同一 s2 带内实测 0.37–1.24，1e-12 扰动即换答案 0.36），读数不可与随机族比较")
    # 108 节：s2 的读数里含一个 K 依赖的常数底座（K=12 时 0.756），几何信号只在于离它多远。
    if s2v == s2v and s2v >= 0.70:
        note += ("；s2=%.3f 已接近 K=12 的有限样本底座 0.756（108：纯各向同性随机点就给这个数），"
                 "几何信号只剩 s2−0.756；报 s2 须带 K" % s2v)
    # 106 节：c 本身随点数 n 涨，报告/比较 c 必须同 n；s2 在曲线陡峭段时误差更集中。
    if s2v == s2v and 0.45 <= s2v <= 0.80:
        note += ("；c 随点数 n 变（106：同几何 n 从 1000 到 12000 最多 +0.57），"
                 "比较 c 须同 n；s2 在 0.5–0.75 属曲线陡峭段，c_2s 误差可达 ±0.12")
    return {"n": int(n), "dim": int(P.shape[1]), "loc_dim": ld, "s2": s2v, "s3": s3v,
            "q3": q3v, "s_perp": sp,
            "t_loc": t, "family": fam, "c_pred": float(c_pred), "c_2m": c2m, "c_2s": c2s,
            "c_meas": c_meas,
            "dev": c_meas - float(c_pred), "w_over_lam": 2 * sp / lam1,
            "status": st + note}


if __name__ == "__main__":
    path = sys.argv[1]
    X = np.load(path)
    r = judge(X)
    for kk, vv in r.items():
        print("%-12s %s" % (kk, ("%.4f" % vv) if isinstance(vv, float) else vv))
