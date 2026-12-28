#!/usr/bin/env python3
"""对外稿配图：翻面率 c 的可测边界（2×2）。
a 拍数饱和（强度量） b ST 弹性分族 c 单参数天花板与分族 d 局部候选量解释力
数据源：113_拍数.json / 112_n与ST标定_full.json / 114_s2上限.json / 115_第二变量.json
"""
import os
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

for f in ["/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc",
          "/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc"]:
    if os.path.exists(f):
        font_manager.fontManager.addfont(f)
plt.rcParams["font.family"] = "Noto Serif CJK SC"
plt.rcParams["axes.unicode_minus"] = False

HERE = os.path.dirname(os.path.abspath(__file__))
PAP = os.path.dirname(HERE)
L = os.path.join(PAP, "data")
OUT = os.path.join(PAP, "figures", "fig1_boundary.png")

D112 = json.load(open(os.path.join(L, "112_n与ST标定_full.json"), encoding="utf-8"))
D113 = json.load(open(os.path.join(L, "113_拍数.json"), encoding="utf-8"))
D114 = json.load(open(os.path.join(L, "114_s2上限.json"), encoding="utf-8"))
D115 = json.load(open(os.path.join(L, "115_第二变量.json"), encoding="utf-8"))

C1, C2, C3, C4 = "#c0392b", "#2471a3", "#27ae60", "#7d3c98"
fig, axs = plt.subplots(2, 2, figsize=(12.4, 9.2))

# ---- a 拍数：归一化到 40 拍 ----
ax = axs[0, 0]
geo_col = {"各向同性": C1, "薄壳.02": C2, "螺旋带.05": C3}
for geo in ["各向同性", "薄壳.02", "螺旋带.05"]:
    for ST, ls in [(10, "-"), (40, "--")]:
        rows = [r for r in D113["rows"] if r["geo"] == geo and r["ST"] == ST]
        rows.sort(key=lambda r: r["steps"])
        st = np.array([r["steps"] for r in rows], float)
        ra = np.array([r["c_ratio_to_40"] for r in rows])
        ax.plot(st, ra, ls, color=geo_col[geo], lw=1.7, marker="o", ms=4,
                label="%s ST=%d" % (geo, ST))
ax.axhspan(0.97, 1.03, color="#f9e79f", alpha=0.6, lw=0, label="±3% 带")
ax.axhline(1.0, color="#444", lw=1.0)
ax.set_xscale("log"); ax.minorticks_off()
ax.set_xticks([5, 10, 20, 40, 80, 160])
ax.set_xticklabels(["5", "10", "20", "40", "80", "160"])
ax.set_xlabel("拍数 STEPS（对数轴）"); ax.set_ylabel("c / c(40 拍)")
ax.set_title("a 拍数是刻度不是因子：40 拍已到 160 拍读数的 96.8–98.9%", fontsize=10.5)
ax.legend(fontsize=7, loc="lower right", ncol=2); ax.grid(alpha=0.3)

# ---- b ST 弹性分族 ----
ax = axs[0, 1]
sts = [10, 20, 40, 80]
# 从 112 rows 取 n=3000 三族
for geo, cl in [("各向同性", C1), ("薄壳.02", C2), ("螺旋带.05", C3)]:
    rows = [r for r in D112["rows"] if r["geo"] == geo and r["n"] == 3000]
    rows.sort(key=lambda r: r["ST"])
    x = np.array([r["ST"] for r in rows], float)
    y = np.array([r["c"] for r in rows])
    ax.plot(x, y, "-o", color=cl, lw=1.8, ms=6, label=geo)
    # 弹性 = d ln c / d ln ST
    b = np.polyfit(np.log(x / 40.0), np.log(y), 1)[0]
    ax.annotate("b=%.2f" % b, xy=(80, y[-1]), xytext=(84, y[-1]), fontsize=8.5, color=cl,
                va="center")
ax.set_xscale("log"); ax.minorticks_off()
ax.set_xticks([10, 20, 40, 80]); ax.set_xticklabels(["10", "20", "40", "80"])
ax.set_xlim(8, 105)
ax.set_xlabel("拉伸强度 ST（对数轴）"); ax.set_ylabel("c")
ax.set_title("b ST 是主因子，但弹性分族：面型 0.32–0.37、骨架型 0.09", fontsize=10.5)
ax.legend(fontsize=8, loc="upper left"); ax.grid(alpha=0.3)

# ---- c 单参数 s2：53 件与天花板 ----
ax = axs[1, 0]
R = D114["rows"]
s2 = np.array([r["s2"] for r in R]); cv = np.array([r["c"] for r in R])
cls = np.array([1 if r.get("cls") == "helix" else 0 for r in R])
# 若无 cls 字段，按 name 判螺旋
if cls.sum() == 0:
    cls = np.array([1 if ("螺旋" in str(r.get("name", "")) or "helix" in str(r.get("name", "")).lower()) else 0 for r in R])
xs = np.linspace(0.02, 0.80, 400)
ax.plot(xs, 1.2000 / (1 + np.exp(-8.901 * (xs - 0.6435))), "--", color="#777", lw=1.8,
        label="C2D：c 的单参数式 1.2 / (1 + exp(-8.9*(s2-0.6435)))")
m1 = cls == 1; m0 = cls == 0
ax.plot(s2[m0], cv[m0], "o", color=C2, ms=6.5, alpha=0.85, label="其余 44 件（RMSE 0.0272）")
ax.plot(s2[m1], cv[m1], "o", color=C1, ms=7.5, mfc="none", mew=1.8, label="螺旋/薄带 9 件（RMSE 0.0856）")
ax.axvspan(0.60, 0.72, color="#f9e79f", alpha=0.55, lw=0, label="负残差带")
ax.set_xlabel("s2（面内短轴/长轴比）"); ax.set_ylabel("c")
ax.set_title("c 单参数已到极限：全 53 件 RMSE 0.0431，地板 0.0315", fontsize=10.5)
ax.legend(fontsize=7.5, loc="upper left"); ax.grid(alpha=0.3)
ax.annotate("薄带/螺旋在 s2=0.66 只到 0.50；薄管在 s2=0.75 已到 0.85", xy=(0.70, 0.62), xytext=(0.14, 0.42),
            fontsize=8, arrowprops=dict(arrowstyle="->", color="#555", lw=1.0))

# ---- d 局部候选量解释力 ----
ax = axs[1, 1]
R2 = D115["rows"]
dd = np.array([r["d"] for r in R2])
for key, nm, mk, cl in [("t_loc", "t_loc = s_perp / 3D 邻距", "o", C1),
                        ("t_u", "t_u = s_perp / 沿轴邻距", "s", C2),
                        ("a_loc", "a_loc = |v1 * u|", "^", C3)]:
    arr = np.array([r[key] for r in R2])
    x = (arr - arr.min()) / (arr.max() - arr.min())
    ax.plot(x, dd, mk, color=cl, ms=6.5, alpha=0.85,
            label="%s（跨度 %.2f→%.2f）" % (nm, arr.min(), arr.max()))
ax.axhline(0, color="#444", lw=1.0)
ax.set_xlabel("候选量归一化到 [0,1]"); ax.set_ylabel("残差 d = c - c_2s")
ax.set_title("d 局部形状量已用尽：三个候选横向不动，d 仍满幅 0.29", fontsize=10.5)
ax.legend(fontsize=7.2, loc="lower left"); ax.grid(alpha=0.3)

fig.tight_layout()
fig.savefig(OUT, dpi=170, bbox_inches="tight")
print("PNG：%s" % OUT)
