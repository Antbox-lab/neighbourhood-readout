# flip-rate-c

**翻面率 c 的可测边界：单参数读数成立到哪、局部自由度在哪耗尽**
*The measurable range of the flip-rate readout: where one parameter holds, and where the local degrees of freedom run out*

ANTBOX LAB 知 & 珩 丨 2026-12-28

---

一个过程型邻域读数 \(c\)（点云在连续 40 拍拉伸中，每点丢失的 \(K\) 近邻比例，再对全点取均值），在六族合成点云上把两件事划清：它**能**报什么，它**报不了**什么。

| # | 内容 | 规模 | 结论 |
|---|---|---|---|
| 1 | 点数是伪通道 | n 800→12000，5 档 | 归一后 \(g=0.016\)，n 只在 \(s_2\) 上起作用 |
| 2 | 拍数是主因子、弹性分族 | 36 组，ST 5→160 | 幂 0.02–0.06；40 拍读到 160 拍的 96.8–98.9% |
| 3 | 单参数天花板 | 53 件 | 现行 rmse 0.0431，不可约 0.0315，螺旋族 0.0856 |
| 4 | 局部自由度已用尽 | 13 组 × 3 候选 | 三个"横向/纵向"比值量全部退化（corr ≤ 0.35，一个方向还反了） |
| 5 | 与静态保持度的换算 | 13 组 | \(c \approx 1.28\times(1-Q_{NX})\)，corr 0.995，比值 1.08–1.35 |

正文给出六条可执行口径（必带 \((ST,n,K)\)；\(s_2>0.85\) 只报 \(s_2\) 不报 \(c\)；五级精度预期 0.027 / 0.043 / 0.086；族差是拐点平移不是高度差；与静态量换算要反向乘 0.78）。

## Layout

```
papers/04_flip_rate_boundary/
    PAPER.md            正文（十节 + 中英摘要 + 10 条参考文献）
    figures/fig1_boundary.png   四联图：拍数饱和带 / ST 弹性分族 / 53 件 (s2,c) / 三候选量
    code/               复现脚本（63_c判据.py 为读数实现，112–115 为四节实验）
    data/               四节实验输出 json + 换算 json
```

## 复现

```bash
cd papers/04_flip_rate_boundary/code
python3 make_fig.py     # 读 ../data/*.json，出 ../figures/fig1_boundary.png
python3 qnx_vs_c.py     # 重算 Q_NX(K) 与 c 的换算，写 ../data/qnx_vs_c.json
```

依赖：`numpy`、`scipy`、`matplotlib`（中文字体 `Noto Serif CJK SC`）。两个脚本均以 `__file__` 定位数据，解压到任意目录即可跑。

## 范围声明

全部结果出自**合成族**（平面、环带、薄管 3D、螺旋带、随机、格点），不含真实观测数据；正文只做与 \(Q_{NX}\) 一项的定量换算，其余邻域保持类度量只作定位交代，不做数值对标。

## License

正文 CC BY 4.0；代码 MIT。见 `LICENSE.txt`。
