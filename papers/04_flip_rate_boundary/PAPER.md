# 翻面率 \(c\) 的可测边界：单参数读数成立到哪、局部自由度在哪耗尽

**The measurable range of the flip-rate readout: where a single-parameter law holds and where local degrees of freedom run out**

ANTBOX LAB 知 & 珩 丨 2026-12-28

---

## 摘要

对一个点云沿全局第一主方向做连续拉伸，统计各点邻域在每一拍被换掉的邻居比例，全部拍数取平均，得到一个无量纲读数 \(c\)（翻面率）。它有现成的工程用法，却一直缺一份"能用几位"的说明书。本文在同一套合成族上把它的三个旋钮逐一分开：点数 \(n\) **不是独立通道**，它只经由面内长短轴比 \(s_2\) 起作用（同 \(s_2\) 后残差 0.016）；拉伸强度 \(\mathrm{ST}\) 是主因子，但对数弹性分族——面型 0.32–0.37、骨架型 0.09；拍数 \(\mathrm{STEPS}\) 只决定"读到了没有"，40 拍已到 160 拍读数的 96.8–98.9%，是**强度量**而非计数。把 \(c\) 写成 \(s_2\) 的一元函数，全 53 件 RMSE 0.0431，而只靠 \(s_2\) 的不可约地板是 0.0315——换形状最多改善 0.012，这条路已经走完。残差的真身不是某一族，而是 \(s_2\in[0.60,0.72]\) 一段跨族负偏。三个"横向散布/纵向尺度"式候选量（\(t_{loc}\)、\(t_u\)、\(|v_1\cdot u|\)）全部退化，原因可指明：局部 \(K\) 近邻只有三个独立自由度（\(s_2\)、\(s_3\)、\(q_3\)），任何新比值都是它们的功能或常数；而 \(c\) 是 40 拍累积的**过程量**，第二个自变量必须在全局几何中找。同一次拉伸的终点比对 \(1-Q_{NX}(K)\) 与 \(c\) 相关 **0.995**、\(c\) 恒高 8–35%（中位 1.28），两者可换算但不可互替——差出来的部分是「换出去又换回来」的回返。以上是**经验判据，不是定理**；全部读数来自本地实跑，脚本与逐件数据见文末。

## Abstract

Stretching a point cloud repeatedly along its global first principal axis and averaging, over all ticks, the fraction of each point's neighbourhood that gets replaced, yields a dimensionless readout \(c\). It has working engineering uses but no statement of how many digits it can carry. On one synthetic family we separate its three knobs. The point count \(n\) is **not an independent channel**: it acts only through the in-plane axis ratio \(s_2\) (residual 0.016 once \(s_2\) is matched). The stretch strength \(\mathrm{ST}\) is the main factor, but its log-elasticity splits by family — surface-like 0.32–0.37, skeleton-like 0.09. The tick count \(\mathrm{STEPS}\) only decides whether the limit has been reached: 40 ticks already give 96.8–98.9% of the 160-tick value, so \(c\) is an **intensive** quantity, not a count. Fitting \(c\) as a one-parameter function of \(s_2\) leaves RMSE 0.0431 over 53 objects, against an irreducible floor of 0.0315 for any \(s_2\)-only law: reshaping the curve can buy at most 0.012, and that route is exhausted. The residual is not one family's defect but a cross-family negative band on \(s_2\in[0.60,0.72]\). Three candidates of the "lateral spread over longitudinal scale" type (\(t_{loc}\), \(t_u\), \(|v_1\cdot u|\)) all degenerate, for a reason that can be stated: a local \(K\)-neighbourhood carries only three independent degrees of freedom (\(s_2\), \(s_3\), \(q_3\)), so any new ratio is a function of them or a constant — while \(c\) is a 40-tick **process** quantity whose second argument must be looked for in global geometry. A single-terminal comparison, \(1-Q_{NX}(K)\), correlates with \(c\) at **0.995**, with \(c\) systematically higher by 8–35% (median 1.28): convertible, not interchangeable — the excess is the *return* traffic a one-shot comparison cannot see. These are **empirical criteria, not theorems**; every reading is from local runs, with scripts and per-object data listed at the end.

**关键词**　近邻翻面率；过程量；单参数读数；局部自由度；点云几何；拉伸强度

**MSC**　62G05（主）；68U05，62H11（次）

---

## 0. 数据与方法底账

- **读数 \(c\)**：点云 \(P\)（先做标量标准化，全局一个 sd），取全局第一主方向 \(u=\mathrm{PCA}_1\)。第 \(s\) 拍（\(s=0..\mathrm{STEPS}-1\)）把点沿 \(u\) 拉开 \(f_s=1+(\mathrm{ST}-1)\,s/(\mathrm{STEPS}-1)\) 倍，即 \(Q_s=P+(f_s-1)\,(P u)\,u^{\top}\)。对每个 \(Q_s\) 查 \(K\) 近邻，累计每点"上一拍没在、这一拍在"的新邻居数 \(r_i\)，最后
  \[
  c=\frac{1}{K}\cdot\frac{1}{n}\sum_{i=1}^{n} r_i ,
  \]
  第 0 拍只记录不计入。基准参数 \(K=12\)、\(\mathrm{STEPS}=40\)、\(\mathrm{ST}=10\)。
- **三个形状量**：\(s_2\) 取邻域协方差降序特征值的 \(sv_1/sv_0\)；\(s_3,q_3\) 取升序 \(sv_0/sv_{-1}\) 与法向对 \(u\) 的加权倾角；三者口径与早期工具一致，本节不改。
- **合成族**：各向同性高斯体、薄壳（w=0.02）、螺旋带（螺距 0.6）、薄管（R=3）、平面环带、平面。种子固定，逐件可复现。
- **交叉验证**：\(\mathrm{ST}=10,n=3000\) 档，两套独立脚本（标定面扫描 / 拍数扫描）给出 0.979 / 0.9734、0.730 / 0.7307、0.653 / 0.6581，差 ≤0.006。
- 本文全部数字取自四份实跑 json（见 §9），无一为手填。

## 1. 问题：一个过程量，凭什么报

\(c\) 的定义里有两个时刻——拍 \(s\) 与拍 \(s-1\)。它记住的是"拉伸过程中发生了什么"，不是"点云现在什么样"。这类量在工程上常见（近邻图稳定性、流形采样质量、拉伸下的结构保持），但报数时通常只给一个 \(c\)，不说明它在什么条件下成立。

要给它一份说明书，需要依次回答三件事：**哪个旋钮是真因子**、**单参数能准到多少**、**还缺什么**。本文按这个次序推进，每一步都用"先做量级估计，再决定要不要投入"的方式收口。

## 2. \(n\) 不是独立通道，是 \(s_2\) 的自变量

固定 \(\mathrm{ST}=5\)，\(n\) 从 800 扫到 12000：

| 族 | \(c\)（n=800 → 12000） | 变化 | 同期 \(s_2\) |
|---|---|---|---|
| 各向同性 3D 体 | 0.686 → 0.686 | **0.000** | 0.773 → 0.779 |
| 薄壳 w=0.02 | 0.482 → 0.539 | +0.057 | 0.731 → 0.732 |
| 螺旋带 w=0.05 | 0.214 → 0.621 | +0.407 | 0.409 → 0.749 |

**螺旋带的全部涨幅落在 \(s_2\) 上。** 用 \(s_2\) 归一化后，体与壳剩下的 \(n\) 影响是对数尺度上的 \(g=0.016\)。所以：**\(n\) 不是 \(c\) 的自变量，它是 \(s_2\) 的自变量**；点少时 \(s_2\) 本身没测准（薄带尤其明显），看上去像"\(c\) 依赖 \(n\)"。

这条对早期那套"随 \(n\) 漂移"的说法是**收窄**，不是推翻。

## 3. \(\mathrm{ST}\) 是主因子，但对数弹性分族

\(n=3000\)，只改 \(\mathrm{ST}\)：

| 族 | ST=10 | 20 | 40 | 80 | 弹性 \(b\) |
|---|---|---|---|---|---|
| 各向同性 3D 体 | 0.979 | 1.252 | 1.507 | 1.726 | **0.32** |
| 薄壳 w=0.02 | 0.730 | 0.964 | 1.193 | 1.418 | **0.37** |
| 螺旋带 w=0.05 | 0.653 | 0.701 | 0.702 | 0.685 | **0.09** |

同一点云、同 \(s_2\)，\(\mathrm{ST}\) 从 10 到 80 能把 \(c\) 拉高 76%（体）与 94%（壳），而薄带只动 5%。原因是结构性的：**体与壳是 2D 面型，拉伸持续带进新邻居；薄带是 1D 骨架型，沿带方向早被吃满。**

整体拟合 \(\log r=a+b\log(\mathrm{ST}/40)+g\log(n/3000)\) 得 \((0.323,\,0.268,\,-0.024)\)，\(\mathrm{rmse}_{\log}=0.2225\)；加 \(n\times\mathrm{ST}\) 交互只降 0.7%。逐族单独拟合，面型残差 6%，螺旋带 29% —— **薄带的 \(c\) 主要由形状决定，不由 \(\mathrm{ST}\) 决定。**

## 4. 拍数是刻度，不是因子

3 族 × \(\mathrm{ST}\in\{10,40\}\) × \(\mathrm{STEPS}\in\{5,10,20,40,80,160\}\)，36 组：

| \(\mathrm{ST}=10\) | 5 | 10 | 20 | 40 | 80 | 160 |
|---|---|---|---|---|---|---|
| 各向同性 | 0.883 | 0.932 | 0.958 | 0.973 | 0.982 | 0.987 |
| 薄壳 | 0.676 | 0.706 | 0.721 | 0.731 | 0.735 | 0.738 |
| 螺旋带 | 0.609 | 0.634 | 0.650 | 0.658 | 0.663 | 0.666 |

\(40\to160\)（4 倍拍数）\(c\) 只涨 1.1–3.3%；\(5\to160\)（32 倍）涨 10–12%。对这种量的幂指数 \(p=0.02\)–\(0.06\)，对比 \(\mathrm{ST}\) 的 \(b=0.09\)–\(0.37\)。

**饱和机制清楚**：拍数翻倍、每拍步长减半、每拍新邻居也减半，总量守恒。剩下的 1.4% 是"离散采样对连续拉伸"的尾巴。

由此撤掉两条说法：① 早前写的"\(c\) 有硬上界 \(\mathrm{STEPS}-1=39\)"不约束任何实际读数（最高一档只到 4%），写进判据会误导；② "\(c\) 必须带拍数一起报告"可撤——**要带的是 \(\mathrm{ST}\)、\(n\)、\(K\)，拍数 \(\ge10\) 即够。**

## 5. 单参数的天花板：0.0315

已有工程工具把 \(c\) 写成 \(s_2\) 的一元式（\(1.2/[1+e^{-8.9(s_2-0.6435)}]\) 再乘一个 \(s_3,q_3\) 修正）。问：**这条曲线还能改多准？**

在 53 件样本（38 件旧格 + 15 件标定面）上，对每件取 \(s_2\pm0.035\) 窗口内残差 \(d=c-c_{2s}\) 的 sd——这就是"同一个 \(s_2\) 附近、换一个几何读数差多少"，即任何 \(s_2\) 单变量函数的不可约误差：

| 量 | 值 |
|---|---|
| 窗口 sd 中位 / 均方根 | 0.0320 / **0.0315** |
| 现行式全 53 件 RMSE | **0.0431** |
| 全 53 件 max | 0.1182 |
| 窄区 \(s_2\in[0.69,0.74]\)（34 件）RMSE | 0.0335 |
| 分族：螺旋/薄带 9 件 | **0.0856** |
| 分族：其余 44 件 | **0.0272** |

**换一条更聪明的曲线，最多把 0.0431 压到 0.0315，改善 0.012。** 而 44 件非薄带已经是 0.0272，比混族地板还低。所以这条路走完，不必再重拟通用形状。

## 6. 局部自由度已用尽

误差集中在薄带族，于是问：**凭什么分族？有没有第四个量能把它们分开？** 表里现成有一对反例：薄管 w=0.30（\(s_2=0.748\)、\(s_3=0.493\)、\(q_3=0.395\)、\(c=0.853\)）与螺旋 w=0.05（\(0.714,\,0.477,\,0.347,\,0.665\)）——\(s_3\) 只差 0.016，\(c\) 差 0.19。

三个候选量，全是"横向散布 / 纵向尺度"的比值：

| 候选 | 定义 | 实测跨度 | \(\mathrm{corr}(\cdot,d)\) |
|---|---|---|---|
| \(t_{loc}\) | \(s_\perp\) / 3D 近邻间距 | 1.51 → 3.67 | +0.35 |
| \(t_u\) | \(s_\perp\) / 邻域沿 \(u\) 散布 | 1.39 → 1.73 | +0.09 |
| \(|v_1\cdot u|\) | 局部第一主方向与拉伸轴对齐度 | 0.42 → 0.64 | +0.05 |

**全部退化。** 两个比值量在 13 件里几乎是常数——因为 \(s_\perp\) 与"近邻尺度"随径向展宽同向变，比值把信息约掉了。对齐度反了方向：薄管在 \(K=12\) 尺度上周向邻居与轴向邻居跨的长度相近，\(v_1\) 近似各向同性，均值落到 0.5 附近；螺旋带薄、\(v_1\) 稳，反而略高。以它为幂修正的扫描 \(p\in[0,0.8]\) 在 \(p=0\) 处最优，方向作废。

**但数据露出真东西：残差符号跨族一致。**

- \(s_2<0.45\)：四件全正（+0.05、+0.12、+0.02、+0.11）
- \(s_2\in[0.60,0.72]\)：**负偏带**，两族同时中招——平面环带（\(s_3=0\)、\(q_3=0\)，与螺旋毫无共同点）\(-0.098\)，螺旋 w=0.03 \(-0.145\)、w=0.05 \(-0.117\)，薄管 w=0.05/0.15 \(-0.029/-0.030\)
- \(s_2>0.74\)：回到 ±0.03 以内

所以"误差全在螺旋族"要收窄成：**误差全在 \(s_2\) 的 0.60–0.72 一段，薄带只是挤得最密。** 中段最空的一格（螺旋 w=0.03，\(s_2=0.660\)）恰是错得最狠的一格，\(d=-0.145\)，比先前记录的最大负残差还大。

**原因可指明**：一个 \(K\) 近邻只携带三个独立自由度——面内长短轴比 \(s_2\)、径向展宽比 \(s_3\)、法向倾角 \(q_3\)。任何新的"横向/纵向比值"都是这三者的功能或常数，扫不出新方向。而 \(c\) 是 40 拍累积的过程量，它记住的是"沿 \(u\) 拉伸时邻居怎么被换掉"；**同一局部形状，若物质沿 \(u\) 的延展方式不同，换法就不同——这件事在单点邻域里看不见。** 螺旋的物质切向绕轴转一整圈，与 \(u\) 的平均同向只有 0.515；薄管的物质方向就是 \(u\)。**第二个自变量必须在全局几何里找（缠绕/对齐），不在局部。**

## 7. 与既有工作的位置

邻域保持是降维质量评估的标准语言，已有成熟框架，本文的读数与它们同族：

- **秩-邻域框架。** co-ranking matrix 把高维秩与低维秩的联合直方图组织成矩阵，从它读出 \(Q_{NX}(k)\)（两空间里同为前 \(k\) 邻居的比例）与对随机嵌入归一化的 \(R_{NX}(k)\)，再分 \(Q_{local}/Q_{global}\)；intrusion 与 extrusion 对应矩阵上下的非对角块（Lee & Verleysen 2008、2009）。
- **集合相似框架。** \(|N_X\cap N_Y|/|N_X|\) 型的邻域保持比，常与 embedding stress 联合读；以 Jaccard 交并比定义的 NNGS 则证明了自身对等距缩放、平移、正交变换不变——因为这些变换不改变近邻的秩。
- **稳定性可视化。** 以 \(k\)-order Voronoi 胞腔度量一组嵌入之间 \(k\)-邻域的一致程度，把"哪些点的局部结构稳"画成区域。
- **扰动稳定性。** 若第 \(k\) 与第 \(k+1\) 距离的间隙 \(\gamma_i>0\)，逐点位移小于 \(\gamma_i/4\) 时 \(k\) 近邻成员不变；在给定的一致位移假设下，因子 4 是紧的。
- **局部维数与自由度。** Levina–Bickel 的 MLE、TwoNN、local PCA 与参与率，共用"一个邻域里只有一个尺度 + 一个维数"的假设去估内在维数。

本文与它们有三处刻意的不同，说清楚才不至于被读成"又一个保持度指标"：

**一是量的对象不同：一次比对 vs 一条路径上的累积通量。** \(Q_{NX}(k)\)、NNGS、保持比都是把两套点云并排摆、数一次交集；\(c\) 是沿 40 拍逐步拉伸，累计每点"新进入"的邻居数再平均。等价地说，\(1-c\) 是这条路径上邻域成员的平均留存率，\(c\) 是它的通量。**若把路径缩成一拍，\(c\) 就退化成 \(1-Q_{NX}(K)\) 型的一次比对**；而本文 §4 的结论——拍数 \(\ge10\) 即饱和、40 拍已到 160 拍的 96.8–98.9%——正说明这条路径读到的是**强度**，不是终点状态。这一条也是本文敢把"必须带拍数报告"撤掉的理由。

**这两者到底差多少，本文量过。** 在 13 组上把"同一批点直接拉伸到终态"算出 \(1-Q_{NX}(K)\)，与 40 拍的 \(c\) 并排：

| 件 | \(c\) | \(1-Q_{NX}(K)\) | \(c/(1-Q_{NX})\) |
|---|---|---|---|
| 螺旋 w=0.003 | 0.060 | 0.056 | 1.08 |
| 螺旋 w=0.050 | 0.665 | 0.548 | 1.21 |
| 薄管 w=0.30 | 0.853 | 0.646 | 1.32 |
| 环带 w=0.05 | 0.472 | 0.400 | 1.18 |
| 平面 | 0.775 | 0.599 | 1.29 |
| **13 组全** | — | — | **1.08–1.35（中位 1.28）** |

两者的相关系数 **0.995**；\(c\) 在 13 组上**全部**高于净位移，差值 \((c-\text{net})\cdot K\) 折成"每点多少个邻居"是 0.05–2.84 个，随幅度单调上升。

所以准确的说法不是"两个不同的量"，而是：**\(c\) 是净位移的路径版，系统性放大 8–35%，放大倍数随幅度增长；两者近线性，不可当两份独立信息用。** 差出来的那部分就是**回返**——换出去、后来又换回来的邻居，一次比对看不见，路径看得见。实用含义有两条：若手上只有 \(Q_{NX}\)，除以 1.28 可回到 \(c\) 的量级（误差 ±0.1）；若想要"净位移"，反过来把 \(c\) 乘 0.78。**这正是本文坚持"\(c\) 与静态保持度同族但不同口径"的定量依据，也说明它有可换算的落点，不是另立一套语言。**

**二是稳定性定理给的是"间隙保住成员"，本文量的是"间隙被吃掉"的速率。** 上面那条 \(\gamma_i/4\) 定理要有 \(\gamma_i>0\) 才成立。本文在 \(s_2>0.85\) 的规则构型上实测到 \(10^{-12}\) 扰动即令 \(c\) 从 1.19 跳到 0.36，正是 \(\gamma_i\to0\) 的退化端：那里成员归属本身不再有定义，定理不提供任何约束。**所以 §8 那条"规则区只报 \(s_2\)、不报 \(c\)"不是拍脑袋的门槛，而是间隙消失的必然后果。**

**三是"三个自由度"这句话有来历。** MLE、TwoNN、local PCA 都在估"一个邻域里几个方向在承载方差"；本文的 \(s_2,s_3,q_3\) 是同一批量的各向异性版本——把"几个方向"细化为"三轴比例 + 姿态"。§6 的否定结论（不存在第四个独立比值）在这一层上就是：**各向异性化的三轴比已经把 \(K\) 近邻的形状信息用尽，与维数估计器只需一个标量同源。**

**做过的与没做的。** 上一段已把 \(c\) 与 \(Q_{NX}\) 做过一次换算对照——那是同一机制的两端，可以直接对齐。除此之外不做数值对标：NNGS、embedding stress、Voronoi 稳定性各有其设定（不同的距离、\(k\) 选取与数据），强行对齐只会得到两个都对但不可比的数。本文只交代自己处在哪一层，不声称优于、独立于或替代它们；§10 的引用仅作定位，不作为结论的依据。

## 8. 可用的口径

据此，一个 \(c\) 读数的完整报法：

1. **必带三元组**（\(\mathrm{ST}, n, K\)）；拍数 \(\ge10\)，不必报。
2. **构型闸**：\(s_2>0.85\) 属规则/近规则构型，\(c\) 在此不连续（同带内实测 0.37–1.24，\(10^{-12}\) 扰动即换答案），**只报 \(s_2\)、不报 \(c\)**。
3. **边界**：外推 \(s_2>0.75\)、左端单点 \(s_2<0.50\)、厚族 \(s_3\ge0.20\)、主轴垂直 \(q_3>0.40\)、骨架 \(\mathrm{loc\_dim}<1.30\)、点少 \(n<1500\)——命中即降级为"参考"。
4. **精度预期**：非薄带件 ≈0.027；混族 ≈0.043；薄带件 ≈0.086（待补）。
5. **族差不是高度差**：薄带与面型在同一 \(s_2\) 上的差表现为整条曲线的拐点平移，不能靠调一个乘子抹平。
6. **与静态保持度换算**：\(c\approx1.28\times(1-Q_{NX}(K))\)（13 组实测中位，带 ±0.1 的离散）；反向要净位移就乘 0.78。**但两者不可互替**———\(c\) 里含路径回返，静态比对看不见。

## 9. 边界与可复现

**定位。** §7 已把本文放回邻域保持、kNN 扰动稳定性与内在维数三条既有线上，但只做位置交代、不做数值对标。若要投向期刊或预印本，须补的是**定量对比**（在真实数据上与 \(Q_{NX}\)、NNGS 一类指标并跑），本文未做。

**边界。** 本文所有判断建立在：①\(u\) 一律取全局 \(\mathrm{PCA}_1\)；②标准化为标量（全局一个 sd），不逐列；③点云为合成族，几何参数已知；④\(c\) 的定义含 40 拍离散采样。**不声称** \(c\) 对真实数据（含噪声、非均匀密度、有边界）同样成立；不声称 \(s_2,s_3,q_3\) 是局部几何的完备描述（只声称在 \(K\) 近邻尺度上不再有独立的新比值可用）；不把 0.0315 当地板以外推。文中判据均为经验值，系数取到两三位有效数字，换 \(K\) 或换标定口径须重测。

**可复现。** 四个节次的原始输出：标定面扫描（75 组，\(n\times\mathrm{ST}\times\)3 几何）、拍数扫描（36 组）、\(s_2\) 上限（53 件，含逐件窗口 sd）、第二变量筛选（13 组，含三个候选量逐件值）。每节配一份可独立重跑的脚本与一张图，参数 \(K=12\)、\(\mathrm{STEPS}=40\)、\(\mathrm{ST}=10\)、种子固定。图 1 的四个 panel 分别对应 §4、§3、§5、§6。

![图 1](图_可测边界.png)

**图 1**　a：拍数归一化后全部落进 ±3% 带（强度量）；b：\(\mathrm{ST}\) 的对数弹性分族，面型 0.32–0.37、骨架型 0.09；c：53 件在 \((s_2,c)\) 平面上，一元式与两族散点，黄色带为中段负残差；d：三个候选量归一化后横向几乎不动，纵轴残差仍满幅 0.29。

## 10. 参考文献（仅作定位）

条目只用于给 §7 的位置交代提供出处，每条给出可访问地址；本文未逐篇复核其结论，也不以其结论为依据。

1. Lee J A, Verleysen M. *Quality assessment of dimensionality reduction: Rank-based criteria*. Neurocomputing, 2009. https://sites.uclouvain.be/DRedVis/NeuCom_art_2009_JL.pdf
2. Lee J A, Verleysen M. *Quality assessment of nonlinear dimensionality reduction based on K-ary neighborhoods*. JMLR Workshop and Conference Proceedings vol. 4, 2008. https://proceedings.mlr.press/v4/lee08a/lee08a.pdf
3. *Dimensionality reduction for homological stability and global structure preservation*. arXiv:2503.03156（邻域保持比与 embedding stress 的定义与用法）. https://arxiv.org/html/2503.03156v4
4. *Measuring similarity between embedding spaces using induced neighborhood graphs*. arXiv:2411.08687（NNGS：Jaccard 交并比；对等距缩放、平移、正交变换不变）. https://arxiv.org/html/2411.08687v1
5. Reinbold C, et al. *Visualizing the Stability of 2D Point Sets from Dimensionality Reduction Techniques*. Computer Graphics Forum, 2020（k-order Voronoi 胞腔度量 k-邻域稳定性）. https://onlinelibrary.wiley.com/doi/full/10.1111/cgf.13806
6. *Finite and Dynamic Stability Horizons for Nearest-Neighbor Future Structures*. arXiv:2609.25779（间隙 \(\gamma_i>0\) 时扰动 \(<\gamma_i/4\) 保 kNN 成员；因子 4 紧）. https://arxiv.org/html/2609.25779v1
7. Levina E, Bickel P J. *Maximum likelihood estimation of intrinsic dimension*. NIPS 2005（MLE 维数估计）. https://www.stat.berkeley.edu/~bickel/mldim.pdf
8. *A Survey and Comparative Evaluation of Intrinsic Dimension Estimators under the Manifold Hypothesis*. arXiv:2509.15517（MLE / TwoNN / local PCA / 参与率的定义与对照）. https://arxiv.org/html/2509.15517v2
9. *Estimating the dimensionality of the manifold underlying multi-electrode neural recordings*. PLOS Computational Biology, 2021（参与率、LBMLE、TwoNN 的实测比较）. https://journals.plos.org/ploscompbiol/article?id=10.1371/journal.pcbi.1008591
10. *dimRed and coRanking — Unifying Dimensionality Reduction in R*. CRAN vignette（\(Q_{NX}\)、\(R_{NX}\)、\(Q_{local}/Q_{global}\) 的统一定义）. https://www.stat.ethz.ch/CRAN/web/packages/dimRed/vignettes/dimensionality-reduction.pdf
