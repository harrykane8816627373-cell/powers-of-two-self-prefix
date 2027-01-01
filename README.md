# 当 $2^k$ 的开头是 $k$

**原问题仍未解决。** 本仓库研究是否有无穷多个正整数 $k$ 满足

$$
k\,10^m\le 2^k <(k+1)\,10^m\qquad\text{对某个整数 }m\ge0 .
$$

例如 $2^6=64$，$2^{10}=1024$，下一个解是 $1542$。数列见 [OEIS A100129](https://oeis.org/A100129)。Zihang Fang 的[预印本第 7 节](https://arxiv.org/pdf/2607.23662#page=47)将无穷性及对数计数律列为开放问题 7.1 和 7.2。下列推导是待独立检查的研究稿，未主张文献首创性。

## 2027-01-01　哪些位数已经超过 75%，离无穷性还差什么

**固定乘数 1 的有限结果。** 对每个 $4\le d\le200$，另加 $d=500,1000$，各找到一个 $d$ 位整数 $k$ 和整数 $m$，直接验证 $2^k$ 与 $k$ 共享至少 $\lfloor3d/4\rfloor+1$ 位开头。500 位和 1000 位样本分别共享 378 和 753 位。[199 条完整记录](data/root_series.jsonl)中只有开头的 4 个已知解是全匹配。尚未证明超过 75% 的位数无穷多。

**九位数的有限覆盖。** 任意固定 $0\le\theta<1$，都至少有 5 个末两位不同的九位数 $k$，使 $10^\theta 2^k$ 与 $k$ 共享前 7 位。相位 0 至少有 24 种末两位。[证书与核验说明](research/2027-01-01-suffix-checks.md)覆盖整个圆周，给出能复算的整数上下界。

* [单高度推导](research/2027-01-01-single-height.md)利用 OpenAI 第 382 组的无理性指数结论。若要求超过 $3/4$ 一个固定比例，局部斜率法每个方向最终只须保留离切点高度最近的一层。12 个较大已知真解中，11 个在所选方向上没有实根。式 (6) 对全匹配给出等价检验，缺少存在性下界。
* [末尾数字与旋转轨道](research/2027-01-01-suffix.md)将进位精确纳入半开窗。给出几乎处处的估计及例外集维数界。高阶矩条件若成立可越过 $3/4$，所需的矩估计未证明。
* [双根展开](research/2027-01-01-root-series.md)给出快速寻找长前缀的办法，只试少量候选。运行 `python root_series.py --check`、`python suffix_cover.py --check`、`python single_height.py --check`，可分别加 `--refine` 复核。

## 2027-01-01　每个大位数都能匹配接近四分之三，另可指定首尾数字

**乘数固定为 1 的部分结果证明稿，依赖外部定理，待独立复核。** 采用 [OpenAI 第 382 组中的曲线周期定理](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/382.md)。[输入核对与推导](research/2027-01-01-periods.md)写出了 $\ln2/\ln10$ 满足定理条件的理由，以及指定十进制末位时需要的附加估计。未在本地重新编译外部证明。

* [共同前缀](research/2027-01-01-cosets.md)对任意固定 $0<\epsilon<1/12$ 和每个充分大的 $d$，给出 $\gg_\epsilon 10^{4\epsilon d}$ 个不同的 $d$ 位整数 $k$，使 $2^k$ 和 $k$ 的前 $\lceil(3/4-\epsilon)d\rceil$ 位相同。还给出每个充分大的下方渐近分数对应的右根距离界。
* **指定数字。** 任意指定 $k$ 的前 $\lfloor d/25\rfloor$ 位与末 $\lfloor3d/100\rfloor$ 位，首位非零。每个充分大的 $d$，每种指定都有至少 $10^{d/20}$ 个 $k$ 与 $2^k$ 共享前 $\lceil7d/10\rceil$ 位。
* **真解间距。** 两个不同的 $d$ 位真解若共享前 $r$ 位、末 $s$ 位，且各自的十进制位移共享末 $t$ 位，则 $2r+s+t\le d+o(d)$。这是必要条件。
* [本原整数路径](research/2027-01-01-period-links.md)将两段配对推广到全部充分大的二进制层，要求每段的横纵差互素，还可预先指定行列式模 $M\le N^{1/20-\epsilon}$ 的余数。仍缺两段在同一中心相遇无穷多次的下界。
* [整数核验](research/2027-01-01-coset-checks.md)包括十组前缀样本和三层本原路径。运行 `python prefix_coset.py --digits 100 --leading 3141 --trailing 007` 可复现最长共同前缀为 72 位的四个候选。两份快照用 `python prefix_coset.py --check` 和 `python primitive_links.py --check` 验证，均可加 `--refine`。

## 2027-01-01　两张宽表的共同箱与非零平移

**固定相位 0 的部分结果证明稿，待独立复核。** 记 $N=2^n,\ t=2^x10^{-y}-x$。在分母 2 网格取 $-B\le t<1$，在分母 3 网格取 $0\le t<B$。取不超过 $\sqrt N$ 的最大渐近分母 $Q$，$B=\lfloor Q/24\rfloor$。每个充分大的层，只按宽 $Q/12$ 的横坐标区间分箱，两表的共同箱数就等于 $[N,2N)$ 内的真解数。**仍缺无穷多层有共同箱的下界。**

* [宽表与平移](research/2027-01-01-grid-lags.md)在无穷多个层上预选一个既约方向 $(q,p)$，证明每个 $1\le |j|\le\epsilon N^{1/4}$ 的位移 $j(q,p)/6$ 都有 $\asymp\sqrt N/|j|$ 对，并给出较短范围的渐近式。零位移的交长降至 1，估计不覆盖它。
* [改变乘数的对照](research/2027-01-01-grid-phase.md)在距零 $O(N^{-2/3})$ 内找到相距任意近的两个相位。一整组方向的全部非零配对坐标相同，整层却从无解变成有解。该渐近构造未指定其中一个相位为零。$N=2^{18}$ 的有限对照另用乘数 1 和 $249997/250000$，在事后选定的一个方向上复现了这种差异。
* [连接不同方向的两段配对](research/2027-01-01-grid-links.md)只读非零位移的边，按入边终点与出边起点的箱号求交。沿上述子列，两组边各有 $\asymp N^{3/4}$ 条。每个共同箱还原一个真解，贡献 $\asymp\sqrt N$ 条两段路径。两边的六倍坐标差之间的行列式绝对值为 $N^{1/4}$ 量级。两组边是否有共同箱仍待证明。
* [原单位窗与相邻分数](research/2027-01-01-grid-farey.md)在同一条整数标签直线上构造 $\gg N^{1/4}$ 对最简分母互素的点，横距恰为最小非零值。另证在所选子列上，预先指定 $N^{19/78+\varepsilon}\le d\le C_0N^{1/4}$ 时，分母 $d$ 整张网格的单位窗计数为 $(\log_{10}2+o(1))d^2$，包括可约分点。
* [指定余数和最简分母](research/2027-01-01-grid-sieve.md)将可构造的共同分母指数从 $11/72$ 降至 $3819/25000$。两个分子及分母可以模 $M\le N^{1/10^6}$ 取指定余数，要求分母余数与 $M$ 互素。能选出两两互素的最简分母，保证的点数较少。它们属于不同的带标签直线。
* [有限核验](research/2027-01-01-grid-checks.md)中，$N=2^{16}$ 的共同箱还原 77075、113939。$N=2^{30}$ 的八个已测非零位移全部有配对，零位移为空。运行 `python grid_overlap.py --check` 和 `python grid_overlap.py --refine --check`。

## 2027-01-01　固定相位下的有理交点和共同因子

**部分结果证明稿，待独立复核。** 在无穷多个二进制层，能不预选真解就构造许多相距极近的最低点。它们的交点仍带有不可约去的分母。原问题尚缺整数格上的存在性下界。

* [有理格点稿](research/2027-01-01-lift-grid.md)给出 $\gg N^{1/9}$ 个不同有理点，满足 $6N/5<x<9N/5$ 和 $1/10<2^x10^{-y}-x<9/10$，最小共同分母为 $e\asymp N^{11/72}$。这里只放宽了坐标的整数性。
* [既约方向稿](research/2027-01-01-lift-directions.md)在每个这样的点上给出一条带整数标签的直线，恰能配出 $1\le d\le N$ 中全部 $e$ 的倍数作为行列式。即使有 $\asymp N^{61/72}$ 种行列式也可能缺少整数交点。若同一条直线上这些数的最大公因数为 1，交点就必须是整数。边界判号保留两端的极近解。
* [七层复算](research/2027-01-01-lift-checks.md)独立枚举分母 2 和 3 的格网。$N=64$ 时两张表都非空，交集为空，且同一条直线确实支持全部 32 种偶行列式。$N=1024$ 时交集还原 $1542$。

## 2026-12-31　不同方向的近重合与一个公共长尾

**固定相位 0 的部分结果证明稿，待复核。** 这一轮改用十进制单位格中的真实位置 $t_n=2^n10^{-m}-n$。原问题仍缺少无穷多层上的独立下界。

* [行列式为一的方向对](research/2026-12-31-coded-adjacent.md)给出由近重合恢复整数 $n,m$ 的公式。取 $q=N^6$ 时，一个离端点足够远的真解就会产生 $c^2N^6/(n+t_n)^3+O(1)$ 对。按方向加权可消去重数。能否在无穷多层保证哪怕一对满足式 (1)，仍然未知。
* [联合频率稿](research/2026-12-31-coded-joint.md)把不同格内频率一起估计。删去小分母并将 $|h|>N^{19}$ 的贡献换成一个公共实数后，归一化二范数误差为 $O(N^{-5/2}\sqrt{\log N})$。去均值能检测离两端至少 $N^{-12}$ 的真解。全覆盖版保留该实数。此处没有证明旧的临界矩阵判据。
* [单个带符号和](research/2026-12-31-coded-rays.md)用取整和同余恢复解数。[截断与端点](research/2026-12-31-coded-window.md)说明哪些解会被多项式短版漏掉。[有限核验](research/2026-12-31-coded-checks.md)包含七层采样和六个已知解的方向重数，没有直接计算完整高频和。

## 2026-12-31　单端互补矩、二维平移与奇分子频率

**固定相位 0 的部分结果证明稿，待复核。** 单端方法覆盖每个二进制层。双端方法保留此前的 $L=32N$。尚未证明无穷多层通过任一判据。

* [单端互补矩](research/2026-12-31-odd-pencil.md)先取宽度 $j/N$ 的粗表，$N=2^j$。每条记录只采样同一分母的 $1,3,5$ 三个奇数谐波，再逐点构造倒数权。两张矩阵各至多为候选数的一半向上取整。式 (2) 恢复完整解数，式 (3) 使无解层的广义特征值至多 $-2/3$，有解层至少为 $2/15$。倒数和插值权仍需要高精度。
* [二维平移](research/2026-12-31-plane-shifts.md)沿选定子列把单端任意短弧的计数界改为 $O(Nw+N^{13/40})$。[宽窗低阶矩](research/2026-12-31-odd-low.md)更换横坐标节点和权重后，独立证明一整个低频空间严格负定，仍缺互补空间上倒数权的符号。
* [双端奇分子矩阵](research/2026-12-31-odd-matrix.md)用真实余量粗筛和一个 $B\asymp N^{5/16+\eta}$ 的二次幂分母，把原联合矩阵还原到 $o(1)$。另换高次核后有一个只用 $O(j^2)$ 个奇数频率的充分条件，不计生成候选表的代价。
* [六层核验](research/2026-12-31-odd-checks.md)中，$j=20$ 的倒数侧直到第 8 阶才检出已知解 1122772。实验没有给出无穷性下界。

## 2026-12-31　除数交换、单端零格与双端矩阵

**固定相位 0 的部分结果证明稿，待独立复核。** 下面两条路径各有一个仍未证明的严格下界，单端路径只要求找到一个命中。两条路径采用同一无界二进制子列，模数带和检验窗不同。

* [单端除数交换](research/2026-12-31-single-switch.md)用 $Q=N^{7499/10000}$ 的模数带，将内部命中权重写成 $A_0=\gamma+\mathcal D_N+O(N^{-1/45000})$，$\gamma>0$。[三维格证明](research/2026-12-31-single-lattice.md)对绝大多数相关模数做七次差分，用来估计所有非零倍数的合计。还需独立证明 $\limsup\mathcal D_N>-\gamma$ 或给出强于余项的单侧余量。
* [双端余量](research/2026-12-31-single-remainder.md)将旧稿的归一化计数误差改为 $O(MN^{-1/6})$。在 $\omega=N^{-1/100}$ 时，指定模数 $M\le N^{3/40}$ 均有相对渐近。整数余量仍可全部非零。
* [联合矩阵的有理频率](research/2026-12-31-single-matrix.md)取 $Q=N^{19/20}$，在 $L=32N$ 保留两轴和剩余高频的联合符号。去掉 $|h|\le N^{1/10}$ 及既约分母 $\le N^{1/20}$ 两类之后，完整矩阵为 $(m/192)I_2+\mathsf T_N+O(N^{-1/60})$。未证 $\limsup\lambda_{\max}(\mathsf T_N)>-m/192$。
* [精确反演与误差障碍](research/2026-12-31-single-recover.md)证明仅用平方根附近的奇数模数也能从精确余数表恢复原数组，并构造几乎相同的余数表对应不同零格的非负实权例子。[四层有限核验](research/2026-12-31-single-checks.md)复算除数交换，前三层还核查了整数恢复。人工数组和有限样本都不决定无穷性。

## 2026-12-31　两轴与剩余高频的联合求和、相位零的整数余量

**固定相位 0 的部分结果证明稿，待复核。** 仍未证明 $\limsup\lambda_{\max}(\mathsf M_1+\mathsf M_2+\mathsf B)>m/192$。

* [整数余量与增长模数](research/2026-12-31-cell-modulus.md)把正核条件拆为一个窄实数区间和一个必须等于零的整数 $r$。式 (3) 在保留实数精度时给出指定模数 $M\le N^{1/40}$ 下 $M\mid r$ 的平滑计数。主项可以完全由非零倍数贡献。真正需要的模数 $d$ 与 $N$ 同阶。
* [频率条带](research/2026-12-31-cell-strips.md)合并一端频率较小的交叉项及两条轴，保留来自绝对位置的一阶项。式 (4)、(5) 将两端频率都超过 $H_1\asymp N^{68/87}/\ln N$ 的和与同一组修正对齐。
* [真实整数格号](research/2026-12-31-cell-joint.md)将联合矩阵化为单侧误差可控的分组和。对任意 $\epsilon>0$，[单端矩乘积稿](research/2026-12-31-cell-products.md)用 $O_\epsilon(N^{19/87+\epsilon})$ 个左右单端和的乘积计算每个矩阵元到 $o(1)$。若分组在读取标签前固定，指数为 $38/145+\epsilon$。仍缺零格与其余格的联合符号。
* [四层有限核验](research/2026-12-31-cell-checks.md)检查格号进位、额外负项及非零倍数。计数代价最小的分组在有限层可能给出更差的特征值下界。

## 2026-12-31　双端高频中的整条直线与两条坐标轴

**固定相位 0 的部分结果证明稿，待复核。** 取 $L=32N$，沿原二进制子列，仍未证明 $\limsup(D_{\rm out}+|C_L|)>-m/192$。

* [频率直线稿](research/2026-12-31-affine-lines.md)用两个整数指标的精确关系，合并 $sp-rq=h$ 上不同的高频项。对互素 $r>0,s\ne0$ 和 $|rs|(1+|h|)\le N^{1/6}/(\ln N)^2$，公共补集内这些直线的总贡献为 $O(1/\ln N)$。估计先沿各线求和，再对各线取模。[格和证明](research/2026-12-31-affine-geometry.md)处理异号方向的退化。
* [坐标轴与剩余矩阵](research/2026-12-31-affine-axes.md)把两轴分别化成真实端点短表。两轴各扣一次原点，剩余矩阵须与两轴相加后再取最大特征值。共同位移趋近零时，可在同一层同时出现剩余矩阵有固定正下界、完整矩阵半负定。这个位移构造未决定相位 0 的符号。
* [有限核验](research/2026-12-31-affine-checks.md)用整数余数筛检查九条直线。固定插值时间的三层小窗只检验符号和恒等式。

## 2026-12-31　两个端点的频率及最近正方向

**固定相位 0 的部分结果证明稿，待复核。** 仍未证明 $\limsup N^{5/6}(D_L+|C_L|)\ge0$。以下区分单端分布、原矩阵中的频率部分和、共同移动相位后的判据。

* [单个端点的平滑窗](research/2026-12-31-endpoint-window.md)在所选二进制层上将半径 $w$ 的任意短弧内的单端计数上界改为 $O(Nw+N^{19/58})$。在宽度为足够大常数乘 $N^{-39/58}$ 的单侧窗上可保证正质量。这一步没有同时控制两个端点。
* [两端频率](research/2026-12-31-endpoint-square.md)将 $f(n),f(l)$ 分别展开。两个端点的低频正方形、原来的低频带及二者的交集都有同一个主项 $m/192$。容斥后只留一份。式 (6) 将尚未控制的符号限制到 $\max(|p|,|q|)>H$ 且 $|p+q|>K$ 的部分。
* [正方向半径](research/2026-12-31-positive-radius.md)在公共位移邻域中给出下界，允许真实记录重叠。[四层有限核验](research/2026-12-31-radius-checks.md)包围了最近正方向的距离。在 $N=2^{51},2^{55},2^{61}$ 时，单位权硬窗在距零小于 $N^{-39/58}$ 处已有正方向，原点仍严格负定。

## 2026-12-31　内部矩阵与两个幂的十进制绝对位置

**固定相位 0 的部分结果证明稿，待独立复核。** 取 $E=N^{5/6},L=32N$。尚未得到 $\limsup E(D_L+|C_L|)\ge0$。本轮把需要计算的内部截断从 $E\ln N$ 缩到 $\lfloor E/\ln N\rfloor$，保留了一个会影响符号的负项。

* [对偶频率相消](research/2026-12-31-dual-gain.md)在差分后的对偶格上沿直线用五阶导数估计。[临界值曲面](research/2026-12-31-fold.md)另计梯度退化的区域。两者合起来给出 $pL$ 附近的平均单频界，允许稀疏例外。
* [内部矩阵](research/2026-12-31-inner.md)据此将单侧残差窗缩到 $N^{-1/6-\delta}$，其中 $\delta>0$ 固定且未优化。这一宽度仍远大于命中所需的 $1/N$。如果一层没有正核记录，得到 $D_L+|C_L|\le-c_1N^{-5/6+\delta}$。
* [十进制端点](research/2026-12-31-heads.md)从两个幂相对各自整数标签的实际偏移计算特征值，证明省去曲率修正总使带符号残差偏大。有限前缀构造的特征值误差为 $o(N^{-5/6})$，这部分不依赖上述平均单频界。仍须证明式 (6) 右端的有符号和能在无穷多层抵消表外损失。
* [整数区间核验](research/2026-12-31-head-checks.md)给出前缀包围、临界值多项式的复算和不同精度的端点配对。新增 $N=2^{55},2^{61}$ 两层分别保留 8、13 条记录，两层的单位权硬窗全矩阵均严格负定。实验的截断值按层选取。

## 2026-12-31　临界频带的负尾和真实整数标签

**固定相位 0 的部分结果，待独立复核。** 取 $L=32N$，沿用下一渐近分母平方确定的二进制子列。仍未证明 $D_L+|C_L|>0$ 在无穷多层成立。

* [与 $N$ 同阶的单频](research/2026-12-31-carriers.md)给出 $|S_k|\ll N^{5/6}$，适用于任意固定 $0<t_0\le |k|/N\le t_1$。证明同时计数平移方向和退化位置，再按行列式大小选择方格。
* [临界矩阵的负尾](research/2026-12-31-residual-tail.md)合并两组频率，在没有正核记录时得到 $D_L+|C_L|\le-c_*N^{-5/6}$。因此若能独立证明 $\limsup N^{5/6}(D_L+|C_L|)\ge0$，也能推出无穷多个原题真解。这一较弱的下界仍未证明。文末给出保留真实整数差、仅改变公共相位就能变号的对照。
* [端点配对](research/2026-12-31-residual-join.md)将 $D_{\rm rest}+|C_L|$ 的下界写成有符号的整数表求和。取 $Z=\lfloor N^{1/3}\rfloor$ 时，借助二次曲线计数稿得到 $O_\epsilon(N^{-1/30+\epsilon})$ 的截断误差。对 $Z\ge A N^{5/6}$、$2Z\le N/8$，还证明了区间 $(Z,2Z]$ 内有 $\gg Z^2$ 对负项方向分离，$A$ 是足够大的固定常数。
* [有限核验](research/2026-12-31-residual-label-checks.md)在 $j=22,36,45,51$ 四层均排除了指定开窗内的正核记录。$N=2^{51}$ 时仅靠两个真实负项即可证单位权矩阵严格负定。该检验不排除其他位置或尺度的真解。

## 2026-12-31　公共残差缩窗与两组频率

**固定相位 0 的部分结果，均为待复核的研究稿。** 原题的无穷性仍未证出。

* [二维格差分](research/2026-12-31-residual-lattice.md)把单侧公共残差窗从 $N^{-1/12}$ 缩到 $N^{-1/6}$ 量级。沿原来的无穷多个二进制尺度，窗内有 $\gg N^{5/6}$ 个不同整数差。所取单侧区间离零仍太远，所计的两个端点均未命中。
* [合并频率与二阶判据](research/2026-12-31-residual-bands.md)对长度 $\asymp N$ 的平滑频带给出 $O(N^{2/3})$ 的归一化上界，借助二次曲线计数稿可加强到 $O_\varepsilon(N^{3/5+\varepsilon})$。若临界宽度下的二阶矩阵在无穷多个所选尺度上有正方向，则沿该子列 $P_N\gg N^2$。低频部分已有正常数下界，其余频率能否持续抵消仍未解决。文末给出低频完全相同而判定相反的抽象模型。
* [有限核验](research/2026-12-31-residual-checks.md)在 $N=2^{22}$ 检查 41943 个差。$L=13$ 时迹为负但行列式也为负，$L=32N$ 时矩阵严格负定。用 `python residual_bands.py --check` 和 `python residual_bands.py --refine --check` 复算。

## 2026-12-31　临界宽度下的同标签质量与整数差

**固定相位 0。仍缺 $N^4P_N$ 在无穷多个二进制尺度上的独立增长下界。** 下面的解析结果均为待复核的证明稿。

* [同标签质量与近邻整数差](research/2026-12-30-label-differences.md)说明，若 $N^4P_N$ 沿子列趋于正无穷，已足以推出真解无穷，不要求标签数有界。每个近邻正差在同层最多出现一次，跨层最多出现两次。由此可用任意接近 1 的固定正权横窗给出条件下界，几乎处处的量词只涉及辅助参数。
* [保持原双窗](research/2026-12-30-time-mass.md)时，给出固定频率窗发生抵消所必需的中间距离质量，以及以时间差分布替代标签数上界的有限窗判据。尚未验证这些充分条件在无穷多个尺度成立。
* [公共残差](research/2026-12-31-common-residual.md)在不预设真解时，得到无穷多个二进制尺度上 $\gg N^{11/12}$ 个整数差的单侧 $N^{-1/12}$ 量级估计。所计的两端均未命中。足以使 $P_N\gg N^2$ 的残差测试需要 $1/N$ 量级。
* [有限间距排除](research/2026-12-30-gap-sieve.md)给出计算机辅助结论。若 $n\ge2^{100}$ 且 $n,n+d$ 同为真解，$d>0$，则 $d>10^{18}$。两组坐标均排除了 171300 个斜率候选。该结果不要求真解已经被枚举。

## 2026-12-30　有限频率的精确计数与连续枚举

**固定乘数 1。无穷性与对数计数律仍未证明。** 下面的解析结果是待独立复核的证明稿。

* [二阶判据](research/2026-12-30-two-by-two.md)把每个充分大的 $[N,2N)$ 分组，每组只需三个实数和 $s_0,s_1,s_2$。该区间有解当且仅当至少一组满足 $s_0+s_2>0$ 或 $s_0s_2-s_1^2<0$。尚未证明无穷多个二进制尺度上至少一组通过这个检验。
* [计数矩阵](research/2026-12-30-inertia.md)把 $[N,2N)$ 内的真解数表示为实对称矩阵超过 $e^{-\lceil(\ln N)^3\rceil}$ 的特征值个数。对每个充分大的整数 $N$ 适用，包含贴边解。矩阵保留小分母，只用非零频率。[四个有限证书](research/2026-12-30-inertia-checks.md)核实了原构造的 1、0、2、1 四个计数结果。
* [线性带宽版本](research/2026-12-30-linear-band.md)对任意固定 $a>0$ 使用 $1\le |h|\le(2\ln10+(\ln N)^{-a})N$。常数 $2\ln10$ 对逐个整数使用零均值、弧外非正的测试渐近最优。尚缺无穷多个层上正特征值的独立下界。
* [带符号的横窗](research/2026-12-30-walsh.md)对固定频率窗分离同一标签的贡献。在允许给横窗乘符号后，条件结论不再要求主要标签个数有界。全正号的原始 $S_N$ 仍未解决。文末有一个非负权反例模型。
* [无间隙枚举](research/2026-12-30-cube-sieve.md)覆盖 $1\le k<10^{27}$，**共 25 个解**，最大为 $809676660680685057926257399$。以前完整枚举到 $3\cdot10^{18}$ 得 17 个解。扩展区间的 8 个都已在旧的局部窗口中出现。新筛法需要支持 128 位整数的 C++17 编译器，原 Python 实验不受影响。

```bash
python inertia_check.py --check
python cube_sieve.py --check --threads 8
```

## 2026-12-30　双窄窗下二阶修正的抵消

固定相位 0，沿用[双窄窗稿](research/2026-12-30-crossing-grid.md)的 $S_N$。**仍未独立证明 $\limsup_{N=2^j\to\infty}N^4|S_N|>1$。** 以下推导待独立复核。

* [方向差抵消公式](research/2026-12-30-tilt.md)把 $R_0-R_1$ 与一批不同方向的交叉项合并，合计为 $d_Y+O(N^{-27/5})=o(N^{-4})$。局部权依赖 $N^{5/3}(z_a-z_b)$，其中 $z_a=N(\alpha-p/q)$。这一步不预设真解存在。
* [大分母稿](research/2026-12-30-reweight.md)用接近 1 的正权重建每条保留射线的全部倍数。剩余和只需 $q\ge N^{17/6}$ 的方向和单列的 $-Y$。两端都是大分母时还可要求 $|pq'-p'q|>N^3/8$。权重不能直接改成 1。
* [临界宽度稿](research/2026-12-30-remainder.md)在整数左右各取一组距离为 $N^{-1/2}$ 量级的驻点。两组的交叉项重建整数标签相同的平方权。对四次方覆盖窗，[有界标签稿](research/2026-12-30-bounded-labels.md)证明若这部分 $N^4P_N$ 沿子列趋于无穷且 $P_n>N^{-9}$ 的标签个数有界，则存在一个固定频率窗使 $N^4|S_N|$ 无界。**这些前提尚未证明。**
* [有限复算](research/2026-12-30-tilt-checks.md)在五个尺度的指定二次幂分母上核对 96 个矩和权重正性。运行 `python tilt.py --check`。没有计算全尺寸 $S_N$。

## 2026-12-30　两段高频之差与不同方向的近邻穿越

**仍缺完整补集的下界。** 固定相位 0，$N=2^j,\ D=N^2/8$，只单列 $q_0=16N$ 的指定方向。目标仍为[原差值](research/2026-12-30-doubling-ray.md) $\Delta_N=H_{2D}(L-Y)-H_D(L-Y)$ 满足 $|\Delta_N|>N^{-4}$ 无穷多次。以下是待独立复核的证明稿。

* [两对完整射线](research/2026-12-30-crossing-rays.md)在每个充分大的层上各自给出绝对值 $\asymp N^{-301/100}$ 的交叉项，一正一负。可以先给定允许的频率窗。固定同一分母，对一段奇分子光滑求和后，不同方向的交叉项总和却小于任意固定负幂。
* [局部配对分布](research/2026-12-30-crossing-density.md)给出 $D|t_i-t_j|\le1/6$ 内负的 $N^7$ 量级贡献。在 $D(t_i-t_j)=1/3$ 附近有同阶正项。即使只取整个频带都非驻相的方向，前一种局部下界也成立，故不能按固定距离截断。
* [完整穿越公式](research/2026-12-30-crossings.md)把 $\Delta_N$ 写成同方向正主项、不同方向的带符号和及二阶修正，余项 $O(N^{-27/5})$。[两个窄窗](research/2026-12-30-crossing-grid.md)消去正主项，把问题限制到整数附近的驻点，仍保留单列方向和小分母修正。
* [按原频率差分组](research/2026-12-30-crossing-lags.md)时，完整和可排除 $N^{51/50}\le |h'-h|\le\delta N^2$，补集须保留与单列方向的混合项。短差值的主项含未知的真解平方权。
* [有限复算](research/2026-12-30-crossing-checks.md)在五个尺度核对了 20 对穿越间距与零阶核符号。运行 `python crossing_pairs.py --check` 和 `python crossing_pairs.py --bits 256 --check`。没有计算全尺寸差值。

## 2026-12-30　三类奇行列式和两组高频的独立下界

相位固定为 0。**仍未证明合并后 $Z_N$ 的独立负幂下界。** 以下推导待独立核验。格网部分沿用渐近分数尺度，平方和部分使用二进制尺度 $N=2^j$。

* [嵌套格网的奇偶分解](research/2026-12-30-odd-pairs.md)把 16 种配对变为半格平移。每个方向只需三类行列式为奇数的配对，就能消去非零半格的信号。新的充分条件先逐方向取三个数的最小值和正部，再求和。
* [逐矩估计](research/2026-12-30-doubling-moments.md)给出反向驻相后的 $O(\log(2d)/r)$ 误差。[倍角判据](research/2026-12-30-doubling.md)对 $N^{16}\le d\le H_*^{1/3}$，在原分组下推出 $d^{-1}\min(\|L_>\|^2,\|L_\le\|^2)\gg Q\log(d)/(Nd)$。两组仍可近乎完全反向。全边界维数下，原题等价于无穷多个层上有相邻的矩区间满足该稿式 (8)。
* [短版](research/2026-12-30-doubling-short.md)用 $d=N^2$，另取一段连续分母与其完整补集，各自的归一化平方和下界为 $N^{-11/4}\log N$ 的常数倍。所有项合并后的定义保持不变。
* [只单列一个方向](research/2026-12-30-doubling-ray.md)时，若无解，补集在两个高频段上的平滑平方和之差为 $O(N^{-49/10})$。在无穷多个层上独立证明差值的绝对值超过 $N^{-4}$ 就足够推出 $Z_N\gg N^{-9}$。这个条件尚未验证。
* [整数复算](research/2026-12-30-doubling-checks.md)说明只删除低阶矩也能产生严格增长。运行 `python doubling.py --check` 和 `python doubling.py --bits 384 --check`，原始数据见[快照](data/doubling.jsonl)。

## 2026-12-30　高频平方和的独立下界为何还不够

**相位固定为 0，原题无穷性仍未证明。** 对前一稿定义的[完整高频平方和](research/2026-12-30-energy.md)，本轮同时研究正下界和无解时的上界。下列结果均为待独立复核的证明稿，$N=2^j$。

* [无解上界](research/2026-12-30-energy-gap.md)由 $O(j^{-5})$ 改为 $O(N^{-1/6}(\ln N)^{-4})$。若能独立证明 $N^{1/6}(\ln N)^4 E_N$ 无界，就足以推出无穷性。某些连分数尺度还有更强上界。
* [连续分母段](research/2026-12-30-strips.md)可以不依赖真解数而得到正下界。合并不同段时，段间的交叉项仍可能抵消。[完整和的独立下界](research/2026-12-30-probe.md)对特选的固定光滑窗成立，量级小于任意固定负幂，尚不能排除有限收敛。甚至完全避开整数的窄窗也能产生正残量。
* [同一高频范围内补回小分母](research/2026-12-30-cancellation.md)得到另一统计量 $Z_N$。无解时它小于维数 $d$ 的任意固定负幂。若有无穷多个层能证明 $Z_N\ge d^{-A}$，其中 $A>0$ 固定，就足够。短版取 $d=N^2$，只保证检测内区。全边界版代价较高。**尚无这种独立下界。**
* [有限核验](research/2026-12-30-lower-checks.md)在五个大尺度上核验单个方向的连续相位穿越。运行 `python energy_lower.py --check`。穿越数不能计入原题解数。

## 2026-12-30　从非零交错样本检验有限收敛

**后续进展见上节。** 以下是高频平方和的原始判据，保持乘数 1，追问再前一稿的联合统计量能否收敛到有限值。

* [从交错样本构造总量](research/2026-12-30-samples.md)直接用原有非零格点，不逐项舍入或判正。利用精确上边界 $n+1$ 得到固定圆弧的计数恒等式。[小分母下界](research/2026-12-30-primitive.md)表明，在有符号的和中，合并每个方向的所有倍数后，约分分母 $q\le N^{267/400}$ 的总负损失在二进制尺度上可求和。
* [高频矩阵](research/2026-12-30-matrix.md)给出两种互斥的特征值范围。若联合统计量有限收敛，则最大特征值的正部至多为 $O(j^{-4})$。若真解无穷，则无穷多个 $N=2^j$ 上它至少是矩阵维数的固定正比例。
* [去对角平方和](research/2026-12-30-energy.md)把维数改为 $d=N^2$。只用约分分母 $q>N^{4/3}/(\ln N)^2$ 的显式高频，按式 (1) 先合并每个矩阵元内的所有频率，再对第 $N+1$ 至 $d-1$ 个非零矩取加权平方和 $E_N$。有限收敛迫使 $E_{2^j}=O(j^{-5})$。真解无穷则有无穷多个 $j$ 使其超过固定正数。全边界版的最高频率为 $\lceil\exp((\ln N)^3)\rceil$，代价很高。**尚未证明 $\sum_j E_{2^j}$ 发散。**
* [整数复算及反例](research/2026-12-30-sample-checks.md)使用另一个对数交错判据，核对 15 个区间、固定圆弧和低阶漏报。运行 `python sample_bias.py --check`。未计算全尺寸高频矩阵，未扩大已知完整枚举范围。

## 2026-12-30　只用原排列的跨尺度判据

[原排列稿](research/2026-12-30-unshifted.md)保留每个单模数重构值的符号，按所在层做奇函数归一化。令 $H$ 为 $[2^J,2^{K+1})$ 内真解数。对所有 $K\ge J$，把每个值除以区间长度，跨层合并后取正部积分，得到
$$
 (1/4-o_J(1))H-O(e^{-cJ^{5/2}})\le L_{J,K}\le H+O(e^{-cJ^{5/2}}).
$$
同一条二进制路径上的三个近点只能出现在局部连续三层。这限制了较粗负项的大小和较细负项的覆盖面积。若保留平方积分，预先给部分层乘 $13/10$ 也能得到可比较的下界。两种办法都使用原来的区间编号、固定乘数 1，不限制总层数。证明稿仍待复核。

固定起点后，原题等价于联合和的 $L^1$ 范数加上其带符号积分趋于无穷。**仍未从交错样本独立证明这个量无界。** 运行 `python -m unittest discover -s tests -p test_unshifted.py -v` 查看有限核验。

## 2026-12-30　把跨层抵消控制到实际正贡献的相对尺度

[区间平移稿](research/2026-12-30-separation.md)保留乘数 1 和原来的单模数样本，只改变各层整数在实轴上的区间编号。令 $D$ 为各层分别取正部后的平方积分之和，$P_t$ 为先在平移 $t$ 下合并各层、再取正部的平方积分。在 $J\le j\le K\le2J$ 中，对 $[J^{12},2J^{12}]$ 内任意 $M$ 个不同整数平移，得到 $\sum_t |P_t-D|\ll D$。平均误差降至 $O(D/M)$，允许正贡献极小。

另取 $J=l^2,\ K=(l+1)^2-1$，每段只需原编号和 $l^2+3$ 两种编号。保号归一化后的联合量超过 $1/2$，当且仅当这一段有真解（充分大的 $l$）。[有限反例与核验](research/2026-12-30-separation-checks.md)中，某个单独平移使模型里的真解 1542 被两个负项完全抵消。运行 `python separation.py --check`。这些结论待独立复核，**尚缺无穷多段出现正贡献的证明**。

## 2026-12-30　固定相位 0 下的跨尺度联合正性

令 $J\le K\le2J$，$H$ 是 $[2^J,2^{K+1})$ 的真解数。新稿把各层的整数 $n$ 放到 $[1,2)$ 上的区间 $[n/2^j,(n+1)/2^j)$。这里积分只用来核对二进制区间是否重合，乘数始终为 1。

* [保留正负两种符号](research/2026-12-30-signed.md)时，先相加再取正部的平方积分，相比各层分别取正部再算平方和，损失至多为 $o(J+H)$。这一估计使用固定代数中心的十进制逼近性质。**还没有独立的正贡献下界。**
* [同路径重复计数与联合能量](research/2026-12-30-joint.md)给出一个上界。当 $X=2^J$，$X\le n<2X^2$，$0\le b<2^r$ 时，满足 $n$ 和 $2^rn+b$ 都是真解的整数对 $(n,b)$ 至多有 $O(4^r)$ 个。从单模数样本恢复整数标签后，任取模长为 1 的层系数，平方积分为 $H+O(H^{3/4})$。只要 $H>0$，它至少为 $1/2$。此下界仍允许整个区间无解。
* [嵌套路径与三层构造](research/2026-12-30-paths.md)限制了同一条路径上的多次命中。对放宽的目标，可以在连续三层同时匹配接近一半的十进制前缀。这个构造没有给出全匹配。
* [有限计算](research/2026-12-30-joint-checks.md)排除了 $k\le10^{100000}$ 时 $k$ 与 $2k$ 或 $2k+1$ 同为真解的可能。运行 `python joint.py --check`。这一上限只用于相邻配对，该轮所有单个解的完整枚举到 $3\cdot10^{18}$。以上证明稿均待独立复核。

## 2026-12-29　固定相位 0 与单模数交错和

**全覆盖判据，尚缺无穷多次的正下界。** [证明稿](research/2026-12-29-parity-cover.md)在每个 $N=2^j$ 只用 $L=2\lceil N^{1/3}/8\rceil$ 的非零样本。调整局部方向和两条真实边界，先对每个小区间做交错和，再取正部相加为 $\mathcal P_N$。充分大时，$[N,2N]$ 有解必使 $\mathcal P_N>\exp(-(\ln N)^3)$，而通过该阈值必在 $[N-N^{2/3},2N+N^{2/3}]$ 有解。因此这些尺度无穷多个与原题等价。证明使用相位 0 的对数线性形式下界。

* [保留原窗口与原模数](research/2026-12-29-parity-fixed.md)时，奇数项和去掉原点的偶数项有相同的正主项，逐方向差值的绝对值之和为 $O_\varepsilon(R^{9/10+\varepsilon})$。原总和可以用每方向 $O_A(\log R)$ 个加权近邻样本逼近到 $O_A(R^{-A})$。这未判定原总和的符号。
* [真实区间的整值版本](research/2026-12-29-parity.md)中，单区间交错和达到 2 就有真解。每个固定真命中区间在偶模数中的检出密度为 $1/4$。密度针对变动的模数，不能推出指定尺度有解。
* [整数复算与反例](research/2026-12-29-parity-checks.md)覆盖 606 层，逐层检验前 4096 个偶模数。不同层先合并会误报。运行 `python parity.py --check`。以上三篇均为待独立复核的证明稿。

## 2026-12-29　每个充分大位数的七成前缀与右根短弧

**固定乘数 1 的部分结果，待独立复核。** [七成前缀证明稿](research/2026-12-29-seven-tenths.md)给出每个充分大的 $d$，至少有 $10^{d/5}$ 个不同的 $d$ 位指数 $k$，其前 $\lceil7d/10\rceil$ 位与 $2^k$ 相同。精确的比例下界为 $23317497/33309820$ 再扣除有界位数。由此提高了原来每个位数的 $51/73$，沿部分位数的 $3/4$ 仍更长。这里没有算出起始位数。

* [两类指数和](research/2026-12-29-prefix-sums.md)逐次处理差分、短移位和光滑 Poisson 变换。`python prefix_bound.py --detail` 用分数复算 57 项的幂次。另用两种偶阶导数处理多行本原方向。
* [右根与孤立性](research/2026-12-29-prefix-distance.md)给出所有充分大下方渐近分数的 $qD_q\ll X^{9992323/33309820}$，同时处理任意弧起点。要用 P1 解决原题，仍需在指定起点 0 无穷多次达到严格小于 $1/2$ 的固定界。[有限复算](research/2026-12-29-prefix-checks.md)覆盖前七个分母的 1,771,061 层，运行 `python root_cover.py --check`。
* [单模数交错和](research/2026-12-29-prefix-grid.md)给出另一条独立的充分条件。改用带限下界，取 $L=2\lceil R/8\rceil$，每个方向只用一条线上除原点外的 $L-1$ 个样本。仍未证明相位 0 下这个交错和无穷多次有严格正余量。

## 2026-12-29　不同模数的有理扭转与两模数下界

本轮得到两条可分别检查的路线。仍未证明相位 0 的实部在无穷多个尺度上有严格正余量。以下解析结论都是待独立复核的证明稿。记 $N=Q^2=R^3$，$Q$ 是渐近分数分母。

* **直接给计数作下界。** [两模数判据](research/2026-12-29-moduli-minorant.md)用 $L\asymp R^{6/5}$ 的偶数和 $L/2$，同时改变辅助窗口宽度。得到 $(4\operatorname{Re}\mathcal A_2-\operatorname{Re}\mathcal A_1)/3\le C_0 C_N^{[2]}+O(R^{-1/5})$。同一格网上的对角趋于 $D_0>0$。还需证明非对角项在相位 0 无穷多次超过 $-D_0$ 一个固定正量。这条判据不依赖宽窗计数稿式 (A)。
* **缩小剩余行列式范围。** [跨模数比较](research/2026-12-29-moduli.md)用频率差消去变化的模逆。一宽一窄配对保持完整平方计数。[频带缩减](research/2026-12-29-moduli-band.md)将新加权和限制在 $R^{1+\eta}<|\det(j,k)|<2Q/R^\kappa$，其中 $\eta,\kappa>0$ 足够小。下端仍依赖宽窗计数稿式 (A)。[新过渡尺度](research/2026-12-29-moduli-edge.md)给出逐项估计失效的界线以及标量求和公式。
* [有理采样](research/2026-12-29-moduli-sampling.md)控制原来窄窗口的相邻分母之差和等差数列求积误差。[四个分母的复算](research/2026-12-29-moduli-checks.md)给出事后选定的同一光滑窗口，让八个含全部频率对的扭转同时为负。运行 `python moduli.py --check`。

## 2026-12-29　大行列式的精确相位差与过渡区

本轮得到一组新的充分条件，解析部分仍待独立复核。记 $N=Q^2=R^3$，$Q$ 为渐近分数分母。

* [频带稿](research/2026-12-29-band.md)用两个带符号窗口保持原来的平方计数，将剩余加权和限制在 $R^{1+\eta}<|\det(j,k)|<2R^{3/2+\epsilon}$。其中 $\eta>0$ 足够小，$0<\epsilon<1/12$。权重已改变，这不代表旧和的每个行列式都分别受控。
* [精确平移](research/2026-12-29-band-shift.md)将两频率间的行列式变成相互平移，保留完整对数相位。[下端估计](research/2026-12-29-band-limit.md)依赖此前较宽窗口的计数稿。当前缺口是在相位 0 的无穷多个尺度上，证明频带稿式 (6) 的实部超过 $-D_2$ 一个固定正量。
* [过渡区公式](research/2026-12-29-band-transition.md)表明新函数与原窗口平方的全部多项式矩都相同，但仍可能取负值。[有限复算](research/2026-12-29-band-checks.md)在 70 对样本中检出 27 对驻相首项符号被线性近似判反。另用有理扭转给出包含全部频率对的负例。复算命令为 `python detband.py --check` 和 `python twists.py --check`。

## 2026-12-29　同一既约方向的倍数与非平行对

本轮继续研究相位 0。令 $N=Q^2=T^6,\ H=T^4,\ R=T^2$，其中 $Q$ 是渐近分数分母。以下均为待独立复核的证明稿。

* [合并全部倍数](research/2026-12-29-rays.md)得到一个含 Hurwitz zeta 函数的实核。用光滑截断选出约分后分母 $a\lesssim HT^\eta$ 的方向，某个 $\eta>0$ 下，这部分总实部有 $-o(1)$ 的下界。此处保留了这些方向的所有倍数。
* [平方和与抵消](research/2026-12-29-ray-moments.md)给出合并后正、负两部分各自与 $\sqrt N$ 同阶。组内不同倍数的交叉项在总平方和中趋于零。这个结论仍允许不同既约方向相消。
* [按频率差分组](research/2026-12-29-ray-lags.md)与[小行列式估计](research/2026-12-29-ray-determinants.md)将一个充分条件缩到同一物理方向内的非平行高频对。可以排除 $0<|\det(j,k)|\le R^\kappa$ 的总贡献，其中 $\kappa>0$ 很小。更大行列式部分在相位 0 下仍缺严格的实部下界。
* [区间算术复算](research/2026-12-29-ray-checks.md)核对了 96 条既约方向，14 条的第一项为正，合并全部倍数后变负。另用 24 组非平行对验证相位差的符号与误差界。运行 `python rays.py --refine` 复核[快照](data/rays.jsonl)。

## 2026-12-29　指定相位下的唯一候选与两侧逼近

* [切点判据与稀疏尺度反例](research/2026-12-29-tangents.md)选出一族原始块。每个有理方向只需检查一个整数，满足式 (3) 就能推出 $J_1=\{0\}, J_0=\varnothing$。该式同时保留层高和余数位置。反例给出能在预先选定的稀疏尺度上一直避开命中的固定相位集，未指定相位 0。
* [固定相位计数稿](research/2026-12-29-tangent-law.md)延续独立分支的格方法，利用行列式和模逆处理切点限制。结论待独立复核。对 $N=Q^2$，$Q$ 为充分大的渐近分数分母，存在 $\eta>0$，使乘数 1 下有 $\gg N^{1/3-\eta}$ 个不同的原始单候选块，从上方逼近整数到 $\asymp N^{-2/3-\eta}$ 的对数距离。从下方也有同样数量。两侧都允许 $J_1=J_0$，真解要求约 $1/N$ 的单侧窗口。
* [真解宽度下的高频和](research/2026-12-29-tangent-critical.md)将候选限制在切点左侧。低频给出正主项，可能抵消它的高频项满足 $0.015<(dp-rq)H/d<0.046$，每个对偶向量至多对应一个切点。尚缺相位 0 下式 (3) 的实部下界。
* [有限复算](research/2026-12-29-tangent-checks.md)在五个预选尺度上遍历 15,890 个方向。通过放宽窗口的 69 个点中，34 个偏小，35 个偏大，均未命中。另以第 24 个已知解反选尺度，核验了切点判据式 (3) 的正例。运行 `python tangents.py --check` 复算[快照](data/tangents.jsonl)。

## 2026-12-29　孤立解和单候选原始分段

原分段中，一个指数的全匹配等价于它的下标落在 $J_1\setminus J_0$。新工作参考了独立分支 [research/fixed-prefix-counts 的 a624fa5](https://github.com/harrykane8816627373-cell/powers-of-two-self-prefix/tree/a624fa55aa0e73d9e4a32d79d247bfb32596749f)。以下均为待独立复核的研究稿。

* **固定乘数 1。** [按切点高度筛选有理斜率](research/2026-12-29-isolated.md)及[按层差排除近邻](research/2026-12-29-small-row.md)给出每个充分大的 $d$ 至少有 $\gg 10^{15d/73}$ 个 $d$ 位指数与 $2^k$ 的前 $\lfloor51d/73\rfloor-O(1)$ 位相同。独立分支的相应比例是 $9/13$，它的数量下界较大。新稿还证明，允许按指数分别微调乘数时，可以使这些匹配变成半径 $\gg k^{49/73}$ 内的孤立全匹配。所需相位变化为 $O(k^{-51/73})$，目标区间本身只有 $\asymp 1/k$。
* **几乎所有固定乘数。** [单候选证明稿](research/2026-12-29-singletons.md)给出无穷多个原始块只有一个候选，并满足 $J_1=\{0\},J_0=\varnothing$。这类命中可以同时具有接近指数本身的孤立半径。弱收敛步骤不能指定相位为 0。
* **有限检验。** [逐块核验](research/2026-12-29-isolation-checks.md)在 33 个已知解中重建了 23 个单候选块。对全部 16 位指数，乘数 1 附近有 26 个命中相位区间，最近的两条仍在 1 两侧留下严格空隙。见[原始块数据](data/isolation.jsonl)和[相位区间数据](data/arcs.jsonl)。

## 2026-12-29　真解间距与全区间搜索

**有限范围的间距结论。** 若 $u<v$ 都是解，且 $u\le10^{2000}$，则 $v-u>\sqrt u$。[计算机辅助证明稿](research/2026-12-29-gaps.md)把可能违反结论的数对归到 985 个连分数渐近分数，再以整数区间算术全部排除。这个上限只用于间距。一个没有新解的区间也符合间距结论。

* [局部斜率法](research/2026-12-29-blocks.md)把长约 $k^{2/3}$ 的一段指数压缩到一条候选直线上，解至多组成两段等差数列。计数和按段输出需要 $O(N^{1/3}\operatorname{polylog}N)$ 位运算。文中还给出两个偏小近似值推出真解的充分条件，并解释这一条件为什么很难反复满足。
* [全尺度几何估计](research/2026-12-29-global.md)将上一轮特殊区间的格点上界推广到任意 $[N,2N]$，允许去掉一条异常直线。其余点数为 $O_\varepsilon(N^{3/10+\varepsilon})$。这份证明稿需要独立复核。
* [复算记录](research/2026-12-29-block-checks.md)覆盖 $1\le k\le3\cdot10^{18}$ 的所有整数，得到 17 个已知解。通过 [pairs.py](pairs.py) 可复算间距，通过 [blocks.py](blocks.py) 可复算解集。[负区间之差](research/2026-12-29-blocks.md)给出两个变号仍不足以保证命中的反例。

## 2026-12-29 续篇　对偶和的两支

**同一频率的两个候选互斥。** 令 $t=\{\ell\log_{10}2\}$，它们的驻点之比为 $(t+1)/t>2$，不可能同时落在 $(2,3)$。上一轮建议的同频配对因此不成立。

* [对偶和的算术结构](research/2026-12-29-dual.md)给出跨频率的倍数关系。证明稿将单支和的上界从绝对值估计 $O(\sqrt X)$ 降到 $O_\varepsilon(X^{3/10+\varepsilon})$。按最大公因数分组、组内相加后再取绝对值，所得总和为 $O_\varepsilon(X^{13/40+\varepsilon})$。两者仍允许正主项被抵消。
* [几何引理](research/2026-12-29-dual-geometry.md)用六点行列式和抛物线的方向限制来估计窄带内的整数点。这里最需要独立检查的是差商等式 (D) 和使用它时的符号。
* [带符号实验](research/2026-12-29-dual-checks.md)直接核对前两个尺度的两支、原始加权和与实际余项。两支先异号，后同为负。运行 `python dual.py --check` 可重算[数据](data/dual.jsonl)。

## 2026-12-29 的第一轮进展

这次直接研究指定乘数 1。下述证明稿及数值结果仍不能解决无穷性。

* [P1 的右根距离](research/2026-12-29-p1.md)给出 $qD_q\ll X^{1/3}$，并用对数线性形式的下界得到对所有充分大分母一致的 $D_q\ll q^{-\delta}$，其中 $\delta>0$。尚未把 $D_q$ 控制到目标的 $1/q$ 尺度。
* [P2 的驻相公式](research/2026-12-29-p2.md)把一个充分条件缩小到显式有限频带，每个正频率至多需要两个整数项。证明了这一类带符号下界所需带宽的严格下限。主要障碍是剩余和的负方向估计。
* [全层实验与复现方法](research/2026-12-29-checks.md)覆盖前九个分母的 66,122,695 层，精确判据找回 4 个已知解。只有两个满足更强的半单位距离条件。两套精度和插值参数的结果一致。

## 前一轮结果

| 研究对象 | 结果与边界 |
|---|---|
| 原题，乘数固定为 1 | [部分证明](docs/01-distance.md)给出无穷多个 $d$ 位的 $k$，其前 $\lfloor3d/4\rfloor-1$ 位与 $2^k$ 的开头相同。全部 $d$ 位一致仍待证明。 |
| 两个零点到同余类的距离 | [精确判据](docs/01-distance.md)给出向左和向右的允许距离。切点附近单层需要控制到 $O(\sqrt q)$，离开切点可同时考察约 $q$ 层，每层需控制到常数距离。 |
| 把 $2^k$ 换为 $10^\theta2^k$ | [均方证明稿](docs/02-metric.md)得到对几乎所有 $\theta\in[0,1)$，命中次数渐近于 $\log_{10}N$。还给出右根所在指定区间列的计数律。两者都允许 $\theta=0$ 例外。 |
| 固定层和多层的比较 | [有限计算](docs/03-computation.md)中固定层的 64 个候选均未命中。另在 8 个区间完整扫描，找回已知解 77075 和 2111259099790。 |

## 为什么要变换层

取 $\log_{10}2$ 的一个下方渐近分数 $p/q$。固定 $h=qm-pk$ 后，$k$ 位于一条公差为 $q$ 的等差数列上。记 $L=q\ln2-p\ln10$，考察

$$
F_h(t)=\exp((Lt-h\ln10)/q)-t .
$$

等差数列上的命中恰好满足 $0\le F_h(k)<1$。有两个根时，在左根向左、右根向右寻找最近的数列项。根之间的点即使距离很近，误差方向也不对。

以 $p/q=59/196$ 为例，初选层 $h_0=-826$ 没有命中。改为 $h=-813$ 后，右根外侧约 $0.574$ 处的数列项 $k=77075$ 命中。怎样证明指定乘数下无穷多次出现足够小的单侧距离，是当前的主要问题。

## 从这里继续

1. 先读 [AGENTS.md](AGENTS.md) 和 [下一轮研究任务](docs/04-next.md)。P1 给出右根距离的充分条件，P2 给出傅里叶和的充分条件。
2. 用 Python 3.10+ 重现原基线，无需安装第三方库。`isolation` 和 `arcs` 分别复查原始块和完整 16 位区间。

```bash
python -m unittest discover -s tests -v
python study.py roots --check
python study.py bands --check
python prefix_bound.py --detail
python root_cover.py --check
python moduli.py --check
python study.py scan --range 59 196 45298 90594
python layers.py --count 3 --direct --check
python phase.py --check
python dual.py --count 1 --check
python pairs.py --check
python isolation.py isolation --check
python isolation.py arcs --check
python blocks.py --limit 1000000000000
```

3. 早期实验见 [cert.py](cert.py)、[study.py](study.py) 和[数据说明](docs/03-computation.md)。九个右根窗口见 [layers.py](layers.py) 和 [phase.py](phase.py)。重算全部右根窗口用 `python layers.py --check`。重算到 $3\cdot10^{18}$ 的全区间用 `python blocks.py --check`。两者各需几分钟。请用[研究记录模板](research/TEMPLATE.md)保留新尝试的结果和障碍。

## 相关资料

* [Fang, Self-Referential Leading Digits of Exponential Sequences](https://arxiv.org/abs/2607.23662) 讨论等价判据、结构及有限搜索。
* [MathOverflow 上的原题讨论](https://mathoverflow.net/questions/253896/n-such-that-decimal-digits-of-2n-begins-with-n) 和 [van de Lune 的早期工作](https://ir.cwi.nl/pub/7417/) 提供问题背景。
* [Boshernitzan 和 Chaika 关于 Borel–Cantelli 数列的论文](https://arxiv.org/abs/0910.5412) 提供几乎处处收缩目标问题的背景。这里的特殊相位估计在仓库中单独推导。

## English summary

The [finite-frequency matrix](research/2026-12-30-inertia.md) gives a proposed exact count, including boundary hits, via the number of eigenvalues above a small positive threshold. The [linear bandwidth variant](research/2026-12-30-linear-band.md) approaches the sharp leading constant for its class of one-variable tests. The [two-by-two reduction](research/2026-12-30-two-by-two.md) tests the trace and determinant in each group. Positivity infinitely often remains open. A separate [integer sieve](research/2026-12-30-cube-sieve.md) covers $1\le k<10^{27}$ with 25 known hits.

The [new fixed-phase draft](research/2026-12-29-seven-tenths.md) gives at least $10^{d/5}$ exponents with $\lceil7d/10\rceil$ common leading digits for each sufficiently large digit length $d$. The [right-root estimate](research/2026-12-29-prefix-distance.md) bounds a one-sided distance on every large lower-convergent scale. Both statements await independent review. The [single-grid criterion](research/2026-12-29-prefix-grid.md) still requires a signed lower bound at phase zero.

Does the decimal expansion of $2^k$ start with $k$ infinitely often? The fixed case remains open here. These working notes derive a one-sided lattice-distance criterion, a partial matching-prefix result and a proposed almost-everywhere counting theorem for $10^\theta2^k$. The last theorem does not specialize to phase zero. See [the research queue](docs/04-next.md) for two explicit sufficient conditions and [the reproduction guide](docs/03-computation.md) for integer-only checks.

The [fixed-phase distance notes](research/2026-12-29-p1.md) and [stationary phase reduction](research/2026-12-29-p2.md) address phase zero directly. The [new experiment](research/2026-12-29-checks.md) covers every right-root layer of the first nine selected scales.

The [dual-sum follow-up](research/2026-12-29-dual.md) rules out same-frequency pairing, studies common divisors across frequencies and derives upper bounds using a [thin-strip lattice count](research/2026-12-29-dual-geometry.md). The one-sided estimate needed for infinitude remains unproved.

The [gap argument](research/2026-12-29-gaps.md) certifies $v-u>\sqrt u$ for two hits $u<v$ with $u\le10^{2000}$. The [adaptive blocks](research/2026-12-29-blocks.md) give a compressed search and count in $O(N^{1/3}\operatorname{polylog}N)$ bit operations. The earlier [complete enumeration](research/2026-12-29-block-checks.md) goes up to $3\cdot10^{18}$ and recovers 17 known hits.

The [isolated-hit draft](research/2026-12-29-isolated.md) gives a proposed matching-prefix ratio of $51/73$ up to a bounded number of digits on every sufficiently large decimal decade. The [singleton argument](research/2026-12-29-singletons.md) gives infinitely many one-candidate hits for almost every phase. Infinitude at phase zero remains unproved.

The [comparison across moduli](research/2026-12-29-moduli.md) groups exact determinant twists by frequency difference. The [two-modulus draft](research/2026-12-29-moduli-minorant.md) gives a sufficient condition on two nested grids. Controlling their off-diagonal sum at phase zero remains open.
