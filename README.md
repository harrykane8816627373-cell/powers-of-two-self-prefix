# 当 $2^k$ 的开头是 $k$

**原问题仍未解决。** 本仓库研究是否有无穷多个正整数 $k$ 满足

$$
k\,10^m\le 2^k <(k+1)\,10^m\qquad\text{对某个整数 }m\ge0 .
$$

例如 $2^6=64$，$2^{10}=1024$，下一个解是 $1542$。数列见 [OEIS A100129](https://oeis.org/A100129)。Zihang Fang 的[预印本第 7 节](https://arxiv.org/pdf/2607.23662#page=47)将无穷性及对数计数律列为开放问题 7.1 和 7.2。下列推导是待独立检查的研究稿，未主张文献首创性。

## 2026-12-29　每个位数的匹配下界和连续空段

令 $N=10^{d-1},\ B=10^s$，$M(d,s)$ 为 $d$ 位整数 $k$ 中，$k$ 与 $2^k$ 至少前 $d-s$ 位相同的个数。以下推导都固定乘数 1，仍需独立复核。

* [分情况的证明稿](research/2026-12-29-alternative.md)给出 $K N^{4/13}\le B\le N^{1/3}$ 时 $M(d,s)\gg B^4/N$。因此**每个充分大的 $d$** 都有 $\gg10^{3d/13}$ 个指数至少前 $\lfloor9d/13\rfloor-O(1)$ 位相同。前缀比例由 $55/82$ 提到 $9/13$，数量下界较小。旧稿沿特殊位数的 $3/4$ 仍更长。
* 同一稿第 6 节给出相反方向的局部结论。每个充分大的 $d$ 内，也有长 $\gg N^{2/3}$ 的连续整数区间，连前 $\lfloor2d/3\rfloor+C$ 位相同的点都没有。第 3 节将 P1 右根的最小向外距离改进到 $qD_q\ll X^{4/13}$，在 $X\asymp q^2$ 时为 $O(X^{1/4})$。
* [跨直线差分](research/2026-12-29-mixed.md)保留渐近计数。$B/N^{129/394}\to\infty,\ B=O(N^{1/3})$ 时，按原规则去掉至多一条直线后，剩余个数为 $(1+o(1))B$。由此 $M(d,s)\ge(1-o(1))B$。
* [右根取整误差](research/2026-12-29-sawtooth.md)把 P2 中可去掉的低频扩展到 $X^{285/416}/(\ln X)^4$，并将单位窗口的计数精确写成连续主项和两列取整误差之差。未得到所需的单侧下界。

**有限检验。** [九个嵌套窗口](data/windows.jsonl)共覆盖 66,122,695 层，找回 4 个旧解。另用[有理斜率构造](crossing.py)在第 56 个分母上找到一个 101 位指数与 $2^k$ 前 74 位相同，并认证附近[两个各含超过 $3\cdot10^{73}$ 个连续指数的区间](data/crossing.jsonl)连前 54 位都没有匹配。没有扩大全区间穷举上限，也没有发现新的全匹配解。

## 2026-12-29　每个大位数上的长前缀

固定乘数 1。设 $N=10^{d-1},\ B=10^s$，记 $M(d,s)$ 为 $d$ 位整数 $k$ 中与 $2^k$ 至少前 $d-s$ 位一致的个数。以下三份证明稿仍需独立复核。

* [每个位数的计数](research/2026-12-29-prefixes.md)给出 $B/N^{27/82}\to\infty,\ B=O(N^{1/3})$ 时，去掉至多一条明确的直线后，剩余个数为 $(1+o(1))B$。因此对每个充分大的 $d$，有 $\gg 10^{27d/82}$ 个指数至少前 $\lfloor55d/82\rfloor-O(1)$ 位一致。证明同时处理 $k\bmod B$ 和对数误差。
* [多条有理斜率的初等构造](research/2026-12-29-many-slopes.md)给出另一条下界。当 $d$ 是某个充分大的渐近分数分母平方的位数，且 $C N^{1/4}\le B\le N^{1/3}$ 时，$M(d,s)\gg B^4/N$。这个构造可以保留更长的前缀，适用的位数受限。
* [对偶和的五阶导数估计](research/2026-12-29-parallel.md)把 P1 的右根单侧距离改进为 $qD_q\ll\min(q,X^{27/82})$。在 P2 中，所有 $\ell\le Y=o(X^{55/82})$ 的驻相主项之和为 $o(1)$。高频的符号仍待控制。

**有限计算。** [五个完整位数](data/prefixes.jsonl)中，16 位指数有 99647 个前 11 位相同，8 个前 15 位相同，0 个全匹配。[101 位的构造](data/many_slopes.jsonl)只查了 540 个端点，其中 498 个至少前 74 位相同，最长 77 位。两次实验都没有增加已知的全匹配解。

这里的 $B$ 都随 $d$ 增大。原题是 $B=1$，不能用这些渐近公式直接代入。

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
2. 用 Python 3.10+ 重现基线，无需安装第三方库。第一条命令运行测试，第二、三条核对快照，最后一条演示指定区间扫描。

```bash
python -m unittest discover -s tests -v
python study.py roots --check
python study.py bands --check
python study.py scan --range 59 196 45298 90594
python layers.py --count 3 --direct --check
python phase.py --check
python dual.py --count 1 --check
python pairs.py --check
python prefixes.py --check
python many_slopes.py --check
python crossing.py --check
python windows.py --count 4 --direct --check
python blocks.py --limit 1000000000000
```

3. 早期实验见 [cert.py](cert.py)、[study.py](study.py) 和[数据说明](docs/03-computation.md)。九个右根窗口见 [layers.py](layers.py) 和 [phase.py](phase.py)。重算全部右根窗口用 `python layers.py --check`。重算到 $3\cdot10^{18}$ 的全区间用 `python blocks.py --check`。两者各需几分钟。请用[研究记录模板](research/TEMPLATE.md)保留新尝试的结果和障碍。

## 相关资料

* [Fang, Self-Referential Leading Digits of Exponential Sequences](https://arxiv.org/abs/2607.23662) 讨论等价判据、结构及有限搜索。
* [MathOverflow 上的原题讨论](https://mathoverflow.net/questions/253896/n-such-that-decimal-digits-of-2n-begins-with-n) 和 [van de Lune 的早期工作](https://ir.cwi.nl/pub/7417/) 提供问题背景。
* [Boshernitzan 和 Chaika 关于 Borel–Cantelli 数列的论文](https://arxiv.org/abs/0910.5412) 提供几乎处处收缩目标问题的背景。这里的特殊相位估计在仓库中单独推导。

## English summary

Does the decimal expansion of $2^k$ start with $k$ infinitely often? The fixed case remains open here. These working notes derive a one-sided lattice-distance criterion, a partial matching-prefix result and a proposed almost-everywhere counting theorem for $10^\theta2^k$. The last theorem does not specialize to phase zero. See [the research queue](docs/04-next.md) for two explicit sufficient conditions and [the reproduction guide](docs/03-computation.md) for integer-only checks.

The [fixed-phase distance notes](research/2026-12-29-p1.md) and [stationary phase reduction](research/2026-12-29-p2.md) address phase zero directly. The [new experiment](research/2026-12-29-checks.md) covers every right-root layer of the first nine selected scales.

The [dual-sum follow-up](research/2026-12-29-dual.md) rules out same-frequency pairing, studies common divisors across frequencies and derives upper bounds using a [thin-strip lattice count](research/2026-12-29-dual-geometry.md). The one-sided estimate needed for infinitude remains unproved.

The [gap argument](research/2026-12-29-gaps.md) certifies $v-u>\sqrt u$ for two hits $u<v$ with $u\le10^{2000}$. The [adaptive blocks](research/2026-12-29-blocks.md) give a compressed search and count in $O(N^{1/3}\operatorname{polylog}N)$ bit operations. The [complete enumeration](research/2026-12-29-block-checks.md) goes up to $3\cdot10^{18}$ and recovers 17 known hits.

The [parallel-line estimate](research/2026-12-29-parallel.md) gives $qD_q\ll X^{27/82}$. The [digit-count draft](research/2026-12-29-prefixes.md) gives a lower bound on every sufficiently large decimal decade. A separate [elementary construction](research/2026-12-29-many-slopes.md) gives many longer matches on selected decades. All three results concern relaxed targets.
