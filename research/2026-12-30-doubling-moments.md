# 2026-12-30　合并后的逐矩误差与完整小分母组的展开

## 要验证的命题

基线 `cdc58c5`。保留[抵消稿式 (1)](2026-12-30-cancellation.md)的 $Z_N$，为比较相邻两段矩，需要对合并向量和完整的小分母向量分别得到逐矩近似。这里给出证明稿。下文不假设真解存在，也没有对乘数作平均。

## 前提与证据

相位固定为 0。取 $\alpha=\log_{10}2,\ c=1/\ln10,\ f(x)=x\alpha-c\ln x,\ \ell_n=c\ln(1+1/n)$，$e(x)=\exp(2\pi i x)$。用[矩阵稿](2026-12-30-matrix.md)式 (2) 的 $V,A_t,\sigma_t,v,v_t,\lambda_h$。特别地 $V\ge0$ 固定光滑，紧支撑于 $(1/2,2)$，在 $[2^{-1/2},2^{1/2}]$ 上严格正。记
$$
 N=2^j,\quad H_*=\lceil\exp((\ln N)^3)\rceil,\quad
 N^2\le d\le H_*^{1/3},\quad Q=N^{4/3}/(\ln N)^2,\quad
 R_0=\lceil\sqrt d(\ln N)^4\rceil,\quad H_0=N\sqrt d(\ln N)^3 .
$$
采用抵消稿允许的 $\epsilon=99/100$，$\tau=d^{-1/200}$，
$$
 X_N(t)=\psi(t/\tau)\psi((1-t)/\tau),\qquad
 W_N(h)=\psi(h/H_0)(1-\psi(h/(8Nd))),
$$
其中 $\psi$ 光滑，$0\le\psi\le1$，在 $s\le1$ 为零，在 $s\ge2$ 为 1。只考虑 $R_0<r<d/2$。记
$$
 L_r=L_{>,r}+L_{\le,r},\qquad Z_N=d^{-1}\sum_r |L_r|^2.
$$
这里 $L_{\star,r}$ 是
$$
 \int_0^1 X_N(t)e(rt)\left[
 2\Re\sum_{h,k}\lambda_h W_N(h)\frac{A_t(v)}{\sqrt h}
 e(1/8+g\sigma_t)\right]dt .
$$
先取方括号内的实部，再乘 $e(rt)$。其中 $(h,k)=g(q,p)$，$g>0$，$(q,p)=1$，$h\alpha-k>0$，$1/3\le v=ch/(N(h\alpha-k))\le3$。两组分别取 $q>Q$ 与 $q\le Q$。以下所有常数允许依赖固定的窗口。

## 结果一　完整和的逐矩界

记 $t_n=\{f(n)\}/\ell_n,\ I_n={\bf1}_{[0,1)}(t_n)$，
$$
 b_n=V(n/N)I_n X_N(t_n),\qquad B_r=\sum_n b_n e(rt_n).
$$
则对全部保留的正整数矩一致有
$$
 \boxed{\qquad L_r=B_r+O(\log(2d)/r).\qquad}                       \tag{1}
$$
特别地普通平方和意义下，误差范数为 $O(\log(2d)/\sqrt{R_0})$，这里**没有**再除 $\sqrt d$。对 $d=N^2$ 也适用。式 (1) 是比较工具，构造 $L_r$ 不需要预先知道 $b_n$。

### 反向驻相

按照抵消稿式 (3)，先对每个 $h$ 合并全部 $k$ 并作 Poisson 求和。写
$$
 G_t(x)=c((1-t)\ln x+t\ln(x+1/N)),\qquad
 P_{n,t}(x)=n\alpha-c\ln N-G_t(x)+(x-n/N)G_t'(x).
$$
正频项除去 $\lambda_h W_N(h)$ 后为
$$
 e(1/8)\frac{\sqrt h}N\sum_n\int
 Nc\ln(1+1/(Nx)) V(x)\sqrt{-G_t''(x)}\,e(hP_{n,t}(x))\,dx .
$$
对 $n\in[N/3,3N]$，$P'_{n,t}=(x-n/N)G_t''(x)$，在 $x_0=n/N$ 有唯一极大值 $f(n)-t\ell_n$，二阶导数为 $G_t''(x_0)<0$。该点可在振幅支撑外。取
$$
 y=\operatorname{sgn}(x-x_0)\sqrt{2(P_{n,t}(x_0)-P_{n,t}(x))}.
$$
根号内除以 $(x-x_0)^2$ 后为 $-G_t''$ 的正加权平均，故在包含支撑和 $x_0$ 的固定正紧区间一致远离零。由 $y\,dy/dx=-P'_{n,t}$ 也知导数一致正。换元后振幅与其 $t$ 导数有一致的固定阶光滑界。将 $e(hP_{n,t}(x_0))$ 提出后，用二次 Fourier 积分的首项与 $|e(\xi^2/(2h))-1|\ll\xi^2/h$，对振幅和其 $t$ 导数分别估计。$e(-1/8)$ 与原因子相消，Jacobian 抵消根号，故单项为
$$
 e(h(f(n)-t\ell_n))\left[\ell_n V(n/N)+E_{h,n}(t)\right],\qquad
 |E_{h,n}|+|\partial_tE_{h,n}|\ll (Nh)^{-1}.                        \tag{2}
$$
对区间外的 $n$，原积分相位导数绝对值 $\gg1+|n|/N$，按 $x$ 反复分部积分。$h>H_0$ 足以使全部 $n,h$ 的尾部任意次幂小。

用 $\|X_N'\|_1=O(1)$ 对 (2) 的余项沿 $t$ 分部积分一次，正、负频的总误差至多
$$
 \sum_{N/3\le n\le3N}\ \sum_{H_0<h<16Nd}
 \frac{C}{Nh}\left(\frac1{1+|r-h\ell_n|}+\frac1{1+r+h\ell_n}\right)
 \ll \frac{\log(2d)}r.
$$
在 $r/2\le h\ell_n\le2r$ 用 $h\asymp Nr$ 和步长 $\ell_n\asymp1/N$ 的调和和，其余区域用 $1/r$ 再求调和和。

### 主项补全

先在现有支撑上去掉 $\lambda_h$。用 $|\widehat X_N(s)|\ll(1+|s|)^{-1}$ 和相同步长估计，全部 $n$ 的代价为
$$
 O\big(N^2d\log(2d)/H_*\big)=O(\log(2d)/d).
$$
再补回 $1-W_N$ 及零频。$h\le2H_0$ 时 $|r\pm h\ell_n|\gg r$，$h\ge8Nd$ 时 $\gg h/N$，因而由 $|\widehat X_N(s)|\ll_k(1+\tau |s|)^{-k}$，总误差任意次幂小。对两侧整数频率完整相加，得到周期化测试
$$
 V(n/N)\sum_{m\in\mathbb Z}
 X_N\left(\frac{f(n)-m}{\ell_n}\right)e\left(r\frac{f(n)-m}{\ell_n}\right)
 =b_n e(rt_n).
$$
端点因 $X_N$ 消失不产生半权。至此得到 (1)。

## 结果二　小分母不分段的展开

下文为简化常数取 $d\ge N^{16}$。对 $q\le Q$ 的每个方向，把 $0<t_i<1,\ \sigma_{t_i}\in\mathbb Z$ 的所有穿越列入**同一个**表。允许重合，令
$$
 a_i=\frac{X_N(t_i) A_{t_i}(v)}{\sqrt{q|\sigma'_{t_i}|}},\quad
 S_r=\sum_i a_i e(rt_i),\qquad M=\sum_i a_i,\quad J=\sum_i a_i^2 .
$$
有
$$
 \boxed{\quad
 \sqrt r L_{\le,r}=e(1/8)S_r+
 O\big(N^{11/6}d^{1/50}/r\big)+O_A(d^{-A}),\quad
 M\ll N^{7/6},\quad J\gg Q/N .\quad}                              \tag{3}
$$
这些 $t_i$ 是连续相位的穿越，不是 $t_n$。特别是 $J$ 的下界不使用任何真解。

**截频核对。** 对 $W_N$ 去掉的两段，矩阵稿的 $|(g\sigma_t)'|\asymp h/N$ 和端点常数给出与上节相同的相位分离。高阶 $t$ 导数是 $O_k(h/N)$。反复分部积分吸收 $X_N$ 的 $\tau^{-1}$ 代价与每个 $h$ 至多 $O(1+h/N)$ 项，误差任意次幂小。对每个保留方向移去 Fejér 权和 $H_*$ 截断时，对 $g\sigma_t$ 分部积分一次，用 $\|X_N'\|_1\ll1$。如[连续段稿](2026-12-30-strips.md)第 1 节，每方向损失至多 $C Nd/(q\sqrt{H_*})$。本篇 $d$ 可达 $H_*^{1/3}$，因此不能说这一步任意次幂小。

为得到 (3) 中的误差，先在 $W_N$ 支撑内去掉 $\lambda_h$，再把 $W_N$ 补全。用 $1-\lambda_h=h/H_*$，按每个本原方向计倍数，只在 $h\asymp Nr$ 取绝对值，其他范围对 $t$ 分部积分。乘 $\sqrt r$ 后的共振段损失至多
$$
 \sqrt r\,\frac{(Nr)^{3/2}}{H_*}\sum_{q\le Q,p}\frac1q
 \ll \frac{N^{3/2}r^2}{H_*}(1+Q/N).                               \tag{4}
$$
在共振范围，$Nr\gg Q$，一个方向至多 $O(Nr/q)$ 个倍数。非共振范围取足够大的固定常数划分，反复分部积分的余项为 $O_A(d^{-A})$。由 $r^3\le H_*$ 和 $Q/N\le N^{1/3}$，(4) 至多为 $O(N^{11/6}/r)$。对不带 $\lambda_h$ 的无限倍数和，在 $t$ 积分后用分部积分保证绝对收敛，再取 Fejér 平均极限，和可积的周期核表示一致。

**穿越展开。** 去权后按[本原方向稿式 (2)](2026-12-30-primitive.md)合并所有倍数，再用连续段稿式 (3)。这里检查随 $N$ 变化的两端。将 $t$ 公式延到 $[-1/10,11/10]$，$v_t$ 仍在固定正紧区间，$-\sigma'_t\asymp u=q\alpha-p\asymp q/N$。对扩区的每个穿越在宽 $c_1/(1+u)$ 上截出平方根奇点，$c_1$ 足够小。把 $X_N$ 在 $[0,1]$ 外延零，故外部、端点穿越的首项均为零。支撑内未被截出的部分距离整数相位至少 $\gg u/(1+u)$，这由扩区和单调性保证。连续段稿所用局部振幅及其前四阶导数多付至多 $\tau^{-4}=d^{1/50}$，光滑余部两次分部积分也在此界内。因此每方向在乘 $\sqrt r$ 后的误差为
$$
 O\left(\frac{\sqrt N}{q}\frac{(1+u)^2}{r}d^{1/50}\right).
$$
在 $l\le q<2l$ 中至多 $O(1+l^2/N)$ 个方向，由既约分数间距即可。对 $l$ 的二倍段求和，$\sum_{q,p}\sqrt N(1+u)^2/q\ll \sqrt N+Q^3/N^{5/2}\ll N^{3/2}$，且 $\sum 1/q\ll 1+Q/N$。每方向有 $O(1+u)$ 个穿越、每个 $a_i\ll\sqrt N/q$，同样求和给出 $M\ll\sqrt N+Q^2/N^{3/2}\ll N^{7/6}$。

在 $Q/2<q\le Q,\ 0.96<v<1.04$ 上，由连续段稿第 3 节的初等互素计数有 $\gg Q^2/N$ 个方向。每个在 $[1/5,4/5]$ 有 $\gg Q/N$ 个穿越，$X_N=1$，各 $a_i\gg\sqrt N/Q$。故 $J\gg Q/N$。

## 下一步

[倍角与增长率稿](2026-12-30-doubling.md)用 (1) 与 (3) 的逐矩误差控制两组完整向量。无真解时的任意阶小量仍用抵消稿的非驻相证明，不能仅由 (1) 的一次余项得出。
