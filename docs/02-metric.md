# 固定底数 2，改变乘数时的计数

这是本仓库的独立推导，未经过外部评审。本文没有证明指定相位 $\theta=0$ 的结论，也不主张下述结果的文献优先权。

## 1. 陈述

记 $e(t)=\exp(2\pi i t)$，$\alpha=\log_{10}2$，$c=1/\ln10$，$f(t)=\alpha t-c\ln t$。相位 $\theta$ 取圆周上的勒贝格测度。定义

$$
I_k(\theta)={\bf1}_{[0,\ell_k)}(\{f(k)+\theta\}),\qquad
\ell_k=c\ln(1+1/k).
$$

这恰好表示 $10^\theta 2^k$ 的十进制开头是 $k$。$\theta\in[0,1)$ 时 $10^\theta2^k>k$，所以无须额外处理负的十进制位移。

**定理 A（证明稿）。** 对几乎所有 $\theta$，

$$
\sum_{k\le N} I_k(\theta)\sim\log_{10}N.
$$

**定理 B（证明稿）。** 依次枚举正的下方连分数渐近分数 $p_j/q_j$，对应的 $X_j$ 见[零点构造](01-distance.md)。对几乎所有 $\theta$，

$$
\sum_{j=1}^J\ \sum_{2X_j\le k<3X_j} I_k(\theta)
=J\log_{10}(3/2)+o(J).
$$

定理 B 特别对应右侧零点的单侧距离。若 $k\in[2X,3X)$ 命中，则 $h-s_\theta=q(k/X-1-\ln(k/X))/\ln10+O(q/X)$，故 $h-s_\theta\asymp q$。右根在 $k$ 左侧或恰等于 $k$。它与 $k$ 的距离有界，因为 $r_+/X$ 最终至少为 $3/2$，而 $F'_h(t)\ge1/2$ 在 $t\ge r_+$ 成立。因此 $k$ 正是右根外侧最近的同余类格点。这里 $F_h$ 包含乘数 $10^\theta$。

以下证明一个同时推出两条定理的均方估计。它对任意**预先固定**的几何间隔区间列成立。不能事后让区间列依赖于相位。

## 2. 主要估计

设 $M_1\ge1$，$M_{j+1}\ge2M_j$，$B_j$ 是 $[M_j,2M_j)$ 内任意一段连续整数。取固定实函数 $w\in C_c^\infty(\mathbb R)$，定义

$$
P_k(\theta)=\sum_{n\in\mathbb Z}w(k(f(k)+\theta-n)),\qquad
T_J(\theta)=\sum_{j\le J}\sum_{k\in B_j}P_k(\theta).
$$

记 $W=\int_\mathbb R w$。我们要证

$$
\int_0^1\left|T_J(\theta)-W\sum_{j\le J}\sum_{k\in B_j}1/k\right|^2d\theta\ll_w J. \tag{1}
$$

傅里叶变换约定为 $\widehat w(u)=\int w(t)e(-ut)\,dt$。直接换元得到 $P_k$ 的第 $h$ 个傅里叶系数为 $k^{-1}\widehat w(h/k)e(hf(k))$。由 Parseval，只需估计正频率，负频率为共轭。令

$$
A_M(h)=\sum_{k\in B_j}\frac{\widehat w(h/k)}k e(hf(k)),\qquad M=M_j,\quad h\ge1.
$$

目标为 $\sum_{h\ge1}|\sum_{j\le J}A_{M_j}(h)|^2\ll J$。须先对同一频率的不同区间求和，不能假设区间之间独立。

## 3. 两条算术界

以 $\|t\|$ 表示到最近整数的距离，$a_h=\|h\alpha\|$。由于 $2^v$ 与 $10^m$ 是不同的整数，取 $m$ 为离 $v\alpha$ 最近的整数，有

$$
a_v\ge\frac{1}{\ln(10)\max(2^v,10^m)}\gg 2^{-v} .
$$

只需这个初等指数下界。用到连分数的标准最佳逼近性质。若 $u,v$ 是相邻的渐近分数分母，则 $1\le d<v$ 时
$\|d\alpha\|\ge\|u\alpha\|>1/(u+v)$。由上式及 $\|u\alpha\|<1/v$ 得 $\ln v=O(u)$。

**引理 1。**

$$
\sum_{h\ge1}\frac{\ln(2/a_h)}{h^2}<\infty .
$$

在 $H\le h<2H$ 内取最大的不超过 $2H$ 的渐近分数分母 $u$，下一个分母为 $v>2H$。最佳逼近给出每一项 $\ln(2/a_h)=O(u)$。把整数分成长度不超过 $u$ 的连续块。每块的圆周点 $h\alpha$ 两两间距至少 $1/(2u)$，故至多一个点满足 $a_h<1/(4u)$。其余每项为 $O(\ln(2u))$。总和为 $O((1+H/u)u\ln(2u))=O(H\ln(2H))$。除以 $H^2$，在 $H=1,2,4,\ldots$ 求和即证。

**引理 2。** 对任意固定 $C>0$，一致地有

$$
\sum_{\substack{1\le h\le M\\ a_h\le C h/M}}\frac1h\ll_C 1 .
$$

设 $u$ 为不超过 $\sqrt M$ 的最大渐近分数分母，$v$ 为下一分母。则 $\ln M<2\ln v\ll u$。对 $H\le h<2H$ 分组。若 $H<c_0 u$，其中 $0<c_0<\min(1/2,1/(4C))$，则 $h<u$ 且 $a_h\ge 1/(2u)>2CH/M$，没有贡献。

当 $H\ge c_0u$，仍以长度 $u$ 分块。由块内间距，每块至多 $O_C(1+uH/M)$ 个点符合条件。贡献至多

$$
O_C\left(\frac{(1+H/u)(1+uH/M)}{H}\right)
=O_C(1/u+H/M).
$$

按二次幂求和得 $O_C(1+\ln(2M)/u)=O_C(1)$。小 $M$ 合入常数。

## 4. 频率估计

用两条标准指数和估计。若 $g'$ 单调且 $\|g'\|\ge\lambda$，则区间和 $\sum e(g(n))\ll1/\lambda$。若 $|g''|\asymp\lambda>0$，则长度不超过 $M$ 的区间上该和为 $O(M\sqrt\lambda+1/\sqrt\lambda)$。第一条是 Kusmin–Landau 估计。第二条可在 $\lambda<1/16$ 时，把导数距整数小于 $\sqrt\lambda$ 的部分按长度平凡估计，其余用第一条。因为 $g'$ 穿过 $O(1+M\lambda)$ 个单位区间，各坏段长度 $O(1/\sqrt\lambda)$，得到上述界。更大 $\lambda$ 用平凡界。参见 [Graham 与 Kolesnik 的第一章](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf)。

权函数 $\widehat w(h/t)/t$ 在 $[M,2M]$ 上的上确界与总变差之和为 $O_{w,A}(M^{-1}(1+h/M)^{-A})$，这是对权函数求导并使用快速衰减的结果。分部求和后可把此因子乘到任意子区间上一致成立的指数和界上。由于 $(hf)''(t)=ch/t^2$，总有

$$
|A_M(h)|\ll_{w,A}(1+h/M)^{-A}\left(\frac{\sqrt h}M+\frac1{\sqrt h}\right). \tag{2}
$$

把每一对 $(M,h)$ 分入以下互斥的四类。各类分别估计平方和，最后用 $|\sum_{i=1}^4 z_i|^2\le4\sum_i|z_i|^2$。以下隐含常数允许依赖 $w$。

**甲类，$M\le4h$。** 取 $A=3$，由 (2) 得 $|A_M(h)|\ll h^{-1/2}(M/h)^2$。对固定 $h$，几何间隔保证 $(\sum_{M\le4h}(M/h)^2)^2\ll\sum_{M\le4h}(M/h)^4$。交换非负和，得到总贡献

$$
\ll\sum_M\sum_{h\ge M/4}h^{-1}(M/h)^4\ll J .
$$

余下均有 $M>4h$，导数为 $h\alpha-ch/t$，其中 $ch/t\in[ch/(2M),ch/M]$。

**乙类，$a_h<ch/(4M)$。** 导数到整数的距离至少为 $ch/(4M)$，因为校正量小于 $1/4$，且 $a_h$ 更小。第一导数估计给出 $|A_M(h)|\ll1/h$。对固定 $h$，此类的区间数 $n_h$ 至多为 $O(\ln(2/a_h))$，因 $4h<M<ch/(4a_h)$。用 $n_h^2\ll n_h\ln(2/a_h)$ 及引理 1 得

$$
\sum_h n_h^2/h^2\ll\sum_M\sum_{h\ge1}\ln(2/a_h)/h^2\ll J .
$$

**丙类，$ch/(4M)\le a_h\le 2ch/M$。** 对每个 $h$，这样的 $M$ 落在端点比为 8 的区间里，至多四个。由 (2) 每项 $O(h^{-1/2})$。先对这至多四项使用柯西不等式，再用引理 2，总贡献

$$
\ll\sum_M\sum_{\substack{h\le M\\a_h\le2ch/M}}1/h\ll J .
$$

**丁类，$a_h>2ch/M$。** 导数距整数至少 $a_h/2$，所以 $|A_M(h)|\ll1/(Ma_h)$。从最小的此类 $M$ 开始按几何级数求和，总和为 $O(1/h)$，平方后对 $h$ 可求和。

这就证明了 (1)。

## 5. 由均方界推出几乎处处计数

先取非负 $w$。在 $J=n^2$ 上应用切比雪夫不等式。对每个 $\varepsilon>0$，偏差超过 $\varepsilon J$ 的测度为 $O_w(1/(\varepsilon^2 n^2))$，故对几乎所有相位，沿平方数偏差为 $o(J)$。取可数个 $\varepsilon\downarrow0$ 即可。由于 $T_J$ 单调、每块的期望有界且相邻平方数之差为 $o(J)$，该结论推广至所有 $J$。

再用光滑函数夹逼。$k\ell_k\to c$ 且始终小于 $c$。给定充分小的 $\eta>0$，取非负光滑紧支撑函数 $w_-\le {\bf1}_{(0,c-\eta)}$ 和 $w_+\ge{\bf1}_{[0,c]}$，积分分别为 $c+O(\eta)$。对所有充分大的 $k$，相应的周期化函数夹住 $I_k$，包括端点。沿可数个 $\eta\downarrow0$ 取满测交集，得到

$$
\sum_{j\le J}\sum_{k\in B_j}I_k(\theta)
=c\sum_{j\le J}\sum_{k\in B_j}1/k+o(J)
\quad\text{几乎处处}.
$$

取 $M_j=2^{j-1}$ 及整个二进区间，先得到二次幂端点的渐近式，再用计数单调性夹住任意 $N$，得到定理 A。取 $M_j=2X_j$ 和 $[2X_j,3X_j)$ 内的整数，得到定理 B。这里同侧连续两个分母之比大于 2，且误差 $|q_j\alpha-p_j|$ 严格下降，故 $X_{j+1}>2X_j$。

## 6. 仍缺少的结论

(1) 控制相位的积分。把 $\theta$ 固定为 0 时，所有傅里叶因子 $e(h\theta)$ 都变为 1，Parseval 不能给出该点的逐点上界。即使例外集合只有一个元素，它也可能包含 0。见[后续研究任务](04-next.md)。
