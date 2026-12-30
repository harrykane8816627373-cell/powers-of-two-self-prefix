# 2026-12-30　不同方向的局部配对分布与固定距离截断的失败

## 要验证的命题

基线 `f7ee19f`。用[完整穿越稿](2026-12-30-crossings.md)的固定相位 0、$D=N^2/8$ 和原补集 $(U,b)=(1,1)$。不指定任何整数真解。估计不同既约方向在 $D(t_i-t_j)=O(1)$ 内的交叉项，并检查只使用其中一个固定距离区间能否证明原差值的下界。

## 前提与证据

按完整穿越稿列出 $q\le16N^3$ 的穿越，去掉 $a_0$，记 $a_i=b_{i0}\ge0$，$a(i)$ 为方向。这里只用首项计算分布，最后再估计其余项。设
$$
 \begin{split}
 \Lambda_N &=
 \frac{\sum_{q\le16N^3}\varphi(q)}{ND}
 \int\frac{N\ell(x)V(x)}{\sqrt{-G_0''(x)}}\sqrt{\ell(x)}(-G_0''(x))\,dx ,\\
 B_N &=D\Lambda_N^2\int_0^1 X_N^2 .
 \end{split}
$$
$\varphi$ 为 Euler 函数。由 Möbius 展开求和，
$\sum_{q\le T}\varphi(q)=T^2/(2\zeta(2))+O(T\log(2T))$，故
$$
 \Lambda_N\sim N^{5/2}\frac{1024c^{3/2}}{\zeta(2)}
                  \int V(x)x^{-3/2}dx,\qquad B_N\asymp N^7 .
$$
系数依赖列入穿越表的方向范围。即使一整条射线在原频带上非驻相，它的各个穿越也能在局部配对中产生大项。

## 结果一　固定距离区间的渐近式

对任意固定 $F\in C_c^\infty(\mathbb R)$ 和 $\varepsilon>0$，有
$$
 \boxed{\displaystyle
 \sum_{a(i)\ne a(j)}a_i a_j F(D(t_i-t_j))
 = B_N\int_{\mathbb R}F(y)\,dy+O_{F,\varepsilon}(N^{13/2+\varepsilon}).}       \tag{1}
$$
若乘固定有界区间的指示函数，结论仍为 $B_N\int F+o(N^7)$，这里积分也限制到该区间。对原窗不是用相位或底数平均。

### 1.1 从给定中心看其他方向

先证明对 $t\in[0,1]$ 一致有
$$
 \sum_i a_i F(D(t_i-t))=
       X_N(t)\Lambda_N\int F+O_{F,\varepsilon}(N^{2+\varepsilon}).    \tag{2}
$$
每方向局部只有 $O_F(1)$ 个穿越，因为速度 $\asymp q/N\ll D$。由分数间距，
$$
 \sum_{q\le T,p}^{\rm prim}\frac{\sqrt N}q\ll\sqrt N+T/\sqrt N,\qquad T\le16N^3.
$$
故 $q\le N^2$ 的贡献 $\ll N^{3/2}$，删除 $a_0$ 没有影响。以下 $q>N^2$。写
$$
 A_t=\frac{N\ell(x_t)V(x_t)}{\sqrt{-G_t''(x_t)}},\qquad
 \lambda=\frac{q\ell(x_t)}D\asymp q/N^3 .
$$
把每方向的和换成
$$
 \frac{X_N(t) A_t}{q\sqrt{\ell(x_t)}}\sum_{m\in\mathbb Z}
          F((\sigma_t-m)/\lambda).                                 \tag{3}
$$
事实上 $\sigma''_t\ll q/N^2$，所以当 $|t_i-t|\ll_F D^{-1}$ 时，
$D(t_i-t)=(\sigma_t-m)/\lambda+O_F(1/(ND))$。反过来，只要 (3) 的测试非零，扩区中也有唯一对应穿越落在这样的邻域。端点用 $X_N$ 延零，变动权重的总代价 $\ll_F N^{5/2}/(D\tau)$。

### 1.2 逐分母的非零频

以 $\widehat F(\xi)=\int F(y)e(-\xi y)dy$ 作 Poisson 求和。(3) 变为
$$
 \frac{X_N(t) A_t\sqrt{\ell(x_t)}}D
       \sum_{h\in\mathbb Z}\widehat F(h\lambda)e(h\sigma_t).
$$
对 $p$ 消去互素限制，写 $p=b l,\ b\mid q$，系数 $\mu(b)$。当 $p$ 作实变量时，$\partial_p\sigma_t=-Nx_t$，$\partial_p^2\sigma_t=N^2/(qG_t''(x_t))$。所以对 $h\ne0$，由[经典二阶导数估计，Heath-Brown 引言式 (1)](https://arxiv.org/pdf/1601.04493#page=1)，任意子段的指数和绝对值至多
$$
 \ll 1+\sqrt{|h|q}+\frac{\sqrt q}{bN\sqrt{|h|}} .
$$
这里段长 $\ll q/(bN)$，短于 1 时直接计数。若二阶导数为负，先取共轭。振幅的上确界与总变差均
$\ll_{F,L}N^{-5/2}(1+|h|q/N^3)^{-L}$，因为在 $z=N(\alpha-p/q)$ 的固定紧区间内，$\lambda$ 的导数 $\ll q/N^3$。分部求和后，利用
$$
 \sum_{h\ge1}\sqrt{h q}\,(1+h q/N^3)^{-4}\ll N^{9/2}/q ,
$$
得全部非零频 $\ll_\varepsilon N^{2+\varepsilon}$。可以直接用 $\sum_{q\le T}\sum_{b\mid q}1/q\ll\log^2(2T)$，不需要逐项的除数上界。

零频在每个 $b\mid q$ 上用积分代替 $l$ 的和，误差至多 $O_F(N^{-5/2})$，对 $q,b$ 求和为 $O_F(N^{1/2}\log N)$。用 $|dp|=q|dz|/N$ 及 $\sum_{b\mid q}\mu(b)/b=\varphi(q)/q$ 得到 (2) 的主项，其中 $G_t''$ 换为 $G_0''$ 仅损失 $O_F(N^{3/2})$，补上 $q\le N^2$ 的积分也在此界内。这就证明了 (2)。

### 1.3 第二次求和

用一个固定积分为 1 的测试把 (2) 乘 $DX_N(t)$ 积分，得
$$
 \sum_i a_i X_N(t_i)=D\Lambda_N\int X_N^2+O_\varepsilon(N^{4+\varepsilon}).
$$
左侧恢复原值的误差 $\ll N^{9/2}/(D\tau)$，这里用了[完整穿越稿](2026-12-30-crossings.md)的总质量上界。再将 (2) 用在每个 $t_j$，乘 $a_j$ 求和。扣掉相同方向的配对只损失
$$
 \ll_F\sum_a (N/q^2)(1+q/N)\ll N^2 ,
$$
因为对每个 $i$ 同方向的局部伙伴只有 $O_F(1)$ 个。这给出 (1)。有限区间版用光滑上下包络，先固定宽度，再令 $N\to\infty$，最后令宽度趋零。带符号测试在两个端点的误差用非负包络控制。

## 结果二　近邻负项、正项和消失的积分

令
$$
 K(y)=\operatorname{Re}K_0(y)
 =\int\omega(u)(\cos(4\pi uy)-\cos(2\pi uy))\,du .
$$
以下是 (1) 的三个后果。

1. **固定核心严格为负。** 若 $0<|y|\le1/6$，则 $0<u|y|<1/3$，余弦之差为 $-2\sin(3\pi u|y|)\sin(\pi u|y|)<0$。该区间内不同方向的总贡献为
   $B_N\int_{-1/6}^{1/6} K(y)dy+o(N^7)$，即负的 $N^7$ 量级。
2. **同样近的正项。** $K(1/3)>0$，因为 $1/3<u/3<2/3$。连续性给出一个固定正区间，其贡献也是 $N^7$ 量级。两个结论都适用于 (1) 的完整穿越系数配对。事实上所有 $k+l\ge1$ 项在固定距离区间上的绝对和 $\ll N^7/(\tau D)$，由每个中心局部总权 $\ll N^{5/2}$、全表总权 $\ll N^{9/2}$ 得出，此处以 $\sqrt N/q$ 代替 $a_i$ 也成立。
3. **有符号的主密度没有留下余量。** $\int_{\mathbb R} y^j K(y)\,dy=0$ 对所有整数 $j\ge0$ 成立，因其 Fourier 变换在原点邻域恒零。甚至 $K_s$ 也有该性质。故不能将局部密度的常数项或其多项式修正作为原差值的下界。对完整的不同方向和，[穿越稿式 (3)](2026-12-30-crossings.md)已有 $O(N^3)$ 上界。这说明核心以外的交叉项实际上抵消了核心的整个首项。

这也给出一种不借助真解的反例。只取 $8N^3\le q\le12N^3$，在 $V$ 的支撑上 $h\ell(x_t)>4D$ 且有固定比例的间隙，所有倍数非驻相，整个向量及差值快速衰减。(1) 的证明仍适用，只需把 $\Lambda_N$ 的分母求和限制到这一段，$B_N$ 仍为 $N^7$ 量级。因此这一段内固定核心的严格负下界与整个差值快速衰减可以在**同一层、同一相位**同时成立。

## 下一步

首个未支持的推断是把某个符号区间的 $N^7$ 下界直接留给全和。完整核在每个固定区间上的积分可以不为零，但所有距离共同贡献时必须保留同阶相消。还要估计超过主密度精度的带符号余项。[横向局部化](2026-12-30-crossing-grid.md)给出一个不需要高精度相减 $N^2$ 主项的版本。[有限复算](2026-12-30-crossing-checks.md)只验证具体配对与核的符号。
