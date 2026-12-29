# 2026-12-29　只用两个嵌套模数的单侧充分条件

## 要验证的命题

基线 `81991c5`。能否用两个完整有理扭转给相位 0 的计数作下界，从而不必先证明整个有理求积式为正？这里给出一个待复核的判据。它使用不同于[频带缩减稿](2026-12-29-moduli-band.md)的窗口和参数，直接估计标量和。判据的前件仍然没有证明。

## 前提与证据

沿用[跨模数稿](2026-12-29-moduli.md)的几何、$W,V,w,V_*,F_i$ 及扭转记号。目标保持为原来的 $C_N^{[2]}$。令
$$
 U=R^{3/5},\qquad R^{6/5}\le L\le 2R^{6/5},\quad 2\mid L,
 \qquad b=\frac{Q}{L\sqrt U}\in[1/2,1].
$$
每个 $Q$ 可任选这样的偶数，例如 $2\lceil R^{6/5}/2\rceil$。$s=1,2$ 分别对应模数 $L/s$。两个方向权重都为 $W$，位置窗口为 $V^2,V_*$。竖直窗口改为
$$
 w_1(z)=a_0(z),\qquad w_{2,s}(z)=g\left(z/(s^2U)\right).
$$
下文构造固定实光滑紧支撑函数 $a_0,g$，其中 $a_0\ge0,\ \int a_0>0,\ g(0)=1$。这里不要求 $g$ 有平台，也不用消失矩。记这一配对下 $\mathcal A_s=\mathcal A^{[s^2U]}(s/L)$，定义
$$
             \mathcal T_N(L)=\frac{4\operatorname{Re}\mathcal A_2
                                      -\operatorname{Re}\mathcal A_1}{3}.
$$

## 结果一　单侧界与一个明确的误差指数

可以使一个固定 $C_0>0$ 对所有 $\theta$ 及上述偶数 $L$ 满足
$$
              \boxed{\mathcal T_N(L)\le C_0 C_N^{[2]}(\theta)
                                      +O(R^{-1/5}).} \tag{1}
$$
该式不使用固定相位计数稿式 (A)。直接从它出发，若 $\theta=0$ 时 $\mathcal T_N(L)>\varepsilon$ 对某个固定 $\varepsilon>0$ 在无穷多个 $Q$ 上成立，那么 $C_N^{[2]}(0)\ge\varepsilon/(2C_0)$ 在其中充分大的尺度成立。每次都有 $n>N$ 且 $0<N(f(n)-m)<0.4<Nc\ln(1+1/n)$。这是无界真解的充分条件。若再用[临界窗稿式 (4)](2026-12-29-tangent-critical.md)，即可推出 $2\operatorname{Re} B_N(0)>-M+\sqrt{\varepsilon/C_0}/2$。

### 第一步　做出窗口外非正的卷积

在 $\{w>0\}$ 内取一小段，选非零非负光滑 $a_0$ 支撑在其内部，再取固定 $\delta>0$ 使 $\operatorname{supp}a_0+[-\delta,\delta]\subset\{w>0\}$。取非零实偶 Schwartz 函数 $h_0$，使 $\widehat h_0$ 光滑紧支撑。对足够大的固定 $A$，函数
$$
 K_0(z)=(\delta^2-z^2)h_0(Az)^2
$$
的积分严格为正，这是因为两项积分分别正比于 $A^{-1},A^{-3}$。令 $K=K_0/\int K_0$。则 $K$ 实偶，$\widehat K$ 光滑紧支撑，$\int K=1$，且 $|z|\ge\delta$ 时 $K(z)\le0$。

规定 $g(t)=\widehat K(\sqrt{2t/c})$ 于 $t\ge0$，在负半轴光滑紧支撑地延拓。可行性来自 $\widehat K$ 的偶性，任意阶 Taylor 展开只有偶次幂，故在 0 的右导数齐全。具体地，在负半轴将第 $j$ 项 Taylor 单项式乘 $\psi(M_j t)$，$\psi$ 为 0 附近等于 1 的紧支撑光滑函数。取 $M_j\ge1$ 足够大，使 $j\ge1$ 的这一项在所有 $i<j$ 阶的导数上界均不超过 $2^{-j}$，逐项相加即得延拓。

记 $K_\lambda(z)=K(z/\lambda)/\lambda$。对候选 $u_n=n/N>1$，$0<\lambda=b/u_n\le1$。因而
$$
 \int \widehat a_0(\xi)g(cb^2\xi^2/(2u_n^2))e(\xi z)\,d\xi
             =(a_0*K_{b/u_n})(z)\ \le C_0 w(z)^2 . \tag{2}
$$
在扩大支撑外，卷积非正。在扩大支撑上，$w^2$ 有正的最小值，卷积绝对值至多 $\|a_0\|_\infty\|K\|_1$。这给出一个与 $Q,L$ 无关的 $C_0$。关键是允许卷积取负值。

### 第二步　为什么只需要两个模数

重做[新过渡尺度稿式 (3)](2026-12-29-moduli-edge.md)的标量推导。此处 $\gamma=3/5$，只使用该推导中直接反演的步骤，不套用那里 $\gamma<1/12$ 的平方和结论。现在 $s^2U/R\ll R^{-2/5}$ 且 $Rs/L\ll R^{-1/5}$。用 $|\xi|,|v|\le 2R^\tau,\ 0<\tau<1/100$ 截断，与[缩减稿](2026-12-29-moduli-band.md)一样，非候选经 $i$ 次分部积分节省 $(s^2U/R)^i$，相位梯度的扰动为 $O(R^{-1/5+2\tau})$。扩大单候选条件仍为
$$
    t_n=(n-X)/H\in I=[-0.095,-0.035],\quad
    |z_{n,m}|=|N(f(n)+\theta-m)|\le c_*R,\quad c_*=1/1000.
$$
第二窗口在 $t$ 方向平移 $bs\sqrt{U/R}\,\xi=o(1)$，第一窗口平移 $bv/(s\sqrt{RU})=o(1)$，故只要第一窗口非零，$V_*$ 始终为 1。精确对数相位中的两个分母与 1 之差分别至多 $O(|\xi|/L),O(|v|/(LU))$，所以换成二阶系数 $c/(2u_n^2)$ 在全部方向上的绝对损失为 $O(R/L)=O(R^{-1/5})$。这里保留 $u_n$。

于是 $\mathcal A_s$ 在这个总误差内为 $\sum^* W^2\sum_{n,m} I_{n,m}(1/(s\sqrt U))$，内和仅限上述候选，并有
$$
 I_{n,m}(y)=\iint \widehat a_0(\xi)\overline{\widehat g(v)}
 V^2(t_n-bvy/\sqrt R)
 e\big((\xi-vy^2)[z_{n,m}-cb^2\xi v/(2u_n^2)]\big)\,d\xi\,dv .
$$
$y$ 的前四阶导数一致有界，证明与新过渡尺度稿相同，每个 $z_{n,m}$ 因子可用 $\xi$ 分部积分移走。因为窗口实值，同时取 $(\xi,v)\mapsto(-\xi,-v)$ 得 $I_{n,m}(-y)=\overline{I_{n,m}(y)}$。故实部是偶函数。由 Taylor 公式，
$$
       \frac{4\operatorname{Re}I_{n,m}(y/2)-\operatorname{Re}I_{n,m}(y)}3
       =I_{n,m}(0)+O(y^4).
$$
取 $y=1/\sqrt U$，全部方向损失为 $O(R/U^2)=O(R^{-1/5})$。$I_{n,m}(0)$ 正好是 $V(t_n)^2$ 乘 (2) 的卷积。由此得到更精确的
$$
 \mathcal T_N(L)=\sum^*_{q,p}W^2\!\!
   \sum_{\text{候选 }(n,m)}V(t_n)^2(a_0*K_{b/u_n})(z_{n,m})
                  +O(R^{-1/5}). \tag{3}
$$
代入 (2) 即得 (1)。这也解释了 $3/5$ 的选择，它使 $R\sqrt U/Q$ 与 $R/U^2$ 同阶。

## 结果二　同一格网上的算术表达与正对角

在 $G=(\mathbb Z/L)^2$ 上记 $E=2G$，即两个坐标都为偶数的格子。$F_{2,s}$ 使用对应的竖直宽度。用有理正交公式将小模数的格子乘 2，得精确等式
$$
 \begin{aligned}
 3 L^2\mathcal T_N(L)=
 \sum^*_{q,p}\sum_{v,w\in G} F_1(v/L)
 \big[ &16\,{\bf1}_{v,w\in E}\,F_{2,2}(w/L)
         \cos(2\pi(v\wedge w)/(2L))\\
       &-F_{2,1}(w/L)\cos(2\pi(v\wedge w)/L)\big]. \tag{4}
 \end{aligned}
$$
第一个余弦在偶格上与代表元无关。因格网归一化，两模数的系数从 $4:1$ 变为 $16:1$。在偶格上第二个角恰为第一个的两倍。[整数测试](../tests/test_moduli.py)在 $L=6,8,10$ 上分别列出两种写法的每个指数余数的有符号系数，核验 (4) 及外推系数。这项测试只检查有限代数恒等式。

取 (4) 中 $v=w$ 的部分，除以 $3L^2$ 记为 $\mathcal D_N(L)$。由[跨模数稿](2026-12-29-moduli.md)的整数基尾界，两张格网上的对角平均都与周期积分相差任意次幂小，因为 $L/2\gg R^{1+1/5}$。同一点的乘积可用单候选展开，得到
$$
 \mathcal D_N(L)=\frac{\sum^* W^2}{R}\int V^2
   \int a_0(z)\frac{4g(z/(4U))-g(z/U)}3\,dz+O_A(R^{-A})
 =D_0+o(1),
$$
$$
                 D_0=\frac{\int W^2\int V^2\int a_0}{\zeta(2)}>0 .
$$
最后一步仅需 $g(0)=1$ 及物理方向的初等格点计数。

## 下一步

记 $\mathcal E_N(L)$ 为 (4) 中 $v\ne w$ 部分除以 $3L^2$。新的充分条件为
$$
 \exists\varepsilon>0\quad\text{无穷多个 }Q\text{ 上存在上述偶数 }L
         \quad \mathcal E_N(L)>-D_0+\varepsilon\qquad(\theta=0).
$$
这是第一处未证明的步骤。偶格上的余弦关系 $\cos(2x)=2\cos^2 x-1$ 对两种窗口给出不同的系数，且偶格外只有减项。即使令两个窗口值都为 1，$16\cos x-\cos(2x)$ 在 $x=\pi$ 时也为负。不能逐对得到下界。下一步可在 (4) 固定 $v$，分析 $w$ 的四个奇偶类和两种宽度的联合分布。若丢掉 $v,w$ 共用的模数关系，(3) 就只剩对临界尺度点列的另一种平滑。
