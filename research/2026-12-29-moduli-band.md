# 2026-12-29　把剩余行列式的上端降到渐近分数分母以下

## 要验证的命题

基线 `81991c5`。用[跨模数稿](2026-12-29-moduli.md)的两个不同宽度的窗口，检验在不改变完整计数的前提下，是否能把[旧频带](2026-12-29-band.md)的上端 $Q R^\epsilon$ 改为 $Q/R^\kappa$。下文给出一份待复核的肯定推导，对应**新权重**。原来两个窄窗口的过渡区仍可变号。

## 前提与证据

采用跨模数稿的符号。下端最后一步以[固定相位计数稿式 (A)](2026-12-29-tangent-law.md)为输入，记其指数为 $\delta_0$。这是尚待独立核验的依赖。固定
$$
 \eta,\gamma>0,\quad 4(\eta+\gamma)<\delta_0,\quad
 \eta+\gamma<1/12,\qquad 0<\kappa<\nu<\gamma/2.
$$
取 $U=R^\gamma,\ B_-=R^{1+\eta},\ B_+=Q R^{-\kappa}$。$V_1=V^2,\ V_2=V_*,\ w_1=w^2,\ w_2(z)=g(z/U)$。令 $g=1$ 于 0 的邻域，且 $\int z^j g(z)dz=0$ 对 $0\le j<32$ 成立。可在任一初始平台外用一个积分为 1 的光滑小包及其前 31 阶导数作三角消元，见旧频带稿式 (2)。$g$ 可变号。特别注意 $\widehat w_1(0)>0$，不能沿用两边在频率零点均消失的证明。

取旧稿的实偶函数 $\chi$，在 $[-1,1]$ 等于 1，在 $[-2,2]$ 外等于 0，$\Phi=\widehat\chi$ 在 0 至少有 16 阶零点，$\int\Phi=1$。记
$$
 S^U_N(B)=\int\Phi(h)\mathcal A(h/B)\,dh
 =\sum_{q,p}^*\sum_{j,k}c_{1,j}\overline{c_{2,k}}\,\chi((j\wedge k)/B).
$$
同时取 $(-j,-k)$ 得共轭，故这是实数。

## 结果一　上端的完整计数与剩余频带

对固定 $\theta$ 一致有
$$
 S^U_N(B_+)=C_N^{[2]}(\theta)+O_A(R^{-A}),\qquad
 S^U_N(B_-)=D_2+o(1). \tag{1}
$$
第一式在 $|h|\le R^{\nu-\kappa}$ 上直接用跨模数稿式 (4)。其余部分用 $\Phi$ 的快速衰减及 $\mathcal A$ 的一致多项式界即可。第二式证明见下两节。

令 $v_j=d/H,\ D_j=dp-rq$ 对 $j=(d,r)$，取 $0<\epsilon<\min(\eta,\gamma)/4$。令
$$
 \mathcal F_i=\{j:R^{\eta/2}<|v_j|\le R^{1+\epsilon}/U_i,\quad
                  0.015<D_j/v_j<0.046\},
 \qquad U_1=1,\quad U_2=U.
$$
定义
$$
 \mathcal L_N^U(\theta)=\sum_{q,p}^*
 \sum_{j\in\mathcal F_1,\ k\in\mathcal F_2}
 c_{1,j}\overline{c_{2,k}}
 [\chi((j\wedge k)/B_+)-\chi((j\wedge k)/B_-)] .
$$
则 (1) 给出
$$
 \boxed{\displaystyle C_N^{[2]}(\theta)=D_2+\mathcal L_N^U(\theta)+o(1),\qquad
 R^{1+\eta}<|j\wedge k|<2R^{3/2-\kappa}\ \text{才有贡献}.} \tag{2}
$$

**截断。** 系数来自[频率差稿式 (1)](2026-12-29-ray-lags.md)。将前因子中的 $1/R$ 分别换为 $U_i/R$，其余使用 $\widehat {w^2}(v_j/R)$ 或 $\widehat g(Uv_j/R)$ 及对应位置窗口。每方向的绝对和为 $O(R)$，这是由 Fourier 衰减、角度外分部积分以及 $|D_j|+|v_j|\le Y$ 中 $O((1+Y)^2)$ 个向量得到的。超出各自长度上端的绝对和任意次幂小。角度外 $|D_j|+|v_j|>R^{\eta/2}$ 的部分同样可去掉。此时若一侧 $|v_j|\le R^{\eta/2}$，则 $|D_j|+|v_j|\ll R^{\eta/2}$，另一侧至多 $O(R^{1+\epsilon})$。由
$x(j\wedge k)=D_jv_k-D_kv_j$
可知行列式绝对值小于 $B_-$，两个截断相减为零。交换两侧同理。这解释了为何第一侧不再有消失矩仍可只保留高频。下长度界弱于旧稿。

## 结果二　下端放缩与两个不同的退化区

记
$$
 a=R/B_-,\quad \Lambda=R^3/B_-^2,\quad
 Z=R^{2\eta+2\gamma},\quad D=\Lambda/U^2=R/Z,\quad P_*=D/U\longrightarrow\infty .
$$
使用[精确平移稿](2026-12-29-band-shift.md)式 (1) 至 (5)。第二个频率先保持 $\nu'=d'/N$，其 Fourier 权重改为 $U\overline{\widehat g(U\nu')}$。在 $h,\xi=d/N,v=U\nu'$ 上各取光滑截断，绝对值小于 $R^\tau$ 时为 1，大于 $2R^\tau$ 时为 0，$0<\tau<\eta/10$。丢弃部分由绝对和及快速衰减控制。

保留 $t=(n-X)/H\in I=[-0.095,-0.035],\ |z|=|N(f(n)+\theta-m)|\le c_*R,\ c_*=1/1000$ 的单一候选。为核对其余项，先按原变量 $\xi,\nu'$ 作分部积分。相位除以 $R$ 的梯度为两个带符号的 $H(f(n)+\theta-m)$ 坐标加 $O(aR^{2\tau})$，因为 $|\nu'|\le2R^\tau/U$。在大分量上每次分部积分最多多花 $O(U)$ 的振幅导数，初始 $U$ 由 $d\nu'=dv/U$ 抵消。于是旧稿的 $R^{-J}$ 改为 $(U/R)^J$，仍可消去 $O(RH^2)$ 个横坐标与全部纵坐标的求和损失。剩下的两点相同。

记 $u_n=u+t/R$，再令
$$
 r=D(\xi-v/U),\qquad X'=U\xi=v+r/P_* .
$$
这里 $X'$ 只是频率变量。平移稿式 (4) 给出单点积分
$$
 \frac1D\int_{\mathbb R} e(rz/D)G_R(r;t,u)\,dr, \tag{3}
$$
$$
 \begin{aligned}
 G_R=\iint^\# &\Phi(h)\widehat{w^2}(X'/U)\overline{\widehat g(v)}
 V^2(t-ahv/U)V_*(t-ahX'/U)\\
 &{}\cdot e\left(-r v X' h^2 L\right)\,dh\,dv,\\
 L={}&\frac c{u_n^2}\int_0^1
 \frac{s\,ds}{(1-shX'/(UB_-u_n))(1-shv/(UB_-u_n))}.
 \end{aligned} \tag{4}
$$
$\#$ 保留上述三个截断。这里 $\Lambda \xi\nu'(\xi-\nu')=rvX'$。固定 $r$，则 $X'\to v$ 而 $\xi\to0$。极限为 $V(t)^2G(r;u)$，其中
$$
 G(r;u)=\widehat{w^2}(0)\iint\Phi(h)\overline{\widehat g(v)}
               e(-r v^2h^2c/(2u^2))\,dh\,dv .
$$

### 为什么 $X'=0$ 附近也可作一致估计

对 $j=0,1,2$ 证明 $\partial_r^jG_R\ll(1+|r|)^{-3}$。先求导再分区。$r\partial_r X'=X'-v$，$\partial_r X'=1/P_*\le1$。在截断内 $L\asymp1$，各固定阶导数有界，且 $\partial_{X'}L,\partial_v L\ll |h|/(UB_-)$，此处指独立变量偏导。每次对指数作 $r$ 导数至多付出 $O((1+|v|+|h|)^C(1+|X'|))$，由 $|hX'|/(UB_-)=o(1)$ 可见。二阶导数时同样适用。因而去掉指数后的振幅至多为 $h,v$ 中的 Schwartz 包络乘 $(1+|X'|)^2$，保留 $\Phi,\widehat g$ 在零点的消失。所需有限阶 $h,v$ 导数满足相同的增长界，每个导数至多损失相应变量的一阶零点。$|r|\le1$ 时 $|X'|\le |v|+1$，直接积分。

对 $|r|>1$，除去 $v=0$ 的零测集，用 $X'/v$ 的光滑分割。

* 在 $|X'|\ge |v|/4$ 一侧，对 $h$ 分部积分四次。$\partial_h(h^2L)=h(c/u_n^2+o(1))$，括号及其倒数的所需导数有界。共提出 $|rvX'|^{-4}$，在 $h=0$ 最多损失 8 阶。因 $(1+|X'|)^2/|X'|^4\ll 1+|v|^{-4}$，$v=0$ 处至多损失 8 阶。零点阶数够用。
* 在 $|X'|\le |v|/3$ 一侧，固定 $r$ 时 $\partial_v X'=1$，故
$$
 |\partial_v(vX'L)|=|(v+X')L+vX'(\partial_v+\partial_{X'})L|\gg |v|.
$$
这里第二项为 $o(|v|)$。对 $v$ 分部积分四次，提出 $|rh^2|^{-4}$。当 $|v|\le1$ 时，相位导数倒数的第 $i$ 阶导数为 $O_i(|v|^{-1-i})$，分割的第 $i$ 阶导数为 $O_i(|v|^{-i})$。连同落在 $\widehat g$ 上的导数，每次至多损失两阶 $v$ 零点。$|v|>1$ 时只需多项式增长。$h=0$ 处仍最多损失 8 阶。

可先在两条半轴分别分部积分，端点由上述消失阶数处理。两侧均得 $O(|r|^{-4})$。若只在 $h$ 上分部积分，会在 $X'=0$ 处得到不可积的负幂。

## 结果三　反演与求和

紧 $r$ 区间内可由 (4) 的 Schwartz 包络得极限及前两阶导数的一致收敛。以上尾界给出相应的 $L^1(dr)$ 收敛。定义 $P_u(s)=\int e(rs)G(r;u)\,dr$，则 $P_u$ 连续，$P_u(s)\ll(1+s^2)^{-1}$。式 (3) 等于
$$
 D^{-1}\left[V(t)^2P_u(z/D)+\frac{o(1)}{1+(z/D)^2}\right],\qquad
 \int P_u(s)\,ds=G(0;u)=\int w^2 .
$$
末式用 $g(0)=1$ 与 $\int\Phi=1$。这与 $\int g=0$ 相容。$P_u$ 为实，沿 $v\mapsto-v$ 配对即可看出。

对 $1\le A\le c_*Z$，$|z|\le AD$ 的候选数为 $O(DA)$。具体地，取 $W$ 支撑与 $I$ 的光滑上包络，在计数稿式 (A) 中用 $\rho=200 A/Z$。因为 $4(\eta+\gamma)<\delta_0$，所以 $T^{-\delta_0}\le\rho\le1$，且 $|H(f(n)+\theta-m)/\rho|\le1/200$。二倍分解给出 $D^{-1}\sum(1+(z/D)^2)^{-1}=O(1)$，尾部 $|z|>AD$ 至多 $O(1/A)$。归一化误差可求和。

在固定紧区间上将 $W^2V^2P_u(z/D)$ 乘光滑截断，一致逼近为有限个 $x,y$、$t$、$z/D$ 的光滑乘积。对每个乘积用计数稿式 (A) 及 $\rho=C/Z$，其中 $C$ 为容纳支撑的固定常数，缩放测试时的 Jacobian 抵消 $C$。变号项用光滑包络拆开。先令 $R$ 趋于无穷，再消去逼近误差并放开紧区间，得到 (1) 第二式。此处和[旧下端稿](2026-12-29-band-limit.md)一样，不需要对 $\theta$ 平均。

## 下一步

若对某固定 $\varepsilon_1>0$ 有无穷多个 $Q$ 满足
$$
                   \mathcal L_N^U(0)>-D_2+\varepsilon_1 ,
$$
则 $C_N(0)\ge\sqrt{C_N^{[2]}(0)}\ge\sqrt{\varepsilon_1/2}$，由[临界窗稿式 (4)](2026-12-29-tangent-critical.md)得所需实部余量，如 $\sqrt{\varepsilon_1}/2$。$n>N$ 且 $0<z<0.4<Nc\ln(1+1/n)$ 给出无界的真解。尚未得到这个不等式。

扩大 $U$ 不能任意推进两端。上端要求 $R^3/B_+^2=o(U)$ 并留幂次余量，下端使用的宽度为 $D=R^3/(B_-^2 U^2)$。若把两端推至相接，则后者至多为 $o(1/U)$，已经不在宽窗计数的适用范围，$P_*\to\infty$ 也失效。这个冲突比只检查上端指数更具体。
