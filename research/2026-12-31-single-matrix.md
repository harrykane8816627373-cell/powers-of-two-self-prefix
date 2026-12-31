# 2026-12-31　联合矩阵的除数交换与大分母有理频率

## 要验证的命题

基线 `d62a4b9`。把[单端除数交换](2026-12-31-single-switch.md)和[双端余量估计](2026-12-31-single-remainder.md)结合，回到相位 0、$L=32N$ 的完整矩阵。能否在保留所有符号的同时，去掉小分母和一部分低频？以下是部分结果证明稿，未得到最后的严格下界。

## 前提与证据

采用[整数格号稿](2026-12-31-cell-joint.md)的窗、尺度及记号。$u=d/N\in(1/4,13/50)$，$a_d=U(u,\theta)\chi(s)$，$y=\xi_d-\operatorname{nint}(\xi_d)$，并列时取任一最近代表。令
$$
 m=\int U\int\chi,\qquad m_0=m/192,\quad
 \mathsf M=\sum_d a_d\mathcal A_N(Ny),\qquad
 \mathsf J=\mathsf M_1+\mathsf M_2+\mathsf B .
$$
按[坐标轴稿式 (1)](2026-12-31-affine-axes.md)，$\mathsf J=m_0 I_2+\mathsf M+o(1)$。以下对 $\mathsf M$ 的推导不需该式。$e(t)=\exp(2\pi i t)$，Fourier 变换取负号。用实光滑窗
$$
 \phi\in C_c^\infty((-1/4,1/4)),\quad
 \phi=1\ \text{在零附近},\qquad \int\phi=0,
 \qquad 0\le W\in C_c^\infty((1,2)),\quad\int W>0 .
$$
$\phi$ 可由一个平顶窗减去其远离零的平移得到。取
$$
 Q=N^{19/20},\qquad D_Q=\sum_{q\ge1} W(q/Q),\qquad
 \mathcal K(v)=(1-(32\pi v)^2)
      \left(\frac{\sin(32\pi v)}{32\pi v}\right)^4
      \begin{pmatrix}1&e(-128v)\\ e(128v)&1\end{pmatrix}.
$$
零点连续延拓。与单端稿的 $Q$ 不同。对 $h\ne0,\ q>0$ 令 $b(h,q)=q/\gcd(|h|,q)$ 为既约分母。定义有限 Hermitian 矩阵
$$
 \mathsf T_N=\frac1{D_Q}\sum_{q\ge1}\frac{W(q/Q)}q
      \sum_{\substack{N^{1/10}<|h|\le1536 Q\\ b(h,q)>N^{1/20}}}
      \sum_d a_d\,u\,\phi(y)
        \widehat{\mathcal K}(hu/q)\,e(hd y/q).                     \tag{1}
$$
Hermitian 性指 $h,-h$ 合并之后。相位中 $d y=d(\xi_d-\operatorname{nint}\xi_d)$ 含真实最近整数。用整数余量稿的符号，它精确等于 $r+\{E\}-sJ$。即使分母很大也不能抹掉 $r$。

## 结果一　两次常数项各有来源

沿所选无界二进制子列，有算子范数估计
$$
 \boxed{\quad \mathsf M=m_0 I_2+\mathsf T_N+O(N^{-1/60}),\qquad
              \mathsf J=2m_0 I_2+\mathsf T_N+o(1) .\quad}          \tag{2}
$$
第一式中的 $m_0$ 来自除数交换中扣掉的零倍数。第二式另一个 $m_0$ 来自坐标轴的原点计数。于是联合矩阵目标等价于
$$
                  \limsup\lambda_{\max}(\mathsf T_N)>-m_0 .        \tag{3}
$$
两个原点常数本身不能保证 (3)。若只有有限多个真解，则由充分大层的 $\mathsf M\preceq0$，必须有 $\lambda_{\max}(\mathsf T_N)\le-m_0+O(N^{-1/60})$。反过来，(3) 会使无穷多层的 $\mathsf M$ 有正方向，故某个正核给出内部命中，端点随 $N$ 无界。相位始终固定在 0。

### 1.1 连续核与有限截断

$\mathcal K$ 及各固定阶导数均为 $O((1+|v|)^{-2})$。其 Fourier 变换支撑在 $[-192,192]$，在有限个区间上为多项式，且
$$
                 \widehat{\mathcal K}(0)=I_2/192 .
$$
确实单个 sinc 的变换是 $[-16,16]$ 上高度 $1/32$ 的矩形。四重卷积是支撑 $[-64,64]$ 的分段三次函数 $P$，二阶导数连续。乘二次项后得 $P+256P''$，另有两个平移 $\pm128$。展开矩形四重卷积得 $P(0)=2/(3\cdot32)$，$P''(0)=-2/32^3$。故每个条目在零点两侧都分别有光滑延拓。

$|v|\le N/2$ 时，$\mathcal A_N(v)-\mathcal K(v)=O(N^{-2})$。将 $w=\pi v/N$ 代入，常数项相对因子为 $(w/\sin w)^4$，二次项相对因子为 $(w/\sin w)^2$，均与 1 相差 $O(w^2)$，再用 sinc 四次方的衰减。取 $Y=N^{2/3}$，$\rho$ 为固定光滑函数，在 $[-1,1]$ 等于 1，支撑在 $[-2,2]$，令 $K_Y(v)=\rho(v/Y)\mathcal K(v)$。则
$$
 \mathsf M=\sum_d a_d\phi(y) K_Y(Ny)+O(N/Y^2),\qquad
 G_Y=\int K_Y=I_2/192+O(1/Y).
$$
第一式用 $2Y/N\to0$。这一步按绝对值计入负尾。

### 1.2 大模数的非零倍数

考虑
$$
 \mathsf F_q=\sum_d a_d\phi(y)
                      \sum_{\ell\in\mathbb Z}\mathcal K(Ny-\ell q/u).
$$
对 $Q<q<2Q$，把 $\mathcal K$ 换成 $K_Y$ 误差为 $O(N/Y^2)$，因为中心间距 $q/u\gg Y$，最近项以外的尾每个 $d$ 共 $O(q^{-2})$。$\ell=0$ 已给出 $\mathsf M+O(N/Y^2)$。其余按 $M=|\ell|$ 交换，写 $b=\ell q$。非零倍数的加权和为
$$
 \sum_{M\le N/Q}\sum_d a_d\phi(y)
              \sum_{M\mid b} K_Y(Ny-b/u)\,W(|b|/(MQ)).              \tag{4}
$$
此处 $b$ 为整数乘积，区别于 (1) 的 $b(h,q)$。范围由 $|b|\le u(N/4+2Y)<N$ 得到。

令 $\sigma=MQ/N,\ x=y/\sigma,\ v=Ny-b/u$。对每个 $M$，(4) 中相应一项的主项及误差为
$$
 \begin{split}
  \frac{N\sigma}{M}\int\chi \int u U(u,\theta)
          \iint \phi(\sigma x)K_Y(v)
             W(|u(x-v/(MQ))|)\,dx\,dv\,du\,d\theta
                  + O(M N^{5/6}).                                  \tag{5}
 \end{split}
$$
下一节核查这一推广。除以 $D_Q\asymp Q$ 后，误差合计为
$$
                  O(N^{5/6}(N/Q)^2/Q)=O(N^{-1/60}).
$$
变元 $t=u(x-v/(MQ))$ 消去因子 $u$。取 $t>0$，把两种符号并入 $M$，各主项之和成为
$$
 Q\int\chi\int U\int_{t>0} W(t)\int K_Y(v)
 \left[\sum_{M\in\mathbb Z}\phi\left(\frac{MQt}{Nu}+\frac vN\right)
                    -\phi(v/N)\right]dv\,dt\,du\,d\theta .
$$
补入超范围项为零。因 $\int\phi=0$，Poisson 后方括号内第一项为 $O_A(N^{-A})$，用 $N/Q=N^{1/20}$。第二项精确扣去 1。因此 (4) 除以 $D_Q$ 后为 $-m G_Y+O(N^{-1/60})$。得到
$$
      \mathsf M=m_0 I_2+\frac1{D_Q}\sum_q W(q/Q)\mathsf F_q
                         +O(N^{-1/60}).                             \tag{6}
$$

## 结果二　截断宽核的陪集估计

证明 (5)。$\phi(y)$ 允许把最近整数写成对所有整数 $m'$ 求和，$y$ 换成 $\xi_d-m'$。对 $b$ 展开，变量 $v=Ny-b/u$，频率 $h$ 的因子为
$$
          \frac uM e(Hd(\xi_d-m'))e(-Huv),\qquad H=h/M,
$$
后一个指数在 $v$ 积分内。其余振幅为
$$
       K_Y(v)\,\Omega(u,x,v),\quad
       \Omega=\phi(\sigma x) W(|u(x-v/(MQ))|).
$$
$\Omega$ 对 $x$ 有固定紧支撑，$u,x,v$ 的各阶导数一致有界，因 $|v|/(MQ)\ll Y/Q$。$K_Y$ 的各固定阶导数有一致 $L^1$ 界。先在 $v$ 上分部积分即可丢弃 $|H|>B=N^{1/1000}$，总误差任意次小。对留下的项不再对 $e(-Huv)$ 求导。对每个固定 $v$，该项只是关于 $u$ 的线性相位。

同[余量估计第 1.1 节](2026-12-31-single-remainder.md)，取 $d\equiv a_0\bmod M$，对 $m'$ 的扭曲周期化给出 $\nu\in\mathbb Z-ha_0/M$，系数为 $\sigma\widehat\Omega_x(u,\sigma\nu,v)$。其任意固定阶 $u$ 导数受 $\ll_D\sigma(1+\sigma|\nu|)^{-D}$ 控制。故可限 $|\nu|\le B/\sigma$。$h=0$ 时不必分陪集，$\nu=0$ 给出 (5) 主项，主项的格计数误差与其他 $\nu$ 项由[二维格稿式 (3)](2026-12-31-residual-lattice.md)控制，合计 $O(N^{5/6}/M)$。这里 $\sigma\ge N^{-1/20}$，所需频率小于 $N^{1/3}$。

$h\ne0$ 时再固定 $p$ 的余数，使用余量估计的式 (4)。原相位仍为 $(Hd+\nu)\xi_d$ 加线性项。注意这里没有 $\widehat\psi(Hu)$ 提供 $H$ 衰减。对 $|H|\le B$，可以在固定 $v$ 的估计之前将 $v$ 积分分部积分 $D$ 次，$|H|\ge1$ 时提出 $(2\pi i H u)^{-D}$，导数落在 $K_Y$ 及 $\Omega$ 上。随后仍将 $e(-Huv)$ 作为线性相位。$u^{-D}$ 的各固定阶导数有界，所有被用到的 $K_Y$ 导数绝对积分一致有界。这样取回了 $H$ 的任意次衰减。$|H|<1$ 时无需这一步。余量估计第 1.4 节对 $\widehat\chi$、$k,\nu,h$ 的求和及 $M^2$ 个陪集的归一化原样适用，$M\le N^{1/20}$。乘回 $N$ 得 (5)。此处不能直接声称宽核的 Fourier 变换有一致的高阶导数界。

## 结果三　删除两类有理频率

对 $\mathsf F_q$ 在 $\ell$ 上 Poisson 求和，恰为 (1) 中的全部 $h$，包括 0，尚未施加两项下限。因核连续且按平方衰减，周期和一致收敛。其 Fourier 系数在 $|hu/q|>192$ 为零，所以 $|h|\le1536Q$。以下各项均先保留矩阵元的符号。

### 3.1 小分子指标 $|h|\le N^{1/10}$

$h=0$ 时 $\int\phi=0$，对 $\phi(y)$ 展开，二维格稿式 (3) 得 $O(N^{5/6}/Q)$。对 $h\ne0$，令 $\lambda=|h|N/Q$，故 $N^{1/20}\le\lambda\le N^{3/20}$。先对 $q$ 求平均，用 $t=q/Q$ 的积分代替，得到
$$
 \frac1{Q\int W}\sum_d a_d\phi(y) G_h(u,\lambda y)
                 +O\big(N(1+\lambda)/Q^2\big),
$$
其中
$$
 G_h(u,z)=\int W(t)\frac ut\,\widehat{\mathcal K}(hu/(Qt))
                     e(\operatorname{sgn}(h)uz/t)\,dt .
$$
误差用一阶 Riemann 和估计及 $D_Q=Q\int W+O_A(Q^{-A})$。每个固定符号的参数都只用到 $\widehat{\mathcal K}$ 在零的一侧。按 $t$ 分部积分，$G_h$ 和各阶 $u$ 导数在 $z$ 上一致快速衰减。

把 $\phi(y)G_h(u,\lambda y)$ 在 $y$ 上周期展开。第 $k$ 个系数连同各固定阶 $u$ 导数都是 $O_D(\lambda^{-1}(1+|k|/\lambda)^{-D})$，可换元 $z=\lambda y$ 后分部积分。零系数还有任意幂节省，因为先积分 $y$ 得 $\widehat\phi(-\operatorname{sgn}(h)\lambda u/t)$。$|k|>N^{1/3}$ 的和任意次小。其余非零频率用二维格稿式 (3)，振幅把 $U$ 乘上相应系数，所有用到的半范数对 $k$ 的和有界。故小指标合计
$$
      \ll N^{1/10}\left(N^{5/6}/Q+N^{1+3/20}/Q^2\right)
      \ll N^{-1/60}.
$$
这里只能在已经对 $q$ 平滑平均后这样控制。

### 3.2 既约分母 $b\le N^{1/20}$

只在 $|h|>N^{1/10}$ 的余下项中删。写 $H=h/q=a/b$ 为既约分数，$0<|a|\le768b$。固定分数在 (1) 中的总权重至多 $O(1/(bQ))$，因 $q$ 是 $b$ 的倍数。对该分数有
$$
 \left\|\sum_d a_d u\phi(y)\widehat{\mathcal K}(Hu)e(Hd y)\right\|
                     \ll N^{5/6} b\, |H|^{-1/4}.                   \tag{7}
$$
为证此式，把 $\widehat{\mathcal K}(Hu)$ 写回 $v$ 积分，绝对可积的 $\mathcal K(v)$ 之外只多了线性相位 $-Huv$。固定 $d,p$ 模 $b$ 的余数，对 $\phi$ 的扭曲周期化用 $\nu\in\mathbb Z-a a_0/b$。按余量估计式 (4) 取 $M=b$，固定 $H$，仅求和 $k,\nu$。$H$ 有固定上界，$\widehat\chi$ 的快速衰减吸收 $P^{7/12}$。此处没有对 $b$ 的倍数展开，因而没有前面的 $1/b$ 系数。各陪集合并后即得 (7)。对已约分的 $a/b$ 不可再把 $q$ 当作此处的格模数。

按分母求和，因 $\sum_{1\le |a|\le768b}|a/b|^{-1/4}\ll b$，总误差为
$$
            \ll \frac{N^{5/6}}Q\sum_{b\le N^{1/20}}b
                 \ll N^{-1/60}.
$$
这就由 (6) 得到 (2)。

## 下一步

在 (1) 中先按既约分数合并会保留精确的 $e((a/b)r)$。还需证明大分母之间的联合符号满足 (3)。把每个大分母单独套进 (7) 已超出可用格距，且即使形式上继续求和也会损失分母上限的平方。重新对完整分数和做逆变换又会回到未知的零倍数。对 $\mathsf T_N$ 只证模长有界或上极限等于阈值，均不能据 (2) 断定严格正方向。
