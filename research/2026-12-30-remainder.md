# 2026-12-30　在临界宽度分开同一整数附近的两组方向

## 要验证的命题

基线 `f5d14ac`。在[原双窗稿](2026-12-30-crossing-grid.md)中，如果直接将横向宽度改为 $\rho=N^{-1/2}$，分部积分增益 $N\rho^2$ 只有 1。能否在这个宽度上仍保留 $S_N$，并量化同一整数附近、不同既约方向的交叉项？

本篇用两份准确匹配二次振荡积分的振幅，分别支撑在整数的左右两侧。由此得到另一种只含不同方向的和。对同一整数附近的部分给出一个有条件的相对正下界。**尚缺不依赖整数命中的下界。**

## 前提与证据

固定相位 0，$D=N^2/8$。采用[原频率差稿](2026-12-30-crossing-lags.md)的 $\mathcal B(F,G)=\sum_r w_r r F_r\overline{G_r}$、$\mathcal D(F)=\mathcal B(F,F)$ 和光滑截频 $\chi(h/N^3)$。仍有 $S_N=\mathcal D(L-Y)+O(N^{-27/5})$。以下另造用于计算 $L$ 的两个向量，不更改原定义。与[大分母稿](2026-12-30-reweight.md)不同，本篇允许振幅依赖原频率 $h$，所以最终保留原积分，不把它套入未改的穿越系数。

## 结果一　用左右两侧分别再现同一份驻相积分

对 $h\asymp N^3$，用 $z=N(\alpha-k/h)$，$x=x_t(z)$，$G_t'(x)=z$。按[逐矩稿](2026-12-30-doubling-moments.md)对 $k$ 作 Poisson 求和，固定 $t$ 的第 $n$ 项，除去 $\chi$ 和 $e(1/8)$，为
$$
 \frac{\sqrt h}N\int A_t(x)(-G_t''(x)) e(hP_{n,t}(x))\,dx,\quad
 A_t(x)=\frac{N\ell(x)V(x)}{\sqrt{-G_t''(x)}} ,
$$
$$
 P_{n,t}(x)=n\alpha-c\ln N-G_t(x)+(x-n/N)G_t'(x).
$$
选定闭区间 $I\subset(1/2,2)$，其内部包含 $\operatorname{supp}V$。只需 $x_0=n/N\in I$，外部总和快速衰减。对 $x_0\in I$，令
$$
 y=y_{n,t}(x)=\operatorname{sgn}(x-x_0)
  \sqrt{2(P_{n,t}(x_0)-P_{n,t}(x))},
 \qquad
 J_{h,n}(t)=\sqrt h\int A_t(x)(-G_t''(x))e(-h y^2/2)\,dx .
$$
$y_x\asymp1$，$y(x_0)=0$，所有固定阶导数一致有界。提出常相位后 $J$ 的各固定阶 $t$ 导数一致有界，由换元后振幅的 Fourier 反演或逐矩稿的二次积分估计可得。计算 $J$ **不需要** $n\alpha$ 的小数部分，常相位在 $P(x_0)-P(x)$ 中消失。

### 1.1 三个固定凸起足以匹配任意复振幅

取非负偶光滑 $\beta$，支撑紧含于 $(-1/20,1/20)$，积分为 1，令 $b=\int\beta(u)\cos(2\pi u)du>0$。对 $j=0,1,2$ 定义
$$
 B_j(s)={\bf1}_{s>0}\,s\,\beta(s^2/2-1-j/3),\qquad
 \int B_j(s)e(-s^2/2)ds=b e(-j/3).
$$
支撑离零有固定距离。对 $J=J_{h,n}(t)$，置
$$
 d_j=\frac{\sqrt{1+|J|^2}}{b}+\frac{2}{3b}\operatorname{Re}(J e(j/3)).
$$
这些系数为正，且 $\sum_j d_j b e(-j/3)=J$，因为三次单位根及其平方的和均为零。由平方的偶性，两侧都能用相同系数。

在原来的 $h,k,t$ 积分内把 $A_t(x)$ 分别换成
$$
 A^\pm_{h,n,t}(x)=
 \frac{\partial_x y_{n,t}(x)}{-G_t''(x)}
             \sum_{j=0}^2 d_j B_j(\pm\sqrt h\,y_{n,t}(x)).
$$
令 $F_n^\pm$ 是由这份振幅按全部 $k,h$ 组成的向量，保留 $\chi,X_N,e(1/8),h^{-1/2}$ 和原相位。$F^\pm=\sum_{n/N\in I} F_n^\pm$。各振幅一致有界、非负，支撑满足
$$
         c_1 N^{-1/2}\le \pm(Nx-n)\le c_2 N^{-1/2} .                 \tag{1}
$$
$c_1,c_2$ 为固定正数。大 $N$ 时支撑均在 $(1/2,2)$ 内。

### 1.2 两次 Poisson 求和的核验

对每份新振幅重新作 $k$ 求和。对偶指标等于该片标签 $n$ 时，换元 $\pm\sqrt h\,y=s$，恰好再现 $J_{h,n}(t)$。若对偶指标 $m\ne n$，用 $x$ 的支撑宽度 $h^{-1/2}$ 缩放。相位导数模长 $\gg\sqrt h\,|m-n|/N\gg N^{1/2}|m-n|$，更高阶导数至多为这个量的常数倍，振幅缩放后各阶一致有界。因此所有 $m\ne n$ 的总和快速衰减。原稿中宽度临界时不能直接扔掉的那一个模式，此处由三个积分精确匹配。

所以对所有保留的 $r$，一致有
$$
 F_n^\pm=L^{(n)}+O_A(N^{-A}),\qquad F^\pm=L+O_A(N^{-A}) ,            \tag{2}
$$
其中 $L^{(n)}$ 指原频率差稿第 2 节的精确驻相积分合并向量。若还要限制到 $q\ge N^{17/6}$，可把 $F^\pm$ 的各方向乘[大分母稿式 (1)](2026-12-30-reweight.md)的权。确实，新振幅每个 $k$ 导数的代价至多 $O(N^{-1/2})$，因为 $\partial_k x_t=O(N^{-2})$，而 $\sqrt h\asymp N^{3/2}$。在同一块乘 $e(nk)$ 后相位一阶导数也是 $O(N^{-1/2})$，高阶导数仍为 $O_l(N^{3-2l})$。同一 95 阶多项式误差改进为 $O((MN^{-1/2})^{96})=O(N^{-32})$。故重加权对任一 $F_n^\pm$ 每矩至多造成 $O_\varepsilon(N^{7/2-32+\varepsilon})$ 误差，足以承受下文各项求和。以下默认用此权。

## 结果二　不同方向中哪一部分重建了正对角

定义
$$
 \begin{aligned}
 P_N&=\sum_n\operatorname{Re}\mathcal B(F_n^+,F_n^-),\\
 Q_N&=\sum_{n\ne m}\operatorname{Re}\mathcal B(F_n^+,F_m^-),\\
 M_N&=\operatorname{Re}\{\mathcal B(F^+,Y)+\mathcal B(Y,F^-)\}.
 \end{aligned}
$$
因此
$$
 \boxed{\displaystyle
 S_N=P_N+Q_N-M_N+d_Y+O(N^{-27/5}),\qquad d_Y=\mathcal D(Y).}          \tag{3}
$$
这三组内积都只需不同的既约方向。对 $M_N$ 由分母限制直接得出。对前两组，在积分中先合并 $r$，可留 $|s-t|\le N^{1/4}/D$，其余快速衰减。$x_t$ 随时间的变动 $\ll|s-t|/N$，而 $|\partial_z x_t|\asymp1$。于是由 (1)，
$$
 \begin{array}{ll}
 P_N:& |z_a-z_b|\asymp N^{-3/2},\\
 Q_N:& |z_a-z_b|\asymp |m-n|/N .
 \end{array}                                                       \tag{4}
$$
若严格定义为只取不同方向，差额也快速衰减。$P_N$ 是两个支撑相离的方向组之间的交叉项，合并后却再现了整数标签相同的平方差。式 (4) 讲的是新振幅，不能从原 $S_N$ 直接硬删该区间以外的项。

### 2.1 把 $P_N$ 估到很小的质量

令 $t_n=\{f(n)\}/\ell_n$，$f(n)=n\alpha-c\ln n$，$\ell_n=\ell(n/N)$，$b_n=V(n/N)X_N(t_n)$，$X_N$ 在区间外延零。取 $V$ 为某个固定实光滑函数的四次方，仍满足覆盖要求。这个附加假设只用于下述相对误差。则对任意固定 $\epsilon>0$，
$$
 \left|P_N-Dm_1\sum_n b_n^2\right|
       \le \epsilon D\sum_n b_n^2+O_\epsilon(N^{-9}\tau^{-2}) .          \tag{5}
$$
这里 $m_1=\int u\omega(u)du$。以下给出保留虚系数的证明，避免旧的绝对误差盖住 $N^{-4}$。

令 $a(y)=A_t(x)(-G_t''(x))dx/dy$，则
$$
 \frac{e(1/8)}N J_{h,n}(t)
 =\ell_n V(x_0)+\frac{i\,a_n(t)}{Nh}+O((Nh^2)^{-1}),
 \qquad a_n(t)=-a''(0)/(4\pi)\in\mathbb R .
$$
用二次变换的 Fourier 因子 $e(\xi^2/(2h))$ 展开到一次即得，余项和任意固定阶 $t$ 导数满足同一界。$a_n$ 是 $V,V',V''$ 在 $x_0$ 处的有界系数组合，故四次方条件给出 $|a_n|\ll\sqrt{V(x_0)}$。

令 $h_*=r/\ell_n$。在第二项里用 $1/h_*$ 代替 $1/h$，因为
$|1/h-1/h_*|\ll N^{-5}|h\ell_n-r|$，且
$$
 \sum_{h\in\mathbb Z}|h\ell_n-r|\,
       |\widehat{X_N a_n}(h\ell_n-r)|\ll N\tau^{-2}.
$$
后一式用 $O_k((1+\tau|\xi|)^{-k})$ 按间距 $\ell_n$ 求和。替换余项 $\ll N^{-5}\tau^{-2}$，二次积分余项直接按 $h$ 求和需多利用一次频率衰减，用 $\sum_h(1+\tau|h\ell_n-r|)^{-2}\ll N/\tau$ 得 $O(N^{-6}\tau^{-1})$。前两项补全 $h$ 至全体整数，平台外误差快速衰减，Poisson 求和得
$$
 L^{(n)}_r=e(rt_n)
   \left(b_n+\frac{i X_N(t_n)a_n(t_n)}{Nr}\right)
           +O(N^{-5}\tau^{-2}).                                    \tag{6}
$$
当 $t_n$ 不在支撑时，第二项按延零的乘积理解。因 $X_N$ 在端点附近消失，没有半权。

为处理极小的 $b_n$，再把 (6) 中的替换误差展开一次。恒等式
$$
 \frac1h=\frac1{h_*}-\frac{h-h_*}{h_*^2}+
                       \frac{(h-h_*)^2}{h h_*^2}
$$
的末项在乘 $1/N$ 后求和，代价为 $O(N^{-7}\tau^{-3})$，因为 $h-h_*=(h\ell_n-r)/\ell_n$，相应的带二次权 Fourier 绝对和 $\ll N\tau^{-3}$。一次项仍可补全 $h$，由 Fourier 微分公式其模长为
$$
 \frac{|(X_N a_n)'(t_n)|}{2\pi N r^2}\ll N^{-5}\tau^{-1}\sqrt{b_n}.
$$
这里 $a_n'$ 也为 $O(\sqrt{V(x_0)})$，且 $|X_N'|\ll\tau^{-1}\sqrt{X_N}$，后一条来自非负性和二阶导数界（向导数反方向用 Taylor 上界）。这一步把依赖 $b_n$ 的部分分离出来。连同 (6) 的虚系数及更高阶余项，得到
$$
 |L^{(n)}_r-b_ne(rt_n)|\ll N^{-3}\sqrt{b_n}+N^{-6}\tau^{-1}.         \tag{7}
$$
因此平方与 $b_n^2$ 的差至多 $\delta b_n^2+O_\delta(N^{-12}\tau^{-2})$，由 Young 不等式逐项得出。用 $\sum_r |w_r|r\ll D$，$\sum_r w_r r=Dm_1+O_A(N^{-A})$，得每个标签的误差至多 $\epsilon D b_n^2+O_\epsilon(N^{-10}\tau^{-2})$。对 $O(N)$ 个标签求和即证 (5)。

## 下一步

[有界标签稿](2026-12-30-bounded-labels.md)用 (7) 证明一个不同的条件蕴含。若 $P_N$ 的主要贡献只有有界多个标签，允许从预先固定的有限个频率窗中选择，就能去掉对 $Q_N-M_N$ 的单独假设。

例如固定 $\epsilon<m_1/4$，若能先由方向数据证明 $P_N>4N^{-4}$ 且 $|Q_N-M_N|\le P_N/2$ 无穷多次，(3) 即给出所需上极限。**这里缺少两个独立估计。** 即使 $Q_N,M_N$ 完全消失，也不能从 (5) 得到无条件正下界。无解时每个 $b_n$ 都为零。临界宽度的交叉项已能精确重建这一事实，它们本身不能提供一个额外的正项。
