# 2026-12-30　完整补集的穿越展开与同方向总和

## 要验证的命题

基线 `f7ee19f`。固定乘数 1，沿用[单方向稿](2026-12-30-doubling-ray.md)的 $N=2^j,d=N^2,D=d/8$。目标是证明
$$
 \Delta_N=H_{2D}(L-Y)-H_D(L-Y),\qquad |\Delta_N|>N^{-4}
$$
在无穷多个层上成立。$Y$ 只含 $q_0=16N$ 和最接近 $q_0\alpha-16c$ 的奇数 $p_0$ 所定方向的所有倍数。**下界仍未证出。** 本篇把原差值化为不同既约方向的显式穿越配对、一个正主项和一个小分母修正，总误差 $O(N^{-27/5})$。另见[局部配对分布](2026-12-30-crossing-density.md)和[去掉正主项的办法](2026-12-30-crossing-grid.md)。均为待复核的证明稿。

## 前提与证据

用[逐矩稿](2026-12-30-doubling-moments.md)的 $e(t)=\exp(2\pi i t),\alpha=\log_{10}2,c=1/\ln10,\tau=N^{-1/100},X_N,W_N,\lambda_h$ 及[矩阵稿式 (2)](2026-12-30-matrix.md)的 $V$。固定非负 $\omega\in C_c^\infty((1,2))$，积分为 1。记
$$
 \mathcal D(F)=\sum_r w_r\,r|F_r|^2,\qquad
 w_r=\frac{\omega(r/(2D))}{2D}-\frac{\omega(r/D)}D,\qquad
 m_j=\int u^j\omega(u)\,du .
$$
只用 $D<r<4D$，故对充分大层没有删项。$\mathcal D$ 可正可负。

对每个既约方向 $a=(q,p)$，$q\le16N^3$，令
$$
 z=N(\alpha-p/q),\quad v=c/z\in[1/3,3],\quad
 G_t(x)=c[(1-t)\ln x+t\ln(x+1/N)],\quad G_t'(x_t)=z ,
$$
$$
 \phi_t=zx_t-G_t(x_t)-c\ln N,\quad \sigma_t=q\phi_t,\qquad
 \ell(x)=c\ln(1+1/(Nx)),\quad \partial_t\phi_t=-\ell(x_t).
$$
这里 $x_t=v_t$ 是缩放后的坐标，撇号在 $G_t$ 上指空间导数。允许使用实光滑乘因子 $U(x)$，满足 $|U^{(k)}|\ll_k N^{7k/5}$，并设
$$
 F_a(t)=X_N(t)\frac{N\ell(x_t)V(x_t)U(x_t)}{\sqrt{-G_t''(x_t)}} .
$$
$L[U]$ 是把 $V$ 换成 $VU$ 的完整逐矩向量。写 $T[U,b]=L[U]-bY$，$b=0,1$。计算此向量时只在 $a=a_0=(q_0,p_0)$ 把 $U$ 换成 $U-b$。原问题取 $(U,b)=(1,1)$。由隐函数方程，$|\partial_t^k x_t|\ll_k 1/N$（$k\ge1$），故 $|F_a^{(k)}|\ll_k N^{2k/5}$。下文用 $P=N^{2/5}$，原窗可用 $P=\tau^{-1}$。

## 结果一　不要求穿越分离的公式

列出每个方向 $0<t_i<1$ 的全部 $\sigma_{t_i}\in\mathbb Z$，标签 $a(i)$ 不合并。定义
$$
 B_i(y)=\frac{F_{a(i)}(t_i+y)}{\sqrt{q\,(\sigma_{t_i}-\sigma_{t_i+y})/y}},
 \qquad
 b_{ik}=\frac{(1/2)_k}{k!}\left(\frac{i_{\rm c}}{2\pi}\right)^k B_i^{(k)}(0) ,
 \qquad i_{\rm c}=\sqrt{-1}.
$$
$(1/2)_k$ 为上升阶乘，商在零点连续延拓。令
$$
 K_s(y)=\int\omega(u)u^{-s}
       [2^{-s}e(2uy)-e(uy)]\,du .
$$
特别地 $K_0(0)=0$，$K_2(0)=-3m_{-2}/4$。定义**有序**配对和
$$
 \mathcal C[U,b]=
 \operatorname{Re}\sum_{a(i)\ne a(j)}
 \ \sum_{k+l<10}
 b_{ik}\overline{b_{jl}}D^{-k-l}K_{k+l}(D(t_i-t_j)).                 \tag{1}
$$
记号中 $k,l\ge0$。在 (1) 内可只保留 $D|t_i-t_j|\le N^\eta$，任意固定 $\eta>0$，误差小于任意固定负幂。**不可直接改成固定常数截断。**

### 1.1 先合并倍数，再处理相邻奇点

$T_a$ 记一条射线的逐矩向量。对这两段 $r$，在全部方向移去 $\lambda_h$ 并恢复所有 $g\ge1$ 的误差总共为 $O_A(N^{-A})$，下文简写为快速衰减。事实上 $h=gq$，支撑内 $h/H_*$ 小于任意负幂。$h\le2H_0$ 或 $h\ge8N^3$ 时 $|r\pm h\ell(x_t)|\gg r+h/N$，反复分部积分的代价每次至多 $O(P)$，方向数只有多项式级。更一般地，可在原和中把频率权换成固定光滑 $\chi(h/N^3)$，在 $[1/20,6]$ 等于 1，支撑在 $(1/100,8)$。因为 $r/(N^3\ell(x_t))$ 在振幅支撑上严格落在该平台内。以上估计也允许乘各倍数任意模长为 1 的常系数。

恢复倍数后用[周期核式 (2)](2026-12-30-primitive.md)，
$$
 (T_a)_r=q^{-1/2}\int F_a(t)K(\sigma_t)e(rt)\,dt+O_A(N^{-A}).
$$
可先对每条射线取 Fejér 极限，换元 $\sigma_t$ 后用 $L^1$ 收敛。关键是**允许单侧奇点相互覆盖**。将 $t$ 延至 $[-1/10,11/10]$，用 $X_N$ 延零。令 $u=q/N$。在 $0\le t\le1$ 上同时减去扩区所有穿越对应的
$\sqrt2(\sigma_{t_i}-\sigma_t)_+^{-1/2}$，单侧幂在非正数处置零。剩余的光滑函数关于 $t$ 每个固定阶导数都为 $O_k(u^{-1/2}+u^{1/2})$。

具体地，以固定的扩区右侧相位上界 $M=\lfloor\sigma_{-1/10}\rfloor$ 为截点。减去的恰为 $\sigma_t<m\le M$ 的奇点。余尾从 $m=M+1$ 开始，最近距离 $\gg u$，因为 $-\sigma'_t\asymp u$。零阶用积分比较减去周期核定义中的发散项，界为 $O((M+1-\sigma_t)^{-1/2}+\sqrt{M+1-\sigma_t})$。对相位求 $j\ge1$ 阶导数，绝对和 $\ll_j u^{-1/2-j}+u^{1/2-j}$。链式法则用到的 $j$ 个正阶相位导数各为 $O_k(u)$，即得所述界。没有使用 $r/u\to\infty$。

每个单侧项在 $y=t-t_i$ 下为 $\sqrt2\,y_+^{-1/2}B_i(y)$，其中
$|B_i^{(k)}|\ll_k(\sqrt N/q)P^k$。应用 Gamma 积分得
$$
 \sqrt r\,(T_a)_r
 =e(1/8)\sum_i e(rt_i)\sum_{k<10} b_{ik}r^{-k}
 +O\left(\frac{\sqrt N}q(1+u)P^{12}r^{-10}\right)+O_A(N^{-A}).       \tag{2}
$$
为核对余项，可减去 $e^{-y}$ 乘 $e^y B_i(y)$ 在零点的九阶 Taylor 多项式。被积余项在 $0<y<1$ 上第 $j\le11$ 阶导数至多为 $O((\sqrt N/q)P^{12}y^{19/2-j})$。在 $1/r$ 分开，后段分部积分 11 次，未乘 $\sqrt r$ 时得 $O((\sqrt N/q)P^{12}r^{-21/2})$。所减各项直接用 $\Gamma(k+1/2)(1-2\pi i_{\rm c}r)^{-k-1/2}$ 展开，系数只依赖零点的同阶 Taylor 项。扩区外侧穿越的所有系数为零。光滑余部也可分部积分 11 次。特别地 $b_{i1}=i_{\rm c} B_i'(0)/(4\pi)$，$b_{i2}=-3B_i''(0)/(32\pi^2)$。

### 1.2 总误差

$Q\le q<2Q$ 的既约方向数 $\ll 1+Q^2/N$，由分数间距得出。每方向有 $O(1+q/N)$ 个穿越。按二倍段求和，
$$
 M_*=\sum_a(\sqrt N/q)(1+q/N)\ll N^{9/2}.
$$
在乘 $\sqrt r$ 后的平方和中，(2) 余项及 $k+l\ge10$ 的总代价
$\ll M_*^2 P^{12}D^{-10}\ll N^{-31/5}$。这一步可对任意指定方向对取绝对值估计误差。对主项用 Poisson 求和，
$$
 \sum_r w_r r^{-s} e(r t)=D^{-s}\sum_{m\in\mathbb Z}K_s(D(t-m)).
$$
非零系数的 $t_i$ 都在 $[\tau,1-\tau]$。故对 $t=t_i-t_j$，$m\ne0$ 的全部项快速衰减。快速衰减也证明 (1) 的 $N^\eta$ 截断。这样，$\mathcal D(T)$ 的不同方向部分等于 (1) 加 $O(N^{-31/5})$。

## 结果二　同方向的正主项与二阶修正

记
$$
 A_N[U]= D m_1\int_0^1 X_N(t)^2dt
           \int N\ell(x)V(x)^2 U(x)^2\,dx .
$$
为定义小修正，在每条射线上把穿越方程临时改成 $\sigma_t+\theta\in\mathbb Z$，并沿用相同的 $B_i$ 公式。记
$$
 J_a(U,\theta)=\sum_{i:a(i)=a}
       \frac{B_i'(0)^2-3B_i(0)B_i''(0)}{16\pi^2},
 \quad
 \overline J_a(U)=\int_0^1 J_a(U,\theta)\,d\theta .
$$
这里 $J_a$ 的第一个参数直接指定该射线的乘因子，不自动扣除 $b$。平均项也可把对穿越求和换成在 $[0,1]$ 对 $|\sigma'_t|dt$ 积分。定义
$$
 R_N[U,b]=-\frac{3m_{-2}}{4D^2}
   \sum_{q\le N^2,p}^{\rm prim}
    [J_a(U-b{\bf1}_{a=a_0},0)-\overline J_a(U)] .
$$
则本篇的合并公式为
$$
 \boxed{\displaystyle
 \mathcal D(T[U,b])=A_N[U]+\mathcal C[U,b]+R_N[U,b]+O(N^{-27/5}).}    \tag{3}
$$
对原窗 $A_N[1]\asymp N^2$，$R_N[1,1]\ll N^{-3+1/50}$。**误差低于门槛，修正本身仍要保留。**

### 2.1 小分母与大分母分别比较

先计算所有单射线平方和的和。将每个正频倍数乘 $e(g\theta)$，负频相应取共轭，逐射线平均平方，恰好留下各 $(h,k)$ 的单项平方。用此平均只为计算对角项，最终取原来的相位 0。

当 $q\le N^2$，同向不同穿越间距 $\gg N/q\gg N^{-1}$，在 (2) 的平方中交叉项快速衰减，对 $\theta$ 一致。同穿越的零阶项因 $K_0(0)=0$ 消失，奇次项因实振幅消失。二阶系数为 $|b_{i1}|^2+2b_{i0}b_{i2}$，恰好给出 $J_a$。对 $q\le N^2$ 有
$$
 \sum_a (N/q^2)(1+q/N)\ll N
$$
（按上述分数间距求和）。故四次及以上总代价 $\ll N P^4 D^{-4}\ll N^{-27/5}$，二阶总量 $\ll N P^2 D^{-2}$。用实际值减去平均值即给出 $R_N$，其中 $a_0$ 直接以实际乘因子 $U-b$ 减去完整平均的 $U$。

当 $q>N^2$，改在原积分内比较。只需正频，负频沿 $t$ 非驻相。使用 $\chi$ 截频后，$h,h'\asymp N^3$。先求和 $r$，由光滑性可限于 $s=t+y,\ |y|\le N^{1/4}/D$，其余快速衰减。若 $h\ne h'$ 为同一方向的倍数，则相位沿 $t$ 的导数是
$$
 -(h-h')\ell(x_t)+h'(\ell(x_{t+y})-\ell(x_t)).
$$
首项模长 $\gg q/N>N$ 乘固定常数，第二项 $O(N|y|)$。各正阶导数都 $\ll_k |h-h'|/N+N|y|$。故沿 $t$ 反复分部积分，每次至多损失 $O(P)$，总和快速衰减。于是大分母组的同方向部分与逐射线平均值之差也快速衰减。

### 2.2 完整单项平方的计算

保留 $U$，先不扣 $bY$。按所有 $(h,k)$ 相加，不再有互素限制。记 $F(t,z)$ 为前面的 $F_a(t)$。单项平方求和后要计算
$$
 \iint\sum_r w_r r e(r(t-s))
 \sum_{h,k}\frac{\chi(h/N^3)^2}{h} F(t,z)F(s,z)
                  e(h(\phi_t(z)-\phi_s(z)))\,dt\,ds ,
 \qquad z=N(\alpha-k/h).
$$
在 $|t-s|\le N^{1/4}/D$ 内，可将整数 $h,k$ 的和换成二重积分，误差快速衰减。具体地作 Poisson 求和，换元 $h=N^3 H,k=h(\alpha-z/N)$。对偶指标 $(m,n)$ 的相位为
$$
 N^3 H(\phi_t-\phi_s-m-n\alpha+nz/N).
$$
若 $n\ne0$，用 $\partial_z\phi_t=x_t$，对 $z$ 的导数模长 $\gg N^2|n|$。振幅每阶代价至多 $O(N^{7/5})$。在 $|m|\le 4(1+|n|)$ 内反复分部积分足以求和。其余 $m$ 直接对 $H$ 分部积分，增益为任意次 $(N^3|m|)^{-1}$。$n=0,m\ne0$ 同理。远离这条窄带时整数和与零模式都用 $r$ 核的快速衰减，故零模式可以恢复整个 $t,s$ 域。

零模式的 Jacobian 把 $dh\,dk/h$ 变为 $dh\,dz/N$。此时可去掉 $\chi^2$ 并把 $h$ 积分延至整条实线，因平台外 $|r-h\ell(x_t)|\gg r+|h|/N$，先对 $t$ 分部积分足以使尾部可积。对固定 $z$，换元 $y=-\phi_t(z)$ 后用 Plancherel，
$$
 \int_{\mathbb R}\left|\int F(t,z)e(rt+h\phi_t(z))\,dt\right|^2 dh
      =\int\frac{F(t,z)^2}{\ell(x_t)}\,dt .
$$
再用 $|dz|=-G_t''(x)\,dx$、$\sum_r w_r r=Dm_1+O_A(N^{-A})$，得到 $A_N[U]$。结合 2.1 和 (1) 即证 (3)。这里的正主项来自同方向的总和，不能用穿越表的 $i=j$ 项代替它。

## 下一步

若 $[N/3,3N]$ 无解，[抵消稿](2026-12-30-cancellation.md)和[单方向稿](2026-12-30-doubling-ray.md)给出
$$
 \mathcal C[1,1]=-A_N[1]-R_N[1,1]+O(N^{-49/10}).
$$
这个关系与 (3) 完全相容。无条件地由[逐矩稿式 (1)](2026-12-30-doubling-moments.md)与[短版的解数上界](2026-12-30-doubling-short.md)知 $|L_r|\ll\sqrt N$，因此 $|\mathcal C[1,1]|\ll N^3$。还需排除上述精确抵消在所有大层上持续成立。[整数附近的两窗公式](2026-12-30-crossing-grid.md)可在不改变目标差值的条件下消去 $A_N$。
