# 2026-12-29　固定相位下各倍数的交叉项与剩余抵消

## 要验证的命题

基线 `09122e3`。用[合并倍数稿](2026-12-29-rays.md)的 $Y=Y_{q,p;a,b}$。把式 (1) 只留第 $g$ 项所得的实数贡献记作 $Y_g$，则 $Y=\sum_{g\ge1}Y_g$。这里每个 $Y$ 已含 $T^{-2}$ 以及权重，$\sum$ 不带下标时对物理方向与配对的既约方向求和。问题是组内的相关性能否系统地消除负部，迫使 $\sum Y>-M+\varepsilon$。

**证明稿结论。** 存在显式 $C_*>0$ 使
$$
 \sum (Y)_+\sim C_* T^3,\qquad \sum (-Y)_+\sim C_* T^3.
 \tag{1}
$$
记 $D_2=(\int W^2)(\int V^2)(\int w^2)/\zeta(2)>0$。还有
$$
 \sum Y^2\longrightarrow D_2,\qquad
 \sum\sum_{g\ge1} Y_g^2\longrightarrow D_2,\qquad
 \sum\sum_{g\ne h}Y_gY_h\longrightarrow0 .
 \tag{2}
$$
结论对相位一致，包含指定的 $\theta=0$。这里没有绝对值移入最后一个交叉和。**这不表示各倍数独立。** 相位严格地按倍数相乘，抵消是在许多不同的既约方向上求和后得到的。

## 前提与证据

仍取 $R=T^2,\ H=T^4,\ Q^2=N=T^6$。记 $K_\tau,\sigma,\lambda,\omega,t_*$ 如[合并倍数稿](2026-12-29-rays.md)。先在一个固定物理方向内证明一个等分布估计。固定 $\lambda$ 有界的小段还要用旧稿的跨物理方向行和估计。以下陈述均为待核验的推导。

## 结果一　固定物理方向内的曲率

取 $0\le A<q,\ Ap-Bq=1$，写
$$
 (a,b)=n(q,p)+E(A,B),\quad (n,E)=1,\quad
 \lambda=x(n+EA/q),\quad \omega=E/\lambda .
$$
固定 $E$，沿 $n$ 求导，得
$$
 \partial_n X_*=\frac{E X_*^2}{c a^2},\qquad
 \partial_n\sigma=q(f(X_*)+\theta)-pX_*,\qquad
 \partial_n^2\sigma=-\frac{E^2 X_*^2}{c a^3}.
 \tag{3}
$$
例如第一式由 $X_*=c/(\alpha-b/a)$ 和 $(b/a)'=E/a^2$ 得到。令 $U\le\lambda<2U$，仍限制 $0.015<\omega<0.046$。于是 $E\asymp U,\ |\sigma''|\asymp U^{-1}$，常数不依赖物理方向和 $\theta$。

在 $(\lambda,E)$ 的这个区域上，允许另切任意矩形或再缩小 $\omega$ 区间。对任意整数 $h\ge1$，
$$
 \left|\sum_{(n,E)=1}e(h\sigma)\right|
       \ll U^{3/2}\sqrt h\log(2U).
 \tag{4}
$$
用 Möbius 反演，令 $m\mid n,E$。当 $m\le\sqrt U$，对每个固定的 $E$，变量 $n/m$ 的区间长 $O(U/m)$，二阶导数绝对值 $\asymp hm^2/U$。由[经典二阶导数估计，取式 (1) 中 $k=2$](https://arxiv.org/pdf/1601.04493#page=1)，每行至多 $O(\sqrt{hU}+\sqrt{U/h}/m+1)$。可选 $E$ 有 $O(U/m)$ 个。较大的 $m$ 直接用 $O((U/m)^2)$ 求和，得 (4)。

相应的零频为 $\zeta(2)^{-1}$ 乘 $(n,E)$ 面积加 $O(U\log(2U))$，由同一反演和边界长 $O(U)$ 得到。面积元为
$$
 dn\,dE=\frac{\lambda}{x}\,d\lambda\,d\omega.
$$
先把 $(\lambda/U,\omega)$ 切成有限个小矩形，再对周期坐标 $z$ 用三角多项式逼近连续函数。由 (4) 可将 $\sigma\bmod1$ 换成 $dz$，在归一化 $U^{-2}$ 后误差为 $o(1)$。这对紧参数集上的连续权重族一致。等分布来自对 $n,E$ 的求和，没有把 $\theta$ 当随机变量。

另需一个小区间界。对 $0<b\le1/2$，
$$
 \#\{\|\sigma\|\le b\}\ll U^2(b+U^{-1/4}). \tag{5}
$$
对 $b\le1/8$ 取 $J=\max(1,\lfloor\min((4b)^{-1},U^{1/3})\rfloor)$。Fejér 核 $J^{-1}|\sum_{j=0}^{J-1} e(j\sigma)|^2$ 在目标区间至少为常数乘 $J$。展开后用 (4)，归一化得到 $O(1/J+\sqrt{J/U}\log(2U))$。较大 $b$ 用总数界。


## 结果二　合并后正部和负部同阶

先将 $\tau=\lambda/R$ 限制在任意紧区间 $[\epsilon,B]\subset(0,\infty)$。在该区间 (1) 所需的 $K_\tau(z)$ 连续，正部和负部也连续。用结果一换成积分。$u_*\to u$，$t_*\to-\omega u^2/(cx)$ 一致成立。注意
$$
 \frac{u}{x\sqrt c}\int V\left(-\frac{\omega u^2}{cx}\right)d\omega
    =\frac{\sqrt c}{u}\int V .
$$
再对物理方向应用[计数稿式 (2)](2026-12-29-tangent-law.md)的原始格点面积估计。两个 $\zeta(2)^{-1}$ 分别来自两次互素限制。因 $K_\tau$ 均值为零，对两个符号所得常数相同，补齐端点后为
$$
 C_*=\frac{\int W(x,y)(\sqrt c/u)\,dx\,dy\ \int V}
                 {\zeta(2)^2}
      \int_0^\infty \sqrt\tau\int_0^1(K_\tau(z))_+\,dz\,d\tau .
$$
此数严格正，因为 $w$ 非负非零，$\widehat w$ 在 0 附近不为零，小正 $\tau$ 时 $K_\tau$ 的一次谐波存在。端点处理如下。由[核界 (7)](2026-12-29-rays.md)，小于 $\epsilon R$ 的 $\lambda$ 对绝对和的贡献至多
$$
 \ll \sum_{U\le\epsilon R}^{\rm dyadic} U^2 U^{-1/2}\sqrt{R/U}
 \ll\epsilon R^{3/2}=\epsilon T^3 .
$$
物理方向数与 $T^{-2}$ 已相消。大于 $BR$ 的尾部由快速衰减为 $O_A(B^{3/2-A}T^3)$。这证明 (1)。该结论并未用到小分母行和估计。

## 结果三　实数贡献的平方和

对同样的紧区间，平方后使用
$$
 \frac{u^2}{xc}\int V\left(-\frac{\omega u^2}{cx}\right)^2d\omega
 =\int V^2.
$$
$\lambda^{-1}$ 正好消去面积元中的 $\lambda$，$d\lambda=R\,d\tau$ 又和总体的 $T^{-2}$ 相消。因此 $\sum Y^2$ 的极限为
$$
 \frac{\int W^2\int V^2}{\zeta(2)^2}
 \int_0^\infty\int_0^1 K_\tau(z)^2\,dz\,d\tau .
 \tag{6}
$$
这里只要补齐小 $\tau$ 的尾部即可，大尾部仍由快速衰减处理。

**小 $\tau$ 不能只取最大值。** 用核界 (7) 与 (5) 将 $\|\sigma\|$ 从 $U/R$ 到 $1/2$ 进行二倍分解，含最里面一段。单个物理方向在该段有
$$
 \sum_{\lambda\asymp U}|K_\tau(\sigma)|^2
 \ll U^2\left(\log(2R/U)+(R/U)U^{-1/4}\right),\qquad U\le R/2 .
$$
所以 $U_0\le U\le\epsilon R$ 的二倍段对总平方和贡献至多
$$
 \ll \sum_U^{\rm dyadic}
       \left((U/R)\log(2R/U)+U^{-1/4}\right)
 \ll \epsilon\log(2/\epsilon)+U_0^{-1/4}.
$$

对 $21<\lambda<2U_0$，固定 $U_0$ 后改在全部物理方向上求和。给 $W$ 的支撑和 $\lambda,\omega$ 区间取略大光滑上包络。归一化 $T^{-2}$ 后的方向总数有界。对每个固定非零整数 $h$，由[合并倍数稿](2026-12-29-rays.md)开头的行和推论，带权的 $e(h\sigma)$ 和为 $o(1)$。故 $\|\sigma\|\le b$ 在归一化计数中至多占 $O_{U_0}(b)+o_b(1)$，可先用连续函数上包络再作三角逼近。由 (7)，每个 $Y^2\ll_{U_0} T^{-2}$，而在 $\|\sigma\|>b$ 上 $Y^2\ll_{U_0,b} T^{-4}$。先令 $T\to\infty$，再令 $b\downarrow0$，可去掉这段。最后让 $U_0\to\infty$ 和 $\epsilon\downarrow0$，得到 (6)。


### 为什么交叉项之和趋于零

对 (6) 用 Parseval，再用非负项换序，
$$
 \int_0^\infty\int_0^1 K_\tau(z)^2\,dz\,d\tau
 =2\sum_{g\ge1}\frac1g\int_0^\infty |\widehat w(g\tau)|^2d\tau
 =\zeta(2)\int w^2 .
$$
若先仅保留单个 $g$，同样给出
$$
 \lim\sum Y_g^2=\frac{D_2}{g^2\zeta(2)} .
$$
还能先固定不同 $g,h$，得到 $\sum Y_gY_h\to0$，因为两个不同的整数谐波在 $z$ 积分时正交。要同时处理所有 $g$，仍须控制尾部。每个 $U$ 段由合并倍数稿式 (1) 的单项定义及方向数界有
$$
 \sum_{\lambda\asymp U}Y_g^2
 \ll_A \frac{U}{Rg}(1+gU/R)^{-A}.
$$
在所有二倍段求和得 $O(g^{-2})$，从而可以对单项平方交换极限与求和。由两种平方和的极限相等即得 (2)，不用假设双重交叉和关于 $g,h$ 有一致可和的绝对上界。每个有限 $T$ 的换序由 $\widehat w$ 的快速衰减保证。

## 结果四　真正缺少的抵消估计局限在同一物理方向内

设 $S_{q,p}=\sum_{a,b}Y_{q,p;a,b}$。由[逐方向误差界 (5)](2026-12-29-rays.md)，有
$$
 \sum_{q,p}^* S_{q,p}^2
   =\sum_{q,p}^* C_{q,p}^2+o(1)
   =C_N[W^2,V^2,w^2]\!(\theta)+o(1).
$$
第一步中，误差平方和为 $O(T^{-2}(Z^3+\log T)^2)$。按合并倍数稿的 $j=8$ 上包络，$\sum C_{q,p}\ll T^2/Z^8$，故乘积误差也是 $o(1)$。第二步用每个物理方向至多一项。展开得
$$
 \sum_{q,p}^*\sum_{(a,b)\ne(a',b')}
 Y_{q,p;a,b}\,Y_{q,p;a',b'}
     =-D_2+C_N[W^2,V^2,w^2]\!(\theta)+o(1).
 \tag{7}
$$
内和计有序对，两个向量均既约且匹配同一 $(q,p)$。不同物理方向之间完全不必做相关估计。若没有命中，(7) 的左边必须趋近 $-D_2$。反过来，若在相位 0 无穷多个尺度上能使它超过 $-D_2+\varepsilon$，就有真命中，且因 $C_{q,p}\ge0$，有 $\sum C_{q,p}\ge(\sum C_{q,p}^2)^{1/2}$，也能给出原来的实部下界。

## 下一步

不能把 (2) 的组内抵消外推到 (7) 中的不同既约方向。沿[稀疏尺度反例](2026-12-29-tangents.md)选出的固定相位，(2) 成立，(7) 的左端仍趋于 $-D_2$。接下来可用[频率差恒等式](2026-12-29-ray-lags.md)把交叉项按差向量拆开，检验相位 0 能否排除这种程度的抵消。
