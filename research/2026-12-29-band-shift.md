# 2026-12-29　行列式扭转与精确的对数相位差

## 要验证的命题

基线 `ccb689b`。推导[频带稿](2026-12-29-band.md)的平移公式和式 (5) 第一行。这里直接使用精确系数 $c_{i,j}$，不用小行列式的相位线性化。下文全程固定 $\theta$，估计对 $\theta$ 一致。

## 前提与证据

记 $j=(d,r),\ k=(d',r'),\ b=dr'-rd'$，$e(z)=\exp(2\pi i z)$。$W,V,w_1,w_2,\chi,\Phi$ 与 $R^2=H,\ R^3=N$ 同频带稿。只用 $B_-\le B\le B_+$。写
$$
 a=R/B,\qquad \Lambda=R^3/B^2=Ra^2.
$$
以下 $h$ 是 Fourier 反演变量，不是原始块的整数层。所有平滑函数先固定再取极限。

## 结果一　互相行列式变成互相平移

先用 $\chi(b/B)=\int\Phi(h)e(hb/B)\,dh$。对固定的物理方向和 $h$，在 (3) 形式的两个系数中先对 $r,r'$ 求和。若两个积分变量为 $s,s'$，涉及这两个整数的相位为
$$
 -r(s+hd'/B)+r'(s'+hd/B).
$$
故 Poisson 公式把 $s,s'$ 限制到
$$
        s=n-hd'/B,\qquad s'=n'-hd/B . \tag{1}
$$
两个平移同号，且每边用对方的水平频率。不能把 $d'$ 换成 $d$。接着对 $d,d'$ 作 Poisson 求和并换元 $\xi=d/N,\ \nu=d'/N$。$N^{-2}$ 被 Jacobian 约去。由此得到
$$
 \begin{aligned}
 W^2\sum_{n,m,n',m'}\int_{\mathbb R^3}
 &\Phi(h)\widehat w_1(\xi)\overline{\widehat w_2(\nu)}
 V(t_n-ah\nu)V(t_{n'}-ah\xi)\\
 &\hspace{5mm}\cdot e\big(\mathcal P\big)\,dh\,d\xi\,d\nu ,
 \end{aligned} \tag{2}
$$
其中
$$
 \mathcal P=N\xi\big(f(n-Nh\nu/B)+\theta-m\big)
            -N\nu\big(f(n'-Nh\xi/B)+\theta-m'\big).
$$
固定物理方向后，$t_n=(n-X)/H$。第一步也可直接把两个光滑函数作周期化，再在平移点求值。

**换序与截断。** 严谨地说，在反演前先给 $h,d/N,d'/N$ 各乘一个光滑截断，在绝对值 $\le R^\beta$ 上为 1，在 $\ge2R^\beta$ 上为 0。固定 $0<\beta<\eta/10$。按频带稿的绝对和估计及 Schwartz 衰减，全部方向之和的损失为 $O_A(R^{-A})$，任意固定 $A>0$ 均可。此后 (2) 的被积式也含同样截断。第一步反演后只有有限多个 $n,n'$，第二步是对光滑紧支撑函数求和。$aR^{2\beta}=o(1)$，因而有效的 $t_n,t_{n'}$ 都在 $I=[-0.095,-0.035]$ 内。涉及 $f$ 的自变量均为正。

## 结果二　只保留同一个近似点

每个方向至多有一个整数对 $(n,m)$ 满足
$$
 t_n\in I,\qquad |\rho_{n,m}|\le c_*,\qquad
 \rho_{n,m}=H(f(n)+\theta-m),\qquad c_*=1/1000 . \tag{3}
$$
事实上 $f'(X)=p/q$，在 $I$ 内 $|q(f(n)-f(n'))-p(n-n')|<0.01$，由 $f''(s)=c/s^2$ 直接得到。若两对都满足 (3)，则 $|q(m-m')-p(n-n')|<0.01+2.24c_*<1$，而 $|n-n'|<q$。

为控制 (2) 中其余项，记
$$
 K(t,u)=cH\big(t/(uR)-\ln(1+t/(uR))\big).
$$
抵消掉两边相同的线性平移项后，精确有
$$
 \begin{aligned}
 \mathcal P/R={}&\xi\big(\rho_{n,m}+K(t_n-ah\nu,u)-K(t_n,u)\big)\\
 &-\nu\big(\rho_{n',m'}+K(t_{n'}-ah\xi,u)-K(t_{n'},u)\big).
 \end{aligned}
$$
所以 $\nabla_{\xi,\nu}(\mathcal P/R)=(\rho_{n,m},-\rho_{n',m'})+O(aR^{2\beta})$，二阶及以上的固定阶导数一致有界。若有一个点不满足 (3)，沿较大分量分部积分 $J$ 次，得到
$$
 O_J\left(R^{-J}(1+|\rho_{n,m}|+|\rho_{n',m'}|)^{-J}\right).
$$
这里 $c_*$ 固定，$ah=o(1)$，振幅的导数由可积的 Schwartz 包络控制。对固定 $n,n'$，两个 $\rho$ 随 $m,m'$ 的步长均为 $H$，故 $J>2$ 时后一个因子可一致求和。每个方向的 $n,n'$ 有 $O(H^2)$ 种组合，总方向数 $O(R)$。增大 $J$ 可使总损失为 $O_A(R^{-A})$。于是只剩 $(n,m)=(n',m')$ 且满足 (3) 的项。

## 结果三　保留完整曲率的公式

设 $t=t_n,\ u_n=n/N=u+t/R,\ z=z_{n,m}=R\rho_{n,m}$。对剩下的项，同时代入两个对数。$\alpha$ 的平移项严格相同，得到
$$
 \begin{aligned}
 \mathcal P&=(\xi-\nu)z+
 cN\left[\nu\ln\left(1-\frac{h\xi}{Bu_n}\right)
          -\xi\ln\left(1-\frac{h\nu}{Bu_n}\right)\right]\\
 &=(\xi-\nu)\big[z-\Lambda\,\xi\nu F_B(h,\xi,\nu;u_n)\big], \tag{4}\\
 F_B&=\frac{ch^2}{u_n^2}
 \int_0^1\frac{s\,ds}{(1-sh\xi/(Bu_n))(1-sh\nu/(Bu_n))}.
 \end{aligned}
$$
第二个等号由 $-\ln(1-v)=v\int_0^1(1-sv)^{-1}ds$ 相减得到。这个等号在 $\xi=\nu$ 和有负频率时仍成立。分母在截断内一致远离零。此处没有展开对数。$\alpha$ 仍在 $z$、$X$ 和位置条件中，指定相位的信息没有消失。

记 $\int^\#$ 表示保留结果一中三个截断，令
$$
 \begin{aligned}
 U_{B}(t,u_n,z)=\int^\#
 &\Phi(h)\widehat w_1(\xi)\overline{\widehat w_2(\nu)}
 V(t-ah\nu)V(t-ah\xi)\\
 &\cdot e\big((\xi-\nu)[z-\Lambda\xi\nu F_B]\big)\,dh\,d\xi\,d\nu .
 \end{aligned}
$$
结论为
$$
 S_N(B)=\sum_{q,p}^{*}W^2\sum_{(n,m)\ \mathrm{in}\ (3)}
            U_B(t_n,u_n,z_{n,m})+O_A(R^{-A}). \tag{5}
$$
从这一步起相位差中的三次形状自然出现，系数为 $\Lambda=R^3/B^2$。它解释了 $B=R^{3/2}=Q$ 这个尺度。

## 结果四　频带上端之外的总和

取 $B=B_+=R^{3/2+\epsilon}$，故 $\Lambda=R^{-2\epsilon}$。将 $e((\xi-\nu)z)$ 提出，仅对
$$
 V(t-ah\nu)V(t-ah\xi)e(-\Lambda\xi\nu(\xi-\nu)F_B)
$$
作 Taylor 展开。令 $d_0=R^{-\epsilon}$，以 $d_0 h$ 为变量。$ah=R^{-1/2}d_0h$，$\Lambda h^2=(d_0h)^2$，$h/B=R^{-3/2}d_0 h$。因而在从 0 到 $d_0h$ 的线段上，任意固定阶导数都至多是 $1+|h|+|\xi|+|\nu|$ 的固定次幂，常数与 $R$ 无关。展开到 $J-1$ 阶并用 Schwartz 包络积分，余项为 $O_J(R^{-J\epsilon})$。展开后的多项式项可去掉三个截断，代价为任意次幂小。

由 $\chi$ 在 0 附近恒为 1，$\int h^j\Phi(h)\,dh=0$ 对所有整数 $j\ge1$ 成立。只剩常数项，它由 Fourier 反演给出
$$
 V(t)^2 w_1(z)\overline{w_2(z)}=V(t)^2w(z)^2 .
$$
支撑内的真命中均满足 (3)，故 (5) 右端求和得到 $C_N^{[2]}$。每方向至多一项，$J$ 可以选得足够大。特别地，权重 $1-\chi(\det/B_+)$ 的总和为 $O_A(R^{-A})$。这里是光滑权重下的相消，未估计硬切尾部的绝对值。

## 下一步

当 $B$ 接近 $Q$ 时，$\Lambda$ 为常数量级，上端 Taylor 余项不再趋于零。应直接使用 (4) 与 (5)。另一端 $\Lambda\to\infty$ 的分析见[下端极限稿](2026-12-29-band-limit.md)。
