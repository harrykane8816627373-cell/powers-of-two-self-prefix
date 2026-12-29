# 2026-12-29　排除互相行列式为小整数的非平行对

## 要验证的命题

基线 `09122e3`。在[频率差稿式 (3)](2026-12-29-ray-lags.md)中，平行对已经去掉。这里研究剩下的整数 $b=\det(j,k)\ne0$。它与限定驻点的 $D_j=dp-rq$ 是两个不同的行列式。

**部分结果，待独立核验。** 存在绝对常数 $\kappa>0$，使
$$
 \sum_{1\le |b|\le R^\kappa}
 \left|\sum_{q,p}^{*}
 \sum_{\substack{j,k\in\mathcal B\\ \det(j,k)=b}}
 m(j-k)c_j\overline{c_k}\right|=o(1) .
 \tag{1}
$$
此处对 $\theta$ 一致，含 $\theta=0$。从而要在[频率差稿](2026-12-29-ray-lags.md)的充分条件中控制的只有 $|\det(j,k)|>R^\kappa$ 的非平行对。没有证明这些剩余项的实部下界。

## 前提与证据

沿用频率差稿的 $R=T^2,\ H=R^2,\ N=R^3,\ v_j=d/H,\ D_j=dp-rq$、集合 $\mathcal A,\mathcal B$ 和差向量权重 $m$。以下取 $Y=R^\xi$，$\xi>0$ 最后充分小，临时允许 $1\le|b|\le Y^{1/10}$。本篇的 $Y$ 仅为截断参数。常数 $C$ 可增大，但始终绝对且不依赖 $\xi$。核心估计是对一个物理方向内部的求和，不需要假设不同物理方向独立。

## 结果一　先压到三个长度都大的情形

固定物理方向。基 $(q,p),(A,B)$ 满足 $Ap-Bq=1,\ 0\le A<q$。若 $j=n(q,p)+E(A,B)$，则 $D_j=E,\ v_j=x(n+EA/q)$。这组基的行列式为 $-1$。在 $j,k\in\mathcal A$，$|v_j|\asymp U,\ |v_k|\asymp V_0$，$U\le V_0$ 的二倍段，固定 $b\ne0$ 的有序对数至多
$$
                    O(U V_0\,\tau_0(|b|)), \tag{2}
$$
其中 $\tau_0$ 是约数个数。事实上 $g=\gcd(j)$ 必须整除 $b$，$j/g$ 有 $O((U/g)^2)$ 种选择。固定它后，$k$ 在一条步长 $j/g$ 的整数直线上，故至多 $O(1+V_0 g/U)$ 项。若 $U/g$ 太小，因 $|D_j|/g\ge1$ 根本没有选择。交换两向量得到另一种长度顺序。

由频率差稿的单项界及物理方向数 $O(R)$，每段总绝对值至多
$$
 \ll_A \tau_0(|b|)\frac{\sqrt{U V_0}}R
                 (1+U/R)^{-A}(1+V_0/R)^{-A}.
$$
因此可对 $|v_j|,|v_k|$ 各自施加光滑截断，在 $[R/Y,RY]$ 等于 1，在 $[R/(2Y),2RY]$ 外为 0。损失至多 $O(\tau_0(|b|)Y^{-1/2})$。这里的求和是二倍段的几何级数。

令 $\ell=j-k$。只需考虑 $\ell\in\mathcal A$。还可以要求 $|v_\ell|\ge R/Y^4$，使用在 $|v_\ell|\ge2R/Y^4$ 等于 1 的光滑截断。若 $|v_\ell|\asymp U_0<2R/Y^4$，则 $|v_k|\asymp|v_j|$。把 (2) 用于 $(\ell,k)$，每段代价至多 $O(\tau_0(|b|)U_0/R)$，总损失 $O(\tau_0(|b|)Y^{-4}\log(2Y))$。因为 $\gcd(\ell)\mid b$，保留部分自动有 $\lambda_\ell\ge R/Y^{4.1}>2L$，故 $m(\ell)=1$。以上损失对 $|b|\le Y^{1/10}$ 求和仍为 $o(1)$，甚至用 $\tau_0(n)\le n$ 就够。

可只处理 $v_\ell>0$，另一半交换 $j,k$ 后取共轭并将 $b$ 变号。写 $\ell=g(a,b_0)$，其中 $g>0,\ (a,b_0)=1$，令 $\lambda=a/H,\ E=ap-b_0q>0,\ \omega_0=E/\lambda$。下文 $\lambda,E$ 均在常数倍的 $[R/Y^5,RY]$ 中。


## 结果二　相位差的一次项完全消去

在上述范围每个 $c_j$ 可以只取首项。令 $z=(v,D)$，$\omega=D/v$，定义
$$
 X_\omega=\frac{X}{1+\omega u/(cxR)},\qquad
 F_0(\omega)=H\big(c(1-\ln X_\omega)+\theta\big),\qquad
 \Psi(z)=vF_0(\omega).
$$
按[临界窗稿](2026-12-29-tangent-critical.md)，对正负频率统一写为
$$
 c_j=
 \frac{W}{R}\widehat w(v_j/R)
 \frac{(X_{\omega_j}/N)V((X_{\omega_j}-X)/H)}
      {\sqrt{c|v_j|}}\,
 e\big(\Psi(v_j,D_j)+\operatorname{sgn}(v_j)/8\big)
 +O\big(R^{-1}|v_j|^{-3/2}\big).
 \tag{3}
$$
这次可以丢掉第二项，因为已经有 (2) 的稀疏计数。乘积展开带来的误差对每个 $b$ 至多 $O(\tau_0(|b|)Y^C/R)$，直接用上述二倍段估计并多乘 $O(Y/R)$ 即得。

令 $b_1=b/g$，则 $\det((a,b_0),k)=b_1$。由行列式恒等式
$$
 D_k-\omega_0 v_k=D_j-\omega_0 v_j=-xb_1/\lambda .
 \tag{4}
$$
所以 $\omega_j,\omega_k$ 与 $\omega_0$ 相差 $O(Y^C/R^2)$。只要两首项的乘积不为零，三者都在 $(0.015,0.046)$ 的内部，离边界有固定距离。可以把这个范围的指示函数换成光滑截断，在 $[0.016,0.044]$ 上取 1，支撑略向外扩大。反过来，以 $\omega_0$ 限定差向量后，非零的两首项也自动满足原来的角度与长度条件。这样延零不产生边界误差。

虽然 $F_0$ 含很大的常数和一次项，但
$$
 F_0''(\omega)=-cH\left(\frac{u/(cxR)}{1+\omega u/(cxR)}\right)^2=O(1).
$$
分别在 $\omega_0$ 处展开两个相位，式 (4) 使两个一次项相同。无论 $v_j,v_k$ 各自取哪个符号，都有
$$
 \Psi(v_j,D_j)-\Psi(v_k,D_k)
 =g\lambda F_0(\omega_0)+
 O\left(\frac{b_1^2}{\lambda^2}
       \left(\frac1{|v_j|}+\frac1{|v_k|}\right)\right)
 =g\sigma+O(Y^C/R^3),
 \tag{5}
$$
其中 $\sigma=ca(1-\ln X_{\omega_0})+a\theta$。不在穿过 $v=0$ 的线段上作 Taylor 展开。由 (2) 对误差绝对求和可行。相位中的 $\operatorname{sgn}(v)/8$ 仍留在振幅里。

## 结果三　用一个模逆列出所有配对

设 $(a,b_0)=n(q,p)+E(A,B)$，$k=m_0(q,p)+F(A,B)$。则
$$
 E m_0-nF=b_1,\qquad (n,E)=1 .
$$
令 $\beta=\bar n/E$，$\bar n$ 为 $n$ 模 $E$ 的逆。所有解用整数 $s$ 写为
$$
 F/E=s-b_1\beta,\quad
 v_k=\lambda(s-b_1\beta)+xb_1/E,\quad
 v_j=v_k+g\lambda,\quad D_k=F,\quad D_j=F+gE.
 \tag{6}
$$
这里只对差向量作一次约分，$j,k$ 不要求各自既约。

固定 $g,b_1$ 后，把 (3) 两个首项的振幅、符号因子和光滑截断相乘，再对 $s$ 求和。提出 $R^{-3}$，得到一个关于 $n/R,E/R,\beta$ 的光滑权重 $P_0$，对 $\beta$ 为 1 周期，因为平移 $\beta$ 可将 $s$ 平移整数 $b_1$。固定三阶以内的导数均为 $O(Y^C)$。具体地，$|n|,E\ll RY$，$\lambda/R$ 与 $E/R$ 下界为常数乘 $Y^{-5}$，$|v_j|/R,|v_k|/R\gg Y^{-1}$。$\beta\in[0,1]$ 时只有 $O(Y^C)$ 个 $s$。涉及切点的差值用
$$
 (X_\omega-X)/H=-\omega u^2/(cx+\omega u/R)
$$
求导，避免无端引入 $R$。所以只需在单个物理方向内估计
$$
 \sum_E\sum_{(n,E)=1}
   P_0(n/R,E/R,\bar n/E)\,e(g\sigma).
 \tag{7}
$$
所求为 $O(R^{2-\epsilon_0}Y^C)$，对某个绝对 $\epsilon_0>0$。


### 一次差分就够的原因

对 $P_0$ 的最后一变量展开 Fourier 级数。系数以及关于 $n/R$ 的一阶导数至多 $O(Y^C/(1+h^2))$。丢弃 $|h|>R^{0.02}$ 的损失是 $O(R^{1.98}Y^C)$。按行分部求和，剩下对任意子区间的和
$$
 \sum_{(n,E)=1} e(g\sigma)\, e(h\bar n/E).
$$
可以把区间限制在 $\lambda/R\gg Y^{-5}$ 且 $\lambda/R\ll Y$，并保留 $\omega_0$ 的固定范围，因固定 $E$ 时这些都是区间限制。由[平方和稿式 (3)](2026-12-29-ray-moments.md)，
$$
              R^{-1}Y^{-C}\ll |(g\sigma)''|\ll R^{-1}Y^C.
$$

* $h=0$ 时，用平方和稿式 (4) 的逐行证明，按 $\lambda$ 分二倍段。它估计的是各行绝对值之和，也适用于每行任意子区间，得到 $O(R^{3/2}Y^C\log^2(2R))$。
* $0<|h|\le R^{0.02}$ 时，把 $E$ 的所有指数至少为 2 的素数幂的乘积记作 $b_2$。丢掉 $b_2>R^{0.04}$ 的行，损失 $O(R^{1.98}Y^C)$，见[计数稿第 6 节](2026-12-29-tangent-law.md)的倍数计数。

对余下的行做一步 van der Corput 差分，取 $1\le s\le R^{0.02}$。实相位差的导数至多 $O(sY^C/R)$，故移除它只需 $O(R^{0.02}Y^C)$ 的变差代价。模相位变成
$$
           h\big((n+s)^{-1}-n^{-1}\big)\pmod E .
$$
对 $p\mid E/b_2$ 且 $p\nmid hs$，即使加入任意线性项也有简单极点。由[素数模有理函数 Weil 界](https://terrytao.wordpress.com/2013/06/22/bounding-short-exponential-sums-on-smooth-moduli-via-weyl-differencing/)和中国剩余定理，任意线性扭转的完整和至多
$$
 E^{1/2+o(1)}(b_2 |hs|)^{1/2}\ll R^{0.54+o(1)}Y^C .
$$
完成求和的额外代价至多 $O((1+RY/E)\log(2E))$。包括实相位变差以后，每个移位的相关和为 $O(R^{0.56+o(1)}Y^C)$。用 $O(RY)$ 作行长上界，即使子区间很短也有
$$
 |\text{行和}|^2\ll Y^C\left(R^2/R^{0.02}+R^{1.56+o(1)}\right).
$$
对行、谐波及已丢弃部分求和，(7) 为 $O(R^{2-1/200}Y^C)$。这里仅需实相位的二阶导数。没有假定模逆与实相位互相独立。

### 汇总

乘回 $R^{-3}$ 和 $O(R)$ 个物理方向。$b$ 及 $g\mid b$ 的选择数由 $Y$ 的固定次幂吸收。因此 (1) 的左边至多
$$
 O(Y^{-3/10}+R^{-1/200} Y^C)
$$
其中已放宽各处指数。取 $\xi>0$ 足够小，使 $\xi C<1/200$ 且所有支撑分离条件成立，再取 $\kappa=\xi/10$。不主张优化这个指数。

## 下一步

[频率差稿](2026-12-29-ray-lags.md)式 (4) 中可把 $\mathcal J_N$ 换成只含 $|\det(j,k)|>R^\kappa$ 的部分。第一处无法继续的推断是把 (5) 及 (7) 逐个行列式的节省推到所有 $b$。典型长度为 $R$ 时，(5) 的相位误差已有 $b^2/R^3$ 量级，且 (6) 的模逆频率含因子 $b_1$。可研究同时对 $b_1$ 求和时 $s-b_1\bar n/E$ 的算术级数，保留未线性化的相位差。即使这样，若只得到对全部 $\theta$ 一致的严格正余量，仍需面对[稀疏尺度反例](2026-12-29-tangents.md)。
