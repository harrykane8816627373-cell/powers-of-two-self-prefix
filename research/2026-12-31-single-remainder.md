# 2026-12-31　双端整数余量与两个格距的联合估计

## 要验证的命题

基线 `d62a4b9`。在[整数余量稿](2026-12-31-cell-modulus.md)保留正核所需的实数精度，把[频率直线的格和稿](2026-12-31-affine-geometry.md)中按行列式大小分区的办法用于真实余量的陪集。旧的格和结论依赖另一相位，下面重新计算判别式。

## 前提与证据

沿用整数余量稿的全部符号、支撑和相位 0 子列，特别是 $u=d/N,\ \theta=\{d\alpha\},\ R=\sqrt N,\ F=(10^\theta-1)^{-1}$。$r$ 由旧稿式 (1) 精确给出，最近整数记为 $m$。这里只变动两项参数
$$
                 N^{-1/6}\le\omega\le1/4,\qquad 1\le M\le N^{1/12}.
$$
与旧稿相同，令
$$
 \mathcal C(M)=N^{-1}\sum_d a_d\varphi((\xi-m)/\omega)
               \mathbf1_{M\mid r}\psi((\{E\}-sJ)/u).
$$
此处 $\psi$ 的支撑为 $(-1/128,1/128)$ 内的紧集，有别于[单端除数交换稿](2026-12-31-single-switch.md)。

## 结果一　模数和公共残差宽度可以同时变化

部分结果证明稿为
$$
 \boxed{\ \mathcal C(M)=\frac{\omega}{M}
          \left(\int uU(u,\theta)\,du\,d\theta\right)
            \int\chi\int\varphi\int\psi+O(MN^{-1/6}) .\ }            \tag{1}
$$
当 $M^2=o(\omega N^{1/6})$ 时得到相对渐近。举例，$\omega=N^{-1/100}$ 时可取所有 $M\le N^{3/40}$，相对误差 $O(N^{-1/150})$。这改进了旧稿的 $N^{1/40}$。也可取 $\omega=C M^2N^{-1/6}\le1/4$，固定 $C$ 充分大便给出正下界。靠近参数矩形的其他边角时，误差可以大于主项。

### 1.1 频率与格距

按旧稿第 2.1 节展开。最近整数仍唯一，$h=0$ 时由[二维格稿式 (3)](2026-12-31-residual-lattice.md)得主项和 $O(N^{-1/6}/M)$，因为 $\omega N^{1/3}\ge N^{1/6}$。令 $B=N^{1/1000}$。$h\ne0$ 时先固定 $d,p$ 模 $M$ 的两个余数 $a_0,b_0$，记
$$
 H=h/M,\qquad \nu\in\mathbb Z-ha_0/M,\qquad
 K=k+hb_0/M+\nu\alpha,\quad k\in\mathbb Z,\quad P=|K|+|H|.
$$
可截到 $|H|\le B,\ |\nu|\le B/\omega,\ |K|\le4B$，尾任意次小。$\chi(s)$ 和 $\xi$ 的替换总代价仍为 $O(B/N)$，因 $|hd/M+\nu|\ll NB$。由旧稿式 (5)，置 $a=K/P,\ b=H/P$，去掉线性与常数项后相位是 $NP\,\widetilde\Phi$，其中
$$
 \begin{split}
 \Phi&=u[(a+b\theta)F-bc\ln(uF)],\\
 \widetilde\Phi&=\Phi-\nu c\ln(uF)/(NP).
 \end{split}
$$
格是 $(\Lambda+\gamma_0)/T$，$T=R/M$，$\Lambda$ 如二维格稿，原格与对偶格间距都有一致下界。陪集内用 $T^{-2}$ 归一化。在频率直线的格和稿中换入相位参数 $NP$，相应有
$$
 B_0=NP/T^2=M^2 P\ge1,\qquad
 \mathcal R=\frac{NP/T}{B_0^2}=\frac{R}{M^3P}\le T.
$$
因 $1/M\le P\le5B$，$\mathcal R\gg N^{1/4}/B$。$\widetilde\Phi-\Phi$ 的各固定阶导数为 $O(BM/(N\omega))=o(\mathcal R^{-1/3})$。

### 1.2 这个相位的判别式

对方向 $w=(w_1,w_2)$ 取固定环 $1/2\le |w|\le3$，有
$$
 \nabla^2(\partial_w\Phi)=
  \begin{pmatrix} A w_1&C w_2\\ C w_2&C w_1+D w_2\end{pmatrix},
 \quad A=bc/u^2,\quad
 C=F''\left(a+b\left(\theta-\frac{3c}{1+2F}\right)\right),
 \quad D=u C'.
$$
矩阵范数一致远离零。若 $C\ne0$，矩阵全零会使两个方向坐标都为零。若 $C=0$，则 $b\ne0$ 且 $C'\ne0$，因为 $1-6F(1+F)/(1+2F)^2$ 在此处严格负。此时 $A,D$ 均非零。再用紧性，包括 $b=0$ 的极限。

把行列式记为 $G(z,w)$，$z=(u,\theta)$，关于 $w$ 的判别式为 $\Delta=A^2D^2+4AC^3$。需要
$$
                      \int|\Delta|^{-1/2}\,dz\ll |b|^{-1/2}.         \tag{2}
$$
$|b|$ 足够小时，$|C|\gg1$，$|\Delta|\asymp|b|$。余下有 $|b|\gg1$。写
$$
  x=F,\quad t=(a/b+\theta)/c,\quad g=x(1+x),\quad
  f=g((1+2x)t-3),\quad \partial=\partial_t-g\partial_x .
$$
沿 $\theta$ 求导为 $\partial/c$，于是 $C=b f/c,\ C'=b\partial f/c^2$，
$$
 \Delta=\frac{b^4g^2}{c^2u^2}P_0(x,t),\qquad
 P_0=(4(1+2x)-(1+6g)t)^2+4g((1+2x)t-3)^3.
$$
关键是 $P_0$ 与 $\partial P_0$ 没有公共零点在 $50/13\le x\le4$。按 $t$ 消元的结式为
$$
 \begin{split}
 -64x^2(x+1)^2(2x+1)^2(2x^2+2x-1)^3
 \big(&3888x^8+15552x^7+22464x^6+12960x^5\\
      &+1248x^4-960x^3-32x^2+16x+1\big).
 \end{split}
$$
括号内在此区间严格正。可用下列精确多项式运算复算，或直接展开两个三次式的 Sylvester 行列式。

```python
import sympy as s
x, t = s.symbols("x t")
g = x*(1+x)
f = g*((1+2*x)*t-3)
def deriv(p):
    return s.diff(p, t)-g*s.diff(p, x)
p = s.cancel((deriv(f)**2+4*f**3)/g**2)
print(s.factor(s.resultant(p, deriv(p), t)))
```

由紧性，$|P_0|$ 足够小时沿 $\theta$ 的导数绝对值一致有正下界。把固定参数紧集与 $\theta$ 区间的积覆盖为有限个小盒，分别用直接估计或在 $\theta$ 上单调换元即得 (2)。由频率直线的格和稿第 1 节的二次型角度估计，忽略零测切片后
$$
             \operatorname{vol}_{z,w}\{|G|\le h\}
                       \ll |b|^{-1/2}h .                           \tag{3}
$$

### 1.3 两个格距的代入

对固定光滑振幅的归一化陪集和 $S$，把格平移平均到 $J_*=\mathcal R^{1/3}$，再用 Cauchy。按 $l\le|\lambda|<2l,\ \lambda\in\Lambda$ 分段，令 $w=\lambda/l$，$\mu=NP l/T=B_0^2\mathcal R l$。差分后除以 $\mu$ 的相位 Hessian 与上节矩阵相差 $O(l/T+BM/(N\omega))=o(1/l)$。线性项只给常数。对偶频率在梯度空间间距 $\gg1/(B_0l)$。

为明确移用的是[两格距计数的证明](2026-12-31-affine-geometry.md)第 2 节，列出两部分。记 $C_\lambda$ 为一次平移相关，仍按 $T^{-2}$ 归一化。

* 当 $|G|\le1/l$，取边长小常数乘 $1/(B_0 l)$ 的位置格，方向点配半径小常数乘 $1/l$ 的盘。由 (3) 共有 $O(|b|^{-1/2}(B_0l)^2 l)$ 对。矩阵范数下界给一坐标换元，每对经对偶求和贡献 $\ll1/(B_0l\sqrt\mu)$。
* 当 $h<|G|\le2h,\ h\ge1/l$，位置格边长改为小常数乘 $h$，共有 $O(|b|^{-1/2}l^2/h)$ 对。梯度像落入边长 $O(h),O(h^2)$ 的矩形，Jacobian 模长 $\gg h$，每对贡献 $\ll(1+B_0lh)(1+B_0lh^2)/(\mu h)$。$l$ 有界可全部用前一项的单坐标估计。

以上均在稍大紧集上用光滑振幅的积分界，先对完整积分取梯度衰减上界再分位置格。按 $h$ 分二倍档相加并除以 $l^2$ 得
$$
 l^{-2}\sum_{l\le|\lambda|<2l}|C_\lambda|
  \ll |b|^{-1/2}\big((\mathcal R l)^{-1/2}+l/\mathcal R\big).
$$
乘 $(l/J_*)^2$ 求和，加对角项 $O(J_*^{-2})$ 再开方，得到
$$
   |S|\ll |b|^{-1/4}\mathcal R^{-1/3}
              =M N^{-1/6} P^{7/12}|H|^{-1/4}.                      \tag{4}
$$

### 1.4 不在截断点损失幂次

这里保留 $\widehat\chi(K+H\theta)$ 在振幅中。与 $u\widehat\psi(Hu)$ 一起，对每个固定阶导数，乘积均为 $O_D((1+|K|+|H|)^{-D})$。这是因为 $u$ 远离零且 $|K|\le|K+H\theta|+O(|H|)$，导数引入的 $H$ 幂可从快速衰减取回。故 (4) 对 $k$ 的求和含 $P^{7/12}$ 后仍给 $H$ 的任意次衰减，对平移一致。再用
$$
 \sum_{\nu\in\mathbb Z-ha_0/M}\omega|\widehat\varphi(\omega\nu)|\ll1,
 \qquad
 \frac1M\sum_{h\ne0}|h/M|^{-1/4}(1+|h/M|)^{-3}\ll1 .
$$
每个陪集在原 $1/N$ 归一化下要乘 $T^2/N=1/M^2$，共有 $M^2$ 个。合并 $h=0$ 及替换误差即得 (1)。

## 下一步

(1) 没有说明余量为零。取 $\varphi$ 支撑于 $(1/2,1)$ 时，正质量仍全部来自 $r\asymp N\omega$ 的非零倍数。即便选择允许正下界的最小量级 $\omega=C M^2 N^{-1/6}$，$N\omega/M=C M N^{5/6}$ 仍很大。不同模数的记录不能按存在性合并。下一步须在同一记录上筛掉非零倍数，或直接研究只要求单端命中的[大模数平均](2026-12-31-single-switch.md)。
