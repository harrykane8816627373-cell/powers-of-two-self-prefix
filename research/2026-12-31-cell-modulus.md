# 2026-12-31　相位零的整数余量与增长模数下的分布

## 要验证的命题

基线 `dfb0108`。在保留真实标签绝对位置时，能否先证明正核所需的一部分整数条件，然后把模数增大到完整的差 $d$？以下给出一个固定相位 0 的部分结果证明稿。实数条件保留正核内部的精度，整数条件可以同时对**任一指定的** $1\le M\le N^{1/40}$ 作一致渐近估计。这里的同时指误差常数一致，每个模数可以有不同的记录。

**局限也在结论之内。** 所得主项可全部来自非零的整数余量。本稿没有证明零余量出现，不能由此断定[联合矩阵稿式 (1)](2026-12-31-cell-joint.md)成立。

## 前提与证据

沿用[二维格稿](2026-12-31-residual-lattice.md)固定相位的子列和非负光滑窗。$N=2^j,\ R=\sqrt N,\ c=1/\ln10,\ \alpha=\log_{10}2,\ F(\theta)=(10^\theta-1)^{-1}$。对整数差 $d$ 写
$$
 \begin{gathered}
 u=d/N,\qquad p=\lfloor d\alpha\rfloor,\quad \theta=d\alpha-p,
 \qquad x=d F(\theta),\quad n=\lfloor x\rfloor,\quad l=n+d,\quad t=\{x\},\\
 \ell_n=c\ln(1+1/n),\quad
 s=\frac{c\ln(l/n)-\theta}{\ell_n-\ell_l},\qquad
 \xi=f(n)-s\ell_n,\qquad a_d=U(u,\theta)\chi(s).
 \end{gathered}
$$
只在 $U$ 的原开矩形内重建，$1/4<u<13/50,\ 5/4<10^\theta<63/50$，$\chi$ 紧支撑于 $(1/3,2/3)$。下文用 $s=t+O(1/N)$ 及
$\xi=\alpha(x-t)-c\ln x+O(N^{-2})$。后一误差由在 $[n,n+1]$ 上线性插值 $\ln x$ 再换 $s$ 得到。

## 结果一　把绝对位置拆为实数与整数

记 $m$ 为 $\xi$ 最近整数，$z=N(\xi-m)$。定义
$$
 E=c\big((n-j)\ln(l/N)-(l-j)\ln(n/N)\big),\quad
 J=(l-j)\ell_n-(n-j)\ell_l,\quad
 r=(n-j)p+\lfloor E\rfloor-dm.
$$
在相位 0 精确有
$$
             uz=d(\xi-m)=r+\{E\}-sJ .                              \tag{1}
$$
事实上 $f(n)=(n-j)\alpha-c\ln(n/N)$，再用 $d\alpha=p+\theta$ 展开即可。这里 $J=c(l/n-n/l)+O((1+j)/N)$。因 $l/n=10^\theta+O(1/N)$，充分大时 $0.195<J<0.203$。若 $A_{32N}(z/N)>0$，则 $|z|<1/64$，从而
$$
        3/50<uz+sJ<7/50,\qquad
        r=0,\quad 3/50<\{E\}<7/50 .                                \tag{2}
$$
下端用 $0.195/3-0.26/64>0.06$，上端用 $2\cdot0.203/3+0.26/64<0.14$。反过来，若 $r=0$ 且 $|\{E\}-sJ|<u/128$，则 $|z|<1/128$，从 $\pi/4<1$ 可知核严格为正。$m$ 取最近整数时 $|r|<d$，因此 $r=0$ 等价于
$$
               \lfloor E\rfloor+(n-j)p\equiv0\pmod d .
$$
只用小模数时必须保留 $-dm$，除非模数整除 $d$。公共相位若减去 $b$，则 (1) 右端还要减去 $db$，而最近整数也可能改变。这条等式利用了原乘数恰为 1。

## 结果二　增长模数与保留实数精度的局部计数

取 $\omega=N^{-1/100}$。设 $\varphi,\psi$ 为固定非负非零光滑函数，分别紧支撑在 $(-1,1)$ 和 $(-1/128,1/128)$。对 $1\le M\le N^{1/40}$ 的整数，定义
$$
  \mathcal C(M)=\frac1N\sum_d a_d\,\varphi((\xi-m)/\omega)
          \mathbf1_{M\mid r}\,\psi((\{E\}-sJ)/u).
$$
则沿所选子列
$$
 \boxed{\quad
     \mathcal C(M)=\frac{\omega}{M}
       \left(\int uU(u,\theta)\,du\,d\theta\right)
       \int\chi\int\varphi\int\psi+O(N^{-3/80}) .\quad}              \tag{3}
$$
$\omega/M\ge N^{-7/200}$，故误差为相对小量。未在 $M$ 上取平均。取 $\varphi$ 支撑于 $(1/2,1)$ 时，得到 $\gg N\omega/M$ 个不同的真实差，同时
$$
    \omega/2<\xi-m<\omega,\quad M\mid r,\quad
    |\{E\}-sJ|<u/128,\quad r\asymp N\omega .
$$
这批差的两端均不命中，因为各自距最近整数远大于 $\ell_n,\ell_l$。式 (3) 对包含原点的窗也成立，但不迫使其中任何一个 $r$ 等于零。

### 2.1 Fourier 展开与同一对整数的陪集

由 (1) 及 $0.065<sJ<0.136$，对充分大层，求和的两个测试因子可精确地写为
$$
 \sum_{m'\in\mathbb Z}\varphi((\xi-m')/\omega)
       \sum_{b\in\mathbb Z}\psi((d(\xi-m')-Mb)/u).
$$
外层至多留下最近整数。内层非零时必有 $r=Mb$，因为 $-0.136<\{E\}-sJ<0.935$，误差半径小于 $0.003$。采用 $\widehat f(v)=\int f(t)e(-vt)\,dt$。先对 $b$ 展开。$h=0$ 项为
$$
      \frac{\widehat\psi(0)}M\frac1N
        \sum_d u a_d\sum_{m'}\varphi((\xi-m')/\omega).
$$
再展开外层，用二维格稿式 (3)，把 $U$ 换成 $uU$，得 (3) 主项加 $O(N^{-1/6}/M)$。所用系数绝对和有界，频率超过 $N^{1/3}$ 的尾部快速衰减。

对 $h\ne0$，先按 $d\equiv a,\ p\equiv b_0\pmod M$ 分开。连同 $m'$ 的因子，展开为
$$
 \frac uM\widehat\psi(hu/M)
   \sum_{\nu\in\mathbb Z-ha/M}
      \omega\widehat\varphi(\omega\nu)\,
              e\big((hd/M+\nu)\xi\big).                             \tag{4}
$$
确实 $\sum_{m'}\varphi((\xi-m')/\omega)e(-ha m'/M)$ 对 $\xi$ 平移 1 的乘子为 $e(-ha/M)$。在本陪集上总频率为整数。两个外系数的绝对和一致有界，$u$ 在固定紧区间内，第一系数的任意固定阶 $u$ 导数仍可按 $M^{-1}(1+|h|/M)^{-D}$ 控制。取
$$
             B=N^{1/400},\quad |h|\le MB,\quad |\nu|\le B/\omega .
$$
截断尾任意次小。令 $H=h/M$，原相位在模 1 意义下为
$$
 (hb_0/M+\nu\alpha)(x-t)
   + H\big((x-t-j)\theta-dc\ln(x/N)\big)
   -\nu c\ln x-hjb_0/M+ O(B/N).
$$
这里 $d[\alpha n-c\ln x]=(n-j)p+(n-j)\theta-dc\ln(x/N)$，再按 $p$ 的余数取模。用 $\chi(t)$ 替代 $\chi(s)$，连同相位替换，归一化总代价 $O(B/N)$。

将 $\chi(t)e(-(hb_0/M+\nu\alpha+H\theta)t)$ 作周期展开，整数频率 $k$ 的系数为 $\widehat\chi(K+H\theta)$，$K=k+hb_0/M+\nu\alpha$。可限 $|K|\le 4B$，其余快速衰减，因 $\theta$ 范围固定且 $|H|\le B$。对保留的 $O(B)$ 个 $k$，再把该系数写回积分，变量为 $\tau$。这样额外相位 $-H\theta\tau$ 为线性，不会在求导时损失 $B$。

记 $P=|K|+|H|$，$1/M\le P\le5B$。去掉线性及常数项后，剩余相位为
$$
     NP\,\Phi(u,\theta)-\nu c\ln(u F(\theta)),\qquad
 \Phi=u\left[(a_1+b_1\theta)F(\theta)-b_1 c\ln(u F(\theta))\right],
       \quad (a_1,b_1)=(K,H)/P .                                   \tag{5}
$$
只需对每个陪集证明归一化格和 $\ll N^{-1/25}$。因为各陪集的归一化代价为 $1/M^2$，$M^2$ 种选择恰抵消，最后乘 $O(B)$ 即得 $N^{-1/25+1/400}=N^{-3/80}$。

### 2.2 一个统一非退化的方向

写 $D=R/M$。固定 $d,p$ 的两个余数后，$(u,\theta)$ 是格
$\Lambda=\{(v/R,R(v\alpha-w)):v,w\in\mathbb Z\}$ 的平移再除以 $D$。支撑使 $\theta\in(0,1)$，故每个 $d$ 恰用到正确的 $p$。二维格稿第 1 节给出原格、对偶格最短长度的正下界和有界基。以下和用 $D^{-2}$ 归一化。

置 $\delta=N^{-1/25}$，$J_0=\lfloor N^{2/25}\rfloor$。设
$$
 B_1(\theta)=(a_1+b_1\theta)F-b_1 c\ln F,\qquad
 C=B_1''=F''(a_1+b_1 V(\theta)),\quad
 V=\theta-\frac{3c}{1+2F}.
$$
这里 $F'=-F(1+F)/c$，$B_1'=(a_1+b_1\theta)F'+b_1(1+2F)$。在 $F\in(50/13,4)$ 附近，
$$
                  V'=1-\frac{6F(1+F)}{(1+2F)^2}
$$
严格负且远离零。$|a_1|+|b_1|=1$，故 $|C|\le 2\delta$ 限于长 $O(\delta)$ 的区间，若 $|b_1|$ 很小则为空。该窄带内格点的归一化贡献 $O(\delta+1/D)$。

对方向 $v=(v_1,v_2)$，
$$
 \nabla^2(\partial_v\Phi)=
   \begin{pmatrix}
      b_1 c v_1/u^2&C v_2\\
      C v_2&C v_1+u B_1'''v_2
   \end{pmatrix}.
$$
其行列式作为方向的二次型，$v_2^2$ 系数恰为 $-C^2$。若 $|C|\ge\delta$，在一组有界格基的第一、第二向量和两者之和中，必有一个方向使行列式模长 $\gg\delta^2$。否则用极化再用基逆矩阵的一致界，还原不出该系数。

用边长 $\epsilon_0\delta^2$ 的方格作光滑单位分割，$\epsilon_0$ 充分小且固定。无 $|C|\ge\delta$ 点的方格并入窄带。其余 $O(\delta^{-4})$ 片各自选定上述一个方向，片内及稍大邻域的矩阵距参考点矩阵小于其最小奇异值的四分之一。这来自导数有界及最小奇异值 $\gg\delta^2$。将 (5) 中的 $-\nu c\ln(uF)/(NP)$ 并入 $\Phi$ 得 $\widetilde\Phi$，任意固定阶导数损失 $O(BM/(N\omega))=o(\delta^2)$。

### 2.3 片内格差分与对偶计数

在一片上令 $S$ 为归一化和，振幅的 $i$ 阶导数 $\ll_i\delta^{-2i}$。沿上节选好的格向量 $v$ 作 $J_0$ 步平移平均并用 Cauchy。由于 $J_0/D=o(\delta^2)$，外部点数及对角点数均为 $O(D^2\delta^4)$。故
$$
     |S|^2\ll \delta^8/J_0+
             (\delta^4/J_0)\sum_{a=1}^{J_0}|C_a|,                   \tag{6}
$$
$C_a$ 为平移 $av/D$ 后乘原函数共轭的和，亦按 $D^{-2}$ 归一化。线性项的差为常数。设 $z=(u,\theta)$，
$$
   \lambda=NP a/D,\quad
   G(z)=\frac{\widetilde\Phi(z+av/D)-\widetilde\Phi(z)}{a/D}.
$$
$G$ 的 Hessian 与 $\partial_v\Phi$ 的 Hessian 在片内相差 $o(\delta^2)$。因而 $\nabla G$ 在稍大凸片单射，绝对 Jacobian $\gg\delta^2$。具体地，沿两点的线段积分 Hessian，用它和固定参考矩阵的算子范数差小于后者最小奇异值的一半。两奇异值分别至少保留一半，故行列式也保留固定比例。

Poisson 求和后平移只给出模一因子。每个对偶积分的相位为 $\lambda(G(z)-p'\cdot z)$，$p'=D\zeta/\lambda$，$\zeta\in\Lambda^\vee$。由[同阶单频稿式 (5)](2026-12-31-carriers.md)的局部积分估计，其模长
$$
       \ll \int_{\text{稍大片}}(1+\sqrt\lambda|\nabla G-p'|)^{-8} dz
       \ll \frac{(1+|p'|)^{-3}}{\lambda\delta^2}.
$$
第一步以 $\lambda^{-1/2}$ 小片线性化，对光滑截断的导数要求由 $\sqrt\lambda\ge N^{1/4}\gg\delta^{-2}$ 保证。第二步留出三次衰减控制 $|p'|$，再用梯度换元。因 $\lambda/D=M^2 P a\ge1$，求和得
$$
         |C_a|\ll \delta^{-2}\lambda/D^2
                  =\delta^{-2}\,M^3 P a/R.
$$
将此式代回 (6)，开方后按片求和，加回窄带，得到每个陪集的一致上界
$$
  \ll\delta+1/D+J_0^{-1/2}
        +\delta^{-3}(M^3 B J_0/R)^{1/2}\ll N^{-1/25} .
$$
末项指数为 $3/25+(3/40+1/400+2/25-1/2)/2=-41/800$。这完成 (3)。若在 (6) 直接用整盒点数，会在最后合并时损失面积幂。

## 结果三　为什么仍差一个完整模数

当 $M$ 增大时 (3) 只压低被允许的余量密度。即使 $\varphi(0)>0$，$|r|\ll N\omega$ 仍容许 $O(1+N\omega/M)$ 个倍数。实数条件把 $\xi-m$ 钉在某个 $Mr'/d$ 的 $O(1/N)$ 邻域，却未指定 $r'=0$。要由大小强迫零，需 $M$ 超过余量的整个范围，或另证倾向于零的分布。不同模数上的存在结论不能拼接成同一个 $d$ 满足全部同余。

一个有限例子取 $N=2^{36},\ d=17189948964$，两端重建给出 $n=68705982789,\ p=5174690262$。此时
$$
 r=3871899676,\qquad
 2^{40}\frac{\{E\}-sJ}{u}\in[3238095493,3238095494],\qquad
 2^{40}(\xi-m)\in[247656274271,247656274272].
$$
实数部分通过正核内部的精度，$4\mid r$，实际公共残差远离零。这个差在 $N/4$ 以上按步长 $325147$ 搜寻后挑选，检验的是开矩形与 $s$ 的开区间。它仅展示代数条件的区别，模数 4 在该有限层不要求落入渐近范围。见[区间测试](../tests/test_cell_moments.py)。

## 下一步

后续[双端余量估计](2026-12-31-single-remainder.md)改用两个格距，把 $\omega=N^{-1/100}$ 时具有相对渐近的模数范围扩大到 $M\le N^{3/40}$。[联合矩阵的除数交换](2026-12-31-single-matrix.md)再处理平滑平均中的所有非零倍数，保留完整核的负尾。[单端路线](2026-12-31-single-switch.md)则改用单个指数的格号。三处均未取得原命题所需的独立下界。

式 (3) 处理了总频率随真实差 $d$ 线性变化的一族相消。相位 0 仍须控制 $r=0$ 上的带符号权及其他格的负方向。把 $M$ 换成 $d$ 会破坏陪集统一尺度，$D=\sqrt N/M$ 甚至趋于零，(6) 的片内点数与平移步数均不再可用。也不能从 $\{E\}$ 的实数分布推出整除性。
