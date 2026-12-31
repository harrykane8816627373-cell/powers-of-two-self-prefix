# 2026-12-31　较宽频率条带与坐标轴的联合修正

## 要验证的命题

基线 `dfb0108`。在[坐标轴稿](2026-12-31-affine-axes.md)的剩余矩阵 $\mathsf B$ 内，处理一端频率小于 $H_1$、另一端频率可以很大的条带。目标是把这些条带与两条轴共同求和，保留相位 0 的修正，并与[整数格号稿](2026-12-31-cell-joint.md)的双端和比较。以下为部分结果证明稿。

## 前提与证据

沿用[直线稿](2026-12-31-affine-lines.md)及坐标轴稿的 $\mathsf M,\mathsf M_i,\mathsf B,m_0,H,K,Y,W$。$H=\lfloor N^{39/58}/\ln N\rfloor,\ K=\lfloor N^{1/6-\beta}\rfloor,\ Y=N^{1/6}/(\ln N)^2$。$W$ 实偶光滑、支撑在 $(-2,2)$，在 $[-1,1]$ 等于 1。取
$$
 A=N^{19/58},\quad T\asymp A^{2/3}\ln N,\quad H_1=N/T,\qquad
 \Sigma=1+A/T .
$$
故 $H_1\asymp N^{68/87}/\ln N$，大于 $2H$。$T$ 可用整数格号稿式 (9)。令
$$
 D(p)=W(p/H_1),\qquad
 g(t)=\frac1N\sum_{p\in\mathbb Z} D(p)e(pt/N).
$$
$g$ 与 $\mathcal A_N(t)$ 都以 $N$ 为周期，后者为整数格号稿中的矩阵核。对光滑乘子 $F(p,q)$ 写 $\mathsf M[F]$ 为原双端频率展开乘 $F$ 后所得矩阵，两中心权分别为 $p_{p+q}$、$p_{p+q-4L}$。只使用实且中心对称的乘子。

## 结果一　把条带全部重求和

记 $x=n/N,\ x'=l/N,\ u_r=y_r-\tau h_r$，$y_r,h_r$ 见整数格号稿。以下各和走完整横段 $I,J$，此处不作竖直截断。记
$$
 F_\tau=N(\ell_n-\ell_l)U(x'-x,c\ln(x'/x)-\tau(\ell_n-\ell_l)),
 \qquad F=c(1/x-1/x')U(x'-x,c\ln(x'/x)).
$$
一致有 $F_\tau=F+O(1/N)$。写 $\mathsf L_l=\mathsf M[D(p)]$，$\mathsf L_n=\mathsf M[D(q)]$，$\mathsf L_{12}=\mathsf M[D(p)D(q)]$。精确有
$$
 \begin{split}
 \mathsf L_l&=\sum_{n,l}\int_0^1 F_\tau\chi(\tau)\,
               g(u_n-u_l)\mathcal A_N(u_l)\,d\tau ,\\
 \mathsf L_{12}&=\sum_{n,l}\int_0^1 F_\tau\chi(\tau)
       \int_{-N/2}^{N/2} g(u_n-t)g(u_l-t)\mathcal A_N(t)\,dt\,d\tau .
 \end{split}                                                       \tag{1}
$$
第一式固定 $p$ 后令 $k=p+q$，先把 $k$ 求完，包括所有大截距。$\mathsf L_n$ 只需交换 $g$ 和矩阵核中的端点，不改 $F_\tau$。第二式对 $t$ 作 Fourier 正交，长度为 $N$ 的积分补回 $g$ 的一个 $1/N$，另一个 $1/N$ 与 $F_\tau$ 相配。由此没有对 $p$ 与 $q$ 各自取模。

### 1.1 绝对位置的一阶项

定义
$$
 \begin{split}
 \mathsf U_l
   &=\sum_{l:|y_l|\le T}\int_0^1\chi(\tau)\mathcal A_N(u_l)
          \sum_n F\{g(y_n)-(u_l+\tau h_n)g'(y_n)\}\,d\tau ,\\
 \mathsf U_n
   &=\sum_{n:|y_n|\le T}\int_0^1\chi(\tau)\mathcal A_N(u_n)
          \sum_l F\{g(y_l)-(u_n+\tau h_l)g'(y_l)\}\,d\tau ,\\
 \mathsf U_{12}
   &=Np_0\left(\int\chi\right)
                   \sum_{n,l}F g(y_n)g(y_l)I_2 .
 \end{split}
$$
则
$$
  \boxed{\quad
  \|\mathsf L_l-\mathsf U_l\|+\|\mathsf L_n-\mathsf U_n\|
             +\|\mathsf L_{12}-\mathsf U_{12}\|
       \ll \Sigma^2/T=O((\ln N)^{-3}).\quad}                        \tag{2}
$$
$\mathsf U_l$ 中的 $u_l+\tau h_n=y_l+\tau(h_n-h_l)$ 带有 $y_l$ 的符号。以两端之差代替绝对位置会丢失该修正。$F$ 是固定光滑横向函数，只需分别求单端和再用其 Fourier 系数合并。具体地，作两个横向变量的光滑周期延拓，截到各频率 $N^\eta$，任意固定 $\eta>0$ 都能使误差为 $O(N^{-2})$，因系数快速衰减，含导数的各项和平凡点数只损失固定幂。

**证明。** 以 $|t|_N$ 记到 $N\mathbb Z$ 的距离。对任意固定 $i,D$，Poisson 求和或离散分部求和给出
$$
   |g^{(i)}(t)|\ll_{i,D} T^{-1-i}(1+|t|_N/T)^{-D}.
$$
由[单端窗稿式 (6)](2026-12-31-endpoint-window.md)，对任意中心 $v$，
$$
 \sum_r \sup_{|w|\le 2T}|g^{(i)}(y_r-v+w)|\ll_i\Sigma/T^i .
                                                                    \tag{3}
$$
只需在 $4T$ 内和外侧二倍段计数。另有
$$
 \sum_r\|\mathcal A_N(u_r)\|\ll A,\qquad
 \sum_{|y_r|>T}\|\mathcal A_N(u_r)\|\ll 1/T+A/T^2 ,
$$
因 $\|\mathcal A_N(t)\|\ll(1+|t|_N^2)^{-1}$ 且 $\tau h_r=O(1)$。

在 $\mathsf L_l$ 中先把 $F_\tau$ 换成 $F$，代价 $\ll A\Sigma/N$。去掉 $|y_l|>T$ 的代价 $\ll\Sigma^2/T$。余下 $g$ 从 $y_n$ 起作一阶 Taylor 展开，位移为 $-(u_l+\tau h_n)$。用 (3) 的 $i=2$，余项绝对值之和至多
$$
     \ll\frac{\Sigma}{T^2}\sum_{|y_l|\le T}
                      (1+y_l^2)\|\mathcal A_N(u_l)\|
          \ll \frac{\Sigma(T+A)}{T^2}.
$$
这给出第一项，第二项相同。仅保留常数项时，上述绝对估计对 $|y_l|\le1$ 已允许 $O(A\Sigma/T)$，不能据此丢掉一阶项。

对 $\mathsf L_{12}$，非对角严格为零，因 $|p+q|\le4H_1<2L$。$F_\tau$ 的替换代价 $\ll\Sigma^2/N$，将 $u_r$ 换成 $y_r$ 代价 $\ll\Sigma^2/T$。对 $|t|>T$，由 (3) 及核的绝对积分尾界，代价 $\ll\Sigma^2/T$。在对称区间 $|t|\le T$ 内把 $g(y_n-t)g(y_l-t)$ 展开到一次，对角核为偶，一次项积分为零。按 (3)，余项总计
$$
           \ll \frac{\Sigma^2}{T^2}
              \int_{-T}^T\frac{t^2}{1+t^2}\,dt
              \ll \frac{\Sigma^2}{T}.
$$
常数项补回整圆的代价同阶，核对角积分为 $Np_0$。这就证明 (2)。

## 结果二　与原剩余频率矩阵对齐

令 $\mathsf B_{11}$ 为**原来** $\mathsf B$ 的每个频率再乘
$(1-D(p))(1-D(q))$。它只用 $|p|,|q|>H_1$ 的项。则
$$
 \boxed{\quad
      \mathsf M_1+\mathsf M_2+(\mathsf B-\mathsf B_{11})
         =m_0 I_2+\mathsf U_l+\mathsf U_n-\mathsf U_{12}+o(1) .\quad} \tag{4}
$$
特别地，右边的内层权为 $g,g'$ 的单端和。不能再把 $\mathsf M_1+\mathsf M_2$ 加到右边。

**核对高频截断。** 不带旧截断时，频率乘子展开精确给出
$$
 \mathsf M[(1-D(p))(1-D(q))]
               =\mathsf M-\mathsf L_l-\mathsf L_n+\mathsf L_{12} .
$$
要换成 $\mathsf B_{11}$，原低频正方形和两条轴已自动消失。剩下两类差异如下。

* 直线 $sp-rq=h,\ r+s\ne0$，$|rs|(1+|h|)\le Y$。按[直线稿](2026-12-31-affine-lines.md)第 1.1 至 1.3 节，每段在 $g_{\rm line}=p/r\asymp\pm G$ 处乘两个新截断。它们对 $g_{\rm line}/G$ 的固定阶导数有界，因为导数只在相应坐标大小 $\asymp H_1$ 时出现，$|h|/r=o(H_1)$。支撑更小，格相位和判别式不变，故可沿用该稿式 (1) 并求和，代价 $O(YN^{-1/6}\log(2Y))$。这是对证明中振幅的复核，不能从原来整条线的上界直接推到任意子集。
* $|k|=|p+q|\le Y$。覆盖反平行直线及原低频带，因为 $2K<Y-1$ 最终成立。原完整的每个 $k$ 用 $\sum_{p+q=k}T_{p,q}=S_k$。由[二维格稿式 (3)](2026-12-31-residual-lattice.md)，乘核系数后，除 $k=0$ 的主项外每个 $k$ 的代价 $\ll N^{-1/6}$。再减去 $D(p)+D(q)-D(p)D(q)$ 的部分。该部分在 $(0,0)$ 正好扣除 $p_0T_{0,0}=m_0+O(1/N)$。其余对每个 $k$ 有 $O(H_1/N)$ 的绝对界。确实，一端很小而非零时无驻点。两端都不小时 $|p|\asymp|q|\asymp P\gg\sqrt N$ 且 $P\ll H_1$。[两端频率稿式 (3)](2026-12-31-endpoint-square.md)的证明只用 $P=o(N)$、格间距和光滑振幅的一致导数界，在这里仍适用。共振的 $p$ 至多 $O(P^2/N)$ 个，固定 $k$ 就确定 $q$，每对乘上核后为 $O(1/P)$。对 $P$ 按二倍段求和即可。因此这一项代价为 $O(YN^{-1/6}+Y/T)=o(1)$。非对角在此处为零。

两类重叠在高频支撑外，因两条不同方向的交点坐标至多 $2Y^2$。于是 $\mathsf B_{11}$ 与上面的无旧截断版本只差 $o(1)$。代入坐标轴稿式 (1) 与本稿 (2) 得 (4)。

## 结果三　剩余高频的联合表示

以[联合矩阵稿式 (8)、(9)](2026-12-31-cell-joint.md)中只按格号计数选出的 $a_*$ 为例，结合 (4) 得
$$
     \mathsf B_{11}=\mathsf F_{a_*}
         -\mathsf U_l-\mathsf U_n+\mathsf U_{12}+o(1) .               \tag{5}
$$
这是先在绝对位置上合并大截距后，再扣除两条较宽频率条带的公式。也可将 $\mathsf F_{a_*}$ 换成[预先指定的乘积和](2026-12-31-cell-products.md)式 (3)。因为 (4)、(5) 保留相反的同一组修正，合并后它们抵消，即使 $\Sigma$ 随层增加也不需要放大 $o(1)$ 误差。

## 下一步

(5) 确定了怎样利用单端矩计算真实交叉项，求值误差已小于固定正常数。它没有给出 $\mathsf F_{a_*}$ 的正方向。把每个带符号的单端和都换成计数上界，只能得到模长控制。还需研究同一层内零格与其余格的相位关系。当前式 (4) 的 $o(1)$ 也不能在等号情形中乘上 $N^{5/6}$ 使用。
