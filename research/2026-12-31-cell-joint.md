# 2026-12-31　相位零的整数格号与联合矩阵的单侧压缩

## 要验证的命题

基线 `dfb0108`。沿[二维格稿](2026-12-31-residual-lattice.md)选出的二进制子列，$L=32N$，研究[坐标轴稿](2026-12-31-affine-axes.md)的
$$
   \mathsf J=\mathsf M_1+\mathsf M_2+\mathsf B,\qquad m_0=m/192,
       \qquad \limsup\lambda_{\max}(\mathsf J)>m_0 .                 \tag{1}
$$
本稿把两轴和剩余高频放在一起求和。在相位 0，给出一批只用单端格号计数即可选择的矩阵下界。由[单端矩稿](2026-12-31-cell-products.md)，对任意固定 $\epsilon>0$，每个矩阵可以用 $O_\epsilon(N^{19/87+\epsilon})$ 个左右单端和的乘积算到 $o(1)$。另有完全预先指定的版本，指数为 $38/145+\epsilon$。两个指数都指乘积项数，**没有给出 (1) 的严格下界**。

## 前提与证据

固定光滑非负窗 $U,\chi$ 及 $m=\int U\int\chi>0$，支撑为
$$
 1/4<u<13/50,\quad \log_{10}(5/4)<\theta<\log_{10}(63/50),
              \qquad 1/3<s<2/3 .
$$
$f(r)=r\alpha-c\ln r,\ \alpha=\log_{10}2,\ c=1/\ln10,\ \ell_r=c\ln(1+1/r)$。令
$$
 \begin{split}
  e(t)&=\exp(2\pi i t),\qquad V(t)=(1,e(128t))^{\mathsf T},\\
  \mathcal A_N(t)&=A_{32N}(t/N)V(t)V(t)^*,\\
  A_L(x)&=(1-L^2\sin^2(\pi x))
        \left|\frac1L\sum_{i=0}^{L-1} e(ix)\right|^4 .
 \end{split}
$$
用[频带稿](2026-12-31-residual-bands.md)的 $a_d,\xi_d$，$z_d$ 为 $N\xi_d$ 模 $N$ 的带符号最近代表。完整矩阵
$\mathsf M=\sum_d a_d\mathcal A_N(z_d)$，由坐标轴稿式 (1)
$$
                  \mathsf J=m_0 I_2+\mathsf M+o(1).                 \tag{2}
$$
这里先合并高频与两轴，再取特征值。[频率条带稿](2026-12-31-cell-strips.md)还分别计算了 $\mathsf B$ 内靠近坐标轴的频率对及两端频率都大的部分。下述 $\mathsf M$ 的估计本身不需要删线引理。

## 结果一　整数格号只相差零或一

取 $N=2^j$，$m_r$ 为 $f(r)$ 最近整数，定义
$$
 y_r=N(f(r)-m_r)=b_r+v_r,\quad b_r=\lfloor y_r\rfloor,\quad
 v_r=\{y_r\},\quad h_r=N\ell_r .
$$
**负数也向下取整。** 格号有一个使用真实二进制层的绝对公式。设 $g=\lfloor N\alpha\rfloor,\ \gamma=\{N\alpha\}$，
$$
 V_r=(r-j)\gamma-Nc\ln(r/N),\qquad
 b_r=(r-j)g+\lfloor V_r\rfloor-Nm_r,\qquad v_r=\{V_r\}.             \tag{3}
$$
这是 $f(r)=(r-j)\alpha-c\ln(r/N)$ 的直接结果。$b_r$ 模 $N$ 已由前两项决定，取最近代表时仍须保留小数部分。把两个端点共同减去相位 $\delta$ 会在取整前引入 $-N\delta$，一般会改变格号、进位和小数部分。以下没有对该位移平均。

记 $A=N^{19/58}$，选整数 $Z$ 满足 $A\le Z=o(N)$，两端分别用
$$
 I=[0.96N,1.05N],\qquad J=[1.21N,1.31N],\qquad |y_r|\le Z+1 .
$$
每张表至多 $O(Z+A)$ 条，由[单端窗稿式 (6)](2026-12-31-endpoint-window.md)。对 $n\in I,l\in J$ 和 $\nu=0,1$ 定义
$$
 \begin{split}
 \delta_\nu&=v_n-v_l+\nu,\qquad s_\nu=\delta_\nu/(h_n-h_l),\\
 \theta_\nu&=c\ln(l/n)-\delta_\nu/N,\qquad
 z_\nu=b_n+v_n-s_\nu h_n,\\
 \mathsf K_\nu(n,l)&=U((l-n)/N,\theta_\nu)\chi(s_\nu)\mathcal A_N(z_\nu).
 \end{split}                                                       \tag{4}
$$
取模后的假配对也严格使用 (4)，不再要求 $\theta_\nu=\{(l-n)\alpha\}$。令
$$
          \mathsf M^{\rm tab}=
                \sum_{n,l,\nu}\mathbf1_{b_n=b_l+\nu}\mathsf K_\nu(n,l).
$$
对于真实配对，$0<y_n-y_l=s_d(h_n-h_l)<1$。故 $b_n-b_l$ 只可能为 $0,1$。反过来，若格号相等条件成立，(4) 中
$\theta_\nu=(l-n)\alpha-(m_l-m_n)$。非零权将其限制在原角度窗并强制 $0<s_\nu<1$，从而重建唯一整数 $n$ 和同一个差的 $s_d,\xi_d$，见[整数配对稿式 (1)](2026-12-31-residual-join.md)。此时 $|z_\nu|\le Z+2<N/2$。特别地，各个差没有重复。

该表含所有 $|z_d|\le Z$ 的原记录，还可含少数更远的负记录。由 $\|\mathcal A_N(t)\|\ll(1+t^2)^{-1}$ 对 $|t|\le N/2$ 成立，
$$
       0\preceq\mathsf M^{\rm tab}-\mathsf M
           \preceq C\left(A/Z+A^2/Z^2\right) I_2 .                 \tag{5}
$$
确实，对 $D<|z_d|\le2D$，左标签至少满足 $\|f(n)\|\le(2D+1)/N$，至多 $O(D+A)$ 种。固定它后右标签满足 $\|f(l)-f(n)\|\ll1/N$，至多 $O(A)$ 种。每对确定一个差。乘 $O(D^{-2})$ 后从 $Z$ 起二倍求和，靠近圆的边界仍用到最近整数的距离。这里仅用了单端窗上界。

## 结果二　只用整数计数选择合并方式

取二次幂 $4\le T\le Z$，$R_0$ 为严格大于 $2Z+4$ 的最小二次幂，充分大时 $R_0\mid N$。$R_0$ 与旧稿的 $\sqrt N$ 无关。把左格号 $b=b_n$ 与右格号 $b'=b_l+\nu$ 分别送入
$$
 \pi_a(b)=
 \begin{cases}
   (0,b),& |b|<T,\\
   (1,\lfloor T((ab)\bmod R_0)/R_0\rfloor),& |b|\ge T ,
 \end{cases}
 \qquad 1\le a<R_0,\quad a\ {\rm odd}.
$$
第二行的余数取在 $[0,R_0)$。**右端须先加 $\nu$ 再分组**。定义
$$
 \mathsf F_a=\sum_{n,l,\nu}
         \mathbf1_{\pi_a(b_n)=\pi_a(b_l+\nu)}\,\mathsf K_\nu(n,l).
$$
合并只增加 $|b_n|\ge T$ 的项。若其权非零，$|z_\nu|\ge |b_n|-1$，且 $|z_\nu|\le Z+2$。故增项必半负定，范数 $\ll b_n^{-2}$。正核只可能来自 $b_n=b_l=0$，这一格永不合并。

记 $L_b=\#\{n:b_n=b\}$，$R_b=\#\{(l,\nu):b_l+\nu=b\}$。仅计算两个非负数
$$
  Q_a=\sum_{\substack{|b|,|b'|\ge T\\\pi_a(b)=\pi_a(b')}}
                  \frac{L_b R_{b'}}{b^2},\qquad
  Q_*=\sum_{|b|\ge T} \frac{L_b R_b}{b^2}.
$$
$Q_a$ 为每组左加权计数乘右计数后求和。$Q_*$ 与 $a$ 无关，选择时不用计算。逐项比较有
$$
        0\preceq\mathsf M^{\rm tab}-\mathsf F_a
                    \preceq C(Q_a-Q_*) I_2.                         \tag{6}
$$
这一步不需要任何正记录，也不比较两个非对角元各自的模长。

### 2.1 固定真实格号后的有限平均

若 $b\ne b'$，则 $0<|b-b'|<R_0$。设 $q=R_0/\gcd(R_0,b-b')$。均匀选奇数 $a$ 时，$a(b-b')/R_0$ 模 1 均匀走过分母 $q$ 的奇数分子。分在同组必有
$\|a(b-b')/R_0\|<1/T$。若 $q\le T$，没有符合者。若 $q>T$，因 $q/T$ 是偶数，两端共 $q/T$ 个奇数分子符合，占比 $2/T$。于是
$$
           \mathbb E_a(Q_a-Q_*)\le
            \frac2T\sum_{|b|,|b'|\ge T}\frac{L_b R_{b'}}{b^2}
                   \ll (Z+A)^2/T^3 .                              \tag{7}
$$
这里随机化的只有一个**整数分组参数**。$b_r,v_r$、相位 0 和全部原记录都固定。选 $a_*$ 为 $Q_a$ 最小的奇数，平局取较小者。由 (5) 至 (7)
$$
 \boxed{\quad
  \mathsf F_{a_*}-C(A/Z+A^2/Z^2)I_2
       \preceq\mathsf M\preceq
        \mathsf F_{a_*}+C(Z+A)^2T^{-3}I_2 .\quad}                    \tag{8}
$$
左侧对每个奇数都成立。上侧在增大常数后至少对一半的奇数成立。不要求不同假配对相互独立。

### 2.2 参数与误差

取
$$
 Z=\lceil A\ln N\rceil,\qquad
 T=2^{\lceil\log_2(A^{2/3}\ln N)\rceil}
          \asymp N^{19/87}\ln N .                                  \tag{9}
$$
两侧误差均为 $O(1/\ln N)$，不依赖已知命中次数。若需幂节省，可改取 $Z\asymp A N^\delta,\ T\asymp A^{2/3}N^\delta$，$0<\delta<1/20$，则 (8) 两侧误差为 $O(N^{-\delta})$。这只改变 (8) 的误差，(2) 的删线误差仍须另算。分组数不超过 $3T$。选参数的代价和计算各个单端和的代价均未计入这个数目。

## 结果三　固定相位的联合条件

由 (2)、(8)、(9) 和 Rayleigh 商，
$$
 \lambda_{\max}(\mathsf J)
     =m_0+\lambda_{\max}(\mathsf F_{a_*})+o(1)
     =m_0+\max_{a\ {\rm odd}}\lambda_{\max}(\mathsf F_a)+o(1).        \tag{10}
$$
后一等式使用每一个 $\mathsf F_a\preceq\mathsf M^{\rm tab}$。取最小计数代价的 $a_*$ 不保证在有限层最大化特征值，见[有限核验](2026-12-31-cell-checks.md)。

可以把仍缺的符号进一步定位到零格。设 $\mathsf H$ 为 $b_n=b_l=0,\nu=0$ 的全部项，保留核的正负两部分。写 $\mathsf F_a=\mathsf H-\mathsf P_a$，则 $\mathsf P_a\succeq0$。因为对真实配对 $A_L(z/N)>0$ 强制 $|z|<1/64$，于是 $y_n=z+s h_n,\ y_l=z+s h_l$ 都在 $(0,1)$，假配对已排除在外。设 $\mathsf H,\mathsf P_a$ 的对角和左下元分别为 $(d_0,c_0),(d_a,c_a)$。目标等价于
$$
        \limsup\{d_0-d_{a_*}+|c_0-c_{a_*}|\}>0 .                    \tag{11}
$$
其中 $|c_0-c_a|^2=|c_0|^2+|c_a|^2-2\Re(c_0\overline{c_a})$。各 $c$ 也先合并全部格号内的相位。这是合并不同大截距频率后的交叉项，绝对位置通过 (3)、(4) 进入。不能用 $|c_0|+|c_a|$ 给出下界。

**首个未证步骤。** 单端窗稿保证的是宽度 $A/N$ 量级的弧有记录，不保证 $b=0$ 两张表同时非空。即使不加估计代价令 $\mathsf P_a=0$，还需 $\lambda_{\max}(\mathsf H)$ 在无穷多层超过某个固定正数。单有两张表在零格内各有记录也不够，例如 $v_n\le v_l$ 直接使 $\chi(s_0)=0$。把所有 $b=0$ 记录当成命中也错误，$v_r$ 仍可大于 $h_r$。

## 下一步

在保持 (3) 的同一 $g,\gamma,j$ 下，需控制零格与其他格的相对相位，并在无穷多层证明 (11)。仅改善合并的误差不能产生本来没有的零格质量。若 (11) 成立，沿无穷多层 $\lambda_{\max}(\mathsf M)$ 有固定正余量。[频带稿第 2.1 节](2026-12-31-residual-bands.md)给出两个命中，时间在 $(1/8,7/8)$，故 $k\,10^m\le2^k<(k+1)10^m$ 的上端严格，$P_N\gg N^2$，左端 $n>N/\sqrt2$ 无界。这是条件推论，尚未解决原命题。
