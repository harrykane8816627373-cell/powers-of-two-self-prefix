# 2026-12-31　从真实记录到最近正方向的距离

## 要验证的命题

基线 `011957d`。沿用[整数配对稿](2026-12-31-residual-join.md)的光滑窗和二进制子列。**下面研究一个公共位移的邻域，结论不指定原点有正方向。** 设 $z_d=N(\xi_d-m_d)$，$m_d$ 为最近整数，$z_d$ 在长为 $N$ 的圆上取值。以 $|x|_N$ 表示到 $N\mathbb Z$ 的距离。置
$$
 \begin{gathered}
 A(x)=A_{32N}(x/N),\quad v(x)=(1,e(128x))^{\mathsf T},\\
 M(u)=\sum_d a_d A(z_d-u)v(z_d-u)v(z_d-u)^*,\\
 D(u)=\sum_d a_d A(z_d-u),\quad
 \lambda(u)=\lambda_{\max}(M(u)),\qquad
 \mathcal P=\{u:\lambda(u)>0\}.
 \end{gathered}
$$
$u=0$ 就是原矩阵。公共位移 $b=u/N$ 时，两个端点同时用 $f(r)-b$，因而整数差、$s_d$ 和所有窗权保持不变。

**部分结果证明稿。** 不要求不同记录分离。对固定 $a_0>0$，存在 $c_0>0$，使每一条 $a_d\ge a_0$ 的实际记录都满足
$$
        \sup_{|u-z_d|_N\le N^{91/290+\epsilon}}
                           \lambda(u)\ge c_0                         \tag{1}
$$
对每个固定 $\epsilon>0$ 和充分大的所选层成立。这个指数用[频带稿第 1.3 节](2026-12-31-residual-bands.md)的二次曲线计数。去掉该输入也可用 $19/58+\epsilon$ 代替。这里的距离单位为 $1/N$。

## 前提与证据

用[单端窗稿式 (6)](2026-12-31-endpoint-window.md)。对 $1\le T\le N/2$ 和任意圆心 $u_0$，有
$$
 \#\{d:a_d>0,\ |z_d-u_0|_N\le T\}
       \ll_\eta N^{\sigma+\eta}(T+N^{19/58}),\quad \sigma=3/10.      \tag{2}
$$
左端标签须满足 $\|f(n)-u_0/N\|\ll T/N$，给出括号内的上界。固定它后，右端要满足 $\|f(l)-f(n)\|\ll1/N$，用二次曲线稿给出第一因子。若两次均使用单端窗稿，取 $\sigma=19/58,\eta=0$ 即可。两端确定一个差。该证明不需要已知真解。

## 结果一　长为 $N$ 的圆上的正平均

由核的有限 Fourier 展开，有
$$
      |A(y)|\ll(1+|y|_N^2)^{-1},\qquad
      \int_{-N/2}^{N/2}A(y)\,dy=Np_0\ge1/192.
$$
以下积分均取圆上的普通长度。对足够大的固定 $B$，令 $w_B(x)=B^2/(B^2+|x|_N^2)$。则对所有充分大的 $N$，
$$
          \int w_B(x-y) A(y)\,dy\ge w_B(x)/384 .                   \tag{3}
$$

**证明。** 在 $|y|_N\le B/2$，由 $\ln w_B$ 的 Lipschitz 常数至多 $1/B$，
$|w_B(x-y)-w_B(x)|\ll w_B(x)|y|_N/B$。故用 $w_B(x)$ 代替时误差至多 $O(w_B(x)\ln(2B)/B)$。对 $|y|_N>B/2$，有 $\int |A(y)|\,dy\ll1/B$，其中积分只取此区域。估计带 $w_B(x-y)$ 的部分时，若 $|x|_N\le B$，直接用 $w_B(x)\ge1/2$。若 $|x|_N>B$，按 $|x-y|_N\ge |x|_N/2$ 与否分开。前者 $w_B(x-y)\ll w_B(x)$，后者 $|y|_N\ge |x|_N/2$，用 $\int w_B\le\pi B$ 即得 $O(B/|x|_N^2)=O(w_B(x)/B)$。选择 $B$ 使总误差常数小于 $1/384$，即得 (3)。

## 结果二　截断到一个公共位移区间

设 $2B\le T\le N/4$。有以下不依赖命中次数的局部下界
$$
 \begin{split}
 \pi B\sup_{|u-u_0|_N\le T}(\lambda(u))_+
 \ \ge\ &\frac1{384}\sum_d a_d w_B(z_d-u_0)\\
 &-O_{B,\eta}\left(N^{\sigma+\eta}
      \left(\frac1T+\frac{N^{19/58}}{T^2}\right)\right).             \tag{4}
 \end{split}
$$
在 (3) 中对 $d$ 求和即得整圆上的带权迹平均（$D$ 为半迹）。要丢掉 $|u-u_0|_N>T$ 的部分，就估计该处 $w_B(u-u_0)|D(u)|$ 的积分。对 $|z_d-u_0|_N\le T/2$ 的每条记录，两个因子均 $\ll_B |u-u_0|_N^{-2}$，积分 $\ll_B T^{-3}$。其余记录在整圆的绝对卷积至多 $O_B((1+|z_d-u_0|_N^2)^{-1})$，由 (3) 证明中的同一分段可得。按二倍距离用 (2) 求和即得误差。最后用 $D(u)\le\lambda(u)$ 和 $\int w_B\le\pi B$。

取 $u_0=z_d$，右端有一条贡献至少 $a_0/384$。由于
$$
   \max\{\sigma,(\sigma+19/58)/2\}=91/290
             \quad(\sigma=3/10),
$$
取 $T=N^{91/290+\epsilon}$，$0<\eta<\epsilon$，误差为 $o(1)$，得到 (1)。只需先证小 $\epsilon$ 情形，较大的情形由单调性得到。若 $\sigma=19/58$ 则取 $T=N^{19/58+\epsilon}$。这个论证允许同一残差附近挤入许多负项，不能仅在单个 $u=z_d$ 上把它们删掉。

## 结果三　相位 0 在什么地方受阻

记 $r_0=\min_{a_d>0}|z_d|_N$，$r_*=\min_{a_d\ge a_0}|z_d|_N$，右端只在相应集合非空时使用。由 $A(y)>0$ 当且仅当
$$
           |y|_N<\rho_N=\frac N\pi\arcsin(1/(32N)),
$$
及结果二，得
$$
       (r_0-\rho_N)_+\le \inf_{u\in\mathcal P}|u|_N
                \le r_*+N^{91/290+\epsilon}.                      \tag{5}
$$
若 $\lambda(u)\le0$ 在整个 $|u|_N\le T$ 成立，(4) 反过来强制
$$
     \sum_d \frac{a_d}{1+|z_d|_N^2}
       \ll_\eta N^{\sigma+\eta}(T^{-1}+N^{19/58}T^{-2}).
$$
单点 $\lambda(0)\le0$ 并不保证这样一段区间。即使 $\inf_{u\in\mathcal P}|u|_N/N\to0$，也不能推出 $\lambda(0)>0$ 或所需的归一化上极限。

## 下一步

[有限半径核验](2026-12-31-radius-checks.md)直接在三个大层和一个小层比较 (5) 左端与一个实际正方向，不使用 (1) 的隐常数。若要把 (4) 的邻域正性转回固定原点，必须对位移内的变化或绝对位置 $r_0$ 另有控制。只知道每个端点各自多次接近零不够。
