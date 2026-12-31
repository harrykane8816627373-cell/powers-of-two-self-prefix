# 2026-12-31　坐标轴的绝对位置、剩余矩阵及位移检验

## 要验证的命题

基线 `08600ac`。用[频率直线稿](2026-12-31-affine-lines.md)式 (6) 的 $Y$，问删线后能否在**相位 0** 独立推出
$\limsup(D_{\rm out}+|C_L|)>-m/192$。以下给出固定相位的分解、无单端命中时的双边估计和一个说明方法局限的位移实验。后者是解析构造，不是相位 0 的反例。

## 前提与证据

沿用直线稿的 $N,H,K,B_\tau,\Delta,X_j,T_{p,q},b_\sigma$ 及其前提。记
$$
 \begin{gathered}
 m_0=m/192,\qquad v_L(t)=(1,e(4Lt))^{\mathsf T},\qquad
 \mathcal K_L(t)=A_L(t)v_L(t)v_L(t)^*,\\
 \mathsf M=\sum_d a_d\mathcal K_L(\xi_d),\qquad
 \mathsf M_{\rm out}=
       \begin{pmatrix}D_{\rm out}&\overline{C_L}\\ C_L&D_{\rm out}\end{pmatrix}.
 \end{gathered}
$$
$\mathsf M$ 是[频带稿](2026-12-31-residual-bands.md)原矩阵。为检验论证，允许两端一同减去实数 $b$，即所有频率乘 $e(-(p+q)b)$，两端之差不动，$\xi_d$ 同时减 $b$。除结果三外均可直接取 $b=0$。误差均指算子范数。

## 结果一　两条轴各自带回一个原点

记
$$
 \mathsf M_1=\sum_{n,l}\Delta\int B_\tau\mathcal K_L(X_n(\tau)-b)\,d\tau,
 \qquad
 \mathsf M_2=\sum_{n,l}\Delta\int B_\tau\mathcal K_L(X_l(\tau)-b)\,d\tau .
$$
令 $\mathsf B$ 为公共补集中删掉直线稿式 (6) 的整族直线、再删掉 $\min(|p|,|q|)\le c_*R$ 后的矩阵，$c_*>0$ 取足够小且固定。对角用 $b_0(p,q)$，左下角用 $b_{4L}(p,q)$，均含上述位移因子。删掉的集合关于 $(p,q)\mapsto(-p,-q)$ 对称。则
$$
 \boxed{\quad
 \mathsf M_{\rm out}=\mathsf M_1+\mathsf M_2+\mathsf B-2m_0 I_2+o(1),
 \qquad
 \mathsf M=\mathsf M_1+\mathsf M_2+\mathsf B-m_0 I_2+o(1) .\quad}    \tag{1}
$$

**证明。** $q=0$ 上不加截断的总和是 $\mathsf M_1$，$p=0$ 时为 $\mathsf M_2$。两者的原点都是 $p_0T_{0,0}I_2=m_0 I_2+O(1/N)$，公共补集排除了原点。在单条轴上补回截断时，非零小频率合计 $o(1)$，这里**不能只用无驻点**。对 $q=0$，截掉的是乘 $W(p/H)$ 的部分，因 $2K<H$。它的非对角为零。对角中把 $Np_p$ 和直线稿的 $V_{p,0}$ 换成 $1/192$ 和极限振幅，按[两端频率稿第 2.1 节](2026-12-31-endpoint-square.md)式 (4) 误差
$$
          \ll (H/N)(1+H^{3/2}/N)=o(1).
$$
剩余单变量用[单端窗稿式 (1)](2026-12-31-endpoint-window.md)和另一变量光滑求和，得 $m_0+o(1)$，恰与原点相抵。另一轴同理。所删直线与两轴相交时坐标至多 $Y$，均不在公共补集。

若 $0<|p|\le c_*R$，则由所选分母的间距 $N\|p\alpha\|\gg R$，在 $n$ 上无驻点，$|q|\le6L+c_*R$ 使插值振幅各固定阶导数有界。由分部积分此类总和快速衰减。$q$ 小而非零时相同。其余用直线稿式 (5) 及两端频率稿式 (6)。后者的低频带用 $|S_k|$、低频正方形用对位移一致的单端窗估计，所以两式均对 $b$ 一致。

因而题设严格不等式等价于在 $b=0$ 证明
$$
            \limsup\lambda_{\max}(\mathsf M_1+\mathsf M_2+\mathsf B)>m_0 .
                                                                    \tag{2}
$$
这里必须把三个矩阵相加后再取最大特征值。若 $\mathsf M_i$ 中有正核，则某个真实端点 $r$ 有
$\|f(r)-b-\tau\ell_r\|<1/(64N)<\ell_r/8$，且 $1/3<\tau<2/3$，从而 $0<\{f(r)-b\}<\ell_r$。在相位 0 这已经给出一个内部命中。无命中时两轴矩阵均半负定。

## 结果二　两条轴可独立压缩到短表

写 $y_r=N(f(r)-b-\operatorname{nint}(f(r)-b))$，最近整数并列时任选。令
$$
 \begin{split}
 F(x,z)&=c(1/x-1/z)U(z-x,c\ln(z/x)),\\
 F_1(x)&=\int F(x,z)\,dz,\qquad F_2(x)=\int F(z,x)\,dz,\\
 w_*(t)&=(1,e(128t))^{\mathsf T},\\
 \mathcal K(t)&=(1-(32\pi t)^2)
     \left(\frac{\sin(32\pi t)}{32\pi t}\right)^4w_*(t)w_*(t)^*,\qquad
 J_x(y)=\int\chi(\tau)\mathcal K(y-c\tau/x)\,d\tau .
 \end{split}
$$
零点连续取值。对 $1\le Z\le N/2$ 有
$$
 \mathsf M_i=\sum_{\substack{N/2<r<2N\\ |y_r|\le Z}}
            F_i(r/N)J_{r/N}(y_r)
    +O\left(N^{-39/58}+1/Z+N^{19/58}/Z^2\right),\quad i=1,2.          \tag{3}
$$
取 $Z=N^{19/116}\ln N$，两表之外代价 $o(1)$。这里的截断只用于坐标轴，不能直接用在配对矩阵 $\mathsf M$。

确实，经另一标签求和后，权为 $\chi(\tau)(F_i(r/N)+O(1/N))$，由 $N\Delta$ 的一阶展开与光滑 Riemann 和得到。对 $|t|\le N/2+1$，
$$
 \mathcal K_L(t/N)=\mathcal K(t)+O(N^{-2}),\qquad
 \|\mathcal K(t)\|+\|\mathcal K'(t)\|\ll (1+t^2)^{-1}.
$$
首式将两项的分母分别写成 $(32N\sin(\pi t/N))^4$ 和 $(32N\sin(\pi t/N))^2$，相对误差 $O(t^2/N^2)$ 再乘核的衰减。$N\ell_r=c/(r/N)+O(1/N)$。故完整表误差至多
$$
      O\left(\frac1N+\frac1N\sum_r(1+y_r^2)^{-1}\right)=O(N^{-39/58}).
$$
最后用单端窗稿式 (6) 在 $|y_r|\le1$ 及外侧各二倍段计数，每段 $|y_r|\asymp T$ 至多 $O(T+N^{19/58})$ 条。对 $T\gg Z$ 求和即得 (3)。

### 2.1 无命中时的定量损失

若相位 0 在 $N/2<r<2N$ 内没有命中，定义
$$
                 \rho_i=\sum_{N/2<r<2N}\frac{F_i(r/N)}{1+y_r^2}.
$$
存在与层无关的常数 $0<c_1<C_1$ 使得
$$
      \rho_i\gg N^{-19/58},\qquad
           c_1\rho_i I_2\preceq -\mathsf M_i\preceq C_1\rho_i I_2.    \tag{4}
$$
取 $F_i$ 有固定正下界的一小段，由单端窗稿结果三至少 $\gg N^{19/58}$ 个 $r$ 满足 $|y_r|\le C N^{19/58}$，给出首式。这些记录无须命中。

对无命中端点，$y_r\le0$ 或 $y_r\ge N\ell_r$，所以 $t=y_r-c\tau/x$ 在 $\chi$ 的支撑上满足 $|t|\ge c/6-O(1/N)>1/20$。于是
$$
   -\mathcal K(t)\succeq
       c_2(1+y_r^2)^{-1}\sin^4(32\pi t)\, w_*(t)w_*(t)^*
$$
且范数有相同量级的无正弦因子的上界。右端去掉常数与分母后对 $\chi(\tau)d\tau$ 积分，最小特征值有固定正下界。事实上只需考虑 $x\in[1/2,2]$、$y_r$ 模 $1/32$ 与单位复向量组成的紧集。若某方向积分为零，则在 $\chi>0$ 的开区间避开正弦零点后，该向量与 $(1,e(128t))^{\mathsf T}$ 恒正交，不可能。完整表误差 $O(N^{-39/58})=o(\rho_i)$，证明 (4)。

因此在无命中假设下若用 $\mathsf B$ 单独估计，$\lambda_{\max}(\mathsf B)$ 至少要补过 $m_0$ 及两轴的损失才能通过 (2)。单有 $\mathsf B$ 半正定不够。式 (1) 的误差是 $o(1)$，不保证为 $o(\rho_i)$，不能用它比较小于误差的余量。

## 结果三　同一批整数标签在零附近允许相反符号

本节专门检验能否只靠对位移一致的估计推出题设结论。取非负 $W_0\in C_c^\infty((-1,1))$，积分为 1，按周期密度
$$
         \omega_w(b)=\sum_{j\in\mathbb Z}w^{-1}W_0((b-j)/w),
                \qquad w=N^{-1/6}\ln N
$$
选公共位移。记期望为 $\mathbb E_w$。在每个充分大的所选层，
$$
 \boxed{\quad
    \mathbb P_w\{\mathsf M\preceq0,\ \mathsf M_i\preceq0\ (i=1,2),\
                \mathsf B\succeq (m_0/3)I_2\}\ge1/4,
          \qquad \mathbb E_w \mathsf B=o(1).\quad}                  \tag{5}
$$
所以在同一邻域内，剩余矩阵的半迹也有负值，且
$$
         \mathbb E_w\left(-\tfrac12\operatorname{tr}\mathsf B\right)_+
                        \ge m_0/12-o(1).
$$
这里 $z_+=\max(z,0)$。矩阵下界使用了实际标签对同一 $b$ 的关系。没有把它们替换成独立随机变量。

**第一步，排除所有可能命中的端点。** 由 $U$ 支撑，$x=n/N$ 和 $z=l/N$ 必分别位于
$$
                (0.96,1.05),\qquad (1.21,1.31).
$$
这是因为 $z-x\in(1/4,13/50)$，$z/x$ 在 $5/4,63/50$ 之间并容许 $O(1/N)$ 误差。两段总长 $0.19$。删去所有上述区间内整数 $r$ 对应的 $\|f(r)-b\|<3/(2N)$，所删测度至多
$$
                            3\cdot0.19+o(1).
$$
具体做法是用固定光滑上包络盖住两横段，积分任意接近 $0.19$。对 $|v|\le3/(2N)$，单端窗稿式 (1) 用 $H=1/w$ 和 $\widehat W_0$，给出 $N^{-1}\sum_r \omega_w(f(r)-v)$ 在这两个横段上的上极限至多 $0.19$，一致于 $v$。再对 $v$ 积分。该步单独还允许 $w=N^{-39/58}\ln N$。

在保留部分，因 $\ell_r<1/(2N)$，所有插值后的位置都距整数至少 $1/N$。包括重建的 $\xi_d-b$，所以 $\mathsf M,\mathsf M_1,\mathsf M_2$ 均半负定。

**第二步，控制保留部分的完整矩阵大小。** 对任意 $t$，有
$$
               \sum_d a_d\omega_w(\xi_d-t)=mN+o(N) .
$$
按 Fourier 展开，用[二维格稿式 (3)](2026-12-31-residual-lattice.md)控制 $0<|k|\le N^{1/3}$ 得 $O(N^{5/6}/w)=o(N)$，更高频用快速衰减。故保留部分上 $\|\mathsf M\|$ 的积分（不再归一化）至多
$$
 \begin{split}
 (mN+o(N))\int_{\|t\|\ge 1/N}\frac{2}{L^2\sin^2(\pi t)}\,dt
  &=(mN+o(N))\frac{4\cot(\pi/N)}{\pi L^2}\\
  &=\left(\frac{3}{4\pi^2}+o(1)\right)m_0 .
 \end{split}
$$
这里负核满足 $|A_L(t)|\le 1/(L^2\sin^2(\pi t))$，秩一矩阵范数为 2。再排除 $\|\mathsf M\|>m_0/2$，至多损失 $3/(2\pi^2)+o(1)$。余下测度至少 $1-0.57-3/(2\pi^2)-o(1)>1/4$。由 (1)
$$
        \mathsf B=\mathsf M-\mathsf M_1-\mathsf M_2+m_0 I_2+o(1)
                       \succeq (m_0/2-o(1)) I_2 .
$$
这是 (5) 第一部分。

**第三步，计算平均。** 第二步的平滑计数乘 $\mathcal K_L(t)$ 后积分，利用 $\int\|\mathcal K_L\|\ll1/N$ 及 $\int\mathcal K_L=p_0I_2$，得 $\mathbb E_w\mathsf M=m_0 I_2+o(1)$。两条轴各自取期望，非零总频率在 $c_*R$ 以下无驻点，以上由 $\widehat W_0(wk)$ 快速衰减，只留下同一原点。代入 (1) 得 $\mathbb E_w\mathsf B=o(1)$。半迹正负部的结论随之成立。

## 下一步

后续[频率条带稿](2026-12-31-cell-strips.md)式 (4)、(5) 处理两轴与较宽条带的联合修正。[整数格号稿](2026-12-31-cell-joint.md)式 (11) 给出新的符号目标。[整数余量稿](2026-12-31-cell-modulus.md)的同余分布只达到较小的模数。

(5) 允许每层的位移不同，既不提供固定相位 0 的符号，也不否定该相位的严格上极限。它否定了把删线后的矩阵在所有邻近位移下统一估为 $o(1)$ 的设想。还需在 $b=0$ 控制 $\mathsf B$ 相对两条轴及常数 $m_0$ 的**联合**符号，尤其是没有小截距关系的高频对。没有证明 (2)。

若 (2) 成立，则由 (1) 沿无穷多所选层有 $\lambda_{\max}(\mathsf M)$ 大于固定正常数。[频带稿第 2.1 节](2026-12-31-residual-bands.md)在相位 0 给出两个时间均在 $(1/8,7/8)$ 的命中，原题上端严格，$P_N\gg N^2$，左端 $n>N/\sqrt2$ 无界。以上仅为条件推论。
