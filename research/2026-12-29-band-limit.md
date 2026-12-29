# 2026-12-29　行列式频带下端的正主项与失效区间

## 要验证的命题

基线 `ccb689b`。证明[频带稿](2026-12-29-band.md)式 (5) 第二行，即 $B_-=R^{1+\eta}$ 时 $S_N(B_-)=D_2+o(1)$。这个主项在相位 0 也成立。它只属于平滑截断后的部分，原始计数还要加上频带中的余项。

## 前提与证据

使用[精确平移稿](2026-12-29-band-shift.md)式 (3) 至 (5) 和[固定相位计数稿式 (A)](2026-12-29-tangent-law.md)。若后者的行和估计有缺口，下文最后的求和结论需要撤回。前两节是独立的积分估计。记 $Z=R^{2\eta}$，则
$$
 a=R/B_-=R^{-\eta},\qquad
 \Lambda=R/Z,\qquad z_{n,m}/\Lambda=ZH(f(n)+\theta-m).
$$
相位窗口从 $1/N$ 转到 $1/(ZH)$，正是可以调用旧稿的原因。$\Phi=\widehat\chi$ 在 0 有至少 16 阶零点，$\widehat w_1,\widehat w_2$ 也至少有 16 阶零点。

## 结果一　沿频差伸缩

在平移稿的 $U_B$ 中令 $r=\Lambda(\xi-\nu),\ \nu=\xi-r/\Lambda$。写 $u_n=u+t/R$。精确得到
$$
 \Lambda U_B(t,u_n,\Lambda s)=
 \int_{\mathbb R} e(rs)G_R(r;t,u)\,dr ,
$$
$$
 G_R=\iint^\# \Phi(h)\widehat w_1(\xi)\overline{\widehat w_2(\nu)}
 V(t-ah\nu)V(t-ah\xi)
 e(-r\xi\nu F_B(h,\xi,\nu;u_n))\,dh\,d\xi . \tag{1}
$$
仍保留平移稿在 $h,\xi,\nu$ 的三个光滑截断。对固定 $r$，$\nu\to\xi$，得到极限
$$
 G_R(r;t,u)\longrightarrow V(t)^2 G(r;u),\qquad
 G(r;u)=\iint \Phi(h)\widehat w_1(\xi)\overline{\widehat w_2(\xi)}
 e(-r\,c h^2\xi^2/(2u^2))\,dh\,d\xi .
 \tag{2}
$$

### 为什么能在整个实轴反演

对 $j=0,1,2$，下述界在 $t\in I$、规定的 $u$ 区间上一致：
$$
 |\partial_r^j G_R|\ll(1+|r|)^{-3}. \tag{3}
$$
求导时 $r\partial_r\nu=-(\xi-\nu)$，因此求导指数中的 $r$ 不会产生无法控制的增长。每次求导至多用掉 $\widehat w_2$ 的一个零点阶数。除去指数后，其余因子及所需的 $h$ 导数由 Schwartz 包络乘固定多项式控制，因 $|h|,|\xi|,|\nu|\le2R^\beta$，分母 $(1-sh\xi/(Bu_n)),(1-sh\nu/(Bu_n))$ 均在 $1+o(1)$ 内。系数中的 $s$ 此处是有理积分里的变量，取值在 $[0,1]$。

对 $|r|\ge1$ 在 $h$ 变量分部积分三次。由平移稿式 (4)，
$$
 \partial_h F_B=h\,L_B,\qquad L_B=c/u_n^2+o(1),
$$
且 $L_B$ 及其倒数所需的固定阶导数一致有界。每步提出 $(r\xi\nu)^{-1}$ 并将振幅替换为常数倍的 $\partial_h(\mathrm{amplitude}/(hL_B))$。三步在 $h=0$ 最多损失 6 阶，在 $\xi,\nu=0$ 各损失 3 阶。求导后的零点阶数足够，故在两条半轴上没有端点项，剩下的绝对积分一致有界。可先排除 $\xi\nu=0$ 的零测集再积分。$|r|<1$ 直接估计。这证明 (3)。

在任意固定 $r$ 区间上，(1) 及其前两阶导数一致收敛到 (2) 及相应导数。先在 $h,\xi$ 的紧集上验证，再由 Schwartz 衰减去掉尾部即可。结合 (3) 得相应的 $L^1(dr)$ 一致收敛。令
$$
 P_u(s)=\int e(rs)G(r;u)\,dr .
$$
对误差直接反演及两次分部积分，得到
$$
 U_B(t,u_n,z)=\Lambda^{-1}
 \left(V(t)^2 P_u(z/\Lambda)+
 \frac{o(1)}{1+(z/\Lambda)^2}\right). \tag{4}
$$
这里的 $o(1)$ 是一致上界。对每个点单独取极限，不能替代这个加权估计。

## 结果二　极限核只在一侧有支撑，但必有负值

式 (2) 中关于 $r$ 的 Fourier 反演等价于把测度
$$
 \Phi(h)\widehat w_1(\xi)\overline{\widehat w_2(\xi)}\,dh\,d\xi
$$
沿 $(h,\xi)\mapsto c h^2\xi^2/(2u^2)$ 推到实轴。这可以先对任意 Schwartz 测试函数积分来验证。(3) 保证它有连续密度 $P_u$，并且 $|P_u(s)|\ll(1+s^2)^{-1}$。同时把 $\xi$ 与 $-\xi$ 配对可知它是实数。故
$$
 P_u(s)=0\quad(s<0),\qquad
 \int P_u(s)\,ds=G(0;u)=\int w_1w_2=\int w^2>0 . \tag{5}
$$
最后一步还用了 $\int\Phi=1$ 以及 Parseval。各阶绝对矩都有限，由原测度的 Schwartz 衰减可见。对每个整数 $m\ge1$，
$$
 \int s^m P_u(s)\,ds
 =\left(\frac{c}{2u^2}\right)^m
 \left(\int h^{2m}\Phi(h)\,dh\right)
 \left(\int \xi^{2m}\widehat w_1(\xi)\overline{\widehat w_2(\xi)}\,d\xi\right)=0.
$$
因为 $\chi$ 在 0 附近恒为 1，第一括号中的矩因子为零。特别是，连续的 $P_u$ 在正半轴必有正值和负值。否则总质量严格为正与一阶矩为零不可能同时成立。因而不能仅用 $s>0$ 侧有很多点就给出加权和的正下界。

## 结果三　把积分估计用于相位 0

取平移稿式 (3) 的近似点，记 $s=ZH(f(n)+\theta-m)$。对位于 $W$ 的支撑和 $t\in I$ 中、$|s|\le A$ 的点，固定相位计数稿给出
$$
 \#\{\text{这些点}\}\ll (R/Z)A=\Lambda A\qquad(1\le A\le c_*Z). \tag{6}
$$
具体地，取略大的光滑上包络，令旧稿 $\rho=200 A/Z$，归一化后的自变量绝对值至多 $1/200$。因 $c_*=1/1000$ 和 $4\eta<\delta_0$，有 $T^{-\delta_0}\le\rho\le1$。旧稿的 $\delta_0$ 可取为下文对各测试函数共同适用的一个指数，常数允许依赖已固定的函数。由 (6) 二倍分解，$\Lambda^{-1}\sum(1+s^2)^{-1}=O(1)$，且 $|s|>A$ 的部分是 $O(1/A)$。这既允许在 (4) 中求和，也允许去掉 $P_u$ 的尾部。

现在先固定 $A$。在 $|s|\le A$ 的紧区间上用光滑截断，再以有限个乘积 $\varphi_i(x,y)V(t)^2\psi_i(s)$ 一致逼近 $W(x,y)^2V(t)^2P_{cx/y}(s)$ 的截断版本。由 (6)，归一化求和的误差由一致误差乘一个只依赖紧集的常数控制。对每个乘积使用旧稿式 (A)。若 $\psi_i$ 支撑不在 $(-0.01,0.01)$，取一个足够大的**固定** $C$，改用 $\rho=C/Z$ 与测试 $\psi_i(C\,\cdot)$，雅可比和主项中的 $C$ 相消。变号函数通过固定光滑上包络拆成两个非负测试。固定紧集在大 $R$ 时自动落入 (3) 的近似范围。先取 $R\to\infty$，再取逼近误差趋零，最后令 $A\to\infty$。由 (4) 至 (6) 得
$$
 S_N(B_-)=\frac1{\zeta(2)}
 \iint W(x,y)^2\,dx\,dy \int V(t)^2\,dt\int w(s)^2\,ds+o(1).
$$
这一步适用于 $\theta=0$。没有把几乎处处的断言代入单点。

## 下一步

若将 $B_-$ 增大，首先失去的是 (6) 对 $\rho$ 的范围，而不是 (1) 的精确性。在 $\Lambda$ 有界时还会失去 $\nu=\xi-r/\Lambda\to\xi$，这时不能把 (1) 换成 (2)。尤其在 $B\asymp Q$ 的过渡区，必须保留两个频率的相互作用。另一种思路是对一串相邻尺度的 (1) 同时求和，在 $z=N(f(n)-m)$ 的实际整数序列上研究负部。单独延长正半轴内的近似点计数不足以处理 (5) 后面的变号。
