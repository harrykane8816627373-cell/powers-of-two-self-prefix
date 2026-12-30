# 2026-12-31　两端驻相位置分离时的格和

## 要验证的命题

基线 `08600ac`。这是[双端频率直线稿](2026-12-31-affine-lines.md)的振荡估计。沿一条频率直线求和后，一个坐标是倍数，另一个坐标是同一倍数乘 $\alpha$ 后的偏差。两端的偏差不能当作独立变量。本篇检查正负端点频率接近抵消时的退化，使用[同阶单频稿](2026-12-31-carriers.md)的局部积分法，另行计入两个格距不同的情形。

## 前提与证据

设 $\Lambda$ 为余体积 1 的二维格，原格和对偶格的最短非零向量均有固定正下界。允许平移 $\Lambda$ 任意距离。令 $z=(u,v)$，振幅 $V$ 光滑，支撑以及稍大邻域满足
$$
    |u|, |v|, |v-d_0|, |d_0|\asymp1,\qquad
    (v-d_0)/v\in I\Subset(0,1).
$$
允许 $u,v$ 为负。取实数 $r',s'$，$\max(|r'|,|s'|)=1$，$\mathcal A=|r's'(r'+s')|>0$，定义
$$
 \phi_\eta=c\left\{
 r'u\ln|v/u|+s'(u-\eta)\ln|(v-d_0)/(u-\eta)|
 \right\},\qquad c=1/\ln10 .
$$
对 $T,P>0$ 记
$$
 B=P/T^2,\quad B_0=\max(1,B),\quad
 \mathcal R=\frac{P/T}{B_0^2}\le T .
$$
当 $T$ 有固定正下界且 $|\eta|$ 充分小，$|\eta|\mathcal R^{1/3}=o(1)$ 时，对任意实线性函数 $\ell_0$ 及平移 $\gamma$，
$$
 \boxed{\quad
 \left|T^{-2}\sum_{z\in(\Lambda+\gamma)/T}
          V(z)e(P\phi_\eta(z)+\ell_0(z))\right|
 \ll \mathcal A^{-1/4}\mathcal R^{-1/3} .\quad}                    \tag{1}
$$
此为部分结果证明稿。常数只用支撑条件、格的界及振幅有限阶光滑半范数。$\mathcal R$ 有界时直接按点数估计，以下假设其充分大。

## 结果一　符号敏感的判别式

对 $w=(a,b)$ 在固定环 $1/2\le|w|\le3$ 内，设
$M=\nabla^2[(w\cdot\nabla)\phi_0]/c$，$F=\det M$。记 $X=1/v,Y=1/(v-d_0)$，则
$$
 M=\begin{pmatrix}Aa&Cb\\ Cb&Ca+Db\end{pmatrix},\qquad
 A=(r'+s')/u^2,\quad C=-(r'X^2+s'Y^2),\quad
 D=2u(r'X^3+s'Y^3).
$$
矩阵至少有一个元素绝对值一致远离零。这一点允许 $\mathcal A=0$ 的极限参数。若 $C\ne0$，全零会先迫使 $b=0$ 再迫使 $a=0$。若 $C=0$，由于 $X/Y\in I$，必有 $A,D$ 均非零。由紧性得结论。

作为 $(a,b)$ 的二次型，$F=ACa^2+ADab-C^2b^2$ 的判别式为
$$
 \begin{split}
 \Delta&=A^2D^2+4AC^3\\
 &=\frac{4(r'+s')r's'}{u^2}(X-Y)^2
       \{r'X^3(X+2Y)+s'Y^3(Y+2X)\}.                              \tag{2}
 \end{split}
$$
异号时不能把大括号内两项改成绝对值。令 $t=X/Y=1-d_0/v$，则大括号为
$$
       Y^4(1+2t)(r'J(t)+s'),\qquad
       J(t)=\frac{t^3(t+2)}{1+2t},\quad
       J'(t)=\frac{6t^2(t+1)^2}{(1+2t)^2}.
$$
在 $I$ 内 $J'$ 和 $|dt/dv|$ 都有正下界。若 $|r'|$ 很小则 $|s'|=1$ 主导，否则沿 $t$ 换元。故 $\int |\Delta|^{-1/2}\,du\,dv\ll\mathcal A^{-1/2}$。

具体地，固定 $z$，二次型矩阵的行列式为 $-\Delta/4$。在单位量级的环内，$|F|\le h$ 的面积 $\ll h/\sqrt{|\Delta|}$。同号特征值时由椭圆面积得到。异号时设特征值模为 $L_1\ge L_2>0$，旋转后用极角，条件化为 $|(L_1+L_2)\sin^2\theta-L_2|\ll h$。若 $h$ 小于 $L_2$ 的小常数倍，过零处导数 $\asymp\sqrt{L_1L_2}$。否则用 $O(\min(1,\sqrt{h/L_1}))$ 即够。忽略 $\Delta=0$ 的零测切片再积分，得到
$$
         \operatorname{vol}_{z,w}\{|F|\le h\}
                        \ll\mathcal A^{-1/2}h .                    \tag{3}
$$

## 结果二　同时计数两个格距

取 $J_*=\mathcal R^{1/3}$。对 (1) 左端 $S$ 作格平移平均并用 Cauchy，
$$
 |S|^2\ll J_*^{-2}+J_*^{-2}
               \sum_{\lambda\in\Lambda,\ 0<|\lambda|\le2J_*}|C_\lambda|.
$$
$C_\lambda$ 是同一归一化下被加函数平移 $\lambda/T$ 后乘原函数共轭的和。每个差的重数 $O(J_*^2)$，可用的平移数 $\gg J_*^2$。按 $l\le|\lambda|<2l$ 分二倍段，从固定正下界起。写 $w=\lambda/l,\ \mu=Pl/T$ 和
$$
    g(z)=\frac{\phi_\eta(z+\lambda/T)-\phi_\eta(z)}{l/T}.
$$
有 $\nabla^2g=cM+O(|\eta|+l/T)$，误差为 $o(1/l)$，因 $J_*^2/T\le T^{-1/3}$。线性项差为常数。对 $C_\lambda$ 作 Poisson 变换，平移格只产生模长 1 的因子。对偶积分相位为 $\mu(g(z)-p\cdot z)$，$p=\zeta/(Bl),\ \zeta\in\Lambda^\vee$。

按[同阶单频稿式 (5)](2026-12-31-carriers.md)用尺度 $\mu^{-1/2}$ 的小片线性化，单个积分的模至多
$$
       C_m\int (1+\sqrt\mu|\nabla g-p|)^{-m}\,dz                     \tag{4}
$$
积分取固定稍大紧集，$m$ 取足够大。因 $\sqrt\mu=B_0\sqrt{\mathcal R l}\gg B_0 l$，$p$ 间距 $\gg1/(B_0 l)$，若一片的梯度像在边长 $d_1,d_2$ 的旋转矩形里，耗去一半指数求和的代价为
$O((1+B_0 l d_1)(1+B_0 l d_2))$。这是对矩形的 $2^j/(B_0l)$ 邻域按格距装不交圆盘后乘衰减求和。另一半指数留给每个 $p$ 的积分。

### 2.1 行列式很小的部分

当 $|F|\le1/l$，在 $z$ 内取边长 $\epsilon/(B_0 l)$ 的方格，$\epsilon$ 足够小。由矩阵元素的下界，某个梯度分量沿一个坐标的偏导在整格上绝对值 $\gg1$。该坐标换元，另一坐标取区间长度。梯度像直径 $O(1/(B_0l))$，所以每格对所有 $p$ 合计 $\ll1/(B_0 l\sqrt\mu)$。在 $w$ 方向则给每点配半径小常数乘 $1/l$ 的不交盘。因 $F$ 的导数有界，(3) 给出格与平移对至多
$$
                O(\mathcal A^{-1/2}(B_0l)^2l^2/l).
$$
乘回再除以 $l^2$，得 $O(\mathcal A^{-1/2}B_0/\sqrt\mu)$。若仍在 $z$ 内用边长 $1/l$，这里会损失一个可随层增大的 $B_0$。

### 2.2 其余部分

按 $h<|F|\le2h$ 分档，$h\ge1/l$，取边长 $\epsilon h$ 的方格。挑格内满足条件的点，中心矩阵的最小奇异值 $\asymp h$。由误差界及导数界，片内 Hessian 距此矩阵（含常数 $c$）小于最小奇异值的一半。于是梯度在片内单射，Jacobian $\gg h$。梯度像由一阶展开落入 $O(h)$ 乘 $O(h^2)$ 的旋转矩形。换元后用 (4)，单格合计
$$
             \ll\frac{(1+B_0lh)(1+B_0lh^2)}{\mu h}.
$$
由 (3) 格与平移对至多 $O(\mathcal A^{-1/2}l^2/h)$，除以 $l^2$ 后每档至多
$$
     O\left(\mathcal A^{-1/2}
             \left(\frac{B_0l}{\mu h}+\frac{B_0^2l^2h}{\mu}\right)\right).
$$
两项按 $h$ 均为几何级数，合计 $\ll\mathcal A^{-1/2}B_0^2l^2/\mu$。若 $l$ 有界，只需用第 2.1 节的一坐标估计覆盖整个支撑。

综上
$$
 l^{-2}\sum_{l\le|\lambda|<2l}|C_\lambda|
       \ll \mathcal A^{-1/2}
       \left((\mathcal R l)^{-1/2}+l/\mathcal R\right).
$$
最后乘 $(l/J_*)^2$ 按段求和，得 $|S|^2\ll\mathcal A^{-1/2}\mathcal R^{-2/3}$，这就证明了 (1)。

## 下一步

(2) 在 $r'+s'=0$ 上恒为零。不能把 (1) 直接延到反平行方向。这一条直线由[双端频率直线稿](2026-12-31-affine-lines.md)中原来的 $S_k$ 和端点正方形交集处理。坐标轴上有一个端点根本不振荡，要另算。
