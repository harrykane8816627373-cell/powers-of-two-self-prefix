# 2027-01-01　用三次根展开寻找超过四分之三的固定相位实例

## 要验证的命题

基线 `949445d`。给定很长的位数，能否直接计算两个根附近的候选，而不在长度超过 $10^{900}$ 的区间上反复用对数判号？下文给出一个快速提议办法和一个充分条件。它只检查切点上方的一些层，**不能用于排除一整个区间**。无根层见[单高度稿](2027-01-01-single-height.md)。

## 前提与证据

乘数为 1。沿用[双根公式](../docs/01-distance.md)及[指定区间选斜率的做法](2027-01-01-cosets.md)。令
$$
 \alpha=\log_{10}2,\quad c=1/\ln10,\quad X=c/(\alpha-p/q),\quad
 \sigma=cq(1-\ln X),\qquad h_0=\lceil\sigma+1/2\rceil ,
$$
其中 $q>0$，$p/q$ 既约且严格小于 $\alpha$。对 $h=h_0+i,\ i\ge0$，置
$$
 \delta=(h-\sigma)/(cq)>0,\qquad w=\sqrt{2\delta},\qquad
 Y_h(t)=\exp(t/X-h/(cq)).
$$
在 $k\equiv-p^{-1}h\bmod q$ 上，$Y_h(k)=2^k10^{-m}$，$m=(pk+h)/q$。换层要同时更新余数和 $\delta$。

## 结果一　两个根的显式近似

对 $\varepsilon=\pm1$，记 $r_\varepsilon$ 为 $Y_h(t)=t$ 在 $X$ 相应一侧的根。对 $\delta\downarrow0$ 定义
$$
 \widetilde r_\varepsilon
 =X\left(1+\varepsilon w+\frac{w^2}{3}
                     +\frac{\varepsilon w^3}{36}\right),\qquad
 r_\varepsilon=\widetilde r_\varepsilon+O(Xw^4).                  \tag{1}
$$
验算时，在 $z=t/X-1$ 中解 $z-\ln(1+z)=w^2/2$。把 $z=\varepsilon w+A w^2+\varepsilon Cw^3$ 代入，三次项为 $\varepsilon(A-1/3)w^3$，四次项为 $(C+A^2/2-A+1/4)w^4$，故 $A=1/3,C=1/36$。余项 $O(w^5)$，真根和近似根都在该侧 $|z|\asymp w$ 处，导数的绝对值 $\asymp w$，由中值定理得 (1)。左右根的二次修正同号。

对某侧取近似根外侧第一个同余点 $k$，令 $d_\varepsilon=\varepsilon(k-\widetilde r_\varepsilon)\in[0,q)$。近似根可能跨过格点，提议后仍须独立验证。由真根处 $Y_h'-1=r_\varepsilon/X-1$，在离真根 $o(X)$ 内 $Y_h''=O(1/X)$，
$$
 Y_h(k)-k=w d_\varepsilon+
 O\left(w^2 d_\varepsilon+Xw^5+\frac{d_\varepsilon^2}{X}\right) .   \tag{2}
$$
这里假定 $q=o(X)$。将 $O(Xw^4)$ 的根误差放入一次项给 $O(Xw^5)$，放入二次余项的平方部分至多 $O(Xw^8)$。

## 结果二　一个可检验的充分条件

考虑 $q\to\infty,\ X=q^{2+o(1)}$ 的方向，固定 $\nu>0$，取 $1+i\le q^{1/5-\nu}$。这类尺度可由[曲线周期输入](2027-01-01-periods.md)作用于下方渐近分数得到，或直接在条件中指定。若 $B$ 为 10 的非负整数次幂且 $1\le B\le q^{1/2}$，只考察 $w d_\varepsilon\le B$ 的点，则 (2) 的绝对误差为 $o(B)$。确实
$$
 w^2d_\varepsilon\le wB,\quad Xw^5\ll q^{-5\nu/2+o(1)},\quad
 \frac{d_\varepsilon^2}{X B}\le\frac{B}{Xw^2}\ll q^{-1/2+o(1)} .
$$
取固定 $0<\lambda<1/2$。若某个提议满足
$$
       \lambda B\le w d_\varepsilon
           \le B-(k\bmod B)-\lambda B,                            \tag{3}
$$
则充分大时 $0<Y_h(k)-k<B-(k\bmod B)$，一定给出共同前缀。对于 $B=1$，(3) 即为完整匹配的充分条件。若无穷多个方向通过，则 $k\sim X\to\infty$。**尚未证明这样的方向无穷多。**

设 $1+i\asymp H$，(3) 要求的归一化距离至多 $O(B/\sqrt{qH})$。若 $B=q^{1/2-\eta}$，这个宽度只有 $O(q^{-\eta}/\sqrt H)$，观察到许多方向上的实根无法保证某个同余点落入。特别地，不能把 $H$ 个位置假设成独立的圆周点。对完整匹配，沿下方渐近分数只取上述少量层甚至会触及[窄层的测度障碍](../docs/01-distance.md)第 5 节。它不能用作覆盖所有真解的路线。

## 下一步

[有限程序](../root_series.py)按 (1) 形成候选，再用整数幂的上下包围和对数区间独立检查。候选搜索使用有限精度的近似和预筛，不以渐近展开作边界证书。现有[复算结果](2027-01-01-suffix-checks.md)覆盖所有 $4\le d\le200$，另有 $d=500,1000$。尝试扩大范围时，可分别记录 (3) 中的有向距离和末位余量。若目标是全解而非找一个长前缀，还需保留无根层和远离切点的层。
