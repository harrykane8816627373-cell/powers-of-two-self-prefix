# 2026-12-31　双端频率公共补集中的有理方向与整数截距

## 要验证的命题

基线 `08600ac`。固定相位 0，沿[二维格稿](2026-12-31-residual-lattice.md)选取的无界二进制子列，在 $L=32N$ 时尝试证明
$$
                    \limsup (D_{\rm out}+|C_L|)>-m/192.
$$
以下证明公共补集中一族**整条仿射直线**的合计为 $o(1)$。包括两端频率异号而大小不同的情形。严格下界仍然缺失。[坐标轴与余项稿](2026-12-31-affine-axes.md)给出余项必须达到的阈值及位移检验。

## 前提与证据

使用[两端频率稿](2026-12-31-endpoint-square.md)式 (1) 至 (6) 的记号。$\alpha=\log_{10}2,\ c=1/\ln10,\ e(t)=\exp(2\pi i t)$，$R=\sqrt N$。$N$ 为不超过 $Q^2$ 的最大二次幂，$Q$ 为 $\alpha$ 的上方渐近分数的下一分母。取
$$
 H=\lfloor N^{39/58}/\ln N\rfloor,\qquad
 K=\lfloor N^{1/6-\beta}\rfloor,\qquad 0<\beta<1/6.
$$
$W$ 为实偶光滑函数，在 $[-1,1]$ 上为 1，紧支撑于 $(-2,2)$。$P_{p,q}=W(p/H)W(q/H)$，$Q_k=W(k/K)$。记
$$
 \begin{split}
 X_j(\tau)&=f(j)-\tau\ell_j,\qquad f(j)=j\alpha-c\ln j,\quad \ell_j=c\ln(1+1/j),\\
 \Delta&=\ell_n-\ell_l,\qquad
 B_\tau=U((l-n)/N,c\ln(l/n)-\tau\Delta)\chi(\tau),\\
 T_{p,q}&=\sum_{N/2<n<l<2N}\Delta\int_0^1 B_\tau e(pX_n(\tau)+qX_l(\tau))\,d\tau .
 \end{split}
$$
$U,\chi$ 为二维格稿中固定的非负光滑窗，$m=\int U\int\chi>0$。特别地，非零权强制 $n/l$ 留在 $(0,1)$ 内的固定紧区间。用[频带稿](2026-12-31-residual-bands.md)的 $A_L=\sum_j p_j e(jt)$，定义
$$
 b_\sigma(p,q)=(1-P_{p,q})(1-Q_{p+q})p_{p+q-\sigma}T_{p,q},
               \qquad \sigma=0,4L .
$$
两种中心的总和分别为 $D_{\rm out},C_L$。下文可额外乘 $e(-b_0(p+q))$，估计对实数 $b_0$ 一致。原问题始终取 $b_0=0$。

## 结果一　单条直线

设 $r>0,\ s\ne0$ 为互素整数，$r+s\ne0$，$h$ 为整数，
$$
 M=\max(r,|s|),\quad a=\min(r,|s|),\qquad |rs|(1+|h|)\le N^{1/6}.
$$
则对两个中心一致有
$$
 \boxed{\quad
 \left|\mathcal L_\sigma(r,s,h)\right|
  :=\left|\sum_{sp-rq=h}b_\sigma(p,q)\right|
   \ll N^{-1/6}\left(\frac a{|r+s|}\right)^{1/4} .\quad}             \tag{1}
$$
去掉两个截断因子而排除 $(0,0)$，仍有同一估计。先合并一条线上的不同频率，最后才取模。证明中的格和估计见[配套几何稿](2026-12-31-affine-geometry.md)。

### 1.1 尺度与驻相

写 $p=rg,\ q=sg-h/r$，其中 $g$ 走 $\mathbb Z$ 的一个陪集。按 $|g|\asymp G$ 光滑二倍分段，记
$$
             P=MG,\qquad T=G/R,\qquad t=P/N .
$$
以下 $P$ 无下标。因 $\max(|p|,|q|)>H$ 且 $|p+q|\le6L$，有
$$
 P\gg H,\quad G\gg H/N^{1/6}\gg R,\quad
 |p|\asymp rG,\quad |q|\asymp |s|G,\quad
 |p+q|\asymp |r+s|G\ll N .
$$
用到 $39/58-1/6=1/2+1/174$。在整段上 $Q_{p+q}=0$。若一段中系数处处为零直接略去，其余整段都有 $|r+s|G\ll N$，包括下一步去掉核系数之后。

记 $x=n/N,y=l/N$，可在固定紧盒上光滑截断。振幅
$$
 V_{p,q}(x,y)=N\Delta\int B_\tau
                         e(-\tau(p\ell_n+q\ell_l))\,d\tau
$$
及其任意固定阶 $x,y,g/G$ 导数为 $O_D((1+t)^{-D})$。确实，$t$ 充分大时 $p,q$ 必异号且模长可比，
$p\ell_n+q\ell_l=p\Delta+(p+q)\ell_l$ 的模长 $\gg t$，对 $\tau$ 反复分部积分。$1-P_{p,q}$ 及分段函数在 $g/G$ 方向导数有界。核系数用
$$
 Np_{p+q-\sigma}=\int_0^1 NA_L(z)e((\sigma-p-q)z)\,dz,\qquad
                      \int_0^1 N|A_L|\ll1
$$
提出，只需允许 $g$ 的任意线性相位。这避免了在三角卷积的折点求高阶导数。

剩余的整数和归一化为 $N^{-2}\sum_{n,l}$。对两变量作 Poisson 求和，令 $i,j$ 为整数指标，$\delta_p=p\alpha-i,\delta_q=q\alpha-j$。积分相位为
$$
 N\delta_p x-cp\ln(Nx)+N\delta_q y-cq\ln(Ny).
$$
只有
$$
     x_*=\frac{cp}{N\delta_p},\qquad y_*=\frac{cq}{N\delta_q}          \tag{2}
$$
在稍大正紧区间时需要保留。每个 $g$ 至多 $O((1+t)^2)$ 对。区间外至少一坐标的一阶导数模长 $\gg |p|+N|\delta_p|$ 或 $\gg |q|+N|\delta_q|$，在该坐标反复分部积分，另一坐标若也远离则同样处理。按两个整数尾求和后为任意次小量。

在候选区内主项为
$$
 \frac{x_*y_*\,V_{p,q}(x_*,y_*)}{c\sqrt{|pq|}}\,
 e\left(cp(1-\ln(Nx_*))+cq(1-\ln(Ny_*))
                  +\frac{\operatorname{sgn}p+\operatorname{sgn}q}{8}\right).
                                                                    \tag{3}
$$
单对余项 $\ll_D(1+t)^{-D}/(G\sqrt{|rs|}\,aG)$。将紧盒振幅展开为两个单变量截断乘 Fourier 基，每个坐标用一维驻相首项和 $O(|p|^{-3/2})$ 或 $O(|q|^{-3/2})$ 余项。半范数对基频的多项式损失由振幅系数吸收。此处不对余项再差分。合计 $O(G)$ 个 $g$ 和全部候选，增大 $D$ 后每段余项 $\ll (1+t)^{-D}/(aG\sqrt{|rs|})$，按段合计 $O(N^{-1/2})$。

### 1.2 整数指标的精确关系

写
$$
 i=rb+A,\qquad j=sb+B,\qquad 0\le A<r,\qquad d=rB-sA .
$$
此处 $b$ 是整数商，与前述可选公共位移无关。$d$ 逐个确定 $A,B$，由 $s$ 模 $r$ 可逆可知。特别地
$$
          q\delta_p-p\delta_q=pj-qi=dg+(h/r)i .
$$
两个驻点来自同一组整数。取
$$
 u=g/G,\quad v=\frac N G(g\alpha-b-A/r),\quad
 d_0=\frac{N(d+h\alpha)}{Grs},\qquad \eta=\frac{h}{rsG}.
$$
则 $\delta_p=rGv/N,\ \delta_q=sG(v-d_0)/N$，从而
$$
 x_*=cu/v,\qquad y_*=c(u-\eta)/(v-d_0),\qquad
          (v-d_0)/v=(1-\eta/u)x_*/y_* .                             \tag{4}
$$
最后一项在 $(0,1)$ 的固定紧区间。故 $|u|,|v|,|v-d_0|,|d_0|\asymp1$，
$$
         |d+h\alpha|\asymp |rs|G/N .
$$
只需 $O(1+|rs|G/N)$ 个整数 $d$。$h=0$ 时 $d=0$ 被排除。$h\ne0$ 时不可把 $d+h\alpha$ 换成一个必有固定下界的数。

固定 $d$ 后，$(u,v)$ 走格
$$
              \Lambda=\{(k/R,R(k\alpha-b)):k,b\in\mathbb Z\}
$$
平移后再除以 $T$。由二维格稿式 (2)，原格和对偶格均有一致正的最短长度下界。由 (3)、(4)，除去线性项及常数，主相位恰为
$$
 P c\{(r/M)u\ln|v/u|+(s/M)(u-\eta)\ln|(v-d_0)/(u-\eta)|\}.
$$
提出 $(1+t)^{-D}/(G\sqrt{|rs|})$ 后振幅的固定阶半范数一致有界。这里 $V$ 在两端实际支撑外光滑为零，故可将求和扩到整个平移格。

### 1.3 从格和回到直线

取[配套几何稿式 (1)](2026-12-31-affine-geometry.md)的参数
$$
 \mathcal A=\frac{|rs(r+s)|}{M^3},\quad
 B_0=\max(1,P/T^2),\qquad \mathcal R=\frac{P/T}{B_0^2}.
$$
有 $P/T=MR,\ P/T^2=MN/G\gg1$，于是
$$
 |\eta|\mathcal R^{1/3}\le (N^{1/6}/G)(MR)^{1/3}=o(1),\qquad
 \mathcal R^{-1/3}\ll M t^{-2/3}N^{-1/6}.
$$
$\mathcal R$ 小时允许平凡界。乘上格点归一化、振幅及整数 $d$ 的个数，单段主项至多
$$
 \begin{split}
 &\ll (1+t)^{-D}(1+|rs|G/N)\frac{T^2}{G\sqrt{|rs|}}\,
               \mathcal A^{-1/4} M t^{-2/3} N^{-1/6}\\
 &= (1+t)^{-D}N^{-1/6}\mathcal A^{-1/4}
             \left(\frac{t^{1/3}}{\sqrt{|rs|}}
                       +\frac{\sqrt{|rs|}}M t^{4/3}\right).
 \end{split}
$$
两项按 $t$ 二倍求和均有界，且 $1/\sqrt{|rs|}\le\sqrt{|rs|}/M$。再用
$\mathcal A^{-1/4}\sqrt{|rs|}/M=(a/|r+s|)^{1/4}$ 即得 (1)。

### 1.4 补回小频率

$|p+q|\le 2K$ 时由直线方程两坐标至多 $2MK+|h|=o(R)$。所以去截断只须处理 $\max(|p|,|q|)\le 2H$。若一坐标为零且另一非零，则非零者至多 $|h|$。由[两端频率稿式 (3)](2026-12-31-endpoint-square.md)，只要有一个非零频率小于足够小的常数乘 $R$，就快速衰减。其余按 $G$ 分段，有 $aG\gg R$。较小坐标对应共振的整数频率至多 $O((aG)^2/N)$ 个，每个确定唯一一对 $(p,q)$。乘积界给出每对 $\ll1/(G\sqrt{|rs|})$，至 $G\ll H/M$ 合计
$$
       \ll\frac{a^2H}{MN\sqrt{|rs|}}\le H/N .
$$
这被 (1) 吸收，因 $(a/|r+s|)^{1/4}\gg N^{-1/24}$。若把原点也补回，则在 $h=0,\sigma=0$ 单独加 $p_0 T_{0,0}=m/192+O(1/N)$。

## 结果二　同时删除一族方向与截距

在 $1\le Y\le N^{1/6}$ 内，取所有 $r>0,\ s\ne0,\ (r,s)=1$ 及 $h\in\mathbb Z$ 满足
$$
                      |rs|(1+|h|)\le Y .
$$
现在**包括** $r+s=0$，仍用带截断的 $\mathcal L_\sigma$ 定义。则
$$
 \boxed{\quad
       \sum_{r,s,h}|\mathcal L_\sigma(r,s,h)|
          \ll N^{-1/6} Y\log(2Y)+H^2/N^{3/2} .\quad}                 \tag{5}
$$

先排除 $r+s=0$。固定 $a,M$，截距至多 $2Y/(aM)$ 种，符号及坐标排列为常数种。当 $a\le M/2$，
$$
 \sum_{a\le M/2}\frac1a\left(\frac a{|r+s|}\right)^{1/4}
 \ll M^{-1/4}\sum_{a\le M/2}a^{-3/4}\ll1.
$$
当 $M/2<a<M$，改用 $M^{-3/4}\sum_{1\le j\le M/2}j^{-1/4}\ll1$，其中 $j=M-a$。相等时互素迫使 $a=M=1$。再求 $\sum_{M\le Y}1/M$ 即得第一项。

剩下 $r=1,s=-1$ 给出 $k=p+q=-h$。$\sigma=4L$ 时无贡献。$\sigma=0$ 时 $k=0$ 被截断，$k\ne0$ 用 $\sum_{p+q=k}T_{p,q}=S_k$ 及[二维格稿式 (3)](2026-12-31-residual-lattice.md)，代价 $\ll YN^{-1/6}$。还需减去正方形交集。在 $0<|k|\le Y$ 内该交集全部项的模长和为 $O(H^2/N^{3/2})$，由[两端频率稿式 (5) 的计数](2026-12-31-endpoint-square.md)取带宽 $Y$ 得到，原点已经排除。故 (5) 成立。

平行而截距不同的线不交。两个不同方向若相交，整数系数行列式绝对值至少为 1，解方程得两坐标绝对值至多 $2Y^2<H$，被 $1-P_{p,q}$ 杀掉。故 (5) 也控制这些直线在公共补集中并集的总贡献。取
$$
                       Y=N^{1/6}/(\ln N)^2                            \tag{6}
$$
可同时在 $D_{\rm out}$ 和 $C_L$ 删掉上述全部直线，最大特征值变化 $O(1/\ln N)$。对复数项用反三角不等式。取 $Y=N^{1/6-\epsilon}$ 则删线误差有幂节省。结论只控制各线**合并后**的值。

### 2.1 对剩余公因子的限制

给定固定小 $\epsilon>0$，在删线后还可限制到 $\max(|p|,|q|)\le N^{1+\epsilon/2}$。外部 $|p+q|\le6L$，用第 1.1 节对 $\tau$ 的分部积分，取足够高阶即可使总和任意次小。现在若 $pq\ne0$ 且 $\gcd(|p|,|q|)\ge N^{11/12+\epsilon}$，约分后方向的 $M\le N^{1/12-\epsilon/2}$，必已被 (6) 的 $h=0$ 情形删去。这一推论先删整条线，再看剩余点的公因子。任意截取整条线上的若干点再求和，不在 (1) 的证明范围内。

## 下一步

(5) 在 $Y$ 接近 $N^{1/6}$ 时失去小量。以 $p,q\asymp N$ 为例，单凭直线数和每线点数，(6) 覆盖的频率对至多 $O(NY\log^2(2Y))$，远少于整个区域的 $N^2$ 量级。此处用 $\sum_{a,M\le Y}Y/(aM)$ 估计线数。未建立不同大截距之间的抵消。坐标轴也不能作 $s\to0$ 的极限处理。参见[剩余矩阵](2026-12-31-affine-axes.md)及[有限核验](2026-12-31-affine-checks.md)。
