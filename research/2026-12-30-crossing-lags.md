# 2026-12-30　按原频率差排除一整段不同方向的交叉项

## 要验证的命题

基线 `f7ee19f`。在[完整穿越稿](2026-12-30-crossings.md)的同一对高频段上，固定相位 0，改按原始频率差 $a=h'-h$ 合并。这里用 $h=gq$，不是既约分母。目标是从不同方向的总和中排除一整段频率差，不对穿越间距作硬截断。

## 前提与证据

仍用 $U=1$。写 $\mathcal B(F,G)=\sum_r w_r r F_r\overline{G_r}$，故 $\mathcal D(F)=\mathcal B(F,F)$。用 $L^{[h]}$ 记完整向量 $L$ 的正频 $h$ 部分，含所有允许的 $k$。可按[穿越稿第 1.1 节](2026-12-30-crossings.md)取光滑 $\chi(h/N^3)$ 并省去负频，误差快速衰减。记 $\mathcal T_{h,h'}$ 为 $\mathcal B(L^{[h]},L^{[h']})$ 中**只保留不同既约方向**的项。以下用第一项的 $h$ 和第二项的 $h'$ 编号，两个次序均保留。

## 结果一　中间的一段不贡献

存在固定 $\delta>0$，对每个固定 $A>0$ 一致有
$$
 \boxed{\displaystyle
       \mathcal T_{h,h'}=O_A(N^{-A})\quad
       (N^{51/50}\le |h'-h|\le\delta N^2).}                         \tag{1}
$$
该结论在对 $h,h'$ 求和之前已成立，但要求各自对 $k,k'$ 完整合并。特别地，其中允许出现 $q_0=16N$。第 3 节说明如何用回原补集。

### 1.1 两次反向变换

对固定的 $h\asymp N^3$ 用[逐矩稿的反向变换](2026-12-30-doubling-moments.md)，记 $\ell_n=\ell(n/N)$，$f(n)=n\alpha-c\ln n$。有
$$
 L^{[h]}_r=\sum_{N/3\le n\le3N} L^{[h,n]}_r+O_A(N^{-A}),\qquad
 L^{[h,n]}_r=\chi(h/N^3)\int X_N(t)C_{h,n}(t)e(rt+h(f(n)-t\ell_n))dt .
$$
这里 $C_{h,n}$ 保留精确积分提出驻点相位后的振幅，满足
$$
 \partial_t^j(C_{h,n}(t)-\ell_n V(n/N))=O_j(1/(Nh))\qquad(j\ge0).
$$
事实上逐矩稿的二次换元后，振幅关于 $t$ 的任意固定阶导数都有一致的紧支撑光滑界。换元后的二次指数不含 $t$，故对每个固定阶导数可先求导，再用同一 Fourier 余项估计。外区的 $n$ 由对空间变量反复分部积分吸收。这里绝不把首项近似的 $O(1/(Nh))$ 直接当作快速衰减。

两份积分令 $s=t+y$，则相位对 $t$ 的导数恰为
$$
                       h'\ell_m-h\ell_n .
$$
若 $n\ne m$，$|\ell_m-\ell_n|\gg |m-n|/N^2$，所以 $h|\ell_m-\ell_n|\gg N|m-n|$。因 $|a|\ell_m\ll\delta N$，选 $\delta$ 足够小就有导数模长 $\gg N$。若 $m=n$，在 (1) 的范围内有 $|a|\ell_n\gg N^{1/50}$。两者都大于 $X_N$ 每阶代价 $N^{1/100}$ 一个固定幂。沿 $t$ 反复分部积分得快速衰减。这一步甚至可固定 $r$，无需先估计 $r$ 核。

### 1.2 扣除同方向

对于相同方向的任意两个倍数，先合并 $r$，可限于 $|y|\le N^{1/4}/D$。原相位沿 $t$ 的导数为
$$
             a\ell(x_t)+O(N|y|).
$$
在 (1) 上其模长 $\gg |a|/N$，更高阶导数 $\ll_j |a|/N+N|y|$。同样可反复分部积分。将这些项从完整内积扣除即得 (1)。即使某些方向的穿越间距极小，此处也没有用间距下界。

## 结果二　短差值重新产生真解平方权

保留所有方向，包括相同方向，令 $L^{(n)}=\sum_h L^{[h,n]}$。则
$$
 \begin{split}
 \sum_{|h-h'|< N^{51/50}}\mathcal B(L^{[h]},L^{[h']})
 &=\sum_n\mathcal D(L^{(n)})+O_A(N^{-A})\\
 &=D m_1\sum_n b_n^2+O(N^{-1/2}\log N),                            \tag{2}
 \end{split}
$$
其中 $b_n=V(n/N){\bf1}_{[0,1)}(t_n)X_N(t_n),\ t_n=\{f(n)\}/\ell_n$。第一行由 1.1 得出，$n\ne m$ 的项全部快速衰减，$n=m$ 时 $|a|\ge N^{51/50}$ 的项也全部快速衰减，后一句不要求 $|a|\le\delta N^2$。

第二行对每个 $n$ 分别使用逐矩稿的主项补全。截频平台包含所有 $r/\ell_n$，若 $V(n/N)=0$ 则主项本就消失。对余项一次分部积分，得到
$$
 L^{(n)}_r=b_n e(rt_n)+
 O\left(\sum_{h\asymp N^3}\frac{1}{Nh(1+|r-h\ell_n|)}\right)
 =b_n e(rt_n)+O(N^{-3}\log N).
$$
由 $\sum_r |w_r|r\ll D$ 和[短版的 $O(\sqrt N)$ 解数界](2026-12-30-doubling-short.md)得 (2)。无解时可用[抵消稿第 2 节](2026-12-30-cancellation.md)对每个 $n$ 单独作近区和远区估计，第一行仍是快速衰减。

## 结果三　原补集保留的项

令 $\mathcal M$ 为 (1) 的有序频率对集合，$Y^{[h]}$ 记 $Y$ 的正频项。对原补集有
$$
 \sum_{\mathcal M}\mathcal B(L^{[h]}-Y^{[h]},L^{[h']}-Y^{[h']})
  = -2\operatorname{Re}\sum_{\mathcal M}\mathcal B(L^{[h]},Y^{[h']})
       +O_A(N^{-A}).
$$
因为 $Y,Y$ 的配对在此范围内同向，由 1.2 消失。因此在这段可把两边任意方向的配对缩到一边为 $q_0$ 的配对，不能把后者也直接删掉。另一种用法是先保留 $\mathcal D(L)-2\operatorname{Re}\mathcal B(L,Y)+\mathcal D(Y)$，只对第一项作分段。由 (2) 得到
$$
 \Delta_N=Dm_1\sum_n b_n^2+
   \sum_{|h-h'|>\delta N^2}\mathcal B(L^{[h]},L^{[h']})
      -2\operatorname{Re}\mathcal B(L,Y)+O(N^{-1/2}\log N).
$$
最后一个误差大于 $N^{-4}$，若要在该精度上比较，应在本式保留 $\sum_n\mathcal D(L^{(n)})$ 和 $\mathcal D(Y)$ 两个精确量，此时误差快速衰减。

## 下一步

(2) 的正主项可以为零。假设它在无穷多个层有大下界会预先用到内区真解。还需独立估计短差值和、$|h-h'|>\delta N^2$ 的长差值和与单列方向的内积，或直接攻[横向局部化稿](2026-12-30-crossing-grid.md)的 $S_N$。两种分组都没有排除所有大层的完整相消。
