# 如何复现与检查有限实验

使用 Python 3.10 或更新版本。仅用标准库。所有命令从仓库根目录运行。

```bash
python -m unittest discover -s tests -v
python study.py roots --check
python study.py bands --check
python study.py scan --range 59 196 45298 90594
```

`--check` 在内存重算并逐行对比记录。省去该选项则输出 JSON Lines。`--write` 用默认参数重新生成对应快照。增加精度或探索更多渐近分数可以运行 `python study.py roots --count 36 --bits 1024`。超大参数时也要相应增大 `study.exact` 中保留的十进制位数。`scan` 只输出结果，不更改快照。`bands` 比单元测试慢。

## 范围与结果

[roots.jsonl](../data/roots.jsonl) 对前 32 个正的下方渐近分数，各取 $h_0=\lceil s+1/2\rceil$。左右各一行，共 64 个候选，精确命中 0 个。这个数字只针对固定取层规则，不能推出该规则永远失败。

[bands.jsonl](../data/bands.jsonl) 分别扫描前 5 个尺度的 $[\lfloor X\rfloor+1,2\lfloor X\rfloor]$，并对 $q=10,196,325147$ 另扫 $[2\lfloor X\rfloor+1,\lfloor5\lfloor X\rfloor/2\rfloor]$。8 个互不重叠的区间共含 461,875,905,118 个整数，检查 52,692 个整数层，命中两个[已知解](https://oeis.org/A100129)。这些区间并未覆盖所有较小的正整数，也和定理 B 的区间不完全相同。选取部分区间是为了包含已知解作为正对照，不能据此估计频率。

| $p/q$ | $h-h_0$ | $k$ | $m$ | 右侧距离 $d_+$ 约值 |
|---|---:|---:|---:|---:|
| $59/196$ | 13 | 77075 | 23197 | 0.5737612691 |
| $97879/325147$ | 69152 | 2111259099790 | 635552317643 | 0.5867398178 |

独立复查上表的距离可运行下面的 Python 代码。打印的分数上下界为严格包围。

```python
from cert import Logs, Scale
from fractions import Fraction
for p, q, h in [(59, 196, -813), (97879, 325147, -3676889)]:
    s = Scale(Logs(), p, q)
    row = s.near(h, 1, distance_bits=40)
    print(row["k"], h - s.h0(), row["hit"])
    print([Fraction(row[key], 1 << 40) for key in ("distance_lo", "distance_hi")])
```

## 数据字段

全部整数按十进制写入 JSON。读取时应使用支持任意精度的解析器，如 Python 的 `json`。JavaScript 的默认 `JSON.parse` 会丢失大整数的低位。

* `p,q,floor_X,h` 沿用[距离公式](01-distance.md)的记号。
* `side` 取 $-1$ 或 $1$，表示左根或右根。`distance_lo`、`distance_hi` 分别除以 $2^{\text{distance_bits}}$ 后是 $d_\pm$ 的上下界。它们不是归一化距离，归一化还需除以 $q$。
* `k,m` 给出待验证的 $k\,10^m\le2^k<(k+1)10^m$。`floor_Y` 由第二套算法算出 $\lfloor 2^k/10^m\rfloor$。`hit` 表示它是否等于 $k$。
* `first,last,h_min,h_max` 都是闭区间端点。`hits` 给出该范围的完整命中列表。没有在文件中保存每一步的中间证书，需重跑才能复核排除过程。

## 为什么能跳过绝大多数整数

令 $G(t)=(Lt-q\ln t)/\ln10$，$U(t)=(Lt-q\ln(t+1))/\ln10$。由定义，命中等价于同余条件和 $U(k)<h\le G(k)$。当 $t>X$ 时两函数都严格递增。给定 $X<A\le B$，只需遍历

$$
\lfloor U(A)\rfloor+1\le h\le\lfloor G(B)\rfloor .
$$

对每层先求该同余类在区间里的首末项。若不为空，二分寻找第一个满足 $G(k)\ge h$ 的点，然后逐项检查，直至 $U(k)\ge h$ 或离开区间。因此不会漏掉同一层里的第二个解。`scan_right` 只接受右支，不应直接用于跨越 $X$ 的区间。整数处 $G(k)=h$ 且满足同余会推出 $2^k=k10^m$，由因子 5 和 $2^k>k$ 排除。正指数下 $U(k)=h$ 唯一可能的端点 $k=1,m=0$ 不在所用扫描区间。

## 两种整数算法

1. `Logs` 以 $S=2^b$ 作共同分母，先把正有理数约化到 $[1,2]$，令 $z=(t-1)/(t+1)\le1/3$。用 $\ln t=2\sum_{j\ge0}z^{2j+1}/(2j+1)$。幂逐步向下取整，误差满足 $E_{j+1}<E_j/9+1$，故小于 $9/8$ 个尺度单位。计入除法和乘二，每项损失小于 5，截断时剩余尾和小于 3。对数比较、取整、连分数和二分均使用外包区间。`Unresolved` 表示精度不足，执行终止，绝不把不确定的比较计入失败。
2. `power_floor` 用二进制快速幂。每个中间结果用 $[a,b]10^e$ 包围，截十进制尾数时下界向下、上界向上。最终上下界除以 $10^m$ 后取整相同才接受。这个检查不使用对数。所有固定层候选与所有扫描命中都做此交叉验证。对未命中的整段区间，完备性依赖上一节的单调性推导和区间算术。

`tests/test_cert.py` 还将小范围扫描与直接构造大整数的结果比较，检查极低精度是否明确失败，并以更高精度复查部分距离端点。测试是实现检查，不能替代无穷性证明。
