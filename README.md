# 当 $2^k$ 的开头是 $k$

**原问题仍未解决。** 本仓库研究是否有无穷多个正整数 $k$ 满足

$$
k\,10^m\le 2^k <(k+1)\,10^m\qquad\text{对某个整数 }m\ge0 .
$$

例如 $2^6=64$，$2^{10}=1024$，下一个解是 $1542$。数列见 [OEIS A100129](https://oeis.org/A100129)。Zihang Fang 的[预印本第 7 节](https://arxiv.org/pdf/2607.23662#page=47)将无穷性及对数计数律列为开放问题 7.1 和 7.2。下列推导是待独立检查的研究稿，未主张文献首创性。

## 本轮结果

| 研究对象 | 结果与边界 |
|---|---|
| 原题，乘数固定为 1 | [部分证明](docs/01-distance.md)给出无穷多个 $d$ 位的 $k$，其前 $\lfloor3d/4\rfloor-1$ 位与 $2^k$ 的开头相同。全部 $d$ 位一致仍待证明。 |
| 两个零点到同余类的距离 | [精确判据](docs/01-distance.md)给出向左和向右的允许距离。切点附近单层需要控制到 $O(\sqrt q)$，离开切点可同时考察约 $q$ 层，每层需控制到常数距离。 |
| 把 $2^k$ 换为 $10^\theta2^k$ | [均方证明稿](docs/02-metric.md)得到对几乎所有 $\theta\in[0,1)$，命中次数渐近于 $\log_{10}N$。还给出右根所在指定区间列的计数律。两者都允许 $\theta=0$ 例外。 |
| 固定层和多层的比较 | [有限计算](docs/03-computation.md)中固定层的 64 个候选均未命中。另在 8 个区间完整扫描，找回已知解 77075 和 2111259099790。 |

## 为什么要变换层

取 $\log_{10}2$ 的一个下方渐近分数 $p/q$。固定 $h=qm-pk$ 后，$k$ 位于一条公差为 $q$ 的等差数列上。记 $L=q\ln2-p\ln10$，考察

$$
F_h(t)=\exp((Lt-h\ln10)/q)-t .
$$

等差数列上的命中恰好满足 $0\le F_h(k)<1$。有两个根时，在左根向左、右根向右寻找最近的数列项。根之间的点即使距离很近，误差方向也不对。

以 $p/q=59/196$ 为例，初选层 $h_0=-826$ 没有命中。改为 $h=-813$ 后，右根外侧约 $0.574$ 处的数列项 $k=77075$ 命中。怎样证明指定乘数下无穷多次出现足够小的单侧距离，是当前的主要问题。

## 从这里继续

1. 先读 [AGENTS.md](AGENTS.md) 和 [下一轮研究任务](docs/04-next.md)。P1 给出右根距离的充分条件，P2 给出傅里叶和的充分条件。
2. 用 Python 3.10+ 重现基线，无需安装第三方库。第一条命令运行测试，第二、三条核对快照，最后一条演示指定区间扫描。

```bash
python -m unittest discover -s tests -v
python study.py roots --check
python study.py bands --check
python study.py scan --range 59 196 45298 90594
```

3. 数值计算见 [cert.py](cert.py) 和 [study.py](study.py)。[数据说明](docs/03-computation.md)解释覆盖范围、精度、边界和双重核验方式。请用[研究记录模板](research/TEMPLATE.md)保留新尝试的结果和障碍。

## 相关资料

* [Fang, Self-Referential Leading Digits of Exponential Sequences](https://arxiv.org/abs/2607.23662) 讨论等价判据、结构及有限搜索。
* [MathOverflow 上的原题讨论](https://mathoverflow.net/questions/253896/n-such-that-decimal-digits-of-2n-begins-with-n) 和 [van de Lune 的早期工作](https://ir.cwi.nl/pub/7417/) 提供问题背景。
* [Boshernitzan 和 Chaika 关于 Borel–Cantelli 数列的论文](https://arxiv.org/abs/0910.5412) 提供几乎处处收缩目标问题的背景。这里的特殊相位估计在仓库中单独推导。

## English summary

Does the decimal expansion of $2^k$ start with $k$ infinitely often? The fixed case remains open here. These working notes derive a one-sided lattice-distance criterion, a partial matching-prefix result and a proposed almost-everywhere counting theorem for $10^\theta2^k$. The last theorem does not specialize to phase zero. See [the research queue](docs/04-next.md) for two explicit sufficient conditions and [the reproduction guide](docs/03-computation.md) for integer-only checks.
