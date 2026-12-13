# Cyclicity across a line of equilibria at infinity in quadratic systems

## Rebuild the paper and repeat the calculations

The source archive contains the manuscript, both figure generators in one
Python file, the verification notes, seven computational checks and their
expected output. The PDF is supplied separately. From the unpacked
`crossing-b1/` directory, run

~~~sh
sha256sum -c SHA256SUMS
make -j1 clean verify
~~~

Use Python 3 with the versions in [requirements.txt](requirements.txt)
and assertions enabled. The build uses GNU Make, latexmk, pdfLaTeX
and the Poppler commands `pdffonts`, `pdfimages` and `pdftotext`.
The TeX installation must provide amsart, amsmath, amssymb,
mathtools, Latin Modern, microtype, PGF/TikZ, xcolor and hyperref.
It runs offline once these prerequisites are installed.
The [paper](output/pdf/crossing.pdf) is available after the build.
The final comparison checks the regenerated transcript against
[the saved output](checks/results.txt) byte for byte. TeX versions can
affect the bytes of a rebuilt PDF.

The [verification notes](checks/verification.md) distinguish the exact
identities, the two finite examples and the numerical diagnostics.
The [manuscript](crossing.tex) proves the three theorems. The following
notes explain the auxiliary calculations.

| Calculation | What to read alongside the output |
|---|---|
| `identities.py` | [Derivative estimates for long passages](checks/variation-bounds.md) |
| `witness.py` | [The displacement for the example with B = 1 and estimate (W1)](checks/witness.md) |
| `right_witness.py` | [The saddle example and estimates (R1)–(R3)](checks/right-witness.md) |

The last two scripts check rational inequalities. The notes derive the
bounds on the actual trajectories at the stated parameter values. Section 8
of the paper gives asymptotic estimates without numerical thresholds.

The optional command `make -j1 kit` runs the verification, packages the
sources in `output/reproduction.zip` and writes `output/SHA256SUMS` for
the PDF and archive. The archive contains no generated PDF or build files.

---

# 实二次场跨过 $B=1$ 时的完整标记图循环性

[论文 PDF](output/pdf/crossing.pdf) · [LaTeX 入口](crossing.tex) · [核验说明](checks/verification.md) · [长通道导数核算](checks/variation-bounds.md) · [实际运行记录](checks/results.txt)

**临界图 $DI_{2b}$ 的尖锐局部循环性为 3。对每个固定的 $1<B_0<9/8$，右侧图 $I_{14}^1$ 的尖锐值为 2。** 跨过 $B_0=1$ 的同一对系数、图邻域可统一取上界 3。右侧的 2 要允许邻域随 $B_0$ 改变，任何贴着 1 的右开区间都不能统一取 2。

## 基场、标记与量词

论文研究
$$
 X_{B_0}\colon\quad \dot x=-y+B_0x^2,\qquad \dot y=x(1+y),
 \qquad
 \Gamma_{B_0}=\left\{y=\frac{2B_0-1}{2}x^2-\frac1{2B_0}\right\}\cup\{N\}.
$$

$N$ 是庞加莱圆盘中正 $y$ 方向的无穷远点。$B_0=1$ 时整条赤道由平衡点组成，其中只有 $N$ 在所标记的周期环域边界上。式 (2.4) 的零水平集先在 $t>0$ 取，再取闭包。分类对照 [Roussarie 和 Rousseau 原文](https://arxiv.org/pdf/1506.07104v1) 图 1(a)、(b)、(d) 和定理 3.1。原文定理 1.2 给出 $I_{14}^1$ 的有限性，定理 1.1 和 3.3 涉及吹起后的边界极限周期集。

| 基场 | 图 | 尖锐值 | 依据 |
|---|---|---:|---|
| $B_0=1$ | $DI_{2b}$ | 3 | 本文定理 1、2，命题 11 和第 8 节 |
| 每个固定的 $1<B_0<9/8$ | $I_{14}^1$ | 2 | 本文定理 1，命题 21 和第 8.4–8.5 节 |

上界允许十二个实系数任意小扰动，统计整条轨道包含于图的管状邻域中的孤立周期轨道，按首返零点重数计。下界构造在同一个选定的扰动场中同时实现相应数目的不同孤立周期轨道。它们各自到完整标记图的球面 Hausdorff 距离趋于零。本文没有对图邻域以外的周期轨道计数。

## 两种不同的过渡

**定理 2 给出固定两个归一化参数时的局部最大值。** 全系数归一化见第 2 节。所得场和参数为
$$
 \dot x=-y+Bx^2+my^2+ax,\qquad
 \dot y=x(1+y)+dx^2+\mu y^2,\qquad
 v_0-dv_0^2=\mu,\qquad k=\frac{-m-Bv_0^2}{1-2dv_0}
$$
其中 $v_0$ 取小根。对 $(B,k)\to(1,0)$ 的任意序列，在每个充分靠后的参数对上可以选择其余系数达到下列上界。所选场趋于 $X_1$，全部这些环趋于 $\Gamma_1$。

- 当 $k>0$ 且 $B<1+h b_*(h)$ 时可达 3，其中 $h=k^{1/3}$。
- 其余参数对的局部最大值均为 2。

在 $(1,0)$ 附近，三环区域的相对边界由 $k=0,\ B\le1$ 和 $k>0,\ B=1+h b_*(h)$ 两支组成。沿第一支固定 $B$ 并稍微增大 $k$ 即进入三环区域。固定交点 $(B,k)=(1,0)$ 时最大值为 2。定理 1 允许这两个参数随扰动变化，因而在 $X_1$ 处得到循环性 3。

第 7 节用一个标量积分的唯一局部零点确定 $b_*(h)$，并证明
$$
 b_*(h)=b_{\rm c}+\frac{17}{9}b_{\rm c}^2 h+O(h^2),
 \qquad b_{\rm c}=\left(\frac{3}{2\pi}\right)^{2/3}\simeq0.61088705771.
$$
因此 $B=1+b_{\rm c}h$ 上仍可达 3。当三环的 $(B-1)/h\to b_{\rm c}$ 时，三个最小倒数高度 $s=\min(1+y)^{-1}$ 都满足 $h\log(k/s)\to+\infty$。在固定的 $b=(B-1)/h<b_{\rm c}$ 上，可以使三个 $h\log(k/s)$ 落在互不相交的有界正区间里。

**定理 3 跟踪同一条显式参数路径上的实际环。** 在 $k=0$ 的一族场中，吸引环与排斥环均穿过 $B=1$。在论文式 (1.9) 的另一族中，固定充分小的 $h>0$，取 $k=h^3,\ B=1+bh,\ -1/32\le b\le3/10$。内侧吸引环和中间排斥环一直存在。最外吸引环只在 $b<b_{\rm out}(h)$ 时存在。随着 $b$ 从下方趋向 $b_{\rm out}(h)$，其最小倒数高度服从式 (1.11) 的幂律，乘子趋于零，整条环趋于两鞍点闭链。该闭链的赤道连接随 $h\to0$ 缩回 $N$。

这条路径的退环极限为 $b_\dagger\simeq0.24855823165$，由式 (1.10) 的多项式确定。它小于允许重新选择其余系数时的 $b_{\rm c}$。图 2(a) 画出极限位移的零点，空心点表示无限深度。图 2(b) 给出退环时闭链在无穷远附近的缩放极限。

## 独立复现

解压后在本文件所在目录运行以下命令。构建和检查均可离线完成，脚本串行运行。

~~~sh
sha256sum -c SHA256SUMS
make -j1 clean verify
~~~

- 需要 Python 3、[列出的两个包](requirements.txt)、GNU Make、latexmk、pdfLaTeX 和 Poppler 命令行工具。TeX 环境需提供 amsart、amsmath、amssymb、mathtools、Latin Modern、microtype、PGF/TikZ、xcolor 和 hyperref。已测试环境为 Python 3.14.4，SymPy 1.14.0，mpmath 1.3.0，TeX Live 2025，latexmk 4.87 和 Poppler 26.01.0。
- 单独执行 `make pdf` 重建正文和两幅矢量图。`make check` 串行执行七个计算脚本。`make verify` 还会比对保存的输出。`make kit` 制作不含生成文件的源码包，并分别记录 PDF 与源码包的校验值。不同 TeX 版本可能产生不同的 PDF 字节。
- [紧化方程直接积分](checks/flow.py) 用同一场的正、反向轨道比较右转点，也从赤道两鞍附近出发比较分离曲线。两档精度、步长和起点的对照仅供诊断，未给出区间包络。详见[核验说明](checks/verification.md)。
- [临界三环有理场](checks/witness.md) 和 [右侧二环有理场](checks/right-witness.md) 在同一截面上估计各自的能量位移，并给出从符号变化到孤立周期轨道及双向球面距离的论证。两个脚本只核对辅助有理数不等式。位移的归一化和系数范数见[核验说明](checks/verification.md)。分界积分的数值重算只作诊断。整图上界、任意长通道的估计和极限论证见论文。
