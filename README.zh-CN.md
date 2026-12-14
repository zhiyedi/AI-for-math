# 复单李群上具有负 Ricci 曲率的左不变度量

[英文论文全文（144 页）](paper/Complex_Simple_Ricci.pdf) · [TeX 源码](paper/Complex_Simple_Ricci.tex) · [复算说明](REPRODUCING.md) · [English](README.md)

**作者　Zhigang Li**  
研究手稿 · 2026 年 12 月 14 日

## 摘要

哪些复单李群存在 Ricci 张量严格负定的左不变黎曼度量？本文给出计算机辅助分类：存在这样的度量当且仅当复秩至少为二。复秩一对应的实六维李代数 sl(2,C) 上，每个实正定内积所确定的 Ricci 张量都有正方向，因而连半负定也不可能。对于复秩至少为二的情形，本文给出七个复型的显式度量，其余复型使用已有构造。

配套的有限算术验证可用本仓库代码复算；解析估计以及归约至有限检验的数学推导仍需独立审查。

**关键词：** 复单李群；复单李代数；左不变黎曼度量；负 Ricci 曲率；负里奇曲率；SL(2,C)；齐性黎曼几何；计算机辅助证明。

## 完整分类

**定理 1.1**　设 $G$ 是连通复李群，其复李代数是非阿贝尔单李代数。把 $G$ 视为实李群，则以下三个条件等价。

1. 存在完备的左不变黎曼度量 $g$，使 $\operatorname{Ric}_g<0$。
2. 存在左不变黎曼度量 $h$，使 $\operatorname{Ric}_h\preceq0$。
3. $G$ 的复秩至少为二。

本文取任意实正定内积，曲率采用 Levi–Civita 联络的完整 Ricci 张量。左不变黎曼度量自动完备。存在性只依赖实李代数，因此结论适用于同一实李代数对应的所有连通李群。证明不预设 Hermitian 条件、右不变性或 Cartan 分解两部分正交。

## 复秩一的障碍

**定理 1.2**　对实六维李代数 $\mathfrak{sl}(2,\mathbb C)_{\mathbb R}$ 上的每个正定实内积 $g$，均有

$$
\max_{g(X,X)=1}\operatorname{Ric}_g(X,X)>0.
$$

正方向可以依赖度量。这也排除了具有非平凡核的半负定 Ricci 张量。

**推论**　由定理 1.2 与 [Goto–Uesu（1981）命题 1](https://doi.org/10.2206/kyushumfs.35.65) 可知，$\mathrm{SL}(2,\mathbb C)$ 的任意左不变黎曼度量的 Ricci 张量都不定号。记 $R_g=g^{-1}\operatorname{Ric}_g$，则

$$
\lambda_{\min}(R_g)<0<\lambda_{\max}(R_g).
$$

证明如下。Goto–Uesu 证明，具有左不变非负 Ricci 度量的连通复李群必为阿贝尔群。因此本群的每个度量都有负方向。再应用定理 1.2 即得正方向。这个推论允许出现零特征值，在此作为论文主定理的补充推论列出。

## 复秩至少为二的构造

[Dotti、Leite 和 Miatello 的 1983 年公告第 68 页](https://inmabb.criba.edu.ar/revuma/pdf/v31n1y2/p052-083.pdf#page=17)列出其充分条件未覆盖的八个复型。其中 $A_1$ 由定理 1.2 处理。命题 3.1 对其余七型给出显式度量。

| 复型 | 代表群 | 实维数 |
|---|---|---:|
| $A_2$ | $\mathrm{SL}(3,\mathbb C)$ | 16 |
| $B_2=C_2$ | $\mathrm{SO}(5,\mathbb C)$ | 20 |
| $B_3$ | $\mathrm{SO}(7,\mathbb C)$ | 42 |
| $C_3$ | $\mathrm{Sp}(3,\mathbb C)$ | 42 |
| $C_4$ | $\mathrm{Sp}(4,\mathbb C)$ | 72 |
| $C_5$ | $\mathrm{Sp}(5,\mathbb C)$ | 110 |
| $G_2$ | $G_2(\mathbb C)$ | 28 |

这里 $\mathrm{Sp}(n,\mathbb C)$ 作用在 $\mathbb C^{2n}$ 上。按论文第 3 节规定的尺度，七例都满足 $\operatorname{Ric}_g<-10^{-5}g$。其他复型使用 [1984 年的经典构造](https://doi.org/10.1007/BF00151509)。这个分类仅适用于复单李群，一般实单李群的分类仍需另行研究。

## 复算与阅读

在仓库根目录执行以下命令。使用 Python 3.10 或更新版本，保持断言开启。主程序只用标准库，可离线运行。

~~~bash
python -B verification/verify.py
~~~

主程序先核对 5 份证书的摘要值，再运行 13 项验证。成功时最后一行为 `PASS: all arithmetic checks completed.`。[完整输出](results/verify.txt)与[额外的独立复算](REPRODUCING.md)均随仓库提供。

| 论文页码 | 内容 |
|---|---|
| 1–3 | 定理、文献背景和证明路线 |
| 4–11 | Ricci 公式与七个显式度量 |
| 12–22 | 六维一般实内积的归约、凹性、证书、覆盖与复算 |
| 23–92 | 附录 A–Q，边界估计 |
| 93–104 | 附录 R，一类混合度量的解析论证 |
| 105 | 参考文献 |
| 106–144 | 附录 S，完整验证程序 |

程序验证有限算术命题，几何归约、外区必要条件和插值论证仍需要数学审查。仓库没有给出证明助手中的全篇形式化证明。

## 引用格式

Zhigang Li. *Left-invariant metrics of negative Ricci curvature on complex simple Lie groups*. Research manuscript, 14 December 2026.

[固定版本的论文 PDF](https://github.com/zhiyedi/AI-for-math/blob/f14f2449a4ef7162fa6ae0e08a0c86ff1757ac81/paper/Complex_Simple_Ricci.pdf) · [引用元数据](CITATION.cff)

引用计算结果时请同时注明提交或发布版本。
