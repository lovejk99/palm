# 公切线条件为什么需要两个方程？

**问题：** 两相自由能的一阶导数相等还不够吗？为什么还要让切线截距相等？

**回答：** 一阶导数只给出锆与铀的化学势之差。两相平衡要求铀、锆各自的化学势都相等，因此还需要第二个条件。

先区分单位。设 $c$ 为锆原子分数，$G_m$ 为摩尔自由能，单位 J/mol；组元化学势 $\mu_{\mathrm U}$、$\mu_{\mathrm{Zr}}$ 也以 J/mol 表示。由二元体系的摩尔自由能可得

$$

\frac{\partial G_m}{\partial c}=\mu_{\mathrm{Zr}}-\mu_{\mathrm U},\qquad
\mu_{\mathrm U}=G_m-c\frac{\partial G_m}{\partial c},\qquad
\mu_{\mathrm{Zr}}=G_m+(1-c)\frac{\partial G_m}{\partial c}.

$$

Step1_1 使用的是能量密度 $f=G_m/V_m$，单位 J/m³。当前模型假定两相使用相同、与成分无关的常数摩尔体积 $V_m$。因此求解器中的扩散势 $w$ 与组元摩尔化学势的关系是

$$

w=\frac{\partial f}{\partial c}=\frac{\mu_{\mathrm{Zr}}-\mu_{\mathrm U}}{V_m},\qquad
\mu_{\mathrm U}=V_m(f-cw),\qquad
\mu_{\mathrm{Zr}}=V_m[f+(1-c)w].

$$

这里 $w$ 的单位是 J/m³，不能直接与 J/mol 的组元化学势等同。先前解释漏掉了这个摩尔体积因子；这里只修正解释，材料代码本来就进行了正确的单位换算。

以 $a$ 表示另一相（Step1_5 中为合并的 alpha/beta 相）。公切线条件为

$$

f_a'(c_a,T)=f_\gamma'(c_\gamma,T)=w,\qquad
f_a(c_a,T)-wc_a=f_\gamma(c_\gamma,T)-wc_\gamma.

$$

第二式乘以共同的 $V_m$，就是 $\mu_{\mathrm U}^a=\mu_{\mathrm U}^\gamma$。结合第一式，就得到 $\mu_{\mathrm{Zr}}^a=\mu_{\mathrm{Zr}}^\gamma$。几何上，第一式使两条切线平行；第二式使截距相同，两条切线才重合。只有斜率相同、截距不同时，体系仍可通过改变相分数降低自由能。

同一条件也可由自由能极小得到。忽略界面能，设 gamma 的混合权重为 $h$，在总成分固定时极小化

$$

\mathcal L=(1-h)f_a(c_a)+hf_\gamma(c_\gamma)
-w[(1-h)c_a+hc_\gamma-c].

$$

当 $0<h<1$ 时，对两个相成分求驻点给出斜率相等；对 $h$ 求驻点给出截距相等。这个额外条件描述体相共存平衡。一般非平衡 KKS 演化只约束质量分配与扩散势相等，相分数由相场方程演化，并不在每一步强制公切线截距相等。单相区则将平衡权重截在 0 或 1，再按当前总成分求解 KKS 分配；不能把两相共存的成分无条件用于单相区。
