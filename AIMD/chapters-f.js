/* 第 12 章：补一根跨过边界的键。没有积分器——「运行」= 把整条键绕 z 轴转起来，
   因为这一章最贵的一条账就是"转个方向能量该不该变"。坐标与档位全部走 AM.PB 的闭式积分。 */

AM.register(12, {
  eyebrow: '第 12 章 · 伪键',
  title: '补一根跨过边界的键：轨道、排除表，与"转个方向能量就变"这件事',
  intro: '第 9 章把共价键跨边界做成四档，但那只是<b>记账</b>。真实的链接原子在软件里是一份参数：用哪种轨道（1s？指在键外的杂化对？还是换成有效核势）、它与第几层相邻原子要从静电里排除、它摆在键方向上还是沿用力场几何。本章把 AM.Dimer 那套"两个相同 1s"放开成<b>一般 s 高斯基组</b>（不同指数、任意中心、可以不带核），一个电子 ⇒ 所有积分仍是 erf 族闭式，于是这几种做法第一次能在同一个模型里逐条对表。退回原参数时它必须与第 9 章逐位相同（切键那一档实测差 <b>0.0e+0</b>）——这是这条泛化唯一的合法性来源。量出来的三件事都不客气：只补基不补核的 ghost 能凭 BSSE 造出一口 <b>0.00210 Ha、键长 2.898 a₀ 的假阱（5.5 kJ/mol）</b>；把 link 的摆位写成"实验室固定方向"，<b>整条键转 149° 能量就掉 21.20 kJ/mol，而协变摆位的同一格是 2.2×10⁻¹⁶ Ha</b>；排除表排错一个下标，账面少掉的数就对不上任何一条闭式。',
  demo: '同一根键的六种补法：极小点、刚度、阱深（对闭式 K1）、断键端偏移、布居，以及线性相关与取向不变性的警告',
  caption: '上左：键轴实景（绿=留在 QM 区的 H；边界那一格按档位画成 link/ghost/杂化对/交给 MM 的 +；琥珀虚线是"实验室摆位"的方向；紫线是这一档 MO 的 ρ(x) 沿轴剖面，灰虚线圆=QM 区边界）。上中：能量分项四格与"对完整档差多少"。上右：八条读数（ΔRe、Δk/k、阱深（对闭式 K1）、断键端偏移、QM 布居、λ_min(S)、BSSE、取向 ΔE）。下图：六档 E(R) 同框（扫描窗 1.1…6.0，当前档加粗，出框的压到边界——看形状别看高低）。下横条两格：ghost 白捡能量 vs 距离（两条指数）；排除表的账（不排/排对/排错下标 对 闭式 Zq/d）。',
  steps: 1,
  formats: {
    gear: v => ['完整（两个 1s，参照）', '切键：边界核整个交给 MM', 'link：一颗 1s + 核电荷，摆在键轴上',
      'link 摆歪 / 换指数（用下面两个滑块）', 'ghost：只补基不补核（纯 BSSE）', '杂化对：两颗 s 摆在边界两侧'][v],
    R: v => '键长 R=' + v.toFixed(3) + ' a₀（扫描窗 1.1…6.0；完整档 Re=2.3991）',
    al: v => '伪键轨道指数 α_L=' + v.toFixed(2) + '（QM 那两个固定 0.30；越小越 diffuse ⇒ 白捡的 BSSE 越大）',
    off: v => '外移量 off=' + v.toFixed(2) + ' a₀（link 沿键轴外移 off；杂化对=半间距 d；0=正落在边界核上）',
    Zl: v => 'link 核电荷 Z_L=' + v.toFixed(2) + '（1=正常 link、0=ghost、0.5=ECP 味）',
    place: v => ['link 方向跟着键轴走（协变 ⇒ 旋转不变）', 'link 方向钉在实验室 x 轴（沿用固定几何 ⇒ 破旋转不变性）'][v],
    th: v => '整条键绕 z 轴转 θ=' + v.toFixed(0) + '°（物理同一条，只换取向；运行 = 让它转起来）',
    excl: v => ['不排（核对核全计）', '排对对象：第二个 QM 核 × 该电荷', '排错对象：下标差一，排到了 link 自己'][v]
  },
  lesson: `
<h2>这一步为什么要单独做一章</h2>
<p>第 9 章把"共价键跨过边界"做成了四档可对表的闭式：切键丢的恰好是共振项 (o−hS)/(1+S)、链接原子与完整档差 0 个 bit、忘删 MM 电荷连总电荷一起坏。但那四档只回答了<b>记账</b>——"键留在 QM 区还是划给 MM"。真正做 QM/MM 的人第二天就会撞上另一组问题，而它们<b>没有闭式答案，只有软件里的选项</b>：链接原子用哪个轨道（1s？指在键外的杂化对？还是干脆换成有效核势/赝势）、它跟第几层相邻原子之间的静电要从表里排掉（1-2、1-3 还是 1-4）、以及它摆在键方向上还是沿用力场里那颗原子的既有几何。本章把站内那个"两个相同 1s"的模型放开成一般高斯基组，让这三件事第一次能在同一个闭式里被量出来。</p>
<h2>模型与它的合法性来源</h2>
<p>一个电子在任何一组归一化 s 高斯 g_i(r)=(2α_i/π)^{3/4}·e^{−α_i|r−A_i|²} 张成的空间里，所有矩阵元都是闭式（p=α_i+α_j、μ=α_iα_j/p、P 是乘积高斯中心、R 是两中心距离）：</p>
<div class="formula">S_ij = (2√(α_iα_j)/p)^{3/2}·e^{−μR²} 　 T_ij = S_ij(3μ − 2μ²R²) 　 V_ij(C,Z) = −Z·S_ij·erf(√p·|P−C|)/|P−C|</div>
<p>d→0 的极限是 2√p/√π——第 9 章那个 g(d)=erf(kd)/d 正是 p=2α 的特例。<b>广义本征</b>用 Löwdin 正交化（S^{−1/2}=Σλ_k^{−1/2}v_kv_k^T，再对变换后的 H 做 Jacobi），一个电子所以没有电子–电子排斥、没有 ERI，一切仍然逐位可查。合法性只来自一条：<b>退回 α=0.30 的两个 1s 时必须与第 9 章一样</b>。实测 ΔS、Δh、Δo、ΔE ≤ 6.7×10⁻¹⁶，带 MM 电荷的自洽档对 AM.QMMM 差 1.3×10⁻¹⁵，而<b>切键那一档与第 9 章的 bond(cut=1) 在 R=2/2.6/3.4 三点都差 0.0e+0</b>。同核对称还顺手给一条免费判据：0 号基函数的 Mulliken 布居恒为 0.500000000，与 R 无关；孤立 H 给 K1=1.5α−2√(2α/π)=−0.424038744474，逐位命中。</p>
<h2>六种补法，一口阱的六种价钱</h2>
<p>阱深一律<b>对闭式原子极限 K1</b> 来量（不是对某个有限 R 的扫描端点），另外单列一格"R=6 端点残余"=E(6)−K1，它量的是<b>最小基到扫描末端还没退干净的共振分裂</b>：</p>
<table class="nums"><thead><tr><th>补法（α_L=0.30、off=0.30 除非注明）</th><td>Re (a₀)</td><td>Δk/k</td><td>阱深 (Ha)</td><td>端点残余 (Ha)</td><td>布居 @R=2.6</td></tr></thead><tbody>
<tr><th>完整（参照）</th><td>2.399057</td><td>0</td><td>0.092584</td><td>−5.60×10⁻³</td><td>0.5000</td></tr>
<tr><th>切键：边界核整个交给 MM</th><td>无极小（单调）</td><td>−100 %</td><td>—（没有阱）</td><td>+8.3×10⁻¹²</td><td>1.0000</td></tr>
<tr><th>link 正落在边界核上（off=0）</th><td>2.399057</td><td>0（0 个 bit）</td><td>0.092584</td><td>−5.60×10⁻³</td><td>0.5000</td></tr>
<tr><th>link 同指数整体外移 0.3</th><td>2.0991（恰好 −0.3000）</td><td>+1.5×10⁻⁷ %</td><td>0.092584</td><td>−5.60×10⁻³</td><td>0.5000</td></tr>
<tr><th>link 外移 0.3 + α_L=0.12</th><td>2.5233（+0.1242）</td><td>−55.1 %</td><td>0.04609</td><td>−3.22×10⁻³</td><td>0.6505</td></tr>
<tr><th>ghost：只补基不补核</th><td>2.8980</td><td>−97.1 %</td><td>0.00210</td><td>−1.4×10⁻⁵</td><td>0.9797</td></tr>
<tr><th>杂化对 ±0.9（不带核）</th><td>1.9981</td><td>−96.5 %</td><td>0.00240</td><td>−3.45×10⁻⁴</td><td>0.9915</td></tr>
<tr><th>杂化对 ±0.9 + 核电荷 1</th><td>2.3729（−0.0262）</td><td>−3.3 %</td><td>0.10019</td><td>−8.51×10⁻³</td><td>0.4151</td></tr>
<tr><th>ECP 味：Z_L=0.5</th><td>2.0372</td><td>−58.9 %</td><td>0.01917</td><td>−3.2×10⁻⁵</td><td>0.8964</td></tr>
</tbody></table>
<p>读法有四条。<b>一：link 正落在边界核上时与完整档差 0 个 bit</b>——在这个模型里"链接原子"和"原来那颗核加原来那颗轨道"是同一件东西，第 9 章那条结论以另一种方式复现。<b>二：把同一颗轨道整体外移，物理一分不动、坐标标签全动。</b>off=0.3 时 Re 恰好少 0.300000、刚度相对差 1.5×10⁻⁷ %；off=1.2 时少 1.200000、刚度差 3.0×10⁻⁸ %。这条恒等式既是引擎的几何检查，也是一句实话：<b>"摆位错"本身不改势能面，它改的是你把哪两个原子之间的距离当作键长报出去</b>。真正改物理的是换指数（α_L=0.12 ⇒ 刚度 −55 %、键长 +0.124 a₀）和换核电荷（Z_L=0.5 ⇒ −59 %）。<b>三：ghost 与不带核的杂化对照样给出阱</b>（0.00210 / 0.00240 Ha = 5.5 / 6.3 kJ/mol，键长分别被拉到 2.898 与压到 1.998，布居 0.98/0.99 说明电子其实一直待在 QM 原子上）。阱是真的算出来的，来源只有基组重叠——这就是 BSSE 造出来的假键，而"补轨道不补核"的方案都在干这件事。<b>四：最像样的杂化对（带核）把刚度做到 −3.3 %、阱深 +8 %，但端点残余从 −5.60×10⁻³ 变成 −8.51×10⁻³：它在断键端多吸住了 2.91×10⁻³ Ha（7.6 kJ/mol）。伪键参数通常照体相性质调，所以"平衡位置附近很准、一到断键就错"。顺带一条病理：那一档 λ_min(S)=8.95×10⁻³，三颗函数挤在同一条轴上已经快线性相关；不带核时布居算到 1.0233，Mulliken 的重叠对半分在这种基组里已经不自洽。</p>
<p>还有一格值得单独看：<b>完整档的端点残余是 −5.60×10⁻³ Ha（14.7 kJ/mol）</b>，即在 R=6 处最小基还把电子离域在两个核上、给出一份根本不该存在的共振能；而切键档这一格是 +8×10⁻¹²（干净的排斥，erfc 尾部早就退光）。这一正一负正是第 9 章"切键丢掉的恰好是共振项"的远距离版本——<b>把键划到边界另一侧，你删掉的不只是一段短程成键，还有一条拖到几 a₀ 之外的假尾巴</b>。</p>
<h2>白捡多少：BSSE 与它的指数依赖</h2>
<p>孤立 H 的能量是闭式 K1=−0.424038744。在旁边放一颗<b>不带核</b>的 ghost，能量会自己往下掉：α=0.30 时距离 0.5/1.0/1.5/2.0 a₀ 分别掉 <b>0.01/0.13/0.69/2.06 kJ/mol</b>；换成 α=0.12，同样 1.0 a₀ 的距离掉 <b>31.16 kJ/mol</b>（在 0.3 a₀ 处 36.90）；换成 α=0.60 掉 &lt;0.01（基本归零）。同一句 counterpoise 修正的老实话：<b>越 diffuse 的函数白捡得越多</b>，所以用弥散轨道做伪键时，阱深里有几十 kJ/mol 是纸面上的。若把 ghost 摆到与真核同址，λ_min(S)=0、能量直接 NaN——那不是 bug，是基组线性相关，程序该在这里停下（页面把 λ_min(S) 单列成一条读数就是这个用途）。</p>
<h2>本章最贵的一条：转个方向能量不该动</h2>
<p>链接原子的位置怎么定？两种写法：<b>(a) 沿当前键轴外移 off</b>（协变：整个团簇刚性转动时它跟着转）；<b>(b) 沿用力场里那颗原子的既有几何/某个实验室方向</b>（不协变）。在默认档（α_L=0.30、off=0.3、R=2.6）上量：</p>
<table class="nums"><thead><tr><th>取向 θ</th><td>协变摆位 ΔE(对 θ=0)</td><td>实验室摆位 ΔE(对 θ=0)</td></tr></thead><tbody>
<tr><th>17°</th><td>0.0e+0</td><td>−0.85 kJ/mol</td></tr>
<tr><th>45°</th><td>0.0e+0</td><td>−5.53 kJ/mol</td></tr>
<tr><th>60°（页面默认）</th><td>0.0e+0</td><td>−9.17 kJ/mol</td></tr>
<tr><th>90°</th><td>0.0e+0</td><td>−16.61 kJ/mol</td></tr>
<tr><th>149°（极值）</th><td>0.0e+0</td><td>−21.20 kJ/mol</td></tr>
<tr><th>180°</th><td>0.0e+0</td><td>−20.26 kJ/mol</td></tr>
</tbody></table>
<p>协变那一列转满半圈（61 个取向逐个重算）最大偏差 <b>2.2×10⁻¹⁶ Ha</b>；实验室那一列的极差是 <b>21.53 kJ/mol</b>。也就是说：<b>把整条键转一下方向，势能面自己就有 21 kJ/mol 的假各向异性</b>。这条比"哪个轨道更好"严重得多，因为它是<b>守恒律级别</b>的错误——旋转不变性破了，角动量就不守恒，分子在盒子一端转一圈就能凭空拿/丢能量，而能量、力、布居这些局部读数全都看着正常。免费的体检有两条，正是第 11 章那两条的旋转版：把整套坐标做刚性变换后重算能量（协变档应逐位不变），以及 Στ=Σ r×F=0（实测各档 <b>7.0×10⁻¹¹</b>，四函数档同量级，是差分噪声）。<b>真实软件里 link 的三种摆法（沿键轴 / 沿用力场几何 / 摆在 bisector 上）就分布在这条账的两边。</b></p>
<h2>排除表：少记的那一格必须等于 Zq/d</h2>
<p>link 与它隔壁那颗原子之间的静电要不要从表里排掉？排到哪一层？本站把三种选择做成可对表的三格：三个 QM 中心 + 一颗挂在第二个中心外侧 1.4 a₀ 的 q=0.5 电荷，<b>不排</b>时能量含 Zq/1.4=0.357143 Ha=937.7 kJ/mol 这一项；<b>排对对象</b>时账面正好少 <b>937.7 kJ/mol</b>（与闭式相对 10⁻¹² 相符），而且电子布居一点不动（差 &lt;10⁻¹²，因为排的是核对核项）；<b>排错一个下标</b>（排到 link 自己身上）时少掉的是 <b>468.8 kJ/mol</b>=Zq/2.8——数目看着"也有道理"，但<b>对不上任何一条闭式</b>。这类 off-by-one 在真实代码里查不出来，唯一的照妖镜就是"排掉的量必须等于一个能手算的 Zq/d"。同一条纪律的第三层：若排除只在能量侧生效、力却按不排来算，第 9/11 章那条病立刻回来——这里所有档位的力都从同一个函数差分，所以 ΣF 恒为 <b>0.0e+0</b>，想破都得自己动手。</p>
<h2>总电荷与双计：第 9 章那面镜子</h2>
<p>link 放了、MM 侧那份电荷没删：本站量到能量从 −0.515017 掉到 −0.915641（<b>−1052 kJ/mol</b>），QM 布居从 0.5000 塌到 <b>0.0372</b>——电子被那份多出来的 +1 整个吸走。这与第 9 章 gear3 那条（−963 kJ/mol、0.352→0.906）是同一个病，两个引擎、两次实现，量级一致。<b>先查守恒（这里连"自己不算自己"的跳过规则都写进了引擎：核与同址电荷那一份不进核对核账，漏的偏偏是电子项），再查能量。</b></p>
<h2>本章的八本账</h2>
<ul>
<li>退回特例逐位对表：ΔS/Δh/Δo/ΔE ≤ 6.7×10⁻¹⁶；带 MM 电荷对 AM.QMMM 差 1.3×10⁻¹⁵；切键档对第 9 章 cut=1 差 <b>0.0e+0</b>。</li>
<li>免费判据：同核 0 号布居 = 0.500000000 与 R 无关；孤立 H = K1 = −0.424038744474；整体平移 37.5/−12/+4 a₀ 后能量差 2.2×10⁻¹⁶。</li>
<li>平移身份：link 同指数外移 0.3 / 1.2 ⇒ Re 恰好少 0.300000 / 1.200000，刚度相对差 1.5×10⁻⁷ % / 3.0×10⁻⁸ %。</li>
<li>假阱：ghost 0.00210 Ha @Re=2.8980、不带核杂化对 0.00240 Ha @Re=1.9981；弥散 link 让刚度 −55 %、Z_L=0.5 让刚度 −59 %。</li>
<li>BSSE：α=0.30 在 0.5/1.0/1.5/2.0 a₀ 给 0.01/0.13/0.69/2.06 kJ/mol；α=0.12 在 1.0 给 31.16；α=0.60 归零；同址 ⇒ λ_min(S)=0 ⇒ 能量 NaN。</li>
<li>旋转不变性：协变 61 个取向最大偏差 2.2×10⁻¹⁶ Ha；实验室摆位极差 21.53 kJ/mol；Στ=7.0×10⁻¹¹、ΣF=0.0e+0。</li>
<li>排除表：排对恰好少 Zq/d=937.7 kJ/mol 且布居不动；排错下标少 468.8（对不上闭式）；双计 −1052 kJ/mol、布居 0.5→0.0372。</li>
<li>边界泄漏：完整档在 R=6 还有 −5.60×10⁻³ Ha 的假共振分裂，切键档是 +8.3×10⁻¹²（纯排斥）——第 9 章"丢掉共振项"的远场版本。</li>
</ul>
<p>接 <a href="chapter-09.html">第 9 章</a>（四档边界的记账，本章的回归锚点全部挂在那儿）、<a href="chapter-11.html">第 11 章</a>（力同源 ⇒ ΣF=0 的那套纪律，本章换成 Στ=0 的旋转版）、<a href="../QM/chapter-14.html">QM 站第 14 章</a>（同一族高斯积分在真电子结构里的样子）、<a href="../QM/chapter-20.html">量子站第 20 章</a>（基组阶梯与 BSSE 的 counterpoise 修正）。<b>本章没做的三件事要说清</b>：一是 p 型/极化函数——本站只有 s 函数，"指在键外的杂化对"在这里只能用两颗沿轴的 s 近似（方向性是真的，角动量不是）；二是排除表的<b>力侧后果</b>（这里所有力都从同一个函数差分，所以只演示了能量账；"能量排、力不排"那条病在第 9/11 章已经量过）；三是赝势的核–电子非局域项（ECP 那一档只是把 Z_L 改成 0.5，真赝势有角动量依赖的投影算符）。<b>下一步的自然选择</b>是第 13 章毕业桥：把这一页的六个档位对着 CP2K/QE/LAMMPS/OpenMM 的关键字表查一遍——那些"软件里有选项、站里没有答案"的账，正该在那里结。</p>`,

  sim(cfg, api) {
    const A0 = 0.30, KJ = 2625.5;
    let gear = cfg.gear === undefined ? 3 : Math.round(cfg.gear);
    let R = cfg.R === undefined ? 2.6 : cfg.R;
    let al = cfg.al === undefined ? 0.30 : cfg.al;
    let off = cfg.off === undefined ? 0.3 : cfg.off;
    let Zl = cfg.Zl === undefined ? 1 : cfg.Zl;
    let place = cfg.place === undefined ? 1 : Math.round(cfg.place);
    let th = cfg.th === undefined ? 60 : cfg.th;
    let excl = cfg.excl === undefined ? 0 : Math.round(cfg.excl);
    const gname = ['完整', '切键', 'link 在键轴', 'link 摆歪', 'ghost', '杂化对'];
    /* 按档位造体系。place=0：偏移方向取当前键轴（协变）；place=1：钉在实验室 x（破旋转不变性）。 */
    function sys(Rv, g, thv, placev) {
      g = g === undefined ? gear : g;
      thv = thv === undefined ? th : thv; placev = placev === undefined ? place : placev;
      const c = Math.cos(thv * Math.PI / 180), s = Math.sin(thv * Math.PI / 180);
      const u = placev === 0 ? [c, s, 0] : [1, 0, 0];
      const L = [-Rv / 2 * c, -Rv / 2 * s, 0], B = [Rv / 2 * c, Rv / 2 * s, 0];
      const sh = (k) => [B[0] + k * u[0], B[1] + k * u[1], 0];
      const bas = [{ A: L, a: A0, Z: 1 }], mm = [];
      if (g === 0) bas.push({ A: B, a: A0, Z: 1 });
      else if (g === 1) mm.push({ q: 1, p: B });
      else if (g === 2) bas.push({ A: sh(off), a: A0, Z: Zl });
      else if (g === 3) bas.push({ A: sh(off), a: al, Z: Zl });
      else if (g === 4) bas.push({ A: sh(off), a: al, Z: 0 });
      else {
        bas.push({ A: sh(-off), a: al, Z: 0 }); bas.push({ A: sh(off), a: al, Z: 0 });
        if (Zl > 0) bas.push({ A: B, a: A0, Z: Zl });
      }
      return { bas, mm };
    }
    const En = (Rv, g, thv, placev) => AM.PB.energy(sys(Rv, g, thv, placev)).E;
    const cur = () => AM.PB.energy(sys(R));
    function bsse(d, a) {                                       /* 孤立 H 与"旁边摆一颗 ghost"的差＝白捡的 BSSE */
      const lone = AM.PB.energy({ bas: [{ A: [0, 0, 0], a: A0, Z: 1 }] }).E;
      const e = AM.PB.energy({ bas: [{ A: [0, 0, 0], a: A0, Z: 1 }, { A: [d, 0, 0], a: a, Z: 0 }] });
      return { b: lone - e.E, smin: e.smin };
    }
    function exclBook() {                                       /* 排除表的账：三个 QM 中心 + 一颗挂在第二中心外侧的电荷 */
      const B = 1.3, C2 = B + 1.4, Q = B + 2.8;
      const bas = [{ A: [-B, 0, 0], a: A0, Z: 1 }, { A: [B, 0, 0], a: A0, Z: 1 }, { A: [C2, 0, 0], a: A0, Z: 1 }];
      const e = AM.PB.energy({ bas, mm: [{ q: 0.5, p: [Q, 0, 0], excl: excl === 0 ? [] : [excl === 1 ? 2 : 1] }] });
      const e0 = AM.PB.energy({ bas, mm: [{ q: 0.5, p: [Q, 0, 0] }] });
      return { drop: (e0.E - e.E) * KJ, ana1: 0.5 / (Q - C2) * KJ, anaWrong: 0.5 / (Q - B) * KJ, pop: e.pop - e0.pop };
    }
    let cache = null;                                           /* 极小点扫描：只随档位参数变，不随 R/θ/摆位变 */
    let curves = null;                                          /* 六档 E(R) 同样只随 (α_L, off, Z_L) 变：不缓存的话每帧要重算 900+ 次闭式积分，单步会慢到 100 ms */
    function curveSet() {
      const k = al + '|' + off + '|' + Zl;
      if (!curves || curves.key !== k) {
        const Rs = [], cs = [[], [], [], [], [], []];
        for (let i = 0; i <= 160; i++) Rs.push(1.1 + 4.9 * i / 160);
        for (let g = 0; g < 6; g++) for (const Rv of Rs) cs[g].push(En(Rv, g, 0, 0));
        curves = { key: k, Rs, cs };
      }
      return curves;
    }
    let ocache = null, bcache = null;
    function orient() {                                        /* E–θ 两条曲线只随 (档位参数, R) 变，与当前 place/θ 无关 ⇒ 缓存 */
      const k = al + '|' + off + '|' + Zl + '|' + gear + '|' + R;
      if (!ocache || ocache.key !== k) {
        const ts = [], ec = [], el = [];
        for (let i = 0; i <= 60; i++) {
          const d = 180 * i / 60; ts.push(d);
          ec.push(En(R, gear, d, 0) * KJ); el.push(En(R, gear, d, 1) * KJ);
        }
        ocache = { key: k, ts, ec, el };
      }
      return ocache;
    }
    function bsseCurves() {                                    /* ghost 白捡曲线只随 α_L 变 */
      if (!bcache || bcache.key !== al) {
        const ds = [], b1 = [], b2 = [];
        for (let d = 0.3; d <= 2.501; d += 0.1) { ds.push(d); b1.push(bsse(d, 0.30).b * KJ); b2.push(bsse(d, al).b * KJ); }
        bcache = { key: al, ds, b1, b2 };
      }
      return bcache;
    }
    const KAT = 1.5 * A0 - 2 * Math.sqrt(2 * A0 / Math.PI);     /* 同基组的闭式原子极限 K1=−0.424039：阱深与"残余"都以它为零点 */
    function fit(g) {
      const k = gear + '|' + al + '|' + off + '|' + Zl;
      if (!cache || cache.key !== k) { cache = { key: k, st: {} }; }
      if (!cache.st[g]) {
        const E = Rv => En(Rv, g, 0, 0), lo = 1.1, hi = 6.0;
        let best = Infinity, bR = lo;
        for (let Rv = lo; Rv <= hi + 1e-9; Rv += 0.002) { const v = E(Rv); if (v < best) { best = v; bR = Rv; } }
        const h = 0.002, d2 = E(bR + h) - 2 * best + E(bR - h), bound = d2 > 1e-12;
        const edge = bR <= lo + 1e-9 || bR >= hi - 1e-9;      /* 极小点出窗 ⇒ 拟出来的 Re/k 都是窗口假象（第 9 章立过的规矩） */
        cache.st[g] = { Re: bound && !edge ? bR - 0.5 * (E(bR + h) - E(bR - h)) / d2 * h : null, k: d2 / (h * h), E0: best,
          mono: !bound, edge: bound && edge, well: bound && !edge ? KAT - best : null, tail: E(hi) - KAT };
      }
      return cache.st[g];
    }
    function step() {
      th = (th + 3) % 180;                                      /* 运行 = 把整条键转起来：协变档不动，实验室档会自己抖（3°/帧 ⇒ 半圈约 1 秒） */
      const el = document.getElementById('th');
      if (el) { el.value = th.toFixed(0); el.dispatchEvent(new Event('input')); }   /* 同步滑块与标签：UI 不许撒谎 */
    }
    function set(k, v) {
      if (k === 'gear') gear = Math.round(v); else if (k === 'R') R = v;
      else if (k === 'al') al = v; else if (k === 'off') off = v; else if (k === 'Zl') Zl = v;
      else if (k === 'place') place = Math.round(v); else if (k === 'th') th = v; else if (k === 'excl') excl = Math.round(v);
    }
    function metrics() {
      const s = cur(), f = fit(gear), full = fit(0), bb = bsse(Math.max(off, 0.3), al), eb = exclBook();
      const E0 = En(R, gear, 0, place);                          /* 同一摆位规则下 θ=0 的能量：取向不变性的当场对账 */
      const a1 = gname[gear] + '｜' + s.n + ' 个基函数｜E=' + s.E.toFixed(6) + ' Ha｜对完整档 ΔE=' + ((s.E - En(R, 0)) * KJ).toFixed(1) + ' kJ/mol'
        + '｜λ_min(S)=' + s.smin.toExponential(2) + (s.smin < 1e-10 ? ' ⇒ 基组线性相关，能量是废的' : '');
      const a2 = (f.Re === null ? (f.edge ? '极小点出窗（R 扫到 1.1…6.0 ⇒ 拟出来的 Re/k 都是窗口假象，不报）' : '无极小（势面单调 ⇒ 没有键长可报）') : 'Re=' + f.Re.toFixed(4) + '（Δ=' + (f.Re - full.Re >= 0 ? '+' : '') + (f.Re - full.Re).toFixed(4) + ' a₀）')
        + (f.Re === null ? '' : '｜k=' + (100 * (f.k / full.k - 1) >= 0 ? '+' : '') + (100 * (f.k / full.k - 1)).toFixed(1) + ' %')
        + '｜阱深（对闭式 K1）' + (f.well === null ? '—（没有阱）' : f.well.toFixed(5) + ' vs 完整 ' + full.well.toFixed(5)) + ' Ha';
      const a3 = 'R=6 端点对闭式极限的残余=' + f.tail.toExponential(2) + ' Ha（完整档 ' + full.tail.toExponential(2) + '：负=最小基把成键泄漏到边界之外）｜断键端偏移=' + (f.tail - full.tail).toExponential(2) + '（负=伪键连产物一起吸住）｜QM 布居=' + s.pop.toFixed(4) + '（同核完整档恒 0.5000）'
        + '｜ghost 白捡 BSSE=' + (bb.b * KJ).toFixed(2) + ' kJ/mol（α_L=' + al.toFixed(2) + '）';
      const a4 = '取向账：θ=' + th.toFixed(0) + '° 相对 θ=0 差 ' + ((s.E - E0) * KJ).toFixed(2) + ' kJ/mol（协变摆位该是 10⁻¹⁶）'
        + (excl ? '｜排除表少算 ' + eb.drop.toFixed(1) + ' vs 闭式 ' + (excl === 1 ? eb.ana1.toFixed(1) : eb.anaWrong.toFixed(1) + '（对不上 ' + eb.ana1.toFixed(1) + '）') + ' kJ/mol' : '｜排除表：未排');
      return [a1, a2, a3, a4];
    }
    function draw(ctx, W, H) {
      const s = cur(), t0 = th * Math.PI / 180, c = Math.cos(t0), si = Math.sin(t0), bas = sys(R).bas;
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      const px = 8, py = 14, pw = 340, ph = 210, cx = px + pw / 2, cy = py + ph / 2, sc = (pw / 2 - 24) / 3.7;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, py, pw, ph);
      const V = (x, y) => [cx + x * sc, cy - y * sc];
      ctx.save(); ctx.beginPath(); ctx.rect(px + 1, py + 1, pw - 2, ph - 2); ctx.clip();
      ctx.fillStyle = 'rgba(85,217,239,.07)'; ctx.beginPath(); ctx.arc(cx, cy, 1.7 * sc, 0, 7); ctx.fill();
      ctx.strokeStyle = 'rgba(85,217,239,.45)'; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.arc(cx, cy, 1.7 * sc, 0, 7); ctx.stroke(); ctx.setLineDash([]);
      /* ρ(x) 沿分子轴（轴随 θ 转） */
      const mo = s.c, mx = (() => { let m = 0; for (let i = 0; i <= 68; i++) { const t = -3.4 + 6.8 * i / 68; let a = 0; for (let j = 0; j < bas.length; j++) { const n = Math.pow(2 * bas[j].a / Math.PI, 0.75); a += mo[j] * n * Math.exp(-bas[j].a * t * t); } m = Math.max(m, a * a); } return m || 1; })();
      ctx.strokeStyle = AM.colors.purple; ctx.lineWidth = 1.7; ctx.beginPath();
      for (let i = 0; i <= 68; i++) {
        const t = -3.4 + 6.8 * i / 68; let a = 0;
        for (let j = 0; j < bas.length; j++) { const dt = t - bas[j].A[0] * c - bas[j].A[1] * si, n = Math.pow(2 * bas[j].a / Math.PI, 0.75); a += mo[j] * n * Math.exp(-bas[j].a * dt * dt); }
        const amp = a * a / mx * 1.25, p = V(t * c - amp * si, t * si + amp * c);
        i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]);
      }
      ctx.stroke(); ctx.lineWidth = 1;
      const L = V(-R / 2 * c, -R / 2 * si), B = V(R / 2 * c, R / 2 * si);
      ctx.strokeStyle = AM.colors.green; ctx.lineWidth = 2.6; ctx.beginPath(); ctx.moveTo(L[0], L[1]); ctx.lineTo(B[0], B[1]); ctx.stroke(); ctx.lineWidth = 1;
      if (place === 1) {
        ctx.strokeStyle = AM.colors.amber; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(B[0], B[1]); ctx.lineTo(B[0] + 1.5 * sc, B[1]); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = AM.colors.amber; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('实验室 x', B[0] + 1.5 * sc - 22, B[1] - 3);
      }
      const dot = (p, col, r, tag) => {
        ctx.fillStyle = col; ctx.beginPath(); ctx.arc(p[0], p[1], r, 0, 7); ctx.fill();
        ctx.fillStyle = '#050c18'; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(tag, p[0], p[1] + .5);
      };
      const dir = place === 0 ? [c, si] : [1, 0], sk = (k) => V(R / 2 * c + k * dir[0], R / 2 * si + k * dir[1]);
      dot(L, AM.colors.green, 6, 'H');
      if (gear === 1) dot(B, AM.colors.red, 6, '+');
      else if (gear === 4) dot(sk(off), AM.colors.text, 6, 'g');
      else if (gear === 5) { dot(sk(-off), AM.colors.text, 5.5, 'h'); dot(sk(off), AM.colors.text, 5.5, 'h'); if (Zl > 0) dot(B, AM.colors.green, 5.5, Zl.toFixed(1)); }
      else dot(sk(off), gear === 3 && Math.abs(al - A0) > 1e-9 ? AM.colors.pink : AM.colors.green, 6, gear === 2 ? 'H' : 'L');
      ctx.restore();
      ctx.fillStyle = AM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText(gname[gear] + '：QM 区 ' + bas.length + ' 个 s 函数、1 个电子', px + 4, py + 3);
      ctx.fillStyle = AM.colors.purple; ctx.fillText('ρ(x) 沿轴（紫）；灰虚线圆=QM 区', px + 4, py + 17);
      ctx.fillStyle = place === 0 ? AM.colors.green : AM.colors.red;
      ctx.fillText(place === 0 ? 'link 方向=键轴（协变）' : 'link 方向=实验室 x（破旋转不变性）', px + 4, py + ph - 15);
      /* 能量分项 */
      const bx = 360, bw = 208, segs = [['电子项', s.el, AM.colors.cyan], ['核–核', s.rep, AM.colors.green], ['核–MM', s.pol, AM.colors.purple], ['MM–MM', s.qmm, AM.colors.amber]];
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(bx, py, bw, 126);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('能量分项 (Ha)', bx + 5, py + 4);
      const amx = Math.max.apply(null, segs.map(x => Math.abs(x[1]))) || 1;
      segs.forEach(([nm, v, col], i) => {
        const yy = py + 22 + i * 21, wv = Math.abs(v) / amx * (bw - 116), x0 = bx + 6 + (bw - 116) / 2;
        ctx.fillStyle = col; ctx.fillRect(v < 0 ? x0 - wv : x0, yy, Math.max(1, wv), 12);
        ctx.strokeStyle = 'rgba(158,176,206,.4)'; ctx.beginPath(); ctx.moveTo(x0, yy - 2); ctx.lineTo(x0, yy + 13); ctx.stroke();
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(nm, bx + 5, yy + 12);
        ctx.textAlign = 'right'; ctx.fillText(v.toFixed(5), bx + bw - 5, yy + 1);
      });
      const dfull = s.E - En(R, 0);
      ctx.fillStyle = Math.abs(dfull) < 1e-12 ? AM.colors.green : AM.colors.red; ctx.textAlign = 'left';
      ctx.fillText('E=' + s.E.toFixed(6) + '｜对完整档 ' + (dfull >= 0 ? '+' : '') + (dfull * KJ).toFixed(1) + ' kJ/mol', bx + 5, py + 110);
      /* 读数条 */
      const rx = 582, rw = W - 590, f = fit(gear), full = fit(0), bb = bsse(Math.max(off, 0.3), al), eb = exclBook();
      const E0 = En(R, gear, 0, place), rot = (s.E - E0) * KJ;
      const rows = [
        ['ΔRe', f.Re === null ? 100 : Math.min(100, Math.abs(f.Re - full.Re) * 220), f.Re === null ? (f.edge ? '出窗' : '单调') : ((f.Re - full.Re >= 0 ? '+' : '') + (f.Re - full.Re).toFixed(4)), f.Re === null ? AM.colors.red : AM.colors.cyan],
        ['Δk/k', f.Re === null ? 0 : Math.min(100, Math.abs(100 * (f.k / full.k - 1))), f.Re === null ? '—' : (100 * (f.k / full.k - 1)).toFixed(1) + ' %', AM.colors.green],
        ['阱深', f.well === null ? 0 : Math.min(100, f.well * 900), f.well === null ? '—' : f.well.toFixed(5), f.well === null ? AM.colors.red : AM.colors.purple],
        ['断键端偏移', Math.min(100, Math.abs(f.tail - full.tail) * 900), (f.tail - full.tail).toExponential(2), AM.colors.amber],
        ['布居', Math.min(100, Math.abs(s.pop) * 100), s.pop.toFixed(4), s.pop > 0.98 || s.pop < 0.02 ? AM.colors.red : AM.colors.pink],
        ['λ_min(S)', Math.min(100, s.smin * 100), s.smin.toExponential(2), s.smin < 1e-10 ? AM.colors.red : AM.colors.text],
        ['BSSE', Math.min(100, bb.b * KJ * 3), (bb.b * KJ).toFixed(2), AM.colors.red],
        ['取向ΔE', Math.min(100, Math.abs(rot) * 4.7), rot.toFixed(2), Math.abs(rot) < 1e-6 ? AM.colors.green : AM.colors.red]
      ];
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(rx, py, rw, rows.length * 16 + 10);
      rows.forEach((r, i) => {
        const yy = py + 12 + i * 16;
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(r[0], rx + 6, yy);
        ctx.fillStyle = r[3]; ctx.fillRect(rx + 62, yy - 8, Math.max(2, Math.min(rw - 150, r[1] * (rw - 150) / 100)), 11);
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'right'; ctx.fillText(String(r[2]), rx + rw - 6, yy);
      });
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
      ctx.fillText('排除表少算 ' + (excl ? eb.drop.toFixed(1) : '0') + ' / 闭式 ' + eb.ana1.toFixed(1) + ' kJ/mol', rx + 6, py + rows.length * 16 + 6);
      /* 本档 E(R) 与完整档（走 curveSet 缓存，不在每帧重算） */
      const gy = py + ph + 6, gh = H - gy - 24;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, gy, W - 16, gh);
      const CC = curveSet(), Rs = CC.Rs, g0 = CC.cs[0], g1 = CC.cs[gear];
      let lo = Math.min.apply(null, [Math.min.apply(null, g0), Math.min.apply(null, g1)]);
      let hi = Math.max.apply(null, [Math.max.apply(null, g0), Math.max.apply(null, g1)]);
      const GX = v => px + 6 + (v - 1.1) / 4.9 * (W - 28), GY = v => gy + gh - 7 - (v - lo) / (hi - lo) * (gh - 19);
      ctx.strokeStyle = AM.colors.text; ctx.setLineDash([4, 3]); ctx.beginPath();
      g0.forEach((v, i) => i ? ctx.lineTo(GX(Rs[i]), GY(v)) : ctx.moveTo(GX(Rs[0]), GY(v))); ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = AM.colors.cyan; ctx.lineWidth = 2.2; ctx.beginPath();
      g1.forEach((v, i) => i ? ctx.lineTo(GX(Rs[i]), GY(v)) : ctx.moveTo(GX(Rs[0]), GY(v))); ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = AM.colors.amber; ctx.beginPath(); ctx.arc(GX(R), GY(Math.max(lo, Math.min(hi, s.E))), 3.6, 0, 7); ctx.fill();
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('E(R)：青=当前档（' + gname[gear] + '）、灰虚=完整档；纵轴范围含全部六档以外的两档 ⇒ 只看形状', px + 6, gy + 4);
      ctx.fillText('运行 = 把这条键转起来：协变档的读数一动不动，实验室档会自己抖。', 8, H - 8);
    }
    function chart(ctx, W, H) {
      const Ht = H - 122;
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      /* 上左：六档 E(R) */
      const p1 = { l: 46, r: W / 2 + 6, t: 10, b: 24 };
      const CC = curveSet(), Rs = CC.Rs, cs = CC.cs, cols = [AM.colors.text, AM.colors.red, AM.colors.cyan, AM.colors.pink, AM.colors.purple, AM.colors.amber];
      const lo = Math.min.apply(null, cs.map(a => Math.min.apply(null, a))), hi = Math.max.apply(null, cs.map(a => Math.max.apply(null, a)));
      const cl = v => Math.max(lo + 1e-9, Math.min(hi - 1e-9, v));
      AM.plot(ctx, W, Ht, p1, cs.map((c2, g) => ({
        x: Rs, y: c2.map(cl), color: cols[g], w: g === gear ? 2.4 : 1.2, dash: g === 0 ? [4, 3] : (g === gear ? [] : [2, 3]),
        label: gname[g] + (g === gear ? ' ←当前（出框者压到边界）' : ''), row: Math.min(5, g)
      })), { x0: 1.1, x1: 6.0, y0: lo, y1: hi, xlabel: 'E(R) 六档对照 (Ha)' });
      /* 上右：E vs 取向 θ，两种摆位 */
      const p2 = { l: W / 2 + 10, r: 14, t: 10, b: 24, keep: true };
      const OC = orient(), ts = OC.ts, ec = OC.ec, el = OC.el;
      const lo2 = Math.min.apply(null, ec), hi2 = Math.max.apply(null, el), span = Math.max.apply(null, el) - Math.min.apply(null, el);
      AM.plot(ctx, W, Ht, p2, [
        { x: ts, y: ec, color: AM.colors.green, w: 1.8, label: 'link 跟键轴（极差 ' + (Math.max.apply(null, ec) - lo2).toExponential(1) + '）' },
        { x: ts, y: el, color: AM.colors.red, w: 2, label: '钉在实验室 x：极差 ' + span.toFixed(2) + ' kJ/mol', row: 1 }
      ], { x0: 0, x1: 180, y0: lo2, y1: hi2, xlabel: 'E(θ) 当前档 (kJ/mol)：转方向能量就该不动' });
      /* 下横条：BSSE + 排除表 */
      const w3 = (W - 46) / 2, q1 = { l: 46, r: w3 + 8, t: Ht + 10, b: 22, keep: true }, q2 = { l: 46 + w3, r: 8, t: Ht + 10, b: 22, keep: true };
      const BC = bsseCurves(), ds = BC.ds, b1 = BC.b1, b2 = BC.b2;
      AM.plot(ctx, W, H, q1, [
        { x: ds, y: b1, color: AM.colors.cyan, w: 1.8, label: 'BSSE(α=0.30)' },
        { x: ds, y: b2, color: AM.colors.red, w: 1.6, dash: [4, 3], label: 'BSSE(α_L=' + al.toFixed(2) + ')', row: 1 }
      ], { x0: 0.3, x1: 2.5, y0: 0, xlabel: 'ghost 白捡的能量 (kJ/mol) vs 距离：越 diffuse 捡得越多' });
      const eb = exclBook(), bx = [0, 1, 2], by = [0, eb.ana1, excl === 0 ? 0 : eb.drop];
      AM.plot(ctx, W, H, q2, [
        { x: bx, y: [eb.ana1, eb.ana1, eb.ana1], color: AM.colors.text, w: 1.4, dash: [3, 3], label: '闭式 Zq/d=' + eb.ana1.toFixed(1) },
        { x: bx, y: by, color: excl === 0 ? AM.colors.green : (excl === 1 ? AM.colors.cyan : AM.colors.red), w: 2, label: ['不排', '排对对象', '排错下标'][excl] + ' ⇒ 少算 ' + by[excl].toFixed(1) }
      ], { x0: 0, x1: 2, y0: 0, xlabel: '排除表的账 (kJ/mol)：排掉的必须等于 Zq/d' });
      ctx.fillStyle = excl === 2 ? AM.colors.red : AM.colors.text; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText(excl === 2 ? '排错对象：少的是另一对的 Zq/d，自洽但不讲理' : '布居不受影响（排的是核对核项）', q2.l + 4, q2.t + 22);
    }
    return { set, step, draw, chart, metrics };
  }
});
