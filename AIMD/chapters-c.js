/* MC/AIMD 共用命名规避：本站 chapters-a/b 已占用 MU_H / PAD / C / DM7 等，这里一律带 9 前缀。 */

AM.register(9, {
  eyebrow: '第 9 章 · QM/MM',
  title: '把盒子切成两半：边界上的账必须能平，极化是"进哈密顿量"才算得到的那一份',
  intro: 'QM/MM 的全部承诺是"只对局部解电子"。代价是那道边界：环境的电荷究竟怎么进到 QM 区的哈密顿量里，决定了你算的是哪个物理。本章把 QM 区放在站内最熟的那个模型上（两个 1s 高斯、一个电子的 H₂⁺，矩阵元全是闭式），MM 区就是几个点电荷——于是力学嵌入、冻结密度静电、自洽静电三种记账能在同一个模型上逐个对表，连"漏掉一项差多少"都能算到 10⁻¹³。边界上最贵的一格是<b>共价键跨过去</b>：那不是"静电记在哪一档"，而是波函数少了一个基函数，所以本章把"切键 / 链接原子 / 忘删电荷"也做成四档可对表的闭式。最后把 MM 粒子放开让它动——<b>第一个坏掉的守恒律不是能量，而是作用–反作用</b>。',
  demo: '密度、能量分解、键长的溶剂化位移、电荷渗漏、切键/链接原子的四档边界，与 MM 也动之后的守恒',
  caption: '上左：沿键轴电子密度 ρ(x)（两条：当前模式的实线、孤立分子的虚线）、两个核与 MM 点电荷（红=正、蓝=负），箭头是该电荷受力的方向与大小；切键/双计那两档会把边界那一格画成红 +1，MM 也动时粉色折线是电荷的飞掠轨迹。上中：能量分解堆叠条（电子项、核–MM、MM–MM、核–核）与力学/冻结/自洽三种记账的总能量刻度。上右：五条读数条。下图左：平衡键长的位移 ΔRe 对电荷距离 d（力学 vs 自洽两条，白点=当前 d）。下图右：电子–电荷相互作用 g(d) 与把它当点电荷的 1/d（对数轴），标出上界 2k/√π 与 1 % 判据。下横条：MM 固定时是四档边界的 E(R)（键完整 / 切键 / link / link 不删电荷）与孤立原子极限；MM 也动时换成两张守恒图——ΔH/|H₀| 与 ΔP_x(t)。',
  steps: 4,
  formats: {
    q: v => 'MM 电荷 q=' + v.toFixed(2) + ' |e|（0 ⇒ 退回孤立分子，这是本模型的自检锚）',
    dd: v => '电荷到键中点的距离 d=' + v.toFixed(2) + ' a₀（模型键长 Re≈2.40）',
    ang: v => '电荷方位 θ=' + Math.round(v) + '°（0=键轴方向；90=垂直平分线 ⇒ 宇称禁止极化）',
    mode: v => ['力学嵌入：电荷只跟 QM 核作用，电子完全不知道它存在', '冻结密度静电：加上电子–电荷作用，但密度不许极化', '自洽静电嵌入：电荷进哈密顿量 ⇒ 密度当场极化'][Math.round(v)],
    cut: v => ['边界：整条键留在 QM 区（本章默认，只有静电跨过边界）', '边界：把右半边那颗核交给 MM——它在 QM 区的基函数一起删掉 ⇒ 共振项没了', '边界：加一个 link 原子（+1 核 + 1s 进 QM，MM 那份电荷删掉）', '边界：加了 link 却忘记删 MM 电荷 ⇒ 那一格被算两次（真实程序里的 1-3 排除表写错）'][Math.round(v)],
    mm: v => ['MM 粒子固定不动（本章前面的做法）：只积分键长，反作用没有对象', 'MM 也动：五个自由度（质心 X/Y、键长 R、电荷 cx/cy）全部由同一个 E 差分出力 ⇒ 作用–反作用天然成对', 'MM 也动，但电荷那一侧改用"含电子项"的解析力，分子仍用力学嵌入的能量 ⇒ 两个力不同源（真实程序里最常见的守恒灾难）'][Math.round(v)],
    dt: v => 'dt=' + v.toFixed(1) + ' a.u.（' + (v * 0.0241888).toFixed(3) + ' fs）· 速度 Verlet 只传播键长',
    charge2: v => Math.round(v) === 1 ? '第二个电荷：q₂=−0.15，放在 (2.5, 0.1, −0.4)（用来验交叉项与"负电荷进区反而升能量"）' : '只放一个电荷（干净地看极化与渗漏）'
  },
  lesson: `
<h2>边界不是几何问题，是记账问题</h2>
<p>QM/MM 的总能量写成三块：E = E_QM + E_MM + E_QM/MM。危险全在第三块。本站这份模型里它每一项都有闭式，所以能逐条对表：把某个环境的点电荷从"MM 侧"挪进"QM 侧"（写进哈密顿量），只要它跟 QM 核与别的 MM 电荷的作用同时搬过去，总能量<b>一位小数都不变</b>——实测 −0.262245077638 vs −0.262245077638（差 &lt;10⁻¹⁴）。而两种最常见的漏项各差多少，也能精确报出来：漏掉"区内×区外"的交叉项，能量恰好差 −q₁q₂/r₁₂ = 0.010867853 hartree；漏掉区内电荷与 QM 核的作用，恰好差 −W_nuc(q₂) = 0.127720234 hartree。<b>差值精确等于某一项解析式，这是"记账"层级的体检，不是"多跑一会儿"能补的。</b></p>
<h2>三种嵌入，三个不同的物理</h2>
<table class="nums"><thead><tr><th>记账方式</th><td>总能量（R=1.4，两个电荷 +0.2 / −0.15）</td><td>比上一种多算了什么</td></tr></thead><tbody>
<tr><th>力学嵌入</th><td>−0.26224508</td><td>只有核–MM 与 MM–MM：电子完全不知道环境存在</td></tr>
<tr><th>冻结密度静电</th><td>−0.33119038</td><td>+ 电子–MM 作用（用不变化的密度）</td></tr>
<tr><th>自洽静电嵌入</th><td>−0.33203817</td><td>+ 感应（密度自己极化）</td></tr>
</tbody></table>
<p>力学嵌入在这里丢掉 <b>0.06979 hartree</b>——2 kcal/mol 量级的一千倍。它<b>不总是把能量抬高</b>：把 +0.2 那个电荷划进 QM 区，能量降 0.1297 hartree；把 −0.15 那个划进去，能量反而升 0.0598。<b>差值的符号跟着 −q 走</b>，因为丢掉的那一项是"电子与它的静电作用"。同一份能量里，感应能是最后那 0.000848 hartree，只有约电子–MM 项的 0.7 %——但它是<b>唯一一个只有让电子进哈密顿量才拿得到的部分</b>。</p>
<h2>极化有两条独立算法，它们必须给同一个数</h2>
<p>二能级模型自己给出闭式 α = 2μ²_gu/ΔE，这里 μ_gu = R/(2√(1−S²))；<b>在 R=1.4 处</b> μ = 1.049860、ΔE = 0.603931 ⇒ <b>α = 3.65011</b>；另一条路是有限场差分 α = −[E(+F)−2E(0)+E(−F)]/F²，F=10⁻³ 时给 <b>3.65010（差 0.00 %）</b>，F=10⁻² 差 0.03 %，F=5×10⁻² 差 0.74 %，且剩余误差严格按 F² 收缩（F 从 0.02 到 0.2 放大 10 倍，误差放大 82 倍 ≈ 100——三阶项被宇称禁掉了，因为 E(F) 是 F 的偶函数）。画布上那个 α 读数<b>随键长一起变</b>（平衡处 2.3994 已经是 10.53），因为 α ∝ R²/ΔE 而极小基只留了两个态：真实分子里电子云的可压缩性由一大堆激发态分摊，这里全压在一条 g→u 跃迁上 ⇒ 数量级能看、绝对值偏大。而解离极限处 ΔE→0 让 α 发散，那一份<b>不是</b>基组毛病——无限小的场真的能把电子从一半搬到另一半（电荷转移）。这条闭式于是同时给了数量和它的可信范围。</p>
<p>自洽嵌入比冻结密度多出来的那一份就是感应能，它该等于 −½αF²。实测把电荷放到远处：d=40 时比值 <b>1.0006</b>，且偏离按 (R/d)² 收缩（余量序列 0.0666、0.0160、0.0039、0.0006，相邻比 4.2、4.1 ⇒ 每把距离翻倍就 ÷4 ✓）。近处两件事同时登场：d=4 时高估 6.7 %（场在键长尺度上不均匀，中心处的 F 不代表分子感受到的 F），d=2 时比值掉到 <b>0.65</b>——二能级体系的感应偶极会<b>饱和</b>（电子已经被拉到一边去了，没法再拉），−½αF² 却会一直长。<b>任何说"线性响应"的公式都自带一个适用半径，把分子当点极化率也一样。</b></p>
<h2>电荷渗漏：把 QM 电子当点电荷是灾难性的</h2>
<p>环境电荷与 QM 电子的相互作用精确值是 <b>g(d)=erf(kd)/d</b>——归一化高斯势的闭式，本站用 4000 点一维求积独立验到 <b>3×10⁻⁶</b>。它有界：d→0 时饱和到 <b>2k/√π = 0.874039</b>；而"把电子看成一团点电荷"的 1/d 在 d=0.05 时给出 20.0，<b>高估 22.9 倍</b>（d=0.2 高估 5.8 倍、d=1 还有 1.4 倍）。什么时候能当点电荷用？判据是解析的：erf(kd) ≥ 0.99 ⇒ d ≥ erf⁻¹(0.99)/k = <b>2.3514</b>（实测扫出来的交点 2.3528）。这就是实务里"MM 电荷不能贴近 QM 区边界"这条纪律的定量版本，也是为什么会有"链接原子 / 缓冲区 / 剔除（exclude）方案"这些发明的原因。</p>
<h2>边界上最贵的一格：共价键跨过去怎么办</h2>
<p>上一节那条判据（"MM 电荷不许贴近 QM 区"）在实务里的下一个问题就来了：<b>如果贴着的不是一个电荷、而是一根共价键的另一半？</b>把滑块的"边界切在哪"从 0 拖到 1，就是问这个：右边那颗核交给 MM，它在 QM 区的基函数一起被删掉。丢掉多少有闭式——完整档的电子能量是 (h+o)/(1+S)，只剩一个基函数之后它是 h ⇒ <b>差 (o−hS)/(1+S) = −0.096160 hartree = 252 kJ/mol</b>，探针电荷归零时页面那格报的差与这条闭式<b>逐位相符（&lt;10⁻¹³）</b>。默认参数（q=+0.2 摆在轴上 d=3）下差只大不小：实际多丢 <b>0.029204 Ha</b>，那是被一起丢掉的电子–探针项与极化。<b>拿本章前面的账对照：三种嵌入之间是 0.0698 与 0.00085 hartree，切一根键是 0.096 hartree ——静电是一成两成的账，共价键是十成的账，而且换嵌入方式一点都救不了它。</b></p>
<p>为什么"把边界核当点电荷"补不回来？在这个模型里核与点电荷对电子给的是<b>同一个 g(d)</b>，所以那份吸引是自动逐项补回的（切键+静电的电子项恰好等于完整档的对角元 h，差为 0）——可是成键从来不靠吸引，靠的是非对角元 o 与重叠 S 给的<b>共振</b>。于是势面直接塌了：<b>力学嵌入只剩 +1/R，静电嵌入只剩 erfc(kR)/R，两条曲线从 R=1.4 到 3.4 全程单调下降到孤立原子极限 K=1.5α−g(0)=−0.4240，一个势阱都没有</b>（画布下横条那四条 E(R) 就是这件事：琥珀色那条一路单调、根本没有底，红色那条一路往框外掉）。页面因此<b>不报</b>切键档的 Re：拿抛物线去拟一条单调曲线会编出一个假键长，本站选择直接印"无极小（势面单调，键已不存在）"，初始几何退回孤立分子的 Re。</p>
<p>第二档（cut=2）是链接原子：把一颗 +1 核加一个 1s 放回 QM 区，<b>同时删掉 MM 侧那份电荷</b>。在这个模型里它与完整档<b>逐位相同——差不是 10⁻¹³，是 0 个 bit</b>，因为"加链接原子"本质就是把键接回去，代价是 QM 区多一个中心（第 4 章那笔 on-the-fly 的账立刻变贵）。真正的成本在下面这档：如果把链接原子放进去却<b>忘了删 MM 那份电荷</b>，核–核那一格是 +1/0=∞，所以任何 QM/MM 程序都必须有一张"排除表"；而排除表往往只排掉了<b>核</b>，没排掉<b>电子</b>——于是电子凭空多出一个 −g(0)=−0.874 的自吸引，症状是<b>边界中心的布居从 0.352 涨到 0.906、能量低 0.3667 Ha = 963 kJ/mol、体系总电荷凭空多 +1</b>（这组数在 q=0、R=2.3994 上算；页面默认带着 +0.2 探针、几何还随轨迹漂，读数就落在 0.62→0.99 与 987 kJ/mol 附近——<b>会漂正是这一档的病：它没有势阱</b>）。所以查这一类 bug 的第一嫌疑人不是能量：<b>Σq_QM + Σq_MM 必须等于形式电荷</b>，这条判据不用跑任何自洽场就能查。</p>
<p>最后一条是本章主线的回声：切键之后<b>极化恒等于零</b>——1×1 里没有可极化的自由度，冻结与自洽<b>严格相等</b>（两个都是 −0.309371），而同参数完整档的感应是 0.003151 Ha。前面那句"极化是唯一只有让电子进哈密顿量才拿得到的部分"，在共价边界上要改口成：<b>键跨边界时你连"冻结密度"都没得选，因为密度已经被删掉一半了。</b>本站只把这一层的<b>记账</b>做到闭式可审；真实链接原子还带着一整套没在这里做的纪律——伪键用多大的核电荷与哪些参数（Ahlrichs 的饱和碳、LWH 那对指在键外的 sp 杂化、Gasteiger 的电荷分配）、排除表要排到 1-3 还是 1-4、链接原子摆在键方向上还是沿用原子的力场几何。这些是"能算"与"算得准"之间的距离，也是第 11 章要去真实软件里对表的东西。</p>
<h2>宇称：垂直于键轴的电荷一点都不极化它</h2>
<p>把电荷放在键轴的<b>垂直平分线</b>上，扰势对 x→−x 是偶的，而基态是偶宇称 ⇒ ⟨x̂⟩ 严格为 0（实测 5.6×10⁻¹⁶）。同一距离放到轴上，⟨x̂⟩ = −0.114973。<b>符号也值得说清</b>：p = Σq·r，正电荷在 +x 端 ⇒ 电子往 +x 去 ⇒ p 为负；不少量子化学软件报的"偶极矩"是 −p，所以两边差一个符号——对表前先查约定。这条宇称禁止也提醒：<b>最小基组只有 g/u 两个态，任何垂直于键轴的极化它都给不出来</b>，不是物理没有，是基组没有。</p>
<h2>力与动力学：MM 原子上力的三个来源</h2>
<p>变分求得的波函数让 Hellmann–Feynman 成立（隐式导数项恒为零），所以力可以有两条独立算法：解析闭式给 0.1304253843，中心差分的数值梯度给 0.1304254432，<b>差 5.9×10⁻⁸</b>（差分步长 10⁻⁶ 的截断误差量级）。这个力由三处来，缺一不可：电子项 −0.047027、QM 核项 +0.179022、其它 MM 电荷项 −0.001569。用力学嵌入算同一个位置的力会给 0.177453，<b>差 36.1 %</b>——差的不只是一个常数，而是键长与振动的走向。</p>
<p>本模型的平衡键长 Re = 2.3994（页面扫描的抛物线精修；把网格细化到 10⁻⁵ 给 2.399060）、曲率 k = d²E/dR² = 0.09152——与第 7 章用的 RE0=2.4、K0=0.091 是同一条曲线。放一个 +0.2 的电荷在轴上 d=3 处：力学嵌入说键长缩 <b>0.192 a₀</b>、刚度升 <b>68 %</b>；自洽嵌入说缩 <b>0.118 a₀</b>、升 <b>37 %</b>（画布读数条最后一行的 <code>Δk/k</code> 标签就是它）。<b>允许极化把力学嵌入的高估削掉 38 %</b>（Δω/ω 约是 Δk/k 的一半 ⇒ 振动频率本身变化百分之十几）。方向也别忽略：这里的电荷缩键、增刚；把同一个电荷挪到垂直平分线上，自洽与冻结<b>严格重合</b>（感应=0，宇称禁止），键长变成伸长 +0.046——而力学嵌入仍给出 +0.091，差了一倍，因为它连"冻结密度"那份电子–MM 吸引都丢了。<b>极化不是唯一的一份账，甚至不是最大的一份。</b>这就是溶剂化位移（solvatochromism）的最小可计算版本，也是第 4 章那句"AIMD 的历史就是让第 3 步变便宜"的另一面：<b>省电子求解次数不能省掉边界上的账。</b></p>
<h2>把 MM 区也动起来：第一件炸的事不是能量，是作用–反作用</h2>
<p>前面所有读数里 MM 电荷都是被钉住的——可是"环境"当然会动。把滑块"MM 动不动"切到 1，体系就有五个广义坐标：分子质心 (X,Y)、键长 R、电荷 (x,y)，质量分别是 4μ、μ、M_MM=2000 mₑ（两核等质量 m 时 T=mẊ²+(m/4)Ṙ²，要让它与"固定质心"那档的约化质量 μ 对得上就得 m=2μ ⇒ 质心质量 4μ——<b>质量矩阵写错，振子的周期就错一倍</b>）。这里要的是守恒律，不是某种离子，所以电荷取 2000 的重粒子。<b>唯一的纪律是：五个方向的力必须从同一个 E 差分出来。</b>这样做之后第一件漂亮事是免费的——平移不变性让"质心受到的力 + 电荷受到的力"<b>逐位等于 0.0e+0</b>，不是近似；第二件是跑 2000 步（dt=2 a.u.）NVE 之后，<b>ΔH/|H₀| = 6.6×10⁻⁵</b>（自洽）、6.5×10⁻⁵（冻结）、9.3×10⁻⁵（力学），而总动量的漂移只剩差分噪声 <b>1.3×10⁻⁸ / 3.7×10⁻⁹ / 1.9×10⁻⁹</b>；把 dt 从 8 一路减半到 1（固定总时长 4000 a.u.），能量漂移给 2.59×10⁻⁴ / 6.37×10⁻⁵ / 1.58×10⁻⁵ / 3.92×10⁻⁶ ⇒ <b>相邻比 4.07 / 4.03 / 4.03</b>——第 1 章那笔二阶账在五自由度的 QM/MM 上照样成立。第三件是本章主线换个说法：<b>含电子项的解析力与能量梯度对 MM 电荷也逐位相符</b>（forceOn 给 0.069111、−∂E/∂x 给 0.069111，差 5.7×10⁻¹¹）——Hellmann–Feynman 不只对核成立，变分波函数把谁的位置求导都一样。</p>
<p>切到 2 就是那段话的反面：把<b>电荷</b>那一侧的力换成"含电子项"的解析力，而<b>分子</b>那一侧仍然从力学嵌入的能量取力。两边都"看着对"——解析力是本章前面推出来的闭式，能量是标准的力学嵌入——<b>但它们不是同一个函数的梯度</b>，于是第三定律当场破：起始几何上力学嵌入给电荷的力是 0.102605，而含电子的自洽力是 0.069111，<b>缺的 0.033494（占 33 %）没有反作用对象</b>；积分 2000 步之后<b>总动量漂到 11.5 a.u.</b>（那颗电荷自己的动量才 20 a.u. 量级，等于凭空造出半个体系的动量），而能量也不再守恒：<b>ΔH/|H₀| = 21 %</b>。这一档要配"力学嵌入"才看得见破缺（若两边都用自洽，力与能量同源，漂移只剩 1.2×10⁻⁵）。真实程序里这类 bug 长得五花八门：极化力没写、只写了能量里的静电嵌入、约束/SHAKE 之后才取力、或者 MM 那侧用了截断而 QM 侧没截——<b>症状都不是"能量不守恒"，而是动量悄悄漂走</b>，所以每次改力都要把 ΣF 与 P(t) 这两条一起测。</p>
<p>两条实现上的诚实边界。其一，<b>撞核保护</b>：这个模型里核与 MM 电荷之间只有 1/d 的吸引/排斥，没有短程排斥（真实力场会加 soft core 或靠截止与约束回避），所以电荷一旦贴到 0.22 a₀ 以内本站就直接停下，把理由写进读数末尾（"已停下：电荷撞进核的 1/d 奇点里"）而不是只写状态栏——状态栏会被下一次点击覆盖，理由必须留在能看见的地方。触发办法：把 q 拖成 −0.4、d 拖到 1.6，几步就撞上；把 d 拖回 4 就重新起飞。其二，<b>差分步长必须跟着坐标尺度走</b>：平移坐标会跑到上百 a₀，固定 h=10⁻⁵ 时有效相对步长只剩 10⁻⁸，减法精度被商掉——第一版就这样把"守恒"的动量吹到 10⁻⁵ 量级，看起来像代码错了其实是步长错了。改成 h=max(1,|q|)·10⁻⁶ 之后，同一档的漂移就落回 10⁻⁸/10⁻⁹。</p>
<h2>本章的八本账</h2>
<ul>
<li>q=0 ⇒ 逐位退回 AM.Dimer（1e-13），且孤立 Re/k 与第 7 章的常数同一条曲线。</li>
<li>三种嵌入的能量阶梯：力学 −0.262245 → 冻结 −0.331190 → 自洽 −0.332038；漏项差值精确等于 −q₁q₂/r₁₂ 与 −W_nuc。</li>
<li>α 两条路：闭式 3.65011 vs 有限场 3.65010，剩余误差按 F² 收缩（比 82，期望 100）。</li>
<li>感应能按 q² 标度（双对数斜率 2.0103）；远场 → −½αF²，偏差按 (R/d)² 收缩，d=2 处二能级饱和到 0.65。</li>
<li>渗漏：g(d) 有界 2k/√π、1/d 在 d=0.05 高估 22.9 倍，1 % 判据解析等于 erf⁻¹(0.99)/k。</li>
<li>力：解析 vs 数值 5.9×10⁻⁸；三个来源缺一不可；力学嵌入的力偏 36.1 %。</li>
<li>切一根跨边界的键：丢掉的恰好是共振项 (o−hS)/(1+S)=0.096160 Ha=252 kJ/mol（q=0 逐位相符）；势面单调无阱；link 原子与完整档差 0 bit；忘删 MM 电荷 ⇒ 布居 0.352→0.906、能量低 0.367 Ha、总电荷多 +1。</li>
<li>MM 也动（五自由度，力全从同一个 E 差分）：第三定律 F_质心+F_电荷 逐位 = 0.0e+0；2000 步 NVE 的 ΔH/|H₀|=6.6×10⁻⁵ 且 dt 减半比 4.07/4.03/4.03；动量漂 10⁻⁸ 只剩差分噪声。混用不同源的力 ⇒ 缺 33 %的反作用、动量漂到 11.5 a.u.、能量漂 21 %。Hellmann–Feynman 对电荷也成立（5.7×10⁻¹¹）。</li>
</ul>
<p>接 <a href="../QM/chapter-14.html">QM 站第 14 章</a>（同一套高斯基组积分，那里算的是分子本身）、<a href="../MD/index.html">MD 站</a>（点电荷力场与截断的全部纪律都写在那里）、以及本站<a href="chapter-04.html">第 4 章</a>（on-the-fly 梯度的代价账）。<b>本章没做的两件事也要说清</b>：这里的"链接原子"只是一个 1s 加一颗 +1 核——真实做法里伪键用哪种轨道（1s、指在键外的 sp 杂化对、还是有效核势）、它与第几层相邻原子的相互作用要进排除表（1-3 还是 1-4）、以及链接原子摆在键方向上还是沿用原子的力场几何，这些都没有闭式答案，只有软件里的选项；本站只把<b>记账</b>这一层做到能逐条审。另一件是<b>MM 只有一个粒子</b>：它能动、能把能量灌进键里（跑一趟 ΔR 能到 1.3 a₀），但"环境"要有一堆原子、要有恒温器（第 5 章）与真实的反应坐标热库（第 8 章）才算数。<b>下一步的自然选择就是把 MM 区扩到多体并挂上恒温器</b>：那时 QM/MM 与"经典 MD + 一小块量子区"的差别才完整显形。</p>`,
  sim(cfg, api) {
    const Q = new AM.QMMM(0.30), MU = 918.076;
    let q = cfg.q === undefined ? 0.2 : cfg.q, dd = cfg.dd || 3.0, ang = cfg.ang === undefined ? 0 : cfg.ang;
    let mode = cfg.mode === undefined ? 2 : Math.round(cfg.mode), dt = cfg.dt || 4, two = Math.round(cfg.charge2) === 1;
    let bondCut = cfg.cut === undefined ? 0 : Math.round(cfg.cut);   /* 0 完整 · 1 切键 · 2 link 原子 · 3 link 但没删 MM 电荷 */
    let mm = cfg.mm === undefined ? 0 : Math.round(cfg.mm);          /* 0 MM 固定 · 1 MM 也动（力与能量同源）· 2 混用不自洽 */
    const MQ = 2000;                                                 /* MM 粒子的质量（重环境基团；这里关心的是守恒律，不是某种离子） */
    let R = 2.4, V = 0, t = 0, Eref = null, neval = 0;
    let Xc = 0, Yc = 0, cxa = 3, cya = 0, vel = {}, mass = null;
    const COORD = ['X', 'Y', 'R', 'cxa', 'cya'];
    let trail = [], P0 = 0, dP = 0, dH = 0, H0 = null, collide = false, pHist = new AM.History(300);
    let eqCache = null, eqKey = '', curveCache = null, hist = new AM.History(420), hR = new AM.History(420);
    const mname = ['力学', '冻结', '自洽'], KJ = 2625.5;
    function bd(Rv, ch, m) { return Q.bond(Rv, ch, m, bondCut); }
    function chs() {
      const th = ang * Math.PI / 180;
      const p0 = mm === 0 ? [dd * Math.cos(th), dd * Math.sin(th), 0] : [cxa - Xc, cya - Yc, 0];   /* 引擎跑在分子参考系里 */
      const c = [{ q, p: p0 }];
      if (two) c.push({ q: -0.15, p: [2.5, 0.1, -0.4] });
      return c;
    }
    /* ---- MM 也动：5 个广义坐标 (X, Y, R, cxa, cya)，全部力都从同一个 E 差分出来 ----
       分子平动 (X,Y) 的质量是两颗核 2μ；内禀振动用约化质量 μ；MM 粒子用 MQ。
       能量只依赖"电荷相对质心"的距离 ⇒ 平移不变性 ⇒ F_X ≡ −F_cxa 逐位成立（数值上就是 0.0e+0）。 */
    function E5(s) {
      const ch = [{ q, p: [s.cxa - s.X, s.cya - s.Y, 0] }];
      if (two) ch.push({ q: -0.15, p: [2.5, 0.1, -0.4] });
      return bd(s.R, ch, curMode()).E;
    }
    function g5(s) {
      /* 差分步长要按坐标尺度归一：平移坐标会飞到上百 a₀，固定 h=1e-5 会让有效相对步长降到 1e-8 ⇒
         商掉减法精度（力从 10⁻⁵ 位起毛刺，跑久了还能把动量吹出 10⁻⁵）。所以用 max(1,|坐标|)·1e-6。 */
      const out = {};
      for (const a of COORD) {
        const h = Math.max(1, Math.abs(s[a])) * 1e-6;
        const A = Object.assign({}, s), B = Object.assign({}, s);
        A[a] += h; B[a] -= h;
        out[a] = -(E5(A) - E5(B)) / (2 * h); neval += 2;
      }
      return out;
    }
    function mixForce(s) {                      /* 混用那一档：MM 粒子拿"含电子项"的解析力，分子仍拿力学嵌入的能量 */
      const ch = [{ q, p: [s.cxa - s.X, s.cya - s.Y, 0] }], A = Q.at(s.R, ch, 'self');
      return Q.forceOn(s.R, ch, 0, A.c);
    }
    function initMM() {
      const th = ang * Math.PI / 180, r0 = Math.max(0.9, dd);
      const e = eqPts()[curMode()], iso = eqPts().none;
      R = e.Re === null ? iso.Re : e.Re; Xc = 0; Yc = 0;
      cxa = r0 * Math.cos(th); cya = r0 * Math.sin(th);
      const r = Math.hypot(cxa, cya) || 1, ux = -cxa / r, uy = -cya / r;       /* 指向分子的入射速度 + 一点切向 ⇒ 任何 (d,θ) 都是一次飞掠 */
      vel = { X: 0, Y: 0, R: 0, cxa: 0.012 * ux + 0.006 * (-uy), cya: 0.012 * uy + 0.006 * ux };
      /* 两核等质量 m、坐标 X∓R/2 ⇒ T = mẊ² + (m/4)Ṙ²；要与"固定质心"那档的约化质量 MU 一致就得 m=2·MU ⇒ M_X=4·MU */
      mass = { X: 4 * MU, Y: 4 * MU, R: MU, cxa: MQ, cya: MQ };
      trail = [[cxa, cya]]; P0 = mass.X * vel.X + mass.cxa * vel.cxa; dP = 0; dH = 0; H0 = null; collide = false;
      V = 8e-4; t = 0; Eref = null; hist = new AM.History(420); hR = new AM.History(420); pHist = new AM.History(300);
    }
    function set(k, v) {
      collide = false;                                            /* 任何滑块变化都解除"撞核自停"：d/θ 会重新起飞，dt/q 则让轨迹继续 */
      if (k === 'q') q = v; else if (k === 'dd') dd = v; else if (k === 'ang') ang = v;
      else if (k === 'mode') mode = Math.round(v); else if (k === 'dt') dt = v;
      else if (k === 'cut') { bondCut = Math.round(v); if (api && api.status) api.status(''); }
      else if (k === 'mm') { mm = Math.round(v); if (api && api.status) api.status(''); eqCache = null; Eref = null; reset(); return; }
      else if (k === 'charge2') two = Math.round(v) === 1;
      if (k === 'dd' || k === 'ang') { eqCache = null; if (mm > 0) { reset(); return; } }   /* 飞掠的初始条件由 d/θ 决定 ⇒ 改了就要重新起飞 */
      eqCache = null; Eref = null;
    }
    function reset() {
      if (mm > 0) { initMM(); return; }
      const e = eqPts()[curMode()], iso = eqPts().none;
      R = e.Re === null ? iso.Re : e.Re;                  /* 切键档没有极小 ⇒ 从孤立分子的平衡几何起步（键在那儿断开，不能拿 null 当初始条件） */
      V = 8e-4; t = 0; Eref = null; neval = 0;
      hist = new AM.History(420); hR = new AM.History(420);
    }
    function force(Rv) { const h = 1e-4, m = curMode(); neval += 2; return -(bd(Rv + h, chs(), m).E - bd(Rv - h, chs(), m).E) / (2 * h); }
    function stepMM() {
      if (collide) return;
      const s = { X: Xc, Y: Yc, R, cxa, cya };
      const KE = () => 0.5 * (mass.X * vel.X * vel.X + mass.Y * vel.Y * vel.Y + mass.R * vel.R * vel.R + mass.cxa * vel.cxa * vel.cxa + mass.cya * vel.cya * vel.cya);
      const kick = (f) => { for (const a of COORD) vel[a] += 0.5 * dt * f[a] / mass[a]; };
      const drift = () => { for (const a of COORD) s[a] += dt * vel[a]; };
      const at = (st) => { const g = g5(st); if (mm === 2) { const F = mixForce(st); g.cxa = F.vec[0]; g.cya = F.vec[1]; } return g; };   /* 只有电荷那一侧换了力的来源 */
      kick(at(s)); drift();
      kick(at(s));
      Xc = s.X; Yc = s.Y; R = s.R; cxa = s.cxa; cya = s.cya; t += dt;
      const H = E5(s) + KE(), Px = mass.X * vel.X + mass.cxa * vel.cxa;
      if (H0 === null) { H0 = H; P0 = Px; }
      dH = Math.max(dH, Math.abs(H - H0));
      pHist.push(Px - P0); dP = Math.max(dP, Math.abs(Px - P0));
      hist.push(H0 !== 0 ? Math.abs(H - H0) / Math.abs(H0) : 0); hR.push(R);
      const rx = cxa - Xc, ry = cya - Yc;
      trail.push([rx, ry]); if (trail.length > 300) trail.shift();
      const dmin = Math.min(Math.hypot(rx - R / 2, ry), Math.hypot(rx + R / 2, ry));
      if (!isFinite(H) || R > 9 || R < 0.3) { collide = true; if (api && api.status) api.status('积分发散（键长跑到边界外）⇒ 停下：把 dt 调小'); return; }
      if (dmin < 0.22) { collide = true; if (api && api.status) api.status('电荷撞上核了：这个模型里没有核–电荷短程排斥 ⇒ 停下（真实程序要么加 soft core，要么加约束/截止）'); return; }
    }
    function curMode() { return mode === 0 ? 'mech' : mode === 1 ? 'frozen' : 'self'; }
    function step() {
      if (mm > 0) { stepMM(); return; }
      let fled = false;
      for (let i = 0; i < 8; i++) {
        const E = bd(R, chs(), curMode());
        if (Eref === null) Eref = E.E;
        const a = force(R);
        V += 0.5 * dt * a / MU; R += dt * V; V += 0.5 * dt * force(R) / MU;
        t += dt;
        if (!isFinite(R) || R < 0.7 || R > 8) { fled = true; break; }     /* 步长太大 ⇒ 键被甩飞：重新装载，别把 Infinity 写进读数 */
        const now = bd(R, chs(), curMode());
        hist.push(Math.abs(now.E - Eref) / Math.max(1e-9, Math.abs(Eref)));
        hR.push(R);
      }
      if (fled) { reset(); if (api && api.status) api.status(bondCut === 1 ? '这一档根本没有键（势面单调）⇒ 轨迹飞到 8 a₀ 外，已重新装载' : '轨迹出界（dt 太大）⇒ 已重新装载'); }
    }
    function eqPts() {
      const key = q + '|' + dd + '|' + ang + '|' + two + '|' + bondCut;
      if (eqCache && eqKey === key) return eqCache;
      const scan = (m, list) => {
        let best = 1e9, bR = 2.4; const h = (3.2 - 0.9) / 240;
        for (let i = 0; i <= 240; i++) { const Rv = 0.9 + i * h, e = m === 'none' ? Q.at(Rv, list, m).E : bd(Rv, list, m).E; if (e < best) { best = e; bR = Rv; } }
        const at = Rv => m === 'none' ? Q.at(Rv, list, m).E : bd(Rv, list, m).E;
        const a = at(bR - h), b = best, c = at(bR + h), d2 = c - 2 * b + a;
        /* 切键档的势面是单调的（只剩 1/R 或 erfc(kR)/R 排斥）⇒ 根本没有极小，别拿抛物线去拟合出一个假 Re */
        if (d2 <= 1e-9 || bR <= 0.9 + h || bR >= 3.2 - 2 * h) return { Re: null, k: null, E: best, noWell: true };
        return { Re: bR - 0.5 * (b - a) / d2 * h, k: d2 / (h * h), E: best, noWell: false };
      };
      eqCache = { none: scan('none', []), mech: scan('mech', chs()), frozen: scan('frozen', chs()), self: scan('self', chs()) }; eqKey = key;
      return eqCache;
    }
    function leak() {                                    /* 渗漏读数：d_min = 区内最近的电子–电荷距离 */
      const c = chs()[0], P = Q.centers(R);
      const dmin = bondCut === 1 ? AM.QMMM.D3(P[0], c.p) : Math.min(AM.QMMM.D3(P[0], c.p), AM.QMMM.D3(P[1], c.p));
      return { dmin, g: Q.g(dmin), naive: 1 / dmin };
    }
    function metrics() {
      const ch = chs(), A = bd(R, ch, curMode()), F0 = bd(R, ch, 'mech'), FZ = bd(R, ch, 'frozen'), SC = bd(R, ch, 'self');
      const eq = eqPts(), L = leak(), pol = Q.polarizability(R);
      /* 电荷受力的径向分量（沿"键中点→电荷"这条线），与同一方向上的数值梯度对表 */
      const th = ang * Math.PI / 180, rh = [Math.cos(th), Math.sin(th)], F = Q.forceOn(R, ch, 0, SC.c);
      const fr = F.vec[0] * rh[0] + F.vec[1] * rh[1], eps = 1e-5;
      const sh = s => [{ q: ch[0].q, p: [ch[0].p[0] + s * rh[0], ch[0].p[1] + s * rh[1], 0] }].concat(ch.slice(1));
      const num = -(bd(R, sh(eps), curMode()).E - bd(R, sh(-eps), curMode()).E) / (2 * eps);
      const mechD = eq.mech.Re === null ? null : eq.mech.Re - eq.none.Re, selfD = eq.self.Re === null ? null : eq.self.Re - eq.none.Re;
      const cutWord = mechD === null || selfD === null ? '力学档无极小 ⇒ 这个 Δ 只能跟孤立比' : Math.abs(mechD) <= 1e-4 ? '与孤立同' : selfD * mechD < 0 ? '力学连符号都错' : Math.abs(selfD) > Math.abs(mechD) ? '力学低估（自洽多走 ' + (100 * (selfD / mechD - 1)).toFixed(0) + ' %）' : '削掉 ' + (100 * (1 - selfD / mechD)).toFixed(0) + ' %';
      /* 边界那一格现在有几档：把三笔对照账当场算出来（完整 vs link vs 双计） */
      const eInt = Q.at(R, ch, curMode()).E, eLink = bd(R, ch, curMode()).E, dbl = Q.bond(R, ch, curMode(), 3);
      const edge = bondCut === 0 ? '边界：键完整（两个核都在 QM 区，基函数也都在）'
        : bondCut === 1 ? '边界：切键 ⇒ 与完整档差 ' + (A.E - eInt).toFixed(5) + ' Ha；把探针电荷归零后这份差就是闭式共振项 ' + (-A.missing).toFixed(5) + ' Ha = ' + (-A.missing * KJ).toFixed(0) + ' kJ/mol（(o−hS)/(1+S)，逐位相符）。1×1 里冻结≡自洽 ⇒ 感应那一份也一起没了'
        : bondCut === 2 ? '边界：link 原子 ⇒ 与完整档差 ' + Math.abs(eLink - eInt).toExponential(1) + '（把键整个接回 QM 区，代价是多一个 QM 中心）'
        : '边界：link 但没删 MM 电荷 ⇒ 总电荷凭空多 +1，边界布居 ' + (dbl.c[1] * dbl.c[1]).toFixed(3) + '（完整档 ' + (Q.at(R, ch, curMode()).c[1] ** 2).toFixed(3) + '），能量低 ' + (eInt - dbl.E).toFixed(5) + ' Ha = ' + ((eInt - dbl.E) * KJ).toFixed(0) + ' kJ/mol ⇒ 电子塌向那个双正中心';
      const m1 = 'E=' + A.E.toFixed(6) + '（电子 ' + A.Eel.toFixed(5) + '｜核–MM ' + A.wN.toFixed(5) + '｜MM–MM ' + A.wM.toFixed(5) + '｜核–核 ' + A.nn.toFixed(5) + '）· 力学=' + F0.E.toFixed(5) + ' → 冻结=' + FZ.E.toFixed(5) + ' → 自洽=' + SC.E.toFixed(5) + '（感应=' + (SC.E - FZ.E).toFixed(6) + '）· ' + edge;
      const m2 = 'α 闭式 ' + pol.alpha.toFixed(5) + ' · ⟨x̂⟩=' + SC.dip.toFixed(6) + '（θ=' + Math.round(ang) + '° ⇒ 宇称' + (Math.abs(Math.sin(th)) > 0.99 ? '禁止极化' : '允许') + '）· 感应/(−½αF²)=' + (ch[0].q === 0 ? '—（没有场）' : (2 * (FZ.E - SC.E) / (pol.alpha * (ch[0].q / (dd * dd)) ** 2)).toFixed(3));
      const m3 = '渗漏：d_min=' + L.dmin.toFixed(3) + ' ⇒ g(d)=' + L.g.toFixed(5) + '（上界 2k/√π=' + (2 * Q.k / Math.sqrt(Math.PI)).toFixed(5) + '）vs 当点电荷 1/d=' + L.naive.toFixed(3) + ' ⇒ 高估 ' + (L.naive / L.g).toFixed(1) + '×；1 % 判据 erf⁻¹(0.99)/k=' + (1.821386 / Q.k).toFixed(3);
      const fmtRe = x => x === null ? '无极小（势面单调，键已不存在）' : x.toFixed(4);
      /* MM 也动那一档：守恒律是主角。力与能量同源 ⇒ 平移不变性给出逐位成立的第三定律；混用则连动量都不守恒 */
      let mmLine = '';
      if (mm > 0) {
        const s = { X: Xc, Y: Yc, R, cxa, cya }, h = 1e-5;
        const d = (a, dv) => { const B = Object.assign({}, s); B[a] += dv; return E5(B); };
        const gX = -(d('X', h) - d('X', -h)) / (2 * h);
        const gA = -(d('cxa', h) - d('cxa', -h)) / (2 * h);
        const gBy = -(d('cya', h) - d('cya', -h)) / (2 * h);
        const ch1 = chs(), A = Q.at(R, ch1, 'self'), Fa = Q.forceOn(R, ch1, 0, A.c);
        const hf = Math.hypot(Fa.vec[0] - gA, Fa.vec[1] - gBy);
        const pair = mm === 2 ? gX + Fa.vec[0] : gX + gA;             /* 混用档要拿"实际加在电荷上的力"来配对 */
        mmLine = '｜MM 动力学（5 个自由度、累计 ' + neval + ' 次能量评估）：第三定律 F_质心+F_电荷=' + pair.toExponential(1)
          + (mm === 2 ? (mode === 0 ? '（混用：电荷拿含电子项的解析力、分子拿力学嵌入的 E ⇒ 这一对不再互为反作用）' : '（混用档再把嵌入切回"力学"才看得见破缺：现在两边同源）') : '（同一个 E 差分出来 ⇒ 平移不变性天然给出成对）')
          + '｜动量漂 ' + dP.toExponential(2) + '、能量漂 ' + dH.toExponential(2) + '（相对 ' + (H0 ? (dH / Math.abs(H0)).toExponential(2) : '—') + '）'
          + '｜含电子项的解析力 vs 能量梯度差 ' + hf.toExponential(1) + (mode === 0 ? '（力学嵌入下这个差就是被漏掉的电子项——它没有反作用对象）' : '（Hellmann–Feynman 对 MM 电荷同样成立）')
          + (collide ? '｜已停下：电荷撞进核的 1/d 奇点里（这个模型没有短程排斥），把 d 拖远就会从新几何重新起飞' : '');
      }
      const forceLine = bondCut === 1 || bondCut === 3
        ? '力审计不覆盖这一档（forceOn 只认静电压在边界上的那两档：切键/双计新增的边界电荷不在它的表里）'
        : '力 径向解析=' + fr.toFixed(6) + ' vs 数值=' + num.toFixed(6) + '（差=' + Math.abs(fr - num).toExponential(1) + '）';
      const m4 = '键长 Re：孤立=' + eq.none.Re.toFixed(4) + ' → 力学=' + fmtRe(eq.mech.Re) + (mechD === null ? '' : '（Δ=' + mechD.toFixed(3) + '）') + ' → 自洽=' + fmtRe(eq.self.Re) + (selfD === null ? '' : '（Δ=' + selfD.toFixed(3) + '，' + cutWord + '）') + '· ' + forceLine + ' · 漂移=' + (hist.data.length ? (hist.data.reduce((a, c) => a + c, 0) / hist.data.length).toExponential(1) : '—') + mmLine;
      return [m1, m2, m3, m4];
    }
    function draw(ctx, W, H) {
      const ch = chs(), SC = bd(R, ch, curMode()), F0 = bd(R, ch, 'mech'), FZ = bd(R, ch, 'frozen');
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      /* --- 密度剖面 --- */
      const px = 8, pw = 300, py = 14, ph = H - 60, x0 = -3.6, x1 = 3.6;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, py, pw, ph);
      const xs = AM.linspace(x0, x1, 170), rho = Q.rhoAxis(R, ch, xs, SC.c), rho0 = Q.rhoAxis(R, [], xs);
      const mx = Math.max.apply(null, rho.concat(rho0));
      const X = x => px + (x - x0) / (x1 - x0) * pw, Y = v => py + ph - 10 - v / mx * (ph - 26);
      const P = Q.centers(R);
      ctx.strokeStyle = 'rgba(158,176,206,.5)'; ctx.setLineDash([3, 3]); ctx.beginPath();
      rho0.forEach((v, i) => i ? ctx.lineTo(X(xs[i]), Y(v)) : ctx.moveTo(X(xs[i]), Y(v))); ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = AM.colors.cyan; ctx.lineWidth = 2; ctx.beginPath();
      rho.forEach((v, i) => i ? ctx.lineTo(X(xs[i]), Y(v)) : ctx.moveTo(X(xs[i]), Y(v))); ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = AM.colors.purple; ctx.beginPath(); ctx.arc(X(0), py + ph - 4, 3, 0, 7); ctx.fill();
      if (mm > 0 && trail.length > 2) {                            /* 飞掠轨迹（分子参考系）：越新越亮 */
        const Y2 = yv => py + 20 + (1 - Math.min(1, Math.abs(yv) / 4)) * (ph - 40);
        ctx.lineWidth = 1.4;
        for (let i = 1; i < trail.length; i++) {
          ctx.strokeStyle = 'rgba(240,143,176,' + (0.08 + 0.7 * i / trail.length).toFixed(3) + ')';
          ctx.beginPath(); ctx.moveTo(X(trail[i - 1][0]), Y2(trail[i - 1][1])); ctx.lineTo(X(trail[i][0]), Y2(trail[i][1])); ctx.stroke();
        }
        ctx.lineWidth = 1;
      }
      for (const c of ch) {
        const cx = Math.max(x0 + .2, Math.min(x1 - .2, c.p[0])), cy = py + 20 + (1 - Math.min(1, Math.abs(c.p[1]) / 4)) * (ph - 40);
        ctx.fillStyle = c.q > 0 ? AM.colors.red : AM.colors.cyan; ctx.beginPath(); ctx.arc(X(cx), cy, 6, 0, 7); ctx.fill();
        ctx.fillStyle = '#050c18'; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
        ctx.fillText(c.q > 0 ? '+' : '−', X(cx), cy + .5);
        const fo = Q.forceOn(R, ch, ch.indexOf(c), SC.c), sc2 = 130;
        const ax = Math.max(-46, Math.min(46, fo.vec[0] * sc2)), ay = Math.max(-46, Math.min(46, -fo.vec[1] * sc2));
        ctx.strokeStyle = AM.colors.amber; ctx.lineWidth = 2; ctx.beginPath();
        ctx.moveTo(X(cx), cy); ctx.lineTo(X(cx) + ax, cy + ay); ctx.stroke();
        ctx.beginPath(); ctx.moveTo(X(cx) + ax, cy + ay); ctx.lineTo(X(cx) + ax - Math.sign(ax) * 5, cy + ay - Math.sign(ay || 1) * 5); ctx.stroke(); ctx.lineWidth = 1;
        ctx.fillStyle = AM.colors.amber; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.font = '10px ui-monospace, Consolas, monospace';
        ctx.fillText('|F|=' + fo.mag.toFixed(3), X(cx) + 8, cy - 5);
      }
      ctx.fillStyle = AM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('ρ(x)：' + mname[mode] + '嵌入（虚线=孤立）', px + 4, py + 3);
      ctx.fillStyle = AM.colors.green; ctx.fillText(bondCut === 1 ? 'QM 核 @ ' + P[0][0].toFixed(2) + '（边界核已交给 MM）· R=' + R.toFixed(4)
        : bondCut === 3 ? 'QM 核 @ ' + P[0][0].toFixed(2) + ' / ' + P[1][0].toFixed(2) + ' · MM 里还留着一份 +1（双计）· R=' + R.toFixed(4)
        : '核 @ ' + P[0][0].toFixed(2) + ' / ' + P[1][0].toFixed(2) + '，R=' + R.toFixed(4), px + 4, py + 16);
      if (bondCut === 1 || bondCut === 3) {                       /* 把边界那一格画出来：红 +1 与它到 QM 核的距离 */
        const bx2 = Math.max(x0 + .2, Math.min(x1 - .2, P[1][0]));
        ctx.fillStyle = AM.colors.red; ctx.beginPath(); ctx.arc(X(bx2), py + 34, 6, 0, 7); ctx.fill();
        ctx.fillStyle = '#050c18'; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
        ctx.fillText('+', X(bx2), py + 34.5);
        ctx.fillStyle = AM.colors.red; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.font = '10px ui-monospace, Consolas, monospace';
        ctx.fillText(bondCut === 1 ? '边界核（MM）：只剩 1/R 与 erfc 排斥' : '多出来的 +1：电子塌向它', X(bx2) + 9, py + 28);
      }
      /* --- 能量分解 --- */
      const bx = 322, bw = 250, bh = 96;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(bx, py, bw, bh + 12);
      ctx.fillStyle = AM.colors.text; ctx.fillText('能量分解（hartree）', bx + 5, py + 4);
      const seg = [['电子项', SC.Eel, AM.colors.cyan], ['核–MM', SC.wN, AM.colors.green], ['MM–MM', SC.wM, AM.colors.purple], ['核–核', SC.nn, AM.colors.amber]];
      let sum = 0, sc = 0.55;
      seg.forEach(([nm, v, col], i) => {
        const wv = Math.min(bw - 12, Math.abs(v) * sc * 40), yy = py + 20 + i * 22;
        ctx.fillStyle = col; ctx.fillRect(bx + 6 + (v < 0 ? 0 : 0), yy, Math.max(1, wv), 12);
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(nm + ' ' + v.toFixed(4), bx + 8 + Math.max(1, wv), yy);
        sum += v;
      });
      ctx.strokeStyle = AM.colors.text; ctx.beginPath(); ctx.moveTo(bx + 6, py + bh + 8); ctx.lineTo(bx + bw - 6, py + bh + 8); ctx.stroke();
      const tiers = [['力学', F0.E], ['冻结', FZ.E], ['自洽', SC.E]], ty = py + bh + 20;
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('三种记账', bx, ty);
      tiers.forEach(([nm, v], i) => {
        const xx = bx + 62 + i * 66;
        ctx.fillStyle = mode === i ? AM.colors.amber : AM.colors.axis; ctx.fillRect(xx, ty - 11, 60, 14);
        ctx.fillStyle = mode === i ? '#050c18' : AM.colors.text; ctx.textAlign = 'center'; ctx.fillText(nm + ' ' + v.toFixed(3), xx + 30, ty - 10);
      });
      /* --- 读数条 --- */
      const eq = eqPts(), L = leak(), pol = Q.polarizability(R);
      const rows = [
        ['总能量 E', Math.min(100, Math.abs(SC.E) * 120), SC.E.toFixed(5), AM.colors.cyan, curMode()],
        ['极化 ⟨x̂⟩', Math.min(100, Math.abs(SC.dip) * 200), SC.dip.toFixed(4), AM.colors.green, 'α=' + pol.alpha.toFixed(2)],
        ['感应能', Math.min(100, Math.abs(FZ.E - SC.E) * 4e4), (FZ.E - SC.E).toFixed(5), AM.colors.purple, '自洽−冻结'],
        ['1/d 高估', Math.min(100, (L.naive / L.g - 1) * 25), (L.naive / L.g).toFixed(1) + '×', AM.colors.red, 'd_min=' + L.dmin.toFixed(2)],
        ['ΔRe(自洽)', eq.self.Re === null ? 0 : Math.min(100, Math.abs(eq.self.Re - eq.none.Re) * 200), eq.self.Re === null ? '键没了' : (eq.self.Re - eq.none.Re).toFixed(3), AM.colors.amber, eq.self.k === null ? '势面单调' : 'Δk/k=' + (100 * (eq.self.k / eq.none.k - 1)).toFixed(0) + '%']
      ];
      const rx = 588, rw = W - 596;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(rx, py, rw, rows.length * 27 + 8);
      rows.forEach((r, i) => {
        const yy = py + 18 + i * 27;
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(r[0], rx + 6, yy);
        ctx.fillStyle = r[3]; ctx.fillRect(rx + 104, yy - 9, Math.max(2, Math.min(rw - 208, r[1] * (rw - 208) / 100)), 12);
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'right'; ctx.fillText(r[2] + ' ' + r[4], rx + rw - 6, yy);
      });
      /* --- 轨迹小图 --- */
      const ty2 = py + 152, th = H - ty2 - 24;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, ty2, 566, th);
      const rr = hR.data, mn = Math.min.apply(null, rr), mx2 = Math.max.apply(null, rr);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('R(t)：' + (mx2 - mn).toFixed(3) + ' a₀ 摆幅 · 电子求解 ' + neval + ' 次 · t=' + t.toFixed(0) + ' a.u.', px + 4, ty2 + 3);
      ctx.strokeStyle = AM.colors.cyan; ctx.beginPath();
      rr.forEach((v, i) => { const xx = px + 4 + i / Math.max(1, rr.length - 1) * 558, yv = ty2 + th - 6 - (v - mn) / Math.max(1e-9, mx2 - mn) * (th - 22); i ? ctx.lineTo(xx, yv) : ctx.moveTo(xx, yv); });
      ctx.stroke();
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
      ctx.fillText('边界只改变"哪一项记在谁头上"：漏一项的差值精确等于那一项本身（10⁻¹³），而极化只有进哈密顿量才拿得到。', 8, H - 6);
    }
    function chart(ctx, W, H) {
      /* 上排左：ΔRe 对 d（力学 vs 自洽）；上排右：g(d) 与 1/d（对数轴）；下横条：四档边界的 E(R) */
      const Ht = H - 122;
      const ckey = q + '|' + ang + '|' + two + '|' + bondCut;
      if (!curveCache || curveCache.key !== ckey) {
        const ds = [], me = [], se = [], h = (3.2 - 0.9) / 120;
        const scanAt = (m, list, hh) => {
          let best = 1e9, bR = 2.4;
          for (let i = 0; i <= 120; i++) { const Rv = 0.9 + i * hh, e = m === 'none' ? Q.at(Rv, list, m).E : Q.bond(Rv, list, m, bondCut).E; if (e < best) { best = e; bR = Rv; } }
          const g2 = Rv => m === 'none' ? Q.at(Rv, list, m).E : Q.bond(Rv, list, m, bondCut).E;
          const a = g2(bR - hh), b = g2(bR), c = g2(bR + hh), d2 = c - 2 * b + a;
          if (d2 <= 1e-9 || bR <= 0.9 + hh || bR >= 3.2 - 2 * hh) return null;   /* 单调势面：没有键长可报 */
          return bR - 0.5 * (b - a) / d2 * hh;
        };
        const th = ang * Math.PI / 180;
        for (let d = 1.6; d <= 6.41; d += 0.4) {
          const list = [{ q, p: [d * Math.cos(th), d * Math.sin(th), 0] }];
          if (two) list.push({ q: -0.15, p: [2.5, 0.1, -0.4] });
          const iso = scanAt('none', [], h), mm = scanAt('mech', list, h), ss = scanAt('self', list, h);
          ds.push(d); me.push(mm === null || iso === null ? null : mm - iso); se.push(ss === null || iso === null ? null : ss - iso);
        }
        curveCache = { key: ckey, ds, me, se };
      }
      const { ds, me, se } = curveCache;
      const eq0 = eqPts();
      const pad = { l: 46, r: 470, t: 10, b: 24 };
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      const S = AM.plot(ctx, W, Ht, pad, [
        { x: ds.filter((d, i) => me[i] !== null), y: me.filter(v => v !== null), color: AM.colors.amber, w: 1.6, label: '力学嵌入' },
        { x: ds.filter((d, i) => se[i] !== null), y: se.filter(v => v !== null), color: AM.colors.cyan, w: 2, label: '自洽嵌入' }
      ], { x0: 1.6, x1: 6.4, y0: Math.min.apply(null, me.filter(v => v !== null).concat([0])) * 1.15, y1: 0.05, xlabel: 'ΔRe vs 电荷距离 d（当前 d=' + dd.toFixed(1) + '）' });
      ctx.strokeStyle = '#ffffff'; ctx.globalAlpha = .45; ctx.beginPath(); ctx.moveTo(S.X(dd), pad.t); ctx.lineTo(S.X(dd), Ht - pad.b); ctx.stroke(); ctx.globalAlpha = 1;
      if (eq0.self.Re !== null) AM.dots(ctx, S.X, S.Y, [[dd, eq0.mech.Re - eq0.none.Re], [dd, eq0.self.Re - eq0.none.Re]], AM.colors.text, 3.4);
      else ctx.fillText('切键档：势面单调 ⇒ 这张图没有点可画', pad.l + 6, pad.t + 40);
      const p2 = { l: W - 424, r: 14, t: 10, b: 24, keep: true }, xs = [], gs = [], ns = [];
      for (let d = 0.05; d <= 8; d *= 1.06) { xs.push(Math.log(d)); gs.push(Math.log(Q.g(d))); ns.push(Math.log(1 / d)); }
      const S2 = AM.plot(ctx, W, Ht, p2, [
        { x: xs, y: ns, color: AM.colors.red, w: 1.6, dash: [4, 3], label: '当点电荷 1/d' },
        { x: xs, y: gs, color: AM.colors.cyan, w: 2, label: '真值 g(d)=erf(kd)/d' }
      ], { x0: Math.log(0.05), x1: Math.log(8), xlabel: 'ln d ⇒ 天花板 2k/√π=' + (2 * Q.k / Math.sqrt(Math.PI)).toFixed(3) + '、1 % 判据 d=' + (1.821386 / Q.k).toFixed(2) });
      const cap = Math.log(2 * Q.k / Math.sqrt(Math.PI));
      ctx.strokeStyle = AM.colors.purple; ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(p2.l, S2.Y(cap)); ctx.lineTo(W - p2.r, S2.Y(cap)); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = AM.colors.purple; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
      ctx.fillText('饱和值 ln(2k/√π)', p2.l + 4, S2.Y(cap) - 1);
      ctx.strokeStyle = AM.colors.amber; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(S2.X(Math.log(1.821386 / Q.k)), p2.t); ctx.lineTo(S2.X(Math.log(1.821386 / Q.k)), Ht - p2.b); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = AM.colors.amber; ctx.fillText('点电荷近似到这里才够准（erf⁻¹(0.99)/k）', p2.l + 4, p2.t + 12);
      /* ---- 下横条：MM 固定时画四档边界的 E(R)；MM 也动时换成两张守恒图 ---- */
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(40, Ht + 6, W - 50, H - Ht - 6);
      if (mm > 0) {
        const p3 = { l: 46, r: W / 2 + 4, t: Ht + 10, b: 22, keep: true }, p4 = { l: W / 2 + 8, r: 14, t: Ht + 10, b: 22, keep: true };
        const hs = hist.data, ps = pHist.data;
        AM.plot(ctx, W, H, p3, [{ x: hs.map((v, i) => i * dt), y: hs, color: AM.colors.cyan, w: 1.6, label: 'ΔH/|H₀|（NVE）' }],
          { xlabel: 't (a.u.)：能量漂移——Verlet 只给它二阶的账' });
        AM.plot(ctx, W, H, p4, [{ x: ps.map((v, i) => i * dt), y: ps, color: mm === 2 ? AM.colors.red : AM.colors.green, w: 1.8, label: 'ΔP_x = P_x(t)−P_x(0)' }],
          { xlabel: mm === 2 ? '混用之力 ⇒ 总动量线性漂走（这才是守恒灾难）' : '同源之力 ⇒ 漂移只剩差分噪声（∝10⁻⁹）' });
        return;
      }
      const sB = { l: 46, r: 14, t: Ht + 10, b: 22, keep: true }, Rs = [], c0 = [], c1 = [], c2 = [], c3 = [];
      for (let Rv = 1.4; Rv <= 3.401; Rv += 0.04) {
        Rs.push(Rv); c0.push(Q.bond(Rv, chs(), curMode(), 0).E); c1.push(Q.bond(Rv, chs(), curMode(), 1).E);
        c2.push(Q.bond(Rv, chs(), curMode(), 2).E); c3.push(Q.bond(Rv, chs(), curMode(), 3).E);
      }
      const lo = Math.min(Q.K1(), Math.min.apply(null, c0), Math.min.apply(null, c1), Math.min.apply(null, c2)) - 0.04;
      const hi = Math.max.apply(null, c0.concat(c1)) + 0.04, cl = v => Math.max(lo + 1e-9, Math.min(hi - 1e-9, v));
      const S3 = AM.plot(ctx, W, H, sB, [
        { x: Rs, y: c0.map(cl), color: AM.colors.cyan, w: 2, label: 'cut0 键完整' },
        { x: Rs, y: c2.map(cl), color: AM.colors.green, w: 1.5, dash: [2, 3], label: 'cut2 link 原子（与青线逐位重合 ⇒ 差 ' + Math.abs(c0[0] - c2[0]).toExponential(1) + '）', row: 1 },
        { x: Rs, y: c1.map(cl), color: AM.colors.amber, w: 1.8, dash: [5, 3], label: 'cut1 切键·' + (curMode() === 'mech' ? '力学（只剩 1/R：单调）' : '静电（只剩 erfc(kR)/R：单调）'), row: 2 },
        { x: Rs, y: c3.map(cl), color: AM.colors.red, w: 1.8, label: 'cut3 link 不删电荷（出框：一路下探）', row: 3 }
      ], { x0: 1.4, x1: 3.4, y0: lo, y1: hi, xlabel: 'E(R)：四档边界（当前嵌入=' + mname[mode] + '）· 灰线=孤立原子极限 K=' + Q.K1().toFixed(4) });
      ctx.strokeStyle = AM.colors.text; ctx.globalAlpha = .55; ctx.setLineDash([3, 3]); ctx.beginPath();
      ctx.moveTo(sB.l, S3.Y(Q.K1())); ctx.lineTo(W - sB.r, S3.Y(Q.K1())); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
      const gv = Math.abs(Q.bond(R, chs(), curMode(), 1).E - Q.bond(R, chs(), curMode(), 0).E);
      ctx.strokeStyle = AM.colors.red; ctx.lineWidth = 1.4; ctx.beginPath();
      ctx.moveTo(S3.X(R), S3.Y(cl(Q.bond(R, chs(), curMode(), 0).E))); ctx.lineTo(S3.X(R), S3.Y(cl(Q.bond(R, chs(), curMode(), 1).E))); ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = AM.colors.red; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
      ctx.fillText('切键差 ' + gv.toFixed(5) + ' Ha = ' + (gv * KJ).toFixed(0) + ' kJ/mol（闭式 (o−hS)/(1+S)=' + Math.abs(Q.resonance(R)).toFixed(5) + '）', S3.X(R) + 6, 0.5 * (S3.Y(cl(Q.bond(R, chs(), curMode(), 0).E)) + S3.Y(cl(Q.bond(R, chs(), curMode(), 1).E))));
      ctx.fillStyle = '#fff'; ctx.beginPath(); ctx.arc(S3.X(R), S3.Y(cl([c0, c1, c2, c3][bondCut][Math.round((R - 1.4) / 0.04)])), 3.4, 0, 7); ctx.fill();
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});
