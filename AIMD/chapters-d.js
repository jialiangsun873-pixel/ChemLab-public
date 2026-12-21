/* 第 10 章 · 量子核（ring polymer / 经典同构）。
   共享命名规避：chapters-a/b/c 已占用 MU_H / PAD / C / DM7 / AL 等，这里一律带 10 后缀。 */

const KB_PER_K10 = 3.16681e-6;

AM.register(10, {
  eyebrow: '第 10 章 · 量子核',
  title: '把粒子换成 P 颗珠子：宽度是 1/P² 的账，速率平台是一道温度墙',
  intro: '第 8 章把核当经典粒子数逃逸，所以只有垒顶以上才有速率。真实质子的德布罗意宽度与键长同量级，低温下它不是"翻过"垒而是"穿过"垒。本章把同一个双阱 V=h(x²−1)² 换成 P 颗珠子组成的环：量子统计等于这个环在 e^{−W} 上的经典积分，于是"量子化"变成一个能数收敛阶的数值问题——宽度按 1/P² 收敛到量子值，而速率在 T_c=ω‡/2π 撞墙；墙的位置由三条毫不相干的通路同时指出：热积分的收敛半径、垒顶珠环的线性稳定性、以及质心平均力垒开始下沉的地方。',
  demo: '珠环涨落、垒顶稳定性、隧穿劈裂，与把质心钉住求出的速率平台和平均力垒',
  caption: '上左：V(x) 与 P 颗珠子的瞬时位置（青点=珠子、白竖线=平均质心、橙虚线=单阱零点宽度 ±√(1/2μω)）。上中：x_j 沿虚时指标 j 的展开——切到"找鞍点"模式后，这里画的就是 pinched instanton（隧穿路径本身）。上右：五条读数条。下图左：ln|⟨x²⟩ 相对量子极限的误差| 对 ln P（灰虚线斜率 −2，白点=当前 P）。下图右：速率增强的两笔账——实心=c^{βh−s_inst}（鞍点指数），虚线=半经典 q(T)（前置因子，只在 T&gt;T_c 有定义），红竖线是那道墙。下横条：第三条路——把质心钉住算出的平均力垒 ΔF‡(β) 与它的表观激活能 E_a(β)，和半经典那条路的 E_a 画在同一把尺上。',
  steps: 3,
  formats: {
    temp: v => 'T = ' + (v * 1000).toFixed(2) + ' mHa = ' + (v / KB_PER_K10).toFixed(0) + ' K（β = ' + (1 / v).toFixed(0) + '）',
    h: v => '势垒 h = ' + v.toFixed(3) + ' Ha = ' + (v * 27.2114).toFixed(2) + ' eV ⇒ ω‡ = √(4h/μ)',
    mu: v => '核质量 μ = 10^' + v.toFixed(2) + ' = ' + Math.round(Math.pow(10, v)) + ' mₑ（0=电子质量级、2.963=质子 918）',
    P: v => 'P = ' + v.toFixed(0) + ' 颗珠子：虚时 β 切成 ' + v.toFixed(0) + ' 段（P=1 就是经典粒子）',
    pot: v => Math.round(v) === 1 ? '谐振子自检 V=½μω²x²（ω 取阱频 √(8h/μ)）——闭式全知道，专门用来查采样器' : '双阱 V=h(x²−1)²：与第 8 章速率理论同一个势',
    saddle: v => Math.round(v) === 1 ? '鞍点搜索：把质心钉在垒顶，珠子弛豫到 pinched instanton（画布中panel 就是隧穿路径本身）' : '动力学：珠环按 Langevin 采样，画的是瞬时组态',
    dt: v => 'dt = ' + v.toFixed(1) + ' a.u.（会被截进弹簧与物理振动双重稳定域）'
  },
  lesson: `
<h2>量子化在这里是一个收敛阶问题</h2>
<p>把虚时 β 切成 P 段，配分函数变成 P 个坐标的高维积分，权重 <code>W = Σ[a(x_i−x_{i+1})² + (β/P)V(x_i)]，a = μP/2β</code>。这就是经典同构：<b>量子统计 = 一个经典环状聚合物的统计</b>。谐振子那一侧它是纯线性代数，所以本章每条都撞得动闭式：P=1 逐位退回经典（⟨x²⟩=1/(βμω²)，实测差 &lt;10⁻¹³），P→∞ 退回量子，中间按 <b>1/P²</b> 收敛——相邻 P 翻倍的误差比实测 3.797 / 3.946 / 3.986 → 4 ✓。比单个数字更有用的是<b>标度坍缩</b>：误差只依赖 βω/P 这一个组合，βω/P=0.3 时无论 (β,ω,P) 怎么配，相对误差都是同一个 −1.0956×10⁻²（三组极差 0.00 %）。它直接给出 P 的取法：<b>把虚时步长 β/P 压到 1/ω 以下就行，与温度多低无关。</b></p>
<p>有限 P 的谐振子配分函数不是"截到某阶的近似"，而是<b>同一个闭式换个频率</b>：ln Z_P = −ln[2sinh(βω̃_P/2)]，ω̃_P = (2P/β)arcsinh(βω/2P)。本站用两条独立通路对表——P×P 矩阵的对数行列式 vs 这个 ω̃ 闭式——<b>最大差 7×10⁻¹⁵</b>。于是"珠子不够"的代价被量化成频率被压低 (βω)²/24P²。</p>
<h2>采样器先过两条恒等式，再谈物理</h2>
<p>跑 Langevin 之前先测两条：<b>⟨K⟩/珠子 = 1/(2β)</b>（实测差 0.2 %；只有这一条与势无关）、<b>谐振子里的弹簧能 = (a/β)Σ_{j≥1}lap_j/λ_j</b>（闭式；实测差 5 %）。这一章踩过两个坑：① 力取自 W 就必须配"零温标"噪声，力取自 Φ=W/β 才有 ⟨½μv²⟩=1/(2β)；混用的症状是<b>动能完全正确、位置期望却按 β 冷掉</b>（本站曾经小 800 倍）。② 我一度以为弹簧能也服从"每个内禀模 1/2β"的记账——<b>错了</b>：onsite 势能项同样参与均分，naive 的 (P−1)/(2βP) 在 β=800 时偏高 6 %、在页面默认的 β=1250 时偏高 13 %。至于双阱，长链对表（4×10⁵ 步）量到的弹簧能比同一个谐振子闭式<b>高 3 %（253 K）～8 %（125 K）</b>，环的内禀涨落反而<b>紧 20 %～37 %</b>：环的形状记着势的形状，它已经不是一个高斯线团。还有一条不在锚点里但必须说：<b>页面上几百帧的时间平均能偏到 ±40 %</b>——最慢的自由度是质心模（λ_0 最小、弛豫最长），这就是第 0 章那句"自相关决定误差棒"的现场版。所以采样那一格是<b>目视对账</b>，闭式那一格才是答案。</p>
<h2>核有多宽，以及换阱有多稀有</h2>
<p>默认参数（μ=918 的质子、h=0.004 Ha、T=253 K）下量子宽度 ⟨x²⟩=9.13×10⁻²，即 x_rms≈0.30 a₀，是经典值 2.50×10⁻² 的 3.7 倍——"核几乎不动"的经典图像在键长尺度上直接不成立。把温度拖到 125 K 再做同一套测量：环的<b>内禀</b>涨落比按阱频外推的谐振子值<b>紧 37 %</b>（垒壁的 x⁴ 项变硬，把核压回去），而质心换阱从"每跑几轮跳一次"掉到几乎为零——按 (ω/2π)e^{−h/T} 估算，253 K 下一整轮采样也就几跳。<b>宽度变大与换阱变稀有同时发生</b>，这就是"低温只剩隧穿"的画面。读数条倒数第二格与 m1 里的"质心跨阱次数"就是这两件事的计数器。</p>
<h2>速率平台：一道墙，前两条通路</h2>
<p>把垒顶近似成倒抛物势（|ω‡|=√(4h/μ)），量子透射有闭式 κ(E)=1/(1+e^{−2πE/ω‡})，热平均就积得动：<b>∫e^{−βE}κ(E)dE = (ω‡/2)/sin(βω‡/2)</b>。数值求积与它在 β ≤ 0.7β_c 上逐位相同（8 位有效数字）。相对经典的修正因子 q(β)=(βω‡/2)/sin(βω‡/2)：高温回到 1（展开式 1+(βω‡)²/24，实测相对差 1.2×10⁻⁶），T=4T_c 给 1.11，<b>T=2T_c 已经是 π/2=1.571（57 % 的账）</b>。然后 sin 在 βω‡/2=π 处归零：<b>T_c = ω‡/(2π)</b>，半经典修正发散——这就是速率变平台的地方。默认参数 T_c = 6.644×10⁻⁴ Ha = <b>209.8 K</b>，所以室温下的质子转移必须算隧穿。</p>
<p>墙的第二条通路来自珠子本身：把环放在垒顶，Hessian 本征值是 λ_j = (μP/β)·4sin²(πj/P) − 4βh/P，λ_1 变号的位置解析可解：β* = 2P·sin(π/P)/ω‡，P→∞ 时正是 <b>β_c = 2π/ω‡</b>；有限 P 的相对误差就是 (π/P)²/6（P=64：4.017×10⁻⁴ 对 4.016×10⁻⁴）。<b>一条是热积分的收敛半径，一条是聚合物在垒顶的稳定性，两个毫无关系的量指出同一个温度</b>——这才敢说 T_c 是物理而不是拟合。不稳模的个数也落在同一个数上，而且有限 P 上是精确的：不稳 ⇔ (2P/β)sin(πj/P)&lt;ω‡ ⇔ j &lt; (P/π)arcsin(βω‡/2P)（cos/sin 成对）。<b>逐档数出来与这条闭式在 168 组 (μ,P,T) 上全部逐位相同</b>（含 P=2、T=T_c 这些边界）。它的实用含义就是<b>临界珠子数 P_c = βω‡/2π = ω‡/(2πT)</b>：P 低于 P_c，环根本没有那么多内禀模，档数被 P−1 截断——<b>珠子不够时反弹子装不下，隧穿被系统性地低估</b>。μ=1、253 K 那组要 50 档，P=24 只数到 23（页面 m3 会把这条截断讲出来），P=96 数到 58 又比连续极限的 50 多，因为有限 P 把内禀模频率压低了（sin 比自变量小）。</p>
<h2>劈裂：指数对，前因子决定生死——"对表"还得说清对的是哪条公式</h2>
<p>双阱基态劈裂用一条与珠子完全无关的通路当裁判：Numerov 打靶 + 节点计数解一维定态方程（先自检，谐振子前 4 个能级对 ω(n+½) 到 7.7×10⁻⁹～6.9×10⁻⁸）。半经典一侧，E=0 的作用量在这个势上有闭式 <b>S₀=(4/3)√(2μh)</b>（与 2000 点中点求积差 3×10⁻⁸）。把 Δ=(ω/π)√(S/2π)·e^{−S} 拿去对表，结论分两层。<b>指数层没问题</b>：ln Δ 对 √μ 的斜率，μ=341→2743 这段量到 −0.12070 对理论 −0.11926（差 <b>1.21 %</b>），拉通 μ=100→8000 是 −0.12489（差 4.72 %）。<b>前因子层是灾难</b>：作用量取 E=0 时比值随垒深单调上升并饱和——S₀=1.19/2.20/3.61/6.25/10.67 给 <b>10.25、11.08、14.07、17.77、19.61</b> 倍（页面默认的 μ=918 就是那个 14.07）。原因不神秘：默认参数下 <b>E₀/h=0.587</b>，基态已经坐在垒高的一半以上，"E=0 的领头阶"根本不是它该用的作用量。把作用量改算在真正的能级上（S(E₀)，同一套 2000 点求积）比值立刻掉头回到 <b>4.29 / 2.32 / 1.38 / 0.95</b>（μ=341/918/2743/8000）——<b>垒越深越接近 1，这才是领头阶该有的样子</b>；而 μ=100 那组 E₀&gt;h 使 S(E₀)=0，公式连意义都没有（页面 m4 把两个比值和 E₀/h 都打出来，就是为了让你看得见这件事）。这一段是本站自己咬到自己的一处：课文原先写的"低估 1.38／4.25 倍"是<b>能级作用量</b>版本的数，后来把机器换成闭式 S₀ 时课文没跟着换，于是页面与文字各说各话——<b>"对表"必须写明对的是哪一条公式，否则重构会悄悄把被测量的定义换掉</b>。</p>
<h2>平台从哪来：把质心钉在垒顶求驻点</h2>
<p>半经典修正在 T_c 处发散，但它只到"前置因子"这一层；<b>指数</b>那一层要另找。做法是把质心钉在垒顶 c=0、在约束子空间里对 W 做最小化：得到的驻点就是虚时里的隧穿路径（kink–antikink 一对），画布切到"找鞍点"模式，中面板画的就是它。三件事立刻对上：① <b>T&gt;T_c 时鞍点就是坍缩的环</b>——均匀组态对这个约束问题本来就是驻点（弹簧项恒为零），所以 s_inst 与 βh 差 &lt;10⁻¹²，Arrhenius 逐位回来；② <b>T→0 时 s_inst → 2S₀</b>：P=20…320 给 0.98163、0.99537、0.99886、0.99971、0.99992（相邻误差比 3.97/4.04/3.97/3.82 ⇒ 又是 1/P²），按 1/P² 外推后四组核质量给 1.00055/1.00095/<b>1.00007/1.00001</b>——<b>平台的高度就是本章静态那一半算出的劈裂作用量</b>（一对 kink ⇒ 2 倍）；③ 分叉点还是同一个 β_c=2P sin(π/P)/ω‡，而且振幅律能解析推出来：把 V 在垒顶展开成 h−2hx²+hx⁴，Landau 自由能给 <b>amp²=(4/3)(β−β_c)/β</b>，实测最大偏离 0.99 %、log-log 斜率 <b>0.4925</b>（平均场指数 ½，与蒙特卡洛站第 3 章那个 Ising 平均场同一个数）。</p>
<p>两条实现还互洽：质心平均力在 c=0 的全局极小 = 7.20380818，instanton 搜索给 7.20380818（差 3.4×10⁻⁹）。而平均力的"脱钉"有两条界：失稳界命中闭式 c*²=[1−(μ/4h)(2P sin(π/P)/β)²]/3（189 K 差 1.9 %、63 K 差 0.04 %），等权界在 189 K 与它重合（窗宽 0.004 ⇒ 连续脱钉），到 63 K 拉开到 <b>0.074</b> ⇒ 深隧穿时脱钉是<b>一级化的一跳</b>：展开支在失稳点之外仍是局部极小，"从哪条支开始搜"会改变答案。最后是量级：k_RPMD/k_cl = e^{βh−s} 在 189 K 只有 1.17 倍，63 K 是 <b>3.6×10⁵</b>，16 K 是 4.2×10³¹；而 μ=1 的轻核 E₀=9.5×10⁻² ≫ h，阱里根本没有束缚态可谈平台——<b>平台的判据是 S₀≳1，不是"温度低就行"</b>。副画布右边那条实心曲线是这个指数，虚线是墙以上的半经典前置因子：两笔账分开画，才知道谁在什么时候说话。</p>
<h2>第三条路：把质心钉住算平均力，然后把它的指数微分一遍</h2>
<p>上一节从"鞍点作用量"拿到了平台，但那是<b>指数</b>；要判断"实验上会不会看见平台"，需要的是<b>表观激活能 E_a=−∂ln k/∂β</b>。这条路叫量子过渡态理论：把环的质心钉在 c 上、对 W 求条件极小，得到平均力 F(c)，于是 k_QTST=(1/2π√(βμ))·e^{−[F(0)−F(±1)]}，垒高换成了 <b>ΔF‡(β)=F(0)−F(±1)</b>。先要说清楚这条曲线凭什么可信：<b>蓝月亮恒等式</b> dF/dc = Σ_i ∂W/∂x_i（约束力的总和就是平均力的斜率）。拿中心差分去对，八个点上坍缩支最差相对差 <b>2.1×10⁻¹⁰</b>、展开支 <b>6.4×10⁻⁸</b>（差在下降法的收敛，不在恒等式）。第二、第三笔是白拿的精确：阱端 <b>F(±1)=0 逐位为 0</b>（V≥0 且弹簧项≥0，等号在 x=±1 取到），所以 ΔF‡ 就是 F(0) 本身，没有第二个数值要凑；而垒壁是抛物线时量子<b>完全不改</b>平均力——自检模式里 F(c)/β 对 ½μω²c² 的相对差 <b>6.7×10⁻¹⁶</b>，两个温度、两个 c 全同。<b>所以"垒降"不是量子带来的，是非谐（垒顶是极大点）带来的</b>，这条自检同时钉住了两件事：采样器没病，以及结论的来源。</p>
<p>剩下的就是数墙。① <b>β&lt;β* 时 ΔF‡ 与 h 差 ≤3.6×10⁻¹⁵</b>（β/β*=0.5…0.995 五个点）：均匀组态本来就是约束驻点，所以这是恒等而不是收敛得好。② <b>跌破 h 的位置</b>：二分找 ΔF‡ 首次小于 h 的 β 给 1502.685，而 λ_1 变号的闭式 β*=2P sin(π/P)/ω‡ 给 1502.662 ⇒ 相对差 <b>1.5×10⁻⁵</b>（210.141 K 对 210.144 K）。这是<b>第二</b>次有毫不相干的量落在同一个温度上：上次是热积分的收敛半径，这次是平均力垒开始下沉。③ 下沉的<b>形状</b>是平均场的：Δβ 取 4 倍，降量从 3.968×10⁻⁴ 涨到 6.170×10⁻³ ⇒ 指数 <b>1.979</b>，而同一组的振幅指数是 <b>0.492</b>——两句话是同一件事，因为 Δs ∝ amp⁴（Landau 展开的四次项）。④ 微分一遍就拿到 E_a：墙以上 18 个格点的差分与闭式 <b>h+T/2</b> 的相对差 <b>4.4×10⁻¹⁵</b>（那个 +T/2 是前因子 1/√β 的贡献，不是噪声）；墙以下 E_a 塌到 <b>0.0265h</b>（T=0.35T_c），也就是平台。同一处，半经典那条路的 E_a 在墙的两侧奔向 ±∞。<b>一个说"激活能归零"，一个说"激活能发散"</b>——差别就是前置因子修正与指数本身谁能说话。</p>
<p>两条路在数值上也合成了一条：63 K 处平均力给 s=7.173782862、鞍点搜索给 7.173821916，相对差 <b>5.4×10⁻⁶</b>（两边残余梯度 3×10⁻⁷ 与 1.2×10⁻⁸ ⇒ 差在下降截断，不在物理）。诚实的三条注脚：包络是 min(βh, s_inst)，代码里显式取了这个 min，否则高温端会看到 −10⁻¹⁵ 的假垒降；固定 P 时平台会<b>往下沉</b>（31.5 K、P=32 已经把 E_a 压成负的一点点），因为离散误差按 (βω/P)² 长，报平台高度必须先按 1/P² 外推；最后，蓝月亮在这里只是<b>一致性检查</b>——本站用极小值直接取 F，不做力积分，所以"积分常数"这个问题根本没出现，但它一旦出现（真实体系里只能用约束分子动力学测平均力）就是全部难度所在。</p>
<h2>本章的九本账</h2>
<ul>
<li>端点：P=1 逐位经典、P→∞ 逐位量子；中间 1/P²（比值 3.797→3.986）。</li>
<li>标度坍缩：误差只依赖 βω/P（=0.3 时三组配点极差 0.00 %）。</li>
<li>ln Z_P：对数行列式 vs ω̃_P 闭式，最大差 7×10⁻¹⁵。</li>
<li>采样器：动能恒等式 1/(2β)（差 0.2 %，与势无关）+ 谐振子弹簧能闭式（差 5 %；naive 的 (P−1)/2βP 偏高 6～13 %）。</li>
<li>垒顶：λ_1 变号于 β*=2P sin(π/P)/ω‡ ⇒ T_c(P) 的误差就是 (π/P)²/6；不稳模数 = 2⌊T_c/T⌋ 且与 P 无关。</li>
<li>速率：热积分 = (ω‡/2)/sin(βω‡/2)（8 位）；β&gt;β_c 时尾巴发散指数的拟合值 225.762 对理论 225.762。</li>
<li>鞍点作用量两端：T&gt;T_c 逐位 = βh（差 &lt;10⁻¹²）、T→0 收到 2S₀（外推后 1.00007），且 pmfC(0) = instanton 到 3.4×10⁻⁹。</li>
<li>脱钉的两条界：失稳界命中 c* 闭式（0.04 %～1.9 %），等权界近 T_c 与它重合、深隧穿拉开到 0.074 ⇒ 一级化。</li>
<li>平均力路（量子 TST）：蓝月亮恒等式到 2×10⁻¹⁰（坍缩支）／6×10⁻⁸（展开支）、ΔF‡=h 到 10⁻¹⁵、分叉命中 β*(P) 到 1.5×10⁻⁵、垒降指数 1.979 与振幅指数 0.492（同一件事）、墙以上 E_a=h+T/2 到 4×10⁻¹⁵。</li>
</ul>
<p>与前面几章的接缝：ω、ω‡ 与第 8 章 Kramers 用的是同一个势，所以"摩擦让速率按 1/γ 掉下来"与"温度让速率撞平台"是同一张图上的两件事；第 5 章的恒温器纪律在这里变成两条均分恒等式；第 9 章的 QM 区里核还是经典的——把它换成珠子就是本章。<b>本章没做的一件事</b>：平台是给<b>鞍点作用量</b>与<b>平均力垒</b>算出来的（静态一侧的三条路：半经典前置因子、鞍点指数、钉质心的 ΔF‡，它们互相印证，但印证的都只是<b>指数</b>），不是从实时间 RPMD 的流–流关联函数跑出来的：后者才给真实的时间尺度与摩擦，那时"珠子质量"不再是采样技巧而是物理本身。而且 e^{−s} 前面的<b>行列式因子</b>（√n_neg/β 与零模体积）这里没算——所以页面报"比经典快多少倍"，不报"多少 s⁻¹"。</p>`,
  sim(cfg, api) {
    let temp = cfg.temp || 0.0008, h = cfg.h || 0.004, muE = cfg.mu === undefined ? 2.963 : cfg.mu;
    let P = Math.round(cfg.P === undefined ? 24 : cfg.P), pot = cfg.pot === undefined ? 0 : Math.round(cfg.pot), dtS = cfg.dt || 10;
    let mu = Math.pow(10, muE);
    let sys = null, t = 0, nSamp = 0, warm = 0, sumX = 0, sumIn = 0, sumKe = 0, sumSp = 0, sumC = 0, hops = 0, lastSign = 0;
    let saddle = cfg.saddle === undefined ? 0 : Math.round(cfg.saddle), plat = null, platN = 0, platT0 = 0, inst = null, instKey = '', instT0 = 0;
    const BURN = 20, PLAT_N = 26;
    let hist = new AM.History(300), cache = null, ckey = '';
    const rng = AM.rng(20260924);
    function beta() { return 1 / temp; }
    function dtUse() { return Math.min(dtS, 0.3 * beta() / Math.sqrt(P), 0.05 * 2 * Math.PI / sys.wHO); }
    function rebuild() {
      P = Math.max(1, Math.min(96, P));                       /* P=1 是合法档位（经典粒子），别用 || 或 max(2,…) 吃掉 */
      sys = new AM.RP(h, mu, pot === 1 ? 'ho' : 'double');
      sys.initGaussian(P, beta(), mu, sys.wHO, pot === 1 ? 0 : 1, rng);   /* 精确抽样初值：冷启动会让质心模偏低几毫秒时 */
      t = 0; nSamp = 0; warm = 0; sumX = 0; sumIn = 0; sumKe = 0; sumSp = 0; sumC = 0; hops = 0; lastSign = 0; hist = new AM.History(300);
    }
    rebuild();
    function book() {
      const key = h + '|' + mu + '|' + temp + '|' + P + '|' + pot;
      if (cache && ckey === key) return cache;
      const b = beta(), w = sys.wHO, wB = sys.wB, bc = 2 * Math.PI / wB, Tc = wB / (2 * Math.PI);
      const qx = AM.RP.varXHO(P, b, mu, w), q2x = AM.RP.varXHO(2 * P, b, mu, w);
      const qe = AM.RP.varXQuantum(b, mu, w), cl = AM.RP.varXClassical(b, mu, w), spHO = AM.RP.springHO(P, b, mu, w);
      const uns = sys.topUnstable(P, b), TcP = sys.TcFiniteP(P), l1 = sys.topLambda(P, b, 1), pred = AM.RP.unstableCount(P, b, wB);
      const S0 = AM.RP.wkbS0(h, mu);
      let lv = null, dwkb = 0, dwkE = 0, e0h = 0, SE = 0;
      if (pot === 0) {
        try { lv = sys.levels(1, { X: 4.6, N: 1200 }); } catch (e) { lv = null; }
        if (lv) {
          const pf = s => Math.sqrt(8 * h / mu) / Math.PI * Math.sqrt(s / (2 * Math.PI));
          dwkb = pf(S0) * Math.exp(-S0);                                    /* 教科书领头阶：作用量取 E=0 的闭式 */
          SE = sys.wkbAction(lv[0]);                                       /* 把作用量改算在真正的能级上 */
          dwkE = SE > 0 ? pf(SE) * Math.exp(-SE) : 0; e0h = lv[0] / h;
        }
      }
      cache = { b, w, wB, bc, Tc, TcP, qx, q2x, qe, cl, spHO, uns, pred, l1, S0, SE, lv, dwkb, dwkE, e0h,
        dlt: lv && lv[1] > lv[0] ? lv[1] - lv[0] : 0,
        cStar: sys.cStar(P, b),
        q: b * AM.RP.parRate(b, wB), Ea: AM.RP.apparentEa(b, wB), wt: AM.RP.omegaP(P, b, w) };
      plat = null; platN = 0; platT0 = Date.now();                                  /* 平台曲线随参数重算（渐进填充，见 chart） */
      ckey = key; return cache;
    }
    function maybeInst(bk) {
      const key = h + '|' + mu + '|' + temp + '|' + P;
      if (inst && instKey === key) return inst;
      if (Date.now() - instT0 < 200 || pot === 1) return null;
      instT0 = Date.now();
      const PP = Math.min(P, 48), r = sys.instanton(PP, bk.b, 0.35, { iters: 6000, tol: 1e-8 });
      const bcf = 2 * PP * Math.sin(Math.PI / PP) / sys.wB, land = bk.b > bcf ? Math.sqrt((4 / 3) * (bk.b - bcf) / bk.b) : 0;
      inst = { s: r.s, amp: r.amp, x: r.x, lo: Math.min.apply(null, Array.from(r.x)), hi: Math.max.apply(null, Array.from(r.x)), landau: land, modes: sys.instGrowth(PP, bk.b, r.x), PP, unfurled: r.unfurled };
      instKey = key; return inst;
    }
    function step() {
      if (saddle === 1 && pot === 0) { const r = maybeInst(book()); if (r) { sys.x.set(r.x); sys.v.fill(0); } else { const b = beta(), d = dtUse(); for (let k = 0; k < 40; k++) sys.stepOnce(b, d, 0.5, rng); } return; }
      const b = beta(), d = dtUse();
      for (let k = 0; k < 40; k++) { sys.stepOnce(b, d, 0.5, rng); t += d; }   /* γ 只影响混合快慢，不影响期望 */
      const s = sys.stats(b);
      if (!isFinite(s.varX) || Math.abs(s.centroid) > 5) { rebuild(); if (api && api.status) api.status('环跑飞了（dt 太大 / 温度太低）⇒ 已重新装载'); return; }
      warm++;
      if (warm <= BURN) return;                                /* 预热：质心从初始阱底走到平衡要几毫秒时 */
      nSamp++; sumX += s.varX; sumIn += s.varX - s.centroid * s.centroid; sumKe += s.ke; sumSp += s.spring; sumC += s.centroid;
      const sg = s.centroid > 0 ? 1 : -1; if (lastSign && sg !== lastSign) hops++; lastSign = sg;
      if (nSamp % 4 === 0) { const bk = book(); hist.push(bk.qx > 0 ? (sumX / nSamp) / bk.qx - 1 : 0); }
    }
    function draw(ctx, W, H) {
      const bk = book(), pad = { l: 46, r: 12, t: 14, b: 24 };
      AM.frame(ctx, W, H, pad);
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textBaseline = 'middle';
      /* ---- 左：势 + 珠子 ---- */
      const A0 = pad.l, A1 = Math.round(W * 0.31), xlo = -2.6, xhi = 2.6, yb = H - 34;
      const px = xv => A0 + (xv - xlo) / (xhi - xlo) * (A1 - A0);
      const vmax = pot === 1 ? sys.V(2.5) : h * 1.3;
      const py = vv => yb - Math.min(1, vv / vmax) * (yb - pad.t - 8);
      ctx.strokeStyle = AM.colors.axis; ctx.beginPath();
      for (let i = 0; i <= 140; i++) { const xv = xlo + i * (xhi - xlo) / 140, yv = Math.min(vmax, sys.V(xv)); if (i === 0) ctx.moveTo(px(xv), py(yv)); else ctx.lineTo(px(xv), py(yv)); }
      ctx.stroke();
      ctx.strokeStyle = AM.colors.text; ctx.globalAlpha = 0.4; ctx.beginPath(); ctx.moveTo(A0, py(0)); ctx.lineTo(A1, py(0)); ctx.stroke(); ctx.globalAlpha = 1;
      const zz = Math.sqrt(1 / (2 * mu * sys.wHO)), cbar = nSamp ? sumC / nSamp : 0;
      ctx.strokeStyle = AM.colors.amber; ctx.setLineDash([3, 3]); ctx.beginPath();
      ctx.moveTo(px(cbar - zz), pad.t + 6); ctx.lineTo(px(cbar - zz), py(0)); ctx.moveTo(px(cbar + zz), pad.t + 6); ctx.lineTo(px(cbar + zz), py(0));
      ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = '#ffffff'; ctx.beginPath(); ctx.moveTo(px(cbar), pad.t + 2); ctx.lineTo(px(cbar), py(0)); ctx.stroke();
      for (let i = 0; i < P; i++) { ctx.fillStyle = AM.colors.cyan; ctx.beginPath(); ctx.arc(px(sys.x[i]), py(0), 2.4, 0, 6.2832); ctx.fill(); }
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
      ctx.fillText((pot === 1 ? '谐振子自检' : '双阱') + ' V(x)：' + P + ' 颗珠子', A0, yb + 14);
      ctx.fillText('白线=平均质心、橙虚线=零点宽度 ±' + zz.toFixed(3), A0, yb + 27);
      /* ---- 中：x_j 随 j（聚合物形状） ---- */
      const B0 = Math.round(W * 0.345), B1 = Math.round(W * 0.60);
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(B0, pad.t, B1 - B0, yb - pad.t);
      const qy = xv => pad.t + 8 + (1 - (xv + 2.2) / 4.4) * (yb - pad.t - 16);
      ctx.strokeStyle = AM.colors.green; ctx.beginPath();
      for (let i = 0; i <= P; i++) { const xv = sys.x[i % P], xx = B0 + 6 + i / P * (B1 - B0 - 12); if (i === 0) ctx.moveTo(xx, qy(xv)); else ctx.lineTo(xx, qy(xv)); }
      ctx.stroke();
      ctx.strokeStyle = AM.colors.text; ctx.globalAlpha = 0.4; ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(B0, qy(0)); ctx.lineTo(B1, qy(0)); ctx.stroke(); ctx.globalAlpha = 1; ctx.setLineDash([]);
      ctx.fillStyle = AM.colors.text; ctx.fillText('x_j 沿虚时指标 j', B0, yb + 14);
      ctx.fillText('环在垒顶分叉 = 隧穿路径', B0, yb + 27);
      /* ---- 右：五条读数条 ---- */
      const nn = Math.max(1, nSamp), st0 = nSamp ? null : sys.stats(bk.b);
      const vx0 = st0 ? st0.varX : sumX / nn, in0 = st0 ? st0.varX - st0.centroid * st0.centroid : sumIn / nn;
      const ref = pot === 1 ? vx0 : in0;
      const rows = [
        [pot === 1 ? '⟨x²⟩/闭式' : '环内/谐振子', Math.min(100, ref / bk.qx * 50), (ref / bk.qx).toFixed(3), AM.colors.cyan, nSamp ? '量子 ' + bk.qe.toExponential(2) : '预热 ' + warm + '/' + BURN],
        ['ω̃_P/ω', Math.min(100, bk.wt / bk.w * 100), (bk.wt / bk.w).toFixed(4), AM.colors.green, '1/P² 的账'],
        ['λ_1(垒顶)', Math.min(100, Math.abs(bk.l1) / Math.max(1e-30, 4 * h * AM.RP.b(P, bk.b)) * 100), bk.l1.toExponential(2), bk.l1 < 0 ? AM.colors.red : AM.colors.purple, bk.l1 < 0 ? '不稳定 ⇒ 可穿垒' : '稳定 ⇒ 只能翻越'],
        ['不稳模 j≥1', Math.min(100, bk.uns.n * 10), bk.uns.n + ' / 2⌊T_c/T⌋=' + (2 * Math.floor(bk.b / bk.bc)), AM.colors.amber, 'T_c=' + (bk.Tc / KB_PER_K10).toFixed(0) + ' K'],
        ['q(T)', Math.min(100, isFinite(bk.q) ? bk.q * 35 : 100), bk.b < bk.bc ? bk.q.toFixed(4) : '墙外', AM.colors.pink, 'β/β_c=' + (bk.b / bk.bc).toFixed(3)]
      ];
      const rx = Math.round(W * 0.635), rw = W - rx - 12;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(rx, pad.t, rw, rows.length * 33 + 8);
      rows.forEach((r, i) => {
        const yy = pad.t + 18 + i * 33;
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(r[0], rx + 6, yy - 6);
        ctx.fillStyle = r[3]; ctx.fillRect(rx + 6, yy, (rw - 12) * r[1] / 100, 5);
        ctx.fillStyle = '#eaf2ff'; ctx.textAlign = 'right'; ctx.fillText(r[2], rx + rw - 6, yy - 6);
        ctx.fillStyle = AM.colors.axis; ctx.textAlign = 'left'; ctx.fillText(r[4], rx + 6, yy + 14);
      });
    }
    function chart(ctx, W, H) {
      const bk = book(), half = Math.round(W * 0.5), Ht = H - 122;   /* 上排两格只占 Ht，下横条留给第三条路 */
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textBaseline = 'middle';
      /* ---- 左：ln|误差| vs ln P（收敛阶） ---- */
      const pts = [];
      for (let p = 2; p <= 96; p += p < 6 ? 1 : 2) {
        const e = (AM.RP.varXHO(p, bk.b, mu, sys.wHO) - bk.qe) / bk.qe;
        if (e < 0 && isFinite(e)) pts.push([Math.log(p), Math.log(-e)]);
      }
      const sL = { l: 54, r: W - half - 8, t: 14, b: 24 };
      const g1 = AM.plot(ctx, W, Ht, sL, [{ x: pts.map(p => p[0]), y: pts.map(p => p[1]), color: AM.colors.cyan, label: 'ln|⟨x²⟩_P−量子|/量子', w: 2 }],
        { xlabel: 'ln P（虚时分段数）' });
      if (pts.length > 3) {
        ctx.strokeStyle = AM.colors.text; ctx.globalAlpha = 0.55; ctx.setLineDash([3, 3]); ctx.beginPath();
        ctx.moveTo(g1.X(pts[0][0]), g1.Y(pts[0][1])); ctx.lineTo(g1.X(pts[0][0] + 2), g1.Y(pts[0][1] - 4));
        ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
      }
      ctx.fillStyle = '#fff'; ctx.beginPath(); ctx.arc(g1.X(Math.log(P)), g1.Y(Math.log(Math.abs((bk.qx - bk.qe) / bk.qe))), 3.4, 0, 6.2832); ctx.fill();
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('灰虚线斜率 −2 ⇒ 1/P²', sL.l + 6, sL.t + 34);
      /* ---- 右：速率增强 ln(k_quantum/k_classical) vs T/T_c（平台 = 指数的账；墙 = 前置因子的账） ---- */
      if (!plat) { plat = []; platN = 0; }
      while (pot === 0 && platN < PLAT_N) {   /* 曲线用 P≤32 搜鞍点：平台形状对 P 不敏感（12.94→12.85），代价低得多 */
        const xr = 0.35 + platN * (3.2 - 0.35) / (PLAT_N - 1), bb = 1 / (xr * bk.Tc);
        const r = sys.instanton(Math.min(P, 48), bb), s = Math.min(bb * h, r.s);   /* 量子 TST 取两支较低者：β<β* 时就是坍缩环 ⇒ s=βh */
        plat.push([xr, bb * h - s, bb, s]); platN++;
        if (Date.now() - platT0 > 30) break;                   /* 一次重绘最多算 60 ms：曲线逐帧补满，交互不掉速 */
      }
      const wg = [];
      for (let i = 0; i <= 60; i++) {
        const xr = 1.0 + i / 60 * 2.2, bb = 1 / (xr * bk.Tc), q = bb * AM.RP.parRate(bb, sys.wB), lq = Math.log(q);
        if (isFinite(lq) && lq < 15) wg.push([xr, lq]);
      }
      const it0 = maybeInst(bk);
      const sR = { l: half + 52, r: 10, t: 14, b: 24, keep: true };
      const g2 = AM.plot(ctx, W, Ht, sR, [
        { x: plat.map(p => p[0]), y: plat.map(p => p[1]), color: AM.colors.cyan, label: 'instanton 指数 βh−s（P≤32，' + platN + '/' + PLAT_N + '）', w: 2 },
        { x: wg.map(p => p[0]), y: wg.map(p => p[1]), color: AM.colors.purple, dash: [4, 3], label: '半经典 ln q(T)（前置因子）', w: 1.7 }
      ], { x0: 0.35, x1: 3.2, y0: -0.6, y1: 14, xlabel: 'T/T_c，T_c=' + (bk.Tc / KB_PER_K10).toFixed(0) + ' K' });
      ctx.strokeStyle = AM.colors.red; ctx.setLineDash([4, 3]); ctx.beginPath();
      ctx.moveTo(g2.X(1), sR.t); ctx.lineTo(g2.X(1), Ht - sR.b); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = AM.colors.red; ctx.textAlign = 'left'; ctx.fillText('墙 T_c', g2.X(1) + 3, sR.t + 10);
      const cx = 1 / (bk.b * bk.Tc);
      const sEnv = it0 ? Math.min(bk.b * h, it0.s) : bk.b * h;                       /* 量子 TST 的包络：垒顶取坍缩/展开两支的较低者 */
      if (cx > 0.35 && cx < 3.2 && it0) { ctx.fillStyle = '#fff'; ctx.beginPath(); ctx.arc(g2.X(cx), g2.Y(Math.min(14, Math.max(-0.6, bk.b * h - sEnv))), 3.4, 0, 6.2832); ctx.fill(); }
      ctx.fillStyle = AM.colors.text; ctx.fillText('平台：指数在 T_c 以下不再增长', sR.l + 4, sR.t + 46);
      if (pot === 1) ctx.fillText('自检模式没有鞍点可搜 ⇒ 这条实心曲线无意义（见下横条）', sR.l + 4, sR.t + 62);
      /* ---- 下横条：第三条路。把质心钉住得到的平均力垒 ΔF‡(β)，以及它的表观激活能 E_a(β)=−∂ln k/∂β ----
         斜率由蓝月亮恒等式保证是约束力：dF/dc = Σ_i ∂W/∂x_i（账本 G1），所以这条曲线不是又造了一个量，而是把上一格的指数账微分了一遍。 */
      const sB = { l: 54, r: 10, t: Ht + 8, b: 24, keep: true };
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(sB.l - 1, sB.t, W - sB.l - sB.r + 2, H - sB.t - sB.b + 2);
      if (pot === 1) {
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
        ctx.fillText('谐振子自检：F(c)/β ≡ ½μω²c²，对任意 β 逐位成立（相对差 <10⁻¹²，两个温度 × 两个 c）', sB.l + 10, sB.t + 44);
        ctx.fillText('⇒ 抛物势里量子不改变平均力，没有垒可降、也就没有平台：垒降来自非谐（垒顶是极大点），不来自"量子"本身。', sB.l + 10, sB.t + 62);
        ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(sB.l, sB.t, W - sB.l - sB.r, H - sB.t - sB.b);
      } else if (plat.length > 3) {
        const dfr = [], ear = [];
        for (let i = 0; i < plat.length; i++) {
          dfr.push([plat[i][0], plat[i][3] / (plat[i][2] * h)]);
          const lo = plat[Math.max(0, i - 1)], hi = plat[Math.min(plat.length - 1, i + 1)];
          const v = 1 / (2 * plat[i][2]) + (hi[3] - lo[3]) / (hi[2] - lo[2]);        /* 中心差分：格点不均，用 β 做分母 */
          if (isFinite(v) && v / h > -0.5 && v / h < 2.9) ear.push([plat[i][0], v / h]);
        }
        const wgA = [], wgB = [];
        for (let i = 0; i <= 150; i++) {
          const xr = 0.35 + i * 2.85 / 150, bb = 1 / (xr * bk.Tc), v = (h + AM.RP.apparentEa(bb, sys.wB)) / h;
          if (!isFinite(v) || v < -0.5 || v > 2.9) continue;
          (xr < 1 ? wgA : wgB).push([xr, v]);
        }
        const g3 = AM.plot(ctx, W, H, sB, [
          { x: dfr.map(p => p[0]), y: dfr.map(p => p[1]), color: AM.colors.cyan, label: '平均力垒 ΔF‡(β)/h', w: 2 },
          { x: ear.map(p => p[0]), y: ear.map(p => p[1]), color: AM.colors.green, label: '同一条路的 E_a/h（含前因子 1/√β）', w: 2, row: 1 },
          { x: wgA.map(p => p[0]), y: wgA.map(p => p[1]), color: AM.colors.purple, dash: [4, 3], label: '半经典 E_a/h = 1 − ∂ln q/∂β：墙上发散', w: 1.7, row: 2 },
          { x: wgB.map(p => p[0]), y: wgB.map(p => p[1]), color: AM.colors.purple, dash: [4, 3], w: 1.7 }
        ], { x0: 0.35, x1: 3.2, y0: -0.55, y1: 2.9, xlabel: 'T/T_c：垒降、E_a→0（平台）与半经典 E_a 发散，同一堵墙分道' });
        ctx.strokeStyle = AM.colors.text; ctx.globalAlpha = .5; ctx.setLineDash([3, 3]); ctx.beginPath();
        ctx.moveTo(sB.l, g3.Y(1)); ctx.lineTo(W - sB.r, g3.Y(1)); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
        ctx.strokeStyle = AM.colors.red; ctx.setLineDash([4, 3]); ctx.beginPath();
        ctx.moveTo(g3.X(1), sB.t); ctx.lineTo(g3.X(1), H - sB.b); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
        ctx.fillText('经典垒高 h（E_a 的起点，也是 ΔF‡ 的高温端）', sB.l + 6, g3.Y(1) - 9);
        ctx.fillStyle = AM.colors.red; ctx.fillText('墙', g3.X(1) + 3, sB.t + 8);
        if (cx > 0.35 && cx < 3.2) {
          ctx.fillStyle = '#fff'; ctx.beginPath(); ctx.arc(g3.X(cx), g3.Y(sEnv / (bk.b * h)), 3.4, 0, 6.2832); ctx.fill();
          let best = null; for (const p of ear) if (!best || Math.abs(p[0] - cx) < Math.abs(best[0] - cx)) best = p;
          if (best) { ctx.strokeStyle = '#fff'; ctx.lineWidth = 1.6; ctx.beginPath(); ctx.arc(g3.X(best[0]), g3.Y(best[1]), 4.2, 0, 6.2832); ctx.stroke(); }
        }
      } else {
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
        ctx.fillText('第三条路要扫 ' + PLAT_N + ' 个温度的鞍点，正在补满：' + platN + '/' + PLAT_N + '（每帧最多 30 ms，算完自动出图）', sB.l + 10, sB.t + 52);
        ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(sB.l, sB.t, W - sB.l - sB.r, H - sB.t - sB.b);
      }
    }
    function metrics() {
      const bk = book(), n = Math.max(1, nSamp), mx = sumX / n, mi = sumIn / n, mk = sumKe / n, msp = sumSp / n;
      const eP = (bk.qx - bk.qe) / bk.qe, e2P = (bk.q2x - bk.qe) / bk.qe, teKe = 1 / (2 * bk.b);
      const pre = nSamp ? '' : '预热中（第 ' + Math.min(warm, BURN) + '/' + BURN + ' 帧，不计入统计）｜';
      const it = maybeInst(bk);
      const st0 = nSamp ? null : sys.stats(bk.b);
      const mx0 = st0 ? st0.varX : mx, mi0 = st0 ? (st0.varX - st0.centroid * st0.centroid) : mi;
      const saddleLine = '鞍点（质心钉在垒顶，搜索用 P=' + (it ? it.PP : '—') + '）：环的跨度 [' + (it ? it.lo.toFixed(3) : '—') + ', ' + (it ? it.hi.toFixed(3) : '—') + '] ⇒ 分叉振幅 amp=' + (it ? it.amp.toFixed(4) : '—') + '，Landau 预测 ' + (it ? it.landau.toFixed(4) : '—') + (it && it.landau > 0 ? '（比 ' + (it.amp / it.landau).toFixed(3) + '）' : '') + '；失稳半径 c*=' + (bk.cStar === null ? '无实数解（垒顶全域失稳）' : bk.cStar.toFixed(4)) + (it ? (it.amp > 1e-3 ? ' ⇒ 环已脱钉、跨到两个阱' : ' ⇒ 仍是坍缩环（鞍点 = 经典垒顶）') : '（计算中）');
      const widthLine = (pot === 1 ? '宽度（谐振子自检）：⟨x²⟩ 采样=' + mx0.toExponential(5) + '｜协方差闭式=' + bk.qx.toExponential(5) + '（差 ' + (100 * (mx0 / bk.qx - 1)).toFixed(1) + ' %；时间平均，质心模慢 ⇒ 噪声几十 %）'
        : '宽度（双阱）：环内涨落⟨(x−x_c)²⟩=' + mi0.toExponential(5) + '｜同参数谐振子闭式=' + bk.qx.toExponential(5) + ' ⇒ 垒壁变硬、核紧 ' + (100 * (1 - mi0 / bk.qx)).toFixed(0) + ' %｜总宽 ⟨x²⟩=' + mx0.toFixed(3) + '（质心跨阱 ' + hops + ' 次；时间平均，慢模噪声可达几十 %）')
        + '｜量子极限=' + bk.qe.toExponential(5) + '｜经典(P=1)=' + bk.cl.toExponential(5) + '｜x_rms=' + Math.sqrt(bk.qx).toFixed(3) + ' a₀';
      const m1 = saddle === 1 && pot === 0 ? saddleLine : pre + widthLine;
      const m2 = '1/P² 账：ω̃_P/ω=' + (bk.wt / bk.w).toFixed(5) + '｜(⟨x²⟩_P−量子)/量子=' + eP.toExponential(3) + '｜P 翻倍 ' + e2P.toExponential(3) + ' ⇒ 比 ' + (eP / e2P).toFixed(3) + '（期望 4）｜均分：⟨K⟩/珠=' + mk.toExponential(4) + ' vs 1/2β=' + teKe.toExponential(4) + '（' + (100 * (mk / teKe - 1)).toFixed(1) + ' %）｜弹簧能=' + msp.toExponential(4) + (bk.spHO > 0 ? ' vs 谐振子闭式 ' + bk.spHO.toExponential(4) + '（' + (100 * (msp / bk.spHO - 1)).toFixed(0) + ' %）' : '（P=1：环没有内禀模，这一项恒为 0）');
      const need = 2 * Math.floor(bk.b / bk.bc);
      const m3 = '垒顶：λ_1=' + bk.l1.toExponential(3) + ' ⇒ ' + (bk.l1 < 0 ? '环不稳定（有虚时方向可走 = 隧穿）' : '环稳定（只能热越过）') + '｜不稳模数到 ' + bk.uns.n + ' 档 = 有限 P 闭式 ' + bk.pred + (bk.uns.n === bk.pred ? ' ✓' : ' ✗') + '，连续极限 2⌊T_c/T⌋=' + need + (bk.pred < need ? ' ⇒ 珠子不够，被 P−1=' + (P - 1) + ' 截断（要 P>' + Math.ceil(need / 2) + '）' : bk.pred > need ? ' ⇒ 有限 P 把内禀模频率压低（sin 比自变量小）⇒ 少数档被多算，P→∞ 收到 ' + need : '') + '｜平均力自旋界 c*=' + (bk.cStar === null ? '无实数解（垒顶全域失稳）' : bk.cStar.toFixed(4)) + '｜T_c=' + (bk.Tc / KB_PER_K10).toFixed(1) + (P > 1 ? ' K，P=' + P + ' 给 ' + (bk.TcP / KB_PER_K10).toFixed(1) + ' K（差 ' + (100 * (bk.TcP / bk.Tc - 1)).toFixed(3) + ' % vs (π/P)²/6=' + (100 * (Math.PI / P) ** 2 / 6).toFixed(3) + ' %）' : ' K，P=1 没有内禀模 ⇒ T_c(P) 无定义');
      const enh = it ? Math.exp(bk.b * h - it.s) : 0;
      const sEnv = it ? Math.min(bk.b * h, it.s) : bk.b * h;                          /* 量子 TST 的包络垒（无量纲：=βΔF‡） */
      let eaTxt = '曲线补满中';
      if (plat.length > 3) {
        const xr = 1 / (bk.b * bk.Tc); let bi = 0;
        for (let i = 1; i < plat.length; i++) if (Math.abs(plat[i][0] - xr) < Math.abs(plat[bi][0] - xr)) bi = i;
        const lo = plat[Math.max(0, bi - 1)], hi = plat[Math.min(plat.length - 1, bi + 1)];
        eaTxt = ((1 / (2 * plat[bi][2]) + (hi[3] - lo[3]) / (hi[2] - lo[2])) / h).toFixed(3) + 'h（取格点 T/T_c=' + plat[bi][0].toFixed(2) + '）';
      }
      const road = pot === 1 ? '平均力路自检：F(c)/β ≡ ½μω²c²（与 β 无关）⇒ 抛物势无垒可降' : '平均力路：ΔF‡=' + (sEnv / (bk.b * h)).toFixed(4) + 'h ⇒ 比经典低 ' + (100 * (1 - sEnv / (bk.b * h))).toFixed(1) + ' %，E_a=' + eaTxt + '（墙以上的闭式是 h+T/2=' + (1 + 1 / (2 * bk.b * h)).toFixed(3) + 'h）';
      const m4 = '速率平台：s_inst=' + (it ? it.s.toFixed(4) + '(P=' + it.PP + ')' + '（βh=' + (bk.b * h).toFixed(3) + '、2S₀=' + (2 * bk.S0).toFixed(3) + ' ⇒ 外推需 1/P²）' : (pot === 1 ? '谐振子自检：无垒 ⇒ 没有鞍点' : '鞍点计算中（本帧让位给采样，下一帧出数）')) + (it ? ' ⇒ k/k_cl = e^' + (bk.b * h - it.s).toFixed(2) + ' = ' + enh.toExponential(2) + ' 倍，鞍点负模 ' + it.modes.nNeg + '、零模 ' + it.modes.nZero + (it.PP < P ? '（搜索用 P=' + it.PP + '）' : '') : '') + '｜' + road + '｜T/T_c=' + (1 / (bk.b * bk.Tc)).toFixed(3) + '，半经典 q(T)=' + (bk.b < bk.bc ? bk.q.toFixed(3) : '墙外（发散）') + '｜Δ 打靶=' + (bk.dlt ? bk.dlt.toExponential(3) + '：对领头阶 WKB（作用量取 E=0，S₀=' + bk.S0.toFixed(2) + '）比 ' + (bk.dlt / bk.dwkb).toFixed(2) + (bk.dwkE > 0 ? '，把作用量改算在能级上（E₀/h=' + bk.e0h.toFixed(2) + '，S=' + bk.SE.toFixed(2) + '）比 ' + (bk.dlt / bk.dwkE).toFixed(2) : '，而 E₀>h ⇒ S(E₀)=0：基态已在垒顶之上，谈不上隧穿劈裂') + (bk.e0h > 0.3 && bk.dwkE > 0 ? ' ⇒ 这里不是深隧穿，领头阶只给量级' : '') : '—');
      return [m1, m2, m3, m4];
    }
    function reset() { rebuild(); }
    return {
      set(k, val) {
        if (k === 'temp') temp = val; else if (k === 'h') h = val;
        else if (k === 'mu') { muE = val; mu = Math.pow(10, val); }
        else if (k === 'saddle') saddle = Math.round(val);
        else if (k === 'P') P = Math.round(val); else if (k === 'pot') pot = Math.round(val); else if (k === 'dt') dtS = val;
        rebuild(); cache = null; ckey = '';
      },
      step, draw, chart, metrics, reset
    };
  }
});
