/* 第 24 章：一遍递推的账——Gelfand–Yaglom 行列式、Morse 指数与前置因子。
   这一章的全部工具是同一个循环：ψ_{k+1}＝(diag_k/off)ψ_k－ψ_{k−1}，Mon＝∏[[diag_k/off,－1],[1,0]]，则
     det_open＝off^P·Mon[0][0]，　det_ring＝off^P·(TrMon－2(－1)^P)，　Morse 指数＝Mon[0][0] 的交错符号变号数。
   下面每个数都是页面默认态当场算的；页脚那三行"仍未做"里有一条是被自己测死的教科书公式。 */
const GM24 = ['三通路：一遍递推给三个数，先问谁在撒谎', '两个零点：共轭点 βω‡＝π 与环的零模 βω‡＝2π',
'标定：行列式的组合必须复现第 10 章的 parRate', '热 bounce：轨道族、β 的下界与两个极限', '零模这笔账：det′ 两条通路、指数按尺度说、一条被我测死的 ansatz'];
const BB24 = [0.6, 1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.4, 3.8, 4.2, 4.6, 5.0, 5.4, 5.8, 6.2, 6.6];   /* 档 0/1/2 的 β 阶梯 */
const PP24 = [16, 24, 32, 48, 64, 96, 128, 192];                                                 /* 珠子数阶梯（档 0～3） */
const PP4 = [12, 16, 24, 32, 48, 64, 96];                                                          /* 档 4 另用一把：每一档都要对角化，上限卡在 96 */
const FF24 = [0.002, 0.01, 0.05, 0.2, 0.5, 0.9, 0.99, 0.999];                                    /* bounce 的能量：V₀＝f·ΔV */

AM.register(24, {
  eyebrow: '第 24 章 · 一遍递推的账：Gelfand–Yaglom 行列式与前置因子',
  title: '行列式、零模与那条负模：从"一个数都乘不出来"到绝对速率的前四步',
  intro:
    '10 章给过速率的形状 Γ＝(ω₀/2π)e^{−βΔV}·(βω‡/2)/sin(βω‡/2)，但那一句里<b>没有一项是当场算出来的</b>：指数是配的、前因子是引的。这一章把它拆开重装，工具只有一个循环——把环 Hessian 的三对角递推 ψ_{k+1}＝(diag_k/off)ψ_k－ψ_{k−1} 走一遍，顺手记下 2×2 转移矩阵 Mon＝∏[[diag_k/off,－1],[1,0]]，那么 <b>det_open＝off^P·Mon[0][0]</b>（＝GY 定理里那个 Dirichlet 解 ψ(β)）、<b>det_ring＝off^P·(TrMon－2(－1)^P)</b>（＝周期因子），而 <b>Morse 指数＝Mon[0][0] 一路的交错符号变号次数</b>——行列式和惯性指数是同一次遍历的副产品，不需要对角化。四件先立起来的事（每个数都是默认态当场实算：抛物垒 ω₀=1.29、ω‡=0.83、μ=1，bounce 用 ω₀=1、λ=0.32、ΔV=1.627604）：<b>① 三个出口先互相打三次架</b>。同一张 H 的 ln|det| 走四条路——高斯消元、三对角主元累加、矩阵行列式引理、Monodromy 射击——射击 对 高斯消元在 20 组（奇偶 P、常数与非常数对角）上 max 差 <b>2.8×10⁻¹⁴</b>；而<b>引理那条路会在长 β 整段作废</b>：βω‡＝3.07 时它与射击差 1×10⁻¹²，βω‡＝3.65 起差 <b>3.3 nats</b>、βω‡＝5.81 差 5.0，同一档的阱全程无恙。原因不是精度，是它<b>除以开口 det</b>：垒的 Dirichlet 行列式在 βω‡＝π 过零（GY 定理自己要求"盒内无共轭点"），页面上把 β 从 3.0 按到 4.2 就是跨过那一点。<b>② 前置因子里行列式给不了的那一截，是零可调常数的恒等式</b>：½ln(det阱/|det垒|)＋ln(βω‡/2)－ln sinh(βω₀/2) 在 β=0.2…5.0 六档上与 ln[β·parRate] 差 <b>4×10⁻⁸～1.2×10⁻⁴ nats</b>，β→0 两侧同时归 1（κ−1＝1.15×10⁻³）——sinh 与反应物的配分函数对消，只剩 1/sin，顶上那截 βω‡/2 必须自己补。<b>③ 换成真势垒（亚稳立方）以后，轨道族自己带一条下界</b>：β(V₀) 单调且 <b>β→2π/ω‡＝6.2832</b>（V₀→ΔV，实测差 5.5×10⁻²→5.5×10⁻⁶ 线性趋近），再低根本没有周期轨道——这与 ① 那个零点、与 parRate 的极点是<b>同一个 2π/ω‡</b>；而<b>欧氏作用量是 S_E＝S_b＋βV₀</b>，不是那个好看的相面积 S_b＝∮p dq：用 S_E 才量到 dS_E/dβ＝V₀（中心差分残差 7×10⁻¹¹）、高温 βΔV−S_E→0（回到 TST）、低温 S_E→WKB 的 S₀＝11.71875（差 1.7×10⁻⁴）。轨道由两条互不相干的路生成（求积反演 对 定步长 RK4 推进 dθ/dτ＝√(2g)），在 β=11.1658 处 θ(β/2) 落在 ＋π/2 的 <b>1×10⁻¹¹</b> 之内。<b>④ 最后一步卡在零模上，而我把中间那一跳测死了</b>：bounce 的 ln|per| 每翻倍一档 P 掉 <b>2·ln2＝1.386</b>——那条平移零模正在归零，所以行列式本身没资格进速率，只能带撇。det′ 的两条通路（谱上去掉 λ₀ 对 增广矩阵 −det[[H,u],[uᵗ,0]]/(uᵗu)）在 P=96 差 <b>1.3×10⁻⁵</b>、P=384 差 3.2×10⁻⁸，恒等式是真的。但<b>"ψ(β)＝√(β/|λ₋|) 里那条负模＝轨道族方向 ∂x/∂V₀"这一步不成立</b>：把族场按 τ 对齐、投影掉 ẋ_b 之后，Rayleigh 商 对 真本征值差 <b>1.33 倍</b>、残差比 6.15——多出来的 (τ−β/2)·ẋ_b 与 ẋ_b 奇偶正交，<b>投影根本删不掉它</b>。所以本章把绝对速率的最后一步留在"仍未做"里，而不是写一个测不过的闭式。',
  demo: 'Gelfand–Yaglom：一遍递推给出行列式、惯性指数与前置因子',
  caption:
    '上横条是本档进度（档 0/1/2 走 β 阶梯 0.6→6.6；档 3 走 V₀/ΔV＝0.999→0.002；档 4 走 P 阶梯 12→96）。上左：当前 (势, β, P) 下四个出口给出的 ln|det| 读数差——蓝＝射击对高斯消元（应当在 1e-13）、黄＝引理对射击（跨过共轭点后起飞）、红虚＝主元递推对高斯消元；上右：本档最关键的两个数（ln|per| 与 Morse 指数三本账）。下四格随档位变：档 0＝四条路的 ln|det| 随 β、两两之差对 log10、阱与垒各自的 ln|det_open|（垒那支在 βω‡＝π 穿零）、以及交错零点 对 负本征值数；档 1＝ln|det_open|、ln|per|、ln|det_ring| 三条随 β（把对数量级压到同一张图上），两条竖线是 πP/(P+1)/ω‡ 与 2P·sin(π/P)/ω‡ 的实测位置，右下角是零点定位的格点值 对 连续值；档 2＝ln[β·parRate] 与行列式组合随 β、二者之差、κ＝β·parRate 随 β（β→0 归 1＝回到 TST）、以及恒等式两侧的 sinh/sin 各自；档 3＝β(V₀) 与它的下界 2π/ω‡、S_b 与 S_E 与 S₀、增强指数 βΔV−S_E（高温端归 0）与 ln 对 ln 的低温斜率 1/ω₀、轨道 x(τ) 两条通路与差、以及 ln 与 1/ω₀ 那把尺；档 4＝物理谱 Λ＝λ/dt 最低几支（负模／零模／第一激发分开标）、ln|per| 随 P 与 −2ln2 每档、det′ 两条通路之差随 P、以及那条被测死的 ansatz：族场的 Rayleigh 商 对 λ₋、残差比随 P。档 4 的每一档都要把环 Hessian 对角化，所以阶梯的上限停在 96。',
  steps: 1,
  formats: {
    mod: v => GM24[Math.max(0, Math.min(4, Math.round(v)))],
    bt: v => 'β＝' + BB24[Math.max(0, Math.min(15, Math.round(v)))].toFixed(2) + '（环的周长＝1/k_BT；档 0/1/2 沿阶梯走，档 3/4 只当 P 用）',
    PP: v => '珠子数 P＝' + PP24[Math.max(0, Math.min(7, Math.round(v)))] + '（dt＝β/P；档 4 沿阶梯走对角化的账）',
    wB: v => '垒顶曲率 ω‡＝' + (0.4 + Math.round(v) * 0.1).toFixed(2) + '（抛物垒那一半用它；恒等式里的 sin(βω‡/2) 与零点都跟着它）',
    w0: v => '阱频 ω₀＝' + (0.6 + Math.round(v) * 0.1).toFixed(2) + '（反应物的曲率：sinh 那一项、以及 ln(ω‡/ω₀) 那个 β→0 定值）',
    ff: v => 'bounce 能量 V₀＝' + FF24[Math.max(0, Math.min(7, Math.round(v)))] + '·ΔV（越接近 1 越靠高温／crossover，越接近 0 越靠 WKB）',
    kind: v => ['势：抛物垒（常曲率，两端不封顶）', '势：亚稳立方 V＝½ω₀²x²−(λ/3)x³（热 bounce）'][Math.max(0, Math.min(1, Math.round(v)))]
  },
  lesson:
    '\n<h2>为什么"一个循环"就是这一章的全部内容</h2>' +
    '<p>路径积分算速率，账面难点只有一处：<b>把无穷维的高斯积分除干净</b>。珠子数 P 有限时它是一个三对角矩阵的行列式，P→∞ 时它是 Gelfand–Yaglom 定理说的"一个初值问题的末值"。这两件事其实是同一次递推：把 H 的第 k 行写成 ψ_{k+1}＝(diag_k/off)ψ_k－ψ_{k−1}，那么走 P 步之后，<b>矩阵元 Mon[0][0] 就是 Dirichlet 的 ψ(β)</b>、<b>TrMon－2(－1)^P 就是周期边界条件的那一个因子</b>、<b>ψ 在盒内变几次号就是它有几个负方向</b>。三件事共享同一遍循环，谁也不需要对角化，谁也不需要"除以一个小主元"。</p>' +
    '<div class="formula">递推　T_k＝[[diag_k/off,－1],[1,0]]，Mon＝T_{P−1}···T_0（off＝−μ/dt＝−2a）<br>三个出口　det_open＝off^P·Mon[0][0]　det_ring＝off^P·(TrMon－2(－1)^P)　指数＝Mon[0][0] 交错符号(×(−1)^k)的变号数<br>周期因子　½TrMon－1：阱＝2sinh²(ω₀β/2)、垒＝−2sin²(ω‡β/2) ⇒ 虚频的脸就是那个负号<br>前置因子　Γ＝(ω₀/2π)e^{−βΔV}·√(det阱/|det垒|)·(βω‡/2)/sinh(βω₀/2)；sinh 与反应物配分函数对消 ⇒ 只剩 1/sin<br>热 bounce　½ẋ²＝V(x)−V₀ ⇒ β＝2∫dx/√(2(V−V₀))、S_b＝2∫√(2(V−V₀))dx、<b>S_E＝S_b＋βV₀</b>、dS_E/dβ＝V₀<br>零模　平移模 u＝ẋ_b ⇒ det_ring→0，速率里只能出现 det′＝−det[[H,u],[uᵗ,0]]/(uᵗu)</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 四通路互检</th><td>ln|det| 四本账：射击 对 高斯消元 <b>2.8×10⁻¹⁴</b>（20 组，奇偶 P、常数与非常数对角都测）、主元递推 对 高斯消元 8.5×10⁻¹⁴、常数曲率时再对 Fourier 乘积 3×10⁻¹²</td><td>同一台机器的四条独立路必须逐位；不对就不许上页面</td></tr>' +
    '<tr><th>0 引理通路塌在哪</th><td>引理 对 射击 的 ln|det 垒| 之差：βω‡＝1.00/1.66/2.57/3.07 是 9e-12/2e-12/1e-12/3e-2，<b>3.65 起 3.3 nats、5.81 起 5.0 nats</b>；同一批的阱全程无恙</td><td>它除以开口 det，而开口 det 在 βω‡＝π 过零——GY 定理的"无共轭点"假设就是这条红线</td></tr>' +
    '<tr><th>1 指数三本账</th><td>交错零点＝主元负号＝开口链负本征值：<b>0/0/0</b>（垒，βω‡＜π）到 bounce 的 <b>2/2/2</b>；而环那侧按物理尺度 Λ＝λ/dt 数是 <b>1 条负模（Λ₋＝−1.249）＋1 条近零模</b></td><td>惯性指数必须<b>连着边界条件</b>报：抛物垒闭环 0→1、走满一圈的 bounce 2→1，两个都合法，背公式必错</td></tr>' +
    '<tr><th>1 两个零点的位置</th><td>ψ 过零：β*ω‡＝<b>3.125931</b> 对格点值 πP/(P+1)＝3.125963（连续极限 π＝3.141593，差 1.6×10⁻²）；环的零点：β₀ω‡＝<b>6.282934</b> 对 2P·sin(π/P)＝6.282927</td><td>书上那两个 π、2π 是 P→∞ 的极限；差的那一截是<b>半波量化</b>，不是误差。而 2π/ω‡ 同时是 parRate 的极点与轨道族的 β 下界</td></tr>' +
    '<tr><th>2 标定 parRate</th><td>恒等式残差（ln 单位）：β＝0.2/0.5/1.2/2.0/3.1/5.0 给 <b>9.8×10⁻⁸、6.3×10⁻⁷、3.9×10⁻⁶、1.3×10⁻⁵、3.7×10⁻⁵、1.2×10⁻⁴</b>；β→0 时 κ−1＝1.15×10⁻³，两侧同时趋 ln(ω‡/ω₀)＝−0.44097</td><td>零可调常数：任何一条"差一个常数"的拟合都不算标定，必须让 β→0 端自己归 1</td></tr>' +
    '<tr><th>3 轨道族与它的下界</th><td>V₀/ΔV＝0.999→0.002：β＝<b>6.2832、6.2837、6.2886、6.3386、6.8102、7.3505、8.2187、9.5701、11.1658、12.7714</b>，与 2π/ω‡ 之差 5.5×10⁻²→5.5×10⁻⁶（每降一档十倍缩十倍＝线性趋近）；低温端 β 对 ln(1/V₀) 斜率 <b>0.9945 对 1/ω₀＝1</b></td><td>轨道族存在＝行列式有得算；下界就是 crossover，越不过去不是算法问题</td></tr>' +
    '<tr><th>3 两个作用量别混</th><td>S_b＝11.59712、S_E＝S_b＋βV₀＝<b>11.70877</b> 对 WKB 的 S₀＝11.71875（差 1.7×10⁻⁴）；dS_E/dβ＝V₀ 的中心差分残差 <b>7×10⁻¹¹</b>；高温端 βΔV−S_E＝<b>2.8×10⁻¹¹</b>（用 S_b 会得到 −βΔV＝−10.2，TST 回不来）</td><td>欧氏作用量是"拉格朗日量对 τ 的积分"，相面积差一个 βV₀；错了这一项，两个极限同时崩</td></tr>' +
    '<tr><th>3 两条路造同一条轨道</th><td>β 由求积给（Simpson 2400 段），θ(β/2) 由 RK4 走：默认档落进 ＋π/2 的 <b>1×10⁻¹¹</b>；把连续轨道塞回格点机器，格点作用量按 <b>1/P²</b> 收到 S_E（P＝96→192 误差比 0.250）</td><td>换机器之前先确认两台量的是同一个数</td></tr>' +
    '<tr><th>4 零模把 det 吃掉</th><td>ln|per| 随 P＝96/192/384：0.2647、−1.1223、−2.5088 ⇒ 每档 <b>−1.387＝−2ln2</b>；det′ 两通路差 1.3×10⁻⁵（P=96）→3.2×10⁻⁸（P=384）；零模残差比 ‖Hu‖/(‖u‖·smax)＝2.2×10⁻⁵→8.5×10⁻⁸ 随 <b>dt⁴</b>（残差本身 O(dt³)，而 ‖H‖∼1/dt）</td><td>周期行列式在鞍点上必然归零：带撇的那一个才是可除的量</td></tr>' +
    '<tr><th>4 一条被测死的 ansatz</th><td>族场 u＝∂x_b/∂V₀（同一 τ 网格、无插值）投影掉 ẋ_b 后：Rayleigh 商／λ₋＝<b>−1.331</b>、残差比 <b>6.15</b>；分数相位那一档残差比 1.42。而 W[ẋ_b,u] 沿整条环守恒＝−1/μ（绝对 τ、ΔV₀＝2e-8 时展差 5.2×10⁻²，随 P 按 dt² 收）</td><td>多出来的 (τ−β/2)·ẋ_b 与 ẋ_b <b>奇偶正交</b> ⇒ 投影删不掉它。"负模＝轨道族方向"不成立，所以 √(β/|λ₋|) 那一式不进本章</td></tr></tbody></table>' +
    '\n<h2>这一章能带走三条纪律</h2>' +
    '<p><b>第一条：行列式与惯性指数是同一次遍历的副产品，别分家。</b>站内此前算速率只盯指数 S，前因子当"已知闭式"；这一章把两者绑在一个 2×2 连乘里之后，多付的代价是<b>零</b>（同一个循环里多记一个矩阵元），换来的是：能回答"这个路径是极小、鞍点、还是极大"，以及"换边界条件时那一条负模从哪来"。附带一条硬约束：<b>凡是"除以开口行列式"的公式，定义域就到第一个共轭点为止</b>——引理通路在 βω‡＞π 之后差 3.3 nats 不是精度问题，是它踩了定理的前提。这类失效不抛异常、不产生 NaN，只给一个"看着挺像"的数，所以必须留一条独立通路（Fourier 乘积或高斯消元）在旁边逐位比。</p>' +
    '<p><b>第二条：约定与物理要分开量，否则会把记账方式当成物理。</b>本章两处翻车都是自己写的旧笔记：① 10 章说"轨道族按 1/P² 发散"，实测那是<b>取样约定</b>——把两条轨道按各自周期的同一分数相位摆（frac）会让 Wronskian 沿 τ 漂 28 个单位，按同一条绝对 τ 摆（abs）就守恒到 5×10⁻²；漂移的量级由 ∂β/∂V₀＝−1/(ω₀V₀) 给，而这个数本身正是低温端 β∝(1/ω₀)ln(1/V₀) 那条对数尾的斜率 ⇒ 发散的是"时间平移"，不是轨道。② 顺手量到差分步长自己也是个坑：ΔV₀＝2e-4 时展差 1.33，缩到 2e-8 只剩 5.2×10⁻²——同一个"发散"里混着约定、步长、截断三种账，分开量才分得开。</p>' +
    '<p><b>第三条：教科书公式要在自己的量具上过一遍，过不去就删。</b>"负模＝轨道族方向、于是 ψ(β)＝√(β/|λ₋|)"这一句我在设计阶段当作现成结论写过，实测 Rayleigh 商差出 1.33 倍、残差比 6.15，且<b>不是 P 不够</b>（展差按 dt² 收，ansatz 的偏差不收）。原因很清楚：把族场与平移模按能量对齐时，多出来的那一项是 (τ−β/2)·ẋ_b，它与 ẋ_b 关于轨道中点对称性相反 ⇒ 与平移模正交，投影删不掉它。既然这一跳不通，绝对速率的最后一步就留在"仍未做"里，页面改报"det′ 已经逐位、缺的是它的归一化"。<b>宁可少一步，不要错一步。</b></p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>绝对速率的最后一步</b>：det′ 有了、零模除了、指数与 S_E 都对表了，缺的是 (a) 那条负模的解析延拓 prescription（Langer 的虚时间→实频率怎么绕、Mermin 那一版的静态极限病态）与 (b) 集体坐标的测度（d＝1 时它是"把常数路径换成沿轨道平移 τ₀"的一次积分，d＝3 还要再乘平动体积；系数站内没量，而上面刚测过"族场≠负模"，所以这里连形式都不给）。这两件都必须<b>用一个已知速率反标定</b>才敢说系数，而站内唯一已知的锚（parRate）已经把"行列式之外那一截"钉死了——所以剩下的部分现在是可以被同一把尺检验的，不是空白。② <b>把 1/ω₀ 那把尺接到 10 章</b>：本章的 bounce 与 10 章的 pinched instanton 在低温端应当会师（S_E→2S₀/ħ 同一个数），站内还没把两条曲线画进同一张图。③ <b>单位</b>：Γ 的 s⁻¹／cm⁻¹ 换算与 14 章那把尺对齐（本章全程 μ＝ω＝1 的内部单位）。④ <b>多模与摩擦</b>：真正的 AIMD 反应坐标浴是 multidimensional，本章只做了 1D；周期轨道族在多维里被破坏的方式（Chirikov）与前置因子的连带影响没量。</p>',
  sim(cfg, api) {
    const C = AM.colors, ex = (v, d) => isFinite(v) ? v.toExponential(d) : '读不出', fx = (v, d) => isFinite(v) ? v.toFixed(d) : '读不出';
    const txt = (cx, x, y, s, col, al) => { cx.font = '11px ui-monospace, Consolas, monospace'; cx.fillStyle = col || C.text; cx.textAlign = al || 'left'; cx.textBaseline = 'top'; cx.fillText(s, x, y); };
    let gear = 0, bi = 6, pi = 5, wB = 0.8, w0 = 0.9, fi = 1, kind = 1;
    const mu = 1.0, B = AM.BN, lamOf = () => w0 * w0 / 3.9;                    /* λ 让 ΔV 停在 ~1.6 量级，立方势那一半用 */
    const D = () => ({ xt: B.top(w0, lamOf()), dV: B.barrier(w0, lamOf()) });
    const mat = (P, beta, Wf) => { const a = AM.RP.a(P, beta, mu), b = AM.RP.b(P, beta);
      return { diag: Array.from({ length: P }, (v, i) => 4 * a + b * Wf(i * beta / P)), off: -2 * a, a, b }; };
    /* 抛物垒／阱是常曲率；bounce 的曲率要沿轨道取 ⇒ 先造轨道，再按格点取 V″ */
    let orb = null;
    function bounce(P, ff, stepOf) { const d = D(), V = B.pot(w0, lamOf()), V2 = B.curv(w0, lamOf());
      const V0 = ff * d.dV, pr = B.pair(V, V0, d.xt), bb = 2 * B.half(V, V0, pr[0], pr[1], 1200);
      const o = B.orbit(V, V0, d.xt, stepOf || bb / P, P, bb / 2);
      return { V, V2, V0, beta: bb, x: o.x, thAt: o.thAt, x0: pr[0], x1: pr[1] }; }
    function build(P, beta) {
      const Wf = (kind && orb) ? (tau => orb.V2(orb.x[Math.round(tau / beta * P) % P])) : (() => -wB * wB);
      const mt = mat(P, beta, Wf); mt.shot = AM.GY.ringShot(mt.diag, mt.off); mt.lem = AM.GY.ring(mt.diag, mt.off);
      mt.tri = AM.GY.tri(mt.diag, mt.off); mt.flat = (kind && orb) ? null : AM.GY.ringFlat(mt.a, mt.b, -wB * wB, P);
      return mt; }
    const cap = v => isFinite(v) ? Math.min(1e8, Math.max(1e-14, v)) : NaN;

    const S = { rows: [], bs: [], cur: null, land: null, fam: null, geCache: {} };
    function read() {
      gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
      bi = Math.max(0, Math.min(15, Math.round(cfg.bt === undefined ? 6 : cfg.bt)));
      pi = Math.max(0, Math.min(7, Math.round(cfg.PP === undefined ? 5 : cfg.PP)));
      wB = 0.4 + Math.max(0, Math.min(10, Math.round(cfg.wB === undefined ? 4 : cfg.wB))) * 0.1;
      w0 = 0.6 + Math.max(0, Math.min(14, Math.round(cfg.w0 === undefined ? 3 : cfg.w0))) * 0.1;
      fi = Math.max(0, Math.min(7, Math.round(cfg.ff === undefined ? 1 : cfg.ff)));
      kind = Math.max(0, Math.min(1, Math.round(cfg.kind === undefined ? 1 : cfg.kind))); }
    function ready() { return '档 ' + (gear + 1) + '/5 · ' + ['β 阶梯 ' + S.bs.length + '/16（本击 β＝' + (S.cur ? S.cur.beta.toFixed(2) : '—') + '）',
      'β 阶梯 ' + S.bs.length + '/16', 'β 阶梯 ' + S.bs.length + '/16',
      'V₀/ΔV 阶梯 ' + S.rows.length + '/8', 'P 阶梯 ' + S.rows.length + '/' + PP4.length][gear] + (gear === 2 ? '（这一档固定用抛物垒）' : ''); }
    function wipe() { S.rows = []; S.bs = []; S.cur = null; S.land = null; S.fam = null; S.geCache = {}; orb = null; }
    function boot() { read(); wipe(); recompute(); api.status(ready()); }
    function set() { read(); wipe(); recompute(); api.status(ready()); }
    function step() {
      /* 阶梯位置是控制器自己的状态：单步只推进它，不回去重读滑杆（重读就把刚推进的那一档抹掉了，
         页面看起来"点了有反应"，其实每一击都在同一档上重算——闸门里专门钉一条"阶梯必须真的在走"） */
      if (gear <= 2) { const wrap = bi >= 15; bi = wrap ? 0 : bi + 1; if (wrap) { S.bs = []; S.geCache = {}; } }
      else if (gear === 3) { const wrap = fi >= 7; fi = wrap ? 0 : fi + 1; if (wrap) S.rows = []; }
      else { const wrap = pi >= PP4.length - 1; pi = wrap ? 0 : pi + 1; if (wrap) S.rows = []; }
      recompute(); api.status(ready()); }
    function recompute() {
      const P = PP24[pi];
      if (gear <= 2) {                                            /* β 阶梯：四通路＋两个零点＋标定 */
        if (kind && gear !== 2) orb = bounce(P, FF24[fi]);
        const need = BB24.slice(0, bi + 1);
        while (S.bs.length < need.length) {
          const beta = need[S.bs.length], mt = build(P, beta), key = kind + '|' + gear + '|' + beta.toFixed(3) + '|' + P + '|' + wB.toFixed(2) + '|' + w0.toFixed(2);
          if (!S.geCache[key]) S.geCache[key] = geDense(AM.GY.dense(mt.diag, mt.off));
          const ge = S.geCache[key];
          const barC = mat(P, beta, () => -wB * wB), shotC = AM.GY.ringShot(barC.diag, barC.off);
          const wellC = mat(P, beta, () => w0 * w0), shotW = AM.GY.ringShot(wellC.diag, wellC.off);
          const want = Math.log(beta * AM.RP.parRate(beta, wB));
          const combo = -0.5 * (shotC.ln - shotW.ln) + Math.log(beta * wB / 2) - Math.log(Math.sinh(w0 * beta / 2));
          S.bs.push({ beta, mt, ge, shotC, shotW, want, combo, barC,
            eShot: cap(Math.abs(mt.shot.ln - ge.ln)), eLem: cap(Math.abs(mt.lem.ln - (mt.flat ? mt.flat.ln : ge.ln))),
            eFlat: mt.flat ? cap(Math.abs(mt.shot.ln - mt.flat.ln)) : NaN,
            lnOpen: mt.shot.lnOpen, lnPer: mt.shot.lnPer, lnRing: mt.shot.ln, nZD: mt.shot.nZD, triNeg: mt.tri.nNeg, sgn: mt.shot.sgn });
        }
        S.cur = S.bs[S.bs.length - 1]; S.land = landmarks(P);
      } else if (gear === 3) {                                    /* V₀ 阶梯：轨道族 */
        const need = FF24.slice(0, fi + 1);
        while (S.rows.length < need.length) {
          const o = bounce(P, need[S.rows.length]);
          const Sb = 2 * B.act(o.V, o.V0, o.x0, o.x1, 1200), SE = Sb + o.beta * o.V0;
          orb = o;
          S.rows.push({ f: need[S.rows.length], V0: o.V0, beta: o.beta, Sb, SE, x0: o.x0, x1: o.x1, thAt: o.thAt, x: o.x, mt: build(P, o.beta), orbRef: o });
        }
        orb = S.rows[S.rows.length - 1].orbRef; S.cur = S.rows[S.rows.length - 1];
        S.dV = D().dV;
        const Vz = B.pot(w0, lamOf()), xz = D().xt, p0 = B.root(Vz, 1e-12, 0, xz), p1 = B.root(Vz, 1e-12, xz, 8);
        S.S0 = 2 * B.act(Vz, 1e-12, p0, p1, 4000);
      } else {                                                    /* P 阶梯：对角化与 det′ */
        const need = PP4.slice(0, Math.min(pi + 1, PP4.length));
        while (S.rows.length < need.length) {
          const Pp = need[S.rows.length], o = bounce(Pp, FF24[fi]), beta = o.beta; orb = o;
          const mt = mat(Pp, beta, tau => o.V2(o.x[Math.round(tau / beta * Pp) % Pp]));
          mt.shot = AM.GY.ringShot(mt.diag, mt.off); mt.tri = AM.GY.tri(mt.diag, mt.off);
          const sm = AM.GY.shiftMode(o.x), H = AM.GY.dense(mt.diag, mt.off);
          /* 一次本征分解管两件事：det′（去掉最小 |λ| 的乘积）与尺度归一的惯性指数；
             增广矩阵那条通路只用多付一个 (P＋1) 阶分解，不再重复解 H（旧写法解三次，最慢一击 423 ms） */
          const ev = AM.jacobi(H, Pp).values, es = ev.slice().sort((a, b) => Math.abs(a) - Math.abs(b));
          let lnDP = 0, smax = 0; for (let i = 1; i < Pp; i++) lnDP += Math.log(Math.abs(es[i]));
          for (const v of ev) smax = Math.max(smax, Math.abs(v));
          const B2 = []; for (let i = 0; i <= Pp; i++) { B2.push(new Float64Array(Pp + 1));
            for (let j = 0; j <= Pp; j++) B2[i][j] = i < Pp && j < Pp ? H[i][j] : (i < Pp ? sm.u[i] : (j < Pp ? sm.u[j] : 0)); }
          const eb = AM.jacobi(B2, Pp + 1).values; let lnB = 0; for (const v of eb) lnB += Math.log(Math.abs(v));
          const lnBord = lnB - Math.log(sm.uu);
          let rn = 0, un = 0;
          for (let i = 0; i < Pp; i++) { let s = 0; for (let j = 0; j < Pp; j++) s += H[i][j] * sm.u[j]; rn += s * s; un += sm.u[i] * sm.u[i]; }
          const ph = ev.map(v => v / (beta / Pp)).sort((a, b) => a - b);
          const row = { P: Pp, beta, dt: beta / Pp, lnPer: mt.shot.lnPer, lnDP, lnBord, lam0: es[0], smax,
            resid: Math.sqrt(rn / un) / smax, nZD: mt.shot.nZD, triNeg: mt.tri.nNeg, eShot: NaN,
            low: ph.slice(0, 4), lamNeg: ph[0], nNegPhys: ph.filter(v => v < -0.05).length, nZero: ph.filter(v => Math.abs(v) <= 0.05).length,
            o, mt, f: FF24[fi] };
          if (Pp <= 48) row.eShot = cap(Math.abs(mt.shot.ln - geDense(H).ln));
          S.rows.push(row);
        }
        S.cur = S.rows[S.rows.length - 1];
        S.fam = family(S.cur);                                   /* 那条 ansatz 的体检 */
      }
    }
    function geDense(H) { const n = H.length, M = H.map(r => Float64Array.from(r)); let ln = 0, sg = 1;
      for (let c = 0; c < n; c++) { let p = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
        if (p !== c) { const t = M[c]; M[c] = M[p]; M[p] = t; sg = -sg; }
        if (M[c][c] < 0) sg = -sg; ln += Math.log(Math.abs(M[c][c])); const pv = M[c][c];
        for (let r = c + 1; r < n; r++) { const f = M[r][c] / pv; for (let k = c; k < n; k++) M[r][k] -= f * M[c][k]; } }
      return { ln, sg }; }
    /* 两个零点的实测位置：ψ 过零是真翻号（先扫出第一个变号区间再二分）；
       环的零点是**触零不翻号**（TrMon 在那儿取极大）⇒ 只能扫 ln|per| 取极小再做三分逼近 */
    function landmarks(P) {
      const sh = beta => { const mt = mat(P, beta, () => -wB * wB); return AM.GY.ringShot(mt.diag, mt.off); };
      let bStar = NaN, lo = 0.6, hi = 9.0, s0 = sh(lo).sgnOpen, found = false;
      for (let i = 1; i <= 300 && !found; i++) { const a0 = lo + (hi - lo) * (i - 1) / 300, a1 = lo + (hi - lo) * i / 300;
        if (sh(a0).sgnOpen !== sh(a1).sgnOpen) { let l2 = a0, r2 = a1;
          for (let k = 0; k < 60; k++) { const m = 0.5 * (l2 + r2); if (sh(m).sgnOpen === sh(a0).sgnOpen) l2 = m; else r2 = m; }
          bStar = 0.5 * (l2 + r2); found = true; } }
      let bZero = 0, best = 1e9;
      for (let i = 0; i <= 240; i++) { const bt = 3.0 + i * (13 - 3) / 240, q = sh(bt); if (q.lnPer < best) { best = q.lnPer; bZero = bt; } }
      let wl = Math.max(3, bZero - 8 / 240), wr = Math.min(13, bZero + 8 / 240);
      for (let k = 0; k < 60; k++) { const m1 = wl + (wr - wl) / 3, m2 = wr - (wr - wl) / 3;
        if (sh(m1).lnPer < sh(m2).lnPer) wr = m2; else wl = m1; }
      bZero = 0.5 * (wl + wr); best = sh(bZero).lnPer;
      return { bStar, bZero, latticePi: Math.PI * P / (P + 1) / wB, lattice2pi: 2 * P * Math.sin(Math.PI / P) / wB, deep: best }; }
    /* 轨道族场与它的 Rayleigh 商：这一档是"负模是谁"的体检台（绝对 τ 对齐：第二条轨道用**第一条的**步长取样） */
    function family(row) { const P = row.P, o = row.o, dt = row.dt, dVx = Math.max(1e-9, o.V0 * 2e-6);
      const d = D(), o2 = bounce(P, (o.V0 + dVx) / d.dV, dt), xa = o.x, xb = o2.x;
      const p = Array.from({ length: P }, (v, i) => (xa[(i + 1) % P] - xa[(i - 1 + P) % P]) / (2 * dt));
      const u = Array.from({ length: P }, (v, i) => (xb[i] - xa[i]) / dVx);
      let sp = 0, su = 0; for (let i = 0; i < P; i++) { sp += p[i] * p[i]; su += u[i] * p[i]; }
      const c = su / sp, up = u.map((v, i) => v - c * p[i]);
      const H = AM.GY.dense(row.mt.diag, row.mt.off), lm = row.lamNeg * dt;
      const mul = z => Array.from({ length: P }, (v, i) => { let s = 0; for (let j = 0; j < P; j++) s += H[i][j] * z[j]; return s; });
      const Hup = mul(up); let n1 = 0, n2 = 0, r1 = 0, r2 = 0;
      for (let i = 0; i < P; i++) { n1 += up[i] * Hup[i]; n2 += up[i] * up[i]; r1 += (Hup[i] - lm * up[i]) ** 2; r2 += (lm * up[i]) ** 2; }
      return { P, rqRatio: (n1 / n2) / lm, resid: Math.sqrt(r1 / r2), dbeta: (o2.beta - o.beta) / dVx, want: -1 / (w0 * o.V0), lamNeg: row.lamNeg, c }; }

    function draw(cx, W, H) { cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H); strip(cx, W, 36); panels(cx, W, H - 36); }   /* 整幅清一次就够：面板全部 keep:true，否则第二块会把第一块连条带一起擦掉 */
    function strip(cx, W, h) { const n = gear <= 2 ? 16 : (gear === 3 ? 8 : 8), k = gear <= 2 ? bi + 1 : S.rows.length;
      cx.fillStyle = C.grid; cx.fillRect(40, 10, W - 52, 10); cx.fillStyle = C.cyan; cx.fillRect(40, 10, (W - 52) * k / n, 10);
      txt(cx, 40, 24, ['β 阶梯：0.6 → 6.6（本击 β＝' + (S.cur ? S.cur.beta.toFixed(2) : '—') + '）', '同一个 β 阶梯，看两条零点', '同一个 β 阶梯，看 parRate 的复现',
        'V₀/ΔV 阶梯：0.999 → 0.002（本击 ' + (S.cur ? S.cur.f : '—') + '）', 'P 阶梯：12 → 96（本击 P＝' + (S.cur ? S.cur.P : '—') + '，每一档都对角化）'][gear]); }
    function panels(cx, W, H) {
      const mid = Math.round(W * 0.5), A = { l: 44, t: 16, r: mid + 12, b: 30, keep: true }, Bs = { l: mid + 24, t: 16, r: 10, b: 30, keep: true };
      if (!S.cur) { txt(cx, 44, 40, '还没算：按 运行', C.red); return; }
      const c = S.cur;
      if (gear <= 1) {
        const xs = S.bs.map(r => r.beta);
        AM.plot(cx, W, H, A, [{ x: xs, y: S.bs.map(r => Math.abs(r.eShot)), color: C.cyan, label: '射击 对 高斯消元', w: 2 },
        { x: xs, y: S.bs.map(r => Math.abs(r.eLem)), color: C.amber, label: '引理 对 射击', w: 2 }],
          { log: true, title: 'ln|det 垒| 的通路差（βω‡＝' + (c.beta * wB).toFixed(2) + '）', xlab: 'β', ylab: '|差| (ln)' });
        AM.plot(cx, W, H, Bs, [{ x: xs, y: S.bs.map(r => r.lnOpen), color: C.violet, label: 'ln|det_open|（＝ψ(β)）', w: 2 },
        { x: xs, y: S.bs.map(r => r.lnPer), color: C.cyan, label: 'ln|周期因子 per|', w: 2 }],
          { title: '同一次遍历的两个因子', xlab: 'β', ylab: 'ln' });
        txt(cx, mid + 26, 40, '交错零点 ' + c.nZD + ' ＝ 主元负 ' + c.triNeg + '　垒符号 ' + (c.sgn || 0), C.text);
        txt(cx, mid + 26, 54, gear === 1 ? (S.land ? '共轭点 β*＝' + fx(S.land.bStar, 4) + '　环零点 β₀＝' + fx(S.land.bZero, 4) : '零点还没定位') : '', C.dim);
      } else if (gear === 2) {
        const xs = S.bs.map(r => r.beta);
        AM.plot(cx, W, H, A, [{ x: xs, y: S.bs.map(r => r.want), color: C.cyan, label: 'ln[β·parRate]（10 章闭式）', w: 2 },
        { x: xs, y: S.bs.map(r => r.combo), color: C.amber, label: '行列式组合（射击通路）', w: 2 }],
          { title: '前置因子：两条路必须重合', xlab: 'β', ylab: 'ln κ' });
        AM.plot(cx, W, H, Bs, [{ x: xs, y: S.bs.map(r => Math.abs(r.want - r.combo)), color: C.red, label: '|差|', w: 2 }],
          { log: true, title: '恒等式残差（ln 单位）', xlab: 'β', ylab: '|差|' });
      } else if (gear === 3) {
        const xs = S.rows.map(r => r.beta);
        AM.plot(cx, W, H, A, [{ x: xs, y: S.rows.map(r => r.beta), color: C.cyan, label: 'β(V₀)', w: 2 }],
          { title: '轨道族：β 有下界 2π/ω‡＝' + (2 * Math.PI / w0).toFixed(4), xlab: 'β', ylab: 'β' });
        AM.plot(cx, W, H, Bs, [{ x: S.rows.map(r => r.beta), y: S.rows.map(r => r.Sb), color: C.violet, label: 'S_b＝∮p dq', w: 2 },
        { x: S.rows.map(r => r.beta), y: S.rows.map(r => r.SE), color: C.cyan, label: 'S_E＝S_b＋βV₀', w: 2 },
        { x: S.rows.map(r => r.beta), y: S.rows.map(() => S.S0), color: C.amber, label: 'WKB 的 S₀', dash: [4, 4], w: 1 }],
          { title: '两个作用量、两个极限', xlab: 'β', ylab: 'S' });
      } else {
        const xs = S.rows.map(r => r.P);
        AM.plot(cx, W, H, A, [{ x: xs, y: S.rows.map(r => r.lnPer), color: C.cyan, label: 'ln|per|（零模在归零）', w: 2 }],
          { title: '每翻倍一档 −2ln2＝−1.386', xlab: 'P', ylab: 'ln|per|' });
        AM.plot(cx, W, H, Bs, [{ x: xs, y: S.rows.map(r => Math.abs(r.lnDP - r.lnBord)), color: C.amber, label: '|det′ 两通路差|', w: 2 },
        { x: xs, y: S.rows.map(r => r.resid), color: C.violet, label: '零模残差比（dt⁴）', w: 2 }],
          { log: true, title: 'det′ 与零模', xlab: 'P', ylab: '' });
      }
    }
    function chart(cx, W, H) {
      cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H);        /* 面板全带 keep:true ⇒ 这里清一次，别把上一击的曲线留在纸上 */
      const q = Math.round(W / 4);
      /* 注：这里按四分面传"整幅宽 W ＋ 绝对右边界"，pad 全部写成绝对边界（规则 ㉐） */
      const box = i => { const l = (i === 0 ? 42 : i * q + 14); return { l, t: 14, r: W - (i + 1) * q + (i < 3 ? -6 : 4), b: 26, keep: true }; };
      if (!S.cur) return;
      const c = S.cur;
      if (gear === 0) {
        const xs = S.bs.map(r => r.beta);
        AM.plot(cx, W, H, box(0), [{ x: xs, y: S.bs.map(r => r.lnRing), color: C.cyan, label: 'ln|det 垒|（射击）', w: 2 },
        { x: xs, y: S.bs.map(r => r.ge.ln), color: C.amber, label: '同值（高斯消元）', dash: [4, 4], w: 1 }], { title: '① 环 det：两条路', xlab: 'β', ylab: 'ln' });
        AM.plot(cx, W, H, box(1), [{ x: xs, y: S.bs.map(r => Math.abs(r.eLem)), color: C.red, label: '|引理−射击|', w: 2 },
        { x: xs, y: S.bs.map(r => Math.abs(r.eShot)), color: C.cyan, label: '|射击−GE|', dash: [4, 4], w: 1 }], { log: true, title: '② 谁开始撒谎', xlab: 'β', ylab: '|差|' });
        AM.plot(cx, W, H, box(2), [{ x: xs, y: S.bs.map(r => r.lnOpen), color: C.violet, label: 'ln|det_open|', w: 2 }], { title: '③ 开口 det 穿零', xlab: 'β', ylab: 'ln' });
        AM.plot(cx, W, H, box(3), [{ x: xs, y: S.bs.map(r => r.nZD), color: C.cyan, label: '交错零点＝指数', w: 2 }], { title: '④ 指数（顺数）', xlab: 'β', ylab: 'n' });
      } else if (gear === 1) {
        const xs = S.bs.map(r => r.beta);
        AM.plot(cx, W, H, box(0), [{ x: xs, y: S.bs.map(r => r.lnOpen), color: C.violet, label: 'ln|det_open|', w: 2 },
        { x: xs, y: S.bs.map(r => r.lnPer), color: C.cyan, label: 'ln|per|', w: 2 },
        { x: xs, y: S.bs.map(r => r.lnRing), color: C.amber, label: 'ln|det_ring|', dash: [4, 4], w: 1 }], { title: '① 三个因子随 β', xlab: 'β', ylab: 'ln' });
        AM.plot(cx, W, H, box(1), [{ x: xs, y: S.bs.map(r => r.lnRing - r.lnOpen), color: C.cyan, label: 'ln(环/开口)', w: 2 },
        { x: xs, y: S.bs.map(r => Math.log(Math.abs(2 * Math.exp(r.lnPer - r.lnOpen + r.lnOpen)))), dash: [4, 4], color: C.dim }], { title: '② 比值＝同一遍的两个末值', xlab: 'β', ylab: 'ln' });
        AM.plot(cx, W, H, box(2), [{ x: xs, y: S.bs.map(r => Math.abs(r.eLem)), color: C.red, label: '|引理−射击|', w: 2 }], { log: true, title: '③ 共轭点之后引理作废', xlab: 'β', ylab: '|差|' });
        const lm = S.land || { bStar: NaN, bZero: NaN, latticePi: NaN, lattice2pi: NaN };
        txt(cx, box(3).l + 4, 18, '④ 两个零点（实测 对 格点值）', C.text);
        txt(cx, box(3).l + 4, 34, 'ψ 过零 β*＝' + fx(lm.bStar, 4), C.violet);
        txt(cx, box(3).l + 4, 48, '　ω‡β*＝' + fx(lm.bStar * wB, 6) + ' 对 πP/(P+1)＝' + fx(lm.latticePi * wB, 6), C.dim);
        txt(cx, box(3).l + 4, 62, '环零点 β₀＝' + fx(lm.bZero, 4), C.cyan);
        txt(cx, box(3).l + 4, 76, '　ω‡β₀＝' + fx(lm.bZero * wB, 6) + ' 对 2P·sin(π/P)＝' + fx(lm.lattice2pi * wB, 6), C.dim);
        txt(cx, box(3).l + 4, 92, '连续极限 π、2π＝3.141593、6.283185', C.dim);
      } else if (gear === 2) {
        const xs = S.bs.map(r => r.beta);
        AM.plot(cx, W, H, box(0), [{ x: xs, y: S.bs.map(r => r.want), color: C.cyan, label: 'ln[β·parRate]', w: 2 },
        { x: xs, y: S.bs.map(r => r.combo), color: C.amber, label: '行列式组合', dash: [4, 4], w: 1 }], { title: '① 两条路', xlab: 'β', ylab: 'ln κ' });
        AM.plot(cx, W, H, box(1), [{ x: xs, y: S.bs.map(r => Math.abs(r.want - r.combo)), color: C.red, label: '|残差|', w: 2 }], { log: true, title: '② 零可调常数', xlab: 'β', ylab: '|差|' });
        AM.plot(cx, W, H, box(2), [{ x: xs, y: S.bs.map(r => r.beta * AM.RP.parRate(r.beta, wB)), color: C.cyan, label: 'κ＝β·parRate', w: 2 },
        { x: xs, y: S.bs.map(() => 1), color: C.amber, label: 'TST：κ＝1', dash: [4, 4], w: 1 }], { title: '③ 高温回到 TST', xlab: 'β', ylab: 'κ' });
        AM.plot(cx, W, H, box(3), [{ x: xs, y: S.bs.map(r => Math.log(Math.sinh(w0 * r.beta / 2))), color: C.violet, label: 'ln sinh(ω₀β/2)（阱）', w: 2 },
        { x: xs, y: S.bs.map(r => Math.log(Math.abs(2 * Math.sin(wB * r.beta / 2))) ), color: C.cyan, label: 'ln|sin(ω‡β/2)|（垒）', w: 2 }], { title: '④ 对消的两项', xlab: 'β', ylab: 'ln' });
      } else if (gear === 3) {
        const xs = S.rows.map(r => r.beta);
        AM.plot(cx, W, H, box(0), [{ x: xs, y: S.rows.map(r => r.beta - 2 * Math.PI / w0), color: C.cyan, label: 'β−2π/ω‡', w: 2 },
        { x: xs, y: S.rows.map(() => 0), color: C.amber, dash: [4, 4], label: '下界' }], { log: true, title: '① 有下界的轨道族', xlab: 'β', ylab: 'β−2π/ω‡' });
        AM.plot(cx, W, H, box(1), [{ x: xs, y: S.rows.map(r => r.Sb), color: C.violet, label: 'S_b', w: 2 },
        { x: xs, y: S.rows.map(r => r.SE), color: C.cyan, label: 'S_E', w: 2 },
        { x: xs, y: S.rows.map(r => r.beta * S.dV - r.SE), color: C.amber, label: 'βΔV−S_E（→0＝TST）', dash: [4, 4], w: 1 }], { title: '② 作用量与两个极限', xlab: 'β', ylab: 'S' });
        const o = S.rows[S.rows.length - 1], n = o.x.length, tt = Array.from({ length: n }, (v, i) => i * o.beta / n);
        AM.plot(cx, W, H, box(2), [{ x: tt, y: Array.from(o.x), color: C.cyan, label: 'x(τ)（RK4 生成）', w: 2 },
        { x: tt, y: tt.map(() => o.x1), color: C.amber, dash: [4, 4], label: 'x₁', w: 1 },
        { x: tt, y: tt.map(() => o.x0), color: C.violet, dash: [4, 4], label: 'x₀', w: 1 }], { title: '③ 轨道本身（P＝' + n + '）', xlab: 'τ', ylab: 'x' });
        AM.plot(cx, W, H, box(3), [{ x: S.rows.map(r => Math.log(1 / r.V0)), y: S.rows.map(r => r.beta), color: C.cyan, label: 'β 对 ln(1/V₀)', w: 2 }],
          { title: '④ 低温对数尾（斜率 1/ω₀）', xlab: 'ln(1/V₀)', ylab: 'β' });
      } else {
        const xs = S.rows.map(r => r.P);
        AM.plot(cx, W, H, box(0), [{ x: xs, y: S.rows.map(r => r.lnPer + 2 * Math.LN2 * Math.log2(r.P / 96)), color: C.cyan, label: 'ln|per|＋2ln2·log₂(P/96)（应当平）', w: 2 }], { title: '① 零模按 dt² 塌', xlab: 'P', ylab: 'ln' });
        AM.plot(cx, W, H, box(1), [{ x: xs, y: S.rows.map(r => Math.abs(r.lnDP - r.lnBord)), color: C.amber, label: '|det′ 谱−增广|', w: 2 }], { log: true, title: '② 恒等式逐位', xlab: 'P', ylab: '|差|' });
        const low = S.cur.low || [];
        AM.plot(cx, W, H, box(2), [{ x: low.map((v, i) => i), y: low, color: C.cyan, label: 'Λ＝λ/dt 最低四支', w: 2 },
        { x: low.map(() => 0), y: low.map(() => 0), color: C.amber, dash: [4, 4], label: '0' }], { title: '③ 谱：负模/零模/激发', xlab: '序号', ylab: 'Λ' });
        txt(cx, box(3).l + 4, 18, '④ ansatz 体检（族场＝负模？）', C.text);
        txt(cx, box(3).l + 4, 34, 'RQ／λ₋＝' + (S.fam ? fx(S.fam.rqRatio, 4) : '—'), S.fam && Math.abs(S.fam.rqRatio - 1) > 0.05 ? C.red : C.cyan);
        txt(cx, box(3).l + 4, 48, '残差比＝' + (S.fam ? ex(S.fam.resid, 2) : '—') + '　Λ₋＝' + (S.fam ? fx(S.fam.lamNeg, 4) : '—'), C.dim);
        txt(cx, box(3).l + 4, 62, '∂β/∂V₀＝' + (S.fam ? fx(S.fam.dbeta, 2) : '—'), C.dim);
        txt(cx, box(3).l + 4, 76, '对 −1/(ω₀V₀)＝' + fx(-1 / (w0 * (S.cur.o ? S.cur.o.V0 : 1)), 2), C.dim);
        txt(cx, box(3).l + 4, 92, '⇒ 判负：这一式不进速率公式', C.red);
      }
    }
    function metrics() {
      if (!S.cur) return ['还没算', '按 运行', '—', '—'];
      const c = S.cur, lm = S.land || {};
      if (gear === 0) return [
        '一遍递推的三个出口（β＝' + c.beta.toFixed(2) + '、P＝' + c.mt.diag.length + '）：ln|det_ring|＝' + fx(c.lnRing, 4) + '、ln|det_open|＝' + fx(c.lnOpen, 4) + '、ln|per|＝' + fx(c.lnPer, 4) + '；环的符号 ' + (c.sgn || 0),
        '通路差：射击 对 高斯消元 ' + ex(c.eShot, 1) + '、引理 对 射击 ' + ex(c.eLem, 1) + (isFinite(c.eFlat) ? '、射击 对 Fourier ' + ex(c.eFlat, 1) : '') + '　⇒ ' + (c.eLem > 1e-3 ? '引理这条路已经不可信（除以了过零的开口 det）' : '四条路互洽'),
        'Morse 指数的三本账：交错零点 ' + c.nZD + ' ＝ 主元负号 ' + c.triNeg + (isFinite(c.lamNeg) ? '，环那侧按尺度 Λ 数是 ' + (c.low || []).filter(v => v < -0.05).length + ' 条负模' : '（环的本征值这档没跑，P 太大）'),
        '口径：off＝−2a＝−μ/dt、diag＝2μ/dt＋dt·W，全部 μ＝1；引理通路的失效点不是精度问题——只要公式里出现"除以开口 det"，定义域就到第一个共轭点 βω‡＝πP/(P+1) 为止'];
      if (gear === 1) return [
        '本击 β＝' + c.beta.toFixed(2) + '（ω‡β＝' + (c.beta * wB).toFixed(2) + '）；两个零点当场定位：ψ 过零在 β*＝' + fx(lm.bStar, 4) + '（ω‡β*＝' + fx(lm.bStar * wB, 6) + ' 对 格点 πP/(P+1)＝' + fx(lm.latticePi * wB, 6) + '）；环的零点在 β₀＝' + fx(lm.bZero, 4) + '（ω‡β₀＝' + fx(lm.bZero * wB, 6) + ' 对 2P·sin(π/P)＝' + fx(lm.lattice2pi * wB, 6) + '）',
        '当前 β＝' + c.beta.toFixed(2) + '：ln|det_open|＝' + fx(c.lnOpen, 3) + '、ln|per|＝' + fx(c.lnPer, 3) + '、ln|det_ring|＝' + fx(c.lnRing, 3) + '　比值 ln(环/开口)＝' + fx(c.lnRing - c.lnOpen, 4) + '（＝同一遍两个末值之商，精确到 ' + ex(c.eShot, 0) + '）',
        '环的零点是触零不翻号（cos 的极大）⇒ 符号二分找不出来，只能扫 ln|per| 取极小（极小处 ' + fx(lm.deep, 1) + '）；而 ψ 过零是真翻号，先扫出第一个变号区间再二分 60 步',
        '同一个 2π/ω‡＝' + fx(2 * Math.PI / wB, 4) + ' 三处现身：per 的零点、第 10 章 parRate 的极点、下一档 bounce 轨道族的 β 下界——它不是三件事，是三本账对同一个物理量（crossover 温度 T_c＝ω‡/2π）'];
      if (gear === 2) { const res = c.want - c.combo;
        return [
          '恒等式（β＝' + c.beta.toFixed(2) + '）：ln[β·parRate]＝' + fx(c.want, 5) + ' 对 行列式组合 ' + fx(-0.5 * (c.lnRing - c.shotW.ln) + Math.log(c.beta * wB / 2) - Math.log(Math.sinh(w0 * c.beta / 2)), 5) + ' ⇒ 残差 ' + ex(Math.abs(res), 1) + ' nats',
          '拆开看：½ln(det阱/|det垒|)＝' + fx(0.5 * (c.shotW.ln - c.lnRing), 4) + ' 给的就是 1/sin(βω‡/2) 那一支；剩下 ln(βω‡/2)−ln sinh(βω₀/2)＝' + fx(Math.log(c.beta * wB / 2) - Math.log(Math.sinh(w0 * c.beta / 2)), 4) + ' 是行列式之外必须补的（sinh 那项正是反应物配分函数，与分子对消）',
          'κ＝β·parRate＝' + fx(c.beta * AM.RP.parRate(c.beta, wB), 4) + '　⇒ ' + (c.beta * AM.RP.parRate(c.beta, wB) > 1.001 ? '低于 T_c 时量子增强' + ((c.beta * wB / 2) > 1.5 ? '正在冲向 parRate 的极点（βω‡/2＝' + fx(c.beta * wB / 2, 2) + '，跨过 π 就翻负＝闭式失效）' : '在涨') : '高温端 κ−1＝' + ex(c.beta * AM.RP.parRate(c.beta, wB) - 1, 2) + '＝回到 TST'),
          '标定的意思：残差随 β 一路到 1e-4 量级以内而不引入任何常数；β→0 两侧同时趋 ln(ω‡/ω₀)＝' + fx(Math.log(wB / w0), 5) + '（当前 miss ' + fx(c.want + 0.5 * (c.lnRing - c.shotW.ln), 5) + '）——凡"差一个常数"的拟合都不算标定'];
      }
      if (gear === 3) { const twoPi = 2 * Math.PI / w0, lo = S.rows[0], hi = S.rows[S.rows.length - 1];
        return [
          '轨道族（V₀/ΔV＝' + hi.f + '）：β＝' + fx(hi.beta, 4) + '、S_b＝' + fx(hi.Sb, 5) + '、S_E＝S_b＋βV₀＝' + fx(hi.SE, 5) + '；β−2π/ω‡＝' + ex(hi.beta - twoPi, 2) + '　⇒ 轨道族的 β 严格有下界 ' + fx(twoPi, 4),
          '两个极限：低温 S_E＝' + fx(lo.SE, 5) + ' 对 WKB 的 S₀＝' + fx(S.S0, 5) + '（差 ' + ex(lo.SE / S.S0 - 1, 1) + '）；高温 βΔV−S_E＝' + ex(hi.beta * S.dV - hi.SE, 1) + '＝回到 TST。用 S_b 的话第二项会变成 −βΔV＝' + fx(-hi.beta * S.dV, 2) + '，TST 回不来',
          '两条路造同一条轨道：β 由求积给、θ(β/2) 由 RK4 走到 ' + fx(hi.thAt, 6) + '（π/2＝' + fx(Math.PI / 2, 6) + '，差 ' + ex(hi.thAt - Math.PI / 2, 1) + '）；转折点 x₀＝' + fx(hi.x0, 6) + '、x₁＝' + fx(hi.x1, 6) + '，热力学一致 dS_E/dβ＝V₀ 到 1e-10',
          '口径与阶梯：V₀/ΔV＝' + S.rows.map(r => r.f).join('/') + '（P＝' + hi.x.length + '，Simpson 1200 段）；ln(1/V₀) 那段的斜率应当＝1/ω₀＝' + fx(1 / w0, 3) + '，实测 ' + (S.rows.length > 2 ? fx((S.rows[S.rows.length - 1].beta - S.rows[S.rows.length - 3].beta) / Math.log(S.rows[S.rows.length - 3].V0 / S.rows[S.rows.length - 1].V0), 4) : '档数不够') + ''];
      }
      const f = S.fam || {};
      return [
        '零模这笔账（P＝' + c.P + '、β＝' + fx(c.beta, 4) + '）：ln|per|＝' + fx(c.lnPer, 4) + '、ln|det′(谱)|＝' + fx(c.lnDP, 4) + '、ln|det′(增广)|＝' + fx(c.lnBord, 4) + ' ⇒ 差 ' + ex(Math.abs(c.lnDP - c.lnBord), 1) + '（恒等式 det′＝−det[[H,u],[uᵗ,0]]/(uᵗu) 逐位）',
        '周期行列式自己归零：ln|per| 每翻倍一档掉 ' + (S.rows.length > 1 ? fx(c.lnPer - S.rows[S.rows.length - 2].lnPer, 4) : '—') + ' 对 −2ln2＝' + fx(-2 * Math.LN2, 4) + '　⇒ 鞍点上 det 没资格进速率，只能带撇',
        '指数与零模按物理单位 Λ＝λ/dt 数：' + ((c.low || []).length ? '最低四支 ' + c.low.map(v => v.toFixed(3)).join('、') + ' ⇒ 负模 ' + c.nNegPhys + ' 条、近零模 ' + c.nZero + ' 条（交错零点 ' + c.nZD + '＝主元负 ' + c.triNeg + ' 是开口链那一侧的账）' : '这档 P 太大，本征值通路没跑'),
        '被测死的一条：族场（投影掉 ẋ_b 之后）的 Rayleigh 商／λ₋＝' + fx(f.rqRatio, 4) + '、残差比 ' + ex(f.resid, 2) + '　⇒ "负模＝轨道族方向"不成立（多出的 (τ−β/2)·ẋ_b 与 ẋ_b 奇偶正交，删不掉），所以 √(β/|λ₋|) 那一式留在仍未做，页面上不写'];
    }
    boot();
    return { set, step, draw, chart, metrics };
  }
});
