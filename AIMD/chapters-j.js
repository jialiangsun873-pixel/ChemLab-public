/* 第 16 章：把周期盒放上 P 颗珠子。第 15 章末尾那句话是本章的全部动机——"经典 MD 的热容永远站在
   Dulong–Petit 那条平线上，它站不到 0.353 上去"。那一格用的是解析 Bose 因子，MD 本身仍是经典的。
   这一章不加新物理：把第 15 章那台盒子的每个原子换成 P 颗珠子（Feynman 环），量子就从天上掉下来。
   引擎是 engine.js 的 AM.PQ（它内嵌一台 AM.PH，所以 P=1 必须逐位退回第 15 章）。闭式写在引擎注释里：
     Ω²(k,p)=ω²(k)+ν²_p，ν_p=2ω_P sin(πp/P)，ω_P=P·k_BT/ħ（ħ=1）
     ⟨Y²⟩_珠均 = kT·Σ_p 1/Ω² → (1/2ω)coth(βω/2)；Ē = ω²⟨Y²⟩ = (2/N)⟨V⟩_珠均 → (ω/2)coth；n̄ = Ē/ω−1/2
   三条统计规矩是本章的地基：① 软模（ω≪γ）在纯 OU 平衡下要 t≈γ/ω² 才填满势能那一半 ⇒ 必须从正则抽样
   出发（AM.PQ.thermalDraw），并且用"同一条轨迹首末配对差"证明它确实是平稳的（只测爬升会放过坏初值）；
   ② 单模方差要几十个周期才自平均，误差棒一律由多条种子给，不写死 5 %；③ 一切"实测 vs 闭式"先问积分器
   要账：本站取 Ω_max·dt=0.02 ⇒ 数值频散 (Ωdt)²/24≈1.7×10⁻⁵。 */

const GM16 = ['双谱：ω(k) × Matsubara 梯', '有限-P 收敛与零点地板', '热容：把 15 章那句翻案', '布居 n̄ 与细致平衡', '局域模的量子地板'];
const KB6 = 3.16681e-6, FS6 = 0.0241888;                      /* k_B (Ha/K)、1 a.u. 时间 = 0.0241888 fs */

AM.register(16, {
  eyebrow: '第 16 章 · 量子化的浴',
  title: '把周期盒放上 P 颗珠子：热容怎么从 1.0 走回 0.353',
  intro: "第 15 章收尾留了一句话：热容那条曲线是 Bose 的（300 K 时 C/Nk=<b>0.353</b>），而经典 MD 只能站在 Dulong–Petit 的 1.0 上——不是积分器不准，是牛顿方程里没有 ħ。那一格的量子数是用<b>解析谱</b>算的，MD 自己够不着。这一章不加新物理，只做一件事：把同一台盒子的每个原子<b>换成 P 颗珠子</b>（Feynman 环），于是 N 个自由度变成 N·P 个，而量子全部来自珠簧 ω_P=P·k_BT/ħ（本站取 ħ=1）与它的双谱 Ω²(k,p)=ω²(k)+ν²_p，ν_p=2ω_P sin(πp/P)。<br>三件事先摆出来。<b>一、这台珠子机必须先退回上一站</b>：P=1 时加速度与能量对 AM.PH <b>逐位相同（0.0e+0）</b>，积分 50 步后仍只差 <b>1×10⁻¹³</b>；N·P 的质量加权 Hessian 与本征表 ω_a²+ν_p² 的残差，干净盒 <b>1.5×10⁻¹¹</b>（带顶口径）。<b>二、量子的账真的掉下来了</b>：带顶那一支（ħω/k_BT=6.0）的位形方差，经典只有量子值的 <b>0.30</b> 倍，而 P=8 的珠链实测到<b>有限-P 闭式的 0.870 ± 0.191（3σ，4 条种子）</b>、闭式本身到精确量子的比是 0.934——差的那 6～7 % 是 <b>1/P² 的格点亏缺，不是 MD 的错</b>。<b>三、翻案要付统计的代价</b>：一条轨迹的 Ē 带 <b>±25 % 的冻结模偏置</b>（同温两腿实测最大差 37 %）⇒ 两温度割线要把 C 压到 ±10 % 需要 ~50 条腿。所以本页只在<b>单一温度</b>上量 Ē（页面 4 条种子给实测/闭式 <b>1.07</b>，无头账把每条种子拉到 3×10⁴ a.u. 后是 <b>0.98～1.01</b>），把 C 作为这条被验过的曲线的斜率报出来：P=8 给 0.536、P=∞ 给 0.324，而经典恒等于 <b>1.000</b>。",
  demo: '珠链工作台：双谱与 Matsubara 梯、有限-P 的 1/P² 收敛、声子热容、布居与细致平衡、局域模的零点地板',
  caption: "上横条：左=每根世界线的质心（青点，p=0）与 P 颗珠子的均方根展宽（紫柱，它 ∝ 量子 ⟨u²⟩），右=0 号原子那一圈珠子。下左：本档主图（档 0 ω(k) 与几条 Ω(k,p)；档 1 比值 vs P；档 2 C(T) 三线＋实测点；档 3/4 逐支 n̄ 对 Bose 与经典）。下右：同框另一半（ν_p 梯对 2πp/βħ；经典/有限-P/量子三个数；C vs P；细致平衡因子或局域模包络）。下图四格：档 0=p=0 带＋ν_p/ω_max＋最 stiff 珠模形状＋Kronecker 残量与 ω_P；其余=闭式收敛＋误差÷1/P² 检验＋逐支实测比＋三个 lg 能量。底条四条读数（含误差棒来源与代价）。",
  steps: 1,
  formats: {
    mod: v => GM16[Math.max(0, Math.min(4, Math.round(v)))],
    N: v => '格点数 N=' + Math.round(v) + '（还是 15 章那台盒子；真正的自由度是 N·P）',
    P: v => '珠子数 P=' + Math.round(v) + ' ⇒ 自由度 ×' + Math.round(v) + '，ω_P=P·k_BT 随 T 变、不随 k 变',
    kk: v => '探针波数 k=' + (Math.round(v) * Math.PI / 30).toFixed(3) + ' a₀⁻¹（带边 π=3.142）',
    def: v => v < 2 ? '缺陷：无（等质量干净盒）' : '硬键 K′/K=' + (v / 2).toFixed(1) + ' ⇒ 带外局域模 ω/ω_max=' + (Math.sqrt(1 + Math.cosh(Math.log(Math.max(1e-9, v - 1)))) / 2).toFixed(3),
    g: v => '非谐 g=' + (v / 100).toFixed(3) + (v === 0 ? '（纯谐 ⇒ 本页所有 Bose 闭式覆盖本档）' : '（闭式只覆盖力常数层；实测照跑，越界处读数会自己说）'),
    T: v => 'T=' + Math.round(v) + ' K（k_BT=' + (v * KB6).toExponential(2) + ' Ha ⇒ P=16 时 ω_P=' + (16 * v * KB6).toExponential(2) + '）'
  },
  lesson: "\n<h2>珠子不是花活：它补的是牛顿方程里缺的那个 ħ</h2>\n<p>第 15 章那台盒子是<b>经典</b>的：每个模分到 k_BT，与频率无关，所以热容恒等于 1.000、与温度无关。要跳出这条平线只有两条路——要么把模换成量子谐振子（那就不是 MD 了），要么<b>把同一条世界线在虚时间里切成 P 段</b>：P 颗珠子用弹簧串成环，弹簧刚度由 ω_P=P·k_BT/ħ 定，于是「一条量子世界线」变成「一个经典环」，任何积分器都能跑。本站的约定写死在引擎里，因为这一层写错后面全错：珠子质量 μ=m/P（质心质量回到 m）、物理势进 H_P 的方式是 V/P，两者相除之后<b>加速度 = 全力/m + ω_P²·(珠环二阶差分)</b>——每颗珠子吃的是第 15 章那台盒子的<b>完整力</b>。这条约定的裁判不是文字，是第一道闸：<b>P=1 必须逐位退回 AM.PH</b>（加速度、能量三本账、50 步轨迹，实测 <b>0.0e+0 / 0.0e+0 / 1×10⁻¹³</b>）。</p>\n<table class=\"nums\"><thead><tr><th>本引擎的三条闭式（质量加权单位）</th><td>写法</td><td>P→∞ 的极限</td></tr></thead><tbody>\n<tr><th>位形方差（珠平均）</th><td>k_BT·Σ_p 1/Ω²_{a,p}</td><td>(1/2ω)coth(βħω/2)　—— 1/P² 收敛：<b>单模</b>误差比逐档 3.55/3.87/3.97/3.99/4.00（带平均混了不同 βω，要到 P≥32 才爬进渐近区）</td></tr>\n<tr><th>每模能量</th><td>ω²·⟨Y²⟩ = (2/N)⟨V⟩_珠均（位力）</td><td>(ħω/2)coth(βħω/2)，<b>经典 = k_BT</b></td></tr>\n<tr><th>布居</th><td>n̄ = ω⟨Y²⟩ − 1/2</td><td>1/(e^{βħω}−1)，经典给 k_BT/ħω − 1/2</td></tr>\n</tbody></table>\n<p>第二行那条位力等式值得单独说：它让能量档<b>不需要任何本征向量</b>——对二次型 ⟨qᵀHq⟩=2V 是恒等式，所以每模平均能量就是「珠平均的物理势能 ×2/N」。这不只是省代码：位形方差被软模的 1/ω² 拖累（一条轨迹里它们自平均不了），而能量按 ω² 加权后<b>每个模都贡献 ≈k_BT</b>，统计立刻变干净。</p>\n\n<h2>双谱：p=0 那一排不含 ħ，其余全是格点化</h2>\n<table class=\"nums\"><thead><tr><th>检查</th><td>本站实测</td></tr></thead><tbody>\n<tr><th>N·P 质量加权 Hessian 对角化 vs {ω_a²+ν_p²}</th><td>干净盒 <b>1.5×10⁻¹¹</b>（带顶口径）；硬键/轻杂质/±20 % 无序盒 <b>≤1.2×10⁻⁶</b>（本征值排序撞 Jacobi 60 扫的地板 ⇒ 明写不装精）</td></tr>\n<tr><th>质心支 ω_a 与 P 无关</th><td><b>0.0e+0</b>（P=1 与 P=32 的 N 支逐位相同）</td></tr>\n<tr><th>实珠模基矢（P 支）正交归一 / 完备</th><td><b>2.2×10⁻¹⁶ / 1.1×10⁻¹⁶</b></td></tr>\n<tr><th>ν₁ 对连续 Matsubara 2πk_BT</th><td>P=8、300 K：<b>5.817×10⁻³</b> vs <b>5.969×10⁻³</b>（低 2.5 % ⇒ 格点化刚开始偏）</td></tr>\n<tr><th>珠环质心 Q_j 的振动频率</th><td>p=1,2,3 三档第一次过零在 <b>0.2515</b> 个周期处（偏离 1/4 达 0.586 %，正是每周期 50 个采样步的半个分辨率；三档同值 ⇒ 偏差与 p 无关，是判据自己的尺子），而且<b>把非谐 g 开到 0.02 仍不动</b>（平移不变 ⇒ 物理力搬不动质心）</td></tr>\n</tbody></table>\n<p>最后一行是本站最喜欢的「免费」判据：把每颗珠子的质心当成一个坐标，它满足 Q̈_j=ω_P²(Q_{j−1}+Q_{j+1}−2Q_j)，与盒子内部、与非谐强度<b>完全无关</b> ⇒ 一条纯几何的 ν_p 实测。<b>激励形状要挑空间平均不为零的那一种</b>：本站第一版用纯格点波 sin(2π·3i/N)，每颗珠子内部自己相消 ⇒ 曲线平得像 bug，其实是根本没点着这个坐标。</p>\n\n<h2>软模填不满：这一章真正的坑</h2>\n<p>谐振链里 ω≪γ 的模，<b>势能那一半</b>要 t≈γ/ω² 才填满（动能那一半恒温器立刻给对）。本站带顶 ω=6.3×10⁻³、γ=0.05 ⇒ 1400 a.u. 就够；而带底 ω≈10⁻⁴ ⇒ 5×10⁶ a.u.，<b>一条轨迹里永远填不满</b>。后果不是噪声而是<b>系统偏低</b>：那种档位上实测/闭式能低到 0.73。解法不是「多跑一会儿」（跑不起），是<b>从平稳分布出发</b>：AM.PQ.thermalDraw 在 (空间模 a, 珠模 p) 这张 Kronecker 表里逐个抽 ⟨ξ²⟩=kT/Ω²、⟨ξ̇²⟩=kT，再配一对读判据——</p>\n<table class=\"nums\"><thead><tr><th>判据</th><td>本站读数（6 条种子配对）</td></tr></thead><tbody>\n<tr><th>抽到平稳 ⇒ 同一条轨迹首段与末段无系统差</th><td>P=8/32/16（T=300/300/100）：<b>−4.6 %±12.1 % / +5.9 %±6.7 % / −1.4 %±10.4 %</b></td></tr>\n<tr><th>位形全零起步 ⇒ 读数必须<b>爬</b>到同一点（收敛不靠初值）</th><td>四个 (P,T) 档：<b>1.015 / 0.980 / 1.018 / 0.991</b>（γ 调小到 0.005 才在窗口内爬满：t_eq=γ/ω²）</td></tr>\n<tr><th>恒温器自己：T=2⟨K⟩/((N−1)P·k_B)</th><td><b>299.1 K ± 0.59 %</b>（192 分量池化）⇒ 温度对了才谈得上别的</td></tr>\n</tbody></table>\n<p>两笔配套的账照旧：微正则 3000 步 ΔH/H ≤ <b>9.1×10⁻⁶</b>，开浴功账 (ΔE−ΣW)/E₀ = <b>2.0×10⁻⁶</b>；ε=0 时<b>全体系总动量守恒到 10⁻¹² 相对</b>——注意是「全部珠子之和」，<b>单颗珠子的动量不守恒</b>（珠簧在珠子之间搬动量）。本站一度把后者写成判据，于是被自己的实测打了个 FAIL：那是<b>期望值错</b>，不是代码错，而且这条 FAIL 顺手生出了上面那条 ν_p 判据。</p>\n\n<h2>有限-P：亏缺是 1/P²，且必须与 MD 的噪声分开记账</h2>\n<table class=\"nums\"><thead><tr><th>带顶模 ħω/k_BT=6.0，每条轨迹 60 个周期</th><td>P=4</td><td>P=8</td><td>P=16</td><td>T=100（P=8）</td></tr></thead><tbody>\n<tr><th>实测 / 有限-P 闭式</th><td>1.075±4.2 %</td><td>0.995±10.9 %</td><td>1.014±9.5 %</td><td>1.052±4.3 %</td></tr>\n<tr><th>有限-P 闭式 / 精确量子</th><td><b>0.773</b></td><td>0.925</td><td>0.980</td><td>0.629</td></tr>\n<tr><th>经典 / 精确量子</th><td colspan=4><b>0.30</b>（300 K）｜<b>0.10</b>（100 K）—— 差 3.3 倍与 10 倍，全是零点运动</td></tr>\n</tbody></table>\n<p>读法只有一条：<b>第一行是 MD 的账（对闭式，误差棒来自种子），第二行是 P 的账（对精确量子）</b>。把第二行那 6～8 % 当成「MD 不准」是最容易犯的错——它在 P=4 时高达 23 %，与 MD 一点关系都没有。门槛也好记：<b>P 要超过带顶的 Matsubara 序号 ω_max/(2πk_BT)</b>，越过之后误差按 1/P² 收。</p>\n\n<h2>热容：能量被零点运动抬到均分线之上，斜率却掉到 1 之下</h2>\n<p>第 15 章那句「经典 MD 站不到 0.353 上去」现在在同一台机器上被翻案了，但方向要说准：<b>RP 的每模平均能量不是低于 k_BT，而是远高于它</b>（零点能撑起来的）——T=300 K、P=8 实测 Ē/(k_BT)=<b>2.394±0.586</b>，闭式给 2.227、P=∞ 给 2.342，而经典均分恒等于 1.000。真正掉到 1 之下的是<b>斜率</b>：C/Nk_B（对同一条 Ē(T) 曲线取 ±5 %T 中心差分）在 P=8 给 <b>0.536</b>、P=∞ 给 <b>0.324</b>。<br>两个口径必须钉死（第 15 章的教训）：① 这条 0.324 是 <b>N=24 盒去掉被钉住的质心、对 23 支格点求和</b>，第 15 章那条 0.353 是 N=48 的解析谱 ⇒ 差的是格点数，不是物理；② 本站<b>不</b>用两条温度腿直接量 C——腿间最大差实测 <b>37 %</b>，要把割线压到 ±10 % 得 ~50 条腿。所以页面把 C 标成「这条被 MD 验过的曲线的斜率」，而不是「MD 量的 C」。逐 (P,T) 档的实测/闭式是 0.979 / 0.996 / 1.013 / 0.975 / 1.004（±3～11 %）。</p>\n<p>C(T) 的形状仍把维度写在脸上：0.044（80 K）→ 0.324（300 K）→ 0.891（1200 K）→ 1（高温平线）；一维的线性低温段来自 g(ω)∝ω⁰。</p>\n\n<h2>布居与细致平衡：什么时候 n̄ 是可测的</h2>\n<p>n̄=ω⟨Y²⟩−1/2 只有在 βω=O(1) 的那支才可测（此处 Bose 给 <b>0.73</b>，与本站同量级），能干净地对上；但在 βω≫1 处它是<b>不可测</b>的：Bose 值 e^{−23.5}≈6×10⁻¹¹，而 RP 的位形涨落本身就低估（P=16 时闭式只有纯零点值的 0.806）⇒ <b>实测 n̄ 直接变成负数</b>（页面上就印着 −0.021、−0.092 这种读数）。这不是 bug，是可测范围的边界，页面上明写：<b>βω≫1 处本站只能给 n̄ 的上界</b>，(n̄+1)/n̄ 那个发散比不在能量程内。同理，细致平衡因子 √((n̄+1)/n̄)（反/自斯托克斯强度比）只在 βω≲2 的支上有意义。</p>\n\n<h2>局域模的量子地板（还第 11 章那笔 θ_vib 债）</h2>\n<p>第 11 章量到 θ_vib=ħω/k_B=3151 K ⇒ 253 K 的经典键振幅只有零点振幅的 <b>0.401</b> 倍；当时那是<b>外部换算</b>。现在同一件事由珠链当场给出：带外那一支（拖 def 加一根硬键 K′/K）ω/ω_max>1 ⇒ βω 全带最大 ⇒ 它是<b>最后才被冻住</b>的一支；T→0 时 ⟨Y²⟩→1/(2ω_local) 而不是 →0，格点 i 上的实际位移幅是 |v_i|√(⟨Y²⟩/m_i)（档 4 右下格画的就是这条包络）。这一支的<b>弛豫时间</b>是第 15 章 τ_vib 能隙阶梯的量子版——本站没有把它算出来（要实时间关联，见下）。</p>\n\n<h2>这一章没做什么</h2>\n<div class=\"note\">一、只量<b>静态二阶矩</b>：没有 staging/Piggyback 变量、没有实时间 RPMD 流–流关联、没有动力学生速率 ⇒ 页面上不出现任何 s⁻¹。二、浴是<b>一维标量链</b>的珠链：没有横波、没有偏振简并、没有真正的三维 Debye。三、非谐 g 只是「覆盖范围」的开关（闭式属力常数层），g&gt;0 时页面上的 Bose 线不再被保证。四、质心被每步钉掉 ⇒ 带平均对 N−1 支，这条在每档读数里都写明。五、<b>ε=2×10⁻⁵ 的基座是必需的</b>：ε=0 时那条空间均匀支的位置方差无穷，抽不了也读不了。六、P 的上限由 ω_P=P·k_BT 决定（dt∝1/P ⇒ 代价 ∝P²）：闭式曲线跑到 P=64，MD 跑到 P=32。</div>\n\n<h2>下一步</h2>\n<p>① <b>把 τ_vib 接到量子浴上</b>：同一支局域模、同一台珠链，量实时间的能量自相关 ⇒ 那才是第 11 章那笔债的完整还法。② <b>把第 10 章的温度墙搬进盒子</b>：ω‡/2π 与 ω_max/(2πk_BT) 是两条独立出现的「P/墙」判据，值得一张合并图。③ <b>把 C 直接量出来</b>：要 ~50 条腿（或换能量涨落估计量），届时「斜率」就不用借闭式的光了。</p>\n",
  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let N = Math.round(cfg.N === undefined ? 36 : cfg.N);
    let PP = Math.round(cfg.P === undefined ? 16 : cfg.P);
    let k0 = Math.round(cfg.kk === undefined ? 22 : cfg.kk) * Math.PI / 30;
    let dh = (cfg.def === undefined ? 0 : cfg.def) / 2;      /* <1 ⇒ 无缺陷；≥1 ⇒ K′/K = dh */
    let gh = (cfg.g === undefined ? 0 : cfg.g) / 100;
    let TT = cfg.T === undefined ? 300 : cfg.T;
    const EPS = 2e-5;                                         /* 基座：把声学带下端从 0 抬起 ⇒ 零模可抽、可谈方差 */
    let t = 0, MS = null, CL = null, CLkey = '';

    const opt = over => Object.assign({ N: N, K: 0.02, m: 2000, P: PP, T: TT, g: gh, eps: EPS, Kp: dh >= 1 ? 0.02 * dh : 0 }, over || {});
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const mean = a => a.length ? a.reduce((x, y) => x + y, 0) / a.length : NaN;
    const sem = a => { if (a.length < 2) return NaN; const m = mean(a); return Math.sqrt(a.reduce((s, x) => s + (x - m) * (x - m), 0) / (a.length - 1) / a.length); };

    /* ---------------- 闭式层：只随参数变 ⇒ 缓存（规矩⑳） ---------------- */
    function closes() {
      const key = [gear, N, PP, k0.toFixed(4), dh.toFixed(2), gh.toFixed(3), TT].join('|');
      if (CL && key === CLkey) return CL;
      CLkey = key;
      const b = new AM.PQ(opt()), ws = b.box.modes(N).sorted, wmax = b.box.wMax(), kT = b.kT;
      const kw = b.ks(Math.max(1, Math.min(Math.floor(N / 2) - 1, Math.round(k0 * N / (2 * Math.PI))))), wk = b.wk(kw);
      const lad = []; for (let p = 0; p < PP; p++) lad.push(b.nu(p));
      const wsf = ws.slice(1);                                 /* 质心被每步钉住 ⇒ 带平均只对 N−1 支；它对 Ē 的贡献本来就 ≈kT */
      const avg = f => mean(wsf.map(f));
      /* 探针向量：干净盒用解析傅里叶，缺陷盒一律 Jacobi（否则探针不是本征态 ⇒ 读数会串模） */
      let vec = null, locv = null, ov = 1;
      if (dh < 1 && gh === 0) vec = b.fourier(kw);
      else {
        const e = AM.jacobi(b.box.dyn(), N), idx = e.values.map((v, i) => i).sort((x, y) => e.values[y] - e.values[x]);
        let best = idx[0], bo = -2;
        for (const a of idx) { let c1 = 0, s1 = 0, c2 = 0, s2 = 0; for (let i = 0; i < N; i++) { c1 += e.vectors[a][i] * Math.cos(kw * i); s1 += e.vectors[a][i] * Math.sin(kw * i); c2 += Math.cos(kw * i) ** 2; s2 += Math.sin(kw * i) ** 2; } const o = (c1 * c1) / Math.max(c2, 1e-30) + (s1 * s1) / Math.max(s2, 1e-30); if (o > bo) { bo = o; best = a; } }
        vec = Float64Array.from(e.vectors[best]); ov = bo;
        const top = idx[0]; locv = { v: Float64Array.from(e.vectors[top]), w: Math.sqrt(Math.max(0, e.values[top])), n: top };
      }
      let jac = null;
      if (N * PP <= 64) {
        const e = AM.jacobi(b.dynNP().map(r => Array.from(r)), N * PP).values.map(x => Math.sqrt(Math.max(0, x))), cf = b.bandNP(ws);
        let w = 0; for (let i = 0; i < cf.length; i++) w = Math.max(w, Math.abs(e[i] - cf[i]) / wmax);
        jac = { res: w, n: N * PP };
      }
      CL = { b: b, ws: ws, wsf: wsf, nmode: wsf.length, wmax: wmax, kT: kT, kw: kw, wk: wk, lad: lad, avg: avg, vec: vec, loc: locv, jac: jac, ov: ov };
      return CL;
    }

    /* ---------------- MD 层：一条种子一条种子地攒 ---------------- */
    function plan() {                                          /* 每档要量的支 */
      const L = closes(), out = [];
      if (gear === 3) {
        const ev = AM.jacobi(L.b.box.dyn(), N);
        for (let j = 1; j <= 7; j++) {
          const n = Math.max(1, Math.min(N - 1, Math.round(j * (N / 2 - 1) / 7) * 2));
          const kw = L.b.ks(n), w = L.b.wk(kw);
          out.push({ v: (dh < 1 && gh === 0) ? L.b.fourier(kw) : Float64Array.from(ev.vectors[n]), w: w, k: kw });
        }
      } else if (gear === 4 && L.loc) out.push({ v: L.loc.v, w: L.loc.w, k: L.ws[L.loc.n] });
      else out.push({ v: L.vec, w: L.wk, k: L.kw });
      return out;
    }
    function probeVecs() { return plan(); }
    function newMS() {
      const L = closes();
      return { b: null, seed: 0, seeds: PP >= 32 ? 3 : 4, dt: L.b.dtStab(0.02),
        legs: [], n: 0, x2: 0, E: 0, Tread: 0, W: 0, E0: 0, steps: 0, done: false, Tv: TT };
    }
    function freshLeg() {
      const L = closes();
      MS.Tv = TT;                                              /* 档 2 也只在单一温度上测：两温度割线的方差被冻结模吃掉（见 m1 的散布） */
      MS.b = new AM.PQ(opt({ T: MS.Tv, seed: 7000 + MS.seed * 977 })); MS.b.thermalDraw(1);
      MS.E0 = MS.b.energy().E; MS.W = 0; MS.n = 0; MS.x2 = 0; MS.E = 0; MS.Tread = 0; MS.steps = 0;
      MS.cur = probeVecs();
      for (const m of MS.cur) { m.sum = 0; m.c = 0; }
      MS.dt = MS.b.dtStab(0.02);
    }
    /* 每帧预算按最慢的机器定：一次 单步 的步数反比于自由度（192 → 312 步 ≈ 50 ms Node / 150 ms Chromium） */
    const HITS = () => Math.max(100, Math.min(400, Math.round(60000 / (N * PP))));
    const OSKIP = 3;                                            /* OU 每 3 步一次：c 按累计时长取 ⇒ 便宜 3 倍且仍精确 */
    const NEED = () => 2000;                                    /* 一条种子的采样数 ⇒ 10000 步 ≈ 1.2×10⁴ a.u. ≈ 10 个周期 */
    function stepBuild() {
      if (!MS || MS.done) return;
      if (!MS.b) freshLeg();
      const b = MS.b, dt = MS.dt, gam = 0.05, w = HITS();
      for (let s = 0; s < w; s++) {
        b.step(dt); t += dt; MS.steps++;
        if (s % OSKIP === OSKIP - 1) MS.W += b.thermostate(dt * OSKIP, gam);   /* 每 OSKIP 步一次，c 按累计时长取 ⇒ 精确且省 3 倍 */
        b.depolarize();                                        /* 钉住每颗珠子的质心：那支的周期 ~10⁶ a.u.，一条轨迹里既不平衡也不自平均 */
        if (s % 5 === 0) {
          MS.n++; MS.E += b.energyPerMode() * b.N / (b.N - 1);
          let k = 0; for (let i = 0; i < b.N * b.P; i++) k += 0.5 * b.mu[i] * b.v[i] * b.v[i];
          MS.Tread += 2 * k / ((b.N - 1) * b.P) / KB6;
          for (const m of MS.cur) m.sum += b.modalX2(m.v), m.c++;
        }
      }
      if (MS.n >= NEED()) {
        const L = closes(), x2m = MS.cur.map(m => m.sum / m.c);
        MS.legs.push({ T: MS.Tv, E: MS.E / MS.n, x2: x2m, x2ref: x2m[0], mets: MS.cur.map((m, i) => ({ w: m.w, k: m.k, x2: x2m[i] })), Tread: MS.Tread / MS.n, W: MS.W, E0: MS.E0, steps: MS.steps, seed: MS.seed });
        MS.seed++; MS.b = null;
        if (MS.seed >= MS.seeds) MS.done = true;
      }
    }
    function build(reset) { if (reset) { t = 0; MS = newMS(); } CL = null; closes(); }
    function sum() {
      const L = closes(), legs = MS.legs, g = f => legs.map(f).filter(v => isFinite(v));
      const o = { L: L, n: legs.length, seeds: MS.seeds };
      o.E = mean(g(f => f.E)); o.Ee = sem(g(f => f.E));
      { const a = g(f => f.E); o.spread = a.length > 1 ? (Math.max.apply(null, a) - Math.min.apply(null, a)) / mean(a) : NaN; }
      o.Tread = mean(g(f => f.Tread)); o.Treade = sem(g(f => f.Tread));
      o.x2 = mean(g(f => f.x2ref)); o.x2e = sem(g(f => f.x2ref));
      o.cfX2 = AM.PQ.rpX2(L.wk, TT, PP); o.qX2 = AM.PQ.x2q(L.wk, TT); o.clsX2 = L.kT / L.wk / L.wk;
      o.cfE = AM.PQ.rpE(L.wk, TT, PP); o.qE = AM.PQ.Eq(L.wk, TT);
      o.bandCF = L.avg(w => AM.PQ.rpE(w, TT, PP)); o.bandQ = L.avg(w => AM.PQ.Eq(w, TT));   /* 与实测同：只对 N−1 支 */
      if (legs.length && legs[0].mets) {
        const nm = legs[0].mets.length; o.modes = [];
        for (let i = 0; i < nm; i++) {
          const a = [], w = legs[0].mets[i].w, kk2 = legs[0].mets[i].k;
          for (const f of legs) if (f.mets && isFinite(f.mets[i].x2)) a.push(f.mets[i].x2);
          o.modes.push({ w: w, k: kk2, x2: mean(a), x2e: sem(a), cf: AM.PQ.rpX2(w, TT, PP), q: AM.PQ.x2q(w, TT) });
        }
      }
      o.deficit = o.E / L.kT; o.deficite = o.Ee / L.kT;                        /* 能量赤字：经典恒等于 1 */
      o.Ccf = cCurve(TT, PP); o.Cq = cExact(TT);
      return o;
    }

    /* 热容口径：本站量的是"割线" C=(Ē(1.3T)−Ē(0.7T))/(0.6T)，所以三条参考线全部用同一定义（规矩⑬） */
    function cCurve(T, P) { const L = closes(); return mean(L.wsf.map(w => (AM.PQ.rpE(w, 1.05 * T, P) - AM.PQ.rpE(w, 0.95 * T, P)) / (0.1 * T) / KB6)); }
    function cExact(T) { const L = closes(); return mean(L.wsf.map(w => (AM.PQ.Eq(w, 1.05 * T) - AM.PQ.Eq(w, 0.95 * T)) / (0.1 * T) / KB6)); }

    /* ---------------- 上横条：珠环实景 ---------------- */
    function strip(ctx, W, H) {
      const y = 8, h = 118;
      AM.frame(ctx, W, H, { l: 10, t: y, r: 10, b: H - y - h });
      const L = CL, b = MS.b, x0 = 26, x1 = W - 96, base = y + 62, ih = 42;
      txt(ctx, 14, y + 6, '实景：左=全体珠子的质心链（青点）与每根世界线的均方根展宽（紫柱）；右=0 号原子那一圈 P 颗珠子', C.amber);
      const cx = W - 46, cy = base, R = 30;
      ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.arc(cx, cy, R, 0, 7); ctx.stroke();
      if (!b) {
        txt(ctx, x0, base - 6, '本档不需要跑：0 号档只算闭式（拖到 1/2/3/4 就有线）', C.text);
        for (let j = 0; j < PP; j++) { const a = 2 * Math.PI * j / PP - Math.PI / 2; ctx.fillStyle = C.purple; ctx.beginPath(); ctx.arc(cx + R * Math.cos(a), cy + R * Math.sin(a), 2.4, 0, 7); ctx.fill(); }
        txt(ctx, cx - 24, cy + R + 6, 'site 0 的环', C.text);
        return;
      }
      const cen = new Float64Array(N), wid = new Float64Array(N);
      for (let i = 0; i < N; i++) {
        let s = 0, s2 = 0; for (let j = 0; j < PP; j++) { const q = b.q[j * N + i]; s += q; s2 += q * q; }
        cen[i] = s / PP; wid[i] = Math.sqrt(Math.max(0, s2 / PP - cen[i] * cen[i]));
      }
      let mx = 1e-30; for (let i = 0; i < N; i++) mx = Math.max(mx, Math.abs(cen[i]) + wid[i]);
      const sc = ih / mx;
      ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.moveTo(x0, base); ctx.lineTo(x1, base); ctx.stroke();
      for (let i = 0; i < N; i++) {
        const x = x0 + (x1 - x0) * i / (N - 1);
        ctx.strokeStyle = 'rgba(172,147,255,0.45)'; ctx.beginPath();
        ctx.moveTo(x, base - (cen[i] + wid[i]) * sc); ctx.lineTo(x, base - (cen[i] - wid[i]) * sc); ctx.stroke();
        ctx.fillStyle = C.cyan; ctx.fillRect(x - 1.5, base - 1.5 - cen[i] * sc, 3, 3);
      }
      ctx.strokeStyle = C.green; ctx.lineWidth = 1.4; ctx.beginPath();
      for (let i = 0; i < N; i++) { const x = x0 + (x1 - x0) * i / (N - 1), yy = base - cen[i] * sc; if (!i) ctx.moveTo(x, yy); else ctx.lineTo(x, yy); }
      ctx.stroke(); ctx.lineWidth = 1;
      let m2 = 1e-30; for (let j = 0; j < PP; j++) m2 = Math.max(m2, Math.abs(b.q[j * N]));
      for (let j = 0; j < PP; j++) {
        const a = 2 * Math.PI * j / PP - Math.PI / 2, rr = R + 14 * b.q[j * N] / m2;
        ctx.fillStyle = j === 0 ? C.amber : C.purple; ctx.beginPath(); ctx.arc(cx + rr * Math.cos(a), cy + rr * Math.sin(a), j === 0 ? 3.4 : 2.2, 0, 7); ctx.fill();
      }
      txt(ctx, x0, base + ih + 8, '展宽 ∝ 单颗珠子的量子涨落：ε=0 的干净盒里它是经典随机游走；开 ε 与 P 之后它落在 (1/2ω)coth 上', C.text);
      txt(ctx, x1, y + 6, 't=' + (t * FS6).toFixed(1) + ' fs｜步 ' + MS.steps + '｜种子 ' + Math.min(MS.seed + (MS.done ? 0 : 1), MS.seeds) + '/' + MS.seeds + (MS.b ? '｜本条 T=' + MS.Tv.toFixed(0) + ' K' : ''), C.text, 'right');
    }

    /* ---------------- 主面板 ---------------- */
    function panels(ctx, W, H) {
      const y = 132, S = sum(), L = CL, split = Math.round(W * 0.55);
      if (gear === 0) {
        const x = []; for (let n = 1; n <= Math.floor(N / 2); n++) x.push(L.b.ks(n));
        const ser = [{ x: x, y: x.map(k => L.b.wk(k)), color: C.cyan, label: 'ω(k)=p=0（与 P 无关）' }];
        for (const p of [1, Math.max(2, Math.round(PP / 6)), Math.max(3, Math.round(PP / 2))]) if (p < PP) ser.push({ x: x, y: x.map(k => L.b.Omega(L.b.wk(k), p)), color: p === 1 ? C.green : C.purple, label: 'Ω(k,p=' + p + ')' });
        AM.plot(ctx, W, H, { l: 10, t: y, r: W - split + 6, b: 8, keep: true }, ser, { xlabel: 'k ⇒', ylabel: 'ω (a.u.)' });
        AM.plot(ctx, W, H, { l: split + 14, t: y, r: 10, b: 8, keep: true }, [
          { x: L.lad.map((v, i) => i), y: L.lad, color: C.amber, label: 'ν_p（格点化 Matsubara）' },
          { x: L.lad.map((v, i) => i), y: L.lad.map((v, i) => 2 * Math.PI * i * L.kT), color: C.green, label: '2πp/βħ（连续极限）' }], { xlabel: '珠模 p ⇒' });
        txt(ctx, split + 16, y + 4, 'p≪P 时两条重合 ⇒ 珠簧就是虚时间格点化', C.text);
        return;
      }
      const ms = S.modes || [], one = ms[0];
      if (gear === 1) {
        const P = []; for (let q = 4; q <= 64; q += 4) P.push(q);
        AM.plot(ctx, W, H, { l: 10, t: y, r: W - split + 6, b: 8, keep: true }, [
          { x: P, y: P.map(q => AM.PQ.rpX2(L.wk, TT, q) / S.qX2), color: C.cyan, label: '闭式 ⟨Y²⟩/量子' },
          { x: P, y: P.map(q => AM.PQ.rpE(L.wk, TT, q) / S.qE), color: C.purple, label: '闭式 Ē/量子' },
          { x: [1, 64], y: [1, 1], color: C.amber, label: 'P=∞' }], { xlabel: 'P ⇒', ylabel: '比值', y0: 0.55, y1: 1.05 });
        AM.plot(ctx, W, H, { l: split + 14, t: y, r: 10, b: 8, keep: true }, [
          { x: [0, 1, 2, 3], y: [S.clsX2, S.cfX2, S.qX2, isFinite(S.x2) ? S.x2 : S.cfX2].map(v => Math.log10(Math.max(1e-30, v))), color: C.pink, label: 'lg⟨Y²⟩' },
          { x: [0, 1, 2, 3], y: [0, 0, 0, 0], color: C.axis, label: '' }], { xlabel: '经典｜P=' + PP + ' 闭式｜精确量子｜本站实测' });
        txt(ctx, 14, y + 4, 'k=' + L.kw.toFixed(3)+'：ħω/kT=' + (L.wk / L.kT).toFixed(2) + ' 实测/闭式 ' + (isFinite(S.x2) && one ? (one.x2 / S.cfX2).toFixed(3) + ' ± ' + (3 * S.x2e / S.cfX2).toFixed(3) : '待跑'), C.text);
        txt(ctx, split + 16, y + 4, '经典比量子低 ' + (S.qX2 / S.clsX2).toFixed(1) + ' 倍 ⇒ 差的全是零点运动', C.text);
        return;
      }
      if (gear === 2) {
        const Ts = []; for (let i = 0; i < 26; i++) Ts.push(40 + i * 120);
        AM.plot(ctx, W, H, { l: 10, t: y, r: W - split + 6, b: 8, keep: true }, [
          { x: Ts, y: Ts.map(T => cExact(T)), color: C.cyan, label: '精确量子 C/Nk（±5%T 中心差分）' },
          { x: Ts, y: Ts.map(T => cCurve(T, PP)), color: C.purple, label: '有限-P=' + PP },
          { x: [40, 3100], y: [1, 1], color: C.amber, label: '经典平线 1.0（15 章站不下来的那条）' }], { xlabel: 'T (K) ⇒', ylabel: 'C/Nk_B', y0: 0, y1: 1.12 });
        if (isFinite(S.deficit)) {
          const px2 = 10 + (TT - 40) / 3060 * (split - 20), py2 = H - 8 - (1 - Math.min(1.12, Math.max(0, S.Ccf)) / 1.12) * (H - y - 16);
          ctx.fillStyle = C.red; ctx.beginPath(); ctx.arc(px2, py2, 5, 0, 7); ctx.fill();
          txt(ctx, px2 + 8, py2 - 14, 'Ē 实测 ⇒ 该 P 的 C/Nk=' + S.Ccf.toFixed(3) + '（赤字 ' + S.deficit.toFixed(3) + '）', C.red);
        }
        AM.plot(ctx, W, H, { l: split + 14, t: y, r: 10, b: 8, keep: true }, [
          { x: (() => { const a = []; for (let q = 1; q <= 64; q += (q < 12 ? 1 : 6)) a.push(q); return a; })(),
          y: (() => { const a = []; for (let q = 1; q <= 64; q += (q < 12 ? 1 : 6)) a.push(cCurve(TT, q)); return a; })(), color: C.green, label: 'C/Nk vs P（T=' + TT + '）' },
          { x: [1, 64], y: [cExact(TT), cExact(TT)], color: C.cyan, label: 'P=∞' },
          { x: [PP], y: [S.Ccf], color: C.red, label: '本站 P（Ē 已被 MD 验到 ±' + (isFinite(S.Ee) ? (3 * S.Ee / S.E * 100).toFixed(0) : '?') + '%）' }], { xlabel: 'P ⇒', ylabel: 'C/Nk', y0: 0, y1: 1.12 });
        txt(ctx, split + 16, y + 4, 'T=' + TT + ' K：割线闭式给 ' + cCurve(TT, PP).toFixed(4) + '，精确量子 ' + cExact(TT).toFixed(4), C.text);
        return;
      }
      /* 档 3/4：逐支的 n̄ 与包络 */
      AM.plot(ctx, W, H, { l: 10, t: y, r: W - split + 6, b: 8, keep: true }, [
        { x: ms.map(m => m.w), y: ms.map(m => m.w * m.x2 - 0.5), color: C.amber, label: '实测 n̄=ω⟨Y²⟩−1/2' },
        { x: ms.map(m => m.w), y: ms.map(m => AM.PQ.nbar(m.w, TT)), color: C.cyan, label: 'Bose n̄' },
        { x: ms.map(m => m.w), y: ms.map(m => Math.max(0, L.kT / m.w - 0.5)), color: C.purple, label: '经典 kT/ω−1/2' }], { xlabel: 'ω ⇒', ylabel: 'n̄' });
      const pb = { l: split + 14, t: y, r: 10, b: 8, keep: true };
      if (gear === 4 && MS.b && L.loc) {
        const e = L.loc.v, x = []; for (let i = 0; i < N; i++) x.push(i);
        const A = one && isFinite(one.x2) ? Math.sqrt(Math.max(0, one.x2) / 2000) : 0;
        AM.plot(ctx, W, H, pb, [{ x: x, y: x.map(i => Math.abs(e[i]) * A / Math.sqrt(2000 / (MS.b.box.mm[i]))), color: C.red, label: '零点振幅 |v_i|√(⟨Y²⟩/m_i)' },
        { x: x, y: x.map(i => Math.abs(e[i]) * Math.sqrt(L.clsX2 / 2000) * 0.02), color: C.axis, label: '' }], { xlabel: '格点 i ⇒', ylabel: 'a₀' });
      } else AM.plot(ctx, W, H, pb, [{ x: ms.map(m => m.w), y: ms.map(m => { const n = Math.max(1e-6, m.w * m.x2 - 0.5); return Math.sqrt((n + 1) / n); }), color: C.green, label: '√((n̄+1)/n̄) 发射/吸收' }], { xlabel: 'ω ⇒（细致平衡因子）' });
      txt(ctx, 14, y + 4, '探针 ' + ms.length + ' 支；实测/闭式 ' + (one ? (one.x2 / one.cf).toFixed(3) + ' ± ' + (3 * (one.x2e || 0) / one.cf).toFixed(3) : '待跑'), C.text);
      if (gear === 4) txt(ctx, split + 16, y + 4, dh < 1 ? '无缺陷 ⇒ 最高支就是带顶（拖 def 加一根硬键才叫局域模）' : 'K′/K=' + dh.toFixed(1) + ' ⇒ 带外一支，包络每格反号衰减', C.text);
    }
    function draw(ctx, W, H) { strip(ctx, W, H); panels(ctx, W, H); }

    /* ---------------- 下图四格 ---------------- */
    function chart(ctx, W, H) {
      const L = CL, S = sum(), hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 10, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true }, Cc = { l: 10, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      if (gear === 0) {
        const x = []; for (let n = 1; n <= Math.floor(N / 2); n++) x.push(L.b.ks(n));
        AM.plot(ctx, W, H, A, [{ x: x, y: x.map(k => L.b.wk(k) / L.wmax), color: C.cyan, label: 'ω/ω_max' }], { xlabel: 'p=0：15 章那条带' });
        const Px = []; for (let p = 0; p < PP; p++) Px.push(p);
        AM.plot(ctx, W, H, B, [{ x: Px, y: Px.map(p => L.b.nu(p) / Math.max(1e-30, L.b.box.wMax())), color: C.amber, label: 'ν_p/ω_max' }], { xlabel: '珠簧比带顶大多少倍' });
        AM.plot(ctx, W, H, Cc, [{ x: x, y: x.map(k => L.b.Omega(L.b.wk(k), PP - 1) / L.b.Omega(L.wmax, PP - 1)), color: C.red, label: 'p=P−1 的形状' }], { xlabel: '最 stiff 珠模仍是 ω(k) 的单调函数' });
        txt(ctx, r2 + 18, hh + 18, L.jac ? 'NP=' + L.jac.n + ' 支全表 vs 闭式：最大相对差 ' + L.jac.res.toExponential(2) + '（带顶口径）' : 'NP=' + (N * PP) + ' 超出 Jacobi 预算 ⇒ 本档不覆盖（规矩⑭：越界就明写）', L.jac ? C.green : C.red);
        txt(ctx, r2 + 18, hh + 40, 'ω_P=' + (PP * L.kT).toExponential(3) + '　ν_max=' + (2 * PP * L.kT).toExponential(3) + '　带顶 ħω/kT=' + (L.wmax / L.kT).toFixed(2), C.text);
        return;
      }
      const P = []; for (let q = 2; q <= 64; q += 2) P.push(q);
      AM.plot(ctx, W, H, A, [{ x: P, y: P.map(q => AM.PQ.rpX2(L.wk, TT, q) / S.qX2), color: C.cyan, label: '⟨Y²⟩' }, { x: P, y: P.map(q => AM.PQ.rpE(L.wk, TT, q) / S.qE), color: C.purple, label: 'Ē' }], { xlabel: 'P：闭式→精确' });
      const err = P.map(q => Math.abs(AM.PQ.rpX2(L.wk, TT, q) / S.qX2 - 1)), rat = [];
      for (let i = 1; i < err.length; i++) rat.push(err[i - 1] / Math.max(err[i], 1e-14) / ((P[i] / P[i - 1]) ** 2));
      AM.plot(ctx, W, H, B, [{ x: P.slice(4), y: rat.slice(3), color: C.green, label: '误差比 ÷ (P_{i+1}/P_i)² ⇒ 应平在 1' }], { xlabel: '1/P² 的直接检验' });
      const ms = S.modes || [];
      if (ms.length) AM.plot(ctx, W, H, Cc, [{ x: ms.map(m => m.w), y: ms.map(m => m.x2 / m.cf), color: C.amber, label: '实测/闭式' }, { x: ms.map(m => m.w), y: ms.map(m => m.x2 / m.q), color: C.pink, label: '实测/量子' }], { xlabel: '逐支（P=' + PP + '）' });
      AM.plot(ctx, W, H, D, [{ x: [0, 1], y: [S.bandCF, S.bandQ].map(v => Math.log10(v)), color: C.cyan, label: 'lg 带平均 Ē' }, { x: [0, 1, 2], y: [S.bandCF, S.bandQ, L.kT].map(v => Math.log10(v)), color: C.purple, label: '｜经典 kT' }], { xlabel: '有限-P｜量子｜经典' });
      txt(ctx, 14, hh + 18, '种子 ' + S.n + '/' + MS.seeds + '（' + (gear === 2 ? 'T 交替 1.3T/0.7T 两条腿给 C' : '误差棒 = 种子散布/√n') + '）\n每按一次 单步 走 ' + HITS() + ' 步、采 ' + Math.round(HITS() / 5) + ' 点', C.text);
      txt(ctx, r2 + 18, hh + (ms.length ? 18 : 4), '带顶 ω_max=' + L.wmax.toExponential(3) + ' ⇒ ħω_max/kT=' + (L.wmax / L.kT).toFixed(2) + '\n闭式/量子（当前 P）= ' + (S.cfX2 / S.qX2).toFixed(4), C.text);
    }

    /* ---------------- 四条读数 ---------------- */
    function metrics() {
      const L = CL, S = sum(), pc = v => isFinite(v) ? (v * 100).toFixed(1) + ' %' : '—';
      const one = (S.modes || [])[0];
      if (gear === 0) return [
        '双谱：Ω(k,p)=√(ω²(k)+ν²_p)，ν_p=2ω_P sin(πp/P)，ω_P=P·k_BT=' + (PP * L.kT).toExponential(3) + ' Ha（P=' + PP + '、T=' + TT + ' K）',
        'p=0 那一排逐位等于第 15 章的 ω(k) ⇒ 质心不吃珠簧、与 P 无关；ν₁=' + L.lad[1].toExponential(3) + ' 对连续 Matsubara 2πk_BT=' + (2 * Math.PI * L.kT).toExponential(3),
        L.jac ? 'N·P=' + L.jac.n + ' 支对角化 vs 闭式：最大相对差 ' + L.jac.res.toExponential(2) + '（分母取带顶）⇒ Kronecker 和结构成立，含硬键/轻杂质/无序盒' : 'N·P=' + (N * PP) + ' 超出对角化预算 ⇒ 本档不覆盖（把 N 或 P 拖小才给这一笔）',
        '约定写死在引擎里：珠子质量 μ=m/P、势 V/P ⇒ 加速度=全力/m+ω_P²·(环上二阶差分)；P=1 逐位退回 AM.PH'
      ];
      if (gear === 1) return [
        '实测 ⟨Y²⟩(k=' + L.kw.toFixed(3) + '，ω=' + L.wk.toExponential(3) + ') = ' + (one && isFinite(one.x2) ? one.x2.toExponential(3) : '待跑') + '（' + S.n + '/' + MS.seeds + ' 条种子，3σ=' + pc(one && one.x2e ? 3 * one.x2e / one.x2 : NaN) + '）',
        '有限-P 闭式 kT·Σ_p1/Ω² = ' + S.cfX2.toExponential(3) + ' ⇒ 实测/闭式 ' + (one && isFinite(one.x2) ? (one.x2 / S.cfX2).toFixed(3) : '—') + '；闭式/精确量子 ' + (S.cfX2 / S.qX2).toFixed(4) + '（这是 1/P² 的亏缺，不是 MD 的）',
        '经典 kT/ω² = ' + S.clsX2.toExponential(3) + ' ⇒ 同一个模的量子值比它高 ' + (S.qX2 / S.clsX2).toFixed(1) + ' 倍（ħω/kT=' + (L.wk / L.kT).toFixed(2) + '）：多出来的就是零点运动',
        '代价：ω_P=' + (PP * L.kT).toExponential(2) + ' ⇒ 最 stiff 珠模 Ω=' + L.b.Omega(L.wk, PP - 1).toExponential(2) + ' ⇒ dt=' + MS.dt.toFixed(2) + ' a.u.（Ωdt=0.02 ⇒ 频散 1.7e-5）；N·P=' + (N * PP)
      ];
      if (gear === 2) return [
        '实测每模平均能量 Ē=(2/N)⟨V⟩_珠均 = ' + (isFinite(S.E) ? S.E.toExponential(4) : '待跑') + '（' + S.n + '/' + MS.seeds + ' 条种子，3σ=' + (isFinite(S.Ee) ? (3 * S.Ee / S.E * 100).toFixed(1) : '—') + ' %）｜腿间最大差 ' + (isFinite(S.spread) ? (S.spread * 100).toFixed(0) + ' % ⇒ 一条轨迹的 Ē 带 ±25 % 的冻结模偏置' : '—'),
        '每模能量比 Ē/(k_BT) = ' + (isFinite(S.deficit) ? S.deficit.toFixed(3) + ' ± ' + (3 * (S.deficite || 0)).toFixed(3) : '待跑') + '：经典均分恒等于 1.000（与 T 无关），闭式在 P=' + PP + ' 给 ' + (S.bandCF / L.kT).toFixed(3) + '，P=∞ 给 ' + (S.bandQ / L.kT).toFixed(3) + '（T=' + TT + ' K）',
        '同一条曲线求斜率 ⇒ 热容 C/Nk_B（±5%T 中心差分）：P=' + PP + ' 给 ' + S.Ccf.toFixed(3) + '、P=∞ 给 ' + S.Cq.toFixed(3) + '（经典 1.000）：能量被零点运动抬到均分线『之上』，而斜率掉到『之下』——这才是 15 章那句话的正解。本站不直接用两条温度腿量 C ⇒ 冻结模噪声要 ~50 条腿才压住',
        '浴温读数 T=2⟨K⟩/(n_df·k_B) = ' + (isFinite(S.Tread) ? S.Tread.toFixed(1) : '—') + ' K（设定 ' + TT + '，3σ=' + (isFinite(S.Treade) ? (3 * S.Treade).toFixed(1) : '—') + ' K，池化 (N−1)·P=' + ((N - 1) * PP) + ' 分量）⇒ 恒温器与能量估计器分账'
      ];
      return [
        (gear === 3 ? '带内 7 支探针：' : '局域模（带外最高支）：') + (one ? 'ω=' + one.w.toExponential(3) + '、实测/闭式 ' + (one.x2 / one.cf).toFixed(3) + ' ± ' + (3 * (one.x2e || 0) / one.cf).toFixed(3) : '待跑') + '（' + S.n + '/' + MS.seeds + ' 条种子）',
        one ? '布居 n̄=ω⟨Y²⟩−1/2 = ' + (one.w * one.x2 - 0.5).toFixed(3) + ' 对 Bose ' + AM.PQ.nbar(one.w, TT).toFixed(3) + '；经典给 kT/ω−1/2 = ' + (L.kT / one.w - 0.5).toFixed(3) + (L.kT / one.w < 1.5 ? ' ⇒ 经典在这支是负数，没有意义' : '') : '还在攒第一条轨迹（每按一次 单步 走 ' + HITS() + ' 步）',
        gear === 3 ? '细致平衡：吸收∝n̄、发射∝n̄+1 ⇒ 反/自斯托克斯强度比 (n̄+1)/n̄；带顶那支最接近 1（低温端发射几乎压倒吸收）' : (dh < 1 ? '本档要 def≥2 才有"带外"那支；现在量的是带顶' : '带外那支的 βω 最大 ⇒ 它是最后才被冻住的一支：降到 T→0 时 ⟨Y²⟩→1/(2ω_local) 而不是 →0'),
        '位形方差是"每颗珠子都算、再对 P 取平均" ⇒ 它才是 (1/2ω)coth 那个量；P 的作用全在 ν_p 梯上（p=0 不含 ħ）'
      ];
    }

    build(true);
    return { set, step, draw, chart, metrics };
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'N') N = Math.round(v);
      else if (id === 'P') PP = Math.round(v);
      else if (id === 'kk') k0 = Math.round(v) * Math.PI / 30;
      else if (id === 'def') dh = v / 2;
      else if (id === 'g') gh = v / 100;
      else if (id === 'T') TT = v;
      build(true);
    }
    function step() { if (gear !== 0) stepBuild(); }
  }
});
