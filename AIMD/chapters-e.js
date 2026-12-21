/* 第 11 章：多体 MM 环境 + 恒温器。坐标数随滑块变（3+2N），所以一切缓存与直方图都跟着 N 重建。 */

AM.register(11, {
  eyebrow: '第 11 章 · 边界上的热',
  title: '把恒温器挂到边界上：谁在传热、热到哪一格、以及"温度"这个字在 19 个自由度上还剩下什么',
  intro: '第 9 章把 MM 区放开时只有一个粒子，第 10 章让核量子化但没给热浴。本章把两件事接上：环境变成 N 个点电荷排在环上（每个带 q_tot/N，总电荷与 N 无关），QM 区的质心与键长也都自由，于是运动方程有 3+2N 个坐标——而它们全部从<b>同一个能量函数</b>差分出来，所以作用–反作用是免费的。然后挂上 Langevin：精确 OU 步（v←cv+√((1−c²)k_BT/M)·ξ，c=e^{−γdt/M}）可以只作用于环境、也可以作用于全体。<b>三条结论都是量出来的，不是背来的</b>：恒温器本身是解析精确的（把力关掉，⟨v²⟩M/k_B 给 249.8 K 对设定的 253 K，四阶矩 2.962）；但一次轨迹能不能"看见"这个温度取决于覆盖了多少个 τ_p=M/γ（γ=0.05 只走完 3 个 τ_p，页面就报 165.0 K，差 35 %）；热从环境进到这根硬键里慢得离谱（2.9 ps 后页面这条轨迹只拿到均分的 10.2 %，12 个独立种子是 1.2–4.9 %），而把恒温器直接挂到键上同一时长给 0.938 倍。',
  demo: 'N 个 MM 电荷的环、会振的键、三种恒温器接法与它们的能量/温度账',
  caption: '左：边界两侧的实景（内圈=QM 区，外面那个虚线圆是笼的格点圆，环上每个点电荷带 0.2/N；琥珀色箭头是速度，单位是热速度 √(k_BT/M)，粉色是第 1 号粒子的轨迹）。中：八格能量分项（电子项、核–MM、MM–MM、核–核、排斥芯、笼、K_QM、K_MM），它们加总就是对账用的 H(t)。右：六条读数 + 当前接法与 τ_p。下图左：T_MM(t)（2N 个动量）与 T_vib(t)（只有 Ṙ 一个）对设定温度的逼近。下图右：MM 速度分量的直方图与解析高斯 √(M/2πk_BT)·e^{−Mv²/2k_BT}。下横条三格：ΔE(t) 与 ΣW(t)、ΔP_x(t)、以及环境内键的 ΔRe(N) 与 Δk/k(N)（环冻在格点上的绝热扫描）。',
  steps: 2,
  formats: {
    nmm: v => '环境粒子数 N=' + v + ' ⇒ 坐标数 3+2N=' + (3 + 2 * v) + '，每个带 ' + (0.2 / v).toFixed(4) + '|e|（总电荷恒为 0.2）',
    temp: v => '设定 T=' + v + ' K ⇒ k_BT=' + (v * 3.16681e-6).toFixed(5) + ' Ha（对比键的 ½ħω=0.00499 Ha）',
    gam: v => '摩擦 γ=' + v.toFixed(2) + ' ⇒ 动量弛豫 τ_p=M/γ=' + (v > 0 ? (2000 / v * 0.0241888).toFixed(1) : '∞') + ' fs',
    scope: v => ['微正则（γ 视为 0，只验守恒）', '只恒温 MM 区', '恒温全体（QM 也泡在热浴里）', '只摩擦无噪声（k_BT=0）'][v],
    start: v => ['键与环境都按 T 抽速', '环境热、键冷（测传热）', '全冷（只靠噪声加热）'][v],
    dt: v => '步长 dt=' + v.toFixed(1) + ' a.u. = ' + (v * 0.0241888).toFixed(3) + ' fs（键的周期 629 a.u.）'
  },
  lesson: `
<h2>这一章的账本有多大</h2>
<p>第 9 章的 MM 区是一个粒子、两个坐标，本章是 N 个粒子、<b>3+2N 个广义坐标</b>：分子质心 X、Y，键长 R，再加上每个环境粒子的 x、y。质量矩阵是上一轮踩过坑的那份——两个等质量核 m 组成的双原子，T = mẊ² + (m/4)Ṙ²，所以配到约化质量 μ 上是 <b>M_X=M_Y=4μ、M_R=μ</b>；环境粒子取 MQ=2000 mₑ（一个重基团，本章关心的是守恒律而不是某种离子）。能量只有一份：QM 的自洽电子能（MM 电荷进哈密顿量，即第 9 章的"自洽嵌入"那一档）+ 核–核 + 核–MM + MM–MM 静电 + 排斥芯 + 笼。<b>所有坐标的力都是这一个函数的中心差分</b>，于是 ΣF=0 与总动量守恒不是"实现出来的"，而是"没法不成立"：默认档 N=8 报 ΣF=(−7.5×10⁻¹⁰, −1.0×10⁻¹¹)，N=1 报 (−4.2×10⁻¹³, +8.6×10⁻¹²)。差分步长必须是相对量（h=10⁻⁶·max(1,|q|)）：质心会漂到上百 a₀，固定步长在那里退化成一阶差商，动量账从 10⁻⁷ 掉到 10⁻⁵。</p>
<h2>为什么环境必须有芯和笼，以及为什么它们必须"有界"</h2>
<p>只有静电的话这个系统没有界：点电荷同性相斥，放开后它们飞到无穷远、把 R 一起拖走（本站那条"键长跑到 766 a₀"的事故就是这么来的）。所以环境要两样东西：一个<b>有界软芯</b> eps·σ⁶/(d⁶+0.1σ⁶)（d=0 处只有 10·eps；力不在 d=0 最大，<b>峰值是 22.64·eps/σ，出现在 d=0.644σ</b>——对 |F| 求驻点得 u⁶=1/14，u=d/σ），和一个把每个粒子钉在格点上的<b>谐振笼</b>。芯写成有界而不是 r⁻¹² 是踩过雷的：r⁻¹² 在 d=0.3σ 处给 10¹³ a.u. 的力，一步就把能量账炸成 10⁸ 的尖峰。笼要钉在"随分子质心平移"的格点上而不是绝对坐标上——否则外部势一进来，整体平移就不再是循环坐标，总动量这条最干净的锚点被你自己弄坏了。顺带一条精确的副产品：<b>笼对键长完全没有偶合</b>（关掉静电与芯之后 ΔRe 与 Δk/k 都是 0.00，10⁻¹⁵ 以内），因为环关于质心对称。</p>
<p>环是一层的壳，所以它有一个真实的密度上限：σ=1.2 时 N=8 的最近邻 3.06 a₀，初始芯能 0.00111 Ha = <b>1.4 k_BT</b>（几乎不紧张）；N=10 涨到 4.1 k_BT，N=12 到 12.5 k_BT——那已经不是"室温溶剂"而是"把弹簧压住再松手"。滑块只给到 8，理由就在这里。</p>
<h2>恒温器挂在谁身上：三档 + 一档反面教材</h2>
<p>Langevin 用 Bussi–Palenzuela–Parrinello 那种"精确 OU"的速度步：<b>v←c·v+√((1−c²)k_BT/M)·ξ，c=e^{−γdt/M}</b>。根号里是 k_BT <b>除以</b> M——写反了会得到 T∝M²，而它照样"稳定"，只是数值全错（本站在这里栽过两次：一次把振幅写成 √((1−c²)MT)，一次把 k_BT 当成 1/(k_B·T) 传进去，等于给每个自由度 624 Ha，环当场炸开）。四档接法：① γ=0 微正则，只验守恒；② 只恒温环境，QM 区靠边界传热；③ 全体都泡在热浴里；④ 反面教材是"只摩擦无噪声"（k_BT=0 而 γ&gt;0）——它把系统冻到 0 K，能量单调下降，很多人以为自己写的是恒温器。</p>
<h2>三条能查的解析账</h2>
<p><b>其一，OU 映射自身。</b>撤掉所有力，v_n=cⁿv₀ 逐位成立（1000 步后与解析值差 3.3×10⁻¹⁶），平衡时 ⟨v²⟩=k_BT/M、四阶矩=3、⟨P²_MM⟩=N·MQ·k_BT。γ=4 跑 60000 步：池化 16 个分量给 <b>249.8 K</b>（设定 253，差 1.3 %）、四阶矩 <b>2.962</b>、⟨P²_MM⟩=12.40 对解析 12.82（差 3.3 %）。<b>其二，热浴做功是可数的</b>：W=ΔK_OU，所以"<b>ΔE−ΣW</b>"才是积分器误差。微正则里 ΔE−ΣW=8.6×10⁻⁷，dt 从 12 降到 1.5 依次给 4.69×10⁻⁶、1.08×10⁻⁶、2.48×10⁻⁷、4.91×10⁻⁸——干净的 ×4 阶梯（二阶 Verlet）；而 ΔP 停在 10⁻⁷ 不动了，那个地板不是积分器，是中心差分的舍入。<b>其三，恒温器下 ΔE 本身不是误差</b>：默认档 ΔE=0.01207 与 ΣW=1.206×10⁻² 相等到第 4 位有效数字，残差 3.5×10⁻⁶；"只摩擦"那档 ΔE=−0.00674 = ΣW=−6.736×10⁻³，残差 6.0×10⁻⁷——热浴拿走多少账上就少多少，一分不漏。</p>
<h2>热进不进得了这根键：三格读数别混成一格</h2>
<p>把环境恒温到 253 K、键从 0 K 起步（滑块"环境热、键冷"），跑 2903 fs：页面这条轨迹给 <b>T_MM=262.3 K（设定的 +3.7 %）</b>，而<b>键的振动温度 26.9 K，即均分要求的 10.2 %</b>。换 12 个独立种子重跑，比值落在 <b>1.2 %–4.9 %</b>（T_vib=2.8–12.6 K）——页面这条恰好是偏热的那一个，而这本身就是下一节的内容。把恒温器直接挂到 QM 区上（"全体"档、同样的 2903 fs、同一初值）给 <b>比=0.938</b>。差 9 倍。</p>
<p>差在哪？不是势垒，是<b>时间尺度与失谐</b>。环境的动量弛豫 τ_p=MQ/γ=1000 a.u.=24.2 fs，而键的周期 2π/ω=629.7 a.u.=15.2 fs、振动的量子温度 θ_vib=ħω/k_B=3151 K：室温碰撞的频谱里几乎没有分量落在键的线宽内，V→T 传能效率被质量比 4m_eff/M 与失谐双重压制。真实体系里 H₂ 的振动弛豫是 ps–ns，比平动慢三个数量级——这就是"为什么 MD 里恒温器通常要直接挂在被研究的自由度上，或者分层挂"。<b>但别把这里的比值当弛豫时间用</b>：2.9 ps 只走了弛豫的一小段，在本章的算力下拟 τ_vib 不可信（挂在 README 的「待办」上）。</p>
<h2>一次轨迹不等于一个系综</h2>
<p>同一份逐位正确的 OU 实现：γ=0.05 ⇒ τ_p=40000 a.u.=968 fs，页面跑 20000 步只覆盖 <b>3.0 个 τ_p</b>，读数写 <b>165.0 K（设定 253 的 65 %）</b>；把 γ 提到 2（120 个 τ_p）就读到 262.3 K。<b>温度是一个需要跨 τ_p 平均的量</b>，采样不够时恒温器读数错 35 % 而代码一行没错。把同一批步数做 8 个种子：单分量估计的散布是 <b>sd=59 %</b>（72–526 K），而理论标准误 √(2/n_τ)=√(2/9.1)=47 %；池化 16 个动量分量把散布压到 <b>16.3 %</b>（√16=4 倍效率）。所以页面把 T_MM 定义成 2N 个分量的池化平均，而 T_vib 只有一个分量——它天生就贵一个量级，别拿单条轨迹的键温去做"两种接法以外"的比较。</p>
<p>同一类误读还有三个。<b>⟨P²_MM⟩</b>：恒温档给 15.08 / 11.80，对解析 12.82；但微正则那一次给 <b>7.90</b>——不是错了，是总动量在 NVE 里被初值钉死，一条轨迹不知道它的系综值。<b>四阶矩</b>：恒温档 2.78–3.09（高斯=3），微正则 <b>2.038</b>（有限系统的能壳分布比高斯瘦），"只摩擦"那档 <b>67.97</b>——把一个指数衰减的非平稳过程当平稳过程求矩，就会得到这种荒谬但真实的数。<b>微正则的 T_MM=119.8 K</b> 也不是"温度掉了"：总能量守恒到 8.6×10⁻⁷，动能只是搬进了笼（0.0030）与芯（0.0011）的势能格里。</p>
<h2>环境把键压短、变硬：多体版的那条老锚点</h2>
<p>第 9 章量过"一个点电荷把键拉长/压短多少"。这里的环是对称的（N≥2 时偶极 =0 到 10⁻¹⁷，环心电势 =q_tot/D 逐位等于 0.0500000000000000），所以只剩多极通道。扫 U(R)（环冻在格点上＝绝热近似：环境的取向来不及跟着键长走）：</p>
<table class="nums"><thead><tr><th>环境</th><td>ΔRe (m a₀)</td><td>Δk/k</td><td>θ_vib (K)</td></tr></thead><tbody>
<tr><th>N=1（一个 0.2 的电荷）</th><td>−42.04</td><td>+10.48 %</td><td>3312</td></tr>
<tr><th>N=2</th><td>−55.21</td><td>+15.53 %</td><td>3387</td></tr>
<tr><th>N=4</th><td>−20.69</td><td>+5.89 %</td><td>3249</td></tr>
<tr><th>N=8（默认）</th><td>−16.46</td><td>+4.39 %</td><td>3219</td></tr>
<tr><th>孤立参照</th><td>0（Re=2.399062）</td><td>0（k=0.091401）</td><td>3151</td></tr>
</tbody></table>
<p><b>关键读法：一两个点电荷把位移高估 2.6–3.4 倍，方向还不完全一致</b>（N=2 比 N=1 更夸张，因为两个电荷正好顶在键轴两端）；N≥3 之后饱和在 −15…−21 m a₀。<b>通道分解</b>（N=8）：只留静电 −13.01 m a₀/+3.11 %，只留芯与笼 −3.62/+1.27 %，只留笼 0.00——所以"溶剂把键压短"这件事九成是静电多极、一成是排斥芯的几何挤压，跟"环境有多少个粒子"关系不大，只要别少到 1–2 个。</p>
<h2>经典恒温器不知道普朗克</h2>
<p>ω=0.009978 Ha ⇒ θ_vib=ħω/k_B=<b>3151 K</b>（在 N=8 的环境里 3219 K）。经典均分给这个模 k_BT：253 K 时 0.00080 Ha，而零点能 ½ħω=0.00499 Ha——<b>室温的经典键连自己的基态都没到，只有 16 %</b>；振动 rms 振幅 0.0936 a₀ 对比零点 0.2336 a₀（比值 0.401；77 K 时 0.221，600 K 时 0.617，要到 1200 K 才勉强追平零点）。这就是第 10 章要上环聚合的原因，也是"量子校正的经典 MD"（EJMA／Wigner 势）在算速率时的全部卖点。反过来说：把 γ 开大、把 T_MM 稳住，并不使你的经典轨迹更接近真实的 H₂⁺，<b>它只是把能量放进了错误的格子</b>。</p>
<h2>本章的八本账</h2>
<ul>
<li>力同源：3+2N 个坐标的 ΣF 残差 10⁻¹⁰（N=8）、10⁻¹²（N=1）；微正则 ΔP 到 2.4×10⁻⁷。</li>
<li>dt 阶梯：ΔE 沿 dt=12/6/3/1.5 依次 4.69×10⁻⁶、1.08×10⁻⁶、2.48×10⁻⁷、4.91×10⁻⁸ ⇒ ×4.4、×4.3、×5.1；ΔP 撞到差分地板 10⁻⁷。</li>
<li>OU 解析：v_n=cⁿv₀ 差 3.3×10⁻¹⁶；池化 249.8 K、四阶矩 2.962、⟨P²_MM⟩=12.40 vs 12.82。</li>
<li>能量账：ΔE−ΣW 只剩积分器阶（3.5×10⁻⁶）；只摩擦无噪声 ⇒ ΔE=ΣW=−6.74×10⁻³，能量单调降到 0。</li>
<li>传热：只恒温环境 2903 fs 后 T_vib/T_MM=0.102（12 种子 0.012–0.049）；恒温全体 0.938。</li>
<li>统计效率：3 个 τ_p 读 165.0 K；单分量 sd=59 %（理论 47 %）vs 池化 16.3 %。</li>
<li>多极与密度：环心电势 =q_tot/D 逐位、N≥2 偶极 =0（10⁻¹⁷）；ΔRe(N=1,2,8)=(−42.0, −55.2, −16.4) m a₀；初始芯能 N=8 是 1.4 k_BT、N=12 是 12.5 k_BT。</li>
<li>量子/经典：θ_vib=3151 K（环境内 3219 K）；253 K 的经典振幅是零点的 0.401 倍、能量是零点能的 16 %。</li>
</ul>
<p>接 <a href="../MD/chapter-16.html">MD 站第 16 章</a>（摩擦+噪声怎么实现一个热浴）与<a href="../MD/chapter-38.html">第 38 章</a>（精确 OU 与 Bussi 式修正在路径积分/正则模式空间里长什么样）、本站<a href="chapter-05.html">第 5 章</a>（恒温器的三种实现与它们各自破坏的守恒律）、<a href="chapter-09.html">第 9 章</a>（边界上的静电记账与单粒子 MM 动力学）、<a href="chapter-10.html">第 10 章</a>（把这根键量子化之后发生什么）。<b>本章没做的两件事</b>：一是环境的周期性边界与真实盒子（这里用笼代替，代价是环境有限、热容有限、也没有声子谱）；二是量子的振动弛豫（这里的键是经典坐标，而低温下的 V→T 弛豫恰恰是被量子化支配的）。<b>下一步的自然选择</b>：把这里的 T_vib 赤字交给第 10 章的环聚合去补，或者把笼换成周期盒并检查热流自相关是否还满足 Green–Kubo。</p>`,

  sim(cfg, api) {
    const KB = 3.16681e-6, FS = 0.0241888, MU = 918.076, MQ = 2000, DD = 4.0, SIG = 1.2, EPS = 0.02, KC = 0.02, QT = 0.2;
    /* RE 是页面初值；θ_vib 不再放一份硬编的引值（原来这里是 KEQ=0.09152 ⇒ 3153 K，
       与本页扫描实测的 k=0.091401 ⇒ 3151 K 不一致，同一页会出现两个数）：
       没扫出来之前显示 ‘…’，扫出来之后显示实测值。 */
    const RE = 2.3994;
    const E = new AM.MME({ alpha: 0.30, mu: MU, mq: MQ, eps: EPS, sig: SIG, D: DD, kc: KC, qtot: QT });
    let nmm = cfg.nmm === undefined ? 8 : Math.round(cfg.nmm);
    let Tk = cfg.temp === undefined ? 253 : cfg.temp;
    let gam = cfg.gam === undefined ? 2 : cfg.gam;
    let scope = cfg.scope === undefined ? 1 : Math.round(cfg.scope);
    let start = cfg.start === undefined ? 1 : Math.round(cfg.start);
    let dt = cfg.dt === undefined ? 6 : cfg.dt;
    const sname = ['微正则', '只 MM', '全体', '只摩擦'];
    let s = null, ve = null, t = 0, nst = 0, W = 0, H0 = 0, P0 = 0, maxDE = 0, maxDP = 0, msg = '', core0 = 0;
    let acc = null, hM = null, hV = null, hE = null, hW = null, hP = null, trail = [], rng = null, spare = null;
    let clos = { fx: 0, fy: 0, n: 0 }, view = DD + 2.4, neval = 0;
    const eqc = [];                                    /* 环境内键长/刚度：每帧只补一档（8 档扫描 = 351 次能量/档） */
    /* 环冻结在格点上（绝热近似：环境取向来不及跟着键长走），扫 U(R) 求顶点与曲率，抛物线修正到 10⁻⁴ */
    function scanEnv(N) {
      const st = { X: 0, Y: 0, R: 2.4, p: E.ring(N) };
      const U = R => { st.R = R; return E.energy(st); };
      let best = Infinity, bR = 2.4;
      for (let R = 1.9; R <= 3.0001; R += 0.004) { const e = U(R); if (e < best) { best = e; bR = R; } }
      const h = 0.004, a = U(bR - h), c = U(bR + h), d2 = c - 2 * best + a;
      if (!(d2 > 0)) return null;
      return { Re: bR - 0.5 * (c - a) / d2 * h, k: d2 / (h * h) };
    }
    function eqAll() {
      for (let N = eqc.length; N <= 8; N++) { eqc[N] = scanEnv(N); return; }
    }
    function nrm() {
      if (spare !== null) { const v = spare; spare = null; return v; }
      const u = Math.max(1e-12, rng.u()), w = rng.u(), a = Math.sqrt(-2 * Math.log(u));
      spare = a * Math.sin(2 * Math.PI * w); return a * Math.cos(2 * Math.PI * w);
    }
    const ur = () => rng.u();
    function Ptot() { let p = 0; for (const q of ve.p) p += q[0]; return 4 * MU * ve.X + MQ * p; }
    function kinM() { return E.kinM(ve); }
    function Tvib() { return MU * ve.R * ve.R / KB; }
    function reset() {
      rng = AM.rng(20260924); spare = null;
      const kT = Tk * KB;
      s = { X: 0, Y: 0, R: RE, p: E.ring(nmm) };
      ve = { X: 0, Y: 0, R: 0, p: [] }; for (let i = 0; i < nmm; i++) ve.p.push([0, 0]);
      if (start !== 2) { const sg = Math.sqrt(kT / MQ); for (let i = 0; i < nmm; i++) ve.p[i] = [sg * nrm(), sg * nrm()]; }
      if (start === 0) {
        const sa = Math.sqrt(kT / (4 * MU)), sb = Math.sqrt(kT / MU);
        ve.X = sa * nrm(); ve.Y = sa * nrm(); ve.R = sb * nrm();
      }
      t = 0; nst = 0; W = 0; neval = 0; msg = '';
      H0 = E.energy(s) + E.kinQ(ve) + E.kinM(ve); P0 = Ptot();
      core0 = E.parts(s).core;
      maxDE = 0; maxDP = 0; trail = []; view = DD + 2.4;
      acc = { n: 0, kM: 0, kV: 0, s2: 0, s4: 0, sP2: 0, bins: new Float64Array(45), nb: 0 };
      hM = new AM.History(1200); hV = new AM.History(1200); hE = new AM.History(1200);
      hW = new AM.History(1200); hP = new AM.History(1200);
      clos = null; sample(); updClosures();         /* 先采一帧：第一帧的读数就该描述当前状态，而不是 0 */
    }
    function updClosures() { const c = E.closures(s); clos = { fx: c.fx, fy: c.fy, n: c.ncoord }; }
    function set(k, v) {
      if (k === 'nmm') { nmm = Math.round(v); reset(); return; }
      if (k === 'start') { start = Math.round(v); reset(); return; }
      if (k === 'temp') Tk = v; else if (k === 'gam') gam = v;
      else if (k === 'scope') scope = Math.round(v); else if (k === 'dt') dt = v;
      if (k === 'temp') { acc.bins = new Float64Array(45); acc.nb = 0; }
    }
    function sample() {
      const H = E.energy(s) + E.kinQ(ve) + kinM();
      maxDE = Math.max(maxDE, Math.abs(H - H0 - W));
      maxDP = Math.max(maxDP, Math.abs(Ptot() - P0));
      hM.push(2 * kinM() / (2 * nmm) / KB); hV.push(Tvib()); hE.push(H - H0); hW.push(W); hP.push(Ptot() - P0);
      acc.n++; acc.kM += kinM(); acc.kV += 0.5 * MU * ve.R * ve.R;
      const v0 = ve.p[0][0]; acc.s2 += v0 * v0; acc.s4 += v0 * v0 * v0 * v0;
      let sp = 0; for (const q of ve.p) sp += q[0]; acc.sP2 += MQ * MQ * sp * sp;
      const sg = Math.sqrt(Tk * KB / MQ) || 1, bw = 6 * sg;
      for (const q of ve.p) { const b = Math.round(22 + q[0] / bw * 22); acc.bins[Math.max(0, Math.min(44, b))]++; }
      acc.nb += 2 * nmm;
      trail.push([s.p[0][0] - s.X, s.p[0][1] - s.Y]); if (trail.length > 260) trail.shift();
    }
    function step() {
      if (msg) return;
      const kT = Tk * KB, ge = scope === 0 ? 0 : gam, kte = scope === 3 ? 0 : kT, sc = scope === 2 ? 'all' : 'mm';
      W += E.step(s, ve, dt, kte, ge, sc, ur);
      neval += 2 * (3 + 2 * nmm) * 2;
      t += dt; nst++;
      sample();
      if (nst % 30 === 0) updClosures();
      let far = 0; for (const q of s.p) far = Math.max(far, Math.hypot(q[0] - s.X, q[1] - s.Y));
      view = Math.max(DD + 2.4, Math.min(24, 0.98 * view + 0.02 * (far + 2)));
      if (s.R < 0.5 || s.R > 10) msg = '键长跑到 ' + s.R.toFixed(2) + ' a₀ ⇒ dt 太大或温度太高，这张账已经不能用（重置可回）';
      else if (far > 30) msg = '环境粒子飞到 ' + far.toFixed(0) + ' a₀ ⇒ 笼没拉住（芯能太猛），账同样作废';
    }
    function means() {
      const n = Math.max(1, acc.n), kT = Tk * KB;
      const Tmm = 2 * acc.kM / n / (2 * nmm) / KB, Tvib = 2 * acc.kV / n / KB;
      const m2 = acc.s2 / acc.n, m4 = acc.s4 / acc.n;
      return { Tmm, Tvib, m4: m2 > 0 ? m4 / (m2 * m2) : 0, P2: acc.sP2 / acc.n, kT, n };
    }
    function metrics() {
      const m = means(), kT = Tk * KB, sc = sname[scope], tp = gam > 0 && scope > 0 ? MQ / gam : Infinity;
      const a1 = '坐标 3+2N=' + (3 + 2 * nmm) + '｜ΣF_x=' + clos.fx.toExponential(1) + ' ΣF_y=' + clos.fy.toExponential(1)
        + '（同源之力的残差）｜ΔP=' + maxDP.toExponential(1) + (scope === 0 ? '（NVE 应到 10⁻⁷）' : '（OU 会随机踢动量，不该守恒）');
      const den = scope === 3 ? Tk : m.Tmm;
      const a2 = sc + '｜T_MM=' + m.Tmm.toFixed(1) + ' K（设定 ' + Tk + '，' + (100 * (m.Tmm / Tk - 1)).toFixed(1) + ' %）｜T_vib=' + m.Tvib.toFixed(1) + ' K｜比=' + (den > 1e-6 ? (m.Tvib / den).toFixed(3) : '—（分母是 0：环境还没热起来）')
        + '｜四阶矩=' + m.m4.toFixed(3) + '（高斯 3）';
      const PT = E.parts(s), dE = hE.data.length ? hE.data[hE.data.length - 1] : 0;
      const a3 = 'ΔE=' + dE.toFixed(5) + '｜ΣW=' + W.toExponential(3) + '｜ΔE−ΣW 峰值=' + maxDE.toExponential(2)
        + '｜排斥芯 ' + PT.core.toFixed(4) + '（起步 ' + core0.toFixed(4) + '，N=' + nmm + ' 挤在 D=' + DD.toFixed(1) + ' 上）｜笼 ' + PT.cage.toFixed(4);
      const env = eqc[nmm], iso = eqc[0];
      const a4 = '已跑 ' + (t * FS).toFixed(0) + ' fs=' + (isFinite(tp) ? (t / tp).toFixed(1) : '—') + ' 个 τ_p（' + (isFinite(tp) ? tp.toFixed(0) : '∞') + ' a.u.）'
        + '｜⟨P²_MM⟩=' + m.P2.toFixed(2) + ' vs N·M·k_BT=' + (nmm * MQ * kT).toFixed(2)
        + (env && iso ? '｜环境内键 ΔRe=' + ((env.Re - iso.Re) * 1e3).toFixed(1) + ' m a₀、Δk/k=' + (100 * (env.k / iso.k - 1)).toFixed(1) + ' % ⇒ θ_vib=' + (Math.sqrt(env.k / MU) / KB).toFixed(0) + ' K（孤立 ' + (Math.sqrt(iso.k / MU) / KB).toFixed(0) + '）' : '｜键长扫描还差 ' + (9 - eqc.length) + ' 帧')
        + (msg ? '｜⚠ ' + msg : '');
      return [a1, a2, a3, a4];
    }
    function draw(ctx, Wd, Hd) {
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, Wd, Hd);
      const P = E.parts(s), kT = Tk * KB;
      /* ---- 左：实景 ---- */
      const px = 8, py = 14, pw = 336, ph = Hd - 104;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, py, pw, ph);
      const cx0 = px + pw / 2, cy0 = py + ph / 2, sc = (Math.min(pw, ph) / 2 - 10) / view;
      const X = x => cx0 + (x - s.X) * sc, Y = y => cy0 - (y - s.Y) * sc;
      ctx.fillStyle = 'rgba(85,217,239,.07)'; ctx.beginPath(); ctx.arc(cx0, cy0, 2.4 * sc, 0, 7); ctx.fill();
      ctx.strokeStyle = 'rgba(85,217,239,.5)'; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.arc(cx0, cy0, 2.4 * sc, 0, 7); ctx.stroke();
      ctx.setLineDash([]); ctx.beginPath(); ctx.arc(cx0, cy0, DD * sc, 0, 7); ctx.stroke();
      ctx.fillStyle = AM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('QM 区（闭式）/ MM 区（笼圈）', px + 5, py + 3);
      ctx.fillStyle = AM.colors.axis; ctx.fillText('内圈=QM 边界 2.4 a₀，外圈=笼格点 D=' + DD.toFixed(1) + '，视图半宽 ' + view.toFixed(1) + ' a₀', px + 5, py + 17);
      const th0 = 2 * Math.PI / nmm;
      for (let i = 0; i < nmm; i++) {
        const gx = s.X + DD * Math.cos(i * th0), gy = s.Y + DD * Math.sin(i * th0);
        ctx.strokeStyle = 'rgba(158,176,206,.35)'; ctx.beginPath();
        ctx.moveTo(X(gx) - 3, Y(gy)); ctx.lineTo(X(gx) + 3, Y(gy)); ctx.moveTo(X(gx), Y(gy) - 3); ctx.lineTo(X(gx), Y(gy) + 3); ctx.stroke();
      }
      if (trail.length > 2) {
        ctx.lineWidth = 1.3;
        for (let i = 1; i < trail.length; i++) {
          ctx.strokeStyle = 'rgba(240,143,176,' + (0.06 + 0.6 * i / trail.length).toFixed(3) + ')';
          ctx.beginPath(); ctx.moveTo(cx0 + trail[i - 1][0] * sc, cy0 - trail[i - 1][1] * sc); ctx.lineTo(cx0 + trail[i][0] * sc, cy0 - trail[i][1] * sc); ctx.stroke();
        }
        ctx.lineWidth = 1;
      }
      /* 分子：两个核 + 键 */
      const ax = s.X - s.R / 2, bx = s.X + s.R / 2;
      ctx.strokeStyle = AM.colors.green; ctx.lineWidth = 2.4; ctx.beginPath(); ctx.moveTo(X(ax), Y(0)); ctx.lineTo(X(bx), Y(0)); ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = AM.colors.green;
      ctx.beginPath(); ctx.arc(X(ax), Y(0), 5, 0, 7); ctx.fill(); ctx.beginPath(); ctx.arc(X(bx), Y(0), 5, 0, 7); ctx.fill();
      ctx.fillStyle = '#050c18'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.font = '8px ui-monospace, Consolas, monospace';
      ctx.fillText('H', X(ax), Y(0) + .5); ctx.fillText('H', X(bx), Y(0) + .5);
      /* MM 电荷 + 速度箭头 */
      for (let i = 0; i < nmm; i++) {
        const q = QT / nmm, p = s.p[i], vv = ve.p[i];
        ctx.fillStyle = q > 0 ? AM.colors.red : AM.colors.cyan;
        ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), 5.5, 0, 7); ctx.fill();
        ctx.fillStyle = '#050c18'; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
        ctx.fillText('+', X(p[0]), Y(p[1]) + .5);
        const sg = Math.sqrt(kT / MQ) || 1, ax2 = vv[0] / sg * 9, ay2 = -vv[1] / sg * 9;
        ctx.strokeStyle = AM.colors.amber; ctx.lineWidth = 1.4; ctx.beginPath();
        ctx.moveTo(X(p[0]), Y(p[1])); ctx.lineTo(X(p[0]) + Math.max(-26, Math.min(26, ax2)), Y(p[1]) + Math.max(-26, Math.min(26, ay2))); ctx.stroke(); ctx.lineWidth = 1;
      }
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.font = '11px ui-monospace, Consolas, monospace';
      ctx.fillText('N=' + nmm + '，每个 ' + (QT / nmm).toFixed(4) + '|e|，总电荷 ' + QT.toFixed(2) + '｜质心漂到 (' + s.X.toFixed(1) + ',' + s.Y.toFixed(1) + ')', px + 5, py + ph - 15);
      ctx.fillStyle = AM.colors.cyan; ctx.fillText('R=' + s.R.toFixed(4) + ' a₀  热 ' + (t * FS).toFixed(0) + ' fs  能量求解 ' + neval + ' 次', px + 5, py + ph - 30);
      /* ---- 中：能量分项 ---- */
      const bx2 = 358, bw2 = 246, segs = [['电子项', P.Eel, AM.colors.cyan], ['核–MM', P.wN, AM.colors.green], ['MM–MM', P.wM, AM.colors.purple],
      ['核–核', P.nn, AM.colors.amber], ['排斥芯', P.core, AM.colors.red], ['笼', P.cage, AM.colors.text],
      ['K_QM', E.kinQ(ve), AM.colors.pink], ['K_MM', E.kinM(ve), '#7fd1ff']];
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(bx2, py, bw2, 190);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('能量分项（Ha，加总=H−动能外）', bx2 + 5, py + 4);
      const mx = Math.max.apply(null, segs.map(x => Math.abs(x[1]))) || 1;
      segs.forEach(([nm, v, col], i) => {
        const yy = py + 22 + i * 21, wv = Math.abs(v) / mx * (bw2 - 128), x0b = bx2 + 6 + (bw2 - 128) / 2;
        ctx.fillStyle = col; ctx.fillRect(v < 0 ? x0b - wv : x0b, yy, Math.max(1, wv), 11);
        ctx.strokeStyle = 'rgba(158,176,206,.4)'; ctx.beginPath(); ctx.moveTo(x0b, yy - 2); ctx.lineTo(x0b, yy + 13); ctx.stroke();
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(nm, bx2 + 5, yy + 12);
        ctx.textAlign = 'right'; ctx.fillText(v.toFixed(5), bx2 + bw2 - 5, yy + 1);
      });
      const tot = P.E + P.core + P.cage + E.kinQ(ve) + E.kinM(ve);
      ctx.fillStyle = AM.colors.green; ctx.textAlign = 'left'; ctx.fillText('H(t)=' + tot.toFixed(5) + '  H₀=' + H0.toFixed(5), bx2 + 5, py + 176);
      /* ---- 右：读数条 ---- */
      const rx = 616, rw = Wd - 624;
      const m = means();
      const rows = [
        ['T_MM', Math.min(100, m.Tmm / 8), m.Tmm.toFixed(1) + ' K', AM.colors.cyan],
        ['T_vib', Math.min(100, m.Tvib / 8), m.Tvib.toFixed(1) + ' K', AM.colors.pink],
        ['设定 T', Math.min(100, Tk / 8), Tk.toFixed(0) + ' K', AM.colors.text],
        ['ΔE−ΣW', Math.min(100, Math.abs(maxDE) * 1e7), maxDE.toExponential(2), AM.colors.green],
        ['ΣW', Math.min(100, Math.abs(W) * 1e4), W.toExponential(2), AM.colors.amber],
        ['四阶矩', Math.min(100, m.m4 * 25), m.m4.toFixed(3), AM.colors.purple]
      ];
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(rx, py, rw, rows.length * 27 + 8);
      rows.forEach((r, i) => {
        const yy = py + 18 + i * 27;
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(r[0], rx + 6, yy);
        ctx.fillStyle = r[3]; ctx.fillRect(rx + 74, yy - 9, Math.max(2, Math.min(rw - 168, r[1] * (rw - 168) / 100)), 12);
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'right'; ctx.fillText(r[2], rx + rw - 6, yy);
      });
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
      ctx.fillText('恒温器：' + sname[scope] + (scope ? ' γ=' + gam.toFixed(2) : ''), rx + 6, py + rows.length * 27 + 12);
      ctx.fillText('τ_p=' + (gam > 0 ? (MQ / gam).toFixed(0) : '∞') + ' a.u.，已覆盖 ' + (gam > 0 ? (t * gam / MQ).toFixed(1) : '—') + ' 个', rx + 6, py + rows.length * 27 + 26);
      /* ---- 底：R(t) ---- */
      const ty2 = py + ph + 8, th = Hd - ty2 - 20;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, ty2, pw, th);
      const rr = hV.data, mn = Math.min.apply(null, rr), mx2 = Math.max.apply(null, rr);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('T_vib 瞬时（' + (isFinite(mx2) ? mx2.toFixed(0) : '—') + '/' + (isFinite(mn) ? mn.toFixed(0) : '—') + ' K）', px + 4, ty2 + 3);
      ctx.strokeStyle = AM.colors.pink; ctx.beginPath();
      rr.forEach((v, i) => { const xx = px + 4 + i / Math.max(1, rr.length - 1) * (pw - 8), yv = ty2 + th - 4 - (v - mn) / Math.max(1e-9, mx2 - mn) * (th - 18); i ? ctx.lineTo(xx, yv) : ctx.moveTo(xx, yv); });
      ctx.stroke();
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText(msg || '一根键的瞬时温度抖成这样就别当温度用：它只有一个自由度。', 8, Hd - 12);
    }
    function chart(ctx, Wd, Hd) {
      const Ht = Hd - 122;
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, Wd, Hd);
      /* 上左：温度逼近 */
      const p1 = { l: 46, r: Wd / 2 + 6, t: 10, b: 24 };
      const xs = hM.data.map((v, i) => (t - (hM.data.length - 1 - i) * dt) * FS);   /* History 是滚动窗：横轴要还它绝对时间 */
      const kT = Tk * KB;
      const S = AM.plot(ctx, Wd, Ht, p1, [
        { x: xs, y: hM.data, color: AM.colors.cyan, w: 1.6, label: 'T_MM(t)（2N 个动量）' },
        { x: xs, y: hV.data, color: AM.colors.pink, w: 1.6, label: 'T_vib(t)（只有 Ṙ 一个）' }
      ], { x0: 0, x1: Math.max(1, t * FS), y0: 0, y1: Math.max(Tk * 1.15, Math.max.apply(null, hM.data.concat([Tk])) * 1.05), xlabel: 'T (K) vs t (fs)，虚线=设定 ' + Tk + ' K' });
      ctx.strokeStyle = AM.colors.text; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(p1.l, S.Y(Tk)); ctx.lineTo(Wd - p1.r, S.Y(Tk)); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = AM.colors.text; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
      ctx.fillText('k_BT=' + kT.toFixed(5) + ' Ha｜θ_vib(孤立)=' + (eqc[0] ? (Math.sqrt(eqc[0].k / MU) / KB).toFixed(0) : '…') + ' K，环境内 ' + (eqc[nmm] ? (Math.sqrt(eqc[nmm].k / MU) / KB).toFixed(0) : '…') + ' K', p1.l + 4, S.Y(Tk) - 2);
      /* 上右：速度分布 vs 解析高斯 */
      const p2 = { l: Wd / 2 + 10, r: 14, t: 10, b: 24, keep: true };
      const sg = Math.sqrt(kT / MQ), nb = acc.bins, lo = -3 * sg, hi = 3 * sg;
      const bx = [], by = [];
      for (let i = 0; i < 45; i++) { const c = lo + (hi - lo) * (i + 0.5) / 45; bx.push(c); by.push(nb[i] / Math.max(1, acc.nb) * (45 / (hi - lo))); }
      const gx = [], gy = [];
      for (let i = 0; i <= 60; i++) { const c = lo + (hi - lo) * i / 60; gx.push(c); gy.push(Math.sqrt(MQ / (2 * Math.PI * kT)) * Math.exp(-MQ * c * c / (2 * kT))); }
      const S2 = AM.plot(ctx, Wd, Ht, p2, [
        { x: gx, y: gy, color: AM.colors.purple, w: 2, label: '解析 √(M/2πk_BT)e^{−Mv²/2k_BT}' },
        { x: bx, y: by, color: AM.colors.cyan, w: 1.4, label: '实测 MM 速度分量（n=' + acc.nb + '）' }
      ], { x0: lo, x1: hi, y0: 0, xlabel: 'v_x (a.u.)，σ_解析=' + sg.toExponential(2) });
      /* 下横条：三格——能量账、动量、环境内键长/刚度随 N */
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(40, Ht + 6, Wd - 50, Hd - Ht - 6);
      const w3 = (Wd - 46) / 3;
      const p3 = { l: 46, r: 2 * w3 + 8, t: Ht + 10, b: 22, keep: true };
      const p4 = { l: 46 + w3, r: w3 + 8, t: Ht + 10, b: 22, keep: true };
      const p5 = { l: 46 + 2 * w3, r: 8, t: Ht + 10, b: 22, keep: true };
      const hs = hE.data, ws = hW.data, ps = hP.data, xt = hs.map((v, i) => (t - (hs.length - 1 - i) * dt) * FS);
      AM.plot(ctx, Wd, Hd, p3, [
        { x: xt, y: ws, color: AM.colors.amber, w: 1.8, label: 'ΣW（热浴累积做功）' },
        { x: xt, y: hs, color: AM.colors.cyan, w: 1.5, dash: [4, 3], label: 'ΔE=H−H₀', row: 1 }
      ], { xlabel: '能量账 (Ha)：恒温器下 ΔE 不是误差，是热浴的功' });
      AM.plot(ctx, Wd, Hd, p4, [
        { x: xt, y: ps, color: scope === 0 ? AM.colors.green : AM.colors.red, w: 1.8, label: 'ΔP_x = P_x(t)−P_x(0)' }
      ], { xlabel: scope === 0 ? '微正则 ⇒ 只剩差分噪声（10⁻⁷）' : 'OU 每步随机踢动量 ⇒ P 是随机行走' });
      eqAll();
      const nn = [], dr = [], dk = [];
      for (let N = 1; N < eqc.length; N++) {
        if (!eqc[N] || !eqc[0]) continue;
        nn.push(N); dr.push((eqc[N].Re - eqc[0].Re) * 1e3); dk.push(100 * (eqc[N].k / eqc[0].k - 1));
      }
      const S5 = AM.plot(ctx, Wd, Hd, p5, [
        { x: nn, y: dr, color: AM.colors.cyan, w: 1.8, label: 'ΔRe×10³ (a₀)' },
        { x: nn, y: dk, color: AM.colors.pink, w: 1.6, dash: [4, 3], label: 'Δk/k (%)', row: 1 }
      ], { x0: 1, x1: 8, xlabel: '环境把键压短/变硬：环冻在格点上（N=1,2 偏差最大）' });
      if (nn.length && nn.indexOf(nmm) >= 0) {
        AM.dots(ctx, S5.X, S5.Y, [[nmm, dr[nn.indexOf(nmm)]], [nmm, dk[nn.indexOf(nmm)]]], AM.colors.text, 3.2);
        ctx.strokeStyle = 'rgba(255,255,255,.4)'; ctx.beginPath(); ctx.moveTo(S5.X(nmm), p5.t); ctx.lineTo(S5.X(nmm), Hd - p5.b); ctx.stroke();
      }
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});
