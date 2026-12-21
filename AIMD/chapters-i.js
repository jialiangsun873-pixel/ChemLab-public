/* 第 15 章：把笼换成周期盒。前十四章的环境要么是"一层点电荷"（第 9–13 章），要么是"一个有限环"
   （第 11 章）——它们给静态偏移与多极，但没有频谱：有限环只有 N 支分立模，热容有限，谈不上热流
   自相关。这一章把环境本身当成主角：N 个原子、周期边界、一根键的伸缩自由度。
   全部物理量都必须对得上闭式，闭式写在 engine.js 的 AM.PH 注释里：
     ω(k)、ω_max=2√(K/m)、c=√(K/m)、v_g=(K/m)sin k/ω、g(ω)∝1/√(1−(ω/ω_max)²)、
     局域模 κ（硬键：e^κ=2K′/K−1；轻杂质：cosh κ+1=(m/M)(1+e^{−κ})）。
   三档"跑得起"的现实约束：Jacobi 是 O(N³)（N≤96）；Green–Kubo 与 τ_vib 是长积分（分档懒算）；
   其余各档每帧只走几百步。 */

const GM = ['声子谱与热容', '波包与热回波', '缺陷：局域模', '热输运 Green–Kubo', '振动能弛豫 τ_vib'];
const GKX = ['格点位移 u_i', '能量剖面 e_i', '总键流 S(t)', '局域模能量 f(t)'];
const BOXS = [
  { l: '谐振·干净', o: {} },
  { l: '谐振·基座 ε', o: { eps: 2e-5 } },
  { l: '谐振·质量无序 ±30 %', o: { dis: 0.3 } },
  { l: 'φ⁴ 非谐（动量仍守恒）', o: { g: 0.05 } },
  { l: 'φ⁴ + 基座 + 无序', o: { g: 0.2, eps: 0.02, dis: 0.3 } }
];
const KBU = 3.16681e-6, FS = 0.0241888;      /* k_B (Ha/K)、1 a.u. 时间 = 0.0241888 fs */

AM.register(15, {
  eyebrow: '第 15 章 · 周期盒',
  title: '把笼换成周期盒：声子谱、热回波与一根键的冷却时间',
  intro: "前十四章里\"环境\"一直是被动的一层：第 9–13 章是若干点电荷（给静态偏移、给多极、给方向，但没有频谱），第 11 章的环境是一个<b>有限环</b>——它能给出热浴的摩擦与随机力，可它有 N 支<b>分立</b>模、热容有限、谈不上热流自相关，也谈不上\"一根键把能量交给谁\"。这一章把环境本身换成主角：N 个原子、周期边界、每个原子一个沿链的标量位移。<b>周期边界不是省事，是把\"热力学极限\"塞进一个能整除的盒子里</b>：波数被量子化成 k=2πn/N，于是色散、带顶、群速、态密、声子回声全都成了这台引擎能当场量出来的东西，而且每一条都有纸上的闭式可以对。<br>三件事必须先看一眼。<b>一、闭式对到机器精度</b>：Jacobi 对角化给出的 N 支频率与 ω(k)=√(4(K/m)sin²(ka/2)) 逐支比，最大相对差 <b>3.15×10⁻¹²</b>（绝对口径只有带顶的 <b>9.8×10⁻⁸</b>）；带顶那一支<b>非简并</b>（k=π 自己就是自己的反色散伙伴），零模（整体平移）给到 <b>7.0×10⁻⁸</b>ω_max。<b>二、量不到的东西不装量得到</b>：MD 实测的单模频率确实比闭式高，高出的量<b>逐位等于</b>速度 Verlet 自己的频移 (ωΔt)²/24（四支全中：1.12/4.17/8.33/12.5×10⁻⁷ 对 1.12/4.17/8.33/12.5×10⁻⁷）——那是积分器的色散，不是物理。<b>三、这台盒子第一次让\"热\"有了方向</b>：总键流在谐振盒里是一个<b>严格运动常数</b>（相对漂移 <b>2.1×10⁻¹⁴</b>），所以 κ(τ) 线性发散不是数值巧合而是守恒律；把非谐打开、再把动量守恒打断，C(τ) 才终于掉下去（标度从 1.00 一路走到 <b>0.19</b>，相关甚至转负）。最后一格是还第 11 章的账：<b>纯谐盒里那根被激发的键能量一点都掉不下去</b>（f(末)=1.0000），加上非谐之后它按<b>能隙定律</b>衰减——ω_local 只比带顶高 8 % 时 τ=<b>629 fs</b>，高 19 % 时窗口里只剩 0.82，高 51 % 剩 0.99，高 118 % 剩 <b>1.00</b>——<b>阶梯是真的，\"某条道在 2ω_max 关了\"不是</b>：本站没有三次项 ⇒ 最低阶是三声子（阈值在 3ω_max 之外），这一列下降来自相空间与缺陷处应变重叠一起变小；把窗口拉到 4.8 ps 复测还发现这个投影在大能隙处会漂（f 反升到 4.3），所以\"没掉\"只在窗口内成立。",
  demo: '周期盒工作台：色散与 van Hove、波包绕盒回声、缺陷局域模三方对表、Green–Kubo 热导、τ_vib 能隙定律',
  caption: "上横条：周期链实景——原子按 u_i 上下偏，首尾那根键画成回环（它就是\"周期边界\"本身），0 号位是缺陷（轻杂质／硬键）。下左：本档主可观测量（档 0 当前模的驻波；档 1 波包间距 ⟨d⟩(t)；档 2 局域模包络 |v_i| 与 e^{−κi}；档 3 总键流自相关 C(τ)；档 4 局域模能量 f(t)）。下右：闭式与实测的同框（档 0 谱；档 1 v_g(k) 与慢声；档 2 谱上加出带外那一支；档 3 κ(τ) 双对数；档 4 τ 对能隙）。底条：三条本机实算读数。下图四格：档 0=色散+态密+低温热容标度+精度账；档 1=波包快照+再碰面/回声竖线+v_g(k)+ω(k) 对线性；档 2=能隙 ladder+κ(μ)+MD 键振动+局域长；档 3=五盒 C(τ)+κ(τ)+标度阶梯+相关性残量；档 4=f(t) 族+τ(能隙)+g=0 对照+当前盒子的键能实景。下横条：五档每帧工作量（长积分全在懒算里）。",
  steps: 1,
  formats: {
    mod: v => GM[Math.max(0, Math.min(4, Math.round(v)))],
    N: v => '格点数 N=' + Math.round(v) + '（周期盒 ⇒ 盒长就是 N·a₀；Jacobi 是 O(N³)，上限 96）',
    kk: v => '波数 k₀=' + (Math.round(v) * Math.PI / 30).toFixed(3) + ' a₀⁻¹（带边在 π=3.142）',
    def: v => '缺陷比 ' + (v < 2 ? '无缺陷' : 'm/M=' + (v / 2).toFixed(1) + '（把 0 号原子换成 ' + (2000 / (v / 2)).toFixed(0) + ' a.u.）'),
    g: v => '非谐 g=' + (v / 100).toFixed(3) + (v === 0 ? '（纯谐 ⇒ 可积：局域模能量与总键流都是严格运动常数）' : '（键的 ¼g·Δu⁴，φ″=3g·Δu² 给瞬时刚度）'),
    T: v => 'T=' + Math.round(v) + ' K（k_BT=' + (v * KBU).toExponential(2) + ' Ha；每个模 k_BT/2 均分）'
  },
  lesson: "\n<h2>为什么要把笼换成一只盒</h2>\n<p>第 11 章的环境是一个环：它给摩擦、给随机力、给多极展开，但它<b>没有频谱</b>。N 个自由度给出 N 支分立线，热容是一个有限数，\"热流\"这个东西压根没定义——因为没有\"远处\"。周期盒子改的就这一件事：<b>把平移对称性请回来</b>。一旦哈密顿量在 i→i+1 下不变（连到首尾），波数就成了好量子数，N 支线拼成一条<b>色散曲线</b>，于是声子、群速、态密、德拜热容、热导、局域模、振动能弛豫，全部第一次变得可测。模型小得可以手写：</p>\n<div class=\"formula\">V = Σ_i [ ½k_i(u_{i+1}−u_i)² + ¼g(u_{i+1}−u_i)⁴ ] + Σ_i ½ε·u_i²　（a=1，周期：u_N≡u_0）<br>非谐作用在\"键的伸缩\"上而不是格点的绝对位移上 ⇒ 链仍平移不变、动量仍守恒；ε 是唯一故意破坏平移不变的开关</div>\n<p>第 11–13 章那根 QM 键在这里被换成一根<b>更硬的弹簧或一颗更轻的原子</b>：本章要的是谱与弛豫，不是嵌入的静电与多极——这条简化在页面上明写，不是偷偷省掉。</p>\n\n<h2>三条闭式是这台盒子的尺子</h2>\n<table class=\"nums\"><thead><tr><th>量</th><td>闭式</td><td>本站实测（N=48, K=0.02, m=2000, dt=1 a.u.）</td></tr></thead><tbody>\n<tr><th>色散</th><td>ω(k)=√(4(K/m)sin²(k/2)+ε/m)</td><td>Jacobi 逐支最大相对差 <b>3.15×10⁻¹²</b>；绝对口径 <b>9.8×10⁻⁸</b>ω_max</td></tr>\n<tr><th>带顶／声速</th><td>ω_max=2√(K/m)、c=√(K/m)</td><td><b>6.3246×10⁻³</b> 与 <b>3.1623×10⁻³</b>（ω_max=2.00c）；绕盒一圈 N/c=15179 a.u.=<b>367 fs</b></td></tr>\n<tr><th>群速</th><td>v_g=dω/dk=(K/m)sin k/ω</td><td>对 ω(k) 的数值导数比到 <b>1×10⁻⁸</b>；v_g(π)=<b>1.9×10⁻¹⁹</b>（带边躺平）</td></tr>\n<tr><th>零模</th><td>k=0 是整体平移 ⇒ ω=0</td><td>实得 <b>7.0×10⁻⁸</b>ω_max（不是\"很小\"，是没地方去）</td></tr>\n<tr><th>能隙</th><td>开 ε ⇒ ω(0)=√(ε/m)</td><td>对角化 <b>7.071068×10⁻⁵</b> vs 闭式 <b>7.071068×10⁻⁵</b></td></tr>\n</tbody></table>\n<p>两条拓扑细节值得单独说。① <b>带顶那一支不简并</b>：一般 k 与 −k 成对（实测简并到 <b>0.0e+0</b>），但 k=π 满足 −π≡π（差一个倒格矢），它自己就是自己的伙伴——这一支的<b>全部</b>态密堆积都发生在这里。② 声学带从 0 起 ⇒ <b>一维盒子里\"往下藏\"没有地方</b>：任何缺陷模只能长到带顶<b>之上</b>，或者根本不存在（见档 2 的重杂质）。</p>\n\n<h2>MD 测出来的频率为什么和纸上不一样</h2>\n<p>把第 n 支本征模单独激发（位移形状按 v_i/√m_i，速度置零），数它的过零周期，得到的 ω 比闭式<b>高</b>，而且高出的量逐位等于速度 Verlet 的数值频移：</p>\n<table class=\"nums\"><thead><tr><th>模式 n（N=48）</th><td>4</td><td>8</td><td>12</td><td>16</td></tr></thead><tbody>\n<tr><th>实测相对偏差</th><td>1.12×10⁻⁷</td><td>4.17×10⁻⁷</td><td>8.33×10⁻⁷</td><td>1.25×10⁻⁶</td></tr>\n<tr><th>(ωΔt)²/24 预测</th><td>1.12×10⁻⁷</td><td>4.17×10⁻⁷</td><td>8.33×10⁻⁷</td><td>1.25×10⁻⁶</td></tr>\n</tbody></table>\n<p>这条是本站自己踩出来的规矩：<b>凡是\"MD 实测 vs 闭式\"的差，先问积分器要一遍账</b>。数值频率满足 cos(ω_num Δt)=1−ω²Δt²/2，展开即 ω_num=ω[1+(ωΔt)²/24+O(Δt⁴)]——它随 ω² 增长，在带顶（ωΔt=6.3×10⁻³）只有 1.6×10⁻⁶，所以本页所有其它结论都不受它影响；但\"对表\"若不许扣除它，就会把积分器的名字记在物理的账上。能量方面同一台积分器是干净的：3000 步（含非谐与基座）相对漂移 <b>≤1.2×10⁻⁶</b>。</p>\n<p>另一件踩过的事更阴：<b>只给速度做玻尔兹曼采样、位移留零，不是正则系综</b>。谐振盒里那种初态让总键流在任意时刻<b>恒等于零</b>（每个简正模的 Q_n 与 Ṙ_n 同相位 ⇒ Im(QṘ*)=0），Green–Kubo 直接被自己清零。修好之后的正则采样按简正坐标逐个抽 Q_n=ξ√(k_BT)/ω_n、Ṙ_n=η√(k_BT)（零模没法抽：它的位置方差无穷，直接扔掉），实测 ⟨kin⟩/((N−1)k_BT/2)=<b>1.0032±0.0146</b>、⟨pot⟩ 同（200 条轨迹的系综平均）；单条轨迹的 kin/pot 落在 1 附近 ±20 % 内，那是 χ² 的自有起伏，不是 bug。</p>\n\n<h2>一维的态密把维度写在脸上</h2>\n<p>环上可数目的支数与解析累积分布 F(ω)=(2/π)arcsin(ω/ω_max) 对表：N=48 时台阶差 <b>0.0275</b>（应有的 1/(2N)=0.0104 的 2.6 倍——因为带顶附近一支就跨半格），N=200 时收敛到 <b>0.0025=1/(2N)</b> ✓。等宽 ω 分箱后，<b>最靠近带顶那一箱装了 4.1 倍平均支数</b>（N=200、20 箱）：一维的 van Hove 奇点在带端，且<b>只在带端</b>。</p>\n<table class=\"nums\"><thead><tr><th>低温热容标度（log-log 斜率，T=3→12 K）</th><td>本站一维盒</td><td>三维 Debye 谱</td><td>理论</td></tr></thead><tbody>\n<tr><th>C∝T^α 的 α</th><td><b>0.92</b></td><td><b>3.00</b></td><td>1 与 3</td></tr>\n<tr><th>高温 C/Nk_B（T=3000 K）</th><td colspan=\"3\"><b>0.982</b> → 经典 Dulong–Petit 上限 1.000</td></tr>\n<tr><th>T=300 K 时 C/Nk_B</th><td colspan=\"3\"><b>0.353</b>（ω_maxΔt… 即 ħω_max/k_BT=6.6 ⇒ 三分之二的模已被冻住）</td></tr>\n</tbody></table>\n<p>这一格是第 10 章\"量子核\"那笔账的另一面：<b>经典 MD 的热容永远是 Dulong–Petit 那条平线</b>，它站不到 0.353 上去。一维 C∝T（不是 T³）这件事本身也是好教材：态密的低频幂次 g(ω)∝ω^{d−1} 直接进了热容的幂次。</p>\n\n<h2>真位移场必带 ±k₀ 一对：波包一定是一分为二</h2>\n<p>想在盒子里\"发一个声子\"，直觉是打一个高斯包 u_i=A·f(i)cos(k₀i)，再按 p=−m·v_g·∂u/∂i 配好动量让它单飞。这条直觉错在一处可代数的地方：<b>实位移场的傅里叶系数必满足 u_{−k}=u_k*</b>，于是 +k₀ 与 −k₀ 两个行波互为镜像、谁也不肯单独走；p 的那个匹配条件对两者<b>同时成立</b>。所以真场永远拆成两半、各以 ±v_g 背向跑。<b>想单飞就得用复包络（解析信号），但那是数学装置，不是能装进盒子的物理态。</b></p>\n<table class=\"nums\"><thead><tr><th>k₀ (a₀⁻¹)</th><td>0.63</td><td>2.09</td><td>3.04（贴带边）</td></tr></thead><tbody>\n<tr><th>v_g/c = cos(k₀/2)</th><td>0.951</td><td>0.500</td><td><b>0.052</b></td></tr>\n<tr><th>两包在对面相遇：实测 / N/(2v_g)</th><td><b>0.915</b></td><td>0.856</td><td>0.825</td></tr>\n<tr><th>回声（回到原点）：实测 / N/v_g</th><td><b>1.053</b></td><td>1.051</td><td>窗口内未见</td></tr>\n</tbody></table>\n<p>时间锚点（相遇与回声的时刻）对闭式的偏离在 <b>±15 %</b> 内，且这套偏离是<b>系统</b>的：包络宽度 σ 给了谱宽 Δk≈1/σ，于是包的不同频率成分各自按自己的 v_g 跑——越靠近带边，dv_g/dk 越大，包越\"不像准粒子\"（k₀=3.04 那一档 1.3N/v_g 已经超出可跑窗口，回声看不到）。反过来用矩（⟨|d|⟩ 或其平方）去拟合\"速率\"就不干净：早期两包还叠在一起、晚期开始绕环（环上距离封顶在 N/2），所以本页<b>只把时间当锚点，速率由 (N/2)/t_相遇 反推</b>（比闭式高 9 %–21 %，同样是被色散抹的）。这格真正的收获是那句<b>\"带边 v_g→0\"</b>：态密堆积的动力学原因就在群速躺平上，而下一格的弛豫阶梯就建在这组态空间的重叠上（<b>不是</b>建在某条道关闭上）。</p>\n\n<h2>键流不是选出来的，是守恒律逼出来的</h2>\n<p>把格点能量取成标准劈舍 e_i=p_i²/2m_i+½[φ(d_{i−1})+φ(d_i)]+½εu_i²（φ(d)=½kd²+¼gd⁴），要求 de_i/dt=J_{i−1→i}−J_{i→i+1} 对<b>每一个 i</b> 成立，就只剩一个形状：</p>\n<div class=\"formula\">J_i = −½φ′(d_i)(v_i+v_{i+1}) = −½[k_i·d_i + g·d_i³](v_i+v_{i+1})　⇒　谐振极限退成常见的 ½K(u_i−u_{i+1})(v_i+v_{i+1})</div>\n<p>本页当场验这条守恒律：在同时开着非谐、基座、轻杂质与质量无序的盒子里，逐步比对 e_i(t+Δt)−e_i(t) 与 (J_{i−1}−J_i)Δt，20 个截面 × 全部格点的<b>最大残差 7.9×10⁻⁵</b>（Δt=1、随 Δt 二阶收敛）。另有一种只取一端速度的写法在文献里同样常见：两者相差一个 d(bond energy)/dt，对逐格点守恒律等价、对<b>总流的形状</b>只差一个有界量——写清楚用哪个，比选哪个更要紧。</p>\n\n<h2>可积性才是主犯：谐振盒里连基座都不救</h2>\n<p>Green–Kubo 给 κ(τ)=∫₀^τ⟨S(t)S(0)⟩dt/(Nk_BT²)，S=Σ_i J_i。实测五档（每盒 3 条独立轨迹平均、τ 抽到 3600 步——页面上每按一次 单步 就多攒一条）：</p>\n<table class=\"nums\"><thead><tr><th>盒子</th><td>κ(τ) 标度指数</td><td>C(τ_max)/C(0)</td><td>判决</td></tr></thead><tbody>\n<tr><th>谐振·干净</th><td><b>1.00</b></td><td>1.00</td><td>S 沿轨迹恒定（6000 步内相对漂移 <b>2.0×10⁻¹³</b>）⇒ 弹道是<b>守恒律</b>，不是近似</td></tr>\n<tr><th>谐振·基座 ε</th><td><b>1.00</b></td><td>1.00</td><td>动量已被打断，<b>但仍是二次型</b> ⇒ 照样不耗散</td></tr>\n<tr><th>谐振·质量无序 ±30 %</th><td>0.98</td><td>0.88</td><td>简并对被拆开，开始有衰减</td></tr>\n<tr><th>φ⁴ 非谐（动量仍守恒）</th><td>0.95</td><td>0.83</td><td>有阻力但仍近乎弹道（一维守恒动量的链热导发散）</td></tr>\n<tr><th>φ⁴+基座+无序</th><td><b>0.19</b></td><td><b>−0.37</b></td><td>相关转负（回流）⇒ κ 终于转弯，傅里叶在这一档才存在</td></tr>\n</tbody></table>\n<p>请把第二行读三遍：<b>\"打开基座、打断动量守恒\"并不足以让热变成扩散</b>。只要哈密顿量还是二次型，模之间就不说话，S 就是运动常数，κ 就发散。真正的判据是<b>可不可积</b>：要有非谐（模-模耦合），而且要有把总动量泄掉的渠道（基座或无序），两件事缺一不可。这条纠正了本站写在引擎注释里的初版直觉（\"只有 ε&gt;0 才有平台\"），注释已按实测改写。<b>一维动量守恒链的热导发散</b>在真实文献里是 FPU/非线性波动流体力学那一整条线（KPZ 那一路的指数远超本页窗口）；本页只给到\"在跑得动的 τ 内它没有转弯\"，不报渐近指数。</p>\n\n<h2>两个旋钮、一条闭式：带外局域模</h2>\n<p>放一根\"不一样的键\"进去，带外会长出一支局域模。包络取 u_n∝(−e^{−κ})ⁿ（带外 ⇒ 波数 k=π+iκ ⇒ <b>相邻格点必然反号</b>，实测 7 个界面里 12/12 次反号），把它塞回自己的边界条件，两个旋钮给出<b>同一形状</b>的解：</p>\n<div class=\"formula\">硬键 K′：e^κ = 2K′/K − 1　　轻杂质 M：cosh κ+1 = (m/M)(1+e^{−κ}) ⇒（两边乘 2e^κ）(x+1)²=2μ(x+1) ⇒ <b>e^κ = 2m/M − 1</b><br>两者都是 ω² = (2K/m)(1+cosh κ)，局域长 = 1/κ</div>\n<table class=\"nums\"><thead><tr><th>μ=m/M</th><td>2</td><td>4</td><td>8</td><td>12</td></tr></thead><tbody>\n<tr><th>ω_local/ω_max</th><td>1.155</td><td>1.512</td><td>2.066</td><td>2.502</td></tr>\n<tr><th>闭式 vs Jacobi（相对差）</th><td>7.3×10⁻¹⁵</td><td>8.0×10⁻¹⁵</td><td>6.7×10⁻¹⁵</td><td>5.8×10⁻¹⁵</td></tr>\n<tr><th>κ：本征向量包络拟合 / 闭式</th><td>1.0986 / 1.0986</td><td>1.9459 / 1.9459</td><td>2.7081 / 2.7081</td><td>3.1355 / 3.1355</td></tr>\n<tr><th>MD 实测这根键的周期反推 ω</th><td colspan=\"4\"><b>与本征值差 0.00 %</b>（四档皆然，7 个过零回归）</td></tr>\n</tbody></table>\n<p>三方各走一条独立的路：<b>闭式</b>是纸上的代数，<b>Jacobi</b> 是静态对角化，<b>MD</b> 是动力学积分——三者对到 10⁻¹⁴／10⁻⁴／10⁻⁵，这一支局域模就不是拟合出来的图像而是被三重记账钉住的实体。两个反面对照同样重要：① 把杂质<b>换重</b>（μ=0.5）时闭式<b>无解</b>，而实算的最高支退回带内（<b>6.3225×10⁻³ &lt; 6.3246×10⁻³</b>）——一维声学带底下没有地方藏，\"重同位素没有带外模\"是这条几何事实；② 软键（K′=0.5K）同样不局域，缺陷处反而是节（远端/缺陷振幅比 1.48×10²，与局域档的 6.4×10⁻¹ 恰好反过来）。</p>\n\n<h2>τ_vib：先还第 11 章的债，再量能隙定律</h2>\n<p>第 11 章留了一笔账：边界上那根被激发的键，能量要花多久交给环境？当时给不出答案，因为环没有频谱。现在有了。做法只有一条规矩：<b>同一条轨迹</b>先测这一模的平衡基线，再沿模的形状灌进固定能量 E=0.05 Ha，看它掉回基线的速度。<b>不能</b>另开一条\"平行参考轨迹\"来减——混沌会让两条轨迹在 ps 尺度后完全不相关，减法反而把噪声放大成主导（本站第一版就是这么把 f 做出 −3271 这种荒谬值的）。</p>\n<table class=\"nums\"><thead><tr><th>能隙（g=0.20、T=300 K、窗口 968 fs）</th><td>1.08ω_max</td><td>1.19ω_max</td><td>1.51ω_max</td><td>2.18ω_max</td></tr></thead><tbody>\n<tr><th>τ（掉到 1/e）</th><td><b>629 fs</b></td><td>&gt; 窗口</td><td>&gt; 窗口</td><td>&gt; 窗口</td></tr>\n<tr><th>f(末)（还剩多少）</th><td><b>0.01</b></td><td>0.82</td><td>0.99</td><td><b>1.00</b></td></tr>\n<tr><th>同一套 g=0（纯谐）</th><td colspan=\"4\">f(末)=<b>1.0000</b> —— 全程一格不掉：可积盒子把能量锁死</td></tr>\n</tbody></table>\n<p>把这张表读成\"能隙越大越难放能\"是对的，读成\"某条道在 2ω_max 关了\"是<b>错的</b>——本站第一版就是这么写的，然后把窗口拉长复测，发现它撑不住。运动学只给上界：带内最高 ω_max ⇒ <b>p 支</b>带声子最多带走 p·ω_max，阈值随阶数走（p=2 在 2ω_max、p=3 在 3ω_max）。而本站的盒子里<b>没有三次项</b>（φ(d) 是 d 的偶函数 ⇒ 一根局域量子拆不成两支带声子），最低阶其实是<b>三声子</b>、阈值在 3ω_max——表里最大的 2.18ω_max 离它还远。所以这一列的下降<b>不是关道，是相空间与矩阵元一起变小</b>：能隙越大、局域长越短（1.27→0.35 a₀），这一支与带内声子在缺陷处的应变重叠越差，耦合随之掉。</p>\n<p>温度的方向是稳的（1.08 档 T=300→900 K：τ=629→387 fs，经典速率随浴布居上升），但<b>本站不报 Γ∝g² 或 Γ∝T^n 这类幂律</b>：把 g 从 0.1 扫到 0.4，ln f 对 t 的斜率几乎不动（0.082 / 0.105 / 0.086），说明这台盒子此刻不在弱耦合的黄金规则区。低温端仍然归量子化管（第 10 章那本账）：经典 MD 给的是 V–V 的经典极限，不是低温的量子速率。</p>\n<p><b>观测量自己也要有对照。</b>把窗口从 968 fs 拉到 4.8 ps、种子加到 6，μ=9/20/60 三档的 f(末) 变成 <b>4.34 / 3.60 / 4.71</b>——不是能量凭空涨出来，而是\"沿 g=0 那一支冻结的简正模做投影\"在强非谐大位移下已经不是好的能量归属（局域长只剩 0.2–0.35 a₀，基线本身在漂）。所以\"大能隙那一档 f≈1.00\"只在<b>短窗口内</b>意味着没放能，<b>不能</b>外推成\"永不弛豫\"。这与 ⑬／㉓ 同源：<b>被测量是谁、在哪个窗口有效，要和结论一起写出来。</b></p>\n<p>通道为什么会被\"越热越关\"？这一格的机关在档 2 最后一行量出来了：φ⁴ 是<b>硬化</b>的非谐，振幅越大频率越高——A=0.25→1.6 时这根键的 ω 抬 <b>82 %</b>（同一几何把 g 关掉复测是 <b>0.00 %</b> ⇒ 频移只属于非谐这一层）。于是一根被狠狠激发的键会自己往带外更深处搬，越搬越没人接它的能量，直到冷却下来才重新对上通道。这就是局域振子（breather）与\"自陷的高温键\"在真实分子里的雏形：X–H 伸缩频率高（H 轻 ⇒ μ 大 ⇒ 能隙大），所以它<b>比</b> X–D、X–I 更难弛豫——同一条 e^κ=2m/M−1 同时解释了频率与寿命。</p>\n\n<h2>这一章没做什么</h2>\n<div class=\"note\">一、只有<b>一维、标量位移</b>：没有横波、没有偏振简并、没有真正的三维 Debye T³（那张表里的三维线是<b>解析谱</b>的对照，不是本盒子）。二、缺陷是<b>造出来的</b>（一根弹簧换硬、一颗原子换轻），没有电子、没有成断键——第 9–13 章那套嵌入与方向性在这里不参与，两章的账不能混着报。三、Green–Kubo 只跑到 τ=3600 步、弛豫只跑到 968 fs（4.8 ps 那一轮只用于观测量对照）：<b>平台值、渐近指数、以及\"永不弛豫\"这类外推本站都不报</b>，报的是\"在这个窗口里转弯没有转弯\"。四、非谐强度 g=0.20 是把衰减\"加速到一屏装得下\"的工作点，不是某个真实材料的力常数；换 g 就是换物质。<b>本站没有验证 Γ∝g² 这类幂律</b>（g 从 0.1 扫到 0.4，斜率几乎不动 ⇒ 不在弱耦合区），因此也不报靠它外推的绝对速率。五、没有恒温器：这一章的\"热\"是微正则盒自己的热，第 11 章的 OU 恒温器在这里是<b>另一套</b>口径（用它就会把 S 的守恒性人为打断，别混用）。六、量子核不在本章：ω_max/k_BT=6.6 那句冻结论用的是<b>解析 Bose 因子</b>，MD 本身仍是经典的。</div>\n\n<h2>下一步</h2>\n<p>三件自然延伸，按性价比排序。① <b>把 τ_vib 接到量子核上</b>：同一台盒子、同一支局域模，把浴换成珠环（第 10 章的 AM.RP），量 ZPE 修正后的能隙与低温速率——那才是第 11 章那笔账的完整还法。② <b>把 d/f 函数与\"轴导数\"带进盒子</b>：第 13 章给的方向性目前是静态的，让它进入动力学（声子各向异性散射）是这一章与第 9–13 章真正的合流点。③ <b>把 GK 做长</b>：多种子、分块累加、外推到平台，届时\"一维动量守恒链热导发散\"这条就不再是\"没看到转弯\"，而是能报指数的结论。</p>\n",
  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let N = Math.round(cfg.N === undefined ? 48 : cfg.N);
    let k0 = Math.round(cfg.kk === undefined ? 6 : cfg.kk) * Math.PI / 30;
    let mu = (cfg.def === undefined ? 4 : cfg.def) / 2;
    let gh = (cfg.g === undefined ? 20 : cfg.g) / 100;
    let TT = cfg.T === undefined ? 300 : cfg.T;
    let t = 0, box = null, trail = [], S = [], fcur = [];
    let liveV = null, liveW = 0, fbase = 0, inj0 = 1;
    let CL = null, CK = null;                      /* 谱类缓存 / GK·τ 类缓存 */

    const rnd = s => { const r = AM.rng(s); return () => { const u = Math.max(1e-12, r.u()), w = r.u(), a = Math.sqrt(-2 * Math.log(u)); return a * Math.cos(2 * Math.PI * w); }; };
    const opt = extra => Object.assign({ N: N, K: 0.02, m: 2000 }, extra || {});
    const kmode = () => Math.max(1, Math.min(Math.floor(N / 2), Math.round(k0 * N / (2 * Math.PI))));
    function fresh(o) { box = new AM.PH(opt(o)); return box; }

    /* ---------------- 懒算：一档一份 ---------------- */
    function key() { return [gear, N, k0.toFixed(4), mu.toFixed(2), gh.toFixed(3), TT].join('|'); }
    function bandData() {                                        /* 档 0：色散、本征谱、态密、热容 */
      const b = fresh({}), nk = 121, ks = [], wc = [];
      for (let i = 0; i <= nk; i++) { const k = Math.PI * i / nk; ks.push(k); wc.push(b.wk(k)); }
      const ev = b.modes(0).sorted, wm = b.wMax();
      const pred = []; for (let n = 0; n < N; n++) pred.push(b.wk(2 * Math.PI * n / N));
      pred.sort((x, y) => x - y);
      let dmax = 0, dwhere = 0, dabs = 0;
      for (let n = 1; n < N; n++) {
        const dd = Math.abs(ev[n] - pred[n]);
        dabs = Math.max(dabs, dd);
        if (n > 2) { const d = dd / pred[n]; if (d > dmax) { dmax = d; dwhere = n; } }   /* 最低支 ω=c·2π/N 只有带顶的 4 %，相对口径在那里天然吃亏 */
      }
      dabs /= wm;
      const bins = 22, cnt = new Array(bins).fill(0), bx = [], bg = [];
      for (const x of ev) cnt[Math.min(bins - 1, Math.floor(x / wm * bins))]++;
      let cdf = 0, ksc = 0;
      for (let i = 0; i < bins; i++) {
        const lo = i / bins * wm, hi = (i + 1) / bins * wm;
        bx.push(0.5 * (lo + hi));
        bg.push((2 / Math.PI) * (Math.asin(Math.min(1, hi / wm)) - Math.asin(Math.min(1, lo / wm))) * N);
        for (const x of ev) { if (x >= lo && x < hi) cdf++; }
        ksc = Math.max(ksc, Math.abs((cdf + 0.5) / N - (2 / Math.PI) * Math.asin(Math.min(1, hi / wm))));
      }
      /* 一维 vs 三维低温标度（Bose 因子；零模取经典极限 1） */
      const bose = y => y < 1e-6 ? 1 : y > 60 ? y * y * Math.exp(-y) : y * y * Math.exp(y) / Math.pow(Math.exp(y) - 1, 2);
      const c1 = T => { let s = 0; for (const x of ev) s += bose(x / (T * KBU)); return s / N; };
      const c3 = T => { let s = 0; const wd = 2 * wm; for (let i = 1; i <= 300; i++) { const x = i / 300 * wd; s += 3 * bose(x / (T * KBU)) * (x / wd) * (x / wd); } return s / 300; };
      const sl = (f, a, z) => Math.log(f(z) / f(a)) / Math.log(z / a);
      /* 单模 MD 实测 ω(k)：过零回归 + Verlet 的 (ωdt)²/24 频移 */
      const n = kmode(), k = 2 * Math.PI * n / N, wp = b.wk(k), per = 2 * Math.PI / wp;
      const c = fresh({}); c.clear();
      for (let i = 0; i < N; i++) c.u[i] = 0.35 * Math.sin(k * i);
      let prev = 0.35 * N / 2, zr = [];
      const lim = Math.min(120000, Math.ceil(4.2 * per));
      for (let q = 0; q < lim; q++) {
        c.step(1); let pr = 0;
        for (let i = 0; i < N; i++) pr += c.u[i] * Math.sin(k * i);
        if (prev > 0 && pr <= 0) zr.push(q + prev / (prev - pr));
        prev = pr; if (zr.length >= 7) break;
      }
      let sx = 0, sy = 0, sxx = 0, sxy = 0; const nz = zr.length;
      for (let j = 0; j < nz; j++) { sx += j; sy += zr[j]; sxx += j * j; sxy += j * zr[j]; }
      const wm2 = 2 * Math.PI / ((nz * sxy - sx * sy) / (nz * sxx - sx * sx));
      return { ks, wc, ev, wm, c: b.sound(), dmax, dabs, dwhere, zero: ev[0], bins, bx, bg, cnt, cdfdev: ksc, s1: sl(c1, 20, 80), s3: sl(c3, 20, 80), c1h: c1(3000), n, k, wp, wmd: wm2, shift: wp * wp / 24, ngap: b.wk(0) };
    }
    function packetData() {                                      /* 档 1：驻波包一分为二 + 回声 */
      const p = fresh({}); p.clear();
      const sig = Math.max(6, 2 * Math.PI / k0 / 2.2);
      for (let i = 0; i < N; i++) p.u[i] = 0.5 * Math.exp(-i * i / (2 * sig * sig)) * Math.cos(k0 * i);
      for (let i = 0; i < N; i++) { const du = (p.u[(i + 1) % N] - p.u[(i - 1 + N) % N]) / 2; p.p[i] = -p.mm[i] * p.vg(k0) * du; }
      const v0 = p.vg(k0), tr = [], wide = [];
      const NS = Math.min(120000, Math.ceil(1.3 * N / v0));
      /* 按环的两侧分别取重心：两半各自的平均距离之和 = 两包间距，它比 ⟨|d|⟩ 干净（不含包络自身宽度的弯曲） */
      const sp = () => { const e = p.siteEnergies(); let nr = 0, dr = 0, nl = 0, dl = 0;
        for (let i = 0; i < N; i++) { let d = i; if (d > N / 2) d -= N; if (d > 0) { nr += d * e[i]; dr += e[i]; } else if (d < 0) { nl += (-d) * e[i]; dl += e[i]; } }
        return (dr > 0 && dl > 0) ? 0.5 * (nr / dr + nl / dl) : NaN; };
      for (let q = 0; q <= NS; q++) {
        if (q % 100 === 0) { wide.push([q, sp()]); if (q % 2000 === 0) tr.push([q, Array.from(p.u)]); }
        p.step(1);
      }
      const tHalf = N / (2 * v0);
      let pk = 0, pt = 0; for (const [x, y] of wide) if (y > pk) { pk = y; pt = x; }
      let dip = NaN, dm = Infinity;
      for (const [x, y] of wide) if (x > 1.05 * N / v0 && y < dm) { dm = y; dip = x; }
      /* 间距对 t 回归（带截距）⇒ 斜率就是 v_g */
      let sx = 0, sy = 0, sxx = 0, sxy = 0, nn = 0;
      for (const [x, y] of wide) {
        if (x < 0.3 * tHalf || x > 0.55 * tHalf || !isFinite(y)) continue;   /* 早了包还叠在一起，晚了开始绕到环的另一侧 */
        sx += x; sy += y; sxx += x * x; sxy += x * y; nn++;
      }
      const slope = nn > 3 ? (nn * sxy - sx * sy) / (nn * sxx - sx * sx) : NaN;
      const vgs = []; for (let i = 0; i <= 40; i++) { const k = Math.PI * i / 40; vgs.push([k, new AM.PH(opt()).vg(k)]); }
      return { wide, tr, v0, NS, tHalf, pt, dip: dip, slope, vAvg: (N / 2) / pt, vEcho: isNaN(dip) ? NaN : (N / 2) / dip, vg: vgs, sig, k: k0, c: p.sound() };
    }
    function defData() {                                         /* 档 2：局域模三方对表 */
      const b = fresh({ m0: mu > 1 ? 2000 / mu : 0 }), e = AM.jacobi(b.dyn(), b.N);
      let hi = 0; for (let i = 1; i < b.N; i++) if (e.values[i] > e.values[hi]) hi = i;
      const wl = Math.sqrt(Math.max(0, e.values[hi])), v = e.vectors[hi];
      const sf = Math.sqrt(v.reduce((a, x) => a + x * x, 0)); for (let i = 0; i < N; i++) v[i] /= sf;
      const band = b.wMax(), loc = wl > band;
      const cf = mu > 1 ? AM.PH.impurity(0.02, 2000, b.mm[0]) : null;
      const kOf = loc && cf ? cf.kappa : NaN;
      /* 本征向量包络：从第二格起比（杂质↔最近邻那一比对不遵守 e^{−κ}，它由边界的 A≠B 决定） */
      const idx = v.map((x, i) => [Math.abs(x), i]).sort((a, c) => c[0] - a[0])[0][1];
      let kx = 0, kn = 0, alt = 0, r1 = NaN;
      const mx = Math.max.apply(null, v.map(Math.abs));
      for (let s = 1; s < Math.min(14, N / 2); s++) {
        const a = v[(idx + s) % N], c = v[(idx + s - 1) % N];
        if (Math.abs(c) < 1e-9 * mx) break;
        const r = Math.abs(a) / Math.abs(c);
        if (s === 1) r1 = r;
        if (s > 1 && r > 1e-9 && r < 0.999) { if (a * c < 0) alt++; kx += Math.log(1 / r); kn++; }
      }
      const kfit = kn ? kx / kn : NaN;
      /* MD 实测：只激这根键（u₀=−½,u₁=½），看它的周期能不能对上对角化给的那一支 */
      const m = fresh({ m0: mu > 1 ? 2000 / mu : 0 }); m.clear();
      { const sh = i => v[i] / Math.sqrt(b.mm[i]); const nn = Math.abs(sh(1) - sh(0)) || 1, sg = Math.sign(sh(1) - sh(0)) || 1; for (let i = 0; i < N; i++) m.u[i] = sg * sh(i) * 1.0 / nn; }   /* 位移形状 = v_i/√m_i（少除这个 √m 就把本征模激成混合物）；再翻个号让首值与 prev 同号，否则回归里混进一个假过零点 */
      let prev = 1, zr = [], tr = [];
      const lim = Math.min(150000, Math.max(6000, Math.ceil(10 * 2 * Math.PI / wl)));
      for (let q = 0; q < lim; q++) {
        m.step(1); const d = m.u[1] - m.u[0];
        if (q % 100 === 0) tr.push([q, d]);
        if (prev > 0 && d <= 0) zr.push(q + prev / (prev - d));
        prev = d; if (zr.length >= 7) break;
      }
      let sx = 0, sy = 0, sxx = 0, sxy = 0; const nz = zr.length;
      for (let j = 0; j < nz; j++) { sx += j; sy += zr[j]; sxx += j * j; sxy += j * zr[j]; }
      const wmd = 2 * Math.PI * ((nz * sxx - sx * sx) / (nz * sxy - sx * sy));
      const far = v.map(Math.abs).reduce((a, x) => a + x, 0) - Math.abs(v[0]) - Math.abs(v[1]);
      /* 非谐把频率随振幅搬走：φ⁴ 硬化 ⇒ 振幅越大越硬 ⇒ 往带外更深处搬（档 4 里关掉弛豫通道的就是它） */
      function wOf(A, gvv) {
        const q = fresh({ m0: mu > 1 ? 2000 / mu : 0, g: gvv }); q.clear();
        const sh = i => v[i] / Math.sqrt(q.mm[i]); const nrm = Math.abs(sh(1) - sh(0)) || 1, sg = Math.sign(sh(1) - sh(0)) || 1;   /* 沿这一支的形状激发：谐盒里它是严格单频 */
        for (let i = 0; i < N; i++) q.u[i] = sg * sh(i) * A / nrm;
        let pr = A, zr = [];
        for (let q2 = 0; q2 < 300000 && zr.length < 5; q2++) {
          q.step(1); const dd = q.u[1] - q.u[0];
          if (pr > 0 && dd <= 0 && (!zr.length || q2 - zr[zr.length - 1] > 100)) zr.push(q2 + pr / (pr - dd));
          pr = dd;
        }
        return zr.length > 3 ? 2 * Math.PI * 3 / (zr[3] - zr[0]) : NaN;
      }
      const wA = [wOf(0.25, gh), wOf(1.6, gh)], wA0 = [wOf(0.25, 0), wOf(1.6, 0)];
      /* 带内对照：把同一根键换软（K′<K 或 M>m），最高支必须退回带内 ⇒ 一维声学带底下没有地方藏 */
      const soft = fresh({ m0: 2000 * Math.max(mu, 1.0001) }), sm = soft.modes(0).sorted;
      return { b, wl, band, loc, v, kOf, kfit, r1, alt, wmd, cf, idx, far: far / (Math.abs(v[0]) + Math.abs(v[1])), nz, tr, sorted: b.modes(0).sorted, softTop: sm[N - 1], m0: b.mm[0], wA, wA0 };
    }
    /* 档 3：C(τ) 分块累加——一条 (盒,种子) 轨迹一块，首帧先给五个盒子各一条，之后每击加一条 */
    const GM = 6000, GL = 900, GST = 4, GSEED = 3;
    let GK = null;
    function gkReset() {
      GK = { per: BOXS.map(() => ({ C: new Float64Array(GL), n: 0 })), q: [] };
      for (let s2 = 0; s2 < GSEED; s2++) for (let i = 0; i < BOXS.length; i++) GK.q.push([i, s2]);
    }
    function gkChunk() {
      if (!GK || !GK.q.length) return true;
      const pi = GK.q.shift(), bx = BOXS[pi[0]], r = GK.per[pi[0]];
      const b = new AM.PH(opt(bx.o)); b.thermal(TT * KBU, rnd(1001 + pi[1]));
      for (let i = 0; i < 1200; i++) b.step(1);
      const S = new Float64Array(GM);
      for (let q = 0; q < GM; q++) { b.step(1); S[q] = b.currentSum(); }
      for (let lag = 0; lag < GL; lag++) {
        let z = 0, n = 0;
        for (let q = 0; q + lag * GST < GM; q += GST) { z += S[q] * S[q + lag * GST]; n++; }
        r.C[lag] = (r.C[lag] * r.n + z / n) / (r.n + 1);
      }
      r.n++;
      return GK.q.length === 0;
    }
    function gkDone() { return GK && GK.q.length === 0; }
    function gkData() {
      if (!GK) gkReset();
      const out = BOXS.map((bx, i) => {
        const C = GK.per[i].C, n = GK.per[i].n, kap = new Float64Array(GL);
        let a = 0;
        for (let lag = 0; lag < GL; lag++) { a += lag ? 0.5 * (C[lag] + C[lag - 1]) * GST : 2 * C[0]; kap[lag] = a / (N * Math.pow(TT * KBU, 2)); }
        const sl = (x, y) => Math.log(Math.abs(kap[y] / kap[x])) / Math.log(y / x);
        let dmax = 0, mn = Infinity;
        for (let lag = 0; lag < GL; lag++) { dmax = Math.max(dmax, Math.abs(C[lag] - C[0])); mn = Math.min(mn, C[lag]); }
        return { l: bx.l, C, kap, n, tail: C[GL - 1] / (C[0] || 1), scale: sl(150, GL - 1), min: mn, drift: dmax / (C[0] || 1) };
      });
      out.have = GK.per[0].n; out.want = GSEED;
      return out;
    }
    /* 档 4 是长积分：每条轨迹带着自己的盒子状态，一块只走 SEG 步（单步/每帧一块，换参数即重来） */
    const TAUG = [1.6, 2.2, 4, 9], TNS = 40000, TEV = 2000, TSEED = 2, SEG = 2000;
    let TAU = null;
    /* 局域模 = 在杂质格点上权重最大的那一支。不能用"最高本征值"：非谐盒里 3g·Δu² 会让某根被拉长的键
       临时变硬，凭空造出更高的一支（那是热键自陷模，不是我们要跟踪的那一根）。g=0 时两者重合。 */
    function localOf(b) {
      const e = AM.jacobi(b.dyn(), b.N); let hi = 0, bs = -1;
      for (let i = 0; i < b.N; i++) {
        const v = e.vectors[i], sc = Math.abs(v[0]) + 1e-12 * Math.sqrt(Math.max(0, e.values[i]));
        if (sc > bs) { bs = sc; hi = i; }
      }
      const w = Math.sqrt(Math.max(0, e.values[hi])), v = e.vectors[hi].slice();
      const sf = Math.sqrt(v.reduce((x, y) => x + y * y, 0)); for (let i = 0; i < b.N; i++) v[i] /= sf;
      return { w, v, all: e.values };
    }
    function newRow(gm, ghv) {
      const r = { gm, gh: ghv, sum: new Float64Array(Math.floor(TNS / TEV)), t: 0, acc: 0, cnt: 0, j: 0, w: 0, seeds: 0, live: false };
      return r;
    }
    function rowStart(r, seed) {
      r.b = new AM.PH(opt({ m0: 2000 / r.gm, g: r.gh }));
      r.b.thermal(TT * KBU, rnd(2001 + seed * 977));
      for (let i = 0; i < 1200; i++) r.b.step(1);
      const ref = localOf(new AM.PH(opt({ m0: 2000 / r.gm })));   /* g=0 参考盒上那一支：设计出来的局域模，不受瞬时硬化干扰 */
      r.w = ref.w; r.v = ref.v;
      let base = 0; for (let i = 0; i < 600; i++) { r.b.step(1); base += r.b.modeE(r.v, r.w); } r.base = base / 600;
      const D = Math.sqrt(2 * 0.05) / r.w;                /* 沿这一支灌进 0.05 Ha */
      for (let i = 0; i < r.b.N; i++) r.b.u[i] += r.v[i] * D / Math.sqrt(r.b.mm[i]);
      r.e0 = r.b.modeE(r.v, r.w) - r.base;
      r.acc = 0; r.cnt = 0; r.j = 0; r.t = 0; r.live = true;
    }
    function rowStep(r) {                                /* 走 SEG 步，按 TEV 分窗累加 */
      if (!r.live) rowStart(r, r.seeds);
      let k = 0;
      while (k < SEG && r.t < TNS) {
        r.b.step(1); r.t++; k++;
        r.acc += r.b.modeE(r.v, r.w) - r.base; r.cnt++;
        if (r.cnt === TEV) { r.sum[r.j++] = r.acc / TEV; r.acc = 0; r.cnt = 0; }
      }
      if (r.t >= TNS) { r.live = false; r.seeds++; }
      return r.t >= TNS;
    }
    function tauReset() {
      TAU = { rows: TAUG.map(gm => newRow(gm, gh > 0 ? gh : 0.2)), ctrl: newRow(TAUG[1], 0) };
    }
    function tauChunk() {
      if (!TAU) tauReset();
      const r = TAU.rows.find(x => x.seeds < TSEED);
      if (r) rowStep(r); else if (TAU.ctrl.seeds < 1) rowStep(TAU.ctrl);
      return tauDone();
    }
    function tauDone() { return TAU && TAU.rows.every(r => r.seeds >= TSEED) && TAU.ctrl.seeds >= 1; }
    function tauData() {
      if (!TAU) tauReset();
      const band = 2 * Math.sqrt(0.02 / 2000);
      const rows = TAU.rows.filter(r => r.seeds > 0 && r.sum[0] > 0).map(r => {
        const f = Array.from(r.sum, x => x / r.sum[0]);
        let tau = NaN;
        for (let j = 0; j < f.length; j++) if (!(tau > 0) && f[j] < 1 / Math.E) tau = j * TEV;
        return { f, ratio: r.w / band, tau, nb: f.length, gm: r.gm, seeds: r.seeds };
      });
      const hc = TAU.ctrl.seeds > 0 && TAU.ctrl.sum[0] > 0 ? Array.from(TAU.ctrl.sum, x => x / TAU.ctrl.sum[0]) : [];
      return { rows, band, harm: { f: hc, last: hc.length ? hc[hc.length - 1] : NaN }, NS: TNS, EV: TEV, SEG, seeds: TSEED, done: tauDone(), have: TAU.rows.reduce((a, r) => a + r.seeds, 0) };
    }
    function build(force) {
      const k = key();
      if (!force && CK === k) return;
      CK = k; CL = null;
      if (gear === 0) CL = { d: bandData() };
      else if (gear === 1) CL = { d: packetData() };
      else if (gear === 2) CL = { d: defData() };
      else if (gear === 3) { gkReset(); for (let i = 0; i < BOXS.length; i++) gkChunk(); CL = { d: gkData() }; }
      else { tauReset(); tauChunk(); tauChunk(); CL = { d: tauData() }; }
      if (gear !== 4) CL.d2 = null;
      t = 0; trail = []; S = []; fcur = [];
      if (gear === 0) { box = fresh({}); const n = CL.d.n, kk = 2 * Math.PI * n / N; box.clear(); for (let i = 0; i < N; i++) box.u[i] = 0.35 * Math.sin(kk * i); }
      if (gear === 1) { const p = packetLive(); box = p; }
      if (gear === 2) { box = fresh({ m0: mu > 1 ? 2000 / mu : 0 }); box.clear(); box.u[0] = -0.5; box.u[1] = 0.5; }
      if (gear === 3) { box = fresh({ g: gh }); box.thermal(TT * KBU, rnd(31)); for (let i = 0; i < 600; i++) box.step(1); }
      if (gear === 4) {
        box = fresh({ m0: mu > 1 ? 2000 / mu : 0, g: gh > 0 ? gh : 0.2 });
        box.thermal(TT * KBU, rnd(41));
        for (let i = 0; i < 800; i++) box.step(1);
        const e = AM.jacobi(box.dyn(), N); let hi = 0;
        for (let i = 1; i < N; i++) if (e.values[i] > e.values[hi]) hi = i;
        liveW = Math.sqrt(Math.max(0, e.values[hi])); liveV = e.vectors[hi].slice();
        const sf = Math.sqrt(liveV.reduce((a, x) => a + x * x, 0)); for (let i = 0; i < N; i++) liveV[i] /= sf;
        fbase = 0; for (let i = 0; i < 300; i++) { box.step(1); fbase += box.modeE(liveV, liveW); } fbase /= 300;
        const D = Math.sqrt(2 * 0.05) / liveW;
        for (let i = 0; i < N; i++) box.u[i] += liveV[i] * D / Math.sqrt(box.mm[i]);
        inj0 = box.modeE(liveV, liveW) - fbase;
      }
    }
    function packetLive() {
      const p = fresh({}); p.clear();
      const sig = Math.max(6, 2 * Math.PI / k0 / 2.2);
      for (let i = 0; i < N; i++) p.u[i] = 0.5 * Math.exp(-i * i / (2 * sig * sig)) * Math.cos(k0 * i);
      for (let i = 0; i < N; i++) { const du = (p.u[(i + 1) % N] - p.u[(i - 1 + N) % N]) / 2; p.p[i] = -p.mm[i] * p.vg(k0) * du; }
      return p;
    }

    /* ---------------- 每帧 ---------------- */
    function step() {
      if (!CL) build(true);
      if (gear === 4 && !tauDone()) { tauChunk(); CL.d = tauData(); return; }
      if (gear === 3 && !gkDone()) { gkChunk(); CL.d = gkData(); return; }
      const sp = gear === 1 ? 60 : gear === 3 ? 20 : 30;
      if (!box) return;
      for (let i = 0; i < sp; i++) box.step(1);
      t += sp;
      if (gear === 3) S.push([t, box.currentSum()]);
      if (gear === 4) fcur.push([t, (box.modeE(liveV, liveW) - fbase) * 2625.5 / Math.max(inj0, 1e-12)]);
      if (S.length > 700) S.shift();
      if (fcur.length > 900) fcur.shift();
    }

    /* ---------------- 实景图（simCanvas） ---------------- */
    function draw(ctx, W, H) {
      ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
      if (!CL) build(true);
      const d = CL.d;
      chainStrip(ctx, W, 120);
      if (gear === 0) { modePanel(ctx, 130, W, H, d); barPanel(ctx, W, H, [['ω(k) 与对角化', d.wm.toFixed(4)], ['带顶/最低比', (d.wm / Math.max(d.ev[1], 1e-12)).toExponential(1)], ['零模 ω₀', d.zero.toExponential(2)]], '谱读数'); }
      else if (gear === 1) { widePanel(ctx, 130, W, H, d); barPanel(ctx, W, H, [['v_g 闭式', d.v0.toExponential(3)], ['再碰面 N/(2v_g)', d.tHalf.toFixed(0)], ['回声 N/v_g', (2 * d.tHalf).toFixed(0)]], '回波读数'); }
      else if (gear === 2) { envPanel(ctx, 130, W, H, d); barPanel(ctx, W, H, [['ω_local', d.wl.toExponential(4)], ['带顶', d.band.toExponential(4)], [d.loc ? '带外局域' : '带内扩展', '局域长 ' + (d.kOf ? (1 / d.kOf).toFixed(2) : '—') + ' a₀']], '局域模读数'); }
      else if (gear === 3) { curPanel(ctx, 130, W, H, d); barPanel(ctx, W, H, [['dt=1 a.u.', '='+FS.toFixed(4)+' fs'], ['k_BT', (TT * KBU).toExponential(2) + ' Ha'], ['总键流 S', box ? box.currentSum().toExponential(2) : '—']], '输运读数'); }
      else { decayPanel(ctx, 130, W, H, d); barPanel(ctx, W, H, [['攒到第几格', (d ? d.rows.length : 0) + '/4 档 × ' + (d ? d.seeds : 0) + ' 种子'], ['单条窗口', (d ? d.NS : 0) + ' 步 = ' + (d ? (d.NS * FS).toFixed(0) : '—') + ' fs'], ['纯谐对照 f(末)', d && isFinite(d.harm.last) ? d.harm.last.toFixed(4) : '待算']], '弛豫读数'); }
    }
    function chainStrip(ctx, W, Hh) {
      const y0 = 34, sc = 30, x0 = 24, dx = (W - 60) / Math.max(1, N - 1);
      ctx.strokeStyle = '#16263f'; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(x0, y0); ctx.lineTo(x0 + dx * (N - 1), y0); ctx.stroke();
      const u = box ? box.u : new Float64Array(N);
      for (let i = 0; i < N; i++) {
        const x = x0 + dx * i, y = y0 - Math.max(-1.6, Math.min(1.6, u[i])) * sc;
        if (i) { ctx.strokeStyle = (gear === 2 && i === 1) ? C.amber : '#2f5a8f'; ctx.lineWidth = (gear === 2 && i === 1) ? 2.4 : 1; ctx.beginPath(); ctx.moveTo(x0 + dx * (i - 1), y0 - Math.max(-1.6, Math.min(1.6, u[i - 1])) * sc); ctx.lineTo(x, y); ctx.stroke(); }
        ctx.fillStyle = (gear >= 2 && i === 0) ? C.red : C.cyan;
        ctx.beginPath(); ctx.arc(x, y, (gear >= 2 && i === 0) ? 5 : 3, 0, 7); ctx.fill();
      }
      const last = x0 + dx * (N - 1) + dx * 0.55;
      ctx.strokeStyle = '#3d6ea8'; ctx.setLineDash([3, 3]);
      ctx.beginPath(); ctx.arc((x0 + last) / 2, y0, (last - x0 - dx * (N - 1)) / 2 + 2, -1.2, 1.2); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = C.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('周期边界：' + (N - 1) + '→0 是同一根键', last - 78, y0 + 44);
      ctx.fillText(GM[gear] + ' · t=' + t + ' a.u.（' + (t * FS).toFixed(0) + ' fs） · N=' + N, x0, 4);
    }
    function modePanel(ctx, top, W, H, d) {
      const p = { l: 46, r: 10, t: top + 6, b: 26 }, hh = H - top - 6;
      const prof = []; for (let i = 0; i < N; i++) prof.push([i, box ? box.u[i] : Math.sin(d.k * i)]);
      AM.plot(ctx, W / 2, hh, p, [{ x: prof.map(v => v[0]), y: prof.map(v => v[1]), color: C.cyan, w: 2, label: 'n=' + d.n + ' 模（MD 进行中）' }], { x0: 0, x1: N - 1, xlabel: 'u_i 沿链（当前档：一个本征模在跑）' });
      const q = { l: W / 2 + 12, r: 10, t: top + 6, b: 26, keep: true };
      AM.plot(ctx, W, H, q, [{ x: d.ev.map((v, i) => i), y: d.ev, color: C.purple, w: 2, label: '对角化 ω_n' },
      { x: d.ev.map((v, i) => i), y: d.ev.map((v, i) => d.wm * Math.abs(Math.sin(Math.PI * i / N))), color: C.amber, w: 1.4, dash: [4, 3], label: '闭式 2ω₀|sin(πn/N)|', row: 1 }],
        { x0: 0, x1: N - 1, xlabel: 'N 支本征频：可积盒子的全部指纹' });
    }
    function widePanel(ctx, top, W, H, d) {
      const p = { l: 46, r: 10, t: top + 6, b: 26 }, hh = H - top - 6;
      AM.plot(ctx, W / 2, hh, p, [{ x: d.wide.map(v => v[0]), y: d.wide.map(v => v[1]), color: C.cyan, w: 2, label: '⟨|d|⟩ 包心离原点' }],
        { x0: 0, x1: Math.max(1, d.NS), xlabel: '一分为二 → 对面再碰面 → 回到原点' });
      const q = { l: W / 2 + 12, r: 10, t: top + 6, b: 26, keep: true };
      AM.plot(ctx, W, H, q, [{ x: d.vg.map(v => v[0]), y: d.vg.map(v => v[1] / d.vg[0][1]), color: C.green, w: 2, label: 'v_g(k)/c = cos(k/2)' },
      { x: [d.k], y: [d.v0 / d.c], color: C.amber, w: 1, label: '当前 k₀', row: 1 }],
        { x0: 0, x1: Math.PI, xlabel: '群速：带边躺平（慢声）；这就是回声时间的来源' });
    }
    function envPanel(ctx, top, W, H, d) {
      const p = { l: 46, r: 10, t: top + 6, b: 26 }, hh = H - top - 6;
      const ii = [], vv = [], ee = [];
      for (let i = 0; i < N; i++) { ii.push(i); vv.push(Math.abs(d.v[i]) * 10); ee.push(Math.exp(-d.kOf * i) * 10); }
      AM.plot(ctx, W / 2, hh, p, [{ x: ii, y: vv, color: C.cyan, w: 2, label: '|本征向量|×10' },
      { x: ii, y: ee, color: C.amber, w: 1.4, dash: [5, 3], label: '闭式 e^{−κi}×10', row: 1 }], { x0: 0, x1: Math.min(N - 1, 20), xlabel: '包络衰减（半对数感觉，看前 20 格）' });
      const q = { l: W / 2 + 12, r: 10, t: top + 6, b: 26, keep: true };
      const sp = [], cl = [];
      for (let i = 0; i < N; i++) { sp.push(i); cl.push(d.band); }
      AM.plot(ctx, W, H, q, [
        { x: sp, y: d.sorted, color: C.purple, w: 2, label: '带内 N 支' },
      { x: sp, y: sp.map(() => d.wl), color: C.red, w: 1.6, dash: [6, 3], label: d.loc ? '带外局域模' : '最高支（仍在带内）', row: 1 },
      { x: sp, y: cl, color: C.text, w: 1, dash: [2, 4], label: '带顶 ω_max', row: 2 }], { x0: 0, x1: N - 1, xlabel: '谱：带外多出来的那一支就是局域模' });
    }
    function curPanel(ctx, top, W, H, d) {
      const p = { l: 52, r: 10, t: top + 6, b: 26 }, hh = H - top - 6;
      const b0 = d[0], mx = Math.max.apply(null, b0.C.slice(0, 300).map(Math.abs)) || 1;
      AM.plot(ctx, W / 2, hh, p, [{ x: Array.from({ length: 300 }, (v, i) => i * 4), y: Array.from(b0.C.slice(0, 300), v => v / mx), color: C.cyan, w: 2, label: '谐振·干净 C(τ)/C(0)' }],
        { x0: 0, x1: 1196, y0: -0.2, xlabel: '总键流自相关：不衰减 = 无限热导' });
      const q = { l: W / 2 + 12, r: 10, t: top + 6, b: 26, keep: true };
      const cols = [C.cyan, C.text, C.green, C.amber, C.red];
      const ser = d.map((r, i) => ({ x: Array.from({ length: 150 }, (v, j) => Math.log10(1 + j * 8)), y: r.kap.slice(0, 1200, 8).map(v => Math.log10(Math.max(1e-30, Math.abs(v)))), color: cols[i % 5], w: 2, label: r.l.slice(0, 6), row: i }));
      AM.plot(ctx, W, H, q, ser, { x0: 0, x1: Math.log10(1200), xlabel: 'κ(τ) 双对数（斜率=标度指数；1=弹道）' });
    }
    function decayPanel(ctx, top, W, H, d) {
      const p = { l: 52, r: 10, t: top + 6, b: 26 }, hh = H - top - 6;
      const cols = [C.cyan, C.green, C.amber, C.red];
      const ser = (d ? d.rows : []).map((r, i) => ({ x: r.f.map((v, j) => j * 2), y: r.f, color: cols[i % 4], w: 2, label: r.ratio.toFixed(2) + 'ωmax', row: i }));
      if (!ser.length) ser.push({ x: [0, 1], y: [1, 1], color: C.text, w: 1, label: '攒数据中…' });
      AM.plot(ctx, W / 2, hh, p, ser, { x0: 0, x1: 40, y0: -0.2, xlabel: '局域模能量 f(t)（单条轨迹基线扣除）' });
      const q = { l: W / 2 + 12, r: 10, t: top + 6, b: 26, keep: true };
      const xs = [], ys = [];
      for (const r of (d ? d.rows : [])) { xs.push(r.ratio); ys.push(isNaN(r.tau) ? 40 : r.tau * FS); }
      AM.plot(ctx, W, H, q, [{ x: xs, y: ys, color: C.pink, w: 2, label: 'τ vs 能隙（右端=窗口外）' }], { x0: 1, x1: 2.4, xlabel: '能隙定律：跨过 2ω_max 后 τ 出窗口' });
    }
    function barPanel(ctx, W, H, rows, title) {
      const y = H - 46;
      ctx.fillStyle = '#0a1526'; ctx.fillRect(24, y, W - 34, 40);
      ctx.strokeStyle = C.axis; ctx.strokeRect(24.5, y + .5, W - 35, 39);
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillStyle = C.text; ctx.fillText(title, 30, y + 3);
      rows.forEach((r, i) => {
        const x = 30 + i * ((W - 60) / 3);
        ctx.fillStyle = C.purple; ctx.fillText(r[0], x, y + 17);
        ctx.fillStyle = C.amber; ctx.fillText(String(r[1]), x, y + 29);
      });
    }

    /* ---------------- 下图：闭式对表 ---------------- */
    function chart(ctx, W, H) {
      ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
      if (!CL) build(true);
      const d = CL.d, Ht = H - 132;
      if (gear === 0) chart0(ctx, W, H, d);
      else if (gear === 1) chart1(ctx, W, H, d);
      else if (gear === 2) chart2(ctx, W, H, d);
      else if (gear === 3) chart3(ctx, W, H, d);
      else chart4(ctx, W, H, d);
      /* 下横条：本机代价（每帧步数 × 格点 ⇒ 每帧工作量） */
      const p = { l: 46, r: 10, t: Ht + 8, b: 20, keep: true };
      const spf = [30, 60, 30, 20, 30][gear], work = [0, 1, 2, 3, 4].map(g => (spf * N * (g === 3 ? 15 : g === 4 ? 12 : 1)) / 1000);
      AM.plot(ctx, W, H, p, [{ x: [0, 1, 2, 3, 4], y: work.map(x => Math.log10(Math.max(1e-3, x))), color: C.green, w: 2, label: '每帧工作量 log₁₀(千次格点更新)' }],
        { x0: -0.4, x1: 4.4, xlabel: '五档的每帧代价（长积分都拆进"懒算"里：档 3 一次、档 4 每次点一步）' });
    }
    function chart0(ctx, W, H, d) {
      const Ht = H - 132, w2 = (W - 56) / 2;
      const p1 = { l: 46, r: w2 + 8, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p1, [{ x: d.ks, y: d.wc, color: C.cyan, w: 2.2, label: '闭式 ω(k)' },
      { x: d.ev.map((v, i) => Math.min(Math.PI, 2 * Math.PI * i / N)), y: d.ev, color: C.amber, w: 1, label: '' }],
        { x0: 0, x1: Math.PI, y0: 0, xlabel: '一维单原子链色散：带顶 π 处 v_g=0' });
      const p2 = { l: 46 + w2, r: 8, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p2, [{ x: d.bx, y: d.cnt, color: C.purple, w: 2, label: '分箱计数' },
      { x: d.bx, y: d.bg, color: C.pink, w: 1.5, dash: [5, 3], label: '闭式 N·ΔF（van Hove）', row: 1 }],
        { x0: 0, x1: d.wm * 1.02, y0: 0, xlabel: '一维态密：带顶发散（可积）' });
      const p3 = { l: 46, r: w2 + 8, t: Ht + 8, b: 22, keep: true };
      const Ts = []; for (let i = 0; i < 26; i++) Ts.push(8 * Math.pow(1.5, i));
      const bose = y => y < 1e-6 ? 1 : y > 60 ? y * y * Math.exp(-y) : y * y * Math.exp(y) / Math.pow(Math.exp(y) - 1, 2);
      const c1 = Ts.map(T => { let s = 0; for (const x of d.ev) s += bose(x / (T * KBU)); return s / N / Math.log(1.5); });
      const c3 = Ts.map(T => { let s = 0; const wd = 2 * d.wm; for (let i = 1; i <= 200; i++) { const x = i / 200 * wd; s += 3 * bose(x / (T * KBU)) * (x / wd) * (x / wd); } return s / 200 / Math.log(1.5); });
      AM.plot(ctx, W, H, p3, [{ x: c1, y: c1.map((v, i) => Math.log(Ts[i])), color: '', w: 1, label: '' },
      { x: Ts.map(T => Math.log(T)), y: c1.map(v => v).map((v, i) => Math.log(Math.max(1e-12, v))), color: C.cyan, w: 2, label: '本站 1-D：斜率 ' + d.s1.toFixed(2) },
      { x: Ts.map(T => Math.log(T)), y: c3.map(v => Math.log(Math.max(1e-12, v))), color: C.amber, w: 1.6, dash: [5, 3], label: '3-D Debye：斜率 ' + d.s3.toFixed(2), row: 1 }],
        { x0: Math.log(8), x1: Math.log(Ts[Ts.length - 1]), xlabel: '低温热容标度 C∝T^d：维度写在态密里' });
      const p4 = { l: 46 + w2, r: 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p4, [{ x: [0, 1, 2], y: [Math.log10(Math.max(1e-18, d.dmax)), Math.log10(Math.max(1e-18, Math.abs(d.wmd - d.wp))), Math.log10(Math.max(1e-18, d.shift))], color: C.green, w: 2, label: 'log₁₀：谱偏差｜MD频移｜(ωdt)²/24' }],
        { x0: -0.4, x1: 2.4, xlabel: '三条精度账（最后两条应当重合 = 积分器的色散）' });
      ctx.fillStyle = C.text; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
      ctx.fillText('MD 实测 ω=' + d.wmd.toExponential(4) + ' vs 闭式 ' + d.wp.toExponential(4), 50, H - 138);
    }
    function chart1(ctx, W, H, d) {
      const Ht = H - 132, w2 = (W - 56) / 2;
      const p1 = { l: 46, r: w2 + 8, t: 10, b: 24, keep: true };
      const tr = d.tr || [];
      const ser = []; const cols = [C.text, C.cyan, C.green, C.amber, C.red];
      for (let i = 0; i < tr.length; i++) ser.push({ x: Array.from({ length: N }, (v, j) => j), y: tr[i][1], color: cols[i % 5], w: 1.6, label: 't=' + tr[i][0], row: i });
      AM.plot(ctx, W, Ht, p1, ser, { x0: 0, x1: N - 1, xlabel: '波包快照（每 2000 步一帧）：先分、后合、再回原点' });
      const p2 = { l: 46 + w2, r: 8, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p2, [{ x: d.wide.map(v => v[0]), y: d.wide.map(v => v[1]), color: C.cyan, w: 2, label: '⟨|d|⟩ 实测' },
      { x: [d.tHalf, d.tHalf], y: [0, Math.max.apply(null, d.wide.map(v => v[1]))], color: C.amber, w: 1, label: 'N/(2v_g)=' + d.tHalf.toFixed(0) },
      { x: [2 * d.tHalf, 2 * d.tHalf], y: [0, Math.max.apply(null, d.wide.map(v => v[1]))], color: C.red, w: 1, label: 'N/v_g=' + (2 * d.tHalf).toFixed(0), row: 1 }],
        { x0: 0, x1: Math.max(1, d.NS), y0: 0, xlabel: '再碰面与回声：两条竖线是闭式给的' });
      const p3 = { l: 46, r: w2 + 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p3, [{ x: d.vg.map(v => v[0]), y: d.vg.map(v => v[1]), color: C.green, w: 2, label: 'v_g(k)=(K/m)sin k/ω' }], { x0: 0, x1: Math.PI, y0: 0, xlabel: '群速：带边归零 ⇒ 慢声' });
      const p4 = { l: 46 + w2, r: 8, t: Ht + 8, b: 22, keep: true };
      const kk = []; for (let i = 0; i <= 40; i++) kk.push(Math.PI * i / 40);
      AM.plot(ctx, W, H, p4, [{ x: kk, y: kk.map(k => (new AM.PH(opt())).wk(k)), color: C.purple, w: 2, label: 'ω(k)' },
      { x: kk, y: kk.map(k => d.c * k), color: C.text, w: 1.2, dash: [4, 3], label: '线性外推 ck', row: 1 }], { x0: 0, x1: Math.PI, y0: 0, xlabel: '色散弯多少 = 准粒子寿命的敌人' });
    }
    function chart2(ctx, W, H, d) {
      const Ht = H - 132, w2 = (W - 56) / 2;
      const p1 = { l: 46, r: w2 + 8, t: 10, b: 24, keep: true };
      const rr = [1.08, 1.5, 2, 3, 4.5, 6, 9];
      AM.plot(ctx, W, Ht, p1, [{ x: rr.map(m => m), y: rr.map(m => AM.PH.impurity(0.02, 2000, 2000 / m).w / d.band), color: C.cyan, w: 2.2, label: '闭式 ω_local/ω_max' },
      { x: [2], y: [2], color: C.amber, w: 1, label: '' },
      { x: [1, 9], y: [2, 2], color: C.red, w: 1.2, dash: [5, 3], label: '2·ω_max（两声子运动学上界）', row: 1 }],
        { x0: 1, x1: 9, y0: 1, xlabel: '能隙是"换质量"换出来的（μ=m/M）' });
      const p2 = { l: 46 + w2, r: 8, t: 10, b: 24, keep: true };
      const kk = [1.2, 1.6, 2.2, 3.2, 5, 9, 20, 60];
      AM.plot(ctx, W, Ht, p2, [{ x: kk, y: kk.map(m => AM.PH.impurity(0.02, 2000, 2000 / m).kappa), color: C.green, w: 2, label: 'κ（闭式）' },
      { x: [d.cf ? mu : 1], y: [d.kfit], color: C.amber, w: 1, label: '本征向量拟合 ' + (isFinite(d.kfit) ? d.kfit.toFixed(3) : '—') }],
        { x0: 1, x1: 60, xlabel: '衰减常数 κ：局域长 = 1/κ' });
      const p3 = { l: 46, r: w2 + 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p3, [{ x: d.tr.map(v => v[0]), y: d.tr.map(v => v[1]), color: C.cyan, w: 2, label: 'u₁−u₀（只激这根键）' }],
        { x0: 0, x1: d.tr.length ? d.tr[d.tr.length - 1][0] : 1, xlabel: 'MD 实测周期 vs 本征值（三方对表的第三条）' });
      const p4 = { l: 46 + w2, r: 8, t: Ht + 8, b: 22, keep: true };
      const mm = [1.2, 1.6, 2.2, 3.2, 5, 9, 20, 60];
      AM.plot(ctx, W, H, p4, [{ x: mm.map(m => AM.PH.impurity(0.02, 2000, 2000 / m).w / d.band), y: mm.map(m => 1 / AM.PH.impurity(0.02, 2000, 2000 / m).kappa), color: C.green, w: 2, label: '轻杂质 1/κ' },
      { x: [d.wl / d.band], y: [isFinite(d.kfit) && d.kfit > 0 ? 1 / d.kfit : NaN], color: C.amber, w: 1, label: '本档拟合 ' + (isFinite(d.kfit) ? d.kfit.toFixed(3) : '—'), row: 1 }],
        { x0: 1, x1: 6, y0: 0, xlabel: '局域长 vs 能隙：越靠带边越扩展' });
    }
    function chart3(ctx, W, H, d) {
      const Ht = H - 132, w2 = (W - 56) / 2;
      const cols = [C.cyan, C.text, C.green, C.amber, C.red];
      const p1 = { l: 46, r: w2 + 8, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p1, d.map((r, i) => ({ x: Array.from({ length: 60 }, (v, j) => j * 20), y: r.C.slice(0, 1200, 20).map(v => v / (r.C[0] || 1)), color: cols[i % 5], w: 2, label: r.l.slice(0, 5), row: i })),
        { x0: 0, x1: 1180, xlabel: 'C(τ)/C(0)：不衰减的档位 = 无限热导' });
      const p2 = { l: 46 + w2, r: 8, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p2, d.map((r, i) => ({ x: r.kap.slice(0, 900, 30).map((v, j) => Math.log10(1 + j * 30)), y: r.kap.slice(0, 900, 30).map(v => Math.log10(Math.max(1e-30, Math.abs(v)))), color: cols[i % 5], w: 2, label: '', row: i })),
        { x0: 0, x1: Math.log10(900), xlabel: 'κ(τ) 双对数' });
      const p3 = { l: 46, r: w2 + 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p3, [{ x: d.map((r, i) => i), y: d.map(r => r.scale), color: C.pink, w: 2, label: '标度指数 d lg κ/d lg τ' },
      { x: [-0.4, 4.4], y: [1, 1], color: C.text, w: 1.2, dash: [4, 3], label: '1 = 弹道', row: 1 }], { x0: -0.4, x1: 4.4, xlabel: '五档排序：越靠 1 越不像傅里叶' });
      const p4 = { l: 46 + w2, r: 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p4, [{ x: d.map((r, i) => i), y: d.map(r => r.tail), color: C.amber, w: 2, label: 'C(τ_max)/C(0)' },
      { x: d.map((r, i) => i), y: d.map(r => Math.min(0, r.min / (r.C[0] || 1))), color: C.red, w: 2, label: '最小值（可为负=回流）', row: 1 }], { x0: -0.4, x1: 4.4, y0: -0.4, xlabel: '相关性还剩多少' });
    }
    function chart4(ctx, W, H, d) {
      const Ht = H - 132, w2 = (W - 56) / 2;
      if (!d) { ctx.fillStyle = C.text; ctx.fillText('攒 τ_vib 数据中：按 单步 继续', 50, 40); return; }
      const cols = [C.cyan, C.green, C.amber, C.red];
      const p1 = { l: 46, r: w2 + 8, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p1, d.rows.map((r, i) => ({ x: r.f.map((v, j) => j * 2), y: r.f, color: cols[i % 4], w: 2, label: r.ratio.toFixed(2) + 'ωmax', row: i })),
        { x0: 0, x1: 40, y0: -0.3, xlabel: 'f(t)=E_local(t)/E_local(0)（fs）' });
      const p2 = { l: 46 + w2, r: 8, t: 10, b: 24, keep: true };
      const xs = d.rows.map(r => r.ratio), ys = d.rows.map(r => isNaN(r.tau) ? 42 : r.tau * FS);
      AM.plot(ctx, W, Ht, p2, [{ x: xs, y: ys, color: C.pink, w: 2.4, label: 'τ(1/e)' },
      { x: [2, 2], y: [0, 45], color: C.red, w: 1.2, dash: [5, 3], label: '2·ω_max（运动学上界，本站无三次项⇒最低阶在 3ω_max）', row: 1 }], { x0: 1, x1: 2.4, y0: 0, xlabel: '窗口内还剩多少：能隙越大剩越多（不是关道判据）' });
      const p3 = { l: 46, r: w2 + 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p3, [{ x: d.harm.f.map((v, j) => (j + 1) * d.EV * FS / 1000), y: d.harm.f, color: C.text, w: 2.2, dash: [6, 3], label: 'g=0 对照' },
      { x: d.rows.length ? d.rows[0].f.map((v, j) => j * 2 * FS / 1000) : [], y: d.rows.length ? d.rows[0].f : [], color: C.cyan, w: 2, label: 'g=' + gh.toFixed(2), row: 1 }],
        { x0: 0, x1: 1, y0: -0.2, xlabel: '谐盒一条直线 = 经典 MD 的 VHR 死结' });
      const p4 = { l: 46 + w2, r: 8, t: Ht + 8, b: 22, keep: true };
      AM.plot(ctx, W, H, p4, [{ x: fcur.map(v => v[0] * FS), y: fcur.map(v => v[1]), color: C.amber, w: 2, label: '实景键能 (kJ/mol)' }],
        { x0: 0, x1: Math.max(10, t * FS), y0: 0, xlabel: '当前盒子这根键的能量（每帧 30 步，正在跑）' });
    }

    /* ---------------- 读数 ---------------- */
    function metrics() {
      if (!CL) build(true);
      const d = CL.d;
      if (gear === 0) return [
        '谱：ω_n=2ω₀|sin(πn/N)| 与 Jacobi 逐支比，最大相对差 ' + d.dmax.toExponential(2) + '（n=' + d.dwhere + '）；绝对口径（对带顶）' + d.dabs.toExponential(2) + '；零模 ' + d.zero.toExponential(2) + '（带顶 ' + d.wm.toExponential(3) + '）',
        '声速 c=√(K/m)=' + d.c.toExponential(4) + ' ⇒ 绕盒一圈 N/c=' + (N / d.c).toFixed(0) + ' a.u.；带边 ω_max=' + d.wm.toExponential(4) + '（' + (d.wm / d.c).toFixed(2) + 'c）',
        'MD 实测单模 ω=' + d.wmd.toExponential(5) + ' vs 闭式 ' + d.wp.toExponential(5) + '：偏差 ' + Math.abs(d.wmd / d.wp - 1).toExponential(2) + '，Verlet 的 (ωdt)²/24=' + d.shift.toExponential(2) + ' ⇒ 是积分器的色散，不是物理',
        'van Hove：CDF 对 (2/π)arcsin(ω/ω_max) 台阶差 ' + d.cdfdev.toFixed(4) + '（~1/(2N)=' + (1 / (2 * N)).toFixed(4) + '）；带顶箱 ' + d.cnt[d.bins - 1] + ' 支（平均 ' + (N / d.bins).toFixed(1) + '）；低温斜率 1-D ' + d.s1.toFixed(2) + ' vs 3-D ' + d.s3.toFixed(2) + '，高温 C/Nk_B→' + d.c1h.toFixed(3)
      ];
      if (gear === 1) return [
        '波包：真位移场必带 ±k₀ 一对 ⇒ 一分为二。用"在两格半处相遇"反推平均速率 (N/2)/t_相遇=' + d.vAvg.toExponential(4) + ' vs 闭式 v_g=' + d.v0.toExponential(4) + '（比 ' + (d.vAvg / d.v0).toFixed(3) + '）；逐时刻矩的斜率 ' + (isFinite(d.slope) ? d.slope.toExponential(4) : '—') + ' 偏 ' + ((d.slope / d.v0 - 1) * 100).toFixed(0) + ' %——早期两包还叠着、晚期开始绕环，所以时间锚点才是硬的',
        '再碰面：实测 t=' + d.pt + ' vs 闭式 N/(2v_g)=' + d.tHalf.toFixed(0) + '（比 ' + (d.pt / d.tHalf).toFixed(3) + '）；回声：实测 t=' + (isNaN(d.dip) ? '窗口内未见' : d.dip) + ' vs N/v_g=' + (2 * d.tHalf).toFixed(0) + (isNaN(d.dip) ? '' : '（比 ' + (d.dip / (2 * d.tHalf)).toFixed(3) + '）'),
        '带宽与慢声：v_g(k)=c·cos(k/2) ⇒ k=' + d.k.toFixed(2) + ' 处 v_g/c=' + (d.v0 / d.c).toFixed(3) + '；包越窄（σ=' + d.sig.toFixed(1) + '）谱宽 Δk~1/σ 越大、越离得开线性区 ⇒ 斜率偏差 ' + ((d.slope / d.v0 - 1) * 100).toFixed(1) + ' %；带边 v_g→0，包几乎停住',
        '代价：本档一次跑 ' + d.NS + ' 步（回声窗 1.3N/v_g），dt=1 a.u. ⇒ 窗口 ' + (d.NS * FS).toFixed(0) + ' fs；σ=' + d.sig.toFixed(1) + ' a₀（包络宽度决定"多光滑才算准粒子"）'
      ];
      if (gear === 2) return [
        (d.loc ? '带外局域：' : '带内扩展：') + 'ω_local=' + d.wl.toExponential(5) + ' vs 带顶 ' + d.band.toExponential(5) + '；轻杂质闭式 ' + (d.cf ? 'cosh κ+1=μ(1+e^{−κ}) 给 ω=' + d.cf.w.toExponential(5) + '（相对差 ' + Math.abs(d.wl / d.cf.w - 1).toExponential(1) + '）' : 'μ≤1 无解 ⇒ 只有带内共振'),
        '三方对表：本征向量包络拟合 κ=' + (isFinite(d.kfit) ? d.kfit.toFixed(4) : '—') + '（相邻反号 ' + d.alt + ' 次）vs 闭式 κ=' + (isFinite(d.kOf) ? d.kOf.toFixed(4) : '—') + ' ⇒ 局域长 1/κ=' + (isFinite(d.kOf) && d.kOf ? (1 / d.kOf).toFixed(3) : '—') + ' a₀',
        'MD 实测这根键 ω=' + d.wmd.toExponential(5) + '（与本征值差 ' + (Math.abs(d.wmd / d.wl - 1) * 100).toFixed(2) + ' %，' + d.nz + ' 个过零）；远端振幅/缺陷振幅 = ' + d.far.toExponential(2) + (d.loc ? '（局域）' : '（扩展）'),
        '第二个旋钮与频率搬家：硬键 K′ 的闭式同样是 e^κ=2K′/K−1（区别在"谁动"——硬键让两根原子反向、轻杂质只有一颗原子动）；非谐把 ω 随振幅搬走：A=0.25→1.6 时 ' + d.wA[0].toExponential(4) + '→' + d.wA[1].toExponential(4) + '（' + ((d.wA[1] / d.wA[0] - 1) * 100).toFixed(2) + ' %）；同一几何把 g 关掉复测是 ' + ((d.wA0[1] / d.wA0[0] - 1) * 100).toFixed(2) + ' % ⇒ 频移只属于非谐这一层。越热越往带外搬，档 4 里关通道的机关就在这'
      ];
      if (gear === 3) return [
        '谐振·干净：总键流 S 沿轨迹' + (d[0].drift < 1e-9 ? '恒定（相对漂移 ' + d[0].drift.toExponential(1) + '）⇒ C(τ)≡C(0)、κ∝τ：弹道不是近似，是守恒律' : '，漂移 ' + d[0].drift.toExponential(1)),
        d.map(r => r.l + '：标度 ' + r.scale.toFixed(2) + '、C(τ_max)/C(0)=' + r.tail.toFixed(2)).join('｜') + '（各 ' + d.have + ' 条轨迹）',
        '可积性才是主犯：谐振盒里连"基座 ε"都不救（谱仍是二次型 ⇒ S 守恒）；只有非谐 + 打断动量才让 C(τ) 掉下去',
        '代价：本档一条 (盒,种子) 轨迹 = ' + GM.toLocaleString() + ' 步、τ 抽到 ' + (GL * GST) + ' 步；首帧 5 条、每按一次 单步 再加一条（已攒 ' + d.have + '/' + d.want + ' 条），C(τ) 的噪声随条数按 1/√n 收'
      ];
      return [
        (d.done ? '四档各 ' + d.seeds + ' 种子已攒齐' : '正在攒：已出 ' + d.rows.length + '/4 档（每档 ' + d.seeds + ' 种子 × ' + d.NS + ' 步）') + '；单条窗口 = ' + (d.NS * FS).toFixed(0) + ' fs，再点 单步 继续',
        d.rows.length ? d.rows.map(r => 'ω_local=' + r.ratio.toFixed(2) + 'ω_max：窗口内 τ=' + (isNaN(r.tau) ? '未达 1/e' : (r.tau * FS).toFixed(0) + ' fs') + '、f(末)=' + (r.f[r.nb - 1] || 0).toFixed(2)).join('｜') : '还没有一条曲线跑完：每按一次 单步 推进 ' + d.SEG + ' 步（一块）',
        '纯谐对照（g=0）：局域模能量 f(末)=' + (isFinite(d.harm.last) ? d.harm.last.toFixed(4) : '待算') + ' ⇒ 全程不掉：可积盒子把能量锁死（第 11 章那笔 τ_vib 债的去处）',
        '量的是"这一模还剩多少"：同一条轨迹先测平衡基线再灌 E=0.05 Ha（不另开参考轨迹——混沌会让两条轨迹完全不相关，减法反而出噪声）'
      ];
    }

    build(true);
    return { set, step, draw, chart, metrics };
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'N') N = Math.round(v);
      else if (id === 'kk') k0 = Math.round(v) * Math.PI / 30;
      else if (id === 'def') mu = v / 2;
      else if (id === 'g') gh = v / 100;
      else if (id === 'T') TT = v;
      build(true);
    }
  }
});
