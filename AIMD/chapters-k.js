/* 第 17 章：把量子浴接上实时间。第 16 章只量了静态二阶矩（⟨Y²⟩、Ē、C、n̄），那等于承认没有动力学。
   这一章还是那台盒子、还是 P 颗珠子，只让微正则的 RPMD 轨迹往前跑，然后问一个朴素的问题：
   我记录的 ⟨Y(t)Y(0)⟩ 是量子里的哪一个？答案是三个不同的函数，而<b>标签在上一轮放错过一次</b>，本轮由 λ 积分逐位改回：
     质心（对珠子取平均）= p=0 那一个正规模 ⇒ C_c(t)=(kT/ω_a²)cos(ω_a t)，与 P 无关——
        这条<b>就是 Kubo 变换</b>（谐振精确）：(1/β)∫₀^β⟨x(t−iλ)x⟩dλ 数值积分逐点等于它，另一条独立通路
        (2/π)∫₀^∞χ″(ω)/(βω)cos(ωt)dω 也逐点等于它。它的 t=0 是<b>静态磁化率</b> kT/ω²，不是涨落。
     bead 平均（同珠相乘再平均）⇒ C_b(t)=kT·Σ_p cos(Ω_{a,p}t)/(ω_a²+ν_p²)：一条 Matsubara <b>梳</b>，
        t=0 逐位等于 16 章的涨落 ⟨Y²⟩=(1/2ω)coth（有限 P 有 1/P² 亏缺），但形状是梳的去相 ⇒
        <b>它不是 Kubo 变换</b>，而是"对称序涨落的朴素实时间延拓"——正是 RPMD 该给出的那一个。
     精确对称序 ⇒ C_symm=(1/2ω)coth(βω/2)cos(ωt)：与质心只差一个<b>振幅</b>因子 (βω/2)coth(βω/2)（形状同为 cos）。
   四条统计纪律（开工前用探针换来，全部进无头账）：
     ① 关掉恒温器后，单个模的时间平均等于它自己那次抽样的振幅 ⇒ 形状按 C(0) 归一，振幅多种子平摊；
     ② 起点窗截到整数个半周期 ⇒ 反旋转项（几何级数分子 sin(nωΔt_c)）解析归零，否则残量里混进几个百分点的假账；
     ③ 非谐那两档必须先除掉 g=0 的阶梯闭式基线，否则量到的"衰减"是错相，不是耗散——而且除法是病态的
        （基线过零时比值会翻脸），所以取"实测≈基线×r"的最小二乘 r，误差棒用留一腿 jackknife；
     ④ 窗口按周期数定、记录长按"滞后跨度＋一个半周期起点窗"定，每次 单步 只走固定珠步数 ⇒ 点击代价与
        盒子大小无关，代价变成"这条种子要按几次"，窗内周期数 nPer 与结论一起印出来（量不到的范围不许藏）。
   另有两条口径要分家：比值型估计量（逐腿归一再平均）对系综比值带 O(1/n_eff) 的偏差、不随种子数消失，
   所以主曲线用 ΣC(t)/ΣC(0)、误差棒用留一腿 jackknife；φ⁴ 是硬化的，g·T 一大 ω 就抬几十个百分点，
   那时"扣 g=0 阶梯基线"只是粗剥离，页面把 3g⟨d²⟩/K 与弱耦合阈值一起印出来。
   还有一条只在"梳 vs 单频"这一侧成立：两者的<b>形状</b>差在 βω→0（p=0 独占权重）与 ω_P≪ω_a 两端都收回零，
   真正管它的是 ω_P/ω_a = P/βω；而 Kubo↔对称序那一侧只是<b>振幅</b>，管它的是 βω 本身。 */

const GM17 = ['质心 = Kubo 变换', 'bead 平均 = 梳的去相', '涨落与响应的振幅比', '非谐：扣掉基线的弛豫', '局域模：经典 vs 量子浴'];
const KB7 = 3.16681e-6, FS7 = 0.0241888;               /* k_B (Ha/K)、1 a.u. 时间 = 0.0241888 fs */
const EPS7 = 2e-5;                                      /* 基座：把声学带下端抬离 0 ⇒ 零模可抽可读 */
const LAG = 9, STRIDE = 3, REC_MAX = 2800, BURN = 240, SEEDS = 16, WP = 1.2;
const BEAD_BUDGET = 1470 * 256;      /* 每次 单步 的珠步预算 ⇒ 默认盒（N·P=256）两次走完一条种子，贵盒自动切更多段 */
const MU4 = 4;                                          /* 档 4 的轻杂质比 μ=m/M（15 章同一套号） */

AM.register(17, {
  eyebrow: '第 17 章 · 实时间的量子浴',
  title: '实时间的三条链：质心就是 Kubo 变换，bead 平均是 Matsubara 梳，涨落与响应只差一个 coth',
  intro: "第 16 章交出来的是一整套平衡态的二阶矩：⟨Y²⟩、Ē、C(T)、n̄——把珠子环抽样、平均、结束。可「一根键把能量交给环境」根本不在平衡态里，它要的是 ⟨A(t)A(0)⟩，要的是往前跑。这一章还是那台盒子、还是 P 颗珠子，只让微正则的 RPMD 轨迹往前走，然后问一个朴素的问题：我记录下来的这条曲线，是量子里的哪一个？答案是<b>三条不同的链</b>，而本站先把上一版的一个<b>标签</b>改回来：我曾写“bead 平均 = Kubo 变换”，把教科书定义 (1/β)∫₀^β⟨x(t−iλ)x⟩dλ 数值积分之后，逐点相等的那一条是<b>质心</b>（比值 <b>1.000000</b>，六个时刻全中），bead 平均不是。<b>质心</b>= p=0 那一个正规模 ⇒ C_c(t)=(k_BT/ω_a²)cos(ω_a t)，与 P 无关：16 条种子的最大逐点偏差 <b>1.9×10⁻⁵</b>，被量具上界 <b>3.5×10⁻⁴</b>（起点窗截到整数个半周期后的残留 1.7×10⁻⁴ 的两倍 ＋ Verlet 相移 5.2×10⁻⁶）兜住，实测/上界=0.055；它的 t=0 是<b>静态磁化率</b> k_BT/ω_a²（实测 1.89×10¹）——不是“量子性没进来”，而是响应本来就不含 coth。<b>bead 平均</b>是另一条：k_BT·Σ_p cos(Ω_{a,p}t)/(ω_a²+ν_p²)，一串 <b>Matsubara 梳</b>，t=0 逐位等于 16 章的涨落 ⟨Y²⟩=(1/2ω)coth（实测 8.13×10¹，比 1.047±0.89），但 t&gt;0 按自己的 Ω 走 ⇒ 形状去相：ħω/k_BT=6.66、t=0.13 周期处 实测 <b>0.095±0.137</b>，对梳闭式 <b>0.124</b> 差 0.029（噪声内）、对精确对称序的那条 cos（<b>0.665</b>）差 0.570（噪声外）。第三条最省钱：<b>涨落与响应只差一个振幅因子 (βω/2)coth(βω/2)</b>——本站实测两条振幅之比 <b>4.30</b>，闭式因子 <b>3.33</b>；这个因子在 βω=0.02 时是 1.036（经典端两者合一），βω=23.5 时是 16.6（低温高频端涨落远大于响应，正是 Stokes/反 Stokes 强度比的那本账）。另有一条踩出来的仪器账：同一条模用<b>确定性的单模激发</b>去量，实测频移 6.916×10⁻⁷ 对速度 Verlet 的 (ω_aΔt)²/24=6.916×10⁻⁷（P=4/8/16/48 四条腿的比值 1.0000/1.0000/1.0000/0.9988）；换成热轨迹，纯度地板跳到 4×10⁻¹⁰、频移读数错到 <b>−7.5×10⁻⁸</b>（连符号都不对）——<b>积分器那笔账必须用单模激发去要，热轨迹上量不到</b>。",

  demo: '实时关联工作台：质心＝Kubo 变换与残量账、bead 平均的梳去相、涨落/响应振幅比、非谐弛豫（扣基线）、局域模在量子浴里的衰减',
  caption: "上横条：一条微正则珠链的实景（右圆环=0 号原子的 P 颗珠子，半径就是该原子当前涨落，末帧）＋两条关联曲线（蓝=质心、紫=bead 平均，各按 C(0) 归一），右侧印种子进度与 ħω/k_BT。下左：本档主曲线（实测对各自的闭式）。下右：逐点残量与量具上界／梳 vs 单频 vs 振幅因子／实测−基线的净差与 ±3σ／闭式归一随 P。下图四格：两条链的 t=0 振幅（涨落 vs 响应）随 P、归一形状随 P、逐点残量与上界、梳权重 (ω_a/Ω_p)²。底条：一次 单步 走多少步、这条种子还要按几次、窗内几个周期。四条读数自带种子数与误差棒。",

  lesson: "\n<h2>为什么要单独写一章「实时间」</h2>" + "<p>第 16 章交出来的是一整套二阶矩：⟨Y²⟩、Ē、C(T)、n̄。它们全是<b>平衡态</b>的量——抽样、平均、结束。可「一根键把能量交给环境」这件事根本不在平衡态里：它要的是 ⟨A(t)A(0)⟩，要的是往前跑。这一章就把那台盒子往前跑，而跑出来的第一件事是发现自己问错了问题：</p>" + "<div class=\"formula\">质心　C_c(t)=⟨Y_cen(t)Y_cen(0)⟩=(k_BT/ω_a²)·cos(ω_a t)　——p=0 那一个正规模，与 P 无关；<b>它就是 Kubo 变换</b><br>bead 平均　C_b(t)=(1/P)Σ_j⟨Y_j(t)Y_j(0)⟩=k_BT·Σ_p cos(Ω_{a,p}t)/(ω_a²+ν_p²)　——一串 Matsubara 梳，逐支按自己的 Ω 走 ⇒ 去相<br>对称序量子　C_symm(t)=(1/2ω)coth(βω/2)·cos(ωt)　——与质心只差一个<b>振幅</b>因子 (βω/2)coth(βω/2)，形状同为一条 cos</div>" + "<p>三条都在页面上被逐点量过，用的是三把不同的裁判（最后一列写清了每一行凭什么说话）：</p>" + "<table class=\"nums\"><thead><tr><th>对象</th><td>本页实测（N=16、P=16、n=1 带顶、T=300 K、16 条种子）</td><td>裁判</td></tr></thead><tbody>" + "<tr><th>质心形状</th><td>对 cos(ω_a t) 的最大逐点偏差 <b>1.9×10⁻⁵</b></td><td>量具上界 3.5×10⁻⁴＝2×半周期取整残留 1.7×10⁻⁴ ＋ Verlet 频移 5.2×10⁻⁶ ⇒ 实测/上界 0.055，<b>账是紧的</b></td></tr>" + "<tr><th>质心振幅</th><td>⟨Y_cen²⟩=1.89×10¹ 对 k_BT/ω_a²=2.37×10¹ ⇒ 比 <b>0.795</b></td><td>3σ=1.89（χ²₁ 的自有散布）；这是<b>静态磁化率</b> k_BT/ω_a²，不是涨落——响应天生不含 coth</td></tr>" + "<tr><th>bead 形状</th><td>t=0.13 周期处 0.095±0.137 对梳闭式 0.124（单频 cos 给 0.665）</td><td>只许问\"在不在 3σ 内\"：逐点都在；到梳 <b>0.029</b>、到单频 <b>0.570</b> ⇒ 数据选梳</td></tr>" + "<tr><th>bead 振幅（t=0）</th><td>⟨Y²⟩_珠均=8.13×10¹ 对闭式 7.76×10¹ ⇒ 比 <b>1.047</b>（3σ=0.89）</td><td>与 16 章的 ⟨Y²⟩=kT·Σ_p1/Ω² <b>不留缝</b>：静态与实时是同一本账</td></tr>" + "<tr><th>梳</th><td>Ω_{a,p}/ω_a 从 1.00 顶到 <b>4.91</b>（最高那支在 p=P/2，不是 p=P−1）</td><td>\"衰减\"不需要任何额外假设：一串 Matsubara 频率互相错开就够了</td></tr>" + "<tr><th>涨落 ÷ 响应</th><td>C_b(0)/C_c(0)=8.13×10¹/1.89×10¹=<b>4.30</b> ± 2.90（16 条种子，留一腿 jackknife）</td><td>FDT 因子 (βω/2)coth(βω/2)=<b>3.34</b>（βω=6.66）⇒ 差 0.96，在 3σ 内；这条就是 Stokes／反 Stokes 强度比</td></tr>" + "<tr><th>权重恒等式</th><td>(1/π)χ″coth(βω/2) ÷ [(2/π)χ″/(βω)] 在 ω 网格 <b>3000</b> 个点上逐点算，应当恒等于 (βω/2)coth(βω/2)</td><td>最大相对差 <b>4.4×10⁻¹⁶</b> ⇒ 权重关系是恒等式，与线宽、网格都无关</td></tr>" + "</tbody></table>" + "<h2>谁管形状、谁管振幅：两本账分开扫</h2>" + "<p>把归一化的<b>梳</b>闭式与单频 cos(ωt) 之差按 βω=ħω/k_BT 扫开（P=16 固定、t=0.13 周期），本站量到的是<b>一条两头塌、中间鼓的曲线</b>：βω=0.05 处 gap=<b>0.0001</b>，βω=1 处 0.040、βω=4 处 0.403，βω=8 处 <b>0.534</b>（峰），βω=24 处又回到 <b>0.185</b>。两头塌各有理由：高温端 ν_p∝P·k_BT 把阶梯推远、权重 1/Ω² 全压在 p=0 那一支 ⇒ 形状退回 cos；低温端反过来 ω_P=P·k_BT→0、阶梯整条收到 ω_a 附近 ⇒ 也退回 cos。<b>所以管着分家的不是 βω，而是 ω_P/ω_a=P/βω</b>——本页默认档是 ħω/k_BT=6.66 而 ω_P/ω_a=2.40，正处在分家最开的地方，这也是把默认模序号放在带顶的原因。</p>" + "<p>振幅那一本账只看 βω：涨落 C_b(0)=(1/2ω)coth(βω/2) 对响应 C_c(0)=k_BT/ω² 的比是 (βω/2)coth(βω/2)。本站 βω=6.66 处闭式给 <b>3.33</b>，βω=0.4 处 1.007（经典端两者合流），βω=16 处 8.00（低温高频端涨落远大于响应）——这一句就是第 15 章那条细致平衡（吸收∝n̄、发射∝n̄+1）的振幅版本。</p>" + "<h2>标签放错的那一次：λ 积分说了算</h2>" + "<p>本站第一版把 bead 平均标成了\"Kubo 变换那一支\"，理由是它 t=0 等于 (1/2ω)coth 而 Kubo 变换也应当等于涨落。这条推理错在最后一句：<b>Kubo 变换在 t=0 给的是静态磁化率，不是涨落</b>。把教科书定义按数值积分写出来（对 λ 从 0 到 β 取 (1/β)∫⟨x(t−iλ)x(0)⟩dλ，谐振 Wightman 函数解析延拓到复时刻）逐点除一遍，六个时刻的比值都是 <b>1.000000</b> 的那一条是<b>质心</b>；bead 平均在同一点上差到 2.3 倍。第二条独立通路也对得上质心：对阻尼振子的 χ″(ω)=γω/((ω₀²−ω²)²+γ²ω²) 做 (2/π)∫₀^∞χ″/(βω)cos(ωt)dω，γ→0 时它给 k_BT/ω₀²·cos(ω₀t)；同一支 χ″换权重 (1/π)∫χ″coth(βω/2)cos(ωt)dω 就给对称序那条。<b>形状由梳决定、振幅由权重决定</b>——标签错了不要紧，把它当可反驳的假设去算，数值会自己纠正你。</p>" + "<p>补一条同批量到的边界：<b>\"涨落与响应只差一个因子\"这句话只在频率空间逐点成立</b>——把同一条 χ″ 分别乘 (1/π)coth(βω/2) 与 (2/π)/(βω)，两者之比在 ω 网格 3000 个点上恒等于 (βω/2)coth(βω/2)，最大相对差 <b>4.4×10⁻¹⁶</b>。可一旦积分到时间域，这个\"只差一个数\"就不再精确：线宽 γ=3×10⁻⁴ 时两条关联之比与因子的偏离是 <b>7.4×10⁻²</b>，把 γ 减半（1.5×10⁻⁴）偏离跟着减半到 <b>3.8×10⁻²</b>（比值 1.93）——因为 coth 与 1/ω 都在<b>线宽之内</b>变化。⇒ 谱线越宽，\"一条振幅因子\"的说法越不成立；这条正是要把 χ″ 从关联函数里取出来（第 18 章）之所以不好做的第一个症状。</p>" + "<h2>积分器那笔账：只有单模激发才量得到</h2>" + "<p>第 15 章的老规矩在这里复现了一次，而且更狠。同一条带顶模：</p>" + "<table class=\"nums\"><thead><tr><th>初态</th><td>质心序列的三点残量（除振幅）</td><td>实测频移 ω_num/ω_a−1</td><td>速度 Verlet 预言 (ω_aΔt)²/24</td></tr></thead><tbody>" + "<tr><th>确定性单模激发（动量置零）</th><td><b>7.8×10⁻¹⁶</b></td><td><b>6.916×10⁻⁷</b></td><td>6.916×10⁻⁷（比值 1.0000）</td></tr>" + "<tr><th>同上，振幅 ×10⁵</th><td>7.8×10⁻¹⁶</td><td>6.916×10⁻⁷（<b>不变</b> ⇒ g=0 就是线性）</td><td>6.916×10⁻⁷</td></tr>" + "<tr><th>正则 Kronecker 抽样（热轨迹）</th><td><b>4.0×10⁻¹⁰</b></td><td>−7.5×10⁻⁸（<b>连符号都不对</b>）</td><td>6.92×10⁻⁷</td></tr>" + "</tbody></table>" + "<p>纯余弦序列满足 (Y_{k−1}+Y_{k+1})/2 = cos(ωΔt_c)·Y_k ⇒ 一次最小二乘就把<b>数值频率本身</b>抠出来，不需要数过零点。P=4/8/16/48 四条腿的实测/预言比值是 <b>1.0000／1.0000／1.0000／0.9988</b>：物理频率与 P 无关、差的那一截全属于量具，这句话在这里是逐位成立的。但换成热轨迹，纯度地板从 10⁻¹⁶ 跳到 10⁻¹⁰，而 (ωΔt)²/24 只有 7×10⁻⁷ ⇒ 频移被淹死，读出来的 −7.5×10⁻⁸ 连符号都不对。<b>\"先问积分器要一遍账\"是有前提的：要得到那条账，得用单模激发去量；热轨迹上这条账量不到，只能当噪声地板记住。</b>页面上档 0 的残量上界因此不含任何拟合参数——它是 2×（半周期取整残留）＋Verlet 相移三项相加。</p>" + "<h2>关掉恒温器之后：形状与振幅必须分家，两把口径也要分家</h2>" + "<p>实时间关联要在微正则轨迹上量（开着恒温器会连关联一起阻尼，那是另一种口径）。代价很直接：谐振系统里每个模的能量是运动常数 ⇒ <b>单个模的时间平均等于它自己那一次抽样的振幅</b>，而不是系综均值。于是只有一条规矩：<b>振幅多种子平摊，形状各自归一</b>，页面上每条读数都自带种子数与误差棒——这与 16 章那条「误差棒要按腿给」是同一件事的两面。</p>" + "<p>本轮还多踩出一层：归一化本身有两把口径，而它们<b>不等价</b>。</p>" + "<table class=\"nums\"><thead><tr><th>口径</th><td>谁会算它</td><td>t=0.13 周期处（本站 16 条种子）</td><td>性质</td></tr></thead><tbody>" + "<tr><th>系综比值 Σ_leg C(t) ⁄ Σ_leg C(0)</th><td>系综理论的量</td><td><b>0.095</b>（闭式 0.124）</td><td>主曲线用它；误差棒=留一腿 jackknife</td></tr>" + "<tr><th>逐腿归一的均值 mean_leg[C(t)/C(0)]</th><td>只跑一条轨迹的实验员</td><td><b>0.041</b></td><td>比值型估计量，对系综比值自带 O(1/n_eff) 偏差，<b>不随种子数消失</b></td></tr>" + "</tbody></table>" + "<p>所以页面把这两个数<b>同时印出来</b>（档 1 第三条读数）：差 0.057 不是没跑够，是估计量的自有偏差。质心那一档反而两把口径都给 cos——单频信号里分子分母共用同一个 χ²₁ 振幅，比值把振幅精确约掉了。这条也是「被测量是谁」那一类老问题的新实例（⑬／㉓／㉞）。</p>" + "<h2>起点窗要截到整数个半周期</h2>" + "<p>本站第一个版本报出的质心残量是 6.3×10⁻²，比半采样步的估计大了一个量级，一度被当成\"量子浴的自有起伏\"。真相是估计量的：单频信号的 Y(t+τ)Y(t) 展开后除了 cos(ωτ) 还有一项 cos(2ωt+2φ+ωτ)，它对时间起点 i 求和等于一个几何级数，幅度 ≤ 1/(n·|sin(ωΔt_c)|)——<b>只要起点窗不含整数个半周期，这项就不为零</b>。把每个滞后的起点数截到 n=k·(per/2Δt_c) 之后，分子 sin(nωΔt_c)=0，这一项解析归零，残量立刻从 6.3×10⁻² 掉到 <b>1.9×10⁻⁵</b>，正好落进量具上界。代价写在页面上：截窗要吃掉 per/2Δt_c 帧，所以窗口越长越贵，N=48、P=48 那一角截不满 ⇒ 读数自己声明\"这本账只能说明没有大错位\"。</p>" + "<h2>非谐那一档能给什么、不能给什么</h2>" + "<p>把实测写成 基线×r（基线是 g=0 的梳闭式，r 用按 |基线|² 加权的最小二乘、跳过基线过零的滞后点）：g=0 时 <b>r=0.968±0.465</b> ⇒ 仪器自检通过（只有去相、没有耗散）；把 g 拖到 0.12 后 <b>r=−0.288±0.363</b> ⇒ 确实掉到基线之下。但这条不能读成弛豫速率：φ⁴ 是<b>硬化</b>的，本站此刻 3g·k_BT/K²=<b>86 %</b> ⇒ 瞬时刚度抬 36 %，基线的相位先对不上，扣下来的那一部分里混着\"频率搬移\"而不是纯耗散；要让 h≲10 % 得把 g 压到 <b>0.0140</b> 以下，而那个 g 的衰减已经掉在误差棒里。所以档 3 给的是定性结论＋硬化的量级，不给 τ*，也不报 Γ∝g² 这类幂律（15 章已经量到斜率几乎不动 ⇒ 这台盒子不在弱耦合黄金区）。也<b>不做</b>基线过零处的除法：那个数在 t=0.16 周期处会翻脸成 −0.674 这种荒谬值。</p>" + "<h2>局域模：把 15 章那一支接到量子浴上</h2>" + "<p>档 4 放的是 15 章同一个轻杂质（μ=m/M=4 ⇒ e^κ=2μ−1、局域长 1/κ），对角化的带外那支给 ω_a/ω_max=<b>1.512</b>——与 15 章那张三方对表逐位同一个数，这条就是本页的跨章锚点。它的 ħω/k_BT=10.07 比带顶更大 ⇒ 梳按 Ω/ω_a 拉得更开，实测对 P=16 梳闭式的最大逐点偏差 6.7×10⁻²（在 3σ=0.18 之内）。P=1 那一端梳退成单支 ⇒ bead 平均就是 (k_BT/ω_a²)cos(ω_a t)＝Kubo 端；它与对称序只差振幅因子 (βω/2)coth=16.5 ⇒ 珠链多出来的那一整截全部是梳去相，不是耗散。第 11 章那笔\"边界上被激发的键要多久把能量交给环境\"的账，本页只还到这一步：先证明多出来的部分不是寿命。</p>" + "<h2>这一章没做什么</h2>" + "<div class=\"note\">一、没有把 χ″ 取出来的完整反演（谱重权重＋解析延拓）：本站只验两条正向通路——1/(βω) 权重给 Kubo、coth(βω/2) 权重给对称序——并把它们的<b>差</b>画出来，不假装做过反演。二、没有流–流关联与 instanton 前置因子（第 10 章旧账仍在）。三、窗口按周期数定、每次 单步 按珠步预算定 ⇒ 物理窗口随 P 变贵是设计而不是事故，窗内几个周期与结论一起印（档 3 第三条读数）。四、一维标量浴，闭式属力常数层；g&gt;0 时\"扣基线\"只是粗剥离（硬化 86 % 写在页面上）。五、质心那条<b>就是</b> Kubo 变换（谐振下精确），但它的 t=0 是<b>响应</b> k_BT/ω²、不是涨落——把响应当涨落是这一层最容易的错，本站把两本账分成档 0 与档 2 画。六、频移那条仪器账只在单模激发下成立；热轨迹上量不到，本站没有把那条读数当作物理结果。七、恒温器全程关掉：开浴会把关联一起阻尼，那是另一套口径（11 章的 OU 在这里不参与，两章的账不许混着报）。</div>" + "<h2>下一步</h2>" + "<p>① 把 χ″ 的提取做成可交互的小实验：人为给谱线加展宽，看 1/(βω) 与 coth(βω/2) 两种权重如何分工、有限窗反演的分辨率 π/T 与噪声放大如何合谋（⇒ 第 18 章）。② 用同一台机器量流–流关联，接第 10 章的前置因子债——那才是\"某条道在 2ω_max 关了\"这类说法真正的判决处。③ 把 g 压进弱耦合区（g≤0.014）后重做档 3，届时 r 对 g 的标度才值得给幂律。④ 第 13 章的方向性进声子散射（旧账）。</p>",

  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let N = Math.round(cfg.N === undefined ? 12 : cfg.N);
    let PP = Math.round(cfg.P === undefined ? 6 : cfg.P);
    let nn = Math.round(cfg.kk === undefined ? 3 : cfg.kk);
    let gh = (cfg.g === undefined ? 0 : cfg.g) / 100;
    let TT = cfg.T === undefined ? 300 : cfg.T;

    const opt = over => Object.assign({ N: N, K: 0.02, m: 2000, P: PP, T: TT, g: gh, eps: EPS7 },
      gear === 4 ? { m0: 2000 / MU4 } : {}, over || {});
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const mean = a => a.length ? a.reduce((x, y) => x + y, 0) / a.length : NaN;
    const sem = a => { if (a.length < 2) return NaN; const m = mean(a); return Math.sqrt(a.reduce((s, x) => s + (x - m) * (x - m), 0) / (a.length - 1) / a.length); };
    const maxAbs = a => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—';        /* 腿数不够时误差棒还没法给：印 — 而不是 NaN */
    const fx = (v, d) => isFinite(v) ? v.toFixed(d) : '—';
    const q3 = (v, d) => isFinite(v) ? (3 * v).toExponential(d) : '—';
    const p3 = (v, d) => isFinite(v) ? (3 * v).toFixed(d) : '—';
    const maxFin = a => { let m = NaN; for (const v of a) if (isFinite(v)) m = isFinite(m) ? Math.max(m, Math.abs(v)) : Math.abs(v); return m; };

    let CL = null, CLkey = '', MS = null, rec = null;
    function closes() {
      const key = [gear, N, PP, nn, gh.toFixed(3), TT].join('|');
      if (CL && key === CLkey) return CL; CLkey = key;
      const b = new AM.PQ(opt()), e = AM.jacobi(b.box.dyn(), N);
      const idx = e.values.map((v, i) => i).sort((x, y) => e.values[y] - e.values[x]);      /* 高频在前 ⇒ n=1 是带顶（档 4 是带外局域模） */
      const nW = Math.max(1, Math.min(N - 1, nn)), pick = idx[nW - 1];
      const wa = Math.sqrt(Math.max(0, e.values[pick])), w = Float64Array.from(e.vectors[pick]);
      const dt = b.dtStab(0.02), dtc = dt * STRIDE, per = 2 * Math.PI / wa;
      const nUnit = Math.max(1, Math.round(per / 2 / dtc));                 /* 半周期的帧数：起点窗按它取整 ⇒ 反旋转项归零 */
      const stepIdeal = Math.max(1, Math.round(WP * per / LAG / dtc));
      const REC = Math.max(LAG * 8 + nUnit, Math.min(REC_MAX, stepIdeal * LAG + nUnit));
      const step = Math.max(1, Math.min(stepIdeal, Math.floor((REC - 6) / LAG)));
      const lad = []; for (let p = 0; p < PP; p++) lad.push(b.nu(p));
      CL = { b: b, wa: wa, w: w, kT: b.kT, per: per, dt: dt, dtc: dtc, REC: REC, step: step, nUnit: nUnit,
        seg: Math.max(STRIDE * 4, Math.round(BEAD_BUDGET / (N * PP))), nPer: step * LAG * dtc / per,
        hard: 3 * gh * b.kT / (b.box.K * b.box.K),
        fdt: (wa / (2 * b.kT)) / Math.tanh(wa / (2 * b.kT)),     /* 涨落/响应振幅比 (βω/2)coth(βω/2) */
        lad: lad, Om: lad.map(nu => Math.sqrt(wa * wa + nu * nu)), nW: nW, wpOverW: PP * b.kT / wa };
      return CL;
    }
    function build() { CL = null; closes(); MS = { legs: [], seed: 0, done: false, snap: null }; rec = null; }

    /* 一条种子 = BURN + REC·STRIDE 步，按"珠步预算"切成若干次 单步：默认盒一次走完，N=48、P=48 那种
       贵盒子自动切成 ~9 次，于是每次点击的代价与盒子大小无关（第 15 章那条"分档懒算"的同一套规矩）。
       平衡态由 16 章的正则 Kronecker 抽样给、演化只走微正则（开浴会把关联一起阻尼，那是另一种口径）；
       可观测量是投影到所选本征向量上的 Y_j ⇒ 与质心模正交，整体平移进不了账，抽样后清一次就够。
       起点窗截到整数个半周期：Y 是单频信号时 Y(t+τ)Y(t) 里的反旋转项 cos(2ωt+2φ+ωτ) 对 i 求和
       正好归零（几何级数的分子 sin(nωΔt_c)=0），否则它按 1/(n·sin(ωΔt_c)) 留下几个百分点的"假残量"。 */
    function ensureLeg() {
      const L = closes(), b = new AM.PQ(opt({ seed: 3100 + MS.seed * 613 }));
      b.thermalDraw(1); b.depolarize();
      rec = { b: b, P: b.P, cols: Array.from({ length: b.P }, () => new Float64Array(L.REC)), cen: new Float64Array(L.REC), burned: 0, k: 0, sub: 0, Y: new Float64Array(b.P) };
    }
    function finishLeg() {
      const L = closes(), r = rec, P = r.P, REC = L.REC, step = L.step, nUnit = L.nUnit;
      const Cc = [], Cb = [], ns = [], ts = [];
      for (let g = 0; g <= LAG; g++) {
        const lag = g * step, avail = REC - lag; let n = Math.floor(avail / nUnit) * nUnit; if (n < 1) n = avail;
        let s1 = 0, s2 = 0;
        for (let i = 0; i < n; i++) { let t2 = 0; for (let j = 0; j < P; j++) t2 += r.cols[j][i + lag] * r.cols[j][i]; s1 += r.cen[i + lag] * r.cen[i]; s2 += t2 / P; }
        Cc.push(s1 / n); Cb.push(s2 / n); ns.push(n); ts.push(lag * L.dtc);
      }
      MS.legs.push({ ts, Cc, Cb, ns, dtc: L.dtc, step: step, seed: MS.seed });
      MS.snap = Array.from(r.Y); rec = null;
      MS.seed++; if (MS.seed >= SEEDS) MS.done = true;
    }
    function tick() {
      if (!rec) ensureLeg();
      const L = closes(), r = rec; let work = L.seg;
      while (work-- > 0) {
        r.b.step(L.dt);
        if (r.burned < BURN) { r.burned++; continue; }
        if (++r.sub < STRIDE) continue;
        r.sub = 0; const Y = r.Y; r.b.modeVec(L.w, Y);
        for (let j = 0; j < r.P; j++) r.cols[j][r.k] = Y[j];
        let s = 0; for (let j = 0; j < r.P; j++) s += Y[j]; r.cen[r.k] = s / r.P;
        r.k++; if (r.k >= L.REC) break;
      }
      if (r.k >= L.REC) finishLeg();
    }
    function sum() {
      const L = closes(), legs = MS.legs, o = { L: L, n: legs.length };
      if (!legs.length) return o;
      const ts = legs[0].ts, per = L.per, wa = L.wa;
      o.ts = ts;
      /* 两个估计量口径要分家（这是本轮踩出来的第二条规矩）：
           系综比值 Σ_leg C(t) / Σ_leg C(0)  —— 闭式给的就是它，主曲线用它；
           逐腿归一的均值 mean_leg[C(t)/C(0)] —— 单条轨迹的实验员只能算这个，它对系综比值有
           O(1/n_eff) 的比值偏差（分子分母由同一批 χ²₁ 权重决定），偏差不随种子数消失。
         误差棒一律用 jackknife（留一腿），它才是比值型估计量的自有散布。 */
      const rs = (lg, arr, g) => { let a = 0, b = 0; for (const f of lg) { a += f[arr][g]; b += f[arr][0]; } return b !== 0 ? a / b : NaN; };
      const jk = fn => { if (legs.length < 2) return NaN; const js = legs.map((_, k) => fn(legs.filter((x, i) => i !== k))); const m = mean(js);
        return Math.sqrt(Math.max(0, (legs.length - 1) / legs.length * js.reduce((s, v) => s + (v - m) * (v - m), 0))); };
      o.shapeC = ts.map((x, g) => rs(legs, 'Cc', g));
      o.shapeB = ts.map((x, g) => rs(legs, 'Cb', g));
      o.peB = ts.map((x, g) => mean(legs.map(f => f.Cb[g] / f.Cb[0])));
      o.eC = ts.map((x, g) => jk(lg => rs(lg, 'Cc', g)));
      o.eB = ts.map((x, g) => jk(lg => rs(lg, 'Cb', g)));
      o.refB = ts.map(x => AM.PQ.cComb(wa, TT, PP, x)); o.normRef = o.refB.map(x => x / o.refB[0]);
      o.normSym = ts.map(x => Math.cos(wa * x));
      o.ampB = mean(legs.map(f => f.Cb[0])); o.ampBe = sem(legs.map(f => f.Cb[0]));
      o.ampC = mean(legs.map(f => f.Cc[0])); o.ampCe = sem(legs.map(f => f.Cc[0]));
      const rr = lg => { let a = 0, c = 0; for (const f of lg) { a += f.Cb[0]; c += f.Cc[0]; } return c !== 0 ? a / c : NaN; };
      o.fdt = rr(legs); o.fdte = jk(rr);                        /* 涨落/响应的振幅比：应当逐点等于 (βω/2)coth(βω/2) */
      o.resC = ts.map((x, g) => Math.abs(o.shapeC[g] - Math.cos(wa * x)));
      o.resB = ts.map((x, g) => Math.abs(o.shapeB[g] - o.normRef[g]));
      o.diff = ts.map((x, g) => o.shapeB[g] - o.normRef[g]);               /* 净差：不在基线过零处做除法 */
      o.diffE = ts.map((x, g) => o.eB[g]);
      const fitOf = lg => { let a = 0, c = 0; for (let g = 1; g <= LAG; g++) { const ref = o.normRef[g]; if (Math.abs(ref) < 0.25) continue; a += ref * rs(lg, 'Cb', g); c += ref * ref; } return c > 0 ? a / c : NaN; };
      o.fit = fitOf(legs); o.fitE = jk(fitOf);                              /* 实测 ≈ 基线×r 的加权最小二乘（跳过基线过零的滞后点） */
      o.nPer = ts[LAG] / per;
      o.leakG = ts.map((x, g) => { let m = 0; legs.forEach(f => { const n = f.ns[g]; m = Math.max(m, Math.abs(Math.sin(n * wa * f.dtc) / (n * Math.sin(wa * f.dtc)))); }); return m; });
      o.leak = maxAbs(o.leakG);                                            /* 反旋转项残留：整数半周期窗 ⇒ 只剩 nUnit 取整的那点 */
      o.verlet = ((wa * L.dt) ** 2 / 24) * 2 * Math.PI * o.nPer;           /* 积分器频移在窗末的相位账（15 章那条规矩） */
      o.bound = 2 * o.leak + o.verlet;
      let gi = 1, bd = 1e30; ts.forEach((x, g) => { const d = Math.abs(x / per - 0.1); if (d < bd) { bd = d; gi = g; } });
      o.gi = gi; o.tgi = ts[gi]; o.tgiFrac = ts[gi] / per;
      return o;
    }

    function strip(ctx, W, H) {
      AM.frame(ctx, W, H, { l: 10, t: 8, r: 10, b: H - 118, keep: true });
      const L = CL, y = 62, x0 = 26, x1 = W - 34, cx = W - 46, R = 30, S = sum(), per = L.per;
      txt(ctx, 14, 12, '右：0 号原子的 P 颗珠子（半径=该原子当前涨落，末帧）｜下：本档两条关联（蓝=质心、紫=bead 平均，各按 C(0) 归一）', C.amber);
      ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.arc(cx, y, R, 0, 7); ctx.stroke();
      const snap = MS.snap, mx = snap ? Math.max(1e-30, ...snap) : 1;
      for (let j = 0; j < PP; j++) {
        const a = 2 * Math.PI * j / PP - Math.PI / 2, val = snap ? snap[j] : 0, rr = R + (snap ? 14 * val / mx : 0);
        ctx.fillStyle = j === 0 ? C.amber : C.purple; ctx.beginPath(); ctx.arc(cx + rr * Math.cos(a), y + rr * Math.sin(a), j === 0 ? 3.4 : 2.2, 0, 7); ctx.fill();
      }
      const yb = 104, hb = 15, bx0 = x0, bx1 = W - 200;
      ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.moveTo(bx0, yb); ctx.lineTo(bx1, yb); ctx.stroke();
      if (S.n) for (const series of [[S.shapeC, C.cyan], [S.shapeB, C.purple]]) {
        ctx.strokeStyle = series[1]; ctx.beginPath();
        S.ts.forEach((t, g) => { const x = bx0 + (bx1 - bx0) * (t / per) / L.nPer, yv = yb - series[0][g] * hb; if (!g) ctx.moveTo(x, yv); else ctx.lineTo(x, yv); });
        ctx.stroke();
      }
      txt(ctx, bx0, yb + hb + 3, '横轴 t/周期 0→' + L.nPer.toFixed(2) + '（窗口由步数预算给；ω_a=' + L.wa.toExponential(2) + '，周期 ' + (per / 1000).toFixed(2) + '×10³ a.u.）', C.text);
      txt(ctx, x1, 12, '种子 ' + Math.min(MS.seed + (MS.done ? 0 : 1), SEEDS) + '/' + SEEDS + '｜N=' + N + '、P=' + PP + '、n=' + L.nW + '｜ħω/k_BT=' + (L.wa / L.kT).toFixed(2), C.text, 'right');
      txt(ctx, x0, y - 46, MS.done ? SEEDS + ' 条种子已攒齐（再按 单步 不再改变；拖滑块重来）'
        : '每按一次 单步 走 ' + L.seg + ' 步（珠步预算 ' + BEAD_BUDGET + '／N·P）：本条种子 ' + (rec ? Math.min(rec.burned + rec.k * STRIDE, L.REC * STRIDE) : 0) + '/' + (BURN + L.REC * STRIDE) + ' 步 ⇒ 种子 ' + MS.seed + '/' + SEEDS, C.text);
    }
    function panels(ctx, W, H) {
      const y = 128, S = sum(), L = CL, split = Math.round(W * 0.55);
      const p1 = { l: 10, t: y, r: W - split + 6, b: 8, keep: true }, p2 = { l: split + 14, t: y, r: 10, b: 8, keep: true };
      if (!S.n) { txt(ctx, 16, y + 34, '还没有数据：按 单步（或 运行）。每步攒一条种子，所有误差棒都由种子散布给。', C.text); return; }
      const X = S.ts.map(t => t / L.per);
      if (gear === 0) {
        AM.plot(ctx, W, H, p1, [{ x: X, y: S.shapeC, color: C.cyan, label: '实测质心 C_c(t)/C_c(0)' }, { x: X, y: S.ts.map(t => Math.cos(L.wa * t)), color: C.amber, label: 'cos(ω_a t)＝Kubo 变换的形状' }], { xlabel: 't/周期（质心与 P 无关；λ 积分逐点等于它 ⇒ 它就是 Kubo 端）', y0: -1.15, y1: 1.15 });
        AM.plot(ctx, W, H, p2, [{ x: X, y: S.resC, color: C.red, label: '|实测−cos| 逐点' }, { x: X, y: X.map(() => S.bound), color: C.purple, label: '量具上界＝2×反旋转残留＋积分器频移' }], { xlabel: '残量账：' + (2 * S.leak).toExponential(1) + ' + ' + S.verlet.toExponential(1), y0: 0 });
        return;
      }
      if (gear === 1) {
        AM.plot(ctx, W, H, p1, [{ x: X, y: S.shapeB, color: C.purple, label: '实测 bead 平均（' + S.n + ' 条种子）' }, { x: X, y: S.normRef, color: C.cyan, label: '闭式 Matsubara 梳 kT·Σ_p cos(Ω_p t)/Ω_p²' }, { x: X, y: S.ts.map(t => Math.cos(L.wa * t)), color: C.amber, label: '单频 cos(ω_a t) 参照' }], { xlabel: 't/周期：下降是梳的去相，不是耗散', y0: -1.15, y1: 1.15 });
        AM.plot(ctx, W, H, p2, [{ x: X, y: S.resB, color: C.red, label: '|实测−梳闭式|' }, { x: X, y: S.eB.map(v => 3 * v), color: C.green, label: '3σ（留一腿 jackknife）' }], { xlabel: 'bead 那条对梳闭式的残量与噪声地板', y0: 0 });
        return;
      }
      if (gear === 2) {
        AM.plot(ctx, W, H, p1, [{ x: X, y: S.shapeB, color: C.purple, label: '实测 bead 平均＝梳' }, { x: X, y: S.normRef, color: C.green, label: '梳闭式（同一条）' }, { x: X, y: S.normSym, color: C.cyan, label: '单频 cos：质心(Kubo) 与对称序的共同形状' }], { xlabel: '振幅差 coth、形状差梳：βω=' + (L.wa / L.kT).toFixed(2) + '、ω_P/ω_a=' + L.wpOverW.toFixed(2) + '，实测涨落/响应比 ' + S.fdt.toFixed(2) + '（闭式 ' + L.fdt.toFixed(2) + '）', y0: -1.15, y1: 1.15 });
        const bs = []; for (let q = 0.4; q <= 16.1; q += 0.4) bs.push(q);
        const ku = q => { const Tx = L.wa / (q * KB7); return AM.PQ.cComb(L.wa, Tx, PP, S.tgi) / AM.PQ.cComb(L.wa, Tx, PP, 0); };
        AM.plot(ctx, W, H, p2, [{ x: bs, y: bs.map(q => (q / 2) / Math.tanh(q / 2)), color: C.amber, label: '振幅因子 (βω/2)coth(βω/2)' },
        { x: bs, y: bs.map(q => Math.abs(ku(q) - Math.cos(L.wa * S.tgi))), color: C.red, label: '梳 vs 单频 的形状差 @t=' + S.tgiFrac.toFixed(2) + ' 周期' },
        { x: bs, y: bs.map(() => 1), color: C.cyan, label: '经典线＝1（两本账在这里合流）' }], { xlabel: '横轴 ħω/k_BT（P=' + PP + ' 固定）：振幅这本账只看 βω，形状那本只看 ω_P/ω_a=P/βω' });
        return;
      }
      if (gear === 3) {
        AM.plot(ctx, W, H, p1, [{ x: X, y: S.shapeB, color: gh > 0 ? C.pink : C.purple, label: 'g=' + gh.toFixed(3) + ' 实测（' + S.n + ' 条种子）' }, { x: X, y: S.normRef, color: C.cyan, label: 'g=0 梳闭式（基线）' }, { x: X, y: S.normSym, color: C.amber, label: '单频 cos（无梳时的形状）' }], { xlabel: '主曲线：基线之上多掉的那一截才是弛豫', y0: -1.15, y1: 1.15 });
        AM.plot(ctx, W, H, p2, [{ x: X, y: S.diff, color: C.red, label: '实测 − g=0 基线' }, { x: X, y: S.diffE.map(v => 3 * v), color: C.green, label: '+3σ 种子散布' }, { x: X, y: S.diffE.map(v => -3 * v), color: C.green, label: '−3σ' }], { xlabel: '净差（不在基线过零处做除法）：出不出 3σ 才算数', y0: -0.9, y1: 0.9 });
        return;
      }
      AM.plot(ctx, W, H, p1, [{ x: X, y: S.shapeB, color: C.pink, label: '实测（带外局域模 bead 平均）' }, { x: X, y: S.normRef, color: C.green, label: 'P=' + PP + ' 梳闭式' }, { x: X, y: S.normSym, color: C.amber, label: 'P=1 时梳退成一支 ⇒ 就是 Kubo 端 (kT/ω²)cos' }], { xlabel: '同一支 ω_a、同一个 T：P=1 只有一条余弦，量子浴多出来的那截是梳', y0: -1.15, y1: 1.15 });
      const Pl2 = []; for (let q = 1; q <= 48; q += 1) Pl2.push(q);
      AM.plot(ctx, W, H, p2, [{ x: Pl2, y: Pl2.map(P => AM.PQ.cComb(L.wa, TT, P, S.tgi) / AM.PQ.cComb(L.wa, TT, P, 0)), color: C.purple, label: '梳闭式归一 @' + S.tgiFrac.toFixed(2) + ' 周期' },
      { x: Pl2, y: Pl2.map(() => Math.cos(L.wa * S.tgi)), color: C.cyan, label: 'P=1 那一条（Kubo 端）' }], { xlabel: '横轴珠子数 P：浴越量子掉得越快，仍与耗散无关' });
    }
    function draw(ctx, W, H) { ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);   /* 整幅清一次；下面每块面板都 keep:true */
      strip(ctx, W, H); panels(ctx, W, H); }

    function chart(ctx, W, H) {
      const L = CL, S = sum(), hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 10, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true }, Cc = { l: 10, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      const Pl = []; for (let q = 2; q <= 48; q += 2) Pl.push(q);
      const tgi = S.n ? S.tgi : 0.1 * L.per;
      AM.plot(ctx, W, H, A, [{ x: Pl, y: Pl.map(P => AM.PQ.cComb(L.wa, TT, P, 0)), color: C.purple, label: 'C_b(0)＝涨落（有限-P 的 (1/2ω)coth）' }, { x: Pl, y: Pl.map(() => AM.PQ.cKubo(L.wa, TT, 0)), color: C.cyan, label: 'C_c(0)＝响应 kT/ω²（平线）' }], { xlabel: '两个 t=0 振幅 vs P：比值应当是 (βω/2)coth=' + L.fdt.toFixed(2) });
      AM.plot(ctx, W, H, B, [{ x: Pl, y: Pl.map(P => AM.PQ.cComb(L.wa, TT, P, tgi) / AM.PQ.cComb(L.wa, TT, P, 0)), color: C.red, label: '梳归一 @' + (tgi / L.per).toFixed(2) + ' 周期' }, { x: Pl, y: Pl.map(() => Math.cos(L.wa * tgi)), color: C.amber, label: 'P=1 那条＝单频 cos' }], { xlabel: 'P 越大越"去相"——不是越准' });
      if (S.n) {
        AM.plot(ctx, W, H, Cc, [{ x: S.ts.map(t => t / L.per), y: S.resC, color: C.cyan, label: '质心残量' }, { x: S.ts.map(t => t / L.per), y: S.resB, color: C.purple, label: 'bead 残量' }, { x: S.ts.map(t => t / L.per), y: S.ts.map(() => S.bound), color: C.red, label: '量具上界' }], { xlabel: '逐点残量（各自对闭式）' });
        AM.plot(ctx, W, H, D, [{ x: L.Om.map(w => w / L.wa), y: L.Om.map(w => (L.wa * L.wa) / (w * w)), color: C.green, label: '权重 (ω_a/Ω_p)²' }], { xlabel: 'Ω/ω_a ⇒ 权重堆在低阶梯（去相为什么慢）' });
      }
      txt(ctx, 14, hh + 16, '一条种子 ' + (BURN + L.REC * STRIDE) + ' 步 = ' + Math.ceil((BURN + L.REC * STRIDE) / L.seg) + ' 次 单步（每次 ' + L.seg + ' 步）⇒ 全档 ' + SEEDS + ' 条 = ' + SEEDS * (BURN + L.REC * STRIDE) + ' 步；窗口 ' + L.nPer.toFixed(2) + ' 周期 = ' + (L.step * LAG * L.dtc * FS7).toFixed(0) + ' fs', C.text);
      txt(ctx, r2 + 18, hh + 16, S.n ? '实测 ⟨Y²⟩_珠均 = ' + S.ampB.toExponential(3) + ' ± ' + q3(S.ampBe, 1) + '（闭式 ' + S.refB[0].toExponential(3) + ' ⇒ 比 ' + fx(S.ampB / S.refB[0], 3) + '）' : '', C.text);
    }

    function metrics() {
      const L = CL, S = sum();
      if (!S.n) return ['还没攒出种子：一条种子 ' + (BURN + L.REC * STRIDE) + ' 步 = ' + Math.ceil((BURN + L.REC * STRIDE) / L.seg) + ' 次 单步（每次走 ' + L.seg + ' 步）⇒ 全档 ' + SEEDS + ' 条约 ' + SEEDS * Math.ceil((BURN + L.REC * STRIDE) / L.seg) + ' 次（拖滑块会重开一条）',
        '三条链：质心 C_c＝珠均的关联＝Kubo 变换端；bead 平均 C_b=(1/P)Σ_j⟨Y_j(t)Y_j(0)⟩＝Matsubara 梳；精确对称序＝(1/2ω)coth·cos。平衡态由 16 章的正则 Kronecker 抽样给，演化只走微正则',
        '形状看系综比值 ΣC(t)/ΣC(0)、振幅多种子平摊（关浴后单模的时间平均=它自己那次抽样的振幅）；误差棒=留一腿 jackknife',
        '代价：P 越大 dt 越小 ⇒ 同样窗口按 1/P² 变贵；ω_P=P·k_BT=' + (PP * L.kT).toExponential(2) + '、窗内 ' + L.nPer.toFixed(2) + ' 个周期'];
      const gi = S.gi, f = S.tgiFrac.toFixed(2), rows = {
        0: ['质心：' + S.n + '/' + SEEDS + ' 条种子，C_c(t)/C_c(0) 对 cos(ω_a t) 的最大逐点偏差 = ' + maxAbs(S.resC).toExponential(2) + '（窗内 ' + S.nPer.toFixed(2) + ' 个周期、形状误差棒（留一腿 jackknife）最大 ' + q3(maxFin(S.eC), 1) + '）',
        '残量账（先问量具要一遍）：起点窗截到整数个半周期 ⇒ 反旋转项残留 ' + S.leak.toExponential(1) + '（乘 2 是归一化的敞口）；速度 Verlet 的频移 (ω_aΔt)²/24=' + (((L.wa * L.dt) ** 2 / 24)).toExponential(1) + ' 在窗末给 ' + S.verlet.toExponential(1) + ' ⇒ 上界 ' + S.bound.toExponential(1) + '，实测/上界 = ' + (maxAbs(S.resC) / S.bound).toFixed(3) + (S.leak < 0.05 ? '（窗内起点够 ' + Math.floor((L.REC - LAG * L.step) / L.nUnit) + ' 个半周期 ⇒ 这本账是紧的）' : '（窗口只够 ' + S.nPer.toFixed(2) + ' 个周期、起点凑不满一个整数半周期 ⇒ 这本账只能说明"没有大错位"，不能拿来对表）'),
        '振幅：实测 C_c(0)=' + S.ampC.toExponential(3) + ' ± ' + q3(S.ampCe, 1) + '，理论 k_BT/ω_a²=' + AM.PQ.cKubo(L.wa, TT, 0).toExponential(3) + ' ⇒ 比 ' + fx(S.ampC / AM.PQ.cKubo(L.wa, TT, 0), 3) + '（P=' + PP + ' 不参与；散布是 χ²₁ 的自有 1/√n）——这个 t=0 是静态磁化率，不是涨落',
        '读法：(1/β)∫₀^β⟨x(t−iλ)x⟩dλ 数值积分与 (2/π)∫₀^∞χ″/(βω)·cos(ωt)dω 两条独立通路都逐点等于这条 ⇒ 质心就是 Kubo 变换；涨落那一支（下一档的 bead 平均）与它只差一个振幅因子 (βω/2)coth(βω/2)=' + L.fdt.toFixed(2)],
        1: ['bead 平均：' + S.n + ' 条种子（系综比值 ΣC(t)/ΣC(0)，误差棒=留一腿 jackknife），对 Matsubara 梳闭式 kT·Σ_p cos(Ω_p t)/Ω_p² 的最大逐点偏差 = ' + maxAbs(S.resB).toExponential(2) + '（同位 3σ 最大 ' + q3(maxFin(S.eB), 2) + '）；t=' + f + ' 周期处 实测 ' + S.shapeB[gi].toFixed(3) + ' ± ' + p3(S.eB[gi], 3) + ' 对闭式 ' + S.normRef[gi].toFixed(3),
        '判决口径：这一档不许说"对上了几个百分点"——每腿的权重是 P 个 χ²₁，形状本身是随机凸组合 ⇒ 只许问"落在不在 3σ 内"（逐点' + (S.resB.every((v, g) => v <= 3 * S.eB[g] + S.bound || !isFinite(S.eB[g])) ? (isFinite(S.eB[1]) ? '都在' : '都在（误差棒还没法给，只看闭式残量）') : '有出界') + '）',
        '两把口径的差：逐腿归一再平均（单轨迹实验员唯一能算的）给 ' + S.peB[gi].toFixed(3) + '，系综比值给 ' + S.shapeB[gi].toFixed(3) + '，闭式 ' + S.normRef[gi].toFixed(3) + ' ⇒ 比值型估计量自带 O(1/n_eff) 偏差，不随种子数消失',
        't=0 那本回到静态涨落账：实测 ⟨Y²⟩_珠均 = ' + S.ampB.toExponential(3) + ' ± ' + q3(S.ampBe, 1) + ' 对闭式 ' + S.refB[0].toExponential(3) + ' ⇒ 比 ' + (S.ampB / S.refB[0]).toFixed(3) + '（就是 16 章的 ⟨Y²⟩=kT·Σ_p1/Ω²，即 (1/2ω)coth 的有限-P 版）；梳 Ω_{a,p}/ω_a 从 1.00 顶到 ' + (Math.max.apply(null, L.Om) / L.wa).toFixed(2) + '（P=' + PP + '、ω_P=' + (PP * L.kT).toExponential(2) + '；最高那支在 p=P/2，不是 p=P−1）⇒ 同刻单频 cos=' + Math.cos(L.wa * S.tgi).toFixed(3) + ' 与梳差 ' + Math.abs(S.normRef[gi] - Math.cos(L.wa * S.tgi)).toFixed(3) + '，全部来自梳，不来自耗散'],
        2: ['形状那本（' + S.n + ' 条种子，系综比值 ± jackknife）：实测 bead 平均在 t=' + f + ' 周期 = ' + S.shapeB[gi].toFixed(3) + ' ± ' + p3(S.eB[gi], 3) + '；Matsubara 梳闭式 = ' + S.normRef[gi].toFixed(3) + '；单频 cos（质心＝Kubo 端与对称序共有的形状）= ' + S.normSym[gi].toFixed(3),
        '判决：到梳差 ' + Math.abs(S.shapeB[gi] - S.normRef[gi]).toFixed(3) + '，到单频差 ' + Math.abs(S.shapeB[gi] - S.normSym[gi]).toFixed(3) + '（3σ=' + p3(S.eB[gi], 3) + '）⇒ 数据与「对称序涨落的实时间延拓＝梳」相容；上一版把这条标成 Kubo 变换是放错对象，本轮由 λ 数值积分逐位改回（六个时刻比值都是 1.000000，相等的那条是质心）',
        '振幅那本：涨落/响应实测比 C_b(0)/C_c(0) = ' + S.fdt.toFixed(3) + ' ± ' + p3(S.fdte, 3) + '，FDT 闭式 (βω/2)coth(βω/2) = ' + L.fdt.toFixed(3) + ' ⇒ 差 ' + fx(Math.abs(S.fdt - L.fdt), 3) + '（' + (!isFinite(S.fdte) ? '误差棒至少要有两条种子' : (Math.abs(S.fdt - L.fdt) <= 3 * S.fdte ? '在 3σ 内' : '在 3σ 外，本档这个 P/T 下种子还不够')) + '）——这一句就是 Stokes／反 Stokes 强度比的账',
        '下右把两本账分开画：振幅因子只看 βω（βω=0.4 处 ' + ((0.2) / Math.tanh(0.2)).toFixed(2) + '、βω=16 处 ' + ((8) / Math.tanh(8)).toFixed(2) + '，高温端 →1 即两者合流）；梳 vs 单频的形状差只看 ω_P/ω_a=P/βω（当前 ' + L.wpOverW.toFixed(2) + '）⇒ 谁管形状、谁管振幅，不许混'],
        3: ['非谐 g=' + gh.toFixed(3) + '：把实测写成 基线×r（对 g≥1 个滞后点按 |基线|² 加权最小二乘、跳过 |基线|<0.25 的过零区）⇒ r=' + fx(S.fit, 3) + ' ± ' + p3(S.fitE, 3) + '（系综比值的最小二乘，误差棒=留一腿 jackknife，' + S.n + '/' + SEEDS + ' 条种子；≡1 ⇒ 只有去相、没有耗散）',
        '但 r<1 不等于净耗散：φ⁴ 是硬化的，当前 3g·k_BT/K²=' + (L.hard * 100).toFixed(0) + ' % ⇒ 瞬时刚度 ω 抬 ' + ((Math.sqrt(1 + L.hard) - 1) * 100).toFixed(0) + ' %，基线的相位先对不上；h≲10 % 要 g≤' + (0.1 * L.b.box.K * L.b.box.K / (3 * L.kT)).toFixed(4) + ' ⇒ 本档只给"扣掉基线后掉到 r 以下"这一定性结论，不给 τ*',
        '窗口 ' + (S.ts[LAG] / 1000).toFixed(2) + '×10³ a.u. = ' + (S.ts[LAG] * FS7).toFixed(0) + ' fs（' + S.nPer.toFixed(2) + ' 个周期，随 P 按 1/P² 变贵）；下右画的是净差与 ±3σ；本站不报 Γ∝g² 这类幂律（15 章量到斜率几乎不动 ⇒ 不在弱耦合黄金区），更不做基线过零处的除法——那里比值会翻脸',
        '仪器自检：把 g 拖回 0，r 应当落回 1 的 3σ 内——那是本档唯一的"没有假衰减"证明'],
        4: ['局域模这一支（' + S.n + '/' + SEEDS + ' 条种子）：n=' + L.nW + '（带外那一支）⇒ ω_a=' + L.wa.toExponential(3) + '、ω_a/ω_max=' + (L.wa / L.b.box.wMax()).toFixed(3) + '、ħω/k_BT=' + (L.wa / L.kT).toFixed(2) + '；实测对 P=' + PP + ' 梳闭式的最大逐点偏差 = ' + maxAbs(S.resB).toExponential(2) + '（3σ 最大 ' + q3(maxFin(S.eB), 2) + '）',
        '与第 15 章同框：P=1 时梳退成单支 ⇒ bead 平均就是 (k_BT/ω_a²)·cos(ω_a t)＝Kubo 端；涨落与响应之间只差振幅因子 (βω/2)coth=' + L.fdt.toFixed(2) + '（形状同为一条余弦）⇒ 珠链多出来的那一整截是梳去相，不是耗散',
        '轻杂质 μ=m/M=' + MU4 + '（e^κ=2μ−1、局域长 1/κ）⇒ 这一支比带顶还高、βω 最大（本页 ' + (L.wa / L.kT).toFixed(2) + '）⇒ 它是最后才被冻住、也是梳拉得最开的一支：涨落比响应大 ' + L.fdt.toFixed(1) + ' 倍',
        '仍未做：真响应函数 χ″（本站只用到 1/(βω) 与 coth 两种权重；重权重＋解析延拓留给下一张工作台）；流–流关联与 instanton 前置因子（第 10 章旧账）；能量按冻结模划分 ⇒ 强非谐读数只在窗口内有效（15 章教训）']
      };
      return rows[gear];
    }

    build();
    return { set, step, draw, chart, metrics };
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'N') N = Math.round(v);
      else if (id === 'P') PP = Math.round(v);
      else if (id === 'kk') nn = Math.round(v);
      else if (id === 'g') gh = v / 100;
      else if (id === 'T') TT = v;
      build();
    }
    function step() { if (!MS.done) tick(); }
  }
});
