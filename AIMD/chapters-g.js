/* 第 13 章：方向性。模型是"角"而不是"键长"——B（边界原子，角顶）在原地，A（留在 QM 区的伙伴）
   沿 −x，C（被划给 MM 的那颗）在离 B 固定 D 的方位 ψ 上。所以本章最贵的一条账是
   "把 C 绕 B 转一圈，能量该怎么动、谁来判断这个方向"。没有积分器：运行 = 让 ψ 扫过窗口。
   p 轨道全部由 |p_n(A,α)⟩=∂/∂A·n|s(A,α)⟩ 定义 ⇒ 一切矩阵元仍是闭式（见 engine.js 的 AM.PB 注释）。 */

AM.register(13, {
  eyebrow: '第 13 章 · 方向性',
  title: '给边界补上 p 函数：一根键的方向值多少钱',
  intro: '第 12 章的伪键是一堆 s 函数，而 s 是球——它<b>说不出</b>"我这一侧那根被切掉的键指向哪儿"，所以力场只能另外挂一个键角项。本章给 AM.PB 加上 p 型高斯（定义就是"对中心求导"，于是所有积分仍是 s–s 闭式的中心导数，一站内没有换算法），把边界原子摆成<b>角顶</b>：A–B 留在 QM 区、B–C 跨边界，然后把 C 绕 B 转。量出来的账分三层。<b>一、方向确实有价</b>：同一根键轴上 pσ 与 pπ 的能量差在 R=1.9、α_p=0.20 时是 <b>7.28 kJ/mol</b>，随 R 涨到 <b>20.45 kJ/mol（R=3.6）</b>、随 α_p 涨到 <b>28.92 kJ/mol（α_p=0.35）</b>；y 与 z 两根 π 严格简并到 <b>0.0e+0</b>。二、把方向写死要罚钱：link 的轴若在某个几何上算好就不再更新，ψ 扫上最大 <b>|ΔE|=7.58 kJ/mol</b>（α_p=0.20；把 α_p 调到 0.35 就是 <b>31.9</b>），而协变档整体刚性转动的同一格是 <b>10⁻¹⁵ Ha 以下</b>（Node 1.7×10⁻¹⁵、Chromium 6.7×10⁻¹⁶）——更不舒服的是这条误差<b>有正有负、峰位也不在 sin² 定律说的地方</b>。三、补 p 买回多少角度刚度：切键档在 ψ₀=109.5° 的 ∂²E/∂ψ² 是完整档的 <b>155.5 %</b>（多出来的是一根假力矩 2.7×10⁻² Ha/rad = 69.9 kJ/mol/rad），补上沿键方向的 p 变成 <b>90.6 %</b>，只补 s 则一分不差地回到 <b>0 个 bit</b>——因为那颗 link 本来就是原子上那颗轨道。顺带把高斯模型自己的误差也标出来：单中心 H 的 1s 给 <b>−0.42441200</b>（真 −0.5）、2p 给 <b>−0.11316956</b>（真 −0.125），2s−2p 间隙低 <b>17.0 %</b>。',
  demo: '把 C 绕 B 转起来：六档 E(ψ)、pσ/pπ 劈裂与 cos²γ 律、变分阶梯、冻结方向的代价',
  caption: '上左：A–B–C 实景（绿=QM 区两个中心与键、红=交给 MM 的 +、白 g=ghost、琥珀箭头=link 上 p 的轴，钉住的轴画成虚线并标出冻结角；紫线=ρ(x) 沿 B→A 轴剖面，能看到 p 的节面）。上中：能量分项四格。上右：八条读数（对完整档 ΔE、力矩 τ、角刚度 k 与对完整比、σ–π 劈裂、cos² 律偏差、冻结方向 ΔE、刚转 ΔE、λ_min(S)）。下横条：六档 E(ψ) 同框（当前 ψ 加粗）。下图四格：上左=当前档与完整档的 E(ψ)（kJ/mol，对各自 ψ=50°）；上右=两中心 p 的 E(γ) 实测 vs cos²γ 定律；下左=σ–π 劈裂 vs α_p（两条 R）；下右=变分阶梯逐级收益。',
  steps: 1,
  formats: {
    gear: v => ['完整（三颗 1s，参照）', '切键：C 整个交给 MM（只剩 +）', 'link s：在 C 上补一颗 1s + 核电荷',
      'link sp：再加一根沿 B→C 的 p', 'link sp，但轴冻结在 ψ₀（写死的摆位）', 'ghost p：只补 p 不给核（纯 BSSE）'][v],
    psi: v => '键角 ∠ABC=' + v.toFixed(0) + '°（扫描窗 50…180°；180°=直线）',
    R: v => 'QM 键长 R_AB=' + v.toFixed(2) + ' a₀（B–C 距离固定 1.90）',
    al: v => 'p 指数 α_p=' + v.toFixed(2) + '（s 一律 0.30；越大越收缩 ⇒ 方向劈裂越大）',
    tilt: v => '轴冻结在 ψ₀=' + v.toFixed(0) + '°（=当前 ψ 时两档逐位相同）'
  },

  lesson: `
<h2>s 函数说不出方向，这是一句可以量钱的话</h2>
<p>第 12 章把跨边界的键做成六档，全部建立在 s 高斯上。s 是球：把 link 原子摆好之后，这个模型<b>没有任何自由度</b>能表达"被切掉的那半根键原本指向哪个方位"。于是真实软件里键角信息只能从外面进来——力场里那个 θ 的键角项、或者干脆把边界原子整个划进 QM 区。这一章问一个具体问题：<b>给边界补上一根 p 函数，方向值多少钱、能买回多少角度刚度？</b></p>
<p>模型必须是<b>角</b>而不是键长。把边界原子 B 放在角顶（原点），留在 QM 区的伙伴 A 沿 −x、距离 R，被划给 MM 的那颗 C 离 B 固定 D=1.90 a₀、方位角 ψ 就是 ∠ABC。然后转 C。一个电子、任意个 s/p 高斯、若干点电荷 ⇒ 哈密顿量矩阵仍是闭式，唯一的变化是矩阵元的种类从 3 种变成 6 种（s–s、s–p、p–s、p–p × 重叠/动能/核吸引）。</p>
<h2>p 函数不是新积分，是同一批闭式的中心导数</h2>
<p>定义 |p_n(A,α)⟩ = ∂/∂(A·n) |s(A,α)⟩，即"把整颗高斯沿 n 方向推一点点、取一阶变化"。因为动能与核吸引算符都不含中心坐标，任何矩阵元都等于对 s–s 闭式求中心导数：⟨p_n|Ô|p_m⟩ = ∂_A(n)∂_B(m) ⟨s|Ô|s⟩。记 x=A−B、μ=αβ/(α+β)、p=α+β：</p>
<div class="formula">∂_A(n)S=−2μ(x·n)S　∂_A∂_B S=[2μ(n·m)−4μ²(x·n)(x·m)]S　∂_A∂_B q=+4μ²(n·m)　（q=3μ−2μ²R²）<br>V 多一层：乘积中心 P 也随中心动（∂_A P=(α_i/p)n），需要 f(d)=erf(√p·d)/d 对 P 的 Hessian，写成 H(n,m)=H₂(u·n)(u·m)+H₀(n·m)</div>
<p>p 函数的模长不是 1（⟨p_n|p_n⟩=α，不是 1），本站做一次全等变换 S→DSD、H→DHD（D=diag(1/√S_ii)），广义本征值与 Mulliken 布居都随之正常。<b>三条独立检查</b>把这套代数钉住：① 对 s–s 闭式做四角中心差分（200 组随机几何 × 重叠/动能/势能三式 × s–p/p–s/p–p 三对），最大相对偏差 <b>9.8×10⁻⁶ / 3.4×10⁻⁶ / 3.8×10⁻⁵</b>——这就是 h=10⁻⁴ 中心差分的截断误差本身；② 直接三维求积（56³/64³ 中点网格、相对所有中心错开半格 ⇒ 采样点不落在 1/d 奇点上）：分离中心的 p–p 重叠与动能对到 <b>1e-14</b> 相对，势能项残差与"同一套网格跑纯 s–s（闭式已知精确）"的残差同量级（112³ 时两者都是 1e-5 绝对值）⇒ 那是网格误差，不是公式误差；③ p 落在核上（u=0）的奇异极限走 t=d² 级数分支：⟨p|p⟩=α=0.300000000000 精确、⟨T⟩=2.5α=0.7500000000、⟨V⟩=−0.582692（64³ 求积 −0.582695）。第 ③ 条是本站踩出来的：<b>直接式里有 f′/d³ 与 f″/d² 两个必须相互抵消的项</b>，p 轨道正好落在核上时它们各自爆炸，第一版能量给到 −10¹³ Ha。</p>
<p>还有一条免费的对称性判据：轴向向量的<b>模长与符号都不该影响能量</b>——[1,0,0]、[2,0,0]、[0.137,0,0]、[−1,0,0] 四写法实测极差 <b>6.66×10⁻¹⁶</b>（模长被 1/√S_pp 吸收、反号是同一根轨道）。这条在第 12 章不存在，因为那里没有轴。</p>
<h2>合法性仍然只有一条：退回 s-only 必须逐位不动</h2>
<p>去掉所有 t 字段后，AM.PB 必须与第 12 章、进而与第 9 章逐位相同：对 AM.Dimer 的 ΔS/Δh/Δo/ΔE 实测 <b>5.55×10⁻¹⁶</b>，切键档对 AM.QMMM 的 bond(cut=1) 在 R=2.0/2.6/3.4 三点差 <b>0.0e+0</b>。角度模型里同一条以另一种形式出现：<b>link s 档与完整档在 27 个 ψ 格点上最大 |ΔE|=0.0e+0</b>——因为在这个模型里"补一颗 1s + 核电荷"与"那颗原子本来就有 1s + 核电荷"是同一件东西。第 12 章那条结论在新几何下复现了一次，这不是巧合，是这台引擎唯一可信的地方。</p>
<h2>方向的价格：pσ 与 pπ 差多少</h2>
<p>把参照系缩到两中心（A 的 1s + B 的 1s 与一根 p，键轴取 x），只改 p 的轴与键轴的夹角 γ：</p>
<table class="nums"><thead><tr><th>γ（p 轴与键轴夹角）</th><td>0°（σ）</td><td>45°</td><td>90°（π）</td></tr></thead><tbody>
<tr><th>总能量 (Ha)，R=1.9、α_p=0.20</th><td>−0.50383907</td><td>—</td><td>−0.49985086</td></tr>
</tbody></table>
<p>σ–π 劈裂 = <b>7.28 kJ/mol</b>；y 与 z 两根 π 的能量差 <b>0.0e+0</b>（绕键轴旋转对称，这条不是"很小"而是<b>逐位为 0</b>，因为它由对称性保护）。劈裂的强度随几何与指数一起走：</p>
<table class="nums"><thead><tr><th>R (a₀)</th><td>1.4</td><td>1.9</td><td>2.6</td><td>3.6</td></tr></thead><tbody>
<tr><th>σ–π 劈裂 (kJ/mol)</th><td>4.52</td><td>7.28</td><td>12.47</td><td>20.45</td></tr></tbody></table>
<table class="nums"><thead><tr><th>α_p</th><td>0.10</td><td>0.20</td><td>0.35</td><td>0.60</td></tr></thead><tbody>
<tr><th>σ–π 劈裂 (kJ/mol)</th><td>0.02</td><td>7.28</td><td>28.92</td><td>28.14</td></tr></tbody></table>
<p>两条都不合教科书直觉，值得停一下。<b>劈裂随 R 变大</b>（不是随重叠衰减而变小）：R 越大两中心的 s 越接近简并，微扰式的 ΔE ∝ |⟨s|H|p⟩|²/Δ 里分母塌得比分子快，于是远距离处方向感反而更强——这恰好是跨边界那一根键所处的区域。<b>α_p 到 0.60 时劈裂不再涨</b>：p 收缩成"另一颗更紧的 s 的导数"，与 1s 的能量差拉开、混合变弱，劈裂饱和后回落。</p>
<h2>cos²γ 是矩阵元的定律，不是总能量的定律</h2>
<p>把 p 的轴从 σ 转到 π，直觉告诉你能量按 cos²γ 走。这条定律<b>只对 Rayleigh 商成立</b>：单中心 p 的 ⟨p_γ|H|p_γ⟩/⟨p_γ|p_γ⟩ 对 cos²γ 的最大偏差实测 <b>3.47×10⁻¹⁸ Ha</b>（机器精度）。但两中心的<b>基态总能量</b>是松弛后的本征值，19 个 γ 格点（0…90°）上对同一条 cos² 律偏到 <b>4.64×10⁻⁴ Ha = 1.22 kJ/mol</b>（19 格点），占劈裂的 17 %。差的是弛豫（σ 混进 1s 之后把能级又往下拉）。<b>凡是拿 cos² 律做参数化的地方，都要说清哪一层在用：轨道能/矩阵元一层是精确的，基态能一层有 17 % 的系统偏差。</b>这条与第 12 章"阱深要对哪条闭式"是同一类错误——公式没错，用错层就错。</p>
<h2>变分阶梯：p 买方向，弥散 s 买径向</h2>
<p>同一个两中心体系逐级加函数（α_p=0.20，R=1.9）：</p>
<table class="nums"><thead><tr><th>基组</th><td>n</td><td>E (Ha)</td><td>相对 2s 的收益 (kJ/mol)</td></tr></thead><tbody>
<tr><th>2s</th><td>2</td><td>−0.49985086</td><td>0</td></tr>
<tr><th>+2pσ</th><td>4</td><td>−0.50383907</td><td>10.47</td></tr>
<tr><th>+2pπ（只加 π）</th><td>4</td><td>−0.49985086</td><td><b>0.00（与 2s 逐位相同）</b></td></tr>
<tr><th>+4pπ（σ 已有）</th><td>8</td><td>−0.50383907</td><td>10.47（π 一分不赚）</td></tr>
<tr><th>+2s(α=0.20)（各向同性的弥散 s）</th><td>4</td><td>−0.50682548</td><td>18.36</td></tr>
</tbody></table>
<p>三件事。<b>一：只加 π 的能量与 2s 逐位相同</b>——π 块与 σ 块解耦（σ↔π 交叉元在 8 基组、键轴取 x 时实测 <b>0.0e+0</b>），π 对称性里最低的本征值高于 σ 基态，所以取 min 时它完全不影响结果。这不是"收益很小"，是<b>严格为零</b>，一条免费的对称性体检。<b>二：加了 σ 之后再补四根 π，仍然一分不赚</b>（同一原因）。<b>三：同样多一根函数，弥散的 s 比 pσ 多买 7.9 kJ/mol</b>——在这个一电子模型里能量的瓶颈是<b>径向</b>（指数不够灵活），不是角向。所以"补 p 更好"这句话必须限定：<b>p 买到的是方向，不是能量下限</b>；若目的是把势能的数值做准，加弥散 s 更划算，但它对"这根键指向哪"依然一个字都不说。</p>
<h2>角度刚度：切键档多出一根假力矩</h2>
<p>回到三中心。ψ₀=109.5°（四面体角）处的力矩 τ=−∂E/∂ψ 与刚度 k=∂²E/∂ψ²（中心差分 h=10⁻⁴ rad）：</p>
<table class="nums"><thead><tr><th>档位</th><td>E(ψ₀) (Ha)</td><td>τ (Ha/rad)</td><td>k (kJ/mol/rad²)</td><td>k 对完整比</td></tr></thead><tbody>
<tr><th>完整（三颗 1s）</th><td>−0.11785883</td><td>4.55×10⁻²</td><td>142.0</td><td>100.0 %</td></tr>
<tr><th>切键（只剩 MM 电荷）</th><td>−0.09231862</td><td>7.22×10⁻²</td><td>220.8</td><td>155.5 %</td></tr>
<tr><th>link s</th><td>−0.11785883</td><td>4.55×10⁻²</td><td>142.0</td><td>100.0 %（0 个 bit）</td></tr>
<tr><th>link sp（轴沿 B→C）</th><td>−0.11864174</td><td>4.27×10⁻²</td><td>128.7</td><td>90.6 %</td></tr>
<tr><th>轴冻结在 ψ₀=50°</th><td>−0.11904022</td><td>4.82×10⁻²</td><td>170.6</td><td>120.1 %</td></tr>
<tr><th>ghost p（不给核）</th><td>−0.09563608</td><td>7.29×10⁻²</td><td>209.9</td><td>147.8 %</td></tr>
</tbody></table>
<p>先说这台的<b>限制</b>：一电子三核的基态偏好直线，ψ 扫（50…180°）里所有档位的极小点都落在窗口边界 180°，<b>本站因此不报"平衡键角"</b>（第 12 章为窗口假象立过的规矩，这里同样适用）。所以上表读的是<b>在指定参考角上的导数</b>——这正是一台力场在给定几何上放角度项时用到的量。</p>
<p>看账：<b>切键档把刚度做成 155.5 %，力矩多出 2.66×10⁻² Ha/rad = 69.9 kJ/mol/rad</b>。这不是"少了个键所以软一点"，是<b>方向上多出来一根假的驱动力</b>：模型会自己往直线跑得更凶。补上沿键的 p，刚度回到 90.6 %、力矩回到 4.27×10⁻²（完整档 4.55×10⁻²，差 −7.5 kJ/mol/rad）——<b>九成的角度账被一根 p 找回来了</b>。ghost p（只补基不给核）落在 147.8 %：它白捡 8.7 kJ/mol 的能量，也白捡一点方向感，但补不上核电荷那一笔账，刚度仍然偏高 48 %。</p>
<h2>方向写死的代价：一条会翻符号的账</h2>
<p>link 的轴从哪儿来？两种写法：每次几何变化后重算 B→C 方向（协变），或者在某个几何上算一次之后写死（沿用力场既有方向、或把局部坐标硬绑到实验室轴）。本站把"写死"做成连续旋钮：轴冻结在 ψ₀，于是 ψ₀=当前 ψ 时两档<b>逐位相同</b>（实测 0.0e+0，页面把它当自检）。默认 ψ₀=50° 时，ψ 扫上两档之差最大 <b>|ΔE|=7.58 kJ/mol（α_p=0.20）</b>，而协变档把整套坐标做任意刚性转动＋平移后 <b>|ΔE|≤1.7×10⁻¹⁵ Ha</b>（Node 与 Chromium 在 10⁻¹⁵ 这一档就该不同）。这条与第 12 章那条"整条键转 149° 掉 21.20 kJ/mol"是同一个病的 p 版——<b>说明这不是 p 函数引入的新麻烦，而是 p 函数把原来就存在的麻烦显式化了</b>：s-only 模型根本没有轴，也就无所谓冻结；有了轴，"轴从哪儿来"立刻变成一条守恒律级别的要求。</p>
<p>但这条账<b>不是</b> cos²/sin² 定律能外推的。把冻结代价与"劈裂×sin²(ψ−ψ₀)"的预测并排量一遍（α_p=0.20、劈裂 7.28）：</p>
<table class="nums"><thead><tr><th>ψ</th><td>50°</td><td>80°</td><td>110°</td><td>140°</td><td>170°</td><td>180°</td></tr></thead><tbody>
<tr><th>冻结−沿键 (kJ/mol)</th><td>0.00</td><td><b>+7.35</b></td><td>−1.17</td><td>−2.58</td><td>+0.48</td><td>+0.44</td></tr>
<tr><th>sin² 预测 (kJ/mol)</th><td>0.00</td><td>1.82</td><td>5.46</td><td><b>7.28</b></td><td>5.46</td><td>4.27</td></tr>
</tbody></table>
<p>三处失配：<b>符号会翻</b>（110°、140° 上冻结档反而更低）、<b>峰位在 76° 而不在 140°</b>、<b>量级在 80° 处差 4 倍</b>。原因不难找：换一根 p 轴等于<b>换掉整个变分空间</b>，两个空间的基态能量之间没有"谁必高谁必低"的关系；而 sin² 定律只属于矩阵元那一层。于是方向性的账要分三层报：<b>矩阵元层 cos² 严格（偏差 ≤3.5×10⁻¹⁸ Ha）→ 两中心松弛能层近似（偏 1.22 kJ/mol）→ 三中心层连形状都不对（符号与峰位都错）</b>。更糟的是 α_p=0.10 那一档：劈裂只有 0.02 kJ/mol，冻结代价却有 <b>1.75 kJ/mol，大 87 倍</b>。<b>拿"轨道劈裂"去估"方向写死的损失"，在这台模型里可以错两个数量级。</b></p>
<p>还有一层要提防：因为误差会翻符号，<b>只看总能量的体检查不出轴写死了</b>——在某些角度上写死的版本还更"好"（更低）。能抓住它的只有两条：一是刚性转动整个体系（协变档该逐位不动），二是把 τ(ψ) 曲线与完整档并排画出来看缺口。这也是本章把 τ 单独做成一条下横条的原因。</p>
<h2>高斯模型自己的价签：2s−2p 间隙低 17 %</h2>
<p>单中心 H（一个电子 + 一份 +1 核，变分指数）：1s 给 <b>−0.42441200（α=0.282）</b>，2p 给 <b>−0.11316956（α=0.046）</b>；真值是 −0.5 与 −0.125（n=2 简并）。间隙 <b>0.311242 Ha = 817.2 kJ/mol，比真的 0.375 Ha 低 17.0 %</b>。三根 p 在同一中心、同一指数下严格简并（极差 <b>0.0e+0</b>）——各向同性没错，错的是"一根高斯想同时当 1s 和 2s"。所以本章所有 kJ/mol 级的结论都要记住这一层：<b>本站的方向性劈裂（7~29 kJ/mol）与角度账（百 kJ/mol/rad² 级）都小于基组本身的系统误差</b>，它们回答的是"谁与谁比、差多少"，不是"绝对值应该是几"。这与量子站第 20 章基组阶梯那条完全一致：要 2s/2p 分开，至少要双 ζ。</p>
<h2>本章的八本账</h2>
<ul>
<li>回归：s-only 对 AM.Dimer ≤5.55×10⁻¹⁶、对第 9 章切键档 0.0e+0；link s 与完整档在 27 个 ψ 格点上 0.0e+0。</li>
<li>p 积分三条独立检查：中心差分 9.8×10⁻⁶/3.4×10⁻⁶/3.8×10⁻⁵（重叠/动能/势能，即差分截断本身）；三维求积 S、T 到 3e-6 绝对值以内，p 落在核上的极限 ⟨p|p⟩=α、⟨T⟩=2.5α 逐位。</li>
<li>对称性免费判据：y=z 两根 π 简并到 0.0e+0；σ↔π 交叉元 0.0e+0（8 基组）；轴向模长与符号不变性 6.66×10⁻¹⁶。</li>
<li>方向的价格：σ–π 劈裂 4.52/7.28/12.47/20.45 kJ/mol（R=1.4/1.9/2.6/3.6）、0.02/7.28/28.92/28.14（α_p=0.10/0.20/0.35/0.60）。</li>
<li>定律的三层适用域：矩阵元 0.0×10⁰ Ha（页面当场打）→ 两中心基态偏 1.22 kJ/mol → 三中心连峰位与符号都不对。</li>
<li>阶梯：+pπ 与 2s 逐位相同（收益严格 0）；弥散 s 买 18.36 kJ/mol，比 pσ 的 10.47 更多。</li>
<li>角度账：切键档刚度 155.5 %、假力矩 2.66×10⁻² Ha/rad=69.9 kJ/mol/rad；补沿键 p 回到 90.6 %；ghost p 147.8 %；极小点在窗口边界 ⇒ 不报平衡角。</li>
<li>不变性账：轴冻结最大 7.58 kJ/mol（α_p=0.20，31.9 @α_p=0.35）、ψ₀=ψ 时严格 0；协变档刚转+平移 ≤1.7×10⁻¹⁵ Ha；单中心 H 的 2s−2p 间隙低 17.0 %。</li>
</ul>
<p>接 <a href="chapter-12.html">第 12 章</a>（同一族 s 闭式与"转方向就该不动"那条纪律的出处）、<a href="chapter-09.html">第 9 章</a>（切键丢共振项的记账，本章换成角度版力矩）、<a href="chapter-11.html">第 11 章</a>（多体环境与恒温器：这里的三个中心是刚性的，方向账要变成热账得靠它）、<a href="../QM/chapter-20.html">QM 站第 20 章</a>（基组阶梯：极化函数与 2s/2p 简并的缺失）。<b>本章没做的三件事</b>：一是 d/f 函数（同一套中心求导可以做，但本站的边界问题只到 sp 这一层）；二是<b>非局域赝势</b>——真 ECP 的角动量依赖投影算符在这里只能用"改 Z_L / 改 α_p"近似，本站那一档是 scalar 的；三是把方向账接到动力学上（p 轴跟着键转 ⇒ 力多了一项"轴导数"，第 3 章那三本账在这里会长出第四本）。<b>下一步</b>是毕业桥：把这十四章的档位表对着 CP2K/QE/LAMMPS/OpenMM 的关键字查一遍，"软件里有选项、站里没有答案"的账在那里结。</p>`,

  sim(cfg, api) {
    const A0 = 0.30, KJ = 2625.5, D = 1.90, PS0 = 50, PS1 = 180, NPS = 44;
    let gear = cfg.gear === undefined ? 3 : Math.round(cfg.gear);
    let psi = cfg.psi === undefined ? 110 : Math.round(cfg.psi);
    let R = cfg.R === undefined ? 1.9 : cfg.R;
    let al = cfg.al === undefined ? 0.20 : cfg.al;
    let tilt = cfg.tilt === undefined ? 50 : Math.round(cfg.tilt);
    const gname = ['完整', '切键', 'link s', 'link sp', '轴冻结', 'ghost p'];
    /* B 在原点（角顶、边界那一侧的原子），A 沿 −x；C 在离 B 为 D、与 B→A 夹 ψ 的方向上 */
    function dir(psid) { const r = psid * Math.PI / 180; return [-Math.cos(r), -Math.sin(r), 0]; }
    function sys(g, psid, Rv, alv, fixv) {
      Rv = Rv === undefined ? R : Rv; alv = alv === undefined ? al : alv;
      const C = [D * dir(psid)[0], D * dir(psid)[1], 0], n = dir(psid);
      const nf = dir(fixv === undefined ? tilt : fixv);
      const bas = [{ A: [0, 0, 0], a: A0, Z: 1 }, { A: [-Rv, 0, 0], a: A0, Z: 1 }], mm = [];
      if (g === 0) bas.push({ A: C, a: A0, Z: 1 });
      else if (g === 1) mm.push({ q: 1, p: C });
      else if (g === 2) { bas.push({ A: C, a: A0, Z: 1 }); mm.push({ q: 1, p: C, dead: true }); }
      else if (g === 3) { bas.push({ A: C, a: A0, Z: 1 }, { A: C, a: alv, Z: 0, t: n }); mm.push({ q: 1, p: C, dead: true }); }
      else if (g === 4) { bas.push({ A: C, a: A0, Z: 1 }, { A: C, a: alv, Z: 0, t: nf }); mm.push({ q: 1, p: C, dead: true }); }
      else { bas.push({ A: C, a: alv, Z: 0, t: n }); mm.push({ q: 1, p: C }); }
      return { bas, mm };
    }
    const En = (g, psid, Rv, alv, fixv) => AM.PB.energy(sys(g, psid, Rv, alv, fixv)).E;
    /* ---- 缓存：六档 E(ψ) 只随 (R, α_p) 变；冻结档另随 ψ₀；两中心方向参照系同前两个键 ---- */
    let cs = null, cz = null, tw = null;
    function psiCurves() {
      const k = R + '|' + al;
      if (!cs || cs.key !== k) {
        const ps = [], c6 = [[], [], [], [], [], []];
        for (let i = 0; i <= NPS; i++) ps.push(PS0 + (PS1 - PS0) * i / NPS);
        for (const g of [0, 1, 2, 3, 5]) for (const p of ps) c6[g].push(En(g, p) * KJ);
        cs = { key: k, ps, c6 };
      }
      if (!cz || cz.key !== k + '|' + tilt) {
        const v = []; for (const p of cs.ps) v.push(En(4, p) * KJ);
        cz = { key: k + '|' + tilt, v };
      }
      return { ps: cs.ps, c6: cs.c6, fz: cz.v };
    }
    function twoCentres() {                                    /* 参照系：A(1s,Z=1)+B(1s,Z=1)+p(α_p)，键轴 x */
      const k = R + '|' + al;
      if (!tw || tw.key !== k) {
        const b = (t) => [{ A: [0, 0, 0], a: A0, Z: 1 }, { A: [R, 0, 0], a: A0, Z: 1 }].concat(t ? [{ A: [R, 0, 0], a: al, Z: 0, t: t }] : []);
        const es = AM.PB.energy({ bas: b(null) }).E * KJ;
        const sg = AM.PB.energy({ bas: b([1, 0, 0]) }).E * KJ, pi = AM.PB.energy({ bas: b([0, 1, 0]) }).E * KJ, pz = AM.PB.energy({ bas: b([0, 0, 1]) }).E * KJ;
        const gs = [], ea = [], el = [];
        for (let i = 0; i <= 18; i++) {
          const g = i * Math.PI / 36; gs.push(g * 180 / Math.PI);
          ea.push(AM.PB.energy({ bas: b([Math.cos(g), Math.sin(g), 0]) }).E * KJ);
          el.push(pi + (sg - pi) * Math.cos(g) ** 2);
        }
        /* 阶梯 */
        const add = (t2, s2) => { const base = b(null).slice(); if (t2) for (const A of [[0, 0, 0], [R, 0, 0]]) base.push({ A, a: al, Z: 0, t: t2 }); if (s2) for (const A of [[0, 0, 0], [R, 0, 0]]) base.push({ A, a: al, Z: 0 }); return AM.PB.energy({ bas: base }).E * KJ; };
        const lad = [['2s', es], ['+2pσ', add([1, 0, 0])], ['+2pπ', add([0, 1, 0])], ['+2pσ+4pπ', (() => { const base = b([1, 0, 0]).slice(); for (const t of [[0, 1, 0], [0, 0, 1]]) for (const A of [[0, 0, 0], [R, 0, 0]]) base.push({ A, a: al, Z: 0, t }); return AM.PB.energy({ bas: base }).E * KJ; })()], ['+2s(α_p)', add(null, true)]];
        /* 劈裂 vs α_p（两条 R）*/
        const als = [], sp1 = [], sp2 = [];
        for (let a = 0.06; a <= 0.901; a += 0.03) {
          const mk = (rr, t) => [{ A: [0, 0, 0], a: A0, Z: 1 }, { A: [rr, 0, 0], a: A0, Z: 1 }, { A: [rr, 0, 0], a, Z: 0, t }];
          als.push(a); sp1.push((AM.PB.energy({ bas: mk(R, [0, 1, 0]) }).E - AM.PB.energy({ bas: mk(R, [1, 0, 0]) }).E) * KJ);
          sp2.push((AM.PB.energy({ bas: mk(3.0, [0, 1, 0]) }).E - AM.PB.energy({ bas: mk(3.0, [1, 0, 0]) }).E) * KJ);
        }
        /* cos²γ 属于哪一层：单中心 p 的 Rayleigh 商（矩阵元层，无弛豫）必须严格服从 */
        let exact = 0;
        {
          const rq = (tt) => { const e = AM.PB.energy({ bas: [{ A: [0, 0, 0], a: al, Z: 0, t: tt }], mm: [{ q: 1, p: [0, 0, 0] }] }); return e.H[0][0] / e.Sop[0][0]; };
          const s1 = rq([1, 0, 0]), p1v = rq([0, 1, 0]);
          for (let i = 0; i <= 12; i++) {
            const g = i * Math.PI / 24, e = rq([Math.cos(g), Math.sin(g), 0]);
            exact = Math.max(exact, Math.abs(e - (p1v + (s1 - p1v) * Math.cos(g) ** 2)));
          }
        }
        tw = { key: k, es, sg, pi, pz, gs, ea, el, lad, als, sp1, sp2, split: pi - sg, exact };
      }
      return tw;
    }
    /* τ、k：参考角上的导数（本站的模型在窗口内没有弯曲极小，所以只报导数不报平衡角） */
    function angle(g, psid) {
      const h = 1e-4, r = psid * Math.PI / 180;
      const f0 = En(g, psid), fp = (r + h) * 180 / Math.PI, fm = (r - h) * 180 / Math.PI;
      return { E: f0, tau: -(En(g, fp) - En(g, fm)) / (2 * h), k: (En(g, fp) - 2 * f0 + En(g, fm)) / (h * h) };
    }
    function step() {
      psi = psi + 1 > PS1 ? PS0 : psi + 1;
      const el = document.getElementById('psi');
      if (el) { el.value = psi; el.dispatchEvent(new Event('input')); }
    }
    function set(k, v) {
      if (k === 'gear') gear = Math.round(v); else if (k === 'psi') psi = Math.round(v);
      else if (k === 'R') R = v; else if (k === 'al') al = v; else if (k === 'tilt') tilt = Math.round(v);
    }
    /* 基函数取值（含 p）：φ_s=N·e^{−α|r−A|²}，φ_p=∂_n(A)φ_s=2α(n·x)φ_s ⇒ 节面在 n·x=0 */
    function bfun(f, r) {
      const x = [r[0] - f.A[0], r[1] - f.A[1], r[2] - f.A[2]], n = AM.PB.nd(f.t);
      const s = Math.pow(2 * f.a / Math.PI, 0.75) * Math.exp(-f.a * (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]));
      return n ? 2 * f.a * (x[0] * n[0] + x[1] * n[1] + x[2] * n[2]) * s : s;
    }
    function rho(bas, mo, x) {                                  /* 沿 B→A 轴（模型里的 x 轴）的密度 */
      let a = 0;
      for (let j = 0; j < bas.length; j++) a += mo[j] * bfun(bas[j], [x, 0, 0]);
      return a * a;
    }
    let tk = null;
    function tauCurves() {                                    /* τ(ψ)=−∂E/∂ψ：当前档与完整档 */
      const k = R + '|' + al + '|' + gear;
      if (!tk || tk.key !== k) {
        const ps = [], c = [], f = [];
        for (let i = 0; i <= NPS; i += 3) {                            /* τ 每三点取一格：曲线平滑，省下的是每帧最贵的一批闭式 */
          const p = PS0 + (PS1 - PS0) * i / NPS; ps.push(p);
          c.push(tauOf(gear, p)); f.push(tauOf(0, p));
        }
        tk = { key: k, ps, c, f };
      }
      return tk;
    }
    function tauOf(g, psid) {
      const h = 1e-4, r = psid * Math.PI / 180;
      return -(En(g, (r + h) * 180 / Math.PI) - En(g, (r - h) * 180 / Math.PI)) / (2 * h);
    }
    function metrics() {
      const s = AM.PB.energy(sys(gear, psi)), C = psiCurves(), t = twoCentres(), a = angle(gear, psi), af = angle(0, psi);
      const np = sys(gear, psi).bas.filter(f => AM.PB.nd(f.t)).length;
      /* 冻结方向的账：当场一格 + ψ 扫上的最大（两侧都走缓存） */
      const frz = (En(4, psi) - En(3, psi)) * KJ;
      let frzMax = 0;
      for (let i = 0; i < C.ps.length; i++) { const d = C.fz[i] - C.c6[3][i]; if (Math.abs(d) > Math.abs(frzMax)) frzMax = d; }
      /* 协变体检：整体系刚性转 40° 并平移 */
      const mv = AM.PB.energy(AM.PB.move(sys(gear, psi), AM.PB.rotZ(0.7), [0.4, -0.9, 0.2])).E;
      const cov = (s.E - mv) * KJ;
      /* s-only 回归：把 p 全拆掉，必须与第 12/9 章逐位相同 */
      const so2 = Math.abs(AM.PB.energy({ bas: [{ A: [0, 0, 0], a: A0, Z: 1 }, { A: [-R, 0, 0], a: A0, Z: 1 }] }).E - new AM.Dimer(A0).at(R).Eg).toExponential(2);
      let law = 0; for (let i = 0; i < t.gs.length; i++) law = Math.max(law, Math.abs(t.ea[i] - t.el[i]));
      const a1 = gname[gear] + '｜n=' + s.n + ' 个基函数（' + (s.n - np) + ' 根 s + ' + np + ' 根 p）、1 个电子'
        + '｜E=' + s.E.toFixed(6) + ' Ha｜对完整档 ' + ((s.E - En(0, psi)) * KJ >= 0 ? '+' : '') + ((s.E - En(0, psi)) * KJ).toFixed(2) + ' kJ/mol'
        + '｜λ_min(S)=' + s.smin.toExponential(2) + (s.smin < 1e-10 ? ' ⇒ 线性相关，能量是废的' : '') + '｜0 号布居=' + s.pop.toFixed(4);
      const a2 = '角度账 @ψ=' + psi + '°：τ=−∂E/∂ψ=' + a.tau.toExponential(3) + ' Ha/rad（完整 ' + af.tau.toExponential(3) + '，差 ' + ((a.tau - af.tau) * KJ).toFixed(1) + ' kJ/mol/rad）'
        + '｜k=∂²E/∂ψ²=' + (a.k * KJ).toFixed(1) + ' kJ/mol/rad²=完整的 ' + (100 * a.k / af.k).toFixed(1) + '%'
        + '｜E(ψ) 在 50…180° 内极小点落在窗口边界 ⇒ 这台模型没有弯曲井，不报平衡角';
      const a3 = '方向的价格：σ–π 劈裂=' + t.split.toFixed(2) + ' kJ/mol（R=' + R.toFixed(2) + '、α_p=' + al.toFixed(2) + '）｜y、z 两根 π 的能量差=' + (t.pz - t.pi).toExponential(1)
        + '｜cos²γ 律属于哪一层：矩阵元偏 ' + t.exact.toExponential(2) + ' Ha、松弛总能量偏 ' + law.toFixed(2) + ' kJ/mol（占劈裂 ' + (100 * law / Math.max(1e-9, t.split)).toFixed(0) + ' %）'
        + '｜阶梯：+2pπ 比 2s 低 ' + (t.es - t.lad[2][1]).toFixed(2) + ' kJ/mol（π 块解耦 ⇒ 该为 0）';
      const a4 = '不变性账：轴冻结在 ψ₀=' + tilt + '° ⇒ 当前差 ' + frz.toFixed(2) + ' kJ/mol、ψ 扫上最大 ' + frzMax.toFixed(2)
        + '｜同档刚转 40°+平移后 ΔE=' + (cov / KJ).toExponential(2) + ' Ha（协变该到机器精度）'
        + '｜s-only 回归：link s 对完整档 ' + ((En(2, psi) - En(0, psi)) * KJ).toExponential(1) + ' kJ/mol、二中心对 AM.Dimer ' + so2 + ' Ha';
      return [a1, a2, a3, a4];
    }
    function draw(ctx, W, H) {
      const s = AM.PB.energy(sys(gear, psi)), u = dir(psi), B = [0, 0, 0], A = [-R, 0, 0], C = [D * u[0], D * u[1], 0];
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      const px = 8, py = 14, pw = 340, ph = 210, cx = px + pw / 2, cy = py + ph / 2, sc = (pw / 2 - 30) / 3.2;
      const v0 = [(A[0] + C[0]) / 2, (A[1] + C[1]) / 2];
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, py, pw, ph);
      const V = (x, y) => [cx + (x - v0[0]) * sc, cy - (y - v0[1]) * sc];
      ctx.save(); ctx.beginPath(); ctx.rect(px + 1, py + 1, pw - 2, ph - 2); ctx.clip();
      /* QM/MM 边界：过 B–C 中点、垂直于 B→C 的虚线 */
      const mid = V(C[0] / 2, C[1] / 2), pv = V(C[0] / 2 - u[1], C[1] / 2 + u[0]);
      ctx.strokeStyle = 'rgba(85,217,239,.5)'; ctx.setLineDash([4, 4]); ctx.lineWidth = 1.4;
      ctx.beginPath(); ctx.moveTo(mid[0] - (pv[0] - mid[0]) * 1.6, mid[1] - (pv[1] - mid[1]) * 1.6);
      ctx.lineTo(mid[0] + (pv[0] - mid[0]) * 1.6, mid[1] + (pv[1] - mid[1]) * 1.6); ctx.stroke(); ctx.setLineDash([]); ctx.lineWidth = 1;
      /* ρ(x) 沿 B→A 轴（p 的节面在这里看得见：剖面在节面处触零） */
      const bas = sys(gear, psi).bas;
      let mx = 0; for (let i = 0; i <= 80; i++) mx = Math.max(mx, rho(bas, s.c, -3.2 + 4.2 * i / 80)); mx = mx || 1;
      ctx.strokeStyle = AM.colors.purple; ctx.lineWidth = 1.7; ctx.beginPath();
      for (let i = 0; i <= 80; i++) {
        const x = -3.2 + 4.2 * i / 80, amp = rho(bas, s.c, x) / mx * 1.05, p = V(x, amp);
        i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]);
      }
      ctx.stroke(); ctx.lineWidth = 1;
      /* 键与轴 */
      const VA = V(A[0], A[1]), VB = V(B[0], B[1]), VC = V(C[0], C[1]);
      ctx.strokeStyle = AM.colors.green; ctx.lineWidth = 2.6; ctx.beginPath(); ctx.moveTo(VA[0], VA[1]); ctx.lineTo(VB[0], VB[1]); ctx.stroke();
      if (gear >= 3) {
        const n = gear === 4 ? dir(tilt) : u;
        if (gear === 4) {                                     /* 真键方向（灰虚）与冻结轴（琥珀虚）同框 */
          const gt = V(C[0] + 1.5 * u[0], C[1] + 1.5 * u[1]);
          ctx.strokeStyle = 'rgba(158,176,206,.55)'; ctx.setLineDash([3, 3]); ctx.beginPath();
          ctx.moveTo(VC[0], VC[1]); ctx.lineTo(gt[0], gt[1]); ctx.stroke(); ctx.setLineDash([]);
        }
        const e1 = V(C[0] + 1.35 * n[0], C[1] + 1.35 * n[1]), e2 = V(C[0] - 1.35 * n[0], C[1] - 1.35 * n[1]);
        ctx.strokeStyle = AM.colors.amber; ctx.lineWidth = 2; ctx.setLineDash(gear === 4 ? [5, 3] : []);
        ctx.beginPath(); ctx.moveTo(e2[0], e2[1]); ctx.lineTo(e1[0], e1[1]); ctx.stroke(); ctx.setLineDash([]); ctx.lineWidth = 1;
        const ang = Math.atan2(e1[1] - e2[1], e1[0] - e2[0]);
        ctx.fillStyle = AM.colors.amber; ctx.beginPath();
        ctx.moveTo(e1[0], e1[1]); ctx.lineTo(e1[0] - 8 * Math.cos(ang - 0.4), e1[1] - 8 * Math.sin(ang - 0.4));
        ctx.lineTo(e1[0] - 8 * Math.cos(ang + 0.4), e1[1] - 8 * Math.sin(ang + 0.4)); ctx.closePath(); ctx.fill();
        const no = V(C[0] + 0.55 * n[1], C[1] - 0.55 * n[0]), no2 = V(C[0] - 0.55 * n[1], C[1] + 0.55 * n[0]);
        ctx.strokeStyle = 'rgba(240,143,176,.75)'; ctx.setLineDash([2, 2]); ctx.beginPath(); ctx.moveTo(no[0], no[1]); ctx.lineTo(no2[0], no2[1]); ctx.stroke(); ctx.setLineDash([]);
      }
      const dot = (p, col, r, tag) => {
        ctx.fillStyle = col; ctx.beginPath(); ctx.arc(p[0], p[1], r, 0, 7); ctx.fill();
        ctx.fillStyle = AM.colors.bg; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(tag, p[0], p[1] + .5);
      };
      dot(VB, AM.colors.green, 7, 'B'); dot(VA, AM.colors.green, 6, 'A');
      dot(VC, gear === 1 ? AM.colors.red : gear === 5 ? AM.colors.text : gear >= 2 ? AM.colors.pink : AM.colors.green, 6,
        gear === 0 ? 'C' : gear === 1 ? '+' : gear === 5 ? 'g' : 'L');
      ctx.restore();
      ctx.fillStyle = AM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('∠ABC=' + psi + '°｜R_AB=' + R.toFixed(2) + '、R_BC=' + D.toFixed(2), px + 4, py + 3);
      ctx.fillStyle = AM.colors.purple; ctx.fillText('ρ(x) 沿 B→A 轴（紫）', px + 4, py + 17);
      ctx.fillStyle = AM.colors.amber; ctx.fillText(gear >= 3 ? (gear === 4 ? '琥珀虚线=冻结的 p 轴' : '琥珀箭头=p 轴（沿 B→C）') : '本档没有轴：s 是球', px + 4, py + 31);
      ctx.fillStyle = gear === 4 ? AM.colors.red : AM.colors.green;
      ctx.fillText('青虚线=QM/MM 边界（切在 B–C 中间）', px + 4, py + ph - 15);
      /* 能量分项 */
      const bx = 360, bw = 208, segs = [['电子项', s.el, AM.colors.cyan], ['核–核', s.rep, AM.colors.green], ['核–MM', s.pol, AM.colors.purple], ['MM–MM', s.qmm, AM.colors.amber]];
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(bx, py, bw, 126);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('能量分项 (Ha)', bx + 5, py + 4);
      const amx = Math.max.apply(null, segs.map(x => Math.abs(x[1]))) || 1;
      segs.forEach((sd, i) => {
        const yy = py + 22 + i * 21, wv = Math.abs(sd[1]) / amx * (bw - 116), x0 = bx + 6 + (bw - 116) / 2;
        ctx.fillStyle = sd[2]; ctx.fillRect(sd[1] < 0 ? x0 - wv : x0, yy, Math.max(1, wv), 12);
        ctx.strokeStyle = 'rgba(158,176,206,.4)'; ctx.beginPath(); ctx.moveTo(x0, yy - 2); ctx.lineTo(x0, yy + 13); ctx.stroke();
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(sd[0], bx + 5, yy + 12);
        ctx.textAlign = 'right'; ctx.fillText(sd[1].toFixed(5), bx + bw - 5, yy + 1);
      });
      const dfull = (s.E - En(0, psi)) * KJ;
      ctx.fillStyle = Math.abs(dfull) < 1e-9 ? AM.colors.green : AM.colors.red; ctx.textAlign = 'left';
      ctx.fillText('E=' + s.E.toFixed(6) + '｜对完整档 ' + (dfull >= 0 ? '+' : '') + dfull.toFixed(2) + ' kJ/mol', bx + 5, py + 110);
      /* 读数条 */
      const a = angle(gear, psi), af = angle(0, psi), t = twoCentres(), C2 = psiCurves();
      const frz = (En(4, psi) - En(3, psi)) * KJ;
      let frzMax = 0; for (let i = 0; i < C2.ps.length; i++) { const d = C2.fz[i] - C2.c6[3][i]; if (Math.abs(d) > Math.abs(frzMax)) frzMax = d; }
      const cov = (s.E - AM.PB.energy(AM.PB.move(sys(gear, psi), AM.PB.rotZ(0.7), [0.4, -0.9, 0.2])).E) * KJ;
      let law = 0; for (let i = 0; i < t.gs.length; i++) law = Math.max(law, Math.abs(t.ea[i] - t.el[i]));
      const rows = [
        ['对完整', Math.min(100, Math.abs(dfull) * 1.6), dfull.toFixed(1), Math.abs(dfull) < 1e-9 ? AM.colors.green : AM.colors.red],
        ['τ (Ha/rad)', Math.min(100, Math.abs(a.tau) * 1000), a.tau.toExponential(2), AM.colors.cyan],
        ['Δτ vs 完整', Math.min(100, Math.abs(a.tau - af.tau) * 2000), ((a.tau - af.tau) * KJ).toFixed(1), Math.abs(a.tau - af.tau) < 1e-9 ? AM.colors.green : AM.colors.amber],
        ['k 对完整 %', Math.min(100, Math.abs(100 * a.k / af.k - 100)), (100 * a.k / af.k).toFixed(1), Math.abs(a.k / af.k - 1) < 1e-9 ? AM.colors.green : AM.colors.pink],
        ['σ–π kJ/mol', Math.min(100, t.split * 3), t.split.toFixed(2), AM.colors.purple],
        ['cos²偏差', Math.min(100, law * 60), law.toFixed(2), AM.colors.text],
        ['冻结ΔE', Math.min(100, Math.abs(frzMax) * 5), frzMax.toFixed(2), gear === 4 ? AM.colors.red : AM.colors.green],
        ['刚转ΔE', Math.min(100, Math.abs(cov) * 40), cov.toExponential(1), Math.abs(cov) < 1e-9 ? AM.colors.green : AM.colors.red]
      ];
      const rx = 582, rw = W - 590;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(rx, py, rw, rows.length * 16 + 10);
      rows.forEach((r, i) => {
        const yy = py + 12 + i * 16;
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText(r[0], rx + 6, yy);
        ctx.fillStyle = r[3]; ctx.fillRect(rx + 74, yy - 8, Math.max(2, Math.min(rw - 156, r[1] * (rw - 156) / 100)), 11);
        ctx.fillStyle = AM.colors.text; ctx.textAlign = 'right'; ctx.fillText(String(r[2]), rx + rw - 6, yy);
      });
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left';
      ctx.fillText('冻结 ΔE 当前 ' + frz.toFixed(2) + '／扫上最大 ' + frzMax.toFixed(2) + ' kJ/mol', rx + 6, py + rows.length * 16 + 6);
      /* 下横条：τ(ψ) 两条 */
      const gy = py + ph + 6, gh = H - gy - 24, TC = tauCurves();
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, gy, W - 16, gh);
      const all = TC.c.concat(TC.f);
      let lo = Math.min.apply(null, all), hi = Math.max.apply(null, all);
      if (hi - lo < 1e-9) { lo -= 1e-3; hi += 1e-3; }
      const GX = v => px + 6 + (v - PS0) / (PS1 - PS0) * (W - 28), GY = v => gy + gh - 7 - (v - lo) / (hi - lo) * (gh - 19);
      ctx.strokeStyle = 'rgba(158,176,206,.35)'; ctx.setLineDash([2, 4]); ctx.beginPath(); ctx.moveTo(GX(PS0), GY(0)); ctx.lineTo(GX(PS1), GY(0)); ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = AM.colors.text; ctx.setLineDash([4, 3]); ctx.beginPath();
      TC.f.forEach((v, i) => i ? ctx.lineTo(GX(TC.ps[i]), GY(v)) : ctx.moveTo(GX(TC.ps[0]), GY(v))); ctx.stroke(); ctx.setLineDash([]);
      ctx.strokeStyle = AM.colors.cyan; ctx.lineWidth = 2.2; ctx.beginPath();
      TC.c.forEach((v, i) => i ? ctx.lineTo(GX(TC.ps[i]), GY(v)) : ctx.moveTo(GX(TC.ps[0]), GY(v))); ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = AM.colors.amber; ctx.beginPath(); ctx.arc(GX(psi), GY(Math.max(lo, Math.min(hi, a.tau))), 3.6, 0, 7); ctx.fill();
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('τ(ψ)=−∂E/∂ψ (Ha/rad)：青=当前档、灰虚=完整档 ⇒ 两者之差就是力场必须用角度项补的那根假力矩', px + 6, gy + 4);
      ctx.fillText('运行 = 把 C 绕 B 转：τ 曲线的缺口是"方向没人管"的直接读数。', 8, H - 8);
    }
    function chart(ctx, W, H) {
      const Ht = H - 122;
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      const C = psiCurves(), t = twoCentres();
      /* 上左：六档 E(ψ)，各自对 ψ=50° 归一（只看形状） */
      const p1 = { l: 46, r: W / 2 + 6, t: 10, b: 24 };
      const cols = [AM.colors.text, AM.colors.red, AM.colors.cyan, AM.colors.green, AM.colors.amber, AM.colors.purple];
      const names = gname.concat([]);
      const rel = [];
      for (let g = 0; g < 6; g++) { const src = g === 4 ? C.fz : C.c6[g]; rel.push(src.map(v => v - src[0])); }
      const series = [];
      for (let g = 0; g < 6; g++) series.push({ x: C.ps, y: rel[g], color: cols[g], w: g === gear ? 2.6 : 1.2, dash: g === 0 ? [4, 3] : (g === gear ? [] : [2, 3]), label: names[g] + (g === gear ? ' ←当前' : ''), row: Math.min(5, g === 4 ? 5 : g) });
      AM.plot(ctx, W, Ht, p1, series, { x0: PS0, x1: PS1, xlabel: 'E(ψ)−E(50°) 六档 (kJ/mol)：形状＝角度账，高低＝记账' });
      /* 上右：E(γ) 实测 vs cos²γ 律 */
      const p2 = { l: W / 2 + 10, r: 14, t: 10, b: 24, keep: true };
      AM.plot(ctx, W, Ht, p2, [
        { x: t.gs, y: t.ea.map(v => v - t.es), color: AM.colors.cyan, w: 2.2, label: '实测 E(γ)−E(2s)' },
        { x: t.gs, y: t.el.map(v => v - t.es), color: AM.colors.amber, w: 1.6, dash: [5, 3], label: 'cos²γ 律（劈裂 ' + t.split.toFixed(2) + '）', row: 1 }
      ], { x0: 0, x1: 90, xlabel: '两中心 p 轴与键轴夹 γ：定律只属于矩阵元，不属于基态能' });
      /* 下左：σ–π 劈裂 vs α_p */
      const w3 = (W - 46) / 2, q1 = { l: 46, r: w3 + 8, t: Ht + 10, b: 22, keep: true }, q2 = { l: 46 + w3, r: 8, t: Ht + 10, b: 22, keep: true };
      AM.plot(ctx, W, H, q1, [
        { x: t.als, y: t.sp1, color: AM.colors.purple, w: 2, label: 'R=' + R.toFixed(2) },
        { x: t.als, y: t.sp2, color: AM.colors.pink, w: 1.6, dash: [4, 3], label: 'R=3.00', row: 1 }
      ], { x0: 0.06, x1: 0.9, y0: 0, xlabel: 'σ–π 劈裂 (kJ/mol) vs α_p：方向感要收缩的 p 才有' });
      /* 下右：变分阶梯收益 */
      const xs = t.lad.map((_, i) => i), ys = t.lad.map(x => x[1] - t.es);
      AM.plot(ctx, W, H, q2, [
        { x: xs, y: ys, color: AM.colors.green, w: 2, label: '相对 2s 的收益 (kJ/mol)' },
        { x: [0, 4], y: [0, 0], color: AM.colors.text, w: 1, dash: [3, 3], label: '2s 基准', row: 1 }
      ], { x0: -0.2, x1: 4.2, xlabel: '阶梯：2s｜+2pσ｜+2pπ｜σ+π｜+2s(α_p)' });
      ctx.fillStyle = AM.colors.cyan; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('+2pπ 与 2s 逐位相同（π 块解耦）', q2.l + 6, q2.t + 34);
      ctx.fillText('弥散 s 比 pσ 更值钱 ⇒ 能量的瓶颈是径向', q2.l + 6, q2.t + 48);
    }
    return { set, step, draw, chart, metrics };
  }
});
