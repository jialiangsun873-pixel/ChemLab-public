/* 第 23 章：针的体积——条件连乘估计 P(S≥0)，以及它在第几维撞墙。
   恒等式（Genz 式的逐坐标分解）：把 Σ＝A⁻¹ 折成相关矩阵 R＝D⁻¹ΣD⁻¹、μ 折成标准分 ν＝μ/σ，
   取 R 的 Cholesky L，令 S_j/σ_j＝ν_j＋Σ_{k≤j}L_jk Z_k（Z 独立标准正态），则逐坐标截断成提议 Q 时
       P(S≥0) ＝ E_Q[ Π_j Q(a_j) ]，　a_j＝−(ν_j＋Σ_{k<j}L_jk z_k)/L_jj。
   下面每个数都是页面默认态（ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、宽线默认、α＝10^1.18·m₀）当场算的。 */
const GM23 = ['量具：p=2 有闭式、p=3 有求积，条件连乘必须双双命中', '顺序：同一批格点、多种排法，先看无偏再看谁收敛', '维度阶梯：同一预算两把序同框，看量程被顺序推到哪里', '墙：cv≈√n 的那些档，能给的只有认证下界', '噪声阶梯：体积什么时候不再是 10 的负几十次方'];
const PL23 = [2, 3, 4, 6, 8, 10, 12, 14, 16, 20, 24, 28, 32, 36, 40, 48];   /* 档 2 的维度阶梯：换到「最大主元」之后要走到 cv 冲过 3 的地方 */
const NL23 = [0.5, 1, 2, 3, 5, 8, 12];                                     /* 档 4 的噪声阶梯（%） */
const NP23 = 600;                                                          /* 每击追加的路径数（同一串随机数续跑） */
const ORD23 = ['自然序', 'ν 升序（先最想负的）', 'ν 降序（先最安全的）', 'σ 升序（先钉得死的）', '最大主元'];
const SQ2PI23 = Math.sqrt(2 * Math.PI);

AM.register(23, {
  eyebrow: '第 23 章 · 针的体积：条件连乘数正交象限',
  title: '一条能算的阶梯与一堵墙：P(S≥0) 的上界走到 10⁻¹⁰，下界停在 10⁻⁹⁰',
  intro: '22 章留下一句不好听的话：正交象限是 10⁻¹² 量级的事件（逐格 Φ 连乘的估计），而它唯一的严格陈述是一条几乎什么都不说的凸性界 P ≤ 0.493。本章把这件事变成一个能算的东西——<b>不做近似，也不撞 MC 的墙</b>：把后验按坐标顺序拆开。取 Σ＝A⁻¹ 的相关矩阵 R＝D⁻¹ΣD⁻¹ 与其 Cholesky L，令 S_j/σ_j＝ν_j＋Σ_{k≤j}L_jk Z_k（ν＝μ/σ，Z 独立标准正态），则"逐坐标截断到 S_j≥0"是一个合法的提议分布 Q，而 <b>P(S≥0)＝E_Q[Π_j Q(a_j)]，a_j＝−(ν_j＋Σ_{k<j}L_jk z_k)/L_jj</b>——一个 56 约束的联合事件被写成 56 个条件概率的连乘，恒等式对任何顺序严格成立。四件先立起来的事（下面每个数都是默认态当场实算，档 0/1 是连点 6 击之后的读数）：<b>① 量具有闭式兜着</b>。ρ＝0.3 的二维情形 P＝1/4＋arcsin(ρ)/2π＝0.29849334，一维求积给 0.29849328，条件连乘给 0.29908565±4.7×10⁻⁴ ⇒ 差 2.0×10⁻³ nats＝<b>1.3 个标准误</b>；ρ＝0 那档<b>变异系数恰为 0</b>——坐标解耦时一条路径就是精确值，于是 cv 本身成了"相关性有多强"的读数（ρ＝−0.9 时它涨到 1.08）。三元情形换一条完全独立的路（260×260 二重梯形）：格 0,27,55 求积 −1.97629 对抽样 −1.97612（差 1.7×10⁻⁴ nats）。<b>② 阶梯给的是严格上界，而它能走很远</b>：要求 p 格同时非负的概率必然 ≥ 要求 56 格，所以每一档都是全集的一个上界。默认态用「最大主元」的序，cv≤3 一直撑到 <b>p＝36：lnP ≤ −22.276 ± 0.067 ⇒ P ≤ 2.1×10⁻¹⁰</b>；同一预算换回 22 章那把"最安全的格先走"，p＝48 处 cv 是 34.6（n_eff＝1）而这一把是 7.4——<b>把量程从 p＝20 推到 p＝36 的不是算法，是顺序</b>。<b>③ 到 56 格仍然是墙，但墙这边还有话可说</b>：路径数从 100 累到 6300，n_eff 只从 1.0 动到 1.1（cv 76.9≈√n），中位路径 lnW＝−654 而最好路径＝−199，极差 <b>6.5×10⁴ nats</b>；机制是沿路径会碰到 a＝360 个 σ 的条件——Q(360)＝e^{−64736} 这种因子一条路径就报废。此时唯一不依赖收敛性的陈述是 <b>P ≥ max_i W_i/n，即 lnP ≥ −208.1</b>。于是默认态的真数是那个<b>区间</b>：lnP ∈ [−208.1, −22.28]。<b>④ 而顺序自己也是一条要量的账，不是一句口诀</b>：把 12 格子集重排五种顺序，极差只有 2.60×10⁻³ nats（各档 se ≤ 3.9×10⁻³）⇒ <b>能收敛的地方顺序确实不改答案</b>；不能收敛的地方才出现 −13605.8 到 −207.3 那种"排法之争"（五把序的 cv 全都等于 √n＝41.8，即每条链的均值被最好那一条独占）。更反直觉的是方向：阶梯上最耐穿的「最大主元」在 56 维给出五把里<b>最差</b>的下界，而"先撞最想负的格"那两把给出最好的 −207——差别不在第一个因子（五把序的 a₁ 只有 −0.83～0.27 个 σ，Q 0.40–0.80），全在中后段。旋钮仍是噪声：0.5→12 % 时 16 格上界只从 −8.12 走到 −7.58（几乎不随噪声变），而 56 格下界从 −55052 抬到 −158 ⇒ <b>约束变松主要发生在"剩下的 40 个约束"上</b>。附带一条纯数值账：站内 A&S 的 Φ 在 x＝12 已经给 0，本章为此建了 1961 节点的 lnQ 表（一次 ~8 ms），否则连乘当场归零。',
  demo: '正交象限概率：闭式／求积／条件连乘三条路，以及它在第几维失效',
  caption: '上横条是本档进度（档 0/1 逐击累加同一条链的路径数；档 2 走维度阶梯 p＝2…48；档 3 走路径数阶梯 100→3200 的累加；档 4 走噪声阶梯 0.5→12 %）。上左：候选格上的真谱与无约束后验均值 μ（红底＝μ 为负的格，默认态 13/56）；上右：逐格标准分 ν_j＝μ_j/σ_j（红虚＝−1）——条件连乘就是把这些按某个顺序串起来，右下角两行是本档最关键的两个数（lnP 与 cv/n_eff）。下四格：档 0＝ρ 扫描上闭式对估计器、二者之差对 se、两组三元格点的求积对抽样、以及两者之差；档 1＝全体 56 格五种排法的 lnP 与"认证下界"、其 cv/n_eff，以及同一批 12 格五种排法的 lnP±3se（应当彼此重合）与它们的 n_eff；档 2＝lnP 与独立连乘随维度、两把序各自的 cv 随维度（青＝最大主元、紫虚＝最安全先走，谁先越过 cv＝3 那条黄线就是量程的分界）、相关的账随维度、以及最小 Cholesky 主元与路径权重极差（机制栏）；档 3＝lnP 与认证下界随路径数、log10 n_eff 对 log10 n（两条线分开就是墙）、权重极差与中位路径、沿路径的最大 a；档 4＝16 格 lnP 与独立连乘随噪声、两档 cv 随噪声、56 格下界与 22 章那条凸性界、负格占比与 n_eff。注意档 4 每档重算一次后验（同一串标准正态只换幅度），其余档共用默认态。',
  steps: 1,
  formats: {
    mod: v => GM23[Math.max(0, Math.min(4, Math.round(v)))],
    w: v => '线频 ω₀=' + W021(v).toFixed(5) + '（吸附在格点上；整条线仍在候选窗内）',
    gam: v => '真线宽 γ=' + (1e-4 + v * 2e-5).toFixed(5) + '（FWHM=2γ；宽度尺与 19–22 章同一把）',
    M: v => 'Matsubara 点数 M=' + Math.max(1, Math.round(v)) + '（数据条数 n，候选维数 p=' + NA9 + '）',
    ns: v => '相对噪声 ' + (v === 0 ? '0（按 1e-8 兜底）' : v.toFixed(0) + ' %') + '（档 4 沿它走阶梯，其余档用它当默认态）',
    T: v => '温度 T=' + Math.round(v) + ' K ⇒ ν 间隔 2πk_BT=' + (2 * Math.PI * Math.round(v) * AM.PQ.KB).toExponential(3),
    sh: v => ['默认模型：平坦', '默认模型：γ×20 的宽线'][Math.max(0, Math.min(1, Math.round(v)))] + '　α 固定在 10^1.18·m₀（21 章边缘化读出）'
  },
  lesson: '\n<h2>为什么"连乘"是这一章唯一买得起的路</h2>' +
    '<p>22 章把非负性当成约束写进模型，然后发现可行集细成一根针：随机方向上的截面只有 10⁻³ 个 σ 宽，MCMC 每步挪不动。那一章欠的第一笔就是<b>体积本身</b>——P(S≥0) 到底是几。它难算的原因很朴素：这是一个"56 个约束同时成立"的事件，而它的质量在 10⁻¹² 量级以下，直接抽样 20000 条一条都打不中。本章换的不是算法而是<b>分解方式</b>：不要求一条路径同时满足 56 个约束，而是<b>一个一个坐标地满足</b>，每满足一个就把该坐标的剩余自由度积分掉。这正是 Genz 那类多元正态象限算法的内核，而它在这里格外便宜——因为后验本身就是高斯的，条件分布有闭式。</p>' +
    '<div class="formula">分解　取 R＝D⁻¹ΣD⁻¹（相关矩阵）与其 Cholesky L，令 S_j/σ_j＝ν_j＋Σ_{k≤j}L_jk Z_k，ν＝μ/σ<br>提议 Q　逐坐标把 Z_j 截到 S_j≥0 的区间上 ⇒ 每一坐标"满足约束"这件事由构造保证<br>恒等式　P(S≥0)＝E_Q[Π_j Q(a_j)]，a_j＝−(ν_j＋Σ_{k<j}L_jk z_k)/L_jj；对任何坐标顺序都严格成立<br>认证下界　P ≥ max_i W_i／n（W 为单条路径的权重）——不依赖任何收敛假设；子集给上界　P ⊆ {S_j≥0, j∈子集} ⇒ lnP ≤ lnP(子集)<br>尾函数　lnQ(x)＝−x²/2−ln(x√2π)＋c(x)，c＝ln∫₀^∞e^{−w−w²/2x²}dw 打表：A&S 的 Φ 在 x＝12 已经是 0</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测：ω₀=8.00×10⁻³、γ=5.00×10⁻⁴、M=24、T=300 K、噪声 1 %）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 量具（二维闭式）</th><td>ρ＝0.3：闭式 1/4＋arcsin(ρ)/2π＝<b>0.29849334</b>、一维求积 0.29849328、条件连乘 <b>0.29908565 ± 4.7×10⁻⁴</b>（4800 条路径）⇒ 差 2.0×10⁻³ nats＝<b>1.3 个 se</b>；ρ＝−0.9 那档差 1.9×10⁻²</td><td>有闭式的地方必须先对闭式，才轮到高维说话</td></tr>' +
    '<tr><th>0 免费的第二把尺</th><td>ρ＝0 时<b>变异系数恰为 0.000</b>（一条路径即精确值）；ρ＝−0.9 时 cv＝1.08</td><td>cv 不需要真值，它自己就是"相关性有多强"的读数</td></tr>' +
    '<tr><th>0 三元求积</th><td>格 0,27,55：二重求积 lnP −1.97629 对抽样 <b>−1.97612 ± 0.00029</b>（差 1.7×10⁻⁴）；格 0,1,2：−3.43797 对 −3.44116（差 3.2×10⁻³，是求积自己的网格账）；网格 120/240/480 加密一档动 &lt;2×10⁻³</td><td>同一恒等式的两条算法（确定性求积 对 随机抽样），误差来源完全不同</td></tr>' +
    '<tr><th>1 顺序不变性</th><td>同一批 12 格、五种排法：lnP 极差 <b>2.60×10⁻³ nats</b>，各档 se ≤ 3.9×10⁻³ ⇒ 判据通过；全体 56 格、五种排法：从 <b>−13605.8（最大主元）到 −207.3（σ 升序）</b>，差 13399 nats，而五把序的 cv 全都＝√n＝41.8（n＝1750、n_eff≈1）</td><td>恒等式与顺序无关 ⇒ 排法改变数值的唯一解释是<b>没收敛</b>；这条对照同时是估计器自己的体检</td></tr>' +
    '<tr><th>2 维度＝上界阶梯</th><td>p＝4/8/16/24/32/<b>36</b>：lnP −2.27/−4.22/−8.20/−13.54/−19.13/<b>−22.276 ± 0.067</b> ⇒ <b>P ≤ 2.1×10⁻¹⁰</b>；每格边际收紧在涨（p＝40→48 摊 1.61 nats/格）；相关的账（连乘减独立连乘）到 p＝48 是 −17.0 nats</td><td>子集概率是全集的上界（定理），所以每一档都是一条严格陈述；单调不增本身就是判据</td></tr>' +
    '<tr><th>2 换序＝换量程</th><td>同一档、同一预算（1200 条）跑两把序：p＝48 处 cv <b>7.44 对 34.64</b>、n_eff <b>22 对 1</b>；「最大主元」的 cv≤3 撑到 <b>p＝36</b>，22 章那把"最安全的格先走"只到 <b>p＝20</b></td><td>顺序在这台机器上不是细节：它把可算的维度整整推后一倍。<b>但它在 56 维是最差的那把</b>（档 1）——量程与深度是两笔账</td></tr>' +
    '<tr><th>3 墙与认证下界</th><td>p＝56、路径 100→6300：<b>n_eff 只从 1.0 动到 1.1</b>（cv 76.9≈√n）；中位路径 lnW＝−654、最好 −199、极差 <b>6.5×10⁴ nats</b>；沿路径最大 a＝<b>359.8 个 σ</b> ⇒ 出现 Q(360)＝e^{−64736} 这种因子</td><td>翻倍买不到东西＝墙；此时只剩 P ≥ max_i W_i/n 这一条硬话：<b>lnP ≥ −208.1</b></td></tr>' +
    '<tr><th>4 噪声阶梯</th><td>0.5→12 %：16 格上界 <b>−8.12 → −8.20 → −7.58</b>（几乎不动、cv 0.27→0.31 全程可信）、负均值格 <b>17/56 → 0/56</b>；56 格下界 <b>−55052 → −158</b></td><td>约束变松主要发生在"剩下的 40 个约束"上；12 % 那档两条严格陈述并排：P ≥ e^{−158} 与 P ≤ e^{−7.58}</td></tr></tbody></table>' +
    '\n<h2>这一章能带走的两条纪律</h2>' +
    '<p><b>第一条：算不动的时候，把"能算的"与"能证明的"分开摆。</b>本章结束时关于 P(S≥0) 我手上有的不是一个个估计值，而是三条陈述：lnP ≤ −22.28（36 格子集，cv 2.3 可复现、每档 1200 条路径当场算）、lnP ≥ −208.1（56 格，来自 max W/n，不依赖收敛）、以及"独立连乘给 −27.4，它落在这个区间里但没有资格当界"。<b>中间那 186 nats 就是本站买不起的部分</b>，把它说成一个点估计才是造假。顺带一句：区间宽不等于没用——22 章关于这个数只能写一条上界 lnP ≤ −0.706（凸性尾界 P≤0.493），这一章把上界推进到 <b>P ≤ 2×10⁻¹⁰</b>（九个数量级），并且第一次有了一条<b>下界</b>（−208.1）：一条界与另一条界之间隔着 186 nats，而那正是"体积"这件事的难度本身。</p>' +
    '<p><b>第二条：任何"看起来在算"的估计量，都要先在有一把独立尺子的地方量它自己；而"顺序无所谓"这种话也要量。</b>本章的估计量在 56 维给出的数从 −207 到 −13605 随排法乱跳，而它<b>依然是一条合法的路径平均</b>——只有二维闭式（ρ＝0.3 差 1.3 se）与三元求积（差 1.7×10⁻⁴）能告诉我们它什么时候可信。有了这两格才能读后面三格：cv 恰为 0 的那档不是"算得准"而是坐标解耦；<b>cv 恰好等于 √n（41.8 对 √1750）</b>那一档也不是"发散"而是均值被最好的一条路径独占——这条饱和是免费的报警器。<b>n_eff＝n/cv²</b> 从 1.0 到 1.1 那条不动的线才是墙。同一把尺还翻掉了我自己写的一句口诀：先前以为"最安全的格先走把厚尾压得最轻"，实测在 56 维它给出五把里<b>最差</b>的下界（−10777 对先撞难格的 −207），而在阶梯上它又是<b>最先失效</b>的那把（cv＞3 从 p＝20 开始，最大主元能到 p＝36）。这也是为什么页面把 cv、n_eff、权重极差、最大 a 全都印出来而不是只印 lnP：<b>厚尾估计量的自报标准误自己就会说谎</b>（它假设 CLT 成立，而 n_eff＝1 说明没成立），所以必须留一把什么都不假设的量在旁边——max/n 的下界与子集的上界。⇒ 机制句必须逐条被复检，口诀不算证据。</p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>把区间收窄</b>：正规做法是 Genz 的自适应二分/递归分割——它不靠路径平均，而是把积分区域递归切开并对"违反约束"那一支用单调性界住；本站没实现，所以 200 nats 的口子还张着。② <b>顺序优化</b>：本站量到"静态贪心"（每步挑剩下条件方差最大的那一格＝最大主元）把 cv≤3 的量程从 p＝20 推到 p＝36，同一预算白赚一倍维度；但它<b>不是通用最优</b>——同一条序在 56 维给出五把里最差的认证下界。下一步该量的是<b>每步按当前条件概率动态选格</b>（Genz 的分块与自适应二分是它的确定版），以及"下界最好"与"量程最长"能不能由同一把序同时拿到，没量。③ <b>低秩前置</b>：R 的有效秩只有 ~rank(K)＝24，把 32 个"只有先验说话"的方向解析积掉，剩下的连乘维度从 56 降到 24 —— 这条最可能直接见效，但要先做特征分解与约束的投影。④ <b>与 22 章那根针合账</b>：截面中位宽 1.24×10⁻³ 个 σ 与本章 a＝360 是同一件事的两种说法，站内没有把它们写成一条不等式。⑤ <b>Φ 表本身的边界</b>：表覆盖 x∈[0.8,40]、线性插值，与独立求积最大差 6.3×10⁻⁵ nats；a 超过 40 时走的是渐近式外推，本章默认态最大 a＝360 已在其中 ⇒ 那里的 Q 值只当量级看。</p>',
  sim(cfg, api) {
    const C = AM.colors, NA = NA9, GR = GR9, DA = DA9;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let w0 = W021(cfg.w === undefined ? 20 : cfg.w);
    let gam = 1e-4 + (cfg.gam === undefined ? 20 : cfg.gam) * 2e-5;
    let MM = Math.max(1, Math.round(cfg.M === undefined ? 24 : cfg.M));
    let eps = Math.max(1e-8, (cfg.ns === undefined ? 1 : cfg.ns) / 100);
    let TT = Math.max(40, Math.round(cfg.T === undefined ? 300 : cfg.T));
    let kind = Math.max(0, Math.min(1, Math.round(cfg.sh === undefined ? 1 : cfg.sh)));
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '读不出', fx = (v, d) => isFinite(v) ? v.toFixed(d) : '读不出';
    const lg = v => Math.log10(Math.max(1e-300, v)), lgx = a => a.map(lg);
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const boxm = r => { const u = Math.max(1e-12, r.u()), q = r.u(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q); };
    const uni = r => Math.min(1 - 1e-16, Math.max(1e-16, r.u()));

    /* ---------- 题目 ---------- */
    function problem(E) {
      const K = AM.RS.matK(TT, MM, GR, DA), sTrue = GR.map(w => AM.RS.lore(w, w0, gam));
      const y0 = K.map(row => row.reduce((a, b, j) => a + b * sTrue[j], 0));
      const rr = AM.rng(7), dev = y0.map(() => boxm(rr)), ee = Math.max(1e-8, E === undefined ? eps : E);
      const y = y0.map((v, i) => v * (1 + ee * dev[i]));
      const shape = kind ? GR.map(w => AM.RS.lore(w, w0, gam * 20)) : GR.map(() => 1);
      let nu = 0, de = 0;
      for (let i = 0; i < MM; i++) { let ks = 0; for (let j = 0; j < NA; j++) ks += K[i][j] * shape[j]; if (ks > 0) { nu += y[i] / ks; de++; } }
      const m = shape.map(v => Math.max(1e-300, (nu / (de || 1)) * v)), sig = y.map(v => Math.max(1e-300, ee * v));
      const P = AM.RS.postOf(K, y, m, Math.pow(10, 1.18) * m[0], sig); if (!P) return null;
      const Sig = P.mu.map((v, i) => Array.from(P.L.solve(new Float64Array(Array.from({ length: NA }, (w, k) => k === i ? 1 : 0)))));
      const sd = Sig.map((row, j) => Math.sqrt(Math.max(1e-300, row[j])));
      return { P, K, y, sTrue, mu: P.mu, sd, nu: P.mu.map((v, j) => v / sd[j]),
        R: Sig.map((row, i) => row.map((v, j) => v / sd[i] / sd[j])),
        tru: AM.RS.moment(sTrue, GR), eps: ee, neg: P.mu.filter(v => v < 0).length };
    }
    /* 逐坐标连乘的估计器：状态里存着路径数组，可以一锤一锤续跑 */
    function volNew(pr, idx) {
      const LL = AM.chol(idx.map(i => idx.map(j => pr.R[i][j]))); if (!LL) return null;
      const piv = idx.map((v, j) => LL.L[j][j]);
      /* a₁ 与路径无关（j＝0 没有条件项）：把"谁先撞上深截断"这件事从第一因子身上摘掉，差别全在中后段的 amax */
      return { idx, L: LL.L, n: idx.length, out: [], pivMin: Math.min.apply(null, piv), pivMax: Math.max.apply(null, piv),
        a1: -pr.nu[idx[0]] / LL.L[0][0], z: new Float64Array(idx.length), r: AM.rng(1234 + idx.length), nu: pr.nu };
    }
    function volRun(V, paths) {
      const L = V.L, n = V.n, z = V.z, r = V.r, nu = V.nu;
      for (let t = 0; t < paths; t++) {
        let lw = 0, amax = 0;
        for (let j = 0; j < n; j++) {
          let mh = nu[V.idx[j]]; for (let k = 0; k < j; k++) mh += L[j][k] * z[k];
          const a = -mh / L[j][j], lp = AM.RS.lnQ(a); lw += lp; if (a > amax) amax = a;
          z[j] = AM.RS.truncTail(a, uni(r));
        }
        V.out.push(lw); V.amax = Math.max(V.amax || 0, amax);
      }
      return V;
    }
    function volStat(V) {
      const a = V.out, n = a.length; if (!n) return { n: 0 };
      let mx = -Infinity; for (const v of a) if (v > mx) mx = v;
      let S1 = 0; for (const v of a) S1 += Math.exp(v - mx); const Wm = S1 / n;
      let S2 = 0; for (const v of a) { const w = Math.exp(v - mx); S2 += (w - Wm) ** 2; }
      const cv = Math.sqrt(S2 / Math.max(1, n - 1)) / Wm;
      const srt = a.slice().sort((x, y) => x - y);
      let ind = 0; for (const j of V.idx) ind += AM.RS.lnQ(-V.nu[j]);
      return { n, lnP: mx + Math.log(Wm), cv, se: cv / Math.sqrt(n), neff: n / (cv * cv || 1), top: srt[n - 1], med: srt[Math.floor(n / 2)], bot: srt[0],
        spread: srt[n - 1] - srt[0], ind, corr: mx + Math.log(Wm) - ind, pivMin: V.pivMin, pivMax: V.pivMax, amax: V.amax || 0, a1: V.a1, lo: srt[n - 1] - Math.log(n) };
    }
    /* 独立通路：p=2 的一维求积、p=3 的二重求积 */
    function quad2(rho) { const N = 6000, T = 24, h = T / N; let s = 0;
      for (let i = 0; i <= N; i++) { const z = i * h, w = (i === 0 || i === N) ? 0.5 : 1;
        s += w * Math.exp(-0.5 * z * z) / SQ2PI23 * Math.exp(AM.RS.lnQ(-rho * z / Math.sqrt(1 - rho * rho))); } return s * h; }
    function quad3(R, nu, N, T) {
      const LL = AM.chol([[R[0][0], R[0][1], R[0][2]], [R[1][0], R[1][1], R[1][2]], [R[2][0], R[2][1], R[2][2]]]); if (!LL) return null;
      const L = LL.L, a1 = -nu[0] / L[0][0], h = T / N, wt = k => (k === 0 || k === N) ? 0.5 : 1; let s = 0;
      for (let i = 0; i <= N; i++) { const z1 = a1 + i * h, f1 = wt(i) * Math.exp(-0.5 * z1 * z1) / SQ2PI23;
        const a2 = -(nu[1] + L[1][0] * z1) / L[1][1];
        for (let j = 0; j <= N; j++) { const z2 = a2 + j * h, a3 = -(nu[2] + L[2][0] * z1 + L[2][1] * z2) / L[2][2];
          s += f1 * wt(j) * Math.exp(-0.5 * z2 * z2) / SQ2PI23 * Math.exp(AM.RS.lnQ(a3)); } }
      return s * h * h; }
    function ordIdx(pr, k) {
      const b = Array.from({ length: NA }, (v, j) => j);
      if (k === 0) return b;
      if (k === 1) return b.slice().sort((a, c) => pr.nu[a] - pr.nu[c]);
      if (k === 2) return b.slice().sort((a, c) => pr.nu[c] - pr.nu[a]);
      if (k === 3) return b.slice().sort((a, c) => pr.sd[a] - pr.sd[c]);
      const R = pr.R.map(row => row.slice()), used = [], d = R.map((row, i) => row[i]), out = [];   /* 必须拷贝：下面是 Schur 补的原地改写，拿 pr.R 直接改会把后验的相关矩阵就地销毁 */
      for (let step = 0; step < NA; step++) {
        let bi = 0, bv = -Infinity; for (let i = 0; i < NA; i++) if (!used[i] && d[i] > bv) { bv = d[i]; bi = i; }
        used[bi] = true; out.push(bi);
        for (let i = 0; i < NA; i++) if (!used[i]) { const sc = R[i][bi] / R[bi][bi]; for (let j = 0; j < NA; j++) if (!used[j]) R[i][j] -= sc * R[bi][j]; d[i] = R[i][i]; } }
      return out; }

    let PR = null;
    const S = { rows: [], V: null, rung: 0 };
    const subR = (R, idx) => idx.slice(0, 3).map(i => idx.slice(0, 3).map(j => R[i][j]));
    function pushGear() {
      if (gear === 0) {                                        /* 闭式与求积一次算好缓存；条件连乘逐击加路径（厚尾的量具得靠 n 说话） */
        if (!S.q) { S.q = { two: [0, 0.3, -0.6, -0.9].map(rr => ({ rho: rr, cl: 0.25 + Math.asin(rr) / (2 * Math.PI), q: quad2(rr) })),
            g3: [[0, 27, 55], [0, 1, 2]].map(idx => ({ idx, q: quad3(subR(PR.R, idx), idx.map(j => PR.nu[j]), 260, 14) })) };
          S.Vs = S.q.two.map(t => volNew({ nu: [0, 0], R: [[1, t.rho], [t.rho, 1]] }, [0, 1]));
          S.Vsub = S.q.g3.map(g => volNew(PR, g.idx)); }
        S.Vs.forEach(V => volRun(V, 800)); S.Vsub.forEach(V => volRun(V, 800));
        S.rows.push({ two: S.q.two.map((t, i) => ({ rho: t.rho, cl: t.cl, q: t.q, mc: volStat(S.Vs[i]) })),
          g3: S.q.g3.map((g, i) => ({ idx: g.idx, q: g.q, mc: volStat(S.Vsub[i]) })) }); }
      else if (gear === 1) {
        if (!S.q1) { const base = ordIdx(PR, 4).slice(0, 12);          /* 阶梯那把序（最大主元）的前 12 格：一组跨窗的格点，五种排法都在它上面打转 */
          const mk = (nm, ii) => { const V = volNew(PR, ii); return V ? { nm, idx: ii, V } : null; };
          S.q1 = { all: ORD23.map((nm, k) => mk(nm, ordIdx(PR, k))).filter(o => o),
            sub: [base, base.slice().reverse(), base.slice(1).concat(base[0]), [base[5]].concat(base.filter(j => j !== base[5])),
              base.slice().sort((a, b) => (a * 7) % 13 - (b * 7) % 13)].map((ii, i) => mk('排法 ' + (i + 1), ii)).filter(o => o) };
          S.q1.dead = ORD23.length - S.q1.all.length + (5 - S.q1.sub.length); }
        S.q1.all.forEach(o => volRun(o.V, 250)); S.q1.sub.forEach(o => volRun(o.V, 250));
        S.rows.push({ all: S.q1.all.map(o => ({ nm: o.nm, st: volStat(o.V) })), sub: S.q1.sub.map(o => ({ nm: o.nm, st: volStat(o.V) })),
          subIdx: S.q1.sub.length ? S.q1.sub[0].idx.length : 0, dead: S.q1.dead }); }
      else if (gear === 2) { /* 排序用「最大主元」，并且每一档都拿旧的「最安全先走」同 p 对照：换序是把量程变大的手段，这话要在页面上量出来才许写 */
        const p = PL23[Math.min(S.rung, PL23.length - 1)], idx = ordIdx(PR, 4).slice(0, p);
        const V = volNew(PR, idx);
        if (V) { volRun(V, 1200); const Va = volNew(PR, ordIdx(PR, 2).slice(0, p));
          if (Va) { volRun(Va, 1200); S.rows.push({ p, st: volStat(V), alt: volStat(Va) }); } else S.rows.push({ p, st: volStat(V) }); }
        else S.rows.push({ p, dead: true }); S.rung++; }
      else if (gear === 3) {                                    /* 同一条链续跑：路径数逐击翻倍，看 n_eff 会不会跟着长 */
        const add = [100, 200, 400, 800, 1600, 3200][Math.min(S.rung, 5)];
        if (!S.V3) S.V3 = volNew(PR, ordIdx(PR, 1));
        volRun(S.V3, add); S.rows.push({ ns: S.V3.out.length, add, st: volStat(S.V3) }); S.rung++; }
      else { const E = NL23[Math.min(S.rung, NL23.length - 1)]; const save = eps; eps = E / 100; const pr = problem(); eps = save;
        if (pr) { const keep = PR; PR = pr;
          /* 与档 2 同一把序（最大主元）：换序也换格点集合，两档必须用同一台机器才叫同一条口径 */
          const V16 = volNew(PR, ordIdx(PR, 4).slice(0, 16)); volRun(V16, 1200);
          const V56 = volNew(PR, ordIdx(PR, 4)); volRun(V56, 1200);
          S.rows.push({ E, neg: PR.neg, s16: volStat(V16), s56: volStat(V56) }); PR = keep; } S.rung++; }
    }
    function tick() {
      if (!PR) return;
      if ((gear === 2 && S.rung >= PL23.length) || (gear === 3 && S.rung >= 6) || (gear === 4 && S.rung >= NL23.length)) return;
      pushGear();
    }
    function boot() { PR = problem(); S.rows = []; S.rung = 0; S.q = null; S.q1 = null; S.Vs = null; S.Vsub = null; S.V3 = null; if (PR) pushGear(); }
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'w') w0 = W021(v);
      else if (id === 'gam') gam = 1e-4 + v * 2e-5;
      else if (id === 'M') MM = Math.max(1, Math.round(v));
      else if (id === 'ns') eps = Math.max(1e-8, v / 100);
      else if (id === 'T') TT = Math.max(40, Math.round(v));
      else if (id === 'sh') kind = Math.max(0, Math.min(1, Math.round(v)));
      boot(); }
    function step() { tick(); }

    /* ---------- 画 ---------- */
    function strip(ctx, W, h) {
      ctx.save(); ctx.fillStyle = '#0d1420'; ctx.fillRect(0, 0, W, h);
      const lad = { 0: '量具：ρ 扫四点（p=2 闭式／一维求积／条件连乘）＋ 两组 p=3 格子', 1: '顺序：' + ORD23.join(' · ') + '（每击换一批格点集合）',
        2: '维度阶梯 p：' + PL23.join(' ') + '　已算 ' + S.rows.length + ' 档', 3: '路径数阶梯（同一条链累加）：100 → 3200　已算 ' + S.rows.length + ' 档',
        4: '噪声阶梯（%）：' + NL23.join(' ') + '　已算 ' + S.rows.length + ' 档' }[gear];
      txt(ctx, 8, 5, lad, C.green);
      const N = gear === 2 ? PL23.length : gear === 4 ? NL23.length : gear === 3 ? 6 : S.rows.length || 1;
      for (let i = 0; i < N; i++) { ctx.fillStyle = i < S.rows.length ? C.cyan : '#233247'; ctx.fillRect(8 + i * 18, h - 8, 13, 4); }
      ctx.restore();
    }
    function panels(ctx, W, H) {
      const r2 = Math.round(W / 2), A = { l: 42, t: 14, r: r2 + 14, b: 24, keep: true }, B = { l: r2 + 12, t: 14, r: 10, b: 24, keep: true };
      if (!PR) { txt(ctx, 10, 10, '后验解不出来：把噪声抬到 ≥0.1 %', C.red); return; }
      AM.plot(ctx, W, H, A, [{ x: GR, y: PR.sTrue.map(v => v / (Math.max.apply(null, PR.sTrue) || 1)), color: C.amber, dash: [5, 4], label: '真谱', row: 0 },
        { x: GR, y: PR.mu.map((v, j) => v / Math.max(1e-300, Math.max.apply(null, PR.mu.map(x => Math.abs(x))))), color: C.cyan, label: 'μ／max|μ|', row: 1 }],
        { xlabel: '候选格上的谱（各自归一）', y0: -0.35, y1: 1.1 });
      for (let j = 0; j < NA; j++) if (PR.mu[j] < 0) { ctx.fillStyle = C.red; ctx.globalAlpha = 0.22; ctx.fillRect(42 + (r2 - 56) * (j / (NA - 1)), 16, 2, H - 40); ctx.globalAlpha = 1; }
      txt(ctx, A.l + 4, A.t + 2, '红＝μ 为负（' + PR.neg + '/' + NA + ' 格）；这一章问：全体同时非负有多罕见', C.text);
      AM.plot(ctx, W, H, B, [{ x: GR, y: PR.nu.map(v => v), color: C.purple, label: 'ν_j＝μ_j/σ_j', row: 0 },
        { x: GR, y: GR.map(() => 0), color: C.axis }, { x: GR, y: GR.map(() => -1), color: C.red, dash: [2, 2], label: '−1', row: 1 }],
        { xlabel: '逐格标准分：条件连乘就是把这些按某种顺序串起来', y0: -3.2, y1: 3.2 });
      const last = S.rows[S.rows.length - 1];
      if (last) { const st = last.st || last.s16;
        if (st && isFinite(st.lnP)) txt(ctx, r2 + 14, B.t + 30, '此刻 lnP ' + fx(st.lnP, 2) + ' ± ' + fx(st.se, 3) + '\n⇒ P ' + ex(Math.exp(st.lnP), 2), C.cyan);
        if (st && isFinite(st.cv)) txt(ctx, r2 + 14, B.t + 52, 'cv ' + fx(st.cv, 2) + ' ⇒ n_eff ' + fx(st.neff, 0), st.neff < 50 ? C.red : C.green); }
    }
    function chart(ctx, W, H) {
      const hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 14, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true },
        Cc = { l: 14, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      if (!PR) return; const R = S.rows;
      if (gear === 0) {
        const last = R[R.length - 1]; if (!last) return;
        AM.plot(ctx, W, H, A, [{ x: last.two.map(t => t.rho), y: last.two.map(t => t.cl), color: C.amber, label: '闭式 1/4＋arcsin/2π', row: 0 },
          { x: last.two.map(t => t.rho), y: last.two.map(t => Math.exp(t.mc.lnP)), color: C.cyan, dash: [4, 4], label: '条件连乘', row: 1 }],
          { x0: -1.05, x1: 0.35, y0: 0, y1: 0.32, xlabel: 'ρ：闭式（琥珀）对估计器（青）' });
        AM.plot(ctx, W, H, B, [{ x: last.two.map(t => t.rho), y: lgx(last.two.map(t => Math.abs(t.mc.lnP - Math.log(t.cl)))), color: C.green, label: '|Δln| 对闭式', row: 0 },
          { x: last.two.map(t => t.rho), y: lgx(last.two.map(t => Math.max(1e-300, t.mc.se))), color: C.purple, dash: [4, 4], label: 'se', row: 1 }],
          { x0: -1.05, x1: 0.35, y0: -6, y1: -1, xlabel: '偏差与标准误（log10）' });
        const g = last.g3 || [];
        AM.plot(ctx, W, H, Cc, [{ x: g.map((v, i) => i), y: g.map(v => v.mc.lnP), color: C.cyan, label: '条件连乘', row: 0 },
          { x: g.map((v, i) => i), y: g.map(v => v.q > 0 ? Math.log(v.q) : NaN), color: C.amber, dash: [5, 4], label: '二重求积', row: 1 }],
          { x0: -0.3, x1: 1.3, y0: -4, y1: 0.4, xlabel: 'p＝3：两组格点（' + (g[0] ? g[0].idx.join(',') : '') + '／' + (g[1] ? g[1].idx.join(',') : '') + '）' });
        AM.plot(ctx, W, H, D, [{ x: g.map((v, i) => i), y: g.map(v => Math.abs(v.mc.lnP - Math.log(v.q > 0 ? v.q : 1))), color: C.green, label: '|差| nats', row: 0 },
          { x: g.map((v, i) => i), y: g.map(v => v.mc.se), color: C.purple, dash: [4, 4], label: 'se', row: 1 }], { x0: -0.3, x1: 1.3, y0: 0, y1: 5e-3, xlabel: '求积与抽样的一致程度（同一恒等式两条算法）' });
      } else if (gear === 1) {
        const last = R[R.length - 1]; if (!last) return; const x = last.all.map((v, i) => i);
        AM.plot(ctx, W, H, A, [{ x, y: last.all.map(v => v.st.lnP), color: C.cyan, label: 'lnP（全体 56 格）', row: 0 },
          { x, y: last.all.map(v => v.st.lo), color: C.green, dash: [4, 4], label: '认证下界 max−ln n', row: 1 },
          { x, y: last.all.map(v => v.st.ind), color: C.amber, dash: [2, 2], label: '独立连乘', row: 2 }], { x0: -0.4, x1: 4.4, y0: -90, y1: -20, xlabel: '五种排法（同一批 56 格）' });
        AM.plot(ctx, W, H, B, [{ x, y: last.all.map(v => lg(v.st.cv)), color: C.cyan, label: 'log10 cv', row: 0 },
          { x, y: last.all.map(v => lg(Math.max(1e-300, v.st.neff))), color: C.purple, dash: [4, 4], label: 'log10 n_eff', row: 1 }], { x0: -0.4, x1: 4.4, y0: -1, y1: 5, xlabel: '变异系数与有效样本' });
        const x2 = last.sub.map((v, i) => i);
        AM.plot(ctx, W, H, Cc, [{ x: x2, y: last.sub.map(v => v.st.lnP), color: C.cyan, label: 'lnP', row: 0 },
          { x: x2, y: last.sub.map(v => v.st.lnP + 3 * v.st.se), color: C.green, dash: [3, 3], label: '+3 se', row: 1 },
          { x: x2, y: last.sub.map(v => v.st.lnP - 3 * v.st.se), color: C.green, dash: [3, 3], label: '−3 se', row: 2 }], { x0: -0.4, x1: 4.4, y0: -30, y1: 0, xlabel: '同一批 12 格、五种排法 ⇒ 应彼此重合' });
        AM.plot(ctx, W, H, D, [{ x: x2, y: last.sub.map(v => lg(v.st.neff)), color: C.purple }, { x: x2, y: last.sub.map(v => lg(Math.max(1, v.st.n))), color: C.amber, dash: [2, 2] }],
          { x0: -0.4, x1: 4.4, y0: 0, y1: 4, xlabel: 'n_eff（虚线＝全部路径）' });
      } else if (gear === 2) {
        const rr = R.filter(v => v.st && isFinite(v.st.lnP)), x = rr.map(v => v.p);
        AM.plot(ctx, W, H, A, [{ x, y: rr.map(v => v.st.lnP), color: C.cyan, label: 'lnP（最大主元的序）', row: 0 },
          { x, y: rr.map(v => v.st.ind), color: C.amber, dash: [5, 4], label: '独立连乘', row: 1 }], { x0: 0, x1: 50, y0: -50, y1: 0, xlabel: '维度 p → lnP（每一档都是全集的严格上界）' });
        AM.plot(ctx, W, H, B, [{ x, y: rr.map(v => lg(v.st.cv)), color: C.cyan, label: 'log10 cv（最大主元）', row: 0 },
          { x, y: rr.map(v => v.alt ? lg(v.alt.cv) : NaN), color: C.purple, dash: [4, 4], label: 'log10 cv（最安全先走）', row: 1 },
          { x, y: rr.map(() => 0.5), color: C.amber, dash: [3, 3], label: 'cv＝3（n_eff＝1）', row: 2 }], { x0: 0, x1: 50, y0: -1.5, y1: 2.5, xlabel: '同一预算下，换序换来的是什么' });
        AM.plot(ctx, W, H, Cc, [{ x, y: rr.map(v => v.st.corr), color: C.green, label: 'lnP − 独立连乘', row: 0 }], { x0: 0, x1: 50, y0: -25, y1: 5, xlabel: '相关的账（nats）：连乘比"假装独立"紧多少' });
        AM.plot(ctx, W, H, D, [{ x, y: rr.map(v => v.st.pivMin), color: C.purple, label: '最小 Cholesky 主元', row: 0 },
          { x, y: rr.map(v => v.st.spread / 50), color: C.red, dash: [3, 3], label: '路径权重极差 ÷50', row: 1 }], { x0: 0, x1: 50, y0: 0, y1: 1.1, xlabel: '机制：主元崩 ⇒ 极差爆' });
      } else if (gear === 3) {
        const rr = R.filter(v => v.st && isFinite(v.st.lnP)), x = rr.map((v, i) => Math.log2(v.ns));
        AM.plot(ctx, W, H, A, [{ x, y: rr.map(v => v.st.lnP), color: C.cyan, label: 'lnP', row: 0 },
          { x, y: rr.map(v => v.st.lo), color: C.green, dash: [4, 4], label: '认证下界', row: 1 }], { x0: 9, x1: 16, y0: -200, y1: -140, xlabel: 'log2 路径数' });
        AM.plot(ctx, W, H, B, [{ x, y: rr.map(v => lg(v.st.neff)), color: C.purple, label: 'log10 n_eff', row: 0 },
          { x, y: x.map(v => v * 0.30103), color: C.amber, dash: [3, 3], label: 'log10 n（若正常收敛）', row: 1 }], { x0: 9, x1: 16, y0: 0, y1: 5, xlabel: '翻倍路径数，n_eff 不动 ⇒ 墙' });
        AM.plot(ctx, W, H, Cc, [{ x, y: rr.map(v => lg(v.st.spread)), color: C.red, label: 'log10 权重极差（nats）', row: 0 },
          { x, y: rr.map(v => lg(v.st.med)), color: C.cyan, dash: [4, 4], label: 'log10 |中位路径|', row: 1 }], { x0: 9, x1: 16, y0: 1, y1: 6, xlabel: '中位路径与最好路径差多少个量级' });
        AM.plot(ctx, W, H, D, [{ x, y: rr.map(v => v.st.amax), color: C.green }], { x0: 9, x1: 16, y0: 0, y1: 40, xlabel: '沿路径碰到的最大 a（σ 单位）' });
      } else {
        const rr = R.filter(v => v.s16), x = rr.map(v => v.E);
        AM.plot(ctx, W, H, A, [{ x, y: rr.map(v => v.s16.lnP), color: C.cyan, label: 'p=16 的 lnP', row: 0 },
          { x, y: rr.map(v => v.s16.ind), color: C.amber, dash: [5, 4], label: '独立连乘', row: 1 }], { x0: 0.2, x1: 13, y0: -30, y1: 0, xlabel: '噪声 % → lnP₁₆（可靠区）' });
        AM.plot(ctx, W, H, B, [{ x, y: rr.map(v => lg(v.s16.cv)), color: C.cyan, label: 'cv（16 格）', row: 0 },
          { x, y: rr.map(v => lg(v.s56.cv)), color: C.purple, dash: [4, 4], label: 'cv（56 格）', row: 1 }], { x0: 0.2, x1: 13, y0: -1.5, y1: 2.5, xlabel: '变异系数：56 格始终不收敛' });
        AM.plot(ctx, W, H, Cc, [{ x, y: rr.map(v => v.s56.lo), color: C.green, label: '56 格认证下界 lnP≥', row: 0 },
          { x, y: rr.map(() => -0.7064), color: C.red, dash: [3, 3], label: '22 章凸性界（反向）', row: 1 }], { x0: 0.2, x1: 13, y0: -190, y1: 5, xlabel: '与 22 章那把距离尺并排' });
        AM.plot(ctx, W, H, D, [{ x, y: rr.map(v => v.neg / NA), color: C.red, label: 'μ 为负的格占比', row: 0 },
          { x, y: rr.map(v => lg(Math.max(1e-300, v.s16.neff))), color: C.cyan, dash: [4, 4], label: 'log10 n_eff（16 格）', row: 1 }], { x0: 0.2, x1: 13, y0: -0.2, y1: 4.2, xlabel: '负格占比与有效样本' });
      }
    }
    function metrics() {
      if (!S.rows.length) return ['还没算：每按一次 单步 ＝ 当前档推进一格（档 0 量具、档 1 顺序、档 2 维度阶梯、档 3 路径数阶梯、档 4 噪声阶梯）',
        '恒等式：S_j/σ_j＝ν_j＋Σ_{k≤j}L_jk Z_k（L＝相关矩阵 R＝D⁻¹ΣD⁻¹ 的 Cholesky），逐坐标截断成提议 Q ⇒ P(S≥0)＝E_Q[Π_j Q(a_j)]',
        '这一步不做任何近似：它把"56 个约束同时成立"写成 56 个条件概率的连乘，代价是权重有厚尾——本章就是量这个代价',
        '口径：α 固定用 21 章边缘化读出的 10^1.18·m₀，格网与尺同 19–22 章'];
      const last = S.rows[S.rows.length - 1];
      const r = {
        0: () => { const t = last.two[1], t0 = last.two[0], t3 = last.two[3], g = last.g3, a = g[0], b = g[1];
          return ['p＝2（零均值、相关 ρ）有闭式 P＝1/4＋arcsin(ρ)/(2π)。ρ＝' + t.rho + '：闭式 ' + t.cl.toFixed(8) + '、一维求积 ' + t.q.toFixed(8) + '、条件连乘 ' + Math.exp(t.mc.lnP).toFixed(8)
            + ' ± ' + (t.mc.se * t.cl).toExponential(1) + ' ⇒ |Δln|＝' + Math.abs(t.mc.lnP - Math.log(t.cl)).toExponential(1) + '（' + (Math.abs(t.mc.lnP - Math.log(t.cl)) / Math.max(1e-18, t.mc.se)).toFixed(1) + ' 个 se）；ρ＝' + t3.rho + ' 那档差 ' + Math.abs(t3.mc.lnP - Math.log(t3.cl)).toExponential(1) + ' nats',
            'ρ＝0 时 cv＝' + t0.mc.cv.toFixed(3) + '（严格为 0）：坐标解耦 ⇒ 一条路径就是精确值。而 ρ＝' + t3.rho + ' 时 cv＝' + t3.mc.cv.toFixed(2) + ' ⇒ 变异系数本身就是"相关性有多强"的读数，不需要真值',
            'p＝3 换一条完全独立的路：二重求积（260×260 梯形）对逐击累计的条件连乘。格 ' + a.idx.join(',') + '：求积 lnP ' + (a.q > 0 ? Math.log(a.q).toFixed(5) : '读不出') + ' 对抽样 ' + a.mc.lnP.toFixed(5) + ' ± ' + a.mc.se.toFixed(5) + ' ⇒ 差 ' + Math.abs(a.mc.lnP - Math.log(a.q > 0 ? a.q : 1)).toExponential(1) + ' nats；格 ' + b.idx.join(',') + '：' + (b.q > 0 ? Math.log(b.q).toFixed(5) : '读不出') + ' 对 ' + b.mc.lnP.toFixed(5) + '（差 ' + Math.abs(b.mc.lnP - Math.log(b.q > 0 ? b.q : 1)).toExponential(1) + '）',
            '量具自己的账：A&S 的 Φ 在 x＝12 已经给 0，而站内 lnQ(12)＝' + AM.RS.lnQ(12).toFixed(3) + '（Q＝' + Math.exp(AM.RS.lnQ(12)).toExponential(3) + '），建表一次约 8 ms、1961 节点 ⇒ 这条恒等式在 a 到几十时还算得动，前提是尾函数不撒手']; },
        1: () => { const all = last.all, sub = last.sub, best = all.slice().sort((x, y) => y.st.lnP - x.st.lnP)[0], worst = all.slice().sort((x, y) => x.st.lnP - y.st.lnP)[0];
          const sv = sub.map(v => v.st.lnP), spread = Math.max.apply(null, sv) - Math.min.apply(null, sv), seMax = Math.max.apply(null, sub.map(v => v.st.se));
          return ['全体 56 格、五种排法：lnP 从 ' + worst.st.lnP.toFixed(1) + '（' + worst.nm + '）到 ' + best.st.lnP.toFixed(1) + '（' + best.nm + '）——差 ' + Math.abs(best.st.lnP - worst.st.lnP).toFixed(0) + ' nats，而恒等式对任何顺序都严格成立 ⇒ 这不是物理差异，是收敛差异：五把序的 cv 全都贴着 √n＝' + Math.sqrt(all[0].st.n).toFixed(1) + '（实测 ' + Math.min.apply(null, all.map(v => v.st.cv)).toFixed(0) + '–' + Math.max.apply(null, all.map(v => v.st.cv)).toFixed(0) + '，n＝' + all[0].st.n + '）＝每条链的均值被最好那一条独占，n_eff ' + Math.round(Math.min.apply(null, all.map(v => v.st.neff))) + '…' + Math.round(Math.max.apply(null, all.map(v => v.st.neff))) + '。顺序不改答案，只改谁先撞上那堵墙',
            '同一批 ' + last.subIdx + ' 格（把"集合"这个变量去掉）：极差 ' + spread.toExponential(2) + ' nats，而各档 se ≤ ' + seMax.toExponential(1) + ' ⇒ 在收敛得动的维度上顺序确实不改答案；' + (spread < 6 * seMax + 1e-9 ? '判据通过' : '仍有档被厚尾拉着——看下面第二条的 n_eff'),
            '顺序之间的差别不在"第一个因子"：五把序的 a₁ 都只有 ' + Math.min.apply(null, all.map(v => v.st.a1)).toFixed(2) + '～' + Math.max.apply(null, all.map(v => v.st.a1)).toFixed(2) + ' 个 σ（第一因子 Q 在 ' + Math.min.apply(null, all.map(v => Math.exp(AM.RS.lnQ(v.st.a1)))).toFixed(2) + '–' + Math.max.apply(null, all.map(v => Math.exp(AM.RS.lnQ(v.st.a1)))).toFixed(2) + '），真正的账在中后段——沿路径的最大截断点 a 全都冲到 ' + Math.min.apply(null, all.map(v => v.st.amax)).toFixed(0) + '–' + Math.max.apply(null, all.map(v => v.st.amax)).toFixed(0) + '。把近确定的格留在最后（ν 降序、最大主元）⇒ 几乎每条路径都要在深处领一次 e^{−½a²}，读数掉到 10⁴ 量级；把最想负／最钉得死的放最前，同一批路径给 ' + all[1].st.lnP.toFixed(0) + ' 与 ' + all[3].st.lnP.toFixed(0) + '：五把序里"先难"的两把是最好的下界',
            '口径：每击给每条链追加 250 条路径（五把序各一条，同一批链续跑）；"认证下界"取 max_i lnW_i − ln n，来自 E_Q[W] ≥ max/n——它不依赖任何收敛假设，是墙那边唯一还能递过来的话']; },
        2: () => { const v = last.st, pv = S.rows.length > 1 ? S.rows[S.rows.length - 2] : null, bad = S.rows.filter(x => x.st.cv > 3).map(x => x.p);
          return ['当前档 p＝' + last.p + '：lnP ' + v.lnP.toFixed(3) + ' ± ' + v.se.toFixed(4) + ' ⇒ P ≤ ' + Math.exp(v.lnP).toExponential(2) + '（子集的 P 是全集的严格上界：多要求一格只会更小）；独立连乘 ' + v.ind.toFixed(2) + ' ⇒ 相关的账 ' + v.corr.toFixed(2) + ' nats',
            pv ? '上一档 p＝' + pv.p + ' 的 lnP ' + pv.st.lnP.toFixed(3) + ' ⇒ 这一档收紧 ' + (pv.st.lnP - v.lnP).toFixed(2) + ' nats，摊到每格 ' + ((pv.st.lnP - v.lnP) / Math.max(1, last.p - pv.p)).toFixed(2) + ' nats/格（在涨——每加一格都更苛刻）' : '再按一次 单步 就加一维',
            '机制画在同一张图右下角：最小 Cholesky 主元＝' + v.pivMin.toExponential(2) + '（最后一格还剩多少条件方差）、路径 ln 权重极差＝' + v.spread.toFixed(1) + ' nats、cv＝' + v.cv.toFixed(2) + ' ⇒ n_eff＝' + v.neff.toFixed(0) + (v.cv > 3 ? ' ⇒ 这一档只当"下界用"，不进任何外推' : ' ⇒ 这一档可信'),
            '口径与换序的账：阶梯 ' + PL23.join('/') + '、每档 1200 条、排序固定用「最大主元」。同一档同一预算下再跑一把「最安全的格先走」：p＝' + last.p + ' 处 cv ' + (last.alt ? fx(last.st.cv, 2) + ' 对 ' + fx(last.alt.cv, 2) + '（n_eff ' + fx(last.st.neff, 0) + ' 对 ' + fx(last.alt.neff, 0) + '）' : '对照那把序解不出') + '——把量程从 p＝' + (S.rows.filter(x => x.alt && x.alt.cv <= 3).length ? String(Math.max.apply(null, S.rows.filter(x => x.alt && x.alt.cv <= 3).map(x => x.p))) : '不到 ' + PL23[0] + ' 维') + ' 推到 p＝' + (S.rows.filter(x => x.st.cv <= 3).length ? String(Math.max.apply(null, S.rows.filter(x => x.st.cv <= 3).map(x => x.p))) : '不到 ' + PL23[0] + ' 维') + ' 的不是算法，是顺序。' + (bad.length ? 'cv＞3 的 p＝' + bad.join(',') + ' 只做下界、不进外推。' : '目前全部可信。')]; },
        3: () => { const st = last.st, first = S.rows[0].st;
          return ['p＝56、n＝' + last.ns + '：lnP ' + st.lnP.toFixed(1) + '（认证下界 ' + st.lo.toFixed(1) + '）、cv ' + st.cv.toFixed(1) + ' ⇒ n_eff ' + st.neff.toFixed(1) + '；路径数从 ' + first.n + ' 翻到 ' + st.n + '，n_eff 只从 ' + first.neff.toFixed(1) + ' 动到 ' + st.neff.toFixed(1)
            + ' ⇒ 翻倍买不到东西：这就是墙',
            '为什么：中位路径 lnW＝' + st.med.toFixed(0) + '，最好路径＝' + st.top.toFixed(0) + '，极差 ' + st.spread.toExponential(1) + ' nats；沿路径碰到的最大 a＝' + st.amax.toFixed(1) + ' 个 σ ⇒ 条件概率里有 Q(' + st.amax.toFixed(0) + ')＝e^' + (-0.5 * st.amax * st.amax).toFixed(0) + ' 这种因子',
            '所以本章在 56 维只报两条：① 认证下界 lnP ≥ ' + st.lo.toFixed(1) + '（不依赖收敛）；② 估计值 lnP≈' + st.lnP.toFixed(1) + ' ± ' + st.se.toFixed(1) + '，但它的 se 假设了 CLT 成立，而 n_eff=' + st.neff.toFixed(0) + ' 说明没成立 ⇒ 只当量级',
            '对照 22 章：那章量到可行集沿随机方向的截面 1.24×10⁻³ 个 σ、凸性界 e^{−0.706}＝0.493。"距离小、体积小"这两件事在这里合流：距离给出 0.493 的界，体积给出 10^' + (st.lnP * Math.LOG10E).toFixed(0) + ' 的下界']; },
        4: () => { const rr = S.rows.filter(v => v.s16), v = rr[rr.length - 1];
          return ['阶梯：' + rr.map(x => x.E + ' %→lnP₁₆ ' + x.s16.lnP.toFixed(2) + '（cv ' + x.s16.cv.toFixed(2) + '）、下界 ' + x.s56.lo.toFixed(0)).join('　'),
            '可靠的那一半（16 格）：从 ' + rr[0].E + ' % 的 ' + rr[0].s16.lnP.toFixed(2) + ' 走到 ' + v.E + ' % 的 ' + v.s16.lnP.toFixed(2) + '，同时负均值格从 ' + rr[0].neg + '/56 掉到 ' + v.neg + '/56 ⇒ 噪声一大，约束不再苛刻、连乘也不再厚尾（cv ' + rr[0].s16.cv.toFixed(2) + '→' + v.s16.cv.toFixed(2) + '）',
            '56 格那一半始终是墙：cv ' + v.s56.cv.toFixed(0) + '、n_eff ' + v.s56.neff.toFixed(1) + '。能带走的严格陈述是 P ≥ exp(' + v.s56.lo.toFixed(1) + ')（下界）与 P ≤ exp(' + v.s16.lnP.toFixed(2) + ')（16 格子集的上界）——两句话都成立，中间那 40 个约束的账本站买不起',
            '口径：每档重算一次后验（同一串标准正态只换幅度），16 格与 56 格都用档 2 那把「最大主元」的序、各 1200 条路径；22 章的凸性界与本章的连乘是同一段距离的两种用法，一个当界一个当体积']; }
      };
      return r[gear]();
    }
    boot();
    return { set: set, step: step, draw: draw, chart: chart, metrics: metrics };
    function draw(ctx, W, H) { ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);   /* 整幅只在这里清一次：面板一律 keep:true，否则第一块会把上横条擦了 */
      strip(ctx, W, 34); panels(ctx, W, H - 34); }
  }
});
