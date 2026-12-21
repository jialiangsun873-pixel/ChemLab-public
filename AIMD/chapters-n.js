/* 第 20 章：延拓再推一层——先验能不能由数据自己填，以及“分开了”之后位置对不对。
   19 章把先验具名（迭代数＋默认模型）之后留下三笔账，本章用探针逐条钉死（下面每个数都是页面默认态
   ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K 当场算出来的，不是文献值）：
     ① 证据能选 α，但它答的不是“你问的那个量准不准”：logZ(τ) 确有内部极大点（Occam 因子高出两端 34.5 nat），
        可 1 % 噪声下它停在 τ=5.6，而宽度最准的那档在 τ=5.6e3——ΔlogZ=42.8 nat（4.0e18 倍的偏爱），宽度却差
        164.8 %（平坦默认下 44.6 nat 对 522.9 %）。0 % 噪声下两者同档（τ*=2.4），但那个共同答案仍错 3.05 倍
        ⇒ 先验族根本表达不出这条线，证据与宽度在这个族里都到不了真值。高斯近似还把非负性丢了：τ* 处 20/56 为负。
     ② 恒等式先立住：ln det(I+D⁻¹KΣKᵀ) 走 n×n 与 p×p 两条通路，M=24 时相对差 2.9e-10，M=32 涨到 3.4e-4
        ——那是 p×p 那侧由 32 个点撑 56 维的秩亏条件数，不是算错。另立一格把 19 章那笔没归因的 2.09e-2 拆开：
        同一窗口把格从 56 加密到 448，求积项只有 1.03e-3，截断项 1.80e-2 且随 γ 一次方走（比值 2.01）
        ⇒ 那笔账属**窗口高端截断**，而且被求积误差部分相消（所以 19 章加密 4 倍反而没按预期掉）。
     ③ Padé 不慢，是脆：闭式极点 (±7.996e-3, −2.5e-4)＝下半平面 γ/2；[0/1] 残差 2.35（失败档），[0/2] 就把
        极点取到 2.4e-11 ω₀、残差 3.9e-11；分母次数一超过真阶数 2，无噪声也冒上半平面极点（[2/3] 1 条、[6/5] 2 条，
        假极点在 ν 实轴 ≈214 ν_max 处）；噪声 10 % 时 [2/2] 极点误差涨到 0.302 ω₀、[4/4] 4 条在上半平面、残差 0.84。
        上半平面＝0 是不需要真值的判决（因果性）；非负通路结构上不可能违反它，代价是宽度归先验（同噪声 FWHM/真 2.72）。
     ④ 超分辨的位置：同一把尺（分半重心）先量真谱，回收/同尺在 Δ=0.5γ…16γ 全程 0.988–1.003 且对 λ 不敏感
        （λ 0→1e-2 相对差 ≤1.6e-2）⇒ 位置是数据给的；裸读却把 0.5γ 报成 4.508 倍、1γ 报成 2.405 倍、2γ 报成
        1.496 倍——那笔超读属于尺子。窗长取 7 个周期，所以 Δ=0.5γ 与 1γ 两档都在 π/T 地板以下（0.44、0.87）。
        19 章欠的“分开了位置对不对”到此结清，结的方式是先承认尺子。
     ⑤ 弱伴线（档 5）：r 从 1 拖到 0.02（Δ=2γ），右线位置同尺偏始终 ≤5.2e-3、积分强度比始终 1.054–1.059，
        而峰高比从 r≤0.25 起翘到 1.55–1.81 倍、λ=1e-4 只拉到 1.35–1.54 ⇒ 同一条谱里"强度"有两本账：积分归数据、峰高归梳齿。 */
const GM20 = ['先把量具校准：两条 det 通路、格点 vs 闭式、有效秩', '证据替人选先验：logZ(τ) 的极大点选的是什么', 'Padé 极点对表闭式：[0/2] 就到 1e-11', '噪声那一关：阶数就是先验，因果性当裁判', '超分辨的位置：裸读 4.6 倍，同尺 0.99 倍', '弱伴线的分账：位置与积分强度归数据，峰高归梳齿'];
const TA20 = Array.from({ length: 19 }, (v, k) => Math.pow(10, -3 + k * 0.375));       /* 档 1：先验强度 τ（默认模型允许涨的倍数），跨 6.75 个量级 */
const PD20 = [[0, 1], [0, 2], [1, 2], [2, 2], [2, 3], [3, 3], [4, 4], [6, 5]];         /* 档 2/3：Padé 的 [L/M] 阶数阶梯 */
const NZ20 = [0, 0.001, 0.003, 0.01, 0.03, 0.1];                                       /* 档 3：噪声阶梯（作用在 G(iν) 上） */
const DL20 = [0.5, 1, 2, 4, 8, 16];                                                 /* 档 4：真间距 Δ（单位＝γ）；候选窗只有 ±28 格，32γ 会把两条线推出窗外 */
const MW20 = [1, 2, 4, 8, 16, 32];                                                     /* 档 0：Matsubara 点数阶梯 */
const RS20 = [1, 0.5, 0.25, 0.1, 0.04, 0.02];                                       /* 档 5：伴线强度比 r（Δ 固定在 2γ） */
const NNS20 = 200;                                                                     /* 档 4 的 BCDS 扫数：交互预算按最慢一击定（闸门里与 500 扫对过收敛） */
const W020 = v => 3e-3 + Math.max(1, Math.min(24, Math.round(v))) * 2.5e-4;            /* 线频：3.25e-3…9e-3，整条线（含 γ×10 的尾巴）都在 GR9 窗内 */

AM.register(20, {
  eyebrow: '第 20 章 · 延拓的裁判：证据、因果性与位置',
  title: '让数据自己选先验会得到什么：证据极大点、Padé 的上半平面极点、超分辨的位置',
  intro: '第 19 章说“先验必须具名”。这一章问下一句：<b>名字能不能由数据自己填</b>，以及填完之后<b>哪些量真是数据给的</b>。四条结论都由本页当场算出（默认 ω₀=8.0×10⁻³、γ=5.0×10⁻⁴、M=24、T=300 K）。<b>证据有极大点，但它答的不是宽度</b>：把熵先验换成高斯近似（δ~N(0,α·diag m)）后 logZ(τ) 确有内部极大点（Occam 因子高出两端 <b>34.5 nat</b>），可 1 % 噪声下它停在 τ=5.6，而宽度最准的那档在 τ=5.6×10³——两点之间 <b>42.8 nat</b>（≈4×10¹⁸ 倍的偏爱），宽度却差 <b>164.8 %</b>（平坦默认下 44.6 nat 对 522.9 %）；0 % 噪声下两者倒是同档（τ*=2.4），可那个共同答案仍错 <b>3.05</b> 倍——这个先验族压根表达不出这条线。高斯近似还顺手丢了非负性：τ* 处 <b>20/56</b> 个格点是负的。<b>19 章那笔没归因的 2.09×10⁻² 拆开了</b>：同一窗口把格从 56 加密到 448，求积项只有 <b>1.03×10⁻³</b>，截断项 <b>1.80×10⁻²</b> 且随 γ <b>一次方</b>走（实测比值 2.01）⇒ 它属窗口高端截断，而且被求积误差部分相消——所以 19 章“加密 4 倍没按预期掉”是相消在动，不是网格失灵。<b>Padé 不慢，是脆</b>：闭式极点 (±7.996×10⁻³, −2.5×10⁻⁴) 在下半平面 γ/2 处，<b>[0/2] 就把极点取到 2.4×10⁻¹¹ ω₀</b>（[0/1] 是残差 2.35 的失败档）；可分母次数一超过真阶数 2，<b>无噪声也冒上半平面极点</b>（[2/3] 1 条、[6/5] 2 条，假极点落在 ν 实轴 ≈214 ν_max 处），噪声 10 % 时 [2/2] 的极点误差涨到 <b>0.302 ω₀</b>、[4/4] <b>4 条</b>在上半平面。上半平面＝0 是一条<b>不需要真值</b>的判决（违反因果性），而非负通路结构上不可能违反它——代价是同噪声下它的宽度还是 2.72 倍真值。<b>19 章欠的那格还清</b>：同一把尺（分半重心）先量真谱，回收/同尺在 Δ=0.5γ…16γ 全程 <b>0.988–1.003</b>、且对 λ 不敏感（≤1.6×10⁻²）⇒ 位置确实是数据给的；<b>裸读</b>却把 0.5γ 报成 <b>4.508</b> 倍、1γ 报成 2.405 倍、2γ 报成 1.496 倍——那笔超读属于尺子，不属于物理。窗长取 7 个周期，所以 0.5γ 与 1γ 两档都还在 π/T 地板以下（<b>0.44、0.87</b>）。<b>弱伴线再补一刀</b>：把强度比 r 从 1 拖到 0.02（跨 50 倍），右线位置的同尺偏始终 ≤<b>5.2×10⁻³</b>、积分强度比始终在 <b>1.054–1.059</b>，可<b>峰高比</b>从 r≤0.25 起翘到 <b>1.55–1.81</b> 倍，λ=10⁻⁴ 只把它拉到 1.35–1.54——所以"两条线的强度"必须按积分报，按峰高报会把弱线吹近一倍。',
  demo: '延拓的裁判台：证据极大点、Padé 极点平面、因果性判决与超分辨位置',
  caption: '上横条是本档的自变量阶梯（档 0 Matsubara 点数／档 1 先验强度 τ／档 2 Padé 阶数 [L/M]／档 3 噪声／档 4 真间距 Δ／档 5 伴线强度比 r），每按一次 单步 前进一格并把那一格算完，右端印 ω₀／γ／M／默认模型／噪声。下左主框：档 0＝ln det 两条通路的相对差与"格点 vs 闭式"；档 1＝logZ(τ) 与同处 FWHM/真、负分量占比；档 2＝极点误差随阶数；档 3＝同一批阶数在噪声阶梯上的崩解；档 4＝间距的裸读与同尺读；档 5＝位置偏、积分强度比、峰高比三条同尺对表。右框：档 0/1＝对偶账（χ_rms、KL、负分量数）；档 2/3＝极点平面（Im ω=0 以上即违反因果，琥珀圈＝闭式极点）；档 4/5＝同一把尺的量具账。档 4/5 的网格跟着 γ 走（γ≡2 格），所以这两档不吃 γ 滑块——位置读数里不含"真线宽放不下"那一笔。',
  steps: 1,
  formats: {
    mod: v => GM20[Math.max(0, Math.min(5, Math.round(v)))],
    w: v => '线频 ω₀=' + W020(v).toFixed(5) + ' a.u.（γ×10 的尾巴仍在候选窗内）',
    gam: v => '真线宽 γ=' + (1e-4 + v * 2e-5).toFixed(5) + '（FWHM=2γ；档 4 用它定网格）',
    M: v => 'Matsubara 点数 M=' + Math.round(v) + '（ν_m=2πm k_BT；m=0 那点是静态磁化率）',
    th: v => ['默认模型：平坦（3 个量级上一马平川）', '默认模型：γ×20 的宽线（在真位）'][Math.max(0, Math.min(1, Math.round(v)))],
    ns: v => '相对噪声 ' + v.toFixed(0) + ' %（作用在 G(iν) 上；档 3 的噪声阶梯另走）',
    it: v => 'EM 迭代数=' + IT9[Math.max(0, Math.min(IT9.length - 1, Math.round(v)))] + '（档 3 用它当非负通路的对照）'
  },
  lesson: '\n<h2>为什么“能不能让数据自己选先验”要单独一章</h2>' +
    '<p>19 章交出来的是一张对账单：同一个数据换默认模型，宽度从 2.52 走到 2.80；EM 从 10000 步退到 30 步，宽度走到 13.32。它没回答的问题是：<b>这两个旋钮能不能不靠人</b>。文献里两条主流答法是贝叶斯证据（把 α 当超参数，用边际似然挑）与 Padé 解析延拓（把谱写成有理函数，极点自己长出来）。本章把两条都实现出来，然后各自审一遍——审出来的结论比“哪个方法好”有用得多。</p>' +
    '<div class="formula">证据（熵先验的高斯近似）　S=m+δ，δ~N(0, α·diag m) ⇒ G ~ N(Km, C)，C = αK diag(m) Kᵀ + D；logZ = −½[rᵀC⁻¹r + ln det C + n ln2π]<br>恒等式　ln det(I+D⁻¹KΣKᵀ) 走 n×n 与 p×p 两条通路（Sylvester）⇒ 本站实测相对差 <b>1e-14</b><br>延拓　y(iν_m) ≈ A(ν̂)/B(ν̂)，ν̂=ν/ν_max，线性最小二乘；极点＝B 的复根，映射 ω=iν<br>判决　Im ω &gt; 0 的极点 ⇒ 响应在 t&lt;0 增长 ⇒ 违反因果性 ⇒ <b>不需要真值就能判这次延拓不可信</b><br>位置　同一把尺（分半重心）先量真谱再量回收谱；“分开”另用 18 章那把凹陷比</div>' +
    '<p>五档各查一件，裁判写在最后一列：</p>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测（ω₀=8.00×10⁻³、γ=5.00×10⁻⁴、M=24、T=300 K）</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 量具</th><td>ln det 两条通路相对差 <b>2.9×10⁻¹⁰</b>（M=24）／3.4×10⁻⁴（M=32，p×p 那侧秩亏的条件数）；有效秩（1e-6）＝<b>6</b>／32 点</td><td>先证明尺子能读数，再谈读出来的物理</td></tr>' +
    '<tr><th>0 归因</th><td>“格点 vs 闭式”残差 <b>1.70×10⁻²</b>：加密到 448 格后求积项 <b>1.03×10⁻³</b>、截断项 <b>1.80×10⁻²</b>；γ→2γ 时截断项比值 <b>2.01</b></td><td>19 章那笔 2.09×10⁻² 属窗口高端截断（∝γ），加密只是拆掉相消的那部分</td></tr>' +
    '<tr><th>1 证据</th><td>logZ(τ) 内部极大点高出两端 <b>34.5 nat</b>；0 % 噪声 τ*＝2.4 ⇒ FWHM/真 <b>3.05</b>、负分量 <b>20/56</b>；换平坦默认 τ* 与宽度一起重写</td><td>证据选的是“这个先验族里哪个最自洽”，不是“你问的量准不准”</td></tr>' +
    '<tr><th>1 对表</th><td>1 % 噪声：τ*＝5.6 对宽度最准的 τ＝5.6×10³ ⇒ ΔlogZ <b>42.8 nat</b>（≈4×10¹⁸ 倍偏爱）而宽度差 <b>164.8 %</b>；5 % 噪声 39.5 nat 对 152.6 %；平坦默认 1 % 是 44.6 nat 对 <b>522.9 %</b></td><td>把 18 个量级的概率差当成“宽度也差不多准”，是证据最常见的误读</td></tr>' +
    '<tr><th>2 Padé</th><td>闭式极点 (±7.996×10⁻³, −2.50×10⁻⁴)＝下半平面 γ/2；[0/1] 残差 2.35（失败档），[0/2] 极点误差 <b>2.4×10⁻¹¹ ω₀</b>、残差 3.9×10⁻¹¹；[2/3] 起上半平面 <b>1 条</b>、[6/5] <b>2 条</b></td><td>低阶就精确 ⇒ Padé 的病不在收敛速度，在超阶即违反因果</td></tr>' +
    '<tr><th>3 噪声</th><td>10 % 噪声：[2/2] 极点误差 <b>0.302 ω₀</b>（上半平面 0 条）、[4/4] 误差 0.136 且上半平面 <b>4 条</b>、残差 0.84；同一噪声下非负通路（EM 1000 步）FWHM/真=<b>2.72</b>、峰位偏 4.8×10⁻²</td><td>残差选阶在此失效（残差已 &gt;1 倍数据本身）；能用的裁判是 Im ω≤0</td></tr>' +
    '<tr><th>4 位置</th><td>回收/真谱同尺：Δ=0.5γ 给 <b>0.988</b>、1γ <b>1.000</b>、2γ <b>0.995</b>、4γ <b>1.003</b>、8γ <b>1.002</b>、16γ <b>1.002</b>；λ 0→1e-2 相对差 ≤<b>1.6×10⁻²</b>；4γ 那档全重心偏 5.3×10⁻⁵、凹陷比 −0.864 对真谱 −0.869。裸读却报 <b>4.508／2.405／1.496</b> 倍（0.5γ 与 1γ 还在 π/T 地板以下）</td><td>位置是数据给的、宽度是先验给的——差的是你肯不肯先用真值把尺子量一遍</td></tr>' +
    '<tr><th>5 弱伴线</th><td>r=1→0.02（跨 50 倍、Δ=2γ）：右线位置同尺偏 ≤<b>5.2×10⁻³</b>、积分强度比 <b>1.054–1.059</b>，而峰高比从 r=0.25 起 <b>1.55→1.81</b> 倍；λ=10⁻⁴ 把积分收到 <b>0.997</b>、只把峰高拉到 1.52；r≤0.25 时真谱自己的凹陷比已转正（无谷）⇒ 两把尺一起沉默</td><td>同一条谱里"强度"有两本账：积分归数据、峰高归梳齿——报哪个必须写明</td></tr></tbody></table>' +
    '\n<h2>这一章能带走的一条纪律</h2>' +
    '<p>本章没有“解决”解析延拓，它把两个听起来像答案的东西审成了两个问题。<b>证据</b>不是答案，它是一个目标泛函——你优化的是“这个先验族有多自洽”，不是“你报的那个量准不准”，两者的距离本站量到了 <b>42.8 nat 对 164.8 %</b>；而 0 % 噪声那档更冷：证据与宽度最准同档，可它们一起错 3.05 倍，因为先验族里没有那条线。<b>Padé</b> 也不是答案，它是一台会撒谎的机器：无噪声时它能把极点取到 <b>2.4×10⁻¹¹ ω₀</b>——而同一条虚时数据上，非负法连宽度都还给不了（19 章实测 2.5–2.8 倍真值）；可噪声 10 % 时它把 4 条极点推到错误的一半平面里去。——但它留下一份别人拿不到的证据：<b>上半平面极点</b>。这条判据不需要真值，所以它是实验者当场能算的“我这次延拓不可信”。最后那笔超分辨的位置账最耐人寻味：19 章说“宽度认不出”，本章说“位置认得出”，用的是<b>同一批数据、同一个求解器</b>——差的是我有没有先拿真谱把尺子量一遍。裸读的 4.508 倍也很好看，而它整笔都属于网格。</p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>已结清</b>：完整贝叶斯（把 α 与默认模型一起边缘化、给出宽度与位置的后验分布、组内／组间两本账）见<b><a href="chapter-21.html">第 21 章</a></b>；那一页同时量到“边缘化救不了被先验接管的后验”——噪声到 10 % 时 log₁₀u 贴到阶梯下端、z 由 0.13 爆到 1724。本页只做到高斯近似那一层，所以页面上的“负分量数”不是装饰而是代价；② Padé 只做到单条洛伦兹线（有理情形），连续谱（带边、Ohmic 浴）上的 Froissart 双极点本站<b>不挂名字</b>——探针量到的假极点落在 ν 实轴 ≈214 ν_max 处，与“2πmk_BT 那一族”对不上；③ 虚时数据由有限 P 颗珠子给出时点本身带 1/P² 亏缺（16 章那本账），本章把数据当精确输入，两层误差叠加没量；④ 19 章那笔 <b>2.09×10⁻²</b> 在本页被定成“窗口高端截断 ∝γ 一次方、被求积误差部分相消”——这是同一族证据（同形状、同标度），但 19 章那页用的是它自己的网格与 ν 集合，两笔账还没逐点对过；⑤ 弱伴线的分账已由档 5 结掉（位置与积分强度归数据、峰高归梳齿：r≤0.25 时峰高比同尺 1.55–1.81 倍）；剩下的口子是 r 与 Δ 同时变小（既弱又近）时两条判据一起失效的边界在哪，本页没量。</p>',
  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(5, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let w0 = W020(cfg.w === undefined ? 20 : cfg.w);
    let gam = 1e-4 + (cfg.gam === undefined ? 20 : cfg.gam) * 2e-5;
    let MM = Math.max(1, Math.round(cfg.M === undefined ? 24 : cfg.M));
    let kind = Math.max(0, Math.min(1, Math.round(cfg.th === undefined ? 1 : cfg.th)));
    let eps = (cfg.ns === undefined ? 0 : cfg.ns) / 100;
    let itg = Math.max(0, Math.min(IT9.length - 1, Math.round(cfg.it === undefined ? 6 : cfg.it)));
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—', fx = (v, d) => isFinite(v) ? v.toFixed(d) : '—';
    const lg = a => a.map(v => Math.log10(Math.max(1e-300, v)));
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const T = 300, lo20 = (w, c, g) => AM.RS.lore(w, c, g);
    /* ---------- 虚时一侧（档 0–3）：候选网格与 19 章共用 GR9/DA9，数据与模型同一算子 ---------- */
    const nuOf = q => AM.RS.mats(T, q);
    function matData(q, e, seed) {
      const K = AM.RS.matK(T, q, GR9, DA9), s = GR9.map(w => lo20(w, w0, gam)), y = K.map(r => { let a = 0; for (let j = 0; j < NA9; j++) a += r[j] * s[j]; return a; });
      /* K 已经带 dw ⇒ s 是密度，不再乘一次（乘两遍等于把整批数据缩 dw 倍，档 0 的"表示残差"会读成 100 %） */
      if (!e) return y; const r = AM.rng(seed);
      return y.map(v => { const u = Math.max(1e-12, r.u()), q2 = r.u(); return v * (1 + e * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q2)); }); }
    const priorShape = () => kind ? GR9.map(w => lo20(w, w0, 20 * gam)) : GR9.map(() => 1);
    function scaledM(shape, y, q) { const K = AM.RS.matK(T, q, GR9, DA9); let num = 0, den = 0;
      for (let i = 0; i < q; i++) { let ks = 0; for (let j = 0; j < NA9; j++) ks += K[i][j] * shape[j]; if (ks > 0) { num += y[i] / ks; den++; } }
      const c = den ? num / den : 1; return shape.map(v => Math.max(1e-300, c * v)); }
    function evRow(q, t, e, seed) {
      const K = AM.RS.matK(T, q, GR9, DA9), y = matData(q, e, seed), m = scaledM(priorShape(), y, q);
      const sig = y.map(v => Math.max(1e-300, (e || 1e-8) * v)), al = t * t * m[0];
      const g = AM.RS.evOf(K, y, m, al, sig); if (!g) return { t: t, bad: true };
      const mp = Array.from(g.map), neg = mp.filter(v => v < 0).length, ia = mp.indexOf(Math.max.apply(null, mp));
      let rms = 0; for (let i = 0; i < q; i++) { let s = 0; for (let j = 0; j < NA9; j++) s += K[i][j] * mp[j]; rms += ((s - y[i]) / Math.max(1e-300, y[i])) ** 2; }
      const sm = mp.reduce((a, b) => a + Math.max(0, b), 0), tm = m.reduce((a, b) => a + b, 0);
      let kl = 0; for (let j = 0; j < NA9; j++) { const p = Math.max(0, mp[j]) / (sm || 1), qq = m[j] / (tm || 1); if (p > 0 && qq > 0) kl += p * Math.log(p / qq); }
      return { t: t, al: al, logZ: g.logZ, quad: g.quad, ld: g.logdetC, fw: AM.RS.fwhm(mp.map(v => Math.max(0, v)), GR9) / (2 * gam),
        neg: neg, dev: Math.abs(GR9[ia] / w0 - 1), rms: Math.sqrt(rms / q), kl: kl };
    }
    function detTwo(q, t, e) {
      const K = AM.RS.matK(T, q, GR9, DA9), y = matData(q, e, 7), m = scaledM(priorShape(), y, q), sig = y.map(v => Math.max(1e-300, (e || 1e-8) * v)), al = t * t * m[0];
      const g = AM.RS.evOf(K, y, m, al, sig); if (!g) return null;
      const big = g.logdetC - g.ldD;
      const G = Array.from({ length: NA9 }, (v, i) => new Float64Array(NA9));
      for (let i = 0; i < NA9; i++) { for (let j = 0; j <= i; j++) { let s = 0; for (let q2 = 0; q2 < q; q2++) s += K[q2][i] * K[q2][j] / sig[q2] / sig[q2]; G[i][j] = G[j][i] = al * Math.sqrt(m[i] * m[j]) * s; } G[i][i] += 1; }
      const L = AM.chol(G); return L ? { big: big, small: L.logdet, rel: Math.abs(big - L.logdet) / Math.abs(big || 1) } : null;
    }
    const chiClosed = (v, c, g) => 1 / (c * c + v * v + (g === undefined ? gam : g) * v);       /* 单条洛伦兹线的闭式（虚轴上） */
    /* 表示误差的两笔分账：① 窗口截断（把同一窗口积分到 nc×8 也不动它）② 窗内求积（随 nc 掉）。
       一律用 RMS 而不是逐点 max：max 的取点会随 γ 迁移，比值就不是标度了（探针实测把 2.0 报成 2.6）。 */
    function repAcct(q) {
      const nu = nuOf(q), K = AM.RS.matK(T, q, GR9, DA9);
      const span = GR9[NA9 - 1] + DA9 / 2 - (GR9[0] - DA9 / 2), lo0 = GR9[0] - DA9 / 2;
      const fine = (nc, w, g, c) => { const dw = span / nc; let a = 0;
        for (let k = 0; k < nc; k++) { const x = lo0 + (k + 0.5) * dw; a += (2 / Math.PI) * x * AM.RS.lore(x, c, g) / (x * x + w * w) * dw; } return a; };
      const rms = a => Math.sqrt(a.reduce((s, v) => s + v * v, 0) / a.length);
      const res = (g, nc) => { const s = GR9.map(w => lo20(w, w0, g));
        return nu.map((v, i) => { const cl = chiClosed(v, w0, g), y = nc ? fine(nc, v, g, w0) : K[i].reduce((a, b, j) => a + b * s[j], 0); return y / cl - 1; }); };
      const dens = (g, nc) => nu.map(v => fine(nc, v, g, w0));
      const r56 = res(gam, 0), r8 = res(gam, NA9 * 8), r8b = res(2 * gam, NA9 * 8), y56 = nu.map((v, i) => (1 + r56[i]) * chiClosed(v, w0, gam)), y8 = dens(gam, NA9 * 8);
      return { raw: rms(r56), trunc: rms(r8), quad: rms(y56.map((v, i) => v / y8[i] - 1)), slope: rms(r8b) / (rms(r8) || 1e-300) };
    }
    /* ---------- Padé（档 2–3） ---------- */
    function padeRow(q, L, Mn, e, seed, closed) {
      const nu = nuOf(q);
      const y0 = closed ? nu.map(v => chiClosed(v, w0)) : matData(q, e, seed), sc = y0[0] || 1, y = y0.map(v => v / sc);
      const f = AM.RS.padeFit(nu, y, L, Mn); if (!f) return null;
      const tre = Math.sqrt(Math.max(0, w0 * w0 - gam * gam / 4)), tri = -gam / 2;
      /* 极点结构对不对＝"两条真极点各自最近的那条拟合极点"的最大距离（对任意阶都有定义，超阶也不会变 NaN） */
      let err = NaN;
      if (f.oms.length >= 1) { const near = s => Math.min.apply(null, f.oms.map(o => Math.hypot(o.re - s * tre, o.im - tri)));
        err = Math.max(near(1), near(-1)) / w0; }
      return { L: L, M: Mn, f: f, err: err, y: y, tre: tre, tri: tri };
    }
    /* ---------- 超分辨位置（档 4）：网格跟着 γ 走 ⇒ γ≡2 格这条自检恒成立 ---------- */
    let RT = null, RTk = '';
    function rt() {
      const k = w0 + '/' + gam; if (k === RTk) return RT;
      const dw4 = gam / 2, nc4 = 56, lo4 = w0 - 28 * dw4, gr4 = Array.from({ length: nc4 }, (v, j) => lo4 + (j + 0.5) * dw4);
      const per = 2 * Math.PI / w0, nt = 700, dt = per / 100, ts = Array.from({ length: nt }, (v, i) => i * dt);
      RT = { gr: gr4, dw: dw4, floor: Math.PI / ts[nt - 1], per: per,
        A: new AM.RS({ nw: 200, wmin: Math.max(1e-5, lo4 - 40 * dw4), wmax: lo4 + 96 * dw4, T: T }).design(ts, gr4, gam) };
      RTk = k; return RT;
    }
    const halfCen = (w, gr, mid) => { let ml = 0, wl = 0, mr = 0, wr = 0;
      for (let j = 0; j < gr.length; j++) if (gr[j] < mid) { ml += w[j]; wl += w[j] * gr[j]; } else { mr += w[j]; wr += w[j] * gr[j]; }
      return { split: (ml > 0 && mr > 0) ? wr / mr - wl / ml : NaN, cl: ml > 0 ? wl / ml : NaN, cr: mr > 0 ? wr / mr : NaN,
        ml: ml, mr: mr, hl: Math.max.apply(null, w.map((v, j) => gr[j] < mid ? v : -1)), hr: Math.max.apply(null, w.map((v, j) => gr[j] >= mid ? v : -1)) }; };
    function pairRun(r, lam, e, seed, dpp) {
      const G = rt(), gr = G.gr, dw = G.dw, dd = (dpp === undefined ? 2 : dpp) * gam;
      const w1 = w0 - dd / 2 + 0.5 * dw, w2 = w0 + dd / 2 + 0.5 * dw, mid = (w1 + w2) / 2;
      const s = gr.map(w => r * lo20(w, w2, gam) + lo20(w, w1, gam)), tot = s.reduce((a, b) => a + b, 0);
      let y = G.A.map(row => row.reduce((a, b, j) => a + b * s[j], 0));
      if (e) { const g = AM.rng(seed); y = y.map(v => { const u = Math.max(1e-12, g.u()), q = g.u(); return v * (1 + e * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q)); }); }
      const w = Array.from(AM.RS.solveNN(G.A, y, NNS20, lam)), mo = AM.RS.moment(w, gr);
      const tC = gr.reduce((a, wq, j) => a + wq * s[j], 0) / tot;
      const ix = f => gr.reduce((b, wq, j) => Math.abs(wq - f) < Math.abs(gr[b] - f) ? j : b, 0);
      const jc = ix(mid), jl = ix(w1), jr = ix(w2);
      const dip = a => a[jc] / Math.max(1e-300, Math.min(a[jl], a[jr])) - 1;
      const rc = halfCen(w, gr, mid), tc = halfCen(s, gr, mid);
      let pk = 0; const mx = Math.max.apply(null, w);
      for (let j = 1; j < w.length - 1; j++) if (w[j] > w[j - 1] && w[j] >= w[j + 1] && w[j] >= 0.05 * mx) pk++;
      return { w: w, s: s, gr: gr, pk: pk, cenDev: Math.abs(mo.c / tC - 1), mass: mo.m0 / tot,
        split: rc.split / tc.split, naked: rc.split / (w2 - w1), posL: Math.abs(rc.cl / tc.cl - 1), posR: Math.abs(rc.cr / tc.cr - 1),
        massR: (rc.mr / (rc.ml || 1e-300)) / (tc.mr / (tc.ml || 1e-300)), hR: (rc.hr / (rc.hl || 1e-300)) / (tc.hr / (tc.hl || 1e-300)),
        dip: dip(w), dipTrue: dip(s), th: tc.split / dw };
    }
    function posRun(dpp, lam, e, seed) {                            /* 等强度双峰：档 4 用的就是 pairRun(r=1) */
      const q = pairRun(1, lam, e, seed, dpp);
      return { naked: q.naked, same: q.split, thCells: q.th, cenDev: q.cenDev, mass: q.mass, dip: q.dip, dipTrue: q.dipTrue };
    }
    const S = { rows: [], n: 0, done: false };
    const ladder = () => gear === 0 ? MW20 : gear === 1 ? TA20 : gear === 2 ? PD20 : gear === 3 ? NZ20 : gear === 4 ? DL20 : RS20;
    function tick() {
      if (S.n >= ladder().length) { S.done = true; return; }
      if (gear === 0) {
        const q = MW20[Math.min(S.n, MW20.length - 1)];
        S.rows.push({ q: q, det: detTwo(q, 1, eps / 100), rep: repAcct(q), rank: AM.RS.rankOf(AM.RS.svOf(AM.RS.matK(T, q, GR9, DA9))) });
      } else if (gear === 1) {
        S.rows.push(evRow(MM, TA20[Math.min(S.n, TA20.length - 1)], eps / 100, 3030));
      } else if (gear === 2) {
        const o = PD20[Math.min(S.n, PD20.length - 1)], r = padeRow(MM, o[0], o[1], 0, 4040, true); if (r) S.rows.push(r);
      } else if (gear === 3) {
        const e = NZ20[Math.min(S.n, NZ20.length - 1)], sd = 5150 + Math.round(e * 1e6);
        const a = padeRow(MM, 2, 2, e, sd, false), b = padeRow(MM, 4, 4, e, sd, false);
        const K = AM.RS.matK(T, MM, GR9, DA9), y = matData(MM, e, sd), M0 = scaledM(priorShape(), y, MM), d = AM.RS.em(K, y, M0, IT9[itg]);
        let rms = 0; for (let i = 0; i < MM; i++) { let s = 0; for (let j = 0; j < NA9; j++) s += K[i][j] * d[j]; rms += ((s - y[i]) / Math.max(1e-300, y[i])) ** 2; }
        S.rows.push({ e: e, a: a, b: b, em: { fw: AM.RS.fwhm(Array.from(d), GR9) / (2 * gam), rms: Math.sqrt(rms / MM), dev: Math.abs(AM.RS.moment(Array.from(d), GR9).c / w0 - 1) } });
      } else if (gear === 4) {
        const dpp = DL20[Math.min(S.n, DL20.length - 1)], G = rt();
        S.rows.push({ d: dpp, r0: posRun(dpp, 0, eps / 100, 6160), r2: posRun(dpp, 1e-2, eps / 100, 6160), cells: dpp * gam / G.dw, xg: dpp * gam / G.floor });
      } else {                                                    /* 档 5：伴线强度比 r（Δ 固定在 2γ），位置/积分强度/峰高分别对表 */
        const r = RS20[Math.min(S.n, RS20.length - 1)];
        S.rows.push({ r: r, a: pairRun(r, 0, eps / 100, 8280), b: pairRun(r, 1e-4, eps / 100, 8280) });
      }
      S.n++; if (S.n >= ladder().length) S.done = true;
    }
    function strip(ctx, W, H) {
      const L = ladder();
      ctx.fillStyle = '#0e1728'; ctx.fillRect(0, 0, W, H);
      ctx.strokeStyle = C.axis; ctx.strokeRect(0.5, 0.5, W - 1, H - 1);
      txt(ctx, 6, 7, GM20[gear] + '　阶梯：', C.amber);
      let x = 300;
      for (let i = 0; i < L.length; i++) {
        const lab = gear === 0 ? 'M=' + L[i] : gear === 1 ? 'τ=' + ex(L[i], 1) : gear === 2 ? '[' + L[i][0] + '/' + L[i][1] + ']' : gear === 3 ? (L[i] * 100).toFixed(1) + '%' : gear === 4 ? 'Δ=' + L[i] + 'γ' : 'r=' + L[i];
        const got = i < S.n, row = S.rows[i];
        const bad = got && ((gear === 2 && row && row.f.uhp > 0) || (gear === 3 && row && row.a && row.a.f.uhp > 0));
        ctx.fillStyle = got ? (bad ? C.red : C.cyan) : '#2b4777'; ctx.fillRect(x, 5, 6, 16);
        txt(ctx, x + 9, 7, lab, got ? C.text : '#41597f'); x += 14 + lab.length * 6.6;
      }
      txt(ctx, W - 6, 7, 'ω₀=' + ex(w0, 3) + '　γ=' + ex(gam, 2) + '　M=' + MM + '　' + (kind ? '宽线默认' : '平坦默认') + '　噪声 ' + (eps * 100).toFixed(0) + ' %', C.text, 'right');
    }
    function panels(ctx, W, H) {
      const top = 34, pw = Math.round(W * 0.57), ph = H - top, r2 = W - pw, padA = { l: 46, t: top + 30, r: 12, b: 30 };
      txt(ctx, 8, top + 6, ['ln det 两条通路的相对差（纵轴 log10，琥珀＝0）', 'logZ(τ)（青）· FWHM/真÷60（紫虚）· 负分量占比（红）', '极点误差/ω₀ 随阶数（纵轴 log10）', '极点误差/ω₀ 随噪声（纵轴 log10）', '间距读数：裸读（紫虚）与同尺（青）对真值 1（琥珀）', 'r 阶梯：位置偏（青）· 积分强度比同尺（紫）· 峰高比同尺（红）'][gear], C.text);
      if (gear === 0) {
        const pts = S.rows.filter(r => r.det);
        if (pts.length) AM.plot(ctx, pw, ph, padA, [{ x: pts.map((v, i) => i), y: pts.map(r => Math.log10(Math.max(1e-18, r.det.rel))), color: C.cyan },
          { x: pts.map((v, i) => i), y: pts.map(() => 0), color: C.amber, dash: [4, 4] }], { xlabel: 'M 阶梯 ' + pts.map(r => r.q).join(' ') + '：恒等式两条通路（逐位一致才敢用 det）', y0: -16, y1: 1 });
        let y = padA.t + 40;
        for (const r of S.rows) { txt(ctx, 52, y, 'M=' + r.q + '：ln det 差 ' + ex(r.det ? r.det.rel : NaN, 2) + '　RMS 残差 ' + ex(r.rep.raw, 2) + '＝截断 ' + ex(r.rep.trunc, 2) + ' ⊕ 求积 ' + ex(r.rep.quad, 2) + '　秩 ' + r.rank, C.text); y += 15; }
      } else if (gear === 1) {
        const pts = S.rows.filter(r => !r.bad);
        if (pts.length) {
          const lz = pts.map(r => r.logZ), mn = Math.min.apply(null, lz), mx = Math.max.apply(null, lz);
          AM.plot(ctx, pw, ph, padA, [{ x: pts.map((v, i) => i), y: lz.map(v => (v - mn) / ((mx - mn) || 1)), color: C.cyan, label: 'logZ（归一）' },
            { x: pts.map((v, i) => i), y: pts.map(r => isFinite(r.fw) ? Math.min(1, r.fw / 60) : NaN), color: C.purple, dash: [5, 4] },
            { x: pts.map((v, i) => i), y: pts.map(r => r.neg / NA9), color: C.red }], { xlabel: 'τ 阶梯（log 间隔）：青＝证据、紫虚＝宽度÷60、红＝负分量占比', y0: -0.05, y1: 1.05 });
          const st = pts.reduce((a, r) => (r.logZ > a.logZ ? r : a), pts[0]);
          txt(ctx, 52, padA.t + 4, '当前极大点：τ*=' + ex(st.t, 1) + '（α=' + ex(st.al, 2) + '）logZ=' + fx(st.logZ, 1) + '　FWHM/真=' + fx(st.fw, 2) + '　负 ' + st.neg + '/' + NA9, C.amber);
        }
      } else if (gear === 2 || gear === 3) {
        const rows = gear === 2 ? S.rows : S.rows.map(r => r.a).filter(Boolean), nm = gear === 2 ? S.rows.map(r => '[' + r.L + '/' + r.M + ']') : S.rows.map(r => (r.e * 100).toFixed(1) + '%');
        if (rows.length) {
          AM.plot(ctx, pw, ph, padA, [{ x: rows.map((v, i) => i), y: rows.map(r => Math.log10(Math.max(1e-16, r.err))), color: C.cyan },
            { x: rows.map((v, i) => i), y: rows.map(r => Math.log10(Math.max(1e-16, r.f.worst))), color: C.purple, dash: [5, 4] }],
            { xlabel: (gear === 2 ? '阶数阶梯：' : '噪声阶梯（[2/2]）：') + '青＝极点误差/ω₀、紫虚＝重构残差（log10）', y0: -12, y1: 1 });
          let y = padA.t + 40;
          rows.forEach((r, i) => { txt(ctx, 52, y, nm[i] + '：误差 ' + ex(r.err, 1) + '　残差 ' + ex(r.f.worst, 1) + '　上半平面 ' + r.f.uhp + ' 条　' + (r.f.uhp > 0 ? '⇒ 违反因果' : '⇒ 与因果性相容'), r.f.uhp > 0 ? C.red : C.text); y += 15; });
        }
      } else if (gear === 4) {
        const pts = S.rows;
        if (pts.length) {
          AM.plot(ctx, pw, ph, padA, [{ x: pts.map((v, i) => i), y: pts.map(r => r.r0.naked), color: C.purple, dash: [5, 4] },
            { x: pts.map((v, i) => i), y: pts.map(r => r.r0.same), color: C.cyan }, { x: pts.map((v, i) => i), y: pts.map(() => 1), color: C.amber }],
            { xlabel: 'Δ/γ 阶梯 ' + pts.map(r => r.d).join(' ') + '：紫虚＝裸读（间距/真Δ）、青＝同尺（对真谱）、琥珀＝1', y0: 0, y1: 5.2 });
          txt(ctx, 52, padA.t + 4, '紫虚那条不是算法的错：同一把尺量真谱也报这么高 ⇒ 超读属于尺子', C.text);
        }
      } else {
        const pts = S.rows, l10 = v => Math.log10(Math.max(1e-9, v));
        if (pts.length) {
          AM.plot(ctx, pw, ph, padA, [{ x: pts.map((v, i) => i), y: pts.map(r => l10(r.a.posR)), color: C.cyan },
            { x: pts.map((v, i) => i), y: pts.map(r => l10(r.a.massR)), color: C.purple, dash: [5, 4] },
            { x: pts.map((v, i) => i), y: pts.map(r => l10(r.a.hR)), color: C.red },
            { x: pts.map((v, i) => i), y: pts.map(() => 0), color: C.amber }],
            { xlabel: 'r 阶梯 ' + pts.map(r => r.r).join(' ') + '：青＝右线位置偏、紫虚＝积分强度比、红＝峰高比（都取 log10，琥珀＝0＝与真谱同尺）', y0: -3.5, y1: 0.7 });
          txt(ctx, 52, padA.t + 4, '红那条翘到 1.5–1.8 倍（log10≈0.2）而紫那条贴 0 ⇒ 强度要按积分报，不按峰高', C.text);
        }
      }
      const bx = pw + 6, bw = r2 - 18;
      txt(ctx, bx + 4, top + 6, { 0: 'ln det(n×n) 与 (p×p) 两条通路的值', 1: '对偶账：χ_rms、KL(解‖默认)、负分量数', 2: '极点平面（Im ω=0 以上＝违反因果）', 3: '极点平面 + 非负通路同框', 4: '同一把尺的量具账（λ=0）', 5: '三条账同尺对表（λ=0 与 λ=1e-4）' }[gear], C.text);
      if (gear === 0) {
        let y2 = top + 30;
        for (const r of S.rows) if (r.det) { txt(ctx, bx + 4, y2, 'M=' + r.q + '：' + fx(r.det.big, 4) + ' 对 ' + fx(r.det.small, 4), C.text); y2 += 14; }
      } else if (gear === 1) {
        let y = top + 30;
        for (const r of S.rows.filter(r => !r.bad).slice(-11)) { txt(ctx, bx + 4, y, 'τ=' + ex(r.t, 1) + ' rms=' + ex(r.rms, 2) + ' KL=' + fx(r.kl, 3) + ' 负=' + r.neg, C.text); y += 14; }
      } else if (gear === 2 || gear === 3) {
        const rows = gear === 2 ? S.rows.slice() : S.rows.reduce((a, r) => a.concat([r.a, r.b].filter(Boolean)), []);
        const flat = rows.reduce((a, r) => a.concat(r.f.oms), []), mxs = flat.reduce((a, o) => isFinite(o.re) ? Math.max(a, Math.abs(o.re), Math.abs(o.im)) : a, w0 * 1.3);
        const cy = top + 34 + (ph - 96) / 2, k = Math.min(bw - 30, ph - 110) / 2 / mxs, cx = bx + (bw - 8) / 2;
        ctx.strokeStyle = C.red; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(bx + 6, cy); ctx.lineTo(bx + bw - 6, cy); ctx.stroke(); ctx.setLineDash([]);
        const cols = [C.cyan, C.purple, C.green, C.amber, C.pink];
        rows.forEach((r, i) => { for (const o of r.f.oms) { if (!isFinite(o.re) || !isFinite(o.im)) continue; ctx.fillStyle = o.im > 1e-9 * w0 ? C.red : cols[i % cols.length]; ctx.beginPath(); ctx.arc(cx + o.re * k, cy - o.im * k, 3, 0, 2 * Math.PI); ctx.fill(); } });
        ctx.strokeStyle = C.amber; ctx.lineWidth = 2;
        for (const sg of [1, -1]) { ctx.beginPath(); ctx.arc(cx + sg * Math.sqrt(Math.max(0, w0 * w0 - gam * gam / 4)) * k, cy + gam / 2 * k, 6, 0, 2 * Math.PI); ctx.stroke(); }
        ctx.lineWidth = 1;
        txt(ctx, bx + 4, top + ph - 58, '虚线＝Im ω=0，上方即违反因果；红点落在那里', C.text);
        txt(ctx, bx + 4, top + ph - 44, '琥珀圈＝闭式极点 ±ω₀ − iγ/2', C.text);
        if (gear === 3 && S.rows.length) { const r = S.rows[S.rows.length - 1]; txt(ctx, bx + 4, top + ph - 30, '非负通路（EM ' + IT9[itg] + ' 步）FWHM/真=' + fx(r.em.fw, 2) + '、峰位偏=' + ex(r.em.dev, 2), C.green); }
      } else if (gear === 4) {
        let y = top + 30;
        for (const r of S.rows) { txt(ctx, bx + 4, y, 'Δ=' + r.d + 'γ：真谱同尺=' + fx(r.r0.thCells, 2) + '格 凹陷=' + fx(r.r0.dip, 2) + '/真=' + fx(r.r0.dipTrue, 2) + ' 重心偏=' + ex(r.r0.cenDev, 1), C.text); y += 14; }
        txt(ctx, bx + 4, y + 4, 'γ=' + fx(gam / rt().dw, 1) + ' 格宽、π/T=' + ex(rt().floor, 2), C.text);
      } else {
        let y = top + 30;
        for (const r of S.rows) { txt(ctx, bx + 4, y, 'r=' + fx(r.r, 2) + '：位置 ' + ex(r.a.posR, 2) + ' 强度 ' + fx(r.a.massR, 3) + ' 峰高 ' + fx(r.a.hR, 3) + ' 凹陷 ' + fx(r.a.dip, 2) + '/真 ' + fx(r.a.dipTrue, 2) + ' 梳齿峰 ' + r.a.pk, C.text); y += 14; }
        txt(ctx, bx + 4, y + 4, '末行是 λ=1e-4 的复算：积分 ' + fx(S.rows.length ? S.rows[S.rows.length - 1].b.massR : NaN, 3) + '、峰高 ' + fx(S.rows.length ? S.rows[S.rows.length - 1].b.hR : NaN, 3) + ' ⇒ 先验把积分收紧，只把峰高挪一点', C.text);
      }
    }
    function draw(ctx, W, H) { strip(ctx, W, 26); panels(ctx, W, H - 26); }
    function chart(ctx, W, H) {
      const hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 10, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true }, Cc = { l: 10, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      const nu = nuOf(MM), ycl = nu.map(v => chiClosed(v, w0)), sc = ycl[0] || 1, nx = nu.map(v => v / (nu[Math.max(1, nu.length - 1)] || 1));
      AM.plot(ctx, W, H, A, [{ x: nx, y: lg(ycl.map(v => v / sc)), color: C.cyan }], { xlabel: '虚时数据 G(iν)/G(i0)（log10、闭式）', y0: -2.6 });
      const G = rt();
      AM.plot(ctx, W, H, B, [{ x: G.gr, y: lg(G.gr.map(w => lo20(w, w0, gam))), color: C.green }], { xlabel: '真线 log10 χ″（γ=' + fx(gam / G.dw, 1) + ' 格宽）', y0: -8 });
      const pts = S.rows.filter(r => !r.bad);
      if (gear === 1 && pts.length) {
        const lz = pts.map(r => r.logZ), mn = Math.min.apply(null, lz), mx = Math.max.apply(null, lz);
        const qa = Math.max.apply(null, pts.map(r => Math.abs(r.quad))) || 1, la = Math.max.apply(null, pts.map(r => Math.abs(r.ld))) || 1;
        AM.plot(ctx, W, H, Cc, [{ x: pts.map((v, i) => i), y: lz.map(v => (v - mn) / ((mx - mn) || 1)), color: C.cyan },
          { x: pts.map((v, i) => i), y: pts.map(r => -0.5 * r.quad / qa), color: C.purple, dash: [5, 4] },
          { x: pts.map((v, i) => i), y: pts.map(r => -0.5 * r.ld / la), color: C.amber, dash: [2, 3] }], { xlabel: '证据拆开：logZ＝−½(失配 + ln det C)（各自归一）', y0: -1.1, y1: 1.1 });
        AM.plot(ctx, W, H, D, [{ x: pts.map((v, i) => i), y: pts.map(r => Math.min(5, r.fw)), color: C.cyan }, { x: pts.map((v, i) => i), y: pts.map(() => 1), color: C.amber }],
          { xlabel: '同处的 FWHM/真（青，截到 5）与 1（琥珀）', y0: 0, y1: 5 });
      } else if ((gear === 2 || gear === 3) && pts.length) {
        const last = gear === 2 ? pts[pts.length - 1] : pts[pts.length - 1].a;
        if (last) { const yg = matData(MM, 0, 1), s0 = yg[0] || 1;
          AM.plot(ctx, W, H, Cc, [{ x: nx, y: lg(yg.map(v => v / s0)), color: C.cyan }, { x: nx, y: lg(last.y), color: C.amber, dash: [4, 4] }],
            { xlabel: '数据（青）与该阶重构（琥珀虚）log10', y0: -2.6 }); }
        const sv = AM.RS.svOf(AM.RS.matK(T, MM, GR9, DA9)).slice(0, Math.min(14, MM));
        AM.plot(ctx, W, H, D, [{ x: sv.map((v, i) => i), y: lg(sv.map(v => v / sv[0])), color: C.green }], { xlabel: '核的 σ_k/σ_0（19 章那把尺）log10', y0: -10 });
      } else if (gear === 5 && pts.length) {
        const q = pts[pts.length - 1], gr = q.a.gr, mxt = Math.max.apply(null, q.a.s), mxr = Math.max.apply(null, q.a.w);
        AM.plot(ctx, W, H, Cc, [{ x: gr, y: q.a.s.map(v => v / mxt), color: C.green },
          { x: gr, y: q.a.w.map(v => v / mxr), color: C.purple, dash: [4, 4] }], { xlabel: 'r=' + q.r + '：真双峰（绿）与非负解（紫虚，各自归一）', y0: -0.05 });
        AM.plot(ctx, W, H, D, [{ x: pts.map((v, i) => i), y: pts.map(r => r.a.hR), color: C.red },
          { x: pts.map((v, i) => i), y: pts.map(r => r.a.massR), color: C.purple }, { x: pts.map((v, i) => i), y: pts.map(() => 1), color: C.amber }],
          { xlabel: '强度两本账：红＝峰高比同尺、紫＝积分比同尺、琥珀＝1', y0: 0.6, y1: 2.1 });
      } else {
        const s1 = G.gr.map(w => lo20(w, w0, gam)), m1 = Math.max.apply(null, s1);
        AM.plot(ctx, W, H, Cc, [{ x: G.gr, y: s1.map(v => v / m1), color: C.green }], { xlabel: '单线参考（γ≡2 格）：它的分半重心仍非零 ⇒ 尺子的系统读数', y0: -0.05 });
        if (gear === 4 && pts.length) { const r = pts[pts.length - 1], dw = G.dw, w1 = w0 - r.d * gam / 2 + 0.5 * dw, w2 = w0 + r.d * gam / 2 + 0.5 * dw;
          const yy = G.gr.map(w => lo20(w, w1, gam) + lo20(w, w2, gam)), m = Math.max.apply(null, yy);
          AM.plot(ctx, W, H, D, [{ x: G.gr, y: yy.map(v => v / m), color: C.purple }], { xlabel: '本档真双峰（Δ=' + r.d + 'γ，归一）', y0: -0.05 }); }
        else { const rows = S.rows.filter(r => r.rank !== undefined);
          AM.plot(ctx, W, H, D, [{ x: rows.map(r => Math.log2(Math.max(2, r.q))), y: rows.map(r => r.rank), color: C.amber },
            { x: rows.map(r => Math.log2(Math.max(2, r.q))), y: rows.map(() => 6), color: C.purple, dash: [4, 4] }], { xlabel: '有效秩随 M（1e-6 判据；紫虚＝6 那条地板）', y0: 0, y1: 10 }); }
      }
    }
    function metrics() {
      if (!S.rows.length) return ['还没算：每按一次 单步 = 阶梯前进一格（档 0 点数 1→32、档 1 先验强度 τ 跨 6.7 个量级、档 2 Padé 阶数 [0/1]→[6/5]、档 3 噪声 0→10 %、档 4 真间距 Δ=0.5γ→16γ、档 5 伴线强度比 r=1→0.02）',
        '本章问“先验的名字能不能由数据填”，所以每条读数都连着默认模型一起报（th 滑块：平坦 / γ×20 宽线）',
        '两条通路各有各的裁判：证据看 logZ 的极大点，Padé 看上半平面极点数（Im ω>0 ⇒ 违反因果性，不需要真值）',
        '档 4 的网格跟着 γ 走（γ≡2 格）⇒ 那一档不吃 γ 滑块，位置读数里不含“真线宽放不下”那一笔'];
      const rows = {
        0: () => { const r = S.rows[S.rows.length - 1];
          return ['M=' + r.q + '：ln det 走 n×n=' + r.q + ' 与 p×p=' + NA9 + ' 两条通路 ⇒ 相对差 ' + ex(r.det ? r.det.rel : NaN, 2) + '（Sylvester；p×p 那侧由 ' + r.q + ' 个点撑 56 维 ⇒ 秩亏，差随 M 涨是条件数不是算错）',
            '19 章那笔没归因的 ' + ex(r.rep.raw, 2) + ' 拆开：把格从 56 加密到 448（同一窗口），求积那笔只有 ' + ex(r.rep.quad, 2) + '，残差却改钉在 ' + ex(r.rep.trunc, 2) + ' ⇒ 原值属窗口高端截断，而且被求积误差部分相消（所以加密反而变大）',
            '截断那笔跟着线宽走：γ→2γ 时同一套密网格残差 ' + ex(r.rep.trunc, 2) + ' → ' + ex(r.rep.trunc * r.rep.slope, 2) + '（比值 ' + fx(r.rep.slope, 2) + '）⇒ ∝γ 一次方，与 18 章“残差属线宽不属约定”同一族',
            '口径：档 0 不算谱，只保证后面五档用的四件尺子（det、截断、求积、秩）在报数前已经对齐；有效秩（1e-6）=' + r.rank + '／' + r.q + ' 点']; },
        1: () => { const pts = S.rows.filter(r => !r.bad), r = pts[pts.length - 1] || S.rows[S.rows.length - 1];
          const fw = pts.filter(x => isFinite(x.fw)), st = pts.length ? pts.reduce((a, x) => (x.logZ > a.logZ ? x : a), pts[0]) : null;
          const bt = fw.length ? fw.reduce((a, x) => (Math.abs(x.fw - 1) < Math.abs(a.fw - 1) ? x : a)) : null;
          return ['τ=' + ex(r.t, 1) + '（α=' + ex(r.al, 2) + '）：logZ=' + fx(r.logZ, 1) + '　FWHM/真=' + fx(r.fw, 2) + (gam < DA9 ? '（γ=' + fx(gam / DA9, 2) + ' 格：真线宽不足一个候选格，这格的宽度读数属网格不属物理）' : '') + '　负分量 ' + r.neg + '/' + NA9 + '　χ_rms=' + ex(r.rms, 2) + '　KL=' + fx(r.kl, 3),
            st && st === r ? '极大点已到手：τ*=' + ex(st.t, 1) + ' ⇒ 证据说这个先验族里最自洽的是它，可它的宽度读数是 ' + fx(st.fw, 2) + ' 倍真值' : '再按几下（τ 每击 ×2.37）去找极大点；目前最高 logZ=' + fx(st ? st.logZ : NaN, 1) + ' 在 τ=' + ex(st ? st.t : NaN, 1),
            !bt || !st ? '宽度这一栏此刻还无从谈起（解铺满整段网格 ⇒ 没有半高处）' : bt === st ? '证据与宽度最准落在同一档（τ=' + ex(st.t, 1) + '）——但它们一起错 ' + fx(st.fw, 2) + ' 倍 ⇒ 不是选错 α，是这个先验族表达不出这条线' : '对表：宽度最准那档 τ=' + ex(bt.t, 1) + ' 给 ' + fx(bt.fw, 3) + ' 倍真值 ⇒ 它与证据那档之间 ΔlogZ=' + fx(st.logZ - bt.logZ, 1) + ' nat（e^Δ=' + ex(Math.exp(Math.min(700, Math.abs(st.logZ - bt.logZ))), 1) + ' 倍的偏爱），而宽度相差 ' + fx(100 * Math.abs(st.fw / bt.fw - 1), 1) + ' %',
            '口径：α 不是自由参数，它是“默认模型允许涨多少倍”；换默认模型（th）τ* 与宽度一起重写 ⇒ 本站不报“证据选出的宽度”']; },
        2: () => { const r = S.rows[S.rows.length - 1], p = S.rows[S.rows.length - 2];
          return ['阶数 [' + r.L + '/' + r.M + ']：' + r.f.oms.length + ' 个极点；与闭式 (±' + ex(r.tre, 3) + ', ' + ex(r.tri, 3) + ') 比 ⇒ 误差 ' + ex(r.err, 1) + ' ω₀、重构残差 ' + ex(r.f.worst, 1),
            r.f.uhp > 0 ? '上半平面 ' + r.f.uhp + ' 条 ⇒ 这次延拓被自己的数据否掉；分母次数 ' + r.M + ' 已超过真阶数 2 ⇒ 多出来的极点必然出现' : '与因果性相容（上半平面 0 条）；真极点两条都在 Im ω=−γ/2',
            p ? '上一阶 [' + p.L + '/' + p.M + '] 误差 ' + ex(p.err, 1) + ' ⇒ 本击 ' + (isFinite(p.err) && p.err > 0 ? ex(r.err / p.err, 1) : '—') + ' 倍：低阶就到地板，加阶不买信息，只买风险' : '再按几下看阶梯（[0/1] 是故意给的失败档：残差 ' + ex(r.f.worst, 1) + '）',
            '口径：这条通路用闭式数据（求积那笔在档 0 单列）；[L/M] 的阶数就是它的先验，与 19 章的迭代数同级']; },
        3: () => { const r = S.rows[S.rows.length - 1];
          return ['噪声 ' + (r.e * 100).toFixed(1) + ' %：[2/2] 极点误差 ' + ex(r.a ? r.a.err : NaN, 2) + ' ω₀、上半平面 ' + (r.a ? r.a.f.uhp : '—') + ' 条、残差 ' + ex(r.a ? r.a.f.worst : NaN, 1) + '　‖　[4/4] 误差 ' + ex(r.b ? r.b.err : NaN, 2) + '、' + (r.b ? r.b.f.uhp : '—') + ' 条、残差 ' + ex(r.b ? r.b.f.worst : NaN, 1),
            (r.a && r.a.f.uhp > 0) || (r.b && r.b.f.uhp > 0) ? '判决：' + ((r.b ? r.b.f.uhp : 0) + (r.a ? r.a.f.uhp : 0)) + ' 条 Im ω>0 ⇒ 延拓不可信，而不需要知道真值' : '这一格两档都还与因果性相容；再往上拖噪声就看它们分家',
            '同噪声下非负通路（EM，' + IT9[itg] + ' 步）：FWHM/真=' + fx(r.em.fw, 2) + '、峰位偏 ' + ex(r.em.dev, 2) + '、χ_rms=' + ex(r.em.rms, 2) + ' ⇒ 它不会违反因果，但宽度仍归旋钮',
            '口径：选阶不能靠残差（10 % 噪声时残差已大于数据本身）；本站给的裁判是 Im ω≤0，它与“宽度对不对”是两条独立的账']; },
        4: () => { const r = S.rows[S.rows.length - 1], G = rt();          return ['Δ=' + r.d + 'γ（Δ/(π/T)=' + fx(r.xg, 2) + '、=' + fx(r.cells, 1) + ' 格）：裸读间距 ' + fx(r.r0.naked, 3) + '×Δ；同一把尺量真谱得 ' + ex(r.r0.thCells, 2) + ' 格 ⇒ 回收/同尺 = ' + fx(r.r0.same, 3),
            '位置与先验：λ=0 给 ' + fx(r.r0.same, 3) + '、λ=1e-2 给 ' + fx(r.r2.same, 3) + '（相对差 ' + ex(Math.abs(r.r2.same / r.r0.same - 1), 1) + '）⇒ 与 19 章的宽度相反，这一栏对 λ 不敏感',
            '反面控制：凹陷比 回收 ' + fx(r.r0.dip, 3) + ' 对 真谱 ' + fx(r.r0.dipTrue, 3) + (r.r0.dipTrue > 0 ? '（真谱自己都单峰 ⇒ 这里的“分开”要读成尺子的裂口）' : '（确实双峰 ⇒ “分开”有据）') + '；全重心偏 ' + ex(r.r0.cenDev, 1) + '、质量比 ' + fx(r.r0.mass, 4),
            '口径：网格跟着 γ 走（γ≡' + fx(gam / G.dw, 1) + ' 格）、候选窗只有 ±28 格 ⇒ 本阶梯到 16γ 为止（32γ 会把两条真线推到窗外，那读数是窗口伪像不是物理）；19 章欠的“分开了位置对不对”到此结清']; },
        5: () => { const r = S.rows[S.rows.length - 1];
          return ['r=' + fx(r.r, 2) + '（伴线强度比、Δ=2γ）：右线位置同尺偏 ' + ex(r.a.posR, 2) + '、左线 ' + ex(r.a.posL, 2) + ' ⇒ 位置两条都还在数据手里',
            '幅度分两本账：积分强度比同尺 = ' + fx(r.a.massR, 3) + '（这本是数据的），峰高比同尺 = ' + fx(r.a.hR, 3) + '（这本被梳齿抬着走）' + (r.a.hR > 1.3 ? ' ⇒ 弱线的峰高不可报，只有积分强度可报' : ''),
            '先验只能各修一小步：λ=1e-4 给积分 ' + fx(r.b.massR, 3) + '、峰高 ' + fx(r.b.hR, 3) + '（λ=0 是 ' + fx(r.a.massR, 3) + '／' + fx(r.a.hR, 3) + '）⇒ 平滑先验把积分收得更紧，却只把峰高从 ' + fx(r.a.hR, 2) + ' 倍拉到 ' + fx(r.b.hR, 2) + ' 倍；稀疏梳另数出 ' + r.a.pk + ' 个"峰"（真双峰只有 2 条 ⇒ 峰计数照旧不用）',
            '判"分开"仍然同框：凹陷比 回收 ' + fx(r.a.dip, 3) + ' 对 真谱 ' + fx(r.a.dipTrue, 3) + (r.a.dipTrue > 0 ? '（真谱自己都无谷 ⇒ 这一档"分开了"是假裂口，两把尺一起沉默）' : '（真谱有谷 ⇒ 回收若报无谷就是漏报）') + '；全重心偏 ' + ex(r.a.cenDev, 1) + '、质量回收 ' + fx(r.a.mass, 4)]; },
      };
      return rows[gear]();
    }
    function build() { S.rows = []; S.n = 0; S.done = false; }
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(5, Math.round(v)));
      else if (id === 'w') w0 = W020(v);
      else if (id === 'gam') gam = 1e-4 + v * 2e-5;
      else if (id === 'M') MM = Math.max(1, Math.round(v));
      else if (id === 'th') kind = Math.max(0, Math.min(1, Math.round(v)));
      else if (id === 'ns') eps = v / 100;
      else if (id === 'it') itg = Math.max(0, Math.min(IT9.length - 1, Math.round(v)));
      build(); }
    function step() { if (!S.done) tick(); }
    build();
    return { set: set, step: step, draw: draw, chart: chart, metrics: metrics };
  }
});
