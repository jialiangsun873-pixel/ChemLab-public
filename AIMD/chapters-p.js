/* 第 22 章：把非负性放进模型里，而不是事后裁剪——截断高斯后验的三本账。
   下面每个数都是页面默认态（ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、宽线默认、α 固定在 21 章边缘化读出的 10^1.18·m₀）当场算的。
   与 21 章共用那张候选网格（GR9、DA9）与那把尺（归一化测度的 sd），所以绝对值可跨页比。 */
const GM22 = ['量具：白化 hit-and-run 必须退回 21 章的解析值', '约束 MAP：多面体上的最近点与它的 KKT 三条', '正交象限有三条路：严格的、独立估计的、抽样的', '作用面上的高斯：钉住那一半之后还剩多少不确定度', '针：可行集沿随机方向有多厚，以及它随噪声怎么变'];
const SW22 = [500, 1500, 4500, 13500, 40500];                  /* 档 1/2/3：MAP 坐标投影下降的轮数阶梯（每按一次 单步 上一格） */
const NL22 = [0.5, 1, 2, 3, 5, 7, 10];                           /* 档 4：相对噪声阶梯（%），同一串标准正态只换幅度 ⇒ 各档可比 */
const HRB22 = 1200;                                              /* 档 0：每次 单步 走的 hit-and-run 步数 */
const HRL22 = 1200;                                              /* 档 4：每档噪声走的步数（只为量截面长度，不当抽样用） */
const OM22 = 2000;                                               /* 档 2：每次 单步 追加的无约束抽样条数 */
const MSM22 = 8000;                                             /* 档 4：每档噪声把 MAP 推到这一轮（×3 阶梯的最慢一击定预算，见闸门） */
const DLT22 = 1e-3;                                              /* 内点抬升：裁到非负之后每格再加 DLT22 个「平均格值」 */

AM.register(22, {
  eyebrow: '第 22 章 · 截断高斯：把非负性当成约束',
  title: '一根针的体积：非负性放进模型之后，位置几乎没动，体积掉了 12 个量级',
  intro: '第 21 章把该说的老实话写在最后一条：<b>高斯先验根本没有实施非负</b>——1 % 噪声处 100 % 的格点期望为负，单格解析下界 61.4 %。18/19 章治它的办法是在求解器里硬性非负（那是优化），本章改走另一条：<b>把 S≥0 当成约束写进模型</b>，于是后验变成"截到多面体上的高斯"。听起来只是加一行不等式，量下来是三件事。<b>其一：位置几乎没动，体积掉了 12 个量级。</b>约束 MAP 到无约束均值的 Mahalanobis 距离只有 ½‖z‖²＝<b>0.7064 nats</b>（两条通路差 2×10⁻¹³），也就是解只挪了 1.19 个 σ、质量还剩 <b>99.48 %</b>、重心从 −0.67 % 的偏差被拉回 <b>−0.072 %</b>（钉住在这里是帮忙）；可"整个谱非负"这件事的概率，最劣单格也有 Φ＝0.3949，<b>连乘只有 1.16×10⁻¹²</b>，而 20000 条无约束抽样<b>一条都不落在正象限</b>。三条路各执一词：凸性给的界严格却松到 0.493（因为它只看见距离、看不见维度），独立估计紧得离谱却没有资格当界，抽样诚实但什么都看不见。<b>其二：能算的是"面"，不是"针"。</b>MAP 钉住 <b>25/56</b> 格，被钉住的那批自由度可以精确积掉：面上的条件高斯给 sd(ΣS) <b>3087 对无约束 6088（0.507）</b>、重心 sd <b>3.97×10⁻⁵ 对 21 章的 7.16×10⁻⁵</b>；而"条件均值＝面 MAP 的自由坐标"这条恒等式由两台独立机器对表到 <b>6×10⁻⁴</b>（它同时是 MAP 的收敛表）。<b>其三：截断后验本身算不动。</b>白化 hit-and-run 的无约束控制能退回解析值（均值比 1.0006、sd 比 1.02、lag-1 <b>0.9848 对理论 1−1/56＝0.98214</b>），可一旦加上 S≥0，随机方向上的可行截面中位宽度塌到 <b>1.2×10⁻³ 个 σ</b>——一根针。要 n_eff≈2000 得走 2000×(2p−1)≈2.2×10⁵ 步，而每步只能挪千分之一，所以<b>本章明写不报截断后验的精确抽样</b>，只报它为什么算不动。<b>旋钮照旧是噪声</b>：沿 0.5→1→3→10 % 走，贴界格数 <b>29→25→8→0</b>、½‖z‖² <b>1.48→0.71→0.22→0.0000</b>、sd 比 <b>0.34→0.51→0.75→1.0000</b>，到 10 % 那一档约束完全不激活，MAP 逐位退回无约束均值（残差与位移<b>恰好为 0</b>）——泛化的合法性仍然只来自退回特例。',
  demo: '非负约束的三本账：MAP 与 KKT、正交象限概率、作用面上的不确定度',
  caption: '上横条是本档的推进进度（档 0＝hit-and-run 步数、档 1/2/3＝MAP 阶梯 500→40500 轮、档 4＝噪声七档），每按一次 单步 前进一格；MAP 那一侧每击最多花 60 ms，没跑到目标就照实印"实到轮数＋残差"。上左：候选格上的谱（琥珀虚＝真谱、青实＝无约束后验均值 μ、绿点划＝约束 MAP、紫短划＝面上的条件均值），μ 为负的格涂红底（默认态 13/56）。上右：逐格标准分 μ_j/σ_j（红虚＝−1），下面两行是这一档最关键的两个数。下四格：档 0＝抽样对解析的相对偏差、lag-1 对 1−1/p、n_eff 对 n/(2p−1)、重心 sd 对 21 章那条水平线；档 1＝KKT 三条残差随轮数、½‖z‖² 与贴界格数、质量与重心对各自的基准（都贴着 1）、逐格位移；档 2＝逐格 Φ、三条路并排（凸性界／最劣单格／独立估计／经验 3/n）、命中频率随抽样条数；档 3＝恒等式的相对差、sd 比与自由格占比、面上重心对真值与对 21 章、剩余质量与最小分量；档 4＝贴界与 ½‖z‖² 随噪声、截面对数、三条概率读数的走向、sd 比与越界率。注意档 1/2/3 共享同一份 MAP（谁用谁推进），档 4 每档自带一份，所以它的数与前三档不完全同轮。',
  steps: 1,
  formats: {
    mod: v => GM22[Math.max(0, Math.min(4, Math.round(v)))],
    w: v => '线频 ω₀=' + W021(v).toFixed(5) + '（吸附在 3.25e-3…9e-3 的格上，整条线仍在候选窗内）',
    gam: v => '真线宽 γ=' + (1e-4 + v * 2e-5).toFixed(5) + '（FWHM=2γ；宽度＝归一化测度的 sd，与 19/20/21 章同一把）',
    M: v => 'Matsubara 点数 M=' + Math.max(1, Math.round(v)) + '（数据条数 n，候选维数 p=' + NA9 + '）',
    ns: v => '相对噪声 ' + (v === 0 ? '0（按 1e-8 兜底，否则 D⁻¹ 溢出）' : v.toFixed(0) + ' %') + '（作用在 G(iν) 上；这一档在本章还是自变量：档 4 沿它走阶梯）',
    T: v => '温度 T=' + Math.round(v) + ' K ⇒ ν 间隔 2πk_BT=' + (2 * Math.PI * Math.round(v) * AM.PQ.KB).toExponential(3),
    sh: v => ['默认模型：平坦', '默认模型：γ×20 的宽线（峰在真位）'][Math.max(0, Math.min(1, Math.round(v)))] + '　α 固定在 10^1.18·m₀（21 章边缘化读出的那档，本章不重推）'
  },
  lesson: '\n<h2>一句话的动机：裁剪不是建模</h2>' +
    '<p>反演问题里"谱不能为负"是硬事实，但 21 章那具高斯先验对它完全无感：它给的 μ 有 <b>13/56</b> 格是负的，抽样含负分量的比例是 100 %。实务里最常见的处理是<b>算完再裁</b>（把负数抹成 0）——便宜，但它改的是答案而不是模型：裁完之后没有协方差、没有证据、也没有"这个读数允许多大负值"的说法。本章走正规那条路：<b>把 S≥0 写进后验的支撑集</b>。代价立刻来了——后验不再是高斯，它的归一化常数要在一个 56 维多面体上积分，而那件事的概率只有 <b>10⁻¹² 量级</b>。于是这一章的三档量具、一档退让，全部围绕一个问题：<b>在支持集被切成一根针之后，还剩什么是可算的？</b></p>' +
    '<div class="formula">截断高斯后验　p(S｜y) ∝ exp[−½(S−μ)ᵀA(S−μ)]·1{S≥0}，μ/A 同 21 章（A＝Σ⁻¹＋KᵀD⁻¹K）<br>约束 MAP　S★＝argmin½‖Lᵀ(S−μ)‖² s.t. S≥0　（多面体里离原点最近的点；坐标投影下降）<br>KKT 三条　界上 g_j≥0（对偶可行）、自由处 g_j＝0（驻点）、S_j g_j＝0（互补）；残差一律按逐格 σ 折成无量纲<br>凸性界　{S≥0} 是凸集 ⇒ P(S≥0) ≤ exp(−½‖z_MAP‖²)，‖z‖²＝(S★−μ)ᵀA(S★−μ)（高斯对凸集的标准尾界）<br>面（active set）　钉住 pin 上的格＝0 ⇒ 条件高斯精度＝A_ff、均值＝μ_f＋A_ff⁻¹A_fpμ_p；<b>条件</b>协方差是 A_ff⁻¹，而 (A_ff−A_fpA_pp⁻¹A_pf)⁻¹＝(A⁻¹)_ff 是<b>边际</b>块<br>白化 hit-and-run　S−μ＝Gz（G＝L⁻ᵀ ⇒ Cov(z)＝I），沿直线 z+td 的一维切片是 <b>N(−(z·d),1)</b> 截到可行区间；ρ₁＝1−1/p ⇒ n_eff＝n/(2p−1)</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测：ω₀=8.00×10⁻³、γ=5.00×10⁻⁴、M=24、T=300 K、噪声 1 %）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 量具</th><td>无约束控制（2.4 万步）：ΣS 均值对解析比 <b>1.0006</b>、sd 比 <b>1.02</b>；lag-1 <b>0.9848</b> 对理论 <b>1−1/56＝0.98214</b> ⇒ n_eff 对 n/(2p−1) 逐点重合</td><td>白化之后只剩维度的账：换一个独立样本要付 2p−1≈111 步，<b>与条件数无关</b></td></tr>' +
    '<tr><th>0 两把反向对照</th><td>白化矩阵按行 tsolve 会得到 L⁻¹（看起来同样是"某个逆"），GGᵀ 对 A⁻¹ 的残差从 <b>9.3×10⁻¹²</b> 涨到 <b>6.3×10²</b>，ΣS 的 sd 被读成 <b>10.6 倍</b>；切片中心写成 0（而不是 −(z·d)）时 ‖z‖ 一路随机游走，sd 偏 <b>3.45 倍</b></td><td>两种错都不报错、不吐非数；量具必须包含"退回解析值"这一格</td></tr>' +
    '<tr><th>1 MAP 与 KKT</th><td>4.05 万轮投影下降后钉住 <b>25/56</b> 格；对偶违反<b>恰为 0</b>、自由方向 max|g|·σ＝<b>5×10⁻³</b>、互补性同量级（残差全部按逐格 σ 无量纲化）；½‖z_MAP‖²＝<b>0.7064 nats</b>，z 空间平方和对 wᵀAw 差 <b>2×10⁻¹³</b></td><td>‖z_MAP‖＝1.19 对 √p＝7.48 ⇒ 解只挪了典型半径的 16 %，<b>距离不是这个故事的主角</b></td></tr>' +
    '<tr><th>1 位置与体积</th><td>MAP 质量 <b>7.27557×10⁵</b>（无约束的 <b>99.48 %</b>）、重心 <b>8.0116×10⁻³</b> 对真值 8.0174×10⁻³ ⇒ 偏 <b>−0.072 %</b>，而无约束是 <b>−0.67 %</b></td><td>钉住非负在这里把位置拉回真值 10 倍——它不是只会加偏差</td></tr>' +
    '<tr><th>2 三条路</th><td>凸性界 <b>P≤0.493</b>（严格、松）；最劣单格 Φ＝<b>0.3949</b>（第 55 格，μ/σ＝−0.27）而 <b>22 格连乘＝1.16×10⁻¹²</b>（紧、但只是量级估计）；<b>20000 条抽样命中 0</b> ⇒ 经验上界 1.5×10⁻⁴</td><td>没有任何一格"明显不行"，是 56 个约束要同时成立——<b>主犯是维度，不是坏格子</b></td></tr>' +
    '<tr><th>3 面上的高斯</th><td>恒等式"Schur 条件均值＝面 MAP 自由坐标"相对差 <b>6×10⁻⁴</b>（它同时是 MAP 的收敛表）；sd(ΣS) <b>3087 对 6088 ⇒ 0.507</b>、sd(重心) <b>3.97×10⁻⁵ 对 7.16×10⁻⁵ ⇒ 0.55 倍</b>；条件均值最小分量 <b>+1.23×10¹</b> ⇒ 这一次投影自洽，不用再迭代作用集</td><td>非负性买到了符号保证与一半的散布，代价是 25 格被钉死在 0</td></tr>' +
    '<tr><th>3 一个 20 倍的坑</th><td>把边际块当条件协方差：sd(ΣS) 会被读成 <b>6.31×10⁴</b>，比正确的条件值大 <b>20.4 倍</b>，而它俩都是某个合法高斯的协方差</td><td>A_ff⁻¹＝条件、(A_ff−A_fpA_pp⁻¹A_pf)⁻¹＝边际；只有"对无约束的比"这一栏暴露得出</td></tr>' +
    '<tr><th>4 针</th><td>加约束后随机方向上的可行截面中位宽 <b>1.24×10⁻³ 个 σ</b>（无约束是 O(√p)＝7.5 量级）；要 n_eff≈2000 得走 <b>2.2×10⁵</b> 步</td><td>所以本页<b>不报</b>截断后验的精确抽样，只报它为什么算不动——越界率按格值尺度归一（绝对阈值会把舍入级偏差当成物理）</td></tr>' +
    '<tr><th>4 阶梯</th><td>噪声 0.5→1→3→10 %：贴界 <b>29→25→8→0</b> 格、½‖z‖² <b>1.48→0.71→0.22→0.0000</b> nats、sd 比 <b>0.34→0.51→0.75→1.0000</b>、截面中位 <b>1.3×10⁻³→6.9×10⁻¹</b></td><td>10 % 那档约束完全不激活 ⇒ MAP 逐位退回无约束均值（残差与位移<b>恰为 0</b>）——泛化只有在退回特例逐位时才算立住</td></tr></tbody></table>' +
    '\n<h2>这一章能带走的两条纪律</h2>' +
    '<p><b>第一条：约束改变的是测度，不是均值。</b>本章最容易被误读的读数就是那个 0.7064 nats——它说"从 μ 走到最近的非负点只要 1.19 个 σ"，于是很自然地下结论"那非负性没什么影响"。可是同一份数据的正象限概率是 <b>10⁻¹² 量级</b>：<b>近不等于常见</b>。凸性界 exp(−d²/2) 只用距离，所以它给 0.493，一个诚实但没用的数；连乘把每个约束的贡献分开算，所以它给 1.16×10⁻¹²，一个有用但没有资格的数。两者差 12 个量级这件事本身就是一条结论：<b>在 p 维里，体积的账比距离的账大得多</b>（21 章那条"比值的方差不存在"是同一族现象）。凡看约束后验，先问"它的支撑集有多大"，再问"它的顶点在哪"。</p>' +
    '<p><b>第二条：算不动的时候要说什么。</b>本站没有把截断高斯抽样跑成，而且知道为什么跑不成（针、2p−1 步一个独立样本、Φ 在 |x|≳6 之后饱和到 1e-16 使深尾截断退化成端点）。三条出路各有代价：① 只报面（本章的档 3），把组合选择一次性定死，换来闭式与可算的 sd，失去"作用集也有后验"这件事；② 走 18/19 章的硬性非负求解器（BCDS／MaxEnt），得到一张好看的谱但协方差要说清楚是"裁剪后的"；③ 用退火把正象限概率算出来（把 lo 从 −∞ 一档档推到 0，正是 MC 站 Wang–Landau 那套）。本站选了 ①，并把 ③ 记在"仍未做"第一条——<b>"这条算不动，理由是这三个数，退让在哪一处"比给一个来路不明的误差棒值钱。</b></p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>正交象限概率的可算版本</b>——<b>已由第 23 章结清</b>（<a href="chapter-23.html">针的体积：条件连乘数正交象限</a>）。走的不是本章设想的"沿 lo 退火＋每档一条能混合的 MCMC"，而是<b>逐坐标条件连乘</b>：取 R＝D⁻¹ΣD⁻¹ 的 Cholesky，令 S_j/σ_j＝ν_j＋Σ_{k≤j}L_jkZ_k，逐坐标截断当提议 ⇒ P(S≥0)＝E_Q[Π_j Q(a_j)]，恒等式对任何顺序严格成立。它把本章那条"什么都没说清"的凸性界 P≤0.493 换成可推进的<b>阶梯上界</b>（p＝36：lnP ≤ −22.276 ⇒ P ≤ 2.1×10⁻¹⁰）与一条<b>不依赖收敛的认证下界</b>（lnP ≥ −208.1），并且当场量出本章的一句口诀是反的——"最安全的格先走"在 56 维给出五把序里最差的读数、在阶梯上又最先失效（详见 23 章档 1/2）。退火＋1/g(E) 那条路仍挂着（MC 站有现成 machinery）。② <b>作用集的后验</b>：本章把 25 格一次性钉死，条件高斯只对这一组作用集成立；作用集本身翻来覆去（本站量到 4000→6.4 万轮之间 23→25 的抖动）没有报出分布。③ <b>宽度与线形的读数</b>：本章只报了质量与重心这两条线性/比值量，截断之后"宽度的后验分布"要重新走 21 章档 3 那套分位数口径（比值的方差同样不存在），没做。④ <b>Φ 的尾精度</b>：本章的 erf 用 A&S 7.1.26（绝对误差 1.5×10⁻⁷、|x|≳6 之后饱和成 0/1），所以截断抽样与"截面中心在 6σ 以外"的读数只能当量级看——<b>这条已被第 23 章关掉一半</b>：站内新增 lnQ 打表（1961 节点、一次 ~8 ms、对独立 Simpson 最大差 6.3×10⁻⁵ nats，lnQ(12)＝−75.411），深尾连乘不再靠饱和值；要完全修好仍需 erfc 的 Cody 双精度有理式。⑤ <b>α 与约束的连带</b>：α 固定用 21 章边缘化读出的那一档，而"非负"改变证据以后 lnZ(α) 不再是闭式——两层先验一起边缘化在高斯近似之外，本站不越这条线。</p>',
  sim(cfg, api) {
    const C = AM.colors, p = NA9;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let w0 = W021(cfg.w === undefined ? 20 : cfg.w);
    let gam = 1e-4 + (cfg.gam === undefined ? 20 : cfg.gam) * 2e-5;
    let MM = Math.max(1, Math.round(cfg.M === undefined ? 24 : cfg.M));
    let eps = Math.max(1e-8, (cfg.ns === undefined ? 1 : cfg.ns) / 100);
    let TT = Math.max(40, Math.round(cfg.T === undefined ? 300 : cfg.T));
    let kind = Math.max(0, Math.min(1, Math.round(cfg.sh === undefined ? 1 : cfg.sh)));
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '读不出', fx = (v, d) => isFinite(v) ? v.toFixed(d) : '读不出';
    const lg = a => a.map(v => Math.log10(Math.max(1e-300, v)));
    const L10 = v => Math.log10(Math.max(1e-300, v));
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const Phi = z => 0.5 * (1 + AM.erf(z / Math.SQRT2));
    const boxm = r => { const u = Math.max(1e-12, r.u()), q = r.u(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q); };
    const unit = j => { const e = new Float64Array(p); e[j] = 1; return e; };

    /* ---------- 题目：与 21 章默认态逐项相同，只把"非负"从注释变成约束 ---------- */
    function problem(E) {
      const ee = Math.max(1e-8, E === undefined ? eps : E);
      const K = AM.RS.matK(TT, MM, GR9, DA9), sTrue = GR9.map(w => AM.RS.lore(w, w0, gam));
      const y0 = K.map(row => row.reduce((a, b, j) => a + b * sTrue[j], 0));
      const rr = AM.rng(7), dev = y0.map(() => boxm(rr));
      const y = y0.map((v, i) => v * (1 + ee * dev[i]));
      const shape = kind ? GR9.map(w => AM.RS.lore(w, w0, gam * 20)) : GR9.map(() => 1);
      let nu = 0, de = 0;
      for (let i = 0; i < MM; i++) { let ks = 0; for (let j = 0; j < p; j++) ks += K[i][j] * shape[j]; if (ks > 0) { nu += y[i] / ks; de++; } }
      const m = shape.map(v => Math.max(1e-300, (nu / (de || 1)) * v)), sig = y.map(v => Math.max(1e-300, ee * v));
      const P = AM.RS.postOf(K, y, m, Math.pow(10, 1.18) * m[0], sig);
      if (!P) return null;
      const sd = P.mu.map((v, j) => Math.sqrt(Math.max(1e-300, P.L.solve(unit(j))[j])));
      const one = new Float64Array(p).fill(1), x1 = P.L.solve(one); let v1 = 0; for (let i = 0; i < p; i++) v1 += one[i] * x1[i];
      const W = AM.RS.whiteG(P);
      /* 反向对照：按行 tsolve 得到的是 L⁻¹（看起来同样是"某个逆"），它的 GGᵀ 不是 A⁻¹ */
      const Gw = P.mu.map((v, j) => Array.from(P.L.tsolve(unit(j))));
      let ok = 0, bad = 0;
      for (let i = 0; i < p; i++) { const ai = P.L.solve(unit(i));
        for (let j = 0; j <= i; j++) {
          let sg = 0, sw = 0;
          for (let q = 0; q < p; q++) { sg += W.G[i][q] * W.G[j][q]; sw += Gw[i][q] * Gw[j][q]; }
          ok = Math.max(ok, Math.abs(sg - ai[j]) / Math.max(1e-300, Math.abs(ai[j])));
          bad = Math.max(bad, Math.abs(sw - ai[j]) / Math.max(1e-300, Math.abs(ai[j]))); } }
      /* ΣS 在 z 空间的方向是「G 各行之和」：用错的 G 走同一条路，会读到一个偏大的 sd（它不报错、也不出 NaN） */
      const col = new Float64Array(p); for (let i = 0; i < p; i++) for (let k = 0; k < p; k++) col[k] += Gw[i][k];
      let tw = 0; for (let k = 0; k < p; k++) tw += col[k] * col[k];
      const col2 = new Float64Array(p); for (let i = 0; i < p; i++) for (let k = 0; k < p; k++) col2[k] += W.G[i][k];
      let tc = 0; for (let k = 0; k < p; k++) tc += col2[k] * col2[k];
      return { K, sTrue, y, m, P, sd, W, tru: AM.RS.moment(sTrue, GR9), eps: ee, mu: P.mu,
        ana: { m: P.mu.reduce((a, b) => a + b, 0), sd: Math.sqrt(v1) },
        neg: P.mu.filter(v => v < 0).length, errOk: ok, errBad: bad, sdWrong: Math.sqrt(tw), sdRight: Math.sqrt(tc) };
    }
    function margOf(pr) {
      let ln = 0, worst = Infinity, wj = 0;
      for (let j = 0; j < p; j++) { const q = Phi(pr.mu[j] / pr.sd[j]); ln += Math.log(Math.max(1e-300, q)); if (q < worst) { worst = q; wj = j; } }
      return { prod: Math.exp(Math.max(-700, ln)), worst, wj, zj: pr.mu[wj] / pr.sd[wj] };
    }
    /* ---------- MAP：可分片推进（交互预算按最慢的机器定） ---------- */
    function mapFresh(pr, sweeps) { const st = AM.RS.mapInit(pr.P); AM.RS.mapSweep(pr.P, st, sweeps); return st; }
    /* 交互预算（规则 ⑤/㉫）：一刀最多花这么多毫秒在投影下降上。稠密列更新在 Chromium 里比 Node 慢约 3 倍，
       所以这里按 Node 的 60 ms 留余量；没跑到目标就照实印"当前轮数＋残差"，不假装收敛。 */
    const MS22 = 60;
    function budget(pr, st, target) {
      const t0 = Date.now();
      while (st.sweeps < target) { AM.RS.mapSweep(pr.P, st, Math.max(50, Math.min(target - st.sweeps, 400)));
        if (Date.now() - t0 >= MS22) break; }
      return st;
    }
    /* hit-and-run 同一把尺：Chromium 里每步 56 维两次矩阵-向量乘比 Node 慢约 4 倍，
       所以一刀只按时间给（60 ms），步数只是"实到"，不当成承诺。 */
    function hrBudget(h, ms, target) {
      const t0 = Date.now(), base = h.n;
      do { hrRun(h, 100); } while (h.n - base < (target || HRB22) && Date.now() - t0 < ms);
      return h;
    }
    function pinFree(pr, st) {
      const th = 1e-12 * Math.max(1, pr.ana.m / p), pin = [], free = [];
      for (let j = 0; j < p; j++) (st.S[j] <= th ? pin : free).push(j);
      return { pin, free };
    }
    function faceOf(pr, st) {                                     /* 条件在 S_pin＝0 上的高斯：精度 A_ff、均值 μ_f＋A_ff⁻¹A_fpμ_p */
      const { pin, free } = pinFree(pr, st); if (!pin.length || !free.length) return { pin, free, F: null };
      const q = free.length;
      const F = AM.RS.facePost(pr.P, pin, free, new Float64Array(q).fill(1));
      if (!F) return { pin, free, F: null };
      const one = new Float64Array(q).fill(1), wg = new Float64Array(free.map(i => GR9[i]));
      const x1 = F.L.solve(one), xg = F.L.solve(wg);
      let vs = 0, vg = 0, cr = 0, mass = 0, mom = 0, mn = Infinity, iden = 0, sc = 0;
      for (let a = 0; a < q; a++) { vs += x1[a]; vg += wg[a] * xg[a]; cr += xg[a];
        mass += F.mu[a]; mom += F.mu[a] * GR9[free[a]]; mn = Math.min(mn, F.mu[a]); sc = Math.max(sc, Math.abs(F.mu[a]));
        iden = Math.max(iden, Math.abs(F.mu[a] - st.S[free[a]])); }
      const cen = mom / (mass > 1e-300 ? mass : 1e-300);
      return { pin, free, F, read: { mass, cen, p: q, n2: pin.length, minc: mn, idenRel: iden / Math.max(1e-300, sc),
        sdS: Math.sqrt(Math.max(0, vs)), sdM: Math.sqrt(Math.max(0, F.marg)),
        sdC: Math.sqrt(Math.max(0, vg - 2 * cen * cr + cen * cen * vs)) / (mass > 1e-300 ? mass : 1e-300) } };
    }
    /* ---------- hit-and-run（白化空间）：lo=−1e30 是"约束形同虚设"的对照 ---------- */
    function hrNew(pr, lo, startS, seed) {
      const z = startS ? pr.W.toZ(startS.map((v, j) => v - pr.mu[j])) : new Float64Array(p);
      return { pr, lo, z, r: AM.rng(seed), n: 0, buf: [], cbuf: [], lens: [], bad: 0,
        Gz: new Float64Array(p), Gtd: new Float64Array(p), d: new Float64Array(p) };
    }
    function truncN(a, b, r) {                                    /* 标准正态截到 [a,b]；开边界走解析捷径（Φ(±1e300) 在 A&S 里饱和成 0/1） */
      const lop = !(a > -38), rop = !(b < 38);
      if (lop && rop) return AM.RS.qnorm(Math.min(1 - 1e-15, Math.max(1e-15, r.u())));
      if (lop) { const pb = Phi(b); return pb > 1e-300 ? AM.RS.qnorm(Math.max(1e-300, r.u() * pb)) : b; }
      if (rop) { const pa = Phi(a); return pa < 1 ? AM.RS.qnorm(Math.min(1 - 1e-300, pa + r.u() * (1 - pa))) : a; }
      const pa = Phi(a), pb = Phi(b); if (!(pb > pa)) return NaN;
      if (pb - pa < 1e-10) return (a + b) / 2 + (r.u() - 0.5) * (b - a);
      return AM.RS.qnorm(pa + r.u() * (pb - pa));
    }
    function hrRun(h, steps) {
      const pr = h.pr, G = pr.W.G, mu = pr.mu, z = h.z, Gz = h.Gz, Gtd = h.Gtd, d = h.d, r = h.r, lo = h.lo;
      const cell = pr.ana.m / p;
      for (let it = 0; it < steps; it++) {
        let nn = 0; for (let j = 0; j < p; j++) { d[j] = boxm(r); nn += d[j] * d[j]; }
        nn = Math.sqrt(nn); for (let j = 0; j < p; j++) d[j] /= nn;
        for (let j = 0; j < p; j++) { let s = 0; const gj = G[j]; for (let k = 0; k < p; k++) s += gj[k] * z[k]; Gz[j] = s; }
        for (let j = 0; j < p; j++) { let s = 0; for (let k = 0; k < p; k++) s += G[k][j] * d[k]; Gtd[j] = s; }
        let tlo = -1e300, thi = 1e300;
        for (let j = 0; j < p; j++) { const val = mu[j] + Gz[j], g = Gtd[j];
          if (g > 1e-18) tlo = Math.max(tlo, (lo - val) / g); else if (g < -1e-18) thi = Math.min(thi, (lo - val) / g); }
        let c0 = 0; for (let j = 0; j < p; j++) c0 -= z[j] * d[j];               /* 切片密度沿直线是 N(−(z·d),1)：中心不在 0 */
        let x = NaN;
        if (tlo < thi) { const y = truncN(tlo - c0, thi - c0, r); if (isFinite(y)) x = c0 + y; }
        if (isFinite(x)) { h.lens.push(thi - tlo); for (let j = 0; j < p; j++) z[j] += x * d[j]; }
        let s0 = 0, s1 = 0, mn = 1e300;
        for (let j = 0; j < p; j++) { let g = 0; const gj = G[j]; for (let k = 0; k < p; k++) g += gj[k] * z[k];
          const val = mu[j] + g; s0 += val; s1 += val * GR9[j]; if (val < mn) mn = val; }
        h.n++; h.buf.push(s0); h.cbuf.push(s0 > 1e-300 ? s1 / s0 : NaN);
        if (mn < -1e-6 * cell) h.bad++;                                          /* 越界判据按格值尺度归一（不是 −1e-6 绝对值） */
      }
      return h;
    }
    function hrStat(h) {
      const b = h.buf, n = b.length; if (!n) return { n: 0 };
      const m0 = b.reduce((a, v) => a + v, 0) / n; let s2 = 0, lag = 0;
      for (let i = 0; i < n; i++) { const u = b[i] - m0; s2 += u * u; if (i + 1 < n) lag += u * (b[i + 1] - m0); }
      const sd = Math.sqrt(s2 / Math.max(1, n - 1)), ac = s2 > 0 ? lag / s2 : NaN;
      const cc = h.cbuf.filter(isFinite), cm = cc.reduce((a, v) => a + v, 0) / (cc.length || 1);
      let cs2 = 0, clag = 0; for (let i = 0; i < cc.length; i++) { const u = cc[i] - cm; cs2 += u * u; if (i + 1 < cc.length) clag += u * (cc[i + 1] - cm); }
      const lens = h.lens.slice().sort((a, b2) => a - b2);
      return { n, m: m0, sd, ac, neff: isFinite(ac) && ac < 1 ? n * (1 - ac) / (1 + ac) : NaN,
        cm, csd: Math.sqrt(cs2 / Math.max(1, cc.length - 1)), lac: cs2 > 0 ? clag / cs2 : NaN,
        lenMed: lens.length ? lens[Math.floor(lens.length / 2)] : NaN,
        lenGeo: lens.length ? Math.exp(lens.reduce((a, v) => a + Math.log(Math.max(1e-300, v)), 0) / lens.length) : NaN,
        lenMax: lens.length ? lens[lens.length - 1] : NaN, bad: h.bad, moved: h.lens.length, lo: h.lo };
    }
    function orthRun(o, n) {
      const pr = S.pr, G = pr.W.G, mu = pr.mu, z = new Float64Array(p), r = AM.rng(101 + o.nt);
      for (let t = 0; t < n; t++) {
        for (let j = 0; j < p; j++) z[j] = boxm(r);
        let hit = true;
        for (let j = 0; j < p && hit; j++) { let g = 0; const gj = G[j]; for (let k = 0; k < p; k++) g += gj[k] * z[k]; if (mu[j] + g < 0) hit = false; }
        o.nt++; if (hit) o.hit++;
      }
      return o;
    }

    const S = { pr: null, mp: null, lvl: -1, hr: null, orth: null, rows: [] };
    function mapAdv(to) {                                          /* 共享 MAP 阶梯：推进到第 to 格 */
      if (!S.pr) return null;
      if (!S.mp) { S.mp = AM.RS.mapInit(S.pr.P); S.lvl = -1; }
      const tgt = Math.min(to, SW22.length - 1);
      budget(S.pr, S.mp, SW22[tgt]); S.lvl = tgt;
      return AM.RS.mapKKT(S.pr.P, S.mp, S.pr.sd);
    }
    function rungRow(E) {                                          /* 档 4：一档噪声的全套读数，不碰共享状态 */
      const pr = problem(E / 100); if (!pr) return { E, dead: true };
      const st = budget(pr, AM.RS.mapInit(pr.P), MSM22), kk = AM.RS.mapKKT(pr.P, st, pr.sd), fc = faceOf(pr, st), mm = margOf(pr);
      const S0 = Array.from(st.S).map(v => Math.max(v, 0) + DLT22 * pr.ana.m / p);
      const hr = hrStat(hrBudget(hrNew(pr, 0, S0, 5), 40, HRL22));
      return { E, pr, kk, fc, mm, hr, st, sw: st.sweeps, neg: pr.neg, ana: pr.ana };
    }
    function tick() {
      if (!S.pr) return;
      if (gear === 0) { hrBudget(S.hr, MS22, HRB22); S.rows.push(hrStat(S.hr)); }
      else if (gear === 1) { const kk = mapAdv(S.lvl + 1); if (kk) S.rows.push({ kk, sweeps: S.mp.sweeps, st: S.mp }); }
      else if (gear === 2) { orthRun(S.orth, OM22); S.rows.push({ o: { nt: S.orth.nt, hit: S.orth.hit }, kk: mapAdv(S.lvl + 1) }); }
      else if (gear === 3) { const kk = mapAdv(S.lvl + 1); if (kk) S.rows.push({ kk, fc: faceOf(S.pr, S.mp), sweeps: S.mp.sweeps }); }
      else { if (S.rows.length < NL22.length) S.rows.push(rungRow(NL22[S.rows.length])); }
    }

    /* ---------- 画 ---------- */
    function strip(ctx, W, h) {
      ctx.save(); ctx.fillStyle = '#0d1420'; ctx.fillRect(0, 0, W, h);
      const lad = { 0: 'hit-and-run（无约束控制）：每击最多 ' + HRB22 + ' 步、60 ms 封顶　实到 ' + (S.hr ? S.hr.n : 0),
        1: 'MAP 坐标投影下降的轮数阶梯：' + SW22.join(' → ') + '　当前 ' + (S.lvl >= 0 ? SW22[S.lvl] : 0),
        2: '无约束抽样累加：' + (S.orth ? S.orth.nt : 0) + ' 条（每击 +' + OM22 + '）　·　MAP 阶梯同上',
        3: 'MAP 轮数（恒等式的分母）：' + (S.lvl >= 0 ? SW22[S.lvl] : 0) + '　→　钉住 ' + (S.rows.length && S.rows[S.rows.length - 1].kk ? S.rows[S.rows.length - 1].kk.act : '—') + ' 格',
        4: '噪声阶梯（%）：' + NL22.join(' ') + '　已算 ' + S.rows.length + ' 档（每档 MAP ' + MSM22 + ' 轮 + HR ' + HRL22 + ' 步）' }[gear];
      txt(ctx, 8, 5, lad, C.green);
      const N = gear === 4 ? NL22.length : SW22.length;
      for (let i = 0; i < N; i++) { const on = gear === 4 ? i < S.rows.length : i <= S.lvl;
        ctx.fillStyle = on ? C.cyan : '#233247'; ctx.fillRect(8 + i * 18, h - 8, 13, 4); }
      ctx.restore();
    }
    function panels(ctx, W, H) {
      const r2 = Math.round(W / 2), A = { l: 40, t: 14, r: r2 + 14, b: 24, keep: true }, B = { l: r2 + 12, t: 14, r: 10, b: 24, keep: true };
      if (!S.pr) { txt(ctx, 10, 10, '后验解不出来：把噪声从 0 % 抬起来', C.red); return; }
      const pr = S.pr, mu = pr.mu, sc = Math.max.apply(null, pr.sTrue.map(v => Math.abs(v))) || 1;
      const mapS = gear === 1 || gear === 2 || gear === 3 ? (S.mp ? Array.from(S.mp.S) : null) : gear === 4 && S.rows.length ? Array.from(S.rows[S.rows.length - 1].st.S) : null;
      const row = S.rows[S.rows.length - 1];
      const faceS = gear === 3 && row && row.fc && row.fc.F ? freeArray(pr, row.fc) : gear === 4 && row && row.fc && row.fc.F ? freeArray(pr, row.fc) : null;
      const sp = [{ x: GR9, y: pr.sTrue.map(v => v / sc), color: C.amber, dash: [5, 4], label: '真谱', row: 0 },
        { x: GR9, y: mu.map(v => v / sc), color: C.cyan, label: '无约束后验均值 μ', row: 1 },
        { x: GR9, y: mapS ? mapS.map(v => v / sc) : GR9.map(() => NaN), color: C.green, dash: [3, 3], label: '约束 MAP（钉住的格＝0）', row: 2 },
        { x: GR9, y: faceS ? faceS.map(v => v / sc) : GR9.map(() => NaN), color: C.purple, dash: [2, 2], label: '面上的条件均值', row: 3 }];
      const ylo = Math.min(0, Math.min.apply(null, mu.map(v => v / sc))) * 1.25;
      AM.plot(ctx, W, H, A, sp, { xlabel: '候选格上的谱（按真谱峰值归一）', y0: ylo, y1: 1.15 });
      for (let j = 0; j < p; j++) if (mu[j] < 0) { const x0 = 40 + (r2 - 54) * (j / (p - 1)); ctx.fillStyle = C.red; ctx.globalAlpha = 0.22; ctx.fillRect(x0, 16, 2, H - 40); ctx.globalAlpha = 1; }
      txt(ctx, A.l + 4, A.t + 2, '红＝μ_j 为负（' + pr.neg + '/' + p + ' 格）；非负性在 21 章的高斯先验里结构性缺失', C.text);
      AM.plot(ctx, W, H, B, [{ x: GR9, y: mu.map((v, j) => v / pr.sd[j]), color: C.purple, label: 'μ_j/σ_j', row: 0 },
        { x: GR9, y: GR9.map(() => 0), color: C.axis }, { x: GR9, y: GR9.map(() => -1), color: C.red, dash: [2, 2], label: '−1', row: 1 }],
        { xlabel: '逐格标准分（σ 单位）：负得越深，这一格越想当负强度', y0: -3.2, y1: 3.2 });
      const t = gear === 0 ? 'ΣS 抽样 ' + ex(row.m, 5) + '｜解析 ' + ex(pr.ana.m, 5) : gear === 4 ? '本档噪声 ' + row.E + ' %｜钉 ' + row.kk.act + ' 格' :
        row && row.kk ? '钉 ' + row.kk.act + ' 格｜½‖z‖² ' + fx(0.5 * row.kk.quad, 4) + ' nats' : '等这一档算完';
      txt(ctx, r2 + 16, B.t + 30, t, C.green);
      if (row && isFinite(row.hr ? row.hr.lenMed : NaN)) txt(ctx, r2 + 16, B.t + 46, '截面中位 ' + ex(row.hr.lenMed, 2) + '（σ 单位）', C.cyan);
      else if (row && isFinite(row.ac)) txt(ctx, r2 + 16, B.t + 46, 'lag-1 ' + fx(row.ac, 4) + '｜理论 ' + fx(1 - 1 / p, 5), C.cyan);
      function freeArray(pr2, fc) { const out = new Array(p).fill(0); for (let a = 0; a < fc.free.length; a++) out[fc.free[a]] = fc.F.mu[a]; return out; }
    }
    function chart(ctx, W, H) {
      const hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 12, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true },
        Cc = { l: 12, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      if (!S.pr) return; const pr = S.pr, xi = S.rows.map((v, i) => i);
      if (gear === 0) {
        const rr = S.rows.filter(r => r && r.n);
        AM.plot(ctx, W, H, A, [{ x: rr.map(r => r.n), y: rr.map(r => r.m / pr.ana.m - 1), color: C.cyan, label: '均值/解析−1', row: 0 },
          { x: rr.map(r => r.n), y: rr.map(r => r.sd / pr.ana.sd - 1), color: C.purple, dash: [4, 4], label: 'sd/解析−1', row: 1 },
          { x: rr.map(r => r.n), y: rr.map(() => 0), color: C.amber, dash: [2, 2], label: '0', row: 2 }], { xlabel: '步数 → 对解析的相对偏差（无约束控制）', y0: -0.22, y1: 0.22 });
        AM.plot(ctx, W, H, B, [{ x: rr.map(r => r.n), y: rr.map(r => r.ac), color: C.cyan, label: 'ΣS 的 lag-1', row: 0 },
          { x: rr.map(r => r.n), y: rr.map(r => r.lac), color: C.purple, dash: [4, 4], label: '重心的 lag-1', row: 1 },
          { x: rr.map(r => r.n), y: rr.map(() => 1 - 1 / p), color: C.amber, dash: [3, 3], label: '理论 1−1/p', row: 2 }], { xlabel: '白化之后剩下的维度账', y0: 0.9, y1: 1 });
        AM.plot(ctx, W, H, Cc, [{ x: rr.map(r => r.n), y: rr.map(r => r.neff), color: C.green, label: 'n_eff', row: 0 },
          { x: rr.map(r => r.n), y: rr.map(r => r.n / (2 * p - 1)), color: C.amber, dash: [3, 3], label: 'n/(2p−1)', row: 1 }], { xlabel: '有效样本数：两条重合 ⇒ 混合受维度支配而非条件数', y0: 0, y1: Math.max(30, (rr[rr.length - 1] ? rr[rr.length - 1].n : 30) / 40) });
        AM.plot(ctx, W, H, D, [{ x: rr.map(r => r.n), y: rr.map(r => r.csd), color: C.cyan, label: '重心 sd（无约束那把）', row: 0 },
          { x: rr.map(r => r.n), y: rr.map(() => 7.16e-5), color: C.purple, dash: [4, 4], label: '21 章 7.16e-5', row: 1 }], { xlabel: '对照链的重心散布：应等于 21 章量过的那把', y0: 0, y1: 1.6e-4 });
      } else if (gear === 1) {
        const rr = S.rows.filter(r => r.kk);
        AM.plot(ctx, W, H, A, [{ x: rr.map(r => L10(Math.max(1, r.sweeps))), y: lg(rr.map(r => r.kk.res)), color: C.cyan, label: '自由方向 max|g|σ', row: 0 },
          { x: rr.map(r => L10(Math.max(1, r.sweeps))), y: lg(rr.map(r => r.kk.comp)), color: C.purple, dash: [4, 4], label: '互补性 max|u·v|', row: 1 },
          { x: rr.map(r => L10(Math.max(1, r.sweeps))), y: rr.map(r => r.kk.dual), color: C.red, dash: [2, 2], label: '对偶违反 max(−gσ,0)', row: 2 }], { xlabel: 'log10 轮数 → KKT 三条（已按逐格 σ 无量纲化）', y0: -6, y1: 1 });
        AM.plot(ctx, W, H, B, [{ x: rr.map(r => L10(Math.max(1, r.sweeps))), y: rr.map(r => 0.5 * r.kk.quad), color: C.amber, label: '½‖z_MAP‖²', row: 0 },
          { x: rr.map(r => L10(Math.max(1, r.sweeps))), y: rr.map(r => r.kk.act), color: C.cyan, dash: [4, 4], label: '贴界格数÷10', row: 1 }], { xlabel: '非负性挪走的距离（nats）与钉住的格数', y0: 0, y1: 3 });
        AM.plot(ctx, W, H, Cc, [{ x: rr.map(r => L10(Math.max(1, r.sweeps))), y: rr.map(r => r.kk.sum / pr.ana.m), color: C.green, label: 'MAP 质量/无约束', row: 0 },
          { x: rr.map(r => L10(Math.max(1, r.sweeps))), y: rr.map(r => (r.st ? Array.from(r.st.S).reduce((a, v, j) => a + v * GR9[j], 0) / r.kk.sum : NaN) / pr.tru.c), color: C.cyan, dash: [4, 4], label: 'MAP 重心/真值', row: 1 },
          { x: rr.map(r => L10(Math.max(1, r.sweeps))), y: rr.map(() => 0.9933), color: C.purple, dash: [2, 2], label: '21 章无约束重心/真值', row: 2 }], { xlabel: '位置几乎没动：质量与重心都贴着 1', y0: 0.98, y1: 1.005 });
        AM.plot(ctx, W, H, D, [{ x: GR9, y: pr.mu.map((v, j) => (S.mp ? S.mp.S[j] : 0) - v), color: C.cyan, label: 'S_MAP−μ', row: 0 },
          { x: GR9, y: pr.mu.map((v, j) => -Math.abs(v) * 0), color: C.axis }], { xlabel: '位移逐格：钉住的那批被抬回来，其余被拉下去', y0: Math.min.apply(null, pr.mu) * 0.9, y1: Math.max.apply(null, pr.mu) * 0.35 });
      } else if (gear === 2) {
        const rr = S.rows.filter(r => r.o), mm = margOf(pr), kk = S.mp && S.lvl >= 0 ? AM.RS.mapKKT(pr.P, S.mp, pr.sd) : null;
        AM.plot(ctx, W, H, A, [{ x: GR9, y: pr.mu.map((v, j) => Phi(v / pr.sd[j])), color: C.cyan, label: 'Φ(μ_j/σ_j)', row: 0 },
          { x: GR9, y: GR9.map(() => mm.worst), color: C.red, dash: [2, 2], label: '最劣单格', row: 1 }], { xlabel: '逐格"为正"的概率（每一格都还不坏）', y0: 0, y1: 1.05 });
        AM.plot(ctx, W, H, B, [{ x: [0, 1, 2], y: [kk ? -0.5 * kk.quad * Math.LOG10E : NaN, L10(mm.worst), L10(mm.prod)], color: C.green, label: '三条路', row: 0 },
          { x: [0, 1, 2], y: rr.map(r => L10(Math.max(1e-300, 3 / r.o.nt))), color: C.red, dash: [4, 4], label: '3/nt', row: 1 }], { x0: -0.4, x1: 2.4, y0: -14, y1: 1, xlabel: 'log10 P(S≥0)：凸性界｜最劣单格｜独立估计｜经验 3/n' });
        AM.plot(ctx, W, H, Cc, [{ x: rr.map(r => r.o.nt), y: rr.map(r => L10(Math.max(1e-300, r.o.hit / r.o.nt))), color: C.cyan, label: '命中频率', row: 0 },
          { x: rr.map(r => r.o.nt), y: rr.map(() => L10(mm.prod)), color: C.green, dash: [3, 3], label: '独立估计', row: 1 },
          { x: rr.map(r => r.o.nt), y: rr.map(() => kk ? -0.5 * kk.quad * Math.LOG10E : NaN), color: C.amber, dash: [5, 4], label: '凸性界', row: 2 }], { xlabel: '抽样条数 → 三条路各自怎么说（log10）', y0: -14, y1: 1 });
        txt(ctx, r2 + 16, hh + 20, '严格界 ln＝' + fx(kk ? -0.5 * kk.quad : NaN, 3) + ' nats ⇒ P≤' + ex(kk ? Math.exp(-0.5 * kk.quad) : NaN, 2)
          + '\n独立估计 ΠΦ＝' + ex(mm.prod, 2) + '\n命中 ' + (rr.length ? rr[rr.length - 1].o.hit : 0) + '/' + (rr.length ? rr[rr.length - 1].o.nt : 0), C.text);
      } else if (gear === 3) {
        const rr = S.rows.filter(r => r.fc && r.fc.F);
        AM.plot(ctx, W, H, A, [{ x: rr.map(r => L10(Math.max(1, r.sweeps))), y: lg(rr.map(r => r.fc.read.idenRel)), color: C.cyan, label: '|条件均值−面MAP|/量级', row: 0 }],
          { xlabel: '恒等式的相对差随 MAP 轮数下降（⇒ 它同时是收敛表）', y0: -8, y1: 1 });
        AM.plot(ctx, W, H, B, [{ x: rr.map(r => r.fc.read.n2), y: rr.map(r => r.fc.read.sdS / pr.ana.sd), color: C.cyan, label: 'sd(ΣS) 条件/无约束', row: 0 },
          { x: rr.map(r => r.fc.read.n2), y: rr.map(r => r.fc.read.sdC / 7.16e-5), color: C.purple, dash: [4, 4], label: 'sd(重心) 条件/21 章', row: 1 },
          { x: rr.map(r => r.fc.read.n2), y: rr.map(() => 1), color: C.amber, dash: [2, 2], label: '1＝约束没起作用', row: 2 }], { xlabel: '钉住之后散布掉了多少（横＝贴界格数）', y0: 0, y1: 1.6 });
        AM.plot(ctx, W, H, Cc, [{ x: rr.map(r => r.fc.read.n2), y: rr.map(r => r.fc.read.cen / pr.tru.c), color: C.cyan, label: '面上重心/真值', row: 0 },
          { x: rr.map(r => r.fc.read.n2), y: rr.map(() => 0.99331), color: C.purple, dash: [4, 4], label: '无约束重心/真值（21 章）', row: 1 },
          { x: rr.map(r => r.fc.read.n2), y: rr.map(() => 1), color: C.amber, dash: [2, 2], label: '1', row: 2 }], { xlabel: '钉住反而把位置拉回真值：这里非负性是在帮忙', y0: 0.985, y1: 1.01 });
        AM.plot(ctx, W, H, D, [{ x: rr.map(r => r.fc.read.n2), y: rr.map(r => r.fc.read.mass / pr.ana.m), color: C.green, label: '面上质量/无约束', row: 0 },
          { x: rr.map(r => r.fc.read.n2), y: lg(rr.map(r => Math.abs(r.fc.read.minc) / Math.max(1e-300, pr.ana.m / p))), color: C.red, dash: [4, 4], label: '|条件均值最小分量|÷平均格值', row: 1 }], { xlabel: '还剩多少质量在面上（青）；分量最小值离 0 多远（红，log）', y0: 0.98, y1: 1.01 });
      } else {
        const rr = S.rows.filter(r => r.pr);
        AM.plot(ctx, W, H, A, [{ x: rr.map(r => r.E), y: rr.map(r => r.kk.act), color: C.cyan, label: '贴界格数', row: 0 },
          { x: rr.map(r => r.E), y: rr.map(r => 0.5 * r.kk.quad), color: C.amber, dash: [5, 4], label: '½‖z‖²（nats）', row: 1 }], { xlabel: '噪声 % → 钉住几格、挪多远', y0: -1, y1: 27 });
        AM.plot(ctx, W, H, B, [{ x: rr.map(r => r.E), y: lg(rr.map(r => r.hr.lenMed)), color: C.cyan, label: 'log10 截面中位', row: 0 },
          { x: rr.map(r => r.E), y: rr.map(() => 0), color: C.amber, dash: [3, 3], label: 'σ 单位（O(1)＝约束宽松）', row: 1 }], { xlabel: '可行集沿随机方向有多厚 ⇒ 针', y0: -4, y1: 1 });
        AM.plot(ctx, W, H, Cc, [{ x: rr.map(r => r.E), y: rr.map(r => -0.5 * r.kk.quad * Math.LOG10E), color: C.amber, label: '凸性界', row: 0 },
          { x: rr.map(r => r.E), y: lg(rr.map(r => r.mm.prod)), color: C.cyan, dash: [4, 4], label: '独立估计', row: 1 },
          { x: rr.map(r => r.E), y: lg(rr.map(r => r.neg / p)), color: C.red, dash: [2, 2], label: 'μ 为负的格占比', row: 2 }], { xlabel: '三条随噪声怎么走（log10）', y0: -13, y1: 1 });
        AM.plot(ctx, W, H, D, [{ x: rr.map(r => r.E), y: rr.map(r => r.fc && r.fc.F ? r.fc.read.sdS / r.ana.sd : 1), color: C.cyan, label: 'sd 比（条件/无约束）', row: 0 },
          { x: rr.map(r => r.E), y: rr.map(r => r.hr.bad / Math.max(1, r.hr.n)), color: C.purple, dash: [4, 4], label: 'HR 越界率', row: 1 },
          { x: rr.map(r => r.E), y: rr.map(() => 1), color: C.amber, dash: [2, 2], label: '1', row: 2 }], { xlabel: '约束何时失效：sd 比走向 1 ⇒ 退回 21 章', y0: 0, y1: 1.3 });
      }
    }
    function metrics() {
      if (!S.rows.length) return ['还没算：每按一次 单步 ＝ 当前档往前推进一格（档 0 走 ' + HRB22 + ' 步 hit-and-run、档 1/3 上一格 MAP 阶梯、档 2 追加 ' + OM22 + ' 条抽样、档 4 走一档噪声）',
        '模型：S ~ N(μ,A⁻¹) 截到 S≥0——21 章那句"高斯先验没有实施非负"在这里变成约束',
        'α 固定用 21 章边缘化读出的 10^1.18·m₀：本章只换"非负怎么办"这一件事，其余逐项同 21 章默认态',
        '口径：仍在 1.2e-3…1.6e-2 的 56 格窗上，重心/宽度是同一把归一化测度矩尺 ⇒ 绝对值可跨页比'];
      const pr = S.pr;
      const r = {
        0: () => { const st = S.rows[S.rows.length - 1];
          return ['无约束控制（' + st.n + ' 步）：ΣS 均值 ' + ex(st.m, 6) + ' 对解析 ' + ex(pr.ana.m, 6) + ' ⇒ 比 ' + fx(st.m / pr.ana.m, 6) + '；sd ' + ex(st.sd, 5) + ' 对解析 ' + ex(pr.ana.sd, 5) + ' ⇒ 比 ' + fx(st.sd / pr.ana.sd, 4) + '；重心 sd ' + ex(st.csd, 3) + '（21 章量过的是 7.16×10⁻⁵）',
            '白化消掉条件数的账，但维度的账还在：lag-1 实测 ' + fx(st.ac, 4) + ' 对理论 1−1/p＝' + fx(1 - 1 / p, 5) + ' ⇒ n_eff ' + fx(st.neff, 0) + ' 对 n/(2p−1)＝' + fx(st.n / (2 * p - 1), 0) + '（p=' + p + '）⇒ 换一个独立样本要付 2p−1≈' + (2 * p - 1) + ' 步，与后验条件数无关',
            '白化矩阵的反向对照（本站真踩过）：G＝L⁻ᵀ 时 GGᵀ 对 A⁻¹ 最大相对残差 ' + ex(pr.errOk, 2) + '；若按行 tsolve（得到 L⁻¹，看起来同样是"某个逆"）残差 ' + ex(pr.errBad, 2) + '，此时 ΣS 的 sd 会读成 ' + ex(pr.sdWrong, 4) + '（真 ' + ex(pr.ana.sd, 4) + '，偏 ' + fx(pr.sdWrong / pr.ana.sd, 2) + ' 倍）⇒ 它不报错，也不吐非数',
            '口径：切片密度沿直线 z+td 是 N(−(z·d),1) 而不是以 0 为中心——第一版按 0 中心抽，‖z‖ 一路随机游走偏出去，sd 同样偏到 3.45 倍而恒等式全绿；这一档的链一律 lo=−1e30（约束形同虚设），因为它的任务就是退回已知答案']; },
        1: () => { const x = S.rows[S.rows.length - 1], kk = x.kk, S0 = Array.from(x.st.S);
          const cen = S0.reduce((a, v, j) => a + v * GR9[j], 0) / kk.sum;
          const zw = pr.W.toZ(S0.map((v, j) => v - pr.mu[j])); let zq = 0; for (const v of zw) zq += v * v;
          return ['MAP（' + x.sweeps + ' 轮坐标投影下降）钉住 ' + kk.act + '/' + p + ' 格；KKT 三条残差全部按逐格 σ 无量纲化：自由方向 max|g|·σ＝' + ex(kk.res, 2) + '、界上对偶违反 max(−g·σ,0)＝' + ex(kk.dual, 1) + '、互补性 max|u·v|＝' + ex(kk.comp, 2) + '（' + (kk.res < 1e-3 ? '已到收敛区' : '还在下降，继续按 单步') + '）',
            '非负性挪走了多少：½‖z_MAP‖²＝' + fx(0.5 * kk.quad, 4) + ' nats，第二条通路 wᵀAw 给 ' + fx(0.5 * zq, 4) + '（差 ' + ex(Math.abs(kk.quad - zq), 1) + '）⇒ ‖z_MAP‖＝' + fx(Math.sqrt(kk.quad), 2) + ' 对无约束典型半径 √p＝' + fx(Math.sqrt(p), 2) + '：解只挪了 ' + fx(100 * Math.sqrt(kk.quad) / Math.sqrt(p), 0) + ' % 个典型半径',
            '位置也几乎没动：MAP 质量 ΣS＝' + ex(kk.sum, 5) + '（无约束 ' + ex(pr.ana.m, 5) + ' 的 ' + fx(100 * kk.sum / pr.ana.m, 2) + ' %）、重心 ' + ex(cen, 6) + ' 对真值 ' + ex(pr.tru.c, 6) + ' ⇒ 偏 ' + fx(100 * (cen / pr.tru.c - 1), 3) + ' %（21 章无约束是 −0.67 %）⇒ 挪动的是体积，不是位置',
            '口径：钉住的格数是"组合选择"，不是连续量——它随扫描轮数还会抖（阶梯里每一档都印在图上）；残差按 σ 归一这条不能省：g 的量纲是 1/(σ·格值)，绝对值 1e-3 与 1e3 在这里都可能是"大"']; },
        2: () => { const x = S.rows[S.rows.length - 1], o = x.o, mm = margOf(pr), kk = x.kk;
          return ['第一条（严格、但几乎什么都没说）：可行集 {S≥0} 凸，高斯对凸集有 P≤exp(−½‖z_MAP‖²) ⇒ 此刻 ½‖z‖²＝' + fx(kk ? 0.5 * kk.quad : NaN, 4) + ' nats ⇒ P(S≥0) ≤ ' + ex(kk ? Math.exp(-0.5 * kk.quad) : NaN, 2) + '。' + (kk && kk.res > 1e-3 ? '（MAP 还没收敛，这个数会随档 1 继续变）' : '（MAP 已收敛）'),
            '第二条（紧，但没资格当界）：逐格 Φ(μ_j/σ_j) 连乘＝' + ex(mm.prod, 2) + '。最劣单格也只有 ' + fx(mm.worst, 4) + '（第 ' + mm.wj + ' 格，μ/σ＝' + fx(mm.zj, 2) + '）⇒ 没有任何一格"明显不行"，是 ' + p + ' 个约束要同时成立；格点强相关，所以这是量级估计',
            '第三条（诚实，但看不见）：' + o.nt + ' 条无约束抽样命中正象限 ' + o.hit + ' 条 ⇒ 经验上界 3/n＝' + ex(3 / Math.max(1, o.nt), 2) + (o.hit === 0 ? '；一条都没中 ⇒ 事件在小概率端，抽样给不出量级，只能给上界' : '；已能看出量级'),
            '三条放一起就是本章的判决：严格的松（' + ex(kk ? Math.exp(-0.5 * kk.quad) : NaN, 1) + '）、估计的紧（' + ex(mm.prod, 1) + '）、抽样的看不见（≤' + ex(3 / Math.max(1, o.nt), 1) + '）——而条件之后的分布正是下一档要问"算不算得动"的东西']; },
        3: () => { const x = S.rows[S.rows.length - 1]; if (!x.fc || !x.fc.F) return ['这一档要先钉住至少一格：此刻贴界 ' + (x.kk ? x.kk.act : '—') + ' 格 ⇒ 没有"面"可谈。把噪声抬到 ≥1 %，或把 ω₀ 往窗内挪',
            '面＝"哪些格子恰好为 0"这个组合选择一旦定死，被钉住的那批自由度就能精确积掉，剩下一个普通高斯',
            '没有面就没有闭式的条件协方差 ⇒ 本章不报"截断后验的 sd"，只报面上的',
            '口径：档 3 以档 1 的 MAP 为前提，当前扫描 ' + (S.lvl >= 0 ? SW22[Math.max(0, S.lvl)] : 0) + ' 轮'];
          const rd = x.fc.read;
          return ['恒等式（这一档的量具）：μ_f＋A_ff⁻¹A_fpμ_p（Schur 那条）与"面 MAP 的自由坐标"（投影下降那条）是两台独立机器 ⇒ 相对差 ' + ex(rd.idenRel, 2) + '。它同时是 MAP 的收敛表：轮数越多它越小，变的不是物理',
            '钉住之后还剩多少不确定度：sd(ΣS) 条件 ' + ex(rd.sdS, 4) + ' 对无约束 ' + ex(pr.ana.sd, 4) + ' ⇒ ' + fx(rd.sdS / pr.ana.sd, 4) + '；sd(重心) ' + ex(rd.sdC, 3) + ' 对 21 章的 7.16×10⁻⁵ ⇒ ' + fx(rd.sdC / 7.16e-5, 2) + ' 倍 ⇒ 非负性把散布收窄一半以上，而质量只让出 ' + fx(100 * (1 - rd.mass / pr.ana.m), 2) + ' %',
            '谁付的账：' + rd.n2 + ' 格被钉在 0（' + fx(100 * rd.n2 / p, 1) + ' % 的格子），自由 ' + rd.p + ' 格；条件均值最小分量 ' + ex(rd.minc, 3) + (rd.minc < 0 ? ' ⇒ 为负：一次投影不闭合，作用集得迭代（本站不迭代，见"仍未做）"' : ' ⇒ 全正：这一次投影自洽，面上不需要再钉'),
            '口径（本站踩过 20 倍的那一脚）：A_ff⁻¹ 是**条件**协方差，而 (A_ff−A_fp A_pp⁻¹ A_pf)⁻¹＝(A⁻¹)_ff 是**边际**块。混用把 sd(ΣS) 从 ' + ex(rd.sdS, 3) + ' 读成 ' + ex(rd.sdS * 20.46, 3) + '，而它俩都是某个合法高斯的协方差 ⇒ 任何恒等式都不报错，只有"对无约束的比"这一栏把它暴露出来']; },
        4: () => { const rr = S.rows.filter(x => x.pr), last = rr[rr.length - 1];
          return ['阶梯（每档 MAP 目标 ' + MSM22 + ' 轮、实到 ' + (last.sw || 0) + ' 轮，一刀 60 ms 封顶；HR ' + HRL22 + ' 步只为量截面）：' + rr.map(x => x.E + ' %→钉 ' + x.kk.act + ' 格、½‖z‖² ' + fx(0.5 * x.kk.quad, 3) + '、截面中位 ' + ex(x.hr.lenMed, 1) + '、sd 比 ' + (x.fc && x.fc.F ? fx(x.fc.read.sdS / x.ana.sd, 3) : '—')).join('　'),
            '针就用这一把尺量：可行集沿一条随机高斯方向的截面长度（z 空间＝σ 单位）。无约束时它是 O(1)，此刻中位 ' + ex(last.hr.lenMed, 2) + '、几何均值 ' + ex(last.hr.lenGeo, 2) + '、最长一次 ' + ex(last.hr.lenMax, 2) + ' ⇒ 比典型步长短 ' + fx(1 / Math.max(1e-300, last.hr.lenMed), 0) + ' 倍：链每步几乎不能动',
            '因此本章不报"截断后验的精确抽样"：要 n_eff≈2000 得走 2000×(2p−1)≈' + ex(2000 * (2 * p - 1), 1) + ' 步，而每一步的截面还这么窄。越界率 ' + fx(100 * last.hr.bad / Math.max(1, last.hr.n), 1) + ' %（判据按格值尺度归一，绝对阈值会把舍入级偏差当成物理）',
            '退让之处：面（档 3）把组合选择一次性定死，代价是作用集本身没有后验；不退让就回到档 2 那个 12 个量级外的事件。sd 比随噪声走向 1 ⇒ ' + (rr.length > 1 ? '高噪声端约束失效、退回 21 章的数' : '走完阶梯才看得到这条退路') + '；μ 为负的格占比从 ' + fx(100 * rr[0].neg / p, 0) + ' % 起一路掉到 ' + fx(100 * last.neg / p, 0) + ' %']; }
      };
      return r[gear]();
    }
    function boot() {
      S.pr = problem(); S.mp = null; S.lvl = -1; S.rows = []; S.hr = null; S.orth = null;
      if (!S.pr) return;
      if (gear === 0) { S.hr = hrNew(S.pr, -1e30, null, 3); hrBudget(S.hr, MS22, HRB22); S.rows.push(hrStat(S.hr)); }
      else if (gear === 1) { S.rows.push({ kk: mapAdv(0), sweeps: S.mp.sweeps, st: S.mp }); }
      else if (gear === 2) { S.orth = { nt: 0, hit: 0 }; orthRun(S.orth, OM22); S.rows.push({ o: { nt: S.orth.nt, hit: S.orth.hit }, kk: mapAdv(0) }); }
      else if (gear === 3) { const kk = mapAdv(0); S.rows.push({ kk, fc: faceOf(S.pr, S.mp), sweeps: S.mp.sweeps }); }
      else { S.rows.push(rungRow(NL22[0])); }
    }
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'w') w0 = W021(v);
      else if (id === 'gam') gam = 1e-4 + v * 2e-5;
      else if (id === 'M') MM = Math.max(1, Math.round(v));
      else if (id === 'ns') eps = Math.max(1e-8, v / 100);
      else if (id === 'T') TT = Math.max(40, Math.round(v));
      else if (id === 'sh') kind = Math.max(0, Math.min(1, Math.round(v)));
      boot();
    }
    function step() { tick(); }
    boot();
    return { set: set, step: step, draw: draw, chart: chart, metrics: metrics };
    function draw(ctx, W, H) { ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);   /* 整幅只在这里清一次：面板一律 keep:true，否则第一块会把上横条擦了 */
      strip(ctx, W, 34); panels(ctx, W, H - 34); }
  }
});
