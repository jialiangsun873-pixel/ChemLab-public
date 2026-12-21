/* 第 21 章：20 章欠的那笔「完整贝叶斯」——把 α 也放一层先验边缘化，然后问"谁在做主"。
   下面每个数都是页面默认态（ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、宽线默认）当场算的。 */
const GM21 = ['量具：后验方差与 ln det 各走两条通路，再拿抽样对解析', 'α 上也放一层先验：证据自己报出可信的 dex 宽', '全方差定律：组内（数据给的）与组间（α 给的）分账', '宽度的后验分布：同尺真值、相对不确定度、覆盖率', '这条先验没有非负：含负分量、换默认模型、z 分数'];
const MW21 = [1, 2, 4, 8, 12, 16, 20, 24, 28, 32];                      /* 档 0/3：Matsubara 点数阶梯 */
const TU21 = Array.from({ length: 25 }, (v, k) => Math.pow(10, -3 + k * 0.25));   /* 阶梯走 t＝√u，u＝α/m₀ ⇒ 先验 sd 相对 m 的比例；跨 6 dex of t＝12 dex of u */
const NZ21 = [0.001, 0.003, 0.01, 0.03, 0.1];                          /* 档 2/4：相对噪声阶梯（作用在 G(iν) 上） */
const ND21 = 30;                                                        /* 每个 α 档的抽样条数：25 档 ⇒ 750 条谱，够算组内方差与分位数（档 4 只要含负比例，另传 12） */
const NS21 = 800;                                                      /* 档 0 对表抽样方差 vs 解析方差的条数 */
const W021 = v => 3e-3 + Math.max(1, Math.min(24, Math.round(v))) * 2.5e-4;   /* 线频：整条线（含 γ×20 的默认模型尾巴）都在 GR9 窗内 */

AM.register(21, {
  eyebrow: '第 21 章 · 分层贝叶斯：把 α 也算进去',
  title: '谁在做主：α 边缘化之后，位置与宽度的「组内／组间」两本账',
  intro: '第 20 章把先验强度 α 交给证据去挑，量到的是“证据那档与宽度最准那档差 42.8 nat 对 164.8 %”，并在“仍未做”里留下第一笔：<b>完整贝叶斯——给 α 也放一层先验，然后把它边缘化掉</b>。本章就是来还这笔的，而且还的方式是先立三件量具、再问一句“<b>谁在做主</b>”。默认态实测（ω₀=8.00×10⁻³、γ=5.00×10⁻⁴、M=24、T=300 K、噪声 1 %、宽线默认）：<b>α 自己有了后验</b>——写成 u＝α/m₀（“默认模型允许涨几倍”），log₁₀u＝<b>1.18 ± 0.16 dex</b>，也就是先验标准差≈默认模型的 <b>3.9 倍</b>：证据实际上把这具默认模型推到了近乎不信的一端；极大点比阶梯下端高 <b>719 nat</b>、比上端高 <b>24.2 nat</b>，两端权重 10⁻³⁰⁹ 与 5.8×10⁻¹⁴ ⇒ 峰在内部，这个数是<b>测到的</b>不是设的。<b>“谁在做主”第一次有了一台不需要真值的秤</b>：把总方差拆成组内（给定 α、数据给的）与组间（沿 α 阶梯的位移），线性功能上恒等式紧到 <b>0.03 个标准误</b>（1 % 那档：√(内²＋间²)＝6.5391×10³ 对 700 条混合抽样的 6.5464×10³±2.1×10²），阶梯末档 10 % 噪声是 1.1738×10³ 对 7.53×10²±1.8×10²＝<b>2.34 个标准误</b>，而重心与宽度这两个<b>比值型</b>量的组间/组内分别是 <b>1.45</b> 与 <b>1.69</b>——α 那一层对宽度的话语权大于对位置。<b>代价也跟着来了两条。</b>其一：比值的方差<b>按构造不存在</b>（分母是带符号的总质量，它会过零），所以这两栏只能报中位数与 68 % 半宽；实测宽度的相对散布是位置的 <b>26.1 倍</b>（23.4 % 对 0.90 %），而重尾比 (q99−中位)/IQR 只有 2.4 与 1.5（高斯 3.45、Cauchy 31.8）⇒ 报 ±sd 等于给一个不存在的量估个数。其二：<b>高斯先验根本没有实施非负</b>——1 % 噪声处 100 % 的格点期望为负、单格解析下界 61.4 %，这正是 18/19 章要用非负反演的理由。<b>最锋利的读数在最后</b>：沿噪声阶梯 log₁₀u 单调收缩 1.46→1.34→1.18→0.78→<b>−5.37△</b>（△＝峰贴到阶梯下端），换默认模型的 z 分数从 <b>0.13</b> 爆到 <b>1724</b>——那一步<b>不是</b>“先验形状变重要了”，而是后验塌回默认模型：散布趋 0 时任何偏差按 σ 计都爆表。<b>边缘化救不了一个已经被先验接管的后验</b>，而这台秤的好处恰恰是它当场把这个情况喊出来。',
  demo: 'α 也边缘化之后的误差预算台：组内、组间、覆盖率与非负性',
  caption: '上横条是本档的自变量阶梯（档 0/3 Matsubara 点数 M＝1→32、档 1 t＝√u 走 25 档×0.25 dex＝12 dex of u、档 2/4 相对噪声 0.1→10 %），每按一次 单步 前进一格并把那一格算完。上左主框：档 0/3/4＝候选格上的真谱（琥珀虚）、默认模型 m（紫点）、该 α 下的后验均值 μ（青实）与 μ±1 个逐格后验 sd（粉虚）／档 4 换成 40 条抽样谱叠成的带（青＝全正、紫＝含负，负值区涂红）；档 1＝lnZ(t) 与边缘化权重；档 2＝位置与宽度各自的组内/组间四根柱。上右：n、p、核的有效秩、σ₁/σ₀、α 阶梯里权重＞2 % 的档，以及 log₁₀u ± 半宽。下四格：档 0＝两条通路的相对差、抽样对解析（MC 标准误）、有效秩、负分量比例；档 1＝α 的后验分布与重心/宽度沿 α 的位移；档 2＝线性两栏的三条 sd 曲线、组间/组内比值、全方差核对；档 3＝宽度与重心直方图、相对散布、覆盖率、重尾比；档 4＝含负分量对它的解析下界、两套分母的 z、宽度对真值、α 族叠画。注意档 0/3 的读数取阶梯<b>末档</b>（M=32）、档 2/4 取<b>最噪声那档</b>（10 %），阶梯中每一档的数都在图上逐格点亮。',
  steps: 1,
  formats: {
    mod: v => GM21[Math.max(0, Math.min(4, Math.round(v)))],
    w: v => '线频 ω₀=' + W021(v).toFixed(5) + '（吸附在 3.25e-3…9e-3 的格上，尾巴仍在候选窗内）',
    gam: v => '真线宽 γ=' + (1e-4 + v * 2e-5).toFixed(5) + '（FWHM=2γ；宽度尺＝归一化测度的 sd，含窗口截断）',
    M: v => 'Matsubara 点数 M=' + Math.max(1, Math.round(v)) + '（ν_m=2πm k_BT ⇒ 数据条数 n，候选维数 p=' + NA9 + '）',
    ns: v => '相对噪声 ' + v.toFixed(0) + ' %（作用在 G(iν) 上；0 % 时按 1e-8 兜底，否则 D⁻¹ 溢出）',
    T: v => '温度 T=' + Math.round(v) + ' K ⇒ ν 间隔 2πk_BT=' + (2 * Math.PI * Math.round(v) * AM.PQ.KB).toExponential(3) + '（这一档是真旋钮：它决定窗内有几个 ν）',
    sh: v => ['默认模型：平坦（3 个量级上一马平川）', '默认模型：γ×20 的宽线（峰在真位）'][Math.max(0, Math.min(1, Math.round(v)))] + '　α＝u·m₀，u 由证据定'
  },
  lesson: '\n<h2>这一章只补一句话：α 不是旋钮，它是一个要报出来的量</h2>' +
    '<p>19 章说“先验必须具名”，20 章把名字交给证据去填，量到的却是<b>证据那档与宽度最准那档差 42.8 nat 对 164.8 %</b>。原因不难：边际似然是<b>这个先验族有多自洽</b>的度量，不是你手上那个量的准度。要拿到后者，标准做法只有一条——<b>给 α 也放一层先验，然后把它积分掉</b>。本站这一章把这件事在一具 56 格候选网、24 点 Matsubara 数据的高斯近似上做干净，因为它全部是线性代数：任何一步都能用另一条通路核，任何“说不清”的地方都能逼成一个数。</p>' +
    '<div class="formula">分层模型　S＝m＋δ，δ~N(0, α·diag m)，y|S ~ N(KS, D)，超先验 p(α)∝1/α（Jeffreys）<br>后验　精度 A＝Σ⁻¹＋KᵀD⁻¹K，均值 μ＝A⁻¹(Σ⁻¹m＋KᵀD⁻¹y)，Cov(S|α)＝A⁻¹；恒等式 ln det C＝ln det D＋ln det Σ＋ln det A<br>边缘化　p(α|y)∝e^{lnZ(α)}/t（α＝t²m₀ ⇒ p(t)∝1/t）；一切读数＝Σ_α p(α|y)·(该 α 下的读数)<br>全方差定律　Var(fᵀS)＝Σ_α w·fᵀA⁻¹f ＋ Σ_α w·(fᵀμ_α−fᵀμ̄)²　＝　组内＋组间（线性功能才有闭式）<br>谁做主　组间/组内＞1 ⇒ α 说了算；比值型量（重心、宽度）方差不存在 ⇒ 只报中位数与 68 % 半宽</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测（ω₀=8.00×10⁻³、γ=5.00×10⁻⁴、M=24、T=300 K、噪声 1 %、宽线默认）</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 量具</th><td>fᵀA⁻¹f 走 p×p（56²）与 Woodbury（n×n）两条通路 ⇒ 相对差 <b>1.02×10⁻¹¹</b>；ln det 三件相加与 ln det A＝−1113.9209 差 <b>1.43×10⁻¹⁵</b>；800 条抽样的方差 1.62×10² 对解析 1.57×10² ⇒ <b>0.62 个标准误</b></td><td>三条互不相干的通路给同一个数，才有资格谈后验 sd</td></tr>' +
    '<tr><th>0 一个坑</th><td>从 N(0,A⁻¹) 抽样要解 <b>Lᵀw＝z</b>（回代），不是 Lw＝z：写反了<b>不报错、不出 NaN</b>，只是 Cov 变成 L⁻¹L⁻ᵀ——本站实测把这条判据反过来用，前向回代给的方差偏 <b>2373 倍</b></td><td>恒等式全绿不代表抽样对；抽样必须对解析</td></tr>' +
    '<tr><th>1 α 的后验</th><td>log₁₀u＝<b>1.18 ± 0.16 dex</b>（1σ，全宽 0.32）⇒ α＝8.23×10⁴、m₀＝5.45×10³ ⇒ 先验 sd 是默认模型的 <b>3.9 倍</b>；lnZ 极大点比阶梯两端高 <b>719.0</b> 与 <b>24.2 nat</b>，两端权重 1.0×10⁻³⁰⁹ 与 5.8×10⁻¹⁴</td><td>峰在内部＝测到了；贴边就只能报“上界/下界”，本页自己标 △</td></tr>' +
    '<tr><th>2 全方差</th><td>阶梯末档（噪声 10 %）：总强度 ΣS 的组内 9.90×10² ＋ 组间 6.30×10² ⇒ √(内²＋间²)＝<b>1.174×10³</b>，700 条混合抽样独立给 <b>7.53×10² ± 1.8×10²</b>（se 按峰度放大）⇒ <b>2.34 个标准误</b>；一阶矩 ΣωS 同核对 <b>3.57 个标准误</b>；组间/组内＝总强度 <b>0.64</b>、一阶矩 <b>0.49</b>；同一条核对在默认 1 % 那档收到 <b>0.03 个标准误</b>（6.5391×10³ 对 6.5464×10³±2.1×10²）</td><td>恒等式的硬判据在解析侧，抽样侧只到 MC 精度——但 se 必须一起报</td></tr>' +
    '<tr><th>2 谁做主</th><td>分位数栏：重心 68 % 半宽 组内 1.48×10⁻⁶／组间 2.15×10⁻⁶ ⇒ <b>1.45</b>；宽度 0.99×10⁻⁶／1.68×10⁻⁶ ⇒ <b>1.69</b>（10 % 噪声那档）⇒ α 那一层对<b>宽度</b>的话语权大于对位置</td><td>与 20 章“宽度归旋钮”是同一件事，只是这次有了不含真值的数</td></tr>' +
    '<tr><th>3 宽度分布</th><td>M=32、1 % 噪声：宽度中位数 <b>1.715×10⁻³</b>（68 % 区间 1.31…2.02×10⁻³），同尺真值 1.021×10⁻³ ⇒ 偏 <b>68 %</b>、<b>1.73 个半宽</b>，但真值<b>落在 95 % 区间内</b>；重心 7.964×10⁻³±7.2×10⁻⁵ 对真值 8.017×10⁻³ ⇒ 0.75 个半宽；相对散布 宽度 23.4 % 对 位置 0.90 % ⇒ <b>26.1 倍</b></td><td>点估计有偏而区间诚实——这两件事必须同时报，缺一就是误导</td></tr>' +
    '<tr><th>3 重尾</th><td>(q99−中位)/IQR＝重心 <b>2.4</b>、宽度 <b>1.5</b>（高斯该比 3.45、Cauchy 31.8）；偏度（左半宽÷右半宽）0.93 与 1.32；700 条抽样里总质量≤0 有 0 条、落在 3 个半宽外 73 条</td><td>比值分布还没掉进 Cauchy 区，但它的“sd”已经不收敛 ⇒ 只报分位数</td></tr>' +
    '<tr><th>4 非负</th><td>1 % 噪声：后验均值 <b>100 %</b> 的格点为负，抽样含负分量的单格解析下界 <b>61.4 %</b>（min μ/sd＝−0.29）；10 % 噪声：两族都塌回先验，下界 <b>0 %</b>（min μ/sd＝893）</td><td>“非负”在高斯先验里结构性缺失；塌回先验时它会暂时消失——这不是好消息</td></tr>' +
    '<tr><th>4 边缘化救不了</th><td>沿噪声阶梯 log₁₀u＝<b>1.46→1.34→1.18→0.78→−5.37△</b>，换默认模型的 z＝<b>0.13／0.04</b>（0.1 % 端）一路走到 <b>1724／2660</b>（10 % 端，÷组内半宽则是 646.40 与 824.32）⇒ 低噪声端 z＜1：换形状不显著；高噪声端 z≫1 且峰已贴阶梯下端</td><td>那不是先验变重要，是后验<b>塌回默认模型</b>：散布趋 0 时任何偏差按 σ 计都爆表，z 由显著性变成警报</td></tr></tbody></table>' +
    '\n<h2>这一章能带走的两条纪律</h2>' +
    '<p><b>第一条：能算的恒等式要算尽，剩下的才交给抽样。</b>本站把三条恒等式全立住了——fᵀA⁻¹f 的两条通路（1.02×10⁻¹¹）、ln det 的三件相加（1.43×10⁻¹⁵）、全方差定律的组内＋组间（对抽样 2.34 个标准误）——而抓住的那两个错都<b>不在</b>恒等式里：一次是抽样解了 L w＝z 而不是 Lᵀw＝z（偏 <b>2373 倍</b>，两条恒等式照样全绿），一次是把比值型量的“sd”当成可报的量（它的方差按构造不存在）。这两件事的共同点是：<b>它们都不会报错</b>。所以量具必须包含“拿抽样对解析”这一格，而且要先用一个反向对照证明这条判据抓得住错——本页故意保留了前向回代那一档，就为了看见它偏多远。</p>' +
    '<p><b>第二条：把 α 交出去之后，要盯着它什么时候把话收回去。</b>证据对 α 的判断本身是有后验的（1.18±0.16 dex），而它随数据质量移动的方向很反直觉：噪声越大，证据越要把 α 压小、让解<b>贴回默认模型</b>。这不是“先验变合理”，这是<b>数据已经放弃表态</b>。区分这两者的办法就是本页第四条读数：把沿阶梯的 log₁₀u 与同一个阶梯上的 z 并排放——1.46 与 0.13 同框是“数据在做主”，−5.37△ 与 1724 同框是“先验在自言自语”。<b>z 分数不需要真值，这是它的价值；z 分数不需要真值，这也是它的危险。</b></p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① 非负性：本站用的是高斯近似，所以“100 % 格点为负”是<b>模型的代价</b>而不是 bug。<b>这笔债已由第 22 章还</b>：把 S≥0 当成约束写进同一个高斯近似，量到“解只挪 1.19 个 σ、质量还剩 99.48 %、重心反而从 −0.67 % 准到 −0.072 %，但正象限是 10⁻¹² 量级的事件”，而可行集细成一根针（见 <a href="chapter-22.html">第 22 章</a>）。MaxEnt 型熵先验那一族仍然没走：它连 fᵀA⁻¹f 的闭式都不要，本章三条恒等式全部失效。② α 的边缘化用的是 25 档×0.25 dex 的阶梯数值积分，峰贴边时只能报“上界”；解析地把 u 积分到无穷需要超几何先验那一族，本站没换。③ 数据这一侧仍然当它是<b>精确输入</b>：虚时点由有限 P 颗珠子给出时自带 1/P² 亏缺（16 章那本账），两层误差叠加没量。④ 重心与宽度是<b>同一把尺</b>（56 点窗上的归一化测度矩）下的两个读数，窗口高端截断那笔账 20 章已经归因（∝γ 一次方、被求积误差部分相消），本页没有重新拆。⑤ 单峰洛伦兹线之外的形状（连续谱带边、Ohmic 浴）里“宽度”这个量本身要先定义，那条路上 Froissart 双极点才可能真的挂上名字，本站不越这条线。</p>',
  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let w0 = W021(cfg.w === undefined ? 20 : cfg.w);
    let gam = 1e-4 + (cfg.gam === undefined ? 20 : cfg.gam) * 2e-5;
    let MM = Math.max(1, Math.round(cfg.M === undefined ? 24 : cfg.M));
    let eps = (cfg.ns === undefined ? 1 : cfg.ns) / 100;
    let TT = Math.max(40, Math.round(cfg.T === undefined ? 300 : cfg.T));
    let kind = Math.max(0, Math.min(1, Math.round(cfg.sh === undefined ? 1 : cfg.sh)));
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—', fx = (v, d) => isFinite(v) ? v.toFixed(d) : '—';
    const lg = a => a.map(v => Math.log10(Math.max(1e-300, v)));
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const lo20 = (w, c, g) => AM.RS.lore(w, c, g);
    const sTrue = () => GR9.map(w => lo20(w, w0, gam));
    const truMom = () => AM.RS.moment(sTrue(), GR9);
    /* ---------- 数据、默认模型、α 阶梯（与 19/20 章共用 GR9/DA9 那把尺） ---------- */
    const Kmat = q => AM.RS.matK(TT, q, GR9, DA9);
    function matData(q, e, seed) {
      const K = Kmat(q), s = sTrue(), y = K.map(r => r.reduce((a, b, j) => a + b * s[j], 0));
      if (!e) return y; const r = AM.rng(seed);
      return y.map(v => { const u = Math.max(1e-12, r.u()), q2 = r.u(); return v * (1 + e * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q2)); }); }
    const shapeOf = k => k ? GR9.map(w => lo20(w, w0, 20 * gam)) : GR9.map(() => 1);
    function scaledM(shape, y, q) { const K = Kmat(q); let num = 0, den = 0;
      for (let i = 0; i < q; i++) { let ks = 0; for (let j = 0; j < NA9; j++) ks += K[i][j] * shape[j]; if (ks > 0) { num += y[i] / ks; den++; } }
      const c = den ? num / den : 1; return shape.map(v => Math.max(1e-300, c * v)); }
    function nrm(r, k) { const a = new Float64Array(k); for (let j = 0; j < k; j++) { const u = Math.max(1e-12, r.u()), v = r.u(); a[j] = Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); } return a; }
    function drawOf(P, r) { const w = P.L.tsolve(nrm(r, P.m.length)); return P.mu.map((v, j) => v + w[j]); }
    /* 一整套 α 阶梯：每档算证据 lnZ、后验（均值＋抽样），再用 Jeffreys 权重边缘化。
       权重除的是 t 不是 u：α＝t²m₀、p(α)∝1/α ⇒ p(t)∝1/t。写成 1/u 会把峰位挪半个 dex。 */
    function marg(q, e, seed, kd, nd) {
      const K = Kmat(q), y = matData(q, e, seed), m = scaledM(shapeOf(kd === undefined ? kind : kd), y, q);
      const sig = y.map(v => Math.max(1e-300, (e || 1e-8) * v)), rows = [];
      for (const t of TU21) {
        const al = t * t * m[0], g = AM.RS.evOf(K, y, m, al, sig), P = AM.RS.postOf(K, y, m, al, sig);
        if (!g || !P) { rows.push({ t: t, al: al, bad: true, w: 0 }); continue; }
        const r = AM.rng(seed + Math.round(t * 1e6)), cen = [], sd = []; let neg = 0, nondef = 0;
        for (let it = 0; it < (nd === undefined ? ND21 : nd); it++) {
          const S = drawOf(P, r); let f = false; for (let j = 0; j < NA9; j++) if (S[j] < 0) { f = true; break; } if (f) neg++;
          const mo = AM.RS.moment(S, GR9); if (isFinite(mo.c)) cen.push(mo.c); else nondef++; if (isFinite(mo.sd)) sd.push(mo.sd); }
        rows.push({ t: t, al: al, logZ: g.logZ, P: P, mu: P.mu, map: Array.from(g.map), neg: neg / Math.max(1, nd === undefined ? ND21 : nd), nondef: nondef, cen: cen, sdv: sd, mom: AM.RS.moment(P.mu, GR9) });
      }
      const mx = Math.max.apply(null, rows.map(r => isFinite(r.logZ) ? r.logZ : -Infinity));
      let zz = 0; for (const r of rows) { r.w = isFinite(r.logZ) ? Math.exp(r.logZ - mx) / r.t : 0; zz += r.w; }
      for (const r of rows) r.w /= (zz || 1);
      let ml = 0, vl = 0; for (const r of rows) if (r.w > 0) { const l = Math.log10(r.t); ml += r.w * l; }
      for (const r of rows) if (r.w > 0) { const l = Math.log10(r.t); vl += r.w * (l - ml) ** 2; }
      const ends = rows.filter(r => isFinite(r.logZ)).map(r => r.logZ);
      const good = rows.filter(r => !r.bad);
      /* best 只在算得出的档里挑：从 rows[0] 起算会把"全 bad 的首档"当基准，此后 isFinite(undefined) 恒假 ⇒ 峰永远留在坏档上 */
      const best = good.length ? good.reduce((a, r) => r.logZ > a.logZ ? r : a, good[0]) : null;
      /* 峰贴边＝阶梯够不着：下端贴边意味着证据要的 α 比 u＝1e-6 还紧（后验已被先验接管），此时 log₁₀u 只是上界 */
      const gi = good.length ? rows.indexOf(best) : -1, i0 = rows.indexOf(good[0] || null), i1 = rows.indexOf(good[good.length - 1] || null);
      const edge = best ? (gi <= i0 ? -1 : gi >= i1 ? 1 : 0) : NaN;
      return { rows: rows, y: y, m: m, sig: sig, K: K, q: q, logU: 2 * ml, sdLogU: 2 * Math.sqrt(vl), alpha: Math.pow(10, 2 * ml) * m[0], m0: m[0], best: best, edge: edge,
        natLo: isFinite(mx) ? mx - (rows[0] && isFinite(rows[0].logZ) ? rows[0].logZ : -Infinity) : NaN,
        natHi: isFinite(mx) ? mx - (rows[rows.length - 1] && isFinite(rows[rows.length - 1].logZ) ? rows[rows.length - 1].logZ : -Infinity) : NaN }; }
    /* 重心＝ΣωS/ΣS 是**两个 signed 高斯功能量的比**，宽度同理 ⇒ 它的方差按构造不存在（分母会过零）。
       所以这一档只有线性功能量（总强度、一阶矩）配得上"解析方差 vs 抽样方差"的恒等式；
       比值型量一律改用分位数（中位数、68 % 半宽、四分位距），并把重尾本身量出来。 */
    function qtl(a, p) { if (!a) return NaN; const s = a.filter(v => isFinite(v));    /* NaN 混进 sort 会把顺序打乱：分位数就整个作废（档 3 实测踩过） */
      if (s.length < 2) return NaN; s.sort((x, y) => x - y); const i = p * (s.length - 1), k = Math.floor(i);
      return s[k] + (i - k) * (s[Math.min(s.length - 1, k + 1)] - s[k]); }
    function rob(a) { const md = qtl(a, .5), lo = qtl(a, .16), hi = qtl(a, .84), l9 = qtl(a, .025), h9 = qtl(a, .975), iqr = qtl(a, .75) - qtl(a, .25);
      return { med: md, hw: Math.max(md - lo, hi - md), lo68: lo, hi68: hi, lo95: l9, hi95: h9, iqr: iqr,
        tail: (qtl(a, .99) - md) / (iqr || 1e-300), n: a.length }; }
    function linDecomp(rows, f) {                              /* 线性功能：within 解析（fᵀA⁻¹f）、between 由后验均值精确给出 */
      const g = rows.filter(r => r.P); if (!g.length) return null; const gw = g.reduce((a, r) => a + r.w, 0);
      let grand = 0, wi = 0, v = []; for (const r of g) { const x = r.P.L.solve(f); let fm = 0, vv = 0;
        for (let j = 0; j < f.length; j++) { fm += f[j] * r.mu[j]; vv += f[j] * x[j]; } v.push(fm); grand += r.w * fm; wi += r.w * vv; }
      grand /= gw; wi /= gw; let be = 0; for (let i = 0; i < g.length; i++) be += g[i].w * (v[i] - grand) ** 2; be /= gw;
      return { mean: grand, within: Math.sqrt(wi), between: Math.sqrt(be), sum: Math.sqrt(wi + be) }; }
    function robDecomp(rows, which) {                          /* 非线性功能：只用每档的中位数与 68 % 半宽（有界 ⇒ 不被尾臂绑架） */
      const g = rows.filter(r => r.w > 1e-8 && r[which] && r[which].length > 8); if (g.length < 2) return null;
      const gw = g.reduce((a, r) => a + r.w, 0); let gm = 0, wi = 0;
      for (const r of g) { r._md = qtl(r[which], .5); r._hw = rob(r[which]).hw; gm += r.w * r._md; wi += r.w * r._hw; }
      gm /= gw; let be = 0; for (const r of g) be += r.w * (r._md - gm) ** 2; be = Math.sqrt(be / gw);
      return { mean: gm, within: wi / gw, between: be, sum: Math.sqrt((wi / gw) ** 2 + be * be) }; }
    function mixStats(rows, r, n) {                            /* 先按权重抽 α、再从该档的后验抽一条谱：一次拿到四个量 */
      const g = rows.filter(x => x.w > 0); if (!g.length) return null; const cdf = []; let a = 0;
      for (const x of g) { a += x.w; cdf.push(a); }
      const f1 = [], fw = [], cen = [], sd = [], cnt = new Array(g.length).fill(0); let nondef = 0, far = 0;
      for (let it = 0; it < n; it++) { const u = r.u() * a; let k = 0; while (k < g.length - 1 && u > cdf[k]) k++; cnt[k]++;
        const w = g[k].P.L.tsolve(nrm(r, NA9)); let s1 = 0, sw = 0; const S = new Float64Array(NA9);
        for (let j = 0; j < NA9; j++) { const v = g[k].mu[j] + w[j]; S[j] = v; s1 += v; sw += v * GR9[j]; }
        const c = s1 > 1e-300 ? sw / s1 : NaN; let vv = 0; if (isFinite(c)) for (let j = 0; j < NA9; j++) vv += S[j] * (GR9[j] - c) ** 2;
        f1.push(s1); fw.push(sw); cen.push(c); sd.push(isFinite(c) && vv > 0 ? Math.sqrt(vv / s1) : NaN);
        if (!isFinite(c)) nondef++; }
      const md = qtl(cen.filter(isFinite), .5), hw = rob(cen.filter(isFinite)).hw;
      for (const v of cen) if (isFinite(v) && Math.abs(v - md) > 3 * hw) far++;
      return { f1, fw, cen, sd, cnt, nondef, far, n }; }
    function mixSpectra(rows, r, n) { const g = rows.filter(x => x.w > 0); if (!g.length) return []; const cdf = []; let a = 0;
      for (const x of g) { a += x.w; cdf.push(a); } const out = [];
      for (let it = 0; it < n; it++) { const u = r.u() * a; let k = 0; while (k < g.length - 1 && u > cdf[k]) k++; out.push(drawOf(g[k].P, r)); }
      return out; }
    function hist(vals, lo, hi, nb) { const h = new Array(nb).fill(0); for (const v of vals) if (isFinite(v) && v >= lo && v <= hi) h[Math.min(nb - 1, Math.floor((v - lo) / (hi - lo) * nb))]++; return h; }
    const fMass = GR9.map(() => 1), fMom = GR9.slice();
    const S = { rows: [], n: 0, done: false };
    const ladder = () => gear === 0 ? MW21 : gear === 1 ? TU21 : gear === 2 || gear === 4 ? NZ21 : MW21;
    const MG = {};                                       /* 同一组 (q,噪声,默认) 的阶梯算一次就够 */
    function cached(q, e, seed, kd, nd) { const k = q + '|' + e + '|' + seed + '|' + kd + '|' + nd; if (!MG[k]) MG[k] = marg(q, e, seed, kd, nd); return MG[k]; }
    function tick() {
      if (S.n >= ladder().length) { S.done = true; return; }
      if (gear === 0) {
        const q = MW21[Math.min(S.n, MW21.length - 1)], mg = cached(q, eps, 7, kind), b = mg.best;
        if (!b) { S.rows.push({ q: q, mg: mg, dead: true }); S.n++; if (S.n >= ladder().length) S.done = true; return; }
        const pv = AM.RS.postVar(b.P, fMom), r = AM.rng(909), vals = [];
        for (let it = 0; it < NS21; it++) { const w = b.P.L.tsolve(nrm(r, NA9)); let s = 0; for (let j = 0; j < NA9; j++) s += fMom[j] * (b.P.mu[j] + w[j]); vals.push(s); }
        const mv = vals.reduce((a, x) => a + x, 0) / vals.length, sv = vals.reduce((a, x) => a + (x - mv) ** 2, 0) / (vals.length - 1);
        const se = pv.direct * Math.sqrt(2 / (NS21 - 1));
        S.rows.push({ q: q, mg: mg, pv: pv, samp: sv, rel: Math.abs(sv / pv.direct - 1), seUnit: Math.abs(sv - pv.direct) / se,
          ldRel: Math.abs(pv.ldA - (pv.ldC - pv.ldD - pv.ldS)) / Math.abs(pv.ldA || 1), rank: AM.RS.rankOf(AM.RS.svOf(AM.RS.matK(TT, q, GR9, DA9))), neg: b.neg });
      } else if (gear === 1) {
        const mg = cached(MM, eps, 7, kind); S.mg = mg; S.rows = mg.rows.slice(0, Math.min(S.n + 1, mg.rows.length)); S.n = S.rows.length;
      } else if (gear === 2) {
        const e = NZ21[Math.min(S.n, NZ21.length - 1)], mg = cached(MM, e, 7, kind), mx = mixStats(mg.rows, AM.rng(5511), 700);
        if (!mx) { S.n++; return; }
        const lin = { mass: linDecomp(mg.rows, fMass), mom: linDecomp(mg.rows, fMom) };
        const sdOf = a => { const b = a.filter(isFinite); const m = b.reduce((x, y) => x + y, 0) / b.length; return Math.sqrt(b.reduce((x, y) => x + (y - m) ** 2, 0) / (b.length - 1)); };
        const sesd = a => { const m = a.reduce((x, y) => x + y, 0) / a.length, m2 = a.reduce((x, y) => x + (y - m) ** 2, 0) / a.length,
          m4 = a.reduce((x, y) => x + (y - m) ** 4, 0) / a.length, kap = m4 / (m2 * m2 || 1e-300);
          return Math.sqrt(Math.max(0, (kap - 1) / (4 * a.length))) * Math.sqrt(m2); };   /* se(sd)≈√((κ−1)/4n)·sd：峰度不报出来，这条核对就没有含义 */
        lin.mass.tot = sdOf(mx.f1); lin.mass.se = sesd(mx.f1); lin.mom.tot = sdOf(mx.fw); lin.mom.se = sesd(mx.fw);
        S.rows.push({ e: e, mg: mg, lin: lin, dc: robDecomp(mg.rows, 'cen'), ds: robDecomp(mg.rows, 'sdv'),
          rc: rob(mx.cen), rs: rob(mx.sd), nondef: mx.nondef, far: mx.far, n: mx.n });
      } else if (gear === 3) {
        const q = MW21[Math.min(S.n, MW21.length - 1)], mg = cached(q, eps, 7, kind), mx = mixStats(mg.rows, AM.rng(6160), 700), tr = truMom();
        if (!mx) { S.n++; return; }
        const A2 = rob(mx.cen), B2 = rob(mx.sd), hiS = 3 * tr.sd, hiC = 4 * 1e-4;
        S.rows.push({ q: q, mg: mg, cen: A2, sd: B2, tr: tr, lin: linDecomp(mg.rows, fMass),
          hc: hist(mx.cen, w0 - hiC, w0 + hiC, 26), hs: hist(mx.sd.filter(isFinite), 0, hiS, 26),
          hsLo: 0, hsHi: hiS, hcLo: w0 - hiC, hcHi: w0 + hiC, hlab: '宽度（归一化测度的 sd，0…3×真值）',
          nondef: mx.nondef, n: mx.n, sdTr: mx.sd.filter(isFinite).length });
      } else {
        const e = NZ21[Math.min(S.n, NZ21.length - 1)];
        const A = cached(MM, e, 7, 1, 12), B = cached(MM, e, 7, 0, 12);
        const mA = mixStats(A.rows, AM.rng(777), 320), mB = mixStats(B.rows, AM.rng(777), 320);
        const dcA = robDecomp(A.rows, 'cen'), dsA = robDecomp(A.rows, 'sdv'), dcB = robDecomp(B.rows, 'cen'), dsB = robDecomp(B.rows, 'sdv');
        if (!mA || !mB || !dcA || !dsA || !dcB || !dsB) { S.n++; return; }
        const rA = rob(mA.cen), rB = rob(mB.cen), sA = rob(mA.sd), sB = rob(mB.sd);
        const wavg = (rows, k) => { let s = 0, w = 0; for (const r of rows) if (r.w > 1e-8) { s += r.w * r[k]; w += r.w; } return s / (w || 1); };
        /* 位移取两族边缘化后的中位数之差、分母用本族自己的 68 % 半宽：比值的方差不存在，"÷sd"在这两栏是空话。
           对照的 zcW／zwW 用"只含数据"的组内半宽（各档 68 % 半宽的加权平均），两者都报才看得清换了分母会不会翻结论。 */
        let lb = 0; { const P = A.best.P; for (let j = 0; j < NA9; j++) { const e2 = new Float64Array(NA9); e2[j] = 1;
          const sd = Math.sqrt(Math.max(0, P.L.solve(e2)[j])); lb = Math.max(lb, 0.5 * (1 - AM.erf(P.mu[j] / (sd * Math.SQRT2))) * (sd > 0 ? 1 : 0)); } }
        S.rows.push({ e: e, A: A, B: B, mg: A, dcA: dcA, dsA: dsA, dcB: dcB, dsB: dsB,
          negA: wavg(A.rows, 'neg'), negB: wavg(B.rows, 'neg'), lb: lb,
          zc: Math.abs(rA.med - rB.med) / rA.hw, zw: Math.abs(sA.med - sB.med) / sA.hw,
          zcW: Math.abs(rA.med - rB.med) / dcA.within, zwW: Math.abs(sA.med - sB.med) / dsA.within,
          cenA: rA.med, cenB: rB.med, sdA: sA.med, sdB: sB.med, hwC: rA.hw, hwS: sA.hw,
          covC: rA.lo95 <= truMom().c && truMom().c <= rA.hi95,
          covS: sA.lo95 <= truMom().sd && truMom().sd <= sA.hi95, tr: truMom() });
      }
      S.n++; if (S.n >= ladder().length) S.done = true;
    }
    function strip(ctx, W, H) {
      const L = ladder();
      ctx.fillStyle = '#0e1728'; ctx.fillRect(0, 0, W, H);
      ctx.strokeStyle = C.axis; ctx.strokeRect(0.5, 0.5, W - 1, H - 1);
      txt(ctx, 6, 7, GM21[gear], C.amber); let x = 6, yy = 20;
      const lab = (i, got) => gear === 1 ? 'u=' + ex(L[i] * L[i], 0) : gear === 3 ? 'M=' + L[i] : gear === 0 ? 'M=' + L[i] : (L[i] * 100).toFixed(1) + '%';
      for (let i = 0; i < L.length; i++) {
        const t = lab(i, i < (gear === 1 ? S.n : S.n));
        ctx.fillStyle = i < S.n ? C.cyan : '#2b4777'; ctx.fillRect(x, yy - 3, 6, 8);
        txt(ctx, x + 9, yy - 2, t, i < S.n ? C.text : '#41597f'); x += 9 + t.length * 6.4 + 12;
        if (x > W - 90) { x = 6; yy += 12; } }
      txt(ctx, W - 6, 7, 'ω₀=' + ex(w0, 3) + '　γ=' + ex(gam, 2) + '　M=' + MM + '　T=' + TT + ' K　' + (kind ? '宽线默认' : '平坦默认') + '　噪声 ' + (eps * 100).toFixed(1) + ' %', C.text, 'right');
    }
    function panels(ctx, W, H) {
      const top = 44, pw = Math.round(W * 0.57), ph = H - top, r2 = W - pw;
      const A = { l: 46, t: top + 26, r: 12, b: 30 };
      const cur = () => gear === 1 ? (S.mg || cached(MM, eps, 7, kind)) : S.rows.length ? S.rows[S.rows.length - 1].mg : cached(MM, eps, 7, kind);
      txt(ctx, 8, top + 4, ['真谱（琥珀虚）／默认模型 m（紫点）／该 α 下的后验均值（青实）与 μ±1 个逐格后验 sd（粉虚）',
        'lnZ(t)−max（青，左轴）与边缘化权重 w(t)（紫，右轴）：两条都在 log₁₀u 上',
        '给定 α 的抽样：四根柱＝位置/宽度各自的组内（青）与组间（紫）sd，纵轴 log10',
        '宽度的后验直方图（按权重混合抽样）：琥珀竖线＝同尺真值',
        '抽样带：40 条谱（青＝全正，紫＝含负）· 负值区涂红 · 后验均值（青实）· 真谱（琥珀虚）'][gear], C.text);
      const tr = sTrue(), mg = cur(), bx = pw + 8, bw = W - bx - 6;
      if (!mg.best) {                                        /* 25 档全不可解（噪声 0 % 且先验又紧）：把话说出来，不画空图 */
        txt(ctx, 8, top + 60, '这一组旋钮下证据阶梯 25 档都解不出后验（A 遇到非正主元）：把噪声从 0 % 抬到 ≥0.1 % 或加大 u 的可行范围。', C.red);
        AM.plot(ctx, pw, ph, A, [{ x: GR9, y: tr.map(v => v / Math.max.apply(null, tr)), color: C.amber, dash: [5, 4], label: '真谱', row: 0 }], { x0: GR9[0], x1: GR9[NA9 - 1], y0: -0.1, y1: 1.15, xlabel: '只剩真谱可画' });
      } else if (gear === 0 || gear === 4) {
        const b = mg.best, sc0 = Math.max.apply(null, b.mu.map(x => Math.abs(x))) || 1;
        if (gear === 0) {
          const sc = AM.plot(ctx, pw, ph, A, [{ x: GR9, y: tr.map(v => v / Math.max.apply(null, tr)), color: C.amber, dash: [5, 4], label: '真谱', row: 0 },
            { x: GR9, y: mg.m.map(v => v / (Math.max.apply(null, mg.m) || 1)), color: C.purple, dash: [2, 3], label: '默认模型 m', row: 1 },
            { x: GR9, y: b.mu.map(v => v / sc0), color: C.cyan, label: '后验均值 μ（α=' + ex(b.al, 1) + '）', row: 2 }], { x0: GR9[0], x1: GR9[NA9 - 1], y0: -0.3, y1: 1.15, xlabel: 'ω（候选格）　纵轴：各自的归一化形状（μ 那条除以自己的峰值）' });
          const up = [], dn = [];                                     /* 逐格 sd＝√(A⁻¹)ⱼⱼ：A⁻¹eⱼ 的第 j 元就是它，p 次求解拿全对角 */
          for (let j = 0; j < NA9; j++) { const e = new Float64Array(NA9); e[j] = 1; const s = Math.sqrt(Math.max(0, b.P.L.solve(e)[j])); up.push((b.mu[j] + s) / sc0); dn.push((b.mu[j] - s) / sc0); }
          ctx.strokeStyle = C.pink; ctx.setLineDash([3, 3]); ctx.beginPath();
          for (let j = 0; j < NA9; j++) { const px = sc.X(GR9[j]); if (j === 0) ctx.moveTo(px, sc.Y(up[j])); else ctx.lineTo(px, sc.Y(up[j])); }
          for (let j = NA9 - 1; j >= 0; j--) ctx.lineTo(sc.X(GR9[j]), sc.Y(dn[j])); ctx.closePath(); ctx.stroke(); ctx.setLineDash([]);
        } else {
          const r = AM.rng(3131), mix = mixSpectra(mg.rows, r, 40);
          let lo = 0, hi = Math.max.apply(null, tr); for (const S2 of mix) for (const v of S2) { if (v < lo) lo = v; if (v > hi) hi = v; }
          const sc = AM.plot(ctx, pw, ph, A, [{ x: GR9, y: tr.map(v => v / hi), color: C.amber, dash: [5, 4], label: '真谱', row: 0 },
            { x: GR9, y: mg.best.mu.map(v => v / hi), color: C.cyan, label: '后验均值', row: 1 }], { x0: GR9[0], x1: GR9[NA9 - 1], y0: lo / hi, y1: 1.08, xlabel: 'ω（候选格）　纵轴按全局最高值归一（含抽样上尾）' });
          for (const S2 of mix) { ctx.strokeStyle = S2.some(v => v < 0) ? C.purple : C.green; ctx.globalAlpha = 0.22; ctx.beginPath();
            for (let j = 0; j < NA9; j++) { const px = sc.X(GR9[j]), py = sc.Y(S2[j] / hi); if (j === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py); } ctx.stroke(); }
          ctx.globalAlpha = 0.1; ctx.fillStyle = C.red; const yz = sc.Y(0); ctx.fillRect(A.l, yz, pw - A.l - A.r, ph - A.b - yz); ctx.globalAlpha = 1;
        }
      } else if (gear === 1) {
        const rr = mg.rows, mx = Math.max.apply(null, rr.map(r => isFinite(r.logZ) ? r.logZ : -Infinity));
        const wmax = Math.max.apply(null, rr.map(r => r.w)) || 1, xu = lg(rr.map(r => r.t * r.t));
        const sc = AM.plot(ctx, pw, ph, A, [{ x: xu, y: rr.map(r => isFinite(r.logZ) ? (r.logZ - mx) / Math.abs(mx || 1) : NaN), color: C.cyan, label: 'lnZ−max（÷|lnZ|max）', row: 0 }],
          { x0: -6, x1: 6, y0: -1.1, y1: 0.15, xlabel: 'log₁₀u（u＝α/m₀）　青＝证据曲线（已归一），紫柱＝边缘化权重' });
        for (let i = 0; i < rr.length; i++) { const x = sc.X(xu[i]), h = (ph - A.t - A.b) * rr[i].w / wmax * 0.9;
          ctx.fillStyle = C.purple; ctx.globalAlpha = 0.45; ctx.fillRect(x - 3, sc.Y(0.15) - h + (ph - A.t - A.b) * 0, 6, h); ctx.globalAlpha = 1; }
        txt(ctx, A.l + 4, A.t + 4, '紫柱从纵轴 0 线向上画（此处 0 线即 lnZ＝max 那一条）', '#41597f');
      } else if (gear === 2) {
        const row = S.rows[S.rows.length - 1];
        if (row && row.dc && row.ds) {
          const bars = [['重心 组内', row.dc.within, C.cyan], ['重心 组间', row.dc.between, C.purple], ['宽度 组内', row.ds.within, C.cyan], ['宽度 组间', row.ds.between, C.purple]];
          const ys = bars.map(b2 => Math.log10(Math.max(1e-300, b2[1]))), ylo = Math.min.apply(null, ys) - 0.7, yhi = Math.max.apply(null, ys) + 0.7;
          const sc = AM.plot(ctx, pw, ph, A, [{ x: [0, 4], y: [ylo, ylo], color: C.axis }], { x0: 0, x1: 4, y0: ylo, y1: yhi, xlabel: '噪声 ' + fx(row.e * 100, 1) + ' % 那档：四根柱（log10 散布），青＝组内、紫＝组间' });
          for (let i = 0; i < 4; i++) { const x = sc.X(i * 0.9 + 0.55), y = sc.Y(ys[i]), y0 = sc.Y(ylo);
            ctx.fillStyle = bars[i][2]; ctx.globalAlpha = i % 2 ? 0.5 : 1; ctx.fillRect(x - 18, y, 36, y0 - y); ctx.globalAlpha = 1;
            txt(ctx, x - 18, y - 13, ex(bars[i][1], 2), bars[i][2]); txt(ctx, x - 18, y0 + 3, bars[i][0], C.text); }
          txt(ctx, A.l + 4, A.t + 3, '这两栏是分位数版（68 % 半宽、中位数的组间 RMS）⇒ 没有平方和恒等式；恒等式在下方 A/B 的线性栏', C.green);
          txt(ctx, A.l + 4, A.t + 15, '重心无从定义（总质量≤0）＝' + row.nondef + '/' + row.n + ' 条；落在 3 个半宽外＝' + row.far + ' 条 ⇒ 比值分布的重尾', C.amber);
        } else { const mgc = cur(), rr = mgc.rows, mx = Math.max.apply(null, rr.map(r => isFinite(r.logZ) ? r.logZ : -Infinity));
          AM.plot(ctx, pw, ph, A, [{ x: lg(rr.map(r => r.t * r.t)), y: rr.map(r => isFinite(r.logZ) ? r.logZ - mx : NaN), color: C.cyan }], { x0: -6, x1: 6, xlabel: '等这一档算完才有柱：lnZ(t)−max 先占位' }); }
      } else {
        const row = S.rows[S.rows.length - 1];
        if (row && row.hs) {
          const bm = Math.max.apply(null, row.hs) || 1, bt = Math.min(25, Math.max(0, (row.tr.sd - row.hsLo) / (row.hsHi - row.hsLo) * 25));
          AM.plot(ctx, pw, ph, A, [{ x: row.hs.map((v, i) => i), y: row.hs, color: C.cyan, label: '频数', row: 0 },
            { x: [bt, bt], y: [0, bm], color: C.amber, dash: [5, 4], label: '同尺真值', row: 1 }], { x0: 0, x1: 25, y0: 0, y1: bm * 1.15, xlabel: row.hlab + '　26 桶（按权重混合 α 抽 ' + row.n + ' 条，其中 ' + row.sdTr + ' 条宽度可定义）' });
        } else { const mgc = cur(), mu0 = (mgc.best || { mu: mgc.m }).mu;
          AM.plot(ctx, pw, ph, A, [{ x: GR9, y: mu0.map(v => v / (Math.max.apply(null, mu0.map(x => Math.abs(x))) || 1)), color: C.cyan }], { x0: GR9[0], x1: GR9[NA9 - 1], y0: -0.3, y1: 1.15, xlabel: '等这一档算完才有直方图：先验均值形状先占位' }); }
      }
      ctx.fillStyle = '#0a1220'; ctx.fillRect(bx, top + 26, bw, ph - top - 56); ctx.strokeStyle = C.axis; ctx.strokeRect(bx + .5, top + 26.5, bw - 1, ph - top - 56);
      const dn = AM.RS.svOf(AM.RS.matK(TT, MM, GR9, DA9)), rowsT = [
        ['n＝数据条数', String(MM)], ['p＝候选维数', String(NA9)], ['有效秩(1e-6)', String(AM.RS.rankOf(dn))],
        ['σ₁/σ₀（核）', ex(dn[0] ? dn[Math.min(dn.length - 1, 2)] / dn[0] : NaN, 3)],
        ['ν₁=2πk_BT', ex(2 * Math.PI * TT * AM.PQ.KB, 3)],
        ['ν 高于窗的点', String(Math.max(0, MM - 1 - Math.floor(GR9[NA9 - 1] / (2 * Math.PI * TT * AM.PQ.KB))))]];
      let ty = top + 32;
      for (const kv of rowsT) { txt(ctx, bx + 6, ty, kv[0], C.text); txt(ctx, W - 12, ty, kv[1], C.cyan, 'right'); ty += 14; }
      ty += 4; txt(ctx, bx + 6, ty, 'α 阶梯（权重＞2 %）：', C.amber); ty += 14;
      const tops = mg.rows.filter(x => x.w > 0.02).sort((a, b2) => b2.w - a.w).slice(0, 6);
      for (const r of tops) { txt(ctx, bx + 6, ty, 'u=' + ex(r.t * r.t, 1) + '　w=' + fx(r.w, 3)); txt(ctx, W - 12, ty, 'lnZ=' + fx(r.logZ, 1), C.text); ty += 13; }
      if (!tops.length) { txt(ctx, bx + 6, ty, '（还没有权重＞2 % 的档）', C.text); ty += 13; }
      txt(ctx, bx + 6, ph - 24, 'log₁₀u＝' + fx(mg.logU, 2) + ' ± ' + fx(mg.sdLogU / 2, 2) + '（1σ）', C.green);
      txt(ctx, bx + 6, ph - 11, '⇒ 先验 sd＝m 的 ' + fx(Math.pow(10, mg.logU / 2), 1) + ' 倍', C.text);
    }
    function draw(ctx, W, H) { strip(ctx, W, 34); panels(ctx, W, H - 34); }
    function chart(ctx, W, H) {
      const hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 10, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true }, Cc = { l: 10, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      const rows = S.rows.filter(r => r);
      if (gear === 0) {
        if (!rows.length) return;
        AM.plot(ctx, W, H, A, [{ x: rows.map((v, i) => i), y: lg(rows.map(r => Math.abs(r.pv.direct / r.pv.wood - 1) || 1e-17)), color: C.cyan, label: '|p×p − Woodbury|/相对', row: 0 },
          { x: rows.map((v, i) => i), y: lg(rows.map(r => Math.abs(r.ldRel) || 1e-17)), color: C.purple, dash: [4, 4], label: 'ln det 三件之差/|ln det A|', row: 1 }], { xlabel: 'M 阶梯：两条通路各自的相对偏差（log10）', y0: -16, y1: 1 });
        AM.plot(ctx, W, H, B, [{ x: rows.map((v, i) => i), y: rows.map(r => r.seUnit), color: C.green, label: '抽样方差 vs 解析（MC 标准误）', row: 0 },
          { x: rows.map((v, i) => i), y: rows.map(() => 5), color: C.amber, dash: [3, 3], label: '5 个标准误', row: 1 }], { xlabel: 'M 阶梯：2000 条抽样的方差', y0: 0, y1: 8 });
        AM.plot(ctx, W, H, Cc, [{ x: rows.map((v, i) => i), y: rows.map(r => r.rank), color: C.cyan }, { x: rows.map((v, i) => i), y: rows.map(r => r.q), color: C.purple, dash: [4, 4] }],
          { xlabel: '有效秩（青）与 n=M（紫虚）：数据的上限', y0: 0, y1: 34 });
        AM.plot(ctx, W, H, D, [{ x: rows.map((v, i) => i), y: rows.map(r => 100 * r.neg), color: C.red }], { xlabel: '证据选出的 α 下：后验均值的负分量比例（%）', y0: 0, y1: 50 });
      } else if (gear === 1) {
        const mg = S.mg || cached(MM, eps, 7, kind), rr = mg.rows;
        const mx = Math.max.apply(null, rr.map(r => isFinite(r.logZ) ? r.logZ : -Infinity));
        AM.plot(ctx, W, H, A, [{ x: lg(rr.map(r => r.t * r.t)), y: rr.map(r => (isFinite(r.logZ) ? r.logZ - mx : NaN)), color: C.cyan, label: 'lnZ − max', row: 0 },
          { x: lg(rr.map(r => r.t * r.t)), y: lg(rr.map(r => r.w * 1e6 || 1e-12)), color: C.purple, dash: [4, 4], label: 'w(t)×10⁶', row: 1 }], { xlabel: 'log₁₀u＝log₁₀(α/m₀)：证据与 Jeffreys 权重', y0: -60, y1: 5 });
        const wmax = Math.max.apply(null, rr.map(r => r.w));
        AM.plot(ctx, W, H, B, [{ x: lg(rr.map(r => r.t * r.t)), y: rr.map(r => r.w / (wmax || 1)), color: C.green, fill: true }], { xlabel: 'α 的后验分布（归一化权重）', y0: 0, y1: 1.2 });
        const tr = truMom();
        AM.plot(ctx, W, H, Cc, [{ x: lg(rr.map(r => r.t * r.t)), y: rr.map(r => r.mom ? r.mom.c : NaN), color: C.cyan, label: '重心', row: 0 },
          { x: lg(rr.map(r => r.t * r.t)), y: rr.map(() => tr.c), color: C.amber, dash: [5, 4], label: '真值', row: 1 }], { xlabel: '重心随 α（同一条尺）', y0: tr.c * 0.9, y1: tr.c * 1.1 });
        AM.plot(ctx, W, H, D, [{ x: lg(rr.map(r => r.t * r.t)), y: rr.map(r => r.mom ? r.mom.sd : NaN), color: C.cyan },
          { x: lg(rr.map(r => r.t * r.t)), y: rr.map(() => tr.sd), color: C.amber, dash: [5, 4] }], { xlabel: '宽度随 α（青）与真值（琥珀）', y0: 0, y1: 2.4 * tr.sd });
      } else if (gear === 2) {
        if (!rows.length) return;
        const xi = rows.map((v, i) => i), L = rows.map(r => r.lin.mass), L2 = rows.map(r => r.lin.mom);
        AM.plot(ctx, W, H, A, [{ x: xi, y: lg(L.map(r => r.within)), color: C.cyan, label: '总强度 组内(解析)', row: 0 },
          { x: xi, y: lg(L.map(r => r.between)), color: C.purple, dash: [4, 4], label: '组间(后验均值)', row: 1 },
          { x: xi, y: lg(L.map(r => r.tot)), color: C.green, dash: [2, 3], label: '混合抽样的 sd', row: 2 }], { xlabel: 'ΣS（线性）：组内/组间/抽样，log10', y0: -6, y1: 6 });
        AM.plot(ctx, W, H, B, [{ x: xi, y: lg(L2.map(r => r.within)), color: C.cyan, label: 'ΣωS 组内(解析)', row: 0 },
          { x: xi, y: lg(L2.map(r => r.between)), color: C.purple, dash: [4, 4], label: '组间', row: 1 },
          { x: xi, y: lg(L2.map(r => r.tot)), color: C.green, dash: [2, 3], label: '抽样', row: 2 }], { xlabel: 'ΣωS（线性，重心分子）：同上三条', y0: -6, y1: 6 });
        AM.plot(ctx, W, H, Cc, [{ x: xi, y: rows.map(r => r.lin.mass.between / r.lin.mass.within), color: C.green, label: '总强度', row: 0 },
          { x: xi, y: rows.map(r => r.lin.mom.between / r.lin.mom.within), color: C.cyan, label: '一阶矩', row: 1 },
          { x: xi, y: rows.map(r => r.dc.between / r.dc.within), color: C.purple, dash: [4, 4], label: '重心(分位)', row: 2 },
          { x: xi, y: rows.map(r => r.ds.between / r.ds.within), color: C.amber, dash: [2, 2], label: '宽度(分位)', row: 3 }], { xlabel: '组间/组内（=1 即两本账各半）', y0: 0, y1: 2.5 });
        AM.plot(ctx, W, H, D, [{ x: xi, y: lg(rows.map(r => Math.abs(r.lin.mass.sum / r.lin.mass.tot - 1) || 1e-4)), color: C.cyan, label: '总强度', row: 0 },
          { x: xi, y: lg(rows.map(r => Math.abs(r.lin.mom.sum / r.lin.mom.tot - 1) || 1e-4)), color: C.purple, dash: [4, 4], label: '一阶矩', row: 1 },
          { x: xi, y: rows.map(r => 100 * r.nondef / r.n), color: C.red, dash: [2, 2], label: '重心无从定义 %×0.01', row: 2 }], { xlabel: '全方差核对：√(内²+间²) 对混合抽样的相对差（log10）', y0: -3.5, y1: 1 });
      } else if (gear === 3) {
        if (!rows.length) return; const last = rows[rows.length - 1], tr = last.tr, xi = rows.map((v, i) => i);
        const bt = Math.min(25, Math.max(0, (tr.sd - last.hsLo) / (last.hsHi - last.hsLo) * 25)), bm = Math.max.apply(null, last.hs) || 1;
        AM.plot(ctx, W, H, A, [{ x: last.hs.map((v, i) => i), y: last.hs, color: C.cyan, label: '宽度频数', row: 0 },
          { x: [bt, bt], y: [0, bm], color: C.amber, dash: [5, 4], label: '同尺真值', row: 1 }], { x0: 0, x1: 25, y0: 0, y1: bm * 1.2, xlabel: '宽度直方图（0…3×真值，26 桶）' });
        AM.plot(ctx, W, H, B, [{ x: xi, y: lg(rows.map(r => r.sd.hw / r.sd.med)), color: C.cyan, label: '宽度 半宽/中位', row: 0 },
          { x: xi, y: lg(rows.map(r => r.cen.hw / r.cen.med)), color: C.purple, dash: [4, 4], label: '重心 半宽/中位', row: 1 }], { xlabel: '相对散布（68 % 半宽÷中位数，log10）', y0: -4, y1: 0 });
        AM.plot(ctx, W, H, Cc, [{ x: xi, y: rows.map(r => Math.abs(r.cen.med - tr.c) / r.cen.hw), color: C.cyan, label: '重心', row: 0 },
          { x: xi, y: rows.map(r => Math.abs(r.sd.med - tr.sd) / r.sd.hw), color: C.purple, dash: [4, 4], label: '宽度', row: 1 },
          { x: xi, y: rows.map(() => 1), color: C.amber, dash: [2, 2], label: '1＝真值落在 68 % 区间', row: 2 }], { xlabel: '覆盖：|中位−真值|÷68 % 半宽', y0: 0, y1: 4 });
        AM.plot(ctx, W, H, D, [{ x: xi, y: rows.map(r => r.cen.tail), color: C.cyan, label: '重心', row: 0 },
          { x: xi, y: rows.map(r => r.sd.tail), color: C.purple, dash: [4, 4], label: '宽度', row: 1 },
          { x: xi, y: rows.map(() => 3.449), color: C.green, dash: [2, 2], label: '高斯 3.4', row: 2 },
          { x: xi, y: rows.map(() => 31.8), color: C.red, dash: [2, 3], label: 'Cauchy 31.8', row: 3 }], { xlabel: '重尾比 (q99−中位)/IQR', y0: 0, y1: 40 });
      } else {
        if (!rows.length) return; const xi = rows.map((v, i) => i);
        AM.plot(ctx, W, H, A, [{ x: xi, y: rows.map(r => 100 * r.negA), color: C.cyan, label: '宽线默认', row: 0 },
          { x: xi, y: rows.map(r => 100 * r.negB), color: C.purple, dash: [4, 4], label: '平坦默认', row: 1 },
          { x: xi, y: rows.map(r => 100 * r.lb), color: C.red, dash: [2, 2], label: '单格解析下界', row: 2 }], { xlabel: '含负分量的抽样比例（% 与它的解析下界）', y0: 0, y1: 110 });
        AM.plot(ctx, W, H, B, [{ x: xi, y: rows.map(r => r.zc), color: C.cyan, label: '重心（÷半宽）', row: 0 },
          { x: xi, y: rows.map(r => r.zw), color: C.purple, dash: [4, 4], label: '宽度（÷半宽）', row: 1 },
          { x: xi, y: rows.map(r => r.zcW), color: C.green, dash: [2, 3], label: '重心（÷组内半宽）', row: 2 },
          { x: xi, y: rows.map(() => 1), color: C.amber, dash: [2, 2], label: '1', row: 3 }], { xlabel: '换默认模型的位移÷散布（两套分母）', y0: 0, y1: 3 });
        const tr = rows[rows.length - 1].tr;
        AM.plot(ctx, W, H, Cc, [{ x: xi, y: rows.map(r => r.sdA), color: C.cyan, label: '宽线族', row: 0 },
          { x: xi, y: rows.map(r => r.sdB), color: C.purple, dash: [4, 4], label: '平坦族', row: 1 },
          { x: xi, y: rows.map(() => tr.sd), color: C.amber, dash: [5, 4], label: '同尺真值', row: 2 }], { xlabel: '宽度中位数：两族与真值', y0: 0, y1: 3 * tr.sd });
        const mg = rows[rows.length - 1].A, rr = mg.rows.filter(r => !r.bad && r.w > 1e-6);
        AM.plot(ctx, W, H, D, rr.slice(0, 6).map((r, i) => ({ x: GR9, y: r.mu.map(v => v / (Math.max.apply(null, r.mu.map(x => Math.abs(x))) || 1)), color: [C.cyan, C.purple, C.green, C.pink, C.amber, C.text][i % 6], dash: i ? [3, 3] : [] })),
          { xlabel: 'α 族：6 档后验均值各自归一（横＝ω 格点）', y0: -0.6, y1: 1.1 });
      }
    }
    function metrics() {
      if (!S.rows.length) return ['还没算：每按一次 单步 ＝ 阶梯前进一格（档 0/3 M=1→32、档 1 u 跨 12 个量级、档 2/4 噪声 0.1→10 %）',
        '本章不挑 α：给 α 放一层 Jeffreys 先验（p(α)∝1/α）再边缘化，所以每条读数都带"组内/组间"两本账（档 1 的阶梯是 25 档 × 0.25 dex of t＝12 dex of u）',
        'u＝α/m₀ 就是"默认模型允许涨几倍"的相对说法：u＝1 是先验 sd 与 m 同量级，u＝1e-4 是死死钉在 m 上',
        '宽度一律按"归一化测度的 sd"这把尺量（含窗口高端截断）——与 19/20 章同一把，所以绝对值可跨页比'];
      const r = {
        0: () => { const x = S.rows[S.rows.length - 1];
          if (x.dead) return ['M=' + x.q + '：这一档证据阶梯 25 档全不可解（A 遇到非正主元）⇒ 没有后验可报，把噪声从 0 % 抬起来或加大 u 的可行范围',
            '其余档仍可算：这一栏只在 n≪p 且先验又紧时出现，条件数由 1/(α m) 那一项决定',
            '"解不出"本身当成一个读数报出来，比画一张空图诚实',
            '口径：档 0 的量具核对需要一档可解的后验；其余 M 档的数仍在下面三条里'];
          return ['M=' + x.q + '：Cov(S|α)＝A⁻¹，A＝Σ⁻¹＋KᵀD⁻¹K（p=' + NA9 + '）。fᵀA⁻¹f 两条通路 p×p=' + ex(x.pv.direct, 6) + ' 与 Woodbury(n×n)=' + ex(x.pv.wood, 6) + ' ⇒ 相对差 ' + ex(Math.abs(x.pv.direct / x.pv.wood - 1), 2),
            'ln det 三件：ln det C−ln det D−ln det Σ＝' + fx(x.pv.ldC - x.pv.ldD - x.pv.ldS, 4) + ' 对 ln det A＝' + fx(x.pv.ldA, 4) + ' ⇒ 相对差 ' + ex(x.ldRel, 2) + '（Sylvester 恒等式，与 20 章那条同源）',
            '抽样对解析：' + NS21 + ' 条抽样的方差＝' + ex(x.samp, 4) + ' 对解析 ' + ex(x.pv.direct, 4) + ' ⇒ 偏 ' + fx(x.seUnit, 2) + ' 个 MC 标准误（此处 1 个标准误＝' + ex(x.pv.direct * Math.sqrt(2 / (NS21 - 1)), 2) + '）⇒ ' + (x.seUnit < 5 ? '抽样认了这把尺' : '抽样不认：先查 tsolve 的方向（解 Lᵀw＝z，不是 Lw＝z）'),
            '口径：n=' + x.q + ' 条数据撑 p=' + NA9 + ' 维候选 ⇒ 有效秩 ' + x.rank + '；证据选的 α=' + ex(x.mg.best.al, 2) + ' 处后验均值有 ' + fx(100 * x.neg, 1) + ' % 的格点为负（高斯先验不管非负）']; },
        1: () => { const mg = S.mg || cached(MM, eps, 7, kind), rr = mg.rows, last = rr[Math.max(0, Math.min(S.n, rr.length) - 1)];
          const ends = rr.filter(r => isFinite(r.logZ));
          const edgeTxt = mg.edge === -1 ? '；峰贴在阶梯下端 ⇒ 证据要的 α 比 u＝1e-6 还小，这个 log₁₀u 只是**上界**'
            : mg.edge === 1 ? '；峰贴在阶梯上端 ⇒ 证据要的 α 比 u＝1e6 还大，这条读数不外推'
              : '；峰在阶梯内部（两端各掉 ' + fx(Math.min(mg.natLo, mg.natHi), 0) + ' nat 以上）⇒ 这个 log₁₀u 是真测到的';
          return ['阶梯已按证据加权：log₁₀u＝' + fx(mg.logU, 2) + ' ± ' + fx(mg.sdLogU / 2, 2) + ' dex（1σ，全宽 ' + fx(mg.sdLogU, 2) + ' dex）⇒ α＝' + ex(mg.alpha, 2) + ' 而 m₀＝' + ex(mg.m0, 2) + '：先验 sd 是默认模型的 ' + fx(Math.pow(10, mg.logU / 2), 1) + ' 倍' + edgeTxt,
            '这一句要读准：u＞1 ⇒ 证据说"这个 m 我基本不信"，α 被推到该先验族的事实无信息端；而 u 随噪声上升而单调变小（数据差就缩回先验）——这条趋势在档 4 的噪声阶梯上逐档量出来，不在这一档',
            'lnZ 的极大点比阶梯下端（u＝1e-6，先验钉死）高 ' + fx(mg.natLo, 1) + ' nat、比上端（u＝1e6，先验形同虚设）高 ' + fx(mg.natHi, 1) + ' nat；此刻所在档 t=' + ex(last.t, 2) + '（u=' + ex(last.t * last.t, 1) + '）权重 ' + ex(last.w, 1) + '，两端权重 ' + ex(ends[0] ? ends[0].w : NaN, 1) + ' 与 ' + ex(ends[ends.length - 1] ? ends[ends.length - 1].w : NaN, 1) + ' ⇒ 边缘化不是削掉两端，是它们自己没质量',
            '口径：权重除的是 t 不是 u（α＝t²m₀、p(α)∝1/α ⇒ p(t)∝1/t），写错会把峰位挪半个 dex；本页 25 档 × 0.25 dex＝12 dex of u，峰贴边就明说贴边——端点之外一律报"没测到"']; },
        2: () => { const x = S.rows[S.rows.length - 1], L = x.lin.mass, L2 = x.lin.mom;
          return ['线性栏先立恒等式（噪声 ' + (x.e * 100).toFixed(1) + ' %）：总强度 ΣS 的组内（解析 √(fᵀA⁻¹f)）＝' + ex(L.within, 4) + '、组间（后验均值沿 α 的 RMS）＝' + ex(L.between, 4) + ' ⇒ √(内²＋间²)＝' + ex(L.sum, 4) + '；混合抽样独立给 ' + ex(L.tot, 4) + ' ± ' + ex(L.se, 1) + '（' + x.n + ' 条，se 按峰度放大）⇒ 差 ' + fx(Math.abs(L.sum - L.tot) / (L.se || 1e-300), 2) + ' 个标准误',
            '一阶矩 ΣωS（重心的分子）：组内 ' + ex(L2.within, 4) + ' ＋ 组间 ' + ex(L2.between, 4) + ' ⇒ ' + ex(L2.sum, 4) + ' 对抽样 ' + ex(L2.tot, 4) + ' ± ' + ex(L2.se, 1) + ' ⇒ ' + fx(Math.abs(L2.sum - L2.tot) / (L2.se || 1e-300), 2) + ' 个标准误　组间/组内：总强度 ' + fx(L.between / L.within, 2) + '、一阶矩 ' + fx(L2.between / L2.within, 2),
            '比值与宽度只能用分位数：重心 68 % 半宽 组内 ' + ex(x.dc.within, 3) + '、组间 ' + ex(x.dc.between, 3) + ' ⇒ 比值 ' + fx(x.dc.between / x.dc.within, 2) + '；宽度 ' + ex(x.ds.within, 3) + '／' + ex(x.ds.between, 3) + ' ⇒ ' + fx(x.ds.between / x.ds.within, 2) + '　' + (x.ds.between / x.ds.within > x.dc.between / x.dc.within ? '⇒ α 那一层对宽度的话语权大于对位置' : '⇒ 这一档 α 对两者都还压不过数据'),
            '口径：组内＝给定 α 的后验方差按权重平均（线性才有闭式），组间＝各 α 后验均值的加权展布；' + x.n + ' 条混合抽样里总质量≤0 有 ' + x.nondef + ' 条、落在 3 个半宽外 ' + x.far + ' 条 ⇒ 重心是比的量，它的"sd"不收敛，所以这两栏改报分位数']; },
        3: () => { const x = S.rows[S.rows.length - 1], tr = x.tr;
          if (!x.sd || !isFinite(x.sd.med)) return ['M=' + x.q + '：这一档抽到的 ' + (x.n || 0) + ' 条里没有一条给得出可用的宽度（分母过零或后验不可解）⇒ 报"没测到"而不是报 0',
            '把噪声从 0 % 抬到 ≥0.1 % 或加大 M 再看：这一栏的空态本身就是 n≪p 的读数',
            '其余档的读数仍在阶梯上，按 单步 继续走',
            '口径：档 3 需要至少一档可解的后验才能混合抽样；空态也照实排进 metrics，不用旧数占位'];
          return ['M=' + x.q + '：宽度中位数 ' + ex(x.sd.med, 4) + '（68 % 区间 ' + ex(x.sd.lo68, 2) + '…' + ex(x.sd.hi68, 2) + '），同尺真值 ' + ex(tr.sd, 4) + ' ⇒ |中位−真|/半宽＝' + fx(Math.abs(x.sd.med - tr.sd) / x.sd.hw, 2) + (x.sd.lo95 <= tr.sd && tr.sd <= x.sd.hi95 ? '，真值落在 95 % 区间内' : '，真值落在 95 % 区间外') + '（' + x.sdTr + '/' + x.n + ' 条宽度可定义）',
            '重心中位数 ' + ex(x.cen.med, 4) + ' ± ' + ex(x.cen.hw, 2) + '（68 %），真值 ' + ex(tr.c, 4) + ' ⇒ ' + fx(Math.abs(x.cen.med - tr.c) / x.cen.hw, 2) + ' 个半宽；相对散布 宽度 ' + fx(100 * x.sd.hw / x.sd.med, 1) + ' % 对 重心 ' + fx(100 * x.cen.hw / x.cen.med, 2) + ' % ⇒ 差 ' + fx((x.sd.hw / x.sd.med) / (x.cen.hw / x.cen.med), 1) + ' 倍',
            '重尾诊断（(q99−中位)/IQR）：重心 ' + fx(x.cen.tail, 1) + '、宽度 ' + fx(x.sd.tail, 1) + '；高斯该比是 3.45、Cauchy 是 31.8；偏度对照（左半宽÷右半宽）重心 ' + fx((x.cen.med - x.cen.lo68) / (x.cen.hi68 - x.cen.med), 2) + '、宽度 ' + fx((x.sd.med - x.sd.lo68) / (x.sd.hi68 - x.sd.med), 2) + '（高斯＝1）⇒ ' + (Math.max(x.cen.tail, x.sd.tail) > 6 ? '这两栏的分布已经离开高斯区，报 sd 会给出一个不存在量的估计值，所以本页报中位数与分位数' : '与高斯相差还不远，但比值分布的尾臂随 M 变，报分位数仍然更稳'),
            '口径：直方图来自按权重混合的 ' + x.n + ' 条抽样（先抽 α 再抽 S），其中 ' + x.nondef + ' 条总质量≤0 ⇒ 重心无从定义；真值是同一条 56 点窗上的二阶矩，超出窗的洛伦兹尾巴两边同摊，所以只在"这把尺"内可比']; },
        4: () => { const x = S.rows[S.rows.length - 1];
          return ['含负分量：宽线默认下 ' + fx(100 * x.negA, 1) + ' %、平坦默认 ' + fx(100 * x.negB, 1) + ' % 的抽样在至少一个格点上为负；单格解析下界（minⱼ P(Sⱼ为负)，取 μ/sd 最小那格）＝' + fx(100 * x.lb, 1) + ' % ⇒ 高斯先验把 18 章那条非负约束整个丢了，这是模型选择不是数值噪声',
            '换默认模型（宽线↔平坦）：重心中位数 ' + ex(x.cenA, 4) + ' 对 ' + ex(x.cenB, 4) + '、宽度 ' + ex(x.sdA, 4) + ' 对 ' + ex(x.sdB, 4) + ' ⇒ 位移÷本族总 68 % 半宽：重心 ' + fx(x.zc, 2) + '、宽度 ' + fx(x.zw, 2) + '；改用只含数据的组内半宽当分母：' + fx(x.zcW, 2) + ' 与 ' + fx(x.zwW, 2) + '（两个分母都含"塌掉"的风险，见第三条）',
            '沿噪声阶梯（△＝峰贴阶梯下端）：' + S.rows.map(q => (100 * q.e).toFixed(1) + ' %→log₁₀u ' + fx(q.A.logU, 2) + (q.A.edge === -1 ? '△' : q.A.edge === 1 ? '▽' : '') + '、z ' + fx(q.zc, 1) + '/' + fx(q.zw, 1)).join('　') + '（位置/宽度，÷总半宽）⇒ ' + (Math.max(x.zc, x.zw) < 1 ? '末端仍＜1 ⇒ 一路换形状都不显著，主误差源是 α 的取值本身（20 章那笔"证据选的 τ 把宽度挪 164.8 %"如今归到组间那一栏）' : '末端 z≫1，而同一档的 log₁₀u 已贴到阶梯下端（△）⇒ 那不是先验形状变重要了，是后验塌回默认模型：散布趋 0 时任何偏差按 σ 计都爆表，此刻 z 是**警报**不是显著性') + '；真值覆盖率：重心 95 % 区间' + (x.covC ? '含' : '不含') + '真值、宽度' + (x.covS ? '含' : '不含'),
            '口径：两族各有自己的 α 阶梯（同一批数据、同一个噪声种子），所以位移是"边缘化之后"的位移；分母用本族自己的 68 % 半宽——比值的方差不存在，拿 sd 当分母是空话。这一档最慢：两族 ×25 档阶梯，一击约 0.2 秒（Node 实测），按最慢机器留余量看']; }
      };
      return r[gear]();
    }
    function build() { S.rows = []; S.n = 0; S.done = false; S.mg = null; for (const k in MG) delete MG[k]; }
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'w') w0 = W021(v);
      else if (id === 'gam') gam = 1e-4 + v * 2e-5;
      else if (id === 'M') MM = Math.max(1, Math.round(v));
      else if (id === 'ns') eps = v / 100;
      else if (id === 'T') TT = Math.max(40, Math.round(v));
      else if (id === 'sh') kind = Math.max(0, Math.min(1, Math.round(v)));
      build(); }
    function step() { if (!S.done) tick(); }
    build();
    return { set: set, step: step, draw: draw, chart: chart, metrics: metrics };
  }
});
