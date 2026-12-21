/* 第 27 章：一条递推、三种货币的价格——
   同一件事 P(S≥0)＝Φ_p(ν；R) 可以当期望抽（23 章）、当盒子夹（25 章）、当积分逐层求积（本章）。
   求积买到的是"10⁻⁶ 位数的读数"，代价是每加一维把叶子乘十几到一百倍（tol＝10⁻⁴ 实测逐维倍率 105／40.9／26.2 ⇒ 几何底数 48，
   比教科书那个 (2K)^{p−1}＝16^{p−1} 还陡）：p＝4 花 2.6×10⁶ 叶读到 −5.212852738，p＝12 要 1.6×10¹⁹ 叶
   （＝本站实测吞吐 3.3×10⁶ 叶/秒下的 15 万年；按 1×10⁸ 叶/秒也是 4900 年）⇒ 它**不是**那 186 nats 口子的解药；
   但它第一次给出了一条确定性真值轴，于是 23 章那台蒙特卡洛的误差棒第一次被当尺子校出来。
   三种货币共用的递推：L＝chol(R)，B_j＝(ν_j－Σ_{k<j}L_jk z_k)/L_jj，a_j＝－B_j ⇒
       Φ_p(ν；R)＝∫_{－∞}^{B_1}φ ∫_{－∞}^{B_2(z)}φ ⋯ ∫_{－∞}^{B_p}φ ＝ E_Q[Π_j Q(a_j)] ＝ Σ_盒 v·e^{glo..ghi}。
   下面每个数都是页面默认态（ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、α＝10^1.18·m₀）当场算的。 */
const GM27 = ['一条递推、三个读数：确定性真值塔', '位数的价：每层 K 个结点买到几位', '墙同框：48^p 叶 对 2^−p 覆盖率', '误差棒第一次被校：cv、n_eff 与五个种子', '选格与表示：换一把尺要多少叶、表偏多少'];
const PK27 = [6, 8, 12, 16, 24, 32];                                     /* 每层高斯结点数 K */
const PP27 = [2, 3, 4, 5, 6, 8, 12, 16];                                 /* 因子数阶梯（自然序前缀） */
const SEEDS27 = [777, 4242, 909, 5151, 31313];                           /* 五个种子：读数跨度 对 自报 se */
const CV27 = [2, 4, 6, 8, 12, 16, 24];                                   /* cv／n_eff 的维数阶梯 */
const RUL27 = ['自然序', 'ν 升序', '最大主元', '杠杆降序', '杠杆升序'];
const TOL27 = [1e-3, 1e-4, 1e-5, 1e-6];                                  /* 收手阈值 */
const NP27 = [20000, 50000, 100000, 200000, 400000, 800000];             /* 抽样条数 */
const BUD27 = 1.8e6;                                                     /* 单击叶子/面板上限（交互预算：node 里约 1 s，浏览器慢几倍） */
/* 交互预算：三只钟加一把刀数，全部由本机（node 里跑引擎）实测定价；Chromium 通常还要慢 2–3 倍。
   · 光按"叶数"限预算是不够的——同一笔 1.8×10⁶ 叶在 p＝2/5/12/16 上花 1/721/754/861 ms（每叶的代价随维数涨），
     所以再加一只 REC_MS＝300 ms 的钟，撞钟就报"没有读数"：半条连乘不是读数。
   · 抽样 mc 2×10⁵ 条在 p＝2/4/8/24 上花 1.6/2.9/6.1/18 s ⇒ 一击只给 MC_MS＝300 ms，返回的 n 是真跑完的条数，页面把它印出来。
   · 区间机器 12800 刀在 p＝2..16 上花 1.4–5.8 s；3200 刀 0.28–1.4 s；本页取 BX_KNIFE＝1600（最慢一击 ≈1.1 s），
     代价是认证宽度比 25 章那台大一到两倍——两处口径都写进读数，不混着说。
   · 直接求积是 (2N)^p 张面板，且 p＞3 时条件值 B 掉到站内 Φ 表（|x|≤60）之外，每个结点变成一次当场积分
     （实测 p＝3 N＝32 149 ms、p＝4 N＝12 4.0 s）⇒ 页面上的互验做到 p＝3，更高维那格只摆递推。 */
const MC_MS = 300, BX_KNIFE = 1600, REC_MS = 300;
/* tol＝10⁻⁴、K＝8、cap＝10 的实测阶梯（闸门 B5 每次复现，且要求没有一击撞预算）：
   叶 p＝2/3/4/5 ＝ 225／2.36e4／9.67e5／2.54e7 ⇒ 逐维倍率 105／40.9／26.2 ⇒ 几何底数 48.3；本站吞吐实测 3.27e6 叶/秒 */
const LAD27 = { p: 5, leaves: 2.537e7, low: 26.2, base: 48.3, rate: 3.27e6 };

AM.register(27, {
  eyebrow: '第 27 章 · 三种货币的价格：逐维求积买到 10⁻⁶ 的读数，但只到第 5 个因子',
  title: '同一个积分：抽出来、夹起来、积出来',
  intro: '25 章把针的体积写成两头都是定理的夹逼，然后量出它买不起（认证覆盖率到 p＝12 归零）；26 章又把"低秩降维"这剂解药判掉（数据只买到 3.79 个方向、修正带减号）。<b>剩下那条正规路是逐维递归求积</b>：不抽样、不夹逼，而是把 23 章那条 <b>B_j＝(ν_j－Σ_{k<j}L_jk z_k)/L_jj</b> 递推里的"抽 z"换成"积 z"——每层一个有限区间上的一维积分，高斯公式、逐层自适应加密。本章把它做完，然后<b>三件事一起摆</b>。<b>① 确定性真值塔立住了</b>：每层把上端质量提出去写成 Φ(B)·∫₀^Y exp(By－y²/2－[lnΦ(B)－lnφ(B)])·F(B－y)dy，边界层尺度自动是 1/|B|；p＝2、h＝0、ρ＝0.3 对 Sheppard 闭式差 <b>1.5×10⁻¹⁰</b>；再写一条<b>结构完全不同</b>的通路（面板化直接求积：不做比值替换、不碰反函数）与它对表，p＝2/3/4 互差 <b>1.7×10⁻¹¹／1.2×10⁻¹¹／3.3×10⁻¹³</b>，直接那条面板加密一倍自漂 <b>≤2×10⁻¹²</b>（这条互验只做到 p＝4：direct 是 N^p 张面板，加密一倍就是 3.4×10⁷ 张 ⇒ 更高维那几格只摆递推一条读数）⇒ 本站第一次有 lnP 的<b>确定性读数轴</b>：p＝2 －1.985946874、p＝3 －3.438610975、p＝4 <b>－5.212852738</b>。<b>② 位数有价，价在维数的指数上</b>：tol 从 10⁻³ 拧到 10⁻⁶，p＝4 读数只动 <b>1.2×10⁻⁶ nats</b> 而叶子从 7.2×10⁵ 涨到 3.4×10⁶（4.7 倍）；tol＝10⁻⁴ 下逐维倍率 <b>105／40.9／26.2</b>（几何底数 48；这四击都没撞预算 ⇒ 倍率是真的）⇒ 外推 p＝12 要 <b>1.6×10¹⁹</b> 叶＝按本站实测吞吐 <b>3.3×10⁶ 叶/秒</b>要跑 <b>15 万年</b>（就算给到 1×10⁸ 叶/秒也是 4900 年），p＝56 要 2×10⁹³ 叶；连取最低那对倍率 26 做乐观外推，p＝12 仍要 2×10¹⁷ 叶＝2100 年。反面也量：每层只放一块板时 K＝8 在 p＝4 差 <b>0.011 nats</b>、K＝6 差 <b>0.13 nats</b> ⇒ 自适应不是排面，是必需。<b>所以这条也不能合上那 186 nats：它买的是低维的高位数，不是高维的界</b>——p＝6 起求积买不起，而 25 章的机器在 p＝12 仍给得出上界 ≤－15.099。<b>③ 有了真值，误差棒第一次被校</b>：p＝4 处那台望远镜连乘 <b>cv＝0.899</b>、最大权重/均值 5.1、n_eff 1.1×10⁵，五个种子的读数跨度 <b>8.4×10⁻³＝2.7 个自报 se</b>（判据 1.5–6 ⇒ 诚实），平均对真值偏 <b>－2.5×10⁻³＝0.9 个 se</b>（⇒ 无偏）；分块 se 与 sd/√n 之比 0.96–1.05。沿维数：<b>cv 0.218／0.90／2.55／8.4／77／364／425</b> 对 <b>n_eff 1.9×10⁵／1.1×10⁵／2.7×10⁴／2800／34／1.5／1.1</b>（p＝2→24）⇒ 23 章那句"cv≡√n、一条路径独占均值"在这里是<b>连续可见的滑坡</b>，每格都带被校过的棒。<b>④ 两笔顺带的账</b>：选格也换算力——同一 p＝4、同一阈值，五把尺子的叶子从 2.6×10⁶（自然序）到 7.7×10⁶（杠杆升序，3 倍），而<b>每个读数都落在自己子集的定理夹逼里</b>（最大主元 －2.27193 对 [－2.273,－2.271]＝25 章锚点第三次复现）；表示层——22 章那张 lnQ 表 对 当场求积的 Φ，|x|≤11 段最大偏 <b>5.9×10⁻⁵</b> 而<b>方向不系统</b>（400 个点 181 正／219 负，均值 −5.9×10⁻⁷）；只有深尾 x∈[－60,－54] 才同向：<b>120/120 偏大</b>、最大 <b>2.8×10⁻⁴</b>＝把 P 报大 ⇒ "宽度是定理"要补半句：<b>绝对值带 10⁻⁴ 级刻度，且系统性乐观只在尾巴上</b>。',
  demo: '一条递推的三个读数：抽样给方差、区间给定理、求积给位数——各花多少钱',
  caption: '上横条是本档阶梯的进度（每一击推进一格、走完回绕：档 0 八格＝p＝2/3/4/5/6/8/12/16 各做一次递推（p＞3 时那条 N^p 的直接通路在页面上买不起，只有递推读数）；档 1 十格＝前六格每层结点数 K、后四格 tol 阶梯；档 2 八格＝因子数 p；档 3 十二格＝前五格五个种子、后七格 cv／n_eff 沿维数一维一格；档 4 七格＝五把尺子＋Φ 表审计＋换 Φ 的读数差）。上左／上右按档变：档 0＝两条确定性通路的 lnP 同框（含 p＝2 的 Sheppard 闭式点）／三方互差（半对数）；档 1＝一块板 对 自适应的读数随 K／两者的叶数随 K（半对数，紫虚＝页面单击上限）；档 2＝求积叶数、定理宽度、抽样 n_eff 画在同一根 p 轴（半对数）／三堵墙各自在哪一维塌（1＝塌）；档 3＝前五格：五个种子的 lnP 与确定性真值（含 ±1 se）／读数跨度 对 两种自报 se；后七格：cv／n_eff／最大权重比沿维数逐格长出来；档 4＝五把尺子的叶数（半对数）／lnQ 表与当场求积的偏差随 x（半对数）。下四格随档位变：档 0＝三方互差／递推的叶／真值轴／逐 p 的读数表；档 1＝对参考的偏／叶数／性价比／tol 阶梯；档 2＝定理的宽／认证覆盖率／cv 与 n_eff／求积买到第几维；档 3＝读数对真值／cv 随 p／n_eff 随 p／最大权重比随 p；档 4＝五把尺子的叶／读数／是否落在夹逼里／换 Φ 的差。旋钮 p／K／tol／条数搬的就是本页这台机器；Φ 可以选"表"或"当场求积"，选了之后所有读数重算。一击的预算是实测钉的：求积 300 ms 加 1.8×10⁶ 叶（哪个先到算哪个），抽样 300 ms（实跑几条就在读数里印几条），区间 1600 刀——25 章那台是 12800 刀，所以本页的认证宽度大一档，两处口径不混着说。',
  steps: 1,
  formats: {
    mod: v => GM27[Math.max(0, Math.min(4, Math.round(v)))],
    p: v => '因子数 p＝' + Math.max(2, Math.min(8, Math.round(v))) + '（自然序前 p 格：档 1／3／4 用它当题）',
    K: v => '每层高斯结点数 K＝' + PK27[Math.max(0, Math.min(PK27.length - 1, Math.round(v)))] + '（Golub–Welsch：K 点精确到 2K−1 次多项式）',
    tol: v => '收手阈值 tol＝10^−' + (3 + Math.max(0, Math.min(3, Math.round(v)))) + '（同一块板上 K 与 2K 两把差进它以内才收手）',
    np: v => '抽样条数 ' + NP27[Math.max(0, Math.min(NP27.length - 1, Math.round(v)))] + '（分块 se 用 条数/2000 块）',
    lad: v => '档 2 外推画到 p＝' + PP27[Math.max(0, Math.min(PP27.length - 1, Math.round(v)))] + '（墙那一档的右端）',
    src: v => 'Φ 的来源：' + (Math.round(v) === 0 ? '22 章那张 lnQ 表（快，中段偏 10⁻⁵）' : '当场把 φ 积出来（慢，是另一条独立通路）')
  },
  lesson: '\n<h2>为什么"逐维求积"能说话，而抽样在这里闭嘴</h2>' +
    '<p>同一件事写三遍。<b>抽样</b>：P＝E_Q[Π_j Q(a_j)]——一条路径一个权重，权重的<b>厚尾</b>就是它的成本；' +
    '<b>区间</b>：每层写成 [glo,ghi] 再按体积求和——给的是<b>两头都对</b>的陈述，代价是每加一维认证盒体积 ≤ 2^{−p}；' +
    '<b>求积</b>：每层当一维积分，结点放在被积函数真正有质量的地方。求积能说话的原因很具体：' +
    '每层提出上端质量 Φ(B) 之后，核 exp(By－y²/2－[lnΦ(B)－lnφ(B)]) 是<b>有限区间 [0, 46/|B|] 上的光滑函数</b>，' +
    '边界层尺度就是 1/|B|——不再有"要抽到 e^{−64736} 才看得见"的那种路径。深尾在抽样眼里是罕见巨权重，在求积眼里只是一段窄边界层。</p>' +
    '\n<div class="formula">递推（三种货币共用）　L＝chol(R)，B_j＝(ν_j－Σ_{k<j}L_jk z_k)/L_jj，a_j＝－B_j<br>' +
    '求积的那一层　∫_{－∞}^{B}φ(z)F(z)dz＝Φ(B)·∫_0^Y exp(B y－y²/2－[lnΦ(B)－lnφ(B)])·F(B－y)dy，y＝B－z，Y＝min(46/|B|,46)<br>' +
    '结点　Golub–Welsch：勒让德三项递推的 Jacobi 矩阵 J_{k,k±1}＝k/√(4k²－1) 的本征＝结点，权重＝2·(第一分量)²（K 点精确到 2K−1 次）<br>' +
    '自适应　同一块板上算 K 与 2K 两把，|差|≤tol·max(|值|,地板) 才收手，否则二分递归<br>' +
    '位数 对 价钱（p＝4）　tol 10⁻³→10⁻⁶：叶 7.2×10⁵→3.4×10⁶（4.7 倍），读数只动 1.2×10⁻⁶ nats；tol＝10⁻⁴ 的逐维倍率 105／40.9／26.2 ⇒ 底数 48<br>' +
    '三条墙　求积 C^p 叶（实测底数 48 ⇒ p＝12 要 1.6×10¹⁹ 叶＝本站 3.3×10⁶ 叶/秒下的 15 万年）　对 区间 覆盖率 ≤ (刀数＋1)·2^{−p}（p＝12 归零）　对 抽样 n_eff（p＝16 ⇒ 1.5）</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 真值塔</th><td>p＝2、h＝0、ρ＝0.3 对 Sheppard 差 <b>1.5×10⁻¹⁰</b>；比值核递推 对 面板化直接求积 互差 <b>1.7e-11／1.2e-11／3.3e-13</b>（p＝2/3/4）；直接那条面板加密一倍自漂 <b>≤2×10⁻¹²</b></td><td>闭式 对 一条求积 对 另一条求积：三层互验，任何一层坏都会响</td></tr>' +
    '<tr><th>0 确定性读数</th><td>p＝2 －1.985946874、p＝3 －3.438610975、p＝4 <b>－5.212852738</b>（每层 8 结点、自适应到 10⁻⁵，叶 2.6×10⁶）</td><td>必须落在 25 章同一格子集的夹逼 [－5.463,－4.976] 里 ✓</td></tr>' +
    '<tr><th>1 位数</th><td>tol＝10⁻³／10⁻⁴／10⁻⁵／10⁻⁶ ⇒ 叶 7.2×10⁵／9.7×10⁵／2.6×10⁶／3.4×10⁶，读数漂移 ≤<b>1.2×10⁻⁶</b> nats</td><td>位数是"便宜"的错觉：同一读数，价钱只涨 4.7 倍——真正的墙在维数上，不在这根轴上</td></tr>' +
    '<tr><th>1 一块板不够</th><td>每层只放一块板（不加密）：K＝6 差 <b>0.13</b>、K＝8 差 <b>0.011</b>、K＝12 差 1×10⁻³、K＝24 差 6×10⁻⁵ nats（p＝4）</td><td>不报错、位数照报——只有二分下去才对：自适应是必需</td></tr>' +
    '<tr><th>2 三条墙</th><td>求积：p＝5 花 1.2×10⁶ 叶（本页上限），p＝6 起买不起；区间 12800 刀：p＝8 宽 6.9、p＝12 宽 41.4（下界已不存在）、p＝16 上界 ≤－13.722；抽样：n_eff 2800（p＝8）→34（p＝12）→1.5（p＝16）</td><td>都是指数墙、底数不同（2K、1/2、√n）：说"算不动"之前先报底数</td></tr>' +
    '<tr><th>3 误差棒</th><td>p＝4：cv <b>0.899</b>、最大/均值 5.1、n_eff 1.1×10⁵；五个种子跨度 <b>8.4×10⁻³＝2.7 个 se</b>（判据 1.5–6）；五发平均对真值偏 <b>0.9 个 se</b>；分块 se／sd 那把＝0.96–1.05</td><td>23 章以来第一次能问"这根棒对不对"——因为有确定性靶</td></tr>' +
    '<tr><th>3 cv 阶梯</th><td>p＝2/4/6/8/12/16/24 ⇒ cv 0.218／0.90／2.55／8.4／77／364／425，n_eff 1.9×10⁵／1.1×10⁵／2.7×10⁴／2800／34／<b>1.5</b>／<b>1.1</b></td><td>23 章"cv≡√n"的墙在这里连续可见，每一格带被校过的棒</td></tr>' +
    '<tr><th>4 选格</th><td>同一 p＝4、tol＝10⁻⁵：叶 2.6×10⁶／5.5×10⁶／7.5×10⁶／3.2×10⁶／7.7×10⁶（自然序／ν 升序／最大主元／杠杆降序／杠杆升序）＝<b>3 倍差价</b>；五个读数全在自己子集的夹逼里（最大主元 －2.27193 对 [－2.273,－2.271]）</td><td>26 章"能动墙的货币是选格"在第三种货币里同样成立</td></tr>' +
    '<tr><th>4 表示</th><td>lnQ 表 对 当场求积的 Φ：|x|≤11 段最大 <b>5.9×10⁻⁵</b>（400 个点 <b>181 正／219 负</b>＝方向不系统）、深尾 x∈[－60,－54] <b>120/120 偏大</b>、最大 <b>2.8×10⁻⁴</b>；求积(表)−求积(独)＝1.7×10⁻⁵（p＝4）</td><td>所以定理的"宽度"与"绝对值"要分开报：后者带 10⁻⁴ 级刻度，且同向偏差只在尾巴</td></tr></tbody></table>' +
    '\n<h2>三条带得走的纪律</h2>' +
    '<p><b>一、先问货币，再问精度。</b>同一个积分，抽样买"均值＋方差"、区间买"陈述"、求积买"位数"。三条墙分别实测到<b>每维乘 48 倍叶子</b>（比教科书的 (2K)^{p−1}＝16^{p−1} 还陡）、2^{−p} 的覆盖率、√n 的误差棒；' +
    '把它们画在同一根 p 轴上才看得清分工：<b>p≤4 求积最便宜（10⁶ 叶、七位数），p≥12 三者都买不起同一个东西，而只有区间机器还留着一条可证的上界</b>。' +
    '"哪种方法好"要改写成"在哪一维、要哪种陈述、花多少"。</p>' +
    '<p><b>二、误差棒要有真值当靶才算被校过。</b>本站从 23 章起一直在报 cv 与 se，却没有独立真值说它<b>对不对</b>。' +
    '这一章多写了一条结构完全不同的确定性通路（不做比值替换、不碰反函数），于是能做那个早该做的体检：五个种子的跨度是不是 ≈2–3 个自报 se（实测 2.7 ✓）、' +
    '多种子平均是否落在真值 ±2 se 内（实测 0.9 ✓）。<b>反面教训比正面结论更值钱</b>：我一度"发现"MC 的 se 少报 447 倍，兴冲冲要去改三章页面——' +
    '那个 447 就是 √n，来自探针里 <code>sd＝√((s2/n−m²)/(n−1))</code> 多除的一次。<b>凡"误差棒少报几个数量级"的结论，先怀疑自己的方差公式，再怀疑估计量</b>；' +
    '闸门里把"跨度／se ∈ [1.5,6]"钉成硬断言，就是为了让下一次同样的误判当场变红。</p>' +
    '<p><b>三、自适应不是装饰。</b>每层一块 K 结点板时，p＝4 的读数差 0.011 nats（K＝8）甚至 0.13 nats（K＝6），' +
    '而它<b>不报错</b>：曲线照画、位数照报、互验照样自洽（因为它确实是另一道题的准确答案）。把板二分下去，才解析出尺度 1/|B| 的边界层。' +
    '⇒ 凡"在一块区间上放一条高斯公式"的读数，都要问一句：这区间上的特征尺度是多少、我放了几个结点。</p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>把三条墙写成一条可比较的不等式</b>：现在三个底数各说各话，缺"要 10⁻⁶ 的<b>陈述</b>（不是读数）需要多少叶"的统一账——那要区间算术与逐层求积合体（每层的核用区间包住再积分），没写。' +
    '② <b>随机化格点／Bzzoz–Genz 重要性抽样</b>：文献里高维 MVN 概率的正解，本站没实现，所以"逐维求积在高维不成立"只是<b>本页预算下</b>的结论。' +
    '③ <b>头积尾抽的混合估计量</b>：头 5 层用求积（确定性、位数已知）、剩下的因子退回 23 章的条件抽样——26 章量过"把尾巴当独立"的代价（p＝32 ⇒ 4.29 nats），混合方案没量。' +
    '④ <b>lnQ 表换成 Cody 级双精度</b>：现在 10⁻⁴ 级的偏当场可测（档 4），换掉之后 25 章的定理与本章的读数会一起挪 10⁻⁵ 级，账要一起重跑。' +
    '⑤ <b>把真值轴接回 22 章那根针</b>：确定性概率与 22 章"截面中位宽 1.24×10⁻³ 个 σ"还没同框（一个是概率、一个是宽度），不等式没写成。</p>',
  sim(cfg, api) {
    const C = AM.colors, NA = NA9, GR = GR9, DA = DA9;
    const fx = (v, d) => isFinite(v) ? v.toFixed(d) : '−∞', ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—';
    const txt = (cx, x, y, s, col, al) => { cx.font = '11px ui-monospace, Consolas, monospace'; cx.fillStyle = col || C.text; cx.textAlign = al || 'left'; cx.textBaseline = 'top'; cx.fillText(s, x, y); };
    const fin = v => isFinite(v) ? v : NaN;
    const mx = a => { let v = -Infinity; for (const x of a) if (isFinite(x) && x > v) v = x; return v; };
    const mn = a => { let v = Infinity; for (const x of a) if (isFinite(x) && x < v) v = x; return v; };
    const ph = au => 'Φ 表偏差：中段最大 ' + ex(au.mm, 2) + '（正 ' + au.pos + '／负 ' + au.neg + '＝方向不系统）'
      + '、深尾最大 ' + ex(au.md, 2) + '（' + au.posd + '/' + au.deep.length + ' 偏大＝把 P 报大）';
    function panel(cx, W, H, pad, series, opt, empty) {
      if (!series.some(s => s.y && s.y.some(v => isFinite(v)))) {
        AM.frame(cx, W, H, pad); txt(cx, pad.l + 6, pad.t + 6, opt.title || '', C.text);
        (empty || ['这一档没有可画的数']).forEach((l, i) => txt(cx, pad.l + 6, pad.t + 20 + i * 13, l, C.dim));
        return; }
      AM.plot(cx, W, H, pad, series.map(s => ({ ...s, y: s.y && s.y.map(fin) })), opt);
    }
    const boxm = r => { const u = Math.max(1e-12, r.u()), q = r.u(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q); };

    /* ── 题目：与 21–26 章同一个默认态 ── */
    function problem(eps, M, T, gam) {
      const KK = AM.RS.matK(T, M, GR, DA), sTrue = GR.map(w => AM.RS.lore(w, W021(20), gam));
      const y0 = KK.map(row => row.reduce((a, b, j) => a + b * sTrue[j], 0)), rr = AM.rng(7);
      const y = y0.map((v, i) => v * (1 + eps * boxm(rr))), shape = GR.map(w => AM.RS.lore(w, W021(20), gam * 20));
      let a0 = 0, de = 0;
      for (let i = 0; i < M; i++) { let ks = 0; for (let j = 0; j < NA; j++) ks += KK[i][j] * shape[j]; if (ks > 0) { a0 += y[i] / ks; de++; } }
      const m = shape.map(v => Math.max(1e-300, (a0 / de) * v)), sig = y.map(v => Math.max(1e-300, eps * v));
      const P = AM.RS.postOf(KK, y, m, Math.pow(10, 1.18) * m[0], sig); if (!P) return null;
      return { P, m };
    }
    const ORD = Array.from({ length: NA }, (v, j) => j);
    const subOf = (A, idx) => ({ R: idx.map(i => idx.map(j => A.R[i][j])), h: idx.map(i => A.nu[i]), idx });
    const ruleOf = (A, k) => { const b = Array.from({ length: A.p }, (v, j) => j);
      if (k === 0) return b; if (k === 1) return b.slice().sort((a, c) => A.nu[a] - A.nu[c]);
      if (k === 2) return AM.LR.maxPivot(A.R).ord;
      if (k === 3) return b.slice().sort((a, c) => A.lev[c] - A.lev[a]);
      return b.slice().sort((a, c) => A.lev[a] - A.lev[c]); };
    const NDIR = p => p === 2 ? 400 : (p === 3 ? 32 : 16);        /* 一击实测 7 ms／149 ms；p＝4 起要 4 s（见 MC_MS 那段注释） */

    /* 滑杆的初值必须从 cfg 来（外壳 rebuild 时用当前 cfg 重建控制器：忽略它＝重置后档位与滑杆不同步） */
    const cl = (v, d, lo, hi) => Math.max(lo, Math.min(hi, isFinite(+v) ? Math.round(+v) : d));
    let gear = cl(cfg && cfg.mod, 0, 0, 4), pp = cl(cfg && cfg.p, 4, 2, 8), kk = cl(cfg && cfg.K, 1, 0, PK27.length - 1),
      tv = cl(cfg && cfg.tol, 0, 0, 3), npv = cl(cfg && cfg.np, 3, 0, NP27.length - 1),
      lad = cl(cfg && cfg.lad, 5, 0, PP27.length - 1), src = cl(cfg && cfg.src, 1, 0, 1), rung = 0;
    const S = { A: null, ind: true, rows: [[], [], [], [], []], ms: 0, key: '' };
    const KOF = () => PK27[Math.max(0, Math.min(PK27.length - 1, kk))];
    const TOLV = () => TOL27[Math.max(0, Math.min(3, tv))];
    const NPV = () => NP27[Math.max(0, Math.min(NP27.length - 1, npv))];
    const LEN = () => [PP27.length, PK27.length + TOL27.length, PP27.length, SEEDS27.length + CV27.length, 7][gear];
    /* 格签按档分岔——写成"五元素的数组再取 [gear]"会把别的档也求值一遍，
       于是 rung 超出那一档阶梯长度时 TOL27[...] 先炸（27 章的档 3 有 12 格，正是它撞出来的）。 */
    const tag = () => {
      if (gear === 0) return 'p＝' + PP27[Math.min(PP27.length - 1, rung)] + ' 两路互验';
      if (gear === 1) return rung < PK27.length ? 'K＝' + PK27[rung] + ' 一块板 对 二分'
        : 'tol＝' + TOL27[Math.min(TOL27.length - 1, rung - PK27.length)].toExponential(0) + ' 阶梯';
      if (gear === 2) return 'p＝' + PP27[Math.min(PP27.length - 1, rung)];
      if (gear === 3) return rung < SEEDS27.length ? '种子 ' + SEEDS27[rung] : 'cv 阶梯 p＝' + CV27[Math.min(CV27.length - 1, rung - SEEDS27.length)];
      return rung < 5 ? RUL27[rung] : (rung === 5 ? 'Φ 表偏差扫描' : '换一张 Φ 的读数差'); };
    const QUAD = (c, o) => AM.QR.rec(c.R, c.h, Object.assign({ ind: S.ind, ms: REC_MS }, o));
    const MCRUN = (c, np, sd, nb) => AM.QR.mc(c.R, c.h, np, sd, { ind: S.ind, nb: nb, ms: MC_MS });

    /* ── 阶梯：每一击算一格（重活不重复），走完回绕 ── */
    function grow(i) {
      const A = S.A; if (!A) return; const t0 = Date.now();
      if (gear === 0) {                                  /* p 上的两路互验 */
        if (S.rows[0][i]) return; const p = PP27[i], c = subOf(A, ORD.slice(0, p));
        const g = QUAD(c, { K: 8, tol: TOLV(), cap: 10, budget: BUD27 });
        const nD = NDIR(p), canD = p <= 3;                         /* 实测：p＝3 那一对网格 0.7 s，p＝4 的 N＝12 已经 4.0 s
                                                                     ⇒ 互验做到 p＝3；更高维这一格只摆递推，理由印在读数里 */
        const d1 = canD ? AM.QR.direct(c.R, c.h, { N: nD, ind: S.ind }) : null;
        const d2 = canD ? AM.QR.direct(c.R, c.h, { N: nD * 2, ind: S.ind }) : null;
        const sh = p === 2 ? (() => { const rho = c.R[0][1];
          const z = AM.QR.rec([[1, rho], [rho, 1]], [0, 0], { K: 8, tol: 1e-6, cap: 10, budget: BUD27, ind: S.ind });
          return { rho, ex: Math.log(0.25 + Math.asin(rho) / (2 * Math.PI)), got: z.ln }; })() : null;
        S.rows[0][i] = { p, rec: g.ln, ev: g.evals, over: g.over, dir: d2 ? d2.ln : NaN,
          self: d2 ? d2.ln - d1.ln : NaN, sh, dfc: d2 ? g.ln - d2.ln : NaN, canD };
      } else if (gear === 1) {                           /* 前六格＝同一 K 上"一块板"对"二分"；后四格＝tol 阶梯 */
        if (S.rows[1][i]) return; const c = subOf(A, ORD.slice(0, pp));
        if (i < PK27.length) {
          const K = PK27[i];
          const f = QUAD(c, { K, tol: 1e-13, cap: 0, force: true, budget: BUD27 });
          const a = QUAD(c, { K, tol: TOLV(), cap: 10, budget: BUD27 });
          S.rows[1][i] = { K, f: f.ln, fe: f.evals, a: a.ln, ae: a.evals, over: a.over || f.over };
        } else {
          const t = TOL27[i - PK27.length];
          const g = QUAD(c, { K: 8, tol: t, cap: 10, budget: BUD27 });
          S.rows[1][i] = { tl: t, ln: g.ln, e: g.evals, over: g.over };
        }
      } else if (gear === 2) {                           /* 因子数上的三条墙 */
        if (S.rows[2][i]) return; const p = PP27[i], c = subOf(A, ORD.slice(0, p));
        const g = QUAD(c, { K: 8, tol: TOLV(), cap: 10, budget: BUD27 });
        const st = AM.BX.machine(AM.LR.chol(c.R, p), c.h, 't').run(BX_KNIFE).stat();
        const mc = MCRUN(c, 200000, 777, 100);
        S.rows[2][i] = { p, ev: g.evals, got: isFinite(g.ln) && !g.over, ln: g.ln, lo: st.lo, hi: st.hi, w: st.hi - st.lo,
          hasLo: isFinite(st.lo), cov: st.cov > -745 ? Math.exp(st.cov) : 0, cv: mc.cv, neff: mc.neff, mln: mc.ln, n: mc.n, stopped: mc.stopped };
      } else if (gear === 3) {                           /* 前 5 格＝五个种子 对 真值；后 7 格＝cv／n_eff 沿维数（一格一维） */
        if (i < SEEDS27.length) {
          if (!S.rows[3].truth) S.rows[3].truth = QUAD(subOf(A, ORD.slice(0, pp)), { K: 8, tol: TOLV(), cap: 10, budget: BUD27 }).ln;
          if (S.rows[3][i]) return; const c = subOf(A, ORD.slice(0, pp));
          S.rows[3][i] = MCRUN(c, NPV(), SEEDS27[i], Math.max(20, Math.floor(NPV() / 2000)));
        } else { const j = i - SEEDS27.length; if (!S.rows[3].lad) S.rows[3].lad = [];
          if (S.rows[3].lad[j]) return; const p = CV27[j], cc = subOf(A, ORD.slice(0, p));
          const o = MCRUN(cc, 200000, 777, 100);
          S.rows[3].lad[j] = { p, cv: o.cv, neff: o.neff, ratio: o.ratio, ln: o.ln, se: o.seN, n: o.n, stopped: o.stopped }; }
      } else {                                           /* 选格与表示 */
        if (i < 5) { if (S.rows[4][i]) return; const c = subOf(A, ruleOf(S.A, i).slice(0, pp));
          const g = QUAD(c, { K: 8, tol: TOLV(), cap: 10, budget: BUD27 });
          const st = AM.BX.machine(AM.LR.chol(c.R, c.h.length), c.h, 't').run(BX_KNIFE).stat();
          S.rows[4][i] = { name: RUL27[i], ln: g.ln, ev: g.evals, got: isFinite(g.ln), lo: st.lo, hi: st.hi,
            inb: isFinite(g.ln) && g.ln >= st.lo - 1e-9 && g.ln <= st.hi + 1e-9 };
        } else if (i === 5) { if (S.rows[4][5]) return; const r2 = AM.rng(5), mid = [], deep = [];
          for (let k = 0; k < 400; k++) { const x = -11 + 21 * r2.u(), d = AM.RS.lnQ(-x) - AM.QR.lnPhiInd(x); mid.push([x, Math.abs(d), d]); }
          for (let k = 0; k < 120; k++) { const x = -60 + 6 * r2.u(), d = AM.RS.lnQ(-x) - AM.QR.lnPhiInd(x); deep.push([x, Math.abs(d), d]); }
          mid.sort((a, b) => a[0] - b[0]); deep.sort((a, b) => a[0] - b[0]);
          const cnt = (a) => a.filter(v => v[2] > 0).length;
          S.rows[4][5] = { mid, deep, mm: mx(mid.map(v => v[1])), md: mx(deep.map(v => v[1])),
            pos: cnt(mid), neg: mid.length - cnt(mid), posd: cnt(deep) };
        } else { if (S.rows[4][6]) return; const tab = [];
          for (const p of [2, 3, 4]) { const c = subOf(A, ORD.slice(0, p));
            tab.push({ p, t: AM.QR.rec(c.R, c.h, { K: 8, tol: TOLV(), cap: 10, budget: BUD27, ind: false }).ln,
              i: AM.QR.rec(c.R, c.h, { K: 8, tol: TOLV(), cap: 10, budget: BUD27, ind: true }).ln }); }
          S.rows[4][6] = { tab }; }
      }
      S.ms = Date.now() - t0;
    }
    function reset() { S.rows = [[], [], [], [], []]; rung = 0; }
    function read() {
      const k = [gear, pp, KOF(), tv, npv, lad, src].join('|');
      if (S.key !== k) { S.key = k; S.ind = Math.round(src) !== 0;
        const pb = problem(0.01, 24, 300, 5e-4); S.A = pb ? AM.LR.acc(pb.P, pb.m) : null; reset(); }
      grow(rung);
    }
    function step() { read(); rung = (rung + 1) % LEN(); grow(rung); api.status(ready()); }
    function set(k, v) {
      if (k === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (k === 'p') pp = Math.max(2, Math.min(8, Math.round(v)));
      else if (k === 'K') kk = Math.max(0, Math.min(PK27.length - 1, Math.round(v)));
      else if (k === 'tol') tv = Math.max(0, Math.min(3, Math.round(v)));
      else if (k === 'np') npv = Math.max(0, Math.min(NP27.length - 1, Math.round(v)));
      else if (k === 'lad') lad = Math.max(0, Math.min(PP27.length - 1, Math.round(v)));
      else if (k === 'src') src = Math.round(v);
      S.key = '';                                    /* 让下一次 read() 重算（阶梯按档清） */
    }
    function ready() { if (!S.A) return '题目解不出来：把噪声抬起来';
      return '默认态（ω₀＝' + W021(20).toExponential(3) + '、γ＝5.0e-4、M＝24、T＝300 K、噪声 1 %、α＝10^1.18·m₀）　档 ' + gear
        + '／p＝' + pp + '／K＝' + KOF() + '／tol＝' + TOLV().toExponential(0) + '／条数 ' + NPV() + '／Φ＝' + (S.ind ? '当场求积' : 'lnQ 表')
        + '　本档第 ' + (rung + 1) + '/' + LEN() + ' 格：' + tag() + '（上一击 ' + S.ms + ' ms）'; }

    /* ── 主画布：上横条擦一次之外一律 keep:true ── */
    function strip(cx, W, H) {
      AM.frame(cx, W, H, { l: 10, t: 8, r: 10, b: H - 110, keep: true });
      const n = LEN(), A = S.A;
      cx.fillStyle = C.grid; cx.fillRect(24, 16, W - 76, 8);
      cx.fillStyle = C.cyan; cx.fillRect(24, 16, (W - 76) * (rung + 1) / n, 8);
      txt(cx, 14, 30, ['两路确定性互验：比值核递推 对 面板化直接求积（后者不碰反函数也不碰比值核），再对 p＝2 的 Sheppard 闭式',
        '每层一块板 与 自适应二分 两族同框：位数与叶子一起报',
        '同一根 p 轴上三种货币各买到什么：求积的叶、区间的宽与覆盖率、抽样的 n_eff',
        '五个种子的读数跨度 对 自报 se——真值就是档 0 那条确定性轴',
        '选一把尺子要花多少叶、Φ 那张表偏多少'][gear], C.amber);
      txt(cx, 24, 46, '本档第 ' + (rung + 1) + '/' + n + ' 格：' + tag() + '　上一击 ' + S.ms + ' ms　单击叶子上限 ' + (BUD27 / 1e6).toFixed(1) + '×10⁶', C.text);
      txt(cx, 24, 62, '题面：ω₀＝' + W021(20).toExponential(3) + '、γ＝5.0e-4、M＝24、T＝300 K、噪声 1 %　这页的题＝自然序前 ' + pp + ' 格、每层 K＝' + KOF() + '、tol＝' + TOLV().toExponential(0) + '、Φ＝' + (S.ind ? '当场求积' : 'lnQ 表'), C.dim);
      if (A) txt(cx, 24, 78, '同一根针（26 章的账）：tr G＝' + A.trG.toFixed(6) + ' 个方向、杠杆 ℓ∈[' + A.levMin.toFixed(4) + ', ' + A.levMax.toFixed(4) + ']、R 的最小本征值 ' + A.re[0].toExponential(2), C.dim);
      txt(cx, W - 26, 30, '按 单步 走一格', C.dim, 'right');
    }
    function panels(cx, W, H) {
      const y = 126, split = Math.round(W * 0.52), rows = S.rows[gear];
      const p1 = { l: 10, t: y, r: W - split + 6, b: 8, keep: true }, p2 = { l: split + 14, t: y, r: 10, b: 8, keep: true };
      const xs = rows.map((r, i) => i);
      if (gear === 0) {
        panel(cx, W, H, p1, [{ x: xs, y: rows.map(r => r.rec), color: C.cyan, label: '比值核递推', dots: true },
          { x: xs, y: rows.map(r => r.dir), color: C.violet, dash: [4, 4], label: '面板化直接求积', dots: true },
          { x: [0], y: [rows.length && rows[0].sh ? rows[0].sh.got : NaN], color: C.amber, label: 'p＝2：同一台机器搬到 h＝0', dots: true }],
          { title: '① 两条确定性通路 对 闭式', xlab: '因子数 p（2..5）', ylab: 'lnP' });
        panel(cx, W, H, p2, [{ x: xs, y: rows.map(r => Math.max(1e-300, Math.abs(r.dfc))), color: C.red, label: '两路互差', dots: true },
          { x: xs, y: rows.map(r => Math.max(1e-300, Math.abs(r.self))), color: C.green, label: '直接通路加密一倍自漂', dots: true },
          { x: [0], y: [rows.length && rows[0].sh ? Math.max(1e-300, rows[0].sh.got - rows[0].sh.ex) : NaN], color: C.amber, label: 'h＝0 那台对闭式的差', dots: true },
          { x: [0, 1, 2, 3], y: [1e-13, 1e-13, 1e-13, 1e-13], color: C.dim, label: '机器精度地板 1e-13' }],
          { title: '② 互差全在 10⁻¹⁰ 以下（半对数）', xlab: '第几格', ylab: '|差| nats', log: true });
        const r = rows[rung] || rows[0];
        if (r) txt(cx, 12, H - 22, '本格 p＝' + r.p + '：递推 ' + fx(r.rec, 9) + '　直接 '
          + (r.canD ? fx(r.dir, 9) + '　互差 ' + ex(r.dfc, 1) : '那条在这一维买不起（(2N)^p 张面板）')
          + (r.sh ? '　而 h＝0 那台对 Sheppard 差 ' + ex(r.sh.got - r.sh.ex, 1) : '') + '　叶 ' + r.ev.toExponential(2) + (r.over ? '（撞预算）' : ''), C.text);
      } else if (gear === 1) {
        const kk = rows.filter(r => r && r.K), tl = rows.filter(r => r && r.tl);
        panel(cx, W, H, p1, [{ x: kk.map(r => r.K), y: kk.map(r => r.f), color: C.red, label: '一块板（不加密）', dots: true },
          { x: kk.map(r => r.K), y: kk.map(r => r.a), color: C.cyan, label: '二分（tol＝本页旋钮）', dots: true },
          { x: tl.map(r => 0), y: tl.map(r => r.ln), color: C.amber, label: '（后四格是 tol 阶梯，见下）' }],
          { title: '① 位数：一块板 对 二分（p＝' + pp + '）', xlab: '每层结点 K', ylab: 'lnP' });
        panel(cx, W, H, p2, [{ x: kk.map(r => r.K), y: kk.map(r => Math.max(1, r.fe)), color: C.red, label: '一块板的叶', dots: true },
          { x: kk.map(r => r.K), y: kk.map(r => Math.max(1, r.ae)), color: C.cyan, label: '二分的叶', dots: true },
          { x: kk.map(r => r.K), y: kk.map(() => BUD27), color: C.violet, dash: [4, 4], label: '单击上限 ' + (BUD27 / 1e6).toFixed(1) + '×10⁶' }],
          { title: '② 价钱：叶数随 K（半对数）', xlab: '每层结点 K', ylab: '叶', log: true });
        const r = rows[rung] || rows[0];
        if (r && r.K) txt(cx, 12, H - 22, '本格 K＝' + r.K + '：一块板 ' + fx(r.f, 6) + ' 叶 ' + r.fe.toExponential(2) + '　二分 ' + fx(r.a, 6) + ' 叶 ' + r.ae.toExponential(2)
          + '　两把之差 ' + ex(r.a - r.f, 1) + ' nats（这就是"不加密"欠下的量）' + (r.over ? '　★撞预算（这一维这一阈值买不起）' : ''), C.text);
        else if (r) txt(cx, 12, H - 22, '本格 tol＝' + r.tl.toExponential(0) + '：lnP ' + fx(r.ln, 7) + '　叶 ' + r.e.toExponential(2) + (r.over ? '　★撞预算 ⇒ 读数不出（不是不准，是买不起）' : ''), C.text);
      } else if (gear === 2) {
        panel(cx, W, H, p1, [{ x: rows.map(r => r.p), y: rows.map(r => r.got ? Math.max(1, r.ev) : NaN), color: C.cyan, label: '求积：买到 ' + TOLV().toExponential(0) + ' 要的叶', dots: true },
          { x: rows.map(r => r.p), y: rows.map(r => Math.max(1e-300, r.w)), color: C.violet, label: '区间：' + BX_KNIFE + ' 刀的宽 (nats)', dots: true },
          { x: rows.map(r => r.p), y: rows.map(r => Math.max(1e-300, r.neff)), color: C.amber, label: '抽样：一击 ' + MC_MS + ' ms 实跑到的 n_eff', dots: true }],
          { title: '① 同一根 p 轴、三种货币（半对数）', xlab: '因子数 p', ylab: '叶｜宽｜n_eff', log: true });
        panel(cx, W, H, p2, [{ x: rows.map(r => r.p), y: rows.map(r => r.got ? 0 : 1), color: C.cyan, label: '求积买不起＝1', dots: true },
          { x: rows.map(r => r.p), y: rows.map(r => r.hasLo ? 0 : 1), color: C.violet, label: '区间下界不存在＝1', dots: true },
          { x: rows.map(r => r.p), y: rows.map(r => r.cv > 3 ? 1 : 0), color: C.amber, label: '抽样 cv＞3＝1', dots: true }],
          { title: '② 三堵墙各在哪一维塌（1＝塌）', xlab: 'p', ylab: '', y0: -0.25, y1: 1.5, dots: true });
        const r = rows[Math.min(rows.length - 1, rung)];
        if (r) txt(cx, 12, H - 22, '本格 p＝' + r.p + '：求积 ' + (r.got ? fx(r.ln, 6) + '（叶 ' + r.ev.toExponential(2) + '）' : '买不起（≥上限）')
          + '　区间 [' + (r.hasLo ? fx(r.lo, 3) : '−∞') + ', ' + fx(r.hi, 3) + '] 宽 ' + r.w.toFixed(3) + ' 覆 ' + r.cov.toFixed(4)
          + '　抽样 cv ' + r.cv.toFixed(2) + ' n_eff ' + r.neff.toFixed(1) + '（区间 ' + BX_KNIFE + ' 刀／抽样实跑 ' + r.n + ' 条）', C.text);
      } else if (gear === 3) {
        const runs = rows.filter(r => r && r.ln !== undefined), truth = rows.truth, xs2 = runs.map((r, i) => i);
        panel(cx, W, H, p1, [{ x: xs2, y: runs.map(r => r.ln), color: C.cyan, label: '五个种子的 lnP', dots: true },
          { x: xs2, y: runs.map(() => truth), color: C.amber, dash: [4, 4], label: '确定性真值（求积）' },
          { x: xs2, y: runs.map(r => r.ln - r.seN), color: C.dim, label: '读数 ∓1 se（自报）' },
          { x: xs2, y: runs.map(r => r.ln + r.seN), color: C.dim }],
          { title: '① 读数散布 对 真值（p＝' + pp + '、' + NPV() + ' 条）', xlab: '第几发', ylab: 'lnP' });
        const sprd = runs.length > 1 ? mx(runs.map(r => r.ln)) - mn(runs.map(r => r.ln)) : NaN;
        panel(cx, W, H, p2, [{ x: xs2, y: runs.map(() => Math.max(1e-300, sprd)), color: C.red, label: '五发的跨度', dots: true },
          { x: xs2, y: runs.map(r => Math.max(1e-300, r.seN)), color: C.cyan, label: '自报 se（sd/√n）', dots: true },
          { x: xs2, y: runs.map(r => Math.max(1e-300, r.seB)), color: C.violet, label: '分块 se', dots: true }],
          { title: '② 跨度／se＝' + (runs.length ? (sprd / runs[0].seN).toFixed(1) : '—') + '（1.5–6＝诚实，半对数）', xlab: '第几发', ylab: 'nats', log: true });
        if (runs.length) txt(cx, 12, H - 22, '真值 ' + fx(truth, 6) + '　读数 ' + runs.map(r => r.ln.toFixed(5)).join(' ') + '　跨度 ' + ex(sprd, 2)
          + '＝' + (sprd / runs[0].seN).toFixed(1) + ' 个 se　cv ' + runs[0].cv.toFixed(3) + '　n_eff ' + runs[0].neff.toFixed(0), C.text);
      } else {
        const rr = rows.filter(r => r && r.name), xs2 = rr.map((r, i) => i), au = rows[5], tb = rows[6];
        panel(cx, W, H, p1, [{ x: xs2, y: rr.map(r => Math.max(1, r.ev)), color: C.cyan, label: '叶数', dots: true },
          { x: xs2, y: rr.map(r => r.got ? r.ln : NaN), color: C.amber, label: '读数 lnP', dots: true }],
          { title: '① 选一把尺子（p＝' + pp + '、tol＝10⁻⁵）：叶 对 读数', xlab: '尺子', ylab: '叶｜lnP', log: true });
        panel(cx, W, H, p2, au ? [{ x: au.mid.map(v => v[0]), y: au.mid.map(v => Math.max(1e-12, v[1])), color: C.red, label: '|lnQ 表 − 当场求积|（|x|≤11）' },
          { x: au.deep.map(v => v[0]), y: au.deep.map(v => Math.max(1e-12, v[1])), color: C.violet, label: '深尾段 x∈[−60,−54]' }]
          : [{ x: [], y: [], color: C.red, label: '等第 6 格' }],
          { title: '② 表示层的账：表偏多少（半对数）', xlab: 'x', ylab: '|差| nats', log: true },
          ['这一格还没走：按 单步 扫 Φ 的偏差']);
        txt(cx, 12, H - 22, rung < 5 && rr[rung] ? '本格 ' + rr[rung].name + '：lnP ' + fx(rr[rung].ln, 5) + '　叶 ' + rr[rung].ev.toExponential(2)
          + '　夹逼 [' + fx(rr[rung].lo, 3) + ', ' + fx(rr[rung].hi, 3) + ']　在里面？' + (rr[rung].inb ? '是' : '否')
          : (rung === 5 && au ? ph(au)
            : (tb ? '换 Φ 的读数差：' + tb.tab.map(t => 'p' + t.p + ' ' + ex(t.t - t.i, 1)).join('　') : '等这一格算完')), C.text);
      }
    }
    function draw(cx, W, H) { cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H); read(); strip(cx, W, H); panels(cx, W, H); }

    /* ── 图表带：一行四格；pad 全按相对边距写（b 是 26，不是 H−26） ── */
    function chart(cx, W, H) {
      cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H);
      const q = Math.round(W / 4), box = i => ({ l: (i === 0 ? 40 : i * q + 12), t: 14, r: W - (i + 1) * q + (i < 3 ? -6 : 2), b: 26, keep: true });
      if (!S.A) return; const rows = S.rows[gear], xs = rows.map((r, i) => i);
      if (gear === 0) {
        panel(cx, W, H, box(0), [{ x: xs, y: rows.map(r => Math.max(1e-300, Math.abs(r.dfc))), color: C.red, label: '两路互差', dots: true },
          { x: xs, y: rows.map(r => Math.max(1e-300, Math.abs(r.self))), color: C.green, label: '加密一倍自漂', dots: true }],
          { title: '① 互差（半对数）', xlab: '第几格', ylab: '|差|', log: true });
        panel(cx, W, H, box(1), [{ x: rows.map(r => r.p), y: rows.map(r => Math.max(1, r.ev)), color: C.cyan, label: '递推的叶', dots: true }],
          { title: '② 递推花多少叶', xlab: 'p', ylab: '叶', log: true });
        panel(cx, W, H, box(2), [{ x: rows.map(r => r.p), y: rows.map(r => r.rec), color: C.cyan, label: 'lnP（真值轴）', dots: true },
          { x: rows.map(r => r.p), y: rows.map(r => r.dir), color: C.violet, dash: [4, 4], label: '直接求积', dots: true }],
          { title: '③ 确定性真值轴', xlab: 'p', ylab: 'lnP' });
        rows.forEach((r, i) => txt(cx, 40 + (i % 2) * 440, 190 + Math.floor(i / 2) * 14,
          'p＝' + r.p + ' 递推 ' + fx(r.rec, 9) + ' 直接 ' + (r.canD ? fx(r.dir, 9) + ' 差 ' + ex(r.dfc, 1) : '买不起'), i === rung ? C.amber : C.dim));
        if (rows[0] && rows[0].sh) txt(cx, 40, 226, 'p＝2、h＝0、ρ＝' + rows[0].sh.rho.toFixed(4) + '：闭式 ' + fx(rows[0].sh.ex, 9) + ' 对 本机 ' + fx(rows[0].sh.got, 9) + ' 差 ' + ex(rows[0].sh.got - rows[0].sh.ex, 1), C.cyan);
      } else if (gear === 1) {
        const kk = rows.filter(r => r && r.K), tl = rows.filter(r => r && r.tl);
        panel(cx, W, H, box(0), [{ x: kk.map(r => r.K), y: kk.map(r => Math.max(1e-300, Math.abs(r.a - r.f))), color: C.violet, label: '二分把读数挪了多少', dots: true }],
          { title: '① 同一 K 上两把之差（半对数）', xlab: 'K', ylab: '|Δ| nats', log: true });
        panel(cx, W, H, box(1), [{ x: kk.map(r => r.K), y: kk.map(r => Math.max(1, r.fe)), color: C.red, label: '一块板叶数', dots: true },
          { x: kk.map(r => r.K), y: kk.map(r => Math.max(1, r.ae)), color: C.cyan, label: '二分叶数', dots: true }],
          { title: '② 叶数', xlab: 'K', ylab: '叶', log: true });
        panel(cx, W, H, box(2), [{ x: tl.map((r, i) => i), y: tl.map(r => Math.max(1, r.e)), color: C.amber, label: '叶随 tol', dots: true }],
          { title: '③ tol 阶梯的叶（后四格）', xlab: '10⁻³…10⁻⁶', ylab: '叶', log: true });
        panel(cx, W, H, box(3), [{ x: tl.map((r, i) => i), y: tl.map(r => r.ln), color: C.green, label: 'lnP 随 tol', dots: true }],
          { title: '④ 读数随 tol：漂移＝位数', xlab: '10⁻³…10⁻⁶', ylab: 'lnP' });
        txt(cx, 40, 200, 'K 阶梯：' + kk.map(r => 'K' + r.K + ' 两块差 ' + ex(r.a - r.f, 1)).join('　'), C.dim);
        txt(cx, 40, 216, 'tol 阶梯：' + tl.map(r => r.tl.toExponential(0) + '→' + r.e.toExponential(1) + ' 叶 ' + fx(r.ln, 6) + (r.over ? '★买不起' : '')).join('　'), C.text);
      } else if (gear === 2) {
        panel(cx, W, H, box(0), [{ x: rows.map(r => r.p), y: rows.map(r => Math.max(1e-300, r.w)), color: C.violet, label: '定理的宽', dots: true }],
          { title: '① 区间 12800 刀的宽', xlab: 'p', ylab: 'nats', log: true });
        panel(cx, W, H, box(1), [{ x: rows.map(r => r.p), y: rows.map(r => Math.min(1, Math.max(0, r.cov))), color: C.violet, label: '认证覆盖率', dots: true }],
          { title: '② 覆盖率塌到哪一维', xlab: 'p', ylab: '覆', y0: -0.05, y1: 1.05 });
        panel(cx, W, H, box(2), [{ x: rows.map(r => r.p), y: rows.map(r => Math.max(1e-300, r.cv)), color: C.red, label: 'cv', dots: true },
          { x: rows.map(r => r.p), y: rows.map(r => Math.max(1e-300, r.neff)), color: C.amber, label: 'n_eff', dots: true }],
          { title: '③ 抽样：cv 与 n_eff', xlab: 'p', ylab: '', log: true });
        panel(cx, W, H, box(3), [{ x: rows.map(r => r.p), y: rows.map(r => r.got ? Math.max(1, r.ev) : NaN), color: C.cyan, label: '求积的叶', dots: true }],
          { title: '④ 求积买到第几维', xlab: 'p', ylab: '叶', log: true });
        const pe = PP27[Math.max(0, Math.min(PP27.length - 1, lad))], dk = pe - LAD27.p,
          ye = LAD27.leaves * Math.pow(LAD27.base, dk), ylo = LAD27.leaves * Math.pow(LAD27.low, dk);
        txt(cx, 40, 200, '外推到 p＝' + pe + '（锚＝实测 p＝5 的 2.54×10⁷ 叶）：底数 48 ⇒ ' + ex(ye, 1) + ' 叶＝按本站实测 '
          + LAD27.rate.toExponential(1) + ' 叶/秒跑 ' + ex(ye / LAD27.rate / 3.15e7, 1) + ' 年；最省的底数 26 也要 ' + ex(ylo, 1) + ' 叶', C.text);
        txt(cx, 40, 216, '同一维上区间仍给得出上界（' + fx(rows.length ? rows[rows.length - 1].hi : NaN, 3) + '＝最后一格），而抽样只剩几条码', C.dim);
      } else if (gear === 3) {
        const runs = rows.filter(r => r && r.ln !== undefined), truth = rows.truth, cl = (rows.lad || []).filter(Boolean);
        panel(cx, W, H, box(0), [{ x: runs.map((r, i) => i), y: runs.map(r => r.ln), color: C.cyan, label: '读数', dots: true },
          { x: runs.map((r, i) => i), y: runs.map(() => truth), color: C.amber, dash: [4, 4], label: '真值' }],
          { title: '① 五发 对 真值', xlab: '第几发', ylab: 'lnP' });
        panel(cx, W, H, box(1), [{ x: cl.map(r => r.p), y: cl.map(r => Math.max(1e-300, r.cv)), color: C.red, label: 'cv', dots: true }],
          { title: '② cv 随 p（半对数）', xlab: 'p', ylab: 'cv', log: true });
        panel(cx, W, H, box(2), [{ x: cl.map(r => r.p), y: cl.map(r => Math.max(1e-300, r.neff)), color: C.amber, label: 'n_eff', dots: true }],
          { title: '③ n_eff 随 p（半对数）', xlab: 'p', ylab: 'n_eff', log: true });
        panel(cx, W, H, box(3), [{ x: cl.map(r => r.p), y: cl.map(r => Math.max(1e-300, r.ratio)), color: C.violet, label: '最大/均值', dots: true }],
          { title: '④ 谁在独占均值', xlab: 'p', ylab: '最大/均值', log: true });
        const sprd = runs.length > 1 ? mx(runs.map(r => r.ln)) - mn(runs.map(r => r.ln)) : NaN;
        txt(cx, 40, 200, '跨度 ' + ex(sprd, 2) + '／自报 se ' + (runs[0] ? ex(runs[0].seN, 2) : '—') + ' ⇒ ' + (runs[0] ? (sprd / runs[0].seN).toFixed(1) : '—') + ' 个 se（1.5–6 才算诚实）', C.text);
        txt(cx, 40, 216, cl.length ? 'n_eff 滑坡：' + cl.map(r => 'p' + r.p + '→' + r.neff.toExponential(1)).join('　') : '', C.dim);
      } else {
        const rr = rows.filter(r => r && r.name), au = rows[5], tb = rows[6];
        panel(cx, W, H, box(0), [{ x: rr.map((r, i) => i), y: rr.map(r => Math.max(1, r.ev)), color: C.cyan, label: '叶数', dots: true }],
          { title: '① 五把尺子的叶', xlab: '尺子', ylab: '叶', log: true });
        panel(cx, W, H, box(1), [{ x: rr.map((r, i) => i), y: rr.map(r => r.got ? r.ln : NaN), color: C.amber, label: '读数', dots: true }],
          { title: '② 每把尺读到的 lnP', xlab: '尺子', ylab: 'lnP' });
        panel(cx, W, H, box(2), [{ x: rr.map((r, i) => i), y: rr.map(r => r.inb ? 1 : 0), color: rr.length && rr.every(r => r.inb) ? C.green : C.red, label: '落在夹逼里＝1', dots: true }],
          { title: '③ 定理对表：应全＝1', xlab: '尺子', ylab: '在？', y0: -0.25, y1: 1.4, dots: true });
        panel(cx, W, H, box(3), tb ? [{ x: tb.tab.map(r => r.p), y: tb.tab.map(r => Math.max(1e-12, r.t - r.i)), color: C.red, label: '|表 − 独|', dots: true }]
          : [{ x: rr.map((r, i) => i), y: rr.map(r => Math.max(1e-300, r.hi - r.lo)), color: C.violet, label: '夹逼的宽', dots: true }],
          { title: tb ? '④ 换一张 Φ 差多少' : '④ 各把尺子的宽', xlab: tb ? 'p' : '尺子', ylab: 'nats', log: true });
        txt(cx, 40, 200, au ? ph(au) : '按 单步 走到第 6 格扫 Φ 的偏差', C.text);
        txt(cx, 40, 216, '同一 p＝' + pp + '：叶的极差 ' + (rr.length ? ex(mx(rr.map(r => r.ev)) - mn(rr.map(r => r.ev)), 2) : '—') + '　lnP 的极差 ' + (rr.length ? ex(mx(rr.map(r => r.ln)) - mn(rr.map(r => r.ln)), 2) : '—'), C.dim);
      }
    }

    function metrics() {
      const head = '［第 ' + (rung + 1) + '/' + LEN() + ' 格：' + tag() + '］', rows = S.rows[gear];
      if (!S.A) return [head + '题目解不出来', '—', '—', '—'];
      if (gear === 0) { const r = rows[rung] || rows[0]; if (!r) return [head + '等这一格算完', '—', '—', '—'];
        return [head + ' p＝' + r.p + ' 递推 ' + (r.over ? '撞到 ' + (BUD27 / 1e6).toFixed(1) + '×10⁶ 叶的上限⇒这一档买不起（没读完的连乘不是读数）' : fx(r.rec, 9)),
          r.canD ? '直接求积 ' + fx(r.dir, 9) + '　互差 ' + ex(r.dfc, 1)
          : '直接那条在 p＞4 买不起（(2N)^p 张面板＝' + Math.pow(2 * NDIR(r.p), r.p).toExponential(1) + '）⇒ 这一格只有递推读数',
          r.sh ? '另搬一台 h＝0 的：闭式 ' + fx(r.sh.ex, 9) + ' 对 本机 ' + fx(r.sh.got, 9) + '（差 ' + ex(r.sh.got - r.sh.ex, 1) + '）' : 'p＞2 没有闭式：靠两条独立通路互验',
          '叶 ' + r.ev.toExponential(2) + (r.over ? '（撞预算⇒读数不可用）' : '') + (r.canD ? '　自漂 ' + ex(r.self, 1) : '')]; }
      if (gear === 1) { const r = rows[rung] || rows[0]; if (!r) return [head + '等这一格算完', '—', '—', '—'];
        if (r.K) return [head + ' K＝' + r.K + ' 一块板 ' + fx(r.f, 6) + '（叶 ' + r.fe.toExponential(2) + '）',
          '同一 K 二分 ' + fx(r.a, 6) + '（叶 ' + r.ae.toExponential(2) + '）' + (r.over ? '★撞预算' : ''),
          '两把之差 ' + ex(r.a - r.f, 1) + ' nats＝"不加密"欠下的量',
          '本题 p＝' + pp + '、tol＝' + TOLV().toExponential(0) + '；后四格走 tol 阶梯'];
        const pr = rows[rung - 1] && rows[rung - 1].tl ? rows[rung - 1] : null;
        return [head + ' tol＝' + r.tl.toExponential(0) + '：lnP ' + fx(r.ln, 7), (pr ? '对上一档漂 ' + ex(r.ln - pr.ln, 1) + ' nats' : '第一档：没有更早可比'),
          '叶 ' + r.e.toExponential(2) + (r.over ? '★撞预算 ⇒ 这一档买不起（读数不出）' : ''), 'K＝8 固定；题面 p＝' + pp]; }
      if (gear === 2) { const r = rows[Math.min(rows.length - 1, rung)]; if (!r) return [head + '等这一格算完', '—', '—', '—'];
        return [head + ' p＝' + r.p + ' 求积：' + (r.got ? fx(r.ln, 6) + '（叶 ' + r.ev.toExponential(2) + '）' : '买不起（上限 ' + (BUD27 / 1e6).toFixed(1) + '×10⁶ 叶）'),
          '区间 [' + (r.hasLo ? fx(r.lo, 3) : '−∞') + ', ' + fx(r.hi, 3) + '] 宽 ' + r.w.toFixed(3) + ' 覆 ' + r.cov.toFixed(4) + '（' + BX_KNIFE + ' 刀）',
          '抽样 cv ' + r.cv.toFixed(2) + ' n_eff ' + r.neff.toFixed(1) + '／实跑 ' + r.n + ' 条（钟 ' + MC_MS + ' ms）　lnP ' + fx(r.mln, 4),
          '三堵墙：求积' + (r.got ? '在' : '塌') + '／区间下界' + (r.hasLo ? '在' : '塌') + '／抽样' + (r.cv > 3 ? '塌' : '在')]; }
      if (gear === 3) { const truth = rows.truth, runs = rows.filter(r => r && r.ln !== undefined), r = runs[runs.length - 1];
        const lad = (rows.lad || []).filter(Boolean), L = lad[lad.length - 1];
        if (rung >= SEEDS27.length) { if (!L) return [head + '等这一格算完', '—', '—', '—'];
          return [head + ' cv 阶梯走到 p＝' + L.p + '（已 ' + lad.length + '／' + CV27.length + ' 维）：cv ' + L.cv.toFixed(3) + '　n_eff ' + L.neff.toFixed(1),
            L.stopped ? '这一维没跑满 2×10⁵：' + MC_MS + ' ms 的钟只买到 ' + L.n + ' 条（cv 与最大/均值随条数变，这正是 n_eff≈1 的样子）'
              : '跑满 ' + L.n + ' 条　最大权重／均值 ' + L.ratio.toFixed(1),
            '这一维的读数 lnP ' + fx(L.ln, 4) + '±' + L.se.toExponential(1) + '　真值轴在 p＝' + pp + ' 上是 ' + fx(truth, 4),
            '沿维数：' + lad.map(o => 'p' + o.p + '→cv ' + o.cv.toFixed(2) + '／n_eff ' + o.neff.toFixed(0)).join('　')]; }
        if (!r) return [head + '等这一格算完', '—', '—', '—'];
        const sprd = runs.length > 1 ? mx(runs.map(o => o.ln)) - mn(runs.map(o => o.ln)) : NaN;
        let sum = 0; for (const o of runs) sum += o.ln;
        return [head + ' 种子 ' + SEEDS27[(runs.length - 1) % 5] + '：lnP ' + fx(r.ln, 6) + '±' + r.seN.toExponential(1),
          '真值 ' + fx(truth, 6) + '　这一发偏 ' + ex(r.ln - truth, 1) + '＝' + Math.abs((r.ln - truth) / r.seN).toFixed(1) + ' 个 se',
          runs.length + ' 发跨度 ' + ex(sprd, 2) + '＝' + (sprd / r.seN).toFixed(1) + ' 个 se（判据 1.5–6）',
          '平均偏 ' + ex(sum / runs.length - truth, 1) + '　cv ' + r.cv.toFixed(3) + '　n_eff ' + r.neff.toFixed(0)
          + '／目标 ' + NPV() + ' 条、实跑 ' + r.n + ' 条（' + MC_MS + ' ms 的钟）']; }
      const rr = rows.filter(r => r && r.name), au = rows[5], tb = rows[6];
      if (rung < 5) { const r = rr[rr.length - 1]; if (!r) return [head + '等这一格算完', '—', '—', '—'];
        return [head + ' ' + r.name + '：lnP ' + fx(r.ln, 5), '叶 ' + r.ev.toExponential(2) + (r.got ? '' : '（撞预算）'),
          '定理 [' + fx(r.lo, 3) + ', ' + fx(r.hi, 3) + ']', '读数在里面？' + (r.inb ? '是' : '否＝有一条坏了')]; }
      if (rung === 5 && au) return [head + ' Φ 表 对 当场求积：|x|≤11 最大 ' + ex(au.mm, 2), '深尾段最大 ' + ex(au.md, 2),
        '方向：中段正 ' + au.pos + '／负 ' + au.neg + '（不系统）、深尾 ' + au.posd + '/' + au.deep.length + ' 偏大＝把 P 报大',
        '样本 ' + au.mid.length + '＋' + au.deep.length + ' 个随机 x'];
      if (tb) return [head + ' 换 Φ 的读数差：' + tb.tab.map(t => 'p' + t.p + ' ' + ex(t.t - t.i, 1)).join('　'),
        '⇒ "宽度是定理"要补：绝对值带 10⁻⁴ 级刻度', '本页真值轴走"当场求积"那张 Φ', '走完这一格就回绕'];
      return [head + '等这一格算完', '—', '—', '—'];
    }
    return { set, step, draw, chart, metrics };
  }
});
