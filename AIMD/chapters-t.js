/* 第 26 章：低秩为什么救不了这根针——24 行 Matsubara 数据买到 3.79 个方向，
   而"对角减去低秩"与分离变量要的"对角加上低秩"差一个号；差这一个号，
   一个在 56 维给出 cv＝0.48 漂亮读数的估计器，在唯一有闭式的 2 维上错了 194 个标准误。
   恒等式（本章全部数值的地基）：A＝P＋KᵀD⁻¹K（P＝diag(1/αm) 对角先验精度）⇒ 由 Woodbury
       Σ＝A⁻¹＝diag(α m) － P⁻¹Kᵀ(D＋KP⁻¹Kᵀ)⁻¹KP⁻¹，第二项＝先验度量里半正定、秩≤M 的修正；
   于是逐格杠杆 ℓ_j＝1－Σ_jj/(α m_j)，白化收缩矩阵 G＝P^{1/2}(diag(α m)－Σ)P^{1/2} 满足 tr G＝Σℓ（两条数法），
   相关度量里同一件东西是 B＝I－R，而 tr B≡0（因为 tr R＝p）⇒ 正支质量恒等于负支质量。
   下面每个数都是页面默认态（ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、α＝10^1.18·m₀）当场算的。 */
const GM26 = ['秩的预算：24 行数据买到 3.79 个方向', '符号的账：对角减去低秩 对 分离变量要的对角加上低秩',
  '没有自由因子：满三角、条件不解耦、独立尾的代价', '一个在 2 维被判过死刑的 56 维读数', '能动墙的货币：选哪几格，而不是降哪几维'];
const LAD26 = { ns: [0.5, 1, 2, 5, 12, 30], M: [6, 12, 18, 24, 32, 48], T: [100, 200, 300, 500, 800], gam: [0.25, 1, 4, 20] };
const PD26 = [4, 6, 8, 12, 16, 20, 24];
const RHO26 = [0.3, 0, -0.3, 0.6, -0.6, 0.9, -0.9, -0.98];   /* 0.3 排第一：阶梯第一格就是那条死刑判决，第二格才是 ρ＝0 的精确退化 */
const RUL26 = ['自然序', 'ν 升序', '最大主元', '杠杆降序', '杠杆升序'];
const TOL26 = [1e-2, 1e-4, 1e-6, 1e-8, 1e-10];
const BUD26 = [800, 3200, 12800];
const SUBP26 = [4, 8, 12, 16];
const W026 = () => W021(20);                                          /* 与 21–25 章同一个默认线频 */
const GAM26 = v => 1e-4 + Math.max(0, Math.min(24, Math.round(v))) * 2e-5;

AM.register(26, {
  eyebrow: '第 26 章 · 低秩的账：数据只买到 3.79 个方向，而针不是低秩能解的',
  title: '一个漂亮的 56 维读数，和判它死刑的那两个自由度',
  intro: '25 章把针的体积变成定理之后，欠账清单上排第一的候选解药是<b>低秩前置</b>：后验协方差 Σ＝A⁻¹ 的精度 A＝P＋KᵀD⁻¹K 是"对角先验精度＋秩≤24 的数据项"，所以 56 格里应该只有 24 个方向被数据碰过，其余 32 个"只有先验说话"——把那些方向解析积掉，连乘维度从 56 降到 24，25 章那堵 2^−p 的覆盖墙就该往后退。本章把这句话拆成四笔可量的账，量出来<b>它不成立，并且说清为什么不成立</b>。<b>① 秩的账比你以为的还小</b>：Woodbury 交出的修正项 G＝P^{1/2}(diag(αm)−Σ)P^{1/2} 半正定，<b>tr G＝3.786637</b>（两条独立数法：白化本征值之和 对 逐格杠杆之和 Σℓ_j，差 <b>6×10⁻¹⁴</b>），也就是 24 行 Matsubara 数据只买到 <b>3.79 个方向</b>（秩 6、超过 0.5 的 4 支）；这把账随行数饱和——M 从 24 加到 48，tr G 只从 3.787 走到 3.818，比值 tr G/M 从 0.16 掉到 0.08。<b>② 坏消息在符号</b>：Σ＝diag(α m)－G，低秩项带的是<b>减号</b>，而分离变量那类方法（Genz 的辅助变量）要的是"对角<b>加上</b>半正定低秩"，那样才能"给定辅助变量后各坐标独立"。同一个物体换到相关度量就露馅：B＝I－R 的 56 支本征值里 <b>52 支是负的</b>（min＝－0.3661），而 <b>tr B≡0 是恒等式</b>（因为 tr R＝p）⇒ <b>正支质量 3.72782 恰好等于负支质量 3.72782</b>：截断到 β＞10⁻⁶ 只留 4 支，扔掉的那半边与留下的<b>一样多</b>，最大单支 0.366＝某个方向方差的三成。再看非对角部分 Off(Σ)＝Σ－diag Σ：秩 <b>56/56 满</b>（52 正 4 负）⇒ 根本找不到一个对角 D 让 Σ－D 低秩半正定。<b>③ 也没有自由因子</b>：逐格杠杆 ℓ∈[<b>0.0379, 0.3076</b>]，低于 10⁻³ 的一格都没有（后验 sd/先验 sd 全程 0.832–0.981）；最大主元序的 Cholesky 下三角 <b>1540/1540 全非零</b> ⇒ 每个因子都吃着前面所有格的路径值；给定杠杆最高的 24 格的值之后，剩下 32 格里 <b>658/992 对</b>条件相关还超过 0.02（最大 0.327）。把尾巴当独立的近似，代价随维度线性涨：p＝6 差 <b>0.009</b>、p＝8 <b>0.099</b>、p＝12 <b>0.307</b>、p＝16 <b>0.700</b>、p＝24 <b>2.13</b>、p＝32 <b>4.29</b> nats，且<b>每一条都偏高</b>。<b>④ 而那条路给的读数漂亮得可疑</b>：把 I－R 截到 β＞10⁻⁶ 的 4 支、残差当独立，56 维的连乘积分变成 4 维积分，蒙特卡洛给 <b>lnP₅₆＝－27.281 ± 0.003，cv＝0.48，n_eff＝8.7×10⁴</b>，三个种子（各 6000 条）落在 －27.279/－27.278/－27.286——23 章在同一道题上 cv 是 41.8、n_eff≈1。但同一段代码在<b>唯一有闭式的那一档</b>（p＝2、ρ＝0.3，真值 lnP＝－1.209008）给 <b>－1.702853 ± 0.0025＝差 194 个标准误</b>，方向还把 P 从 0.2985 推成 0.1822（比独立的 0.25 还低）；ρ＝0 那档它倒是精确（r＝0，退化成乘积，与 23 章"cv≡0"是同一件事）；而它在 p＝4 的读数（－2.2729 ± 0.0041）<b>正好落进 25 章的认证夹逼</b>——这就是陷阱：误差在有的档位只有 0.2 %，在有的档位是 194 个 se。<b>⑤ 真正能动墙的货币还是选哪几格</b>：25 章的区间机器换到"连续低频 16 格"这一把子集，在 12800 刀下第一次在 p＝16 同时交出两条界——lnP₅₆∈[－113.380, －13.722]，且最大单盒体积＝1.526×10⁻⁵＝2^−16 <b>逐位吻合</b>；同一预算下最大主元那把的 p＝16 下界仍是 −∞。至于"按杠杆排序"这把新尺子，两头都不占：上界 −4.699 对 自然序 −11.428（同一 p＝8），认证前沿也只到 p＝12。但杠杆剖面解释了自然序为什么紧——它是 U 形的：ℓ[0,8) 均值 <b>0.1331</b> 是全场最高的一簇，中段 ℓ[28,40) 只有 0.0454。⇒ <b>约束最紧的地方，就是数据说话最响的地方</b>；而方向数少（3.79）与针变粗（噪声 30 % 时 tr G 掉到 1.60 而 16 格上界几乎不动）是两笔互不同意的账。',
  demo: '秩的预算、符号的账、以及一个假读数：P(S≥0) 能不能被低秩降维',
  caption: '上横条是本档阶梯的进度（每一击只推进一格、走完回绕：档 0 四条扫掠各一格、档 1 五格 tol、档 2 六格 p、档 3 十一格＝八个 ρ 加三格重活、档 4 三十五格＝五把尺子×七个 p）。上左／上右按档变：档 0＝白化收缩矩阵 G 的本征值阶梯（黄虚＝1，那条线以上＝先验完全做不了主的方向）／逐格杠杆 ℓ_j 的位置剖面；档 1＝I−R 的 56 支本征值按 |β| 降序（青＝4 支正、红＝52 支负）／截断账的两根柱（留下的正支质量 对 丢掉的正质量，恒等式让它们一样高）；档 2＝最大主元序的条件 sd／边际 sd 剖面（1＝这一格完全没被前面的路径钉住）／把尾巴当独立的代价随 p（半对数，紫虚＝3 个 se）；档 3＝p＝2 各 ρ 档的闭式 对 SoV 读数（黄虚＝完全独立时的 0.25）／误差与误差的 se 倍数（半对数，黄虚＝3 se）；档 4＝五把选格尺子各自的认证上界随 p／同一批格子的下界（−∞ 的不画，画布上写「还没有下界」）。下四格随档位变：档 0＝tr G 随 M（黄虚＝y＝M，每行都值一个方向的假想线）／随噪声／随温度与线宽／两条数法之差与秩的账；档 1＝Off(Σ) 的本征谱（满秩）／对角 1/(1−ℓ) 剖面 对 1／R 的本征值升序（针的谱，√λ_min＝6.0e-3 σ）／八行符号账；档 2＝每消一步剩余块的最大条件相关（不降反升）／下三角每行非零系数（贴着对角线跑＝满）／偏差对 0.13·p／头尾相关与尾账抖动；档 3＝ρ 档的绝对错／错的 se 倍数／56 维那条曲线三个前缀的 cv 与 se／被丢质量随 tol（几档全平＝谱间隙干净）；档 4＝上下界随 p（一把一色）／覆盖率随 p／上界减读数与 e^cmax 对 2^−p／杠杆剖面并把本格选中的格描红。旋钮里 M／T／γ／噪声搬的是本页锚点那一台后验；档 0 的四条扫掠永远绕默认态（1 %、M＝24、T＝300）走一遍并永久缓存，所以拖滑块只重算锚点（约 0.1 s）、不重跑扫掠。',
  steps: 1,
  formats: {
    mod: v => GM26[Math.max(0, Math.min(4, Math.round(v)))],
    ns: v => '相对噪声 ' + (v === 0 ? '0（按 1e-8 兜底）' : v.toFixed(1) + ' %') + '（档 0 沿它走阶梯；其余档用它定默认态）',
    M: v => 'Matsubara 行数 M＝' + Math.max(1, Math.round(v)) + '（数据项的秩上限；候选维数 p＝56 不变）',
    T: v => '温度 T＝' + Math.round(v) + ' K ⇒ ν 间隔 2πk_BT＝' + (2 * Math.PI * Math.round(v) * AM.PQ.KB).toExponential(3),
    gam: v => '真线宽 γ＝' + GAM26(v).toExponential(3) + '（FWHM＝2γ；档 0 的第四条阶梯按 γ 的倍数走）',
    tol: v => '截断阈值 tol＝10^−' + (2 + Math.max(0, Math.min(4, Math.round(v))) * 2) + '（β＞tol 的方向留下，其余当残差）',
    bud: v => '档 4 每把尺子的刀数上限（阶梯 ' + BUD26[Math.max(0, Math.min(2, Math.round(v)))] + '，按 p² 封顶）'
  },
  lesson: '\n<h2>先说这笔账为什么会算错：方向数与格子数不是一回事</h2>' +
    '<p>24 行数据、56 个格，于是"32 个格子没人碰"听起来像定理。它差一步：<b>Woodbury 说的低秩是"方向"的低秩，而正交象限的约束是"格子"的约束</b>。写清楚就一行——' +
    '<b>Σ＝A⁻¹＝diag(α m) － P⁻¹Kᵀ(D＋KP⁻¹Kᵀ)⁻¹KP⁻¹</b>，第二项半正定、秩 ≤ M。"低秩"落在一个 3.79 维（tr G 实测）的子空间上，但那个子空间不与任何一根坐标轴对齐：' +
    '每个格子的方差都被它削掉一点（ℓ 最小 0.0379），每个格子的<b>条件</b>分布都被它改动（Cholesky 下三角 1540/1540 全非零）。所以"积掉 32 个方向"这条操作在这道题上没有对应的坐标变换可以做。</p>' +
    '\n<div class="formula">秩的账　G＝P^{1/2}(diag(α m)－Σ)P^{1/2}＝Wᵀ(D＋WWᵀ)⁻¹W，W＝KP^{−1/2} ⇒ 本征值 σ²/(d＋σ²)∈[0,1]，tr G＝Σℓ_j＝数据买到的方向数<br>' +
    '两条数法　白化本征值之和（jacobi）　对　逐格杠杆 Σ_j(1－Σ_jj/α m_j)（两条通路：Cholesky 列解 对 Woodbury 的 α m_j－gᵀC⁻¹g）<br>' +
    '符号的账　Σ＝diag(α m)－G（减号）　而分离变量要　Σ＝D＋BBᵀ（加号）⇒ x_j＝√d_j z_j＋(Bt)_j，给定 t 后各坐标独立<br>' +
    '同一件东西的两副面孔　先验度量：G⪰0、秩 6　相关度量：B＝I－R 有 52 支负本征值，且 tr B≡0 ⇒ 正支质量＝负支质量<br>' +
    '截断的恒等账　tr(I－R)＝p－tr R＝0 ⇒ 只留 β＞tol 的正支，扔掉的正质量与留下的<b>一样多</b>（实测 3.72782 对 3.72782）<br>' +
    '针的谱版本　R 的本征值：3 支小于 0.05（√λ＝6.00e-3、2.44e-2、9.88e-2 个 σ），其余 52 支挤在 1 附近 ⇒ 扁的方向是集体模（最大分量 0.166，支撑 56/56）</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 方向数</th><td>tr G＝<b>3.786637</b> 对 Σℓ＝3.786637（差 <b>6×10⁻¹⁴</b>）；>0.5 的 <b>4</b> 支、>0.05 的 <b>4</b> 支、>10⁻⁶ 的 6 支；rank G＝6</td><td>两条独立数法必须重合，否则谱不算数</td></tr>' +
    '<tr><th>0 随 M</th><td>M＝6/12/18/24/32/48 ⇒ tr G＝3.482/3.709/3.763/<b>3.787</b>/3.803/3.818，比值 tr G/M＝0.58→0.08</td><td>行数翻倍买到不到 0.02 个方向 ⇒ 24 行≠24 个方向（20 章那条饱和在此复现）</td></tr>' +
    '<tr><th>0 随噪声／温度／宽度</th><td>噪声 0.5→30 %：4.042→1.600；T 100→800：4.561→2.993；γ×0.25→20：3.074→4.376</td><td>方向数是数据的账：噪声涨、温度涨，方向就掉</td></tr>' +
    '<tr><th>1 符号</th><td>先验度量 G 半正定（min λ＝－1×10⁻¹⁶ 量级）；相关度量 B＝I－R：<b>负支 52、正支 4</b>，min＝－0.366，tr B＝1.3×10⁻¹⁴</td><td>同一个物体在两种度量下的惯性差一个号 ⇒ "对角＋低秩"在这里不成立</td></tr>' +
    '<tr><th>1 满秩的非对角</th><td>Off(Σ)＝Σ－diag Σ 的秩 <b>56/56</b>（52 正 4 负），最大支 1.53e9 与其余 55 支合计同量级</td><td>所以找不到一个对角 D 让 Σ－D 是低秩半正定——分离变量的前提在代数上就断了</td></tr>' +
    '<tr><th>1 截断的账</th><td>留下 4 支合计 <b>3.72782</b>；丢掉 52 支的负质量 <b>3.72782</b>；被丢的最大单支 0.366</td><td>tr(I－R)≡0 ⇒ 扔掉的与留下的一样多，这不是"小量截断"</td></tr>' +
    '<tr><th>2 没有自由因子</th><td>ℓ∈[<b>0.0379, 0.3076</b>]，<b>0</b> 格低于 10⁻³；Cholesky 下三角非零 <b>1540/1540</b>；条件 sd/边际 sd 中位数 前 24 步 0.994、后 32 步 0.939（尾巴没塌）</td><td>每格都被碰、每格都吃前面的路径 ⇒ "常数尾巴"不存在</td></tr>' +
    '<tr><th>2 条件不解耦</th><td>给定杠杆最高的 24 格 ⇒ 剩余 32 格里 <b>658/992</b> 对相关 &gt;0.02，最大 0.327；最大主元消元路上剩余块最大相关 0.348→0.405（前 30 步）</td><td>消掉"被数据说话的格子"之后，剩下的还是两两相关</td></tr>' +
    '<tr><th>2 独立尾的代价</th><td>把尾巴当独立：p＝6 差 <b>+0.009</b>、p＝8 <b>+0.099</b>、p＝12 <b>+0.307</b>、p＝16 <b>+0.700</b>、p＝24 <b>+2.13</b>、p＝32 <b>+4.29</b> nats；corr(头账,尾账) 0.34–0.58</td><td>偏差与所有判据都同向（一律偏"高"），且随 p 线性涨 ⇒ 近似不可容</td></tr>' +
    '<tr><th>3 假读数的漂亮</th><td>SoV：lnP₅₆＝<b>－27.281 ± 0.003</b>，cv <b>0.48</b>，n_eff 8.7×10⁴；同一条 2×10⁴ 长流的前缀 2×10³／6×10³／2×10⁴ 三档读数彼此差不到 0.01，三个种子（各 6×10³）给 －27.279／－27.278／－27.286。对照 23 章同一点 cv＝41.8≈√n、n_eff≈1</td><td>cv 小不等于对：这条估计量自报的精度只在它算的是那道题时才有效</td></tr>' +
    '<tr><th>3 判它死刑</th><td>p＝2、ρ＝0.3：闭式 <b>－1.209008</b> 对 SoV <b>－1.702853 ± 0.0025</b> ＝ 差 <b>194 se</b>（0.2985→0.1822）；ρ＝0：r＝0 ⇒ 精确退化成乘积；ρ＝－0.98 差 +2.07 nats</td><td>唯一有独立尺子的地方。这条判据同时是 23 章"先在闭式上量它自己"纪律的第三次兑现</td></tr>' +
    '<tr><th>4 换子集＝换墙</th><td>自然序 16 格、12800 刀：lnP₅₆∈[<b>－113.380, －13.722</b>]，e^cmax＝1.526×10⁻⁵＝2^−16；同预算最大主元 p＝16 下界仍 −∞；认证前沿（两条界都有限的最远 p）随预算 3200→12800 刀分别是 自然序 16→16、最大主元 10→12、ν 升序 8→10、杠杆降序 8→10、杠杆升序 12→12</td><td>25 章的墙由"选哪几格"决定，这一章给出机制：ℓ[0,8) 均值 0.1331＝全场最高的一簇</td></tr>' +
    '<tr><th>4 新尺子不合格</th><td>同一 p＝8、3200 刀：杠杆降序 ≤ −4.699 对 自然序 ≤ −11.428；12 格那档 6400 刀时是 −2.809 对 −14.737；杠杆升序 12 格上界最松（−5.3）但它是第二能把认证做到 p＝12 的尺子</td><td>能认证的与说得紧的不是同一把 ⇒ 低秩的副产品在这里也只是副产品</td></tr></tbody></table>' +
    '\n<h2>这一章能带走的两条纪律</h2>' +
    '<p><b>第一条：低秩这件事要说清"在哪个度量里低秩"。</b>本站的修正在先验度量（P^{1/2}·P^{1/2}）里半正定、秩 6，换到相关度量（把每格除以自身 sd）立刻变成 52 支负本征值。这两个都是同一个物体的合法白化，但只有前一个有 Woodbury 的符号保证，而后一个才是约束（格子坐标） live 的空间。<b>恒等式 tr(I－R)＝0 是这件事最省事的证词</b>：它说"截掉负支、只留正支"不是截小量，而是截掉一半的谱质量（实测两边都是 3.72782）。凡此种种，最后落在一句可操作的话上：<b>在正交象限这类与坐标轴绑死的事件上，能动的货币是"选哪几个格子"，不是"降哪几个方向"</b>——25 章的 2^−p 墙、本章 p＝16 认证前沿的移动，全都由前者决定。</p>' +
    '<p><b>第二条：一个估计量的 cv 只在它算对了题的时候才是精度。</b>本章最诱人的一幕是 56 维那条 SoV 曲线：cv 0.48、n_eff 8.7×10⁴、2×10³／6×10³／2×10⁴ 三个前缀与三个种子彼此差不到 0.01，看上去像是 23 章那堵墙被绕过去了。它在 p＝2 那档被闭式一枪打死（194 个标准误，方向还把 ρ＝0.3 的 0.2985 推成 0.1822——比完全独立的 0.25 还低），而在 p＝4 它落进 25 章的认证夹逼，看着一点毛病没有。同一段代码、同一个机器、同一个种子序列——差别只在<b>维度低于 3 时你手上有尺子</b>。这就是 23 章立的那条纪律为什么必须每章重跑一遍：先在闭式与求积上量它自己，再让它在 56 维说话。附带一条正向用法：<b>ρ＝0 那档 r＝0、估计量精确退化成乘积</b>，所以"低秩截断在解耦坐标上不错"可以当成免费的自检点，任何时候它在那里不给出乘积，就是代码坏了而不是题难了。</p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>把"降方向不行、降格子行"量化成一条不等式</b>：本章量到认证前沿随子集移动（自然序 p＝16 vs 最大主元 p＝12），但没给出"给定子集，认证宽度随 p 的下界"这种陈述——25 章的体积引理只给了 2^−p，没有用到子集的位置信息。② <b>Genz 的自适应二分／递归分割</b>仍然是收 25 章那道口子的正规做法，本站没实现。③ <b>低秩的合法用法</b>：修正项 G 秩只有 6，若把约束<b>旋转</b>到 G 的值域与其余 50 维的分解上，事件就不再是象限而是锥——那条路（锥上的正交象限概率）需要新的量具，没做。④ <b>针的谱版本与 22 章的合账</b>：√λ_min＝6.00×10⁻³ 个 σ 与 22 章随机方向截面中位宽 1.24×10⁻³ 个 σ 差 5 倍，一个是边际宽度、一个是条件截面宽度，站内没写成一条不等式。⑤ <b>方向数与体积的关系</b>：tr G 随噪声从 4.04 掉到 1.60，而 23 章的 16 格上界几乎不动（−8.12→−7.58）⇒ "方向少了、针却胖了"这两件事没被同一本账接住。</p>',
  sim(cfg, api) {
    const C = AM.colors, NA = NA9, GR = GR9, DA = DA9;
    const fx = (v, d) => isFinite(v) ? v.toFixed(d) : '−∞', ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—';
    const lexp = l => l < -745 ? 0 : Math.exp(l);
    const txt = (cx, x, y, s, col, al) => { cx.font = '11px ui-monospace, Consolas, monospace'; cx.fillStyle = col || C.text; cx.textAlign = al || 'left'; cx.textBaseline = 'top'; cx.fillText(s, x, y); };
    const fin = v => isFinite(v) ? v : NaN;
    /* 一张面板：只要有一条有限的线就画；全空就印一句实话，不放一张空白板让刻度自己胡说 */
    function panel(cx, W, H, pad, series, opt, empty) {
      if (!series.some(s => s.y && s.y.some(v => isFinite(v)))) {
        AM.frame(cx, W, H, pad); txt(cx, pad.l + 6, pad.t + 6, opt.title || '', C.text);
        (empty || ['这一档没有可画的数']).forEach((l, i) => txt(cx, pad.l + 6, pad.t + 20 + i * 13, l, C.dim));
        return; }
      AM.plot(cx, W, H, pad, series.map(s => ({ ...s, y: s.y && s.y.map(fin) })), opt);
    }
    const boxm = r => { const u = Math.max(1e-12, r.u()), q = r.u(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q); };
    const CAP = 9e5;                                                       /* 每击刀数按 p² 封顶（与 25 章同一台机器的实测开销） */
    const sqN = (L, nu, z, j) => { let m = nu[j]; for (let k = 0; k < j; k++) m += L[j][k] * z[k]; return m; };

    let gear = 0, ns = 1, MM = 24, TT = 300, gv = 20, ti = 2, bu = 1, eps = 0.01;
    const S = { acc: null, key: '', key3: '', ladCache: {}, rows: [], tolRows: [], front: [], sov: null, p56: [], seeds: [], tolLad: [], mc4: null, cf4: null, mp: null, rung: 0, ms: 0 };

    /* ── 题目：与 21–25 章同一个默认态 ── */
    function problem(E, M, T, gam) {
      E = E === undefined ? eps : E; M = M || MM; T = T || TT; gam = gam || GAM26(gv);
      const K = AM.RS.matK(T, M, GR, DA), sTrue = GR.map(w => AM.RS.lore(w, W026(), gam));
      const y0 = K.map(row => row.reduce((a, b, j) => a + b * sTrue[j], 0));
      const rr = AM.rng(7), dev = y0.map(() => boxm(rr));
      const y = y0.map((v, i) => v * (1 + E * dev[i]));
      const shape = GR.map(w => AM.RS.lore(w, W026(), gam * 20));
      let a0 = 0, de = 0;
      for (let i = 0; i < M; i++) { let ks = 0; for (let j = 0; j < NA; j++) ks += K[i][j] * shape[j]; if (ks > 0) { a0 += y[i] / ks; de++; } }
      const m = shape.map(v => Math.max(1e-300, (a0 / de) * v)), sig = y.map(v => Math.max(1e-300, E * v));
      const P = AM.RS.postOf(K, y, m, Math.pow(10, 1.18) * m[0], sig); if (!P) return null;
      return { P, m, y, sig, K, M, T, gam, E };
    }
    const sub = (A, idx) => ({ R: idx.map(i => idx.map(j => A.R[i][j])), nu: idx.map(i => A.nu[i]) });
    const ordOf = (A, k) => { const b = Array.from({ length: A.p }, (v, j) => j);
      if (k === 0) return b;
      if (k === 1) return b.slice().sort((a, c) => A.nu[a] - A.nu[c]);
      if (k === 2) return AM.LR.maxPivot(A.R).ord;
      if (k === 3) return b.slice().sort((a, c) => A.lev[c] - A.lev[a]);
      return b.slice().sort((a, c) => A.lev[a] - A.lev[c]); };
    /* 连乘估计量（23 章那条恒等式）：同时交出"头 n0 个因子"与"尾因子"的分账，同一条路径 ⇒ 可配对 */
    function prodMc(R, nu, n0, np, seed) {
      const p = nu.length, L = AM.LR.chol(R, p), rr = AM.rng(seed);
      const tot = new Float64Array(np), head = new Float64Array(np), tail = new Float64Array(np);
      for (let t = 0; t < np; t++) { let s = 0, sh = 0, st = 0; const z = new Float64Array(p);
        for (let j = 0; j < p; j++) { const w = AM.RS.lnQ(-sqN(L, nu, z, j) / L[j][j]); s += w; if (j < n0) sh += w; else st += w;
          z[j] = AM.RS.qFromQ(w + Math.log(Math.min(1 - 1e-16, Math.max(1e-16, rr.u())))); }
        tot[t] = s; head[t] = sh; tail[t] = st; }
      const stat = a => { let mx = -Infinity, mn = Infinity, sw = 0, sw2 = 0;
        for (const v of a) { if (v > mx) mx = v; if (v < mn) mn = v; }
        for (const v of a) { const w = Math.exp(v - mx); sw += w; sw2 += w * w; }
        const mean = sw / a.length, cv = Math.sqrt(Math.max(0, sw2 / a.length - mean * mean)) / mean;
        return { lnP: mx + Math.log(mean), se: cv / Math.sqrt(a.length), cv, best: mx, worst: mn }; };
      let mh = 0, mt = 0, cov = 0, sh = 0, st = 0;
      for (let t = 0; t < np; t++) { sh += head[t]; st += tail[t]; } mh = sh / np; mt = st / np;
      let vh = 0, vt = 0; for (let t = 0; t < np; t++) { vh += (head[t] - mh) ** 2; vt += (tail[t] - mt) ** 2; cov += (head[t] - mh) * (tail[t] - mt); }
      const sdh = Math.sqrt(vh / np), sdt = Math.sqrt(vt / np);
      return { all: stat(tot), head: stat(head), tail: stat(tail), corr: cov / np / (sdh * sdt || 1), tailMean: mt, tailSd: sdt };
    }
    /* 一条长流的任意前缀都是合法样本 ⇒ 一次 2×10⁴ 路径的跑法同时给出 2×10³ / 6×10³ / 2×10⁴ 三档读数 */
    function sovStat(ln, np) {
      let mx = -Infinity, mn = Infinity, sw = 0, sw2 = 0;
      for (let i = 0; i < np; i++) { const v = ln[i]; if (v > mx) mx = v; if (v < mn) mn = v; }
      for (let i = 0; i < np; i++) { const w = Math.exp(ln[i] - mx); sw += w; sw2 += w * w; }
      const mean = sw / np, cv = Math.sqrt(Math.max(0, sw2 / np - mean * mean)) / mean;
      return { lnP: mx + Math.log(mean), se: cv / Math.sqrt(np), cv, nEff: np / Math.max(1e-300, cv * cv), best: mx, worst: mn, np };
    }
    function sovMcCut(all, np) { return sovStat(all.ln, np); }
    function sovMc(So, np, seed) {
      const rr = AM.rng(seed), ln = new Float64Array(np);
      for (let t = 0; t < np; t++) { const y = new Float64Array(Math.max(1, So.r));
        for (let a = 0; a < So.r; a++) y[a] = boxm(rr); ln[t] = So.integ(y); }
      const o = sovStat(ln, np); o.ln = ln; return o;
    }
    /* 某个顺序下 Cholesky 下三角的非零系数计数： nz<tt 的那些位置才是"与前面路径无关的因子" */
    function nzFrac(A, ord) { const L = AM.LR.chol(ord.map(i => ord.map(j => A.R[i][j])), ord.length);
      let nz = 0, tt = 0; for (let j = 0; j < ord.length; j++) for (let k = 0; k < j; k++) { tt++; if (Math.abs(L[j][k]) / L[j][j] > 1e-12) nz++; }
      return { nz, tt }; }
    /* 把"被数据说话最多的那 keep 格"给定值之后，剩余格的条件相关统计（Schur 补＝(A_CC)⁻¹） */
    function condFrac(A, keep) {
      const lo = Array.from({ length: A.p }, (v, j) => [A.lev[j], j]).sort((a, b) => a[0] - b[0]).slice(0, A.p - keep).map(x => x[1]);
      const Lc = AM.chol(lo.map(i => lo.map(j => A.A[i][j]))); if (!Lc) return null;
      const S2 = lo.map((v, i) => Array.from(Lc.solve(new Float64Array(lo.map((w, k) => k === i ? 1 : 0)))));
      let n02 = 0, tot = 0, mx = 0;
      for (let i = 0; i < lo.length; i++) for (let j = 0; j < lo.length; j++) if (i !== j) {
        const c = Math.abs(S2[i][j]) / (Math.sqrt(S2[i][i]) * Math.sqrt(S2[j][j])); tot++;
        if (c > 0.02) n02++; if (c > mx) mx = c; }
      return { n02, tot, mx, n: lo.length };
    }
    function certify(A, idx, budget) {
      const p = idx.length, s = sub(A, idx), L = AM.LR.chol(s.R, p);
      const cap = Math.max(200, Math.round(CAP / (3 * p * p + 40))), k = Math.min(budget, cap);
      const M = AM.BX.machine(L, s.nu, 't').run(k); const st = M.stat();
      return { p, st, cap, k, ms: 0 };
    }

    function read() {
      gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
      ns = (cfg.ns === undefined ? 1 : +cfg.ns); eps = Math.max(1e-8, ns / 100);
      MM = Math.max(1, Math.round(cfg.M === undefined ? 24 : cfg.M));
      TT = Math.max(40, Math.round(cfg.T === undefined ? 300 : cfg.T));
      gv = Math.max(0, Math.min(24, Math.round(cfg.gam === undefined ? 20 : cfg.gam)));
      ti = Math.max(0, Math.min(4, Math.round(cfg.tol === undefined ? 2 : cfg.tol)));
      bu = Math.max(0, Math.min(2, Math.round(cfg.bud === undefined ? 1 : cfg.bud)));
    }
    /* 每档一条自己的阶梯：单步/运行推进它，走到头回绕并清空累加（与 25 章同一口径） */
    const LAD0 = ['ns', 'M', 'T', 'gam'], LAD2 = [6, 8, 12, 16, 24, 32], NP3 = [2000, 6000, 20000];
    function ladderLen() { return gear === 0 ? LAD0.length : gear === 1 ? TOL26.length : gear === 2 ? LAD2.length : gear === 3 ? LAD3.length : PD26.length * RUL26.length; }
    function wipe() { S.rows = []; S.tolRows = []; S.front = []; }
    /* 阶梯回绕只清"这一档在累加的那条阶梯"；档 0 的四条扫掠绕的是同一族模型，永久缓存不清 */
    function wipeLadder() {
      if (gear === 1) S.tolRows = [];
      else if (gear === 2 || gear === 3) S.rows = [];

      else if (gear === 4) S.front = [];
    }
    /* 阶梯上的一格：只算这一格，算完就交出去（这样每一击都有看得见的东西长出来） */
    function growOne() {
      const A = S.acc, tol = TOL26[ti];
      if (gear === 0) {
        const key = LAD0[S.rung % LAD0.length];
        if (!S.ladCache[key]) {                                        /* 这一条扫掠一旦算过就留着：拖滑块只换默认态，不该重跑阶梯 */
          const rows = [];
          if (key === 'ns') for (const e of LAD26.ns) { const w = problem(e / 100, 24, 300, GAM26(20)), a = w ? AM.LR.acc(w.P, w.m) : null;
            rows.push({ x: e, trG: a ? a.trG : NaN, n50: a ? a.nG50 : NaN, levMin: a ? a.levMin : NaN, neg: a ? a.neg : NaN }); }
          if (key === 'M') for (const M of LAD26.M) { const w = problem(0.01, M, 300, GAM26(20)), a = w ? AM.LR.acc(w.P, w.m) : null;
            rows.push({ x: M, trG: a ? a.trG : NaN, ratio: a ? a.trG / M : NaN }); }
          if (key === 'T') for (const T of LAD26.T) { const w = problem(0.01, 24, T, GAM26(20)), a = w ? AM.LR.acc(w.P, w.m) : null;
            rows.push({ x: T, trG: a ? a.trG : NaN, n50: a ? a.nG50 : NaN }); }
          if (key === 'gam') for (const g of LAD26.gam) { const w = problem(0.01, 24, 300, GAM26(20) * g), a = w ? AM.LR.acc(w.P, w.m) : null;
            rows.push({ x: g, trG: a ? a.trG : NaN, n50: a ? a.nG50 : NaN }); }
          S.ladCache[key] = rows;
        }
        return '阶梯：' + key + '（' + LAD0.map(s => s + ':' + (S.ladCache[s] ? '✓' : '—')).join(' ') + '）';
      }
      if (gear === 1) { const t = TOL26[S.rung % TOL26.length], x = AM.LR.sov(A.R, A.nu, t);
        S.tolRows.push({ t, r: x.r, kept: x.keptSum, drop: x.dropAbs, dmax: x.dropMax, absR: x.absR });
        return 'tol 阶梯：10^−' + (2 + (S.rung % TOL26.length) * 2) + ' ⇒ 留下 ' + x.r + ' 支';
      }
      if (gear === 2) { const p = LAD2[S.rung % LAD2.length], mp = S.mp, idx = mp.ord.slice(0, p), s = sub(A, idx), n0 = Math.min(p, 5);
        const mc = prodMc(s.R, s.nu, n0, 1750, 5), indep = idx.slice(n0).reduce((a, j) => a + AM.RS.lnQ(-A.nu[j]), 0);
        S.rows.push({ p, n0, lnP: mc.all.lnP, se: mc.all.se, cv: mc.all.cv, head: mc.head.lnP, tailMean: mc.tailMean,
          tailLmean: mc.tail.lnP, tailSd: mc.tailSd, corr: mc.corr, pred: mc.head.lnP + indep, gap: mc.head.lnP + indep - mc.all.lnP,
          best: mc.tail.best, worst: mc.tail.worst });
        return 'p 阶梯：p＝' + p + '（累到 ' + S.rows.length + ' 档）';
      }
      if (gear === 3) {
        const G = g3(), tol = TOL26[ti], rungs = LAD3.length;
        if (S.rung < RHO26.length) {
          const rho = RHO26[S.rung], closed = r => 0.25 + Math.asin(r) / (2 * Math.PI);
          const So = AM.LR.sov([[1, rho], [rho, 1]], [0, 0], tol), mc = sovMc(So, 20000, 3);
          S.rows.push({ rho, exact: Math.log(closed(rho)), lnP: mc.lnP, se: mc.se, r: So.r, absR: So.absR,
            gap: mc.lnP - Math.log(closed(rho)), z: (mc.lnP - Math.log(closed(rho))) / Math.max(1e-30, mc.se) });
          return 'ρ 阶梯：ρ＝' + rho + '（r＝' + So.r + '、差 ' + (mc.lnP - Math.log(closed(rho))).toFixed(3) + ' nats）';
        }
        if (S.rung === RHO26.length) {                                          /* 56 维那条曲线：一条 2×10⁴ 路径的长流，前缀就是三档读数 */
          const So = G.sov56 || AM.LR.sov(fixed3().R, fixed3().nu, tol); G.sov56 = So;
          if (!G.p56.length) { const all = sovMc(So, 20000, 11); G.p56 = [2000, 6000, 20000].map(np => sovMcCut(all, np)); }
          const u3 = G.p56[G.p56.length - 1];
          return '56 维那条曲线：lnP＝' + u3.lnP.toFixed(3) + ' ± ' + u3.se.toFixed(3) + '、cv ' + u3.cv.toFixed(2);
        }
        if (S.rung === RHO26.length + 1) {
          if (!G.seeds.length) G.seeds = [3, 11, 23].map(sd => sovMc(G.sov56 || AM.LR.sov(fixed3().R, fixed3().nu, tol), 6000, sd));
          return '三个种子各 6×10³：' + G.seeds.map(s => s.lnP.toFixed(3)).join(' / ');
        }
        const A3 = fixed3(), idx4 = AM.LR.maxPivot(A3.R).ord.slice(0, 4), s4 = sub(A3, idx4);
        if (!G.cf4) { G.mc4 = sovMc(AM.LR.sov(s4.R, s4.nu, tol), 20000, 11); G.cf4 = certify(A3, idx4, 4000).st; }
        if (!G.tolLad.length) G.tolLad = TOL26.map(t => { const x = AM.LR.sov(A3.R, A3.nu, t); return { t, r: x.r, kept: x.keptSum, drop: x.dropAbs, dmax: x.dropMax, absR: x.absR }; });
        return 'p＝4 的对照：SoV ' + G.mc4.lnP.toFixed(4) + ' 对认证上界 ' + G.cf4.hi.toFixed(4);
      }
      const pi = Math.floor(S.rung / RUL26.length), ri = S.rung % RUL26.length;
      const p = PD26[Math.min(pi, PD26.length - 1)], budget = BUD26[bu];
      const idx = ordOf(A, ri).slice(0, p), c = certify(A, idx, budget), s = sub(A, idx);
      const mc = prodMc(s.R, s.nu, idx.length, 1750, 5);
      const cell = { ri, p, hi: c.st.hi, lo: c.st.lo, cov: c.st.cov, cmax: c.st.cmax, cap: c.cap, k: c.k,
        mc: mc.all.lnP, cv: mc.all.cv, idx: idx, head4: idx.slice(0, 4) };
      const at = S.front.findIndex(f => f.ri === ri && f.p === p);
      if (at >= 0) S.front[at] = cell; else S.front.push(cell);
      return '格：p＝' + p + ' × ' + RUL26[ri] + '（这台 ' + cell.k + ' 刀、封顶 ' + cell.cap + '）';
    }
    /* 档 3 的重活按格分配：一条 56 因子 2×10⁴ 路径的曲线要 1.2 s（lnQ 实测约 1 µs/次），
       所以它自己占一格，走到才做；ρ 那八格每格 2 因子 ×2×10⁴ 只要 0.04 s */
    const LAD3 = RHO26.map(r => 'ρ＝' + r).concat(['56 维那条曲线', '三个种子各 6×10³', 'p＝4 的对照与 tol 扫']);
    function g3() { if (!S.g3) S.g3 = { ti: -1, p56: [], seeds: [], mc4: null, cf4: null, tolLad: [], sov56: null, A3: null };
      if (S.g3.ti !== ti) { S.g3.ti = ti; S.g3.p56 = []; S.g3.seeds = []; S.g3.mc4 = null; S.g3.cf4 = null; S.g3.tolLad = []; S.g3.sov56 = null; }
      return S.g3; }
    function fixed3() { const G = g3(); if (!G.A3) { const q = problem(0.01, 24, 300, GAM26(20)); G.A3 = q ? AM.LR.acc(q.P, q.m) : S.acc; } return G.A3; }
    /* 看得见的阶梯＝走到过的那些条（算过的一直留着，拖滑块不必重跑） */
    function lads() { const o = { ns: [], M: [], T: [], gam: [] };
      for (let i = 0; i <= Math.min(S.rung, LAD0.length - 1); i++) o[LAD0[i]] = S.ladCache[LAD0[i]] || [];
      return o; }
    function ready() { return '默认态：ω₀＝' + W026().toExponential(3) + '、γ＝' + GAM26(gv).toExponential(3) + '、M＝' + MM + '、T＝' + TT + ' K、噪声 ' + ns + ' %　'
      + ['方向数 tr G＝' + S.acc.trG.toFixed(4), '符号的账：负支 ' + S.acc.negB + '/' + S.acc.p, '满三角：非零 ' + nzFrac(S.acc, S.mp.ord).nz + '/' + nzFrac(S.acc, S.mp.ord).tt,
        '闭式那档差 ' + (S.rows[0] ? Math.abs(S.rows[0].gap).toFixed(3) : '—') + ' nats', '本格 p＝' + (S.front.length ? S.front[S.front.length - 1].p : '—')][gear]
      + '　阶梯已走 ' + (S.rung + 1) + '/' + ladderLen() + ' 格'; }
    function build(force) {
      const key = [gear, ns, MM, TT, gv, ti, bu].join('|');
      if (!force && S.key === key && S.acc) return;
      const t0 = Date.now();
      if (S.key !== key) { S.rung = 0; wipe(); }
      S.key = key;
      const q = problem(eps, MM, TT, GAM26(gv));                      /* 旋钮搬的就是这一台后验；档 0 的四条扫掠另绕默认态一圈 */
      S.acc = q ? AM.LR.acc(q.P, q.m) : null;
      if (!S.acc) { S.rows = []; S.front = []; api.status('后验不可 Cholesky'); return; }
      S.mp = AM.LR.maxPivot(S.acc.R);
      S.sov = AM.LR.sov(S.acc.R, S.acc.nu, TOL26[ti]);
      growOne();
      S.ms = Date.now() - t0;
      api.status(ready());
    }
    function boot() { read(); build(false); }
    function set() { read(); build(true); }
    function step() {
      read();
      S.rung = S.rung + 1;
      if (S.rung >= ladderLen()) { S.rung = 0; wipe(); growOne(); api.status(ready()); return; }
      const t0 = Date.now(); growOne(); S.ms = Date.now() - t0; api.status(ready());
    }

    function draw(cx, W, H) {
      cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H);            /* 每块面板都 keep:true ⇒ 整幅清除只能在这里做一次 */
      const n = ladderLen(), k = S.rung + 1;
      cx.fillStyle = C.grid; cx.fillRect(40, 10, W - 52, 10); cx.fillStyle = C.cyan; cx.fillRect(40, 10, (W - 52) * Math.min(n, k) / n, 10);
      txt(cx, 40, 24, ['本档阶梯（一次一条，走完回绕）：噪声 → 行数 M → 温度 → 线宽；当前：' + (LAD0[Math.min(S.rung, 3)] || 'ns') + ' 已填 '
        + ['ns', 'M', 'T', 'gam'].map(s => s + ':' + (lads()[s] ? lads()[s].length : 0)).join(' '),
        '截断阈值 tol 阶梯：10⁻²→10⁻¹⁰（当前 ' + (2 + (S.rung % 5) * 2) + ' 次方）　已累 ' + S.tolRows.length + '/5 格',
        'p 阶梯 6→32（尾巴分账，每档 1750 条路径）　已累 ' + S.rows.length + '/6 档',
        'ρ 阶梯 8 格（p＝2 闭式对照）→ 56 维那条曲线 → 三种子 → p＝4 对照，已走 ' + S.rung + '/' + LAD3.length + ' 格',
        'p 阶梯 4→24 × 五把尺子（一格一台机器，走完 ' + (PD26.length * RUL26.length) + ' 格回绕）：已走 ' + S.front.length + ' 格，每把预算 ' + BUD26[bu] + ' 刀（按 p² 封顶）'][gear]);
      const mid = Math.round(W * 0.5), A = { l: 44, t: 44, r: W - mid - 6, b: H - 278, keep: true }, Bs = { l: mid + 24, t: 44, r: 12, b: H - 278, keep: true };
      if (!S.acc) { txt(cx, 44, 60, '后验不可 Cholesky：按 运行', C.red); return; }
      const AC = S.acc;
      if (gear === 0) {
        const xs = AC.ge.map((v, i) => i);
        panel(cx, W, H, A, [{ x: xs, y: AC.ge.map(v => Math.max(1e-16, v)), color: C.cyan, label: 'G 的本征值 β', w: 2 },
          { x: xs, y: AC.ge.map(() => 1), color: C.amber, dash: [4, 4], label: 'β＝1（先验完全做不了主）', w: 1 },
          { x: xs, y: AC.ge.map(() => 0.05), color: C.violet, dash: [2, 4], label: 'β＝0.05', w: 1 }],
          { log: true, title: '① 方向预算：' + AC.nG50 + ' 支超过 0.5（共 56 支）', xlab: '本征序号', ylab: 'β' });
        panel(cx, W, H, Bs, [{ x: AC.lev.map((v, i) => i), y: AC.lev, color: C.green, label: '逐格杠杆 ℓ_j', w: 2 },
          { x: [W026() >= GR[0] ? GR.reduce((a, w, j) => Math.abs(w - W026()) < Math.abs(GR[a] - W026()) ? j : a, 0) : 0], y: [AC.levMin], color: C.red, label: '线频所在格', w: 3, dash: [4, 4] }],
          { title: '② 没有一格是"只有先验说话"', xlab: '候选格 j', ylab: 'ℓ' });
        txt(cx, 44, H - 246, '③ 两条数法', C.text);
        txt(cx, 44, H - 230, 'tr G＝' + AC.trG.toFixed(6) + '（jacobi 求 β）　Σℓ＝' + AC.levSum.toFixed(6) + '（逐格 1－Σ_jj/α m_j）　差 ' + ex(Math.abs(AC.trG - AC.levSum), 1), Math.abs(AC.trG - AC.levSum) < 1e-9 ? C.cyan : C.red);
        txt(cx, 44, H - 216, 'Σ_jj 自己的两条通路：Cholesky 列解 对 Woodbury，max 相对差 ' + ex(AC.levDmax, 1) + (AC.levDmax < 1e-9 ? ' ⇒ 量具立住' : ' ⇒ 有一条坏了'), AC.levDmax < 1e-9 ? C.dim : C.red);
        txt(cx, mid + 26, 44 + 18, '④ 本档的账', C.text);
        txt(cx, mid + 26, 44 + 32, 'M＝24 行 ⇒ 秩上限 24，实际方向 ' + AC.nG50 + ' 支 >0.5（tr＝' + AC.trG.toFixed(3) + '）；rank G（1e-6·max）＝' + AC.rankG, C.text);
        txt(cx, mid + 26, 44 + 46, '杠杆区间 [' + AC.levMin.toFixed(4) + ', ' + AC.levMax.toFixed(4) + ']，<1e-3 的格 ' + AC.lev.filter(v => v < 1e-3).length + ' 个', C.dim);
        txt(cx, mid + 26, 44 + 60, '后验 sd/先验 sd ∈ [' + Math.sqrt(1 - AC.levMax).toFixed(4) + ', ' + Math.sqrt(1 - AC.levMin).toFixed(4) + '] ⇒ 每格都被削一点，但没一格被削掉', C.dim);
      } else if (gear === 1) {
        const be = AC.be.slice().sort((a, b) => Math.abs(b) - Math.abs(a)), xs = be.map((v, i) => i);
        panel(cx, W, H, A, [{ x: xs, y: be.map(v => Math.abs(v)), color: C.cyan, label: '|β|（β＝I－R 的谱）', w: 2 },
          { x: xs, y: be.map(v => v < 0 ? Math.abs(v) : NaN), color: C.red, label: '其中负支', w: 2 },
          { x: xs, y: be.map(v => v > 0 ? Math.abs(v) : NaN), color: C.violet, label: '其中正支', w: 2 }],
          { log: true, title: '① 相关度量里 52 支是负的（min ' + AC.minB.toExponential(1) + '）', xlab: '按 |β| 排序', ylab: '|β|' });
        const So = S.sov, xs2 = [0, 1];
        panel(cx, W, H, Bs, [{ x: xs2, y: [So.keptSum, So.dropAbs], color: C.green, label: '质量', w: 3 },
          { x: [0], y: [So.keptSum], color: C.cyan, label: '留下的正支（' + So.r + ' 支）', w: 3, dash: [4, 4] },
          { x: [1], y: [So.dropAbs], color: C.red, label: '丢掉的正质量（' + So.dropN + ' 支）', w: 3, dash: [4, 4] }],
          { title: '② tr(I－R)≡0 ⇒ 两根柱一样高', xlab: '留下 对 丢掉', ylab: 'Σ|β|' });
        txt(cx, 44, H - 246, '③ 同一个物体的三副面孔', C.text);
        txt(cx, 44, H - 230, '先验度量 G：半正定，min λ＝' + ex(AC.ge[AC.p - 1], 1) + '，秩 ' + AC.rankG + '，tr＝' + AC.trG.toFixed(4), C.cyan);
        txt(cx, 44, H - 216, '相关度量 B＝I－R：' + AC.negB + ' 负 ' + AC.possB + ' 正，tr＝' + ex(AC.trBal, 1) + '（恒等式 tr R＝p）', AC.negB ? C.red : C.dim);
        txt(cx, mid + 26, 44 + 18, '④ 判决', C.text);
        txt(cx, mid + 26, 44 + 32, 'Off(Σ)＝Σ－diag Σ 的秩 ' + AC.rankOff + '/' + AC.p + '（' + AC.posOff + ' 正 ' + AC.negOff + ' 负）', C.text);
        txt(cx, mid + 26, 44 + 46, '⇒ 没有任何对角 D 能让 Σ－D 是低秩半正定：', C.dim);
        txt(cx, mid + 26, 44 + 60, '　分离变量要的"对角＋低秩"在这道题上是减号一侧', C.dim);
        txt(cx, mid + 26, 44 + 74, '最大单支被丢 ' + ex(So.dropMax, 1) + ' ＝ 某个方向方差的几成，不是舍入', So.dropMax > 0.1 ? C.red : C.dim);
      } else if (gear === 2) {
        const mp = S.mp, xs = mp.d.map((v, i) => i);                               /* 注意：这里不能再叫 A——会把上面那个面板边距对象遮住 */
        const med = a => { const s = a.slice().sort((x, y) => x - y); return s.length ? s[Math.floor(s.length / 2)] : NaN; };
        panel(cx, W, H, A, [{ x: xs, y: mp.d, color: C.cyan, label: '条件 sd／边际 sd', w: 2 },
          { x: xs, y: mp.d.map(() => 1), color: C.amber, dash: [4, 4], label: '1（完全没被钉住）', w: 1 }],
          { title: '① 尾巴不塌：中位数 前 24 步 ' + med(mp.d.slice(0, 24)).toFixed(3) + '、后 32 步 ' + med(mp.d.slice(24)).toFixed(3), xlab: '最大主元消元步', ylab: '比值' });
        const rows = S.rows, xs2 = rows.map(r => r.p);
        panel(cx, W, H, Bs, [{ x: xs2, y: rows.map(r => Math.max(1e-6, r.gap)), color: C.red, label: '独立尾的偏差', w: 2 },
          { x: xs2, y: rows.map(r => 3 * r.se), color: C.violet, dash: [4, 4], label: '3 个 se（判据线）', w: 1 }],
          { log: true, title: '② 把尾巴当独立：代价随 p 线性涨（nats）', xlab: 'p', ylab: '偏差' });
        txt(cx, 44, H - 246, '③ 逐档分账（头＝前 min(p,5) 个因子）', C.text);
        rows.slice(0, 4).forEach((r, i) => txt(cx, 44, H - 230 + i * 14,
          'p＝' + String(r.p).padEnd(3) + ' 全路径 ' + r.lnP.toFixed(3) + '±' + r.se.toFixed(3) + '（cv ' + r.cv.toFixed(2) + '）头 ' + r.head.toFixed(3) + ' 尾 E[T] ' + fx(r.tailMean, 1) + ' sd ' + r.tailSd.toFixed(1) + ' corr ' + r.corr.toFixed(2), C.dim));
        txt(cx, mid + 26, 44 + 18, '④ 条件不解耦（给定杠杆最高 24 格之后）', C.text);
        const cd = condFrac(S.acc, 24);
        if (!cd) txt(cx, mid + 26, 44 + 32, '条件精度不可 Cholesky', C.red);
        else {
          txt(cx, mid + 26, 44 + 32, '剩余 ' + cd.n + ' 格：相关超过 0.02 的 ' + cd.n02 + '/' + cd.tot + ' 对（最大 ' + cd.mx.toFixed(4) + '）', cd.n02 / cd.tot > 0.5 ? C.red : C.cyan);
          txt(cx, mid + 26, 44 + 46, '⇒ "把数据那 24 格钉住"之后，剩下的仍然两两相关：秩的账不等于解耦的账', C.dim);
        }
        const nz = nzFrac(S.acc, mp.ord);
        txt(cx, mid + 26, 44 + 62, 'Cholesky 下三角非零 ' + nz.nz + '/' + nz.tt + ' ⇒ 与路径无关的因子 ' + (nz.tt - nz.nz) + ' 个', nz.tt === nz.nz ? C.red : C.cyan);
      } else if (gear === 3) {
        const rows = S.rows, xs = rows.map((r, i) => i), G3 = g3();
        panel(cx, W, H, A, [{ x: xs, y: rows.map(r => Math.exp(r.exact)), color: C.cyan, label: '闭式 P', w: 2 },
          { x: xs, y: rows.map(r => Math.exp(r.lnP)), color: C.red, label: 'SoV 读数', w: 2 },
          { x: xs, y: rows.map(() => 0.25), color: C.amber, dash: [4, 4], label: '0.25（独立）', w: 1 }],
          { title: '① p＝2：唯一有闭式的地方', xlab: 'ρ 档', ylab: 'P' });
        panel(cx, W, H, Bs, [{ x: xs, y: rows.map(r => Math.max(1e-4, Math.abs(r.gap))), color: C.red, label: '|差|（nats）', w: 2 },
          { x: xs, y: rows.map(r => Math.max(1e-4, Math.abs(r.z))), color: C.violet, label: '|差|／se', w: 2 },
          { x: xs, y: rows.map(() => 3), color: C.amber, dash: [4, 4], label: '3 se', w: 1 }],
          { log: true, title: '② ρ＝0 精确（r＝0）；其余各档几百个 se', xlab: '', ylab: '' });
        const u = G3.p56.length ? G3.p56[G3.p56.length - 1] : { lnP: NaN, se: NaN, cv: NaN, nEff: NaN };
        txt(cx, 44, H - 246, '③ 56 维的那条曲线（它算的不是这道题）', C.text);
        txt(cx, 44, H - 230, G3.p56.length ? 'SoV lnP₅₆＝' + u.lnP.toFixed(3) + ' ± ' + u.se.toFixed(3) + '，cv ' + u.cv.toFixed(2) + '，n_eff ' + ex(u.nEff, 1) + '（23 章同一点 cv 41.8、n_eff≈1）' : '③ 还没走：再按 ' + (RHO26.length - S.rung) + ' 击就到 56 维那条曲线', C.green);
        txt(cx, 44, H - 216, G3.seeds.length ? '三个种子各 6×10³ 条：' + G3.seeds.map(s => s.lnP.toFixed(3)).join(' / ') + ' ⇒ 复现性无可挑剔，这正是陷阱' : '（三种子那一格在后面）', C.dim);
        txt(cx, mid + 26, 44 + 18, '④ 判它死刑的那一档', C.text);
        const a1 = S.rows.find(r => r.rho === 0.3) || S.rows[1];
        txt(cx, mid + 26, 44 + 32, 'p＝2、ρ＝0.3：闭式 ' + a1.exact.toFixed(6) + ' 对 SoV ' + a1.lnP.toFixed(6) + ' ⇒ 差 ' + a1.gap.toFixed(4) + ' nats＝' + a1.z.toFixed(0) + ' se', C.red);
        txt(cx, mid + 26, 44 + 46, G3.cf4 ? 'p＝4（同一把机器、认证夹逼 [' + fx(G3.cf4.lo, 4) + ', ' + fx(G3.cf4.hi, 4) + ']）：SoV ' + G3.mc4.lnP.toFixed(4) + ' ⇒ ' + (G3.mc4.lnP > G3.cf4.hi ? '压着上界、看着合理' : '落进夹逼、看着合理') : '④ 的对照还没走（再按两击）', C.text);
        txt(cx, mid + 26, 44 + 60, '丢掉 ' + S.sov.dropN + ' 支、合计 ' + S.sov.dropAbs.toFixed(4) + ' 的正质量（留下的 ' + S.sov.r + ' 支合计 ' + S.sov.keptSum.toFixed(4) + '）', C.dim);
      } else {
        const cells = S.front.slice().sort((a, b) => a.p - b.p || a.ri - b.ri), cur = cells.length ? cells[cells.length - 1] : null;
        const COL = [C.cyan, C.violet, C.amber, C.green, C.pink];
        panel(cx, W, H, A, RUL26.map((nm, ri) => { const cs = cells.filter(c => c.ri === ri);
          return { x: cs.map(c => c.p), y: cs.map(c => c.hi), color: COL[ri], label: nm + ' 上界', w: 2 }; }),
          { title: '① 每把尺子的认证上界随 p（当前格 p＝' + (cur ? cur.p : '—') + '）', xlab: 'p（子集格数）', ylab: 'ln 上界' });
        panel(cx, W, H, Bs, RUL26.map((nm, ri) => { const cs = cells.filter(c => c.ri === ri && isFinite(c.lo));
          return { x: cs.map(c => c.p), y: cs.map(c => c.lo), color: COL[ri], label: nm + ' 下界', w: 2 }; }),
          { title: '② 下界只在选择性的一簇里存在', xlab: '', ylab: 'ln 下界' },
          ['还没有任何一格同时给出两条界：覆盖率＝0 ⇒ 下界不存在', '按 单步 走：每击推进一把尺子×一个 p']);
        txt(cx, 44, H - 246, '③ 已走的格（每击一格：尺子×p）', C.text);
        cells.slice(-7).forEach((c, i) => txt(cx, 44, H - 230 + i * 14,
          'p＝' + String(c.p).padEnd(3) + RUL26[c.ri].padEnd(5) + ' 前四格 ' + c.head4.join(',') + ' [' + fx(c.lo, 2) + ', ' + fx(c.hi, 3) + '] 覆 ' + ex(lexp(c.cov), 1) + ' MC ' + c.mc.toFixed(2) + '（cv ' + c.cv.toFixed(1) + '）',
          isFinite(c.lo) ? C.cyan : C.amber));
        txt(cx, mid + 26, 44 + 18, '④ 认证前沿（两条界都有限的最远 p）', C.text);
        const fr = RUL26.map((nm, ri) => { const cs = cells.filter(c => c.ri === ri && isFinite(c.lo)).sort((a, b) => a.p - b.p);
          return { ri, nm, p: cs.length ? cs[cs.length - 1].p : 0, hi: cs.length ? cs[cs.length - 1].hi : NaN }; });
        fr.forEach((f, i) => txt(cx, mid + 26, 44 + 32 + i * 14, f.nm.padEnd(5) + 'p≤' + (f.p || '—') + (isFinite(f.hi) ? ' 界 ≤' + f.hi.toFixed(3) : '（还没打通）'), f.p ? C.cyan : C.dim));
        const best = cells.filter(c => isFinite(c.hi)).sort((a, b) => a.hi - b.hi)[0];
        txt(cx, mid + 26, 44 + 108, best ? '⇒ 目前最紧的一条：lnP₅₆ ≤ ' + best.hi.toFixed(3) + '（' + RUL26[best.ri] + ' p＝' + best.p + '）' : '还没有可画的界', C.text);
      }
    }

    function chart(cx, W, H) {
      cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H);
      const q = Math.floor(W / 4), box = i => ({ l: (i === 0 ? 42 : i * q + 14), t: 14, r: W - (i + 1) * q + (i < 3 ? -6 : 4), b: 26, keep: true });
      if (!S.acc) { txt(cx, 44, 40, '还没算：按 运行', C.red); return; }
      const AC = S.acc;
      if (gear === 0) {
        const L = lads();
        panel(cx, W, H, box(0), [{ x: L.M.map(r => r.x), y: L.M.map(r => r.trG), color: C.cyan, label: 'tr G', w: 2 },
          { x: L.M.map(r => r.x), y: L.M.map(r => r.x), color: C.amber, dash: [4, 4], label: 'y＝M（每行都值一个方向）', w: 1 }],
          { title: '① 方向数随 M 饱和', xlab: 'Matsubara 行', ylab: 'tr G' });
        panel(cx, W, H, box(1), [{ x: L.ns.map(r => r.x), y: L.ns.map(r => r.trG), color: C.violet, label: 'tr G', w: 2 },
          { x: L.ns.map(r => r.x), y: L.ns.map(r => r.n50), color: C.cyan, dash: [4, 4], label: '>0.5 的支数', w: 1 }],
          { xaxis: true, title: '② 噪声涨、方向掉', xlab: '噪声 %', ylab: '' });
        panel(cx, W, H, box(2), [{ x: L.T.map(r => r.x), y: L.T.map(r => r.trG), color: C.green, label: 'tr G 随 T', w: 2 },
          { x: L.gam.map((r, i) => i + 1), y: L.gam.map(r => r.trG), color: C.pink, dash: [4, 4], label: '随 γ×k 档', w: 1 }],
          { xaxis: true, title: '③ 温度与线宽', xlab: 'T 档／γ 档', ylab: '' });
        txt(cx, box(3).l + 4, 18, '④ 本档的账', C.text);
        [['tr G（两条数法之差）', ex(Math.abs(AC.trG - AC.levSum), 1)],
          ['>0.5 的方向', String(AC.nG50)], ['>1e-6 的方向', String(AC.rankG)],
          ['杠杆 <1e-3 的格', String(AC.lev.filter(v => v < 1e-3).length) + '/56'],
          ['后验 sd/先验 sd', Math.sqrt(1 - AC.levMax).toFixed(3) + '–' + Math.sqrt(1 - AC.levMin).toFixed(3)],
          ['M＝24 ⇒ tr/M', (AC.trG / 24).toFixed(3)]].forEach((r, i) => txt(cx, box(3).l + 4, 34 + i * 14, r[0].padEnd(13) + r[1], C.dim));
      } else if (gear === 1) {
        const oe = AC.oe.slice().sort((a, b) => Math.abs(b) - Math.abs(a));
        panel(cx, W, H, box(0), [{ x: oe.map((v, i) => i), y: oe.map(v => Math.max(1e-6, Math.abs(v)) / Math.abs(oe[0])), color: C.cyan, label: '|λ|/max', w: 2 },
          { x: oe.map((v, i) => i), y: oe.map((v, i) => i < 6 ? NaN : Math.abs(v) / Math.abs(oe[0])), color: C.red, dash: [4, 4], label: '第 7 支以后', w: 1 }],
          { log: true, title: '① Off(Σ) 满秩：52 正 4 负', xlab: '本征序', ylab: '' });
        panel(cx, W, H, box(1), [{ x: AC.lev.map((v, i) => i), y: AC.lev.map(v => 1 / (1 - v)), color: C.violet, label: '1/(1−ℓ)', w: 2 },
          { x: AC.lev.map((v, i) => i), y: AC.lev.map(() => 1), color: C.amber, dash: [4, 4], label: '1（SoV 要的那个对角）', w: 1 }],
          { title: '② 对角不是单位阵：1.039–1.444', xlab: '格', ylab: '' });
        panel(cx, W, H, box(2), [{ x: AC.re.map((v, i) => i), y: AC.re, color: C.green, label: 'R 的谱（升序）', w: 2 },
          { x: AC.re.map(() => 1), y: AC.re.map(() => 1), color: C.amber, dash: [4, 4], label: '1', w: 1 }],
          { title: '③ 针的谱：3 支 <0.05', xlab: '本征序', ylab: 'λ' });
        txt(cx, box(3).l + 4, 18, '④ 符号的账', C.text);
        const So = S.sov;
        [['G 的 min λ（先验度量）', ex(AC.ge[AC.p - 1], 1)],
          ['B＝I－R 的负支', AC.negB + '/56'], ['B 的 min／max', AC.minB.toFixed(3) + ' / ' + AC.maxB.toFixed(3)],
          ['tr B（恒等式 0）', ex(AC.trBal, 1)], ['Off(Σ) 的秩', AC.rankOff + '/' + AC.p],
          ['留下 对 丢掉', So.keptSum.toFixed(4) + ' = ' + So.dropAbs.toFixed(4)],
          ['被丢最大单支', ex(So.dropMax, 1)],
          ['√λ_min（σ 单位）', AC.sqrtLow[0].toExponential(2)]].forEach((r, i) => txt(cx, box(3).l + 4, 34 + i * 14, r[0].padEnd(15) + r[1], C.dim));
      } else if (gear === 2) {
        const mp = S.mp, rows = S.rows;
        panel(cx, W, H, box(0), [{ x: mp.corr.map((v, i) => i), y: mp.corr, color: C.cyan, label: '剩余块最大相关', w: 2 }],
          { title: '① 消元路上它不降反升', xlab: '步', ylab: 'corr' });
        const L = AM.LR.chol(mp.ord.map(i => mp.ord.map(j => S.acc.R[i][j])), S.acc.p);
        const nzr = L.map((row, j) => { let c = 0; for (let k = 0; k < j; k++) if (Math.abs(row[k]) / row[j] > 1e-12) c++; return c; });
        panel(cx, W, H, box(1), [{ x: nzr.map((v, i) => i), y: nzr, color: C.red, label: '每行非零系数', w: 2 },
          { x: nzr.map((v, i) => i), y: nzr.map((v, i) => i), color: C.amber, dash: [4, 4], label: 'j（满）', w: 1 }],
          { title: '② 满三角 ⇒ 没有自由因子', xlab: '行', ylab: '个数' });
        panel(cx, W, H, box(2), [{ x: rows.map(r => r.p), y: rows.map(r => Math.max(1e-4, Math.abs(r.gap))), color: C.violet, label: '|偏差|', w: 2 },
          { x: rows.map(r => r.p), y: rows.map(r => 0.13 * r.p), color: C.cyan, dash: [4, 4], label: '0.13·p', w: 1 }],
          { log: true, title: '③ 偏差 ≈ 每格 0.13 nats', xlab: 'p', ylab: '' });
        const xs = rows.map((r, i) => i);
        panel(cx, W, H, box(3), [{ x: xs, y: rows.map(r => Math.max(1e-3, Math.abs(r.corr))), color: C.green, label: 'corr(头,尾)', w: 2 },
          { x: xs, y: rows.map(r => Math.max(1e-3, r.tailSd)), color: C.pink, label: '尾账单路径 sd', w: 2 }],
          { log: true, title: '④ 头尾相关与尾的抖动', xlab: 'p 档', ylab: '' });
      } else if (gear === 3) {
        const rows = S.rows, xs = rows.map((r, i) => i), G3 = g3();
        panel(cx, W, H, box(0), [{ x: xs, y: rows.map(r => Math.abs(r.gap)), color: C.red, label: '|SoV−闭式|', w: 2 },
          { x: xs, y: rows.map(r => Math.max(1e-4, 3 * r.se)), color: C.cyan, dash: [4, 4], label: '3 se', w: 1 }],
          { log: true, title: '① p＝2 各档的绝对错', xlab: 'ρ 档', ylab: 'nats' });
        panel(cx, W, H, box(1), [{ x: xs, y: rows.map(r => Math.max(1, Math.abs(r.z))), color: C.violet, label: '|差|/se', w: 2 },
          { x: xs, y: rows.map(() => 3), color: C.amber, dash: [4, 4], label: '3', w: 1 }],
          { log: true, title: '② 几百个 se（ρ＝0 那档 r＝0 精确）', xlab: 'ρ 档', ylab: '' });
        panel(cx, W, H, box(2), [{ x: G3.p56.map((r, i) => i + 1), y: G3.p56.map(r => r.cv), color: C.green, label: 'cv', w: 2 },
          { x: G3.p56.map((r, i) => i + 1), y: G3.p56.map(r => Math.max(1e-6, r.se)), color: C.cyan, dash: [4, 4], label: 'se', w: 1 }],
          { log: true, title: '③ 56 维那条曲线的"精度"（同一条长流的前缀）', xlab: '2e3/6e3/2e4', ylab: '' });
        panel(cx, W, H, box(3), [{ x: G3.tolLad.map((r, i) => i), y: G3.tolLad.map(r => Math.max(1e-6, r.drop)), color: C.red, label: '丢掉的正质量', w: 2 },
          { x: G3.tolLad.map((r, i) => i), y: G3.tolLad.map(r => r.r), color: C.cyan, dash: [4, 4], label: '留下的方向数 r', w: 1 }],
          { log: true, title: '④ 阈值扫：r 从 4 到 6，扔掉的跟着涨', xlab: 'tol 档', ylab: '' },
          ['④ 那一格还没走：再按两击就有了', '（56 维那条曲线同理）']);
        txt(cx, box(0).l + 4, H - 14, '本档 tol＝10^−' + (2 + ti * 2) + '：留下 ' + S.sov.r + ' 支、丢掉 ' + S.sov.dropN + ' 支（合计 ' + S.sov.dropAbs.toFixed(4) + '）', C.dim);
      } else {
        const cells = S.front.slice().sort((a, b) => a.p - b.p || a.ri - b.ri), COL = [C.cyan, C.violet, C.amber, C.green, C.pink];
        panel(cx, W, H, box(0), RUL26.map((nm, ri) => { const cs = cells.filter(c => c.ri === ri);
          return { x: cs.map(c => c.p), y: cs.map(c => c.hi), color: COL[ri], label: nm, w: 2 }; }),
          { title: '① 上界随 p（一把一色）', xlab: 'p', ylab: 'ln 上界' });
        panel(cx, W, H, box(1), RUL26.map((nm, ri) => { const cs = cells.filter(c => c.ri === ri);
          return { x: cs.map(c => c.p), y: cs.map(c => Math.max(1e-300, lexp(c.cov))), color: COL[ri], label: nm, w: 2 }; }),
          { log: true, title: '② 覆盖率：塌到 0 就是墙', xlab: 'p', ylab: '' });
        panel(cx, W, H, box(2), [{ x: cells.map(c => c.p), y: cells.map(c => Math.max(1e-4, Math.abs(c.hi - c.mc))), color: C.violet, label: '上界−读数', w: 2 },
          { x: cells.map(c => c.p), y: cells.map(c => Math.max(1e-300, lexp(c.cmax))), color: C.pink, dash: [4, 4], label: '最大盒', w: 1 },
          { x: cells.map(c => c.p), y: cells.map(c => Math.pow(2, -c.p)), color: C.amber, dash: [2, 4], label: '2^−p', w: 1 }],
          { log: true, title: '③ 差价与体积引理', xlab: 'p', ylab: '' });
        const cur = cells.length ? cells[cells.length - 1] : null, lev = S.acc.lev;
        panel(cx, W, H, { l: box(3).l, t: 22, r: box(3).r, b: 26, keep: true },
          [{ x: lev.map((v, i) => i), y: lev, color: C.cyan, label: 'ℓ_j', w: 2 },
          { x: (cur ? cur.idx : []), y: (cur ? cur.idx.map(j => lev[j]) : []), color: C.red, label: '本格选的格', w: 4 }],
          { title: '④ 杠杆剖面 对 本格选中的格', xlab: '候选格 j', ylab: 'ℓ' },
          ['本格还没有选中的格', '按 单步 走一格就有了']);
      }
    }
    /* 每一条账的第一行都带上"这一击走到哪一格"——阶梯在走，页面上就必须看得见它在走 */
    function rungTag() {
      if (gear === 0) return '阶梯＝' + LAD0[Math.min(S.rung, LAD0.length - 1)];
      if (gear === 1) return '扫到 tol＝10^−' + (2 + (S.rung % TOL26.length) * 2) + '（滑杆在 10^−' + (2 + ti * 2) + '）';
      if (gear === 2) return 'p＝' + LAD2[S.rung % LAD2.length];
      if (gear === 3) return LAD3[S.rung % LAD3.length];
      return RUL26[S.rung % RUL26.length] + '×p＝' + PD26[Math.floor(S.rung / RUL26.length)];
    }
    function metrics() {
      const head = '［第 ' + (S.rung + 1) + '/' + ladderLen() + ' 格：' + rungTag() + '］';
      if (!S.acc) return [head + ' 后验不可 Cholesky', '按 运行', '—', '—'];
      const AC = S.acc;
      if (gear === 0) {
        const L = lads(), m24 = L.M.find(r => r.x === 24), m48 = L.M.find(r => r.x === 48);
        return [head + '数据方向数 tr G＝' + AC.trG.toFixed(6) + '（两条数法之差 ' + ex(Math.abs(AC.trG - AC.levSum), 1) + '；白化本征值之和 对 Σℓ_j 逐格杠杆）⇒ 24 行 Matsubara 只买到 ' + AC.trG.toFixed(2) + ' 个方向，其中 ' + AC.nG50 + ' 支超过 0.5',
          '随 M：' + (L.M.length ? L.M.map(r => r.x + ':' + r.trG.toFixed(3)).join(' ') : '还没走这一条阶梯（按 单步）')
          + (m24 && m48 ? '　M 从 24 到 48 只动 ' + (m48.trG - m24.trG).toFixed(3) + '（比值 tr/M 从 ' + (m24.trG / 24).toFixed(2) + ' 掉到 ' + (m48.trG / 48).toFixed(2) + '）⇒ 行数翻倍买不到方向，20 章那条饱和在这里第二次现身' : ''),
          '随噪声：' + (L.ns.length ? L.ns.map(r => r.x + ':' + r.trG.toFixed(3)).join(' ') : '—') + '；随温度：' + (L.T.length ? L.T.map(r => r.x + ':' + r.trG.toFixed(2)).join(' ') : '—') + '；随线宽 γ×k：' + (L.gam.length ? L.gam.map(r => r.x + ':' + r.trG.toFixed(2)).join(' ') : '—'),
          '杠杆区间 [' + AC.levMin.toFixed(4) + ', ' + AC.levMax.toFixed(4) + ']：低于 1e-3 的格 ' + AC.lev.filter(v => v < 1e-3).length + ' 个 ⇒ 没有"只有先验说话"的格子；后验 sd/先验 sd 全程 ' + Math.sqrt(1 - AC.levMax).toFixed(3) + '–' + Math.sqrt(1 - AC.levMin).toFixed(3) + '（本击 ' + S.ms + ' ms；四条扫掠一旦算过就留着，拖滑块只重算锚点）'];
      }
      if (gear === 1) {
        const So = S.sov;
        return [head + '先验度量 G：半正定（min λ＝' + ex(AC.ge[AC.p - 1], 1) + '）、秩 ' + AC.rankG + '、tr ' + AC.trG.toFixed(4) + '　⇒ Σ＝diag(α m)－G，低秩项在减号一侧',
          '相关度量 B＝I－R：' + AC.negB + ' 支负（min ' + AC.minB.toFixed(4) + '）、' + AC.possB + ' 支正，tr＝' + ex(AC.trBal, 1) + '（恒等式：tr R＝p）⇒ 正支质量 ' + So.keptSum.toFixed(5) + ' 与丢掉的正质量 ' + So.dropAbs.toFixed(5) + ' 逐位相同',
          'Off(Σ)＝Σ－diag Σ 的秩 ' + AC.rankOff + '/' + AC.p + '（' + AC.posOff + ' 正 ' + AC.negOff + ' 负）、最大支 ' + ex(Math.abs(AC.oe[0]), 2) + ' ⇒ 找不到对角 D 使 Σ－D 低秩半正定：分离变量的前提在代数上就断了',
          '针的谱版本：R 的 λ 小于 0.05 的 ' + AC.re.filter(v => v < 0.05).length + ' 支（√λ＝' + AC.sqrtLow.slice(0, 3).map(v => v.toExponential(1)).join(' / ') + ' 个 σ），其余 ' + AC.re.filter(v => v > 0.95).length + ' 支挤在 1 附近 ⇒ 扁的方向是集体模（最大分量 0.166、支撑 56/56），与 22 章条件截面 1.24e-3 σ 同量级但不是同一个量'];
      }
      if (gear === 2) {
        const rows = S.rows, bad = rows.filter(r => Math.abs(r.gap) > 3 * r.se).length;
        const nz2 = nzFrac(AC, S.mp.ord), cd2 = condFrac(AC, 24);
        return [head + '每一格都被碰：ℓ∈[' + AC.levMin.toFixed(4) + ', ' + AC.levMax.toFixed(4) + ']，低于 1e-3 的格 ' + AC.lev.filter(v => v < 1e-3).length + ' 个；最大主元序的 Cholesky 下三角非零 ' + nz2.nz + '/' + nz2.tt + ' ⇒ 与路径无关的因子 ' + (nz2.tt - nz2.nz) + ' 个，"尾巴是常数"在代数上不成立',
          '条件不解耦：给定杠杆最高的 24 格之后，剩余 ' + (cd2 ? cd2.n : '—') + ' 格的相关超过 0.02 的占 ' + (cd2 ? cd2.n02 + '/' + cd2.tot : '读不出') + ' 对（最大 ' + (cd2 ? cd2.mx.toFixed(4) : '—') + '）；最大主元消元路上剩余块最大相关 ' + S.mp.corr[0].toFixed(3) + ' → ' + S.mp.corr[29].toFixed(3) + '（前 30 步，不降反升）',
          '独立尾的代价：' + rows.map(r => 'p' + r.p + ' ' + (r.gap >= 0 ? '+' : '') + r.gap.toFixed(3)).join('　') + ' nats ⇒ 偏差与所有判据同向（一律偏高），' + bad + '/' + rows.length + ' 档超过 3 个 se，斜率约每格 0.13 nats',
          '尾账自己就是一条尾：最高那档 p＝' + rows[rows.length - 1].p + ' 的单路径尾账 sd ' + rows[rows.length - 1].tailSd.toFixed(1) + ' nats、corr(头,尾) ' + rows[rows.length - 1].corr.toFixed(2) + '；同一条路径的头账 ' + rows[rows.length - 1].head.toFixed(2) + ' 对 全路径 ' + rows[rows.length - 1].lnP.toFixed(2) + '（cv ' + rows[rows.length - 1].cv.toFixed(2) + '）⇒ 想"积掉尾巴"的人得先解释这条 sd（阶梯走到 ' + rows.length + '/' + LAD2.length + ' 档）'];
      }
      if (gear === 3) {
        const G3 = g3(), u = G3.p56.length ? G3.p56[G3.p56.length - 1] : null;
        const a2 = S.rows.find(r => r.rho === 0.3), a0 = S.rows.find(r => r.rho === 0);
        return [head + (u ? 'SoV 在 56 维：lnP＝' + u.lnP.toFixed(3) + ' ± ' + u.se.toFixed(3) + '，cv ' + u.cv.toFixed(2) + '，n_eff ' + ex(u.nEff, 1)
            + '（同一条长流的前缀 ' + G3.p56.map(x => x.np).join('/') + '；三种子 ' + (G3.seeds.length ? G3.seeds.map(s => s.lnP.toFixed(3)).join('/') : '在后面一格') + '）'
            : '56 维那条曲线还没走：按 单步 走到第 ' + (RHO26.length + 1) + ' 格（一条 2×10⁴ 路径的长流，实测 ' + S.ms + ' ms）')
            + '——23 章在同一点 cv＝41.8、n_eff≈1，所以它看着像墙被绕过了',
          a2 ? '判它死刑：p＝2、ρ＝0.3 闭式 ' + a2.exact.toFixed(6) + ' 对 SoV ' + a2.lnP.toFixed(6) + ' ⇒ 差 ' + a2.gap.toFixed(4) + ' nats＝' + a2.z.toFixed(0) + ' se（P 从 ' + Math.exp(a2.exact).toFixed(4) + ' 被推成 ' + Math.exp(a2.lnP).toFixed(4) + '，比独立的 0.25 还低，方向都反）'
            + (a0 ? '；ρ＝0 那档 r＝' + a0.r + ' ⇒ 精确退化成乘积（差 ' + a0.gap.toExponential(1) + '＝Φ 表中心的账）' : '（下一格走 ρ＝0 看它退化）')
            : 'ρ 阶梯还没走到 ρ＝0.3 那一格（它排在第一格）',
          '为什么必然错：截断留下 ' + S.sov.r + ' 支正 β（合计 ' + S.sov.keptSum.toFixed(4) + '）、扔掉 ' + S.sov.dropN + ' 支、正质量 ' + S.sov.dropAbs.toFixed(4) + '，最大单支 ' + ex(S.sov.dropMax, 1) + '；tr(I－R)≡0 ⇒ 这两边一样多。被扔的不是小量，是某些方向方差的几成',
          G3.cf4 ? '同一段代码的三档对照：p＝2 差 ' + (a2 ? a2.gap.toFixed(3) : '—') + '、p＝4 差 ' + (G3.mc4.lnP - G3.cf4.hi).toFixed(4) + ' 对认证上界 ' + fx(G3.cf4.hi, 4) + '（读数 ' + G3.mc4.lnP.toFixed(4) + ' ⇒ ' + (G3.mc4.lnP > G3.cf4.hi ? '压线上' : '落进夹逼') + '）、p＝56 无从判（那里没有尺子）⇒ 23 章那条纪律第三次兑现：先在闭式上量它自己，再让它在 56 维说话'
            : 'p＝4 的对照与 tol 扫在最后一格：那里能看见同一个估计器＂看着合理＂的样子'];
      }
      const cells = S.front.slice().sort((a, b) => a.p - b.p || a.ri - b.ri), cur = cells[cells.length - 1];
      const withLo = cells.filter(c => isFinite(c.lo));
      const best = cells.slice().sort((a, b) => a.hi - b.hi)[0];
      const seg = (a, b) => { let s = 0; for (let j = a; j < b; j++) s += AC.lev[j]; return (s / (b - a)).toFixed(4); };
      return [head + '已走 ' + cells.length + '/' + ladderLen() + ' 格（一格＝一把尺子×一个 p），本击 ' + S.ms + ' ms：' + (cur ? RUL26[cur.ri] + ' p＝' + cur.p + '（这台 ' + cur.k + ' 刀、按 p² 封顶 ' + cur.cap + '）⇒ [' + fx(cur.lo, 2) + ', ' + fx(cur.hi, 3) + '] 覆 ' + ex(lexp(cur.cov), 1) : '按 单步'),
        '目前最紧的一条上界：lnP₅₆ ≤ ' + (best ? best.hi.toFixed(3) + '（' + RUL26[best.ri] + ' 的前 ' + best.p + ' 格，前四格 ' + best.head4.join(',') + '）' : '—') + '；两条界都打通的格子有 ' + withLo.length + ' 个' + (withLo.length ? '，最远在 p＝' + withLo.sort((a, b) => a.p - b.p).slice(-1)[0].p : ' ⇒ 现在只剩上界可说'),
        '体积引理在每一格都仍然成立：e^cmax 对 2^−p＝' + cells.slice(-4).map(c => RUL26[c.ri].slice(0, 2) + '·p' + c.p + ' ' + (isFinite(c.cmax) ? ex(lexp(c.cmax), 1) : '—') + '/' + Math.pow(2, -c.p).toExponential(1)).join('　') + '（对照 12800 刀那一格：自然序 p＝16 给 [－113.380, －13.722]、e^cmax＝1.526e-5＝2^−16 逐位吻合）',
        '低秩的副产品（杠杆序）不合格：' + (cells.some(c => c.ri === 3) && cells.some(c => c.ri === 0) ? '杠杆降序 ≤' + cells.filter(c => c.ri === 3).sort((a, b) => a.hi - b.hi)[0].hi.toFixed(3) + ' 对 自然序 ≤' + cells.filter(c => c.ri === 0).sort((a, b) => a.hi - b.hi)[0].hi.toFixed(3) + '；' : '两把都还没走到；') + '机制在杠杆剖面：ℓ[0,8)＝' + seg(0, 8) + ' 是全场最高的一簇、中段 ℓ[28,40)＝' + seg(28, 40) + ' ⇒ 约束最紧处＝数据最响处'];
    }
    boot();
    return { set, step, draw, chart, metrics };
  }
});
