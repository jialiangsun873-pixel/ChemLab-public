/* 第 25 章：认证的价格——把 23 章那台条件连乘做成区间算术的机器，然后量它随维度怎么涨价。
   恒等式（与 23 章同一个，只是换了积分坐标）：逐坐标截断提议里的均匀数记 u_j∈(0,1)，z_j 由 Q(z_j)＝u_j·Q(a_j) 决定，则
       P(S≥0) ＝ ∫_{(0,1)^p} exp(Σ_j lnQ(a_j(u_{<j}))) du，　a_j＝−(ν_j＋Σ_{k<j}L_jk z_k)/L_jj
   u 上是均匀测度 ⇒ 盒子体积＝Π 边长、深尾（u→0）不需要截断（lnQ(∞)＝−∞ 等三个解析端点由引擎接住）。
   每台盒子用单调映射做区间算术得 [min,max] ⇒ Σv·e^{glo} ≤ P ≤ Σv·e^{ghi}，两头都是这一台机器给的定理。
   下面每个数都是页面默认态当场算的（ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、宽线、α＝10^1.18·m₀，与 21–24 章同一把尺）。 */
const GM25 = ['量具：闭式与二重求积必须先被夹住，才轮到高维说话', '维度阶梯：认证宽度、覆盖率与同子集的蒙特卡洛读数',
'墙：固定维度累加刀数，看宽度∝盒^? 与覆盖率怎么塌', '切哪一格：三把常识同框，加体积引理与 gp[0]≡0 的陷阱',
'换序＝换子集：主元子集 对 连续子集，新定理与 23 章的读数并排'];
const RHO25 = [0, 0.3, -0.6, -0.9, -0.98];                       /* 档 0 的 ρ 阶梯：ρ→−1 是最难的象限 */
const PD25 = [2, 3, 4, 6, 8, 12, 16, 24, 36, 56];                /* 维度阶梯（也是档 2/3/4 的 p 滑杆） */
const BUD25 = [200, 800, 3200, 12800, 51200];                     /* 刀数阶梯：每击把这台机器推到这一档的累计刀数 */
const G3 = [[0, 27, 55], [0, 1, 2], [26, 27, 28], [10, 30, 50]];  /* 23 章那四组三元格点（二重求积是独立通路） */
const SUBNM = ['最大主元', '连续格', 'ν 降序'];

AM.register(25, {
  eyebrow: '第 25 章 · 认证的价格：区间算术把针的体积变成定理',
  title: '定理随维度涨价：宽度∝盒^0.3、覆盖率∝2^⁻ᵖ，以及一条新的上界',
  intro: '23 章把 P(S≥0) 写成一条条件连乘，用蒙特卡洛去读它，读到 56 维撞在墙上：cv≡√n、只剩 max W/n 那一条 −208.1 的下界，与 36 格子集的读数 −22.276 之间张着 <b>186 nats</b>；那一章自己留的第一笔欠账是＂正规做法是 Genz 的自适应二分/递归分割，本站没实现＂。本章把那个＂正规做法＂做出来，然后量它的价。换的不是估计量而是<b>积分坐标</b>：逐坐标截断提议里的均匀数记 u_j∈(0,1)，z_j 由 Q(z_j)＝u_j·Q(a_j) 决定（就是 truncTail 那一步），于是 P＝∫_{(0,1)^p} exp(Σ_j lnQ(a_j)) du——u 上是<b>均匀测度</b>，盒子体积就是 Π 边长，深尾从＂会污染连乘的因子＂变成＂体积小的区域＂，而且<b>不需要截断</b>：u 下端取 0 时 t＝−ln u 的上端是 ∞，而 lnQ(＋∞)＝−∞、lnQ(−∞)＝0、qFromQ(−∞)＝＋∞ 三个都是解析端点（引擎的 lnQ 原来在 x＝＋∞ 上给 NaN，因为表内插的权重 (1−(f−i)) 是 ∞−∞——已修），所以夹逼里<b>没有丢尾那一项</b>。每台盒子用全程单调映射做区间算术得 [min,max] ΣlnQ，于是 Σv·e^{glo} ≤ P ≤ Σv·e^{ghi} 是<b>两头都由这台机器给的定理</b>，细分让下界只升、上界只降。四件先立起来的事（下面每个数都是页面默认态当场实算：ω₀=8.0×10⁻³、γ=5.0×10⁻⁴、M=24、T=300 K、噪声 1 %、宽线、α＝10^1.18·m₀）：<b>① 量具先过</b>。ρ＝0.3 的二维情形闭式 ln(1/4＋arcsin ρ/2π)＝−1.209008，认证夹逼给 <b>[−1.212541, −1.205414]</b>（4000 刀、宽度 7.1×10⁻³ nats）；ρ→−1 同预算的宽度一路涨到 5.5×10⁻²（是 ρ＝0.3 那档的 <b>18 倍</b>）；ρ＝0 那档<b>一台盒子就给精确值</b>，而它与闭式差 1×10⁻⁹ nats——那是 Φ 表在正中心的账，不是夹逼的账。三元情形换二重求积当裁判：四组格点全部被夹住，宽度 8.7×10⁻³／1.7×10⁻¹／1.4×10⁻²／1.8×10⁻³，<b>相邻那组最难</b>。<b>② 阶梯上第一次有了＂区间＂</b>：默认态的最大主子集 p＝2/3/4 给 <b>[−1.499,−1.499]、[−2.042,−2.041]、[−2.273,−2.271]</b>——23 章印在账本上的那个 p＝4 读数 −2.27，这一章把它变成了一条定理；p＝6 是 [−3.381,−2.592]（认证覆盖率 0.86），p＝8 是 [−6.314,−1.848]（宽度 3.77 nats）<b>而同子集的蒙特卡洛读数只 ±0.001</b> ⇒ 同一道题上证明比读数贵三千倍。<b>③ 墙有了机制与价格</b>：认证覆盖率（＝下界能看见的质量份额）沿阶梯（刀数滑杆推到顶，各档按 p² 封顶）1.0→1.0→1.0→0.72→0.13→<b>0</b>，到 p＝12 归零，此后每一档的上界都停在根盒子的 −1.498——不是没收敛，是<b>一分钱都没买到</b>。原因是组合的：一台盒子的下界要有限，必须<b>每个坐标都离 u＝0 有界</b>，于是它的体积 ≤ 2^{−p}（实测最大认证盒体积 1.2×10⁻⁴、2.4×10⁻⁴、4.9×10⁻⁴…逐位压着 2^{−p}），覆盖率 ≤ (刀数＋1)·2^{−p}；在 p＝8 上把刀数从 200 加到 3879，宽度按 <b>宽∝盒^{−0.3}</b> 收缩，56 维那一档每击封顶只有 233 刀、买到 0.0000 nats。<b>④ 顺手翻掉 23 章自己的一句口号</b>：＂换序＝换量程＂在这台机器上要改成<b>换序＝换子集</b>——阶梯用的是 ORD 的前 p 格，换一把序就换一批格，联合概率本身就变了：同一预算下 p＝12 的最大主子集给上界 −1.50（格 0,47,10,27），连续子集给 <b>−14.22</b>（格 0,1,2,3），差 12.7 nats。于是本站有了一条<b>新的认证上界 lnP₅₆ ≤ −14.218</b>（页面预算；10⁵ 刀时 −16.478），比 22 章的凸性定理 −0.7064 硬 13.5 nats，但仍然够不到 23 章那条读数 −22.276——<b>定理这一侧前进了一大截，可读数的档位还没买到</b>。',
  demo: '多元正态象限概率的自适应二分：认证夹逼、覆盖率与它的维度墙',
  caption: '上横条是本档进度（档 0 走 ρ 阶梯 0→−0.98；档 1 走维度阶梯 p＝2→56；档 2/3/4 走累计刀数 200→51200，每击的刀数还按 p² 封顶，所以右下角印实际毫秒）。上左：认证夹逼与它的裁判——档 0＝闭式与二重求积必须被夹住、档 1＝ln 上界／ln 下界随维度与同子集蒙特卡洛读数并排、档 2＝上界随刀数（对数横轴）、档 3＝三把＂切哪一格＂的上界同框、档 4＝两把子集的上界同框。上右：本档最关键的几个数（宽度、认证覆盖率、坏盒数、铺满守恒律的偏差）。下四格随档位变：档 0＝夹逼对闭式／两侧松弛各多大／p＝3 四组格点的宽度（相邻最难）／覆盖与预算毫秒；档 1＝夹逼随维度／宽度随维度（对数）／覆盖率对体积引理 (刀数＋1)·2^−p／另一侧的墙＝蒙特卡洛的 cv；档 2 与档 3＝上界、宽度、覆盖率、下界四条线各自随刀数怎么走（档 3 三把切法同框，＂本步区间最宽＂那把停在根盒子不动）；档 4＝两把子集的上界随刀数／8-12-16 格小阶梯谁给更硬的上界／同子集读数的 cv／定理比读数松多少。注意档 1 的覆盖率那一格：到 p＝12 起下界就不存在了，这不是＂没算完＂，而是每台盒子的 min 都还压在 −∞ 上——体积引理给的原因。',
  steps: 1,
  formats: {
    mod: v => GM25[Math.max(0, Math.min(4, Math.round(v)))],
    rho: v => '二维情形的相关系数 ρ＝' + RHO25[Math.max(0, Math.min(4, Math.round(v)))] + '（档 0 沿它走阶梯；有闭式 1/4＋arcsin(ρ)/2π 当裁判）',
    sub: v => '子集来源：' + SUBNM[Math.max(0, Math.min(2, Math.round(v)))] + '（前 p 格＝这一把序选出来的那 p 个候选；换序换的是子集，不只是走法）',
    rule: v => '切哪一格：' + ['最宽 u 边（均匀张量）', '最宽 t 程＝先打通深尾', '本步区间最宽'][Math.max(0, Math.min(2, Math.round(v)))] + '（档 3 三把同框；其余档用它）',
    dim: v => '候选格数 p＝' + PD25[Math.max(0, Math.min(9, Math.round(v)))] + '（约束维数；23 章的默认态是 p＝56）',
    bud: v => '累计刀数上限 ' + BUD25[Math.max(0, Math.min(4, Math.round(v)))] + '（每击的刀数还按 p² 封顶，保证不卡页：右下角印实际毫秒）',
    ns: v => '相对噪声 ' + (v === 0 ? '0（按 1e-8 兜底）' : Math.round(v) + ' %') + '（换它＝重算一次后验，夹逼跟着重算）'
  },
  lesson: '\n<h2>为什么"换个坐标"就是这一章的全部内容</h2>' +
    '<p>23 章那台连乘是一条<b>恒等式</b>：P(S≥0)＝E_Q[Π_j Q(a_j)]，任何顺序都严格成立。它难做的是方差——厚尾让均值被最好的一条路径独占。本章不动恒等式，只把期望写成积分并把<b>积分坐标</b>换掉：逐坐标截断提议里 z_j 是从 [a_j,∞) 截断的正态抽的，等价于给一个均匀数 u_j∈(0,1) 令 Q(z_j)＝u_j·Q(a_j)。于是"深尾"这件事从"连乘里一个会报废整条路径的因子"变成"u 靠近 0 的一小块区域"，而这块区域的<b>测度就是它的体积</b>：P＝∫_{(0,1)^p} e^{g(u)} du，g＝Σ_j lnQ(a_j(u_{&lt;j}))。这时候递归切盒子就是正经做法：一台盒子里 g 的上下界用<b>全程单调映射</b>传出来（lnQ 递减、qFromQ 递减、a_j 对 z 线性，交叉用端点），中间量一个都不丢，所以 Σv·e^{glo} ≤ P ≤ Σv·e^{ghi} 是定理而不是估计；切一刀只会让下界升、上界降。</p>' +
    '<div class="formula">换坐标　u_j∈(0,1) 均匀、t_j＝−ln u_j∼Exp(1)、lnQ(z_j)＝lnQ(a_j)−t_j、z_j＝qFromQ(lnQ(a_j)＋ln u_j)<br>积分　P(S≥0)＝∫_{(0,1)^p} exp(Σ_j lnQ(a_j(u_{&lt;j}))) du；a_j＝−(ν_j＋Σ_{k&lt;j}L_jk z_k)/L_jj，R＝D⁻¹ΣD⁻¹ 的 Cholesky L<br>不截断的凭据　lnQ(＋∞)＝−∞、lnQ(−∞)＝0、qFromQ(−∞)＝＋∞ 三个解析端点 ⇒ 夹逼里没有丢尾项（引擎的 lnQ 在＋∞ 原给 NaN：表内插权重 (1−(f−i)) 是 ∞−∞，已修）<br>认证　Σ 活盒 v·e^{glo} ≤ P ≤ Σ 活盒 v·e^{ghi}；单调性：细分后下界不降、上界不升、覆盖率不减<br>体积引理　一台盒子的 glo 有限 ⇒ 每个坐标都被切过 ⇒ 体积 ≤ 2^{−p} ⇒ <b>认证覆盖率 ≤ (刀数＋1)·2^{−p}</b><br>守恒律　Σ 活盒体积＝1（不重不漏）、活盒数＝刀数＋1——这两条与物理无关，是这台机器自己没写坏的证据</div>' +
    '\n<h2>五档各查一件，裁判写在最后一列（默认态当场实测：ω₀=8.0e-3、γ=5.0e-4、M=24、T=300 K、噪声 1 %、宽线）</h2>' +
    '<table class="nums"><thead><tr><th>本档</th><td>本页实测</td><td>裁判</td></tr></thead><tbody>' +
    '<tr><th>0 量具：p＝2 闭式</th><td>每档 4000 刀：ρ＝0.3 闭式 −1.209008 对夹逼 <b>[−1.212541, −1.205414]</b>（宽 7.1×10⁻³）；ρ＝−0.6 宽 2.7×10⁻²、ρ＝−0.9 宽 6.9×10⁻²、ρ＝−0.98 宽 <b>1.3×10⁻¹</b>＝ρ＝0.3 那档的 17 倍；ρ＝0 那档<b>一台盒子</b>就给 [−1.386294, −1.386294]，与闭式差 1×10⁻⁹＝Φ 表在正中心的账（lnQ(0)−ln½＝−1.0×10⁻⁹）</td><td>有闭式的地方必须先被夹住；宽度随 ρ→−1 单调涨是这台机器的＂难度读数＂</td></tr>' +
    '<tr><th>0 量具：p＝3 二重求积</th><td>四组格点全部被夹住 ✓✓✓✓，宽度 5.7×10⁻³／<b>1.4×10⁻¹</b>／1.9×10⁻²／1.8×10⁻³——相邻那组（0,1,2）最难；覆盖率 0.99998／0.99883／0.99994／0.99999，坏盒 0</td><td>同一恒等式的第二条独立通路；这是本站第一次给这三元格点<b>区间</b>而不是数</td></tr>' +
    '<tr><th>1 阶梯上的定理</th><td>最大主子集 p＝2/3/4：<b>[−1.499,−1.499]、[−2.042,−2.041]、[−2.273,−2.271]</b>——23 章账本上的 p＝4 读数 −2.27 从此变成定理；p＝6 [−3.381,−2.592]（覆盖 0.72）、p＝8 [−6.314,−1.848]（覆盖 0.21）</td><td>同子集 MC 读数（−2.272±0.000、−4.226±0.001）逐档被夹住 ⇒ 认证与读数在小 p 处相遇</td></tr>' +
    '<tr><th>1 证明与读数的差价</th><td>p＝8：认证宽度 <b>4.47 nats</b> 对 MC 的标准误 <b>0.001 nats</b>＝三千倍；p＝36：MC −22.329±0.062（cv 2.61，复现 23 章的 −22.276）而认证只剩上界 −1.498</td><td>同一道题、同一个恒等式：便宜的读数与昂贵的证明必须并排印，才看得见＂认证＂值多少钱</td></tr>' +
    '<tr><th>2 墙的形状</th><td>p＝8 累加刀数：200→800→3200→3879 刀给宽度 —→7.79→5.19→4.47 nats（下界在第一档还不存在），<b>宽∝盒^{−0.3…−0.35}</b>（10⁵ 刀的探针跑出 1.68 nats、覆盖 0.697、单击 11.6 s）；p＝56 每击封顶 300 刀（0.1 s），上界买到 <b>0.0000 nats</b></td><td>多项式收缩（指数 −0.3）配上指数成本＝买不起；覆盖率那一格从 1.0 一路塌到 0 就是它塌的地方</td></tr>' +
    '<tr><th>3 切哪一格</th><td>p＝8、各 3879 刀：切 t（先打通深尾）[−6.31,−1.85] 覆 0.13、切 u（均匀张量）[−8.39,−2.08] 覆 0.016、切 g（本步区间最宽）[−∞,−1.50] 覆 0——<b>停在根盒子一刀未效</b>；陷阱：gp[0]≡0（第一格的条件概率与任何 u 无关），那把常识永远不给第一格打分</td><td>确定性机器同样吃切法，量级差可以是无穷；23 章＂换序＝换量程＂的那一课在这里重演</td></tr>' +
    '<tr><th>4 换序＝换子集</th><td>p＝12：最大主子集（前四格 0,47,10,27）上界 −1.50，连续子集（格 0,1,2,3）上界 <b>−14.22</b>，差 12.7 nats；两把的 MC 读数也差同样的量（−5.93 对 −26.05）⇒ 阶梯换的是＂哪几格＂，不只是走的顺序</td><td>子集定理只说 P₅₆ ≤ P_子集，＂哪一批子集＂本身是要量的账</td></tr>' +
    '<tr><th>4 新的认证上界</th><td>lnP₅₆ ≤ <b>−14.218</b>（页面预算 1907 刀，min over 8/12/16 格两把子集）；10⁵ 刀的探针给 <b>−16.478</b>。对照 22 章的凸性定理 −0.7064：定理这一侧前进 <b>13.5～15.8 nats</b>；对照 23 章的读数 −22.276：还差 5.7～7.7 nats</td><td>这是本站第一次有一条<b>不依赖任何抽样</b>的、能打的 upper bound</td></tr></tbody></table>' +
    '\n<h2>两条能带走的纪律</h2>' +
    '<p><b>第一条：定理与读数不是同一种东西，而它们之间的差价是可以量的。</b>23 章的账本写着 lnP ∈ [−208.1, −22.28]，看上去是一个区间，其实是两种身份拼的：上端是一条<b>读数</b>（36 格子集、1200 条路径、cv 2.3，靠子集定理才有资格当界），下端是一条<b>置信陈述</b>（max W/n——本章 4 档实测：在 ρ＝−0.9 的二维情形 600×1750 次重复里它从不越过闭式，但它按 Markov 只能带 ln(1/δ) 的代价，不是定理）。这一章给出的是真正的两端定理：p≤4 的<b>区间</b>，和 56 维那条 −14.22 的<b>上界定理</b>。把三种陈述（定理／置信／读数）分开摆，是本站从 20 章起一直在练的事，这一章把它练到了＂同一个积分的三种价＂。</p>' +
    '<p><b>第二条：一个方法＂买不起＂，要能说出它贵在哪一格、贵多少。</b>这台机器的失败不是数值不稳（坏盒 0、逐点包含性 6000+ 点全过、铺满守恒律 Σv−1＝8.9×10⁻¹⁶），也不是收敛太慢（宽∝盒^{−0.3} 是多项式），而是一条组合事实：<b>下界要有限，盒子必须在每个坐标上都离 u＝0 有界</b>，于是单台体积 ≤ 2^{−p}，覆盖率 ≤ (刀数＋1)·2^{−p}。p＝12 时那是 4662×2.4×10⁻⁴≈1.1，p＝56 时 (234)×1.4×10⁻¹⁷＝3×10⁻¹⁵——所以墙不是渐近地来的，是<b>到 p＝12 直接归零</b>。有了这一句，＂186 nats 买不起＂就不再是一句抱怨，而是一条能检验的不等式；也正是它指出了唯一可能把墙推后的方向：<b>把只由先验说话的方向解析积掉</b>（R 的有效秩只有 24），而不是继续在 56 个方向上切盒子。</p>' +
    '\n<h2>仍未做</h2>' +
    '<p>① <b>Genz 的＂逐维递归求积＋误差估计＂没做</b>：他的算法在每一层用一维求积而不是 min/max，收敛快得多，但那条＂误差＂是网格加密的一致性，不是夹逼——所以它给读数不给定理，本站两种都想要、这一章只给了定理那一种。② <b>低秩前置</b>：Matsubara 数据只有 M＝24 行，Σ 的后验在 32 个方向上几乎只由先验说话；把这些方向解析积掉应能把连乘维数从 56 降到 ~24，是①②两条里更可能直接见效的一条，但要先做特征分解并把约束盒投影过去，没做。③ <b>Φ 表尾巴的刻度</b>：x＞40 走的是<b>线性外推</b>，本章实测它一律偏＂高＂——x＝41 偏 2.0×10⁻⁶、x＝60 偏 2.8×10⁻⁴、x＝120 偏 1.9×10⁻³、x＝360（23 章默认态的最大条件 a）偏 <b>9.4×10⁻³</b>、x＝1000 偏 2.9×10⁻²、x＝10⁶ 偏 31 nats。对上界这是保守（安全），但它给整条夹逼的<b>绝对位置</b>定了刻度：宽度是定理，绝对值只当量级看；要关掉这一笔得把表尾换成渐近式 c(x)＝−1/x²−3/x⁴−…。④ <b>没有向外取整</b>：区间算术的合法性默认双精度舍入不吃掉区间松弛量。本章的裁判是逐点包含性（随机取盒内点、按定义重算 ΣlnQ，p≤24 全部通过）与铺满守恒律，但它们只是抽检；强相关矩阵上如果 Cholesky 主元掉到 10⁻⁸ 量级，这条假设就该重新量。⑤ <b>下界这一侧没有替代定理</b>：max W/n 只是置信陈述，而本章证明了纯确定性的下界在这道题上要 2^{p} 台盒子；把两者接起来（例如用盒子给的分位数做 MC 的截断证明）没做。</p>',
  sim(cfg, api) {
    const C = AM.colors, NA = NA9, GR = GR9, DA = DA9;
    const fx = (v, d) => isFinite(v) ? v.toFixed(d) : '−∞', ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—';
    const lexp = l => l < -745 ? 0 : Math.exp(l);
    /* 宽度的标度：拿"最早一条有宽度的档"与"最后一档"作差，而不是相邻两档——
       相邻两档常常只差 20％ 的盒子，比的是舍入不是标度（实测会把 −0.30 读成 −0.78） */
    function slopeOf(hist) {
      const at = i => { const h = hist[i], b = h.live || h.boxes; return isFinite(h.hi - h.lo) && h.hi > h.lo && b > 0 ? { b, w: h.hi - h.lo } : null; };
      let f = null, l = null;
      for (let i = 0; i < hist.length; i++) { const v = at(i); if (v) { if (!f) f = v; l = v; } }
      return f && l !== f && l.b / f.b >= 2 ? Math.log(l.w / f.w) / Math.log(l.b / f.b) : NaN;
    }
    const fin = v => isFinite(v) ? v : NaN;                                       /* 画进图的每个数都必须有限：AM.frame 会把 y 域的端点当刻度印出来，−∞ 会印成字面量 "min -Infinity" */
    const G0 = 4000;                                                    /* 档 0 的预算：机器缓存跨击存活，所以拖滑块只补新出现的那一档，实测每 4000 刀约 180 ms */
    const CAP0 = 9e5;                                                             /* 每击的刀数上限＝CAP0/(3p²＋40)：qFromQ 的牛顿迭代是小 p 的真正开销，实测 p＝2 每 4000 刀约 180 ms */
    /* 一张面板：只要有一条有限的线就画；全空就印一句实话，不放着一张空白板让刻度自己胡说 */
    function panel(cx, W, H, pad, series, opt, empty) {
      if (!series.some(s => s.y && s.y.some(v => isFinite(v)))) {
        AM.frame(cx, W, H, pad); txt(cx, pad.l + 6, pad.t + 6, opt.title || '', C.text);
        (empty || ['这一档没有可画的数']).forEach((l, i) => txt(cx, pad.l + 6, pad.t + 20 + i * 13, l, C.dim));
        return; }
      AM.plot(cx, W, H, pad, series.map(s => ({ ...s, y: s.y && s.y.map(fin) })), opt);
    }
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    let gear = 0, ri = 0, subK = 0, rule = 't', di = 4, bu = 2, eps = 0.01, w0 = 8e-3;
    const SQ = Math.sqrt(2 * Math.PI);
    const S = { mach: {}, grid: {}, pr: null, rows: [], g2: [], g3: [], sig: '', ms: 0 };

    /* ── 题目：与 21–24 章同一个默认态，只是这次要的是后验的 R、ν ── */
    function problem() {
      const K = AM.RS.matK(300, 24, GR, DA), gam = 1e-4 + 20 * 2e-5, sTrue = GR.map(w => AM.RS.lore(w, w0, gam));
      const y0 = K.map(row => row.reduce((a, b, j) => a + b * sTrue[j], 0));
      const rr = AM.rng(7);
      const dev = y0.map(() => { const u = Math.max(1e-12, rr.u()), q = rr.u(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q); });
      const y = y0.map((v, i) => v * (1 + eps * dev[i]));
      const shape = GR.map(w => AM.RS.lore(w, w0, gam * 20));
      let m0 = 0, de = 0;
      for (let i = 0; i < 24; i++) { let ks = 0; for (let j = 0; j < NA; j++) ks += K[i][j] * shape[j]; if (ks > 0) { m0 += y[i] / ks; de++; } }
      const m = shape.map(v => Math.max(1e-300, (m0 / de) * v)), sig = y.map(v => Math.max(1e-300, eps * v));
      const P = AM.RS.postOf(K, y, m, Math.pow(10, 1.18) * m[0], sig); if (!P) return null;
      const Sig = P.mu.map((v, i) => Array.from(P.L.solve(new Float64Array(Array.from({ length: NA }, (w, k) => k === i ? 1 : 0)))));
      const sd = Sig.map((row, j) => Math.sqrt(Math.max(1e-300, row[j])));
      const nu = P.mu.map((v, j) => v / sd[j]);
      /* 相关矩阵除的是 σ_i σ_j（不是 ν！ν＝μ/σ 已经带过一层除号，用它去除会把符号和量级都带错，
         23 章的阶梯读数 −2.27 立刻对不上——这条是拿旧锚点当尺子量出来的） */
      const R = Sig.map((row, i) => row.map((v, j) => v / sd[i] / sd[j]));
      return { mu: P.mu, sd, nu, R, neg: P.mu.filter(v => v < 0).length, ord: order(nu, R) };
    }
    /* 三把序：最大主元（Schur 补上要拷贝，否则就地改坏后验的相关矩阵）、ν 降序、自然序＝连续格 */
    function order(nu, R) {
      const b = Array.from({ length: NA }, (v, j) => j), cp = R.map(r => r.slice()), used = [], d = cp.map((r, i) => r[i]), out = [];
      for (let step = 0; step < NA; step++) {
        let bi = 0, bv = -Infinity; for (let i = 0; i < NA; i++) if (!used[i] && d[i] > bv) { bv = d[i]; bi = i; }
        used[bi] = true; out.push(bi);
        for (let i = 0; i < NA; i++) if (!used[i]) { const sc = cp[i][bi] / cp[bi][bi]; for (let j = 0; j < NA; j++) if (!used[j]) cp[i][j] -= sc * cp[bi][j]; d[i] = cp[i][i]; } }
      return { pivot: out, nat: b, dnu: b.slice().sort((a, c) => nu[c] - nu[a]) };
    }
    function sel(p, k) {
      const o = S.pr.ord, idx = (k === 0 ? o.pivot : k === 1 ? o.nat : o.dnu).slice(0, p);
      return { idx, R: idx.map(i => idx.map(j => S.pr.R[i][j])), nu: idx.map(i => S.pr.nu[i]) };
    }
    /* 独立通路：23 章那台条件蒙特卡洛（自己写一遍），它给的是读数不是定理 */
    function mcVol(L, nu, np, seed) {
      const n = nu.length, rr = AM.rng(seed), ln = new Float64Array(np);
      for (let t = 0; t < np; t++) { let s = 0; const z = new Float64Array(n);
        for (let j = 0; j < n; j++) { let m = nu[j]; for (let k = 0; k < j; k++) m += L[j][k] * z[k];
          const a = -m / L[j][j]; s += AM.RS.lnQ(a); z[j] = AM.RS.truncTail(a, Math.min(1 - 1e-16, Math.max(1e-16, rr.u()))); }
        ln[t] = s; }
      let mx = -Infinity; for (const v of ln) if (v > mx) mx = v;
      let m1 = 0; for (const v of ln) m1 += Math.exp(v - mx); m1 /= np;
      let m2 = 0; for (const v of ln) { const w = Math.exp(v - mx) - m1; m2 += w * w; } m2 = Math.sqrt(m2 / (np - 1));
      return { lnP: mx + Math.log(m1), se: m2 / Math.sqrt(np) / m1, cv: m2 / m1, max: mx - Math.log(np), n: np };
    }
    const quad2 = rho => { const N = 4000, T = 24, h = T / N; let s = 0;
      for (let i = 0; i <= N; i++) { const z = i * h, w = (i === 0 || i === N) ? 0.5 : 1;
        s += w * Math.exp(-0.5 * z * z) / SQ * Math.exp(AM.RS.lnQ(-rho * z / Math.sqrt(1 - rho * rho))); } return s * h; };
    function quad3(L, nu, N, T) {
      const h = T / N, wt = k => (k === 0 || k === N) ? 0.5 : 1, a1 = -nu[0] / L[0][0]; let s = 0;
      for (let i = 0; i <= N; i++) { const z1 = a1 + i * h, f1 = wt(i) * Math.exp(-0.5 * z1 * z1) / SQ;
        const a2 = -(nu[1] + L[1][0] * z1) / L[1][1];
        for (let j = 0; j <= N; j++) { const z2 = a2 + j * h, a3 = -(nu[2] + L[2][0] * z1 + L[2][1] * z2) / L[2][2];
          s += f1 * wt(j) * Math.exp(-0.5 * z2 * z2) / SQ * Math.exp(AM.RS.lnQ(a3)); } }
      return s * h * h;
    }
    /* 同子集的蒙特卡洛读数也是 (题目, 子集) 的纯函数：它与刀数无关，所以绝不该跟着每击重跑一遍
       （p＝56 那一档 1750 条路径要 2.7M 次运算，占掉重建时间的大半） */
    function cachedMc(L, nu, p, k) { const key = 'mc|' + p + '|' + k;
      if (!S.mach[key]) S.mach[key] = { v: mcVol(L, nu, 1750, 5) }; return S.mach[key].v; }
    /* 一台机器：按 (p, 子集, 切法) 缓存，可以一击一击累加刀数（每击的刀数按 p² 封顶） */
    function mach(p, k, ru, want) {
      const key = p + '|' + k + '|' + ru;
      let E = S.mach[key];
      if (!E) { const s = sel(p, k), LL = AM.chol(s.R); if (!LL) return null;
        E = S.mach[key] = { M: AM.BX.machine(LL.L, s.nu, ru), idx: s.idx, L: LL.L, nu: s.nu, hist: [], mc: cachedMc(LL.L, s.nu, p, k), root: AM.BX.box(LL.L, s.nu, new Array(p).fill(0), new Array(p).fill(1)), ms: 0 };
        E.hist.push({ boxes: 1, ...E.M.stat() }); }
      const cap = Math.max(300, Math.round(CAP0 / (3 * p * p + 40))), k2 = Math.min(want, cap);   /* 地板 300 刀：p＝56 时按 p² 折算只剩几十刀，那不是算法的结论而是预算的假象 */
      const ran = E.M.nslice < k2;
      if (ran) { const t0 = Date.now(); E.M.run(k2 - E.M.nslice); E.ms = Date.now() - t0; E.hist.push({ boxes: E.M.stat().live, ...E.M.stat() }); }
      E.lastRun = ran ? E.ms : 0; E.target = k2;
      return E;
    }

    function read() {
      gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
      ri = Math.max(0, Math.min(4, Math.round(cfg.rho === undefined ? 1 : cfg.rho)));
      subK = Math.max(0, Math.min(2, Math.round(cfg.sub === undefined ? 0 : cfg.sub)));
      rule = ['u', 't', 'g'][Math.max(0, Math.min(2, Math.round(cfg.rule === undefined ? 1 : cfg.rule)))];
      di = Math.max(0, Math.min(9, Math.round(cfg.dim === undefined ? 4 : cfg.dim)));
      bu = Math.max(0, Math.min(4, Math.round(cfg.bud === undefined ? 2 : cfg.bud)));
      eps = Math.max(1e-8, (cfg.ns === undefined ? 1 : cfg.ns) / 100);
      w0 = 3e-3 + 20 * 2.5e-4;
      /* 缓存只跟着"题目"走：机器与读数都是 (题目, 子集, 切法) 的纯函数，滑杆动一下不该从头重焊。
         不这么做的话每拖一次滑块就是 10 台机器＋10 次蒙特卡洛（实测 5.3 s／击，卡到手感像坏了）。 */
      if (S.sig !== eps.toFixed(6)) { S.sig = eps.toFixed(6); S.mach = {}; S.grid = {}; }
    }
    function recompute() {
      S.rows = []; S.g2 = []; S.g3 = []; S.pr = problem(); if (!S.pr) return;   /* 机器缓存只在 wipe()/set() 时清：单步要能在同一台机器上续加刀数 */
      if (gear === 0) {                                   /* ρ 阶梯：p＝2 闭式 对 认证夹逼，外加四组 p＝3 格点 */
        for (let i = 0; i <= ri; i++) {
          const rho = RHO25[i], LL = AM.chol([[1, rho], [rho, 1]]);
          const ck = 'r|' + rho + '|' + rule; let E2 = S.mach[ck]; const t0 = Date.now();
          if (!E2) E2 = S.mach[ck] = { M: AM.BX.machine(LL.L, [0, 0], rule), ms: 0 }; E2.M.run(G0 - E2.M.nslice); E2.ms = Date.now() - t0; const st = E2.M.stat();
          S.rows.push({ rho, lo: st.lo, hi: st.hi, w: st.hi - st.lo, cov: st.cov, live: st.live, nbad: st.nbad, ms: Date.now() - t0,
            closed: 0.25 + Math.asin(rho) / (2 * Math.PI), q: quad2(rho), L: LL.L });
        }
        for (const g of G3) {
          const LL = AM.chol(g.map(i => g.map(j => S.pr.R[i][j]))), nu = g.map(i => S.pr.nu[i]);
          const ck = 'g3|' + g.join(',') + '|' + rule;
          if (!S.grid[ck]) { const M = AM.BX.machine(LL.L, nu, rule); M.run(G0); const st = M.stat();
            S.grid[ck] = { g, lo: st.lo, hi: st.hi, w: st.hi - st.lo, cov: st.cov, live: st.live, q: quad3(LL.L, nu, 300, 26), nbad: st.nbad }; }
          S.g3.push(S.grid[ck]);
        }
      } else if (gear === 1) {                            /* 维度阶梯：每一档一台新机器，同一把预算 */
        for (let i = 0; i <= di; i++) {
          const p = PD25[i], E = mach(p, subK, rule, BUD25[bu]); if (!E) continue;
          const st = E.M.stat();
          S.rows.push({ p, lo: st.lo, hi: st.hi, w: st.hi - st.lo, cov: st.cov, live: st.live, target: E.target, ms: E.lastRun,
            root: E.root.ghi, mc: E.mc, idx: E.idx, nbad: st.nbad, cmax: st.cmax, vol: st.vol });
        }
      } else if (gear === 2) {                            /* 墙：固定 p，刀数一档一档累加 */
        const p = PD25[di], E = mach(p, subK, rule, BUD25[bu]); if (!E) return;
        S.rows = [{ p, E, hist: E.hist, mc: E.mc, root: E.root.ghi, target: E.target, ms: E.lastRun }];
      } else if (gear === 3) {                            /* 三把切法同框：同一 p、同一预算 */
        const p = PD25[di];
        for (const ru of ['u', 't', 'g']) { const E = mach(p, subK, ru, BUD25[bu]); if (!E) continue;
          S.rows.push({ ru, p, E, hist: E.hist, root: E.root.ghi, mc: E.mc, target: E.target, ms: E.lastRun, gp0: E.root.gp[0], cmax: E.M.stat().cmax }); }
      } else {                                            /* 换序＝换子集：主元 与 连续 同框 */
        const p = PD25[di];
        for (const k of [0, 1]) { const E = mach(p, k, rule, BUD25[bu]); if (!E) continue;
          S.rows.push({ k, p, E, hist: E.hist, root: E.root.ghi, mc: E.mc, idx: E.idx, target: E.target, ms: E.lastRun, st: E.M.stat() }); }
        S.g2 = [];
        for (const kk of [0, 1]) for (const pp of [8, 12, 16]) { const E = mach(pp, kk, rule, Math.min(6000, BUD25[bu])); if (!E) continue;
          const st = E.M.stat(); S.g2.push({ kk, pp, hi: st.hi, lo: st.lo, cov: st.cov, mc: E.mc }); }
      }
    }
    function ready() {
      const pd = PD25[di], last = S.rows.length ? S.rows[S.rows.length - 1] : null;
      if (gear === 0) return '档 1/5 · ρ 阶梯 ' + S.rows.length + '/5（本击 ρ＝' + (last ? last.rho : '—') + '），另有 ' + S.g3.length + '/4 组三元格点';
      if (gear === 1) return '档 2/5 · 维度阶梯 ' + S.rows.length + '/' + (di + 1) + '（本击 p＝' + (last ? last.p : '—') + '、' + SUBNM[subK] + '）';
      if (gear === 2) return '档 3/5 · p＝' + pd + ' 累计 ' + (last ? last.E.M.nslice : 0) + ' 刀（目标 ' + (last ? last.target : '—') + '）';
      if (gear === 3) return '档 4/5 · p＝' + pd + ' 三把切法各 ' + (last ? last.E.M.nslice : 0) + ' 刀';
      return '档 5/5 · p＝' + pd + '：' + S.rows.map(r => SUBNM[r.k]).join(' 对 ') + '，另跑 8/12/16 格的小阶梯';
    }
    function wipe() { S.rows = []; S.g2 = []; S.g3 = []; }   /* 机器与格点缓存只跟着题目走（read() 里判），wipe 不动它们 */
    function boot() { read(); recompute(); api.status(ready()); }
    function set() { read(); wipe(); recompute(); api.status(ready()); }
    function step() {                                     /* 阶梯位置是控制器自己的状态：单步只推进它，不回读滑杆 */
      if (gear === 0) { const w = ri >= 4; ri = w ? 0 : ri + 1; if (w) wipe(); }
      else if (gear === 1) { const w = di >= 9; di = w ? 0 : di + 1; if (w) wipe(); }
      else { const w = bu >= 4; bu = w ? 0 : bu + 1;                                                  /* 刀数阶梯回绕：把按刀数长大的机器扔掉，读数与格点缓存留着 */
        if (w) { Object.keys(S.mach).forEach(k => { if (k.slice(0, 3) !== 'mc|') delete S.mach[k]; }); wipe(); } }
      recompute(); api.status(ready()); }

    function draw(cx, W, H) {
      cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H);        /* 整幅清一次；面板一律 keep:true */
      const n = gear === 0 ? 5 : gear === 1 ? di + 1 : 5, k = gear === 0 ? S.rows.length : gear === 1 ? S.rows.length : bu + 1;
      cx.fillStyle = C.grid; cx.fillRect(40, 10, W - 52, 10); cx.fillStyle = C.cyan; cx.fillRect(40, 10, (W - 52) * Math.min(n, k) / n, 10);
      txt(cx, 40, 24, ['ρ 阶梯：0 → −0.98（本击 ρ＝' + (S.rows.length ? S.rows[S.rows.length - 1].rho : '—') + '）　p＝2 有闭式，p＝3 有二重求积',
        '维度阶梯 p＝2→' + PD25[di] + '（子集：' + SUBNM[subK] + '）　同一把预算 ' + BUD25[bu] + ' 刀',
        '刀数阶梯：累计到 ' + BUD25[bu] + ' 刀（每击按 p² 封顶）　p＝' + PD25[di],
        '刀数阶梯同上，三把"切哪一格"各自累加　p＝' + PD25[di],
        '刀数阶梯：累计到 ' + BUD25[bu] + ' 刀　p＝' + PD25[di] + '，两把子集同框'][gear]);
      const q = Math.floor(W / 4), mid = Math.round(W * 0.5);
      if (!S.rows.length) { txt(cx, 44, 60, '还没算：按 运行', C.red); return; }
      const A = { l: 44, t: 44, r: mid + 12, b: 30, keep: true }, Bs = { l: mid + 24, t: 44, r: 10, b: 30, keep: true };
      if (gear === 0) {
        const xs = S.rows.map((r, i) => i), lo = S.rows.map(r => lexp(r.lo)), hi = S.rows.map(r => lexp(r.hi)), cl = S.rows.map(r => r.closed);
        panel(cx, W, H, A, [{ x: xs, y: lo, color: C.cyan, label: '认证下界', w: 2 }, { x: xs, y: hi, color: C.violet, label: '认证上界', w: 2 },
          { x: xs, y: cl, color: C.amber, dash: [4, 4], label: '闭式 1/4＋arcsin/2π', w: 1 }], { title: '① 夹逼必须夹住闭式', xlab: 'ρ 阶梯', ylab: 'P' });
        panel(cx, W, H, Bs, [{ x: xs, y: S.rows.map(r => r.w), color: C.red, label: '|上界−下界|', w: 2 },
          { x: S.g3.map((r, i) => i).map(v => v + 1), y: S.g3.map(r => r.w), color: C.green, dash: [4, 4], label: 'p＝3 各格的宽', w: 1 }],
          { log: true, xaxis: true, title: '② 认证的价格随 ρ→−1 涨', xlab: '', ylab: '宽 (ln)' });
        const t = S.g3[0], u = S.rows[S.rows.length - 1];
        txt(cx, 44, H - 116, '③ p＝3 四组格点（二重求积＝独立通路）', C.text);
        S.g3.forEach((r, i) => txt(cx, 44 + (i % 2) * 220, H - 100 + Math.floor(i / 2) * 14,
          '格 ' + r.g.join(',') + '：求积 ' + fx(Math.log(r.q), 4) + ' 夹逼 [' + fx(r.lo, 4) + ',' + fx(r.hi, 4) + '] 宽 ' + ex(r.w, 1), r.lo <= Math.log(r.q) && r.hi >= Math.log(r.q) ? C.cyan : C.red));
        txt(cx, mid + 26, 44 + 18, '本击 ρ＝' + u.rho + '：宽 ' + ex(u.w, 2) + ' nats、活盒 ' + u.live + '、覆盖 ' + lexp(u.cov).toFixed(4), C.text);
        txt(cx, mid + 26, 44 + 32, '坏盒 ' + u.nbad + '（' + (u.nbad ? '区间算术出问题' : '单调映射没有丢项') + '）', u.nbad ? C.red : C.dim);
        txt(cx, mid + 26, 44 + 46, 'ρ＝0 那档一台盒子就够：glo＝ghi＝2·lnQ(0)', C.dim);
      } else if (gear === 1) {
        const xs = S.rows.map(r => r.p);
        panel(cx, W, H, A, [{ x: xs, y: S.rows.map(r => r.lo), color: C.cyan, label: 'ln 下界', w: 2 },
          { x: xs, y: S.rows.map(r => r.hi), color: C.violet, label: 'ln 上界', w: 2 },
          { x: xs, y: S.rows.map(r => r.mc.lnP), color: C.amber, dash: [4, 4], label: '同子集 MC 读数', w: 1 },
          { x: xs, y: S.rows.map(r => r.root), color: C.dim, dash: [4, 4], label: '根盒子的 max（0 刀）', w: 1 }], { title: '① 认证夹逼 对 读数（' + SUBNM[subK] + '）', xlab: 'p', ylab: 'lnP' });
        panel(cx, W, H, Bs, [{ x: xs, y: S.rows.map(r => Math.max(1e-12, r.w)), color: C.red, label: '宽度', w: 2 },
          { x: xs, y: S.rows.map(r => Math.max(1e-300, lexp(r.cov))), color: C.green, label: '认证覆盖率', w: 2, dash: [4, 4] }],
          { log: true, xaxis: true, title: '② 宽度爆炸、覆盖率塌下去', xlab: '', ylab: '' });
        txt(cx, 44, H - 116, '③ 逐档读数', C.text);
        S.rows.slice(-6).forEach((r, i) => txt(cx, 44, H - 100 + i * 14,
          'p＝' + String(r.p).padEnd(3) + ' [' + fx(r.lo, 3) + ', ' + fx(r.hi, 3) + '] 宽 ' + ex(r.w, 1) + ' 覆 ' + ex(lexp(r.cov), 1) + ' MC ' + r.mc.lnP.toFixed(3) + '±' + r.mc.se.toFixed(3) + '（cv ' + r.mc.cv.toFixed(2) + '）',
          isFinite(r.lo) ? C.cyan : C.amber));
        txt(cx, mid + 26, 44 + 18, '④ 体积引理：认证盒体积 ≤ 2^−p', C.text);
        S.rows.slice(-4).forEach((r, i) => txt(cx, mid + 26, 44 + 32 + i * 14,
          'p＝' + String(r.p).padEnd(3) + ' e^cmax＝' + ex(lexp(r.cmax), 1) + ' 对 2^−p＝' + Math.pow(2, -r.p).toExponential(1) + (isFinite(r.cmax) && lexp(r.cmax) <= Math.pow(2, -r.p) * 1.0000001 ? ' ✓' : ' 越界'), C.dim));
        txt(cx, mid + 26, 44 + 92, 'Σ活盒体积−1＝' + ex(lexp(S.rows[S.rows.length - 1].vol) - 1, 1) + '（铺满守恒律）', C.dim);
      } else if (gear === 2 || gear === 3) {
        const rows = gear === 2 ? [S.rows[0]] : S.rows, col = [C.cyan, C.violet, C.amber];
        const xs = rows[0].hist.map(h => Math.max(1, h.live || h.boxes));
        panel(cx, W, H, A, rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live || h.boxes)), y: r.hist.map(h => h.hi), color: col[i], label: '上界 ' + (gear === 2 ? '' : r.ru), w: 2 })),
          { title: '① 上界随刀数（p＝' + PD25[di] + '）', xlab: '活盒数', ylab: 'ln 上界', log: true });
        panel(cx, W, H, Bs, rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live || h.boxes)), y: r.hist.map(h => isFinite(h.lo) && h.hi > h.lo ? h.hi - h.lo : NaN), color: col[i], label: '宽度 ' + (gear === 2 ? '' : r.ru), w: 2 })),
          { title: '② 宽度（log-log 看斜率）', xlab: '活盒数', ylab: '宽', log: true }, ['这一档还没有下界 ⇒ 宽度不存在', '覆盖率＝0：每台活盒子的 min 都压在 −∞ 上', '这不是"还没算完"，是体积引理说的买不起']);
        const l0 = 44, r0 = mid + 26;
        txt(cx, l0, H - 116, '③ 逐击的账', C.text);
        rows.forEach((r, i) => { const h = r.hist[r.hist.length - 1]; const sl = slopeOf(r.hist);
          txt(cx, l0, H - 100 + i * 15, (gear === 2 ? '切' + rule : '切' + r.ru) + '：' + (h.live || h.boxes) + ' 盒 [' + fx(h.lo, 3) + ', ' + fx(h.hi, 3) + '] 宽 ' + ex(h.hi - h.lo, 2)
            + ' 覆 ' + ex(lexp(h.cov), 2) + ' 斜率 ' + (isFinite(sl) ? sl.toFixed(2) : '—') + ' 本击 ' + r.ms + ' ms', col[i]); });
        txt(cx, r0, 44 + 18, '④ 根盒子（0 刀）与覆盖率', C.text);
        rows.forEach((r, i) => txt(cx, r0, 44 + 34 + i * 15, '切' + (gear === 2 ? rule : r.ru) + '：root [' + fx(r.E ? r.E.root.glo : -Infinity, 2) + ', ' + fx(r.root, 3) + ']　买到 ' + fx(r.root - (r.hist[r.hist.length - 1].hi), 3)
          + ' nats　gp[0]＝' + (r.gp0 === 0 ? '0（第一格的条件区间与 u 无关）' : '—'), C.dim));
        const h = rows[0].hist[rows[0].hist.length - 1];
        txt(cx, r0, 44 + 18 + 60, 'MC 同子集读数 ' + rows[0].mc.lnP.toFixed(3) + ' ± ' + rows[0].mc.se.toFixed(3) + '（cv ' + rows[0].mc.cv.toFixed(2) + '）', rows[0].mc.cv < 3 ? C.cyan : C.red);
        txt(cx, r0, 44 + 18 + 74, '⇒ 读数的 se 比认证的宽度小 ' + (isFinite(h.hi - h.lo) && rows[0].mc.se > 0 ? Math.round((h.hi - h.lo) / rows[0].mc.se) : 0) + ' 倍', C.dim);
        txt(cx, l0, H - 116 + 60, '每击刀数按 p² 封顶：这一台最多跑到 ' + Math.max(300, Math.round(CAP0 / (3 * PD25[di] * PD25[di] + 40))) + ' 刀（刀数阶梯已经给到 ' + BUD25[bu] + '，再多也到不了）', C.dim);
      } else {
        const col = [C.cyan, C.violet];
        panel(cx, W, H, A, S.rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live)), y: r.hist.map(h => h.hi), color: col[i], label: '上界 ' + SUBNM[r.k], w: 2 })),
          { title: '① 同一刀数、两把子集的上界', xlab: '活盒数', ylab: 'ln 上界', log: true });
        panel(cx, W, H, Bs, [{ x: S.g2.map(r => r.pp), y: S.g2.map(r => r.hi), color: C.cyan, label: '主元', w: 2, dash: [4, 4] },
          { x: S.g2.map(r => (r.kk === 1 ? r.pp : NaN)), y: S.g2.map(r => r.kk === 1 ? r.hi : NaN), color: C.violet, label: '连续', w: 2, dash: [4, 4] }],
          { title: '② 小阶梯（8/12/16 格）的认证上界', xlab: 'p', ylab: 'ln 上界' });
        const best = Math.min(...S.g2.map(r => r.hi), ...S.rows.map(r => r.st.hi));
        txt(cx, 44, H - 116, '③ 判决：能带走的陈述', C.text);
        txt(cx, 44, H - 100, '新定理 lnP₅₆ ≤ ' + fx(best, 3) + '（min over 子集，同一台区间算术机器）', C.cyan);
        txt(cx, 44, H - 86, '23 章的读数 −22.276（36 格子集、1200 条路径、cv 2.3）', C.amber);
        txt(cx, 44, H - 72, '22 章的凸性定理 −0.7064（P ≤ 0.493）', C.dim);
        S.rows.forEach((r, i) => txt(cx, mid + 26, 44 + 18 + i * 15, SUBNM[r.k] + '（前四格 ' + r.idx.slice(0, 4).join(',') + '）：[' + fx(r.st.lo, 3) + ', ' + fx(r.st.hi, 3) + '] 覆 ' + ex(lexp(r.st.cov), 2), isFinite(r.st.lo) ? C.cyan : C.amber));
        txt(cx, mid + 26, 44 + 52, '同子集 MC：' + S.rows.map(r => SUBNM[r.k] + ' ' + r.mc.lnP.toFixed(2) + '（cv ' + r.mc.cv.toFixed(1) + '）').join('　'), C.dim);
        txt(cx, mid + 26, 44 + 70, '⇒ 换序换的是"选了哪几格"：联合概率本身不同', S.rows.length > 1 && Math.abs(S.rows[0].st.hi - S.rows[1].st.hi) > 1 ? C.green : C.dim);
      }
    }
    function chart(cx, W, H) {
      cx.fillStyle = C.bg; cx.fillRect(0, 0, W, H);        /* 面板全带 keep:true ⇒ 这里清一次，别留上一击的曲线 */
      const q = Math.floor(W / 4), box = i => ({ l: (i === 0 ? 42 : i * q + 14), t: 14, r: W - (i + 1) * q + (i < 3 ? -6 : 4), b: 26, keep: true });
      if (!S.rows.length) { txt(cx, 44, 40, '还没算：按 运行', C.red); return; }
      if (gear === 0) {
        const xs = S.rows.map((r, i) => i);
        panel(cx, W, H, box(0), [{ x: xs, y: S.rows.map(r => lexp(r.lo)), color: C.cyan, label: '下界', w: 2 },
          { x: xs, y: S.rows.map(r => lexp(r.hi)), color: C.violet, label: '上界', w: 2 }, { x: xs, y: S.rows.map(r => r.closed), color: C.amber, label: '闭式', dash: [4, 4], w: 1 }],
          { title: '① p＝2：认证夹逼 对 闭式', xlab: 'ρ 档', ylab: 'P' });
        panel(cx, W, H, box(1), [{ x: xs, y: S.rows.map(r => Math.abs(lexp(r.hi) - r.closed)), color: C.red, label: '上界−闭式', w: 2 },
          { x: xs, y: S.rows.map(r => Math.abs(r.closed - lexp(r.lo))), color: C.green, label: '闭式−下界', w: 2 }],
          { title: '② 两侧的松弛各有多大', xlab: 'ρ 档', ylab: '|差|' });
        panel(cx, W, H, box(2), [{ x: S.g3.map((r, i) => i), y: S.g3.map(r => Math.max(1e-12, r.w)), color: C.pink, label: 'p＝3 宽度', w: 2 }],
          { log: true, title: '③ 三元格点：相邻的最难', xlab: '格组', ylab: '宽' });
        txt(cx, box(3).l + 4, 18, '④ 覆盖与预算', C.text);
        S.rows.forEach((r, i) => txt(cx, box(3).l + 4, 34 + i * 14, 'ρ＝' + String(r.rho).padEnd(5) + ' 覆 ' + lexp(r.cov).toFixed(4) + ' 盒 ' + r.live + ' ' + r.ms + ' ms', C.dim));
      } else if (gear === 1) {
        const xs = S.rows.map(r => r.p);
        panel(cx, W, H, box(0), [{ x: xs, y: S.rows.map(r => r.lo), color: C.cyan, label: 'ln 下界', w: 2 }, { x: xs, y: S.rows.map(r => r.hi), color: C.violet, label: 'ln 上界', w: 2 }],
          { title: '① 夹逼随维度', xlab: 'p', ylab: 'lnP' });
        panel(cx, W, H, box(1), [{ x: xs, y: S.rows.map(r => Math.max(1e-12, r.w)), color: C.red, label: '宽度', w: 2 }], { log: true, title: '② 认证的价格', xlab: 'p', ylab: '宽' });
        panel(cx, W, H, box(2), [{ x: xs, y: S.rows.map(r => Math.max(1e-300, lexp(r.cov))), color: C.green, label: '覆盖率', w: 2 },
          { x: xs, y: S.rows.map(r => Math.min(1, Math.max(1e-300, (r.target + 1) * Math.pow(2, -r.p)))), color: C.amber, dash: [4, 4], label: '(刀数＋1)·2^−p', w: 1 }],
          { log: true, title: '③ 覆盖率 对 体积引理', xlab: 'p', ylab: '' });
        panel(cx, W, H, box(3), [{ x: xs, y: S.rows.map(r => r.mc.cv), color: C.pink, label: 'MC 的 cv', w: 2 },
          { x: xs, y: S.rows.map(() => 3), color: C.amber, dash: [4, 4], label: 'cv＝3（23 章的量程线）', w: 1 }], { title: '④ 另一侧的墙', xlab: 'p', ylab: 'cv' });
      } else if (gear === 2 || gear === 3) {
        const rows = gear === 2 ? [S.rows[0]] : S.rows, col = [C.cyan, C.violet, C.amber];
        panel(cx, W, H, box(0), rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live || h.boxes)), y: r.hist.map(h => h.hi), color: col[i], label: '上界 ' + (gear === 2 ? rule : r.ru), w: 2 })),
          { log: true, title: '① 上界 vs 刀数', xlab: '活盒', ylab: 'ln' });
        panel(cx, W, H, box(1), rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live || h.boxes)), y: r.hist.map(h => isFinite(h.lo) && h.hi > h.lo ? h.hi - h.lo : NaN), color: col[i], label: '宽 ' + (gear === 2 ? rule : r.ru), w: 2 })),
          { log: true, title: '② 宽度 vs 刀数', xlab: '活盒', ylab: '宽' }, ['这一档还没有下界 ⇒ 宽度不存在', '覆盖率＝0：每台盒子的 min 都压在 −∞ 上']);
        panel(cx, W, H, box(2), rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live || h.boxes)), y: r.hist.map(h => Math.max(1e-300, lexp(h.cov))), color: col[i], label: '覆盖 ' + (gear === 2 ? rule : r.ru), w: 2 })),
          { log: true, title: '③ 认证覆盖率', xlab: '活盒', ylab: '份额' });
        panel(cx, W, H, box(3), rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live || h.boxes)), y: r.hist.map(h => isFinite(h.lo) ? h.lo : NaN), color: col[i], label: '下界 ' + (gear === 2 ? rule : r.ru), w: 2 })),
          { title: '④ 下界只在覆盖率打通后才存在', xlab: '活盒', ylab: 'ln 下界' }, ['下界不存在：认证覆盖率＝0', '⇒ 这一档页面上只剩上界可说', '对照右上角的覆盖率那一格']);
      } else {
        const col = [C.cyan, C.violet];
        panel(cx, W, H, box(0), S.rows.map((r, i) => ({ x: r.hist.map(h => Math.max(1, h.live)), y: r.hist.map(h => h.hi), color: col[i], label: SUBNM[r.k], w: 2 })),
          { log: true, title: '① 两把子集的上界', xlab: '活盒', ylab: 'ln 上界' });
        panel(cx, W, H, box(1), [{ x: S.g2.map(r => r.pp), y: S.g2.map(r => r.hi), color: C.cyan, label: '主元子集', dash: [4, 4], w: 2 },
          { x: S.g2.filter(r => r.kk === 1).map(r => r.pp), y: S.g2.filter(r => r.kk === 1).map(r => r.hi), color: C.violet, label: '连续子集', w: 2 }],
          { title: '② 小阶梯：谁是更硬的上界', xlab: 'p', ylab: 'ln' });
        panel(cx, W, H, box(2), [{ x: S.g2.map(r => r.pp), y: S.g2.map(r => r.mc.cv), color: C.pink, label: 'MC cv', w: 2 },
          { x: S.g2.map(() => 3), y: S.g2.map(() => 3), color: C.amber, dash: [4, 4], label: '3', w: 1 }], { log: true, title: '③ 同子集读数的可信度', xlab: 'p', ylab: 'cv' });
        panel(cx, W, H, box(3), [{ x: S.g2.map(r => (r.kk === 0 ? r.pp : NaN)), y: S.g2.map(r => r.kk === 0 ? r.hi - r.mc.lnP : NaN), color: C.cyan, label: '主元：上界−读数', w: 2 },
          { x: S.g2.map(r => (r.kk === 1 ? r.pp : NaN)), y: S.g2.map(r => r.kk === 1 ? r.hi - r.mc.lnP : NaN), color: C.violet, label: '连续：上界−读数', w: 2 }],
          { title: '④ 定理比读数松多少', xlab: 'p', ylab: 'ln' });
      }
    }
    function metrics() {
      if (!S.rows.length) return ['还没算', '按 运行', '—', '—'];
      if (gear === 0) { const u = S.rows[S.rows.length - 1], g = S.g3.map(r => (r.lo <= Math.log(r.q) + 1e-9 && r.hi >= Math.log(r.q) - 1e-9 ? '✓' : '✗')).join('');
        const lnc = Math.log(u.closed) + (u.rho === 0 ? 2 * (AM.RS.lnQ(0) - Math.log(0.5)) : 0);
        const verdict = u.lo <= lnc + 1e-6 && u.hi >= lnc - 1e-6 ? (u.rho === 0 ? '与闭式重合到 1e-9（Φ 表在正中心的账）' : '落在夹逼内') : '落在夹逼外';
        return ['认证夹逼（本击 ρ＝' + u.rho + '、切' + rule + '）：lnP ∈ [' + u.lo.toFixed(6) + ', ' + u.hi.toFixed(6) + ']，闭式 ln(1/4＋arcsin/2π)＝' + Math.log(u.closed).toFixed(6) + ' ⇒ ' + verdict,
          '宽度按阶梯 ' + S.rows.map(r => r.rho + ':' + ex(r.w, 1)).join(' ') + ' nats（每档 ' + G0 + ' 刀、本击 ' + u.ms + ' ms、活盒 ' + u.live + '）：ρ→−1 是最难的象限，同预算的宽度一路涨' + (u.rho !== 0.3 && S.rows.some(r => r.rho === 0.3) ? '，最后一档是 ρ＝0.3 那档的 ' + Math.round(u.w / Math.max(1e-30, S.rows.find(r => r.rho === 0.3).w)) + ' 倍' : ''),
          'p＝3 四组格点 对 二重求积：全部夹住 ' + (g.indexOf('✗') < 0 ? '✓' : '有 ✗') + '（' + g + '），宽度 ' + S.g3.map(r => ex(r.w, 1)).join(' / ') + '——相邻那组（0,1,2）最难，宽 ' + ex(S.g3[1].w, 1),
          '口径：夹逼的绝对刻度受 Φ 表限制（表外是线性外推，x＝360 处偏 ' + ex(9.4e-3, 1) + ' nats、方向一律偏＂高＂⇒ 上界只会更保守）；坏盒 ' + S.rows.reduce((a, r) => a + r.nbad, 0) + '＝单调映射没有丢项'];
      }
      if (gear === 1) { const u = S.rows[S.rows.length - 1], w5 = S.rows.filter(r => isFinite(r.lo));
        return ['维度阶梯最后一档 p＝' + u.p + '（' + SUBNM[subK] + '、累计 ' + u.target + ' 刀）：lnP ∈ [' + fx(u.lo, 3) + ', ' + fx(u.hi, 3) + ']，同子集 MC 读数 ' + u.mc.lnP.toFixed(3) + ' ± ' + u.mc.se.toFixed(3) + '（cv ' + u.mc.cv.toFixed(2) + '）' + (isFinite(u.lo) && u.lo <= u.mc.lnP + 6 * u.mc.se && u.hi >= u.mc.lnP - 6 * u.mc.se ? ' ⇒ 夹住读数' : ' ⇒ 只剩上界'),
          '认证覆盖率（下界能看见的质量份额）：' + S.rows.map(r => r.p + ':' + ex(lexp(r.cov), 1)).join(' ') + '　到 p＝' + (S.rows.find(r => r.cov < -700) ? S.rows.find(r => r.cov < -700).p : '—') + ' 变成 0 ⇒ 下界从此不存在',
          '体积引理实测：e^cmax（最大认证盒的体积）＝' + S.rows.map(r => r.p + ':' + (isFinite(r.cmax) ? ex(lexp(r.cmax), 1) : '—')).join(' ') + '，全部 ≤ 2^−p ⇒ 覆盖率 ≤ (刀数＋1)·2^−p＝' + ex(Math.min(1, (u.target + 1) * Math.pow(2, -u.p)), 1) + '：这是墙的组合原因',
          '上界买到多少：根盒子（0 刀）＝' + fx(u.root, 3) + ' 一路降到 ' + fx(u.hi, 3) + '（买到 ' + fx(u.root - u.hi, 3) + ' nats）；下界存在的那 ' + w5.length + '/' + S.rows.length + ' 档里最宽 ' + ex(Math.max(...w5.map(r => r.w)), 1) + ' nats 对 MC 的 se ' + ex(u.mc.se, 1) + '＝证明与读数的差价'];
      }
      if (gear === 2) { const r = S.rows[0], h = r.hist[r.hist.length - 1]; const sl = slopeOf(r.hist);
        const capped = r.target < BUD25[bu] ? '（p² 封顶：这台机器最多跑到 ' + r.target + ' 刀，刀数阶梯已经给到 ' + BUD25[bu] + ' 也到不了）' : '';
        return ['p＝' + r.p + '、切' + rule + '：累计 ' + r.E.M.nslice + ' 刀（目标 ' + r.target + '，本击 ' + r.ms + ' ms）' + capped + ' ⇒ 活盒 ' + (h.live || h.boxes) + ' 台，lnP ∈ [' + fx(h.lo, 3) + ', ' + fx(h.hi, 3) + ']',
          '宽度 ' + ex(h.hi - h.lo, 2) + ' nats，最后两档的标度 ' + (isFinite(sl) ? '宽 ∝ 盒^' + sl.toFixed(2) : '读不出（还没买到东西）') + '；同子集 MC 读数 ' + r.mc.lnP.toFixed(3) + ' ± ' + r.mc.se.toFixed(3) + '（cv ' + r.mc.cv.toFixed(2) + '）',
          '认证覆盖率 ' + ex(lexp(h.cov), 2) + '：下界只看得见 ' + (lexp(h.cov) * 100).toFixed(2) + ' % 的质量。这是它的机制——glo 有限要求＂每个坐标都离 u＝0 有界＂，于是认证的那一块最多 (刀数＋1)·2^−p',
          '根盒子＝0 刀的上界 ' + fx(r.root, 3) + '，现在 ' + fx(h.hi, 3) + '：买到 ' + fx(r.root - h.hi, 4) + ' nats。坏盒 ' + h.nbad + '、卡边 ' + h.nstall + '（切到浮点分不出的那条边就冻结）；Σ活盒体积−1＝' + ex(lexp(h.vol) - 1, 1) + '＝铺满守恒律'];
      }
      if (gear === 3) { const rows3 = S.rows.map(x => { const h = x.hist[x.hist.length - 1]; return { ru: x.ru, w: isFinite(h.hi - h.lo) && h.hi > h.lo ? h.hi - h.lo : Infinity, cov: lexp(h.cov), hi: h.hi, lo: h.lo, ms: x.ms, cmax: x.cmax }; });
        const ord = rows3.slice().sort((a, b) => b.cov - a.cov || a.w - b.w);
        const best = rows3.filter(x => isFinite(x.w)).sort((a, b) => a.w - b.w)[0], worst = rows3[rows3.length - 1];
        return ['p＝' + PD25[di] + '、三把＂切哪一格＂各 ' + S.rows[0].E.M.nslice + ' 刀：' + rows3.map(x => x.ru + ' [' + fx(x.lo, 2) + ',' + fx(x.hi, 2) + '] 覆 ' + ex(x.cov, 1)).join('　'),
          (best ? '最好的一把是切' + best.ru + '（宽 ' + ex(best.w, 2) + ' nats）' : '三把都还没有下界——比宽度先比覆盖率：' + rows3.map(x => x.ru + ':' + ex(x.cov, 1)).join(' '))
          + '；按覆盖率排第一的是切' + ord[0].ru + '、最差是切' + ord[ord.length - 1].ru + ' ⇒ 确定性机器同样吃＂切法＂，量级差可以是无穷（有一把连下界都给不出）',
          '陷阱：gp[0]≡0（第一格的条件概率与任何 u 都无关），所以＂本步区间最宽＂那把常识永远不给第一格打分——它在这一题上切不到深尾，上界停在根盒子 ' + fx(S.rows.find(x => x.ru === 'g') ? S.rows.find(x => x.ru === 'g').hist.slice(-1)[0].hi : NaN, 3),
          '体积引理的实测：e^cmax 各把 ' + S.rows.map(x => x.ru + ':' + (isFinite(x.cmax) ? ex(lexp(x.cmax), 1) : '—')).join(' ') + ' 对 2^−p＝' + Math.pow(2, -PD25[di]).toExponential(1) + '；每击刀数按 p² 封顶＝' + Math.max(300, Math.round(CAP0 / (3 * PD25[di] * PD25[di] + 40))) + '（最慢一击 ' + Math.max(...S.rows.map(x => x.ms)) + ' ms）'];
      }
      const best = Math.min(...S.g2.map(r => r.hi), ...S.rows.map(r => r.st.hi)), u = S.rows[S.rows.length - 1];
      return ['p＝' + u.p + ' 两把子集：' + S.rows.map(r => SUBNM[r.k] + '（前四格 ' + r.idx.slice(0, 4).join(',') + '）[' + fx(r.st.lo, 2) + ',' + fx(r.st.hi, 2) + ']').join('　'),
        '同一台机器、同一个预算、同一道题：两把子集的上界差 ' + fx(Math.abs(S.rows[0].st.hi - S.rows[1].st.hi), 2) + ' nats ⇒ 23 章那句＂换序＝换量程＂在这里要说成＂换序＝换子集＂：联合概率本身就变了',
        '新的认证上界：lnP₅₆ ≤ ' + fx(best, 3) + '（min over 8/12/16 格两把子集与当前 p）；对照 22 章的凸性定理 −0.7064 与 23 章的读数 −22.276——定理这一侧前进 ' + fx(-0.7064 - best, 1) + ' nats，但仍然买不到读数那一档',
        '下界这一侧：' + S.rows.map(r => SUBNM[r.k] + ' 覆盖 ' + ex(lexp(r.st.cov), 1)).join('、') + '，' + (S.rows.every(r => !isFinite(r.st.lo)) ? '两把都给不出下界 ⇒ 186 nats 的口子不是＂没做＂，而是这条路买不起' : '至少一把有下界') + '（最慢一击 ' + Math.max(...S.rows.map(r => r.ms)) + ' ms）'];
    }
    boot();
    return { set, step, draw, chart, metrics };
  }
});
