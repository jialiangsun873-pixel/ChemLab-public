/* MC Lab · 第 8 章：成核、临界核与首通时间（固定 + 边界的盒子） */

MC.register(8, {
  eyebrow: '第 8 章 · 成核与首通时间',
  title: '亚稳态能活多久：山顶高度是速率的指数，指前因子只有 26 次尝试',
  intro: '过冷液体、过饱和蒸气、被反向磁场压着的磁体都停在"还没开始"的那一侧，因为要长出能活下来的新相，得先自己花钱造出一小块新相的界面。这块最小的活核叫临界核，它在约束自由能剖面上不是谷底而是山顶——一个方向上它是极大、另一个方向上是极小，所以是鞍点。本章把整件事放进一个还能全枚举的盒子：固定 + 边界的 L×L 方格 Ising，内部 (L−2)² 个自旋，L=6 时 16 个 ⇒ 65536 个态逐个数出来。于是"势垒多高、核多大、亚稳相活多久"第一次能用同一个精确答案对齐：壁能走格点等周问题（闭式 4J⌈2√a⌉），山顶在 T→0 命中它到 2×10⁻⁴，而指前因子在三个未截尾点上摊成同一个常数。',
  demo: '钉死边界的盒子、约束剖面 f(M) 与势垒的四条来源',
  caption: '上图左：L×L 盒，外圈是钉死的 + 边界（灰），内部 (L−2)² 个自旋在动；琥珀色虚线方块的边长是 T=0 等周预报的临界核尺度 √a*，粉色读数是当前最大液滴的面积。上图右：约束自由能 f(M)=−T·lnW(M)，以亚稳的全 + 端为零点 ⇒ 左端点 0、山顶 ΔΩ、右端点 −驱动力；底部灰柱是链条待过的 M 的直方图（跨成核事件累计）。上图最右：五条读数条。下图左：ΔΩ 对 |h| 的四条来源（枚举剖面 / 离散等周闭式 / 连续方形核 8J²/|h| / CNT 圆盘 πJ²/|h|）与竖线 h_coex(L)。下图右：页面自己攒的首通时间——ln τ 对 βΔΩ 的散点，直线是 ln τ = 3.27 + βΔΩ（3.27 来自本章打桩量出的指前因子）。链条策略有两种，各自放弃一点东西：「连续跑」（一路不停，⟨M⟩ 可以和枚举系综对账，但成核后就不回头，只能攒到一个事件）与「装填跑」（一成核就重装全 + ⇒ 攒得到寿命谱，代价是链条被反复拽回亚稳相，⟨M⟩ 不再是正则系综的估计）。',
  steps: 1,
  formats: {
    L: v => {
      const L = Math.round(v), n = (L - 2) * (L - 2);
      return '盒子 L=' + L + '（内部 ' + n + ' 个自旋，2^' + n + ' 个态' + (n <= 16 ? ' ⇒ 全枚举，有精确裁判' : ' ⇒ 不枚举，只剩闭式') + '）';
    },
    beta: v => 'β=' + v.toFixed(2) + '（T=' + (1 / v).toFixed(3) + '）· 速率 ∝ exp(βΔΩ)，指前取 26 次尝试',
    h: v => {
      const hc = MC.nucHcoex(slv8('L', 6), 1);
      return '外场 h=' + v.toFixed(2) + ' vs 盒内共存场 −4J/(L−2)=' + (-hc).toFixed(3) + ' ⇒ ' + (Math.abs(v) > hc ? '− 相在盒里真的胜出' : '+ 相仍是稳定相（无成核可谈）');
    },
    nstep: v => '每次点击 ' + Math.round(v) + ' 次单翻转尝试',
    mode: v => Math.round(v) ? '装填模式：一旦 M≤0 就重装全+，攒首通时间谱（⟨M⟩ 不再等于正则系综，因为链条被反复拽回亚稳相）' : '连续模式：链条一路跑，⟨M⟩ 直接和枚举系综对账（成核后就不回头）',
    ref: v => ['剖面叠加：只画枚举/闭式本身', '剖面叠加：等周闭式 max_a[4J⌈2√a⌉−2|h|a]（阶梯平台）', '剖面叠加：连续方形核 8J²/|h|', '剖面叠加：CNT 圆盘 πJ²/|h|'][Math.round(v)]
  },
  lesson: `
<h2>先把"亚稳"变成一个能算的盒子</h2>
<p>周期边界的 Ising 盒子里没法谈成核：翻不翻完整盒，能量都一样，你只能等热力学极限。所以这一章把边界<b>钉死成 +</b>，只让内部 (L−2)² 个自旋动，外场 h&lt;0 偏袒 − 相。这样 − 相确实"想"长大，但长大之前它是一坨被 + 包围的反相液滴，周长要付壁能。L=6 时内部 16 个自旋 ⇒ 65536 个态，<b>整个 g(E₀,M) 逐个数出来</b>（L=4/5/6 分别给 6、29、99 个 (E₀,M) 档，各 0.04 秒以内）。这是本站最后一个还能全枚举的相变舞台：L=7 的 2²⁵ 我让引擎直接返回 null。</p>
<p>钉边界有一个立刻要付的代价，而且我付过一次：<b>盒子里的共存场不是 0</b>。把整盒翻过去要付一整圈壁能 4J⌈2√n⌉，场只赚回 2|h|n，所以 − 相胜出需要</p>
<p><b>|h| &gt; h_coex(L) = 4J/(L−2)</b> —— L=4 是 2.000、L=5 是 1.333、L=6 是 1.000、L=8 是 0.667、L=10 是 0.500，随 L→∞ 才回到体相的 0。我最早扫的是 h=−0.7（因为无限大体系的共存场就是 0），拿到"势垒 14.20、且 |h| 越小势垒越高"这种鬼话。枚举剖面还给我 F(全+)−F(全−) = <b>−9.60 &lt; 0</b>：+ 相才是稳定相，那座山爬过去更贵，液滴必然缩小——它根本不是成核。<b>凡是把"相共存"写进有限盒子的问题，先问盒子里的共存场被边界移到哪里。</b></p>
<h2>壁能是格点等周问题，而它有闭式</h2>
<p>面积 a 的反相块在方格上最少要横 <b>2⌈2√a⌉</b> 根键（矩形越方越省周长；连续版就是圆的等周不等式）。于是液滴能量 ΔW(a,b) = 4J(a+b) − 2|h|ab 逐项精确——7 个矩形 × 3 个场全对，h=−0.7 时 1×1 给 6.60、3×3 给 11.40、4×3 给 11.20。整盒枚举出来的基态逐档落在闭式上：</p>
<pre>ΔE_min(a) = 4J⌈2√a⌉ = 0, 8, 12, 16, 16, 20, 20, 24, 24, 24, 28, 28, 28, 32, 32, 32, 32   (a = 0…16)
             ↑ 平台是性质不是 bug：a=3 与 4、5 与 6、7 与 8 与 9 的周长一样</pre>
<p><b>17 档 M 全部命中，一位小数都不差。</b>由此 T=0 势垒有闭式 ΔΩ = max_a[4J⌈2√a⌉ − 2|h|a]：h=−1.05 给 9.70、h=−1.4 给 7.60（a=3）、h=−2.5 给 3.00（a=1）。枚举剖面在 β=2000 上对它的相对差是 <b>2.0×10⁻⁴ ~ 1.4×10⁻³</b>，剩下那一丁点是 −T·Δln g 的熵修正，不是误差。还有：argmax 经常<b>并列</b>（h=−1 时 a=3、5、7 都给 10.00），所以"临界核的尺寸"在格点上本来就不是一个数——页面把整个并列集合打出来。</p>
<h2>山顶是鞍点，连续介质公式差 8/π</h2>
<p>ΔW(a,b) 的驻点在 a=b=s*=2J/|h|，那里<b>沿 a=b 走是下坡、沿 a=−b 走是上坡</b>（h=−0.7：山顶 11.429，两个邻点 11.079 与 11.779）——临界核是鞍，不是任何一边的极值。把液滴当连续圆盘做经典成核理论（CNT）会给 ΔG*=πσ²/Δg² = πJ²/|h|，格点方形核是 8J²/|h|，差 <b>8/π = 2.5465</b>。页面把两根线都画在旁边，实测 ΔΩ_格点/(8J²/|h|) = <b>1.27、1.32、1.33、1.17、0.94</b>（|h| 从 1.05 到 2.5）：小场时格点核比连续式还高（⌈·⌉ 向上取整），到 h=−2.5 临界核只剩<b>一个自旋</b>，"核是个几何形状"这件事自己先崩了，连续式反而偏低。<b>成核理论在单原子尺度上不给定量，只给"指数是 ΔΩ"这一句。</b></p>
<h2>把指前因子搬出小盒子：搬得动一个，搬不动另一个</h2>
<p>先说一条判据陷阱。我一开始拿 M≤0 当"成核了"，测出来 L=4…8 的寿命几乎不随体积变——但那句话是假的：<b>M≤0 本身要求翻完半个盒子，是个体积相关的目标</b>，盒子越大越难满足，正好抵掉起核位点的增加。换成体积无关的判据（最大连通 − 团簇长到 a*+2=5），β=1.5、h=−1.4 的越鞍首通时间是：</p>
<pre>L    5       6       7       8      10      12
τ  2.88e4  2.63e4  2.88e4  1.99e4  2.81e4  2.74e4      （24/24 条链全部越鞍，体积跨 11.1×，τ 极差 1.45）</pre>
<p>τ 还是几乎不动，这次是实测而不是判据的错。<b>为什么不是 ∝1/体积</b>（大盒子里起核位点多 11 倍）我没有答案，写进 OPEN ITEMS。搬得动的是指前因子；<b>搬不动的是熵修正</b>：L≥7 没有枚举，只剩 T=0 闭式，它在 β=1.5 给 ΔΩ=7.60 而枚举给 4.958——<b>35 % 的势垒差被指数放大成 92 倍的寿命差</b>（闭式预报 2.4×10⁶ vs 实测 2.6×10⁴）。这就是页面在 L&gt;6 那一档明写"没有裁判"的理由：不是懒得算，是模型误差在这个尺度上开始吃命。</p>
<h2>ΔΩ 几乎不随温度动，βΔΩ 动 4 个数量级</h2>
<p>h=−1.4、L=6，把 β 从 2000 扫到 1.2：ΔΩ 只从 7.598 掉到 4.277（临界核一直是 a*=3），但 βΔΩ 从 15196 掉到 5.1。<b>速率由 βΔΩ 决定，所以"势垒随温度塌缩"这个说法在数字上几乎没内容</b>——真正塌的是指数上那个乘积。驱动力 F(全+)−F(全−)=12.80 在这段温区里一点不动，因为两端都是唯一态（ln g=0），熵修正恰好抵消。一份 g(E₀,M) 就换掉了整条温度轴，这是第 5 章重加权在这一章的用法。</p>
<h2>指前因子：一个常数，26 次尝试</h2>
<p>从全 + 起步跑 Metropolis，记下第一次 M≤0 的尝试数 τ（首通时间）。三个未截尾点（β=1.2、1.5 配 h=−1.4，β=2 配 h=−2.5，τ 从 680 跨到 3.5×10⁴）给</p>
<pre>A = ln τ − βΔΩ = 3.27 ± 0.26 nats   ⇒   指前 e^3.27 ≈ 26 次单翻转尝试</pre>
<p>散布 0.26 nats（因子 1.3）盖住了两个数量级的 τ。<b>这就是"势垒预报速率"的准确含义：它预报斜率，指前因子要另外给。</b>26 次尝试除以盒内 16 个格点约每人 1.6 次——为什么不是 1、为什么跨两个数量级几乎不变，我没有解析答案（见 OPEN ITEMS）。再往外是截尾点，它们反而是更好的检验：β=1.8/h=−1.2 预报 τ=3.9×10⁶ 对窗口 4×10⁵ ⇒ 20 条链只该成核 1.9 条，实测 1；β=2.4/h=−1.4 预报 0.2 条，实测 0；β=3/h=−1.4 预报 4.2×10⁹ ⇒ 0。<b>六个点上二项分布的 z 全部 ≤ 0.75</b>：山顶高低的用处不在给出速率，而在给出"这组参数下要不要指望采样收敛"。</p>
<h2>链条失守时，误差是 2295 个 σ</h2>
<table class="nums"><thead><tr><th>β, h</th><th>βΔΩ</th><th>⟨M⟩ 精确（枚举）</th><th>⟨M⟩ 采样（4×10⁵ 步）</th><th>偏差</th></tr></thead><tbody>
<tr><td>1.2, −1.4</td><td>5.1</td><td>−15.68 ± 0.86</td><td>−15.67</td><td>0.0σ</td></tr>
<tr><td>2.0, −1.4</td><td>11.2</td><td>−15.97 ± 0.25</td><td>+16.00</td><td><b>130σ</b></td></tr>
<tr><td>3.0, −1.4</td><td>18.8</td><td>−16.00 ± 0.06</td><td>+16.00</td><td><b>533σ</b></td></tr>
</tbody></table>
<p>⟨E₀⟩ 那一列更难看：β=2 时精确 −8.00±0.01、采样 −40.00，差 <b>2295σ</b>，接受率 0.000。<b>这三行的对错不由步数决定，由 βΔΩ 与窗口之比决定</b>：4×10⁵ 步在 βΔΩ=5.1 够，在 11.2 差两个数量级，在 18.8 差四个数量级——把它当"再跑久一点"的问题是错的。与<a href="chapter-06.html">第 6 章</a>的对照很直白：那一章的势垒是平均场闭式给的、只能用双峰直方图看一眼；这一章的势垒逐档枚举出来了，于是"链条失守"能量化成 σ 而不是印象。</p>
<h2>本章的五本账</h2>
<ul>
<li>ΔW=4J(a+b)−2|h|ab 逐矩形精确；临界核是鞍点；格点方形核 vs CNT 圆盘 = 8/π。</li>
<li>17 档基态 = 离散等周闭式 4J⌈2√a⌉；T→0 山顶命中 max_a[4J⌈2√a⌉−2|h|a] 到 2×10⁻⁴。</li>
<li>盒内共存场 |h_coex|=4J/(L−2)：L=4/5/6 上枚举给两端自由能精确简并（驱动力 0.0000）。</li>
<li>指前因子 A=3.27±0.26 nats；六个 (β,h) 点的成核链数对上 1−e^{−窗口/τ}（|z|≤0.75）。</li>
<li>βΔΩ=11.2 与 18.8 两处采样 vs 枚举系综差 130σ / 533σ，接受率 0.000。</li>
</ul>
<p>接 <a href="../AIMD/index.html">AIMD Lab</a>：那里的临界核是从轨迹里事后找出来的、势垒要靠伞形采样才要得；接 <a href="../CFD/index.html">CFD Lab</a>：连续介质在格点尺度失效，两边是同一个失效。<a href="chapter-05.html">第 5 章</a>的 ln g(E) 在这一章用了两次——一次给剖面，一次给"一份表换一整条温度轴"。</p>`,
  sim(cfg, api) {
    let L = Math.round(cfg.L) || 6, beta = cfg.beta || 1.5, h = cfg.h || -1.4;
    let nstep = Math.round(cfg.nstep) || 600, ref = Math.round(cfg.ref) || 1, mode = Math.round(cfg.mode) || 0;
    let dos = null, box = null, rng = null, pf = null, chCache = null, chKey = '';
    let t0 = 0, taus = [], lnPts = [], visits = new Map(), nv = 0, reloads = 0, neg = false;
    const NN = () => (L - 2) * (L - 2);
    function mkBox() { box = new MC.nucBox(L, h, 1); rng = MC.rng(20260923 + 977 * reloads); t0 = 0; }
    function rebuild() {
      L = Math.min(9, Math.max(4, L));
      dos = MC.nucDos(L, 1);
      visits = new Map(); nv = 0; taus = []; lnPts = []; reloads = 0; chKey = ''; neg = false;
      mkBox(); recount();
    }
    function recount() { pf = dos ? MC.nucProfile(dos, beta, h, 1) : null; }
    /* 势垒与核尺寸：有枚举走枚举；没有就退回 T=0 闭式，并承认这里没有裁判 */
    function bar() {
      const iso = MC.nucIsoPeak(NN(), h, 1);
      if (pf) return { src: '枚举剖面', dO: pf.bUp, a: pf.a, drive: pf.drive, iso: iso.best, tie: iso.tie };
      return { src: '等周闭式 T=0', dO: iso.best, a: iso.tie[0], drive: 2 * (-h) * NN() - MC.nucIso(NN(), 1), iso: iso.best, tie: iso.tie };
    }
    rebuild();
    function set(k, v) {
      if (k === 'L') { L = Math.round(v); rebuild(); }
      else if (k === 'beta') { beta = v; recount(); chKey = ''; }
      else if (k === 'h') { h = v; recount(); mkBox(); }
      else if (k === 'nstep') nstep = Math.round(v);
      else if (k === 'ref') ref = Math.round(v);
      else if (k === 'mode') mode = Math.round(v);
    }
    function step() {
      for (let q = 0; q < nstep; q++) {
        box.step(beta, rng); t0++; nv++;
        visits.set(box.M, (visits.get(box.M) || 0) + 1);
        if (box.M <= 0 !== neg) {                            /* 穿 M=0：两种模式都记账，只有装填模式重装 */
          neg = box.M <= 0;
          if (neg) {
            taus.push(t0); lnPts.push([beta * bar().dO, Math.log(t0)]); t0 = 0;
            if (taus.length > 400) taus.shift();
            if (lnPts.length > 400) lnPts.shift();
            if (mode === 1) { reloads++; mkBox(); }
          }
        }
      }
    }
    function med() { if (!taus.length) return 0; const s = taus.slice().sort((x, y) => x - y); return s[s.length >> 1]; }
    function exactM() {
      if (!pf) return null;
      let Z = 0, S = 0, S2 = 0, mx = -1e30;
      for (const l of pf.Ln) if (l > mx) mx = l;
      pf.ms.forEach((m, i) => { const v = Math.exp(pf.Ln[i] - mx); Z += v; S += v * m; S2 += v * m * m; });
      const e = S / Z; return { m: e, s: Math.sqrt(Math.max(0, S2 / Z - e * e)) };
    }
    function chainM() {
      if (!nv) return null;
      let s = 0; for (const [m, c] of visits.entries()) s += m * c;
      return s / nv;
    }
    function metrics() {
      const b = bar(), tau = Math.exp(3.27 + beta * b.dO), md = med(), ex = exactM(), cm = chainM();
      const m1 = '山顶 ΔΩ=' + b.dO.toFixed(3) + '（' + b.src + '）vs 等周闭式 ' + b.iso.toFixed(3) + ' ⇒ 差 ' + (100 * Math.abs(b.dO / b.iso - 1)).toFixed(2) + ' % · 连续式 8J²/|h|=' + (8 / -h).toFixed(2) + '、πJ²/|h|=' + (Math.PI / -h).toFixed(2) + ' ⇒ 格点/方形核 ' + (b.dO / (8 / -h)).toFixed(2);
      const m2 = '临界核 a*=' + b.a + '（√a*=' + Math.sqrt(Math.max(0, b.a)).toFixed(2) + '）· 连续式 s*=2J/|h|=' + (2 / -h).toFixed(2) + ' · 闭式 argmax 并列 a∈{' + b.tie.join(',') + '}（格点上核尺寸不唯一）';
      const m3 = 'βΔΩ=' + (beta * b.dO).toFixed(1) + ' ⇒ τ 预报 ' + tau.toExponential(1) + ' 次尝试；观测中位 ' + (md ? md.toExponential(2) : '还没成核') + '（成核 ' + taus.length + ' 次 · ' + (mode ? '装填 ' + reloads + ' 回' : '连续链，不回头') + ' · 接受率 ' + box.rate.toFixed(3) + '）';
      const m4 = '驱动力 F(全+)−F(全−)=' + b.drive.toFixed(2) + (b.drive > 0 ? ' ⇒ − 相胜出' : ' ⇒ + 相才是稳定相（别谈成核）') + ' · h_coex(L=' + L + ')=' + (-MC.nucHcoex(L, 1)).toFixed(3) + ' vs h=' + h.toFixed(2) + ' · ⟨M⟩ ' + (ex ? '精确 ' + ex.m.toFixed(2) + '±' + ex.s.toFixed(2) + (cm === null ? ' vs 采样 等起步…' : ' vs 采样 ' + cm.toFixed(2) + '（' + ((cm - ex.m) / Math.max(1e-9, ex.s)).toFixed(0) + 'σ）') : '无枚举 ⇒ 无裁判');
      return [m1, m2, m3, m4];
    }
    function boxPanel(ctx, x0, y0, w, hgt) {
      const cs = Math.min((w - 16) / L, (hgt - 52) / L), ox = x0 + (w - cs * L) / 2, oy = y0 + 22, b = bar();
      ctx.strokeStyle = MC.colors.axis; ctx.strokeRect(x0 + .5, y0 + .5, w - 1, hgt - 1);
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textBaseline = 'top';
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.fillText('L=' + L + ' · 边界钉死 +', x0 + 5, y0 + 5);
      ctx.textAlign = 'right'; ctx.fillText('M=' + box.M + ' / ' + NN(), x0 + w - 5, y0 + 5);
      for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
        const ring = i === 0 || j === 0 || i === L - 1 || j === L - 1, s = ring ? 1 : box.st[j * L + i];
        ctx.fillStyle = ring ? '#16233a' : s > 0 ? '#1d5f7a' : '#c8703c';
        ctx.fillRect(ox + i * cs + 1, oy + j * cs + 1, cs - 2, cs - 2);
        if (ring) { ctx.fillStyle = '#4d6a8f'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.fillText('+', ox + i * cs + cs / 2, oy + j * cs + cs / 2); }
      }
      const side = Math.max(1, Math.ceil(Math.sqrt(Math.max(1, b.a))));      /* T=0 预报的核尺度当标尺 */
      ctx.strokeStyle = MC.colors.amber; ctx.setLineDash([3, 3]); ctx.lineWidth = 1.5;
      ctx.strokeRect(ox + 2.5, oy + 2.5, side * cs - 3, side * cs - 3); ctx.setLineDash([]); ctx.lineWidth = 1;
      ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.font = '10px ui-monospace, Consolas, monospace';
      ctx.fillStyle = MC.colors.amber; ctx.fillText('√a*=' + side + '（T=0 核）', x0 + 5, oy + cs * L + 5);
      ctx.fillStyle = MC.colors.pink; ctx.fillText('最大液滴 a=' + box.droplet().a + '（a*=' + b.a + '）', x0 + 5, oy + cs * L + 19);
    }
    function draw(ctx, W, H) {
      const n = NN(), b = bar(), T = 1 / beta;
      const xs = [], ys = [];
      if (pf) for (let i = 0; i < pf.ms.length; i++) { xs.push(pf.ms[i]); ys.push((pf.Ln[pf.i0] - pf.Ln[i]) * T); }
      else for (let m = -n; m <= n; m += 2) { const a = (n - m) / 2; xs.push(m); ys.push(MC.nucIso(a, 1) - 2 * (-h) * a); }
      const pad = { l: 236, t: 22, r: 320, b: 46 };
      ctx.fillStyle = MC.colors.bg; ctx.fillRect(0, 0, W, H);
      const S = MC.plot(ctx, W, H, pad, [{ x: xs, y: ys, color: '#55d9ef', w: 2, label: b.src }], { xlabel: 'M（全+ = +' + n + ' 在右端 · 全− 在左端）' });
      const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
      ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textBaseline = 'top';
      /* 叠加一条参照：等周闭式的阶梯平台 / 两根连续介质公式的水平线 */
      if (ref === 1) {
        const cx = [], cy = [];
        for (let m = -n; m <= n; m += 2) { const a = (n - m) / 2; cx.push(m); cy.push(MC.nucIso(a, 1) - 2 * (-h) * a); }
        ctx.strokeStyle = MC.colors.amber; ctx.setLineDash([4, 3]); ctx.lineWidth = 1.5; ctx.beginPath();
        cx.forEach((m, i) => { const px = S.X(m), py = S.Y(cy[i]); i ? ctx.lineTo(px, py) : ctx.moveTo(px, py); });
        ctx.stroke(); ctx.setLineDash([]); ctx.lineWidth = 1;
        ctx.fillStyle = MC.colors.amber; ctx.textAlign = 'left'; ctx.fillText('等周闭式（T=0，无熵 ⇒ 阶梯）', pad.l + 4, pad.t + 30);
      }
      const hlines = [[8 / -h, '#ef7d7d', '8J²/|h|=' + (8 / -h).toFixed(2)], [Math.PI / -h, '#ac93ff', 'πJ²/|h|=' + (Math.PI / -h).toFixed(2)]];
      hlines.forEach(([v, c, t], i) => {
        const on = ref === 2 + i;
        if (v > S.y1 || v < S.y0) { if (on) { ctx.fillStyle = MC.colors.red; ctx.textAlign = 'left'; ctx.fillText(t + ' 出界', pad.l + 4, pad.t + 30); } return; }
        ctx.strokeStyle = c; ctx.globalAlpha = on ? 1 : .4; ctx.setLineDash(on ? [] : [2, 4]); ctx.lineWidth = on ? 2 : 1;
        ctx.beginPath(); ctx.moveTo(pad.l, S.Y(v)); ctx.lineTo(pad.l + iw, S.Y(v)); ctx.stroke();
        ctx.setLineDash([]); ctx.globalAlpha = 1; ctx.lineWidth = 1;
        ctx.fillStyle = c; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillText(t, pad.l + iw - 3, S.Y(v) - 1);
        ctx.textBaseline = 'top';
      });
      const Ms = n - 2 * b.a;                                                /* 山顶所在的 M */
      ctx.fillStyle = MC.colors.amber; ctx.beginPath(); ctx.arc(S.X(Ms), S.Y(b.dO), 4, 0, 7); ctx.fill();
      ctx.textAlign = 'left'; ctx.fillText('山顶 a*=' + b.a + '、ΔΩ=' + b.dO.toFixed(2), pad.l + 4, S.Y(b.dO) - 14);
      ctx.fillStyle = MC.colors.green; ctx.textAlign = 'right'; ctx.fillText('右端 −驱动力=' + (-b.drive).toFixed(2), pad.l + iw - 3, S.Y(-b.drive) + 3);
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.fillText('亚稳（全+）=0', pad.l + 3, S.Y(0) + 2);
      /* 链条待过的 M：贴底的灰柱，与曲线分开 */
      let vmax = 1; for (const c of visits.values()) if (c > vmax) vmax = c;
      const base = pad.t + ih;
      ctx.fillStyle = 'rgba(158,176,206,.45)';
      for (const [m, c] of visits.entries()) {
        if (m < -n || m > n) continue;
        const hh = (c / vmax) * ih * .26;
        ctx.fillRect(S.X(m) - 3, base - hh, 6, hh);
      }
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText('链条驻留直方图（跨装填累计 ' + nv + ' 步）', pad.l + iw / 2, base + 3);
      ctx.strokeStyle = '#ffffff'; ctx.globalAlpha = .55; ctx.beginPath();
      ctx.moveTo(S.X(box.M), pad.t); ctx.lineTo(S.X(box.M), base); ctx.stroke(); ctx.globalAlpha = 1;
      boxPanel(ctx, 6, 6, 222, H - 20);
      /* --- 读数条 --- */
      const rows = [
        ['山顶 ΔΩ', Math.min(100, b.dO * 8), b.dO.toFixed(2), '#55d9ef', b.src],
        ['βΔΩ（指数）', Math.min(100, beta * b.dO * 3), (beta * b.dO).toFixed(1), '#e0b25a', 'τ=' + Math.exp(3.27 + beta * b.dO).toExponential(1)],
        ['驱动力 ΔF', Math.min(100, Math.abs(b.drive) * 5), b.drive.toFixed(2), b.drive > 0 ? '#79d7a3' : '#ef7d7d', b.drive > 0 ? '− 相胜' : '+ 相才稳'],
        ['成核次数', Math.min(100, taus.length * 3), String(taus.length), '#ac93ff', '中位 ' + (med() ? med().toExponential(1) : '—')],
        ['接受率', 100 * box.rate, box.rate.toFixed(3), '#f08fb0', box.att + ' 试']
      ];
      const x1 = W - 306, w1 = 300;
      ctx.strokeStyle = MC.colors.axis; ctx.strokeRect(x1, pad.t, w1, rows.length * 27 + 8);
      rows.forEach((r, i) => {
        const yy = pad.t + 18 + i * 27;
        ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic'; ctx.font = '11px ui-monospace, Consolas, monospace';
        ctx.fillText(r[0], x1 + 6, yy);
        ctx.fillStyle = r[3]; ctx.fillRect(x1 + 112, yy - 9, Math.max(2, Math.min(w1 - 226, r[1] * (w1 - 226) / 100)), 12);
        ctx.fillStyle = MC.colors.text; ctx.textAlign = 'right'; ctx.fillText(r[2] + ' ' + r[4], x1 + w1 - 6, yy);
      });
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'alphabetic';
      ctx.fillText(dos ? '裁判：内部 ' + n + ' 个自旋全枚举（' + dos.g.size + ' 个 (E₀,M) 档）⇒ 剖面与系综都可对照' : '裁判缺席：2^' + n + ' 个态 ⇒ 不枚举，只剩 T=0 闭式（那是模型，不是裁判）', 6, H - 5);
    }
    function chart(ctx, W, H) {
      const n = NN(), b = bar(), key = L + '|' + beta + '|' + (dos ? 1 : 0);
      if (chKey !== key) {                                             /* 33 次重加权：算一次存着，别每帧重算 */
        const hs = [], is = [], sq = [], di = [], okx = [], oky = [];
        for (let hh = 1.0; hh <= 2.6; hh += 0.05) {
          hs.push(hh); sq.push(8 / hh); di.push(Math.PI / hh); is.push(MC.nucIsoPeak(n, -hh, 1).best);
          if (dos) { const v = MC.nucProfile(dos, beta, -hh, 1).bUp; if (isFinite(v)) { okx.push(hh); oky.push(v); } }
        }
        chCache = { hs, is, sq, di, okx, oky }; chKey = key;
      }
      const { hs, is, sq, di, okx, oky } = chCache;
      const pad = { l: 40, t: 8, r: 476, b: 22 };
      const ser = [{ x: hs, y: is, color: '#e0b25a', w: 1.5, label: '等周闭式' },
      { x: hs, y: sq, color: '#ef7d7d', w: 1.5, dash: [4, 3], label: '8J²/|h|' },
      { x: hs, y: di, color: '#ac93ff', w: 1.5, dash: [2, 3], label: 'πJ²/|h|' }];
      if (okx.length > 1) ser.push({ x: okx, y: oky, color: '#55d9ef', w: 2.5, label: '枚举剖面 β=' + beta });
      const S = MC.plot(ctx, W, H, pad, ser, { x0: 1.0, x1: 2.6, xlabel: '|h| ⇒ ΔΩ 的四条来源' });
      const hc = MC.nucHcoex(L, 1);
      ctx.strokeStyle = '#f08fb0'; ctx.setLineDash([3, 2]); ctx.beginPath();
      ctx.moveTo(S.X(hc), pad.t); ctx.lineTo(S.X(hc), H - pad.b); ctx.stroke(); ctx.setLineDash([]);
      ctx.fillStyle = '#f08fb0'; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('h_coex=' + hc.toFixed(2) + '：往左没有 − 相', S.X(hc) + 3, pad.t + 2);
      ctx.fillStyle = MC.colors.text;
      ctx.fillText(dos ? '枚举与闭式在 T→0 重合（当前 β=' + beta + ' 处熵修正 ' + (100 * Math.abs(b.dO / b.iso - 1)).toFixed(2) + ' %）' : 'L=' + L + '：没有枚举 ⇒ 青线缺席，只有模型', pad.l + 4, H - pad.b - 13);
      /* 右：ln τ vs βΔΩ 的散点与单位斜率直线 */
      const p2 = { l: W - 436, t: 8, r: 14, b: 22, keep: true };
      const xmax = Math.max(6, ...lnPts.map(p => p[0]), beta * b.dO + 1);
      const ser2 = [{ x: [0, xmax], y: [3.27, 3.27 + xmax], color: '#9eb0ce', w: 1, dash: [5, 4], label: 'lnτ=3.27+βΔΩ' }];
      if (lnPts.length > 1) ser2.push({ x: lnPts.map(p => p[0]), y: lnPts.map(p => p[1]), color: '#55d9ef', w: 1.5, label: '本页攒的首通时间' });
      const S2 = MC.plot(ctx, W, H, p2, ser2, { x0: 0, x1: xmax, xlabel: 'βΔΩ（直线斜率 1 · 截距 3.27 ⇒ 指前 26 次）' });
      MC.dots(ctx, S2.X, S2.Y, lnPts.map(p => [p[0], p[1]]), '#e0b25a', 2.6);
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText(lnPts.length ? lnPts.length + ' 次成核 · 均值 lnτ−βΔΩ=' + (lnPts.reduce((a, p) => a + p[1] - p[0], 0) / lnPts.length).toFixed(2) : '等第一次成核…', p2.l + 4, p2.t + 2);
    }
    return { set, step, draw, chart, metrics, reset: rebuild };
  }
});
/* formats 只拿到自己的值，跨滑块读数要问 DOM（无头桩里 document 返回 null ⇒ 退到默认值） */
function slv8(id, d) { const e = typeof document !== 'undefined' && document.getElementById ? document.getElementById(id) : null; return e && e.value !== undefined ? +e.value : d; }
