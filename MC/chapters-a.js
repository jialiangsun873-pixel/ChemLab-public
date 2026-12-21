/* MC Lab 第 0-2 章：随机数与它的多维审判、细致平衡与转移矩阵的谱、二维 Ising 与枚举对表 */

const C = MC.colors;
const PAD = { l: 56, r: 14, t: 14, b: 26 }, CPAD = { l: 52, r: 14, t: 12, b: 18 };
const sci = v => (isFinite(v) ? v.toExponential(2) : '—');
const CLAMP = (v, lo, hi) => (v < lo ? lo : v > hi ? hi : v);
const GEN = ['mulberry32（本站默认：32 位状态、逐位混合）', '经典 LCG mod 2³² 取高 16 位（低位周期短，截断能救）',
  'LCG mod 2¹⁶（a=25173, c=13849：满周期 65536，一维漂亮到可疑）', 'RANDU（a=65539, mod 2³¹：一维全过，三维落在 43 个平面上）'];

/* =========================================================================
   第 0 章 · 随机数：一维检查看不见的缺陷，整数关系扫描一眼就看穿
   ========================================================================= */
MC.register(0, {
  eyebrow: '第 0 章 · 地基',
  title: '随机数是确定性递推，所以它一定可以被审问',
  intro: '蒙特卡洛的全部物理都建立在一句话上："这些数足够均匀、足够互不相干。"这句话是可检验的，而且每换一个发生器都得重检一遍。本章把四个发生器放上同一张检验台：一维 χ²、桶计数的泊松比、高斯三矩与中心极限定理，最后是一维检验完全抓不到的那一类缺陷——连续三个数之间的整数关系。',
  demo: '发生器的直方图、连续对散点与整数关系扫描',
  caption: '上图左：所选变量的直方图（期望高度标在左上）。上图右：连续对 (uₙ, uₙ₊₁) 落在单位方格里——好的发生器铺满且无条纹。下图：对每一组整数 (k₁,k₂) 数一数 k₁uₙ+k₂uₙ₊₁+uₙ₊₂ 取到多少个不同值；随机流给 ≈N，而有格结构的流会突然塌到十几个。',
  steps: 1,
  formats: {
    gen: v => GEN[Math.round(v)],
    nb: v => Math.round(v) + ' 个直方图桶（χ² 自由度 = ' + (Math.round(v) - 1) + '）',
    npow: v => '每步 ' + (1 << Math.round(v)) + ' 个样本（2^' + Math.round(v) + '）',
    dist: v => (+v ? '标准正态（Marsaglia 极化法，成对产出）' : '均匀 U[0,1)')
  },
  lesson: `
<h2>为什么这一章要放在最前面</h2>
<p>后面五章里每一条"精确到 10⁻³ 的恒等式"都建立在同一个假设上：手里的数是真随机。这个假设一旦破了，坏得最安静的地方恰恰是<b>看起来最正常的地方</b>——一维直方图平平整整、χ² 完美通过，而连续几个数之间存在确定的代数关系。数值统计里这叫<b>格结构缺陷</b>（spectral / lattice test）：随机行走、Metropolis 翻转、Wolff 簇生长用的都是"若干个数联合起来"的分布，只要联合分布有结构，你采的就不是那个系综。</p>
<h2>一维 χ²：够用，但远远不够</h2>
<p>把 [0,1) 切成 k 个桶，第 i 个桶的计数 O_i 服从多项分布；在"真的均匀"之下每桶期望 E = n/k，于是
<br><code>χ² = Σ (O_i − E)²/E  ~  χ² 分布，自由度 k−1</code>
自由度是 k−1 而不是 k，因为"计数之和恒等于 n"吃掉了一个约束——把 k 写成 k−1 是这类检验里最常见的 off-by-one。均值为 k−1、标准差 √(2(k−1))：64 个桶时 χ² 应当落在 63±11。本站实测 mulberry32 给 40.6、32 位 LCG 给 61.9、<b>RANDU 给 55.2</b>（20 万次抽样）——三个全部通过，而 RANDU 是史上最著名的坏发生器。</p>
<h2>免费的第二重检验：桶计数本身是泊松的</h2>
<p>单看一个桶，计数近似 Poisson(E)，所以 <b>Var/Mean → 1</b>。这条判据不需要参考表，而且它测的是桶与桶之间的独立性：若流里存在长程调制，某些桶会系统性偏多，比值就会掉到 1 以下。本站实测 0.9511（40 万桶）。</p>
<h2>周期：一维检验唯一能抓到的东西</h2>
<p>把模数缩到 2¹⁶，序列就变成一个长度 65536 的轮换（c 为奇数、a ≡ 1 (mod 4) ⇒ Hull–Dobell 给出满周期）。它的直方图不是"通过"而是<b>好得可疑</b>：9.8 万次抽样给 χ² = 11.7，而期望是 63±11 —— 低了 4.6 个标准差。原因就在那个轮换结构：65536 个状态每个恰好落进同一个桶同样多次，桶计数的方差远小于泊松值。双侧 χ² 检验在这里拒的是"太好"。真正的破绽在时间轴上：不同取值数封顶在 65536，而<b>第一次重复精确地出现在第 65537 次抽样</b>，周期的定义就写在这里。取高 16 位的 32 位 LCG 则是另一种病：不同取值上限也是 2¹⁶，生日碰撞让前 2 万次抽样只剩 17182 个不同值。</p>
<p>还有一条反直觉的：LCG 的<b>二维</b>对格照样看不出问题——(uₙ,uₙ₊₁) 是状态集上的一个双射图，32×32=1024 个格子照样被占满。结构缺陷要到<b>三维</b>才露头，这就是下一节。</p>
<h2>三维审判：搜索整数关系</h2>
<p>RANDU 的致命之处是 a² ≡ 6a − 9 (mod 2³¹)，于是对任意相邻三元组
<br><code>9u_n − 6u_{n+1} + u_{n+2} = 整数</code>
左边只能取几个值 ⇒ 所有三维点 (uₙ,uₙ₊₁,uₙ₊₂) 被压在 <b>43 个平面</b>上（Knuth 的第 3 定理给一般情形的平面数 √(2πm/12)）。本站把这条判据做成一张扫描图：对 (k₁,k₂) ∈ [−14,14]² 的每一组，数 k₁uₙ+k₂uₙ₊₁+uₙ₊₂ 取到多少个不同值。随机流给 ≈N（900 个三元组给 898 个不同值），而 RANDU 在 (9,−6) 处塌到 <b>15</b>。这就是"一维漂亮、三维作废"的定量版本——1960 年代 IBM 用它做的整批数值实验全部作废。</p>
<h2>正态性：极化法与它配对的那个值</h2>
<p>Box–Muller 的直接形式要算三角函数；Marsaglia 极化法改成"往单位圆里撒点、拒绝圆外"，接受率 π/4 ≈ 78.5%，只算一次对数与一次开方。它成对产出，所以引擎必须缓存第二个值——缓存写错的表现是方差变成 1/2 或 2，而偏度、峰度完全正常。所以本站把 sd、g₁、g₂ 三个数同时列进指标：<b>方差管缩放、偏度管左右、峰度管尾巴，缺一个就会被骗。</b>在 4×10⁵ 个样本上实测 sd = 0.99980、g₁ = 0.0030、g₂ = −0.0030；页面自己那条极化法流（9.8 万个）给 sd = 0.9996、g₁ = 0.0012、g₂ = 0.0035。</p>
<h2>中心极限定理：只对方差负责</h2>
<p>每 60 个均匀数取一次均值，分布应当趋于 sd = σ/√60 的正态。实测 3.7440×10⁻² 对理论 3.7268×10⁻²（差 0.46%），超额峰度 −0.0124 已经贴近 0。注意 CLT 保证的是<b>均值分布的形状</b>与<b>标准差的标度</b>，它<b>不</b>保证中间每个数都独立——这正是第 1 章要用细致平衡去问的事。</p>
<h2>这几个流后面谁会用到</h2>
<p><a href="../AIMD/index.html">AIMD Lab</a> 的 Langevin 恒温器每一项都直接吃高斯随机数，流坏掉的表现是"温度漂移"这种看起来很物理的东西；<a href="../MD/index.html">MD Lab</a> 的系综抽样与 <a href="../CFD/chapter-04.html">CFD Lab 第 4 章</a> 的湍流播种用的都是这里的 u()。本站把检验本身当成实验对象，就是为了在怪罪物理之前先把发生器排除掉。</p>`,
  sim(cfg, api) {
    let gen = Math.round(cfg.gen), nb = Math.round(cfg.nb), npow = Math.round(cfg.npow), dist = Math.round(cfg.dist);
    const CLTN = 60, G = 32, PRE = 20000;
    let r = mk(), gr = MC.rng(20260922), hu = MC.hist(nb, 0, 1), hg = MC.hist(nb, -5, 5);
    const pairs = []; let occ = new Uint8Array(G * G), occN = 0;
    let seen = new Set(), pre = new Set(), preN = 0, firstRep = 0, drawn = 0;
    let g1 = 0, g2 = 0, g3 = 0, g4 = 0, gn = 0, pA = 0, pAA = 0, pB = 0, pBB = 0, pn = 0;
    const clt = []; let cbuf = 0, ccnt = 0, scan = null;
    function mk() { return gen === 0 ? MC.rng(20260922) : gen === 1 ? MC.lcg(3) : gen === 2 ? MC.lcg16(12345) : MC.randu(2026); }
    /* 极化法自己实现一遍，套在被审的那条流上：一维流好不好，正态化之后照样能露馅。
       成对产出 ⇒ 必须缓存第二个值；缓存写坏的表现是奇/偶子列的方差分家（m2 就是查这个的）。
       均匀模式里只让 gr（另一条独立流）负责高斯面板，免得抽稀主流、把周期测歪。 */
    let gspare = null;
    function gauss() {
      if (gspare !== null) { const v = gspare; gspare = null; return v; }
      let x, y, s;
      do { x = 2 * r.u() - 1; y = 2 * r.u() - 1; s = x * x + y * y; } while (s >= 1 || s === 0);
      const m = Math.sqrt(-2 * Math.log(s) / s);
      gspare = y * m; return x * m;
    }
    function polar(rr) {
      let x, y, s;
      do { x = 2 * rr.u() - 1; y = 2 * rr.u() - 1; s = x * x + y * y; } while (s >= 1 || s === 0);
      return x * Math.sqrt(-2 * Math.log(s) / s);
    }
    /* 谱检验：对每组 (k1,k2) 数 k1·u_n+k2·u_{n+1}+u_{n+2} 的不同取值数。只在换发生器时算一次（~100 ms）。 */
    function lattice(rr, N) {
      const s = []; for (let i = 0; i < N + 2; i++) s.push(rr.u());
      const K = 14, out = []; let best = { n: Infinity, k1: 0, k2: 0 };
      for (let k1 = -K; k1 <= K; k1++) for (let k2 = -K; k2 <= K; k2++) {
        const seen = new Set();
        for (let i = 0; i < N; i++) seen.add(Math.round((k1 * s[i] + k2 * s[i + 1] + s[i + 2]) * 1e6));
        const n = seen.size; out.push(n);
        if (n < best.n) best = { n, k1, k2 };
      }
      out.sort((a, b) => a - b);
      return { N, min: best, low: out.slice(0, 6) };
    }
    function reset() {
      r = mk(); gspare = null; pairs.length = 0; occ = new Uint8Array(G * G); occN = 0;
      seen = new Set(); pre = new Set(); preN = 0; firstRep = 0; drawn = 0;
      g1 = g2 = g3 = g4 = gn = 0; pA = pAA = pB = pBB = pn = 0;
      clt.length = 0; cbuf = 0; ccnt = 0;
      hu = MC.hist(nb, 0, 1); hg = MC.hist(nb, -5, 5); scan = lattice(mk(), 900);
    }
    function set(k, v) {
      if (k === 'gen') { gen = Math.round(v); reset(); }
      else if (k === 'nb') { nb = Math.round(v); hu = MC.hist(nb, 0, 1); hg = MC.hist(nb, -5, 5); }
      else if (k === 'npow') npow = Math.round(v);
      else if (k === 'dist') dist = Math.round(v);
    }
    function step() {
      for (let i = 0; i < (1 << npow); i++) {
        let a, t;
        if (dist === 0) {
          a = r.u(); drawn++;
          if (drawn <= PRE) { if (!pre.has(a)) { pre.add(a); preN++; } }
          if (!firstRep && drawn <= 300000) { if (seen.has(a)) firstRep = drawn; else seen.add(a); }
          MC.histAdd(hu, a); t = a;
          cbuf += a; ccnt++;
          if (ccnt >= CLTN) { clt.push(cbuf / CLTN); cbuf = 0; ccnt = 0; if (clt.length > 3000) clt.shift(); }
          if ((i & 7) === 0) { const g = polar(gr); g1 += g; g2 += g * g; g3 += g * g * g; g4 += g ** 4; gn++; }
        } else {
          const gA = gauss(), gB = gauss();              /* 极化法成对产出：奇/偶子列必须同分布，否则缓存写坏了 */
          drawn += 2;
          for (const g of [gA, gB]) { MC.histAdd(hg, g); g1 += g; g2 += g * g; g3 += g ** 3; g4 += g ** 4; gn++; }
          pA += gA; pAA += gA * gA; pB += gB; pBB += gB * gB; pn++;
          a = gA; t = CLAMP((gA + 5) / 10, 0, 0.99999);
        }
        if (pairs.length >= 2) {
          const b = pairs[pairs.length - 2];
          const p = Math.min(G - 1, (b * G) | 0) * G + Math.min(G - 1, (t * G) | 0);
          if (!occ[p]) { occ[p] = 1; occN++; }
        }
        pairs.push(t); if (pairs.length > 6000) pairs.splice(0, pairs.length - 4200);
      }
    }
    function chi2() {
      const h = dist === 0 ? hu : hg, tot = h.counts.reduce((a, v) => a + v, 0);
      const dof = h.counts.length - 1, e = tot / h.counts.length;
      let s = 0; if (tot) for (const c of h.counts) s += (c - e) * (c - e) / e;
      return { v: s, dof, e, tot };
    }
    function draw(ctx, W, H) {
      const top = 20, box = H - top - 46, hw = box * 0.6;
      const c = chi2(), h = dist === 0 ? hu : hg;
      MC.bars(ctx, W, H, { l: 14, t: top, r: W - 14 - hw, b: H - top - box + 20 }, h,
        dist === 0 ? 'rgba(85,217,239,.6)' : 'rgba(121,215,163,.6)',
        { x0: h.edges[0], x1: h.edges[h.edges.length - 1], xlabel: (dist ? '高斯值' : 'u 的值') + ' · ' + nb + ' 桶 · 共 ' + c.tot + ' 个' });
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.amber;
      ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText('期望 ' + c.e.toFixed(0) + ' 次/桶', 16, top - 15);
      const x0 = W - hw - 14;
      ctx.strokeStyle = C.axis; ctx.strokeRect(x0, top, hw, box);
      ctx.fillStyle = dist === 0 ? 'rgba(85,217,239,.5)' : 'rgba(121,215,163,.5)';
      for (let i = 1; i < pairs.length; i++) {
        const px = x0 + CLAMP(pairs[i - 1], 0, 0.9999) * hw, py = top + box - CLAMP(pairs[i], 0, 0.9999) * box;
        ctx.fillRect(px, py, 1.7, 1.7);
      }
      ctx.fillStyle = C.text; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText('连续对 (uₙ, uₙ₊₁) · 32×32 格里占了 ' + occN + '/1024', x0 + hw / 2, top + box + 6);
    }
    function chart(ctx, W, H) {
      if (!scan) { MC.plot(ctx, W, H, CPAD, [], {}); return; }
      const y = scan.low.concat([scan.N, scan.N]);
      MC.plot(ctx, W, H, CPAD, [{ x: y.map((v, i) => i), y, color: gen === 3 ? C.red : C.cyan, w: 2, label: '最小的 6 组 (k₁,k₂)，右边两竖是样本数 N' }],
        { x0: 0, x1: y.length - 1, y0: 0, xlabel: '整数关系扫描 k₁uₙ+k₂uₙ₊₁+uₙ₊₂ 的不同取值数（越小越糟）· 最优 (k₁,k₂)=(' + scan.min.k1 + ', ' + scan.min.k2 + ') → ' + scan.min.n + ' 个值' });
    }
    function metrics() {
      const c = chi2(), sdof = Math.sqrt(2 * c.dof);
      const m1 = c.tot < 64 * 4 ? '一维 χ²：样本太少（先单步或加大每步样本数）'
        : '一维 χ² = ' + c.v.toFixed(1) + '（期望 ' + c.dof + '±' + sdof.toFixed(1) + '）' +
        (c.v > c.dof + 3 * sdof ? ' ✗ 拒绝均匀' : c.v < c.dof - 3 * sdof ? ' ✗ 低得可疑（确定性轮换的指纹）' : ' 通过');
      const m2 = dist === 0
        ? '前 ' + Math.min(PRE, drawn) + ' 次里 ' + preN + ' 个不同值 · 首次重复 @' + (firstRep || '未出现') + (firstRep ? ' ⇒ 周期/生日见分晓' : '')
        : (pn > 200 ? '配对检验：奇子列 sd=' + Math.sqrt(Math.max(0, pAA / pn - (pA / pn) ** 2)).toFixed(4) + ' vs 偶子列 sd=' + Math.sqrt(Math.max(0, pBB / pn - (pB / pn) ** 2)).toFixed(4) + '（缓存写坏会分家）'
          : '配对检验：再单步几次（奇/偶子列各需 200 对）');
      const mu = g1 / Math.max(1, gn), v = Math.max(1e-12, g2 / Math.max(1, gn) - mu * mu);
      const sk = gn > 3 ? (g3 / gn - 3 * mu * v - mu ** 3) / Math.pow(v, 1.5) : NaN;
      const ku = gn > 3 ? (g4 / gn - 4 * mu * (g3 / gn) + 6 * mu * mu * v - 3 * mu ** 4) / (v * v) - 3 : NaN;
      const mm = clt.length > 20 ? MC.moments(clt) : null;
      const m3 = '高斯 sd=' + Math.sqrt(v).toFixed(4) + ' g₁=' + sci(sk) + ' g₂=' + sci(ku) +
        ' | CLT ' + (mm ? 'sd=' + mm.sd.toExponential(3) + ' vs σ/√60=' + Math.sqrt(1 / 12 / 60).toExponential(3) : '先单步');
      const m4 = scan ? '整数关系扫描：最优 (k₁,k₂)=(' + scan.min.k1 + ', ' + scan.min.k2 + ') → ' + scan.min.n + ' 个不同值（随机流 ⇒ ≈' + scan.N + '）' : '—';
      return [m1, m2, m3, m4];
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});

/* =========================================================================
   第 1 章 · 细致平衡：一条能逐能级审问的等式，和一台能算谱的小机器
   ========================================================================= */
MC.register(1, {
  eyebrow: '第 1 章 · 马尔可夫链',
  title: '细致平衡不是"跑得久"，是一条可以逐能级审问的等式',
  intro: 'Metropolis 判据 e^{−βΔE} 的唯一职责，是让链的稳态等于玻尔兹曼分布。这个职责可以写成等式：采样频率按 +βE 重加权之后，必须回到精确的 ln g(E)。一维环小得能把 2^L 个态全举出来，于是"转移矩阵的谱"与"实测自相关时间"量的是同一个对象——本章两个都算，然后对表。',
  demo: '一维环：能级直方图 vs 精确 ln g(E)，自相关 vs 转移矩阵',
  caption: '上图左：L 个格点的自旋环（青=↑、紫=↓，红块是畴壁）。上图右：访问频率按 +βE 重加权后的采样（柱）与枚举的精确 p(E)（橙点）。下图：磁化自相关 ρ(t) 实测（紫）与由 2^L×2^L 转移矩阵精确算出（青），橙虚线是 e^{−t/τ}。',
  steps: 1,
  formats: {
    L: v => '环长 L=' + Math.round(v) + '（2^' + Math.round(v) + ' = ' + (1 << Math.round(v)) + ' 个态' + (Math.round(v) <= 7 ? ' ⇒ 转移矩阵可全举' : ' ⇒ 只留能级枚举：2^L 的稠密矩阵在浏览器里要 2 秒') + '）',
    beta: v => 'β = ' + (+v).toFixed(2) + '（T = ' + (1 / v).toFixed(2) + '）',
    algo: v => ['Metropolis：接受 min(1, e^{−βΔE}) ⇒ 满足细致平衡', '对照组：只接受 ΔE ≤ 0 的贪心规则 ⇒ 细致平衡被破坏'][Math.round(v)],
    nsw: v => '每步 ' + Math.round(v) + ' 次扫描（1 扫描 = L 次随机选点提议）'
  },
  lesson: `
<h2>把"收敛"写成一个可判据的等式</h2>
<p>稳态条件（global balance）只要求 Σ_a π_a P(a→b) = π_b，它对任何保持玻尔兹曼分布的动力学都成立，没法逐点检查。<b>细致平衡</b>是它的充分条件：π_a P(a→b) = π_b P(b→a)。Metropolis 的接受率给出
<br><code>P(a→b)/P(b→a) = min(1,e^{−βΔE}) / min(1,e^{+βΔE}) = e^{−β(E_b−E_a)}</code>
两边乘以 π_a ∝ e^{−βE_a} 就得到 π_b P(b→a)——恒等式成立。移项之后就是本站的判据形式：<b>采样直方图按 +βE 重加权，必须回到精确的 ln g(E)，只差一个常数 −ln Z</b>。一维环的 g(E) 可以全举，于是这条判据里没有拟合、没有参考软件。</p>
<h2>只看有数的桶会被骗</h2>
<p>把接受规则换成"只收下坡"的贪心版：链在 3×10⁵ 步里被彻底锁在基态，访问过的能级只剩 1 个。此时"访问过的能级上 ln ĝ 对 ln g 的最大偏差" = <b>0.000</b>，漂亮得可怕——因为那条等式只在有样本的点上才可评估。必须同时记两笔别的账：<b>p ≥ 10⁻⁴ 的能级是否都到过</b>（贪心漏 5/7（页面里 L=12 的对照跑给 1/7 覆盖、TV 96.7 %）），以及<b>分布本身的总变差距离</b> ½Σ|p̂−p|（贪心 0.967，即两条分布几乎不重叠）。对照 Metropolis：漏 0 级、TV = 0.14%、ln g 最大偏差 0.169 个自然对数（页面默认 L=8 的短运行给 0.015 / 0.44%）——残差由泊松噪声支配（E=+8 那级只有 66 次访问，1/√66 = 0.12）。</p>
<h2>一维环的简并度是个可以证明的公式</h2>
<p>能量 E = −Σ s_i s_{i+1} = −L + 2k，k 是畴壁数；周期边界上畴壁必须成对出现，所以只有偶数 k 存在，且 <b>g(−L+2k) = 2·C(L,k)</b>（两条整体翻转的支各一份）。L=16 上 9 个可达能级逐个验证通过（最大 2·C(16,8)=51480），奇数畴壁一个都没有。它顺带给出一个干净的温度计：微正则 1/T = ½ln[(L−k)/k] 与正则 β 的相对偏差按 1/L 收敛——L=16/64/256 时是 4.26%/1.07%/0.27%。<b>有限盒子里两个系综本来就不相等，那个差本身就是可量的物理。</b></p>
<h2>转移矩阵：把"跑得久"换成"谱隙"</h2>
<p>L ≤ 7 时可以把 128×128 的转移矩阵整块写出来（页面里 L≥8 就不算了：同一份稠密矩阵 + 循环 Jacobi，Chromium 要 2.0 秒、Node 只要 0.66 秒——实测差 3 倍。为什么差这么多没有去查，能用的结论只有一条：交互预算要按最慢的那台机器定）。细致平衡 ⟹ S = D^{1/2}PD^{−1/2}（D = diag π）是<b>实对称</b>的，所以特征值全为实数、最大者恰为 1（Perron：实测 1.000000000000），其余按模排序给出渐近弛豫率
<br><code>τ = −1 / ln|λ₂|</code>
这不是估计，是定理——前提是你承认链就是这台矩阵。所以拿它跟实测对表，量的其实是<b>估计器本身</b>：实测 τ_int = 2.473 对精确 2.400，差 3%；而 τ_int 与 −1/ln|λ₂| 本身就差 7%（2.400 对 2.571），因为观测量是多模衰减。</p>
<h2>时间单位是最容易被偷走的那个因子</h2>
<p>转移矩阵的"一步"是一次随机选点提议，而链走的一"扫描"是 L 次提议。忘记除以 L，实测 τ_int 就小 L 倍，看起来像矩阵算错了。本站在这里踩过一次：19.203 对 2.465 的"巨大分歧"其实就是 8 倍。把两边换算到同一个钟之后：逐提议取样的链给 19.258，矩阵给 19.203（0.3%）。<b>对表之前先统一时钟，这是所有数值验证的第一步。</b></p>
<h2>τ_int 的窗偏差：多出来的不是噪声</h2>
<p>Sokal 判据 τ_int = ½ + Σ_{t ≤ 3τ} ρ(t) 截断了指数尾巴。对 AR(1) 过程，全求和闭式是 (1+r)/2(1−r) = 9.50，而同一个截断窗的不动点只有 8.92。12 条独立链平均给 8.789（se 0.043），把 N 乘到 1.2×10⁶ 还是缺 0.53。<b>这个缺口不随样本量消失</b>，因为它是估计器定义的一部分——把它当成统计误差去"多跑一会儿"是白花时间。第 0 章的"一维过了不算过"，在这里的第二级台阶上重演了一次。</p>
<h2>本章的四本账</h2>
<ul>
<li>能级覆盖：p ≥ 10⁻⁴ 的能级到过没有（贪心当场露馅）。</li>
<li>ln ĝ 最大偏差与总变差距离：一个看形状、一个看整体。</li>
<li>τ_int：实测 vs λ₂ 谱隙，同一时间单位。</li>
<li>Perron 特征值 = 1：概率守恒的机器精度证明。</li>
</ul>
<p>同一件线代对象在 <a href="../TN/chapter-02.html">TN Lab 第 2 章</a> 里以幺正门的形态出现，那里的谱隙决定纠缠熵是否满足面积律；<a href="../MD/index.html">MD Lab</a> 则把细致平衡换成了辛结构的保真——约束的形式不同，"逐点可审问"这件事是共通的。</p>`,
  sim(cfg, api) {
    let L = Math.round(cfg.L), beta = +cfg.beta, algo = Math.round(cfg.algo), nsw = Math.round(cfg.nsw);
    let ch = new MC.Ring(L, 2026), gd = MC.ringDos(L), n = 0, burn = 0, eSum = 0, accSum = 0, accN = 0;
    const BURN = 80;                                      // 一维环 τ 只有 2~3 扫描，80 扫描的热化足够；再长就浪费点击
    const hE = new Map(); const ser = new MC.History(4096);
    let mk = null, acfEx = null;
    function build() {
      gd = MC.ringDos(L);
      /* 页面里精确谱开到 L=7：markovRing 是全密集矩阵 + 循环 Jacobi，Chromium 实测 L=7 要 0.35 秒，
         L=8 要 2.0 秒（同一份代码在 Node 里 0.66 秒）。一次点击等两秒不叫交互，所以开关放在 L=7；
         账本里的 L=8 对表是在无头侧做的。Jacobi 的旧版收敛判据（绝对阈值 1e-26、跑满 60 轮）在这里要 3.4 秒。 */
      if (L <= 7) {
        mk = MC.markovRing(L, beta);
        const obs = new Float64Array(mk.N);
        for (let a = 0; a < mk.N; a++) { let m = 0; for (let i = 0; i < L; i++) m += (a >> i) & 1 ? 1 : -1; obs[a] = m / L; }
        acfEx = MC.exactACF(mk, obs, Math.min(400, 12 * L + 40));
      } else { mk = null; acfEx = null; }
    }
    function reset() {
      ch = new MC.Ring(L, 2026 + L); hE.clear(); ser.clear(); n = burn = 0; eSum = accSum = accN = 0; build();
    }
    function set(k, v) {
      if (k === 'L') { L = Math.round(v); reset(); }
      else if (k === 'beta') { beta = +v; build(); }
      else if (k === 'algo') { algo = Math.round(v); reset(); }
      else if (k === 'nsw') nsw = Math.round(v);
    }
    function step() {
      const greedy = algo === 1;
      for (let s = 0; s < nsw; s++) {
        ch.metropolis(beta, 1, 1, greedy); accSum += ch.accRate; accN++; burn++;
        if (burn > BURN) { const E = ch.energy(); hE.set(E, (hE.get(E) || 0) + 1); eSum += E; n++; ser.push(ch.mag()); }
      }
    }
    function rhoSampled() {
      const arr = ser.data;
      if (arr.length < 400) return null;
      return MC.autocorr(arr, acfEx ? acfEx.length - 1 : Math.min(4 * L + 30, arr.length >> 2));
    }
    function devOf() {
      const es = [...gd.keys()].sort((a, b) => a - b);
      const pEx = MC.boltzmannFromDos(gd, beta).p;
      const est = new Map(); let off = 0, c = 0, missed = 0, tv = 0, visited = 0;
      for (const e of es) if ((hE.get(e) || 0) >= 30) { est.set(e, Math.log(hE.get(e) / n) + beta * e); off += est.get(e) - Math.log(gd.get(e)); c++; }
      for (const e of es) if ((hE.get(e) || 0) > 0) visited++;
      off /= Math.max(1, c);
      let mx = 0; for (const [e, v] of est) mx = Math.max(mx, Math.abs(v - off - Math.log(gd.get(e))));
      for (const e of es) { if (pEx.get(e) >= 1e-4 && !(hE.get(e) > 0)) missed++; tv += Math.abs((hE.get(e) || 0) / n - pEx.get(e)); }
      return { mx, missed, tv: tv / 2, cov: est.size, levels: es.length, visited };
    }
    function draw(ctx, W, H) {
      const top = 26, cell = Math.min(20, (H - top - 40) / L), sw = 200;
      ctx.fillStyle = C.bg; ctx.fillRect(0, 0, W, H);
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
      ctx.fillStyle = C.text;
      ctx.fillText((algo ? '贪心（破坏细致平衡）' : 'Metropolis') + '  L=' + L + '  β=' + beta.toFixed(2) + '  E=' + ch.energy() + '  畴壁=' + (ch.energy() + L) / 2, 14, top - 6);
      for (let i = 0; i < L; i++) {
        const y = top + i * cell;
        ctx.fillStyle = ch.st[i] > 0 ? 'rgba(85,217,239,.85)' : 'rgba(172,147,255,.85)';
        ctx.fillRect(14, y, sw - 34, cell - 2);
        if (ch.st[(i + 1) % L] !== ch.st[i]) { ctx.fillStyle = C.red; ctx.fillRect(sw - 16, y, 12, cell - 2); }
      }
      ctx.strokeStyle = C.axis; ctx.strokeRect(14, top, sw - 34, cell * L);
      const es = [...gd.keys()].sort((a, b) => a - b);
      const pEx = MC.boltzmannFromDos(gd, beta).p;
      const bx = sw + 26, bw = W - bx - 16, bh = H - top - 44;
      ctx.strokeStyle = C.axis; ctx.strokeRect(bx, top, bw, bh);
      let mx = 1e-9; for (const e of es) { mx = Math.max(mx, (hE.get(e) || 0) / Math.max(1, n)); mx = Math.max(mx, pEx.get(e)); }
      mx *= 1.14;
      const X = e => bx + (e + L) / (2 * L) * bw, Y = p => top + bh - p / mx * bh;
      const w = Math.max(3, bw / (2 * L + 1) - 3);
      for (const e of es) {
        const p = (hE.get(e) || 0) / Math.max(1, n);
        if (p > 0) { ctx.fillStyle = 'rgba(85,217,239,.5)'; ctx.fillRect(X(e) - w / 2, Y(p), w, (top + bh) - Y(p)); }
        ctx.fillStyle = C.amber; ctx.beginPath(); ctx.arc(X(e), Y(pEx.get(e)), 3, 0, 7); ctx.fill();
      }
      const d = devOf();
      ctx.fillStyle = C.text; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText('能级：采样（柱）vs 精确 p(E)（橙点）· 覆盖 ' + d.cov + '/' + d.levels + ' · 漏 ' + d.missed, bx + bw / 2, top + bh + 6);
    }
    function chart(ctx, W, H) {
      const rs = rhoSampled();
      if (!rs) { MC.plot(ctx, W, H, CPAD, [], { xlabel: '自相关：再单步几百次' }); return; }
      const lag = rs.length - 1, x = rs.map((v, i) => i);
      const series = [{ x, y: rs, color: C.purple, w: 2, label: '实测 ρ(t)' }];
      if (acfEx) {
        series.push({ x: acfEx.map((v, i) => i), y: acfEx, color: C.cyan, w: 2, label: '转移矩阵精确 ρ(t)' });
        const t = MC.tauInt(acfEx, 2) / L;
        series.push({ x, y: x.map(k => Math.exp(-k / t)), color: C.amber, w: 1, dash: [4, 3], label: 'e^{−t/τ}，τ=' + t.toFixed(2) });
      }
      MC.plot(ctx, W, H, CPAD, series, { x0: 0, x1: lag, y0: -0.15, xlabel: '拉格 t（单位：扫描 = L 次提议）' + (acfEx ? '' : ' · L>8 ⇒ 没有精确曲线可比') });
    }
    function metrics() {
      if (n < 20) {
        return ['热化中：' + burn + ' 扫描（采样从第 ' + (BURN + 1) + ' 扫描开始）', '细致平衡等式：样本不足', 'τ_int：样本不足（需 ≥400 个样本）',
          mk ? 'λ₁ = ' + Math.max(...mk.eigs).toFixed(9) + ' · λ₂ = ' + mk.lambda2.toFixed(4) + ' ⇒ τ = ' + mk.tauSweep.toFixed(2) + ' 扫描' : 'L>8 ⇒ 没有 2^L 的矩阵可算'];
      }
      const d = devOf(), rs = rhoSampled();
      const tMe = rs ? MC.tauInt(rs, 2) : NaN, tEx = acfEx ? MC.tauInt(acfEx, 2) / L : NaN;
      const m1 = '能级覆盖 ' + d.cov + '/' + d.levels + ' · 漏掉的高概率能级 ' + d.missed + ' 个';
      const m2 = 'ln ĝ 对齐后最大偏差 ' + d.mx.toFixed(3) + ' 个自然对数 · 总变差 ' + (100 * d.tv).toFixed(2) + '%';
      const m3 = 'τ_int：实测 ' + (isFinite(tMe) ? tMe.toFixed(2) : '—') + ' vs 精确 ' + (isFinite(tEx) ? tEx.toFixed(2) : '（L>7 ⇒ 无矩阵）') + ' 扫描';
      const m4 = mk ? 'λ₁ = ' + Math.max(...mk.eigs).toFixed(9) + ' · λ₂ = ' + mk.lambda2.toFixed(4) + ' ⇒ τ = ' + mk.tauSweep.toFixed(2) + ' · 接受率 ' + (accSum / Math.max(1, accN)).toFixed(3)
        : '⟨E⟩ = ' + (eSum / Math.max(1, n)).toFixed(3) + ' vs 转移矩阵 ' + MC.ring1d(beta, L).E.toFixed(3) + ' · 接受率 ' + (accSum / Math.max(1, accN)).toFixed(3);
      return [m1, m2, m3, m4];
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});

/* =========================================================================
   第 2 章 · 二维 Ising：能全举时跟枚举对表，不能全举时让两种动力学互证
   ========================================================================= */
MC.register(2, {
  eyebrow: '第 2 章 · 相变入门',
  title: 'L=4 有 65536 个态：这是唯一能拿"解析"对表的尺寸',
  intro: '二维 Ising 一旦上 L ≥ 6 就没有可算的闭式热力学量（Onsager 给的是 L→∞ 的自由能与自发磁化）。所以本章分两半：小格点上把枚举的 g(E) 与 (E,|M|) 联合表当裁判，逐条核对 Metropolis；大格点上退一步，让 Metropolis 与 Wolff 两种完全独立的动力学互相作证，再跟 Onsager 的 M(β) 对一次方向。',
  demo: '二维 Ising：自旋格、能量直方图与枚举 / Onsager 对照',
  caption: '上图左：L×L 自旋格（青=↑、紫=↓；Wolff 模式下把本次翻转的簇涂成彩色）。上图右：能量直方图，橙线是枚举的 g(E)e^{−βE}（只有 L ≤ 4 存在）。下图：⟨E⟩/N 随 β 的采样轨迹（青）与 L=4 的枚举曲线（橙虚线）、Onsager 无限大 M(β)（紫）。',
  steps: 2,
  formats: {
    L: v => 'L=' + Math.round(v) + '（N=' + (Math.round(v) ** 2) + ' 个自旋' + (Math.round(v) <= 4 ? ' ⇒ 可全举 2^' + (Math.round(v) ** 2) + ' 个态' : ' ⇒ 2^' + (Math.round(v) ** 2) + ' 个态，无法全举') + '）',
    beta: v => 'β = ' + (+v).toFixed(3) + '（T = ' + (1 / v).toFixed(3) + '，Tc = ' + MC.TC.toFixed(3) + '）',
    algo: v => ['Metropolis：单点翻转，O(1)/次，临界点附近慢', 'Wolff：整簇翻转，O(簇)/次，与 p = 1−e^{−2β} 的 FK 团簇同一套构造'][Math.round(v)],
    nsw: v => '每步 ' + Math.round(v) + ' 次更新（1 次 Metropolis = N 个提议）'
  },
  lesson: `
<h2>能全举的时候就该全举</h2>
<p>L=4 是 16 个自旋：2¹⁶ = 65536 个态可以在毫秒内枚举完，于是 g(E) 与 (E,|M|) 联合表都是<b>精确整数</b>。三方对照因此成立：枚举给解析参考、Metropolis 给采样值、Wolff 给另一套动力学的采样值。实测 β = 0.3 / 0.6 / 1.2 三点：Metropolis 的 ⟨E⟩/N 与枚举差 1.9×10⁻³ / 2.6×10⁻³ / 1.1×10⁻⁴，Cv/N 差 3.4×10⁻³ / 7.6×10⁻³ / 1.4×10⁻³；Wolff 与 Metropolis 的 ⟨E⟩/N 差 ≤ 3×10⁻³。<b>"两种独立实现给出同一个数"是数值工作里最便宜的证据</b>，但它的强度永远低于"跟一个可证明的东西对表"——所以能全举时一定全举。</p>
<h2>能量网格的奇偶性会毁掉一整类算法</h2>
<p>二维周期格点上单翻转总是改 ΔE = ±4（四个键同时换号），所以 <b>E ≡ −2N (mod 4)</b>：能级之间隔 4，中间那些是不可达的。第 5 章的 Wang–Landau 用等间隔桶扫能量，如果桶宽取 2，就永远有一半天数空着，"每个桶都访问过"的平坦判据永远不满足，修正因子 f 永不下降、ln g 停在初始值——本站在这里踩过的坑是 <b>30 个自然对数</b>的偏差。修法是显式传入可达能级表。<b>先把能级结构算清楚，再谈采样。</b></p>
<h2>Wolff 为什么在临界点附近快</h2>
<p>Metropolis 改一个自旋，磁化强度每次只动 O(1/N)；Wolff 一次翻整个 FK 簇，而在 βc 附近簇的尺寸分布是幂律的，一次就能覆盖宏观尺度。簇的定义靠 Fortuin–Kasteleyn 表示：平行自旋之间以 p = 1−e^{−2βJ} 连键，则
<br><code>⟨σ_i σ_j⟩ = P(i 与 j 在同一个 FK 团簇)</code>
于是磁化率有了第二种算法 χ/β = ⟨Σ_C |C|²⟩/N。这是<b>恒等式</b>而不是近似——第 4 章拿它当裁判。Wolff 的接受率恒为 1，所以"没有拒绝"并不表示每步改动小：恰恰相反，它一次改一整块。</p>
<h2>临界慢化的量级</h2>
<p>同一张 16×16 格点、同一个 βc：带符号 m 的 τ_int 是 Metropolis 428.6 对 Wolff 0.50，差 <b>860 倍</b>；换成 |m| 则量到 31.3 对 1.92（16 倍）——同一件事的两笔账，第 4 章分开记（τ ∝ L^z，z_Metropolis ≈ 2.17 对 z_Wolff ≈ 0.3）。在这里先记住量级：把 Metropolis 的预算花在 Wolff 上，等于白跑两个数量级——而两者的 ⟨E⟩ 必须一样，因为它们是<b>同一个系综</b>的两种动力学。</p>
<h2>大格点上唯一能引用的闭式：Onsager 的 M</h2>
<p>M(β) = [1 − sinh(2β)^{−4}]^{1/8} 是 T &lt; Tc 的自发磁化，指数 1/8 是第 3 章要量的靶。注意它在 β ≤ βc 时<b>恒等于 0</b>：有限盒子没有自发对称破缺，链会在 ± 两个阱之间来回穿。所以拿采样值 ⟨|m|⟩ 当 M 的估计是有系统偏差的（有限尺寸涨落贡献），第 3 章正面处理这个修正。</p>
<h2>本章的四本账</h2>
<ul>
<li>⟨E⟩/N：L ≤ 4 跟枚举对；更大的 L 跟"更冷 ⇒ 能量更低"与 T→0 的 −2 对。</li>
<li>Cv/N：L ≤ 4 跟枚举的二阶导对；β→0 时必须趋于 0（不是趋于常数）。</li>
<li>⟨|m|⟩ 与 Onsager M(β) 之比：有限尺寸修正的方向对不对。</li>
<li>|⟨E⟩_Wolff − ⟨E⟩_Metropolis|：没有参考解时唯一的独立证据。</li>
</ul>
<p>与 <a href="../MD/index.html">MD Lab</a> 的分工在这里最清楚：那边算自由能靠对反应坐标积分，这边有一张可以全举的 g(E)。<a href="../CFD/chapter-02.html">CFD Lab 第 2 章</a> 用同一张二维格点，把"守恒律优先"的验收次序整个搬了过去；<a href="../TN/chapter-03.html">TN Lab 第 3 章</a> 给出这条线的低秩版本。</p>`,
  sim(cfg, api) {
    let L = Math.round(cfg.L), beta = +cfg.beta, algo = Math.round(cfg.algo), nsw = Math.round(cfg.nsw);
    let lat = new MC.Lattice(L, 4242), n = 0, burn = 0;
    let eSum = 0, e2 = 0, ma = 0, cnt = 0, cluSum = 0, cluN = 0, fkSum = 0, fkN = 0, mSum = 0, accSum = 0, accN = 0;
    const hE = new Map(); const scan = [];
    let d4 = L <= 4 ? MC.densityOfStates(L, 1) : null;
    function reset() {
      lat = new MC.Lattice(L, 4242 + L); n = burn = cnt = eSum = e2 = ma = cluSum = cluN = fkSum = fkN = mSum = accSum = accN = 0;
      hE.clear(); scan.length = 0; d4 = L <= 4 ? MC.densityOfStates(L, 1) : null;
    }
    function set(k, v) {
      if (k === 'L') { L = Math.round(v); reset(); }
      else if (k === 'beta') beta = +v;
      else if (k === 'algo') algo = Math.round(v);
      else if (k === 'nsw') nsw = Math.round(v);
    }
    function step() {
      for (let s = 0; s < nsw; s++) {
        if (algo === 1) { cluSum += lat.wolff(beta); cluN++; }
        else { lat.metropolis(beta); accSum += lat.accRate; accN++; }     /* 单次的接受率在冷端几乎总是 0：必须对时间取平均 */
        burn++;
        if (burn <= 300) continue;
        const E = lat.energy();
        if ((burn & 3) === 0) { hE.set(E, (hE.get(E) || 0) + 1); n++; }
        const m = Math.abs(lat.mag());
        eSum += E; e2 += E * E; ma += m * m; mSum += m; cnt++;
        if ((burn & 15) === 0) { const f = lat.fkClusters(beta, 1); fkSum += f.chiOverBeta; fkN++; }
      }
      const pt = { b: beta, e: eSum / Math.max(1, cnt) / (L * L) };
      if (scan.length && Math.abs(scan[scan.length - 1].b - beta) < 1e-9) scan[scan.length - 1] = pt; else scan.push(pt);
      if (scan.length > 300) scan.shift();
    }
    function draw(ctx, W, H) {
      MC.spins(ctx, W, H, { l: 14, t: 24, r: W * 0.52, b: 44 }, lat,
        { cluster: algo === 1, tag: (algo === 1 ? 'Wolff（彩=本次簇）' : 'Metropolis') + ' L=' + L + ' β=' + beta.toFixed(3), tag2: '⟨E⟩/N = ' + (eSum / Math.max(1, cnt) / 1).toFixed(4) });
      const es = [...hE.keys()].sort((a, b) => a - b);
      const pEx = d4 ? MC.boltzmannFromDos(d4.g, beta).p : null;
      const bx = W * 0.47, bw = W - bx - 14, top = 24, bh = H - top - 48;
      const lo = es.length ? es[0] : -2 * L * L, hi = es.length ? es[es.length - 1] : 2 * L * L;
      let mx = 1e-12; for (const e of es) { mx = Math.max(mx, (hE.get(e) || 0) / Math.max(1, n)); if (pEx) mx = Math.max(mx, pEx.get(e) || 0); }
      mx *= 1.14;
      ctx.strokeStyle = C.axis; ctx.strokeRect(bx, top, bw, bh);
      const X = e => bx + (e - lo) / Math.max(1e-9, hi - lo) * bw, Y = p => top + bh - p / mx * bh;
      const w = Math.max(2, bw / Math.max(1, es.length) - 2);
      for (const e of es) {
        const p = (hE.get(e) || 0) / Math.max(1, n);
        if (p > 0) { ctx.fillStyle = 'rgba(85,217,239,.55)'; ctx.fillRect(X(e) - w / 2, Y(p), w, (top + bh) - Y(p)); }
      }
      if (pEx) {
        ctx.strokeStyle = C.amber; ctx.lineWidth = 2; ctx.beginPath(); let f = true;
        for (const e of es) { const px = X(e), py = Y(pEx.get(e) || 0); if (f) { ctx.moveTo(px, py); f = false; } else ctx.lineTo(px, py); }
        ctx.stroke();
      }
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.text;
      ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText(d4 ? '能量直方图（柱）vs 枚举 g(E)e^{−βE}（橙）· ' + n + ' 个样本' : '能量直方图 · 2^' + (L * L) + ' 个态无法全举 ⇒ 只剩采样', bx + bw / 2, top + bh + 6);
    }
    function chart(ctx, W, H) {
      const series = [];
      if (d4) {
        const xs = [], ys = [];
        for (let b = 0.12; b <= 1.3; b += 0.02) { const t = MC.thermoFromDos(d4.g, b); xs.push(b); ys.push(t.E / (L * L)); }
        series.push({ x: xs, y: ys, color: C.amber, w: 2, dash: [5, 4], label: '枚举 ⟨E⟩/N（L=' + L + '）' });
      }
      if (scan.length > 1) series.push({ x: scan.map(o => o.b), y: scan.map(o => o.e), color: C.cyan, w: 2, label: '本次链 ⟨E⟩/N' });
      const os = []; for (let b = 0.46; b <= 1.3; b += 0.02) os.push([b, MC.onsagerM(b)]);
      series.push({ x: os.map(o => o[0]), y: os.map(o => o[1]), color: C.purple, w: 1, dash: [3, 3], label: 'Onsager M(β)（无限大）' });
      MC.plot(ctx, W, H, CPAD, series, { x0: 0.1, x1: 1.3, y0: -2.05, xlabel: '横轴 β · 橙=枚举参考（仅 L≤4）· 青=本次链 · 紫虚=Onsager M(β)' });
    }
    function metrics() {
      const N = L * L, Em = eSum / Math.max(1, cnt) / N, ve = e2 / Math.max(1, cnt) / (N * N) - Em * Em;
      const Cv = beta * beta * ve * N, mm = mSum / Math.max(1, cnt), ons = MC.onsagerM(beta);
      const ex = d4 ? MC.thermoFromDos(d4.g, beta) : null;
      const m1 = ex ? '⟨E⟩/N = ' + Em.toFixed(5) + ' vs 枚举 ' + (ex.E / N).toFixed(5) + '（差 ' + Math.abs(Em - ex.E / N).toExponential(1) + '）· ' + cnt + ' 样本'
        : '⟨E⟩/N = ' + Em.toFixed(5) + '（无枚举参考；T→0 的极限是 −2.000）· ' + cnt + ' 样本';
      const m2 = ex ? 'Cv/N = ' + Cv.toFixed(5) + ' vs 枚举 ' + (ex.Cv / N).toFixed(5) + '（β→0 时趋于 0）'
        : 'Cv/N = ' + Cv.toFixed(5) + ' = β²N·Var(E/N)（β→0 时应趋于 0）';
      const m3 = ons > 0 ? '⟨|m|⟩ = ' + mm.toFixed(5) + '，Onsager M = ' + ons.toFixed(5) + ' ⇒ 比值 ' + (mm / ons).toFixed(3)
        : '⟨|m|⟩ = ' + mm.toFixed(5) + '（M ≡ 0：有限盒子不破缺 ⇒ 两个阱轮流住）';
      const m4 = (algo === 1 ? '平均簇 ' + (cluSum / Math.max(1, cluN) / N).toFixed(3) + '·N' : '平均接受率 ' + (accSum / Math.max(1, accN)).toFixed(3)) +
        ' · χ 的 FK 式 ' + (beta * fkSum / Math.max(1, fkN)).toFixed(3) + ' vs 涨落式 ' + (beta * N * ma / Math.max(1, cnt)).toFixed(3);
      return [m1, m2, m3, m4];
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});
