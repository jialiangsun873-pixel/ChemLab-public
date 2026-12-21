/* MC Lab · 第 6 章：一阶相变、共存两分支与平行回火
   契约与其余各章相同：MC.register(id, def) + def.sim(cfg, api)。 */

MC.register(6, {
  eyebrow: '第 6 章 · 一阶相变与遍历性破缺',
  title: '同一个 β 给两个 ⟨E⟩：精确系综说 50/50，链条说"我这边只有一相"',
  intro: '前四章的临界点是连续相变，弛豫只按幂律长。一阶相变不同：两相共存，中间隔着势垒，于是"跑够了吗"这个问题第一次没有内禀答案——同一条链从有序起步和从无序起步，可以在同一个 β 上各自待很久都不肯走。要把它看清楚，需要一个不用采样的裁判：把 Potts 模型搬到完全图上，能量只依赖每种颜色的自旋数，于是整条 g(B) 可以精确枚举、共存点有闭式。精确系综、有序种子、无序种子、平行回火四个读数摆在同一张图上，差在哪里一眼看见。',
  demo: '共存区的滞后：两条种子的 ⟨u⟩、精确重加权曲线与回火链',
  caption: '上图左：细橙线是同一 β 上由精确 g(B) 重加权出的 P(u)（两个峰=两相），青/紫柱是"有序种子/无序种子"两条链各自的 u=E/N 直方图，虚线是相分离点。上图右：回火链的相位时间轴与标签所在链号。下图：精确序权重 w序(β)（橙线，由 g(B) 积分，与采样无关）与两条种子实测的序占比（点）。',
  steps: 2,
  formats: {
    N: v => 'N=' + Math.round(v) + ' 个自旋（完全图：每对点一根键，B=Σn(n−1)）',
    q: v => 'q=' + Math.round(v) + ' 种颜色（q>4 才有一阶共存；q=2 退回 Curie–Weiss）',
    dbeta: v => 'β = β*(q)·(1' + (v >= 0 ? '+' : '') + (+v).toFixed(2) + ')（β* 的闭式值见第一条指标）',
    nT: v => Math.round(v) <= 1 ? '回火关闭（只用单链）' : '回火：' + Math.round(v) + ' 条链（窗口见下一根滑块）',
    win: v => 'β 窗口半宽 ±' + (100 * +v).toFixed(0) + ' %（交换率趋 1 ⇒ 相邻链落在同一相，窗口等于白给）',
    nsw: v => '每步 ' + Math.round(v) + ' 次扫描（1 扫描 = N 次单点翻转）'
  },
  lesson: `
<h2>为什么要换模型：短程的一阶相变在页面上量不动</h2>
<p>第 2~4 章那套 <code>MC.Lattice</code> 直接改成 q 态就能跑 Potts：方格上的共存点是解析的，<code>e^{βt}=1+√q</code>，而 q=2 时 <code>ln(1+√2)/2</code> 与本站一路在用的 <code>MC.betaC</code> 相差 3×10⁻¹⁷。但一阶相变的势垒是<em>表面项</em> ∝σ̂L，本站实测把 Wang–Landau 搬到 Potts 上（ln g 对齐常数后对枚举最大偏差 0.008~0.05 个自然对数，见账本），L=4、6、8 的重加权直方图在 βt 上<em>依然是单峰</em>——两相在这么小的盒子里分不开，而 L≥12 需要 10⁷ 次访问量级。也就是说：想在一个能算的盒子里把双势垒、潜热、共存两分支<em>看清楚</em>，得挑一个势垒算得出、能谱也枚举得动的模型。</p>
<p>把 Potts 搬到<em>完全图</em>（每对点一根键）就够了：<code>H=−(1/2N)Σ_{i≠j}δ</code>，于是能量只依赖每种颜色的自旋数——<code>B=Σ_c n_c(n_c−1)</code>，<code>E=−B/2N</code>。整条 g(B) 可以精确枚举，共存点有闭式，鞍点有闭式，一个自旋都不采样就能把自由能面画出来。</p>
<h2>三条闭式，外加 q=2 的免费裁判</h2>
<p>单位自旋自由能 φ(x)=−½[x²+(1−x)²/(q−1)]+T[x ln x+(1−x)ln(1−x)−(1−x)ln(q−1)]（x=主色占比，其余 q−1 色均分）给出驻点条件 <code>β(qx−1)/(q−1)=ln[(q−1)x/(1−x)]</code。把它和等自由能条件联立，共存点是闭式的：</p>
<ul>
<li><b>T*=(q−2)/[2(q−1)ln(q−1)]</b>，<b>x*=(q−1)/q</b>，<b>Δu=(q−2)²/[2q(q−1)]</b>；</li>
<li><b>鞍点恒在 x=1/2</b>：把 x=½ 代进驻点条件，两边同时为零当且仅当 T 取上面那个 T*，与 q 无关。本站在 q=5,6,8,10,16,26,40,64,100 上实测 <code>|φ′(½)|≤2.2×10⁻¹⁶</code>，两条<em>互相独立</em>的数值路线（对 x 二分求 φ′ 变号、联立闭式）给同一个 T* 到 1×10⁻¹⁶；</li>
<li>q=2 时整套机器退化成 Curie–Weiss：g(B) 就是二项式系数 <code>2^δ·C(N,(N+M)/2)</code>（逐能级对表最大偏差 3.6×10⁻¹⁵），有效耦合 J=½ 所以 Tc=½，而 DoS 算出的 ⟨m²⟩ 与自洽解 <code>m=tanh(m/2T)</code> 之差按 1/N 收敛（N=20/40/80/160 给 −0.43/−0.38/−0.36/−0.35 除以 N）。</li>
</ul>
<h2>精确 g(B)：组合公式与暴力枚举互为裁判</h2>
<p>一个非增占据数向量贡献 <code>(q!/Π m_j!)·(N!/Π n_c!)</code> 个组态（m_j 是相同取值的重复数）。枚举 N=5…12、q=2…26 的全部 <code>q^N</code> 个组态与之对表：<b>ln g 最大偏差 8.9×10⁻¹⁵</b>，<code>Σg=q^N</code> 给到 12 位有效数字（含 N=5、q=26 的 1.19×10⁷ 个态）。叶子数就是"至多 q 部分的划分数"，所以页面的枚举预算由它决定：N=60、q=26 是 9.1×10⁵（算得起），N=96、q=26 是 9.3×10⁷（算不起，图上就明说）。</p>
<h2>本章的主图：同一个 β，两个 ⟨u⟩</h2>
<p>β 就取闭式共存点。精确系综在这里给<em>两相各半</em>（本站 N=60、q=26 实测 w序=0.452，等权重点在 β=6.71358）。但两条单链 Metropolis——一条从"全同色"起步、一条从"颜色轮转"起步——各自跑 5.4×10⁷ 次翻转：</p>
<pre>有序种子 ⟨u⟩=−0.450   无序种子 ⟨u⟩=−0.024   闭式两相 −0.462 / −0.019
序占比    1.000           0.000               精确 0.45~0.50</pre>
<p><b>同一个 β 给出两个稳定值，而精确系综说它是 50/50。</b>这不是"还没跑够"能糊过去的：把 β 挪出共存区，两个方向立刻重新吻合（N=40、q=26：β=4 采样 67.4 对精确 67.3，β=10 采样 1555.6 对 1555.4）。<b>失败被局限在共存区内</b>——这就是遍历性破缺的定义，也是第 1 章"跑得久不等于采到分布"那句话在一阶相变上的正式结账。</p>
<p>共存区在有限盒子里是一个<em>有限宽度的滞后带</em>：把精确系综里"另一相只剩 2 %"的两个 β 解出来（下图橙线的两端），半宽按 1/N 收缩，而且闭式能预报——双峰权重比随 β 的移动是 <code>exp[(β−β*)·N·Δu]</code>，取比值 49（2%/98%）给 <code>半宽 = ln49/(N·Δu) = 8.78/N</code>：q=26 在 N=40 预报 0.220、实测 0.238（差 8 %），N=60 预报 0.146、实测 0.151（差 3 %）。</p>
<h2>三本势垒账：两本都不对，而 τ 是对的</h2>
<p>"势垒多高"有三个来源，本站把三个都算：</p>
<ul>
<li><b>直方图单桶极小值</b>：N=40、q=10 给 8.6，N=60、q=26 给 27.3。<b>这个数不可信</b>，因为 B=Σn²−N 是"平方和"，有些 B 值几乎没有占据数向量能凑出来——N=40 的 B=922 只有 (29,11,0,…) 一类，ln g 因此比左右两桶各低 6 个自然对数。把窗口放宽到 ±3 桶只把 23.2 降到 17.7，仍然比实测需要的量大 1~2 个量级。<b>在反应坐标的格点上找单个最低点，测到的是数论噪声。</b></li>
<li><b>解析约束路径 N·Δφ</b>：q=6/10 给 0.38/0.87，与 τ 反推的势垒（取指前因子≈N 次扫描）差在 1 个自然对数内 ✓；但 q=26、N=40 给 1.27，而 τ=8264 次扫描反推 ≈5.4 ✗ 低估 4 个自然对数。<b>x=主色占比不是真正的反应坐标</b>：它在鞍点附近允许"其余颜色均分"这种在真实动力学里几乎走不到的组态类。这条判据故意留在账上。</li>
<li><b>实测 τ</b>：这是唯一一个"页面自己能重复"的量，所以本章把它放在指标里，把 ΔF 放在讲义里。</li>
</ul>
<h2>回火在这里没有赢——同算力对照</h2>
<p>把"总翻转数"配平（9 条链的一条扫描 = 单链的 9 次扫描）实测：</p>
<pre>N=60 q=10  单链 1863 事件/4.4e5 扫描 | 回火±4% 151 事件/4.9e4×9 | ±12% 58 | 跨spinodal×9 107
N=40 q=26  单链   26 事件/4.4e5 扫描 | 回火±4%  13 | ±12% 3 | 跨spinodal×9 0 | ×17 0</pre>
<p>四列里回火<em>没有一列</em>在同算力下赢过单链，窗口拉宽到 ±12 % 反而更差；交换率 0.78~0.94 说明相邻链大多落在同一相里，交换只是把标签搬来搬去。机理本站没有查实（记在 OPEN ITEMS）。能对症的是第 5 章那条路：<b>不要采分布，采能谱</b>——1/g(E) 随机行走从两端同时把 g 问出来，两相是不是各半只是一个求和。所以"一阶相变就上平行回火"这句口头禅，在本站的预算与这两个 q 值上，是被实测否掉的。</p>
<h2>本章的四本账</h2>
<ul>
<li>闭式 T*、x*、鞍点 x=½、Δu：与两条独立数值路线对表到 10⁻¹⁶。</li>
<li>精确 g(B)：组合公式 vs 暴力枚举，Σg=q^N。</li>
<li>滞后带半宽 = ln49/(N·Δu)：闭式预报 vs 精确解出的两个伪 spinodal，差 3~8 %。</li>
<li>两条种子的 ⟨u⟩ 与精确 w序：遍历性破缺的直接显示，以及回火在同等算力下没有收益。</li>
</ul>
<p>与 <a href="../MD/chapter-44.html">MD Lab 的增强采样</a> 是同一件事的两端：那里 metadynamics 压平的是反应坐标，本站压平的是能量；而"坐标选错了，势垒就是假的"这一条，在 <a href="../CFD/chapter-05.html">CFD Lab 第 5 章</a> 的激波窗口判据上以另一种形式出现——把不正确的量当成可引用的量，是两套代码共有的失败模式。</p>`,
  sim(cfg, api) {
    let N = Math.round(cfg.N) || 60, q = Math.round(cfg.q) || 26, nT = Math.round(cfg.nT) || 9, nsw = Math.round(cfg.nsw) || 2;
    let shift = +cfg.dbeta || 0, win = +cfg.win || 0.08;
    let co, bar, beta, sep, ex = null, Bs = null, Ps = null, leaves = 0, bw = null, curve = null, bHot = null, bCold = null;
    let latO, latD, lat = [], bs = [], Es = [], rng, tag = 0;
    let n = 0, sO = 0, sD = 0, sP = 0, oO = 0, oD = 0, oP = 0, wD3 = null, phTag = 0;
    let evTag = 0, lastTag = 0, tauTag = null, sums = [], trial = 0, acc = 0;
    const HB = 132, U0 = -0.52, DU = 0.004;
    let hbO = new Float64Array(HB), hbD = new Float64Array(HB), trTag = new Uint8Array(320), posTag = new Uint8Array(320);
    function uOf(B) { return -B / (2 * N * N); }
    function exactP(b) {
      const keys = [...ex.g.keys()].sort((a, c) => a - c);
      const ln = keys.map(k => ex.g.get(k) + b * k / (2 * N));
      const mx = Math.max(...ln), P = ln.map(v => Math.exp(v - mx));
      let Z = 0; for (const v of P) Z += v;
      return { B: keys, p: P.map(v => v / Z) };
    }
    function ordWeight(b) { const e = exactP(b); let o = 0; for (let i = 0; i < e.B.length; i++) if (e.B[i] >= sep) o += e.p[i]; return o; }
    function solveOrd(target, b0, b1) {
      const f = b => ordWeight(b) - target;
      if (f(b0) * f(b1) > 0) return null;
      let a = b0, c = b1;
      for (let k = 0; k < 46; k++) { const m = (a + c) / 2; if (f(a) * f(m) > 0) a = m; else c = m; }
      return (a + c) / 2;
    }
    function analytic() {
      co = MC.mfCoex(q);
      bar = co ? MC.mfBarrier(q, co.T) : null;
      beta = co ? co.beta * (1 + shift) : 2 * Math.log(Math.max(2, q - 1));
      sep = bar ? -2 * N * N * (bar.uOrd + bar.uDis) / 2 : 0.5 * N * (N - 1);
    }
    function buildDos() {
      leaves = MC.mfPartCount(N, q);
      bw = null; Bs = null; Ps = null; curve = null; wCur = null; wD3 = null; bHot = null; bCold = null;
      if (!MC.mfEnumerable(N, q)) return;
      ex = MC.mfPottsDos(N, q);
      const e = exactP(beta);
      Bs = e.B.map(b => uOf(b)); Ps = e.p;
      const uo = MC.twoWell(e.B, e.p, sep, 3);
      wCur = uo ? uo.wHi : null; wD3 = uo ? uo.dF.toFixed(2) : null;
      const b0 = co.beta * 0.86, b1 = co.beta * 1.16, xs = [], ys = [];
      for (let i = 0; i <= 60; i++) { const b = b0 + (b1 - b0) * i / 60, o = ordWeight(b); xs.push(b); ys.push(o); }
      curve = { x: xs, y: ys };
      bw = solveOrd(0.5, b0, b1);
      /* 伪 spinodal：精确系综里另一相只剩 2 % 的两个 β —— 滞后区的宽度就是它 */
      bHot = solveOrd(0.02, co.beta * 0.6, bw); bCold = solveOrd(0.98, bw, co.beta * 1.6);
    }
    let wCur = null;
    function seed(m, ordered) {
      for (let i = 0; i < N; i++) { m.unset(i); m.set(i, ordered ? 0 : i % q); }
      return m;
    }
    function mkChains() {
      latO = seed(new MC.mfPotts(N, q, 2026), true);
      latD = seed(new MC.mfPotts(N, q, 7788), false);
      bs = []; lat = []; tag = 0;
      for (let i = 0; i < nT; i++) bs.push(beta * (1 - win + 2 * win * i / Math.max(1, nT - 1)));
      lat = bs.map((b, i) => new MC.mfPotts(N, q, 97 + 31 * i));
      Es = lat.map(l => l.energy());
      rng = MC.rng(4242);
      n = sO = sD = sP = oO = oD = oP = evTag = lastTag = trial = acc = 0;
      phTag = 0; tauTag = null; sums = [];      /* wCur/wD3 属 buildDos 的账，不在这里清 */
      hbO = new Float64Array(HB); hbD = new Float64Array(HB); trTag.fill(0); posTag.fill(0);
    }
    function reset() { analytic(); buildDos(); mkChains(); }
    reset();
    function set(k, v) {
      if (k === 'N' || k === 'q') { if (k === 'N') N = Math.round(v); else q = Math.round(v); reset(); }
      else if (k === 'dbeta') { shift = +v; analytic(); buildDos(); mkChains(); }
      else if (k === 'nT') { nT = Math.round(v); mkChains(); }
      else if (k === 'win') { win = +v || 0.08; mkChains(); }
      else if (k === 'nsw') nsw = Math.round(v);
    }
    function bin(u) { return Math.min(HB - 1, Math.max(0, Math.round((u - U0) / DU))); }
    function step() {
      for (let s = 0; s < nsw; s++) {
        latO.metropolis(beta, 1); latD.metropolis(beta, 1);
        for (let i = 0; i < nT; i++) { lat[i].metropolis(bs[i], 1); Es[i] = lat[i].energy(); }
        const off = n & 1;
        for (let i = off; i + 1 < nT; i += 2) {
          const x = (bs[i] - bs[i + 1]) * (Es[i] - Es[i + 1]);
          trial++;
          if (x >= 0 || rng.u() < Math.exp(x)) {
            let t = lat[i]; lat[i] = lat[i + 1]; lat[i + 1] = t;
            t = Es[i]; Es[i] = Es[i + 1]; Es[i + 1] = t;
            if (tag === i) tag = i + 1; else if (tag === i + 1) tag = i;
            acc++;
          }
        }
        n++;
        if (n <= 60) continue;                       /* 种子自己要先松一松，但不算进统计 */
        const uo = latO.energy() / N, ud = latD.energy() / N, up = lat[tag].energy() / N;
        hbO[bin(uo)]++; hbD[bin(ud)]++;
        sO += uo; sD += ud; sP += up;
        oO += latO.B >= sep ? 1 : 0; oD += latD.B >= sep ? 1 : 0; oP += lat[tag].B >= sep ? 1 : 0;
        const ph = lat[tag].B >= sep ? 1 : 0;
        if (ph !== phTag) { evTag++; sums.push(n - lastTag); lastTag = n; phTag = ph; }
        trTag[n % 320] = ph; posTag[n % 320] = nT > 1 ? Math.round(255 * tag / (nT - 1)) : 0;
        tauTag = sums.length ? sums.reduce((a, b) => a + b, 0) / sums.length : null;
      }
    }
    function metrics() {
      const m = Math.max(1, n - 60);
      if (!co || !bar) return ['q=' + q + '：q≤4 无共存（本站只在一阶区做判断）', '—', '—', '—'];
      const m1 = 'β* 闭式 ' + co.beta.toFixed(5) + (bw ? ' · 等权重 ' + bw.toFixed(5) + ' · 差 ' + Math.abs(bw - co.beta).toExponential(1) : ' · 能谱超预算（' + leaves.toExponential(1) + ' 划分）');
      const m2 = ex ? '精确 w序=' + (wCur === null ? '未分峰' : wCur.toFixed(3)) + ' · 势垒(窗3) ' + (wD3 || '—') + ' · 滞后区 β=' + (bHot ? bHot.toFixed(3) + '…' + bCold.toFixed(3) : '—') : '解析：x*=' + bar.xOrd.toFixed(4) + ' 鞍 x=' + bar.xs.toFixed(3) + ' · Δu=' + co.latent.toFixed(4);
      const m3 = '⟨u⟩ 有序种子 ' + (sO / m).toFixed(4) + ' · 无序种子 ' + (sD / m).toFixed(4) + ' · 回火标签 ' + (sP / m).toFixed(4) + ' |闭式 ' + bar.uOrd.toFixed(3) + '/' + bar.uDis.toFixed(3);
      return [m1, m2, m3, n <= 60 ? '预热中：前 60 扫描不计入统计（' + n + '/60）' : '序占比 有序 ' + (oO / m).toFixed(3) + ' · 无序 ' + (oD / m).toFixed(3) + ' · 回火标签 ' + (oP / m).toFixed(3) + ' · 交换 ' + (acc / Math.max(1, trial)).toFixed(3) + ' 穿隧 ' + evTag];
    }
    function draw(ctx, W, H) {
      const pw = 520, pad = { l: 44, t: 12, r: W - pw, b: 30 };
      let mx = 0;
      for (let i = 0; i < HB; i++) mx = Math.max(mx, hbO[i], hbD[i]);
      const bins = { edges: [], counts: [] };
      for (let i = 0; i < HB; i++) { bins.edges.push(U0 + i * DU); bins.counts.push(hbO[i] / Math.max(1, mx)); }
      const bins2 = { edges: bins.edges, counts: hbD.map(v => v / Math.max(1, mx)) };
      if (ex && Ps) {
        const pm = Math.max(...Ps);
        MC.bars(ctx, W, H, pad, bins, '#55d9ef', { x0: U0, x1: 0.02, alpha: .45, xlabel: 'u = E/N · 青=有序种子 紫=无序种子 橙=精确重加权', curve: { x: Bs, y: Ps.map(v => v / pm * 0.85), color: '#e0b25a' } });
      } else {
        MC.bars(ctx, W, H, pad, bins, '#55d9ef', { x0: U0, x1: 0.02, alpha: .45, xlabel: 'u = E/N（能谱枚举超预算 ⇒ 只画采样）' });
      }
      const sc = { X: x => pad.l + (x - U0) / (0.02 - U0) * (pw - pad.l - pad.r) };
      for (const [u, col, lab] of [[-sep / (2 * N * N), '#f08fb0', '相分离点'], [bar ? bar.uOrd : -0.5, '#79d7a3', 'u 有序'], [bar ? bar.uDis : 0, '#ac93ff', 'u 无序']]) {
        ctx.strokeStyle = col; ctx.setLineDash([4, 3]); ctx.beginPath(); ctx.moveTo(sc.X(u), pad.t); ctx.lineTo(sc.X(u), H - pad.b); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = col; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.fillText(lab, sc.X(u), H - pad.b + 11);
      }
      const x0 = pw + 12, ww = W - x0 - 14, y0 = 26;
      ctx.strokeStyle = MC.colors.axis; ctx.strokeRect(x0, y0, ww, 130);
      ctx.fillStyle = MC.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
      ctx.fillText('回火：被盯住的那个组态（绿=有序 紫=无序，亮度=所在链号）', x0 + 6, y0 + 12);
      for (let i = 0; i < ww - 12; i++) {
        if (i + (ww - 12) > n) continue;
        const k = ((n - (ww - 12) + i) % 320 + 320) % 320;
        ctx.fillStyle = trTag[k] ? 'rgba(121,215,163,.9)' : 'rgba(172,147,255,.6)';
        ctx.fillRect(x0 + 6 + i, y0 + 22, 1, 26);
        ctx.fillStyle = 'rgba(85,217,239,' + (0.15 + 0.75 * posTag[k] / 255).toFixed(2) + ')';
        ctx.fillRect(x0 + 6 + i, y0 + 58, 1, 26);
      }
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'right';
      ctx.fillText('n=' + n + ' 扫描 · 标签穿隧 ' + evTag + ' 次 τ=' + (tauTag ? tauTag.toFixed(0) : '—') + ' 交换 ' + (acc / Math.max(1, trial)).toFixed(3), x0 + ww - 6, y0 + 118);
    }
    function chart(ctx, W, H) {
      const pad = { l: 44, t: 12, r: 16, b: 26 };
      if (!curve) { MC.frame(ctx, W, H, pad); ctx.fillStyle = MC.colors.text; ctx.font = '12px ui-monospace, monospace'; ctx.fillText('精确 w序(β) 需要 g(B)：把 N 或 q 调小', pad.l + 8, pad.t + 16); return; }
      const sc = MC.plot(ctx, W, H, pad, [{ x: curve.x, y: curve.y, color: '#e0b25a', label: '精确 w序(β)（由 g(B) 积分）', row: 0 }], { x0: curve.x[0], x1: curve.x[curve.x.length - 1], y0: 0, y1: 1, xlabel: 'β · 点=两条种子实测的序占比 · 白虚线=当前 β' });
      const m = Math.max(1, n - 60), o = oO / m, d = oD / m, p = oP / m;
      MC.dots(ctx, x => sc.X(x), y => sc.Y(y), [[beta, o], [beta, d], [beta, p]], '#55d9ef', 4);
      ctx.strokeStyle = 'rgba(255,255,255,.4)'; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(sc.X(beta), pad.t); ctx.lineTo(sc.X(beta), H - pad.b); ctx.stroke(); ctx.setLineDash([]);
      ctx.textAlign = 'left'; ctx.fillStyle = '#79d7a3'; ctx.fillText('有序种子 ' + o.toFixed(3), pad.l + 6, pad.t + 4);
      ctx.fillStyle = '#ac93ff'; ctx.fillText('无序种子 ' + d.toFixed(3), pad.l + 6, pad.t + 18);
      ctx.fillStyle = '#55d9ef'; ctx.fillText('回火标签 ' + p.toFixed(3), pad.l + 6, pad.t + 32);
    }
    return { set, step, draw, chart, metrics, reset };
  }
});
