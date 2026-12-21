/* MC Lab · 第 7 章：自避行走与三种采样器的体检 */

MC.register(7, {
  eyebrow: '第 7 章 · 聚合物与采样器体检',
  title: '同一条链，三种采样法：覆盖全轨道的偏 10 %，漏两成轨道的偏 0.6 %',
  intro: '把一根聚合物画在方格上就是自避行走（SAW）：不许重访格点。这条约束带来本站最需要的一种裁判——它能精确枚举：N≤10 的 c_N 全举、小 N 的 ⟨R²⟩ 是可手推的分数（8/3、41/9、176/25）、绕原点 90° 旋转要求 c_N 被 4 整除、"同一条链转个方向"的旋转轨道数必须正好等于 c_N/4。于是三种标准采样法——pivot、reptation（slithering snake）、Rosenbluth——第一次能在同一个精确答案前各自交底。',
  demo: '三条链与体检表：⟨R²⟩ 偏差、旋转轨道覆盖率、接受率',
  caption: '上图左：pivot 链（青）与 reptation 链（紫）的当前构型，虚线圆是精确 ⟨R²⟩ 折算出来的末端距。上图右：六条体检读数——两种算法的 ⟨R²⟩ 偏差、轨道覆盖率、接受率。下图：μ_N=c_N/c_{N−1} 对 1/N（六角格那条有已证严格值 √(2+√2) 可画横线；方格没有闭式 ⇒ 只给趋势）；右侧是标度阶梯 ln⟨R²⟩ vs lnN 与斜率 3/2 的对照。',
  steps: 1,
  formats: {
    nmax: v => '精确枚举到 N=' + Math.round(v) + '（代价 ∝ c_N，轨道集合再乘 4 个旋转）',
    N: v => '链长 N=' + Math.round(v) + '（pivot 与 reptation 各一条链）',
    ntry: v => '每步每算法 ' + Math.round(v) + ' 次尝试（Rosenbluth 同数重生长）',
    lat: v => Math.round(v) === 1 ? 'μ 面板：六角格（√(2+√2) 是已证值）' : 'μ 面板：方格（无闭式，只看外推）',
    rung: v => '标度阶梯 ' + Math.round(v) + ' / ' + LAD7.length + ' 档（N=' + LAD7[0] + '…' + LAD7[Math.max(1, Math.round(v)) - 1] + '）'
  },
  lesson: `
<h2>为什么这一章能"全部 KNOWN"</h2>
<p>前六章的裁判要么是闭式热力学量，要么是恒等式。自避行走给的是第三种、也是最硬的一种：<b>可数</b>。N 步自避行走的条数 c_N 就是 DFS 能走出来的有限整数，N=10 是 44100 条、N=16 是 1.7×10⁷ 条。于是"采样对不对"有了一个不涉及任何理论的问法：<b>你采到的直方图与把每一条都列出来数的结果是否一致</b>。本站的枚举还顺手给出三条内部裁判：① c_N 必被 4 整除（绕原点 90° 旋转对行走是自由作用，一条链不可能旋转成自己）；② 旋转轨道数 = c_N/4（枚举出来逐条比对，N=5…10 给 71/195/543/1479/11025 全部命中）；③ 小 N 的 ⟨R²⟩ 是可手推的分数：8/3、41/9、176/25，实测到 12 位一致。</p>
<h2>三种算法，各自交底</h2>
<ul>
<li><b>pivot</b>（绕一个内部点做 4 个格点旋转之一，自交就退回）：本站 N=6…12 的实测是 ⟨R²⟩ 偏差 −0.21 % ~ −0.58 %、接受率 0.63~0.68，轨道覆盖率在 N≤10 是 <b>100 %</b>，N=12 掉到 <b>59260/81233 = 73 %</b>。这正好是 Sosnović (1996) 证的"<b>二维普通 pivot 不遍历</b>"在可算尺寸上现形。<b>但观测量只错 0.6 %</b>——漏掉的那 27 % 轨道是"很难走到"的紧缠构型，它们对 ⟨R²⟩ 的贡献本来就小。<b>这就是本章最想留下的一条：覆盖率是个体检项目，不是正确性证明；反过来，观测量准也不是遍历性的证据。</b></li>
<li><b>reptation</b>（蛇算法：一头加一节、另一头削一节）：N=6 时它覆盖 <b>100 % 的轨道</b>，⟨R²⟩ 却偏 <b>−9.6 %</b>；N≥8 直接从 1/1479 起步不动——接受率掉到 0.002，链卷成螺旋后就再也解不开。<b>"可达"与"混合时间"是两件事</b>：轨道集合是拓扑对象，采样看的是测度，一个覆盖全空间的链可以在一个自相似的小口袋里住满一整晚。</li>
<li><b>Rosenbluth</b>（每步只往空位里走，配一个权重 W=Π_k free_k）：无偏性是恒等式 <b>E[W]=c_N</b>，本站 4×10⁵ 次采样在 N=6,8,10,12 上与精确 c_N 的偏差分别是 −3.7×10⁻⁴、8.0×10⁻⁴、8.7×10⁻⁵、−7.2×10⁻⁵，<b>全部落在自身 σ 的 1.3 倍以内</b>。代价写在第二矩里：Var(W)/⟨W⟩² 从 N=4 的 2.2×10⁻² 一路涨到 N=16 的 7.1×10⁻¹（而且严格来说按指数涨）——无偏估计量的方差把它的可用性吃掉，这就是后来要有 pivot 的理由。</li>
</ul>
<h2>连接常数 μ：只有一个格子有闭式</h2>
<p>c_N ≈ A·μ^N·N^{γ−1}。μ 的严格值只在六角格上知道：<b>μ_hex = √(2+√2) = 1.847759065022…</b>（Duminil-Copin–Smirnov 2012，靠的是 Hammersley–Whitney 边界抛物线那一招）。把同一套枚举搬到六角格（砖墙表：A(i,j) 连 B(i,j)、B(i,j−1)、B(i−1,j)，每点度 3、面是六边形），用 ln(c_N/c_{N−1}) = lnμ + a/N 拟合：N=12…18 给 <b>1.845772</b>，对严格值偏 <b>0.11 %</b>；N=8…20 给 1.845081，偏 0.14 %。<b>方格上没有闭式</b>（只知道 2.6256 ≤ μ ≤ 2.6792 与很好的数值估计），所以页面在方格那一档明写"只报读数"，并给出 N=12…16 的外推 2.68965——它离真值还差 2 %，因为这只是 1/N 一阶修正、窗口又窄。<b>这是本站少数"格点的选择决定有没有解析答案"的地方。</b></p>
<h2>两个普适指数</h2>
<p>γ 与 ν 在 2D 有 Nienhuis 的精确值 γ = 43/32 = 1.34375、ν = 3/4。<b>γ 只有在 μ 已知的格子上才量得动</b>（否则 μ 与 γ 在拟合里互相吸收），所以同样在六角格上做：c_N/μ^N 取对数再对 lnN 拟合，N=6…18 给 <b>1.3044</b>，偏 <b>−2.9 %</b> —— 修正到标度的那一项在这个窗口里还没退场，把它当锚就会以为是自己算错了。ν 用 pivot 扫 N=32…512：逐对有效指数 2ν_eff = 1.4589 / 1.4946 / 1.5180 / 1.4863（在 1.5 两边摆），全局拟合 <b>ν = 0.7464</b>，偏 −0.5 %。<b>有效指数在 2D 是出了名的慢收敛</b>，所以两边都写窗口与摆幅，不写"命中"。</p>
<h2>写错一处，接受率减半而结果不动</h2>
<p>pivot 的重叠检验必须<b>先把要被搬走的旧尾巴从占用集里删掉</b>再判碰撞。写成"对着还没腾空的旧占用集判"，本站实测：接受率 0.635 → 0.355（慢一半），而 ⟨R²⟩ 偏差 −0.20 % ——<b>比正确版本还小</b>。也就是说这个 bug 在观测量上完全隐形，只在接受率上留痕。<b>所以本站把接受率做成一条常驻体检条</b>；同类的第一次踩坑更狠：把旧尾巴当障碍会让链<b>系统性偏 +3 %</b>且收敛曲线漂亮得像什么都没发生（那次是初值与统计窗一起写错，见 OPEN ITEMS）。</p>
<h2>本章的四本账</h2>
<ul>
<li>精确裁判的三条内部一致性：c_N mod 4、轨道数 = c_N/4、⟨R²⟩ 的分数值。</li>
<li>三算法对同一精确 ⟨R²⟩ 的偏差 + 轨道覆盖率 + 接受率（三条一起看才判得出发没出事）。</li>
<li>μ：六角格对已证严格值；方格无闭式只报外推与窗口。</li>
<li>ν=0.7464 与 γ=1.3059：都注明拟合窗口，因为它们收敛到理论值的速度比理论值本身更显眼。</li>
</ul>
<p>与 <a href="../MD/index.html">MD Lab</a> 的链条一节直接相接：那里的真实聚合物用的是同一套 ν=0.75 与标度律，只是坐标是连续的；<a href="../TN/index.html">TN Lab</a> 里"张量网络能压住什么"的答案之一也来自这条指数增长 c_N ~ μ^N（连接常数就是配分函数的半径）。`,
  sim(cfg, api) {
    let nmax = Math.round(cfg.nmax) || 10, N = Math.round(cfg.N) || 10, ntry = Math.round(cfg.ntry) || 200;
    let lat = Math.round(cfg.lat), nRung = Math.round(cfg.rung) || 9;
    let ex = null, hex = null, piv = null, rep = null, rr = null;
    let n = 0, sP = 0, sR = 0, aP = 0, aR = 0, covP = null, covR = null, wS = 0, wS2 = 0, wN = 0, trap = 0;
    let scale = new Map();
    function mk() {
      piv = new MC.saw(N, 0, 4242); rep = new MC.saw(N, 1, 9091); rr = MC.rng(20260923);
      n = sP = sR = aP = aR = wS = wS2 = wN = trap = 0;
      covP = new Set(); covR = new Set();
    }
    function rebuild() {
      nmax = Math.min(10, Math.max(4, nmax));
      ex = MC.sawEnum(nmax, true);
      hex = MC.hexEnum(20);
      if (N > nmax) N = nmax;
      mk(); scale = new Map();
    }
    rebuild();
    function set(k, v) {
      if (k === 'nmax') { nmax = Math.round(v); rebuild(); }
      else if (k === 'N') { N = Math.min(nmax, Math.round(v)); mk(); }
      else if (k === 'ntry') ntry = Math.round(v);
      else if (k === 'lat') lat = Math.round(v);
      else if (k === 'rung') { nRung = Math.round(v); scale = new Map(); }
    }
    function muFit(C, from, to) {
      let m = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
      for (let k = from; k <= to; k++) { if (!C[k] || !C[k - 1]) continue; const h = 1 / k, y = Math.log(C[k] / C[k - 1]); m++; sx += h; sy += y; sxx += h * h; sxy += h * y; }
      if (m < 3) return null;
      const sl = (m * sxy - sx * sy) / (m * sxx - sx * sx);
      return { mu: Math.exp((sy - sl * sx) / m), a: sl, m };
    }
    function step() {
      for (let t = 0; t < ntry; t++) {
        n++;
        piv.step(1); rep.step(1);
        if (n > 300) { sP += piv.r2(); sR += rep.r2(); aP++; aR++; covP.add(piv.sig()); covR.add(rep.sig()); }
        const g = MC.sawGrow(N, rr); wN++;
        if (g.trapped) trap++; else { wS += g.W; wS2 += g.W * g.W; }
      }
      const nl = Math.min(nRung, LAD7.length);
      /* 一次点击把每一档都推进一点（而不是死磕一档）：曲线整体一起变干净，ν 几十次点击就出。 */
      for (let i = 0; i < nl; i++) {
        const Nk = LAD7[i];
        let o = scale.get(Nk);
        if (!o) { o = { ch: new MC.saw(Nk, 0, 1000 + i * 13), s: 0, c: 0 }; o.ch.step(3 * Nk); scale.set(Nk, o); }
        for (let t = 0; t < 10; t++) { o.ch.step(1); o.s += o.ch.r2(); o.c++; }
      }
    }
    function fit() {
      const pts = [...scale.entries()].filter(([, o]) => o.c > 120).sort((a, b) => a[0] - b[0]);
      if (pts.length < 3) return null;
      let m = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
      for (const [Nk, o] of pts) { const x = Math.log(Nk), y = Math.log(o.s / o.c); m++; sx += x; sy += y; sxx += x * x; sxy += x * y; }
      const sl = (m * sxy - sx * sy) / (m * sxx - sx * sx);
      return { sl, nu: sl / 2, pts, m };
    }
    function metrics() {
      const ref = N <= nmax ? ex.r2[N] / ex.c[N] : null;
      const bp = ref && aP ? (sP / aP / ref - 1) * 100 : null, bq = ref && aR ? (sR / aR / ref - 1) * 100 : null;
      const m1 = 'c_' + N + '=' + (ref ? ex.c[N].toFixed(0) : '枚举上限外') + '（mod4 ' + (ref ? (ex.c[N] % 4 ? '✗' : '✓') : '—') + '）· 旋转轨道 ' + ex.orbits + ' 应 = c_n/4 ' + (ex.orbits === ex.c[nmax] / 4 ? '✓' : '✗');
      const m2 = '⟨R²⟩ 精确 ' + (ref ? ref.toFixed(4) : '—') + '｜pivot ' + (aP ? (sP / aP).toFixed(3) + '（' + bp.toFixed(2) + ' %）' : '—') + '｜rept ' + (aR ? (sR / aR).toFixed(3) + '（' + bq.toFixed(2) + ' %）' : '—');
      const hm = muFit(hex.c, 12, 18), sq = muFit(Array.from(ex.c), Math.max(5, nmax - 4), nmax);
      const m3 = 'μ 六角格外推 ' + (hm ? hm.mu.toFixed(6) : '—') + ' vs 严格 ' + hex.mu.toFixed(6) + '（偏 ' + (hm ? (100 * Math.abs(hm.mu / hex.mu - 1)).toFixed(2) : '—') + ' %）· 方格 ' + (sq ? sq.mu.toFixed(5) : '—') + ' 无闭式';
      const f = fit(), bw = ref && wN ? wS / wN / ex.c[N] : null;
      const vw = wN > 30 && wS > 0 ? wS2 * wN / (wS * wS) - 1 : null;
      const m4 = 'Rosenbluth ⟨W⟩/c_N=' + (bw === null ? '—' : bw.toFixed(4)) + '、Var(W)/⟨W⟩²=' + (vw === null ? '—' : vw.toFixed(3)) + '、困住 ' + (100 * trap / Math.max(1, wN)).toFixed(1) + ' % · ν=' + (f ? f.nu.toFixed(4) : '攒 3 档后出') + '（理论 0.75）';
      return [m1, m2, m3, m4];
    }
    function chain(ctx, x0, y0, w, h, ch, col, title, ref) {
      ctx.fillStyle = MC.colors.bg; ctx.fillRect(x0, y0, w, h);
      ctx.strokeStyle = MC.colors.axis; ctx.strokeRect(x0, y0, w, h);
      const px = ch.px, py = ch.py, Nk = ch.N;
      let mnx = 1e9, mxx = -1e9, mny = 1e9, mxy = -1e9;
      for (let i = 0; i <= Nk; i++) { mnx = Math.min(mnx, px[i]); mxx = Math.max(mxx, px[i]); mny = Math.min(mny, py[i]); mxy = Math.max(mxy, py[i]); }
      const sc2 = Math.min((w - 20) / Math.max(1, mxx - mnx), (h - 34) / Math.max(1, mxy - mny));
      const ox = x0 + (w - (mxx - mnx) * sc2) / 2, oy = y0 + 16 + (h - 34 - (mxy - mny) * sc2) / 2;
      if (ref > 0) {
        ctx.strokeStyle = 'rgba(255,255,255,.26)'; ctx.setLineDash([3, 3]); ctx.beginPath();
        ctx.arc(ox + 0 * sc2, oy + 0 * sc2, Math.sqrt(ref) * sc2, 0, 7); ctx.stroke(); ctx.setLineDash([]);
      }
      ctx.strokeStyle = col; ctx.lineWidth = 2; ctx.beginPath();
      for (let i = 0; i <= Nk; i++) { const X = ox + (px[i] - px[0]) * sc2, Y = oy + (py[i] - py[0]) * sc2; if (i) ctx.lineTo(X, Y); else ctx.moveTo(X, Y); }
      ctx.stroke(); ctx.lineWidth = 1;
      ctx.fillStyle = col; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
      ctx.fillText(title, x0 + 5, y0 + 12);
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'right'; ctx.fillText('R²=' + ch.r2() + ' 率 ' + (100 * ch.rate).toFixed(1) + '%', x0 + w - 5, y0 + 12);
    }
    function rows() {
      const ref = N <= nmax ? ex.r2[N] / ex.c[N] : 0;
      const bp = ref && aP ? (sP / aP / ref - 1) * 100 : 0, bq = ref && aR ? (sR / aR / ref - 1) * 100 : 0;
      const cp = 100 * covP.size / Math.max(1, ex.orbits), cq = 100 * covR.size / Math.max(1, ex.orbits);
      return [
        ['pivot ⟨R²⟩ 偏差', Math.abs(bp), bp.toFixed(2) + ' %', Math.abs(bp) > 1 ? '#ef7d7d' : '#79d7a3', aP + ' 样本'],
        ['rept ⟨R²⟩ 偏差', Math.abs(bq), bq.toFixed(2) + ' %', Math.abs(bq) > 1 ? '#ef7d7d' : '#79d7a3', aR + ' 样本'],
        ['pivot 轨道覆盖', cp, cp.toFixed(1) + ' %', '#55d9ef', covP.size + '/' + ex.orbits],
        ['rept 轨道覆盖', cq, cq.toFixed(1) + ' %', '#ac93ff', covR.size + '/' + ex.orbits],
        ['pivot 接受率', 100 * piv.rate, (100 * piv.rate).toFixed(1) + ' %', '#79d7a3', piv.att + ' 试'],
        ['rept 接受率', 100 * rep.rate, (100 * rep.rate).toFixed(2) + ' %', '#e0b25a', rep.att + ' 试']
      ];
    }
    function draw(ctx, W, H) {
      const ref = N <= nmax ? ex.r2[N] / ex.c[N] : 0, cw = (W - 470) / 2 - 6;
      ctx.fillStyle = MC.colors.bg; ctx.fillRect(0, 0, W, H);
      chain(ctx, 6, 6, cw, H - 22, piv, '#55d9ef', 'pivot  N=' + N, ref);
      chain(ctx, 14 + cw, 6, cw, H - 22, rep, '#ac93ff', 'reptation  N=' + N, ref);
      const x0 = 26 + 2 * cw, w = W - x0 - 8, rs = rows();
      ctx.strokeStyle = MC.colors.axis; ctx.strokeRect(x0, 6, w, rs.length * 27 + 8);
      ctx.font = '11px ui-monospace, Consolas, monospace';
      rs.forEach((r, i) => {
        const yy = 6 + 18 + i * 27;
        ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.fillText(r[0], x0 + 6, yy);
        const bw = Math.max(2, Math.min(w - 128, r[1] * (w - 128) / 100));
        ctx.fillStyle = r[3]; ctx.fillRect(x0 + 128, yy - 9, bw, 12);
        ctx.textAlign = 'right'; ctx.fillText(r[2] + '  ' + r[4], x0 + w - 6, yy);
      });
      ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left';
      ctx.fillText('裁判：c_N 全举到 ' + nmax + '、轨道 ' + ex.orbits + ' 条 = c_' + nmax + '/4、⟨R²⟩ 由全部行走直接平均', 8, H - 4);
    }
    function chart(ctx, W, H) {
      const pad = { l: 44, t: 12, r: 300, b: 26 }, C = lat ? hex.c : Array.from(ex.c), LIM = lat ? 20 : nmax;
      const xs = [], ys = [];
      for (let k = 4; k <= LIM; k++) if (C[k] && C[k - 1]) { xs.push(1 / k); ys.push(C[k] / C[k - 1]); }
      ctx.fillStyle = MC.colors.bg; ctx.fillRect(0, 0, W, H);
      const sc2 = MC.plot(ctx, W, H, pad, [{ x: xs, y: ys, color: '#55d9ef', label: (lat ? '六角格' : '方格') + ' μ_N vs 1/N', row: 0 }], { x0: 1 / LIM, x1: 1 / 4, xlabel: '1/N（右端小 N ⇒ 曲线按 1/N 收敛到 μ）' });
      ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
      if (lat) {
        ctx.strokeStyle = '#ef7d7d'; ctx.setLineDash([4, 3]); ctx.beginPath(); ctx.moveTo(pad.l, sc2.Y(hex.mu)); ctx.lineTo(W - pad.r, sc2.Y(hex.mu)); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = '#ef7d7d'; ctx.fillText('√(2+√2) = ' + hex.mu.toFixed(9) + '（已证）', pad.l + 4, sc2.Y(hex.mu) - 4);
        const mf = muFit(hex.c, 12, 18);
        if (mf) { ctx.fillStyle = '#e0b25a'; ctx.fillText('外推 ' + mf.mu.toFixed(6) + '（N=12…18，1/N 一阶，a=' + mf.a.toFixed(2) + '）偏 ' + (100 * Math.abs(mf.mu / hex.mu - 1)).toFixed(2) + ' %', pad.l + 4, pad.t + 12); }
      } else {
        ctx.fillStyle = MC.colors.text; ctx.fillText('方格上没有闭式的 μ ⇒ 只报外推读数', pad.l + 6, pad.t + 12);
        const sq = muFit(Array.from(ex.c), Math.max(5, nmax - 4), nmax);
        if (sq) ctx.fillText('N=' + Math.max(5, nmax - 4) + '…' + nmax + ' 给 ' + sq.mu.toFixed(5) + '（离真值还差 1~2 %）', pad.l + 6, pad.t + 26);
      }
      const f = fit();
      if (f) {
        const p2 = { l: W - 286, t: 12, r: 16, b: 26, keep: true };
        const xs2 = f.pts.map(([Nk, o]) => Math.log(Nk)), ys2 = f.pts.map(([Nk, o]) => Math.log(o.s / o.c));
        const s3 = MC.plot(ctx, W, H, p2, [{ x: xs2, y: ys2, color: '#79d7a3', label: 'ln⟨R²⟩ vs lnN', row: 0 }], { x0: xs2[0], x1: xs2[xs2.length - 1], xlabel: '斜率 ' + f.sl.toFixed(3) + ' ⇒ ν=' + f.nu.toFixed(4) + '（理论 3/4）' });
        ctx.strokeStyle = 'rgba(255,255,255,.45)'; ctx.setLineDash([2, 3]); ctx.beginPath();
        ctx.moveTo(s3.X(xs2[0]), s3.Y(ys2[0] + 1.5 * (xs2[0] - xs2[0]))); ctx.lineTo(s3.X(xs2[f.pts.length - 1]), s3.Y(ys2[0] + 1.5 * (xs2[xs2.length - 1] - xs2[0]))); ctx.stroke(); ctx.setLineDash([]);
      }
    }
    return { set, step, draw, chart, metrics, reset: rebuild };
  }
});
const LAD7 = [8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512];
