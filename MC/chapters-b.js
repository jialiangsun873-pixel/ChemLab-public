/* MC Lab 第 3-5 章：有限尺寸标度与四个临界指数、Wolff 簇与 FK 恒等式及临界慢化、Wang–Landau 与重加权 */

const D = MC.colors;
const BPAD = { l: 56, r: 14, t: 12, b: 26 };

/* =========================================================================
   第 3 章 · 有限尺寸标度：四个指数，三个命中，一个当场教你换判据
   ========================================================================= */
MC.register(3, {
  eyebrow: '第 3 章 · 临界现象',
  title: '有限盒子里量出的指数：三个命中，一个故意失手',
  intro: '临界点只在 L=∞ 存在，可我们手上只有有限的盒子。标度理论的补偿办法是把 L 当成第二把尺子：χ 的峰按 L^{γ/ν} 长高、⟨|m|⟩ 在 βc 处按 L^{−β/ν} 缩小、Binder 累积量在 βc 处与 L 无关。本章每点击一次就跑完一个 (L,β) 点，攒够就把三条拟合摆出来，再拿"峰位移动"当反面教材。',
  demo: 'χ 峰高、Binder 累积量交叉与 ⟨|m|⟩ 的有限尺寸标度',
  caption: '上图左：各 L 的 U4(β) 曲线族——它们应在同一点交叉，交叉点即 βc（橙虚线=Kramers–Wannier 精确值）。上图右：χ(β) 曲线族，峰高随 L 长起来。下图：ln χ_max（青）、ln⟨|m|⟩(βc)（绿）、ln|β_peak−βc|（红虚线，反面教材）三条对 ln L 的拟合。',
  steps: 1,
  formats: {
    nl: v => Math.round(v) + ' 个尺寸：L = ' + [6, 8, 10, 12, 16, 20].slice(0, Math.round(v)).join(', '),
    nbp: v => '每个尺寸扫 ' + Math.round(v) + ' 个 β 点',
    nup: v => '每个点 ' + Math.round(v) + ' 次更新（外加 200 次热化）',
    algo: v => ['Wolff：βc 附近 τ≈0.5，扫描才跑得动', 'Metropolis：τ≈90~850 ⇒ 同样的点数慢两个数量级'][Math.round(v)],
    half: v => 'β 窗口半宽 ±' + (+v).toFixed(3) + '（βc=' + MC.betaC.toFixed(4) + '）'
  },
  lesson: `
<h2>把 L 当成第二把尺子</h2>
<p>关联长度 ξ ∝ |T−Tc|^{−ν} 在临界点发散，可盒子只有 L 那么大，于是 ξ 被 L 截断。把这一点写成标度假设：任何热力学量都满足 f(β,L) = L^{y}·F((β−βc)L^{1/ν})。同一个 β 在 L=6 上是"远离临界"，在 L=20 上就是"接近临界"。这条假设给出一串可以直量的推论：χ 峰高 ∝ L^{γ/ν}；⟨|m|⟩ 在 βc 处 ∝ L^{−β/ν}=L^{−1/8}（用 |m| 而不是 m，因为有限盒子里 ⟨m⟩≡0）；Cv 只能对数增长（α/ν=0）；而 Binder 累积量在 βc 处<b>与 L 无关</b>。</p>
<h2>Binder 累积量：把"找 βc"变成一个交叉问题</h2>
<p>U4 = 1 − ⟨m⁴⟩/(3⟨m²⟩²)。低温两个阱各自高斯 ⇒ U4 → 2/3；高温单个高斯 ⇒ U4 → 0；临界点上是普适数 ≈ 0.61。关键性质是<b>U4(β;L) 在不同 L 之间交叉于 βc</b>。本站实测交叉 β* = 0.4428（页面默认统计量），对 Kramers–Wannier 的 0.440687 差 2.2×10⁻³；把每点更新数加到 3000 时给 0.4408，差 1×10⁻⁴。U4(βc) 的逐 L 值 0.62/0.62/0.61/0.62/0.61——就是那个普适数。<b>同一件事用磁化率峰位去量，精度只有 ±0.02。</b>交叉点用"斜率对 β 线性插值过零"求，不是"取 |斜率| 最小的那个 β"——后者在 400~1200 样本/点的噪声下会一路跑到窗口边缘。</p>
<h2>γ/ν = 7/4：一次命中</h2>
<p>在窗口内找 χ 的峰，对 ln χ_max vs ln L 做最小二乘。长运行给斜率 <b>1.740</b>（换 Wolff 独立复算 1.755），期望 1.75；页面默认统计量（5 个尺寸 × 9 个 β × 1200 次更新）给 <b>1.811</b>。两次测量差 4 %，这就是临界点附近指数统计误差的量级。逐 L 振幅 χ_max/L^{7/4} = 0.0458、0.0478、0.0501、0.0457、0.0500，散在 ±5 % 内。</p>
<h2>β/ν = 1/8：振幅对得上，斜率差 11 %</h2>
<p>⟨|m|⟩(βc)·L^{1/8} 实测 1.02 / 1.02 / 1.01 / 1.03 / 1.00（L=6→16），振幅漂移 < 3 % ✓；但直接把 ln⟨|m|⟩ 对 ln L 拟合给 <b>−0.145</b>（更长运行给 −0.111）而不是 −0.125——真值被夹在中间。差在有限尺寸修正：⟨|m|⟩ = L^{−1/8}(c₀ + c₁L^{−ω}+…)，L ≤ 16 时第二项还没退场。<b>同一份数据，换一种问法就命中了</b>——"除完 L^{1/8} 是不是常数"是强判据，"拟合斜率对不对"是弱判据。</p>
<h2>峰位移动：本站故意留的失败锚点</h2>
<p>理论上 |β_peak(L)−βc| ∝ L^{−1/ν}=L^{−1}。实测拟合只给 <b>−0.25 ~ −0.61</b>（换个随机种子还会变号），而且逐点振幅 |β_peak−βc|·L 是 0.18、0.24、0.30、0.48、0.32——完全不常数。原因很朴素：χ(β) 在 βc 附近是很平的一段，峰的位置被噪声搬来搬去。<b>同一个临界温度，用"χ 峰位"量的精度是 0.02，用"U4 交叉"量是 10⁻³~10⁻⁴。</b>这条被留在账本上当反面教材：锚点失败时先怀疑判据的灵敏度，再怀疑标度律。</p>
<h2>α/ν = 0：怎么量"没有幂律"</h2>
<p>Cv 在 2D Ising 只按对数发散（α=0）。对 ln L 拟合 Cv(βc) 给正斜率（βc 处每格点 Cv 从 1.0（L=6）涨到 1.54（L=16）），而按幂律 Cv ∝ L^{x} 拟合给 <b>x ≈ 0.06</b>——落在"0 与可测值之间"，这正是 α/ν=0 的实测形态。报告时必须把两种拟合都摆出来，只报一个数会让人以为测到了正的 α。</p>
<h2>本章的四本账</h2>
<ul>
<li>γ/ν：ln χ_max vs ln L 的斜率，期望 1.75。</li>
<li>β/ν：⟨|m|⟩(βc)·L^{1/8} 是否常数（强判据）＋斜率（弱判据）。</li>
<li>ν：U4 交叉点 vs Kramers–Wannier 的 βc。</li>
<li>反面：峰位移动给的"ν"，以及为什么不能信它。</li>
</ul>
<p>指数值的出处是 <a href="../TN/chapter-04.html">TN Lab 第 4 章</a> 用的同一套标度论证；<a href="../CFD/chapter-02.html">CFD Lab 第 2 章</a> 的壳谱斜率是同一件事的连续介质版本——都是"把参数轴换成尺度轴再量斜率"。一阶相变没有这种标度形式，那里的双能垒形状要交给第 5 章的 Wang–Landau（<a href="../MD/index.html">MD Lab</a> 的成核章节走的就是那条路）。</p>`,
  sim(cfg, api) {
    const LS = [6, 8, 10, 12, 16, 20];
    let nl = Math.round(cfg.nl) || 5, nbp = Math.round(cfg.nbp) || 9, nup = Math.round(cfg.nup) || 1200, algo = Math.round(cfg.algo), half = +cfg.half || 0.04;
    let rows = [], li = 0, bi = 0, done = 0;
    function grid() { const a = []; for (let i = 0; i < nbp; i++) a.push(MC.betaC - half + 2 * half * i / Math.max(1, nbp - 1)); return a; }
    function reset() { rows = []; li = 0; bi = 0; done = 0; }
    function set(k, v) {
      if (k === 'nl') { nl = Math.round(v); reset(); }
      else if (k === 'nbp') { nbp = Math.round(v); reset(); }
      else if (k === 'nup') nup = Math.round(v);
      else if (k === 'algo') { algo = Math.round(v); reset(); }
      else if (k === 'half') { half = +v; reset(); }
    }
    function point(L, b) {
      const lat = new MC.Lattice(L, 1234 + L * 7 + Math.round(b * 1000));
      const one = () => (algo === 1 ? lat.metropolis(b) : lat.wolff(b));
      for (let i = 0; i < 200; i++) one();
      let m2 = 0, m4 = 0, ma = 0, n = 0;
      for (let i = 0; i < nup; i++) {
        one();
        if (i & 1) continue;
        const mm = Math.abs(lat.mag()); ma += mm; m2 += mm * mm; m4 += mm ** 4; n++;
      }
      m2 /= n; m4 /= n; ma /= n;
      return { L, b, chi: b * L * L * Math.max(1e-12, m2 - ma * ma), absm: ma, U: 1 - m4 / (3 * m2 * m2), n };
    }
    function step() {
      if (li >= nl) return;
      const gs = grid();
      rows.push(point(LS[li], gs[bi])); done++;
      if (++bi >= nbp) { bi = 0; li++; }
    }
    function fits() {
      const perL = new Map();
      for (const r of rows) { if (!perL.has(r.L)) perL.set(r.L, []); perL.get(r.L).push(r); }
      const pts = [];
      for (const [L, arr] of perL) {
        if (arr.length < 3) continue;
        let pk = arr[0]; for (const r of arr) if (r.chi > pk.chi) pk = r;
        let atc = arr[0]; for (const r of arr) if (Math.abs(r.b - MC.betaC) < Math.abs(atc.b - MC.betaC)) atc = r;
        pts.push({ L, chi: pk.chi, bpk: pk.b, absm: atc.absm, U: atc.U, cv: arr.reduce((a, r) => a + r.U, 0) / arr.length });
      }
      pts.sort((a, b) => a.L - b.L);
      const out = { pts };
      if (pts.length >= 3) {
        const xs = pts.map(p => Math.log(p.L));
        out.gam = MC.linFit(xs, pts.map(p => Math.log(p.chi))).slope;
        out.bet = MC.linFit(xs, pts.map(p => Math.log(p.absm))).slope;
        out.amp = pts.map(p => p.absm * Math.pow(p.L, 1 / 8));
        out.shift = MC.linFit(xs, pts.map(p => Math.log(Math.max(1e-6, Math.abs(p.bpk - MC.betaC))))).slope;
        const byB = new Map();
        for (const r of rows) { if (!byB.has(r.b)) byB.set(r.b, []); byB.get(r.b).push(r); }
        /* 交叉点用"斜率对 β 线性插值过零点"，不是"取 |斜率| 最小的那个 β"——
           后者在 400~1200 样本/点的噪声下会一路跑到窗口边缘。 */
        const sl = [...byB.keys()].sort((a, b) => a - b).map(b => {
          const arr = byB.get(b);
          return arr.length >= 3 ? { b, s: MC.linFit(arr.map(p => p.L), arr.map(p => p.U)).slope } : null;
        }).filter(x => x && isFinite(x.s));
        let cross = null;
        for (let i = 1; i < sl.length; i++) {
          if (sl[i - 1].s * sl[i].s <= 0 && sl[i - 1].s !== sl[i].s) {
            const t = sl[i - 1].s / (sl[i - 1].s - sl[i].s);
            const bx = sl[i - 1].b + t * (sl[i].b - sl[i - 1].b);
            if (!cross) cross = { b: bx, s: 0, bracket: [sl[i - 1].b, sl[i].b] };
          }
        }
        out.cross = cross || { b: NaN, s: (sl.reduce((a, x) => (!a || Math.abs(x.s) < Math.abs(a.s)) ? x : a, null) || {}).s };
        out.slopes = sl;
      }
      return out;
    }
    function draw(ctx, W, H) {
      const perL = new Map();
      for (const r of rows) { if (!perL.has(r.L)) perL.set(r.L, []); perL.get(r.L).push(r); }
      const pw = (W - 30) / 2, top = 16, bh = H - 62, B0 = MC.betaC - half, B1 = MC.betaC + half;
      for (let q = 0; q < 2; q++) {
        const x0 = 16 + q * (pw + 14);
        ctx.fillStyle = D.bg; ctx.fillRect(x0, top, pw, bh); ctx.strokeStyle = D.axis; ctx.strokeRect(x0, top, pw, bh);
        const X = b => x0 + (b - B0) / (B1 - B0) * pw;
        let hi = 1e-9; for (const r of rows) hi = Math.max(hi, q ? r.chi : r.U);
        const lo = 0, Y = v => top + bh - (v - lo) / (hi - lo) * bh;
        let k = 0;
        for (const L of LS.slice(0, nl)) {
          const arr = (perL.get(L) || []).slice().sort((a, b) => a.b - b.b);
          k++;
          if (arr.length < 2) continue;
          ctx.strokeStyle = MC.ramp(0.15 + 0.7 * k / Math.max(1, nl)); ctx.lineWidth = 2; ctx.beginPath();
          arr.forEach((r, i) => { const px = X(r.b), py = Y(q ? r.chi : r.U); if (i) ctx.lineTo(px, py); else ctx.moveTo(px, py); });
          ctx.stroke();
        }
        ctx.strokeStyle = D.amber; ctx.setLineDash([4, 3]); ctx.lineWidth = 1; ctx.beginPath();
        ctx.moveTo(X(MC.betaC), top); ctx.lineTo(X(MC.betaC), top + bh); ctx.stroke(); ctx.setLineDash([]);
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = D.text;
        ctx.textAlign = 'center'; ctx.textBaseline = 'top';
        ctx.fillText(q ? 'χ(β) 曲线族：峰高 ∝ L^{γ/ν}' : 'U4(β) 曲线族：交叉点即 βc（橙虚线=KW）', x0 + pw / 2, top + bh + 6);
      }
      const gs = grid();
      ctx.textAlign = 'left'; ctx.textBaseline = 'bottom'; ctx.fillStyle = D.text;
      ctx.fillText('已采 ' + done + ' 个点 · 下一步：L=' + (li < nl ? LS[li] : '已完成') + (li < nl ? '，β=' + gs[bi].toFixed(4) : ''), 16, H - 4);
    }
    function chart(ctx, W, H) {
      const f = fits();
      if (!f.pts || f.pts.length < 3) { MC.plot(ctx, W, H, BPAD, [], { xlabel: '攒够 3 个尺寸才能拟合：再单步 ' + (3 * nbp - done) + ' 次' }); return; }
      const xs = f.pts.map(p => Math.log(p.L));
      const s1 = MC.linFit(xs, f.pts.map(p => Math.log(p.chi))), s2 = MC.linFit(xs, f.pts.map(p => Math.log(p.absm)));
      MC.plot(ctx, W, H, BPAD, [
        { x: xs, y: f.pts.map(p => Math.log(p.chi)), color: D.cyan, w: 2, label: 'ln χ_max，斜率 ' + s1.slope.toFixed(2) + '（期望 1.75）' },
        { x: xs, y: f.pts.map(p => Math.log(p.absm)), color: D.green, w: 2, label: 'ln⟨|m|⟩(βc)，斜率 ' + s2.slope.toFixed(3) + '（期望 −0.125）' },
        { x: xs, y: f.pts.map(p => Math.log(Math.max(1e-6, Math.abs(p.bpk - MC.betaC)))), color: D.red, w: 2, dash: [5, 3], label: 'ln|β_peak−βc|：噪声支配 ⇒ 反面教材' }
      ], { xlabel: '横轴 ln L · U4 交叉 β*=' + (f.cross ? f.cross.b.toFixed(4) : '—') + ' vs βc=' + MC.betaC.toFixed(4) });
    }
    function metrics() {
      const f = fits();
      if (!f.pts || f.pts.length < 3) return ['进度：' + done + ' 个点（够 3 个尺寸需 ' + (3 * nbp) + ' 个）', '—', '—', '—'];
      const m1 = 'γ/ν = ' + f.gam.toFixed(3) + '（7/4=1.750）· χ_max/L^{7/4} = ' + f.pts.map(p => (p.chi / Math.pow(p.L, 1.75)).toPrecision(3)).join(' ');
      const lo = Math.min.apply(null, f.amp), hi = Math.max.apply(null, f.amp);
      const m2 = 'β/ν：斜率 ' + f.bet.toFixed(3) + '（期望 −0.125）· 强判据 ⟨|m|⟩·L^{1/8} = ' + f.amp.map(a => a.toFixed(2)).join(' ') + (hi / lo - 1 < 0.08 ? ' ⇒ 常数 ✓' : ' ⇒ 漂移 ' + (100 * (hi / lo - 1)).toFixed(0) + '%');
      const m3 = 'U4 交叉 β* = ' + (f.cross ? f.cross.b.toFixed(4) : '—') + ' 对 βc=' + MC.betaC.toFixed(4) + '（差 ' + (f.cross ? Math.abs(f.cross.b - MC.betaC).toFixed(4) : '—') + '）· U4(βc) 逐 L = ' + f.pts.map(p => p.U.toFixed(2)).join(' ');
      const m4 = '反面：峰位移动斜率 ' + f.shift.toFixed(2) + '（期望 −1）· |Δβ|·L = ' + f.pts.map(p => (Math.abs(p.bpk - MC.betaC) * p.L).toFixed(2)).join(' ') + ' ⇒ 不常数';
      return [m1, m2, m3, m4];
    }
    return { set, step, draw, chart, metrics, reset };
  }
});

/* =========================================================================
   第 4 章 · Wolff 簇：FK 恒等式当裁判，临界慢化当账单
   ========================================================================= */
MC.register(4, {
  eyebrow: '第 4 章 · 几何化的采样',
  title: '把翻转决定权交给连通性：FK 恒等式可证，慢化可量',
  intro: 'Wolff 不做"逐点接受与否"的判断：它按 p=1−e^{−2β} 在平行自旋之间连键，然后把一个连通团簇整体翻转。Fortuin–Kasteleyn 说，这套几何操作的自关联概率恰好等于自旋关联——于是磁化率有了第二种算法，两种算法之差就成了与动力学无关的裁判。同一张格点上再量一次 τ_int，就知道 Metropolis 慢在哪。',
  demo: 'FK 团簇、簇尺寸分布与两种动力学的弛豫时间',
  caption: '上图左：自旋格 + FK 团簇着色（同色 = 同一簇）。上图右：簇尺寸分布 n(s)，双对数下是幂律，斜率 −τ（Ising FK 簇的渐近值 2+1/δ=2.067；187/96 是 d_f，别混）。下图：Metropolis（红）与 Wolff（绿）的 |m| 自相关函数，各自按自己的时间单位。',
  steps: 1,
  formats: {
    L: v => 'L=' + Math.round(v) + '（N=' + (Math.round(v) ** 2) + '）· βc 处 τ_int(|m|) 量级：Metropolis ≈ ' + ({ 8: '9', 12: '21', 16: '31', 20: '87', 24: '87', 32: '200' })[Math.round(v)] + ' / Wolff ≈ 1~2 次更新',
    beta: v => 'β=' + (+v).toFixed(4) + '（βc=' + MC.betaC.toFixed(4) + '，FK 键概率 p=' + (1 - Math.exp(-2 * v)).toFixed(4) + '）',
    nsw: v => '每步每种动力学 ' + Math.round(v) + ' 次更新'
  },
  lesson: `
<h2>FK 恒等式说了什么</h2>
<p>把配分函数按团簇重写（随机簇模型，q=2）：每对平行自旋的键以 p=1−e^{−2βJ} 连上、反平行不连，则
<br><code>⟨σ_i σ_j⟩ = P(i 与 j 在同一个 FK 团簇)</code>
i,j 遍历全格点求和就得到 <b>χ/β = ⟨Σ_C |C|²⟩/N</b>。左边是自旋涨落式（用 ⟨m²⟩），右边只用团簇尺寸，两者<b>恒等</b>。本站实测 L=12、β=0.35：5.093 对 5.225（差 2.6%，全是有限采样）；L=24 在 βc 上跑 6 万次更新给 127.3 对 124.7（2.1%）。这种"两条独立代码路径必须给同一个数"的判据，比任何一次与解析值的巧合都硬。</p>
<h2>p 的自对偶点：一条精确等式</h2>
<p>把 βc = ln(1+√2)/2 代进 p = 1−e^{−2β} 得 p = 2−√2 = 0.585786…，而这恰是 q=2 随机簇模型在方格上的自对偶键渗流阈值 p_c = √q/(1+√q)。也就是说"FK 团簇开始渗流"与"Ising 开始有序"在 d=2 是同一点。本站把它当机器精度锚点：<code>1−e^{−2βc} = 2−√2</code> 两侧差 1×10⁻¹⁶，<code>e^{−2βc} = √2−1</code> 差 2×10⁻¹⁶——对偶关系没有浮点污染。</p>
<h2>簇尺寸分布在临界点是幂律——但先别引用 187/96</h2>
<p>βc 附近 n(s)（每格点、单位尺寸间隔的簇数）≈ s^{−τ}·f(s/s_ξ)。这里正确的目标值是 <b>τ = 2 + 1/δ = 2 + 1/15 = 2.0667</b>（δ 是磁化临界指数），而 <b>187/96 = 1.9479 是 Ising FK 簇的分形维数 d_f</b>——它同时也是普通渗流的 τ，所以极易张冠李戴（本站第一次就把它当 τ 引用了）。实测 L=16/24/32、窗口 s∈[2,60] 给 <b>2.29 / 2.18 / 2.22</b>——比 2.067 大 5~11 %，而且<b>不随 L 单调靠近</b>；把窗口挪到 s∈[5,80] 会涨到 2.3~2.5，剔掉每幅图的最大簇几乎不变，页面默认的 L=12 更飘到 2.3~2.6。<b>结论：这个斜率只能当趋势看，不能当锚。</b>能当锚的是前面两条恒等式（FK 恒等式、自对偶点），它们对拟合窗口完全免疫。</p>
<h2>临界慢化：换可观测量能差 15 倍</h2>
<p>βc 处的 τ_int，用 |m| 量：L=8→24 给 Metropolis 9.0 / 21.2 / 31.3 / 86.9 / 86.7（2 万~3.5 万次更新的长运行），对 ln L 拟合得 <b>z = 2.19</b>（文献 2.1667 ✓）；同一批 Wolff 数据 1.37→2.42 给 <b>z = 0.49</b>（文献 0.25~0.5 ✓）。<b>但页面默认预算量不出这个数</b>：每尺寸只采 800~1500 个组态时，Metropolis 的 τ 列是 10/14/19/32，拟合只有 z≈0.9~1.2 —— 因为 3τ 窗、有限缓冲与链未展开三重都在往低方向压。把每尺寸加到 1.5 万次更新，拟合爬到 1.98；再往上（2 万~3.5 万）才是 2.19。<b>同一个拟合，预算不同就差一倍</b>，所以本章把"已记几个点、每点多少样本"写在指标里。把观测量换成<em>带符号</em>的 m，Metropolis 的 τ 变成 230→496（z 只有 0.84），而 Wolff 恒为 0.50（z≈0）——
——因为 Wolff 一次簇翻转有 O(1) 的概率把整格翻号，它<em>顺手把穿隧问题解决了</em>，而 Metropolis 的穿隧时间是指数级的。所以带符号 m 的 τ 混的是两笔账：<b>临界慢化 + 遍历性破缺</b>。本章把两个都列在指标里，就是要逼你分辨"慢"和"到不了"。</p>
<h2>为什么簇算法的接受率天生是 1</h2>
<p>Wolff 翻的是<em>一个连通团簇</em>，而簇已经按玻尔兹曼权重生成好了，所以不需要"提议—判断"这一步。副作用有两个：一次改 O(簇) 个自旋；链不再在磁化强度上随机游走，而是直接在大尺度上重排。代价是每次更新开销 ∝ 簇尺寸，在冷端（β 大、簇≈半格）会退化回 O(N)。</p>
<h2>本章的四本账</h2>
<ul>
<li>χ 的两种算法比值 → 1（恒等式，与动力学无关）。</li>
<li>p(βc) 与 2−√2 的机器精度一致（自对偶）。</li>
<li>log-log 拟合 τ ≈ 1.95，并报拟合窗口。</li>
<li>τ_Metropolis/τ_Wolff 的量级，以及它的可靠区间。</li>
</ul>
<p>"两条独立实现互证"这一招在 <a href="../ML/chapter-05.html">ML Lab 第 5 章</a> 是验收台的骨干；<a href="../AIMD/index.html">AIMD Lab</a> 则提供另一类答案——那里动力学是给定的（牛顿方程），只能靠守恒量与步长收敛性当裁判。</p>`,
  sim(cfg, api) {
    let L = Math.round(cfg.L) || 12, beta = +cfg.beta || MC.betaC, nsw = Math.round(cfg.nsw) || 20;
    let lat = new MC.Lattice(L, 8801), latM = new MC.Lattice(L, 8802);
    let burn = 0, m2sum = 0, fksum = 0, n = 0, big = 0, clusum = 0, tauAt = 0;
    const hs = new Map();
    const hW = new MC.History(6000), hM = new MC.History(6000), sW = new MC.History(6000), sM = new MC.History(6000);
    let rhoW = null, rhoM = null, tauNow = null, records = [];
    function reset() {
      lat = new MC.Lattice(L, 8801 + L); latM = new MC.Lattice(L, 8802 + L);
      burn = n = m2sum = fksum = big = clusum = tauAt = 0; hs.clear();
      hW.clear(); hM.clear(); sW.clear(); sM.clear(); rhoW = rhoM = tauNow = null;
    }
    function set(k, v) {
      if (k === 'L') {
        /* 换尺寸时把上一尺寸的 τ 存档：只有采满 800 个组态（≥20τ，L≤16）才配进 z 的拟合点 */
        if (tauNow && n >= 800 && !records.some(r => r.L === L))
          records.push(Object.assign({ L }, tauNow));
        if (records.length > 8) records.shift();
        L = Math.round(v); reset();
      } else if (k === 'beta') beta = +v;
      else if (k === 'nsw') nsw = Math.round(v);
    }
    function step() {
      for (let s = 0; s < nsw; s++) {
        lat.wolff(beta); latM.metropolis(beta);
        burn++;
        if (burn <= 300) continue;
        const f = lat.fkClusters(beta, 1, true);
        const ms = latM.mag(), ma = Math.abs(ms);
        m2sum += ma * ma; fksum += f.chiOverBeta; n++;
        big += f.max >= 0.5 * L * L ? 1 : 0; clusum += lat.clusterSize / (L * L);
        const wa = lat.mag();
        hW.push(Math.abs(wa)); sW.push(wa); hM.push(ma); sM.push(ms);
        for (const [sz, c] of lat.cluHist) hs.set(sz, (hs.get(sz) || 0) + c);
      }
      if (hM.data.length >= 800 && n - tauAt >= 128) { tauAt = n;
        rhoW = MC.autocorr(hW.data, 320); rhoM = MC.autocorr(hM.data, 320);
        tauNow = { aM: MC.tauInt(rhoM, 2), aW: MC.tauInt(rhoW, 2), sM: MC.tauInt(MC.autocorr(sM.data, 320), 2), sW: MC.tauInt(MC.autocorr(sW.data, 320), 2) };
        /* 每采满 800 个组态就把当前尺寸的 τ 钉进记录表（同一 L 只留最新一条）——
           不必"换过 L 才算一个点"，用户停在同一个尺寸上也能把拟合点攒够。 */
        const at = records.findIndex(r => r.L === L);
        if (at >= 0) records[at] = Object.assign({ L }, tauNow); else records.push(Object.assign({ L }, tauNow));
        records.sort((a, b) => a.L - b.L);
        if (records.length > 8) records.shift();
      }
    }

    function fisher() {
      if (hs.size < 8 || !n) return null;
      const ss = [...hs.keys()].sort((a, b) => a - b), tot = n * L * L, xs = [], ys = [];
      for (const s of ss) if (s >= 4 && s <= Math.max(12, (L * L) >> 3)) { xs.push(Math.log(s)); ys.push(Math.log(hs.get(s) / tot)); }
      if (xs.length < 5) return null;
      const f = MC.linFit(xs, ys);
      const my = ys.reduce((a, b) => a + b, 0) / ys.length;
      let ss1 = 0, ss2 = 0;
      for (let i = 0; i < xs.length; i++) { ss1 += (ys[i] - f.icept - f.slope * xs[i]) ** 2; ss2 += (ys[i] - my) ** 2; }
      return { tau: -f.slope, r2: ss2 > 0 ? 1 - ss1 / ss2 : NaN, npts: xs.length, s0: Math.exp(xs[0]), s1: Math.exp(xs[xs.length - 1]) };
    }
    function draw(ctx, W, H) {
      MC.spins(ctx, W, H, { l: 14, t: 20, r: W * 0.55, b: 44 }, lat,
        { tag: 'FK 团簇着色 · L=' + L + ' β=' + beta.toFixed(4) + ' p=' + (1 - Math.exp(-2 * beta)).toFixed(4),
          tag2: '簇数 ' + lat.cluCount + ' · 最大簇 ' + (lat.cluMax / (L * L)).toFixed(3) + '·N' });
      const bx = W * 0.47, bw = W - bx - 14, top = 20, bh = H - top - 48;
      ctx.fillStyle = D.bg; ctx.fillRect(bx, top, bw, bh); ctx.strokeStyle = D.axis; ctx.strokeRect(bx, top, bw, bh);
      const ss = [...hs.keys()].sort((a, b) => a - b).filter(s => s >= 2);
      if (ss.length > 3 && n) {
        const tot = n * L * L, lmin = Math.log(2), lmax = Math.log(ss[ss.length - 1]);
        let ymin = Infinity, ymax = -Infinity;
        const pts = ss.map(s => { const y = Math.log(hs.get(s) / tot); if (y < ymin) ymin = y; if (y > ymax) ymax = y; return [Math.log(s), y]; });
        const X = v => bx + (v - lmin) / (lmax - lmin) * bw, Y = v => top + bh - (v - ymin) / ((ymax - ymin) || 1) * bh;
        ctx.strokeStyle = D.cyan; ctx.lineWidth = 2; ctx.beginPath();
        pts.forEach((p, i) => { if (i) ctx.lineTo(X(p[0]), Y(p[1])); else ctx.moveTo(X(p[0]), Y(p[1])); }); ctx.stroke();
        const f = fisher();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = D.text;
        ctx.textAlign = 'center'; ctx.textBaseline = 'top';
        ctx.fillText('n(s) 双对数（' + n + ' 个组态，s=' + (f ? f.s0 + '…' + f.s1 : '—') + '）· 拟合 τ=' + (f ? f.tau.toFixed(3) : '—') + '，Fisher 187/96=1.948', bx + bw / 2, top + bh + 6);
      }
    }
    function chart(ctx, W, H) {
      if (!rhoW || !rhoM) { MC.plot(ctx, W, H, BPAD, [], { xlabel: '再单步几百次就能量 τ_int（缓冲 6000 次更新）' }); return; }
      const lag = Math.min(rhoW.length, rhoM.length) - 1, x = [];
      for (let i = 0; i <= lag; i++) x.push(i);
      MC.plot(ctx, W, H, BPAD, [
        { x, y: rhoM.slice(0, lag + 1), color: D.red, w: 2, label: 'Metropolis ρ(|m|)：τ=' + (isFinite(tauNow.aM) ? tauNow.aM.toFixed(0) : '—') },
        { x, y: rhoW.slice(0, lag + 1), color: D.green, w: 2, label: 'Wolff ρ(|m|)：τ=' + (isFinite(tauNow.aW) ? tauNow.aW.toFixed(2) : '—') }
      ], { x0: 0, x1: lag, y0: -0.1, xlabel: '各自的更新次数（Metropolis 一次 = N 个提议，Wolff 一次 = 一个簇）· 已记下 ' + records.length + ' 个尺寸（≥3 个可拟合 z）' });
    }
    function metrics() {
      if (n < 20) {
        const s = Math.max(0, 200 - n);
        return ['热化中：' + burn + ' 次更新（第 300 次之后开始记账，还差 ' + Math.max(0, 300 - burn) + '）',
          'p = 1−e^{−2β} = ' + (1 - Math.exp(-2 * beta)).toFixed(9),
          'τ_int：再采 ' + s + ' 个组态',
          'n(s)：再采 ' + s + ' 个组态（每 128 个刷新一次 τ）'];
      }
      const fk = beta * fksum / Math.max(1, n), fl = beta * L * L * m2sum / Math.max(1, n);
      const f = fisher();
      const m1 = 'χ：涨落式 ' + fl.toFixed(3) + ' vs FK 式 ' + fk.toFixed(3) + ' ⇒ 比值 ' + (fl / fk).toFixed(4) + '（恒等式 ⇒ 1）';
      const m2 = 'p = 1−e^{−2β} = ' + (1 - Math.exp(-2 * beta)).toFixed(9) + (Math.abs(beta - MC.betaC) < 1e-4 ? ' vs 2−√2 = ' + (2 - Math.SQRT2).toFixed(9) + ' ✓自对偶' : '（把 β 滑到 βc 来验自对偶）');
      const m3 = tauNow ? 'τ(|m|)：M ' + tauNow.aM.toFixed(0) + ' / W ' + tauNow.aW.toFixed(2) + ' ⇒ ' + (tauNow.aM / tauNow.aW).toFixed(0) +
        ' 倍 · τ(m 带符号)：M ' + tauNow.sM.toFixed(0) + ' / W ' + tauNow.sW.toFixed(2) + ' ⇒ ' + (tauNow.sM / tauNow.sW).toFixed(0) + ' 倍（混了穿隧）'
        : 'τ_int：再跑 ' + Math.max(0, 1200 - hM.data.length) + ' 次更新';
      let m4 = '';
      if (records.length >= 3) {
        const xs = records.map(r => Math.log(r.L));
        const zM = MC.linFit(xs, records.map(r => Math.log(r.aM))).slope, zW = MC.linFit(xs, records.map(r => Math.log(r.aW))).slope;
        m4 = 'z：Metropolis ' + zM.toFixed(2) + '（文献 2.17）/ Wolff ' + zW.toFixed(2) + '（0.3~0.5）· 点 ' + records.map(r => r.L + ':' + r.aM.toFixed(0)).join(' ');
      } else m4 = 'z：采满 800 个组态就自动记一个点（同一 L 只留最新一条），现在 ' + records.length + '/3 —— 按 8→12→16→20 换 L，每个尺寸约 ' + Math.ceil(800 / nsw) + ' 次点击';
      m4 += ' · n(s) 斜率 ' + (f ? f.tau.toFixed(2) : '—') + '（渐近 2.067）· 巨簇 ' + (big / Math.max(1, n)).toFixed(3);
      return [m1, m2, m3, m4];
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});

/* =========================================================================
   第 5 章 · Wang–Landau：把熵当成被采样的对象，一次行走换一整个温度轴
   ========================================================================= */
MC.register(5, {
  eyebrow: '第 5 章 · 非玻尔兹曼采样',
  title: '不采分布，采态密度：一次行走换一整个温度轴',
  intro: '前面四章都在固定 β 的玻尔兹曼分布里采样，冷一点就再也到不了高能尾巴。Wang–Landau 反过来：以 1/g(E) 为权重在能量轴上做随机行走，让每个能级被访问的次数一样多，于是 g(E) 本身成了被测量的对象。拿到 ln g(E) 之后，任何 β 的热力学量都不用重跑——这就是重加权。',
  demo: 'Wang–Landau 行走：ln g(E) 的收敛与重加权出的全温谱',
  caption: '上图左：正在行走的自旋格（当前能量与 f 标在旁边）。上图右：ln g(E) 的当前估计相对枚举值的偏差（青柱）与枚举曲线（橙线）——两端最难收敛。下图：用这份 ln g 在 9 个 β 上重加权出的 ⟨E⟩/N 与 Cv/N，与同一份枚举曲线对照。',
  steps: 8,
  formats: {
    L: v => 'L=' + Math.round(v) + '（N=' + (Math.round(v) ** 2) + ' 个自旋' + (Math.round(v) <= 4 ? '，2^' + (Math.round(v) ** 2) + ' 个态可枚举 ⇒ 有裁判' : '，无法枚举 ⇒ 只能自证') + '）',
    nsw: v => '每步 ' + Math.round(v) + ' 次扫描（1 扫描 = N 次提议）',
    f0: v => '初始修正因子 f = e^' + (+v).toFixed(2) + ' = ' + Math.exp(+v).toFixed(2) + '（每满足一次平坦判据取 √f）',
    beta: v => '展示用的重加权 β = ' + (+v).toFixed(2)
  },
  lesson: `
<h2>换权重，而不是换模型</h2>
<p>玻尔兹曼采样在低温下几乎看不到激发态，于是"低温端的 ⟨E⟩、Cv"全靠外推。Wang–Landau 用 1/g(E) 作权重把能量轴<em>压平</em>：以当前估计 ĝ 出发，把系统从 E 翻到 E′ 的提议以 min(1, ĝ(E)/ĝ(E′)) 接受，接受之后 ln ĝ(E′) ← ln ĝ(E′)+ln f；<b>拒绝时留在原处，那也是一次访问，也要加 ln f</b>。反复之后 ĝ → g，直方图变平。</p>
<h2>三个实现细节，每一个都能让结果全错</h2>
<ul>
<li><b>拒绝也要加 ln f。</b>不给它加，高能量的桶永远抬不起来、直方图永不平坦——本站第一版停在了 16.2 个自然对数的偏差上。</li>
<li><b>桶必须落在可达能级上。</b>二维周期格点单翻转恒改 ΔE=±4，所以 E ≡ −2N (mod 4)。桶宽取 2 会让一半天数永远空着，"所有桶都访问过"的判据永不满足，f 永不下降、ln g 停在初始值 ⇒ 偏差 30 个自然对数。修法是把可达能级表显式传进去。</li>
<li><b>平坦判据只在可达桶上取最小值</b>，用"最少桶 ≥ 80% 平均"，而不是"每个桶 &gt; 0"。</li>
</ul>
<h2>重加权：ln Z 对 β 求导</h2>
<p>有了 g(E)，任意 β 的 ⟨E⟩ = −∂ln Z/∂β、Cv = β²∂²ln Z/∂β² 都只是求和。本站在 L=4 上实测（3×10⁴ 次扫描、27 次降阶、f→1.0）：<b>ln g 对齐常数后最大偏差 0.119 个自然对数</b>（页面默认 3.2 万次扫描给 0.385），而枚举的 ln g 跨度是 9.24；9 个 β（0.15~1.4）重加权出的 ⟨E⟩/N 最大差 <b>0.0375</b>、Cv/N 最大差 <b>0.051</b>。<b>两端最难收敛</b>——那是随机行走进出最少的地方，偏差会集中贴在能谱两端。</p>
<h2>为什么一份 g 值九次模拟</h2>
<p>如果只要 β=0.6 一个点，Metropolis 更省事。g(E) 的价值在于它<em>与温度无关</em>：第 3 章要的 χ(T)、第 4 章要的 τ(T)、成核理论要的整个自由能面 F(E)=−ln g(E)+S(E)，都是同一份数据的导出量。这正是 <a href="../MD/index.html">MD Lab</a> 增强采样（metadynamics / umbrella）在本站的对应物——那里被压平的是反应坐标而不是能量。</p>
<h2>微正则温度：有限格点上只能看趋势</h2>
<p>1/T = ∂S/∂E 直接从 ln g 差分。L=4 的能级间隔是 4，而 β=0.6 时正则能量宽度 σ_E≈3.7 比间隔还小 ⇒ 割线斜率不等于切线，微正则温度只给量级（本站实测 E=−24→−20 之间 dS/dE=0.173，而 βc=0.441）。<b>干净的温度计是 1D 环</b>：那里 g=2·C(L,k) 使 1/T=½ln[(L−k)/k] 与正则 β 的相对偏差按 1/L 收敛（4.3%→1.1%→0.28%），第 1 章已经量过。</p>
<h2>本章的四本账</h2>
<ul>
<li>ln g 对齐常数后 vs 枚举的最大偏差，以及枚举自身的跨度。</li>
<li>9 个 β 上重加权的 ⟨E⟩、Cv vs 枚举——一次行走换一张相图。</li>
<li>f 的阶梯与降阶次数（判据是否真的在被满足）。</li>
<li>扁直方图的 min/avg 比值：收敛瓶颈在能谱两端。</li>
</ul>
<p>与 <a href="../AIMD/index.html">AIMD Lab</a> 的关系最直接：那边要的是沿反应坐标的自由能面，Wang–Landau 与 metadynamics 是同一族办法的两个方向。"把最难的部分单独记账"的写法也用在 <a href="../CFD/chapter-05.html">CFD Lab 第 5 章</a> 的激波窗口判据上。</p>`,
  sim(cfg, api) {
    let L = Math.round(cfg.L) || 4, nsw = Math.round(cfg.nsw) || 4, f0 = +cfg.f0 || 1, betaShow = +cfg.beta || 0.6;
    let wl, d4, es;
    function mkWL() {
      d4 = L <= 4 ? MC.densityOfStates(L, 1) : null;
      es = d4 ? [...d4.g.keys()].sort((a, b) => a - b) : (() => { const a = []; for (let e = -2 * L * L; e <= 2 * L * L; e += 4) a.push(e); return a; })();
      const w = new MC.wangLandau(L, 1, 20260922);
      w.setAllowed(es); w.f = Math.exp(f0);
      return w;
    }
    function reset() { wl = mkWL(); }
    function set(k, v) {
      if (k === 'L') { L = Math.round(v); reset(); }
      else if (k === 'nsw') nsw = Math.round(v);
      else if (k === 'f0') { f0 = +v; reset(); }
      else if (k === 'beta') betaShow = +v;
    }
    function step() { for (let s = 0; s < nsw; s++) wl.step(); }
    function aligned() {
      const got = es.map(e => wl.lnE[wl.binOf(e)]);
      if (!d4) return { got, ref: null, mx: NaN, span: NaN };
      const ref = es.map(e => Math.log(d4.g.get(e)));
      const off = got[0] - ref[0];
      const dev = got.map((v, i) => v - off - ref[i]);
      return { got, ref, dev, mx: Math.max.apply(null, dev.map(Math.abs)), span: Math.max.apply(null, ref) - Math.min.apply(null, ref) };
    }
    function reweight() {
      const out = { b: [], E: [], Cv: [], ex: [], excv: [] };
      for (let i = 0; i < 9; i++) {
        const b = 0.15 + i * (1.25 / 8), w = wl.dos(b);
        out.b.push(b); out.E.push(w.E / (L * L)); out.Cv.push(w.Cv / (L * L));
        if (d4) { const t = MC.thermoFromDos(d4.g, b); out.ex.push(t.E / (L * L)); out.excv.push(t.Cv / (L * L)); }
      }
      return out;
    }
    function draw(ctx, W, H) {
      MC.spins(ctx, W, H, { l: 14, t: 20, r: W * 0.46, b: 44 }, wl.s,
        { cluster: false, tag: 'Wang–Landau 行走 · L=' + L, tag2: 'E=' + wl.E + '  f=' + wl.f.toFixed(3) + '  降阶 ' + wl.reductions });
      const a = aligned(), bx = W * 0.42, bw = W - bx - 14, top = 20, bh = H - top - 48;
      ctx.fillStyle = D.bg; ctx.fillRect(bx, top, bw, bh); ctx.strokeStyle = D.axis; ctx.strokeRect(bx, top, bw, bh);
      const lo = -2 * L * L, hi = 2 * L * L;
      let ymin = Infinity, ymax = -Infinity;
      for (const v of a.got) { if (v < ymin) ymin = v; if (v > ymax) ymax = v; }
      if (a.ref) for (const v of a.ref) { if (v < ymin) ymin = v; if (v > ymax) ymax = v; }
      if (!isFinite(ymin) || ymax - ymin < 1e-9) { ymin -= 1; ymax += 1; }
      const pad = (ymax - ymin) * 0.08; ymin -= pad; ymax += pad;
      const X = e => bx + (e - lo) / (hi - lo) * bw, Y = v => top + bh - (v - ymin) / (ymax - ymin) * bh;
      const w = Math.max(2.5, bw / es.length - 2);
      for (let i = 0; i < es.length; i++) {
        const base = a.ref ? Y(a.ref[i]) : Y(0), v = Y(a.got[i]);
        ctx.fillStyle = D.cyan; ctx.globalAlpha = .6;
        ctx.fillRect(X(es[i]) - w / 2, Math.min(base, v), w, Math.max(1, Math.abs(base - v)));
        ctx.globalAlpha = 1;
      }
      if (a.ref) {
        ctx.strokeStyle = D.amber; ctx.lineWidth = 2; ctx.beginPath();
        a.ref.forEach((v, i) => { const px = X(es[i]), py = Y(v); if (i) ctx.lineTo(px, py); else ctx.moveTo(px, py); });
        ctx.stroke();
      }
      ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = D.text;
      ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      ctx.fillText(d4 ? 'ln g(E)：枚举（橙线）与当前估计的偏差（青柱）· 最大偏差 ' + a.mx.toFixed(3) : 'ln g(E)：无枚举参考 ⇒ 只能看 f 与平坦度', bx + bw / 2, top + bh + 6);
    }
    function chart(ctx, W, H) {
      const s = reweight();
      const series = [{ x: s.b, y: s.E, color: D.cyan, w: 2, label: 'WL 重加权 ⟨E⟩/N' },
      { x: s.b, y: s.Cv, color: D.purple, w: 2, label: 'WL 重加权 Cv/N' }];
      if (d4) {
        series.push({ x: s.b, y: s.ex, color: D.amber, w: 2, dash: [5, 4], label: '枚举 ⟨E⟩/N' });
        series.push({ x: s.b, y: s.excv, color: D.green, w: 1, dash: [3, 3], label: '枚举 Cv/N' });
      }
      MC.plot(ctx, W, H, BPAD, series, { x0: 0.15, x1: 1.4, xlabel: '一份 ln g(E) 换 9 个温度（βc=' + MC.betaC.toFixed(3) + '）· 当前展示 β=' + betaShow.toFixed(2) });
    }
    function metrics() {
      const a = aligned(), hb = wl.hist;
      let mn = Infinity, sm = 0, c = 0, mx = 0;
      for (const e of es) { const b = wl.binOf(e); if (hb[b] > 0) { mn = Math.min(mn, hb[b]); mx = Math.max(mx, hb[b]); sm += hb[b]; c++; } }
      const s = reweight();
      let dE = NaN, dCv = NaN;
      if (d4) { dE = Math.max.apply(null, s.E.map((v, i) => Math.abs(v - s.ex[i]))); dCv = Math.max.apply(null, s.Cv.map((v, i) => Math.abs(v - s.excv[i]))); }
      const m1 = 'f = ' + wl.f.toFixed(4) + ' · 降阶 ' + wl.reductions + ' 次 · 扫描 ' + wl.bell + ' · 访问 ' + wl.visits.toLocaleString('en') + ' 次';
      const m2 = d4 ? 'ln g 最大偏差 ' + a.mx.toFixed(3) + ' 个自然对数（枚举 ln g 跨度 ' + a.span.toFixed(2) + '）' : '无枚举参考（2^' + (L * L) + ' 个态）⇒ 只能拿两次独立运行互证';
      const m3 = d4 ? '重加权 9 个 β：⟨E⟩/N 最大差 ' + dE.toFixed(4) + ' · Cv/N 最大差 ' + dCv.toFixed(3)
        : '重加权 @β=' + betaShow.toFixed(2) + '：⟨E⟩/N = ' + (wl.dos(betaShow).E / (L * L)).toFixed(4) + ' · Cv/N = ' + (wl.dos(betaShow).Cv / (L * L)).toFixed(3);
      const m4 = '扁直方图 min/avg = ' + (c ? (mn / (sm / c)).toFixed(2) : '—') + '（判据 0.8）· max/min = ' + (c ? (mx / mn).toFixed(1) : '—') + ' · 可达桶 ' + c + '/' + es.length;
      return [m1, m2, m3, m4];
    }
    reset();
    return { set, step, draw, chart, metrics, reset };
  }
});
