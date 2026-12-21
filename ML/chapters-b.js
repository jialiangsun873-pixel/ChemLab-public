/* ML Lab 第 3-5 章：泛化与外推 / 辛神经网络 vs 通用映射 / 正规化流与熵下限 */

/* =========================================================================
   第 3 章 · 泛化、外推与闭式基线
   ========================================================================= */
const TGT3 = x => Math.tanh(2.5 * x) + 0.35 * Math.cos(2.8 * x);
const vecNrm = w => Math.sqrt(w.reduce((s, v) => s + v * v, 0));

ML.register(3, {
  eyebrow: '第 3 章 · 泛化',
  title: '训练误差越低，可能是记得越熟：学习曲线与外推灾难',
  intro: '同一批带噪数据、同一族多项式：阶数越高训练误差单调下降，而测试误差先降后升；一旦走出训练区间，高阶模型立刻飞出几个量级。本章把"偏差—方差"变成三条可复算的曲线，并用岭回归的闭式解给梯度下降一个锚。',
  demo: '多项式阶数 / 正则强度 / 数据量：训练、域内测试与外推的三条误差',
  caption: '上图：紫虚线 = 真函数，粉点 = 带噪训练数据（只在 |x|≤1），青线 = 当前岭回归拟合；琥珀竖线标出训练区边界，边界之外即外推。下图：阶数 d 扫遍 2…14 时的三条 log 误差曲线。',
  steps: 1,
  formats: {
    N: v => '训练点 N = ' + Math.round(v),
    deg: v => '多项式阶数 d = ' + Math.round(v),
    lam: v => 'λ = 10^' + v.toFixed(1),
    sig: v => '噪声 σ = 10^' + v.toFixed(1)
  },
  lesson: `
<h2>三本误差账，只有第一本模型自己能看见</h2>
<p>训练误差、域内测试误差、外推误差。用岭回归的好处是三者都能算得干净：解是闭式的，没有优化噪声来混淆"这是拟合能力问题还是没练够"。固定数据扫阶数会看到三条铁律：<b>训练误差随阶数单调不增</b>（子空间嵌套，d 阶模型是最优 d+1 阶模型的一个特例，不可能变差）；<b>测试误差先降后升</b>（偏差—方差）；<b>外推误差几乎总是最大</b>，而且从 d≈8 起呈指数式恶化。</p>
<h2>单调性是可以拿来查错的——但要对的量</h2>
<p>定理说的是<b>正则目标</b> <code>J(d) = ‖Xw−y‖² + λ‖w‖²</code> 随子空间嵌套单调不增：d+1 阶的可行集包含 d 阶的最优解（补一个零系数），所以最小值不可能变大。本站把它做成自检：扫一遍 d，取相邻两步 J 的最大相对上升，应当只有浮点噪声（实测 10⁻¹⁴）。若它变大，说明设计矩阵、求解器或数据流水线出了问题——这比"损失没降"更早、更准。</p>
<p>而<b>纯残差 RMSE 不满足这条单调性</b>，且这不是 bug：λ 一大，高阶解会宁可多丢一点残差、少花一点范数。实测 λ=10 时，d=2…14 扫描里纯残差的最大回升是 1.07×10⁻³，而同一条扫描的 J 仍然一步都没有上升——指标栏把这两个数并排放着。所以读学习曲线要先问"纵轴是被优化的量，还是我关心的量"：有正则项时它们从来不是一回事。第 5 章的训练/留出 NLL 与第 2 章的"力 RMSE vs 自洽残差"都是同一个陷阱的变体。范数那条自检则是严格的：λ 增大 ⇒ ‖w‖ 不增。</p>
<h2>正则项干什么：把系数请回来</h2>
<p>λ 的唯一作用是给 <code>XᵀX</code> 加 <code>λI</code>，于是 <code>‖w‖</code> 随 λ 单调下降（同样是可查的单调性），代价是引入偏差。所以"选 λ"不是玄学：域内测试误差对 λ 有一眼看得出的谷底，而外推误差的谷底通常在<b>更大</b>的 λ——如果你后面要外推，正则就要更强。这两条曲线同时给出两个答案，本章就报这两个。</p>
<h2>闭式基线的用处</h2>
<p>第 0、2 章里所有梯度下降都需要一个"标准答案"。线性模型提供了它：对二次损失，同一批数据上岭回归的（给定 λ 下的）训练误差不可能被任何线性模型打败；如果神经网络训练到最后比它差很多，先查学习率与数据缩放，别先怀疑模型族。</p>
<h2>这一章跟分子模拟的关系</h2>
<p>拟合势能面时"域外"不是抽象概念：键长拉伸到训练样本之外的概率虽小但非零，一次飞出的外推就足以让 MD 炸掉——这是 <a href="../AIMD/chapter-04.html">AIMD 第 4 章</a> 里"每次调用要多久"之外更要紧的"覆盖度"问题，也是生产代码里显式截断/边界检查存在的理由（<a href="../MD/index.html">MD Lab</a>）。采样一侧的对应物是 <a href="../TN/chapter-01.html">TN 站第 1 章</a> 的纠缠截断：χ 太小不是"不准"，而是系统性地把权重丢在你没看见的地方。</p>`,
  sim(cfg) {
    let xs = [], ys = [], w = null, N = 30, deg = 6, lam = 1e-4, sig = 3e-3, scDeg = [], scLam = [];
    const inTest = ML.linspace(-1, 1, 161), outTest = ML.linspace(-1.7, -1.03, 26).concat(ML.linspace(1.03, 1.7, 26));
    const grid = ML.linspace(-1.7, 1.7, 341);
    const eTrue = (ww, pts) => Math.sqrt(pts.reduce((s, x) => s + (evalPoly(ww, x) - TGT3(x)) ** 2, 0) / pts.length);
    const eFit = ww => Math.sqrt(xs.reduce((s, x, i) => s + (evalPoly(ww, x) - ys[i]) ** 2, 0) / xs.length);
    const fitAt = (d, l) => ML.ridge(polyDesign(xs, d), ys, l);
    function build() {
      N = Math.round(cfg.N); deg = Math.round(cfg.deg); lam = Math.pow(10, cfg.lam); sig = Math.pow(10, cfg.sig);
      const r = ML.rng(909); xs = []; ys = [];
      for (let i = 0; i < N; i++) { const x = -1 + 2 * (i + 0.5) / N; xs.push(x); ys.push(TGT3(x) + r.n() * sig); }
      w = fitAt(deg, lam);
      scDeg = []; scLam = [];
      /* 单调性只对"正则目标" J = ‖Xw−y‖² + λ‖w‖² 成立（子空间嵌套 ⇒ 最优值不增）。
         纯残差 RMSE 在 λ 很大时会随 d 上升：高阶解宁可多丢一点残差、少花一点范数。 */
      for (let d = 2; d <= 14; d++) { const ww = fitAt(d, lam); scDeg.push([d, eFit(ww), eTrue(ww, inTest), eTrue(ww, outTest), xs.length * eFit(ww) ** 2 + lam * vecNrm(ww) ** 2]); }      for (let e = -8; e <= 2.01; e += 0.5) { const ww = fitAt(deg, Math.pow(10, e)); scLam.push([e, eFit(ww), eTrue(ww, inTest), eTrue(ww, outTest), vecNrm(ww)]); }
    }
    build();
    return {
      set() { build(); },
      step() { },
      draw(ctx, W, H) {
        const YLO = -1.6, YHI = 2.2;
        const g = ML.plot(ctx, W, H, PAD, [
          { x: grid, y: grid.map(TGT3), color: C.purple, w: 1.8, dash: [6, 4], label: '真函数 tanh(2.5x)+0.35cos(2.8x)', row: 0 },
          { x: grid, y: grid.map(x => CLAMP(evalPoly(w, x), YLO, YHI)), color: C.cyan, w: 2.6, label: '岭回归 d=' + deg + ' λ=10^' + cfg.lam.toFixed(1) + '（出窗部分截断）', row: 1 },
          { x: [-1, -1], y: [YLO, YHI], color: C.amber, w: 1.2, dash: [3, 3], label: '训练区边界 |x| = 1（右侧重复一条）', row: 2 },
          { x: [1, 1], y: [YLO, YHI], color: C.amber, w: 1.2, dash: [3, 3] }
        ], { x0: -1.7, x1: 1.7, y0: YLO, y1: YHI, xlabel: 'x' });
        ML.dots(ctx, g.X, g.Y, xs.map((x, i) => [x, ys[i]]), C.pink, 3.2);
      },
      chart(ctx, W, H) {
        const d = scDeg.map(r => r[0]);
        ML.plot(ctx, W, H, CPAD, [
          { x: d, y: scDeg.map(r => Math.log10(Math.max(1e-16, r[1]))), color: C.cyan, w: 2.2, label: '训练 RMSE（λ 大时可回升）', row: 0 },
          { x: d, y: scDeg.map(r => Math.log10(Math.max(1e-16, r[2]))), color: C.green, w: 2.2, label: '域内测试 RMSE（先降后升）', row: 1 },
          { x: d, y: scDeg.map(r => Math.log10(Math.max(1e-16, r[3]))), color: C.red, w: 1.8, dash: [5, 4], label: '外推 RMSE', row: 2 }
        ], { x0: 2, x1: 14, xaxis: true, xlabel: '阶数 d · 纵轴 log₁₀ RMSE' });
      },
      metrics() {
        const tr = eFit(w), ti = eTrue(w, inTest), to = eTrue(w, outTest);
        let violD = 0, violR = 0;
        for (let i = 1; i < scDeg.length; i++) {
          violD = Math.max(violD, (scDeg[i][4] - scDeg[i - 1][4]) / Math.max(scDeg[i - 1][4], 1e-30));
          violR = Math.max(violR, scDeg[i][1] - scDeg[i - 1][1]);
        }
        let violN = 0;
        for (let i = 1; i < scLam.length; i++) violN = Math.max(violN, scLam[i][4] - scLam[i - 1][4]);
        let best = scLam[0], bestO = scLam[0];
        for (const s of scLam) { if (s[2] < best[2]) best = s; if (s[3] < bestO[3]) bestO = s; }
        return [
          '训练 ' + sci(tr) + ' · 域内测试 ' + sci(ti) + ' · 外推 ' + sci(to) + ' · 参数 ' + (deg + 1) + ' 个 / 数据 ' + N + ' 点',
          '‖w‖₂ = ' + vecNrm(w).toPrecision(4) + ' · 正规方程残差 ' + sci(ridgeResidual(polyDesign(xs, deg), ys, w, lam)) + '（闭式解自查）',
          '定理自检：J=‖Xw−y‖²+λ‖w‖² 随 d 最大相对上升 ' + sci(violD) + '（该是浮点噪声）· 纯残差最大上升 ' + sci(violR) + ' · ‖w‖ 随 λ 最大上升 ' + sci(violN),
          '域内最优 λ* = 10^' + best[0].toFixed(1) + '（测试 ' + sci(best[2]) + '）· 外推最优 λ* = 10^' + bestO[0].toFixed(1) + '（外推 ' + sci(bestO[3]) + '）· 当前外推/内插 = ' + (to / Math.max(ti, 1e-18)).toPrecision(3) + '×'
        ];
      }
    };
  }
});

/* =========================================================================
   第 4 章 · 辛神经网络 vs 通用映射
   ========================================================================= */
const V4 = q => 0.5 * q * q + 0.15 * q ** 4;         /* 教师：非谐振子，无量纲单位 */
const dV4 = q => q + 0.6 * q ** 3;
const kdk = dV => (q, p, dt) => { const p1 = p - 0.5 * dt * dV(q); const q1 = q + dt * p1; return [q1, p1 - 0.5 * dt * dV(q1)]; };
const TEACH4 = kdk(dV4);
function jacDet(map, q, p, dt, h) {
  const a = map(q, p, dt), bq = map(q + h, p, dt), bp = map(q, p + h, dt);
  return ((bq[0] - a[0]) / h) * ((bp[1] - a[1]) / h) - ((bq[1] - a[1]) / h) * ((bp[0] - a[0]) / h);
}
function ringPts(qc, pc, rad, n) {
  const pts = [];
  for (let i = 0; i < n; i++) { const a = 2 * Math.PI * i / n; pts.push([qc + rad * Math.cos(a), pc + 0.6 * rad * Math.sin(a)]); }
  return pts;
}
const shoelace = pts => { let s = 0; for (let i = 0; i < pts.length; i++) { const a = pts[i], b = pts[(i + 1) % pts.length]; s += a[0] * b[1] - b[0] * a[1]; } return 0.5 * Math.abs(s); };
function evolve(map, pts, dt, n) {
  let cur = pts.map(p => p.slice());
  for (let k = 0; k < n; k++) cur = cur.map(p => map(p[0], p[1], dt));
  return cur;
}
function orbit(map, q, p, dt, n) {
  const out = [];
  for (let k = 0; k < n; k++) { const r = map(q, p, dt); q = r[0]; p = r[1]; out.push([q, p]); }
  return out;
}

ML.register(4, {
  eyebrow: '第 4 章 · 学习积分器',
  title: '拟合得一样好，一个保面积一个不保：辛神经网络',
  intro: '把一步演化当成映射来学，通用网络能把单步误差压到很小，却同时把相体积压扁或吹胀——Liouville 定理被破坏，长时间轨道要么螺旋收缩要么飞走。把网络放进 kick-drift-kick 骨架，det J ≡ 1 就是构造保证的恒等式，与拟合好坏无关。',
  demo: '同一个教师的单步映射，两种学生：面积保持与轨道命运',
  caption: '紫虚线 = 教师（精确 Verlet）轨道；灰点线 = 教师演化后的相体积环（120 边形、最多 400 步，用作面积基准）；实线 = 当前学生映射的轨道与它的环。下图：沿教师轨道取 40 个状态量出的 log₁₀|det J − 1|。',
  steps: 2,
  formats: {
    which: v => ['通用 MLP 映射 [q,p] → [q′,p′]', '辛网络：学势能 + KDK 骨架'][Math.round(v)],
    hid: v => '隐层宽度 ' + Math.round(v),
    nstep: v => '演化 ' + Math.round(v) + ' 步（T = ' + (0.12 * Math.round(v)).toFixed(0) + '）'
  },
  lesson: `
<h2>两种学"时间演化"的方式</h2>
<p>给定一个教师（本站用精确的 velocity Verlet 步），学生可以从两个方向逼近它。<b>通用映射</b>：网络吃 (q,p) 吐 (q′,p′)，直接最小化单步误差。<b>辛网络</b>：网络只学一个势能 V̂(q)，映射由固定的 kick-drift-kick 骨架拼出。后者的映射是两个严格辛剪切变换的复合，因此 <code>det J ≡ 1</code>——不是目标、不是正则项，是恒等式。</p>
<h2>为什么这件事在长时间尺度上要命</h2>
<p>哈密顿流保持相体积。一个 det J ≠ 1 的映射每步把体积乘一个不等于 1 的因子，n 步后是指数偏离：det J = 0.99 在 400 步后是 0.018，环面积缩到 1/55。这在单步指标上完全看不出来——通用映射的单步 RMS 误差甚至可以<b>更小</b>。这是"守恒 ≠ 正确"的反面：<b>逐点正确也不蕴含守恒</b>，而守恒一旦破了，误差会在时间上指数复利。同一个逻辑出现在 <a href="../AIMD/chapter-01.html">AIMD 第 1 章</a>（Euler 每一步都"合理"，轨道却向外螺旋）与 <a href="../AIMD/chapter-05.html">第 5 章</a>（Nosé–Hoover 的所谓守恒量并不守恒）。</p>
<h2>本站的对账方式</h2>
<ul>
<li><b>det J</b>：中心差分 h=10⁻⁶。辛学生的实测水平是 3.05×10⁻⁸——那是差分的地板（第 1 章的 U 形谷底），不是网络的误差；通用学生是 2.65×10⁻¹，而且它<b>训练得越好越接近 1</b>，却永远不会等于 1。两者相差 7 个量级（比值 8.7×10⁶），而图上看起来都是"拟合得不错"。</li>
<li><b>环面积</b>：120 边形，鞋带公式量 120 步前后的面积。注意<b>教师自己也不是 1.000000</b>，而且这一格的偏离能拆成两块可复算的部分：光是"把连续曲线用折线连接"就剩 <b>0.9995431</b>（闭式 n·sin(2π/n)/2π，n=120），再演 120 步之后教师/初值是 <b>0.995193</b>——细丝卷进去就会漏掉面积。所以面积一律<b>对教师取比</b>：辛学生 <b>0.997977</b>（守住了），通用学生 <b>0.158876</b>（每步乘一个 det J 因子，指数复利——这一档 det J<1 所以是塌陷；换个种子或把它训到 det J>1 就变成吹胀，复利这件事与方向无关）。</li>
<li><b>单步拟合误差</b>：两个学生都报——这是"拟合好 ≠ 结构对"的那一眼。</li>
<li><b>能量</b>：辛学生的 H(t) 有界振荡（二阶积分器），通用学生的 H 单调爬升或塌陷。</li>
</ul>
<h2>代价与适用边界</h2>
<p>辛骨架不是免费的：它强制了"可分离哈密顿量"这一结构。遇到耗散、约束、非完整力学就要换骨架（生成函数法、变分积分器）——但原则不变：<b>把你的模型写在真正守恒的那组变量上</b>。同样的思路见 <a href="../TN/chapter-03.html">TN 站第 3 章</a>：那里的二阶 Trotter 对分裂同样是辛的，所以误差只落在 dτ² 上，而不是落在守恒律上。</p>`,
  sim(cfg) {
    let gen = null, sym = null, hid = 8, nstep = 300, which = 0, epochs = 0, st = null;
    const DT = 0.12, r = ML.rng(77), NB = 80;
    const batch = [];
    for (let i = 0; i < NB; i++) batch.push([(r.u() * 2 - 1) * 1.6, (r.u() * 2 - 1) * 1.6]);
    const symBatch = ML.linspace(-1.75, 1.75, 40).map(q => [q]);
    const genMap = (q, p) => { const o = gen.predict([q, p]); return [o[0], o[1]]; };
    const symMap = (q, p, dt) => kdk(x => sym.predict1(x)[1])(q, p, dt);
    function stats(full) {
      let eg = 0, es = 0;
      for (const [q, p] of batch) {
        const t = TEACH4(q, p, DT), a = genMap(q, p, DT), b = symMap(q, p, DT);
        eg += (a[0] - t[0]) ** 2 + (a[1] - t[1]) ** 2; es += (b[0] - t[0]) ** 2 + (b[1] - t[1]) ** 2;
      }
      eg = Math.sqrt(eg / batch.length); es = Math.sqrt(es / batch.length);
      let dg = 0, ds = 0;
      for (const q of [-1.4, -0.6, 0.2, 1.1]) for (const p of [-1.2, -0.3, 0.4, 1.3]) {
        dg = Math.max(dg, Math.abs(jacDet(genMap, q, p, DT, 1e-6) - 1));
        ds = Math.max(ds, Math.abs(jacDet(symMap, q, p, DT, 1e-6) - 1));
      }
      const H = k => 0.5 * k[1] * k[1] + V4(k[0]);
      const nst = Math.max(1, nstep);
      const og = orbit(genMap, 1.05, 0, DT, nst), os = orbit(symMap, 1.05, 0, DT, nst), ot = orbit(TEACH4, 1.05, 0, DT, nst);
      const out = {
        eg, es, dg, ds, og, os, ot,
        H0: H([1.05, 0]), Hg: H(og[nst - 1]), Hs: H(os[nst - 1]), Ht: H(ot[nst - 1])
      };
      /* 环只演到 120 步：再多，120 边形的弦近似误差就会盖过被测量本身（教师的面积也会漂）。
         即便如此，面积仍以"教师"为基准比较——两者共享同一套近似，误差相消。 */
      if (!full && st) return Object.assign(out, { A0: st.A0, Ag: st.Ag, As: st.As, At: st.At, rg: st.rg, rs: st.rs, rt: st.rt, RSTEP: st.RSTEP });
      const RSTEP = Math.min(nst, 120), r0 = ringPts(1.05, 0, 0.42, 120);
      const rt = evolve(TEACH4, r0, DT, RSTEP), rg = evolve(genMap, r0, DT, RSTEP), rs = evolve(symMap, r0, DT, RSTEP);
      return Object.assign(out, { A0: shoelace(r0), Ag: shoelace(rg), As: shoelace(rs), At: shoelace(rt), rg, rs, rt, RSTEP });
    }
    function make() {
      hid = Math.round(cfg.hid); which = Math.round(cfg.which); nstep = Math.round(cfg.nstep);
      gen = new ML.MLP([2, hid, hid, 2], 31); sym = new ML.MLP([1, hid, hid, 1], 41);
      epochs = 0;
    }
    function train() {
      gen.fit(batch, x => TEACH4(x[0], x[1], DT), 0.02);
      sym.fit(symBatch, x => [V4(x[0])], 0.02);
      epochs++;
    }
    function rebuild() { make(); for (let i = 0; i < 320; i++) train(); st = stats(true); }
    rebuild();
    let ticks = 0;
    return {
      set() { rebuild(); },
      step() { train(); st = stats(++ticks % 12 === 0); },
      draw(ctx, W, H) {
        const useG = which === 0, CL = 3.2;
        const cx = v => CLAMP(v, -CL, CL), cy = v => CLAMP(v, -CL, CL);
        const T = useG ? st.og : st.os, R = (useG ? st.rg : st.rs), AR = (useG ? st.Ag : st.As) / st.At;
        ML.plot(ctx, W, H, PAD, [
          { x: st.ot.map(p => cx(p[0])), y: st.ot.map(p => cy(p[1])), color: C.purple, w: 1.6, dash: [6, 4], label: '教师轨道（精确 Verlet）', row: 0 },
          { x: st.rt.map(p => cx(p[0])).concat([cx(st.rt[0][0])]), y: st.rt.map(p => cy(p[1])).concat([cy(st.rt[0][1])]), color: C.text, w: 1.1, dash: [2, 3], label: '教师的相体积环（面积基准，' + st.RSTEP + ' 步）', row: 1 },
          { x: T.map(p => cx(p[0])), y: T.map(p => cy(p[1])), color: useG ? C.amber : C.green, w: 2.4, label: (useG ? '通用映射' : '辛网络') + '轨道', row: 2 },
          { x: R.map(p => cx(p[0])).concat([cx(R[0][0])]), y: R.map(p => cy(p[1])).concat([cy(R[0][1])]), color: C.cyan, w: 2.2, label: (useG ? '通用映射' : '辛网络') + '的环 · 面积/教师 = ' + AR.toPrecision(4) + '（出窗截断）', row: 3 }
        ], { x0: -CL, x1: CL, y0: -CL, y1: CL, xlabel: 'q（p 同尺度）· 无量纲单位 · 轨道 T = ' + (DT * nstep).toFixed(0) });
      },
      chart(ctx, W, H) {
        const xs = [], yg = [], ys = [];
        for (let i = 0; i < 40; i++) {
          const k = st.ot[Math.min(st.ot.length - 1, Math.round(i * (st.ot.length - 1) / 39))];
          xs.push(i);
          yg.push(Math.log10(Math.max(1e-18, Math.abs(jacDet(genMap, k[0], k[1], DT, 1e-6) - 1))));
          ys.push(Math.log10(Math.max(1e-18, Math.abs(jacDet(symMap, k[0], k[1], DT, 1e-6) - 1))));
        }
        ML.plot(ctx, W, H, CPAD, [
          { x: xs, y: yg, color: C.amber, w: 2.2, label: '通用映射 log₁₀|det J − 1|', row: 0 },
          { x: xs, y: ys, color: C.green, w: 2.2, dash: [5, 4], label: '辛网络（水平线 = 差分地板）', row: 1 }
        ], { x0: 0, x1: 39, xaxis: true, xlabel: '沿教师轨道的 40 个状态' });
      },
      metrics() {
        /* 参数量**从网络对象自己数**（ML/engine.js 的 params()），不再写闭式公式：
           原来这行是 2·hid²+3·hid+2 与 hid²+2·hid+1，默认档印出"参数 232 vs 121"，
           而 [2,hid,hid,2] 与 [1,hid,hid,1] 的真值是 162 vs 141（差 21，不是 111）。
           页面招牌数与引擎不一致，就是这一章要教的那件事本身。 */
        const npG = gen.params(), npS = sym.params();
        return [
          '单步映射 RMS：通用 ' + st.eg.toExponential(2) + ' · 辛 ' + st.es.toExponential(2) + '（' + epochs + ' 轮 · 参数 ' + npG + ' vs ' + npS + '）',
          'max|det J − 1|：通用 ' + st.dg.toExponential(2) + ' · 辛 ' + st.ds.toExponential(2) + '（辛的那条是差分的地板）',
          '环面积（对教师，' + st.RSTEP + ' 步 / 120 边形）：通用 ' + (st.Ag / st.At).toPrecision(6) + ' · 辛 ' + (st.As / st.At).toPrecision(6) + ' · 教师/初值 ' + (st.At / st.A0).toPrecision(6) + '（末项是弦近似本身）',
          '能量：初值 ' + st.H0.toFixed(4) + ' → 教师 ' + st.Ht.toFixed(4) + ' · 通用 ' + st.Hg.toFixed(4) + ' · 辛 ' + st.Hs.toFixed(4)
        ];
      }
    };
  }
});

/* =========================================================================
   第 5 章 · 正规化流：归一化、熵下限与过拟合探针
   ========================================================================= */
const LN2PI = Math.log(2 * Math.PI);
const HLN2PI = 0.5 * LN2PI;                    /* 一维归一化常数：½ln2π。d 维是 ½d·ln2π，不能照搬 */
const N1 = x => Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI);
const mixPdf = (x, mu) => 0.5 * N1(x - mu) + 0.5 * N1(x + mu);
function mixEntropy(mu) {                        /* −∫q ln q；mu=0 时须等于标准正态熵 */
  const g = ML.linspace(-14, 14, 6001), dx = g[1] - g[0];
  let s = 0;
  for (const x of g) { const p = mixPdf(x, mu); if (p > 1e-300) s -= p * Math.log(p) * dx; }
  return s;
}
/* 平面流：模型把数据坐标映到噪声坐标，p(x) = N(f(x))·f′(x) */
function planarMap(P, x) {
  const s = 0.5 * Math.tanh(P[0]), w = 0.5 * Math.tanh(P[1]);
  const sh = Math.tanh(w * x + P[2]);
  return { fx: x + s * sh, dfx: 1 + s * w * (1 - sh * sh) };
}
function planarNll1(P, x) { const m = planarMap(P, x); return 0.5 * m.fx * m.fx + HLN2PI - Math.log(m.dfx); }
function planarInv(P, u) {                       /* f′≥0.75 ⇒ 单调，二分 60 次到机器精度 */
  let lo = -40, hi = 40;
  for (let i = 0; i < 60; i++) { const m = 0.5 * (lo + hi); if (planarMap(P, m).fx < u) lo = m; else hi = m; }
  return 0.5 * (lo + hi);
}
function coupMap(P, z) {
  const lin = (a, b, x) => a + b * x, sc = n => 1.2 * Math.tanh(n), tr = n => 2 * Math.tanh(n);
  const s1 = sc(lin(P[0], P[1], z[1])), t1 = tr(lin(P[2], P[3], z[1]));
  const x1 = t1 + z[0] * Math.exp(s1);
  const s2 = sc(lin(P[4], P[5], x1)), t2 = tr(lin(P[6], P[7], x1));
  return { w: [x1, t2 + z[1] * Math.exp(s2)], logdet: s1 + s2 };
}
function coupNll2(P, z) { const c = coupMap(P, z); return 0.5 * (c.w[0] * c.w[0] + c.w[1] * c.w[1]) + LN2PI - c.logdet; }
function coupInv(P, u) {                         /* 仿射耦合层的逆有闭式：先解 z2 再解 z1 */
  const lin = (a, b, x) => a + b * x, sc = n => 1.2 * Math.tanh(n), tr = n => 2 * Math.tanh(n);
  const s2 = sc(lin(P[4], P[5], u[0])), t2 = tr(lin(P[6], P[7], u[0]));
  const z2 = (u[1] - t2) * Math.exp(-s2);
  const s1 = sc(lin(P[0], P[1], z2)), t1 = tr(lin(P[2], P[3], z2));
  return [(u[0] - t1) * Math.exp(-s1), z2];
}
function drawData(kind, n, seed, mu, rho) {
  const s = [], rr = ML.rng(seed);
  for (let i = 0; i < n; i++) {
    if (kind === 0) s.push((rr.u() < 0.5 ? -mu : mu) + rr.n());
    else { const a = rr.n(), b = rr.n(); s.push([a, rho * a + Math.sqrt(1 - rho * rho) * b]); }
  }
  return s;
}

ML.register(5, {
  eyebrow: '第 5 章 · 生成模型',
  title: '正规化流：归一化是免费的，熵是下限，样本 NLL 会骗人',
  intro: '用可逆映射拟合概率分布。比较训练和留出数据的损失，看看模型能否预测新样本。',
  demo: '平面流（1 维双峰混合）与仿射耦合流（2 维相关高斯）',
  caption: '上图：1 维给目标密度（紫虚）、模型密度 N(f)·f′（青）与模型采样的直方点（粉）；2 维给模型 log p 的填充等值线与采样点。下图：训练/留出 NLL 随轮数，绿虚线 = 目标分布熵 H(q)。',
  steps: 6,
  formats: {
    which: v => ['1 维平面流 · 3 参数 · 目标 = 等权双峰混合', '2 维仿射耦合流 · 8 参数 · 目标 = 相关高斯'][Math.round(v)],
    mu: v => '双峰间距 μ = ' + v.toFixed(2) + '（σ=1）',
    rho: v => '相关系数 ρ = ' + v.toFixed(2),
    ns: v => '训练样本 ' + Math.round(v) + ' 个（留出 600 个）'
  },
  lesson: `
<h2>换元公式为什么值钱</h2>
<p>密度模型通常两头缺一样：VAE/GAN 给不出归一化密度，自回归给不出并行采样与精确潜变量。正规化流两样都给，代价是维护一个可逆映射和它的 log|det J|：<code>p(x) = N(f(x))·|det ∂f/∂x|</code>。因为 f 是逐层可微双射，这个 p <b>按构造积分为 1</b>。所以"∫p dz = 1"不是训练目标，而是代码正确性的检查项——本章把它放在第一个指标位（1 维用 8001 点网格、2 维用 161² 复合梯形求积）。算出来不是 1.000000，就说明 logdet 或归一化常数写错了。本站确实踩过这个：一维标准正态的常数是 ½ln2π=0.9189，代码里顺手写了二维用的 ln2π=1.8379，于是 ∫p 恒等于 <b>0.398942 = 1/√(2π)</b>——一个"看起来在正常训练"的模型，归一化检查 0.5 秒就抓住了它。这类常数错不会让损失变差，只会让你的熵、KL、温度全部偏移一个常数。</p>
<h2>两个解析锚</h2>
<ul>
<li><b>1 维</b>：目标 = 两个 σ=1 高斯的等权混合，间距 μ 可调。<b>μ=0 时目标就是标准正态</b>，恒等映射（参数全零）即最优，NLL 必须等于 ½ln(2πe)=1.4189385；混合密度熵用网格求积，μ=0 时应复现同一个数——顺带校验求积代码。μ 拉大后目标变双峰，<b>单个平面层做不到</b>（它的斜率被限制在 f′∈[0.75,1.25]），拟合误差可能增大：这不是没练够，是练到底也就那样。</li>
<li><b>二维</b>的目标是相关高斯分布。H = 1 + ln(2π) + ½ ln(1−ρ²)。改变样本数，观察留出损失与 H 的差值。</li>
</ul>
<h2>样本 NLL 可以低于真熵</h2>
<p>总体平均满足 <code>E[NLL] = H(q) + KL(q‖p) ≥ H(q)</code>。训练集和留出集都只有有限样本，两条曲线都可能低于 H。若训练损失持续下降而留出损失上升，再检查过拟合。参见 <a href="../AIMD/chapter-05.html">AIMD 第 5 章</a>。</p>
<h2>把性质写成恒等式，而不是写成损失项</h2>
<p>平面流的位移写成 <code>0.5·tanh(S)</code>、斜率写成 <code>0.5·tanh(W)</code>，于是 <code>f′ = 1 + s·w·sech² ≥ 0.75</code>：单调性由参数化保证，logdet 永远合法，训练不可能把映射推成不可逆。耦合层同理（scale = 1.2·tanh ⇒ e^s ∈ [0.30, 3.32]）。同样的思路见 <a href="../TN/chapter-02.html">TN 站第 2 章</a>（用厄米矩阵指数造幺正门，det=1 是恒等式）与 <a href="../AIMD/chapter-06.html">AIMD 第 6 章</a>（约束动力学里把守恒写进坐标选择）。<b>能写成恒等式的性质，就不要写成损失项。</b></p>`,
  sim(cfg) {
    let kind = 0, mu = 1.5, rho = 0, ns = 200, tr = [], te = [], trainer = null, t = 0;
    const histTr = new ML.History(320), histTe = new ML.History(320);
    function make() {
      kind = Math.round(cfg.which); mu = +cfg.mu; rho = +cfg.rho; ns = Math.round(cfg.ns);
      tr = drawData(kind, ns, 2024, mu, rho);
      te = drawData(kind, 600, 9931, mu, rho);
      trainer = new ML.Trainer(kind === 0 ? 3 : 8, () => new Array(kind === 0 ? 3 : 8).fill(0), 0.03);
      t = 0; histTr.clear(); histTe.clear();
    }
    const nllOf = (set, P) => { let s = 0; for (const z of set) s += kind === 0 ? planarNll1(P, z) : coupNll2(P, z); return s / set.length; };
    const targetH = () => kind === 0 ? mixEntropy(mu) : 1 + LN2PI + 0.5 * Math.log(1 - rho * rho);
    make();
    return {
      set() { make(); },
      step() {
        for (let k = 0; k < 2; k++) {
          const r = ML.rng(5000 + t);
          const bs = [];
          for (let i = 0; i < Math.min(64, ns); i++) bs.push(tr[Math.floor(r.u() * ns)]);
          trainer.step(bs, (tt, P, z) => kind === 0 ? ML.planarNll(tt, P, tt.input(z)) : ML.couplingNll(tt, P, [tt.input(z[0]), tt.input(z[1])]));
          t++;
        }
        histTr.push(nllOf(tr, trainer.init));
        histTe.push(nllOf(te, trainer.init));
      },
      draw(ctx, W, H) {
        const P = trainer.init;
        if (kind === 0) {
          const g = ML.linspace(-6, 6, 401);
          const mpts = g.map(x => [x, Math.exp(-planarNll1(P, x))]);
          const rr = ML.rng(31), smp = [], nb = 46, lo = -6, hi = 6, dx = (hi - lo) / nb;
          for (let i = 0; i < 1500; i++) smp.push(planarInv(P, rr.n()));
          const cnt = new Array(nb).fill(0);
          for (const s of smp) if (s > lo && s < hi) cnt[Math.floor((s - lo) / dx)]++;
          const gg = ML.plot(ctx, W, H, PAD, [
            { x: g, y: g.map(x => mixPdf(x, mu)), color: C.purple, w: 1.8, dash: [6, 4], label: '目标：等权双峰混合 μ = ' + mu.toFixed(2), row: 0 },
            { x: mpts.map(p => p[0]), y: mpts.map(p => p[1]), color: C.cyan, w: 2.6, label: '模型密度 N(f(x))·f′(x)', row: 1 },
            { x: cnt.map((c, i) => lo + (i + 0.5) * dx), y: cnt.map(c => c / (1500 * dx)), color: C.pink, w: 1.4, dash: [2, 2], label: '模型采样直方图（1500 点，反演用二分）', row: 2 }
          ], { x0: -6, x1: 6, y0: 0, xlabel: 'x' });
          void gg;
        } else {
          const n = 101, lo = -5, hi = 5, st2 = (hi - lo) / (n - 1);
          const v = new Float64Array(n * n);
          for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) v[j * n + i] = -coupNll2(P, [lo + i * st2, lo + j * st2]);
          const gc = ML.contour(ctx, W, H, PAD, { nx: n, ny: n, x0: lo, x1: hi, y0: lo, y1: hi, v },
            { vlabel: 'log p(x,y)', levels: [-6, -4, -2.5, -1.2], levelColor: 'rgba(230,240,255,.45)' });
          const rr = ML.rng(41), pts = [];
          for (let i = 0; i < 800; i++) pts.push(coupInv(P, [rr.n(), rr.n()]));
          ML.dots(ctx, gc.X, gc.Y, pts, C.pink, 1.6);
          ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.pink; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
          ctx.fillText('目标：相关高斯 ρ = ' + rho.toFixed(2) + ' · 粉点 = 模型闭式反演出的 800 个采样', W - PAD.r - 6, H - PAD.b - 4);
        }
      },
      chart(ctx, W, H) {
        const hh = targetH(), n1 = Math.max(10, histTe.data.length);
        ML.plot(ctx, W, H, CPAD, [
          { x: histTr.data.map((_, i) => i), y: histTr.data, color: C.cyan, w: 2.2, label: '训练 NLL（样本内，可低于 H）', row: 0 },
          { x: histTe.data.map((_, i) => i), y: histTe.data, color: C.amber, w: 2.2, label: '留出 NLL（有限样本）', row: 1 },
          { x: [0, n1], y: [hh, hh], color: C.green, w: 1.4, dash: [5, 5], label: '目标熵 H(q) = ' + hh.toFixed(5), row: 2 }
        ], { x0: 0, x1: n1, xaxis: true, xlabel: '更新次数（每次训练两轮） · NLL = −⟨log p⟩' });
      },
      metrics() {
        const P = trainer.init, hh = targetH();
        const a = histTr.data.length ? histTr.data[histTr.data.length - 1] : nllOf(tr, P);
        const b = histTe.data.length ? histTe.data[histTe.data.length - 1] : nllOf(te, P);
        let integ;
        if (kind === 0) {
          const g = ML.linspace(-16, 16, 8001), dx = g[1] - g[0];
          integ = g.reduce((s, x, i) => s + (i === 0 || i === g.length - 1 ? 0.5 : 1) * Math.exp(-planarNll1(P, x)) * dx, 0);
        } else {
          const n = 161, lo = -7, hi = 7, st2 = (hi - lo) / (n - 1);
          let s = 0;
          for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
            const wf = (i === 0 || i === n - 1 ? 0.5 : 1) * (j === 0 || j === n - 1 ? 0.5 : 1);
            s += wf * Math.exp(-coupNll2(P, [lo + i * st2, lo + j * st2]));
          }
          integ = s * st2 * st2;
        }
        let guard;
        if (kind === 0) { let mn = 1e9; for (let x = -14; x <= 14; x += 0.02) mn = Math.min(mn, planarMap(P, x).dfx); guard = 'min f′ = ' + mn.toFixed(4) + '（参数化下界 0.75 ⇒ 单调可逆）'; }
        else { let mx = 0; for (const z of te) mx = Math.max(mx, Math.abs(coupMap(P, z).logdet)); guard = 'max|logdet| = ' + mx.toFixed(4) + '（有界 ⇒ 训练不发散）'; }
        return [
          '∫p dz（网格求积）= ' + integ.toFixed(6) + '（1 维 8001 点 / 2 维 161² 复合梯形）',
          '训练 NLL ' + a.toFixed(5) + ' · 留出 NLL ' + b.toFixed(5) + ' · 目标熵 H = ' + hh.toFixed(6),
          '留出 − H = ' + (b - hh).toFixed(5) + ' · 训练 − H = ' + (a - hh).toFixed(5) + '（样本估计可为负）',
          guard + ' · 参数 ' + (kind === 0 ? 3 : 8) + ' 个 · ' + t + ' 轮 · 样本 ' + ns + ' 个'
        ];
      }
    };
  }
});
