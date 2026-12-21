/* CFD Lab 第 0-2 章：不可压约束与谱精度、一维 Burgers 的精度与熵、二维湍流的能谱账 */

const C = CF.colors;
const PAD = { l: 56, r: 14, t: 14, b: 26 }, CPAD = { l: 52, r: 14, t: 12, b: 18 };
const sci = v => (isFinite(v) ? v.toExponential(2) : '—');
const CLAMP = (v, lo, hi) => (v < lo ? lo : v > hi ? hi : v);
const TAU = 2 * Math.PI;

/* =========================================================================
   第 0 章 · 门户：不可压是一句话的约束，谱方法是它的自然语法
   ========================================================================= */
CF.register(0, {
  eyebrow: '第 0 章 · 门户',
  title: '压力不是被算出来的，是被"投影"出来的',
  intro: '可压缩流体里压力是状态方程；不可压缩流体里 ∇·u=0 是一个约束，压力是维持这个约束的拉格朗日乘子。想清这一点，剩下的就只是"用多少个自由度、以什么精度把速度场装进去"：本站用涡量–流函数 + 傅里叶谱方法，于是一阶导数没有截断误差，而去混叠决定了守恒律还成不成立。',
  demo: '同一初值：谱方法 / 二阶差分 / 一阶差分的导数与 TG 衰减',
  caption: '上图：t=0 的涡量场 ω=2cos x cos y 的填充等值线与速度矢量。下图：ω 峰值随时间的三条衰减曲线（解析 e^{−2νt} 虚线、谱方法、二阶差分）——谱方法贴住解析，二阶差分的衰减率带 O(k²dx²) 修正。',
  steps: 2,
  formats: {
    nidx: v => '网格 ' + (16 << Math.round(v)) + '²（' + (16 << Math.round(v)) ** 2 + ' 个自由度 ·  FFT 需要 2 的幂）',
    nu: v => 'ν = 10^' + v.toFixed(2) + '（无量纲）',
    order: v => ['谱方法：∇² 乘 −k²（无截断误差）', '二阶差分：∇² 用 5 点模板（误差 ∝ dx²）'][Math.round(v)],
    init: v => ['Taylor–Green（ω∝ψ ⇒ 非线性项恒为 0，只测精度）', '多模场（三波相互作用开启 ⇒ 才能看守恒）'][Math.round(v)],
    deal: v => (+v ? '2/3 去混叠：开（看守恒）' : '2/3 去混叠：关（看守恒怎么崩）')
  },
  lesson: `
<h2>这门课要解决的两件事</h2>
<p>Navier–Stokes 方程只有一个非线性项，但它同时制造了两类困难。<b>其一是精度</b>：(u·∇)u 让解析解几乎不存在，于是我们离散它，然后立刻面对"误差有多大、往哪儿跑"。<b>其二是约束</b>：不可压条件 ∇·u=0 让压力失去自己的演化方程——它必须每一瞬间都刚好把速度场拉回无散度空间。这两件事分别对应本站的两套工具：谱方法（把精度做成恒等式）与涡量–流函数形式（把约束做成恒等式）。</p>
<h2>涡量–流函数：把 ∇·u=0 写成结构</h2>
<p>在二维周期域上取 u=∂ψ/∂y、v=−∂ψ/∂x，则 ∂u/∂x+∂v/∂y ≡ 0 <b>自动成立</b>——不是边界条件、不是投影步骤，是恒等式。剩下一个标量方程 ∂ω/∂t + J(ψ,ω) = ν∇²ω，其中 ω=−∇²ψ、J 是 Jacobian。压力彻底消失了：它的全部职责已经被"只保留无散度场"这件事吸收。这与 <a href="../ML/chapter-04.html">ML 站第 4 章</a> 的辛骨架、<a href="../TN/chapter-02.html">TN 站第 2 章</a> 的厄米生成幺正门是同一个思路——<b>能写成恒等式的性质，就不要写成损失项或投影步骤</b>。</p>
<h2>为什么用傅里叶而不是更聪明的差分</h2>
<p>周期域 + 光滑场 = 谱方法的主场：一阶导数乘 i·k，对带限数据是<b>精确</b>的（本站实测谱导数误差 1.0×10⁻¹⁴，而同一张 32×32 网格上的中心差分是 1.3×10⁻²——网格减半就涨 4 倍）。代价是所有运算都要过一遍 FFT，以及一个隐蔽的陷阱——非线性项是乘积，乘积会把谱撑到截止之外，混叠回来污染低波数。</p>
<h2>去混叠不是精度问题，是守恒问题</h2>
<p>把 2/3 规则关掉，速度看起来一样漂亮，但能量和拟涡性开始漂移：本站实测同一个初值下 ΔZ/Z 从 2×10⁻⁹ 涨到 1.2×10⁻⁴。原因是离散乘积的求和不再等于连续积分，Jacobian 的反对称性（∫ψJ(ψ,ω)=0、∫ωJ(ψ,ω)=0）被破坏——<b>而那两个恒等式正是湍流能量级串之所以存在的地基</b>。第 2 章会用到它们。</p>
<h2>本章的四本账</h2>
<ul>
<li>散度：max|∇·u| ——涡量形式应当给机器精度。</li>
<li>导数：谱 vs 二阶差分 vs 一阶差分对解析值的偏差，以及 dx 减半时误差的比值。</li>
<li>衰减：Taylor–Green 涡的 ω 峰值必须按 e^{−2νt} 走（非线性项恒为零，是精确解）。</li>
<li>守恒：无粘时 E 与 Z 的漂移——开去混叠时它只随 dt³ 走，关掉就崩。</li>
</ul>
<p>其余四站在哪：<a href="../QM/index.html">QM Lab</a> 给势能面，<a href="../AIMD/index.html">AIMD Lab</a> 给原子轨迹，<a href="../MD/index.html">MD Lab</a> 给系综，<a href="../ML/index.html">ML Lab</a> 给"用数据代替方程"的验收方法。本站是给连续介质做同一套纪律：湍流没有解析解，但守恒律有。</p>`,
  sim(cfg) {
    let N = 32, nu = 0.05, method = 0, dealias = 1, sim = null, t = 0;
    const peak = a => { let m = 0; for (const v of a) m = Math.max(m, Math.abs(v)); return m; };
    const log = new CF.History(240);
    /* 二阶差分的 ∇²（5 点模板）：对 mode (1,1) 给本征值 4[2−2cos h]/h² 略低于精确的 2，
       于是 TG 衰减变慢——误差是 O(dx²)，且 dx 减半时误差比恰好是 4。 */
    function fdLap(a, h) {
      const out = new Float64Array(N * N);
      for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
        const l = (i + N - 1) % N, r = (i + 1) % N, u = (j + N - 1) % N, d = (j + 1) % N;
        out[j * N + i] = (a[j * N + r] + a[j * N + l] + a[d * N + i] + a[u * N + i] - 4 * a[j * N + i]) / (h * h);
      }
      return out;
    }
    function derivErr(n) {                       /* ∂/∂x 的中心差分误差（铺满整个场，取最大） */
      const h = TAU / n;
      let e = 0;
      for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
        const x = TAU * i / n, y = TAU * j / n;
        const d2 = (2 * Math.cos(TAU * ((i + 1) % n) / n) * Math.cos(y) - 2 * Math.cos(TAU * ((i + n - 1) % n) / n) * Math.cos(y)) / (2 * h);
        e = Math.max(e, Math.abs(d2 + 2 * Math.sin(x) * Math.cos(y)));
      }
      return e;
    }
    function spectralDerivErr(n) {               /* 同一个函数、同一份网格，换成谱导数：这才是"无截断误差"的实测值 */
      const sp = new CF.Spectral(n), f = new Float64Array(n * n);
      for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) f[j * n + i] = 2 * Math.cos(TAU * i / n) * Math.cos(TAU * j / n);
      const d = sp.deriv(f, 0);
      let e = 0;
      for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) e = Math.max(e, Math.abs(d[j * n + i] + 2 * Math.sin(TAU * i / n) * Math.cos(TAU * j / n)));
      return e;
    }
    function activeVorticity(n) {                 /* 模数接近截止，乘积必然越界 ⇒ 混叠可见 */
      const w = new Float64Array(n * n);
      for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
        const x = TAU * i / n, y = TAU * j / n;
        w[j * n + i] = Math.sin(7 * x) * Math.cos(6 * y) + 0.6 * Math.sin(3 * x - 5 * y) + 0.3 * Math.cos(9 * (x + y));
      }
      return w;
    }
    let errCache = null, maskOn = null, maskOff = null, tlog = null, dtUsed = 0;
    function build() {
      N = 16 << Math.round(cfg.nidx); nu = Math.pow(10, cfg.nu); method = Math.round(cfg.order); dealias = Math.round(cfg.deal);
      errCache = [derivErr(N), derivErr(Math.max(8, N / 2)), spectralDerivErr(N)];   /* 只依赖 N：每帧重算会白吃掉一半帧预算 */
      sim = new CF.NS2D(N);
      maskOn = sim.sp.mask; maskOff = new Float64Array(N * N).fill(1);   /* 去混叠开关=换引用，别每步拷一遍掩膜 */
      tlog = new CF.History(240); tlog.push(0);            /* 容量必须与 log 同步，否则 240 次点击后两条曲线错开 */
      sim.set(Math.round(cfg.init) === 0 ? CF.tgVorticity(N, 1.0) : activeVorticity(N));
      t = 0; log.clear(); log.push(Math.log10(peak(sim.w)));
    }
    build();
    return {
      set() { build(); },
      step() {
        const h = TAU / N;
        /* 显式处理粘性项就有它自己的稳定条件，谱方法也不例外：最高活跃模是
           2/3 截止（关掉去混叠时是 Nyquist），不是"看起来温和"的格点尺度。
           dt 取格式上限的 0.8 倍，ν=1、N=128 时 5×10⁻⁴ 已经站在发散边缘上。 */
        const kcap = dealias ? sim.sp.k2max : 2 * (N / 2) * (N / 2);
        dtUsed = Math.min(2e-3, method === 0 ? 1.6 / (nu * kcap) : 0.2 * h * h / nu);
        sim.sp.mask = dealias ? maskOn : maskOff;
        for (let k = 0; k < 3; k++) {
          if (method === 0) sim.step(dtUsed, nu);
          else { const lap = fdLap(sim.w, h); for (let i = 0; i < N * N; i++) sim.w[i] += dtUsed * nu * lap[i]; }
          t += dtUsed;
        }
        sim.sp.mask = maskOn;
        log.push(Math.log10(Math.max(1e-16, peak(sim.w))));
        tlog.push(t);                                     /* 与 log 一一对应：一次点击一个点 */
      },
      draw(ctx, W, H) {
        const { u, v } = sim.velocity();
        CF.contour(ctx, W, H, PAD, { nx: N, ny: N, x0: 0, x1: TAU, y0: 0, y1: TAU, v: Float64Array.from(sim.w) }, {
          vlabel: '涡量 ω(x,y)', levels: [-1.2, -0.5, 0.5, 1.2],
          arrows: { fx: u, fy: v }, arrowStride: 4, arrowScale: 1.4, arrowColor: 'rgba(238,244,255,.85)',
          tag: ['谱方法', '二阶差分'][method] + ' · N=' + N + ' · ν=' + nu.toExponential(1) +
            ' · dt=' + dtUsed.toExponential(1) + ' · t=' + t.toFixed(3)
        });
      },
      chart(ctx, W, H) {
        const x = tlog.data.slice();
        const an = x.map(tt => Math.log10(Math.round(cfg.init) === 0 ? CF.tgAmplitude(1.0, nu, tt) : NaN));
        CF.plot(ctx, W, H, CPAD, [
          { x, y: log.data, color: method === 0 ? C.cyan : C.amber, w: 2.4, label: 'log₁₀ max|ω| 数值（去混叠' + (dealias ? '开' : '关') + '）', row: 0 },
          { x, y: an, color: C.purple, w: 1.6, dash: [6, 4], label: '解析 2A·e^{−2νt}（仅 TG 初值）', row: 1 }
        ], { xaxis: true, x0: 0, x1: Math.max(0.05, x.length ? x[x.length - 1] : 1), xlabel: 't' });
      },
      metrics() {
        const { u, v } = sim.velocity();
        const du = sim.sp.deriv(u, 0), dv = sim.sp.deriv(v, 1);
        let divm = 0; for (let i = 0; i < N * N; i++) divm = Math.max(divm, Math.abs(du[i] + dv[i]));
        const e2 = errCache[0], e2h = errCache[1], eS = errCache[2];
        const p = peak(sim.w), want = CF.tgAmplitude(1, nu, t), d = sim.diag(), isTG = Math.round(cfg.init) === 0;
        let sumE = 0; for (const [, val] of d.eshells) sumE += val;
        return [
          'max|∇·u| = ' + sci(divm) + '（不可压被写成恒等式）· 自由度 ' + (N * N) + ' 个',
          '∂/∂x 二阶差分误差：N=' + N + ' → ' + sci(e2) + ' · N/2 → ' + sci(e2h) + ' · 比值 ' + (e2h / e2).toFixed(2) + '（理论 4）；同一场的谱导数 ' + sci(eS),
          (isTG ? ['谱', '二阶差分'][method] + ' TG 峰值 ' + p.toFixed(8) + ' vs 解析 ' + want.toFixed(8) + ' · 相对偏差 ' + sci(p / want - 1)
            : '活跃场：无解析解可比 ⇒ 只能看守恒量；Z = ' + d.Z.toFixed(6) + ' · max|ω| = ' + p.toFixed(4)),
          'E = ' + d.E.toFixed(8) + ' · Σ_k E(k) = ' + sumE.toFixed(8) + '（Parseval 差 ' + sci(sumE - d.E) + '）· Z = ' + d.Z.toFixed(6)
        ];
      }
    };
  }
});

/* =========================================================================
   第 1 章 · 一维 Burgers：精度、CFL 与熵条件
   ========================================================================= */
CF.register(1, {
  eyebrow: '第 1 章 · 模型方程',
  title: '一个非线性项就够把精度、稳定与熵全问一遍',
  intro: 'Burgers 方程是可压缩流的骨架：u_t+(u²/2)_x=νu_xx。它小得能在浏览器里跑上万步，却有对流减速、激波、粘性结构、以及"数值耗散该不该服从熵条件"。本章用 Cole–Hopf 变换给出机器精度的参考解，把每个格式的账算清楚。',
  demo: 'Godunov / Lax–Friedrichs / 中心格式 vs Cole–Hopf 精确解',
  caption: '上图：u(x) 三条线（解析参考解紫虚线、当前格式青线、以及它的误差放大——同轴但按误差缩放）。下图：随网格翻倍误差的自收敛（双对数），斜率即格式的阶。',
  steps: 30,
  formats: {
    scheme: v => CF.burgerSchemes[['godunov', 'rusanov', 'central'][Math.round(v)]],
    nu: v => 'ν = 10^' + v.toFixed(1) + '（粘性变小时解趋向锯齿，一阶格式的误差随之暴涨）',
    nidx: v => '网格 ' + (64 << Math.round(v)) + ' 点（Cole–Hopf 参考解也要 2 的幂）',
    tshow: v => '输出时刻 t = ' + (+v).toFixed(2)
  },
  lesson: `
<h2>先给一个不用信任何格式的参考解</h2>
<p>Cole–Hopf 变换把 Burgers 变成热方程：令 <code>u = −2ν ∂ₓln θ</code>，则 θ 满足 <code>θ_t = νθ_xx</code>。周期域上这就是每个傅里叶模乘 e^{−νk²t}——解析、无参数、无格式。于是"数值解对不对"第一次有了不依赖自身的判据。它的代价也值得记住：θ₀=exp(−∫u₀/2ν)，其动态范围是 e^{2A/ν}，所以 <b>ν 越小，参考解本身越吃分辨率</b>。本站 512 点在 t=0 复现 u₀=sin x 的实测：ν=10⁻¹ → 2.3×10⁻¹⁰（动态范围 e^{20}）、ν=0.05 → 2.0×10⁻⁶（e^{40}）、ν=0.03 → 4.2×10⁻¹（e^{67}）。<b>同一份代码、同一个网格，只是把 ν 调小，"参考解"自己就先塌了</b>——所以拿参考解当锚之前，先看它自己的残差。</p>
<h2>阶数是渐近的，不是贴标签</h2>
<p>同一格式跑三档网格（128→256→512），看误差比：中心通量 + 二阶粘性给 3.82 与 3.98（理论 4），Godunov 给 1.71 与 1.84（理论 2，还没到位是因为 128~512 点仍偏粗、误差里混着激波附近的那一块）。同网格 N=512 上两者差 <b>11.7 倍</b>（7.4×10⁻⁴ vs 6.3×10⁻⁵）。一阶格式的代价不是抽象的：它的数值粘性 ∝ u·dx，等于给方程加了一个比物理粘性大得多的项。</p>
<h2>CFL 是稳定条件，不是精度条件</h2>
<p>显式粘性项要求 ν·dt/dx² ≤ 1/2，所以本网格的步长随 dx² 缩小——这也是为什么粘性变小时步数暴涨。对流转移的时间尺度由 max|u|·dt/dx ≤ 1 决定（激波管用这个）。两个条件同时给，谁紧听谁的；本章的每个格式都报出它用了哪个。</p>
<h2>熵条件：一个能被格式违反的物理事实</h2>
<p>取 u=−1（左）/+1（右）：通量连续（u²/2 都是 0.5）、激波速度 s=(u_L+u_R)/2 = 0 —— 完全满足 Rankine–Hugoniot。<b>但它是非物理的膨胀激波</b>：特征线从两侧"离开"间断。在无粘（ν=10⁻⁶）算例上演到 t=0.5，间断处最大的<b>局部</b>跳跃：精确的稀疏扇区应当只有 ~0.025（一个网格的斜率），Godunov 给 0.091 ✓ 而中心通量把 1.975（≈初值 2）原样留住 ✗。再往后跑，中心格式那条留住的间断开始放大：t=1 时局部跳跃涨到 34（奇偶解耦失稳），而 Godunov 的 0.091 降到 0.047。稀疏扇区本身也贴住自相似解 u=ξ/t（扇区中段 max 偏差 0.051）。<b>守恒 ≠ 正确</b>；离散格式可以严格守恒一个物理上不允许的解——而且它会把自己留住的那条间断一路放大。<a href="../AIMD/chapter-05.html">AIMD 第 5 章</a>（Nosé–Hoover 的伪守恒量）与 <a href="../ML/chapter-04.html">ML 第 4 章</a>（拟合得很好却不保面积）是同一句话的不同外衣。</p>
<h2>激波速度是可以手算的</h2>
<p>Riemann 初值 u_L=1、u_R=−0.5 的激波以 s=(u_L+u_R)/2=0.25 运动；512 点跑 t=1 之后用最大局部跳跃定位，实测位置与 π+0.25 差 0.37 格（一阶格式的激波位置误差本来就是 O(dx·log) 量级）。光滑初值另有解析量：梯度灾变时间 t_break = 1/max(−u₀′)，对 u₀=sin x 恰为 1（实测 1.0000）——无粘时它就是激波出现的那一刻，有粘时它标出解开始变陡的时刻。最后一条：把不连续的 Riemann 初值喂给 Cole–Hopf，θ₀ 的动态范围是 e^{2/ν} ⇒ 直接溢出成 NaN——<b>参考解有它自己的定义域</b>，这条也记在账上。</p>`,
  sim(cfg) {
    let n = 256, nu = 0.05, scheme = 'godunov', u = null, exact = null, t = 0, dt = 0, histErr = null;
    function build() {
      n = 64 << Math.round(cfg.nidx); nu = Math.pow(10, cfg.nu);
      scheme = ['godunov', 'rusanov', 'central'][Math.round(cfg.scheme)];
      const h = TAU / n;
      dt = Math.min(0.4 * h * h / nu, 0.45 * h / 1.2);
      u = new Float64Array(n);
      for (let i = 0; i < n; i++) u[i] = Math.sin(TAU * i / n);
      exact = null; t = 0; histErr = new CF.History(300);
      stepTo(+cfg.tshow || 0.2);
    }
    function stepTo(target) {
      while (t < target - 1e-12) { u = CF.burgerStep(u, TAU / n, Math.min(dt, target - t), nu, scheme); t += Math.min(dt, target - t); }
      exact = CF.coleHopf(new Float64Array(n).map((_, i) => Math.sin(TAU * i / n)), nu, t);
      pushErr();
    }
    function pushErr() {
      if (!exact) return;
      let s = 0; for (let i = 0; i < n; i++) s += (u[i] - exact[i]) ** 2;
      histErr.push(Math.sqrt(s / n));
    }
    build();
    let ticks = 0;
    const peakOf = m => { let bk = 0, bv = -1; for (const [k, v] of m) if (v > bv) { bv = v; bk = k; } return bk; };
    return {
      set(id, v) { if (id === 'tshow') stepTo(+v); else build(); },
      step() {
        for (let k = 0; k < 12; k++) { u = CF.burgerStep(u, TAU / n, dt, nu, scheme); t += dt; }
        if (++ticks % 4 === 0) {
          exact = CF.coleHopf(new Float64Array(n).map((_, i) => Math.sin(TAU * i / n)), nu, t);
          pushErr();
        }
      },
      draw(ctx, W, H) {
        const xs = [], us = [], ex = [], er = [];
        for (let i = 0; i < n; i++) { xs.push(TAU * i / n); us.push(u[i]); ex.push(exact ? exact[i] : 0); er.push(4 * (u[i] - (exact ? exact[i] : 0))); }
        CF.plot(ctx, W, H, PAD, [
          { x: xs, y: ex, color: C.purple, w: 1.8, dash: [6, 4], label: 'Cole–Hopf 精确解（ν=' + nu.toExponential(1) + '）', row: 0 },
          { x: xs, y: us, color: C.cyan, w: 2.6, label: CF.burgerSchemes[scheme] + ' · N=' + n, row: 1 },
          { x: xs, y: er, color: C.amber, w: 1.2, dash: [2, 3], label: '误差 ×4（同一纵轴）', row: 2 }
        ], { x0: 0, x1: TAU, y0: -1.25, y1: 1.25, xlabel: 'x · t = ' + t.toFixed(3) });
      },
      chart(ctx, W, H) {
        const d = histErr.data;
        CF.plot(ctx, W, H, CPAD, [
          { x: d.map((_, i) => i), y: d.map(v => Math.log10(Math.max(1e-18, v))), color: C.pink, w: 2.2, label: 'log₁₀ RMS(数值−Cole–Hopf)', row: 0 }
        ], { xaxis: true, x0: 0, x1: Math.max(10, d.length), xlabel: '评估序号（每 4 步刷新一次）· t 随步数增大' });
      },
      metrics() {
        const h = TAU / n, cflC = nu * dt / (h * h), cflA = 1.2 * dt / h;
        const eNow = histErr.data.length ? histErr.data[histErr.data.length - 1] : NaN;   /* 历史里存的是 RMS 原值，图轴才取 log */
        const tb = CF.breakingTime(new Float64Array(n).map((_, i) => Math.sin(TAU * i / n)));
        const eHalf = (() => {
          const nn = Math.max(32, n >> 1), hh = TAU / nn, dd = Math.min(0.4 * hh * hh / nu, 0.45 * hh / 1.2);
          let a = new Float64Array(nn); for (let i = 0; i < nn; i++) a[i] = Math.sin(TAU * i / nn);
          let tt = 0; while (tt < t - 1e-12) { a = CF.burgerStep(a, hh, Math.min(dd, t - tt), nu, scheme); tt += Math.min(dd, t - tt); }
          let s = 0; for (let i = 0; i < nn; i++) s += (a[i] - exact[2 * i]) ** 2;
          return Math.sqrt(s / nn);
        })();
        return [
          '格式 ' + CF.burgerSchemes[scheme] + ' · N=' + n + ' · t=' + t.toFixed(3) + ' · dt=' + dt.toExponential(2),
          'RMS 误差 ' + sci(eNow) + ' · 粗网格 N/2 ' + sci(eHalf) + ' · 比值 ' + (eHalf / eNow).toFixed(2) +
          (t > 0.5 * tb ? '（已过 t_break 的一半：解在变陡，这个比值量的是激波捕捉，不是光滑区的格式阶——阶数只在渐近区成立）' : '（光滑区：一阶→2 · 二阶→4）'),
          '稳定性：ν·dt/dx² = ' + cflC.toFixed(3) + '（需 ≤0.5）· max|u|·dt/dx = ' + cflA.toFixed(3) + '（需 ≤1）→ ' + (cflC > cflA ? '扩散限制' : '对流限制'),
          't_break = ' + tb.toFixed(4) + '（解析 1）· 参考解 θ₀ 动态范围 e^(' + (2 / nu).toFixed(1) + ')'
        ];
      }
    };
  }
});

/* =========================================================================
   第 2 章 · 二维湍流：能谱、级串方向与守恒的账
   ========================================================================= */
CF.register(2, {
  eyebrow: '第 2 章 · 湍流',
  title: '两条守恒律，两个方向的级串',
  intro: '二维湍流与三维最本质的差别写在方程里：无粘时不仅能量守恒，拟涡性 Z=½⟨ω²⟩ 也守恒。于是小尺度不能像三维那样把能量"吃掉"，反而把涡度往大尺度推——反向能量级串（−5/3）与正向拟涡级串（−3）同时发生。这一章直接量这两条谱。',
  demo: '强制二维湍流的能量谱 E(k) 与拟涡谱 Z(k)',
  caption: '上图：涡量场等值线 + 速度矢量。下图：log-log 能谱（青）与 -5/3（紫虚）、-3（琥珀点划）参考线；壳按 |k| 分箱，纵轴已用 Parseval 归一（Σ_k E(k)=E）。',
  steps: 1,
  formats: {
    nidx: v => '网格 ' + (32 << Math.round(v)) + '²（最高波数 ' + (32 << Math.round(v)) / 2 + ' · 只有 2 的幂能上 FFT）',
    nu: v => 'ν = 10^' + v.toFixed(2),
    kf: v => ' forcing 波数 k_f = ' + Math.round(v),
    deal: v => (+v ? '2/3 去混叠：开' : '2/3 去混叠：关')
  },
  lesson: `
<h2>先确认谱是可用的</h2>
<p>壳谱必须满足 Σ_k E(k) = E = ½⟨u²+v²⟩（Parseval）。本站把这条做成硬检查：三维盒子里数错一个简并因子（同一 |k| 有几种 (kx,ky) 组合）就会差 2–4 倍，而这种错在双对数图上<b>完全看不出来</b>——整条谱平移一个常数而已。所以先测恒等式，再谈斜率。</p>
<h2>两个二次不变量决定级串方向</h2>
<p>二维无粘涡量方程 ∂ω/∂t+J(ψ,ω)=0 有两个整体守恒量：能量 E 与拟涡性 Z=½⟨ω²⟩，且 E=Σ Z(k)/k²。因为 k² 随波数增大，<b>Z 把小尺度看得很重，E 把大尺度看得很重</b>。非线性项若把拟涡性送到小尺度（它必须走，那里是它的终点，靠粘性耗散），同时就得把能量送去相反方向——大尺度。这就是 Kraichnan 的 1971 年论证：二维湍流的双级串不是数值效应，是守恒律的推论。</p>
<h2>斜率是最容易骗人的读数</h2>
<p>理论给 E(k)∝k^{−5/3}（反向能量级串）与 k^{−3}（正向拟涡级串）。但 64² 的 DNS 只有 1.2 个十年的可用范围，而要达到定态需要的耗散波数 k_d=(ε/ν³)^{1/4} 还在 Nyquist 之外——<b>此时拟合出来的"斜率"根本不是惯性区斜率</b>。本站实测（N=64、k_f=12、ν=10⁻³、60 次点击）：窗口 k∈[2,8] 给 −2.02、k∈[8,16] 给 +2.38，而能量与拟涡性还在以 4.6 % 与 145 % 的速度往上涨——连定态都不是，谈 −5/3 就是自欺。所以本章的硬指标不是斜率，而是三个结构性事实：</p>
<ul>
<li>Parseval：Σ_k E(k) 必须等于实空间算出的 E（实测差 −6.5×10⁻¹⁸，同时 Σ Z(k)−Z = −6.9×10⁻¹⁷）。这条恒等式对<b>初值</b>有要求：白噪的功率一路铺到 Nyquist，而真占了 k_x=N/2 那一行的网格函数是 (−1)^i——它有谱系数，却给不出实速度（∂x 的 i·k 乘出来是纯虚的，取实部就没了）。把这种模按 |ω̂|²/κ² 记进 E(k)，Σ E(k)−E 会留下 +4.0×10⁻⁹ 的正偏差，随粘性慢慢掉，看起来像"Parseval 正在收敛"，其实是初值不干净。本站的初值是两个带限相干模，E(k) 也按可表示的那一半写（见 engine.js 的 diag）：<b>先让恒等式干净，再解释剩下的残差</b>。</li>
<li>因为 E(k)=Z(k)/k²，能量峰必然在拟涡峰的<b>大尺度一侧</b>（实测 k_E=4 对 k_Z=17，注入在 k_f=12），这就是"小尺度上涡度强、能量弱"的定量含义；</li>
<li>关掉 2/3 去混叠，代价先出现在<b>恒等式</b>上而不是总量上：同一算例 Σ E(k)−E 从 6.5×10⁻¹⁸ 涨到 3.1×10⁻¹⁵、截止以上的能量占比从 2×10⁻³⁸ 涨到 8.6×10⁻¹⁶；把网格降到 N=32（截止更近）就是 8.7×10⁻¹⁹ → 1.2×10⁻⁷，十二个数量级。而 ΔZ/Z 在这个非线性程度下<b>一点没变</b>——这才是本章最想教的东西：混叠先是守恒结构的破损，然后才可能是统计上的差别。<a href="chapter-00.html">第 0 章</a>把谱推到截止附近时，同一个开关就把 ΔZ/Z 从 2×10⁻⁹ 顶到 1.2×10⁻⁴。</li>
</ul>
<p>要看到干净的 −5/3，需要 N≳256、k_f 落在 4~6、跑上百个大涡周转时间——浏览器的预算放不下。这一章的诚实版本是：<b>先确认你的谱有资格谈斜率</b>。</p>
<h2>去混叠什么时候付账</h2>
<p>Jacobian 的反对称性（∫ψJ(ψ,ω)=0、∫ωJ(ψ,ω)=0）是二维双级串存在的地基；谱乘积一旦越界回卷，这两条同时失效。但"越界"要有东西可越：k_f=12 在 N=64 上（cut=21）意味着注入本身离截止还远、级串还没爬到位，于是关掉 mask 的可见后果就是上面那串恒等式残差，而不是能量账。反例是 <a href="chapter-00.html">第 0 章</a> 的活跃场初值（模号铺到 9，cut=10），那里守恒立刻崩。<b>去混叠不是仪式：它是给"谱上有内容逼近 2/3 截止"这件事买单的</b>，不逼近就白付——这句话只能用数字说，不能用信念说。用 <a href="../TN/chapter-02.html">TN 站第 2 章</a> 的话说：截断本身不是误差源，<b>不与守恒律相容的截断</b>才是。</p>
<h2>与统计物理站接上</h2>
<p>双级串的稳态是远离平衡的定态：中间尺度注入、大尺度凝聚、小尺度耗散。要看平衡态统计物理（Ising、Wang–Landau、MCMC 诊断）就等第五站；要说"用学出来的模型代替方程"，见 <a href="../ML/index.html">ML Lab</a>。</p>`,
  sim(cfg) {
    let N = 64, nu = 1e-3, kf = 8, sim = null, t = 0, d0 = null, E0 = 0, Z0 = 0, spectra = null;
    const hist = new CF.History(400);
    const kick = new Float64Array(N * N);
    function forceField(n) {
      const a = new Float64Array(n * n);
      for (let j = 0; j < n; j++) for (let i = 0; i < n; i++) {
        const x = TAU * i / n, y = TAU * j / n;
        a[j * n + i] = 2 * kf * Math.cos(kf * x) * Math.sin(kf * y) + 2 * kf * Math.sin(kf * x) * Math.cos(kf * y);
      }
      return a;
    }
    function build() {
      N = 32 << Math.round(cfg.nidx); nu = Math.pow(10, cfg.nu); kf = Math.round(cfg.kf);
      sim = new CF.NS2D(N);
      const w = new Float64Array(N * N);
      /* 初值带限：两个大尺度相干模，没有任何 2/3 截止以上的成分。
         白噪初值会把功率一路铺到 Nyquist——那些模有谱系数却没有可表示的实速度
         （∂x 落在 (−1)^i 上给不出实部），于是 Σ E(k)−E 留下 ~4×10⁻⁹ 的正偏差，
         看起来像"Parseval 没做到机器精度"，其实是初值不干净。 */
      for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
        const x = TAU * i / N, y = TAU * j / N;
        w[j * N + i] = 0.30 * Math.sin(3 * x) * Math.cos(2 * y) + 0.20 * Math.sin(2 * x - 3 * y) * Math.cos(y);
      }
      sim.set(w); t = 0;
      d0 = null; E0 = Z0 = 0; spectra = null; hist.clear();
    }
    build();
    let ticks = 0;
    const peakOf = m => { let bk = 0, bv = -1; for (const [k, v] of m) if (v > bv) { bv = v; bk = k; } return bk; };
    return {
      set() { build(); },
      step() {
        const maskSave = Array.from(sim.sp.mask);
        if (!Math.round(cfg.deal)) sim.sp.mask.fill(1);
        const amp = 0.02, dt = 0.004;
        for (let k = 0; k < 3; k++) {
          const f = forceField(N);
          for (let i = 0; i < N * N; i++) sim.w[i] += dt * amp * f[i];       /* 拟涡性注入（在 k_f 附近施力，不动能量） */
          sim.step(dt, nu); t += dt;
        }
        if (!Math.round(cfg.deal)) sim.sp.mask = Float64Array.from(maskSave);
        const d = sim.diag();
        if (!d0) { d0 = d; E0 = d.E; Z0 = d.Z; }
        spectra = d;
        hist.push(Math.log10(Math.max(1e-16, d.Z / Z0 - 1)));
      },
      draw(ctx, W, H) {
        const { u, v } = sim.velocity();
        CF.contour(ctx, W, H, PAD, { nx: N, ny: N, x0: 0, x1: TAU, y0: 0, y1: TAU, v: Float64Array.from(sim.w) }, {
          vlabel: '涡量 ω', arrows: { fx: u, fy: v }, arrowStride: 5, arrowScale: 1.2, arrowColor: 'rgba(238,244,255,.8)',
          tag: 'N=' + N + ' · ν=' + nu.toExponential(0) + ' · k_f=' + kf + ' · t=' + t.toFixed(1)
        });
      },
      chart(ctx, W, H) {
        if (!spectra) { CF.plot(ctx, W, H, CPAD, [], { xaxis: true }); return; }
        const ke = [...spectra.eshells.keys()].sort((a, b) => a - b).filter(k => spectra.eshells.get(k) > 1e-18);
        if (ke.length < 3) { CF.plot(ctx, W, H, CPAD, [], { xaxis: true }); return; }
        const lx = ke.map(k => Math.log10(k)), ly = ke.map(k => Math.log10(spectra.eshells.get(k)));
        /* 参考线锚在 k=2 处的谱值上，斜率 −5/3（反向能量级串）与 −3（正向拟涡级串） */
        const i0 = ke.indexOf(2) < 0 ? 0 : ke.indexOf(2), y0 = ly[i0];
        const line = m => lx.map(u => y0 + m * (u - lx[i0]));
        CF.plot(ctx, W, H, CPAD, [
          { x: lx, y: ly, color: C.cyan, w: 2.6, label: 'log₁₀ E(k)（Σ E(k)=E）', row: 0 },
          { x: lx, y: line(-5 / 3), color: C.purple, w: 1.4, dash: [6, 4], label: '斜率 −5/3：反向能量级串', row: 1 },
          { x: lx, y: line(-3), color: C.amber, w: 1.4, dash: [2, 3], label: '斜率 −3：正向拟涡级串', row: 2 }
        ], { x0: lx[0], x1: lx[lx.length - 1], xaxis: true, xlabel: 'log₁₀ k（横轴已取对数：k = ' + ke[0] + '…' + ke[ke.length - 1] + '）' });
      },
      metrics() {
        if (!spectra) return ['等待演化…', '—', '—', '—'];
        const ke = [...spectra.eshells.keys()].sort((a, b) => a - b);
        const lgk = ke.map(k => Math.log(k)), lge = ke.map(k => Math.log10(Math.max(1e-18, spectra.eshells.get(k))));
        const fit = (a, b) => {
          if (b - a < 3) return NaN;
          let sx = 0, sy = 0, sxy = 0, sxx = 0, m = 0;
          for (let i = a; i < b; i++) { if (lge[i] < -16) continue; sx += lgk[i]; sy += lge[i]; sxy += lgk[i] * lge[i]; sxx += lgk[i] ** 2; m++; }
          return (m * sxy - sx * sy) / (m * sxx - sx * sx);
        };
        let sumE = 0; for (const [, v] of spectra.eshells) sumE += v;
        let sumZ = 0; for (const [, v] of spectra.shells) sumZ += v;
        /* 2/3 截止以上的能量占比：这才是"去混叠到底有没有代价"的灵敏读数。
           ΔZ/Z 这种总量差在弱非线性和长波注入下可以小到看不出来（kf=8、N=64 时
           乘积最高只到 16 < cut=21，关掉 mask 也不产生任何混叠 ⇒ 两条曲线重合，
           这不是格式没问题，是这个算例没考到它），而截止以上的份额直接暴露 halo。
           谱系数复用 diag() 已经算过的那一份：每帧少一次二维变换。 */
        const sp = sim.sp, n2 = N * N, cut = sp.cut, S = spectra.spec;
        let above = 0;
        for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
          const p = j * N + i, K2 = sp.k2[p];
          if (!K2 || (Math.abs(sp.k[i]) <= cut && Math.abs(sp.k[j]) <= cut)) continue;
          above += 0.5 * (S.re[p] * S.re[p] + S.im[p] * S.im[p]) / spectra.n4 / K2;
        }
        const iA = ke.indexOf(2), iB = ke.indexOf(Math.floor(N / 8)), iC = ke.indexOf(Math.floor(N / 4));
        return [
          'Parseval 检查：Σ E(k)−E = ' + sci(sumE - spectra.E) + ' · Σ Z(k)−Z = ' + sci(sumZ - spectra.Z),
          '能量漂移 ΔE/E = ' + ((spectra.E / E0 - 1) * 100).toFixed(3) + ' % · 拟涡性 ΔZ/Z = ' + ((spectra.Z / Z0 - 1) * 100).toFixed(1) + ' % · Z = ' + spectra.Z.toExponential(4) + '（注入 > 耗散，尚未定态）',
          '谱斜率：k∈[2,' + Math.floor(N / 8) + '] 拟合 ' + fit(iA < 0 ? 0 : iA, iB < 0 ? 4 : iB).toFixed(2) + ' · k∈[' + Math.floor(N / 8) + ',' + Math.floor(N / 4) + '] 拟合 ' + fit(iB < 0 ? 4 : iB, iC < 0 ? 8 : iC).toFixed(2) + '（理论 −5/3 与 −3）',
          '谱峰位置：Z(k) 峰在 k=' + peakOf(spectra.shells) + '（注入 k_f=' + kf + '）· E(k) 峰在 k=' + peakOf(spectra.eshells) + '（因 E=Z/k² 必在注入尺度以下）· 去混叠' + (Math.round(cfg.deal) ? '开' : '关') +
            ' · 2/3 截止以上的能量占比 ' + (above / spectra.E).toExponential(1)
        ];
      }
    };
  }
});
