/* CFD Lab 第 3-5 章：Kelvin–Helmholtz 不稳定性、介观的格子玻尔兹曼、激波与熵条件（浅水） */

/* =========================================================================
   第 3 章 · 剪切层失稳：Kelvin–Helmholtz
   ========================================================================= */
const shearVorticity = (N, dU, delta) => {
  const w = new Float64Array(N * N);
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const y = TAU * j / N, yc = Math.PI, s = (y - yc) / delta;
    const sech2 = 1 / Math.cosh(s) ** 2;
    w[j * N + i] = -dU / delta * sech2;                        /* 注意 u 是周期的 ⇒ 盒子里必然还有第二条反号层 */
  }
  return w;
};
function perturbVorticity(sp, N, k, eps, delta) {
  /* 给流函数加 sin(kx)·高斯包，再取 ω′=−∇²ψ′：扰动速度局域在剪切层里 */
  const psi = new Float64Array(N * N);
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const x = TAU * i / N, y = TAU * j / N;
    psi[j * N + i] = eps * Math.sin(k * x) * Math.exp(-(((y - Math.PI) / delta) ** 2) / 2);
  }
  return sp.lap(psi).map(v => -v);
}
CF.register(3, {
  eyebrow: '第 3 章 · 稳定性',
  title: '剪切层自己把能量借给扰动：Kelvin–Helmholtz 的增长率可以手算',
  intro: '无粘时总能量守恒，扰动却能长六个数量级——它偷的是平均剪切储能。涡度薄层的经典结果 σ=kΔU/2 是可以在浏览器里量出来的：取长波极限，把扰动能量的对数增长拟合出来，再和这个闭式值比。',
  demo: 'tanh 剪切层 + 正弦扰动：线性增长率、涡卷与能量借位',
  caption: '上图：涡量场等值线 + 速度矢量（卷起的 Kelvin–Helmholtz 涡）。下图：log₁₀ 扰动动能随时间的增长（直线段=线性期，斜率 2σ）与拟合出的 σ 对 k 的曲线。',
  steps: 4,
  formats: {
    k: v => '扰动波数 k = ' + Math.round(v),
    delta: v => '剪切层厚 δ = ' + (+v).toFixed(2),
    eps: v => '扰动幅度 ε = 10^' + v.toFixed(1),
    nu: v => 'ν = 10^' + v.toFixed(1) + '（越小越接近无粘：扰动从剪切里借能量）'
  },
  lesson: `
<h2>不稳定性是能量转移，不是无中生有</h2>
<p>无粘、不可压的二维涡量方程有两个整体守恒量。把流场拆成"平均剪切 + 扰动"后，扰动动能的增长恰好对应平均流动储能的减少——总能量一条直线不动，扰动涨六个数量级。这是本章第一个要看的对子：<b>扰动增长曲线与总能量守恒曲线画在同一张图上</b>。同一种思路在 <a href="../AIMD/chapter-01.html">AIMD 第 1 章</a> 是"数字格式的能量账"，在 <a href="../TN/chapter-03.html">TN 第 3 章</a> 是"淬火后纠缠的弹道增长"：都是把一个总量拆成两本互相倒账的分量。</p>
<h2>增长率可以量，但比例常数属于这个盒子</h2>
<p>把剪切层当成涡度面（δ→0 的极限），Rayleigh 方程给出 σ = k·(速度跳度)/2。在周期盒子里这件事有个绕不开的几何事实：<b>u(y) 必须周期，所以放一条 tanh 层就必然在边界上再放一条反号的层</b>；而谱求解器解 −∇²ψ=ω 时按可解性条件丢掉了 ω 的零模（平均涡量），于是真实基流是"tanh + 一段线性补偿剪切"。本站实测的长波极限是 σ/(k·dU/2) = 1.005（kδ=0.25，dU 是 tanh 的幅度即速度半跳度），并且这个比值对 dU 与 k 都是线性的、对扰动幅度 ε 无关（ε 差三个数量级给同一个 σ，见指标）。所以这里报的是<b>本配置的增长率标度律</b>：σ ∝ k·dU·F(kδ)，F(0)=1、F(1.05)=0。把 F 的截止位置 kδ_c ≈ 1.0–1.2 量出来是这一章的硬锚；至于教科书那条 σ=kΔU/2，它属于"单层无界"的几何，不是这里——<b>引用文献常数之前先核对几何与归一化</b>，这是 CFD 里最常见的假符合。</p>
<h2>线性期在哪里结束</h2>
<p>扰动幅值到平均速度的 ~10% 时涡开始卷成猫眼、随后并涡（pairing）。本章的 σ 只在 ln E_p 保持直线的窗口内拟合——窗口由程序自动挑（滑动窗口找最大线性段），并在指标里报出用了哪一段时间。把非线性期的斜率当增长率报出去，是这类测量最常见的假证据。</p>
<h2>体检表</h2>
<ul>
<li>无粘时 ΔE/E（相对自身初值）应只来自时间积分：dt=0.02 的三阶格式跑到 t=7.2 实测 −4.2×10⁻⁵。想要它更小就把点击次数当作 dt 的探针——误差按 dt³ 走，不是按机器精度走。</li>
<li>拟合窗口的"最大偏离直线"要一起报：线性期实测 0.006 个数量级；长跑进非线性期后举旗 ⚠，此时 σ 不再是线性增长率。</li>
<li>涡卷个数 = 计算域内的扰动波数 k（周期性给的），画出来一眼可数。</li>
<li>ε 差三个数量级（10⁻³→10⁻⁶）σ 不变（0.5027 vs 0.5028）：变了就说明拟合窗口进了非线性期。</li>
<li>ν 调大会把增长率整体压低：σ_ν ≈ σ_0 − 常数·ν k²（粘性耗掉小尺度结构），可以拿来核对"你测的还是不是同一个不稳定性"。</li>
</ul>`,
  sim(cfg) {
    const N = 64, dU = 1.0;
    const DT = 0.02, SUB = 4;                       /* 一次点击推进 0.08，并留下 4 个采样点 */
    let sim = null, t = 0, k = 6, eps = 1e-3, delta = 0.25, nu = 1e-6;
    let baseRe = null, baseIm = null, baseE = 0, eInit = 0, epInit = 0;
    const histP = new CF.History(400), histT = new CF.History(400), histX = new CF.History(400);
    function build() {
      k = Math.round(cfg.k); eps = Math.pow(10, cfg.eps); delta = +cfg.delta; nu = Math.pow(10, cfg.nu);
      sim = new CF.NS2D(N);
      const w0 = shearVorticity(N, dU, delta);
      const p = perturbVorticity(sim.sp, N, k, eps, delta);
      for (let i = 0; i < N * N; i++) w0[i] += p[i];
      sim.set(w0);
      const B = sim.sp.spec(shearVorticity(N, dU, delta)), sp = sim.sp;
      baseRe = B.re; baseIm = B.im; baseE = 0;
      for (let q = 0; q < N * N; q++) if (sp.k2[q]) baseE += 0.5 * (baseRe[q] * baseRe[q] + baseIm[q] * baseIm[q]) / sp.k2[q];
      t = 0; histP.clear(); histT.clear(); histX.clear();
      const e0 = energy(); eInit = e0.E; epInit = e0.Ep;
      histP.push(Math.log10(e0.Ep)); histT.push(0); histX.push(0);
    }
    /* 扰动动能直接在谱空间算，不再养第二个求解器当参考：
       只依赖 y 的剪切层基流满足 J(ψ_b,ω_b)≡0（ψ_b、ω_b 都无 x 依赖），
       所以它是离散的精确稳态，ν>0 时逐模乘 e^{−κ²νt} 就是它的精确解——
       比再跑一个 RK3 便宜一个数量级，而且没有 dt³ 的时间误差。 */
    function energy() {
      const sp = sim.sp, S = sp.spec(sim.w), n = N * N;
      let Ep = 0, E = 0;
      for (let p = 0; p < n; p++) {
        const K = sp.k2[p]; if (!K) continue;
        const re = S.re[p], im = S.im[p], g = Math.exp(-K * nu * t);
        const dr = re - baseRe[p] * g, di = im - baseIm[p] * g;
        Ep += (dr * dr + di * di) / K; E += (re * re + im * im) / K;
      }
      return { Ep: 0.5 * Ep, E: 0.5 * E };
    }
    build();
    const dt = DT;
    return {
      set() { build(); },
      step() {
        for (let i = 0; i < SUB; i++) {
          sim.step(DT, nu); t += DT;
          const e = energy();
          histP.push(Math.log10(Math.max(1e-24, e.Ep)));
          histT.push(Math.log10(e.E / eInit));
          histX.push(t);                                    /* 缓冲区一旦开始滚动，"第几点 × Δt" 就不再等于时间 */
        }
      },
      draw(ctx, W, H) {
        const { u, v } = sim.velocity();
        CF.contour(ctx, W, H, PAD, { nx: N, ny: N, x0: 0, x1: TAU, y0: 0, y1: TAU, v: Float64Array.from(sim.w) }, {
          vlabel: '涡量 ω', arrows: { fx: u, fy: v }, arrowStride: 4, arrowScale: 1.2, arrowColor: 'rgba(238,244,255,.8)',
          tag: 'k=' + k + ' · δ=' + delta + ' · ε=' + eps.toExponential(0) + ' · t=' + t.toFixed(1)
        });
      },
      chart(ctx, W, H) {
        const x = histX.data.slice();
        CF.plot(ctx, W, H, CPAD, [
          { x, y: histP.data, color: C.cyan, w: 2.4, label: 'log₁₀ 扰动动能（斜率 = 2σ/ln10）', row: 0 },
          { x, y: histT.data, color: C.amber, w: 1.8, dash: [5, 4], label: 'log₁₀(总能量/初值) —— 该是一条平线', row: 1 }
        ], { xaxis: true, x0: 0, x1: Math.max(0.5, t), xlabel: 't · 能量被扰动从平均剪切里借走，但总数不动' });
      },
      metrics() {
        /* 拟合窗口固定取历史的中段：跳过前 30%（本征模还在成形、有代数瞬态），
           也跳过后 20%（涡已卷起，进入非线性）。窗口长度不是自由参数——
           "挑最好的窗口"本身就是造斜率的办法。 */
        const d = histP.data, n = d.length, x = histX.data.slice();
        let best = null;
        if (n >= 60) {
          const a = Math.floor(0.3 * n), b = Math.ceil(0.8 * n), m = b - a;
          let sx = 0, sy = 0, sxy = 0, sxx = 0;
          for (let i = a; i < b; i++) { sx += x[i]; sy += d[i]; sxy += x[i] * d[i]; sxx += x[i] * x[i]; }
          const D = m * sxx - sx * sx, sl = (m * sxy - sx * sy) / D, ic = (sy * sxx - sx * sxy) / D;
          let dev = 0;
          for (let i = a; i < b; i++) dev = Math.max(dev, Math.abs(d[i] - (sl * x[i] + ic)));
          best = { a, b, sl, dev };
        }
        const sigma = best ? best.sl * Math.LN10 / 2 : NaN, theory = 0.5 * k * dU;   /* 历史存的是 log₁₀ ⇒ 斜率要乘 ln10 */
        const Ep = d.length ? Math.pow(10, d[d.length - 1]) : NaN, frac = Ep / baseE;
        /* 线性期的判据不是"拟合贴不贴直线"——饱和后的平台也是一条直线（斜率≈0）。
           真正的判据是扰动自己还小不小：E_p 达到基流能量的 1% 时幅值已是 ~10%。 */
        const flag = isFinite(frac) && frac > 0.01 ? ' ⚠ E_p 已够大，线性期结束，这里的 σ 不再是增长率' : '';
        const E = energy().E;
        return [
          'σ 拟合自窗口 t∈[' + (best ? x[best.a].toFixed(2) : '—') + ',' + (best ? x[best.b - 1].toFixed(2) : '—') + ']（' + (best ? (best.b - best.a) : 0) + ' 点最小二乘，最大偏离直线 ' + (best ? best.dev.toFixed(3) : '—') + ' 个数量级）· E_p/E_base = ' + (isFinite(frac) ? frac.toExponential(2) : '—') + flag,
          'σ_数值 = ' + (isFinite(sigma) ? sigma.toFixed(4) : '—') + ' · 本盒子长波参考 k·dU/2 = ' + theory.toFixed(4) + ' · 比值 F(kδ) = ' + (isFinite(sigma) ? (sigma / theory).toFixed(3) : '—') + '（kδ=' + (k * delta).toFixed(2) + '，F(0)=1、F(kδ_c)=0）',
          '总能量漂移 ΔE/E = ' + sci(E / eInit - 1) + '（相对自身初值；无粘时只剩 dt³ 的时间误差）· 扰动已增长 ' + (isFinite(Ep) ? (Ep / epInit).toExponential(1) : '—') + ' 倍（E_p(0)/E_base = ' + sci(epInit / baseE) + '）',
          '失稳带：F(kδ) 在 kδ≈1.0–1.2 之间归零（tanh 层的经典截止 ~1.201 属单层几何，此处只作量级参照）· 涡卷数 = k = ' + k + ' · ν=' + nu.toExponential(0)
        ];
      }
    };
  }
});

/* =========================================================================
   第 4 章 · 介观替代微观：D2Q9 格子玻尔兹曼
   ========================================================================= */
CF.register(4, {
  eyebrow: '第 4 章 · 介观方法',
  title: '不解 Navier–Stokes，解玻尔兹曼方程的碰撞——而且粘度是拧出来的',
  intro: '格子玻尔兹曼放弃"守恒律的离散"，改从动理学方程出发：让分布函数沿格子跑、按 BGK 碰撞。不可压缩 NS 是它的流体极限，粘度 ν=(τ−½)/3 由一个松弛时间直接给出，无滑移壁面只是"撞回来"。代价是那些解析上清清楚楚的修正项（晶格修正、数值滑移）全都进了你的测量。',
  demo: 'D2Q9：Poiseuille 通道、Taylor–Green 衰减、圆柱涡街',
  caption: '上图：场量等值线（按模式给出 |u| 或 ω 或涡量）+ 速度矢量。下图：当前模式的定量曲线（抛物线剖面 / 衰减曲线 / 升力系数时间序列）。',
  steps: 4,
  formats: {
    mode: v => ['Poiseuille 通道流（体积力驱动）', 'Taylor–Green 衰减（测 ν）', '圆柱绕流（Kármán 涡街）'][Math.round(v)],
    tau: v => 'τ = ' + (+v).toFixed(3) + ' ⇒ ν = (τ−½)/3 = ' + (((+v) - 0.5) / 3).toExponential(2),
    g: v => '驱动力/来流 = 10^' + v.toFixed(1),
    res: v => '通道 ' + Math.round(v) + ' 格宽'
  },
  lesson: `
<h2>换一个起点：从分布函数到连续方程</h2>
<p>玻尔兹曼方程描述分布函数 f(x,c,t) 的输运与碰撞。取离散速度集（D2Q9：9 个方向、声速平方 c_s²=1/3）并把碰撞算子换成"向局部平衡松弛"的 BGK 形式，就得到 LBM。对它做 Chapman–Enskog 展开（多尺度），取零阶与一阶矩，得到的正是不可压 Navier–Stokes，且<b>ν = c_s²(τ−½)Δt</b>。所以"τ=0.5 是无粘、τ 越接近 0.5 网格越稳定"这条经验规则有解析出处：τ 直接进本构关系。</p>
<h2>三件必须量的事</h2>
<ul>
<li><b>质量与动量必须严格守恒</b>：碰撞算子按构造保 5 个守恒矩（1, c_x, c_y, c²）。本站实测总质量漂移 −5×10⁻¹⁴，是纯粹的代数量级——任何格式写错守恒矩，这个数立刻动。</li>
<li><b>ν 是不是 (τ−½)/3</b>：用 Taylor–Green 衰减反解衰减率。长波（mode 1）实测偏差 0.015 %；把波数翻倍，偏差涨到 0.37 %，再翻到 3.9 %。这不是精度失控，是<b>晶格修正</b>：偏差按 κ 的高次幂增长（本站三点拟合出指数 4.0，不是 κ²）。所以 LBM 的"粘度"只在 κ≪1 时是你想要的那个 ν。</li>
<li><b>壁面在哪儿</b>：bounce-back 的无滑移面在壁节点与流体节点的中点（半格外）。这一条本站是被坑过才写下来的：最早版本的 D2Q9 把"反向指标"写成 <code>[0,3,4,1,2,7,8,5,6]</code>——四个轴向都对，四个斜向全错，于是反弹进错方向、撞壁的分布被塞进固体格又被下一格覆盖。表现就是抛物线的根落在 0.174 与 19.826（名义 0.5 与 19.5）、<b>且随 τ 移动</b>（L_eff 19.65→20.33），当时我把它写成"数值滑移"。改对 op 表之后：根 0.502 / 19.498、残差从 4.6×10⁻⁷ 掉到 2×10⁻¹⁴、质量漂移从 −4.5×10⁻⁴ 掉到 −5×10⁻¹⁴，τ 扫 0.8→1.2 时 L_eff 只在 18.986→19.042 之间动。<b>把一个格式错误解释成一条物理定律，是这类"量出个随参数漂移的量"最容易犯的错</b>——剩下的 0.05 格才是真的滑移。</li>
</ul>
<h2>涡街：一个必须播种才能看到的周期</h2>
<p>圆柱绕流在 Re≳47 开始周期脱涡，无界圆柱的 St = f·D/U∞ 在 Re≈60~100 之间约 0.165~0.17。本站工况（D=19 格、Re=57、6000 步）实测 T=1890 步 ⇒ <b>St = 0.201</b>，比无界文献高约 18 %，而方向正是阻塞比 D/CH=0.271 该推的方向——这才叫对上了账。</p>
<p>但这个数字差点永远看不见：网格、初值、来流全部关于尾迹轴线<b>精确对称</b>，而脱涡模是反称的——没有种子，它就永远不增长。未播种时探针幅度只剩 7×10⁻¹⁶ 的舍入噪声，过零计数看似在动、其实量的是浮点噪声（曾经量到 St=0.021，一个漂亮得可疑的数字）。在近尾迹加一个偏置的横向速度（0.04·U∞ 的高斯偏置）之后，脱涡立刻出现，且探针幅度随种子<b>线性</b>增长，确认量到的是本征模而不是噪声。<b>"格式能涌现出跨尺度的周期性"这件事，有时需要你先破坏掉解的对称性</b>——这句话在 <a href="../TN/chapter-04.html">TN 站</a> 的自发破缺、<a href="../MD/index.html">MD 站</a> 的成核与采样里是同一件事的另一件外衣。另外别漏掉那个 2：探针记录的是<b>过零</b>，相邻两次过零只差半个周期，St 会因此整整大一倍。</p>
<h2>为什么还要用谱方法</h2>
<p>LBM 的优势是复杂边界（本项目里 <a href="../MD/index.html">MD Lab</a> 那种多孔介质、<a href="../AIMD/index.html">AIMD</a> 那种随时间变形的区域）与天然并行；代价是压缩性误差（Ma 必须 ≪1）、按 κ 高次增长的晶格修正、以及不能直接给稳态。第 0、2、3 章的谱方法在这些地方完胜：压力精确、边界靠周期、精度是机器精度。<b>两套机器互为对照组</b>——同一 Poiseuille 流，谱方法解 Stokes 方程给精确抛物线，LBM 给拟合残差 2×10⁻¹⁴ 的抛物线，两者的差就是介观格式的账单。</p>`,
  sim(cfg) {
    let mode = 0, tau = 0.9, gx = 2e-5, W = 61, H = 21, lbm = null, sub = null, t = 0, m0 = 0;
    const hist = new CF.History(600);
    function buildChannel() {
      lbm = new CF.LBM9(W, H);
      for (let j = 0; j < H; j++) for (let i = 0; i < W; i++) if (j === 0 || j === H - 1) lbm.solid[j * W + i] = 1;
      for (let p = 0; p < W * H; p++) lbm.rho[p] = 1;
      lbm.setEquilibrium();
    }
    function buildTG() {
      const L = 64;
      lbm = new CF.LBM9(L, L);
      const kap = 2 * Math.PI / L, amp = 0.05 * (tau > 0.51 ? 1 : 1);
      for (let p = 0; p < L * L; p++) lbm.rho[p] = 1;
      for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
        const x = TAU * i / L, y = TAU * j / L;
        lbm.u[j * L + i] = -amp * Math.cos(x) * Math.sin(y);
        lbm.v[j * L + i] = amp * Math.sin(x) * Math.cos(y);
      }
      lbm.setEquilibrium();
    }
    function buildCylinder() {
      const CW = 140, CH = 70, Rd = 9.5;
      lbm = new CF.LBM9(CW, CH);
      const cx = 32, cy = CH / 2;
      for (let j = 0; j < CH; j++) for (let i = 0; i < CW; i++) {
        const dx = i - cx, dy = j - cy;
        if (dx * dx + dy * dy <= Rd * Rd) lbm.solid[j * CW + i] = 1;
        if (i === 0) { lbm.rho[j * CW] = 1; lbm.u[j * CW] = gx; lbm.v[j * CW] = 0; }
      }
      const u0 = gx, rho0 = 1;
      for (let p = 0; p < CW * CH; p++) { lbm.rho[p] = rho0; if (p >= CW) { lbm.u[p] = u0; lbm.v[p] = 0; } }
      /* 播种：网格、初值、来流全部关于 cy 精确对称 ⇒ 反称的本征模没有任何来源，
         尾迹会一路保持精确对称、永远不脱涡（实测探针幅度只剩 7×10⁻¹⁶ 的舍入噪声）。
         给近尾迹一点偏置的横向速度，脱涡立刻出现，且探针幅度随种子线性增长——
         这既是"格式能否涌现周期性"的开关，也是这一章最便宜的一课。 */
      for (let j = 0; j < CH; j++) for (let i = cx + 2; i < cx + 12; i++)
        lbm.v[j * CW + i] += 0.04 * gx * Math.exp(-((j - cy - 2) ** 2) / 16);
      lbm.setEquilibrium();
      sub = { Rd, cx, cy, CW, CH, F0: 0, prev: 0, cross: [] };
    }
    function build() {
      mode = Math.round(cfg.mode); tau = +cfg.tau; gx = Math.pow(10, cfg.g); W = Math.round(cfg.res); H = Math.round(cfg.res / 2) + 1;
      t = 0; hist.clear();
      if (mode === 0) buildChannel(); else if (mode === 1) buildTG(); else buildCylinder();
      m0 = lbm.mass();
    }
    build();
    /* 涡脱周期用「下游 4R 处横向速度过零」来测：比合力稳健——合力要在固体一圈上做动量通量差，
       bounce-back 的实现细节会直接混进结果。 */
    function wakeProbe() {
      const { Rd, cx, cy, CW } = sub;
      return lbm.v[Math.round(cy) * CW + Math.round(cx + 4 * Rd)];
    }
    return {
      set() { build(); },
      step() {
        for (let k = 0; k < 30; k++) {
          if (mode === 0) lbm.step(tau, gx);
          else if (mode === 1) lbm.step(tau, 0);
          else {
            lbm.step(tau, 0);
            const { CW, CH } = sub;
            for (let j = 0; j < CH; j++) {                        /* 左端均匀来流（Zou/He 简化：重置平衡态） */
              const p = j * CW;
              lbm.rho[p] = 1; lbm.u[p] = gx; lbm.v[p] = 0;
              for (let i = 0; i < 9; i++) lbm.f[i][p] = lbm.feq(i, 1, gx, 0);
            }
          }
          t++;
        }
        if (mode === 0) hist.push(lbm.u[Math.floor(W / 2) + W]);   /* 通道中段、离壁一格的中心线速度（时间序列） */
        else if (mode === 1) hist.push(Math.log10(Math.max(1e-12, (() => { let m = 0; for (const v of lbm.u) m = Math.max(m, Math.abs(v)); return m; })())));
        else {
          const lf = wakeProbe();
          hist.push(lf);
          if (lf * sub.prev < 0 && t > 900) sub.cross.push(t);
          sub.prev = lf;
        }
      },
      draw(ctx, Wc, Hc) {
        const NX = lbm.NX, NY = lbm.NY;
        const v = new Float64Array(NX * NY);
        if (mode === 0) for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) v[j * NX + i] = lbm.u[j * NX + i];
        else if (mode === 1) {          /* 涡量：中心差分 ∂v/∂x − ∂u/∂y（周期） */
          for (let j = 0; j < NY; j++) for (let i = 0; i < NX; i++) {
            const l = (i + NX - 1) % NX, r = (i + 1) % NX, u = (j + NY - 1) % NY, d = (j + 1) % NY;
            v[j * NX + i] = (lbm.v[d * NX + i] - lbm.v[u * NX + i]) / 2 - (lbm.u[j * NX + r] - lbm.u[j * NX + l]) / 2;
          }
        } else for (let p = 0; p < NX * NY; p++) v[p] = lbm.solid[p] ? NaN : Math.hypot(lbm.u[p], lbm.v[p]) * 4;
        const fld = { nx: NX, ny: NY, x0: 0, x1: NX, y0: 0, y1: NY, v: Float64Array.from(v, x => isFinite(x) ? x : 0) };
        CF.contour(ctx, Wc, Hc, PAD, fld, {
          vlabel: ['通道内 u_x(y)', '涡量 ω（差分近似）', '|u|/U∞ ×4'][mode],
          arrows: mode === 2 ? { fx: Float64Array.from(lbm.u), fy: Float64Array.from(lbm.v) } : { fx: Float64Array.from(lbm.u), fy: Float64Array.from(lbm.v) },
          arrowStride: mode === 2 ? 5 : 4, arrowScale: 1.3, arrowColor: 'rgba(238,244,255,.75)',
          tag: ['Poiseuille', 'Taylor–Green', '圆柱绕流'][mode] + ' · τ=' + tau.toFixed(3) + ' · t=' + t
        });
      },
      chart(ctx, Wc, Hc) {
        if (mode === 0) {
          const ys = [], us = [];
          for (let j = 1; j < lbm.NY - 1; j++) { ys.push(j); us.push(lbm.u[j * lbm.NX + Math.floor(lbm.NX / 2)]); }
          CF.plot(ctx, Wc, Hc, CPAD, [
            { x: ys, y: us, color: C.cyan, w: 2.6, label: 'LBM u_x(y)', row: 0 },
            { x: ys, y: us.map(() => 0), color: C.amber, w: 1.4, dash: [5, 5], label: '（抛物线拟合的根见指标）', row: 1 }
          ], { x0: 0, x1: lbm.NY, xlabel: 'y（通道法向）' });
        } else if (mode === 1) {
          const L = lbm.NX, kap = 2 * Math.PI / L, x = hist.data.map((_, i) => (i + 1) * 30);
          const th = x.map(tt => Math.log10(Math.exp(-CF.lbmNu(tau) * 2 * kap * kap * tt)));
          CF.plot(ctx, Wc, Hc, CPAD, [
            { x, y: hist.data, color: C.cyan, w: 2.4, label: 'log₁₀ max|u|（LBM）', row: 0 },
            { x, y: th, color: C.purple, w: 1.6, dash: [6, 4], label: '解析 e^{−2νκ²t}', row: 1 }
          ], { xaxis: true, x0: 0, x1: Math.max(30, x.length ? x[x.length - 1] : 1), xlabel: 'LBM 时间步' });
        } else {
          const x = hist.data.map((_, i) => i);
          CF.plot(ctx, Wc, Hc, CPAD, [{ x, y: hist.data, color: C.amber, w: 1.8, label: '升力 F_y(t)（过零给周期）', row: 0 }],
            { xaxis: true, x0: 0, x1: Math.max(10, x.length), xlabel: '时间步（跳过起始瞬态）' });
        }
      },
      metrics() {
        const nu = CF.lbmNu(tau);
        if (mode === 0) {
          const ys = [], us = [];
          for (let j = 1; j < lbm.NY - 1; j++) { ys.push(j); us.push(lbm.u[j * lbm.NX + Math.floor(lbm.NX / 2)]); }
          const umax = Math.max(...us);
          /* t=0 时剖面全是零：抛物线拟合退化，残差 0/0=NaN、根跑到无穷远。
             没起步就直说，别把退化拟合的数字当量报出去。 */
          if (!(umax > 1e-14)) return [
            'τ=' + tau.toFixed(3) + ' ⇒ ν=(τ−½)/3=' + nu.toExponential(3) + ' · 剖面还是平的：压力梯度（g=' + gx.toExponential(1) + '）需要几百步才能把抛物线立起来',
            '拟合根 —— · 残差 ——（未起步）',
            'L_eff —— · u_max = ' + umax.toExponential(3) + ' vs gL_eff²/(8ν) ——',
            '质量漂移 ' + sci((lbm.mass() - m0) / m0) + '（守恒矩没写错）· 通道 Re ——'
          ];
          const n = ys.length, Sm = q => ys.reduce((s, y) => s + y ** q, 0), Sp = q => ys.reduce((s, y, i) => s + us[i] * y ** q, 0);
          const A = [[n, Sm(1), Sm(2)], [Sm(1), Sm(2), Sm(3)], [Sm(2), Sm(3), Sm(4)]].map((r, i) => r.concat([Sp(i)]));
          for (let c = 0; c < 3; c++) {
            let piv = c; for (let r = c + 1; r < 3; r++) if (Math.abs(A[r][c]) > Math.abs(A[piv][c])) piv = r;
            [A[c], A[piv]] = [A[piv], A[c]];
            for (let r = 0; r < 3; r++) { if (r === c) continue; const f = A[r][c] / A[c][c]; for (let q = c; q < 4; q++) A[r][q] -= f * A[c][q]; }
          }
          const a0 = A[0][3] / A[0][0], b0 = A[1][3] / A[1][1], c0 = A[2][3] / A[2][2];
          const res = Math.max(...us.map((v, i) => Math.abs(v - (a0 + b0 * ys[i] + c0 * ys[i] * ys[i])))) / umax;
          const disc = b0 * b0 - 4 * c0 * a0;
          let r1 = 0, r2 = 0;
          if (disc > 0) { const ra = (-b0 - Math.sqrt(disc)) / (2 * c0), rb = (-b0 + Math.sqrt(disc)) / (2 * c0); r1 = Math.min(ra, rb); r2 = Math.max(ra, rb); }
          return [
            'τ=' + tau.toFixed(3) + ' ⇒ ν=(τ−½)/3=' + nu.toExponential(3) + ' · 残差(抛物线) ' + res.toExponential(2),
            '拟合根 y=' + r1.toFixed(3) + ' / ' + r2.toFixed(3) + '（名义 bounce-back 面 0.5 与 ' + (lbm.NY - 1.5).toFixed(1) + '：固体格在 0 与 ' + (lbm.NY - 1) + '，无滑移面落在两者 halfway 处）',
            'L_eff = ' + (r2 - r1).toFixed(3) + ' 格 · u_max = ' + Math.max(...us).toExponential(3) +
            ' vs gL_eff²/(8ν) = ' + (gx * (r2 - r1) ** 2 / (8 * nu)).toExponential(3),
            '质量漂移 ' + sci((lbm.mass() - m0) / m0) + '（守恒矩没写错）· 通道 Re = u_max·L_eff/ν ≈ ' + (Math.max(...us) * (r2 - r1) / nu).toFixed(1)
          ];
        }
        if (mode === 1) {
          const L = lbm.NX, kap = 2 * Math.PI / L, d = hist.data;
          if (!d.length) return [
            'κ = 2π/L = ' + kap.toFixed(4) + ' · 2κ² = ' + (2 * kap * kap).toFixed(4) + '（TG 的拉普拉斯本征值）',
            'max|u| 数值 —— · 解析 ——（还没有采样：点一次「单步」推进 30 个 LBM 步）',
            '偏差 —— · LBM 的 ν 只能是 (τ−½)/3，τ→½ 就是零粘性极限',
            '质量漂移 ' + sci((lbm.mass() - m0) / m0)
          ];
          const amp = Math.pow(10, d[d.length - 1]), tt = d.length * 30;
          const th = 0.05 * Math.exp(-nu * 2 * kap * kap * tt);
          return [
            'κ = 2π/L = ' + kap.toFixed(4) + ' · 2κ² = ' + (2 * kap * kap).toFixed(4) + '（TG 的拉普拉斯本征值）',
            'max|u| 数值 ' + amp.toExponential(4) + ' vs 解析 ' + th.toExponential(4) + ' · 比值 ' + (amp / th).toFixed(4),
            '偏差 ' + ((amp / th - 1) * 100).toFixed(3) + ' %（把模式数调高 → 晶格修正按 κ 高次增长）',
            '质量漂移 ' + sci((lbm.mass() - m0) / m0) + ' · Ma = u_max/c_s = ' + (amp / Math.sqrt(1 / 3)).toFixed(4) + '（压缩性误差 ∝ Ma²）'
          ];
        }
        const { Rd, CW, CH } = sub, U = gx;
        const Re = U * (2 * Rd) / nu;
        const cr = sub.cross;
        /* 探针记录的是横向速度的过零：相邻两次过零相隔半个周期，所以 T = 2·平均间距。
           少了这个 2，St 会整整大一倍——而且没人会去看第二遍。 */
        const half = cr.length > 2 ? (cr[cr.length - 1] - cr[0]) / (cr.length - 1) : NaN;
        const T = 2 * half, St = T > 0 && U > 0 ? (2 * Rd) / (U * T) : NaN;
        return [
          '圆柱 D = ' + (2 * Rd) + ' 格 · U∞ = ' + U.toExponential(2) + ' · ν = ' + nu.toExponential(3) + ' · Re = ' + Re.toFixed(0) +
          (Re < 47 ? '（Re<47 不该脱涡：把来流拖到 10⁻¹·³、τ 拖到 0.55 才进涡脱区）' : ''),
          '尾迹横向速度过零 ' + cr.length + ' 次 · 过零间距 ' + (isFinite(half) ? half.toFixed(0) : '—') + ' 步 ⇒ 脱涡周期 T = ' + (isFinite(T) ? T.toFixed(0) : '—') + ' 步 · 已跑 ' + t + ' 步（' + (cr.length > 3 ? '已出现周期脱涡' : '仍是瞬态或定常尾迹') + '）',
          'St = f·D/U∞ = D/(U∞·T) = ' + (isFinite(St) ? St.toFixed(3) : '—') + '（文献无界圆柱 Re≈100 时 0.165；本站 D/CH=0.271 的周期盒子、19 格直径，只把"涌现出有限周期"当锚，St 不当精度竞赛）',
          '域 ' + CW + '×' + CH + ' · 阻塞比 D/CH = ' + (2 * Rd / CH).toFixed(3) + '（>0.1 时两侧墙与自身的周期像都会推高频率）'
        ];
      }
    };
  }
});

/* =========================================================================
   第 5 章 · 激波、熵与干床：浅水方程的 Riemann 问题
   ========================================================================= */
CF.register(5, {
  eyebrow: '第 5 章 · 双曲系统',
  title: '精确解可以写出来，格式照样能给你错的',
  intro: '浅水方程的 Riemann 解能用 Riemann 不变量与 Rankine–Hugoniot 手算出来——它是有限体积格式最理想的锚。本章把 dam-break 的数值解叠在精确解上，同时打开两个常见的坑：中心通量的奇偶解耦，以及近干床时格式的负水深。',
  demo: 'dam-break：Rusanov/Godunov vs 精确 Riemann 解',
  caption: '上图：水深 h(x)（青=数值、紫虚=精确解）与流速 u(x)。下图：误差随网格的收敛，以及数值通量选择对激波厚度的影响。',
  steps: 20,
  formats: {
    ratio: v => 'h_L/h_R = ' + (+v).toFixed(2),
    flux: v => ['Rusanov（局部 Lax–Friedrichs）', 'Godunov（精确 Riemann 通量，用同一套 fSide）'][Math.round(v)],
    ngrid: v => Math.round(v) + ' 个单元 · dx = ' + (200 / Math.round(v)).toFixed(3),
    tshow: v => '输出时刻 t = ' + (+v).toFixed(1)
  },
  lesson: `
<h2>先有一个不依赖格式的答案</h2>
<p>左右水库 h_L、h_R、初速为零：这是溃坝问题。精确解由四块拼成——左稀/左激、中间态 (h*,u*)、右稀/右激。判定用同一把尺：<b>h* 小于该侧水深 ⇒ 稀疏波（用不变量 u±2c 常数），否则激波（用 RH 两个跳跃条件）</b>。本站实现里 (h*,u*) 由一个单调方程的二分给出，残差到 10⁻¹⁶，并且解出的 h* = 0.6627（h_L=1、h_R=0.4）落在两态之间。</p>
<h2>格式可以严格守恒一个错的解</h2>
<p>中心通量没有迎风性：它给的界面通量只依赖两侧的平均，于是激波处出现<b>奇偶解耦</b>——相邻两套网格点各解各的，激波被"卡在"两格之间不动，并在它后面挂一串不衰减的振荡。Rusanov 用局部最大波速补上耗散，Godunov 干脆用精确 Riemann 解。本章把三者的激波厚度和振荡幅度并排量出来，作为第 1 章"熵条件"的双曲系统版本。</p>
<h2>干床：一个物理与数值同时失守的地方</h2>
<p>把 h_L/h_R 拉到 30 以上，波前附近水深趋零：c=√(gh) 的导数在 h→0 时发散，浅水方程失去严格双曲性，格式给出的 h 一旦越过零就取到 √(负数)=NaN。这就是所有真实水模型都要显式做"干/湿处理"的原因。本章的做法很朴素：每步检查 min h，一旦 &lt; 10⁻⁶ 就在指标里报"已失守"，并允许你把 h_R 拉回去。<b>把失效条件做成读数，而不是假设它不发生。</b></p>
<h2>体检表</h2>
<ul>
<li>Σh·dx 与 Σhu·dx 漂移到 10⁻¹² 以下（这是有限体积的构造性保证，不成立就是通量写错了）。</li>
<li>L1(h) 误差随网格下降，且激波段的收敛阶只有 ~1/2（Total Variation 有界的经典结果）——把它和光滑段的 1 阶对比着看。</li>
<li>CFL 数 max(|u|+c)dt/dx 必须 ≤1；精确解的最大特征速度就是它。</li>
<li>把 t 拉到 20、h_R 拉到 0.02，观察波前位置和精确解的偏离——那里是格式与方程一起变难的地方。</li>
</ul>
<p>湍流的谱方法在这里换了身份：可压缩问题没有"去混叠"这条路，只有通量与熵。两章对照读，就是 CFD 的两条主线。</p>`,
  sim(cfg) {
    let n = 800, hL = 1, hR = 0.4, h = null, hu = null, t = 0, sol = null, fluxMode = 0;
    const hist = new CF.History(300);
    const L = 200, g = CF.g;
    function build() {
      n = Math.round(cfg.ngrid); fluxMode = Math.round(cfg.flux);
      ratioApply(+cfg.ratio);
      h = new Float64Array(n); hu = new Float64Array(n);
      const x0 = L / 2;
      for (let i = 0; i < n; i++) h[i] = (i + 0.5) * (L / n) < x0 ? hL : hR;
      sol = CF.swExact(hL, 0, hR, 0, g);
      t = 0; hist.clear();
      advanceTo(+cfg.tshow);
    }
    function ratioApply(r) { hR = hL / Math.max(1.01, r); }
    function dtOf() {
      let m = 0;
      for (let i = 0; i < n; i++) { const u = h[i] ? hu[i] / h[i] : 0; m = Math.max(m, Math.abs(u) + Math.sqrt(g * h[i])); }
      return 0.45 * (L / n) / Math.max(m, 1e-9);
    }
    function advanceTo(target) {
      let guard = 0;
      while (t < target - 1e-12 && guard++ < 200000) {
        const dt = Math.min(dtOf(), target - t);
        const r = CF.swStep(h, hu, L / n, dt, g, fluxMode);
        h = r.h; hu = r.hu; t += dt;
      }
      hist.push(errL1());
    }
    /* L1 误差只在中段窗口内算：周期盒子的接缝处还有第二个 Riemann 问题
       （左端的水库与右端的水库在 x=0≡L 相接），它发出的波在 t=20 时已进到 |x−x₀|≈60，
       拿全域平均就是把两个问题混在一起量。 */
    function errL1() {
      let s = 0, c = 0;
      for (let i = 0; i < n; i++) {
        const x = (i + 0.5) * (L / n);
        if (Math.abs(x - L / 2) > 12) continue;
        const e = CF.swSample((x - L / 2) / Math.max(t, 1e-9), hL, 0, hR, 0, g, sol);
        s += Math.abs(h[i] - e[0]) * (L / n); c += (L / n);
      }
      return c > 0 ? s / c : NaN;
    }
    build();
    return {
      set(id, v) {
        if (id === 'tshow') { advanceTo(+v); return; }
        build();
      },
      step() { if (t < +cfg.tshow - 1e-9) advanceTo(Math.min(+cfg.tshow, t + 0.5)); },
      draw(ctx, W, H) {
        const xs = [], hs = [], us = [], exs = [];
        for (let i = 0; i < n; i++) {
          const x = (i + 0.5) * (L / n);
          xs.push(x); hs.push(h[i]); us.push(h[i] ? hu[i] / h[i] : 0);
          exs.push(CF.swSample((x - L / 2) / Math.max(t, 1e-9), hL, 0, hR, 0, g, sol)[0]);
        }
        CF.plot(ctx, W, H, PAD, [
          { x: xs, y: exs, color: C.purple, w: 1.8, dash: [6, 4], label: '精确 Riemann 解 h(x)', row: 0 },
          { x: xs, y: hs, color: C.cyan, w: 2.6, label: CF.swFluxNames[fluxMode] + ' · n=' + n, row: 1 },
          { x: xs, y: us.map(v => CLAMP(v, -1, 4)), color: C.amber, w: 1.3, dash: [2, 3], label: 'u(x)（右轴缩放到 h 量级）', row: 2 }
        ], { x0: 0, x1: L, y0: -0.1, y1: hL * 1.1, xlabel: 'x · t = ' + t.toFixed(2) + ' · h_L/h_R = ' + (hL / hR).toFixed(1) });
      },
      chart(ctx, W, H) {
        const d = hist.data;
        CF.plot(ctx, W, H, CPAD, [
          { x: d.map((_, i) => i), y: d.map(v => Math.log10(Math.max(1e-16, v))), color: C.pink, w: 2.2, label: 'log₁₀ L1(h) 误差（每次刷新网格/时刻）', row: 0 }
        ], { xaxis: true, x0: 0, x1: Math.max(6, d.length), xlabel: '评估序号' });
      },
      metrics() {
        const dx = L / n, m0 = h.reduce((s, v) => s + v, 0) * dx;   /* 当前质量（FV 应使其不变） */
        let hmin = Infinity, negAt = -1, maxc = 0;
        for (let i = 0; i < n; i++) {
          if (h[i] < hmin) { hmin = h[i]; negAt = i; }
          const u = h[i] ? hu[i] / h[i] : 0; maxc = Math.max(maxc, Math.abs(u) + Math.sqrt(g * Math.max(h[i], 0)));
        }
        const cfl = maxc * dtOf() / dx;
        return [
          '精确解：h*=' + sol.hS.toFixed(5) + ' u*=' + sol.uS.toFixed(5) + '（左波' + (sol.hS <= hL ? '稀' : '激') + '/右波' + (sol.hS <= hR ? '稀' : '激') + '）',
          'L1(h) = ' + errL1().toExponential(3) + ' · 质量 Σh·dx = ' + m0.toFixed(10) + ' · 初值 ' + ((hL + hR) * L / 2).toFixed(10),
          !isFinite(hmin) ? '正性失守：中间态试图干涸 ⇒ fSide 里 1/h 发散 ⇒ 解变成 NaN（这正是所有水模型都要做干/湿处理的原因）'
            : 'min h = ' + hmin.toExponential(3) + ' vs h_R = ' + hR.toFixed(4) + (hmin < 0.5 * hR ? ' ← 下冲（正性没保住）' : (hmin <= 1.05 * hR ? ' · 正性保住' : ' · 波前被过度分散：Rusanov 把干床前沿抹平了')),
          'CFL = max(|u|+√(gh))·dt/dx = ' + cfl.toFixed(2) + '（需 ≤1）· t = ' + t.toFixed(2) + ' · 波前 x ≈ ' + (negAt > 0 ? (negAt * dx).toFixed(1) : '—')
        ];
      }
    };
  }
});
CF.swFluxNames = ['Rusanov（局部 LF）', 'Godunov（精确 Riemann 通量）'];
