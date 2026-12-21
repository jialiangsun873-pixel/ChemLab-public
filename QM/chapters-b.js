/* QM Lab 第 6-23 章：氢原子、H2+ LCAO、SCF、CI、VQE、SIE、MP2、KS-DFT、高斯积分、解离、优化、Ehrenfest、极化率、HeH⁺、阶梯、电离能、软件对照、误差预算 */

const fact = n => { let f = 1; for (let i = 2; i <= n; i++) f *= i; return f; };
const binom = (n, k) => fact(n) / (fact(k) * fact(n - k));
function genLaguerre(k, alpha, x) {
  let s = 0;
  for (let m = 0; m <= k; m++) s += (-1) ** m * binom(k + alpha, k - m) * x ** m / fact(m);
  return s;
}

/* ============ 第 6 章 ============ */
QM.register(6, {
  eyebrow: '第 6 章 · 解析体系',
  title: '氢原子：能级、径向分布与节点定理',
  intro: '库仑势是教科书里唯一能写出闭式解的真实原子。本章把 R_nl(r) 的解析公式直接画出来，验证能量只看 n、节点数等于 n-l-1、以及 1s⊕2s 叠加态的量子呼吸。',
  demo: '氢原子径向分布台',
  caption: '紫色虚线为有效势 V_eff = -1/r + l(l+1)/2r²，横线是 E_n，青色曲线为径向密度 P(r)=r²|R|²。运行时：若 l=0，绿色曲线显示 1s 与所选 ns 态等权叠加的含时密度在呼吸振荡。',
  steps: 2,
  formats: { n: v => String(v), l: v => String(v) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>记住三套量子数与三个守恒量的对应：n↔能量、l↔角动量、m↔取向。</li>
        <li>验证节点定理：径向函数有 n-l-1 个节点；P(r) 的最概然半径随 l 外移。</li>
        <li>理解叠加态才有含时 observable：定态密度不随时间变化。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 解析解一览</h3>
      <div class="formula">E<sub>n</sub> = -1/(2n²) Ha　ψ<sub>nlm</sub> = R<sub>nl</sub>(r)·Y<sub>lm</sub>(θ,φ)　R<sub>nl</sub> ∝ e<sup>-r/n</sup>(2r/n)<sup>l</sup> L<sub>n-l-1</sub><sup>2l+1</sup>(2r/n)<small>ℏ=m<sub>e</sub>=e=1（原子单位）。拉盖尔多项式 L 由引擎按定义式逐项求和——这就是"解析"在代码里的样子。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>态</th><th>E (Ha)</th><th>径向节点</th><th>⟨r⟩ (a₀)</th></tr></thead><tbody>
        <tr><td>1s</td><td>-0.500</td><td>0</td><td>1.5</td></tr>
        <tr><td>2s</td><td>-0.125</td><td>1</td><td>6.0</td></tr>
        <tr><td>2p</td><td>-0.125</td><td>0</td><td>5.0</td></tr>
        <tr><td>3d</td><td>-0.0556</td><td>0</td><td>10.5</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 简并、兰姆位移与"下一步"</h3>
      <p>非相对论薛定谔方程里 2s 与 2p 精确简并——只依赖 n。真实的氢原子谱线显示它们差约 1057 MHz（兰姆位移），这来自量子电动力学的真空涨落，是本章模型之外的物理。</p>
      <div class="note"><strong>为什么还要数值求解？</strong>氢原子之后，任何多电子体系都没有闭式解。第 5 章的"基组 + 对角化"和第 7-9 章的自洽场，就是把这里能验证的答案变成可以推广的算法。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>固定 l=0，扫 n=1..4：数 P(r) 曲线与横轴的交点数，应为 n-1。</li>
        <li>n=2、l=1：最概然半径跳到 4 a₀，且没有节点——离心势垒把电子推出去了。</li>
        <li>n=2、l=0 后运行：绿色叠加密度以 ΔE = 0.375 Ha 的周期（约 17.4 a.u.）呼吸。</li>
      </ol>
      <div class="observation">观察：单一本征态的 P(r) 与时间无关；只有叠加态才振荡——"定态"这个名字是字面意思。</div>
    </section>`,
  sim(cfg) {
    let t = 0;
    const NR = 400, RMAX = 28;
    function Rnl(n, l, r) {
      const rho = 2 * r / n, k = n - l - 1;
      const N = Math.sqrt((2 / n) ** 3 * fact(k) / (2 * n * fact(k + 2 * l + 1)));
      return N * Math.exp(-rho / 2) * rho ** l * genLaguerre(k, 2 * l + 1, rho);
    }
    function curves() {
      const l = Math.min(cfg.l, cfg.n - 1);
      const xs = [], P = [], Veff = [], P1 = [];
      for (let i = 0; i < NR; i++) {
        const r = 1e-4 + i / (NR - 1) * RMAX;
        xs.push(r);
        const R = Rnl(cfg.n, l, r);
        P.push(r * r * R * R);
        P1.push(r * r * Rnl(1, 0, r) ** 2);
        Veff.push(Math.max(-1.6, -1 / r + l * (l + 1) / (2 * r * r)));
      }
      return { xs, P, Veff, P1, l };
    }
    return {
      step() { t += 0.06; },
      draw(ctx, W, H) {
        const c = curves();
        const En = -1 / (2 * cfg.n * cfg.n);
        const series = [
          { x: c.xs, y: c.Veff, color: QM.colors.purple, label: 'V_eff', w: 1.4, dash: [5, 4] },
          { x: c.xs, y: c.P.map(v => v * 2), color: QM.colors.cyan, label: 'P(r)=r²|R|²', fill: true },
          { x: c.xs, y: c.xs.map(() => En), color: QM.colors.amber, label: 'E_n', w: 1.2 }
        ];
        if (c.l === 0 && cfg.n > 1) {
          const E2 = -1 / (2 * cfg.n * cfg.n), dE = E2 + 0.5;
          const mix = c.xs.map((r, i) => {
            const A = Math.sqrt(c.P1[i]), B = Math.sqrt(c.P[i]);
            return 0.5 * (c.P1[i] + c.P[i] + 2 * A * B * Math.cos(dE * t)) * 2;
          });
          series.push({ x: c.xs, y: mix, color: QM.colors.green, label: '含时叠加', w: 1.8 });
        }
        QM.plot(ctx, W, H, { l: 44, r: 10, t: 12, b: 20 }, series, { x0: 0, x1: RMAX, y0: -0.6 });
      },
      chart(ctx, W, H) {
        QM.frame(ctx, W, H, { l: 44, r: 10, t: 10, b: 14 });
        const iw = W - 54, ih = H - 24;
        ctx.font = '11px ui-monospace, Consolas, monospace';
        for (let n = 1; n <= 5; n++) {
          const E = -1 / (2 * n * n);
          const y = 10 + ih * (E + 0.55) / 0.52;
          ctx.strokeStyle = n === cfg.n ? QM.colors.cyan : '#31507c';
          ctx.lineWidth = n === cfg.n ? 2.5 : 1.2;
          ctx.beginPath(); ctx.moveTo(54, y); ctx.lineTo(54 + iw * (0.3 + n * 0.12), y); ctx.stroke();
          ctx.fillStyle = n === cfg.n ? QM.colors.cyan : QM.colors.text;
          ctx.textAlign = 'left';
          ctx.fillText('n=' + n + '  ' + E.toFixed(4), 58 + iw * (0.3 + n * 0.12), y + 4);
        }
      },
      metrics() {
        const l = Math.min(cfg.l, cfg.n - 1);
        const En = -1 / (2 * cfg.n * cfg.n);
        return [En.toFixed(4), (0.5 * (3 * cfg.n * cfg.n - l * (l + 1))).toFixed(2), String(cfg.n - l - 1), (En + 0.5).toFixed(4)];
      }
    };
  }
});

/* ============ 第 7 章 ============ */
QM.register(7, {
  eyebrow: '第 7 章 · 第一个分子',
  title: 'H₂⁺：LCAO、广义本征值与化学键的量子起源',
  intro: '两个质子共享一个电子。用两个 1s 原子轨道做线性组合，把 2×2 广义本征值问题 (Hc = ES·c) 沿核间距 R 解一边，成键与反键曲线、平衡键长、解离极限就全部出现了。',
  demo: 'LCAO 势能曲线扫描台',
  caption: '运行时代码自动沿 R 往复扫描；青色点标记当前位置。上方曲线为成键 1σg 与反键 1σu 总能（含质子互斥 1/R），右侧画出该 R 下电子密度沿键轴的剖面。',
  steps: 2,
  formats: { R: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>掌握重叠矩阵 S：原子轨道不正交，本征问题从 Hc=Ec 升级为 Hc=ES·c。</li>
        <li>理解成键来自"重叠区密度堆积 + 电子同时被两核吸引"，反键有节面。</li>
        <li>读出三条能量账：解离极限 -0.5 Ha、势阱深度、以及最小基组的欠估。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 解析矩阵元</h3>
      <div class="formula">S = e<sup>-R</sup>(1 + R + R²/3)　H<sub>aa</sub> = -½ + e<sup>-2R</sup>(1+1/R) - 1/R　H<sub>ab</sub> = -½S - e<sup>-R</sup>(1+R)<small>E±(R) = (H_aa ± H_ab)/(1 ± S) + 1/R，最后一项是质子-质子排斥。这些积分全部可以手算——单电子 1s 的福利。</small></div>
      <div class="process-flow"><span>选基 {1s_A, 1s_B}</span><b>→</b><span>算 S、H 矩阵</span><b>→</b><span>解 2×2 广义本征值</span><b>→</b><span>扫描 R</span><b>→</b><span>得势能曲线</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 为什么最小基组不够</h3>
      <p>指数固定 ζ=1 的 1s 在成键区"太胖"。优化轨道指数或加进 2pσ 之后，势阱从 Dₑ ≈ 0.06 Ha 加深到接近实验的 0.10 Ha（精确非绝热值 0.103 Ha）。收敛逻辑与第 5 章的基组台阶一模一样。</p>
      <div class="note"><strong>对称性提醒：</strong>同核双原子下 H、S 都可以按 g/u 对称性分块对角化——对称性越强，能跳过的矩阵元越多。这是所有量子化学程序的第一个优化。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>运行自动扫描：势阱最低点在 R ≈ 2.5 a₀ 附近，Dₑ ≈ 0.06 Ha——化学键的能量尺度。</li>
        <li>拖到 R = 6：E₊ → -0.5，E₋ → -0.5 + 2S·…也在 -0.5 附近汇合——解离为 H + p⁺。</li>
        <li>拖到 R &lt; 1：两条曲线一起被 1/R 举上天空——泡利原理之外还有静电力。</li>
      </ol>
      <div class="observation">观察：反键曲线在任意 R 都比解离极限高——它没有势阱，撑不住分子。成键/反键之差 ≈ 2|H_ab - S·H_aa|，正比于重叠。</div>
    </section>`,
  sim(cfg) {
    let R = cfg.R, dir = 1;
    function mats(r) {
      const S = Math.exp(-r) * (1 + r + r * r / 3);
      const Haa = -0.5 + Math.exp(-2 * r) * (1 + 1 / r) - 1 / r;
      const Hab = -0.5 * S - Math.exp(-r) * (1 + r);
      const Eb = (Haa + Hab) / (1 + S) + 1 / r;
      const Ea = (Haa - Hab) / (1 - S) + 1 / r;
      return { S, Haa, Hab, Eb, Ea };
    }
    let best = { R: 0, E: 1e9 };
    for (let r = 0.8; r <= 6; r += 0.01) { const e = mats(r).Eb; if (e < best.E) best = { R: r, E: e }; }
    return {
      set(id, v) { if (id === 'R') R = v; },
      step() {
        R += dir * 0.03;
        if (R > 6) { R = 6; dir = -1; }
        if (R < 0.8) { R = 0.8; dir = 1; }
      },
      draw(ctx, W, H) {
        const xs = [], eb = [], ea = [];
        for (let r = 0.8; r <= 6; r += 0.05) { const m = mats(r); xs.push(r); eb.push(m.Eb); ea.push(m.Ea); }
        QM.plot(ctx, W, H, { l: 48, r: 10, t: 12, b: 20 }, [
          { x: xs, y: eb, color: QM.colors.cyan, label: '1σg 成键', w: 2.2 },
          { x: xs, y: ea, color: QM.colors.pink, label: '1σu 反键', w: 1.8, dash: [6, 4] },
          { x: [xs[0], xs[xs.length - 1]], y: [-0.5, -0.5], color: QM.colors.text, label: '解离极限 H + p⁺', w: 1, dash: [2, 4] },
          { x: [R, R], y: [mats(R).Eb, mats(R).Ea], color: QM.colors.amber, w: 3 }
        ], { x0: 0.8, x1: 6 });
      },
      chart(ctx, W, H) {
        const n = 220, xs = [], dens = [], anti = [];
        const { S } = mats(R);
        for (let i = 0; i < n; i++) {
          const x = -7 + i / (n - 1) * 14; xs.push(x);
          const fa = Math.exp(-Math.abs(x + R / 2)) / Math.sqrt(Math.PI);
          const fb = Math.exp(-Math.abs(x - R / 2)) / Math.sqrt(Math.PI);
          dens.push((fa + fb) ** 2 / (2 * (1 + S)));
          anti.push((fa - fb) ** 2 / (2 * (1 - S)));
        }
        QM.plot(ctx, W, H, { l: 48, r: 10, t: 10, b: 16 }, [
          { x: xs, y: dens, color: QM.colors.cyan, label: 'σg 电子密度（键轴剖面）', fill: true, w: 2 },
          { x: xs, y: anti, color: QM.colors.pink, label: 'σu', w: 1.4, dash: [5, 4] },
          { x: [-R / 2, R / 2], y: [0, 0], color: QM.colors.amber, w: 0 }
        ], { x0: -7, x1: 7 });
        const X = x => 48 + (x + 7) / 14 * (W - 58);
        ctx.fillStyle = QM.colors.amber;
        for (const p of [-R / 2, R / 2]) { ctx.beginPath(); ctx.arc(X(p), H - 16, 5, 0, 7); ctx.fill(); }
      },
      metrics() {
        const m = mats(R);
        return [R.toFixed(2), m.Eb.toFixed(4), m.Ea.toFixed(4), 'Rₑ=' + best.R.toFixed(2) + ' Dₑ=' + (-0.5 - best.E).toFixed(3)];
      }
    };
  }
});

/* ============ 第 8 章 ============ */
const DVR = {
  build(N, L) {
    const dx = L / N, x = [];
    for (let i = 0; i < N; i++) x.push((i - N / 2) * dx);
    const T = []; for (let i = 0; i < N; i++) T.push(new Array(N).fill(0));
    for (let i = 0; i < N; i++) {
      T[i][i] = 1 / dx / dx;
      if (i > 0) T[i][i - 1] = -0.5 / dx / dx;
      if (i < N - 1) T[i][i + 1] = -0.5 / dx / dx;
    }
    return { N, L, dx, x, T };
  },
  applyV(T, vvec) { return T; }
};

QM.register(8, {
  eyebrow: '第 8 章 · 自洽场',
  title: 'SCF：当哈密顿量依赖于它自己的解',
  intro: '电子间相互作用让 H 变成"要解的波函数的函数"。Hartree 平均场把两体问题折叠成单体：猜密度 → 造有效势 → 对角化 → 得新密度 → 混合 → 直到不动点。这就是 1930 年代以来一切量子化学程序的心脏。',
  demo: 'Hartree 自洽迭代台：一维双电子',
  caption: '橙色为外势 V_ext，紫色虚线为 Hartree 势 V_H[ρ]，青色为密度 ρ(x)。每"单步"执行一次 SCF 迭代；随相互作用 g 增大，密度被推开、轨道能 ε 抬高。',
  steps: 1,
  formats: { g: v => v.toFixed(1), trap: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>写出一行 SCF 循环：F[ρ] → 对角化 → 占据 → 混合 → 收敛判据。</li>
        <li>理解为什么必须"混合"：直接迭代是逐点映射的不动点加速问题。</li>
        <li>会算总能量中的双计数修正：E = 2ε - ½∫∫ρWρ。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 有效单粒子方程</h3>
      <div class="formula">[ -½∂²ₓ + V<sub>ext</sub>(x) + ∫ρ(x′)W(x-x′)dx′ ] φ(x) = εφ(x)　ρ = 2|φ|²<small>闭壳层双电子共享同一空间轨道（泡利原理的福利）。W 用软化排斥 e^{-x²/2}/√(2π)·g，卷积在 64 点 DVR 网格上直接双重求和。</small></div>
      <div class="process-flow"><span>猜 ρ=0</span><b>→</b><span>F = T + Vext + ρ*W</span><b>→</b><span>Jacobi 对角化</span><b>→</b><span>ρ′ = 2|φ₀|²</span><b>→</b><span>自适应 α 混合</span><b>→</b><span>判据 |Δρ| &lt; 10⁻⁵?</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 对角化在做什么</h3>
      <p>引擎把 -½∂² 写成三对角有限差分矩阵（DVR），每步 SCF 对 64×64 实对称矩阵跑一次 Jacobi 旋转。第 5 章的矩阵本征问题在这里完全兑现成"化学"。</p>
      <div class="note"><strong>真实程序的区别只在于规模：</strong>基函数换成高斯型轨道、矩阵变成几万个、积分用 Obara-Saika 递推——循环本身与本章一字不差。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>g = 0：几步就收敛（平方可积基态就是答案），ε = 单粒子基态能 0.386。</li>
        <li>g = 3：约需 60-80 次迭代；残差曲线呈几何衰减，混合系数 α 会自动变小。</li>
        <li>把 g 拖到 8：收敛需要 150 步以上，密度被排斥撑开、轨道能升到 3.4——库仑排斥与约束势在争地盘，这是强关联问题的入门版。</li>
      </ol>
      <div class="observation">观察：收敛后总能量 E = 2ε - ½∫ρV_H，比 2ε 低——不加双计数修正就会把相互作用能算两遍。</div>
    </section>`,
  sim(cfg) {
    const { N, L, dx, x, T } = DVR.build(64, 16);
    let rho, psi, eps, iter = 0, residual = 1, vext, converged;
    const hist = new QM.History(120), histR = new QM.History(120);
    function W(u) { return cfg.g * Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI); }
    function build() {
      vext = x.map(v => 0.5 * cfg.trap * v * v);
      rho = new Array(N).fill(0);
      psi = null; iter = 0; residual = 1; converged = false;
      hist.clear(); histR.clear();
    }
    build();
    function hartree(rho_) {
      const v = new Array(N);
      for (let i = 0; i < N; i++) {
        let s = 0;
        for (let j = 0; j < N; j++) s += rho_[j] * W(x[i] - x[j]) * dx;
        v[i] = s;
      }
      return v;
    }
    return {
      set() { build(); },
      step() {
        iter++;
        const vh = hartree(rho);
        const F = []; for (let i = 0; i < N; i++) F.push(T[i].slice());
        for (let i = 0; i < N; i++) F[i][i] += vext[i] + vh[i];
        const ev = QM.jacobi(F, N);
        const newPsi = ev.vectors[0].slice();
        let nrm = 0; for (let i = 0; i < N; i++) nrm += newPsi[i] ** 2 * dx;
        const a = 1 / Math.sqrt(nrm);
        for (let i = 0; i < N; i++) newPsi[i] *= a;
        const newRho = newPsi.map(v => 2 * v * v);
        let res = 0;
        for (let i = 0; i < N; i++) res = Math.max(res, Math.abs(newRho[i] - rho[i]) * dx);
        const mix = Math.min(0.4, Math.max(0.05, 1.2 * res));
        for (let i = 0; i < N; i++) rho[i] += mix * (newRho[i] - rho[i]);
        psi = newPsi; eps = ev.values[0]; residual = res;
        if (res < 1e-5) converged = true;
        hist.push(eps); histR.push(res);
      },
      draw(ctx, W_, H) {
        const vh = rho ? hartree(rho) : new Array(N).fill(0);
        const vmax = Math.max(...vext, ...vh, 0.1);
        const dmax = Math.max(...rho, 1e-6);
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 12, b: 20 }, [
          { x, y: vext.map(v => v / vmax * 0.9), color: QM.colors.amber, label: 'V_ext（缩放到 0.9）', w: 1.6, dash: [5, 4] },
          { x, y: vh.map(v => v / vmax * 0.9), color: QM.colors.purple, label: 'V_H[ρ]', w: 1.6 },
          { x, y: rho.map(v => v / dmax), color: QM.colors.cyan, label: 'ρ / max', fill: true, w: 2 }
        ], { x0: -12, x1: 12, y0: 0 });
      },
      chart(ctx, W_, H) {
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 8, b: 16 }, [
          hist.series('ε', QM.colors.cyan, 0),
          histR.series('|Δρ|', QM.colors.green, 1)
        ]);
      },
      metrics() {
        if (!psi) return ['0', '—', '—', '按运行'];
        let eH = 0;
        const vh = hartree(rho);
        for (let i = 0; i < N; i++) eH += 0.5 * rho[i] * vh[i] * dx;
        return [String(iter), eps.toFixed(5), (2 * eps - eH).toFixed(5), converged ? '已收敛' : residual.toExponential(1)];
      }
    };
  }
});

/* ============ 第 9 章 ============ */
QM.register(9, {
  eyebrow: '第 9 章 · 平均场之外',
  title: '相关能：从 Hartree-Fock 到组态相互作用',
  intro: '平均场给每个电子一条"平滑走廊"，但真实电子会互相闪避——瞬时无关联让精确能量永远低于 HF。把双激发组态加进本征问题（CI），相关能以可见的台阶一块块落回来。',
  demo: 'CI 级联台：每运行一步加一个组态',
  caption: '上方：前 4 个平均场轨道 |φᵢ|² 与外势。下方：E(K) 随 CI 空间扩大单调下降，虚线是 HF 上限、点是 FCI 极限。每一步 = 把第 K 个双占据组态 φ_K² 加入变分空间。',
  steps: 1,
  formats: { g: v => v.toFixed(1), trap: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>定义 E_corr = E_exact - E_HF &lt; 0，并看到它随相互作用 g 增长。</li>
        <li>理解 CI 就是第 5 章变分法在"组态空间"里的重演：单调下降、上限、收敛。</li>
        <li>认识"动态相关"的图像：距离相关的库仑空洞（cusp）。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 双电子两轨道玩具模型</h3>
      <p>取第 8 章平均场的 4 个空间轨道 {φ₁..φ₄}，单重配对空间只保留双占据组态 Φ_K = φ_K(x₁)φ_K(x₂)。矩阵元全部是网格求和：</p>
      <div class="formula">H<sub>KK</sub> = 2h<sub>KK</sub> + ∫∫ρ<sub>K</sub>(1)W(1-2)ρ<sub>K</sub>(2)　H<sub>KL</sub> = ∫∫q<sub>KL</sub>(1)W q<sub>KL</sub>(2)，q<sub>KL</sub>=φ_Kφ_L<small>非对角元恒为正 → 基态是各双激发组态的同相叠加——"电子在彼此周围挖空洞"需要所有组态干涉相长。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>CI 空间</th><th>物理含义</th><th>能量行为</th></tr></thead><tbody>
        <tr><td>K=1</td><td>只有 HF 参考</td><td>变分上界，缺瞬时关联</td></tr>
        <tr><td>K=2</td><td>+ 最高占据→最低未占双激发</td><td>吸收大部分动态相关</td></tr>
        <tr><td>K=4</td><td>该轨道空间内 FCI</td><td>网格基组下的"精确"解</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 从 CI 到 DFT 的一句话</h3>
      <div class="derivation"><p>CI 收敛慢（组态数随电子数爆炸），DFT 换一个思路：把相关效应塞进泛函 E_xc[ρ]，代价是泛函形式只能近似。第 8 章的 Hartree 能就是 DFT 里"经典项"永不犯错的成分。</p></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>g = 1：K=1 → 4 的三级台阶很小——弱相关体系。</li>
        <li>g = 8：第一级台阶（HF→K=2）就掉下很大一块——强动态相关。</li>
        <li>把 trap 减小到 0.1、g 增大：体系趋向"两个电子分居两侧"的多参考态，HF 误差急剧放大——这就是静态相关，DFT 与单参考 CI 共同的噩梦。</li>
      </ol>
      <div class="observation">观察：E(K) 严格单调下降（变分原理），永远不低于 K=4 的值。</div>
    </section>`,
  sim(cfg) {
    const { N, L, dx, x, T } = DVR.build(64, 24);
    let orps, eigs, K = 1, Hci, ev, corrHist;
    const hist = new QM.History(24), histC = new QM.History(24);
    function W(u) { return cfg.g * Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI); }
    function coulomb(rhoA, rhoB) {
      let s = 0;
      for (let i = 0; i < N; i++) { let t = 0; for (let j = 0; j < N; j++) t += rhoB[j] * W(x[i] - x[j]) * dx; s += rhoA[i] * t * dx; }
      return s;
    }
    function build() {
      const vext = x.map(v => 0.5 * cfg.trap * v * v);
      const F = []; for (let i = 0; i < N; i++) F.push(T[i].slice());
      for (let i = 0; i < N; i++) F[i][i] += vext[i];
      const full = QM.jacobi(F, N);
      orps = full.vectors.slice(0, 4); eigs = full.values.slice(0, 4);
      const KK = 4;
      Hci = []; for (let i = 0; i < KK; i++) Hci.push(new Array(KK).fill(0));
      const hdiag = orps.map(p => {
        let e = 0;
        for (let i = 0; i < N; i++) {
          let lap = 0;
          lap += T[i][i] * p[i];
          if (i > 0) lap += T[i][i - 1] * p[i - 1];
          if (i < N - 1) lap += T[i][i + 1] * p[i + 1];
          e += p[i] * (lap + vext[i] * p[i]);
        }
        return e;
      });
      for (let a = 0; a < KK; a++) {
        const ra = orps[a].map(v => v * v / dx);
        for (let b = 0; b < KK; b++) {
          const q = orps[a].map((v, i) => v * orps[b][i] / dx);
          Hci[a][b] = a === b ? 2 * hdiag[a] + coulomb(ra, ra) : coulomb(q, q);
        }
      }
      K = 1; corrHist = 0;
      hist.clear(); histC.clear(); pushK();
    }
    function pushK() {
      const A = []; for (let i = 0; i < K; i++) A.push(Hci[i].slice(0, K));
      ev = QM.jacobi(A, K);
      hist.push(ev.values[0]);
      histC.push(ev.values[0] - Hci[0][0]);
    }
    build();
    return {
      set() { build(); },
      step() { if (K < 4) { K++; pushK(); } },
      draw(ctx, W_, H) {
        const series = orps.map((p, i) => ({
          x, y: p.map(v => v * v * 6 + i * 0.28), color: [QM.colors.cyan, QM.colors.purple, QM.colors.green, QM.colors.pink][i],
          label: '|φ' + (i + 1) + '|²+offset', w: i < K ? 2.2 : 1.2
        }));
        QM.plot(ctx, W_, H, { l: 40, r: 10, t: 12, b: 18 }, series, { x0: -12, x1: 12, y0: -0.05 });
      },
      chart(ctx, W_, H) {
        const pts = hist.data.map((v, i) => ({ i: i + 1, v }));
        const hf = Hci[0][0];
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 8, b: 16 }, [
          { x: [1, 4], y: [hf, hf], color: QM.colors.amber, label: 'E(HF)', w: 1.2, dash: [4, 4] },
          { x: pts.map(p => p.i), y: pts.map(p => p.v), color: QM.colors.cyan, label: 'E_CI(K)', w: 2 }
        ], { x0: 0.5, x1: 4.5 });
      },
      metrics() {
        const hf = Hci[0][0], e = ev.values[0];
        return [String(K), hf.toFixed(4), e.toFixed(4), (e - hf).toFixed(4)];
      }
    };
  }
});

/* ============ 第 10 章 ============ */
QM.register(10, {
  eyebrow: '第 10 章 · 量子计算篇',
  title: 'VQE：把分子放在量子比特上，用经典优化器找基态',
  intro: '费米子哈密顿量映射到量子比特（JW/BK 变换）后，制备 |ψ(θ)⟩ = cosθ|10⟩ + sinθ|01⟩，测 ⟨H⟩，梯度下降——变分原理保证每一次测量都在朝基态走。本章用第 7-9 章同一个 H₂ 收尾。',
  demo: 'VQE 优化台：含噪声测量下的收敛',
  caption: '上方柱状图为四个计算基态的占据概率实时演化；下方曲线是能量景观 E(θ)，绿点是当前参数。噪声滑块模拟量子测量的有限 Shots——看优化器如何"在噪声里爬坡"。',
  steps: 1,
  formats: { lr: v => v.toFixed(2), noise: v => v.toFixed(3) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>走通量子-经典混合循环：映射 → ansatz → 测期望值 → 优化 → 再制备。</li>
        <li>理解为什么变分原理在"测量有噪声"时仍然安全：期望值无偏。</li>
        <li>把整门课接成一条线：本教材引擎 = 经典版 VQE，θ 换成了基组系数。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 硬编码的哈密顿量</h3>
      <div class="formula">Ĥ = c₀II + c₁ZI + c₂IZ + c₃ZZ + c₄(XX+YY)<small>参数取教科书例子的 H₂（R = 1.4 a₀，Jordan-Wigner/BK 化简后的两比特形式）：c₀=-1.0524, c₁=+0.3979, c₂=-0.3979, c₃=-0.0113, c₄=0.1809。全部可观测量由引擎现场对角化得出，不抄答案。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>基态</th><th>占据含义（BK）</th><th>⟨i|H|i⟩ 本引擎实算</th></tr></thead><tbody>
        <tr><td>|10⟩</td><td>Hartree-Fock 参考（σg²）</td><td>≈ -1.837 Ha</td></tr>
        <tr><td>|01⟩</td><td>单激发/双激发混合壳层</td><td>≈ -0.245 Ha</td></tr>
        <tr><td>|00⟩ / |11⟩</td><td>空 / 双满</td><td>≈ -1.064 Ha（解离端）</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 测量即采样</h3>
      <p>真实 VQE 每步用 N 次 shots 估计 ⟨H⟩，统计误差 ~ 1/√N。这里把每次梯度扰动乘上 noise 滑块幅度的高斯噪声。优化器最后停在一个宽度 ≈ noise 的带里——不是 bug，是量子测量的本质。</p>
      <div class="derivation"><p>每次梯度来自两"线路"的实测期望值：∂E/∂θ ≈ [E(θ+ε) - E(θ-ε)]/2ε，各加一次 shots 噪声。真实硬件上还有更省测量的 parameter-shift 规则——但前提同样是：被微分的函数在 θ 平面上有足够周期结构。</p></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>noise = 0：θ 从 0（纯 |10⟩ = HF）出发，几十步收敛到 -1.915 Ha 附近，与 2×2 直接对角化一致。</li>
        <li>noise = 0.01：终点在极小值附近随机游走；这正是真实含噪声量子设备（NISQ）的日常。</li>
        <li>对比 lr = 0.05 与 0.5：学习率过大时会在景观上来回越过谷底——和 0 章的 Δt 稳定性同构。</li>
      </ol>
      <div class="observation">观察：无论噪声多大，E(θ) 永远不会低于变分下界——这是本课程所有引擎共同的"物理保险丝"。从 0 章的波包到这里的量子比特，你其实一直在做同一件事：在受限空间里，用可测量的能量给定向下的变分搜索。</div>
    </section>`,
  sim(cfg) {
    const c0 = -1.052373245772859, c1 = 0.39793742484318045, c2 = -0.39793742484318045, c3 = -0.01128010425623538, c4 = 0.18093119978423156;
    const d = i => { const q0 = i >> 1 ? -1 : 1, q1 = i & 1 ? -1 : 1; return c0 + c1 * q0 + c2 * q1 + c3 * q0 * q1; };
    const a01 = d(1), a10 = d(2), t = 2 * c4;
    const mean = (a01 + a10) / 2, gap = Math.sqrt(((a01 - a10) / 2) ** 2 + t * t);
    const Eexact = mean - gap, Eref = a10;
    const E = th => a10 * Math.cos(th) ** 2 + a01 * Math.sin(th) ** 2 + 2 * t * Math.sin(th) * Math.cos(th);
    let th = 0.0, shots = 0;
    const hist = new QM.History(500);
    function gauss() { let u = 0, v = 0; while (!u) u = Math.random(); v = Math.random(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * v); }
    return {
      set() { th = 0; shots = 0; hist.clear(); },
      step() {
        const eps = 0.08;
        const Ep = E(th + eps) + gauss() * cfg.noise;
        const Em = E(th - eps) + gauss() * cfg.noise;
        const grad = (Ep - Em) / (2 * eps);
        th -= cfg.lr * grad;
        shots += 2;
        hist.push(E(th));
      },
      draw(ctx, W, H) {
        QM.frame(ctx, W, H, { l: 40, r: 10, t: 14, b: 26 });
        const c = Math.cos(th), s = Math.sin(th);
        const probs = [0, s * s, c * c, 0];
        const labels = ['|00⟩', '|01⟩', '|10⟩', '|11⟩'];
        const bw = (W - 50) / 4;
        ctx.font = '12px ui-monospace, Consolas, monospace';
        for (let i = 0; i < 4; i++) {
          const h = probs[i] * (H - 46);
          ctx.fillStyle = i === 2 ? QM.colors.cyan : i === 1 ? QM.colors.purple : '#24405f';
          ctx.fillRect(50 + i * bw + bw * .2, H - 26 - h, bw * .6, h);
          ctx.fillStyle = QM.colors.text; ctx.textAlign = 'center';
          ctx.fillText(labels[i], 50 + i * bw + bw / 2, H - 12);
          ctx.fillStyle = '#dceaff';
          ctx.fillText(probs[i].toFixed(3), 50 + i * bw + bw / 2, H - 32 - h);
        }
        ctx.fillStyle = QM.colors.text; ctx.textAlign = 'left';
        ctx.fillText('θ = ' + th.toFixed(3), 46, 4);
      },
      chart(ctx, W, H) {
        const xs = [], ys = [];
        for (let x = -1.4; x <= 1.4; x += 0.05) { xs.push(x); ys.push(E(x)); }
        const sc = QM.plot(ctx, W, H, { l: 46, r: 10, t: 8, b: 16 }, [
          { x: xs, y: ys, color: QM.colors.purple, label: 'E(θ) 景观', w: 2 },
          { x: [xs[0], xs[xs.length - 1]], y: [Eexact, Eexact], color: QM.colors.green, label: 'E_exact', w: 1.2, dash: [4, 4] }
        ], { x0: -1.4, x1: 1.4 });
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath();
        ctx.arc(sc.X(Math.max(-1.4, Math.min(1.4, th))), sc.Y(E(th)), 5, 0, 7);
        ctx.fill();
      },
      metrics() {
        return [th.toFixed(4), E(th).toFixed(5), Eexact.toFixed(5), (E(th) - Eexact).toExponential(2)];
      }
    };
  }
});

/* ======================================================================
   研究级扩展（第 11-13 章）：自相互作用误差、MP2 相关能阶梯、Kohn-Sham DFT
   全部复用第 8/9 章的 DVR + Jacobi + 软库仑平台。
   约定（与第 9 章一致）：Jacobi 原始向量 v 满足 Σv²=1，轨道 φ=v/√dx，
   单粒子期望 ⟨h⟩=Σ v(Tv+V·v)（无显式 dx），密度 ρ=v²/dx，
   双体积分 coulomb(ρ₁,ρ₂)=Σᵢρ₁[i](ΣⱼWρ₂[j]dx)dx。
   ====================================================================== */

/* ============ 第 11 章 ============ */
QM.register(11, {
  eyebrow: '第 11 章 · 研究级扩展：系统误差',
  title: '自相互作用误差：电子在平均场里排斥了它自己',
  intro: '一个电子本该只被外势吸引。把它放进 Hartree 平均场，它会和"自己的密度云"发生库仑排斥——能量虚高约 ½J，密度被无端撑宽。精确交换把这一项逐点抵消。自相互作用误差是所有无交换近似泛函的通病：能带隙低估、解离平台、分数电荷凸化误差，根子都在这里。',
  demo: '单电子实验室：Hartree 自排斥 vs 精确交换',
  caption: '橙色虚线为外势 V_ext，青色为 Hartree 自洽密度（被自排斥撑宽），紫色为无自作用的精确密度 ρ₀——它就是精确交换（EXX）的不动点。g 越大虚假排斥 J 越强，两条密度分离越明显；g=0 时完全重合、误差归零。',
  steps: 1,
  formats: { g: v => v.toFixed(1), trap: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>在一个"精确答案已知"的单电子问题里，把自相互作用误差（SIE）当作可测量的数值分离出来。</li>
        <li>理解精确交换为什么能逐项抵消自排斥：同一轨道的 K̂ 与 V_H 是同一个积分算符。</li>
        <li>认识 SIE 的真实后果：能带隙系统性偏小、解离曲线出现平台、E(N) 偏离分段线性。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 一个电子的三本账</h3>
      <div class="formula">E<sub>H</sub>[φ] = ⟨φ|ĥ₀|φ⟩ + ½∫∫ρ(x)W(x-x′)ρ(x′)　　E<sub>EXX</sub> = E<sub>H</sub> − ½J = ⟨φ|ĥ₀|φ⟩<small>N=1 时 ρ=|φ|²、J=∫ρφWφ。第二项整项都是"电子推自己"——真值里不存在。对单一轨道，交换算符 (K̂φ)(x)=φ(x)∫φ(x′)W(x-x′)φ(x′)dx′ 与 Hartree 势完全相同，所以 EXX 精确抵消 SIE，不动点退回无相互作用基态。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>能量账本</th><th>表示</th><th>N=1 真值?</th><th>N=2 单重态?</th></tr></thead><tbody>
        <tr><td>Hartree</td><td>h + ½J</td><td>✗ 虚高 ½J</td><td>✓ 级别平均场（第 8 章）</td></tr>
        <tr><td>精确交换 EXX</td><td>h</td><td>✓ 精确</td><td>✗ 反号自交互由相关补</td></tr>
        <tr><td>LDA / GGA 泛函</td><td>h + ½J + E_xc</td><td>✗ 残留几分之一个 J</td><td>近似 ✓</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. SIE 在真实体系里犯什么案</h3>
      <div class="derivation"><p>把 stretched H₂⁺ 的电子密度切成左右两半：无交换的泛函里，每半片都"推"自己，解离曲线在长键处抬出一个假平台；GGA 预测的固体带隙平均偏小约 30-50%；一个孤立水分子在常见泛函下可以自发把分数电荷抹匀到整个分子——全是同一个 ½J 换了件外衣。</p></div>
      <div class="note"><strong>工程上的解法谱系：</strong>HF（逐轨道 K̂）→ exact exchange（OEP/KLI）→ global hybrid（PBE0 把 25% 的 J 换成 K）→ range-separated → Perdew-Zunger SIC。混合泛函之所以玄学成功，就是因为它按比例还掉了这笔自能。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>g = 0 起步：青紫两条密度完全重合，SIE 指标归零——这是校准对照。</li>
        <li>g = 4、k = 0.2：看 Hartree 密度被撑宽（⟨x²⟩ 明显变大）、SIE 稳定收敛到一个正值；它应约等于自能项 ½J 加上密度畸变的代价。</li>
        <li>拖动 g 从 0 扫到 8：SIE 单调上升且永远非负——"多出来的能量"没有任何物理解释，这就是系统性偏差的形状。</li>
      </ol>
      <div class="observation">观察：EXX 不需要任何迭代技巧——它的自洽极限就是无相互作用基态。任何时候当你看到近似泛函把单电子体系算得"比平局还差"，抓到的一定是自相互作用。</div>
    </section>`,
  sim(cfg) {
    const { N, L, dx, x, T } = DVR.build(64, 16);
    let vext, rho, eps, iter, Jcur = 0, h0, rho0;
    let histE, histJ;
    function W(u) { return cfg.g * Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI); }
    function coulomb(p) {
      let s = 0;
      for (let i = 0; i < N; i++) { let t = 0; for (let j = 0; j < N; j++) t += p[j] * W(x[i] - x[j]) * dx; s += p[i] * t * dx; }
      return s;
    }
    function build() {
      vext = x.map(v => 0.5 * cfg.trap * v * v);
      const F0 = []; for (let i = 0; i < N; i++) F0.push(T[i].slice());
      for (let i = 0; i < N; i++) F0[i][i] += vext[i];
      const ev0 = QM.jacobi(F0, N);
      rho0 = ev0.vectors[0].map(v => v * v / dx);
      h0 = ev0.values[0];
      rho = new Array(N).fill(0);
      eps = h0; iter = 0; Jcur = 0;
      histE = new QM.History(160); histJ = new QM.History(160);
    }
    build();
    return {
      set() { build(); },
      step() {
        iter++;
        const vh = new Array(N);
        for (let i = 0; i < N; i++) { let s = 0; for (let j = 0; j < N; j++) s += rho[j] * W(x[i] - x[j]) * dx; vh[i] = s; }
        const F = []; for (let i = 0; i < N; i++) F.push(T[i].slice());
        for (let i = 0; i < N; i++) F[i][i] += vext[i] + vh[i];
        const ev = QM.jacobi(F, N);
        const p = ev.vectors[0];
        const newRho = p.map(v => v * v / dx);
        let res = 0; for (let i = 0; i < N; i++) res = Math.max(res, Math.abs(newRho[i] - rho[i]) * dx);
        const mix = Math.min(0.5, Math.max(0.08, 1.5 * res));
        for (let i = 0; i < N; i++) rho[i] += mix * (newRho[i] - rho[i]);
        eps = ev.values[0];
        Jcur = coulomb(rho);
        histE.push(eps - 0.5 * Jcur); histJ.push(Jcur);
      },
      draw(ctx, W_, H) {
        const dmax = Math.max(...rho, ...rho0, 1e-9);
        const vmax = Math.max(...vext, 0.1);
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 12, b: 20 }, [
          { x, y: vext.map(v => v / vmax * 0.9), color: QM.colors.amber, label: 'V_ext（缩放）', w: 1.6, dash: [5, 4] },
          { x, y: rho.map(v => v / dmax), color: QM.colors.cyan, label: 'ρ Hartree（含自排斥）', fill: true, w: 2 },
          { x, y: rho0.map(v => v / dmax), color: QM.colors.purple, label: 'ρ₀ 无自作用（EXX）', w: 1.6, dash: [6, 4] }
        ], { x0: -12, x1: 12, y0: 0 });
      },
      chart(ctx, W_, H) {
        const n = Math.max(histE.data.length, 2);
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 8, b: 16 }, [
          { x: [0, n - 1], y: [h0, h0], color: QM.colors.green, label: 'h₀ 真值', w: 1.2, dash: [4, 4] },
          histE.series('E_Hartree', QM.colors.cyan, 0),
          histJ.series('自排斥 J', QM.colors.amber, 1)
        ]);
      },
      metrics() {
        const EH = eps - 0.5 * Jcur;
        return [String(iter), Jcur.toFixed(4), EH.toFixed(4), (EH - h0).toFixed(4)];
      }
    };
  }
});

/* ============ 第 12 章 ============ */
QM.register(12, {
  eyebrow: '第 12 章 · 研究级扩展：相关能阶梯',
  title: 'MP2：不扩组态空间，用微扰一步拿下相关能',
  intro: 'CI 靠把组态一块块搬进变分空间逼近基态，代价是指数墙。二阶微扰论（MP2）换一条路：把电子的瞬时互相回避看作对平均场的涨落，用"占据→虚轨道"的双激发振幅做一次解析求和。真实程序里它是 N⁵ 标度的标配——也是第一个在你面前崩塌的近似。',
  demo: 'MP2 与 FCI 对照台：两条收敛路',
  caption: '上方：参考谐振子轨道 |φᵢ|²（青色为 0 号占据轨道）。下方横轴为关联空间大小 M：青线是 FCI 逐级变分下降，紫线是 MP2 部分和（一步到位后基本平直），琥珀虚线是 HF 参考。弱约束 + 强排斥时看 MP2 失控下穿——微扰在准简并处的灾难。',
  steps: 1,
  formats: { g: v => v.toFixed(1), trap: v => v.toFixed(2), M: v => v + ' 轨道' },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>写出 MP2 公式并看懂每个因子：双激发振幅 × 相互作用矩阵元 ÷  promotion 能量。</li>
        <li>把"变分性"当成一条可测量的安全带：CI 永远压着真值上方，MP2 没有这个保证。</li>
        <li>用弱约束极限制造 MP2 崩塌，理解为什么强关联体系必须换方法（多参考/DMRG）。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 双电子单占据轨道情形</h3>
      <div class="formula">E<sub>MP2</sub> = -Σ<sub>a&gt;0</sub> (0a|0a)² / (ε<sub>a</sub> - ε<sub>0</sub>)　　(0a|0a) = ∫∫φ₀(x)φ<sub>a</sub>(x) W(x-x′) φ₀(x′)φ<sub>a</sub>(x′)<small>分母是"把一个电子从 0 号轨道提升到 a 号"的激发能；分子是基态与双激发组态的耦合平方。每一项都恒为负——MP2 相关能永远降低能量，但下降多少没有变分保护。真实程序中 (ia|jb)[2(ia|jb)-(ib|ja)] 的交换项来自自旋反对称，这里是单轨道闭壳层的特例。</small></div>
      <div class="process-flow"><span>HF/参考轨道+ε</span><b>→</b><span>枚举占-虚双激发 t</span><b>→</b><span>求和 -Σ|⟨00|v̂|aa⟩|²/Δε</span><b>→</b><span>E_HF + E₂（一步）</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 变分性是保险带，不是性能</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>方法</th><th>变分?</th><th>标度</th><th>失效场景</th></tr></thead><tbody>
        <tr><td>FCI（M 轨道）</td><td>✓ 单调下压</td><td>指数</td><td>轨道空间小时系统误差大</td></tr>
        <tr><td>MP2</td><td>✗</td><td>N⁵</td><td>准简并、强关联、过渡金属</td></tr>
        <tr><td>CCSD(T)</td><td>✗（单参考）</td><td>N⁷</td><td>"化学精度黄金标准"，同样怕多重参考</td></tr>
      </tbody></table></div>
      <div class="note"><strong>引擎视角：</strong>本章的 MP2 求和与第 9 章 CI 的哈密顿量共享同一批网格积分——先攒一次 (kl|kl) 表，两条收敛路各取所需。真实程序里这也意味着 MP2 的全部成本就是一次积分变换 + 一次张量收缩。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>g = 3、k = 0.6、M 拉到 12：MP2 大约一次到位拿下相关能的大半，CI 要爬好几个台阶。</li>
        <li>k 调到 0.1、g 调到 8：轨道间距 εa-ε0 缩小，MP2 分母崩塌、能量下穿 FCI——数值上你能看到紫线砸穿青线。</li>
        <li>g = 0 校准：MP2=0、CI=HF，三条线并成一条——所有方法退化为无相互作用。</li>
      </ol>
      <div class="observation">观察：MP2 的"一步到位"和"一击即溃"是同一枚硬币的两面——它相信分母 Δε 足够大。判断一个近似是否可信，先问它把物理押在了哪个分母上。</div>
    </section>`,
  sim(cfg) {
    const { N, L, dx, x, T } = DVR.build(64, 16);
    const KMAX = 20;
    let orbs, epsArr, hArr, J0a, Hci, mp2Arr, fciArr, m;
    function W(u) { return cfg.g * Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI); }
    function coulomb(p1, p2) {
      let s = 0;
      for (let i = 0; i < N; i++) { let t = 0; for (let j = 0; j < N; j++) t += p2[j] * W(x[i] - x[j]) * dx; s += p1[i] * t * dx; }
      return s;
    }
    function build() {
      const vext = x.map(v => 0.5 * cfg.trap * v * v);
      const F0 = []; for (let i = 0; i < N; i++) F0.push(T[i].slice());
      for (let i = 0; i < N; i++) F0[i][i] += vext[i];
      const ev = QM.jacobi(F0, N);
      orbs = ev.vectors.slice(0, KMAX);
      epsArr = ev.values.slice(0, KMAX);
      hArr = [];
      for (let k = 0; k < KMAX; k++) {
        const p = ev.vectors[k]; let e = 0;
        for (let i = 0; i < N; i++) {
          let lap = T[i][i] * p[i];
          if (i > 0) lap += T[i][i - 1] * p[i - 1];
          if (i < N - 1) lap += T[i][i + 1] * p[i + 1];
          e += p[i] * (lap + vext[i] * p[i]);
        }
        hArr.push(e);
      }
      J0a = [];
      for (let a = 0; a < KMAX; a++) {
        const q = ev.vectors[0].map((v, i) => v * ev.vectors[a][i] / dx);
        J0a.push(coulomb(q, q));
      }
      Hci = [];
      for (let a = 0; a < KMAX; a++) {
        Hci.push(new Array(KMAX).fill(0));
        const ra = ev.vectors[a].map(v => v * v / dx);
        for (let b = 0; b <= a; b++) {
          let v;
          if (a === b) v = 2 * hArr[a] + coulomb(ra, ra);
          else {
            const q = ev.vectors[a].map((u, i) => u * ev.vectors[b][i] / dx);
            v = coulomb(q, q);
          }
          Hci[a][b] = v; Hci[b][a] = v;
        }
      }
      mp2Arr = []; fciArr = [];
      let corr = 0;
      for (let M = 1; M <= KMAX; M++) {
        if (M > 1) corr -= (J0a[M - 1] * J0a[M - 1]) / (epsArr[M - 1] - epsArr[0]);
        mp2Arr.push(Hci[0][0] + corr);
        const A = []; for (let i = 0; i < M; i++) A.push(Hci[i].slice(0, M));
        fciArr.push(QM.jacobi(A, M).values[0]);
      }
      m = 1;
    }
    build();
    return {
      set() { build(); },
      step() { if (m < Math.min(cfg.M, KMAX)) m++; },
      draw(ctx, W_, H) {
        const series = [];
        for (let k = 0; k < Math.min(6, m + 2); k++) {
          series.push({
            x, y: orbs[k].map(v => v * v / dx * 5 + k * 0.3),
            color: [QM.colors.cyan, QM.colors.purple, QM.colors.green, QM.colors.pink, QM.colors.amber, QM.colors.text][k],
            label: '|φ' + k + '|²' + (k === 0 ? '（占据）' : '（虚）'), w: k < m ? 2.2 : 1.1
          });
        }
        QM.plot(ctx, W_, H, { l: 40, r: 10, t: 12, b: 18 }, series, { x0: -12, x1: 12, y0: -0.05 });
      },
      chart(ctx, W_, H) {
        const xs = [], ci = [], mp = [];
        for (let M = 1; M <= m; M++) { xs.push(M); ci.push(fciArr[M - 1]); mp.push(mp2Arr[M - 1]); }
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 8, b: 16 }, [
          { x: [1, Math.max(cfg.M, 2)], y: [Hci[0][0], Hci[0][0]], color: QM.colors.amber, label: 'E(HF 参考)', w: 1.2, dash: [4, 4] },
          { x: xs, y: ci, color: QM.colors.cyan, label: 'E_FCI(M)', w: 2.2 },
          { x: xs, y: mp, color: QM.colors.purple, label: 'E_HF+MP2', w: 1.8 }
        ], { x0: 0.5, x1: Math.max(cfg.M, 2) + 0.5 });
      },
      metrics() {
        return [String(m), Hci[0][0].toFixed(5), mp2Arr[m - 1].toFixed(5), fciArr[m - 1].toFixed(5)];
      }
    };
  }
});

/* ============ 第 13 章 ============ */
QM.register(13, {
  eyebrow: '第 13 章 · 研究级扩展：泛函之路',
  title: 'Kohn-Sham DFT：把多体问题折叠进一个密度泛函',
  intro: 'Hohenberg-Kohn 定理保证：基态的一切由密度 ρ(x) 决定。Kohn-Sham 把这句存在性宣言变成可执行的循环——用无相互作用粒子复现真实密度，多体效应全部关进交换关联泛函 E_xc[ρ] 的黑箱。本章亲手拧这个黑箱：一个玩具泛函 E_c = -λ·½J[ρ]，看清 DFT 的全部力量与全部脆弱。',
  demo: 'KS-DFT 泛函旋钮台：λ 从 Hartree 拧向自交互抵消',
  caption: '橙色虚线为 V_ext，紫色为 Hartree 势 V_H[ρ]，青色为 KS 自洽密度，绿色虚线是 FCI 精确密度。λ=0 退化为第 8 章 Hartree；λ=1 把经典自能整个吃掉。ΔE=E_KS(λ)-E_FCI 随 λ 变号的交叉点，就是"泛函必须被拟合"的原罪现场。',
  steps: 1,
  formats: { g: v => v.toFixed(1), trap: v => v.toFixed(2), xc: v => 'λ = ' + v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>写出 Kohn-Sham 方程的完整一环：F[ρ] = T + V_ext + V_H + v_xc，ρ = 2|φ|²，自洽到不动点。</li>
        <li>用一个可控参数 λ 的玩具泛函，测量"密度正确"与"能量正确"不是一回事。</li>
        <li>复现 DFT 两大著名失效：强关联（弱约束极限）下任何 λ 都救不了，以及泛函形式的不可推导性。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. KS 循环与本引擎的对应表</h3>
      <div class="formula">[ -½∂²ₓ + V<sub>ext</sub> + V<sub>H</sub>[ρ] + v<sub>xc</sub>[ρ] ] φ = εφ　E = 2⟨φ|ĥ₀|φ⟩ + (1-λ)·½J[ρ]<small>玩具泛函 E_xc = -λ·½J[ρ]（对密度的二次型泛函，v_xc = -λ·V_H）。λ=0 是 Hartree（第 8 章原样）；λ=1 抵消全部经典自能。真实的 LDA/GGA 是 E_xc = ∫ρ(x)ε_xc(ρ)dx，形式不同但循环逐行相同。</small></div>
      <div class="table-wrap"><table class="code-map"><thead><tr><th>教科书符号</th><th>本引擎实现</th></tr></thead><tbody>
        <tr><td>动能算符 -½∂²</td><td>DVR 三对角矩阵（第 8 章）</td></tr>
        <tr><td>V_H + v_xc</td><td>(1-λ) × 软库仑卷积 ρ*W</td></tr>
        <tr><td>对角化求占据轨道</td><td>QM.jacobi（第 5 章）</td></tr>
        <tr><td>密度混合收敛</td><td>自适应 α（第 8 章）</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. λ 拧不动的两件事</h3>
      <div class="derivation"><p>① 交叉点随体系漂移：让 ΔE=0 的 λ*(g,k) 是参数的函数——固定 λ 的泛函只能在一个区域调准，这正是混合泛函与参数化经验性的来源。② 弱约束 + 强排斥（静态相关）：真实密度双峰分离，而单轨道 KS 体系只能给出一个"抹平"的密度——能量的错是泛函结构性的，不是系数的错。这就是 DFT+U、DMFT、多参考方法存在的理由。</p></div>
      <div class="note"><strong>Jacobs 的阶梯：</strong>LDA → GGA → meta-GGA → hybrid → RPA，每上一层就是在向"密度泛函"这个黑箱里塞更多轨道信息。本章的 λ 相当于一个粗糙的 hybrid 系数——你已经亲手摸到了这架阶梯的前两级。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>g=0 校准：任何 λ 下 E_KS 与 E_FCI 都应重合（相互作用消失），残差应为零。</li>
        <li>g=3、k=0.6：从 λ=0 扫到 1，ΔE 从正变负——记下过零的 λ*，再改 g=6 重扫，观察 λ* 漂移。</li>
        <li>k=0.1、g=8：青色的 KS 密度与绿色的 FCI 密度定性不同（单峰 vs 双峰）——换任何 λ 都拉不回正确形状，这是密度层面的静态关联失败。</li>
      </ol>
      <div class="observation">观察：DFT 的输出永远只有一个密度。当"能量误差"与"密度形状误差"同时出现时，问题一定出在泛函的结构，而不是参数。</div>
    </section>`,
  sim(cfg) {
    const { N, L, dx, x, T } = DVR.build(64, 16);
    let vext, rho, eps, iter, Jcur, histE, histR;
    let eFci, rhoFci, vh0;
    function W(u) { return cfg.g * Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI); }
    function coulomb(p1, p2) {
      let s = 0;
      for (let i = 0; i < N; i++) { let t = 0; for (let j = 0; j < N; j++) t += p2[j] * W(x[i] - x[j]) * dx; s += p1[i] * t * dx; }
      return s;
    }
    function vH(p) {
      const v = new Array(N);
      for (let i = 0; i < N; i++) { let s = 0; for (let j = 0; j < N; j++) s += p[j] * W(x[i] - x[j]) * dx; v[i] = s; }
      return v;
    }
    function build() {
      vext = x.map(v => 0.5 * cfg.trap * v * v);
      // FCI 参考：非相互作用轨道上的 4 组态 CI（与第 9 章同一算符）
      const F0 = []; for (let i = 0; i < N; i++) F0.push(T[i].slice());
      for (let i = 0; i < N; i++) F0[i][i] += vext[i];
      const ev0 = QM.jacobi(F0, N);
      const orb4 = ev0.vectors.slice(0, 4);
      const hArr = orb4.map(p => {
        let e = 0;
        for (let i = 0; i < N; i++) {
          let lap = T[i][i] * p[i];
          if (i > 0) lap += T[i][i - 1] * p[i - 1];
          if (i < N - 1) lap += T[i][i + 1] * p[i + 1];
          e += p[i] * (lap + vext[i] * p[i]);
        }
        return e;
      });
      const HC = [];
      for (let a = 0; a < 4; a++) {
        HC.push(new Array(4).fill(0));
        const ra = orb4[a].map(v => v * v / dx);
        for (let b = 0; b <= a; b++) {
          let v;
          if (a === b) v = 2 * hArr[a] + coulomb(ra, ra);
          else {
            const q = orb4[a].map((u, i) => u * orb4[b][i] / dx);
            v = coulomb(q, q);
          }
          HC[a][b] = v; HC[b][a] = v;
        }
      }
      const cf = QM.jacobi(HC, 4);
      eFci = cf.values[0];
      const c = cf.vectors[0];
      rhoFci = new Array(N).fill(0);
      for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) {
        for (let i = 0; i < N; i++) rhoFci[i] += c[a] * c[b] * 2 * orb4[a][i] * orb4[b][i] / dx;
      }
      rho = new Array(N).fill(0); eps = 0; iter = 0; Jcur = 0;
      histE = new QM.History(160); histR = new QM.History(160);
    }
    build();
    return {
      set() { build(); },
      step() {
        iter++;
        const lam = cfg.xc;
        const vh = vH(rho);
        const F = []; for (let i = 0; i < N; i++) F.push(T[i].slice());
        for (let i = 0; i < N; i++) F[i][i] += vext[i] + (1 - lam) * vh[i];
        const ev = QM.jacobi(F, N);
        const p = ev.vectors[0];
        const newRho = p.map(v => 2 * v * v / dx);
        let res = 0; for (let i = 0; i < N; i++) res = Math.max(res, Math.abs(newRho[i] - rho[i]) * dx);
        const mix = Math.min(0.4, Math.max(0.05, 1.2 * res));
        for (let i = 0; i < N; i++) rho[i] += mix * (newRho[i] - rho[i]);
        eps = ev.values[0];
        Jcur = coulomb(rho, rho);
        histE.push(2 * eps - 0.5 * (1 - lam) * Jcur); histR.push(res);
      },
      draw(ctx, W_, H) {
        const vh = vH(rho);
        const smax = Math.max(...vh, 1e-9);
        const dmax = Math.max(...rho, ...rhoFci, 1e-9);
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 12, b: 20 }, [
          { x, y: vext.map(v => v / Math.max(...vext, 0.1) * 0.9), color: QM.colors.amber, label: 'V_ext（缩放）', w: 1.6, dash: [5, 4] },
          { x, y: vh.map(v => v / smax * 0.9), color: QM.colors.purple, label: 'V_H[ρ]（缩放）', w: 1.6 },
          { x, y: rho.map(v => v / dmax), color: QM.colors.cyan, label: 'ρ KS', fill: true, w: 2 },
          { x, y: rhoFci.map(v => v / dmax), color: QM.colors.green, label: 'ρ FCI', w: 1.6, dash: [3, 3] }
        ], { x0: -12, x1: 12, y0: 0 });
      },
      chart(ctx, W_, H) {
        const n = Math.max(histE.data.length, 2);
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 8, b: 16 }, [
          { x: [0, n - 1], y: [eFci, eFci], color: QM.colors.green, label: 'E_FCI', w: 1.2, dash: [4, 4] },
          histE.series('E_KS(λ)', QM.colors.cyan, 0),
          histR.series('|Δρ|', QM.colors.text, 1)
        ]);
      },
      metrics() {
        const eks = 2 * eps - 0.5 * (1 - cfg.xc) * Jcur;
        const norm = rho.reduce((s, v) => s + v * dx, 0);
        return [String(iter), eks.toFixed(5), eFci.toFixed(5), (eks - eFci).toFixed(5) + ' | ∫ρ=' + norm.toFixed(3)];
      }
    };
  }
});

/* ============ 第 14 章 ============ */
/* s 型归一化高斯的解析积分（乘积定理 + erf）：
   S = (π/p)^{3/2} e^{-ρR²}；T = ρ(3-2ρR²)S；V = -Z·S·erf(√p r_PC)/r_PC；
   (ab|cd) = S_ab·S_cd·erf(√ω r_PQ)/r_PQ, ω=pq/(p+q)。 */
function erfG(x) {
  const sg = x < 0 ? -1 : 1, a = Math.abs(x), t = 2 / (2 + a);
  const erfc = t * Math.exp(-a * a - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
  return sg * (1 - erfc);
}
const GINT = {
  d2(A, B) { return (A[0] - B[0]) ** 2 + (A[1] - B[1]) ** 2 + (A[2] - B[2]) ** 2; },
  pc(a, A, b, B) { const p = a + b; return [(a * A[0] + b * B[0]) / p, (a * A[1] + b * B[1]) / p, (a * A[2] + b * B[2]) / p]; },
  S(a, A, b, B) { const p = a + b; return (Math.PI / p) ** 1.5 * Math.exp(-a * b / p * this.d2(A, B)); },
  T(a, A, b, B) { const p = a + b, m = a * b / p, r2 = this.d2(A, B); return m * (3 - 2 * m * r2) * this.S(a, A, b, B); },
  V(a, A, b, B, Z, C) {
    const p = a + b, P = this.pc(a, A, b, B), r = Math.sqrt(this.d2(P, C));
    const f = r < 1e-8 ? 2 * Math.sqrt(p / Math.PI) : erfG(Math.sqrt(p) * r) / r;
    return -Z * this.S(a, A, b, B) * f;
  },
  ERI(a, A, b, B, c, C, d, D) {
    const p = a + b, q = c + d, P = this.pc(a, A, b, B), Q = this.pc(c, C, d, D);
    const w = p * q / (p + q), r = Math.sqrt(this.d2(P, Q));
    const f = r < 1e-8 ? 2 * Math.sqrt(w / Math.PI) : erfG(Math.sqrt(w) * r) / r;
    return this.S(a, A, b, B) * this.S(c, C, d, D) * f;
  }
};
const STO3G = [[3.42525091, 0.15432897], [0.62392890, 0.53532814], [0.16885540, 0.44463454]];
/* GINT 作用于未归一化原始高斯 e^{-a|r-A|²}；STO-3G 发布系数按归一化原函数约定，
   故在组合系数中折叠 N(a)=(2a/π)^{3/4}，再对收缩结果整体重归一。 */
function aoShell(CN, zeta) {
  const ps = STO3G.map(([a0, c0]) => { const a = a0 * zeta * zeta; return { a, c: c0 * (2 * a / Math.PI) ** 0.75, A: CN }; });
  let n = 0;
  for (const x of ps) for (const y of ps) n += x.c * y.c * GINT.S(x.a, x.A, y.a, y.A);
  const s = 1 / Math.sqrt(n);
  for (const p of ps) p.c *= s;
  return ps;
}
function molH2(R, zeta) {
  const cen = [[0, 0, -R / 2], [0, 0, R / 2]];
  const aos = cen.map(C => aoShell(C, zeta));
  const pair = (fn, i, j) => { let v = 0; for (const x of aos[i]) for (const y of aos[j]) v += x.c * y.c * fn(x, y); return v; };
  const S = [[0, 0], [0, 0]], H = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    S[i][j] = pair((x, y) => GINT.S(x.a, x.A, y.a, y.A), i, j);
    let h = pair((x, y) => GINT.T(x.a, x.A, y.a, y.A), i, j);
    for (const C of cen) h += pair((x, y) => GINT.V(x.a, x.A, y.a, y.A, 1, C), i, j);
    H[i][j] = h;
  }
  const cache = new Map();
  const eri = (i, j, k, l) => {
    const key = i + '' + j + '' + k + '' + l;
    if (cache.has(key)) return cache.get(key);
    let v = 0;
    for (const w of aos[i]) for (const x of aos[j]) for (const y of aos[k]) for (const z of aos[l])
      v += w.c * x.c * y.c * z.c * GINT.ERI(w.a, w.A, x.a, x.A, y.a, y.A, z.a, z.A);
    cache.set(key, v);
    return v;
  };
  return { S, H, eri, cen, aos };
}
function rhfH2(R, zeta) {
  const m = molH2(R, zeta);
  const sE = QM.jacobi(m.S, 2);
  const X = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let v = 0;
    for (let k = 0; k < 2; k++) v += sE.vectors[k][i] * sE.vectors[k][j] / Math.sqrt(sE.values[k]);
    X[i][j] = v;
  }
  const transform = (A) => {
    const out = [[0, 0], [0, 0]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      let v = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) v += X[k][i] * A[k][l] * X[l][j];
      out[i][j] = v;
    }
    return out;
  };
  let C = null, E = 0, eps = 0, iters = 0, F = m.H;
  for (let it = 0; it < 120; it++) {
    iters = it + 1;
    const Fp = transform(F);
    const e = QM.jacobi(Fp, 2);
    const v0 = e.vectors[0];
    const cNew = [X[0][0] * v0[0] + X[0][1] * v0[1], X[1][0] * v0[0] + X[1][1] * v0[1]];
    const res = C ? Math.max(Math.abs(cNew[0] - C[0]), Math.abs(cNew[1] - C[1])) : 1;
    C = cNew; eps = e.values[0];
    const P = [[2 * C[0] * C[0], 2 * C[0] * C[1]], [2 * C[0] * C[1], 2 * C[1] * C[1]]];
    F = [[0, 0], [0, 0]];
    for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) {
      let g = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++)
        g += P[k][l] * (m.eri(mu, nu, k, l) - 0.5 * m.eri(mu, k, nu, l));
      F[mu][nu] = m.H[mu][nu] + g;
    }
    let eElec = 0;
    for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) eElec += 0.5 * P[mu][nu] * (m.H[mu][nu] + F[mu][nu]);
    E = eElec + 1 / R;
    if (res < 1e-10) break;
  }
  return { E, eps, iters, C, m };
}
function hAtomE(zeta) {
  const ps = aoShell([0, 0, 0], zeta);
  let s = 0, h = 0;
  for (const x of ps) for (const y of ps) {
    s += x.c * y.c * GINT.S(x.a, x.A, y.a, y.A);
    h += x.c * y.c * (GINT.T(x.a, x.A, y.a, y.A) + GINT.V(x.a, x.A, y.a, y.A, 1, [0, 0, 0]));
  }
  return h / s;
}

QM.register(14, {
  eyebrow: '第 14 章 · 研究级扩展：真实体系',
  title: '高斯基组与分子积分：第一台真正的 ab initio 引擎',
  intro: '到此为止我们的积分都在网格上做。真实量子化学程序用高斯型轨道——两个高斯的乘积还是高斯，于是重叠、动能、核吸引、双电子排斥四类积分全部有解析公式，一次算准、无网格误差。本章用 STO-3G 最小基把 H₂ 的 RHF 从头算一遍，得到的每个数都能在教科书里对答案。',
  demo: 'H₂ 全解析积分 RHF 扫描台',
  caption: '青色曲线是引擎现算的 E_HF(R) 势能曲线：琥珀点是当前 R，绿色虚线是同基组解离极限 2E_H，紫色虚线是 Born-Oppenheimer 精确值 -1.1745 Ha（实验 Dₑ 对应的目标）。下方是此刻占据轨道密度沿键轴的剖面。RHF 永远到不了紫线——差的正是第 12-13 章的相关能。',
  steps: 1,
  formats: { R: v => v.toFixed(2), zeta: v => 'ζ = ' + v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>掌握高斯乘积定理：e^{-a(r-A)²}·e^{-b(r-B)²} = K·e^{-p(r-P)²}，它把一切积分折叠成单个高斯。</li>
        <li>看懂四类分子积分的解析结构（erf 从哪里来），以及为什么程序里存的是 (ab|cd) 而不是网格卷积。</li>
        <li>复算两个教科书基准数：H 原子 STO-3G ≈ -0.4666 Ha；H₂ RHF(R=1.4, 标准指数) ≈ -1.1167 Ha、ε_HOMO ≈ -0.579 Ha（Szabo-Ostlund 逐位吻合）。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 四类积分，一行一个</h3>
      <div class="formula">S<sub>ab</sub> = (π/p)^{3/2} e<sup>-ρR²</sup>　T<sub>ab</sub> = ρ(3-2ρR²)S<sub>ab</sub>　V<sub>ab</sub> = -Z·S<sub>ab</sub>·erf(√p·r<sub>PC</sub>)/r<sub>PC</sub>　(ab|cd) = S<sub>ab</sub>S<sub>cd</sub>·erf(√ω·r<sub>PQ</sub>)/r<small>p=a+b，ρ=ab/p，ω=pq/(p+q)。erf 来自"高斯电荷云的静电势"：距离 r 处的势被误差函数软化了——r→∞ 恢复 1/r 库仑，r→0 有限不发散。整个引擎的"积分层"就是这四行。</small></div>
      <div class="process-flow"><span>基函数指数组</span><b>→</b><span>S、Hcore（1s 解析）</span><b>→</b><span>10 个双电子积分</span><b>→</b><span>Löwdin 正交 F'=XᵀFX</span><b>→</b><span>RHF 迭代</span><b>→</b><span>E(R) 曲线</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 基组阶梯与钱都花在哪</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>基组</th><th>每 H 函数数</th><th>H₂ RHF 能量</th><th>说明</th></tr></thead><tbody>
        <tr><td>1s 最小（第 7 章）</td><td>1（斯莱特型）</td><td>-0.5646（仅 H₂⁺）</td><td>解析可手算</td></tr>
        <tr><td>STO-3G</td><td>3 高斯</td><td>≈ -1.1167</td><td>本章；缺极化/弥散</td></tr>
        <tr><td>6-31G(d)</td><td>≈6</td><td>≈ -1.138</td><td>双ζ + 极化</td></tr>
        <tr><td>cc-pVQZ</td><td>≈30</td><td>≈ -1.1738</td><td>向完备基外推</td></tr>
      </tbody></table></div>
      <div class="note"><strong>和网格方案的取舍：</strong>第 8-13 章的 DVR 网格在"盒子里"精度无限但盒大一格积分翻四倍；高斯把积分变成闭式 + 缓存的 (μν|λσ) 表，代价是必须堆基函数来补完备性。真实程序两者思想并存——这就是为什么本章的循环结构和第 8 章逐行同构。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>ζ=1.0（标准 STO-3G 指数）、R 停在 1.4：E_HF ≈ -1.1167、ε_HOMO ≈ -0.579——和教科书逐位对上，此时把 ζ 拖离 1.0，能量只会升高，说明标准收缩已接近变分最优。</li>
        <li>运行自动扫描：势阱最低点 Rₑ ≈ 1.34 a₀（实验 1.40），Dₑ ≈ 0.18 Ha（实验 0.175）——STO-3G 甚至略微过结合。</li>
        <li>对比紫线：-1.1745 才是真实 BO 基态。RHF 停在 -1.117，那约 0.058 Ha 就是第 12 章 MP2/CI 要抢的相关能。</li>
      </ol>
      <div class="observation">观察：从第 7 章的"两个 1s 手算"到这里"六个高斯 + 10 个积分 + 同一个 SCF 循环"，模型升级了，循环没变——这台小引擎和 PySCF 的区别只是基组大小与积分缓存的工程问题。</div>
    </section>`,
  sim(cfg) {
    let R = cfg.R, dir = 1, tab, cur, eh;
    function build() {
      tab = { xs: [], es: [] };
      for (let r = 0.6; r <= 6.001; r += 0.06) tab.es.push(rhfH2(r, cfg.zeta).E), tab.xs.push(r);
      eh = hAtomE(cfg.zeta);
      recalc();
    }
    function recalc() { cur = rhfH2(R, cfg.zeta); }
    build();
    function minInfo() {
      let bi = 0;
      for (let i = 1; i < tab.es.length; i++) if (tab.es[i] < tab.es[bi]) bi = i;
      return { Re: tab.xs[bi], De: 2 * eh - tab.es[bi] };
    }
    function aoZ(i, z) {
      const C = i === 0 ? -R / 2 : R / 2;
      let v = 0;
      for (const p of cur.m.aos[i]) v += p.c * Math.exp(-p.a * (z - C) ** 2);
      return v;
    }
    return {
      set(id, v) { if (id === 'R') { R = v; recalc(); } else build(); },
      step() {
        R += dir * 0.06;
        if (R > 6) { R = 6; dir = -1; }
        if (R < 0.6) { R = 0.6; dir = 1; }
        recalc();
      },
      draw(ctx, W, H) {
        const sc = QM.plot(ctx, W, H, { l: 52, r: 10, t: 12, b: 20 }, [
          { x: tab.xs, y: tab.es, color: QM.colors.cyan, label: 'E_HF(R) 引擎实算', w: 2.2 },
          { x: [0.6, 6], y: [2 * eh, 2 * eh], color: QM.colors.green, label: '2E_H 解离极限', w: 1.2, dash: [4, 4] },
          { x: [0.6, 6], y: [-1.174475, -1.174475], color: QM.colors.purple, label: 'BO 精确值', w: 1.2, dash: [2, 5] }
        ], { x0: 0.6, x1: 6, y0: -1.25 });
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath();
        ctx.arc(sc.X(R), sc.Y(Math.max(-1.25, cur.E)), 5, 0, 7);
        ctx.fill();
      },
      chart(ctx, W, H) {
        const n = 200, xs = [], dens = [];
        for (let i = 0; i < n; i++) {
          const z = -7 + i / (n - 1) * 14;
          xs.push(z);
          const mo = cur.C[0] * aoZ(0, z) + cur.C[1] * aoZ(1, z);
          dens.push(mo * mo * 2);
        }
        QM.plot(ctx, W, H, { l: 44, r: 10, t: 10, b: 16 }, [
          { x: xs, y: dens, color: QM.colors.cyan, label: '占据轨道密度 ρ(z)（×2）', fill: true, w: 2 }
        ], { x0: -7, x1: 7 });
        const X = x => 44 + (x + 7) / 14 * (W - 54);
        ctx.fillStyle = QM.colors.amber;
        for (const p of [-R / 2, R / 2]) { ctx.beginPath(); ctx.arc(X(p), H - 16, 5, 0, 7); ctx.fill(); }
      },
      metrics() {
        const mi = minInfo();
        return [R.toFixed(2), cur.E.toFixed(5), cur.eps.toFixed(5), 'Rₑ=' + mi.Re.toFixed(2) + ' Dₑ=' + mi.De.toFixed(3)];
      }
    };
  }
});

/* ============ 第 15 章 ============ */
/* 在真实 H₂/STO-3G 上做对称性适配的最小 FCI：单重态偶宇称空间 {σg², σu²}。
   三重态 σgσu 作对照——它虽是单组态，却也能正确解离。 */
function fciH2(R, zeta) {
  const m = molH2(R, zeta);
  const sE = QM.jacobi(m.S, 2);
  const X = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let v = 0;
    for (let k = 0; k < 2; k++) v += sE.vectors[k][i] * sE.vectors[k][j] / Math.sqrt(sE.values[k]);
    X[i][j] = v;
  }
  const tf = A => {
    const out = [[0, 0], [0, 0]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      let v = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) v += X[k][i] * A[k][l] * X[l][j];
      out[i][j] = v;
    }
    return out;
  };
  const damp = (a, b, d) => [[(1 - d) * a[0][0] + d * b[0][0], (1 - d) * a[0][1] + d * b[0][1]], [(1 - d) * a[1][0] + d * b[1][0], (1 - d) * a[1][1] + d * b[1][1]]];
  let F = m.H, Cg = null, Cu = null;
  for (let it = 0; it < 200; it++) {
    const e = QM.jacobi(tf(F), 2);
    const g = [X[0][0] * e.vectors[0][0] + X[0][1] * e.vectors[0][1], X[1][0] * e.vectors[0][0] + X[1][1] * e.vectors[0][1]];
    const u = [X[0][0] * e.vectors[1][0] + X[0][1] * e.vectors[1][1], X[1][0] * e.vectors[1][0] + X[1][1] * e.vectors[1][1]];
    const res = Cg ? Math.max(Math.abs(g[0] - Cg[0]), Math.abs(g[1] - Cg[1])) : 1;
    if (g[0] + g[1] < 0) { g[0] = -g[0]; g[1] = -g[1]; }
    if (u[0] < 0) { u[0] = -u[0]; u[1] = -u[1]; }
    Cg = g; Cu = u;
    const P = [[2 * g[0] * g[0], 2 * g[0] * g[1]], [2 * g[0] * g[1], 2 * g[1] * g[1]]];
    const Fn = [[0, 0], [0, 0]];
    for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) {
      let gsum = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++)
        gsum += P[k][l] * (m.eri(mu, nu, k, l) - 0.5 * m.eri(mu, k, nu, l));
      Fn[mu][nu] = m.H[mu][nu] + gsum;
    }
    F = damp(F, Fn, 0.5);
    if (res < 1e-9) break;
  }
  const moH = (i, j) => {
    const ci = i === 0 ? Cg : Cu, cj = j === 0 ? Cg : Cu;
    let v = 0;
    for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) v += ci[a] * m.H[a][b] * cj[b];
    return v;
  };
  const moE = (i, j, k, l) => {
    const cs = [i, j, k, l].map(s => s === 0 ? Cg : Cu);
    let v = 0;
    for (let a = 0; a < 2; a++) for (let b = 0; b < 2; b++) for (let c = 0; c < 2; c++) for (let d = 0; d < 2; d++)
      v += cs[0][a] * cs[1][b] * m.eri(a, b, c, d) * cs[2][c] * cs[3][d];
    return v;
  };
  const Vn = 1 / R;
  const Hgg = 2 * moH(0, 0) + moE(0, 0, 0, 0) + Vn;
  const Huu = 2 * moH(1, 1) + moE(1, 1, 1, 1) + Vn;
  const cross = moE(0, 1, 0, 1);
  const ev = QM.jacobi([[Hgg, cross], [cross, Huu]], 2);
  const c0 = ev.vectors[0][0], c1 = ev.vectors[0][1];
  const eRhf = 2 * moH(0, 0) + moE(0, 0, 0, 0) + Vn;
  const eTri = moH(0, 0) + moH(1, 1) + moE(0, 0, 1, 1) - moE(0, 1, 0, 1) + Vn;
  return { eFci: ev.values[0], eRhf, eTri, cu2: c1 * c1, Cg, Cu, m };
}

QM.register(15, {
  eyebrow: '第 15 章 · 研究级扩展：真实体系',
  title: '解离危机：拉断的 H₂ 如何戳爆平均场',
  intro: '把第 14 章的 H₂ 越拉越长，RHF 给出荒谬的解离极限——因为闭壳层单组态被迫把两个电子锁在同一支离域轨道上，每个质子只能分到"半个电子对"。在 {σg², σu²} 的 2×2 FCI 里，双激发组态在远处与参考组态简并、自动混合，密度裂成两半，解离被拯救。这就是静态关联的真身，也是第 13 章玩具模型的实战版。',
  demo: 'H₂ 解离台：RHF 危机与最小 FCI 拯救',
  caption: '上图：占据轨道密度沿键轴剖面——青色 RHF 在中间堆出多余"胶水"，紫色 FCI 密度在远处正确裂解为两个 1s，琥珀圆点是质子。下图：E(R) 曲线——青线 RHF 高挂在错误极限，紫线 FCI 收敛到 2E_H（绿虚线），橙虚线是三重态 σgσu：单组态也能正确解离，但它是激发态。琥珀点标记当前 R。',
  steps: 1,
  formats: { R: v => v.toFixed(2), zeta: v => 'ζ = ' + v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>亲眼看到 RHF 在解离极限的定量错误：E_RHF(∞) 比 2E_H 高出多少个 0.1 Ha。</li>
        <li>理解"单组态办不到的事"其实是<strong>对称性约束</strong>：σg² 永远均分电荷，FCI 用 σu² 抵消干涉项。</li>
        <li>把静态关联（近简并）与动态关联（第 12 章 MP2）放进同一张能量账本。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 离域轨道的半个电子悖论</h3>
      <div class="formula">σ<sub>g</sub>² = ½[共价(H·H) + 离子(H⁻H⁺ + H⁺H⁻)]<small>闭壳层单组态在任意键长下都是 50% 共价 + 50% 离子混合。远处离子项要付出 H⁻ 的自排斥代价——同一支基组里 E(H⁻) 远高于 E(H)，于是 RHF 极限被抬起。2×2 FCI 把 c(σu²) 调向 ½：g²−u² ∝ χ_A(1)χ_A(2) 型双占据局域化，离子项精确相消。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>方法</th><th>R→∞ 密度</th><th>解离极限</th><th>变分下界保护?</th></tr></thead><tbody>
        <tr><td>RHF（单组态）</td><td>每核半电子，中间残留堆积</td><td>远高于 2E_H ✗</td><td>—</td></tr>
        <tr><td>最小 FCI {g²,u²}</td><td>正确裂解为两个 1s</td><td>2E_H ✓</td><td>✓</td></tr>
        <tr><td>三重态 σgσu</td><td>正确（天然局域）</td><td>2E_H ✓ 但是激发态</td><td>—</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 静态 vs 动态：相关能的两副面孔</h3>
      <div class="derivation"><p>平衡几何处 FCI−RHF 的小缺口（约 0.02 Ha）是动态相关——MP2 就能吃到；拉长后缺口爆炸式增长、c(σu²)→½，这是静态相关——必须把近简并组态显式搬进变分空间（多参考），或放弃单一组态图像。真实断键程序的"自动一致性场崩溃"、开壳层 DFT 的分数电荷误差，全是本章曲线在工业界的回声。</p></div>
      <div class="note"><strong>为什么 UHF 不算"解决"？</strong>打破自旋/空间对称的无限制 HF 确实能把电子局域到两边，但波函数变成 ⟨Σ_z⟩ 不纯的本征态自旋污染态——FCI 在同样物理内容的同时保持自旋与空间对称性。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>从 R=1.4 运行到 6：ΔE 指标从 ~0.02 单调涨到 >0.2 Ha，c(σu²) 从 ~0 爬到 0.5——相关系数的增长就是"平均场失效"的定量温度计。</li>
        <li>停在 R=5：青色与紫色密度剖面定性分裂——RHF 的两个电子仍有一半时间"挤在中间和同一边"，FCI 已经一人一个。</li>
        <li>把 ζ 调到 0.7：基组弥散化后危机依旧——这是单组态的结构性缺陷，不是基组能修的。</li>
      </ol>
      <div class="observation">观察：橙虚线（三重态）从头部就和绿线汇合——"两个电子各占一支局域轨道"这个图像在自旋平行时是免费的，在自旋反平行时却被泡利原理伪装成需要整个 FCI——化学键的量子统计本质，就在这条缝里。</div>
    </section>`,
  sim(cfg) {
    let R = cfg.R, dir = 1, tab, cur, eh;
    function build() {
      tab = { xs: [], rhf: [], fci: [], tri: [], cu: [] };
      for (let r = 0.6; r <= 6.001; r += 0.1) {
        const f = fciH2(r, cfg.zeta);
        tab.xs.push(r); tab.rhf.push(f.eRhf); tab.fci.push(f.eFci); tab.tri.push(f.eTri); tab.cu.push(f.cu2);
      }
      eh = hAtomE(cfg.zeta);
      recalc();
    }
    function recalc() { cur = fciH2(R, cfg.zeta); }
    build();
    function aoZ(i, z) {
      const C = i === 0 ? -R / 2 : R / 2;
      let v = 0;
      for (const p of cur.m.aos[i]) v += p.c * Math.exp(-p.a * (z - C) ** 2);
      return v;
    }
    function moZ(k, z) { return k === 0 ? cur.Cg[0] * aoZ(0, z) + cur.Cg[1] * aoZ(1, z) : cur.Cu[0] * aoZ(0, z) + cur.Cu[1] * aoZ(1, z); }
    return {
      set(id, v) { if (id === 'R') { R = v; recalc(); } else build(); },
      step() {
        R += dir * 0.08;
        if (R > 6) { R = 6; dir = -1; }
        if (R < 0.6) { R = 0.6; dir = 1; }
        recalc();
      },
      draw(ctx, W, H) {
        const n = 240, xs = [], rRhf = [], rFci = [];
        for (let i = 0; i < n; i++) {
          const z = -7 + i / (n - 1) * 14;
          xs.push(z);
          rRhf.push(2 * moZ(0, z) ** 2);
          rFci.push(2 * ((1 - cur.cu2) * moZ(0, z) ** 2 + cur.cu2 * moZ(1, z) ** 2));
        }
        const sc = QM.plot(ctx, W, H, { l: 48, r: 10, t: 12, b: 20 }, [
          { x: xs, y: rRhf, color: QM.colors.cyan, label: 'ρ RHF σg²', fill: true, w: 2 },
          { x: xs, y: rFci, color: QM.colors.purple, label: 'ρ FCI（含 c·σu² ' + cur.cu2.toFixed(2) + '）', w: 1.8 }
        ], { x0: -7, x1: 7 });
        ctx.fillStyle = QM.colors.amber;
        const X = x => 48 + (x + 7) / 14 * (W - 58);
        for (const p of [-R / 2, R / 2]) { ctx.beginPath(); ctx.arc(X(p), H - 22, 6, 0, 7); ctx.fill(); }
        ctx.fillStyle = QM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace';
        ctx.textAlign = 'left'; ctx.fillText('R = ' + R.toFixed(2) + ' a₀   c(σu²) = ' + cur.cu2.toFixed(3), 54, 26);
      },
      chart(ctx, W, H) {
        QM.plot(ctx, W, H, { l: 48, r: 10, t: 8, b: 14 }, [
          { x: tab.xs, y: tab.rhf, color: QM.colors.cyan, label: 'RHF', w: 2 },
          { x: tab.xs, y: tab.fci, color: QM.colors.purple, label: '最小 FCI', w: 2.2 },
          { x: tab.xs, y: tab.tri, color: QM.colors.amber, label: '三重态 σgσu', w: 1.4, dash: [5, 4] },
          { x: [0.6, 6], y: [2 * eh, 2 * eh], color: QM.colors.green, label: '2E_H', w: 1.2, dash: [3, 3] }
        ], { x0: 0.6, x1: 6 });
      },
      metrics() {
        return [R.toFixed(2), cur.eRhf.toFixed(5), cur.eFci.toFixed(5), 'ΔE静=+' + (cur.eRhf - cur.eFci).toFixed(4) + ' cᵤ²=' + cur.cu2.toFixed(3)];
      }
    };
  }
});

/* ============ 第 16 章 ============ */
QM.register(16, {
  eyebrow: '第 16 章 · 研究级扩展：真实体系',
  title: '几何优化与振动频率：让引擎顺手做光谱',
  intro: 'SCF 回答"给定核位置，电子能量多少"。真正的用法是把它挂进外循环：算能量 → 测斜率 → 挪核 → 再算，直到受力为零——几何优化；再在极小点做一次数值二阶导，力常数与振动频率应声落地——光谱学。本章在第 14 章的 RHF 引擎上补齐这两个真实程序的标准件，输出直接对标实验。',
  demo: 'RHF 势能面优化台：牛顿步滚下抛物面',
  caption: '每"单步"=一次外循环：当前 R 两侧各做一遍 SCF，三点拟合出局部抛物线，牛顿步 R-Δ=g/k（被琥珀线段标记的切线斜率 g 驱动），步长受信任域钳制。青色是完整 E(R) 曲线，粉色线段是当前切线，绿虚线是收敛点的谐振抛物线。收敛后第四格直接报出 ωₑ（cm⁻¹）。',
  steps: 1,
  formats: { R0: v => '起点 ' + v.toFixed(2), trust: v => 'Δmax = ' + v.toFixed(2), hs: v => 'h = ' + v.toFixed(3) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>搭出真实程序的标准分层：内层 SCF（第 14 章）不动，外层优化只认 E(R) 的黑箱接口。</li>
        <li>用三点有限差分同时拿到梯度 g 与力常数 k，走牛顿步 g/k 并理解信任域为何必要。</li>
        <li>完成一次量纲长征：Ha/a₀² → √(k/μ) 原子单位角频率 → ×219474.63 → cm⁻¹，对标实验 ωₑ。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 外循环的解剖</h3>
      <div class="formula">g = [E(R+h)-E(R-h)]/2h　k = [E(R+h)-2E(R)+E(R-h)]/h²　R → R + clamp(-g/k, ±Δ<sub>max</sub>)<small>h 是本章第三个滑块：太小则 SCF 收敛噪声污染二阶导（k 抖动），太大则抛物线失真（k 偏软）。牛顿步在谐振面附近一步到位；信任域 Δmax 负责在远处把步长拽回物理尺度。</small></div>
      <div class="process-flow"><span>当前 R</span><b>→</b><span>三次 SCF（E-h,E,E+h）</span><b>→</b><span>拟合 g、k</span><b>→</b><span>牛顿步 + 钳制</span><b>→</b><span>|ΔR|&lt;10⁻⁵?</span><b>→</b><span>ω=√(k/μ)</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 为什么数值梯度够用、解析梯度才是工业标准</h3>
      <div class="derivation"><p>我们的基函数钉在两个质子上随核移动，总能量对 R 的全导数含"基函数跟随"的 Pulay 项。数值有限差分 blunt 但永远正确（只要 SCF 收敛紧）；真实程序为了省掉这 ×2/×3 的 SCF 次数，推导解析梯度（CPHF 响应方程），把梯度成本压到约 1 次 SCF。优化 N 原子 3N-6 个坐标时，这个差距决定你能不能干活。</p></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>量</th><th>本章值</th><th>换算</th></tr></thead><tbody>
        <tr><td>约化质量 μ(p,p)</td><td>459.04 mₑ</td><td>mₚ/2，原子单位</td></tr>
        <tr><td>1 Ha（角频率²量纲）</td><td>219474.63 cm⁻¹</td><td>E = hc·ν̃</td></tr>
        <tr><td>实验 ωₑ(H₂)</td><td>4401 cm⁻¹</td><td>STO-3G 输出显著偏高——极小基组压缩过刚，见观察框</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>R₀=2.6：约 5-8 步收敛到 Rₑ≈1.35 a₀；盯住 |ΔR| 曲线——牛顿法在非谐区是"先大步、后骤缩"的超线性收敛。</li>
        <li>R₀=0.7（压缩端）：g 反号，优化把键拉开——同一个极小点，从两边都能滚过去。</li>
        <li>h 拉到 0.2：牛顿步更"近视"、多走两步，ω 只软降 1-2%；h 压到 0.02：结果几乎不变——势能面本身光滑，二阶导噪声早于统计噪声到达。</li>
      </ol>
      <div class="observation">观察：收敛点 ωₑ≈7700 cm⁻¹，比实验 4401 高近一倍——这不是 bug，是极小基的"账单"：STO-3G 没有弥散函数，压缩区势能墙被人为砌硬，力常数随之暴涨（第 14 章基组阶梯表在这里兑现）。Rₑ 靠变分运气尚可，而光谱常数对基组残缺远更敏感——真实程序的频率都要做非谐与基组外推才敢对标实验。</div>
    </section>`,
  sim(cfg) {
    const cache = new Map();
    function eOf(r) {
      const key = r.toFixed(9);
      if (!cache.has(key)) cache.set(key, rhfH2(r, 1.0).E);
      return cache.get(key);
    }
    const MU = 459.038, HA2CM = 219474.63;
    let tab, R, it, conv, kFit, histD, histE;
    function build() {
      tab = { xs: [], es: [] };
      for (let r = 0.6; r <= 6.001; r += 0.05) tab.xs.push(r), tab.es.push(eOf(r));
      R = cfg.R0; it = 0; conv = false; kFit = 0;
      histD = new QM.History(40); histE = new QM.History(40);
    }
    build();
    function curvAt(r) { const h = cfg.hs; return (eOf(r + h) - 2 * eOf(r) + eOf(r - h)) / (h * h); }
    function slopeAt(r) { const h = cfg.hs; return (eOf(r + h) - eOf(r - h)) / (2 * h); }
    function omega() { return conv ? Math.sqrt(kFit / MU) * HA2CM : 0; }
    return {
      set() { build(); },
      step() {
        if (conv) return;
        const g = slopeAt(R), k = curvAt(R);
        let dR = k > 1e-8 ? -g / k : -Math.sign(g) * cfg.trust * 0.5;
        dR = Math.max(-cfg.trust, Math.min(cfg.trust, dR));
        R += dR; it++;
        histD.push(Math.abs(dR)); histE.push(eOf(R));
        if (Math.abs(dR) < 1e-5 && k > 0) { conv = true; kFit = curvAt(R); }
      },
      draw(ctx, W, H) {
        const series = [{ x: tab.xs, y: tab.es, color: QM.colors.cyan, label: 'E_HF(R)', w: 2.2 }];
        const E0 = eOf(R), g = slopeAt(R);
        series.push({ x: [R - 0.45, R + 0.45], y: [E0 - 0.45 * g, E0 + 0.45 * g], color: QM.colors.pink, label: '切线 g', w: 1.6 });
        if (conv) {
          const px = [], py = [];
          for (let r = R - 0.55; r <= R + 0.55; r += 0.03) { px.push(r); py.push(E0 + 0.5 * kFit * (r - R) ** 2); }
          series.push({ x: px, y: py, color: QM.colors.green, label: '谐振抛物线 k', w: 1.8, dash: [5, 4] });
        }
        const sc = QM.plot(ctx, W, H, { l: 52, r: 10, t: 12, b: 20 }, series, { x0: 0.6, x1: 6, y0: -1.25 });
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath(); ctx.arc(sc.X(R), sc.Y(Math.max(-1.25, E0)), 6, 0, 7); ctx.fill();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.fillStyle = QM.colors.text;
        ctx.fillText(conv ? '已收敛：外循环结束，进入频率计算' : 'g=' + g.toFixed(3) + '  k=' + curvAt(R).toFixed(3), 58, 30);
      },
      chart(ctx, W, H) {
        const n = Math.max(histD.data.length, 2);
        QM.plot(ctx, W, H, { l: 46, r: 10, t: 8, b: 16 }, [
          histD.series('|ΔR| 步长', QM.colors.cyan, 0),
          histE.series('E(Rₙ)', QM.colors.purple, 1)
        ], { x0: 0, x1: n - 1 });
      },
      metrics() {
        return [String(it), R.toFixed(4), eOf(R).toFixed(5), conv ? 'ωₑ=' + omega().toFixed(0) + ' cm⁻¹' : '未收敛'];
      }
    };
  }
});

/* ============ 第 17 章 ============ */
QM.register(17, {
  eyebrow: '第 17 章 · 研究级扩展：动力学',
  title: 'Ehrenfest 动力学：原子核在量子力场里迈开腿',
  intro: '前面所有故事都钉住原子核。这一章松开钉子：电子按薛定谔方程演化，原子核按牛顿方程运动，而核受到的力是电子态对势能梯度取量子期望——Ehrenfest 动力学。它是 MD Lab 与本课程握手的时刻：你会在同一张能量账本里，同时看到玻尔振荡与动能-势能交换。',
  demo: 'Ehrenfest 台：二能级电子拖着质子走',
  caption: '模型：H₂⁺ 的两站点二能级电子（由第 7 章解析 LCAO 沿核间距构造 ε(R)、τ(R)），两支质点核在相对坐标里受 Ehrenfest 力 F=−∂[ε+τ·ρ̂₊+1/R]/∂R 运动，电子态随核实时归一。θ=−π/4 是纯成键基态，核在两体势阱里振动；θ=+π/4 把电子塞进反键轨道，质子直接飞散；θ=0 让电子在两原子间玻尔振荡，核被时均力拉着走。',
  steps: 6,
  formats: { theta: v => 'θ = ' + v.toFixed(2), dt: v => v.toFixed(3), mass: v => v.toFixed(0) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>写一次 Ehrenfest 混合传播：电子走 i|ψ̇⟩=H(R)|ψ⟩，核走 M·R̈=−∂⟨H⟩/∂R，两者用同一组力耦合。</li>
        <li>把"能量守恒"当作数值正确性的第一道闸门：电子能 + 核动能 + 1/R 之和必须平到 10⁻³ 以内。</li>
        <li>理解玻恩-奥本海默近似何时失效：当电子跃迁被核运动驱动，单张势能面（第 14-16 章）就不再够用。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 一半量子，一半经典</h3>
      <div class="formula">i∂<sub>t</sub>|ψ⟩ = ĥ(R)|ψ⟩　　M·d²R/dt² = −∂/∂R ⟨ψ|ĥ(R)|ψ⟩<small>用两站点基 {|L⟩,|R⟩}，实对称的 ĥ=ε(R)σ₀+τ(R)σₓ。把态写成 (cosθ±sinθ)/√2 时，占据差 ρ₊=±1 是运动常数——所以 θ 一旦选定，核就永远感受到成键(−)、反键(+)或两态平均(0)三种力之一。能量 E = P²/2μ + ε + τρ₊ + 1/R 严格守恒，是校验 RK4 步长的标尺。</small></div>
      <div class="process-flow"><span>当前 (ψ,R,P)</span><b>→</b><span>算 ε(R),τ(R) 与力</span><b>→</b><span>RK4 同步推进 ψ 与 R</span><b>→</b><span>重归一 ψ</span><b>→</b><span>核对 E 守恒</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 势能面交叉与非绝热</h3>
      <div class="derivation"><p>第 14-16 章把电子解在固定的 R 上，得到一张绝热能势面 V₀(R)，核在其上保守地跑——这就是标准 MD。但真实分子里，当核把体系带到两个电子态近简并的几何，电子会在面之间跃迁，单面图像崩溃。Ehrenfest 用"一张由瞬时电子布居平均出来的有效面"部分挽救了这个图像，代价是它无法正确描述波包在圆锥交叉处的分叉——于是有了表面跳跃（surface hopping）、多构态 TD-DFT 等更讲究的后继者。</p></div>
      <div class="note"><strong>时间尺度之比：</strong>电子振荡周期 ~2π/(2τ)≈20 a.u.，核振动周期 ~10³ a.u.，相差正好约 √(M/mₑ)≈43——这就是玻恩-奥本海默近似成立、以及"势能的电子绝热弹性"的物理来源。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>θ=−π/4（基态），看琥珀点沿青色绝热曲线来回振动，能量读数几乎纹丝不动。</li>
        <li>θ=+π/4（反键）：同一个 R₀，核却被紫色排斥曲线甩开，|R| 一路飙——把电子放进反键轨道等于给分子装了弹簧释放器。</li>
        <li>θ=0：电子密度在左右原子间做玻尔振荡，核被时均力拖住；把 dt 从 0.05 加到 0.2，能量漂移立刻露馅——守恒律替你把关步长。</li>
      </ol>
      <div class="observation">观察：改变 θ 只动电子、不动核的初态，却得到束缚、飞散、振荡三种截然不同的核轨迹——化学键的生死，写在电子的相位里。</div>
    </section>`,
  sim(cfg) {
    const R0 = 1.9;
    const siteE = r => {
      const S = Math.exp(-r) * (1 + r + r * r / 3);
      const Haa = -0.5 + Math.exp(-2 * r) * (1 + 1 / r) - 1 / r;
      const Hab = -0.5 * S - Math.exp(-r) * (1 + r);
      const Eg = (Haa + Hab) / (1 + S), Eu = (Haa - Hab) / (1 - S);
      return { eps: 0.5 * (Eg + Eu), tau: 0.5 * (Eu - Eg) };
    };
    let a0, a1, b0, b1, R, P, t, mu, E0, rhoP, histE, histR, driftMax;
    function build() {
      const c = Math.cos(cfg.theta), s = Math.sin(cfg.theta);
      a0 = c; b0 = 0; a1 = s; b1 = 0;
      R = R0; P = 0; t = 0; mu = 0.5 * cfg.mass; rhoP = 2 * (a0 * a1 + b0 * b1);
      histE = new QM.History(260); histR = new QM.History(260); driftMax = 0;
      E0 = energy();
    }
    function energy() { const e = siteE(R); return P * P / (2 * mu) + e.eps + e.tau * rhoP + 1 / R; }
    function deriv(y) {
      const [x0, y0, x1, y1, rr, pp] = y;
      const e = siteE(rr);
      const h = 1e-5, ep = siteE(rr + h), em = siteE(rr - h);
      const deps = (ep.eps - em.eps) / (2 * h), dtau = (ep.tau - em.tau) / (2 * h);
      const rho = 2 * (x0 * x1 + y0 * y1);
      const dV = deps + dtau * rho - 1 / (rr * rr);
      const A0 = e.eps * x0 + e.tau * x1, B0 = e.eps * y0 + e.tau * y1;
      const A1 = e.eps * x1 + e.tau * x0, B1 = e.eps * y1 + e.tau * y0;
      return [B0, -A0, B1, -A1, pp / mu, -dV];
    }
    function stepRK(dt) {
      const y = [a0, b0, a1, b1, R, P];
      const k1 = deriv(y);
      const y2 = y.map((v, i) => v + 0.5 * dt * k1[i]); const k2 = deriv(y2);
      const y3 = y.map((v, i) => v + 0.5 * dt * k2[i]); const k3 = deriv(y3);
      const y4 = y.map((v, i) => v + dt * k3[i]); const k4 = deriv(y4);
      let nv = y.map((v, i) => v + dt / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]));
      const nrm = Math.hypot(nv[0], nv[1], nv[2], nv[3]) || 1;
      a0 = nv[0] / nrm; b0 = nv[1] / nrm; a1 = nv[2] / nrm; b1 = nv[3] / nrm;
      R = nv[4]; P = nv[5]; rhoP = 2 * (a0 * a1 + b0 * b1);
      t += dt;
    }
    build();
    return {
      set() { build(); },
      step() {
        const dt = cfg.dt;
        for (let s = 0; s < 4; s++) stepRK(dt);
        const E = energy();
        driftMax = Math.max(driftMax, Math.abs(E - E0) / Math.abs(E0));
        histE.push(E); histR.push(R);
      },
      draw(ctx, W, H) {
        const xs = [], vg = [], vu = [];
        for (let r = 0.9; r <= 6.01; r += 0.05) { const e = siteE(r); xs.push(r); vg.push(e.eps - Math.abs(e.tau) + 1 / r); vu.push(e.eps + Math.abs(e.tau) + 1 / r); }
        const sc = QM.plot(ctx, W, H, { l: 52, r: 10, t: 12, b: 20 }, [
          { x: xs, y: vg, color: QM.colors.cyan, label: '成键面 V₋(R)', w: 2 },
          { x: xs, y: vu, color: QM.colors.pink, label: '反键面 V₊(R)', w: 1.8, dash: [5, 4] },
          { x: [R, R], y: [siteE(R).eps - 0.6, siteE(R).eps + 0.6], color: QM.colors.amber, w: 2.5 }
        ], { x0: 0.9, x1: 6 });
        const rhoL = a0 * a0 + b0 * b0, rhoRr = a1 * a1 + b1 * b1;
        const Xc = x => 52 + (x - 0.9) / 5.1 * (W - 62);
        const ybase = H - 30;
        ctx.fillStyle = QM.colors.purple; ctx.globalAlpha = 0.55;
        ctx.beginPath(); ctx.arc(Xc(R - 0.4), ybase, 6 + 12 * rhoL, 0, 7); ctx.fill();
        ctx.beginPath(); ctx.arc(Xc(R + 0.4), ybase, 6 + 12 * rhoRr, 0, 7); ctx.fill();
        ctx.globalAlpha = 1;
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath(); ctx.arc(sc.X(R), sc.Y(Math.max(-1.3, Math.min(0.7, energy() - P * P / (2 * mu)))), 5, 0, 7); ctx.fill();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.fillStyle = QM.colors.text;
        ctx.fillText('ρ₊=' + rhoP.toFixed(2) + '  R=' + R.toFixed(2), 58, 26);
      },
      chart(ctx, W, H) {
        const n = Math.max(histR.data.length, 2);
        QM.plot(ctx, W, H, { l: 50, r: 10, t: 8, b: 14 }, [
          histE.series('E_total', QM.colors.green, 0),
          histR.series('R(t)', QM.colors.cyan, 1)
        ], { x0: 0, x1: n - 1 });
      },
      metrics() {
        const E = energy();
        return [t.toFixed(1), (a0 * a0 + b0 * b0).toFixed(3), E.toFixed(4), driftMax.toExponential(1)];
      }
    };
  }
});

/* ============ 第 18 章 ============ */
/* 有限场（FF）极化率：H₂/STO-3G RHF 在 F‖z 下重解，α = -∂²E/∂F²。
   s 型高斯的 z 矩阵元：Z_μν = ⟨χ_μ|z|χ_ν⟩ = S_μν · (a·A_z + b·B_z)/(a+b)（乘积中心）。 */
function molField(R, F) {
  const m = molH2(R, 1.0);
  const zint = (i, j) => {
    let v = 0;
    for (const x of m.aos[i]) for (const y of m.aos[j])
      v += x.c * y.c * GINT.S(x.a, x.A, y.a, y.A) * ((x.a * x.A[2] + y.a * y.A[2]) / (x.a + y.a));
    return v;
  };
  const Z = [[zint(0, 0), zint(0, 1)], [zint(1, 0), zint(1, 1)]];
  const H = [[m.H[0][0] + F * Z[0][0], m.H[0][1] + F * Z[0][1]], [m.H[1][0] + F * Z[1][0], m.H[1][1] + F * Z[1][1]]];
  const sE = QM.jacobi(m.S, 2);
  const X = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let v = 0;
    for (let k = 0; k < 2; k++) v += sE.vectors[k][i] * sE.vectors[k][j] / Math.sqrt(sE.values[k]);
    X[i][j] = v;
  }
  const tf = A => {
    const out = [[0, 0], [0, 0]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      let v = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) v += X[k][i] * A[k][l] * X[l][j];
      out[i][j] = v;
    }
    return out;
  };
  let Fk = H, C = null;
  for (let it = 0; it < 200; it++) {
    const e = QM.jacobi(tf(Fk), 2);
    const v0 = e.vectors[0];
    const g = [X[0][0] * v0[0] + X[0][1] * v0[1], X[1][0] * v0[0] + X[1][1] * v0[1]];
    if (g[0] + g[1] < 0) { g[0] = -g[0]; g[1] = -g[1]; }
    const res = C ? Math.max(Math.abs(g[0] - C[0]), Math.abs(g[1] - C[1])) : 1;
    C = g;
    const P = [[2 * g[0] * g[0], 2 * g[0] * g[1]], [2 * g[0] * g[1], 2 * g[1] * g[1]]];
    const Fn = [[0, 0], [0, 0]];
    for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) {
      let gs = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++)
        gs += P[k][l] * (m.eri(mu, nu, k, l) - 0.5 * m.eri(mu, k, nu, l));
      Fn[mu][nu] = H[mu][nu] + gs;
    }
    Fk = Fn;
    if (res < 1e-11) break;
  }
  const P = [[2 * C[0] * C[0], 2 * C[0] * C[1]], [2 * C[0] * C[1], 2 * C[1] * C[1]]];
  const Fq = [[0, 0], [0, 0]];
  for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) {
    let gs = 0;
    for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++)
      gs += P[k][l] * (m.eri(mu, nu, k, l) - 0.5 * m.eri(mu, k, nu, l));
    Fq[mu][nu] = H[mu][nu] + gs;
  }
  let eElec = 0;
  for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) eElec += 0.5 * P[mu][nu] * (H[mu][nu] + Fq[mu][nu]);
  const E = eElec + 1 / R;
  const muZ = -(P[0][0] * Z[0][0] + 2 * P[0][1] * Z[0][1] + P[1][1] * Z[1][1]);
  return { E, mu: muZ, C, m };
}

QM.register(18, {
  eyebrow: '第 18 章 · 研究级扩展：响应性质',
  title: '极化率：用电场量电子云的软硬',
  intro: '把分子放进电场，电子云被拉变形、能量二阶下降 E(F)=E₀-½αF²——α 就是电子云的"可压缩性"。有限场法最朴素：加场、重解一次 SCF、差分两次。本章在第 14 章引擎上装电场项，顺便撞出一条选择定则：同核 H₂ 偶极恒为零，红外光谱对它一片寂静。',
  demo: '有限场台：F·ẑ 下的电子云摆动',
  caption: '场沿键轴（z）方向、大小按 F=F_max·sinφ 周期性扫动：青色是占据轨道密度，紫色竖线是其质心——外场把它拖离几何中心，撤场又回来，这个"位移÷场"就是 α。下方曲线 E(F)：完美抛物线，曲率即 -α。质心偏移始终成奇函数对称，而能量只认 |F|。',
  steps: 2,
  formats: { fmax: v => 'F_max = ' + v.toFixed(3), R: v => v.toFixed(2), F: v => v.toFixed(3) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>掌握有限场法：给哈密顿量加 F·ẑ，数值二阶导 -[E(F)-2E(0)+E(-F)]/F² 即得静态极化率。</li>
        <li>分清两条对称性账：能量对 F 是偶函数（Stark 二阶）、偶极矩是奇函数；一阶 Stark 效应要求永久偶极。</li>
        <li>把 α 当性质看趋势：键拉长电子更"散"、α 上升；共轭链越长 α 线性涨——分子超极化材料的起点。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 有限场 vs 响应理论</h3>
      <div class="formula">Ĥ(F) = Ĥ₀ + F·ẑ　E(F) = E₀ - ½αF² + O(F⁴)　α = -∂²E/∂F² ≈ -[E(F)+E(-F)-2E₀]/F²<small>真实程序首选含时微扰/CPHF（response theory），一次解方程给全张量 α 且无步长问题；有限场胜在"零新代码"——本引擎只加了一行 H += F·Z 就顺便有了 E(F)。差分有 O(F²) 截断误差：F 太小被 SCF 容差噪声淹没，太大掉进非线性区，本章的 fmax 滑块就是这台天平。</small></div>
      <div class="note"><strong>为什么 Z_μν 只要一行？</strong>两个 s 型高斯之积仍是高斯，其质心就是乘积中心 P=(aA+bB)/(a+b)，所以 ⟨χ_μ|z|χ_ν⟩ = S_μν·P_z。这是第 14 章乘积定理的白送红利。</div>
    </section>
    <section class="lesson-section">
      <h3>2. 对称性决定光谱</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>分子</th><th>μ(R)</th><th>∂μ/∂R</th><th>红外振动?</th></tr></thead><tbody>
        <tr><td>H₂（同核）</td><td>≡0（本引擎逐 R 精确给出）</td><td>=0</td><td>IR 静默 ✗</td></tr>
        <tr><td>HD（同位素）</td><td>≈0 但非严格</td><td>微小</td><td>极弱 ✓</td></tr>
        <tr><td>HF（异核）</td><td>≠0</td><td>≠0</td><td>强红外带 ✓</td></tr>
      </tbody></table></div>
      <div class="derivation"><p>红外活性正比于 |⟨v'|∂μ/∂R|v''⟩|²。同核分子反演对称使 μ̂ 的期望对所有键长恒为零——宇宙最丰分子 H₂ 在红外波段隐身，天文学家只能靠四极矩转动谱和拉曼散射找它。</p></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>R=1.35、fmax=0.020：α≈2.9 a₀³——比实验 5.4 低近一半。这不是差分误差，是 STO-3G 没有弥散函数、电子云展不开：第 16 章把频率算高了，这里把"柔软度"算低了，同一张基组账单。把 R 拖到 3.0，α 涨到 13+——键要断了，云先散。</li>
        <li>fmax 压到 0.005：看 α 读数开始乱跳——差分噪声，SCF 容差是它的上限。</li>
        <li>盯住紫色质心线：F 反号→质心反号（奇对称）；而青色密度在 ±F 下形状完全一样（偶对称）——同一幕剧的宇称两面。</li>
      </ol>
      <div class="observation">观察：极化率本质是"基态波函数被外场混进多少激发态"。键长↑、电离能↓、隙↓、α↑——第 15 章解离的软模与第 16 章基组过刚的账单，在响应性质里全部串成一条线。</div>
    </section>`,
  sim(cfg) {
    let ph = 0, F = 0, cur, e0, alpha = 0, curve = null, histA, histF;
    function build() {
      e0 = molField(cfg.R, 0).E;
      curve = { fs: [], es: [] };
      for (let f = -cfg.fmax; f <= cfg.fmax + 1e-12; f += cfg.fmax / 15) { curve.fs.push(f); curve.es.push(molField(cfg.R, f).E); }
      ph = 0; histA = new QM.History(200); histF = new QM.History(200);
      recalc();
    }
    function recalc() {
      cur = molField(cfg.R, F);
      if (Math.abs(F) > 1e-4) {
        const Em = molField(cfg.R, -F).E;
        alpha = -(cur.E + Em - 2 * e0) / (F * F);
      }
      histA.push(alpha); histF.push(F);
    }
    build();
    function densZ(z) {
      const C = [-cfg.R / 2, cfg.R / 2];
      const aos = C.map(cz => aoShell([0, 0, cz], 1.0));
      const chi = i => { let v = 0; for (const p of aos[i]) v += p.c * Math.exp(-p.a * (z - C[i]) ** 2); return v; };
      return 2 * (cur.C[0] * chi(0) + cur.C[1] * chi(1)) ** 2;
    }
    return {
      set(id, v) {
        if (id === 'F') { const r = Math.max(-1, Math.min(1, v / cfg.fmax)); ph = Math.asin(r) + (Math.cos(ph) < 0 ? Math.PI : 0); F = v; recalc(); }
        else if (id === 'R') { cfg.R = v; build(); }
        else build();
      },
      step() {
        ph += 0.07;
        F = cfg.fmax * Math.sin(ph);
        recalc();
      },
      draw(ctx, W, H) {
        const xs = [], rho = [];
        let mx = 0, mz = 0;
        for (let i = 0; i < 220; i++) {
          const z = -6 + i / 219 * 12; xs.push(z);
          const d = densZ(z); rho.push(d); mx += d; mz += d * z;
        }
        const cen = mz / mx;
        QM.plot(ctx, W, H, { l: 46, r: 10, t: 12, b: 20 }, [
          { x: xs, y: rho, color: QM.colors.cyan, label: 'ρ_occ(z)', fill: true, w: 2 },
          { x: [cen, cen], y: [0, Math.max(...rho)], color: QM.colors.purple, label: '质心', w: 2.5 },
          { x: [0, 0], y: [0, Math.max(...rho)], color: QM.colors.text, label: '几何中心', w: 1, dash: [2, 4] }
        ], { x0: -6, x1: 6 });
        ctx.fillStyle = QM.colors.amber;
        const Xc = x => 46 + (x + 6) / 12 * (W - 56);
        for (const p of [-cfg.R / 2, cfg.R / 2]) { ctx.beginPath(); ctx.arc(Xc(p), H - 24, 6, 0, 7); ctx.fill(); }
        ctx.fillStyle = QM.colors.text; ctx.font = '12px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
        ctx.fillText('F = ' + F.toFixed(3) + (F > 0 ? '  →  +z' : F < 0 ? '  ←  -z' : ''), 52, 24);
      },
      chart(ctx, W, H) {
        QM.plot(ctx, W, H, { l: 50, r: 10, t: 8, b: 14 }, [
          { x: curve.fs, y: curve.es, color: QM.colors.green, label: 'E(F) 抛物线', w: 2 },
          { x: [F, F], y: [cur.E - 0.02, cur.E + 0.02], color: QM.colors.amber, w: 3 }
        ], { x0: -cfg.fmax * 1.08, x1: cfg.fmax * 1.08 });
      },
      metrics() {
        return [F.toFixed(3), cur.mu.toFixed(4), cur.E.toFixed(5), alpha.toFixed(2) + ' a₀³'];
      }
    };
  }
});

/* ============ 第 19 章 ============ */
/* 异核双原子 HeH⁺：He 的 STO-3G（=H 指数×ζ²，ζ=1.363），Z=(2,1)，V_nuc=2/R。
   两个通用件：任意壳层 aoShellZ、任意核电荷 molAB/rhfAB——第 14-18 章的积分器原样服役。 */
const HE3G = [[6.36242139, 0.15432897], [1.15892300, 0.53532814], [0.31364979, 0.44463454]];
function aoShellZ(CN, zeta, prims) {
  const ps = prims.map(([a0, c0]) => { const a = a0 * zeta * zeta; return { a, c: c0 * (2 * a / Math.PI) ** 0.75, A: CN }; });
  let n = 0;
  for (const x of ps) for (const y of ps) n += x.c * y.c * GINT.S(x.a, x.A, y.a, y.A);
  const s = 1 / Math.sqrt(n);
  for (const p of ps) p.c *= s;
  return ps;
}
function molAB(R, zA) {
  const cen = [[0, 0, -R / 2], [0, 0, R / 2]], ZS = [2, 1];
  const aos = [aoShellZ(cen[0], zA, HE3G), aoShellZ(cen[1], 1.0, STO3G)];
  const pair = (fn, i, j) => { let v = 0; for (const x of aos[i]) for (const y of aos[j]) v += x.c * y.c * fn(x, y); return v; };
  const S = [[0, 0], [0, 0]], H = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    S[i][j] = pair((x, y) => GINT.S(x.a, x.A, y.a, y.A), i, j);
    let h = pair((x, y) => GINT.T(x.a, x.A, y.a, y.A), i, j);
    for (let n = 0; n < 2; n++) h += pair((x, y) => GINT.V(x.a, x.A, y.a, y.A, ZS[n], cen[n]), i, j);
    H[i][j] = h;
  }
  const cache = new Map();
  const eri = (i, j, k, l) => {
    const key = i + '' + j + '' + k + '' + l;
    if (cache.has(key)) return cache.get(key);
    let v = 0;
    for (const w of aos[i]) for (const x of aos[j]) for (const y of aos[k]) for (const z of aos[l])
      v += w.c * x.c * y.c * z.c * GINT.ERI(w.a, w.A, x.a, x.A, y.a, y.A, z.a, z.A);
    return cache.set(key, v), v;
  };
  return { S, H, eri, aos, cen, ZS };
}
function rhfAB(R, zA) {
  const m = molAB(R, zA);
  const sE = QM.jacobi(m.S, 2);
  const X = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let v = 0;
    for (let k = 0; k < 2; k++) v += sE.vectors[k][i] * sE.vectors[k][j] / Math.sqrt(sE.values[k]);
    X[i][j] = v;
  }
  const tf = A => {
    const out = [[0, 0], [0, 0]];
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      let v = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) v += X[k][i] * A[k][l] * X[l][j];
      out[i][j] = v;
    }
    return out;
  };
  let Fk = m.H, C = null, P = null, eOut = [0, 0];
  for (let it = 0; it < 200; it++) {
    const e = QM.jacobi(tf(Fk), 2);
    const v0 = e.vectors[0];
    const g = [X[0][0] * v0[0] + X[0][1] * v0[1], X[1][0] * v0[0] + X[1][1] * v0[1]];
    if (g[0] < 0) { g[0] = -g[0]; g[1] = -g[1]; }
    const res = C ? Math.max(Math.abs(g[0] - C[0]), Math.abs(g[1] - C[1])) : 1;
    C = g; eOut = e.values;
    P = [[2 * g[0] * g[0], 2 * g[0] * g[1]], [2 * g[0] * g[1], 2 * g[1] * g[1]]];
    const Fn = [[0, 0], [0, 0]];
    for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) {
      let gs = 0;
      for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++)
        gs += P[k][l] * (m.eri(mu, nu, k, l) - 0.5 * m.eri(mu, k, nu, l));
      Fn[mu][nu] = m.H[mu][nu] + gs;
    }
    Fk = Fn;
    if (res < 1e-11) break;
  }
  let eElec = 0;
  for (let mu = 0; mu < 2; mu++) for (let nu = 0; nu < 2; nu++) eElec += 0.5 * P[mu][nu] * (m.H[mu][nu] + Fk[mu][nu]);
  return { E: eElec + 2 / R, eps: eOut, C, P, m };
}
function heAtomE(zeta) {
  const ps = aoShellZ([0, 0, 0], zeta, HE3G);
  let h = 0, J = 0;
  const Cn = [0, 0, 0];
  for (const x of ps) for (const y of ps) h += x.c * y.c * (GINT.T(x.a, x.A, y.a, y.A) + GINT.V(x.a, x.A, y.a, y.A, 2, Cn));
  for (const x of ps) for (const y of ps) for (const z of ps) for (const w of ps) J += x.c * y.c * z.c * w.c * GINT.ERI(x.a, x.A, y.a, y.A, z.a, z.A, w.a, w.A);
  return 2 * h + J;
}
function hehProps(R, zA) {
  const r = rhfAB(R, zA);
  const zint = (i, j) => {
    let v = 0;
    for (const x of r.m.aos[i]) for (const y of r.m.aos[j])
      v += x.c * y.c * GINT.S(x.a, x.A, y.a, y.A) * ((x.a * x.A[2] + y.a * y.A[2]) / (x.a + y.a));
    return v;
  };
  const Z00 = zint(0, 0), Z01 = zint(0, 1), Z11 = zint(1, 1);
  const mu = -R / 2 - (r.P[0][0] * Z00 + 2 * r.P[0][1] * Z01 + r.P[1][1] * Z11);
  const popHe = r.P[0][0] * r.m.S[0][0] + r.P[0][1] * r.m.S[1][0];
  return { E: r.E, mu, qHe: 2 - popHe, C: r.C, m: r.m };
}

QM.register(19, {
  eyebrow: '第 19 章 · 研究级扩展：异核世界',
  title: 'HeH⁺：不对称拯救了 RHF，顺便点亮红外',
  intro: '第 15 章里 RHF 在拉断的同核键上摔得鼻青脸肿。现在换成异核的 HeH⁺——宇宙中第一个化学分子。两边轨道能级天生相差 2 Ha，HF 解自动把电子局域到 He 上，于是解离极限竟然精确了；同一份不对称还送来永久偶极与红外活性，第 18 章静默的 H₂ 在这里有了对照组。',
  demo: 'HeH⁺ 台：异核 RHF 的全场表演',
  caption: '上方：占据轨道密度——一团明显偏心的电子云，He 端肥、H 端瘦，琥珀圆点大小标出 Mulliken 净电荷。下图：E(R) 曲线与绿色虚线解离极限 He + H⁺——RHF 单组态直接落在正确渐近线上（对比第 15 章青线的高挂）。运行即沿 R 扫描：μ(R) 不再恒零，dμ/dR ≠ 0 = 红外活性判据。',
  steps: 2,
  formats: { R: v => v.toFixed(2), zeta: v => 'ζ(He) = ' + v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>看懂异核为什么拯救 RHF：轨道能级偏移让"电荷局域化"成为 HF 的免费解，离子项不再是第 15 章的毒药。</li>
        <li>用 Mulliken 布居给原子"分账"，读出一个真实的电荷转移：He 拿回多少电子、质子剩多少正。</li>
        <li>把第 18 章的选择定则反过来用：μ(R) ≠ 0 且 dμ/dR ≠ 0 → 红外活性，H₂ 的沉默与 HeH⁺ 的歌唱同源异构。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 一场对照实验的三块板</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>体系</th><th>RHF 解离极限</th><th>μ(R)</th><th>dμ/dR → 红外</th></tr></thead><tbody>
        <tr><td>H₂（第 15 章）</td><td>错：高挂 ~0.3 Ha（半电子悖论）</td><td>≡0（反演对称）</td><td>0：静默 ✗</td></tr>
        <tr><td>HeH⁺（本章）</td><td>对：自动 He + H⁺ ✓</td><td>≠0 永久偶极</td><td>≠0：活性 ✓</td></tr>
        <tr><td>共价极限 He + H</td><td>不结合（中性氩惰性）</td><td>—</td><td>无此分子</td></tr>
      </tbody></table></div>
      <div class="formula">ĥ_D = ε_A|A⟩⟨A| + ε_B|B⟩⟨B| + t(|A⟩⟨B|+h.c.)　ε_B-ε_A ≈ 2 Ha ⇒ c_A²/c_B² = (Δε/t)² ≫ 1<small>对角偏移压倒 hopping：占据轨道几乎就是 χ_He²。解离时电子"名花有主"，不存在均分悖论——同核危机本质是简并问题，异核把简并拿走了。</small></div>
    </section>
    <section class="lesson-section">
      <h3>2. 宇宙第一分子</h3>
      <div class="derivation"><p>大爆炸后 ~10⁵ 年，He + H⁺ 经由 HeH⁺ 的光致离解路径启动化学宇宙；它也是最强的中性二聚体阳离子键（Dₑ ≈ 2.5 eV）。但氩的 1s 比氢低近 2 Ha，电荷转移几乎完全——HeH⁺ 的基态非常接近 He·H⁺ 的"配位"图像，这正是它 RHF 友好的原因。</p></div>
      <div class="note"><strong>诚实声明：</strong>带电体系的偶极依赖原点（净电荷 +1），本台把原点放在几何中心；对中性分子 μ 才与原点无关。红外活性靠的是 dμ/dR，它不受此限制。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>R=1.5、ζ=1.0 起步：密度云明显偏左（He 端），qHe≈+0.27、qH≈+0.73——氦"还回"了大部分电子，质子扛走其余正电荷。把 ζ(He) 拖向 1.2，Rₑ 从偏长的 1.76 收进来、在 1.42 处与实验 1.462 擦肩；标准收缩 1.363 反而过冲成 1.26——极小基两头都偏，ζ 就是化学直觉的旋钮。</li>
        <li>运行扫到 R=8：E(R) 贴着绿虚线走——异核 RHF 全程正确渐近，第 15 章的 FCI 拯救在这里根本不需要。</li>
        <li>看 μ 读数：从 R=1.2 到 1.8 连续变化、斜率 ~0.44 a.u./a₀——这就是红外吸收带的强度来源，第 18 章 H₂ 的"静默"在这里唱了出来。</li>
      </ol>
      <div class="observation">观察：本章没有新物理积分——同一批 s 型高斯公式，只改了核电荷表和壳层指数表。量子化学引擎的"可扩展性"就是这个意思：换基组参数表，不是换代码。</div>
    </section>`,
  sim(cfg) {
    let R = cfg.R, dir = 1, tab, cur, eLim;
    function build() {
      tab = { xs: [], es: [] };
      for (let r = 0.8; r <= 8.001; r += 0.1) tab.xs.push(r), tab.es.push(rhfAB(r, cfg.zeta).E);
      eLim = heAtomE(cfg.zeta);
      recalc();
    }
    function recalc() { cur = hehProps(R, cfg.zeta); }
    build();
    function chi(i, z) {
      let v = 0;
      for (const p of cur.m.aos[i]) v += p.c * Math.exp(-p.a * (z - cur.m.cen[i][2]) ** 2);
      return v;
    }
    return {
      set(id, v) { if (id === 'R') { R = v; recalc(); } else build(); },
      step() {
        R += dir * 0.09;
        if (R > 8) { R = 8; dir = -1; }
        if (R < 0.8) { R = 0.8; dir = 1; }
        recalc();
      },
      draw(ctx, W, H) {
        const xs = [], dens = [];
        for (let i = 0; i < 240; i++) {
          const z = -6.5 + i / 239 * 13;
          xs.push(z);
          dens.push(2 * (cur.C[0] * chi(0, z) + cur.C[1] * chi(1, z)) ** 2);
        }
        QM.plot(ctx, W, H, { l: 46, r: 10, t: 12, b: 20 }, [
          { x: xs, y: dens, color: QM.colors.cyan, label: '占据轨道密度 ρ(z)', fill: true, w: 2 }
        ], { x0: -6.5, x1: 6.5 });
        const Xc = x => 46 + (x + 6.5) / 13 * (W - 56);
        const yb = H - 26;
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath(); ctx.arc(Xc(-R / 2), yb, 10, 0, 7); ctx.fill();
        ctx.beginPath(); ctx.arc(Xc(R / 2), yb, 7, 0, 7); ctx.fill();
        ctx.fillStyle = '#0b1427'; ctx.font = 'bold 10px sans-serif'; ctx.textAlign = 'center';
        ctx.fillText('He', Xc(-R / 2), yb + 4); ctx.fillText('H', Xc(R / 2), yb + 3);
        ctx.fillStyle = QM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
        ctx.fillText('q(He)=' + (cur.qHe).toFixed(2) + '  q(H)=' + (1 - cur.qHe).toFixed(2) + '  μ=' + cur.mu.toFixed(3), 52, 24);
      },
      chart(ctx, W, H) {
        const sc = QM.plot(ctx, W, H, { l: 52, r: 10, t: 8, b: 14 }, [
          { x: tab.xs, y: tab.es, color: QM.colors.cyan, label: 'E_HF(R) HeH⁺', w: 2.2 },
          { x: [0.8, 8], y: [eLim, eLim], color: QM.colors.green, label: 'He + H⁺ 正确极限', w: 1.2, dash: [4, 4] }
        ], { x0: 0.8, x1: 8 });
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath(); ctx.arc(sc.X(R), sc.Y(Math.min(-2.0, cur.E)), 5, 0, 7); ctx.fill();
      },
      metrics() {
        return [R.toFixed(2), cur.E.toFixed(5), cur.mu.toFixed(4), 'qHe=' + cur.qHe.toFixed(3) + ' qH=' + (1 - cur.qHe).toFixed(3)];
      }
    };
  }
});

/* ============ 第 20 章 ============ */
/* 嵌套 even-tempered s 壳层阶梯：母网格指数逐个向两边扩格，
   每一级都是上一级的超集 ⇒ 能量严格单调下降（变分原理的活体演示）。 */
const ET_MASTER = [0.11, 0.30, 0.82, 2.25, 6.10, 16.60, 45.00];
function etLadder(n) {
  let lo = 2, hi = 3;
  for (let k = 2; k <= n; k++) {
    if (k % 2 === 0) { if (hi < ET_MASTER.length) hi++; else lo--; }
    else { if (lo > 0) lo--; else hi++; }
  }
  return ET_MASTER.slice(lo, hi);
}
function rhfET(R, n, zeta) {
  const ex = etLadder(n).map(a => a * zeta);
  const cen = [[0, 0, -R / 2], [0, 0, R / 2]];
  const bas = [];
  for (const C of cen) for (const a of ex) bas.push({ a, A: C, c: (2 * a / Math.PI) ** 0.75 });
  const nb = bas.length;
  const S = [], H = [];
  for (let i = 0; i < nb; i++) { S.push(new Array(nb).fill(0)); H.push(new Array(nb).fill(0)); }
  for (let i = 0; i < nb; i++) for (let j = 0; j <= i; j++) {
    const x = bas[i], y = bas[j];
    S[i][j] = S[j][i] = x.c * y.c * GINT.S(x.a, x.A, y.a, y.A);
    H[i][j] = H[j][i] = x.c * y.c * (GINT.T(x.a, x.A, y.a, y.A)
      + GINT.V(x.a, x.A, y.a, y.A, 1, cen[0]) + GINT.V(x.a, x.A, y.a, y.A, 1, cen[1]));
  }
  const ec = new Map();
  const eri = (i, j, k, l) => {
    const q = ((i * nb + j) * nb + k) * nb + l;
    if (ec.has(q)) return ec.get(q);
    const a = bas[i], b = bas[j], c = bas[k], d = bas[l];
    const v = a.c * b.c * c.c * d.c * GINT.ERI(a.a, a.A, b.a, b.A, c.a, c.A, d.a, d.A);
    ec.set(q, v); return v;
  };
  const sE = QM.jacobi(S, nb);
  const X = []; for (let i = 0; i < nb; i++) X.push(new Array(nb).fill(0));
  for (let i = 0; i < nb; i++) for (let j = 0; j < nb; j++) {
    let v = 0;
    for (let k = 0; k < nb; k++) v += sE.vectors[k][i] * sE.vectors[k][j] / Math.sqrt(sE.values[k]);
    X[i][j] = v;
  }
  const tf = A => {
    const out = []; for (let i = 0; i < nb; i++) out.push(new Array(nb).fill(0));
    for (let i = 0; i < nb; i++) for (let j = 0; j < nb; j++) {
      let v = 0;
      for (let k = 0; k < nb; k++) for (let l = 0; l < nb; l++) v += X[k][i] * A[k][l] * X[l][j];
      out[i][j] = v;
    }
    return out;
  };
  let Fk = H, C = null;
  for (let it = 0; it < 150; it++) {
    const e = QM.jacobi(tf(Fk), nb);
    const v0 = e.vectors[0];
    const g = new Array(nb).fill(0);
    for (let i = 0; i < nb; i++) for (let k = 0; k < nb; k++) g[i] += X[i][k] * v0[k];
    if (g[0] + g[1] < 0) for (let i = 0; i < nb; i++) g[i] = -g[i];
    const res = C ? Math.max(...g.map((v, i) => Math.abs(v - C[i]))) : 1;
    C = g;
    const Fn = []; for (let i = 0; i < nb; i++) Fn.push(new Array(nb).fill(0));
    for (let mu = 0; mu < nb; mu++) for (let nu = 0; nu < nb; nu++) {
      let gs = 0;
      for (let k = 0; k < nb; k++) for (let l = 0; l < nb; l++)
        gs += 2 * C[k] * C[l] * (eri(mu, nu, k, l) - 0.5 * eri(mu, k, nu, l));
      Fn[mu][nu] = H[mu][nu] + gs;
    }
    Fk = Fn;
    if (res < 1e-10) break;
  }
  let eElec = 0;
  for (let mu = 0; mu < nb; mu++) for (let nu = 0; nu < nb; nu++)
    eElec += C[mu] * C[nu] * (H[mu][nu] + Fk[mu][nu]);
  return { E: eElec + 1 / R, C, bas, nb };
}
function optET(n, zeta, R0) {
  let R = R0;
  for (let it = 0; it < 24; it++) {
    const h = 0.03;
    const Ep = rhfET(R + h, n, zeta).E, E0 = rhfET(R, n, zeta).E, Em = rhfET(R - h, n, zeta).E;
    const dR = Math.max(-0.35, Math.min(0.35, -((Ep - Em) / (2 * h)) / ((Ep - 2 * E0 + Em) / (h * h))));
    R += dR;
    if (Math.abs(dR) < 1e-6) break;
  }
  const h = 0.03;
  const Ep = rhfET(R + h, n, zeta).E, fin = rhfET(R, n, zeta), Em = rhfET(R - h, n, zeta).E;
  return { R, E: fin.E, k: (Ep - 2 * fin.E + Em) / (h * h), fin };
}

QM.register(20, {
  eyebrow: '第 20 章 · 研究级扩展：完备基极限',
  title: '基组阶梯：一路向完备基极限收敛',
  intro: '第 14 章说过"高斯的代价是堆函数补完备性"，第 16、18 章各吃过一次基组账单。本章把账单结清：在一条嵌套的 even-tempered s 壳层阶梯上一级级往上爬——每级都严格包含上一级，变分原理保证能量只降不升——同时用第 16 章的牛顿优化器重新优化键长、重算振动频率，看三个数一起向极限收敛。爬到顶你会看到：s 函数再怎么堆，也摸不到实验——缺的那块叫角关联。',
  demo: '阶梯台：从 1 个高斯爬到 7 个高斯',
  caption: '每"单步"上一级台阶（壳层数 n=1..7，指数集严格嵌套，母网格画在顶部数轴上）。上图：该级基组下的占据轨道密度；下图：E(n) 阶梯下降曲线（琥珀点=当前级），绿虚线是本阶梯外推的 s 极限，紫虚线是真实 HF 极限 -1.1373——两条线之间的缝就是"没有 p 函数"的定价。四指标：AO 数 / E_HF / Rₑ(n) / ωₑ(n)，全部随级收敛。',
  steps: 1,
  formats: { zeta: v => '× ' + v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>理解"嵌套基组 ⇒ 能量单调下降"：变分原理在基组维度上的直接推论，也是收敛图的骨架。</li>
        <li>认识 even-tempered 指数网格为何是标准做法：对数轴均匀铺格，一次参数扫过多尺度。</li>
        <li>亲眼量出 s-only 极限与真实 HF 极限之差（≈0.009 Ha）：这笔钱只能由 p/d 角相关函数支付。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 一条阶梯，三张账单同时结清</h3>
      <div class="formula">E<sub>n</sub> ≥ E<sub>n+1</sub>（嵌套基组）　逐级差 Δₙ = Eₙ₊₁-Eₙ 几何衰减　E<sub>∞</sub><sup>s</sup> ≈ E₇ + Δ₆·q/(1-q)<small>最后一步就是几何级数外推——真实程序的 CBS（complete basis set）外推用 L⁻³ 或 e^{-βL} 做同样的事：用一串有限基组的结果，"看见"永远算不到的极限。本章每上一级还顺手做两件事：牛顿重优化 Rₑ(n)（第 16 章的机器）、重算 ωₑ(n)——于是 Rₑ 从 1.15 落到 1.384（实验 1.401），ωₑ 稳定在 ~6500 cm⁻¹。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>级</th><th>壳层指数</th><th>发生了什么</th></tr></thead><tbody>
        <tr><td>1</td><td>{0.82}</td><td>一个原语高斯硬撑的分子：Rₑ 偏短 22%</td></tr>
        <tr><td>2</td><td>{0.82, 2.25}</td><td>加一个更紧的——几乎白加（E 不动）！加格要加在缺自由度处</td></tr>
        <tr><td>3-5</td><td>补 0.30 / 6.10 / 0.11</td><td>松紧两侧都开了，极化/收缩解锁，能量大跳</td></tr>
        <tr><td>6-7</td><td>补 16.6 / 45.0</td><td>进入收益递减区：每级只收千分之几 Ha</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 爬不完的塔</h3>
      <div class="derivation"><p>本阶梯顶到 s 极限 −1.1287 Ha。加上 p（角相关）到 HF 极限 −1.1373；再加 CI（动力学关联）才到 −1.1745。三层缺口对应三种物理，也对应第 12 章（相关能）、第 16 章（频率过刚）、第 18 章（极化率过低）的账单来源——波函数展开的每一维自由度都明码标价，只是账单寄到不同性质上。</p></div>
      <div class="note"><strong>真实阶梯的名字：</strong>cc-pVXZ（X=D,T,Q,5…）就是本章的正规军版：每级按角动量 systematically 增补，且带标准化收缩。你现在已经认识了它的全部灵魂——嵌套、单调、外推。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>从 n=1 连爬到 7：E(n) 台阶只降不升（变分保险丝），台阶间距肉眼可见收窄——几何收敛。</li>
        <li>把 ζ 缩放拖到 0.8 或 1.3 再爬：能量整条曲线抬高——同一阶梯，均匀标度变差。第 14 章的变分 ζ 故事在高维重现。</li>
        <li>爬到顶后对照紫虚线：s-only 永远差的那 ~0.009 Ha——想看它消失，就得给基组加 p 函数（真实程序 cc-pVDZ 的 D 级）。</li>
      </ol>
      <div class="observation">观察：阶梯的收敛形状和单电子势垒隧穿一样可预测——数学级数就是量子化学的"守恒量"。任何宣称"基组无关紧要"的计算，都还没把账单摊开过。</div>
    </section>`,
  sim(cfg) {
    let n = 1, rung = null, table = [];
    function ensureRung(k) {
      if (table[k - 1]) return table[k - 1];
      const prevR = k > 1 ? ensureRung(k - 1).R : 1.45;
      const o = optET(k, cfg.zeta, prevR);
      return table[k - 1] = { n: k, E: o.E, R: o.R, fin: o.fin, w: Math.sqrt(Math.max(o.k, 0) / 459.038) * 219474.63 };
    }
    function build() { table = []; n = 1; rung = ensureRung(1); }
    build();
    function extrap() {
      if (!table[6]) return table[table.length - 1] ? table[table.length - 1].E : table[0].E;
      const d1 = table[6].E - table[5].E, d0 = table[5].E - table[4].E;
      const q = Math.abs(d0) > 1e-12 ? Math.max(0, Math.min(0.95, d1 / d0)) : 0;
      return table[6].E + d1 * q / (1 - q);
    }
    return {
      set() { build(); },
      step() { if (n < 7) { n++; rung = ensureRung(n); } },
      draw(ctx, W, H) {
        const cur = rung.fin;
        const xs = [], dens = [];
        for (let i = 0; i < 220; i++) {
          const z = -5 + i / 219 * 10; xs.push(z);
          let mo = 0;
          for (let b = 0; b < cur.nb; b++) mo += cur.C[b] * cur.bas[b].c * Math.exp(-cur.bas[b].a * (z - cur.bas[b].A[2]) ** 2);
          dens.push(2 * mo * mo);
        }
        QM.plot(ctx, W, H, { l: 44, r: 10, t: 34, b: 20 }, [
          { x: xs, y: dens, color: QM.colors.cyan, label: 'ρ_occ(z) @ R=' + rung.R.toFixed(2), fill: true, w: 2 }
        ], { x0: -5, x1: 5 });
        const Xl = e => 44 + (Math.log10(e) + 1.1) / 2.9 * (W - 54);
        ctx.strokeStyle = '#22345a'; ctx.beginPath(); ctx.moveTo(44, 14); ctx.lineTo(W - 10, 14); ctx.stroke();
        const sel = etLadder(n);
        for (const e of ET_MASTER) {
          const on = sel.indexOf(e) >= 0;
          ctx.fillStyle = on ? QM.colors.amber : '#31507c';
          ctx.beginPath(); ctx.arc(Xl(e), 14, on ? 5 : 3, 0, 7); ctx.fill();
        }
        ctx.fillStyle = QM.colors.text; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
        ctx.fillText('母网格(对数轴) 第 ' + n + ' 级 = ' + (2 * n) + ' AO', 44, 28);
      },
      chart(ctx, W, H) {
        const computed = table.filter(Boolean);
        const xs = computed.map(t => t.n), es = computed.map(t => t.E), done = xs.slice(0, n), edone = es.slice(0, n);
        QM.plot(ctx, W, H, { l: 50, r: 10, t: 8, b: 14 }, [
          { x: [1, 7], y: [extrap(), extrap()], color: QM.colors.green, label: 's 极限外推', w: 1.1, dash: [4, 4] },
          { x: [1, 7], y: [-1.1373, -1.1373], color: QM.colors.purple, label: 'HF 极限 -1.1373', w: 1.1, dash: [2, 5] },
          { x: done, y: edone, color: QM.colors.cyan, label: 'E(n) 爬级轨迹', w: 2.2 }
        ], { x0: 0.7, x1: 7.3, y0: -1.145, y1: -0.74 });
        ctx.fillStyle = QM.colors.amber;
        const scp = { X: x => 50 + (x - 0.7) / 6.6 * (W - 60), Y: y => 8 + (-0.74 - y) / 0.405 * (H - 22) };
        ctx.beginPath(); ctx.arc(scp.X(n), scp.Y(Math.max(-1.145, Math.min(-0.74, rung.E))), 5.5, 0, 7); ctx.fill();
      },
      metrics() {
        return [String(2 * n), rung.E.toFixed(6), rung.R.toFixed(3), rung.w.toFixed(0) + ' cm⁻¹'];
      }
    };
  }
});

/* ============ 第 21 章 ============ */
/* H₂⁺ 闭壳层中性 vs 单电子阳离子：三个电离能 */
function coreH2E(R, zeta) {
  const m = molH2(R, zeta);
  const sE = QM.jacobi(m.S, 2);
  const X = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let v = 0;
    for (let k = 0; k < 2; k++) v += sE.vectors[k][i] * sE.vectors[k][j] / Math.sqrt(sE.values[k]);
    X[i][j] = v;
  }
  const Hp = [[0, 0], [0, 0]];
  for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
    let v = 0;
    for (let k = 0; k < 2; k++) for (let l = 0; l < 2; l++) v += X[k][i] * m.H[k][l] * X[l][j];
    Hp[i][j] = v;
  }
  return QM.jacobi(Hp, 2).values[0] + 1 / R;
}

QM.register(21, {
  eyebrow: '第 21 章 · 终章：从轨道到谱',
  title: '电离能的三个定义：Koopmans、垂直与绝热',
  intro: '量子化学最常被问的一个数："这个分子的电离能是多少？" 教科书给 −ε_HOMO（Koopmans），实验给绝热值，而它们其实是一个势能面故事的两幕：把电子瞬间拔掉（核还停在原地）与让阳离子重新坐稳（键伸长 0.65 a₀）。终章把第 7 章的 H₂⁺ 曲线与第 14、16 章的中性 H₂ 拼成同一张图——三个数字、一次对齐实验的机会。',
  demo: '双势能面台：拔电子的三种价目',
  caption: '青色是中性 H₂ 的 RHF 曲线（Rₑ=1.35），紫色是阳离子 H₂⁺ 的曲线——它的极小点在 Rₑ⁺≈2.00，正是第 7 章 LCAO 拟合的实验键长！琥珀竖线是当前 R 处的垂直电离能（从青线跳到紫线）；两个抛物线底之间的间距是绝热电离能。绿虚线为实验值 0.5646 Ha。运行即沿 R 扫动竖线。',
  steps: 2,
  formats: { R: v => v.toFixed(2), zeta: v => 'ζ = ' + v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>分清三个电离能：Koopmans（−ε_HOMO，冻结轨道）、ΔSCF 垂直（同几何弛豫）、绝热（阳离子到自己的 Rₑ⁺）。</li>
        <li>在双势能面图上一眼读出 Franck-Condon 原理：竖直线为什么比阶梯长。</li>
        <li>用已验证的引擎对齐实验：垂直 0.589 vs 实验垂直 0.601；绝热 0.535 vs 实验 0.5646 Ha。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 一台引擎，三个价目</h3>
      <div class="formula">IP<sub>Koopmans</sub> = -ε<sub>HOMO</sub>　IP<sub>v</sub> = E⁺(R<sub>e</sub>) - E(R<sub>e</sub>)　IP<sub>a</sub> = min E⁺ - min E<small>极小基里前两者精确相等——阳离子的 1s 型轨道与中性 σg 是同一支函数（弛豫误差为零的巧合，不是定理；换第 20 章的多函数基，误差立刻现形）。绝热值比垂直小 0.055 Ha，全部来自那 0.65 a₀ 的键伸长。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>定义</th><th>本引擎 STO-3G</th><th>实验</th></tr></thead><tbody>
        <tr><td>垂直（R=1.35）</td><td>0.589 Ha = 16.0 eV</td><td>0.601 Ha = 16.3 eV</td></tr>
        <tr><td>绝热</td><td>0.535 Ha</td><td>0.5646 Ha = 15.4 eV</td></tr>
        <tr><td>Rₑ⁺(H₂⁺)</td><td>2.00 a₀</td><td>2.00 a₀（第 7 章同款）</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 为什么单电子曲线"免费准"</h3>
      <div class="derivation"><p>H₂⁺ 只有一个电子，没有 e-e 相关——极小基的误差只剩单粒子动能/势能的形状误差，所以 Rₑ⁺=2.00 直接命中实验（第 7 章 ζ=1 的 STO 给 2.49，是因为轨道太胖，不是方法错）。中性的 0.028 Ha 垂直误差与 0.030 Ha 绝热误差则同时带着两个物种各自的基组账单——做差之后并不抵消。</p></div>
      <div class="note"><strong>Koopmans 的适用边界：</strong>它的隐含假设是"移除电子后其余轨道不动"。弛豫大的体系（过渡金属 d 壳层、共轭π 体系）里 −ε_HOMO 系统性偏大——这时 ΔSCF 或光电荷定理才是诚实的算法。本课程从第 8 章的 SCF 走到今天，就是在练"每一次近似都清楚自己押在哪个假设上"。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>运行扫 R：竖线在 R=1.35 最短地连接两曲线的"腰"，在 R=4 处两条曲线都趋于平坦，IP→E(H) 的电离阈 0.4666——大核间距下电离的是那个离开的氢原子。</li>
        <li>ζ 拖到 0.85：两物种同时变"胖"，但阳离子（单电子、感受 Z=1）比中性（两电子、感受有效核电荷更小）更经不起差基组——垂直 IP 往哪走？看第四格。</li>
        <li>把琥珀点钉在 R=2.0：竖线长度 = 中性在阳离子平衡几何处的"反向垂直能"——光电子的 Franck-Condon 因子就住在这条线里。</li>
      </ol>
      <div class="observation">观察：整门课从"一个复数数组"（第 1 章）走到了"可对标实验的分子谱学量"。同一套 FFT/Jacobi/变分三件套贯穿始终——量子化学不是公式多，是同一个不动点迭代换了十七件衣服。</div>
    </section>`,
  sim(cfg) {
    const EV = 27.211386245988;      /* 1 Ha = ? eV，即 E_h ÷ e（e 是定义值）。这里以前把真值截断到 5 位小数——按位四舍五入应是 27.21139，截断就成了偏低的那个值。注释里别再抄旧数字：node _mdext.js 会把它当成写死的常量来判 */
    let R = cfg.R, dir = 1, tab;
    function build() {
      tab = { rs: [], en: [], ec: [], eps: [] };
      for (let r = 0.9; r <= 4.501; r += 0.05) {
        const n = rhfH2(r, cfg.zeta);
        tab.rs.push(r); tab.en.push(n.E); tab.ec.push(coreH2E(r, cfg.zeta)); tab.eps.push(-n.eps);
      }
    }
    build();
    function at(r) { const n = rhfH2(r, cfg.zeta); return { e2: n.E, e1: coreH2E(r, cfg.zeta), eps: -n.eps }; }
    let minima = null;
    function findMin() {
      let a = { r: 0, e: 9 }, b = { r: 0, e: 9 };
      for (let r = 0.9; r <= 4.5; r += 0.02) {
        const e2 = rhfH2(r, cfg.zeta).E, e1 = coreH2E(r, cfg.zeta);
        if (e2 < a.e) a = { r, e: e2 };
        if (e1 < b.e) b = { r, e: e1 };
      }
      minima = { ne: a, cat: b, IPa: b.e - a.e };
    }
    findMin();
    return {
      set(id) { if (id === 'R') R = cfg.R; else { build(); findMin(); } },
      step() {
        R += dir * 0.05;
        if (R > 4.5) { R = 4.5; dir = -1; }
        if (R < 0.9) { R = 0.9; dir = 1; }
      },
      draw(ctx, W, H) {
        const cur = at(R);
        const sc = QM.plot(ctx, W, H, { l: 54, r: 10, t: 12, b: 20 }, [
          { x: tab.rs, y: tab.en, color: QM.colors.cyan, label: 'E(H₂) RHF', w: 2.2 },
          { x: tab.rs, y: tab.ec, color: QM.colors.purple, label: 'E(H₂⁺) 1e', w: 2.2 },
          { x: [R, R], y: [cur.e2, cur.e1], color: QM.colors.amber, label: '', w: 3 },
          { x: [0.9, 4.5], y: [-0.5646 + minima.ne.e, -0.5646 + minima.ne.e], color: QM.colors.green, label: '实验绝热', w: 1.1, dash: [4, 4] }
        ], { x0: 0.9, x1: 4.5 });
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath(); ctx.arc(sc.X(R), sc.Y(cur.e1), 5, 0, 7); ctx.fill();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.fillStyle = QM.colors.text;
        ctx.fillText('IPv(R)=' + (cur.e1 - cur.e2).toFixed(4) + ' Ha = ' + ((cur.e1 - cur.e2) * EV).toFixed(2) + ' eV', sc.X(R) + 8, sc.Y((cur.e1 + cur.e2) / 2));
        ctx.fillStyle = QM.colors.cyan;
        ctx.fillText('Rₑ=' + minima.ne.r.toFixed(2), sc.X(minima.ne.r) - 22, sc.Y(minima.ne.e) + 14);
        ctx.fillStyle = QM.colors.purple;
        ctx.fillText('Rₑ⁺=' + minima.cat.r.toFixed(2), sc.X(minima.cat.r) - 22, sc.Y(minima.cat.e) + 14);
      },
      chart(ctx, W, H) {
        QM.plot(ctx, W, H, { l: 50, r: 10, t: 8, b: 14 }, [
          { x: tab.rs, y: tab.ec.map((e, i) => e - tab.en[i]), color: QM.colors.cyan, label: 'ΔSCF 垂直 IP(R)', w: 2 },
          { x: tab.rs, y: tab.eps, color: QM.colors.purple, label: 'Koopmans −ε(R)', w: 1.6, dash: [5, 4] },
          { x: [0.9, 4.5], y: [0.5646, 0.5646], color: QM.colors.green, label: '实验绝热 0.5646', w: 1.1, dash: [3, 3] },
          { x: [R, R], y: [0, 0.7], color: QM.colors.amber, label: '', w: 2 }
        ], { x0: 0.9, x1: 4.5, y0: 0, y1: 0.7 });
      },
      metrics() {
        const cur = at(R);
        return [R.toFixed(2), (cur.e1 - cur.e2).toFixed(4), cur.eps.toFixed(4), 'IPa=' + minima.IPa.toFixed(4) + ' | 实验 0.5646'];
      }
    };
  }
});

/* ============ 第 22 章（附录） ============ */
const MODE_NAMES = ['① 总能量', '② 平衡几何', '③ 振动频率', '④ 电离能', '⑤ 极化率', '⑥ 边界清单'];
let SIM22 = null;
QM.register(22, {
  eyebrow: '第 22 章 · 附录：对接真实软件',
  title: '毕业桥：你的教学引擎 ≈ 四大软件的前十行',
  intro: '学完 21 章，你已经从零实现了 `mol.RHF().kernel()` 背后的全部主概念。这份附录把每个课程模块一一映射到真实软件——同一屏上左边是你自己的引擎在实算，右边用按钮在 PySCF / Gaussian / ORCA / Psi4 四份等价输入之间切换，外加"输出读哪一行、单位默认是什么"两张求生表。',
  demo: '软件桥接台：一个操作，四方言',
  caption: '左栏是本引擎的实时计算（真跑 rhfH2/molField，不是查表）；右栏是顶栏按钮选中的软件写法，"单步"逐行打出，琥珀色 → 行是"输出该看哪一行"。下方柱状图横排五个量的 log₁₀|相对偏差|：绿色窄柱 = 与同规格实现锚点的算法差（10⁻⁵），琥珀宽柱 = 极小基与实验的模型差（10⁻¹ 量级）——代码早已对齐工业实现，剩下的差是物理近似该背的账。',
  steps: 1,
  formats: { mode: v => MODE_NAMES[+v] || MODE_NAMES[0] },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>把课程 21 章的每个模块对应到真实软件（PySCF/Gaussian/ORCA/Psi4）的具体输入与输出——不再有任何"黑箱恐惧"。</li>
        <li>会写 PySCF 的最小工作流，并认得 Gaussian route section、ORCA <code>!</code> 行、Psi4 molecule 块这三种方言的骨架。</li>
        <li>分清两类误差：实现差（你的引擎 vs PySCF，10⁻⁵ Ha）与模型差（STO-3G vs 实验，10⁻¹ 量级）——只有前者可以用测试消灭。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 课程模块 → 生产软件对照表</h3>
      <div class="table-wrap"><table class="code-map"><thead><tr><th>课程模块</th><th>PySCF 对象</th><th>更大的世界</th></tr></thead><tbody>
        <tr><td>第 14 章 高斯积分 GINT</td><td>mol.intor('int1e_*')</td><td>Obara-Saika / McMurchie-Davidson / Rys 求积三大家族</td></tr>
        <tr><td>第 8 章 SCF 循环</td><td>mf.kernel()</td><td>+ DIIS 外推、level shifting、初猜密度矩阵</td></tr>
        <tr><td>第 16 章 几何优化</td><td>geomopt.run(mf)</td><td>解析梯度（CPHF）代替数值差分</td></tr>
        <tr><td>第 9/15 章 CI/FCI</td><td>ci.CISD / fci.SCI</td><td>CCSD(T)（cc 模块）、DMRG（活性空间）</td></tr>
        <tr><td>第 13 章 KS-DFT</td><td>dft.RKS + libxc</td><td>GGA/meta-GGA/rSH 全景 + D3 色散校正</td></tr>
        <tr><td>第 18 章 有限场</td><td>properties.polarizability</td><td>响应理论一次给全张量与超极化率</td></tr>
        <tr><td>第 17 章 Ehrenfest</td><td>—（生态缺口）</td><td>表面跳跃 SHARC/Newton-X、含时 RECP 传播子</td></tr>
        <tr><td>第 6 章 解析基线</td><td>—（测试基准）</td><td>Atomic Centered Hartree-Fock 精确值表</td></tr>
      </tbody></table></div>
      <div class="note"><strong>生态地图：</strong>分子波函数法：PySCF（开源 Python，与本课程同构）、Psi4、ORCA（学术免费）、Gaussian、GAMESS、NWChem。平面波周期固体：Quantum ESPRESSO、VASP、CP2K、GPAW。分析可视化：Multiwfn（波函数分析的事实标准）、Avogadro、Jmol。选型：学方法用 PySCF，出文章按领域挑（分子 ORCA/Psi4，固体 QE/CP2K，方法开发 PySCF）。</div>
    </section>
    <section class="lesson-section">
      <h3>2. PySCF 五分钟上手（对照你的引擎）</h3>
      <div class="formula"><pre>from pyscf import gto, geomopt, Hessian
mol = gto.M(atom='H 0 0 -0.7; H 0 0 0.7', basis='sto-3g')
mf = mol.RHF(); mf.kernel()          # → -1.116678  = 第 14 章的整台引擎
Hessian.Hessian(mf).kernel()[0]      # cm⁻¹          = 第 16 章的二阶导
geomopt.run(mf)                      # Rₑ            = 第 16 章的外循环</pre><small>pip install pyscf（3.8–3.12 有预编译 wheel）。注意 <code>mol.RHF()</code> 返回的对象里，<code>get_hcore</code> 是你的 H_core、<code>get_jk</code> 是你的 (μν|λσ) 缓存、<code>mo_coeff/mo_energy</code> 是你的 C 和 ε——每个字段都能在这门课里找到出生证明。</small></div>
    </section>
    <section class="lesson-section">
      <h3>3. 四家脾气：输出读哪行、坐标什么单位</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>软件</th><th>坐标默认单位</th><th>能量读哪行</th><th>优化收敛标志</th></tr></thead><tbody>
        <tr><td>Gaussian</td><td>Å（Z-Matrix 另论）</td><td><code>SCF Done: E(RHF) =</code></td><td>Stationary point found</td></tr>
        <tr><td>ORCA</td><td>Å</td><td><code>FINAL SINGLE POINT ENERGY</code></td><td>THE OPTIMIZATION HAS CONVERGED</td></tr>
        <tr><td>Psi4</td><td>Å（块内可 <code>units bohr</code>）</td><td><code>DF-RHF Total Energy</code></td><td>Optimization is complete</td></tr>
        <tr><td>PySCF</td><td>Å（可 <code>unit='bohr'</code>）</td><td><code>kernel()</code> 返回值</td><td>geomopt 返回的收敛对象</td></tr>
      </tbody></table></div>
      <div class="note"><strong>新手第一事故源就是单位：</strong>同一份 <code>.xyz</code>（Å）喂给以为它是 bohr 的程序，键长直接差 1.9 倍。本课程一直在原子单位里生活（第 14 章的 R=1.4 a₀），出门记得换算：1 a₀ = 0.529177 Å。第二事故源是高斯型函数收缩系数的归一约定——好消息：第 14 章踩过这颗雷的人不会再被它炸。</div>
    </section>
    <section class="lesson-section">
      <h3>4. 你的引擎做不到什么（边界清单）</h3>
      <div class="derivation"><p>诚实的差距表：① 积分用 s 型高斯 + 共线特例，真实软件是任意角动量 Cartesian/球谐 + Obara-Saika 递推；② SCF 用固定混合比，生产用 DIIS（误差向量外推，30 步变 6 步）；③ 未用点群对称（H₂ 的 g/u 分块能白捡一倍速度）；④ 无赝势/相对论（重元素必须）；⑤ 数值梯度而非解析（CPHF）；⑥ 单线程。每一条都有名字、有教材、有下一门课——但你已经在 21 章里亲手实现过它们的"零阶版"。</p></div>
      <ol class="experiment-steps">
        <li>顶栏在 PySCF→Gaussian→ORCA→Psi4 之间切换，模式 ①→⑤ 逐个走：同一件事，四种方言，一个数值。</li>
        <li>盯着柱状图：第一根绿柱为什么比后面矮四个数量级？（答案：因为那一行比较的是"你 vs 同规格实现"，其余是"模型 vs 自然"。）</li>
        <li>装好 PySCF 后第一件事：复现第 14 章的 -1.11668 和第 19 章的 HeH⁺——然后你会对"可复现"三个字有全新的体感。</li>
      </ol>
      <div class="observation">观察：全课 22 章的终点不是"你会写量子化学软件"，而是"你再也骗不了自己"——每个数字知道从哪个积分、哪个近似、哪张账单里来。这正是"先实现、再验证"这门手艺的全部回报。</div>
    </section>`,
  sim(cfg) {
    let modes = [], shown = 1, mode = +cfg.mode || 0;
    function build() {
      modes = [];
      const E0 = rhfH2(1.4, 1.0).E;
      let R = 1.4;
      for (let it = 0; it < 14; it++) {
        const h = 0.02;
        const Ep = rhfH2(R + h, 1.0).E, E1 = rhfH2(R, 1.0).E, Em = rhfH2(R - h, 1.0).E;
        const dR = Math.max(-0.2, Math.min(0.2, ((Ep - Em) / (2 * h)) / ((Ep - 2 * E1 + Em) / (h * h))));
        R -= dR;
        if (Math.abs(dR) < 1e-6) break;
      }
      const hf = 0.03;
      const k2 = (rhfH2(R + hf, 1.0).E - 2 * rhfH2(R, 1.0).E + rhfH2(R - hf, 1.0).E) / (hf * hf);
      const w = Math.sqrt(Math.max(k2, 0) / 459.038) * 219474.63;
      const ipk = -rhfH2(R, 1.0).eps;
      const F = 0.02;
      const alpha = -(molField(R, F).E + molField(R, -F).E - 2 * molField(R, 0).E) / (F * F);
      modes.push({ name: MODE_NAMES[0], expr: 'rhfH2(1.4, 1.0).E', val: E0, fmt: E0.toFixed(5) + ' Ha', ref: -1.11668, refSrc: 'PySCF/教科书 STO-3G', kind: '算法差', unit: '' });
      modes.push({ name: MODE_NAMES[1], expr: '第 16 章牛顿外循环 × 14 步', val: R, fmt: R.toFixed(3) + ' a₀', ref: 1.401, refSrc: '实验', kind: '模型差（基组）', unit: '' });
      modes.push({ name: MODE_NAMES[2], expr: '∂²E/∂R² → √(k/μ)', val: w, fmt: w.toFixed(0) + ' cm⁻¹', ref: 4401, refSrc: '实验', kind: '模型差（基组）', unit: '' });
      modes.push({ name: MODE_NAMES[3], expr: '-ε_HOMO = -rhfH2(Rₑ).eps', val: ipk, fmt: ipk.toFixed(4) + ' Ha', ref: 0.601, refSrc: '实验垂直', kind: '模型差（相关）', unit: '' });
      modes.push({ name: MODE_NAMES[4], expr: "molField(Rₑ, ±F) 三点差分", val: alpha, fmt: alpha.toFixed(2) + ' a₀³', ref: 5.39, refSrc: '实验', kind: '模型差（弥散）', unit: '' });
      modes.push({ name: MODE_NAMES[5], expr: '见课文边界清单', val: null, fmt: '—', ref: null, refSrc: '—', kind: 'n/a', unit: '' });
      shown = 1;
    }
    build();
    mode = Math.max(0, Math.min(5, +cfg.mode || 0));
    let soft = 'pyscf';
    const CODES = {
      pyscf: [
        ['from pyscf import gto', "mol = gto.M(atom='H 0 0 -0.7;", '                  "H 0 0 0.7', "          basis='sto-3g')", 'mf = mol.RHF()', 'mf.kernel()', '→ E = -1.116678 Ha'],
        ['from pyscf import geomopt', 'mf = mol.RHF().run()', 'mf = geomopt.run(mf)', '# 解析梯度+trust-radius', 'print(mf.mol.atom_coords())', "→ Rₑ -> 1.35 a₀ (STO-3G)"],
        ['from pyscf import Hessian', 'h = Hessian(mf)   # CPHDF', 'freq_cm = h.kernel()[0]', '# -> STO-3G ~7700 cm⁻¹', '# -> aug-cc-pCVTZ ~4500'],
        ['mf.kernel()', 'eps = mf.mo_energy', 'ip_koop = -eps[0]', 'from pyscf import cc', '# 更准: E(H2)+E(H2+) 差', '# ΔSCF ≈ 0.53(绝热)'],
        ['# 响应理论: 一次给全', 'from pyscf import properties', 'p = properties.polarizability(mf)', 'p.kernel()  # 张量 α_ij', '# 有限场: mol.set_common_orig', '# + mf.dip_moment() 差分'],
        ['周期固体: Quantum ESPRESSO', '赝势+平面波  pwoz.in', 'Multiwfn: 波函数分析', 'ORCA: DLPNO 大体系', 'Newton-X: 表面跳跃', '你的引擎: 以上全无 (:']
      ],
      gaussian: [
        ['#p HF/STO-3G', '', 'H2 single point', '', 'H 0.0 0.0 -0.37042', 'H 0.0 0.0 0.37042', '→ SCF Done: E(RHF) = -1.11668'],
        ['#p HF/STO-3G Opt', '', 'H2 optimize', '', 'H 0.0 0.0 -0.37042', 'H 0.0 0.0 0.37042', '→ 收敛后末行给内坐标 R'],
        ['#p HF/STO-3G Freq', '', 'H2 freq', '', 'H 0.0 0.0 -0.37042', 'H 0.0 0.0 0.37042', '→ Frequencies -- 7750. (STO-3G)'],
        ['! ΔSCF 拆成两个 job:', '#p HF/STO-3G   + 分子块 0 1', '#p HF/STO-3G   + 分子块 1 2', '! Koopmans 不写新输入:', '! 读 Molecular Orbitals 节', '→ HOMO = -0.5782 a.u.'],
        ['#p HF/STO-3G Polar', '', 'H2 polar', '', 'H 0.0 0.0 -0.37042', 'H 0.0 0.0 0.37042', '→ α=xx yy zz 各向张量表'],
        ['! Gaussian 的主场:', '! 基组库/PSP 最齐全', '! IEFPCM 隐式溶剂全家桶', '! ONIOM 多层方法鼻祖', '→ 闭源，学校机房的老朋友']
      ],
      orca: [
        ['! HF STO-3G', '* xyz 0 1', '   H   0.0   0.0  -0.37042', '   H   0.0   0.0   0.37042', '*', '→ FINAL SINGLE POINT', '     ENERGY   -1.116678'],
        ['! HF STO-3G Opt', '* xyz 0 1', '   H  0.0 0.0 -0.37042', '   H  0.0 0.0 0.37042', '*', '→ "OPTIMIZATION COMPLETED"', '   后的坐标块给 Rₑ'],
        ['! HF STO-3G Freq', '* xyz 0 1', '   H  0.0 0.0 -0.37042', '   H  0.0 0.0 0.37042', '*', '→ IR Intensities 表', '   (偶极对 R 导数在里头)'],
        ['! 中性: * xyz 0 1', '! 阳离子: * xyz 1 2', '# 两遍算取差 = ΔSCF', '# Koopmans: 读', '# "Orbital Energies" 表', '→ HOMO 那一行取负'],
        ['! HF STO-3G Polar', '* xyz 0 1', '   H  0.0 0.0 -0.37042', '   H  0.0 0.0 0.37042', '*', '→ "Polarizability Tensor"', '   α_iso = (αxx+αyy+αzz)/3'],
        ['! ORCA 的主场:', '! DLPNO-CCSD(T): 万原子', '! RIJCOSX + def2 系列', '! 学术免费(注册即下载)', '→ 当下性价比之王']
      ],
      psi4: [
        ['molecule h2 {', '  units bohr', '  H  0  0 -0.7', '  H  0  0  0.7', '  charge 0', '}', "energy('hf/sto-3g')", '→ -1.116678 Hartree'],
        ["optimize('hf/sto-3g')", '# 解析梯度(默认)更快', '# g tol 收紧靠 set_', '→ 收敛时打印新坐标', '# 注意 psi4 默认 Å!'],
        ["freq('hf/sto-3g')", '# CPSCF 二阶响应', '→ 谐波频率表 cm-1', '# 全实频=极小点', '# 虚频=鞍点(第16章的账)'],
        ['e, w = energy(', "  'hf/sto-3g', return_wfn=True)", 'eps = w.epsilon_orbital()', '→ HOMO=eps[0,0] 取负', '# ΔSCF: charge 1 spin 2', '# 再算一次做差'],
        ['# 有限场(照第18章!):', 'psi4.set_options(', "  {'FIELD': [0,0,0.02]})", "energy('hf/sto-3g')", '# ±F 与 0 三点差分', '→ 或 property(Polar) 模块'],
        ['Psi4 的主场:', '# BSD 开源可改源码', '# SAPT 对称适应微扰强', '# 解析梯度/导数全家桶', '→ 方法开发者的乐园']
      ]
    };
    const codeFor = () => CODES[soft][mode];
    const self = {
      set(id, v) { if (id === 'mode') { mode = Math.max(0, Math.min(5, v)); shown = 1; } },
      step() { const c = codeFor(); if (shown < c.length) shown++; },
      draw(ctx, W, H) {
        ctx.fillStyle = '#050c18'; ctx.fillRect(0, 0, W, H);
        const m = modes[mode];
        ctx.font = 'bold 15px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left';
        ctx.fillStyle = QM.colors.amber; ctx.fillText('操作 ' + m.name, 24, 34);
        ctx.font = '13px ui-monospace, Consolas, monospace';
        ctx.fillStyle = QM.colors.text; ctx.fillText('QM Lab 引擎（左：本页实算）', 24, 66);
        ctx.fillText(soft.toUpperCase() + ' 写法（右：等价输入）', 484, 66);
        ctx.strokeStyle = '#26385e'; ctx.beginPath(); ctx.moveTo(460, 56); ctx.lineTo(460, H - 40); ctx.stroke();
        ctx.fillStyle = QM.colors.cyan; ctx.fillText('  ' + m.expr, 24, 92);
        ctx.fillStyle = '#eef7ff'; ctx.font = 'bold 15px ui-monospace, Consolas, monospace';
        ctx.fillText('  值  ' + m.fmt, 24, 120);
        ctx.font = '13px ui-monospace, Consolas, monospace'; ctx.fillStyle = QM.colors.purple;
        if (m.ref !== null) {
          ctx.fillText('  参照 ' + m.refSrc, 24, 150);
          ctx.fillText('       = ' + (Math.abs(m.ref) < 1000 ? m.ref : m.ref.toString()), 24, 168);
          const rel = Math.abs(m.val - m.ref) / Math.abs(m.ref);
          ctx.fillStyle = m.kind.indexOf('算法') === 0 ? QM.colors.green : QM.colors.amber;
          ctx.fillText('  偏差 ' + rel.toExponential(2) + '   [' + m.kind + ']', 24, 196);
        } else {
          ctx.fillStyle = QM.colors.text; ctx.fillText('  见课文"边界清单"一节', 24, 150);
        }
        const c = codeFor();
        for (let i = 0; i < shown; i++) {
          ctx.fillStyle = c[i][0] === '→' ? QM.colors.amber : QM.colors.green;
          ctx.fillText(c[i], 476, 92 + i * 22);
        }
        if (shown < c.length) { ctx.fillStyle = QM.colors.text; ctx.fillText('# 单步继续打印…', 476, 92 + shown * 22); }
      },
      chart(ctx, W, H) {
        QM.frame(ctx, W, H, { l: 46, r: 10, t: 10, b: 22 });
        const n = 5, bw = (W - 56) / n;
        ctx.font = '10px ui-monospace, Consolas, monospace';
        for (let i = 0; i < n; i++) {
          const m = modes[i];
          const rel = Math.abs(m.val - m.ref) / Math.abs(m.ref);
          const lg = Math.max(0, Math.min(1, (Math.log10(rel) + 6) / 6));
          const h = lg * (H - 40);
          const alg = m.kind.indexOf('算法') === 0;
          ctx.fillStyle = i === mode ? (alg ? '#79d7a3' : QM.colors.amber) : (alg ? '#2f7a4f' : '#6d5527');
          ctx.fillRect(56 + i * bw + bw * .22, H - 22 - h, bw * .56, h);
          ctx.fillStyle = QM.colors.text; ctx.textAlign = 'center';
          ctx.fillText(m.name.slice(0, 2), 56 + i * bw + bw / 2, H - 9);
          ctx.fillStyle = '#8094b8'; ctx.fillText('1e' + Math.round(Math.log10(rel)), 56 + i * bw + bw / 2, H - 28 - h);
        }
        ctx.textAlign = 'left'; ctx.fillStyle = QM.colors.text;
        ctx.fillText('log₁₀|相对偏差|（柱越矮越准）', 50, 20);
      },
      metrics() {
        const m = modes[mode];
        const rel = m.ref !== null ? Math.abs(m.val - m.ref) / Math.abs(m.ref) : null;
        return [MODE_NAMES[mode].slice(0, 4), m.fmt, m.ref !== null ? m.refSrc : '—', rel !== null ? rel.toExponential(1) + ' ' + m.kind : '—'];
      }
    };
    SIM22 = self;
    const btns = document.querySelectorAll('.mode-switch button[data-soft]');
    btns.forEach(b => b.addEventListener('click', () => {
      if (SIM22 !== self) return;
      btns.forEach(x => x.setAttribute('aria-pressed', String(x === b)));
      soft = b.dataset.soft; shown = 1;
      const cv = document.getElementById('simCanvas');
      if (cv) self.draw(cv.getContext('2d'), cv.width, cv.height);
    }));
    return self;
  }
});

/* ============ 第 23 章 ============ */
QM.register(23, {
  eyebrow: '第 23 章 · 基组与方法',
  title: '基组误差与方法误差',
  intro: '基组决定用哪些函数表示轨道，方法决定怎样近似处理电子间的相互作用。这里用受限的一维双电子模型分别测试两种影响。',
  demo: '比较两种偏差',
  caption: '上图的橙点沿配对 CI 曲线移动。下图显示相对 CI(16) 的绝对偏差，取常用对数，小于 10⁻⁶ 的值画在 −6 处。',
  steps: 1,
  formats: { g: v => v.toFixed(1), trap: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>先固定方法，再固定空间</h2>
      <p>模型只允许两电子占据同一个空间轨道。从 M 个轨道得到 M 个配对组态。将它们的哈密顿矩阵对角化，得到配对 CI 能量 C(M)。把同一组轨道下的简化二阶近似记为 P(M)。</p>
      <div class="formula">P(M) − C(16) = [C(M) − C(16)] + [P(M) − C(M)]</div>
      <ul class="goal-list">
        <li>基组项固定配对 CI，比较 M 和 16 个轨道的差，反映截断空间的影响。</li>
        <li>方法项固定 M，比较二阶近似与配对 CI。相加时要保留符号，两个偏差可能互相抵消。</li>
      </ul>
      <h3>怎样读这三条线</h3>
      <p>橙线固定使用最低轨道的双占据能量，没有重新优化轨道。青线允许混合更多配对组态，能量不会升高。紫线使用二阶修正，可能低于青线。</p>
      <p>先单步到 M = 4，记录图像。再运行到 M = 16，比较两项。将约束刚度 k 调小，观察二阶结果怎样变化。</p>
      <div class="note">这里的参照值 C(16) 只覆盖有限的配对空间。真实分子的 HF、MP2 和全组态相互作用计算包含更多步骤。不能据此推断真实 HF 能量与基组大小无关。</div>
    </section>`,
  sim(cfg) {
    const { N, L, dx, x, T } = DVR.build(64, 16);
    const MMAX = 16;
    let hfE, mp2 = [], fci = [], M = 2, dir = 1;
    function W(u) { return cfg.g * Math.exp(-u * u / 2) / Math.sqrt(2 * Math.PI); }
    function coulomb(p1, p2) {
      let s = 0;
      for (let i = 0; i < N; i++) { let t = 0; for (let j = 0; j < N; j++) t += p2[j] * W(x[i] - x[j]) * dx; s += p1[i] * t * dx; }
      return s;
    }
    function build() {
      const vext = x.map(v => 0.5 * cfg.trap * v * v);
      const F0 = []; for (let i = 0; i < N; i++) F0.push(T[i].slice());
      for (let i = 0; i < N; i++) F0[i][i] += vext[i];
      const ev = QM.jacobi(F0, N);
      const orbs = ev.vectors.slice(0, MMAX), epsArr = ev.values.slice(0, MMAX);
      const hArr = orbs.map(p => {
        let e = 0;
        for (let i = 0; i < N; i++) {
          let lap = T[i][i] * p[i];
          if (i > 0) lap += T[i][i - 1] * p[i - 1];
          if (i < N - 1) lap += T[i][i + 1] * p[i + 1];
          e += p[i] * (lap + vext[i] * p[i]);
        }
        return e;
      });
      const J0a = orbs.map(p => {
        const q = orbs[0].map((v, i) => v * p[i] / dx);
        return coulomb(q, q);
      });
      const HC = [];
      for (let a = 0; a < MMAX; a++) {
        HC.push(new Array(MMAX).fill(0));
        const ra = orbs[a].map(v => v * v / dx);
        for (let b = 0; b <= a; b++) {
          let v;
          if (a === b) v = 2 * hArr[a] + coulomb(ra, ra);
          else {
            const q = orbs[a].map((u, i) => u * orbs[b][i] / dx);
            v = coulomb(q, q);
          }
          HC[a][b] = v; HC[b][a] = v;
        }
      }
      hfE = HC[0][0];
      mp2 = []; fci = [];
      let corr = 0;
      for (let Mx = 1; Mx <= MMAX; Mx++) {
        if (Mx > 1) corr -= (J0a[Mx - 1] * J0a[Mx - 1]) / (epsArr[Mx - 1] - epsArr[0]);
        mp2.push(hfE + corr);
        const A = []; for (let i = 0; i < Mx; i++) A.push(HC[i].slice(0, Mx));
        fci.push(QM.jacobi(A, Mx).values[0]);
      }
      M = 2; dir = 1;
    }
    build();

    return {
      set() { build(); },
      step() { M += dir; if (M > MMAX) { M = MMAX; dir = -1; } if (M < 2) { M = 2; dir = 1; } },
      draw(ctx, W_, H) {
        const xs = [], eHF = [], eMP2 = [], eFCI = [];
        for (let m = 2; m <= MMAX; m++) { xs.push(m); eHF.push(hfE); eMP2.push(mp2[m - 1]); eFCI.push(fci[m - 1]); }
        const scale = QM.plot(ctx, W_, H, { l: 46, r: 10, t: 12, b: 18 }, [
          { x: xs, y: eHF, color: QM.colors.amber, label: '固定参考态', w: 1.6, dash: [5, 4] },
          { x: xs, y: eMP2, color: QM.colors.purple, label: '二阶近似', w: 2 },
          { x: xs, y: eFCI, color: QM.colors.cyan, label: '配对 CI(M)', w: 2.4 },
          { x: [2, MMAX], y: [fci[MMAX - 1], fci[MMAX - 1]], color: QM.colors.green, label: '参考 CI(16)', w: 1.2, dash: [3, 3] }
        ], { x0: 2, x1: MMAX });
        ctx.fillStyle = QM.colors.amber;
        ctx.beginPath(); ctx.arc(scale.X(M), scale.Y(fci[M - 1]), 5, 0, 7); ctx.fill();
      },
      chart(ctx, W_, H) {
        const xs = [], lHF = [], lMP2 = [], lFCI = [];
        const exact = fci[MMAX - 1];
        const lg = v => Math.log10(Math.max(v, 1e-6));
        for (let m = 2; m <= MMAX; m++) {
          xs.push(m); lHF.push(lg(Math.abs(hfE - exact))); lMP2.push(lg(Math.abs(mp2[m - 1] - exact))); lFCI.push(lg(Math.abs(fci[m - 1] - exact)));
        }
        QM.plot(ctx, W_, H, { l: 46, r: 10, t: 8, b: 16 }, [
          { x: xs, y: lHF, color: QM.colors.amber, label: 'log₁₀|偏差| 参考态', w: 1.6, dash: [5, 4] },
          { x: xs, y: lMP2, color: QM.colors.purple, label: '二阶近似', w: 2 },
          { x: xs, y: lFCI, color: QM.colors.cyan, label: '配对 CI', w: 2.2 }
        ], { x0: 2, x1: MMAX, y0: -6 });
      },
      metrics() {
        const exact = fci[MMAX - 1];
        const basis = fci[M - 1] - exact, method = mp2[M - 1] - fci[M - 1];
        const fmt = v => (v > 0 ? '+' : '') + v.toExponential(2);
        return ['M=' + M, hfE.toFixed(5), fci[M - 1].toFixed(5), '基组 ' + fmt(basis) + ' | 方法 ' + fmt(method)];
      }
    };
  }
});
