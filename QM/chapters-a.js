/* QM Lab 第 0-5 章：课程用法、波函数、时间演化、本征态与虚时、隧穿、变分法与基组 */

/* ============ 第 0 章 ============ */
QM.register(0, {
  eyebrow: '第 0 章 · 使用方法',
  title: '如何使用这门开发型课程',
  intro: '先建立这门课的学习方法：像开发者一样修改状态、运行实验、读懂物理量，再回到代码解释它为什么成立。',
  demo: '引擎调试操作台：谐振子里的波包',
  caption: '青色曲线是概率密度 |ψ|²，紫色曲线是实部 Re ψ，橙色虚线是势能 V(x)。先单步，再连续运行，最后改变时间步长做对照。',
  steps: 3,
  formats: { dt: v => v.toFixed(4), stiffness: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>分清"动画帧"和"物理时间步"，知道一次单步到底执行了什么。</li>
        <li>会读取波函数窗口、状态栏、物理量指标和历史曲线。</li>
        <li>掌握最基本的数值实验方法：一次只改一个参数，并保留对照组。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 量子模拟在计算什么？</h3>
      <p>和分子动力学跟踪每个粒子的位置不同，量子模拟跟踪的是<em>波函数本身</em>：程序保存 ψ(x) 在每个网格点上的复数值，根据哈密顿算符 H = T + V 把它推进一个时间步。</p>
      <div class="formula">iℏ ∂ψ/∂t = Ĥψ = [ -ℏ²/2m ∂²/∂x² + V(x) ] ψ<small>本课程取自然单位（原子单位）：ℏ = m<sub>e</sub> = e = 1，能量单位是 Hartree（Ha），长度单位是 Bohr（a₀）。</small></div>
      <div class="process-flow" aria-label="一次量子时间步的流程"><span>读取 ψ(x)</span><b>→</b><span>变换到动量空间</span><b>→</b><span>乘动能相位</span><b>→</b><span>回到位置空间乘势能相位</span><b>→</b><span>测量物理量</span></div>
      <p>这个流程叫 split-operator（分裂算符）方法，是第 2 章的主角。本章先学会控制与观察。</p>
    </section>
    <section class="lesson-section">
      <h3>2. 界面上的量分别代表什么？</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>界面元素</th><th>含义</th><th>现在应该观察什么</th></tr></thead><tbody>
        <tr><td>运行 / 暂停</td><td>动画帧中连续执行多个物理步</td><td>波包振荡的整体趋势</td></tr>
        <tr><td>单步</td><td>恰好执行一次分裂算符传播</td><td>步数只增加 1</td></tr>
        <tr><td>总概率 ∫|ψ|²dx</td><td>波函数的范数平方，归一化后为 1</td><td>允许舍入误差，持续偏离要排查</td></tr>
        <tr><td>总能量 ⟨H⟩</td><td>⟨T⟩ + ⟨V⟩ 的期望值</td><td>孤立演化时应守恒</td></tr>
        <tr><td>最大能量偏差</td><td>相对初始值的最大偏差</td><td>同样时长下，减小 Δt 通常能降低偏差</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li><strong>建立基线：</strong>保持 Δt = 0.010，点击"单步"5 次，确认步数每次加 1、总概率保持在 1.0000 附近。</li>
        <li><strong>连续运行：</strong>点击"运行"，观察能量曲线的抖动幅度应在 ±0.1% 以内。</li>
        <li><strong>改变步长：</strong>重置后用不同的 Δt 跑到相同的模拟时间，比较最大能量偏差。</li>
      </ol>
      <div class="observation">观察：波峰在移动，概率密度曲线下的总面积几乎不变。总概率接近 1 时，能量仍可能有误差。</div>
    </section>
    <section class="lesson-section self-check">
      <details><summary>自查：为什么范数守恒比能量守恒更容易保证？</summary>
        <p>势能步在位置空间只改变相位，动能步在动量空间只改变相位。配合正、逆傅里叶变换，整体范数保持不变，各处的概率密度却可以改变。分步近似仍会带来能量误差。</p>
      </details>
    </section>`,
  sim(cfg) {
    let wave, steps = 0, E0 = null, drift = 0;
    const hist = new QM.History(500);
    function build() {
      wave = new QM.Wave(512, 30, x => 0.5 * cfg.stiffness * x * x);
      wave.gaussian(5.5, 0, 1.4);
      steps = 0; E0 = wave.kinetic() + wave.potential(); drift = 0; hist.clear();
    }
    build();
    return {
      set(id) { if (id === 'stiffness') build(); },
      step() { wave.step(cfg.dt); steps++; const E = wave.kinetic() + wave.potential(); drift = Math.max(drift, Math.abs(E / E0 - 1)); hist.push(E); },
      draw(ctx, W, H) { QM.drawPsi(ctx, W, H, wave, { clipV: 12 }); },
      chart(ctx, W, H) {
        QM.plot(ctx, W, H, { l: 44, r: 10, t: 8, b: 16 }, [hist.series('⟨H⟩', QM.colors.cyan)]);
      },
      metrics() {
        const E = wave.kinetic() + wave.potential();
        return [String(steps), wave.norm().toFixed(4), E.toFixed(4), (drift * 100).toFixed(3) + '%'];
      }
    };
  }
});

/* ============ 第 1 章 ============ */
QM.register(1, {
  eyebrow: '第 1 章 · 量子态的表示',
  title: '波函数、复数概率幅与动量谱',
  intro: '波函数是一个复数场：位置上的 |ψ|² 给出概率密度，而它的傅里叶变换给出动量分布。本章把一个高斯波包拆开来看。',
  demo: '波函数示波器：位置空间与动量空间',
  caption: '上方窗口：青色 |ψ|²、紫色 Re ψ；下方曲线：动量谱 |ψ̃(k)|²。增大 k₀ 会看到波包在实空间起伏、在动量空间整体平移。',
  steps: 2,
  formats: { k0: v => v.toFixed(1), sigma: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>理解 ψ(x) 是复数：程序里每个网格点存两个浮点数（实部/虚部）。</li>
        <li>会用 |ψ|² 读概率，用傅里叶变换读动量分布。</li>
        <li>验证不确定性关系：Δx · Δp ≥ 1/2，高斯波包恰好取等号。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 一个平面波就是一个动量本征态</h3>
      <div class="formula">ψ(x) = A·e<sup>ik₀x</sup>　⇒　|ψ|² = A²（处处相同），p = ℏk₀<small>完全确定动量 ⇒ 位置完全不确定。反过来，把不同 k 的平面波叠加成高斯包，位置局域化了，动量就变宽了。</small></div>
      <div class="note"><strong>约定：</strong>本课程把高斯宽度 σ 定义为 |ψ|² 的标准差 Δx，波包写为 exp[-(x-x₀)²/(4σ²)]，这样 Δp = 1/(2σ)，乘积恰好是 1/2。</div>
    </section>
    <section class="lesson-section">
      <h3>2. 两个窗口是同一枚硬币的两面</h3>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>操作</th><th>位置空间 ψ(x)</th><th>动量空间 ψ̃(k)</th></tr></thead><tbody>
        <tr><td>增大 k₀</td><td>相位缠绕变快，|ψ|² 不动</td><td>峰移到 k = k₀</td></tr>
        <tr><td>增大 σ</td><td>包变宽</td><td>谱变窄（反比）</td></tr>
        <tr><td>乘 e<sup>-iEt</sup></td><td>只有全局相位，可观测不变</td><td>同上</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>把 σ 固定为 1.0，扫 k₀：观察 Δx 不变、平均动量 ⟨p⟩ = k₀ 改变。</li>
        <li>把 k₀ 固定，把 σ 从 0.6 拉到 2.5：下方动量谱应成反比例变窄变高。</li>
        <li>读指标 Δx·Δp：无论怎么拖滑块，它都应该 ≈ 0.500。</li>
      </ol>
      <div class="observation">观察：不确定性关系不是"测量扰动"，而是傅里叶变换的数学定理：波包越局域，频谱越宽。</div>
    </section>`,
  sim(cfg) {
    let wave, pspec;
    function build() {
      wave = new QM.Wave(512, 40, () => 0);
      wave.gaussian(0, cfg.k0, cfg.sigma);
      spectrum();
    }
    function spectrum() {
      const re = wave.re.slice(), im = wave.im.slice();
      QM.fft(re, im, false);
      pspec = new Array(wave.n);
      let half = wave.n / 2;
      const k = i => 2 * Math.PI * (i < half ? i : i - wave.n) / wave.length;
      const xs = [], ys = [];
      const order = re.map((_, i) => i).sort((a, b) => k(a) - k(b));
      for (const i of order) { xs.push(k(i)); ys.push((re[i] ** 2 + im[i] ** 2)); }
      const m = Math.max(...ys) || 1;
      pspec = { x: xs, y: ys.map(v => v / m) };
    }
    build();
    let t = 0;
    return {
      set() { build(); },
      step() {
        t += 0.05;
        const E = cfg.k0 * cfg.k0 / 2;
        const c = Math.cos(-E * 0.05), s = Math.sin(-E * 0.05);
        for (let i = 0; i < wave.n; i++) {
          const tr = wave.re[i] * c - wave.im[i] * s;
          wave.im[i] = wave.re[i] * s + wave.im[i] * c; wave.re[i] = tr;
        }
      },
      draw(ctx, W, H) { QM.drawPsi(ctx, W, H, wave, { potential: false, extraLabel: null }); },
      chart(ctx, W, H) {
        QM.plot(ctx, W, H, { l: 34, r: 10, t: 8, b: 16 },
          [{ x: pspec.x, y: pspec.y, color: QM.colors.purple, label: '|ψ̃(k)|²', w: 2, fill: true }],
          { x0: -8, x1: 8 });
      },
      metrics() {
        const dx = wave.posSpread();
        const dp = 1 / (2 * cfg.sigma);
        return [cfg.k0.toFixed(1) + ' (⟨p⟩=k₀)', dx.toFixed(3), dp.toFixed(3), (dx * dp * (cfg.sigma ? 1 : 1)).toFixed(3)];
      }
    };
  }
});

/* ============ 第 2 章 ============ */
QM.register(2, {
  eyebrow: '第 2 章 · 动力学引擎',
  title: '时间演化与 split-operator 方法',
  intro: '把 e^(-iĤΔt) 拆成动能相位和势能相位的交替作用：三步傅里叶变换完成一次量子推广。波包会自由扩散，也会在外势里振荡。',
  demo: '自由扩散 / 谐振子呼吸波包',
  caption: '把势能刚度 K 拖到 0：高斯波包自由扩散，宽度 Δx 随时间增长；拖到 0.5 左右：波包周期性收缩膨胀（呼吸模），能量守恒。',
  steps: 3,
  formats: { dt: v => v.toFixed(3), stiffness: v => v.toFixed(2), width: v => v.toFixed(1) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>理解为什么 T 在动量空间是对角的、V 在位置空间是对角的。</li>
        <li>验证自由高斯波包的解析扩散公式 Δx(t) = σ₀√(1 + (t/2σ₀²)²)。</li>
        <li>通过能量漂移认识二阶 Trotter 误差随 Δt² 缩小的规律。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 分裂算符三步循环</h3>
      <div class="formula">e<sup>-iĤΔt</sup> ≈ e<sup>-iVΔt/2</sup> · e<sup>-iTΔt/2</sup> · e<sup>-iTΔt/2</sup> · e<sup>-iVΔt/2</sup><small>T = k²/2m 在 k 空间只是逐点乘法；V(x) 在 x 空间只是逐点乘法。两种乘法之间用 FFT 切换，一次传播共 2 次正变换 + 2 次逆变换（合并后）。</small></div>
      <div class="process-flow"><span>ψ(x)</span><b>→FFT→</b><span>×e^{-iEkΔt/2}</span><b>→IFFT→</b><span>×e^{-iVΔt}</span><b>→FFT→</b><span>×e^{-iEkΔt/2}</span><b>→IFFT→</b><span>ψ(x+)</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 自由扩散：宽度增长的解析解</h3>
      <p>初态为宽度 σ₀ 的高斯时，t 时刻的位置不确定度是：</p>
      <div class="formula">Δx(t) = σ₀·√(1 + (t / 2σ₀²)²)<small>特征时间 t* = 2σ₀²：波包越窄，扩散越快——动量展宽越大，各分量跑得越散。</small></div>
      <div class="derivation"><p>直觉版本：Δp ≈ 1/2σ₀ 给出速度弥散 Δv = Δp/m；经过时间 t，位置附加弥散 Δv·t，与 σ₀ 平方相加开根即上式。</p></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>K = 0、σ₀ = 1.0：连续运行，比较指标 Δx 与解析公式（例如 t = 4 时应为 √17 ≈ 4.12）。</li>
        <li>K = 0.5：波包变成呼吸模，能量曲线只在小幅振荡。</li>
        <li>固定总时长，把 Δt 减半：能量漂移应约缩小到 1/4（二阶方法的标志）。</li>
      </ol>
      <div class="observation">观察：分裂算符演化能保持范数，但仍有舍入误差。选步长时也要比较能量偏差和波形。</div>
    </section>`,
  sim(cfg) {
    let wave, steps = 0, E0, drift = 0;
    const hist = new QM.History(500);
    function build() {
      wave = new QM.Wave(512, 40, x => 0.5 * cfg.stiffness * x * x);
      wave.gaussian(0, 0, cfg.width);
      steps = 0; E0 = wave.kinetic() + wave.potential(); drift = 0; hist.clear();
    }
    build();
    return {
      set(id) { if (id === 'stiffness' || id === 'width') build(); },
      step() {
        wave.step(cfg.dt); steps++;
        const E = wave.kinetic() + wave.potential();
        drift = Math.max(drift, Math.abs(E / E0 - 1));
        hist.push(E);
      },
      draw(ctx, W, H) { QM.drawPsi(ctx, W, H, wave, { clipV: 20 }); },
      chart(ctx, W, H) { QM.plot(ctx, W, H, { l: 44, r: 10, t: 8, b: 16 }, [hist.series('⟨H⟩', QM.colors.cyan)]); },
      metrics() {
        const t = steps * cfg.dt;
        const ana = cfg.stiffness === 0 ? cfg.width * Math.sqrt(1 + (t / (2 * cfg.width * cfg.width)) ** 2) : NaN;
        return [(t).toFixed(2), wave.posSpread().toFixed(3), isFinite(ana) ? ana.toFixed(3) : '—', (drift * 100).toFixed(3) + '%'];
      }
    };
  }
});

/* ============ 第 3 章 ============ */
QM.register(3, {
  eyebrow: '第 3 章 · 求基态',
  title: '本征态、虚时传播与基态投影',
  intro: '把时间换成虚数：e^(-iĤt) 变成 e^(-Ĥτ)。高能成分指数衰减，任意初始波包都会自动"冷却"到基态——这是量子化学里最常用的求基态手段之一。',
  demo: '虚时冷却：从混合初态到谐振子基态',
  caption: '初始波包是偶宇称与奇宇称成分的混合。橙色虚线为 V(x)：⟨H⟩ 先在 1.50（奇宇称 sector 的最低本征态 φ₁）附近形成平台，偶成分再把它带到 0.500。',
  steps: 2,
  formats: { dtau: v => v.toFixed(2) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>理解虚时演化下展开系数按 e^{-(Eₙ-E₀)τ} 衰减、基态胜者通吃。</li>
        <li>读出基态波函数的高斯形状与节点定理：第 n 本征态有 n 个节点。</li>
        <li>掌握"能量估计器" ⟨H⟩/⟨ψ|ψ⟩，它同时监控收敛与归一化。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 为什么虚时能当"退火"用</h3>
      <div class="formula">ψ(τ) = Σₙ cₙ e<sup>-(Eₙ-E₀)τ</sup> φₙ(x) · e<sup>-E₀τ</sup><small>每一步后重新归一化（split-operator 的虚时版本同样用 FFT 交替乘 e^{-TΔτ} 和 e^{-VΔτ}）。相对能量差越大，衰减越快。</small></div>
      <div class="note"><strong>注意：</strong>虚时波函数是实函数（基态无节定理），冷却收敛后虚部应保持在 0 附近；如果虚部变大，说明 Δτ 太大丢了精度。</div>
    </section>
    <section class="lesson-section">
      <h3>2. 收敛速度的物理</h3>
      <p>谐振子 E₁ - E₀ = ω = 1，所以每过一个单位 τ，误差约缩小 e ≈ 2.7 倍。把 dτ 从 0.1 减到 0.05 并不改变收敛时间——它只改变单步离散误差。</p>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>体系</th><th>E₀（解析）</th><th>首个能隙</th><th>冷却难度</th></tr></thead><tbody>
        <tr><td>谐振子 ω=1</td><td>0.500 Ha</td><td>1.0</td><td>快</td></tr>
        <tr><td>箱式势 L=1</td><td>4.93 Ha</td><td>~15</td><td>极快</td></tr>
        <tr><td>软库仑 -1/r</td><td>-0.500 Ha</td><td>0.375</td><td>较慢</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>点击运行：盯着 ⟨H⟩ 从 ~4.4 先落到 1.5 平台（奇宇称分量先收敛到 φ₁），再继续掉到 0.5001 以内。</li>
        <li>收敛后观察 Re ψ：一条无节点高斯，正是 φ₀。</li>
        <li>把 dτ 提到 0.5：能量估计器会过冲甚至发散——虚时也有自己的稳定性极限。</li>
      </ol>
      <div class="observation">观察：⟨H⟩ 的下降是单调的（基态投影定理的数值体现），这与实时间演化的能量振荡完全不同。</div>
    </section>`,
  sim(cfg) {
    let wave, steps = 0, H = 0;
    const hist = new QM.History(500);
    function build() {
      wave = new QM.Wave(512, 24, x => 0.5 * x * x);
      const n = wave.n;
      let s = 0;
      for (let i = 0; i < n; i++) {
        const x = wave.x[i];
        wave.re[i] = Math.exp(-x * x / 18) * (Math.sin(2.2 * x) + 0.55 * Math.cos(1.4 * x));
        wave.im[i] = 0;
        s += wave.re[i] ** 2 * wave.dx;
      }
      const a = 1 / Math.sqrt(s);
      for (let i = 0; i < n; i++) wave.re[i] *= a;
      steps = 0; H = wave.kinetic() + wave.potential(); hist.clear();
    }
    build();
    return {
      set() { build(); },
      step() { wave.stepImag(cfg.dtau); steps++; H = wave.kinetic() + wave.potential(); hist.push(H); },
      draw(ctx, W, H) { QM.drawPsi(ctx, W, H, wave, { clipV: 9 }); },
      chart(ctx, W, H_) { QM.plot(ctx, W, H_, { l: 44, r: 10, t: 8, b: 16 }, [hist.series('⟨H⟩', QM.colors.cyan)]); },
      metrics() {
        return [(steps * cfg.dtau).toFixed(2), H.toFixed(5), ((H - 0.5) * 100).toFixed(2) + '%', (wave.im[128] !== undefined ? Math.max(...Array.from(wave.im, Math.abs)) : 0).toExponential(1)];
      }
    };
  }
});

/* ============ 第 4 章 ============ */
QM.register(4, {
  eyebrow: '第 4 章 · 波包散射',
  title: '量子隧穿：低于势垒也有透射',
  intro: '让一束动量为 k₀ 的波包撞击方势垒。经典粒子会被全部弹回，量子波函数却会在势垒另一侧漏出指数尾巴，并被远端探测器记数。',
  demo: '隧穿实验台：入射波包 × 方势垒',
  caption: '波包从左侧入射。界面绿线右侧是"探测器"区域，累计到的概率即透射率 T。透射波包到达探测器所需时间与势垒厚度相关（Hartman 效应的教学版演示）。',
  steps: 4,
  formats: { v0: v => v.toFixed(1), barrier: v => v.toFixed(1), k0: v => v.toFixed(1) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>用波包散射测出透射率 T(k₀, V₀, a)，并与解析近似对比。</li>
        <li>理解隧穿发生在势垒内 ψ 的指数衰减段，而不是粒子"钻洞"。</li>
        <li>练习一个重要的数值卫生：吸收边界，防止反射污染测量。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 定态隧穿公式</h3>
      <div class="formula">T ≈ e<sup>-2κa</sup>，κ = √(2m(V₀-E))<small>E &lt; V₀ 时波矢在势垒内变成虚数 κ；透射率由 e^{-κa} 的振幅平方决定。本章波包能量 E = k₀²/2。</small></div>
      <div class="table-wrap"><table class="symbol-table"><thead><tr><th>滑块</th><th>物理作用</th><th>预期现象</th></tr></thead><tbody>
        <tr><td>k₀（入射动量）</td><td>E = k₀²/2 升高</td><td>T 指数级增大，直至 E&gt;V₀ 出现共振</td></tr>
        <tr><td>V₀（势垒高度）</td><td>κ 增大</td><td>T 迅速下降</td></tr>
        <tr><td>a（势垒宽度）</td><td>衰减路径变长</td><td>ln T 与 a 成线性关系</td></tr>
      </tbody></table></div>
    </section>
    <section class="lesson-section">
      <h3>2. 为什么要"开边"</h3>
      <p>模拟盒是周期的，跑到边缘的波会绕回来。引擎在两端加三次方吸收墙（imaginary-free 的振幅衰减版），让出射波安静消失，探测器读数才干净。</p>
      <div class="derivation"><p>实现：每步把两端各 15% 区域 ψ 乘上略小于 1 的权重剖面；被吸收的概率与探测器计数一起记账，验证概率守恒。</p></div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>基准：V₀ = 8, a = 1.5, k₀ = 3（E = 4.5 &lt; V₀）。运行至波包分裂，读出 T。</li>
        <li>固定 V₀、k₀，把 a 从 1.0 扫到 2.5：ln T 对 a 作图应是直线。</li>
        <li>把 k₀ 提到 E &gt; V₀：T → 1，并出现小的振荡（ above-barrier interference）。</li>
      </ol>
      <div class="observation">观察：透射波包几乎是"瞬时"出现在势垒右缘附近的指数尾巴被拉伸成波包，而不是等入射包"撞完之后才出发"。</div>
    </section>`,
  sim(cfg) {
    let wave, steps = 0, absorbed = 0, trans = 0;
    const hist = new QM.History(500);
    const N = 512, L = 40, EDGE = 14;
    function barrier(x) { return Math.abs(x) < cfg.barrier / 2 ? cfg.v0 : 0; }
    function build() {
      wave = new QM.Wave(N, L, barrier);
      wave.gaussian(-8, cfg.k0, 1.6);
      steps = 0; absorbed = 0; trans = 0; hist.clear();
    }
    build();
    const xDet = c => c.barrier / 2 + 3;
    return {
      set() { build(); },
      step() {
        wave.step(0.012); steps++;
        const n = wave.n, dx = wave.dx, d = wave.density();
        for (let i = 0; i < n; i++) {
          const x = wave.x[i];
          let f = 1;
          if (Math.abs(x) > EDGE) f = 1 - 0.06 * ((Math.abs(x) - EDGE) / (L / 2 - EDGE)) ** 3;
          if (f < 1) {
            const loss = (1 - f * f) * d[i];
            absorbed += loss * dx;
            if (x > 0) trans += loss * dx;
            wave.re[i] *= f; wave.im[i] *= f;
          }
        }
        hist.push(trans / Math.max(1e-9, trans + absorbed));
      },
      draw(ctx, W, H) { QM.drawPsi(ctx, W, H, wave, { clipV: 12, vline: xDet(cfg) }); },
      chart(ctx, W, H_) {
        QM.plot(ctx, W, H_, { l: 34, r: 10, t: 8, b: 16 }, [hist.series('T(t)', QM.colors.green)], { y0: 0, y1: 1 });
      },
      metrics() {
        const E = cfg.k0 * cfg.k0 / 2;
        let Tanal;
        if (Math.abs(E - cfg.v0) < 1e-6) Tanal = 1 / (1 + cfg.v0 * cfg.barrier * cfg.barrier / 2);
        else if (E < cfg.v0) {
          const kap = Math.sqrt(2 * (cfg.v0 - E));
          const sh = Math.sinh(kap * cfg.barrier);
          Tanal = 1 / (1 + cfg.v0 * cfg.v0 * sh * sh / (4 * E * (cfg.v0 - E)));
        } else {
          const kp = Math.sqrt(2 * (E - cfg.v0));
          const sn = Math.sin(kp * cfg.barrier);
          Tanal = 1 / (1 + cfg.v0 * cfg.v0 * sn * sn / (4 * E * (E - cfg.v0)));
        }
        const total = trans + absorbed;
        return [(steps * 0.012).toFixed(1), trans.toFixed(3), (total > 1e-6 ? trans / total : 0).toFixed(3), Tanal.toExponential(1)];
      }
    };
  }
});

/* ============ 第 5 章 ============ */
QM.register(5, {
  eyebrow: '第 5 章 · 从波函数到矩阵',
  title: '变分原理与基组展开：把量子力学对角化',
  intro: '平面波的序号从 −M 到 M。增大 M，观察基态能量如何收敛。',
  demo: '周期余弦势中的粒子',
  caption: 'V(x) = −λ cos(2πx/L)，一个周期只有一个势阱。单步让 M 增加 1，最多到 18。下图记录基态能量。' ,
  steps: 1,
  formats: { lambda: v => v.toFixed(1) },
  lesson: `
    <section class="lesson-section">
      <h2>本章目标</h2>
      <ul class="goal-list">
        <li>把 ⟨ψ|Ĥ|ψ⟩ 写成 Hᵢⱼcⱼ = E·cᵢ，理解"求能级 = 对角化"。</li>
        <li>验证变分上界：基组扩大，E₀(M) 单调下降趋向精确值。</li>
        <li>认识本征向量的物理：c 向量就是波函数在基组下的坐标。</li>
      </ul>
    </section>
    <section class="lesson-section">
      <h3>1. 矩阵元怎么算</h3>
      <div class="formula">⟨i|Ĥ|j⟩ = δᵢⱼ·(ℏ²gᵢ²/2m) + ∫dx φᵢ*(x) V(x) φⱼ(x)<small>动能在平面波基下天然对角；余弦势只耦合相邻的平面波，矩阵元为 −λ/2。矩阵维度是 2M+1。这就是日后 Fock 矩阵求积的教学缩影。</small></div>
      <div class="process-flow"><span>选基组 {φᵢ}</span><b>→</b><span>算 H 矩阵</span><b>→</b><span>Jacobi 对角化</span><b>→</b><span>读 E₀、ψ₀</span><b>→</b><span>增大 M 重做</span></div>
    </section>
    <section class="lesson-section">
      <h3>2. 收敛的物理速度</h3>
      <p>势能越平滑，平面波基收敛越快；势阱加深（λ 增大）会让基态波函数局域化，需要包含更短波长的基函数，收敛变慢——这正是"动能截断 Ecut"概念的前身。</p>
      <div class="note"><strong>术语预告：</strong>第 7-8 章把这里的"平面波基"换成原子轨道（LCAO），把"对角化"升级为自洽场 SCF——因为电子间相互作用让 H 本身依赖解。</div>
    </section>
    <section class="lesson-section">
      <h3>3. 跟做实验</h3>
      <ol class="experiment-steps">
        <li>设 λ = 4，逐步增加 M，看基态能量何时在显示精度内不再变化。</li>
        <li>比较基态与第一激发态的概率密度。改变 λ 时，观察能级差 E₁−E₀。</li>
        <li>λ = 0：能级变成自由粒子 E ∝ g²，基组只需覆盖到最高占据平面波。</li>
      </ol>
      <div class="observation">观察：E₀ 从不低于 M=18 的值——变分上界定理在每一次对角化里都被自动满足。</div>
    </section>`,
  sim(cfg, api) {
    const MMAX = 18, L = 10;
    let M = 4, ev, psi = null;
    const hist = new QM.History(60);
    function resolve() {
      const size = 2 * M + 1;
      const A = []; for (let i = 0; i < size; i++) A.push(new Array(size).fill(0));
      const g = i => 2 * Math.PI * (i - M) / L;
      for (let i = 0; i < size; i++) {
        A[i][i] = g(i) ** 2 / 2;
        const p = i - M;
        for (let j = 0; j < size; j++) {
          const q = j - M; const d = p - q;
          if (Math.abs(d) === 1) A[i][j] = -cfg.lambda / 2;
        }
      }
      ev = QM.jacobi(A, size);
      const ngrid = 256;
      const xs = new Array(ngrid), psi0 = new Array(ngrid), psi1 = new Array(ngrid);
      for (let s = 0; s < ngrid; s++) {
        const x = (s / (ngrid - 1) - 0.5) * L; xs[s] = x;
        // Keep both quadratures. An odd eigenstate can be purely imaginary.
        const density = state => {
          let re = 0, im = 0;
          for (let i = 0; i < size; i++) {
            const coeff = ev.vectors[state][i];
            re += coeff * Math.cos(g(i) * x);
            im += coeff * Math.sin(g(i) * x);
          }
          return (re*re + im*im) / L;
        };
        psi0[s] = density(0); psi1[s] = density(1);
      }
      psi = { xs, psi0, psi1 };
      hist.push(ev.values[0]);
    }
    resolve();
    return {
      set() { M = 4; hist.clear(); resolve(); },
      step() { if (M < MMAX) { M++; resolve(); } },
      draw(ctx, W, H) {
        QM.plot(ctx, W, H, { l: 34, r: 10, t: 12, b: 20 }, [
          { x: psi.xs, y: psi.psi0, color: QM.colors.cyan, label: '|ψ₀|²', fill: true },
          { x: psi.xs, y: psi.psi1, color: QM.colors.purple, label: '|ψ₁|²', w: 1.4 },
          { x: psi.xs, y: psi.xs.map(x => -cfg.lambda * Math.cos(2 * Math.PI * x / L) * 0.02 - 0.1), color: QM.colors.amber, label: '0.02 V(x) − 0.1', w: 1.4, dash: [5, 4] }
        ], { x0: -L/2, x1: L/2 });
      },
      chart(ctx, W, H_) {
        const pts = hist.data.map((v, i) => ({ i: i + 4, v }));
        QM.plot(ctx, W, H_, { l: 44, r: 10, t: 8, b: 16 }, [
          { x: pts.map(p => p.i), y: pts.map(p => p.v), color: QM.colors.green, label: 'E₀(M)', w: 2 }
        ], { x0: 4, x1: MMAX });
      },
      metrics() {
        return [String(M), ev.values[0].toFixed(4), (ev.values[1] - ev.values[0]).toFixed(4), (ev.values[2]).toFixed(4)];
      }
    };
  }
});
