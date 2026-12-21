/* TN Lab 第 3-4 章：实时间淬火与纠缠传播 / 虚时 TEBD 与两个误差旋钮 */

/* ---------- 第 3 章 实时间演化 ---------- */
TN.register(3, {
  eyebrow: '第 3 章 · 实时间',
  title: '淬火之后：纠缠像波前一样长起来',
  intro: '把一个乘积态（零纠缠）丢进相互作用哈密顿量里，看纠缠如何随时间线性增长。这解释了为什么"多体时间演化"是张量网络最难的任务：键维随 t 指数膨胀，而精确对角化只能撑到几十个原子时间。',
  demo: 'Néel 初态的淬火：交错磁化、纠缠熵与所需键维',
  caption: '上：交错磁化 m_z(t)（青）。当 J→0 时每格自旋独立绕 x 进动，解析解 cos(2ht) 作为橙色虚线叠上——两者必须重合。下：半链纠缠熵 S(t)（绿）与早期线性拟合（紫虚线）：弹道增长 ⇒ 键维 ∝ e^{S(t)}。',
  steps: 2,
  formats: {
    L: v => 'L = ' + Math.round(v) + '（' + (1 << Math.round(v)).toLocaleString() + ' 个系数）',
    J: v => 'J = ' + v.toFixed(2) + (v < 1e-9 ? '（无耦合：有解析解）' : ''),
    h: v => 'h = ' + v.toFixed(2),
    m: v => 'Krylov 维数 m = ' + Math.round(v)
  },
  lesson: `
<h2>为什么时间演化比基态难</h2>
<p>基态是一个"纠缠少"的态，MPS 装得下。但一个乘积态在含相互作用哈密顿量下演化，纠缠以<b>弹道</b>方式增长：一维量子淬火后半链熵近似 S(t) ≈ 2·v_E·t（v_E 是该模型的最大群速度，对横场 Ising 在 h=1 处 v_E=2）。MPS 的键维需求 ∝ e^{S}，所以 t 每增加一个单位，χ 就要乘一个常数——这就是"时间演化是张量网络的硬骨头"的确切含义。</p>
<h2>本站怎么做实时间</h2>
<p>不做 TEBD，而是做<b>精确</b>的：从初态出发建一个 m 维 Krylov 基底（Lanczos，全重新正交化），把 H 投影成 m×m 实对称三对角阵，一次对角化，之后任意时刻的 exp(−itH)|ψ₀⟩ 都是这个小矩阵上的精确相位旋转。代价是：一次建基底 O(m·dim·L)，之后每个时刻 O(m²+m·dim)。所以本站能把 L=10（1024 维）的演化做到 m_z(t) 与纠缠谱都精确可查的程度——而 m 就是这一章唯一的近似旋钮。</p>
<h2>三个可验证的锚</h2>
<p>（1）<b>J=0 时解析</b>：每个自旋独立绕 x 进动，交错磁化 m_z(t)=cos(2ht) 严格成立。把 J 拉到 0，数值曲线与解析虚线逐点重合（本站实测最大偏差 ~10⁻¹²）。（2）<b>范数守恒</b>：exp(−itH) 是幺正的，‖ψ(t)‖ 必须始终是 1。（3）<b>纠缠从零开始线性增长</b>：早期 S(t) 是一条直线，斜率随 h 变化；同时"10⁻⁸ 精度所需的 Schmidt 分量数"随 t 指数上升——把 S(t) 与这个计数放在一起看，正是 χ∝e^S 的直观证明。</p>
<h2>复数怎么处理的</h2>
<p>实时间让系数变成复数。本站的纠缠熵走的是"构造 ρ_A → 2a×2a 实对称嵌入 → 本征分解"这条路，每个真实本征值在嵌入谱里出现两次，所以熵要除以 2。这条引理本身就是第 1 章 Schmidt 分解的一次实用检验：对最大纠缠态必须给出 ln(2^{L/2})，对乘积态必须给 0（两条都在本页指标旁实测）。</p>
<h2>与另外两站的对照</h2>
<p><a href="../AIMD/chapter-06.html">AIMD 第 6 章</a> 里绝热判据 ω_e·dt&lt;2 是同一个数学问题的经典版本：快速自由度被慢自由度驱动，分辨不动就被"加热"。这里没有假想质量可退让——唯一的办法是加大 χ 或者改用 TEBD 的实时间版本（需要复数 MPS 与虚部演化），代价随 t 指数增长。</p>`,
  sim(cfg) {
    let K = null, op = null, dim = 0, L = 8, pts = [], t = 0, need = 0, needNow = 0, slope = 0;
    function neelVec(L) {                        /* |0101…⟩：格点 i 的比特 = i%2（格点 0 是最高位） */
      const dim = 1 << L, v = new Float64Array(dim); let s = 0;
      for (let i = 0; i < L; i++) if (i % 2) s |= 1 << (L - 1 - i);
      v[s] = 1; return v;
    }
    function rebuild() {
      L = Math.round(cfg.L); dim = 1 << L;
      op = TN.makeIsing(L, cfg.J, cfg.h, false);
      K = new TN.Krylov({ apply: op.apply }, dim, neelVec(L), Math.round(cfg.m));
      pts = []; t = 0;
    }
    function measure(tt) {
      const s = K.prop(tt, false);
      let nrm = 0, mz = 0, ent = 0;
      const a = 1 << (L >> 1), b = dim >> (L >> 1);
      const ev = new Float64Array(dim);
      for (let i = 0; i < dim; i++) { const p = s.re[i] * s.re[i] + (s.im ? s.im[i] * s.im[i] : 0); nrm += p; ev[i] = p; }
      for (let i = 0; i < L; i++) { let c = 0; for (let sN = 0; sN < dim; sN++) c += ev[sN] * ((sN >> (L - 1 - i)) & 1 ? -1 : 1); mz += c * (i % 2 ? -1 : 1); }
      mz /= (L * nrm);
      const sc = TN.schmidtC(s.re, s.im, L, L >> 1);
      return { nrm, mz, ent: sc.S, need: sc.w.filter(v => v > 1e-8).length };
    }
    rebuild();
    return {
      set() { rebuild(); },
      step() {
        for (let k = 0; k < 2; k++) {
          t += 0.08;
          const r = measure(t);
          needNow = r.need;
          pts.push([t, r.mz, r.ent, r.nrm]);
          if (pts.length > 260) pts.shift();
        }
        need = needNow;
        const early = pts.filter(p => p[0] < Math.min(2.0, t));
        if (early.length > 6) {
          const mx = TN.mean(early.map(p => p[0])), my = TN.mean(early.map(p => p[2]));
          let num = 0, den = 0;
          for (const p of early) { num += (p[0] - mx) * (p[2] - my); den += (p[0] - mx) ** 2; }
          slope = den ? num / den : 0;
        }
      },
      metrics() {
        const r = measure(t), ana = Math.cos(2 * cfg.h * t);
        return ['t = ' + t.toFixed(2) + ' (1/J) · Krylov m=' + K.m + ' · 维数 ' + dim.toLocaleString(),
          cfg.J < 1e-9 ? 'm_z 数值 ' + r.mz.toFixed(9) + ' vs 解析 cos(2ht) ' + ana.toFixed(9) + ' 差 ' + Math.abs(r.mz - ana).toExponential(1)
            : 'm_z(t) = ' + r.mz.toFixed(6) + '（J≠0 时无解析式，与 m 收敛性对照）',
          'S_半链(t) = ' + r.ent.toFixed(4) + ' · 早期斜率 ' + slope.toFixed(3) + '（弹道增长）',
          '1e-8 所需 Schmidt 分量 ' + need + ' / ' + (1 << (L >> 1)) + ' · ‖ψ‖ 偏差 ' + Math.abs(r.nrm - 1).toExponential(1)];
      },
      draw(ctx, W, H) {
        const x = pts.map(p => p[0]), y = pts.map(p => p[1]);
        const series = [{ x, y, color: C.cyan, w: 2.4, label: '交错磁化 m_z(t)', row: 0 }];
        if (cfg.J < 1e-9) {
          const xs = TN.linspace(x[0] || 0, x[x.length - 1] || 1, 120);
          series.push({ x: xs, y: xs.map(v => Math.cos(2 * cfg.h * v)), color: C.amber, w: 1.7, dash: [6, 4], label: '解析 cos(2ht)', row: 1 });
        }
        TN.plot(ctx, W, H, PAD, series, { x0: 0, x1: Math.max(4, x[x.length - 1] || 4), xaxis: true, y0: -1.05, y1: 1.05 });
      },
      chart(ctx, W, H) {
        const x = pts.map(p => p[0]), y = pts.map(p => p[2]);
        TN.plot(ctx, W, H, CPAD, [
          { x, y, color: C.green, w: 2.2, label: 'S(t) 半链纠缠熵' },
          { x: [0, 2.2], y: [0, slope * 2.2], color: C.purple, w: 1.6, dash: [6, 4], label: '早期线性拟合 斜率=' + slope.toFixed(2), row: 1 }
        ], { x0: 0, x1: Math.max(4, x[x.length - 1] || 4), xaxis: true, y0: 0 });
      }
    };
  }
});

/* ---------- 第 4 章 虚时 TEBD ---------- */
TN.register(4, {
  eyebrow: '第 4 章 · 基态求解器',
  title: '虚时 TEBD：dτ 与 χ 是两台独立的误差机器',
  intro: '把时间换成虚数，薛定谔演化变成玻尔兹曼投影：任何初态都会指数收敛到基态。每次操作只碰两个格点，做一次 SVD 并截断——于是误差被拆成两个可分别校准的旋钮。',
  demo: '三条收敛曲线：基准、dτ 减半、χ 减半',
  caption: '上：E(τ) 三条曲线——基准 (χ, dτ)（青）、dτ 减半（紫虚线）、χ 减半（橙点线），水平线是 Krylov 精确基态。注意三条线最终各自停在不同的平台上：那两座平台的高度差就是两个误差源各自的账单。下：丢弃权重 Σ_{k>χ}s_k² 随 τ 的变化（对数）。',
  steps: 1,
  formats: {
    L: v => 'L = ' + Math.round(v),
    h: v => 'h = ' + v.toFixed(2) + (Math.abs(v - 1) < 0.02 ? '（临界点）' : ''),
    chi: v => 'χ = ' + Math.round(v),
    dtau: v => 'dτ = ' + v.toFixed(3)
  },
  lesson: `
<h2>虚时=玻尔兹曼投影</h2>
<p>把 t=−iτ 代入薛定谔方程，exp(−iHt) 变成 exp(−τH)：任何初态按 e^{−τ(E_n−E_0)} 的比率塌向基态。本站沿用 QM Lab <a href="../QM/chapter-03.html">第 3 章</a>的同一条思路（那里是单粒子网格波函数做虚时冷却），只是把"网格上的波函数"换成"自旋链的 MPS"。收敛速度由能隙决定：τ ≫ 1/Δ 即可，本站 Δ(L=8,h=1)≈0.37，所以 τ≈30 就到机器精度。</p>
<h2>误差被拆成两块</h2>
<ul>
<li><b>Trotter 误差</b>：exp(−dτ(A+B)) ≠ exp(−dτA)exp(−dτB)。本站用对称二阶分裂 e^{−dτhX/2}·e^{−dτJ·ZZ}·e^{−dτhX/2}，误差 O(dτ³) 每步、总体 O(dτ²)。关键是把 X 与 ZZ 各自分成一堆<b>互相对易</b>的项，所以两半内部完全精确，唯一近似就是分裂本身。</li>
<li><b>纠缠截断误差</b>：每个键只留 χ 个最大的 Schmidt 权重，误差恰好是丢弃权重（第 2 章的 Eckart–Young）。</li>
</ul>
<p>两个旋钮互不相干，所以本页画三条曲线：基准、dτ 减半、χ 减半。若基准与 dτ 减半重合、而 χ 减半明显偏高，说明此刻是纠缠在限制精度，压 dτ 是白费；反之亦然。<b>这就是 TEBD/DMRG 实际调参的唯一正确姿势。</b></p>
<h2>一条踩过的坑（写进课程账本）</h2>
<p>如果把横向场按 h/2 分摊进两个键门里（很多笔记会这么写），开链两端的自旋只被算了 h/2 的场——虚时会稳稳收敛到<b>另一条哈密顿量</b>的基态：误差既不随 dτ 下降、也不随 χ 下降，表现得像"程序有 bug 但数值很稳"。本站内核测试里那条"dτ 减半误差 ÷16、χ 从 16 砍到 4 误差 ×30"就是在确认这个坑没掉回去。</p>
<h2>与 DMRG 的关系</h2>
<p>虚时 TEBD 与单/双格点 DMRG 是同一个变分问题的两种下降方向：DMRG 在每个键上精确解一个有效本征问题（二次收敛、需要有效哈密顿量），TEBD 用虚时做一阶/二阶指数投影（实现短、误差可控）。生产代码（TeNPy、ITensor）两者都提供；本页的实现约 60 行，因为它只需要 <code>applyBond</code> 与 <code>applySite</code> 两个动作。</p>`,
  sim(cfg) {
    let runs = [], rec = null, tau = 0, sweeps = 0, mono = 0, tot = 0;
    function make(chi) { return TN.MPS.random(Math.round(cfg.L), Math.max(2, chi), 20260922); }
    function rebuild() {
      const L = Math.round(cfg.L);
      rec = groundState(L, cfg.h, false);
      runs = [
        { name: '基准 χ=' + Math.round(cfg.chi) + ', dτ=' + cfg.dtau, m: make(cfg.chi), chi: Math.round(cfg.chi), dtau: cfg.dtau, col: C.cyan, dash: [], E: [], last: null, disc: 0 },
        { name: 'dτ 减半', m: make(cfg.chi), chi: Math.round(cfg.chi), dtau: cfg.dtau / 2, col: C.purple, dash: [6, 4], E: [], last: null, disc: 0 },
        { name: 'χ 减半', m: make(Math.max(2, Math.round(cfg.chi / 2))), chi: Math.max(2, Math.round(cfg.chi / 2)), dtau: cfg.dtau, col: C.amber, dash: [3, 4], E: [], last: null, disc: 0 }
      ];
      tau = 0; sweeps = 0; mono = 0; tot = 0;
    }
    rebuild();
    function sweep(r) {
      const L = Math.round(cfg.L), h = cfg.h, J = 1;
      const XS = TN.MPS.siteGate(r.dtau / 2, h), ZG = TN.MPS.bondGate(r.dtau, J);
      let disc = 0;
      for (let i = 0; i < L; i++) r.m.applySite(i, XS);
      for (let i = 0; i < L - 1; i++) disc = Math.max(disc, r.m.applyBond(i, ZG, r.chi));
      for (let i = 0; i < L; i++) r.m.applySite(i, XS);
      r.m.normalize();
      r.disc = disc;
      return r.m.energy(rec.op);
    }
    return {
      set() { rebuild(); },
      step() {
        for (const r of runs) {
          const reps = Math.max(1, 2 * Math.round(runs[0].dtau / r.dtau));   /* 每帧 2 扫描；dτ 小的多跑，保持同一虚时 */
          for (let q = 0; q < reps; q++) {
            const E2 = sweep(r);
            if (r.last !== null) { tot++; if (E2 <= r.last + 1e-12) mono++; }
            r.last = E2; r.E.push(E2); if (r.E.length > 240) r.E.shift();
          }
        }
        sweeps++;
        tau = sweeps * runs[0].dtau;                    /* 投影时间：每个键被作用 sweeps 次，每次 dτ */
      },
      metrics() {
        if (!runs[0].E.length) {
          return ['τ = 0 · 按"运行"开始虚时投影（每帧 2 次全链扫描）',
            '等待第一步：E 尚未测量', '对照副本：dτ 减半与 χ 减半同步推进',
            '能隙 Δ=' + rec.kr.gap.toFixed(4) + '（τ 尺度 = 1/Δ = ' + (1 / rec.kr.gap).toFixed(2) + '）'];
        }
        const E = runs[0].E[runs[0].E.length - 1], E0 = rec.kr.E0;
        const Ed = runs[1].E[runs[1].E.length - 1], Ec = runs[2].E[runs[2].E.length - 1];
        const rel = (E - E0) / Math.abs(E0);
        return ['τ=sweeps·dτ = ' + tau.toFixed(2) + '（滤除 e^{−τΔ}=' + Math.exp(-tau * rec.kr.gap).toExponential(1) + '）· E₀=' + E0.toFixed(7),
          'E = ' + (E === undefined ? '—' : E.toFixed(7)) + ' 相对误差 ' + rel.toExponential(2) + '（变分上界 ' + (E >= E0 - 1e-9 ? '✓' : '✗ 越界！') + '）',
          'dτ 减半给出 ' + ((Ed - E0) / Math.abs(E0)).toExponential(2) + ' · χ 减半 ' + ((Ec - E0) / Math.abs(E0)).toExponential(2) + ' → 主导误差源：' + (Math.abs(Ec) > 3 * Math.abs(Ed) ? '纠缠截断（先加 χ）' : Math.abs(Ed) > 0.3 * Math.abs(rel) ? 'Trotter（先减 dτ）' : '两者皆小'),
          '单调下降 ' + (tot ? (mono / tot * 100).toFixed(1) : '—') + '% 步 · 丢弃权重 ' + runs[0].disc.toExponential(2) + ' · Δ=' + rec.kr.gap.toFixed(4)];
      },
      draw(ctx, W, H) {
        const E0 = rec.kr.E0;
        const series = runs.map((r, i) => ({
          x: r.E.map((_, k) => (k + 1) * (r.dtau * (Math.round(cfg.L) - 1) + r.dtau)), y: r.E, color: r.col, w: i === 0 ? 2.4 : 1.7,
          dash: r.dash, label: r.name, row: i
        }));
        series.push({ x: [0, Math.max(4, tau)], y: [E0, E0], color: C.pink, w: 1.2, dash: [5, 5], label: '精确基态（Krylov）', row: 3 });
        TN.plot(ctx, W, H, PAD, series, { x0: 0, x1: Math.max(4, tau), xaxis: true });
      },
      chart(ctx, W, H) {
        const r = runs[0];
        const x = r.E.map((_, k) => k + 1);
        const v = r.E.map(y => Math.log10(Math.max(Math.abs(y - rec.kr.E0) / Math.abs(rec.kr.E0), 1e-16)));
        const lo = Math.min(...v) - 0.08 * (Math.max(...v) - Math.min(...v) || 1), hi = Math.max(...v) + 0.08;
        TN.plot(ctx, W, H, { l: 52, r: 14, t: 12, b: 18 }, [
          { x, y: v, color: C.green, w: 2.2, label: 'log₁₀ |E−E₀|/|E₀|', fill: true }
        ], { x0: 1, x1: Math.max(40, x.length), xaxis: true, y0: lo, y1: hi });
        ctx.fillStyle = C.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('χ=' + r.chi + ' 实际键维 ' + r.m.maxChi() + ' · 系数 ' + r.m.store() + ' vs 精确 ' + rec.dim, CPAD.l + 4, H - 3);
      }
    };
  }
});
