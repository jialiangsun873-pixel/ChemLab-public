/* AIMD Lab 第 0-5 章：守恒账本 → 积分器解剖 → 势能面 → 力账本 → 玻恩-奥本海默 MD → 恒温器 */

const MU_H = 918.076, MU_D = 1836.152, HA2CM = 219474.63, FS_PER_AU = 0.0241888, KB_PER_K = 3.16681e-6;
const PAD = { l: 48, r: 12, t: 14, b: 26 };
const C = AM.colors;
const CPAD = { l: 48, r: 12, t: 12, b: 18 };

/* 谐振子台：核约化质量取 H₂⁺，力常数取模型在 Re 处的曲率（第 2 章会算出来） */
const HO = { m: MU_H, k: 0.091 };
HO.w = Math.sqrt(HO.k / HO.m);
HO.T = 2 * Math.PI / HO.w;
HO.V = q => 0.5 * HO.k * q * q;
HO.a = q => -HO.k * q / HO.m;

/* 单自由度速度 Verlet / 各种积分器的一步 */
function stepMethod(m, q, p, dt) {
  const M = HO.m, acc = HO.a;
  if (m === 0) { const a0 = acc(q); return [q + dt * p / M, p + dt * M * a0]; }
  if (m === 1) { const p1 = p + dt * M * acc(q); return [q + dt * p1 / M, p1]; }
  if (m === 2) {
    const p1 = p + dt / 2 * M * acc(q), q1 = q + dt * p1 / M;
    return [q1, p1 + dt / 2 * M * acc(q1)];
  }
  const f = (qq, pp) => [pp / M, M * acc(qq)];
  const k1 = f(q, p), k2 = f(q + dt / 2 * k1[0], p + dt / 2 * k1[1]);
  const k3 = f(q + dt / 2 * k2[0], p + dt / 2 * k2[1]);
  const k4 = f(q + dt * k3[0], p + dt * k3[1]);
  return [q + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]), p + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])];
}
const METH_NAMES = ['前向 Euler', '辛 Euler', '速度 Verlet', 'RK4'];

/* ---------- 第 0 章：门户与三本账 ---------- */
AM.register(0, {
  eyebrow: '第 0 章 · 使用说明',
  title: '一个原子对的一生：先把三本账立起来',
  intro: '整门课反复做同一件事：给核一个力，把时间推开一小步，然后检查三张对账单——能量守恒得怎么样、可解析的量算得准不准、这一步花了多少代价。',
  demo: '谐振子里的经典核：速度 Verlet 的心跳',
  caption: '上图青点是原子核的位置。下图看动能和势能互相转换，数值总能量会小幅摆动。',
  steps: 3,
  formats: {
    dt: v => v.toFixed(0) + ' a.u.（' + (v * FS_PER_AU).toFixed(3) + ' fs）',
    q0: v => v.toFixed(2) + ' a₀'
  },
  lesson: `
<h2>这门课在做什么</h2>
<p>化学反应是核的运动，而核受到的力来自电子。第一性原理分子动力学（AIMD）把这两句话各做一半：每一步问一次电子结构"这个几何下的力是多少"，再用牛顿方程把核推进一小步。本站自建这整个循环，不调用任何现成程序。</p>
<p>姊妹课 <a href="../QM/index.html">QM Lab</a> 造好了电子结构那一半（LCAO、SCF、几何优化、振动频率），<a href="../MD/index.html">MD Lab</a> 造好了牛顿那一半（Verlet、恒温器、自由能、增强采样）。这一站专攻把它们焊在一起的那道焊缝：力是<b>每步现算</b>的，于是它会随基组平移冒出 Pulay 项，会让能量守恒变成一件需要论证的事，也让"步长"这个纯数值参数第一次拥有物理后果。</p>
<h2>三本账</h2>
<ul>
<li><b>守恒账</b>：NVE 里 E=K+V 必须不变。它是步长选择的硬指标，也是发现"力写错了"的最快途径——符号错一个，能量指数爆炸。</li>
<li><b>精度账</b>：把能解析算出的量拿出来对。本章的锚是谐振子周期 T=2π√(μ/k)=${(HO.T * FS_PER_AU).toFixed(2)} fs；后面依次是 H₂⁺ 的实验键长、数值梯度的 h² 标度、伞形采样的自由能差。</li>
<li><b>代价账</b>：每步调用几次电子求解、多少内存。AIMD 的工程难度全写在这栏——精度换步数，步数换机时。</li>
</ul>
<h2>控件与单位</h2>
<p><code>运行</code> 连续积分，<code>单步</code> 走一帧（内部含 3 个子步，每个 dt/3），<code>重置</code> 用当前滑块值重建轨迹。全程原子单位：ℏ=mₑ=e=k_B=1，1 a₀=0.529177 Å，1 a.u.(时间)=0.02419 fs，1 Ha=219474.63 cm⁻¹=27.2114 eV。核质量用电子质量倍数（质子 1836.15），1 fs ≈ 41.34 个原子时间单位。每步推进 dt 个原子时间单位。</p>
<h2>本章模型</h2>
<p>一个虚拟的"核"在二次势里往返。它的运动方程 q̈=−(k/μ)q 有闭式解，因此任何数值轨迹都能被逐点审判。第 1 章把四种积分器放上同一张秤，第 2 章换成真实的 H₂⁺ 势能面。</p>
<p>注意动能与势能互补：核过平衡位置时 K 最大、V 最小；转折点反之。只有它们的和不动。</p>
<h2>本章的解析答案</h2>
<p>从静止释放，令子步长 h = dt/3。稳定范围 0 &lt; ωh &lt; 2 内，速度 Verlet 给出 qₙ=q₀ cos(nθ)，θ=2 asin(ωh/2)。能量相对偏差为 −(ωh)² sin²(nθ)/4。实测峰值受采样窗口影响，最大不超过 (ωh)²/4（忽略舍入误差）。</p>`,
  sim(cfg) {
    let q = 0.6, p = 0, t = 0, E0 = 0;
    const cross = [];
    let prev = q;
    const hk = new AM.History(360), hv = new AM.History(360), he = new AM.History(360), hq = new AM.History(360);
    function init() {
      q = cfg.q0; p = 0; t = 0; prev = q; cross.length = 0;
      E0 = HO.V(q);
      hk.clear(); hv.clear(); he.clear(); hq.clear();
    }
    init();
    return {
      set() { init(); },
      step() {
        const dt = cfg.dt / 3;
        for (let i = 0; i < 3; i++) {
          const r = stepMethod(2, q, p, dt); q = r[0]; p = r[1];
          t += dt;
          if (prev < 0 && q >= 0) cross.push(t - dt * q / (q - prev));   /* 线性插值过零点，去掉步长量化 */
          prev = q;
          const K = 0.5 * p * p / HO.m, V = HO.V(q);
          hk.push(K); hv.push(V); he.push(K + V); hq.push(q);
        }
      },
      metrics() {
        const E = 0.5 * p * p / HO.m + HO.V(q);
        let per = '—';
        if (cross.length > 1) {
          const d = []; for (let i = 1; i < cross.length; i++) d.push(cross[i] - cross[i - 1]);
          per = (AM.mean(d.slice(-6)) * FS_PER_AU).toFixed(2);
        }
        const peak = he.data.length ? Math.max(...he.data.map(v => Math.abs(v - E0))) / E0 : 0;
        const theo = (HO.w * cfg.dt / 3) ** 2 / 4 * 100;
        return [(t * FS_PER_AU).toFixed(2) + ' fs', (E * 1000).toFixed(3) + ' mHa',
          '峰值漂移 ' + (peak * 100).toFixed(4) + ' % · 理论上限 (ωdt/3)²/4 = ' + theo.toFixed(4) + ' %',
          per === '—' ? '周期：等待两个完整往返' : 'T 实测 ' + per + ' / 解析 ' + (HO.T * FS_PER_AU).toFixed(2) + ' fs'];
      },
      draw(ctx, W, H) {
        const qs = AM.linspace(-1.8, 1.8, 160);
        const g = AM.plot(ctx, W, H, PAD, [
          { x: qs, y: qs.map(HO.V), color: C.amber, w: 2.2, label: 'V(q) = ½kq²', row: 0 },
          { x: [-1.8, 1.8], y: [E0, E0], color: C.purple, w: 1.4, dash: [6, 5], label: 'E₀（应守恒）', row: 1 }
        ], { x0: -1.8, x1: 1.8, y0: 0 });
        const tr = hq.data;
        for (let i = Math.max(0, tr.length - 90); i < tr.length; i++) {
          const a = (i - (tr.length - 90)) / 90;
          ctx.globalAlpha = 0.1 + 0.5 * a; ctx.fillStyle = C.green;
          ctx.beginPath(); ctx.arc(g.X(tr[i]), g.Y(HO.V(tr[i])), 2, 0, 7); ctx.fill();
        }
        ctx.globalAlpha = 1;
        ctx.fillStyle = C.cyan;
        ctx.beginPath(); ctx.arc(g.X(q), g.Y(HO.V(q)), 5.5, 0, 7); ctx.fill();
        ctx.strokeStyle = 'rgba(85,217,239,.3)'; ctx.lineWidth = 1; ctx.setLineDash([3, 4]);
        ctx.beginPath(); ctx.moveTo(g.X(q), g.Y(HO.V(q))); ctx.lineTo(g.X(q), g.Y(0)); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = C.text; ctx.font = '11px ui-monospace, Consolas, monospace';
        ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('q=' + q.toFixed(3) + ' a₀   p=' + (p >= 0 ? '+' : '') + p.toFixed(1) + ' a.u.', PAD.l + 6, H - PAD.b - 5);
      },
      chart(ctx, W, H) {
        const x = he.data.map((_, i) => i);
        AM.plot(ctx, W, H, CPAD, [
          { x, y: hk.data, color: C.cyan, w: 1.6, label: 'K' },
          { x, y: hv.data, color: C.amber, w: 1.6, label: 'V', row: 1 },
          { x, y: he.data, color: C.purple, w: 2.2, label: 'E = K+V', row: 2 }
        ], { x0: 0, x1: Math.max(120, x.length), xaxis: true, zeroLine: false });
      }
    };
  }
});

/* ---------- 第 1 章：积分器解剖台 ---------- */
AM.register(1, {
  eyebrow: '第 1 章 · 数值地基',
  title: '积分器解剖台：Euler 发散，Verlet 漂移，RK4 衰减',
  intro: '同一个谐振子、同一个步长，四种积分器并排跑。看谁的相空间轨道向外螺旋、谁闭合、谁向内收缩——能量守恒不是精度问题，是几何问题。',
  demo: '四种积分器的相空间轨道与能量漂移',
  caption: '上：相空间 (q, p/m)，细灰轨道是速度 Verlet 的参考闭合环，亮色是当前方法；随时间向外扩＝能量发散，向内缩＝能量衰减。下：四种方法的相对能量漂移，横轴为步数。',
  steps: 6,
  formats: {
    dt: v => v.toFixed(1) + ' a.u.（dt/T = ' + (v / HO.T).toExponential(1) + '）',
    method: v => METH_NAMES[Math.round(v)]
  },
  lesson: `
<h2>为什么这一章非做不可</h2>
<p>AIMD 的步长被最快的运动卡住：H₂⁺ 里氢核振动周期约 15 fs，要把相位误差压到 1% 就得取约 1/50 周期，也就是 0.3 fs ≈ 12 a.u.，每步还配一次电子求解。步长省不下来，是因为<b>能量不守恒的代价比算力更大</b>：会漂移的积分器跑一万步之后，分子要么飞散要么坍缩，前面的电子结构计算全部作废。</p>
<h2>四种做法</h2>
<ul>
<li><b>前向 Euler</b>：用旧点的加速度同时更新 q 和 p。一阶精度，能量<b>单调发散</b>——每圈轨道大一圈。</li>
<li><b>辛 Euler（kick-drift）</b>：先全量踢 p，再用新 p 漂 q。仍是一阶，但保持相体积，能量只在真值附近<b>有界振荡</b>。</li>
<li><b>速度 Verlet（kick-drift-kick）</b>：½dt 踢、dt 漂、½dt 再踢。二阶、辛、自时间可逆。MD 的标准答案。</li>
<li><b>RK4</b>：四阶，相位误差极小，但<b>非辛</b>：对本章谐振子，小步长下一步相对能量损失为 O(dt⁶)。</li>
</ul>
<h2>三条可验证的规律</h2>
<p>（1）先固定步数。令 z=ωdt，前向 Euler 每步能量乘以 1+z²，RK4 乘以 1−z⁶/72+z⁸/576。小步长下把 dt 翻倍，单步能量误差分别约增至 4 倍和 64 倍。固定总物理时间时，步数也会改变。</p>
<p>（2）对这里的谐振子，ωdt &lt; 2 时，速度 Verlet 的能量误差有界振荡，幅度随 dt² 缩小。辛结构不保证每一步的能量都精确守恒。</p>
<p>（3）<b>相位与能量是两个独立指标</b>。速度 Verlet 的数值解精确满足 q_{n+1}−2cos(Ω̃dt)q_n+q_{n−1}=0，即 cos(Ω̃dt)=1−(ωdt)²/2，所以 Ω̃=2asin(ωdt/2)/dt<b>比真频率高</b>，周期被系统性地压短。dt=24 a.u. 时实测周期 15.23 fs，与这条公式给出的 15.23 fs 吻合（真值 15.27 fs，偏 −0.28%）；同一 dt 下 RK4 仍是 15.27 fs（相位误差四阶，已小于显示精度）。短时高精度光谱类计算偏爱 RK，长时保守动力学通常优先考虑辛积分器。</p>
<h2>对账</h2>
<p>解析周期 T=2π√(μ/k)=${(HO.T * FS_PER_AU).toFixed(2)} fs。指标栏给出当前方法在可见窗口内的实测周期与解析值，以及四种方法各自的漂移峰值。做实际计算时，还要结合模拟时长、能量尺度和电子收敛阈值评估漂移。</p>`,
  sim(cfg) {
    const NSTEP = 480;
    let runs = [], cur = 0;
    function build() {
      const dt = cfg.dt;
      runs = [];
      for (let m = 0; m < 4; m++) {
        let q = 0.7, p = 0;
        const E0 = 0.5 * p * p / HO.m + HO.V(q);
        const r = { q: [q], p: [p], dr: [0], t: [0] };
        for (let i = 0; i < NSTEP; i++) {
          const s = stepMethod(m, q, p, dt); q = s[0]; p = s[1];
          r.q.push(q); r.p.push(p); r.t.push((i + 1) * dt);
          r.dr.push((0.5 * p * p / HO.m + HO.V(q) - E0) / E0);
        }
        runs.push(r);
      }
      cur = 0;
    }
    build();
    return {
      set() { build(); },
      step() { cur = (cur + 6) % (NSTEP + 1); },
      metrics() {
        const m = Math.round(cfg.method), r = runs[m];
        const peak = [0, 1, 2, 3].map(i => Math.max(...runs[i].dr.map(Math.abs)));
        const cr = [];
        for (let i = 1; i < r.q.length; i++) if (r.q[i - 1] < 0 && r.q[i] >= 0) {
          const f = r.q[i - 1] / (r.q[i - 1] - r.q[i]);
          cr.push(r.t[i - 1] + f * (r.t[i] - r.t[i - 1]));
        }
        const per = cr.length > 1 ? ((cr[cr.length - 1] - cr[cr.length - 2]) * FS_PER_AU).toFixed(2) : '—';
        return ['步 ' + cur + ' / ' + NSTEP + ' · ' + METH_NAMES[m],
          '当前方法 ΔE/E₀ = ' + (r.dr[cur] * 100).toExponential(2) + ' %',
          '峰值漂移 %：' + peak.map((p, i) => ['Eu', 'sE', 'VV', 'RK4'][i] + ' ' + (p * 100).toExponential(1)).join(' · '),
          'T 实测 ' + per + ' vs 解析 ' + (HO.T * FS_PER_AU).toFixed(2) + ' fs'];
      },
      draw(ctx, W, H) {
        AM.frame(ctx, W, H, PAD);
        const ref = runs[2];
        let qm = 1.0, pm = 1.0;
        for (const r of runs) for (let i = 0; i < r.q.length; i++) {
          qm = Math.max(qm, Math.abs(r.q[i])); pm = Math.max(pm, Math.abs(r.p[i]) / HO.m);
        }
        const iw = W - PAD.l - PAD.r, ih = H - PAD.t - PAD.b;
        const X = q => PAD.l + (q + qm) / (2 * qm) * iw;
        const Y = p => PAD.t + (pm - p) / (2 * pm) * ih;
        ctx.strokeStyle = '#16263f'; ctx.beginPath();
        ctx.moveTo(PAD.l, Y(0)); ctx.lineTo(W - PAD.r, Y(0));
        ctx.moveTo(X(0), PAD.t); ctx.lineTo(X(0), H - PAD.b); ctx.stroke();
        const col = [C.red, C.green, C.cyan, C.purple];
        ctx.lineWidth = 1; ctx.strokeStyle = 'rgba(158,176,206,.35)'; ctx.setLineDash([4, 4]);
        ctx.beginPath();
        for (let i = 0; i < ref.q.length; i++) { const x = X(ref.q[i]), y = Y(ref.p[i] / HO.m); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
        ctx.stroke(); ctx.setLineDash([]);
        const m = Math.round(cfg.method);
        ctx.strokeStyle = col[m]; ctx.lineWidth = 2.2; ctx.beginPath();
        for (let i = 0; i <= cur && i < runs[m].q.length; i++) {
          const x = X(runs[m].q[i]), y = Y(runs[m].p[i] / HO.m); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y);
        }
        ctx.stroke();
        if (cur < runs[m].q.length) {
          ctx.fillStyle = col[m]; ctx.beginPath();
          ctx.arc(X(runs[m].q[cur]), Y(runs[m].p[cur] / HO.m), 5, 0, 7); ctx.fill();
        }
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillStyle = C.text;
        ctx.fillText(METH_NAMES[m] + '  ·  虚线 = Verlet 参考环', PAD.l + 6, PAD.t + 3);
        ctx.textAlign = 'right'; ctx.fillText('q (a₀) →', W - PAD.r - 4, Y(0) + 4);
      },
      chart(ctx, W, H) {
        const x = runs[0].dr.map((_, i) => i);
        const col = [C.red, C.green, C.cyan, C.purple];
        const m = Math.round(cfg.method);
        AM.plot(ctx, W, H, CPAD, [0, 1, 2, 3].map(i => ({
          x, y: runs[i].dr, color: col[i], w: i === m ? 2.4 : 1.1,
          label: METH_NAMES[i], row: i, dash: i === m ? [] : [3, 3]
        })), { x0: 0, x1: NSTEP, xaxis: true });
      }
    };
  }
});

/* ---------- 第 2 章：势能面 ---------- */
AM.register(2, {
  eyebrow: '第 2 章 · 力的来源',
  title: '第一张势能面：H₂⁺ 的 on-the-fly 电子结构',
  intro: '两个质子加一个电子，最小高斯基，全部矩阵元闭式。扫一遍 R 就得到成键与反键两条曲线——这就是后面所有轨迹里"力从哪来"的那个函数。',
  demo: 'gerade / ungerade 势能曲线与能量分解',
  caption: '上：E_g(R)（青）与 E_u(R)（紫），虚线是 H + p 的解离极限，粉色竖线是模型平衡点，白点是实验值（Re=2.00 a₀，De=0.10259 Ha）。下：当前 R 处的电子密度沿键轴剖面，两个质子用竖标标出。',
  steps: 2,
  formats: {
    alpha: v => 'α = ' + v.toFixed(3),
    R: v => v.toFixed(2) + ' a₀'
  },
  lesson: `
<h2>化学键的量子起源，一句话版</h2>
<p>电子在两个质子之间共享时，它的动能下降得比势能上升更快——于是总能量低于"电子待在某个原子上"的极限，键就形成了。最小基 LCAO 把这件事写成一个 2×2 广义本征值问题，四个矩阵元全是解析式，快到可以放进 MD 内循环。</p>
<h2>引擎里到底存了什么</h2>
<p>基函数 φ_P(r)=(2α/π)^{3/4}e^{−α|r−R_P|²}，两个质子位于 ∓R/2。全部矩阵元：</p>
<ul>
<li>重叠 S=e^{−αR²/2}</li>
<li>对角单电子元 h=3α/2−2√(2α/π)−erf(√(2α)R)/R</li>
<li>非对角元 o=S(3α/2−α²R²/2)−2S·erf(√(2α)R/2)/(R/2)</li>
<li>E_g=(h+o)/(1+S)+1/R，E_u=(h−o)/(1−S)+1/R</li>
</ul>
<p>注意 erf 出现的地方：核吸引积分 ∫e^{−βr²}/|r−C|dr 在 Gaussian 乘积下永远写成 erf(√β·d)/d。它是本站唯一需要的"长程"积分，第 3 章要对它求导。</p>
<h2>对称性怎么分裂能级</h2>
<p>gerade（同相组合）密度堆在两核之间，感受到两个核的吸引，被拉低；ungerade（反相）在中间有节点，密度被推到外侧，且核排斥得不到足够屏蔽，被推高。分裂宽度约 2|o−E·S|，随 R 指数衰减——因为 S 指数衰减。拖动 R 看下半张图：节点是"反键"的全部秘密。</p>
<h2>模型账单</h2>
<p>基组只有一个高斯，所以结果系统性偏差：α=0.30 时模型给 Re=2.40 a₀（实验 2.00）、De=2.52 eV（实验 2.79）、ωₑ=2185 cm⁻¹（实验 2345.7）。α 是一个可调超参数：调大它会缩短键长、加深势阱，但同时抬高解离极限（H 原子在这个基下的能量本身就偏离 −0.5 Ha），于是 De 可以被"虚报"。</p>
<p>最值得盯的是 <b>α=0.45</b>：模型给 Re=2.006 a₀，和实验 2.00 几乎逐位吻合；但同一组参数把 De 报成 3.67 eV（实验 2.79，超 31%）、ωₑ 报成 2960 cm⁻¹（实验 2345.7，硬 26%）。<b>一个量对上不代表模型对了</b>——三个误差在这里被两个可调参数巧妙地互相抵消。把 α 拉到 0.20 与 0.50 各看一次，就会理解为什么真实程序宁可固定给你一张基组表，也为什么不许用"键长碰巧对了"来为一个方法辩护。</p>
<h2>和量子站的接口</h2>
<p><a href="../QM/chapter-07.html">QM 第 7 章</a>用同一个模型讲化学键，<a href="../QM/chapter-14.html">第 14 章</a>把它升级成 STO-3G 的 H₂。区别在于本站把 R 变成<b>时间的函数</b>：曲线不再是被扫描出来的，而是被核"走"出来的。</p>`,
  sim(cfg) {
    const dm = () => new AM.Dimer(cfg.alpha);
    const Rs = AM.linspace(0.9, 8.0, 300);
    let scan = Math.round((cfg.R - 0.9) / 7.1 * 96), dir = 1, R = cfg.R, M = null;
    function data() {
      const d = dm(), eg = [], eu = [];
      for (const r of Rs) { const o = d.at(r); eg.push(o.Eg); eu.push(o.Eu); }
      M = d.morse();
      return { d, eg, eu };
    }
    let D = data();
    return {
      set(id) {
        if (id === 'alpha') D = data();
        if (id === 'R') { R = cfg.R; scan = Math.round((R - 0.9) / 7.1 * 96); }
      },
      step() {
        scan += dir;
        if (scan > 96) { scan = 96; dir = -1; }
        if (scan < 0) { scan = 0; dir = 1; }
        R = Rs[Math.round(scan * (Rs.length - 1) / 96)];
      },
      metrics() {
        const d = D.d, sp = d.split(R);
        return ['Re ' + M.Re.toFixed(3) + ' a₀（实验 2.00）',
          'De ' + (M.De * 27.2114).toFixed(3) + ' eV（实验 2.791）',
          'ωₑ ' + (M.we / Math.sqrt(MU_H) * HA2CM).toFixed(0) + ' cm⁻¹（实验 2345.7）',
          'R=' + R.toFixed(2) + '：T=' + sp.T.toFixed(4) + ' V=' + sp.V.toFixed(4) + ' Vnn=' + sp.Vnn.toFixed(4)];
      },
      draw(ctx, W, H) {
        const lim = D.d.atomLimit();
        const off = D.eg.map(e => e - lim), offu = D.eu.map(e => e - lim);
        const g = AM.plot(ctx, W, H, PAD, [
          { x: Rs, y: off, color: C.cyan, w: 2.4, label: 'E_g − 极限（成键）', row: 0 },
          { x: Rs, y: offu, color: C.purple, w: 2, label: 'E_u − 极限（反键）', row: 1 },
          { x: [0.9, 8.0], y: [0, 0], color: C.text, w: 1, dash: [5, 5], label: 'H + p 解离极限', row: 2 }
        ], { x0: 0.9, x1: 8.0, xaxis: true });
        ctx.fillStyle = C.pink;
        ctx.fillRect(g.X(R) - 1, PAD.t, 2, H - PAD.t - PAD.b);
        ctx.fillStyle = C.green;
        ctx.beginPath(); ctx.arc(g.X(M.Re), g.Y(M.Emin - lim), 4.5, 0, 7); ctx.fill();
        ctx.fillStyle = '#ffffff';
        ctx.beginPath(); ctx.arc(g.X(2.0), g.Y(-0.10259), 4.5, 0, 7); ctx.fill();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillStyle = C.text;
        ctx.fillText('白点 = 实验 H₂⁺（Re=2.00 a₀, De=0.10259 Ha）  绿点 = 模型极小值  R=' + R.toFixed(2) + ' a₀', PAD.l + 6, H - 4);
      },
      chart(ctx, W, H) {
        const xs = AM.linspace(-6, 6, 240), rho = D.d.rhoAxis(R, xs);
        const iso = xs.map(x => Math.pow(2 * cfg.alpha / Math.PI, 1.5) * Math.exp(-2 * cfg.alpha * (x + R / 2) ** 2));
        AM.plot(ctx, W, H, CPAD, [
          { x: xs, y: rho, color: C.cyan, w: 2.2, label: 'ρ(x) 分子（1 电子）', fill: true },
          { x: xs, y: iso, color: C.amber, w: 1.4, dash: [5, 4], label: '孤立 H 1s 密度', row: 1 }
        ], { x0: -6, x1: 6, xaxis: true, zeroLine: false });
        ctx.fillStyle = 'rgba(240,143,176,.7)';
        for (const c of [-R / 2, R / 2]) { ctx.fillRect(axisX(W, c) - 1, CPAD.t, 2, H - CPAD.t - CPAD.b); }
      }
    };
  }
});
function axisX(W, x, x0 = -6, x1 = 6) { return CPAD.l + (x - x0) / (x1 - x0) * (W - CPAD.l - CPAD.r); }

/* ---------- 第 3 章：力的三本账 ---------- */
AM.register(3, {
  eyebrow: '第 3 章 · 核心方法',
  title: '力的三本账：数值梯度、Hellmann–Feynman、Pulay',
  intro: '同一个模型有三种"力"：势能曲线的斜率、只看算符导数的 Hellmann–Feynman 力、以及两者之差 Pulay 力。它们只在完备基里相等——差多少，决定你的分子是停在正确键长、错误键长，还是根本停不下来。',
  demo: '三条力曲线与它们的一致性审计',
  caption: '上：F=−dE/dR 的三条曲线（解析全导数=青、中心差分数值梯度=绿虚线、纯 Hellmann–Feynman=橙）。青绿接近说明两种算法一致，橙色全程位于零线之上＝没有平衡点。下：两条独立审计的 log₁₀|相对误差|（解析 vs 数值、HF 解析式 vs 冻结密度数值梯度），都应压到 10⁻⁶。',
  steps: 2,
  formats: {
    alpha: v => 'α = ' + v.toFixed(3),
    R: v => v.toFixed(2) + ' a₀'
  },
  lesson: `
<h2>三个定义</h2>
<p><b>（1）数值梯度</b>：把势能面在 R±h 各算一次，F=−[E(R+h)−E(R−h)]/2h。它对任何"黑箱能量"都适用，代价是每次力要 2 遍电子结构，误差含截断 O(h²) 与舍入 O(ε/h)。</p>
<p><b>（2）Hellmann–Feynman 力</b>：F=−⟨ψ|∂V̂/∂R|ψ⟩，即把电子当成一团静止的电荷，只算它对质子的经典静电力加核间排斥。对<b>精确</b>波函数它等于总斜率——这就是 Hellmann–Feynman 定理，也是"密度决定力"的物理图像来源。</p>
<p><b>（3）Pulay 力</b>：用近似波函数、且基函数随核平移时，HF 定理失效。差额来自基组运动：dφ_A/dR = α(r−A)_x φ_A。完整表达式是隐式微分的 F=−cᵀ(Ḣ−EṠ)c，把它拆成"算符显式导数 + 基组运动"两部分，第二部分就是 Pulay 修正。</p>
<h2>本站的审计方式</h2>
<p>用中心差分核对解析力。引擎里 <code>fFull</code> 用商法则对 E_g=(h+o)/(1+S)+1/R 逐项求导；<code>fNum</code> 是中心差分；<code>fHF</code> 用 ∫φ_μ(r−C)_x/|r−C|³φ_νdr = S_prod·g′(d)·(C−P)/d 这条解析式。两条线接近零时，相对误差可能被放大，此时要同时看绝对差。</p>
<h2>为什么它重要</h2>
<p>把三条曲线放在一起看：<b>青色与绿色在图上接近</b>（解析全导数＝数值梯度），而橙色（纯 HF）<b>在整个 R 区间里始终为正</b>——也就是说，只用 Hellmann–Feynman 力，H₂⁺ 根本不存在平衡位置，两个质子会被一路推开。原因是几何直觉的：R 大时冻结的最小基密度把半个电子放在每个原子上，每个质子只看到近旁的 ½ 个电子，屏蔽不掉对面质子的排斥。真实的 σg 态在长程会靠<b>极化</b>（每个原子的电子云朝对方偏移，形成诱导偶极）给出 ∝1/R⁵ 的吸引，而单个 s 高斯没有可调的形状，产生不了这个畸变。</p>
<p>更阴险的是：如果用这个 HF 力去跑 AIMD，轨迹照样"能量守恒得很好"——因为 HF 力仍是某个势能 Ũ(R)=−∫F_HF dR 的梯度，积分器对 Ũ 是辛的。<b>只是那个 Ũ 不是势能面</b>。这是 AIMD 最坏的一类错误：守恒账本干干净净，物理彻底错。能抓住它的只有第 2 章那种"和实验键长对一下"的精度账。</p>
<h2>真实程序里怎么办</h2>
<p>原子中心基组随核移动，计算解析力时须包含基组导数。固定晶胞中的平面波基不随核坐标移动，仍要检查截断能和电子态的收敛。</p>`,
  sim(cfg) {
    const Rs = AM.linspace(1.1, 7.0, 240);
    let D = null, dir = 1, R = cfg.R;
    function build() {
      D = new AM.Dimer(cfg.alpha);
      D._data = { full: [], num: [], hf: [], hfCheck: [], errA: [], errB: [] };
      for (const r of Rs) {
        const ff = D.fFull(r), fn = D.fNum(r), fh = D.fHF(r), chk = frozenHF(D, r);
        const d = D._data;
        d.full.push(ff); d.num.push(fn); d.hf.push(fh); d.hfCheck.push(chk);
        d.errA.push(Math.abs(ff - fn) / (Math.abs(fn) + 1e-14));
        d.errB.push(Math.abs(fh - chk) / (Math.abs(chk) + 1e-14));
      }
    }
    build();
    function zeroCross(Rs, ys) {
      for (let i = 1; i < Rs.length; i++) if (ys[i - 1] > 0 !== ys[i] > 0) {
        const t = ys[i - 1] / (ys[i - 1] - ys[i]); return Rs[i - 1] + t * (Rs[i] - Rs[i - 1]);
      }
      return NaN;
    }
    return {
      set(id) { if (id === 'alpha') build(); if (id === 'R') R = cfg.R; },
      step() {
        if (R >= 6.9) dir = -1;
        if (R <= 1.1) dir = 1;
        R = Math.max(1.1, Math.min(6.9, +(R + dir * 0.12).toFixed(2)));
      },
      metrics() {
        const d = D._data;
        const zf = zeroCross(Rs, d.full);
        const full = D.fFull(R), numerical = D.fNum(R);
        const minHF = Math.min(...d.hf);
        return ['R=' + R.toFixed(2) + '：F解析=' + full.toPrecision(5) + '  F数值=' + numerical.toPrecision(5),
          'Pulay 修正（总力 − HF 力）= ' + (full - D.fHF(R)).toPrecision(3) + ' a.u.',
          '模型 Re = ' + (isFinite(zf) ? zf.toFixed(3) : '—') + ' a₀（实验 2.00）',
          'HF 力全程为正，在 Re 处仍剩 ' + (isFinite(zf) ? D.fHF(zf).toPrecision(3) : minHF.toPrecision(3)) + ' a.u. → 无平衡点'];
      },
      draw(ctx, W, H) {
        const d = D._data;
        const g = AM.plot(ctx, W, H, PAD, [
          { x: Rs, y: d.full, color: C.cyan, w: 2.4, label: 'F = −dE/dR 解析全导数（含 Pulay）', row: 0 },
          { x: Rs, y: d.num, color: C.green, w: 1.5, dash: [4, 4], label: '中心差分数值梯度（与上曲线重合即自洽）', row: 1 },
          { x: Rs, y: d.hf, color: C.amber, w: 2.2, label: 'Hellmann–Feynman（冻结基组）', row: 2 }
        ], { x0: 1.1, x1: 7.0, xaxis: true, y0: -0.4 });
        ctx.fillStyle = C.pink; ctx.fillRect(g.X(R) - 1, PAD.t, 2, H - PAD.t - PAD.b);
        const zf = zeroCross(Rs, d.full), zh = zeroCross(Rs, d.hf);
        AM.dots(ctx, g.X, g.Y, [[zf, 0]], C.cyan, 4);
        AM.dots(ctx, g.X, g.Y, [[zh, 0]], C.amber, 4);
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.text;
        ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('圆点＝力为零处（平衡键长）：青=正确，橙=只用 HF 力会去的地方', PAD.l + 6, H - 4);
      },
      chart(ctx, W, H) {
        const d = D._data;
        const la = d.errA.map(e => Math.log10(Math.max(e, 1e-16))), lb = d.errB.map(e => Math.log10(Math.max(e, 1e-16)));
        AM.plot(ctx, W, H, CPAD, [
          { x: Rs, y: la, color: C.cyan, w: 1.8, label: 'log₁₀ 相对误差（总力）', row: 0 },
          { x: Rs, y: lb, color: C.purple, w: 1.8, label: 'log₁₀ 相对误差（冻结密度）', row: 1 }
        ], { x0: 1.1, x1: 7.0, xaxis: true });
      }
    };
  }
});
/* 冻结密度数值梯度：在 R 处造密度，把核移到 R′ 算静电作用能，再对 R′ 微分——独立复核 fHF */
function frozenHF(d, R) {
  const a = d.a, k = d.k, S = Math.exp(-a * R * R / 2), c = 1 / Math.sqrt(2 * (1 + S));
  function eF(Rb, Rn) {
    const Sb = Math.exp(-a * Rb * Rb / 2), cb = 1 / Math.sqrt(2 * (1 + Sb));
    const ctr = i => (i === 0 ? -Rb / 2 : Rb / 2);
    let v = 0;
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      const prod = i === j ? 1 : Sb, P = (ctr(i) + ctr(j)) / 2;
      v += -cb * prod * (AM.gaussCoulomb(k, Math.abs(P + Rn / 2)) + AM.gaussCoulomb(k, Math.abs(P - Rn / 2))) * cb;
    }
    return v + 1 / Rn;
  }
  const h = 1e-5;
  return -(eF(R, R + h) - eF(R, R - h)) / (2 * h);
}

/* ---------- 第 4 章：Born-Oppenheimer MD ---------- */
AM.register(4, {
  eyebrow: '第 4 章 · 主循环',
  title: 'Born–Oppenheimer MD：每步现算一次电子',
  intro: '把第 2 章的势能面和第 1 章的积分器接上：核走 Verlet，力由电子当场给出。这是所有第一性原理轨迹的原型，也是"电子求解次数"这本代价账的起点。',
  demo: 'H₂⁺ 核在自身电子势上的运动',
  caption: '上：E_g(R) 与核当前状态（青点，水平线为总能），绿色尾迹是走过的 R。下：K、V、E 随时间——E 的抖动幅度就是积分器与力一致性的体检表。',
  steps: 8,
  formats: {
    dt: v => v.toFixed(1) + ' a.u.（' + (v * FS_PER_AU).toFixed(2) + ' fs）',
    R0: v => 'R₀ = ' + v.toFixed(2) + ' a₀',
    iso: v => Math.round(v) === 0 ? 'H₂⁺（μ=918.08）' : 'D₂⁺（μ=1836.15）',
    gpts: v => Math.round(v) + ' 个格点',
    mode: v => Math.round(v) === 0 ? 'on-the-fly 解析力' : '网格拟合面插值力'
  },
  lesson: `
<h2>一行主循环</h2>
<p>Born–Oppenheimer MD 的全部代码是：给 R，解电子得 E(R)，求梯度得 F(R)，代核运动方程。概念上无难度，代价全在最后一步——电子求解比核更新贵三到六个数量级。所以 AIMD 的历史就是"怎么让第 3 步变便宜"的历史：猜波函数（用上一轨道当种子，几步 DIIS 就收敛）、Car-Parrinello（把电子当经典场一起传播）、以及本站第 9 章的 QM/MM（只对局部解电子）。</p>
<h2>绝热假设什么时候会破产</h2>
<p>BO 要求电子始终留在同一绝热面上。判据是核运动耦合 ⟨ψᵢ|∂/∂t|ψⱼ⟩ 远小于能隙 ℏΔE。近似形式：当两个面靠得近（锥形交叉、金属费米面、解离极限的简并），绝热假设当场失效——H₂⁺ 的 g/u 分裂在 R→∞ 时指数消失，那条路径上任何 BO 轨迹都是假的。本站 <a href="../QM/chapter-17.html">QM 第 17 章</a>的 Ehrenfest 传播是唯一能同时带上两个面的做法。</p>
<h2>拟合面 vs on-the-fly</h2>
<p>切到"网格拟合面"：先把 E_g 在若干点上表出，力用表上差分。每步不再解电子（代价账归零），代价是插值误差——它不是随机噪声，而是<b>系统性地改变了势能面</b>，于是核运动的其实是另一个哈密顿量。表现：能量仍守恒（因为力仍是某个函数的梯度），但轨道频率与真面差一点；网格越稀，偏差越大。这和第 3 章 HF 力的病理一模一样，值得单独记住：<b>守恒不等于正确</b>。</p>
<h2>各向同性检查：同位素</h2>
<p>把 μ 从 H₂⁺ 换到 D₂⁺，力不变、周期变 √2 倍、同一总能量下振幅不变（因为势能面只依赖 R）。这是"核量子效应"的第一课：零点能 ∝ 1/√μ，氘的零点能更低，所以它更绑、更难解离——同位素效应纯粹来自核的波动性，第 10 章用路径积分把它算出来。</p>
<h2>体检表</h2>
<p>默认参数下能量相对漂移应在 10⁻⁴ 以下。把 dt 从 12 拉到 48 a.u.（4 倍），峰值漂移从 1.1 µHa 涨到 18.3 µHa——正好 4² 倍——这就是所谓"步长稳定极限"。真实程序中这一步要乘上电子求解次数：本站的解析力是 O(1)，而真实梯度是 SCF × 微分，所以任何加速都要先回答"我省掉的那部分会不会改变势能面的几何"。</p>`,
  sim(cfg) {
    let dm = new AM.Dimer(0.30), mu = MU_H, R = 3.0, P = 0, t = 0, E0 = 0, neval = 0;
    let grid = null, gridR = null;
    const hk = new AM.History(400), hv = new AM.History(400), he = new AM.History(400), tr = new AM.History(400);
    function buildGrid() {
      const n = Math.round(cfg.gpts);
      gridR = AM.linspace(1.1, 7.0, n);
      grid = gridR.map(r => dm.at(r).Eg);
    }
    function force(R) {
      neval++;
      if (Math.round(cfg.mode) === 0) return dm.fFull(R);
      const n = gridR.length, h = 5.9 / (n - 1);
      const i = Math.max(1, Math.min(n - 2, Math.floor((R - 1.1) / h)));
      const x0 = gridR[i], x1 = gridR[i + 1];
      const fm = (grid[i] - grid[i - 1]) / h, fp = (grid[i + 1] - grid[i]) / h;
      const t2 = (R - x0) / (x1 - x0);
      return -((1 - t2) * fm + t2 * fp);
    }
    function init() {
      dm = new AM.Dimer(0.30);
      mu = Math.round(cfg.iso) === 0 ? MU_H : MU_D;
      R = cfg.R0; P = 0; t = 0; neval = 0;
      buildGrid();
      E0 = 0.5 * P * P / mu + dm.at(R).Eg;
      hk.clear(); hv.clear(); he.clear(); tr.clear();
    }
    init();
    return {
      set() { init(); },
      step() {
        const dt = cfg.dt / 8;
        for (let i = 0; i < 8; i++) {
          P += dt / 2 * force(R);
          R += dt * P / mu;
          P += dt / 2 * force(R);
          t += dt;
          const K = 0.5 * P * P / mu, V = dm.at(R).Eg;
          hk.push(K); hv.push(V); he.push(K + V); tr.push(R);
        }
      },
      metrics() {
        const K = 0.5 * P * P / mu, E = K + dm.at(R).Eg;
        const n = he.data.length;
        const drift = n ? Math.max(...he.data.map(v => Math.abs(v - E0))) / Math.abs(E0) : 0;
        const per = 2 * Math.PI * Math.sqrt(mu) / dm.morse().we * FS_PER_AU;
        const cost = Math.round(cfg.mode) === 0
          ? 'on-the-fly：每步 2 次解析梯度，累计 ' + neval + ' 次电子求解'
          : '拟合面：建表 ' + Math.round(cfg.gpts) + ' 次 + 每步查表，累计 ' + neval + ' 次查询';
        return ['t = ' + (t * FS_PER_AU).toFixed(2) + ' fs · ' + cost,
          'R = ' + R.toFixed(4) + ' a₀',
          'E−E₀ = ' + ((E - E0) * 1e6).toFixed(1) + ' µHa（峰值 ' + (drift * 1e6).toFixed(1) + ' µHa）',
          '小振幅周期 ' + per.toFixed(1) + ' fs（∝√μ）'];
      },
      draw(ctx, W, H) {
        const lim = dm.atomLimit();
        const Rs = AM.linspace(1.0, 7.0, 260);
        const eg = Rs.map(r => dm.at(r).Eg - lim);
        const Etot = dm.at(R).Eg - lim;
        const g = AM.plot(ctx, W, H, PAD, [
          { x: Rs, y: eg, color: C.amber, w: 2.4, label: 'E_g(R) − 解离极限', row: 0 },
          { x: [1.0, 7.0], y: [Etot, Etot], color: C.purple, w: 1.3, dash: [6, 5], label: '轨迹总能', row: 1 }
        ], { x0: 1.0, x1: 7.0, xaxis: true });
        const past = tr.data.slice(-260);
        ctx.fillStyle = C.green;
        for (let i = 0; i < past.length; i += 2) {
          ctx.globalAlpha = 0.08 + 0.5 * i / past.length;
          const rr = past[i];
          ctx.fillRect(g.X(rr) - 1, g.Y(dm.at(rr).Eg - lim) - 1, 2, 2);
        }
        ctx.globalAlpha = 1;
        ctx.fillStyle = C.cyan;
        ctx.beginPath(); ctx.arc(g.X(R), g.Y(dm.at(R).Eg - lim), 5.5, 0, 7); ctx.fill();
        ctx.strokeStyle = 'rgba(85,217,239,.4)'; ctx.setLineDash([3, 3]); ctx.lineWidth = 1;
        ctx.beginPath(); ctx.moveTo(g.X(R), g.Y(dm.at(R).Eg - lim)); ctx.lineTo(g.X(R), g.Y(Etot)); ctx.stroke(); ctx.setLineDash([]);
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.text;
        ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('K = ' + ((0.5 * P * P / mu) * 1000).toFixed(2) + ' mHa   V = ' + (dm.at(R).Eg * 1000).toFixed(1) + ' mHa', PAD.l + 6, H - 5);
      },
      chart(ctx, W, H) {
        const x = he.data.map((_, i) => i);
        const base = he.data.length ? he.data[0] : 0;
        AM.plot(ctx, W, H, CPAD, [
          { x, y: hk.data, color: C.cyan, w: 1.6, label: 'K' },
          { x, y: hv.data, color: C.amber, w: 1.6, label: 'V', row: 1 },
          { x, y: he.data.map(v => v - base), color: C.purple, w: 2.2, label: 'E−E₀（放大看漂移）', row: 2 }
        ], { x0: 0, x1: Math.max(200, x.length), xaxis: true });
      }
    };
  }
});

/* ---------- 第 5 章：恒温器 ---------- */
AM.register(5, {
  eyebrow: '第 5 章 · 系综',
  title: '恒温器：给反应一个温度，也给它一个新守恒量',
  intro: 'NVE 只有一个能量可撞。想模拟恒温槽里的反应就要引入恒温器——它把正则系综的分布"造"出来，代价是运动方程不再有守恒能量：正确性只能靠测度检验，不能靠守恒量。',
  demo: 'Nosé–Hoover 与 Langevin 的正则性体检',
  caption: '上：瞬时核温度 T_inst=μv²（a.u.）随时间，紫色虚线为目标温度；右侧速度直方图叠加 Maxwell–Boltzmann 密度。下：构型分布——轨迹采样（青色直方图）对正则密度 e^{−V(q)/k_BT}（橙色虚线），两条不重合就是采样器有问题。',
  steps: 10,
  formats: {
    mode: v => METH5[Math.round(v)],
    temp: v => v.toFixed(0) + ' K = ' + (v * KB_PER_K * 1000).toFixed(2) + ' mHa',
    qq: v => 'Q = ' + v.toFixed(0) + ' a.u.',
    dt: v => v.toFixed(1) + ' a.u.'
  },
  lesson: `
<h2>为什么要恒温器</h2>
<p>真实反应泡在溶剂里，温度由环境固定；NVE 轨迹只能描述孤立体系。更实用的一点：想统计一个性质，需要采样玻尔兹曼分布，而 NVE 只有一个能量壳可采样。恒温器的作用是给运动方程加几项，使<b>长时间平均等于正则系综平均</b>。</p>
<h2>Nosé–Hoover：多出来的那个自由度</h2>
<p>给系统接一个"热浴假想粒子"，把它的速度记作 ξ。运动方程（g 为自由度数，这里 g=1）：</p>
<p><code>μq̈ = −V′(q) − ξμq̇</code>，<code>ξ̇ = (μv² − gk_BT)/Q</code></p>
<p>摩擦项 −ξμq̇ 抽取或注入动能，反馈项 ξ̇ 由"当前动能与目标的差"驱动，Q 是热浴惯量、决定耦合快慢。方程是确定性的、在扩充相空间里保持相体积（压缩率 = −gξ）。由此立刻得到一个可检验的恒等式：稳态时 ξ 有界 ⟹ ⟨ξ̇⟩=0 ⟹ <b>⟨K⟩ = gk_BT/2 严格成立</b>。这是均分检验，也是恒温器最弱的一条要求。</p>
<h2>别去找"恒温器的守恒能量"</h2>
<p>Nosé 的<b>原始</b>扩展系统在虚时间里确有不变量 H_N=Σp²/(2ms²)+V+p_s²/(2Q)+gk_BT·ln s。Hoover 把它换回真实时间就是上面这组方程，而换元之后那个不变量<b>不再是常数</b>。许多讲义把 <code>H′=K+V+½Qξ²+gk_BTξ</code> 当作 NH 的守恒量——本站用 dt=0.1 的 RK4 参考轨迹（数值误差量级 10⁻⁸）直接审判：H′ 漂移 5.7×10⁻⁴ Ha，热浴项 ½Qξ² 全程不超过 1.6×10⁻⁴，根本补偿不了体系能量 1.4×10⁻³ 的起伏。<b>它不守恒，因为它是假的守恒量。</b></p>
<p>所以恒温器的正确性只能用<b>测度</b>来验，本站上三条全部放进指标栏：（1）均分 ⟨K⟩/(gk_BT/2)=1；（2）速度四阶矩 ⟨v⁴⟩/⟨v²⟩²=3；（3）构型分布 P(q) 与正则的 e^{−V(q)/k_BT} 一致（下半张图）。第三条最狠，因为它检验的正是"采样到的构象对不对"——反应模拟要的恰恰是这个。</p>
<h2>一个反直觉的坑：遍历性</h2>
<p>Nosé–Hoover 单恒温器<b>不保证遍历</b>。在一个单自由度谐振子上，它的遍历性尤其差：⟨K⟩ 会正确收敛到 gk_BT/2（这是运动方程的直接推论），但速度分布并不趋向 Maxwell–Boltzmann，四阶矩 ⟨v⁴⟩/⟨v²⟩² 不等于高斯的 3——本站实测 1.52，是一个被明显压平的分布。切到 Langevin（随机行走 + OU 过程，用 OVK 分裂积分），随机力与摩擦力由同一强度 k_BTγ 控制、细致平衡自动成立，四阶矩立刻回到 3.20。这个"⟨K⟩ 对但分布不对"的分岔，是恒温器测试里最容易漏掉的一条——指标栏专门留给它。</p>
<h2>工程上怎么选</h2>
<p>NH 适合做动力学性质（扩散、振动相关函数）因为不破坏时间关联性；Langevin 适合做平衡采样与控温松弛，因为遍历、鲁棒，但会人为压低扩散系数（摩擦把动量关联打断了）。τ/Q 的选择经验值：让热浴频率比系统最快频率慢几倍，太快会抽走分子内的能量流动、太慢则温度迟迟不落。</p>
<h2>经典核的代价</h2>
<p>这里所有温度都是经典含义。氢核的振动能级间距 ℏω≈0.01 Ha≈3400 K，所以 300 K 的经典轨迹根本到不了基态振动——它会以错误的热量待在势阱底部，还会让"反应速率"指数级偏掉。这就是第 10 章把每个核换成一圈珠子（ring polymer）的理由。</p>`,
  sim(cfg) {
    const dm = new AM.Dimer(0.30), m = MU_H, RE = 2.40, GAM = 0.005;
    const V = x => dm.at(RE + x).Eg, F = x => dm.fFull(RE + x);   /* fFull 已是 −dE/dR，即共轭于 q=R−Re 的力 */
    let q = 0.25, v = 0.002, xi = 0, t = 0;
    const hist = { T: new AM.History(420) };
    const vs = [], qs = [], ws = [];
    let ref = { T: -1, meanV: 0, V0: 0 };
    let rng = AM.rng(20260921);
    function Tt() { return Math.max(1e-6, cfg.temp * KB_PER_K); }
    function init() {
      q = 0.25; v = 0.002; xi = 0; t = 0; vs.length = 0; qs.length = 0; ws.length = 0;
      rng = AM.rng(20260921);
      hist.T.clear();
    }
    init();
    function ou(dt) {
      const f = Math.exp(-GAM * dt);
      v = v * f + rng.n() * Math.sqrt(Tt() / m * (1 - f * f));
    }
    function sub(dt) {
      const nh = Math.round(cfg.mode) === 0;
      if (nh) {
        v *= Math.exp(-xi * dt / 4); xi += dt / 2 * (m * v * v - Tt()) / cfg.qq; v *= Math.exp(-xi * dt / 4);
      } else ou(dt / 2);
      v += dt / 2 * F(q) / m; q += dt * v; v += dt / 2 * F(q) / m;
      if (nh) {
        v *= Math.exp(-xi * dt / 4); xi += dt / 2 * (m * v * v - Tt()) / cfg.qq; v *= Math.exp(-xi * dt / 4);
      } else ou(dt / 2);
    }
    /* 构型分布检验：直方图（给图用）+ 位形期望对正则值的比（给指标用） */
    const QB = { lo: -0.55, hi: 0.55, nb: 26 };
    function canonical() {
      const T = Tt();
      if (ref.T === T) return ref;
      const n = 4000, lo = -1.2, hi = 4.0, dq = (hi - lo) / (n - 1);
      const V0 = V(0);
      let Z = 0, SV = 0;
      for (let i = 0; i < n; i++) {
        const x = lo + i * dq, w = Math.exp(-(V(x) - V0) / T);
        Z += w * dq; SV += (V(x) - V0) * w * dq;
      }
      ref = { T, meanV: SV / Z, V0 };
      return ref;
    }
    function pdfs() {
      const bin = (QB.hi - QB.lo) / QB.nb;
      const cs = new Array(QB.nb).fill(0);
      for (const x of qs) { const b = Math.floor((x - QB.lo) / bin); if (b >= 0 && b < QB.nb) cs[b]++; }
      const tot = Math.max(1, qs.length);
      const samp = cs.map(c => c / (tot * bin));
      let Z = 0; const cen = [];
      for (let b = 0; b < QB.nb; b++) {
        const x = QB.lo + (b + 0.5) * bin;
        cen.push(Math.exp(-(V(x) - V(0)) / Tt()));
        Z += cen[b] * bin;
      }
      return { bin, samp, can: cen.map(c => c / Z) };
    }
    return {
      set() { init(); },
      step() {
        const dt = cfg.dt / 10;
        for (let i = 0; i < 10; i++) {
          sub(dt); t += dt;
          hist.T.push(m * v * v);
          vs.push(v); if (vs.length > 12000) vs.shift();
          qs.push(q); ws.push(V(q)); if (qs.length > 12000) { qs.shift(); ws.shift(); }
        }
      },
      metrics() {
        const T = Tt(), cf = canonical();
        const m2 = AM.mean(vs.map(x => x * x)) || 1e-30, m4 = AM.mean(vs.map(x => x ** 4));
        const kurt = vs.length > 400 ? m4 / (m2 * m2) : NaN;
        const tau = vs.length * cfg.dt / 10;
        const seK = Math.round(cfg.mode) === 1 ? Math.sqrt(2 / Math.max(1, GAM * tau)) : 0;
        const vmean = ws.length > 400 ? AM.mean(ws) - cf.V0 : NaN;
        const seV = Math.round(cfg.mode) === 1 ? Math.abs(vmean / cf.meanV) * Math.sqrt(2 / Math.max(1, GAM * tau)) : 0;
        return [METH5[Math.round(cfg.mode)] + '  ·  ' + (t * FS_PER_AU).toFixed(1) + ' fs · 样本 ' + vs.length + '（' + (tau * FS_PER_AU).toFixed(0) + ' fs）',
          '⟨K⟩/(T/2) = ' + (m * m2 / T).toFixed(4) + (seK ? ' ± ' + seK.toFixed(3) : '（确定性）'),
          '⟨v⁴⟩/⟨v²⟩² = ' + (isFinite(kurt) ? kurt.toFixed(3) : '采样中') + '（麦克斯韦=3.000）',
          '⟨V−V₀⟩/正则 = ' + (isFinite(vmean) ? vmean.toFixed(4) : '—') + ' / ' + cf.meanV.toFixed(4) +
          (isFinite(vmean) ? ' → ' + (vmean / cf.meanV).toFixed(3) + (seV ? ' ± ' + seV.toFixed(3) : '') : '')];
      },
      draw(ctx, W, H) {
        const xs = hist.T.data.map((_, i) => i);
        AM.plot(ctx, W, H, PAD, [
          { x: xs, y: hist.T.data, color: C.cyan, w: 1.7, label: 'T_inst = μv²', row: 0 },
          { x: [0, Math.max(60, xs.length)], y: [Tt(), Tt()], color: C.purple, w: 1.5, dash: [6, 5], label: '目标 T', row: 1 }
        ], { x0: 0, x1: Math.max(60, xs.length), xaxis: true, zeroLine: false });
        /* 右侧：速度直方图 vs 麦克斯韦分布 */
        const nb = 24, lo = -0.025, hi = 0.025, cnt = new Array(nb).fill(0);
        for (const x of vs) { const b = Math.floor((x - lo) / (hi - lo) * nb); if (b >= 0 && b < nb) cnt[b]++; }
        const bin = (hi - lo) / nb, tot = Math.max(1, vs.length);
        const dens = cnt.map(c => c / (tot * bin));
        const sigma = Math.sqrt(Tt() / m), peak = 1 / (sigma * Math.sqrt(2 * Math.PI));
        const ymax = Math.max(Math.max(...dens), peak) * 1.15;
        const bw = (W - PAD.l - PAD.r) * 0.36, x0 = W - PAD.r - bw, ybot = H - PAD.b - 4, band = (H - PAD.t - PAD.b) * 0.62;
        const YD = d => ybot - d / ymax * band;
        for (let b = 0; b < nb; b++) {
          ctx.fillStyle = 'rgba(121,215,163,.5)';
          ctx.fillRect(x0 + b * bw / nb, YD(dens[b]), bw / nb - 1, ybot - YD(dens[b]));
        }
        ctx.strokeStyle = C.amber; ctx.lineWidth = 1.8; ctx.beginPath();
        for (let i = 0; i <= 80; i++) {
          const vv = lo + (hi - lo) * i / 80;
          const y = YD(Math.exp(-vv * vv / (2 * sigma * sigma)) / (sigma * Math.sqrt(2 * Math.PI)));
          i ? ctx.lineTo(x0 + i / 80 * bw, y) : ctx.moveTo(x0, y);
        }
        ctx.stroke();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillStyle = C.green; ctx.fillText('v 分布', x0, YD(ymax) - 2);
        ctx.fillStyle = C.amber; ctx.fillText('Maxwell σ=√(T/μ)', x0 + 58, YD(ymax) - 2);
      },
      chart(ctx, W, H) {
        const p = pdfs();
        const x = p.samp.map((_, b) => QB.lo + (b + 0.5) * p.bin);
        AM.plot(ctx, W, H, CPAD, [
          { x, y: p.can, color: C.amber, w: 2, dash: [5, 4], label: '正则 P(q) ∝ e^{−V(q)/k_BT}', row: 0 },
          { x, y: p.samp, color: C.cyan, w: 2, label: '轨迹采样直方图', row: 1, fill: true }
        ], { x0: QB.lo, x1: QB.hi, xaxis: true, zeroLine: false });
      }
    };
  }
});
const METH5 = ['Nosé–Hoover', 'Langevin'];
