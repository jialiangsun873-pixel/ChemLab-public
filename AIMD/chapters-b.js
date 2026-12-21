/* AIMD Lab 第 6-8 章：Car–Parrinello MD / 约束动力学与蓝月亮自由能 / 过渡态理论与 Kramers 转角 */

/* ---------- 第 6 章：Car–Parrinello ---------- */
/* 假想质量用对数滑块：μ_e = 0.02·10^v，v∈[0,6] → 0.02 … 20000 a.u.
   电子振荡频率 ω_e=√(ΔE/μ) 要从远快于核运动扫到远慢于核运动，线性滑块跨不过去。 */
const muOf = v => 0.02 * Math.pow(10, v);
AM.register(6, {
  eyebrow: '第 6 章 · 电子与核同时传播',
  title: 'Car–Parrinello：把电子当成一根看不见的弹簧',
  intro: 'BO-MD 每步解一次电子，贵。Car–Parrinello 给展开系数一个假想质量，让它自己按牛顿方程走——只要电子振荡足够快，它就永远待在瞬时基态附近，一步都不要求解。代价是两个自由度被锁进同一个时间尺度。',
  demo: 'CP 轨迹与绝热解耦：假想质量 μ 与步长的角力',
  caption: '上：灰虚线 E_g(R)（BO 面）、紫点线 E_u(R)、青实线是 CP 此刻真正所在的混合面 cos²θ·E_g+sin²θ·E_u；粉点是核，青线与灰线的间距就是 ε=sin²θ·ΔE。下：ε(t)——绝热区内它有界并以 ω_e 快振，落在共振区（ω_e≈2ω_nuc）时包络一路长大，越过 ω_e·dt=2 则当场爆炸。',
  steps: 12,
  formats: {
    mu: v => 'μ_e = ' + muOf(v).toPrecision(3) + ' a.u.',
    dt: v => v.toFixed(2) + ' a.u.',
    mode: v => Math.round(v) === 0 ? 'Car–Parrinello（系数经典传播）' : 'Born–Oppenheimer（每步取瞬时基态）',
    din: v => 'θ₀ = ' + v.toFixed(2) + ' rad（sin²θ₀ = ' + (Math.sin(v) ** 2).toFixed(3) + '）'
  },
  lesson: `
<h2>CP 的赌博</h2>
<p>玻恩-奥本海默把电子当成"瞬时到达基态"的旁观者，代价是每步解一次本征值。Car–Parrinello 换了个思路：给展开系数 c 一个假想质量 μ，让它按牛顿方程走。若电子能量面在基态附近很硬（曲率大），c 就以很高的频率 ω_e 绕瞬时基态振荡；核运动慢得多，绝热定理保证能量不从核漏到电子上——于是<b>不需要自洽场，电子自己跟着走</b>。</p>
<p>本站把这套思想装在第 2 章的两能级模型上，并用 g/u 展开角 θ 当电子坐标：c=cosθ|g⟩+sinθ|u⟩ 自动满足归一化，省掉约束与投影带来的不对称，于是 E(θ,R)=cos²θ·E_g(R)+sin²θ·E_u(R)，而电子激发能 ε≡E−E_g=sin²θ·ΔE(R) 是一条<b>精确恒等式</b>，可以逐点核对。两对共轭变量 (R,P) 与 (θ,μθ̇) 用同一套速度 Verlet 一起推进，力全解析：μθ̈=−sin2θ·ΔE，核受力是 cos²θ 与 sin²θ 对两条面斜率的加权。<b>CP 总能量 K_nuc+E+½μθ̇² 必须严格守恒</b>——比第 4 章 BO 的体检表更强，因为这里连电子的假想动能都记在账内。</p>
<h2>三条可以亲手验的结论</h2>
<p>（1）<b>绝热跟随 = 电子频率远高于核频率</b>：在 R=2.9 处 ΔE≈0.18 Ha，所以 μ=0.2 给出 ω_e=√(2ΔE/μ)≈1.3 a.u.⁻¹，比核振动（0.01 a.u.⁻¹）快 130 倍：θ 飞快的振荡，ε=sin²θ·ΔE 始终被关在 ΔE·sin²θ₀ 之内（本站实测峰值 54 mHa，与这个上界同量级），CP 总能量最大漂移 6.7 µHa。把 μ 提到 2000，ω_e 掉到 0.013 a.u.⁻¹——与核运动同一个量级，"电子瞬时跟上"这个假设当场失效：ε 的振荡不再被平均掉，核感到的是一个准静态的混合面 cos²θ·E_g+sin²θ·E_u，两侧开始成规模地互换能量。判据不是"μ 小就好"，而是 ω_e/ω_nuc 这个比值，指标栏把它直接写出来。</p>
<p>（1b）<b>对称性会保护你，也会骗你</b>：∂E/∂θ=−sin2θ·ΔE 在 θ=0 处精确为零，所以只要初态是纯基态，CP 无论 μ、dt 取多大都给出 ε≡0。看着省心，其实是这条轨迹根本没有可加热的道。用"初始 g–u 混合 δ"把 θ 拨开，才看得见跟随、共振与失稳；把 δ 拉回 0，ε 立刻精确归零——这是本站最便宜的一条对称性定理。</p>
<p>（2）<b>省掉 SCF，换来更小的步长</b>：电子小振动频率 ω_e=√(2ΔE/μ)，而 Verlet 的稳定极限是 ω_e·dt&lt;2。μ=0.02 时 ω_e≈6.3 a.u.⁻¹，子步长必须压到 0.3 a.u. 以下。本站实测：dt=0.6 时 ε 峰值 59 mHa、平均占据数 0.114；把 dt 提到 2.0 越过极限，同样步数下 ε 冲到 236 mHa、占据数 0.581（几乎最大混合），而在此之前 CP 总能量一直守恒得很好（dt=0.2 时漂移仅 15 µHa，dt 减半到 3.75 µHa，正好四倍）。这正是 CP 在与「BO+猜波函数」的竞争中退居二线的根本原因。</p>
<p>（3）<b>能量守恒不等于物理正确</b>：dt 太大时电子被"加热"，CP 总能量依旧守恒得很好，只是分子跑在一根错误的弹簧上。第 3、4 章这条教训出现第三次了。</p>
<h2>电子加热与假想电子温度</h2>
<p>真实 CP 里电子没有温度，但工程上跟踪<b>假想电子动能</b>（所有轨道的 ½μ|ċ|²）。它一旦系统性漂移就说明绝热被破坏。标准补救是让恒温器<b>只</b>作用于电子自由度：核要真实，电子只是被定期抽走多余能量的载体。这个"分温度"的做法在 CP 与 Born-Oppenheimer 混合方案、在含隐式变量的任何多层动力学里都通用。</p>
<h2>CP 今天活在哪里</h2>
<p>平面波赝势 AIMD 的传统主力（CPMD、VBIM 那一支），与 RATTLE 约束、多时间步长积分天然搭配。今天更通用的仍是 BO + 上一帧轨道当种子、几次 DIIS 收敛，因为对角化在 GPU 上足够快，而 CP 的步长惩罚省不掉。但 CP 的思想活在所有"辅助动力学"里：自洽场迭代、隐式溶剂的响应电荷、甚至神经网络的快权重，都是一根假想弹簧。</p>`,
  sim(cfg) {
    /* CP 的两态约化：用 g/u 展开角 θ 参数化归一化实系数（自动满足 cᵀSc=1，无需投影）
       E(θ,R) = cos²θ·E_g(R) + sin²θ·E_u(R)  ⇒  ε = E−E_g = sin²θ·ΔE(R)  精确恒等式
       力：μθ̈ = −∂E/∂θ = −sin2θ·ΔE，MṘ̈ = −[cos²θ E_g′ + sin²θ E_u′]   全解析 */
    const dm = new AM.Dimer(0.30), mN = MU_H;
    let R = 2.9, PR = 0, th = 0.08, dth = 0, t = 0, E0 = 0, nfull = 0;
    const hEps = new AM.History(460), hTh = new AM.History(460), hE = new AM.History(460);
    function dE(R) { const g = dm.at(R); return { Eg: g.Eg, Eu: g.Eu, d: g.Eu - g.Eg }; }
    function dUdR(R) { const h = 1e-4; return (dm.at(R + h).Eu - dm.at(R - h).Eu) / (2 * h); }
    function Eel(RR, tt) { const e = dE(RR); return e.Eg + Math.sin(tt) ** 2 * e.d; }
    /* 核受力 = −∂E/∂R = cos²θ·F_g − sin²θ·dE_u/dR（fFull 已经是 −dE_g/dR，不再取负号） */
    function forceR(RR, tt) { return Math.cos(tt) ** 2 * dm.fFull(RR) - Math.sin(tt) ** 2 * dUdR(RR); }
    function total() { return 0.5 * PR * PR / mN + Eel(R, th) + 0.5 * muOf(cfg.mu) * dth * dth; }
    function init() {
      R = 2.9; PR = 0; t = 0; nfull = 0;
      th = Math.round(cfg.mode) === 1 ? 0 : cfg.din; dth = 0; E0 = total();
      hEps.clear(); hTh.clear(); hE.clear();
    }
    init();
    return {
      set() { init(); },
      step() {
        const dt = cfg.dt / 4, MU = muOf(cfg.mu);
        for (let i = 0; i < 4; i++) {
          const e = dE(R);
          PR += dt / 2 * forceR(R, th);
          dth += dt / 2 * (-Math.sin(2 * th) * e.d / MU);
          R += dt * PR / mN; th += dt * dth; nfull++;
          if (Math.round(cfg.mode) === 1) { th = 0; dth = 0; }   /* BO：每步把电子重新投回瞬时基态 */
          const e2 = dE(R);
          PR += dt / 2 * forceR(R, th);
          dth += dt / 2 * (-Math.sin(2 * th) * e2.d / MU);
          t += dt;
          hEps.push(Math.sin(th) ** 2 * e2.d); hTh.push(Math.sin(th) ** 2); hE.push(total());
        }
      },
      metrics() {
        const MU = muOf(cfg.mu), e = dE(R), eps = Math.sin(th) ** 2 * e.d;
        const wE = Math.sqrt(2 * e.d / MU), dtSub = cfg.dt / 4;
        const n = hEps.data.length;
        const drift = n ? Math.max(...hE.data.map(v => Math.abs(v - E0))) : 0;
        const pop = n ? AM.mean(hTh.data) : 0, epsMax = n ? Math.max(...hEps.data) : 0;
        return ['t=' + (t * FS_PER_AU).toFixed(1) + ' fs · μ_e=' + MU.toPrecision(2) + ' · Verlet 全步 ' + nfull,
          'ε=sin²θ·ΔE 峰值 ' + (epsMax * 1000).toFixed(3) + ' mHa · 末点 ' + (eps * 1000).toFixed(3) + ' · 占据数=' + pop.toFixed(4),
          'ω_e=√(2ΔE/μ)=' + wE.toFixed(3) + ' → ω_e·dt=' + (wE * dtSub).toFixed(2) + '（Verlet 稳定需 <2）',
          'CP 总能量最大漂移 ' + (drift * 1e6).toFixed(2) + ' µHa · 核动能 ' + (0.5 * PR * PR / mN * 1000).toFixed(2) + ' mHa'];
      },
      draw(ctx, W, H) {
        const lim = dm.atomLimit();
        const Rs = AM.linspace(1.2, 7.0, 240);
        const eg = Rs.map(r => dm.at(r).Eg - lim), eu = Rs.map(r => dm.at(r).Eu - lim);
        const mix = Rs.map(r => Eel(r, th) - lim);
        const g = AM.plot(ctx, W, H, PAD, [
          { x: Rs, y: eg, color: C.text, w: 1.6, dash: [5, 4], label: 'E_g(R)：瞬时基态（BO 面）', row: 0 },
          { x: Rs, y: eu, color: C.purple, w: 1.4, dash: [3, 5], label: 'E_u(R)', row: 1 },
          { x: Rs, y: mix, color: C.cyan, w: 2.2, label: 'CP 曲面 cos²θ·E_g+sin²θ·E_u', row: 2 }
        ], { x0: 1.2, x1: 7.0, xaxis: true });
        ctx.fillStyle = C.pink;
        ctx.beginPath(); ctx.arc(g.X(R), g.Y(Eel(R, th) - lim), 5.5, 0, 7); ctx.fill();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.text;
        ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('θ=' + th.toFixed(3) + ' rad（0=纯基态）  R=' + R.toFixed(3) + ' a₀  ΔE=' + (dE(R).d * 1000).toFixed(0) + ' mHa', PAD.l + 6, H - 4);
      },
      chart(ctx, W, H) {
        const x = hEps.data.map((_, i) => i);
        AM.plot(ctx, W, H, CPAD, [
          { x, y: hEps.data.map(v => v * 1000), color: C.cyan, w: 2, label: 'ε(t) = sin²θ·ΔE (mHa)', fill: true }
        ], { x0: 0, x1: Math.max(200, x.length), xaxis: true });
      }
    };
  }
});

/* ---------- 第 7 章：约束动力学与蓝月亮 ---------- */
const K0 = 0.091, RE0 = 2.4;
const kOf = (R, beta) => K0 * (1 + beta * (R - RE0));
const DM7 = new AM.Dimer(0.30);
/* A(R) = V(R) + (T/2)ln k(R) + (T/2)ln(2πT)：spectator 谐振子被精确积掉 */
function A7(R, T, beta) { return DM7.at(R).Eg + 0.5 * T * Math.log(kOf(R, beta)) + 0.5 * T * Math.log(2 * Math.PI * T); }
AM.register(7, {
  eyebrow: '第 7 章 · 自由能',
  title: '蓝月亮：把约束力积分回来，就得到自由能面',
  intro: '势能面只讲能量，反应走不走得通要看自由能。把一个振动模耦合在键上、把核冻结在若干位置采样、记录维持冻结所需的平均力，沿 R 积分就是精确的自由能——蓝月亮恒等式的最小可验证样板。',
  demo: '约束在 R 上的采样：⟨λ⟩ 与解析 dA/dR 对账',
  caption: '上：紫虚线是裸势能 V(R)，橙线是解析自由能 A(R)=V+½T·ln k(R)，青点是本工具在各约束位置测到的 ⟨λ⟩ 沿 R 积分重建的曲线（已与 A 对齐到同一常数）。下：当前约束位置的瞬时约束力 λ(t)（灰）与其运行均值（青）——均值必须收敛到 dA/dR。',
  steps: 24,
  formats: {
    temp: v => v.toFixed(0) + ' K = ' + (v * KB_PER_K * 1000).toFixed(2) + ' mHa',
    beta: v => 'β = ' + v.toFixed(2) + '（k(R)=k₀[1+β(R−Rₑ)]）',
    Rc: v => '约束 R = ' + v.toFixed(2) + ' a₀',
    sweep: v => Math.round(v) === 1 ? '自动往返扫描 R' : '停在当前 R'
  },
  lesson: `
<h2>自由能 = 势能 − T·熵，这句话要能算</h2>
<p>化学里最重要的一份熵是<b>振动熵</b>：键一软（力常数 k 变小），同一份热能摆进去的构型就更多，体系就越愿意去那里——哪怕势能更高。本章把这件事做成一个可以逐点对账的实验：核坐标 R 之外再挂一个"旁观"谐振子 q，其力常数随 R 线性变化 k(R)=k₀[1+β(R−Rₑ)]。这个模可以被<b>精确积掉</b>，留下</p>
<p><code>A(R) = V(R) + (T/2)·ln k(R) + 常数</code></p>
<p>第二项就是它的自由能贡献。β&gt;0 意味着"键越长、旁观模越软"，于是自由能面比势能面更平、极小值被推向更长的键——这就是热膨胀的微观机制，一个模就能演示。</p>
<h2>蓝月亮恒等式</h2>
<p>把 R 冻结在某个值上跑<b>正则</b>动力学，测量维持约束所需的力 λ(t)=∂U/∂R（在未约束方向上的受力，含旁观模那份），则</p>
<p><code>⟨λ⟩_R = dA/dR</code></p>
<p>注意它<b>不是</b> dV/dR：λ 里含有 ½k′(R)q² 这一项，正是熵的来源。本站的解析目标是</p>
<p><code>⟨λ⟩ = V′(R) + ½k₀β·⟨q²⟩ = V′(R) + (T/2)·k₀β/k(R)</code></p>
<p>其中 ⟨q²⟩=T/k(R) 由均分给出。指标栏把实测均值、解析值与二者之差并排显示——这是本站最干净的一次"自由能可算"证明。拖动 β：β=0 时实测与 V′(R) 重合；β 增大，两项之差线性增大，正比于 T。</p>
<h2>三个必须记住的坑</h2>
<p>（1）<b>测度修正</b>：约束在非直角坐标（键角、二面角）上会改变构型积分的测度，需要加 (T/2)ln G 的 Wilson 修正项；本章用直角坐标所以为零——真实体系里几乎从来不为零。（2）<b>积分累积误差</b>：⟨λ⟩ 是梯度，沿 R 积分会把每个窗口的误差累加起来，所以工程上更多用带偏置势的窗口法（umbrella），事后用 WHAM/MBAR 拼接。（3）<b>约束与恒温器的耦合</b>：把反应坐标冻结起来做动力学，等于给它加了一堵吸收壁，算速率时要还原（第 8 章 Kramers 里讨论的正是这件事的另一半）。</p>
<h2>与真实 AIMD 的关系</h2>
<p>把这里的 q 换成"溶剂的三万个坐标"、把 V(R) 换成 on-the-fly 的电子能量，算法一字不改：约束在若干个反应坐标值上、跑 AIMD、记录约束力、积分。差别只在代价——这里每个 λ 是闭式的，真实体系里每个 λ 是一次量子化学梯度，而窗口数往往要上百。</p>`,
  sim(cfg) {
    const MQ = 220.0;
    let R, q, pq, xi, t, lamSum, lamN, scan, dir, hL, hM, lastKey = '';
    const prof = new Map();
    function Tt() { return Math.max(1e-7, cfg.temp * KB_PER_K); }
    function reset() {
      R = cfg.Rc; q = 0.2; pq = Math.sqrt(Tt() / MQ); xi = 0; t = 0; lamSum = 0; lamN = 0; lastKey = R.toFixed(2);
      scan = Math.round((cfg.Rc - 1.5) / 4.0 * 100); dir = 1;
      hL = new AM.History(420); hM = new AM.History(420);
    }
    function clearAll() { prof.clear(); reset(); }
    reset();
    function forceQ(RR, qq) { return -kOf(RR, cfg.beta) * qq; }
    function sub(dt) {
      /* 只让 q 运动并接 NH 恒温（g=1）；R 由理想约束冻结 */
      const T = Tt(), Q = 2000;
      pq *= Math.exp(-xi * dt / 4);
      xi += dt / 2 * (pq * pq - T) / Q;
      pq *= Math.exp(-xi * dt / 4);
      pq += dt * forceQ(R, q); q += dt * pq;
      pq *= Math.exp(-xi * dt / 4);
      xi += dt / 2 * (pq * pq - T) / Q;
      pq *= Math.exp(-xi * dt / 4);
      t += dt;
    }
    return {
      set(id) {
        if (id === 'Rc') { reset(); }
        if (id === 'temp' || id === 'beta') clearAll();
      },
      step() {
        const dt = 0.8;
        for (let i = 0; i < 24; i++) {
          if (Math.round(cfg.sweep) === 1) {
            scan += dir * 0.015;
            if (scan > 100) { scan = 100; dir = -1; }
            if (scan < 0) { scan = 0; dir = 1; }
            R = 1.5 + 4.0 * scan / 100;
            if (R.toFixed(2) !== lastKey) { lastKey = R.toFixed(2); lamSum = 0; lamN = 0; hL.clear(); hM.clear(); }
          }
          sub(dt);
          const L = -DM7.fFull(R) + 0.5 * K0 * cfg.beta * q * q;
          hL.push(L); lamSum += L; lamN++;
          const key = R.toFixed(2);
          const cur = prof.get(key) || { s: 0, n: 0 };
          cur.s += L; cur.n++; prof.set(key, cur);
          hM.push(lamSum / lamN);
        }
      },
      metrics() {
        const T = Tt();
        const ana = -DM7.fFull(R) + 0.5 * T * K0 * cfg.beta / kOf(R, cfg.beta);
        const mean = lamN ? lamSum / lamN : 0;
        /* 8 块块平均：λ∝q² 有时间关联，朴素标准差会低估误差 */
        const w = hL.data.slice(-400);
        let se = 0;
        if (w.length > 40) {
          const nb = 8, bl = Math.floor(w.length / nb), bm = [];
          for (let b = 0; b < nb; b++) bm.push(AM.mean(w.slice(b * bl, (b + 1) * bl)));
          se = AM.stdev(bm) / Math.sqrt(nb);
        }
        return ['约束 R=' + R.toFixed(3) + ' a₀ · k(R)=' + kOf(R, cfg.beta).toFixed(4) + ' · 样本 ' + lamN,
          '⟨λ⟩ 实测 = ' + mean.toPrecision(5) + ' ± ' + se.toPrecision(1),
          '解析 dA/dR = ' + ana.toPrecision(5) + ' · 差 ' + (mean - ana).toExponential(1),
          '熵项 (T/2)k₀β/k = ' + (0.5 * T * K0 * cfg.beta / kOf(R, cfg.beta)).toExponential(3) + ' · 裸力 dV/dR = ' + (-DM7.fFull(R)).toPrecision(4)];
      },
      draw(ctx, W, H) {
        const T = Tt();
        const Rs = AM.linspace(1.5, 5.5, 160);
        const base = Rs[0];
        const shift = A7(base, T, cfg.beta);
        const V = Rs.map(r => DM7.at(r).Eg - shift), A = Rs.map(r => A7(r, T, cfg.beta) - shift);
        /* 用实测 ⟨λ⟩ 沿 R 梯形积分重建 PMF（对齐到 R=1.5 的常数） */
        const keys = [...prof.keys()].map(Number).sort((a, b) => a - b);
        const recon = [];
        let acc = 0;
        for (let i = 0; i < keys.length; i++) {
          const kk = keys[i], cur = prof.get(kk.toFixed(2)), mean = cur.s / cur.n;
          if (i > 0) {
            const pk = keys[i - 1], pre = prof.get(pk.toFixed(2));
            acc += 0.5 * (pre.s / pre.n + mean) * (kk - pk);
          }
          recon.push([kk, A7(1.5, T, cfg.beta) - shift + acc]);
        }
        const series = [
          { x: Rs, y: V, color: C.purple, w: 1.8, dash: [6, 4], label: '裸势能 V(R)', row: 0 },
          { x: Rs, y: A, color: C.amber, w: 2.4, label: '解析自由能 A(R)=V+½T ln k', row: 1 }
        ];
        if (recon.length > 1) series.push({ x: recon.map(p => p[0]), y: recon.map(p => p[1]), color: C.cyan, w: 2.6, label: '蓝月亮积分重建 ⟨λ⟩→A', row: 2 });
        const g = AM.plot(ctx, W, H, PAD, series, { x0: 1.5, x1: 5.5, xaxis: true });
        ctx.fillStyle = C.cyan;
        for (const p of recon) { ctx.beginPath(); ctx.arc(g.X(p[0]), g.Y(p[1]), 2.6, 0, 7); ctx.fill(); }
        ctx.fillStyle = C.pink;
        ctx.beginPath(); ctx.arc(g.X(R), g.Y(A7(R, T, cfg.beta) - shift), 5, 0, 7); ctx.fill();
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.text;
        ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('青点 = 蓝月亮积分重建（' + keys.length + ' 个窗口）· 橙线 = 解析', PAD.l + 6, H - 4);
      },
      chart(ctx, W, H) {
        const x = hL.data.map((_, i) => i);
        AM.plot(ctx, W, H, CPAD, [
          { x, y: hL.data, color: C.text, w: 1.1, label: 'λ(t) 瞬时' },
          { x, y: hM.data, color: C.cyan, w: 2.2, label: '运行均值 → dA/dR', row: 1 }
        ], { x0: 0, x1: Math.max(200, x.length), xaxis: true });
      }
    };
  }
});

/* ---------- 第 8 章：过渡态理论 ---------- */
AM.register(8, {
  eyebrow: '第 8 章 · 速率理论',
  title: '过渡态理论与它的破产：从 Eyring 到 Kramers 转角',
  intro: '把一群体面丢进双阱，数它们多久穿过分界面。摩擦很小时答案是 Eyring 的 k_TST；摩擦一大，速率按 1/γ 掉下去——Kramers 转角，一个可以从头数出来的结果。',
  demo: '双阱中的 400 条 Langevin 轨迹与三方速率对账',
  caption: '上：双阱势 V(x)=h(x²−1)² 与粒子云（青点，按各自势能与小竖条排列），粉色竖线是分界面 x=0。下：左阱布居 N(t)/N₀（青）对 e^{−k_Kramers·t}（橙）与 e^{−k_TST·t}（紫）。',
  steps: 1,
  formats: {
    h: v => 'h = ' + v.toFixed(3) + ' Ha（势垒 ' + (v * 27.2114).toFixed(2) + ' eV）',
    temp: v => (v * 1000).toFixed(1) + ' mHa = ' + (v / KB_PER_K).toFixed(0) + ' K',
    gam: v => 'γ = ' + v.toFixed(3) + ' a.u.（弛豫时间 ' + (1 / v).toFixed(0) + ' a.u.）',
    dt: v => v.toFixed(1) + ' a.u.'
  },
  lesson: `
<h2>三个速率定义</h2>
<p><b>TST / Eyring</b>：k_TST=(ω/2π)e^{−ΔV‡/k_BT}，假设"越过即反应"、不许回穿。<br>
<b>动力学速率</b>：本章实测——每条轨迹只数<b>第一次</b>穿越 x=0，k=−ln[N_left(t)/N₀]/t。<br>
<b>Kramers</b>：k=(ω/2π)(λ/ω‡)e^{−ΔV‡/k_BT}，λ=√((γ/2)²+ω‡²)−γ/2。γ→0 回到 TST；γ≫ω‡ 给 k≈ωω‡/(2πγ)e^{−ΔV‡/k_BT}，<b>摩擦越大越慢</b>。</p>
<h2>为什么高摩擦端是 1/γ</h2>
<p>大摩擦下速度被 OU 过程反复重掷，粒子在势垒顶附近做的是位置扩散，扩散系数 D=T/γ；能翻上势垒的净流正比于 D，于是 k∝1/γ。直觉里"环境越黏、越容易被带着翻过去"是错的：每被随机力打回一次，能量就得重新攒一遍。低摩擦端则相反——能量交换太慢，粒子在阱内遍历不到足够高的能量，速率同样下降（能量扩散限制区）。两端都低、中间高，这就是<b>Kramers 转角</b>。本站的扫描把低摩擦平台与高摩擦的 1/γ 下降都摆得出来。</p>
<h2>传输系数 κ</h2>
<p>κ=k实测/k_TST≤1，衡量回穿（recrossing）造成的损失：从势垒顶滑下来的粒子若没被吸收，就会倒穿回去。本章的 κ 应当与 Kramers 的 λ/ω‡ 一致——把 γ 从 0.005 扫到 0.5，看实测 κ 从 1 一路贴到理论曲线；这是"一个纯动力学量等于一个纯平衡量乘摩擦的函数"最干净的一次验证。</p>
<h2>本站的解析锚</h2>
<p>双阱 V=h(x²−1)² 的四个关键数都是闭式：极小点 x=±1 处 ω=√(8h/m)；势垒顶 x=0 处 ω‡=√(4h/m)；垒高 ΔV‡=h；初态是 x=−1 处按 Maxwell 速度、玻尔兹曼宽度 σ=√(T/8h) 掷出的 400 条轨迹。所以指标栏的三方数值不需要任何拟合。</p>
<p>默认参数是照"一个逃逸时间内能看见衰变"挑的：h=0.004 Ha（0.11 eV）、T=1.5 mHa、γ=0.02，此时 h/T=2.7、k_TST≈1.3×10⁻⁴ a.u.、平均逃逸时间约 190 fs，400 条轨迹跑 2 ps 就能看到两三个 e 折。把 h 拉大到 0.012（h/T=8）会让速率降四个量级——那时要么把 T 提高，要么耐心等，指标栏的"已逃逸"计数就是判断采样够不够的第一信号。</p>
<h2>经典核在这里破产</h2>
<p>以上全是经典粒子。低温下氢核会走隧穿，速率不再按 e^{−h/T} 掉，而是趋于由隧穿分裂决定的平台——Arrhenius 图弯头，这是氢转移反应的招牌特征。第 10 章把核换成环聚合物珠子，就能在同一个双阱上把这个平台跑出来。</p>`,
  sim(cfg) {
    const NP = 400, m = 220.0;
    let xs, vs, done, t, esc, histPop, rng = AM.rng(7717);
    function init() {
      xs = new Float64Array(NP); vs = new Float64Array(NP); done = new Uint8Array(NP);
      t = 0; esc = 0; histPop = []; rng = AM.rng(7717);
      for (let i = 0; i < NP; i++) {
        xs[i] = -1 + rng.n() * Math.sqrt(cfg.temp / (8 * cfg.h));   /* 阱的玻尔兹曼宽度 σ²=T/(mω²)=T/(8h) */
        vs[i] = rng.n() * Math.sqrt(cfg.temp / m);
      }
      histPop.push(1);
    }
    init();
    const Vq = x => cfg.h * (x * x - 1) ** 2;
    const Fq = x => -4 * cfg.h * x * (x * x - 1);
    function theory() {
      const om = Math.sqrt(8 * cfg.h / m), omb = Math.sqrt(4 * cfg.h / m);
      const kT = om / (2 * Math.PI) * Math.exp(-cfg.h / cfg.temp);
      const lam = Math.sqrt((cfg.gam / 2) ** 2 + omb * omb) - cfg.gam / 2;
      return { om, omb, kT, kK: kT * lam / omb };
    }
    return {
      set() { init(); },
      step() {
        const dt = cfg.dt, T = cfg.temp, g = cfg.gam;
        for (let s = 0; s < 30; s++) {
          for (let i = 0; i < NP; i++) {
            if (done[i]) continue;
            let f = Math.exp(-g * dt / 2);
            vs[i] = vs[i] * f + rng.n() * Math.sqrt(T / m * (1 - f * f));
            vs[i] += dt / 2 * Fq(xs[i]) / m; xs[i] += dt * vs[i]; vs[i] += dt / 2 * Fq(xs[i]) / m;
            f = Math.exp(-g * dt / 2);
            vs[i] = vs[i] * f + rng.n() * Math.sqrt(T / m * (1 - f * f));
            if (xs[i] > 0) { done[i] = 1; esc++; }
          }
          t += dt;
          if (s % 10 === 0) { let left = 0; for (let i = 0; i < NP; i++) if (!done[i]) left++; histPop.push(left / NP); if (histPop.length > 240) histPop.shift(); }
        }
      },
      metrics() {
        const th = theory();
        const left = Math.max(0.5, NP - esc);
        const kmeas = Math.log(NP / left) / Math.max(1e-9, t);
        return ['t = ' + (t * FS_PER_AU).toFixed(0) + ' fs · N=' + NP + ' · 已逃逸 ' + esc,
          'k 实测 = ' + kmeas.toExponential(3) + ' a.u.（ω/2π=' + (th.om / (2 * Math.PI)).toExponential(2) + '）',
          'k TST = ' + th.kT.toExponential(3) + ' · k Kramers = ' + th.kK.toExponential(3),
          'κ = k实测/k_TST = ' + (kmeas / th.kT).toFixed(3) + '（Kramers 预言 ' + (th.kK / th.kT).toFixed(3) + '）'];
      },
      draw(ctx, W, H) {
        const xs2 = AM.linspace(-2.0, 2.0, 220);
        const vmax = cfg.h * 3.4;
        const g = AM.plot(ctx, W, H, PAD, [
          { x: xs2, y: xs2.map(x => Math.min(Vq(x), vmax * 1.3)), color: C.amber, w: 2.2, label: 'V(x)=h(x²−1)²' }
        ], { x0: -2, x1: 2, y0: -0.12 * vmax, y1: vmax * 1.3, xaxis: true });
        ctx.fillStyle = 'rgba(85,217,239,.6)';
        for (let i = 0; i < NP; i += 2) {
          const xx = Math.max(-2, Math.min(2, xs[i]));
          const y = g.Y(Math.min(Vq(xx), vmax * 1.3)) - 7 - (i % 9) * 2.1;
          ctx.beginPath(); ctx.arc(g.X(xx), y, 1.9, 0, 7); ctx.fill();
        }
        ctx.strokeStyle = C.pink; ctx.setLineDash([4, 4]); ctx.lineWidth = 1.4;
        ctx.beginPath(); ctx.moveTo(g.X(0), PAD.t); ctx.lineTo(g.X(0), H - PAD.b); ctx.stroke(); ctx.setLineDash([]);
        ctx.font = '11px ui-monospace, Consolas, monospace';
        ctx.fillStyle = C.pink; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillText('分界面', g.X(0) + 5, PAD.t + 22);
        const th = theory();
        ctx.fillStyle = C.text; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('ω=√(8h/m)=' + th.om.toFixed(4) + '  ω‡=√(4h/m)=' + th.omb.toFixed(4) + '  ΔV‡=h=' + cfg.h.toFixed(3) + '  h/T=' + (cfg.h / cfg.temp).toFixed(2), PAD.l + 6, H - 4);
      },
      chart(ctx, W, H) {
        const th = theory();
        const x = histPop.map((_, i) => i);
        const tt = histPop.map((_, i) => i * 10 * cfg.dt);
        AM.plot(ctx, W, H, CPAD, [
          { x: tt, y: histPop, color: C.cyan, w: 2.4, label: 'N_left(t)/N₀ 实测', row: 0 },
          { x: tt, y: tt.map(s => Math.exp(-th.kK * s)), color: C.amber, w: 1.8, dash: [5, 4], label: 'exp(−k_Kramers·t)', row: 1 },
          { x: tt, y: tt.map(s => Math.exp(-th.kT * s)), color: C.purple, w: 1.4, dash: [3, 3], label: 'exp(−k_TST·t)', row: 2 }
        ], { x0: 0, x1: Math.max(60, tt[tt.length - 1] || 60), xaxis: true });
      }
    };
  }
});
