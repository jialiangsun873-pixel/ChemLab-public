/* 第 18 章：从关联函数回到谱。第 17 章把三条实时链分名量到底，收尾留下一句"本站只做差，不做反演"。
   这一章就做那个反演，而且先说清它病态在哪。正向是恒等式（本轮全部逐点验过）：
     Im χ(ω) = Σ_i A_i γ_i ω/[(ω_i²−ω²)²+γ_i²ω²]（奇函数）；对称序 C(t)=(1/π)∫₀^∞χ″coth(βω/2)cos(ωt)dω；
     Kubo 端 C_K(t)=(2/π)∫₀^∞χ″/(βω)cos(ωt)dω；两者权重之比 (βω/2)coth(βω/2) 在频率空间逐点 4.4×10⁻¹⁶。
     细致平衡 S̃(−ω)=e^{−βω}S̃(+ω) 讲的是非对称序谱 S̃=(2/π)χ″/(1−e^{−βω})；对称序谱是 S̃(±ω) 的平均 ⇒ 偶函数，
     把 e^{−βω} 乘到对称序谱上是本页第一版的错（探针抓到，与 17 章那次同一种）。
   反演能依赖的只有三件东西：数据窗 T、非负约束、平滑先验 λ。于是这一章量的不是"谱长什么样"，
   而是这三件各自把答案挪动了多少（下面都是本页当前读数，改设置要跟着改这里）：
     ① 窗长给朴素反演的分辨率地板：Δ/(π/T) 的过零点实测 1.43（Rayleigh 的 2π/T 给 2）；地板下面是真双峰也回收成一个鼓包；
     ② 不做非负约束 ⇒ 负权重占比在 2 周期窗是 17.8 %，窗拉到 32 周期掉到 1.9 % ⇒ ringing 是窗的产物，不是噪声；
     ③ 非负解本身是稀疏尖峰（λ=0 时 56 条候选线只点 3 格、FWHM/真 γ=0.44）；先验加大到 λ=0.3 ⇒ FWHM/γ=1.4，
        而数据残差同时从 8.2×10⁻³ 涨到 0.278（无噪声那一批是 3.3×10⁻¹⁰ → 0.45）⇒ 你在读的是先验，不是数据。
   一条反直觉的实测：噪声 1 % 时回收重心只偏 1.7×10⁻³（相对 ω₀），而换先验能让宽度差出三倍——限制回收的是窗和先验，
   不是噪声。这才是"解析延拓病态"的准确含义。 */

const GM18 = ['FDT 正向：同一条 χ″ 两种权重', '细致平衡：S̃(±ω) 与对称序', '窗长就是分辨率：π/T 地板', '朴素反演的负瓣', '先验决定你看到几条线'];
const KB8 = 3.16681e-6;                                        /* k_B (Ha/K)，与 15/16/17 章同一套号 */
const NCS = 56, CMIN = 1.6e-3, CMAX = 1.4e-2;                 /* 候选频率网格的绝对跨度 */
const DWS8 = (CMAX - CMIN) / NCS;
const GRID8 = Array.from({ length: NCS }, (v, j) => CMIN + (j + 0.5) * DWS8);  /* 网格本身不动：拖 ω₀ 只是换线落在哪一格 */
const snap8 = w => GRID8[Math.max(0, Math.min(NCS - 1, Math.round((w - CMIN) / DWS8 - 0.5)))];
const W0_8 = v => snap8(2e-3 + v * 2e-4);                                       /* 线频吸附到格点 ⇒ "回收不到"里不混基失配 */
const LEVELS = [150, 300, 600, 1200, 2400, 4800];             /* 正向档：ω 网格加密档 */
const IMPL = 8, EPS8 = 0.01, SWEEP = 150, PTS = 12, QSCAN = 32;   /* 反演档：独立噪声实现数、相对噪声、坐标下降扫数、每振荡周期采样点数、窗扫上限（周期） */

AM.register(18, {
  eyebrow: '第 18 章 · 从关联函数回到谱',
  title: '把 χ″ 从 C(t) 里挖出来：窗长给 π/T 的地板、非负给尖峰、先验给线宽',
  intro: '第 17 章收尾留了一句“本站只做差，不做反演”——这一章就把那一步做掉，并且先把它病态在哪量清楚。正向是恒等式，不是近似：同一条 χ″ 走两种权重，对称序那条对 17 章闭式的最大逐点相对差 <b>1.99×10⁻²</b>、Kubo 端 <b>5.45×10⁻²</b>，而这条残差属线宽不属约定——ω 网格从 150 点加密到 4800 点它一动不动，γ 减半它跟着减半；频率空间那把恒等式（两种权重之比＝(βω/2)coth(βω/2)）逐点 <b>4.4×10⁻¹⁶</b>，t=0 处实测涨落/响应 <b>3.223</b> 对闭式 <b>3.241</b>（βω₀=6.46）。反着走就没有恒等式了，能依赖的只剩三件东西：数据窗 T、非负约束、平滑先验 λ。于是本章量的不是“谱长什么样”，而是这三件各自把答案挪动了多少。① <b>窗长给分辨率地板</b>：2 个振荡周期的窗给 π/T=<b>1.60×10⁻³</b>，两条真线间距 Δ=<b>8.86×10⁻⁴</b>（Δ/γ=6.33，真谱自己的凹陷比 <b>0.948</b>，确实是双峰），朴素反演的凹陷比 <b>−0.122</b> ⇒ 分不开；无噪声窗扫把过零点落在 Δ/(π/T)=<b>1.43</b>，而截断窗的 Rayleigh 判据 ΔT&gt;2π 说的正是 2。② <b>不做非负约束</b>：同一批数据的负权重占比 <b>17.8 %</b>，把窗从 2 个周期拉到 32 个 ⇒ 掉到 <b>1.9 %</b> ⇒ ringing 是窗的产物，把它读成“谱里有负强度”是这一层最容易的错。③ <b>非负解也不是谱</b>：λ=0 时 56 条候选线只有 <b>6.5</b> 个格点非零 ⇒ 非负约束给的是尖峰不是线；要在“窗比线窄”的量程上才谈得上宽度（页面自检会报差多少：默认窗是 <b>11.44</b> 倍宽，要拖到 22 个周期以上），把窗拖到 24 个周期、γ 拖到 5.0×10⁻⁴ 之后，λ=0 读出 FWHM/真 γ=<b>0.44</b>，λ 拖到 0.3 ⇒ <b>1.4</b> 而数据残差同时从 <b>8.2×10⁻³</b> 涨到 <b>0.278</b>——你在读的是先验。一条反直觉的实测收尾：噪声加到 1 % 时回收重心只偏 <b>1.23×10⁻²</b>（3σ 2.6×10⁻⁵），而换先验能让宽度差出三倍 ⇒ 限制回收的是窗与先验，不是噪声，这才是“解析延拓病态”的准确含义。',
  demo: '谱↔关联工作台：FDT 正向、细致平衡、窗长分辨率地板、负瓣与先验对偶',
  caption: '上横条：正向档是 ω 网格档位刻度（150→4800 点，每按一次 单步 加密一档），反演档是实现进度刻度（共 8 个独立噪声实现、相对噪声 1 %），右端印 ω₀／γ／βω₀ 与窗长。下左主框：档 0＝两条正向残差随 t/周期；档 1＝非对称序两侧 S̃(+ω)、S̃(−ω) 与对称序三条同框（纵轴 log10，跨三个量级）；档 2＝真谱／非负解／朴素反演三条曲线各自归一（比的是凹陷比，不是振幅）；档 3＝朴素反演的负瓣与同一批数据的非负解；档 4＝回收谱 ±3σ 与真 χ″（峰值对齐到同框）。右框：档 0＝残差随 γ（附线性参考线）；档 1＝e^{βω} 与 (βω/2)coth 两条刻度；档 2＝无噪声窗扫的凹陷比（过零点就是那块地板）；档 3＝负权重占比随窗长；档 4＝先验对偶（FWHM/γ 对数据残差）。下图四格：正向残差随 γ 的两条权重、两个因子随 βω（对数纵轴）、逐实现的 FWHM/γ 与负权重占比、回收谱对真谱（各自归一）。四条读数自带实现数、误差棒与量具自检。',
  steps: 1,
  formats: {
    mod: v => GM18[Math.max(0, Math.min(4, Math.round(v)))],
    w: v => '线频 ω₀=' + W0_8(v).toFixed(5) + ' a.u.（吸附到候选格 ⇒ 回收不到不背基失配的账）＝' + (W0_8(v) / KB8).toFixed(0) + ' K 的能量',
    gw: v => '线宽 γ=' + (1e-4 + v * 2e-5).toFixed(5) + '（γ/ω₀ 就是正向残差的量级）',
    nt: v => '时间窗 T=' + Math.round(v) + ' 个振荡周期（分辨率地板 π/T 由它给）',
    dd: v => '双峰间距 Δ=' + (2 * Math.max(1, Math.round(v / 2))) + ' 个候选格＝' + (2 * Math.max(1, Math.round(v / 2)) * DWS8).toExponential(2) + ' a.u.（只有档 2 用两条线）',
    lm: v => '平滑先验 λ=' + (v === 0 ? '0' : (v / 10000).toExponential(1)) + '（相对 AᵀA 对角均值；0＝只剩非负约束 ⇒ 稀疏尖峰）',
    T: v => 'T=' + Math.round(v) + ' K（k_BT=' + (v * KB8).toExponential(2) + ' Ha；βω₀ 由 ω₀ 那条滑块定）'
  },
  lesson: "\n<h2>正向是恒等式，反向是三件依赖</h2>" +
    "<p>第 17 章把三条实时链分名量到底，收尾留下一句“本站只做差，不做反演”。这一章就做那一步。做之前先说清为什么它不是一行代码的事：从谱到关联的正向是<b>恒等式</b>——本页第一档把两条都逐点对到了闭式（残差属线宽，不属约定：ω 网格从 150 点加密到 4800 点一动不动）；从关联回到谱，能依赖的只剩三件东西，而每一件都会把答案挪动，且挪动的量级<b>互不相同</b>。</p>" +
    "<div class=\"formula\">对称序　C(t)=(1/π)∫₀^∞ χ″(ω)coth(βω/2)·cos(ωt)dω　——本页实测对 17 章闭式最大逐点相对差 1.99×10⁻²（γ/ω₀ 量级）<br>Kubo 端　C_K(t)=(2/π)∫₀^∞ χ″(ω)/(βω)·cos(ωt)dω　——同一条 χ″ 换一权重，逐点比恰为 (βω/2)coth(βω/2)＝4.4×10⁻¹⁶ 以内<br>反问题　从等间距采样的 C(t₀…t_N)（窗长 T）回收非负 S(ω)　——可依赖的只有：窗 T、非负约束、平滑先验 λ</div>" +
    "<p>三件依赖各自的账，本页一档一件印出来。裁判写在最后一列，每一行凭什么说话都必须能反驳：</p>" +
    "<table class=\"nums\"><thead><tr><th>本档</th><td>本页实测（ω₀=6.214×10⁻³、γ=1.40×10⁻⁴、T=300 K、βω₀=6.46）</td><td>裁判</td></tr></thead><tbody>" +
    "<tr><th>0 正向</th><td>对称序残差 <b>1.99×10⁻²</b>、Kubo 端 <b>5.45×10⁻²</b>；权重恒等式逐点 <b>4.4×10⁻¹⁶</b>；t=0 涨落 81.188 对响应 25.193 ⇒ 比 <b>3.223</b>，闭式因子 <b>3.241</b></td><td>17 章闭式 cSymm/cKubo；网格加密 32 倍残差不动 ⇒ 残差是线宽的账</td></tr>" +
    "<tr><th>1 细致平衡</th><td>ω₀ 处非对称序两侧比 e^{βω₀}=<b>640.4</b>；恒等式 (S̃₊+S̃₋)/2＝对称序谱逐点 <b>3.3×10⁻¹⁶</b>；涨落/响应因子只有 <b>3.241</b></td><td>χ″ 奇、coth 奇 ⇒ 对称序是<b>偶</b>函数、不服从细致平衡；把 e^{−βω} 乘到对称序谱上是本页第一版的错（探针抓到），乘到非对称序上才对</td></tr>" +
    "<tr><th>2 窗长</th><td>窗 2 个周期 ⇒ π/T=<b>1.60×10⁻³</b> 大于 Δ=<b>8.86×10⁻⁴</b>（Δ/(π/T)=0.55、Δ/γ=6.33）：真谱凹陷比 <b>0.948</b>，非负解 <b>−0.554±0.022</b>，朴素反演 <b>−0.122±0.001</b>；无噪声窗扫的过零点在 <b>1.43</b></td><td>同一把尺量三条曲线（中心格相对两肩的凹陷比）；Rayleigh 判据 ΔT&gt;2π 给 2，实测 1.43</td></tr>" +
    "<tr><th>3 负瓣</th><td>朴素反演负权重占比 <b>17.8 %</b>（3σ 0.4 %，而噪声只有 1 %）；同一真谱无噪声：窗 2 个周期 <b>17.8 %</b> → 32 个周期 <b>1.9 %</b></td><td>占比随窗长掉向 0 ⇒ ringing 属于截断窗，不属于数据、也不属于求解器</td></tr>" +
    "<tr><th>4 先验</th><td>自检：π/T÷γ=<b>11.44</b> ⇒ 本窗原理上读不出宽度（要拖到 22 个周期以上）；拖到 24 个周期、γ=5.0×10⁻⁴ 后比值 <b>0.26</b>：λ=0 时 FWHM/真 γ=<b>0.44</b>、残差 <b>8.2×10⁻³</b>；λ=0.3 时 <b>1.4</b>、残差 <b>0.278</b></td><td>想要“像一条线”就得把残差涨三十倍 ⇒ 那一栏宽度是先验给的，先验是要还的</td></tr></tbody></table>" +
    "\n<h2>每一档拦的是哪一种错</h2>" +
    "<p><b>档 2 拦“把窗长当分辨率旋钮”</b>：Δ/(π/T)=0.55 时两把反演的尺一起分不开（非负解 −0.554、朴素 −0.122），而真谱自己的凹陷比是 0.948——问题不在谱，在窗；此时把 γ 拖到多小都没用。<b>档 3 拦“把负瓣读成负强度”</b>：不做非负约束，截断余弦反演给出 17.8 % 的负权重，而它随窗长单调掉向 0；同一批数据加了非负约束，负瓣立刻没了，但重心与宽度各说各话。<b>档 4 拦“把先验的产物报成测量”</b>：λ=0 的解在 56 条候选线里只点着 6.5 个格点——非负约束给的是稀疏尖峰，不是光滑谱；想要宽度请先验进场，而先验的账单同框印在数据残差上。</p>" +
    "<p>还有一条反直觉的实测最要紧：噪声加到 1 % 时回收重心只偏 <b>1.23×10⁻²</b>（3σ 2.6×10⁻⁵），而换先验能让宽度差出三倍 ⇒ 限制回收的<b>不是噪声</b>。这就是“解析延拓病态”的准确含义——把采样加密、把轨迹跑长都救不了它，能救的只有先验，而先验本身就是要被报告的一部分。</p>" +
    "\n<h2>与前面几章的口径</h2>" +
    "<p>档 1 是第 15 章反/自 Stokes 强度比的谱版本：同一个 χ″，正负两侧的比是 e^{βω}（本页 640 倍），不是那个振幅因子 (βω/2)coth(βω/2)（3.24 倍）——第 17 章量过“时间域里涨落与响应只差一个因子”<b>只对窄线成立</b>，本页把这句话变成可操作的检查：γ 减半，正向残差跟着减半。档 2/3/4 则接着 16、17 章那条“量具先问一遍”的规矩：候选网格 56 条线、每周期 12 点采样、λ=0 的求解残差，全部印在页面上而不是藏起来，因为它们是答案的一部分。</p>" +
    "\n<h2>仍未做</h2>" +
    "<p>真响应函数的解析延拓（MaxEnt／Padé／核重权重到对称序）本站不做，只做差；非负拟合在地板下面究竟能走多远（超分辨）本页没量——档 2 只报告两把尺同时失败与同时成功的两端；把 χ″ 的宽度与实验线型对照需要非均匀采样与仪器函数，也留给下一站。第 10 章那两笔旧账（流–流关联、instanton 前置因子行列式）依旧欠着。</p>",
  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let w0 = W0_8(cfg.w === undefined ? 21 : cfg.w);
    let gam = 1e-4 + (cfg.gw === undefined ? 2 : cfg.gw) * 2e-5;
    let nPer = Math.max(2, Math.round(cfg.nt === undefined ? 2 : cfg.nt));
    let dd = (cfg.dd === undefined ? 4 : cfg.dd);
    let lam = (cfg.lm === undefined ? 0 : cfg.lm) / 10000;
    let TT = cfg.T === undefined ? 300 : cfg.T;

    const mean = a => a.length ? a.reduce((x, y) => x + y, 0) / a.length : NaN;
    const sem = a => { if (a.length < 2) return NaN; const m = mean(a); return Math.sqrt(a.reduce((s, x) => s + (x - m) * (x - m), 0) / (a.length - 1) / a.length); };
    const maxAbs = a => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
    const rel = (a, b) => Math.abs(a - b) / Math.abs(b);
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—';
    const fx = (v, d) => isFinite(v) ? v.toFixed(d) : '—';
    const q3 = (v, d) => isFinite(v) ? (3 * v).toExponential(d) : '—';
    const p3 = (v, d) => isFinite(v) ? (3 * v).toFixed(d) : '—';
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const DWS = DWS8, CAND = GRID8;                             /* 绝对网格：w0 变了也不重建（否则拖滑块后候选线不再盖住真线） */
    const ICEN = () => Math.round((w0 - CMIN) / DWS - 0.5);     /* w0 所在的候选格下标 */
    /* 双峰间距吸附到偶数个候选格 ⇒ 两条线都落在格点上，"回收不到"就不会混进基失配的账 */
    const ddK = () => 2 * Math.max(1, Math.round(dd / 2));
    /* "分开"的判据要两条曲线共用一把尺：中心格相对两肩的凹陷比（>0 才是分开了，负的是合成一个鼓包） */
    const sepAt = arr => { const h = Math.max(1, ddK() / 2), i = ICEN(), sh = Math.min(arr[i - h], arr[i + h]); return sh > 0 ? 1 - arr[i] / sh : NaN; };

    let CL = null, MS = null, DUAL = null, SCAN = null;
    function key() { return [gear, w0.toFixed(5), gam.toFixed(5), nPer, ddK().toFixed(5), lam.toFixed(5), TT].join('|'); }
    function truth() { return gear === 2 ? [{ w: w0 - ddK() * DWS / 2, g: gam, A: 1 }, { w: w0 + ddK() * DWS / 2, g: gam, A: 1 }] : [{ w: w0, g: gam, A: 1 }]; }
    function closes() {
      if (CL && CL.key === key()) return CL;
      const rs = new AM.RS({ nw: 1200, T: TT }), per = 2 * Math.PI / w0, dt = per / PTS, nt = nPer * PTS;
      CL = { key: key(), rs: rs, kT: rs.kT, beta: rs.beta, per: per, dt: dt, nt: nt,
        floor: Math.PI / ((nt - 1) * dt), fdt: (w0 / (2 * rs.kT)) * AM.RS.coth(w0 / (2 * rs.kT)), dws: DWS, ts: null, A: null, y0: null, scan: null };
      DUAL = null; SCAN = null;
      return CL;
    }
    /* 先验对偶表（只在档 4 画，一次算好缓存）：λ 扫 → 回收 FWHM/真 γ 与数据残差。
       用的是本页同一批样本、同一个设计矩阵（另起一套窗会把这张图印成另一件事）。 */
    function dual() {
      if (DUAL) return DUAL;
      const L = closes(); if (!L.ts) return null;
      const nn = Math.min(L.nt, 144), ts = L.ts.slice(0, nn), A = L.A.slice(0, nn);
      const y = ts.map((t, i) => L.y0[i]);
      const out = [];
      for (let q = 0; q <= 8; q++) {
        const lm = q === 0 ? 0 : Math.pow(10, -4 + q * 0.6), w = AM.RS.solveNN(A, y, SWEEP, lm);
        let res = 0, ny = 0; for (let i = 0; i < nn; i++) { let s = 0; for (let j = 0; j < NCS; j++) s += A[i][j] * w[j]; res += (s - y[i]) ** 2; ny += y[i] ** 2; }
        let nz = 0; for (const v of w) if (v > 0) nz++;
        out.push({ lm: lm, fw: AM.RS.fwhm(w, CAND) / gam, rel: Math.sqrt(res / ny), nz: nz, pk: AM.RS.peaks(w, 0.05) });
      }
      DUAL = out; return out;
    }
    /* 窗长扫描（无噪声）：凹陷比与负权重占比共用同一批前缀数据 ⇒ 一次 corr 到底，短窗只取前缀
       （原来每个窗重算一遍 corr ⇒ 第一次点击要 6 s） */
    function winScan() {
      if (SCAN) return SCAN;
      const L = closes(), rs = L.rs, qmax = QSCAN, nmax = qmax * PTS;
      const tsA = []; for (let i = 0; i < nmax; i++) tsA.push(i * L.dt);
      const yA = tsA.map(t => rs.corr(truth(), t));
      const out = [];
      for (let q = 2; q <= qmax; q += 2) {
        const nts = q * PTS, ts = tsA.slice(0, nts), y = yA.slice(0, nts);
        const nv = AM.RS.naive(ts, y, CAND);
        let pos = 0, neg = 0; for (const v of nv) { if (v > 0) pos += v; else neg -= v; }
        out.push({ q: q, x: ddK() * DWS / (Math.PI / ((nts - 1) * L.dt)), sp: sepAt(nv), fr: neg / ((pos + neg) || 1) });
      }
      SCAN = out; return out;
    }
    function build() { CL = null; DUAL = null; SCAN = null; closes(); MS = { lvl: 0, impls: [], done: false, last: null }; }

    /* 一次 单步：正向档 = ω 网格加密一档（看残差是收敛到"线宽地板"还是继续降）；反演档 = 多一个独立噪声实现 */
    function tick() {
      const L = closes(), lines = truth();
      if (gear <= 1) {
        const nw = LEVELS[Math.min(MS.lvl, LEVELS.length - 1)], rs = new AM.RS({ nw: nw, T: TT });
        const ts = [0, 0.1 * L.per, 0.2 * L.per, 0.3 * L.per];
        MS.last = { nw: nw, ts: ts,
          fwd: ts.map(t => rs.corr(lines, t)), sy: ts.map(t => AM.PQ.cSymm(w0, TT, t)),
          kub: ts.map(t => rs.corr(lines, t, 'K')), kk: ts.map(t => AM.PQ.cKubo(w0, TT, t)),
          ip: (() => { let m = 0; for (const w of rs.ws) { const x = AM.RS.lore(w, w0, gam), a = x * AM.RS.coth(L.beta * w / 2) / Math.PI, bq = x / (L.beta * w) * 2 / Math.PI, f = (L.beta * w / 2) * AM.RS.coth(L.beta * w / 2); if (bq) m = Math.max(m, Math.abs(a / bq / f - 1)); } return m; })(),
          sp: (() => { const ws = []; for (let i = 0; i < 160; i++) ws.push(3e-4 + i * 8.6e-5);
            const x = ws.map(w => AM.RS.lore(w, w0, gam) / Math.PI), bb = L.beta;
            const sym = x.map((v, i) => v * AM.RS.coth(bb * ws[i] / 2));                 /* 对称序权重：C(t) 用的就是它，偶函数 */
            const st = x.map((v, i) => 2 * v / (1 - Math.exp(-bb * ws[i])));             /* 非对称序 S̃(+ω)＝吸收侧 */
            const ast = st.map((v, i) => v * Math.exp(-bb * ws[i]));                     /* S̃(−ω)＝e^{−βω}S̃(+ω)＝发射侧 */
            let id = 0; for (let i = 0; i < ws.length; i++) id = Math.max(id, Math.abs((st[i] + ast[i]) / 2 / sym[i] - 1));
            return { ws: ws, sym: sym, st: st, ast: ast, id: id }; })() };
        MS.lvl++; if (MS.lvl >= LEVELS.length) MS.done = true;
        return;
      }
      const rs = L.rs;
      if (!L.ts) { L.ts = []; for (let i = 0; i < L.nt; i++) L.ts.push(i * L.dt); L.y0 = L.ts.map(t => rs.corr(truth(), t)); L.A = rs.design(L.ts, CAND, gam); }
      const ts = L.ts, y0 = L.y0, r = AM.rng(90210 + MS.impls.length * 7919);
      const y = y0.map(v => { const u = Math.max(1e-12, r.u()), w = r.u(); return v * (1 + EPS8 * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * w)); });
      const A = L.A, w = AM.RS.solveNN(A, y, SWEEP, lam), nv = AM.RS.naive(ts, y, CAND);
      let res = 0, ny = 0; for (let i = 0; i < L.nt; i++) { let s = 0; for (let j = 0; j < NCS; j++) s += A[i][j] * w[j]; res += (s - y[i]) ** 2; ny += y[i] ** 2; }
      let pos = 0, neg = 0, nz = 0; for (const v of nv) { if (v > 0) pos += v; else neg -= v; } for (const v of w) if (v > 0) nz++;
      const mm = AM.RS.moment(w, CAND);
      MS.impls.push({ w: Array.from(w), nv: Array.from(nv), rel: Math.sqrt(res / ny), negFrac: neg / ((pos + neg) || 1), fw: AM.RS.fwhm(w, CAND), pk: AM.RS.peaks(w, 0.05), c: mm.c, nz: nz, spN: sepAt(w), spV: sepAt(nv) });
      MS.lvl++; if (MS.impls.length >= IMPL) MS.done = true;
    }
    function sum() {
      const L = closes(), o = { L: L };
      if (gear <= 1) { o.last = MS.last; o.n = MS.last ? 1 : 0; return o; }
      o.n = MS.impls.length;
      if (!o.n) return o;
      o.shape = CAND.map((v, j) => mean(MS.impls.map(f => f.w[j])));
      o.band = CAND.map((v, j) => sem(MS.impls.map(f => f.w[j])));
      o.naive = CAND.map((v, j) => mean(MS.impls.map(f => f.nv[j])));
      o.rel = mean(MS.impls.map(f => f.rel)); o.rele = sem(MS.impls.map(f => f.rel));
      o.neg = mean(MS.impls.map(f => f.negFrac)); o.nege = sem(MS.impls.map(f => f.negFrac));
      o.fw = mean(MS.impls.map(f => f.fw)); o.fwe = sem(MS.impls.map(f => f.fw));
      o.pk = mean(MS.impls.map(f => f.pk)); o.pke = sem(MS.impls.map(f => f.pk));
      o.cen = mean(MS.impls.map(f => f.c)); o.cene = sem(MS.impls.map(f => f.c));
      o.nz = mean(MS.impls.map(f => f.nz));
      o.cw = CAND.map((v, j) => (() => { let s = 0; for (const ln of truth()) s += ln.A * AM.RS.lore(v, ln.w, ln.g); return s; })());
      o.sepTrue = sepAt(o.cw);
      o.sepNN = mean(MS.impls.map(f => f.spN)); o.sepNNe = sem(MS.impls.map(f => f.spN));
      o.sepNv = mean(MS.impls.map(f => f.spV)); o.sepNve = sem(MS.impls.map(f => f.spV));
      o.splitNN = MS.impls.filter(f => f.spN > 0).length / MS.impls.length;
      o.splitNv = MS.impls.filter(f => f.spV > 0).length / MS.impls.length;
      if (gear === 2 || gear === 3) { const s = winScan(); o.sc2 = s; o.scan = s; }
      if (gear === 2) { o.cross = NaN;
        for (let i = 1; i < o.sc2.length; i++) if (!(o.sc2[i - 1].sp > 0) && o.sc2[i].sp > 0) { const t = o.sc2[i].sp / (o.sc2[i].sp - o.sc2[i - 1].sp); o.cross = o.sc2[i - 1].x + t * (o.sc2[i].x - o.sc2[i - 1].x); } }
      return o;
    }

    function strip(ctx, W, H) {
      AM.frame(ctx, W, H, { l: 10, t: 8, r: 10, b: H - 112 });
      const L = closes(), S = sum(), y = 58, x0 = 26, x1 = W - 34;
      txt(ctx, 14, 12, gear <= 1 ? '上横条：正向的账——同一条 χ″ 走两种权重，与 17 章闭式逐点对表（每按一次 单步 把 ω 网格加密一档）'
        : '上横条：反演的账——数据只有一条 C(t)，能依赖的是窗长 T、非负约束与平滑先验 λ', C.amber);
      if (gear <= 1) {
        const st = S.last, base = st ? st.nw : LEVELS[0];
        ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.moveTo(x0, y + 24); ctx.lineTo(x1, y + 24); ctx.stroke();
        for (let i = 0; i < LEVELS.length; i++) { const x = x0 + (x1 - x0) * i / (LEVELS.length - 1); ctx.beginPath(); ctx.moveTo(x, y + 20); ctx.lineTo(x, y + 28); ctx.stroke(); txt(ctx, x - 16, y + 31, String(LEVELS[i]), i === 0 ? C.amber : C.text); }
        txt(ctx, x0, y - 40, MS.done ? '本档算到底了（再按 单步 不改变；拖滑块重来）' : '每按一次 单步 = ω 网格加密一档 ⇒ 看残差收敛到"线宽地板"还是继续降', C.text);
        txt(ctx, x1, 12, '网格 ' + base + ' 点｜ω₀=' + w0.toExponential(2) + '、γ=' + gam.toExponential(1) + '（γ/ω₀=' + (gam / w0 * 100).toFixed(1) + ' %）｜βω₀=' + (w0 / L.kT).toFixed(2), C.text, 'right');
        return;
      }
      ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.moveTo(x0, y + 24); ctx.lineTo(x1, y + 24); ctx.stroke();
      for (let i = 0; i <= IMPL; i++) { const x = x0 + (x1 - x0) * i / IMPL; ctx.beginPath(); ctx.moveTo(x, y + 21); ctx.lineTo(x, y + 27); ctx.stroke(); }
      txt(ctx, x0, y + 31, '窗长 T=' + nPer + ' 周期（本档固定；π/T=' + L.floor.toExponential(2) + '）｜独立噪声实现 →', C.text);
      txt(ctx, x1, 12, '实现 ' + MS.impls.length + '/' + IMPL + '（噪声 ' + (EPS8 * 100).toFixed(0) + ' %）｜ω₀=' + w0.toExponential(2) + '、γ=' + gam.toExponential(1) + '、λ=' + (lam === 0 ? '0' : lam.toExponential(1)) + '｜βω₀=' + (w0 / L.kT).toFixed(2), C.text, 'right');
      txt(ctx, x0, y - 40, MS.done ? '本档算到底了（再按 单步 不改变；拖滑块重来）' : '每按一次 单步 = 多一个独立噪声实现 ⇒ 误差棒是实现间散布，不是拟合残差', C.text);
    }
    function panels(ctx, W, H) {
      const yy = 122, S = sum(), L = closes(), split = Math.round(W * 0.55);
      const p1 = { l: 10, t: yy, r: W - split + 6, b: 8, keep: true }, p2 = { l: split + 14, t: yy, r: 10, b: 8, keep: true };
      if (!S.n) { txt(ctx, 16, yy + 34, '还没有数据：按 单步（或 运行）。正向档看网格收敛，反演档看实现散布。', C.text); return; }
      if (gear === 0) {
        const st = S.last, X = st.ts.map(t => t / L.per);
        AM.plot(ctx, W, H, p1, [{ x: X, y: st.ts.map((t, i) => rel(st.fwd[i], st.sy[i])), color: C.cyan, label: '|数值积分 − cSymm|/闭式' },
        { x: X, y: st.ts.map((t, i) => rel(st.kub[i], st.kk[i])), color: C.purple, label: '|Kubo 端 − cKubo|/闭式' }], { xlabel: 't/周期：残差量级 = γ/ω₀=' + (gam / w0 * 100).toFixed(1) + ' %（线宽，不是约定）', y0: 0 });
        const gsc = []; for (let q = 1; q <= 20; q++) gsc.push(1e-4 * q);
        const rsx = new AM.RS({ nw: st.nw, T: TT });
        AM.plot(ctx, W, H, p2, [{ x: gsc, y: gsc.map(g => rel(rsx.corr([{ w: w0, g: g, A: 1 }], 0.2 * L.per), AM.PQ.cSymm(w0, TT, 0.2 * L.per))), color: C.red, label: '对称序残差 @t=0.2 周期' },
        { x: gsc, y: gsc.map(g => g / w0 * 0.76), color: C.amber, label: '参考线 0.76·γ/ω₀（线性）' }], { xlabel: '横轴线宽 γ：残差随 γ 线性 ⇒ 线宽是唯一来源', y0: 0 });
        return;
      }
      if (gear === 1) {
        const st = S.last, ws = st.sp.ws, lg = a => a.map(v => Math.log10(v));
        AM.plot(ctx, W, H, p1, [{ x: ws, y: lg(st.sp.st), color: C.cyan, label: 'S̃(+ω)＝2χ″/(1−e^{−βω})／π：吸收侧' },
        { x: ws, y: lg(st.sp.ast), color: C.purple, label: 'S̃(−ω)＝e^{−βω}S̃(+ω)：发射侧' },
        { x: ws, y: lg(st.sp.sym), color: C.amber, label: '对称序 χ″coth(βω/2)/π＝两者之和的一半' }], { xlabel: 'ω（纵轴 log10，跨 3 个量级才看得见）：ω₀ 处两侧差 e^{βω₀}=' + Math.exp(w0 / L.kT).toFixed(1) + '，恒等式逐点 ' + ex(st.sp.id, 1) });
        AM.plot(ctx, W, H, p2, [{ x: ws, y: ws.map(w => Math.log10(Math.exp(w / L.kT))), color: C.amber, label: 'log10 e^{βω}（细致平衡：指数的）' },
        { x: ws, y: ws.map(w => Math.log10((w / (2 * L.kT)) * AM.RS.coth(w / (2 * L.kT)))), color: C.cyan, label: 'log10(βω/2)coth(βω/2)（涨落/响应：线性的）' }], { xlabel: '横轴 ω：一个随 βω 指数、一个线性 ⇒ 别混用这两个因子（纵轴 log10）', y0: 0 });
        return;
      }
      const X = CAND;
      if (gear === 2) {
        const nrm = a => { const m = Math.max.apply(null, a.map(v => Math.abs(v))) || 1; return a.map(v => v / m); };
        const nNv = nrm(S.naive), nSh = nrm(S.shape), nTr = nrm(S.cw);
        AM.plot(ctx, W, H, p1, [{ x: X, y: nTr, color: C.amber, label: '真谱（自归一）' },
        { x: X, y: nSh, color: C.cyan, label: '非负解（自归一）' },
        { x: X, y: nNv, color: C.purple, label: '朴素反演（自归一）' }, { x: X, y: X.map(() => 0), color: C.axis, label: '0 线' }], { xlabel: 'ω：中心凹陷比 真 ' + fx(S.sepTrue, 2) + ' / 非负 ' + fx(S.sepNN, 2) + ' / 朴素 ' + fx(S.sepNv, 2) + '（>0 才算分开）', y0: 1.15 * Math.min.apply(null, nNv), y1: 1.05 });
        const sc = S.sc2 || [];
        AM.plot(ctx, W, H, p2, [{ x: sc.map(d => d.x), y: sc.map(d => d.sp), color: C.purple, label: '朴素反演凹陷比（无噪声）' },
        { x: sc.map(d => d.x), y: sc.map(() => S.sepTrue), color: C.amber, label: '真谱的凹陷比（同一条尺，与窗无关）' },
        { x: sc.map(d => d.x), y: sc.map(() => 0), color: C.axis, label: '0＝刚好分开' }], { xlabel: '横轴 Δ/(π/T)：过零点在 ' + fx(S.cross, 2) + '（Rayleigh 的 2π/T 给 2）', y0: 1.1 * Math.min.apply(null, sc.map(d => d.sp).concat([0])) });
        return;
      }
      if (gear === 3) {
        AM.plot(ctx, W, H, p1, [{ x: X, y: S.naive, color: C.purple, label: '朴素反演 (2/π)∫₀^T C cos(ωt)dt' }, { x: X, y: X.map(() => 0), color: C.axis, label: '0 线' },
        { x: X, y: S.shape, color: C.cyan, label: '非负解（同一批数据）' }], { xlabel: 'ω：负权重占比 ' + fx(S.neg * 100, 1) + ' % ⇒ ringing 是截断窗的产物', y0: 1.15 * Math.min.apply(null, S.naive), y1: 1.05 * Math.max.apply(null, S.naive.concat([1e-30])) });
        AM.plot(ctx, W, H, p2, [{ x: S.sc2.map(d => d.q), y: S.sc2.map(d => 100 * d.fr), color: C.red, label: '负权重占比 % vs 窗长（无噪声）' }], { xlabel: '横轴窗长（周期数）：加长窗压掉 ringing，代价是要等那么久', y0: 0 });
        return;
      }
      AM.plot(ctx, W, H, p1, [{ x: X, y: S.shape, color: C.cyan, label: '回收谱（' + S.n + ' 实现均值）' },
      { x: X, y: S.shape.map((v, i) => v + 3 * S.band[i]), color: C.green, label: '±3σ 实现散布' },
      { x: X, y: S.shape.map((v, i) => v - 3 * S.band[i]), color: C.green, label: '−3σ' },
      { x: X, y: S.cw.map(v => v * ((Math.max.apply(null, S.shape) || 1) / (Math.max.apply(null, S.cw) || 1))), color: C.amber, label: '真 χ″（峰值对齐到同框）' }], { xlabel: 'ω：非负解=' + fx(S.nz, 1) + '/' + NCS + ' 个格点非零 ⇒ 尖峰不是线', y0: 0 });
      const du = dual();
      AM.plot(ctx, W, H, p2, [{ x: du.map(d => d.rel), y: du.map(d => d.fw), color: C.purple, label: '回收 FWHM/真 γ vs 数据残差' }, { x: du.map(d => d.rel), y: du.map(() => 1), color: C.amber, label: '1＝读出真宽度' }], { xlabel: '先验对偶：想要"像一条线"就得让残差变大（λ 从左到右）', y0: 0 });
    }
    function draw(ctx, W, H) { strip(ctx, W, H); panels(ctx, W, H); }

    function chart(ctx, W, H) {
      const L = closes(), S = sum(), hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 10, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true }, Cc = { l: 10, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      const rsx = new AM.RS({ nw: 1500, T: TT }), b = L.beta;
      const gs = []; for (let q = 1; q <= 20; q++) gs.push(1e-4 * q);
      AM.plot(ctx, W, H, A, [{ x: gs, y: gs.map(g => rel(rsx.corr([{ w: w0, g: g, A: 1 }], 0.2 * L.per), AM.PQ.cSymm(w0, TT, 0.2 * L.per))), color: C.cyan, label: '对称序正向残差' },
      { x: gs, y: gs.map(g => rel(rsx.corr([{ w: w0, g: g, A: 1 }], 0.2 * L.per, 'K'), AM.PQ.cKubo(w0, TT, 0.2 * L.per))), color: C.purple, label: 'Kubo 端正向残差' },
      { x: gs, y: gs.map(g => g / w0 * 0.76), color: C.amber, label: '0.76·γ/ω₀ 参考线' }], { xlabel: '正向残差 vs 线宽：两条都 ∝ γ/ω₀' , y0: 0 });
      const ws2 = []; for (let i = 0; i < 40; i++) ws2.push(6e-4 + i * 3e-4);
      AM.plot(ctx, W, H, B, [{ x: ws2, y: ws2.map(w => Math.log10(Math.exp(w / L.kT))), color: C.amber, label: 'log10 e^{βω}（细致平衡）' },
      { x: ws2, y: ws2.map(w => Math.log10((w / (2 * L.kT)) * AM.RS.coth(w / (2 * L.kT)))), color: C.cyan, label: 'log10(βω/2)coth（涨落/响应）' }], { xlabel: '两个因子随 βω：指数 vs 线性（纵轴 log10，斜率差一个量级）' });
      if (S.n && gear > 1) {
        AM.plot(ctx, W, H, Cc, [{ x: MS.impls.map((v, i) => i + 1), y: MS.impls.map(f => f.fw / gam), color: C.purple, label: '回收 FWHM/真 γ' },
        { x: MS.impls.map((v, i) => i + 1), y: MS.impls.map(f => f.negFrac), color: C.red, label: '朴素负权重占比' }], { xlabel: '逐实现：均值在漂、散布在收 ⇒ 收敛看实现数', y0: 0 });
        AM.plot(ctx, W, H, D, [{ x: CAND, y: S.shape.map(v => v / ((Math.max.apply(null, S.shape)) || 1)), color: C.cyan, label: '回收谱（归一）' },
        { x: CAND, y: S.cw.map(v => v / ((Math.max.apply(null, S.cw)) || 1)), color: C.amber, label: '真谱（归一）' }], { xlabel: '回收 vs 真：形状差多少由先验说', y0: 0 });
      } else {
        const st = S.last;
        AM.plot(ctx, W, H, Cc, [{ x: LEVELS.map((v, i) => i), y: LEVELS.map((nw, i) => { const r2x = new AM.RS({ nw: nw, T: TT }); return rel(r2x.corr(truth(), 0.5 * L.per), AM.PQ.cSymm(w0, TT, 0.5 * L.per)); }), color: C.cyan, label: '对称序残差 vs ω 网格档位' },
        { x: LEVELS.map((v, i) => i), y: LEVELS.map(nw => { const r2x = new AM.RS({ nw: nw, T: TT }); return rel(r2x.corr(truth(), 0.5 * L.per, 'K'), AM.PQ.cKubo(w0, TT, 0.5 * L.per)); }), color: C.purple, label: 'Kubo 端同图' }], { xlabel: '网格加密不动残差 ⇒ 它是线宽的账，不是积分的账', y0: 0 });
        const lg10 = a => a.map(v => Math.log10(v));
        AM.plot(ctx, W, H, D, [{ x: st ? st.sp.ws : [], y: st ? lg10(st.sp.st) : [], color: C.cyan, label: 'log10 S̃(+ω) 吸收' },
        { x: st ? st.sp.ws : [], y: st ? lg10(st.sp.ast) : [], color: C.purple, label: 'log10 S̃(−ω) 发射' },
        { x: st ? st.sp.ws : [], y: st ? lg10(st.sp.sym) : [], color: C.amber, label: 'log10 对称序（两者之和的一半）' }], { xlabel: '同一支 χ″ 的三个对象：中间那条恰好夹在上下两条之间（恒等式）' });
      }
      txt(ctx, 14, hh + 16, '候选网格 ' + NCS + ' 条线、步长 ' + L.dws.toExponential(1) + '（这是分辨率之外的第二个地板）；数据 ' + L.nt + ' 个等间距时刻、Δt=' + L.dt.toFixed(1) + ' a.u.', C.text);
      txt(ctx, r2 + 18, hh + 16, S.n ? (gear <= 1 ? '权重恒等式逐点残差 ' + ex(S.last.ip, 1) + '（与线宽、网格都无关）'
        : '实现 ' + S.n + '、数据残差 ' + ex(S.rel, 2) + '、负权重 ' + fx(S.neg * 100, 1) + ' %') : '', C.text);
    }

    function metrics() {
      const L = closes(), S = sum();
      if (!S.n) return ['还没算：每按一次 单步 = ' + (gear <= 1 ? 'ω 网格加密一档（' + LEVELS[0] + '→' + LEVELS[LEVELS.length - 1] + ' 点）' : '多一个独立噪声实现（共 ' + IMPL + ' 个，相对噪声 ' + (EPS8 * 100).toFixed(0) + ' %）'),
        '正向两条恒等式：C(t)=(1/π)∫χ″coth(βω/2)cos(ωt)dω、C_K(t)=(2/π)∫χ″/(βω)cos(ωt)dω；反演能依赖的只有窗 T、非负、先验 λ',
        '本站不报"从 C(t) 提取的绝对线宽"：那是先验的产物（档 4 把这条对偶画出来）',
        gear <= 1 ? '本档的账：残差应从线宽 γ/ω₀ 来，随 ω 网格加密不涨' : '本档的账：误差棒是实现间散布，不是拟合残差'];
      const rows = {
        0: () => ['正向对表（ω 网格 ' + S.last.nw + ' 点）：对称序那条对 17 章闭式 cSymm 的最大逐点相对差 = ' + ex(maxAbs(S.last.ts.map((t, i) => rel(S.last.fwd[i], S.last.sy[i]))), 2) + '；Kubo 端对 cKubo = ' + ex(maxAbs(S.last.ts.map((t, i) => rel(S.last.kub[i], S.last.kk[i]))), 2) + '（t/周期 ≤ 0.3；再往后相位累积会把线宽账放大）',
          '这条残差属线宽不属约定：右框扫 γ 给直线（斜率 1），而频率空间的权重恒等式逐点 ' + ex(S.last.ip, 1) + '——网格加密到 ' + LEVELS[LEVELS.length - 1] + ' 点也动不了它（下图左：残差随网格档位不降）',
          '同一支线的两个 t=0 值：涨落 C(0)=' + fx(S.last.fwd[0], 3) + ' 对响应 C_K(0)=' + fx(S.last.kub[0], 3) + ' ⇒ 比 ' + fx(S.last.fwd[0] / S.last.kub[0], 3) + '，闭式因子 (βω₀/2)coth(βω₀/2)=' + fx(L.fdt, 3) + '（βω₀=' + (w0 / L.kT).toFixed(2) + '）',
          '读法：正向是恒等式、不是近似；难的是反过来——同一批 C(t) 里"读出"χ″ 要过的是窗与先验那一关（下面三档）'],
        1: () => ['细致平衡讲的是“非对称序”谱 S̃(ω)=(2/π)χ″/(1−e^{−βω}) ⇒ S̃(−ω)=e^{−βω}S̃(+ω)：本页 ω₀ 处两侧差 ' + Math.exp(w0 / L.kT).toFixed(1) + ' 倍（βω₀=' + (w0 / L.kT).toFixed(2) + '），左框纵轴走 log10，否则发射侧根本画不出来',
          '把 e^{−βω} 乘到“对称序谱”上是本站第一版写错的地方：对称序权重 χ″coth(βω/2)/π 恰是上面两者的平均（奇×奇＝偶）⇒ 它是偶函数、不服从细致平衡；本页逐点查 (S̃₊+S̃₋)/2÷对称序 = 1 到 ' + ex(S.last.sp.id, 1),
          '两个常混的因子画在右框：e^{βω} 随 βω 指数、(βω/2)coth(βω/2) 线性（ω₀ 处 ' + fx(L.fdt, 3) + '，就是 17 章实测涨落/响应比 4.30±2.90 对的那个）⇒ 谱版本与振幅版本别混',
          '读法：χ″ 奇 ⇒ 三个对象一次性决定，无需近似；低温高频端发射侧塌到 e^{−βω} 量级 ⇒ "看不见 anti-Stokes 细节"不是分辨率不够，是玻尔兹曼因子——第 15 章反/自 Stokes 强度比的谱版本'],
        2: () => ['窗长 T=' + ((L.nt - 1) * L.dt).toExponential(3) + ' a.u.（' + nPer + ' 个振荡周期、每周期 ' + PTS + ' 点）⇒ 分辨率地板 π/T=' + L.floor.toExponential(2) + '；双峰间距 Δ=' + (ddK() * L.dws).toExponential(2) + '＝' + ddK() + ' 个候选格（Δ/(π/T)=' + fx(ddK() * L.dws / L.floor, 2) + '、Δ/γ=' + fx(ddK() * L.dws / gam, 2) + '）',
          '一把尺量三条曲线（中心格相对两肩的凹陷比，>0 才算分开）：真谱 ' + fx(S.sepTrue, 3) + '；非负解 ' + fx(S.sepNN, 3) + ' ± ' + p3(S.sepNNe, 3) + '（' + Math.round(S.splitNN * IMPL) + '/' + IMPL + ' 个实现分开）；朴素反演 ' + fx(S.sepNv, 3) + ' ± ' + p3(S.sepNve, 3) + '（' + Math.round(S.splitNv * IMPL) + '/' + IMPL + '）',
          (S.sepNv > 0 ? '两条反演都分开了 ⇒ 窗长这一关过了；' : (S.sepNN > 0 ? '判决：朴素反演分不开（凹陷 ' + fx(S.sepNv, 3) + '）而非负拟合分开了（' + fx(S.sepNN, 3) + '）⇒ 多出来的那一分不是窗给的分辨率，是把"只有这两条线、且非负"的模型借给数据的收益；' : '两条都分不开 ⇒ 现在还在地板下面；')) + (S.sepTrue > 0 ? '真谱本身是双峰（凹陷 ' + fx(S.sepTrue, 3) + '）⇒ 问的确实是"能不能分开"' : '真谱自己都还是单个鼓包（凹陷 ' + fx(S.sepTrue, 3) + '，Δ/γ=' + fx(ddK() * L.dws / gam, 2) + '）⇒ 这一档问的不是分辨率，是"别把拟合的裂口读成谱的裂口"'),
          '把窗从 ' + S.sc2[0].q + ' 个周期拉到 ' + S.sc2[S.sc2.length - 1].q + ' 个（右框、无噪声、同一把尺）：朴素反演的凹陷比在 Δ/(π/T)=' + fx(S.cross, 2) + ' 处过零，而截断窗的 Rayleigh 判据 ΔT>2π 给的正是 2 ⇒ 地板是给朴素反演的；本档数据残差 ' + ex(S.rel, 2) + ' ± ' + q3(S.rele, 1) + '（λ=' + (lam === 0 ? '0' : lam.toExponential(1)) + '、候选 ' + NCS + ' 条线、每周期 ' + PTS + ' 点）不随实现数归零 ⇒ 那是候选网格与求解器的地板，印出来而不是藏起来'],
        3: () => ['不做非负约束：截断余弦反演 S(ω)=(2/π)∫₀^T C(t)cos(ωt)dt 的负权重占比 = ' + fx(S.neg * 100, 1) + ' % ± ' + q3(S.nege, 1) + '（' + S.n + ' 个实现；噪声只有 ' + (EPS8 * 100).toFixed(0) + ' %）',
          '右框是同一个真谱在不同窗长下的无噪声占比：窗从 ' + S.sc2[0].q + ' 个周期（占比 ' + fx(100 * S.sc2[0].fr, 1) + ' %）拉到 ' + S.sc2[S.sc2.length - 1].q + ' 个（占比 ' + fx(100 * S.sc2[S.sc2.length - 1].fr, 1) + ' %）⇒ ringing 属于截断窗，不属于数据也不属于求解器；本档只采到 ' + nPer + ' 个周期',
          '同一批数据的非负解（单线）：FWHM ' + ex(S.fw, 2) + ' vs 真 γ ' + gam.toExponential(2) + '、重心偏 ' + ex(Math.abs(S.cen / w0 - 1), 2) + '（3σ ' + q3(S.cene, 1) + '）⇒ 负瓣压掉了，但"宽度"这一栏在无先验时读不出来（' + fx(S.nz, 1) + '/' + NCS + ' 个格点非零）',
          '这一档的判决：把负瓣读成"谱里有负强度"就是这一层最容易的错；它也不能被读成"噪声太大"——这里噪声只有 1 %'],
        4: () => { const D = dual() || [];
          return ['量具自检（单线、窗 ' + nPer + ' 个周期）：分辨率地板 π/T=' + L.floor.toExponential(2) + ' 对线宽 γ=' + gam.toExponential(2) + ' ⇒ 比 ' + fx(L.floor / gam, 2) + (L.floor > gam ? '：窗比线还宽，宽度这一栏原理上就读不出来（要拖到 ' + Math.ceil(Math.PI / (gam * L.per)) + ' 个周期以上才谈得上"读出 γ"），此时下面 λ 的账读的是窗不是线' : '：窗比线窄 ⇒ 下面 λ 与残差的对账才是在比谁给宽度'),
          '先验对偶（右框把 λ 从 ' + ex(D[1] ? D[1].lm : NaN, 1) + ' 扫到 ' + ex(D[D.length - 1] ? D[D.length - 1].lm : NaN, 1) + '）：本档 λ=' + (lam === 0 ? '0' : lam.toExponential(1)) + ' ⇒ 回收 FWHM/真 γ = ' + fx(S.fw / gam, 2) + '、数据残差 ' + ex(S.rel, 2) + '、' + fx(S.nz, 1) + '/' + NCS + ' 个格点非零 ⇒ 非负约束只给稀疏尖峰，想要"像一条线"就得请先验进场，而先验是要还的（残差跟着涨）',
          '同一批数据、噪声 ' + (EPS8 * 100).toFixed(0) + ' %：回收重心只偏 ' + ex(Math.abs(S.cen / w0 - 1), 2) + '（3σ ' + q3(S.cene, 1) + '）⇒ 限制回收的是窗与先验，不是噪声——这才是"解析延拓病态"的准确含义',
          '所以本章不报绝对线宽、不报"从 C(t) 提取的谱"：报同一批数据在三件依赖（T、非负、λ）下各自的答案，以及它们互相矛盾的量级']; },
      };
      return rows[gear]();
    }

    build();
    return { set, step, draw, chart, metrics };
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'w') w0 = W0_8(v);
      else if (id === 'gw') gam = 1e-4 + v * 2e-5;
      else if (id === 'nt') nPer = Math.max(2, Math.round(v));
      else if (id === 'dd') dd = v;
      else if (id === 'lm') lam = v / 10000;
      else if (id === 'T') TT = v;
      build();
    }
    function step() { if (!MS.done) tick(); }
  }
});
