/* 第 19 章：虚时数据 → 实轴谱，解析延拓到底值几个数。
   18 章把"从实时间关联回到谱"的三件依赖量清楚了，但它用的数据是 C(t) 本身。真实的虚时路径积分／量子蒙特卡洛
   交出来的不是 C(t)，而是一组 **Matsubara 点** G(iν_m)，ν_m=2πm k_BT——要拿谱必须过解析延拓这一关。四条约定全部由探针钉死：
     正向 χ(iν) = (2/π)∫₀^∞ ω χ″(ω)/(ω²+ν²)dω，闭式对 1/(ω₀²+ν²+γν)。残差与 nw、dw 都无关，它属 ω 网格的**低频截止**
           （严格 ∝ wmin：比值 2.5 拖 wmin ⇒ 残差比也是 2.5）；补回解析项 (2/π)γ·wmin/ω₀⁴ 之后 1.32e-5 → 1.11e-7
     病态有单位 = 核 K 的奇异值谱：2.5e-1、4.3e-2、4.4e-3、2.9e-4……每格约掉一个量级，32 个点的有效秩只有 6
           （T=80 K 给 9、900 K 给 4、1800 K 给 3），M>6 就饱和 ⇒ "多问点"不增加信息
     求解 = 乘性 EM（核与数据都非负 ⇒ 合法；18 章那条"C(t) 过零不许喂乘性迭代"的反面）。先验有名字：迭代数 + 默认模型
           无噪声下 FWHM/真 在 30 步是 13.32（平坦默认模型）对 3.86（γ×8 的宽线默认模型），10000 步收到 2.80 对 2.52；
           而峰位（argmax）同格、质心比 1.00087、质量比 0.99993 全程不随旋钮动、χ_rms 到 2.17e-3 ⇒ 延拓不是全废，是只废宽度
     判决性对照：真宽度从 ×0.25 拖到 ×4（16 倍），读数只从 5.36 走到 6.08（1.13 倍）⇒ 斜率 0.05，报线宽必须先报旋钮
   末尾补 18 章明说没量那格：实时间非负约束值约 1.69 倍窗长（凹陷比过零 Δ/(π/T)=1.01 对朴素的 1.71）。 */

const GM19 = ['虚时数据值几个数：σ 谱与有效秩', 'EM 的两个先验旋钮：迭代数与默认模型', '真宽度差 16 倍，读数差几倍', '补 18 章那格：非负约束值两倍窗长', '低频端才是命门：wmin 与 tanh(βω/2)'];
const KB9 = 3.16681e-6;                                     /* k_B (Ha/K)，与 15–18 章同一套号 */
const NA9 = 56, A9 = 1.2e-3, B9 = 1.6e-2;                   /* 候选线网格（绝对；线频吸附到格点，18 章那条规矩照搬） */
const DA9 = (B9 - A9) / NA9;
const GR9 = Array.from({ length: NA9 }, (v, j) => A9 + (j + 0.5) * DA9);
const snap9 = w => GR9[Math.max(0, Math.min(NA9 - 1, Math.round((w - A9) / DA9 - 0.5)))];
const W09 = v => snap9(2e-3 + v * 2e-4);
const MS9 = [1, 2, 4, 8, 16, 32];                                    /* 档 0：Matsubara 点数阶梯 */
const IT9 = [1, 3, 10, 30, 100, 300, 1000, 3000, 10000];              /* 档 1：EM 迭代数阶梯（它就是先验强度；上限受最慢机器的单击预算约束） */
const GY9 = [0.25, 0.5, 1, 2, 4];                                    /* 档 2：真宽度倍率阶梯 */
const NP9 = [2, 3, 4, 5, 6, 8, 10, 12];                              /* 档 3：实时间窗长（振荡周期数） */
const WM9 = [2e-4, 1e-4, 5e-5, 2e-5, 1e-5, 5e-6, 2e-6];              /* 档 4：ω 网格低端截止 */

AM.register(19, {
  eyebrow: '第 19 章 · 解析延拓：虚时数据值几个数',
  title: '从 Matsubara 点回到 χ″：有效秩 6、两个先验旋钮、真宽度差 16 倍读数只差 1.13 倍',
  intro: '第 18 章的数据是 C(t) 本身；虚时路径积分与量子蒙特卡洛交出来的是一组 <b>Matsubara 点</b> G(iν_m)，ν_m=2πm k_BT——要拿谱必须过解析延拓。这一章把那一关做成可查的账，四条结论全部逐点量过。<b>正向仍是恒等式</b>：χ(iν)=(2/π)∫ωχ″/(ω²+ν²)dω 对闭式 1/(ω₀²+ν²+γν) 的残差与 nw、dw 都无关，因为它属<b>低频截止</b>：把 wmin 拖 2.5 倍，残差也拖 2.5 倍（严格一次方），补回解析项 (2/π)γ·wmin/ω₀⁴ 之后从 <b>1.32×10⁻⁵</b> 降到 <b>1.11×10⁻⁷</b>。<b>病态有单位</b>：核的奇异值比是 2.5×10⁻¹、4.3×10⁻²、4.4×10⁻³、2.9×10⁻⁴……每格约掉一个量级，32 个点在 1e-6 判据下的有效秩只有 <b>6</b>（T=80 K 给 9、900 K 给 4）——从 M=1 加到 M=32 只换来 5 个可分辨方向。<b>求解用乘性 EM</b>（核与数据都非负，正好是 18 章"C(t) 过零 ⇒ 不许喂乘性迭代"那条的反面），于是先验有名字：<b>迭代数</b>与<b>默认模型</b>。无噪声下回收 FWHM/真宽度在 30 步是 <b>13.32 对 3.86</b>（平坦默认模型 对 γ×8 的宽线默认模型），走到 10000 步收在 <b>2.80 对 2.52</b>；而同一个解的峰位（argmax 与质心）偏 <b>0.00e+0</b>／<b>1.00087</b>、质量比 <b>0.99993</b>、数据失配 <b>2.17×10⁻³</b> 全程不随旋钮动——延拓不是全废，<b>是只废宽度</b>。最狠的一条是判决性对照：把真宽度从 ×0.25 拖到 ×4（16 倍），读数只从 5.36 走到 6.08（<b>1.13 倍</b>，斜率 0.05）⇒ 报"提取的线宽"等于报旋钮设置。最后补上第 18 章明写没量那格：实时间一侧非负约束确实<b>值约 1.69 倍窗长</b>（凹陷比过零 Δ/(π/T)=1.01，朴素反演要 1.71）。',
  demo: '解析延拓工作台：有效秩、EM 的两个先验旋钮、宽度对照、超分辨与低频命门',
  caption: '上横条是本档的自变量阶梯（Matsubara 点数／EM 迭代数／真宽度倍率／实时间窗长／ω 网格低端截止），每按一次 单步 前进一格并把那一格算完，右端印 ω₀／γ／βω₀／M／迭代数／噪声。下左主框：档 0＝log10(σ_k/σ_0) 随 k；档 1＝回收 FWHM/真 随迭代数（两种默认模型两条）与 1 那条参考线；档 2＝读出 FWHM/真 随真宽度倍率（真值倍率线并排）；档 3＝两把尺分开的实现比例随 Δ/(π/T)；档 4＝χ(i0) 相对残差随 wmin（双对数，附 ∝wmin 参考线）与补回解析项之后。右框：有效秩随 M／χ_rms 与 KL 的对偶／峰位偏移与失配／真谱自己的凹陷比／1/tanh(βω/2) 随 ω（整段候选网格）。下图四格：σ 谱与 1e-6 判据、EM 阶梯上的宽度与峰位、当前阶梯实测点、虚时数据 G(iν) 的闭式形状。四条读数自带阶梯位置与旋钮名。',
  steps: 1,
  formats: {
    mod: v => GM19[Math.max(0, Math.min(4, Math.round(v)))],
    w: v => '线频 ω₀=' + W09(v).toFixed(5) + ' a.u.（吸附到候选格）＝' + (W09(v) / KB9).toFixed(0) + ' K 的能量',
    gam: v => '真线宽 γ=' + (1e-4 + v * 2e-5).toFixed(5) + '（FWHM=2γ；档 2 拿它当被试量）',
    M: v => 'Matsubara 点数 M=' + Math.round(v) + '（ν_m=2πm k_BT；m=0 那一点就是静态磁化率）',
    it: v => 'EM 迭代数=' + IT9[Math.max(0, Math.min(IT9.length - 1, Math.round(v)))] + '（它就是先验强度：早停＝平滑）',
    ns: v => '相对噪声 ' + Math.round(v) + ' %（作用在 G(iν) 上，不是作用在 C(t) 上）',
    T: v => 'T=' + Math.round(v) + ' K（k_BT=' + (v * KB9).toExponential(2) + ' Ha；βω₀ 决定虚时点铺得多密）'
  },
  lesson: "\n<h2>为什么虚时数据要单独一章</h2>" +
    "<p>第 18 章的输入是 C(t)——好像我们手里真有一条实时间的关联曲线。可站里 16／17 章那台珠子盒子给出的是<b>虚时</b>的东西：费曼–弗莱迪森（Feynman–弗莱迪森）格点在 0…βħ 上，量到的是 G(iν_m) 一组离散点。要把谱拿出来，中间隔着解析延拓这一步，而这一步<b>不是数值难题，是信息难题</b>。本章把它换成四个可查的数。</p>" +
    "<div class=\"formula\">正向　χ(iν) = (2/π)∫₀^∞ ω χ″(ω)/(ω²+ν²)dω　——本页对闭式 1/(ω₀²+ν²+γν)，残差 1.32×10⁻⁵ 且只随 wmin 一次方变化，补回解析项后 1.11×10⁻⁷<br>病态　核 K 的奇异值比 σ_k/σ_0 = 2.5×10⁻¹、4.3×10⁻²、4.4×10⁻³、2.9×10⁻⁴… ⇒ 1e-6 判据下有效秩 6（32 个点）<br>求解　乘性 EM：S_j ← S_j·[Σ_m K_mj y_m/(KS)_m]/Σ_m K_mj　——核与数据都非负才合法（与 18 章那条反面成对）<br>先验　两个旋钮：<b>迭代数</b>（早停＝平滑）与<b>默认模型</b> M₀；本站每次读数都连着它们一起报</div>" +
    "<p>四档各查一件，裁判写在最后一列：</p>" +
    "<table class=\"nums\"><thead><tr><th>本档</th><td>本页实测（ω₀=6.09×10⁻³、γ=3.80×10⁻⁴、T=300 K、噪声 0 %）</td><td>裁判</td></tr></thead><tbody>" +
    "<tr><th>0 值几个数</th><td>从 M=1（秩 1）加到 M=32 只到秩 <b>6</b>；T=900 K 同一批点数秩 <b>4</b></td><td>σ 谱每格掉一个量级；秩由核给，不由点数给</td></tr>" +
    "<tr><th>1 两个旋钮</th><td>30 步回收 FWHM/真 = <b>13.32</b>（平坦默认模型）对 <b>3.86</b>（γ×8 宽线默认模型）；10000 步收到 <b>2.80</b> 对 <b>2.52</b></td><td>同一个数据、两个宽度 ⇒ 宽度这一栏有两个主人，数据不在其中</td></tr>" +
    "<tr><th>1 其余两栏</th><td>峰位（argmax 与质心）偏 <b>0.00e+0</b>／<b>1.00087</b>、质量比 <b>0.99993</b>、χ_rms=2.17×10⁻³、KL(解‖默认)=1.356</td><td>延拓废的是<b>宽度</b>这一条方向，不是整个谱——这句话必须有数支撑，否则就是口号</td></tr>" +
    "<tr><th>2 判决性对照</th><td>真宽度从 ×0.25 拖到 ×4（16 倍）⇒ 读数从 5.36 到 6.08，只差 <b>1.13 倍</b>；斜率 Δln读数/Δln真值 = <b>0.05</b></td><td>斜率 1＝认得出、0＝完全认不出。报线宽而不报旋钮，等于把 0.05 当 1 用</td></tr>" +
    "<tr><th>3 超分辨（补 18 章）</th><td>实时间：非负解在 Δ/(π/T)=<b>1.01</b> 起常分开，朴素反演要到 <b>1.71</b> ⇒ 值 <b>1.69</b> 倍窗长；真谱自己的凹陷比 0.759（确实双峰）</td><td>与 18 章同一把尺（中心凹陷比），反面控制同框：真谱单峰时任何“分开”都要读成假裂口</td></tr>" +
    "<tr><th>4 低频命门</th><td>χ(i0)=1/ω₀²=2.70×10⁴ 的权重全在 ω→0；把对称序除回损失谱要乘 tanh(βω/2) ⇒ 候选网格低端代价 1/<b>1.79</b>，ω₀ 处 1/1.00</td><td>延拓最贵的一格恰好落在最难的一段上；与 17 章“时间域只差一个因子只对窄线成立”同族</td></tr></tbody></table>" +
    "\n<h2>这一章能带走的一条纪律</h2>" +
    "<p>解析延拓的正确报告方式不是“我们用了 MaxEnt／MEM，收敛到 χ²=ν”，而是<b>把两个先验旋钮摆到台面上</b>：同一个数据换默认模型，宽度从 2.52 走到 2.80；把 EM 从 10000 步退到 30 步，宽度从 2.80 走到 13.32。这两段路都是<b>算法内的自由</b>，不是数据的意见。所以本站在第 18、19 两章都拒绝给出“提取的绝对线宽”，只给出“同一批数据在不同旋钮下的答案，以及它们互相矛盾的量级”。反过来，峰位、强度、总权重这三样在全部旋钮下纹丝不动（0.00e+0、0.99993），它们才是数据的结论——<b>能报什么不能报什么，由这组对照决定，不由方法的口碑决定</b>。</p>" +
    "\n<h2>仍未做</h2>" +
    "<p>① Padé／最大熵的完整贝叶斯版本（α 的 Evidence 判据、默认模型的指数族选择）本站不做，只做“旋钮能走多远”；② 虚时数据由有限 P 颗珠子给出时，Matsubara 点本身带 1/P² 的格点化亏缺（16 章那本账），本章把数据当精确输入，两层误差叠加没量；③ 实时间一侧的流–流关联与 instanton 前置因子（第 10 章旧账）依旧欠着；④ 超分辨的极限只量到“两把尺的过零差”，非负拟合在地板以下还能不能给出<b>正确位置</b>的两条线，没查。</p>",
  sim(cfg, api) {
    const C = AM.colors;
    let gear = Math.max(0, Math.min(4, Math.round(cfg.mod === undefined ? 0 : cfg.mod)));
    let w0 = W09(cfg.w === undefined ? 21 : cfg.w);
    let gam = 1e-4 + (cfg.gam === undefined ? 14 : cfg.gam) * 2e-5;
    let M = Math.max(1, Math.round(cfg.M === undefined ? 16 : cfg.M));
    let it = Math.max(0, Math.min(IT9.length - 1, Math.round(cfg.it === undefined ? 5 : cfg.it)));
    let eps = (cfg.ns === undefined ? 0 : cfg.ns) / 100;
    let TT = cfg.T === undefined ? 300 : cfg.T;
    const CAND = GR9, DW = DA9;

    const mean = a => a.length ? a.reduce((x, y) => x + y, 0) / a.length : NaN;
    const maxAbs = a => a.reduce((s, x) => Math.max(s, Math.abs(x)), 0);
    const ex = (v, d) => isFinite(v) ? v.toExponential(d) : '—';
    const fx = (v, d) => isFinite(v) ? v.toFixed(d) : '—';
    const lg = a => a.map(v => Math.log10(Math.max(1e-300, v)));
    const wOr = v => isFinite(v) ? v.toFixed(2) : '还没有峰';        /* 浅 EM 的解还铺满整段网格 ⇒ 半高宽无从谈起，明说不等于 0 */
    const txt = (ctx, x, y, s, col, al) => { ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = col || C.text; ctx.textAlign = al || 'left'; ctx.textBaseline = 'top'; ctx.fillText(s, x, y); };
    const ICEN = () => Math.round((w0 - A9) / DW - 0.5);
    const lore = (w, g) => g * w / ((w0 * w0 - w * w) ** 2 + g * g * w * w);
    const normTo = (a, tot) => { const s = a.reduce((x, y) => x + y, 0) || 1; return a.map(v => v / s * tot); };
    const sum6 = a => a.reduce((x, y) => x + y, 0) / 6;
    /* 数据与模型共用同一个算子（K·χ″(格点)）⇒ 残差地板里不混基失配（18 章那条规矩）。
       "格点表示 vs 连续闭式"的差是另一笔账，单独量出来印在档 0（候选网格那块地板）。 */
    function repErr(g, q) {
      const K = AM.RS.matK(TT, q, CAND, DW), nu = AM.RS.mats(TT, q), s = CAND.map(w => lore(w, g));
      let e = 0;
      for (let i = 0; i < q; i++) { let a = 0; for (let j = 0; j < NA9; j++) a += K[i][j] * s[j]; e = Math.max(e, Math.abs(a * (w0 * w0 + nu[i] * nu[i] + gam * nu[i]) - 1)); }
      return e; }
    function gOf(mm, g, q, seed) {
      const r = AM.rng(seed), K = AM.RS.matK(TT, q, CAND, DW), s = CAND.map(w => lore(w, g));
      const y = K.map(row => { let a = 0; for (let j = 0; j < NA9; j++) a += row[j] * s[j]; return a; });
      if (!eps) return y;
      return y.map(v => { const u = Math.max(1e-12, r.u()), q2 = r.u(); return v * (1 + eps * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * q2)); }); }
    function diag(S, K, y, M0) {
      const n = K.length, m = S.length; let r = 0;
      for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < m; j++) s += K[i][j] * S[j]; r += ((s - y[i]) / Math.max(1e-300, y[i])) ** 2; }
      let tot = 0, mx = 0, ia = 0; for (let j = 0; j < m; j++) { tot += S[j]; if (S[j] > mx) { mx = S[j]; ia = j; } }
      let kl = 0; const tm = M0.reduce((a, b) => a + b, 0) || 1;
      for (let j = 0; j < m; j++) { const p = S[j] / tot, q = M0[j] / tm; if (p > 0 && q > 0) kl += p * Math.log(p / q); }
      return { rms: Math.sqrt(r / n), kl: kl, peak: CAND[ia], dev: Math.abs(CAND[ia] / w0 - 1), fw: AM.RS.fwhm(Array.from(S), CAND), mass: tot }; }
    function solve(q, g, def, seed) {                       /* EM 一遍：默认模型 def='flat'|'wide' */
      const K = AM.RS.matK(TT, M, CAND, DW), y = gOf(M, g, M, seed), tot = sum6(y);
      const M0 = normTo(def === 'wide' ? CAND.map(w => lore(w, 8 * gam)) : CAND.map(() => 1), tot);
      return diag(AM.RS.em(K, y, M0, q), K, y, M0); }

    let CL = null, MS = null;
    function key() { return [gear, w0.toFixed(5), gam.toFixed(5), M, it, eps.toFixed(4), TT].join('|'); }
    function closes() {
      if (CL && CL.key === key()) return CL;
      CL = { key: key(), nu: AM.RS.mats(TT, M), kT: TT * KB9, beta: 1 / (TT * KB9), curve: null };
      return CL; }
    /* EM 阶梯（图 B 用，一次算好缓存）：只走平坦默认模型，增量续跑 ⇒ 总代价＝最深那一档的步数 */
    function emCurve() {
      const L = closes(); if (L.curve) return L.curve;
      const K = AM.RS.matK(TT, M, CAND, DW), y = gOf(M, gam, M, 707), M0 = normTo(CAND.map(() => 1), sum6(y));
      const acc = Float64Array.from(M0); let done = 0; const out = [];
      for (const q of [1, 10, 100, 1000, 3000, 10000]) { AM.RS.emStep(K, y, acc, q - done); done = q; out.push({ q: q, d: diag(acc, K, y, M0) }); }
      L.curve = out; return out; }
    function build() { CL = null; closes(); MS = { lvl: 0, rows: [], done: false }; }

    function tick() {
      const L = closes();
      if (gear === 0) {                                     /* 点数阶梯：σ 谱与有效秩 */
        const q = MS9[Math.min(MS.lvl, MS9.length - 1)], K = AM.RS.matK(TT, q, CAND, DW), sv = AM.RS.svOf(K);
        const y = gOf(q, gam, q, 5150), M0 = normTo(CAND.map(() => 1), sum6(y));
        const d = diag(AM.RS.em(K, y, M0, IT9[it]), K, y, M0);
        MS.rows.push({ M: q, sv: sv.slice(0, 12), rank: AM.RS.rankOf(sv), rms: d.rms, fw: d.fw, dev: d.dev });
        MS.lvl++; if (MS.lvl >= MS9.length) MS.done = true; return; }
      if (gear === 1) {                                     /* 迭代数阶梯：两条 EM 状态各自续跑（每击只补两档之间的步数） */
        if (!MS.acc) {
          const K = AM.RS.matK(TT, M, CAND, DW), y = gOf(M, gam, M, 707), tot = sum6(y);
          MS.acc = { K: K, y: y, fa: normTo(CAND.map(() => 1), tot), wa: normTo(CAND.map(w => lore(w, 8 * gam)), tot), done: 0 };
          MS.acc.A = Float64Array.from(MS.acc.fa); MS.acc.B = Float64Array.from(MS.acc.wa); }
        const Q = MS.acc, q = IT9[Math.min(MS.lvl, IT9.length - 1)], n = Math.max(0, q - Q.done);
        AM.RS.emStep(Q.K, Q.y, Q.A, n); AM.RS.emStep(Q.K, Q.y, Q.B, n); Q.done = q;
        MS.rows.push({ q: q, a: diag(Q.A, Q.K, Q.y, Q.fa), b: diag(Q.B, Q.K, Q.y, Q.wa) });
        MS.lvl++; if (MS.lvl >= IT9.length) MS.done = true; return; }
      if (gear === 2) {                                     /* 真宽度倍率阶梯 */
        const q = GY9[Math.min(MS.lvl, GY9.length - 1)];
        MS.rows.push({ g: q, d: solve(IT9[it], gam * q, 'flat', 9090) });
        MS.lvl++; if (MS.lvl >= GY9.length) MS.done = true; return; }
      if (gear === 3) {                                     /* 实时间窗长阶梯：两把尺的凹陷比 */
        const rs = new AM.RS({ nw: 1200, T: TT }), per = 2 * Math.PI / w0, dt = per / 12, cells = 4, dd = cells * DW;
        const q = NP9[Math.min(MS.lvl, NP9.length - 1)], nt = q * 12, ts = [];
        for (let i = 0; i < nt; i++) ts.push(i * dt);
        const ln = [{ w: w0 - dd / 2, g: gam, A: 1 }, { w: w0 + dd / 2, g: gam, A: 1 }];
        const spAt = arr => { const h = cells / 2, i = ICEN(), sh = Math.min(arr[i - h], arr[i + h]); return sh > 0 ? 1 - arr[i] / sh : NaN; };
        const y0 = ts.map(t => rs.corr(ln, t)), A = rs.design(ts, CAND, gam), r = AM.rng(31 + q * 977);
        let nN = 0, nV = 0;
        for (let t = 0; t < 3; t++) {
          const y = y0.map(v => { const u = Math.max(1e-12, r.u()), w = r.u(); return v * (1 + eps * Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * w)); });
          if (spAt(Array.from(AM.RS.solveNN(A, y, 150, 0))) > 0) nN++;
          if (spAt(AM.RS.naive(ts, y, CAND)) > 0) nV++; }
        const tru = CAND.map(w => AM.RS.lore(w, ln[0].w, gam) + AM.RS.lore(w, ln[1].w, gam));
        MS.rows.push({ q: q, x: dd / (Math.PI / ((nt - 1) * dt)), nN: nN, nV: nV, sepT: spAt(tru), dgr: dd / gam, delta: dd });
        MS.lvl++; if (MS.lvl >= NP9.length) MS.done = true; return; }
      /* 档 4：ω 网格低端截止阶梯（正向 KK 的残差归给谁） */
      const q = WM9[Math.min(MS.lvl, WM9.length - 1)], nw = Math.min(160000, Math.round((0.3 - q) / 3.9e-6));
      const rs = new AM.RS({ nw: nw, wmin: q, wmax: 0.3, T: TT });
      let s0 = 0; for (const w of rs.ws) s0 += (2 / Math.PI) * lore(w, gam) / w * rs.dw;
      const fix = s0 + AM.RS.kkTailLo(w0, gam, q);
      MS.rows.push({ wmin: q, raw: Math.abs(s0 * w0 * w0 - 1), fix: Math.abs(fix * w0 * w0 - 1), nw: nw, dw: rs.dw,
        th: 1 / Math.tanh(rs.beta * A9 / 2), th0: 1 / Math.tanh(rs.beta * w0 / 2), chi0: 1 / (w0 * w0) });
      MS.lvl++; if (MS.lvl >= WM9.length) MS.done = true;
    }
    function sum() { const L = closes(); return { L: L, n: MS.rows.length, rows: MS.rows }; }

    function strip(ctx, W, H) {
      AM.frame(ctx, W, H, { l: 10, t: 8, r: 10, b: H - 112 });
      const L = closes(), S = sum(), y = 58, x0 = 26, x1 = W - 34;
      txt(ctx, 14, 12, gear <= 2 ? '上横条：虚时的账——数据是 G(iν_m)，能依赖的是核的条件数、EM 的迭代数与默认模型（每按一次 单步 走一阶梯）'
        : (gear === 3 ? '上横条：实时时间的账——非负约束到底值几倍窗长（18 章明说没量那格）' : '上横条：低频端的账——χ(i0) 的权重全在 ω→0，延拓最贵的一格正好最难'), C.amber);
      const lad = gear === 0 ? MS9 : gear === 1 ? IT9 : gear === 2 ? GY9 : gear === 3 ? NP9 : WM9;
      ctx.strokeStyle = C.axis; ctx.beginPath(); ctx.moveTo(x0, y + 24); ctx.lineTo(x1, y + 24); ctx.stroke();
      for (let i = 0; i < lad.length; i++) { const x = x0 + (x1 - x0) * i / (lad.length - 1); ctx.beginPath(); ctx.moveTo(x, y + 20); ctx.lineTo(x, y + 28); ctx.stroke();
        if (i % (gear === 1 ? 3 : 1) === 0 || i === lad.length - 1) txt(ctx, x - 22, y + 31, String(lad[i]), i < S.n ? C.amber : C.text); }
      txt(ctx, x0, y - 40, S.n >= lad.length ? '本档算到底了（再按 单步 不改变；拖滑块重来）' : '每按一次 单步 = 阶梯前进一格（已算 ' + S.n + '/' + lad.length + '）', C.text);
      txt(ctx, x1, 12, 'ω₀=' + w0.toExponential(2) + '、γ=' + gam.toExponential(2) + '（γ/ω₀=' + (gam / w0 * 100).toFixed(1) + ' %）｜T=' + TT + ' K、βω₀=' + (w0 / L.kT).toFixed(2) + '｜M=' + M + '、EM=' + IT9[it] + ' 步、噪声 ' + (eps * 100).toFixed(0) + ' %', C.text, 'right');
    }
    function panels(ctx, W, H) {
      const yy = 122, S = sum(), split = Math.round(W * 0.55);
      const p1 = { l: 10, t: yy, r: W - split + 6, b: 8, keep: true }, p2 = { l: split + 14, t: yy, r: 10, b: 8, keep: true };
      if (!S.n) { txt(ctx, 16, yy + 34, '还没有数据：按 单步（或 运行）。阶梯见上横条。', C.text); return; }
      if (gear === 0) {
        const r = S.rows[S.n - 1], ks = r.sv.map((v, i) => i);
        AM.plot(ctx, W, H, p1, [{ x: ks, y: lg(r.sv.map(v => v / r.sv[0])), color: C.cyan, label: 'log10 σ_k/σ_0（M=' + r.M + '）' },
        { x: ks, y: r.sv.map(() => -6), color: C.amber, label: '判据线 1e-6（以下问不出东西）' }], { xlabel: 'k（候选格）：斜率≈每格一个量级 ⇒ 有效秩 ' + r.rank, y0: -10 });
        AM.plot(ctx, W, H, p2, [{ x: S.rows.map(q => q.M), y: S.rows.map(q => q.rank), color: C.cyan, label: '有效秩' },
        { x: S.rows.map(q => q.M), y: S.rows.map(q => q.M), color: C.amber, label: '若每个点都值钱就该是这条对角线' }], { xlabel: 'Matsubara 点数：M>6 之后秩不再涨', y0: 0 });
        return; }
      if (gear === 1) {
        AM.plot(ctx, W, H, p1, [{ x: lg(S.rows.map(r => r.q)), y: S.rows.map(r => r.a.fw / (2 * gam)), color: C.cyan, label: 'FWHM/真（平坦默认模型）' },
        { x: lg(S.rows.map(r => r.q)), y: S.rows.map(r => r.b.fw / (2 * gam)), color: C.purple, label: '默认模型换成 γ×8 的宽线' },
        { x: lg(S.rows.map(r => r.q)), y: S.rows.map(() => 1), color: C.amber, label: '1＝读出真宽度' }], { xlabel: 'log10 EM 迭代数（横轴已取对数）：同一个无噪声数据、两条不同宽度', y0: 0 });
        AM.plot(ctx, W, H, p2, [{ x: lg(S.rows.map(r => r.q)), y: S.rows.map(r => r.a.rms), color: C.cyan, label: '数据失配 χ_rms' },
        { x: lg(S.rows.map(r => r.q)), y: S.rows.map(r => r.a.kl), color: C.purple, label: 'KL(解‖默认模型)' }], { xlabel: '对偶：χ 掉、KL 涨 ⇒ 每一点改善都是从默认模型借的', y0: 0 });
        return; }
      if (gear === 2) {
        AM.plot(ctx, W, H, p1, [{ x: lg(S.rows.map(r => r.g)), y: S.rows.map(r => r.d.fw / (2 * gam)), color: C.cyan, label: '读出 FWHM/真' },
        { x: lg(S.rows.map(r => r.g)), y: S.rows.map(r => r.g), color: C.amber, label: '1:1＝认得出宽度' }], { xlabel: 'log10 真 γ 倍率：斜率远小于 1 ⇒ 读数压缩了真值的变化', y0: 0 });
        AM.plot(ctx, W, H, p2, [{ x: lg(S.rows.map(r => r.g)), y: S.rows.map(r => r.d.dev), color: C.purple, label: '峰位相对偏移' },
        { x: lg(S.rows.map(r => r.g)), y: S.rows.map(r => r.d.rms), color: C.cyan, label: '数据失配 χ_rms' }], { xlabel: '同一批解上峰位跟得上 ⇒ 只有宽度这一栏跟不上', y0: 0 });
        return; }
      if (gear === 3) {
        AM.plot(ctx, W, H, p1, [{ x: S.rows.map(r => r.x), y: S.rows.map(r => r.nN / 3), color: C.cyan, label: '非负解分开的实现比例' },
        { x: S.rows.map(r => r.x), y: S.rows.map(r => r.nV / 3), color: C.purple, label: '朴素反演分开的比例' },
        { x: S.rows.map(r => r.x), y: S.rows.map(() => 1), color: C.amber, label: '1＝每次都分开' }], { xlabel: '横轴 Δ/(π/T)：两条过零之间那段就是"非负约束值几倍窗长"', y0: 0 });
        AM.plot(ctx, W, H, p2, [{ x: S.rows.map(r => r.x), y: S.rows.map(r => r.sepT), color: C.amber, label: '真谱自己的凹陷比（与窗无关）' },
        { x: S.rows.map(r => r.x), y: S.rows.map(() => 0), color: C.axis, label: '0＝刚好分开' }], { xlabel: '反面控制：真谱自己都单峰时"分开了"要读成假裂口', y0: -0.2 });
        return; }
      const rows = S.rows;
      AM.plot(ctx, W, H, p1, [{ x: lg(rows.map(r => r.wmin)), y: lg(rows.map(r => r.raw)), color: C.cyan, label: 'log10 χ(i0) 相对残差' },
      { x: lg(rows.map(r => r.wmin)), y: lg(rows.map(r => r.fix)), color: C.purple, label: '补回解析低频项之后' },
      { x: lg(rows.map(r => r.wmin)), y: lg(rows.map(r => r.wmin * gam * (2 / Math.PI) / (w0 * w0 * w0 * w0) * w0 * w0)), color: C.amber, label: '参考线 ∝ wmin' }], { xlabel: 'log10 wmin：残差随它一次方、与 nw/dw 无关 ⇒ 属截止不属精度', y0: -8 });
      AM.plot(ctx, W, H, p2, [{ x: CAND, y: CAND.map(w => 1 / Math.tanh(w * TT * KB9 / 2)), color: C.red, label: '1/tanh(βω/2)：对称序除回损失谱的代价' },
      { x: CAND, y: CAND.map(() => 1), color: C.amber, label: '1＝两侧同量级' }], { xlabel: '横轴 ω（整段候选网格）：代价只在低频端起来，而那正是 χ(i0) 的权重所在', y0: 0 });
    }
    function draw(ctx, W, H) { strip(ctx, W, H); panels(ctx, W, H); }

    function chart(ctx, W, H) {
      const L = closes(), S = sum(), hh = Math.round(H / 2), r2 = Math.round(W / 2);
      const A = { l: 10, t: 8, r: W - r2 + 6, b: H - hh + 6 }, B = { l: r2 + 14, t: 8, r: 10, b: H - hh + 6, keep: true }, Cc = { l: 10, t: hh + 14, r: W - r2 + 6, b: 8, keep: true }, D = { l: r2 + 14, t: hh + 14, r: 10, b: 8, keep: true };
      const sv = AM.RS.svOf(AM.RS.matK(TT, 32, CAND, DW)), cut = sv.slice(0, 14);
      AM.plot(ctx, W, H, A, [{ x: cut.map((v, i) => i), y: lg(cut.map(v => v / cut[0])), color: C.cyan, label: 'log10 σ_k/σ_0（M=32）' },
      { x: cut.map((v, i) => i), y: cut.map(() => -6), color: C.amber, label: '1e-6 判据' }], { xlabel: '病态的定量：每格一个量级 ⇒ 有效秩 ' + AM.RS.rankOf(sv) + '／32 点', y0: -10 });
      const cu = emCurve();
      AM.plot(ctx, W, H, B, [{ x: lg(cu.map(r => r.q)), y: cu.map(r => r.d.fw / (2 * gam)), color: C.cyan, label: 'FWHM/真' },
      { x: lg(cu.map(r => r.q)), y: cu.map(r => r.d.dev), color: C.purple, label: '峰位偏移' },
      { x: lg(cu.map(r => r.q)), y: cu.map(() => 1), color: C.amber, label: '1＝真宽度' }], { xlabel: 'EM 迭代数（log10）：宽度随旋钮、峰位不随', y0: 0 });
      if (S.n) {
        const r = S.rows[S.n - 1];
        AM.plot(ctx, W, H, Cc, [{ x: [0, 1, 2], y: [r.fw !== undefined ? r.fw / (2 * gam) : r.a ? r.a.fw / (2 * gam) : r.d ? r.d.fw / (2 * gam) : r.nN / 3, r.rank !== undefined ? r.rank : r.d ? r.d.dev : 0, r.raw !== undefined ? r.raw * 1e3 : 0], color: C.cyan, label: '本格读数（宽度／秩／残差×10³）' }], { xlabel: '最后一格的三个数并排：量级差就是优先级', y0: 0 });
      } else txt(ctx, 16, hh + 30, '本格读数还没算：按 单步。', C.text);
      const nu = L.nu, chi = nu.map(v => 1 / (w0 * w0 + v * v + gam * v));
      AM.plot(ctx, W, H, D, [{ x: nu, y: chi, color: C.amber, label: '闭式 χ(iν)=1/(ω₀²+ν²+γν)' }], { xlabel: '这就是数据长什么样（ν_m=2πm k_BT，M=' + M + '）', y0: 0 });
      txt(ctx, 14, hh + 16, '候选 ' + NA9 + ' 条线、步长 ' + DW.toExponential(2) + '；EM 阶梯最贵一击 ' + IT9[IT9.length - 1] + ' 步 ≈ ' + (IT9[IT9.length - 1] * M * NA9 * 2 / 1e6).toFixed(0) + 'M 次乘加', C.text);
      txt(ctx, r2 + 18, hh + 16, 'βω₀=' + (w0 / L.kT).toFixed(2) + '、ν_1/ω₀=' + (M > 1 ? (nu[1] / w0).toFixed(2) : '—') + '（虚时点铺多密就是它）', C.text, 'right');
    }

    function metrics() {
      const L = closes(), S = sum();
      if (!S.n) return ['还没算：每按一次 单步 = 阶梯前进一格（档 0 Matsubara 点数 1→32、档 1 EM 迭代数 1→10000、档 2 真宽度倍率 ×0.25→×4、档 3 实时间窗 2→12 周期、档 4 ω 网格低端截止 2e-4→2e-6）',
        '虚时数据是 G(iν_m)=(2/π)∫ωχ″/(ω²+ν_m²)dω，ν_m=2πm k_BT；m=0 那一点就是静态磁化率 1/ω₀²',
        '延拓能依赖的只有三件：核的条件数（σ 谱）、EM 迭代数、默认模型 ⇒ 先报旋钮再报数',
        '本站不报"从虚时数据提取的绝对线宽"：宽度那条方向正是病态方向（档 2 把它量成数）'];
      const rows = {
        0: () => { const r = S.rows[S.n - 1];
          return ['M=' + r.M + ' 个 Matsubara 点：σ_k/σ_0 的头几格 = ' + r.sv.slice(1, 5).map(v => (v / r.sv[0]).toExponential(1)).join('、') + ' ⇒ 每格约掉一个量级，1e-6 判据下有效秩 = ' + r.rank + '／' + NA9 + ' 个候选格',
            S.n > 1 ? '从 M=' + S.rows[0].M + '（秩 ' + S.rows[0].rank + '）加到 M=' + r.M + '（秩 ' + r.rank + '）⇒ 多问 ' + (r.M - S.rows[0].M) + ' 个点只换来 ' + (r.rank - S.rows[0].rank) + ' 个可分辨方向；EM 在 ' + IT9[it] + ' 步下的数据失配 ' + ex(r.rms, 2) : '再按几下把点数拉满，看秩什么时候停',
            '同一批点喂 EM：回收 FWHM/真=' + fx(r.fw / (2 * gam), 2) + '、峰位偏 ' + ex(r.dev, 2) + ' ⇒ 秩只有几个方向的数据喂不出宽度，不是求解器弱',
            '量具的另一半：把同一条线放进 ' + NA9 + ' 格表示 ⇒ 与连续闭式差 ' + ex(repErr(gam, r.M), 2) + '（γ=' + fx(gam / DW, 1) + ' 格宽）。这笔账单独入账，不进反演的残差地板——数据与模型走的是同一个算子（逐位差 0.0e+0），所以地板里那一点剩余属条件数与旋钮，不属基失配；至于这笔表示差内部怎么分解（格密度、窗宽、线宽各占多少），本站还没查清，已记进待办。把 βω₀ 当自变量（拖温度）看它怎么改秩与 σ 谱']; },
        1: () => { const a = S.rows[S.n - 1], e = S.rows.filter(q => q.q >= 30)[0] || S.rows[0];
          return ['EM 第 ' + a.q + ' 步：回收 FWHM/真宽度 = ' + wOr(a.a.fw / (2 * gam)) + '（平坦默认模型）对 ' + wOr(a.b.fw / (2 * gam)) + '（默认模型换成 γ×8 的宽线）⇒ 同一批数据（噪声 ' + (eps * 100).toFixed(0) + ' %）、两个宽度；同一阶梯第 ' + e.q + ' 步时是 ' + wOr(e.a.fw / (2 * gam)) + ' 对 ' + wOr(e.b.fw / (2 * gam)) + ' ⇒ 越浅两者分得越开（先验说话越多）',
            '旋钮之外还有没有真信号：峰位偏 ' + ex(a.a.dev, 2) + ' 与 ' + ex(a.b.dev, 2) + '（两种默认模型之差 ' + ex(Math.abs(a.a.dev - a.b.dev), 1) + '）、质量比 ' + fx(a.a.mass / a.b.mass, 4) + ' ⇒ 峰位与强度认得出，宽度认不出',
            '对偶那本账（右框）：χ_rms=' + ex(a.a.rms, 2) + '、KL(解‖默认)=' + fx(a.a.kl, 3) + ' ⇒ 每一点拟合改善都是从默认模型那里借的；步数不够时借得少，宽度就假宽',
            '口径：报宽度必须连"迭代数＋默认模型"一起报。本页把它当一等公民印出来，而不是藏进收敛判据']; },
        2: () => { const r = S.rows[S.n - 1], w = S.rows[0];
          return ['真宽度倍率 ×' + fx(r.g, 2) + '（γ=' + ex(gam * r.g, 2) + '）⇒ 读出 FWHM/真 = ' + fx(r.d.fw / (2 * gam), 2) + '；阶梯第一格倍率 ×' + fx(w.g, 2) + ' 读 ' + fx(w.d.fw / (2 * gam), 2) + ' ⇒ 真宽度差 ' + fx(r.g / w.g, 2) + ' 倍，读数只差 ' + fx(r.d.fw / (w.d.fw || 1), 2) + ' 倍',
            '灵敏度＝斜率：Δln(读数)/Δln(真值) = ' + fx(Math.log(r.d.fw / (w.d.fw || 1)) / Math.log(r.g / (w.g || 1)), 2) + '（1＝完全认得出、0＝完全认不出）；同一格噪声 ' + (eps * 100).toFixed(0) + ' % 下数据失配 ' + ex(r.d.rms, 2),
            '右框是反面看：峰位偏移 ' + ex(r.d.dev, 2) + ' 随倍率跟得上（线真挪了就报得出）⇒ 延拓废的是宽度这一条方向，不是整个谱',
            '与档 1 合读：同一批数据、同一套旋钮，宽度既随迭代数跑（档 1）又对真值不敏感（本档）⇒ 报"提取的线宽"等于报旋钮设置']; },
        3: () => { const r = S.rows[S.n - 1], fN = S.rows.filter(q => q.nN > 1)[0], fV = S.rows.filter(q => q.nV > 1)[0];
          return ['窗 ' + r.q + ' 个振荡周期 ⇒ Δ/(π/T)=' + fx(r.x, 2) + '（Δ=' + r.delta.toExponential(2) + '、Δ/γ=' + fx(r.dgr, 2) + '）：3 个独立实现里 非负解分开 ' + r.nN + '/3、朴素反演分开 ' + r.nV + '/3',
            fN && fV ? '两把尺的过零：非负解在 Δ/(π/T)=' + fx(fN.x, 2) + ' 起常分开，朴素要到 ' + fx(fV.x, 2) + ' ⇒ 非负约束值约 ' + fx(fV.x / fN.x, 2) + ' 倍窗长（这就是 18 章留的那格）' : '再按几下把两把尺的过零都拿到（阶梯从 ' + NP9[0] + ' 周期起）',
            '反面控制（右框）：真谱自己的凹陷比 = ' + fx(r.sepT, 3) + (r.sepT > 0 ? '（确实双峰 ⇒ 上面的"分开"有据）' : '（真谱自己都单峰 ⇒ 任何"分开"都得读成拟合的裂口）') + '；噪声 ' + (eps * 100).toFixed(0) + ' %',
            '口径警告：这一档的自变量是窗长、判据与 18 章同一把尺（中心凹陷比），所以它与那几档共用"分开＝两肩之间有谷"这个定义，不许另起名字']; },
        4: () => { const r = S.rows[S.n - 1], p = S.rows[S.n - 2];
          return ['ω 网格低端截在 wmin=' + r.wmin.toExponential(0) + '（nw=' + r.nw + '、dw=' + r.dw.toExponential(2) + '）⇒ χ(i0) 相对残差 ' + ex(r.raw, 2) + '；补回解析项 (2/π)γ·wmin/ω₀⁴ 之后降到 ' + ex(r.fix, 2),
            p ? '把 wmin 从 ' + p.wmin.toExponential(0) + ' 拖到 ' + r.wmin.toExponential(0) + '（比值 ' + fx(p.wmin / r.wmin, 1) + '）⇒ 残差 ' + ex(p.raw, 2) + ' → ' + ex(r.raw, 2) + '（比值 ' + fx(p.raw / (r.raw || 1), 1) + '）⇒ 一次方，且 nw、dw 全程不变 ⇒ 属截止不属精度' : '再按几下就有点对点的斜率读数',
            '同一端藏着延拓最贵的一格：χ(i0)=1/ω₀²=' + r.chi0.toExponential(3) + ' 的权重全在 ω→0；而把对称序涨落除回损失谱要乘 tanh(βω/2) ⇒ 代价在候选网格低端 ω=' + A9.toExponential(1) + ' 处是 1／' + fx(r.th, 2) + '、在 ω₀=' + w0.toExponential(2) + ' 处只有 1／' + fx(r.th0, 2) + '（βω₀=' + fx(w0 / L.kT, 2) + '）',
            '与 17 章呼应：那里"时间域只差一个因子"只对窄线成立；这里是"低频端只差一个 tanh"，而延拓最敏感的方向（静态磁化率）恰好由那一段主导——两笔账叠在一起']; }
      };
      return rows[gear]();
    }

    build();
    return { set, step, draw, chart, metrics };
    function set(id, v) {
      if (id === 'mod') gear = Math.max(0, Math.min(4, Math.round(v)));
      else if (id === 'w') w0 = W09(v);
      else if (id === 'gam') gam = 1e-4 + v * 2e-5;
      else if (id === 'M') M = Math.max(1, Math.round(v));
      else if (id === 'it') it = Math.max(0, Math.min(IT9.length - 1, Math.round(v)));
      else if (id === 'ns') eps = v / 100;
      else if (id === 'T') TT = v;
      build(); }
    function step() { if (!MS.done) tick(); }
  }
});
