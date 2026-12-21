/* MC Lab · 共享引擎：随机数、统计诊断、Ising（Metropolis / Wolff / FK 团簇）、精确解、Wang–Landau
   与其余五站同一契约：MC.register(id, def) + def.sim(cfg, api)，纯静态、无依赖。 */
const MC = { chapters: {} };
MC.register = function (id, def) { MC.chapters[id] = def; };

MC.colors = { cyan: '#55d9ef', purple: '#ac93ff', green: '#79d7a3', amber: '#e0b25a', pink: '#f08fb0', red: '#ef7d7d', text: '#9eb0ce', axis: '#2b4777', bg: '#050c18' };

/* ---------- 色标（查表，别每格现算 CSS 字符串） ---------- */
MC.rampTable = (() => {
  const stops = [[6, 14, 34], [22, 62, 116], [36, 132, 168], [86, 186, 150], [216, 186, 92], [238, 122, 72]];
  const tab = new Array(256);
  for (let q = 0; q < 256; q++) {
    const u = (q / 255) * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(u)), f = u - i;
    const a = stops[i], b = stops[i + 1];
    tab[q] = 'rgb(' + Math.round(a[0] + (b[0] - a[0]) * f) + ',' + Math.round(a[1] + (b[1] - a[1]) * f) + ',' + Math.round(a[2] + (b[2] - a[2]) * f) + ')';
  }
  return tab;
})();
MC.ramp = t => { let q = (t * 255) | 0; q = q < 0 ? 0 : q > 255 ? 255 : q; return MC.rampTable[q]; };

/* ---------- 折线图 ---------- */
MC.frame = function (ctx, W, H, pad) {
  ctx.fillStyle = MC.colors.bg;
  /* pad.keep：只清这块面板自己的矩形。一张画布上画两个面板时，第二个 MC.plot
     否则会把第一个整屏擦掉（第 7 章的 μ 面板就是这么消失的）。 */
  if (pad.keep) ctx.fillRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
  else ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = MC.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
};
MC.plot = function (ctx, W, H, pad, series, opt = {}) {
  MC.frame(ctx, W, H, pad);
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  let x0 = opt.x0 ?? 0, x1 = opt.x1 ?? 1, y0 = Infinity, y1 = -Infinity;
  if (opt.xaxis) {
    for (const s of series) if (s.y) for (let i = 0; i < s.y.length; i++) { if (s.y[i] < y0) y0 = s.y[i]; if (s.y[i] > y1) y1 = s.y[i]; }
  } else {
    for (const s of series) if (s.y) for (let i = 0; i < s.x.length; i++) {
      if (s.x[i] < x0) x0 = s.x[i]; if (s.x[i] > x1) x1 = s.x[i];
      if (s.y[i] < y0) y0 = s.y[i]; if (s.y[i] > y1) y1 = s.y[i];
    }
  }
  if (opt.y0 !== undefined) y0 = Math.min(y0, opt.y0);
  if (opt.y1 !== undefined) y1 = Math.max(y1, opt.y1);
  if (!isFinite(y0) || y1 - y0 < 1e-12) { y0 -= 1; y1 += 1; }
  const ym = (y1 - y0) * 0.08; y0 -= ym; y1 += ym;
  const X = x => pad.l + (x - x0) / (x1 - x0) * iw;
  const Y = y => pad.t + (y1 - y) / (y1 - y0) * ih;
  if (typeof window !== 'undefined' && window.chemGraphics && ctx.canvas && ctx.getTransform) {
    return window.chemGraphics.plot(ctx,W,H,pad,series,opt,{X,Y,x0,x1,y0,y1});
  }
  if (opt.zeroLine !== false) {
    ctx.strokeStyle = '#16263f'; ctx.beginPath(); ctx.moveTo(pad.l, Y(0)); ctx.lineTo(W - pad.r, Y(0)); ctx.stroke();
  }
  ctx.font = '11px ui-monospace, Consolas, monospace';
  ctx.fillStyle = MC.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText((opt.ymax || 'max ') + y1.toPrecision(3), pad.l + 4, pad.t + 3);
  ctx.textBaseline = 'bottom'; ctx.fillText((opt.ymin || 'min ') + y0.toPrecision(3), pad.l + 4, H - pad.b - 3);
  if (opt.xlabel !== undefined) { ctx.textAlign = 'center'; ctx.textBaseline = 'bottom'; ctx.fillText(opt.xlabel, pad.l + iw / 2, H - 2); }
  for (const s of series) {
    if (!s.y || !s.x) continue;
    ctx.strokeStyle = s.color; ctx.lineWidth = s.w || 2; ctx.setLineDash(s.dash || []); ctx.beginPath();
    for (let i = 0; i < s.x.length; i++) { const px = X(s.x[i]), py = Y(s.y[i]); if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py); }
    ctx.stroke(); ctx.setLineDash([]);
    if (s.bars) {                                    /* 误差棒：bars[i] = ±σ */
      ctx.lineWidth = 1; ctx.beginPath();
      for (let i = 0; i < s.x.length; i++) {
        const px = X(s.x[i]), py = Y(s.y[i]), e = Y(s.y[i] + s.bars[i]) - py;
        ctx.moveTo(px, py - e); ctx.lineTo(px, py + e);
      }
      ctx.stroke();
    }
    if (s.fill) {
      ctx.globalAlpha = .14; ctx.fillStyle = s.color;
      ctx.lineTo(X(s.x[s.x.length - 1]), Y(Math.min(y0, 0))); ctx.lineTo(X(s.x[0]), Y(Math.min(y0, 0)));
      ctx.closePath(); ctx.fill(); ctx.globalAlpha = 1;
    }
    if (s.label) { ctx.fillStyle = s.color; ctx.textAlign = 'right'; ctx.textBaseline = 'top'; ctx.fillText(s.label, W - pad.r - 6, pad.t + 3 + 14 * (s.row || 0)); }
  }
  return { X, Y, x0, x1, y0, y1 };
};
MC.dots = function (ctx, X, Y, pts, color, r = 3.6) {
  ctx.fillStyle = color;
  for (const p of pts) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), r, 0, 7); ctx.fill(); }
};
/* 直方图：bins = {edges, counts} */
MC.bars = function (ctx, W, H, pad, bins, color, opt = {}) {
  MC.frame(ctx, W, H, pad);
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  const x0 = opt.x0 ?? bins.edges[0], x1 = opt.x1 ?? bins.edges[bins.edges.length - 1];
  let ymax = 0; for (const c of bins.counts) ymax = Math.max(ymax, c);
  if (!(ymax > 0)) ymax = 1;
  const X = x => pad.l + (x - x0) / (x1 - x0) * iw, Y = y => pad.t + (1 - y / ymax) * ih;
  ctx.fillStyle = color;
  for (let i = 0; i < bins.counts.length; i++) {
    const a = X(bins.edges[i]), b = X(bins.edges[i + 1]);
    ctx.globalAlpha = opt.alpha ?? 0.62;
    ctx.fillRect(a, Y(bins.counts[i]), Math.max(1, b - a - 1), (H - pad.b) - Y(bins.counts[i]));
  }
  ctx.globalAlpha = 1;
  ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = MC.colors.text;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.fillText('峰值 ' + ymax.toPrecision(3), pad.l + 4, pad.t + 3);
  if (opt.xlabel !== undefined) { ctx.textAlign = 'center'; ctx.textBaseline = 'bottom'; ctx.fillText(opt.xlabel, pad.l + iw / 2, H - 2); }
  if (opt.curve) { ctx.strokeStyle = opt.curve.color; ctx.lineWidth = 2; ctx.beginPath();
    for (let i = 0; i < opt.curve.x.length; i++) { const px = X(opt.curve.x[i]), py = Y(opt.curve.y[i]); if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py); }
    ctx.stroke(); }
  return { X, Y, ymax };
};
/* 自旋格：L×L 的 ±1 画成色块，可选把团簇描边 */
MC.spins = function (ctx, W, H, pad, s, opt = {}) {
  const L = s.L, iw = W - pad.l - pad.r, ih = H - pad.t - pad.b, cw = iw / L, ch = ih / L;
  ctx.fillStyle = MC.colors.bg; ctx.fillRect(pad.l, pad.t, iw, ih);
  for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
    const v = s.st[j * L + i], c = s.clu ? s.clu[j * L + i] : -1;
    ctx.fillStyle = c >= 0 && opt.cluster !== false ? MC.rampTable[(40 + c * 37) % 255] : (v > 0 ? 'rgba(85,217,239,.85)' : 'rgba(172,147,255,.85)');
    ctx.fillRect(pad.l + i * cw + 0.5, pad.t + j * ch + 0.5, cw - 1.5, ch - 1.5);
  }
  ctx.strokeStyle = MC.colors.axis; ctx.lineWidth = 1; ctx.strokeRect(pad.l, pad.t, iw, ih);
  ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = MC.colors.text;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  if (opt.tag) ctx.fillText(opt.tag, pad.l + 4, pad.t - 14);
  ctx.textBaseline = 'bottom'; ctx.fillText(opt.tag2 || '', pad.l + 4, H - 3);
};
MC.hist = function (nBins, lo, hi) {
  const edges = new Float64Array(nBins + 1);
  for (let i = 0; i <= nBins; i++) edges[i] = lo + (hi - lo) * i / nBins;
  return { edges, counts: new Array(nBins).fill(0), lo, hi, nBins };
};
MC.histAdd = function (b, v) {
  if (v < b.lo || v > b.hi) return;
  let i = Math.floor((v - b.lo) / (b.hi - b.lo) * b.nBins); if (i >= b.nBins) i = b.nBins - 1;
  b.counts[i]++;
};
/* 环形缓冲：满了之后一次性丢掉最旧的一段。逐点 shift() 在 6000 点缓冲上是 O(cap)/次，
   画布没卡、采样循环先卡住（本站实测 npow=16 时一次点击要几亿次搬移）。 */
MC.History = class {
  constructor(cap = 400) { this.cap = cap; this.data = []; }
  push(v) { this.data.push(v); if (this.data.length > this.cap * 1.25) this.data.splice(0, this.data.length - this.cap); }
  clear() { this.data.length = 0; }
};

/* ---------- 随机数：mulberry32（低位干净的 32 位发生器）---------- */
MC.rng = function (seed) {
  let a = seed >>> 0;
  const u = () => {
    a = (a + 0x6D2B79F5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const r = { u, next: u, seed };
  r.exp = () => -Math.log(1 - u());
  r.int = n => Math.floor(u() * n);
  /* Marsaglia 极化法：两个均匀数 → 一对独立标准正态，留一个下次用。
     方差由构造给 1，但只有配对正确才成立——所以本站把 sd/偏度/超额峰度全列进指标。 */
  let spare = null;
  r.gauss = () => {
    if (spare !== null) { const v = spare; spare = null; return v; }
    let x, y, s;
    do { x = 2 * u() - 1; y = 2 * u() - 1; s = x * x + y * y; } while (s >= 1 || s === 0);
    const m = Math.sqrt(-2 * Math.log(s) / s);
    spare = y * m; return x * m;
  };
  return r;
};
/* 教学用的坏例子：经典 LCG，低位周期短、连续对在平面上成栅格 */
MC.lcg = function (seed) {
  let s = seed >>> 0;
  return { u: () => { s = (Math.imul(s, 1103515245) + 12345) >>> 0; return (s >>> 16) / 65536; }, get state() { return s; } };
};
/* 反例三：IBM 的 RANDU（a=65539, m=2^31, c=0）。一维 χ² 依然漂亮，
   但 (uₙ,uₙ₊₁,uₙ₊₂) 全部落在 43 个平面上、且 uₙ₊₂ 与 uₙ 强相关 ⇒ 1960 年代的整批数值实验作废。
   留着它是因为"坏得看不出来"是最值得练的一种坏。 */
MC.randu = function (seed) {
  let s = (seed >>> 0) % 2147483647; if (!s) s = 1;
  return { u: () => { s = (Math.imul(s, 65539) >>> 0) % 2147483648; return s / 2147483648; }, get state() { return s; } };
};
/* 反例二：把模数缩到 2^16。一维 χ² 不是"漂亮"，而是**好得可疑**——65536 个状态恰好构成一个轮换，
   每个桶被填的次数几乎一样，χ² 远低于期望（这是"检验通过得太干净"的教科书样本）。
   破绽在周期：第 65537 次抽样起整个序列原地重放。
   顺带一条反直觉的事实：**二维对格也看不出问题**——(uₙ,uₙ₊₁) 是状态集上的一个双射图，
   粗粒度格子的占据数照样饱和；结构缺陷要到三维（平面测试）才露头，见 MC.randu。 */
MC.lcg16 = function (seed) {
  let s = (seed >>> 0) & 0xffff; if (!(s & 1)) s |= 1;                 /* c 奇 ⇒ 满周期 2^16 要求任何奇初始态 */
  return { u: () => { s = (Math.imul(s, 25173) + 13849) & 0xffff; return s / 65536; }, get state() { return s; } };
};

/* ---------- 统计诊断 ---------- */
MC.mean = a => { let s = 0; for (const v of a) s += v; return s / Math.max(1, a.length); };
MC.varr = a => { const m = MC.mean(a); let s = 0; for (const v of a) s += (v - m) * (v - m); return s / Math.max(1, a.length - 1); };
MC.moments = a => {                    /* 均值、方差、偏度、超额峰度（对总体矩，样本量够大时用） */
  const n = a.length, m = MC.mean(a);
  let m2 = 0, m3 = 0, m4 = 0;
  for (const v of a) { const d = v - m; m2 += d * d; m3 += d * d * d; m4 += d * d * d * d; }
  m2 /= n; m3 /= n; m4 /= n;
  return { n, mean: m, var: m2 * n / (n - 1), sd: Math.sqrt(m2), skew: m3 / Math.pow(m2, 1.5), exkurt: m4 / (m2 * m2) - 3 };
};
/* 归一化自相关函数 C(t)/C(0)，长度 maxLag */
MC.autocorr = (a, maxLag) => {
  const n = a.length, m = MC.mean(a);
  let c0 = 0; for (let i = 0; i < n; i++) c0 += (a[i] - m) ** 2; c0 /= n;
  const out = [];
  const L = Math.min(maxLag, n - 1);
  for (let t = 0; t <= L; t++) {
    let c = 0; for (let i = 0; i + t < n; i++) c += (a[i] - m) * (a[i + t] - m);
    out.push(c0 ? (c / n) / c0 : 0);
  }
  return out;
};
/* Sokal 集成自相关时间：τ_int = ½ + Σ_{t≥1} ρ(t)，截到 3τ_int 的窗（初值会迭代收敛）。
   这个窗是**有系统偏差的**，而且偏差不随样本量消失：对指数尾巴 ρ(t)=r^t，
   窗丢掉的部分是 (τ_∞−½)·r^{3τ} —— ρ=0.9、N=2×10⁶ 时实测 τ_int=8.92，
   而全求和的闭式是 9.50，差的正是那 0.45。对表时必须让"理论值也截到同一个窗"。 */
MC.tauInt = (rho, init) => {
  let tau = init || 1;
  for (let pass = 0; pass < 6; pass++) {
    const W = Math.min(Math.floor(3 * tau), rho.length - 1);
    let s = 0; for (let t = 1; t <= W; t++) { if (rho[t] < 0) break; s += rho[t]; }
    const nt = 0.5 + s;
    if (Math.abs(nt - tau) < 1e-6) { tau = nt; break; }
    tau = nt;
  }
  return tau;
};
/* 同一个 3τ 窗下的 AR(1) 闭式：τ_W = ½ + Σ_{t=1}^{⌊3τ_W⌋} r^t 的不动点。
   拿它跟 tauInt() 比才是同一问句；跟 (1+r)/(2(1−r)) 比就把窗偏差算成了引擎的错。 */
MC.tauIntAR1 = (r, cap = 400) => {
  let tau = 0.5 + r / (1 - r);
  for (let pass = 0; pass < 20; pass++) {
    const W = Math.min(Math.floor(3 * tau), cap);
    let s = 0; for (let t = 1; t <= W; t++) s += Math.pow(r, t);
    tau = 0.5 + s;
  }
  return tau;
};
/* 块平均误差：块长从小到大翻倍，误差从朴素值爬到平台。返回整条曲线和平台档的误差
   （平台 = 块数还够统计的那一档，nb≥32）。注意方向：增大的是**块长**，不是块数。 */
MC.blockErr = a => {
  const n = a.length, curve = [];
  let best = { bs: 1, nb: n, err: Math.sqrt(MC.varr(a) / n) };
  for (let bs = 1; bs <= (n >> 5); bs *= 2) {
    const nb = Math.floor(n / bs); if (nb < 2) break;
    const means = new Float64Array(nb);
    for (let b = 0; b < nb; b++) { let s = 0; for (let i = 0; i < bs; i++) s += a[b * bs + i]; means[b] = s / bs; }
    const e = Math.sqrt(MC.varr(means) / nb);
    curve.push({ bs, nb, err: e });
    if (nb >= 32) best = { bs, nb, err: e };
  }
  best.curve = curve;
  return best;
};
/* Gelman–Rubin R̂（多链，链内方差 vs 链间方差） */
MC.rHat = chains => {
  const m = chains.length, n = Math.min(...chains.map(c => c.length));
  const means = chains.map(c => MC.mean(c.slice(0, n))), vars = chains.map(c => MC.varr(c.slice(0, n)));
  const grand = MC.mean(means);
  const B = n * MC.varr(means) * (m - 1) / m;                 /* 链间方差（无偏修正） */
  const W = MC.mean(vars);
  const Vhat = (n - 1) / n * W + B / n;
  return W > 0 ? Math.sqrt(Vhat / W) : NaN;
};
/* bootstrap：i.i.d. 假设下的均值标准误（用来演示相关序列上它会低估） */
MC.bootstrap = (a, B, rng) => {
  const n = a.length, means = new Float64Array(B);
  for (let b = 0; b < B; b++) { let s = 0; for (let i = 0; i < n; i++) s += a[rng.int(n)]; means[b] = s / n; }
  return Math.sqrt(MC.varr(means));
};
MC.linFit = (x, y, w) => {                   /* 最小二乘斜率/截距；w 可给 1/σ² 权重 */
  let sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (let i = 0; i < x.length; i++) {
    const ww = w ? w[i] : 1; if (!isFinite(ww) || ww <= 0) continue;
    sw += ww; sx += ww * x[i]; sy += ww * y[i]; sxx += ww * x[i] * x[i]; sxy += ww * x[i] * y[i];
  }
  const D = sw * sxx - sx * sx;
  if (!D || sw < 2) return { slope: NaN, icept: NaN };
  return { slope: (sw * sxy - sx * sy) / D, icept: (sy * sxx - sx * sxy) / D };
};

/* ---------- 二维 Ising：Metropolis + Wolff（带 FK 团簇）---------- */
MC.Lattice = class {
  constructor(L, seed) {
    this.L = L; this.st = new Int8Array(L * L); this.clu = new Int32Array(L * L);
    this.rng = MC.rng(seed >>> 0);
    for (let i = 0; i < L * L; i++) this.st[i] = this.rng.u() < 0.5 ? -1 : 1;
  }
  idx(i, j) { const L = this.L; return ((j + L) % L) * L + ((i + L) % L); }
  energy(J = 1) {                            /* 周期边界，每个键只数一次 */
    const L = this.L; let E = 0;
    for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
      const s = this.st[j * L + i];
      E -= J * s * (this.st[this.idx(i + 1, j)] + this.st[this.idx(i, j + 1)]);
    }
    return E;
  }
  mag() { const L = this.L; let m = 0; for (let i = 0; i < L * L; i++) m += this.st[i]; return m / (L * L); }
  /* ΔE = 8s·(...) 之类的前向差分会引入位级偏差吗？不会：整数运算，逐项精确。 */
  metropolis(beta, sweeps = 1, J = 1, violate = false) {
    const L = this.L, N = L * L, r = this.rng;
    let acc = 0, att = 0;
    for (let s = 0; s < sweeps * N; s++) {
      const i = r.int(L), j = r.int(L), sp = j * L + i, sg = this.st[sp];
      const nb = this.st[this.idx(i + 1, j)] + this.st[this.idx(i - 1, j)] + this.st[this.idx(i, j + 1)] + this.st[this.idx(i, j - 1)];
      const dE = 2 * J * sg * nb;
      att++;
      /* violate=true 是故意的对照组：只接受 ΔE≤0（贪心），细致平衡被破坏 ⇒ 稳态不是玻尔兹曼分布 */
      if (violate ? dE <= 0 : (dE <= 0 || r.u() < Math.exp(-beta * dE))) { this.st[sp] = -sg; acc++; }
    }
    this.accRate = acc / Math.max(1, att);
    return this;
  }
  /* Wolff 单簇生长：FK 键概率 p = 1−e^{−2βJ}；返回簇大小。同时给每个格点打上簇号（本簇=0） */
  wolff(beta, J = 1) {
    const L = this.L, r = this.rng, p = 1 - Math.exp(-2 * beta * J);
    this.clu.fill(-1);
    const i0 = r.int(L), j0 = r.int(L), s0 = this.st[j0 * L + i0];
    const stack = [j0 * L + i0]; this.clu[j0 * L + i0] = 0; let size = 1;
    while (stack.length) {
      const q = stack.pop(), qi = q % L, qj = (q - qi) / L, sq = this.st[q];
      const nb = [[qi + 1, qj], [qi - 1, qj], [qi, qj + 1], [qi, qj - 1]];
      for (const [ii, jj] of nb) {
        const a = ((jj + L) % L) * L + ((ii + L) % L);
        if (this.clu[a] >= 0 || this.st[a] !== sq) continue;
        if (r.u() < p) { this.clu[a] = 0; size++; stack.push(a); }
      }
    }
    for (let k = 0; k < L * L; k++) if (this.clu[k] === 0) this.st[k] = -this.st[k];
    this.clusterSize = size;
    return size;
  }
  /* FK 团簇尺寸的二阶矩：χ = ⟨Σ_C |C|²⟩/N（同流表示的严格恒等式，用来给 Metropolis 对照）。
     label=true 时把每个格点写上它的团簇号（根结点下标），并把尺寸直方图留在 cluHist 上——
     第 4 章画簇、量 n(s)∝s^{−τ} 用的是同一趟并查集，不再重算一遍。 */
  fkClusters(beta, J = 1, label = false) {
    const L = this.L, N = L * L, p = 1 - Math.exp(-2 * beta * J), r = this.rng;
    const par = new Int32Array(N); for (let i = 0; i < N; i++) par[i] = i;
    const find = x => { while (par[x] !== x) { par[x] = par[par[x]]; x = par[x]; } return x; };
    const uni = (a, b) => { a = find(a); b = find(b); if (a !== b) par[b] = a; };
    for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
      const q = j * L + i;
      for (const [di, dj] of [[1, 0], [0, 1]]) {
        const a = this.idx(i + di, j + dj);
        if (this.st[a] === this.st[q] && r.u() < p) uni(q, a);
      }
    }
    const sz = new Map();
    for (let k = 0; k < N; k++) { const t = find(k); sz.set(t, (sz.get(t) || 0) + 1); }
    let s2 = 0, smax = 0, tot = 0;
    for (const [, v] of sz) { s2 += v * v; smax = Math.max(smax, v); tot += v; }
    if (label) {
      for (let k = 0; k < N; k++) this.clu[k] = find(k);
      const h = new Map();
      for (const [, v] of sz) h.set(v, (h.get(v) || 0) + 1);      /* n(s)：尺寸恰好为 s 的簇有多少个 */
      this.cluHist = h;
    }
    /* Fortuin–Kasteleyn 恒等式：⟨σ_iσ_j⟩ = P(i 与 j 在同一 FK 团簇) ⇒
       χ/β = ⟨M²⟩/N = (1/N)⟨Σ_C |C|²⟩。这里返回的就是 χ/β（自旋那边用 N⟨m²⟩ 对照）。 */
    this.cluSize2 = s2 / N; this.cluMax = smax; this.cluCount = sz.size;
    return { chiOverBeta: s2 / N, max: smax, nclu: sz.size, meanSize: tot / sz.size };
  }
}

/* 一维环（L 个格点、周期）的 Metropolis：与 MC.markovRing 的马尔可夫矩阵同一套动力学，
   这样"谱给出的弛豫时间"与"实测自相关时间"量的才是同一个对象。 */
MC.Ring = class {
  constructor(L, seed) {
    this.L = L; this.st = new Int8Array(L); this.rng = MC.rng(seed >>> 0);
    for (let i = 0; i < L; i++) this.st[i] = this.rng.u() < 0.5 ? -1 : 1;
  }
  energy(J = 1) { let E = 0; for (let i = 0; i < this.L; i++) E -= J * this.st[i] * this.st[(i + 1) % this.L]; return E; }
  mag() { let m = 0; for (let i = 0; i < this.L; i++) m += this.st[i]; return m / this.L; }
  metropolis(beta, sweeps = 1, J = 1, greedy = false) {
    const L = this.L, r = this.rng; let acc = 0, att = 0;
    for (let s = 0; s < sweeps * L; s++) {
      const i = r.int(L), sg = this.st[i];
      const dE = 2 * J * sg * (this.st[(i + 1) % L] + this.st[(i + L - 1) % L]);
      att++;
      const p = greedy ? (dE <= 0 ? 1 : 0) : Math.min(1, Math.exp(-beta * dE));
      if (r.u() < p) { this.st[i] = -sg; acc++; }
    }
    this.accRate = acc / Math.max(1, att);
    return this;
  }
}

/* ---------- 精确解与严格定理 ---------- */
/* 一维 Ising 环（零场）：转移矩阵 T=[[e^K,e^{−K}],[e^{−K},e^K]]，λ±=2cosh K、2sinh K，
   Z = λ₊^L + λ₋^L。写成 lnZ = L ln λ₊ + ln(1+t^L)，t=tanh K——这个形式在 L=200 时
   不会溢出，也不会因为 λ₋^L 太小而丢精度。所有热力学量都由它**解析**求导得到，
   不留"数值微分把参考解自己弄坏"的余地。 */
MC.ring1d = function (beta, L, J = 1) {
  const K = beta * J, t = Math.tanh(K), sech2 = 1 / Math.cosh(K) ** 2, tl = Math.pow(t, L);
  const lnZ = L * Math.log(2 * Math.cosh(K)) + Math.log(1 + tl);
  const dlnZdK = L * t + L * Math.pow(t, L - 1) * sech2 / (1 + tl);
  const E = -J * dlnZdK;
  /* Cv = −β² d⟨E⟩/dβ；对同一解析式再求一次导（用中心差分只作用在这个光滑函数上，误差可控） */
  const dK = 1e-5, Kb = K + dK, Ka = K - dK;
  const EE = k => {
    const tt = Math.tanh(k), ss = 1 / Math.cosh(k) ** 2, TL = Math.pow(tt, L);
    return -J * (L * tt + L * Math.pow(tt, L - 1) * ss / (1 + TL));
  };
  const dEdK = (EE(K + dK) - EE(K - dK)) / (2 * dK);
  const Cv = -beta * beta * J * dEdK;                          /* Cv = dE/dT = −β²·dE/dβ = −β²J·dE/dK */
  /* 环上两点关联：⟨σ_iσ_j⟩ = (t^d + t^{L−d})/(1 + t^L)，d=|i−j|。χ = (β/N)Σ_{ij}⟨σ_iσ_j⟩。 */
  let sum = 0;
  for (let i = 0; i < L; i++) for (let j = 0; j < L; j++) {
    const dd = Math.abs(i - j); sum += (Math.pow(t, dd) + Math.pow(t, L - dd)) / (1 + tl);
  }
  return { lnZ, E, Cv, chi: beta * sum / L, t, lambdaP: 2 * Math.cosh(K), lambdaM: 2 * Math.sinh(K) };
};
/* Kramers–Wannier 对偶：sinh(2β_c J)=1 ⇒ β_c = ln(1+√2)/2、T_c = 2/ln(1+√2) ≈ 2.26919 */
MC.betaC = Math.log(1 + Math.SQRT2) / 2;
MC.TC = 2 / Math.log(1 + Math.SQRT2);
/* Onsager 自发磁化（T<T_c）：M = [1 − sinh(2βJ)^{−4}]^{1/8}——指数 1/8 是本站第 3 章要量的靶 */
MC.onsagerM = function (beta, J = 1) {
  const s = Math.sinh(2 * beta * J);
  return s >= 1 ? Math.pow(1 - Math.pow(s, -4), 1 / 8) : 0;
};
/* 小格精确枚举：L=2,3,4 时 2^{L²} ≤ 65536 个态可以全举。返回 g(E)（简并度）与 (E,|M|) 联合表。 */
MC.densityOfStates = function (L, J = 1) {
  const N = L * L, g = new Map(), gm = new Map(), s = new Int8Array(N);
  const wrap = a => (a + L * L) % (L * L);
  const rec = k => {
    if (k === N) {
      let E = 0, M = 0;
      for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
        const q = j * L + i; s[q] = s[q] | 0;
        E -= J * s[q] * (s[j * L + ((i + 1) % L)] + s[((j + 1) % L) * L + i]);
      }
      for (let i = 0; i < N; i++) M += s[i];
      E = Math.round(E); M = Math.abs(M);
      g.set(E, (g.get(E) || 0) + 1);
      const kk = E + '|' + M; gm.set(kk, (gm.get(kk) || 0) + 1);
      return;
    }
    s[k] = -1; rec(k + 1); s[k] = 1; rec(k + 1);
  };
  if (N > 16) return null;
  rec(0);
  return { g, gm, N };
};
/* 由 g(E) 求正则热力学量：全部用 lnZ 对 β 的导数，与转移矩阵同一条路。
   注意平移因子：Σ g e^{−(e−emin)β} 已经带了 e^{eminβ}，再补一次 emin·β 会把 lnZ 的导数整体带偏
   （本站实测：那样算出来的 ⟨E⟩ 连符号都是反的）。 */
MC.thermoFromDos = function (g, beta) {
  const es = [...g.keys()];
  let emin = Infinity; for (const e of es) emin = Math.min(emin, e);
  const lnZ = b => { let s = 0; for (const e of es) s += g.get(e) * Math.exp(-(e - emin) * b); return Math.log(s) - emin * b; };
  const d = 1e-5;
  const E = -(lnZ(beta + d) - lnZ(beta - d)) / (2 * d);
  const d2 = (lnZ(beta + d) - 2 * lnZ(beta) + lnZ(beta - d)) / (d * d);
  return { E, Cv: beta * beta * d2, lnZ: lnZ(beta), varE: d2 };
};
/* 由 (E,|M|) 联合表求磁化率与 Binder 累积量。h=0 时 ⟨M⟩=0（自旋翻转对称），
   所以 χ = β⟨M²⟩/N 直接成立，不需要减均值。 */
MC.thermoFromM = function (gm, beta, N) {
  let Z = 0, m2 = 0, m4 = 0, E = 0, emin = Infinity;
  for (const k of gm.keys()) emin = Math.min(emin, +k.split('|')[0]);
  for (const [k, c] of gm) {
    const p = k.split('|'), e = +p[0], m = +p[1] / N;
    const w = c * Math.exp(-(e - emin) * beta);
    Z += w; m2 += w * m * m; m4 += w * m * m * m * m; E += w * e;
  }
  m2 /= Z; m4 /= Z;
  return { m2, m4, binder: 1 - m4 / (3 * m2 * m2), chi: beta * m2, E: E / Z };
};
/* 单链马尔可夫矩阵的谱：Metropolis 在 1D 环上只对 2^L 个态转移（L≤6 ⇒ 64×64 全矩阵）。
   细致平衡 ⇒ P 与对称矩阵 S = D^{1/2}PD^{−1/2} 相似 ⇒ 特征值全实、λ₁=1；
   弛豫时间 τ = −1/ln|λ₂| 是**可证明**的渐近衰减率，拿来跟实测自相关对表。 */
MC.markovRing = function (L, beta, J = 1) {
  const N = 1 << L, pi = new Float64Array(N), P = [];
  const en = s => { let E = 0; for (let i = 0; i < L; i++) E -= J * s[i] * s[(i + 1) % L]; return E; };
  const bits = st => { let m = 0; for (let i = 0; i < L; i++) if (st[i] > 0) m |= 1 << i; return m; };
  for (let a = 0; a < N; a++) {
    const s = new Int8Array(L); for (let i = 0; i < L; i++) s[i] = (a >> i) & 1 ? 1 : -1;
    const row = new Float64Array(N), Ea = en(s);
    for (let i = 0; i < L; i++) {
      s[i] = -s[i]; const Eb = en(s);
      const p = 1 / L * Math.min(1, Math.exp(-beta * (Eb - Ea)));
      row[bits(s)] += p; s[i] = -s[i];
      row[a] += 1 / L - p;                                  /* 拒绝 = 原地不动：这 1/L 别丢 */
    }
    P.push(row);
  }
  for (let a = 0; a < N; a++) {                              /* 正则分布 π ∝ e^{−βE(a)}（同能简并，逐态权重） */
    const s = new Int8Array(L); for (let i = 0; i < L; i++) s[i] = (a >> i) & 1 ? 1 : -1;
    pi[a] = Math.exp(-beta * en(s));
  }
  let sp = 0; for (const v of pi) sp += v; for (let a = 0; a < N; a++) pi[a] /= sp;
  const S = [];
  for (let a = 0; a < N; a++) {
    const r = new Float64Array(N);
    for (let b = 0; b < N; b++) r[b] = Math.sqrt(pi[a] / pi[b]) * P[a][b];
    S.push(r);
  }
  for (let a = 0; a < N; a++) for (let b = a + 1; b < N; b++) {           /* 数值对称化：抹掉 √(πa/πb) 的舍入不对称 */
    const m = 0.5 * (S[a][b] + S[b][a]); S[a][b] = m; S[b][a] = m;
  }
  const ev = MC.jacobiEigen(S);
  ev.sort((x, y) => y - x);
  const abs = ev.map(Math.abs).sort((x, y) => y - x);
  const tau = abs[1] < 1 ? -1 / Math.log(abs[1]) : Infinity;
  /* 时间单位必须写在名字里：这个矩阵的"一步"是**一次随机选点提议**，
     而章节和采样链走的都是"一扫描 = L 次提议"。不除这个 L，实测 τ_int 会小 L 倍，
     看起来像"马尔可夫矩阵算错了"，其实是对表的人自己换了钟。 */
  return { N, L, pi, P, eigs: ev, lambda2: abs[1], tau, tauSweep: tau / L };
};
/* 精确 C(t)/C(0)：把观测量当成向量，反复乘转移矩阵。
   这是"采样估计器本身对不对"的裁判——τ_int 不再靠猜窗口。
   注意 t 的单位与 mk.P 一致：**一次随机选点提议**。要按扫描比就除以 L。 */
MC.exactACF = function (mk, obs, maxLag) {
  const N = mk.N, P = mk.P, pi = mk.pi;
  let mean = 0; for (let a = 0; a < N; a++) mean += pi[a] * obs[a];
  const o = new Float64Array(N); for (let a = 0; a < N; a++) o[a] = obs[a] - mean;
  let c0 = 0; for (let a = 0; a < N; a++) c0 += pi[a] * o[a] * o[a];
  let v = Float64Array.from(o);
  const out = [];
  for (let t = 0; t <= maxLag; t++) {
    let c = 0; for (let a = 0; a < N; a++) c += pi[a] * o[a] * v[a];
    out.push(c0 > 0 ? c / c0 : 0);
    const nv = new Float64Array(N);
    for (let a = 0; a < N; a++) { const row = P[a]; let s = 0; for (let b = 0; b < N; b++) s += row[b] * v[b]; nv[a] = s; }
    v = nv;
  }
  return out;
};
/* 1D 环的精确简并表 g(E)：2^L 个态直接枚举（L≤16 都跑得动）。
   有了它，"采样分布 + βE 应当等于 ln g(E)"就是细致平衡的可判据形式。 */
MC.ringDos = function (L, J = 1) {
  const g = new Map(), N = 1 << L;
  for (let a = 0; a < N; a++) {
    let E = 0;
    for (let i = 0; i < L; i++) E -= J * (((a >> i) & 1) ? 1 : -1) * (((a >> ((i + 1) % L)) & 1) ? 1 : -1);
    E = Math.round(E); g.set(E, (g.get(E) || 0) + 1);
  }
  return g;
};
/* 由 g(E) 求精确的能量分布与配分函数（同一份枚举给全温谱） */
MC.boltzmannFromDos = function (g, beta) {
  const es = [...g.keys()];
  let emin = Infinity; for (const e of es) emin = Math.min(emin, e);
  let Z = 0; for (const e of es) Z += g.get(e) * Math.exp(-(e - emin) * beta);
  const p = new Map();
  for (const e of es) p.set(e, g.get(e) * Math.exp(-(e - emin) * beta) / Z);
  return { p, lnZ: Math.log(Z) + emin * beta };
};
/* 实对称矩阵的全部特征值：循环 Jacobi。规模 ≤64×64，一次排序扫描即可。 */
MC.jacobiEigen = function (Ain, sweeps = 30) {
  /* 循环 Jacobi。两处必要的加速（256×256 的转移矩阵是主画布上最贵的一次性计算）：
     ① 收敛判据用**相对**剩余非对角量——绝对阈值 1e-26 对概率矩阵（元素 ~1/L）太苛刻，会白跑十几轮；
     ② 差值远大于元素的非对角项直接跳过旋转（标准做法），这一步省掉的是内层 O(n) 的两个循环。 */
  const n = Ain.length, A = Ain.map(r => Float64Array.from(r));
  let off0 = 0;
  for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off0 += A[i][j] * A[i][j];
  for (let sw = 0; sw < sweeps; sw++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += A[i][j] * A[i][j];
    if (off < 1e-20 * Math.max(off0, 1e-300)) break;
    for (let p = 0; p < n; p++) for (let q = p + 1; q < n; q++) {
      const apq = A[p][q]; if (Math.abs(apq) < 1e-300) continue;
      const app = A[p][p], aqq = A[q][q];
      if (Math.abs(apq) < 1e-15 * Math.abs(app - aqq)) continue;         /* 旋转角太小，改了也只在舍入位 */
      const theta = (aqq - app) / (2 * apq);
      const t = (theta >= 0 ? 1 : -1) / (Math.abs(theta) + Math.sqrt(1 + theta * theta));
      const c = 1 / Math.sqrt(1 + t * t), s = t * c;
      for (let k = 0; k < n; k++) {
        const akp = A[k][p], akq = A[k][q];
        A[k][p] = c * akp - s * akq; A[k][q] = s * akp + c * akq;
      }
      for (let k = 0; k < n; k++) {
        const akp = A[p][k], akq = A[q][k];
        A[p][k] = c * akp - s * akq; A[q][k] = s * akp + c * akq;
      }
    }
  }
  const out = []; for (let i = 0; i < n; i++) out.push(A[i][i]);
  return out;
};

/* ---------- Wang–Landau 随机行走 ---------- */
MC.wangLandau = class {
  constructor(L, J = 1, seed = 7) {
    this.L = L; this.J = J; this.N = L * L;
    this.Emin = -2 * this.N; this.Estep = 2;                       /* L=3 的周期环单翻转可改 ±4 ⇒ 步长取 2 才对任何 L 都安全 */
    this.nb = (4 * this.N) / this.Estep + 1;
    this.lnE = new Float64Array(this.nb).fill(0);
    this.hist = new Float64Array(this.nb).fill(0);
    this.s = new MC.Lattice(L, seed);
    this.f = Math.exp(1.0);
    this.E = this.s.energy(J);
    this.bell = 0; this.visits = 0;
  }
  /* Wang–Landau 的能量网格必须和模型的能级结构对齐：2D 周期 Ising 的 E ≡ −2N (mod 4)，
     桶若按 2 划分就永远有一半天数空着，"所有桶都访问过"的判据永远不满足 ⇒ f 永不下降、
     ln g 停在初始值（本站实测偏差 30 个自然对数）。allowed 传进来就是可达能级的下标表。 */
  setAllowed(es) { this.allowed = new Set(es.map(e => this.binOf(e))); return this; }
  binOf(E) { return Math.round((E + 2 * this.N) / this.Estep); }
  step() {
    const L = this.L, s = this.s, r = s.rng, J = this.J, lf = Math.log(this.f);
    for (let m = 0; m < this.N; m++) {
      const i = r.int(L), j = r.int(L), sp = j * L + i, sg = s.st[sp];
      const nb = s.st[s.idx(i + 1, j)] + s.st[s.idx(i - 1, j)] + s.st[s.idx(i, j + 1)] + s.st[s.idx(i, j - 1)];
      const dE = 2 * J * sg * nb, b0 = this.binOf(this.E), b1 = this.binOf(this.E + dE);
      if (r.u() < Math.exp(this.lnE[b0] - this.lnE[b1])) {
        s.st[sp] = -sg; this.E += dE; this.hist[b1]++; this.visits++;
        this.lnE[b1] += lf;
      } else {
        /* 被拒时"留在 b0"同样是一次访问：不给它加 ln f，随机行走就永远不把高能量的桶抬起来，
           直方图永远不平 ⇒ ln g 在两端错到十几个自然对数（本站踩过，偏差 16.2）。 */
        this.hist[b0]++; this.visits++; this.lnE[b0] += lf;
      }
    }
    this.bell++;
    /* 修正因子：每 200 次扫描检查一次"最少的桶是否达到平均的 80 %"（扁直方图判据）。
       只在**可达**桶上取最小值：能量网格与能级结构错位时，不可达桶永远为 0，判据就永不满足。 */
    if (this.bell % 200 === 0) {
      const h = this.hist, list = this.allowed ? [...this.allowed] : [...h.keys()];
      let mn = Infinity, sm = 0, c = 0;
      for (const b of list) { if (h[b] > 0) { mn = Math.min(mn, h[b]); sm += h[b]; c++; } }
      const avg = sm / Math.max(1, c);
      if (c === list.length && mn >= 0.8 * avg) {
        this.f = Math.sqrt(this.f); this.hist.fill(0); this._r = (this._r || 0) + 1;
      }
    }
    return this;
  }
  get reductions() { return this._r || 0; }
  /* 由 ln g(E) 直接做正则平均 ⇒ 一次模拟给全温谱（这就是重加权 reweighting 的全部要点）。
     权重只认 ln g：直方图是"走得到哪里"的证据，不是态密度的一部分，别乘进去。 */
  dos(beta) {
    let Z = 0, E = 0, E2 = 0;
    const es = [];
    for (let b = 0; b < this.nb; b++) es.push(-2 * this.N + b * this.Estep);
    const list = this.allowed ? [...this.allowed] : es.map((e, b) => b);
    let lnMax = -Infinity;
    for (const b of list) lnMax = Math.max(lnMax, this.lnE[b] - beta * es[b]);
    for (const b of list) {
      const w = Math.exp(this.lnE[b] - beta * es[b] - lnMax), e = es[b];
      Z += w; E += w * e; E2 += w * e * e;
    }
    const mE = E / Z, v = E2 / Z - mE * mE;
    return { E: mE, Cv: beta * beta * v, Z: Math.exp(lnMax) * Z, lnZ: lnMax + Math.log(Z) };
  }
}

/* ---------- q 态 Potts 模型：一阶相变的舞台 ---------- */
/* H = −J Σ_{⟨ij⟩} δ_{σ_iσ_j}，σ ∈ {0…q−1}。方格上的自对偶点是解析的：e^{βt J} = 1 + √q。
   q=2 就是 Ising（δ = (1+σσ′)/2 ⇒ 只差一个常数与 β 的伸缩），于是 ln(1+√2)/2 必须等于
   本站第 2 章用的 MC.betaC——Potts 实现有一个免费的裁判。 */
MC.pottsBetaC = q => Math.log(1 + Math.sqrt(q));
MC.Potts = class {
  constructor(L, q, seed) {
    this.L = L; this.q = q; this.N = L * L; this.J = 1;
    this.st = new Int8Array(this.N); this.rng = MC.rng(seed >>> 0);
    for (let i = 0; i < this.N; i++) this.st[i] = this.rng.int(q);
  }
  idx(i, j) { const L = this.L; return ((j + L) % L) * L + ((i + L) % L); }
  energy(J = this.J) {
    const L = this.L; let b = 0;
    for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
      const s = this.st[j * L + i];
      if (s === this.st[this.idx(i + 1, j)]) b++;
      if (s === this.st[this.idx(i, j + 1)]) b++;
    }
    return -J * b;
  }
  /* 有序度：最大颜色的占比，归一到 有序=1 / 无序=0（无序时每个颜色 ≈1/q） */
  mag() {
    const L = this.L, q = this.q, c = new Int32Array(q);
    for (let i = 0; i < L * L; i++) c[this.st[i]]++;
    let mx = 0; for (let a = 0; a < q; a++) mx = Math.max(mx, c[a]);
    return (q * mx / (L * L) - 1) / (q - 1);
  }
  metropolis(beta, sweeps = 1, J = this.J) {
    const L = this.L, q = this.q, st = this.st, r = this.rng, nb = new Int32Array(q);
    let acc = 0, att = 0;
    for (let s = 0; s < sweeps * L * L; s++) {
      const i = r.int(L), j = r.int(L), k = j * L + i, c0 = st[k];
      nb.fill(0);
      nb[st[this.idx(i + 1, j)]]++; nb[st[this.idx(i - 1, j)]]++;
      nb[st[this.idx(i, j + 1)]]++; nb[st[this.idx(i, j - 1)]]++;
      /* 新颜色从 q−1 个里等概率取：提议分布对称，细致平衡只剩玻尔兹曼因子 */
      let c1 = r.int(q - 1); if (c1 >= c0) c1++;
      const dE = J * (nb[c0] - nb[c1]);
      att++;
      if (dE <= 0 || r.u() < Math.exp(-beta * dE)) { st[k] = c1; acc++; }
    }
    this.accRate = acc / Math.max(1, att);
    return this;
  }
}
/* 没有 Swendsen–Wang：给团簇重新抽颜色必须避开邻团同色，那一步让"单团簇翻转"不再是马尔可夫
   更新（Ching–Hwang 判据）。Wolff 之所以能用，是因为 Ising 的团簇翻过去还是合法组态。 */

/* 全举 q^{L²} 个态：q=3,L=3 ⇒ 19683；q=10,L=2 ⇒ 10000；q=2,L=4 ⇒ 65536。返回 g(E)。 */
MC.pottsDos = function (L, q, J = 1, maxStates = 4e6) {
  if (Math.pow(q, L * L) > maxStates) return null;
  const N = L * L, g = new Map(), s = new Int8Array(N);
  const rec = k => {
    if (k === N) {
      let b = 0;
      for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
        const q0 = j * L + i;
        if (s[q0] === s[j * L + ((i + 1) % L)]) b++;
        if (s[q0] === s[((j + 1) % L) * L + i]) b++;
      }
      const E = Math.round(-J * b);
      g.set(E, (g.get(E) || 0) + 1);
      return;
    }
    for (let c = 0; c < q; c++) { s[k] = c; rec(k + 1); }
  };
  rec(0);
  return { g, N, states: Math.pow(q, N) };
};

/* ---------- 通用 Wang–Landau：把"怎么走一步"交给模型 ---------- */
/* 与 MC.wangLandau（Ising 专用、第 5 章已定版）同一套纪律：拒绝也加 ln f、平坦判据只在可达桶上取
   最小值、每 200 个铃铛检查一次、√f 降阶。model 需要提供 {n, emin, estep, nb, energy(), propose(r), accept()}。 */
MC.flatLandau = class {
  constructor(model, f0 = 1, cover = 1) {
    this.m = model; this.lnE = new Float64Array(model.nb); this.hist = new Float64Array(model.nb);
    this.E = model.energy(); this.f = Math.exp(f0); this.bell = 0; this.visits = 0; this._r = 0;
    this.seen = new Uint8Array(model.nb); this.seen[this.binOf(this.E)] = 1; this.dead = 0; this.starved = 0;
    /* cover < 1：允许"可达集里有极少数至今没去过的桶"也要肯降阶。默认 1 = 老行为（必须全覆盖）。
       为什么要这个开关：实测平均场 Potts（N=60、q=10，可达集由 g(B) 精确给定）有 1 个桶在
       1.2×10⁷ 次访问里没被落到过 ⇒ 降阶永远不触发 ⇒ lnE 无界地长（跨度 1260→10737 nat，
       约每访问一次长 1 nat），而越长的梯度越把那个桶锁死——一个饿桶毁掉整次学习。 */
    this.cover = cover;
  }
  binOf(E) { return Math.round((E - this.m.emin) / this.m.estep); }
  setAllowed(es) { this.allowed = new Set(es.map(e => this.binOf(e))); return this; }
  step(sweeps = 1) {
    const m = this.m, r = m.lattice ? m.lattice.rng : m.rng, lf = Math.log(this.f), seen = this.seen, al = this.allowed;
    for (let s = 0; s < sweeps * m.n; s++) {
      const b0 = this.binOf(this.E), dE = m.propose(r), b1 = this.binOf(this.E + dE);
      /* 目标桶不在可达集里就必须硬拒：lnE 在未访问桶上是 0，而可达桶的 lnE 上百 nat，
         于是 exp(lnE[b0]−0) 恒 ≥1 ⇒ 走得出、回不来（exp(0−lnE)≈e^{-150}），整条链漏进空桶里
         再也采不到支撑集。本站在平均场 Potts（g(B) 精确给定支撑）上实测到这个泄漏。 */
      const legal = !al || al.has(b1);
      /* 判据只看 ln ĝ 之差，绝不能加"dE≤0 就无条件接受"的捷径：降能量方向 g 更小，
         省掉那个 <1 的因子等于把行走推到低能端，直方图立刻不平（本站写第一版时踩过）。 */
      if (legal && r.u() < Math.exp(this.lnE[b0] - this.lnE[b1])) { m.accept(dE); this.E += dE; this.hist[b1]++; this.lnE[b1] += lf; seen[b1] = 1; }
      else { this.hist[b0]++; this.lnE[b0] += lf; }
      seen[b0] = 1; this.visits++;
    }
    this.bell++;
    /* 修正因子：每 200 个铃铛检查一次。可达集未知时（allowed 没给）只能改用"已经访问过的桶"，
       但这条捷径有代价，所以 autoList() 要求能谱两端都碰过才认账，并把死桶数单独摆出来。 */
    if (this.bell % 200 === 0) {
      const h = this.hist, list = this.allowed ? [...this.allowed] : this.autoList();
      if (!list) return this;
      let mn = Infinity, sm = 0, c = 0;
      for (const b of list) if (h[b] > 0) { mn = Math.min(mn, h[b]); sm += h[b]; c++; }
      this.starved = list.length - c;                        /* 可达但至今没去过的桶数，必须摆出来 */
      if (c >= Math.max(2, Math.ceil(this.cover * list.length)) && mn >= 0.8 * sm / c) { this.f = Math.sqrt(this.f); h.fill(0); this._r++; }
    }
    return this;
  }
  /* q≥3 时畴壁可以在三色交界处终结，未满足键数没有宇称规律（枚举 L=4、q=3 给出偏移
     1,2,3,5 不可达、6 以上全可达），所以可达集只能实测。seen 跨降阶累积，判据还要求
     能谱两端都碰过——第 1 章"只看有数的桶会被骗"那条教训在这里只能打折用，所以死桶数必须摆出来。 */
  autoList() {
    const s = this.seen, n = s.length;
    if (!s[0]) return null;
    let last = -1;
    for (let b = n - 1; b >= 0; b--) if (s[b]) { last = b; break; }
    if (last < n - 1) return null;
    const out = []; for (let b = 0; b < n; b++) if (s[b]) out.push(b);
    this.dead = n - out.length;
    return out;
  }
  get reductions() { return this._r; }
  dos(beta) {
    const m = this.m, list = this.allowed ? [...this.allowed] : (this.autoList() || [...m.range()]);
    let lnMax = -Infinity;
    for (const b of list) lnMax = Math.max(lnMax, this.lnE[b] - beta * m.energyOfBin(b));
    let Z = 0, E = 0, E2 = 0;
    for (const b of list) {
      const w = Math.exp(this.lnE[b] - beta * m.energyOfBin(b) - lnMax), e = m.energyOfBin(b);
      Z += w; E += w * e; E2 += w * e * e;
    }
    return { E: E / Z, Cv: beta * beta * (E2 / Z - (E / Z) ** 2), lnZ: lnMax + Math.log(Z) };
  }
};
/* Potts 版的行走模型：能级是整数（每根满足的键值 −J），所以 estep=1、桶数 2N+1。 */
MC.pottsModel = function (L, q, J = 1, seed = 11) {
  const lat = new MC.Potts(L, q, seed), nb = new Int32Array(q);
  let pk = 0, pc1 = 0;
  return {
    lattice: lat, rng: lat.rng, n: L * L, J, emin: -2 * L * L * J, estep: 1, nb: Math.round(2 * L * L * J) + 1,
    energy() { return lat.energy(J); },
    energyOfBin(b) { return this.emin + b * this.estep; },
    * range() { for (let b = 0; b < this.nb; b++) yield b; },
    /* 可达集不交给模型猜：q≥3 时未满足键数没有宇称规律，交给 WL 的实测可达集（autoList）。 */
    propose(r) {
      const L2 = lat.L, st = lat.st, i = r.int(L2), j = r.int(L2);
      pk = j * L2 + i; pc1 = st[pk];
      nb.fill(0);
      nb[st[lat.idx(i + 1, j)]]++; nb[st[lat.idx(i - 1, j)]]++;
      nb[st[lat.idx(i, j + 1)]]++; nb[st[lat.idx(i, j - 1)]]++;
      let c = r.int(q - 1); if (c >= pc1) c++;
      const c0 = pc1; pc1 = c;
      return J * (nb[c0] - nb[c]);
    },
    accept() { lat.st[pk] = pc1; }
  };
};

/* ---------- 平行回火（多重正则系综） ---------- */
/* nT 条链各守一个 β，隔一步尝试相邻交换：accept min(1, e^{(β_i−β_{i+1})(E_i−E_{i+1})})。
   交换只是重排标签 ⇒ 联合分布不变 ⇒ 每条链仍守自己 β 的玻尔兹曼分布，这一条可以拿枚举直接对表。
   nT=1 就退化成普通 Metropolis，于是"单链 vs 回火"是同一份代码的两个读数，不是两个引擎。 */
MC.ptPotts = class {
  constructor(L, q, betas, J = 1, seed = 5) {
    this.L = L; this.q = q; this.J = J;
    this.b = betas.slice().sort((a, x) => a - x);
    this.lat = this.b.map((bt, i) => new MC.Potts(L, q, seed + 1013 * i));
    this.E = this.lat.map(l => l.energy(J));
    this.rng = MC.rng(seed + 7);
    this.trial = 0; this.swapAcc = 0; this.t = 0; this.off = 0;
    this.tagPos = 0;                         /* 被盯住的那个组态现在住在第几号链上（穿隧用它计步） */
  }
  get nT() { return this.b.length; }
  get swapRate() { return this.swapAcc / Math.max(1, this.trial); }
  step(sweeps = 1) {
    const b = this.b, lat = this.lat, J = this.J, n = b.length;
    for (let s = 0; s < sweeps; s++) {
      for (let i = 0; i < n; i++) { lat[i].metropolis(b[i], 1, J); this.E[i] = lat[i].energy(J); }
      this.off ^= 1;
      for (let i = this.off; i + 1 < n; i += 2) {
        const x = (b[i] - b[i + 1]) * (this.E[i] - this.E[i + 1]);
        this.trial++;
        if (x >= 0 || this.rng.u() < Math.exp(x)) {
          let t = lat[i]; lat[i] = lat[i + 1]; lat[i + 1] = t;
          t = this.E[i]; this.E[i] = this.E[i + 1]; this.E[i + 1] = t;
          if (this.tagPos === i) this.tagPos = i + 1; else if (this.tagPos === i + 1) this.tagPos = i;
          this.swapAcc++;
        }
      }
      this.t++;
    }
    return this;
  }
};

/* ---------- 平均场 Potts：能量只依赖颜色计数，所以自由能面可以整条算出来 ---------- */
/* H = −(1/2N) Σ_{i≠j} δ_{σ_iσ_j}（完全图：每对点一根键）。给定占据数 {n_c}，
   B = Σ_c n_c(n_c−1) = 满足键数的两倍，E = −B/2N ⇒ 能量是计数的函数，于是 g(B) 可以
   **精确枚举**：把 N 的"至多 q 部分划分"过一遍，每个划分乘上标号数 q!/Π m_j! 与多重数 N!/Π n_c!。
   完全图上的 q>4 一阶相变，两相之间的势垒是**广延**的（ΔF ∝ N，不是短程的 σ̂L），
   所以穿隧时间按 e^{cN} 长——这条等式可以逐点对表，也正是第 8 章成核理论要用的那套账。 */
MC.mfE = (B, N) => -B / (2 * N);
MC.lfac = (() => { const a = new Float64Array(4096); for (let n = 1; n < a.length; n++) a[n] = a[n - 1] + Math.log(n); return a; })();
MC.mfPottsDos = function (N, q) {
  const lf = MC.lfac, bmax = N * (N - 1), acc = new Float64Array(bmax + 1), C = N * Math.log(q);
  /* 非增占据数 + 游程：标号数 = q!/Π m_j!，组态数 = N!/Π n_c!。
     叶子上的 q 循环折进递归里（每层 O(1)），将 1/N² 的桶从 Map+log-sum-exp 换成定标后的
     普通浮点累加——同一份能谱，快一个量级。 */
  const walk = (c, left, hi, B, lnw, prev, run) => {
    if (c === q - 1) {
      if (left > hi) return;
      const n = left, nl = lnw - lf[n];
      acc[B + n * (n - 1)] += Math.exp(nl - lf[n === prev ? run + 1 : run] - C);
      return;
    }
    const rest = q - c, top = Math.min(hi, left);
    for (let n = top; n >= 0; n--) {
      if (left - n > n * (rest - 1)) break;        /* 剩下的每格最多 n：装不下，再小也不行 ⇒ 剪枝 */
      if (n === prev) walk(c + 1, left - n, n, B + n * (n - 1), lnw - lf[n], n, run + 1);
      else walk(c + 1, left - n, n, B + n * (n - 1), lnw - lf[n] - lf[run], n, 1);
    }
  };
  walk(0, N, N, 0, lf[q] + lf[N], -1, 0);
  const g = new Map();
  for (let B = 0; B <= bmax; B++) if (acc[B] > 0) g.set(B, Math.log(acc[B]) + C);
  return { g, N, q };
};
/* 单位自旋的自由能密度 φ(x) = e(x) + T·[x ln x + (1−x)ln(1−x) − (1−x)ln(q−1)]，
   x = 主色占据分数，其余 q−1 色均分（给定 x 时能量与熵同时取极值 ⇒ 这条路径是精确的）。
   驻点条件 φ′(x)=0 解出驻点支上的温度 T(x)，代回等自由能条件 φ(x)=φ(1/q) 给共存点。 */
MC.mfPhi = function (x, q, T) {
  const s = v => v > 0 ? v * Math.log(v) : 0;
  return -0.5 * (x * x + (1 - x) * (1 - x) / (q - 1)) + T * (s(x) + s(1 - x) - (1 - x) * Math.log(q - 1));
};
MC.mfT = (x, q) => (q * x - 1) / ((q - 1) * Math.log((q - 1) * x / (1 - x)));
MC.mfCoex = function (q) {
  const xd = 1 / q, resid = x => { const T = MC.mfT(x, q); return MC.mfPhi(x, q, T) - MC.mfPhi(xd, q, T); };
  let a = null, b = null, x0 = xd + 1e-4, f0 = resid(x0);
  for (let i = 1; i <= 20000 && a === null; i++) {
    const x = x0 + (1 - 1e-6 - x0) * i / 20000, fx = resid(x);
    if (Math.sign(fx) !== Math.sign(f0)) { a = x0; b = x; }
    x0 = x; f0 = fx;
  }
  if (a === null) return null;                        /* q ≤ 4：没有非平凡根 ⇒ 相变连续 */
  for (let it = 0; it < 100; it++) {
    const m = (a + b) / 2;
    if (Math.sign(resid(m)) === Math.sign(resid(a))) a = m; else b = m;
  }
  const xs = (a + b) / 2, T = MC.mfT(xs, q);
  return { T, beta: 1 / T, x: xs, uOrd: -0.5 * (xs * xs + (1 - xs) ** 2 / (q - 1)), uDis: -0.5 / q, latent: 0.5 * (xs * xs + (1 - xs) ** 2 / (q - 1)) - 0.5 / q, sOrd: -xs * Math.log(xs) - (1 - xs) * Math.log((1 - xs) / (q - 1)), q };
};
/* φ′(x) 有解析式（驻点条件就是前面那条自洽方程），所以极小/鞍点用变号二分找，不靠网格取最大。
   势垒 ΔF = N·[φ(鞍) − φ(全局极小)]：完全图上是广延的，短程格点上才是表面项 σ̂L。 */
MC.mfDphi = (x, q, T) => -(q * x - 1) / (q - 1) - T * Math.log((1 - x) / (x * (q - 1)));
MC.mfStationary = function (q, T) {
  const out = [], n = 4000;
  /* 取样点带一个非二进制偏移：x=1/q 与 x=1/2 都是解析驻点，若正好压在格点上，φ′ 的符号
     由舍入噪声决定，变号判据会把根整个丢掉（q=64 就是这样漏掉两个极小值的）。 */
  const at = i => MC.mfDphi((i + 0.37) / n, q, T);
  let pv = at(0);
  for (let i = 1; i < n; i++) {
    const v = at(i);
    if (pv * v <= 0 && !(i > 1 && pv === 0)) {
      let a = (i - 1 + 0.37) / n, b = (i + 0.37) / n;
      if (v === 0) { a = b; }
      for (let k = 0; k < 60; k++) {
        const m = (a + b) / 2;
        if (MC.mfDphi(a, q, T) * MC.mfDphi(m, q, T) > 0) a = m; else b = m;
      }
      const r = (a + b) / 2, h = 1e-5;
      out.push({ x: r, phi: MC.mfPhi(r, q, T), min: MC.mfDphi(r + h, q, T) > MC.mfDphi(r - h, q, T) });
    }
    pv = v;
  }
  return out;
};
MC.mfBarrier = function (q, T) {
  const s = MC.mfStationary(q, T);
  const dis = s.find(e => Math.abs(e.x - 1 / q) < 1e-6 && e.min);
  const ord = s.filter(e => e.min && e.x > 1 / q + 1e-6).sort((a, b) => a.phi - b.phi)[0];
  if (!dis || !ord) return null;
  const sad = s.filter(e => !e.min && e.x > dis.x && e.x < ord.x).sort((a, b) => b.phi - a.phi)[0];
  if (!sad) return null;
  const u = x => -0.5 * (x * x + (1 - x) * (1 - x) / (q - 1));
  return { xd: dis.x, xOrd: ord.x, xs: sad.x, dphi: sad.phi - Math.min(dis.phi, ord.phi), phiDis: dis.phi, phiOrd: ord.phi, uDis: u(dis.x), uOrd: u(ord.x), T, q };
};
/* 双峰读数：分离点由解析给出（不去搜局部极大），左右各取条件极大、中间取条件极小。
   精确曲线在两端单调，"列出所有局部极大再挑最高"那套会把边界当成第二峰。
   势垒对**窗口求和后的剖面**取极大：B = Σn²−N 有"平方和"的数论空隙（N=40 的 B=922 只有
   (29,11,0…) 一种占据数凑得出来，ln g 比左右两桶各低 6），单桶极小值会把势垒夸大到 17 个自然对数，
   而实测穿隧只要 200 次扫描。峰与谷都用同一个窗口 ⇒ 窗口宽度在比值里抵消。 */
MC.twoWell = function (xs, P, sep, W) {
  const w = W === undefined ? 3 : W, n = P.length;
  const S = new Float64Array(n);
  for (let i = 0; i < n; i++) { let s = 0; for (let j = Math.max(0, i - w); j <= Math.min(n - 1, i + w); j++) s += P[j]; S[i] = s; }
  let lo = -1, hi = -1;
  for (let i = 0; i < n; i++) {
    if (xs[i] < sep) { if (lo < 0 || S[i] > S[lo]) lo = i; }
    else { if (hi < 0 || S[i] > S[hi]) hi = i; }
  }
  if (lo < 0 || hi < 0 || lo === hi) return null;
  let v = lo; for (let i = lo; i <= hi; i++) if (S[i] < S[v]) v = i;
  if (v === lo || v === hi) return null;
  let tot = 0, wL = 0, wR = 0;
  for (let i = 0; i < n; i++) { tot += P[i]; if (xs[i] < sep) wL += P[i]; else wR += P[i]; }
  if (!(tot > 0 && wL > 0 && wR > 0)) return null;
  return {
    lo: xs[lo], hi: xs[hi], saddle: xs[v], W: w,
    dF: Math.log(Math.max(S[lo], S[hi]) / S[v]),
    dFraw: Math.log(Math.max(P[lo], P[hi]) / P[v]),
    wLo: wL / tot, wHi: wR / tot
  };
};
/* 划分计数：P(n, 每部分 ≤ k) 的递推 P(n,k) = P(n,k−1) + P(n−k,k)，就地升序累加。
   用它先判这一组 (N,q) 的能谱枚举得起枚举不起——叶子数就是这个数，页面要按最慢的引擎给预算。 */
MC.mfPartCount = function (n, k) {
  const dp = new Float64Array(n + 1); dp[0] = 1;
  for (let j = 1; j <= k; j++) for (let i = j; i <= n; i++) dp[i] += dp[i - j];
  return dp[n];
};
MC.mfEnumerable = function (N, q, budget) { return MC.mfPartCount(N, q) <= (budget || 2e6); };
/* 动力学：占据数表 + B，单点翻转 ΔE = (n_a − n_c − 1)/N 是 O(1) 的。 */
MC.mfPotts = class {
  constructor(N, q, seed) {
    this.N = N; this.q = q; this.rng = MC.rng(seed >>> 0);
    this.st = new Int8Array(N); this.n = new Int32Array(q); this.B = 0;
    for (let i = 0; i < N; i++) this.set(i, this.rng.int(q));
  }
  set(i, c) { const n = this.n[c]; this.B += 2 * n; this.n[c] = n + 1; this.st[i] = c; }
  unset(i) { const c = this.st[i], n = this.n[c] - 1; this.B -= 2 * n; this.n[c] = n; }
  energy() { return -this.B / (2 * this.N); }
  x() { let mx = 0; for (let c = 0; c < this.q; c++) mx = Math.max(mx, this.n[c]); return mx / this.N; }
  metropolis(beta, sweeps = 1) {
    const N = this.N, q = this.q, st = this.st, n = this.n, r = this.rng;
    let acc = 0, att = 0;
    for (let s = 0; s < sweeps * N; s++) {
      const i = r.int(N), a = st[i], na = n[a];
      let c = r.int(q - 1); if (c >= a) c++;
      const dE = (na - n[c] - 1) / N;
      att++;
      if (dE <= 0 || r.u() < Math.exp(-beta * dE)) { this.unset(i); this.set(i, c); acc++; }
    }
    this.accRate = acc / Math.max(1, att);
    return this;
  }
};

/* ---------- 自避行走（SAW）：方格与六角格 ---------- */
/* 方格上 N 步自避行走的条数 c_N 可以精确枚举到 N≈16（1.7×10⁷ 条，代价 ∝ c_N）。
   两条免费的裁判：① c_N 必被 4 整除（绕原点的 90° 旋转对行走是自由作用）；
   ② 小 N 的 ⟨R²⟩ 是可手推的分数：8/3、41/9、176/25。
   μ（连接常数）只在六角格上有严格值 √(2+√2)（Duminil-Copin–Smirnov 2012）；方格上没有闭式，
   所以本站把 μ 的锚放在六角格，方格那一栏只报外推读数。 */
const SAWX = [1, -1, 0, 0], SAWY = [0, 0, 1, -1];
/* 典范签名：把四个旋转里的字典序最小者当代表 ⇒ "同一条链转了个方向"算同一条 */
MC.sawCanon = function (px, py, N) {
  let best = null;
  for (let t = 0; t < 4; t++) {
    const x0 = px[0], y0 = py[0], a = [];
    for (let i = 0; i <= N; i++) {
      let dx = px[i] - x0, dy = py[i] - y0;
      if (t === 1) { const q = dx; dx = -dy; dy = q; } else if (t === 2) { dx = -dx; dy = -dy; } else if (t === 3) { const q = dx; dx = dy; dy = -q; }
      a.push(dx, dy);
    }
    const k = a.join(','); if (best === null || k < best) best = k;
  }
  return best;
};
MC.sawEnum = function (N, wantOrbits) {
  const S = 4 * N + 6, occ = new Uint8Array(S * S), c = new Float64Array(N + 1), r2 = new Float64Array(N + 1);
  const O = wantOrbits ? new Set() : null, cx0 = 2 * N + 2;
  c[0] = 1;
  let x = cx0, y = cx0; occ[y * S + x] = 1;
  const px = new Int32Array(N + 1), py = new Int32Array(N + 1); px[0] = cx0; py[0] = cx0;
  const rec = n => {
    if (n === N) { if (O) O.add(MC.sawCanon(px, py, N)); return; }
    for (let d = 0; d < 4; d++) {
      const nx = x + SAWX[d], ny = y + SAWY[d], k = ny * S + nx;
      if (occ[k]) continue;
      occ[k] = 1; x = nx; y = ny; px[n + 1] = nx; py[n + 1] = ny;
      const rx = nx - cx0, ry = ny - cx0;
      c[n + 1]++; r2[n + 1] += rx * rx + ry * ry;
      rec(n + 1);
      occ[k] = 0; x = px[n]; y = py[n];
    }
  };
  rec(0);
  return { c, r2, orbits: O ? O.size : null };
};
/* 六角格 = 砖墙表：A(i,j)–B(i,j)、A(i,j)–B(i,j−1)、A(i,j)–B(i−1,j)。每点度 3、面是六边形。
   代价 ~ μ^N ⇒ N=20 也只要 0.05 秒，所以 μ 与 γ 的拟合在这条格上做。 */
MC.hexEnum = function (NMAX) {
  const W = 2 * NMAX + 5, occ = new Uint8Array(W * W * 2), c = new Float64Array(NMAX + 1);
  const idx = (s, i, j) => ((j + NMAX + 2) * W + (i + NMAX + 2)) * 2 + s;
  const NA = [[0, 0, 1], [0, -1, 1], [-1, 0, 1]], NB = [[0, 0, 0], [0, 1, 0], [1, 0, 0]];
  c[0] = 1;
  let st = 0, i = 0, j = 0; occ[idx(0, 0, 0)] = 1;
  const rec = n => {
    const tabs = st === 0 ? NA : NB;
    if (n === NMAX) return;
    for (const [di, dj, ns] of tabs) {
      const ni = i + di, nj = j + dj, k = idx(ns, ni, nj);
      if (occ[k]) continue;
      const oi = i, oj = j, os = st;
      occ[k] = 1; st = ns; i = ni; j = nj; c[n + 1]++;
      rec(n + 1);
      occ[k] = 0; st = os; i = oi; j = oj;
    }
  };
  rec(0);
  return { c, mu: Math.sqrt(2 + Math.SQRT2) };
};
/* Rosenbluth（变体 a：只在空位里选 ⇒ 每步都能续上，除非被自己的圈围住。代价是权重 W=Π free_k 的方差随 N 指数长）
   E[W] 严格等于 c_N——"估计器无偏"最便宜的一次证明，页面上拿采样去撞它。 */
MC.sawGrow = function (N, r) {
  const S = 2 * N + 3, off = N + 1, occ = new Uint8Array(S * S);
  const px = new Int32Array(N + 1), py = new Int32Array(N + 1);
  let x = off, y = off, W = 1;
  occ[y * S + x] = 1; px[0] = x; py[0] = y;
  for (let n = 0; n < N; n++) {
    const free = [];
    for (let d = 0; d < 4; d++) if (!occ[(y + SAWY[d]) * S + x + SAWX[d]]) free.push(d);
    if (!free.length) return { px, py, n, W: 0, trapped: true };
    W *= free.length;
    const d = free[Math.floor(r.u() * free.length)];
    x += SAWX[d]; y += SAWY[d]; occ[y * S + x] = 1;
    px[n + 1] = x; py[n + 1] = y;
  }
  return { px, py, n: N, W, trapped: false };
};
/* 定长链的三种马尔可夫动力学：0=pivot（绕内部点做 4 个格点旋转），1=reptation（slithering snake）。
   两处最容易写错的：
   ① 重叠检验必须先把"要被搬走的旧尾巴"从占用集里删掉——旧尾巴还在集合里判碰撞，
      会把手柄减半（本站实测接受率 0.635→0.355），观测量却几乎不动，所以看不见；
   ② reptation 的新头允许落在旧尾位置上 ⇒ 同样要先腾空尾巴。 */
MC.saw = class {
  constructor(N, mode, seed) {
    this.N = N; this.mode = mode | 0; this.rng = MC.rng(seed >>> 0);
    this.px = new Int32Array(N + 1); this.py = new Int32Array(N + 1); this.used = new Set();
    for (let i = 0; i <= N; i++) { this.px[i] = i; this.py[i] = 0; this.used.add(this.k(i, 0)); }
    this.ok = 0; this.att = 0;
  }
  k(i, j) { return (this.px[i] + 8192) * 16384 + this.py[i] + 8192; }
  key(x, y) { return (x + 8192) * 16384 + y + 8192; }
  resetTo(g) { for (let i = 0; i <= this.N; i++) { this.px[i] = g.px[i]; this.py[i] = g.py[i]; } this.used = new Set(); for (let i = 0; i <= this.N; i++) this.used.add(this.key(this.px[i], this.py[i])); }
  step(times) {
    const N = this.N, r = this.rng;
    for (let s = 0; s < times; s++) { this.att++; if (this.mode === 0 ? this.pivot(r) : this.rept(r)) this.ok++; }
    return this;
  }
  pivot(r) {
    const N = this.N, px = this.px, py = this.py, used = this.used;
    const k = 1 + Math.floor(r.u() * (N - 1)), cx = px[k], cy = py[k], t = Math.floor(r.u() * 4);
    const co = [1, 0, -1, 0][t], si = [0, 1, 0, -1][t], m = N - k + 1;
    const nx = new Int32Array(m), ny = new Int32Array(m);
    for (let i = k; i <= N; i++) { const dx = px[i] - cx, dy = py[i] - cy; nx[i - k] = cx + dx * co - dy * si; ny[i - k] = cy + dx * si + dy * co; }
    const keep = [];
    for (let i = k + 1; i <= N; i++) { used.delete(this.key(px[i], py[i])); keep.push(this.key(px[i], py[i])); }
    for (let i = k + 1; i <= N; i++) if (used.has(this.key(nx[i - k], ny[i - k]))) { for (const q of keep) used.add(q); return false; }
    for (let i = k + 1; i <= N; i++) { px[i] = nx[i - k]; py[i] = ny[i - k]; used.add(this.key(px[i], py[i])); }
    return true;
  }
  rept(r) {
    const N = this.N, px = this.px, py = this.py, used = this.used;
    const d = Math.floor(r.u() * 4), nx = px[0] + SAWX[d], ny = py[0] + SAWY[d];
    const kn = this.key(nx, ny), kt = this.key(px[N], py[N]);
    used.delete(kt);
    if (used.has(kn)) { used.add(kt); return false; }
    for (let i = N; i >= 1; i--) { px[i] = px[i - 1]; py[i] = py[i - 1]; }
    px[0] = nx; py[0] = ny; used.add(kn);
    return true;
  }
  r2() { const dx = this.px[this.N] - this.px[0], dy = this.py[this.N] - this.py[0]; return dx * dx + dy * dy; }
  sig() { return MC.sawCanon(this.px, this.py, this.N); }
  get rate() { return this.ok / Math.max(1, this.att); }
};

/* ---------- 成核：固定 + 边界的盒子，临界核是约束剖面山顶上的那一点 ---------- */
/* 壁能走的是格点等周问题：面积 a 的液滴最少横 2⌈2√a⌉ 根键 ⇒ ΔE_min(a) = 4J⌈2√a⌉。
   方格上这是闭式（矩形的周长可以逐档枚举验证），连续圆盘的 ΔG*=πσ²/Δg² 只是它的渐近形。 */
MC.nucIso = (a, J = 1) => 4 * J * Math.ceil(2 * Math.sqrt(Math.max(0, a)));
/* 盒子里共存场不是 0：把整盒翻过去要付一整圈壁能，所以 − 相胜出需要 |h| > 2ΔE(整盒)/(2n) 。 */
MC.nucHcoex = (L, J = 1) => MC.nucIso((L - 2) * (L - 2), J) / (2 * (L - 2) * (L - 2));
/* T=0 的势垒预报：max_a [ 4J⌈2√a⌉ − 2|h|a ]，并列时把所有 argmax 都交出去（山顶常常不止一个平台）。 */
MC.nucIsoPeak = function (n, h, J = 1) {
  let best = -Infinity; const tie = [];
  for (let a = 1; a <= n; a++) {
    const W = MC.nucIso(a, J) - 2 * (-h) * a;
    if (W > best + 1e-12) { best = W; tie.length = 0; tie.push(a); }
    else if (Math.abs(W - best) < 1e-12) tie.push(a);
  }
  return { best, tie };
};
/* 内部 (L−2)² 个自旋全枚举 ⇒ 精确 g(E₀,M)，边界环恒为 +1。键里存 2E₀/J（半整数也能精确落键）。 */
MC.nucDos = function (L, J = 1) {
  const n = (L - 2) * (L - 2);
  if (n > 16) return null;                       /* 2^17 起步就不该在浏览器里干了 */
  const g = new Map(), st = new Int8Array(L * L).fill(1);
  const e0 = () => {
    const nb = (i, j) => (i < 1 || j < 1 || i > L - 2 || j > L - 2) ? 1 : st[j * L + i];
    let E = 0;
    for (let j = 1; j < L - 1; j++) for (let i = 1; i < L - 1; i++) {
      const s = st[j * L + i];
      E -= J * (s * nb(i + 1, j) + s * nb(i, j + 1) + (i === 1 ? s * nb(i - 1, j) : 0) + (j === 1 ? s * nb(i, j - 1) : 0));
    }
    return E;
  };
  const rec = k => {
    if (k === n) {
      let M = 0;
      for (let j = 1; j < L - 1; j++) for (let i = 1; i < L - 1; i++) M += st[j * L + i];
      const key = Math.round(2 * e0() / J) + '|' + M;
      g.set(key, (g.get(key) || 0) + 1); return;
    }
    const i = 1 + k % (L - 2), j = 1 + Math.floor(k / (L - 2));
    st[j * L + i] = 1; rec(k + 1); st[j * L + i] = -1; rec(k + 1);
  };
  rec(0);
  return { g, n, L, J };
};
/* 约束剖面 lnW(M) = ln Σ_{E₀} g·e^{−β(JE₀−hM)}。两个相的权重能差到 10^50，所以全程待在 ln 里。 */
MC.nucProfile = function (dos, beta, h, J = 1) {
  const n = dos.n, byM = new Map();
  for (const [k, w] of dos.g) {
    const p = k.split('|'), e0 = +p[0] / 2, M = +p[1], l = Math.log(w) - beta * (J * e0 - h * M);
    if (!byM.has(M)) byM.set(M, []);
    byM.get(M).push(l);
  }
  const ms = [...byM.keys()].sort((a, b) => a - b);
  const Ln = ms.map(m => { const ls = byM.get(m), mx = Math.max(...ls); return mx + Math.log(ls.reduce((s, v) => s + Math.exp(v - mx), 0)); });
  const i0 = ms.indexOf(n), i1 = ms.indexOf(-n);
  if (i0 < 0 || i1 < 0) return null;
  let j = i0; for (let i = i1; i <= i0; i++) if (Ln[i] < Ln[j]) j = i;   /* 山顶 = lnW 的最小点 */
  const inv = beta > 0 ? 1 / beta : 0;
  return {
    ms, Ln, n, i0, i1, j, M: ms[j], a: (n - ms[j]) / 2,
    drive: (Ln[i1] - Ln[i0]) * inv,      /* F(全+) − F(全−)：正 ⇒ − 相在盒里真的赢 */
    bUp: (Ln[i0] - Ln[j]) * inv,         /* 从亚稳的 + 端爬到山顶 */
    bDn: (Ln[i1] - Ln[j]) * inv,
    interior: j > i1 && j < i0
  };
};
/* 固定边界盒上的单点 Metropolis。ΔE = 2s(J·Σ₄t + h) 是 O(1) 的，E₀ = E + hM 随时可回表对照。 */
MC.nucBox = class {
  constructor(L, h, J = 1) {
    this.L = L; this.h = h; this.J = J; this.n = (L - 2) * (L - 2);
    this.st = new Int8Array(L * L).fill(1);
    this.M = this.n; this.ok = 0; this.att = 0;
    this.E = -J * (2 * this.n + 2 * (L - 2)) - h * this.M;
  }
  nb(i, j) { const L = this.L; return (i < 1 || j < 1 || i > L - 2 || j > L - 2) ? 1 : this.st[j * L + i]; }
  delta(i, j) { const s = this.st[j * this.L + i]; return 2 * s * (this.J * (this.nb(i + 1, j) + this.nb(i - 1, j) + this.nb(i, j + 1) + this.nb(i, j - 1)) + this.h); }
  apply(i, j, dE) { const k = j * this.L + i, s = this.st[k]; this.st[k] = -s; this.M -= 2 * s; this.E += dE; }
  step(beta, r) {
    const L = this.L, i = 1 + Math.floor(r.u() * (L - 2)), j = 1 + Math.floor(r.u() * (L - 2));
    const dE = this.delta(i, j); this.att++;
    if (dE <= 0 || r.u() < Math.exp(-beta * dE)) { this.apply(i, j, dE); this.ok++; return true; }
    return false;
  }
  get e0() { return this.E + this.h * this.M; }             /* 去掉场项的那部分，才能跟枚举表对上 */
  get rate() { return this.ok / Math.max(1, this.att); }
  droplet() {                                                /* 最大的一坨 − 自旋，用来报"核多大" */
    const L = this.L, seen = new Uint8Array(L * L); let best = 0, bestK = -1;
    for (let j = 1; j < L - 1; j++) for (let i = 1; i < L - 1; i++) {
      const k0 = j * L + i;
      if (seen[k0] || this.st[k0] > 0) continue;
      const q = [k0]; seen[k0] = 1; let a = 0;
      while (q.length) {
        const k = q.pop(), i2 = k % L, j2 = (k - i2) / L; a++;
        for (const [di, dj] of [[1, 0], [-1, 0], [0, 1], [0, -1]]) {
          const i3 = i2 + di, j3 = j2 + dj;
          if (i3 < 1 || j3 < 1 || i3 > L - 2 || j3 > L - 2) continue;   /* 边界环不是液滴的一部分 */
          const k3 = j3 * L + i3;
          if (!seen[k3] && this.st[k3] < 0) { seen[k3] = 1; q.push(k3); }
        }
      }
      if (a > best) { best = a; bestK = k0; }
    }
    return { a: best, k: bestK };
  }
};

/* ---------- 页面装配（与其余五站同一套契约） ---------- */
MC.boot = function () {
  const id = +document.body.dataset.chapter;
  const def = MC.chapters[id];
  if (!def) { document.getElementById('lessonBody').innerHTML = '<p>本章尚未注册。</p>'; return; }
  const $ = s => document.querySelector(s);
  $('#chapterEyebrow').textContent = def.eyebrow || ('第 ' + id + ' 章');
  $('#chapterTitle').textContent = def.title;
  $('#chapterIntro').textContent = def.intro;
  $('#demoTitle').textContent = def.demo;
  $('#labCaption').textContent = def.caption;
  $('#lessonBody').innerHTML = def.lesson;

  const ids = Object.keys(MC.chapters).map(Number).sort((a, b) => a - b);
  $('#chapterNav').innerHTML = ids.map(c =>
    `<a href="chapter-${String(c).padStart(2, '0')}.html" ${c === id ? 'class="current"' : ''}>${c}</a>`).join('');

  const cfg = {}; const outputs = {};
  document.querySelectorAll('.controls .control').forEach(ctrl => {
    const input = ctrl.querySelector('input'); if (!input) return;
    const out = ctrl.querySelector('output');
    cfg[input.id] = +input.value; outputs[input.id] = out;
    const fmt = def.formats && def.formats[input.id];
    const show = () => { if (out) out.textContent = fmt ? fmt(cfg[input.id]) : input.value; };
    show();
    input.addEventListener('input', () => {
      cfg[input.id] = +input.value; show();
      if (sim && sim.set) sim.set(input.id, cfg[input.id]);
      else if (sim && sim.rebuild) rebuild();
      drawAll();
    });
  });

  let sim = null;
  function rebuild() { sim = def.sim(cfg, api); metrics(['—', '—', '—', '—']); statusEl.textContent = '已重置'; if (running) sim.start && sim.start(); }
  const runBtn = $('#runBtn'), stepBtn = $('#stepBtn'), resetBtn = $('#resetBtn'), statusEl = $('#status');
  const metricsEls = [1, 2, 3, 4].map(i => $('#m' + i));
  let running = false;
  const api = { metrics, status, cfg, running: () => running };
  function metrics(vals) { vals.forEach((v, i) => { if (metricsEls[i]) metricsEls[i].textContent = v; }); }
  function status(txt) { statusEl.textContent = txt; }

  rebuild();
  runBtn.addEventListener('click', () => {
    running = !running;
    runBtn.textContent = running ? '⏸ 暂停' : '▶ 运行';
    status(running ? '运行中' : '已暂停');
  });
  function pauseForAction() { running = false; runBtn.textContent = '▶ 运行'; }
  stepBtn.addEventListener('click', () => { pauseForAction(); sim.step(); drawAll(); status('单步一次更新'); });
  resetBtn.addEventListener('click', () => { pauseForAction(); rebuild(); drawAll(); });

  const simCanvas = $('#simCanvas'), chartCanvas = $('#chartCanvas');
  function drawAll() {
    if (!sim) return;
    if (typeof window !== 'undefined' && window.chemGraphics) {
      window.chemGraphics.paint(simCanvas,(c,w,h)=>sim.draw(c,w,h));
      if (sim.chart && chartCanvas) window.chemGraphics.paint(chartCanvas,(c,w,h)=>sim.chart(c,w,h));
    } else {
    sim.draw(simCanvas.getContext('2d'), simCanvas.width, simCanvas.height);
    if (sim.chart && chartCanvas) sim.chart(chartCanvas.getContext('2d'), chartCanvas.width, chartCanvas.height);
    }
    if (sim.metrics) metrics(sim.metrics());
  }
  function loop() {
    if (running && sim) {
      const spf = def.steps || 1;
      for (let i = 0; i < spf; i++) sim.step();
      drawAll();
    }
    requestAnimationFrame(loop);
  }
  drawAll();
  requestAnimationFrame(loop);
};

document.addEventListener('DOMContentLoaded', MC.boot);
