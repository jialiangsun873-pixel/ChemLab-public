/* CFD Lab 共享引擎：FFT 与谱微分 / 2-D 不可压 Navier–Stokes（涡量-流函数 + 2/3 去混叠 + RK3）/
   Taylor–Green 精确解 / 一维 Burgers 有限体积与 Cole–Hopf 精确解 / D2Q9 格子玻尔兹曼 /
   浅水方程有限体积与精确 Riemann 解 / 绘图与页面装配。全部自研，不引入任何外部数值库。 */

const CF = { chapters: {} };

CF.register = function (id, def) { CF.chapters[id] = def; };

CF.colors = { cyan: '#55d9ef', purple: '#ac93ff', green: '#79d7a3', amber: '#e0b25a', pink: '#f08fb0', red: '#ef7d7d', text: '#9eb0ce', axis: '#2b4777', bg: '#050c18' };

/* ---------- 连续色标（场量的填充等值线图） ----------
   每格现算一个 rgb(...) 字符串，等于让 Canvas 解析几万次 CSS 颜色——N=128 时这一步比整个
   FFT 还贵。所以把色标量化成 256 档查表：视觉上看不出差别，画一帧便宜一个数量级。 */
CF.rampTable = (() => {
  const stops = [[6, 14, 34], [22, 62, 116], [36, 132, 168], [86, 186, 150], [216, 186, 92], [238, 122, 72]];
  const tab = new Array(256);
  for (let q = 0; q < 256; q++) {
    const u = (q / 255) * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(u)), f = u - i;
    const a = stops[i], b = stops[i + 1];
    tab[q] = 'rgb(' + Math.round(a[0] + (b[0] - a[0]) * f) + ',' + Math.round(a[1] + (b[1] - a[1]) * f) + ',' + Math.round(a[2] + (b[2] - a[2]) * f) + ')';
  }
  return tab;
})();
CF.ramp = function (t) {
  let q = (t * 255) | 0;
  q = q < 0 ? 0 : q > 255 ? 255 : q;
  return CF.rampTable[q];
};

CF.frame = function (ctx, W, H, pad) {
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = CF.colors.bg; ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = CF.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
};

CF.plot = function (ctx, W, H, pad, series, opt = {}) {
  CF.frame(ctx, W, H, pad);
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  let x0 = opt.x0 ?? 0, x1 = opt.x1 ?? 1, y0 = Infinity, y1 = -Infinity;
  if (opt.xaxis) {
    for (const s of series) if (s.y) for (let i = 0; i < s.y.length; i++) {
      if (s.y[i] < y0) y0 = s.y[i]; if (s.y[i] > y1) y1 = s.y[i];
    }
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
    ctx.strokeStyle = '#16263f'; ctx.beginPath();
    ctx.moveTo(pad.l, Y(0)); ctx.lineTo(W - pad.r, Y(0)); ctx.stroke();
  }
  ctx.font = '11px ui-monospace, Consolas, monospace';
  ctx.fillStyle = CF.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('max ' + y1.toPrecision(3), pad.l + 4, pad.t + 3);
  ctx.textBaseline = 'bottom'; ctx.fillText('min ' + y0.toPrecision(3), pad.l + 4, H - pad.b - 3);
  if (opt.xlabel !== undefined) {
    ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
    ctx.fillText(opt.xlabel, pad.l + iw / 2, H - 2);
  }
  for (const s of series) {
    if (!s.y || !s.x) continue;
    ctx.strokeStyle = s.color; ctx.lineWidth = s.w || 2;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    for (let i = 0; i < s.x.length; i++) {
      const px = X(s.x[i]), py = Y(s.y[i]);
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }
    ctx.stroke(); ctx.setLineDash([]);
    if (s.fill) {
      ctx.globalAlpha = .14; ctx.fillStyle = s.color;
      ctx.lineTo(X(s.x[s.x.length - 1]), Y(Math.min(y0, 0))); ctx.lineTo(X(s.x[0]), Y(Math.min(y0, 0)));
      ctx.closePath(); ctx.fill(); ctx.globalAlpha = 1;
    }
    if (s.label) {
      ctx.fillStyle = s.color; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
      ctx.fillText(s.label, W - pad.r - 6, pad.t + 3 + 14 * (s.row || 0));
    }
  }
  return { X, Y, x0, x1, y0, y1 };
};

CF.dots = function (ctx, X, Y, pts, color, r = 4) {
  ctx.fillStyle = color;
  for (const p of pts) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), r, 0, 7); ctx.fill(); }
};

/* ---------- 2D 标量场：填充等值线 + 可选矢量箭头 ----------
   field = { nx, ny, x0, x1, y0, y1, v: Float64Array(nx*ny) }，v[j*nx+i] 在 (x0+i·Δx, y0+j·Δy) */
CF.contour = function (ctx, W, H, pad, field, opt = {}) {
  const { x0, x1, y0, y1 } = field;
  /* 画布只有 ~840 px 宽：N>240 时逐格填矩形要多画十几万个 fillRect，一个像素都多看不清。
     先抽稀到 ≤240 格/边（取每段的代表点），色标也按抽稀后的场算，保持图例自洽。 */
  const st = Math.max(1, Math.ceil(Math.max(field.nx, field.ny) / (opt.maxCells || 240)));
  let nx = field.nx, ny = field.ny, v = field.v;
  if (st > 1) {
    const Nx = Math.floor((nx - 1) / st) + 1, Ny = Math.floor((ny - 1) / st) + 1, vv = new Float64Array(Nx * Ny);
    for (let J = 0; J < Ny; J++) for (let I = 0; I < Nx; I++) vv[J * Nx + I] = v[(J * st) * field.nx + I * st];
    nx = Nx; ny = Ny; v = vv;
  }
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  let vmin = Infinity, vmax = -Infinity;
  for (let i = 0; i < v.length; i++) { if (v[i] < vmin) vmin = v[i]; if (v[i] > vmax) vmax = v[i]; }
  if (opt.vmin !== undefined) vmin = Math.min(vmin, opt.vmin);
  if (opt.vmax !== undefined) vmax = Math.max(vmax, opt.vmax);
  if (vmax - vmin < 1e-12) vmax = vmin + 1;
  const X = x => pad.l + (x - x0) / (x1 - x0) * iw;
  const Y = y => pad.t + (y1 - y) / (y1 - y0) * ih;
  const dxc = iw / (nx - 1), dyc = ih / (ny - 1);
  ctx.lineJoin = 'round';
  for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
    const a = (v[j * nx + i] + v[j * nx + i + 1] + v[(j + 1) * nx + i] + v[(j + 1) * nx + i + 1]) / 4;
    ctx.fillStyle = CF.ramp((a - vmin) / (vmax - vmin));
    ctx.fillRect(pad.l + i * dxc - 0.5, H - pad.b - (j + 1) * dyc - 0.5, dxc + 1, dyc + 1);
  }
  ctx.strokeStyle = CF.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, iw, ih);
  if (opt.levels) {
    for (let li = 0; li < opt.levels.length; li++) {
      const L = opt.levels[li];
      ctx.strokeStyle = opt.levelColor || 'rgba(230,240,255,.5)';
      ctx.lineWidth = opt.levelWidth || 1;
      ctx.setLineDash(opt.levelDash && li % 2 ? [4, 3] : []);
      ctx.beginPath();
      for (let j = 0; j < ny - 1; j++) for (let i = 0; i < nx - 1; i++) {
        const q = [v[j * nx + i], v[j * nx + i + 1], v[(j + 1) * nx + i + 1], v[(j + 1) * nx + i]];
        const px = [pad.l + i * dxc, pad.l + (i + 1) * dxc, pad.l + (i + 1) * dxc, pad.l + i * dxc];
        const py = [H - pad.b - j * dyc, H - pad.b - j * dyc, H - pad.b - (j + 1) * dyc, H - pad.b - (j + 1) * dyc];
        for (let e = 0; e < 4; e++) {
          const f = (e + 1) % 4;
          if ((q[e] - L) * (q[f] - L) >= 0) continue;
          const t = (L - q[e]) / (q[f] - q[e]);
          ctx.moveTo(px[e] + (px[f] - px[e]) * t, py[e] + (py[f] - py[e]) * t);
          ctx.arc(px[e] + (px[f] - px[e]) * t, py[e] + (py[f] - py[e]) * t, 0.7, 0, 7);
        }
      }
      ctx.stroke(); ctx.setLineDash([]);
    }
  }
  if (opt.arrows) {
    ctx.save();ctx.beginPath();ctx.rect(pad.l,pad.t,iw,ih);ctx.clip();
    const { fx, fy } = st > 1 ? (() => {
      const af = new Float64Array(nx * ny), bf = new Float64Array(nx * ny);
      for (let J = 0; J < ny; J++) for (let I = 0; I < nx; I++) {
        const p = (J * st) * field.nx + I * st, q = J * nx + I;
        af[q] = opt.arrows.fx[p]; bf[q] = opt.arrows.fy[p];
      }
      return { fx: af, fy: bf };
    })() : opt.arrows, stride = opt.arrowStride || 6, scale = opt.arrowScale || 1;
    let mx = 0;
    for (let j = 0; j < ny; j += stride) for (let i = 0; i < nx; i += stride) { const k = j * nx + i; mx = Math.max(mx, Math.hypot(fx[k], fy[k])); }
    if (mx < 1e-12) mx = 1;
    ctx.strokeStyle = opt.arrowColor || CF.colors.cyan; ctx.lineWidth = 1.8;
    for (let j = 0; j < ny; j += stride) for (let i = 0; i < nx; i += stride) {
      const k = j * nx + i, ux = fx[k], uy = fy[k], m = Math.hypot(ux, uy);
      if (m < 1e-9 * mx) continue;
      const cx = pad.l + i * dxc, cy = H - pad.b - j * dyc;
      const dx = ux / m * (m / mx) * dxc * stride * 0.35 * Math.min(1,scale);
      const dy = -uy / m * (m / mx) * dyc * stride * 0.35 * Math.min(1,scale);
      ctx.beginPath(); ctx.moveTo(cx - dx, cy - dy); ctx.lineTo(cx + dx, cy + dy);
      const ang = Math.atan2(dy, dx);
      ctx.moveTo(cx + dx, cy + dy); ctx.lineTo(cx + dx - 4 * Math.cos(ang - .5), cy + dy - 4 * Math.sin(ang - .5));
      ctx.moveTo(cx + dx, cy + dy); ctx.lineTo(cx + dx - 4 * Math.cos(ang + .5), cy + dy - 4 * Math.sin(ang + .5));
      ctx.stroke();
    }
    ctx.restore();
  }
  ctx.font = '14px ui-monospace, Consolas, monospace';
  ctx.save();ctx.fillStyle='rgba(2,12,25,.78)';
  ctx.fillRect(pad.l,pad.t,iw,23);ctx.restore();
  ctx.fillStyle = '#eef7ff'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText((opt.vlabel || '场量') + ': ' + vmin.toPrecision(3) + ' … ' + vmax.toPrecision(3), pad.l + 5, pad.t + 4, opt.tag ? iw*.40 : iw*.94);
  ctx.textBaseline = 'bottom';
  ctx.fillText(x0.toFixed(2), pad.l + 2, H - pad.b + 13);
  ctx.textAlign = 'right'; ctx.fillText(x1.toFixed(2), W - pad.r - 2, H - pad.b + 13);
  if (opt.tag) { ctx.fillStyle = opt.tagColor || CF.colors.pink; ctx.textAlign = 'right'; ctx.textBaseline = 'top'; ctx.fillText(opt.tag, W - pad.r - 6, pad.t + 4,iw*.56); }
  return { X, Y, vmin, vmax };
};

/* ---------- 历史缓冲与小工具 ---------- */
CF.History = class {
  constructor(cap = 400) { this.cap = cap; this.data = []; }
  push(v) { this.data.push(v); if (this.data.length > this.cap) this.data.shift(); }
  series(label, color, row) {
    const x = this.data.map((_, i) => i);
    return { x, y: this.data.slice(), color, label, row, w: 1.6 };
  }
  clear() { this.data = []; }
};

CF.linspace = function (a, b, n) { const r = []; for (let i = 0; i < n; i++) r.push(a + (b - a) * i / (n - 1)); return r; };
CF.mean = a => a.reduce((s, v) => s + v, 0) / Math.max(1, a.length);
CF.stdev = a => { const m = CF.mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / Math.max(1, a.length - 1)); };
/* mulberry32：可复现伪随机数（不要用 "&掩码" 的 LCG，JS 浮点会丢低位） */
CF.rng = function (seed) {
  let s = seed >>> 0;
  const api = {
    u() {
      s = (s + 0x6D2B79F5) | 0;
      let t = Math.imul(s ^ s >>> 15, 1 | s);
      t = (t + Math.imul(t ^ t >>> 7, 61 | t)) ^ t;
      return ((t ^ t >>> 14) >>> 0) / 4294967296;
    },
    n() { let a = 0; for (let i = 0; i < 12; i++) a += api.u(); return a - 6; }
  };
  return api;
};

/* ---------- FFT：原地 radix-2，正逆变换共用（inv=true 时除以 N） ---------- */
CF.fft = function (re, im, inv) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (inv ? 2 : -2) * Math.PI / len;
    const wr = Math.cos(ang), wi = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let cr = 1, ci = 0;
      for (let k = 0; k < (len >> 1); k++) {
        const ur = re[i + k], ui = im[i + k];
        const b = i + k + (len >> 1);
        const vr = re[b] * cr - im[b] * ci, vi = re[b] * ci + im[b] * cr;
        re[i + k] = ur + vr; im[i + k] = ui + vi;
        re[b] = ur - vr; im[b] = ui - vi;
        const ncr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = ncr;
      }
    }
  }
  if (inv) { for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; } }
};
/* 一维谱导数：乘 i·k 后反变换，返回实部数组 */
CF.spectralDeriv1 = function (f, k) {
  const N = f.length;
  const re = Float64Array.from(f), im = new Float64Array(N);
  CF.fft(re, im, false);
  const dr = new Float64Array(N), di = new Float64Array(N);
  for (let i = 0; i < N; i++) { const w = k[i]; dr[i] = -w * im[i]; di[i] = w * re[i]; }
  CF.fft(dr, di, true);
  return dr;
};

/* ---------- 谱方法算子：N×N 周期网格 [0,2π)² 上的微分、流函数与去混叠 ----------
   场量存储 f[j*N+i]：i 是 x 方向指标，j 是 y 方向指标，所以波数是整数 k[i]、k[j]。 */
CF.Spectral = class {
  constructor(N) {
    if ((N & (N - 1)) !== 0) throw new Error('FFT 需要 2 的幂网格');
    this.N = N;
    this.k = new Int32Array(N);
    for (let i = 0; i < N; i++) this.k[i] = i <= N / 2 ? i : i - N;
    /* 2/3 规则：N 个格点只能表示 |k| ≤ N/2，保留 |k| ≤ N/3（=Nyquist 的 2/3）。
       两个保留模的乘积最高到 2N/3，混叠回来落在 ≥ N/3 之外 ⇒ 保留集内的模一个都不被污染。
       （写成 floor(2N/3) 是错的：那比 Nyquist 还大，mask 变成恒等，混叠照旧、守恒量开始漂。） */
    const cut = Math.floor(N / 3); this.cut = cut;
    /* 2/3 规则保留的最高 |k| 分量：显式粘性的稳定性上限要按它算（关掉去混叠时是 Nyquist） */
    this.k2max = 2 * cut * cut;
    this.mask = new Float64Array(N * N);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++)
      this.mask[j * N + i] = (Math.abs(this.k[i]) <= cut && Math.abs(this.k[j]) <= cut) ? 1 : 0;
    this.k2 = new Float64Array(N * N);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) this.k2[j * N + i] = this.k[i] * this.k[i] + this.k[j] * this.k[j];
  }
  /* 原地二维变换：先各行（x 方向），再各列（y 方向） */
  transform(re, im, inv) {
    const N = this.N, tr = new Float64Array(N), ti = new Float64Array(N);
    for (let j = 0; j < N; j++) CF.fft(re.subarray(j * N, (j + 1) * N), im.subarray(j * N, (j + 1) * N), inv);
    for (let i = 0; i < N; i++) {
      for (let j = 0; j < N; j++) { tr[j] = re[j * N + i]; ti[j] = im[j * N + i]; }
      CF.fft(tr, ti, inv);
      for (let j = 0; j < N; j++) { re[j * N + i] = tr[j]; im[j * N + i] = ti[j]; }
    }
  }
  /* dir=0 → ∂/∂x（乘 i·k[i]）；dir=1 → ∂/∂y（乘 i·k[j]） */
  deriv(f, dir) {
    const N = this.N, re = Float64Array.from(f), im = new Float64Array(N * N);
    this.transform(re, im, false);
    const sr = new Float64Array(N * N), si = new Float64Array(N * N);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const w = dir === 0 ? this.k[i] : this.k[j], p = j * N + i;
      sr[p] = -w * im[p]; si[p] = w * re[p];
    }
    this.transform(sr, si, true);
    return sr;
  }
  /* 解 ω = −∇²ψ（即 ω̂ = k²ψ̂）；零模置 0（循环常数无物理意义） */
  stream(w) {
    const N = this.N, re = Float64Array.from(w), im = new Float64Array(N * N);
    this.transform(re, im, false);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const p = j * N + i, k2 = this.k2[p], g = k2 ? 1 / k2 : 0;
      re[p] *= g; im[p] *= g;
    }
    this.transform(re, im, true);
    return re;
  }
  /* 拉普拉斯：∇²f */
  lap(f) {
    const N = this.N, re = Float64Array.from(f), im = new Float64Array(N * N);
    this.transform(re, im, false);
    for (let p = 0; p < N * N; p++) { re[p] *= -this.k2[p]; im[p] *= -this.k2[p]; }
    this.transform(re, im, true);
    return re;
  }
  /* 实空间乘积 → 变换 → 2/3 截断 → 反变换 */
  dealias(f) {
    const N = this.N, re = Float64Array.from(f), im = new Float64Array(N * N);
    this.transform(re, im, false);
    for (let p = 0; p < N * N; p++) { re[p] *= this.mask[p]; im[p] *= this.mask[p]; }
    this.transform(re, im, true);
    return re;
  }
  spectrum(f) {
    const N = this.N, re = Float64Array.from(f), im = new Float64Array(N * N);
    this.transform(re, im, false);
    return { re, im };
  }
  /* 归一化谱系数 ω̂=F/N²，配成 f=Σ ω̂ e^{iκx} ⇒ ⟨f²⟩=Σ|ω̂|²（Parseval）。
     N 是 2 的幂，所以这层缩放全是 2 的幂，不引入舍入 ⇒ 复用同一份 ω̂ 算导数与 ∇² 是逐位相同的。 */
  spec(f) {
    const N = this.N, n2 = N * N, re = Float64Array.from(f), im = new Float64Array(N * N);
    this.transform(re, im, false);
    for (let p = 0; p < re.length; p++) { re[p] /= n2; im[p] /= n2; }
    return { re, im };
  }
  /* 由归一化谱系数重建实空间场（逆变换自带 1/N²，先乘回去） */
  synth(re, im) {
    const N = this.N, n2 = N * N;
    const sr = new Float64Array(N * N), si = new Float64Array(N * N);
    for (let p = 0; p < sr.length; p++) { sr[p] = re[p] * n2; si[p] = im[p] * n2; }
    this.transform(sr, si, true);
    return sr;
  }
  /* 已有谱系数时的实空间导数：乘 i·k 再重建（dir=0→∂x，1→∂y） */
  derivS(re, im, dir) {
    const N = this.N, dr = new Float64Array(N * N), di = new Float64Array(N * N);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const w = dir === 0 ? this.k[i] : this.k[j], p = j * N + i;
      dr[p] = -w * im[p]; di[p] = w * re[p];
    }
    return this.synth(dr, di);
  }
  /* 归一化谱系数 ω̂=F/N²：配成 f=Σω̂e^{iκx}，于是 ⟨f²⟩=Σ|ω̂|²。
     N 是 2 的幂 ⇒ 这里的缩放全是 2 的幂，不引入任何舍入，可以复用作导数/拉普拉斯的输入。 */
  spec(f) {
    const N = this.N, n2 = N * N, re = Float64Array.from(f), im = new Float64Array(N * N);
    this.transform(re, im, false);
    for (let p = 0; p < re.length; p++) { re[p] /= n2; im[p] /= n2; }
    return { re, im };
  }
  /* 由归一化谱系数重建实空间场 */
  synth(re, im) {
    const N = this.N, n2 = N * N;
    const sr = new Float64Array(N * N), si = new Float64Array(N * N);
    for (let p = 0; p < sr.length; p++) { sr[p] = re[p] * n2; si[p] = im[p] * n2; }
    this.transform(sr, si, true);
    return sr;
  }
  /* 已有谱系数时的实空间导数：乘 i·k 再重建（dir=0→∂x，1→∂y） */
  derivS(re, im, dir) {
    const N = this.N, dr = new Float64Array(N * N), di = new Float64Array(N * N);
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const w = dir === 0 ? this.k[i] : this.k[j], p = j * N + i;
      dr[p] = -w * im[p]; di[p] = w * re[p];
    }
    return this.synth(dr, di);
  }
};

/* ---------- 二维不可压 Navier–Stokes（涡量–流函数 + RK3） ----------
   ∂ω/∂t + u·∇ω = ν∇²ω，u=(∂ψ/∂y, −∂ψ/∂x)，ω=−∇²ψ。
   非线性项写成 Jacobian J(ψ,ω)=ψ_x ω_y − ψ_y ω_x（体内积分为零 ⇒ 无粘时 E、Z 守恒）。 */
CF.NS2D = class {
  constructor(N) {
    this.sp = new CF.Spectral(N); this.N = N;
    this.w = new Float64Array(N * N);
    this.t = 0; this.nsteps = 0;
  }
  set(f) { this.w = Float64Array.from(f); return this; }
  clone() { const c = new CF.NS2D(this.N); c.w = Float64Array.from(this.w); c.t = this.t; c.nsteps = this.nsteps; return c; }
  velocity() {
    const p = this.sp.stream(this.w);
    return { u: this.sp.deriv(p, 1), v: this.sp.deriv(p, 0).map(x => -x), p };
  }
  rhs(w, nu) {
    const sp = this.sp, N = this.N, n = N * N;
    /* 一份 ω̂ 喂给全部算子：ψ̂=ω̂/κ²、ψ_x、ψ_y、ω_x、ω_y、∇²ω 都从它来。
       旧写法把同一个 ω 前向变换了四遍（流函数、两个一阶导、拉普拉斯各一遍），
       14 次变换里省掉 6 次就能把一次点击从 ~500 ms 拉到 ~150 ms，而结果逐位相同
       （缩放都是 2 的幂）。 */
    const W = sp.spec(w), k2 = sp.k2;
    const pr = new Float64Array(n), pi = new Float64Array(n);
    for (let p = 0; p < n; p++) { const g = k2[p] ? 1 / k2[p] : 0; pr[p] = W.re[p] * g; pi[p] = W.im[p] * g; }
    const px = sp.derivS(pr, pi, 0), py = sp.derivS(pr, pi, 1);
    const wx = sp.derivS(W.re, W.im, 0), wy = sp.derivS(W.re, W.im, 1);
    const J = new Float64Array(n);
    for (let i = 0; i < n; i++) J[i] = px[i] * wy[i] - py[i] * wx[i];
    const jd = sp.dealias(J);
    const out = new Float64Array(n);
    if (nu) {
      const lr = new Float64Array(n), li = new Float64Array(n);
      for (let p = 0; p < n; p++) { const g = -k2[p]; lr[p] = g * W.re[p]; li[p] = g * W.im[p]; }
      const lap = sp.synth(lr, li);
      for (let i = 0; i < n; i++) out[i] = -jd[i] + nu * lap[i];
    } else for (let i = 0; i < n; i++) out[i] = -jd[i];
    return out;
  }
  /* Williamson–Lowrie W3：三阶段三阶低存储 RK，对线性试验方程给出 R(z)=1+z+z²/2+z³/6。
     它是三阶而不是无穷阶：守恒量的漂移按 dt³ 走，别把机器精度当期望。 */
  step(dt, nu) {
    const n = this.N * this.N, w0 = this.w;
    const L0 = this.rhs(w0, nu);
    const w1 = new Float64Array(n); for (let i = 0; i < n; i++) w1[i] = w0[i] + dt * L0[i];
    const L1 = this.rhs(w1, nu);
    const w2 = new Float64Array(n); for (let i = 0; i < n; i++) w2[i] = 0.75 * w0[i] + 0.25 * (w1[i] + dt * L1[i]);
    const L2 = this.rhs(w2, nu);
    const wn = new Float64Array(n);
    for (let i = 0; i < n; i++) wn[i] = w0[i] / 3 + 2 / 3 * (w2[i] + dt * L2[i]);
    this.w = wn; this.t += dt; this.nsteps++;
    return this;
  }
  diag() {
    const N = this.N, n = N * N, { u, v } = this.velocity();
    let E = 0, Z = 0;
    for (let i = 0; i < n; i++) { E += 0.5 * (u[i] * u[i] + v[i] * v[i]); Z += 0.5 * this.w[i] * this.w[i]; }
    E /= n; Z /= n;
    const sp = this.sp;
    const S = sp.spectrum(this.w);   /* 非归一化的 F：调用方要 ω̂ 就自己除 N⁴（diag 下面就是这么算的） */
    const shells = new Map(), eshells = new Map();
    /* 变换约定：f_x = Σ_k F_k e^{ikx}/N² ⇒ 令 ω̂=F/N²，则 ⟨f²⟩ = Σ_k|ω̂_k|²（Parseval）。
       于是涡量壳谱 Z(k)=½Σ_{|κ|∈壳k}|ω̂|² 满足 Σ_k Z(k)=Z；而 E(k)=½Σ|ω̂|²/κ² 满足 Σ_k E(k)=E。
       注意壳按 round(|κ|) 分箱，但 E(k) 必须用每个模的真实 κ²，否则 √2 之类的壳会错一整倍。 */
    const n4 = (N * N) * (N * N), nyq = N / 2;
    for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
      const p = j * N + i, kx = sp.k[i], ky = sp.k[j], K2 = sp.k2[p];
      const kk = Math.round(Math.sqrt(K2));
      const pw = (S.re[p] * S.re[p] + S.im[p] * S.im[p]) / n4;
      shells.set(kk, (shells.get(kk) || 0) + 0.5 * pw);            /* Z 包含平均涡量模 */
      /* E(k) 不能直接写 |ω̂|²/κ²：那等于假设 u、v 都完整表示每个模。可真占了 N/2 那一行的
         网格函数是 (−1)^i，∂/∂x 它给不出实数导数（deriv 只取实部 ⇒ 丢掉），于是该行的
         v 分量在实速度里根本不存在（u 分量照常存在，因为 ∂/∂y 是另一回事）。
         多算这一片的后果：Σ E(k) − E 出现 ~4×10⁻⁹ 的正偏差，随粘性衰减，看起来像
         "Parseval 没做到机器精度"。按可表示的部分写 A/κ⁴，A 就是 u、v 各自还剩的 k²。 */
      if (K2) {
        const A = (Math.abs(kx) !== nyq ? ky * ky : 0) + (Math.abs(ky) !== nyq ? kx * kx : 0);
        eshells.set(kk, (eshells.get(kk) || 0) + 0.5 * pw * A / (K2 * K2));
      }
    }
    return { E, Z, u, v, shells, eshells, spec: S, n4 };
  }
};

/* ---------- Taylor–Green 精确解：谱/有限体积求解器共用的标尺 ----------
   ψ = A cos x cos y ⇒ u = ∂ψ/∂y = −A cos x sin y，v = −∂ψ/∂x = A sin x cos y，
   ω = ∂xv − ∂yu = 2A cos x cos y = −2ψ，且 J(ψ,ω)≡0（ω 与 ψ 成正比）⇒
   非线性项恒为零，涡量幅值按 e^{−2νt} 精确衰减（该模的 k²=2）。 */
CF.tgVorticity = (N, A) => {
  const w = new Float64Array(N * N);
  for (let j = 0; j < N; j++) for (let i = 0; i < N; i++) {
    const x = 2 * Math.PI * i / N, y = 2 * Math.PI * j / N;
    w[j * N + i] = 2 * A * Math.cos(x) * Math.cos(y);
  }
  return w;
};
CF.tgAmplitude = (A, nu, t) => 2 * A * Math.exp(-2 * nu * t);
CF.tgEnergy = (A, nu, t) => A * A * Math.exp(-4 * nu * t) / 4;   /* E=½⟨u²+v²⟩，TG 模的时间平均给出 A²/4 */

/* ---------- 一维 Burgers：数值通量、格式与 Cole–Hopf 精确解 ---------- */
/* godunov 直接用 Burgers 的精确 Riemann 解（激波取 max 通量、稀疏按符号取单侧）；
   rusanov 即 Lax–Friedrichs（局部最大波速）；central 完全无耗散，是奇偶解耦的诊断工具。 */
CF.burgerFlux = {
  godunov(uL, uR) {
    if (uL >= uR) return Math.max(0.5 * uL * uL, 0.5 * uR * uR);
    if (uL > 0) return 0.5 * uL * uL;
    if (uR < 0) return 0.5 * uR * uR;
    return 0;
  },
  rusanov(uL, uR) { return 0.25 * (uL * uL + uR * uR) - 0.5 * Math.max(Math.abs(uL), Math.abs(uR)) * (uR - uL); },
  central(uL, uR) { return 0.25 * (uL * uL + uR * uR); }
};
CF.burgerSchemes = { godunov: 'Godunov（精确 Riemann 通量）', rusanov: 'Lax–Friedrichs / Rusanov', central: '中心通量（无耗散）' };
/* u_t + (u²/2)_x = ν u_xx，周期网格；ν 是物理粘性（显式二阶差分） */
CF.burgerStep = function (u, dx, dt, nu, scheme) {
  const N = u.length, F = CF.burgerFlux[scheme] || CF.burgerFlux.rusanov;
  const un = new Float64Array(N), fm = new Float64Array(N);
  for (let i = 0; i < N; i++) fm[i] = F(u[i], u[(i + 1) % N]);            /* 界面 i+½ */
  for (let i = 0; i < N; i++) {
    const l = (i + N - 1) % N, r = (i + 1) % N;
    un[i] = u[i] - dt / dx * (fm[i] - fm[l]) + dt * nu * (u[r] - 2 * u[i] + u[l]) / (dx * dx);
  }
  return un;
};
CF.burgerMass = u => u.reduce((s, v) => s + v, 0);
CF.burgerEnergy = u => 0.5 * u.reduce((s, v) => s + v * v, 0);
/* Cole–Hopf：u = −2ν ∂x ln θ，θ 满足热方程 ⇒ 每个傅里叶模按 e^{−νk²t} 精确衰减。
   这给出粘性 Burgers 的机器精度参考解，前提是 θ₀=exp(−φ/2ν) 在小 ν 下仍被网格分辨。 */
CF.coleHopf = function (u0, nu, t) {
  const N = u0.length, mean = CF.mean(Array.from(u0));
  /* φ = ∫u₀dx 用谱求原函数（φ̂ = û/(ik)）：梯形积分的 O(dx²) 误差会被 exp(−φ/2ν) 放大，
     参考解就不再是锚——这是踩过之后写下来的。零均值要求：非零均值需换动参考系。 */
  const k1 = new Int32Array(N); for (let i = 0; i < N; i++) k1[i] = i <= N / 2 ? i : i - N;
  const ur = new Float64Array(N), ui = new Float64Array(N);
  for (let i = 0; i < N; i++) { ur[i] = u0[i] - mean; ui[i] = 0; }
  CF.fft(ur, ui, false);
  const pr = new Float64Array(N), pw = new Float64Array(N);
  for (let i = 0; i < N; i++) { const w = k1[i]; if (!w) continue; pr[i] = ui[i] / w; pw[i] = -ur[i] / w; }
  CF.fft(pr, pw, true);
  const phi = pr;
  let mx = 0; for (const p of phi) mx = Math.max(mx, Math.abs(p));
  for (let i = 0; i < N; i++) phi[i] -= mx;                      /* 平移 θ 不改变 u，只避免指数上溢 */
  const th = new Float64Array(N);
  for (let i = 0; i < N; i++) th[i] = Math.exp(-phi[i] / (2 * nu));
  const k = new Int32Array(N);
  for (let i = 0; i < N; i++) k[i] = i <= N / 2 ? i : i - N;
  const re = Float64Array.from(th), im = new Float64Array(N);
  CF.fft(re, im, false);
  for (let i = 0; i < N; i++) { const g = Math.exp(-nu * k[i] * k[i] * t); re[i] *= g; im[i] *= g; }
  const th0 = Float64Array.from(re), th0i = Float64Array.from(im);
  CF.fft(th0, th0i, true);                                        /* θ(x,t) */
  const dre = Float64Array.from(re), dim = Float64Array.from(im);
  for (let i = 0; i < N; i++) { const w = k[i]; const tr = -w * dim[i], ti = w * dre[i]; dre[i] = tr; dim[i] = ti; }
  CF.fft(dre, dim, true);                                         /* θ_x(x,t) */
  const u = new Float64Array(N);
  for (let i = 0; i < N; i++) u[i] = -2 * nu * dre[i] / th0[i] + mean;
  return u;
};
/* 无粘 Burgers 的 Riemann 精确解（分段常值）：激波速度 s=(uL+uR)/2（Rankine–Hugoniot），
   稀疏扇区 u=(x−x0)/t。uL>uR 给激波（熵解），uL<uR 给稀疏波。 */
CF.burgerExact = function (x, t, uL, uR, x0) {
  if (uL > uR) return (x - x0) / Math.max(t, 1e-12) < 0.5 * (uL + uR) ? uL : uR;
  const xl = x0 + uL * t, xr = x0 + uR * t;
  if (x <= xl) return uL;
  if (x >= xr) return uR;
  return (x - x0) / Math.max(t, 1e-12);
};
/* 梯度灾变时间：无粘 Burgers 光滑解在 t_break = 1/max(−du0/dx) 处首次形成激波（解析） */
CF.breakingTime = u0 => {
  let mn = 0;
  for (let i = 0; i < u0.length; i++) {
    const d = (u0[(i + 1) % u0.length] - u0[(i + u0.length - 1) % u0.length]) / (4 * Math.PI / u0.length);
    mn = Math.min(mn, d);
  }
  return mn < 0 ? -1 / mn : Infinity;
};

/* ---------- D2Q9 格子玻尔兹曼 ----------
   f_i(x+e_i,t+1) = f_i − (f_i − f_i^eq)/τ，c_s²=1/3 ⇒ ν = (τ−½)/3（晶格单位）。 */
CF.LBM9 = class {
  constructor(NX, NY) {
    this.NX = NX; this.NY = NY;
    this.ex = [0, 1, 0, -1, 0, 1, 1, -1, -1];
    this.ey = [0, 0, 1, 0, -1, 1, -1, 1, -1];
    this.wg = [4 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 9, 1 / 36, 1 / 36, 1 / 36, 1 / 36];
    /* op[i] = −e_i 的指标。按上面的 (e_x,e_y) 排法：5=(1,1)↔8=(−1,−1)、6=(1,−1)↔7=(−1,1)。
       写成 [0,3,4,1,2,7,8,5,6]（把 7/8 与 5/6 当成对子）只对四个轴向成立：
       斜向反弹进错方向，bounce-back 既不守恒质量，也不给正确的无滑移面位置。 */
    this.op = [0, 3, 4, 1, 2, 8, 7, 6, 5];
    this.f = []; this.fe = []; this.fb = [];
    for (let i = 0; i < 9; i++) { this.f.push(new Float64Array(NX * NY)); this.fe.push(new Float64Array(NX * NY)); this.fb.push(new Float64Array(NX * NY)); }
    this.solid = new Uint8Array(NX * NY);
    this.rho = new Float64Array(NX * NY); this.u = new Float64Array(NX * NY); this.v = new Float64Array(NX * NY);
    this.t = 0;
  }
  feq(i, rho, ux, uy) { const eu = this.ex[i] * ux + this.ey[i] * uy; return this.wg[i] * rho * (1 + 3 * eu + 4.5 * eu * eu - 1.5 * (ux * ux + uy * uy)); }
  setEquilibrium() {
    const n = this.NX * this.NY;
    for (let p = 0; p < n; p++) for (let i = 0; i < 9; i++) this.f[i][p] = this.fe[i][p] = this.feq(i, this.rho[p], this.u[p], this.v[p]);
    return this;
  }
  moments() {
    const { NX, NY, ex, ey } = this, n = NX * NY;
    for (let p = 0; p < n; p++) {
      let r = 0, mx = 0, my = 0;
      for (let i = 0; i < 9; i++) { r += this.f[i][p]; mx += ex[i] * this.f[i][p]; my += ey[i] * this.f[i][p]; }
      this.rho[p] = r; this.u[p] = r ? mx / r : 0; this.v[p] = r ? my / r : 0;
    }
    return this;
  }
  /* 一次完整步：BGK 碰撞（体积力用 Guo 的源项，配 u 的半步力修正）→ 传播（壁面 bounce-back）。
     把力直接加进 u（momentum shift）会让 Poiseuille 的抛物线根偏离半格壁面 ~0.3 格——
     不是精度问题，是格式换了方程：多出一项 ∇·(uF) 型的伪力。 */
  step(tau, forceX) {
    const { NX, NY, ex, ey, op, wg } = this, om = 1 / tau, n = NX * NY, F = forceX || 0;
    for (let p = 0; p < n; p++) {
      let r = 0, mx = 0, my = 0;
      for (let i = 0; i < 9; i++) { r += this.f[i][p]; mx += ex[i] * this.f[i][p]; my += ey[i] * this.f[i][p]; }
      const ux = r ? (mx + 0.5 * F * r) / r : 0, uy = r ? my / r : 0;
      for (let i = 0; i < 9; i++) {
        const eu = ex[i] * ux + ey[i] * uy;
        const qi = 3 * (ex[i] - ux) + 9 * eu * ex[i];                  /* 1/c_s²=3、1/c_s⁴=9 */
        this.fe[i][p] = this.f[i][p] - om * (this.f[i][p] - this.feq(i, r, ux, uy)) + (1 - 0.5 * om) * wg[i] * r * qi * F;
      }
      this.rho[p] = r; this.u[p] = ux; this.v[p] = uy;
    }
    /* 传播 + halfway bounce-back：撞壁的分布按 op 反射回自己所在的流体格。
       每个流体格的每个指标恰好只有一个写者——要么是下风邻格流进来（该邻格是流体），
       要么是"本格朝壁方向的那一支"反射回来（等价于下风邻格是固体），二者互斥且必居其一。
       所以这里可以直接赋值，不需要累加、也不需要清零：
       旧写法把反弹后的分布塞进固体格（一格同时收 5 支，最后写覆盖前 4 写），
       每帧在壁面销毁质量，Poiseuille 跑到稳态时质量漂到 −4.5×10⁻⁴、壁面位置歪 1/3 格。 */
    for (let i = 0; i < 9; i++) {
      const src = this.fe[i], oi = op[i];
      for (let j = 0; j < NY; j++) for (let ii = 0; ii < NX; ii++) {
        const from = j * NX + ii;
        if (this.solid[from]) continue;
        const to = ((j + ey[i] + NY) % NY) * NX + ((ii + ex[i] + NX) % NX);
        if (this.solid[to]) this.f[oi][from] = src[from];
        else this.f[i][to] = src[from];
      }
    }
    this.t++;
    return this;
  }
  /* 守恒量只统计流体格：固体格不参与碰撞/传播，把它们算进去等于加一个常数。 */
  mass() { let s = 0; const n = this.NX * this.NY; for (let p = 0; p < n; p++) { if (this.solid[p]) continue; for (let i = 0; i < 9; i++) s += this.f[i][p]; } return s; }
  momentumX() { let s = 0; const n = this.NX * this.NY; for (let p = 0; p < n; p++) { if (this.solid[p]) continue; for (let i = 0; i < 9; i++) s += this.ex[i] * this.f[i][p]; } return s; }
};
CF.lbmNu = tau => (tau - 0.5) / 3;                    /* 晶格单位：c_s²=1/3、Δt=1 */

/* ---------- 浅水方程：有限体积 + 精确 Riemann 解 ----------
   h_t + (hu)_x = 0；(hu)_t + (hu² + gh²/2)_x = 0。λ1,2 = u ∓/± c，c=√(gh)。 */
CF.g = 9.80665;
CF.swSpeed = (h, g) => Math.sqrt((g === undefined ? CF.g : g) * h);
/* Toro 形式的速度函数：稀疏 f=2(c−cK)，激波由 Rankine–Hugoniot；
   F(h)=fL(h)−fR(h)+(uL−uR) 随 h 单调下降 ⇒ 二分定中间态。 */
CF.swExact = function (hL, uL, hR, uR, g) {
  g = g === undefined ? CF.g : g;
  /* 左波：fL=u*−uL，稀（h≤hL）给 2(cL−c) ≥ 0、激（h>hL）给 −(h−hL)√(g/2(1/h+1/hL)) < 0 ⇒ 随 h 下降
     右波：fR=u*−uR 符号相反 ⇒ G(h)=fL(h)−fR(h)+(uL−uR) 单调下降，唯一根即中间态高度 */
  const fSide = (h, hK, side) => {
    const c = Math.sqrt(g * h), cK = Math.sqrt(g * hK);
    if (h <= hK) return side === 'L' ? 2 * (cK - c) : 2 * (c - cK);
    const s = (h - hK) * Math.sqrt(0.5 * g * (1 / h + 1 / hK));
    return side === 'L' ? -s : s;
  };
  const F = h => fSide(h, hL, 'L') - fSide(h, hR, 'R') + (uL - uR);
  let lo = 1e-10, hi = Math.max(hL, hR) * 8;
  for (let i = 0; i < 70; i++) { const mid = 0.5 * (lo + hi); if (F(mid) > 0) lo = mid; else hi = mid; }   /* 70 次二分即达双精度；Godunov 通量每个界面都要解一次 */
  const hS = 0.5 * (lo + hi);
  return { hS, uS: uL + fSide(hS, hL, 'L'), cS: Math.sqrt(g * hS), cL: Math.sqrt(g * hL), cR: Math.sqrt(g * hR), fSide };
};
/* 自相似变量 ξ=(x−x0)/t 上采样精确解：稀疏扇区用 Riemann 不变量、激波用 RH 速度 */
CF.swSample = function (xi, hL, uL, hR, uR, g, sol) {
  const { hS, uS, cS } = sol;
  if (xi <= 0) {
    if (hS <= hL) {                                     /* 左稀：u+2c=uL+2cL，ξ=u−c */
      if (xi <= uL - sol.cL) return [hL, uL];
      if (xi >= uS - cS) return [hS, uS];
      const c = (uL + 2 * sol.cL - xi) / 3;
      return [c * c / g, xi + c];
    }
    const s = (hS * uS - hL * uL) / (hS - hL);          /* 左激 */
    return xi <= s ? [hL, uL] : [hS, uS];
  }
  if (hS <= hR) {                                       /* 右稀：u−2c=uR−2cR，ξ=u+c */
    if (xi >= uR + sol.cR) return [hR, uR];
    if (xi <= uS + cS) return [hS, uS];
    const c = (xi - uR + 2 * sol.cR) / 3;
    return [c * c / g, xi - c];
  }
  const s = (hR * uR - hS * uS) / (hR - hS);            /* 右激 */
  return xi >= s ? [hR, uR] : [hS, uS];
};
/* mode 0：Rusanov；mode 1：Godunov —— 直接取精确 Riemann 解在 ξ=0 处的状态，再算物理通量。
   代价是每个界面一次二分（60 步足够双精度），换来激波处没有多余的数值耗散。 */
CF.swGodunovFlux = function (hL, uL, hR, uR, g) {
  const sol = CF.swExact(hL, uL, hR, uR, g);
  const s = CF.swSample(0, hL, uL, hR, uR, g, sol);
  return [s[0] * s[1], s[0] * s[1] * s[1] + 0.5 * g * s[0] * s[0]];
};
CF.swNumericalFlux = function (hL, uL, hR, uR, g, mode) {
  if (mode) return CF.swGodunovFlux(hL, uL, hR, uR, g);
  g = g === undefined ? CF.g : g;
  const s = Math.max(Math.abs(uL) + Math.sqrt(g * hL), Math.abs(uR) + Math.sqrt(g * hR));
  const fL = [hL * uL, hL * uL * uL + 0.5 * g * hL * hL], fR = [hR * uR, hR * uR * uR + 0.5 * g * hR * hR];
  return [0.5 * (fL[0] + fR[0]) - 0.5 * s * (hR - hL), 0.5 * (fL[1] + fR[1]) - 0.5 * s * (hR * uR - hL * uL)];
};
CF.swStep = function (h, hu, dx, dt, g, mode) {
  const N = h.length, hn = new Float64Array(N), hun = new Float64Array(N);
  const fr = new Float64Array(N), fg = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    const j = (i + 1) % N, uL = h[i] ? hu[i] / h[i] : 0, uR = h[j] ? hu[j] / h[j] : 0;
    const f = CF.swNumericalFlux(h[i], uL, h[j], uR, g, mode);
    fr[i] = f[0]; fg[i] = f[1];
  }
  for (let i = 0; i < N; i++) {
    const l = (i + N - 1) % N;
    hn[i] = h[i] - dt / dx * (fr[i] - fr[l]);
    hun[i] = hu[i] - dt / dx * (fg[i] - fg[l]);
  }
  return { h: hn, hu: hun };
};

/* ---------- 页面装配（与其余四站同一套控件契约） ---------- */
CF.boot = function () {
  const id = +document.body.dataset.chapter;
  const def = CF.chapters[id];
  if (!def) { document.getElementById('lessonBody').innerHTML = '<p>本章尚未注册。</p>'; return; }
  const $ = s => document.querySelector(s);
  $('#chapterEyebrow').textContent = def.eyebrow || ('第 ' + id + ' 章');
  $('#chapterTitle').textContent = def.title;
  $('#chapterIntro').textContent = def.intro;
  $('#demoTitle').textContent = def.demo;
  $('#labCaption').textContent = def.caption;
  $('#lessonBody').innerHTML = def.lesson;

  const ids = Object.keys(CF.chapters).map(Number).sort((a, b) => a - b);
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

document.addEventListener('DOMContentLoaded', CF.boot);
