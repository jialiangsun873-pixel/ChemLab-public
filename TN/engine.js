/* TN Lab 共享引擎：小稠密线性代数（Jacobi/SVD/Lanczos）/ 精确对角化 / MPS 与 TEBD / 绘图与页面装配 */

const TN = { chapters: {} };

TN.register = function (id, def) { TN.chapters[id] = def; };

/* ---------- 复数 FFT（radix-2，原位） ---------- */
TN.fft = function (re, im, inverse) {
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; j & bit; bit >>= 1) j ^= bit;
    j ^= bit;
    if (i < j) {
      let t = re[i]; re[i] = re[j]; re[j] = t;
      t = im[i]; im[i] = im[j]; im[j] = t;
    }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (2 * Math.PI / len) * (inverse ? 1 : -1);
    const wr = Math.cos(ang), wi = Math.sin(ang);
    for (let i = 0; i < n; i += len) {
      let cr = 1, ci = 0;
      for (let k = 0; k < len / 2; k++) {
        const a = i + k, b = a + len / 2;
        const xr = re[b] * cr - im[b] * ci, xi = re[b] * ci + im[b] * cr;
        re[b] = re[a] - xr; im[b] = im[a] - xi;
        re[a] += xr; im[a] += xi;
        const ncr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = ncr;
      }
    }
  }
  if (inverse) { for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; } }
};

/* ---------- 一维实空间波函数（split-operator 实时间 / 虚时） ---------- */
TN.Wave = class {
  constructor(n, length, potential) {
    this.n = n; this.length = length; this.dx = length / n;
    this.x = new Float64Array(n); this.k2 = new Float64Array(n);
    this.re = new Float64Array(n); this.im = new Float64Array(n);
    this.V = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      this.x[i] = (i - n / 2) * this.dx;
      let j = i < n / 2 ? i : i - n;
      const kk = 2 * Math.PI * j / length;
      this.k2[i] = kk * kk;
    }
    this.setPotential(potential);
  }
  setPotential(fn) { for (let i = 0; i < this.n; i++) this.V[i] = fn(this.x[i]); }
  gaussian(x0, k0, sigma) {
    let s = 0;
    for (let i = 0; i < this.n; i++) {
      const g = Math.exp(-((this.x[i] - x0) ** 2) / (4 * sigma * sigma));
      this.re[i] = g * Math.cos(k0 * this.x[i]);
      this.im[i] = g * Math.sin(k0 * this.x[i]);
      s += g * g * this.dx;
    }
    const a = 1 / Math.sqrt(s);
    for (let i = 0; i < this.n; i++) { this.re[i] *= a; this.im[i] *= a; }
  }
  normalize() {
    let s = 0;
    for (let i = 0; i < this.n; i++) s += (this.re[i] ** 2 + this.im[i] ** 2) * this.dx;
    const a = 1 / Math.sqrt(s);
    for (let i = 0; i < this.n; i++) { this.re[i] *= a; this.im[i] *= a; }
    return s;
  }
  norm() {
    let s = 0;
    for (let i = 0; i < this.n; i++) s += (this.re[i] ** 2 + this.im[i] ** 2) * this.dx;
    return s;
  }
  step(dt, m = 1) {
    const n = this.n, re = this.re, im = this.im;
    const vp = new Float64Array(n), vq = new Float64Array(n);
    for (let i = 0; i < n; i++) { vp[i] = Math.cos(-this.V[i] * dt / 2); vq[i] = Math.sin(-this.V[i] * dt / 2); }
    for (let i = 0; i < n; i++) { const tr = re[i] * vp[i] - im[i] * vq[i]; im[i] = re[i] * vq[i] + im[i] * vp[i]; re[i] = tr; }
    TN.fft(re, im, false);
    for (let i = 0; i < n; i++) {
      const ang = -this.k2[i] * dt / (2 * m);
      const c = Math.cos(ang), s = Math.sin(ang);
      const tr = re[i] * c - im[i] * s; im[i] = re[i] * s + im[i] * c; re[i] = tr;
    }
    TN.fft(re, im, true);
    for (let i = 0; i < n; i++) { const tr = re[i] * vp[i] - im[i] * vq[i]; im[i] = re[i] * vq[i] + im[i] * vp[i]; re[i] = tr; }
  }
  stepImag(dtau, m = 1) {
    const n = this.n;
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.V[i] * dtau / 2); this.re[i] *= f; this.im[i] *= f; }
    TN.fft(this.re, this.im, false);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.k2[i] * dtau / (4 * m)); this.re[i] *= f; this.im[i] *= f; }
    TN.fft(this.re, this.im, true);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.V[i] * dtau / 2); this.re[i] *= f; this.im[i] *= f; }
    TN.fft(this.re, this.im, false);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.k2[i] * dtau / (4 * m)); this.re[i] *= f; this.im[i] *= f; }
    TN.fft(this.re, this.im, true);
    this.normalize();
  }
  kinetic(m = 1) {
    const re = this.re.slice(), im = this.im.slice();
    TN.fft(re, im, false);
    let t = 0;
    for (let i = 0; i < this.n; i++) t += this.k2[i] / (2 * m) * (re[i] * re[i] + im[i] * im[i]);
    return t * this.dx / this.n;
  }
  potential() {
    let v = 0;
    for (let i = 0; i < this.n; i++) v += this.V[i] * (this.re[i] ** 2 + this.im[i] ** 2);
    return v * this.dx;
  }
  posMean() { let s = 0; for (let i = 0; i < this.n; i++) s += this.x[i] * (this.re[i] ** 2 + this.im[i] ** 2); return s * this.dx; }
  density() { const d = new Float64Array(this.n); for (let i = 0; i < this.n; i++) d[i] = this.re[i] ** 2 + this.im[i] ** 2; return d; }
};

/* ---------- 实对称矩阵 Jacobi 本征解 ---------- */
TN.jacobi = function (A, n) {
  const a = []; for (let i = 0; i < n; i++) a.push(A[i].slice());
  const v = []; for (let i = 0; i < n; i++) { v.push(new Array(n).fill(0)); v[i][i] = 1; }
  for (let sweep = 0; sweep < 60; sweep++) {
    let off = 0;
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) off += a[i][j] * a[i][j];
    if (off < 1e-18) break;
    for (let p = 0; p < n - 1; p++) for (let q = p + 1; q < n; q++) {
      if (Math.abs(a[p][q]) < 1e-20) continue;
      const theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
      const t = Math.sign(theta || 1) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
      const c = 1 / Math.sqrt(t * t + 1), s = t * c;
      for (let k = 0; k < n; k++) {
        const akp = a[k][p], akq = a[k][q];
        a[k][p] = c * akp - s * akq; a[k][q] = s * akp + c * akq;
      }
      for (let k = 0; k < n; k++) {
        const apk = a[p][k], aqk = a[q][k];
        a[p][k] = c * apk - s * aqk; a[q][k] = s * apk + c * aqk;
      }
      for (let k = 0; k < n; k++) {
        const vkp = v[k][p], vkq = v[k][q];
        v[k][p] = c * vkp - s * vkq; v[k][q] = s * vkp + c * vkq;
      }
    }
  }
  const values = []; for (let i = 0; i < n; i++) values.push(a[i][i]);
  const order = values.map((e, i) => [e, i]).sort((p, q) => p[0] - q[0]);
  return { values: order.map(o => o[0]), vectors: order.map(o => v.map(row => row[o[1]])) };
};

/* ---------- 颜色与坐标 ---------- */
TN.colors = { cyan: '#55d9ef', purple: '#ac93ff', green: '#79d7a3', amber: '#e0b25a', pink: '#f08fb0', red: '#ef7d7d', text: '#9eb0ce', axis: '#2b4777', bg: '#050c18' };

/* 连续色标：深蓝 → 青 → 绿 → 黄 → 橙（等值线图的填充色） */
TN.ramp = function (t) {
  const s = Math.max(0, Math.min(1, t));
  const stops = [[8, 18, 44], [30, 82, 130], [60, 180, 190], [120, 210, 140], [225, 190, 90], [240, 130, 80]];
  const u = s * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(u)), f = u - i;
  const a = stops[i], b = stops[i + 1];
  return 'rgb(' + Math.round(a[0] + (b[0] - a[0]) * f) + ',' + Math.round(a[1] + (b[1] - a[1]) * f) + ',' + Math.round(a[2] + (b[2] - a[2]) * f) + ')';
};

TN.frame = function (ctx, W, H, pad) {
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = TN.colors.bg; ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = TN.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
};

TN.plot = function (ctx, W, H, pad, series, opt = {}) {
  TN.frame(ctx, W, H, pad);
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
  ctx.fillStyle = TN.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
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

TN.dots = function (ctx, X, Y, pts, color, r = 4) {
  ctx.fillStyle = color;
  for (const p of pts) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), r, 0, 7); ctx.fill(); }
};

/* ---------- 2D 标量场：填充等值线 + 可选矢量场 ----------
   field = { nx, ny, x0, x1, y0, y1, v: Float64Array(nx*ny) }  v[j*nx+i] 在 (x0+i*(x1-x0)/(nx-1), y0+j*...) */
TN.contour = function (ctx, W, H, pad, field, opt = {}) {
  const { nx, ny, x0, x1, y0, y1, v } = field;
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
    ctx.fillStyle = TN.ramp((a - vmin) / (vmax - vmin));
    ctx.fillRect(pad.l + i * dxc - 0.5, H - pad.b - (j + 1) * dyc - 0.5, dxc + 1, dyc + 1);
  }
  ctx.strokeStyle = TN.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, iw, ih);
  if (opt.levels) {
    const nl = opt.levels.length;
    for (let li = 0; li < nl; li++) {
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
          const f = (e + 1) % 4, q0 = q[e], q1 = q[f];
          if ((q0 - L) * (q1 - L) >= 0) continue;
          const t = (L - q0) / (q1 - q0);
          const ax = px[e] + (px[f] - px[e]) * t, ay = py[e] + (py[f] - py[e]) * t;
          ctx.moveTo(ax, ay);
          ctx.arc(ax, ay, 0.7, 0, 7);
        }
      }
      ctx.stroke(); ctx.setLineDash([]);
    }
  }
  if (opt.arrows) {
    ctx.save();ctx.beginPath();ctx.rect(pad.l,pad.t,iw,ih);ctx.clip();
    const { fx, fy } = opt.arrows;
    const stride = opt.arrowStride || 4;
    const scale = opt.arrowScale || 12;
    ctx.strokeStyle = opt.arrowColor || TN.colors.cyan; ctx.lineWidth = 1.2;
    for (let j = 0; j < ny; j += stride) for (let i = 0; i < nx; i += stride) {
      const k = j * nx + i, ux = fx[k], uy = fy[k];
      const m = Math.hypot(ux, uy); if (m < 1e-9) continue;
      const cx = pad.l + i * dxc, cy = H - pad.b - j * dyc;
      const dx = ux / m * Math.min(1, m * scale) * dxc * stride * .45;
      const dy = -uy / m * Math.min(1, m * scale) * dyc * stride * .45;
      ctx.beginPath(); ctx.moveTo(cx - dx, cy - dy); ctx.lineTo(cx + dx, cy + dy);
      const ang = Math.atan2(dy, dx);
      ctx.moveTo(cx + dx, cy + dy);
      ctx.lineTo(cx + dx - 4 * Math.cos(ang - .5), cy + dy - 4 * Math.sin(ang - .5));
      ctx.moveTo(cx + dx, cy + dy);
      ctx.lineTo(cx + dx - 4 * Math.cos(ang + .5), cy + dy - 4 * Math.sin(ang + .5));
      ctx.stroke();
    }
    ctx.restore();
  }
  ctx.font = '14px ui-monospace, Consolas, monospace';
  ctx.save();ctx.fillStyle='rgba(2,12,25,.78)';
  ctx.fillRect(pad.l,pad.t,iw,23);ctx.restore();
  ctx.fillStyle = '#eef7ff'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText((opt.vlabel || 'V') + ': ' + vmin.toPrecision(3) + ' … ' + vmax.toPrecision(3), pad.l + 5, pad.t + 4, opt.tag ? iw*.40 : iw*.94);
  ctx.textBaseline = 'bottom'; ctx.textAlign = 'left';
  ctx.fillText(x0.toFixed(2), pad.l + 2, H - pad.b + 13);
  ctx.textAlign = 'right'; ctx.fillText(x1.toFixed(2), W - pad.r - 2, H - pad.b + 13);
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('min ' + yminLabel(y0), pad.l - 32, Y(y0) - 5);
  ctx.fillText('max ' + yminLabel(y1), pad.l - 32, Y(y1) - 5);
  if (opt.tag) { ctx.fillStyle = opt.tagColor || TN.colors.pink; ctx.textAlign = 'right'; ctx.fillText(opt.tag, W - pad.r - 6, pad.t + 4,iw*.56); }
  return { X, Y, vmin, vmax };
};
function yminLabel(v) { return Math.abs(v) >= 100 ? v.toFixed(0) : v.toFixed(2); }

/* ---------- 历史缓冲 ---------- */
TN.History = class {
  constructor(cap = 400) { this.cap = cap; this.data = []; }
  push(v) { this.data.push(v); if (this.data.length > this.cap) this.data.shift(); }
  series(label, color, row) {
    const x = this.data.map((_, i) => i);
    return { x, y: this.data.slice(), color, label, row, w: 1.6 };
  }
  clear() { this.data = []; }
};

/* ---------- 数值小工具 ---------- */
TN.linspace = function (a, b, n) { const r = []; for (let i = 0; i < n; i++) r.push(a + (b - a) * i / (n - 1)); return r; };
TN.mean = a => a.reduce((s, v) => s + v, 0) / a.length;
TN.stdev = a => { const m = TN.mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / Math.max(1, a.length - 1)); };
/* mulberry32：可复现伪随机数。u()∈[0,1)，n() 为标准正态（12 个均匀数之和，方差恰为 1）。
   注意不要用 "seed*大素数&掩码" 的 LCG：JS 浮点会丢掉低位，噪声方差直接错。 */
TN.rng = function (seed) {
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

/* ---------- 稠密小矩阵、QR 与截断 SVD ----------
   本站只碰两种规模：单/双格点门（4×4）与 MPS 展开矩阵 (chi·d)×(d·chi)，
   所以 Gram-Schmidt + AᵀA 的 Jacobi 本征分解就够，不引入 LAPACK。 */
TN.gemm = function (A, B, m, n, p) {              /* A(m×n)·B(n×p)，均行主序 Float64Array */
  const C = new Float64Array(m * p);
  for (let i = 0; i < m; i++) for (let k = 0; k < n; k++) {
    const a = A[i * n + k]; if (!a) continue;
    for (let j = 0; j < p; j++) C[i * p + j] += a * B[k * p + j];
  }
  return C;
};
TN.dot = function (a, b) { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
TN.nrm = a => Math.sqrt(TN.dot(a, a));

TN.qr = function (A, m, n) {                      /* 列 QR（MGS + 二次正交化），m≥n */
  const Q = new Float64Array(m * n), R = new Float64Array(n * n);
  for (let j = 0; j < n; j++) {
    const q = new Float64Array(m);
    for (let i = 0; i < m; i++) q[i] = A[i * n + j];
    for (let pass = 0; pass < 2; pass++) for (let k = 0; k < j; k++) {
      let d = 0; for (let i = 0; i < m; i++) d += q[i] * Q[i * n + k];
      for (let i = 0; i < m; i++) q[i] -= d * Q[i * n + k];
    }
    let nr = TN.nrm(q);
    if (nr < 1e-11) {                             /* 退化列：补一个与已有列无关的单位向量 */
      q.fill(0);
      for (let e = 0; e < m; e++) {
        q[e] = 1; let bad = false;
        for (let k = 0; k < j; k++) { let t = 0; for (let i = 0; i < m; i++) t += q[i] * Q[i * n + k]; if (Math.abs(t) > 1e-8) bad = true; }
        if (!bad) break; q[e] = 0;
      }
      nr = TN.nrm(q) || 1;
    }
    for (let i = 0; i < m; i++) Q[i * n + j] = q[i] / nr;
    for (let k = 0; k <= j; k++) { let d = 0; for (let i = 0; i < m; i++) d += A[i * n + j] * Q[i * n + k]; R[k * n + j] = d; }
  }
  return { Q, R };
};

/* 截断友好 SVD：对 AᵀA（n×n 对称）做本征分解。返回降序 s、右奇异向量 V（列）、左奇异向量 U。 */
TN.svdAv = function (A, m, n) {
  const G = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let d = 0; for (let k = 0; k < m; k++) d += A[k * n + i] * A[k * n + j];
    G[i * n + j] = d; G[j * n + i] = d;
  }
  const rows = []; for (let i = 0; i < n; i++) rows.push(Array.from(G.slice(i * n, (i + 1) * n)));
  const e = TN.jacobi(rows, n);
  const order = e.values.map((v, i) => [v, i]).sort((a, b) => b[0] - a[0]);
  const s = order.map(x => Math.sqrt(Math.max(0, x[0])));
  const V = new Float64Array(n * n);
  for (let c = 0; c < n; c++) { const col = e.vectors[order[c][1]]; for (let r = 0; r < n; r++) V[r * n + c] = col[r]; }
  const AV = TN.gemm(A, V, m, n, n);
  const U = new Float64Array(m * n);
  const tol = 1e-12 * (s[0] || 1);
  for (let c = 0; c < n; c++) {
    const inv = s[c] > tol ? 1 / s[c] : 0;
    for (let r = 0; r < m; r++) U[r * n + c] = AV[r * n + c] * inv;
  }
  return { s, V, U };
};

/* 实对称小矩阵的指数 e^{tH}：谱分解 */
TN.expmReal = function (t, H, n) {
  const rows = []; for (let i = 0; i < n; i++) rows.push(Array.from(H.slice(i * n, (i + 1) * n)));
  const e = TN.jacobi(rows, n), out = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    let s = 0; for (let k = 0; k < n; k++) s += e.vectors[k][i] * Math.exp(t * e.values[k]) * e.vectors[k][j];
    out[i * n + j] = s;
  }
  return out;
};

/* ---------- 横场 Ising 链：H = −JΣ Z_iZ_{i+1} − hΣ X_i，基矢 = σ^z 比特串（格点 0 为最高位） ---------- */
TN.makeIsing = function (L, J, h, pbc) {
  const dim = 1 << L, diag = new Float64Array(dim);
  const zb = (s, i) => ((s >> (L - 1 - i)) & 1) ? -1 : 1;
  const nb = pbc ? L : L - 1, bonds = [];
  for (let i = 0; i < nb; i++) bonds.push([i, (i + 1) % L]);
  for (let s = 0; s < dim; s++) { let e = 0; for (const [i, j] of bonds) e += zb(s, i) * zb(s, j); diag[s] = -J * e; }
  const flip = i => L - 1 - i;
  const apply = (v, out) => {
    for (let s = 0; s < dim; s++) out[s] = diag[s] * v[s];
    for (let i = 0; i < L; i++) { const b = 1 << flip(i); for (let s = 0; s < dim; s++) out[s] -= h * v[s ^ b]; }
    return out;
  };
  return { L, dim, diag, apply, bonds, nb, J, h, pbc, zb };
};

/* ---------- Krylov：Lanczos（全重新正交化）→ 基态能、能隙，以及 exp(τH)v₀ / exp(−itH)v₀ ---------- */
TN.Krylov = class {
  constructor(op, dim, v0, m) {
    m = Math.min(m, dim); this.dim = dim;
    const V = this.V = [], al = new Float64Array(m), be = new Float64Array(m), w = new Float64Array(dim);
    const v = Float64Array.from(v0); const n0 = this.n0 = TN.nrm(v) || 1;
    for (let i = 0; i < dim; i++) v[i] /= n0;
    V.push(v);
    for (let k = 0; k < m; k++) {
      op.apply(V[k], w);
      const a = TN.dot(w, V[k]); al[k] = a;
      for (let i = 0; i < dim; i++) w[i] -= a * V[k][i];
      for (let pass = 0; pass < 2; pass++) for (let j = 0; j <= k; j++) {
        const d = TN.dot(w, V[j]); for (let i = 0; i < dim; i++) w[i] -= d * V[j][i];
      }
      const b = TN.nrm(w);
      if (k + 1 < m) { be[k] = b; V.push(b > 1e-14 ? w.map(x => x / b) : new Float64Array(dim)); }
      if (b < 1e-13) { m = k + 1; break; }
    }
    const T = []; for (let i = 0; i < m; i++) T.push(new Array(m).fill(0));
    for (let i = 0; i < m; i++) { T[i][i] = al[i]; if (i + 1 < m) T[i][i + 1] = T[i + 1][i] = be[i]; }
    const e = TN.jacobi(T, m);
    this.m = m; this.theta = e.values; this.W = e.vectors;
    this.E0 = e.values[0]; this.gap = e.values.length > 1 ? e.values[1] - e.values[0] : 0;
  }
  prop(t, imag) {
    const m = this.m, W = this.W, dim = this.dim;
    const gr = new Float64Array(m), gi = imag ? null : new Float64Array(m);
    for (let j = 0; j < m; j++) {
      const c = W[j][0];                               /* e₁ 在本征矢 j 上的分量 = W[j][0]，不是 W[0][j] */
      if (imag) gr[j] = c * Math.exp(-t * this.theta[j]);
      else { const ph = t * this.theta[j]; gr[j] = c * Math.cos(ph); gi[j] = -c * Math.sin(ph); }
    }
    const re = new Float64Array(dim), im = imag ? null : new Float64Array(dim), sc = this.n0;
    for (let k = 0; k < m; k++) {
      let ar = 0, ai = 0;
      for (let j = 0; j < m; j++) { const w = W[j][k]; if (!w) continue; ar += w * gr[j]; if (!imag) ai += w * gi[j]; }
      if (!ar && (imag || !ai)) continue;
      const v = this.V[k];
      for (let i = 0; i < dim; i++) { re[i] += ar * v[i] * sc; if (!imag) im[i] += ai * v[i] * sc; }
    }
    return { re, im };
  }
};

/* 把态矢量按前 cut 个格点做 Schmidt 分解 → 纠缠熵与奇异值 */
TN.schmidt = function (psi, dim, cut) {
  const a = 1 << cut, b = dim >> cut, M = new Float64Array(a * b);
  const sh = Math.log2(b) | 0;
  for (let s = 0; s < dim; s++) M[(s >> sh) * b + (s & (b - 1))] = psi[s];
  const { s } = TN.svdAv(M, a, b);
  const p = Array.from(s).map(v => v * v), tot = p.reduce((u, v) => u + v, 0) || 1;
  let S = 0; for (const q of p) { const r = q / tot; if (r > 1e-16) S -= r * Math.log(r); }
  return { S: Math.max(0, S), sv: s.map(v => v / Math.sqrt(tot)), p: p.map(v => v / tot) };
};

/* ---------- 矩阵乘积态（实系数）：张量索引 (a·d+s)·r+b；格点 0 是最左（最高位） ---------- */
TN.MPS = class {
  constructor(L) { this.L = L; this.d = 2; this.A = []; }
  static random(L, chi, seed) {
    const m = new TN.MPS(L); const r = TN.rng(seed || 12345);
    for (let i = 0; i < L; i++) {
      const l = i === 0 ? 1 : chi, rr = i === L - 1 ? 1 : chi, t = new Float64Array(l * 2 * rr);
      for (let k = 0; k < t.length; k++) t[k] = r.n() * 0.5;
      m.A.push({ t, l, r: rr });
    }
    m.normalize(); return m;
  }
  static product(L, vecs) {
    const m = new TN.MPS(L);
    for (let i = 0; i < L; i++) m.A.push({ t: Float64Array.from(vecs[i]), l: 1, r: 1 });
    return m;
  }
  static neel(L) {
    const v = []; for (let i = 0; i < L; i++) v.push(i % 2 ? new Float64Array([0, 1]) : new Float64Array([1, 0]));
    return TN.MPS.product(L, v);
  }
  static ghz(L) {                                     /* (|00…0⟩+|11…1⟩)/√2，χ=2 */
    const m = new TN.MPS(L);
    for (let i = 0; i < L; i++) {
      const l = i === 0 ? 1 : 2, r = i === L - 1 ? 1 : 2, t = new Float64Array(l * 2 * r);
      if (i === 0) { t[(0 * 2 + 0) * r + 0] = 1; t[(0 * 2 + 1) * r + 1] = 1; }
      else if (i === L - 1) { t[(0 * 2 + 0) * r] = 1; t[(1 * 2 + 1) * r] = 1; }
      else { t[(0 * 2 + 0) * r + 0] = 1; t[(1 * 2 + 1) * r + 1] = 1; }
      m.A.push({ t, l, r });
    }
    m.normalize(); return m;
  }
  maxChi() { let c = 1; for (const a of this.A) c = Math.max(c, a.l, a.r); return c; }
  store() { let s = 0; for (const a of this.A) s += a.t.length; return s; }
  /* 注意：MPS 的范数不是系数的欧氏范数（只有规范化形式下才相等），必须真收缩。
     本站 L≤12，直接走 toVector()，把这件事做对且便宜。 */
  norm() { return TN.nrm(this.toVector()); }
  /* 只缩放一个张量：对整条链而言态是各张量的多重线性函数，逐张量除会除以 n^L。 */
  normalize() {
    const n = this.norm(); if (!n) return;
    const a = this.A[0].t; for (let i = 0; i < a.length; i++) a[i] /= n;
  }
  toVector() {
    const dim = 1 << this.L, psi = new Float64Array(dim);
    let buf = new Float64Array([1]);
    for (let i = 0; i < this.L; i++) {
      const a = this.A[i], rows = buf.length / a.l, nb = new Float64Array(rows * 2 * a.r);
      for (let g = 0; g < rows; g++) for (let s = 0; s < 2; s++) for (let b = 0; b < a.r; b++)
        for (let x = 0; x < a.l; x++) nb[(g * 2 + s) * a.r + b] += buf[g * a.l + x] * a.t[(x * 2 + s) * a.r + b];
      buf = nb;
    }
    psi.set(buf); return psi;
  }
  /* 逐键 SVD 展开：chiMax 足够大时精确复现；同时累计各键被丢弃的权重平方和，
     它给出整条链截断误差的上界（只在单键截断时取等号）。 */
  fromVector(psi, chiMax) {
    this.A = []; this.truncSum = 0; const L = this.L;
    let M = Float64Array.from(psi), l = 1, cols = psi.length;
    for (let i = 0; i < L - 1; i++) {
      const n = cols >> 1, m = l * 2;
      const { s, U } = TN.svdAv(M, m, n);
      const keep = Math.max(1, Math.min(m, n, chiMax || 1e9));
      for (let x = keep; x < Math.min(m, n); x++) this.truncSum += s[x] * s[x];
      const t = new Float64Array(m * keep);
      for (let g = 0; g < m; g++) for (let b = 0; b < keep; b++) t[g * keep + b] = U[g * n + b];
      this.A.push({ t, l, r: keep });
      const RS = new Float64Array(keep * n);        /* 余下部 = Uᵀ·M（= diag(s)·Vᵀ 的前 keep 行） */
      for (let x = 0; x < keep; x++) for (let b = 0; b < n; b++) {
        let d = 0; for (let g = 0; g < m; g++) d += U[g * n + x] * M[g * n + b];
        RS[x * n + b] = d;
      }
      M = RS; l = keep; cols = n;
    }
    const t = new Float64Array(l * 2);
    for (let g = 0; g < l * 2; g++) t[g] = M[g];
    this.A.push({ t, l, r: 1 });
    return this;
  }
  /* 二阶 splitting：H = −JΣZZ − hΣX 的两半各自对易 ⇒  斜 ZZ 门 + 单格 X 门。
     注意不能把 X 折进键门里按 h/2 分摊——开链两端的横向场会被少算一半，
     那会让虚时收敛到"另一条哈密顿量"的基态：误差既不随 dτ 也不随 χ 改善。 */
  static bondGate(dtau, J) {                       /* exp(+dτ·J Z⊗Z)，对角 */
    const G = new Float64Array(16), ep = Math.exp(dtau * J), em = Math.exp(-dtau * J);
    G[0] = ep; G[5] = em; G[10] = em; G[15] = ep;
    return G;
  }
  static siteGate(dtau, h) { return TN.expmReal(dtau * h, new Float64Array([0, 1, 1, 0]), 2); }
  /* 单格点 2×2 门：A'[(a,s,b)] = Σ_s' G[s,s'] A[(a,s',b)] */
  applySite(i, G) {
    const A = this.A[i], d = 2, t = new Float64Array(A.t.length);
    for (let a = 0; a < A.l; a++) for (let s = 0; s < d; s++) for (let b = 0; b < A.r; b++) {
      let v = 0;
      for (let q = 0; q < d; q++) v += G[s * d + q] * A.t[(a * d + q) * A.r + b];
      t[(a * d + s) * A.r + b] = v;
    }
    A.t = t;
  }
  /* 在键 (i,i+1) 上作用 4×4 门并按 chiMax 截断（SVD 后左右各分 √s） */
  applyBond(i, G, chiMax) {
    const A = this.A[i], B = this.A[i + 1], d = 2;
    const m = A.l * d, n = d * B.r;
    const TH = new Float64Array(m * n);
    for (let a = 0; a < A.l; a++) for (let s1 = 0; s1 < d; s1++) for (let c = 0; c < A.r; c++) {
      const av = A.t[(a * d + s1) * A.r + c]; if (!av) continue;
      for (let s2 = 0; s2 < d; s2++) for (let b = 0; b < B.r; b++) TH[((a * d + s1) * n) + s2 * B.r + b] += av * B.t[(c * d + s2) * B.r + b];
    }
    const GA = new Float64Array(m * n);
    for (let a = 0; a < A.l; a++) for (let s1 = 0; s1 < d; s1++) for (let s2 = 0; s2 < d; s2++) {
      for (let q1 = 0; q1 < d; q1++) for (let q2 = 0; q2 < d; q2++) {
        const g = G[(s1 * d + s2) * d * d + (q1 * d + q2)]; if (!g) continue;
        for (let b = 0; b < B.r; b++)
          GA[((a * d + s1) * n) + s2 * B.r + b] += g * TH[((a * d + q1) * n) + q2 * B.r + b];
      }
    }
    const { s, U, V } = TN.svdAv(GA, m, n);
    const keep = Math.max(1, Math.min(m, n, chiMax || 1e9));
    const cut = s.slice(keep).reduce((u, v) => u + v * v, 0);   /* 截断误差 = 丢弃权重之和 */
    const sq = s.map(v => Math.sqrt(v));
    const At = new Float64Array(A.l * d * keep), Bt = new Float64Array(keep * d * B.r);
    for (let a = 0; a < A.l; a++) for (let s1 = 0; s1 < d; s1++) for (let x = 0; x < keep; x++)
      At[((a * d + s1) * keep) + x] = U[((a * d + s1) * n) + x] * sq[x];
    /* 右因子 = diag(√s)·Vᵀ */
    for (let x = 0; x < keep; x++) for (let s2 = 0; s2 < d; s2++) for (let b = 0; b < B.r; b++)
      Bt[((x * d + s2) * B.r) + b] = sq[x] * V[(s2 * B.r + b) * n + x];
    this.A[i] = { t: At, l: A.l, r: keep };
    this.A[i + 1] = { t: Bt, l: keep, r: B.r };
    return cut;
  }
  energy(op) {
    const psi = this.toVector(), dim = psi.length, buf = new Float64Array(dim);
    op.apply(psi, buf);
    return TN.dot(psi, buf) / (TN.dot(psi, psi) || 1);
  }
  mags(op) {
    const psi = this.toVector(), dim = psi.length, z = [], x = [];
    for (let i = 0; i < this.L; i++) {
      let a = 0, b = 0; const f = 1 << (this.L - 1 - i);
      for (let s = 0; s < dim; s++) { a += psi[s] * psi[s] * op.zb(s, i); b += psi[s] * psi[s ^ f]; }
      z.push(a); x.push(b);
    }
    return { z, x };
  }
};

/* 复态的半链纠缠熵：先构造 ρ_A（复厄米），再用 2a×2a 实对称嵌入做本征分解。
   嵌入谱里每个真实本征值出现两次，所以熵取一半。 */
TN.schmidtC = function (re, im, L, cut) {
  const a = 1 << cut, b = 1 << (L - cut), dim = a * b;
  const RR = new Float64Array(a * a), RI = new Float64Array(a * a);
  for (let i = 0; i < a; i++) for (let j = 0; j <= i; j++) {
    let sr = 0, si = 0;
    for (let n = 0; n < b; n++) {
      const zr = re[i * b + n], zi = im ? im[i * b + n] : 0, wr = re[j * b + n], wi = im ? im[j * b + n] : 0;
      sr += zr * wr + zi * wi; si += zi * wr - zr * wi;
    }
    RR[i * a + j] = sr; RR[j * a + i] = sr; RI[i * a + j] = si; RI[j * a + i] = -si;
  }
  const n2 = 2 * a, M = [];
  for (let i = 0; i < n2; i++) M.push(new Array(n2).fill(0));
  for (let i = 0; i < a; i++) for (let j = 0; j < a; j++) {
    M[i][j] = RR[i * a + j]; M[a + i][a + j] = RR[i * a + j];
    M[i][a + j] = -RI[i * a + j]; M[a + i][j] = RI[i * a + j];
  }
  const e = TN.jacobi(M, n2);
  /* 嵌入谱里每个真实本征值出现两次：S = (1/2)Σ_{2a}(−λ ln λ)。顺带返回归一化降序权重谱。 */
  let S = 0;
  for (const lam of e.values) { if (lam > 1e-16) S -= lam * Math.log(lam); }
  let w = e.values.map(v => Math.max(0, v / 2)).sort((p, q) => q - p).slice(0, a);
  const tot = w.reduce((u, v) => u + v, 0) || 1;
  w = w.map(v => v / tot).filter(v => v > 1e-11);
  return { S: Math.max(0, S / 2), w };
};

/* ---------- 页面装配（与量子站同一套控件契约） ---------- */
TN.boot = function () {
  const id = +document.body.dataset.chapter;
  const def = TN.chapters[id];
  if (!def) { document.getElementById('lessonBody').innerHTML = '<p>本章尚未注册。</p>'; return; }
  const $ = s => document.querySelector(s);
  $('#chapterEyebrow').textContent = def.eyebrow || ('第 ' + id + ' 章');
  $('#chapterTitle').textContent = def.title;
  $('#chapterIntro').textContent = def.intro;
  $('#demoTitle').textContent = def.demo;
  $('#labCaption').textContent = def.caption;
  $('#lessonBody').innerHTML = def.lesson;

  const ids = Object.keys(TN.chapters).map(Number).sort((a, b) => a - b);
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

document.addEventListener('DOMContentLoaded', TN.boot);
