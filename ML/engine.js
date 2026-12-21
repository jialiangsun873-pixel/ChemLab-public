/* ML Lab 共享引擎：三种自动微分 / 反向传播 MLP 与 Adam / 闭式 ridge / 正规化流 / 辛网络 / 绘图与页面装配 */

const ML = { chapters: {} };

ML.register = function (id, def) { ML.chapters[id] = def; };

/* ---------- 实对称矩阵 Jacobi 本征解 ---------- */
ML.jacobi = function (A, n) {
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
ML.colors = { cyan: '#55d9ef', purple: '#ac93ff', green: '#79d7a3', amber: '#e0b25a', pink: '#f08fb0', red: '#ef7d7d', text: '#9eb0ce', axis: '#2b4777', bg: '#050c18' };

/* 连续色标：深蓝 → 青 → 绿 → 黄 → 橙（等值线图的填充色） */
ML.ramp = function (t) {
  const s = Math.max(0, Math.min(1, t));
  const stops = [[8, 18, 44], [30, 82, 130], [60, 180, 190], [120, 210, 140], [225, 190, 90], [240, 130, 80]];
  const u = s * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(u)), f = u - i;
  const a = stops[i], b = stops[i + 1];
  return 'rgb(' + Math.round(a[0] + (b[0] - a[0]) * f) + ',' + Math.round(a[1] + (b[1] - a[1]) * f) + ',' + Math.round(a[2] + (b[2] - a[2]) * f) + ')';
};

ML.frame = function (ctx, W, H, pad) {
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = ML.colors.bg; ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = ML.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
};

ML.plot = function (ctx, W, H, pad, series, opt = {}) {
  ML.frame(ctx, W, H, pad);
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
  ctx.fillStyle = ML.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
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

ML.dots = function (ctx, X, Y, pts, color, r = 4) {
  ctx.fillStyle = color;
  for (const p of pts) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), r, 0, 7); ctx.fill(); }
};

/* ---------- 2D 标量场：填充等值线 + 可选矢量场 ----------
   field = { nx, ny, x0, x1, y0, y1, v: Float64Array(nx*ny) }  v[j*nx+i] 在 (x0+i*(x1-x0)/(nx-1), y0+j*...) */
ML.contour = function (ctx, W, H, pad, field, opt = {}) {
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
    ctx.fillStyle = ML.ramp((a - vmin) / (vmax - vmin));
    ctx.fillRect(pad.l + i * dxc - 0.5, H - pad.b - (j + 1) * dyc - 0.5, dxc + 1, dyc + 1);
  }
  ctx.strokeStyle = ML.colors.axis; ctx.lineWidth = 1;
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
    ctx.strokeStyle = opt.arrowColor || ML.colors.cyan; ctx.lineWidth = 1.2;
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
  if (opt.tag) { ctx.fillStyle = opt.tagColor || ML.colors.pink; ctx.textAlign = 'right'; ctx.fillText(opt.tag, W - pad.r - 6, pad.t + 4,iw*.56); }
  return { X, Y, vmin, vmax };
};
function yminLabel(v) { return Math.abs(v) >= 100 ? v.toFixed(0) : v.toFixed(2); }

/* ---------- 历史缓冲 ---------- */
ML.History = class {
  constructor(cap = 400) { this.cap = cap; this.data = []; }
  push(v) { this.data.push(v); if (this.data.length > this.cap) this.data.shift(); }
  series(label, color, row) {
    const x = this.data.map((_, i) => i);
    return { x, y: this.data.slice(), color, label, row, w: 1.6 };
  }
  clear() { this.data = []; }
};

/* ---------- 数值小工具 ---------- */
ML.linspace = function (a, b, n) { const r = []; for (let i = 0; i < n; i++) r.push(a + (b - a) * i / (n - 1)); return r; };
ML.mean = a => a.reduce((s, v) => s + v, 0) / a.length;
ML.stdev = a => { const m = ML.mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / Math.max(1, a.length - 1)); };
/* mulberry32：可复现伪随机数。u()∈[0,1)，n() 为标准正态（12 个均匀数之和，方差恰为 1）。
   注意不要用 "seed*大素数&掩码" 的 LCG：JS 浮点会丢掉低位，噪声方差直接错。 */
ML.rng = function (seed) {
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
ML.gemm = function (A, B, m, n, p) {              /* A(m×n)·B(n×p)，均行主序 Float64Array */
  const C = new Float64Array(m * p);
  for (let i = 0; i < m; i++) for (let k = 0; k < n; k++) {
    const a = A[i * n + k]; if (!a) continue;
    for (let j = 0; j < p; j++) C[i * p + j] += a * B[k * p + j];
  }
  return C;
};
ML.dot = function (a, b) { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
ML.nrm = a => Math.sqrt(ML.dot(a, a));

ML.qr = function (A, m, n) {                      /* 列 QR（MGS + 二次正交化），m≥n */
  const Q = new Float64Array(m * n), R = new Float64Array(n * n);
  for (let j = 0; j < n; j++) {
    const q = new Float64Array(m);
    for (let i = 0; i < m; i++) q[i] = A[i * n + j];
    for (let pass = 0; pass < 2; pass++) for (let k = 0; k < j; k++) {
      let d = 0; for (let i = 0; i < m; i++) d += q[i] * Q[i * n + k];
      for (let i = 0; i < m; i++) q[i] -= d * Q[i * n + k];
    }
    let nr = ML.nrm(q);
    if (nr < 1e-11) {                             /* 退化列：补一个与已有列无关的单位向量 */
      q.fill(0);
      for (let e = 0; e < m; e++) {
        q[e] = 1; let bad = false;
        for (let k = 0; k < j; k++) { let t = 0; for (let i = 0; i < m; i++) t += q[i] * Q[i * n + k]; if (Math.abs(t) > 1e-8) bad = true; }
        if (!bad) break; q[e] = 0;
      }
      nr = ML.nrm(q) || 1;
    }
    for (let i = 0; i < m; i++) Q[i * n + j] = q[i] / nr;
    for (let k = 0; k <= j; k++) { let d = 0; for (let i = 0; i < m; i++) d += A[i * n + j] * Q[i * n + k]; R[k * n + j] = d; }
  }
  return { Q, R };
};

/* 截断友好 SVD：对 AᵀA（n×n 对称）做本征分解。返回降序 s、右奇异向量 V（列）、左奇异向量 U。 */
ML.svdAv = function (A, m, n) {
  const G = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let d = 0; for (let k = 0; k < m; k++) d += A[k * n + i] * A[k * n + j];
    G[i * n + j] = d; G[j * n + i] = d;
  }
  const rows = []; for (let i = 0; i < n; i++) rows.push(Array.from(G.slice(i * n, (i + 1) * n)));
  const e = ML.jacobi(rows, n);
  const order = e.values.map((v, i) => [v, i]).sort((a, b) => b[0] - a[0]);
  const s = order.map(x => Math.sqrt(Math.max(0, x[0])));
  const V = new Float64Array(n * n);
  for (let c = 0; c < n; c++) { const col = e.vectors[order[c][1]]; for (let r = 0; r < n; r++) V[r * n + c] = col[r]; }
  const AV = ML.gemm(A, V, m, n, n);
  const U = new Float64Array(m * n);
  const tol = 1e-12 * (s[0] || 1);
  for (let c = 0; c < n; c++) {
    const inv = s[c] > tol ? 1 / s[c] : 0;
    for (let r = 0; r < m; r++) U[r * n + c] = AV[r * n + c] * inv;
  }
  return { s, V, U };
};

/* 实对称小矩阵的指数 e^{tH}：谱分解 */
ML.expmReal = function (t, H, n) {
  const rows = []; for (let i = 0; i < n; i++) rows.push(Array.from(H.slice(i * n, (i + 1) * n)));
  const e = ML.jacobi(rows, n), out = new Float64Array(n * n);
  for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
    let s = 0; for (let k = 0; k < n; k++) s += e.vectors[k][i] * Math.exp(t * e.values[k]) * e.vectors[k][j];
    out[i * n + j] = s;
  }
  return out;
};

/* ---------- 三种导数：有限差分 / 前向模式（对偶数）/ 反向模式（磁带） ---------- */
ML.fd = function (f, x, h) { return (f(x + h) - f(x - h)) / (2 * h); };
ML.Dual = class {
  constructor(v, d) { this.v = v; this.d = d === undefined ? 1 : d; }
  add(o) { return new ML.Dual(this.v + o.v, this.d + o.d); }
  sub(o) { return new ML.Dual(this.v - o.v, this.d - o.d); }
  mul(o) { return new ML.Dual(this.v * o.v, this.d * o.v + this.v * o.d); }
  div(o) { return new ML.Dual(this.v / o.v, (this.d * o.v - this.v * o.d) / (o.v * o.v)); }
  exp() { const e = Math.exp(this.v); return new ML.Dual(e, e * this.d); }
  log() { return new ML.Dual(Math.log(this.v), this.d / this.v); }
  sin() { return new ML.Dual(Math.sin(this.v), Math.cos(this.v) * this.d); }
  tanh() { const t = Math.tanh(this.v); return new ML.Dual(t, (1 - t * t) * this.d); }
  pow(n) { return new ML.Dual(Math.pow(this.v, n), n * Math.pow(this.v, n - 1) * this.d); }
};
/* 反向模式：每个节点存值、梯度与扁平的 [父索引, ∂/∂父] 表；一次反向遍历拿到所有输入的偏导。 */
ML.Tape = class {
  constructor() { this.v = []; }
  input(x) { this.v.push({ v: x, g: 0, p: [] }); return this.v.length - 1; }
  new_(val, pairs) { this.v.push({ v: val, g: 0, p: pairs }); return this.v.length - 1; }
  add(a, b) { return this.new_(this.v[a].v + this.v[b].v, [a, 1, b, 1]); }
  sub(a, b) { return this.new_(this.v[a].v - this.v[b].v, [a, 1, b, -1]); }
  div(a, b) { const d = this.v[b].v; return this.new_(this.v[a].v / d, [a, 1 / d, b, -this.v[a].v / (d * d)]); }
  mul(a, b) { return this.new_(this.v[a].v * this.v[b].v, [a, this.v[b].v, b, this.v[a].v]); }
  scale(a, c) { return this.new_(this.v[a].v * c, [a, c]); }
  tanh(a) { const t = Math.tanh(this.v[a].v); return this.new_(t, [a, 1 - t * t]); }
  exp(a) { const e = Math.exp(this.v[a].v); return this.new_(e, [a, e]); }
  sin(a) { return this.new_(Math.sin(this.v[a].v), [a, Math.cos(this.v[a].v)]); }
  pow(a, n) { return this.new_(Math.pow(this.v[a].v, n), [a, n * Math.pow(this.v[a].v, n - 1)]); }
  log(a) { return this.new_(Math.log(Math.max(1e-300, this.v[a].v)), [a, 1 / Math.max(1e-300, this.v[a].v)]); }
  back(out, keep) {
    const V = this.v; if (!keep) for (const n of V) n.g = 0; V[out].g = 1;
    for (let i = V.length - 1; i >= 0; i--) {
      const g = V[i].g, pp = V[i].p; if (!g || !pp.length) continue;
      for (let k = 0; k < pp.length; k += 2) V[pp[k]].g += g * pp[k + 1];
    }
  }
  grad(i) { return this.v[i].g; }
};
/* ---------- 闭式解：最小二乘与岭回归（给梯度下降当锚） ---------- */
ML.solve = function (A, b) {                        /* 列主元高斯消元 */
  const n = b.length, M = A.map((r, i) => r.slice().concat([b[i]]));
  for (let c = 0; c < n; c++) {
    let piv = c; for (let r = c + 1; r < n; r++) if (Math.abs(M[r][c]) > Math.abs(M[piv][c])) piv = r;
    const tmp = M[c]; M[c] = M[piv]; M[piv] = tmp;
    const d = M[c][c] || 1e-14;
    for (let r = 0; r < n; r++) {
      if (r === c) continue;
      const f = M[r][c] / d; if (!f) continue;
      for (let k = c; k <= n; k++) M[r][k] -= f * M[c][k];
    }
  }
  return M.map((r, i) => r[n] / (r[i] || 1e-14));
};
ML.ridge = function (X, y, lam) {                   /* w = (XᵀX+λI)⁻¹Xᵀy */
  const n = X.length, p = X[0].length, A = [], b = new Array(p).fill(0);
  for (let i = 0; i < p; i++) A.push(new Array(p).fill(0));
  for (let s = 0; s < n; s++) for (let i = 0; i < p; i++) {
    b[i] += X[s][i] * y[s];
    for (let j = 0; j < p; j++) A[i][j] += X[s][i] * X[s][j];
  }
  for (let i = 0; i < p; i++) A[i][i] += lam;
  return ML.solve(A, b);
};

/* ---------- 多层感知机：tanh 隐层 + 线性输出，手写反向传播 + Adam ---------- */
ML.MLP = class {
  constructor(sizes, seed) {
    const r = ML.rng(seed || 7);
    this.sizes = sizes; this.W = []; this.B = []; this.mW = []; this.vW = []; this.mB = []; this.vB = [];
    for (let l = 0; l < sizes.length - 1; l++) {
      const ni = sizes[l], no = sizes[l + 1], s = Math.sqrt(1 / ni);
      const W = new Float64Array(ni * no);
      for (let i = 0; i < ni * no; i++) W[i] = r.n() * s;
      this.W.push(W); this.B.push(new Float64Array(no));
      this.mW.push(new Float64Array(ni * no)); this.vW.push(new Float64Array(ni * no));
      this.mB.push(new Float64Array(no)); this.vB.push(new Float64Array(no));
    }
    this.t = 0;
  }
  nl() { return this.sizes.length - 1; }
  act(l, z) { return l === this.nl() - 1 ? z : Math.tanh(z); }
  dact(l, z) { if (l === this.nl() - 1) return 1; const t = Math.tanh(z); return 1 - t * t; }
  forward(xs) {
    const A = [Float64Array.from(xs)], Z = [];
    for (let l = 0; l < this.nl(); l++) {
      const ni = this.sizes[l], no = this.sizes[l + 1], W = this.W[l], B = this.B[l];
      const z = new Float64Array(no);
      for (let o = 0; o < no; o++) { let s = B[o]; for (let i = 0; i < ni; i++) s += A[l][i] * W[i * no + o]; z[o] = s; }
      Z.push(z);
      const a = new Float64Array(no); for (let o = 0; o < no; o++) a[o] = this.act(l, z[o]);
      A.push(a);
    }
    return { A, Z };
  }
  predict(xs) { const f = this.forward(xs); return f.A[f.A.length - 1]; }
  /* 标量输入→标量输出，并解析地给出 dy/dx（"力 = −dV/dq" 就靠它，无需数值差分） */
  predict1(x) {
    const { A, Z } = this.forward([x]);
    const L = this.nl();
    let g = new Float64Array([1]);          /* 单输出网络：d(out)/d(out)=1 */
    for (let l = L - 1; l >= 0; l--) {
      const no = this.sizes[l + 1], ni = this.sizes[l], W = this.W[l];
      const gz = new Float64Array(no);
      for (let o = 0; o < no; o++) gz[o] = g[o] * this.dact(l, Z[l][o]);
      const gx = new Float64Array(ni);
      for (let i = 0; i < ni; i++) { let s = 0; for (let o = 0; o < no; o++) s += W[i * no + o] * gz[o]; gx[i] = s; }
      g = gx;
    }
    return [A[L][0], g[0]];
  }
  _back(A, Z, dLoss) {
    const L = this.nl();
    let cur = Float64Array.from(dLoss);
    for (let l = L - 1; l >= 0; l--) {
      const ni = this.sizes[l], no = this.sizes[l + 1], W = this.W[l];
      const g = new Float64Array(no);
      for (let o = 0; o < no; o++) g[o] = cur[o] * this.dact(l, Z[l][o]);
      for (let i = 0; i < ni; i++) for (let o = 0; o < no; o++) this.gW[l][i * no + o] += A[l][i] * g[o];
      for (let o = 0; o < no; o++) this.gB[l][o] += g[o];
      if (l > 0) {
        const prev = new Float64Array(ni);
        for (let i = 0; i < ni; i++) { let s = 0; for (let o = 0; o < no; o++) s += W[i * no + o] * g[o]; prev[i] = s; }
        cur = prev;
      }
    }
  }
  /* batch: 样本数组（每个是输入数组）；target(xs)→目标数组；返回平均 MSE */
  fit(batch, target, lr) {
    const L = this.nl();
    this.gW = this.W.map(W => new Float64Array(W.length));
    this.gB = this.B.map(B => new Float64Array(B.length));
    let err = 0;
    for (const xs of batch) {
      const { A, Z } = this.forward(xs);
      const pred = A[L], tgt = target(xs);
      let e = 0; const d = new Float64Array(pred.length);
      for (let o = 0; o < pred.length; o++) { const df = pred[o] - tgt[o]; e += df * df; d[o] = 2 * df / pred.length; }
      err += e / pred.length;
      this._back(A, Z, d);
    }
    for (let l = 0; l < L; l++) {
      for (let i = 0; i < this.gW[l].length; i++) this.gW[l][i] /= batch.length;
      for (let i = 0; i < this.gB[l].length; i++) this.gB[l][i] /= batch.length;
    }
    this.adam(this.gW, this.gB, lr);
    return err / batch.length;
  }
  adam(gW, gB, lr) {
    this.t++; const b1 = 0.9, b2 = 0.999, eps = 1e-8, c = Math.sqrt(1 - b2 ** this.t) / (1 - b1 ** this.t);
    const upd = (P, G, M, V) => {
      for (let i = 0; i < P.length; i++) {
        M[i] = b1 * M[i] + (1 - b1) * G[i]; V[i] = b2 * V[i] + (1 - b2) * G[i] * G[i];
        P[i] -= lr * c * M[i] / (Math.sqrt(V[i]) + eps);
      }
    };
    for (let l = 0; l < gW.length; l++) { upd(this.W[l], gW[l], this.mW[l], this.vW[l]); upd(this.B[l], gB[l], this.mB[l], this.vB[l]); }
  }
  params() { let n = 0; for (const W of this.W) n += W.length; for (const B of this.B) n += B.length; return n; }
  clone() { const m = new ML.MLP(this.sizes, 1); for (let l = 0; l < this.W.length; l++) { m.W[l].set(this.W[l]); m.B[l].set(this.B[l]); } return m; }
};

/* 一维平面流：x = z + s·tanh(w z + b)，s=0.5·tanh(S)、w=0.5·tanh(W)
   ⇒ |s·w| ≤ 0.25，f′ = 1 + s·w·sech² ≥ 0.75 > 0：单调性由参数化保证，logdet 永远合法。 */
ML.planarNll = function (t, P, z) {
  const S = P[0], W = P[1], b = P[2];
  const one = t.input(1), half = t.input(0.5);
  const s = t.scale(t.tanh(S), 0.5), w = t.scale(t.tanh(W), 0.5);
  const sh = t.tanh(t.add(t.mul(w, z), b));
  const x = t.add(z, t.mul(s, sh));
  const der = t.add(one, t.mul(t.mul(s, w), t.sub(one, t.mul(sh, sh))));
  return t.sub(t.add(t.scale(t.mul(x, x), 0.5), t.constHalfLog2pi), t.log(der));
};

/* 二维仿射耦合流：x1←x1·e^{s1(x2)}+t1(x2)，x2←x2·e^{s2(x1)}+t2(x1)，
   其中 s=1.2·tanh(·)、t=2·tanh(·)：有界 ⇒ logdet=ln|J| 有界，训练不会发散。 */
ML.couplingNll = function (t, P, z) {
  const lin = (a, b, x) => t.add(a, t.mul(b, x));
  const sc = n => t.scale(t.tanh(n), 1.2), tr = n => t.scale(t.tanh(n), 2);
  const s1 = sc(lin(P[0], P[1], z[1])), t1 = tr(lin(P[2], P[3], z[1]));
  const x1 = t.add(t1, t.mul(z[0], t.exp(s1)));
  const s2 = sc(lin(P[4], P[5], x1)), t2 = tr(lin(P[6], P[7], x1));
  const x2 = t.add(t2, t.mul(z[1], t.exp(s2)));
  const quad = t.add(t.mul(x1, x1), t.mul(x2, x2));
  return t.sub(t.add(t.scale(quad, 0.5), t.constLog2pi), t.add(s1, s2));
};

/* 通用磁带训练器：build(t, P, sample) 返回损失节点，一次反向拿到全部参数梯度 ---------- */
ML.Trainer = class {
  constructor(nParams, init, lr) {
    this.init = init(); this.lr = lr; this.t = 0;
    this.m = new Float64Array(nParams); this.v = new Float64Array(nParams);
  }
  step(samples, build) {
    /* 每个样本一张新磁带：磁带的 back 会清零全部梯度，且中间节点的残留梯度若不清
       会在下一次遍历时被重复传播 —— 所以批量平均只能靠外层累加。 */
    const G = new Float64Array(this.init.length);
    let total = 0;
    for (const smp of samples) {
      const t = new ML.Tape();
      const P = this.init.map(x => t.input(x));
      const loss = build(t, P, smp);
      t.back(loss);
      for (let i = 0; i < P.length; i++) G[i] += t.grad(P[i]);
      total += t.v[loss].v;
    }
    for (let i = 0; i < G.length; i++) G[i] /= samples.length;
    this.t++; const b1 = 0.9, b2 = 0.999, c = Math.sqrt(1 - b2 ** this.t) / (1 - b1 ** this.t);
    for (let i = 0; i < G.length; i++) {
      this.m[i] = b1 * this.m[i] + (1 - b1) * G[i]; this.v[i] = b2 * this.v[i] + (1 - b2) * G[i] * G[i];
      this.init[i] -= this.lr * c * this.m[i] / (Math.sqrt(this.v[i]) + 1e-8);
    }
    return total / samples.length;
  }
};

/* 数据与理论常数 */
ML.morse = (De, a, Re) => q => De * (1 - Math.exp(-a * (q - Re))) ** 2 - De;
ML.stdNormalEntropy = 0.5 * Math.log(2 * Math.PI * Math.E);      /* 1.4189385332046727 */
ML.gauss2dEntropy = (sx, sy) => 1 + Math.log(2 * Math.PI) + Math.log(sx * sy);
ML.lerp = (a, b, u) => a + (b - a) * u;
/* 磁带没有"常数节点"概念时，用这个把常量塞进去（无梯度） */
ML.Tape.prototype.konst = function (c) { this.v.push({ v: c, g: 0, p: [] }); return this.v.length - 1; };
/* 一维与 d 维标准正态的对数归一化常数不同：d=1 用 ½ln2π，d=2 用 ln2π。写错一个因子，
   NLL 会整体偏移 0.9189，看起来"在收敛"但永远追不上解析熵——所以两个都显式命名。 */
Object.defineProperty(ML.Tape.prototype, 'constLog2pi', { get() { return this.konst(Math.log(2 * Math.PI)); } });
Object.defineProperty(ML.Tape.prototype, 'constHalfLog2pi', { get() { return this.konst(0.5 * Math.log(2 * Math.PI)); } });

/* ---------- 页面装配（与量子站同一套控件契约） ---------- */
ML.boot = function () {
  const id = +document.body.dataset.chapter;
  const def = ML.chapters[id];
  if (!def) { document.getElementById('lessonBody').innerHTML = '<p>本章尚未注册。</p>'; return; }
  const $ = s => document.querySelector(s);
  $('#chapterEyebrow').textContent = def.eyebrow || ('第 ' + id + ' 章');
  $('#chapterTitle').textContent = def.title;
  $('#chapterIntro').textContent = def.intro;
  $('#demoTitle').textContent = def.demo;
  $('#labCaption').textContent = def.caption;
  $('#lessonBody').innerHTML = def.lesson;

  const ids = Object.keys(ML.chapters).map(Number).sort((a, b) => a - b);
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

document.addEventListener('DOMContentLoaded', ML.boot);
