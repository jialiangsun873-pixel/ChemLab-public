/* AIMD Lab 共享引擎：积分器 / 2D 等值线与矢量场绘图 / H₂⁺ 二中心 LCAO（解析能量与力）/ FFT 与 Jacobi 复用自量子站 */

const AM = { chapters: {} };
AM.pages = 28;                                     /* 章节壳的页数（第 0…27 章）＋主题页：导航条按它列全，老页面不必加载全部 chapters-*.js */

AM.register = function (id, def) { AM.chapters[id] = def; };

/* ---------- 复数 FFT（radix-2，原位） ---------- */
AM.fft = function (re, im, inverse) {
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
AM.Wave = class {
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
    AM.fft(re, im, false);
    for (let i = 0; i < n; i++) {
      const ang = -this.k2[i] * dt / (2 * m);
      const c = Math.cos(ang), s = Math.sin(ang);
      const tr = re[i] * c - im[i] * s; im[i] = re[i] * s + im[i] * c; re[i] = tr;
    }
    AM.fft(re, im, true);
    for (let i = 0; i < n; i++) { const tr = re[i] * vp[i] - im[i] * vq[i]; im[i] = re[i] * vq[i] + im[i] * vp[i]; re[i] = tr; }
  }
  stepImag(dtau, m = 1) {
    const n = this.n;
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.V[i] * dtau / 2); this.re[i] *= f; this.im[i] *= f; }
    AM.fft(this.re, this.im, false);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.k2[i] * dtau / (4 * m)); this.re[i] *= f; this.im[i] *= f; }
    AM.fft(this.re, this.im, true);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.V[i] * dtau / 2); this.re[i] *= f; this.im[i] *= f; }
    AM.fft(this.re, this.im, false);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.k2[i] * dtau / (4 * m)); this.re[i] *= f; this.im[i] *= f; }
    AM.fft(this.re, this.im, true);
    this.normalize();
  }
  kinetic(m = 1) {
    const re = this.re.slice(), im = this.im.slice();
    AM.fft(re, im, false);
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
AM.jacobi = function (A, n) {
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

/* ---------- 第 20 章的两件线性代数：SPD 分解与多项式复根 ----------
   证据要 ln det 与求逆（Cholesky 顺手都给），Padé 的极点＝分母多项式的复根。
   两个都是"别处也会再用到"的通用件，所以放在 AM 层而不是 RS 层。 */
AM.chol = function (A) {                     /* 对称正定 ⇒ {logdet, solve}；遇非正主元返回 null（不可行要说出来，不要 NaN 到底） */
  const n = A.length, L = A.map(() => new Float64Array(n));
  for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) {
    let s = A[i][j]; for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
    if (i === j) { if (!(s > 0)) return null; L[i][i] = Math.sqrt(s); } else L[i][j] = s / L[j][j];
  }
  let ld = 0; for (let i = 0; i < n; i++) ld += Math.log(L[i][i]);
  return { L: L, logdet: 2 * ld,
    solve: b => { const m = b.length, y = new Float64Array(m);
      for (let i = 0; i < m; i++) { let s = b[i]; for (let k = 0; k < i; k++) s -= L[i][k] * y[k]; y[i] = s / L[i][i]; }
      for (let i = m - 1; i >= 0; i--) { let s = y[i]; for (let k = i + 1; k < m; k++) s -= L[k][i] * y[k]; y[i] = s / L[i][i]; }
      return y; },
    /* 从 N(0, A⁻¹) 抽样要解的是 Lᵀ w＝z，不是 L w＝z：A＝LLᵀ ⇒ Cov(L⁻¹z)＝L⁻¹L⁻ᵀ ≠ A⁻¹。
       写反了不会报错、也不会给 NaN，只会给一个平方级偏小的方差（本站实测偏 69 倍），所以单列为一个方法。 */
    tsolve: b => { const m = b.length, x = new Float64Array(m);
      for (let i = m - 1; i >= 0; i--) { let s = b[i]; for (let k = i + 1; k < m; k++) s -= L[k][i] * x[k]; x[i] = s / L[i][i]; }
      return x; } };
};
AM.roots = function (c) {                    /* c[0]+c[1]z+… 的复根，Aberth–Durand–Kerner：度数 ≤ 6 时比伴随矩阵 QR 便宜两个量级 */
  let deg = c.length - 1; const mx = c.reduce((s, v) => Math.max(s, Math.abs(v)), 0);
  while (deg > 0 && Math.abs(c[deg]) < 1e-18 * mx) deg--;
  if (deg < 1) return [];
  const a = c.slice(0, deg + 1).map(v => v / c[deg]);
  const mul = (u, v) => ({ re: u.re * v.re - u.im * v.im, im: u.re * v.im + u.im * v.re });
  const pol = u => { let s = { re: a[deg], im: 0 };
    for (let k = deg - 1; k >= 0; k--) s = { re: s.re * u.re - s.im * u.im + a[k], im: s.re * u.im + s.im * u.re }; return s; };
  const z = []; for (let k = 0; k < deg; k++) { const t = 2 * Math.PI * (k + 0.5) / deg; z.push({ re: 0.5 * Math.cos(t), im: 0.5 * Math.sin(t) }); }
  for (let it = 0; it < 600; it++) { let mv = 0;
    for (let k = 0; k < deg; k++) {
      let d = { re: 1, im: 0 };
      for (let q = 0; q < deg; q++) if (q !== k) d = mul(d, { re: z[k].re - z[q].re, im: z[k].im - z[q].im });
      const f = pol(z[k]), dn = d.re * d.re + d.im * d.im, w = mul(f, { re: d.re / dn, im: -d.im / dn });
      z[k] = { re: z[k].re - w.re, im: z[k].im - w.im }; mv = Math.max(mv, Math.hypot(w.re, w.im)); }
    if (mv < 1e-14) break; }
  return z;
};

/* ---------- 颜色与坐标 ---------- */
AM.colors = { cyan: '#55d9ef', purple: '#ac93ff', green: '#79d7a3', amber: '#e0b25a', pink: '#f08fb0', red: '#ef7d7d', text: '#9eb0ce', axis: '#2b4777', bg: '#050c18' };
/* 连续色标：深蓝 → 青 → 绿 → 黄 → 橙（等值线图的填充色） */
AM.ramp = function (t) {
  const s = Math.max(0, Math.min(1, t));
  const stops = [[8, 18, 44], [30, 82, 130], [60, 180, 190], [120, 210, 140], [225, 190, 90], [240, 130, 80]];
  const u = s * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(u)), f = u - i;
  const a = stops[i], b = stops[i + 1];
  return 'rgb(' + Math.round(a[0] + (b[0] - a[0]) * f) + ',' + Math.round(a[1] + (b[1] - a[1]) * f) + ',' + Math.round(a[2] + (b[2] - a[2]) * f) + ')';
};

AM.frame = function (ctx, W, H, pad) {
  if (!pad.keep) ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = AM.colors.bg;
  if (pad.keep) ctx.fillRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b); else ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = AM.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
};

AM.plot = function (ctx, W, H, pad, series, opt = {}) {
  AM.frame(ctx, W, H, pad);
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  /* 规矩：pad 是**相对所传 W/H** 的边距。把绝对坐标写进 pad.r/pad.b、又只传半幅宽度 ⇒ iw/ih 为负：
     背景的 fillRect 画不出、曲线绕 pad.l 镜像压成一条，而整屏墨占比看着仍然正常。宁可印在图上，不许静默空白。 */
  if (iw <= 2 || ih <= 2) {
    ctx.save(); ctx.fillStyle = AM.colors.red; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.font = '11px ui-monospace, Consolas, monospace';
    ctx.fillText('面板边界写反：可画 ' + Math.round(iw) + '×' + Math.round(ih) + ' px', pad.l + 2, pad.t + 2); ctx.restore();
  }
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
  ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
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

AM.dots = function (ctx, X, Y, pts, color, r = 4) {
  ctx.fillStyle = color;
  for (const p of pts) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), r, 0, 7); ctx.fill(); }
};

/* ---------- 2D 标量场：填充等值线 + 可选矢量场 ----------
   field = { nx, ny, x0, x1, y0, y1, v: Float64Array(nx*ny) }  v[j*nx+i] 在 (x0+i*(x1-x0)/(nx-1), y0+j*...) */
AM.contour = function (ctx, W, H, pad, field, opt = {}) {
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
    ctx.fillStyle = AM.ramp((a - vmin) / (vmax - vmin));
    ctx.fillRect(pad.l + i * dxc - 0.5, H - pad.b - (j + 1) * dyc - 0.5, dxc + 1, dyc + 1);
  }
  ctx.strokeStyle = AM.colors.axis; ctx.lineWidth = 1;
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
    ctx.strokeStyle = opt.arrowColor || AM.colors.cyan; ctx.lineWidth = 1.2;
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
  if (opt.tag) { ctx.fillStyle = opt.tagColor || AM.colors.pink; ctx.textAlign = 'right'; ctx.fillText(opt.tag, W - pad.r - 6, pad.t + 4,iw*.56); }
  return { X, Y, vmin, vmax };
};
function yminLabel(v) { return Math.abs(v) >= 100 ? v.toFixed(0) : v.toFixed(2); }

/* ---------- 历史缓冲 ---------- */
AM.History = class {
  constructor(cap = 400) { this.cap = cap; this.data = []; }
  push(v) { this.data.push(v); if (this.data.length > this.cap) this.data.shift(); }
  series(label, color, row) {
    const x = this.data.map((_, i) => i);
    return { x, y: this.data.slice(), color, label, row, w: 1.6 };
  }
  clear() { this.data = []; }
};

/* ---------- 数值小工具 ---------- */
AM.erf = function (x) {
  const s = x < 0 ? -1 : 1; x = Math.abs(x);
  const t = 1 / (1 + 0.3275911 * x);
  const y = 1 - ((((1.061405429 * t - 1.453152027) * t + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return s * y;
};
/* erf(k·d)/d 及其导数，d→0 用级数 */
AM.gaussCoulomb = function (k, d) {
  if (Math.abs(d) < 1e-6) return 2 * k / Math.sqrt(Math.PI) * (1 - k * k * d * d / 3);
  return AM.erf(k * d) / d;
};
AM.dGaussCoulomb = function (k, d) {
  if (Math.abs(d) < 1e-6) return -4 * k ** 3 * d / (3 * Math.sqrt(Math.PI));
  return (2 * k / Math.sqrt(Math.PI) * Math.exp(-k * k * d * d) * d - AM.erf(k * d)) / (d * d);
};
AM.linspace = function (a, b, n) { const r = []; for (let i = 0; i < n; i++) r.push(a + (b - a) * i / (n - 1)); return r; };
AM.mean = a => a.reduce((s, v) => s + v, 0) / a.length;
AM.stdev = a => { const m = AM.mean(a); return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / Math.max(1, a.length - 1)); };
/* mulberry32：可复现伪随机数。u()∈[0,1)，n() 为标准正态（12 个均匀数之和，方差恰为 1）。
   注意不要用 "seed*大素数&掩码" 的 LCG：JS 浮点会丢掉低位，噪声方差直接错。 */
AM.rng = function (seed) {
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

/* ---------- H₂⁺ 二中心最小高斯基 LCAO：闭式能量 + 三套力 ----------
   质子 A 在 −R/2、B 在 +R/2（原子单位），单电子在两个归一化 1s 高斯
   φ_P(r)=(2α/π)^{3/4} e^{−α|r−R_P|²} 张成的空间里。所有矩阵元都是 R 的一维闭式函数，
   所以它能充当 AIMD 的 "on-the-fly 电子结构"：每步只查一次解析式，没有 SCF 迭代。
   记 k=√(2α)，g(d)=erf(kd)/d（库仑型积分核），gaussCoulomb/dGaussCoulomb 给出 g 与 g'。 */
AM.Dimer = class {
  constructor(alpha = 0.30) { this.a = alpha; this.k = Math.sqrt(2 * alpha); }
  /* 单电子哈密顿量元与重叠 */
  integrals(R) {
    const S = Math.exp(-this.a * R * R / 2);
    const k = this.k, self = 2 * k / Math.sqrt(Math.PI);
    const h = 1.5 * this.a - self - AM.gaussCoulomb(k, R);            /* 对角：动能 + 两个核的吸引 */
    const o = S * (1.5 * this.a - 0.5 * this.a * this.a * R * R)      /* 非对角动能 */
      - 2 * S * AM.gaussCoulomb(k, R / 2);                            /* 非对角核吸引（两核各一份） */
    return { S, h, o, self };
  }
  /* 总能量（含核排斥 1/R）、gerade/ungerade 与归一化组态系数 */
  at(R) {
    const { S, h, o } = this.integrals(R);
    const c = 1 / Math.sqrt(2 * (1 + S));
    return { S, h, o, Eg: (h + o) / (1 + S) + 1 / R, Eu: (h - o) / (1 - S) + 1 / R, c };
  }
  /* 原子极限：R→∞ 时同基组的 H 原子能量（用作势能曲线的零点对账） */
  atomLimit() { return 1.5 * this.a - 2 * Math.sqrt(2 * this.a / Math.PI); }
  /* 能量分解：电子动能、电子-核吸引、核-核排斥、总计 */
  split(R) {
    const a = this.a, k = this.k;
    const S = Math.exp(-a * R * R / 2);
    const T = (1.5 * a + S * (1.5 * a - 0.5 * a * a * R * R)) / (1 + S);
    const V = (-2 * k / Math.sqrt(Math.PI) - AM.gaussCoulomb(k, R) - 2 * S * AM.gaussCoulomb(k, R / 2)) / (1 + S);
    return { T, V, Vnn: 1 / R, E: T + V + 1 / R };
  }
  /* 力账之一：数值梯度 −dE/dR（中心差分，模型的"真值"） */
  fNum(R, step = 1e-5) { return -(this.at(R + step).Eg - this.at(R - step).Eg) / (2 * step); }
  /* 力账之二：解析全导数（隐式微分，含基组随核平移的贡献 = Hellmann-Feynman + Pulay） */
  fFull(R) {
    const a = this.a, k = this.k;
    const { S, h, o } = this.integrals(R);
    const dS = -a * R * S;
    const dh = -AM.dGaussCoulomb(k, R);
    const dT = dS * (1.5 * a - 0.5 * a * a * R * R) - S * a * a * R;
    const dO = -2 * (dS * AM.gaussCoulomb(k, R / 2) + S * 0.5 * AM.dGaussCoulomb(k, R / 2));
    const den = 1 + S;
    const dE = ((dh + dT + dO) * den - (h + o) * dS) / (den * den) - 1 / (R * R);
    return -dE;
  }
  /* 力账之三：纯 Hellmann–Feynman——只取算符对 R 的显式导数，冻结波函数与基组 */
  fHF(R) {
    const S = this.integrals(R).S, k = this.k;
    const prod = (i, j) => (i === j ? 1 : S);
    const center = i => (i === 0 ? -R / 2 : R / 2);
    /* ⟨μ|(r−C)_x/|r−C|³|ν⟩ = ∂/∂C_x [ prod·g(|P−C|) ] = prod·g'(ad)·(C−P)/ad */
    const field = (i, j, C) => {
      const P = (center(i) + center(j)) / 2, d = C - P, ad = Math.abs(d);
      if (ad < 1e-12) return 0;
      return prod(i, j) * AM.dGaussCoulomb(k, ad) * d / ad;
    };
    const c = this.at(R).c;
    let e = 0;
    for (let i = 0; i < 2; i++) for (let j = 0; j < 2; j++) {
      const W = 0.5 * (field(i, j, -R / 2) - field(i, j, R / 2)) - prod(i, j) / (R * R);
      e += c * W * c;
    }
    return -e;
  }
  /* 电子密度沿键轴剖面（1 个电子） */
  rhoAxis(R, xs) {
    const c = this.at(R).c, N = Math.pow(2 * this.a / Math.PI, 0.75), out = [];
    for (const x of xs) {
      const psi = c * N * (Math.exp(-this.a * (x + R / 2) ** 2) + Math.exp(-this.a * (x - R / 2) ** 2));
      out.push(psi * psi);
    }
    return out;
  }
  /* 由 E(R) 提取 Morse 常数：Re、De、谐振频率 ωe（核对 μ=918.076 半约化质量约定见章节） */
  morse(n = 900) {
    let Rmin = 1.4, Emin = Infinity;
    for (let i = 0; i < n; i++) {
      const R = 0.6 + 5.4 * i / (n - 1), E = this.at(R).Eg;
      if (E < Emin) { Emin = E; Rmin = R; }
    }
    const h = 2e-3;
    const d2 = (this.at(Rmin + h).Eg - 2 * Emin + this.at(Rmin - h).Eg) / (h * h);
    return { Re: Rmin, De: this.atomLimit() - Emin, we: Math.sqrt(Math.max(d2, 0)), Emin };
  }
};

/* ---------- 速度 Verlet 单自由度核 ---------- */
AM.vvStep = function (st, acc, dt, m) {
  const a = acc(st.x);
  st.v += 0.5 * dt * a / m;
  st.x += dt * st.v;
  const a2 = acc(st.x);
  st.v += 0.5 * dt * a2 / m;
  st.a = a2;
  return st;
};

/* ---------- QM/MM：闭式最小基 H₂⁺ 当 QM 区、点电荷当 MM 区 ----------
   QM 区就是上面 AM.Dimer 那套（两个 1s 高斯、一个电子、解析矩阵元），MM 区是一组点电荷。
   所有交叉项都有闭式：⟨μ|Σ_j q_j/|r−r_j||ν⟩ = −Σ_j q_j·prod·g(k,|P_μν−r_j|)（电子带 −1 所以带负号），
   于是"力学嵌入 / 冻结密度静电 / 自洽静电"三种记账能在同一个模型上逐个对表，
   连极化率都能拿二能级闭式 2μ²/ΔE 与有限场差分两条路互验。 */
AM.QMMM = class {
  constructor(alpha = 0.30) { this.a = alpha; this.k = Math.sqrt(2 * alpha); this.d = new AM.Dimer(alpha); }
  g(d) { return d < 1e-12 ? 2 * this.k / Math.sqrt(Math.PI) : AM.gaussCoulomb(this.k, d); }
  dg(d) { return d < 1e-9 ? 0 : AM.dGaussCoulomb(this.k, d); }
  static D3(u, v) { return Math.hypot(u[0] - v[0], u[1] - v[1], u[2] - v[2]); }
  centers(R) { return [[-R / 2, 0, 0], [R / 2, 0, 0]]; }
  /* MM 电荷对 AO 2×2 的贡献 [V00, V11, V01]（非对角的重叠因子 S 已含在内） */
  vmat(R, ch) {
    const P = this.centers(R), S = this.d.integrals(R).S, v = [0, 0, 0];
    for (const c of ch) {
      v[0] -= c.q * this.g(AM.QMMM.D3(P[0], c.p));
      v[1] -= c.q * this.g(AM.QMMM.D3(P[1], c.p));
      v[2] -= c.q * S * this.g(AM.QMMM.D3([0, 0, 0], c.p));
    }
    return v;
  }
  wNuc(R, ch) { const P = this.centers(R); return ch.reduce((e, c) => e + c.q * (1 / AM.QMMM.D3(P[0], c.p) + 1 / AM.QMMM.D3(P[1], c.p)), 0); }
  wMM(ch) { let e = 0; for (let i = 0; i < ch.length; i++) for (let j = i + 1; j < ch.length; j++) e += ch[i].q * ch[j].q / AM.QMMM.D3(ch[i].p, ch[j].p); return e; }
  /* 广义本征（重叠 [[1,S],[S,1]]）的小根与其系数（归一在重叠度量下） */
  gs(H0, H1, H2, s) {
    const A = 1 - s * s, B = -(H0 + H2 - 2 * s * H1), C = H0 * H2 - H1 * H1;
    const E = (-B - Math.sqrt(Math.max(0, B * B - 4 * A * C))) / (2 * A);
    const r = (E * s - H1) / (H0 - E || 1e-300), n = Math.sqrt(r * r + 1 + 2 * r * s);
    return { E, c: [r / n, 1 / n] };
  }
  /* mode: 'none' 孤立分子（完全忽略 MM）｜'mech' 力学嵌入（电荷只跟 QM 核作用）｜
           'frozen' 冻结密度静电｜'self' 自洽静电嵌入 */
  at(R, ch, mode) {
    const { S, h, o } = this.d.integrals(R);
    if (mode === 'none') { const g = this.gs(h, o, h, S); return { E: g.E + 1 / R, Eel: g.E, wN: 0, wM: 0, c: g.c, dip: 0, V: [0, 0, 0] }; }
    const V = mode === 'mech' ? [0, 0, 0] : this.vmat(R, ch);
    const free = this.gs(h, o, h, S), g = mode === 'frozen' ? free : this.gs(h + V[0], o + V[2], h + V[1], S);
    const P = this.centers(R);
    const el = mode === 'frozen'
      ? free.E + V[0] * free.c[0] ** 2 + V[1] * free.c[1] ** 2 + 2 * V[2] * free.c[0] * free.c[1]
      : g.E;
    const dip = -(g.c[0] * g.c[0] * P[0][0] + g.c[1] * g.c[1] * P[1][0]) + P[0][0] + P[1][0];
    const wN = this.wNuc(R, ch), wM = this.wMM(ch);
    return { E: el + wN + wM + 1 / R, Eel: el, wN, wM, c: g.c, dip, V, S, h, o };
  }
  /* ---- 共价键跨过边界：切键 / link 原子 / 电荷双计 ----
     cut：0 键完整（两个核都在 QM 区）｜1 把边界核交给 MM（QM 只剩一个基函数 ⇒ 共振项整份消失）｜
          2 link 原子（边界放一个 +1 核 + 一个 1s 进 QM，同时把 MM 侧那个电荷删掉）｜
          3 link 但忘记删 MM 电荷（双计：电子塌向那个多出来的 +1，总电荷凭空多一格）。
     cut=1 的电子项在静电嵌入下恰好等于完整档的对角元 h——因为"核"与"点电荷"在这个模型里对电子
     给的是同一个 g(d) 核，所以补回来的只是吸引，丢掉的偏偏是成键的那一份共振能。 */
  K1() { return 1.5 * this.a - this.g(0); }                        /* 孤立 H（一个 1s + 一个核）的电子能量 */
  resonance(R) { const { S, h, o } = this.d.integrals(R); return (o - h * S) / (1 + S); }   /* 切键丢掉的那一份（负值） */
  bond(R, ch, mode, cut) {
    const P = this.centers(R);
    if (cut === 0 || cut === 2) { const e = this.at(R, ch, mode); e.cut = 0; e.missing = 0; e.nn = 1 / R; return e; }
    const { S, h, o } = this.d.integrals(R), site = { q: 1, p: P[1] }, list = ch.concat([site]);
    let wM = 0; for (let i = 0; i < list.length; i++) for (let j = i + 1; j < list.length; j++) wM += list[i].q * list[j].q / AM.QMMM.D3(list[i].p, list[j].p);
    if (cut === 1) {                                              /* 1×1：没有共振、也没有极化（冻结 ≡ 自洽） */
      let wN = 0; for (const c of list) wN += c.q / AM.QMMM.D3(P[0], c.p);
      /* 溶剂场照样作用在幸存的那个基函数上；边界核那一份已经在 h 里（点电荷与核给电子的是同一个 g(d)） */
      const Vs = mode === 'mech' ? 0 : this.vmat(R, ch)[0];
      const el = (mode === 'mech' ? this.K1() : h) + Vs;          /* 力学嵌入连电子–边界核吸引都不给 */
      return { E: el + wN + wM, Eel: el, wN, wM, nn: 0, Vs, c: [1, 0], dip: 0, V: [0, 0, 0], S, h, o, cut: 1, missing: this.resonance(R) };
    }
    let wN = 0; for (const c of list) for (const p of P) { const d = AM.QMMM.D3(p, c.p); if (d > 1e-9) wN += c.q / d; }
    const V = mode === 'mech' ? [0, 0, 0] : this.vmat(R, list);
    const g = mode === 'frozen' ? this.gs(h, o, h, S) : this.gs(h + V[0], o + V[2], h + V[1], S);
    const el = mode === 'frozen' ? g.E + V[0] * g.c[0] ** 2 + V[1] * g.c[1] ** 2 + 2 * V[2] * g.c[0] * g.c[1] : g.E;
    const dip = -(g.c[0] * g.c[0] * P[0][0] + g.c[1] * g.c[1] * P[1][0]) + P[0][0] + P[1][0];
    return { E: el + wN + wM + 1 / R, Eel: el, wN, wM, nn: 1 / R, c: g.c, dip, V, S, h, o, cut: 3, missing: 0 };
  }
  /* 电子密度沿键轴剖面（把 MM 电荷的场算进去之后的轨道）；cIn 用来画切键/link 那一档 */
  rhoAxis(R, ch, xs, cIn) {
    const c = cIn || this.at(R, ch, 'self').c, N = Math.pow(2 * this.a / Math.PI, 0.75), P = this.centers(R);
    return xs.map(x => {
      const psi = c[0] * N * Math.exp(-this.a * (x - P[0][0]) ** 2) + c[1] * N * Math.exp(-this.a * (x - P[1][0]) ** 2);
      return psi * psi;
    });
  }
  /* 电荷 j 上的力（二维矢量，分子在 x–y 平面内）：三个来源分别是电子、QM 核、其它 MM 电荷。
     变分波函数让 Hellmann–Feynman 成立 ⇒ 冻结密度就够，隐式导数项恒为零。 */
  forceOn(R, ch, j, c) {
    const cc = ch[j], P = this.centers(R), S = this.d.integrals(R).S;
    const wg = [[P[0], 1, c[0] * c[0]], [P[1], 1, c[1] * c[1]], [[0, 0, 0], S, 2 * c[0] * c[1]]];
    const el = [0, 0], nuc = [0, 0], cross = [0, 0];
    for (const [Q, pr, w] of wg) {
      const d = AM.QMMM.D3(Q, cc.p); if (d < 1e-12) continue;
      el[0] += cc.q * w * pr * this.dg(d) * (cc.p[0] - Q[0]) / d;
      el[1] += cc.q * w * pr * this.dg(d) * (cc.p[1] - Q[1]) / d;
    }
    for (const Q of P) {
      const d = AM.QMMM.D3(Q, cc.p);
      nuc[0] += -cc.q * (Q[0] - cc.p[0]) / (d * d * d);
      nuc[1] += -cc.q * (Q[1] - cc.p[1]) / (d * d * d);
    }
    for (let i = 0; i < ch.length; i++) if (i !== j) {
      const d = AM.QMMM.D3(cc.p, ch[i].p);
      cross[0] += cc.q * ch[i].q * (cc.p[0] - ch[i].p[0]) / (d * d * d);
      cross[1] += cc.q * ch[i].q * (cc.p[1] - ch[i].p[1]) / (d * d * d);
    }
    const v = [el[0] + nuc[0] + cross[0], el[1] + nuc[1] + cross[1]];
    return { el, nuc, cross, vec: v, mag: Math.hypot(v[0], v[1]) };
  }
  /* 二能级极化率闭式 α = 2μ_gu²/ΔE，μ_gu = R/(2√(1−S²)) */
  polarizability(R) {
    const { S } = this.d.integrals(R), { Eg, Eu } = this.d.at(R), mu = R / (2 * Math.sqrt(1 - S * S));
    return { alpha: 2 * mu * mu / (Eu - Eg), mu, dE: Eu - Eg };
  }
};

/* ---------- 第 10 章：量子核（ring polymer 经典同构，ℏ=k_B=1） ----------
   虚时权重写成 e^{−W}：W = Σ_i [ a(x_i−x_{i+1})² + b·V(x_i) ]，a = μP/(2β)、b = β/P。
   谐振子那一侧 W 是纯二次型 ⇒ 一切静态量都是线性代数（协方差、本征值），不需要采样；
   双阱那一侧才用 Langevin 抽样同一个 W。两条通路必须给出同一个 ⟨x²⟩。 */
AM.RP = class {
  static a(P, beta, mu) { return mu * P / (2 * beta); }
  static b(P, beta) { return beta / P; }
  static lap(P, j) { return 4 * Math.sin(Math.PI * j / P) ** 2; }                  /* 环 Laplacian 本征值 */
  static modeW(P, beta, j) { return (2 * P / beta) * Math.sin(Math.PI * j / P); }   /* 珠环简正模频率 */
  static omegaP(P, beta, w) { return (2 * P / beta) * Math.asinh(beta * w / (2 * P)); }
  static varXHO(P, beta, mu, w) {                     /* <x^2> = 协方差对角元 = (1/P)Σ_j 1/λ_j */
    const a = AM.RP.a(P, beta, mu), c = AM.RP.b(P, beta) * mu * w * w;
    let s = 0; for (let j = 0; j < P; j++) s += 1 / (2 * a * AM.RP.lap(P, j) + c);
    return s / P;
  }
  static varXQuantum(beta, mu, w) { return 1 / (2 * mu * w * Math.tanh(beta * w / 2)); }
  static varXClassical(beta, mu, w) { return 1 / (beta * mu * w * w); }
  /* 谐振子的 ⟨Φ_spring⟩/珠子 = (a/β)Σ_{j≥1}lap_j/λ_j /P。
     注意它**不是** (P−1)/(2βP)： onsite 势能项也参与均分，只有动能那一条才是与势无关的恒等式。 */
  static springHO(P, beta, mu, w) {
    const a = AM.RP.a(P, beta, mu), c = AM.RP.b(P, beta) * mu * w * w; let s = 0;
    for (let j = 1; j < P; j++) s += a * AM.RP.lap(P, j) / (2 * a * AM.RP.lap(P, j) + c);
    return s / (beta * P);
  }
  static kappa(E, wB) {                                /* 抛物垒量子透射（垒顶为能量零点） */
    const z = 2 * Math.PI * E / wB;
    if (z > 50) return 1; if (z < -50) return Math.exp(z);
    return 1 / (1 + Math.exp(-z));
  }
  static parRate(beta, wB) { return (wB / 2) / Math.sin(beta * wB / 2); }           /* ∫e^-βE κ dE 的闭式 */
  static apparentEa(beta, wB) { return -1 / beta + (wB / 2) / Math.tan(beta * wB / 2); }
  static wkbS0(h, mu) { return (4 / 3) * Math.sqrt(2 * mu * h); }                   /* E=0 作用量闭式 */
  /* Numerov 打靶 + 节点计数：一维 Dirichlet 本征值，独立于任何珠子/路径积分机器。
     Sturm 摆动定理保证 nodes(E) 随 E 单调不降、且恰好在每个本征值处跳 1 ⇒ 对"nodes>n"二分就是 E_n。 */
  static shoot(V, mu, nmax = 2, opt = {}) {
    const X = opt.X || 6, N = opt.N || 1600, hh = 2 * X / (N - 1), h2 = hh * hh;
    const base = new Float64Array(N); let vmin = 1e30, vmax = -1e30;
    for (let i = 0; i < N; i++) { const v = V(-X + i * hh); base[i] = 2 * mu * v; if (v < vmin) vmin = v; if (v > vmax) vmax = v; }
    const k = 2 * mu;
    const nodes = E => {
      let ym = 0, yc = hh, cnt = 0; const ke = k * E;
      for (let i = 1; i < N - 1; i++) {
        const fi = base[i] - ke, f1 = base[i + 1] - ke, f0 = base[i - 1] - ke;
        const cp = 1 - h2 * f1 / 12, cm = 1 - h2 * f0 / 12;
        let yn = (2 * yc * (1 + 5 * h2 * fi / 12) - ym * cm) / cp;
        if (!isFinite(yn)) yn = yn > 0 ? 1e250 : -1e250;
        if (yc * yn < 0) cnt++;
        ym = yc; yc = yn;
        const m = Math.abs(yc); if (m > 1e150) { yc *= 1e-150; ym *= 1e-150; }
      }
      return cnt;
    };
    const lo0 = vmin - 1;
    let hi = lo0 + Math.max(1, vmax - vmin);
    while (nodes(hi) <= nmax) { hi = lo0 + 2 * (hi - lo0); if (hi - lo0 > 1e9) break; }
    const out = [];
    for (let n = 0; n <= nmax; n++) {
      let a = lo0, b = hi;
      for (let it = 0; it < 80; it++) { const m = 0.5 * (a + b); if (nodes(m) > n) b = m; else a = m; }
      out.push(0.5 * (a + b));
    }
    return out;
  }
  constructor(h, mu, kind = 'double') { this.h = h; this.mu = mu; this.kind = kind; }
  get wHO() { return Math.sqrt(8 * this.h / this.mu); }          /* 阱内曲率（谐振子自检用同一把尺） */
  get w() { return this.wHO; }
  get wB() { return Math.sqrt(4 * this.h / this.mu); }           /* 垒顶 |ω‡| */
  get Tc() { return this.wB / (2 * Math.PI); }
  V(x) { return this.kind === 'ho' ? 0.5 * this.mu * this.wHO * this.wHO * x * x : this.h * (x * x - 1) ** 2; }
  dV(x) { return this.kind === 'ho' ? this.mu * this.wHO * this.wHO * x : 4 * this.h * x * (x * x - 1); }
  d2V(x) { return this.kind === 'ho' ? this.mu * this.wHO * this.wHO : 4 * this.h * (3 * x * x - 1); }
  /* 垒顶珠环的 Hessian：λ_j = 2a·lap_j − b·4h ⇒ 不稳定模（j≥1）就是"能穿垒"的那几个 Matsubara 模 */
  topLambda(P, beta, j) { return 2 * AM.RP.a(P, beta, this.mu) * AM.RP.lap(P, j) - 4 * AM.RP.b(P, beta) * this.h; }
  topUnstable(P, beta) { const lst = []; for (let j = 1; j < P; j++) if (this.topLambda(P, beta, j) < 0) lst.push(j); return { n: lst.length, j: lst, lam1: this.topLambda(P, beta, 1) }; }
  /* 不稳模档数的有限-P 闭式：λ_j<0 ⇔ (2P/β)sin(πj/P)<ω‡ ⇔ j < (P/π)arcsin(βω‡/2P)，cos/sin 成对。
     P→∞ 时它给 2⌊βω‡/2π⌋；P 小到 βω‡/(2P)≥1 时全档都不稳（n=P−1）——这就是"珠子数必须超过 P_c=βω‡/2π 才装得下反弹子"。 */
  static unstableCount(P, beta, wB) {
    const s = beta * wB / (2 * P);
    if (s >= 1) return P - 1;
    return Math.min(P - 1, 2 * Math.floor((P / Math.PI) * Math.asin(s)));
  }
  TcFiniteP(P) { return this.wB / (2 * P * Math.sin(Math.PI / P)); }   /* λ_1 变号处；P→∞ 回到 ω‡/2π */
  wkbAction(E) {                                  /* S(E)=2∫_0^{x_i} √(2μ(V−E))dx，x_i 是垒侧转折点 */
    const r = Math.sqrt(Math.max(0, E) / this.h); if (r >= 1) return 0;
    const xi = Math.sqrt(1 - r), n = 2000, hstep = xi / n; let s = 0;
    for (let i = 0; i < n; i++) { const x = (i + 0.5) * hstep, v = this.V(x) - E; s += Math.sqrt(2 * this.mu * Math.max(0, v)); }
    return 2 * s * hstep;
  }
  levels(nmax = 2, opt) { return AM.RP.shoot(x => this.V(x), this.mu, nmax, opt); }
  /* ---- 珠环 Langevin（物理约定）：动力学跑在 Φ=W/β 上，热浴温度 1/β，珠子取物理质量 μ。
     两套约定只差一个 β：作用在 W 上就得用"零温标"噪声，作用在 Φ 上才有 ⟨½μv²⟩=1/(2β)。
     混用的症状是位置期望按 β 冷掉（这里曾经小了 800 倍）而动能照样对——所以两条均分都要测。 */
  init(P, x0 = 0) { this.P = P; this.x = new Float64Array(P).fill(x0); this.v = new Float64Array(P); return this; }
  /* 从协方差 C=A⁻¹（C_ik=(1/P)Σ_j cos(2πj(i−k)/P)/λ_j）精确抽样初值：
     质心模 λ_0 最小 ⇒ 它的弛豫时间是 γ/ω²≈10³ 量级，冷启动会让前几千帧系统偏低。 */
  initGaussian(P, beta, mu, w, x0, r) {
    this.P = P; this.beta = beta;
    const a = AM.RP.a(P, beta, mu), c = AM.RP.b(P, beta) * mu * w * w, lam = [];
    for (let j = 0; j < P; j++) lam.push(2 * a * AM.RP.lap(P, j) + c);
    const C = [];
    for (let i = 0; i < P; i++) { C.push(new Float64Array(P)); for (let k = 0; k < P; k++) { let s = 0; const d = i - k; for (let j = 0; j < P; j++) s += Math.cos(2 * Math.PI * j * d / P) / lam[j]; C[i][k] = s / P; } }
    const L = []; for (let i = 0; i < P; i++) L.push(new Float64Array(P));
    for (let i = 0; i < P; i++) for (let j = 0; j <= i; j++) {
      let s = C[i][j]; for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k];
      if (i === j) L[i][i] = Math.sqrt(Math.max(1e-300, s));
      else L[i][j] = s / L[j][j];
    }
    this.x = new Float64Array(P); this.v = new Float64Array(P);
    for (let i = 0; i < P; i++) { let s = 0; for (let j = 0; j <= i; j++) s += L[i][j] * r.n(); this.x[i] = x0 + s; this.v[i] = r.n() / Math.sqrt(beta * mu); }
    return this;
  }
  forces() {
    const P = this.P, beta = this.beta, a = AM.RP.a(P, beta, this.mu), b = AM.RP.b(P, beta), out = new Float64Array(P);
    for (let i = 0; i < P; i++) out[i] = (2 * a * (this.x[(i - 1 + P) % P] + this.x[(i + 1) % P] - 2 * this.x[i]) - b * this.dV(this.x[i])) / beta;
    return out;
  }
  dtMax(beta) { return beta / Math.sqrt(this.P); }              /* Φ 谱 Ω_max=2√(P)/β ⇒ Verlet 稳定域 */
  stepOnce(beta, dt, gam, r) {
    const P = this.P, M = this.mu; this.beta = beta;
    const f1 = this.forces();
    for (let i = 0; i < P; i++) this.v[i] += 0.5 * dt * f1[i] / M;
    for (let i = 0; i < P; i++) this.x[i] += dt * this.v[i];
    const f2 = this.forces();
    for (let i = 0; i < P; i++) this.v[i] += 0.5 * dt * f2[i] / M;
    const c = Math.exp(-gam * dt), s = Math.sqrt((1 - c * c) / (beta * M));
    for (let i = 0; i < P; i++) this.v[i] = c * this.v[i] + s * r.n();
    return this;
  }
  /* ---- 受约束最小化：把质心钉在 c 上对 W 做最速下降（BB 步长 + 回溯） ----
     均匀组态 x_i≡c 对任意 c 都是这个约束问题的驻点（弹簧项为零、势梯度是常数被投影掉），
     所以垒顶 c=0 的驻点天然就是"坍缩 instanton"，作用量恰为 βh —— 高温端逐位命中 Arrhenius。 */
  wOf(P, beta, x) { const a = AM.RP.a(P, beta, this.mu), b = AM.RP.b(P, beta); let w = 0; for (let i = 0; i < P; i++) { const d = x[i] - x[(i + 1) % P]; w += a * d * d + b * this.V(x[i]); } return w; }
  gOf(P, beta, x) { const P0 = P, a = AM.RP.a(P0, beta, this.mu), b = AM.RP.b(P0, beta), g = new Float64Array(P0); for (let i = 0; i < P0; i++) g[i] = 2 * a * (2 * x[i] - x[(i - 1 + P0) % P0] - x[(i + 1) % P0]) + b * this.dV(x[i]); return g; }
  quench(P, beta, c, x0, iters = 40000, tol = 1e-12) {
    const fix = c !== null, x = Float64Array.from(x0), rc = () => { if (!fix) return; let m = 0; for (let i = 0; i < P; i++) m += x[i]; m = m / P - c; for (let i = 0; i < P; i++) x[i] -= m; };
    rc();
    const curv = Math.max(1e-12, 4 * AM.RP.a(P, beta, this.mu) + AM.RP.b(P, beta) * 8 * this.h * 3);
    let alpha = 1.5 / curv, g = this.gOf(P, beta, x);
    if (fix) { let m = 0; for (let i = 0; i < P; i++) m += g[i]; m /= P; for (let i = 0; i < P; i++) g[i] -= m; }
    let W = this.wOf(P, beta, x), xn = new Float64Array(P), gn = new Float64Array(P), it = 0, gg = 1;
    for (it = 0; it < iters; it++) {
      gg = 0; for (let i = 0; i < P; i++) gg += g[i] * g[i]; gg = Math.sqrt(gg);
      if (gg < tol) break;
      let ok = false, Wn = W;
      for (let tr = 0; tr < 40; tr++) {
        for (let i = 0; i < P; i++) xn[i] = x[i] - alpha * g[i];
        rc();
        Wn = this.wOf(P, beta, xn);
        if (isFinite(Wn) && Wn <= W + 1e-16) { ok = true; break; }
        alpha *= 0.4;
      }
      if (!ok) break;
      const gnv = this.gOf(P, beta, xn); for (let i = 0; i < P; i++) gn[i] = gnv[i];
      if (fix) { let m = 0; for (let i = 0; i < P; i++) m += gn[i]; m /= P; for (let i = 0; i < P; i++) gn[i] -= m; }
      let ss = 0, sy = 0; for (let i = 0; i < P; i++) { const dx = xn[i] - x[i], dy = gn[i] - g[i]; ss += dx * dx; sy += dx * dy; }
      let aBB = sy > 0 ? ss / sy : alpha;
      aBB = Math.min(Math.max(aBB, alpha / 60), alpha * 60);
      x.set(xn); g.set(gn); W = Wn; alpha = aBB;
    }
    let amp = 0; const cbar = fix ? c : (() => { let m = 0; for (let i = 0; i < P; i++) m += x[i]; return m / P; })();
    for (let i = 0; i < P; i++) amp += (x[i] - cbar) ** 2;
    return { x, W, gnorm: gg, it, amp: Math.sqrt(amp / P) };
  }
  /* 垒顶坍缩组态与 instanton（沿 j=1 不稳定模加扰后受约束松弛） */
  topCollapsed(P, beta) { return { x: new Float64Array(P), W: this.wOf(P, beta, new Float64Array(P)) }; }
  instanton(P, beta, eps = 0.35, opts = {}) {
    const g0 = new Float64Array(P); for (let i = 0; i < P; i++) g0[i] = eps * Math.cos(2 * Math.PI * i / P);
    const r = this.quench(P, beta, 0, g0);
    const coll = this.topCollapsed(P, beta);
    return { s: r.W, amp: r.amp, gnorm: r.gnorm, it: r.it, x: r.x, unfurled: r.W < coll.W - 1e-10 && r.amp > 1e-4, sTop: coll.W };
  }
  /* 均匀组态失稳的临界半径：ω‡(c)²=(4h/μ)(1−3c²) 与 ω̃_1²=(2P sin(π/P)/β)² 相等 ⇒
     c*² = [1 − (μ/4h)(2P sin(π/P)/β)²]/3；无实数解（c*²≤0）⇒ 垒顶附近一律失稳。 */
  cStar(P, beta) { const q = (2 * P * Math.sin(Math.PI / P) / beta) ** 2 * this.mu / (4 * this.h), v = (1 - q) / 3; return v > 0 ? Math.sqrt(v) : null; }
  /* 质心平均力 F(c) = 约束在质心=c 下的最小 W（无 1/P 因子：与 −ln P(c)/β 只差一个平移常数）。
     均匀组态 x≡c 对这个约束问题是驻点，所以单初值永远看不到分叉——必须同时试
     均匀、cos 扰动、以及 tanh 的 kink–antikink 三个初值，取 W 最低者。 */
  pmfC(P, beta, c, opts = {}) {
    const mk = f => { const x = new Float64Array(P); for (let i = 0; i < P; i++) x[i] = c + f(2 * Math.PI * i / P); let m = 0; for (let i = 0; i < P; i++) m += x[i]; m = m / P - c; for (let i = 0; i < P; i++) x[i] -= m; return x; };
    const seeds = [mk(() => 0), mk(t => 0.35 * Math.cos(t)), mk(t => Math.tanh(4 * Math.sin(t)) * (1 - Math.abs(c)) + 0.15 * Math.cos(t))];
    let best = null;
    for (const x0 of seeds) { const r = this.quench(P, beta, c, x0, opts.iters || 40000); if (!best || r.W < best.W - 1e-13) best = r; }
    return { F: best.W, amp: best.amp, gnorm: best.gnorm, x: best.x, uniform: best.amp < 1e-6 };
  }
  /* 均匀解的线性稳定性：从 x≡c 加一个无穷小 cos 扰动出发松弛，回到原处=稳定。
     与 pmfC 的"全局最低"区分开——两者之间隔着共存区（展开支在失稳点之外仍是局部极小）。 */
  pmfStable(P, beta, c, eps = 1e-4) {
    const x0 = new Float64Array(P); for (let i = 0; i < P; i++) x0[i] = c + eps * Math.cos(2 * Math.PI * i / P);
    let m = 0; for (let i = 0; i < P; i++) m += x0[i]; m = m / P - c; for (let i = 0; i < P; i++) x0[i] -= m;
    const r = this.quench(P, beta, c, x0, 40000);
    return { stable: r.amp < 1e-3 * Math.max(1, Math.abs(c)), amp: r.amp, F: r.W, unifF: beta * this.V(c) };
  }
  /* 一阶失稳模在 instanton 处的增长率（平方频率），给平台高度的时间尺度用 */
  instGrowth(P, beta, x) {
    const a = AM.RP.a(P, beta, this.mu), b = AM.RP.b(P, beta), H = [];
    for (let i = 0; i < P; i++) { H.push(new Float64Array(P)); for (let j = 0; j < P; j++) H[i][j] = 0; }
    for (let i = 0; i < P; i++) {
      H[i][i] = 4 * a + b * this.d2V(x[i]);
      H[i][(i + 1) % P] -= 2 * a; H[i][(i - 1 + P) % P] -= 2 * a;
    }
    const e = AM.jacobi(H, P).values, smax = Math.max.apply(null, e.map(Math.abs)), rel = 1e-5 * smax;
    const neg = e.filter(v => v < -rel), zero = e.filter(v => Math.abs(v) <= rel);
    return { nNeg: neg.length, nZero: zero.length, smax, lowest: e.slice(0, 4), omega: Math.sqrt(Math.max(0, -e[0]) / (beta * this.mu)) };
  }
  stats(beta) {
    const P = this.P, a = AM.RP.a(P, beta, this.mu), M = this.mu; let xc = 0, vx = 0, ke = 0, sp = 0, pe = 0;
    for (let i = 0; i < P; i++) { xc += this.x[i]; vx += this.x[i] * this.x[i]; ke += 0.5 * M * this.v[i] ** 2; pe += this.V(this.x[i]); }
    for (let i = 0; i < P; i++) { const d = this.x[i] - this.x[(i + 1) % P]; sp += a * d * d; }
    return { centroid: xc / P, varX: vx / P, ke: ke / P, spring: sp / (P * beta), pot: pe / P };
  }
};

/* ---------- AM.MME：QM/MM 边界上的多体环境 + 恒温器 ----------
   QM 区还是那个闭式 H₂⁺（质心 X/Y 与键长 R 都可动），MM 区是 N 个点电荷排在半径 D 的环上、
   每个带 q_tot/N（所以总电荷与 N 无关，环的偶极矩 = q_tot × 环心 也与 N 无关）。
   对 3+2N 个广义坐标，力全部从同一个能量中心差分出来 ⇒ 作用–反作用与总动量守恒是免费的。
   环境必须被约束住，否则纯排斥会把粒子送进无穷远、能量账与积分器精度一起毁掉。这里的笼
   钉在"随分子质心平移"的格点上：笼只对相对坐标起作用，整体平移仍然是循环坐标 ⇒ 总动量照旧守恒。
   短程芯用有界软芯 eps·σ⁶/(d⁶+0.1σ⁶)（d=0 处 10·eps，力有最大值 22.64eps/σ，在 d=0.644σ 处——
   对 |F| 求驻点得 u⁶=1/14，u=d/σ；原来这两行注释写的是 5eps/σ，偏低 4.5 倍，由第 11 章的 harness 查出），因为真实的 vdW 芯
   一旦被写成 r⁻¹²，热速度下的正碰就会给出 1e8 a.u. 的力，一步把能量账炸掉。
   Langevin 用精确 OU 步（Bussi–Palenzuela–Parrinello 的 V 步）：v ← c·v + √((1−c²)kT/M)·ξ，
   c=exp(−γdt/M)。kT 是能量单位（=k_B·T，不是 1/β！传 0 ⇒ 纯摩擦无噪声，γ=0 ⇒ 微正则）。 */
AM.MME = class {
  constructor(opt = {}) {
    this.alpha = opt.alpha || 0.30; this.q = new AM.QMMM(this.alpha);
    this.mu = opt.mu || 918.076; this.MQ = opt.mq || 2000;
    this.eps = opt.eps === undefined ? 0.02 : opt.eps;
    this.sig = opt.sig || 2.0; this.D = opt.D || 4.0;
    this.kc = opt.kc === undefined ? 0.02 : opt.kc;
    this.qtot = opt.qtot === undefined ? 0.2 : opt.qtot;
  }
  ring(N) { const p = []; for (let i = 0; i < N; i++) { const t = 2 * Math.PI * i / N; p.push([this.D * Math.cos(t), this.D * Math.sin(t)]); } return p; }
  /* 有界软芯：d=0 处 10·eps；力峰值 22.6401eps/σ 在 d=0.6441σ（|F| 驻点 u⁶=1/14，u=d/σ。
     这里原先写 5eps/σ，是第 11 章 harness 推定义式时发现的，偏低 4.53 倍）
     对比 r⁻¹² 在 d=0.3 处给 1e13 a.u. */
  core(P, Q) {
    const dx = P[0] - Q[0], dy = P[1] - Q[1], s2 = this.sig * this.sig;
    const d2 = dx * dx + dy * dy, d6 = d2 * d2 * d2;
    return this.eps * s2 * s2 * s2 / (d6 + 0.1 * s2 * s2 * s2);
  }
  /* 能量分项（画堆叠条与对账用）：与 energy() 逐块同式，所以 bar 加起来必然等于总量。
     N=0（空环）是合法的：那是"把环境关掉"的参照态，用来量环境本身对键的扰动。 */
  parts(s) {
    const qi = this.qtot / Math.max(1, s.p.length), ch = s.p.map(q => ({ q: qi, p: [q[0] - s.X, q[1] - s.Y, 0] }));
    const A = [s.X - s.R / 2, s.Y], B = [s.X + s.R / 2, s.Y], N = s.p.length;
    let core = 0, cage = 0;
    for (let i = 0; i < N; i++) {
      core += this.core(s.p[i], A) + this.core(s.p[i], B);
      for (let j = i + 1; j < N; j++) core += this.core(s.p[i], s.p[j]);
      const th = 2 * Math.PI * i / N;
      cage += 0.5 * this.kc * ((s.p[i][0] - s.X - this.D * Math.cos(th)) ** 2 + (s.p[i][1] - s.Y - this.D * Math.sin(th)) ** 2);
    }
    const qm = this.q.at(s.R, ch, 'self');
    return { E: qm.E, Eel: qm.Eel, wN: qm.wN, wM: qm.wM, nn: 1 / s.R, core, cage };
  }
  /* 总能量：QM 自洽能（MM 电荷在场）+ 芯–核、芯–芯排斥 + 相对笼。所有坐标走同一函数 ⇒ 力同源。
     笼的格点跟着分子质心平移 ⇒ 整体平移仍是循环坐标，总动量守恒不被外部势破坏。 */
  energy(s) { const p = this.parts(s); return p.E + p.core + p.cage; }
  /* 力 = −∂E/∂q，差分步长按各坐标的尺度归一（平移坐标会跑到上百 a₀） */
  forces(s) {
    const one = (get, set) => { const o = get(), h = 1e-6 * Math.max(1, Math.abs(o)); set(o + h); const a = this.energy(s); set(o - h); const b = this.energy(s); set(o); return -(a - b) / (2 * h); };
    const f = { p: s.p.map(() => [0, 0]) };
    f.X = one(() => s.X, v => s.X = v); f.Y = one(() => s.Y, v => s.Y = v); f.R = one(() => s.R, v => s.R = v);
    for (let i = 0; i < s.p.length; i++) {
      f.p[i][0] = one(() => s.p[i][0], v => s.p[i][0] = v);
      f.p[i][1] = one(() => s.p[i][1], v => s.p[i][1] = v);
    }
    return f;
  }
  /* 3+2N 个坐标上的力是否逐对闭合：整体平移是循环坐标 ⇒ ΣF_x=ΣF_y=0（只剩差分残差），
     而 ∂E/∂R 不是循环方向，f.R 没有闭合要求——只报残差不报假零。 */
  closures(s) {
    const f = this.forces(s), N = s.p.length;
    let sx = f.X, sy = f.Y;
    for (let i = 0; i < N; i++) { sx += f.p[i][0]; sy += f.p[i][1]; }
    return { fx: sx, fy: sy, ncoord: 3 + 2 * N };
  }
  kinQ(v) { return 0.5 * (4 * this.mu * (v.X * v.X + v.Y * v.Y) + this.mu * v.R * v.R); }
  kinM(v) { let k = 0; for (const p of v.p) k += p[0] * p[0] + p[1] * p[1]; return 0.5 * this.MQ * k; }
  /* 一步：速度 Verlet + 可选的精确 OU（scope：'mm' 只恒温环境、'all' 全体）。kT 是能量单位（k_B·T）。
     返回热浴做的功 W（= OU 前后动能之差），于是 ΔE−W 只剩积分器误差——恒温器下"能量不守恒"是记账没记全。
     kT=0 且 γ>0 ⇒ 纯摩擦无噪声（能量单调下降）；γ=0 ⇒ 微正则。 */
  step(s, v, dt, kT, gam, scope, rng) {
    const mq = 4 * this.mu, mm = this.mu, N = s.p.length;
    let f = this.forces(s);
    v.X += 0.5 * dt * f.X / mq; v.Y += 0.5 * dt * f.Y / mq; v.R += 0.5 * dt * f.R / mm;
    for (let i = 0; i < N; i++) { v.p[i][0] += 0.5 * dt * f.p[i][0] / this.MQ; v.p[i][1] += 0.5 * dt * f.p[i][1] / this.MQ; }
    s.X += dt * v.X; s.Y += dt * v.Y; s.R += dt * v.R;
    for (let i = 0; i < N; i++) { s.p[i][0] += dt * v.p[i][0]; s.p[i][1] += dt * v.p[i][1]; }
    f = this.forces(s);
    v.X += 0.5 * dt * f.X / mq; v.Y += 0.5 * dt * f.Y / mq; v.R += 0.5 * dt * f.R / mm;
    for (let i = 0; i < N; i++) { v.p[i][0] += 0.5 * dt * f.p[i][0] / this.MQ; v.p[i][1] += 0.5 * dt * f.p[i][1] / this.MQ; }
    if (gam <= 0) return 0;
    const g = () => { const u = Math.max(1e-12, rng()), w = rng(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * w); };
    let W = 0;
    if (scope === 'mm' || scope === 'all') {
      const c = Math.exp(-gam * dt / this.MQ), s2 = Math.sqrt((1 - c * c) * kT / this.MQ), k0 = this.kinM(v);
      for (let i = 0; i < N; i++) { v.p[i][0] = c * v.p[i][0] + s2 * g(); v.p[i][1] = c * v.p[i][1] + s2 * g(); }
      W += this.kinM(v) - k0;
    }
    if (scope === 'all') {
      const c1 = Math.exp(-gam * dt / mq), s1 = Math.sqrt((1 - c1 * c1) * kT / mq), c2 = Math.exp(-gam * dt / mm), s2b = Math.sqrt((1 - c2 * c2) * kT / mm), k0 = this.kinQ(v);
      v.X = c1 * v.X + s1 * g(); v.Y = c1 * v.Y + s1 * g(); v.R = c2 * v.R + s2b * g();
      W += this.kinQ(v) - k0;
    }
    return W;
  }
};

/* ---------- AM.PB：一般 s 高斯基组 + 一个电子 + 点电荷环境 + 排除表 ----------
   第 9 章把 QM 区写死成"两个相同的 1s、两个 +1 核"；这里放开：轨道可以有不同指数、摆在任意中心、
   可以不带核（Z=0 ⇒ ghost 虚函数）。于是"补一根跨边界的键"的三种做法第一次能在同一个闭式模型里互比：
   link 原子（一颗 1s + 一份 +1 核）、指在键外的杂化对（两颗 s 摆成 σ 对、核电荷换成有效值）、
   以及纯 ghost（只补基不补核，用来看 BSSE）。一个电子 ⇒ 没有电子–电子排斥，所有积分仍是 erf 族闭式：
     重叠  S_ij = (2√(αβ)/(α+β))^{3/2} e^{−μR²}      （μ=αβ/(α+β)）
     动能  T_ij = S_ij(3μ − 2μ²R²)
     吸引  V_ij(C,Z) = −Z·S_ij·erf(√(α+β)·|P−C|)/|P−C|   （P 是乘积高斯中心，d→0 的极限 2√p/√π）
   退回 α=β=0.30、两中心 Z=1 时必须与 AM.Dimer / AM.QMMM 逐位相同 —— 那是这条泛化的硬锚。 */
AM.PB = class {
  static d2(A, B) { let s = 0; for (let i = 0; i < 3; i++) s += (A[i] - B[i]) ** 2; return s; }
  static d3(A, B) { return Math.sqrt(AM.PB.d2(A, B)); }
  static g(p, d) { const k = Math.sqrt(p); return d < 1e-12 ? 2 * k / Math.sqrt(Math.PI) : AM.erf(k * d) / d; }
  static prod(i, j) { const p = i.a + j.a; return { p, m: i.a * j.a / p, P: [(i.A[0] * i.a + j.A[0] * j.a) / p, (i.A[1] * i.a + j.A[1] * j.a) / p, (i.A[2] * i.a + j.A[2] * j.a) / p] }; }
  static ov(i, j) { const R2 = AM.PB.d2(i.A, j.A), p = i.a + j.a; return Math.pow(2 * Math.sqrt(i.a * j.a) / p, 1.5) * Math.exp(-i.a * j.a / p * R2); }
  static kin(i, j) { const q = AM.PB.prod(i, j); return AM.PB.ov(i, j) * (3 * q.m - 2 * q.m * q.m * AM.PB.d2(i.A, j.A)); }
  /* 与一处点电荷 Z 的电子吸引（Z<0 就是 MM 点电荷：同一式子，符号自己带） */
  static velec(i, j, C, Z) { const q = AM.PB.prod(i, j); return -Z * AM.PB.ov(i, j) * AM.PB.g(q.p, AM.PB.d3(q.P, C)); }
  /* ---------- p 型轨道 ----------
     定义 |p_n(A,α)⟩ ∝ Σ_k n_k ∂/∂A_k |s(A,α)⟩（n 是该 p 轨道的轴向，'x'/'y'/'z' 或三维向量）。
     因为动能与核吸引算符都不含中心坐标，一切 s/p 矩阵元都等于"对 s–s 闭式做中心求导"：
       ∂_A(n)S = −2μ(x·n)S   ∂_B(m)S = +2μ(x·m)S   ∂_A(n)∂_B(m)S = [2μ(n·m) − 4μ²(x·n)(x·m)]S
       ∂_A(n)q = −4μ²(x·n)   ∂_B(m)q = +4μ²(x·m)   ∂_A∂_B q = +4μ²(n·m)     （q=3μ−2μ²R²）
     势项多一层：P 也随中心动，∂_A(n)P=(α_i/p)n、∂_B(m)P=(α_j/p)m，再对 f(d)=erf(√p d)/d 求链式导。
     这套代数的正确性由三条独立检查兜住：① s–s 分支直接调 ov/kin/velec（与第 9/12 章逐位一致）；
     ② 解析导数 vs 对闭式做中心差分；③ 把中心与轴向一起刚性旋转后能量必须不变（σ/π 块随之解耦）。 */
  static nd(t) { return t === 'x' ? [1, 0, 0] : t === 'y' ? [0, 1, 0] : t === 'z' ? [0, 0, 1] : (t && t.length === 3 ? t : null); }
  static s0(i, j) {
    const ai = i.a, aj = j.a, p = ai + aj, m = ai * aj / p;
    const x = [i.A[0] - j.A[0], i.A[1] - j.A[1], i.A[2] - j.A[2]];
    return { p, m, ai, aj, x, S: AM.PB.ov(i, j), q: 3 * m - 2 * m * m * AM.PB.d2(i.A, j.A) };
  }
  static ovx(i, j) {
    const b = AM.PB.s0(i, j), na = AM.PB.nd(i.t), nb = AM.PB.nd(j.t);
    const x = b.x, dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    if (!na && !nb) return b.S;
    if (na && !nb) return -2 * b.m * dot(x, na) * b.S;
    if (!na && nb) return 2 * b.m * dot(x, nb) * b.S;
    return (2 * b.m * dot(na, nb) - 4 * b.m * b.m * dot(x, na) * dot(x, nb)) * b.S;
  }
  static kinx(i, j) {
    const b = AM.PB.s0(i, j), na = AM.PB.nd(i.t), nb = AM.PB.nd(j.t);
    const x = b.x, dot = (u, v) => u[0] * v[0] + u[1] * v[1] + u[2] * v[2], m = b.m, S = b.S, q = b.q;
    if (!na && !nb) return S * q;
    if (na && !nb) return (-2 * m * dot(x, na) * S) * q + S * (-4 * m * m * dot(x, na));
    if (!na && nb) return (2 * m * dot(x, nb) * S) * q + S * (4 * m * m * dot(x, nb));
    return (2 * m * dot(na, nb) - 4 * m * m * dot(x, na) * dot(x, nb)) * S * q
      - 2 * m * dot(x, na) * S * (4 * m * m * dot(x, nb))
      + 2 * m * dot(x, nb) * S * (-4 * m * m * dot(x, na))
      + 4 * m * m * dot(na, nb) * S;
  }
  /* f(d)=erf(kd)/d 对 P 的梯度与 Hessian，写成 u=P−C 的函数：
       ∂f/∂u_k = G·u_k ，  ∂²f/∂u_k∂u_l = H2·u_k u_l + H0·δ_kl
     小 kd 走 t=d² 的多项式级数：直接式里有 f′/d³ 与 f″/d² 的相互抵消（本站第一版就死在这里——
     p 轨道落在核上时能量炸到 10¹³ Ha）。级数与直接式在 kd=0.1 处交接，两侧都是 O(10⁻⁸) 以上精度。 */
  static fGS(p, u) {
    const k = Math.sqrt(p), d2 = u[0] * u[0] + u[1] * u[1] + u[2] * u[2], w = k * Math.sqrt(d2), c = 2 * k / Math.sqrt(Math.PI);
    let f, G, H0, H2;
    if (w < 0.1) {
      const a = k * k / 3, b = k ** 4 / 10, e = k ** 6 / 42, t = d2;
      const gp = c * (-a + 2 * b * t - 3 * e * t * t), gpp = c * (2 * b - 6 * e * t);
      f = c * (1 - a * t + b * t * t - e * t * t * t); G = H0 = 2 * gp; H2 = 4 * gpp;
    } else {
      const d = Math.sqrt(d2), E = AM.erf(k * d), Gc = 2 * k / Math.sqrt(Math.PI) * Math.exp(-w * w);
      const f1 = Gc / d - E / (d * d), f2 = -2 * p * Gc - 2 * Gc / (d * d) + 2 * E / (d * d * d);
      f = E / d; G = H0 = f1 / d; H2 = f2 / (d * d) - f1 / (d * d * d);
    }
    const dt = (r, s) => r[0] * s[0] + r[1] * s[1] + r[2] * s[2];
    return { f, G, H: (n, m) => H2 * dt(u, n) * dt(u, m) + H0 * dt(n, m) };
  }
  static velex(i, j, C, Z) {
    if (!i.t && !j.t) return AM.PB.velec(i, j, C, Z);            // s–s：走第 9/12 章那条闭式，一分不动
    const b = AM.PB.s0(i, j), na = AM.PB.nd(i.t), nb = AM.PB.nd(j.t), m = b.m, S = b.S;
    const dot = (r, s) => r[0] * s[0] + r[1] * s[1] + r[2] * s[2];
    const P = AM.PB.prod(i, j).P, u = [P[0] - C[0], P[1] - C[1], P[2] - C[2]];
    const F = AM.PB.fGS(b.p, u), wa = b.ai / b.p, wb = b.aj / b.p, x = b.x;
    const dA = (v) => -2 * m * dot(x, v) * S, dB = (v) => 2 * m * dot(x, v) * S;
    const dAB = (r, s) => (2 * m * dot(r, s) - 4 * m * m * dot(x, r) * dot(x, s)) * S;
    let v;
    if (na && !nb) v = dA(na) * F.f + S * wa * F.G * dot(u, na);
    else if (!na && nb) v = dB(nb) * F.f + S * wb * F.G * dot(u, nb);
    else v = dAB(na, nb) * F.f + dA(na) * wb * F.G * dot(u, nb) + dB(nb) * wa * F.G * dot(u, na) + S * wa * wb * F.H(na, nb);
    return -Z * v;
  }
  /* 对称广义本征的最小根：Löwdin 正交化 S^{-1/2} H S^{-1/2} 再 Jacobi（n≤4，代价无所谓） */
  static solve(H, Sop) {
    const n = H.length, s = AM.jacobi(Sop, n), X = [];
    for (let i = 0; i < n; i++) X.push(new Array(n).fill(0));
    for (let k = 0; k < n; k++) {
      const w = s.vectors[k], f = 1 / Math.sqrt(s.values[k]);
      for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) X[i][j] += f * w[i] * w[j];
    }
    const A = []; for (let i = 0; i < n; i++) { A.push(new Array(n).fill(0)); for (let j = 0; j < n; j++) { let t = 0; for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) t += X[i][k] * H[k][l] * X[l][j]; A[i][j] = t; } }
    const e = AM.jacobi(A, n), d = e.vectors[0], c = new Array(n).fill(0);
    for (let i = 0; i < n; i++) for (let k = 0; k < n; k++) c[i] += X[i][k] * d[k];
    return { E: e.values[0], c, smin: s.values[0] };     /* smin=λ_min(S)：两个函数摆在同一点上时它是 0 ⇒ 线性相关，能量随之变 NaN */
  }
  /* sys = {bas:[{A,a,Z}], mm:[{q,p,dead,excl:[核下标]}], noEl:false}
     dead ⇒ 这份电荷已经被伪键取代，整条账里都不该再出现（第 9 章"忘删电荷"那一档就是不设 dead）。
     excl ⇒ 排除表：这些"QM 核–该电荷"的核对核项不算（1-2/1-3 的老问题）；电子项默认仍算，
     除非整条电荷 dead。力与能量都从这一个函数出 ⇒ 少记一项就是两个区各记一半。 */
  static energy(sys) {
    const B = sys.bas, n = B.length, M = sys.mm || [];
    const H = [], Sop = [];
    for (let i = 0; i < n; i++) { H.push(new Array(n).fill(0)); Sop.push(new Array(n).fill(0)); }
    let rep = 0, pol = 0, qmm = 0;
    for (let i = 0; i < n; i++) for (let j = i; j < n; j++) {
      Sop[i][j] = Sop[j][i] = AM.PB.ovx(B[i], B[j]);
      let h = AM.PB.kinx(B[i], B[j]);
      for (let k = 0; k < n; k++) if (B[k].Z) h += AM.PB.velex(B[i], B[j], B[k].A, B[k].Z);
      if (sys.noEl !== true) for (const c of M) if (!c.dead) h += AM.PB.velex(B[i], B[j], c.p, c.q);
      H[i][j] = H[j][i] = h;
    }
    /* p 函数是"对中心求导"造出来的，模长不是 1 ⇒ 按 1/√S_ii 做一次全等变换（广义本征值不变，Mulliken 才正常） */
    for (let i = 0; i < n; i++) {
      const f = 1 / Math.sqrt(Sop[i][i]);
      for (let j = 0; j < n; j++) { Sop[i][j] *= f; Sop[j][i] *= f; H[i][j] *= f; H[j][i] *= f; }
    }
    for (let i = 0; i < n; i++) for (let k = i + 1; k < n; k++) if (B[i].Z && B[k].Z) rep += B[i].Z * B[k].Z / AM.PB.d3(B[i].A, B[k].A);
    for (let i = 0; i < n; i++) {
      if (!B[i].Z) continue;
      for (const c of M) {
        if (c.dead || (c.excl || []).indexOf(i) >= 0) continue;
        const dd = AM.PB.d3(B[i].A, c.p);
        if (dd < 1e-9) continue;                                   /* 自己不算自己：link 与它取代的那份电荷同址时才不会炸 */
        pol += B[i].Z * c.q / dd;
      }
    }
    for (let a = 0; a < M.length; a++) for (let b = a + 1; b < M.length; b++) {
      if (M[a].dead || M[b].dead) continue;
      const dd = AM.PB.d3(M[a].p, M[b].p);
      if (dd < 1e-9) continue;
      qmm += M[a].q * M[b].q / dd;
    }
    const g = AM.PB.solve(H, Sop);
    let pop = 0; for (let j = 0; j < n; j++) pop += g.c[0] * g.c[j] * Sop[0][j];      /* 0 号基函数的 Mulliken 布居 */
    const E = g.E + rep + pol + qmm;
    return { E, el: g.E, c: g.c, pop, rep, pol, qmm, n, smin: g.smin, H, Sop };
  }
  /* 刚性变换整张体系（检验旋转/平移不变性用）：中心跟着转，**p 轨道的轴向也必须跟着转**——
     只转中心不转轴向就等于"把分子转了但基函数留在实验室系"，那正是第 12 章那条病的方向版。 */
  static move(sys, rot, t) {
    const mul = (M, v) => [M[0][0] * v[0] + M[0][1] * v[1] + M[0][2] * v[2], M[1][0] * v[0] + M[1][1] * v[1] + M[1][2] * v[2], M[2][0] * v[0] + M[2][1] * v[1] + M[2][2] * v[2]];
    const ap = (A) => { const v = rot ? mul(rot, A) : A.slice(); return [v[0] + t[0], v[1] + t[1], v[2] + t[2]]; };
    const fp = (f) => {
      const n = AM.PB.nd(f.t);
      if (!n) return { A: ap(f.A), a: f.a, Z: f.Z };
      const m = rot ? mul(rot, n) : n;
      return { A: ap(f.A), a: f.a, Z: f.Z, t: m };
    };
    return { bas: sys.bas.map(fp), mm: (sys.mm || []).map(c => ({ q: c.q, p: ap(c.p), dead: c.dead, excl: c.excl })), noEl: sys.noEl };
  }
  static rotZ(th) { const c = Math.cos(th), s = Math.sin(th); return [[c, -s, 0], [s, c, 0], [0, 0, 1]]; }
  static rotY(th) { const c = Math.cos(th), s = Math.sin(th); return [[c, 0, s], [0, 1, 0], [-s, 0, c]]; }
  static mulM(A, B) { const R = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]; for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) { let t = 0; for (let k = 0; k < 3; k++) t += A[i][k] * B[k][j]; R[i][j] = t; } return R; }
};

/* ---------- AM.PH：一维周期盒（声子谱、热回波、Green–Kubo、缺陷局域模与振动能弛豫） ----------
   第 11 章的环境是一个有限环：它给静态偏移与多极，但没有频谱、热容有限、谈不上热流自相关。
   这里把环境换成 N 个原子、周期性边界的一维链，位移标量 u_i、晶格常数 a=1：
     V = Σ_i [ ½k_i(u_{i+1}−u_i)² + ¼g(u_{i+1}−u_i)⁴ ] + Σ_i ½ε·u_i²
   非谐项作用在"键的伸缩"上而不是格点的绝对位移上：这样链仍然平移不变 ⇒ 动量守恒，
   而 ε（基座）是唯一故意破坏平移不变的开关——它正是"动量不守恒"那一档。
   k_i 默认全是 K，只有 i=0 那根（"键"）可以是 K′——第 11–13 章那个 QM 键在这里被换成一根更硬的
   弹簧：本章要的是谱与弛豫，不是嵌入的静电，这一点在页面上明写。
   三条闭式是全部实验的尺子（等质量、ε=0、小振幅时严格成立）：
     色散  ω(k) = √(4(K/m)sin²(ka/2) + ε/m)   ⇒ 带顶 ω_max = 2√(K/m)、声速 c = a√(K/m)、
           群速 v_g = dω/dk = a(K/m)·sin(ka)/ω（本页取 a=1 ⇒ vg = (K/m)sin k/ω）
     态密  g(ω) ∝ 1/√(1−(ω/ω_max)²)（一维 van Hove 奇点在带顶，可积但发散）
     回声  环上波包绕一圈回来 ⇒ t_echo = N·a/v_g（有限尺寸的第一条自检）
   输运的定性形状由"可不可积"说了算，不只是动量：谐振链（ε、无序都算谐振）里总键流 S=ΣJ 是严格
   运动常数 ⇒ ⟨S(0)S(t)⟩ 不退 ⇒ κ∝t 弹道，开基座也不救；非谐 φ⁴ 若仍守恒动量，S 只慢慢漂；
   要看到 κ 躺平，必须"非谐 + 把动量打断（ε 或无序）"两件事同时发生。
   单缺陷在带外长出一支局域模，两个旋钮给同一条闭式：硬键 e^κ=2K′/K−1、轻杂质 e^κ=2m/M−1，
   两者都是 ω²=(2K/m)(1+cosh κ)、包络每格乘 −e^{−κ} ⇒ 局域长 1/κ。这条把"对角化得到的本征频"、
   "本征向量的包络衰减"与"MD 实测周期"三方对上。 */
AM.PH = class {
  constructor(o) {
    o = o || {};
    this.N = Math.max(8, Math.round(o.N || 64)); this.K = o.K === undefined ? 0.02 : o.K;
    this.m = o.m === undefined ? 2000 : o.m; this.g = o.g || 0; this.eps = o.eps || 0;
    this.Kp = o.Kp || 0;                                      /* >0：0 号键换成 Kp（"更硬的键"），其余 K */
    this.m0 = o.m0 || 0;                                      /* >0：0 号原子换成 m0（轻杂质 = X–H 伸缩的高频局域模） */
    this.dis = o.dis || 0;                                    /* 质量无序的相对幅度（同 seed ⇒ 同盒） */
    const r = AM.rng(o.seed === undefined ? 20260925 : o.seed);
    this.mm = new Float64Array(this.N);
    for (let i = 0; i < this.N; i++) this.mm[i] = this.m * (1 + this.dis * (2 * r.u() - 1));
    if (this.m0 > 0) this.mm[0] = this.m0;
    this.u = new Float64Array(this.N); this.p = new Float64Array(this.N); this.f = new Float64Array(this.N);
    this.u0 = new Float64Array(this.N); this.p0 = new Float64Array(this.N);
  }
  kb(i) { return (this.Kp > 0 && i === 0) ? this.Kp : this.K; }
  /* 轻杂质的带外局域模（把 0 号原子换成 M）：两侧包络 u_{±n}∝(−e^{−κ})ⁿ 与格点方程联立给出
       cosh κ + 1 = (m/M)(1 + e^{−κ})   ——   记 x=e^κ，两边乘 2x 得 (x+1)²=2μ(x+1) ⇒ x=2μ−1
     所以这条超越方程其实塌成一个线性解：κ = ln(2m/M − 1)，ω² = (2K/m)(1+cosh κ)。
     与"硬键 K′"那一档 e^κ = 2K′/K − 1 是同一个式子，只是把刚度比换成质量比 —— 两个旋钮、一条闭式。
     μ=m/M≤1（换成更重的原子）时无解 ⇒ 只有带内共振：一维声学带从 0 起，没有地方可藏。
     M→0 时 ω→√(2K/M)，就是"轻原子在两个重原子之间弹"的直觉。 */
  static impurity(K, m, M) {
    const mu = m / M; if (!(mu > 1)) return null;
    const k = Math.log(2 * mu - 1);
    return { kappa: k, w: Math.sqrt((2 * K / m) * (1 + Math.cosh(k))), wDimer: Math.sqrt(2 * K / M) };
  }
  /* 硬键（0 号键换成 K′）的同一条：e^κ=2K′/K−1 ⇒ ω²=(2K/m)(1+cosh κ)，局域在两原子之间 */
  static bond(K, m, Kp) {
    const r = Kp / K; if (!(r > 1)) return null;
    const k = Math.log(2 * r - 1);
    return { kappa: k, w: Math.sqrt((2 * K / m) * (1 + Math.cosh(k))) };
  }
  w0() { return Math.sqrt(this.K / this.m); }
  wMax() { return 2 * this.w0(); }
  sound() { return this.w0(); }                               /* a=1 ⇒ c = √(K/m)（a₀/原子时间单位） */
  wk(k) { const q = k; return Math.sqrt(4 * (this.K / this.m) * Math.sin(q / 2) ** 2 + this.eps / this.m); }
  vg(k) { const w = this.wk(k); return w > 0 ? (this.K / this.m) * Math.sin(k) / w : 0; }
  ks(n) { const N = this.N; return 2 * Math.PI * (n <= N / 2 ? n : n - N) / N; }   /* 环上的 Matsubara-like 离散波数 */
  set(v) { for (let i = 0; i < this.N; i++) { this.u[i] = v.u[i]; this.p[i] = v.p[i]; } }
  save() { this.u0.set(this.u); this.p0.set(this.p); }
  restore() { this.u.set(this.u0); this.p.set(this.p0); }
  clear() { this.u.fill(0); this.p.fill(0); }
  /* 键的伸缩量、键力 φ′(d)、瞬时有效刚度 φ″(d)（后两个是非谐链的全部机关） */
  d(i) { return this.u[(i + 1) % this.N] - this.u[i]; }
  phi(i) { const d = this.d(i); return this.kb(i) * d + this.g * d * d * d; }
  keff(i) { const d = this.d(i); return this.kb(i) + 3 * this.g * d * d; }
  v(i) { return this.p[i] / this.mm[i]; }
  /* 正则采样：在简正坐标里逐个模式抽 Q_n=ξ√(kT)/ω_n、Ṙ_n=η√(kT)。
     只抽速度、位移留零是不够的——那样谐振链的总键流恒等于零，Green–Kubo 直接失声（本引擎踩过）。
     零模（整体平移）ω=0 没法抽（位置方差无穷），直接扔掉：环上绝对位置本就没有意义。 */
  thermal(kT, g) {
    const N = this.N, e = AM.jacobi(this.dyn(), N);
    const lam = e.values, lmax = Math.max.apply(null, lam.map(Math.abs));
    const Q = new Float64Array(N), R = new Float64Array(N);
    for (let n = 0; n < N; n++) {
      if (lam[n] < 1e-9 * lmax) continue;
      const w = Math.sqrt(lam[n]);
      Q[n] = Math.sqrt(kT) / w * g(); R[n] = Math.sqrt(kT) * g();
    }
    this.u.fill(0); this.p.fill(0);
    for (let i = 0; i < N; i++) {
      let ui = 0, pi = 0;
      for (let n = 0; n < N; n++) { const v = e.vectors[n][i]; ui += v * Q[n] / Math.sqrt(this.mm[i]); pi += v * R[n] * Math.sqrt(this.mm[i]); }
      this.u[i] = ui; this.p[i] = pi;
    }
    return this;
  }
  forces() {
    const N = this.N, u = this.u, f = this.f; f.fill(0);
    for (let i = 0; i < N; i++) {
      const j = (i + 1) % N, s = this.phi(i);                    /* φ′(d)：谐振 + 非谐，平移不变 ⇒ Σf=0 */
      f[i] += s; f[j] -= s;
    }
    if (this.eps) for (let i = 0; i < N; i++) f[i] -= this.eps * u[i];
    return f;
  }
  step(dt) {
    const N = this.N, u = this.u, p = this.p, mm = this.mm;
    let f = this.forces();
    for (let i = 0; i < N; i++) p[i] += 0.5 * dt * f[i];
    for (let i = 0; i < N; i++) u[i] += dt * p[i] / mm[i];
    f = this.forces();
    for (let i = 0; i < N; i++) p[i] += 0.5 * dt * f[i];
  }
  energy() {
    let kin = 0, bond = 0, anh = 0, sub = 0;
    for (let i = 0; i < this.N; i++) {
      kin += 0.5 * this.p[i] * this.p[i] / this.mm[i];
      const d = this.d(i);
      bond += 0.5 * this.kb(i) * d * d;
      anh += 0.25 * this.g * d * d * d * d;
      sub += 0.5 * this.eps * this.u[i] * this.u[i];
    }
    return { kin, bond, anh, sub, pot: bond + anh + sub, E: kin + bond + anh + sub };
  }
  /* 逐键能量（"那根键"= 0 号键：两根原子的动能各半 + 它自己的弹性与非谐势能） */
  bondEnergy() {
    const d = this.d(0);
    return 0.25 * (this.p[0] * this.p[0] / this.mm[0] + this.p[1] * this.p[1] / this.mm[1])
      + 0.5 * this.kb(0) * d * d + 0.25 * this.g * d * d * d * d;
  }
  /* 逐格点能量：动能 + 左右两根键各一半（含非谐）+ 自己踩的基座。de_i/dt = J_{i−1}−J_i 的载体 */
  siteEnergies() {
    const N = this.N, out = new Float64Array(N);
    for (let i = 0; i < N; i++) {
      const l = (i - 1 + N) % N;
      const dl = this.d(l), dr = this.d(i);
      out[i] = 0.5 * this.p[i] * this.p[i] / this.mm[i]
        + 0.5 * (0.5 * this.kb(l) * dl * dl + 0.25 * this.g * dl ** 4)
        + 0.5 * (0.5 * this.kb(i) * dr * dr + 0.25 * this.g * dr ** 4)
        + 0.5 * this.eps * this.u[i] * this.u[i];
    }
    return out;
  }
  /* 给第 i 根键一对等值反向的动量踢（总动量不变，踢的是相对运动） */
  kickBond(i, P) { const j = (i + 1) % this.N; this.p[i] -= P; this.p[j] += P; }
  /* 某个简正模的能量：v 是 dyn() 的质量加权本征向量（Σv²=1），ω 其频率。谐盒里它是严格守恒量。 */
  modeE(v, w) {
    let Q = 0, P = 0;
    for (let i = 0; i < this.N; i++) { Q += Math.sqrt(this.mm[i]) * v[i] * this.u[i]; P += v[i] * this.p[i] / Math.sqrt(this.mm[i]); }
    return 0.5 * (P * P + w * w * Q * Q);
  }
  /* 键流：de_i/dt = J_{i−1→i} − J_{i→i+1} 逼出来的唯一形式 J_i = −½φ′(d_i)(v_i+v_{i+1})。
     谐振时 φ′=K·d，退化成常见的 ½K(u_i−u_{i+1})(v_i+v_{i+1})。 */
  currents() {
    const J = new Float64Array(this.N);
    for (let i = 0; i < this.N; i++) {
      const j = (i + 1) % this.N;
      J[i] = -0.5 * this.phi(i) * (this.p[i] / this.mm[i] + this.p[j] / this.mm[j]);
    }
    let tot = 0; for (let i = 0; i < this.N; i++) tot += J[i];
    return { J, sum: tot, per: tot / this.N };
  }
  /* 长积分里每步都 new Float64Array 会被 GC 拖死：只要总量就走这条不分配的路 */
  currentSum() {
    const N = this.N, u = this.u, p = this.p, mm = this.mm;
    let tot = 0;
    for (let i = 0; i < N; i++) { const j = (i + 1) % N; tot -= 0.5 * this.phi(i) * (p[i] / mm[i] + p[j] / mm[j]); }
    return tot;
  }
  dyn() {                                                     /* D = M^{-1/2} ∂²V/∂u∂u M^{-1/2}（对称 ⇒ 本征值 = ω²） */
    const N = this.N, H = [];
    for (let i = 0; i < N; i++) H.push(new Float64Array(N));
    for (let i = 0; i < N; i++) {                             /* 一根键只走一次：对角 +k、非对角 −k（k 用瞬时 φ″） */
      const j = (i + 1) % N, k = this.keff(i);
      H[i][i] += k; H[j][j] += k; H[i][j] -= k; H[j][i] -= k;
    }
    for (let i = 0; i < N; i++) H[i][i] += this.eps;
    const D = [];
    for (let i = 0; i < N; i++) D.push(new Float64Array(N));
    for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) D[i][j] = H[i][j] / Math.sqrt(this.mm[i] * this.mm[j]);
    return D;
  }
  modes(nmax) {                                               /* 小盒才做对角化（Jacobi 是 O(N³)） */
    const N = this.N, e = AM.jacobi(this.dyn(), N);
    const idx = e.values.map((v, i) => i).sort((a, b) => e.values[a] - e.values[b]);
    const out = []; for (let i = 0; i < (nmax || 4); i++) out.push({ w: Math.sqrt(Math.max(0, e.values[idx[i]])), v: e.vectors[idx[i]], n: idx[i] });
    return { all: e.values.length, sorted: idx.map(i => Math.sqrt(Math.max(0, e.values[i]))), top: out };
  }
}
;

/* ---------- AM.PQ：把第 15 章那台盒子的每个原子换成 P 颗珠子（量子化的浴） ----------
   第 15 章的账是这么断的：热容那条曲线是 Bose 的（300 K 时 C/Nk=0.353），而经典 MD 只能站在
   Dulong–Petit 的 1.0 上——不是积分器不准，是牛顿方程里没有 ħ。这一章不加新物理，只把同一台
   盒子的每条世界线切成 P 颗珠子（Feynman 环），于是 N·P 个自由度、同一套 K/g/ε/m₀/缺陷，
   而"量子"全部来自珠簧 ω_P = P·k_BT/ħ（本站取 ħ=1）与它的简正谱：
     Ω²(k,p) = ω²(k) + ν²_p,   ν_p = 2ω_P·sin(πp/P)   （p=0 是质心：Ω=ω_k，与 P 无关）
   约定（这一步错了后面全错，所以写死在这里）：珠子质量 μ_i = m_i/P（质心质量回到 m_i），
   珠子受到的物理力是 V/P 的梯度，于是加速度 = 全力/m_i + ω_P²·(环上二阶差分)。积分器只写加速度，
   动能按 μ 计 ⇒ OU 噪声 √((1−c²)kT/μ)。
   可测的三条（本站用 OU 把珠链钉在 T 上，再从二阶矩读；m=1 时的闭式已在无头账里对过 1/P²）：
     每模位形方差  ⟨Y²⟩_珠均 = kT·Σ_p 1/Ω²_{a,p}   → (1/2ω)coth(βω/2)
     每模能量      Ē = ω²·⟨Y²⟩_珠均 = (2/N)⟨V_物理⟩_珠均 → (ω/2)coth(βω/2)   经典 = kT
     布居          n̄ = Ē/ω − 1/2                    → 1/(e^{βω}−1)          经典给 kT/ω−1/2
   能量那条走位力：谐盒里 Σ_aω_a²Y_a² = qᵀHq = 2V ⇒ 每模平均能量 = (2/N)⟨V⟩_珠均，
   不需要本征向量、也不被软模的 1/ω² 发散拖累（每个模都贡献 ≈kT），所以热容那档统计最干净。
   这条链仍是一维、标量位移、周期边界；非谐仍作用在"键的伸缩"上（偶函数 ⇒ 没有三次项，
   也就没有三声子道——第 15 章那笔机制债不在这里还）。本站不宣称做了完整 PIMD：
   没有 staging/Piggyback 变量、不测实时间关联、不报 RPMD 动力学生速率。 */
AM.PQ = class {
  constructor(o) {
    o = o || {};
    this.box = new AM.PH(o);                                   /* 物理部分整台沿用第 15 章的盒子 */
    this.N = this.box.N; this.P = Math.max(1, Math.round(o.P || 8));
    this.T = o.T === undefined ? 300 : o.T;
    this.kT = this.T * AM.PQ.KB; this.wP = this.P * this.kT;   /* ħ=1 ⇒ ω_P = P/(βħ) = P·kT */
    const M = this.N * this.P;
    this.q = new Float64Array(M); this.v = new Float64Array(M); this.a = new Float64Array(M);
    this.mu = new Float64Array(M);
    for (let j = 0; j < this.P; j++) for (let i = 0; i < this.N; i++) this.mu[j * this.N + i] = this.box.mm[i] / this.P;
    this.r = AM.rng(o.seed === undefined ? 20260926 : o.seed);
  }
  static KB = 3.16681e-6;                                      /* k_B（Ha/K） */
  g() { const u = Math.max(1e-12, this.r.u()), w = this.r.u(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * w); }
  nu(p) { return 2 * this.wP * Math.sin(Math.PI * p / this.P); }
  Omega(w, p) { return Math.sqrt(w * w + this.nu(p) * this.nu(p)); }
  wMax() { return this.box.wMax(); }
  OmMax() { return Math.sqrt(this.box.wMax() ** 2 + (2 * this.wP) ** 2); }
  dtStab(frac) { return (frac || 0.02) / this.OmMax(); }      /* Ω_max·dt = 0.02 ⇒ 数值频散 (Ωdt)²/24 ≈ 1.7e-5 */
  ks(n) { return this.box.ks(n); }
  wk(k) { return this.box.wk(k); }
  /* 傅里叶空间模的单位本征向量（等质量盒才是严格本征态；缺陷盒要用 box.modes()） */
  fourier(k) {
    const N = this.N, v = new Float64Array(N);
    const kk = ((k % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI);
    const self = kk < 1e-9 || Math.abs(kk - Math.PI) < 1e-9;   /* 自共轭模只有一个实分量 ⇒ 归一化差 √2 */
    for (let i = 0; i < N; i++) v[i] = Math.cos(k * i) * Math.sqrt((self ? 1 : 2) / N);
    return v;
  }
  acc() {
    const N = this.N, P = this.P, q = this.q, a = this.a, box = this.box, mm = box.mm, w2 = this.wP * this.wP;
    a.fill(0);
    for (let j = 0; j < P; j++) {
      const off = j * N;
      for (let i = 0; i < N; i++) box.u[i] = q[off + i];
      const f = box.forces();                                  /* 全力：V/P 与 μ=m/P 相除把 1/P 抵消 */
      for (let i = 0; i < N; i++) a[off + i] = f[i] / mm[i];
    }
    if (P > 1) for (let j = 0; j < P; j++) {
      const off = j * N, jm = ((j - 1 + P) % P) * N, jp = ((j + 1) % P) * N;
      for (let i = 0; i < N; i++) a[off + i] += w2 * (q[jm + i] + q[jp + i] - 2 * q[off + i]);
    }
    return a;
  }
  step(dt) {
    const M = this.N * this.P, q = this.q, v = this.v, a = this.a;
    this.acc();
    for (let i = 0; i < M; i++) v[i] += 0.5 * dt * a[i];
    for (let i = 0; i < M; i++) q[i] += dt * v[i];
    this.acc();
    for (let i = 0; i < M; i++) v[i] += 0.5 * dt * a[i];
    return this;
  }
  /* 精确 OU（Bussi–Palazzi 的 V 步）：v ← cv + √((1−c²)kT/μ)ξ。返回浴做的功 = ΔK（功账要用）。
     gam 是"率"（1/时间），不是摩擦系数 ⇒ c 与 μ 无关；噪声幅度按每颗珠子自己的 μ。 */
  thermostate(dt, gam) {
    if (!(gam > 0)) return 0;
    const N = this.N, P = this.P, M = N * P, v = this.v, mu = this.mu, kT = this.kT, c = Math.exp(-gam * dt);
    const sp = this._sp || (this._sp = new Float64Array(N));    /* 噪声幅度只按站点算一次（同址的 P 颗珠子同质量） */
    for (let i = 0; i < N; i++) sp[i] = Math.sqrt((1 - c * c) * kT / mu[i]);
    let k0 = 0; for (let i = 0; i < M; i++) k0 += 0.5 * mu[i] * v[i] * v[i];
    for (let j = 0; j < P; j++) {
      const off = j * N;
      for (let i = 0; i < N; i += 2) {                          /* Box–Muller 成对：一次 log/三角给两个正态，长积分里省一半 */
        const u = Math.max(1e-12, this.r.u()), w = this.r.u(), R = Math.sqrt(-2 * Math.log(u)), th = 2 * Math.PI * w;
        v[off + i] = c * v[off + i] + sp[i] * R * Math.cos(th);
        if (i + 1 < N) v[off + i + 1] = c * v[off + i + 1] + sp[i + 1] * R * Math.sin(th);
      }
    }
    let k1 = 0; for (let i = 0; i < M; i++) k1 += 0.5 * mu[i] * v[i] * v[i];
    return k1 - k0;
  }
  /* 把每条珠链的整体平移去掉：ε=0 时零模的位置方差发散，随机走会把"绝对位移"类读数污染掉。
     键的伸缩、所有 k≠0 的模、以及能量都不受影响 ⇒ 这是免费的护栏，不是物理。 */
  depolarize() {
    const N = this.N, P = this.P, q = this.q, v = this.v;
    for (let j = 0; j < P; j++) {
      let sq = 0, sv = 0, sm = 0; const off = j * N;
      for (let i = 0; i < N; i++) { sq += q[off + i] * this.box.mm[i]; sv += v[off + i] * this.box.mm[i]; sm += this.box.mm[i]; }
      sq /= sm; sv /= sm;
      for (let i = 0; i < N; i++) { q[off + i] -= sq; v[off + i] -= sv; }
    }
  }
  /* 单颗珠子（当前 box.u）的物理势能：与 AM.PH.energy() 的势项同一套号 */
  potBead() {
    const N = this.N, box = this.box; let pot = 0;
    for (let i = 0; i < N; i++) {
      const d = box.d(i); pot += 0.5 * box.kb(i) * d * d + 0.25 * box.g * d * d * d * d + 0.5 * box.eps * box.u[i] * box.u[i];
    }
    return pot;
  }
  beadPot(j) { const N = this.N, q = this.q, box = this.box; for (let i = 0; i < N; i++) box.u[i] = q[j * N + i]; return this.potBead(); }
  energy() {
    const N = this.N, P = this.P, v = this.v, mu = this.mu, q = this.q, w2 = this.wP * this.wP;
    let kin = 0, phys = 0, spr = 0;
    for (let i = 0; i < N * P; i++) kin += 0.5 * mu[i] * v[i] * v[i];
    for (let j = 0; j < P; j++) phys += this.beadPot(j);
    if (P > 1) for (let j = 0; j < P; j++) {
      const off = j * N, jp = ((j + 1) % P) * N;
      for (let i = 0; i < N; i++) { const d = q[jp + i] - q[off + i]; spr += 0.5 * (this.box.mm[i] / P) * w2 * d * d; }
    }
    return { kin, phys, spr, E: kin + phys / P + spr };         /* H_P：势能项自带 1/P */
  }
  /* 每模平均能量 Ē = (2/N)⟨V_物理⟩_珠均（位力 ⇒ 不需要本征向量） */
  energyPerMode() { const N = this.N, P = this.P; let s = 0; for (let j = 0; j < P; j++) s += this.beadPot(j); return 2 * s / P / N; }
  /* 空间模 v（单位范数、质量加权）的珠平均位形方差 → 目标 kT·Σ_p1/Ω²_{a,p} */
  modalX2(vv) {
    const N = this.N, P = this.P, q = this.q, mm = this.box.mm; let s = 0;
    for (let j = 0; j < P; j++) {
      let Y = 0; const off = j * N;
      for (let i = 0; i < N; i++) Y += Math.sqrt(mm[i]) * vv[i] * q[off + i];
      s += Y * Y;
    }
    return s / P;
  }
  /* 同一支模在每颗珠子上的坐标 Y_j（写进调用方给的数组 ⇒ 长积分不分配）。
     两条实时间估计量都从它来：质心 = 对 j 平均（只剩 p=0 一支），bead 平均自相关 = Σ_jY_j(t)Y_j(0)/P。 */
  modeVec(vv, out) {
    const N = this.N, P = this.P, q = this.q, mm = this.box.mm;
    for (let j = 0; j < P; j++) {
      let Y = 0; const off = j * N;
      for (let i = 0; i < N; i++) Y += Math.sqrt(mm[i]) * vv[i] * q[off + i];
      out[j] = Y;
    }
    return out;
  }
  /* 珠链 bead 平均的闭式（可逐点算的那条）：C_b(t) = kT·Σ_p cos(Ω_{a,p}t)/(ω_a²+ν_p²)，Ω 走 Matsubara 梳。
     它是**对称序涨落的实时间延拓**，不是 Kubo 变换：t=0 逐位等于 16 章的 ⟨Y²⟩=(1/2ω)coth（有限-P 有 1/P² 亏缺），
     但 t&gt;0 的形状是梳的去相，与精确对称序的那一条 cos 分开。探针 _p18b 量到 C_b(t)/C_symm(t) 从 t=0 的 0.9999
     掉到 t=0.1 周期的 0.485，而同一点上 Kubo 端（质心）与 λ 积分逐位相同 ⇒ 标签按此改回。 */
  static cComb(w, T, P, t) {
    const kT = T * AM.PQ.KB, wP = P * kT; let s = 0;
    for (let p = 0; p < P; p++) { const nu = 2 * wP * Math.sin(Math.PI * p / P), O2 = w * w + nu * nu; s += Math.cos(Math.sqrt(O2) * t) / O2; }
    return kT * s;
  }
  /* 对称序的精确量子关联（单位质量）：(1/2ω)coth(βω/2)·cos(ωt)。独立通路：(1/π)∫₀^∞χ″coth(βω/2)cos(ωt)dω
     用阻尼振子 χ″=γω/((ω₀²−ω²)²+γ²ω²) 数值积分，γ→0 时逐点对上本闭式（本站残差 8.5×10⁻³ @γ=2×10⁻⁴）。 */
  static cSymm(w, T, t) { return AM.PQ.x2q(w, T) * Math.cos(w * t); }
  /* Kubo 变换的关联 C_K(t)=(1/β)∫₀^β⟨x(t−iλ)x(0)⟩dλ。谐振模积得**精确**：C_K(t)=(kT/ω²)cos(ωt)——
     也正是质心（p=0 分量）那条 ⇒ 质心不是"量子性没进来"，而是 Kubo 变换本身；它的 t=0 是**静态磁化率**
     kT/ω² 而不是涨落 ⟨x²⟩=(1/2ω)coth，两者的比 (βω/2)coth(βω/2) 就是重权重因子（βω=6.63 处 3.32）。
     两条独立通路都验过：λ 数值积分、以及 (2/π)∫₀^∞χ″(ω)/(βω)·cos(ωt)dω。 */
  static cKubo(w, T, t) { return (T * AM.PQ.KB) / (w * w) * Math.cos(w * t); }
  /* 实正交珠模基矢：p=0 与 p=P/2（P 偶）各一支，其余 (cos,sin) 成对 ⇒ 一共 P 支，Σ_jf_j²=1 */
  beadBasis() {
    const P = this.P, out = [];
    const push = (p, kind) => {
      const f = new Float64Array(P), a = (p === 0 || 2 * p === P) ? 1 / Math.sqrt(P) : Math.sqrt(2 / P);
      for (let j = 0; j < P; j++) f[j] = a * (kind === 's' ? Math.sin(2 * Math.PI * p * j / P) : Math.cos(2 * Math.PI * p * j / P));
      out.push({ f: f, nu: this.nu(p) });
    };
    push(0, 'c');
    for (let p = 1; p < P / 2; p++) { push(p, 'c'); push(p, 's'); }
    if (P % 2 === 0 && P > 1) push(P / 2, 'c');
    return out;
  }
  /* N·P 的质量加权 Hessian = 盒子矩阵 ⊕ 珠簧（Kronecker 和）：双谱的裁判矩阵 */
  /* 正则抽样：把 (空间模 a, 珠模 p) 这张 Kronecker 表里的每个简正坐标按 ⟨ξ²⟩=kT/Ω²、⟨ξ̇²⟩=kT 抽出来。
     为什么需要它：软模（ω≪γ）在纯 OU 平衡下要 t≈γ/ω² 才填满势能那一半，一条几千步的轨迹里填不满
     ⇒ "实测热容偏低"会是抽样伪影而不是物理。从平稳分布出发，MD 只需要保住它。
     fac 是位置初值的额外缩放：fac=1 抽到平稳 ⇒ 读数全程不动；fac=0 位置全零 ⇒ 读数应当爬上来。
     这一对同时是"初值属于目标系综"与"动力学确实收敛到它"两条判据（只测后一半会放过错误的初值）。
     零模（Ω=0）位形方差无穷 ⇒ 位置不抽，与 AM.PH.thermal 同一处理。 */
  thermalDraw(fac) {
    const N = this.N, P = this.P, mm = this.box.mm, kT = this.kT, f = fac === undefined ? 1 : fac;
    const e = AM.jacobi(this.box.dyn(), N), basis = this.beadBasis();
    const Z = new Float64Array(N * P), Zd = new Float64Array(N * P);
    const floor2 = 1e-12 * (this.box.wMax() ** 2 + 4 * this.wP * this.wP + 1e-300);
    for (let a = 0; a < N; a++) {
      const w2 = e.values[a];
      for (let b = 0; b < basis.length; b++) {
        const bb = basis[b], Om2 = w2 + bb.nu * bb.nu;
        const xi = Om2 > floor2 ? Math.sqrt(kT / Om2) * this.g() * f : 0;
        const pid = Math.sqrt(kT) * this.g();
        for (let j = 0; j < P; j++) { Z[a * P + j] += bb.f[j] * xi; Zd[a * P + j] += bb.f[j] * pid; }
      }
    }
    this.q.fill(0); this.v.fill(0);
    for (let j = 0; j < P; j++) for (let i = 0; i < N; i++) {        /* q_ij = Σ_a v_a,i·Z_a,j/√μ_i（μ_i=m_i/P） */
      const im = 1 / Math.sqrt(mm[i] / P); let sq = 0, sv = 0;
      for (let a = 0; a < N; a++) { const va = e.vectors[a][i]; sq += va * Z[a * P + j]; sv += va * Zd[a * P + j]; }
      this.q[j * N + i] = sq * im; this.v[j * N + i] = sv * im;
    }
    return this;
  }
  dynNP() {
    const N = this.N, P = this.P, M = N * P, W = this.box.dyn(), D = [];
    for (let i = 0; i < M; i++) D.push(new Float64Array(M));
    for (let j = 0; j < P; j++) for (let i = 0; i < N; i++) for (let b = 0; b < N; b++) D[j * N + i][j * N + b] += W[i][b];
    const w2 = this.wP * this.wP;
    if (P > 1) for (let j = 0; j < P; j++) for (let i = 0; i < N; i++) {
      const r = j * N + i, jm = ((j - 1 + P) % P) * N + i, jp = ((j + 1) % P) * N + i;
      D[r][r] += 2 * w2; D[r][jm] -= w2; D[r][jp] -= w2;
    }
    return D;
  }
  /* 双谱闭式：盒子的 N 支 ω_a 各配 P 条 Matsubara 梯（含缺陷／硬键盒也成立，因为两半在不同空间） */
  bandNP(boxW) {
    const out = []; const ws = boxW || this.box.modes(this.N).sorted;
    for (const w of ws) for (let p = 0; p < this.P; p++) out.push(this.Omega(w, p));
    return out.sort((x, y) => x - y);
  }
  /* ---------- 闭式尺子（等质量盒；m 走质量加权单位 ⇒ 只给 ω 与 T） ---------- */
  static x2q(w, T) { if (!(w > 0)) return Infinity; const x = w / (2 * T * AM.PQ.KB); return (0.5 / w) / Math.tanh(x); }
  static Eq(w, T) { if (!(w > 0)) return Infinity; const x = w / (2 * T * AM.PQ.KB); return 0.5 * w / Math.tanh(x); }
  static nbar(w, T) { const x = w / (T * AM.PQ.KB); return x > 60 ? Math.exp(-x) : 1 / (Math.exp(x) - 1); }
  static Cq(w, T) { const x = w / (T * AM.PQ.KB); return x < 1e-8 ? 1 : 0.25 * x * x / Math.sinh(0.5 * x) ** 2; }   /* 对 k_B 归一 */
  static rpX2(w, T, P) { const kT = T * AM.PQ.KB; let s = 0; for (let p = 0; p < P; p++) s += 1 / (w * w + 4 * P * P * kT * kT * Math.sin(Math.PI * p / P) ** 2); return kT * s; }
  static rpE(w, T, P) { const kT = T * AM.PQ.KB; let s = 0; for (let p = 0; p < P; p++) s += w * w / (w * w + 4 * P * P * kT * kT * Math.sin(Math.PI * p / P) ** 2); return kT * s; }
  static rpC(w, T, P) { const d = Math.max(1e-9, 0.01 * T); return (AM.PQ.rpE(w, T + d, P) - AM.PQ.rpE(w, T - d, P)) / (2 * d) / AM.PQ.KB; }
}
;

/* ---------- AM.RS：谱 ↔ 关联 的正反映射（第 18 章的尺子） ----------
   四条约定全部由数值探针钉死，改之前先重跑探针：
     Im χ(ω) = Σ_i A_i·γ_i ω ⁄ [(ω_i²−ω²)² + γ_i²ω²] —— 奇函数、ω&gt;0 为正，γ→0 时给 (π/2ω_i)·δ(ω−ω_i)
     对称序　C(t) = (1/π)∫₀^∞ χ″(ω)coth(βω/2)cos(ωt)dω —— 前因子是 1/π；写成 2/π 会整差 2 倍（探针抓到过）
     Kubo 端　C_K(t) = (2/π)∫₀^∞ χ″(ω)/(βω)·cos(ωt)dω —— 谐振时精确等于 (k_BT/ω²)cos(ωt)，就是 17 章的质心
     细致平衡　对象是非对称序谱 S̃(ω)=(2/π)χ″/(1−e^{−βω})：S̃(−ω)=e^{−βω}S̃(+ω)。同一条 χ″ 的两种权重之比 = (βω/2)coth(βω/2)：频率空间逐点成立（最大相对差 4.4×10⁻¹⁶），
              但**时间域里"只差一个因子"只对窄线成立**——线宽 γ 减半，偏离也减半 ⇒ 反演的病态从这里开始
     对称序　　χ″coth(βω/2)/π = (1/2)[S̃(ω)+S̃(−ω)] 是偶函数（奇×奇），**不**服从细致平衡：把 e^{−βω} 乘到它头上是错的（第 18 章探针抓到过）
   反问题：从等间距采样的 C(t_i)（窗长 T）回收非负 S(ω)。朴素截断余弦反演会给负权重与 ringing，
   所以这里用投影梯度 + 非负约束（EM／乘性更新要求数据非负，而 C(t) 必然过零 ⇒ 喂进去会失稳）。 */
AM.RS = class {
  constructor(o) {
    o = o || {};
    this.nw = Math.max(24, Math.round(o.nw === undefined ? 220 : o.nw));
    this.wmin = o.wmin === undefined ? 2e-4 : o.wmin;
    this.wmax = o.wmax === undefined ? 3e-2 : o.wmax;
    this.T = o.T === undefined ? 300 : o.T;
    this.kT = this.T * AM.PQ.KB; this.beta = 1 / this.kT;
    this.dw = (this.wmax - this.wmin) / this.nw;
    this.ws = new Float64Array(this.nw);
    for (let i = 0; i < this.nw; i++) this.ws[i] = this.wmin + this.dw * (i + 0.5);
  }
  static coth(x) { return 1 / Math.tanh(x); }
  static lore(w, w0, gam) { const d = w0 * w0 - w * w; return gam * w / (d * d + gam * gam * w * w); }
  /* 正变换（中点求积，不做解析卷积 ⇒ 网格与线宽的账在页面上看得见）。kind='K' 走 Kubo 权重 */
  corr(lines, t, kind) {
    const b = this.beta, ws = this.ws, nw = this.nw; let s = 0;
    for (let i = 0; i < nw; i++) {
      const w = ws[i]; let x = 0;
      for (const L of lines) x += L.A * AM.RS.lore(w, L.w, L.g);
      s += x * (kind === 'K' ? 1 / (b * w) : AM.RS.coth(b * w / 2)) * Math.cos(w * t);
    }
    return s * this.dw * (kind === 'K' ? 2 / Math.PI : 1 / Math.PI);
  }
  /* 设计矩阵 A[n][j]：频率 cand[j]、宽度 gam 的一条单位强度线对 C(t_n) 的对称序贡献 */
  design(ts, cand, gam) {
    const b = this.beta, dw = this.dw, ws = this.ws, nw = this.nw, m = cand.length, nt = ts.length;
    const wt = new Float64Array(nw * m);
    for (let j = 0; j < m; j++) for (let i = 0; i < nw; i++)
      wt[j * nw + i] = AM.RS.lore(ws[i], cand[j], gam) * AM.RS.coth(b * ws[i] / 2) * dw / Math.PI;
    const A = [];
    for (let n = 0; n < nt; n++) {
      const row = new Float64Array(m), cs = new Float64Array(nw);
      for (let i = 0; i < nw; i++) cs[i] = Math.cos(ws[i] * ts[n]);
      for (let j = 0; j < m; j++) { let s = 0; const off = j * nw; for (let i = 0; i < nw; i++) s += wt[off + i] * cs[i]; row[j] = s; }
      A.push(row);
    }
    return A;
  }
  /* 非负最小二乘（边界坐标下降 BCDS）：逐坐标精确极小，比投影梯度在这个尺度的共线问题上快两个量级。
     λ&gt;0 时加"曲率平滑"先验（相对 AᵀA 对角均值的倍数）：λ=0 的解是稀疏尖峰——非负约束救不了光滑性，
     这本身就是本章要量出来的事；λ 大了又把线糊进背景。 */
  static solveNN(A, y, iters, lamRel) {
    const m = A[0].length, n = A.length;
    const aa = new Float64Array(m); let aabar = 0;
    for (let j = 0; j < m; j++) { let s = 0; for (let i = 0; i < n; i++) s += A[i][j] * A[i][j]; aa[j] = s; aabar += s; }
    aabar /= m; const lam = (lamRel || 0) * aabar;
    const w = new Float64Array(m), r = new Float64Array(n);
    for (let j = 0; j < m; j++) { let s = 0; for (let i = 0; i < n; i++) s += A[i][j] * y[i]; w[j] = Math.max(0, s / (aa[j] || 1)); }
    for (let i = 0; i < n; i++) { let s = y[i]; for (let j = 0; j < m; j++) s -= A[i][j] * w[j]; r[i] = s; }
    const dw = j => { const g = k => (k >= 0 && k < m) ? w[k] : 0; return g(j - 2) - 4 * g(j - 1) + 6 * g(j) - 4 * g(j + 1) + g(j + 2); };
    for (let it = 0; it < iters; it++) for (let j = 0; j < m; j++) {
      let num = 0; const aj = j;
      for (let i = 0; i < n; i++) num += A[i][aj] * (r[i] + A[i][aj] * w[aj]);
      const pen = lam * (dw(aj) - 6 * w[aj]);
      const nw = Math.max(0, (num - pen) / (aa[aj] + 6 * lam || 1)), d = nw - w[aj];
      if (d !== 0) { for (let i = 0; i < n; i++) r[i] -= A[i][aj] * d; w[aj] = nw; }
    }
    return w;
  }
  /* 回收谱的两半高宽（线性插值到半高处）：洛伦兹线的二阶矩发散 ⇒ 宽度只能用 FWHM 说 */
  static fwhm(w, ws) {
    let mx = 0, ia = 0; for (let j = 0; j < w.length; j++) if (w[j] > mx) { mx = w[j]; ia = j; }
    if (!(mx > 0)) return NaN;
    const half = 0.5 * mx;
    let lo = NaN; for (let j = ia; j > 0; j--) if (w[j - 1] <= half && w[j] > half) { lo = ws[j - 1] + (ws[j] - ws[j - 1]) * (half - w[j - 1]) / ((w[j] - w[j - 1]) || 1); break; }
    let hi = NaN; for (let j = ia; j < w.length - 1; j++) if (w[j + 1] <= half && w[j] > half) { hi = ws[j] + (ws[j + 1] - ws[j]) * (w[j] - half) / ((w[j] - w[j + 1]) || 1); break; }
    return (isFinite(lo) && isFinite(hi)) ? hi - lo : NaN;
  }
  /* 峰数：局部极大、且 prominence ≥ frac×最大值（欠定解的锯齿不该算成"几条线"） */
  static peaks(w, frac) {
    const f = frac === undefined ? 0.05 : frac;
    let mx = 0; for (const v of w) mx = Math.max(mx, v);
    if (!(mx > 0)) return 0;
    const lo = f * mx; let n = 0;
    for (let j = 1; j < w.length - 1; j++) {
      if (!(w[j] > w[j - 1] && w[j] >= w[j + 1] && w[j] >= lo)) continue;
      let l = j, r = j, minL = w[j], minR = w[j];
      while (l > 0 && w[l - 1] <= w[l]) { minL = Math.min(minL, w[l - 1]); l--; }
      while (r < w.length - 1 && w[r + 1] <= w[r]) { minR = Math.min(minR, w[r + 1]); r++; }
      if (w[j] - Math.max(minL, minR) >= lo) n++;
      j = r;
    }
    return n;
  }
  /* 朴素截断余弦反演（不做非负约束）：S(ω) = (2/π)∫₀^T C(t)cos(ωt)dt ⇒ 负瓣与 ringing 就是要量的东西 */
  static naive(ts, y, wsOut) {
    const out = new Float64Array(wsOut.length), h = ts[1] - ts[0];
    for (let k = 0; k < wsOut.length; k++) { let s = 0;
      for (let i = 0; i < ts.length; i++) { const w = (i === 0 || i === ts.length - 1) ? 0.5 : 1; s += w * y[i] * Math.cos(wsOut[k] * ts[i]); }
      out[k] = (2 / Math.PI) * s * h; }
    return out;
  }
  /* 把回收的权重当测度：总权重、重心、标准差（半宽不是洛伦兹意义下的 γ，页面写清） */
  static moment(w, ws) {
    let m0 = 0; for (let j = 0; j < w.length; j++) m0 += w[j];
    if (!(m0 > 0)) return { m0: m0, c: NaN, sd: NaN };
    let c = 0; for (let j = 0; j < w.length; j++) c += w[j] * ws[j]; c /= m0;
    let v = 0; for (let j = 0; j < w.length; j++) v += w[j] * (ws[j] - c) ** 2;
    return { m0: m0, c: c, sd: Math.sqrt(v / m0) };
  }
  /* ---------- 虚时（Matsubara）一侧：第 19 章的尺子 ----------
     χ(iν) = (2/π)∫₀^∞ ω χ″(ω)/(ω²+ν²)dω，玻色频率 ν_m = 2πm k_BT（m=0 那一点就是静态磁化率 χ(i0)=1/ω₀²）
     ⇒ 核与数据都非负，乘性 EM（Richardson–Lucy／RSIR）合法；这正好是 ㊃ 那条反面：实时间 C(t) 必然过零，不许喂乘性迭代
     EM 的迭代数就是它的先验强度（早停＝平滑），另配一个默认模型 M₀——延拓问题里"你信什么"必须有名字 */
  static mats(T, M) { const kT = T * AM.PQ.KB; return Array.from({ length: M }, (v, m) => 2 * Math.PI * m * kT); }
  static matK(T, M, cand, dw) { return AM.RS.mats(T, M).map(v => cand.map(w => (2 / Math.PI) * w / (w * w + v * v) * dw)); }
  /* 核的奇异值谱：走 KᵀK 的对称本征（秩亏 ⇒ 负特征值一律截零，否则 √ 出 NaN 把整条谱吞掉） */
  static svOf(K) {
    const m = K[0].length, n = K.length, G = [];
    for (let i = 0; i < m; i++) { G.push(new Float64Array(m)); for (let j = 0; j < m; j++) { let s = 0; for (let q = 0; q < n; q++) s += K[q][i] * K[q][j]; G[i][j] = s; } }
    return AM.jacobi(G, m).values.map(x => Math.sqrt(Math.max(0, x))).sort((a, b) => b - a); }
  static rankOf(sv, rel) { const r = rel === undefined ? 1e-6 : rel; let k = 0; while (k < sv.length && sv[k] > r * sv[0]) k++; return k; }
  static em(K, y, M0, iters) { return AM.RS.emStep(K, y, Float64Array.from(M0), iters); }
  /* 从已有 S 续跑：EM 是迭代法 ⇒ 阶梯可以增量推进（第 19 章每击只补两档之间的步数，最贵一击从 487 ms 降到百毫秒内） */
  static emStep(K, y, S, iters) {
    const m = K[0].length, n = K.length, col = K[0].map((v, j) => { let s = 0; for (let i = 0; i < n; i++) s += K[i][j]; return s || 1e-30; });
    for (let it = 0; it < iters; it++) {
      const g = new Float64Array(n);
      for (let i = 0; i < n; i++) { let s = 0; for (let j = 0; j < m; j++) s += K[i][j] * S[j]; g[i] = y[i] / Math.max(1e-300, s); }
      for (let j = 0; j < m; j++) { let a = 0; for (let i = 0; i < n; i++) a += K[i][j] * g[i]; S[j] *= a / col[j]; } }
    return S; }
  /* ν=0 那点被网格低端截掉的权重：∫₀^wmin (2/π)χ″/ω dω ≈ (2/π)γ·wmin/ω₀⁴（残差 ∝ wmin，不是网格精度） */
  static kkTailLo(w0, g, wmin) { return (2 / Math.PI) * g * wmin / (w0 * w0 * w0 * w0); }  /* ---------- 第 20 章：先验能不能由数据自己定，以及 Padé 那条通路什么时候说谎 ----------
     证据走"熵先验的高斯近似"：S = m + δ，δ~N(0, α·diag m) ⇒ 边缘 G ~ N(Km, K(α diag m)Kᵀ + D)。
     它给的是闭式可算的 logZ，代价是把非负性丢掉了 —— 页面必须把"多少格点为负"和 logZ 一起印出来。 */
  static evOf(K, y, m, alpha, sig) {
    const n = K.length, p = K[0].length, C = Array.from({ length: n }, (v, i) => new Float64Array(n));
    for (let i = 0; i < n; i++) {
      for (let j = 0; j <= i; j++) { let s = 0; for (let q = 0; q < p; q++) s += K[i][q] * alpha * m[q] * K[j][q]; C[i][j] = C[j][i] = s; }
      C[i][i] += sig[i] * sig[i];
    }
    const L = AM.chol(C); if (!L) return null;
    const r = y.map((v, i) => v - K[i].reduce((a, b, j) => a + b * m[j], 0));
    const z = L.solve(r); let quad = 0; for (let i = 0; i < n; i++) quad += r[i] * z[i];
    let ldD = 0; for (let i = 0; i < n; i++) ldD += 2 * Math.log(Math.max(1e-300, sig[i]));
    const map = m.map((v, j) => v + alpha * v * K.reduce((acc, row, i) => acc + row[j] * z[i], 0));
    return { logZ: -0.5 * (quad + L.logdet + n * Math.log(2 * Math.PI)), map: map, logdetC: L.logdet, ldD: ldD, quad: quad };
  }
  /* ---------- 第 21 章：把 α 也算进来（分层贝叶斯）——后验、两条方差通路、全方差 ----------
     同一个高斯近似，但不再"挑一个 α"，而是给出这个 α 下的**后验分布**：
       精度 A＝Σ⁻¹＋KᵀD⁻¹K（p×p），均值 μ＝A⁻¹(Σ⁻¹m＋KᵀD⁻¹y)，Cov(S|α)＝A⁻¹。
     两处代数值得写在引擎里，因为它们是页面上会被误读的地方：
       ① Σ⁻¹m 的每一元＝m_j/(α m_j)＝1/α —— 默认模型只给形状，它的**标度**在后验均值里整个掉掉；
       ② A 与 C 的行列式由 Sylvester 相连：ln det C＝ln det D＋ln det Σ＋ln det A。 */
  static postOf(K, y, m, alpha, sig) {
    const n = K.length, p = m.length, si2 = sig.map(v => v * v);
    const A = Array.from({ length: p }, (v, i) => new Float64Array(p));
    for (let i = 0; i < p; i++) {
      for (let j = 0; j <= i; j++) { let s = 0; for (let q = 0; q < n; q++) s += K[q][i] * K[q][j] / si2[q]; A[i][j] = A[j][i] = s; }
      A[i][i] += 1 / (alpha * m[i]);
    }
    const L = AM.chol(A); if (!L) return null;
    const b = new Float64Array(p);
    for (let j = 0; j < p; j++) { let s = 1 / alpha; for (let i = 0; i < n; i++) s += K[i][j] * y[i] / si2[i]; b[j] = s; }
    return { mu: Array.from(L.solve(b)), L: L, A: A, K: K, alpha: alpha, m: m, sig: sig, logdetA: L.logdet };   /* A 一并交出去：截断抽样（hit-and-run）要的是精度矩阵本身，不是它的逆 */
  }
  /* fᵀA⁻¹f 的两条独立通路：p×p 直接解，或 Woodbury 走 n×n（数据那条）。
     后者 fᵀΣf − gᵀC⁻¹g，g＝K(Σf)。两个式子来自不同恒等式，一致才算量具立住。 */
  static postVar(P, f) {
    const p = f.length, n = P.sig.length, si2 = P.sig.map(v => v * v);
    const x = P.L.solve(f); let direct = 0; for (let i = 0; i < p; i++) direct += f[i] * x[i];
    const Sinv = P.m.map((v, j) => 1 / (P.alpha * v)), zf = f.map((v, j) => v * P.alpha * P.m[j]);
    const C = Array.from({ length: n }, (v, i) => new Float64Array(n));
    for (let i = 0; i < n; i++) {
      for (let j = 0; j <= i; j++) { let s = 0; for (let q = 0; q < p; q++) s += P.K[i][q] * P.K[j][q] * P.alpha * P.m[q]; C[i][j] = C[j][i] = s; }
      C[i][i] += si2[i];
    }
    const Lc = AM.chol(C), g = new Float64Array(n);
    for (let i = 0; i < n; i++) { let s = 0; for (let q = 0; q < p; q++) s += P.K[i][q] * zf[q]; g[i] = s; }
    const u = Lc.solve(g); let wb = 0; for (let i = 0; i < n; i++) wb += g[i] * u[i];
    let sf = 0; for (let j = 0; j < p; j++) sf += f[j] * zf[j];
    return { direct: direct, wood: sf - wb, ldA: P.logdetA, ldC: Lc.logdet, ldD: si2.reduce((a, v) => a + Math.log(v), 0),
      ldS: Sinv.reduce((a, v) => a - Math.log(v), 0) };
  }
  /* ---------- 第 22 章：把非负性放进模型里 —— 截断高斯的四件代数 ----------
     第 21 章量到"高斯先验根本没实施非负"（1 % 噪声处 100 % 的格点期望为负）。把它放进模型，
     后验就变成 N(μ,A⁻¹) 截到多面体 S≥0 上，于是需要四件新代数：
       ① 一维截断正态抽样 ⇒ Φ⁻¹（qnorm）；
       ② 多面体上的最近点＝约束 MAP ⇒ 坐标投影下降，可分片推进（交互预算）；
       ③ KKT 残差按逐格 sd 归一，否则 1e-3 与 1e3 两种量纲下"小"没有意义；
       ④ 贴界那批自由度可以精确积掉（条件在 S_pin＝0）⇒ Schur 补。
     ④ 里有一处必须写下来的坑：A_ff⁻¹ 是**条件**协方差，而 (A_ff−A_fp A_pp⁻¹ A_pf)⁻¹＝(A⁻¹)_ff 是**边际**块。
     本站把两者搞反过一次，sd(ΣS) 从 3.1×10³ 被读成 6.3×10⁴（差 20 倍），而任何恒等式都不会报错——
     因为两个都是某个合法高斯的协方差，只是一个描述"钉住之后"，一个描述"还没钉"。 */
  static qnorm(p) {                                 /* Acklam 初值＋两步牛顿：裸 Acklam 在 p≈5e-5 处偏 8.2×10⁻⁴ */
    if (!(p > 0) || !(p < 1)) return p <= 0 ? -9 : 9;
    const a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.38357751867269e+02, -3.066479406665666e+01, 2.506628277459239e+00];
    const b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
    const c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00, -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00];
    const d = [7.784894002430293e-03, 3.222056238891139e-01, 2.445134137142996e+00, 3.754403034387528e+00];
    const hor = (co, q) => { let v = co[0]; for (let i = 1; i < co.length; i++) v = v * q + co[i]; return v; };   /* 降幂：co[0]q^{n-1}+…+co[n-1] */
    const pl = 0.02425; let q, x;
    /* 分母一律"链到 +1"：Acklam 的 d 只有 4 个系数、b 只有 5 个，写 hor(d,q) 会少掉最高次那一级
       （本站先把这两处抄丢过一次，互逆误差停在 1e-1 而不是 1e-13） */
    const dd = d.concat([1]), bb = b.concat([1]);
    if (p < pl) { q = Math.sqrt(-2 * Math.log(p)); x = hor(c, q) / hor(dd, q); }
    else if (p > 1 - pl) { q = Math.sqrt(-2 * Math.log(1 - p)); x = -hor(c, q) / hor(dd, q); }
    else { q = p - 0.5; x = hor(a, q * q) / hor(bb, q * q) * q; }
    const Phi = t => 0.5 * (1 + AM.erf(t / Math.SQRT2)), pdf = t => Math.exp(-0.5 * t * t) / Math.sqrt(2 * Math.PI);
    /* 牛顿精修要有闸：本站的 Φ 走 A&S 7.1.26，|x|≳6 时 exp(−x²) 下溢、Φ 饱和成 0/1 ——
       此时 (Φ(x)−p)/pdf(x) 是「一个 1e-15 的残差除以 1e-19 的密度」＝几千，一步把 x 抛到 1e3 量级
       （本站第一次跑白化 hit-and-run 时 ΣS 读成 1.96×10³⁰²，就是这个位置炸的）。 */
    for (let i = 0; i < 2; i++) { const ph = Phi(x), pd = pdf(x);
      if (ph === 0 || ph === 1 || !(pd > 1e-100)) break;
      x -= (ph - p) / pd; }
    return Math.max(-40, Math.min(40, x));
  }
  static mapInit(P) {                               /* 起点＝把 μ 裁到非负；g 全程维护成 A(S−μ) */
    const p = P.mu.length, S = P.mu.map(v => Math.max(0, v)), g = new Float64Array(p);
    for (let j = 0; j < p; j++) { let s = 0; for (let k = 0; k < p; k++) s += P.A[j][k] * (S[k] - P.mu[k]); g[j] = s; }
    return { S: S, g: g, sweeps: 0 };
  }
  static mapSweep(P, st, sweeps) {                  /* 坐标投影下降：每步一次 A 的列更新 ⇒ 便宜且可分片 */
    const p = P.mu.length, A = P.A, S = st.S, g = st.g;
    for (let it = 0; it < sweeps; it++) for (let j = 0; j < p; j++) {
      const sn = Math.max(0, S[j] - g[j] / A[j][j]), dl = sn - S[j];
      if (dl !== 0) { S[j] = sn; for (let k = 0; k < p; k++) g[k] += A[k][j] * dl; } }
    st.sweeps += sweeps; return st;
  }
  static mapKKT(P, st, sd) {                        /* 残差一律按逐格 sd 归一：界上 g≥0（对偶可行）、自由处 g＝0（驻点）、S·g＝0（互补） */
    const p = P.mu.length, S = st.S, g = st.g, mu = P.mu;
    let act = 0, free = 0, dual = 0, res = 0, comp = 0;
    for (let j = 0; j < p; j++) {
      const s = sd[j], u = S[j] / s, v = g[j] * s;                 /* u、v 都无量纲：u＝几个 σ、v＝梯度折合到 σ 尺度 */
      if (S[j] <= 1e-12 * Math.max(1, s)) { act++; dual = Math.max(dual, -v); } else { free++; res = Math.max(res, Math.abs(v)); }
      comp = Math.max(comp, Math.abs(u * v)); }
    const w = S.map((v, j) => v - mu[j]); let q = 0;
    for (let j = 0; j < p; j++) { let s = 0; for (let k = 0; k < p; k++) s += P.A[j][k] * w[k]; q += w[j] * s; }
    return { act: act, free: free, dual: dual, res: res, comp: comp, quad: q, sum: S.reduce((a, b) => a + b, 0) };
  }
  static facePost(P, pin, free, f) {                /* 条件在 S_pin＝0 上的高斯：精度＝A_ff，均值＝μ_f＋A_ff⁻¹A_fp μ_p */
    const p = free.length, n2 = pin.length, A = P.A, mu = P.mu;
    const Aff = free.map(i => free.map(j => A[i][j])), App = pin.map(i => pin.map(j => A[i][j]));
    const Lf = AM.chol(Aff); if (!Lf) return null;
    const mc = free.map(i => mu[i]);
    for (let q = 0; q < n2; q++) {
      const col = new Float64Array(p); for (let a = 0; a < p; a++) col[a] = A[free[a]][pin[q]];
      const sl = Lf.solve(col); for (let a = 0; a < p; a++) mc[a] += sl[a] * mu[pin[q]]; }
    /* 另一块也交出去：C＝A_ff−A_fp A_pp⁻¹ A_pf 的逆是**边际**块 (A⁻¹)_ff。条件＝A_ff⁻¹ 比它小，
       因为钉住 S_pin 会消掉两块之间的负相关——这条不是"更精确"，是**另一个量**。 */
    let marg = NaN;
    if (f) {
      const AppInv = pin.map((v, q) => { const e = new Float64Array(n2); e[q] = 1; return Array.from(AM.chol(App).solve(e)); });
      const C = free.map((i, a) => free.map((j, b) => { let s2 = A[i][j];
        for (let q = 0; q < n2; q++) { let w = 0; for (let r = 0; r < n2; r++) w += A[i][pin[r]] * AppInv[r][q]; s2 -= w * A[j][pin[q]]; }
        return s2; }));
      const Lc = AM.chol(C); if (Lc) { const x = Lc.solve(new Float64Array(f)); let v = 0; for (let a = 0; a < p; a++) v += f[a] * x[a]; marg = v; } }
    return { L: Lf, mu: mc, free: free, pin: pin, marg: marg };
  }
  static whiteG(P) {                                /* 白化对：S−μ＝Gz，Cov(z)＝I ⇒ G＝L⁻ᵀ（按列 tsolve，按行会得到 L⁻¹） */
    const p = P.mu.length, L = P.L.L, G = Array.from({ length: p }, () => new Float64Array(p));
    for (let k = 0; k < p; k++) { const e = new Float64Array(p); e[k] = 1; const col = P.L.tsolve(e); for (let j = 0; j < p; j++) G[j][k] = col[j]; }
    return {
      G: G,
      toZ: w => { const x = new Float64Array(p); for (let i = 0; i < p; i++) { let s = L[i][i] * w[i]; for (let k = i + 1; k < p; k++) s += L[k][i] * w[k]; x[i] = s; } return x; },
      fromZ: z => { const o = new Float64Array(p); for (let j = 0; j < p; j++) { let s = 0; for (let k = 0; k < p; k++) s += G[j][k] * z[k]; o[j] = s; } return o; }
    };
  }
  /* ---------- 第 23 章：将死的尾要用能查的尺度 ----------
     站点自带的 A&S 7.1.26 erf 只有 1.5×10⁻⁷ 的**绝对**精度：Q(6)＝9.9×10⁻¹⁰ 已经只剩两位有效数字、
     Q(12) 直接给 0。条件蒙特卡洛要把 56 个 Φ(−a_j) 连乘，任何一个归零就整条链作废 ⇒ 需要一致精度的 lnQ。
     做法：Q(x)＝e^{−x²/2}/(x√2π)·∫₀^∞ e^{−w}e^{−w²/(2x²)}dw，把缓变的 c(x)＝ln∫… 打表（一次性 ~8 ms），
     lnQ(x)＝−x²/2−ln(x√2π)＋c(x) 对 x∈[0.8,40] 一致到 10⁻⁶ 以上；x<0.8 那一侧 Q≥0.21，A&S 的绝对精度够用。 */
  static tailTab() {
    if (AM.RS.__TT) return AM.RS.__TT;
    const X0 = 0.8, X1 = 40, DX = 0.02, N = Math.round((X1 - X0) / DX) + 1, C = new Float64Array(N), W = 44, M = 400, h = W / M;
    for (let i = 0; i < N; i++) { const x2 = 2 * (X0 + i * DX) * (X0 + i * DX); let s = 0;
      for (let k = 0; k <= M; k++) { const w = k * h, wt = (k === 0 || k === M) ? 1 : (k % 2 ? 4 : 2); s += wt * Math.exp(-w - w * w / x2); }
      C[i] = Math.log(s * h / 3); }
    AM.RS.__TT = { C: C, X0: X0, DX: DX, N: N, lo: Math.log(0.5 * (1 - AM.erf(0.8 / Math.SQRT2))) };   /* lo＝lnQ(0.8)：表的边缘 */
    return AM.RS.__TT;
  }
  static lnQ(x) {                                     /* ln Q(x)，Q＝1−Φ */
    if (x === Infinity) return -Infinity;             /* 端点先接住：表内插的权重是 (1−(f−i)) 与 (f−i)，f＝∞ 时它们是 ∞−∞ ⇒ NaN，而 −∞ 才是解析极限（区间算术要用） */
    if (x === -Infinity) return 0;
    const T = AM.RS.tailTab();
    if (x < T.X0) return Math.log(Math.max(1e-300, 1 - 0.5 * (1 + AM.erf(x / Math.SQRT2))));
    const f = (x - T.X0) / T.DX, i = Math.min(T.N - 2, Math.max(0, Math.floor(f)));
    return -0.5 * x * x - Math.log(x * Math.sqrt(2 * Math.PI)) + T.C[i] * (1 - (f - i)) + T.C[i + 1] * (f - i);
  }
  static qFromQ(lnt) {                                /* 解 Q(x)＝e^{lnt}：小尾走牛顿，靠中心走 qnorm
                                                        （别写 qnorm(1−e^lnt)：e^lnt 很小时 1−t 把有效位全丢）
                                                        牛顿用的是 dlnQ/dx＝−φ/Q＝−1/h，h＝Q/φ＝exp(lnQ＋x²/2＋ln√2π) ⇒ 五步到位；
                                                        定点迭代要 80 步，抽样一多就成了瓶颈（本章踩过）。 */
    const t = Math.exp(lnt);
    if (t > 1e-6) return AM.RS.qnorm(1 - t);
    const T = AM.RS.tailTab(); let x = Math.sqrt(Math.max(0, -2 * lnt));
    const at = y => { const f = (y - T.X0) / T.DX, i = Math.min(T.N - 2, Math.max(0, Math.floor(f)));
      return T.C[i] * (1 - (f - i)) + T.C[i + 1] * (f - i); };
    for (let i = 0; i < 12; i++) {
      const L = -0.5 * x * x - Math.log(x * Math.sqrt(2 * Math.PI)) + at(x), dh = Math.exp(L + 0.5 * x * x + Math.log(Math.sqrt(2 * Math.PI)));
      const nx = x + (L - lnt) * dh;
      if (!isFinite(nx) || nx <= 0) break; if (Math.abs(nx - x) < 1e-12 * nx) { x = nx; break; } x = nx; }
    return x;
  }
  static truncTail(a, u) {                            /* N(0,1) 截到 [a,∞) 的逆 CDF 抽样：Φ(z)＝Φ(a)＋(1−Φ(a))u ⇔ Q(z)＝Q(a)(1−u) */
    return AM.RS.qFromQ(AM.RS.lnQ(a) + Math.log(Math.max(1e-300, 1 - u)));
  }
  /* 离散 Matsubara 数据上的最小二乘有理拟合 y ≈ A(ν̂)/B(ν̂)。两处非显然：
     ① 幂次列必须归一——ν̂^6 与 ν̂ 的列范数差 1e-8 ⇒ 正规矩阵条件数 1e-16，直接解得到的是噪声；
     ② Array.from 不能省：concat 一个 Float64Array 会把整条数组当成**一个**元素，分母次数从此少一。 */
  static padeFit(nus, y, L, M) {
    const numax = nus[nus.length - 1] || 1, v = nus.map(x => x / numax), cols = [], nrm = [];
    const push = c => { let n = 0; for (const x of c) n += x * x; n = Math.sqrt(n) || 1; nrm.push(n); cols.push(c.map(x => x / n)); };
    for (let k = 0; k <= L; k++) push(v.map(x => Math.pow(x, k)));
    for (let q = 1; q <= M; q++) push(v.map((x, i) => -y[i] * Math.pow(x, q)));
    const P = cols.length, N = v.length, A = Array.from({ length: P }, (x, i) => new Float64Array(P)), b = new Float64Array(P);
    for (let i = 0; i < P; i++) {
      for (let j = 0; j < P; j++) { let s = 0; for (let q = 0; q < N; q++) s += cols[i][q] * cols[j][q]; A[i][j] = s; }
      let s = 0; for (let q = 0; q < N; q++) s += cols[i][q] * y[q]; b[i] = s;
    }
    let tr = 0; for (let i = 0; i < P; i++) tr += A[i][i]; tr /= P;
    for (let i = 0; i < P; i++) A[i][i] += 1e-12 * (tr || 1);
    const chol = AM.chol(A); if (!chol) return null;
    const sol = chol.solve(b), a = Array.from(sol.slice(0, L + 1)).map((x, k) => x / nrm[k]);
    const den = [1].concat(Array.from(sol.slice(L + 1)).map((x, q) => x / nrm[L + 1 + q]));
    let worst = 0;
    for (let i = 0; i < N; i++) {
      let na = 0, db = 0;
      for (let k = 0; k <= L; k++) na += a[k] * Math.pow(v[i], k);
      for (let q = 0; q <= M; q++) db += den[q] * Math.pow(v[i], q);
      worst = Math.max(worst, Math.abs(y[i] - na / db) / Math.abs(y[i] || 1e-300));
    }
    const poles = AM.roots(den).map(z => ({ re: z.re * numax, im: z.im * numax }));
    /* ω = iν：Re ν > 0 ⇒ Im ω > 0 ⇒ 上半平面极点 ⇒ 响应在 t<0 增长，因果性直接被这条数据否掉 */
    const oms = poles.map(p => ({ re: -p.im, im: p.re }));
    return { a: a, b: den, worst: worst, poles: poles, oms: oms, uhp: oms.filter(o => o.im > 1e-9 * Math.max(1e-300, Math.abs(o.re))).length, numax: numax };
  }
};

/* ---------- 第 24 章：泛函行列式＝一次初值问题（Gelfand–Yaglom）＋周期边界 ----------
   前置因子里唯一的"新数学"就是 det[−∂²＋V″(x_b)]／det[−∂²＋V″(x_阱)]。三条通路必须彼此独立，否则它只是一个信仰：
   ① 开口（Dirichlet）三对角的行列式按末行展开，递推 p_k＝d_k−b²/p_{k−1} **就是 GY 射击方程的离散形式**，
     而主元符号数＝负本征值数（Sylvester 惯性）顺手给了 Morse 指数；
   ② 环（周期）＝开口＋一个秩 2 修正 ⇒ 矩阵行列式引理 det(H＋UCUᵗ)＝det H·det(C⁻¹＋UᵗH⁻¹U)·det C，
     所以"周期"不是重算一遍特征值，而是同一条 O(P) 递推加一个 2×2；
   ③ 稠密 Jacobi 特征值乘积（O(P³)）与循环矩阵的 Fourier 符号乘积（∏_j 2a·lap(P,j)＋b·V″）各自独立复核 ①②。
   零模（bounce 的平移模）让 ② 恰好给 0——这不是故障，是规范体积的入口：
   det'＝−det[[H,u],[uᵗ,0]]/(uᵗu)，增广矩阵的行列式与"去掉最小本征值的乘积"是两条不同的路。
   累加的一律是 ln|主元|：离散行列式本身是 10^700 量级，先乘出来再取对数的写法一定会溢出。 */
AM.GY = {
  /* ① 开口三对角：diag 是对角元、off 是**次对角矩阵元本身**（环 Hessian 里就是 −2a；三处调用必须同一约定，
     因为角元 (H⁻¹)₀N 带 off^{N−1} 的符号，只测一档的奇偶 P 会把它藏起来）。
     主元 p_k＝diag_k−off²/p_{k−1} 就是 GY 射击；det＝Π p_k；主元符号数＝负本征值数（Sylvester 惯性）＝Morse 指数。
     三个逆元：(H⁻¹)₀₀＝去首子式/det、(H⁻¹)NN＝1/p_N、(H⁻¹)₀N＝(−off)^{N−1}/det。 */
  tri(diag, off) {
    const n = diag.length; let ln = 0, sgn = 1, nNeg = 0, p = 0;
    const piv = [];
    for (let k = 0; k < n; k++) {
      p = diag[k] - (k ? off * off / p : 0);
      if (!(p !== 0 && isFinite(p))) return { bad: k };
      ln += Math.log(Math.abs(p)); if (p < 0) { sgn = -sgn; nNeg++; } piv.push(p);
    }
    /* 反向再走一遍＝去掉首行首列的子式（(H⁻¹)₀₀ 的分子）；两端递推相除就是逆元，全程不碰溢出 */
    let lnB = 0, sgnB = 1, q = 0;
    for (let k = n - 1; k >= 1; k--) {
      q = diag[k] - (k < n - 1 ? off * off / q : 0);
      if (!(q !== 0 && isFinite(q))) return { bad: k };
      lnB += Math.log(Math.abs(q)); if (q < 0) sgnB = -sgnB;
    }
    const iNN = 1 / piv[n - 1];
    const cs = off > 0 ? ((n - 1) % 2 ? -1 : 1) : 1;                    /* sign((−off)^{n−1}) */
    return { ln, sgn, nNeg, n, iNN, i00: sgnB * Math.exp(lnB - ln), i0N: cs * sgn * Math.exp((n - 1) * Math.log(Math.abs(off)) - ln), off };
  },
  /* ② 环＝开口＋把 (0,n−1) 那一个元补回去（值同样是 off，因为 dense() 就是这么粘的）。
     引理 det(O＋UCUᵗ)＝det O·det(C⁻¹＋UᵗO⁻¹U)·det C，det C＝−wrap²（那个负号以前漏过一次）。
     适用区：远离临界（|diag|≫2|off|）。长 β 的常曲率垒会撞进 |diag|→2|off|，主元序列在那里过零，
     三个逆元全是"两个巨大数之比"，引理通路整段塌掉（实测差 27 倍＝3.3 nats，且只在垒那一侧、
     只在 β≥5 出现——只测一档 β 永远看不见）。那个区间用 ⑤。 */
  ring(diag, off, wrap) {
    const t = AM.GY.tri(diag, off); if (t.bad !== undefined || t.n < 3) return t;
    if (wrap === undefined) wrap = off;
    const Cinv = [[0, 1 / wrap], [1 / wrap, 0]];
    const A = [[t.i00 + Cinv[0][0], t.i0N + Cinv[0][1]], [t.i0N + Cinv[1][0], t.iNN + Cinv[1][1]]];
    const dd = A[0][0] * A[1][1] - A[0][1] * A[1][0];
    if (!(dd !== 0 && isFinite(dd))) return { zero: true, ln: -Infinity };         /* 零模就在这一个因子里 vanishing */
    return { ln: t.ln + Math.log(Math.abs(dd)) + 2 * Math.log(Math.abs(wrap)), sgn: -t.sgn * (dd < 0 ? -1 : 1), nNeg: t.nNeg };
  },
  /* ⑤ 环行列式的第二条路：2×2 转移矩阵连乘（＝离散 GY 射击）。
     ψ_{k+1}＝(diag_k/off)ψ_k－ψ_{k−1}，Mon＝∏T_k（T_k＝[[diag_k/off,－1],[1,0]]），则
     det_open＝off^n·Mon[0][0]（＝GY 的 ψ(β)，Dirichlet 那一个因子，实测与高斯消元逐位）
     det_ring＝off^n·(TrMon－2·(－1)^n)（＝连续极限的 2sinh²/－2sin²，见探针（二））。
     那个 (－1)^n 不是笔误：off 本身是负数，除掉它等于每走一颗珠子翻一次面，
     于是"周期边界"在奇数 n 上变成"反周期"——n＝5 时少了它就差 0.715 nats，偶数档全对、单测偶数就漏掉。
     全程只有乘法与按需缩放，绝不"除以一个小主元"，所以 |diag|→2|off| 的临界区（长 β 的垒）精度不掉
     ——引理通路正是在那里塌 3.3 nats（塌的原因＝垒的 Dirichlet det 在 βω‡＝π 过零，GY 的无共轭点假设）。
     自己挖的坑记三条：lnS 是缩放累计，TrMon 必须还原后再算（漏乘一次 n＝5 给 96 而非 −32）；
     右乘 T 的 (0,0) 元是 a00·t＋a01（T 的第二行是 [1,0]），写成减号等于把递推换成 ψ_{k+1}＝tψ_k＋ψ_{k−1}；
     零点计数要**交错符号**（乘 (－1)^k），否则数出来的是 n−1 而不是 Morse 指数。 */
  ringShot(diag, off) {
    const n = diag.length; let a00 = 1, a01 = 0, a10 = 0, a11 = 1, lnS = 0, nZD = 0, prev = 0;
    const stg = off < 0 ? 1 : 0;
    for (let k = 0; k < n; k++) {
      const t = diag[k] / off, b00 = a00 * t + a01, b01 = -a00, b10 = a10 * t + a11, b11 = -a10;   /* 右乘 [[t,−1],[1,0]] */
      a00 = b00; a01 = b01; a10 = b10; a11 = b11;
      const s = Math.max(Math.abs(a00), Math.abs(a01), Math.abs(a10), Math.abs(a11));
      if (!(s > 1e-3 && s < 1e3)) { const c = 1 / s; a00 *= c; a01 *= c; a10 *= c; a11 *= c; lnS += Math.log(s); }
      const v = a00 * (stg && k % 2 ? -1 : 1), sg = Math.sign(v);                                  /* Dirichlet 解的变号＝共轭点＝Morse 指数 */
      if (sg && prev && sg !== prev) nZD++; if (sg) prev = sg;
    }
    const offN = n * Math.log(Math.abs(off)), sgnN = off < 0 && n % 2 ? -1 : 1, alt = n % 2 ? -1 : 1;
    const per = 0.5 * (a00 + a11) - alt * Math.exp(-lnS);                    /* (½TrMon－(－1)^n) 除掉公共缩放 */
    if (!(per !== 0 && isFinite(per))) return { zero: true, ln: -Infinity, nZD, lnOpen: offN + lnS, sgnOpen: sgnN * Math.sign(a00) };
    return { ln: offN + lnS + Math.log(Math.abs(2 * per)), sgn: sgnN * Math.sign(per), nZD,
      lnOpen: offN + lnS + Math.log(Math.abs(a00)), sgnOpen: sgnN * Math.sign(a00),
      lnPer: lnS + Math.log(Math.abs(2 * per)), sgnPer: Math.sign(per) };
  },
  /* 环＋常数曲率的 Fourier 闭式：∏_j [2a·lap(P,j)＋b·W]，与 ①② 完全无关的一条路 */
  ringFlat(a, b, W, P) { let s = 0, sg = 1;
    for (let j = 0; j < P; j++) { const l = 2 * a * AM.RP.lap(P, j) + b * W; s += Math.log(Math.abs(l)); if (l < 0) sg = -sg; }
    return { ln: s, sgn: sg } },
  /* bounce 的平移零模：u_i＝(x_{i+1}−x_{i−1})/2。驻点处 H·u＝0 是定理（对 EOM 求 τ 导数）。 */
  shiftMode(x) { const P = x.length, u = new Float64Array(P);
    for (let i = 0; i < P; i++) u[i] = 0.5 * (x[(i + 1) % P] - x[(i - 1 + P) % P]);
    let s = 0; for (let i = 0; i < P; i++) s += u[i] * u[i]; return { u, uu: s }; },
  /* 稠密装配：环。次对角元直接取 off（与 tri/ring 同一个约定）；模指标本身就把首尾粘上，别再补一次。 */
  dense(diag, off) { const n = diag.length, H = [];
    for (let i = 0; i < n; i++) { H.push(new Float64Array(n)); H[i][i] = diag[i]; }
    for (let i = 0; i < n; i++) { H[i][(i + 1) % n] += off; H[i][(i - 1 + n) % n] += off; }
    return H },
  /* 开口装配（Dirichlet）：只连最近邻、不粘首尾 */
  denseOpen(diag, off) { const n = diag.length, H = AM.GY.dense(diag, off);
    H[0][n - 1] = 0; H[n - 1][0] = 0; return H },
  /* det' 的两条通路：去掉最小本征值的乘积 对 增广矩阵 [[H,u],[uᵗ,0]] 的行列式（恒等式 det'＝−det B/(uᵗu)）。
     两个坑都踩过：①参数是 {u,uu} 那个对象，写 u[i] 取到 undefined ⇒ 整列 NaN；
     ②增广矩阵的行列式不能"把本征值直接乘起来"（P＝96 时乘到 10^91，P＝200 就溢出成 Infinity，
     于是 ln 出 NaN 而符号还好好地在报）——一律走对数累加。 */
  detPrime(diag, off, m) {
    const n = diag.length, H = AM.GY.dense(diag, off), e = AM.jacobi(H, n), es = e.values.slice().sort((a, b) => Math.abs(a) - Math.abs(b));
    let s = 0, sg = 1, nn = 0;
    for (let i = 1; i < n; i++) { s += Math.log(Math.abs(es[i])); if (es[i] < 0) { sg = -sg; nn++; } }
    const B = []; for (let i = 0; i <= n; i++) { B.push(new Float64Array(n + 1));
      for (let j = 0; j <= n; j++) B[i][j] = i < n && j < n ? H[i][j] : (i < n ? m.u[i] : (j < n ? m.u[j] : 0)); }
    let lb = 0, sb = 1, bad = 0;
    for (const v of AM.jacobi(B, n + 1).values) { if (!(Math.abs(v) > 0 && isFinite(v))) bad++; lb += Math.log(Math.abs(v)); if (v < 0) sb = -sb; }
    return { ln: s, sgn: sg, nNeg: nn, lam0: es[0], lnBord: bad ? NaN : lb - Math.log(m.uu), sgnBord: bad ? 0 : -sb,
      smax: Math.max.apply(null, e.values.map(Math.abs)) };
  }
};

/* 热 bounce 的机器：亚稳立方势 V＝½ω₀²x²−(λ/3)x³（x‡＝ω₀²/λ、ΔV＝ω₀⁶/6λ²、垒顶曲率＝−ω₀²）的周期轨道族。
   欧氏方程 ẍ＝V′(x)／μ 是"倒过来那个势"里的守恒运动：½ẋ²＝V(x)−V₀ ⇒ 轨道在两个转折点之间来回，
   周期 β＝2∫dx/√(2(V−V₀))。端点是平方根奇点：令 x＝m＋h·sinθ ⇒ (x−x₀)(x₁−x)＝h²cos²θ 与 dx＝h·cosθ dθ
   精确抵消，于是 β/2＝∫dθ/√(2g)、S_b/2＝∫√(2g)h²cos²θ dθ，g(θ)＝(V−V₀)/[(x−x₀)(x₁−x)] 处处有限——
   连 dθ/dτ＝√(2g) 都是光滑的，所以同一条轨道可以由"求积反演"和"定步长 RK4"两条互不相干的路造出来。
   两个坑：① 转折点必须二分精修到机器精度，网格粗根（步长 4e-3）会让 x₁ 落到真转折点之外，g 在那里变负，
   clamp 之后 β 不是"略有误差"而是 10^148；② S_b＝∮p dq 只是相面积，**欧氏作用量是 S_E＝S_b＋βV₀**，
   只有 S_E 才满足 dS_E/dβ＝V₀、高温回到 TST、低温回到 WKB 的 S₀。 */
AM.BN = {
  pot(w0, lam) { return x => 0.5 * w0 * w0 * x * x - lam * x * x * x / 3; },
  curv(w0, lam) { return x => w0 * w0 - 2 * lam * x; },
  top(w0, lam) { return w0 * w0 / lam; },
  barrier(w0, lam) { return Math.pow(w0, 6) / (6 * lam * lam); },
  root(V, V0, a, b) { for (let i = 0; i < 200; i++) { const m = 0.5 * (a + b); if ((V(a) - V0) * (V(m) - V0) <= 0) b = m; else a = m; } return 0.5 * (a + b); },
  simpson(f, a0, a1, n) { if (n % 2) n++; const h = (a1 - a0) / n; let s = f(a0) + f(a1);
    for (let i = 1; i < n; i++) s += f(a0 + i * h) * (i % 2 ? 4 : 2); return s * h / 3; },
  dV1(V, x) { const h = 1e-6; return (V(x + h) - V(x - h)) / (2 * h); },
  g(V, V0, x0, x1) { const m = (x0 + x1) / 2, h = (x1 - x0) / 2, dl = AM.BN.dV1(V, x0) / (x1 - x0), dr = -AM.BN.dV1(V, x1) / (x1 - x0);
    return th => { const x = m + h * Math.sin(th), den = (x - x0) * (x1 - x);
      return den > 1e-7 * h * h ? (V(x) - V0) / den : (x < m ? dl : dr); }; },
  pair(V, V0, xt) { return [AM.BN.root(V, V0, 0, xt), AM.BN.root(V, V0, xt, 8)]; },
  /* 半周期与作用量（n 是 Simpson 的分段数）；β＝2·half，S_b＝2·act */
  half(V, V0, x0, x1, n) { const g = AM.BN.g(V, V0, x0, x1);
    return AM.BN.simpson(th => 1 / Math.sqrt(2 * Math.max(1e-300, g(th))), -Math.PI / 2, Math.PI / 2, n || 1200); },
  act(V, V0, x0, x1, n) { const h = (x1 - x0) / 2, g = AM.BN.g(V, V0, x0, x1);
    return AM.BN.simpson(th => Math.sqrt(2 * Math.max(0, g(th))) * h * h * Math.cos(th) ** 2, -Math.PI / 2, Math.PI / 2, n || 1200); },
  /* 从内转折点起、按**给定步长**推 P 步：同一张 τ 网格上放两条轨道不需要插值。
     mark 是"要在此刻记 θ"的 τ（用来验收两条路给同一条轨道：mark＝β/2 时 θ 必须落在 ＋π/2） */
  orbit(V, V0, xt, step, P, mark) {
    const p2 = AM.BN.pair(V, V0, xt), x0 = p2[0], x1 = p2[1], m = (x0 + x1) / 2, h = (x1 - x0) / 2;
    const g = AM.BN.g(V, V0, x0, x1), f = th => Math.sqrt(2 * Math.max(0, g(th))), x = new Float64Array(P);
    let th = -Math.PI / 2, thAt = NaN, kk = mark === undefined ? -1 : Math.ceil(mark / step * (1 + 1e-12));
    for (let i = 0; i < P; i++) { x[i] = m + h * Math.sin(th);
      if (i === kk) thAt = th;
      for (let s = 0; s < 4; s++) { const d = step / 4, k1 = f(th), k2 = f(th + d * k1 / 2), k3 = f(th + d * k2 / 2), k4 = f(th + d * k3);
        th += d / 6 * (k1 + 2 * k2 + 2 * k3 + k4); } }
    return { x, thEnd: th, thAt, x0, x1 }; },
  beta(V, V0, xt) { const p2 = AM.BN.pair(V, V0, xt); return 2 * AM.BN.half(V, V0, p2[0], p2[1]); }
};

AM.BX = {
  /* 一台盒子的区间算术：u 盒 ∏[ulo_j,uhi_j] ⇒ ln 被积函数的 [min,max]＝[glo,ghi]，并逐坐标传播 z 的区间。
     ±∞ 是合法的中间值（下界 −∞＝这台盒子还没打通深尾），所以坏只做 NaN 与倒区间两种判断。 */
  box(L, nu, ulo, uhi) {
    const n = ulo.length; let glo = 0, ghi = 0, bad = false;
    const zl = new Float64Array(n), zh = new Float64Array(n), gp = new Float64Array(n), tw = new Float64Array(n);
    for (let j = 0; j < n; j++) {
      let mlo = nu[j], mhi = nu[j];
      for (let k = 0; k < j; k++) { const c = L[j][k]; if (!c) continue;                 /* c＝0 时 0·∞＝NaN，必须跳过而不是乘上去 */
        if (c > 0) { mlo += c * zl[k]; mhi += c * zh[k]; } else { mlo += c * zh[k]; mhi += c * zl[k]; } }
      const s = L[j][j], aLo = -mhi / s, aHi = -mlo / s;                                  /* a＝−m/s（s＞0）：m 越大 a 越小 */
      const wLo = AM.RS.lnQ(aHi), wHi = AM.RS.lnQ(aLo);                                   /* lnQ 递减 ⇒ 交叉用端点 */
      if (!(wLo <= wHi)) bad = true;
      gp[j] = wHi === wLo ? 0 : wHi - wLo;
      glo += wLo; ghi += wHi;
      const thi = -Math.log(ulo[j]), tlo = -Math.log(uhi[j]);                             /* u↓ ⇒ t↑；ulo＝0 ⇒ thi＝∞ */
      tw[j] = thi - tlo;
      zl[j] = AM.RS.qFromQ(wHi - tlo); zh[j] = AM.RS.qFromQ(wLo - thi);                   /* lnQ(z_j)＝lnQ(a_j)−t_j，qFromQ 递减 */
    }
    return { glo, ghi, bad, zl, zh, gp, tw };
  },
  /* 切哪一格的三种常识：'u' 最宽 u 边（均匀张量）、't' 最宽 t 程（＝先打通深尾）、'g' 本步区间最宽。
     两把键按字典序比，省得一堆 ∞ 打平时无意识地偏袒下标 0。 */
  pick(b, lo, hi, rule) {
    const n = lo.length;
    const keyOf = j => { const w = hi[j] - lo[j];
      return rule === 'u' ? [w, b.gp[j]] : rule === 't' ? [b.tw[j], w * (1 + b.gp[j])] : [b.gp[j], w]; };
    const better = (a, c) => { if (!c) return true; for (let q = 0; q < 2; q++) if (a[q] !== c[q]) return a[q] > c[q]; return false; };
    let bi = -1, bk = null;
    for (let j = 0; j < n; j++) { if (!(hi[j] - lo[j] > 0)) continue; const k = keyOf(j); if (better(k, bk)) { bk = k; bi = j; } }
    return { j: bi < 0 ? 0 : bi, k: bk || [0, 0] };
  },
  /* 可续跑的机器：run(k) 追加 k 刀，stat() 给认证夹逼与覆盖率。内存是 O(刀数×p)（活着盒子各存两条边）*/
  machine(L, nu, rule) {
    const n = nu.length; rule = rule || 'u';
    const M = {
      rule, n, leaves: [], hp: [], nslice: 0, nbad: 0, nstall: 0, hist: [],
      less: (A, B) => A.wl < B.wl
    };
    const mk = (lo, hi) => { const b = AM.BX.box(L, nu, lo, hi); let v = 0;
      for (let j = 0; j < n; j++) v += Math.log(hi[j] - lo[j]);
      const mlo = b.bad ? -Infinity : v + b.glo, mhi = b.bad ? Infinity : v + b.ghi;       /* 算术一坏就把夹逼撑到最大，绝不悄悄把盒子从账上掉出去 */
      return { lo, hi, glo: b.glo, ghi: b.ghi, bad: b.bad, vln: v, mlo, mhi,
        wl: b.bad ? Infinity : isFinite(mhi) ? mhi + Math.log(-Math.expm1(Math.min(0, mlo - mhi))) : -Infinity, dead: false }; };
    const push = B => { M.leaves.push(B); if (B.wl > -Infinity) {                          /* 宽度为 0 的盒子进夹逼、不进队列 */
        M.hp.push(B); let i = M.hp.length - 1;
        while (i > 0) { const p = (i - 1) >> 1; if (!M.less(M.hp[p], M.hp[i])) break; const t = M.hp[p]; M.hp[p] = M.hp[i]; M.hp[i] = t; i = p; } } };
    const pop = () => { const top = M.hp[0], last = M.hp.pop();
      if (M.hp.length) { M.hp[0] = last; let i = 0;
        for (;;) { const l = 2 * i + 1, r = l + 1; let m = i;
          if (l < M.hp.length && M.less(M.hp[m], M.hp[l])) m = l;
          if (r < M.hp.length && M.less(M.hp[m], M.hp[r])) m = r;
          if (m === i) break; const t = M.hp[m]; M.hp[m] = M.hp[i]; M.hp[i] = t; i = m; } }
      return top; };
    push(mk(new Float64Array(n), new Float64Array(n).fill(1)));
    M.slice = () => {
      if (!M.hp.length) return false;
      const B = pop(), b = AM.BX.box(L, nu, B.lo, B.hi), pj = AM.BX.pick(b, B.lo, B.hi, rule);
      const mid = 0.5 * (B.lo[pj.j] + B.hi[pj.j]);
      if (!(mid > B.lo[pj.j] && mid < B.hi[pj.j])) { M.nstall++; return true; }            /* 这条边切到浮点分辨不出来了：盒子冻结（仍在夹逼的账上），不再进队列 */
      const loA = B.lo, hiA = B.hi.slice(); hiA[pj.j] = mid;
      const loB = B.lo.slice(); loB[pj.j] = mid;
      const A = mk(loA, hiA), C = mk(loB, B.hi);
      if (A.bad || C.bad) M.nbad++;
      B.dead = true; B.lo = B.hi = null;                                                   /* 父母只留下标量账，两条边数组交回给 GC */
      M.nslice++;
      push(A); push(C);
      return true;
    };
    M.run = k => { for (let i = 0; i < k; i++) if (!M.slice()) break; return M; };
    M.stat = () => {
      const ladd = (a, b) => { if (a === -Infinity) return b; if (b === -Infinity) return a;
        const m = a > b ? a : b; return m + Math.log(Math.exp(a - m) + Math.exp(b - m)); };
      let mlo = -Infinity, mhi = -Infinity, cov = -Infinity, cmax = -Infinity, vol = -Infinity, live = 0, slo = 0, shi = 0;
      for (const B of M.leaves) { if (B.dead) continue; live++;
        if (B.mlo > mlo) mlo = B.mlo; if (B.mhi > mhi) mhi = B.mhi;
        vol = ladd(vol, B.vln);                                                            /* 活盒子必须恰好铺满单位立方体：vol＝1 是"没有丢盒子、没有重号盒子"的守恒律 */
        if (isFinite(B.glo)) { cov = ladd(cov, B.vln); if (B.vln > cmax) cmax = B.vln; }    /* 认证覆盖率与其中最大一台的体积：glo 有限要求每个坐标都被切过 ⇒ 体积 ≤ 2^{-p} */
      }
      for (const B of M.leaves) { if (B.dead) continue;
        if (mlo > -Infinity) slo += Math.exp(B.mlo - mlo); if (mhi > -Infinity) shi += Math.exp(B.mhi - mhi); }
      return { live, lo: mlo > -Infinity ? mlo + Math.log(slo) : -Infinity, hi: mhi > -Infinity ? mhi + Math.log(shi) : -Infinity,
        cov, cmax, vol, nslice: M.nslice, nbad: M.nbad, nstall: M.nstall, queue: M.hp.length }; };
    return M;
  }
};

/* ---------- 第 26 章：一个高斯后验的"秩的账"，以及分离变量为什么在这里不合法 ----------
   数据改写了 56 格的后验协方差 Σ＝A⁻¹：改动那部分在**先验度量**里半正定、秩远小于数据行数，
   但它带的是减号。AM.LR 把这几件事变成能逐条对表的数：
     acc(P,m) —— 逐格杠杆（Σ_jj 走两条独立通路：Cholesky 列解 对 Woodbury）、白化收缩矩阵的谱与迹、
                 I−R 的正负支平衡（tr(I−R)＝0 是恒等式，所以"只留正支"必然扔掉与留下等量的谱）、
                 非对角部分 Off(Σ) 的秩（满秩＝Σ 写不成"对角＋低秩"＝SoV 的前提不成立）、R 最小几支（针的谱版本）；
     sov(R,nu,tol) —— 分离变量那台机器本身（保留 β＞tol 的方向、把残差 w 当独立），连同"被丢掉的谱质量"一起交出来，
                      这样它的错处可以在有闭式的地方当场量出来；
     maxPivot(R) —— 22/23/25 章那把静态贪心，顺手记每一步之后剩余块的最大相关（解耦体检）。
   全程用循环取极值：这里的数组长度到 2×10⁵，Math.max.apply 会爆栈。 */
AM.LR = {
  acc(P, m) {
    const p = m.length, vp = m.map(v => P.alpha * v), i12 = vp.map(v => 1 / Math.sqrt(v));
    const Sig = []; for (let j = 0; j < p; j++) { const e = new Float64Array(p); e[j] = 1; Sig.push(Array.from(P.L.solve(e))); }
    const sd = Sig.map((row, j) => Math.sqrt(Math.max(1e-300, row[j])));
    const wood = []; for (let j = 0; j < p; j++) { const f = new Float64Array(p); f[j] = 1; wood.push(AM.RS.postVar(P, f).wood); }
    let levDmax = 0; for (let j = 0; j < p; j++) levDmax = Math.max(levDmax, Math.abs(Sig[j][j] - wood[j]) / Math.max(1e-300, Sig[j][j]));
    const lev = Sig.map((row, j) => 1 - row[j] / vp[j]);
    const R = Sig.map((row, i) => row.map((v, j) => v / sd[i] / sd[j]));
    const G = Sig.map((row, i) => row.map((v, j) => ((i === j ? vp[i] : 0) - v) * i12[i] * i12[j]));
    const ge = AM.jacobi(G, p).values.slice().sort((a, b) => b - a);
    let trG = 0, levSum = 0; for (const v of ge) trG += v; for (const v of lev) levSum += v;
    const B = R.map((row, i) => row.map((v, j) => (i === j ? 1 : 0) - v));
    const be = AM.jacobi(B, p).values.slice().sort((a, b) => a - b);
    let trBal = 0, negB = 0, possB = 0, zeroB = 0;
    for (const v of be) { trBal += v; if (v < -1e-9) negB++; else if (v > 1e-9) possB++; else zeroB++; }
    const off = Sig.map((row, i) => row.map((v, j) => i === j ? 0 : v));
    const oe = AM.jacobi(off, p).values.slice().sort((a, b) => Math.abs(b) - Math.abs(a));
    let rankOff = 0, posOff = 0, negOff = 0; const othr = 1e-8 * Math.abs(oe[0]);
    for (const v of oe) { if (Math.abs(v) > othr) rankOff++; if (v > othr) posOff++; if (v < -othr) negOff++; }
    const re = AM.jacobi(R, p).values.slice().sort((a, b) => a - b);
    let levMin = Infinity, levMax = -Infinity; for (const v of lev) { if (v < levMin) levMin = v; if (v > levMax) levMax = v; }
    return { p, m, sd, vp, mu: P.mu, nu: P.mu.map((v, j) => v / sd[j]), R, lev, levMin, levMax, levSum, A: P.A, P,
      Sig, wood, levDmax, G, ge, trG, rankG: ge.filter(v => v > 1e-6 * Math.max(1e-300, ge[0])).length,
      nG05: ge.filter(v => v > 0.05).length, nG50: ge.filter(v => v > 0.5).length,
      B, be, minB: be[0], maxB: be[p - 1], negB, possB, zeroB, trBal, off, oe, rankOff, posOff, negOff,
      re, rLow: re.slice(0, 6), sqrtLow: re.slice(0, 6).map(v => Math.sqrt(Math.max(0, v))),
      nNeg: P.mu.filter(v => v < 0).length };
  },
  /* 分离变量（Genz 那一类）在这台题目上的样子：R＝I−VβVᵗ，x＝w＋Vk y，k＝V√(I−β)，w 当独立。
     它只在 β≥0（＝R＝"对角−半正定低秩"）时是合法表示；本站的 R 在白化度量里 β 有 52 个负支 ⇒ 表示本身就坏。
     所以这里连同 dropAbs（丢掉的那半边谱质量）一起交出来：tr(I−R)＝0 ⇒ keptSum＝dropAbs 是恒等式。 */
  sov(R, nu, tol) {
    const p = nu.length, B = R.map((row, i) => row.map((v, j) => (i === j ? 1 : 0) - v));
    const e = AM.jacobi(B, p), ord = e.values.map((v, q) => [v, q]).sort((a, b) => b[0] - a[0]);
    tol = tol === undefined ? 1e-6 : tol;
    const keep = ord.filter(x => x[0] > tol), drop = ord.filter(x => x[0] <= tol);
    const r = keep.length, lam = [], V = [];
    for (const x of keep) { lam.push(x[0]); V.push(e.vectors[x[1]]); }
    const s = new Array(p).fill(0), kmat = [];
    for (let j = 0; j < p; j++) { let sq = 0; const row = new Float64Array(Math.max(1, r));
      for (let a = 0; a < r; a++) { sq += V[a][j] * V[a][j]; row[a] = V[a][j] * Math.sqrt(Math.max(0, 1 - lam[a])); }
      s[j] = sq; kmat.push(row); }
    const wv = s.map(x => Math.sqrt(Math.max(1e-300, 1 - x)));
    const VVT = R.map(row => row.map(() => 0));
    for (let a = 0; a < r; a++) for (let i = 0; i < p; i++) for (let j = 0; j < p; j++) VVT[i][j] += V[a][i] * V[a][j];
    let rmax = -Infinity, rmin = Infinity, absR = 0;
    for (let i = 0; i < p; i++) for (let j = 0; j < p; j++) if (i !== j) { const c = -VVT[i][j] / (wv[i] * wv[j]);
      if (c > rmax) rmax = c; if (c < rmin) rmin = c; if (Math.abs(c) > absR) absR = Math.abs(c); }
    let keptSum = 0, dropAbs = 0, dropMax = 0;
    for (const x of keep) keptSum += x[0];
    for (const x of drop) { const a = Math.abs(x[0]); if (a > dropMax) dropMax = a; dropAbs += a; }
    return { p, r, nu, beta: lam, V, s, wv, kmat, rmax, rmin, absR, keptSum, dropN: drop.length, dropAbs, dropMax,
      betas: ord.map(x => x[0]),
      integ(y) { let v = 0; for (let j = 0; j < p; j++) { let c = nu[j];
        for (let a = 0; a < r; a++) c += kmat[j][a] * y[a]; v += AM.RS.lnQ(-c / wv[j]); } return v; } };
  },
  /* 静态贪心（每步挑剩余块对角最大的那一格）顺手记下：每步的主元、以及该步之后剩余块的最大相关 */
  maxPivot(R) {
    const n = R.length, a = R.map(row => row.slice()), used = new Array(n).fill(false), ord = [], d = [], corr = [];
    for (let step = 0; step < n; step++) {
      let bi = 0, bv = -Infinity; for (let i = 0; i < n; i++) if (!used[i] && a[i][i] > bv) { bv = a[i][i]; bi = i; }
      used[bi] = true; ord.push(bi); d.push(Math.sqrt(Math.max(1e-300, bv)));
      for (let i = 0; i < n; i++) if (!used[i]) { const sc = a[i][bi] / a[bi][bi];
        for (let j = 0; j < n; j++) if (!used[j]) a[i][j] -= sc * a[bi][j]; }
      let mo = 0; for (let i = 0; i < n; i++) if (!used[i]) for (let j = i + 1; j < n; j++) if (!used[j]) {
        const c = a[i][j] / Math.sqrt(Math.max(1e-300, a[i][i] * a[j][j])); if (Math.abs(c) > mo) mo = Math.abs(c); }
      corr.push(mo);
    }
    return { ord, d, corr };
  },
  chol(Rs, p) { const L = AM.chol(Rs);
    return Array.from({ length: p }, (v, i) => { const r = new Float64Array(p); for (let j = 0; j <= i; j++) r[j] = L.L[i][j]; return r; }); }
};

/* ---------- 第 27 章：一条递推、三种货币 ----------
   同一件事 P(S≥0)＝Φ_p(ν；R)＝∫_{−∞}^{B_1}φ ∫_{−∞}^{B_2(z)}φ ⋯ ∫_{−∞}^{B_p}φ，B_j＝(ν_j−Σ_{k<j}L_jk z_k)/L_jj，L＝chol(R)。
     · 23 章＝把它当期望抽出来（望远镜连乘 Π Q(a_j)，a_j＝−B_j）；
     · 25 章＝把它当成 (0,1)^p 上的积分做区间二分（两头是定理）；
     · 本章＝把每一层当一维积分求积（给读数与自报误差，不给夹逼）。
   求积那层的写法：∫_{−∞}^{B}φ(z)F(z)dz＝Φ(B)·∫_0^Y exp(B y−y²/2−[lnΦ(B)−lnφ(B)])·F(B−y)dy，y＝B−z。
   把上端质量 Φ(B) 提出去之后核≈归一，深尾的边界层尺度就是 1/|B|（取 Y＝46/|B| ⇒ 被截掉的相对质量 ≤10⁻²⁰），
   所以每一层都是**有限区间上的光滑函数**——这正是求积能在抽样失效的地方继续说话的原因。
   另有两条独立通路专门用来当尺子：`direct`（面板化的朴素高斯求积，既不碰反函数也不碰比值核）与
   `lnPhiInd`（当场把 φ 积出来的 Φ，不用引擎那张 22 章打的表）。 */
AM.QR = {
  _gl: {},
  gl(K) {                                                    /* Golub–Welsch：勒让德三项递推的 Jacobi 矩阵本征 */
    if (this._gl[K]) return this._gl[K];
    const J = []; for (let i = 0; i < K; i++) J.push(new Array(K).fill(0));
    for (let k = 1; k < K; k++) { const b = k / Math.sqrt(4 * k * k - 1); J[k][k - 1] = b; J[k - 1][k] = b; }
    const e = AM.jacobi(J, K);
    return this._gl[K] = { x: e.values, w: e.vectors.map(v => 2 * v[0] * v[0]) };
  },
  SQ2PI: Math.sqrt(2 * Math.PI),
  lnPhiInd(x) {                                              /* 独立的 lnΦ：两条分支都当场求积，互不引用 */
    const r = this.gl(16), c = 1 / this.SQ2PI;
    if (x >= -5) { const A = Math.abs(x), n = Math.max(1, Math.ceil(A)), h = A / n; let s = 0;
      for (let k = 0; k < n; k++) { const mid = (k + 0.5) * h, hw = 0.5 * h; let ps = 0;
        for (let i = 0; i < 16; i++) { const t = mid + hw * r.x[i]; ps += r.w[i] * c * Math.exp(-0.5 * t * t); } s += ps * hw; }
      return Math.log(Math.max(1e-320, x >= 0 ? 0.5 + s : 0.5 - s)); }
    const u = -x, Y = 46 / u, n = Math.max(1, Math.ceil(Y * u / 3)), h = Y / n; let s = 0;   /* Φ(−u)＝φ(u)·∫_0^∞e^{−us−s²/2}ds */
    for (let k = 0; k < n; k++) { const mid = (k + 0.5) * h, hw = 0.5 * h; let ps = 0;
      for (let i = 0; i < 16; i++) { const t = mid + hw * r.x[i]; ps += r.w[i] * Math.exp(-u * t - 0.5 * t * t); } s += ps * hw; }
    return -0.5 * u * u - Math.log(this.SQ2PI) + Math.log(s);
  },
  _tab: null,
  tab() {                                                    /* 由 lnPhiInd 现造一张表（三次拉格朗日插值），页面用"独"那一族走它 */
    if (this._tab) return this._tab;
    const lo = -60, hi = 12, n = 4001, v = new Float64Array(n);
    for (let i = 0; i < n; i++) v[i] = this.lnPhiInd(lo + (hi - lo) * i / (n - 1));
    return this._tab = { lo, hi, n, v };
  },
  lnPhi(x) {                                                 /* 三次拉格朗日插值，结点等距 ⇒ 权重是 t 的三次多项式：
                                                                展开成四条 Horner，不留每次调用都 new 的两个数组
                                                                （抽样通路每个因子调它几次，分配就是墙）。 */
    const T = this.tab(), h = (T.hi - T.lo) / (T.n - 1);
    if (!(x > T.lo + 1e-9) || !(x < T.hi - 1e-9)) return this.lnPhiInd(x);
    const f = (x - T.lo) / h, i = Math.max(1, Math.min(T.n - 3, Math.floor(f))), t = f - i;
    const y0 = T.v[i - 1], y1 = T.v[i], y2 = T.v[i + 1], y3 = T.v[i + 2];
    const t2 = t * t, t3 = t2 * t;                                    /* 结点在 t＝－1,0,1,2 上的四条 Lagrange 基 */
    const c0 = -(t3 - 3 * t2 + 2 * t) / 6, c1 = (t3 - 2 * t2 - t + 2) / 2,
      c2 = -(t3 - t2 - 2 * t) / 2, c3 = (t3 - t) / 6;
    return c0 * y0 + c1 * y1 + c2 * y2 + c3 * y3;
  },
  phi(x) { const l = this.lnPhi(x); return l < -745 ? 0 : Math.exp(l); },
  qLog(lp) {                                                 /* 自己这张 Φ 的反函数，代数是"对数空间"的牛顿：
                                                                解 lnΦ(x)＝lp，导数＝φ/Φ＝exp(lnφ−lnΦ)（逆 Mills 比）。
                                                                为什么不能直接在 Φ 上做牛顿：p＝10⁻³⁰⁰ 时 f＝φ(x)−p 与 d＝φ(x)
                                                                同量级 ⇒ 一步的位移是 O(|x|)（实测把 x 从 －37 甩到 －28 再震荡），
                                                                而旧写法靠"|f|<1e-18"收手，在这档深度其实只走了初值那一步。
                                                                右半边（lp→0⁻）换成 lnQ(x)＝ln(1−e^lp)＝ln(−expm1(lp)) 走同一条
                                                                左尾解再翻符号：直接算 1−e^lp 会把有效位相消掉。
                                                                初值用 Mills 的前两代（x²＝−2(lnp＋ln√(2π)＋ln x)），
                                                                所以牛顿只需 3～4 步——抽样通路每个因子调它几次。 */
    const LB = 0.9189385332046727;                           /* ln√(2π) */
    if (!(lp < 0)) return isFinite(lp) ? 8 : -40;
    let flip = false, tg = lp;
    if (lp > -0.6931471805599453) { const lq = Math.log(-Math.expm1(lp));
      if (!(lq < -0.05)) return 8; flip = true; tg = lq; }
    let x = Math.sqrt(Math.max(4, -2 * (tg + LB)));
    for (let k = 0; k < 2; k++) { const g = -2 * (tg + LB + Math.log(x)); if (!(g > 0)) break; x = Math.sqrt(g); }
    x = -x;
    for (let i = 0; i < 6; i++) { const lx = this.lnPhi(x); if (!isFinite(lx)) break;
      const r = Math.exp(Math.min(700, -0.5 * x * x - LB - lx));      /* φ/Φ，深尾里是 10² 量级的正数 */
      if (!(r > 0)) break; const dx = (lx - tg) / r; x -= dx;
      if (Math.abs(dx) < 1e-14 * Math.max(1, Math.abs(x))) break; }
    return flip ? -x : x;
  },
  qInd(p) {                                                  /* 概率版只是 qLog 的薄皮：不要把 exp/underflow 混进反函数 */
    if (!(p > 0) || !(p < 1)) return p <= 0 ? -40 : 8;
    return this.qLog(Math.log(p));
  },
  /* 比值核逐维自适应求积。o＝{K,tol,cap,budget,ys,force,ind,ms}
     o.ms＝墙钟预算（毫秒）：一页单击能等的毫秒数才是真的上限，叶数不是——
     实测同一笔叶预算在 p＝2 与 p＝16 上差一个数量级（每叶的代价随维数涨）。撞到它就把 OVER 置真。 */
  rec(R, h, o) {
    o = o || {}; const K = o.K || 8, tol = o.tol === undefined ? 1e-6 : o.tol, cap = o.cap === undefined ? 10 : o.cap;
    const budget = o.budget || 2e6, FORCE = !!o.force, YS = o.ys || (B => B < 0 ? Math.min(46 / Math.abs(B), 46) : B + 46);
    const MS = o.ms || Infinity, T0 = Date.now();
    const lnP = o.ind ? (x => this.lnPhi(x)) : (x => AM.RS.lnQ(-x));
    const p = h.length, L = AM.LR.chol(R, p), r1 = this.gl(K), r2 = this.gl(2 * K), HALF = 0.5 * Math.log(2 * Math.PI);
    const ST = { evals: 0, panels: 0, refus: 0, err: 0, maxDepth: 0 }; let OVER = false;
    const self = this;
    function panel(lo, hi, B, lnc, j, z, d) {
      if (d > cap || ST.evals > budget || Date.now() - T0 > MS) { OVER = true; return NaN; }
      const mid = 0.5 * (lo + hi), half = 0.5 * (hi - lo);
      const ev = (r) => { let s = 0;
        for (let i = 0; i < r.x.length; i++) {
          const y = mid + half * r.x[i], lw = B * y - 0.5 * y * y - lnc;
          if (!(lw > -745)) continue;
          z.zz[j] = B - y; s += r.w[i] * Math.exp(lw) * rec(j + 1, z);
          if (ST.evals > budget || Date.now() - T0 > MS) { OVER = true; return s; } }
        return half * s; };
      const a = ev(r1); ST.evals += r1.x.length; if (OVER) return NaN;
      const b = ev(r2); ST.evals += r2.x.length; ST.panels++;
      const ok = Math.abs(a - b) <= tol * Math.max(Math.abs(b), 1e-3);
      if (!ok) ST.refus++;
      if (ok || FORCE) { ST.err += Math.abs(a - b); return b; }
      const l = panel(lo, mid, B, lnc, j, z, d + 1); if (OVER) return NaN;
      const rr = panel(mid, hi, B, lnc, j, z, d + 1); if (OVER) return NaN;
      return l + rr;
    }
    function rec(j, z) {
      if (j >= p) return 1;
      let B = h[j]; for (let k = 0; k < j; k++) B -= L[j][k] * z.zz[k];
      B /= L[j][j];
      const lp = lnP(B);
      if (j === p - 1) { ST.evals++; return lp < -745 ? 0 : Math.exp(lp); }
      if (!(lp > -Infinity)) return 0;
      if (j > ST.maxDepth) ST.maxDepth = j;
      const lnc = lp - (-0.5 * B * B - HALF), Y = YS(B);
      const inner = panel(0, Y, B, lnc, j, z, 0);
      return !(inner >= 0) ? NaN : Math.exp(lp) * inner;
    }
    const v = rec(0, { zz: new Float64Array(p) });
    return { v, ln: v > 0 ? Math.log(v) : NaN, evals: ST.evals, panels: ST.panels, refus: ST.refus, err: ST.err, over: OVER, maxDepth: ST.maxDepth };
  },
  /* 第三方通路：朴素的面板化直接求积——不做比值替换、不用反函数，只解 Φ 与 φ */
  direct(R, h, o) {
    o = o || {}; const K = o.K || 16, N = o.N || 60, lnP = o.ind ? (x => this.lnPhi(x)) : (x => AM.RS.lnQ(-x));
    const p = h.length, L = AM.LR.chol(R, p), r = this.gl(K); let evals = 0;
    const self = this;
    function g(zs, j) {
      let B = h[j]; for (let k = 0; k < j; k++) B -= L[j][k] * zs[k];
      B /= L[j][j];
      if (j === p - 1) { evals++; const lp = lnP(B); return lp < -745 ? 0 : Math.exp(lp); }
      const lo = Math.min(B, -40), s0 = B - lo; let s = 0;
      for (let k = 0; k < N; k++) {
        const a = lo + s0 * k / N, b = lo + s0 * (k + 1) / N, mid = 0.5 * (a + b), hw = 0.5 * (b - a); let ps = 0;
        for (let i = 0; i < K; i++) { const zj = mid + hw * r.x[i];
          ps += r.w[i] * Math.exp(-0.5 * zj * zj) / self.SQ2PI * g((zs[j] = zj, zs), j + 1); }
        s += ps * hw; }
      return s;
    }
    const v = g(new Float64Array(p), 0);
    return { v, ln: v > 0 ? Math.log(v) : NaN, evals };
  },
  /* 23 章那台望远镜连乘，加上诚实的误差棒：分块均值的散布、峰值权重比、n_eff
     o.ms＝墙钟预算（毫秒）：撞钟就停，返回的 n 是**真跑完的条数**（cv 与 max/均值都按这部分算），
     并置 stopped＝true 让页面能印"这一击只买到 n 条"。抽样与维数一样买不起，这条也要当场承认。 */
  mc(R, h, np, seed, o) {
    o = o || {}; const nb = o.nb || 200, ind = !!o.ind, p = h.length, L = AM.LR.chol(R, p), rr = AM.rng(seed);
    const lnP = ind ? (x => this.lnPhi(x)) : (x => AM.RS.lnQ(-x));
    const MS = o.ms || Infinity, T0 = Date.now();
    const blk = Math.max(1, Math.floor(np / nb)); let nbEff = 0, STOPPED = false;
    const bm = new Float64Array(nb), z = new Float64Array(p); let sw = 0, sw2 = 0, wmax = 0;
    for (let b = 0; b < nb; b++) {
      if (Date.now() - T0 > MS) { STOPPED = true; break; }
      let sb = 0;
      for (let t = 0; t < blk; t++) { let v = 0;                      /* z 缓冲按条复用：z[j] 只被同一路的 k<j 读，跨路不残留 */
        for (let j = 0; j < p; j++) { let B = h[j]; for (let k = 0; k < j; k++) B -= L[j][k] * z[k]; B /= L[j][j];
          const w = lnP(B), lu = w + Math.log(rr.u()); v += w;
          /* 从 (−∞,B] 的截断正态里抽：Φ(z)＝e^{lu} ⇒ lnQ(z)＝ln(1−e^{lu})＝log1p(−e^{lu}) */
          z[j] = ind ? this.qLog(lu) : AM.RS.qFromQ(Math.log1p(-Math.exp(Math.min(lu, -1e-16)))); }
        const e = Math.exp(v); sb += e; sw += e; sw2 += e * e; if (e > wmax) wmax = e; }
      bm[b] = sb / blk; nbEff++; }
  const m = sw / (nbEff * blk), sd = Math.sqrt(Math.max(0, sw2 / (nbEff * blk) - m * m));
    let mb = 0; for (let b = 0; b < nbEff; b++) mb += bm[b]; mb /= nbEff;
    let vb = 0; for (let b = 0; b < nbEff; b++) vb += (bm[b] - mb) * (bm[b] - mb);
    const sdBlk = Math.sqrt(vb / Math.max(1, nbEff - 1));
    return { ln: Math.log(m), seN: sd / m / Math.sqrt(nbEff * blk), seB: sdBlk / Math.sqrt(nbEff) / mb,
      cv: sd / m, ratio: wmax / m, neff: sw * sw / Math.max(1e-300, sw2), n: nbEff * blk, stopped: STOPPED, ms: Date.now() - T0 };
  }
};

AM.boot = function () {

  const id = +document.body.dataset.chapter;
  const def = AM.chapters[id];
  if (!def) { document.getElementById('lessonBody').innerHTML = '<p>本章尚未注册。</p>'; return; }
  const $ = s => document.querySelector(s);
  $('#chapterEyebrow').textContent = def.eyebrow || ('第 ' + id + ' 章');
  $('#chapterTitle').textContent = def.title;
  $('#chapterIntro').innerHTML = def.intro;                                    /* 本章导言带 <b> ⇒ 必须 innerHTML；其余六站的导言是纯文本，别照抄这行 */
  $('#demoTitle').textContent = def.demo;
  $('#labCaption').textContent = def.caption;
  $('#lessonBody').innerHTML = def.lesson;

  const ids = Array.from({ length: AM.pages }, (v, c) => c);      /* 全站页号，不是"本页加载到的那几章" ⇒ 每一页都够得着最新章 */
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

document.addEventListener('DOMContentLoaded', AM.boot);
