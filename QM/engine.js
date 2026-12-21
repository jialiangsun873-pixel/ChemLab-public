/* QM Lab 共享引擎：FFT / split-operator 波包 / 虚时传播 / Jacobi 本征解 / 绘图与页面框架 */

const QM = { chapters: {} };

QM.register = function (id, def) { QM.chapters[id] = def; };

/* ---------- 复数 FFT（radix-2，原位） ---------- */
QM.fft = function (re, im, inverse) {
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

/* ---------- 一维波函数：split-operator 实时间 / 虚时传播 ---------- */
QM.Wave = class {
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
    QM.fft(re, im, false);
    for (let i = 0; i < n; i++) {
      const ang = -this.k2[i] * dt / (2 * m);
      const c = Math.cos(ang), s = Math.sin(ang);
      const tr = re[i] * c - im[i] * s; im[i] = re[i] * s + im[i] * c; re[i] = tr;
    }
    QM.fft(re, im, true);
    for (let i = 0; i < n; i++) { const tr = re[i] * vp[i] - im[i] * vq[i]; im[i] = re[i] * vq[i] + im[i] * vp[i]; re[i] = tr; }
  }
  stepImag(dtau, m = 1) {
    const n = this.n;
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.V[i] * dtau / 2); this.re[i] *= f; this.im[i] *= f; }
    QM.fft(this.re, this.im, false);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.k2[i] * dtau / (4 * m)); this.re[i] *= f; this.im[i] *= f; }
    QM.fft(this.re, this.im, true);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.V[i] * dtau / 2); this.re[i] *= f; this.im[i] *= f; }
    QM.fft(this.re, this.im, false);
    for (let i = 0; i < n; i++) { const f = Math.exp(-this.k2[i] * dtau / (4 * m)); this.re[i] *= f; this.im[i] *= f; }
    QM.fft(this.re, this.im, true);
    this.normalize();
  }
  kinetic(m = 1) {
    const re = this.re.slice(), im = this.im.slice();
    QM.fft(re, im, false);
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
  posSpread() {
    const m = this.posMean(); let s = 0;
    for (let i = 0; i < this.n; i++) s += (this.x[i] - m) ** 2 * (this.re[i] ** 2 + this.im[i] ** 2);
    return Math.sqrt(s * this.dx);
  }
  density() { const d = new Float64Array(this.n); for (let i = 0; i < this.n; i++) d[i] = this.re[i] ** 2 + this.im[i] ** 2; return d; }
};

/* ---------- 实对称矩阵 Jacobi 本征解 ---------- */
QM.jacobi = function (A, n) {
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
  return {
    values: order.map(o => o[0]),
    vectors: order.map(o => v.map(row => row[o[1]]))
  };
};

/* ---------- 绘图工具 ---------- */
QM.colors = { cyan: '#55d9ef', purple: '#ac93ff', green: '#79d7a3', amber: '#e0b25a', pink: '#f08fb0', text: '#9eb0ce', axis: '#2b4777', bg: '#050c18' };

QM.frame = function (ctx, W, H, pad) {
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = QM.colors.bg; ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = QM.colors.axis; ctx.lineWidth = 1;
  ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
};

QM.plot = function (ctx, W, H, pad, series, opt = {}) {
  QM.frame(ctx, W, H, pad);
  const iw = W - pad.l - pad.r, ih = H - pad.t - pad.b;
  let xmin = Infinity, xmax = -Infinity;
  for (const line of series) for (const x of line.x) {
    if (Number.isFinite(x)) { xmin = Math.min(xmin, x); xmax = Math.max(xmax, x); }
  }
  const x0 = opt.x0 ?? (Number.isFinite(xmin) ? xmin : 0);
  const x1 = opt.x1 ?? (xmax > x0 ? xmax : x0 + 1);
  let y0 = Infinity, y1 = -Infinity;
  for (const s of series) for (let i = 0; i < s.x.length; i++) {
    if (s.y[i] < y0) y0 = s.y[i]; if (s.y[i] > y1) y1 = s.y[i];
  }
  if (opt.y0 !== undefined) y0 = Math.min(y0, opt.y0);
  if (opt.y1 !== undefined) y1 = Math.max(y1, opt.y1);
  if (!isFinite(y0)) { y0 = -1; y1 = 1; }
  else if (y1 - y0 < 1e-12) { y0 -= 1; y1 += 1; }
  const ym = (y1 - y0) * 0.08; y0 -= ym; y1 += ym;
  const X = x => pad.l + (x - x0) / (x1 - x0) * iw;
  const Y = y => pad.t + (y1 - y) / (y1 - y0) * ih;
  if (typeof window !== 'undefined' && window.chemGraphics && ctx.canvas && ctx.getTransform) {
    return window.chemGraphics.plot(ctx,W,H,pad,series,opt,{X,Y,x0,x1,y0,y1});
  }
  ctx.strokeStyle = '#16263f'; ctx.beginPath();
  ctx.moveTo(pad.l, Y(0)); ctx.lineTo(W - pad.r, Y(0)); ctx.stroke();
  ctx.font = '11px ui-monospace, Consolas, monospace';
  ctx.fillStyle = QM.colors.text; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('max ' + y1.toPrecision(3), pad.l + 4, pad.t + 3);
  ctx.textBaseline = 'bottom'; ctx.fillText('min ' + y0.toPrecision(3), pad.l + 4, H - pad.b - 3);
  for (const s of series) {
    if (s.zero && Math.abs(s.y[0]) > 0) { /* skip empty series */ }
    ctx.strokeStyle = s.color; ctx.lineWidth = s.w || 2;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    for (let i = 0; i < s.x.length; i++) {
      const px = X(s.x[i]), py = Y(s.y[i]);
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }
    ctx.stroke(); ctx.setLineDash([]);
    if (s.fill) {
      ctx.globalAlpha = .14; ctx.fillStyle = s.color; ctx.lineTo(X(s.x[s.x.length - 1]), Y(Math.min(y0, 0))); ctx.lineTo(X(s.x[0]), Y(Math.min(y0, 0))); ctx.closePath(); ctx.fill(); ctx.globalAlpha = 1;
    }
    if (s.label) {
      ctx.fillStyle = s.color; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
      ctx.fillText(s.label, W - pad.r - 6, pad.t + 3 + 14 * (s.row ?? series.indexOf(s)));
    }
  }
  return { X, Y, y0, y1 };
};

QM.markers = function (ctx, X, Y, pts, color) {
  ctx.fillStyle = color;
  for (const p of pts) { ctx.beginPath(); ctx.arc(X(p[0]), Y(p[1]), 4, 0, 7); ctx.fill(); }
};

/* ---------- 历史曲线缓冲 ---------- */
QM.History = class {
  constructor(cap = 400) { this.cap = cap; this.data = []; }
  push(v) { this.data.push(v); if (this.data.length > this.cap) this.data.shift(); }
  series(label, color, row) {
    const x = this.data.map((_, i) => i);
    return { x, y: this.data.slice(), color, label, row, w: 1.6 };
  }
  clear() { this.data = []; }
};

/* ---------- 波函数面板：势能 V、密度 |ψ|²、实部 Reψ ---------- */
QM.drawPsi = function (ctx, W, H, wave, opt = {}) {
  const pad = { l: 34, r: 10, t: 12, b: 22 };
  ctx.clearRect(0, 0, W, H);
  ctx.fillStyle = QM.colors.bg; ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = QM.colors.axis; ctx.strokeRect(pad.l, pad.t, W - pad.l - pad.r, H - pad.t - pad.b);
  const n = wave.n, iw = W - pad.l - pad.r, ih = H - pad.t - pad.b, base = H - pad.b;
  const x0 = wave.x[0], x1 = wave.x[n - 1];
  const X = x => pad.l + (x - x0) / (x1 - x0) * iw;
  let vmax = -Infinity, vmin = Infinity;
  for (let i = 0; i < n; i++) { vmax = Math.max(vmax, wave.V[i]); vmin = Math.min(vmin, wave.V[i]); }
  if (opt.clipV !== undefined) vmax = Math.min(vmax, opt.clipV);
  let dmax = 0, rmax = 1e-12;
  for (let i = 0; i < n; i++) { dmax = Math.max(dmax, wave.re[i] ** 2 + wave.im[i] ** 2); rmax = Math.max(rmax, Math.abs(wave.re[i])); }
  if (vmax - vmin < 1e-12) vmax = vmin + 1;
  if (opt.potential !== false) {
    ctx.strokeStyle = QM.colors.amber; ctx.lineWidth = 1.6; ctx.setLineDash([5, 4]);
    ctx.beginPath();
    for (let i = 0; i < n; i++) {
      const y = base - (wave.V[i] - vmin) / (vmax - vmin) * ih * .92;
      i ? ctx.lineTo(X(wave.x[i]), y) : ctx.moveTo(X(wave.x[i]), y);
    }
    ctx.stroke(); ctx.setLineDash([]);
  }
  ctx.strokeStyle = QM.colors.cyan; ctx.lineWidth = 2;
  ctx.beginPath();
  for (let i = 0; i < n; i++) {
    const y = base - (wave.re[i] ** 2 + wave.im[i] ** 2) / dmax * ih * .8;
    i ? ctx.lineTo(X(wave.x[i]), y) : ctx.moveTo(X(wave.x[i]), y);
  }
  ctx.stroke();
  ctx.globalAlpha = .12; ctx.fillStyle = QM.colors.cyan;
  ctx.lineTo(X(x1), base); ctx.lineTo(X(x0), base); ctx.fill(); ctx.globalAlpha = 1;
  if (opt.re !== false) {
    const mid = base - ih * .42;
    ctx.strokeStyle = QM.colors.purple; ctx.lineWidth = 1.6;
    ctx.beginPath();
    for (let i = 0; i < n; i++) {
      const y = mid - wave.re[i] / rmax * ih * .34;
      i ? ctx.lineTo(X(wave.x[i]), y) : ctx.moveTo(X(wave.x[i]), y);
    }
    ctx.stroke();
  }
  if (opt.extra) {
    ctx.strokeStyle = QM.colors.green; ctx.lineWidth = 1.6; ctx.setLineDash([2, 3]);
    ctx.beginPath();
    for (let i = 0; i < n; i++) {
      const y = base - opt.extra[i] / dmax * ih * .8;
      i ? ctx.lineTo(X(wave.x[i]), y) : ctx.moveTo(X(wave.x[i]), y);
    }
    ctx.stroke(); ctx.setLineDash([]);
  }
  if (opt.vline !== undefined) {
    ctx.strokeStyle = QM.colors.pink; ctx.lineWidth = 1; ctx.setLineDash([4, 4]);
    ctx.beginPath(); ctx.moveTo(X(opt.vline), pad.t); ctx.lineTo(X(opt.vline), base); ctx.stroke(); ctx.setLineDash([]);
  }
  ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  let lg = 0;
  const legend = [];
  if (opt.potential !== false) legend.push(['V(x)', QM.colors.amber]);
  legend.push(['|ψ|²', QM.colors.cyan]);
  if (opt.re !== false) legend.push(['Re ψ', QM.colors.purple]);
  if (opt.extraLabel) legend.push([opt.extraLabel, QM.colors.green]);
  ctx.fillStyle = QM.colors.text; ctx.fillText(x0.toFixed(1), pad.l + 2, base + 4);
  ctx.textAlign = 'right'; ctx.fillText(x1.toFixed(1), W - pad.r - 2, base + 4);
  for (const [t, c] of legend) {
    ctx.fillStyle = c; ctx.textAlign = 'left';
    ctx.fillText(t, W - pad.r - 150 + lg * 52, pad.t + 3); lg++;
  }
};

/* ---------- 页面装配 ---------- */
QM.boot = function () {
  const id = +document.body.dataset.chapter;
  const def = QM.chapters[id];
  if (!def) { document.getElementById('lessonBody').innerHTML = '<p>本章尚未注册。</p>'; return; }
  const $ = s => document.querySelector(s);
  $('#chapterEyebrow').textContent = def.eyebrow || ('第 ' + id + ' 章');
  $('#chapterTitle').textContent = def.title;
  $('#chapterIntro').textContent = def.intro;
  $('#demoTitle').textContent = def.demo;
  $('#labCaption').textContent = def.caption;
  $('#lessonBody').innerHTML = def.lesson;

  const ids = Object.keys(QM.chapters).map(Number).sort((a, b) => a - b);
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
      if (typeof drawAll === 'function') drawAll();
    });
  });

  let sim = null;
  function rebuild() { sim = def.sim(cfg, api); metrics(['—', '—', '—', '—']); statusEl.textContent = '已重置'; if (running) sim.start && sim.start(); }
  const runBtn = $('#runBtn'), stepBtn = $('#stepBtn'), resetBtn = $('#resetBtn'), statusEl = $('#status');
  const metricsEls = [1, 2, 3, 4].map(i => $('#m' + i));
  let running = false;
  const api = {
    metrics, status, cfg,
    running: () => running
  };
  function metrics(vals) { vals.forEach((v, i) => { if (metricsEls[i]) metricsEls[i].textContent = v; }); }
  function status(txt) { statusEl.textContent = txt; }

  rebuild();
  runBtn.addEventListener('click', () => {
    running = !running;
    runBtn.textContent = running ? '⏸ 暂停' : '▶ 运行';
    runBtn.classList.toggle('primary', true);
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

document.addEventListener('DOMContentLoaded', QM.boot);
