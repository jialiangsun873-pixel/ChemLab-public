/* ML Lab 第 0-2 章：拟合能力 ≠ 正确性、三种导数对账、学习势能面与守恒 */

const C = ML.colors;
const PAD = { l: 56, r: 14, t: 14, b: 26 }, CPAD = { l: 52, r: 14, t: 12, b: 18 };
const MACH = 2.220446049250313e-16;      /* 双精度机器精度：差分舍入项 ε/h 的量级来源 */
const HA2CM = 219474.63;                 /* 1 Hartree 对应的波数（cm⁻¹），与 AIMD 站同一常数 */

/* ---------- 公共小工具：Newton 差商插值（第 0 章主角，第 2 章的三次插值也用它） ---------- */
function newtonCoef(xs, ys) {
  const n = xs.length, D = ys.slice();
  for (let j = 1; j < n; j++) for (let i = n - 1; i >= j; i--) D[i] = (D[i] - D[i - 1]) / (xs[i] - xs[i - j]);
  return D;
}
function evalNewton(c, xs, x) {
  let s = c[c.length - 1];
  for (let j = c.length - 2; j >= 0; j--) s = c[j] + (x - xs[j]) * s;
  return s;
}
const rms = a => Math.sqrt(a.reduce((s, v) => s + v * v, 0) / Math.max(1, a.length));
const maxabs = a => a.reduce((m, v) => Math.max(m, Math.abs(v)), 0);
const sci = v => (isFinite(v) ? v.toExponential(2) : '—');
/* 画布窗口有限，而高阶/未收敛的拟合会飞到天上去：把曲线截断在窗口内并注明，
   比让真值曲线被压成一条直线更容易读。数值本身仍按未截断的值报在指标里。 */
const CLAMP = (v, lo, hi) => (v < lo ? lo : v > hi ? hi : v);

/* =========================================================================
   第 0 章 · 门户
   ========================================================================= */
const RUNGE = x => 1 / (1 + 25 * x * x);
function polyDesign(xs, deg) {
  return xs.map(x => { const r = []; for (let k = 0; k <= deg; k++) r.push(Math.pow(x, k)); return r; });
}
function evalPoly(w, x) { let s = 0, p = 1; for (let k = 0; k < w.length; k++) { s += w[k] * p; p *= x; } return s; }
function ridgeResidual(X, y, w, lam) {          /* 正规方程残差 ∞ 范数：‖Xᵀ(Xw−y)+λw‖∞ */
  const p = w.length, r = new Array(p).fill(0);
  for (let s = 0; s < X.length; s++) {
    let pred = 0; for (let i = 0; i < p; i++) pred += X[s][i] * w[i];
    const d = pred - y[s];
    for (let i = 0; i < p; i++) r[i] += X[s][i] * d;
  }
  let m = 0;
  for (let i = 0; i < p; i++) { r[i] += lam * w[i]; m = Math.max(m, Math.abs(r[i])); }
  return m;
}

ML.register(0, {
  eyebrow: '第 0 章 · 门户',
  title: '拟合能力不等于正确性：同一条数据，三种答案',
  intro: '在等距节点上"精确穿过每个数据点"的高次插值，会在区间端点错到真值峰值的 60 倍；而一个带正则的最小二乘解可以一路稳定。科学机器学习的全部纪律来自这一件事：模型能拟合，不代表它正确。本站因此要求每张图旁边都放一个可解析对账的量。',
  demo: '插值 / 岭回归 / 神经网络：同一组节点的三种答案',
  caption: '紫虚线 = 被采样的真函数（Runge 函数 1/(1+25x²)）；粉底点 = 数据节点；青线 = 当前拟合。下侧小图给出逐点误差 |拟合−真值|，注意插值在端点的抬升（Runge 现象）。',
  steps: 6,
  formats: {
    n: v => '节点数 n = ' + Math.round(v),
    deg: v => '基函数阶数 d = ' + Math.round(v),
    lam: v => 'λ = 10^' + v.toFixed(1),
    which: v => ['Newton 插值（穿过所有点）', '岭回归（单项式基 + λ）', '神经网络（tanh 14-14）'][Math.round(v)]
  },
  lesson: `
<h2>这门课解决的不是"能不能拟合"</h2>
<p>分子模拟与量子化学里，机器学习出现在三个位置：把昂贵的电子结构换成便宜的模型（势能面）、把采样的困难交给一个可微的分布（正规化流）、把积分器本身学出来（辛网络）。三处用的是同一套零件——可微模型、可靠梯度、可对账的物理量。所以本站不讲"网络结构谱"，只讲三件事：<b>怎么确定地把导数算对</b>、<b>怎么知道模型学到了而不是记住了</b>、<b>怎么让模型保住物理结构的账</b>。</p>
<h2>第一课：穿过所有点是最危险的做法</h2>
<p>取 Runge 函数 f(x)=1/(1+25x²) 在 [−1,1] 的 n 个等距节点。n−1 次多项式<b>唯一存在且精确穿过所有节点</b>——这是定理，也是灾难的开始：等距节点的高次插值在端点附近被放大（Runge 现象）。实测 n=21 时端点误差达真值峰值的 <b>60 倍</b>，而同一条曲线在区间中央只有 5×10⁻³ 的误差，两端之比 1.3×10⁴。把同一道插值题改用单项式基写成 Vandermonde 方程组 <code>Vc=y</code>，还会撞上第二堵墙：n=21 时解出的系数模到 1.6×10⁶，代回方程的残差 1.2×10⁻⁸——"精确穿过"在浮点里<b>不再成立</b>；用 Newton 差商写法同一道题是 4×10⁻¹¹，n=7 时两者都干净地落在 10⁻¹⁵。四种写法的账本全在下面的四项指标里。</p>
<p>这张图是整门课的引理：<b>拟合精度和拟合方式是两件事</b>。后面每一章都在不同位置重复它——插值没有自由参数所以训练误差恒为 0（第 0 章）、梯度下降的训练损失可以在 5 个点上压到 10⁻⁶（第 0、3 章）、力与能量可以各自拟合得很好却互相不自洽（第 2 章）、归一化流可以把训练样本的对数似然推得比真熵还低（第 5 章）。</p>
<h2>三种拟合，三种"对账方式"</h2>
<ul>
<li><b>插值</b>：无自由参数，训练误差恒为 0，于是没有任何内部指标能告诉你它错了——只能靠<b>解析对照</b>（真函数已知）或节点加密。</li>
<li><b>岭回归</b>：闭式解 <code>w=(XᵀX+λI)⁻¹Xᵀy</code>。它可以自查：把 w 代回正规方程，残差应当到 10⁻¹⁰ 以下（21 点、d=10、λ=10⁻⁶ 实测 1.7×10⁻¹³）。同一批节点下它的端点误差 0.12，比 20 阶插值的 59.8 小 500 倍——基函数还是那些基函数，只是不再要求穿过点。</li>
<li><b>神经网络</b>：只有迭代解。实测 600 轮后：5 个节点、253 个参数，训练 MSE 到 10⁻²⁸ 而域内最大误差仍有 0.40；换成 21 个节点，同一网络只能压到 10⁻⁵。训练误差在这里<b>不是</b>质量指标——第 3 章用学习曲线把这句话变成数字。</li>
</ul>
<h2>本站的规矩</h2>
<p>没有外部库：求解器、自动微分、反向传播、Adam、流模型全部自己写，每一章的每个数字都要有一个解析锚或独立实现来对账——差分要按 h² 收敛，两套自动微分实现要互相吻合到 10⁻¹⁵，学出来的势跑分子动力学要给出二阶的能量漂移。数字不吻合就先怀疑代码，其次怀疑物理，最后才怀疑教科书：姊妹站已经发现过教科书写错的守恒量（见 <a href="../AIMD/chapter-05.html">AIMD 站第 5 章</a>）。</p>
<h2>五站关系</h2>
<p>数据从哪来：<a href="../QM/index.html">QM Lab</a> 的 H₂⁺ Minimal-LCAO 解析面与 <a href="../AIMD/index.html">AIMD Lab</a> 的 Born-Oppenheimer 动力学——本站第 2 章学的就是同一条 Morse 型势能面，并把 AIMD 站的 Verlet 环原样搬过来，只把"精确力"换成"学习力"。<a href="../TN/index.html">TN Lab</a> 从纠缠一侧压缩 Hilbert 空间，本站从数据一侧压缩函数；两者回答的是同一个问题："用多少个数才能装下这个物理"。采样一侧见 <a href="../MD/index.html">MD Lab</a>。</p>`,
  sim(cfg) {
    let kind = 0, xs = [], ys = [], coef = null, w = null, net = null, mono = null, epochs = 0;
    const hist = new ML.History(300);
    const grid = ML.linspace(-1, 1, 401);
    function build() {
      kind = Math.round(cfg.which);
      const n = Math.round(cfg.n);
      xs = []; ys = [];
      for (let i = 0; i < n; i++) { const x = -1 + 2 * i / (n - 1); xs.push(x); ys.push(RUNGE(x)); }
      coef = newtonCoef(xs, ys);
      w = ML.ridge(polyDesign(xs, Math.round(cfg.deg)), ys, Math.pow(10, cfg.lam));
      net = new ML.MLP([1, 14, 14, 1], 11);
      epochs = 0; hist.clear();
      /* 同一道插值题的单项式写法：V c = y（方阵），看它在浮点里还剩多少"精确" */
      const A = xs.map(x => { const r = []; for (let k = 0; k < n; k++) r.push(Math.pow(x, k)); return r; });
      const c = ML.solve(A, ys.slice());
      let res = 0;
      for (let i = 0; i < n; i++) { let p = 0; for (let k = 0; k < n; k++) p += A[i][k] * c[k]; res = Math.max(res, Math.abs(p - ys[i])); }
      mono = { c, res, nrm: maxabs(c) };
    }
    function pred(x) {
      if (kind === 0) return evalNewton(coef, xs, x);
      if (kind === 1) return evalPoly(w, x);
      return net.predict([x])[0];
    }
    build();
    return {
      set() { build(); },
      step() {
        if (kind !== 2) return;
        const batch = xs.map(x => [x]);
        for (let k = 0; k < 10; k++) { hist.push(net.fit(batch, x => [RUNGE(x[0])], 0.02)); epochs++; }
      },
      draw(ctx, W, H) {
        const tru = grid.map(RUNGE), fit = grid.map(x => CLAMP(pred(x), -0.3, 1.15));
        const g = ML.plot(ctx, W, H, PAD, [
          { x: grid, y: tru, color: C.purple, w: 1.8, dash: [6, 4], label: '真函数 1/(1+25x²)', row: 0 },
          { x: grid, y: fit, color: C.cyan, w: 2.6, label: ['Newton 插值', '岭回归', 'MLP'][kind] + '（出窗部分截断）', row: 1 }
        ], { x0: -1, x1: 1, y0: -0.3, y1: 1.15, xlabel: 'x' });
        ML.dots(ctx, g.X, g.Y, xs.map((x, i) => [x, ys[i]]), C.pink, 3.6);
        ctx.fillStyle = C.pink; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
        ctx.fillText('数据节点 ' + xs.length + ' 个（等距）', W - PAD.r - 6, PAD.t + 31);
      },
      chart(ctx, W, H) {
        const err = grid.map(x => Math.abs(pred(x) - RUNGE(x)));
        ML.plot(ctx, W, H, CPAD, [
          { x: grid, y: err, color: C.amber, w: 1.8, label: '|拟合 − 真值| 逐点误差（对数下界 1e-16）', row: 0 }
        ], { x0: -1, x1: 1, xaxis: true, xlabel: 'x' });
      },
      metrics() {
        const emax = maxabs(grid.map(x => pred(x) - RUNGE(x)));
        const ecen = maxabs(grid.filter(x => Math.abs(x) < 0.25).map(x => pred(x) - RUNGE(x)));
        let a;
        if (kind === 0) a = 'Newton 写法穿点残差 ' + sci(maxabs(xs.map((x, i) => evalNewton(coef, xs, x) - ys[i]))) + ' · 训练误差恒为 0';
        else if (kind === 1) a = '正规方程残差 ' + sci(ridgeResidual(polyDesign(xs, Math.round(cfg.deg)), ys, w, Math.pow(10, cfg.lam)));
        else a = '第 ' + epochs + ' 轮 · 训练 MSE ' + sci(hist.data.length ? hist.data[hist.data.length - 1] : NaN);
        const pars = kind === 0 ? xs.length : (kind === 1 ? Math.round(cfg.deg) + 1 : net.params());
        return [
          ['插值', '岭回归 d=' + Math.round(cfg.deg) + ' λ=10^' + cfg.lam.toFixed(1), 'MLP 14-14'][kind] + ' · 参数 ' + pars + ' 个',
          a,
          '端点最大误差 ' + sci(emax) + ' · 中心区 |x|<0.25 误差 ' + sci(ecen) + '（真值峰值 1，比值 ' + (emax / Math.max(ecen, 1e-18)).toPrecision(3) + '）',
          kind === 0 ? '同一道插值题写成 V c=y：残差 ' + sci(mono.res) + ' · ‖c‖∞ = ' + mono.nrm.toPrecision(3)
            : kind === 1 ? '‖w‖₂ = ' + Math.sqrt(w.reduce((s, v) => s + v * v, 0)).toPrecision(3) + ' · max|cₖ| = ' + maxabs(w).toPrecision(3) + '（λ 正则住的量）'
              : '过参数化：' + xs.length + ' 个点 / ' + net.params() + ' 个参数，训练 MSE 可以一路压到 1e-6'
        ];
      }
    };
  }
});

/* =========================================================================
   第 1 章 · 三种导数对账
   ========================================================================= */

/* 同一个程序、三种跑法：Raw（只要值）/ Dual（前向模式）/ TNum（反向模式磁带）。
   三者接口相同：add/sub/mul/div/exp/log/sin/tanh/pow，构造签名 (值, 种子)。 */
class Raw {
  constructor(v, d) { this.v = v; void d; }
  add(o) { return new Raw(this.v + o.v); } sub(o) { return new Raw(this.v - o.v); }
  mul(o) { return new Raw(this.v * o.v); } div(o) { return new Raw(this.v / o.v); }
  exp() { return new Raw(Math.exp(this.v)); } log() { return new Raw(Math.log(this.v)); }
  sin() { return new Raw(Math.sin(this.v)); } tanh() { return new Raw(Math.tanh(this.v)); }
  pow(n) { return new Raw(Math.pow(this.v, n)); }
}
let CURTAPE = null;                              /* 反向模式下当前使用的磁带 */
class TNum {
  constructor(v, d) { this.i = CURTAPE.input(v); void d; }
  static node(i) { const n = Object.create(TNum.prototype); n.i = i; n.t = CURTAPE; return n; }
  add(o) { return TNum.node(CURTAPE.add(this.i, o.i)); } sub(o) { return TNum.node(CURTAPE.sub(this.i, o.i)); }
  mul(o) { return TNum.node(CURTAPE.mul(this.i, o.i)); } div(o) { return TNum.node(CURTAPE.div(this.i, o.i)); }
  exp() { return TNum.node(CURTAPE.exp(this.i)); } log() { return TNum.node(CURTAPE.log(this.i)); }
  sin() { return TNum.node(CURTAPE.sin(this.i)); } tanh() { return TNum.node(CURTAPE.tanh(this.i)); }
  pow(n) { return TNum.node(CURTAPE.pow(this.i, n)); }
}
const PROGS = [
  {
    name: 'sin(e^{x²})·tanh(x) − ln(1+x²)/2',
    f: (K, x) => {
      const X = new K(x, 1), x2 = X.mul(X), one = new K(1, 0), half = new K(0.5, 0);
      return x2.exp().sin().mul(X.tanh()).sub(half.mul(one.add(x2).log()));
    }
  }
];
function fwdDeriv(x) { return PROGS[0].f(ML.Dual, x).d; }
function tapeDeriv(x) {
  const t = new ML.Tape(); CURTAPE = t;
  const y = PROGS[0].f(TNum, x); CURTAPE = null;
  t.back(y.i); return t.grad(0);                /* 节点 0 就是那个输入 */
}
/* 把 MLP 的前向计算图在磁带上重放一遍：与手写的 predict1 完全独立的第二实现 */
function mlpTape(net, x) {
  const t = new ML.Tape();
  const xn = t.input(x);
  let a = [xn];
  for (let l = 0; l < net.nl(); l++) {
    const ni = net.sizes[l], no = net.sizes[l + 1], out = [];
    for (let o = 0; o < no; o++) {
      let z = t.input(net.B[l][o]);
      for (let i = 0; i < ni; i++) z = t.add(z, t.mul(a[i], t.input(net.W[l][i * no + o])));
      out.push(l === net.nl() - 1 ? z : t.tanh(z));
    }
    a = out;
  }
  t.back(a[0]);
  return [t.v[a[0]].v, t.grad(xn)];
}
/* 平面流 NLL 的前向模式版本（对偶数），与磁带版互相咬合 */
function planarNllDual(P, z) {
  const D = v => new ML.Dual(v, 0);
  const s = D(0.5).mul(P[0].tanh()), w = D(0.5).mul(P[1].tanh());
  const sh = w.mul(z).add(P[2]).tanh();
  const x = z.add(s.mul(sh));
  const der = D(1).add(s.mul(w).mul(D(1).sub(sh.mul(sh))));
  return x.mul(x).mul(D(0.5)).add(D(0.5 * Math.log(2 * Math.PI))).sub(der.log());
}
const FLOWP = [0.9, -1.4, 0.35];
function flowNll(z) {                            /* 只用值 */
  const t = new ML.Tape(), P = FLOWP.map(p => t.input(p)), zz = t.input(z);
  return t.v[ML.planarNll(t, P, zz)].v;
}

ML.register(1, {
  eyebrow: '第 1 章 · 自动微分',
  title: '三种导数对账：差分按 h² 收敛，自动微分到机器精度',
  intro: '反向模式一次遍历拿到全部参数的梯度，代价与参数量无关；前向模式要为每个输入各传播一次；中心差分看着最省事，却背着 h² 截断误差与 ε/h 舍入误差两项，最优步长在 10⁻⁵ 附近就到底。本章用同一个函数、三套独立实现，把这三句话全部量出来。',
  demo: '差分 / 前向模式 / 反向模式：逐点导数与 h 收敛曲线',
  caption: '上图：导数三条曲线（磁带反向实线、对偶数前向虚线与之重合，中心差分随 h 偏离）。下图：log-log 上差分的相对误差随 h 的变化——大 h 端斜率 +2（截断主导），小 h 端斜率 −1（舍入主导），谷底就是能取到的最好精度。',
  steps: 1,
  formats: {
    which: v => ['标量复合函数（含 log/tanh/exp 嵌套）', 'MLP 回归网络（1-12-12-1）', '平面流 −log p(z)（3 参数）'][Math.round(v)],
    hexp: v => 'h = 10^' + v.toFixed(1)
  },
  lesson: `
<h2>为什么这门课从导数开始</h2>
<p>科学机器学习里所有"学习"都是一句话：让某个标量损失对几十万到几百万个参数求梯度，然后往前走一小步。梯度算错一次，训练不会报错，只会安静地学出一个不像物理的东西。所以本站把导数放在势能面之前，并且要求<b>三种实现互相咬合</b>：手写差分、前向模式（对偶数：给每个数带一个影子导数，一遍前向传播）、反向模式（磁带：先记下计算图，再从损失倒着走一遍）。</p>
<h2>差分的两项误差，一个 U 形</h2>
<p>中心差分 <code>(f(x+h)−f(x−h))/(2h)</code> 的误差是 <code>f‴(x)h²/6 + ε·|f(x)|/(h·|f′(x)|)</code>：前者随 h 变小二次下降，后者随 h 变小反比上升。在 log-log 图上这是一条 U 形曲线，<b>大 h 端斜率 +2、小 h 端斜率 −1</b>（实测 1.99 与 −1.05）。谷底在 <code>h* ≈ 10⁻⁶·⁵</code>（本站三种情形实测 10⁻⁵·⁵ ~ 10⁻⁶·⁵），能达到的最好相对精度约 <code>10⁻¹⁰ ~ 10⁻¹¹</code>，与理论值 ε<sup>2/3</sup> 同量级。<b>差分永远达不到机器精度</b>，所以它是校验工具，不是生产工具。本站后面凡是出现"数值梯度"，都要先问一句：你的 h 是多少，误差地板在哪。</p>
<h2>前向与反向：代价对账</h2>
<p>链式法则有两种组织方式。前向模式给每个中间变量配一个导数，一次传播得到"对<b>一个输入</b>"的导数；要拿 P 个参数的梯度就得传播 P 次。反向模式先存计算图，从损失倒推，<b>一次</b>遍历得到对全部中间变量的伴随量，代价与参数量无关。反过来，输入少输出多时前向完胜。第 4 章算学习映射的 Jacobian 行列式时两种模式都要用：那里是 2 输入 2 输出，谁也不占便宜，于是可以省掉磁带、只用对偶数。</p>
<h2>本章的对账表</h2>
<ul>
<li>对偶数 vs 磁带：两套完全独立的实现，同一个函数同一个点，max|Δ| 应在 10⁻¹⁴ 量级（浮点重组顺序不同造成的噪声）。</li>
<li>差分：随 h 走出 U 形，两支斜率实测报在指标里，理论值 +2（大 h）与 −1（小 h）。</li>
<li>参数梯度：自动微分 vs 逐参数中心差分。P=193 的 MLP 与 P=3 的流都能咬到 10⁻¹⁰ ——比差分的地板还好，因为这里的"差分"用的就是被检验的那个精度量级；剩下的是差分的地板，不是 AD 的错。</li>
<li>代价：把"需要几次传播"当成账本，而不是当成 wall-clock：浏览器里的计时不稳定，运算次数才是可复现的量。</li>
</ul>
<h2>与相邻站的联系</h2>
<p><a href="../AIMD/chapter-03.html">AIMD 站第 3 章</a> 里 Hellmann-Feynman 力、完整导数与数值梯度是同样三本账——那一站的"三种力"就是本站"三种导数"在电子结构尺度上的样子，其中 Pulay 项正是"你微分了一个你没写全的依赖"造成的。<a href="../TN/chapter-02.html">TN 站第 2 章</a> 用 Eckart–Young 定理给截断误差一个上界，本章用同样的思路给差分误差一个上界。</p>`,
  sim(cfg) {
    let kind = 0, h = 1e-3;
    const net = new ML.MLP([1, 12, 12, 1], 23);
    const tgt = x => Math.sin(1.7 * x) + 0.3 * x * x;
    for (let k = 0; k < 1200; k++) net.fit(ML.linspace(-2, 2, 25).map(x => [x]), x => [tgt(x[0])], 0.01);
    const grid = ML.linspace(-1.9, 1.9, 200);

    /* 统一接口：返回 [函数值, 反向模式导数, 前向模式导数, 差分导数] */
    function tri(x, hh) {
      if (kind === 0) return [PROGS[0].f(Raw, x).v, tapeDeriv(x), fwdDeriv(x), ML.fd(t => PROGS[0].f(Raw, t).v, x, hh)];
      if (kind === 1) {
        const p = net.predict1(x), mt = mlpTape(net, x);
        return [p[0], p[1], mt[1], ML.fd(t => net.predict([t])[0], x, hh)];
      }
      const t = new ML.Tape(), P = FLOWP.map(p => t.input(p)), zz = t.input(x);
      const L = ML.planarNll(t, P, zz); t.back(L);
      const d = planarNllDual(FLOWP.map(p => new ML.Dual(p, 0)), new ML.Dual(x, 1));
      return [t.v[L].v, t.grad(zz), d.d, ML.fd(flowNll, x, hh)];
    }
    /* 参数梯度：AD vs 逐参数中心差分 */
    function paramCheck() {
      if (kind === 0) return { P: 0, err: 0 };
      if (kind === 1) {
        const flat = [];
        for (let l = 0; l < net.nl(); l++) {
          for (let i = 0; i < net.W[l].length; i++) flat.push([l, 'W', i]);
          for (let o = 0; o < net.B[l].length; o++) flat.push([l, 'B', o]);
        }
        const pts = grid.slice(0, 20);
        const loss = () => pts.reduce((s, x) => s + 0.5 * (net.predict([x])[0] - tgt(x)) ** 2, 0);
        net.gW = net.W.map(W => new Float64Array(W.length)); net.gB = net.B.map(B => new Float64Array(B.length));
        for (const x of pts) { const { A, Z } = net.forward([x]); net._back(A, Z, [A[A.length - 1][0] - tgt(x)]); }
        let err = 0; const hd = 1e-6;
        for (const [l, k, i] of flat) {
          const arr = k === 'W' ? net.W[l] : net.B[l], save = arr[i], ad = (k === 'W' ? net.gW[l] : net.gB[l])[i];
          arr[i] = save + hd; const up = loss(); arr[i] = save - hd; const dn = loss(); arr[i] = save;
          err = Math.max(err, Math.abs((up - dn) / (2 * hd) - ad));
        }
        return { P: flat.length, err };
      }
      const t = new ML.Tape(), zz = t.input(0.7), nid = FLOWP.map(p => t.input(p));
      const L = ML.planarNll(t, nid, zz); t.back(L);
      let err = 0; const hd = 1e-6;
      for (let j = 0; j < FLOWP.length; j++) {
        const up = FLOWP.slice(), dn = FLOWP.slice(); up[j] += hd; dn[j] -= hd;
        err = Math.max(err, Math.abs((flowNllArr(up, 0.7) - flowNllArr(dn, 0.7)) / (2 * hd) - t.grad(nid[j])));
      }
      return { P: FLOWP.length, err };
    }
    /* h 扫描：log-log 的 U 形与两支斜率（小 h = 舍入主导，大 h = 截断主导） */
    function sweep() {
      const hs = [], errs = [];
      for (let e = -12; e <= -1.5; e += 0.5) {
        hs.push(e);
        let num = 0, den = 0;
        for (const x of [0.4, 1.1, -1.5]) {
          const r = tri(x, Math.pow(10, e));
          num = Math.max(num, Math.abs(r[3] - r[1])); den = Math.max(den, Math.abs(r[1]));
        }
        errs.push(Math.max(1e-19, num / Math.max(den, 1e-30)));
      }
      let bestI = 0;
      for (let i = 0; i < errs.length; i++) if (errs[i] < errs[bestI]) bestI = i;
      const slope = (i, j) => (Math.log10(errs[j]) - Math.log10(errs[i])) / (hs[j] - hs[i]);
      const sRound = slope(0, 4), sTrunc = slope(errs.length - 5, errs.length - 1);
      return { hs, errs, best: hs[bestI], bestErr: errs[bestI], sRound, sTrunc, iTrunc: errs.length - 5 };
    }
    let sw = sweep();
    function build() { kind = Math.round(cfg.which); h = Math.pow(10, cfg.hexp); sw = sweep(); }
    build();
    return {
      set() { build(); },
      step() { },
      draw(ctx, W, H) {
        const y = [], dBack = [], dFwd = [], dFd = [];
        for (const x of grid) { const r = tri(x, h); y.push(r[0]); dBack.push(r[1]); dFwd.push(r[2]); dFd.push(r[3]); }
        ML.plot(ctx, W, H, PAD, [
          { x: grid, y: dBack, color: C.cyan, w: 2.8, label: 'd/dx 反向模式（磁带 / 手写反传）', row: 0 },
          { x: grid, y: dFwd, color: C.purple, w: 1.4, dash: [5, 4], label: 'd/dx 前向模式（对偶数）· 与青线重合', row: 1 },
          { x: grid, y: dFd, color: C.amber, w: 1.6, dash: [2, 3], label: 'd/dx 中心差分 h=' + h.toExponential(1), row: 2 },
          { x: grid, y: y, color: C.green, w: 1.1, dash: [1, 3], label: '函数本身（同轴对照）', row: 3 }
        ], { x0: grid[0], x1: grid[grid.length - 1], xaxis: true, xlabel: 'x' });
      },
      chart(ctx, W, H) {
        const le = sw.errs.map(v => Math.log10(v));
        const i0 = sw.iTrunc, i1 = le.length - 1;
        ML.plot(ctx, W, H, CPAD, [
          { x: sw.hs, y: le, color: C.pink, w: 2.4, label: 'log₁₀ 相对误差（差分 vs 反向）', row: 0 },
          { x: [sw.hs[i0], sw.hs[i1]], y: [le[i0], le[i0] + sw.sTrunc * (sw.hs[i1] - sw.hs[i0])], color: C.text, w: 1.2, dash: [4, 4], label: '大 h 支斜率 ' + sw.sTrunc.toFixed(2) + '（理论 +2）· 小 h 支 ' + sw.sRound.toFixed(2) + '（理论 −1）', row: 1 }
        ], { x0: -12, x1: -1.5, xaxis: true, xlabel: 'log₁₀ h（左 = 舍入主导 ε/h · 右 = 截断主导 f‴h²/6）' });
      },
      metrics() {
        let ad = 0, fd = 0;
        for (const x of grid) { const r = tri(x, h); ad = Math.max(ad, Math.abs(r[2] - r[1])); fd = Math.max(fd, Math.abs(r[3] - r[1])); }
        const pc = paramCheck();
        return [
          '情形：' + ['标量复合函数', 'MLP 回归', '平面流 NLL'][kind] + ' · h = ' + h.toExponential(1),
          '前向 vs 反向 max|Δ| = ' + sci(ad) + (ad < 1e-12 ? '（两套独立实现咬合）' : '（不该大于 1e-12！）'),
          '差分 max|Δ| = ' + sci(fd) + ' · 谷底 h* = 10^' + sw.best.toFixed(1) + ' 相对误差 ' + sci(sw.bestErr) + ' · 小 h 支 ' + sw.sRound.toFixed(2) + ' / 大 h 支 ' + sw.sTrunc.toFixed(2),
          pc.P ? '参数梯度 AD vs 差分：P=' + pc.P + ' max|Δ| = ' + sci(pc.err) + ' · 反向 1 次传播 vs 前向 ' + pc.P + ' 次' : '单输入函数：P=0，前向/反向各 1 次传播'
        ];
      }
    };
  }
});
function flowNllArr(P, z) {
  const t = new ML.Tape(), zz = t.input(z);
  return t.v[ML.planarNll(t, P.map(p => t.input(p)), zz)].v;
}

/* =========================================================================
   第 2 章 · 学势能面：谁给力，谁给能量
   ========================================================================= */
const H2 = { De: 0.1745, a: 1.0289, Re: 1.401, mu: 918.076 };
const Vtrue = ML.morse(H2.De, H2.a, H2.Re);
const Ftrue = q => -2 * H2.De * H2.a * (1 - Math.exp(-H2.a * (q - H2.Re))) * Math.exp(-H2.a * (q - H2.Re));
/* 等距网格上的三次插值：给 V 值同时给出与之一致的 dV/dq（Newton 差商求导） */
function cubicField(qs, vs) {
  const h = qs[1] - qs[0], n = qs.length, cache = new Map();
  return q => {
    let i = Math.floor((q - qs[0]) / h); i = Math.max(0, Math.min(n - 4, i));
    if (!cache.has(i)) {
      const o = [qs[i], qs[i + 1], qs[i + 2], qs[i + 3]];
      cache.set(i, { o, c: newtonCoef(o, vs.slice(i, i + 4)) });
    }
    const cl = cache.get(i), a0 = q - cl.o[0], a1 = q - cl.o[1], a2 = q - cl.o[2], c = cl.c;
    return [c[0] + a0 * (c[1] + a1 * (c[2] + a2 * c[3])),
    c[1] + c[2] * (a1 + a0) + c[3] * (a1 * a2 + a0 * a2 + a0 * a1)];
  };
}
/* velocity Verlet：与 AIMD 站第 0 章同一个环，只是力来自模型 */
function verlet(V, F, q0, p0, m, dt, nstep) {
  let q = q0, p = p0, f = F(q); const E = [];
  for (let i = 0; i < nstep; i++) {
    p += 0.5 * dt * f; q += dt * p / m; f = F(q); p += 0.5 * dt * f;
    E.push(0.5 * p * p / m + V(q));
  }
  return E;
}
const driftOf = E => { let lo = Infinity, hi = -Infinity; for (const e of E) { if (e < lo) lo = e; if (e > hi) hi = e; } return (hi - lo) / Math.max(1e-12, Math.abs(E[0])); };

ML.register(2, {
  eyebrow: '第 2 章 · 学习势能面',
  title: '力 = −dV/dq：拟合能量还是拟合梯度，MD 会替你回答',
  intro: '生产级机器学习势无一例外地"拟合能量、解析微分得力"。本章把四种做法放进同一个 Verlet 环：能量网+解析力、力网+积分能量、精确面对照、以及"两个独立网络各拟合一份"的错误做法。判据不是拟合精度，而是能量漂移随 dt 的缩放比——自洽的构造给 4，不自洽的给 1。',
  demo: '学出来的 Morse 面：拟合、自洽残差与 MD 能量漂移',
  caption: '上图：紫虚线 = 精确 Morse（H₂ 参数），青线 = 当前构造给出的 V(q)，粉点 = 带噪训练数据。下图：dt 与 dt/2 两条能量轨迹的 |E(t)−E(0)| 对数曲线——自洽时两条线的幅度差 4 倍，非保守时几乎重叠。',
  steps: 10,
  formats: {
    which: v => ['学能量，力 = −dV/dq（解析微分）', '学力，能量 = −∫F dq（数值求积）', '精确 Morse（不学，对照组）', '两个独立网络：V 与 F 各自拟合'][Math.round(v)],
    N: v => '数据点 ' + Math.round(v) + ' 个',
    sig: v => '噪声 σ = 10^' + v.toFixed(1) + ' Ha',
    dt: v => 'dt = ' + Math.round(v) + ' a.u.（ω·dt = ' + (0.02006 * Math.round(v)).toFixed(3) + '）'
  },
  lesson: `
<h2>问题的形状</h2>
<p>分子动力学每一步要两样东西：势能 V 和作用在核上的力 F。真实电子结构主要给 V（严格说还有 Pulay 项，见 <a href="../AIMD/chapter-03.html">AIMD 第 3 章</a>），力要靠微分。机器学习势同理：网络输出能量，力由反向模式自动微分给出——这是<b>解析一致</b>的，微分算子作用在网络本身上，误差到机器量级。反过来"网络出力、能量靠积分"也自洽，但会掉到求积精度；而"能量与力各用一个网络拟合"没有任何理由自洽，等于凭空造了一个非保守力场。</p>
<h2>为什么非保守力场会被 MD 当场抓获</h2>
<p>Verlet 的守恒性建立在"力是某个光滑函数的梯度"之上。若 V̂ 与 F̂ 不自洽，沿闭合轨道一周外力做的功 ∮F̂·dq ≠ 0，每个周期注入固定量的能量——它<b>不随 dt 缩小</b>。反之只要场保守，辛积分器的能量峰峰漂移按二阶缩放：dt 减半、漂移除以 4（<a href="../AIMD/chapter-00.html">AIMD 第 0 章</a> 里这是 (ωdt/3)²/4 的直接推论）。所以本章的主指标不是 RMSE，而是 <code>漂移(dt)/漂移(dt/2)</code>。</p>
<h2>数据是带噪的，这一步很重要</h2>
<p>σ 滑块模拟电子结构噪声（SCF 收敛阈值、数值梯度步长）。收敛后的实测账本（24 点、1200 轮）：只拟合能量时能量 RMSE 4.8×10⁻⁴ Ha、力 RMSE 3.9×10⁻³ Ha/bohr——<b>微分把误差放大了 8 倍</b>，这就是"力是能量的一阶导数"的代价。把 σ 从 10⁻⁵ 拉到 10⁻² Ha，能量 RMSE 涨到 3.5×10⁻³（7 倍），力 RMSE 只涨到 5.8×10⁻³（1.5 倍）：网络本身光滑，高频噪声大部分被参数化滤掉了。反过来"拟合力"的做法直接把损失压在力上：同一批数据、同样轮数，力 RMSE 2.2×10⁻³（比能量法的 3.9×10⁻³ 好 1.7 倍），代价是自洽残差从 4×10⁻¹¹ 掉到 1.6×10⁻⁶——求积与插值的地板。两种做法都能跑 MD（比值都是 4），但它们的<b>误差预算住在不同的地方</b>；能量法还额外要求能量数据定零点（力只能定到常数）。这正是 <a href="../AIMD/chapter-04.html">AIMD 第 4 章</a>"拟合面 vs 逐点求解"权衡的微观版本。</p>
<h2>体检表（收敛 1200 轮后实测）</h2>
<ul>
<li>自洽残差 <code>max|F + (V(q+h)−V(q−h))/2h|</code>，h=10⁻⁵：能量法 4×10⁻¹¹、力法 1.6×10⁻⁶、两个独立网络 <b>2.4×10⁻²</b>。注意差分本身有 10⁻¹¹ 的地板（第 1 章的 U 形谷底），那不是模型的错。</li>
<li>能量漂移比值：能量法 4.09、力法 4.06、精确面对照 4.05，两个独立网络 <b>1.5</b>。训练越充分、两个网络越接近同一个场，比值就越往 4 靠——但它永远不会到 4，除非你把构造改成自洽的那种。</li>
<li>对照组（精确 Morse）：ω = a√(2Dₑ/μ) = 0.0201 a.u. ⇒ 4403 cm⁻¹，真实 H₂ 基频 4401 cm⁻¹。学出来的面若在这个频率上偏 1% 以上，说明小振幅区就没学好。</li>
<li>ω·dt 必须 ≪ 1：dt=60 时 ωdt=1.2，Verlet 已接近稳定极限 2，此时四种做法的比值都不再干净——先保证积分器没问题，再谈模型。</li>
</ul>`,
  sim(cfg) {
    let kind = 0, N = 24, sig = 1e-4, netE = null, netF = null, field = null;
    let qx = [], qy = [], qf = [], loss = NaN, runs = null;
    const hist = new ML.History(200);
    const T = 2000, q0 = H2.Re + 0.35, p0 = 0, m = H2.mu;
    const testQ = ML.linspace(0.85, 3.1, 220);
    function build() {
      kind = Math.round(cfg.which); N = Math.round(cfg.N); sig = Math.pow(10, cfg.sig);
      const r = ML.rng(4242); qx = []; qy = []; qf = [];
      for (let i = 0; i < N; i++) {
        const q = 0.8 + 2.4 * i / (N - 1);
        qx.push(q); qy.push(Vtrue(q) + r.n() * sig); qf.push(Ftrue(q) + r.n() * sig);
      }
      netE = new ML.MLP([1, 16, 16, 1], 5); netF = new ML.MLP([1, 16, 16, 1], 6);
      loss = NaN; hist.clear(); makeField(); rerun();
    }
    /* 组装 MD 真正使用的 (V, F) 对，并数值检验其自洽性 */
    function makeField() {
      const hs = 1e-5;
      if (kind === 2) field = { V: Vtrue, F: Ftrue };
      else if (kind === 0) field = { V: q => netE.predict([q])[0], F: q => -netE.predict1(q)[1] };
      else if (kind === 1) {
        const gq = ML.linspace(0.6, 3.6, 301), gh = gq[1] - gq[0];
        const Fn = q => netF.predict([q])[0];
        let acc = 0; const Vg = [0];
        for (let i = 1; i < gq.length; i++) { acc += 0.5 * (Fn(gq[i]) + Fn(gq[i - 1])) * gh; Vg.push(acc); }
        const off = Vtrue(H2.Re) + Vg[Math.round((H2.Re - 0.6) / gh)];
        for (let i = 0; i < Vg.length; i++) Vg[i] = off - Vg[i];
        const cu = cubicField(gq, Vg);
        field = { V: q => cu(q)[0], F: q => -cu(q)[1] };
      } else field = { V: q => netE.predict([q])[0], F: q => netF.predict([q])[0] };
      let res = 0;
      for (const q of testQ) res = Math.max(res, Math.abs(field.F(q) + (field.V(q + hs) - field.V(q - hs)) / (2 * hs)));
      field.resid = res;
    }
    function rerun() {
      const dt = Math.max(1, cfg.dt);
      const E1 = verlet(field.V, field.F, q0, p0, m, dt, Math.round(T / dt));
      const E2 = verlet(field.V, field.F, q0, p0, m, dt / 2, Math.round(T / (dt / 2)));
      const w = H2.a * Math.sqrt(2 * H2.De / m);
      runs = { E1, E2, d1: driftOf(E1), d2: driftOf(E2), w };
    }
    build();
    const mapOf = (xs, ys) => { const m = new Map(); xs.forEach((x, i) => m.set(x, ys[i])); return m; };
    return {
      set() { build(); },
      step() {
        if (kind === 2) return;
        const mE = mapOf(qx, qy), mF = mapOf(qx, qf), batch = qx.map(q => [q]);
        for (let k = 0; k < 3; k++) {
          let e = 0;
          if (kind === 0) e = netE.fit(batch, x => [mE.get(x[0])], 0.02);
          else if (kind === 1) e = netF.fit(batch, x => [mF.get(x[0])], 0.02);
          else e = 0.5 * (netE.fit(batch, x => [mE.get(x[0])], 0.02) + netF.fit(batch, x => [mF.get(x[0])], 0.02));
          loss = e; hist.push(Math.max(e, 1e-16));
        }
        makeField(); rerun();
      },
      draw(ctx, W, H) {
        const vv = testQ.map(Vtrue), mv = testQ.map(q => CLAMP(field.V(q), -0.25, 0.3)), mf = testQ.map(field.F);
        const g = ML.plot(ctx, W, H, PAD, [
          { x: testQ, y: vv, color: C.purple, w: 1.8, dash: [6, 4], label: '精确 Morse V(q)（H₂ 参数，Dₑ = 0.1745 Ha）', row: 0 },
          { x: testQ, y: mv, color: C.cyan, w: 2.6, label: kind === 2 ? '对照：直接用解析面' : '本构造给出的 V(q)（出窗部分截断）', row: 1 }
        ], { x0: 0.85, x1: 3.1, y0: -0.25, y1: 0.3, xlabel: '核间距 q (bohr)' });
        ML.dots(ctx, g.X, g.Y, qx.map((q, i) => [q, qy[i]]), C.pink, 3.6);
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
        ctx.fillStyle = C.pink; ctx.fillText('带噪训练数据 ' + qx.length + ' 点 · σ = ' + sig.toExponential(0) + ' Ha', W - PAD.r - 200, PAD.t + 31);
        ctx.fillStyle = C.amber;
        ctx.fillText('力 RMSE ' + sci(rms(mf.map((v, i) => v - Ftrue(testQ[i])))) + ' · 能量 RMSE ' + sci(rms(testQ.map(q => field.V(q) - Vtrue(q)))) +
        (isFinite(loss) ? ' · 训练 MSE ' + sci(loss) : ''), PAD.l + 6, PAD.t + 46);
      },
      chart(ctx, W, H) {
        if (!runs) return;
        const dt = Math.max(1, cfg.dt);
        ML.plot(ctx, W, H, CPAD, [
          { x: runs.E1.map((_, i) => i * dt), y: runs.E1.map(v => Math.log10(Math.max(1e-22, Math.abs(v - runs.E1[0])))), color: C.cyan, w: 2.2, label: 'log₁₀|E(t)−E(0)|：dt=' + Math.round(dt), row: 0 },
          { x: runs.E2.map((_, i) => i * dt / 2), y: runs.E2.map(v => Math.log10(Math.max(1e-22, Math.abs(v - runs.E2[0])))), color: C.amber, w: 1.6, dash: [5, 4], label: 'dt/2', row: 1 }
        ], { xaxis: true, xlabel: '时间 (a.u.) · 总时长 2000 ≈ 6.4 个振动周期' });
      },
      metrics() {
        const ratio = runs.d2 > 0 ? runs.d1 / runs.d2 : NaN;
        return [
          '能量 RMSE ' + sci(rms(testQ.map(q => field.V(q) - Vtrue(q)))) + ' · 力 RMSE ' + sci(rms(testQ.map(q => field.F(q) - Ftrue(q)))),
          '自洽残差 max|F + dV/dq| = ' + sci(field.resid) + '（差分的地板 ≈1e-11）',
          '峰峰漂移：dt → ' + runs.d1.toExponential(2) + ' · dt/2 → ' + runs.d2.toExponential(2),
          '比值 ' + (isFinite(ratio) ? ratio.toFixed(2) : '—') + '（自洽≈4=二阶，≈1=力场非保守）· ω = ' + runs.w.toExponential(3) + ' a.u. ⇒ ' + (runs.w * HA2CM).toFixed(0) + ' cm⁻¹（实验 4401）'
        ];
      }
    };
  }
});
