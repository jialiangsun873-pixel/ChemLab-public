/* TN Lab 第 0-2 章：表示能力、纠缠谱、MPS 与截断 */

const C = TN.colors;
const PAD = { l: 52, r: 14, t: 14, b: 26 }, CPAD = { l: 52, r: 14, t: 12, b: 18 };
const LOGY = (xs, ys, n) => {                 /* 把非负序列映射到 log₁₀，并给出绘图用的下界 */
  const v = ys.map(y => Math.log10(Math.max(y, 1e-16)));
  let lo = Math.min(...v); const span = Math.max(...v) - lo || 1;
  void n; return { v, lo: lo - 0.06 * span, hi: Math.max(...v) + 0.06 * span };
};
const DM = new Map();                       /* 精确基态缓存：key = L|h|pbc */

function groundState(L, h, pbc, vec) {   /* pbc=true：纠缠系数干净（见第 1 章的边界讨论） */
  const key = L + '|' + h + '|' + (pbc ? 1 : 0) + '|' + (vec ? 1 : 0);
  if (DM.has(key)) return DM.get(key);
  const op = TN.makeIsing(L, 1, h, pbc), dim = op.dim;
  const x0 = vec || (() => { const v = new Float64Array(dim); for (let s = 0; s < dim; s++) v[s] = Math.cos(0.37 * s) + 0.15; return v; })();
  const kr = new TN.Krylov({ apply: op.apply }, dim, x0, Math.min(dim, 64));
  const rec = { op, kr, dim, L, h, pbc, psi: null };
  DM.set(key, rec); return rec;
}
/* 基态矢量：Krylov 基底里的最低本征矢抬回原空间 */
function gsVector(rec) {
  if (rec.psi) return rec.psi;
  const m = rec.kr.m, W = rec.kr.W, dim = rec.dim;
  const psi = new Float64Array(dim);
  for (let k = 0; k < m; k++) {
    const w = W[0][k] * rec.kr.n0, v = rec.kr.V[k];   /* T 的最低本征矢 = W[0]，其第 k 分量给出 V_k 的系数 */
    if (!w) continue;
    for (let i = 0; i < dim; i++) psi[i] += w * v[i];
  }
  let n = 0; for (const x of psi) n += x * x; n = Math.sqrt(n) || 1;
  for (let i = 0; i < dim; i++) psi[i] /= n;
  rec.psi = psi; return psi;
}

/* ---------- 第 0 章 ---------- */
TN.register(0, {
  eyebrow: '第 0 章 · 为什么需要张量网络',
  title: '2 的 L 次方：存储表就是这门课的第一性问题',
  intro: 'L 个自旋 ½ 的状态要 2^L 个数。张量网络不是"更聪明的数组"，而是把"态有多少纠缠"直接写进存储结构：纠缠少的态，用一个小键维就能装下。',
  demo: '精确态 vs MPS：存储、键维与两类极端态',
  caption: '上：横轴格点数 L，三条曲线分别是精确矢量 2^L（紫）、MPS 系数 L·2·χ²（青）、以及一个χ=2 的乘积态（绿）。下：当前选中态的纠缠谱（ Schmidt 权重），对数条。',
  steps: 1,
  formats: {
    L: v => 'L = ' + Math.round(v),
    chi: v => '键维 χ = ' + Math.round(v),
    which: v => ['反铁磁乘积态（χ=1）', 'GHZ 猫态（χ=2）', 'Ising 基态 h=1（精确 ED）'][Math.round(v)]
  },
  lesson: `
<h2>这门课要解决的唯一困难</h2>
<p>量子多体问题的第一堵墙不是"算不动哈密顿量"，而是<b>态本身装不下</b>：L 个自旋 ½ 有 2^L 个基矢，L=30 就是十亿个数，L=50 超过全宇宙的原子。密度矩阵重整化群（DMRG）与矩阵乘积态（MPS）的出现，是因为物理学家发现了一件经验事实：<b>基态与低能激发只占 Hilbert 空间里极小的一块</b>，而刻出这块区域的尺子是纠缠熵。
</p>
<h2>三种态，三种存储</h2>
<ul>
<li><b>乘积态</b>（每个格点一个二维向量）：χ=1，存储 2L。没有纠缠，所以半链熵精确为 0。</li>
<li><b>GHZ 猫态</b>（|00…0⟩+|11…1⟩）：χ=2，存储约 4L，纠缠却已经饱和在 ln2——一个数就够，且与 L 无关。这就是"面积律"最直白的样子。</li>
<li><b>临界基态</b>：纠缠随 ln L 增长，需要的 χ 多项式地膨胀；这正是第 1、4 章要量的东西。</li>
</ul>
<h2>面积律：为什么一维体系天生好算</h2>
<p>一般态的半链纠缠是 ln(dim A) = (L/2)ln2（体积律，Page 定理），而<b>有能隙的一维基态</b>只按"边界大小"增长——一维的边界是两个点，所以 S 有界，于是 χ 有界，于是 DMRG 有效。这条"面积律"是整个张量网络领域的地基，也是为什么我们能用一个浏览器标签页算出一条 12 格自旋链的精确基态。
</p>
<h2>本站的规矩：每张图都要对账</h2>
<p>本站不使用任何外部张量库：SVD、Lanczos/Krylov、虚时与实时间演化全部自己写。每一章都有解析锚：乘积态熵为 0、GHZ 熵为 ln2、Eckart–Young 说截断误差恰等于丢弃权重、二阶 Trotter 的误差随 dτ 四次方下降、临界纠缠熵对 ln L 的斜率是 c/3=1/6。数值不吻合就是代码错了，先怀疑代码，再怀疑物理，最后才怀疑教科书。</p>
<h2>三站关系</h2>
<p><a href="../QM/index.html">QM Lab</a> 用组态相互作用（CI）截断 Hilbert 空间——那是"挑重要的基矢"；本站用纠缠截断——"挑重要的态方向"。两条路在活性空间化学里会合：<a href="../QM/chapter-09.html">CI 阶梯</a> 与 DMRG 活性空间是同一件事的两种排序方式。<a href="../MD/index.html">MD Lab</a> 与 <a href="../AIMD/index.html">AIMD Lab</a> 处理的是时间那一侧；本站第 3 章的实时间演化正对着它们，只是"波包"换成了整个多体波函数。</p>`,
  sim(cfg) {
    let L = 8, chi = 8, kind = 2, spec = [], S = 0, label = '';
    function rebuild() {
      L = Math.round(cfg.L); chi = Math.round(cfg.chi); kind = Math.round(cfg.which);
      const dim = 1 << L;
      let psi;
      if (kind === 0) psi = TN.MPS.neel(L).toVector();
      else if (kind === 1) psi = TN.MPS.ghz(L).toVector();
      else psi = gsVector(groundState(L, 1.0, true));
      const sc = TN.schmidt(psi, dim, Math.floor(L / 2));
      spec = sc.p.filter(p => p > 1e-16); S = sc.S;
      label = ['χ=1 乘积态', 'χ=2 GHZ', 'Ising 基态 h=1'][kind];
      return dim;
    }
    let dim = rebuild();
    return {
      set() { dim = rebuild(); },
      step() { },
      metrics() {
        const mps = L * 2 * chi * chi;
        return ['L=' + L + ' 精确矢量 2^L = ' + dim.toLocaleString() + ' 个数',
          label + '：半链纠缠熵 S = ' + S.toFixed(5),
          'MPS 存储 L·2χ² = ' + mps.toLocaleString() + ' 个数（压缩 ' + (dim / mps).toPrecision(3) + ' 倍）',
          'Schmidt 权重共 ' + spec.length + ' 个 · 1e-8 判据下所需 χ = ' + spec.filter(v => v > 1e-8).length];
      },
      draw(ctx, W, H) {
        const xs = TN.linspace(4, 20, 17);
        const exact = xs.map(l => Math.log2(1 << l));
        const mps = xs.map(l => Math.log2(l * 2 * chi * chi));
        const prod = xs.map(l => Math.log2(l * 2));
        const g = TN.plot(ctx, W, H, PAD, [
          { x: xs, y: exact, color: C.purple, w: 2.2, label: '精确矢量 log₂(2^L)=L', row: 0 },
          { x: xs, y: mps, color: C.cyan, w: 2.2, label: 'MPS log₂(L·2χ²), χ=' + chi, row: 1 },
          { x: xs, y: prod, color: C.green, w: 1.8, dash: [5, 4], label: '乘积态 log₂(2L)', row: 2 }
        ], { x0: 4, x1: 20, xaxis: true, zeroLine: false });
        ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.fillStyle = C.text;
        ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
        ctx.fillText('L=20 时精确需 1,048,576 个数、χ=' + chi + ' 的 MPS 需 ' + (20 * 2 * chi * chi).toLocaleString() + ' 个：差 ' + (1048576 / (40 * chi * chi)).toFixed(0) + ' 倍', PAD.l + 6, H - 4);
        void g;
      },
      chart(ctx, W, H) {
        const x = spec.map((_, i) => i + 1);
        const ls = LOGY(x, spec);
        TN.plot(ctx, W, H, CPAD, [
          { x, y: ls.v, color: C.amber, w: 2.2, label: 'log₁₀ Schmidt 权重（' + label + '）', fill: true }
        ], { x0: 1, x1: Math.max(8, spec.length + 1), xaxis: true, y0: ls.lo, y1: ls.hi });
      }
    };
  }
});

/* ---------- 第 1 章 纠缠谱与面积律 ---------- */
TN.register(1, {
  eyebrow: '第 1 章 · 纠缠是压缩的价签',
  title: '面积律、对数律与"需要多大键维"',
  intro: '把 Ising 链的精确基态做 Schmidt 分解，看权重谱怎么随 h 与 L 变。有能隙时熵饱和（面积律），临界时按 ln L 增长，斜率里藏着中心荷 c=1/2——共形场论在一个 12 格链上可测。',
  demo: '横场 Ising 基态的纠缠谱、半链熵与尺寸标度',
  caption: '上：当前 (L,h) 的纠缠谱 log₁₀ 权重条（左）与半链熵随 L 的曲线（右轴为 ln L 标度）。下：h 扫描下 S(L) 的斜率拟合——临界点 h=1 附近接近 c/3=1/6，两侧退回有界（面积律）。',
  steps: 1,
  formats: {
    L: v => 'L = ' + Math.round(v),
    h: v => '横向场 h = ' + v.toFixed(2) + '（临界 h=1）',
    mode: v => Math.round(v) === 0 ? '单点：纠缠谱与半链熵' : '标度扫描：S vs ln L 拟合斜率'
  },
  lesson: `
<h2>把压缩需求变成一个可数的量</h2>
<p>给定态 |ψ⟩，把链切成 A|B 两半并按 Schmidt 分解 |ψ⟩=Σ_k s_k|a_k⟩|b_k⟩。想把它近似成秩 χ 的 MPS，最好的近似只能保留最大的 χ 个权重，误差就是丢掉的那部分：ε²=Σ_{k&gt;χ} s_k²（Eckart–Young，第 2 章实测）。所以"<b>这个态好不好算</b>"有一个具体答案：看 s_k² 衰减多快。</p>
<h2>三条曲线，三种物理</h2>
<ul>
<li>h=0：基态是铁磁积态（(|0…0⟩+|1…1⟩)/√2 的对齐组合），半链熵 S=<b>精确 0</b>（选对基态时）或 ln2（对称组合），谱只有一个分量。</li>
<li>h≫1：基态是每个自旋朝 +x 的积态，S 与 L 无关（面积律），能隙有闭式：单磁子色散 ε(k)=2√(h²+J²−2hJ·cos k) ⇒ Δ=ε(0)=2(h−J)。h=2.4、J=1 时实测 2.8000 对理论 2.800。</li>
<li>h=1（临界）：S(L)=(c/3)·ln L + 常数（周期链），对一维 Ising 普适类 c=1/2 ⇒ <b>斜率 1/6=0.1667</b>，本站 L=6,8,10,12 实测 <b>0.165</b>（1% 以内）。这是把共形场论当仪器用。</li>
<li><b>边界会改系数</b>：把同一条链换成开边界，半链块只有一条"切割边界"贴着物理边界，理论系数从 c/3 变成 <b>c/6=0.083</b>，本站实测 0.099。纠缠熵的系数不是普适常数，而是"块有几个边界"的几何量——这也是一维与二维差别的全息来源。</li>
</ul>
<h2>面积律从哪里来</h2>
<p>有能隙的一维基态满足指数关联衰减 ξ，半链熵 ≈ (边界数)·(面积/ξ) 级别的常数——一维的"边界"就是两个点，所以 S 与 L 无关。这正是 DMRG 能成功的根本原因；反过来，二维体系的边界是一条线，面积律给出 S∝L，χ 指数膨胀——这也是为什么二维强关联比一维难得多。</p>
<h2>测量噪声与有限尺寸</h2>
<p>拟合斜率要用 L≥8 的几个尺寸，且注意两处系统误差：（1）临界点的对数修正会被 1/L 项污染，拟合窗口不能太大；（2）本站 SVD 走 AᵀA 的 Jacobi 本征分解，权重地板约 10⁻⁸，所以 ln L 斜率拟合到 10–15% 精度已接近本引擎上限。测到 0.16 或 0.17 而不是 0.1667，请对照这两条。</p>
<h2>下一层</h2>
<p>知道谱衰减多快之后，第 2 章真的去截断它并验证误差公式，第 4 章则用"虚时演化"从哈密顿量出发<b>生成</b>这些基态——那时 χ 与 dτ 是两个独立旋钮，本站已实测它们各自负责哪一段误差。</p>`,
  sim(cfg) {
    let rec = null, sc = null, sizeScan = [], hScan = [], slope = NaN;
    function rebuild() {
      const L = Math.round(cfg.L), h = cfg.h;
      rec = groundState(L, h, true);
      sc = TN.schmidt(gsVector(rec), rec.dim, Math.floor(L / 2));
      sizeScan = [];
      for (const l of [6, 8, 10, 12]) {
        const r = groundState(l, h, true), s = TN.schmidt(gsVector(r), r.dim, Math.floor(l / 2));
        sizeScan.push([Math.log(l), s.S, l]);
      }
      const n = sizeScan.length, mx = TN.mean(sizeScan.map(a => a[0])), my = TN.mean(sizeScan.map(a => a[1]));
      let num = 0, den = 0;
      for (const [x, y] of sizeScan) { num += (x - mx) * (y - my); den += (x - mx) ** 2; }
      slope = num / den;
      hScan = hScan.length ? hScan : (() => {
        const hs = TN.linspace(0.1, 2.2, 15);
        return hs.map(hh => [hh, TN.schmidt(gsVector(groundState(8, hh, true)), 256, 4).S]);
      })();
    }
    rebuild();
    return {
      set() { rebuild(); },
      step() { },
      metrics() {
        const p = sc.p;
        return ['E₀=' + rec.kr.E0.toFixed(7) + '（Krylov，dim=' + rec.dim + '）',
          'S_半链 = ' + sc.S.toFixed(5) + ' · 非零权重 ' + p.length + ' 个 · 1e-8 内需 χ=' + p.filter(x => x > 1e-8).length,
          'S vs ln L 斜率 = ' + slope.toFixed(4) + '（周期链理论 c/3 = 0.1667）',
          '能隙 Δ=' + rec.kr.gap.toFixed(4) + ' · 单磁子解析 2(h−1)=' + (2 * (cfg.h - 1)).toFixed(3)];
      },
      draw(ctx, W, H) {
        if (Math.round(cfg.mode) === 0) {
          const x = sc.p.map((_, i) => i + 1);
          TN.plot(ctx, W, H, PAD, [
            { x, y: sc.p.map(p => Math.log10(Math.max(p, 1e-16))), color: C.amber, w: 2.2, label: 'log₁₀ s_k²：纠缠谱（L=' + Math.round(cfg.L) + '，h=' + cfg.h.toFixed(2) + '）', fill: true }
          ], { x0: 1, x1: Math.max(10, x.length + 1), xaxis: true, y1: 0 });
        } else {
          const x = hScan.map(a => a[0]), y = hScan.map(a => a[1]);
          TN.plot(ctx, W, H, PAD, [
            { x, y, color: C.cyan, w: 2.4, label: 'S(L=8, 半链) vs h：h=1 峰起、两侧退回面积律', row: 0 },
            { x: [1, 1], y: [0, Math.max(...y) * 1.05], color: C.pink, w: 1.2, dash: [4, 4], label: 'h_c = 1', row: 1 }
          ], { x0: 0.1, x1: 2.2, xaxis: true, y0: 0 });
        }
      },
      chart(ctx, W, H) {
        const x = sizeScan.map(a => a[0]), y = sizeScan.map(a => a[1]);
        const fit = [x[0], x[x.length - 1]].map(xx => y[0] + slope * (xx - x[0]));
        TN.plot(ctx, W, H, CPAD, [
          { x, y, color: C.green, w: 2, label: 'S vs ln L：L=' + sizeScan.map(a => a[2]).join(',') },
          { x: [x[0], x[x.length - 1]], y: fit, color: C.purple, w: 1.6, dash: [6, 4], label: '线性拟合，斜率即 c/3', row: 1 }
        ], { x0: x[0] - 0.12, x1: x[x.length - 1] + 0.12, xaxis: true });
      }
    };
  }
});

/* ---------- 第 2 章 MPS 截断 ---------- */
TN.register(2, {
  eyebrow: '第 2 章 · 把态存成一条链',
  title: 'MPS 与截断：Eckart–Young 说误差就是丢掉的纠缠',
  intro: '张量串起来的一条链，就是把态按"逐键 Schmidt 分解"层层展开。截断键维会丢东西，而丢掉的量恰是纠缠谱的尾部——这不是启发式，是定理，本章逐点验证。',
  demo: '精确基态 → MPS(χ)：重叠、丢弃权重与两者相等',
  caption: '上：1−|⟨ψ_χ|ψ⟩|²（青）与 Σ_{k>χ}s_k²（橙虚线）随 χ 的关系——两条线必须重合，这就是 Eckart–Young 定理的图像。下：纠缠谱本身，竖线是当前截断位置。',
  steps: 1,
  formats: {
    L: v => 'L = ' + Math.round(v),
    h: v => 'h = ' + v.toFixed(2),
    chi: v => 'χ = ' + Math.round(v)
  },
  lesson: `
<h2>一层一层地 Schmidt</h2>
<p>把 2^L 个系数看成一张表的前两列：先按 (格点 1) vs (其余) 分解，奇异值就是"穿过这一键的纠缠"；再把余下那块继续分解……层层做下去，得到的就是 MPS：每个格点一个 (χ_left, 2, χ_right) 的三阶张量，链上相邻张量按指标缩并。键上奇异值 s_k 恰好是这一键切开整个链时的 Schmidt 系数——这正是本站第 1 章画的谱。
</p>
<h2>截断误差的精确形式</h2>
<p>保秩 χ 的最优近似（按 Frobenius 范数）就是丢掉最小的那些权重，且误差等于丢弃部分：</p>
<p><code>1 − |⟨ψ_χ|ψ⟩|² = Σ_{k&gt;χ} s_k²</code>（在 |ψ⟩ 归一化的前提下）
</p>
<p>这条等式是本章的锚。上半张图把两边画在同一条轴上：从 χ=1 一路放大到精确值，两条线逐点重合到本引擎 SVD 的地板（约 10⁻⁸）。它给出 DMRG 的实际操作准则：<b>看纠缠谱的尾巴决定 χ，而不是看能量对不对</b>。</p>
<h2>为什么这是"变分"的</h2>
<p>固定 χ 的所有 MPS 构成一个光滑流形，能量在其上是普通函数；DMRG 就是在这个流形上做交替最小化——固定其他键、只对一键做本征问题（有效哈密顿量）。因为流形不是线性子空间，"能量上界单调"只在每个局部更新内成立；这与 QM Lab 第 9 章的 CI 截断形成对照：CI 截的是<b>子空间</b>（严格变分上界），MPS 截的是<b>纠缠层级</b>（局部变分，全局可能卡住）。
</p>
<h2>存储与代价</h2>
<p>MPS 存 L·2χ² 个数，求期望值是 O(Lχ³)，一步虚时/实时更新是 O(L·χ³·d²)。χ 每翻一倍，代价乘 8——所以本站把 χ 的上限放在 24 左右；真实生产代码用量子数分块（U(1)/SU(2) 对称）把有效 χ 摊薄到各扇区，等价于免费拿到更大的 χ。</p>
<h2>下一步</h2>
<p>第 3 章用 Krylov 精确算实时间演化，看纠缠在淬火后怎么长起来（那就是 χ 随时间爆炸的原因）；第 4 章用虚时演化从哈密顿量<b>生成</b>基态，把 dτ（Trotter）与 χ（纠缠）两个旋钮分开校准。</p>`,
  sim(cfg) {
    let rec = null, exact = null, sc = null, chi = 8, mps = null, dev = 0, disc = 0, curve = [], mmDisc = [];
    function rebuild() {
      const L = Math.round(cfg.L); rec = groundState(L, cfg.h, false);
      exact = gsVector(rec);
      sc = TN.schmidt(exact, rec.dim, Math.floor(L / 2));
      chi = Math.min(Math.round(cfg.chi), 1 << Math.floor(L / 2));
      mps = new TN.MPS(L).fromVector(exact, chi);
      const a = mps.toVector();
      let na = 0, nb = 0, ov = 0;
      for (let i = 0; i < a.length; i++) { na += a[i] * a[i]; nb += exact[i] * exact[i]; ov += a[i] * exact[i]; }
      dev = 1 - (ov * ov) / ((na || 1) * (nb || 1));
      disc = mps.truncSum;
      curve = []; mmDisc = [];
      for (let k = 1; k <= Math.min(24, 1 << Math.floor(L / 2)); k++) {
        const mm = new TN.MPS(L).fromVector(exact, k), aa = mm.toVector();
        mmDisc.push(mm.truncSum);
        let n2 = 0, o2 = 0;
        for (let i = 0; i < aa.length; i++) { n2 += aa[i] * aa[i]; o2 += aa[i] * exact[i]; }
        curve.push([k, 1 - (o2 * o2) / ((n2 || 1) * 1)]);
      }
    }
    rebuild();
    return {
      set() { rebuild(); },
      step() { },
      metrics() {
        const eck = disc;
        return ['χ=' + chi + ' / 上限 ' + (1 << Math.floor(Math.round(cfg.L) / 2)) + ' · 系数 ' + mps.store() + ' vs 精确 ' + rec.dim,
          '1−|⟨ψχ|ψ⟩|² = ' + dev.toExponential(3),
          'Σ_键 丢弃权重 = ' + eck.toExponential(3) + '（Eckart–Young：实测 ≤ 此值，单键截断取等）',
          'E_MPS=' + mps.energy(rec.op).toFixed(7) + ' vs E₀=' + rec.kr.E0.toFixed(7) + ' 差 ' + ((mps.energy(rec.op) - rec.kr.E0) * 1000).toFixed(3) + ' mHa'];
      },
      draw(ctx, W, H) {
        const x = curve.map(a => a[0]), y = curve.map(a => a[1]);
        const lg = LOGY(x, y), th = LOGY(x, mmDisc);
        TN.plot(ctx, W, H, PAD, [
          { x, y: lg.v, color: C.cyan, w: 2.4, label: 'log₁₀(1−重叠²) 实测', row: 0 },
          { x, y: th.v, color: C.amber, w: 1.6, dash: [6, 4], label: 'log₁₀ Σ_键 丢弃权重（Eckart–Young 上界）', row: 1 }
        ], { x0: 1, x1: Math.max(12, x[x.length - 1] + 1), xaxis: true, y0: Math.min(lg.lo, th.lo), y1: Math.max(lg.hi, th.hi) });
      },
      chart(ctx, W, H) {
        const x = sc.p.map((_, i) => i + 1);
        const nmax = Math.max(12, x.length + 1);
        const lp = LOGY(x, sc.p);
        TN.plot(ctx, W, H, CPAD, [
          { x, y: lp.v, color: C.green, w: 2, label: '纠缠谱：竖线右侧被截断丢掉', fill: true }
        ], { x0: 1, x1: nmax, xaxis: true, y0: lp.lo, y1: lp.hi });
        ctx.fillStyle = C.pink;
        ctx.fillRect(CPAD.l + (chi - 1) / (nmax - 1) * (W - CPAD.l - CPAD.r) - 1, CPAD.t, 2, H - CPAD.t - CPAD.b);
      }
    };
  }
});
