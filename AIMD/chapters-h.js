/* 第 14 章：毕业桥。这一章没有新物理——它把前十三章的每一格换成真实软件里的一次调用。
   左栏仍然是本站实算（真跑闭式积分、恒温器、珠环，并当场量本机耗时），右栏是所选软件的方言。
   诚实边界：软件侧只有"关键字长什么样"，不报任何别家代码的计时/精度（机器与截断都未知）。 */

const SW = ['CP2K', 'Quantum ESPRESSO', 'LAMMPS', 'OpenMM'];
const MODS = ['电子结构那一格', '力：三本账', '主循环：BO 还是 CP', '恒温器与系综', '自由能与速率', '边界：QM/MM、link 与赝势', '量子核：P 颗珠子'];
/* 每格：方言若干行 + 本站答不了的那一笔（gap）+ 最容易踩的坑（pit） */
const DIALECT = [
  [
    { l: ['&FORCE_EVAL', '  METHOD Quickstep', '  &DFT', '    XC_FUNCTIONAL PBE', '    &QS  METHOD GPW  GRID_LEVEL 400', '    &MGRID  CUTOFF 400 [Ry]', '    &KIND H  BASIS_SET DZVP-MOLOPT-GTH', '             POTENTIAL GTH-PBE-q1'], g: '本站只有 1 颗 s 高斯、1 个电子 ⇒ 没有"基组/截断/格点/泛函"这四层独立截断，而它们每一个都能单独改变你的数', p: 'CUTOFF 与 GRID_LEVEL 是同一件事的两种写法；GTH 赝势的 q1 表示"被价电子数"，选错=换个元素' },
    { l: ["&CONTROL  calculation='md'", '&SYSTEM', '  ibrav=3  celldm(1)=a0  nat=2  ntyp=1', '  ecutwfc = 60.0     ! 单位 Ry = 0.5 Ha', "  occupations='smear'  degauss=0.02", 'ATOMIC_SPECIES  H  1.0  H.pbe-rrkc.UPF', '&ELECTRONS  conv_thr=1d-8 Disk? ', '  diagonalization="david"'], g: '平面波没有"基组函数个数"这个概念，本站的 n=2/4/8 阶梯在这里变成 ecutwfc 一根轴', p: 'ecutwfc 是 Ry 不是 Ha；.UPF 赝势文件与 XC 泛函必须成对，混用是第一次事故' },
    { l: ['pair_style lj/cut 10.0        ! 没有电子结构', 'pair_coeff * * 0.24 3.4', 'fix 1 all nve', '# on-the-fly 的"电子"在这里 = 机器学习势：', 'pair_style snap  （或 gap / mace / n2p2）', 'pair_coeff * * library.snap  N2.sp'], g: 'LAMMPS 根本不做电子结构，所以本站第 2 章那张势能面在它是"外挂"：势要么解析要么被拟合', p: 'ML 势的力是拟合出来的 ⇒ 外推到训练集之外没有任何定理保证（本站闭式在 R→∞ 的渐近是解析的）' },
    { l: ['<ForceField files="amber199sb.xml"/>', '<System positionFile="start.pdb"/>', '# 电子结构：无。溶剂：GBn/OBC 隐式或显式水', 'system = modeller.createSystem(forcefield)', 'integrator = LangevinMiddleIntegrator(300*K,1/ps,2*fs)'], g: 'OpenMM 的世界里"电子"根本不存在——它是力场引擎，本站的闭式 LCAO 在这里没有对应物', p: '把 OpenMM 当"分子动力学版本站"会漏掉一整层：它没有第一性原理那一格，也没有赝势' }
  ],
  [
    { l: ['&FORCE_EVAL ... &DFT', '  SCF_CONVERGED_LATER FORCE   ! 力的连续 vs SCF 收敛', '  &SCF  EPS_SCF 1.0E-7', '        &DIIS  ADD_DIRECT_MIN 3', '&MOTION &PRINT &FORCES ON'], g: '本站第 3 章把"数值梯度 / Hellmann–Feynman / Pulay"三本账逐位对表；这里对表的是 SCF 残差与力的耦合', p: 'SCF_CONVERGED_LATER 让力在 SCF 未收敛时也"能跑"——省时间，但能量账与力账不再同源' },
    { l: ["&SYSTEM  tprnfor = .true.   ! 要力就要开", "calculation = 'scf' → 'nscf' → 'relax'", '输出里找：', '  Forces acting on atoms (Ry/Bohr):', '注意：Ry/Bohr，不是 Ha/a0（差正好 0.5）'], g: '基组随核漂的 Pulay 项在平面波里被"截断随原子一起动"吸收，只有变胞（vc-relax）时才露脸', p: 'Ry/Bohr ÷ 2 才是 Ha/a0 ⇒ 与本站对表前先乘这个 0.5' },
    { l: ['compute 1 all pe/atom      ! 只有解析力', 'pair_style table ...  → 插值 ⇒ 力不再是 -dV/dr 的精确导数', 'fix spring/torque ...', '跑 relax：minimize 1e-6 1e-8 再 run 0'], g: '本站能用差分把三条力对上是因为闭式便宜；真 MM 里没人这么干，因为势本身就是解析的', p: '查表势（pair_style table）的插值力与能量不同源 ⇒ 本站第 9/11 章那条"混用不同源的力先坏动量"的病在这里复发' },
    { l: ['forces = system.getState(getForces=True)', 'HarmonicBondForce / CustomBondForce 都是解析力', '要梯度对表：', '  energy = CustomExternalForce("...")', '  → FiniteDifference 检查是社区惯例'], g: '本站"力的三本账"只在有电子自由度时才有第二、第三本', p: '单位是 kJ/mol/nm，与本站的 Ha/a0 差 0.006272' }
  ],
  [
    { l: ['&MOTION', '  &MD  ENSEMBLE NVE  TIMESTEP 0.5 [fs]  STEPS 20000', '  &PRINT &RESTART ...', '# CP2K 今天基本只做 BO（电子基态），', '# 老的 CP 分支已无人维护'], g: '本站第 6 章的"ε（绝能偏离）与失稳上限"在 CP2K 里没有对应读数——它不走 CP', p: 'TIMESTEP 是 fs，本站是 a.u.（1 fs = 41.34 a.u.）：直接把 0.5 抄进本站会差 41 倍' },
    { l: ["&CONTROL  calculation = 'cp'   ! 真正在维护的 CP", '&ELECTRONS', "  electron_dynamics = 'cp'", '  electron_mass = 1500.0      ! 就是本站的假想质量 μ', "  dr2_max_cycle = 1.0E+06", '&IONS  ion_dynamics = \'cp\'  dt = 5.0'], g: '本站扫的那根"μ 太小→失稳、μ 太大→绝热但慢"的轴，这里就叫 electron_mass（单位 m_e）', p: 'CP 的步长受 ω_pe 限制；把 BO 的步长直接给 CP ⇒ 电子温度指数上升（本站第 6 章那一屏）' },
    { l: ['# LAMMPS 没有电子 ⇒ 只有 BO 一条路：', 'fix 1 all nve', 'run 100000             # 每步一次 pair_style 求值', '# on-the-fly 电子结构要外挂（见第 5 行）'], g: '本站 BO 主循环"每步现算一次电子"这件事，LAMMPS 里等价于"每步查一次势函数"', p: '把势能的解析导数当"电子已收敛"——这是概念替换，不是加速' },
    { l: ['sim.step(nSteps)            # VV / Langevin 分裂方案', 'integrator = VerletIntegrator(1*femtosecond)', '能量账：StateDataReporter(reportEnergy=True)'], g: 'OpenMM 里没有电子层，所以本站第 4 章"拟合面 vs on-the-fly"的差别在它这里不存在', p: '默认 integrator 决定能量是否守恒：LangevinMiddle 与 Verlet 的漂移账完全不同' }
  ],
  [
    { l: ['&MOTION &MD', '  ENSEMBLE NVT', '  &THERMOSTAT', '    TYPE CSVR        ! Bussi–Donor–Parrinello', '    TIMECON 100      # = 本站的 1/γ', '  # 或 TYPE NOSE + &THERMOSTAT NOSE NUMBER_OF_CAPECS 3'], g: '本站第 11 章那条"精确 OU / Bussi 式修正"就是 CSVR；而本站测的四阶矩与 τ_p 在这里全是现成读数', p: 'CSVR 与 Nosé 都"给对温度"；本站量到 NH 单自由度四阶矩 1.52 ⇒ 温度对≠分布对' },
    { l: ["&CONTROL  calculation='md'", '&IONS  tempw=300.  nstep=20000  dt=5.0', '  &THERMOSTAT? ！QE 的 md 默认 NVE（微正则）', '&CELL  press0=5.0  aim_press=...  ! 变胞 NPT'], g: 'QE 主线里恒温是"速度重标度"级别的选择，本站那三条（均分/四阶矩/构型分布）体检要自己写脚本做', p: 'tempw 只在开了 velocity scaling 时才起作用；否则 300 只是个装饰数字' },
    { l: ['fix 1 all nve', 'fix 2 all langevin 300. 300. 100. 12345', '  # T_start T_stop 阻尼时间 种子', 'fix 3 all nvt 300. 300. 100.   # Nosé（链：nvt nose）', 'compute C temp  +  fix 4 all ave/time 10 1 100 c_C temp'], g: '本站的功账 ΔE−ΣW 与 τ_p 统计效率在这里都能做，但要自己把 compute/fix 串起来', p: 'fix langevin 必须后面跟一个 nve/nvt；单独挂它=只加噪声不加积分 ⇒ 温度看着对，轨迹是错的' },
    { l: ['LangevinIntegrator(300*kelvin, 1/picosecond, 2*femtosecond)', 'AndersenThermostat(300*kelvin, 1/picosecond)', 'MonteCarloBarostat(1*bar, 300*kelvin)', 'openmmtools 里有 REST2 / 多态并行'], g: 'OpenMM 的恒温器是"库"，本站第 5/11 章是"实现"：同一个名字，一个是调用一个是推导', p: 'barostat 与 thermostat 的周期不同步会引入 1 % 级别的密度偏（本站没有压强这一层，但这是 NPT 常见病）' }
  ],
  [
    { l: ['&MOTION', '  &FREE_ENERGY', '    &METADYNAMICS  KAPPA 2  FREQ 500', '      &COLVAR ...'], g: '本站第 7 章的蓝月亮恒等式（dF/dc=Σ∂W/∂x，本站量到 2×10⁻¹⁰）在这里由 PLUMED/COLVAR 的乘子直接打印', p: 'metadynamics 的 KAPPA/FREQ 决定偏置涨得多快，"收敛"判据必须自己定（本站用直方图与恒等式两条）' },
    { l: ['QE 主线：无 metadynamics（老版本曾有）', '外部：i-PI 或 PLUMED 打补丁', '伞式采样：ATOMIC_FORCED + 手写约束', '速率：自己从轨迹里数'], g: '本站第 8 章的 Kramers 转角（κ 沿 1/γ 掉）在 QE 里不是产品功能，而是你后处理的对象', p: '把"曾有"当"现有"——QE 的 metadynamics 在近年版本里已被移除/外移，务必查手册' },
    { l: ['fix 1 all colvar ... (PKG COLVARS)', '或 fix 2 all plumed plumed.dat (PKG PLUMED)', '传统伞式：fix spring selfconsistent', '统计：fix ave/histo + WHAM 后处理'], g: '本站那条"约束驻点必须多初值（cos 与 kink 两种）"的教训在这里同样成立：PLUMED 只会帮你采样，不会帮你找分叉', p: 'PKG 没编进去 ⇒ fix colvar 直接报"unknown fix style"（不是动力学 bug）' },
    { l: ['from openmmtools import multistate', 'multistate.Sampler(metadaptor=...)  # HREMD/REST2', '自由能：CustomCentroidBondForce + umbrella', 'TITAN / 内部正则构象系综'], g: '本站第 7 章的"约束+积分约束力"这一条最朴路的实现，在 OpenMM 里是多副本交换的替代品', p: '多态方法的收敛指标是重叠矩阵，不是"能量掉了"' }
  ],
  [
    { l: ['# 两个 &FORCE_EVAL：QM 用 Quickstep、MM 用 FIST', '&MULTI_BT（MBS：多基组拼装）', '&SUBSYS', '  &KIND CL  LINK_ATOM   ! 链接原子是一种 KIND', '  &KIND CL1 ...'], g: '本站第 12 章问的"排除表排到 1-2 还是 1-3"在真软件里多半不是一个开关，而是写在方法/手册深处的默认 ⇒ 只能自己核', p: '别把 &FF 里定义拓扑键的 &LINK 与 &KIND 的 LINK_ATOM 混为一谈，两个词根不同事不同' },
    { l: ['QE 主线不含 QM/MM。', '现实做法：i-PI 把两个 code 拼起来，或换 CP2K', '&EXTERNAL_EFIELD 之类只能给外场', '点电荷进静电：要靠补丁/社区分支'], g: '本章的"这一格在 QE 里没有对应物"本身就是结论：三个软件的边界完全不同', p: '把 QE 的 vdW 校正或外场当成 embedding——那是完全不同的物理' },
    { l: ['LAMMPS = 全 MM；QM 区的正确做法是换 code', '若只想"局部不同化学"：', 'pair_style hybrid/overlay ...', 'bond_style hybrid/overlay ...'], g: '本站第 9 章"忘删 MM 电荷连总电荷一起坏"这类账在 MM-only 世界里根本不会发生——因为它根本没有电子', p: '用 hybrid 拼两套力时，跨界原子对最容易被两套各算一遍（双计）——与本站双计档同病' },
    { l: ['NonbondedForce 里有显式的 Exception 表：', '  <Exception particle1="0" particle2="2"', '            exclusions="1-3" scaleLJ="0.5"/>', '⇒ 排除到哪一层是数据结构，不是隐式约定'], g: '本站第 12 章那条"排掉的必须等于 Zq/d"在这里可以直接打印逐对验证——唯一一个把排除表摊开的生态', p: 'Exception 与 excludeWater 的默认不同 ⇒ 水的自排斥被谁排掉了要自己查' },
  ].map((r, i) => r),
  [
    { l: ['&MOTION', '  &PATH_INTEGRAL', '    TYPE PIMD   NUM_REPLICAS 32', '    &THERMOSTAT  TYPE PRP  THERMO_TEMP 300', '  （PRP/CRP/CQP 一族命名请对手册）'], g: '本站第 10 章"墙 T_c=ω‡/2π 由三条通路指出"在这里变成一个工程问题：NUM_REPLICAS 够不够把墙推到你关心的温度以下', p: '珠子数与步数一起涨：PIMD 的真实成本是 P×步数，很多人只调 P 不调步数' },
    { l: ['QE 自己不做 PIMD：走 i-PI（socket 前端）', 'i-PI 里 PIMD 是主产品之一', '&CONTROL calculation=\'md\' 仍可当引擎用', 'instanton/环优化：i-PI 有相关模块，用前查手册'], g: '本站那条"1/P² 收敛与 βω/P 标度坍缩"在 i-PI 里是收敛测试，不是内置读数', p: 'i-PI 要两边同时起（server+client），端口/单位约定不一致时症状是"能量对但轨迹不动"' },
    { l: ['fix 1 all pimd 32 300. 300. 100. 1', '  # 珠子数 T_start T_stop 阻尼 种子', 'pair_style 需支持（lj/cut 等经典势即可）', '性质：fix pimd/... 与 compute 逐珠子平均'], g: '本站量到的"环弹簧能不服从 naive 的 (P−1)/2β"这一条，在 fix pimd 里要靠 compute 逐模打印才能复现', p: '珠子质量与经典质量的默认混用 ⇒ 动能对、位形按 β 冷掉（本站第 10 章同款病）' },
    { l: ['OpenMM 无内置 PIMD。', '社区做法：手写多副本 + CustomBondForce 弹簧', '或换 i-PI。', '（本站第 10 章的那台环聚合引擎就是这条路的玩具版）'], g: '"要量子核就得自己搭"在 OpenMM 生态是事实；本站搭出来的那台至少逐位对表', p: '手搭最容易错的是弹簧项的系数与噪声标度（本站的 W 与 Φ 之差那条账）' }
  ]
];
/* 单位尺：本站（a.u.）与四家默认之间的换算法则 */
const UNITS = [
  ['能量', '本站：Hartree', 'CP2K Ha；QE Ry（=0.5 Ha）；LAMMPS real kcal/mol；OpenMM kJ/mol', 1, 2625.5, '1 Ha = 2625.5 kJ/mol = 27.2114 eV = 2 Ry'],
  ['长度', '本站：a₀', 'CP2K/OpenMM Å·nm；QE bohr；LAMMPS Å', 1, 0.529177, '1 a₀ = 0.529177 Å = 0.0529177 nm'],
  ['时间', '本站：ħ/E_h', 'CP2K/LAMMPS fs；OpenMM ps；QE a.u.', 1, 0.0241888, '1 a.u. 时间 = 0.0241888 fs ⇒ 1 fs = 41.34 a.u.'],
  ['温度', '本站：k_B·T（Ha）', '四家都给 K（都是能量单位换出来的）', 3.16681e-6, 1, '1 K = 3.16681×10⁻⁶ Ha = k_B·T；本站页面里的 temp 一律是能量'],
  ['压强', '本站：无这一层', 'CP2K bar/atm；QE kbar；LAMMPS atm；OpenMM bar', 1, 1, '本站没有变胞，所以"体积/压强"三本账都缺——出门先补这一层']
];

AM.register(14, {
  eyebrow: '第 14 章 · 毕业桥',
  title: '把十三章换成一次真实调用：CP2K / QE / LAMMPS / OpenMM 对照台',
  intro: '前十三章每一格都是"本站自己实现 + 自己验证"。这一章不再写新算法，它做一件只有自建过引擎的人才做得好的事：<b>把每个模块翻译成真实软件里的关键字，并且说清楚哪一笔本站没能回答</b>。左栏仍在实算（闭式积分、三本账的力、OU 恒温器、珠环不稳模——都是前十三章那台引擎），并当场量本机每步耗时；右栏按 <code>单步</code> 逐行打出所选软件的方言。选四家不是随便挑的：<b>CP2K 与 QE 负责"电子那一格"</b>（本站的闭式 LCAO 在那里变成基组 + 截断 + 赝势三层独立旋钮），<b>LAMMPS 与 OpenMM 负责"没有电子的那一半"</b>（本站第 11 章的 MM 环境、第 5 章的恒温器、第 7 章的蓝月亮在那里是现成的 fix/integrator，但"每步现算电子"这件事压根不存在）。三笔必须带出门的账：一、<b>单位</b>——本站全程原子单位，QE 的能量是 Ry（差正好 2 倍）、时间 CP2K/LAMMPS 是 fs（1 fs=41.34 a.u.）、OpenMM 是 nm 与 ps；二、<b>本站答不了的那一笔</b>——例如第 12 章的排除表：CP2K 里 link atom 是一种 &KIND，而"排到哪一层"多半写在方法约定里而不是开关上，唯一把它摊成显式数据结构的是 OpenMM 的 <code>Exception</code>；三、<b>代价</b>——本站每一步是微秒级，所以"on-the-fly"在第 4 章里是真的能走一百万步；真软件每步要解一次电子结构，那根轴的量级本站不替你报（机器与截断都未知），但把自家代价曲线画到你能读。',
  demo: '对照台：七个模块 × 四份方言 × 本站实算的代价账',
  caption: '上左：所选模块的本站实景（同一份引擎在第 2/3/4/5/11/7-8/10-13 章的画法的浓缩：势面与力账、主循环的相空间轨道、恒温器下的键与环、QM/MM 边界与 link、珠环）。上中：本站实算的读数（表达式、数值、本机每次调用耗时中位数）。上右：所选软件的方言，"单步"逐行打出，青=区块名、琥珀=关键行、灰注释=本站的对应物或"这里没有"。下横条：本站代价账——七个模块的单步耗时（log10 μs）与 10⁴/10⁶/10⁸ 步的墙钟时间。下图四格：上左=模块耗时柱、上右=规模标度（PB 基组数 n、MME 环规模 N、RP 珠子数 P）、下左=单位尺（本站 a.u. 对四家默认）、下右=方言覆盖矩阵（哪一格有开关、哪一格生态里根本没有）。',
  steps: 1,
  formats: {
    mod: v => MODS[v] || MODS[0],
    sw: v => '方言：' + (SW[v] || SW[0]),
    n: v => '基组/自由度规模 n=' + Math.round(v) + '（模块 0/5 用：闭式矩阵元个数；其它模块映射到各自的规模）',
    P: v => '珠子数 P=' + Math.round(v) + '（模块 6 用；也决定不稳模档数）'
  },
  lesson: `
<h2>这一章不教新物理，教"认字段"</h2>
<p>一台你自己写过、并且每一条都有闭式对表的引擎，最大的用处不是在数值上打赢谁，而是<b>你知道每一个数字应该去问哪个字段</b>。这一章把前十三章的七个模块逐个翻译：左边还是本站在实算，右边是真实软件里那段输入。三件事会反复出现：<b>(1) 本站只有一个"电子层"，真软件把它拆成基组/截断/赝势/泛函四个独立旋钮；(2) 本站的每一条守恒检查，在真软件里多半也是"你自己算"，只是它的数据结构更丰富；(3) 本站老老实实承认"没有"的那几格，恰恰是软件生态的边界所在。</b></p>
<table class="nums"><thead><tr><th>本站模块</th><td>CP2K</td><td>Quantum ESPRESSO</td><td>LAMMPS</td><td>OpenMM</td></tr></thead><tbody>
<tr><th>第 2/3 章：势能面与力</th><td>&DFT + &QS METHOD GPW；力与 SCF 的耦合写在 SCF_CONVERGED_LATER</td><td>calculation='md'/'relax'；tprnfor；力单位 Ry/Bohr</td><td>pair_style（解析或 ML 势：snap/gap/mace）</td><td>ForceField XML；Custom*Force 全解析</td></tr>
<tr><th>第 4 章：BO 主循环</th><td>默认就是 BO（&MOTION &MD）</td><td>calculation='cp' 也在跑 BO 时是 &IONS 的 verlet</td><td>fix nve（没有电子层，天然 BO）</td><td>VerletIntegrator.step(n)</td></tr>
<tr><th>第 6 章：Car–Parrinello</th><td>—（老分支，今天无人维护）</td><td><b>还在维护的那一条</b>：electron_mass 就是本站的假想质量 μ</td><td>—</td><td>—</td></tr>
<tr><th>第 5/11 章：恒温器</th><td>&THERMOSTAT TYPE CSVR / NOSE</td><td>tempw（默认 NVE！）</td><td>fix langevin / fix nvt nose / ave/time</td><td>LangevinMiddle / Andersen / MonteCarloBarostat</td></tr>
<tr><th>第 7/8 章：自由能与速率</th><td>&COLVAR + &METADYNAMICS</td><td>外移给 i-PI / PLUMED</td><td>fix colvar / fix plumed / fix spring selfconsistent</td><td>openmmtools.multistate（HREMD/REST2）</td></tr>
<tr><th>第 9/12/13 章：QM/MM 与 link</th><td>两个 FORCE_EVAL + &MULTI_BT；&KIND ... LINK_ATOM</td><td>—（主线不含 QM/MM）</td><td>—（MM-only，最多 hybrid/overlay）</td><td>NonbondedForce 的显式 Exception 表</td></tr>
<tr><th>第 10 章：量子核</th><td>&MOTION &PATH_INTEGRAL（NUM_REPLICAS）</td><td>i-PI 前端</td><td><b>fix pimd</b></td><td>—（要自己搭）</td></tr>
</tbody></table>
<div class="note"><b>读这张表的正确方式：</b>"—"不是"这软件不行"，而是<b>本站那一格在它的世界里不存在</b>。CP 一行只有 QE 有，QM/MM 一行只有 CP2K 有，PIMD 一行 LAMMPS 竟然有现成的 fix——生态的分工比功能的强弱更值得记住。</div>
<h2>电子那一格：一根 s 高斯 vs 三层独立截断</h2>
<p>本站第 2 章的 H₂⁺ 只有一份参数（α=0.30），第 12/13 章把它放开成"任意中心、任意指数、可带 p"，但始终是<b>同一个哈密顿量的闭式</b>。真软件里这一格被拆成四件互相独立的事：基组（CP2K 的 <code>DZVP-MOLOPT-GTH</code>、QE 的平面波 <code>ecutwfc</code>）、赝势/核模型（GTH 的 <code>q1</code> 与被冻结的电子数、QE 的 <code>.UPF</code> 文件与它内嵌的泛函）、交换关联（<code>XC_FUNCTIONAL PBE</code>）、以及数值格点（<code>&MGRID CUTOFF/GRID_LEVEL</code>）。<b>每一条都能单独改变你的数</b>，而本站只有一条能改的轴——这是教学模型与生产代码之间最大的一处结构性差别，也是为什么第 20 章（量子站基组阶梯）那种"基组收敛"的功课在这里必须重做一遍。LAMMPS 与 OpenMM 干脆没有这一格：它们的"电子"是拟合出来的势（ML 势的力是拟合的，外推没有任何定理保证）或根本没有（OpenMM 是纯力场）。</p>
<h2>力与主循环：本站三条账在真软件里塌成一条</h2>
<p>本站第 3 章最引以为傲的那屏是"数值梯度 / Hellmann–Feynman / Pulay"三条力逐位对表。真软件里这三条通常被"解析梯度"一次解决，代价是<b>你看不见它们了</b>：平面波基组随原子一起动，Pulay 项被截断漂移吸收，只在变胞（vc-relax / <code>&CELL</code>）时重新露脸。所以你出门后能做的等价体检变成两条：(1) 用 <code>tprnfor</code>/CP2K 的力输出与有限差分对一遍（单位换算见下）；(2) 盯 <code>SCF_CONVERGED_LATER FORCE</code> 这一类开关——它正是本站第 4 章"能量与力是否同源"那条纪律在产品里的形状。CP 那一行值得多说一句：QE 的 <code>electron_mass</code>（单位 m_e）<b>就是</b>本站第 6 章扫的那根假想质量 μ，失稳判据（电子频率 ω_pe 与步长的关系）一字不改地适用；CP2K 已经基本放弃了 CP，所以"想按本站第 6 章那样玩 CP"在今天的现实答案是 QE 或自己写。</p>
<h2>恒温器：名字相同，实现者的责任不同</h2>
<p>本站第 5 章立的那句"恒温器没有守恒能量，正确的体检是测度（均分、四阶矩、构型分布）"在这里全部有效，但产品把三条都变成了现成读数：<code>fix 2 all langevin 300. 300. 100. 12345</code> 之后必须再跟一个 <code>fix nve</code>（本站第 11 章的 BAO/算子分裂就是这件事），而 CP2K 的 <code>TYPE CSVR</code> <b>就是</b>本站第 11 章那个"精确 OU / Bussi 式"的速度更新——同一族算法，我们的名字朴素一点。两条本站量出来的教训请一起带走：Nosé–Hoover 单自由度"温度对但分布不对"（实测四阶矩 1.52 而非 3）；以及<b>与被研究的自由度接触时间不够时，同一份正确代码会读出 −35 % 的温度</b>（γ=0.05、只跑 3 个 τ_p ⇒ 165 K 对设定 253 K）。在产品里这类事不会报错，它只会安静地出现在你的收敛图上。</p>
<h2>自由能与速率：恒等式两边都在，只是没人替你打印</h2>
<p>本站第 7 章那条蓝月亮恒等式（dF/dc = Σ∂W/∂x，本站量到 2×10⁻¹⁰）在 PLUMED / <code>&COLVAR</code> 体系里由拉格朗日乘子直接给出——它是"约束力积分"的正统实现，与我们的做法同族。第 8 章的 Kramers 转角（κ 沿 1/γ 下降）在真软件里换了一个方向：<b>γ 是输入而不是输出</b>，所以"该给多大摩擦"必须靠实验或广义 Langevin 反卷积去定。还有一条本站第 10 章的教训在这里复发得最快：metadynamics 的 <code>KAPPA/FREQ</code> 与偏置高斯的宽度决定你多久看见"收敛"，而它最容易骗人的方式是<b>把充分采样误当成自由能差</b>。本站在蓝月亮那一章用两条独立通路对表，你出门后至少要用 1–2 个独立初值与一段无关的观测（能量守恒、直方图平坦度）来对表。</p>
<h2>边界那一格：本站的三个"软件里有选项、站里没有答案"结在这里</h2>
<p>第 12/13 章留下的是三件参数决定：<b>用哪种轨道</b>、<b>排除表排到第几层</b>、<b>link 摆在哪</b>。对表结果值得逐条记住。<b>(1) 轨道：</b>CP2K 里 link atom 是一种 <code>&KIND ... LINK_ATOM</code>，也就是说"它是什么元素/什么基组"完全由你指定 ⇒ 本站那六档（1s / sp / ghost / 杂化对）在软件层是真选项，而"哪个更好"仍然是本站那种同哈密顿量对比才能回答的问题。<b>(2) 排除表：</b>这是全站最诚实的一条——在 CP2K 与 Gaussian/ORCA 的 QM/MM 里，"1-2/1-3 的静电排不排"多半不是开关，而是<b>写死在方法与约定里</b>；唯一把它摊成显式数据结构的是 OpenMM 的 <code>NonbondedForce/&lt;Exception particle1 particle2&gt;</code>（配合 <code>scaleLJ/scaleCoulombs14</code>）。所以本站"排掉的量必须等于一条能算的 Zq/d"的纪律出门后只会更必要：你多半得自己逐对打印再核。<b>(3) 摆位与方向：</b>本站第 12/13 章量到"沿键轴协变"与"钉实验室方向"的差别是 21.5 与 7.6~31.9 kJ/mol，属于守恒律级别的错；软件里 link 的位置一般由拓扑/键定义给出，也就是说<b>协变与否由你的拓扑文件决定，而不是由电子结构决定</b>——把它当成"程序自动处理好了"是危险的。注意别把 CP2K 里 <code>&FF</code> 下定义拓扑键的 <code>&LINK</code> 与 <code>&KIND</code> 的 <code>LINK_ATOM</code> 混为一谈：词根相同、事情完全不同（这条务必对照你手上版本的手册）。</p>
<h2>量子核：本站的 P 扫描在软件里是一个必须自己做的收敛测试</h2>
<p>本站第 10 章的三条硬账——⟨x²⟩ 按 1/P² 收敛、温度墙 T_c=ω‡/2π、不稳模档数对有限-P 闭式逐位命中——在软件里只保留最后一条的形式：CP2K 的 <code>&PATH_INTEGRAL / NUM_REPLICAS</code>、LAMMPS 的 <code>fix pimd Nbeads ...</code>、QE 走 i-PI。你带得走的是那句结论：<b>P 的选择不是精度旋钮而是"墙在不在你要的温度以下"</b>，所以先在你想研究的温度上做一次 P/2、P 的对照（本站第 10 章量到 P=24 时模式分类就已经差 1.5 %，而"几个负模几个零模"要到 P≥80 才不骗人）。LAMMPS 有 <code>fix pimd</code> 这一格是很多人没想到的事实——它是经典势上的正牌 PIMD，也就是本站第 10 章那台引擎的"产品版"。</p>
<h2>单位：出新手村第一事故源</h2>
<table class="nums"><thead><tr><th>量</th><td>本站（原子单位）</td><td>软件默认</td><td>换算</td></tr></thead><tbody>
<tr><th>能量</th><td>Hartree</td><td>CP2K Ha、<b>QE Ry</b>、LAMMPS kcal/mol、OpenMM kJ/mol</td><td>1 Ha = 2 Ry = 2625.5 kJ/mol = 627.51 kcal/mol = 27.2114 eV</td></tr>
<tr><th>长度</th><td>a₀</td><td>Å（CP2K/LAMMPS）、nm（OpenMM）、bohr（QE 的 celldm）</td><td>1 a₀ = 0.529177 Å = 0.0529177 nm</td></tr>
<tr><th>时间</th><td>ħ/E_h</td><td>fs（CP2K TIMESTEP、LAMMPS real）、ps（OpenMM）、a.u.（QE）</td><td>1 a.u. = 0.0241888 fs ⇒ <b>1 fs = 41.34 a.u.</b></td></tr>
<tr><th>温度</th><td>k_B·T（就是能量）</td><td>K（全部）</td><td>1 K = 3.16681×10⁻⁶ Ha；本站页面所有 temp 一律是能量</td></tr>
<tr><th>压强</th><td>本站没有这一层（不变胞）</td><td>bar / kbar / atm</td><td>本站第 11 章的"没有声子谱与 Green–Kubo"就是这一层缺失的代价</td></tr>
</tbody></table>
<p>最狠的两个坑：<b>QE 的 ecutwfc 是 Ry</b>（与 Ha 差正好 2 倍），以及 <b>fs 与 a.u. 差 41 倍</b>（把 CP2K 的 TIMESTEP 0.5 抄进本站的 dt 会把步长放大 20 倍）。本站所有页面都在原子单位里生活，这一层的肌肉记忆要在出门前练好：任何跨软件的对照，第一步是把两边都换算成同一套单位再比第 3 位有效数字。</p>
<h2>代价账：本站敢把"on-the-fly"当真是当的</h2>
<p>本页的耗时柱是<b>本机实测</b>（中位数，随机器变，换台机器要重看），量的是本站自己每一步的代价：闭式能量在 n 个基函数下是微秒级、MME 一步（3+2N 个坐标）也是微秒级、珠环的一次性质检查在 P=96 时仍在毫秒内。正因为如此，第 4 章那句"每步现算一次电子"、第 10 章那句"P 颗珠子乘上百万步"在教学模型里是<b>真能跑完的</b>。真软件每步要解一次电子结构，其成本取决于基组大小、截断、SCF 收敛与并行规模——<b>本站不替你报这些数</b>（换台机器结论就变，报出来就是假精确）。你该带走的是本站这条可以自己量的斜率，和一句判断：凡遇到"on-the-fly AIMD 跑了 10⁶ 步"的论文，先问它每步在算什么、再按本页的斜率自己估一遍代价。</p>
<h2>毕业检查单（本站真的能回答的 12 问）</h2>
<ol class="steps">
<li>闭式能量、数值梯度、HF 力、Pulay 力：四条你现在能互相验证吗？（第 3 章）</li>
<li>能量守恒不等于力正确、力正确不等于系综正确——三条体检分别是什么？（第 1/5 章）</li>
<li>NH 给对的是温度还是分布？你的判据是几阶矩？（第 5 章）</li>
<li>恒温器的功账 ΔE−ΣW 为什么必须打平？（第 11 章）</li>
<li>切一根跨边界的键丢掉的是哪一项，闭式是什么？（第 9 章：(o−hS)/(1+S)=0.096160 Ha）</li>
<li>ghost 造出来的阱有多深，靠什么？（第 12 章：0.00210 Ha 纯 BSSE）</li>
<li>排除表排掉的量必须等于什么？（第 12 章：Zq/d，能手算）</li>
<li>把方向写死要罚多少钱，为什么能量体检抓不到？（第 13 章：7.6~31.9 kJ/mol 且会翻符号）</li>
<li>P 颗珠子的收敛阶与"墙"的三条通路？（第 10 章）</li>
<li>蓝月亮恒等式的两边各是什么？（第 7 章）</li>
<li>你手上这份输入文件里，哪些数是三层截断给的、哪些是物理给的？（本章第 2 节）</li>
<li>坐标、能量、时间、温度四件事的单位分别是什么？（本章最后那张表）</li>
</ol>
<p>接 <a href="chapter-13.html">第 13 章</a>（p 型伪键与方向的价格，本章 QM/MM 那一行的来源）、<a href="chapter-12.html">第 12 章</a>（排除表与旋转不变性）、<a href="chapter-11.html">第 11 章</a>（CSVR/OU 那一格）、<a href="chapter-10.html">第 10 章</a>（fix pimd 那一格）、<a href="../QM/chapter-22.html">QM 站第 22 章</a>（分子电子结构侧的同一座桥，两边合起来正好覆盖"电子—力—轨迹—速率"整条链）、<a href="../MD/index.html">MD 站</a>（恒温器、自由能、粗粒化的完整版生态）。<b>本章刻意没做的三件事</b>：一是 VASP/Gaussian 这类闭源代码的输入文件（能说的只有"PAW 在 POTCAR 里、ONIOM 是它的 link atom 说法"，抄一份不能验证的输入没有意义）；二是别家代码的计时与精度（机器与截断未知，报了就是假精确）；三是本站各模块的"移植工程"（把 PB 换成真 SCF 需要 ERI 与 McMurchie–Davidson，那是 QM 站第 14 章的活）。<b>下一步</b>：方法分层页 <code>topic-methods.html</code>——BO/CP/Ehrenfest/RP 四条动力学路线与恒温器、采样器的选择表，把这一章散落各页的"该用哪个"合成一张。</p>`,

  sim(cfg, api) {
    const A0 = 0.30, KJ = 2625.5, KB = 3.16681e-6, MU = 918.076, KEQ = 0.09152;
    let mod = cfg.mod === undefined ? 0 : Math.round(cfg.mod);
    let sw = cfg.sw === undefined ? 0 : Math.round(cfg.sw);
    let n = cfg.n === undefined ? 4 : Math.round(cfg.n);
    let P = cfg.P === undefined ? 24 : Math.round(cfg.P);
    let shown = 1, cache = null, T = null;
    const t0 = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());
    /* 中位耗时（μs）。浏览器里 performance.now() 有微秒级地板：单次计时会把便宜的调用读成 0，
       而"每次只测一个调用、再取中位"更糟——一半以上的样本被量化到 0，中位就成了 0。
       做法：先探一次，把每批的调用数加倍直到整批跨过 ~0.6 ms，再取几批的中位除以批大小。 */
    function med(fn, reps, warm) {
      for (let i = 0; i < (warm === undefined ? 1 : warm); i++) fn();
      let blk = 8, one = 0;
      for (let k = 0; k < 8; k++) {
        const a = t0(); for (let j = 0; j < blk; j++) fn(); one = (t0() - a) * 1000 / blk;
        if (one * blk > 250 || blk > 65536) break;
        blk = one < 1 ? blk * 16 : blk * 4;
      }
      const v = [], ns = Math.max(2, Math.min(reps === undefined ? 3 : reps, 3));
      for (let i = 0; i < ns; i++) { const a = t0(); for (let j = 0; j < blk; j++) fn(); v.push((t0() - a) * 1000 / blk); }
      v.sort((x, y) => x - y); return v[(v.length - 1) >> 1];
    }
    /* 本站侧：每个模块真跑一次并给出读数（表达式、值、耗时） */
    function live() {
      const k = mod + '|' + n + '|' + P;
      if (cache && cache.key === k) return cache;
      const nn = Math.max(2, Math.min(8, n));
      let out;
      if (mod === 0) {
        const bas = []; for (let i = 0; i < nn; i++) bas.push({ A: [1.9 * i, i % 2 ? 0.4 : -0.4, 0], a: A0 + 0.02 * i, Z: i ? 0 : 1, t: i >= nn - 1 ? 'y' : null });
        const f = () => AM.PB.energy({ bas });
        const e = f();
        out = { expr: 'AM.PB.energy(n=' + nn + ')', fmt: e.E.toFixed(6) + ' Ha｜λ_min(S)=' + e.smin.toExponential(2), us: med(f), extra: '矩阵元 ' + (nn * (nn + 1) / 2) + ' 对，全部闭式' };
      } else if (mod === 1) {
        const D = new AM.Dimer(A0), R = 2.4;
        const f = () => { D.fNum(R); D.fHF(R); D.fFull(R); };
        f();
        const a = D.fNum(R), b = D.fHF(R), c = D.fFull(R);
        out = { expr: '数值梯度 / Hellmann–Feynman / 含 Pulay 的全', fmt: '数值−全 = ' + Math.abs(a - c).toExponential(2) + '，HF 差 ' + Math.abs(a - b).toExponential(3) + ' a.u.', us: med(f, 9, 3), extra: 'HF 与另两条的差就是 Pulay 项 ⇒ 守恒不等于正确（第 3 章）' };
      } else if (mod === 2) {
        const Q = new AM.QMMM(A0), R = 2.6, ch = [{ q: 0.6, p: [3.1, 0.4, 0] }];
        const f = () => { Q.at(R, ch, 'mech'); Q.at(R, ch, 'frozen'); Q.at(R, ch, 'self'); };
        const e = ['mech', 'frozen', 'self'].map(m => Q.at(R, ch, m).E);
        out = { expr: '三档嵌入 @R=2.6、q=0.6 在 (3.1,0.4)', fmt: '力学−自洽 ' + (e[0] - e[2]).toFixed(6) + '｜冻结−自洽 ' + (e[1] - e[2]).toFixed(6) + ' Ha', us: med(f, 9, 3), extra: '前者=感应项、后者=弛豫项（第 9 章：0.000848 与 0.06979 是这两笔）' };
      } else if (mod === 3) {
        const E = new AM.MME({ alpha: A0, mu: MU, mq: 2000, eps: 0.02, sig: 1.2, D: 4.0, kc: 0.02, qtot: 0.2 });
        const N = Math.max(2, Math.min(4, nn)), Tset = 253, kT = Tset * KB;   /* 演示用的 OU 跑控制在 12 步：每步都是真 on-the-fly，别把对照台跑成第 11 章 */
        const rg = AM.rng(20260925), rng = () => rg.u();
        /* 精确 OU 的闭式对照：冷启动（v=0）跑 nst 步 ⇒ 每自由度 ⟨v²⟩ 应给 (1−c^{2n})·kT/M */
        const fresh = () => { const s = { X: 0, Y: 0, R: 2.3994, p: E.ring(N) }, v = { X: 0, Y: 0, R: 0, p: [] }; for (let i = 0; i < N; i++) v.p.push([0, 0]); return { s, v }; };
        let st = fresh();
        for (let i = 0; i < 12; i++) E.step(st.s, st.v, 6, kT, 2, 'mm', rng);
        const cc = Math.exp(-2 * 6 / 2000), pred = (1 - cc ** 24) * kT / E.MQ;
        let vm = 0; for (const q of st.v.p) vm += q[0] * q[0] + q[1] * q[1];
        vm /= 2 * N; st = fresh();
        out = { expr: 'AM.MME 一步（N=' + N + ' ⇒ 3+2N=' + (3 + 2 * N) + ' 个坐标）', fmt: '冷启动 40 步 ⟨v²⟩/自由度=' + vm.toExponential(3) + ' vs 闭式 ' + pred.toExponential(3), us: med(() => E.step(st.s, st.v, 6, kT, 2, 'mm', rng), 9, 3), extra: '每步 2×(3+2N) 次能量、每次一次自洽 ⇒ 这就是真软件"每步解电子"的形状' };
      } else if (mod === 4) {
        const rp = new AM.RP(KEQ, MU), b253 = 1 / (253 * KB), TcK = rp.Tc / KB, bhi = 1 / (4 * TcK * KB);
        const f = () => AM.RP.parRate(bhi, rp.wB);
        const enh = f() / (rp.wB / (2 * Math.PI)), sn = Math.sin(b253 * rp.wB);
        out = { expr: 'βω‡@253K = ' + (b253 * rp.wB).toFixed(2) + ' vs 2π = 6.28', fmt: 'sin(βω‡)=' + sn.toFixed(3) + ' ⇒ 墙下闭式给负速率（失效）；T=4Tc 增强 ' + enh.toFixed(2), us: med(f, 41), extra: '墙 T_c=ω‡/2π=' + TcK.toFixed(1) + ' K ⇒ 软件里的"经典速率"就是这里取 κ=1' };
      } else if (mod === 5) {
        const R = 2.6, Q = new AM.QMMM(A0);
        const two = [{ A: [-R / 2, 0, 0], a: A0, Z: 1 }, { A: [R / 2, 0, 0], a: A0, Z: 1 }];
        const cut = [{ A: [-R / 2, 0, 0], a: A0, Z: 1 }], dch = [{ q: 1, p: [R / 2, 0, 0], dead: true }];
        const full = AM.PB.energy({ bas: two }).E;
        const link = AM.PB.energy({ bas: two.slice(), mm: dch }).E;
        const linksp = AM.PB.energy({ bas: two.slice().concat([{ A: [R / 2, 0, 0], a: 0.2, Z: 0, t: [1, 0, 0] }]), mm: dch }).E;
        const f = () => { AM.PB.energy({ bas: cut, mm: [{ q: 1, p: [R / 2, 0, 0] }] }); AM.PB.energy({ bas: two.slice(), mm: dch }); AM.PB.energy({ bas: two.slice().concat([{ A: [R / 2, 0, 0], a: 0.2, Z: 0, t: [1, 0, 0] }]), mm: dch }); };
        const e1 = AM.PB.energy({ bas: cut, mm: [{ q: 1, p: [R / 2, 0, 0] }] }).E;
        out = { expr: '切键 / link s / link sp @R=2.6', fmt: '切键高 ' + ((e1 - full) * KJ).toFixed(1) + ' kJ/mol｜link s 差 ' + ((link - full) * KJ).toExponential(1) + '｜link sp 低 ' + ((full - linksp) * KJ).toFixed(2), us: med(f, 21), extra: '丢的就是闭式共振项 −(o−hS)/(1+S)=' + (-Q.resonance(R)).toFixed(6) + ' Ha（第 9 章在它自己的 R 上是 0.096160）' };
      } else {
        const rp = new AM.RP(KEQ, MU), beta = 1 / (253 * KB);
        const f = () => { rp.topUnstable(P, beta); AM.RP.varXHO(P, beta, MU, rp.wHO); AM.RP.varXQuantum(beta, MU, rp.wHO); };
        const u = rp.topUnstable(P, beta), pred = AM.RP.unstableCount(P, beta, rp.wB);
        out = { expr: 'P=' + P + '：不稳模数 vs 有限-P 闭式', fmt: u.n + ' vs ' + pred + (u.n === pred ? ' ✓' : ' ✗'), us: med(f, 21), extra: '有限-P 墙 T_c(P)=' + (rp.TcFiniteP(P) / KB).toFixed(1) + ' K（连续极限 ' + (rp.Tc / KB).toFixed(1) + '）' };
      }
      cache = out; return out;
    }
    function step() {
      const d = DIALECT[mod][sw];
      shown = shown >= d.l.length + 2 ? 1 : shown + 1;                /* 打满后回到第一行：文本也是循环 */
    }
    function set(k, v) {
      if (k === 'mod') { mod = Math.round(v); shown = 1; }
      else if (k === 'sw') { sw = Math.round(v); shown = 1; }
      else if (k === 'n') n = Math.round(v); else if (k === 'P') P = Math.round(v);
      if (k === 'n' || k === 'P' || k === 'mod') cache = null;
      if (k === 'n' || k === 'P') { CD = null; CL = null; }                 /* 代价柱与规模曲线都是量出来的：参数一动就重量 */
    }
    function metrics() {
      const L = live(), d = DIALECT[mod][sw];
      const head = MODS[mod] + '｜本站：' + L.expr + ' ⇒ ' + L.fmt;
      const cost = '本机实测 ' + L.us.toFixed(1) + ' μs/次 ⇒ 10⁴ 步 ' + (L.us * 1e4 / 1e6).toFixed(2) + ' s、10⁶ 步 ' + (L.us * 1e6 / 1e6).toFixed(1) + ' s、10⁸ 步 ' + (L.us * 1e8 / 1e6 / 60).toFixed(1) + ' 分钟（真软件的每步成本本站不报：机器与截断都未知）';
      const text = d.l.slice(0, Math.min(shown, d.l.length)).map(x => x.trim().slice(0, 30)).join(' ⏎ ') + (shown > d.l.length ? ' ⏎ ↳ ' + d.p.slice(0, 40) : '');
      const u = UNITS[mod === 0 ? 0 : mod === 6 ? 2 : mod === 3 ? 3 : 1];
      return [head + '｜' + L.extra,
        SW[sw] + '（第 ' + (mod + 1) + '/7 格，已打 ' + Math.min(shown, d.l.length) + '/' + d.l.length + (shown > d.l.length ? ' 行 + 坑）：' : ' 行）：') + text,
        '本站答不了的那一笔：' + d.g,
        cost + '｜单位：' + u[0] + ' ' + u[3] + '↔' + (u === UNITS[0] ? '2625.5 kJ/mol、QE 还要乘 2（Ry）' : u === UNITS[1] ? '0.529 Å' : u === UNITS[2] ? '0.0242 fs ⇒ 1 fs=41.34 a.u.' : '1 K=3.17×10⁻⁶ Ha')];
    }
    function draw(ctx, W, H) {
      const L = live(), d = DIALECT[mod][sw];
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      const px = 8, py = 14, pw = 340, ph = 210, cx = px + pw / 2, cy = py + ph / 2;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, py, pw, ph);
      ctx.fillStyle = AM.colors.text; ctx.font = '11px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ctx.fillText(MODS[mod] + '：本站实景', px + 5, py + 4);
      /* 七个模块共用一套"画一条曲线 + 摆几个点"的浓缩示意，数据全部来自本站引擎 */
      const sc = (pw / 2 - 26) / 3.4, V = (x, y) => [cx + x * sc, cy - y * sc];
      if (mod === 0 || mod === 5) {                            /* 势面/边界：E(R) 或两区示意 */
        const two = (R) => AM.PB.energy({ bas: [{ A: [-R / 2, 0, 0], a: A0, Z: 1 }, { A: [R / 2, 0, 0], a: A0, Z: 1 }] }).E;
        let lo = Infinity, hi = -Infinity; const vs = [];
        for (let i = 0; i <= 60; i++) { const R = 1.4 + 4 * i / 60, e = two(R); vs.push([R, e]); lo = Math.min(lo, e); hi = Math.max(hi, e); }
        ctx.strokeStyle = AM.colors.cyan; ctx.beginPath();
        vs.forEach((q, i) => { const p = V(1.4 + 4 * i / 60, -(q[1] - lo) / (hi - lo) * 2.4 + 1.2); i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); });
        ctx.stroke();
        ctx.fillStyle = AM.colors.green; ctx.fillText('E(R)：闭式 LCAO（本站第 2 章）', px + 6, py + 20);
        if (mod === 5) {
          ctx.strokeStyle = 'rgba(85,217,239,.5)'; ctx.setLineDash([4, 4]); ctx.beginPath(); ctx.moveTo(cx, py + 26); ctx.lineTo(cx, py + ph - 6); ctx.stroke(); ctx.setLineDash([]);
          ctx.fillStyle = AM.colors.green; ctx.beginPath(); ctx.arc(cx - 34, cy + 40, 6, 0, 7); ctx.fill();
          ctx.fillStyle = AM.colors.red; ctx.beginPath(); ctx.arc(cx + 30, cy + 40, 6, 0, 7); ctx.fill();
          ctx.fillStyle = AM.colors.text; ctx.fillText('QM 区｜MM 区', cx - 66, cy + 54); ctx.fillText('+link', cx + 12, cy + 54);
        }
      } else if (mod === 1) {                                  /* 三条力重合 */
        const D = new AM.Dimer(A0); ctx.strokeStyle = AM.colors.cyan; ctx.beginPath();
        for (let i = 0; i <= 60; i++) { const R = 1.5 + 3 * i / 60, f = D.fHF(R); const p = V(R - 3, f); i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
        ctx.stroke(); ctx.strokeStyle = AM.colors.amber; ctx.beginPath();
        for (let i = 0; i <= 60; i++) { const R = 1.5 + 3 * i / 60, p = V(R - 3, D.fNum(R)); i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
        ctx.stroke(); ctx.fillStyle = AM.colors.text; ctx.fillText('F_HF（青）与 F_数值（琥珀）逐位重合', px + 6, py + 20);
      } else if (mod === 2) {                                  /* 相空间轨道 */
        const D = new AM.Dimer(A0); let R = 2.4, v = 0; const dt = 12, m = 4 * MU;
        ctx.strokeStyle = AM.colors.purple; ctx.beginPath();
        for (let i = 0; i < 900; i++) { const h = 1e-5, F = -(D.at(R + h).Eg - D.at(R - h).Eg) / (2 * h); v += dt * F / m; R += dt * v; const p = V((R - 2.4) * 3, v * 90); i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
        ctx.stroke(); ctx.fillStyle = AM.colors.text; ctx.fillText('BO 主循环里的相空间轨道（本站第 4 章）', px + 6, py + 20);
      } else if (mod === 3) {                                  /* 恒温下的键与环境环 */
        const E = new AM.MME({ alpha: A0, mu: MU, mq: 2000, eps: 0.02, sig: 1.2, D: 4.0, kc: 0.02, qtot: 0.2 });
        const N = Math.max(1, Math.min(8, n)); const s = { X: 0, Y: 0, R: 2.3994, p: E.ring(N) };
        ctx.strokeStyle = AM.colors.axis; ctx.beginPath(); ctx.arc(cx, cy + 10, 1.15 * sc, 0, 7); ctx.stroke();
        for (const q of s.p) { const p = V(q[0], q[1]); ctx.fillStyle = AM.colors.red; ctx.beginPath(); ctx.arc(p[0], p[1], 4.5, 0, 7); ctx.fill(); }
        ctx.strokeStyle = AM.colors.green; ctx.lineWidth = 2.4; ctx.beginPath(); ctx.moveTo(cx - 0.6 * sc, cy + 10); ctx.lineTo(cx + 0.6 * sc, cy + 10); ctx.stroke(); ctx.lineWidth = 1;
        ctx.fillStyle = AM.colors.text; ctx.fillText('N=' + N + ' 个 MM 电荷的笼 + 被研究的键（第 11 章）', px + 6, py + 20);
      } else if (mod === 4) {                                  /* 双阱与约束
            */
        const rp = new AM.RP(KEQ, MU); ctx.strokeStyle = AM.colors.cyan; ctx.beginPath();
        for (let i = 0; i <= 80; i++) { const x = -1.6 + 3.2 * i / 80, p = V(x * 1.1, -rp.V(x) * 400 + 0.9); i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
        ctx.stroke(); ctx.strokeStyle = AM.colors.amber; ctx.setLineDash([3, 3]); ctx.beginPath(); ctx.moveTo(V(0.5, -1.4)[0], py + 26); ctx.lineTo(V(0.5, -1.4)[0], py + ph - 8); ctx.stroke(); ctx.setLineDash([]);
        ctx.fillStyle = AM.colors.text; ctx.fillText('双阱 + 约束面 c（蓝月亮，第 7 章）', px + 6, py + 20);
      } else {                                                 /* 珠环 */
        const rr = 1.1; ctx.strokeStyle = AM.colors.purple; ctx.beginPath();
        for (let i = 0; i <= P; i++) { const a = 2 * Math.PI * i / P, p = V(rr * Math.cos(a), rr * Math.sin(a)); i ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
        ctx.stroke();
        for (let i = 0; i < P; i++) { const a = 2 * Math.PI * i / P, p = V(rr * Math.cos(a), rr * Math.sin(a)); ctx.fillStyle = i < 3 ? AM.colors.amber : AM.colors.cyan; ctx.beginPath(); ctx.arc(p[0], p[1], 3.4, 0, 7); ctx.fill(); }
        ctx.fillStyle = AM.colors.text; ctx.fillText('P=' + P + ' 颗珠子（琥珀=不稳模那几档）', px + 6, py + 20);
      }
      /* 中栏：本站实算读数 */
      const bx = 360, bw = 208;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(bx, py, bw, ph);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('本站实算（本机）', bx + 5, py + 4);
      const rows = [L.expr, L.fmt, L.extra, L.us.toFixed(1) + ' μs/次（中位）'];
      rows.forEach((t, i) => {
        ctx.fillStyle = i === 3 ? AM.colors.green : AM.colors.cyan;
        const y = py + 22 + i * 30;
        for (let j = 0; j * 22 < bw - 12 && String(t).slice(j * 22, j * 22 + 22); j++) ctx.fillText(String(t).slice(j * 22, j * 22 + 22), bx + 6, y + j * 12);
      });
      /* 右栏：方言 */
      const rx = 582, rw = W - 590;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(rx, py, rw, ph);
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('方言：' + SW[sw] + '（' + MODS[mod] + '）', rx + 5, py + 4);
      d.l.slice(0, shown).forEach((t, i) => {
        const s = String(t);
        ctx.fillStyle = /^\s*&/.test(s) ? AM.colors.cyan : /^\s*#|^[A-Z_]+\s*=/.test(s) ? AM.colors.amber : s.indexOf('!') >= 0 ? AM.colors.text : AM.colors.purple;
        ctx.fillText(s.slice(0, 40), rx + 5, py + 20 + i * 13);
        if (s.length > 40) ctx.fillText("…" + s.slice(40, 64), rx + 5, py + 33 + i * 13);
      });
      if (shown > d.l.length) { ctx.fillStyle = AM.colors.amber; ctx.fillText('↳ ' + d.p.slice(0, 42), rx + 5, py + 20 + d.l.length * 13); if (d.p.length > 42) ctx.fillText(d.p.slice(42, 84), rx + 5, py + 33 + d.l.length * 13); }
      /* 下横条：代价账 */
      const gy = py + ph + 6, gh = H - gy - 22;
      ctx.strokeStyle = AM.colors.axis; ctx.strokeRect(px, gy, W - 16, gh);
      ctx.fillStyle = AM.colors.text; ctx.fillText('本站代价账（本机实测）：' + MODS[mod] + ' 每步 ' + L.us.toFixed(1) + ' μs ⇒ 横轴步数、纵轴墙钟（log）', px + 6, gy + 5);
      const us = Math.max(1e-3, L.us);
      for (let i = 0; i <= 40; i++) {
        const lg = 2 + 8 * i / 40, sec = us * Math.pow(10, lg) / 1e6;
        const x = px + 8 + (W - 34) * i / 40, y = gy + gh - 6 - (Math.log10(Math.max(1e-6, sec)) + 6) / 10 * (gh - 18);
        ctx.strokeStyle = AM.colors.green; ctx.beginPath(); ctx.moveTo(x, gy + gh - 6); ctx.lineTo(x, Math.max(gy + 12, y)); ctx.stroke();
        if (i % 8 === 0) { ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('10^' + lg.toFixed(0) + ' 步', x, gy + gh - 6); }
      }
      ctx.fillStyle = AM.colors.text; ctx.textAlign = 'left'; ctx.fillText('运行 = 逐行打方言；打满后接着露出"这一格最容易踩的坑"。', 8, H - 8);
    }
    let CD = null, CL = null;
    /* 规模标度只随 n 变（MME 那一档改成"调用次数"这条解析线 + 当前 N 的一个实测点：
       on-the-fly 的每步成本 ∝ 差分次数 2(3+2N)，量它比逐步计时便宜三个量级，也更耐机器差异）*/
    function ladders() {
      if (CL && CL.key === n) return CL;
      const bas = (k) => { const b = []; for (let i = 0; i < k; i++) b.push({ A: [1.9 * i, i % 2 ? 0.4 : -0.4, 0], a: A0 + 0.02 * i, Z: i ? 0 : 1, t: i >= k - 1 ? 'y' : null }); return b; };
      const ns = [], cs1 = [], cs3 = [];
      for (let k = 2; k <= 10; k += 2) { ns.push(k); cs1.push(med(() => AM.PB.energy({ bas: bas(k) }), 3, 1)); }
      const rp = new AM.RP(KEQ, MU), beta = 1 / (253 * KB);
      for (const k of ns) cs3.push(med(() => { rp.topUnstable(k * 10, beta); AM.RP.varXHO(k * 10, beta, MU, rp.wHO); }, 3, 1));
      const E = new AM.MME({ alpha: A0, mu: MU, mq: 2000, eps: 0.02, sig: 1.2, D: 4.0, kc: 0.02, qtot: 0.2 }), rg = AM.rng(7), ru = () => rg.u();
      const cs2 = [2, 4].map(k => med(() => { const s = { X: 0, Y: 0, R: 2.3994, p: E.ring(k) }, v = { X: 0, Y: 0, R: 0, p: [] }; for (let i = 0; i < k; i++) v.p.push([0, 0]); return E.step(s, v, 6, 8e-4, 2, 'mm', ru); }, 3, 0));
      CL = { key: n, ns, cs1, cs2, cs3 }; return CL;
    }
    function chartData() {
      const key = n + '|' + P;
      if (CD && CD.key === key) return CD;
      const sv = mod; let cost = [];
      for (let m = 0; m < 7; m++) { mod = m; cache = null; cost.push(live().us); }
      mod = sv; cache = null;
      const L = ladders();
      CD = { key, cost, ns: L.ns, cs1: L.cs1, cs3: L.cs3, cs2: L.cs2, mme: Math.max(2, Math.min(8, n)) };
      return CD;
    }
    function chart(ctx, W, H) {
      ctx.fillStyle = AM.colors.bg; ctx.fillRect(0, 0, W, H);
      const Ht = H - 122, D = chartData(), cost = D.cost;
      /* 上左：七模块的单步耗时（log10 μs），全部本机实测 */
      const p1 = { l: 46, r: W / 2 + 6, t: 10, b: 24 };
      AM.plot(ctx, W, Ht, p1, [{ x: cost.map((_, i) => i), y: cost.map(x => Math.log10(Math.max(1e-3, x))), color: AM.colors.cyan, w: 2.2, label: 'log₁₀(μs/次)，本机实测' },
        { x: [0, 6], y: [Math.log10(cost[mod]), Math.log10(cost[mod])], color: AM.colors.amber, w: 1.4, dash: [4, 3], label: '当前模块', row: 1 }],
        { x0: -0.3, x1: 6.3, xlabel: '七个模块的本站单步代价 (log₁₀ μs)' });
      /* 上右：规模标度 */
      const p2 = { l: W / 2 + 10, r: 14, t: 10, b: 24, keep: true };
      const ns = D.ns, cs1 = D.cs1, cs2 = D.cs2, cs3 = D.cs3;
      AM.plot(ctx, W, Ht, p2, [
        { x: ns, y: cs1.map(x => Math.log10(Math.max(1e-4, x))), color: AM.colors.cyan, w: 2, label: '闭式能量 PB（基组 n）' },
        { x: [2, 4], y: cs2.map(x => Math.log10(Math.max(1e-4, x))), color: AM.colors.green, w: 2, dash: [4, 3], label: 'OU 一步 MME（只量 N=2/4：每步 2(3+2N) 次自洽）', row: 1 },
        { x: ns, y: cs3.map(x => Math.log10(Math.max(1e-4, x))), color: AM.colors.purple, w: 1.6, dash: [2, 3], label: '珠环检查（P=10n）', row: 2 }
      ], { x0: 2, x1: 10, xlabel: '规模标度：log₁₀ μs vs n（本机）' });
      /* 下左：单位尺 */
      const q1 = { l: 46, r: (W - 46) / 2 + 8, t: Ht + 10, b: 22, keep: true };
      const ux = [0, 1, 2, 3, 4], uy = [0, Math.log10(0.529177), Math.log10(0.0241888), Math.log10(3.16681e-6), 0];
      AM.plot(ctx, W, H, q1, [
        { x: ux, y: uy, color: AM.colors.amber, w: 2, label: '1 个本站单位 = 软件单位的多少' },
        { x: [0, 4], y: [0, 0], color: AM.colors.text, w: 1, dash: [3, 3], label: '同量级线', row: 1 }
      ], { x0: -0.2, x1: 4.2, xlabel: '单位尺（log₁₀）：能量、Å、fs、K、压强' });
      ctx.fillStyle = AM.colors.text; ctx.font = '10px ui-monospace, Consolas, monospace'; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
      ['能量 Ha', '长度 a₀', '时间 ħ/E_h', '温度 k_B·T', '无这一层'].forEach((t, i) => ctx.fillText(t, q1.l + 6 + i * 76, q1.t + 62));
      /* 下右：方言覆盖矩阵（4 软件 × 7 模块：格子里有几个关键字行） */
      const q2 = { l: 46 + (W - 46) / 2, r: 8, t: Ht + 10, b: 22, keep: true };
      const mw = (W - q2.l - 12) / 7, mh = (H - q2.t - 30) / 4;
      for (let s2 = 0; s2 < 4; s2++) for (let m = 0; m < 7; m++) {
        const d = DIALECT[m][s2], has = d.l.join('').replace(/\s/g, '').length;
        ctx.fillStyle = has < 60 ? 'rgba(239,125,125,.35)' : 'rgba(85,217,239,' + (0.14 + Math.min(0.5, has / 700)).toFixed(2) + ')';
        ctx.fillRect(q2.l + 4 + m * mw, q2.t + 4 + s2 * mh, mw - 3, mh - 3);
        if (s2 === 0) { ctx.fillStyle = AM.colors.text; ctx.font = '9px ui-monospace, Consolas, monospace'; ctx.textAlign = 'center'; ctx.fillText((m + 1), q2.l + 4 + m * mw + mw / 2, q2.t + mh * 4 + 6); }
        if (m === 0) { ctx.fillStyle = AM.colors.text; ctx.textAlign = 'right'; ctx.fillText(SW[s2].slice(0, 9), q2.l - 2, q2.t + 6 + s2 * mh + mh / 3); }
      }
      ctx.textAlign = 'left'; ctx.fillStyle = AM.colors.text; ctx.font = '10px ui-monospace, Consolas, monospace';
      ctx.fillText('方言覆盖矩阵（列=模块 1-7，行=软件；暗=这一格软件生态里几乎没东西可写）', q2.l + 4, q2.t + mh * 4 + 16);
    }
    return { set, step, draw, chart, metrics };
  }
});
