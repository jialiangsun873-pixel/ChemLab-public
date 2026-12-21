// Notes are keyed by the trimmed source, so editing a file cannot shift the
// remaining explanations onto other lines. Keep the source byte-for-byte intact.
(() => {
'use strict';
const exact={
 "units lj":"用 Lennard–Jones 约化单位，长度以 σ 计。",
 "atom_style atomic":"把原子当作不带电的粒子，不设分子拓扑。",
 "boundary p p p":"三个方向都使用周期边界。",
 "region cell block 0 8 0 8 0 8":"定义边长 8 的立方区域 cell。",
 "create_box 1 cell":"用 cell 创建模拟盒，允许 1 种原子。",
 "create_atoms 1 single 2 4 4":"第一个粒子放在 (2, 4, 4)。",
 "create_atoms 1 single 3.500 4 4":"第二个粒子只沿 x 方向移动，间距为 {r} σ。",
 "mass 1 1.0":"把第 1 类粒子的质量设为 1。",
 "pair_style lj/cut 2.5":"使用截断 LJ 势，截断距离为 2.5 σ。",
 "pair_coeff 1 1 1.0 1.0":"两个 1 表示粒子类型，后两项设 ε 和 σ 为 1。",
 "pair_modify shift no tail no":"关闭势能平移和长程尾修正，便于对照原公式。",
 "thermo_style custom step pe":"热力学输出只列步数和势能。",
 "thermo_modify norm no":"输出整个体系的势能，避免按粒子数平均。",
 "dump out all custom 1 forces.dat id x fx":"每步向 forces.dat 写入编号、x 坐标和 x 方向受力。",
 "dump_modify out sort id":"按粒子编号排序，方便找到第二个粒子。",
 "run 0":"计算初始构型的能量与力，不推进时间。",
 "import openmm as mm":"导入 OpenMM，后面用 mm 调用。",
 "from openmm import unit":"导入物理单位，给坐标等量标明单位。",
 "sys = mm.System()":"建立空体系，后面添加粒子和相互作用。",
 "for _ in range(2):":"重复两次，每次添加一个粒子。",
 "sys.addParticle(1.0)":"添加一个质量为 1 Da 的粒子。",
 "lj = mm.CustomBondForce(\"4*eps*((sig/r)^12-(sig/r)^6)\")":"用自定义两体项写出 LJ 势，r 是粒子间距。",
 "lj.addGlobalParameter(\"sig\", 1.0)  # nm":"令 σ = 1 nm，决定距离尺度。",
 "lj.addGlobalParameter(\"eps\", 1.0)  # kJ/mol":"令 ε = 1 kJ/mol，决定势阱深度。",
 "lj.addBond(0, 1, [])":"只让编号 0、1 的粒子按上式相互作用。",
 "sys.addForce(lj)":"把这项 LJ 势加入体系。",
 "integ = mm.VerletIntegrator(0.001)":"创建 Verlet 积分器，步长 0.001 ps。",
 "ctx = mm.Context(sys, integ, mm.Platform.getPlatformByName(\"Reference\"))":"在 Reference 平台组合体系和积分器。",
 "ctx.setPositions([[2,4,4],[3.500,4,4]] * unit.nanometer)":"沿 x 轴放置两个粒子，距离为 {r} nm。",
 "s = ctx.getState(getEnergy=True, getForces=True)":"请求当前构型的势能和所有粒子的受力。",
 "print(s.getPotentialEnergy())":"输出体系势能。",
 "print(s.getForces()[1][0])":"取第二个粒子的 x 方向受力，正值表示向右。",
 "integrator = md-vv":"选择速度 Verlet 积分器。",
 "nsteps = 0":"只计算初态，不做时间演化。",
 "dt = 0.001":"时间步为 0.001 ps，即 1 fs。",
 "pbc = xyz":"在 x、y、z 三方向使用周期边界。",
 "comm-mode = None":"关闭周期性的质心运动移除。",
 "cutoff-scheme = Verlet":"采用 Verlet 邻居表方案。",
 "nstlist = 10":"设定邻居表更新间隔为 10 步。",
 "verlet-buffer-tolerance = -1":"关闭按能量漂移容差自动估算缓冲区。",
 "rlist = 2.7":"邻居表半径设为 2.7 nm，给粒子移动留出余量。",
 "coulombtype = Cut-off":"库仑相互作用使用截断法，本例粒子不带电。",
 "rcoulomb = 2.5":"静电实空间截断距离为 2.5 nm。",
 "vdwtype = Cut-off":"范德华相互作用采用截断法。",
 "vdw-modifier = None":"不对截断处的范德华势做平移或切换。",
 "rvdw = 2.5":"超过 2.5 nm 不再计算粒子间的 LJ 相互作用。",
 "DispCorr = no":"不添加色散长程修正。",
 "nstcalcenergy = 1":"每一步计算能量。",
 "nstenergy = 1":"每一步将能量写入能量文件。",
 "nstfout = 1":"每一步把力写入全精度轨迹。",
 "nstxout = 1":"每一步把坐标写入全精度轨迹。",
 "[ defaults ]":"开始设置拓扑的全局默认值。",
 "1  2  no":"采用 LJ 势和组合规则 2，不自动生成 1–4 对。",
 "[ atomtypes ]":"定义可用的原子类型。",
 "; name mass charge type sigma epsilon":"分号后是列名提示，程序不执行。",
 "LJ  1.0  0.0  A  1.0  1.0":"定义中性 LJ 原子，σ 为 1 nm，ε 为 1 kJ/mol。",
 "[ moleculetype ]":"开始定义一种分子。",
 "LJ  1":"分子名为 LJ，排除相隔一个键以内的非键作用。",
 "[ atoms ]":"列出该分子包含的原子。",
 "1 LJ 1 LJ LJ 1 0.0 1.0":"一个 LJ 原子构成一个分子，末两项是电荷与质量。",
 "[ system ]":"开始填写体系名称。",
 "Two uncharged particles":"体系标题，说明有两个不带电的粒子。",
 "[ molecules ]":"列出分子种类和数量。",
 "LJ  2":"放入两个 LJ 分子，与坐标文件对应。",
 "LJ pair (nm)":"坐标文件标题，长度用 nm。",
 "2":"接下来有两个粒子坐标。",
 "1LJ      LJ    1   2.000   4.000   4.000":"第 1 个粒子的坐标是 (2, 4, 4) nm。",
 "1LJ      LJ    2   3.500   4.000   4.000":"第二个粒子与第一个沿 x 相隔 {r} nm，须保留列宽。",
 "8.00000   8.00000   8.00000":"三个盒长均为 8 nm。",
 "from ase import Atoms":"导入 ASE 的原子集合类。",
 "from ase.calculators.lj import LennardJones":"导入 ASE 的 LJ 势计算器。",
 "atoms = Atoms(\"Ar2\", positions=[[0,0,0],[1.500,0,0]])":"沿 x 轴放两个氩原子，间距为 {r} Å。",
 "rc = 2.5":"截断距离设为 2.5 Å。",
 "atoms.calc = LennardJones(epsilon=1, sigma=1, rc=rc)":"指定 ε = 1 eV、σ = 1 Å，使用上面的截断距离。",
 "shift = 4*(rc**-12 - rc**-6)":"计算未平移的 LJ 势在截断点的值。",
 "print(\"U (eV)\", atoms.get_potential_energy()+shift)":"加回截断点势能，恢复原始 LJ 势的能量零点。",
 "print(\"Fx (eV/Angstrom)\", atoms.get_forces()[1,0])":"读取第二个氩原子沿 x 方向的力。",
 "lattice fcc 0.8":"建立面心立方晶格，约化数密度为 0.8。",
 "region cell block 0 5 0 5 0 5":"每个方向取 5 个晶格间距。",
 "create_atoms 1 box":"把模拟盒里的晶格点填上 1 类粒子。",
 "mass 1 1":"把第 1 类粒子的质量设为 1。",
 "pair_modify shift yes":"把势能平移到截断点为零，力不变。",
 "neighbor 0.3 bin":"邻居表额外留 0.3 的缓冲距离，按空间分箱搜索。",
 "neigh_modify every 1 delay 0 check yes":"每步检查位移，必要时重建邻居表。",
 "velocity all create 0.8 71283 mom yes dist gaussian":"按高斯分布初始化速度，目标温度 0.8，去除总动量。",
 "timestep 0.003":"每步推进 0.003 个约化时间单位。",
 "thermo_style custom step temp press pe ke etotal":"输出步数、温度、压力、势能、动能和总能量。",
 "thermo 100":"每 100 步输出一次热力学信息。",
 "fix free all nve":"对所有粒子做无热浴的 NVE 积分。",
 "run 1000":"用当前的积分设置运行 1000 步。",
 "unfix free":"移除名为 free 的积分器，避免重复推进。",
 "fix bath all nvt temp 0.8 0.8 0.3":"改用 NVT 积分，温度维持在 0.8，阻尼时间为 0.3。",
 "s = mm.System()":"创建一个空模拟体系。",
 "s.addParticle(1)":"添加质量为 1 Da 的粒子。",
 "step = mm.VerletIntegrator(0.005)  # ps":"步长为 0.005 ps，即 5 fs。",
 "c = mm.Context(s, step, mm.Platform.getPlatformByName(\"Reference\"))":"在 Reference 平台建立可执行的模拟。",
 "c.setPositions([[8, 8, 0]])":"初始坐标为 (8, 8, 0) nm。",
 "c.setVelocities([[1.8, 0.8, 0]])  # nm/ps":"设置速度分量，单位为 nm/ps。",
 "step.step(10)":"连续走 10 步，总时长 0.05 ps。",
 "print(c.getState(getPositions=True).getPositions()[0])":"输出第一个粒子的终点，核对 x₀ + vₓt。",
 "system = mm.System()":"创建空体系，准备加入一对原子。",
 "for mass in (12, 12):":"依次取两个质量值，都是 12 Da。",
 "system.addParticle(mass)":"把当前质量对应的原子加入体系。",
 "bond = mm.HarmonicBondForce()":"创建简谐键势，伸长和压缩都会升高能量。",
 "bond.addBond(0,1,0.15,10000)":"连接原子 0、1，平衡键长 0.15 nm，力常数 10000 kJ/(mol·nm²)。",
 "system.addForce(bond)":"让体系使用刚定义的键势。",
 "c = mm.Context(system,integ,mm.Platform.getPlatformByName(\"Reference\"))":"在 Reference 平台初始化体系与积分器。",
 "c.setPositions([[0,0,0],[0.17,0,0]])":"初始键长 0.17 nm，比平衡位置拉长 0.02 nm。",
 "print(c.getState(getForces=True).getForces()[1])":"读取第二个原子受到的回复力。",
 "mm.LocalEnergyMinimizer.minimize(c, 0.01, 200)":"最小化能量，力容差为 0.01 kJ/(mol·nm)，最多迭代 200 次。",
 "print(c.getState(getPositions=True).getPositions())":"读取优化后的位置，检查键长是否接近 0.15 nm。",
 "from math import radians":"导入角度转弧度函数。",
 "for _ in range(4):":"循环四次，构建四原子体系。",
 "s.addParticle(12)":"每次加入一个质量为 12 Da 的原子。",
 "a = mm.HarmonicAngleForce()":"创建简谐键角势。",
 "a.addAngle(0,1,2,radians(110),300)":"以原子 1 为顶点，平衡角 110°，力常数为 300 kJ/(mol·rad²)。",
 "t = mm.PeriodicTorsionForce()":"创建周期性二面角势。",
 "t.addTorsion(0,1,2,3,3,0.0,2.0)":"用四个原子定义三重周期扭转项，相位 0，系数 2 kJ/mol。",
 "t.setForceGroup(1)":"把扭转项分到第 1 组，便于单独读取。",
 "s.addForce(a)":"添加键角项，它保留在默认的第 0 组。",
 "s.addForce(t)":"添加扭转项。",
 "step = mm.VerletIntegrator(0.001)":"创建步长 1 fs 的 Verlet 积分器。",
 "c = mm.Context(s,step,mm.Platform.getPlatformByName(\"Reference\"))":"在 Reference 平台组合体系与积分器。",
 "c.setPositions([[0,0,0],[.15,0,0],[.15,.15,0],[.15,.15,.15]])":"给四个原子设置三维坐标，单位为 nm。",
 "for group in (0,1):":"先看第 0 组，再看第 1 组。",
 "print(c.getState(getEnergy=True,groups={group}).getPotentialEnergy())":"只计算并打印当前力组贡献的势能。",
 "for tol in (1e-3, 1e-4, 1e-5):":"逐次收紧 PME 的误差容差，比较结果。",
 "s.setDefaultPeriodicBoxVectors((3,0,0),(0,3,0),(0,0,3))":"三个盒矢量互相垂直，边长为 3 nm。",
 "f = mm.NonbondedForce()":"创建非键相互作用。",
 "f.setNonbondedMethod(f.PME)":"对周期静电使用粒子网格 Ewald 方法。",
 "f.setCutoffDistance(1.0)":"将实空间部分的截断距离设为 1 nm。",
 "f.setEwaldErrorTolerance(tol)":"使用本轮的 Ewald 误差容差。",
 "for q in (1,-1):":"依次设置正、负一个元电荷，保证总电荷为零。",
 "s.addParticle(20)":"添加质量为 20 Da 的粒子。",
 "f.addParticle(q, 0.3, 0.0)":"指定电荷、σ 和 ε。ε 为零，关闭 LJ 相互作用。",
 "s.addForce(f)":"把非键项加入体系。",
 "c = mm.Context(s,step,mm.Platform.getPlatformByName('Reference'))":"在 Reference 平台为这一轮建立模拟。",
 "c.setPositions([[1,1,1],[1.5,1,1]])":"把两电荷沿 x 方向相隔 0.5 nm 放置。",
 "print(tol, c.getState(getEnergy=True).getPotentialEnergy())":"同时打印容差和势能，观察收敛情况。",
 "del c":"释放本轮计算上下文。",
 "fix bath all nvt temp 1.4 1.4 0.3":"用 NVT 热浴在约化温度 1.4 下平衡。",
 "run 3000":"平衡 3000 步。",
 "unfix bath":"移除热浴，让后续轨迹自由演化。",
 "compute disp all msd com yes":"计算均方位移，扣除质心整体漂移。",
 "thermo_style custom step temp c_disp[4]":"输出步数、温度和三方向相加的均方位移。",
 "dump trj all custom 20 unwrapped.lammpstrj id type xu yu zu":"每 20 步保存一次跨越周期边界的展开坐标。",
 "dump_modify trj sort id":"把轨迹中各帧的粒子按编号排序。",
 "run 5000":"继续采样 5000 步，供扩散分析。",
 "import MDAnalysis as mda":"导入 MDAnalysis 读取轨迹。",
 "from MDAnalysis.analysis.msd import EinsteinMSD":"导入基于爱因斯坦关系的均方位移分析器。",
 "u = mda.Universe('unwrapped.lammpstrj',format='LAMMPSDUMP',":"打开上一步输出的 LAMMPS 轨迹。",
 "lammps_coordinate_convention='unwrapped')":"明确采用展开坐标，避免周期边界产生位移跳变。",
 "msd = EinsteinMSD(u, select='all', msd_type='xyz', fft=False).run()":"在三个方向计算全体原子的均方位移，直接求和。",
 "for lag, value in enumerate(msd.results.timeseries[:10]):":"取前 10 个时间延迟及对应的均方位移。",
 "print(lag * 20 * 0.003, value)":"每帧相隔 20 步，用步长换算时间后输出。",
 "integrator = md":"用蛙跳算法积分牛顿运动方程。",
 "dt = 0.002":"每步推进 0.002 ps，即 2 fs。",
 "nsteps = 5000":"运行 5000 步，合计 10 ps。",
 "continuation = no":"按新启动的模拟准备初始约束。",
 "gen-vel = yes":"重新生成初始速度。",
 "gen-temp = 300":"按 300 K 的分布生成速度。",
 "gen-seed = 1357":"固定随机种子，方便重复初始化。",
 "constraints = h-bonds":"约束与氢原子相连的键长。",
 "coulombtype = PME":"用 PME 处理长程静电作用。",
 "rcoulomb = 1.0":"静电实空间部分在 1 nm 截断。",
 "rvdw = 1.0":"范德华截断距离设为 1 nm。",
 "tcoupl = V-rescale":"采用带随机项的速度缩放恒温器。",
 "tc-grps = System":"把整个体系作为一个控温组。",
 "tau-t = 1.0":"温度耦合时间为 1 ps。",
 "ref-t = 300":"目标温度为 300 K。",
 "pcoupl = C-rescale":"用随机胞元缩放法控制压力。",
 "pcoupltype = isotropic":"三个方向按相同比例改变盒长。",
 "tau-p = 5.0":"压力耦合时间为 5 ps。",
 "ref-p = 1.0":"目标压力为 1 bar。",
 "compressibility = 4.5e-5":"等温压缩率为 4.5 × 10⁻⁵ bar⁻¹。",
 "nstenergy = 100":"每 100 步写出一次能量。",
 "structure pair.psf":"从 PSF 文件读取原子及成键关系。",
 "coordinates pair.pdb":"从 PDB 文件读取初始坐标。",
 "paraTypeCharmm on":"按 CHARMM 参数格式解析力场。",
 "parameters pair.prm":"指定要读取的力场参数文件。",
 "outputName heat":"给输出文件使用 heat 前缀。",
 "temperature 300":"按 300 K 初始化速度。",
 "timestep 1.0":"时间步长为 1 fs。",
 "exclude scaled1-4":"排除 1–2 和 1–3 作用，单独处理 1–4 作用。",
 "1-4scaling 1.0":"1–4 静电乘以 1，保持原强度。",
 "switching on":"开启范德华势的平滑切换。",
 "switchdist 10":"从 10 Å 开始平滑减弱范德华作用。",
 "cutoff 12":"短程作用在 12 Å 截断。",
 "pairlistdist 14":"邻居表半径为 14 Å，比截断距离多 2 Å。",
 "langevin on":"启用 Langevin 恒温器。",
 "langevinTemp 300":"把热浴温度设为 300 K。",
 "langevinDamping 1.0":"阻尼系数设为 1 ps⁻¹。",
 "langevinHydrogen on":"氢原子也参与 Langevin 控温。",
 "outputEnergies 10":"每 10 步输出一次能量。",
 "Short constant-volume test":"输入标题，标明这是短时定容测试。",
 "&cntrl":"开始 AMBER 的运行控制参数组。",
 "imin=0, irest=0, ntx=1,":"从坐标启动新的动力学计算，不读取重启速度。",
 "nstlim=5000, dt=0.002,":"运行 5000 步，每步 0.002 ps，总时长 10 ps。",
 "ntb=1, ntp=0, cut=9.0,":"使用定容周期盒，不控压，截断距离 9 Å。",
 "ntc=2, ntf=2,":"约束含氢键长，省去相应的键伸缩力计算。",
 "tempi=300, temp0=300, ntt=3, gamma_ln=1.0, ig=4421,":"初温和热浴均为 300 K，Langevin 碰撞频率 1 ps⁻¹，种子 4421。",
 "ntpr=100, ntwx=100, ioutfm=1,":"每 100 步打印能量并写入一帧 NetCDF 轨迹。",
 "/":"结束当前参数组。",
 "UNITS LENGTH=nm ENERGY=kJ/mol TIME=ps":"声明距离、能量和时间的单位。",
 "d: DISTANCE ATOMS=1,2":"把原子 1 和 2 的间距命名为 d。",
 "bias: METAD ARG=d SIGMA=0.02 HEIGHT=0.5 PACE=500 BIASFACTOR=10 TEMP=300 FILE=HILLS":"每 500 步沿 d 加偏置，宽度 0.02 nm，初始高度 0.5 kJ/mol。偏置因子为 10，历史写入 HILLS。",
 "PRINT STRIDE=50 ARG=d,bias.bias FILE=COLVAR":"每 50 步把距离和当前偏置能写入 COLVAR。",
 "colvarsTrajFrequency 100":"每 100 步输出一次集体变量轨迹。",
 "colvar {":"开始定义一个集体变量。",
 "name separation":"命名为 separation，供后面的偏置方法调用。",
 "width 0.1":"距离分箱宽度设为 0.1，单位随宿主程序。",
 "lowerBoundary 2.0":"距离采样网格从 2.0 开始。",
 "upperBoundary 8.0":"距离采样网格到 8.0 结束。",
 "distance {":"用两组原子的距离作为集体变量。",
 "group1 { atomNumbers 1 }":"第一组只包含原子 1。",
 "group2 { atomNumbers 2 }":"第二组只包含原子 2。",
 "}":"结束当前定义块。",
 "abf {":"开始配置自适应偏置力 ABF。",
 "colvars separation":"对刚才定义的 separation 施加偏置。",
 "fullSamples 500":"每个分箱累计 500 次采样后使用完整偏置。",
 "import numpy as np":"导入 NumPy，后续用 np 处理数组。",
 "for P in (1, 8, 16):":"比较 1、8 和 16 个珠子对同一粒子的描述。",
 "s.addParticle(1.0)":"加入质量为 1 Da 的粒子。",
 "f = mm.CustomExternalForce(\"5000*(x*x+y*y+z*z)\")":"定义三维谐势，粒子偏离原点时势能升高。",
 "f.addParticle(0, [])":"把外势施加给编号 0 的粒子。",
 "it = mm.RPMDIntegrator(P, 300, 10, 0.0001)":"用 P 个珠子做环聚合物动力学，温度 300 K，摩擦系数 10 ps⁻¹，步长 0.1 fs。",
 "it.setRandomNumberSeed(284)":"固定热浴随机种子。",
 "c = mm.Context(s, it, mm.Platform.getPlatformByName('Reference'))":"在 Reference 平台创建环聚合物模拟。",
 "for i in range(P):":"逐个初始化 P 个珠子。",
 "it.setPositions(i, [[0.01,0,0]])":"把每个珠子放在 x = 0.01 nm 处。",
 "it.setVelocities(i, [[0,0,0]])":"各珠子的初速度都设为零。",
 "it.step(500)":"演化 500 步，观察珠子如何散开。",
 "x = np.array([it.getState(i,getPositions=True).getPositions()[0][0].value_in_unit(mm.unit.nanometer) for i in range(P)])":"逐珠读取 x 坐标，统一换成 nm 并组成数组。",
 "print(P, \"spread (nm)\", x.std())":"输出珠子数和当前各珠子 x 坐标的标准差。",
 "del c, it":"释放本轮的上下文和积分器。",
 "<simulation>":"开始整个 i-PI 模拟配置。",
 "<output prefix=\"ring\">":"给输出文件设置 ring 前缀。",
 "<properties stride=\"10\" filename=\"out\">[step,temperature{kelvin},potential]</properties>":"每 10 步记录步数、开尔文温度和势能。",
 "</output>":"结束输出设置。",
 "<total_steps>500</total_steps>":"共运行 500 步。",
 "<ffsocket name=\"spring\" mode=\"unix\">":"定义名为 spring 的本地套接字力接口。",
 "<address>driver</address>":"地址名为 driver，外部计算程序要连接同一地址。",
 "</ffsocket>":"结束力接口定义。",
 "<system>":"开始定义被模拟的体系。",
 "<initialize nbeads=\"8\">":"将每个量子核表示为 8 个珠子。",
 "<file mode=\"xyz\">start.xyz</file>":"从 start.xyz 读取初始几何结构。",
 "<velocities mode=\"thermal\" units=\"kelvin\">300</velocities>":"按 300 K 的热分布初始化速度。",
 "</initialize>":"结束初态设置。",
 "<forces><force forcefield=\"spring\"/></forces>":"向名为 spring 的外部接口请求能量和力。",
 "<ensemble><temperature units=\"kelvin\">300</temperature></ensemble>":"指定目标温度 300 K。",
 "<motion mode=\"dynamics\">":"选择动力学演化。",
 "<dynamics mode=\"nvt\">":"采用恒温恒容的 NVT 系综。",
 "<timestep units=\"femtosecond\">0.1</timestep>":"时间步长为 0.1 fs。",
 "<thermostat mode=\"pile_l\"><tau units=\"femtosecond\">10</tau></thermostat>":"使用局域 PILE 恒温器，时间常数为 10 fs。",
 "</dynamics>":"结束积分参数设置。",
 "</motion>":"结束运动方式设置。",
 "</system>":"结束体系定义。",
 "</simulation>":"结束整个模拟配置。",
 "1":"XYZ 文件只有一个原子。",
 "# CELL(abcABC): 20 20 20 90 90 90 positions{angstrom} cell{angstrom}":"给出边长 20 Å、三夹角均为 90° 的盒子，并声明坐标单位。",
 "H 0.1 0 0":"氢原子的初始位置为 (0.1, 0, 0) Å。",
 "units metal":"采用金属单位制，长度用 Å，能量用 eV，时间用 ps。",
 "lattice fcc 3.615":"生成晶格常数为 3.615 Å 的面心立方结构。",
 "region sample block 0 4 0 4 0 4":"三个方向各取 4 个晶格间距。",
 "create_box 1 sample":"在 sample 区域建立含一种原子类型的模拟盒。",
 "pair_style eam":"选择嵌入原子法，描述金属的多体作用。",
 "pair_coeff * * Cu_u3.eam":"为铜原子读取 Cu_u3.eam 势文件。",
 "variable per equal pe/atoms":"用总势能除以原子数，定义每原子势能。",
 "thermo_style custom step pe v_per press":"依次输出步数、总势能、每原子势能和压力。",
 "from ase.build import bulk":"导入晶体结构生成函数。",
 "from ase.calculators.emt import EMT":"导入有效介质理论计算器。",
 "for a in (3.45, 3.55, 3.65, 3.75):":"依次测试四个晶格常数，单位为 Å。",
 "cu = bulk(\"Cu\",\"fcc\",a=a)":"按当前晶格常数建立面心立方铜。",
 "cu.calc = EMT()":"用 EMT 模型计算这份铜结构的能量。",
 "print(a, cu.get_potential_energy()/len(cu))":"打印晶格常数和每原子势能，比较哪一个更低。",
 "&GLOBAL":"开始设置 CP2K 任务的全局参数。",
 "PROJECT water":"项目名为 water，用于标识输出文件。",
 "RUN_TYPE ENERGY_FORCE":"在当前几何结构上计算能量和原子受力。",
 "&END GLOBAL":"结束全局设置。",
 "&FORCE_EVAL":"开始定义能量和力的计算方法。",
 "METHOD QUICKSTEP":"用 Quickstep 电子结构模块求能量和力。",
 "&DFT":"进入密度泛函计算设置。",
 "BASIS_SET_FILE_NAME BASIS_MOLOPT":"从 BASIS_MOLOPT 文件中查找基组。",
 "POTENTIAL_FILE_NAME GTH_POTENTIALS":"从 GTH_POTENTIALS 文件中查找赝势。",
 "&MGRID":"设置电子密度使用的多重网格。",
 "CUTOFF 450":"最细网格的能量截断设为 450 Ry。",
 "REL_CUTOFF 55":"以 55 Ry 的相对截断控制高斯函数分配到哪层网格。",
 "&END":"结束当前设置段。",
 "&POISSON":"设置静电泊松方程的边界条件和解法。",
 "PERIODIC NONE":"关闭三个方向的周期性，用于孤立分子。",
 "PSOLVER MT":"采用 Martyna–Tuckerman 泊松求解器。",
 "&SCF":"设置电子自洽迭代。",
 "EPS_SCF 1.0E-7":"电子自洽收敛阈值设为 10⁻⁷。",
 "MAX_SCF 100":"自洽循环最多迭代 100 次。",
 "&XC":"开始选择交换关联项。",
 "&XC_FUNCTIONAL PBE":"采用 PBE 交换关联泛函。",
 "&END DFT":"结束电子结构计算参数。",
 "&SUBSYS":"开始定义模拟盒、原子坐标及元素类型。",
 "&CELL":"开始定义模拟盒。",
 "ABC 12 12 12":"三个方向的盒长均为 12 Å。",
 "&COORD":"开始列出原子坐标。",
 "O  6.00000 6.00000 6.00000":"把氧放在 (6, 6, 6) Å，靠近盒子中心。",
 "H  6.00000 6.75716 6.58626":"第一个氢在氧的 y 正方向一侧。",
 "H  6.00000 5.24284 6.58626":"第二个氢与第一个氢关于 y = 6 Å 平面对称。",
 "&KIND H":"定义氢原子的基组和赝势。",
 "BASIS_SET DZVP-MOLOPT-GTH":"使用含极化函数的双 ζ 价层 MOLOPT 基组。",
 "POTENTIAL GTH-PBE-q1":"氢使用 GTH-PBE 赝势，显式处理 1 个电子。",
 "&KIND O":"定义氧原子的基组和赝势。",
 "POTENTIAL GTH-PBE-q6":"氧使用 GTH-PBE 赝势，显式处理 6 个价电子。",
 "&END SUBSYS":"结束模拟体系设置。",
 "&END FORCE_EVAL":"结束能量和力的计算设置。",
 "3":"XYZ 文件中共有 3 个原子。",
 "neutral water, Angstrom":"注释行，说明这是中性水分子，坐标以 Å 为单位。",
 "RUN_TYPE MD":"运行分子动力学，每一步都要重新计算力。",
 "&MOTION":"开始设置原子核如何运动。",
 "&MD":"进入分子动力学参数。",
 "ENSEMBLE NVE":"采用 NVE 系综，不接恒温器。",
 "STEPS 20":"只推进 20 步，适合检查输入。",
 "TIMESTEP 0.25":"每步 0.25 fs，20 步共 5 fs。",
 "TEMPERATURE 300":"初始温度为 300 K，NVE 过程中温度可以波动。",
 "&END MOTION":"结束原子运动设置。",
 "&CONTROL":"开始设置 pw.x 的运行方式。",
 "calculation = 'scf', prefix = 'h2',":"执行自洽场计算，用 h2 作为文件前缀。",
 "pseudo_dir = './', outdir = './', tprnfor = .true.":"从当前目录读赝势、写临时文件，并输出原子力。",
 "&SYSTEM":"开始设置模拟体系和平面波基组。",
 "ibrav = 0, nat = 2, ntyp = 1,":"手动提供晶胞矢量，体系有 2 个原子、1 种元素。",
 "ecutwfc = 60, ecutrho = 480, occupations = 'fixed'":"波函数和电荷密度截断分别为 60 和 480 Ry，固定轨道占据。",
 "&ELECTRONS":"设置电子自洽迭代。",
 "conv_thr = 1.0d-9":"自洽迭代的估计能量误差阈值为 10⁻⁹ Ry。",
 "ATOMIC_SPECIES":"开始列出元素、原子质量和赝势文件。",
 "H 1.008 H.pbe.UPF":"指定氢的质量为 1.008，使用 H.pbe.UPF 赝势。",
 "CELL_PARAMETERS angstrom":"以下三个晶胞矢量都用 Å。",
 "12 0 0":"第一个晶胞矢量沿 x，长度 12 Å。",
 "0 12 0":"第二个晶胞矢量沿 y，长度 12 Å。",
 "0 0 12":"第三个晶胞矢量沿 z，长度 12 Å。",
 "ATOMIC_POSITIONS angstrom":"使用以 Å 为单位的原子笛卡尔坐标。",
 "H 6 6 5.63":"把第一个氢放在 z = 5.63 Å。",
 "H 6 6 6.37":"第二个氢位于 z = 6.37 Å，键长为 0.74 Å。",
 "K_POINTS gamma":"只在布里渊区中心 Γ 点取样。",
 "SYSTEM = H2 box":"任务标题，说明在盒中计算氢分子。",
 "GGA = PE":"指定 PBE 交换关联泛函。",
 "ENCUT = 500":"平面波基组的能量截断为 500 eV。",
 "PREC = Accurate":"使用 Accurate 精度设置，影响网格等数值参数。",
 "EDIFF = 1E-7":"电子自洽循环的能量收敛阈值为 10⁻⁷ eV。",
 "ISMEAR = 0":"使用高斯展宽处理电子占据。",
 "SIGMA = 0.03":"高斯展宽宽度为 0.03 eV。",
 "IBRION = -1":"固定离子位置，不优化结构。",
 "NSW = 0":"离子步数为 0，只计算当前构型。",
 "LWAVE = .FALSE.":"不写出 WAVECAR 波函数文件。",
 "LCHARG = .FALSE.":"不写出 CHGCAR 电荷密度文件。",
 "H2 box":"POSCAR 标题行，说明是盒中的氢分子。",
 "1.0":"缩放因子为 1，晶格和笛卡尔坐标按原值使用。",
 "H":"体系只有一种元素氢，须与 POTCAR 顺序一致。",
 "Cartesian":"接下来的坐标按笛卡尔坐标解释。",
 "6 6 5.63":"第一个氢原子的 x、y、z 坐标，单位为 Å。",
 "6 6 6.37":"第二个氢沿 z 方向相隔 0.74 Å。",
 "Gamma only":"KPOINTS 标题，提示只采样 Γ 点。",
 "0":"设为 0，按下方参数自动生成网格。",
 "Gamma":"以 Γ 点为中心生成网格。",
 "1 1 1":"三个方向各取一个 k 点。",
 "0 0 0":"不对网格施加额外平移。",
 "from scipy.signal import periodogram, correlate":"导入功率谱估计和互相关函数。",
 "dt = 0.002  # ps":"相邻两个速度样本间隔 0.002 ps。",
 "t = np.arange(4000)*dt":"生成 4000 个等间隔采样时刻。",
 "v = np.cos(2*np.pi*5*t)":"构造频率为 5 THz 的余弦信号。",
 "acf = correlate(v,v,mode=\"full\")[len(t)-1:]":"计算速度与自身的相关，只留下非负延迟。",
 "print(\"Normalized C(0:3)\", acf[:3]/acf[0])":"用零延迟值归一化，输出前三个相关值。",
 "f, power = periodogram(v,fs=1/dt,window=\"hann\")":"用 Hann 窗减少频谱泄漏，采样频率为 1/dt。",
 "print(\"Peak (THz)\", f[power.argmax()])":"找到功率最大处的频率，检查是否回到 5 THz。",
 "rng = np.random.default_rng(42)":"把随机种子设为 42，便于重复采样。",
 "E = np.array([0., 1.])":"设两个状态的能量分别为 0 和 1，以 kBT 为单位。",
 "state = 0":"从低能态 0 开始。",
 "counts = np.zeros(2)":"给两个状态各准备一个计数器。",
 "for _ in range(50000):":"重复提议 50000 次。",
 "new = 1-state":"只有两个状态，每次都提议切换到另一个。",
 "if rng.random() < np.exp(E[state]-E[new]):":"下降一定接受，上升按玻尔兹曼因子接受。",
 "state = new":"接受时才更新当前状态。",
 "counts[state] += 1":"不论是否接受，都计入本轮实际停留的状态。",
 "print(\"Sample\", counts/counts.sum())":"把访问次数换算成采样概率。",
 "print(\"Exact\", np.exp(-E)/np.exp(-E).sum())":"直接归一化玻尔兹曼权重，与采样结果对照。",
 "from itertools import product":"导入笛卡尔积工具，列出所有自旋组合。",
 "x = np.array(list(product([-1,1],repeat=9))).reshape(-1,3,3)":"枚举 9 个 ±1 自旋的 512 种排布，排成 3×3 晶格。",
 "E = -(x*(np.roll(x,1,1)+np.roll(x,1,2))).sum((1,2))":"用循环移位找两方向近邻，每个相邻对只计一次。",
 "e, g = np.unique(E, return_counts=True)":"统计能级 e 和各能级包含的状态数 g。",
 "print(\"States\", sum(g))":"检查各能级的简并度之和是否为 512。",
 "for T in (1., 2.3, 4.):":"分别计算三个温度下的平均能量。",
 "w = g*np.exp(-e/T)":"每个能级的权重等于简并度乘玻尔兹曼因子。",
 "print(T, w@e/w.sum()/9)":"求加权平均能量，再除以 9 得到每个格点的平均值。",
 "psi = np.zeros(2**8)":"为 8 个二能级系统准备 256 个振幅。",
 "psi[[0,-1]] = 1/np.sqrt(2)":"只保留全 0 和全 1 两个状态，构成等权 GHZ 态。",
 "s = np.linalg.svd(psi.reshape(16,16),compute_uv=False)":"把前后各 4 个格点分成两组，求 16×16 矩阵的奇异值。",
 "p = s[s>1e-12]**2":"略去数值噪声，将奇异值平方得到 Schmidt 权重。",
 "print(\"Rank\", len(p))":"输出保留的非零奇异值个数。",
 "print(\"Entropy (bits)\", -p@np.log2(p))":"用以 2 为底的对数计算纠缠熵，单位是比特。",
 "print(\"Discarded weight\", sum(s[1:]**2))":"若只保留最大奇异值，输出其余项的总权重。",
 "import quimb.tensor as qtn":"导入 quimb 的张量网络模块。",
 "psi = qtn.MPS_ghz_state(8)":"直接构造 8 个格点的 GHZ 矩阵乘积态。",
 "print(psi.max_bond())":"检查整个网络的最大键维。",
 "print(psi.entropy(4))":"在第 4 个格点之后切开，求左右两半的纠缠熵。",
 "import torch":"导入 PyTorch。",
 "r = torch.tensor(1.5, dtype=torch.float64, requires_grad=True)":"把距离设为 1.5，启用双精度和梯度跟踪。",
 "def energy(r):":"定义只依赖距离 r 的势能函数。",
 "return 4*(r**-12 - r**-6)":"返回约化 LJ 势能，前项排斥，后项吸引。",
 "grad, = torch.autograd.grad(energy(r), r)":"自动求出势能对距离的导数。",
 "h = 1e-5":"取 10⁻⁵ 作为差分步长。",
 "fd = (energy(r+h)-energy(r-h))/(2*h)":"分别算左右两点的能量，用中心差分估计斜率。",
 "print(\"Forces\", -grad.item(), -fd.item())":"导数取负号得到力，对照自动微分与中心差分。",
 "from sklearn.linear_model import Ridge":"导入带 L2 正则项的岭回归。",
 "from sklearn.preprocessing import PolynomialFeatures":"导入多项式特征生成器。",
 "from sklearn.pipeline import make_pipeline":"把特征转换和回归串联起来。",
 "r = np.linspace(1, 1.8, 32)[:,None]":"在 1 到 1.8 之间取 32 个训练距离，排成单列。",
 "def U(x):":"定义用来生成标准答案的势能函数。",
 "return 4*(x**-12-x**-6)":"计算给定距离下的约化 LJ 势能。",
 "fit = make_pipeline(PolynomialFeatures(5), Ridge(alpha=1e-6))":"生成最高五次的多项式特征，再用岭回归拟合。",
 "fit.fit(r, U(r).ravel())":"用距离和对应势能训练模型。",
 "for x in (1.3, 2.2):":"分别选择训练范围内的 1.3 和范围外的 2.2。",
 "print(x, fit.predict([[x]])[0], U(x))":"同时输出预测值与解析值，比较插值和外推误差。",
 "from scipy.integrate import solve_ivp":"导入常微分方程初值求解器。",
 "nu = 0.1":"设无量纲运动黏度为 0.1。",
 "t = np.linspace(0,5,51)":"在 0 到 5 之间选 51 个输出时刻。",
 "s = solve_ivp(lambda t,a:-2*nu*a, (0,5), [1.], t_eval=t,":"从振幅 1 出发求解衰减方程，按 t 数组保存结果。",
 "rtol=1e-9, atol=1e-11)":"把相对误差和绝对误差容差分别设为 10⁻⁹ 和 10⁻¹¹。",
 "print(s.y[0,-1])":"读取最后一个时刻的振幅。",
 "print(\"Max error\", np.max(abs(s.y[0]-np.exp(-2*nu*t))))":"与指数衰减解析解逐点比较，输出最大绝对误差。",
 "from scipy.special import logsumexp":"导入稳定计算指数和对数的函数。",
 "V = np.array([0.,0.2,0.5,1.0,1.6,2.0])  # kBT":"给定六个状态的势能，以 kBT 为单位。",
 "boost = 0.2*np.maximum(1.5-V, 0)**2":"只在能量低于 1.5 的区域增加二次偏置。",
 "def prob(x):":"定义从对数权重求概率的函数。",
 "return np.exp(x-logsumexp(x))":"先减去对数归一化常数，再取指数得到概率。",
 "biased = prob(-V-boost)":"用加上偏置的势能计算采样概率。",
 "restored = prob(np.log(biased)+boost)":"在对数权重中加回偏置，重新归一化。",
 "print(\"Biased:\", biased)":"查看偏置改变后的状态分布。",
 "print(\"Max error:\", abs(restored-prob(-V)).max())":"将还原的概率与原始分布比较，报告最大误差。",
 "from pyscf import gto, scf, qmmm":"导入分子构造、自洽场及点电荷嵌入模块。",
 "mol = gto.M(atom=\"H 0 0 0; H 0 0 0.74\",":"构造氢分子，沿 z 方向放置两个氢。",
 "basis=\"cc-pvdz\", unit=\"Angstrom\")":"用 cc-pVDZ 基组，坐标单位为 Å。",
 "for charge in (0., -0.1):":"依次尝试零电荷和 −0.1 个元电荷。",
 "mf = qmmm.mm_charge(scf.RHF(mol), [[0,0,3]], [charge], unit=\"Angstrom\")":"在 (0, 0, 3) Å 加入点电荷，构造受它影响的 RHF 计算。",
 "e = mf.kernel()":"运行自洽场并保存能量。",
 "assert mf.converged":"检查自洽场是否收敛，失败时停止脚本。",
 "print(charge, e)":"输出外部电荷及相应能量，比较静电环境的影响。",
 "from scipy.stats import multivariate_normal":"导入多元正态分布工具。",
 "cov = np.array([[1., .5],[.5, 1.]])":"设置两变量方差都为 1，协方差为 0.5。",
 "x = rng.multivariate_normal([0,0],cov,100000)":"按这个协方差矩阵抽取 10 万个二维样本。",
 "print(\"MC\", (x>0).all(axis=1).mean())":"统计两个分量都为正的样本比例。",
 "print(\"CDF\", multivariate_normal.cdf([0,0],cov=cov))":"用累积分布求两分量均非正的概率，中心对称使其与正象限等概率。",
 "print(\"Eigenvalues\", np.linalg.eigvalsh(cov))":"检查协方差矩阵的特征值是否为正。",
 "print(\"Det\", np.linalg.det(cov))":"计算行列式，检查矩阵是否接近奇异。",
 "x = np.arange(100)":"创建编号 0 到 99 的一维格点。",
 "v = np.array([-1,0,1])[:,None]":"每个格点允许向左、静止、向右三种速度。",
 "w = np.array([1,4,1])[:,None]/6":"三个速度方向的权重依次为 1/6、4/6、1/6。",
 "f = w*(1 + .01*np.exp(-((x-50)/6)**2))":"在第 50 个格点附近叠加一个微小的高斯密度峰。",
 "mass = f.sum()":"记录初始总质量，供守恒检查。",
 "for step in range(20):":"重复 20 轮碰撞和迁移。",
 "rho = f.sum(axis=0)":"沿速度方向求和，得到每个格点的密度。",
 "u = (v*f).sum(axis=0)/rho":"用动量密度除以质量密度，得到局部流速。",
 "eq = w*rho*(1+3*v*u+4.5*(v*u)**2-1.5*u**2)":"根据密度和流速求三个方向的局部平衡分布。",
 "f += (eq-f)/0.9":"让分布向平衡值松弛，松弛时间为 0.9 个格子时间单位。",
 "f = np.array([np.roll(row, c) for row,c in zip(f, v[:,0])])":"按速度平移各分布，越界时从另一端返回。",
 "print(\"Mass error\", f.sum()-mass)":"输出总质量相对初值的变化量。",
 "print(\"Peak density\", f.sum(axis=0).max())":"找出最后一帧的最大密度。",
 "N, dx = 1024, 0.05":"设定 1024 个网格点，间距为 0.05，使用原子单位。",
 "x = (np.arange(N)-N//2)*dx":"把坐标原点放在网格中间。",
 "k = 2*np.pi*np.fft.fftfreq(N, dx)":"由网格间距构造傅里叶变换对应的波数。",
 "sigma = 1.0":"设初态位置概率分布的标准差为 1。",
 "psi = np.exp(-(x-2)**2/(4*sigma**2) + 3j*x)":"构造中心在 x = 2、平均波数为 3 的高斯波包。",
 "psi /= np.sqrt(np.sum(abs(psi)**2)*dx)":"用网格间距近似积分，将总概率归一化。",
 "print(\"Norm:\", np.sum(abs(psi)**2)*dx)":"输出总概率，检查是否接近 1。",
 "def width(grid, a):":"定义由振幅求分布宽度的函数。",
 "p = abs(a)**2 / np.sum(abs(a)**2)":"振幅取模平方，再归一化为离散概率。",
 "return np.sqrt(p @ (grid - p@grid)**2)":"求网格坐标相对均值的标准差。",
 "sx = width(x, psi)":"求位置空间的波包宽度。",
 "sp = width(k, np.fft.fft(psi))":"先做傅里叶变换，再求动量宽度。此处 ℏ = 1。",
 "print(\"dx, dp, product:\", sx, sp, sx*sp)":"同时输出两种宽度和乘积，检查不确定度。",
 "V = x*x/2":"取一维谐振子势 V = x²/2。",
 "step = 0.01j":"把虚数单位 i 乘进实时间步长 0.01。",
 "half = np.exp(-step*V/2)":"预先算好势能半步传播因子。",
 "kinetic = np.exp(-step*k*k/2)":"在波数空间计算动能整步传播因子。",
 "for i in range(100):":"连续演化 100 个时间步。",
 "psi = half*np.fft.ifft(kinetic*np.fft.fft(half*psi))":"依次推进半步势能、整步动能、半步势能。",
 "print(\"Norm, <x>:\", np.sum(abs(psi)**2)*dx, x @ abs(psi)**2*dx)":"检查总概率，并计算当前位置期望值。",
 "psi = np.exp(-(x-2)**2/(4*sigma**2))":"选一个中心偏离势阱最低点的实高斯波包。",
 "step = 0.01":"取虚时间步长 0.01，使高能成分更快衰减。",
 "for i in range(1000):":"重复 1000 次虚时传播。",
 "psi /= np.linalg.norm(psi)*np.sqrt(dx)":"每轮重新归一化，防止波函数整体衰减到零。",
 "Tpsi = np.fft.ifft(k*k/2*np.fft.fft(psi))":"转到波数空间施加动能算符，再变回位置空间。",
 "print(\"Energy:\", np.vdot(psi, Tpsi + V*psi).real*dx)":"计算哈密顿量的期望值，估计基态能量。",
 "psi = np.exp(-(x+8)**2/(4*sigma**2) + 3j*x)":"从 x = −8 处发射平均波数为 3 的波包。",
 "V = 8.0 * (abs(x) < 1.5/2)":"在原点附近设置高 8、宽 1.5 的矩形势垒。",
 "for i in range(550):":"演化 550 步，让波包与势垒相遇并分离。",
 "print(\"P(x > 3):\", np.sum(abs(psi[x > 3])**2)*dx)":"积分 x 大于 3 区域的概率，估计已透射的部分。",
 "L, lam = 10.0, 4.0":"设周期盒长为 10，余弦势振幅为 4。",
 "for M in (1, 2, 4, 8, 16):":"逐次扩大平面波基组，比较能量变化。",
 "k = 2*np.pi*np.arange(-M, M+1)/L":"生成从 −M 到 M 的 2M+1 个平面波波数。",
 "off = np.full(2*M, -lam/2)":"相邻平面波的耦合矩阵元为 −λ/2。",
 "H = np.diag(k*k/2) + np.diag(off, 1) + np.diag(off, -1)":"主对角线放动能，两侧次对角线放余弦势耦合。",
 "print(M, np.linalg.eigvalsh(H)[0])":"输出当前 M 和最低本征值，检查基态能量收敛。",
 "# QM 10, subspace |01>, |10>":"只在 01 和 10 组成的二维子空间中搜索。",
 "a, b = -1.052373245772859, 0.39793742484318045":"给定哈密顿量的前两个模型系数。",
 "c, d = -0.01128010425623538, 0.18093119978423156":"给定另两个系数，d 控制两个基矢之间的耦合。",
 "H = np.array([[a+2*b-c, 2*d], [2*d, a-2*b-c]])":"把四个系数组合成 2×2 哈密顿矩阵。",
 "theta = np.linspace(0, np.pi, 5001)":"在 0 到 π 之间取 5001 个试探角。",
 "C = np.array([np.cos(theta), np.sin(theta)])":"每列用余弦和正弦给出一个归一化试探态。",
 "E = (C * (H @ C)).sum(axis=0)":"计算每个试探态的能量期望值。",
 "print(\"Trial, exact:\", E.min(), np.linalg.eigvalsh(H)[0])":"比较扫描到的最低能量和直接对角化的结果。",
 "# One short step in a two-state linear model":"用含两个电子态的线性模型演示一次短时间更新。",
 "R, v, mass, dt = 1.0, 0.0, 900.0, 0.05":"依次设置核坐标、速度、质量和时间步。",
 "c = np.array([1., 0.], dtype=complex)":"初始振幅全部在第一个电子态上。",
 "dH = np.diag([0.2, -0.2])":"给出电子哈密顿量对核坐标的导数。",
 "H = dH*R + np.array([[0, 0.1], [0.1, 0]])":"构造当前核位置的哈密顿量，态间耦合为 0.1。",
 "F = -np.vdot(c, dH @ c).real":"取导数期望值的负值，得到核所受的平均力。",
 "e, U = np.linalg.eigh(H)":"对角化哈密顿量，得到本征值和本征向量。",
 "c = U @ (np.exp(-1j*e*dt) * (U.T @ c))":"转入本征基施加相位演化，再变回原基。",
 "v += dt*F/mass":"用力除以质量得到加速度，更新速度。",
 "R += dt*v":"用更新后的速度推进核坐标。",
 "print(\"Force, R, norm:\", F, R, np.vdot(c,c).real)":"检查受力、新坐标和电子态的归一化。",
};
const quantum={
 '$molecule':'开始定义分子的电荷、自旋和几何结构。',
 '$rem':'开始设置计算任务、理论方法和基组。',
 'SCF_CONVERGENCE 8':'设定自洽场收敛要求，误差阈值为 10⁻⁸。',
 'geometry units angstroms noautosym':'用 Å 输入几何坐标，关闭自动对称性识别。',
 'basis spherical':'以下使用球谐形式的基函数。',
 dft:'开始设置密度泛函计算。',
 'xc pbe0':'选择 PBE0 杂化泛函。',
 scf:'开始设置 Hartree–Fock 自洽场计算。',
 rhf:'采用限制性 Hartree–Fock，配对电子共享空间轨道。',
 uhf:'采用非限制性 Hartree–Fock，两种自旋可用不同轨道。',
 doublet:'设为二重态，总自旋为 1/2。',
 singlet:'设为单重态，总自旋为 0。',
 '***,ChemLab':'Molpro 作业标题，方便在输出中识别任务。',
 'geometry={':'开始输入 XYZ 格式的分子结构。',
 'Cartesian coordinates in Angstrom':'XYZ 注释行，说明下方的笛卡尔坐标采用 Å。',
 hf:'先求 Hartree–Fock 参考态。',
 mp2:'以参考态为起点，计算二阶微扰相关能。',
 optg:'用上面指定的能量方法优化几何结构。',
 '$CONTRL SCFTYP=RHF RUNTYP=ENERGY ICHARG=0 MULT=1':'计算中性单重态的 RHF 单点能。',
 'COORD=UNIQUE UNITS=ANGS $END':'输入对称独立原子的坐标，单位 Å。结束控制段。',
 '$BASIS GBASIS=STO NGAUSS=3 $END':'选择 STO-3G，每个斯莱特型轨道用三个高斯函数近似。',
 '$DATA':'开始填写标题、点群和原子坐标。',
 'ChemLab single point':'单点计算的标题行。',
 C1:'采用 C₁ 点群，需要列出全部原子。',
 '$END':'结束分子数据段。',
 '&GATEWAY':'读取分子结构、基组和对称性设置。',
 Coord:'接下来按 XYZ 格式给出原子数、标题和坐标。',
 'ChemLab Angstrom':'XYZ 标题，提示坐标以 Å 为单位。',
 'Group = NoSym':'不利用点群对称性简化计算。',
 '&SEWARD':'计算后续电子结构计算所需的分子积分。',
 '&SCF':'调用自洽场模块求轨道和能量。',
 'Charge = 0':'总电荷为 0，体系是中性的。',
 '%elprop':'开始设置电性质计算。',
 'Polar true':'要求计算静态极化率。',
 '*':'结束 ORCA 的原子坐标段。',
 'molecule sample {':'定义一个名为 sample 的分子。',
 'units angstrom':'上面的坐标以 Å 为单位。',
 'set {':'开始设置 Psi4 的计算选项。',
 'scf_type pk':'用 PK 算法构造自洽场所需的双电子积分贡献。',
 'mp2_type conv':'采用常规 MP2 算法求相关能。',
 'freeze_core true':'冻结内层轨道，只关联价电子。',
 'freeze_core false':'不冻结内层轨道，让全部电子参与相关计算。',
 'def energy(q):':'定义按总电荷 q 求能量的函数，核坐标保持不变。',
 'charge=q, spin=q)':'本例中性态取 0、0，阳离子取 1、1。spin 表示 α 与 β 电子数之差。',
 'mf = scf.UHF(mol) if q else scf.RHF(mol)':'阳离子使用 UHF，中性闭壳层用 RHF。',
 'return e':'返回这一电荷态的总能量。',
 'print("Vertical IP (Eh)", energy(1) - energy(0))':'固定核坐标，用阳离子能量减中性态能量，得到垂直电离能。',
 "mf.xc = 'pbe0'":'选用 PBE0 杂化交换关联泛函。',
 'energy = mf.kernel()':'运行自洽场迭代，保存总能量。',
 'print("SCF (Eh)", energy)':'以 Hartree 为单位输出自洽场总能量。',
 "print('S =', mol.intor('int1e_ovlp'))":'计算并打印原子轨道重叠矩阵 S。',
 'print("MP2 (Eh)", calc.e_tot)':'输出加上 MP2 相关能后的总能量。',
 'print("Correlation (Eh)", calc.e_corr)':'单独输出二阶微扰相关能。',
 'ci = fci.FCI(mf)':'用收敛的轨道构造全组态相互作用求解器。',
 'e, vec = ci.kernel()':'求给定基组中的 FCI 基态能量和组态系数。',
 'assert ci.converged':'检查 FCI 求解是否收敛。',
 'print("FCI (Eh)", e)':'输出当前基组下的 FCI 总能量。',
 'print("Correlation (Eh)", e - energy)':'计算同一基组下 FCI 与 HF 能量之差。'
};
const method=m=>({HF:'Hartree–Fock',PBE0:'PBE0 杂化泛函',PBE1PBE:'PBE0 杂化泛函',MP2:'二阶微扰 MP2',FCI:'全组态相互作用'})[m.toUpperCase()]||m;
function qmLine(l,pkg,block,lines,index){
 const words=l.split(/\s+/);
 if(Object.hasOwn(quantum,l))return quantum[l];
 if(l==='$end'||l==='end'||l==='}')return '结束 '+block+' 段。';
 if(/^[1-3]$/.test(l))return '声明接下来共有 '+l+' 个原子。';
 if(/^(?:\* xyz )?\d+ \d+$/.test(l)){
   const [q,m]=words.slice(-2);
   return (l.startsWith('*')?'开始坐标段。':'')+'总电荷 '+q+'，自旋多重度 '+m+'（'+(m==='1'?'单重态':'二重态')+'）。';
 }
 if(/^(H|He|O) /.test(l)){
   const [el,...values]=words;
   const nuclear=pkg==='gamess'?'核电荷 '+values.shift()+'，':'';
   const atom=({H:'氢',He:'氦',O:'氧'})[el]+'原子，'+nuclear;
   const [x,y,z]=values.map(Number);
   if(!x&&!y&&!z)return atom+'放在坐标原点。';
   if(!x&&!y&&z>0&&/^(He|H) /.test(lines[index-1]?.trim()))return atom+'沿 z 轴放置，核间距为 '+z+' Å。';
   if(!x&&y&&el==='H')return atom+(y>0?'位于氧的 y 正方向一侧。':'与另一个氢关于 xz 平面对称。');
   return atom+'坐标 ('+values.join(', ')+') Å。';
 }
 if(/^(! |#p )/.test(l)){
   const [theory,basis]=pkg==='gaussian'?words[1].split('/'):words.slice(1,3);
   const job=l.includes('Freq')?'先优化，再算频率':l.includes('Opt')?'优化结构':l.includes('Polar')?'求极化率':'计算单点能';
   return method(theory)+' 搭配 '+basis+' 基组，'+job+'。收紧 SCF 收敛条件。';
 }
 if(/^ChemLab QM /.test(l))return '计算标题，标明对应的量化章节。';
 if(/^JOBTYPE /.test(l))return words[1]==='OPT'?'优化几何结构，寻找能量驻点。':'固定原子坐标，计算单点能。';
 if(/^METHOD /.test(l))return '选择 '+method(words[1])+' 方法。';
 if(/^(basis[ =]|\* library )/i.test(l))return '选用 '+l.split(/[ =]+/).at(-1)+' 基组来展开分子轨道。';
 if(/^start qm/.test(l))return '创建名为 '+words[1]+' 的计算任务。';
 if(l.startsWith('charge '))return '将体系总电荷设为 '+words[1]+'。';
 if(l.startsWith('mult '))return '设置自旋多重度 2S+1 为 '+words[1]+'。';
 if(l.startsWith('task '))return '使用 '+words[1].toUpperCase()+(words[2]==='energy'?' 求单点能。':' 优化几何结构。');
 if(l.startsWith('reference '))return '选用 '+words[1].toUpperCase()+' 参考态，'+(words[1][0]==='r'?'成对电子共享空间轨道。':'分别优化两种自旋的轨道。');
 const task=/^(energy|optimize|frequency)\('(\w+)'\)/.exec(l);
 if(task)return '用 '+method(task[2])+({energy:' 计算单点能。',optimize:' 优化分子结构。',frequency:' 计算振动频率，检查驻点性质。'})[task[1]];
 if(l.startsWith('from pyscf import'))return '导入分子构造模块和 '+l.split(', ').slice(1).join('、')+' 计算模块。';
 if(l.startsWith("mol = gto.M(atom='"))return '创建分子，分号分隔原子，每个元素后依次是 x、y、z 坐标。';
 if(l.startsWith("basis='"))return '用 '+l.split("'")[1]+' 基组，坐标单位为 Å。';
 const state=/^charge=(\d+), spin=(\d+)/.exec(l);
 if(state)return '总电荷为 '+state[1]+'。spin 是 α、β 电子数之差，此处为 '+state[2]+'，多重度为 '+(+state[2]+1)+'。';
 const ref=/^mf = \w+\.(\w+)\(mol\)/.exec(l);
 if(ref)return '创建 '+ref[1]+' 求解器，'+(ref[1][0]==='R'?'成对电子共用空间轨道。':'两种自旋使用各自的空间轨道。');
 if(l.startsWith('calc = mp.MP2'))return (l.includes('frozen=1')?'冻结最低的一个占据轨道，':'不冻结轨道，')+'运行 MP2 计算。';
}
function explain(text,filename,distance=1.5){
 const pkg=filename.match(/^qm\d+_([a-z]+)/)?.[1];
 const lines=text.split('\n');
 if(lines.at(-1)==='')lines.pop();
 const stack=[];
 return lines.map((raw,i)=>{
   const l=raw.trim();
   if(!l){
     if(pkg==='gaussian')return i===1?'空行，结束关键词段。':i===3?'空行，结束标题段。':'空行，结束分子坐标段。请保留。';
     return '';
   }
   if(pkg&&pkg!=='np'){
     if(/^\$(molecule|rem)$/.test(l)||['basis spherical','scf','dft','%elprop'].includes(l)||l.startsWith('geometry')||l.endsWith('{'))stack.push(l.split(/[ ={]/)[0]);
     const block=/^(end|\$end|\})$/.test(l)?stack.pop():'';
     const explanation=qmLine(l,pkg,block,lines,i);
     if(explanation)return explanation;
   }
   if(filename.endsWith('.colvars')){
     if(l.endsWith('{'))stack.push(l.split(' ')[0]);
     if(l==='}')return '结束 '+stack.pop()+' 定义。';
   }
   if(filename.endsWith('.inp')&&!pkg){
     if(/^&END\b/.test(l)){
       const name=stack.pop();
       return '结束 '+name+' 设置段。';
     }
     if(l.startsWith('&'))stack.push(l.slice(1).split(' ')[0]);
   }
   if(filename==='POSCAR'&&l==='2')return '氢原子的数目为 2，与下方两行坐标对应。';
   if(filename==='heat.conf'&&l==='run 1000')return '推进 1000 步，按当前步长合计 1 ps。';
   if(filename==='h2.in'&&l==='/')return '结束 '+lines.slice(0,i).reverse().find(x=>x.trim().startsWith('&')).trim()+' 参数组。';
   let key=l;
   if(l.startsWith('create_atoms 1 single ')&&l!=='create_atoms 1 single 2 4 4')key='create_atoms 1 single 3.500 4 4';
   if(l.startsWith('ctx.setPositions([[2,4,4]'))key='ctx.setPositions([[2,4,4],[3.500,4,4]] * unit.nanometer)';
   if(l.startsWith('1LJ      LJ    2 '))key='1LJ      LJ    2   3.500   4.000   4.000';
   if(l.startsWith('atoms = Atoms("Ar2"'))key='atoms = Atoms("Ar2", positions=[[0,0,0],[1.500,0,0]])';
   return Object.hasOwn(exact,key)?exact[key].replace('{r}',Number(distance).toFixed(2)):null;
 });
}
function commandNote(line){
 const a=line.trim().split(/\s+/),exe=a[0];
 if(exe==='lmp')return '用 -in 指定 LAMMPS 要读取的输入文件 '+a[2]+'。';
 if(exe==='python')return '用已安装所需依赖的 Python 运行脚本，结果显示在终端。';
 if(exe==='gmx'){
   if(a[1]==='grompp')return '把参数文件（-f）、坐标（-c）和拓扑（-p）检查并合并为 '+a.at(-1)+'。';
   if(a[1]==='dump')return '把二进制轨迹转换成可读文本，检查坐标和受力。';
   if(a.includes('-plumed'))return '运行 sample.tpr，同时读取 plumed.dat 定义的偏置。';
   return '启动 GROMACS，用 '+a[3]+' 作为默认文件名前缀。'+(a.includes('-ntmpi')?'只使用一个线程 MPI 进程。':'');
 }
 if(exe==='namd3')return '读取 '+a[1]+'，用 > 把终端输出写到 '+a[3]+'。';
 if(exe==='sander')return '读取控制文件、拓扑和坐标，分别写出日志（-o）、重启文件（-r）和轨迹（-x）。';
 if(exe==='#')return a.at(-1)==='1'?'先打开一个终端，启动 i-PI 服务。':'保留第一个终端，再打开一个终端运行力计算程序。';
 if(exe==='i-pi')return '读取 XML 参数，等待外部程序连接。';
 if(exe==='i-pi-py_driver')return '选择简谐模型，通过名为 driver 的本地套接字提供能量和力。';
 if(exe==='cp2k')return '用 -i 指定输入，用 -o 指定输出文件。';
 if(exe==='xtb')return '对中性闭壳层水分子运行 GFN2-xTB，计算能量梯度并保存日志。';
 if(exe==='pw.x')return '读取 h2.in 执行平面波计算，把输出重定向到 h2.out。';
 if(exe==='vasp_std')return '在备齐 INCAR、POSCAR、KPOINTS 和 POTCAR 的目录运行，终端输出写入 vasp.log。';
 if(exe==='g16')return '用 < 把输入送给 Gaussian，用 > 将计算输出保存为日志。';
 if(exe==='psi4'||exe==='qchem')return '依次指定输入和输出文件。完成后在 .out 中查找能量与收敛信息。';
 if(exe==='orca'||exe==='nwchem')return '读取输入文件，再用 > 将计算输出保存到 .out 文件。';
 if(exe==='rungms')return '提供作业名、版本号和进程数，将输出写入日志。';
 if(exe==='pymolcas'||exe==='molpro')return '在当前目录运行程序，读取命令后指定的分子输入文件。';
}
function command(el,text){
 const lines=text.split('\n');
 el.classList.add('explained-run');
 el.replaceChildren(...lines.map((line,i)=>{
   const span=document.createElement('span');
   span.textContent=line+(i===lines.length-1?'':'\n');
   if(line.trim())span.dataset.note=commandNote(line);
   return span;
 }));
 el.classList.toggle('show-run-notes',annotated);
}
if(typeof module!=='undefined'&&module.exports){module.exports=explain;return}


let annotated=true;
try{annotated=localStorage.getItem('chem-code-view')!=='plain'}catch{}
function apply(pre){
 const parent=pre.parentElement;
 parent.classList.toggle('has-notes',annotated);
 parent.querySelectorAll('.code-views button').forEach((b,i)=>b.setAttribute('aria-pressed',i===Number(!annotated)));
}
function mount(pre,filename,distance){
 const text=pre.textContent,notes=explain(text,filename,distance);
 let controls=pre.parentElement.querySelector('.code-views');
 if(!controls){
   controls=document.createElement('div');controls.className='code-views';
   controls.innerHTML='<div role="group" aria-label="代码显示方式"><button type="button">逐行讲解</button><button type="button">原始代码</button></div><small>复制和下载仅含原始代码</small>';
   pre.before(controls);
   controls.querySelectorAll('button').forEach((button,i)=>{
     button.onclick=()=>{
       annotated=i===0;
       try{localStorage.setItem('chem-code-view',annotated?'notes':'plain')}catch{}
       const row=[...pre.children].find(item=>item.offsetTop+item.offsetHeight>=pre.scrollTop);
       apply(pre);
       pre.closest('#sample,.qm-inline,#qm-explorer')?.querySelector('.explained-run')?.classList.toggle('show-run-notes',annotated);
       if(row)pre.scrollTop=row.offsetTop;
       pre.scrollLeft=0;
     };
   });
 }
 const fragments=notes.map(()=>document.createElement('span'));
 let i=0;
 // Preserve existing method/basis highlights and all original newlines, including the final one.
 for(const node of pre.childNodes){
   for(const piece of node.textContent.match(/[^\n]*\n|[^\n]+$/g)||[]){
     if(node.nodeType===1){
       const marked=node.cloneNode(false);marked.textContent=piece;fragments[i].append(marked);
     }else fragments[i].append(piece);
     if(piece.endsWith('\n'))i++;
   }
 }
 pre.classList.add('source-lines');
 const rows=fragments.map((code,index)=>{
   const row=document.createElement('span');
   code.className='source-fragment';
   row.className='source-line';row.dataset.number=index+1;
   const note=notes[index];
   if(note){
     row.dataset.note=note;
     row.setAttribute('aria-description','第 '+(index+1)+' 行。'+note);
   }else if(!code.textContent.trim())row.classList.add('source-gap');
   if(!code.textContent.trim()&&note)code.classList.add('empty-line');
   row.append(code);return row;
 });
 pre.replaceChildren(...rows);apply(pre);
}
// Copy the original string even where file:// does not provide the async clipboard API.
function copyPlain(text,pre){
 const tmp=document.createElement('textarea');
 tmp.value=text;tmp.style.cssText='position:fixed;top:0;left:0;opacity:0;pointer-events:none';
 const prev=document.activeElement;
 document.body.append(tmp);tmp.select();
 let ok=false;
 try{ok=document.execCommand('copy')}catch{}
 tmp.remove();prev?.focus({preventScroll:true});
 if(!ok){
   pre.parentElement.querySelector('.code-views button:last-child').click();
   const sel=getSelection(),range=document.createRange();
   range.selectNodeContents(pre);sel.removeAllRanges();sel.addRange(range);
 }
 return ok;
}
window.chemNotes={mount,explain,copyPlain,command};
})();

