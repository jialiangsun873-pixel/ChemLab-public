// Source of the browser examples and the offline input bundle.
(() => {
'use strict';
const list=[];
const add=(id,title,chapters,why,tools)=>list.push({id,title,chapters,why,tools});
const item=(name,url,files,run,read,needs='')=>({name,url,files,run,read,needs});
const py=(name,url,code,read,needs='')=>item(name,url,{'run.py':code+'\n'},'python run.py',read,needs);
const lmp='https://docs.lammps.org/';
const omm='https://docs.openmm.org/latest/api-python/generated/openmm.openmm.';
const gmx='https://manual.gromacs.org/current/user-guide/mdp-options.html';
const numpy='https://numpy.org/doc/stable/reference/';
const pl='https://www.plumed.org/doc-v2.9/user-doc/html/';
const cp='https://manual.cp2k.org/trunk/getting-started/first-calculation.html';
const wave='https://www.quantum-espresso.org/Doc/INPUT_PW.html';
const coord=(x,n)=>'    1LJ      LJ'+String(n).padStart(5)+[x,4,4].map(v=>v.toFixed(3).padStart(8)).join('');
function pair(r=1.5){
 const X=(r+2).toFixed(3);
 return [
 item('LAMMPS',lmp+'pair_lj.html',{'pair.in':`units lj
atom_style atomic
boundary p p p
region cell block 0 8 0 8 0 8
create_box 1 cell
create_atoms 1 single 2 4 4
create_atoms 1 single ${X} 4 4
mass 1 1.0
pair_style lj/cut 2.5
pair_coeff 1 1 1.0 1.0
pair_modify shift no tail no
thermo_style custom step pe
thermo_modify norm no
dump out all custom 1 forces.dat id x fx
dump_modify out sort id
run 0
`},'lmp -in pair.in','PotEng 是两粒子总势能。forces.dat 中 2 号粒子的 fx 是右侧受力。'),
 py('OpenMM',omm+'CustomBondForce.html',`import openmm as mm
from openmm import unit

sys = mm.System()
for _ in range(2):
    sys.addParticle(1.0)
lj = mm.CustomBondForce("4*eps*((sig/r)^12-(sig/r)^6)")
lj.addGlobalParameter("sig", 1.0)  # nm
lj.addGlobalParameter("eps", 1.0)  # kJ/mol
lj.addBond(0, 1, [])
sys.addForce(lj)
integ = mm.VerletIntegrator(0.001)
ctx = mm.Context(sys, integ, mm.Platform.getPlatformByName("Reference"))
ctx.setPositions([[2,4,4],[${X},4,4]] * unit.nanometer)
s = ctx.getState(getEnergy=True, getForces=True)
print(s.getPotentialEnergy())
print(s.getForces()[1][0])`,'第一行是势能，第二行是右侧粒子的 x 方向受力。用一对指定粒子计算，无周期镜像。'),
 item('GROMACS',gmx,{
 'pair.mdp':`integrator = md-vv
nsteps = 0
dt = 0.001
pbc = xyz
comm-mode = None
cutoff-scheme = Verlet
nstlist = 10
verlet-buffer-tolerance = -1
rlist = 2.7
coulombtype = Cut-off
rcoulomb = 2.5
vdwtype = Cut-off
vdw-modifier = None
rvdw = 2.5
DispCorr = no
nstcalcenergy = 1
nstenergy = 1
nstfout = 1
nstxout = 1
`,
 'pair.top':`[ defaults ]
1  2  no
[ atomtypes ]
; name mass charge type sigma epsilon
LJ  1.0  0.0  A  1.0  1.0
[ moleculetype ]
LJ  1
[ atoms ]
1 LJ 1 LJ LJ 1 0.0 1.0
[ system ]
Two uncharged particles
[ molecules ]
LJ  2
`,
 'pair.gro':`LJ pair (nm)
    2
${coord(2,1)}
${coord(2+r,2)}
   8.00000   8.00000   8.00000
`
 },'gmx grompp -f pair.mdp -c pair.gro -p pair.top -o pair.tpr\ngmx mdrun -deffnm pair -ntmpi 1\ngmx dump -f pair.trr','在 pair.log 查 Potential，在轨迹转储中读 f[1] 的第一列。σ = 1 nm，ε = 1 kJ/mol。'),
 py('ASE','https://docs.ase-lib.org/_modules/ase/calculators/lj.html',`from ase import Atoms
from ase.calculators.lj import LennardJones

atoms = Atoms("Ar2", positions=[[0,0,0],[${r.toFixed(3)},0,0]])
rc = 2.5
atoms.calc = LennardJones(epsilon=1, sigma=1, rc=rc)
shift = 4*(rc**-12 - rc**-6)
print("U (eV)", atoms.get_potential_energy()+shift)
print("Fx (eV/Angstrom)", atoms.get_forces()[1,0])`,'加回截断点的势能后再比较。这里人为取 σ = 1 Å、ε = 1 eV，只比较约化数值。')
 ];
}
add('pair','两粒子受力',{MD:[3,2,9,24,44],AIMD:[2,3]},'只算初始构型。取 σ 和 ε 为单位，右侧粒子受力为正表示排斥。',pair());
const fluid=`units lj
atom_style atomic
lattice fcc 0.8
region cell block 0 5 0 5 0 5
create_box 1 cell
create_atoms 1 box
mass 1 1
pair_style lj/cut 2.5
pair_coeff 1 1 1.0 1.0
pair_modify shift yes
neighbor 0.3 bin
neigh_modify every 1 delay 0 check yes
velocity all create 0.8 71283 mom yes dist gaussian
timestep 0.003
thermo_style custom step temp press pe ke etotal
thermo 100
`;
add('fluid','从 NVE 到 NVT',{MD:[0,4,5,6,7,8,9,10,17,18,19,23]},'同一盒粒子先自由演化，再接热浴。先看总能量，再看温度分布。',[
 item('LAMMPS',lmp+'fix_nh.html',{'fluid.in':fluid+`fix free all nve
run 1000
unfix free
fix bath all nvt temp 0.8 0.8 0.3
run 1000
`},'lmp -in fluid.in','前段检查 TotEng 漂移，后段看 Temp。这里用三维 Nosé–Hoover，网页的速度缩放只是另一种控温演示。')
]);
add('verlet','自由粒子与时间步',{MD:[0,1,4,23],AIMD:[0,1]},'给一个粒子指定初速度，让它无外力走十步。把步长翻倍，比较位移。',[
 py('OpenMM',omm+'VerletIntegrator.html',`import openmm as mm
s = mm.System()
s.addParticle(1)
step = mm.VerletIntegrator(0.005)  # ps
c = mm.Context(s, step, mm.Platform.getPlatformByName("Reference"))
c.setPositions([[8, 8, 0]])
c.setVelocities([[1.8, 0.8, 0]])  # nm/ps
step.step(10)
print(c.getState(getPositions=True).getPositions()[0])`,'x 应为 8.09 nm，y 应为 8.04 nm。该积分器采用蛙跳形式，此处无外力。')
]);
add('bond','键长与回复力',{MD:[12,21,22,23],AIMD:[0,1]},'拉长一根谐振键，先算力，再做能量最小化。',[
 py('OpenMM',omm+'HarmonicBondForce.html',`import openmm as mm
system = mm.System()
for mass in (12, 12):
    system.addParticle(mass)
bond = mm.HarmonicBondForce()
bond.addBond(0,1,0.15,10000)
system.addForce(bond)
integ = mm.VerletIntegrator(0.001)
c = mm.Context(system,integ,mm.Platform.getPlatformByName("Reference"))
c.setPositions([[0,0,0],[0.17,0,0]])
print(c.getState(getForces=True).getForces()[1])
mm.LocalEnergyMinimizer.minimize(c, 0.01, 200)
print(c.getState(getPositions=True).getPositions())`,'右端初始受力为 −200 kJ/(mol·nm)，最小化后两点距离约 0.15 nm。')
]);
add('angle','键角与二面角',{MD:[13,14]},'用四个点定义一个键角和一个周期扭转项。分开读取两项势能。',[
 py('OpenMM',omm+'PeriodicTorsionForce.html',`import openmm as mm
from math import radians
s = mm.System()
for _ in range(4):
    s.addParticle(12)
a = mm.HarmonicAngleForce()
a.addAngle(0,1,2,radians(110),300)
t = mm.PeriodicTorsionForce()
t.addTorsion(0,1,2,3,3,0.0,2.0)
t.setForceGroup(1)
s.addForce(a)
s.addForce(t)
step = mm.VerletIntegrator(0.001)
c = mm.Context(s,step,mm.Platform.getPlatformByName("Reference"))
c.setPositions([[0,0,0],[.15,0,0],[.15,.15,0],[.15,.15,.15]])
for group in (0,1):
    print(c.getState(getEnergy=True,groups={group}).getPotentialEnergy())`,'第一行是键角能，第二行是扭转能。改变末端点坐标，再看哪项发生变化。')
]);
add('pme','中性离子对与 PME',{MD:[15,25,26]},'周期盒里放一对正负电荷，逐步收紧 PME 误差容限。',[
 py('OpenMM',omm+'NonbondedForce.html',`import openmm as mm
for tol in (1e-3, 1e-4, 1e-5):
    s = mm.System()
    s.setDefaultPeriodicBoxVectors((3,0,0),(0,3,0),(0,0,3))
    f = mm.NonbondedForce()
    f.setNonbondedMethod(f.PME)
    f.setCutoffDistance(1.0)
    f.setEwaldErrorTolerance(tol)
    for q in (1,-1):
        s.addParticle(20)
        f.addParticle(q, 0.3, 0.0)
    s.addForce(f)
    step = mm.VerletIntegrator(0.001)
    c = mm.Context(s,step,mm.Platform.getPlatformByName('Reference'))
    c.setPositions([[1,1,1],[1.5,1,1]])
    print(tol, c.getState(getEnergy=True).getPotentialEnergy())
    del c`,'比较三次总能量的变化。容限用于控制力误差，不能直接当作能量误差条。')
]);
add('transport','从轨迹计算扩散',{MD:[11,27,28,29],AIMD:[17]},'记录展开坐标，计算均方位移。只有进入扩散区间后才能用斜率估计扩散系数。',[
 item('LAMMPS',lmp+'compute_msd.html',{'msd.in':fluid+`fix bath all nvt temp 1.4 1.4 0.3
run 3000
unfix bath
fix free all nve
compute disp all msd com yes
thermo_style custom step temp c_disp[4]
dump trj all custom 20 unwrapped.lammpstrj id type xu yu zu
dump_modify trj sort id
run 5000
`},'lmp -in msd.in','c_disp[4] 是相对一个时间原点的三维 MSD。短轨迹只用于学会读取。'),
 py('MDAnalysis','https://docs.mdanalysis.org/stable/documentation_pages/analysis/msd.html',`import MDAnalysis as mda
from MDAnalysis.analysis.msd import EinsteinMSD
u = mda.Universe('unwrapped.lammpstrj',format='LAMMPSDUMP',
                 lammps_coordinate_convention='unwrapped')
msd = EinsteinMSD(u, select='all', msd_type='xyz', fft=False).run()
for lag, value in enumerate(msd.results.timeseries[:10]):
    print(lag * 20 * 0.003, value)`,'输出延迟时间与多时间原点 MSD，单位沿用 LAMMPS 的约化单位。','先跑本例 LAMMPS 输入，将 unwrapped.lammpstrj 放到脚本旁。')
]);


add('thermostat','温度、压力与约束',{MD:[8,16,17,18,19,20,22,40],AIMD:[5,11]},'同样设成 300 K，各程序的时间单位与控温方式不同。先用已平衡的测试体系检查设置。',[
 item('GROMACS',gmx,{'bath.mdp':`integrator = md
dt = 0.002
nsteps = 5000
continuation = no
gen-vel = yes
gen-temp = 300
gen-seed = 1357
constraints = h-bonds
cutoff-scheme = Verlet
coulombtype = PME
rcoulomb = 1.0
rvdw = 1.0
tcoupl = V-rescale
tc-grps = System
tau-t = 1.0
ref-t = 300
pcoupl = C-rescale
pcoupltype = isotropic
tau-p = 5.0
ref-p = 1.0
compressibility = 4.5e-5
nstenergy = 100
`},'gmx grompp -f bath.mdp -c start.gro -p topol.top -o bath.tpr\ngmx mdrun -deffnm bath','dt 单位为 ps，压力为 bar。检查温度、体积和约束警告，10 ps 只作试跑。','需匹配的中性周期水盒 start.gro、topol.top 及所有引用的力场文件。盒长建议至少 3 nm，截断按力场调整。'),
 item('NAMD','https://www.ks.uiuc.edu/Research/namd/cvs/ug/node9.html',{'heat.conf':`structure pair.psf
coordinates pair.pdb
paraTypeCharmm on
parameters pair.prm
outputName heat
temperature 300
timestep 1.0
exclude scaled1-4
1-4scaling 1.0
switching on
switchdist 10
cutoff 12
pairlistdist 14
langevin on
langevinTemp 300
langevinDamping 1.0
langevinHydrogen on
outputEnergies 10
run 1000
`},'namd3 heat.conf > heat.log','读 ENERGY 行的温度。步长单位为 fs，阻尼系数为 ps⁻¹。本例未启用周期边界和压浴。','需非周期测试分子的 pair.psf、pair.pdb 和匹配的 CHARMM 参数文件 pair.prm。'),
 item('AMBER','https://mmb.irbbarcelona.org/biobb/workflows/tutorials/biobb_wf_amber_md_setup',{'bath.mdin':`Short constant-volume test
&cntrl
 imin=0, irest=0, ntx=1,
 nstlim=5000, dt=0.002,
 ntb=1, ntp=0, cut=9.0,
 ntc=2, ntf=2,
 tempi=300, temp0=300, ntt=3, gamma_ln=1.0, ig=4421,
 ntpr=100, ntwx=100, ioutfm=1,
/
`},'sander -i bath.mdin -p box.prmtop -c box.inpcrd -o bath.out -r bath.rst7 -x bath.nc','dt 用 ps，cut 用 Å。ntb=1 与 ntp=0 表示周期恒容。检查 TEMP(K) 和 Etot。','需已平衡的周期水盒 box.prmtop、box.inpcrd，盒长至少 30 Å。初速度重新生成。')
]);
add('umbrella','距离偏置与增强采样',{MD:[30,31,47,48,49,50,54],AIMD:[7,8]},'这里用两个原子的距离作为集体变量。先核对编号和距离单位，再观察偏置。',[
 item('PLUMED',pl+'ves-lugano2017-metad.html',{'plumed.dat':`UNITS LENGTH=nm ENERGY=kJ/mol TIME=ps
d: DISTANCE ATOMS=1,2
bias: METAD ARG=d SIGMA=0.02 HEIGHT=0.5 PACE=500 BIASFACTOR=10 TEMP=300 FILE=HILLS
PRINT STRIDE=50 ARG=d,bias.bias FILE=COLVAR
`},'gmx mdrun -s sample.tpr -deffnm sample -plumed plumed.dat','COLVAR 记录距离和偏置。HILLS 记录沉积历史。单条短轨迹无法证明自由能收敛。','需支持 PLUMED 的 GROMACS 与 300 K 的 sample.tpr。粒子 1、2 应为可相对运动且未约束的目标原子。'),
 item('Colvars','https://colvars.github.io/namd-2.14/colvars-refman-namd/colvars-refman-namd.html',{'distance.colvars':`colvarsTrajFrequency 100
colvar {
  name separation
  width 0.1
  lowerBoundary 2.0
  upperBoundary 8.0
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
abf {
  colvars separation
  fullSamples 500
}
`},'namd3 sample.conf > sample.log','本例为 ABF，距离单位是 Å。检查每个区间的采样次数，再读平均力和 PMF。','需在已验证的 NAMD 配置 sample.conf 的 run 前添加 colvars on 和 colvarsConfig distance.colvars 两行。使用未约束的目标原子对。')
]);
add('ring','核量子效应与珠子数',{MD:[32,33,34,35,36,37,38,39],AIMD:[10,16]},'用谐振势比较珠子数的影响。珠子代表同一个粒子的虚时切片。',[
 py('OpenMM',omm+'RPMDIntegrator.html',`import openmm as mm
import numpy as np
for P in (1, 8, 16):
    s = mm.System()
    s.addParticle(1.0)
    f = mm.CustomExternalForce("5000*(x*x+y*y+z*z)")
    f.addParticle(0, [])
    s.addForce(f)
    it = mm.RPMDIntegrator(P, 300, 10, 0.0001)
    it.setRandomNumberSeed(284)
    c = mm.Context(s, it, mm.Platform.getPlatformByName('Reference'))
    for i in range(P):
        it.setPositions(i, [[0.01,0,0]])
        it.setVelocities(i, [[0,0,0]])
    it.step(500)
    x = np.array([it.getState(i,getPositions=True).getPositions()[0][0].value_in_unit(mm.unit.nanometer) for i in range(P)])
    print(P, "spread (nm)", x.std())
    del c, it`,'输出末帧各珠子沿 x 的标准差。P = 1 时为零，定量比较需做平衡与多帧平均。'),
 item('i-PI','https://docs.ipi-code.org/getting-started.html',{'input.xml':`<simulation>
  <output prefix="ring">
    <properties stride="10" filename="out">[step,temperature{kelvin},potential]</properties>
  </output>
  <total_steps>500</total_steps>
  <ffsocket name="spring" mode="unix">
    <address>driver</address>
  </ffsocket>
  <system>
    <initialize nbeads="8">
      <file mode="xyz">start.xyz</file>
      <velocities mode="thermal" units="kelvin">300</velocities>
    </initialize>
    <forces><force forcefield="spring"/></forces>
    <ensemble><temperature units="kelvin">300</temperature></ensemble>
    <motion mode="dynamics">
      <dynamics mode="nvt">
        <timestep units="femtosecond">0.1</timestep>
        <thermostat mode="pile_l"><tau units="femtosecond">10</tau></thermostat>
      </dynamics>
    </motion>
  </system>
</simulation>
`,'start.xyz':'1\n# CELL(abcABC): 20 20 20 90 90 90 positions{angstrom} cell{angstrom}\nH 0.1 0 0\n'},'# 终端 1\ni-pi input.xml\n# 终端 2\ni-pi-py_driver -m harmonic -o 1.0 -u -a driver','把 nbeads 从 8 改为 16 比较 ring.out。驱动器的势常数用原子单位，与 OpenMM 示例不同。','需要支持 Unix socket 的系统，以及带 harmonic 势的 i-PI Python 驱动。')
]);
add('copper','金属内聚与局部环境',{MD:[40,41,42,43],AIMD:[15]},'改变面心立方铜的晶格常数，观察每原子能量。不同经验势只比较趋势。',[
 item('LAMMPS',lmp+'pair_eam.html',{'copper.in':`units metal
atom_style atomic
lattice fcc 3.615
region sample block 0 4 0 4 0 4
create_box 1 sample
create_atoms 1 box
pair_style eam
pair_coeff * * Cu_u3.eam
variable per equal pe/atoms
thermo_style custom step pe v_per press
run 0
`},'lmp -in copper.in','v_per 是每原子势能，单位为 eV。先检查势文件的元素与单位。','需 MANYBODY 模块和 LAMMPS 势库中的 Cu_u3.eam。'),
 py('ASE','https://docs.ase-lib.org/_modules/ase/eos.html',`from ase.build import bulk
from ase.calculators.emt import EMT
for a in (3.45, 3.55, 3.65, 3.75):
    cu = bulk("Cu","fcc",a=a)
    cu.calc = EMT()
    print(a, cu.get_potential_energy()/len(cu))`,'使用 ASE 自带的 EMT 势，比较相同结构在不同晶格常数下的能量。')
]);


// Standalone examples with different Hamiltonians. They are intentionally separate from the molecular basis selector.
const water='O  6.00000 6.00000 6.00000\nH  6.00000 6.75716 6.58626\nH  6.00000 5.24284 6.58626';
function cpInput(md){
 return `&GLOBAL
  PROJECT water
  RUN_TYPE ${md?'MD':'ENERGY_FORCE'}
&END GLOBAL
&FORCE_EVAL
  METHOD QUICKSTEP
  &DFT
    BASIS_SET_FILE_NAME BASIS_MOLOPT
    POTENTIAL_FILE_NAME GTH_POTENTIALS
    &MGRID
      CUTOFF 450
      REL_CUTOFF 55
    &END
    &POISSON
      PERIODIC NONE
      PSOLVER MT
    &END
    &SCF
      EPS_SCF 1.0E-7
      MAX_SCF 100
    &END
    &XC
      &XC_FUNCTIONAL PBE
      &END
    &END
  &END DFT
  &SUBSYS
    &CELL
      ABC 12 12 12
      PERIODIC NONE
    &END
    &COORD
      ${water.replaceAll('\n','\n      ')}
    &END
${['H','O'].map(e=>'    &KIND '+e+'\n      BASIS_SET DZVP-MOLOPT-GTH\n      POTENTIAL GTH-PBE-q'+(e==='H'?1:6)+'\n    &END').join('\n')}
  &END SUBSYS
&END FORCE_EVAL
`+(md?`&MOTION
  &MD
    ENSEMBLE NVE
    STEPS 20
    TIMESTEP 0.25
    TEMPERATURE 300
  &END
&END MOTION
`:'');
}
const cpNeed='需 CP2K 能读取 BASIS_MOLOPT、GTH_POTENTIALS。可将随程序提供的这两个数据文件放在工作目录。';
add('water','水分子单点能与原子受力',{QM:[5,8,13,14,16,20,22,23],AIMD:[2,3,4,14]},'用同一水分子练习不同计算方法。PBE 赝势能与半经验总能量的零点不同，不能相减得到反应能。',[
 item('CP2K',cp,{'water.inp':cpInput(false)},'cp2k -i water.inp -o water.out','检查 SCF 收敛，再找 ENERGY 和 ATOMIC FORCES。力的原子单位是 Eₕ/a₀。',cpNeed),
 item('xTB','https://xtb-docs.readthedocs.io/en/latest/commandline.html',{'water.xyz':'3\nneutral water, Angstrom\n'+water+'\n'},'xtb water.xyz --gfn 2 --chrg 0 --uhf 0 --grad > water.out','查看 TOTAL ENERGY 和 gradient。GFN2-xTB 自带参数，力是梯度的负值。')
]);
add('bomd','水分子的从头算动力学',{AIMD:[0,1,2,3,4,5,6,14,17,18],MD:[4,7,40],QM:[16,17]},'每步重新求电子基态，再用原子受力推进 0.25 fs。这是 Born–Oppenheimer 动力学，区别于显式传播电子态。',[
 item('CP2K',cp,{'bomd.inp':cpInput(true)},'cp2k -i bomd.inp -o bomd.out','查看 water-1.ener 和 water-pos-1.xyz。总时长仅 5 fs，可检查步长和输出，不能据此报告振动谱。',cpNeed)
]);
add('pw','平面波与周期边界',{QM:[5,13,20,22,23],AIMD:[14,15],MD:[5,26,41]},'在立方盒里放一个 H₂，使用 PBE 与 Γ 点。分别增大盒长和截断能，比较各程序内部的收敛。',[
 item('Quantum ESPRESSO',wave,{'h2.in':`&CONTROL
 calculation = 'scf', prefix = 'h2',
 pseudo_dir = './', outdir = './', tprnfor = .true.
/
&SYSTEM
 ibrav = 0, nat = 2, ntyp = 1,
 ecutwfc = 60, ecutrho = 480, occupations = 'fixed'
/
&ELECTRONS
 conv_thr = 1.0d-9
/
ATOMIC_SPECIES
H 1.008 H.pbe.UPF
CELL_PARAMETERS angstrom
12 0 0
0 12 0
0 0 12
ATOMIC_POSITIONS angstrom
H 6 6 5.63
H 6 6 6.37
K_POINTS gamma
`},'pw.x -in h2.in > h2.out','找 ! total energy（Ry）和 Forces（Ry/bohr）。ecutwfc 与 ecutrho 单位都是 Ry。','需提供氢的 PBE 赝势 H.pbe.UPF，或将文件名改为手头的 UPF 名称。按赝势建议测试截断能。'),
 item('VASP','https://vasp.at/wiki/H2O',{'INCAR':`SYSTEM = H2 box
GGA = PE
ENCUT = 500
PREC = Accurate
EDIFF = 1E-7
ISMEAR = 0
SIGMA = 0.03
IBRION = -1
NSW = 0
LWAVE = .FALSE.
LCHARG = .FALSE.
`,'POSCAR':'H2 box\n1.0\n12 0 0\n0 12 0\n0 0 12\nH\n2\nCartesian\n6 6 5.63\n6 6 6.37\n','KPOINTS':'Gamma only\n0\nGamma\n1 1 1\n0 0 0\n'},'vasp_std > vasp.log','在 OUTCAR 中查看能量和 TOTAL-FORCE。ENCUT 单位为 eV，与 QE 的数字不能照搬。','需有权使用的 VASP 和氢的 PBE PAW 数据 POTCAR，压缩包未包含授权文件。')
]);
add('modes','轨迹相关与频谱',{MD:[27,28,29,43],AIMD:[17,18,19,20]},'用已知频率的合成轨迹检查频率轴。再改变采样长度，观察峰宽。',[
 py('SciPy','https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.periodogram.html',`import numpy as np
from scipy.signal import periodogram, correlate
dt = 0.002  # ps
t = np.arange(4000)*dt
v = np.cos(2*np.pi*5*t)
acf = correlate(v,v,mode="full")[len(t)-1:]
print("Normalized C(0:3)", acf[:3]/acf[0])
f, power = periodogram(v,fs=1/dt,window="hann")
print("Peak (THz)", f[power.argmax()])`,'主峰应在 5 THz。这是实时间信号的功率谱，虚时反演还需额外假设。')
]);
add('sampling','随机采样与平衡分布',{MC:[0,1,2,6,7,8],MD:[27,45,46,52,53,54]},'用只有两个能级的模型检验 Metropolis 接受率和详细平衡。',[
 py('NumPy',numpy+'random/index.html',`import numpy as np
rng = np.random.default_rng(42)
E = np.array([0., 1.])
state = 0
counts = np.zeros(2)
for _ in range(50000):
    new = 1-state
    if rng.random() < np.exp(E[state]-E[new]):
        state = new
    counts[state] += 1
print("Sample", counts/counts.sum())
print("Exact", np.exp(-E)/np.exp(-E).sum())`,'能量以 kBT 为单位。高能态占比应接近 0.269，精确值由配分函数给出。')
]);
add('ising','小晶格的精确枚举',{MC:[1,2,3,4,5,6,7]},'枚举九个自旋的全部构型，得到态密度，再换温度求均值。',[
 py('NumPy',numpy+'generated/numpy.roll.html',`import numpy as np
from itertools import product
x = np.array(list(product([-1,1],repeat=9))).reshape(-1,3,3)
E = -(x*(np.roll(x,1,1)+np.roll(x,1,2))).sum((1,2))
e, g = np.unique(E, return_counts=True)
print("States", sum(g))
for T in (1., 2.3, 4.):
    w = g*np.exp(-e/T)
    print(T, w@e/w.sum()/9)`,'总构型数为 512。周期边界下每条键计一次。小晶格可验证代码，不能据此精确确定临界点。')
]);
add('mps','量子态的压缩与纠缠',{TN:[0,1,2,3,4],QM:[9,10,15]},'把 GHZ 态从中间切开，只有两个非零奇异值。对比完整向量和矩阵乘积态。',[
 py('NumPy',numpy+'generated/numpy.linalg.svd.html',`import numpy as np
psi = np.zeros(2**8)
psi[[0,-1]] = 1/np.sqrt(2)
s = np.linalg.svd(psi.reshape(16,16),compute_uv=False)
p = s[s>1e-12]**2
print("Rank", len(p))
print("Entropy (bits)", -p@np.log2(p))
print("Discarded weight", sum(s[1:]**2))`,'纠缠熵为 1 bit，只留一个奇异值会丢弃一半权重。'),
 py('quimb','https://quimb.readthedocs.io/en/latest/autoapi/quimb/tensor/tensor_builder/index.html',`import quimb.tensor as qtn
psi = qtn.MPS_ghz_state(8)
print(psi.max_bond())
print(psi.entropy(4))`,'最大键维为 2，中间切分的纠缠熵为 1 bit。','需安装 quimb。')
]);
add('gradient','能量求导得到力',{ML:[0,1,2,3,4],MD:[3,12,41],AIMD:[3],QM:[16]},'对同一势能求自动微分和中心差分。比较时记得取负号。',[
 py('PyTorch','https://docs.pytorch.org/docs/stable/autograd.html',`import torch
r = torch.tensor(1.5, dtype=torch.float64, requires_grad=True)
def energy(r):
    return 4*(r**-12 - r**-6)
grad, = torch.autograd.grad(energy(r), r)
h = 1e-5
fd = (energy(r+h)-energy(r-h))/(2*h)
print("Forces", -grad.item(), -fd.item())`,'两种算法都应给出约 −1.15803。这里验证求导，不涉及模型训练。'),
 py('scikit-learn','https://scikit-learn.org/stable/modules/generated/sklearn.linear_model.Ridge.html',`import numpy as np
from sklearn.linear_model import Ridge
from sklearn.preprocessing import PolynomialFeatures
from sklearn.pipeline import make_pipeline
r = np.linspace(1, 1.8, 32)[:,None]
def U(x):
    return 4*(x**-12-x**-6)
fit = make_pipeline(PolynomialFeatures(5), Ridge(alpha=1e-6))
fit.fit(r, U(r).ravel())
for x in (1.3, 2.2):
    print(x, fit.predict([[x]])[0], U(x))`,'比较区间内与区间外的势能。即使训练误差小，外推也可能失效。')
]);
add('vortex','旋涡衰减的参考解',{CFD:[0,1,2,5]},'周期区域内单个 Taylor–Green 涡模的振幅满足 A′ = −2νA。用解析解检查时间积分。',[
 py('SciPy','https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html',`import numpy as np
from scipy.integrate import solve_ivp
nu = 0.1
t = np.linspace(0,5,51)
s = solve_ivp(lambda t,a:-2*nu*a, (0,5), [1.], t_eval=t,
              rtol=1e-9, atol=1e-11)
print(s.y[0,-1])
print("Max error", np.max(abs(s.y[0]-np.exp(-2*nu*t))))`,'最后的振幅约 0.367879。这里只对单个模态积分，并未求解完整流场。')
]);
add('boost','偏置势与重加权',{MD:[30,47,48,51,52,54],ML:[5]},'把六个离散状态的低能区抬高，再用 exp(βΔV) 恢复原分布。这里只验证权重公式。',[
 py('SciPy','https://docs.scipy.org/doc/scipy/reference/generated/scipy.special.logsumexp.html',`import numpy as np
from scipy.special import logsumexp
V = np.array([0.,0.2,0.5,1.0,1.6,2.0])  # kBT
boost = 0.2*np.maximum(1.5-V, 0)**2
def prob(x):
    return np.exp(x-logsumexp(x))
biased = prob(-V-boost)
restored = prob(np.log(biased)+boost)
print("Biased:", biased)
print("Max error:", abs(restored-prob(-V)).max())`,'重加权误差应接近零。真实轨迹还要检查重叠与有效样本量。')
]);
add('embedding','点电荷对量子区的影响',{AIMD:[9,11,12,13,14],QM:[8,14,19]},'在 H₂ 附近放一个固定点电荷，比较加入前后的总能量。该练习只展示静电嵌入，不含跨界共价键。',[
 py('PySCF','https://pyscf.org/user/qmmm.html',`from pyscf import gto, scf, qmmm
mol = gto.M(atom="H 0 0 0; H 0 0 0.74",
            basis="cc-pvdz", unit="Angstrom")
for charge in (0., -0.1):
    mf = qmmm.mm_charge(scf.RHF(mol), [[0,0,3]], [charge], unit="Angstrom")
    e = mf.kernel()
    assert mf.converged
    print(charge, e)`,'两行都是含核排斥的总能量。点电荷距第一个核 3 Å。','需 PySCF 2。')
]);
add('inference','高斯积分与谱反演',{AIMD:[19,20,21,22,23,24,25,26,27]},'对二维高斯分布，比较正交象限概率与抽样结果。用协方差特征值观察各方向的尺度。',[
 py('SciPy','https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.multivariate_normal.html',`import numpy as np
from scipy.stats import multivariate_normal
cov = np.array([[1., .5],[.5, 1.]])
rng = np.random.default_rng(42)
x = rng.multivariate_normal([0,0],cov,100000)
print("MC", (x>0).all(axis=1).mean())
print("CDF", multivariate_normal.cdf([0,0],cov=cov))
print("Eigenvalues", np.linalg.eigvalsh(cov))
print("Det", np.linalg.det(cov))`,'中心对称使正负两个同号象限等概率，结果都约为 1/3。这是低维检验，不提供严格误差界。')
]);
add('lattice','格子上的碰撞和迁移',{CFD:[0,3,4,5]},'用一维三速度模型传播密度扰动。周期边界下质量应守恒。',[
 py('NumPy',numpy+'generated/numpy.roll.html',`import numpy as np
x = np.arange(100)
v = np.array([-1,0,1])[:,None]
w = np.array([1,4,1])[:,None]/6
f = w*(1 + .01*np.exp(-((x-50)/6)**2))
mass = f.sum()
for step in range(20):
    rho = f.sum(axis=0)
    u = (v*f).sum(axis=0)/rho
    eq = w*rho*(1+3*v*u+4.5*(v*u)**2-1.5*u**2)
    f += (eq-f)/0.9
    f = np.array([np.roll(row, c) for row,c in zip(f, v[:,0])])
print("Mass error", f.sum()-mass)
print("Peak density", f.sum(axis=0).max())`,'检查总质量误差。这里只展示碰撞和迁移，二维剪切层还需要横向速度。')
]);
// These default examples were run locally. Other programs require separate installations or data.
function checked(tool){
 return !tool.needs&&['LAMMPS','OpenMM','ASE','PyTorch','SciPy','NumPy','scikit-learn'].includes(tool.name);
}
const registry={list,pair,checked};
if(typeof module!=='undefined'&&module.exports)module.exports=registry;
else window.chemExamples=registry;
})();
