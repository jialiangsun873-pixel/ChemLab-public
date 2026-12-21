/* 常用术语，按 主词|别名…|释义 排列，数学竖线以 ¦ 表示。 */
(()=>{
'use strict';
const glossary=`#量子化学
量子力学|QM|quantum mechanics|描述电子、原子等微观对象如何运动的理论。用量子态预测测量结果及其概率。
量子化学|quantum chemistry|用量子力学研究分子结构、化学键和反应。例如比较不同键长下分子的能量。
理论方法|计算方法|electronic structure method|做电子结构计算时，决定用什么近似求能量或电子分布。例如 HF 和 DFT。基组则决定用哪些函数来表示轨道。
电子密度|electron density|单位体积内平均有多少个电子。对整个空间积分得到电子总数。
电荷|总电荷|净电荷|charge|量化输入中通常以基本电荷为单位。总电荷等于质子总数减去电子总数，失去一个电子就增加 1。
薛定谔方程|Schrödinger equation|联系量子态与能量或时间变化的方程。定态形式可以求允许的能量，含时形式描述波函数怎样变化。
振幅|amplitude|波偏离平衡位置的幅度。量子态的概率振幅可以是复数，取模平方才得到相应的概率或概率密度。
积分|integral|把很多极小的贡献累加起来。对非负曲线做一维积分，可以想成把曲线下的细条面积相加。
模平方|模方|squared modulus|把复数的实部和虚部分别平方再相加。例如 3 + 4i 的模平方是 25。
传播子|propagator|把初始量子态变成稍后量子态的算符。可以把它理解成一条更新波函数的规则。
波峰|peak|曲线局部最高的地方。概率密度的峰越高，说明该处附近的概率越集中。总概率还要看曲线覆盖的范围。
初态|初始态|initial state|开始计算时指定的状态。设定初始波包的位置和动量，会影响它后来经过哪里。
量子态|quantum state|描述量子系统的状态。对于一个处在纯态的粒子，可以用波函数来表示。
单点能|单点计算|single point energy|固定原子核的位置算一次能量。比较多个几何结构时，要保持理论方法、基组等设置一致。
色散作用|色散校正|dispersion correction|电子分布的瞬时起伏会让相邻粒子相互吸引。色散校正用来补足某些方法漏掉的这部分作用。
溶剂模型|solvation model|用周围介质或具体的溶剂分子模拟溶液环境。换溶剂可能改变反应能和结构。
笛卡尔坐标|Cartesian coordinates|用三条相互垂直的轴定位一个点。分子坐标表每行常写元素和 x、y、z，使用前要确认长度单位。

波包|wave packet|集中在一小片区域的波。看图中概率密度的峰，它往哪边移动，最容易找到粒子的位置就往哪边移。
波函数|ψ|wavefunction|描述量子状态的函数。把它在某处的值取模再平方，就得到该处的概率密度。
概率密度|¦ψ¦²|Probability density|位置概率密度|表示在某处附近找到粒子的可能性有多集中。一维图上，一段曲线下的面积才是落在这段范围内的概率。
归一化|normalization|把波函数整体缩放，让总概率等于 1。这里的 1 指概率密度曲线下的总面积，峰顶的高度可以大于 1。
总概率|total probability|∫¦ψ¦²dx|把各小段的概率相加。一维位置空间里，它等于概率密度曲线下的总面积，也等于波函数的范数平方。
范数|norm|衡量向量或函数整体大小的数。这里波函数的范数是总概率的平方根。
实部|Re ψ|Reψ|real part|复数 a + bi 中的 a。波函数的实部可正可负，求概率密度时还要用虚部。
虚部|imaginary part|复数 a + bi 中的 b。波函数的概率密度等于实部平方加虚部平方。
复数|complex number|形如 a + bi 的数，i² = −1。量子计算用它同时记录振幅和相位。
相位|phase|表示波处在一个周期中的哪个位置。两列波的相位差决定它们相遇时会增强还是抵消。
期望值|expectation value|在大量相同制备的系统上重复测量，所得结果的理论平均值。例如 ⟨H⟩ 是能量的期望值。
哈密顿算符|哈密顿量|Hamiltonian|Ĥ|描述系统能量、决定量子态如何演化的数学规则。这里 H 包含动能和势能两部分。
谐振子|harmonic oscillator|偏离平衡点越远，拉回去的力越大，并且力的大小与偏移量成正比。理想弹簧就是例子。
刚度|刚度 K|stiffness|衡量偏离平衡点有多难。谐振子的刚度 K 越大，势阱越陡，同样位移对应的回复力越强。
势阱|potential well|势能比周围低的一片区域，能量较低的粒子容易被限制在其中。
动量|momentum|描述运动的大小和方向。经典低速粒子的动量是质量乘速度，量子态则可以有一系列可能的动量。
波数|wavenumber|描述波在空间里变化多快。角波数 k = 2π/波长，波长越短，k 越大。
傅里叶变换|Fourier transform|把复杂波形拆成不同频率或波数的成分。例如从振动随时间的记录中找出主频。
快速傅里叶变换|FFT|fast Fourier transform|高效计算离散傅里叶变换的算法。波包实验用它在位置和动量表示之间切换。
分裂算符|split-operator|把一个很短的时间步拆开，分别处理势能和动能对波函数的影响，再合成新状态。
酉变换|酉正|幺正|酉演化|unitary|保持向量内积的变换。量子态经过这种演化，整体范数不变，各处的概率密度仍可变化。
虚时传播|虚时间演化|imaginary time|一种求低能态的数值办法。反复压低高能成分并归一化，有机会逐步得到基态。
基态|ground state|系统允许的最低能量状态。
激发态|excited state|能量高于基态的量子状态。分子吸收光后可能进入激发态。
势垒|potential barrier|沿运动或反应路径遇到的高势能区域，像两座山谷之间的山脊。
量子隧穿|隧穿|tunneling|即使粒子能量低于势垒顶，也可能在势垒另一侧被发现。
变分法|变分原理|variational principle|试着调整波函数，让能量期望值尽可能低。对同一个哈密顿算符，归一化试探态给出的能量不会低于真实基态能量。
基组|basis set|把波函数或轨道写成许多简单函数的组合，这些预先选好的函数合起来就是基组。它决定能表示哪些形状。
基函数|basis function|组成基组的一个函数。例如把几个宽窄不同的高斯函数加起来，拟合原子轨道的形状。
平面波|plane wave|相位相同的点排成平面的波。可把不同波数的平面波叠加起来表示周期体系中的轨道。
轨道|orbital|描述单个电子空间状态的函数。它给出概率分布的信息，电子没有沿着这条曲线绕核运行。
径向节点|radial node|离原子核某一距离处，轨道的径向部分恰好为零。氢原子的 2s 轨道有一个径向节点。
成键轨道|bonding orbital|电子占据后有助于把原子结合在一起的分子轨道，常能看到两核之间的电子密度增加。
反键轨道|antibonding orbital|电子占据后倾向于削弱化学键的分子轨道，两核之间常有节点。
本征值|eigenvalue|当一个算符作用在某个状态上只把它乘以一个数，这个数就是本征值。能量本征值就是允许的能量。
自洽场|SCF|self-consistent field|先猜电子分布，用它算出新的轨道和分布，再反复更新，直到前后差异足够小。
哈特里–福克|HF|Hartree–Fock|Hartree-Fock|用一个反对称的电子排布近似多电子态。每个电子在其他电子形成的平均场中运动。
电子相关|electron correlation|电子的运动会互相影响。量化中通常指单一 Hartree–Fock 排布未能描述的那部分关联。
组态相互作用|CI|configuration interaction|把多种电子排布对应的状态叠加，调整各自权重来改进多电子波函数。
全组态相互作用|FCI|full CI|在指定基组和电子空间内把所有允许的电子排布都纳入。换更大的基组，结果仍可能变化。
变分量子本征求解器|VQE|用量子线路制备试探态并估算能量，再用经典优化器调整参数，寻找低能状态。
自相互作用误差|self-interaction error|近似计算没能完全抵消电子与它自身密度的相互作用，导致能量出现偏差。
二阶微扰理论|MP2|Møller–Plesset|从 Hartree–Fock 结果出发，加入二阶能量修正来估计电子相关。能级非常接近时要谨慎。
密度泛函理论|DFT|density functional theory|以电子密度为核心变量求基态性质。实际计算要选择近似的交换相关泛函，例如 PBE。
泛函|functional|输入是一整个函数，输出是一个数的规则。例如把整片电子密度分布映射到能量。
Kohn–Sham|KS-DFT|Kohn-Sham|用一组辅助的独立电子轨道重建所需的电子密度，把复杂的多电子问题转成可迭代求解的方程。
交换相关泛函|exchange-correlation|在 Kohn–Sham 计算中补入电子交换、相关等能量贡献的模型。不同选择可能给出不同键长或反应能。
高斯基组|Gaussian basis|由高斯型函数构成的基组。它使分子中许多积分更便于计算。
重叠积分|overlap integral|衡量两个轨道在空间中重合并且相位相符的程度。正负贡献也可能相互抵消。
几何优化|结构优化|geometry optimization|根据受力反复调整原子位置，找满足目标条件的结构。需要再检查频率，判断找到了哪类驻点。
振动频率|vibrational frequency|原子在平衡结构附近按某种方式来回振动的快慢。化学软件常用 cm⁻¹ 报告对应波数。
虚频|imaginary frequency|某个振动方向的势能曲率为负，沿它稍微移动就会下坡。很小的虚频也可能来自数值误差。
驻点|stationary point|能量对坐标的一阶导数为零的位置。可能是极小点，也可能是鞍点。
曲率|curvature|曲线弯曲的程度和方向。在一维势能驻点附近，正曲率对应谷底，负曲率对应峰顶。
过渡态|transition state|连接反应物和产物的能垒附近的关键构型。常用一个一级鞍点近似，再沿反应路径核实两端。
内禀反应坐标|IRC|从过渡态沿两侧下坡追踪的路径，用来检查这个过渡态连接了哪些结构。
Ehrenfest|平均场动力学|让原子核按经典规律运动，所受力取自当前电子量子态的平均作用。
偶极矩|dipole moment|衡量正负电荷分布分开的程度和方向。对带净电荷的体系，还要说明坐标原点。
极化率|polarizability|描述电子云被外电场改变的难易程度。弱场下可由偶极矩随电场的变化率求得。
红外光谱|IR|infrared spectrum|分子吸收不同频率红外光的记录。振动引起偶极矩变化时，通常能产生红外吸收峰。
完全基组极限|CBS|把基组不断扩大时，某一理论方法的结果趋近的值。常用多套基组的结果外推估计。
电离能|ionization energy|从体系中移走一个电子所需的能量。是否允许原子核调整位置，会影响电离能的定义。
多重度|自旋多重度|multiplicity|用 2S + 1 表示总自旋 S 的大小。常见的单重态和双重态分别对应 1 和 2。
自旋|spin|粒子本身具有的一种角动量。电子自旋如何组合，会影响分子允许的电子态。
赝势|pseudopotential|用一个较简单的有效势概括原子核和内层电子对价电子的影响，减少直接计算的电子数。
原子单位|atomic units|把电子质量、约化普朗克常数等设为 1 的单位制。常用能量单位为 Hartree，长度单位为 Bohr。
#分子模拟
均方根偏差|RMSD|root mean square deviation|比较两组对应原子位置的差异。通常先叠合结构，再对各原子的距离平方取平均并开方。
轨迹|trajectory|按时间保存的一串系统状态，如每隔一段时间记下所有原子的位置。相邻两帧之间可能跨过许多积分步。
分子力学|MM|molecular mechanics|用预设的数学函数和参数估算分子能量，如用弹簧近似化学键。
分子动力学|MD|molecular dynamics|从粒子的位置和速度开始，反复算力并推进时间，得到随时间变化的轨迹。
时间步长|物理时间步|Δt|time step|模拟每推进一步，物理时间增加多少。步长太大可能漏掉快振动，引入数值误差。
动能|kinetic energy|物体因运动而有的能量。经典粒子速度翻倍，质量不变时动能变成四倍。
势能|V(x)|potential energy|由位置或构型决定的能量。沿某方向势能下降得越快，沿该方向的力越大。
总能量|⟨H⟩|total energy|这个力学模型中动能与势能之和。在波包实验里显示两者之和的期望值。
能量漂移|energy drift|能量随模拟时间逐渐偏离参考值的趋势。看曲线时要区分长期偏离和有界的上下波动。
最大能量偏差|maximum energy deviation|截至当前，能量偏离初始值最远的一次。即使后来能量回到原值，这个最大记录也不会变小。
动量守恒|conservation of momentum|没有合外力时，各粒子的动量加起来保持不变。单个粒子的动量仍然可以改变。
Lennard–Jones|Lennard-Jones|LJ|σ|ε|用短程排斥和较远处的吸引近似一对粒子的相互作用。σ 是势能过零的距离，ε 是势阱深度。
平衡距离|equilibrium distance|受力为零且附近势能最低的间距。标准 LJ 势的平衡距离约为 1.12246σ。
Velocity Verlet|Verlet|速度 Verlet|先按旧力更新半步速度，再更新位置并重算力，最后完成速度的后半步。
周期边界|PBC|periodic boundary conditions|把模拟盒子想成向周围重复铺开。粒子移出一侧时，会从对应的另一侧出现。
最小镜像|最近镜像|minimum image|在所有周期副本中，选择距离最近的那个来计算一对粒子的位移。
系综|ensemble|把满足相同宏观条件的许多可能微观状态放在一起，用它们做统计平均。
微正则系综|NVE|固定粒子数、体积和总能量的系综。适合检查没有外部热浴时积分是否稳定。
正则系综|NVT|固定粒子数和体积，与给定温度的热浴交换能量。瞬时温度可以上下波动。
等温等压系综|NPT|固定粒子数、目标压力和温度的系综。体积会随体系状态变化。
恒温器|控温|thermostat|通过调节粒子运动来模拟热浴。不同算法即使得到相同平均温度，也可能有不同的波动。
截断半径|cutoff|只对一定距离内的粒子对直接计算指定相互作用的距离界限。长程作用可能还需另外处理。
邻居表|neighbor list|预先列出可能进入作用范围的粒子对，避免每一步都搜索全部配对。
径向分布函数|RDF|g(r)|描述距一个粒子某个距离处的局部密度相对均匀分布高出多少。首个主峰常提示近邻间距。
均方位移|MSD|mean square displacement|把每个粒子从起点走出的位移取平方，再做平均。正常扩散时，它在足够长的时间区间近似线性增长。
力场|force field|根据原子类型、键连关系和位置计算势能与力的一套公式和参数。
键长|bond length|两个相连原子核之间的距离。伸缩振动时会围绕平衡值变化。
键角|bond angle|三个相连原子形成的角，顶点是中间原子。
二面角|dihedral|torsion|连续四个原子确定两个相邻平面，它们之间的有向夹角描述绕中间键的旋转。
构象|conformation|同一分子通过扭转等运动形成的不同空间形状。
库仑力|Coulomb|带电粒子之间的静电力。同号相斥，异号相吸。
Langevin|朗之万|在确定的受力外加入摩擦和随机力，模拟粒子与周围热环境的相互作用。
麦克斯韦速度分布|Maxwell|热平衡下经典粒子速度的统计规律。温度越高，典型速率越大。
维里|virial|由位置和受力共同构成的量。在压力计算中，它反映相互作用的贡献。
压浴|barostat|通过调节模拟盒大小或形状，让体系与设定压力的环境交换体积功。
Berendsen|把温度或压力逐渐拉向目标值的弱耦合方法。它可能压低本应出现的涨落。
能量最小化|energy minimization|沿势能下降方向调整坐标，减小过大的力。常在正式模拟前消除原子重叠。
SHAKE|通过修正坐标，让指定键长等几何量满足约束的算法。
RATTLE|同时修正位置和速度来维持约束。固定键长时还要消去沿键方向的相对速度。
Ewald|埃瓦尔德求和|把周期电荷的长程作用分成近处直接求和与远处在倒空间求和两部分。
粒子网格 Ewald|PME|把长程静电计算映射到网格上，借助快速傅里叶变换高效求和。
倒空间|reciprocal space|用波数或空间频率来表示结构的空间。描述周期性时，重复规律往往更清楚。
热浴|heat bath|能和研究对象交换能量、维持给定温度的外部环境模型。
拓扑|topology|记录有哪些原子、如何成键以及相关参数的结构信息，通常与三维坐标分开保存。
分块平均|block averaging|把相邻数据分成几段，分别算均值，再用各段差异估计整体平均的不确定性。
自相关|自相关函数|autocorrelation|同一个物理量在不同时刻的取值有多相似。衰减慢说明相邻样本携带许多重复信息。
输运系数|transport coefficient|量化物质、动量或能量传递快慢的参数，例如扩散系数、黏度和热导率。
扩散系数|自扩散系数|diffusion coefficient|描述随机运动使位置分布散开的快慢。三维各向同性正常扩散中，MSD 长时斜率等于 6D。
自由能|free energy|兼顾能量和可取微观状态数的热力学量。在指定条件下，自由能差能帮助判断哪个状态更有利。
热力学积分|TI|thermodynamic integration|让模型沿参数从状态 A 逐渐变成 B，对能量关于参数的导数做平均和积分，得到自由能差。
伞形采样|umbrella sampling|在不同位置加限制势，让粒子分别访问平常难到达的区域，再合并各窗口的统计结果。
平均力势|PMF|沿选定坐标描述相对自由能的曲线。低谷通常对应更容易访问的区域。
路径积分|path integral|用许多可能路径的贡献描述量子行为。在量子核平衡采样中，常把一个粒子表示成一圈相连的珠子。
环聚合物|ring polymer|路径积分中的辅助模型。环上的每颗珠子代表同一个量子粒子在不同虚时切片的位置。
质心|centroid|center of mass|普通力学中是按质量加权的平均位置。等质量珠子组成的环，其质心就是各珠子位置的平均。
简正模式|简正模|normal mode|把耦合振动拆成彼此独立的基本振动方式，便于分别处理快慢不同的运动。
staging|把珠子位置改写成一组相对坐标，使环上的弹簧耦合更容易处理。
质量矩阵|mass matrix|描述不同自由度的惯性以及它们如何耦合的数组。相同的回复力下，惯性越大，振动通常越慢。
PILE|按环聚合物的简正模式分别施加朗之万热浴，便于调节不同频率模式的温度。
GLE|广义朗之万方程|把过去运动的影响也计入摩擦，并配合有时间相关性的随机力。
描述符|descriptor|把原子周围的距离、角度等信息转换成一组可供模型计算的数。
嵌入原子法|EAM|金属模拟中常用的多体势。一个原子的能量还取决于周围原子贡献的局部电子密度。
热导率|导热系数|thermal conductivity|描述材料传导热量的能力。温度梯度相同时，热导率越大，导热越强。
#原子与电子动力学
第一性原理分子动力学|AIMD|从头算动力学|在原子运动过程中用电子结构计算得到核受力，再用这些力推进原子位置。
势能面|PES|把每一种原子排布对应到一个能量值。谷底常代表稳定结构，坡度决定原子受力。
梯度|gradient|用一组偏导数描述函数上升最快的方向和快慢。力等于势能对位置的负梯度。
差分力|有限差分|把原子往两侧各挪一点，比较能量差来估计斜率，再取负号得到力。常用来核对解析力。
Pulay 力|Pulay|基函数随原子核移动时，求能量导数需要考虑的额外贡献。
玻恩–奥本海默|Born–Oppenheimer|Born-Oppenheimer|BOMD|在每个核构型下先求电子基态，再用这个能量面上的力推进原子核。
Car–Parrinello|CPMD|给电子轨道引入辅助的虚拟质量，让它们随原子核一起演化，尽量跟随电子基态。
反应坐标|reaction coordinate|用来表示反应进展的量，例如正在断裂的键长减去正在形成的键长。
Kramers|克拉默斯|解释粒子在热噪声和摩擦作用下越过能垒的速率如何变化的理论。
量子力学与分子力学|QM/MM|把关心的区域交给量子力学计算，周围环境用经典力场描述，再处理两区之间的相互作用。
连接原子|link atom|当量子区边界穿过化学键时，在截断处临时添加的原子，用来补全量子区的价键。
p 轨道|p轨道|具有方向性的原子轨道，常画成两瓣。不同取向会改变与邻近轨道的重叠。
热容|heat capacity|在指定条件下，体系温度升高一个单位所需的热量。定压和定容的热容可以不同。
时间关联函数|时间相关函数|比较两个物理量在不同时间的变化关系，可用来分析振动或输运。
频谱|spectrum|把随时间变化的信号按频率分开，峰的位置提示主要的振动频率。
频谱分辨率|频率分辨率|区分相近频率的能力。总观测时间越长，能分辨的频率间隔通常越小。
频谱反演|解析延拓|根据间接观测估计频谱。不同频谱可能同样符合数据，需要检查噪声和先验的影响。
先验|prior|在使用本次观测数据前，对未知量可能取值作出的概率描述。
分层贝叶斯|hierarchical Bayes|让不同组拥有各自的参数，同时让这些参数服从共同的上层分布，在组间共享信息。
方差|variance|数据偏离均值的平方的平均，反映波动大小。它的平方根叫标准差。
截断高斯分布|truncated Gaussian|把正态分布限制在指定范围内，再把保留部分的总概率调整为 1。
正交象限概率|orthant probability|多维随机变量的各个分量同时满足指定正负号条件的概率，例如全部大于零。
行列式|determinant|衡量方阵对应的线性变化把有方向的体积放大多少。值为零说明矩阵不可逆。
区间算术|interval arithmetic|用上下界表示可能的值，并让每一步计算都覆盖真实结果。
低秩近似|low rank|只保留矩阵最主要的几个独立方向，以一定误差换取更少的存储和计算。
数值求积|quadrature|在若干位置计算函数值，再按权重加起来估算积分。
#采样与统计
蒙特卡洛|Monte Carlo|MC|用随机抽取的样本来估计平均值、概率或积分。
玻尔兹曼权重|Boltzmann|在热平衡下，能量 E 的微观状态有一个相对权重 exp(−E/kBT)。除以全部权重之和才得到概率。
Metropolis|按能量差决定是否接受一次随机移动。在对称试探下，降能移动接受，升能移动也有一定机会接受。
详细平衡|detailed balance|在目标分布下，每对状态之间正向和反向的概率流相等。
平稳分布|stationary distribution|用同一套转移规则继续更新后仍保持不变的概率分布。
接受率|acceptance rate|随机试探中被保留的比例。移动很小时接受率可能很高，但探索新区域的速度很慢。
副本交换|replica exchange|让多个条件不同的模拟按一定概率交换构型，帮助它们跨过难以越过的能垒。
增强采样|enhanced sampling|通过改变采样方式，让模拟更容易访问少见构型，再根据所用方法恢复目标统计量。
集体变量|CV|collective variable|把许多原子的运动概括成少数可跟踪的量，例如两组原子的质心距离。
偏置势|bias potential|为了改变采样概率而额外加上的势能。恢复原体系的统计结果时要考虑它的影响。
元动力学|metadynamics|在已经访问过的集体变量位置逐次加上小势垒，鼓励体系探索新区域。
良温元动力学|well-tempered|随着已有偏置增加，逐渐减小新加的势垒高度，让采样趋于稳定。
自适应偏置力|ABF|分区估算沿选定坐标的平均力，再施加补偿力，让原本难到达的区间更容易被访问。
非平衡功|nonequilibrium work|外部条件变化时对体系做的功。重复相同过程也会得到不同结果，可用它们的分布估计自由能差。
高斯加速分子动力学|GaMD|用平滑的额外势能抬高低能区，减小跨越能垒的难度。恢复原分布时要重加权。
重加权|reweighting|给不同样本重新分配统计权重，补偿采样分布和目标分布之间的差别。
加权系综|weighted ensemble|复制少见轨迹并合并部分常见轨迹，保留总统计权重，以便更有效地观察稀有事件。
马尔可夫状态模型|MSM|把连续轨迹划分成少数状态，按固定时间间隔统计状态间的转移概率。
时间滞后独立成分分析|TICA|tICA|从很多随时间变化的特征中，找出隔一段时间仍高度相关的组合，用来识别慢过程。
有效样本数|有效样本量|ESS|考虑样本间的相关性或权重差异后，估计这些数据相当于多少个独立、等权的样本。
标准差|standard deviation|衡量数据围绕平均值分散的程度，与原数据单位相同。
误差条|error bar|图上表示不确定性或波动范围的短线。阅读前要确认它表示标准差、标准误还是置信区间。
精确枚举|enumeration|把小体系所有可能状态逐一列出并加权求和，可作为随机采样的参照。
临界指数|critical exponent|描述接近连续相变时，某个量怎样按幂次增大或减小的指数。
自旋集群|集群翻转|把按规则连在一起的一组自旋一起反转，减少逐个修改时的长时间等待。
态密度|DOS|density of states|描述某个能量附近有多少可用状态。还要结合热权重才能算占据概率。
两相共存|phase coexistence|两种不同的相在同一组条件下都能稳定存在，例如液体与它的蒸气。
亚稳态|metastable state|体系能停留很久的局部稳定状态。越过能垒以后，仍可能进入更稳定的状态。
#张量与机器学习
张量网络|TN|tensor network|把巨大的多维数组写成许多小数组相互连接的形式，利用结构减少存储和计算。
纠缠|量子纠缠|entanglement|在多体纯态中，整体状态无法拆成各部分独立状态的乘积。
纠缠谱|entanglement spectrum|用子系统的约化密度矩阵的本征值或其负对数描述不同纠缠成分的贡献。
键维|键维数|bond dimension|张量网络中内部连接指标可取的值数。键维越大，通常能保留更多纠缠信息。
奇异值分解|SVD|奇异值|把矩阵拆成方向和对应的伸缩倍数。这些非负倍数叫奇异值，丢弃小奇异值可以压缩矩阵。
矩阵乘积态|MPS|把多体波函数写成一串小矩阵相乘的形式，适合描述许多一维系统。
量子淬火|淬火|quench|突然改变控制系统的参数，再观察原来的量子态如何在新条件下演化。
TEBD|time-evolving block decimation|用局部演化操作逐段更新矩阵乘积态，并用截断控制键维的算法。
科学机器学习|ML|machine learning|让计算机从已有样本学习输入与输出的关系，例如从原子坐标预测能量。
插值|interpolation|利用已知样本估算它们之间的值。严格插值要求在样本点复现给定数据。
回归|regression|从数据中拟合输入与数值输出的关系，允许预测值和训练数据有一定偏差。
神经网络|neural network|把多层可调节的数学变换串起来，从数据中学习复杂关系的模型。
自动微分|automatic differentiation|按链式法则沿计算步骤逐项求导，用来计算模型参数梯度或由能量求力。
学习曲线|learning curve|观察训练样本数或训练过程改变时，模型误差如何变化的曲线。
外推|extrapolation|用已有规律预测已知范围以外的值。离训练范围越远，越要单独验证预测。
辛神经网络|辛映射|symplectic|在更新位置和动量时保持哈密顿系统特定几何结构的模型。一对位置和动量构成的平面上，面积保持不变。
正规化流|normalizing flow|用可逆变换把简单的概率分布变成复杂分布，并跟踪变化后的概率密度。
熵|entropy|衡量状态分布的不确定性。在等概率的离散情形下，可选状态越多，熵越大。
#流动与过程工程
单元操作|unit operation|流程中的一个处理步骤，如混合、换热或精馏。用进出口流股把步骤连成完整流程。
流股|物流|stream|流程图中在设备之间传递物料的连接。通常要说明组成、流量、温度和压力。
计算流体力学|CFD|computational fluid dynamics|把流体运动方程转成可以在网格上求解的数值问题，预测速度、压力或温度等分布。
不可压缩流|不可压缩|incompressible|流体微团运动时体积保持不变，速度场的散度为零。
散度|divergence|衡量一个微小区域内，向外流出的量比流入的量多多少，再除以区域体积。
涡量|vorticity|描述流体局部旋转的方向和强度，数学上是速度场的旋度。
离散误差|discretization error|把连续的时间和空间改用有限步长或网格表示时引入的误差。
波前|wavefront|波传播时同一相位的点构成的面。在脉冲传播图中常关注最前面的变化区域。
剪切层|shear layer|相邻流体速度变化很快的区域。速度差可能使微小扰动长成旋涡。
格子玻尔兹曼|LBM|用格点上的一组分布表示不同方向的运动，通过局部碰撞和格点间迁移得到宏观流动。
解析解|analytical solution|从方程推导出的精确表达式，常作为检验数值计算的参照。
雷诺数|Re|Reynolds number|惯性作用与黏性作用的相对大小。速度、长度或密度增加，黏度不变时，雷诺数会增大。
佩克莱数|Péclet|Pe|比较对流与扩散的相对强弱。Pe 远大于 1 表示对流在所选长度尺度上更快。
对流|advection|流体整体运动把热量或物质带到其他地方，例如水流带走染料。
扩散|diffusion|微观随机运动使物质逐渐散开。简单情况下，净输运从高浓度指向低浓度。
网格收敛|grid convergence|不断加密网格后，关注的计算结果逐渐接近稳定值。它只能检查离散带来的影响。
物料衡算|质量衡算|material balance|把流入、流出、生成、消耗和积累逐项核对。稳态无反应时，每个组分的流入量应等于流出量。
能量衡算|energy balance|把进出物流携带的能量、热量、功和系统中积累的能量一起核对。
摩尔分数|mole fraction|某组分的物质的量除以全部组分的物质的量。例如等摩尔二元混合物中每种组分都占 0.5。
摩尔流量|molar flow|单位时间流过的物质的量。100 kmol/h 表示每小时通过 100 千摩尔物质。
物性方法|物性包|property method|流程软件用来计算密度、焓、相平衡等性质的一组模型和参数，需要按组分与操作条件选择。
焓|enthalpy|内能加上压力与体积的乘积。流动体系常用进出口焓差计算所需热量。
显热|sensible heat|物料没有发生相变时，升温或降温所交换的热量。
潜热|相变焓|latent heat|相变时吸收或放出的能量。例如液体汽化需要吸热。
热负荷|换热负荷|加热功率|heat duty|单位时间内设备需要加入或移走的热量，常用 kW 表示。
总传热系数|overall heat transfer coefficient|把两侧流体和中间壁面等传热阻力合在一起的参数，单位 W/(m²·K)。
饱和蒸气压|vapor pressure|给定温度下，纯物质的液体与蒸气达到平衡时的蒸气压力。
气液相平衡|气液平衡|VLE|在气液两相之间，每个组分都没有净转移。两相的组成通常不同。
相平衡比|K 值|K-value|气相中某组分的摩尔分数除以它在液相中的摩尔分数。大于 1 表示它在气相中更富集。
Antoine|安托因方程|用温度估算纯物质饱和蒸气压的经验公式。不同参数有各自的温度范围和压力单位。
闪蒸|Flash2|flash|在给定条件下让一股进料达到相平衡，再分出气相与液相。某些条件下只剩一种相。
气相分率|气化率|vapor fraction|按本课的摩尔基准，气相流量除以总进料流量。它与某种物质在气相中的占比是两个量。
Rachford–Rice|Rachford-Rice|把相平衡关系和各组分守恒合成一个方程，用来求闪蒸时的气相分率。
精馏|RadFrac|distillation|让上升蒸气和下降液体多次接触，使易挥发组分逐渐向塔顶富集。
理论级|理论板|equilibrium stage|假想的一次充分气液接触，离开这一级的两相达到平衡。
相对挥发度|relative volatility|两个组分相平衡比的比值。数值越接近 1，常规精馏分离通常越困难。
全回流|total reflux|塔顶冷凝液全部送回塔内，塔底物料也不作为产品引出。可用作估算最少理论级数的极限条件。
回流比|reflux ratio|通常指由塔顶返回塔内的液体流量除以塔顶馏出产品流量。
馏出量|distillate|从塔顶取出的产品流量，不包括送回塔内的回流部分。
再沸器|reboiler|在精馏塔底部加热液体、产生上升蒸气的设备。
Fenske|芬斯克方程|在全回流等假设下，根据产品组成与相对挥发度估算最少理论级数。
全混釜|CSTR|全混流反应器|理想连续搅拌反应器。釜内瞬时混匀，出口的组成与釜内相同。
平推流反应器|PFR|活塞流反应器|假定沿流动方向没有返混的理想反应器。浓度和温度可以沿长度变化。
停留时间|residence time|物料在设备中停留的时间。恒密度稳态下，平均停留时间等于有效体积除以体积流量。
转化率|conversion|指定反应物被消耗的量占进入量的比例。单程转化率只看一次经过反应器的变化。
撕裂流股|tear stream|为求解带回流的流程，先在计算中把某股物流断开，猜测它的状态，再反复更新，直到前后匹配。
残差|residual|把当前结果代回方程后还差多少才能满足等式。例如无积累时进料与出料的差额。
收敛|convergence|反复更新或提高计算精度后，结果的变化小到满足预定标准。收敛本身不能证明模型正确。
#计算基础
网格|grid|把连续的空间用一组离散位置表示，程序在这些点保存和更新数据。
时间演化|时间传播|time evolution|根据运动方程，从当前状态算出稍后状态的过程。连续推进许多小步就得到随时间的变化。
能量守恒|守恒量|conservation of energy|孤立系统的总能量不变，动能和势能可以互相转换。数值模拟一般只能近似满足这一条件。
自由度|degrees of freedom|描述一个系统需要的独立变量数。三维自由粒子的位置有三个自由度。
量子数|quantum number|给量子态的某种性质编号的数。例如氢原子的主量子数可用来区分能级。
波动|涨落|fluctuation|读数随时间在平均值附近变化。热运动本身就会带来涨落，需要把它和数值误差区分开。
梯度下降|gradient descent|沿函数下降最快的方向走一小步，重复这个过程寻找较低的函数值。
均方根误差|RMSE|把每个预测误差平方，求平均再开方。它和被预测的量具有相同单位。
交叉验证|cross-validation|把数据分成几组，轮流用部分数据检验其余数据得到的模型，估计它面对新数据时的表现。
误差|error|计算值和参考值的差异。绝对误差看相差多少，相对误差还要除以参考值的绝对值。
数值稳定性|失稳|numerical stability|观察初始误差和舍入误差是否会在计算中被不断放大。时间步过大时，轨迹可能迅速偏离。
能垒|energy barrier|从某个稳定状态沿路径走到高点所需克服的能量差。
动量分布|momentum distribution|对同样制备的量子态反复测量动量，各种结果出现的概率如何分布。
哈特里|Hartree|Ha|原子单位制里的能量单位。1 Hartree 约等于 27.21 eV。
玻尔半径|Bohr|a₀|原子单位制里的长度单位。1 Bohr 约为 0.529 Å。
埃|Å|ångström|常用来描述原子间距离的长度单位。1 Å 等于 0.1 nm。
高斯波包|Gaussian wave packet|概率密度集中在中心附近、向两侧平滑下降的波包，图形像一座钟形的小山。
HOMO|最高占据轨道|有电子占据的轨道中能量最高的那个。它常用来初步判断分子哪些部位容易给出电子。
LUMO|最低未占据轨道|尚未被电子占据的轨道中能量最低的那个。它常用于分析接受电子的可能位置。
能隙|带隙|energy gap|两个能量之间的差值。比较不同结果时要先确认取的是哪两种能量。
拓扑文件|topology file|记录体系有哪些原子、如何连接、使用哪些相互作用参数的文件。通常还需要单独提供坐标。
采样|sampling|从许多可能状态中选取一部分，用这些样本估算整体的性质。
收敛阈值|收敛标准|convergence threshold|规定变化小到什么程度就可以停下迭代。例如相邻两轮的能量差小于给定值。
摩尔质量|molar mass|一摩尔物质的质量，常用单位是 g/mol。
动力黏度|黏度|viscosity|衡量流体抵抗相邻流层相对滑动的能力。动力黏度的常用单位是 Pa·s。
稳态|steady state|在固定位置观察，温度、流量等不再随时间变化。物质仍然可以持续流入和流出。
压降|pressure drop|入口压力减去出口压力。流体克服管道阻力时，沿流动方向通常会出现压降。
#软件与输入
ORCA|量子化学软件，可以用文本输入指定方法、基组、分子电荷和几何结构，再计算能量、受力或频率。
Gaussian|高斯软件|量子化学软件。本网站示例中的 .gjf 是一种输入文件，与数学里的高斯函数含义不同。
PySCF|用 Python 调用电子结构计算的程序库。适合把分子、基组、算法和读出结果的过程写进一个脚本。
GROMACS|常用的分子动力学软件。运行时需要坐标、拓扑和模拟参数等输入。
LAMMPS|可用于原子、分子与材料模拟的软件。输入脚本指定单位、粒子作用方式和运动规则。
OpenMM|可以用 Python 等语言配置分子动力学模拟的工具，便于改动受力公式和积分方法。
CP2K|可以计算电子结构并据此推进原子运动的软件，常用于周期体系和从头算分子动力学。
PLUMED|可与多种模拟软件配合的工具，用于计算集体变量、添加偏置和分析采样结果。
Aspen Plus|用于搭建化工流程的软件。先指定组分和物性方法，再用物流连接混合器、塔和换热器等设备。
Aspen HYSYS|HYSYS|常用于油气处理和炼化等流程的模拟软件，可比较设备在不同工况下的表现。
DWSIM|开源流程模拟软件，可以搭建物料流、分离器和循环回路等流程。
NumPy|Python 的数组计算库。本课用它保存网格数据并进行求和、矩阵运算和傅里叶变换。
OpenFOAM|开源的流体计算工具集，可在网格上求解流动、传热等问题。
Ansys Fluent|Fluent|计算流体力学软件，可以设置网格、边界和材料参数，求解设备内部的流动和传热。
COMSOL Multiphysics|COMSOL|多物理场仿真软件，可以把传热、流动和物质传递等问题放在同一模型中。`;
const picks={
 "QM": "波包 归一化 概率密度 波函数;波函数 动量分布 FFT;分裂算符 时间步长 FFT;虚时传播 基态 归一化;量子隧穿 势垒 波包;变分法 基组 基函数;量子数 径向节点 轨道;成键轨道 反键轨道 重叠积分;SCF 轨道 收敛;电子相关 CI 轨道;VQE 变分法 基态;自相互作用误差 泛函;MP2 电子相关 能隙;DFT Kohn–Sham 交换相关泛函;高斯基组 基函数 重叠积分;FCI 电子相关 键长;几何优化 虚频 驻点;Ehrenfest 期望值;极化率 偶极矩 红外光谱;偶极矩 键长;CBS 外推 基组;电离能 多重度;基组 SCF DFT;基组 电子相关 外推",
 "MD": "MD 时间步长 动能;时间步长 动量;动量守恒 动量;LJ 平衡距离 势能;Verlet 时间步长 能量漂移;周期边界 最小镜像;动能 势能 总能量;NVE 能量守恒 系综;NVT 恒温器 波动;截断半径 邻居表;邻居表 截断半径;RDF MSD 扩散系数;键长 刚度 力场;键角 键长;二面角 构象;库仑力 力场;Langevin 恒温器 热浴;恒温器 标准差;麦克斯韦速度分布 动能;维里 动能;Berendsen 压浴 NPT;能量最小化 梯度;SHAKE RATTLE 键长;时间步长 能量漂移;截断半径 势能;Ewald PME 倒空间;周期边界 Ewald;分块平均 误差条 有效样本数;自相关 输运系数;扩散系数 MSD 自相关;热力学积分 自由能;伞形采样 平均力势;路径积分 环聚合物 质心;简正模式 staging;路径积分 收敛;环聚合物 质心;环聚合物 势能;质量矩阵 简正模式;PILE GLE 热浴;采样 收敛;力场 拓扑文件;描述符 力场;嵌入原子法 描述符;热导率 输运系数;力场 误差;Metropolis 详细平衡;副本交换 接受率;元动力学 偏置势 集体变量;良温元动力学 偏置势;ABF 平均力势;非平衡功 自由能;GaMD 重加权;加权系综 采样;MSM TICA;增强采样 交叉验证",
 "AIMD": "谐振子 能量漂移;Verlet 时间步长;势能面 平衡距离;差分力 梯度 Pulay;BOMD AIMD;恒温器 热浴;Car–Parrinello 基态;平均力势 反应坐标;过渡态 Kramers 能垒;QM/MM 力场;路径积分 质心;热浴 QM/MM;连接原子 QM/MM;p轨道 轨道;赝势 原子单位;周期边界 振动频率;热容 环聚合物;时间关联函数 自相关;频谱 频率分辨率;频谱反演 虚时传播;解析延拓 先验;分层贝叶斯 方差;截断高斯分布 先验;正交象限概率 方差;行列式 本征值;区间算术 误差;低秩近似 SVD;数值求积 采样",
 "TN": "张量网络 波函数;纠缠谱 键维;MPS SVD 键维;量子淬火 纠缠;TEBD 键维 虚时传播",
 "ML": "插值 回归 神经网络;自动微分 有限差分;梯度 势能;学习曲线 外推;辛神经网络 动量;正规化流 熵",
 "MC": "采样 自相关;平稳分布 详细平衡;精确枚举 采样;临界指数 波动;自旋集群 自相关;态密度 玻尔兹曼权重;两相共存 采样;平稳分布 采样;亚稳态 能垒",
 "CFD": "不可压缩流 散度 涡量;波前 离散误差;涡量 动能;剪切层 涡量;LBM 网格;解析解 数值稳定性",
 "PRE": "电荷 多重度 自旋;基组 HF MP2;驻点 虚频 IRC;拓扑 周期边界;NVT NPT;周期边界 最小镜像;玻尔兹曼权重 采样;有效样本数 自相关;MSD 扩散系数;雷诺数 黏度;佩克莱数 对流 扩散;网格收敛 离散误差",
 "IND": "摩尔分数 摩尔流量;物料衡算 摩尔分数;显热 热负荷 能量衡算;总传热系数 热导率;相平衡比 饱和蒸气压;闪蒸 气相分率 Rachford–Rice;精馏 馏出量 物料衡算;相对挥发度 理论级 全回流;CSTR PFR 停留时间;转化率 物料衡算;撕裂流股 残差 收敛;残差 物料衡算"
};


const norm=s=>s.normalize('NFKC').toLowerCase().replace(/[\s‐‑–—-]/g,'');
const terms=[], lookup=new Map();
let subject;
for(const line of glossary.trim().split('\n')){
  if(line.startsWith('#')) {subject=line.slice(1);continue}
  if(!line)continue;
  const names=line.split('|').map(x=>x.replaceAll('¦','|'));
  const meaning=names.pop();
  const term={subject,names,meaning,name:names[0],keys:names.map(norm)};
  terms.push(term);
  for(const name of names)lookup.set(name,term);
}
const el=(tag,cls,value)=>{
  const n=document.createElement(tag);
  n.className=cls;
  if(value)n.textContent=value;
  if(tag==='button')n.type='button';
  return n;
};
window.addEventListener('DOMContentLoaded',()=>{
  const find=document.getElementById('find');
  if(!find)return;
  const en=document.documentElement.lang==='en';
  const match=location.pathname.match(/\/([A-Z]+)\/chapter-(\d+)\.html$/)||
    (location.pathname.endsWith('/practice.html')&&(new URLSearchParams(location.search).get('unit')||'PRE00').match(/^(PRE|IND)(\d+)$/));
  const focus=new Map(), local=new Set();
  if(match){
    const chapter=picks[match[1]]?.split(';')[+match[2]];
    for(const name of chapter?.split(' ')||[]){
      const term=lookup.get(name);
      if(term&&!focus.has(term)){focus.set(term,name);local.add(term)}
    }
  }
  const launch=el('button','lex-open',en?'Terms':'术语');
  launch.setAttribute('aria-haspopup','dialog');
  find.after(launch);
  const dlg=el('dialog','lex-dialog');
  dlg.setAttribute('aria-label','术语速查');
  dlg.innerHTML='<header><strong>术语速查</strong><button type="button" aria-label="关闭术语表">×</button></header>'+
    '<input type="search" placeholder="查中文、英文或符号，如 基组、SCF、ψ" aria-label="搜索术语" autofocus>'+
    '<div class="lex-filters"><button type="button">本章</button><button type="button">全部</button><span role="status"></span></div>'+
    '<div class="lex-list"></div>';
  document.body.append(dlg);
  const input=dlg.querySelector('input'),list=dlg.lastElementChild,count=dlg.querySelector('[role=status]');
  const [here,all]=dlg.querySelectorAll('.lex-filters button');
  here.hidden=!focus.size;
  let limited=false;
  function entry(t){
    const card=el('div','lex-entry');
    card.append(el('b','',t.name));
    if(t.names.length>1)card.append(el('small','',t.names.slice(1).join(' · ')));
    card.append(el('div','',t.meaning));
    return card;
  }
  function render(){
    here.setAttribute('aria-pressed',String(limited));
    all.setAttribute('aria-pressed',String(!limited));
    const q=norm(input.value);
    const scored=[];
    for(const t of limited?local:terms){
      const rank=!q?0:t.keys.includes(q)?0:t.keys.some(a=>a.startsWith(q))?1:t.keys.some(a=>a.includes(q))?2:norm(t.subject).includes(q)?3:-1;
      if(rank>=0)scored.push({t,rank});
    }
    count.textContent=scored.length+' 个词条';
    list.replaceChildren();
    let prev;
    for(const {t} of scored.sort((a,b)=>a.rank-b.rank)){
      if(!limited&&!q&&prev!==t.subject)list.append(el('h3','',prev=t.subject));
      list.append(entry(t));
    }
    if(!scored.length){
      list.append(el('div','lex-empty',limited?'本章没找到这个词。':'没有匹配的词，试试更短的关键词。'));
      const reset=el('button','lex-reset',limited?'查全部术语':'清空搜索');
      reset.onclick=()=>{if(!limited)input.value='';limited=false;render();input.focus()};
      list.append(reset);
    }
    list.scrollTop=0;
  }
  input.oninput=render;
  dlg.onkeydown=e=>{
    if(e.key==='Escape'&&!e.isComposing){e.preventDefault();e.stopPropagation();dlg.close()}
  };
  here.onclick=()=>{limited=true;render()};
  all.onclick=()=>{limited=false;render()};
  dlg.querySelector('header button').onclick=()=>dlg.close();
  dlg.onclick=e=>{const r=dlg.getBoundingClientRect();if(e.target===dlg&&(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom))dlg.close()};
  function open(book=false,value=''){
    limited=book;input.value=value;render();dlg.showModal();input.focus();input.select();
  }
  launch.onclick=()=>open();
  const panel=document.querySelector('.learn-first,.p-explain');
  if(panel&&focus.size){
    const guide=el('section','term-guide');
    guide.setAttribute('aria-label','本章关键词');
    const row=el('div','lex-row'),definition=el('div','lex-definition');
    definition.setAttribute('aria-live','polite');
    guide.append(row,definition);
    const browse=el('button','lex-more','本章术语 ↗');
    browse.onclick=()=>open(true);
    row.append(browse);
    for(const [t,name] of focus){
      const chip=el('button','lex-chip',name);
      chip.onclick=()=>{
        for(const other of row.querySelectorAll('.lex-chip'))other.setAttribute('aria-pressed',String(other===chip));
        definition.replaceChildren();
        if(name!==t.name)definition.append(el('b','',t.name+'　'));
        definition.append(t.meaning);
      };
      row.append(chip);
    }
    row.querySelector('.lex-chip').click();
    if(panel.matches('.p-explain'))panel.querySelector('p').after(guide);
    else panel.append(guide);
  }

  // Only wrap text nodes. Keep the controls, their live values and copyable code intact.
  const tip=el('aside','lex-tip');
  tip.popover='auto';
  tip.id='lex-tip';
  tip.setAttribute('aria-label','术语解释');
  tip.setAttribute('role','region');
  document.body.append(tip);
  let anchor;
  const hide=()=>{if(tip.matches(':popover-open'))tip.hidePopover()};
  tip.ontoggle=()=>{if(!tip.matches(':popover-open')){anchor?.setAttribute('aria-expanded','false');anchor=null}};
  function explain(node,t){
    if(node===anchor&&tip.matches(':popover-open'))return hide();
    anchor?.setAttribute('aria-expanded','false');
    anchor=node;
    const close=el('button','lex-dismiss','×'),more=el('button','lex-reset','查其他术语 ↗');
    close.setAttribute('aria-label','收起解释');
    close.onclick=()=>{hide();node.focus({preventScroll:true})};
    more.onclick=()=>{hide();open()};
    tip.replaceChildren(close,entry(t),more);
    node.setAttribute('aria-expanded','true');
    tip.showPopover();
    placeTip();
  }
  function placeTip(){
    if(!anchor||!tip.matches(":popover-open"))return;
    const r=anchor.getBoundingClientRect(),w=tip.offsetWidth,h=tip.offsetHeight;
    if(r.bottom<0||r.top>innerHeight)return hide();
    tip.style.left=Math.max(10,Math.min(innerWidth-w-12,r.left))+'px';
    tip.style.top=Math.max(10,r.bottom+h+18<innerHeight?r.bottom+8:r.top-h-8)+'px';
  }
  window.addEventListener('resize',hide);
  window.addEventListener('scroll',placeTip,{passive:true});
  const escape=s=>s.replace(/[.*+?^$(){}|[\]\\]/g,'\\$&');
  const aliases=[...lookup.keys()].filter(s=>(s.length>1&&s!=='Re')||s==='ψ'||(location.pathname.endsWith('software.html')&&'σε'.includes(s))).sort((a,b)=>b.length-a.length);
  const pattern=new RegExp(aliases.map(s=>(/^[a-zA-Z]/.test(s)?'(?<![a-zA-Z0-9])':'')+escape(s)+(/[a-zA-Z]$/.test(s)?'(?![a-zA-Z0-9])':'')).join('|'),'g');
  function annotate(root,selector){
    const used=new Map();
    for(const block of root.querySelectorAll(selector)){
      const walker=document.createTreeWalker(block,NodeFilter.SHOW_TEXT),nodes=[];
      while(walker.nextNode())nodes.push(walker.currentNode);
      const seen=new Set();
      for(const n of nodes){
        if(n.parentElement.closest('button,summary,pre,code,a,textarea,input,output,select,svg,math,.formula,.term-guide,.lex-token,.source-line,[contenteditable]'))continue;
        const s=n.nodeValue,frag=document.createDocumentFragment();
        let last=0;
        for(const m of s.matchAll(pattern)){
          const word=m[0], t=lookup.get(word);
          if(word==='Gaussian'&&!s.includes('软件')&&!location.pathname.endsWith('software.html'))continue;
          if('σε'.includes(word)&&!s.includes('σ 和 ε'))continue;
          if(focus.size)local.add(t);
          if(seen.has(t)||seen.size>=2||(used.get(t)||0)>=3)continue;
          seen.add(t);used.set(t,(used.get(t)||0)+1);
          const token=el('dfn','lex-token',word);
          token.tabIndex=0;
          token.setAttribute('role','button');
          token.setAttribute('aria-label','解释 '+word);
          token.setAttribute('aria-expanded','false');
          token.setAttribute('aria-controls',tip.id);
          token.onclick=e=>{e.preventDefault();e.stopPropagation();explain(token,t)};
          token.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();e.stopPropagation();token.click()}};
          frag.append(s.slice(last,m.index),token);
          last=m.index+word.length;
        }
        if(last){
          frag.append(s.slice(last));
          if(n.parentElement.matches('label')){
            const name=el('span','lex-label');name.append(frag);n.replaceWith(name);
          }else n.replaceWith(frag);
        }
      }
    }
  }
  annotate(document,'.control label,.metric>span,.p-plot label,.knobs label');
  annotate(document,'.learn-first>p,.method-note,#labCaption,.work-check p,.p-explain h2,.p-explain>p,.plant-info p,.plant small');
  annotate(document,'#lessonBody p,#lessonBody li,#lessonBody td,#lessonBody .observation');
  for(const box of document.querySelectorAll('#sample,.scale-detail')){
    const refresh=()=>annotate(box,'p,.recipe li,.readout,.handoff');
    refresh();
    new MutationObserver(refresh).observe(box,{childList:true});
  }
});
})();

