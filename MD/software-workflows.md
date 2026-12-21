# MD Lab 成品软件工作流对照

## 统一比较框架

把同一个小体系分别交给不同软件时，先建立这些概念字段：

| 统一字段 | 需要回答的问题 |
| --- | --- |
| System | 粒子、质量、电荷、键角二面角和周期盒子在哪里定义？ |
| Potential | 力场参数、非键项、长程静电和多体势如何组合？ |
| Integrator | 时间步、约束、多时间步和随机源在哪里配置？ |
| Ensemble | thermostat、barostat、目标温度/压力和耦合时间如何表达？ |
| Sampler | umbrella、replica、bias、ABF 或 SMD 接口在哪里？ |
| Reporter | 能量、温度、压力、轨迹和随机种子如何输出？ |
| Analyzer | PMF、RMSD、输运、热流和误差报告使用什么工具？ |

## GROMACS

GROMACS 适合课程中的“参数文件驱动工作流”。重点不是背命令，而是看懂 `.mdp` 如何把第 16-31 章的概念写成协议：积分器、`dt`、`nsteps`、`tcoupl`、`pcoupl`、约束、cutoff 和 PME 都是明确字段；拓扑和坐标则由 `.top`、`.gro` 等文件承载。

增强采样实践可以从 pull code 和 umbrella 开始，再接 PLUMED。教学对照应保存每个窗口的中心、力常数、采样长度、反应坐标直方图和 PMF 误差，而不是只截图一张自由能曲线。

## NAMD

NAMD 适合展示“大体系配置脚本 + Colvars”的工作流。PSF/PDB 负责拓扑与坐标，配置文件负责积分、Langevin 热浴、Langevin piston、PME 和输出；Colvars 可以承载距离、角度、二面角、umbrella、ABF、metadynamics 和 SMD 等集体变量操作。

课程中的软件映射重点是：第 14 章的二面角、第 16-20 章的 thermostat/barostat、第 31 章的窗口偏置，以及第 49-50 章的 ABF/SMD 怎样在一个独立的变量模块中表达。

## AMBER

AMBER 适合把力场、自由能和后处理连成一条生物分子路线。`prmtop` 保存拓扑与参数，`inpcrd` 保存坐标和速度，sander/pmemd 执行动力学或能量计算，cpptraj 负责轨迹分析。TI/FEP、umbrella、MM-PBSA 等主题可以把第 30-31 章的自由能路径连接到真实蛋白配体体系。

软件实践应区分“动力学输出”和“后处理结论”：一条能量时间序列不能直接替代收敛检查，MM-PBSA 也不能被描述成严格的实验结合自由能。

## OpenMM

OpenMM 最适合连接本项目的“从代码设计理解 MD”。它的对象边界与教学引擎很接近：

| 教学引擎 | OpenMM 概念 |
| --- | --- |
| 状态与粒子质量 | `System` |
| 势能项 | `Force` 子类或自定义 `Custom*Force` |
| Velocity Verlet/Langevin | `Integrator` |
| 当前坐标、速度、能量 | `Context` / `State` |
| 轨迹与实验记录 | Reporter |
| 可编程偏置 | Custom force、Python 控制或外部 PLUMED |

因此第 45-54 章可以先在 OpenMM 做自定义双井和 bias，再把同一协议迁移到 GROMACS、NAMD 或 AMBER。这里的重点是比较接口，而不是声称一个教学页面替代生产软件。

## LAMMPS

LAMMPS 适合材料和输运路线。`pair_style` 选择 LJ、EAM、MEAM、Tersoff 等势函数；`fix` 负责积分、控温、控压或非平衡驱动；`compute` 产生温度、应力、热流和其他观测量；`dump` 输出轨迹。

这条路线承接第 41-43 章：描述符先把局部环境变成可分析特征，EAM 再把 pair term、电子密度和 embedding energy 组成多体势，最后用 Green-Kubo 或 NEMD 估计热导率。必须同时报告热流定义、横截面积、温度梯度、相关时间和平台区间。

## i-PI

i-PI 适合讲“采样器和势能驱动器解耦”。路径积分 bead、thermostat 或 GLE 可以由 i-PI 管理，外部客户端负责给定坐标计算势能和力。这样能清晰说明第 32-40 章的状态层、采样层和力计算层之间的边界。

它也适合放在增强采样之后做组合实验：先独立验证 PIMD 的 bead 数、质量矩阵和模式热浴，再说明 bias 或 replica exchange 怎样作用于 ring-polymer 状态，避免把所有复杂度一次性塞进一个页面。

## 阶梯交换挂在哪儿（第 46 章）

本章的教学判据只有一行 Δ=(βᵢ−βⱼ)(Uᵢ−Uⱼ)，真正需要对照的是"它在真实软件里住在哪一层、统计字段叫什么"：

| 软件 | 交换住在哪里 | 要读的字段 |
| --- | --- | --- |
| OpenMM | `openmmtools.multistate`（`ParallelTempering`、`ReplicaExchange`）——判据与存储策略都在 Python 层 | 每对尝试/接受、`mbar` 自由能、按态重分组后的样本 |
| GROMACS | `gmx mdrun -multisim` 一次调用内跑满一族副本；λ 阶梯由 `.mdp` 的 `free-energy`+`couple-*` 给出，温度阶梯由 `ref_t` 给出 | `-rep` 选副本的轨迹、`energy.xvg` 里的接受率块 |
| NAMD | 副本由外部脚本/Charm++ 调度，偏置与重启走 Colvars+PLUMED | PLUMED 的 `RESTART` 文件、每副本的 collective variable |
| AMBER | `pmemd` 的 REMD 模式（`doRepEx`）以温度阶梯为主 | `mdout` 的接受率表、`cpptraj` 按温度重分组 |
| LAMMPS | `fix remd` 或 `multitemplate` + 外部调度 | 每步的交换尝试计数、各模板的温度 |
| i-PI | 客户端驱动的 `motion`/并行工作流，可与 PIMD 组合 | socket 上每副本的 bead 状态与能量 |

结论不写成"谁最好"，只记录三件事：判据住在引擎层还是外层脚本层、接受率是按"级"还是按"副本"统计、分析时能不能真正按温度重分组。关键字名随版本变化，落地前必须用当前版本文档核对——本页只保证"要核对的是这三件事"。

## 平均力偏置挂在哪儿（第 49 章）

本章的教学判据是"每箱的 ⟨−dU/dx⟩ 测没测到、稳没稳"，落地时要核对的是同一批量在真实软件里叫什么、存在哪个文件：

| 软件 | ABF 住在哪一层 | 要读的字段 |
| --- | --- | --- |
| PLUMED（配 GROMACS/NAMD/OpenMM/LAMMPS） | `ABF` 动作：按 CV 分箱累计力与计数，接入因子是它的 mixing 选项之一 | 每箱计数与累计力的落盘文件（可 `READ` 续跑）、`HIST` 直方图、梯度文件 |
| NAMD | Colvars 的 `abf on`：分箱宽度、"多少样本算满强度"、边界处理都在 colvar 块里 | `.abf.count` 直方图、每箱力输出、`addforce` 日志 |
| AMBER | `pmemd/sander` 的 ABF 开关（与 timbd 一组），配合周期性或夹取边界设置 | `mdout` 的每箱计数与累计、重启文件 |
| OpenMM | 无内置 ABF：`CustomExternalForce` 挂一张自己维护的分箱力表，每若干步重建一次——与本页 `ad49RebuildBias` 同构 | 自己导出的 bins 计数、力表版本与时间戳 |
| LAMMPS | 经 COLVARS 接口接入（同上），或 fix 外部驱动 | 每箱样本数、bias 增量 |
| i-PI | ABF 作为一种 move，配外部势能客户端 | 每箱统计、bead 状态（若与 PIMD 组合） |

结论仍不写成"谁最好"，只记录三件事：箱怎么分（宽度、边界、多维时怎么联合）、每箱多少样本才算满强度（接入因子形状）、以及**能不能拿到逐箱计数**——没有逐箱计数就无法复现本页的 `cover.bins` 与 `force.drift` 两行。关键字名随版本变化，落地前必须用当前版本文档核对。

## 非平衡功挂在哪儿（第 50 章）

本章的判据是"三条路有没有拿到同一个 ΔF"，落地时要核对的是功由谁累加、起点由谁负责、指数平均在哪里做：

| 软件 | 拖动住在哪一层 | 要读的字段 |
| --- | --- | --- |
| GROMACS | `md.mdp` 的 `pull` 代码（恒速/恒力/伞形），功的积分项由程序写出 | `pullf.xvg`、`pullwork.xvg`、每帧的 λ 与参考坐标 |
| NAMD | Colvars 的 SMD/harmonic 模式（`colvarforce`、驱动目标随时间给） | 外加力、位移轨迹、每帧能量分量 |
| AMBER | `pmemd/sander` 的拉伸/拖动流程（约束目标按步更新） | `mdout` 的分项能量、需自行按帧累加 ΔH |
| OpenMM | `CustomExternalForce` 或 `openmmtools` 的时间依赖约束 + 自定义 integrator 在每步记 ΔH | 自己导出的功序列（引擎不交回 W） |
| PLUMED | `RESTRAINT`/`MOVINGRESTRAINT` 逐步移动中心，配 `LABEL` 与每步写出的能量 | 每步的约束能与坐标，功在分析层由 ΔH 累加 |
| i-PI | 外部驱动客户端改 λ，配 `move`/优化或动力学 | socket 上每帧的能量与 λ |

三件事必须逐软件核对，否则 Jarzynski 会"安静地算错"：**功的离散定义**（是否含 ½kΔλ² 这类二阶项，只按 ∂H/∂λ·Δλ 累加会系统性低估耗散）；**每条轨迹的起点是否各自平衡**（为了省时间"从上一帧继续下一段拉伸"会让 ⟨W⟩−ΔF 变成负值，而自相关检验抓不到）；**指数平均有没有报 ESS**（只给 −T·ln⟨e^(−W/T)⟩ 一个数而不给权重有效样本数，等于在尾巴主导时假装精度很高）。关键字名随版本变化，落地前必须用当前版本文档核对。

## GaMD 挂在哪儿（第 51 章）

本章的判据是"抬起来的能量有没有被原样折回去"，所以落地时要核对的不是boost 本身怎么写，而是**V 的时序去了哪里**：

| 软件 | boost 住在哪一层 | 要读的字段 |
| --- | --- | --- |
| AMBER | `pmemd`/`sander` 的 GaMD 开关（`igastr` 选势/动能/双 boost，`gamma_emax`、`gamma_min`、`alpha` 给上限与阈值），重加权阶数由 `igamd` 一类的开关决定 | 每帧的 V（有的版本只给 ⟨V⟩ 与 Var(V) 的累计量，那就做不了高阶）、双 boost 时势能与动能两份要分开存 |
| OpenMM | 引擎不内置：用 `CustomExternalForce` 自己写 V=K(V_thr−Ũ)^n，并在 reporter 里逐帧求值 | 自定义力里的能量分量、由 `State.getEnergy()` 或 force group 单独取出的 boost 项 |
| GROMACS | 引擎不内置：接 PLUMED 的 boost 组件 | PLUMED 输出的 bias 值与阈值统计 |
| NAMD | 需外接（Colvars 负责偏置与坐标，boost 要自行加或走外部脚本） | 外加能量的逐帧值，必须与主引擎的步同步 |
| PLUMED | `BOOST`（`IVEPS` 选二次/四次、`EPS` 给上限、`BIAS=RESTRICTED` 决定只抬不压），阈值统计可由前置动作给出 | 每步的 `eps`/`bias` 值、`sigma` 与 `epsmax` 的当前估计 |
| i-PI | 在客户端或 `energy` 组件里叠加一份 boost，模拟本身仍由 i-PI 驱动 | socket 上每帧的势能分项，需要自己约定哪一份是 V |

三件事必须逐软件核对，否则 GaMD 会"跑出漂亮曲线却回不到正则系综"：**V 是不是逐帧落盘**（只存 ⟨V⟩ 与 Var(V) 两个标量，就永远做不了三阶以上、画不出权重分布，也就看不出 ESS 已经塌了）；**阈值是谁估的、有没有随体系漂移**（V_thr=⟨U⟩+κσ_U 里的两个矩来自一段先跑的常规 MD，原子数一多 σ_U 按 √N 涨，同一组 κ/Emax 在不同体系上完全不是同一种强度的 boost，双 boost 时势能项与动能项还要各自一套）；**重加权做到第几阶、有没有同时报 ESS**（只报二阶 cumulant 的 ΔF̂ 而不给权重的有效样本数，等于在 boost 过猛、几十个帧扛起整条统计时假装精度很高）。本页的对照做法是把三个数并排给出来：一阶、二阶、精确矩母，再加一行 ESS/N——近似误差与样本塌缩是两笔独立的账。关键字名随版本变化，落地前必须用当前版本文档核对。

## Weighted Ensemble 挂在哪儿（第 52 章）

WE 不动能量，所以它在任何引擎里都不是"一个力场选项"，而是<strong>包住积分器的那一层调度</strong>：落地时要核对的是谁在决定"哪些轨迹被复制"、以及复制的账有没有记下来。

| 软件 | WE 住在哪一层 | 要读的字段 |
| --- | --- | --- |
| WESTPA | 独立驱动 WE 引擎（`we_init`/`we` 段、binless 或按 CV 分箱），动力学外包给 OpenMM/AMBER | `weights`、`walker_ll`/分段轨迹、`summary` 里的 flux 与首通时间；每次重分箱的父子对应关系 |
| OpenMM | 引擎不内置 WE：用 `openmmtools` 的 HOList/state reporter + 外部调度循环，或自写 sampler 包住 `Context` | 每个 walker 的 CV、权重、父 walker ID（HOList 的 `we` 数据模型） |
| AMBER | 无原生 WE：`pmemd` 只交回轨迹与能量，重分箱由外部脚本做（历史上 WE-AMBER 走自己的 `we` 分支） | pmemd 的 restart 文件必须能逐 walker 精确读写，否则父轨迹接不上 |
| GROMACS | 无原生 WE：接 PLUMED 的 `WE`/`_weights` 或外部驱动（WExplore 一类） | PLUMED 输出的每 walker 权重与箱归属、restart 集合 |
| PLUMED | `WE` 相关动作 + `HISTOGRAM` 定义箱，`UPPER_BOUNDS/LOWER_BOUNDS` 定目标占据 | 每次重分箱写出的 `weights`、parent 标签与 `we` 日志 |
| i-PI | 客户端侧调度（i-PI 管积分与 CV，外部 WE 层管复制/合并） | socket 上每个 walk 的 CV、能量与重启状态 |

四件事必须逐软件核对，否则 WE 会"跑得很热闹但通量没法重建"：**每次克隆/合并有没有留下 (父, 子, 权重变化) 记录**（断了就没法算 first-passage，只剩一堆混合权重的轨迹）；**Σw 是否在重分箱前后逐次对账**（本页把它做成一行判据，实测单次漂移 1.8e-15~2.4e-15）；**合并幸存者的位置是否落在端点上**（取质心等于伪造一个从未被采过的构型，垒区里它已经在分界面另一侧）；**先验与目标占据是谁给的**（等配额 + 精确 π 播种是本页的奢侈，真实项目里先验来自预热估计——先验错，占据那一行就退化成自我确认）。另外记住本页实测的那条反直觉结论：WE 换到的是"每一箱都有代表"，<em>不</em>自动换成更窄的速率误差棒（把命中按权重折成 Kish 有效事件，WE 只有 39~120 条，一半算力的单链却有 184~320 次跨越）。关键字与模块名随版本变化，落地前必须用当前版本文档核对。

## MSM 与 TICA 挂在哪儿（第 53 章）

本页的 `ad53*` 模块把第 52 章那套箱换成了研究对象：不再问"谁被继续往下走"，而是问"τ 步前在态 i、现在在态 j 出现过多少次"。落到成品软件上，这条链对应三段可核对的接口约定：

- **离散化与计数必须可分组导出。** PyEMMA 的 `mfms.MSM` / `tica.tICA` 都要求先给出 `(counts, lagtimes)`，MSMBuilder 则把聚类与计数分开。本页 `ad53Accum` 用一张 `Map(lag → Float64Array(n²))` 一次采样喂多个 lag，正是为了让 CK 与 ITAT 能复用同一批计数——只留一个 lag 的实现没法做时标收敛检验。
- **可逆化是显式的一步，不是隐含假设。** `ad53MsmOf` 里 `S=(C+Cᵀ)/2` 对应 PyEMMA 的 `reversible=True`（内部是约束细致平衡的 EM，比对称化更统计高效但同样只保证可逆）。两条路的差别在稀疏计数下才显现，所以本页把"跳过可逆化"做成一个模式而不是脚注：它的谱与指示函数版 TICA 会当场分叉。
- **lag 与状态数是模型选择，不是参数调优。** 真实流程用隐含时标扫描 + VAMP 得分 + 训练/验证切分来定 lag；本页只有 CK 的归一 χ 与"装箱 / 不装箱两条路线的 t₁ 是否对上"两个代理判据，这一点写进了 `AD53_LIMITS`，不要让读者以为一个 χ 就替代了模型选择。
- **特征工程在 TICA 之前，不在之后。** mdtraj 负责算距离/二面角特征，PyEMMA 的 tICA 才在线性张成里找慢组合。本页固定 `[1, x/3, (x/3)², (x/3)³]`，并把"只用 x"的 Rayleigh 商做成变分下界那一行——它检验的是不等式，不是"这套特征好不好"。

与 GROMACS/OpenMM 的接法：轨迹读回后按同一套半开区间折箱（本页 `ad53StateOf` 与第 46/52 章的按箱质量逐字同口径），否则 π̂ 与 π 比的是两件事。真实项目里最常见的 MSM 事故不是特征分解出错，而是**改了状态定义却没重做 lag 收敛**——报告里那个 t₁ 属于一个已经不存在的模型。

## 方法选择与交叉验证挂在哪儿（第 54 章）

本章没有新算法：`ad54Leg*` 六条腿分别是第 45/46/48/49/52/53 章内核的一次直接调用，把它们放在同一张表上的是四件工程事——统一 schema、场外裁判、资格门、成本账。落到成品软件里，它们各有各的位置。

- **统一结果 schema 对应现成的交换格式。** `alchemlyb` 把 TI / BAR / MBAR 的输出压成同一个带 ΔG 与误差的 DataFrame，`pymbar` 再给它们同一套置信区间；WE 一侧则是 WE-HAM data model（父 walker、子 walker、权重变化）。本页的 `mdlab.bakeoff/1` 是同一件事的最小版本：`{id, dA, se, seNaive, steps, flips, bins, bar}` 八个字段缺一项就不许进比较表（`schema.fields` 行）。真实项目里"两种方法不一致"半数其实是"两种方法量的不是同一个量"——第 50 章的 Jarzynski 给沿 λ 的 ΔF、第 51 章 GaMD 只保证 boost 面上重加权，所以它们进决策表而不进这张表。
- **误差棒口径必须随方法一起导出。** 六条腿的 se 各按自己那一章的约定算（τ_int 放大 / Kish ESS / 有效事件数 / 两侧有效计数），换算成 ΔA 只走一次 delta method；`pymbar` 的 statistical inefficiency g、`PyEMMA` 的有效样本数都是同一类信息。只报点估计不报口径，等于让两把不同刻度的尺子比谁更准——`bars.inflated` 行（最窄那条腿 se/se_naive ≥1.5）就是为这件事设的哨。
- **裁判要在场外。** `alchemtest` 与解析极限（理想气体、 harmonic 熵）、第 44 章的真实软件对账、`PyEMMA` 的训练/验证切分都是场外证据；本页用配分函数在 CV 网格上积出的左右质量。关键是判据写成**结构性**的：参考值不许逐位等于任何一条腿的输出（`ref.independent`）、重算必须逐位相同（`ref.reproducible`）。把裁判换成某条腿自己，"与参考一致"那行立刻假绿，而两两 z 矩阵（`pair.z`）不动——它不看参考，正是为抓这种自我确认而存在。
- **资格门与成本账是论文里的横轴。** 常见做法是把误差对 GPU-hours 画成对数轴（cost-normalized error），门则通常由重叠/ESS 决定。本页把两件事都做成了滑块可推翻的判据：门槛取**棒宽**（≤0.09ε）而不是翻墙次数——用次数当门会把诚实的 REMD/MSM 一起逐出；`cost.fair` 允许算力极差 ≤16×，而 `uneven` 模式让 WE 跑它本章默认的 4000 段、MSM 跑 36 条链，极差当场涨到 48.5×。一张只报"谁更准"、允许各家自带预算的表，可以把任何结论做出来。
- **记录要能被第三方原样读回。** `record.roundtrip` 检查 JSON 解析回来再序列化是否逐位相同，非有限数走 null 哨兵（填 0 会伪装成"一次都没翻墙"，填帧数会伪装成"翻得最勤"——后者是本页真实犯过的错）。对应到工程实践：OpenMM 的 `StateDataReporter` 列名、GROMACS 的 `xvg` 表头、WE-HAM 的字段完整性，决定的是同一张表半年后还能不能被复核。

与多软件流水线的接法：本页六条腿共享一个随机流和一个初态，因此"同预算"是可核对的；真实项目里跨软件比较必须先把初态、力场、拓扑与采样长度对齐，再谈方法差异——否则对不上的地方永远分不清是算法还是配置。顺序也因此定死：先问谁有资格进表（`gate.count`），再问谁更准（`agree.count` 与 `pair.z`），最后才问谁更快（`cost.fair`）。

## 结课项目

选一个可控的小体系，保存同一份协议表：

1. **教学引擎：** 双井或两粒子势，展示状态、力、积分和一个增强采样器。
2. **OpenMM：** 用对象 API 重现同一势和同一统计量。
3. **GROMACS/NAMD/AMBER：** 选择水或小肽，完成 NVT/NPT、轨迹输出和一个自由能入口。
4. **LAMMPS：** 选择 EAM 小晶体或热导率体系，记录材料势和输运分析。
5. **i-PI：** 选择谐振子或小分子，记录 bead 数、模式热浴和外部驱动器协议。

最终报告统一包含：输入参数、软件版本、随机种子、初始结构、平衡/生产区间、输出字段、统计误差、失败条件和交叉验证结论。

## 交叉验证的最小可用样本（第 44 章）

上面这些字段最终要能被写成一份记录，所以第 44 章给了一个完整闭环：教学引擎与 OpenMM 8.6（Reference 平台、双精度）跑同一份协议，力层在同一批 12 位有效数字坐标上比到 10⁻¹²，能量层分别记账两种时间格点约定下的漂移，统计层只按合并误差棒判重合；记录里连"这条腿因为改了哪个字段而作废"都写清楚，导出为 `mdlab.experiment/1` JSON 与 Markdown 报告。

同一份代码换宿主也会脱相：node 与 Chromium 的 V8 从第 14 位分岔，同一条 NVT 腿在验收内核里给 z=0.30、在页面动画里给 z=0.14，两个读数都落在同一误差棒内。这条事实本身就是"统计腿不能判相等"的最直接证据。

## 官方文档入口

- GROMACS：<https://manual.gromacs.org/>
- NAMD：<https://www.ks.uiuc.edu/Research/namd/>
- Colvars：<https://colvars.github.io/>
- AMBER：<https://ambermd.org/>
- OpenMM：<https://docs.openmm.org/latest/userguide/>
- LAMMPS：<https://docs.lammps.org/>
- i-PI：<https://ipi-code.org/>
- PLUMED：<https://www.plumed.org/doc>
