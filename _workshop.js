// Linked outcomes for every chapter. Each row contains the skill, check,
// correct choice, alternative and the reason shown after a successful check.
(() => {
const lessons={
MD:`设定初态，读出步数|重置后点一次「单步」，步数是多少？|1|0|单步只推进一个时间步，重置才回到起点。
用速度更新位置|速度不变，步长翻倍，同样走 10 步，位移呢？|变成两倍|保持不变|每步走 v × Δt，走 10 步就是 10vΔt。
让两个粒子互相施力|两粒子只受彼此作用，总动量怎样变？|保持不变|随靠近而增大|两次冲量等大反向，相加为零。
按距离判断吸引或排斥|把距离从 1.12σ 调到 1.13σ，力怎样变？|从排斥变吸引|从吸引变排斥|势阱最低点在约 1.12246σ，两侧斜率相反。
用两次半步更新速度|移动粒子后，后半步速度用哪一个力？|新位置的力|沿用旧位置的力|前半步用旧力，移动后重算力，才完成一步。
跨边界找最近的粒子|盒长 10，两个粒子在 0.2 和 9.8，最近相距多少？|0.4|9.6|把 9.8 平移一个盒长到 −0.2，就能看见最近的邻居。
给轨迹加上能量和动量检查|总能量守恒时，动能增加 0.2，势能呢？|减少 0.2|增加 0.2|把两条曲线相加，变化应互相抵消。
量出积分造成的能量漂移|不接热浴，总能量持续上升，先改什么做对照？|缩短步长|强制固定温度|缩短步长能检验积分误差，控温会改变能量交换。
把温度调到目标值|每步都精确缩放到目标温度，会压低什么？|温度涨落|粒子数|速度一起缩放会把瞬时动能拉回目标值。
只算截断范围内的力|位置不变，放大截断半径，范围内的粒子对数呢？|不减|一定减少|原来圈内的粒子对仍在新圈内。
缓存邻居，减少重复搜索|为什么邻居表要比截断范围多留一圈？|预留移动空间|让远处的力变大|粒子移动后，原先在圈外的邻居也可能进入作用范围。
从轨迹读出间距与位移|想知道近邻通常相距多远，先看哪里？|g(r) 的首个主峰|MSD 的长时斜率|一个描述空间分布，一个描述位移随时间的增长。
给键长加回复力|把弹簧键拉长到平衡长度以外，力指向哪里？|缩短键长|继续拉长|弹簧力把键长拉向平衡值。
限制三原子的夹角|两个键长固定后，哪一项还能改变分子形状？|键角|整体平移|夹角改变会移动两个端点的相对位置。
比较绕键旋转的能量|在二面角势能曲线上，局部稳定构象对应哪里？|谷底|峰顶|小幅转动离开谷底需要增加能量。
叠加带电粒子的作用力|只把一个电荷反号，哪项力会反向？|库仑力|短程排斥力|库仑力取决于两个电荷的乘积。
用阻力和噪声模拟热浴|只留阻力，去掉随机力，会发生什么？|持续耗散能量|自动维持目标温度|阻力耗能，随机力补充能量。
比较控温后的波动|平均温度相同时，还看什么能区分温度涨落？|温度标准差|目标温度|标准差反映读数偏离均值的幅度。
从速度样本画出分布|质量不变，升高温度，平衡速度分布怎样变？|变宽|变窄|典型热运动速率随温度的平方根增大。
算出相互作用对压力的贡献|粒子相互作用对压力的贡献看哪一项？|维里项|纯动能项|维里项同时用到了距离和作用力。
让盒子响应压力变化|内部平均压力高于目标值，压浴倾向怎么调盒子？|放大|缩小|膨胀可以缓解过高的内部压力。
消除初始结构的严重重叠|判断最小化是否接近驻点，重点看什么？|最大受力是否接近零|步数是否够多|势能的梯度趋近零时，力也趋近零。
同时约束键长和相对速度|键长固定，沿键方向的相对速度应是多少？|零|等于质心速率|沿键的相对速度就是键长的变化率。
找出可用的步长范围|比较两个步长的长期漂移，应保持什么相同？|模拟的物理时长|积分步数|步数乘以步长才是经过的时间。
消除截断处的跳变|只给截断内的势能加常数，能保证力连续吗？|不能|能|常数的导数为零，截断内的力没有改变。
补回截断外的静电作用|远处电荷超出实空间截断后，哪一项仍反映其影响？|倒空间项|键角项|Ewald 把长程部分交给倒空间求和。
检查周期体系的净电荷|从中性体系改为带电体系，多检查哪一项？|背景电荷修正|时间步数|周期复制净电荷会改变静电求和的处理方式。
给平均值加误差条|相邻帧强烈正相关，都按独立样本算会怎样？|低估误差|增加独立信息|相似的帧重复了部分信息，独立样本数更少。
从关联曲线积分估算输运量|积分短暂变平后又明显漂移，能确定收敛吗？|还不能|已经收敛|应改变积分窗口，检查尾部噪声的影响。
用两条路径核对扩散系数|速度自相关积分应与哪项结果对照？|MSD 长时斜率换算值|势能最低值|两种算法都可估计正常扩散区的扩散系数。
沿参数路径积分求自由能差|热力学积分累加的是哪一个量？|能量对参数的导数均值|各窗口的总步数|沿参数对导数的系综平均做积分，得到自由能差。
拼接不同窗口的采样|两个相邻窗口完全不重叠，先怎么做？|补中间窗口|直接连接两条曲线|重叠区提供了判断各窗口相对权重的依据。
把一个量子粒子表示成环|一圈珠子对应几个量子粒子？|一个|每颗珠子一个|各珠子代表同一粒子的不同虚时切片。
分离质心运动和内部振动|所有珠子一起平移，改变哪一项？|质心位置|相邻珠子间距|共同位移会在坐标相减时消去。
检验珠子数是否足够|增加珠子后，估计值的变化应与什么比较？|统计误差|粒子编号|变化小于误差时，当前精度下已难分辨差异。
核对坐标变换接口|变换再反变换后，哪项应接近零？|坐标重构误差|原始坐标|往返变换应还原同一组位置。
区分粒子间作用和环内弹簧|同一粒子相邻虚时切片之间由什么连接？|环内弹簧|粒子间库仑力|环内连接来自量子动能的离散表示。
调整各个模式的运动快慢|弹簧刚度不变，模式质量变大，振动怎样变？|变慢|变快|振动频率与质量的平方根成反比。
给不同振动模式控温|只看总温度能发现所有模式的过热吗？|不能|能|一个模式偏热，另一个偏冷，平均后可能刚好抵消。
分开平衡和正式采样|初始均值还在持续漂移，先把这段当什么？|平衡段|稳定样本|初态影响尚未消失，会偏移采样均值。
核对文件读写和单位换算|同一距离从 nm 换到 Å，数值怎样变？|乘 10|除以 10|1 nm 等于 10 Å，读回后应恢复原值。
检验局部环境的对称性|整体平移后，只依赖相对距离的描述符怎样变？|不变|随位移增大|每一对坐标相减时，整体位移都会消掉。
把周围环境计入原子能量|固定一对原子间距，再靠近第三个原子，嵌入能会变吗？|可能改变|必定不变|邻居会改变局部电子密度。
对照两种热导率估计|两种算法的均值不同，先一起比较什么？|误差范围|绘图颜色|有限采样带来不确定性，均值差异未必显著。
对齐两个软件的模拟条件|步数一样但步长不同，应该对齐什么再比？|物理时刻|输出行号|同一行输出可能来自不同的演化时刻。
用接受概率筛选试探步|位移极小，几乎每步都接受，样本就独立吗？|未必|一定独立|小步移动后，相邻构型仍可能十分相似。
检查副本能否跨温区往返|交换接受率高，还要检查什么？|完整往返次数|副本名称|局部频繁交换可能仍然跨不过某个温区。
填平已访问的低谷|反复在同一低谷叠加正偏置，逃出低谷会怎样？|更容易|更困难|低谷被抬高，相对能垒随之降低。
让偏置增量逐渐减小|同一位置的偏置不断累积，新加的峰怎样变？|越来越低|越来越高|良温方案会随已有偏置增大而削弱增量。
按位置积累平均力|某个区间几乎没有样本，最缺什么？|该区间的力数据|更细的绘图线条|样本不足时，局部平均力很不稳定。
从双向做功估计自由能差|正反向功分布重叠很少，交点估计如何？|不稳定|更精确|交点附近缺少样本，微小噪声就会改变结果。
恢复加速前的分布|抬高低能区后，如何估计原体系的平衡分布？|按偏置重加权|直接计数|加速改变了各区域被访问的概率。
分裂和合并稀有路径|一条路径等分成两条，单条权重怎样变？|减半|保持原值|两条子路径的权重之和应等于原权重。
用转移统计找慢过程|改变滞后时间，最慢时间尺度怎样才更可信？|出现稳定区间|随之持续剧变|稳定区间说明估计对滞后时间较不敏感。
在相同成本下比较采样效果|两种方法每步耗时差很多，怎么比较效率？|固定总计算预算|只固定步数|同样的预算下才能公平比较误差和覆盖范围。`.split('\n').map(s=>s.split('|')),
QM:`检查波包总概率|归一化后，整个空间的总概率应接近多少？|1|0|所有位置上的概率加起来为 1。
从位置分布读出动量展宽|压窄同类高斯波包，动量分布怎样变？|变宽|变窄|空间越局域，需要叠加的波数范围越宽。
检验波包演化的数值误差|总概率守恒就能保证能量误差也为零吗？|不能|能|分裂传播可以保范数，同时仍有时间离散误差。
用虚时传播筛出基态|虚时演化中，哪部分相对衰减更快？|高能态|最低能态|能量越高，指数衰减越快。
测量势垒后的透射概率|能量低于矩形势垒时，加宽势垒，透射通常怎样变？|减小|增大|波函数在势垒内衰减，穿过更宽的势垒更难。
用更多基函数改进能量|保留旧基函数再增加新函数，变分最低能量会怎样？|不升高|必定升高|原来的解仍在扩大后的空间里。
数出氢轨道的径向节点|氢原子 2s 轨道在原点之外有几个径向节点？|1 个|2 个|径向节点数为 n − ℓ − 1。
从成键曲线找平衡键长|在哪个位置读出稳定键长？|势能谷底|势能峰顶|在谷底向任一侧移动，能量都会升高。
检查电子密度是否自洽|相邻两轮的密度差持续减小，意味着什么？|逐渐自洽|电子逐渐消失|输入和输出的密度正在趋于一致。
叠加不同电子排布|在同一基组里扩大 CI 空间，保留旧组态，最低能量呢？|不会升高|必须升高|允许的组态组合更多，原来的组合依然可用。
调量子态参数寻找低能态|寻找基态时，优化器要压低哪个量？|能量期望值|量子态范数|归一化试探态的能量期望值给出基态能量上界。
识别电子对自身的误排斥|只有一个电子，真实的电子间排斥是多少？|零|随密度增大|没有第二个电子，非零的自排斥来自近似。
检查微扰修正能否信赖|分式的分子固定且非零，能量分母接近零，修正的绝对值呢？|可能很大|必定很小|用很小的数作除数会放大修正。
用密度更新有效势|求出新轨道后，下一轮用什么重建有效势？|新的电子密度|原子编号|占据轨道给出电子密度，密度决定相应的有效势。
计算高斯轨道的重叠|两个同号 s 型高斯函数逐渐分开，重叠怎样变？|减小|增大|两个函数同时较大的区域逐渐缩小。
检验拉断化学键时的能量|检查解离极限要看曲线的哪一端？|大核间距|极小核间距|原子充分分开时，能量应趋向分离碎片的能量。
从势阱曲率估计频率|质量不变，最低点附近曲率更大，频率呢？|更高|更低|势阱越陡，偏离同样距离时的回复力越强。
把电子态变成核的平均受力|电子态发生变化，核的位置暂时相同，平均力会变吗？|可能改变|一定不变|平均力取决于当前电子态。
由电场响应求极化率|弱场下，偶极矩对电场的斜率给出什么？|极化率分量|平衡键长|斜率衡量单位电场变化引起的偶极响应。
追踪键长变化时的偶极|比较带电分子的偶极矩，需统一什么？|坐标原点约定|图线颜色|净电荷不为零时，移动原点会改变偶极矩。
估计基组极限能量|只研究基组收敛时，各次计算要固定什么？|理论方法和几何|基函数数量|固定其余条件才能分离基组变化的影响。
区分垂直与绝热电离|移走电子后固定原来的核坐标，得到哪种电离能？|垂直电离能|绝热电离能|垂直过程不让离子结构弛豫。
对齐软件和模型的设置|同一分子和基组，方法不同，能量还必须相等吗？|不必|必须|改变电子结构近似也会改变预测能量。
拆分基组误差和方法误差|固定近似方法，基组趋于完备，什么误差仍可能存在？|方法误差|基组不完备误差|更大的表示空间不会自动修正方法本身的近似。`.split('\n').map(s=>s.split('|')),
AIMD:`量出原子核积分误差|比较两次谐振子演化的积分精度，优先看什么？|能量偏离初值的幅度|轨迹颜色|孤立谐振子的精确运动保持能量。
对照相空间轨迹的稳定性|孤立谐振子的相轨迹持续向外扩张，说明什么？|能量虚增|能量守恒|振幅不断增大，说明数值算法引入了额外能量。
从核间距找到势阱最低点|光滑势阱最低点的沿键力是多少？|零|最大值|力是势能对位置导数的负值。
用差分核对解析力|基函数跟着核运动，求力时还要检查什么？|Pulay 项|输出频率|基函数随核坐标改变，也会贡献能量导数。
让电子计算随原子核更新|核移动后，下一步受力应基于什么？|新构型的电子基态|一直沿用初态|势能面上的力取决于当前核坐标。
区分系统能量和热浴交换|接上热浴后，粒子自身的能量能波动吗？|能|不能|粒子可以和热浴交换能量。
比较电子与核的运动时间尺度|电子虚拟质量增大，电子自由度通常怎样变？|变慢|变快|相同驱动力下，质量越大加速度越小。
从约束力重建自由能曲线|在单个反应坐标位置采样够久，就能得到整条曲线吗？|不能|能|重建曲线需要沿路径在多个位置采样。
测量跨越能垒的速率|比较两组越垒次数时，还需要知道什么？|观察时长|轨迹颜色|速率要把事件数换算到单位时间。
划分量子区与经典环境|环境电荷参与量子计算，什么可能随之改变？|量子区电子密度|核的元素种类|外部电场可以使电子云重新分布。
检查量子核的位置分布|增加珠子数是在增加什么？|虚时切片|真实原子|同一个原子核由更多切片表示。
观察热量从边界传入|只给边界控温，内部温度会立刻同步吗？|通常不会|一定同步|能量通过粒子间相互作用逐渐传递。
让连接原子跟随跨区键|跨边界键转动，连接原子应怎样动？|跟随键方向|固定在原点|连接位置由边界两端的几何关系决定。
计入轨道方向对弯曲的影响|与球对称 s 轨道相比，p 轨道更需考虑什么？|取向|轨道编号颜色|轨道相对方向会影响重叠和成键。
把电子结构输出接入核动力学|软件输出能量梯度，转成力要做什么？|取负并对齐单位|直接当成速度|力与能量梯度方向相反。
追踪振动穿过周期边界|波从一侧离开周期盒后，在哪里继续？|另一侧|原地消失|周期边界把相对的两端相连。
区分质心和环内振动|珠子相对质心振动，质心一定移动吗？|不一定|一定|相反方向的位移可以在求平均时抵消。
计算同一物理量的时间关联|相关曲线很快衰减到零，表示什么？|很快失去线性相关|粒子停止运动|衰减反映不同时间读数之间的关联变弱。
分开相邻谱峰|采样间隔固定，怎样改善频率分辨率？|延长观测时间|缩短观测时间|频率间隔与总观测时间成反比。
从虚时数据重建频谱|换先验后峰宽明显变化，该怎样判断？|峰宽依赖先验|峰宽已唯一确定|不同频谱可能给出很接近的虚时数据。
检验重建的峰是否可靠|拟合误差很小，就一定能分辨两个近峰吗？|不能保证|一定可以|不同的峰形可能落入同一数据误差范围。
分解组内和组间波动|各组内部几乎不变，组均值相差很大，哪项占主导？|组间差异|组内波动|不同组的中心位置产生了主要差异。
排除不符合非负约束的解|加上非负约束后，哪些解被排除？|含负分量的解|全正的解|可行区域要求每一个受限分量都不小于零。
用条件概率计算联合概率|再增加一个必须满足的条件，联合概率会怎样？|不增大|一定增大|每一步都乘上一个不大于 1 的条件概率。
用行列式零点识别奇异矩阵|方阵行列式为零，能否直接求逆？|不能|能|至少有一个方向被映到零。
用上下界夹住积分值|哪项越小，积分值被限定得越精确？|上界与下界之差|上界与下界之和|真值位于两界之间，区间宽度限制了不确定性。
检验降维损失|只保留主要方向后，怎样判断是否丢失关键信息？|与参考值比较|只看运行时间|计算变快并不能说明近似误差足够小。
比较精度和计算成本|目标误差相同，如何比较三种算法的效率？|比较达到目标的耗时|只比较最终小数位数|同一精度要求下的计算成本才有可比性。`.split('\n').map(s=>s.split('|')),
TN:`估算多体态需要的存储量|完整存储自旋 ½ 链，增加一个格点，振幅数怎样变？|翻倍|只加一个|每个原有基态都有两种新的自旋选择。
根据纠缠谱选键维|显著的奇异值变多，保持精度通常需要什么？|增大键维|减小键维|每个保留的奇异值都需要一个通道。
计算截断丢掉的权重|只丢掉一个奇异值 0.1，丢失的平方权重是多少？|0.01|0.1|截断权重是被丢弃奇异值的平方和。
追踪淬火后的纠缠增长|纠缠显著增长，固定键维下哪项可能变大？|截断误差|格点数|有限的键维难以表示越来越多的纠缠。
分辨时间离散和截断误差|想单独检验步长误差，改变步长时先固定什么？|键维|迭代次数|保持键维和总虚时一致，减少其他变化的干扰。`.split('\n').map(s=>s.split('|')),
ML:`检查训练点之间的预测|曲线经过所有训练点，能保证点间也准确吗？|不能|能|训练点之间仍可能出现额外振荡。
找出数值求导的合适步长|差分步长极小时，什么误差可能被放大？|舍入误差|训练集误差|相近数相减再除以极小步长会放大数值噪声。
从能量斜率预测力|两条势能曲线在一点相交，该点的力一定相同吗？|不一定|一定|力取决于斜率，两条曲线可以有不同的斜率。
检验训练范围外的预测|只测试训练区间内的点，验证了外推吗？|没有|验证了|外推需要用训练范围以外的数据检验。
检验相空间面积守恒|一对共轭变量做辛演化，初始小区域的面积怎样变？|保持不变|持续缩小|区域可以拉长和弯曲，同时保持面积。
比较训练损失与留出损失|一次留出损失略低于理论熵，能判定程序错误吗？|不能|能|有限样本的平均损失会波动。`.split('\n').map(s=>s.split('|')),
CFD:`用散度检查不可压缩性|不可压缩速度场的散度应接近多少？|零|局部涡量|流体微团可以旋转，同时保持体积。
识别陡峭波前的数值振荡|想检查离散方案造成的过冲，优先放大哪里？|波前附近|平坦区中央|快速变化的区域对离散方法更敏感。
追踪不同尺度间的传递|谱图上更高的波数对应什么尺度？|更小的尺度|更大的尺度|波长和波数成反比。
从扰动振幅估计增长率|扰动按指数增长，哪条曲线的斜率给出增长率？|对数振幅随时间|振幅的倒数随时间|指数函数取对数后变成直线。
区分格点迁移和局部碰撞|哪一步把分布送到相邻格点？|迁移|局部碰撞|碰撞在本格点重新分配各方向的分布。
对照解析解定位误差|两条曲线看似重合，怎样找出最大偏差？|逐点取差的绝对值|只比较平均值|正负误差可能在平均时抵消。`.split('\n').map(s=>s.split('|')),
MC:`检验随机数之间的相关性|直方图均匀就足够证明相邻随机数独立吗？|不够|足够|直方图没有记录相邻样本的配对关系。
核对成对状态的概率流|详细平衡要求一对状态间的双向概率流怎样？|相等|都必须为零|正反概率流互相抵消，仍然可以发生转移。
用枚举结果校准采样均值|小体系可以遍历全部状态，用什么做基准？|按目标权重求和|最后一个样本|枚举能直接计算目标分布下的均值。
比较不同尺寸的临界峰|只测一种尺寸就能判断峰位怎样随尺寸变化吗？|不能|能|尺寸依赖需要多组尺寸对照。
成片更新关联的自旋|一次集群翻转会改变什么？|整组自旋的方向|晶格的大小|同一集群中的自旋一起翻转。
用态密度预测不同温度的均值|固定能级和简并度，改变温度会改变什么？|玻尔兹曼权重|能级的状态数|每个能量的状态数固定，热权重随温度变化。
从不同初态检查两相采样|两种初态长期停在不同相，首先怀疑什么？|跨相采样不足|已经充分混合|高能垒可能让轨迹保留初态的影响。
检验各区域的采样权重|已经访问所有区域，还要核对什么？|各区域停留比例|区域名称|访问过每处并不能保证频率符合目标分布。
从重复事件统计等待时间|估计平均逃逸时间，哪种数据更可信？|多次独立逃逸|一次最快逃逸|等待时间有分布，最快的一次无法代表平均。`.split('\n').map(s=>s.split('|'))
};
const make=(tag,cls,txt)=>{
 const el=document.createElement(tag);
 if(cls)el.className=cls;
 if(txt!=null)el.textContent=txt;
 return el;
};
function download(name,source){
 const a=make('a');
 a.download=name;a.href=URL.createObjectURL(new Blob([source],{type:'text/plain;charset=utf-8'}));
 a.click();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
}
const lesson=r=>lessons[r.id][+r.num];
const skill=r=>lesson(r)[0];
const id=r=>r.id+' '+r.num;
const key=r=>'check-v1-'+r.id+r.num;
window.chemOutcome=skill;
window.chemWorkshop=({rows,steps,station,current,root,route,read,save,t})=>{
 const q=s=>document.querySelector(s);
 const path=route||current&&new URLSearchParams(location.search).get('path')==='1'&&steps.some(([url])=>url===current.url);
 const list=path?steps.map(([url])=>rows.find(r=>r.url===url)):rows.filter(r=>r.id===station);
 if(!list.length)return;
 const url=r=>root+r.url+(path?'?path=1':'');
 const scope=path?t('16 步入门','16 steps'):station;
 const transient=new Map();
 const record=r=>transient.has(r)?transient.get(r):read(key(r),null);
 let entries;
 const count=group=>group.filter(r=>entries.get(r)).length+' / '+group.length;
 const handlers=[];
 function refresh(){
   entries=new Map(list.map(r=>[r,record(r)]));
   handlers.forEach(fn=>fn());
 }
 const book=make('dialog','work-dialog');
 book.setAttribute('aria-labelledby','work-title');
 document.body.append(book);
 const title=make('h2');title.id='work-title';
 const close=make('button','work-close',t('关闭','Close')+' ×');
 close.onclick=()=>book.close();
 const head=make('header');
 head.append(title,close);
 const body=make('div','work-body');
 book.append(head,body);
 function open(label){
    title.textContent=label;body.replaceChildren();
    if(!book.open)book.showModal();
    book.scrollTop=0;
 }
 function notebook(){
    refresh();
    open(scope+' · '+t('搭建记录','Notebook')+'   '+count(list));
    const done=list.filter(r=>entries.get(r));
    const markdown=['# ChemLab · '+scope+'   '+count(list)];
    if(done.length){
       const exportBtn=make('button','work-btn',t('下载记录 .md','Download .md'));
       exportBtn.onclick=()=>download('ChemLab-'+(path?'16':station)+'.md',markdown.join('\n\n')+'\n');
       body.append(exportBtn);
    }else body.append(make('p','',t('答对章末小题后，这里会留下你掌握的步骤和当时的实验读数。','Pass a check to save the skill and current readings.')));
    const resume=list.find(r=>!entries.get(r));
    if(resume){
       const a=make('a','work-resume',t('下一项待验收','Next unchecked')+'  ·  '+id(resume)+'  '+skill(resume)+' →');
       a.href=url(resume);body.append(a);
    }
    let stage;
    for(const r of done){
       if(stage!==r.stage){
          stage=r.stage;
          const heading=r.id+'   /   '+stage.name;
          body.append(make('h3','',heading));markdown.push('## '+heading);
       }
       const e=entries.get(r);
       const line=make('section','work-entry');
       const link=make('a','',id(r)+'   '+skill(r)+' ↗');
       link.href=url(r);
       const values=e.values.map(v=>v.name+' '+v.value).join('   ·   ');
       line.append(link,make('p','',lesson(r)[4]),make('small','',values));
       body.append(line);
       markdown.push('### '+id(r)+'   '+r.title,skill(r)+'。'+lesson(r)[4],values);
    }
 }
 const log=make('button','work-log');
 log.onclick=notebook;
 handlers.push(()=>{log.textContent=t('搭建记录','Notebook')+'  '+count(list)});
 if(!current){
    const band=make('div','work-band');
    const lead=make('a');
    const meter=make('div','work-meter');
    meter.setAttribute('aria-hidden','true');
    const dots=list.map(r=>meter.appendChild(make('i')));
    handlers.push(()=>{
      const next=list.find(r=>!entries.get(r));
      lead.href=url(next||list[0]);
      lead.textContent=next?(list.some(r=>entries.get(r))?t('接着搭','Continue'):t('开始','Start'))+'   ·   '+id(next)+'   '+skill(next)+' →':t('全部验收通过，回到第一章 ↗','All checked. Review ↗');
      dots.forEach((dot,i)=>dot.className=entries.get(list[i])?'complete':next===list[i]?'upcoming':'');
    });
    band.append(lead,meter,log);
    const host=route?q('.chem-path'):q('.catalog-tools');
    host.before(band);
    const cards=[...document.querySelectorAll(route?'.chem-path > div:not(.work-band) > a':'.phase-rows .course-card')];
    cards.forEach((a,i)=>{
       const r=list[i],gain=make('span','work-gain');
       if(route)a.querySelector('small').replaceWith(gain);
       else{
         a.querySelector('svg').before(gain);
         a.dataset.search+=' '+skill(r).toLowerCase();
       }
       handlers.push(()=>{
         const ok=!!entries.get(r);
         a.classList.toggle('work-done',ok);
         gain.textContent=(ok?'✓  ':'＋  ')+(route?id(r)+'   ·   ':'')+skill(r);
       });
    });
    if(!route)for(const section of document.querySelectorAll('.phase')){
      const group=list.filter(r=>'stage-'+r.stage.index===section.id);
      const label=make('span','work-count');
      section.querySelector('header').append(label);
      handlers.push(()=>label.textContent=t('已验收 ','Checked ')+count(group));
    }
 }else{
   const n=list.indexOf(current),prev=list[n-1],next=list[n+1];
   const [added,question,answer,other,why]=lesson(current);
   const chain=make('div','work-chain');
   for(const [r,label] of [[prev,t('上一步','Previous')],[current,t('本章新增','New')],[next,t('下一步','Next')]]){
      if(!r)continue;
      const cell=make(r===current?'div':'a','work-part'+(r===current?' here':''));
      if(r!==current)cell.href=url(r);
      const number=make('small','',label+'  '+(path?id(r):r.num));
      cell.append(number,make('span','',skill(r)));
      chain.append(cell);
      handlers.push(()=>cell.classList.toggle('done',!!entries.get(r)));
   }
   const actions=make('div','work-actions');
   const project=window.chemProjects?.[current.id+current.num];
   if(project||window.mdKit&&current.id==='MD'&&+current.num<12){
      const start=project?current.stage.start:0;
      const stepKey=i=>current.id+String(i).padStart(2,'0');
      const first=+current.num===start;
      const code=make('button','work-code',t('对照代码','Compare code')+'  .py');
      code.onclick=()=>{
         open(current.id+' '+String(start).padStart(2,'0')+'–'+current.num+'   ·   '+added);
         const blocks=project?Array.from({length:+current.num-start+1},(_,j)=>({version:start+j,source:window.chemProjects[stepKey(start+j)].source})):window.mdKit(+current.num);
         const filename=current.id.toLowerCase()+'_'+current.num+'.py';
         const dl=make('button','work-btn',t('下载完整程序','Download')+'  '+filename);
         const pre=make('pre','work-source');
         const toggle=make('button','work-toggle');
         function mode(all){
            toggle.textContent=all?t('只看本章改动','Changes only'):t('看完整代码','All code');
            toggle.onclick=()=>mode(!all);
            pre.replaceChildren();
            let gap=false;
            for(const block of blocks){
               const fresh=block.version===+current.num;
               if(!all&&!fresh){
                  if(!gap)pre.append(make('span','gap','  …'));
                  gap=true;continue;
               }
               gap=false;
               for(const line of block.source.split('\n')){
                  if(!all&&!line)continue;
                  pre.append(make('span',fresh?'fresh':'',line||' '));
               }
            }
            pre.scrollTop=0;
         }
         mode(first);
         dl.onclick=()=>download(filename,blocks.map(b=>b.source).join('\n')+'\n');
         const example=project?[first?current.stage.name:window.chemProjects[stepKey(+current.num-1)].result,project.result]:[
           ['从零开始','第 1 步，x 仍为 8，下一章才加入运动'],
           ['只增加步数','v = 1.8，走一步，x 从 8 变为 8.009'],
           ['只移动一颗粒子','两个粒子受力 +0.720 和 −0.720，总动量为 0'],
           ['弹簧力大小为 0.720','同样相距 1.4，换成 LJ 力后约为 1.672'],
           ['只推进一步','连续推进 1000 步，第一颗粒子到达 x ≈ 4.031'],
           ['0.2 和 7.8 直线相距 7.6','盒长为 8 时，跨边界只相距 0.4'],
           ['只能读到盒内位置','末态总能量约 −0.46068，总动量为 0'],
           ['只看末态能量','换成 6 个粒子，记录全程最大能量偏差约 0.00063'],
           ['孤立演化，监测能量漂移','每步缩放速度，末态温度为 0.2'],
           ['6 个粒子共 15 对','截断半径 2.5，末帧只剩 10 对在范围内'],
           ['每步遍历全部 15 对','缓存邻居后，末态总能量仍约为 −4.04478'],
           ['输出末态能量和邻居数','统计整条轨迹的 g(r)，末帧 MSD 约为 0.13951']
         ][+current.num];
         const diff=make('div','work-diff');
         example.forEach((text,i)=>{
            const box=make('div');
            box.append(make('small','',i?t('本版结果','Output'):first?t('起点','Start'):t('上一步','Previous')),make('span','',text));
            diff.append(box);
         });
         body.append(diff);
         if(current.id==='MD'&&+current.num===43){
            const heat=make('a','work-resume','用 20 W/(m·K) 计算设备壁面热流 →');
            heat.href='../software.html?lab=IND&case=heat&from=MD43';diff.after(heat);heat.style.marginBottom='15px';
         }
         body.append(dl);
         if(!first)body.append(toggle);
         body.append(make('p','',project?t('绿色标出本章新增代码。每个阶段从独立示例开始，运行需要 Python 3 和 NumPy。','Green marks this step. Each stage is independent. Requires Python 3 and NumPy.'):t('绿色标出本章新增或改写的行。一维练习使用固定初值，独立于页面实验。','Green marks changes. This standalone 1D example uses fixed starting values.')),pre,make('code','','python '+filename));
         if(!first){
            const back=make('a','work-resume',t('查看上一版','Previous version')+'  ·  '+skill(rows.find(r=>r.id===current.id&&+r.num===+current.num-1))+' ↗');
            back.href='chapter-'+String(+current.num-1).padStart(2,'0')+'.html#python';
            body.append(back);
         }
      };
      actions.append(code);
      if(location.hash==='#python')code.click();
   }
   actions.append(log);
   chain.append(actions);
   q('.chapter-layout').before(chain);
   const check=make('section','work-check');
   check.id='checkpoint';
   const mark=q('.lab-compare');
   const mq=matchMedia('(max-width:900px)');
   function place(){
      if(mq.matches)q('.full-lesson').before(check);
      else mark.after(check);
   }
   mq.addEventListener('change',place);queueMicrotask(place);
   const jump=make('button','work-jump');
   jump.onclick=()=>{check.scrollIntoView({block:'center'});check.querySelector('button,a')?.focus({preventScroll:true})};
   mark.firstElementChild.append(jump);
   const header=make('strong'),prompt=make('p'),options=make('div','work-options'),msg=make('div','work-feedback');
   msg.setAttribute('role','status');
   check.append(header,prompt,options,msg);
   const order=Math.random()<0.5?[answer,other]:[other,answer];
   function storeResult(value){
      if(!save(key(current),value))transient.set(current,value);
      else transient.delete(current);
      refresh();
   }
   function capture(){storeResult({values:mark.currentReadings()})}
   function render(){
     options.replaceChildren();msg.replaceChildren();
     const done=entries.get(current);
     check.classList.toggle('passed',!!done);
     jump.textContent=done?t('查看成果 ✓','Review ✓'):t('本章验收 ↓','Check ↓');
     header.textContent=done?'✓  '+added:t('本章验收','Quick check');
     prompt.textContent=done?why:question;
     if(!done){
       for(const value of order){
         const b=make('button','',value);
         b.onclick=()=>{
            if(value===answer){capture();return}
            b.disabled=true;
            msg.textContent=t('再试一次。','Try again. ')+window.chemTips[current.id][+current.num];
         };
         options.append(b);
       }
       msg.textContent=t('答对后保存当前实验读数，可随时更新。','Passing saves your current readings.');
     }else{
       const proceed=make('a','',next?t('下一步','Next')+'  ·  '+skill(next)+' →':t('查看全部记录 →','Review all →'));
       if(next)proceed.href=url(next);
       else{proceed.href='#checkpoint';proceed.onclick=e=>{e.preventDefault();notebook()}}
       const update=make('button','',t('更新读数','Update'));
       update.onclick=capture;
       const undo=make('button','',t('重做','Retry'));
       undo.onclick=()=>storeResult(null);
       options.append(proceed,update,undo);
       msg.textContent=done.values.map(v=>v.name+' '+v.value).join('   ·   ');
     }
     if(transient.has(current))msg.prepend(t('存储不可用，仅本页有效。','Storage unavailable. '));
   }
   handlers.push(render);
 }
 refresh();
 window.addEventListener('pageshow',refresh);
 window.addEventListener('storage',e=>{if(e.key===null||e.key.startsWith('chem-check-v1-'))refresh()});
};
})();

