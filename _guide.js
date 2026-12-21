// One short observation per chapter. The full text remains in the lesson disclosure.
(() => {
const tips = {
 MD: [
 '点一次单步，看步数加一。再运行，观察温度怎样波动。',
 '无外力时，粒子沿直线匀速运动。改变步长，看每步走多远。',
 '两粒子受力等大反向。看它们靠近时，总动量是否仍接近零。',
 '把初始距离从 1.12 调到 1.13。看力的箭头怎样反向。',
 '用同一步长比较两种算法。留意误差是来回摆动，还是越积越大。',
 '看粒子跨过边界。盒内坐标会跳变，最近镜像的距离仍连续。',
 '动能升高时，势能如何变化？看紫色总能量曲线是否稳定。',
 '固定粒子数和体积，不与外界换热。缩小步长，再看总能量误差。',
 '每一步都把速度按比例缩放，温度会紧贴目标值。这种做法会抑制正常的温度涨落。',
 '逐渐加大截断半径。圆内有更多邻居时，实际计算的粒子对会增加。',
 '比较候选对和活动对。先多留一圈邻居，可以减少重新搜索的次数。',
 'MSD 表示位移平方的平均值。g(r) 的第一个主峰给出近邻的典型间距。',
 '拉长或压短化学键，观察回复力怎样把键长拉回平衡值。',
 '改变目标键角，观察三颗原子怎样重新排列。',
 '绕中间的键转动，比较不同构象的势能。低谷对应较稳定的角度。',
 '改变电荷符号，看静电力反向，再看短距离排斥是否还在。',
 '阻力减慢粒子，随机力给粒子加速。看温度如何围绕目标值波动。',
 '同样的平均温度也可能对应不同的波动。切换控温方式比较标准差。',
 '比较速度直方图和理论曲线。温度升高时，速度分布会变宽。',
 '缩小盒子，比较粒子运动和相互作用各自对压力的贡献。',
 '观察压力偏离目标时盒子如何伸缩。平均压力合适，波动也可能有偏差。',
 '原子挨得太近时排斥力很大。观察最大受力如何随迭代下降。',
 '约束键长时，还要消除沿键方向的相对速度。分别看两项误差。',
 '加大时间步长，寻找能量误差突然增大的区域。',
 '在截断点左右比较势能和力。把势能移到零，不保证力也连续。',
 '把粒子移出截断范围，比较直接截断和长程补偿的结果。',
 '切换中性和带电体系，观察背景修正。加密网格时再看误差。',
 '把相邻样本分成几组，用组间差异估计误差。分组太少时结果也不稳。',
 '延长积分窗口。如果曲线末端又开始漂移，短暂的平台可能只是巧合。',
 '一边看位移增长，一边算速度相关的积分。比较两种扩散系数估计。',
 '沿参数路径改变相互作用。曲线下的面积给出自由能差。',
 '观察相邻采样窗口是否重叠。没有重叠时，很难接出可靠的自由能曲线。',
 '一圈珠子代表同一个量子粒子。比较珠子的散布和质心的位置。',
 '把一圈珠子的运动拆成整体平移和内部振动，比较它们的温度。',
 '逐次增加珠子数，看估计值的变化是否已经小于统计误差。',
 '把坐标变换后再变回来。先检查重构误差，再看时间演化。',
 '区分真实粒子间的势能和同一粒子不同珠子间的弹簧能。',
 '切换质量矩阵，观察振动快慢和能量误差怎样变化。',
 '分别观察质心和内部振动的温度响应，看热浴作用在哪些模式上。',
 '分开看平衡阶段和采样阶段。均值稳定后，仍要检查误差范围。',
 '同一组数据换算单位再读回，比较换算前后的数值。',
 '平移、旋转或调换原子编号，检查描述符是否保持不变。',
 '比较两个局部环境。即使一对原子距离不变，周围原子也会影响能量。',
 '用热流波动和温度梯度分别估计热导率，比较两者的误差范围。',
 '对齐单位、初始条件和采样时刻，再比较两个程序的结果。',
 '改变每次试探的移动距离。接受率高时，样本也可能很相似。',
 '观察不同温度间的交换。除了接受率，还要看副本能否完成往返。',
 '每次访问低谷就增加一点偏置，观察粒子何时能跨过能垒。',
 '随着偏置累积，新加的高度逐渐变小。比较重建结果和参考曲线。',
 '按位置收集平均力，再积分得到自由能。先检查每一格是否采够。',
 '比较正向和反向做功的分布。重叠很少时，交点难以估准。',
 '抬高低能区域帮助越过能垒，再用权重恢复原分布。',
 '复制少见路径，合并常见路径。检查总权重是否始终不变。',
 '改变统计转移的时间间隔，看最慢过程的时间尺度是否稳定。',
 '用相同的计算成本比较方法，同时看偏差、误差范围和采样覆盖。'
 ],
 QM: [
 '运行波包，看概率密度如何移动。检查总概率是否保持为 1。',
 '比较位置和动量两幅图。波包越窄，动量分布通常越宽。',
 '缩短时间步长，比较波函数的总概率和能量误差。',
 '虚时传播会压低高能态成分。观察能量是否逐渐接近基态。',
 '波包遇到势垒会分成反射和透射两部分。改变势垒宽度再比较。',
 '每点一次单步，加入一对平面波。看基态能量怎样接近稳定值。',
 '改变氢原子的量子数，数一数径向分布在峰之间有几个零点。',
 '拉开两个原子核。成键曲线最低处给出这个模型预测的平衡键长。',
 '从猜测的电子分布出发反复更新。看相邻两轮的差距是否缩小。',
 '加入更多电子排布，观察基态能量还能降低多少。',
 '调节量子态参数，用测得的能量寻找较低的状态。',
 '只有一个电子时，它不该排斥自己。观察近似方法还剩多少误差。',
 '比较微扰修正前后的能量。能级相近时要特别留意分母。',
 '从密度构造有效势，再求出新密度。看这个循环何时稳定。',
 '用高斯函数表示原子轨道，观察轨道重叠怎样随距离变化。',
 '把氢分子拉开，比较不同方法在解离极限给出的能量。',
 '找到能量最低的位置，再看附近曲线的弯曲程度和振动频率。',
 '观察电子状态变化时，原子核所受的平均力如何改变。',
 '加一个弱电场，看偶极矩怎样变化。小场下的斜率给出极化率。',
 '两个原子核不同，电子云会偏向一端。观察键长改变时的偶极矩。',
 '逐级扩大基组，比较相邻两次的能量变化。',
 '拿走一个电子后，允许或禁止原子核移动，会得到不同的电离能。',
 '对齐基组、方法和单位，再比较教学模型与软件给出的结果。',
 '多加几个轨道，基组误差和方法误差都会减小吗？'
 ],
 AIMD: [
 '核在势阱里来回振动。把步长翻倍，比较能量误差的理论上限。',
 '用相同步长比较四种算法。看相空间轨道向外扩、向内缩还是接近闭合。',
 '调整核间距，找出势能最低点。此处曲线斜率为零。',
 '比较解析力与差分力。基函数跟着原子移动时，还要算上这部分变化。',
 '每推进一步都重新计算电子能量和受力。缩小步长后再看总能量。',
 '让体系和热浴交换能量。区分粒子能量和包含热浴的扩展能量。',
 '改变电子的虚拟质量，比较电子和原子核运动的快慢。',
 '把反应坐标固定在不同位置，观察平均约束力如何变化。',
 '改变摩擦强度，比较粒子越过能垒的频率。',
 '切换环境对量子区域的影响方式，比较电荷和能量的变化。',
 '用多个珠子表示原子核。增加珠子数，观察位置分布是否稳定。',
 '只给边界接上热浴，观察热量如何传到内部。',
 '转动跨边界的键，检查补上的原子是否跟着转，能量是否改变。',
 '加入有方向的轨道，比较弯曲一根键需要多大的力矩。',
 '把物理量和单位逐一对应到软件输入，再检查输出。',
 '观察振动如何传播到邻近原子，以及何时从周期边界返回。',
 '比较质心振动和珠子内部振动，观察温度对热容的影响。',
 '比较不同时间演化方法的关联曲线，分清它们各自在测什么。',
 '拉长观测时间，看谱峰能否分开。再改变采样间隔比较频率范围。',
 '从虚时间数据重建频谱，比较不同先验给出的峰宽。',
 '比较不同判据对同一条频谱的评价。拟合好不一定能分开两个峰。',
 '分别观察同一组内的波动和各组均值之间的差异。',
 '要求谱非负后，比较最优解的位置和允许解的范围。',
 '把联合概率拆成一串条件概率。留意哪一步让结果明显变小。',
 '用递推计算行列式，观察零点与不稳定方向的关系。',
 '逐步细分积分区域，比较上下界缩小的速度。',
 '只保留主要方向，再用低维参考值检查近似误差。',
 '同一个积分，用抽样、上下界和求积三种方式比较精度与耗时。'
 ],
 TN:['增加格点数，比较完整波函数和张量网络要存多少个数。','观察纠缠随系统大小的变化，估计需要保留多少个状态。','丢掉较小的奇异值，比较节省的存储和产生的误差。','突然改变相互作用，观察纠缠如何在链上传播。','分别减小虚时间步长和增大键维，区分两种误差。'],
 ML:['比较训练点和点之间的曲线。穿过所有点也可能在边缘偏离真实值。','逐渐缩小差分步长。先看误差下降，再看舍入误差何时占主导。','能量拟合得接近，斜率也接近吗？比较两条力曲线。','对比训练范围内外的误差，检查模型对新数据的预测。','反复推进同一个初始区域，看相空间面积是否保持不变。','比较训练和留出损失。两者都有抽样波动，低于熵线也可能正常。'],
 CFD:['观察旋涡怎样衰减，再看速度场的散度是否接近零。','比较不同离散方法在陡峭波前附近的振荡。','看能量和涡量平方分别向哪些空间尺度转移。','两层流体速度不同，交界面上的小扰动会怎样发展？','观察粒子分布怎样通过迁移和碰撞形成宏观流动。','把数值曲线与解析解叠放，寻找误差最大的区域。'],
 MC:['比较直方图和相邻随机数的散点图。分布均匀也可能有规律。','比较两个状态之间的正向和反向概率流。','把采样均值与枚举全部状态得到的答案比较。','改变系统大小，观察相变附近的峰值和位置。','成片翻转自旋，看看相邻样本之间的相关性怎样变化。','估计每个能量对应的状态数，再计算不同温度下的平均值。','用不同初态开始采样，检查两条轨迹能否访问相同的区域。','比较三种采样结果。即使去过所有区域，各处停留的比例也可能有偏差。','重复观察越过能垒的过程。比较等待时间的分布和平均值。']
};
window.chemTips=tips;
})();

// Static teaching diagrams. Only the neighbouring experiment shows measurements.
window.chemDiagram = function(key) {
 const mint='#58e4d0', blue='#83aaff', amber='#ffb167', purple='#bc99ff',dim='#49617c';
 const line=(points,color=dim,dash='')=>'<polyline fill="none" stroke="'+color+'" stroke-linecap="round" stroke-linejoin="round" stroke-width="2" stroke-dasharray="'+dash+'" points="'+points+'"/>';
 const dot=(x,y,r=7,col=mint)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+col+'"/>';
 const txt=(x,y,s,col='#c5d7eb')=>'<text x="'+x+'" y="'+y+'" font-size="14" text-anchor="middle" fill="'+col+'">'+s+'</text>';
 const arrow=(x,y,d,col)=>line(x+','+y+' '+(x+d)+','+y,col)+line((x+d-Math.sign(d)*7)+','+(y-5)+' '+(x+d)+','+y+' '+(x+d-Math.sign(d)*7)+','+(y+5),col);
 const many=(n,fn)=>Array.from({length:n},(_,i)=>fn(i)).join('');
 const graph=(fn,col,start=30,end=330)=>line(Array.from({length:151},(_,i)=>[start+(end-start)*i/150,fn(i/150)]).join(' '),col);
 const flow=labels=>labels.map((s,i)=>txt(65+115*i,50,s,[mint,amber,blue][i])+(i<2?arrow(107+i*115,46,30,dim):'')).join('');
 const axes=line('27,16 27,105 335,105');
 const f={
 MD02:()=>line('80,60 280,60',dim,'4 5')+dot(80,60,18)+dot(280,60,18,blue)+arrow(103,60,57,amber)+arrow(257,60,-57,amber)+txt(180,30,'等大 · 反向')+txt(180,111,'F₁ + F₂ = 0'),
 MD04:()=>flow(['半步变速','更新位置','半步变速'])+txt(180,88,'在新位置重算力，再完成后半步'),
 MD05:()=>line('72,22 288,22 288,99 72,99 72,22')+line('94,63 266,63',amber,'4 5')+line('50,63 94,63',mint)+dot(50,63,7,blue)+dot(94,63)+dot(266,63,7,blue)+txt(50,47,'B′')+txt(94,47,'A')+txt(266,47,'B')+txt(180,119,'A 离镜像 B′ 更近'),
 MD06:()=>many(5,i=>{const x=41+i*62,y=[43,60,82,60,43][i];return '<rect x="'+x+'" y="30" width="30" height="'+(y-30)+'" fill="'+amber+'"/><rect x="'+x+'" y="'+y+'" width="30" height="'+(98-y)+'" fill="'+mint+'"/>'})+txt(180,19,'总高度 = 总能量')+txt(114,121,'动能 K',mint)+txt(242,121,'势能 U',amber),
 MD08:()=>flow(['测量温度','计算比例','缩放速度'])+txt(180,98,'速度乘以 √(目标温度 / 当前温度)'),
 MD10:()=>'<circle cx="148" cy="65" r="58" stroke="'+blue+'" fill="#182e4c"/><circle cx="148" cy="65" r="36" stroke="'+mint+'" fill="#174045"/>'+dot(148,65,6,'white')+dot(132,45)+dot(166,77)+dot(188,39,6,blue)+dot(99,74,6,blue)+dot(71,33,5,dim)+txt(268,55,'内圈 · 计算力',mint)+txt(268,86,'外圈 · 预留邻居',blue),
 MD25:()=>txt(53,50,'短程部分',mint)+txt(106,50,'+')+txt(160,50,'长程部分',blue)+txt(217,50,'=')+txt(286,50,'完整相互作用',amber)+txt(180,92,'仅保留近邻，会漏掉远处电荷的贡献'),
 MD26:()=>many(10,i=>line((48+i*10)+',20 '+(48+i*10)+',110')+line('48,'+(20+i*10)+' 138,'+(20+i*10)))+dot(68,50,9)+dot(108,80,9,amber)+txt(68,55,'+','#07101f')+txt(108,85,'−','#07101f')+txt(245,49,'先核对总电荷',mint)+txt(245,84,'再改变网格间距'),
 MD27:()=>many(4,i=>many(5,j=>dot(36+i*78+j*12,36+4*Math.sin(j+i),4,[blue,mint,purple,amber][i]))+line((36+i*78)+',59 '+(84+i*78)+',59')+dot(60+i*78,83,7,[blue,mint,purple,amber][i]))+txt(180,118,'每组先求均值，再比较各组差异'),
 MD28:()=>axes+graph(t=>98-59*(1-Math.exp(-6*t))+t*t*5*Math.sin(45*t),mint)+txt(215,24,'积分趋于平缓')+txt(247,121,'积分时间 →'),
 AIMD03:()=>graph(t=>91-63*(2*t-1)**2,mint)+line('66,60.36 156,95.14',amber)+dot(111,77.67,5,amber)+txt(238,49,'力 = −斜率',amber)+txt(180,119,'势能最低处，力为零')
 };
 if(!f[key])return '';
 return '<figure class="principle"><svg viewBox="0 0 360 132" aria-hidden="true">'+f[key]()+'</svg><figcaption>原理示意</figcaption></figure>';
};

// Each shortcut sets one real input. The engine handles initialization and measurements.
const trials={
 MD00:['temperature','目标温度',[.35,.7,1.4],'温度设得高，初始速度会变吗？'],
 MD01:['dt','时间步长',[.005,.01,.02],'同样走 10 步，步长翻倍，位移也会翻倍吗？'],
 MD02:['dt','时间步长',[.005,.01,.02],'两个粒子互相拉近，总动量会变吗？'],
 MD03:['temperature','初始距离 r / σ',[1,1.12,1.13,1.5],'两粒子相距多远时，排斥会变成吸引？'],
 MD04:['dt','时间步长',[.005,.01,.02],'步长减半，能量误差会怎样变？'],
 MD05:['temperature','初始速度',[.6,1.2,2.4],'粒子穿过右边界时，哪条距离曲线会跳变？'],
 MD06:['temperature','初始温度',[.35,.7,1.4],'动能和势能都在变，它们的和呢？'],
 MD07:['dt','时间步长',[.002,.005,.01],'不交换热量时，总能量还有多大误差？'],
 MD08:['temperature','目标温度',[.35,.7,1.4],'每一步都调整速度，温度还能自由波动吗？'],
 MD09:['cutoff','截断半径',[2.5,3.5,4.2],'半径加大，多少粒子对会进入计算范围？'],
 MD10:['cutoff','截断半径',[2.5,3.5,4.2],'邻居表中的粒子对都需要算力吗？'],
 MD11:['temperature','初始温度',[.35,.7,1.4],'同样走 10 步，初始温度越高，均方位移越大吗？'],
 MD25:['dt','粒子距离 r',[2.9,3.1,4],'截断半径取 3 时，越过它的电荷还会相互作用吗？'],
 MD26:['dt','网格分辨率 M',[8,16,32],'网格加密一倍，静电能误差能减小多少？'],
 MD27:['dt','每组样本数',[4,16,64],'相邻样本有关联，误差条会被低估多少？'],
 MD28:['dt','最大延迟',[24,48,96],'延长积分时间后，平台还能保持吗？'],
 QM00:['dt','时间步长',[.01,.02,.04],'波包来回运动，总概率会变吗？'],
 QM01:['sigma','波包宽度 σ',[.5,1,2],'位置分布越窄，动量分布会怎样变？'],
 QM05:['lambda','余弦势振幅 λ',[0,4,8],'势场更强时，需要多少个平面波？'],
 QM07:['R','核间距 R / a₀',[1,2.5,5],'两个原子核相距多远时，成键态能量最低？'],
 AIMD00:['dt','时间步长 / a.u.',[6,12,24],'步长翻倍，能量误差上限会变成几倍？'],
 AIMD03:['R','核间距 R / a₀',[1.6,2.4,4],'基函数跟着原子移动，算力时会差多少？'],
 TN00:['L','格点数 L',[6,8,12],'多加两个格点，完整波函数需要多大空间？'],
 ML00:['which','拟合方法',[0,1,2],'穿过所有训练点，点与点之间也准吗？',['插值','岭回归','神经网络']],
 MC00:['dist','抽样分布',[0,1],'换一种分布，随机数的直方图会怎样变？',['均匀分布','标准正态']],
 CFD00:['init','初始流场',[0,1],'从一组规则的旋涡出发，流场怎样变化？',['Taylor–Green','多模流场']]
};
// Short teaching excerpts. The running engine and its numerical guards remain in MD/chapter.js.
const mdExamples={
 6:`// 二维模型中，每个粒子的质量取 1
let K = 0;
for (const p of particles) {
  K += (p.vx ** 2 + p.vy ** 2) / 2;
}
const E = K + potential;`,
 7:`// initialEnergy 是第 0 步的总能量
const change = measure().total - initialEnergy;
const error = change /
  Math.max(Math.abs(initialEnergy), 1e-12);`,
 8:`// 每步按同一比例调整所有速度
const T = measure().temperature;
const scale = T ? Math.sqrt(target / T) : 1;
for (const p of particles) {
  p.vx *= scale;
  p.vy *= scale;
}`,
 9:`// 在粒子对循环中，用最近镜像的位移
const dx = minImage(b.x - a.x);
const dy = minImage(b.y - a.y);
const r2 = dx * dx + dy * dy;
if (r2 >= cutoff ** 2 || r2 < 1e-4) continue;`,
 10:`// 重建时多留一圈候选粒子对
const radius = cutoff + neighborSkin;
if (dx * dx + dy * dy < radius ** 2) {
  neighborList.push([i, j]);
}
// 单粒子位移超过缓冲层的一半就重建`,
 11:`// 用展开坐标，避免把越过边界算成长距离跳跃
const msd = particles.reduce((sum, p, i) => {
  const dx = p.unwrappedX - initialUnwrapped[i].x;
  const dy = p.unwrappedY - initialUnwrapped[i].y;
  return sum + dx * dx + dy * dy;
}, 0) / particles.length;`
};
const buildSteps=[
 ['初始化粒子','设定位置和速度，单步推进后读取温度。'],
 ['更新位置','无外力时，x 每步增加 vₓ × Δt。'],
 ['累加作用力','一对粒子只算一次力。给 A 加 F，给 B 加 −F。'],
 ['由距离求力','平衡距离约为 1.12246σ。试试两侧的 1.12 和 1.13。'],
 ['更新速度','用旧位置的力更新半步速度。移动粒子后，重算力，完成后半步。'],
 ['处理盒子边界','计算受力前，先选离当前粒子最近的周期镜像。'],
 ['检查守恒量','把所有粒子的动能和势能相加，检查总能量有没有持续漂移。']
];
function setupTrial(panel,key,t,refreshReading){
 const trial=trials[key];
 if(!trial)return;
 const [id,label,values,question,names]=trial;
 const control=document.getElementById(id);
 if(!control||control.type!=='range')return;
 const count=({MD00:1,MD01:10,MD02:10,MD04:10,MD06:10,MD07:10,MD08:10,MD11:10,QM00:5,MC00:1})[key]||0;
 const field=document.createElement('fieldset');
 field.className='trials';
 const legend=document.createElement('legend');
 legend.textContent=label+(count?t(' · 从头跑 '+count+' 步',' · restart and run '+count+' steps'):t(' · 选择后重置',' · resets simulation'));
 field.append(legend);
 const sync=()=>{
   for(const button of field.querySelectorAll('button'))button.setAttribute('aria-pressed',+control.value===+button.value);
 };
 values.forEach((value,i)=>{
   const button=document.createElement('button');button.type='button';button.value=value;
   button.textContent=names?.[i]??(key==='MD03'?value.toFixed(2):value);
   button.onclick=()=>{
     control.value=value;
     control.dispatchEvent(new Event('input',{bubbles:true}));
     document.getElementById('resetBtn').click();
     for(let j=0;j<count;j++)document.getElementById('stepBtn').click();
     sync();refreshReading();
   };
   field.append(button);
 });
 panel.querySelector('p').textContent=question;
 panel.append(field);
 control.addEventListener('input',sync);sync();
 const step=key.startsWith('MD')&&buildSteps[+key.slice(2)];
 const note=document.createElement('div');note.className='method-note';
 if(step){
   const fn=document.createElement('b');fn.textContent=step[0];note.append(fn,step[1]);
 }else note.textContent=window.chemTips[key.slice(0,-2)][+key.slice(-2)];
 panel.append(note);
 if(key==='MD03'){
   const region=document.getElementById('speedMetric'),r=document.getElementById('stepMetric');
   const guide=document.createElement('div');guide.className='lj-live';
   const refresh=()=>{
     guide.textContent='r = '+r.textContent+' σ     '+region.textContent;
   };
   new MutationObserver(refresh).observe(document.querySelector('#metrics'),{subtree:true,childList:true,characterData:true});
   panel.append(guide);refresh();
 }
}

window.installGuide = function(row,english){
 const q=s=>document.querySelector(s), lesson=q('.chapter-layout .lesson'),lab=q('.chapter-layout .lab');
 if(!lesson||!lab)return;
 const t=(zh,en)=>english?en:zh;
 const key=row.id+row.num;
 const tip=window.chemTips[row.id][+row.num];
 const panel=document.createElement('section');
 panel.className='learn-first';
 panel.innerHTML='<p></p>'+window.chemDiagram(key);
 panel.querySelector('p').textContent=tip;
 setupTrial(panel,key,t,()=>refresh());
 window.chemExplore?.attach(panel,key);
 if(row.id==='MD'&&+row.num<=11){
    lab.classList.add('particle-lab');
    window.dispatchEvent(new Event('resize'));
 }
 const demo=q('#demoTitle');
 if(demo)demo.hidden=true;
 const caption=q('#labCaption');
 if(key==='MD03'&&caption)caption.textContent='橙点标出当前势能。箭头表示力的方向，大小以读数为准。';
 if(key==='MD04'&&caption)caption.textContent='细看相对能量误差。橙色箭头只表示受力方向。';
 if(key==='MD05'&&caption)caption.textContent='橙色虚线表示直接距离，青色实线表示最近镜像距离。';
 if(key==='MD08'&&caption)caption.textContent='紫线表示当前温度，橙线表示目标值。严格缩放速度不能正确采样正则系综。';
 if(key==='MD10'&&caption)caption.textContent='青线连接候选粒子对，橙线标出截断半径内的粒子对。';
 if(key==='MD11'&&caption)caption.textContent='青线表示均方位移，紫线表示径向分布函数。';
 if(caption && caption.textContent.length>75){
   const details=document.createElement('details');
   details.className='chart-help';
   const label=document.createElement('summary');label.textContent=t('图例与读数说明','Chart notes');
   details.append(label);caption.before(details);details.append(caption);
 }
 const extra=document.createElement('details');
 extra.className='chem-extra full-lesson';
 const summary=document.createElement('summary');
 summary.textContent=t('完整讲义与推导','Full lesson and derivations');
 extra.append(summary);
 const intro=q('#chapterIntro');
 if(intro)extra.append(intro);
 const code=row.id==='MD'&&+row.num<=11?lesson.querySelector('details.source'):null;
 if(code){
   code.remove();
   code.classList.add('chem-extra','example-code');
   code.querySelector('summary').textContent=t('本章代码示例','Code example');
   if(mdExamples[+row.num])code.querySelector('pre').textContent=mdExamples[+row.num];
 }
 extra.append(...lesson.childNodes);
 lesson.append(panel,extra);
 const mark=document.createElement('section');
 mark.className='lab-compare';
 mark.innerHTML='<div><button type="button" class="take-reading"></button><button type="button" class="clear-reading" hidden>'+t('清除','Clear')+'</button></div><div class="reading" hidden></div>';
 panel.after(mark);
 const [record,clear]=mark.querySelectorAll('button'),box=mark.lastElementChild;
 const label=t('记录当前读数','Record values');
 record.textContent=label;
 const metrics=q('.lab .metrics');
 if(!metrics){mark.remove();return}
 let earlier=null;
 const collect=()=>{
   const trial=trials[key],settings=[];
   if(trial){
     const [id,name,values,,names]=trial;
     const input=document.getElementById(id);
     if(input)settings.push({name,value:names?.[values.indexOf(+input.value)]??input.value});
   }
   for(const slider of lab.querySelectorAll('.control input[type="range"]')){
    if(slider.id===trial?.[0]||!slider.getClientRects().length)continue;
    const ctrl=slider.closest('.control');
    const label=ctrl.querySelector('label')?.cloneNode(true);
    label?.querySelector('output')?.remove();
    const name=label?.textContent.trim()||slider.id;
    settings.push({name,value:ctrl.querySelector('output')?.textContent.trim()||slider.value,parameter:true});
  }
  return settings.concat([...metrics.querySelectorAll('.metric')].map(el=>({
  name:el.querySelector('span')?.textContent||'',value:el.querySelector('strong')?.textContent||el.textContent
 })));
 };
 mark.currentReadings=collect;
 // Capture each plotted panel once. The paired canvas follows the same
 // source without changing the integrator or copying any DOM controls.
 const photos=document.createElement('div');photos.className='record-plots';
 const values=document.createElement('div');
 box.append(photos,values);
 let frames=[];
 function capture(canvas){
   const img=document.createElement('canvas');
   img.width=Math.min(750,canvas.width);
   img.height=Math.round(canvas.height*img.width/canvas.width);
   img.getContext('2d').drawImage(canvas,0,0,img.width,img.height);
   return img;
 }
 function pairFrames(){
   frames=[];photos.replaceChildren();
   for(const c of lab.querySelectorAll('canvas')){
     if(!c.width||!c.height||!c.offsetWidth)continue;
     const before=capture(c),now=capture(c);
     const row=document.createElement('div');
     [before,now].forEach((image,i)=>{
       const fig=document.createElement('figure');
       const desc=document.createElement('figcaption');
       desc.textContent=i?t('当前','Live'):t('记录时','Saved');
       image.setAttribute('aria-label',desc.textContent+' · '+(c.getAttribute('aria-label')||''));
       fig.append(desc,image);row.append(fig);
     });
     photos.append(row);frames.push([c,now]);
   }
 }
 const refresh=()=>{
  if(!earlier||box.hidden)return;
  const now=collect();
  const table=document.createElement('table');
  const head=table.createTHead().insertRow();
  [t('指标','Metric'),t('记录值','Recorded'),t('当前值','Live')].forEach(txt=>{
   const th=document.createElement('th');th.textContent=txt;head.append(th);
  });
  const tbody=table.createTBody();
  earlier.forEach(({name,value},i)=>{
   const v=now[i];
   if(earlier[i].parameter&&name===v?.name&&value===v.value)return;
   const tr=tbody.insertRow();
   tr.insertCell().textContent=name;
   tr.insertCell().textContent=value;
   const live=tr.insertCell();
   live.textContent=v?(v.name===name?'':v.name+' ')+v.value:'—';
   if(value!==v?.value)live.className='changed';
  });
  values.replaceChildren(table);
  for(const [source,img] of frames){
    if(!source.width||!source.height)continue;
    const ctx=img.getContext('2d');
    ctx.clearRect(0,0,img.width,img.height);
    ctx.drawImage(source,0,0,img.width,img.height);
  }
 };
 lab.addEventListener('input',()=>{if(earlier)requestAnimationFrame(refresh)});
 let timer;
 const observer=new MutationObserver(()=>{
   if(!timer)timer=setTimeout(()=>{timer=null;refresh()},200);
 });
 record.onclick=()=>{
   pairFrames();earlier=collect();box.hidden=clear.hidden=false;
   record.textContent=t('重新记录','Record again');
   refresh();observer.observe(metrics,{childList:true,subtree:true,characterData:true});
 };
 clear.onclick=()=>{
   observer.disconnect();earlier=null;box.hidden=clear.hidden=true;frames=[];photos.replaceChildren();values.replaceChildren();record.textContent=label;
 };
 for(const control of lab.querySelectorAll('.control')){
    const first=control.querySelector('input'),labText=control.querySelector('label');
    if(first?.id && labText&&!labText.htmlFor)labText.htmlFor=first.id;
 }
 const jump=document.createElement('button');jump.className='jump-lab';
 jump.textContent=t('看实验 ↓','Experiment ↓');
 jump.onclick=()=>lab.scrollIntoView();record.after(jump);
 const back=document.createElement('button');back.className='jump-lab';
 back.textContent=t('回到实验设置 ↑','Back to guide ↑');
 back.onclick=()=>panel.scrollIntoView();lab.append(back);
 // Keep the same live controls, simulation state and canvas in the focus view.
 const zoom=document.createElement('button');zoom.className='zoom-lab';
 const expand=t('放大实验','Focus view');
 zoom.textContent=expand;
 const dialog=document.createElement('dialog');dialog.className='focus-lab';
 const pan=document.createElement('div');
 pan.className='pan-hint';pan.textContent=t('左右滑动查看完整图表 ↔','Swipe sideways to see the full chart ↔');
 dialog.append(pan);
 dialog.setAttribute('aria-label',q('#chapterTitle')?.textContent||expand);
 const slot=document.createComment('experiment');
 lab.before(slot);lab.after(dialog);
 function resize(){window.dispatchEvent(new Event('resize'))}
 zoom.onclick=()=>{
   if(dialog.open){dialog.close();return}
   dialog.append(lab);
   zoom.textContent=t('退出放大','Exit');
   dialog.showModal();dialog.scrollTop=dialog.scrollLeft=0;
   resize();
   zoom.focus({preventScroll:true});
 };
 dialog.onclose=()=>{
   slot.after(lab);zoom.textContent=expand;
   resize();zoom.focus({preventScroll:true});
 };
 const tools=lab.querySelector('.toolbar');
 if(tools)tools.append(zoom);
 if(tools)window.chemGraphics?.install(lab,key,t);
 const state=q('#status');
 if(state)state.setAttribute('aria-live','off');
 // Put the real experiment immediately after the short guide on phones.
 const mq=window.matchMedia('(max-width:900px)');
 const arrange=()=>{
    const next=q('.next-topic');
    if(mq.matches){(dialog.open?dialog:lab).after(extra);extra.classList.add('below-lab','lesson')}
    else{lesson.append(extra);extra.classList.remove('below-lab','lesson')}
    if(code)extra.before(code);
    if(next){if(mq.matches)extra.after(next);else lesson.append(next)}
 };
 mq.addEventListener('change',arrange);queueMicrotask(arrange);
 const revealTarget=()=>{
    const target=document.getElementById(location.hash.slice(1));
    if(!target||!extra.contains(target))return;
    for(let p=target;p;p=p.parentElement)if(p.tagName==='DETAILS')p.open=true;
    target.scrollIntoView();
 };
 window.addEventListener('hashchange',revealTarget);revealTarget();
};
