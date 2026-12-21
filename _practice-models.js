// One adjustable variable per lesson. All displayed values and answer checks
// use the same calculation. Sample curves are independent of saved UI state.
(() => {
const flash=(T,P=1,z=50)=>window.chemIndustry.calc.flash.run(T,P,z);
const K=window.chemIndustry.equilibriumRatios;
const sources={
 grid:['NASA · 网格收敛','https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html'],
 ess:['Stan · 有效样本量','https://mc-stan.org/docs/2_31/reference-manual/effective-sample-size.html'],
 boltz:['LibreTexts · 统计力学','https://chem.libretexts.org/Bookshelves/Physical_and_Theoretical_Chemistry_Textbook_Maps/Advanced_Theoretical_Chemistry_%28Simons%29/07%3A_Statistical_Mechanics/7.01%3A_Collections_of_Molecules_at_or_Near_Equilibrium'],
 reactor:['密歇根大学 · 理想反应器','https://public.websites.umich.edu/~essen/html/byconcept/chapter13.pdf#page=41'],
 fenske:['Perry · 精馏','https://schneider.cheme.cmu.edu/Files/Perry%27s%20Chemical%20Engineers%27%20Handbook%207th%20Edition/13.%20Distillation.pdf#page=32'],
 coords:['ORCA · 电荷与多重度','https://www.faccts.de/docs/orca/6.1/manual/contents/essentialelements/coordinates.html'],
 orca:['ORCA 教程','https://www.faccts.de/docs/orca/6.0/tutorials/'],
 irc:['ORCA · IRC','https://www.faccts.de/docs/orca/6.1/tutorials/react/irc.html'],
 md:['GROMACS 手册','https://manual.gromacs.org/documentation/2024.0/manual-2024.pdf'],
 msd:['GROMACS · MSD','https://manual.gromacs.org/current/onlinehelp/gmx-msd.html'],
 re:['NASA · 相似参数','https://www1.grc.nasa.gov/beginners-guide-to-aeronautics/similarity-parameters/'],
 pe:['COMSOL · 对流扩散方程','https://www.comsol.com/multiphysics/convection-diffusion-equation'],
 balance:['LearnChemE · 物料衡算','https://learncheme.com/quiz-yourself/interactive-self-study-modules/material-balances/material-balances-screencast/'],
 energy:['LearnChemE · 稳流能量衡算','https://learncheme.com/quiz-yourself/interactive-self-study-modules/first-law-open-systems/first-law-open-systems-summary/'],
 separator:['CMU · 闪蒸','https://kitchingroup.cheme.cmu.edu/differentiable-flowsheets/about-flowsheets/00g_single_unit_separators.html'],
 nist:['NIST · 正戊烷','https://webbook.nist.gov/cgi/cbook.cgi?ID=C109660&Mask=4#Thermo-Phase'],
 hexane:['NIST · 正己烷','https://webbook.nist.gov/cgi/cbook.cgi?ID=C110543&Mask=4#Thermo-Phase'],
 tower:['DWSIM · 单元操作','https://dwsim.org/help/main/23-unit-operations.html'],
 recycle:['DWSIM · 循环流程','https://dwsim.org/tutorials/en/intermediate/04-recycle-loops.html'],
 heat:['Ansys Fluent · 传热','https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/flu_ug_sec_hxfer.html']
};
const units={};
function lesson(id,lead,law,how,control,labels,fn,challenge,pass,hint,result,refs,kind='curve'){
 units[id]={lead,law,how,control,labels,fn,challenge,pass,hint,result,refs,kind};
}
lesson('PRE00','水分子有 10 个核电荷。移走一个电子，输入文件里的两个整数怎么写？','电子数 N = 10 − q　　多重度 M = 2S + 1','只比较基态 H₂O 和 H₂O⁺。中性水的电子成对，阳离子有一个未成对电子。一般体系还要比较可能的自旋态。',
 ['总电荷 q','',0,1,1,0],['电子数','多重度'],q=>[10-q,1+q],
 '把中性水改成 9 电子的水阳离子。',q=>q===1,'正电荷表示失去电子。','H₂O⁺ 是双重态。ORCA 坐标段开头可写 * xyz 1 2。',['coords'],'bars');
lesson('PRE01','基组变大和方法改变，哪一个造成了这次能量差？','ΔE = E(本级) − E(上一级)','同一几何，分别使用两种方法。纵轴是教学数据中的相邻基组能量变化绝对值，单位 mEh。横轴 3、4、5 分别代表从双到三、三到四、四到五重 ζ。',
 ['新基组的 ζ 级数','',3,5,1,3],['HF · mEh','MP2 · mEh'],n=>[[7,1.2,.2][n-3],[16,4,.8][n-3]],
 '找到两个方法的相邻变化都小于 1 mEh 的级数。',(n,[a,b])=>Math.max(a,b)<1,'先固定方法，在同一条线上比较相邻两级。','这只说明两个序列的末次变化都小。方法误差仍需用独立参考值评估。',['orca'],'bars');
lesson('PRE02','优化结束时梯度很小，结构就一定稳定吗？','V(q) = (q² − 1)²　　V″(q) = 12q² − 4','用一维双阱表示一条反应坐标。驻点还要看曲率。实际计算要检查全部振动模式，一阶鞍点有且仅有一个负曲率振动方向。',
 ['反应坐标 q','',-1.5,1.5,.1,-1],['势能','曲率'],q=>[(q*q-1)**2,12*q*q-4],
 '找到中间的驻点，使斜率为零、曲率为负。',q=>q===0,'观察两个低谷之间的峰顶。','沿负曲率方向两侧下坡。实际任务中还应核对虚频振型和 IRC 两端连接的结构。',['irc'],'first');
lesson('PRE03','坐标文件和拓扑都写了 216 个三点水分子。盒子够大吗？','ρ = 216 × 18.015 / (Nₐ L³)','立方盒边长以 nm 输入，体积换算成 cm³ 后计算密度。模型共有 648 个原子位点。提交前还要逐项核对原子顺序、力场与水模型。',
 ['立方盒边长','nm',1.5,2.6,.01,2.3],['密度 · g/cm³'],L=>[216*18.015/(602.214076*L**3)],
 '调节盒长，让初始密度落在 0.99–1.01 g/cm³。',(L,[d])=>Math.abs(d-1)<=.01,'粒子数固定。缩小盒子，密度按 L 的三次方反比变化。','这只是初始密度检查。接下来还需要消除重叠并平衡体系。',['md']);
lesson('PRE04','温度稳定后，体积仍在改变。这些帧可以直接统计吗？','ρ(t) = 1 − 0.2 exp(−t / 40)','示意曲线只模拟 NPT 密度松弛趋势。先最小化，再按任务安排 NVT 稳温、NPT 稳压，最后开始生产采样。实际平衡还要检查多段均值和涨落。',
 ['平衡时间','ps',0,240,5,20],['密度 · g/cm³'],t=>[1-.2*Math.exp(-t/40)],
 '让示意密度与平台值 1 的差小于 0.01 g/cm³。',(t,[d])=>1-d<.01,'拖到曲线接近平台的位置。','本例约在 120 ps 达到阈值。不能把这个时间当成其他体系的通用设置。',['md']);
lesson('PRE05','粒子从 9.8 nm 出发，每隔一帧前进 0.1 nm。跨过边界后，位移为何突然变负？','连续位移 = 各相邻帧的最近镜像位移之和','盒长为 10 nm。若相邻帧真实位移小于半盒长，可以逐帧恢复连续轨迹。直接减去起点会把周期跳跃计入位移。',
 ['帧号','',0,10,1,0],['直接相减 · nm','展开后 · nm'],n=>[((98+n)%100-98)/10,n/10],
 '找到跨边界后连续位移为 0.5 nm 的那一帧。',n=>n===5,'每帧前进 0.1 nm。','直接相减得到 −9.5 nm，连续轨迹却只前进了 0.5 nm。计算扩散前要处理跨盒跳跃。',['md','msd']);
lesson('PRE06','高能态比低能态高 5 kJ/mol。升温以后，两个状态出现的频率会怎样变化？','p高 = 1 / [1 + exp(ΔE / RT)]','只考虑两个等简并度能级，R 取 0.008314 kJ/(mol·K)。先把每摩尔能量换到与 RT 相同的单位，再算归一化权重。',
 ['温度','K',100,1200,10,300],['高能态 · %','低能态 · %'],t=>{const p=100/(1+Math.exp(5/(.008314*t)));return [p,100-p]},
 '使高能态的占比达到 30% 以上。',(t,[p])=>p>=30,'增大 RT 会减小高低两态之间的权重差。','温度继续升高，两种等简并状态的占比会逐渐接近各一半。',['boltz']);
lesson('PRE07','一万帧轨迹里，有多少独立信息？','N有效 ≈ N (1 − ρ) / (1 + ρ)','示意样本服从平稳一阶自回归模型，滞后 k 的相关系数为 ρᵏ。长序列下，根据相关和估算均值误差。一般轨迹需要估计完整的自相关函数。',
 ['相邻相关系数 ρ','',0,.98,.01,.1],['有效样本数'],r=>[10000*(1-r)/(1+r)],
 '让 10 000 帧的有效样本量降到 600 以下。',(r,[n])=>n<600,'相关性越强，重复信息越多。','高频存帧不等于增加独立样本。可以延长模拟并用分块平均检查误差。',['ess']);
lesson('PRE08','长时间段的 MSD 斜率为 0.012 nm²/ps，扩散系数是多少？','D = 斜率 / (2d)','这里使用三维各向同性扩散，d = 3。1 nm²/ps = 10⁻⁶ m²/s。应在正常扩散的线性区间拟合，排除短时弹道运动。',
 ['MSD 斜率','nm²/ps',.003,.024,.001,.006],['自扩散系数 · 10⁻⁹ m²/s'],s=>[s*1000/6],
 '把斜率设为题目中的 0.012 nm²/ps。',s=>Math.abs(s-.012)<1e-7,'横轴是斜率，纵轴是换算后的 D。','得到 2 × 10⁻⁹ m²/s。自扩散不能直接当作任意混合物的互扩散系数。',['msd']);
lesson('PRE09','直径 1 cm 的管道中，速度翻倍会怎样改变惯性与黏性的相对大小？','Re = ρuL / μ','取密度 1000 kg/m³、动力黏度 0.001 Pa·s，特征长度取管内径。雷诺数是惯性和黏性作用的比值尺度。',
 ['平均流速','m/s',.02,.6,.01,.1],['雷诺数'],u=>[10000*u],
 '保持管径和黏度不变，让 Re 达到 3000。',(u,[r])=>Math.abs(r-3000)<.01,'Re 与流速成正比。','流速为 0.30 m/s。相同的 Re 在不同几何中未必对应相同的转捩条件。',['re']);
lesson('PRE10','一条微通道长 100 μm。分子扩散和流体输送，谁更快？','Pe = uL / D = t扩散 / t对流','给定教学用互扩散系数 2 × 10⁻⁹ m²/s。用 L²/D 和 L/u 比较同一长度上的两个时间尺度。',
 ['流速','μm/s',2,100,2,60],['佩克莱数'],v=>[v/20],
 '找出对流和扩散时间尺度相同的速度。',(v,[pe])=>pe===1,'Pe 等于 1 时，两种时间尺度相同。','速度为 20 μm/s。Pe 增大，说明对流在该长度尺度上更快。',['pe']);
lesson('PRE11','网格加密一倍，误差会降低多少？','e(h) = C h²','用二阶收敛区的示例验证流程。起点有 10 个单元，误差为 16%。实际计算要对同一个输出量用多套网格估计观测阶。',
 ['一维单元数','',10,100,10,10],['相对误差 · %'],n=>[16*(10/n)**2],
 '选出使误差不超过 1% 的最小单元数。',n=>n===40,'网格间距减半，示例误差减为四分之一。','40 个单元对应 1%。网格收敛只能检查离散误差，还要验证物性和边界条件。',['grid']);
lesson('IND00','工厂每小时送入 100 kmol 正戊烷和正己烷的混合物。如何把总进料换成各组分流量？','F₅ = F z₅　　F₆ = F (1 − z₅)','F 是总摩尔流量，z₅ 是正戊烷的摩尔分数。软件中选择摩尔基准，注意 50 mol% 写成分数是 0.50。不能直接把质量百分比填进摩尔分数栏。',
 ['进料正戊烷','mol%',0,100,1,35],['正戊烷 · kmol/h','正己烷 · kmol/h'],z=>[z,100-z],
 '让两种组分各占 50 kmol/h。',z=>z===50,'总量固定时，两条线的交点就是等摩尔进料。','这股等摩尔物流将用于后面的物性和分离练习。',['balance']);
lesson('IND01','A 股含 70 mol% 正戊烷，B 股含 20 mol%。总量固定，怎样配出等摩尔进料？','z₅ = (0.70 Fₐ + 0.20 Fᵦ) / (Fₐ + Fᵦ)','两股物流混合时没有反应，流量合计为 100 kmol/h。先分别求正戊烷的摩尔流量，再加总。两股流量不同，组成不能直接取算术平均。',
 ['A 股流量','kmol/h',0,100,5,50],['混合后正戊烷 · mol%'],a=>[.7*a+.2*(100-a)],
 '调出正戊烷占 50 mol% 的混合物流。',a=>a===60,'增加富含正戊烷的 A 股。','A 股 60、B 股 40 kmol/h。正戊烷流量相加为 42 + 8 = 50 kmol/h。',['balance','recycle']);
lesson('IND02','把 100 kmol/h 的液体从 305 K 预热，怎样估算加热器功率？','Q̇ = F Cₚ (T出 − T入) / 3600','只算显热。假设压力足够高、全程保持液相，示例摩尔热容恒为 180 kJ/(kmol·K)。除以每小时秒数，把 kJ/h 换成 kW。',
 ['出口温度','K',305,340,1,310],['加热功率 · kW'],t=>[5*(t-305)],
 '调节出口温度，使加热功率达到 100 kW。',t=>t===325,'每增加 1 K 需增加 5 kW。','预热到 325 K。若降压后汽化，还要计算相变焓，不能沿用这条显热公式。',['energy']);
lesson('IND03','预热负荷 100 kW，平均温差 20 K。传热系数改变后，需要多大面积？','A = Q̇ / (U ΔTₗₘ)','用逆流换热、修正因子为 1 的简化情况。总传热系数 U 包含内外流体膜阻和壁阻。它与 MD 算出的材料热导率 k 单位不同，不能互换。',
 ['总传热系数 U','W/(m²·K)',100,1000,50,250],['换热面积 · m²'],u=>[100000/(u*20)],
 '使所需面积恰好为 10 m²。',u=>u===500,'把热负荷先换成 100 000 W，再代入公式。','U 为 500 W/(m²·K)。固定温差和热负荷时，U 翻倍，所需面积减半。',['energy','heat']);
lesson('IND04','在 1 bar 下，正戊烷和正己烷谁更容易进入气相？','Kᵢ = yᵢ / xᵢ = Pᵢˢᵃᵗ(T) / P','在低压理想近似下，用 NIST Antoine 参数计算饱和蒸气压。K 大于 1 表示两相平衡时该组分在气相富集。强非理想体系需要另选物性模型并用实验数据验证。',
 ['温度','K',305,340,.5,305],['正戊烷 K₅','正己烷 K₆'],t=>K(t,1),
 '找一个温度，使 K₅ 大于 1、K₆ 小于 1。',(t,[a,b])=>a>1&&b<1,'正戊烷的饱和蒸气压先超过 1 bar。','两种组分的相对挥发性不同。是否存在两相还取决于进料组成。',['nist','hexane','separator']);
lesson('IND05','将等摩尔进料保持在 1 bar，改变闪蒸温度。什么时候两相流量接近？','Σ zᵢ(Kᵢ − 1) / [1 + β(Kᵢ − 1)] = 0','β 是气相摩尔分率。给定 T、P 和组成，检查相态后在 0 到 1 之间求根。V = βF，L = F − V。全液或全气时按单相处理。',
 ['闪蒸温度','K',305,340,.5,315],['气相 · kmol/h','液相 · kmol/h'],t=>{const v=flash(t).v*100;return [v,100-v]},
 '让气相流量落在 45–55 kmol/h 之间。',(t,[v])=>v>=45&&v<=55,'在两条曲线的交点附近微调温度。','再去 Flash2 指定相同温压，比较气相分率。核对流量时要统一摩尔基准。',['separator','nist','hexane']);
lesson('IND06','把等摩尔混合物送进精馏塔。指定塔顶和塔底组成后，还能任意指定馏出量吗？','D = F (z − xᵦ) / (xᴅ − xᵦ)','稳态无反应，F = D + B 且 Fz = Dxᴅ + Bxᵦ。固定 F 为 100 kmol/h、z 为 0.50、塔底正戊烷摩尔分数为 0.05。',
 ['塔顶正戊烷','mol%',60,99,1,75],['馏出量 · kmol/h','塔底流量 · kmol/h'],d=>{const D=4500/(d-5);return [D,100-D]},
 '调节塔顶规格，让馏出量恰好为 50 kmol/h。',d=>d===95,'馏出量已定时，用正戊烷组分衡算反算塔顶组成。','塔顶为 95 mol%。已由守恒关系确定的量不应再作为独立规格重复指定。',['balance','tower']);
lesson('IND07','同样要达到塔顶 95%、塔底 5%，组分越难分离，级数会怎样变化？','Nmin = ln[(0.95 / 0.05)²] / ln α','Fenske 方程假定全回流、相对挥发度恒定。平衡再沸器计一级，全凝器不计。有限回流操作还要结合进料状态和回流比求解。',
 ['平均相对挥发度 α','',1.3,4,.05,1.5],['最少理论级数'],a=>[Math.log(361)/Math.log(a)],
 '让最少理论级数向上取整后为 7 级。',(a,[n])=>Math.ceil(n)===7,'把连续算出的级数调到大于 6 且不超过 7。','这只是全回流下限。用实际回流比搭塔后，应检查产品组成与能耗。',['tower','fenske']);
lesson('IND08','换一个反应案例。等温一级不可逆反应中，全混釜与平推流反应器的转化率一样吗？','X釜 = kτ / (1 + kτ)　　X管 = 1 − exp(−kτ)','假定密度恒定、稳态、反应 A → B，k = 0.2 min⁻¹。全混釜内浓度等于出口浓度，平推流反应器的浓度则沿程下降。',
 ['停留时间','min',0,25,.5,2],['全混釜 · %','平推流 · %'],t=>[100*.2*t/(1+.2*t),100*(1-Math.exp(-.2*t))],
 '让全混釜的单程转化率恰好为 50%。',t=>t===5,'当 kτ = 1 时，分子是分母的一半。','停留时间 5 min。相同条件下，平推流模型的转化率约为 63.2%。',['reactor']);
lesson('IND09','回收未反应的 A，可以提高多少总转化率？','X总 = X单 / [1 − r(1 − X单)]','单程转化率固定为 50%。理想分离器完全移出 B，把剩余 A 的比例 r 送回入口，其余排出。假设调整反应器条件维持单程转化率。',
 ['未反应 A 的回收比例','%',0,95,5,20],['总转化率 · %'],r=>[50/(1-r/200)],
 '使总转化率达到 80% 到 85% 之间。',(r,[v])=>v>=80&&v<=85,'调高回收比例，让未反应物多次进入反应器。','回收提高总转化率，也会增加设备内循环流量。含惰性物的系统还要核对排放量。',['balance','recycle']);
lesson('IND10','新鲜进料为 100 kmol/h，回收 80% 未反应物。最初不知道回流量，如何求解？','Rₙ₊₁ = 0.8 × 0.5 × (100 + Rₙ)','暂时断开循环，猜测 R₀ = 0。每轮把单程未反应量乘以回收比例，用结果更新猜测。图中显示相邻两次回流量的绝对差。',
 ['迭代轮次','',1,12,1,1],['回流残差 · kmol/h'],n=>[40*.4**(n-1)],
 '找到残差首次小于 0.1 kmol/h 的轮次。',n=>n===8,'先找 0.1 以下的点，再往回一轮确认。','第 8 轮首次达标。解析回流量约 66.67 kmol/h，实际流程还要检查温度与各组分的收敛。',['recycle']);
lesson('IND11','回到分离流程。进料 100 kmol/h，塔顶、塔底各 50 kmol/h，底部含 5% 正戊烷。表里的塔顶组成可信么？','ε₅ = Fz₅ − Dxᴅ − Bxᵦ','进料等摩尔，总流量已经闭合。假定无反应、无积累、无侧线。调节报告中的塔顶正戊烷含量，使该组分的余额也为零。',
 ['报告中的塔顶正戊烷','mol%',60,100,1,80],['总流量残差 · kmol/h','正戊烷残差 · kmol/h'],d=>[0,50-.5*d-2.5],
 '让总量和正戊烷余额同时归零。',(d,[a,b])=>a===0&&b===0,'总流量始终匹配，还要找到第二条线穿过零的位置。','下游正戊烷为 47.5 + 2.5 = 50 kmol/h。守恒通过后，还要独立验证物性、能量衡算及产品规格。',['balance','tower']);
window.practiceModels={units,sources};
})();
