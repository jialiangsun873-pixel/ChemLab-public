// Teaching calculations and GUI recipes. No proprietary software is invoked.
(() => {
const plus='Aspen Plus',dws='DWSIM',hys='Aspen HYSYS';
const cases=[
 ['flash','单级闪蒸','初始进料中正戊烷和正己烷各占一半。升高温度，哪一股物流会变大？',[
  [plus,'https://user.eng.umd.edu/~nsw/chbe446/AspenPlusV10GettingStarted.pdf#page=25','选正戊烷和正己烷，物性方法先用 IDEAL。按下方流量、组成和温压设置进料。','放置 Flash2。连接 FEED、顶部 VAP 和底部 LIQ，指定块温度和压力。','查看出口摩尔流量、气相中正戊烷的摩尔分数与热负荷。'],
  [dws,'https://dwsim.org/tutorials/en/beginner/04-simple-flash-drum.html','添加 n-Pentane、n-Hexane 和 Raoult’s Law 物性包。','把进料温压设为下方值，接入 Separator Vessel，连接气液出口，不额外降压。','核对两股产品的摩尔流量。换物性包后记录气相分率的变化。'],
  [hys,'https://home.aspentech.com/en/products/engineering/aspen-hysys','加入 n-Pentane、n-Hexane，选择 Peng–Robinson 物性包。','按下方温压设进料，接两相 Separator，压降设为零，保持绝热。','比较气相分率。状态方程考虑非理想性，结果可能偏离网页的理想值。']
 ]],
 ['column','精馏与理论级数','把多次气液接触串起来。纯度要求越高，至少需要多少个平衡级？',[
  [plus,'https://esupport.aspentech.com/S_Article?id=000055624','选正戊烷和正己烷。加入 RadFrac，设置全凝器和釜式再沸器。','试用 16 级（含冷凝器与再沸器），第 8 级进料。设全塔 1 bar，回流比 3，馏出量 50 kmol/h。','记录塔顶、塔底组成和再沸器负荷。固定其他规格，提高回流比再比较。'],
  [dws,'https://dwsim.org/help/main/23-unit-operations.html','加入 Distillation Column，选择正戊烷和正己烷，用理想物性作起点。','试用 14 块塔板，进料接近中部，设全凝器、再沸器和 1 bar 塔压。指定回流比 3 与塔底流量 50 kmol/h。','先检查是否收敛，比较两端产品组成。对照前统一塔板编号与冷凝器计数。']
 ]],
 ['heat','设备壁面传热','相同温差下，换材料或改变壁厚，稳态热流会怎样变化？',[
  ['Ansys Fluent','https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/flu_ug/flu_ug_sec_hxfer.html','建立平板固体区域，赋予常数热导率，启用能量方程。','两侧设固定温度，其他面设绝热。沿厚度方向加密网格。','积分冷热两面的热流率，比较大小和符号，再检查网格收敛。'],
  ['COMSOL Multiphysics','https://doc.comsol.com/5.2a/doc/com.comsol.help.heat/IntroductionToHeatTransferModule.pdf#page=15','在 Heat Transfer in Solids 中建立平板，设置常数热导率。','两端设 Temperature，其余边界绝热。选择 Stationary 计算。','画出沿板厚的温度分布，检查边界法向热流密度与解析解。'],
  ['OpenFOAM','https://doc.openfoam.com/2306/tools/processing/solvers/rtm/basic/laplacianFoam/','把常物性稳态导热化为拉普拉斯方程，可用对应版本的 laplacianFoam 作扩散对照。','在温度场中，两端用 fixedValue，绝热面用 zeroGradient。检查时间演化是否已趋稳。','从稳态温度梯度乘以 −k 得到热流密度。求解器中的热扩散率与热导率单位不同。']
 ]]
].map(([id,title,why,tools])=>({id,title,why,industrial:true,tools:tools.map(([name,url,...steps])=>({name,url,steps}))}));
const equilibriumRatios=(T,P)=>[10**(3.9892-1070.617/(T-40.454))/P,10**(4.00266-1171.53/(T-48.784))/P];
const calc={
 flash:{
  inputs:[['温度','K',305,340,0.5,325],['绝对压力','bar',0.7,1.4,0.01,1],['进料中正戊烷','mol%',10,90,1,50]],
  sketch:'闪蒸罐',basis:'进料 100 kmol/h · 指定温压 · 理想气液平衡',
  theory:'用 Antoine 方程求饱和蒸气压，Kᵢ = Pᵢˢᵃᵗ / P。对 Rachford–Rice 方程在 0 到 1 间二分求气相分率。单相时另一相的组成留空。只计算物料衡算，未求热负荷。',
  docs:'<a href="https://webbook.nist.gov/cgi/cbook.cgi?ID=C109660&Mask=4#Thermo-Phase">NIST 正戊烷 ↗</a>　<a href="https://webbook.nist.gov/cgi/cbook.cgi?ID=C110543&Mask=4#Thermo-Phase">NIST 正己烷 ↗</a>',
  run(T,P,z){
   z/=100;
   const [a,b]=equilibriumRatios(T,P);
   const residual=v=>z*(a-1)/(1+v*(a-1))+(1-z)*(b-1)/(1+v*(b-1));
   let lo=0,hi=1;
   for(let i=0;i<60;i++){const v=(lo+hi)/2;if(residual(v)>0)lo=v;else hi=v}
   const v=residual(0)<=0?0:residual(1)>=0?1:(lo+hi)/2;
   const x=z/(1+v*(a-1)),y=a*x;
   const pct=f=>(100*f).toFixed(2)+'%';
   return {v,x,y,z,alpha:a/b,metrics:[['气相分率',pct(v)],['气相流量 / kmol/h',(100*v).toFixed(2)],['液相流量 / kmol/h',(100*(1-v)).toFixed(2)]],
    lines:['进料 '+pct(z),'气相 '+(v?pct(y):'—'),'液相 '+(v<1?pct(x):'—')],
    note:'正戊烷摩尔分数见图。总进料 = 气相 + 液相，正戊烷流量合计 '+(100*((1-v)*x+v*y)).toFixed(2)+' kmol/h。'};
  }
 },
 column:{
  inputs:[['相对挥发度 α','',1.2,4,0.001,2.5],['塔顶正戊烷','mol%',70,99,1,95],['塔底正戊烷','mol%',1,30,1,5]],
  sketch:'精馏塔',basis:'全回流极限 · 恒定相对挥发度 · 二元混合物',
  theory:'Fenske 估算式 Nmin = ln[(xD / (1−xD)) × ((1−xB) / xB)] / ln α。计入平衡再沸器，不计全凝器。下方软件练习用有限回流，不能直接用最少级数代替实际设计。',
  run(a,d,b){
   const N=Math.log(d*(100-b)/((100-d)*b))/Math.log(a);
   return {metrics:[['最少理论级数',N.toFixed(2)],['向上取整',Math.ceil(N)+' 级'],['近似相对挥发度',a.toFixed(3)]],lines:['全回流','塔顶 '+d+'%','塔底 '+b+'%'],note:'网页计算分离下限。软件练习另设进料 100 kmol/h、325 K、1 bar，两组分等摩尔。'}
  }
 },
 heat:{
  inputs:[['热导率','W/(m·K)',1,50,1,15],['壁厚','mm',5,100,1,30],['温差','K',10,100,1,40]],
  sketch:'平板',basis:'稳态一维导热 · 面积 1 m² · 冷侧 300 K',
  theory:'傅里叶定律给出热流密度大小 q = k ΔT / L，壁厚需从 mm 换为 m。这里忽略接触热阻、对流和辐射。',
  run(k,L,d){const q=k*d/L;return {metrics:[['热流密度',(q).toFixed(2)+' kW/m²'],['总热流率',q.toFixed(2)+' kW'],['温度梯度大小',(d*1000/L).toFixed(1)+' K/m']],lines:[(300+d)+' K',L+' mm','300 K'],note:'热量从高温侧传到低温侧。改变壁厚，观察热流密度是否随之反比变化。'}}
 }
};
function diagram(type){
 const heat=type==='heat',tower=type==='column';
 return `<svg viewBox="0 0 530 176" aria-label="${calc[type].sketch}示意图" role="img">
 <defs><linearGradient id="vessel"><stop stop-color="#234565"/><stop offset=".35" stop-color="#6082a0"/><stop offset="1" stop-color="#19314a"/></linearGradient><linearGradient id="wall"><stop stop-color="#fd8f62"/><stop offset="1" stop-color="#55d7f6"/></linearGradient></defs>
 ${heat?'<rect x="180" y="28" width="170" height="120" rx="5" fill="url(#wall)"/><path d="M120 89H396m-11 -8 12 8-12 8" stroke="white" fill="none" stroke-width="3"/><g text-anchor="middle"><text x="86" y="93"/><text x="265" y="20"/><text x="451" y="93"/></g>':
 `<rect x="200" y="18" width="110" height="140" rx="37" stroke="#afd0e5" fill="url(#vessel)"/>
 <rect x="209" y="27" width="92" height="122" rx="30" fill="#102f44"/>
 ${tower?Array.from({length:8},(_,i)=>'<path d="M216 '+(51+i*11)+'h78" stroke="#b3e4f5" stroke-width="3"/>').join('')+'<path d="M255 18V8H165V49H201 M255 158V168H165V125H201" stroke="#e8bc82" stroke-width="3" fill="none"/>':'<path d="M209 90Q232 84 255 90T301 90V119Q301 149 271 149H239Q209 149 209 119Z" fill="#178b9f"/><g fill="#79efe0"><circle cx="232" cy="109" r="4"/><circle cx="260" cy="127" r="5"/><circle cx="279" cy="101" r="3"/></g><path d="M22 90H200m-12-8 12 8-12 8" fill="none" stroke="#b1cee1" stroke-width="3"/>'}
 <path class="gas" d="M285 37H487m-12-8 12 8-12 8" stroke="#ffc27c" stroke-width="3" fill="none"/>
 <path class="liquid" d="M285 139H487m-12-8 12 8-12 8" stroke="#52e6dd" stroke-width="3" fill="none"/>
 <text x="22" y="74"/><text x="325" y="25" fill="#ffce91"/><text x="325" y="125" fill="#74eadc"/>`}
 </svg>`;
}
function mount(el,entry,active,filter){
 const spec=calc[entry.id];
 el.innerHTML='<header><h2>'+entry.title+'</h2><div class="sample-ref"><a href="index.html#scale-'+(entry.id==='heat'?'3-0':entry.id==='flash'?'4-0':'4-1')+'">返回图谱 ↗</a></div></header><p>'+entry.why+'</p><div class="lib-tabs"></div><section class="plant"><small>网页估算　/　'+spec.basis+'</small><div class="plant-model">'+diagram(entry.id)+'<div class="knobs">'+spec.inputs.map(([label,unit,min,max,step,v])=>'<label>'+label+'<output></output><input type="range" aria-label="'+label+'" min="'+min+'" max="'+max+'" step="'+step+'" value="'+v+'"></label>').join('')+'</div></div><div class="plant-values"></div><p></p><div class="plant-transfer"></div></section><details class="plant-info"><summary>计算方法与适用范围</summary><p>'+spec.theory+'</p>'+(spec.docs||'')+'</details><section class="recipe"></section>';
 const q=s=>el.querySelector(s),all=s=>[...el.querySelectorAll(s)];
 const form=all('input'),tabs=q('.lib-tabs');
 const params=new URLSearchParams(location.search),fromT=Number(params.get('fromT'));
 const fromFlash=fromT>=305&&fromT<=340&&params.get('case')===entry.id;
 const alpha=fromFlash?+calc.flash.run(fromT,1,50).alpha.toFixed(3):null;
 if(fromFlash&&entry.id==='column')form[0].value=alpha;
 const incoming=Number(params.get('alpha'));
 if(entry.id==='column'&&params.get('case')==='column'&&incoming>=1.2&&incoming<=4)form[0].value=incoming;
 const guide=document.createElement('a');
 guide.href='practice.html?unit='+({column:'IND06',flash:'IND04',heat:'IND03'})[entry.id];
 guide.textContent='先学原理 ↗';
 q('.sample-ref').prepend(guide);
 if(fromFlash&&entry.id==='flash')form[0].value=fromT;
 if(entry.id==='heat'&&params.get('from')==='MD43')form[0].value=20;
 let tool=entry.tools.find(t=>t.name===active)||entry.tools[0];
 const update=()=>{
   const args=form.map((slider,i)=>{slider.previousElementSibling.textContent=slider.value+' '+spec.inputs[i][1];return +slider.value});
   const data=spec.run(...args);
   q('.plant-values').innerHTML=data.metrics.map(([k,v])=>'<div><small>'+k+'</small><b>'+v+'</b></div>').join('');
   all('.plant svg text').forEach((t,i)=>t.textContent=data.lines[i]);
   if(entry.id==='flash'){
     for(const [selector,share] of [['.gas',data.v],['.liquid',1-data.v]]){
       const path=q(selector);path.style.strokeWidth=1+share*6;path.style.opacity=share?1:0.14;
     }
   }
   q('.plant p').textContent=data.note;
   const relay=q('.plant-transfer');
   if(entry.id==='flash'){
     const target=tool.name===hys?plus:tool.name;
     relay.innerHTML='<span>相对挥发度 α = K₅ / K₆ = '+data.alpha.toFixed(3)+'</span><a href="software.html?lab=IND&case=column&tool='+encodeURIComponent(target)+'&fromT='+args[0]+'">带入精馏估算 →</a>';
   }else if(entry.id==='column'){
     relay.innerHTML=(fromFlash&&args[0]===alpha?'<span>沿用 '+fromT+' K 的闪蒸 α，假设全塔恒定。</span>':'<span>可用闪蒸的 K 值之比估算 α。</span>')+'<a href="software.html?lab=IND&case=flash&tool='+encodeURIComponent(tool.name)+(fromFlash?'&fromT='+fromT:'')+'">返回单级闪蒸 →</a>';
   }else{
     relay.innerHTML='<span>材料热导率可来自实验或分子模拟。</span><a href="MD/chapter-43.html#python">看 MD 43 的热导率算法 ↗</a>';
   }

   q('.recipe').innerHTML='<header><h3>'+tool.name+' · 操作步骤</h3><button>导出对照表 ↓</button></header><ol>'+tool.steps.map(s=>'<li>'+s+'</li>').join('')+'</ol><a href="'+tool.url+'" target="_blank" rel="noopener">软件参考 ↗</a>　<small>软件需另行安装，网页只运行上方简化模型。</small>';
   q('.recipe button').onclick=()=>{
     const rows=[['项目',entry.title],['复现软件',tool.name],['模型',spec.basis],['计算说明',spec.theory],['衔接参数',q('.plant-transfer span').textContent],...spec.inputs.map(([k,u],i)=>[k,args[i]+' '+u]),...data.metrics.map(([k,v])=>['网页估算 '+k,v]),...data.lines.map(v=>['图中标注',v]),...tool.steps.map((s,i)=>['步骤 '+(i+1),s]),['软件实测值','']];
     const a=document.createElement('a');a.download=tool.name+'-'+entry.id+'.csv';a.href=URL.createObjectURL(new Blob(['\ufeff'+rows.map(r=>r.map(c=>'"'+c.replaceAll('"','""')+'"').join(',')).join('\r\n')],{type:'text/csv'}));a.click();setTimeout(()=>URL.revokeObjectURL(a.href),5000)
   };
 };
 for(const t of entry.tools){
   const btn=document.createElement('button');btn.textContent=t.name;btn.setAttribute('aria-pressed',tool===t);
   btn.onclick=()=>{if(document.querySelector('#program').value){const before=form.map(s=>s.value);filter(t.name);el.querySelectorAll('input').forEach((s,i)=>s.value=before[i]);el.querySelector('input').oninput();return}tool=t;all('.lib-tabs button').forEach(b=>b.setAttribute('aria-pressed',btn===b));update();};
   tabs.append(btn);
 }
 form.forEach(s=>s.oninput=update);update();
}
window.chemIndustry={cases,mount,calc,equilibriumRatios};
})();
