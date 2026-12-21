(() => {
const track=document.querySelector('.scale-track'),detail=document.querySelector('.scale-detail');
// Per method, bind the worked example and the handoff to the next model.
const nodes=[
 ['电子结构','QM · TN','ORCA · Gaussian','#ba9afa',[
  ['基组与电子能量','QM14','分子构型、方法、基组','轨道重叠与电子能量','对同一几何逐级扩大基组，看到能量差变小后再比较方法。','qm14',['ORCA','Gaussian','Psi4','PySCF','Q-Chem','NWChem','Molpro','GAMESS-US']],
  ['密度泛函 DFT','QM13','原子坐标、初始密度','自洽密度与能量','对核坐标求能量梯度，取负后可驱动从头算动力学。','qm13',['ORCA','Gaussian','Psi4','PySCF','NWChem','Q-Chem'],'AIMD03'],
  ['基组极限外推','QM20','不同基组的计算结果','基组极限估计','比较方法误差前，先检查基组大小的影响。','qm20',['OpenMolcas','Molpro','ORCA','Gaussian','Psi4','PySCF','Q-Chem']],
  ['张量网络 MPS','TN02','多体态、保留的键维','截断权重','把压缩误差与时间演化误差分开检查。','mps',null,'TN04'],
  ['周期体系与平面波','AIMD14','晶胞、赝势、截断能','周期体系的能量与力','先收敛截断能和 k 点，再比较不同构型。','pw']
 ]],
 ['分子运动','AIMD · MD · ML','CP2K · LAMMPS','#68b7ff',[
  ['从头算动力学','AIMD04','电子基态能量与核受力','随时间变化的分子构型','保存结构和速度，才能从轨迹提取振动信息。','bomd',null,'AIMD17'],
  ['能量梯度与核受力','AIMD03','同一结构附近的能量','作用在每个原子上的力','核对力的符号和单位，再推进原子位置。','water',null,'AIMD04'],
  ['经典力场','MD03','粒子间距、势函数参数','相互作用力','先确定适用的力场，再把力交给积分器更新位置。','pair',null,'MD04'],
  ['恒温与压浴','MD16','初始构型、目标温度','温度和能量的时间序列','确认体系达到平衡，再用轨迹计算统计量。','thermostat',null,'MD27'],
  ['QM/MM 嵌入','AIMD09','量子区构型与环境电荷','受外场影响的电子能量','用同一套坐标对比加入环境电荷前后的能量。','embedding'],
  ['金属多体势','MD42','晶格与局部环境','金属内聚能','选定金属势后，先检查晶格参数和能量单位。','copper',null,'MD44'],
  ['机器学习势','ML02','参考构型与能量标签','能量模型与预测力','在训练范围以外单独测试力的误差。','gradient',null,'ML03'],
  ['路径积分','MD32','虚时切片与核坐标','量子核的平衡分布','提高珠子数，确认观测量已经稳定。','ring',null,'MD34']
 ]],
 ['统计与物性','MC · 轨迹分析','PLUMED · SciPy','#4be3c6',[
  ['扩散系数','MD29','去除周期跳变的轨迹','自扩散系数 D','连续模型需要匹配组分和温压。自扩散系数与混合物互扩散系数有区别。','transport',null,'CFD00'],
  ['蒙特卡洛采样','MC01','能量差、目标分布','平衡样本与平均值','检查相关性，再给平均值加上误差条。','sampling',null,'MD27'],
  ['谱与时间关联','AIMD17','速度或偶极的时间序列','关联曲线与频谱','频率分辨率由总观测时间决定。','modes',null,'AIMD18'],
  ['偏置采样','MD31','反应坐标与采样窗口','重建自由能所需的分布','检查窗口重叠后才能拼接自由能曲线。','umbrella'],
  ['热流与热导率','MD43','热流涨落或温度梯度','热导率估计','核对物态和单位后，可以将热导率用作连续传热模型的输入。','heat',['Ansys Fluent','COMSOL Multiphysics','OpenFOAM'],'CFD05'],
  ['气液相平衡','IND','纯组分蒸气压与操作压力','相平衡比 K','理想混合物可从饱和蒸气压估计 K，再求两相流量。','flash',['Aspen Plus','DWSIM','Aspen HYSYS']]
 ]],
 ['流动与传递','CFD · 设备','Fluent · COMSOL','#f5be75',[
  ['设备传热','CFD05','几何、边界条件和热物性','温度场、壁面热流','对壁面热流积分可估算换热负荷，供流程能量衡算核对。','heat',['Ansys Fluent','COMSOL Multiphysics','OpenFOAM']],
  ['不可压缩流','CFD00','速度场、黏度','涡量和速度分布','用解析涡旋的衰减速度，检验黏性项和离散误差。','vortex',null,'CFD05'],
  ['格子玻尔兹曼','CFD04','格点上的粒子分布','宏观速度和密度','对离散分布求矩，可把微观迁移与宏观流动联系起来。','lattice']
 ]],
 ['工业流程','物性 · 单元操作','Aspen Plus · HYSYS','#ff917c',[
  ['单级闪蒸','IND05','进料组成、温度与压力','气液分率和两股物流','两股物流可作为后续单元的进料。先检查总量和组分是否守恒。','flash',['Aspen Plus','DWSIM','Aspen HYSYS']],
  ['精馏塔','IND07','进料、塔板数与操作规格','塔顶和塔底的产品组成','从一次气液平衡扩展到多级接触，再比较回流与能耗。','column',['Aspen Plus','DWSIM']],
  ['换热设备','IND03','热导率、温差与边界条件','设备传热量','用设备级模型估算热负荷，再核对流程侧的能量衡算。','heat',['Ansys Fluent','COMSOL Multiphysics','OpenFOAM']]
 ]]
];
const range=(n,f)=>Array.from({length:n},(_,i)=>f(i)).join('');
function picture(i,c){
 const tag='art'+i,ref='url(#'+tag+')',white='url(#'+tag+'w)';
 const dot=(x,y,r,fill=ref)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+fill+'"/>';
 const path=(d,stroke=c,w=1)=>'<path d="'+d+'" fill="none" stroke="'+stroke+'" stroke-width="'+w+'"/>';
 const orbit=(x,y,rx,ry,rot)=>'<ellipse cx="'+x+'" cy="'+y+'" rx="'+rx+'" ry="'+ry+'" transform="rotate('+rot+' '+x+' '+y+')" fill="none" stroke="'+c+'" opacity=".65"/>';
 let content='';
 if(i===0){
   content=range(3,n=>orbit(100,62,64,21,60*n-22))+dot(100,62,19)+dot(145,30,5,white)+dot(46,70,4,white)+dot(90,114,4,white);
 }else if(i===1){
   const atoms=[[100,60,18],[67,29,11],[57,86,13],[137,88,13],[148,36,10],[30,76,7],[148,109,6],[165,21,6]];
   for(const [a,b] of [[0,1],[0,2],[0,3],[0,4],[2,5],[3,6],[4,7]]){
     const d='M'+atoms[a].slice(0,2)+'L'+atoms[b].slice(0,2);
     content+=path(d,'#38658a',8)+path(d,'#c3e3ed',3);
   }
   content+=atoms.map(([x,y,r],n)=>dot(x,y,r,n===0||n===2||n===4?ref:white)).join('');
 }else if(i===2){
   content=range(3,n=>orbit(100,62,22+15*n,16+12*n,-20))+dot(100,62,10);
   content+=range(38,n=>{const a=2.4*n,r=18+Math.sqrt(n)*7;return dot(100+Math.cos(a)*r,62+Math.sin(a)*r*.81,2+(n*13)%5,n%7?ref:white)});
 }else if(i===3){
   content=range(16,n=>{const y=8+n*6.6;return path('M22 '+(30+n*4)+' Q56 '+(30+n*4)+' 76 '+y+' T124 '+y+' T178 '+(24+n*5),n>9?'#ef994b':n<6?'#ffd990':'#fff2d6',1.3)})+dot(99,62,21,white);
 }else{
   const tank=(x,y,w,h)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="'+w/2+'" fill="url(#steel)" stroke="#ffb095"/>'+range(Math.floor((h-w)/10)+1,k=>path('M'+x+' '+(y+w/2+k*10)+'q'+w/2+' 4 '+w+' 0','#ffd7b9',1.3));
   const pipes='M23 70H57 M68 17V7H137V75H108 M83 97H145V83H181 M95 29V17H160V65 M107 95V110H39V86';
   content=path(pipes,'#8a564b',5)+path(pipes,'#ffcaac',2)+tank(49,16,32,91)+tank(93,25,26,78)+tank(140,56,32,50)+path('M31 111H182','#ba806a',3);
 }
 return '<svg viewBox="0 0 200 126" aria-hidden="true"><defs><radialGradient id="'+tag+'" cx=".29" cy=".2" r=".86"><stop stop-color="#fff"/><stop offset=".36" stop-color="'+c+'"/><stop offset="1" stop-color="#142c48"/></radialGradient><radialGradient id="'+tag+'w" cx=".28" cy=".2" r=".87"><stop stop-color="#fff"/><stop offset=".46" stop-color="#cce2ed"/><stop offset="1" stop-color="#45617b"/></radialGradient>'+(i===4?'<linearGradient id="steel"><stop stop-color="#653c39"/><stop offset=".35" stop-color="#ffbd94"/><stop offset=".72" stop-color="#ba674d"/><stop offset="1" stop-color="#422f3b"/></linearGradient>':'')+'</defs>'+content+'</svg>';
}
const link=(label,href)=>'<a href="'+href+'">'+label+' ↗</a>';
function chapter(k){return /^(PRE|IND)/.test(k)?'practice.html?unit='+k:k.slice(0,-2)+'/chapter-'+k.slice(-2)+'.html'}
const chapters=window.chemCatalog.syllabus;
const industrial=id=>['flash','column','heat'].includes(id);
// Each syllabus stage has a single home scale. Lab mode retains the original chapter order.
const catalog=window.chemCatalog,course=document.querySelector('.scale-books'),index=course.querySelector('.books-index'),gallery=course.querySelector('.books-gallery');
const input=course.querySelector('#books-search'),tabs=[...course.querySelectorAll('[data-scope]')];
const pad=n=>String(n).padStart(2,'0');
const lang=localStorageLanguage();
function localStorageLanguage(){try{return localStorage.getItem('pe-lab-lang')==='en'}catch{return false}}
const tr=(cn,en)=>lang?en:cn;
const labName=id=>id==='IND'?tr('工业流程','Process simulation'):id==='PRE'?tr('衔接实操','Foundations'):catalog.labs[id][+lang];
function scopeOf(id,start){
 if(id==='MD')return start===27||start>=45?2:1;
 if(id==='AIMD')return start>=14?2:1;
 return {QM:0,TN:0,ML:1,MC:2,CFD:3}[id];
}
const labOrder=['QM','TN','MD','AIMD','ML','MC','CFD'];
const units=labOrder.flatMap(id=>chapters[id].stages.map(stage=>({
  id,stage,scale:scopeOf(id,stage.start),key:id+stage.index,
  rows:Array.from({length:stage.end-stage.start+1},(_,j)=>{
    const n=stage.start+j,num=pad(n),key=id+num;
    const title=chapters[id].titles[n],gain=window.chemOutcome({id,num});
    const software=catalog.examples.filter(e=>e.chapters[id]?.includes(n)).map(e=>({name:e.title,tools:e.tools,caseId:e.id}));
    if(id==='QM'){
       const qm=window.chemQM;
       software.unshift({name:qm.cases[n][0],tools:qm.engines(qm.initial(n)).map(p=>qm.packages[p][0].replace(/ [0-9.]+$/,'')),caseId:'qm'+num});
    }
    const words=[id,key,num,title,gain,stage.name,...catalog.labs[id].slice(0,2),...software.flatMap(e=>[e.name,...e.tools])];
    return {id,num,key,title,gain,software,words:words.join(' ').toLowerCase()};
  })
})));
for(const g of catalog.practice){
 const group={...g,rows:g.rows.map(r=>({...r,words:[r.key,r.title,r.gain,r.terms,g.stage.name,labName(g.id)].join(' ').toLowerCase()}))};
 units.push(group);
}
const rows=units.flatMap(u=>u.rows),scales=nodes.map((_,i)=>units.filter(u=>u.scale===i));
let scale=0,method=0,scope='scale',selected=units[0],highlight='';
const amount=us=>us.reduce((total,u)=>total+u.rows.length,0);
const tally=n=>lang?n+' chapters':n+' 章';
const done=r=>{try{return !!JSON.parse(localStorage.getItem('chem-check-v1-'+r.key))}catch{return false}};
function menu(){
 return scope==='all'?units:scales[scale];
}
const chapterPanels=document.createElement('div');
chapterPanels.className='chapter-panels';
function rowHtml(r,found){
 if(r.ref)return '<div class="book-line" data-key="'+r.key+'"><a class="book-open" href="'+r.url+'"><span>'+r.id+' '+r.num+'</span><b>'+r.title+'</b><small>'+r.gain+'</small></a><a class="book-example" href="'+r.ref+'">'+(r.ref.startsWith('software')?tr('软件','Software'):tr('延伸','Related'))+' ↗</a></div>';
 const ex=r.software.find(e=>found&&e.tools.some(tool=>found.includes(tool.toLowerCase())))||r.software[0];
 const href=ex?'software.html?lab='+r.id+'&case='+ex.caseId+'&chapter='+r.num:'';
 const tool=ex?.tools.find(t=>found&&found.includes(t.toLowerCase()))||ex?.tools[0];
 return '<div class="book-line" data-key="'+r.key+'"><a class="book-open" href="'+chapter(r.key)+'"><span>'+r.key.replace(r.id,r.id+' ')+'</span><b>'+r.title+'</b><small>'+r.gain+'</small></a>'+
   (ex?'<a class="book-example" href="'+href+(tool?'&tool='+encodeURIComponent(tool):'')+'" title="'+ex.tools.join(' · ')+'">'+(tool||tr('软件','Examples'))+' ↗</a>':'<a class="book-example" href="'+chapter(r.key)+'#python">Python ↗</a>')+'</div>';
}
for(const u of units){
 const panel=document.createElement('section');
 panel.dataset.unit=u.key;
 panel.className='book-set';panel.hidden=true;
 panel.innerHTML='<div class="book-title"><b>'+u.stage.name+'</b><small></small><a href="'+(u.rows[0].ref?u.rows[0].url:u.id+'/index.html#stage-'+u.stage.index)+'">'+(u.rows[0].ref?tr('从本阶段开始','Start here'):tr('完整目录','Syllabus'))+' ↗</a></div><p>'+u.stage.goal+'</p>'+u.rows.map(r=>rowHtml(r)).join('');
 u.panel=panel;
 chapterPanels.append(panel);
}
const industrialList=document.createElement('div');
industrialList.className='industry-steps';
industrialList.innerHTML=nodes[4][4].map(([name,,,result,,id,apps],i)=>'<a href="software.html?lab=IND&case='+id+'"><span>0'+(i+1)+'</span><div><b>'+name+'</b><small>'+result+'</small></div><em>'+apps.join(' · ')+' ↗</em></a>').join('');
const filters=document.createElement('div'),body=document.createElement('div'),side=document.createElement('div'),results=document.createElement('div');
filters.className='books-labs';
body.className='books-browser';
side.className='book-stages';
results.className='book-results';
body.append(side,chapterPanels);index.append(filters,body,industrialList,results);
function progress(){
  const passed=new Set(rows.filter(done).map(r=>r.key));
  for(const el of index.querySelectorAll('.book-line')){
    const ok=passed.has(el.dataset.key);
    el.classList.toggle('is-done',ok);
    el.classList.toggle('is-focus',el.dataset.key===highlight);
    const no=el.querySelector('span');
    if(ok)no.setAttribute('aria-label',no.textContent+tr(' 已验收',' checked'));else no.removeAttribute('aria-label');
  }
  if(selected){
    const count=selected.rows.filter(r=>passed.has(r.key)).length;
    selected.panel.querySelector('.book-title small').textContent=tr('已验收 ','Checked ')+count+' / '+selected.rows.length;
  }
}
function setAddress(){
 const unit=scope==='gallery'||!selected?'':('-'+selected.key+(scope==='all'?'-all':''));
 history.replaceState(null,'',scope==='gallery'?'#labs':'#scale-'+scale+'-'+method+unit);
}
function showUnit(unit,focus=false){
 selected=unit;highlight='';
 scale=unit.scale;
 method=Math.max(0,nodes[scale][4].findIndex(m=>unit.rows.some(r=>r.key===m[1])));
 render(scale,method);
 display();
 setAddress();
 if(focus)side.querySelector('[aria-pressed=true]')?.focus({preventScroll:true});
}
function display(){
 const pool=menu(),query=input.value.trim().toLowerCase(),isSearch=!!query;
 course.style.setProperty('--ac',nodes[scale][3]);
 tabs[0].textContent=nodes[scale][0]+' · '+tally(amount(scales[scale]));
 tabs[1].textContent=tr('全部 ','All ')+tally(rows.length);
 tabs.forEach(b=>b.setAttribute('aria-pressed',!isSearch&&b.dataset.scope===scope));
 gallery.hidden=isSearch||scope!=='gallery';
 index.hidden=!gallery.hidden;
 results.hidden=!isSearch;
 filters.hidden=body.hidden=isSearch||!pool.length||scope==='gallery';
 industrialList.hidden=isSearch||scope!=='scale'||scale!==4;
 for(const u of units)u.panel.hidden=u!==selected;
 if(isSearch){
   const terms=query.split(/\s+/);
   const code=query.match(/^([a-z]+)\s*0?(\d{1,2})$/i);
   const found=rows.filter(r=>code?r.id===code[1].toUpperCase()&&+r.num===+code[2]:terms.every(t=>r.words.includes(t)));
   const demos=nodes[4][4].map((item,i)=>terms.every(t=>item.flat().join(' ').toLowerCase().includes(t))?industrialList.children[i].outerHTML:'').join('');
   results.innerHTML='<div class="books-match"><span role="status">'+tally(found.length)+(demos?tr(' · 含相关工业实验',' · related demos'):'')+'</span><button>'+tr('清除搜索','Clear')+' ×</button></div>'+(demos?'<div class="industry-steps">'+demos+'</div>':'')+found.map(r=>rowHtml(r,query)).join('')+
     (!demos&&!found.length?'<p>'+tr('试试章号、实验室简称或软件名，例如 QM 14、扩散、ORCA。','Try QM 14, diffusion or ORCA.')+'</p>':'');
   results.querySelector('button').onclick=()=>{input.value='';display();input.focus({preventScroll:true})};
   progress();return;
 }
 results.replaceChildren();
 if(!pool.length||scope==='gallery')return;
 if(!pool.includes(selected))selected=pool[0];
 const labs=['PRE',...(scope==='all'?Object.keys(chapters):scale===2?['MC','MD','AIMD']:labOrder),'IND'].filter(id=>pool.some(u=>u.id===id));
 filters.replaceChildren();
 for(const id of labs){
   const group=pool.filter(u=>u.id===id),b=document.createElement('button');
   b.innerHTML='<b>'+id+'</b> '+labName(id)+' <small>'+group.reduce((sum,u)=>sum+u.rows.length,0)+'</small>';
   b.setAttribute('aria-pressed',id===selected.id);
   b.onclick=()=>{showUnit(group[0]);filters.querySelector('[aria-pressed=true]').focus({preventScroll:true})};
   filters.append(b);
 }
 const download=document.createElement('a');download.href='ChemLab-python.zip';download.download='';
 download.textContent=tr('下载 Python 练习 ↓','Python exercises ↓');if(scale!==4)filters.append(download);
 const group=pool.filter(u=>u.id===selected.id);
 const selector=document.createElement('select');selector.setAttribute('aria-label',tr('选择学习阶段','Select a stage'));
 side.replaceChildren(selector);
 for(const u of group){
   const b=document.createElement('button'),numbers=pad(u.stage.start)+'–'+pad(u.stage.end);
   b.innerHTML='<span>'+u.stage.name+'</span><small>'+numbers+'</small>';
   b.setAttribute('aria-pressed',u===selected);
   b.onclick=()=>showUnit(u,true);
   selector.add(new Option(numbers+'   '+u.stage.name,u.key,false,u===selected));
   side.append(b);
 }
 selector.onchange=()=>{showUnit(group.find(u=>u.key===selector.value));side.querySelector('select').focus({preventScroll:true})};
 const on=side.querySelector('[aria-pressed=true]');
 if(on)side.scrollTop=on.offsetTop-side.clientHeight/2;
 progress();
}
function focusMethod(i,m,match=true){
 scale=i;method=m;scope='scale';input.value='';
 const k=nodes[i][4][m][1];
 const exact=match&&units.find(u=>u.rows.some(r=>r.key===k));
 if(exact&&exact.scale!==i)scope='all';
 selected=exact||scales[i].find(u=>u.id==='PRE')||scales[i][0];
 highlight=exact?k:'';
 display();
}
for(const b of tabs)b.onclick=()=>{
 scope=b.dataset.scope;input.value='';
 if(scope==='all'&&!selected){selected=units[0];scale=selected.scale;method=0;render(scale,method)}
 if(scope==='scale'&&!scales[scale].includes(selected))selected=scales[scale][0];
 display();setAddress();
};
input.oninput=display;
input.onkeydown=e=>{if(e.key==='Escape'){input.value='';display()}};
window.addEventListener('pageshow',()=>{if(input.value)display();else progress()});
window.addEventListener('storage',e=>{if(!e.key||e.key.startsWith('chem-check-v1-'))progress()});

function render(i,m=0){
 const [title,lab,program,c,methods]=nodes[i];
 const [method,key,input,out,note,example,tools,next]=methods[m];
 track.querySelectorAll('button').forEach((b,k)=>b.setAttribute('aria-pressed',i===k));
 const ex=window.chemCatalog.examples.find(r=>r.id===example);
 const apps=tools||ex.tools;
 const where=industrial(example)?'IND':example.startsWith('qm')?'QM':'all';
 const page='software.html?lab='+where+'&case='+example+(key==='MD43'?'&from=MD43':'');
 detail.style.setProperty('--ac',c);
 detail.innerHTML='<nav aria-label="选择计算方法">'+methods.map(([s],k)=>'<button aria-pressed="'+(k===m)+'">'+s+'</button>').join('')+'</nav><div class="handoff" aria-live="polite"><div><small>输入</small><b>'+input+'</b></div><strong>→</strong><div><small>输出</small><b>'+out+'</b></div><p>'+note+'</p></div><div class="scale-links"><small>软件与示例</small><div>'+apps.map(app=>link(app,page+'&tool='+encodeURIComponent(app))).join('')+'</div><div class="scale-study">'+(key==='IND'?link('打开'+method+'实验',page):link(key+' · '+rows.find(r=>r.key===key).title,chapter(key)))+(next?link('接着看 '+next,chapter(next)):'')+'</div></div>';
 detail.querySelectorAll('button').forEach((b,k)=>b.onclick=()=>{choose(i,k);detail.querySelectorAll('button')[k].focus({preventScroll:true})});
}
function choose(i,m,match=true){
 render(i,m);focusMethod(i,m,match);setAddress();
 const map=document.querySelector('#atlas');
 if(map.getBoundingClientRect().top>70)map.scrollIntoView({block:'start'});
}
nodes.forEach(([label,lab,software,c],i)=>{
 const b=document.createElement('button');
 b.style.setProperty('--ac',c);
 b.innerHTML=picture(i,c)+'<span>'+lab+'</span><b>'+label+'</b><small>'+software+'</small>';
 const count=document.createElement('em');count.textContent=tally(amount(scales[i]));
 b.append(count);
 b.onclick=()=>choose(i,0,false);
 track.append(b);
});
function read(){
 const direct=location.hash.slice(1).match(/^course-([A-Z]+\d\d)$/)?.[1];
 const u=direct&&units.find(unit=>unit.rows.some(r=>r.key===direct));
 if(u){
   scale=u.scale;method=Math.max(0,nodes[scale][4].findIndex(m=>m[1]===direct));
   scope='scale';selected=u;highlight=direct;input.value='';
   render(scale,method);display();
   const reveal=()=>course.scrollIntoView({block:'start',behavior:'instant'});
   if(document.readyState==='loading')window.addEventListener('DOMContentLoaded',reveal,{once:true});else reveal();
   return;
 }
 const [,a,b,key,all]=location.hash.match(/^#scale-([0-4])-(\d+)(?:-([A-Z]+\d+)(-all)?)?$/)||[];
 if(!a&&location.hash==='#labs'){
   if(!track.querySelector('[aria-pressed]'))render(0,0);
   scope='gallery';input.value='';display();course.scrollIntoView();return;
 }
 if(!a&&location.hash&&location.hash!=='#atlas'&&track.querySelector('[aria-pressed]'))return;
 const i=+a||0,m=nodes[i][4][+b]?+b:0;
 render(i,m);
 focusMethod(i,m,!!a&&!(i===4&&m===0));
 const unit=units.find(u=>u.key===key);
 if(unit&&(all||unit.scale===i)){
   scope=all?'all':'scale';selected=unit;
   if(!unit.rows.some(r=>r.key===highlight))highlight='';
   display();
 }
 if(a){
   const reveal=()=>document.querySelector('#atlas').scrollIntoView({block:'start',behavior:'instant'});
   if(document.readyState==='loading')window.addEventListener('DOMContentLoaded',reveal,{once:true});else reveal();
 }
}
read();window.addEventListener('hashchange',read);
})();
