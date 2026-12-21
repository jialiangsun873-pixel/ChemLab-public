(() => {
'use strict';
// Each figure is evaluated from one physical parameter. Captions name any
// assumptions that differ from the integrator or software input.
const aqua='#55e6cf',blue='#7abcff',gold='#ffb665',violet='#c19bff',muted='#acc1d8',line='#364c66';
const {exp,sin,cos,PI,sqrt,abs,log2}=Math;
const f=(v,n=2)=>v.toFixed(n);
const series=(n,fn)=>Array.from({length:n},(_,i)=>fn(i)).join('');
const dot=(x,y,r,c=aqua)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="'+c+'"/>';
const path=(d,c=aqua,width=2,style='')=>'<path d="'+d+'" fill="none" stroke="'+c+'" stroke-width="'+width+'" stroke-linecap="round" stroke-linejoin="round" '+style+'/>';
const seg=(x,y,u,v,c=line,w=1,dash=false)=>path('M'+x+' '+y+'L'+u+' '+v,c,w,dash?'stroke-dasharray="4 4"':'');
const label=(x,y,s,c=muted,a='middle')=>'<text x="'+x+'" y="'+y+'" fill="'+c+'" text-anchor="'+a+'">'+s+'</text>';
function curve(x1,x2,y,c,fill=false){
 const d=series(161,i=>{const x=x1+(x2-x1)*i/160;return (i?' L':'M')+f(x)+' '+f(y(x))});
 return (fill?'<path d="'+d+' L'+x2+' 122 H'+x1+'Z" fill="'+c+'" opacity=".12"/>':'')+path(d,c);
}
function arrow(x,y,dx,dy,c=gold){
 const a=Math.atan2(dy,dx),r=Math.min(5,Math.hypot(dx,dy)*.44),u=x+dx,v=y+dy;
 return seg(x,y,u,v,c,1.8)+[1,-1].map(k=>seg(u,v,u-r*cos(a+.55*k),v-r*sin(a+.55*k),c,1.8)).join('');
}
const ljMin=2**(1/6);
function pair(r,region){
 const U=x=>4*(x**-12-x**-6),X=x=>22+158*(x-1),Y=x=>72-54*U(x);
 const force=24*(2*r**-13-r**-7),d=region??(abs(r-ljMin)<.00001?0:Math.sign(force));
 const x=180-33*Math.min(3,r),b=360-x;
 return [seg(22,72,338,72,line,1,true)+label(21,64,'0')+label(336,90,'r / σ',muted,'end')+
  seg(X(ljMin),71,X(ljMin),134,line,1,true)+curve(22,338,z=>Y(1+(z-22)/158),aqua)+
  label(73,148,'平衡 1.12246',aqua)+label(22,22,'U / ε',aqua,'start')+
  seg(x,31,b,31,line,1,true)+dot(x,31,9,blue)+dot(b,31,9,aqua)+
  (d?arrow(x-12*d,31,-16*d,0)+arrow(b+12*d,31,16*d,0):'')+
  (r>=1&&r<=3?dot(X(r),Y(r),5,gold):label(237,120,r>3?'r > 3σ，超出右边界':'r < σ，超出左边界',gold)), (d>0?'排斥':d<0?'吸引':'平衡')+'　U / ε = '+f(U(r),3)];
}
function orbital(r){
 // Normalized 1s LCAO, sampled on the internuclear axis (atomic units).
 const S=exp(-r)*(1+r+r*r/3);
 return [[1,-1].map((sign,i)=>{
   const x=91+i*178,c=i?violet:aqua;
   function Y(u){
     const a=(u-x)/18;
     const psi=(exp(-abs(a+r/2))+sign*exp(-abs(a-r/2)))/sqrt(2*PI*(1+sign*S));
     return 122-235*psi**2;
   }
   return label(x,22,i?'反键 · 相减':'成键 · 相加',c)+seg(x-78,122,x+78,122)+
    seg(x,32,x,122,line,1,true)+curve(x-78,x+78,Y,c,true)+
    dot(x-r*9,122,3.8,gold)+dot(x+r*9,122,3.8,gold)+dot(x,Y(x),3,c)+label(x,145,i?'中点是节点':'中点密度非零');
 }).join(''),'1s 轨道重叠 S = '+f(S,3)];
}
function packet(s){
 const p=.5/s;
 return [[s,p].map((v,i)=>{
  const x=91+i*178,c=i?violet:aqua;
  const Y=u=>122-90*exp(-.5*((u-x)/(22*v))**2);
  return label(x,20,(i?'Δp':'Δx')+' = '+f(v),c)+seg(x-78,122,x+78,122)+curve(x-78,x+78,Y,c,true)+
   seg(x-22*v,68,x+22*v,68,c,2)+dot(x-22*v,68,3,c)+dot(x+22*v,68,3,c)+label(x,144,i?'动量偏差':'位置偏差');
 }).join(''),'Δx × Δp = 0.50　(ℏ = 1)'];
}
function oscillator(t,amp=.6){
 const period=2*PI*sqrt(918.076/.091)*.0241888;
 const q=amp*cos(2*PI*t/period),u=(q/amp)**2;
 const X=q=>180+120*q/amp,Y=q=>110-76*(q/amp)**2;
 return [seg(180,26,180,111,line,1,true)+seg(44,110,316,110)+curve(48,312,x=>Y((x-180)*amp/120),blue)+
  dot(X(q),Y(q),7,gold)+(abs(q/amp)>.05?arrow(X(q),Y(q)-11,-44*q/amp,0):'')+
  label(180,18,'q = '+f(q)+' a₀',gold)+seg(85,137,275,137,violet,8)+(u>.001?seg(85,137,85+190*u,137,aqua,8):'')+
  label(70,141,'势能',aqua,'end')+label(290,141,'动能',violet,'start'),'势能 '+f(u*100,0)+'%　动能 '+f((1-u)*100,0)+'%'];
}
function metro(beta,greedy=0){
 const p=greedy?0:exp(-4*beta);
 return [label(83,22,'翻转前')+label(275,22,'提议翻转')+
  series(6,i=>{const x=(i<3?45:237)+38*(i%3);return dot(x,54,16,'#172d44')+arrow(x,i===4?44:64,0,i===4?20:-20,i===4?gold:aqua)})+
  arrow(157,54,44,0,muted)+label(180,94,'ΔE = +4 J',gold)+seg(28,115,332,115,line,10)+
  (p?seg(28,115,28+304*p,115,aqua,10):'')+label(28,141,'0%')+label(332,141,'100%'),(greedy?'贪心规则':'Metropolis')+' · 接受概率 '+f(100*p,2)+'%'];
}
function storage(L,chi=8){
 const Y=a=>128-log2(a)*5.3,X=i=>30+18*i;
 return [seg(30,17,30,128)+seg(30,128,324,128)+
  [[n=>2**n,aqua,'完整态'],[n=>2*n*chi**2,violet,'MPS']].map(([g,c,name],i)=>
   curve(30,318,x=>Y(g(4+(x-30)/18)),c)+label(49,22+i*20,name+'  '+g(L).toLocaleString('en-US'),c,'start')+
   dot(X(L-4),Y(g(L)),4,c)).join('')+seg(X(L-4),14,X(L-4),128,muted,1,true)+
  series(5,i=>label(30+i*72,146,i*4+4))+label(342,146,'L'),'L = '+L+' · χ = '+chi+' · 纵轴为对数'];
}
function slope(q){
 const x=180+100*q,y=116-42*q*q;
 const dx=Math.min(40,165-abs(x-180),(y-4)/(.84*abs(q)||1));
 return [seg(20,116,340,116)+seg(180,30,180,116,line,1,true)+curve(35,325,u=>116-42*((u-180)/100)**2,aqua)+
  seg(x-dx,y+.84*q*dx,x+dx,y-.84*q*dx,violet,2.5)+dot(x,y,5,gold)+label(180,20,'V(q) = q² / 2',aqua)+
  (abs(q)>.001?arrow(x,132,-68*q,0):dot(x,132,3,gold))+label(330,134,'q →'),'斜率 '+f(q)+'　力 F = '+f(-q)];
}
function vortex(t,nu=.1){
 const a=exp(-2*nu*t);
 return [series(100,i=>{
  const col=i%10,row=Math.floor(i/10),x=(col+.5)*PI/5,y=(row+.5)*PI/5;
  const u=a*cos(x)*sin(y),v=-a*sin(x)*cos(y),xx=19+col*14,yy=14+row*14;
  return arrow(xx-u*6,yy+v*6,u*12,-v*12,sin(x)*sin(y)>0?aqua:violet);
 })+seg(182,122,340,122)+seg(182,30,182,122)+label(262,19,'速度振幅',blue)+
  curve(182,340,x=>122-90*exp(-2*nu*(x-182)*10/158),blue,true)+dot(182+t*15.8,122-90*a,4,gold)+label(182,143,'0')+label(330,143,'t = 10'),'振幅剩余 '+f(100*a,1)+'%　ν = '+Number(nu.toPrecision(3))];
}
function flight(dt){
 const dx=1.8*dt;
 return [seg(28,88,332,88,line,1,true)+series(11,i=>dot(28+800*i*dx,88,i===10?6:3.4,i===10?gold:aqua))+
 label(28,113,'起点',muted,'start')+label(28+8000*dx,66,'第 10 步',gold)+label(180,24,'vₓ = 1.8　·　每步前进 '+f(dx,4)),'10 步后 Δx = '+f(10*dx,3)];
}
function angle(theta,target=120,k=6){
 const a=theta*PI/360,b=target*PI/360;
 return [series(2,i=>{
  const s=i?-1:1,x=180+98*sin(a)*s,y=122-98*cos(a);
  return seg(180,122,180+132*sin(b)*s,122-132*cos(b),gold,1.5,true)+seg(180,122,x,y,blue,5)+dot(x,y,10,aqua);
 })+dot(180,122,13,blue)+label(180,23,f(theta,1)+'°',aqua)+label(180,62,'θ₀ = '+target+'°',gold),'角势能 ½ k (θ − θ₀)² = '+f(.5*k*(2*a-2*b)**2,4)];
}
function basis(m,lambda){
 const n=2*m+1,cell=126/n;
 const matrix=series(n,i=>{
   const y=14+i*cell;
   const square=(col,fill)=>'<rect x="'+(17+col*cell)+'" y="'+y+'" width="'+(cell*.86)+'" height="'+(cell*.86)+'" fill="'+fill+'"/>';
   return (i!==m?square(i,aqua):'')+(lambda&&i>0?square(i-1,violet):'')+(lambda&&i<n-1?square(i+1,violet):'');
 });
 return ['<rect x="16" y="13" width="128" height="128" stroke="'+line+'" fill="#071120"/>'+matrix+
  label(249,38,n+' × '+n+'  哈密顿矩阵','#daeafa')+
  dot(174,71,4,aqua)+label(187,75,'非零动能项',aqua,'start')+
  dot(174,99,4,violet)+label(187,103,'相邻耦合 = '+(-lambda/2),violet,'start')+
  label(249,133,'空格表示零'),'波数序号 −'+m+' 到 +'+m+'　共 '+n+' 个基函数'];
}
function iteration(i,res,done){
 const x=done?325:Math.min(325,Math.max(35,35-58*Math.log10(res||1)));
 return [label(64,34,'输入密度',aqua)+arrow(106,30,26,0)+label(180,34,'求解轨道',blue)+arrow(229,30,26,0)+label(295,34,'更新密度',violet)+
  path('M295 47 V61 H64 V51',line,1.5)+arrow(64,61,0,-15,muted)+
  label(180,92,i?(done?'已低于收敛阈值':'相邻轮次的密度差'):'点「单步」开始迭代')+
  seg(35,113,325,113,line,5)+series(6,k=>dot(35+58*k,113,3,muted))+
  label(35,138,'1')+label(151,138,'10⁻²')+label(325,138,'10⁻⁵',aqua)+
  (i?dot(x,113,6,done?aqua:gold):''),'第 '+i+' 轮　'+(i?(done?'已收敛':'残差 '+res.toExponential(1)):'等待计算')];
}
function budget(m,basis,method){
 const span=Math.max(abs(basis),abs(method),1e-10);
 return [seg(180,33,180,129,line,1,true)+label(64,20,'偏低 ←')+label(294,20,'→ 偏高')+
  [basis,method].map((v,i)=>{
    const x=180+143*v/span,y=65+i*56,c=i?violet:aqua;
    return label(180,y-13,(i?'方法项  ':'基组项  ')+(v>0?'+':'')+v.toExponential(2),c)+
     seg(37,y,323,y,line,2)+(v?seg(180,y,x,y,c,7):'')+dot(x,y,4,c);
  }).join('')+label(180,148,'两条共用当前刻度，中心为零'),'M = '+m+'　相对配对 CI(16) 的两项偏差'];
}
const demos={
 MD03:['粒子受力','靠近到什么距离，吸引会变成排斥？','粒子距离 r / σ',1,2.5,.01,1.4,pair,'橙点是势能，箭头只表示方向。把距离调到 1.12，再试 1.13。'],
 QM07:['轨道成键','两颗原子核之间，电子更容易出现在哪里？','核间距 R / a₀',.8,6,.05,2.5,orbital,'橙点是原子核。比较两个氢 1s 轨道组合后，沿键轴的电子密度。'],
 AIMD00:['分子振动','振动到哪里，粒子跑得最快？','时间 t / fs',0,15.266,.001,0,oscillator,'谐振子解析解。经过最低点时动能最大，转向时能量全是势能。'],
 MC01:['自旋翻转','升高温度，能量上升的提议更容易被接受吗？','逆温度 β',.05,1.5,.01,.5,metro,'一维铁磁链，取 J = kᵦ = 1。向左拖动升温，观察中间自旋翻转的接受概率。'],
 TN00:['量子态存储','多加两个格点，完整态的存储量变几倍？','格点数 L',4,20,1,8,storage,'每个格点有两种状态。比较完整态的 2ᴸ 和固定键维的 MPS 估算值 2Lχ²。'],
 ML02:['能量与力','从能量曲线，能看出力朝哪边吗？','位置 q',-1.4,1.4,.01,-.9,slope,'以谐势为例。紫线是切线，橙色箭头表示力。力等于势能对位置导数的负值。'],
 CFD00:['旋涡衰减','黏性怎样让旋涡慢下来？','时间 t',0,10,.01,2,vortex,'二维 Taylor–Green 涡的解析解。箭头越短，流速越小，速度振幅按 exp(−2νt) 衰减。'],
 QM01:['波包宽度','位置越确定，动量会怎样？','波包宽度 σ',.4,2.5,.01,1,packet,'最小不确定度高斯波包。两图峰值均缩放为 1，横线表示中心两侧各一个标准差。'],
 MD01:['匀速运动','走同样的步数，位移怎样随步长变化？','时间步长 Δt',.001,.02,.001,.005,flight,'每个点表示一次位置更新，只看 x 方向。'],
 MD13:['键角振动','偏离平衡角，势能怎样变化？','键角 θ / °',60,160,1,105,angle,'虚线是平衡位置。计算角势能时，先把角度差换成弧度。']
};
const keys=Object.keys(demos).slice(0,7);
const icons=[
 'M9 6a5 5 0 1 0 0 10a5 5 0 1 0 0-10M25 6a5 5 0 1 0 0 10a5 5 0 1 0 0-10M1 3h9m-6-3L1 3l3 3m19 14h9l-3-3m3 3-3 3',
 'M16 12C4-9-5 25 10 17L16 12C28-9 37 25 22 17Z M16 1v22',
 'M1 12h5l3-9 5 18 5-18 5 18 3-9h5',
 'M6 21V4l-4 4m4-4 4 4m6-4v17l-4-4m4 4 4-4m6 4V4l-4 4m4-4 4 4',
 'M1 8h7v7H1zm11 0h7v7h-7zm11 0h7v7h-7zM8 12h4m7 0h4',
 'M1 4Q16 37 31 4M13 22 31 8',
 'M16 13a3 3 0 0 1-2-5c7-5 14 7 5 12C5 27 1 3 16 2c7-1 11 3 13 7'
];
function figure(box,result){
 box.innerHTML='<svg role="img" aria-label="'+result[1]+'" viewBox="0 0 360 155">'+result[0]+'</svg><div class="model-result">'+result[1]+'</div>';
}
const href=key=>key.slice(0,-2)+'/chapter-'+key.slice(-2)+'.html';
function mount(root,key,home){
 const [,question,name,min,max,step,initial,render,note]=demos[key];
 root.className='model-view';
 root.innerHTML='<div class="model-chart"></div><div class="model-body"><h3>'+question+'</h3><label>'+name+'<output></output><input type="range" min="'+min+'" max="'+max+'" step="'+step+'" value="'+initial+'"></label><p>'+note+'</p><div class="model-footer"><button type="button" class="model-play"></button><button type="button" class="model-reset">复位</button>'+(home?'<a href="'+href(key)+'">'+key.slice(0,-2)+' '+key.slice(-2)+' · 进入实验 →</a>':'')+'</div></div>';
 const range=root.querySelector('input'),panel=root.firstChild,play=root.querySelector('.model-play');
 const draw=()=>{
   figure(panel,render(+range.value));
   root.querySelector('output').textContent=f(+range.value,(String(step).split('.')[1]||'').length);
 };
 let frame,last,phase;
 function pause(){
   cancelAnimationFrame(frame);frame=0;last=0;
   play.textContent='▶ 播放';play.setAttribute('aria-pressed','false');
 }
 function tick(now){
   if(!root.isConnected||!root.offsetWidth||document.hidden||root.getBoundingClientRect().bottom<0||root.getBoundingClientRect().top>innerHeight){pause();return}
   if(now-last>32){
     const timed=key==='AIMD00'||key==='CFD00';
     phase=(phase+Math.min(70,now-(last||now))/6500)%(timed?1:2);
     const next=min+(max-min)*(1-abs(phase-1));
     const old=range.value;range.value=next;
     if(range.value!==old)draw();
     last=now;
   }
   frame=requestAnimationFrame(tick);
 }
 play.onclick=()=>{
   if(frame){pause();return}
   phase=(+range.value-min)/(max-min);
   play.textContent='Ⅱ 暂停';play.setAttribute('aria-pressed','true');
   frame=requestAnimationFrame(tick);
 };
 root.querySelector('.model-reset').onclick=()=>{pause();range.value=initial;draw()};
 range.oninput=()=>{pause();draw()};
 pause();draw();
 return pause;
}
function gallery(){
 const anchor=document.getElementById('resources');
 if(!anchor||!document.querySelector('.portal .showcase'))return;
 const section=document.createElement('section');
 section.className='model-gallery';section.id='demos';
 section.innerHTML='<div class="bound"><div class="model-menu"><strong>动态演示</strong></div><div class="model-stage" id="mini-demo" hidden></div></div>';
 anchor.before(section);
 const menu=section.querySelector('.model-menu'),stage=menu.nextElementSibling;
 let stop,selected;
 keys.forEach((key,i)=>{
   const button=document.createElement('button');
   button.type='button';button.setAttribute('aria-expanded','false');button.setAttribute('aria-controls',stage.id);
   button.innerHTML='<svg viewBox="0 -1 33 26" aria-hidden="true">'+path(icons[i],['#50e2d3','#c2a3ff','#73b8ff','#ffb86b','#64d3ff','#ff97ac','#7ce4a1'][i],1.7)+'</svg>'+demos[key][0];
   menu.append(button);
   button.onclick=()=>{
     stop?.();
     selected?.setAttribute('aria-expanded','false');
     if(selected===button){selected=null;stage.hidden=true;return}
     selected=button;button.setAttribute('aria-expanded','true');
     stage.hidden=false;
     stop=mount(stage,key,true);
     if(stage.getBoundingClientRect().bottom>innerHeight)section.scrollIntoView({block:'start'});
   };
 });
}
function attach(panel,key){
 const value=id=>+document.getElementById(id).value;
 const metrics=document.querySelector('.lab .metrics');
 const observed=n=>parseFloat(metrics.querySelectorAll('.metric strong')[n]?.textContent);
 const reading=n=>metrics.querySelectorAll('.metric strong')[n]?.textContent||'';
 const sources={
  QM05:()=>[observed(0),value('lambda')],
  QM08:()=>[observed(0),observed(3)||0,Number(reading(3).includes('收敛'))],
  QM23:()=>{
    const parts=reading(3).match(/[+-]?[0-9.]+e[+-]?\d+/gi);
    return [Number(reading(0).split('=')[1]),Number(parts?.[0]),Number(parts?.[1])];
  },
  MD01:()=>[value('dt')],
  MD03:()=>[observed(0),reading(3).includes('排斥')?1:reading(3).includes('吸引')?-1:0,observed(2)],
  MD13:()=>[observed(1),value('temperature'),value('cutoff')],
  QM01:()=>[value('sigma')],
  QM07:()=>[observed(0)],
  AIMD00:()=>[observed(0),value('q0')],
  MC01:()=>[value('beta'),value('algo')],
  TN00:()=>[value('L'),value('chi')]
 };
 if(!sources[key]||!metrics)return;
 const plot=document.createElement('div');plot.className='model-chart linked-model';
 panel.querySelector('p').after(plot);
 const extra={
   QM05:[basis,'每次单步加入一对正负波数。紫色方块表示余弦势把相邻波数连起来。'],
   QM08:[iteration,'残差每向右移一格就缩小到原来的十分之一。低于 10⁻⁵ 时，本模型标记为已收敛。'],
   QM23:[budget,'青条看扩大基组的影响，紫条看同一基组下两种方法的差。']
 };
 if(!panel.querySelector('.method-note')&&key!=='MD01'){
    const info=document.createElement('div');info.className='method-note';panel.append(info);
 }
 const note=panel.querySelector('.method-note');
 if(note&&key!=='MD01')note.textContent=extra[key]?.[1]||demos[key][8];
 let last='',pending;
 function update(){
   pending=0;
   const args=sources[key]();
   if(!args.every(Number.isFinite)||last===args.join())return;
   last=args.join();const render=extra[key]?.[0]||demos[key][7];
   const result=render(...args);
   if(key==='MD03')result[1]=reading(3)+'　|F| = '+reading(2);
   figure(plot,result);
 }
 function schedule(){if(!pending)pending=setTimeout(update,65)}
 new MutationObserver(schedule).observe(metrics,{subtree:true,childList:true,characterData:true});
 document.querySelector('.lab').addEventListener('input',schedule);update();
}
function sample(root,id){
 const key=({verlet:'MD01',angle:'MD13',qm01:'QM01',qm07:'QM07',gradient:'ML02',vortex:'CFD00',mps:'TN00',ising:'MC01',bond:'AIMD00'})[id];
 if(!key)return;
 const box=document.createElement('details');box.className='model-sample';
 box.innerHTML='<summary>动态图解 · '+demos[key][0]+'<small>独立模型，不改动输入文件</small></summary><div></div>';
 root.querySelector('.lib-tabs').before(box);
 let stop;
 box.ontoggle=()=>{if(box.open&&!stop)stop=mount(box.lastChild,key,false);else stop?.()};
}
// Moving across a cover previews a specific parameter. Touch users have
// the equivalent, labeled controls in the demo strip.
for(const cover of document.querySelectorAll('.tile .art')){
 const key=keys.find(k=>k.slice(0,-2)===cover.querySelector('canvas')?.dataset.lab);
 if(!key)continue;
 const [,,title,min,max,step,,render]=demos[key];
 const preview=document.createElement('div');preview.className='cover-preview';preview.setAttribute('aria-hidden','true');
 cover.append(preview);
 let frame;
 cover.addEventListener('pointermove',e=>{
   if(e.pointerType!=='mouse'||cover.clientWidth<290||matchMedia('(prefers-reduced-motion: reduce)').matches)return;
   cancelAnimationFrame(frame);
   frame=requestAnimationFrame(()=>{
     const box=cover.getBoundingClientRect();
     const p=Math.min(1,Math.max(0,(e.clientX-box.left)/box.width));
     const val=Math.min(max,min+Math.round(p*(max-min)/step)*step);
     const [svg]=render(val);
     preview.innerHTML='<svg viewBox="0 0 360 155">'+svg+'</svg><div>'+title+'　'+f(val,step===1?0:2)+'</div>';
     preview.classList.add('open');
   });
 });
 cover.addEventListener('pointerleave',()=>{cancelAnimationFrame(frame);preview.classList.remove('open')});
}
window.chemExplore={attach,sample};
gallery();
})();

