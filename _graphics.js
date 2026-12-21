// Plot styling and inspection only. Domains and curves come from the lesson engines.
(()=>{
'use strict';
const charts=new WeakMap(),sizes=new WeakMap(),hint=document.createElement('div');
hint.className='plot-hint';hint.hidden=true;
const digits=(x,n=4)=>Number.isFinite(x)?Number(x.toPrecision(n)).toString():'—';
function ticks(low,high,count,integer=false){
 const raw=(high-low)/count;
 if(!Number.isFinite(raw)||raw<=0)return [];
 const power=10**Math.floor(Math.log10(raw));
 const step=Math.max(integer?1:0,power*([1,2,2.5,5,10].find(x=>x>=raw/power)||10));
 const a=Math.ceil(low/step-1e-9),b=Math.floor(high/step+1e-9);
 return Array.from({length:Math.max(0,Math.min(24,b-a+1))},(_,i)=>+(step*(a+i)).toPrecision(12));
}
function tickLabels(values){
 for(let n=3;n<=12;n++){
   const labels=values.map(x=>x!==0&&(Math.abs(x)<.001||Math.abs(x)>=1e5)?x.toExponential(n-1):digits(x,n));
   if(new Set(labels).size===labels.length)return labels;
 }
 return values.map(String);
}
let lensActive=false;
const lens=document.createElement('canvas');
lens.width=336;lens.height=256;lens.className='graph-lens';lens.hidden=true;
function magnify(cv,e){
 const parent=cv.closest('dialog')||document.body;
 if(lens.parentNode!==parent)parent.append(lens);
 const b=cv.getBoundingClientRect(),x=(e.clientX-b.left)/b.width,y=(e.clientY-b.top)/b.height;
 const w=84*cv.width/b.width,h=64*cv.height/b.height,ctx=lens.getContext('2d');
 ctx.fillStyle='#081424';ctx.fillRect(0,0,336,256);
 ctx.drawImage(cv,x*cv.width-w/2,y*cv.height-h/2,w,h,0,0,336,256);
 ctx.strokeStyle='#ffffffa6';ctx.lineWidth=2;ctx.beginPath();ctx.arc(168,128,8,0,Math.PI*2);ctx.stroke();
 lens.hidden=false;
 lens.style.left=Math.max(4,Math.min(innerWidth-176,e.clientX>innerWidth/2?e.clientX-195:e.clientX+22))+'px';
 lens.style.top=Math.max(8,Math.min(innerHeight-144,e.clientY-69))+'px';
}
let hoverFrame=0;
function track(cv,e){
 cancelAnimationFrame(hoverFrame);
 inspect(cv,e);
 let then=performance.now();
 function refresh(now){
   if((lens.hidden&&hint.hidden)||!cv.isConnected||document.hidden)return;
   if(now-then>=90){inspect(cv,e);then=now}
   hoverFrame=requestAnimationFrame(refresh);
 }
 if(!lens.hidden||!hint.hidden)hoverFrame=requestAnimationFrame(refresh);
}
function setup(cv){
 if(charts.has(cv))return;
 charts.set(cv,[]);
 cv.addEventListener('pointermove',e=>track(cv,e));
 cv.addEventListener('pointerdown',e=>track(cv,e));
 for(const name of ['pointerleave','pointercancel','pointerup'])cv.addEventListener(name,e=>{
   if(name!=='pointerup'||e.pointerType!=='mouse')lens.hidden=hint.hidden=true;
 });
}
function inspect(cv,e){
 if(lensActive){magnify(cv,e);return}
 const b=cv.getBoundingClientRect();
 const pos=new DOMPoint((e.clientX-b.left)*cv.width/b.width,(e.clientY-b.top)*cv.height/b.height);
 let closest=null,dist=Infinity;
 for(const panel of charts.get(cv)||[]){
   const {inverse,L,T,R,B,X,Y,series}=panel;
   const {x,y}=pos.matrixTransform(inverse);
   if(x<L-6||x>R+6||y<T-6||y>B+6)continue;
   for(const s of series){
     if(!s.x||!s.y)continue;
     for(let i=0;i<s.x.length;i++){
       const u=X(s.x[i]),v=Y(s.y[i]);
       if(!Number.isFinite(u+v)||u<L-1||u>R+1||v<T-1||v>B+1)continue;
       const d=(u-x)**2+(v-y)**2;
       if(d<dist){dist=d;closest={s,i,u,v,panel}}
     }
   }
 }
 if(!closest){hint.hidden=true;return}
 const {s,i,u,v,panel}=closest;
 const point=new DOMPoint(u,v).matrixTransform(panel.forward);
 const px=b.left+point.x*b.width/cv.width,py=b.top+point.y*b.height/cv.height;
 const legend=s.label||'采样点';
 const text=legend+'\n'+(panel.xlabel||'x')+'  '+digits(s.x[i],6)+'　y  '+digits(s.y[i],6)+(s.bars?' ± '+digits(s.bars[i],4):'');
 hint.textContent=text;
 hint.style.setProperty('--ink',s.color||'#51e4d8');
 const parent=cv.closest('dialog')||document.body;
 if(hint.parentNode!==parent)parent.append(hint);
 hint.hidden=false;
 const left=Math.max(6,Math.min(innerWidth-hint.offsetWidth-7,px+15)),top=py>hint.offsetHeight+28?py-hint.offsetHeight-14:py+12;
 hint.style.left=left+'px';hint.style.top=top+'px';
 hint.style.setProperty('--x',px-left+'px');hint.style.setProperty('--y',py-top+'px');
}
function start(cv){
 setup(cv);charts.set(cv,[]);cv.classList.remove('probe-plot');
}
function paint(cv,draw){
 if(!sizes.has(cv)){
   const w=cv.width,h=cv.height;
   const ratio=document.body.dataset.chapter==='22'?1:Math.min(2,Math.max(1.5,devicePixelRatio));
   sizes.set(cv,[w,h]);
   cv.width=Math.round(w*ratio);cv.height=Math.round(h*ratio);
 }
 const [w,h]=sizes.get(cv),c=cv.getContext('2d');
 start(cv);
 c.save();c.setTransform(cv.width/w,0,0,cv.height/h,0,0);
 try{draw(c,w,h)}finally{c.restore()}
}
function plot(ctx,W,H,pad,series,opt,bounds){
 const cv=ctx.canvas;
 const {x0,x1,y0,y1,X,Y}=bounds,L=pad.l,T=pad.t,R=W-pad.r,B=H-pad.b;
 if(!(R>L&&B>T&&x1>x0&&y1>y0)||!Number.isFinite(x0+x1+y0+y1))return bounds;
 const forward=ctx.getTransform();
 setup(cv);
 const panels=charts.get(cv);
 panels.push({L,T,R,B,X,Y,forward,inverse:forward.inverse(),series,xlabel:opt.xlabel});
 if(panels.length>30)panels.shift();
 if(series.some(s=>s.x?.length))cv.classList.add('probe-plot');
 const large=W>=680,fs=large?16:12,wide=R-L>345;
 ctx.save();
 ctx.textAlign='right';ctx.textBaseline='middle';ctx.font=(large?13:11)+'px Consolas,monospace';
 const gradient=ctx.createLinearGradient(0,T,0,B);
 gradient.addColorStop(0,'#0d2137');gradient.addColorStop(1,'#081424');
 ctx.fillStyle=gradient;ctx.fillRect(L,T,R-L,B-T);
 function grid(x,y,u,v,major){
   ctx.beginPath();ctx.moveTo(x,y);ctx.lineTo(u,v);ctx.lineWidth=major?1.4:1;
   ctx.strokeStyle=major?'#46617e':'#253b52';ctx.stroke();
 }
 const rows=B-T>225?6:3,cols=wide?7:4;
 const yt=ticks(y0,y1,rows),xt=ticks(x0,x1,cols,opt.integer);
 const ylabels=tickLabels(yt),xlabels=tickLabels(xt);
 yt.forEach((v,i)=>{
   const y=Y(v);
   grid(L,y,R,y,false);
   if(L>=28&&B-T>77){
     ctx.fillStyle='#a6bdd6';ctx.fillText(ylabels[i],L-5,Math.max(T+5,Math.min(B-5,y)),L-7);
   }
 });
 xt.forEach((v,i)=>{
   const x=X(v);grid(x,T,x,B,false);
   if(pad.b>=14&&R-L>165&&(!opt.xlabel||opt.axisCaption)){
     ctx.fillStyle='#a6bdd6';ctx.textAlign=x-L<18?'left':R-x<18?'right':'center';
     ctx.fillText(xlabels[i],x,B+pad.b*.5,(R-L)/cols*.86);
   }
 });
 if(opt.axisCaption){
   ctx.textAlign='left';ctx.fillStyle='#cde6f7';ctx.fillText(opt.xlabel,L+5,T+11);
 }else if(opt.xlabel){
   ctx.textAlign='center';ctx.fillStyle='#b7cde1';ctx.fillText(opt.xlabel,(L+R)/2,H-8,R-L);
 }
 if(opt.zeroLine!==false&&y0<0&&y1>0)grid(L,Y(0),R,Y(0),true);
 ctx.save();ctx.beginPath();ctx.rect(L-1,T-1,R-L+2,B-T+2);ctx.clip();
 for(const s of series){
   if(!s.x?.length||!s.y?.length)continue;
   const color=s.color||'#65dfdc';
   ctx.strokeStyle=color;ctx.lineWidth=(s.w||2)*(large?1.25:1);ctx.lineJoin='round';ctx.lineCap='round';
   ctx.setLineDash(s.dash||[]);
   ctx.beginPath();let active=false;
   for(let i=0;i<s.x.length;i++){
      const x=X(s.x[i]),y=Y(s.y[i]);
      if(!Number.isFinite(x+y)){active=false;continue}
      if(active)ctx.lineTo(x,y);else ctx.moveTo(x,y);
      active=true;
   }
   ctx.stroke();ctx.setLineDash([]);
   if(s.fill&&active){
     ctx.lineTo(X(s.x.at(-1)),B);ctx.lineTo(X(s.x[0]),B);ctx.closePath();
     ctx.globalAlpha=.13;ctx.fillStyle=color;ctx.fill();ctx.globalAlpha=1;
   }
   if(s.bars){
     ctx.lineWidth=1.4;ctx.beginPath();
     for(let i=0;i<s.x.length;i++){
       const x=X(s.x[i]),a=Y(s.y[i]+s.bars[i]),b=Y(s.y[i]-s.bars[i]);
       ctx.moveTo(x,a);ctx.lineTo(x,b);
       for(const y of [a,b]){ctx.moveTo(x-3,y);ctx.lineTo(x+3,y)}
     }
     ctx.stroke();
   }
   if(s.x.length===1){ctx.beginPath();ctx.arc(X(s.x[0]),Y(s.y[0]),3.3,0,7);ctx.fillStyle=color;ctx.fill()}
 }
 ctx.restore();
 const labels=series.filter(s=>s.label);
 if(labels.length){
   const font=Math.max(10,Math.min(fs,Math.floor((B-T-8)/labels.length)-4));
   ctx.font='500 '+font+'px "Segoe UI","Microsoft YaHei",sans-serif';
   ctx.textBaseline='middle';ctx.textAlign='right';
   labels.forEach((s,i)=>{
     const y=T+6+(i+.5)*(font+5),width=Math.min(ctx.measureText(s.label).width,(R-L)*.74);
     if(y>B-2)return;
     ctx.fillStyle='#071321d9';ctx.fillRect(R-34-width,y-font*.68,width+33,font+5);
     ctx.fillStyle=s.color;ctx.fillText(s.label,R-8,y,width+.2);
     ctx.strokeStyle=s.color;ctx.lineWidth=2.5;ctx.setLineDash(s.dash||[]);ctx.beginPath();ctx.moveTo(R-29-width,y);ctx.lineTo(R-14-width,y);ctx.stroke();
   });
 }
 ctx.restore();
 return bounds;
}
function mdChart(ctx,r,series,lj=false){
 const W=r.width,H=r.height,pad={l:45,t:15,r:12,b:24};
 start(ctx.canvas);
 const curves=series.map(([label,y,color,x])=>({label,y,color,x:x||y.map((_,i)=>i+1)}));
 const all=curves.flatMap(s=>s.y).filter(Number.isFinite);
 if(!all.length)return;
 const lo=Math.min(...all),high=Math.max(...all),d=high===lo?Math.max(.1,Math.abs(high)*.04):Math.max(1e-12,(high-lo)*.1);
 const x0=lj?.95:1,x1=lj?3:Math.max(2,curves[0].x.length),y0=lj?-1.2:lo-d,y1=lj?3:high+d;
 const X=x=>pad.l+(x-x0)/(x1-x0)*(W-pad.l-pad.r),Y=y=>pad.t+(y1-y)/(y1-y0)*(H-pad.t-pad.b);
 plot(ctx,W,H,pad,curves,{xlabel:lj?'r / σ':'样本序号',axisCaption:true,integer:!lj},{X,Y,x0,x1,y0,y1});
 return {X,Y};
}
function lj(ctx,r,dist){
 const x=Array.from({length:301},(_,i)=>.95+i*2.05/300),energy=x=>4*(x**-12-x**-6);
 const {X,Y}=mdChart(ctx,r,[['U / ε',x.map(energy),'#62e4db',x]],true);
 ctx.save();ctx.strokeStyle='#ffcc82';ctx.setLineDash([4,4]);ctx.beginPath();
 const minimum=X(2**(1/6));ctx.moveTo(minimum,20);ctx.lineTo(minimum,Y(-1));ctx.stroke();
 ctx.fillStyle='#ffd08a';ctx.font='12px system-ui';ctx.fillText('rₘ',minimum+5,32);
 if(dist>=.95&&dist<=3&&energy(dist)<=3){ctx.fillStyle='#ffae62';ctx.beginPath();ctx.arc(X(dist),Y(energy(dist)),5,0,7);ctx.fill()}
 ctx.restore();
}
function install(lab,key,t){
 const tools=lab.querySelector('.toolbar'),zoom=tools.querySelector('.zoom-lab');
 const save=document.createElement('button');save.className='graph-save';save.type='button';
 save.textContent=t('存图','PNG');save.title=t('将两张图和读数保存为 PNG','Save plots and values');
 save.onclick=()=>{
   const canvases=[...lab.querySelectorAll('canvas')].filter(c=>c.width&&c.offsetWidth);
   if(!canvases.length)return;
   const out=document.createElement('canvas'),ctx=out.getContext('2d');
   const width=1440,margin=40,heights=canvases.map(c=>Math.round(width*c.height/c.width));
   const values=[...lab.querySelectorAll('.metric')].map(m=>m.querySelector('span').textContent+'   '+m.querySelector('strong').textContent);
   const lines=[];
   ctx.font='24px "Microsoft YaHei",sans-serif';
   for(const text of values){
     let row='';
     for(const ch of text){if(ctx.measureText(row+ch).width>width){lines.push(row);row=''} row+=ch}
     lines.push(row);
   }
   out.width=width+2*margin;out.height=138+heights.reduce((n,h)=>n+h+24,0)+lines.length*40;
   ctx.fillStyle='#081424';ctx.fillRect(0,0,out.width,out.height);ctx.fillStyle='#7de6d6';
   ctx.font='bold 33px "Microsoft YaHei",sans-serif';
   ctx.fillText('ChemLab   /   '+key+'   '+document.getElementById('chapterTitle').textContent,margin,62,width);
   let y=98;
   canvases.forEach((c,i)=>{ctx.drawImage(c,margin,y,width,heights[i]);y+=heights[i]+24});
   ctx.fillStyle='#e0ebfb';ctx.font='24px "Microsoft YaHei",sans-serif';
   for(const row of lines){ctx.fillText(row,margin,y+23);y+=40}
   out.toBlob(blob=>{
     const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download='ChemLab-'+key+'.png';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),4000);
   });
 };
 zoom.after(save);
 const glass=document.createElement('button');
 glass.className='graph-glass';glass.textContent=t('局部放大','Lens');
 glass.setAttribute('aria-pressed','false');
 for(const canvas of lab.querySelectorAll('canvas'))setup(canvas);
 glass.onclick=()=>{
   lens.hidden=hint.hidden=true;lensActive=!lensActive;
   glass.setAttribute('aria-pressed',lensActive);
   lab.classList.toggle('use-lens',lensActive);
 };
 save.after(glass);
 lab.closest('.chapter-layout').querySelector('.focus-lab').addEventListener('close',()=>{if(lensActive)glass.click()});
 window.addEventListener('scroll',()=>lens.hidden=hint.hidden=true,true);
 window.addEventListener('resize',()=>lens.hidden=hint.hidden=true);
 document.addEventListener('close',()=>lens.hidden=hint.hidden=true,true);
 const model=({MD12:'ethanol',MD13:'water',MD14:'cyclohexane',MD15:'salt',MD25:'salt',MD26:'salt',MD36:'water',QM05:'benzene',QM06:'2p',QM14:'methane',QM16:'water',QM18:'water',QM22:'water',AIMD13:'2p',AIMD14:'water',AIMD15:'salt'})[key];
 if(model){
  const a=document.createElement('a');a.className='model-jump';
  a.href='../models.html#'+model;
  a.textContent=t(({MD13:'测量水分子的键角',MD14:'旋转查看椅式构象',QM06:'查看 2p 和 3d 轨道',AIMD13:'旋转查看 2p 轨道'})[key]||'查看相关三维结构','Explore in 3D')+'　↗';
  document.querySelector('.learn-first').append(a);
 }
}
function atom(c,x,y,r,color){
 const g=c.createRadialGradient(x-r*.33,y-r*.42,r*.02,x-r*.14,y-r*.18,r*1.21);
 g.addColorStop(0,'#fff');g.addColorStop(.2,color);g.addColorStop(.48,color);g.addColorStop(1,'#0e2841');
 c.fillStyle=g;c.fill();c.lineWidth=.8;c.strokeStyle=color;c.stroke();
}
window.chemGraphics={plot,paint,mdChart,lj,install,atom};
})();

