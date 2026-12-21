// Standalone course viewer, also works when opened from an unpacked zip.
(() => {
const groups=window.chemCatalog.practice;
const rows=groups.flatMap(g=>g.rows);
const key=new URLSearchParams(location.search).get('unit');
const item=rows.find(r=>r.key===key)||rows[0];
const group=groups.find(g=>g.rows.includes(item)),units=groups.filter(g=>g.id===item.id);
const list=units.flatMap(g=>g.rows),i=list.indexOf(item);
const {sources}=window.practiceModels;
const {lead,law,how,control,labels,fn,challenge,pass,hint,result,refs,kind}=window.practiceModels.units[item.key];
const [variable,unit,lo,hi,step,initial]=control;
const ind=item.id==='IND';
const theme=ind?'工业流程':'跨尺度衔接课';
const $=s=>document.querySelector(s);
const storeKey=r=>'chem-check-v1-'+r.key;
const read=r=>{try{return JSON.parse(localStorage.getItem(storeKey(r)))}catch{return null}};
let record=read(item),volatile=false;
let x=record?.input??initial;
const link=(r,word)=>'<a href="'+r.url+'">'+word+'</a>';
const advance=list[i+1]||(!ind?rows.find(r=>r.key==='IND00'):null);
const next=advance?link(advance,advance.title+' →'):'<a href="index.html#scale-4-0">回到工业流程 →</a>';
const app=item.ref.includes('software.html');
const refText=app?'软件操作与对照':item.ref.includes('practice.html')?'关联实操':'关联实验';
const jump=app?window.chemIndustry.cases.find(c=>c.id===new URLSearchParams(item.ref.split('?')[1]).get('case')).title:item.ref.startsWith('practice')?rows.find(r=>r.url===item.ref).title:window.chemCatalog.syllabus[item.ref.split('/')[0]].titles[+item.ref.match(/chapter-(\d+)/)[1]];
document.title=item.key+' · '+item.title+' · ChemLab';
try{localStorage.setItem('chem-recent',JSON.stringify({url:item.url}))}catch{}
$('.studio-practice').innerHTML=`
<div class="practice-nav"><a href="index.html#course-${item.key}">← 回到图谱</a><span>${theme}　${i+1} / ${list.length}</span>
<button class="keep"></button>${i?link(list[i-1],'上一节'):''}${advance?link(advance,'下一节 →'):''}</div>
<div class="p-head"><div><small>${item.key}　/　${group.stage.name}</small><h1>${item.title}</h1></div>
<select aria-label="选择实操课">${groups.map(g=>'<optgroup label="'+g.stage.name+'">'+g.rows.map(r=>'<option value="'+r.url+'" '+(r===item?'selected':'')+'>'+r.key+'  '+r.title+'</option>').join('')+'</optgroup>').join('')}</select></div>
<nav class="practice-track" aria-label="阶段进度">${units.map(g=>'<div class="'+(g===group?'current':'')+'"><a href="'+g.rows[0].url+'">'+g.stage.name+'</a><div>'+g.rows.map(r=>'<a data-id="'+r.key+'" title="'+r.title+'" aria-label="'+r.key+' '+r.title+'" href="'+r.url+'" '+(r===item?'aria-current="step"':'')+'>'+r.num+'</a>').join('')+'</div></div>').join('')}</nav>
<div class="practice-grid">
<section class="p-explain"><h2>${lead}</h2><div class="p-law">${law}</div><p>${how}</p>
<div class="p-more">${refText}　<a class="related" href="${item.ref}">${jump} ↗</a></div>
<details><summary>公式与模型参考</summary>${refs.map(ref=>'<a href="'+sources[ref][1]+'" target="_blank" rel="noopener">'+sources[ref][0]+' ↗</a>').join('')}</details></section>
<section class="p-plot">
<div class="p-metrics"></div><div class="p-figure"></div>
<label for="adjust">${variable} <output></output></label>
<div class="p-knob"><button aria-label="减小参数">−</button><input id="adjust" type="range" min="${lo}" max="${hi}" step="${step}" value="${x}"><button aria-label="增大参数">+</button></div>
<div class="p-actions"><span>${lo} – ${hi} ${unit}</span><button class="p-reset">恢复初值</button><button class="p-csv">导出数据 ↓</button></div>
</section>
<section class="p-check"><b>动手验收</b><h2>${challenge}</h2><div class="p-buttons"><button class="p-verify">检查读数</button><button class="p-hint">提示</button></div><div class="p-feedback" role="status"></div></section>
</div>`;
$('.p-head select').onchange=e=>location.href=e.target.value;
const toggle=$('.keep');
function bookmarks(){try{return JSON.parse(localStorage.getItem('chem-saved'))||[]}catch{return []}}
function updateBookmark(){
 const saved=bookmarks().includes(item.url);
 toggle.textContent=saved?'已收藏':'收藏';
 toggle.setAttribute('aria-pressed',saved);
}
toggle.onclick=()=>{
 const saved=new Set(bookmarks());
 if(saved.has(item.url))saved.delete(item.url);else saved.add(item.url);
 try{localStorage.setItem('chem-saved',JSON.stringify([...saved]));updateBookmark()}catch{toggle.textContent='无法保存'}
};
updateBookmark();
const slider=$('#adjust'),feedback=$('.p-feedback');
const fmt=v=>Math.abs(v)<1e-10?'0':String(+v.toPrecision(5));
const colors=['#5ce5d1','#ffb573'];
const points=Array.from({length:Math.round((hi-lo)/step)+1},(_,j)=>{
 const p=+(lo+j*step).toFixed(7);
 return [p,...fn(p)];
});
const series=kind==='first'?1:labels.length;
const data=points.flatMap(p=>p.slice(1,series+1));
const min=Math.min(0,...data),max=Math.max(0,...data);
function figure(){
 const w=Math.max(260,Math.round($('.p-figure').clientWidth)),h=w>520?285:220;
 const left=51,right=w-20,bottom=h-34;
 const X=p=>left+(p-lo)*(right-left)/(hi-lo),Y=v=>bottom-(v-min)*(bottom-16)/(max-min);
 const line=(x1,y1,x2,y2,stroke,dash='')=>'<line x1="'+x1+'" y1="'+y1+'" x2="'+x2+'" y2="'+y2+'" stroke="'+stroke+'" stroke-dasharray="'+dash+'"/>';
 const text=(x,y,s,a='middle')=>'<text x="'+x+'" y="'+y+'" text-anchor="'+a+'">'+s+'</text>';
 let svg='<svg viewBox="0 0 '+w+' '+h+'" role="img" aria-label="'+variable+'与'+labels.slice(0,series).join('、')+'的关系">';
 for(let i=0;i<=4;i++){
   const v=min+(max-min)*i/4;
   svg+=line(left,Y(v),right,Y(v),'#253e56')+text(left-8,Y(v)+4,+v.toPrecision(3),'end');
 }
 svg+=line(left,Y(0),right,Y(0),'#44607b');
 const ticks=kind==='bars'?points.map(p=>p[0]):Array.from({length:5},(_,j)=>lo+j*(hi-lo)/4);
 const barWidth=Math.min((right-left)/points.length*.25,24);
 const bx=p=>left+(points.findIndex(v=>v[0]===p)+.5)*(right-left)/points.length;
 for(const t of ticks)svg+=text(kind==='bars'?bx(t):X(t),bottom+20,fmt(t));
 for(let k=0;k<series;k++){
   if(kind==='bars'){
     for(const p of points)svg+='<rect x="'+(bx(p[0])+(k-1)*barWidth)+'" y="'+Y(p[k+1])+'" width="'+(barWidth-1)+'" height="'+(Y(0)-Y(p[k+1]))+'" fill="'+colors[k]+'" opacity="'+(p[0]===x?1:.33)+'" rx="2"/>';
   }else{
     svg+='<polyline points="'+points.map(p=>X(p[0])+','+Y(p[k+1])).join(' ')+'" stroke-width="2.6" stroke="'+colors[k]+'" fill="none"/>';
   }
 }
 if(kind!=='bars'){
   svg+=line(X(x),16,X(x),bottom,'#b4c3d6','4 5');
   fn(x).slice(0,series).forEach((v,j)=>svg+='<circle cx="'+X(x)+'" cy="'+Y(v)+'" r="5" stroke="white" stroke-width="1.5" fill="'+colors[j]+'"/>');
 }
 $('.p-figure').innerHTML=svg+'</svg>';
}
function refresh(){
 for(const a of document.querySelectorAll('[data-id]')){
   const it=list.find(r=>r.key===a.dataset.id);
   a.classList.toggle('done',!!(item===it?record:read(it)));
 }
 const ok=record&&record.input===x;
 $('.p-check').classList.toggle('is-ok',!!ok);
 $('.p-verify').textContent=ok?'重做':record?'更新验收':'检查读数';
 feedback.textContent='';
 if(ok){
   feedback.innerHTML='<strong>✓ 已通过</strong> '+result+'<div>'+next+'</div>';
 }else if(record){
   const restore=document.createElement('button');restore.textContent='恢复通过时的读数';
   restore.onclick=()=>set(record.input);
   feedback.append(restore);
 }
 if(volatile)feedback.append(' 浏览器存储不可用，记录仅在本页有效。');
}
function set(v){
 slider.value=v;x=+slider.value;
 $('output').textContent=fmt(x)+' '+unit;
 $('.p-metrics').innerHTML=fn(x).map((v,j)=>'<div><small style="color:'+colors[j]+'">'+labels[j]+'</small><b>'+fmt(v)+'</b></div>').join('');
 const related=$('.related');
 if(item.key==='IND05')related.href=item.ref+'&fromT='+x;
 if(item.key==='IND07')related.href=item.ref+'&alpha='+x;
 figure();refresh();
}
$('.p-verify').onclick=()=>{
 const values=fn(x);
 if(record&&record.input===x)record=null;
 else if(!pass(x,values)){feedback.textContent='还没达到目标。'+hint;return}
 else record={input:x,values:[{name:variable,value:x+' '+unit},...values.map((v,j)=>({name:labels[j],value:fmt(v)}))]};
 try{localStorage.setItem(storeKey(item),JSON.stringify(record));volatile=false}catch{volatile=true}
 refresh();
};
$('.p-hint').onclick=()=>{if(record&&record.input===x)refresh();else feedback.textContent=hint};
$('.p-reset').onclick=()=>set(initial);
$('.p-csv').onclick=()=>{
 const csv=[[variable+' '+unit,...labels],...points].map(row=>row.join(',')).join('\r\n');
 const a=document.createElement('a');a.href=URL.createObjectURL(new Blob(['\ufeff',csv],{type:'text/csv;charset=utf-8'}));a.download=item.key+'.csv';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),3000);
};
slider.oninput=()=>set(slider.value);
$('.p-knob button').onclick=()=>set(x-step);
$('.p-knob button:last-child').onclick=()=>set(x+step);
set(x);
window.addEventListener('resize',figure);
window.addEventListener('pageshow',()=>{updateBookmark();refresh()});
})();
