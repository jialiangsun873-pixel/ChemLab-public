(() => {
'use strict';
const {list,pair,checked}=window.chemExamples,q=window.chemQM,{labs}=window.chemCatalog;
const $=s=>document.querySelector(s),pad=n=>String(n).padStart(2,'0');
const p=new URLSearchParams(location.search);
const models=q.cases.map(([title,why],n)=>{
 const s=q.initial(n);
 const tools=q.engines(s).map(pkg=>{
   const state={...s,pkg};
   return {name:q.packages[pkg][0].replace(/ [0-9.]+$/,''),url:q.manual(state),files:{[q.filename(state)]:q.writers(state)},run:q.command(state),read:q.output(state)};
 });
 return {id:'qm'+pad(n),title,why,chapters:{QM:[n]},tools,qm:n};
});
const industrial=window.chemIndustry.cases;
const qmPractice=list.filter(e=>e.chapters.QM);
const lab=$('#subject'),program=$('#program'),topics=$('#lessonpick'),nav=$('#case-list'),sample=$('#sample');
function options(el,rows,key){
 el.replaceChildren(...rows.map(([value,title])=>new Option(title,value)));
 if(rows.some(([v])=>v===key))el.value=key;
}
options(lab,[['all','全部实验室'],['IND','工业流程与设备'],...Object.entries(labs).map(([id,v])=>[id,id+' · '+v[0]])],Object.hasOwn(labs,p.get('lab'))||['IND','all'].includes(p.get('lab'))?p.get('lab'):'MD');
let current,active,file,distance=1.50;
function entries(){
 if(lab.value==='IND')return industrial;
 if(lab.value==='QM')return [models[22],...qmPractice,...models.filter(m=>m.qm!==22)];
 return lab.value==='all'?[...list,...models,...industrial]:list.filter(e=>e.chapters[lab.value]);
}
function refresh(id,software){
 const pool=entries(),names=[...new Set(pool.flatMap(e=>e.tools.map(t=>t.name)))].sort((a,b)=>a.localeCompare(b));
 options(program,[['','全部软件'],...names.map(k=>[k,k])],software);
 const visible=pool.filter(e=>!program.value||e.tools.some(t=>t.name===program.value));
 current=visible.find(e=>e.id===id)||visible[0];
 options(topics,visible.map(e=>[e.id,e.title]),current.id);
 $('#total').textContent=visible.length+' 个实验';
 nav.replaceChildren(...visible.map(e=>{
   const a=document.createElement('button');a.type='button';a.dataset.id=e.id;
   const summary=e.tools.map(t=>t.name);
   a.innerHTML='<strong>'+e.title+'</strong><small>'+(program.value||summary.slice(0,3).join(' · ')+(summary.length>3?' …':''))+'</small>';
   a.onclick=()=>show(e);return a;
 }));
 show(current);
}
function show(e){
 current=e;topics.value=e.id;
 nav.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.dataset.id===e.id));
 const selected=nav.querySelector('[aria-pressed=true]');
 if(selected)nav.scrollTop=Math.max(0,selected.offsetTop-nav.clientHeight/2);
 const initial=e.tools.find(t=>t.name===program.value)||e.tools[0];
 active=initial.name;
 if(e.industrial){window.chemIndustry.mount(sample,e,active,name=>refresh(e.id,name));return}
 const id=lab.value==='all'?Object.keys(e.chapters)[0]:lab.value;
 const ns=e.chapters[id],from=Number(p.get('chapter')??-1);
 const n=ns.includes(from)?from:ns[0];
 const refs='<a href="'+id+'/chapter-'+pad(n)+'.html">'+id+' '+pad(n)+' · '+window.chemCatalog.syllabus[id].titles[n]+' ↗</a>';
 const more=e.qm!==undefined?'<a href="QM/topic-methods.html?chapter='+pad(n)+'">调整方法与基组 ↗</a>':'';
 sample.innerHTML='<header><h2>'+e.title+'</h2><div class="sample-ref">'+refs+more+'</div></header><p>'+e.why+'</p>'+
 (e.id==='pair'?'<div class="lib-pair"><div id="diagram"></div><div><label>粒子距离 r / σ　<output></output><input aria-label="粒子距离" id="separation" type="range" min="1" max="2.4" step="0.01"></label><div class="distances">'+[1,1.12,1.13,1.5].map(r=>'<button value="'+r+'">'+r.toFixed(2)+'</button>').join('')+'</div></div></div>':'')+
 '<div class="lib-tabs"></div><div id="files"></div><div class="source-view"><div class="source-bar"><b></b><small></small><button class="copy-input">复制</button><button class="download-input">下载此文件</button></div><pre tabindex="0"></pre></div>'+
 '<div class="requirements"></div><div class="readout"></div><details class="how"><summary>运行命令与文档</summary><p>请先安装相应软件，在输入文件所在目录运行。命令以 Bash 为例，请先保存所需文件。</p><pre></pre><a target="_blank" rel="noopener">用法参考 ↗</a></details>';
 window.chemExplore.sample(sample,e.id);
 const tabs=$('.lib-tabs');
 for(const t of e.tools){
   const button=document.createElement('button');button.textContent=t.name;
   button.onclick=()=>{if(program.value&&program.value!==t.name){refresh(e.id,t.name);return}active=t.name;pick()};tabs.append(button);
 }
 if(e.id==='pair'){
   const slider=$('#separation');
   slider.value=distance;
   slider.oninput=()=>{distance=+slider.value;draw();pick(file)};
   $('.distances').querySelectorAll('button').forEach(b=>b.onclick=()=>{slider.value=b.value;slider.oninput()});
   draw();
 }
 pick();
}
function draw(){
 const r=distance,u=4*(r**-12-r**-6),f=24*(2*r**-13-r**-7);
 const x=145-r*40,y=145+r*40,k=f>0?-1:1;
 const arrow=(cx,d)=>'<path d="M'+cx+' 33 h'+(d*26)+' m'+(-d*7)+' -5 l'+(d*7)+' 5 l'+(-d*7)+' 5" stroke="#ffac61" stroke-width="2.2" fill="none"/>';
 $('#diagram').innerHTML='<svg aria-hidden="true" viewBox="0 0 290 60">'+arrow(x+k*13,k)+arrow(y-k*13,-k)+'<circle cx="'+x+'" cy="33" r="11" fill="#59ddd9"/><circle cx="'+y+'" cy="33" r="11" fill="#85aaff"/></svg><div>U/ε '+u.toFixed(5)+'　Fₓσ/ε '+(f>0?'+':'')+f.toFixed(5)+'</div><small>解析值 · 右侧粒子'+(f>0?'受排斥':'受吸引')+'</small>';
 $('.lib-pair output').textContent=r.toFixed(2);
 $('.distances').querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',+b.value===r));
}
function pick(previous){
 const t=(current.id==='pair'?pair(distance):current.tools).find(t=>t.name===active);
 const names=Object.keys(t.files),files=$('#files');
 $('.lib-tabs').querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.textContent===active));
 files.hidden=names.length===1;
 files.replaceChildren(...names.map(name=>{
   const b=document.createElement('button');b.textContent=name;b.onclick=()=>select(name);return b;
 }));
 function select(name){
   file=name;
   files.querySelectorAll('button').forEach(b=>b.setAttribute('aria-pressed',b.textContent===name));
   $('.source-bar b').textContent=name;
   $('.source-bar small').textContent=checked(t)?'默认示例已实跑':'输入模板';
   const source=$('.source-view pre'),offset=previous===name?source.scrollTop:0;source.textContent=t.files[name];window.chemNotes.mount(source,name,distance);source.scrollTop=offset;source.scrollLeft=0;
   $('.download-input').onclick=()=>{
     const a=document.createElement('a'),link=URL.createObjectURL(new Blob([t.files[name]],{type:'text/plain;charset=utf-8'}));
     a.href=link;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(link),5000);
   };
   const copy=$('.copy-input');copy.textContent='复制';
   copy.onclick=async()=>{
     try{await navigator.clipboard.writeText(t.files[name]);copy.textContent='已复制'}
     catch{copy.textContent=window.chemNotes.copyPlain(t.files[name],source)?'已复制':'请手动复制'}
     setTimeout(()=>copy.textContent='复制',1800);
   };
 }
 select(names.includes(previous)?previous:names[0]);
 const need=$('.requirements');need.textContent=(names.length>1?'运行前将 '+names.length+' 个文件放在同一目录。':'')+(t.needs||'');need.hidden=!need.textContent;
 $('.readout').textContent=t.read;
 window.chemNotes.command($('.how pre'),t.run);
 $('.how a').href=t.url;
}
lab.onchange=()=>refresh();
program.onchange=()=>refresh(current.id,program.value);
topics.onchange=()=>show(entries().find(e=>e.id===topics.value));
refresh(p.get('case'),p.get('tool'));
})();
