(()=>{
'use strict';
const {models,colors,radii}=window.chemGeometry;
const $=s=>document.querySelector(s),cv=$('#scene-canvas'),c=cv.getContext('2d'),select=$('#scene-select');
const {sin,cos,PI,hypot,sqrt}=Math;
const tips=[
 ['找出两个羰基','红色的氧分别连在哪两个碳上？切换到细棒，沿环的边缘观察。','QM14'],
 ['羧基和酯基有什么区别？','找出两组含氧结构，比较每个氧连接的原子。','QM16'],
 ['苯环是平面的吗？','把环转到侧面，看六个碳原子能否排成一条直线。','QM05'],
 ['三个原子怎样组成一个角？','依次点 H、O、H 测量键角，再与键角振动模型比较。','MD13'],
 ['四根键指向哪里？','沿任意一根 C–H 键看，另外三个氢围成一个三角形。','MD13'],
 ['羟基的氢在哪里？','先找到红色的氧，再找与它相连的白色氢。比较 O–H 和 C–H 的距离。','MD12'],
 ['双键附近的平面','从侧面看乙烯的六个原子。图中的连接线只标出相邻原子。','QM14'],
 ['氮原子在三个氢构成的平面上吗？','从侧面看氮的位置，依次选 H、N、H 测角。','MD13'],
 ['六元环为什么有高低起伏？','从侧面看椅式构象，再换到苯，比较两个碳环。','MD14'],
 ['最近邻离子是什么颜色？','以中心离子为起点，沿三个轴的正负方向数最近邻。这里截取 3 × 3 × 3 个格点，间距设为 2.82 Å。','MD25'],
 ['两个叶瓣中间有什么？','沿 z 轴两侧的波函数符号相反。穿过原点的 xy 平面是节点。','QM06'],
 ['哪里出现了两个节面？','四个叶瓣分布在 xy 平面的四个象限。xz 和 yz 平面上的波函数为零。','QM06']
];
let current,model,mode='ball',ax,ay,zoom,scale,w,h,center,projected=[],selection=[],drag,frame=0,last=0;
models[7].formula='NH3';
const formula=s=>s.replace(/\d/g,n=>'₀₁₂₃₄₅₆₇₈₉'[n]);
models.forEach((m,i)=>{
 if([0,9,10].includes(i))$('#scene-list').insertAdjacentHTML('beforeend','<b>'+({0:'分子结构',9:'晶体结构',10:'原子轨道'})[i]+'</b>');
 const b=document.createElement('button');
 b.innerHTML=m.title+'<small>'+(m.atoms?formula(m.formula):m.formula)+'</small>';
 b.onclick=()=>show(i);$('#scene-list').append(b);
 select.add(new Option(m.title+'　'+(m.atoms?formula(m.formula):m.formula),i));
});
const sub=(a,b)=>a.map((v,i)=>v-b[i]);
function project(p){
 const [x,y,z]=sub(p,center),u=x*cos(ay)+z*sin(ay),v=z*cos(ay)-x*sin(ay);
 return [w*.5+scale*u,h*.505-scale*(y*cos(ax)-v*sin(ax)),scale*(v*cos(ax)+y*sin(ax))];
}
function sphere(x,y,r,symbol,active){
 const shade=c.createRadialGradient(x-r*.34,y-r*.48,r*.01,x-r*.12,y-r*.18,r*1.24);
 const col='#'+colors[symbol];
 shade.addColorStop(0,'#fff');shade.addColorStop(.13,col);shade.addColorStop(.5,col);shade.addColorStop(.94,'#071525');shade.addColorStop(1,col);
 c.beginPath();c.arc(x,y,r,0,PI*2);c.fillStyle=shade;c.fill();
 c.strokeStyle=active?'#ffc684':'#ffffff44';c.lineWidth=active?3:.65;c.stroke();
}
function rod(a,b,r){
 const [x,y]=a,[u,v]=b,dx=u-x,dy=v-y,d=hypot(dx,dy)||1;
 const nx=r*dy/d,ny=-r*dx/d,g=c.createLinearGradient(x-nx,y-ny,x+nx,y+ny);
 g.addColorStop(0,'#263953');g.addColorStop(.39,'#ccdeec');g.addColorStop(.64,'#8ba8c4');g.addColorStop(1,'#33465d');
 c.lineWidth=r*2;c.lineCap='round';c.strokeStyle=g;c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.stroke();
}
function atoms(){
 const factor=mode==='wire'?.46:mode==='space'?1.93:1;
 projected=model.atoms.map(([s,...p])=>[...project(p),radii[s]*scale*factor,s]);
 const items=projected.map(([x,y,z,r,s],i)=>[z+r*.52,()=>sphere(x,y,r,s,selection.includes(i))]);
 if(mode!=='space')for(const [a,b] of model.bonds){
   const p=projected[a],q=projected[b],at=t=>[0,1,2].map(k=>p[k]+t*(q[k]-p[k]));
   for(let i=0;i<8;i++){
     const x=at(i/8),y=at((i+1)/8);
     items.push([(x[2]+y[2])*.5,()=>rod(x,y,scale*(mode==='wire'?.055:.116))]);
   }
 }
 items.sort((a,b)=>a[0]-b[0]).forEach(o=>o[1]());
 if(selection.length){
   c.beginPath();c.lineWidth=1.8;c.strokeStyle='#ffca84';c.setLineDash([4,4]);
   selection.forEach(i=>c.lineTo(...projected[i].slice(0,2)));c.stroke();c.setLineDash([]);
   selection.forEach((i,k)=>{
     const [x,y]=projected[i];c.fillStyle='#ffca84';c.beginPath();c.arc(x,y,10,0,2*PI);c.fill();
     c.fillStyle='#1a1921';c.textBaseline='middle';c.textAlign='center';c.font='bold 13px system-ui';c.fillText(k+1,x,y);
   });
 }
}
// The Blender mesh is a closed surface of equal wavefunction magnitude.
// Sort visible faces by camera depth, with a directional light and a rim light.
function orbitals(){
 const {lobe,ring}=model,faces=[],p2=current===10;
 for(let k=0;k<(p2?2:4);k++){
   const pts=lobe.map(([x,y,z])=>project(p2?[x,y,k?-z:z]:[x*cos(k*PI/2)-y*sin(k*PI/2),y*cos(k*PI/2)+x*sin(k*PI/2),z]));
   for(let j=0;j<pts.length-ring;j++){
     const next=j%ring===ring-1?j-ring+1:j+1;
     const a=pts[j],b=pts[next],d=pts[j+ring],e=pts[next+ring];
     const dx=e[0]-a[0],dy=e[1]-a[1],dz=e[2]-a[2],u=d[0]-b[0],v=d[1]-b[1],t=d[2]-b[2];
     const nx=dy*t-dz*v,ny=dz*u-dx*t,nz=dx*v-dy*u,len=hypot(nx,ny,nz)||1;
     if(nz*(p2&&k?1:-1)<0)continue;
     const l=Math.max(0,(-.43*nx-.64*ny+.64*nz)*Math.sign(nz)/len);
     const gloss=22*l**12+16*(1-Math.abs(nz)/len)**2;
     const tone='hsl('+(k%2?262:173)+' 72% '+(21+37*l+gloss)+'%)';
     faces.push([(a[2]+e[2])/2,a,b,e,d,tone]);
   }
 }
 c.lineJoin='round';c.lineWidth=.9;
 faces.sort((a,b)=>a[0]-b[0]);
 for(const [,a,b,e,d,color] of faces){
   c.beginPath();c.moveTo(a[0],a[1]);c.lineTo(b[0],b[1]);c.lineTo(e[0],e[1]);c.lineTo(d[0],d[1]);c.closePath();
   c.fillStyle=c.strokeStyle=color;c.fill();c.stroke();
 }
}
function draw(){
 if(!model||!w)return;
 c.clearRect(0,0,w,h);
 if(model.atoms){
   const pts=model.atoms.map(a=>a.slice(1));
   center=[0,1,2].map(i=>(Math.min(...pts.map(p=>p[i]))+Math.max(...pts.map(p=>p[i])))/2);
   const radius=Math.max(...pts.map((p,i)=>hypot(...sub(p,center))+radii[model.atoms[i][0]]*(mode==='space'?1.93:1)));
   scale=zoom*Math.min(w*.45,h*.395)/radius;atoms();
 }else{
   center=[0,0,0];scale=zoom*Math.min(w*.46,h*.4)/Math.max(...model.lobe.map(p=>hypot(...p)));
   orbitals();
 }
 // Orientation triad follows the same view as the geometry.
 c.save();c.translate(w-48,h-48);center=[0,0,0];scale=25;
 for(const [p,name,color] of [[[1,0,0],'x','#ff8292'],[[0,1,0],'y','#6cf1ba'],[[0,0,1],'z','#76b8ff']]){
   const a=project(p),x=a[0]-w*.5,y=a[1]-h*.505;
   c.beginPath();c.moveTo(0,0);c.lineTo(x,y);c.lineWidth=1.6;c.strokeStyle=c.fillStyle=color;c.stroke();
   c.textAlign='center';c.textBaseline='middle';c.font='bold 12px monospace';c.fillText(name,x*1.36,y*1.36);
 }
 c.restore();
}
function resize(){
 w=cv.clientWidth;h=cv.clientHeight;const ratio=Math.min(2,Math.max(1.5,devicePixelRatio));
 cv.width=w*ratio;cv.height=h*ratio;c.setTransform(ratio,0,0,ratio,0,0);draw();
}
function stop(){cancelAnimationFrame(frame);last=frame=0;$('#move').textContent='↻　旋转';$('#move').setAttribute('aria-pressed','false')}
function spin(t){
 if(document.hidden){stop();return}
 if(t-last>32){ay+=Math.min(64,t-(last||t))*.00064;last=t;draw()}
 frame=requestAnimationFrame(spin);
}
function report(){
 const out=$('#measure');
 const source=model.key==='salt'?'晶格示意':'MMFF 模型';
 if(!model.atoms){out.textContent='颜色表示波函数的正负相位。表面为固定 |ψ| 的等值面，旋转只改变观察方向。';return}
 const names=selection.map(i=>model.atoms[i][0]+(i+1)).join(' – ');
 if(selection.length<2){out.textContent=names?names+'　再选一个原子测距离。':source+' · 拖动旋转，点两个原子测距离，第三个测夹角。';return}
 const [a,b,d]=selection.map(i=>model.atoms[i].slice(1)),u=sub(a,b);
 if(!d){out.textContent=source+' · '+names+'　'+hypot(...u).toFixed(3)+' Å　·　再选一个原子测角。';return}
 const v=sub(d,b),cosine=u.reduce((s,x,i)=>s+x*v[i],0)/(hypot(...u)*hypot(...v));
 out.textContent=source+' · '+names+'　'+(Math.acos(Math.max(-1,Math.min(1,cosine)))*180/PI).toFixed(2)+'°　·　再次点击重新测量。';
}
function reset(){
 stop();selection=[];ax=current===10?-.97:current===9?-.29:-.39;ay=current===10?.6:current===9?.56:.32;
 zoom=1;$('#zoom').value=100;mode='ball';sync();report();draw();
}
function sync(){document.querySelectorAll('[data-mode]').forEach(b=>b.setAttribute('aria-pressed',b.dataset.mode===mode))}
function show(i){
 current=i;model=models[i];select.value=i;
 document.querySelectorAll('#scene-list button').forEach((b,j)=>b.setAttribute('aria-pressed',i===j));
 $('#scene-name').textContent=model.title;$('#scene-formula').textContent=model.atoms?formula(model.formula):model.formula.replace('_z',' (z)').replace('_xy',' (xy)');
 const labels={C:'碳',N:'氮',H:'氢',O:'氧',Na:'钠离子',Cl:'氯离子','+':'正相位','-':'负相位'};
 const legend=model.atoms?[...new Set(model.atoms.map(a=>a[0]))]:['+','-'];
 $('.scene-legend').innerHTML=legend.map(s=>'<span><i style="background:#'+colors[s]+'"></i>'+labels[s]+'</span>').join('');
 $('.scene-style').hidden=!model.atoms||i===9;
 const [title,tip,key]=tips[i];
 $('.scene-observation h3').textContent=title;
 $('.scene-observation p').textContent=tip;
 const link=$('.scene-observation a');link.textContent='进入 '+key.slice(0,-2)+' '+key.slice(-2)+' →';link.href=key.slice(0,-2)+'/chapter-'+key.slice(-2)+'.html';
 reset();
 if(location.hash!=='#'+model.key)history.replaceState(null,'','#'+model.key);
}
cv.onpointerdown=e=>{stop();cv.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,ax,ay]};
cv.onpointermove=e=>{if(!drag)return;ay=drag[3]+(e.clientX-drag[0])*.012;ax=drag[2]+(e.clientY-drag[1])*.012;draw()};
cv.onpointerup=e=>{
 if(drag&&model.atoms&&hypot(e.clientX-drag[0],e.clientY-drag[1])<6){
   const r=cv.getBoundingClientRect();
   const hit=projected.map(([x,y,z,radius],i)=>[i,hypot(e.clientX-r.left-x,e.clientY-r.top-y),z,radius]).filter(a=>a[1]<Math.max(12,a[3])).sort((a,b)=>b[2]-a[2])[0];
   if(!hit||selection.length===3)selection=[];
   if(hit){if(selection.includes(hit[0]))selection=selection.filter(n=>n!==hit[0]);else selection.push(hit[0])}
   report();draw();
 }
 drag=null;
};
cv.onlostpointercapture=()=>drag=null;
cv.onkeydown=e=>{
 if(!e.key.startsWith('Arrow'))return;
 e.preventDefault();stop();ax+=e.key==='ArrowUp'?-.14:e.key==='ArrowDown'?.14:0;ay+=e.key==='ArrowLeft'?-.14:e.key==='ArrowRight'?.14:0;draw();
};
$('#move').onclick=()=>{if(frame)stop();else{$('#move').textContent='Ⅱ　暂停';$('#move').setAttribute('aria-pressed','true');frame=requestAnimationFrame(spin)}};
$('#reset-scene').onclick=reset;
$('#zoom').oninput=e=>{zoom=e.target.value/100;draw()};
document.querySelectorAll('[data-mode]').forEach(b=>b.onclick=()=>{mode=b.dataset.mode;sync();draw()});
select.onchange=()=>show(+select.value);
const fromHash=()=>show(Math.max(0,models.findIndex(m=>m.key===location.hash.slice(1))));
window.addEventListener('hashchange',fromHash);new ResizeObserver(resize).observe(cv);fromHash();
})();

