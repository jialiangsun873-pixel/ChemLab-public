// Procedural illustrations. All coordinates below are in CSS pixels unless scaled.
(() => {
  const $ = id => document.getElementById(id);
  const {sin,cos,PI,exp,pow,sqrt} = Math, tau=PI*2;
  const random = () => { let s=24; return ()=> (s=s*16807%2147483647)/2147483647; };
  function circle(c,x,y,r,fill){
    c.beginPath(); c.arc(x,y,r,0,tau); c.fillStyle=fill; c.fill();
  }
  function path(c,points,color,width=1){
    c.strokeStyle=color; c.lineWidth=width; c.beginPath();
    points.forEach(([x,y])=>c.lineTo(x,y)); c.stroke();
  }
  function halo(c,x,y,r,col){
    const g=c.createRadialGradient(x,y,0,x,y,r);
    g.addColorStop(0,col);g.addColorStop(1,col.slice(0,7)+'00');
    circle(c,x,y,r,g);
  }
  function size(el){
    const w=el.clientWidth,h=el.clientHeight;
    const ratio=el.id==='field'?Math.min(devicePixelRatio||1,2):2;
    el.width=w*ratio;el.height=h*ratio;
    const c=el.getContext('2d'); c.scale(ratio,ratio);
    return [c,w,h];
  }
  // Cache sphere normals and lighting in sprites. Key light from upper left,
  // cool reflected light from below and a narrow band of rim illumination.
  const sprites={};
  function bead(c,x,y,r,key){
    if(!sprites[key]){
      const base={C:[62,95,122],N:[26,102,239],O:[235,51,61],H:[206,226,238],T:[18,193,188],P:[144,86,242],A:[246,126,42]}[key];
      const el=document.createElement('canvas'),n=200;
      el.width=el.height=n;
      const ctx=el.getContext('2d'),pix=ctx.createImageData(n,n);
      for(let i=0;i<n*n;i++){
        const u=2*(i%n+.5)/n-1,v=2*(Math.floor(i/n)+.5)/n-1,z=sqrt(1-u*u-v*v);
        if(!z)continue;
        const light=Math.max(0,.79*z-.38*u-.64*v);
        const env=.17+.85*light+.35*pow(Math.max(0,v-.26*u),4);
        const rim=pow(1-z,2)*(.98+.62*u-.38*v);
        const kick=pow(Math.max(0,.78*u-.6*v+.17*z),9)*.65;
        const glint=exp(-42*((u+.35)**2+(v+.55)**2))*.74+
          exp(-9*((u+.28)**2+(v+.52)**2))*.26+
          exp(-95*((v+.69+.12*u)**2+(.41*u+.04)**2))*.36;
        for(let j=0;j<3;j++)pix.data[i*4+j]=base[j]*env+[103,201,253][j]*(rim+kick)+[204,238,255][j]*glint;
        pix.data[i*4+3]=Math.min(255,z*1900);
      }
      ctx.putImageData(pix,0,0);sprites[key]=el;
    }
    c.drawImage(sprites[key],x-r,y-r,2*r,2*r);
  }
  function rod(c,a,b,r){
    const dx=b[0]-a[0],dy=b[1]-a[1],len=Math.hypot(dx,dy);
    if(len<1)return;
    const ux=dy/len*r,uy=-dx/len*r;
    const g=c.createLinearGradient(a[0]-ux,a[1]-uy,a[0]+ux,a[1]+uy);
    ['#314459','#678197','#ccdfea','#9ab5c8','#4f6b84','#203852','#637c96'].forEach((col,i)=>g.addColorStop(i/6,col));
    path(c,[a,b],g,2*r);
  }
  function field(){
    const [c,w,h]=size($('field')),rand=random(),small=w<701;
    const cx=w*(small?.5:.71),cy=h*(small?.71:.45);
    for(let i=0;i<w*.43;i++){
      const x=rand()*w,y=rand()*h,depth=rand()**4;
      c.globalAlpha=(small?y/h:x/w)*(.14+rand()*.55);
      if(depth>.73)halo(c,x,y,depth*11,'#36eaf272');
      circle(c,x,y,depth*1.65+.32,'#75e8ff');
    }
    c.globalAlpha=1;
    // Stream lines across the back of the model
    for(let k=0;k<2;k++){
      for(let j=0;j<49;j++){
        const v=j/48,pts=[];
        for(let i=0;i<=240;i++){
          const u=i/240;
          const y=(k?.76:.65)+.145*sin(9*u+v*(k?1.45:2.4)+k*2)
              +.16*v+.12*cos(12*u+v*2)-.35*exp(-(((u-1.01)/.16)**2));
          pts.push([w*u,h*(small?.5+y*.52:y)]);
        }
        const g=c.createLinearGradient(0,0,w,0),color=k?'60,129,240':'25,207,224';
        for(const [p,a] of [[0,.04],[.31,.012],[.57,.16],[.7,.04],[1,.33]])
          g.addColorStop(p,'rgba('+color+','+a+')');
        path(c,pts,g,.7);
      }
    }
    c.save();c.translate(cx,cy);
    const radius=Math.min(w*(small?.55:.23),h*.77);
    for(let i=0;i<3;i++){
      c.rotate(i===0?-.29:i===1?.54:-.92);
      c.beginPath();c.ellipse(0,0,radius*(1-i*.07),radius*(.34+i*.03),0,0,tau);
      c.strokeStyle=['#51bcd962','#438eda46','#82eaf444'][i];c.lineWidth=.85;
      c.setLineDash(i===1?[2,5]:[]);c.stroke();
      for(const t of [[3.56,1.01],[5.79,2.68],[.85,3.47]][i]){
        const x=radius*(1-i*.07)*cos(t),y=radius*(.34+i*.03)*sin(t);
        halo(c,x,y,13,'#1cebf4a0'); circle(c,x,y,2.4,'#90f8ff');
      }
    }
    c.restore();
  }
  const el=$('molecule'),models=window.moleculeModels;
  if(!el){
    window.addEventListener('DOMContentLoaded',()=>{
      const picture=document.querySelector('.home-hero canvas[data-lab]');
      if(picture)new ResizeObserver(()=>art(picture)).observe(picture);
    });
    return;
  }
  let idx=0,ax,ay,az,scale,ctx,w,h;
  const measure=document.createElement('a');
  measure.className='open-model';measure.textContent=document.documentElement.lang==='en'?'3D · Measure ↗':'3D · 测量 ↗';
  el.after(measure);
  function select(n){
    idx=(n+models.length)%models.length;
    const m=models[idx];
    measure.href='models.html#'+['caffeine','aspirin','benzene'][idx];
    ax=[-.83,-.61,-.75][idx]; ay=[-.16,.04,0][idx];az=[-.25,-.32,-.31][idx];
    $('compound').innerHTML=m[document.documentElement.lang==='en'?1:0]+' &nbsp;·&nbsp; <em>'+m[2].replace(/\d/g,d=>'₀₁₂₃₄₅₆₇₈₉'[d])+'</em>';
    resizeModel();
  }
  function resizeModel(){
    [ctx,w,h]=size(el);
    scale=Math.min(w/9.5,h/6.55)*[1,.93,1.42][idx];
    draw();
  }
  function draw(){
    const [,,,atoms,bonds]=models[idx], c=ctx;
    c.clearRect(0,0,w,h);
    const points=atoms.map(([key,x,y,z])=>{
      const Y=y*cos(ax)-z*sin(ax),Z=z*cos(ax)+y*sin(ax);
      const X=x*cos(ay)+Z*sin(ay),depth=Z*cos(ay)-x*sin(ay),s=scale*16/(16-depth);
      return [s*(X*cos(az)-Y*sin(az)),s*(X*sin(az)+Y*cos(az)),depth,s*(key==='H'?.27:.46),key];
    });
    const bounds=[0,1].map(k=>[Math.min(...points.map(p=>p[k]-p[3])),Math.max(...points.map(p=>p[k]+p[3]))]);
    const fit=Math.min(1,...bounds.map(([a,b],i)=>(i?h*.88:w*.96)/(b-a)));
    c.save();c.translate(w/2,h*.515); c.scale(fit,fit);
    c.translate(...bounds.map(([a,b])=>-(a+b)/2));
    const items=points.map(([x,y,z,r,key])=>[z+r/scale,()=>bead(c,x,y,r,key)]);
    // Split the cylinders to maintain depth order during rotation.
    for(const [i,j] of bonds){
      const a=points[i],b=points[j];
      const mix=t=>a.slice(0,3).map((v,d)=>v*(1-t)+b[d]*t);
      const length=Math.hypot(a[0]-b[0],a[1]-b[1]);
      if(length<Math.max(a[3],b[3]))continue;
      for(let k=0;k<4;k++){
        const p=mix(k/4),q=mix((k+1.02)/4);
        items.push([(q[2]+p[2])/2,()=>rod(c,p,q,scale*.112)]);
      }
    }
    items.sort((a,b)=>a[0]-b[0]).forEach(item=>item[1]());c.restore();
  }
  document.querySelectorAll('.switcher button').forEach((btn,i)=>btn.onclick=()=>select(idx+(i?1:-1)));
  let drag;
  const spin=document.createElement('button');
  spin.type='button';spin.className='model-spin';el.after(spin);
  let turn=0,lastTurn=0;
  function spinLabel(on){
    const en=document.documentElement.lang==='en';
    spin.textContent=on?(en?'Ⅱ Pause':'Ⅱ 暂停'):(en?'↻ Rotate':'↻ 旋转');
    spin.setAttribute('aria-pressed',on);
  }
  function halt(){cancelAnimationFrame(turn);turn=lastTurn=0;spinLabel(false)}
  function rotate(now){
    if(document.hidden||el.getBoundingClientRect().bottom<=0){halt();return}
    if(now-lastTurn>30){
      ay+=.00055*Math.min(64,now-(lastTurn||now));
      lastTurn=now;draw();
    }
    turn=requestAnimationFrame(rotate);
  }
  spin.onclick=()=>{if(turn)halt();else{spinLabel(true);turn=requestAnimationFrame(rotate)}};
  spinLabel(false);
  el.onpointerdown=e=>{halt();el.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,ax,ay]};
  el.onpointermove=e=>{
    if(!drag)return;
    ax=drag[2]-(e.clientY-drag[1])*.012;ay=drag[3]+(e.clientX-drag[0])*.012;draw();
  };
  el.onlostpointercapture=()=>drag=null;
  el.ondblclick=()=>select(idx);
  el.onkeydown=e=>{
    if(!e.key.startsWith('Arrow'))return;
    halt();
    e.preventDefault();
    if(e.key==='ArrowUp'||e.key==='ArrowDown')ax+=e.key==='ArrowUp'?.13:-.13;
    else ay+=e.key==='ArrowRight'?.13:-.13;
    draw();
  };

  function art(canvas){
    const [c,w,h]=size(canvas),id=canvas.dataset.lab,rand=random();
    if(!w||!h)return;
    const color={MD:'#51f7ec',QM:'#c18aff',AIMD:'#60acff',TN:'#8bafff',ML:'#ff92c4',MC:'#ffba67',CFD:'#74dbff'}[id];
    c.translate(w*.53,h*.50);const s=Math.min(w/330,h/154); c.scale(s,s);
    for(let i=0;i<200;i++)circle(c,rand()*450-225,rand()*180-90,rand()*.94,color+'48');
    if(id==='MD'){
      // A family of trajectories with depth varying particle radii.
      for(let j=0;j<32;j++){
        const x=rand()*356-175,y=rand()*170-85,r=2+rand()**2*5;
        circle(c,x,y,r,'#51e4ea32'); halo(c,x,y,r*3,'#52edea44');
      }
      for(const [x,y,r,k,bend] of [[-93,-12,8,'T',-30],[109,-33,10,'H',-28],[55,46,8,'H',-61],[-52,59,6,'H',26],[-45,-41,10,'H',-32],[5,-8,23,'T',64],[71,12,15,'T',-42],[-69,27,14,'T',49],[60,-56,7,'T',-12]]){
        for(let j=0;j<9;j++){
          const pts=[];
          for(let t=0;t<=1;t+=.02)pts.push([x-230*t,y+60*t+bend*sin(t*5)+(j-4)*t*4]);
          path(c,pts,j===4?'#91fffde6':'#2dfffb36',j===4?1.3:.7);
        }
        halo(c,x,y,r*2.3,'#26edeb85');bead(c,x,y,r,k);
      }
    }else if(id==='QM'){
      c.rotate(-.32);
      c.globalCompositeOperation='lighter';
      for(const sign of [-1,1]){
        const tone=sign===1?'#a855ff':'#5350ec';
        halo(c,sign*55,0,85,tone+'4f');
        for(let j=0;j<26000;j++){
          const t=rand()*PI,rad=rand()**.34*(1+.19*rand()),phi=rand()*tau;
          const x=sign*(1-cos(t))*51*rad,y=sin(t)*sin(phi)*sqrt(1-.36*cos(t))*40*rad;
          const a=.045+rand()**3*.53;
          c.globalAlpha=a;
          c.fillStyle=rand()<.13?'#ffeaff':tone;
          const size=rand()**3*1.35+.25;c.fillRect(x,y,size,size);
        }
        c.globalAlpha=1;
        for(let j=0;j<7;j++){
          const points=[];
          for(let i=0;i<=100;i++){
            let t=tau*i/100;
            points.push([sign*(1-cos(t))*50,sin(t)*sqrt(1-.36*cos(t))*(38-j*5)]);
          }
          path(c,points,'#bd96ff45',.64);
        }
      }
      for(let j=0;j<5;j++){
        c.beginPath();c.ellipse(0,0,132-j*6,23+j*4,.48-j*.14,0,tau);c.strokeStyle='#a275ff49';c.stroke();
      }
      halo(c,0,0,26,'#f1abffdf');bead(c,0,0,6,'H');
    }else if(id==='AIMD'){
      const pt=(x,y)=>[x*4.6-y*2.55,y*1.66+x*.34+34-72*exp(-(((x-9)/11)**2+((y+2)/12)**2))-49*exp(-(((x+16)/10)**2+((y-10)/11)**2))-48*exp(-(((x+24)/11)**2+((y+21)/10)**2))];
      for(let y=-35;y<32;y+=1.7){
        const pts=[];
        for(let x=-40;x<=40;x+=1.6){
          const a=pt(x,y);pts.push(a);
          path(c,[a,pt(x,y+1.7)],'#529cfa9e',.69);
        }
        path(c,pts,'#549fffbd',.85);
      }
      const p=[[-40,-23],[5,-48],[28,-19],[68,-36]];
      [[0,1],[1,2],[2,3]].forEach(([i,j])=>rod(c,p[i],p[j],3));
      p.forEach(([x,y],i)=>{halo(c,x,y,28,'#66afffaa');bead(c,x,y,[9,15,13,8][i],['H','N','O','H'][i])});
    }else if(id==='MC'){
      for(let y=0;y<13;y++)for(let x=0;x<19;x++){
        const u=(x-9)*12+(y-6)*6,v=(y-6)*10-(x-9)*2;
        bead(c,u,v,4.7,sin(x*.67)+cos(y*.78)+rand()>.45?'A':'C');
      }
    }else if(id==='TN'||id==='ML'){
      const layers=id==='TN'?[3,3,3,3,3]:[3,5,7,5,2];
      let last=[];
      layers.forEach((n,i)=>{
        const row=Array.from({length:n},(_,j)=>[(i-2)*52,(j-(n-1)/2)*(id==='TN'?44:20)]);
        row.forEach((p,j)=>{
          if(id==='TN'){
            if(i)path(c,[p,last[j]],color,2);
            if(j)path(c,[p,row[j-1]],color,2);
          }else last.forEach(q=>path(c,[p,q],color+'7a',.8));
        });
        for(const [x,y] of row){halo(c,x,y,21,color+'88');bead(c,x,y,id==='TN'?10:5,i%2?'P':id==='TN'?'N':'H')}
        last=row;
      });
    }else{
      for(let j=-37;j<=37;j++){
        const pts=[];
        for(let i=-220;i<220;i+=2){
          const y=j*2+Math.sign(j)*40*exp(-((i+60)**2)/2900)*exp(-Math.abs(j)/12)+19*sin(i*.036+j*.1)*exp(-((i-80)**2)/7800);
          pts.push([i,y]);
        }
        path(c,pts,j%4?color+'91':'#9af6fc',.9);
      }
      bead(c,-60,0,34,'C');
    }
  }
  select(0);field();
  const observer=new ResizeObserver(entries=>entries.forEach(({target})=>{
    if(target===el)resizeModel();else if(target.id==='field')field();else art(target);
  }));
  document.querySelectorAll('#molecule,#field,[data-lab]').forEach(e=>observer.observe(e));
  document.addEventListener('DOMContentLoaded',()=>select(idx));
})();
