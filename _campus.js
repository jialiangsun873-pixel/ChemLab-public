// Shared navigation and offline chapter search. Works over file:// and HTTP.
window.addEventListener('DOMContentLoaded', () => {
  const $=s=>document.querySelector(s), all=s=>[...document.querySelectorAll(s)];
  const {labs,steps,syllabus}=window.chemCatalog;
  const pad=n=>String(n).padStart(2,'0');
  const en=document.documentElement.lang==='en';
  const t=(zh,english)=>en?english:zh;
  const here=location.pathname.split('/'),station=here.at(-2),page=here.at(-1);
  const lab=Object.hasOwn(labs,station)?labs[station]:null, root=lab?'../':'';
  const home=document.body.classList.contains('portal'), route=page==='learning-path.html';
  const icons={
    right:'M4 12h16m-7-7 7 7-7 7',leftSmall:'m15 6-6 6 6 6',rightSmall:'m9 6 6 6-6 6',
    grid:'M4 4h6v6H4zM14 4h6v6h-6zM4 14h6v6H4zM14 14h6v6h-6z',
    list:'M4 6h1m4 0h11M4 12h1m4 0h11M4 18h1m4 0h11',
    book:'M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5q-5-2-10 1v14',
    route:'M7 18h10a4 4 0 0 0 0-8h-6a3 3 0 0 1 0-6h5M7 18a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0ZM21 4a2.5 2.5 0 1 1-5 0 2.5 2.5 0 1 1 5 0Z',
    search:'M18 10.5a7.5 7.5 0 1 1-15 0 7.5 7.5 0 1 1 15 0Zm-2 5.5 5 5',
    file:'M14 3H5v18h14V8l-5-5v5h5M9 12h6m-6 4h6',
    download:'M12 3v12m-5-5 5 5 5-5M4 16v5h16v-5',
    close:'M5 5l14 14M19 5 5 19',menu:'M3 6h18M3 12h18M3 18h18',
    bookmark:'M6 4q0-1 1-1h10q1 0 1 1v17l-6-4-6 4z',
    globe:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0ZM2 12h20M12 2q-9 10 0 20 9-10 0-20Z'
  };
  const icon=name=>'<svg aria-hidden="true" width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round"><path d="'+icons[name]+'"/></svg>';
  all('[data-icon]').forEach(el=>el.innerHTML=icon(el.dataset.icon));
  const nav=[[home?'#':'index.html',t('首页','Home')],[home?'#labs':'index.html#labs',t('实验室','Labs')],['learning-path.html',t('学习路线','Learning path')],[home?'#resources':'index.html#resources',t('讲义与资料','Resources')],['software.html',t('软件示例','Software')],['models.html',t('三维模型','3D models')]];
  const logo='<svg width="38" height="38" viewBox="-20 -20 40 40" aria-hidden="true" fill="none" stroke="currentColor" stroke-width="1.9">'+[0,60,120].map(a=>'<ellipse rx="18.4" ry="7.4" transform="rotate('+a+')"/>').join('')+'<circle r="2.6" fill="currentColor" stroke="none"/></svg>';
  const bar=document.createElement('header');
  bar.className='chem-header';
  bar.innerHTML='<div class="chem-bar"><a class="brand" href="'+root+'index.html">'+logo+'ChemLab</a>'+
    '<nav id="chem-menu">'+nav.map(([href,text])=>'<a href="'+root+href+'">'+text+'</a>').join('')+'</nav>'+
    '<button id="find">'+icon('search')+'<span>'+t('搜索章节','Search chapters')+'</span><kbd>Ctrl K</kbd></button>'+
    '<button id="saved" aria-label="'+t('我的收藏','Bookmarks')+'">'+icon('bookmark')+'</button>'+
    '<div class="locale">'+icon('globe')+'</div>'+
    '<button id="hamburger" aria-label="'+t('菜单','Menu')+'" aria-controls="chem-menu" aria-expanded="false">'+icon('menu')+'</button></div>';
  document.body.prepend(bar);
  for(const button of all('button[aria-label]'))if(!button.title)button.title=button.getAttribute('aria-label');
  $('#find').setAttribute('aria-label',t('搜索章节','Search chapters'));
  if($('#pe-i18n-toggle'))$('.locale').append($('#pe-i18n-toggle'));
  const activeNav=()=>all('#chem-menu a').forEach((a,i)=>a.classList.toggle('active',i===(page==='models.html'?5:page==='software.html'?4:lab?1:route||page==='practice.html'?2:home?location.hash==='#labs'?1:location.hash==='#resources'?3:0:3)));
  activeNav();window.addEventListener('hashchange',activeNav);
  const toggleMenu=open=>{
    bar.classList.toggle('expanded',open); $('#hamburger').setAttribute('aria-expanded',open);
  };
  $('#hamburger').onclick=()=>toggleMenu(!bar.classList.contains('expanded'));
  document.addEventListener('click',e=>{if(!e.target.closest('#hamburger'))toggleMenu(false)});
  const read=(k,fallback)=>{try{return JSON.parse(localStorage.getItem('chem-'+k))??fallback}catch{return fallback}};
  const save=(k,v)=>{try{localStorage.setItem('chem-'+k,JSON.stringify(v));return true}catch{return false}};
  const rows=Object.entries(labs).flatMap(([id,[zh,english,courses]])=>courses.map(([title,note],n)=>{
    const num=String(n).padStart(2,'0'),url=id+'/chapter-'+num+'.html';
    const topic=syllabus[id],stage=topic.stages.find(g=>g.start<=n&&n<=g.end);
    return {id,num,url,title:topic.titles[n],note,stage,keywords:[id,zh,english,num,'第'+n+'章',title,note,topic.titles[n],stage.name].join(' ').toLowerCase()};
  }));
  const practice=window.chemCatalog.practice;
  for(const g of practice)for(const it of g.rows)rows.push({...it,stage:g.stage,keywords:[it.key,it.title,it.gain,it.terms,g.stage.name,g.id==='IND'?'工业流程':'衔接实操'].join(' ').toLowerCase()});
  const library=window.chemCatalog.examples;
  const examplesFor=r=>library.filter(ex=>ex.chapters[r.id]?.includes(+r.num));
  for(const r of rows)r.keywords+=' '+examplesFor(r).map(ex=>ex.title+' '+ex.tools.join(' ')).join(' ').toLowerCase();
  const marks=()=>new Set(read('saved',[]));
  const current=rows.find(r=>r.url===station+'/'+page);
  const modal=document.createElement('dialog');
  modal.className='chem-dialog';
  modal.setAttribute('aria-label',t('查找课程','Find chapters'));
  modal.innerHTML='<div class="chem-query">'+icon('search')+'<input type="search" aria-label="'+t('搜索章节','Search chapters')+'" placeholder="'+t('搜索章节、实验室或关键词','Search by chapter, lab or keyword')+'"><button aria-label="'+t('关闭','Close')+'">'+icon('close')+'</button></div><div class="chem-tags"></div><div class="result-count" role="status"></div><div class="results"></div>';
  document.body.append(modal);
  const query=$('.chem-query input'),results=$('.results');
  let filter='',savedOnly=false;
  function update(){
    const terms=query.value.trim().toLowerCase().split(/\s+/),bookmarks=marks();
    const matches=rows.filter(r=>(!filter||r.id===filter)&&(!savedOnly||bookmarks.has(r.url))&&terms.every(q=>
      Object.hasOwn(labs,q.toUpperCase()) ? q===r.id.toLowerCase() : r.keywords.includes(q)));
    $('.result-count').textContent=(savedOnly?t('我的收藏 · ','Bookmarks · '):'')+matches.length+t(' 个章节',' chapters');
    results.replaceChildren();
    for(const r of matches){
      const a=document.createElement('a');
      a.href=root+r.url;
      const code=document.createElement('b'),title=document.createElement('span');
      code.textContent=r.id+'  '+r.num; title.textContent=r.title;
      a.append(code,title);results.append(a);
    }
    if(!matches.length)results.textContent=savedOnly&&!bookmarks.size?t('还没有收藏。进入章节后，点击「收藏」即可保存在此浏览器。','Use Bookmark on a chapter to save it in this browser.'):t('没有匹配的章节，请更换关键词或实验室。','No matches. Try another lab or keyword.');
    results.scrollTop=0;
  }
  function openSearch(only=false){
    toggleMenu(false);query.value='';filter='';savedOnly=only;
    const tags=$('.chem-tags');tags.replaceChildren();
    for(const key of ['',...Object.keys(labs),'PRE','IND']){
      const b=document.createElement('button');b.textContent=key==='PRE'?t('衔接实操','Foundations'):key==='IND'?t('工业流程','Process'):key||t('全部','All');
      b.setAttribute('aria-pressed',!key);
      b.onclick=()=>{
        filter=key;all('.chem-tags button').forEach(el=>el.setAttribute('aria-pressed',el===b));update();
      };
      tags.append(b);
    }
    update();modal.showModal();query.focus();
  }
  $('#find').onclick=()=>openSearch();$('#saved').onclick=()=>openSearch(true);
  query.oninput=update;
  $('.chem-query button').onclick=()=>modal.close();
  modal.onclick=e=>{if(e.target===modal)modal.close()};
  document.addEventListener('keydown',e=>{
    if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='k'){
      e.preventDefault();if(!modal.open)openSearch();else query.focus();
    }
    if(e.key==='Escape'){
      toggleMenu(false);
      if(modal.open){e.preventDefault();modal.close()}
      return;
    }
    if(!modal.open)return;
    if(e.key==='Enter'&&e.target===query){e.preventDefault();results.firstElementChild?.click()}
    if(['ArrowUp','ArrowDown'].includes(e.key)){
      e.preventDefault();
      const next=e.key==='ArrowDown';
      if(e.target.closest('.results'))(next?e.target.nextElementSibling:e.target.previousElementSibling||query)?.focus();
      else results.firstElementChild?.focus();
    }
  });
  if(home){
    $('#start span').textContent=t('16 步入门','16 steps');
    $('.actions .outline').href='#atlas';
    $('.actions .outline span').textContent=t('跨尺度图谱','Scale map');
    all('.tile').forEach(a=>{
      const id=a.querySelector('[data-lab]').dataset.lab;
      a.querySelector('small span').textContent=syllabus[id].stages.length+t(' 个阶段 · ',' stages · ')+syllabus[id].titles.length+t(' 章',' chapters');
      if(id==='ML'&&!en)a.querySelector('p').textContent='拟合势能曲线，比较预测的能量和力。';
    });
    $('#molecule').title=t('拖动或按方向键旋转，双击复位','Drag or use arrow keys to rotate. Double-click to reset.');
    document.title=t('ChemLab · 计算化学实验室','ChemLab · Computational Chemistry Lab');
    const layouts=all('.layouts button');
    function layout(list){
      $('.labs').classList.toggle('list',list);
      layouts.forEach((b,i)=>b.setAttribute('aria-pressed',!!i===list));
    }
    layouts.forEach((b,i)=>b.onclick=()=>{layout(!!i);save('list',!!i)});
    layout(read('list',false));
    function resume(){
      const recent=read('recent',null),row=rows.find(r=>r.url===recent?.url);
      if(row){
        $('#start').href=row.url+(recent.path?'?path=1':'');
        $('#start span').textContent=t('继续学习','Resume')+' · '+row.id+' '+row.num;
        $('#start').title=row.title;
      }
    }
    resume();window.addEventListener('pageshow',resume);
  }
  if(lab&&$('.home-shell')){
    const grid=$('.course-grid'),roadmap=$('.course-roadmap'),topic=syllabus[station];
    const hero=$('.home-hero');
    hero.querySelector('h1').textContent=lab[+en];
    hero.querySelector('p').textContent=topic.intro;
    hero.querySelector('.eyebrow').textContent=station+'   /   '+topic.stages.length+t(' 个阶段',' stages')+'   ·   '+topic.titles.length+t(' 章',' chapters');
    const intro=document.createElement('div');
    intro.className='examples-entry';
    const pageUrl='../software.html?lab='+station;
    const names=[...new Set(library.filter(ex=>ex.chapters[station]).flatMap(ex=>ex.tools))];
    if(station==='QM'){
      for(const name of ['CP2K','xTB','VASP','Quantum ESPRESSO']){
        const more=document.createElement('a');
        more.href=pageUrl+'&tool='+encodeURIComponent(name);more.textContent=name+' ↗';
        $('.qm-entry').append(more);
      }
    }else{
      const priority=station==='MD'?['LAMMPS','GROMACS','OpenMM','AMBER','NAMD','PLUMED']:station==='AIMD'?['CP2K','Quantum ESPRESSO','VASP','i-PI']:names;
      intro.innerHTML='<a href="'+pageUrl+'">'+t('软件示例','Software')+' →</a>'+priority.map(name=>'<a href="'+pageUrl+'&tool='+encodeURIComponent(name)+'">'+name+'</a>').join('');
      hero.after(intro);
    }
    const picture=document.createElement('canvas');
    picture.dataset.lab=station;picture.setAttribute('aria-hidden','true');hero.append(picture);
    const group=document.createElement('details');
    group.className='chem-extra';
    group.innerHTML='<summary>'+t('专题资料与原课程路线','Topics and original roadmap')+'</summary>';
    grid.after(group);group.append(roadmap);
    for(const item of grid.querySelectorAll('a:not([href^="chapter-"])'))group.append(item);
    const tools=document.createElement('div');
    tools.className='catalog-tools';
    tools.innerHTML='<h2>'+t('课程目录','Chapters')+'</h2><a href="anchor-board.html">'+t('数值验证','Numerical checks')+' ↗</a><input type="search" placeholder="'+t('查找章号或关键词','Filter chapters')+'" aria-label="'+t('筛选本实验室章节','Filter chapters')+'">';
    grid.before(tools);
    const empty=document.createElement('p');empty.hidden=true;empty.textContent=t('没有匹配的章节','No matching chapters');
    const menu=document.createElement('nav'),body=document.createElement('div');
    menu.className='phase-menu';body.className='phase-body';
    const mobile=document.createElement('select');mobile.setAttribute('aria-label',t('跳转阶段','Choose stage'));
    grid.append(menu,body);body.append(empty);menu.append(mobile);
    const cards=all('.course-grid .course-card'),chapters=rows.filter(r=>r.id===station);
    const firstCode=document.createElement('a');
    firstCode.href='chapter-00.html#python';firstCode.className='launch-py';
    firstCode.textContent=t('从第 00 章搭建 Python 程序 ↗','Build Python examples ↗');
    tools.querySelector('input').before(firstCode);
    const input=tools.querySelector('input');
    const parts=topic.stages.map(({index,name,start,end,goal})=>{
      const block=document.createElement('section'),link=document.createElement('a');
      block.id='stage-'+index;block.className='phase';
      const range=pad(start)+'–'+pad(end);
      link.href='#'+block.id;
      link.innerHTML='<span>'+name+'</span><small>'+range+'</small>';
      menu.append(link);
      const option=new Option(range+'   '+name,link.hash);mobile.add(option);
      block.innerHTML='<header><small>'+pad(index)+'</small><h2>'+name+'</h2></header><p>'+goal+'</p><div class="phase-rows"></div>';
      body.append(block);
      const subset=cards.slice(start,end+1);
      subset.forEach((a,i)=>{
        const row=chapters[start+i];
        a.className='course-card';
        a.innerHTML='<span>'+row.num+'</span><strong></strong>'+icon('rightSmall');
        a.querySelector('strong').textContent=row.title;
        a.dataset.search=row.keywords;
        block.lastElementChild.append(a);
      });
      return {block,link,subset,option};
    });
    function highlight(){
      const visible=parts.filter(p=>!p.block.hidden);
      const active=window.scrollY+innerHeight>=document.documentElement.scrollHeight-1&&window.scrollY>0?visible.at(-1):visible.filter(p=>p.block.getBoundingClientRect().top<window.innerHeight*.34).at(-1)||visible[0];
      for(const p of parts){
        if(p===active){p.link.setAttribute('aria-current','location');mobile.value=p.link.hash}
        else p.link.removeAttribute('aria-current');
      }
    }
    input.oninput=()=>{
      const terms=input.value.trim().toLowerCase().split(/\s+/);
      for(const {block,link,subset,option} of parts){
        for(const a of subset)a.hidden=!terms.every(q=>a.dataset.search.includes(q));
        block.hidden=link.hidden=option.disabled=subset.every(a=>a.hidden);
      }
      empty.hidden=cards.some(a=>!a.hidden);menu.hidden=!empty.hidden;
      highlight();
    };
    mobile.onchange=()=>{location.hash=mobile.value;document.querySelector(mobile.value).scrollIntoView()};
    window.addEventListener('scroll',highlight,{passive:true});
    const locate=()=>{
      const target=document.getElementById(location.hash.slice(1));
      if(!target)return;
      if(group.contains(target))group.open=true;
      if(target.hidden){input.value='';input.oninput()}
      target.scrollIntoView();
    };
    window.addEventListener('hashchange',locate);
    window.chemWorkshop?.({rows,steps,station,current,root,route,read,save,t});
    locate();highlight();
  }
  if(current){
    // Keep long progress reports available without pushing the experiment below the lesson.
    function fold(node,label){
      if(!node)return;
      const block=document.createElement('details'),head=document.createElement('summary');
      head.textContent=label;block.className='chem-extra lesson-context';
      node.before(block);block.append(head,node);
    }
    fold($('#lessonBody .course-bridge'),t('课程主线与引擎进度','Course context and engine progress'));
    window.installGuide?.(current,en);
    const related=examplesFor(current);
    const foundation=practice.flatMap(g=>g.rows).find(r=>r.ref===current.url);
    if(foundation){
      const linked=document.createElement('a');
      linked.className='to-practical';linked.href=root+foundation.url;
      linked.textContent=t('配套实操','Practice')+' · '+foundation.title+' ↗';
      $('.learn-first').after(linked);
    }
    if(station!=='QM'&&related.length){
      const panel=document.createElement('section');panel.className='examples-links';
      const base='../software.html?lab='+station;
      panel.innerHTML='<div><b>'+t('相关软件练习','Related examples')+'</b><a href="'+base+'">'+t('全部示例','All examples')+' ↗</a></div>';
      const preferred={MD00:'verlet',MD01:'verlet',MD02:'pair',MD03:'pair',MD04:'fluid',MD12:'bond',MD16:'thermostat',MD44:'pair',AIMD03:'water',AIMD04:'bomd',AIMD14:'water',AIMD15:'pw'}[station+current.num];
      const ordered=related.slice().sort((a,b)=>Number(b.id===preferred)-Number(a.id===preferred)||a.chapters[station].length-b.chapters[station].length);
      for(const ex of ordered.slice(0,3)){
        const a=document.createElement('a');a.href=base+'&case='+ex.id+'&chapter='+current.num;
        a.innerHTML='<strong>'+ex.title+' →</strong><small>'+ex.tools.join(' · ')+'</small>';panel.append(a);
      }
      $('.lab-compare').after(panel);
    }
    const i=steps.findIndex(s=>s[0]===current.url);
    const onPath=i>=0&&new URLSearchParams(location.search).get('path')==='1';
    save('recent',{url:current.url,path:onPath});
    const line=$('.chapter-shell .topbar');
    const seq=onPath?steps.map(s=>root+s[0]+'?path=1'):rows.filter(r=>r.id===station).map(r=>root+r.url);
    const n=onPath?i:+current.num;
    const back=onPath?'../learning-path.html':'index.html#stage-'+current.stage.index;
    const link=(url,txt)=>'<a href="'+url+'">'+txt+'</a>';
    line.innerHTML=link(back,'← '+(onPath?t('16 步入门','16 steps'):station+' '+t('课程目录','Chapters')))+
      '<span class="position">'+(onPath?(n+1)+' / '+seq.length:t('阶段 ','Stage ')+current.stage.index+' / '+syllabus[station].stages.length)+'</span>'+
      link('../index.html#course-'+station+current.num,t('图谱','Map'))+
      '<div class="lesson-actions"><button id="mark">'+icon('bookmark')+'<span></span></button>'+
      (n>0?link(seq[n-1],t('上一章','Previous')):'')+
      (seq[n+1]?link(seq[n+1],t('下一章','Next')+' →'):link(back,t('返回目录','Contents')+' →'))+'</div>';
    const showMark=()=>{
      const flag=marks().has(current.url); $('#mark').setAttribute('aria-pressed',flag);
      $('#mark span').textContent=flag?t('已收藏','Saved'):t('收藏','Bookmark');
    };
    showMark();window.addEventListener('pageshow',showMark);
    $('#mark').onclick=()=>{
      const set=marks();if(set.has(current.url))set.delete(current.url);else set.add(current.url);
      if(save('saved',[...set]))showMark();else $('#mark span').textContent=t('存储不可用','Storage unavailable');
    };
    const nav=$('#chapterNav'),stage=current.stage;
    const choose=document.createElement('select');
    choose.setAttribute('aria-label',t('切换章节','Choose chapter'));
    const appendOption=(parent,r,url,label)=>{
      const option=new Option(label+'  '+r.title,url);
      option.selected=r===current;parent.append(option);
    };
    if(onPath){
      steps.forEach(([url],j)=>appendOption(choose,rows.find(r=>r.url===url),seq[j],pad(j+1)));
    }else{
      for(const group of syllabus[station].stages){
        const set=document.createElement('optgroup');set.label=group.name;
        for(const r of rows.filter(r=>r.stage===group))appendOption(set,r,root+r.url,r.num);
        choose.append(set);
      }
    }
    choose.onchange=()=>location.assign(choose.value);
    nav.setAttribute('aria-label',t('切换章节','Chapters'));
    nav.replaceChildren(choose);
    const title=$('#chapterTitle'),eyebrow=$('#chapterEyebrow');
    document.title=station+' '+current.num+' · '+current.title;
    title.textContent=current.title;
    eyebrow.textContent=station+' '+current.num+'   /   '+stage.name;
    title.after(nav);
    const next=rows.find(r=>root+r.url+(onPath?'?path=1':'')===seq[n+1]);
    if(next){
      const forward=document.createElement('a');
      forward.className='next-topic';forward.href=seq[n+1];
      const label=!onPath&&stage!==next.stage?t('下一阶段','Next stage')+' · '+next.stage.name:t('下一章','Next');
      forward.innerHTML='<small>'+label+'</small><span>'+next.id+' '+next.num+'　'+next.title+'</span>'+icon('right');
      $('.chapter-layout .lesson').append(forward);
    }
    window.chemWorkshop?.({rows,steps,station,current,root,route,read,save,t});
    const lesson=$('.chapter-shell .lesson'),panel=$('.chapter-shell .lab');
    if(lesson&&panel&&!window.installGuide){
      const jump=document.createElement('button');jump.className='jump-lab';
      jump.textContent=t('跳到交互实验 ↓','Go to experiment ↓');
      jump.onclick=()=>panel.scrollIntoView();lesson.before(jump);
      const top=jump.cloneNode();top.textContent=t('返回讲义 ↑','Back to lesson ↑');
      top.onclick=()=>lesson.scrollIntoView();panel.after(top);
    }
  }
  if(route){
    const plan=document.createElement('section');
    plan.className='start-practice';
    plan.innerHTML='<h2>'+t('分步实操','Guided practice')+'</h2><div>'+practice.map(g=>'<a href="'+g.rows[0].url+'"><small>'+g.id+' '+g.rows[0].num+'–'+g.rows.at(-1).num+'</small>'+g.stage.name+' ↗</a>').join('')+'</div>';
    $('.wrap h1').after(plan);
    const area=document.createElement('section');area.className='chem-path';
    const wrap=$('.wrap'),notes=document.createElement('details');
    notes.className='chem-extra path-notes';
    notes.innerHTML='<summary>'+t('各步的推导、练习和验收标准','Derivations and exercises')+'</summary>';
    const rationale=wrap.querySelector('details');
    while(rationale.nextSibling)notes.append(rationale.nextSibling);
    wrap.append(notes);
    const locate=()=>{
      const target=document.getElementById(location.hash.slice(1));
      if(!target)return;
      for(let p=target;p;p=p.parentElement)if(p.tagName==='DETAILS')p.open=true;
      target.scrollIntoView();
    };
    window.addEventListener('hashchange',locate);
    const build=document.createElement('a');build.href='MD/index.html';build.className='build-md';
    build.innerHTML='<strong>'+t('逐章搭建 MD','Build MD')+' →</strong><span>'+t('从第 00 章开始，依次加入受力、积分和周期边界。','Start at chapter 00 with forces, integration and boundaries.')+'</span>';
    wrap.querySelector('h1').after(build);
    area.innerHTML='<h2>'+t('16 步入门','From particle motion to atomic forces')+'</h2><p>'+t('选读 MD、QM 和 AIMD 的 16 个实验。「下一章」按下方顺序跳转。','Follow the sequence using Next on each page.')+'</p><div></div>';
    for(const [i,[url,title,note]] of steps.entries()){
      const a=document.createElement('a');a.href=url+'?path=1';
      const num=document.createElement('b'),text=document.createElement('span'),desc=document.createElement('small');
      num.textContent=String(i+1).padStart(2,'0');const r=rows.find(r=>r.url===url);text.textContent=r.title;desc.textContent=r.id+' '+r.num+'   ·   '+r.stage.name;
      text.append(desc);a.append(num,text);area.lastElementChild.append(a);
    }
    plan.after(area);
    window.chemWorkshop?.({rows,steps,station,current,root,route,read,save,t});
    locate();
  }
});
