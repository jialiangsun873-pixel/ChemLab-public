// Chapter examples and input writers are shared by the guide and method explorer.
(() => {
'use strict';
const names=['H₂','H₂O','H','H₂⁺','HeH⁺'];
const methods={
 HF:'用一个电子排布近似多电子波函数，常用作比较起点。',
 PBE0:'一种杂化密度泛函，混合了 25% 的 HF 交换。',
 MP2:'从 HF 出发，用二阶微扰估计电子相关。拉长化学键时要谨慎。',
 FCI:'在给定基组内考虑全部电子组态。这里只算两个电子。',
 'ΔSCF':'对同一几何分别求中性分子和阳离子的总能量，再相减。'
};
const bases={
 'STO-3G':'极小基组。每个收缩函数由三个原始高斯函数组成。',
 'def2-SVP':'价层双分裂并加极化函数，方便快速试算。',
 'def2-TZVP':'价层三重分裂并加极化函数，可与 def2-SVP 比较。',
 'cc-pVDZ':'相关一致双 ζ 基组，D 表示双重。',
 'cc-pVTZ':'同系列的三 ζ 基组，可与 cc-pVDZ 比较。',
 'aug-cc-pVDZ':'在 cc-pVDZ 上加弥散函数，改善电子云远端的描述。'
};
const jobs={sp:'单点能',opt:'优化结构',freq:'优化后算频率',polar:'静态极化率',ip:'垂直电离能',model:'教学模型'};
const packages={
 qchem:['Q-Chem','in','https://manual.q-chem.com/6.2.2/Ch4.S3.SS4.html'],
 nw:['NWChem','nw','https://nwchemgit.github.io/Getting-Started.html'],
 molpro:['Molpro','inp','https://www.molpro.net/manual/doku.php?id=introductory_examples'],
 gamess:['GAMESS-US','inp','https://theochem.cc/software/gamess/rhf/input/'],
 molcas:['OpenMolcas','input','https://molcas.gitlab.io/OpenMolcas/sphinx/users.guide/programs/gateway.html'],

 orca:['ORCA 6.1','inp','https://www.faccts.de/docs/orca/6.1/tutorials/prop/single_point.html'],
 gaussian:['Gaussian 16','gjf','https://docs.icer.msu.edu/Running_Gaussian_by_Command_Lines/'],
 psi:['Psi4 1.9','dat','https://psicode.org/psi4manual/1.9.x/tutorial.html'],
 py:['PySCF 2','py','https://pyscf.org/quickstart.html'],
 np:['NumPy','py','https://numpy.org/doc/stable/reference/routines.fft.html']
};
const cases=[
 ['波包归一化','用网格间距乘以概率密度之和，结果应接近 1。'],
 ['位置与动量','把波包宽度减半，对比 Δx 和 Δp。'],
 ['分裂算符','势能走半步，动能走一步，再补半步势能。'],
 ['虚时求基态','每一步都重新归一化。谐振子基态能量应接近 0.5。'],
 ['势垒透射','改变势垒宽度，比较同一时刻右侧的概率。'],
 ['平面波变分','增加平面波数，观察最低本征值。分子计算用的高斯基组见第 14 章。'],
 ['氢原子基态','一个电子取双重态。扩大基组，看基态总能量是否接近 −0.5 Eₕ。',2,'HF','cc-pVDZ','sp','py'],
 ['氢分子离子','固定一个电子，改变核间距寻找能量最低点。讲义用解析 1s 轨道，软件使用高斯基组。',3,'HF','STO-3G','sp','orca',2.5],
 ['自洽场迭代','水分子用来练习 SCF。检查迭代收敛后再读总能量，课堂模型的数值不能直接套用。',1,'HF','def2-SVP','sp','gaussian'],
 ['相关能','用相同几何和基组求 H₂ 的 HF 与 FCI 能量。两者的差给出该基组内的相关能。',0,'FCI','STO-3G','sp','py'],
 ['两比特变分','用第 10 章给定的矩阵系数扫描角度，比较最低期望值和本征值。这里没有量子硬件噪声。'],
 ['自相互作用','一个电子的 H 原子不应与自己相斥。用同一基组分别算 HF 和 PBE0，对比差异。',2,'PBE0','cc-pVTZ','sp','py'],
 ['二阶微扰','保持 H₂ 的几何和基组不变，比较 MP2 总能量与 HF 参考能量。',0,'MP2','cc-pVDZ','sp','orca'],
 ['密度泛函','把水分子的 HF 改为 PBE0，基组不变。Gaussian 将 PBE0 写成 PBE1PBE。',1,'PBE0','def2-SVP','sp','gaussian'],
 ['高斯基组与积分','取 R = 1.40 a₀、ζ = 1，与第 14 章对照。PySCF 还会打印轨道重叠矩阵。',0,'HF','STO-3G','sp','py'],
 ['氢分子解离','将键长从 1.4 拉到 5.0 a₀，比较受限 HF 与 FCI 的能量差。',0,'FCI','STO-3G','sp','py'],
 ['优化与振动','从偏长的 H₂ 键开始，先找平衡结构，再算伸缩频率。固定基组与课堂的轨道缩放近似不同。',0,'HF','STO-3G','freq','orca',2.6],
 ['电子与核运动','用双能级模型演示平均力的一步更新。它只展示耦合关系，参数与课内 H₂⁺ 模型不同。'],
 ['静态极化率','计算 H₂ 对弱电场的响应。对比 cc-pVDZ 和加弥散函数的结果，注意区分轴向值与平均值。',0,'HF','aug-cc-pVDZ','polar','orca',1.35],
 ['异核双原子分子','HeH⁺ 有两个电子，取单重态。这里使用标准基组，未缩放轨道指数。',4,'HF','STO-3G','sp','py',1.5],
 ['基组收敛','固定 HF 与键长，把 cc-pVDZ 换成 cc-pVTZ。两次差值只反映这一步变化，不能直接当作完备基组误差。',0,'HF','cc-pVDZ','sp','psi'],
 ['垂直电离能','保持 H₂ 核坐标不动，分别计算单重态 H₂ 和双重态 H₂⁺。',0,'ΔSCF','STO-3G','ip','py'],
 ['跨软件核对','用相同结构和基组切换软件，比较总能量。先确认各程序都已收敛。',0,'HF','STO-3G','sp','orca'],
 ['方法和基组误差','先固定 HF 换基组，再固定 cc-pVDZ 换 MP2。每轮只改一个条件。',1,'HF','cc-pVDZ','sp','psi']
];
const pad=n=>String(n).padStart(2,'0');
function initial(n){
 const [,,mol,method,basis,job='model',pkg='np',r=1.4]=cases[n];
 return {n,mol,method,basis,job,pkg,r};
}
function geometry(s){
 const z=(s.r*0.529177210903).toFixed(9);
 return [
 ['H  0  0  0','H  0  0  '+z],
 ['O  0   0.000000  0.000000','H  0   0.757160  0.586260','H  0  -0.757160  0.586260'],
 ['H  0  0  0'],['H  0  0  0','H  0  0  '+z],['He 0  0  0','H  0  0  '+z]
 ][s.mol];
}
const charge=s=>s.mol>=3?1:0;
const mult=s=>[2,3].includes(s.mol)?2:1;
function engines(s){
 if(s.job==='model')return ['np'];
 if(['FCI','ΔSCF'].includes(s.method))return ['py'];
 if(s.job==='polar')return ['orca','gaussian'];
 // Offer comparisons only for the spin, basis and job combinations covered here.
 const {job,method,mol,basis}=s;
 const list=['orca','gaussian','psi'];
 if(job==='freq')return list;
 if(job==='sp')list.push('py');
 const neutral=[0,1].includes(mol);
 if(neutral)list.push('qchem');
 if(method!=='MP2'&&(!basis.startsWith('def2')||method==='PBE0')&&(neutral||method==='HF'))list.push('nw');
 if(neutral&&method!=='PBE0'&&!basis.startsWith('def2'))list.push('molpro');
 if(neutral&&method==='HF'&&job==='sp'){
   if(basis==='STO-3G')list.push('gamess');
   if(['cc-pVDZ','cc-pVTZ'].includes(basis))list.push('molcas');
 }
 return list;
}
function writers(s){
 const {basis,method,job,pkg,mol}=s;
 if(pkg==='np')return model(s.n);
 const q=charge(s),m=mult(s),at=geometry(s),xyz=at.join('\n'),spin=m-1;
 const task={sp:'SP',opt:'Opt',freq:'Opt Freq',polar:'Polar'}[job];
 if(pkg==='qchem'){
   return `$molecule
${q} ${m}
${xyz}
$end

$rem
  JOBTYPE  ${job==='opt'?'OPT':'SP'}
  METHOD   ${method}
  BASIS    ${basis}
  SCF_CONVERGENCE 8
$end
`;
 }
 if(pkg==='nw'){
   const dft=method==='PBE0';
   const block=dft?'dft\n  xc pbe0\n  mult '+m:'scf\n  '+(spin?'uhf\n  doublet':'rhf\n  singlet');
   return `start qm${s.n}
charge ${q}
geometry units angstroms noautosym
  ${at.join('\n  ')}
end
basis spherical
  * library ${basis}
end
${block}
end
task ${dft?'dft':'scf'} ${job==='opt'?'optimize':'energy'}
`;
 }
 if(pkg==='molpro'){
   return `***,ChemLab
geometry={
${at.length}
Cartesian coordinates in Angstrom
${xyz}
}
basis=${basis}
hf
${method==='MP2'?'mp2\n':''}${job==='opt'?'optg\n':''}`;
 }
 if(pkg==='gamess'){
   const atoms=at.map(line=>line.replace(/^(H|O) /,el=>el.trim()+(el.trim()==='O'?' 8.0 ':' 1.0 ')));
   return ` $CONTRL SCFTYP=RHF RUNTYP=ENERGY ICHARG=0 MULT=1
          COORD=UNIQUE UNITS=ANGS $END
 $BASIS GBASIS=STO NGAUSS=3 $END
 $DATA
ChemLab single point
C1
${atoms.join('\n')}
 $END
`;
 }
 if(pkg==='molcas'){
   return `&GATEWAY
Coord
${at.length}
ChemLab Angstrom
${xyz}
Basis = ${basis}
Group = NoSym

&SEWARD

&SCF
Charge = 0
`;
 }
 if(pkg==='orca'){
   const prop=job==='polar'?'%elprop\n  Polar true\nend\n':'';
   return '! '+method+' '+basis+' TightSCF '+(prop?'SP':task)+'\n'+prop+'* xyz '+q+' '+m+'\n'+xyz+'\n*\n';
 }
 if(pkg==='gaussian'){
   const key=method==='PBE0'?'PBE1PBE':method;
   return '#p '+key+'/'+basis.replace('def2-','def2')+' '+task+' SCF=Tight\n\nChemLab QM '+pad(s.n)+'\n\n'+q+' '+m+'\n'+xyz+'\n\n';
 }
 if(pkg==='psi'){
   const ref=(spin?'u':'r')+(method==='PBE0'?'ks':'hf');
   const opt=method==='MP2'?'  mp2_type conv\n  freeze_core '+(mol===1?'true':'false')+'\n':'';
   const run=name=>name+"('"+method.toLowerCase()+"')\n";
   return 'molecule sample {\n  '+q+' '+m+'\n  '+at.join('\n  ')+'\n  units angstrom\n}\nset {\n  basis '+basis+'\n  reference '+ref+'\n  scf_type pk\n'+opt+'}\n'+run(job==='sp'?'energy':'optimize')+(job==='freq'?run('frequency'):'');
 }
 const input="atom='"+at.join('; ')+"',\n            basis='"+basis+"', unit='Angstrom'";
 if(method==='ΔSCF')return `from pyscf import gto, scf

def energy(q):
    mol = gto.M(${input},
            charge=q, spin=q)
    mf = scf.UHF(mol) if q else scf.RHF(mol)
    e = mf.kernel()
    assert mf.converged
    return e

print("Vertical IP (Eh)", energy(1) - energy(0))
`;
 const dft=method==='PBE0';
 const solver=(dft?'dft.':'scf.')+(spin?'U':'R')+(dft?'KS':'HF');
 const lib=dft?'dft':method==='FCI'?'scf, fci':method==='MP2'?'scf, mp':'scf';
 let code=`from pyscf import gto, ${lib}

mol = gto.M(${input},
            charge=${q}, spin=${spin})
mf = ${solver}(mol)
`;
 if(dft)code+="mf.xc = 'pbe0'\n";
 code+='energy = mf.kernel()\nassert mf.converged\nprint("SCF (Eh)", energy)\n';
 if(s.n===14)code+="print('S =', mol.intor('int1e_ovlp'))\n";
 if(method==='MP2')code+=`calc = mp.MP2(mf, frozen=${mol===1?1:0}).run()
print("MP2 (Eh)", calc.e_tot)
print("Correlation (Eh)", calc.e_corr)
`;
 if(method==='FCI')code+='ci = fci.FCI(mf)\ne, vec = ci.kernel()\nassert ci.converged\nprint("FCI (Eh)", e)\nprint("Correlation (Eh)", e - energy)\n';
 return code;
}


// Standalone, reduced one-dimensional examples, in atomic units.
function model(n){
 const lib='import numpy as np\n\n';
 if(n===5)return lib+`L, lam = 10.0, 4.0
for M in (1, 2, 4, 8, 16):
    k = 2*np.pi*np.arange(-M, M+1)/L
    off = np.full(2*M, -lam/2)
    H = np.diag(k*k/2) + np.diag(off, 1) + np.diag(off, -1)
    print(M, np.linalg.eigvalsh(H)[0])
`;
 if(n===10)return lib+`# QM 10, subspace |01>, |10>
a, b = -1.052373245772859, 0.39793742484318045
c, d = -0.01128010425623538, 0.18093119978423156
H = np.array([[a+2*b-c, 2*d], [2*d, a-2*b-c]])
theta = np.linspace(0, np.pi, 5001)
C = np.array([np.cos(theta), np.sin(theta)])
E = (C * (H @ C)).sum(axis=0)
print("Trial, exact:", E.min(), np.linalg.eigvalsh(H)[0])
`;
 if(n===17)return lib+`# One short step in a two-state linear model
R, v, mass, dt = 1.0, 0.0, 900.0, 0.05
c = np.array([1., 0.], dtype=complex)
dH = np.diag([0.2, -0.2])
H = dH*R + np.array([[0, 0.1], [0.1, 0]])
F = -np.vdot(c, dH @ c).real
e, U = np.linalg.eigh(H)
c = U @ (np.exp(-1j*e*dt) * (U.T @ c))
v += dt*F/mass
R += dt*v
print("Force, R, norm:", F, R, np.vdot(c,c).real)
`;
 let src=lib+`N, dx = 1024, 0.05
x = (np.arange(N)-N//2)*dx
k = 2*np.pi*np.fft.fftfreq(N, dx)
sigma = 1.0
psi = np.exp(-(x${n===4?'+8':'-2'})**2/(4*sigma**2)${n===3?'':' + 3j*x'})
psi /= np.sqrt(np.sum(abs(psi)**2)*dx)
`;
 if(n===0)return src+'print("Norm:", np.sum(abs(psi)**2)*dx)\n';
 if(n===1)return src+`def width(grid, a):
    p = abs(a)**2 / np.sum(abs(a)**2)
    return np.sqrt(p @ (grid - p@grid)**2)

sx = width(x, psi)
sp = width(k, np.fft.fft(psi))
print("dx, dp, product:", sx, sp, sx*sp)
`;
 src+=`V = ${n===4?'8.0 * (abs(x) < 1.5/2)':'x*x/2'}
step = ${n===3?'0.01':'0.01j'}
half = np.exp(-step*V/2)
kinetic = np.exp(-step*k*k/2)
for i in range(${n===4?550:n===3?1000:100}):
    psi = half*np.fft.ifft(kinetic*np.fft.fft(half*psi))
`;
 if(n===3)return src+`    psi /= np.linalg.norm(psi)*np.sqrt(dx)
Tpsi = np.fft.ifft(k*k/2*np.fft.fft(psi))
print("Energy:", np.vdot(psi, Tpsi + V*psi).real*dx)
`;
 if(n===4)return src+'print("P(x > 3):", np.sum(abs(psi[x > 3])**2)*dx)\n';
 return src+'print("Norm, <x>:", np.sum(abs(psi)**2)*dx, x @ abs(psi)**2*dx)\n';
}

function output(s){
 if(s.pkg==='np')return {
   0:'Norm 应接近 1。',1:'Δx·Δp 应接近 0.5。',2:'先检查范数，再读位置期望值。',
   3:'能量应接近 0.5。',4:'P(x > 3) 是此刻探测区内的概率。',5:'M = 4 时 E₀ 约为 −3.3826。',
   10:'Trial 应略高于或等于 exact。',17:'读平均力、更新后的 R 和电子态范数。'
 }[s.n];
 if(s.job==='ip')return 'Vertical IP (Eh) 是阳离子与中性分子的能量差。';
 if(s.job==='polar')return '查找 Polarizability。比较同方向的张量分量或各向同性平均值。';
 if(s.job==='freq')return '先确认优化收敛，再检查振动频率。'+(s.mol===1?'水有 3 个振动模式。':'双原子分子有 1 个振动模式。')+'明显虚频提示需要复查结构。';
 if(s.job==='opt')return '检查几何优化收敛标志，再读取最后一组坐标。仅有能量收敛还不够。';
 const read={
 qchem:'查看 SCF 收敛段和最终总能量。MP2 另读相关能。',
 nw:'查找 Total SCF energy 或 Total DFT energy。',
 gamess:'查看 FINAL RHF ENERGY。',
 molpro:'按方法查找 RHF 或 MP2 的总能量。',
 molcas:'查找 Final Results 中的 Total SCF energy。',
 orca:'查看 FINAL SINGLE POINT ENERGY。',
 gaussian:s.method==='MP2'?'查找 EUMP2，SCF Done 只是参考能量。':'查看 SCF Done 行的总能量。',
 psi:s.method==='MP2'?'查找 MP2 Total Energy。':'在 SCF 结束后查看 Total Energy。',
 py:'查看 '+(s.method==='FCI'?'FCI':s.method==='MP2'?'MP2':'SCF')+' (Eh)。'+(s.n===14?'S 是重叠矩阵。':'')
 };
 let extra='';
 if(s.method==='HF'&&s.basis==='STO-3G'&&s.mol===0&&s.r===1.4)extra=' 站内参考约 −1.11671 Eₕ。';
 if(s.method==='MP2'&&s.mol===1)extra=' 水分子按冻结氧 1s 轨道比较。';
 return read[s.pkg]+extra;
}
function manual(s){
 if(s.pkg==='orca'){
   if(s.job==='freq')return 'https://www.faccts.de/docs/orca/6.1/tutorials/prop/freq.html';
   if(s.job==='polar')return 'https://www.faccts.de/docs/orca/6.1/manual/contents/spectroscopyproperties/electric.html';
   if(s.method==='MP2')return 'https://www.faccts.de/docs/orca/6.1/manual/contents/modelchemistries/MP2.html';
 }
 if(s.pkg==='py'&&s.method==='MP2')return 'https://pyscf.org/user/mp.html';
 if(s.pkg==='py'&&s.method==='FCI')return 'https://pyscf.org/pyscf_api_docs/pyscf.fci.html';
 if(s.pkg==='np'&&[5,10,17].includes(s.n))return 'https://numpy.org/doc/stable/reference/routines.linalg.html';
 return packages[s.pkg][2];
}
function filename(s){
 return 'qm'+pad(s.n)+'_'+s.pkg+([0,3,4].includes(s.mol)?'_r'+s.r.toFixed(2).replace('.','p'):'')+(s.method?'_'+(s.method==='ΔSCF'?'ip':s.method.toLowerCase())+'_'+s.basis.toLowerCase()+'_'+s.job:'')+'.'+packages[s.pkg][1];
}
function command(s){
 const file=filename(s);
 return ({qchem:'qchem '+file+' '+file+'.out',nw:'nwchem '+file+' > '+file+'.out',molpro:'molpro '+file,gamess:'rungms '+file.slice(0,-4)+' 00 1 > '+file+'.log',molcas:'pymolcas '+file,py:'python '+file,np:'python '+file,orca:'orca '+file+' > '+file+'.out',gaussian:'g16 < '+file+' > '+file+'.log',psi:'psi4 '+file+' '+file+'.out'})[s.pkg];
}


const $=(el,sel)=>el.querySelector(sel);
function select(label,key,choices,value,display=x=>x){
 return '<label>'+label+'<select data-key="'+key+'">'+choices.map(x=>'<option value="'+x+'"'+(x===value?' selected':'')+'>'+display(x)+'</option>').join('')+'</select></label>';
}
function renderCode(pre,s){
 const blocks=writers(s).split(/(PBE1PBE|PBE0|pbe0|RHF|UHF|HF|hf|MP2|mp2|FCI|STO-3G|(?:aug-)?cc-pV[DT]Z|def2-?(?:SVP|TZVP)|SP|Opt|Freq|Polar|energy(?=\()|optimize|frequency)/g);
 pre.replaceChildren();
 blocks.forEach((str,i)=>{
   if(!(i%2)){pre.append(str);return}
   const mark=document.createElement('span');
   mark.className=/^(STO|cc|aug|def)/.test(str)?'basis-key':/^(SP|Opt|Freq|Polar|energy|optimize|frequency)/.test(str)?'task-key':'method-key';
   mark.textContent=str;pre.append(mark);
 });
 window.chemNotes.mount(pre,filename(s));
}
function bindFile(el,s){
 const pre=$(el,'pre');
 renderCode(pre,s);
 $(el,'.qm-save').onclick=()=>{
   const a=document.createElement('a'),url=URL.createObjectURL(new Blob([writers(s)],{type:'text/plain;charset=utf-8'}));
   a.href=url;a.download=filename(s);a.click();setTimeout(()=>URL.revokeObjectURL(url),5000);
 };
 const copy=$(el,'.qm-copy');
 copy.onclick=async()=>{
   try{await navigator.clipboard.writeText(writers(s));copy.textContent='已复制'}
   catch{
     copy.textContent=window.chemNotes.copyPlain(writers(s),pre)?'已复制':'已选中，请手动复制';
   }
   setTimeout(()=>copy.textContent='复制',2100);
 };
}
function fileView(s){
 return '<div class="qm-file"><div class="qm-filebar"><b>'+filename(s)+'</b><button class="qm-copy">复制</button><button class="qm-save">下载</button></div>'+
 '<pre tabindex="0" aria-label="输入文件"></pre></div>'+
 '<div class="qm-read"><b>读结果</b> '+output(s)+'</div>'+
 '<details class="qm-how"><summary>怎么运行</summary><p>先安装 '+packages[s.pkg][0]+'。在文件所在目录运行以下 Bash 示例。'+(s.pkg==='gamess'?'将 00 换成本机 rungms 的版本号。':'')+'比较时请另存输出。</p><code></code><a href="'+manual(s)+'" target="_blank" rel="noopener">查阅用法 ↗</a></details>';
}
function setup(el,s){
 bindFile(el,s);window.chemNotes.command($(el,'.qm-how code'),command(s));
}
function swatches(s){
 return '<div class="qm-pack" role="group" aria-label="计算软件">'+engines(s).map(k=>'<button data-pkg="'+k+'" aria-pressed="'+(k===s.pkg)+'">'+packages[k][0]+'</button>').join('')+'</div>';
}
function summary(s){
 return s.pkg==='np'?'NumPy · '+cases[s.n][0]:names[s.mol]+'　'+s.method+' / '+s.basis+'　'+jobs[s.job];
}
function chapterView(n){
 const s=initial(n),box=document.createElement('section');
 box.className='qm-inline';box.id='software';
 const render=()=>{
   box.innerHTML='<div class="qm-filebar"><b>'+ (s.pkg==='np'?'模型代码':'软件输入')+'</b><a href="topic-methods.html?chapter='+pad(n)+'&pkg='+s.pkg+'&r='+s.r+'">编辑输入 ↗</a></div>'+
   '<strong>'+summary(s)+'</strong><p>'+([7,14,15,16,18,19,21].includes(n)?'仅同步核间距 '+s.r.toFixed(2)+' a₀，采用标准基组。 ':'')+(n===14?'切换到 PySCF 可输出重叠矩阵。':cases[n][1])+'</p><details><summary>查看 '+packages[s.pkg][0]+' 示例</summary>'+swatches(s)+fileView(s)+'</details>';
   setup(box,s);
   box.querySelectorAll('[data-pkg]').forEach(b=>b.onclick=()=>{
     s.pkg=b.dataset.pkg;render();$(box,'details').open=true;$(box,'[aria-pressed=true]').focus({preventScroll:true});
   });
 };
 render();
 const target=document.querySelector('.lab-compare');target.after(box);
 const bond=document.querySelector(n===16?'#R0':'#R');
 if(bond&&[7,14,15,16,18,19,21].includes(n)){
   function updateBond(){
     const open=$(box,'details').open,run=$(box,'.qm-how').open;
     s.r=+bond.value;render();
     $(box,'details').open=open;$(box,'.qm-how').open=run;
   }
   bond.addEventListener('input',updateBond);
   document.querySelector('#resetBtn').addEventListener('click',updateBond);
   updateBond();
 }
 if(location.hash==='#software'){$(box,'details').open=true;box.scrollIntoView()}
}
function drawing(s){
 let body='';
 const atom=(x,y,r,element)=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" fill="url(#atom'+element+')" /><text x="'+x+'" y="'+(y+5)+'" text-anchor="middle" font-size="14" fill="'+(element==='H'?'#0c2539':'white')+'">'+element+'</text>';
 const stick=(x,y,a,b)=>'<path d="M'+x+' '+y+'L'+a+' '+b+'" stroke="#8ba9c3" stroke-width="8"/>';
 if(s.job==='model'){
   const pts=Array.from({length:161},(_,i)=>{const x=(i-80)/18;return (20+2*i)+','+(67-48*Math.cos(5*x)*Math.exp(-x*x*.27))});
   body='<path d="M20 67H340" stroke="#385574"/><polyline points="'+pts.join(' ')+'" stroke="#53dcc8" stroke-width="2.5" fill="none"/>';
 }else if(s.mol===1){
   body=stick(180,40,104,99)+stick(180,40,256,99)+atom(104,99,18,'H')+atom(256,99,18,'H')+atom(180,40,28,'O');
 }else if(s.mol===2)body=atom(180,65,27,'H');
 else{
   const d=30+s.r*14;
   body=stick(180-d,61,180+d,61)+atom(180-d,61,23,s.mol===4?'He':'H')+atom(180+d,61,23,'H')+
    '<path d="M'+(180-d)+' 94v8h'+(d*2)+'v-8" stroke="#7898b8" fill="none"/><text x="180" y="121" font-size="13" text-anchor="middle" fill="#b0c6de">'+(s.r*.529177210903).toFixed(5)+' Å</text>';
 }
 return '<svg viewBox="0 0 360 132" aria-hidden="true"><defs>'+[['H','#fff','#90accd'],['O','#ff979d','#b62d43'],['He','#73d7ff','#315bc2']].map(([el,l,d])=>'<radialGradient id="atom'+el+'" cx=".32" cy=".2" r=".8"><stop stop-color="'+l+'"/><stop offset="1" stop-color="'+d+'"/></radialGradient>').join('')+'</defs>'+body+'</svg>';
}
function controls(s){
 const {job,mol,method,basis}=s;
 if(job==='model')return '<h2>'+cases[s.n][0]+'</h2>'+(s.n<=4?drawing(s):'')+'<p>'+cases[s.n][1]+'</p><small>原子单位制 · 独立的数值教学示例</small>';
 const two=[0,3,4].includes(mol);
 const options=job==='ip'?['ΔSCF']:job==='polar'?['HF','PBE0']:['HF','PBE0',...([0,1].includes(mol)?['MP2']:[]),...(mol===0&&['STO-3G','cc-pVDZ'].includes(basis)?['FCI']:[])];
 const tasks=job==='ip'||job==='polar'?[job]:['sp',...([0,1].includes(mol)&&['HF','PBE0'].includes(method)?['opt','freq']:[])];
 const bs=method==='FCI'?['STO-3G','cc-pVDZ']:Object.keys(bases);
 return '<div class="qm-geom"><h2>'+names[mol]+'</h2><span>'+(job==='ip'?'电荷 0 → +1　多重度 1 → 2':'电荷 '+charge(s)+'　多重度 '+mult(s))+'</span></div>'+drawing(s)+
 (two?'<label class="qm-bond">初始键长 <input type="range" min="0.6" max="8" step="0.01" value="'+s.r+'" data-key="r"><output>'+s.r.toFixed(2)+' a₀</output></label>':'')+
 '<div class="qm-selectors">'+select('理论方法','method',options,method)+select('轨道基组','basis',bs,basis)+select('计算任务','job',tasks,job,k=>jobs[k])+'</div>'+
 '<p><b class="method-key">'+method+'</b> '+methods[method]+'</p><p><b class="basis-key">'+basis+'</b> '+bases[basis]+'</p>'+
 '<small>坐标用 Å。电荷和多重度写在坐标前，PySCF 的 spin 填多重度减 1。</small>';
}
function explorer(root){
 const url=new URL(location.href),raw=Number(url.searchParams.get('chapter')??22);
 let s=initial(Number.isInteger(raw)&&cases[raw]?raw:22);
 const r=Number(url.searchParams.get('r'));
 if([0,3,4].includes(s.mol)&&r>=.6&&r<=8)s.r=Math.round(r*100)/100;
 if(engines(s).includes(url.searchParams.get('pkg')))s.pkg=url.searchParams.get('pkg');
 const render=focus=>{
   const current=initial(s.n);
   const changed=['basis','method','job','r'].some(k=>s[k]!==current[k]);
   root.innerHTML='<div class="qm-pick">'+select('对应章节','n',cases.map((c,i)=>i),s.n,i=>'QM '+pad(i)+'　'+cases[i][0])+
    '<a href="chapter-'+pad(s.n)+'.html">回到实验 →</a><button class="qm-reset">恢复示例</button></div>'+
    '<div class="qm-grid"><section class="qm-config">'+controls(s)+'</section><section class="qm-result">'+swatches(s)+fileView(s)+'</section></div>'+
    (s.pkg==='np'?'':'<p class="qm-explain">'+(changed?'已更改示例条件。比较跨软件结果时，还需对齐收敛阈值、积分近似和冻结芯设置。':cases[s.n][1])+'</p>');
   setup(root,s);
   $(root,'.qm-reset').onclick=()=>{s=initial(s.n);render('.qm-reset')};
   root.querySelectorAll('[data-pkg]').forEach(b=>b.onclick=()=>{s.pkg=b.dataset.pkg;render('[aria-pressed=true]')});
   root.querySelectorAll('[data-key]').forEach(el=>{
     const k=el.dataset.key;
     const update=()=>{
       if(k==='n')s=initial(+el.value);
       else s[k]=k==='r'?+el.value:el.value;
       
       if(['FCI','MP2'].includes(s.method))s.job='sp';
       if(!engines(s).includes(s.pkg))s.pkg=engines(s)[0];
       render('[data-key="'+k+'"]');
     };
     if(k!=='r'){el.onchange=update;return}
     el.oninput=()=>{
       s.r=+el.value;$(root,'.qm-bond output').textContent=s.r.toFixed(2)+' a₀';
       $(root,'.qm-config svg').outerHTML=drawing(s);
       const pre=$(root,'pre'),offset=pre.scrollTop;
       renderCode(pre,s);pre.scrollTop=offset;
       $(root,'.qm-filebar b').textContent=filename(s);
       window.chemNotes.command($(root,'.qm-how code'),command(s));
       $(root,'.qm-read').innerHTML='<b>读结果</b> '+output(s);
       $(root,'.qm-explain').textContent=s.r===current.r&&!changed?cases[s.n][1]:'初始键长已改变，输入文件中的坐标也会跟着更新。';
     };
     el.onchange=update;
   });
   if(focus)$(root,focus)?.focus({preventScroll:true});
 };
 render();
}
if(typeof window==='undefined'){
 module.exports={initial,cases,engines,writers,filename,manual,command,output,summary};
 return;
}
window.chemQM={initial,cases,engines,writers,filename,manual,command,output,summary,packages};
window.addEventListener('DOMContentLoaded',()=>{
 const root=document.querySelector('#qm-explorer');
 if(root)explorer(root);
 else if(document.body.hasAttribute('data-chapter'))chapterView(+document.body.dataset.chapter);
 else if(document.querySelector('.qm-entry')){
   const input=document.querySelector('.catalog-tools input');
   input.placeholder='搜索章节、方法或软件';
   document.querySelectorAll('.phase-rows .course-card').forEach((card,n)=>{
     const s=initial(n),badge=document.createElement('small');
     badge.textContent=packages[s.pkg][0].split(' ')[0];
     badge.title=summary(s);
     card.dataset.search+=' '+[summary(s),cases[n][0],...engines(s).map(k=>packages[k][0])].join(' ').toLowerCase();
     card.querySelector('strong').after(badge);
   });
 }
});
})();

