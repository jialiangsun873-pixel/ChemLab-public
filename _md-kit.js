// Each block is tagged with the chapter that introduced or replaced it.
// Standalone 1D teaching model, independent of the 2D simulation controls.
window.mdKit = function(n){
 const blocks=[];
 function add(version,source,end=11){
   if(version<=n&&n<=end)blocks.push({version,source});
 }
 add(0,`# 一维 MD · 约化单位，质量均为 1
dt = 0.005
step = 0`);
 add(0,`x, v = [8.0], [1.8]`,1);
 add(2,`x, v = [4.0, 5.4], [0.0, 0.0]`,6);
 add(7,`x = [0.5, 1.7, 3.1, 4.3, 5.6, 6.95]
v = [0.1, -0.2, 0.3, -0.1, 0.2, -0.3]`);
 add(0,`N = len(x)`);
 add(5,`L = 8.0  # 周期盒长`);
 add(9,`rc = 2.5
shift = 4 * (rc**-12 - rc**-6)  # 截断处势能移到零`);
 add(5,`
def image(d):
    return d - L * round(d / L)  # 最近镜像`);
 add(10,`
skin = 0.4
reference = []
neighbors = []

def pairs():
    # 位移超过缓冲层的一半就重建，用未折回的坐标比较
    if not reference or max(abs(a-b) for a,b in zip(x, reference)) >= skin/2:
        reference[:] = x
        neighbors[:] = [(i,j) for i in range(N) for j in range(i+1, N)
                        if abs(image(x[i]-x[j])) < rc+skin]
    return neighbors`);
 add(2,`
def forces():
    f = [0.0] * N`);
 add(6,`    potential = 0.0`);
 add(2,`    for i, j in ((a,b) for a in range(N) for b in range(a+1, N)):`,9);
 add(10,`    for i, j in pairs():`);
 add(2,`        d = x[i] - x[j]`,4);
 add(5,`        d = image(x[i] - x[j])`);
 add(2,`        pair = -1.8 * (abs(d) - 1.0) * d/abs(d)  # 弹簧力`,2);
 add(9,`        if abs(d) >= rc:
            continue  # 缓冲层里的粒子不一定受力`);
 add(3,`        s = d**-6
        pair = 24 * (2*s*s - s) / d  # LJ 力替换弹簧力`);
 add(6,`        potential += 4 * (s*s - s)`,8);
 add(9,`        potential += 4 * (s*s - s) - shift`);
 add(2,`        f[i] += pair
        f[j] -= pair`);
 add(2,`    return f`,5);
 add(6,`    return f, potential

def energy(u):
    return 0.5 * sum(a*a for a in v) + u`);
 add(2,`
f = forces()`,5);
 add(6,`
f, u = forces()`);
 add(7,`e0 = energy(u)
max_error = 0.0`,7);
 add(8,`target = 0.2  # 固定动能示范，会抑制温度涨落`);
 add(11,`start = x.copy()
bins = [0] * 20
dr = L / (2 * len(bins))`);
 add(0,`
step += 1`,3);
 add(2,`for i in range(N):
    v[i] += dt * f[i]  # 先按受力更新速度`,3);
 add(1,`for i in range(N):
    x[i] += v[i] * dt`,3);
 add(4,`
for step in range(1, 1001):
    for i in range(N):
        v[i] += 0.5 * dt * f[i]
        x[i] += v[i] * dt`);
 add(4,`    f = forces()  # 新位置的力`,5);
 add(6,`    f, u = forces()  # 新位置的力和势能`);
 add(4,`    for i in range(N):
        v[i] += 0.5 * dt * f[i]`);
 add(7,`    max_error = max(max_error, abs(energy(u) - e0))`,7);
 add(8,`    temp = sum(a*a for a in v) / (N-1)  # 总动量为零
    scale = (target / temp)**0.5
    v = [a*scale for a in v]`);
 add(11,`    for i in range(N):
        for j in range(i+1, N):
            r = abs(image(x[i] - x[j]))
            bins[min(int(r/dr), len(bins)-1)] += 1`);
 add(0,`print("步数", step, "初始位置", x, "速度", v)`,0);
 add(1,`print("步数", step, "位置", x, "速度", v)`,4);
 add(2,`print("第一步用的力", f, "总动量", sum(v))`,3);
 add(5,`print("步数", step, "盒内位置", [a % L for a in x])`);
 add(5,`print("跨边界距离", round(abs(image(0.2 - 7.8)), 3))`,5);
 add(6,`print("总能量", energy(u), "总动量", sum(v))`);
 add(7,`print("最大能量偏差", max_error)`,7);
 add(8,`print("末态温度", sum(a*a for a in v)/(N-1))`);
 add(9,`print("范围内对数", sum(abs(image(x[i]-x[j])) < rc for i in range(N) for j in range(i+1, N)))`);
 add(10,`print("当前候选对数", len(neighbors))`);
 add(11,`# 一维均匀参考分布，每个箱子预期计数相同
expected = step * N * (N-1) / 2 / len(bins)
print("一维 g(r)", [round(count/expected, 3) for count in bins])
print("末帧 MSD", sum((a-b)**2 for a,b in zip(x, start))/N)`);
 return blocks;
};
