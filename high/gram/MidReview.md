# 九阶中段 D、E 的谱侧反查

## 核对结论及范围

以 Proof9 下 verify.py 的 middle 分支和相应两种谱验证器为准。核过 95 张 D 表及 35 张 E 表的格式、空间接口、全盒覆盖、第 23 行定价和第 35 行的承兑额度。另取两族各自承兑最紧的一表，独立代入谱矩阵及尾部复核。未发现这些步骤会把不足的谱上界判作充足。

实际适用域是均匀有限符号立方体、平衡符号 $g$、$a\in[.425,.85],\,m\le.30,\,w\in[.52,.677]$。这里 $m$ 为最大一次系数绝对值，$w$ 为一次质量。可取任意 $g$，没有单调或压缩假设。沿用 Background81.md 的第 4 至 6 节基础行时，改用九阶 $R=(1+h)^9$、除数 9，启用第 23 行，加上 powerC 所列诸行。所用偶层界还依赖 prior/audit6/small/Bands.md 及其验证器。本文不重证该引理，也不承担全套空间复算。

若同表谱上界为 $U$，空间下界通过 $U+.0001$，可得
$$
 D_9(a)-\frac{2a(1-a^2)}9 p_{32}(a)D_9'(a)\ge .0001,\qquad D_9=256\Delta_9.
$$
这给出驻点下界。要从这里推出全区间结论还要单独处理相应区间的端点。程序的 partial 只复算已在目录中的表，inventory 只查清单及覆盖。下述小核查没有替代正式的 middle 全量复跑。

复核版本的 SHA256 如下。末行由附录脚本按文件名排序，以各文件名、单空格、小写十六进制摘要、换行依次拼接后再作摘要。

|对象|SHA256|
|---|---|
|verify.py|E0D8800F258241F5E9C52E396B3A39AA726C312886B9D4A4DEB13126821F976F|
|spectrum/powerD.py|AC19202F925237623DA142E5408257256440D61F0E9B39D978FF998B0D8C90C8|
|spectrum/powerE.py|5C197B3CE4CF9A12F116CAA7334E8AD6511B7DF28AEDF46D8C327B4BE725CC52|
|center/powerC.py|7F9891144AB8EFB8D6C7EE42B56F09A9BCF3EAE58BEAC51253A4886AD8B46BEA|
|low/m10/FirstLevel.md|6C42B5A2ABAB7679B272E84A7AD9DC07059326834111B46F259F208FDA284351|
|prior/audit6/small/Bands.md|E4662323632C44ABDFE95D563D468472AF3DCF07BFDCBDDD31CECA7011A87B78|
|middle 共 130 表|e927ddb6c70359ad102cecb3162041d6fc97fadc8211b0f3167b50b10af9e91d|

## 第 23、35 行怎样共用一次估计

令 $c_i=\mathbb E gX_i,\ L=\sum c_i X_i,\ S_j=\sum_i c_i^j,\ \ell\le w\le W,\ m_-\le m\le M$。设 $A=M^2w-S_4\ge0$，先取 $\ell>0$。用 FirstLevel.md 的随机平滑后，在低频上将 $G-PQ$ 除以频率平方，积分上界中的三项系数为 $S_4/12,S_6/24,S_4/(6w)$，对应高斯半直线矩的相对因子为 $1/w,3/w^2,1$。这给出
$$
 \mathbb E|L|\le c_0\left[\sqrt w+
 \frac{S_4}{4w^{3/2}}+\frac{S_6}{8w^{5/2}}
 +\frac{M^2}{\sqrt w}R(M/\sqrt w)\right],\quad c_0=.797885 ,
$$
其中
$$
 R(x)=.798x e^{-1/(2x^2)}
 +.798\cdot.858\left(\frac{2e^{-\pi^2/(16x^2)}}{\pi^2}+1.773 x(.08+.18x^2)\right),
 \qquad T(x)=\tfrac14+x^2/8+R(x).
$$
高斯尾和周期积分正项随 $m$ 不降，故可以 $M$ 替代。关键在于先把整体非负上界因子 $\sqrt{2/\pi}$ 提至 $c_0$，然后才扣去余量。单独把负补偿项的系数调大将缺乏依据。

由 $S_6\le M^2 S_4$ 和 $S_4=M^2w-A$，
$$
 \mathbb E|L|\le c_0\big[\sqrt w+M^2 T(M/\sqrt\ell)/\sqrt w\big]-2\gamma A,
 \qquad
 \gamma=\frac{c_0(2W+M^2)}{16W^{5/2}} .
$$
扣除量的系数取 $W$ 时最小。令 $b=(\ell+W)/2$，$I_d=[d=1],E_d=[d\ \mathrm{even}]$。在 $w$ 上先取切线 $\sqrt w\le(w+b)/(2\sqrt b)$。对 $1/\sqrt w$，D 取常数 $1/\sqrt\ell$，E 取
$$
 B(w)=\frac{W-w}{W-\ell}\frac1{\sqrt\ell}
      +\frac{w-\ell}{W-\ell}\frac1{\sqrt W}.
$$
这是凸函数的弦，退化盒取常数。两个端点各自向上取整仍给上界。将上述仿射式外推至 $w=I_d$ 得第 23 行系数 $Y_d$，最后逐项上取。切线及弦线只须在真实 $w$ 上正确，因为 $\sum\mu_d=1,\ \sum\mu_d I_d=w$，其中 $\mu_d=\|g_d\|_2^2$。外推时一个弦权可能为负，不能据此逐级解释成 $I_d$ 处的倒平方根界。使用 $\ell=0$ 时应舍弃修正和 $\gamma$，改用 Cauchy 和 $\sqrt w$ 的切线。

程序以 Machin 交错级数给 $\pi>3.14159265358979$，代入即有 $c_0^2\pi>2$。倒平方根采用 $10^{-18}$ 单位的整数平方根上包络。衰减函数对非负 $z$ 用正指数 56 次 Taylor 部分和的倒数上界，向上取至 $10^{-24}$，将较小的圆周率代入指数和分母均使上界增大。第 30 行中 $M=.30$，指数前因子为零。代码仍计算 50 次 Taylor 和，正自变量 $z\le4.9$ 时加上 $z^{51}/(51!(1-z/52))$ 的几何余项，负自变量时偶次截断已在上方。

记 $S(u)=(W+\ell)u-W\ell$，$H(u)=2bu-b^2$。由 $H(w)\le w^2\le S(w)$，
$$
 \mathbb E L^4=3w^2-2S_4\le3S(w)-2M^2w+2A.
$$
故对 $0\le p_{35}\le\gamma p_{23}$，按质量求和的第 23、35 行联合价格取
$$
 p_{23}Y_d+p_{35}(3S(I_d)-2M^2 I_d).
$$
更一般地，端点在原整数尺度写 $B=\min((P_{35})_+,\lfloor\gamma P_{23}\rfloor),\ N=\min(0,P_{35})$。剩余 $P_{35}-B-N\ge0$ 用 $3S(I_d)-2m_-^4$，负项 $N$ 用下界 $3H(I_d)-2M^2 I_d$。故相对于全部乘子先用剩余部分价格，B、N 的两条改正分别是 $2m_-^4-2M^2 I_d$ 及前者减 $3(W-\ell)^2/4$。两条虚拟列各自插值，三部分的符号和承兑限制都是仿射条件，故端点足够。谱程序容许负 $P_{35}$，但目前空间 prepare 拒绝它，整套复算只接受非负的第 35 行。

本批 260 个端点都满足 $0<P_{35}=B$，直接核对
$$
 256W^5P_{35}^2\le [c_0 P_{23}(2W+M^2)]^2 .
$$
左右两侧比值在 D 的最大值约 .999962394，在 E 约 .999962232，均位于下表相应左端。不能用浮点阈值代替此项。第 37 行用边四次项与 $L^4$ 消去 $S_4$，第 38 至 45 行用三阶投影自身配方和 $S_6\le M^2 S_4$，第 59 行是 $L^4$ 的精确零阶及二阶分解。均无第二次用第 23 行的负补偿。

## 第 74 行和拼接

由 Bands.md 的第二个上界，$m\le.30$ 时 $w+.2\sum_{2\mid d}\mu_d<.677$。平衡保证常数项为零。因此 E 加的空间量为零，谱价格取 $p_{74}(.677-I_d-.2E_d)$，$p_{74}\ge0$。容许部分层为负，按真实质量求和后非负。它进入一阶、二阶、三阶和两类极限。D 的第 74 个零基索引已是首个切点，E 从 75 开始。E 验证器把 $m_h\le.30$ 作为硬限制，并对两端索引 74 强制非负。verify.py 先以全表求谱，再对两端各删除该索引后传给 powerC，所有后续切点和辅助槽齐移一位。所有 70 个 E 端点的此项严格为正，改表后 D 的格式与空间 prepare 均通过。

verify.py 从真实参数端点划分 225 个闭格，每格要求单张表包含整个闭格。附录另在三条质量带 $[.52,.61],[.61,.65],[.65,.677]$ 上各只取能覆盖整条质量带的表，按左端排序合并相关区间。三带均无缺口且每表的 $m$ 均覆盖 $[0,.30]$。方法不要求邻窗乘子连续。

## 有限矩阵和整数判定

令 $D$ 为表内 dim，$G_d=g_d$，$P_d,R_d$ 为 $Lg_{d-1},Lg_{d+1}$ 在第 d 层的投影，$M_d=P_d+R_d$。逐坐标 Cauchy 和伴随给 $\|P_d\|^2\le dW\mu_{d-1},\ \|R_d\|^2\le(d+1)W\mu_{d+1}$。零阶 $M_0=w$，$(Lh)_0=aw$，$(Lj)_0=0$。零阶系数 $c=p_{54}+a p_{56}+a^2p_{58}+p_{59}+p_{60}$ 乘 $w^2$，用 $H(w)$ 代 $w^2$ 时另收 $\max(0,\sup c)(W-\ell)^2/4$，已包括未指定符号的情形。第 62 至 65 行均含 $(Lj)_d$，零阶无新增费用。

首条相邻边已从空间消去，$2\le d<D$ 的边在 $G_dR_d$、$G_{d+1}P_{d+1}$ 各分一半，$d=D$ 全留在 $G_DR_D$。同一自由辅助乘子在一条边两端一加一减。最后一层第二槽以 $-\|R_D\|^2/((D+1)W)$ 进入有限段，配套的 $+\mu_{D+1}$ 进入尾段首层。奇层 $G_d M_d$ 的乘子贯穿两段，利用 $\mathbb E oLe=0$。交换子项由
$$
 \|P_{d+1}\|^2-\|R_{d-1}\|^2
 =\sum_{|S|=d}\widehat g(S)^2(w-2\sum_{i\in S}c_i^2)
$$
夹在 $(\ell-2\min(dM^2,W))\mu_d$ 和 $W\mu_d$ 之间。谱中加入的辅助量之和非负。

共同 Bernstein 次数为 $\max(10,2D+4)+1$。第 32 行含到十次，$s^2a^{2D}$ 及 $s a^{2D+2}$ 到 $2D+4$ 次，端点乘子再增一次。time 在齐次展开后乘相应二项式倒数，所有列共用控制序号。scale 是公分母乘 $Z=3\cdot10^{30}$，scaled 逐项拒绝不能整除的常数。唯一显式 int 转换的两个交叉系数在整数控制上至多带一个 2 分母，而 $Z/10^4$ 为偶整数。$Z/10^8$ 亦是整数。scale 被 $10^{16}\cdot10^4$ 整除，故对角平移不丢低位。

取 $P_d=dW P',R_d=(d+1)W R'$，首层 $P_1=0$。全部一、二阶主子式和三阶行列式均验证后，才得到
$$
 Q_d\le\lambda(\|G_d\|^2+\|P_d\|^2/(dW)+\|R_d\|^2/((d+1)W)).
$$
每次提高非负 $\lambda$ 保留先前通过的矩阵。总费用至多 $(3-\ell)\lambda$，最后一项从第 2 层质量开始。附录按独立公式检查全部抽样表控制矩阵，用物理量直接代入六组坐标检查转录。

## 尾界

对 $d>D$ 写 $u=a^{d-1},s=1-a^2$。保留
$$
 (Lh)_d=u(M_d-sR_d),\qquad
 (Lj)_d=su[(d-2)M_d+(2-ds)R_d].
$$
这是将 $P_d=M_d-R_d$ 直接代入得到的。对 $D<d\le K$ 的二次式写作
$$
 A G^2+B GM+C M^2+\alpha GR+J MR+F R^2.
$$
令 $v=\eta-\overline C>0$，$\eta\ge0$。先用上端 $\overline C$，再完成 $M$ 的平方，除 $\eta M^2$ 外新增 $B^2/(4v),BJ/(2v),J^2/(4v)$，依次加在 $G^2,GR,R^2$ 上。使用带符号区间计算 $BJ$ 后再与 $\alpha$ 合并取模。$R^2$ 新系数的正部乘 $(d+1)W$ 转入下一层，$GR$ 新系数模长的平方乘 $(d+1)W/4$ 是相邻非对角的平方上界。尾段自 $D+1$ 开始，未重复第 D 条边。

乘积取四角，负值的整除用 Python 向下取整及 $-\lfloor-x\rfloor$ 向上取整，Schur 除法始终上取以得到枢轴下界。所有前导枢轴严格正、末枢轴非负足够。程序检验 $K+1,K+2$ 两个纯奇偶极限，其中首个仍承担第 K 条边和转移费，额外更高阶只有这两个对角重复。留下非负上界 $\rho$，连同 $\sum_{d>D}\|M_d\|^2\le w-w^2$，费用为 $(1-\ell)\rho+\eta\max_{\ell\le w\le W}w(1-w)$。多组 $\eta$ 都单独验证，取最小有效值不需再假定最优性。

对 $d>K$ 单独支付指数部分。记 $p_*$ 为全部端点乘子绝对值最大值、$h_*$ 为相关上端，以 $p_*(K+2)^2 h_*^K$ 为单位。条件 $(K+2)^2h_*\le(K+1)^2$ 使 $(d+1)^j h_*^{k(d-1)}$ 在 $0\le j\le2k$ 时递减。每层原对角的余量由 $1+1+(d-1)+(d-1)+(1+d)+(d-1)^2$ 倍 $p_* h_*^{d-1}$ 控制，合计可用 10 个单位。七边合并系数模长至多 $7dp_*h_*^d$，乘 $(d+1)\sqrt{\mu_d\mu_{d+1}}$ 再求和至多 7 个单位。由升降范数得
$$
 \sum_{d>K}\|(Lh)_d\|^2\le4(K+2)h_*^{2K},\qquad
 \sum_{d>K}\|(Lj)_d\|^2\le4(K+2)^3h_*^{2K}.
$$
故 $M(Lh),(Lh)^2,M(Lj),(Lh)(Lj)$ 合计至多 $2+4+2+4$ 个单位。总共至多 29 个单位，程序检查 40 个单位不超过 $10^{-10}$，足额。第 23、35、74 行的虚拟列均没有指数衰减项，已进奇偶极限。最终上取至 $10^{-12}$。

## 抽样记录和复跑

|表|D|K|谱上界|$\eta$|$\rho$|
|---|---:|---:|---:|---:|---:|
|D_6500_6770_7200_7225.json|36|137|.009486819451|0|0|
|E_6500_6770_7100_7200.json|32|133|.047430572751|0|.0902286856213207|

两表的每一层每一 Bernstein 控制都另核了主子式。在各自局部参数 $0,1/3,1$，按未展开的物理量计算有限段六组代值，逐项吻合。尾段在同样三个点按 $M,R$ 三组代值恢复二次式系数，代回原程序给的 $\eta,\rho$，将枢轴向下取至 $10^{-32}$，仍逐层通过。抽样核对检验的是转录，连续参数的依据是上面的控制与区间论证。

下方代码可用 Python 3.12 在 Proof9 作工作目录以标准输入运行，带 -B 且开启断言。脚本会读取全部 130 张表，只对上面两张计算实际的谱上界，不运行空间叶。重复核验使用现成验证器的 finite 和 tail 返回的候选费用，另行重建检验式。脚本针对本批 $\ell>0,m_-=0,M=.30$ 且第 35 行全部可承兑的情形。

~~~python
import verify as v
from spectrum import powerD as D, powerE as E
from center import powerC as C
from fractions import Fraction as F
from math import factorial, isqrt, comb
from collections import Counter
from hashlib import sha256
files=v.specs('middle')
h=sha256()
def rm74(t):
    return dict(t,**{j:t[j][:74]+t[j][75:] for j in ('left','right')})
def ceilq(x,k=24):
    return F(-((-x*10**k)//1),10**k)
def root(x):
    u=F(isqrt((x*10**36)//1),10**18)
    assert u*u<=x<(u+F(1,10**18))**2
    return u+F(1,10**18)
def expm(x):
    return ceilq(1/sum(x**j/factorial(j) for j in range(57)))
c=F('.797885')
def coeff(L,H,b,e):
    q=(L+H)/2
    x=b*root(1/L)
    p=F('3.14159265358979')
    T=F(1,4)+x*x/8+F('.798')*(x*expm(1/(2*x*x))+F('.858')*(2*expm(p*p/(16*x*x))/p**2+F('1.773')*x*(F('.08')+F('.18')*x*x)))
    def price(w):
        return c*(root(1/q)*(w+q)/2+T*b*b*root(1/(w if e else L)))
    slope=(price(H)-price(L))/(H-L)
    return [ceilq(price(L)+(i-L)*slope) for i in (0,1)]
stats=Counter()
bands={(5200,6100):[],(6100,6500):[],(6500,6770):[]}
ratios={'D':[],'E':[]}
for f,mode in files:
    h.update((f.name+' '+v.sha(f)+'\n').encode())
    t=v.read(f)
    e=mode=='E'
    spec=E if e else D
    n=spec.validate(t)
    s=rm74(t) if e else t
    assert D.validate(s)==n-e
    C.prepare(s)
    L,H,b=(F(t[k],10000) for k in ('wl','wh','mh'))
    assert t['ml']==0 and b==F('.30') and 0<L<H
    assert tuple(reversed(coeff(L,H,b,e)))==spec.firstlevel(L,H,b)
    for (lo,hi),ranges in bands.items():
        if t['wl']<=lo and t['wh']>=hi:ranges.append((t['lo'],t['hi']))
    for key in ['left','right']:
        p=t[key]
        B,N=spec.split35(p,L,H,b)[-2:]
        assert N==0 and 0<=B<=p[35]
        rhs=(c*p[23]*(2*H+b*b))**2
        assert 256*B*B*H**5<=rhs
        if B<p[35]:assert 256*(B+1)**2*H**5>rhs
        assert rhs>0 and 0<p[35]==B
        ratios[mode].append((256*B*B*H**5/rhs,f.name,key))
        if e:assert p[74]>0
        stats[(mode,B<p[35])]+=1
print(h.hexdigest(),stats)
for mode,A in ratios.items():
    print(mode,max(A))
for ranges in bands.values():
    x=4250
    for lo,hi in sorted(ranges):
        assert lo<=x
        x=max(x,hi)
    assert x>=8500

signs=[(1,0,0),(0,1,0),(0,0,1),(0,1,1),(1,0,1),(1,1,0)]
for nm in ('D_6500_6770_7200_7225.json','E_6500_6770_7100_7200.json'):
    e=nm[0]=='E'
    spec=E if e else D
    t=v.read(v.top/'middle'/nm)
    L,W,b=(F(t[k],10000) for k in ('wl','wh','mh'))
    m=(W+L)/2
    U=3*L-2*b*b
    A=coeff(L,W,b,e)
    Dm=t['dim']
    n=74+e+len(t['cuts'])
    def j(d):return n+2+5*(d-1)
    rec=[[] for d in range(Dm+1)]
    def save(d,scale,u):
        assert all(type(x) is int for x in u)
        rec[d].append((scale,u))
    finite,tan,lim=spec.finite(t,n,save)
    tail,K,eta,rho=spec.tail(t,n,lim)
    upper=ceilq(finite+tan+tail,12)
    assert upper==spec.upper(t)
    print(nm,Dm,K,upper,eta,rho)
    lam=finite/(3-L)
    N=len(rec[1])-1
    assert N==2*Dm+5
    for d in range(1,Dm+1):
        for den,(gg,gp,gr,pp,pr,rr) in rec[d]:
            x=lam*den-gg
            y=d*W*lam*den-pp
            z=(d+1)*W*lam*den-rr
            assert min(x,y,z)>=0 and min(4*x*y-gp*gp,4*y*z-pr*pr,4*x*z-gr*gr)>=0
            assert 4*x*y*z>=gp*gr*pr+x*pr*pr+y*gr*gr+z*gp*gp
    for tau in (F(0),F(1,3),F(1)):
        a=(t['lo']*(1-tau)+tau*t['hi'])/10000
        r=a*a
        s=1-r
        p=[(l*(1-tau)+u*tau)/10**9 for l,u in zip(t['left'],t['right'])]
        wt=[comb(N,k)*tau**k*(1-tau)**(N-k) for k in range(N+1)]
        zero=p[54]+a*p[56]+r*p[58]+p[59]+p[60]
        assert tan>=zero*(W-L)**2/4
        def diag(d,stop=False):
            q=int(d%2==0)
            i=int(d==1)
            T=0 if stop else a**d
            J=s*(d-1)*T
            z=p[0]+p[8]*q+p[13]*(1-T*T-s*d*T*T/r)
            z+=p[5-q]*T*T+p[7-q]*T+p[10-q]*J*T+p[12-q]*J+p[21-q]*J*J
            z+=i*(p[15]+p[16]+a*p[17]-a*p[24]-s*a*p[36])
            z+=p[23]*A[i]+p[25]*(W-i)+p[29]*(i-L)+p[30]*(F('.75')-i-F('.43')*q)
            z+=p[32]*a*s*((1+a)**8-(1-a)**8)/2
            z+=p[35]*(3*((W+L)*i-L*W)-2*b*b*i)+(zero-3*p[37]*s*r*r)*m*(2*i-m)
            cubic=m*m*(6*m-9*U)+18*m*(m-U)*(i-m)+max(0,18*W-9*U)*(W-L)**2/4
            for k,x in enumerate([200,400,600,850,1000,1250,1500,2000],38):
                z+=p[k]*((d==3)+cubic*F(x,1000)**2)
            for k,x in enumerate([1,1,3,3,8,8,24,24],66):
                z+=p[k]*r*s*(F(2,x)*(d==2)+F(x,4)*(W*(3*(W-L)+4*b*b))**2)
            if e:z+=p[74]*(F('.677')-i-F('.2')*q)
            if d==Dm+1:z+=p[j(Dm)+1]
            return z
        def edge(d):
            if d<=1:return 0
            even,odd=sorted([d,d+1],key=lambda x:x%2)
            E1,O1=a**even,a**odd
            E2,O2=s*(even-1)*E1,s*(odd-1)*O1
            return sum(i*h for i,h in zip(p[46:53],(E1,O1,E2,O2,E1*O1,E2*O1,E1*O2)))
        def val(d,g,u,v):
            P=d*W*u*(d!=1)
            R=(d+1)*W*v
            y=diag(d)*g*g
            q=int(d%2==0)
            M=P+R
            H=P*a**(d-1)+R*a**(d+1)
            J=s*((d-2)*P*a**(d-1)+d*R*a**(d+1))
            y+=p[53+q]*M*M+p[55+q]*M*H+p[57+q]*H*H+p[62+q]*M*J+p[64+q]*H*J
            y+=p[n+1]*(1-q)*g*M
            y+=g*(edge(d-1)*P/2+edge(d)*R/(1 if d==Dm else 2))
            if d==2:y+=p[59]*P*P+p[60]*M*P+p[61]*g*P
            if d<Dm:y+=p[j(d)]*g*R+p[j(d)+1]*g*g
            if d>1:y+=-p[j(d-1)]*g*P+p[j(d)+2]*g*g-p[j(d-1)+1]*P*P/(d*W)
            y-=(p[j(d+1)+2] if d<Dm else p[j(Dm)+1])*R*R/((d+1)*W)
            for k in range(max(2,d-1),min(Dm,d+2)):
                H0=(g*g if d==k else F(0))
                J0=(P*P if k==d-1 else -R*R if k==d+1 else F(0))
                y+=p[j(k)+3]*(W*H0-J0)+p[j(k)+4]*(J0-(L-2*min(k*b*b,W))*H0)
            return y
        for d in range(1,Dm+1):
            q=[sum(z*F(U[i],den) for z,(den,U) in zip(wt,rec[d]) if z) for i in range(6)]
            for g,u,vv in signs:
                z=sum(x*y for x,y in zip(q,(g*g,g*u,g*vv,u*u,u*vv,vv*vv)))
                assert z==val(d,g,u,vv),(d,tau,z-val(d,g,u,vv))

        maxp=F(max(map(abs,t['left']+t['right'])),10**9)
        hi=F(t['hi'],10000)
        assert (K+2)**2*hi<=(K+1)**2 and 40*maxp*(K+2)**2*hi**K<=F(1,10**10)
        pivot=None
        spill=square=F(0)
        for d in range(Dm+1,K+3):
            q=int(d%2==0)
            B=p[n+1]*(1-q)
            def joint(M,R):
                h1,h2=(F(0),F(0)) if d>K else (a**(d-1)*(M-R),a**(d+1)*R)
                H=h1+h2
                J=s*((d-2)*h1+d*h2)
                return p[53+q]*M*M+p[55+q]*M*H+p[57+q]*H*H+p[62+q]*M*J+p[64+q]*H*J
            cc=joint(1,0)
            rr=joint(0,1)
            cr=joint(1,1)-cc-rr
            u=eta-cc
            assert u>0
            dd=diag(d,d>K)+spill+B*B/(4*u)
            pivot=-ceilq(-(rho-dd-(square/pivot if pivot is not None else 0)),32)
            assert pivot>0 or (d==K+2 and pivot==0)
            co=(edge(d) if d<=K else F(0))+B*cr/(2*u)
            square=co*co*(d+1)*W/4
            spill=max(0,rr+cr*cr/(4*u))*(d+1)*W
        assert spill==square==0
    print('passed')
~~~

