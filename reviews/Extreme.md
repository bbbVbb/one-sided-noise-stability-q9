# 九阶独立反方审查

本文检查 [主稿](../Paper.md) 所述比较在极端函数、边界及高维情形下的适用性。我没有发现可推翻该比较的反例或所查归约中的实质错误。下文分开记录数学核对、真实函数抽样及中段乘子检验。

## 数学核对

* 对同一张平衡真值表，第一层参数 $w,m$ 与 $a$ 无关。$D=256\Delta_9$ 是多项式，逐项求导给出 $Y-\mathbb EX=(2as/9)D'$。在 $m\le.60$ 的闭段 $[.28,.99]$，端点下界分别为 $.000784$ 和 $.000995$。中间任一分箱交界若成为全段内点最小值，也须满足 $D'=0$。在 $.60\le m\le.70$ 的 $[.28,.93]$ 上，左端至少为 $.0036\delta$，右端至少为 $256(.07)\delta/500$，补块至少为 $256(.68)\delta/51200=.0034\delta$，其余内点极小值至少为 $.001\ge.005\delta$。各分支只需要主稿列明的端点及驻点下界。$a=0,1$ 直接取等，$\rho<0$ 通过反射输入处理，不改变要比较的输出标签。
* [近坐标](../near9/Near9.md) 的两片 $k,l$ 有同一均值 $\delta$。交集质量 $\tau$ 在指数矩中给出的修正为 $-\tau(1-e^{-8r})(1-e^{-10r})\le0$。即使 $k=l$ 也成立。[近多数](../major/Major.md) 的四片有序上界只在估计增量时用前面所有指标都为一的上界，无需嵌套性。平衡保证增删质量相等。高质量分支中 $.40\le m\le.50$ 用 $.700$ 门槛，$.50\le m\le.55$ 用 $.690$ 门槛，后者在所需 $a\ge.42$ 已进入 $.08$ 邻域的适用段。
* [梯度](../span9/Four.md) 可在给定顶点后按各坐标条件一阶系数的符号选方向，三、四阶矩使用的是独立偏置符号。配合 [四点接口](../flip/Interface.md) 的绝对半差及 $1+f\ge0$，无需任何坐标上单调。哑位只固定新增坐标系数为零。高侧偏置帽只允许在 $a\ge.40$ 时调用，参见 [低段](../outskirts/LowBand.md) 在 $.40$ 处分开处理的说明。
* 在 [中段全谱](../spectrum/PowerC.md) 的尾部，令 $M_d=(Lg)_d$。布尔性给出 $\sum_{d>D}\|M_d\|_2^2\le\mathbb E L^2g^2-w^2=w-w^2$。用升降阶范数界，若 $(K+2)^2 h\le(K+1)^2$，则 $(d+1)^3h^{2d-2}$ 在 $d>K$ 递减。故 $\sum_{d>K}\|(Lj)_d\|_2^2\le4(K+2)^3h^{2K}$，该估计不随实际维数增大而恶化。此处 $h$ 是相关上端。主稿只主张每个正有限维，不需对递增维数交换极值与极限。
* 插值多项式 $P$ 在 $p,q$ 两处同时匹配函数值和导数。令 $R=P-t^b$，$2<b<9$。在变量 $t^7$ 下，$R''$ 是仿射函数减严格凹幂，两个内根使仿射函数斜率和截距都为正。由两处相切及 Rolle 定理，$R\ge0$。$R$ 在 $[0,p]$ 凸给出 $A+pC\le0$，结合 $A\ge0$ 得 $A+C\le0$，故 $B+F\ge1$。在中段使用 $\delta rs\le1/8$ 即得统一分母 $320000$。

## 可复算的两项检查

在 29 个有理相关点上直接算 12 个实例，共 348 次。$a$ 的分母为 $10^4$，分子见程序。多数函数用观察到的正号个数分组，并用二项卷积计算后验。近坐标例从首坐标指示函数出发，在负片的全正尾点加一，在正片的全负尾点或全正尾点删一。后者在首坐标上存在反向跳变。两例均有 $m=1-4/2^n$，其余系数绝对值至多 $4/2^n$。1000 位奇偶函数由唯一非零 Walsh 项给出后验。

12 位例为 $\operatorname{Maj}_5(X_1,X_2,\operatorname{Maj}_3(X_3,X_4,X_5),\operatorname{Maj}_3(X_6,X_7,X_8),H_4(X_9,\ldots,X_{12}))$。末组至少三正或正位集合为 $\{1,2\},\{3,4\},\{1,3\}$ 时取正。脚本构造真值表，分别验正标签和补标签，核对平衡以及 $(m,w)=(3/8,297/512)$，然后逐位施加噪声。全程用整数交叉乘积比较 $R_9=\Delta_9/(\delta rs)$ 与 $1/320000$。各行取样最小值如下，显示值向下截断。

|实例|维数|取得取样最小值的 $a$|$R_9$|
|---|---:|---:|---:|
|多数|3|.45|.0382168628|
|多数|5|.425|.0458058926|
|多数|9|.42|.0494996586|
|多数|33|.40|.0496872643|
|多数|65|.40|.0488648266|
|近坐标，尾点相反|10|.0001|.2757568572|
|近坐标，尾点相同|10|.0001|.2807007059|
|近坐标，两种尾点分别核对|100|.0001|.2812500225|
|奇偶|1000|.0001|.1406250063|
|非自对偶复合，两个标签分别核对|12|.0001|.0944824234|

另读 [中段表](../middle) 的全部 130 份 JSON。按主稿第 7 节，令 $D=10000$，$W,M$ 在下式中指**放大 $D$ 倍的整数**，$X,Y$ 为同刻度放大的第 23、35 行乘子。在每份表的左右两端分别核验 $X,Y\ge0$ 及
$$
256 W^5Y^2 10^{12}\le D\cdot797885^2 X^2(2WD+M^2)^2 .
$$
这等价于正文 $0\le\lambda_{35}\le\gamma\lambda_{23}$。固定参数盒内 $\gamma$ 不变，乘子随相关仿射，故端点足够。260 个端点均通过。

## 复算与局限

在包含主稿的目录用 PowerShell 和 Node.js 24 运行。下面命令只读本文和中段表，直接从标准输入执行程序。每行最后两列为 $10^4a$ 和 $\lfloor10^{10}R_9\rfloor$。末行应为 PASS 348 260。

~~~powershell
$note = Get-Content -Raw -Encoding UTF8 -LiteralPath reviews/Extreme.md
[regex]::Match($note, '(?ms)^~~~javascript\r?\n(.*?)^~~~').Groups[1].Value | node -
~~~

真实函数抽查无法排除其他函数或其他参数处的反例，也不给出尖锐常数。端点核验只检查第 23、35 行的联合乘子关系。本文没有重写或独立执行所有空间、谱与浮点舍入验证器，不能替代整包复验或形式化证明。

~~~javascript
'use strict';
const fs = require('node:fs');
const assert = require('node:assert/strict');
const choose = (n,k) => {
  let c=1n;
  for(let i=1;i<=k;i++) c=c*BigInt(n+1-i)/BigInt(i);
  return c;
};
// Input correlation a/b. All posteriors have denominator P=(2b)^n.
function ratio(f,n,a,b) {
  const d=2n*b,p=b-a,q=b+a,V=2n**BigInt(n),P=d**BigInt(n);
  let mV2=0n,S=0n; // mV2=m*V/2, S=sum of ninth powers of posterior numerators
  if(f==='Maj') {
    assert(n%2===1);
    mV2=choose(n-1,(n-1)/2);
    for(let j=0;j<=n;j++) {
      let c=[1n]; // coefficient of z^k in (p+qz)^j (q+pz)^(n-j)
      for(let i=0;i<n;i++) {
        c.push(0n);
        for(let k=i+1;k>=0;k--)
          c[k]=c[k]*(i<j?p:q)+(c[k-1]||0n)*(i<j?q:p);
      }
      const A=c.slice((n+1)/2).reduce((x,y)=>x+y);
      S+=choose(n,j)*A**9n;
    }
  } else if(f==='Parity') {
    assert(n>=2);
    const h=(2n*a)**BigInt(n);
    S=V/2n*(((P+h)/2n)**9n+((P-h)/2n)**9n);
  } else if(f==='Opposite'||f==='Overlap') {
    assert(n>=4);
    mV2=V/2n-2n;
    for(let i=0;i<n;i++) {
      const K=p**BigInt(i)*q**BigInt(n-1-i);
      const H=f==='Overlap'?K:p**BigInt(n-1-i)*q**BigInt(i);
      const Y=P/d-H;
      S+=choose(n-1,i)*((p*Y+q*K)**9n+(q*Y+p*K)**9n);
    }
  } else {
    assert(n===12 && (f==='Tree'||f==='Complement'));
    const g=[];
    for(let x=0;x<2**n;x++){
      const bit=i=>(x>>i)&1;
      const maj=i=>bit(i)+bit(i+1)+bit(i+2)>=2?1:0;
      const e=bit(8)+bit(9)+bit(10)+bit(11);
      const H=e>=3 || (e===2 && [3,12,5].includes(x>>8));
      const val=bit(0)+bit(1)+maj(2)+maj(5)+Number(H)>=3?1n:0n;
      g.push(f==='Tree'?val:1n-val);
    }
    assert.equal(g.reduce((x,y)=>x+y),V/2n);
    let sq=0n;
    for(let j=0;j<n;j++){
      const c=g.reduce((z,u,x)=>z+u*((x>>j)&1?1n:-1n),0n);
      sq+=c*c;
      const mag=c>=0n?c:-c;
      if(mag>mV2) mV2=mag;
    }
    assert.equal(mV2*8n,3n*(V/2n));
    assert.equal(sq*512n,297n*(V/2n)**2n);
    // Independent noise kernel, one sign at a time
    for(let j=0;j<n;j++) {
      const t=1<<j;
      for(let i=0;i<2**n;i++) if(!(i&t)) {
        const x=g[i],y=g[i+t];
        g[i]=q*x+p*y;
        g[i+t]=p*x+q*y;
      }
    }
    S=g.reduce((s,z)=>s+z**9n,0n);
  }
  const loss=(p**9n+q**9n)*(P/d)**9n*V/2n-S;
  const A=loss*b**4n, B=P**9n*(V/2n-mV2)*a*a*(b*b-a*a);
  assert(B>0n && A*320000n>=B);
  return [A,B];
}
const states=[...([3,5,9,33,65].map(n=>['Maj',n])),
  ['Opposite',10],['Overlap',10],['Opposite',100],['Overlap',100],
  ['Parity',1000],['Tree',12],['Complement',12]];
const tests=[1,1000,1900,2800,3200,4000,4200,4250,4500,4987,5000,
  5200,5500,6000,6500,6800,6850,7000,7200,7500,8000,8500,8800,9300,
  9430,9450,9900,9920,9999];
let seen=0;
for(const [f,n] of states){
  let u=1n,v=0n,arg=0;
  for(const x of tests){
    const [A,B]=ratio(f,n,BigInt(x),10000n);
    if(A*v<B*u){u=A;v=B;arg=x;}
    seen++;
  }
  console.log(f,n,arg,String(10n**10n*u/v));
}
assert.equal(seen,348);
const files=fs.readdirSync('middle').filter(x=>/^[DE]_.*\.json$/.test(x));
assert.equal(files.length,130);
let ends=0;
for(const file of files){
  const t=JSON.parse(fs.readFileSync('middle/'+file,'utf8'),(key,v,ctx)=>
      typeof v==='number'?BigInt(ctx.source):v);
  const D=10000n,W=t.wh,M=t.mh;
  assert(t.ml===0n && M===3000n && W>=t.wl && t.wl>0n);
  for(const vec of [t.left,t.right]){
    const X=vec[23],Y=vec[35];
    assert(X>=0n && Y>=0n);
    assert(256n*W**5n*Y**2n*10n**12n <=
           D*797885n**2n*X**2n*(2n*W*D+M*M)**2n);
    ends++;
  }
}
assert.equal(ends,260);
console.log('PASS',seen,ends);
~~~
