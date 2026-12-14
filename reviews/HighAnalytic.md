# Independent check of the high-correlation spatial reduction

This review concerns the K, L, N, S spatial tests for the ninth moment. The checked FourSpace.js copies in span9 and low/m10 both have SHA256 d20bb284a00d72c567aa4d3b50677045d63b705874beabaadd0b7e903037fe08. The corresponding SkewSpace.js in flipplus has SHA256 d370bd8f8792cdcb5197b114e759e0126782fc7e4eda0d58870c7aed2e7f6f8d. The latter differs only in the support lines and their moment hypotheses. Line numbers below refer to FourSpace.js. They increase by eight after the support lines in SkewSpace.js.

## What can be checked without trusting the general four-point reduction

Adjoin a coordinate that has no effect on the function. Its true coefficient is zero. All original level-one coefficients therefore belong to the tail. Write $s=1-a^2$, $p=(1-a)/2$, $q=1-p$. In one antipodal pair there are two posterior values $t,t'$ and two sign labels $g,g'$. The embedded coordinates satisfy $(t_0,t_1,t_2,t_3)=(t,t,t',t')$. The unused fields $v,B,Q$ vanish, and $P=s(\mathcal L-I)T_a g$ has two free real components $P_e,P_o$. Thus the coefficient deletion at lines 13–15 is justified before interpolation. In particular the positive placeholder values of m25 and m35 do not change the objective. The derivative loop ends before using them, and the putative leading-term adjustment involving Z2Q is zero. The field m in the JSON bounds the original coefficients, as required in the moment estimates and the fixed value $L=3w_l-2(.30)^2$.

Swapping the tail representative exchanges the labels, posterior pairs, gradient data and summands, and changes the signs of all odd components including $Z,P_o$. This preserves each orbit average, even in the mixed row where $Y_i Z$ is the oriented first level. There is no negation of the output. The three unordered labels $(+,+),(+,-),(-,-)$ are precisely 0, 1, 4 in lines 40–53. If equal labels occur, both posterior values still range independently. The positive and negative half-lines of $Z$ are both required.

The descent visits only children 0 and 3 of the selected square. Its intersection with $x=y$ is the union of the two closed smaller diagonal segments. This gives an inductive cover of the product of the two diagonals, whichever factor is selected at each step. Paths have at most 36 splits, so the dyadic endpoints and centers used in the strict routine are exact. The pretest can force subdivision but cannot accept a leaf. Each successful leaf invokes all 16 vertex tests with box-wide choices. In particular one must not tie the two artificial head coordinates together when computing the **vertex interpolation**. Independent endpoint draws, with equal means on a diagonal, make the mixed monomials interpolate exactly. These artificial vertices need not represent real functions.

## Local caps directly on that diagonal

Fix one of the four positions. Let $b^2$ be its actual biased first-level energy and $x=y=h$ its true posterior. Each branch of capv gives a convex majorant of $b^2$ on the relevant input interval.

* In the low branch, the residual correction is at least $\ell[a-(1-a)|h|-h^2]$ with $\ell=(1-a)/(1+a)$. In the cap replace $h^2$ by any supporting tangent because its coefficient is $-(1-\ell)$. The chosen binary center need not equal a true posterior.
* For the high branch write $J=(a+3/4)/(1-a)$. The cap equals $1-h^2-J(1-Sh)(Sh-a)$ with a fixed $S=\pm1$. If $Sh<a$ this bounds the variance directly. Otherwise the high-side lemma applies, and the quadratic is convex since $J>1$.
* In the entropy branch the exact argument $x=1-Sh$ is nonnegative. The strict routine tests an upper bound below $.26$ at **every** vertex where this branch is used. The same restriction holds throughout by affinity. The function $x^2\log(2/x)$ is increasing and convex there, including its continuous value zero. The constant returned at lines 19–30 is the upward billionth of $2/(s\sum_{j=0}^{63} a^{2j}/(2j+1))$, at least the required $4a/(s\log((1+a)/(1-a)))$. If the inflated argument is doubled $n$ times to reach $y\in[1/2,1)$, then $z=1-y$ is an exact binary subtraction. The descending loop yields $\sum_{j=1}^{19}z^j/j+z^{20}/(20y)$, an upper bound for $-\log y$. Add $(n+1)\cdot .693147181$ for the remaining log. The last decimal exceeds $\log 2$ by the 16-term $\operatorname{artanh}(1/3)$ expansion with the geometric bound on the remainder.

The high-side scalar test was independently checked at all 21 distinct correlation centers. On $[j/128,(j+1)/128]$ bound $z(1-z)$ by its maximum, and use the right endpoint for the linear term of slope $2(1-a)-(a+3/4)<0$. The smallest resulting lower bound after directed square roots at scale $10^{10}$ was $0.05519733032$. For the low-side scalar test, reconstruction of both bidegree $(6,3)$ polynomials by rational tensor interpolation gives the same 56 nonnegative integers as in prior/Seventh/biased_cap.md. For the entropy proof use prior/Seventh/joint7_newrows.md, with minority probability $(1-|h|)/2$. The binary divergence bound follows by subtracting $\log(P/(1-P))(u-P)^2/(2P-1)$ from binary divergence at bias $P=(1+a)/2$ and checking its derivative between $1/2$ and $P$ and above $P$.

There is a shorter proof of the four choices in one, lines 409–420, for these tables alone. Let $I$ denote independent endpoint averaging. It suffices that the chosen convex expression dominates $b^2$ **at the true point**. Then $b^2\le I\beta$ for the upper vertex bounds $\beta$. At this point $B=0$ and both $x$ and $y$ equal $h$.

1. The first expression is a cap of $h$ minus a nonpositive tangent contribution to $sB^2$. At $B=0$ it is at least the cap.
2. The second is at least $1-h^2$ since the signed $B$ term vanishes and the tangent to $h^2$ lies below it.
3. The third is at least $1-h^2-(1-t_*)d(x)$ with $p\le t_*\le1$, since $\gamma=4p(1-p/t_*)\in[0,s]$. Every candidate $d(x)$ is at most $1-h^2-b^2$ at this point. The conclusion holds even for a negative candidate. Convexity follows from concavity of $d$, with the high residual expression only used on an interval on one side of zero. The exact dyadic check at line 397 enforces that condition.
4. The two caps in the last expression separately dominate the same $b^2$. Their nonnegative weights sum to $q^2+p^2+pq(\xi+1/\xi)\ge1$.

Consequently the proof does not require an off-diagonal realization of the mixed-slice residual inequality. The condition $b^2\le I\beta$ does not imply that every individual vertex upper value is nonnegative. The code allows either sign, as needed.

## From the original rows to the vertex tests

Write $F(h)$ for the scalar combination of G, C and cut multiplying the tail derivative, with weights $1/2,1/2,1/4$ at each position. Use $S$ here for the positive St multiplier. Directly differentiating the two pieces
$$
 \psi=-\tfrac18(1+h)^9+\tfrac{sS}4 h(1+h)^8+sAF(h),
 \qquad J=F(h)+\tfrac S4(1+h)^8
$$
shows how the error budget arises. In err, $c$ dominates $|F''|/2$ on every smooth piece, and $d$ bounds $F'$ from above, even when it is negative. Each squared hinge has a continuous first derivative. An upper test for activity suffices, since the cut multipliers are nonnegative. With halfwidths $u,v$ and $h=qx+py$, the variance bound is $V_h=q^2u^2+p^2v^2$. Hence
$$
 |IJ-J|\le V_h(c+7S(1+h_+)^6).
$$
The first two terms of $\psi$ have half second derivative
$(-4.5+9sS)(1+h)^7-7sS(1+h)^6$.
The upper bound in one, line 405, uses the correct endpoint for both signs of the first coefficient and drops the nonpositive remainder. Add $s\sup|A|\,c$ to this upper bound and denote the result by $C_*$. Since each partial derivative of $A$ equals $1/2$, the two partial half second derivatives are bounded above by $q^2 C_*+sqd/2$ and $p^2 C_*+spd/2$. The sum of their positive parts times the respective squared halfwidths bounds $I\psi-\psi$. This one-sided bound has the correct direction for subtracting e0 from the vertex lower bound.

For the gradient terms the true quantity multiplied by the negative linear weights is bounded by both $b$ and a support line $C(h)=U+R-zh$ with $|z|=R$ or by 1. No inequality $b\le C$ is required. Indeed, with the signed biased sum $T$ and minority indicator $I_0$, let $x=|\mathbb E I_0T|$. Reverse the entire direction if needed. For arbitrary $P\ge0$, $Q,D>0$, and moment bounds $H_3,H_4$,
$$
 (2Q+P)x\le\beta(1+Q^2)+\sqrt{\beta(1-\beta)(H_4-1+P^2+2PH_3)}.
$$
This follows from $\mathbb E I_0(T-Q)^2\ge0$ and Cauchy applied to $I_0$ and $T^2+PT$ after centering. Substituting the tangent to $\beta(1-\beta)$ and the arithmetic-geometric mean bound yields exactly the SkewSpace.js integer formulas after clearing the two scales $10^6,32768$. Setting $P=0$ yields FourSpace.js. Rounding up $U,R$ separately works since $1\pm h\ge0$. The $H_3$ term is needed only in S. The support lines are valid uniformly on the weight interval since the moment bounds use its lower weight. The gradient norm factor $K=a\sqrt{W/s}$ may be increased in the negative term at a fixed spatial endpoint. The true expression before choosing any support or box parameters still has the required affine dependence on $\sqrt W$ when one fixes the uniform minimum of the support lines and $b$.

For gradients the quadratic coefficient $c_b$ is concave, while $d_b$ in the term $-K d_b b_*$ is convex and nonnegative. Split $b_*$ using $\theta b+(1-\theta)C$. The first term needs no interpolation penalty with $b$ held fixed. For the second,
$$
 I(-d_b C)+d_b C\le z\operatorname{Cov}(d_b,h).
$$
The covariance costs at most $\big(|W_+-W_-|/2+\sum\lambda_{\rm grad}\big)V_h$ in absolute value. This follows by using independent copies of $h$ in the covariance. Every nonzero mix multiplier in the checked tables points to the opposite tail, whose endpoint draws are independent, so no further cost is needed. The code uses $1-\theta\le1$ and the upper endpoint value of $K$ in this cost, as in line 406. Adding $\omega(b^2-I\beta)$ cannot increase the lower bound. Lines 444–448 check the signs, and use a common $\theta,\omega$ for all vertices of the box when completing the square. A vertex-dependent multiplier on $b^2-\beta$ would invalidate this step.

For pair, the self-square coefficients contributed by m03 and m13 are $(m03+m13)/16$ in each direction. The odd-even product of the posterior values is $((t_0+t_1)^2-(t_2+t_3)^2)/16$. This accounts for the coefficient $|\text{adj4}|/16$ in the error on the linear term of $Z$. The remaining squared derivative primitives from W and grad cost at most $(|W_+-W_-|/4+\sum\lambda_{\rm grad}/2)V_h$. The active mix products of posterior values use disjoint sets of coordinates. The second call to one swaps $(x,y)$, so the transposition of the two bits in line 437 is mandatory and correct.

Only $P_e,P_o$ are left for point to eliminate. For a coefficient $J+GZ+\eta Z^2$ the unknown interpolation defect $\delta$ comes exclusively from the sum of the four $J$ errors above. With $|\delta|\le E$, the square is at most
$$
 (|J|+E)^2+2JGZ+2E|G|\,|Z|+
 (G^2+2\eta J+2E|\eta|)Z^2+2G\eta Z^3+\eta^2 Z^4 .
$$
Lines 475–479 divide this expression by $4\alpha$, where $\alpha$ is the corresponding positive m05 or m15. The last term has already been charged to lead. Both signs of $Z=\pm t/(1-t)$ use the **same** negative absolute-value correction. After multiplying by $(1-t)^4$ the five power coefficients need divisors $1,4,6,4,1$ to become Bernstein controls. Lower integer rounding is monotone through each de Casteljau average. The initial magnitude cutoff at $2^{51}$ ensures exact additions before halving.

## Reproducible cross-check

**Result.** I found no blocking error in the high spatial reduction. The checks below rebuild the polynomial directly from the original rows, before gradient and derivative elimination. They compare 20 rational coefficients with the intervals produced by the actual JavaScript on 10,368 vertex records. All 207,360 comparisons passed, with no unlisted nonzero monomial. The 36 table paths include two copies of the same M880 table, with the K880 endpoint shared between S and K. Both weight endpoints, three boxes, all three labels and all 16 vertices per box are used. The gradient linear coefficients are compared before multiplication by the common factor $K$. This deliberately tests even off-diagonal vertices. The symbolic variables p, q in the code below denote $P_e,P_o$, and a through d denote gradient lengths.

The independent part is the uncollected rational row polynomial, the assembly of every coefficient by exact sparse multiplication, and the two scalar reconstructions. The JavaScript side is sampled via in-memory instrumentation only. The comparison is a test of algebra and indexing. It does not exhaust subboxes, certify every binary rounding, or redo the infinite spectrum or the noise-parameter transfer. The proof arguments above check the geometric coverage and interpolation rules. Separate full spatial, arithmetic and transfer checks remain necessary. In particular a stationary-point conclusion cannot be read as an unrestricted pointwise bound.

Run the following Python block from the Proof9 root with assertions enabled and Node on PATH. No files are written.

~~~python
from fractions import Fraction as F
from pathlib import Path
import hashlib, subprocess, json, ast
def rows():
    for data in ('span9/KT.py','span9/LT.py','low/m10/NT.py','flipplus/S85.json'):
        d=Path(data)
        for r in ast.literal_eval(d.read_text().split('=')[-1].strip()):
            key=f'K_{r[0]}_300_610_677' if len(r)==4 else r[1] if len(r)==5 else r[0]
            table=d.parent/(key+'.json')
            assert hashlib.sha256(table.read_bytes()).hexdigest()==r[-1]
            yield table,json.loads(table.read_bytes())
tables=list(rows())
assert len(tables)==36
from fractions import Fraction as F
from math import isqrt
def uprad(v):
    den=10**10
    k=isqrt(int(v*den*den))
    return F(k+1,den)
def check(a,n):
    c=a+F(3,4)
    for j in range(n):
        x,y=F(j,n),F(j+1,n)
        u=min(y,max(x,F(1,2)))
        b=2*c*(1-a)*u*(1-u)
        d=1-4*c*u*(1-u)/(1+a)
        val=a*(uprad(d)-F(1,10**10))+a+(2*(1-a)-c)*y-uprad(b)
        yield val
As=sorted({F(o['a'],1000) for t,o in tables})
print(As,len(As))
for n in (128,):
    val,a=min((min(check(a,n)),a) for a in As)
    print(n,val,a,float(val))
def lowbound(X,Y,upper):
    a=(upper+X*(1+upper))/(2*F(1+X))
    h=a*Y/(1+Y)
    L=(a-h)/(1+a)
    H=(1-a*a)*L*(1-L)
    S=(1-a*a)*L*L
    U=1-h*h-H
    A=h+4*a*L
    D=2*U*(U-S)-H*(F(11,4)+F(11,7)*(A*A+3*U))
    return D*28*(1+a)**3/(1+h)*16*(1+X)**6*(1+Y)**3
def recover(vals):
    n=len(vals)
    p=[F(0)]*n
    for i,a in enumerate(vals):
        q=[a]
        for j in range(n):
            if i==j:continue
            q=[(x-j*y)/(i-j) for x,y in zip([0]+q,q+[0])]
        p=[u+v for u,v in zip(p,q)]
    return p
for upper in [0,1]:
    xy=[recover([lowbound(i,j,upper) for i in range(7)]) for j in range(4)]
    ct=[recover(list(row)) for row in zip(*xy)]
    assert all(x>=0 and x.denominator==1 for row in ct for x in row)
    print(*[list(map(int,row)) for row in zip(*ct)],sep='\n')

# Sparse exact polynomial. An empty key is the constant.
class P(dict):
    def __add__(self,b):
        if not isinstance(b,P):b=P({'':b})
        c=P(self)
        for k,v in b.items():c[k]=c.get(k,0)+v
        return c
    __radd__=__add__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return (-self)+b
    def __mul__(self,b):
        if not isinstance(b,P):b=P({'':b})
        c=P()
        for k,v in self.items():
            for t,u in b.items():
                m=''.join(sorted(k+t))
                c[m]=c.get(m,0)+v*u
        return c
    __rmul__=__mul__
    def __truediv__(self,b):return self*F(1,b)
    def __pow__(self,k):return self if k==1 else self*(self**(k-1))
Z,pe,po,*bs=[P({k:F(1)}) for k in 'zpqabcd']
def primitive(o,wt,tag,t):
    a,W,M,LW=[F(i,1000) for i in [o['a'],wt,o['m'],o['w']]]
    s=1-a*a
    l={k:F(v,10**9) for k,v in o['multipliers'].items() if v}
    paid=set()
    def add(key,val):
        paid.add(key)
        return val*l.get(key,0)
    L=3*LW-2*M*M
    g={0:[1,1],1:[1,-1],4:[-1,-1]}[tag]
    U,u=F(sum(g),2),F(g[0]-g[1],2)
    A=[(t[i]+t[i+1])/2 for i in (0,2)]
    E,e=sum(A)/2,(A[0]-A[1])/2
    h=[((1+a)*t[i]+(1-a)*t[i^1])/2 for i in range(4)]
    H=[s*A[i//2]+pe+(-1)**(i//2)*po for i in range(4)]
    v=P({'':((1+a)**9+(1-a)**9)/4+F(9,2)*E})
    v-=add('St',a*s*((1+a)**8-(1-a)**8)/2)
    # Each label and each tail orientation is used with the original weight.
    for i in range(4):
        x=str((-1)**i)
        z=Z*(-1)**(i//2)
        f,b,J=h[i],bs[i],H[i]
        v+=-(1+f)**9/8+add('St',((1+f)**8)*(s*f+J-s*A[i//2]))/4
        v+=add('G'+x,f*J-a*a*b*b)/2+add('C'+x,f*f*J-2*a*a*f*b*b)/2
        v+=add('N'+x,z*f-b)/2
        for j in (-1,1):
            v+=add('W'+x+','+str(j),z*(f+j*f*f/2)-b*(1+j*f))/2
        for k in l:
            if k.startswith(('cut','grad'+x+',')):
                r=F(k[3:] if k.startswith('cut') else k.split(',')[1])
                sign=-1 if r<0 else 1
                w=max(F(0),sign*(f-r))
                if k.startswith('cut'):v+=add(k,sign*J*w*w-2*a*a*b*b*w)/4
                else:v+=add(k,sign*z*w*w-2*b*w)/2
        # Only mix index zero is present. Any unhandled nonzero field fails below.
        j=i^2
        v+=add('mix'+x+',0',z*(f+(f*h[j]+(h[j]*J-f*H[j])/s)/2)-b*(1+h[j]))/2
    v+=add('u',U)+add('A',E)+add('P',pe)
    for i,(b,f,j) in enumerate([(U,E,pe),(u,e,po)]):
        for k,(act,unit) in enumerate(zip((b*b,b*f,b*j,f*f,f*j,j*j),(1,a,0,a*a,0,0))):
            v+=add(f'm{i}{k}',act-i*W*unit)
    for i in (0,1):
        z=Z*(-1)**i
        j=pe+(-1)**i*po
        b,f=g[i],A[i]
        v+=(add('Z2',z*z-W)+add('Zu',z*b-W)+add('ZA',z*f-a*W)+add('ZP',z*j)
            +add('Z2A',z*z*(f-a*a*b))+add('Z2P',z*z*(j-s*f))
            +add('Z3A',z**3*(f-a**3*b-a*s*z))+add('T4',z**4-3*W*W))/2
        for k in ('0.2','0.4'):
            y=F(k)
            v+=add('hg'+k,(2*y-3*y*y*L)*z**4-2*y*b*z**3-y*y*(6*W**3-9*L*W*W))/2
    for i,(f,m) in enumerate(zip((u*E,U*e,u*pe,U*po,E*e,e*pe,E*po),
                                (a*a,a,s*a*a,0,a**3,s*a**3,0))):
        v+=add('adj'+str(i),Z*f-Z*Z*U*m)
    assert set(l)-paid=={'m25','m35'}
    return v

def capture(t,o,wt):
    js='SkewSpace.js' if o.get('skew') else 'FourSpace.js'
    code=(t.parent/js).read_text().split('const certify=strictCore();')[0]
    marker='q0=ad(ad(ad(ad(q0,adj'
    assert code.count(marker)==1
    code=code.replace(marker,'''
        const q4=ad(lead,dv(mu(eta[0],eta[0]),mu(nc(4),j2[0])));
        console.log(JSON.stringify([q0,v1,v2,v3,q4,j0,j1,g0,g1,eta[0],
           j2[0],j2[1],b.f.sc.c,b.g.sc.c,c.f.sc.c,c.g.sc.c,...cd.map(ng)]))
        return true;
        '''+marker)
    # The in-memory hook samples 16 vertices for every orbit and box.
    code+='''
        let audit=strictCore();
        for(let r of [[0,1,0,1],[.5,.5,-.75,.25],[.984375,.015625,.625,.125]]){
            let [x,u,y,v]=r;
            for(let i of [0,1,4])audit(labs[i],pair(x,x,u,u),pair(y,y,v,v),[],[],[],[]);
        }
    '''
    raw=subprocess.check_output(['node','-',t.stem,'0',str(o['bound4']),str(wt)],
                               cwd=t.parent,input=code,text=True)
    return iter(json.loads(x) for x in raw.splitlines() if x.startswith('['))

keys=['','z','zz','zzz','zzzz','p','q','pz','qz','pzz','pp','qq','aa','bb','cc','dd','a','b','c','d']
n=0
for t,o in tables:
    for wt in (o['w'],o['wh']):
        seq=capture(t,o,wt)
        for box in [[-1,1,-1,1],[0,1,-1,-.5],[.96875,1,.5,.75]]:
            for tag in [0,1,4]:
                for i in range(16):
                    balls=next(seq)
                    V=[F(box[2*(j//2)+((i>>(j^2))&1)]) for j in range(4)]
                    poly=primitive(o,wt,tag,V)
                    assert len(balls)==len(keys) and all(poly[k]==0 for k in set(poly)-set(keys))
                    for k,z in zip(keys,balls):
                        assert abs(poly.get(k,0)-F(z['x']))<=F(z['e']),(t,wt,V,k,z,poly.get(k,0))
                    n+=1
        assert next(seq,None) is None
print(n,len(keys)*n)
~~~

