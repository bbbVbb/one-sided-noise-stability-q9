# Final review of the two-slice reduction

15 December 2026 · Internal mathematical and interface audit

**Finding.** I found no missing hypothesis in the use of the two-slice certificates in §§2–5 of [Paper.md](../Paper.md). I read the mathematical arguments and acceptance code, then checked the frozen parameter headers and covers independently with the short program below. The calculations here do not repeat the full numerical certification or give an independent implementation of all spatial and spectral inequalities. They do not assess the separate branches of §§6–9. For fixed-width arithmetic see [BigInts.md](BigInts.md).

## Normalization and derivative

With $c_1=m$ after a signed permutation, balance gives $\mathbb E k=\mathbb E l=d=(1-m)/2$ for $f_-=k,\ f_+=1-l$. The decomposition $g=k-l+X_1(1-k-l)$ gives $L=(k-l)_1=\sum_{i>1}c_iX_i$, $W=\|L\|_2^2=w-m^2$ and $|c_i|\le m$. All four label pairs occur in the spatial domain. The proof needs neither an ordering of the two slices nor a bound on their overlap beyond the indicator identities.

Put $Y=1-H$, $P=qK+pY$, $Q=pK+qY$, $M=p^9+q^9$ and $R=P^9+Q^9-M$. Averaging over the first sign gives $D=-128\,\mathbb E R$. The normalizations in the different appendices are consistent.

| Functional | Expected value |
|---|---|
| $R/M$ in nearjoint | $-D/(128M)$ |
| $256R$ in near9 and the patch | $-2D$ |
| $R$ in rev9/High | $-2\Delta_9$ |

The slice multiplier at index 66 tests $a\partial_a R/(9M)$. Its mean is $-aD'/(1152M)$. Differentiating the quotient $R/M$ would add an invalid term. To check the code, take $S=\sum B_i K^iY^{9-i}$ with $B_i$ as in [NearJoint.md](../nearjoint/NearJoint.md), so $512R=S-B_0$. In the next formula $\partial_a^{\,0}$ acts on the coefficients alone. Euler's identity in $K,Y$ gives
$$
 512aR'=a\partial_a^{\,0}(S-B_0)+9S+
 (J_K-d_0)S_K-(J_H+1-d_0)S_Y.
$$
Thus the spatial combination $-R/M+\lambda aR'/(9M)$ uses the coefficient $\lambda(B_i+aB_i'/9)-B_i$, the constant $B_0-\lambda aB_0'/9$, and the stated signed partial derivatives, all divided by $B_0$. This matches the *blend* and *spatial* functions, including the two anchor terms. The common positive multiplier $(1-a^2)B_0$ is removed by dividing each control by its own positive denominator. Positivity also follows by expanding $B_0=2\sum_{j=0}^4\binom9{2j}a^{2j}$ and using $1-a^2=(1-a)(1+a)$. The price bound is negative before changing sign. Multiplying its negation by $128q(a_-)^9$ gives a lower bound for $D$ since $M\ge q(a_-)^9$.

On the whole cube, $a h'=\mathcal Nh$ gives $Y_{32}-\mathbb EX_{32}=2asD'/9$. The two eighth powers in the spectral row and the coefficients $\binom8j$ in the spatial row agree. This yields $D-\lambda_{32}(2as/9)D'\ge\eta$. No smoothness of the multipliers across boxes is required.

## Costs, signs and domain restrictions

* $J_x=(\mathcal N-I)x+d_0$ has constant $d_0-d$. Its degree $j\ge1$ coefficient multiplier is $(j-1)a^j$. Since $(r/s)B_x=\sum_i(D_i x)^2$, slot 8 costs $j a^{2j}$ per unit mass. The hinge derivative is convex in either slice, so the edge trapezoid term has nonpositive mean. The conditional sign bounds convert to the indicator caps by division by four with $|h|=1-2\min(x,1-x)$. The extra cap is used only when $a_-\ge.4$. The implementation splits at $1/2$ and active hinges. Alternative cap weights are common across a rectangle's controls for the relevant labels.
* The coefficient $.4285d$ for each slice's degree-one mass is used by the basic stationary certificate only for $.15\le d\le.20$, the range of [Level.md](../rev9/Level.md). The patch weakens it to $.430d$. The other stationary certificates use $d/2$. The direct checks *Band.py* and *Whole.py* replace the basic price by $d/2$ and $3d/8+1/32$, respectively, when they call *verify9.py*. The latter bound is valid for the entire input density range $[.25,.30]$ by [the separate density estimate](../rev9/band40/Level.md). Both direct checks set multiplier 66 to zero at both endpoints, including the 115-entry rows of *Whole.py*.
* The common projection costs at 79–82 are $(d-d_0)W[s(z_{79}+z_{80})-2(z_{81}+z_{82})]$. This follows by projecting $L^2$ onto degrees zero and two. Slots 85–87 in the 115-entry scheme charge $3v^2z_{85}$, move $z_{86}W$ from the first spectral block into the price, and enforce $z_{87}=0$. The spatial coefficient stays $z_{78}$, the spectral one is $z_{78}-z_{86}$. The factor 3 in the first cost cancels the denominator 3 in the affine control of $z_{85}$ in *verify40.margin*. The 96-entry variant performs the spectral shift only in *verify50.spec*. Combining the eight spatial rows there preserves $\sum c\lambda_c$ exactly.
* For $d\in[l,h]$, $w\in[A,B]$, write $b=(1-2l)^2$, $u=\max(0,A-b)$ and $v=B-(1-2h)^2$. These give $m^2\le b$ and $u\le W\le v$. For mode 1, $S_6\le\min(W,b)S_4$ implies $\|P_3L^3\|^2-C\mathbb E L^4\le6W^3-3CW^2$ with $C=\max(3u,9u-6b)$. Adding $(3C-18u)_+W^2$ makes the right side convex, giving precisely the chord correction in *constants*. In the two 30-series tables $A>b$ throughout. Thus the price tests both curves $A-(1-2d)^2,B-(1-2d)^2$ and uses $v$ in the block norm. The high-mass cutoffs follow from $45/64<.704$ and $.6875<.688$ with the larger cutoff on the **smaller** density strip. The remaining mode 0 or 2 boxes have $A=0$. Mode 2 explicitly requires $b\le.20,v\le.54$. Its three polynomials follow by using $S_4\le W\min(W,.20)$ only for a positive coefficient of $S_4$.

## Adjacent blocks and the infinite tail

For a multiplier at $(u,v,i,j)$, multiplication by $L$ joins degree $n$ only to $n\pm1$. With $s_*=(1,-1)^T$, the correction $-L^2D^TY^0$ removes $s_*D^T$ from $H_1$ because $s_*^TF_1=L$. This averages the two rows of $H_1$. The constant components of $Y^0,Y^1,Y^2$ have signs $+,+,-$ times $d-d_0$. Summing the 15 terms gives
$$
 G=(A-B)\mathbf1+a(A^T+C_1-D_{\mathrm{mat}})\mathbf1
 -(\mathbf1^T H_1^Ts_*/2)s_* .
$$
Here $A,B,C_1,D_{\mathrm{mat}}$ are the four coefficient matrices in [Block.md](../orbitplus/Block.md). The function *first_g* returns $2G$ before the scale. The correction at density $d$ is $-(d-d_0)(s_*G^T+Gs_*^T)/2$. Both endpoints are tested. The positive sign stored for an edge disappears in the Schur square. The shared embedding is legitimate because the raising operator divided by $\sqrt{(n+1)v}$ is a contraction. All used $v$ are strictly positive. Completing the remaining Gram matrix in a new orthogonal space imposes no restriction on earlier nonadjacent levels.

With $M_*$ the largest raw multiplier except the two exact mass slots, bounded below by 1, and $b_*=a_+$, direct summation gives a diagonal-block omission at most $(j^2+3j+1)M_*b_*^j+M_*.82^j$ in row norm. Each $H_j$ entry is bounded by $(4j+2)M_*b_*^j$. The guard covers two missing incident edges and the first deleted edge at $K$ by monotonicity from *cutoff*. The separate power approximation bound uses the nonnegative omitted coefficient mass plus one control-rounding unit. Reverse Schur elimination rounds down each entry of the charge and adds two units to each diagonal. The resulting charge dominates the exact charge in positive semidefinite order since the off-diagonal rounding has magnitude below one. The final call requires zero extra diagonal cost. For the simpler *verify9* and *verify55* spectra, the parity correction retained only as a lower bound on the tail diagonal has nonnegative multiplier. Their two tail errors are each at most $.01$ raw units against one unit of reserve.

## Assembly and reproducibility

For $.60\le m\le.70$, the three direct lower bounds on $D$ at $.28$, at $.93$, and on the patch are $.0036d$, $.03584d$, and at least $.0034d$ respectively. The other interior minima have $D\ge.001$ and $d\le.20$. Minimizing once on $[.28,.93]$ therefore suffices. For $m\le.60$, the boundary bounds on $[.28,.99]$ are $.000784$ and $.000995$. The direct majority estimates give $D>.000256$ where applicable. These bounds allow the common stationary threshold $.0001$. Individual table boundaries have no additional derivative condition.

I checked the current majority headers explicitly because *major/first.py* takes its targets from those inputs. The 107 whole-cube tables for the exterior and low-mass branches also meet the stated row 30 condition whenever its extra term is active. Some optional development files referenced in *Block.md* are absent. The formal path for both 30-series programs is *verify40.check* → *orbitplus/block.py*. The description of mode 1 as exploratory in *Protocol40.md* predates the proofs in [Thirty.md](../rev9/m30/Thirty.md) and [High30.md](../dual/High30.md). I checked the five SHA-256 digests listed in the latter against this copy.

Run the following code with `node -` from the Proof9 directory. The check reads only JSON and uses exact safe-integer comparisons. It found **443 boxes**, **1,056 closed grid cells**, **20 direct boxes**, and mode counts **31, 218, 24**. The cell counts in invocation order were 114, 61, 68, 33, 60, 528, 86, 86, 7, 13. Exactly one of the 107 whole-cube tables used the active row 30 correction.

~~~js
const fs=require('node:fs'), ok=require('node:assert/strict')
const read=p=>JSON.parse(fs.readFileSync(p,'utf8'))
const files=['nearjoint/table9','nearjoint/table55','nearjoint/table50','nearjoint/table40',
             'rev9/m30/table30','dual/Table30High','rev9/Band','rev9/band40/Whole']
const rows=files.map(p=>read(p+'.json'))
ok.deepEqual(rows.map(r=>r.length),[74,49,33,49,133,85,7,13])
let counts=[0,0,0], direct=0
for(const [i,rs] of rows.entries()) for(const r of rs){
  const [l,h,x,y,g,L,U,mode]=r
  const n=r.at(-1).length
  ok([71,92,96,115].includes(n) && r.at(-2).length===n)
  ok(r.flat().every(Number.isSafeInteger))
  ok(r.length===(n===115?10:7))
  if(i<7) ok(n===[71,92,96,115,115,115,71][i])
  if(i===7) ok(n===71 || n===115)
  if(i===3) ok(L===0 && U===700 && (mode===0 || mode===2))
  if(i===4 || i===5) ok(mode===1)
  if(i===7 && n===115) ok(mode===0 && L===0 && U===750)
  if(i===7 && n===71) ok(l>=250 && h<=300)
  ok(0<l && l<h && h<=350 && 0<x && x<y && y<10000)
  if(i===0)ok(l>=150 && h<=200)
  if(i===1)ok(l>=200 && h<=225 && 750000-(1000-2*h)**2<=447500)
  if(i===2)ok(l>=225 && h<=250 && 690000-(1000-2*h)**2<=440000)
  if(i>=6) {ok(r.at(-1)[66]===0 && r.at(-2)[66]===0); direct++}
  if(n===115) {
    const b=(1000-2*l)**2, lo=1000*L-b, hi=1000*U-(1000-2*h)**2
    ok(0<=mode && mode<=2 && Math.max(0,lo)<hi)
    if(mode===1) ok(lo>0)
    else ok(L===0)
    if(mode===2) ok(b<=200000 && hi<=540000)
    counts[mode]++
    for(const z of r.slice(-2)) ok(z[85]>=0 && z[87]===0 && Math.min(...z.slice(88,100))>=0)
  }
}
function verify(i,d0,d1,a0,a1,w0=0,w1=1) {
  const nontrivial=(w1!==1)
  const boxes=rows[i].map(([l,h,x,y,g,L,U])=>[[l,h],[x,y],nontrivial?[L,U]:[0,1]])
  const axes=[[d0,d1],[a0,a1],[w0,w1]].map(([a,b],j)=>
    [...new Set([a,b,...boxes.flatMap(z=>z[j]).filter(x=>a<x && x<b)])].sort((u,v)=>u-v))
  let cells=0
  function walk(j,subset) {
    if(j===3){ok(subset.length>0); cells++; return}
    const xs=axes[j]
    xs.slice(1).forEach((b,k)=>walk(j+1,subset.filter(z=>z[j][0]<=xs[k] && b<=z[j][1])))
  }
  walk(0,boxes)
  return cells
}
console.log('modes',counts,'direct',direct)
console.log('cells',[
 verify(0,150,180,3200,9300), verify(0,180,200,2800,9300),
 verify(1,200,225,4200,8000), verify(2,225,250,4200,8000),
 verify(3,250,300,4200,8000,0,700), verify(4,300,350,4200,9450,520,650),
 verify(5,300,325,4200,9450,650,704), verify(5,325,350,4200,9450,650,688),
 verify(6,150,250,8000,9450), verify(7,250,300,8000,9450)
])
ok.deepEqual([1,2,3,4].map(i=>read('major/caps'+i+'.json').bounds),[
 [3900,6170,11500,13600,7000],[4200,5500,11080,13400,6900],
 [4200,5500,11080,13600,6920],[6170,6200,11500,13600,7000]])
let grids=0, extra=0
for(const dir of ['outskirts/tables','lead/skytables','high/joint/tables4400','high/joint/tables5200']){
 for(const p of fs.readdirSync(dir).filter(p=>p.endsWith('.json'))){
  const t=read(dir+'/'+p)
  if(t.mh>5000 && (t.left[30] || t.right[30])){ok(10000*t.wl>=t.mh**2);extra++}
  grids++
 }
}
console.log('row 30',grids,extra)
~~~
