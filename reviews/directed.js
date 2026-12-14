const tmp8 = new ArrayBuffer(8);
const bit = new Uint32Array(tmp8), fp = new Float64Array(tmp8);
fp[0] = 1.0;
need(bit[0] === 0 && bit[1] === 0x3ff00000);
// Single-ulp outward rounding. Return immediate successor even for negative and subnormal inputs.
function above(x){
  if(x===0) return Number.MIN_VALUE;
  fp[0]=x;
  if(x>0){
    if(bit[0]===0xffffffff) bit[1]++;
    bit[0]++;
  } else {
    if(bit[0]===0) bit[1]--;
    bit[0]--;
  }
  return fp[0];
}
function below(x){return -above(-x)}
class Box {
  constructor(l,h){
    if(!(l<=h && h<1e48 && l>-1e48)) throw Error('invalid interval');
    this.lo=l;this.hi=h;
  }
  get x(){need(this.lo===this.hi);return this.lo;}
}
function nc(v){return new Box(v,v)}
function dc(v){return new Box(below(below(v)),above(above(v)))}
function ad(a,b){return new Box(below(a.lo+b.lo),above(a.hi+b.hi))}
function su(a,b){return new Box(below(a.lo-b.hi),above(a.hi-b.lo))}
function mu(a,b){
  let v=a.lo*b.lo,w=a.lo*b.hi,s=a.hi*b.lo,t=a.hi*b.hi;
  return new Box(below(min(v,w,s,t)),above(max(v,w,s,t)));
}
function dv(a,b){
  need(b.lo>0);
  let v=a.lo/b.lo,w=a.lo/b.hi,s=a.hi/b.lo,t=a.hi/b.hi;
  return new Box(below(min(v,w,s,t)),above(max(v,w,s,t)));
}
function ng(a){return new Box(-a.hi,-a.lo)}
function ab(a){return new Box(max(0,a.lo,-a.hi),max(a.hi,-a.lo))}
function rp(a){return new Box(max(0,a.lo),max(0,a.hi))}
function po(a,k){need(k>0); let v=a; for(let n=1;n<k;n++)v=mu(v,a);return v}
function up(a){return a.hi}
function dn(a){return a.lo}
function branchMax(a,b){return nc(max(a.hi,b.hi))}
