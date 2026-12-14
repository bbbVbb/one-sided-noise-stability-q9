// BigInt interval check. Unit 2^-80. This text replaces the Ball class and its operations.
const FX=80n, FXU=1n<<FX,FNUM=2**80, D9T=1000000000n;
class Box {
 constructor(a,b,x=undefined){ this.l=a; this.h=b; this.x=x }
}
function nc(x){
 // x is an exact binary64 choice, including the cell geometry.
 const y=x*FNUM;
 return new Box(BigInt(Math.floor(y)),BigInt(Math.ceil(y)),x)
}
function downq(n,d){return n>=0n?n/d:-((-n+d-1n)/d)}
function dc(x){
 // Every decimal-valued input is a known integral multiple of 10^-9.
 const t=Math.round(x*1e9);
 if(!(Number.isSafeInteger(t)&&Math.abs(t)<2**50&&t/1e9===x)) throw Error('off-grid '+x);
 const u=BigInt(t)<<FX;
 return new Box(downq(u,D9T),-downq(-u,D9T))
}
function ad(a,b){return new Box(a.l+b.l,a.h+b.h)}
function su(a,b){return new Box(a.l-b.h,a.h-b.l)}
function mu(a,b){
 let l,h;
 if(a.l>=0n){
   l=a[b.l<0n?'h':'l']*b.l; h=a[b.h<0n?'l':'h']*b.h
 }else if(a.h<=0n){
   l=a[b.h<0n?'h':'l']*b.h; h=a[b.l<0n?'l':'h']*b.l
 }else if(b.l>=0n){
   l=a.l*b.h; h=a.h*b.h
 }else if(b.h<=0n){
   l=a.h*b.l; h=a.l*b.l
 }else {
   let u=a.l*b.h,v=a.h*b.l; l=u<v?u:v;
   u=a.l*b.l;v=a.h*b.h; h=u>v?u:v;
 }
 return new Box(l>>FX,-((-h)>>FX));
}
function dv(a,b){
 need(b.l>0n);
 return new Box(downq(a.l<<FX,a.l<0n?b.l:b.h),-downq((-a.h)<<FX,a.h<0n?b.h:b.l));
}
function ng(a){return new Box(-a.h,-a.l)}
function ab(a){return a.l>=0n?a:a.h<=0n?ng(a):new Box(0n,a.h>-a.l?a.h:-a.l)}
function rp(a){return a.l>=0n?a:new Box(0n,a.h>0n?a.h:0n)}
function po(a,k){let x=a;for(let i=1;i<k;i++)x=mu(x,a);return x}
function up(a){
 // Round up to an exact dyadic with <= 51 significant bits.
 let z=a.h,c=0;
 while(z>1125899906842624n || z< -1125899906842624n){z=-((-z)>>8n);c+=8}
 need(c<=256);
 return Number(z)*2**(c-80)
}
function dn(a){return -up(ng(a))}
function branchMax(a,b){return a.h>b.h?a:b}

