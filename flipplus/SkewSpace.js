'use strict';
const fs=require('fs'), path=require('path'), crypto=require('crypto');
const [key,tv,ee]=process.argv.slice(2);
need(/^[A-Za-z_0-9-]+$/.test(key)&&/^\d+(\.\d{1,8})?$/.test(tv)&&/^\d{1,10}$/.test(ee));
const threshold=Number(tv),epsInt=Number(ee);
const wt=Number(process.argv[5]);
need(Number.isInteger(wt)&&epsInt<=1000000000&&wt>0&&wt<=1000);
need(threshold>=0&&threshold<10000);
const blob=fs.readFileSync(path.join(__dirname,'./',key+'.json'));
console.log('Dummy head',key,'W',wt,'/1000','bound',threshold,'fourth moment millionths',epsInt,'hash',crypto.createHash('sha256').update(blob).digest('hex'));
const data=JSON.parse(blob),l={};
need(Number.isInteger(data.w)&&Number.isInteger(data.m)&&data.w<=1000&&data.m>=0&&data.m<=1000);
// v=B=Q=0 identically.  Omit every identically vanishing row.
for(let k in data.multipliers)if(/^(cross|m2|m3|Z2B|Z2Q|ZB|ZQ|v$|B$|Q$)/.test(k))data.multipliers[k]=0;
data.multipliers.m25=data.multipliers.m35=1e9;
 for(const [k,v] of Object.entries(data.multipliers))l[k]=v/1e9;
const {abs,max,min,sqrt}=Math,a=data.a/1000,s=1-a*a,r=a*a,m=0,upper=data.m/1000,W=wt/1000,baseW=data.w/1000,V=W-m*m,p=(1-a)/2,q=1-p,K=a*sqrt(V/s)+1e-8;
const Ce=entropyConstant(data.a),low=(1-a)/(1+a),high=(a+.75)/(1-a);
function entropyConstant(A){
    need(Number.isInteger(A)&&400<=A&&A<1000);
    let pow=1n,ten=1n,n=0n,d=1n;
    const k=BigInt(A*A);
    for(let j=0;j<64;j++){
       let step=ten*BigInt(2*j+1);
       n=n*step+d*pow;d*=step;
       pow*=k;ten*=1000000n;
    }
    let q=n*(1000000n-k),b=Number((d*2000000000000000n+q-1n)/q);
    need(Number.isSafeInteger(b));return b/1e9;
}
need(l.S4===0&&l.S4t===0&&l.LD===0&&l.D===0);
need(data.unit===1000&&data.scale===1e9&&data.level===6&&data.order===9&&data.adjacent===1&&m<=.5&&V>0&&K>0);
for(const [k,v] of Object.entries(data.multipliers)){
 need(Number.isSafeInteger(v));
 if(/^(D|LD|S4|T4|hg|N|W|mix|grad|cut)/.test(k))need(v>=0);
}
need(data.gradcap&&data.dummy);
function need(t){if(!t)throw Error('precondition')}
const sq=x=>x*x, clip=(x,b,e)=>min(e,max(b,x));
const signs=[[1,0],[-1,0],[0,1],[0,-1]], labs=[];
const L0=3*baseW-2*upper**2,hg1=.2*l['hg0.2']+.4*l['hg0.4'],hg2=.04*l['hg0.2']+.16*l['hg0.4'], D4=2*hg1-3*hg2*L0-a*s*l.Z3A+l.T4;
const j2=[l.m05,l.m15,l.m25,l.m35],eta=[l.Z2P,0,l.Z2Q,0];
const lead=D4-sq(eta[0])/(4*j2[0])-sq(eta[2])/(4*j2[2]);
const B0=(1+a)**9/4+(1-a)**9/4-l.St*a*s*((1+a)**8-(1-a)**8)/2
 -V*(l.Z2+l.Zu+a*l.ZA+s*m*l.Z2B+l.m10+a*l.m11+r*l.m13)
 -m*(l.v+l.B)-m*m*(l.m20+l.m21+l.m23)-3*V*V*l.T4-hg2*(6*V**3-9*L0*V**2);
for(let i=0;i<4;i++)for(let k=i;k<4;k++){
 let [g,h]=signs[i],[G,H]=signs[k], U=(g+G)*.5,u=(g-G)*.5,T=(h+H)*.5,v=(h-H)*.5;
 let cc=B0+l.u*U+l.v*T+l.m00*U*U+l.m10*u*u+l.m20*T*T+l.m30*v*v;
 let beta=l.Z2-r*(l.Z2A*U+l.Z2B*T)+2*s*m*l.Z2Q-U*(r*l.adj0+a*l.adj1+s*r*l.adj2+a*r*(l.adj4+s*l.adj5));
 let gamma=-(a**3)*l.Z3A*u-2*hg1*u;
 labs.push({U,u,T,v,cc,beta,gamma});
}
const cuts=[],grad=[[],[]],mix=[],N=[l.N1,l['N-1']],wa=[0,0],wb=[0,0];
for(const [key,z] of Object.entries(l)){
 if(z===0)continue;
 if(key.startsWith('cut'))cuts.push([+key.slice(3),z]);
 if(key.startsWith('grad')){const [x,t]=key.slice(4).split(',').map(Number);grad[(1-x)/2].push([t,z]);}
 if(key.startsWith('mix')){const [x,t]=key.slice(3).split(',').map(Number);mix.push([(1-x)/2,[2,1,3][t],z]);}
 if(key.startsWith('W')){const [x,t]=key.slice(1).split(',').map(Number);wa[(1-x)/2]+=z;wb[(1-x)/2]+=t*z;}
}
const G=[l.G1,l['G-1']],C=[l.C1,l['C-1']];
const mid0=(l.m03+l.m13+l.m23+l.m33)/16,mid1=-s*(l.cross0h+l.cross1h)/16;

// Supporting lines for the conditional third- and fourth-moment bound.
need(data.skew && Number.isSafeInteger(data.bound3) && data.bound3>=0 && data.bound4===epsInt && epsInt>=3000000);
const gc=[1],gs=[0];
const S0=1000000n,D0=32768n;
function ceil9(n,d){
 need(n>0n&&d>0n);
 let t=Number((1000000000n*n+d-1n)/d);
 need(Number.isSafeInteger(t));
 return t;
}
for(let j=1;j<=128;j++){
 // Select rational p,q,D heuristically. Validity is independent of optimality.
 const b=j*j/32768,H=data.bound3/1e6;
 let star=1e10,p=0,q=0,D=0;
 for(let y of [0,.25,.5,.75,1,1.5,2,3,5]){
  let d=Math.sqrt((epsInt/1e6-1+y*y+2*y*H)/(b*(1-b)));
  let t=(Math.sqrt(y*y+4*(1+(1-b)*d))-y)/2;
  if(t<star){p=y;q=t;D=d;star=t;}
 }
 const N=BigInt(j*j),P=BigInt(p*1e6),A=BigInt(Math.ceil(1e6*q)),B=BigInt(Math.ceil(1e6*D));
 need(P>=0n&&A>0n&&B>0n);
 const sigma=(BigInt(epsInt)-S0)*S0+P*(P+2n*BigInt(data.bound3));
 const R=ceil9(2n*D0*(A*A+S0*S0)+B*S0*(D0-2n*N),2n*(2n*A+P)*S0*D0);
 const U=ceil9(sigma*D0*D0+B*B*N*N,(2n*A+P)*B*D0*D0);
 need(Number.isSafeInteger(R+U));
 gs.push(R/1e9);
 gc.push((R+U)/1e9);
}
function slope(j){return j<0?-gs[-j]:gs[j]}
function choose(h){
 let j0=0,r=1;
 for(let j=1;j<gc.length;j++){
   let a=gc[j]-gs[j]*abs(h);
   if(a<r){j0=j;r=a}
 }
 return h>=0?j0:-j0;
}
function lc(i,neg){
 let z=abs(wb[i])*.5,M=0;
 for(let [t,j] of grad[i])z+=j;
 for(let [a,b,v] of mix)if(a===i&&b===1)M+=v*.5;
 return [z,M]
}
const lir=[lc(0),lc(1)];

function pj(x,n) { let z=x*x; return n===8?z*z*z*z:z*z*z; }
function scalar(h,i){
 let h2=h*h,nh=1+h,u=pj(nh,8);
 let f=.5*(G[i]*h+C[i]*h2), c=-r*.5*(G[i]+2*C[i]*h);
 for(let k=0;k<cuts.length;k++){
  let t=cuts[k][0],j=cuts[k][1],e=t<0?-1:1,d=max(e*(h-t),0);
  f+=e*j*.25*d*d;c-=r*.5*j*d;
 }
 let d=(N[i]+wa[i]+wb[i]*h)*.5,z=( (N[i]+wa[i])*h+.5*wb[i]*h*h)*.5;
 for(let k=0;k<grad[i].length;k++){
  let t=grad[i][k][0],j=grad[i][k][1],e=t<0?-1:1,g=max(e*(h-t),0);
  d+=j*g;z+=e*j*.5*g*g;
 }
 let u0=l.St*u*.25;
 return {base:u*(-nh*.125)+u0*s*h,f,j:f+u0,c,d,z};
}
function err(h,D,U,V,i){
 const low=h-D, hi=h+D;
 let c=.5*abs(C[i]),d=.5*G[i]+max(C[i]*hi,C[i]*low);
 for(let k=0;k<cuts.length;k++){
  let t=cuts[k][0],j=cuts[k][1],e=t<0?-1:1;
  if((e>0?hi-t:t-low)>=-1e-12){
   c+=j*.25;d+=j*.5*max(e>0?hi-t:t-low,0);
  }
 }
 let z=.25*abs(wb[i]);
 for(let k=0;k<grad[i].length;k++)z+=.5*grad[i][k][1];
 let m2=q*q*U+p*p*V;
 let delta=m2*(c+7*abs(l.St)*pj(1+hi,6));
 return {c,d,z:m2*z,delta};
}
// Return upper values for C(h) at endpoints of a possible interval.
// One complete branch is chosen, with selection independent of the vertex.
function cap(u,D){
 let lo=u-D,hi=u+D, x=abs(u),t=1-x, S=u>=0?1:-1;
 let c1=high*t*(x-a);
 if(x<a) return {branch:0,S,lo,hi,u,D};
 let b=1,n=0;
 while(b*.5>=t+D && n<20){b*=.5;n++}
 let c2=t===0?0:Ce*t*t*Math.log(2/t);
 if(t+D<=.25 && S*lo>=0 && S*hi>=0 && c2<1-x*x-c1)
   return {branch:2,S,b,n};
 return {branch:1,S};
}
function capv(o,h){
 if(o.branch===0)return 1-a*low+abs(h)*(1-a)*low-(1-low)*o.u*(2*h-o.u);
 if(o.branch===1)return (high-1)*h*h-high*(1+a)*o.S*h+1+a*high;
 let x=1-o.S*h;if(x===0)return 0;
 let y=x,n=0;
 while(y<.5){y*=2;n++}
 let z=1-y;
 let tail=1/(20*y);for(let i=19;i>0;i--)tail=1/i+z*tail;return Ce*x*x*((n+1)*.693147181+z*tail);
}
function one(x,y,u,v,i){
 let h=q*x+p*y, D=q*u+p*v, A=(x+y)/2,B=(x-y)/2;
 let H=cap(h,D),X=cap(x,u),Y=cap(y,v);
 let xx=max(0,capv(X,x)),yy=max(0,capv(Y,y));
 let e=clip(sqrt((yy+1e-13)/(xx+1e-13)),.0005,2000);
 let k=abs(B)-B*B, d0=low*(a-(1-a)*abs(x)-x*x),d1=high*(1-abs(x))*(abs(x)-a), d2=1-x*x-xx;
 let id=d2>=max(d0,d1)?2:d0>d1?0:1;
 if(id===1&&abs(x)<u)id=0;
 let d=max(d0,d1,d2,.0000001), t=clip(2*p*sqrt(max(k,0)/d),p+1e-8,1);
 let gam=4*p*(1-p/t), sign=B>=0?1:-1;
 let ans=err(h,D,u*u,v*v,i), cdef=0;
 // psi=- (1+h)^9/8 + s lambdaSt h(1+h)^8/4 + s A*f(h)
 let ca=(abs(A)+(u+v)/2)*s*ans.c;
 if(l.St>=0 && 9*s*l.St<4.5)ca+=(-4.5+9*s*l.St)*(1+h-D)**7;
 else ca+=abs(l.St)*s/4*(28+8*(1+h+D))*(1+h+D)**6-4.5*(1+h-D)**7;
 cdef=max(0,ca*q*q+s*ans.d*q/2)*u*u+max(0,ca*p*p+s*ans.d*p/2)*v*v;
 ans.e0=cdef;
 let vals=[],sum=[0,0,0,0],cd=1e6,cm=0,dm=0;
 for(let k=0;k<4;k++){
  let Xv=x+(k&1?u:-u),Yv=y+(k&2?v:-v), hv=q*Xv+p*Yv;
  let Bv=(Xv-Yv)/2;
  let dx=id===0?low*(a-(1-a)*abs(Xv)-Xv*Xv):id===1?high*(1-abs(Xv))*(abs(Xv)-a):1-Xv*Xv-capv(X,Xv);
  let h2=h*(2*hv-h),b2=B*(2*Bv-B);
  let b0=capv(H,hv)-s*b2;
  let b1=1-h2-s*sign*Bv;
  let b3=1-h2-(s-gam)*b2-gam*sign*Bv-(1-t)*dx;
  let b4=q*(q+p*e)*capv(X,Xv)+p*(p+q/e)*capv(Y,Yv);
  let bs=[b0,b1,b3,b4], sc=scalar(hv,i);
  for(let j=0;j<4;j++)sum[j]+=bs[j]*.25;
  vals.push({b:bs,sc,h:hv,A:(Xv+Yv)/2,B:Bv});
  cd=min(cd,sc.c);cm+=.25*sc.c;dm+=.25*sc.d;
 }
 let idb=sum.indexOf(min(...sum));
 for(let k=0;k<4;k++)vals[k].b=vals[k].b[idb];
 ans.vals=vals;
 let jj=choose(h),z=slope(jj),gt=gc[abs(jj)];
 ans.choice={H,X,Y,id,idb,e,t,sign,jj};
 ans.g=gt-z*h;
 for(let j=0;j<4;j++)vals[j].g=gt-z*vals[j].h;
 ans.e0+=K*abs(z)*(lir[i][0]*(q*q*u*u+p*p*v*v)+lir[i][1]*p*q*(u*u+v*v));
 ans.cb=cd;ans.cm=cm;ans.dm=dm;ans.mx=sum[idb];
 return ans;
}

function pair(x,y,u,v){
 let j=one(x,y,u,v,0),k=one(y,x,v,u,1);
 let e0=j.e0+k.e0+(mid0+mid1)*u*u+(mid0-mid1)*v*v;
 let e1=j.z+k.z+abs(l.adj4)*(u*u+v*v)/16;
 for(let m of mix)if(m[1]===1){
  let z=(m[0]===0?1:-1)*a/2;
  e1+=m[2]*.25*(abs(p*q-z)*u*u+abs(p*q+z)*v*v);
 }
 let eJ=j.delta+k.delta;
 let vals=[];
 for(let i=0;i<4;i++){
  let f=j.vals[i],g=k.vals[(i>>1)|((i&1)<<1)],A=f.A,B=f.B;
  let base=f.sc.base+g.sc.base+s*A*(f.sc.f+g.sc.f);
  let v1=f.sc.z+g.sc.z;
  vals.push({A,B,f,g,base,v1,c0:f.sc.j+g.sc.j,c1:a*(f.sc.j-g.sc.j),dP:f.sc.d,dN:g.sc.d});
 }
 return {x,y,u,v,j,k,e0,e1,eJ,vals};
}
function co(c){return c>=.0}
function tst(x,y,z,t,v,rec=0){
 if(x<0||v<0)return false;
 if(y>=0 && z>=0 && t>=0)return true;
 if(rec>=10)return false;
 let a=.5*(x+y),b=.5*(y+z),c=.5*(z+t),d=.5*(t+v);
 let e=.5*(a+b),f=.5*(b+c),g=.5*(c+d),u=.5*(e+f),w=.5*(f+g),m=.5*(u+w);
 return m>=0&&tst(x,a,e,u,m,rec+1)&&tst(m,w,g,d,v,rec+1);
}
function weight(o,d){
 
 let L=K*(o.dm+d)*.5, theta=o.g<sqrt(max(0,o.mx))?clip(o.cm*o.g/max(1e-10,L),0,1):1;
 let D=L*theta/sqrt(max(o.mx,1e-10));
 return [min(1000000,max(0,D-o.cm,.4*D-o.cb,.0001-o.cb)),theta];
}
function adj(x,b,d){
 let [w,t]=b;
 return -K*K*d*d*t*t/(4*(x.sc.c+w))-w*x.b-K*(1-t)*d*x.g
}
function point(L,b,c,o,h,dJ,e0,e1,w0,w1,w2,w3,debug=false) {
 let U=L.U,u=L.u,T=L.T,v=L.v;
 let E=(b.A+c.A)*.5,e=(b.A-c.A)*.5,F=(b.B+c.B)*.5,f=(b.B-c.B)*.5;
 let q0=L.cc+b.base+c.base+(l.A+4.5)*E+l.B*F
 +U*E*l.m01+u*e*l.m11+T*F*l.m21+v*f*l.m31
 +E*E*l.m03+e*e*l.m13+F*F*l.m23+f*f*l.m33
 +l.cross0g*(U*F-T*E)+l.cross1g*(u*f-v*e)
 -s*(l.cross0j*T*E+l.cross1j*v*e+l.cross0h*F*E+l.cross1h*f*e);
 let v1=l.ZB*(f-a*v)-s*f*l.ZQ+l.Zu*u+l.ZA*e+b.v1-c.v1+l.adj0*u*E+l.adj1*U*e+l.adj4*E*e;
 let v2=L.beta+l.Z2A*E+l.Z2B*F-s*(l.Z2P*E+2*l.Z2Q*F);
 let v3=L.gamma+l.Z3A*e;
 let j0=b.c0+c.c0+l.P+l.m02*U+l.m04*E-l.cross0j*T-l.cross0h*F;
 let j1=b.c0-c.c0+l.m12*u+l.m14*e-l.cross1j*v-l.cross1h*f;
 let j2p=b.c1+c.c1+l.Q+l.m22*T+l.m24*F+l.cross0j*U+l.cross0h*E;
 let j3=b.c1-c.c1+l.m32*v+l.m34*f+l.cross1j*u+l.cross1h*e;
 let jd=[0,0,0,0],cd=[b.dP,b.dN,c.dP,c.dN],Hf=[b.f.h,b.g.h,c.f.h,c.g.h];
 for(let k=0;k<mix.length;k++){
  let Lm=mix[k],coef=Lm[2];
  for(let i=Lm[0];i<4;i+=2){
   let t=i^Lm[1],u=(i<2?1:-1)*coef/4,h=Hf[i],F=Hf[t];
   v1+=u*(2*h+h*F+F*(i<2?b.A:c.A)-h*(t<2?b.A:c.A));
   cd[i]+=coef*.5*(1+F);jd[i]+=u*F/s;jd[t]-=u*h/s;
  }
 }
 let p0=jd[0],p1=jd[1],p2=jd[2],p3=jd[3];
 let g0=p0+p1+p2+p3+l.adj2*u+l.adj5*e,g1=p0+p1-p2-p3+l.ZP+l.adj3*U+l.adj6*E;
 let g2=a*(p0-p1+p2-p3),g3=a*(p0-p1-p2+p3)+l.ZQ;
 q0+=adj(b.f,w0,cd[0])+adj(b.g,w1,cd[1])+adj(c.f,w2,cd[2])+adj(c.g,w3,cd[3]);
 let J=[j0,j1,j2p,j3],H=[g0,g1,g2,g3];
 for(let i=0;i<4;i++){
   if(i>=2)break;let j=J[i],g=H[i],t=eta[i],ep=i<2?dJ:a*dJ,den=1/(4*j2[i]);
   q0-=den*sq(abs(j)+ep);
   v1-=den*2*j*g;e1+=den*2*ep*abs(g);
   v2-=den*(g*g+2*t*j+2*ep*abs(t));
   v3-=den*(2*g*t);
 }
 let d0=q0-e0;
 if(debug)return [d0,v1,e1,v2,v3,lead];
 d0-=threshold+1e-5;v2=(v2-1e-6)/6;
 v1*=.25;v3*=.25;e1=(e1+1e-6)*.25;
 return d0>0&&tst(d0,v1-e1,v2,v3,lead-1e-6)&&tst(d0,-v1-e1,v2,-v3,lead-1e-6);
}
function verify(L,o,h,debug=false){
 let d=[0,0,0,0],Hf=[q*o.x+p*o.y,p*o.x+q*o.y,q*h.x+p*h.y,p*h.x+q*h.y];
 for(let i=0;i<mix.length;i++){
  let Lm=mix[i],x=Lm[0];d[x]+=Lm[2]*.5*(1+Hf[x^Lm[1]]);d[x+2]+=Lm[2]*.5*(1+Hf[(x+2)^Lm[1]]);
 }
 let w0=weight(o.j,d[0]),w1=weight(o.k,d[1]),w2=weight(h.j,d[2]),w3=weight(h.k,d[3]);
 let dJ=o.eJ+h.eJ,e0=o.e0+h.e0,e1=o.e1+h.e1;
 for(let k=0;k<4;k++){
   let b=o.vals[k];
   for(let j=0;j<4;j++){
    let c=h.vals[j];
    let ok=point(L,b,c,o,h,dJ,e0,e1,w0,w1,w2,w3,debug);
    if(debug)return ok;
    if(!ok)return false;
   }
 }
 return certify(L,o,h,w0,w1,w2,w3);
}

// Arithmetic enclosure. Midpoint +/- radius, binary64, finite values only.
class Ball {
 constructor(x,e){this.x=x;this.e=e;}
}
function nc(x){return new Ball(x,0)}
function dc(x){return pub(x,0)}
function pub(x,e){
 if(!(abs(x)<1e40 && e>=0 && e<1e40))throw Error('nonfinite');
 return new Ball(x,1.00000000000001*e+1e-15*(1+abs(x)));
}
function ad(a,b){return pub(a.x+b.x,a.e+b.e)}
function su(a,b){return pub(a.x-b.x,a.e+b.e)}
function mu(a,b){return pub(a.x*b.x,abs(a.x)*b.e+abs(b.x)*a.e+a.e*b.e)}
function dv(a,b){
 if(!(b.x>b.e && b.x-b.e>1e-12))throw Error('denom');
 let t=a.x/b.x;
 return pub(t,(a.e+(abs(t)+1e-15*(1+abs(t)))*b.e)/(b.x-b.e));
}
function ng(a){return new Ball(-a.x,a.e)}
function ab(a){return new Ball(abs(a.x),a.e)}
function rp(a){return new Ball(max(0,a.x),a.e)}
function po(a,k){let x=a;for(let i=1;i<k;i++)x=mu(x,a);return x}
function up(a){return a.x+a.e+1e-15*(1+abs(a.x)+a.e)}
function dn(a){return a.x-a.e-1e-15*(1+abs(a.x)+a.e)}
function branchMax(a,b){return nc(max(up(a),up(b)))}
function strictCore(){
 const l={};for(let [k,v] of Object.entries(data.multipliers))l[k]=dc(v/1e9);
 const a=dc(data.a/1000),s=su(nc(1),mu(a,a)),r=mu(a,a),m=nc(0),upper=dc(data.m/1000),W=dc(wt/1000),baseW=dc(data.w/1000),V=su(W,mu(m,m)),p=dv(su(nc(1),a),nc(2)),q=su(nc(1),p);
 const Ce=dc(entropyConstant(data.a)),low=dv(su(nc(1),a),ad(nc(1),a)),high=dv(ad(a,nc(0.75)),su(nc(1),a));
 const ku=nc(K);
 need(dn(su(mu(mu(ku,ku),s),mu(r,V)))>0);
 const L0=su(mu(nc(3),baseW),mu(mu(nc(2),upper),upper)), hg1=ad(mu(dc(0.2),l['hg0.2']),mu(dc(0.4),l['hg0.4'])),hg2=ad(mu(dc(0.04),l['hg0.2']),mu(dc(0.16),l['hg0.4']));
 const j2=[l.m05,l.m15,l.m25,l.m35],eta=[l.Z2P,nc(0),l.Z2Q,nc(0)];
 const lead=su(su(ad(su(su(mu(nc(2),hg1),mu(mu(nc(3),hg2),L0)),mu(mu(a,s),l.Z3A)),l.T4),dv(po(l.Z2P,2),mu(nc(4),l.m05))),dv(po(l.Z2Q,2),mu(nc(4),l.m25)));
 const B0=su(su(su(su(su(su(ad(dv(po(ad(nc(1),a),9),nc(4)),dv(po(su(nc(1),a),9),nc(4))),dv(mu(mu(mu(l.St,a),s),su(po(ad(nc(1),a),8),po(su(nc(1),a),8))),nc(2))),mu(V,ad(ad(ad(ad(ad(ad(l.Z2,l.Zu),mu(a,l.ZA)),mu(mu(s,m),l.Z2B)),l.m10),mu(a,l.m11)),mu(r,l.m13)))),mu(m,ad(l.v,l.B))),mu(mu(m,m),ad(ad(l.m20,l.m21),l.m23))),mu(mu(mu(nc(3),V),V),l.T4)),mu(hg2,su(mu(nc(6),po(V,3)),mu(mu(nc(9),L0),po(V,2)))));
 need(dn(lead)>0);for(let b of j2)need(dn(b)>0);
 const sl=labs.map(L=>{
  let U=nc(L.U),u=nc(L.u),T=nc(L.T),v=nc(L.v);
  let cc=ad(ad(ad(ad(ad(ad(B0,mu(l.u,U)),mu(l.v,T)),mu(mu(l.m00,U),U)),mu(mu(l.m10,u),u)),mu(mu(l.m20,T),T)),mu(mu(l.m30,v),v));
  let beta=su(ad(su(l.Z2,mu(r,ad(mu(l.Z2A,U),mu(l.Z2B,T)))),mu(mu(mu(nc(2),s),m),l.Z2Q)),mu(U,ad(ad(ad(mu(r,l.adj0),mu(a,l.adj1)),mu(mu(s,r),l.adj2)),mu(mu(a,r),ad(l.adj4,mu(s,l.adj5))))));
  let gamma=su(mu(mu(ng(po(a,3)),l.Z3A),u),mu(mu(nc(2),hg1),u));
  return {U,u,T,v,cc,beta,gamma};
 });
 const G=[l.G1,l['G-1']],C=[l.C1,l['C-1']],n=[l.N1,l['N-1']];
 const WA=[ad(l['W1,1'],l['W1,-1']),ad(l['W-1,1'],l['W-1,-1'])],WB=[su(l['W1,1'],l['W1,-1']),su(l['W-1,1'],l['W-1,-1'])];
 const mid0=dv(ad(ad(ad(l.m03,l.m13),l.m23),l.m33),nc(16)),mid1=dv(mu(ng(s),ad(l.cross0h,l.cross1h)),nc(16));
 need(dn(su(mid0,ab(mid1)))>0);
 const cutb=cuts.map(([t,v])=>[dc(t),dc(v),nc(t<0?-1:1)]),
 gradb=grad.map(L=>L.map(([t,v])=>[dc(t),dc(v),nc(t<0?-1:1)])),
 mixb=mix.map(([x,y,v])=>[x,y,dc(v)]);
 need(dn(l.St)>0);
 function scalar(h,i){
  let h2=mu(h,h),nh=ad(nc(1),h),u=po(nh,8);
  let f=mu(nc(0.5),ad(mu(G[i],h),mu(C[i],h2))),c=mu(mu(ng(r),nc(0.5)),ad(G[i],mu(mu(nc(2),C[i]),h)));
  for(let k=0;k<cutb.length;k++){
   let t=cutb[k][0],j=cutb[k][1],e=cutb[k][2],d=rp(mu(e,su(h,t)));
   f=ad(f,mu(mu(mu(mu(e,j),nc(0.25)),d),d));c=su(c,mu(mu(mu(r,nc(0.5)),j),d));
  }
  let d=mu(ad(ad(n[i],WA[i]),mu(WB[i],h)),nc(0.5)),z=mu(ad(mu(ad(n[i],WA[i]),h),mu(mu(mu(nc(0.5),WB[i]),h),h)),nc(0.5));
  for(let k=0;k<gradb[i].length;k++){
   let t=gradb[i][k][0],j=gradb[i][k][1],e=gradb[i][k][2],g=rp(mu(e,su(h,t)));
   d=ad(d,mu(j,g));z=ad(z,mu(mu(mu(mu(e,j),nc(0.5)),g),g));
  }
  let u0=mu(mu(l.St,u),nc(0.25));
  return {base:ad(mu(u,mu(ng(nh),nc(0.125))),mu(mu(u0,s),h)),f,j:ad(f,u0),c,d,z};
 }
 function err(h,D,U,V,i){
  const lo=su(h,D),hi=ad(h,D);
  let c=mu(nc(0.5),ab(C[i])),d=ad(mu(nc(0.5),G[i]),branchMax(mu(C[i],hi),mu(C[i],lo)));
  for(let k=0;k<cutb.length;k++){
   let t=cutb[k][0],j=cutb[k][1],delta=cutb[k][2].x>0?su(hi,t):su(t,lo);
   if(up(delta)>=0){
    c=ad(c,mu(j,nc(0.25)));d=ad(d,mu(mu(j,nc(0.5)),rp(delta)));
   }
  }
  let z=mu(nc(0.25),ab(WB[i]));
  for(let k=0;k<gradb[i].length;k++)z=ad(z,mu(nc(0.5),gradb[i][k][1]));
  let m2=ad(mu(mu(q,q),U),mu(mu(p,p),V));
  let delta=mu(m2,ad(c,mu(mu(nc(7),l.St),po(ad(nc(1),hi),6))));
  return {c,d,z:mu(m2,z),delta};
 }
 function capv(o,h){
  const S=nc(o.S);
  if(o.branch===0){const t=nc(o.u);return su(ad(su(nc(1),mu(a,low)),mu(mu(ab(h),su(nc(1),a)),low)),mu(mu(su(nc(1),low),t),su(mu(nc(2),h),t)))}
  if(o.branch===1)return ad(ad(su(mu(mu(su(high,nc(1)),h),h),mu(mu(mu(high,ad(nc(1),a)),S),h)),nc(1)),mu(a,high));
  // f(x)=x^2 log(2/x) increasing and convex on [0,.26].
  let y=up(su(nc(1),mu(S,h)));
  need(y>0 && y<.26);
  let x=nc(y),n=0;
  while(y<.5){y*=2;n++}
  let z=nc(1-y),Y=nc(y),N=nc(n+1);
  let tail=dv(nc(1),mu(nc(20),Y));
  for(let i=19;i>0;i--){let I=nc(i);tail=ad(dv(nc(1),I),mu(z,tail))}
  return mu(mu(mu(Ce,x),x),ad(mu(N,dc(0.693147181)),mu(z,tail)));
 }

 function one(x,y,u,v,i,choice){
  let h=ad(mu(q,x),mu(p,y)),D=ad(mu(q,u),mu(p,v)), A=dv(ad(x,y),nc(2)),B=dv(su(x,y),nc(2));
  let {H,X,Y,id,idb}=choice,e=nc(choice.e),t=nc(choice.t),sign=nc(choice.sign);
  need(t.x<=1 && t.x>=up(p) && abs(sign.x)===1 && e.x>.0004 && e.x<2100);
  if(id===1)need(abs(x.x)>=u.x);
  let gam=mu(mu(nc(4),p),su(nc(1),dv(p,t)));
  let ans=err(h,D,mu(u,u),mu(v,v),i);
   let jj=choice.jj;
   need(Number.isInteger(jj)&&abs(jj)<=128);
   let z=dc(slope(jj)),gt=dc(gc[abs(jj)]),lip=dv(ab(WB[i]),nc(2)),M=nc(0);
   for(let g of gradb[i])lip=ad(lip,g[1]);
   for(let b of mixb)if(b[0]===i&&b[1]===1)M=ad(M,dv(b[2],nc(2)));
  let ca=ad(ad(mu(mu(ad(ab(A),dv(ad(u,v),nc(2))),s),ans.c),mu(ad(ng(nc(4.5)),mu(mu(nc(9),s),l.St)),po(su(ad(nc(1),h),D),7))),mu(rp(ad(ng(nc(4.5)),mu(mu(nc(9),s),l.St))),su(po(ad(ad(nc(1),h),D),7),po(su(ad(nc(1),h),D),7))));
  ans.e0=ad(ad(mu(mu(rp(ad(mu(mu(ca,q),q),dv(mu(mu(s,ans.d),q),nc(2)))),u),u),mu(mu(rp(ad(mu(mu(ca,p),p),dv(mu(mu(s,ans.d),p),nc(2)))),v),v)),mu(mu(ku,ab(z)),ad(mu(lip,ad(mu(mu(mu(q,q),u),u),mu(mu(mu(p,p),v),v))),mu(mu(mu(M,p),q),ad(mu(u,u),mu(v,v))))));
  let vals=[];
  for(let k=0;k<4;k++){
    let Xv=nc(x.x+(k&1?u.x:-u.x)),Yv=nc(y.x+(k&2?v.x:-v.x)),hv=ad(mu(q,Xv),mu(p,Yv));
    let Bv=dv(su(Xv,Yv),nc(2));
    let h2=mu(h,su(mu(nc(2),hv),h)),b2=mu(B,su(mu(nc(2),Bv),B));
    let b;
    if(idb===0)b=su(capv(H, hv),mu(s,b2));
    if(idb===1)b=su(su(nc(1),h2),mu(mu(s,sign),Bv));
    if(idb===2){
     let dx=id===0?mu(low,su(su(a,mu(su(nc(1),a),ab(Xv))),mu(Xv,Xv))):id===1?mu(mu(high,su(nc(1),ab(Xv))),su(ab(Xv),a)):su(su(nc(1),mu(Xv,Xv)),capv(X, Xv));
     b=su(su(su(su(nc(1),h2),mu(su(s,gam),b2)),mu(mu(gam,sign),Bv)),mu(su(nc(1),t),dx));
    }
    if(idb===3)b=ad(mu(mu(q,ad(q,mu(p,e))),capv(X, Xv)),mu(mu(p,ad(p,dv(q,e))),capv(Y, Yv)));
    vals.push({b,sc:scalar(hv,i),h:hv,g:su(gt,mu(z,hv)),A:dv(ad(Xv,Yv),nc(2)),B:Bv});
  }
  ans.vals=vals;
  return ans;
 }
 function pair(o){
  if(o.balls)return o.balls;
  let x=nc(o.x),y=nc(o.y),u=nc(o.u),v=nc(o.v);
  let j=one(x,y,u,v,0,o.j.choice),k=one(y,x,v,u,1,o.k.choice);
  let e0=ad(ad(ad(j.e0,k.e0),mu(mu(ad(mid0,mid1),u),u)),mu(mu(su(mid0,mid1),v),v));
  let e1=ad(ad(j.z,k.z),dv(mu(ab(l.adj4),ad(mu(u,u),mu(v,v))),nc(16)));
  for(let b of mixb)if(b[1]===1){
    let z=b[0]===0?dv(a,nc(2)):dv(ng(a),nc(2));
    e1=ad(e1,mu(mu(b[2],nc(0.25)),ad(mu(mu(ab(su(mu(p,q),z)),u),u),mu(mu(ab(ad(mu(p,q),z)),v),v))));
  }
  let eJ=ad(j.delta,k.delta),vals=[];
  for(let i=0;i<4;i++){
    let f=j.vals[i],g=k.vals[(i>>1)|((i&1)<<1)],A=f.A,B=f.B;
    let base=ad(ad(f.sc.base,g.sc.base),mu(mu(s,A),ad(f.sc.f,g.sc.f)));
    let v1=ad(f.sc.z,g.sc.z);
    vals.push({A,B,f,g,base,v1,c0:ad(f.sc.j,g.sc.j),c1:mu(a,su(f.sc.j,g.sc.j)),dP:f.sc.d,dN:g.sc.d});
  }
  return o.balls={e0,e1,eJ,vals};
 }
 function adj(x,b,d){
   let [w,t]=b;
   need(w.x>=0&&t.x>=0&&t.x<=1);
   return su(su(dv(mu(mu(mu(mu(mu(ng(ku),ku),d),d),t),t),mu(nc(4),ad(x.sc.c,w))),mu(w,x.b)),mu(mu(mu(ku,su(nc(1),t)),d),x.g));
 }
 function point(L,b,c,dJ,e0,e1,w0,w1,w2,w3){
  let U=L.U,u=L.u,T=L.T,v=L.v;
  let E=mu(ad(b.A,c.A),nc(0.5)),e=mu(su(b.A,c.A),nc(0.5)),F=mu(ad(b.B,c.B),nc(0.5)),f=mu(su(b.B,c.B),nc(0.5));
  let q0=su(ad(ad(ad(ad(ad(ad(ad(ad(ad(ad(ad(ad(ad(ad(L.cc,b.base),c.base),mu(ad(l.A,nc(4.5)),E)),mu(l.B,F)),mu(mu(U,E),l.m01)),mu(mu(u,e),l.m11)),mu(mu(T,F),l.m21)),mu(mu(v,f),l.m31)),mu(mu(E,E),l.m03)),mu(mu(e,e),l.m13)),mu(mu(F,F),l.m23)),mu(mu(f,f),l.m33)),mu(l.cross0g,su(mu(U,F),mu(T,E)))),mu(l.cross1g,su(mu(u,f),mu(v,e)))),mu(s,ad(ad(ad(mu(mu(l.cross0j,T),E),mu(mu(l.cross1j,v),e)),mu(mu(l.cross0h,F),E)),mu(mu(l.cross1h,f),e))));
  let v1=ad(ad(ad(su(ad(ad(ad(su(mu(l.ZB,su(f,mu(a,v))),mu(mu(s,f),l.ZQ)),mu(l.Zu,u)),mu(l.ZA,e)),b.v1),c.v1),mu(mu(l.adj0,u),E)),mu(mu(l.adj1,U),e)),mu(mu(l.adj4,E),e));
  let v2=su(ad(ad(L.beta,mu(l.Z2A,E)),mu(l.Z2B,F)),mu(s,ad(mu(l.Z2P,E),mu(mu(nc(2),l.Z2Q),F))));
  let v3=ad(L.gamma,mu(l.Z3A,e));
  let j0=su(su(ad(ad(ad(ad(b.c0,c.c0),l.P),mu(l.m02,U)),mu(l.m04,E)),mu(l.cross0j,T)),mu(l.cross0h,F));
  let j1=su(su(ad(ad(su(b.c0,c.c0),mu(l.m12,u)),mu(l.m14,e)),mu(l.cross1j,v)),mu(l.cross1h,f));
  let j2p=ad(ad(ad(ad(ad(ad(b.c1,c.c1),l.Q),mu(l.m22,T)),mu(l.m24,F)),mu(l.cross0j,U)),mu(l.cross0h,E));
  let j3=ad(ad(ad(ad(su(b.c1,c.c1),mu(l.m32,v)),mu(l.m34,f)),mu(l.cross1j,u)),mu(l.cross1h,e));
  let jd=[nc(0),nc(0),nc(0),nc(0)],cd=[b.dP,b.dN,c.dP,c.dN],Hf=[b.f.h,b.g.h,c.f.h,c.g.h];
  for(let k=0;k<mixb.length;k++){
    let Lm=mixb[k],coef=Lm[2];
    for(let i=Lm[0];i<4;i+=2){
      let t=i^Lm[1],w=i<2?dv(coef,nc(4)):dv(ng(coef),nc(4)),h=Hf[i],F=Hf[t],a0=i<2?b.A:c.A,a1=t<2?b.A:c.A;
      v1=ad(v1,mu(w,su(ad(ad(mu(nc(2),h),mu(h,F)),mu(F,a0)),mu(h,a1))));
      cd[i]=ad(cd[i],mu(mu(coef,nc(0.5)),ad(nc(1),F)));jd[i]=ad(jd[i],dv(mu(w,F),s));jd[t]=su(jd[t],dv(mu(w,h),s));
    }
  }
  let p0=jd[0],p1=jd[1],p2=jd[2],p3=jd[3];
  let g0=ad(ad(ad(ad(ad(p0,p1),p2),p3),mu(l.adj2,u)),mu(l.adj5,e)),g1=ad(ad(ad(su(su(ad(p0,p1),p2),p3),l.ZP),mu(l.adj3,U)),mu(l.adj6,E));
  let g2=mu(a,su(ad(su(p0,p1),p2),p3)),g3=ad(mu(a,ad(su(su(p0,p1),p2),p3)),l.ZQ);
  q0=ad(ad(ad(ad(q0,adj(b.f, w0, cd[0])),adj(b.g, w1, cd[1])),adj(c.f, w2, cd[2])),adj(c.g, w3, cd[3]));
  let J=[j0,j1,j2p,j3],H=[g0,g1,g2,g3];
  for(let i=0;i<4;i++){
    if(i>=2)break;let j=J[i],g=H[i],t=eta[i],ep=i<2?dJ:mu(a,dJ),den=dv(nc(1),mu(nc(4),j2[i]));
    q0=su(q0,mu(den,po(ad(ab(j),ep),2)));
    v1=su(v1,mu(mu(mu(den,nc(2)),j),g));e1=ad(e1,mu(mu(mu(den,nc(2)),ep),ab(g)));
    v2=su(v2,mu(den,ad(ad(mu(g,g),mu(mu(nc(2),t),j)),mu(mu(nc(2),ep),ab(t)))));
    v3=su(v3,mu(den,mu(mu(nc(2),g),t)));
  }
  let target=dc(threshold);
  let d0=grid(su(su(q0,e0),target)),d2=grid(dv(v2,nc(6))),d4=grid(lead);
  return itst(d0,grid(dv(su(v1,e1),nc(4))),d2,grid(dv(v3,nc(4))),d4)&&itst(d0,grid(dv(su(ng(v1),e1),nc(4))),d2,grid(dv(ng(v3),nc(4))),d4);
 }
 function grid(v){
  let t=Math.floor(dn(v)*16777216);
  need(Number.isSafeInteger(t)&&abs(t)<2**51);
  return t;
 }
 function itst(x,y,z,t,v,rec=0){
   if(x<0||v<0)return false;
   if(y>=0&&z>=0&&t>=0)return true;
   if(rec>=15)return false;
   let a=Math.floor((x+y)/2),b=Math.floor((y+z)/2),c=Math.floor((z+t)/2),d=Math.floor((t+v)/2);
   let e=Math.floor((a+b)/2),f=Math.floor((b+c)/2),g=Math.floor((c+d)/2);
   let u=Math.floor((e+f)/2),w=Math.floor((f+g)/2),m=Math.floor((u+w)/2);
   return m>=0&&itst(x,a,e,u,m,rec+1)&&itst(m,w,g,d,v,rec+1);
 }
 return function certify(L,o,h,b0,b1,b2,b3){
   let x=pair(o),y=pair(h),dJ=ad(x.eJ,y.eJ),e0=ad(x.e0,y.e0),e1=ad(x.e1,y.e1);
   let w0=b0.map(nc),w1=b1.map(nc),w2=b2.map(nc),w3=b3.map(nc),label=sl[labs.indexOf(L)];
   for(let i=0;i<4;i++)for(let j=0;j<4;j++){
     if(!point(label,x.vals[i],y.vals[j],dJ,e0,e1,w0,w1,w2,w3))return false;
   }
   return true;
 }
}
const certify=strictCore();

let cells=0,leaves=0,top=0,t0=Date.now(),maxsize=5e6;

function children(o){
 if(!o.children){
   let u=o.u*.5,v=o.v*.5,x=o.x,y=o.y;
   let arr=[pair(x-u,y-v,u,v),pair(x+u,y-v,u,v),pair(x-u,y+v,u,v),pair(x+u,y+v,u,v)];
   if(u>=.015625)o.children=arr;
   return arr;
 }
 return o.children;
}
function size(o){
 return o.e0+o.e1+o.eJ+100*o.u*o.u;
}
function visit(L,o,h,d){
 if(++cells>maxsize)throw Error("limit");
 if(d>top)top=d;
 if(verify(L,o,h)){leaves++;return;}
 if(d>=36){console.log('fail',o.x,o.y,o.u,h.x,h.y,h.u,verify(L,o,h,true));throw Error('depth');}
 if(size(o)>=size(h)){
  let c=children(o);
  for(let i of [0,3])visit(L,c[i],h,d+1);
 } else {
  let c=children(h);
  for(let i of [0,3])visit(L,o,c[i],d+1);
 }
}

let root=pair(0,0,1,1),total=0;
for(let i of [0,1,4]){
 cells=leaves=top=0;
 visit(labs[i],root,root,0);
 need(2*leaves===cells+1);
 total+=leaves;
 console.log('Orbit',i,'leaves',leaves,'depth',top);
}
console.log('PASS',key,'bound',threshold,'leaves',total);

