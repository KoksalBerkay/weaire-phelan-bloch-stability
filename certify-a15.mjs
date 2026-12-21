"use strict";
// Closed real intervals [centre-radius, centre+radius]. Only the coefficient
// stage uses this representation. The subsequent node budget is in the paper.
const EPS=1/562949953421312, TINY=1e-200;
const Z=[0,0], C=x=>[x,0], neg=a=>[-a[0],a[1]];
const add=(a,b)=>{if(!a[0]&&!a[1])return b;if(!b[0]&&!b[1])return a;
 const c=a[0]+b[0];return[c,(a[1]+b[1]+EPS*Math.abs(c)+TINY)*(1+4*EPS)];};
const sub=(a,b)=>add(a,neg(b));
const mul=(a,b)=>{if((!a[0]&&!a[1])||(!b[0]&&!b[1]))return Z;
 const c=a[0]*b[0];return[c,(Math.abs(a[0])*b[1]+Math.abs(b[0])*a[1]+a[1]*b[1]+EPS*Math.abs(c)+TINY)*(1+4*EPS)];};
const sc=(a,b)=>{if(b===0)return Z;if(b===1)return a;if(b===-1)return neg(a);
 const c=a[0]*b;return[c,(Math.abs(b)*a[1]+EPS*Math.abs(c)+TINY)*(1+4*EPS)];};
const inv=a=>{const b=Math.abs(a[0])-a[1];if(!(b>0))throw Error('division encloses zero');
 const c=1/a[0];return[c,(a[1]/(Math.abs(a[0])*b)+EPS*Math.abs(c)+TINY)*(1+6*EPS)];};
const div=(a,b)=>mul(a,inv(b));
const vsum=(a,b)=>a.map((v,i)=>add(v,b[i]));
const vsub=(a,b)=>a.map((v,i)=>sub(v,b[i]));
const sm=(a,k)=>a.map(v=>mul(v,k));
const dot=(a,b)=>add(add(mul(a[0],b[0]),mul(a[1],b[1])),mul(a[2],b[2]));
const cr=(a,b)=>[sub(mul(a[1],b[2]),mul(a[2],b[1])),sub(mul(a[2],b[0]),mul(a[0],b[2])),sub(mul(a[0],b[1]),mul(a[1],b[0]))];
const lo=a=>a[0]-a[1], hi=a=>a[0]+a[1], zv=[Z,Z,Z];
const D16=10n**16n, a16=12599210498948730n,b16=12599210498948734n;
if(!(a16**3n<2n*D16**3n&&b16**3n>2n*D16**3n))throw Error('cuberoot bracket');
const xroot=[1.2599210498948732,5e-16], W=sub(C(1.25),xroot), wj=i=>i<2?Z:W;
if(!(lo(W)>-.01&&hi(W)<.01))throw Error('weight radius');
for(const [n,b] of [[5n,2236067977499789n],[6n,2449489742783177n]]){
 const D=10n**15n;if(!(b*b<n*D*D&&(b+3n)**2n>n*D*D))throw Error('sqrt bracket');
}
const invNorm=q=>inv(q===4?C(1):q===5?[1.118033988749895,2e-15]:q===6?[1.224744871391589,2e-15]:(()=>{throw Error('unsupported norm '+q);})());
// Check the actual binary64 balls by exact powers as well. All three
// centres are in [1,2), so scaling by 2^52 recovers an exact integer.
function checkRoot([c,r],power,num,den) {
 const C=BigInt(c*2**52), R=BigInt(Math.floor(r*2**52));
 if (!((C-R)**power*den < num*(2n**52n)**power &&
       (C+R)**power*den > num*(2n**52n)**power)) throw Error('binary root ball');
}
checkRoot(xroot,3n,2n,1n);
checkRoot([1.118033988749895,2e-15],2n,5n,4n);
checkRoot([1.224744871391589,2e-15],2n,6n,4n);
const sites=[[0,0,0],[1,1,1],[.5,0,1],[1.5,0,1],[1,.5,0],[1,1.5,0],[0,1,.5],[0,1,1.5]];
const nd=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
const nc=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function verifySymmetry(){
 const mods=x=>((x%2)+2)%2, key=x=>x.map(mods).join(',');
 const group=[a=>[-a[0],a[1],a[2]],a=>[a[0],-a[1],a[2]],a=>[a[0],a[1],-a[2]],a=>[a[1],a[2],a[0]],a=>[a[0]+1,a[2]+1,a[1]+1]];
 const S=sites.map(key);
 for(const g of group)for(let i=0;i<8;i++){
  const j=S.indexOf(key(g(sites[i])));
  if(j<0||(i<2)!==(j<2))throw Error('wrong space-group action');
 }
}
function geometry(emit){
 verifySymmetry();
 const cells=[];
 for(let i=0;i<8;i++){
  const all=[];
  for(let j=0;j<8;j++)for(let x=-2;x<=2;x++)for(let y=-2;y<=2;y++)for(let z=-2;z<=2;z++){
   if(j===i&&!x&&!y&&!z)continue;
   const shift=[x,y,z],a=sites[j].map((t,k)=>t+2*shift[k]-sites[i][k]), q=4*nd(a,a);
   if(q<=19)all.push({j,shift,a,q,ar:a.map(C),b:sc(add(C(q/4),sub(wj(i),wj(j))),.5)});
  }
  const P=[];let minGap=Infinity,maxSq=0,ori=Infinity;
  for(let r=0;r<all.length;r++)for(let t=r+1;t<all.length;t++)for(let w=t+1;w<all.length;w++){
   const A=all[r],B=all[t],C0=all[w],cof=[nc(B.a,C0.a),nc(C0.a,A.a),nc(A.a,B.a)],det=nd(A.a,cof[0]);
   if(det===0)continue;
   const iv=inv(C(det)), p=sm(vsum(vsum(sm(cof[0].map(C),A.b),sm(cof[1].map(C),B.b)),sm(cof[2].map(C),C0.b)),iv);
   let reject=false,g=Infinity;
   for(let v=0;v<all.length;v++)if(v!==r&&v!==t&&v!==w){
    const gap=sub(all[v].b,dot(all[v].ar,p));
    if(hi(gap)<-1e-12){reject=true;break;}
    g=Math.min(g,lo(gap));
   }
   if(reject)continue;
   if(!(g>.24))throw Error('ambiguous chamber '+[i,r,t,w,g]);
   minGap=Math.min(minGap,g);maxSq=Math.max(maxSq,hi(dot(p,p)));P.push({tr:[r,t,w],p});
  }
  if(!(maxSq<.73*.73))throw Error('radius bound');
  const F=[];
  for(let j=0;j<all.length;j++){
   const seq=P.map((v,k)=>v.tr.includes(j)?k:-1).filter(k=>k>=0);
   if(!seq.length)continue;
   if(seq.length<3)throw Error('face with fewer than three vertices');
   const cm=seq.map(k=>P[k].p.map(t=>t[0])).reduce((a,b)=>a.map((x,k)=>x+b[k]),[0,0,0]).map(x=>x/seq.length);
   const p0=P[seq[0]].p.map((t,k)=>t[0]-cm[k]), a=all[j].a, a2=nc(a,p0);
   const angle=k=>{const q=P[k].p.map((t,k)=>t[0]-cm[k]);return Math.atan2(nd(q,a2),nd(q,p0));};
   seq.sort((a,b)=>angle(a)-angle(b));
   for(let t=0;t<seq.length;t++){
    const u=seq[t],v=seq[(t+1)%seq.length],edge=vsub(P[v].p,P[u].p);
    for(const z of seq)if(z!==u&&z!==v){
     const x=lo(dot(all[j].ar,cr(edge,vsub(P[z].p,P[u].p))));
     if(!(x>.02))throw Error('invalid face orientation');ori=Math.min(ori,x);
    }
   }
   let ww=zv;for(let t=0;t<seq.length;t++)ww=vsum(ww,cr(P[seq[t]].p,P[seq[(t+1)%seq.length]].p));
   const ar=sc(mul(dot(all[j].ar,ww),invNorm(all[j].q)),.5);
   F.push({j,vs:seq,vol:div(mul(mul(all[j].b,invNorm(all[j].q)),ar),C(3))});
  }
  if(i<2){
   if(F.some(({j})=>all[j].j<2||all[j].q!==5))throw Error('wrong Z12 normals');
   const rat=P.map(({tr})=>{
    const [a,b,c]=tr.map(j=>all[j].a.map(x=>2*x)), D=nd(a,nc(b,c));
    const R=[nc(b,c),nc(c,a),nc(a,b)];
    return [R[0].map((x,j)=>2*(x+R[1][j]+R[2][j])*Math.sign(D)),BigInt(Math.abs(D))];
   });
   const gcd=(a,b)=>{while(b){[a,b]=[b,a%b];}return a;};
   const den=rat.reduce((s,[,d])=>s/gcd(s,d)*d,1n);
   const p=rat.map(([n,d])=>n.map(x=>BigInt(x)*den/d));
   let six=0n;
   for(const {vs} of F)for(let t=1;t+1<vs.length;t++){
    const a=p[vs[0]],v=nc(p[vs[t]],p[vs[t+1]]);
    six+=a[0]*v[0]+a[1]*v[1]+a[2]*v[2];
   }
   if(six!==24n*den**3n)throw Error('incorrect exact Z12 volume constant');
  }
  const Ve=F.reduce((s,f)=>add(s,f.vol),Z);
  if(F.length!==(i<2?12:14)||P.length!==(i<2?20:24)||!(lo(Ve)>.99999999&&hi(Ve)<1.00000001))throw Error('unexpected cell');
  const Neigh=F.map(({j})=>all[j]),E=F.map((f,j)=>({j,vs:f.vs}));
  const vert=P.map(v=>({p:v.p.map(t=>t[0]),tr:v.tr.map(idx=>F.findIndex(f=>f.j===idx))}));
  cells.push({i,Neigh,E,vert});
  emit({cell:i,F:F.length,V:P.length,minGap,maxSq,ori,volume:Ve});
 }
 return {cells,sites};
}

// Treat periodic images as separate variables until the Fourier assembly.
// Summation then identifies copies with their correct Bloch phases.
function assemble(geom,emit){
const zs=zv, us=[[1,0,0],[0,1,0],[0,0,1],[0,0,0]].map(a=>a.map(C)), ng=us.map(a=>a.map(neg));
const out=[];
for(const cell of geom.cells){
 const {i,Neigh,E,vert}=cell; const D=4*(1+Neigh.length), Nv=vert.length;
 const globals=[{j:i,shift:[0,0,0]},...Neigh];
 const N=Neigh.map(o=>({...o,a:o.ar,b:o.b,L1:invNorm(o.q)}));
 const a1=(j,u)=>u<4?ng[u]: (u>>2)===j+1?us[u%4]:zs;
 const w1=(j,u)=>u===3?1: u===4*(j+1)+3?-1:0;
 const b1=(j,u)=>add(dot(N[j].a,a1(j,u)),C(w1(j,u)/2));
 const invs=vert.map(o=>{const [A,B,C]=o.tr.map(j=>N[j].a);const c=[cr(B,C),cr(C,A),cr(A,B)];const d=inv(dot(A,c[0]));return c.map(t=>sm(t,d));});
 const vinv=(m,vals)=> {let a=zs;for(let p=0;p<3;p++)a=vsum(a,sm(invs[m][p],vals[p]));return a;};
 const zv=vert.map((o,m)=>vinv(m,o.tr.map(j=>N[j].b)));
 for(let m=0;m<Nv;m++){
  const vv=zv[m], o=vert[m];
  for(let j=0;j<N.length;j++) if(!o.tr.includes(j)){
    const gap=sub(N[j].b,dot(N[j].a,vv));
    if(gap[0]-gap[1]<=0.1)throw Error('active-cell sign failure');
  }
 }
 const z1=Array.from({length:D},(_,u)=>vert.map((o,m)=>vinv(m,o.tr.map(j=>sub(b1(j,u),dot(a1(j,u),zv[m]))))));
 const gA=Array(D).fill(Z),gV=Array(D).fill(Z);
 const hA=Array.from({length:D},()=>Array(D).fill(Z)), hV=Array.from({length:D},()=>Array(D).fill(Z));
 const faces=E.map(e=>{
   const j=e.j, a=N[j].a, b=N[j].b, rs=e.vs, pairs=rs.map((t,p)=>[t,rs[(p+1)%rs.length]]);
   let W=zs;
   for(const [z1,z2] of pairs)W=vsum(W,cr(zv[z1],zv[z2]));
   const W1=Array.from({length:D},(_,u)=>{
      let w=zs;for(const [m,n] of pairs)w=vsum(w,vsum(cr(z1[u][m],zv[n]), cr(zv[m],z1[u][n])));
      return w;
   });
   const invl=N[j].L1, pow2=mul(invl,invl),pow3=mul(pow2,invl),pow5=mul(pow3,pow2);
   const invl1=Array.from({length:D},(_,u)=>neg(mul(dot(a,a1(j,u)),pow3)));
   const num=dot(a,W), num1=W1.map((w,u)=>add(dot(a,w),dot(a1(j,u),W)));
   const ar=sc(mul(num,invl),.5), L=mul(b,invl), dL=invl1.map((v,u)=>add(mul(b,v),mul(b1(j,u),invl)));
   const dA=invl1.map((v,u)=>sc(add(mul(num,v),mul(num1[u],invl)),.5));
   for(let u=0;u<D;u++){gA[u]=add(gA[u],dA[u]);gV[u]=add(gV[u],div(add(mul(dA[u],L),mul(ar,dL[u])),C(3)));}
   return {j,a,b,pairs,W1,num,num1,ar,L,dL,dA,invl,invl1,pow3,pow5};
 });
 for(let u=0;u<D;u++)for(let v=u;v<D;v++){
   const z2=vert.map((o,m)=>vinv(m,o.tr.map(j=>sub(sub(dot(a1(j,u),a1(j,v)),dot(a1(j,u),z1[v][m])),dot(a1(j,v),z1[u][m])))));
   let ha=Z,hv=Z;
   for(const f of faces){
    const {j,a,b,pairs,W1,num,num1,ar,L,dL,dA,invl,invl1,pow3,pow5}=f;
    let W2=zs;
    for(const [m,n] of pairs)W2=vsum(W2,vsum(vsum(cr(z2[m],zv[n]),cr(zv[m],z2[n])),vsum(cr(z1[u][m],z1[v][n]),cr(z1[v][m],z1[u][n]))));
    const au=a1(j,u), av=a1(j,v), invol=sub(sc(mul(mul(dot(a,au),dot(a,av)),pow5),3),mul(dot(au,av),pow3));
    const nu2=add(add(dot(a,W2),dot(au,W1[v])),dot(av,W1[u]));
    const ar2=sc(add(add(mul(nu2,invl),mul(num1[u],invl1[v])),add(mul(num1[v],invl1[u]),mul(num,invol))),.5);
    const L2=add(add(mul(b,invol),mul(b1(j,u),invl1[v])),add(mul(b1(j,v),invl1[u]),mul(dot(au,av),invl)));
    ha=add(ha,ar2); hv=add(hv,div(add(add(mul(ar2,L),mul(dA[u],dL[v])),add(mul(dA[v],dL[u]),mul(ar,L2))),C(3)));
   }
   hA[u][v]=hA[v][u]=ha; hV[u][v]=hV[v][u]=hv;
 }
 out.push({i,globals,gA,gV,hA,hV}); emit(i);
}
let cc=Z,cb=Z;
for(const c of out)for(let k=3;k<c.gA.length;k+=4) if(c.globals[(k-3)/4].j>=2){
 cc=add(cc,c.gA[k]); if(c.i<2)cb=add(cb,c.gV[k]);
}
const lam=div(cc,cb);
if (!(Math.abs(cb[0]) - cb[1] > 4 &&
      Math.abs(lam[0]-0.3272421415705022)+lam[1] < 8.99e-12))
 throw Error('multiplier enclosure'); emit({lambda:lam,dS:cc,dV0V1:cb});
const a32=()=>({c:new Float64Array(1024),r:new Float64Array(1024)}), A=new Map();
const bitPar=i=> ((i&1)^((i>>1)&1)^((i>>2)&1))?-1:1;
for(const c of out){
 const m=c.globals.length*4, z=c.globals.map(o=>geom.sites[o.j].map((x,i)=>2*x+4*o.shift[i]));
 for(let u=0;u<m;u++)for(let v=0;v<m;v++){
   const j=u>>2,l=v>>2,key=z[l].map((x,i)=>x-z[j][i]).join(',');
   let a=A.get(key);if(a===undefined){a=a32();A.set(key,a);}
   const h=add(sub(c.hA[u][v],c.i<2?mul(lam,c.hV[u][v]):Z),mul(c.gV[u],c.gV[v]));
   for(let p=0;p<8;p++)for(let q=0;q<8;q++){
      const n=(32*(4*p+(u%4)))+4*q+(v%4);
      const b=add([a.c[n],a.r[n]],sc(h,bitPar(c.globals[j].j & p)*bitPar(c.globals[l].j & q)/8));
      a.c[n]=b[0];a.r[n]=b[1];
   }
 }
}
if(A.size!==237)throw Error('wrong Fourier support size');
return {lam, coeff:[...A].map(([key,o])=>[key.split(',').map(x=>Number(x)/2),Array.from(o.c),Array.from(o.r)])};
}

// Enclose the three pure second derivatives on the entire parameter box.
function certify(info,emit){
const coeff=info.coeff;
const fp=[1,1,2,6,24,120,720],qpow=i=>i<3?1:(i===3?2:0);
const pows=(a,n)=>{const p=[1];for(let i=1;i<=n;i++)p.push(p[i-1]*a);return p;};
const dmax=[new Float64Array(32),new Float64Array(32),new Float64Array(32)];
const U=8/5;let coeffmax=0,rcMax=0;
for(const [δ,a,r] of coeff){
 if(δ.reduce((m,x)=>m+Math.abs(x),0)>4)throw Error('wrong Fourier range');
 const z=Math.max(...[0,1].flatMap(u=>[0,1].map(v=>Math.abs(δ[0]+u*δ[1]+v*δ[2])))), zz=pows(z,6);
 const upper=(i,j)=>Math.abs(a[32*i+j])+r[32*i+j];
 for(let i=0;i<32;i++)for(let j=0;j<32;j++){
  const n=qpow(i)+qpow(j);
  coeffmax=Math.max(coeffmax,upper(i,j));rcMax=Math.max(rcMax,r[32*i+j]);
  const c0=upper(i,j);
  const base=(j===3||i===3)?[0,1,2].map(k=>((j===3?upper(i,k):0)+(i===3?upper(k,j):0))/2):[0,0,0];
  const c1=base.reduce((s,v)=>s+v,0);
  let c2=0,e2=[0,0],f2=[0,0];
  if(i===3&&j===3)for(let k=0;k<3;k++)for(let l=0;l<3;l++){
    const x=upper(k,l)/4;
    c2+=x;for(let j=1;j<=2;j++){
    if(k===j)e2[j-1]+=x;if(l===j)e2[j-1]+=x;if(k===j&&l===j)f2[j-1]+=2*x; }
  }
  for(const [c,m] of [[c0,n],[c1,n-1],[c2,n-2]]) if(c!==0){
    dmax[0][i]+=2*c*zz[m+2]/fp[m+2];
    for(let d=1;d<=2;d++){
      let d1=(m===n?0:m===n-1?base[d]:e2[d-1]);
      let d2=(m===n-2?f2[d-1]:0);
      dmax[d][i]+=d2*zz[m]/fp[m]+2*d1*Math.abs(δ[d])*(m>=1?zz[m-1]/fp[m-1]:U)+c*δ[d]*δ[d]*(m>=2?zz[m-2]/fp[m-2]:m===1?U:U*U);
    }
  }
 }
}
const D=dmax.map(r=>Math.max(...r));
if(!(D[0]<246.99&&D[1]<235.99&&D[2]<235.99&&rcMax<5.99e-11&&coeffmax<5.99))throw Error('range bound '+JSON.stringify([D,coeffmax,rcMax]));
emit({derivativeBounds:D,rcMax,coeffmax});
const n=32,dim=528,ncache=41*41*65, cache=new Uint8Array(ncache);
const preI=[],preJ=[],preQ=[],softI=[],softJ=[],softK=[];
for(let i=0;i<n;i++)for(let j=0;j<=i;j++){let ix=preI.length;preI.push(i);preJ.push(j);preQ.push(qpow(i)+qpow(j));if(i===3||j===3){softI.push(i);softJ.push(j);softK.push(ix);}}
const pairs=coeff.map(([δ,a,r])=>{return {δ,a,low:Float64Array.from(preI,(i,t)=>a[32*i+preJ[t]])};});
const Ereal=new Float64Array(5),Eimag=new Float64Array(5), Dreal=new Float64Array(dim),Dimag=new Float64Array(dim);
// E_4 by Taylor summation, then E_3,...,E_0 by downward recurrence.
function ell(s,z) {
 let r=z*z*z*z/24, im=0, tr=r,ti=0;
 const t=s*z;
 for(let j=1;j<=43;j++){const f=t/(4+j),tr0=-ti*f;ti=tr*f;tr=tr0;r+=tr;im+=ti;}
 Ereal[4]=r;Eimag[4]=im;
 Ereal[3]=s*r;Eimag[3]=s*im-z*z*z/6;
 Ereal[2]=s*Ereal[3]-z*z/2;Eimag[2]=s*Eimag[3];
 Ereal[1]=s*Ereal[2];Eimag[1]=s*Eimag[2]+z;
 Ereal[0]=s*Ereal[1]+1;Eimag[0]=s*Eimag[1];
}
function value(s,u,v){
 Dreal.fill(0);Dimag.fill(0);
 for(const {δ,a,low} of pairs){
  ell(s,δ[0]+δ[1]*u+δ[2]*v);
  for(let t=0;t<dim;t++){const q=preQ[t], A=low[t];Dreal[t]+=A*Ereal[q];Dimag[t]+=A*Eimag[q];}
  for(let w=0;w<softI.length;w++){
   const i=softI[w], j=softJ[w], t=softK[w], q=preQ[t];
   const b=(j===3?(a[32*i]+u*a[32*i+1]+v*a[32*i+2])/2:0)-(i===3?(a[j]+u*a[32+j]+v*a[64+j])/2:0);
   Dreal[t]-=b*Eimag[q-1];Dimag[t]+=b*Ereal[q-1];
   if(i===3&&j===3){
    const c=(a[0]+u*(a[1]+a[32])+v*(a[2]+a[64])+u*u*a[33]+u*v*(a[34]+a[65])+v*v*a[66])/4;
    Dreal[t]+=c*Ereal[2];Dimag[t]+=c*Eimag[2];
   }
  }
 }
}
const lr=new Float64Array(dim), li=new Float64Array(dim),di=new Float64Array(32), rowsum=new Float64Array(32);
let worstres=0, minPiv=1e99, maxL=0;
// A factor is a proposal. Acceptance also requires a small residual
// in both triangles of the Hermitian completion of the lower triangle.
function chol(μ){
 for(let i=0;i<n;i++){
   const oi=i*(i+1)/2;
   for(let j=0;j<i;j++){
     let a=Dreal[oi+j],b=Dimag[oi+j]; const oj=j*(j+1)/2;
     for(let k=0;k<j;k++){
       const x=lr[oi+k],y=li[oi+k],z=lr[oj+k],w=li[oj+k];
       a-=x*z+y*w;b-=y*z-x*w;
     }
     lr[oi+j]=a/di[j];li[oi+j]=b/di[j];
   }
   let p=Dreal[oi+i]-μ;
   for(let j=0;j<i;j++)p-=lr[oi+j]*lr[oi+j]+li[oi+j]*li[oi+j];
   if(p<=1e-4 || !Number.isFinite(p))return false;
   di[i]=Math.sqrt(p);lr[oi+i]=di[i];li[oi+i]=0;
 }
 rowsum.fill(0);
 let curMax=0;
 for(let t=0;t<dim;t++)curMax=Math.max(curMax,Math.abs(lr[t]),Math.abs(li[t]));
 if(!(curMax<10))return false;
 maxL=Math.max(maxL,curMax); minPiv=Math.min(minPiv,Math.min(...di));
 for(let i=0;i<n;i++){
   const oi=i*(i+1)/2;
   for(let j=0;j<=i;j++){
     let a=Dreal[oi+j]-(j===i?μ:0), b=j===i?0:Dimag[oi+j];const oj=j*(j+1)/2;
     for(let k=0;k<=j;k++){
       const x=lr[oi+k],y=li[oi+k],z=lr[oj+k],w=li[oj+k];
       a-=x*z+y*w;b-=y*z-x*w;
     }
     const c=Math.abs(a)+Math.abs(b); rowsum[i]+=c; if(j!==i)rowsum[j]+=c;
   }
 }
 const res=Math.max(...rowsum);worstres=Math.max(worstres,res);
 return res<1e-8;
}
let computed=0,countCoarse=0,countFine=0, both=0;
function get(s,u,v,level) {
 if(![s,u,v].every(Number.isInteger)||s<0||s>64||u<0||v<0||u>40||v>40)
  throw Error('grid index');
 if(v>u){const a=u;u=v;v=a;}
 const j=(v*41+u)*65+s;
 if(cache[j]!==0)return cache[j]>=level;
 value(s/40,u/40,v/40);computed++;
 if(!chol(.072))throw Error('fine failure at '+[s,u,v]);
 let l=1;
 if(s%2===0&&u%2===0&&v%2===0&&chol(.25)){l=2;both++;}
 cache[j]=l;
 return l>=level;
}
for(let s=0;s<64;s+=2){
 for(let u=0;u<40;u+=2)for(let v=0;v<=u;v+=2){
   let fine=false;
   for(let a=0;a<3;a+=2)for(let b=0;b<3;b+=2)for(let c=0;c<3;c+=2)if(!get(s+a,u+b,v+c,2))fine=true;
   if(fine){
    countFine++;
    for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)get(s+a,u+b,v+c,1);
   }else countCoarse++;
 }
 if(s%8===0)emit({s,computed,countCoarse,countFine,worstres,minPiv,maxL});
}
// A second traversal checks that every initial box has all its
// coarse corners at level 2 or the entire refined stencil at level 1.
let directlyCovered=0;
for(let s=0;s<64;s+=2)for(let u=0;u<40;u+=2)for(let v=0;v<=u;v+=2){
 let direct=true, fine=true;
 for(let x=s;x<=s+2;x++)for(let y=u;y<=u+2;y++)for(let z=v;z<=v+2;z++){
  const level=cache[65*(41*Math.min(y,z)+Math.max(y,z))+x];
  if(!(level>=1))fine=false;
  if(!((x|y|z)&1)&&level!==2)direct=false;
 }
 if(direct)directlyCovered++;
 else if(!fine)throw Error('missing refined corner');
}
if(directlyCovered!==countCoarse || cache.filter(x=>x!==0).length!==computed)
 throw Error('cover bookkeeping');
if(countCoarse+countFine!==6720)throw Error('incomplete box cover');
return {computed,countCoarse,countFine,fineBoxes:8*countFine,both,worstres,minPiv,maxL,D};
}
const emit=x=>console.log(JSON.stringify(x));
const geo=geometry(emit);
const info=assemble(geo,emit);
const result=certify(info,emit);
emit({passed:true,result});
