// Periodic line, only the two adjacent sites can lose or gain territory.
// Run with Node >=18. Pure JS with no external dependencies.
"use strict";
const fs=require("node:fs"), path=require("node:path"), assert=require("node:assert/strict");
function rng(s){
  return ()=>{s=(s+0x6D2B79F5)|0;let z=Math.imul(s^(s>>>15),1|s);
    z^=z+Math.imul(z^(z>>>7),61|z);return (((z^(z>>>14))>>>0)+.5)/4294967296};
}
function trial(L,seed,z,b,times) {
  const rnd=rng(seed), N=L, X=Array.from({length:N},()=>(Math.floor(rnd()*67108864)+rnd())*L/67108864).sort((x,y)=>x-y);
  assert(X.every((x,i)=>i===0 || X[i-1]<x));
  let t=0,n=N,deleted=0,err=0;
  const left=new Int32Array(N),right=new Int32Array(N),w=new Float64Array(N);
  const m=new Float64Array(N),stamp=new Float64Array(N),A=new Float64Array(N);
  const P=2**Math.ceil(Math.log2(N)), tree=new Float64Array(2*P);
  const gap=(i,j)=>j>i?X[j]-X[i]:L+X[j]-X[i];
  function set(i,rate) {
    let a=P+i; tree[a]=rate;
    while(a>1){a>>=1;tree[a]=tree[2*a]+tree[2*a+1]}
  }
  function update(i){
    m[i]+=A[i]*(t-stamp[i]);stamp[i]=t;
    const l=gap(left[i],i),r=gap(i,right[i]);
    A[i]=.5*(l+r);
    set(i,n>1?Math.min(l,r)**(-z):0);
  }
  for(let i=0;i<N;i++){left[i]=(i+N-1)%N;right[i]=(i+1)%N;update(i)}
  const at=(i,s)=>m[i]+(s-stamp[i])*A[i];
  let step=0,out=[];
  while(step<times.length) {
    const proposal=n===1?Infinity:t-Math.log(rnd())/((1+b)*tree[1]);
    while(step<times.length && times[step]<=proposal){
      const s=times[step++]; let B=0,length=0,k=0;
      for(let i=0;i<N;i++)if(left[i]>=0){B+=at(i,s);length+=A[i];k++}
      err=Math.max(err,Math.abs(length/L-1),Math.abs((B+deleted)/(s*L)-1));assert(k===n&&err<1e-8);
      out.push([L,seed,z,b,s,n,B,n/L,B/n,B/L,err]);
    }
    if(step===times.length)break;
    t=proposal;
    let a=1,r=tree[1]*rnd();
    while(a<P){a*=2;if(r>=tree[a] && tree[a+1]>0){r-=tree[a];a++}}
    const i=a-P,l=left[i],h=right[i],j=gap(l,i)<gap(i,h)?l:h;
    assert(l>=0 && h>=0 && n>1 && Number.isFinite(tree[1]),JSON.stringify({seed,i,n,t,l,h,w:tree[1]}));
    const mi=at(i,t),mj=at(j,t);
    if(rnd()*(1+b)>1+b*(mj-mi)/(mj+mi))continue;
    deleted+=mi;n--;set(i,0);right[l]=h;left[h]=l;right[i]=-1;left[i]=-1;
    update(l);if(l!==h)update(h);
  }
  return out;
}
const out=["L,seed,alpha,bias,time,count,live_mass,density,mean_mass,stand_mass,balance_error"];
for(const bias of [0,0.5]){
  const check=trial(32,523,2,bias,[.5,1,11,100,1e6]); assert(check.at(-1)[5]===1);
  const times=Array.from({length:33},(_,k)=>2**(k/2));
  for(let rep=0;rep<16;rep++){
    for(const row of trial(32768,937853+rep*1277,2,bias,times))out.push(row.join(","));
  }
}
fs.writeFileSync(path.join(__dirname,"line.csv"),out.join("\n")+"\n");
