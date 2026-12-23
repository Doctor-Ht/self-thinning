// Node.js >=18. Continuous-time local self-thinning on a periodic square.
// No external packages. Run via plane.js.
// Units: uniform initial density = 1; resource supply p = 1; mortality prefactor = 1.
// A death removes all of this plant's mass. Only surviving plants collect future resources.
"use strict";
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
function generator(s) {
  // Mulberry32; use midpoints of bins to exclude exactly 0 and 1.
  return () => {
    s = (s + 0x6D2B79F5) | 0;
    let z = Math.imul(s ^ (s >>> 15), 1 | s);
    z ^= z + Math.imul(z ^ (z >>> 7), 61 | z);
    return (((z ^ (z >>> 14)) >>> 0) + 0.5) / 4294967296;
  };
}
function trial(L, seed, alpha, bias, times, check = false) {
  const rand = generator(seed), S=L*L, N=S, half=L/2;
  const x=new Float64Array(N), y=new Float64Array(N), alive=new Uint8Array(N).fill(1);
  const area=new Float64Array(N), mass=new Float64Array(N), stamp=new Float64Array(N);
  const nearest=new Int32Array(N), w=new Float64Array(N), bit=new Float64Array(N+1);
  const adj=Array.from({length:N},()=>[]);
  let n=N,t=0;
  for(let i=0;i<N;i++){x[i]=rand()*L; y[i]=rand()*L;}
  // Select a proposal with a sum tree. Update totals from current children.
  const base = 2**Math.ceil(Math.log2(N)), tree=new Float64Array(2*base);
  function rate(i,u) {
    w[i]=u;
    let k=base+i;
    tree[k]=u;
    while(k>1){k>>=1;tree[k]=tree[2*k]+tree[2*k+1];}
  }
  function total(){return tree[1]}
  function draw(r){
    let k=1;
    while(k<base){
      k*=2;
      if(r>=tree[k] && tree[k+1]>0){r-=tree[k];k++;}
    }
    const j=k-base;
    assert(j<N && alive[j] && w[j]>0);
    return j;
  }
  // Grid for nearby points, periodically rescaled. Event probabilities never use a grid approximation.
  let G,dx,grid;
  function regrid(){
    G=Math.max(1,Math.floor(Math.sqrt(n/2))); dx=L/G;
    grid=Array.from({length:G*G},()=>[]);
    for(let i=0;i<N;i++)if(alive[i])grid[Math.floor(x[i]/dx)+G*Math.floor(y[i]/dx)].push(i);
  }
  regrid();
  // Clip the periodic Voronoi cell against successive bisectors. Each edge is tagged
  // with its opposing site. Only cells sharing an edge with a lost site can change.
  let px=[],py=[],tag=[],qx=[],qy=[],nextTag=[];
  function update(i) {
    mass[i]+=(t-stamp[i])*area[i]; stamp[i]=t;
    if(n===1){nearest[i]=-1;area[i]=S;rate(i,0);adj[i].length=0;return;}
    const xi=x[i],yi=y[i],u=Math.floor(xi/dx),v=Math.floor(yi/dx);
    px[0]=px[3]=-half;px[1]=px[2]=half;
    py[0]=py[1]=-half;py[2]=py[3]=half;
    for(let k=0;k<4;k++)tag[k]=-1;
    let m=4,rad2=2*half*half,best=Infinity,jmin=-1;
    for(let r=0;;r++) {
      for(let b=v-r;b<=v+r;b++) {
        const fy=Math.floor(b/G),row=G*(b-fy*G);
        const step=(b===v-r||b===v+r)?1:2*r;
        for(let a=u-r;a<=u+r;a+=step) {
          const fx=Math.floor(a/G),cells=grid[row+a-fx*G];
          for(let q=0;q<cells.length;q++) {
            const j=cells[q]; if(j===i||!alive[j])continue;
            const X=x[j]+fx*L-xi, Y=y[j]+fy*L-yi, d2=X*X+Y*Y;
            if(d2<best){best=d2;jmin=j;}
            if(d2>4*rad2)continue;
            // Half plane: dot((X,Y),(px,py)) <= d²/2.
            const h=d2*.5;
            let prev=m-1,dp=px[prev]*X+py[prev]*Y-h,k=0;
            for(let z=0;z<m;z++) {
              const df=px[z]*X+py[z]*Y-h;
              if((df>0)!==(dp>0)){
                const f=dp/(dp-df);
                qx[k]=px[prev]+f*(px[z]-px[prev]);qy[k]=py[prev]+f*(py[z]-py[prev]);
                nextTag[k++]=(df>0)?tag[z]:j;
              }
              if(df<=0){qx[k]=px[z];qy[k]=py[z];nextTag[k++]=tag[z];}
              prev=z; dp=df;
            }
            m=k; [px,qx]=[qx,px];[py,qy]=[qy,py];[tag,nextTag]=[nextTag,tag];
            rad2=0;
            for(let z=0;z<m;z++)rad2=Math.max(rad2,px[z]**2+py[z]**2);
          }
        }
      }
      const edge=Math.min(xi-(u-r)*dx,(u+r+1)*dx-xi,yi-(v-r)*dx,(v+r+1)*dx-yi);
      if(edge*edge>4*rad2)break;
    }
    let twice=0; const ids=adj[i];ids.length=0;
    for(let z=0,k=m-1;z<m;k=z++) {
      twice+=px[k]*py[z]-px[z]*py[k];
      if(tag[z]>=0 && !ids.includes(tag[z]))ids.push(tag[z]);
    }
    assert(twice>0 && jmin>=0 && ids.includes(jmin));
    area[i]=twice/2; nearest[i]=jmin;
    rate(i,Math.pow(best,-alpha/2));
  }
  for(let i=0;i<N;i++)update(i);
  const at=(i,time)=>mass[i]+(time-stamp[i])*area[i];
  let loss=0, error=0;
  function verify(time) {
    let sum=0,bio=0,W=0,count=0;
    for(let i=0;i<N;i++)if(alive[i]){
      sum+=area[i]; bio+=at(i,time);W+=w[i];count++;
      if(n>1) {
        const j=nearest[i];assert(alive[j]);
        let a=Math.abs(x[i]-x[j]),b=Math.abs(y[i]-y[j]);
        a=Math.min(a,L-a);b=Math.min(b,L-b);
        assert(area[i]+1e-8>=Math.PI*(a*a+b*b)/4);
        if(check){
          for(let k=0;k<N;k++)if(i!==k&&alive[k]){
            let c=Math.abs(x[i]-x[k]),d=Math.abs(y[i]-y[k]);
            c=Math.min(c,L-c);d=Math.min(d,L-d);
            assert(a*a+b*b<=c*c+d*d+1e-9);
          }
          for(const k of adj[i]) assert(alive[k] && adj[k].includes(i));
        }
      }
    }
    assert(count===n && Math.abs(W-total())<1e-7*Math.max(1,W));
    error=Math.max(error,Math.abs(sum/S-1),Math.abs((bio+loss)/S-time)/Math.max(1,time));
    assert(error<1e-8,"area or biomass balance failed");
    return bio;
  }
  const rows=[];
  let step=0;
  while(step<times.length) {
    const W=total(),proposal=n>1?t-Math.log(rand())/((1+bias)*W):Infinity;
    while(step<times.length && times[step]<=proposal) {
      const time=times[step++],B=verify(time);
      rows.push([L,seed,alpha,bias,time,n,B,n/S,B/n,B/S,error]);
    }
    if(step===times.length)break;
    t=proposal;
    const i=draw(rand()*W),j=nearest[i];
    // Exact rejection sampling of a time-varying bounded size effect.
    // A heavier neighbour increases the risk of mortality.
    const mi=at(i,t),mj=at(j,t);
    if(bias && rand()*(1+bias)>1+bias*(mj-mi)/(mj+mi))continue;
    loss+=mi;alive[i]=0;rate(i,0);n--;
    if(n<0.6*G*G)regrid();
    for(const k of adj[i]) {assert(alive[k]);update(k);}
    if(check)verify(t);
  }
  return rows;
}
module.exports={trial};
