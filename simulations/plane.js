// 2D stochastic thinning, z=2. Segment tree avoids loss of significance when a very close pair disappears.
"use strict";
const {trial}=require("./thinning.js"), fs=require("node:fs"), path=require("node:path");
const out=["L,seed,alpha,bias,time,count,live_mass,density,mean_mass,stand_mass,balance_error"];
const z=2,bias=.5;
const times=Array.from({length:33},(_,k)=>Math.pow(2,(k/4-2)*z));
const test=trial(10,824,z,bias,[.1,1,5,50,1e4],true);
if(test.at(-1)[5]!==1)throw Error("terminal test");
const L=Number(process.argv[2]||512);
for(let b=0;b<16;b++){
  const records=trial(L,674501+b*1319,z,bias,times);
  for(const row of records)out.push(row.join(","));
  console.log("Completed replicate",b+1);
}
fs.writeFileSync(path.join(__dirname,'plane'+L+'.csv'),out.join("\n")+"\n");
