"use strict";
// Offline numerical lab. Execute the exact worker's integration and validation
// functions, bypassing both the response cache and the policy being fitted.
const fs=require("node:fs"),vm=require("node:vm");
const {MessageChannel}=require("node:worker_threads");
async function main(){
  const input=JSON.parse(fs.readFileSync(0,"utf8"));
  const context=vm.createContext({MessageChannel,self:{},crypto,TextEncoder,TextDecoder,WebAssembly});
  const worker=fs.readFileSync(input.worker,"utf8");
  vm.runInContext(worker+'\nglobalThis.lab={sha,initialize,integrate,screen,channel};',context);
  const {sha,initialize,integrate,screen,channel}=context.lab;
  try {
    const wasm=fs.readFileSync(input.wasm);
    const build=new TextEncoder().encode(JSON.stringify(input.manifest));
    const engine=await initialize({identity:await sha(build),build,wasm});
    const results=[];
    for(const {vector,seconds,refined} of input.jobs){
      const start=performance.now();
      const result=await integrate(engine,vector,seconds,refined,()=>true,async()=>{});
      const ms=performance.now()-start;
      const policy=input.manifest.gate.primary ? screen(result,input.manifest.gate,refined) : {};
      results.push({values:Array.from(result.values),indicator:result.indicator,
        exposurePct:result.exposurePct,ms,...policy});
    }
    process.stdout.write(JSON.stringify({results,memory:engine.api.memory.buffer.byteLength}));
  } finally {
    channel.port1.close();
    channel.port2.close();
  }
}
main().catch(err=>{console.error(err);process.exitCode=1;});
