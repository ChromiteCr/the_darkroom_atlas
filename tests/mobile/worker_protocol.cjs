"use strict";
// This lab has no DOM. It can corrupt a cached object and inspect the raw
// ABI explicitly, without including a debugging API in the deployed worker.
const assert = require("node:assert/strict"), fs = require("node:fs");
const vm = require("node:vm"), path = require("node:path");
const {MessageChannel} = require("node:worker_threads");
const {createHash} = require("node:crypto");
const folder = process.argv[2];
const read = file=>fs.readFileSync(path.join(folder,file));
const hash = bytes=>createHash("sha256").update(bytes).digest("hex");
const build = read("phone.json");
const identity = hash(build), manifest = JSON.parse(build);
const context = vm.createContext({MessageChannel,self:{},crypto,TextEncoder,TextDecoder,
  WebAssembly,performance});
vm.runInContext(read("worker.js").toString() + `
  globalThis.lab={initialize,cache,channel,resolveRequest,screen,integrate,
    setId:id=>{ latest=id; }};
`, context);

async function test(moduleName) {
  const wasm=read(moduleName);
  const {initialize,cache,resolveRequest,screen,setId,integrate}=context.lab;
  cache.clear();
  const otherName=moduleName==="strip.wasm" ? "strip-simd.wasm" : "strip.wasm";
  await assert.rejects(initialize({identity,build,wasm,moduleName:otherName}),/mismatch/);
  await assert.rejects(initialize({identity,build,wasm,moduleName:"tone.js"}),/mismatch/);
  await assert.rejects(initialize({identity,build,wasm}),/mismatch/);
  const bad=Buffer.from(wasm);
  bad[bad.length-1]^=1;
  await assert.rejects(initialize({identity,build,moduleName,wasm:bad}),/mismatch/);
  await assert.rejects(initialize({identity:"stale",build,moduleName,wasm}),/identity/);
  const module=new WebAssembly.Module(wasm);
  assert.deepEqual(WebAssembly.Module.imports(module),[]);
  const engine=await initialize({identity,build,moduleName,wasm});
  const {api}=engine;
  const inputs = new Float64Array(api.memory.buffer,api.strip_inputs(),7);
  inputs.set([1.625,.25,0,100,1.53,.5,0]);
  assert.equal(api.strip_result(),0);
  assert.ok(Number.isNaN(api.strip_consumption()));
  assert.equal(api.strip_begin(480,0),9);
  assert.equal(api.strip_consumption(),0);
  assert.equal(api.strip_advance(),9);
  assert.equal(api.strip_result(),0);
  // A replacement starts at t=0 even when the previous unit completed.
  assert.equal(api.strip_begin(360,0),9);
  for(let i=0; i<11; ++i) assert.equal(api.strip_advance(),9);
  assert.equal(api.strip_advance(),0);
  assert.ok(api.strip_result()>0);
  assert.equal(api.strip_advance(),1);
  assert.equal(api.strip_begin(409,0),3);
  assert.equal(api.strip_result(),0);
  assert.equal(api.strip_begin(480,2),1);
  assert.equal(api.strip_result(),0);
  inputs[2]=Number.NaN;
  assert.equal(api.strip_begin(480,0),1);

  // A maximum over the accepted prefix can only increase. A failed
  // primary prefix yields no partial result and cannot enter the cache.
  assert.ok(Number.isNaN(api.strip_consumption()));
  const testVector=[1.5,0,0,100,1.53,.5,0], prefix=[];
  const active=()=>true;
  const pause=async()=>{ prefix.push(api.strip_consumption()); };
  const cap=manifest.gate.primary.maxConsumption;
  const trial=await integrate(engine,testVector,480,false,active,pause,cap);
  assert.equal(trial,null);
  assert.ok(api.strip_consumption()>cap && prefix.length<7);
  assert.equal(api.strip_result(),0);
  assert.equal(cache.size,0);
  prefix.length=0;
  const full=await integrate(engine,testVector,480,false,active,pause);
  assert.equal(prefix.length,7);
  assert.ok(prefix.every((v,i)=>v>=0 && (i===0 || v>=prefix[i-1])));
  assert.equal(api.strip_consumption(),full.stats.max_depletion);
  assert.equal(screen(full,manifest.gate,false).accepted,false);
  const fine=await integrate(engine,testVector,480,true,active,pause);
  assert.equal(screen(fine,manifest.gate,true).accepted,true);
  setId(30);
  const exact=await resolveRequest(engine,{id:30,revision:31,seconds:480,
    amounts:Object.fromEntries(manifest.ingredients.map((k,i)=>[k,testVector[i]]))});
  assert.equal(exact.kind,"curve");
  assert.ok(exact.record.refined && !exact.cached);
  assert.deepEqual(exact.record.curve,fine.curve);
  assert.deepEqual(exact.record.bulk,fine.bulk);
  assert.deepEqual(exact.record.stats,fine.stats);
  assert.equal(cache.size,1);
  cache.clear();

  const amounts={"metol-sulfate":1.625,"potassium-bromide":.25,
    "sodium-sulfite":100,"borax-pentahydrate":1.53,"dtpa":.5};
  async function request(id,blend=amounts,seconds=480) {
    setId(id);
    return resolveRequest(engine,{id,revision:id,amounts:blend,seconds});
  }
  assert.equal(cache.size,0);
  const first=await request(1);
  assert.equal(first.cached,false);
  assert.equal(first.record.identity,identity);
  const original=JSON.stringify(first.record);
  const key=first.record.key;
  assert.equal(first.record.moduleName,moduleName);
  assert.deepEqual(JSON.parse(key),[identity,moduleName,480,[1.625,.25,0,100,1.53,.5,0]]);
  const otherEngine=await initialize({identity,build,moduleName:otherName,wasm:read(otherName)});
  const alternate=await resolveRequest(otherEngine,{id:1,revision:1,amounts,seconds:480});
  assert.equal(alternate.cached,false);
  assert.notEqual(alternate.record.key,key);
  assert.equal(alternate.record.moduleName,otherName);
  assert.deepEqual(alternate.record.curve,first.record.curve);
  assert.deepEqual(alternate.record.bulk,first.record.bulk);
  assert.deepEqual(alternate.record.stats,first.record.stats);
  assert.ok((await request(2,Object.fromEntries(Object.entries(amounts).reverse()))).cached);
  cache.get(key).record.curve[1]+=.005;
  const cleared=await request(3);
  assert.ok(!cleared.cached && JSON.stringify(cleared.record)===original);
  // Even a well-formed cached record cannot cross time or recipe identities.
  const other=await request(4,amounts,600);
  cache.set(key,cache.get(other.record.key));
  assert.equal((await request(5)).cached,false);
  const stale=await request(6,amounts,360);
  cache.get(stale.record.key).checksum="old";
  assert.equal((await request(7,amounts,360)).cached,false);
  const interrupted=request(8,{...amounts,"metol-sulfate":2});
  setId(9);
  await assert.rejects(interrupted,err=>typeof err==="symbol");
  for(let i=10;i<20;++i) await request(i,{...amounts,"metol-sulfate":1.51+.03*i});
  assert.equal(cache.size,8);
  assert.ok(!cache.has(key));
  await assert.rejects(request(20,{...amounts,extra:1}),/Unsupported ingredient/);
  await assert.rejects(request(21,amounts,479),/Unsupported time/);
  await assert.rejects(request(22,{...amounts,"metol-sulfate":0}),/no developing agent/);
  const {highlights}=manifest.gate;
  const fake = {indicator:2,stats:{max_depletion:.1},curve:full.curve};
  const primary={maxPct:1/1.75,maxRatio:0,maxIndicator:2,maxConsumption:.2};
  assert.equal(screen(fake,{primary,highlights},false).accepted,false);
  // Separate the pre-existing error margin from the highlight gate. The
  // latter must act before insertion, even on the second attempt.
  const small={...primary,maxPct:.25};
  const limits={primary:small,refined:small,highlights};
  assert.equal(highlights.cover,35);
  assert.equal(highlights.limit,.99);
  assert.equal(screen(fake,limits,false).accepted,true);
  const density=y=>highlights.base+highlights.gradient*Math.log10(y/highlights.grey);
  for (const refined of [false,true]) {
    for (const [index,y,expected] of [
      [28,.989999,true],[28,.990001,false],[28,1.010001,false],
      [29,.990001,false],[35,1.009999,false],[29,1.010001,false],
      [35,.989999,true],[35,1.1,false]
    ]) {
      const curve=Array.from({length:36},(_,i)=>density(i<index ? .25 : y));
      const result=screen({...fake,curve},limits,refined);
      assert.equal(result.highlightSafe,expected);
      assert.equal(result.accepted,expected);
    }
    assert.equal(screen({...fake,curve:[]},limits,refined).accepted,false);
    for (const change of [{cover:28},{limit:1}]) {
      assert.equal(screen(fake,{...limits,highlights:{...highlights,...change}},refined).accepted,false);
    }
  }
  const high={...amounts,"metol-sulfate":2.5,"potassium-bromide":0};
  const keys=Array.from(cache.keys());
  for (const id of [23,24]) {
    const blocked=await request(id,high,720);
    assert.equal(blocked.kind,"draft");
    assert.match(blocked.reason,/highlight uncertainty/);
    assert.deepEqual(Array.from(cache.keys()),keys);
  }
  // Regression from the sweep. The two knots bracketing white did not
  // protect the intermediate probe for this exact 720 s recipe.
  const boundary={...high,"metol-sulfate":1.94};
  assert.equal((await request(25,boundary,720)).kind,"draft");
  assert.deepEqual(Array.from(cache.keys()),keys);
  assert.equal((await request(26,boundary,480)).kind,"curve");
  assert.equal((await request(27,high,480)).kind,"curve");
  assert.equal(screen(fake,manifest.gate,false).accepted,false);
  assert.equal(api.memory.buffer.byteLength,inputs.buffer.byteLength);
}
test("strip.wasm").then(()=>test("strip-simd.wasm")).catch(err=>{console.error(err);process.exitCode=1;}).finally(()=>{
  context.lab.channel.port1.close();
  context.lab.channel.port2.close();
});
