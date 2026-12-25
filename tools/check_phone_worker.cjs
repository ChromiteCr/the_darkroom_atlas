"use strict";
// Playwright supplies one in-memory document at a synthetic secure origin.
// The browser is offline and every other request is an error.
const assert=require("node:assert/strict");
const fs=require("node:fs");
const {chromium}=require("playwright");

async function check(page,html,scalar) {
  if (scalar) await page.addInitScript(()=>{
    // Simulate an engine without Wasm SIMD or the typed base64 decoder.
    WebAssembly.validate=()=>false;
    Object.defineProperty(Uint8Array,"fromBase64",{value:undefined});
  });
  const url="https://offline.invalid/strip";
  const errors=[], requests=[];
  page.on("pageerror",e=>errors.push(e.message));
  page.on("console",m=>{ if(m.type()==="error") errors.push(m.text().slice(0,250)); });
  await page.route("**/*",route=>{
    requests.push(route.request().url());
    if (requests.length===1 && route.request().url()===url)
      return route.fulfill({contentType:"text/html",body:html});
    return route.abort();
  });
  await page.goto(url);
  if (errors.length) throw Error(errors.join("\n"));
  const result=await page.evaluate(async()=>{
    const local=phoneSolver;
    const recipe=(metol,br)=>({...table.stock,hydroquinone:0,
      "metol-sulfate":metol,"potassium-bromide":br});
    const run=(m,b,t,revision)=>local.solve(recipe(m,b),t,revision);
    const a=await run(1.625,.25,480,1);
    if (a.kind!=="curve") return a;
    const b=await run(1.625,.25,480,2);
    const adjacent=await run(1.6250000000000002,.25,480,3);
    const differentTime=await run(1.625,.25,360,4);
    const zero=await run(1.5,0,480,5);
    const removed=recipe(1.5,0);
    delete removed["potassium-bromide"];
    const clean=await local.solve(removed,480,6);
    const uncertain=await run(1.5,0,720,7);
    const unsupported=await run(1.499,0,480,8);
    const noAgent=await run(0,0,480,9);
    const miss=await local.solve({...removed,"sodium-sulfite":99},480,10);
    const unknown=await local.solve({...removed,"other":.001},480,11);
    const invalid=await run(2,NaN,480,12);
    const rapid=[];
    for (let i=0;i<20;++i) rapid.push(run(1.5+.04*i,.16,480,20+i));
    const queue=await Promise.all(rapid);
    const interrupt=run(2,.15,720,41);
    await new Promise(resolve=>setTimeout(resolve,5));
    local.close();
    const abandoned=await interrupt;
    const restarted=await run(1.625,.25,480,42);
    local.clear();
    const afterClear=await run(1.625,.25,480,43);
    const stats=local.diagnostics();
    const summary={a,b,adjacent,differentTime,zero,clean,
      uncertain,unsupported,noAgent,miss,unknown,invalid,
      queue:queue.map(x=>[x.kind,x.revision]),abandoned,restarted,afterClear,stats};
    local.close();
    return summary;
  });
  if (!result.a) throw Error(JSON.stringify({result,errors}));
  const {a,b,adjacent,differentTime,zero,clean,uncertain,queue}=result;
  const moduleName=scalar ? "strip.wasm" : "strip-simd.wasm";
  assert.equal(a.record.moduleName,moduleName);
  assert.equal(JSON.parse(a.record.key)[1],moduleName);
  assert.equal(a.cached,false);
  assert.equal(a.record.refined,false);
  assert.equal(a.record.curve.length,36);
  assert.equal(a.record.stats.discontinuities,16);
  assert.ok(a.record.estimatePct<1);
  assert.ok(b.cached && b.revision===2);
  assert.deepEqual(a.record,b.record);
  assert.ok(!adjacent.cached && adjacent.record.key!==a.record.key);
  assert.ok(!differentTime.cached && differentTime.record.key!==a.record.key);
  assert.equal(zero.record.refined,true);
  assert.ok(zero.record.stats.discontinuities===16 && zero.record.bulk[4]>0);
  assert.deepEqual(clean.record,zero.record);
  assert.equal(clean.cached,true);
  assert.equal(uncertain.kind,"draft");
  assert.match(uncertain.reason,/uncertainty/);
  for(const k of ["unsupported","miss","noAgent","unknown","invalid"])
    assert.ok(["draft","rejected"].includes(result[k].kind) && !result[k].record);
  assert.match(result.noAgent.reason,/agent/);
  assert.ok(queue.slice(0,19).every(([kind])=>kind==="cancelled"));
  assert.deepEqual(queue[19],["curve",39]);
  assert.equal(result.abandoned.kind,"cancelled");
  for (const k of ["restarted","afterClear"]) {
    assert.equal(result[k].cached,false);
    assert.deepEqual(result[k].record,a.record);
  }
  assert.equal(result.stats.cancelled,20);
  // Damage the unused module, then the preferred one. Neither can be
  // misreported as an unsupported browser. Restore the actual content and
  // prove that a new verified worker can subsequently run the same recipe.
  for (const id of ["atlas-wasm","atlas-simd"]) {
    const check=await page.evaluate(async id=>{
      const element=$(id), original=element.textContent;
      const solve=()=>phoneSolver.solve(localFormula(1.625,.25),480,44);
      element.textContent=(original.startsWith("A")?"B":"A")+original.slice(1);
      const damaged=await solve();
      element.textContent=original;
      const restored=await solve();
      phoneSolver.close();
      return {damaged,restored};
    },id);
    assert.equal(check.damaged.kind,"draft");
    assert.ok(!check.damaged.record);
    assert.deepEqual(check.restored.record,a.record);
    assert.equal(check.restored.cached,false);
  }
  assert.deepEqual(requests,[url]);
  assert.deepEqual(errors,[]);
  return {identity:a.record.identity,moduleName,firstMs:a.workerMs,hitMs:b.workerMs,
    estimatePct:a.record.estimatePct,refinedPct:zero.record.estimatePct,stats:result.stats,requests};
}

(async()=>{
  const html=fs.readFileSync(process.argv[2],"utf8");
  const browser=await chromium.launch({headless:true,executablePath:process.env.CHROMIUM,
    args:["--enable-unsafe-swiftshader","--use-angle=swiftshader"]});
  try {
    for (const scalar of [false,true]) {
      const page=await browser.newPage({offline:true,viewport:{width:390,height:844}});
      console.log(JSON.stringify(await check(page,html,scalar),null,2));
      await page.close();
    }
  } finally {await browser.close();}
})().catch(err=>{console.error(err);process.exitCode=1;});
