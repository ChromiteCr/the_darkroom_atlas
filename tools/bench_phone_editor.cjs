"use strict";
// Offline headless desktop exercise. A frame opportunity is only a proxy for
// presentation. It says nothing about phone display timing or thermal limits.
const fs = require("node:fs");
const assert = require("node:assert/strict");
const {run,save,ready,pixels} = require("./phone_browser.cjs");

// PSS accounts for shared pages proportionally. Sample only the dedicated test
// browser and its children. SwiftShader has no separate physical GPU counter.
async function profile(browser) {
  const cdp = await browser.newBrowserCDPSession();
  let sampling=false, missing=0, samples=0, peak=0, gpu=0, renderer=0, step="load";
  const stages={};
  async function sample() {
    if (sampling) return;
    const phase=step;
    sampling=true;
    try {
      const {processInfo}=await cdp.send("SystemInfo.getProcessInfo");
      const values=await Promise.all(processInfo.map(async p=>{
        const text=await fs.promises.readFile("/proc/"+p.id+"/smaps_rollup","utf8");
        return [p.type,Number(text.match(/^Pss:\s+(\d+) kB/m)[1])*1024];
      }));
      const sum=type=>values.reduce((s,[k,v])=>s+(!type || k===type ? v : 0),0);
      const total=sum();
      peak=Math.max(peak,total);
      stages[phase]=Math.max(stages[phase]||0,total);
      gpu=Math.max(gpu,sum("GPU"));
      renderer=Math.max(renderer,sum("renderer"));
      ++samples;
    } catch { ++missing; }
    finally { sampling=false; }
  }
  await sample();
  const timer=setInterval(sample,100);
  return {
    stage(label) { step=label; },
    async stop() {
      clearInterval(timer);
      while (sampling) await new Promise(resolve=>setImmediate(resolve));
      await sample();
      return {intervalMs:100,peak,renderer,gpu,samples,missing,stages};
    }
  };
}

async function replay(pairs) {
  // Compare all input codes actually present in this preview to decide if the
  // displayed 8-bit image changed. Do not count refreshes of the same pixels.
  const seen=new Uint8Array(65536);
  for (const x of source.preview) seen[x]=1;
  const codes=Uint16Array.from(seen.keys()).filter(i=>seen[i]);
  function frame() {
    return Uint8Array.from(codes,i=>Math.round(current.lut[i]/257));
  }
  const channel=new MessageChannel();
  function afterRender() {
    return new Promise(resolve=>{
      channel.port1.onmessage=()=>resolve(performance.now());
      channel.port2.postMessage(0);
    });
  }
  const raf=()=>new Promise(requestAnimationFrame);
  async function end(id) {
    const start=performance.now();
    for (;;) {
      await raf();
      if (id!==revision || performance.now()-start>18000) throw Error("Unresolved revision "+id);
      if (current?.id===id || $("revision").textContent==="Draft "+id) return afterRender();
    }
  }
  const unique=Object.entries(pairs), records=[], batches={};
  const update=([met,br],time=1)=>change({...selectFormula(localFormula(met,br)),time});
  const clear=()=>{ phoneSolver.clear(); toneCache.clear(); };
  const checksums=new Map();
  async function batch(label,items,cached,action,record=false) {
    const rows=[];
    let previous=frame();
    const started=performance.now();
    for(const [key,pair] of items) {
      const t=performance.now();
      action(pair);
      const stamp=await end(revision);
      if (!current?.local || current.id!==source.visible || current.s.met!==pair[0] ||
          current.s.br!==pair[1] || $("save").disabled) throw Error(label+" unresolved "+key);
      const {local}=current;
      if (local.cached!==cached) throw Error(label+" wrong cache path "+key);
      if (checksums.has(key) && checksums.get(key)!==local.checksum)
        throw Error("A fresh result disagrees with a previous result");
      checksums.set(key,local.checksum);
      const actual=frame(), distinct=actual.some((v,i)=>v!==previous[i]);
      previous=actual;
      rows.push({key,id:current.id,ms:stamp-t,workerMs:local.workerMs,distinct,
        cached:local.cached,refined:local.record.refined});
      if (record) records.push({key,time:480,id:current.id,record:local.record,checksum:local.checksum});
    }
    const elapsed=performance.now()-started;
    batches[label]={rows,elapsed,fps:1000*rows.filter(r=>r.distinct).length/elapsed};
  }
  // First request includes cold worker construction. All 98 pairs differ.
  await batch("uncached",unique,false,pair=>update(pair),true);
  const four=unique.slice(-4);
  await batch("cache",Array.from({length:96},(_,i)=>four[i%4]),true,pair=>update(pair));
  // Time actual add and remove actions with empty response and tone caches.
  // The setup edits and cache flushes are outside each request's timing.
  $("mix").open=true;
  $("species").value="potassium-bromide";
  $("units").value="g/L";
  for (const label of ["add","remove"]) {
    const rows=[];
    for (const item of unique.filter(([k])=>k.startsWith(label==="add"?"joint-":"zero-")).slice(0,12)) {
      const [, [met,br]]=item;
      update([met,br===0?.25:0]);
      await end(revision);
      clear();
      if (br) {
        $("amount").value=br;
        $("amount").dispatchEvent(new Event("input"));
      }
      await batch("one",[item],false,()=>(br ? $("apply") : $("remove")).click());
      rows.push(...batches.one.rows);
    }
    batches[label]={rows};
    delete batches.one;
  }
  $("mix").open=false;
  // Force a completely new worker on each request, separate from warm misses.
  const cold=[];
  for (const item of unique.slice(0,10)) {
    phoneSolver.close();
    toneCache.clear();
    await batch("one",[item],false,pair=>update(pair));
    cold.push(...batches.one.rows);
  }
  batches.cold={rows:cold};
  delete batches.one;

  // A paced drag at 30 edits per second, in addition to the serial batches.
  // Count only current, different 8-bit images with a frame opportunity.
  clear();
  const before=phoneSolver.diagnostics(), start=performance.now(), cadence=1000/30;
  let i=0, last=current.id, previous=frame();
  const starts={}, frames=[];
  while (i<90 || current?.id!==revision) {
    await raf();
    if (performance.now()-start>18000) throw Error("Drag did not settle");
    if (current?.id===revision && current.id!==last) {
      const stamp=await afterRender();
      last=current.id;
      const actual=frame();
      frames.push({id:last,ms:stamp-starts[last],distinct:actual.some((v,j)=>v!==previous[j])});
      previous=actual;
    }
    if (i<90 && performance.now()-start>=i*cadence) {
      const t=performance.now();
      update(unique[i++][1]);
      starts[revision]=t;
    }
  }
  if (last!==current.id) throw Error("Missing final frame");
  const elapsed=performance.now()-start;
  const drag={starts,frames,elapsed,fps:1000*frames.filter(r=>r.distinct).length/elapsed,
    cancelled:phoneSolver.diagnostics().cancelled-before.cancelled};
  // Remaining 294 comparisons are correctness checks, outside all timings.
  clear();
  for (const time of [0,2,3]) {
    for(const [key,pair] of unique) {
      update(pair,time);
      await end(revision);
      if (current) {
        if (!current.local || current.local.cached || current.id!==source.visible)
          throw Error("Unexpected local path");
        records.push({key,time:table.times[time],id:revision,
          record:current.local.record,checksum:current.local.checksum});
      } else {
        if (!$("save").disabled || !$("photo").hidden || !$("chart").hidden ||
            !$("draftNote").textContent.includes("uncertainty")) throw Error("Unscreened draft");
        records.push({key,time:table.times[time],id:revision,draft:$("draftNote").textContent});
      }
    }
  }
  channel.port1.close();
  channel.port2.close();
  return {records,batches,drag,previewCodes:codes.length};
}

async function bench({page,browser,backend,open,name,info,pairs}) {
  const memory=await profile(browser);
  try {
    await open();
    const dimensions=await page.evaluate(()=>[source.w,source.h,source.pw,source.ph]);
    assert.deepEqual(dimensions,[4000,3000,1100,825]);
    const savesOnly=process.argv.includes("--saves-only");
    memory.stage("editing");
    const result=savesOnly ? {} : await page.evaluate(replay,pairs);
    if (!savesOnly) {
      assert.equal(result.records.length,4*Object.keys(pairs).length);
      console.log(backend,"handled",result.records.length,"cases,",result.records.filter(x=>x.draft).length,
        "drafts, serial fps",result.batches.uncached.fps,"cached",result.batches.cache.fps,
        "paced fps",result.drag.fps);
    }
    const saves=[];
    memory.stage("save");
    for (const edit of [null,"local"]) {
      for(let i=0;i<10;++i) {
        await page.evaluate(()=>change({mode:"local",time:1,met:1.625,br:.25,ev:0}));
        await ready(page);
        // Keep the displayed revision, but require a fresh concurrent solve
        // for every edit. A previous iteration must not turn this into a hit.
        if (edit) await page.evaluate(()=>{phoneSolver.clear();toneCache.clear();});
        const saved=await save(page,name(edit?"editing.png":"save.png"),edit);
        saves.push({...saved,editing:!!edit});
        await ready(page);
        if (edit) assert.ok(await page.evaluate(()=>current.s.met===1.75 && !current.local.cached));
      }
    }
    memory.stage("readback");
    await pixels(page);
    const pss=await memory.stop();
    const diagnostics=await page.evaluate(()=>phoneSolver.diagnostics());
    console.log(backend,"pss",JSON.stringify(pss),"saves",saves.map(r=>Math.round(r.ms)));
    fs.writeFileSync(name("bench.json"),JSON.stringify({...info,dimensions,...result,saves,pss,diagnostics})+"\n");
  } catch (err) { await memory.stop(); throw err; }
}
run(bench).catch(err=>{console.error(err);process.exitCode=1;});
