"use strict";
// node tools/check_phone_editor.cjs viewer.html opaque.png output-dir
const fs = require("node:fs");
const assert = require("node:assert/strict");
const {ready,pixels,save,run} = require("./phone_browser.cjs");

async function checkDamagedTable(browser,html) {
  // JSON whitespace alone changes the actual artifact and must not be silently
  // ignored or advertised in a run as belonging to an intact package.
  const page=await browser.newPage({offline:true});
  const url="https://offline.invalid/damaged";
  const marker='<script id="table" type="application/json">';
  assert.ok(html.includes(marker));
  await page.route(url,r=>r.fulfill({contentType:"text/html",body:html.replace(marker,marker+" ")}));
  await page.goto(url);
  await page.waitForFunction(()=>$("revision").textContent==="Unavailable");
  assert.ok(await page.evaluate(()=>!current && $("editor").inert && $("save").disabled &&
    $("photo").hidden && !phoneSolver.diagnostics().active));
  assert.match(await page.innerText("#draftNote"),/table mismatch/);
  await page.close();
}

async function test({page,browser,backend,open,name,info,html,pairs}) {
  if (backend==="cpu") await checkDamagedTable(browser,html);
  // Hold an actual worker message, or change one byte-equivalent field after
  // dispatch. The application's normal receiver and all checks stay active.
  await page.addInitScript(()=>{
    const Real = Worker;
    window.Worker = function(...args) {
      const w = new Real(...args);
      w.addEventListener("message",event=>{
        if (event.data.kind!=="curve") return;
        if (window.corrupt) {
          window.corrupt=false;
          event.data.record.stats.ph+=.01;
        }
        if (window.deferReply) {
          window.deferReply=false;
          event.stopImmediatePropagation();
          window.deliver=()=>w.onmessage(event);
        }
      });
      return w;
    };
  });
  await open();
  const trace=[], exports=[];
  async function check(label,expected,cached) {
    await ready(page);
    const state = await page.evaluate(()=>{
      const {s,amounts,id,local}=current;
      if (s.mode!=="local" || !sameRecipe(amounts,formula(s)) || local.revision!==id ||
          current.curve!==local.record.curve || source.visible!==id || $("photo").hidden ||
          $("save").disabled || !$("revision").textContent.endsWith("Edit "+id) ||
          !Object.isFrozen(local.record.curve) || document.documentElement.scrollWidth>innerWidth)
        throw Error("Inconsistent displayed revision "+id);
      return {id,pair:[s.met,s.br],cached:local.cached,seconds:local.record.seconds,
        checksum:local.checksum,identity:local.record.identity,refined:local.record.refined,
        moduleName:local.record.moduleName,
        estimate:local.record.estimatePct,workerMs:local.workerMs};
    });
    assert.deepEqual(state.pair,expected);
    assert.equal(state.moduleName,info.moduleName);
    if (cached!==undefined) assert.equal(state.cached,cached);
    trace.push({label,...state});
    return state;
  }
  async function draft(label,reason) {
    await page.waitForFunction(()=>$("revision").textContent.startsWith("Draft "));
    const state = await page.evaluate(()=>{
      if (current || !$("photo").hidden || !$("chart").hidden || !$("save").disabled ||
          $("draftNote").hidden || source.visible || document.documentElement.scrollWidth>innerWidth)
        throw Error("An unsupported draft displayed a result");
      return {id:revision,reason:$("draftNote").textContent,command:$("command").textContent};
    });
    assert.match(state.reason,reason);
    trace.push({label,...state});
    return state;
  }
  async function edit(key,value,unit="g/L") {
    await page.selectOption("#species",key);
    if (value===0) return page.click("#remove");
    await page.selectOption("#units",unit);
    await page.fill("#amount",String(value));
    await page.click("#apply");
  }
  async function capture(label,edit) {
    const preview=await pixels(page,name(label+"-preview.raw"));
    assert.equal(preview.storage,process.argv.includes("--rgba8") ? "rgba8" : "rgba16f");
    assert.equal(await page.locator("#coarse").isVisible(),preview.storage==="rgba8");
    const data=await page.evaluate(()=>$("photo").toDataURL("image/png").split(",")[1]);
    fs.writeFileSync(name(label+"-preview.png"),Buffer.from(data,"base64"));
    const record=await page.evaluate(()=>current.local.record);
    const saved=await save(page,name(label+".png"),edit);
    assert.equal(preview.revision,saved.revision);
    exports.push({label,preview,record,...saved});
  }

  const novel=pairs["joint-00"], target=pairs.requested;
  await page.click("#mix summary");
  await edit("metol-sulfate",novel[0]);
  await edit("potassium-bromide",novel[1]);
  await draft("HQ still present",/new curve/);
  await edit("hydroquinone",0);
  const first=await check("cold novel",novel,false);
  assert.equal(first.seconds,480);
  assert.equal(await page.evaluate(()=>phoneSolver.diagnostics().completed),1);
  await capture("joint-00","draft");
  await draft("unrelated change while encoding",/new curve/);
  await page.click("#undo");
  assert.equal((await check("undo draft",novel,true)).checksum,first.checksum);
  await edit("potassium-bromide",0);
  await check("remove KBr",[novel[0],0],false);
  await edit("potassium-bromide",250,"mg/L");
  await check("add KBr",[novel[0],.25],false);
  await edit("metol-sulfate",1625,"mg/L");
  const requested=await check("requested",target,false);
  const tableData=await page.evaluate(()=>{
    const bytes=new Uint8Array(current.lut.buffer);
    let str="";
    for(let i=0;i<bytes.length;i+=16384)
      str+=String.fromCharCode(...bytes.subarray(i,i+16384));
    return btoa(str);
  });
  fs.writeFileSync(name("lut.raw"),Buffer.from(tableData,"base64"));
  await capture("requested","local");
  await check("edit while encoding",[1.75,.25],false);
  await page.click("#undo");
  assert.equal((await check("undo new recipe",target,true)).checksum,requested.checksum);
  await page.click("#reset");
  await ready(page);
  assert.ok(await page.evaluate(()=>current.s.mode==="grid" && sameRecipe(current.amounts,table.stock)));
  await page.click("#tryLocal");
  assert.equal((await check("example button",target,true)).checksum,requested.checksum);
  await page.selectOption("#mode","off");
  const removed=await check("exact old preset",pairs.removed,false);
  assert.ok(await page.evaluate(()=>JSON.stringify(current.curve)!==
    JSON.stringify(table.variants.off.curves[current.s.time])));
  await capture("removed",null);
  await page.selectOption("#time","0");
  assert.equal((await check("change time",pairs.removed,false)).seconds,360);
  await page.click("#undo");
  assert.equal((await check("return time",pairs.removed,true)).checksum,removed.checksum);
  await edit("metol-sulfate",0);
  assert.equal((await draft("last agent",/developing agent/)).command,"");
  await page.click("#undo");
  await edit("ascorbic-acid",.01);
  assert.match((await draft("unsupported ingredient",/new curve/)).command,/ascorbic-acid=0.01/);
  await page.click("#undo");
  await edit("potassium-bromide",.250001);
  assert.match((await draft("outside family",/new curve/)).command,/0.250001/);
  await page.click("#undo");
  await edit("metol-sulfate",1.5);
  assert.equal((await check("refined boundary",[1.5,0],false)).refined,true);
  await page.selectOption("#time","3");
  assert.match((await draft("uncertain time",/uncertainty/)).command,/metol-sulfate=1.5/);
  await page.selectOption("#mode","local");
  await check("back to eight minutes",target);

  await page.evaluate(()=>{
    window.deferReply=true;
    change({met:2.17,br:.01});
  });
  await page.waitForFunction(()=>!!window.deliver);
  assert.ok(await page.evaluate(()=>!current && $("save").disabled &&
    $("revision").textContent.startsWith("Showing ") && phoneSolver.diagnostics().active));
  await page.evaluate(()=>change({met:1.887,br:.027}));
  const latest=await check("newer reply",[1.887,.027],false);
  await page.evaluate(()=>window.deliver());
  assert.equal((await check("late reply discarded",[1.887,.027],false)).id,latest.id);
  assert.ok(await page.evaluate(()=>phoneSolver.diagnostics().discarded>=1));
  const burst=await page.evaluate(()=>{
    const before=phoneSolver.diagnostics();
    for(let i=0;i<40;++i) {
      $("br").value=(i+1)/1000;
      $("br").dispatchEvent(new Event("input"));
      if (current || !$("save").disabled) throw Error("Stale save enabled");
    }
    $("br").dispatchEvent(new Event("change"));
    return phoneSolver.diagnostics().cancelled-before.cancelled;
  });
  assert.equal(burst,39);
  await check("rapid slider",[1.887,.04],false);
  await page.click("#undo");
  assert.equal((await check("undo whole gesture",[1.887,.027],true)).checksum,latest.checksum);
  await page.evaluate(()=>{
    change({met:2.236});
    window.dispatchEvent(new Event("pagehide"));
    if (current || toneCache.size || phoneSolver.diagnostics().active) throw Error("Live after hide");
    window.dispatchEvent(new PageTransitionEvent("pageshow",{persisted:true}));
  });
  const resumed=await check("resume",[2.236,.027],false);
  for (const type of ["freeze","memorypressure"]) {
    await page.evaluate(type=>{
      if (type==="freeze") {
        document.dispatchEvent(new Event("freeze"));
        document.dispatchEvent(new Event("resume"));
      } else window.dispatchEvent(new Event(type));
    },type);
    assert.equal((await check(type,[2.236,.027],false)).checksum,resumed.checksum);
  }
  await page.evaluate(()=>{window.corrupt=true;refresh();});
  await draft("damaged cache reply",/unavailable/);
  await page.evaluate(()=>refresh());
  assert.equal((await check("clean restart",[2.236,.027],false)).checksum,resumed.checksum);

  await page.evaluate(()=>{
    phoneSolver.close();
    window.restoreWorker=window.Worker;
    window.Worker=function(){throw Error("Simulated unavailable runtime");};
    refresh();
  });
  await draft("no runtime",/unavailable/);
  await page.evaluate(()=>{
    window.Worker=window.restoreWorker;
    refresh();
  });
  assert.equal((await check("runtime returned",[2.236,.027],false)).checksum,resumed.checksum);
  await page.evaluate(()=>{
    change({br:.08});
    Object.defineProperty(document,"hidden",{value:true,configurable:true});
    document.dispatchEvent(new Event("visibilitychange"));
    if (current || phoneSolver.diagnostics().active) throw Error("Live hidden calculation");
    delete document.hidden;
    document.dispatchEvent(new Event("visibilitychange"));
  });
  await check("visible again",[2.236,.08],false);
  await page.click("#undo");
  assert.equal((await check("undo after resume",[2.236,.027],false)).checksum,resumed.checksum);
  let downloads=0;
  page.on("download",()=>++downloads);
  for (const kind of ["cancel","quota","hide"]) {
    const message=await page.evaluate(async kind=>{
      const original=window.CompressionStream;
      let count=0;
      window.CompressionStream=function(...args) {
        const stream=new original(...args);
        // Fault injection takes place after the encoder has produced output.
        const readable=stream.readable.pipeThrough(new TransformStream({
          transform(bytes,controller) {
            if (++count===1) {
              if (kind==="cancel") $("cancelExport").click();
              if (kind==="quota") throw new DOMException("Simulated full storage","QuotaExceededError");
              if (kind==="hide") window.dispatchEvent(new Event("pagehide"));
            }
            controller.enqueue(bytes);
          }
        }));
        return {readable,writable:stream.writable};
      };
      try {
        await $("save").onclick();
        if (!count || exporting || !$("cancelExport").hidden) throw Error("Unfinished export");
        return $("message").textContent;
      } finally {
        window.CompressionStream=original;
        if (kind==="hide") window.dispatchEvent(new PageTransitionEvent("pageshow",{persisted:true}));
      }
    },kind);
    assert.match(message,kind==="quota" ? /Export failed.*full storage/ : /cancelled/);
    await ready(page);
    trace.push({label:kind,message});
  }
  assert.equal(downloads,0);
  if (backend==="webgl") {
    const revision=await page.evaluate(()=>{
      $("photo").getContext("webgl2").getExtension("WEBGL_lose_context").loseContext();
      return current.id;
    });
    await page.waitForFunction(id=>current?.id>id && $("revision").textContent.startsWith("CPU"),revision);
    assert.equal((await check("GPU loss",[2.236,.027],true)).checksum,resumed.checksum);
  }
  await pixels(page);
  // Both paths now have a CPU surface. Lose it while a new edit is
  // pending and require a fresh draw before re-enabling the download.
  await page.evaluate(()=>{
    const photo=$("photo"),ctx=photo.getContext("2d");
    change({met:2.361});
    ctx.isContextLost=()=>true;
    photo.dispatchEvent(new Event("contextlost"));
    if (current || source.visible || !$("save").disabled || !photo.hidden)
      throw Error("Lost surface retained a visible revision");
  });
  await draft("CPU surface loss",/Preview surface lost/);
  await page.evaluate(()=>{
    const photo=$("photo");
    delete photo.getContext("2d").isContextLost;
    photo.dispatchEvent(new Event("contextrestored"));
  });
  await check("CPU surface restored",[2.361,.027],true);
  await pixels(page);
  await page.click("#undo");
  assert.equal((await check("undo after CPU recovery",[2.236,.027],true)).checksum,resumed.checksum);
  for (const [width,height] of [[390,844],[320,740]]) {
    await page.setViewportSize({width,height});
    await page.evaluate(async()=>{
      $("mix").open=false;
      const y=()=>$("met").getBoundingClientRect().top;
      const frame=()=>new Promise(requestAnimationFrame);
      await frame();
      const before=y();
      change({met:1.5,br:0});
      if (y()!==before) throw Error("Status moved a pending slider");
      const start=performance.now();
      while(current?.id!==revision) {
        await frame();
        if (performance.now()-start>15000) throw Error("Incomplete layout check");
      }
      if (!current.local.record.refined || y()!==before)
        throw Error("Refinement moved a slider");
    });
    await check("fixed slider "+width,[1.5,0]);
    await page.click("#undo");
    await check("restored layout "+width,[2.236,.027]);
  }
  const stats=await page.evaluate(()=>phoneSolver.diagnostics());
  fs.writeFileSync(name("test.json"),JSON.stringify({...info,trace,exports,stats},null,2)+"\n");
  console.log(backend,JSON.stringify({stats,burst,exports:exports.map(r=>[r.label,r.ms,r.sha256])}));
}
run(test).catch(err=>{console.error(err);process.exitCode=1;});
