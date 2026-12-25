"use strict";
// Breakdown on the nine numerical development pairs only. This diagnostic
// does not time photo decode, use the independent editor draw or establish
// frame rate. Use bench_phone_editor.cjs for the uninstrumented replay.
const fs=require("node:fs");
const {createHash}=require("node:crypto");
const {run,pixels}=require("./phone_browser.cjs");
const {simulation_only}=require("../docs/research/d1.5/experiment-v1.json");
const manifest=fs.readFileSync(require.resolve("../src/darkroom_atlas/mobile/phone.json"));
const original=process.argv.includes("--original");
const scheduling=process.argv.includes("--scheduling");
// Compare only the exact archived first editor. Its one Wasm module
// predates moduleName. Keep the original manifest and CSP intact.
const prior=require("../docs/research/d1.5/editor-results-v1.json");
const selection={
  files:original ? require("../docs/research/d1.5/editor-draw-v1.json").files :
    {"phone.json":createHash("sha256").update(manifest).digest("hex")},
  metol_kbr_g_per_l:simulation_only.solver_development_metol_kbr
};

async function observe({pairs,moduleName,scheduling}) {
  let row;
  const elapsed=()=>performance.now()-row.start;
  const instrument=(call,label)=>(...args)=>{
    const start=elapsed();
    const value=call(...args);
    row[label]=elapsed()-start;
    if (label==="lookup") row.beforeLookup=start;
    if (label==="plot") row.afterPlot=elapsed();
    return value;
  };
  cachedLookup=instrument(cachedLookup,"lookup");
  display=instrument(display,"display");
  plot=instrument(plot,"plot");
  // An error check must not be removed to win a benchmark. On a software
  // implementation it may include a wait for earlier work in the GPU process.
  if (scheduling && typeof WebGL2RenderingContext!=="undefined") {
    const gl=WebGL2RenderingContext.prototype;
    const error=gl.getError;
    gl.getError=function(...args) {
      const start=elapsed();
      const result=error.apply(this,args);
      row.errorCheck=(row.errorCheck||0)+elapsed()-start;
      return result;
    };
  }
  const channel=new MessageChannel();
  function end() {
    return new Promise(resolve=>{
      channel.port1.onmessage=()=>resolve(elapsed());
      channel.port2.postMessage(0);
    });
  }
  const rows=[];
  try {
    for(let i=0;i<6*pairs.length;++i) {
      // First pass forces a fully new worker per edit. Later requests use
      // a running worker but never a response or a tone lookup hit.
      const cold=i<pairs.length;
      const [met,br]=pairs[i%pairs.length];
      if (cold) phoneSolver.close();
      phoneSolver.clear();
      toneCache.clear();
      row={met,br,cold,start:performance.now()};
      change({mode:"local",met,br,time:1,ev:0});
      do {
        await new Promise(requestAnimationFrame);
        if (elapsed()>15000) throw Error("Unresolved development edit");
      } while(current?.id!==revision);
      row.total=await end();
      const reply=current.local;
      if (!reply || reply.cached || reply.record.moduleName!==moduleName ||
          reply.revision!==revision || current.s.met!==met || current.s.br!==br ||
          source.visible!==revision || $("save").disabled) throw Error("Inconsistent local edit");
      row.checksum=reply.checksum;
      row.refined=reply.record.refined;
      row.worker=reply.workerMs;
      row.other=row.beforeLookup-row.worker;
      row.frame=row.total-row.afterPlot;
      delete row.beforeLookup;
      delete row.afterPlot;
      delete row.start;
      rows.push(row);
    }
  } finally {
    channel.port1.close();
    channel.port2.close();
  }
  return rows;
}

// Repeat the exact warm sequence with the same verified worker while holding
// the viewer still. This is a diagnostic counterfactual, never a frame count.
async function stationary(rows) {
  const before=current, info=phoneSolver.diagnostics(), results=[];
  for (const {met,br,refined,checksum} of rows) {
    phoneSolver.clear();
    const start=performance.now();
    const reply=await phoneSolver.solve(localFormula(met,br),480,revision);
    const total=performance.now()-start;
    if (reply.kind!=="curve" || reply.cached || reply.checksum!==checksum ||
        reply.record.refined!==refined || current!==before || revision!==before.id)
      throw Error("Inconsistent stationary comparison");
    results.push({met,br,refined,checksum,worker:reply.workerMs,total});
  }
  const after=phoneSolver.diagnostics();
  if (after.completed-info.completed!==rows.length || after.hits!==info.hits ||
      after.cancelled!==info.cancelled || after.active) throw Error("Not all calls were misses");
  return results;
}

function summary(rows,keys=["other","worker","lookup","display","plot","frame","total"]) {
  const groups={cold:rows.filter(x=>x.cold),primary:rows.filter(x=>!x.cold&&!x.refined),
    refined:rows.filter(x=>!x.cold&&x.refined)};
  for(const [name,items] of Object.entries(groups)) {
    const stats={count:items.length};
    if(items.length) for(const k of keys) {
      const sorted=items.map(x=>x[k]).sort((a,b)=>a-b);
      stats[k]=[.5,.95,1].map(q=>{
        const p=q*(items.length-1),i=Math.floor(p);
        return sorted[i]+(p-i)*(sorted[Math.ceil(p)]-sorted[i]);
      });
    }
    groups[name]=stats;
  }
  return groups;
}

async function profile({browser,page,open,info,name,pairs}) {
  if (original) {
    if (info.editorSha256!==prior.editorSha256 || info.sourceSha256!==prior.sourceSha256)
      throw Error("The original editor comparison requires its exact viewer and photo");
    delete info.moduleName;
  }
  await open();
  const session=await browser.newBrowserCDPSession();
  const {gpu}=await session.send("SystemInfo.getInfo");
  const renderer=gpu.auxAttributes.glRenderer;
  const snapshot=async()=>(await session.send("SystemInfo.getProcessInfo")).processInfo;
  // Optional Linux-only diagnostic. These count quota periods for the
  // entire cgroup. Run separately, with no competing jobs in the group.
  const read=key=>fs.readFileSync("/sys/fs/cgroup/cpu."+key,"utf8").trim();
  const clock=()=>scheduling ? {
    ms:performance.now(),limit:read("max"),
    ...Object.fromEntries(read("stat").split("\n").map(line=>{
      const [key,value]=line.split(/\s+/);
      return [key,Number(value)];
    }))
  } : null;
  function cpuMs(a,b) {
    const totals={};
    for (const {id,type,cpuTime} of b) {
      const x=a.find(p=>p.id===id && p.type===type);
      if (x) totals[type]=(totals[type]||0)+1000*(cpuTime-x.cpuTime);
    }
    return totals;
  }
  const begin=await snapshot();
  const start=clock();
  const rows=await page.evaluate(observe,{pairs,moduleName:info.moduleName,scheduling});
  const stop=clock();
  const middle=await snapshot();
  const held=clock();
  const stable=await page.evaluate(stationary,rows.filter(r=>!r.cold));
  if (scheduling) info.scheduler={start,stop,held,last:clock()};
  const end=await snapshot();
  const cpu={editor:cpuMs(begin,middle),stationary:cpuMs(middle,end)};
  const preview=await pixels(page);
  const ms=summary(rows),stationaryMs=summary(stable,["worker","total"]);
  delete stationaryMs.cold;
  console.log(info.backend,JSON.stringify({ms,stationaryMs,cpu}));
  fs.writeFileSync(name("profile.json"),JSON.stringify({
    ...info,renderer,cpu,ms,stationaryMs,preview,rows,stable
  })+"\n");
}
run(profile,selection).catch(err=>{console.error(err);process.exitCode=1;});
