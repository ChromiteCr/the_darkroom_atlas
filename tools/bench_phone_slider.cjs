"use strict";
// Supplement the 98 fresh recipe edits. Exercise the actual input handlers
// on both axes. A timer, independent of display refresh, sends every input.
const fs=require("node:fs");
const assert=require("node:assert/strict");
const {createHash}=require("node:crypto");
const {run,pixels}=require("./phone_browser.cjs");

async function sweep({axis,hz,smoke}) {
  const met=axis==="met", element=$(axis), interval=hz ? 1000/hz : 0;
  const ticks=smoke ? (met ? [300,301,325,326,499,500] : [0,1,2,125,249,250]) :
    Array.from({length:met ? 201 : 251},(_,i)=>met ? i+300 : i);
  const initial=met ? {met:2.5,br:0} : {met:1.625,br:.25};
  const raf=()=>new Promise(requestAnimationFrame);
  const channel=new MessageChannel();
  function afterRender() {
    return new Promise(resolve=>{
      channel.port1.onmessage=()=>resolve(performance.now());
      channel.port2.postMessage(0);
    });
  }
  change({mode:"local",time:1,ev:0,...initial});
  const setup=performance.now();
  while(current?.id!==revision) {
    if (performance.now()-setup>10000) throw Error("Setup unresolved");
    await raf();
  }
  phoneSolver.clear();
  toneCache.clear();
  const seen=new Uint8Array(65536);
  for(const code of source.preview) seen[code]=1;
  const codes=Uint16Array.from(seen.keys()).filter(i=>seen[i]);
  const native=Float16Array.from({length:65536},(_,i)=>i/65535);
  function compare(a,b) {
    let stored=false, coarse=false;
    for (let i=0; i<codes.length && !(stored && coarse); ++i) {
      const x=a[codes[i]],y=b[codes[i]];
      stored ||= native[x]!==native[y];
      coarse ||= Math.round(x/257)!==Math.round(y/257);
    }
    return {stored,coarse};
  }
  const rows=[],records=[],first=revision+1,before=phoneSolver.diagnostics();
  let timer,failure,previous=current.lut,last=revision;
  // Record solved revisions even if another edit supersedes one before
  // the next animation frame. Never count those as presented frames.
  function capture() {
    if (!current || current.id<first || failure) return;
    const row=rows[current.id-first], r=current.local;
    if (!row || row.id!==current.id || current.id!==revision || current.id!==source.visible ||
        current.s.met!==row.met || current.s.br!==row.br || !r || r.revision!==row.id ||
        r.cached || r.record.seconds!==480 || current.preview.storage!=="rgba16f" ||
        $("photo").hidden || $("save").disabled) {
      failure=Error("Incorrect slider result at "+revision);
      return;
    }
    if (row.checksum) return;
    row.readyMs=performance.now()-row.start;
    row.workerMs=r.workerMs;
    row.checksum=r.checksum;
    if (!hz) records.push({key:row.key,time:480,record:r.record,checksum:r.checksum});
  }
  const listener=new MutationObserver(capture);
  listener.observe($("revision"),{childList:true,subtree:true,characterData:true});
  const start=performance.now();
  function submit() {
    try {
      const tick=ticks[rows.length], value=tick/(met ? 200 : 1000);
      const key=met ? "met-"+tick : tick ? "br-"+tick : "met-325";
      const row={key,id:first+rows.length,met:met ? value : 1.625,br:met ? 0 : value};
      rows.push(row);
      element.value=value;
      row.start=performance.now();
      element.dispatchEvent(new Event("input",{bubbles:true}));
      if (revision!==row.id || settings.met!==row.met || settings.br!==row.br ||
          current || !$("save").disabled) throw Error("Slider did not dispatch "+key);
      if (hz && rows.length<ticks.length)
        timer=setTimeout(submit,Math.max(0,start+rows.length*interval-performance.now()));
    } catch(error) { failure=error; }
  }
  try {
    submit();
    while (rows.length<ticks.length || last!==revision) {
      await raf();
      if (failure) throw failure;
      if (performance.now()-start>60000 || $("revision").textContent.startsWith("Draft"))
        throw Error("Unresolved slider edit "+revision);
      if (!current || current.id!==revision || revision===last) continue;
      capture();
      if (failure) throw failure;
      const visible=current, row=rows[visible.id-first];
      const callback=performance.now();
      const stamp=await afterRender();
      // A draw replaced even before the end-of-frame task is conservatively
      // classified as superseded. Timing includes the end-of-frame task.
      if (source.visible!==visible.id) continue;
      last=visible.id;
      row.rafMs=callback-row.start;
      row.frameMs=stamp-row.start;
      Object.assign(row,compare(visible.lut,previous));
      previous=visible.lut;
      if (!hz && rows.length<ticks.length) submit();
    }
    if (failure) throw failure;
    const elapsed=performance.now()-start, after=phoneSolver.diagnostics();
    const completed=rows.filter(r=>r.checksum).length, cancelled=after.cancelled-before.cancelled;
    if (completed+cancelled!==ticks.length || completed!==after.completed-before.completed ||
        after.hits!==before.hits || after.active || !rows.at(-1).frameMs ||
        (!hz && rows.some(r=>!r.frameMs))) throw Error("Unaccounted slider edit");
    element.dispatchEvent(new Event("change",{bubbles:true}));
    return {axis,hz,elapsed,rows,records,cancelled,discarded:after.discarded-before.discarded};
  } finally {
    clearTimeout(timer);
    listener.disconnect();
    channel.port1.close();
    channel.port2.close();
  }
}

async function bench({page,open,name,info}) {
  await open();
  const groups=[], receipts=new Map(), smoke=process.argv.includes("--smoke");
  for (const axis of ["met","br"]) {
    for(const hz of [0,30,40,60]) {
      const group=await page.evaluate(sweep,{axis,hz,smoke});
      // Untimed cryptographic checks. Require every accepted timed reply
      // to match the full clean record, including the two intersecting runs.
      for (const entry of group.records) {
        const {record,key,checksum}=entry;
        assert.equal(record.moduleName,info.moduleName);
        assert.equal(createHash("sha256").update(JSON.stringify(record)).digest("hex"),checksum);
        if (receipts.has(key)) assert.deepEqual(receipts.get(key),entry);
        else receipts.set(key,entry);
      }
      delete group.records;
      for(const row of group.rows)
        if(row.checksum) assert.equal(row.checksum,receipts.get(row.key).checksum);
      group.preview=await pixels(page);
      assert.equal(group.preview.revision,group.rows.at(-1).id);
      const frames=group.rows.filter(r=>r.frameMs).length;
      const changed=group.rows.filter(r=>r.stored&&r.coarse).length;
      console.log(info.backend,axis,hz||"serial",group.rows.length,"submitted,",frames,
        "frames,",group.cancelled,"cancelled, distinct fps",1000*changed/group.elapsed);
      groups.push(group);
    }
  }
  assert.equal(receipts.size,smoke ? 11 : 451);
  fs.writeFileSync(name("slider.json"),JSON.stringify({...info,groups,records:[...receipts.values()]})+"\n");
}
run(bench).catch(err=>{console.error(err);process.exitCode=1;});
