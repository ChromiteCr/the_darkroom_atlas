"use strict";
// Small high-precision exposure test. The Python driver supplies the
// exact input and checks each saved image against independent D1 columns.
const fs=require("node:fs"), assert=require("node:assert/strict");
const {setTimeout: delay}=require("node:timers/promises");
const {run,ready,pixels,save}=require("./phone_browser.cjs");

// Exhaustive diagnostic for PNG serialization of a confirmed 16F surface.
// Run last, after all real edits and downloads, on the actual display path.
async function calibration(page,backend,name) {
  const snapshot=await page.evaluate(()=>{
    const index=Uint16Array.from({length:65536},(_,i)=>i);
    const result=display({pw:256,ph:256,preview:index},index);
    const read=document.createElement("canvas");
    read.width=read.height=256;
    const ctx=read.getContext("2d",{colorType:"float16"});
    ctx.drawImage($("photo"),0,0);
    const pixels=ctx.getImageData(0,0,256,256,{pixelFormat:"rgba-float16"}).data;
    const expected=Float16Array.from(index,x=>x/65535);
    for (let i=0;i<65536;++i) {
      if(pixels[4*i]!==expected[i] || pixels[4*i+1]!==expected[i] ||
         pixels[4*i+2]!==expected[i] || pixels[4*i+3]!==1)
        throw Error("Unexpected raw canvas value at "+i);
    }
    return {result,png:$("photo").toDataURL("image/png").split(",")[1]};
  });
  assert.deepEqual(snapshot.result,{backend:backend==="cpu"?"CPU":"WebGL 2",high:true});
  fs.writeFileSync(name("serialization.png"),Buffer.from(snapshot.png,"base64"));
}

async function exercise({page,open,info,name,pairs,backend}) {
  await open();
  const captures=[];
  let nextDownload=0;
  for (const [key,time] of [["joint-00",0],["joint-00",1],["joint-00",2],
                            ["zero-0",1],["requested",1]]) {
    const [met,br]=pairs[key];
    let first;
    for (const ev of [-3,-1.3,1.7,3]) {
      await page.evaluate(({met,br,time,ev})=>{
        if (ev===-3) {
          phoneSolver.clear();
          toneCache.clear();
          // Supersede the zero-offset request before it can complete.
          change({mode:"local",met,br,time,ev:0});
        }
        const slider=$("ev");
        slider.value=ev;
        slider.dispatchEvent(new Event("input",{bubbles:true}));
        slider.dispatchEvent(new Event("change",{bubbles:true}));
        if (current || !$("save").disabled) throw Error("Stale exposure on input");
      },{met,br,time,ev});
      await ready(page);
      const state=await page.evaluate(()=>{
        const {id,s,local,lut}=current;
        if (id!==local.revision || source.visible!==id || id!==revision || $("save").disabled ||
            current.preview.storage!=="rgba16f") throw Error("Wrong exposure revision");
        let binary="";
        const bytes=new Uint8Array(lut.buffer,lut.byteOffset,lut.byteLength);
        for(let i=0;i<bytes.length;i+=16384)
          binary+=String.fromCharCode(...bytes.subarray(i,i+16384));
        return {id,met:s.met,br:s.br,time:s.time,ev:s.ev,local,lut:btoa(binary),
          png:$("photo").toDataURL("image/png").split(",")[1]};
      });
      assert.deepEqual([state.met,state.br,state.time,state.ev],[met,br,time,ev]);
      assert.equal(state.local.cached,ev!==-3);
      first ??= state.local.checksum;
      assert.equal(state.local.checksum,first);
      const path=ext=>name(captures.length+ext);
      fs.writeFileSync(path("-lut.raw"),Buffer.from(state.lut,"base64"));
      fs.writeFileSync(path("-preview.png"),Buffer.from(state.png,"base64"));
      const surface=await pixels(page,path("-preview.raw"));
      assert.equal(state.id,surface.revision);
      // In the isolated small-image test, Chromium reported only ten
      // downloads during a rapid burst. Space this correctness-only replay.
      // Every click must still produce its own file. The timed 12 MP tests
      // use the unchanged save helper directly, with no pacing or retries.
      const remaining=nextDownload-performance.now();
      if (remaining>0) await delay(remaining);
      const file=await save(page,path(".png"));
      nextDownload=performance.now()+150;
      assert.equal(file.revision,state.id);
      assert.equal(file.checksum,first);
      assert.equal(file.ev,ev);
      captures.push({key,time:file.seconds,ev,id:state.id,cached:state.local.cached,
        checksum:first,record:state.local.record,sha256:file.sha256});
    }
  }
  await calibration(page,backend,name);
  fs.writeFileSync(name("offsets.json"),JSON.stringify({...info,captures})+"\n");
}
run(exercise).catch(error=>{console.error(error);process.exitCode=1;});
