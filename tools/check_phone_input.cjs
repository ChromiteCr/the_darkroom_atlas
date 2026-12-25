"use strict";
// Capture the original input at native precision and the displayed revision.
// The Python replay checks the source CRC and every saved and preview pixel.
const fs=require("node:fs"), assert=require("node:assert/strict");
const {run,ready,save,pixels}=require("./phone_browser.cjs");

// A browser can expose a float 2D surface even when its WebGL drawing
// buffer is restricted to RGBA8. It must prefer the higher precision path.
async function checkMixedCapabilities(browser,html) {
  const page=await browser.newPage({offline:true,serviceWorkers:"block"});
  try {
    const url="https://offline.invalid/surfaces",requests=[],errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    await page.addInitScript(()=>{
      Object.defineProperty(WebGL2RenderingContext.prototype,"drawingBufferStorage",{value:undefined});
    });
    await page.route("**/*",route=>{
      requests.push(route.request().url());
      return requests.length===1 && requests[0]===url ?
        route.fulfill({contentType:"text/html",body:html}) : route.abort();
    });
    await page.goto(url);
    await ready(page);
    assert.ok((await page.innerText("#revision")).startsWith("CPU · 16F"));
    assert.equal((await pixels(page)).storage,"rgba16f");
    assert.deepEqual(errors,[]);
    assert.deepEqual(requests,[url]);
  } finally { await page.close(); }
}

async function exercise({page,backend,open,name,info,browser,html}) {
  if (backend==="webgl") await checkMixedCapabilities(browser,html);
  // WebGL half storage need not imply Float16Array in JavaScript.
  await page.addInitScript(()=>{
    window.addEventListener("change",e=>{
      if(e.target.id==="file") window.original=e.target.files[0];
    },{capture:true,once:true});
    window.halfConstructor=window.Float16Array;
    Object.defineProperty(window,"Float16Array",{value:undefined,configurable:true});
  });
  await open();
  if (process.argv.includes("--stock")) {
    const pending=page.waitForEvent("download");
    const revision=await page.evaluate(()=>{
      if (current.s.mode!=="grid" || current.s.ev!==0) throw Error("Wrong initial state");
      $("save").click();
      return current.id;
    });
    const file=await pending;
    assert.equal(file.suggestedFilename(),"tri-x-experimental-"+revision+".png");
    await file.saveAs(name("stock.png"));
  }
  await page.click("#tryLocal");
  await ready(page);
  const capture=await page.evaluate(()=>{
    if (current.local.cached || current.s.time!==1 || current.s.met!==1.625 ||
        current.s.br!==.25 || current.preview.storage!=="rgba16f" || !$("coarse").hidden)
      throw Error("Missing uncached high precision solve");
    const half=window.halfConstructor;
    const expected=new Uint16Array(half.from({length:65536},(_,i)=>i/65535).buffer);
    if (!halfCodes.every((x,i)=>x===expected[i])) throw Error("Incorrect half conversion");
    Object.defineProperty(window,"Float16Array",{value:half});
    return {w:source.w,h:source.h,input:source.input,crc:source.crc,revision:current.id,
      distinct:new Set(source.data).size};
  });
  assert.equal(capture.input.decoder,"png-srgb");
  assert.equal(capture.input.bits,16);
  // Isolate input quantization. Decode the very same file through the
  // former browser 8-bit canvas path, keeping the current 16-bit lookup.
  const browser8=await page.evaluate(async()=>{
    const bitmap=await createImageBitmap(window.original);
    const {w,h,data}=source;
    const canvas=document.createElement("canvas");
    canvas.width=w;canvas.height=Math.min(h,128);
    const ctx=canvas.getContext("2d",{willReadFrequently:true});
    let inputChanges=0,outputChanges=0,peakY=0,peakPct=0;
    const seen=new Uint8Array(65536);
    const linear=Float64Array.from({length:65536},(_,i)=>{
      const t=i/65535;
      return t<=.04045 ? t/12.92 : ((t+.055)/1.055)**2.4;
    });
    try {
      for(let y=0;y<h;y+=128) {
        const n=Math.min(128,h-y);
        ctx.clearRect(0,0,w,n);
        ctx.drawImage(bitmap,0,y,w,n,0,0,w,n);
        const a=ctx.getImageData(0,0,w,n).data;
        for(let i=0;i<n*w;++i) {
          if(a[4*i+3]!==255) throw Error("Expected opaque control");
          const v=.2126*srgb[a[4*i]]+.7152*srgb[a[4*i+1]]+.0722*srgb[a[4*i+2]];
          const code=Math.round(65535*v), full=data[y*w+i];
          seen[code]=1;
          inputChanges+=code!==full;
          peakY=Math.max(peakY,Math.abs(code-full));
          const low=current.lut[code], high=current.lut[full];
          outputChanges+=low!==high;
          peakPct=Math.max(peakPct,100*Math.abs(linear[low]/linear[high]-1));
        }
      }
    } finally { bitmap.close(); }
    return {distinct:seen.reduce((sum,x)=>sum+x,0),inputChanges,outputChanges,peakY,peakPct};
  });
  const preview=await pixels(page,name("preview.raw"));
  const data=await page.evaluate(()=>$("photo").toDataURL("image/png").split(",")[1]);
  fs.writeFileSync(name("preview.png"),Buffer.from(data,"base64"));
  const saved=await save(page,name("capture.png"),"local");
  await ready(page);
  assert.equal(capture.revision,preview.revision);
  assert.equal(capture.revision,saved.revision);
  assert.ok(await page.evaluate(()=>current.s.met===1.75 && !current.local.cached));
  if (backend==="webgl") {
    // Simulate an upload that fails while GL remains live. The browser
    // would otherwise show the old image with a new revision and export.
    const next=await page.evaluate(()=>{
      const canvas=$("photo"), gl=canvas.getContext("webgl2");
      window.staleCanvas=canvas;
      let pending=false;
      const check=gl.getError.bind(gl);
      gl.texSubImage2D=()=>{ pending=true; };
      gl.getError=()=>pending ? gl.OUT_OF_MEMORY : check();
      change({met:2.412,br:.061});
      return revision;
    });
    await ready(page);
    assert.ok(await page.evaluate(id=>!window.staleCanvas.isConnected &&
      current.id===id && current.local.revision===id && source.visible===id &&
      !current.local.cached && !$("save").disabled && current.s.met===2.412 &&
      $("revision").textContent.startsWith("CPU · 16F"),next));
    assert.equal((await pixels(page)).revision,next);
  }
  // Malformed input must not replace either the current photo or its result.
  await page.evaluate(async()=>{
    const prior=source, shown=current;
    const invalid=new File([Uint8Array.of(137,80,78,71,13,10,26,10,0)],"bad.png");
    await $("file").onchange({target:{files:[invalid]}});
    if (prior!==source || shown!==current || !$("message").textContent.startsWith("Photo unchanged."))
      throw Error("Damaged PNG replaced a valid source");
  });
  // Cancel a real decode synchronously. Neither a hidden page nor a
  // superseded file choice may replace a valid result later.
  await page.evaluate(async()=>{
    const preserved=source;
    const image=document.createElement("canvas");
    image.width=image.height=4;
    const ctx=image.getContext("2d",{alpha:false});
    ctx.fillStyle="white";ctx.fillRect(0,0,4,4);
    const fixture=type=>new Promise(resolve=>image.toBlob(resolve,type));
    const next=async(blob,name)=>$("file").onchange({target:{files:[new File([blob],name)]}});
    const png=await fixture("image/png");
    const jpeg=await fixture("image/jpeg"),webp=await fixture("image/webp");
    if (jpeg.type!=="image/jpeg" || webp.type!=="image/webp")
      throw Error("Missing 8-bit test encoder");
    const fail=new File([Uint8Array.of(137,80,78,71,13,10,26,10,0)],"truncated.png");
    const first=next(png,"ignored.png");
    await Promise.all([first,next(fail,"bad.png")]);
    if(source!==preserved || decoding) throw Error("Obsolete image replaced source");
    const loading=next(png,"interrupted.png");
    window.dispatchEvent(new Event("memorypressure"));
    await loading;
    if(source!==preserved || decoding) throw Error("Interrupted image replaced source");
    // Exercise a no-worker environment for the PNG decoder independently.
    const Real=window.Worker;
    let raster;
    try {
      window.Worker=undefined;
      raster=await decodePng(png,new AbortController().signal);
    } finally { window.Worker=Real; }
    if (!raster || !raster.data.every(v=>v===65535)) throw Error("Unavailable decoder fallback");
    for(const [blob,name] of [[jpeg,"photo.jpg"],[webp,"photo.webp"]]) {
      await next(blob,name);
      if(source.name!==name || source.input.decoder!=="browser-rgba8" ||
         source.input.bits!==8 || !source.data.every(v=>v===65535))
        throw Error("Browser-decoded precision mislabeled for "+name);
    }
  });
  await ready(page);
  fs.writeFileSync(name("precision.json"),JSON.stringify({...info,capture,browser8,preview,saved},null,2)+"\n");
  console.log(backend,JSON.stringify({capture,browser8}));
}
run(exercise).catch(err=>{console.error(err);process.exitCode=1;});
