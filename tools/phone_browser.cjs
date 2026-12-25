"use strict";
// Shared harness. A new browser process per backend, with a single in-memory
// document. No socket, service worker, repository or store supplies the worker.
const assert = require("node:assert/strict");
const fs = require("node:fs");
const path = require("node:path");
const {createHash} = require("node:crypto");
const {chromium} = require("playwright");
const sha = bytes => createHash("sha256").update(bytes).digest("hex");

// Remove actual high-precision surface capabilities. Hiding just the JS
// array constructor does not make a 16-bit framebuffer into an 8-bit one.
function forceRGBA8() {
  Object.defineProperty(WebGL2RenderingContext.prototype,"drawingBufferStorage",{value:undefined});
  const get=HTMLCanvasElement.prototype.getContext;
  HTMLCanvasElement.prototype.getContext=function(kind,options,...args) {
    if (kind==="2d") options={...options,colorType:"unorm8"};
    return get.call(this,kind,options,...args);
  };
}

const plan = ()=>require("../docs/research/d1.5/editor-draw-v4.json");
const moduleName=process.argv.includes("--scalar") ? "strip.wasm" : "strip-simd.wasm";
async function run(check, selection=plan()) {
  const [viewer, photo, out] = process.argv.slice(2);
  const html = fs.readFileSync(viewer,"utf8");
  fs.mkdirSync(out,{recursive:true});
  // The standard CPU path draws on a 2D canvas but Chromium can still
  // composite that canvas in SwiftShader. Isolate this cost separately.
  const software=process.argv.includes("--software-compositor");
  for (const backend of (software ? ["cpu"] : ["cpu","webgl"])) {
    const browser = await chromium.launch({headless:true,executablePath:process.env.CHROMIUM,
      args:software ? ["--disable-gpu"] : ["--enable-unsafe-swiftshader","--use-angle=swiftshader"]});
    try {
      const page = await browser.newPage({offline:true,acceptDownloads:true,
        serviceWorkers:"block",viewport:{width:390,height:844}});
      const errors = [], requests = [];
      page.on("pageerror",e=>errors.push(e.message));
      page.on("console",msg=>{ if (msg.type()==="error") errors.push(msg.text().slice(0,250)); });
      if (backend==="cpu") await page.addInitScript(()=>{
        const get = HTMLCanvasElement.prototype.getContext;
        HTMLCanvasElement.prototype.getContext = function(kind,...args) {
          return kind==="webgl2" ? null : get.call(this,kind,...args);
        };
      });
      if (process.argv.includes("--scalar")) await page.addInitScript(()=>{
        WebAssembly.validate=()=>false;
        Object.defineProperty(Uint8Array,"fromBase64",{value:undefined});
      });
      if (process.argv.includes("--rgba8"))
        await page.addInitScript(forceRGBA8);
      const url = "https://offline.invalid/viewer";
      await page.route("**/*",route=>{
        requests.push(route.request().url());
        if (requests.length===1 && route.request().url()===url)
          return route.fulfill({contentType:"text/html",body:html});
        return route.abort();
      });
      async function open() {
        await page.goto(url);
        assert.deepEqual(errors,[]);
        await ready(page);
        assert.equal(await page.evaluate(()=>phoneSolver.identity),selection.files["phone.json"]);
        assert.equal(await page.evaluate(()=>navigator.onLine),false);
        const display = backend==="cpu" ? "CPU" : "WebGL 2";
        assert.ok((await page.innerText("#revision")).startsWith(display));
        await page.setInputFiles("#file",photo);
        await page.waitForFunction(()=>source.name!=="Exposure test chart" &&
          current?.id===revision && current.src===source);
        assert.deepEqual(await page.evaluate(()=>phoneSolver.diagnostics()),
          {completed:0,cancelled:0,hits:0,discarded:0,active:false});
      }
      const name = key=>path.join(out,backend+"-"+key);
      const info = {backend,moduleName,chromium:browser.version(),editorSha256:sha(html),
        compositor:software ? "disable-gpu" : "swiftshader",
        sourceSha256:sha(fs.readFileSync(photo)),requests};
      await check({page,browser,backend,open,name,info,html,pairs:selection.metol_kbr_g_per_l});
      assert.deepEqual(requests,[url]);
      assert.deepEqual(errors,[]);
    } finally { await browser.close(); }
  }
}

const ready = page=>page.waitForFunction(()=>current?.id===revision);
async function pixels(page,capture) {
  await ready(page);
  const result = await page.evaluate(keep=>{
    const canvas = document.createElement("canvas");
    canvas.width=source.pw;
    canvas.height=source.ph;
    const storage=current.preview.storage, high=storage==="rgba16f";
    const ctx=canvas.getContext("2d",{colorType:high?"float16":"unorm8"});
    ctx.drawImage($("photo"),0,0);
    const frame=ctx.getImageData(0,0,source.pw,source.ph,
      {pixelFormat:high?"rgba-float16":"rgba-unorm8"}).data;
    const expected=high ? Float16Array.from(current.lut,k=>k/65535) :
      Uint8Array.from(current.lut,k=>Math.round(k/257));
    let error=0;
    const gray=new frame.constructor(source.preview.length);
    for (let i=0;i<source.preview.length;++i) {
      const v=expected[source.preview[i]];
      gray[i]=frame[i*4];
      error=Math.max(error,Math.abs(frame[i*4]-v),Math.abs(frame[i*4+1]-v),
        Math.abs(frame[i*4+2]-v),Math.abs(frame[i*4+3]-(high?1:255)));
    }
    let binary="";
    if (keep) {
      const bytes=new Uint8Array(gray.buffer);
      for(let i=0;i<bytes.length;i+=16384)
        binary+=String.fromCharCode(...bytes.subarray(i,i+16384));
    }
    return {error,revision:current.id,w:source.pw,h:source.ph,storage,raw:btoa(binary)};
  },!!capture);
  assert.equal(result.error,0);
  if (capture) fs.writeFileSync(capture,Buffer.from(result.raw,"base64"));
  delete result.raw;
  return result;
}

async function save(page,path,edit) {
  const download = page.waitForEvent("download");
  const start = performance.now();
  const snapshot = await page.evaluate(edit=>{
    const {id,amounts,s,local}=current;
    $("save").click();
    if (!exporting) throw Error("Save did not start");
    if (edit==="draft") change(selectFormula({...amounts, "sodium-sulfite":99}));
    if (edit==="local") change({met:settings.met===1.75 ? 1.875 : 1.75});
    return {revision:id,amounts,seconds:table.times[s.time],ev:s.ev,checksum:local.checksum};
  },edit);
  const file = await download;
  const handoffMs = performance.now()-start;
  await file.saveAs(path);
  const ms = performance.now()-start;
  assert.equal(file.suggestedFilename(),"tri-x-experimental-"+snapshot.revision+".png");
  const bytes = fs.readFileSync(path);
  const startText = bytes.indexOf("tEXtAtlas\0");
  assert.ok(startText>4);
  const record = JSON.parse(bytes.subarray(startText+10,startText+4+bytes.readUInt32BE(startText-4)));
  assert.equal(record.local.checksum,sha(JSON.stringify(record.local.record)));
  assert.equal(snapshot.checksum,record.local.checksum);
  for (const key of ["revision","seconds","amounts","ev"]) assert.deepEqual(snapshot[key],record[key]);
  assert.deepEqual(record.curve,record.local.record.curve);
  assert.equal(record.status,"experimental");
  assert.equal(record.local.record.identity,plan().files["phone.json"]);
  assert.equal(record.local.record.moduleName,moduleName);
  const {ingredients}=record.local.manifest;
  assert.deepEqual(JSON.parse(record.local.record.key),[record.local.record.identity,
    moduleName,record.seconds,ingredients.map(k=>record.amounts[k]??0)]);
  return {...snapshot,ms,handoffMs,bytes:bytes.length,sha256:sha(bytes)};
}

module.exports={ready,pixels,save,run,forceRGBA8};
