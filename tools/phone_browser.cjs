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

const plan = require("../docs/research/d1.5/editor-draw-v1.json");
async function run(check) {
  const [viewer, photo, out] = process.argv.slice(2);
  const html = fs.readFileSync(viewer,"utf8");
  fs.mkdirSync(out,{recursive:true});
  for (const backend of ["cpu","webgl"]) {
    const browser = await chromium.launch({headless:true,executablePath:process.env.CHROMIUM,
      args:["--enable-unsafe-swiftshader","--use-angle=swiftshader"]});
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
        assert.equal(await page.evaluate(()=>phoneSolver.identity),plan.files["phone.json"]);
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
      const info = {backend,chromium:browser.version(),editorSha256:sha(html),
        sourceSha256:sha(fs.readFileSync(photo)),requests};
      await check({page,browser,backend,open,name,info,html,pairs:plan.metol_kbr_g_per_l});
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
  assert.equal(record.local.record.identity,plan.files["phone.json"]);
  return {...snapshot,ms,bytes:bytes.length,sha256:sha(bytes)};
}

module.exports={ready,pixels,save,run,forceRGBA8};
