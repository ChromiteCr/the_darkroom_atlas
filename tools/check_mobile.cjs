// Optional integration test. Run with Node, Playwright and a local Chromium installation.
// Usage: node tools/check_mobile.cjs viewer.html custom.json photo.png output-dir [uncertain.json]
const fs = require("node:fs");
const path = require("node:path");
const assert = require("node:assert/strict");
const {chromium} = require("playwright");

async function test(browser, cpu, html, custom, photo, output, uncertain) {
  const page = await browser.newPage({
    viewport: cpu ? {width:390, height:844} : {width:1300, height:820},
    acceptDownloads:true, offline:true
  });
  const errors = [];
  page.on("pageerror", e => errors.push(e.message));
  // Exercise genuine RGBA8 rendering when half-float arrays are unavailable.
  await page.addInitScript(()=>Object.defineProperty(window,"Float16Array",{value:undefined}));
  if (cpu) {
    await page.addInitScript(() => {
      const get = HTMLCanvasElement.prototype.getContext;
      HTMLCanvasElement.prototype.getContext = function(kind,...args) {
        return kind === "webgl2" ? null : get.call(this,kind,...args);
      };
    });
  }
  // A synthetic secure origin supplies Web Crypto. No network requests.
  const url = "https://offline.invalid/viewer";
  await page.route(url, route=>route.fulfill({contentType:"text/html",body:html}));
  await page.goto(url);
  const ready = () => page.waitForFunction(() => current && current.id === revision);
  await ready();
  const backend = cpu ? "CPU" : "WebGL 2";
  assert.ok((await page.locator("#revision").innerText()).includes(backend));
  // Check every displayed pixel against the common lookup, including the last row.
  async function compare() {
    await ready();
    const error = await page.evaluate(() => {
      const canvas = document.createElement("canvas");
      canvas.width = source.pw;
      canvas.height = source.ph;
      const ctx = canvas.getContext("2d");
      ctx.drawImage($("photo"),0,0);
      const pic = ctx.getImageData(0,0,source.pw,source.ph).data;
      let max = 0;
      for (let i=0; i<source.preview.length; ++i) {
        max = Math.max(max, Math.abs(pic[i*4]-Math.round(current.lut[source.preview[i]]/257)));
      }
      return max;
    });
    assert.equal(error,0);
  }
  await compare();
  await page.click("#mix summary");
  async function setAmount(id, amount, unit="g/L") {
    await page.selectOption("#species",id);
    await page.selectOption("#units",unit);
    await page.fill("#amount",String(amount));
    await page.click("#apply");
  }
  await setAmount("metol-sulfate",1625,"mg/L");
  await compare();
  assert.equal(await page.evaluate(()=>current.amounts["metol-sulfate"]),1.625);
  // Removing an agent after adjusting the other one must never select a stock preset.
  await page.selectOption("#species","hydroquinone");
  await page.click("#remove");
  async function checkDraft() {
    assert.ok(await page.locator("#photo").isHidden());
    assert.ok(await page.locator("#save").isDisabled());
    assert.equal(await page.evaluate(()=>current),null);
  }
  await compare();
  assert.deepEqual(await page.evaluate(()=>[current.s.mode,current.local.cached,
    current.amounts["metol-sulfate"],current.s.br]), ["local",false,1.625,0]);
  await page.click("#undo");
  await compare();
  await page.click("#reset");
  await setAmount("potassium-bromide",200,"mg/L");
  await compare();
  assert.equal(await page.evaluate(()=>current.s.mode),"kbr");
  await page.click("#remove");
  await compare();
  assert.equal(await page.evaluate(()=>current.s.mode),"grid");
  await setAmount("hydroquinone",0);
  await compare();
  assert.equal(await page.evaluate(()=>current.s.mode),"local");
  await setAmount("metol-sulfate",0);
  await checkDraft();
  assert.match(await page.innerText("#mixInfo"),/developing agent/);
  assert.equal(await page.innerText("#command"),"");
  await page.click("#undo");
  await setAmount("potassium-bromide",300,"mg/L");
  await checkDraft();
  assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth <= window.innerWidth));
  assert.match(await page.innerText("#command"),/--set hydroquinone=0 --set potassium-bromide=0.3/);
  // Even a matching amount map cannot relabel a different strip.
  const valid = JSON.parse(fs.readFileSync(custom,"utf8"));
  const altered = structuredClone(valid);
  altered.curves[0][2] = (altered.curves[0][1]+altered.curves[0][3])/2;
  assert.notDeepEqual(altered,valid);
  const off = await page.evaluate(()=>table.variants.off.curves);
  for (const bad of [
    {...valid,curves:off}, altered, {...valid,pH:valid.pH+0.1},
    {...valid,integrity:undefined}, {...valid,integrity:null},
    {...valid,integrity:{...valid.integrity,format:"atlas-strip-v0"}},
    {...valid,integrity:{...valid.integrity,sha256:"xyz"}},
    {...valid,solverHash:"0".repeat(64)}, {...valid,status:"verified"}
  ]) {
    await page.evaluate(()=>$("message").textContent="");
    await page.setInputFiles("#curve",{
      name:"bad.json",mimeType:"application/json",buffer:Buffer.from(JSON.stringify(bad))
    });
    await page.waitForFunction(()=>$("message").textContent.startsWith("Recipe unchanged."));
    await checkDraft();
  }
  // A valid response arriving after a refresh of the same draft is stale too.
  await page.evaluate(async data=>{
    const load = $("curve").onchange({target:{files:[{text:async()=>data,size:data.length}]}});
    refresh();
    await load;
    if (settings.mode !== "draft") throw Error("A previous draft revision was accepted");
  },JSON.stringify(valid));
  await checkDraft();
  const other = structuredClone(valid);
  other.amounts["potassium-bromide"] = 0.35;
  await page.setInputFiles("#curve",{
    name:"other.json",mimeType:"application/json",buffer:Buffer.from(JSON.stringify(other))
  });
  await page.waitForFunction(()=>$("message").textContent.includes("does not match"));
  await checkDraft();
  await page.setInputFiles("#curve",custom);
  await page.waitForFunction(()=>settings.mode==="custom");
  await compare();
  assert.equal(await page.evaluate(()=>current.amounts["potassium-bromide"]),0.3);
  const customDownload = page.waitForEvent("download");
  await page.click("#save");
  const customPng = await customDownload;
  const bytes = fs.readFileSync(await customPng.path());
  const start = bytes.indexOf("tEXtAtlas\0");
  assert.ok(start>4);
  const record = JSON.parse(bytes.subarray(start+10,start+4+bytes.readUInt32BE(start-4)));
  assert.equal(record.status,"experimental");
  assert.deepEqual(record.strip,valid);
  assert.deepEqual(record.amounts,valid.amounts);
  assert.deepEqual(record.curve,valid.curves[valid.times.indexOf(record.seconds)]);
  // Deliberately finish a previous import after a newer edit.
  await page.evaluate(async () => {
    let finish;
    const pending = new Promise(resolve=>{finish=resolve;});
    const data = JSON.stringify(settings.custom);
    const load = $("curve").onchange({target:{files:[{text:()=>pending,size:data.length}]}});
    $("remove").click();
    finish(data);
    await load;
    if (settings.mode !== "local") throw Error("A superseded import replaced the newer recipe");
  });
  await compare();
  await page.click("#undo");
  await compare();
  await page.click("#remove");
  await compare();
  assert.equal(await page.evaluate(()=>current.s.mode),"local");
  await setAmount("potassium-bromide",0.3);
  await compare();
  assert.equal(await page.evaluate(()=>current.s.mode),"custom");
  await page.click("#reset");
  await page.click("#mix summary");
  for (const key of ["off","kbr","off-m","grid"]) {
    await page.selectOption("#mode",key);
    await compare();
  }
  await page.evaluate(() => {
    for (let i=0;i<20;i++) change({met:1.5 + .05*i});
  });
  await compare();
  await page.evaluate(() => {
    if (toneCache.size > 4) throw Error("unbounded lookups");
    const {curve} = current;
    if (cachedLookup(curve,0) !== cachedLookup(curve.slice(),0)) throw Error("missed cache hit");
    if (cachedLookup(curve,1) === cachedLookup(curve,0)) throw Error("stale exposure");
    for (const stop of [-3,-2,-1,0,1,2,3]) cachedLookup(curve,stop);
    if (toneCache.size !== 4) throw Error("eviction failed");
    window.dispatchEvent(new Event("pagehide"));
    if (toneCache.size !== 0) throw Error("pagehide retained lookups");
    window.dispatchEvent(new PageTransitionEvent("pageshow",{persisted:true}));
  });
  await compare();
  await page.click("#reset");
  await compare();
  assert.equal(await page.evaluate(()=>current.amounts["metol-sulfate"]),2);
  await page.click("#undo");
  await compare();
  assert.equal(await page.evaluate(()=>current.amounts["metol-sulfate"]),2.45);

  await page.setInputFiles("#curve",custom);
  await page.waitForFunction(()=>settings.mode==="custom");
  await compare();
  // A new invalid import must keep the good response intact.
  await page.setInputFiles("#curve",{
    name:"bad.json",mimeType:"application/json",buffer:Buffer.from('{"status":"verified"}')
  });
  await page.waitForFunction(()=>$("message").textContent.startsWith("Recipe unchanged."));
  assert.equal(await page.evaluate(()=>current.s.mode),"custom");
  await page.click("#reset");
  await page.setInputFiles("#file",photo);
  await page.waitForFunction(()=>source.name!=="Exposure test chart");
  await compare();

  const grab = page.waitForEvent("download");
  const started = performance.now();
  const id = await page.evaluate(()=>{
    const old = current.id;
    $("save").click();
    change({mode:"off"});
    return old;
  });
  const result = await grab;
  assert.equal(result.suggestedFilename(),"tri-x-experimental-"+id+".png");
  const out = path.join(output, cpu ? "cpu.png" : "webgl.png");
  await result.saveAs(out);
  console.log(backend, Math.round(performance.now()-started), "ms to save", out);
  await compare();
  if (uncertain) {
    // Exercise the fallback for a recipe the worker recognizes but withholds.
    // A different, valid desktop record must not clear this local draft.
    if (!await page.evaluate(()=>$("mix").open)) await page.click("#mix summary");
    await setAmount("metol-sulfate",1.5);
    await compare();
    await page.selectOption("#time","3");
    const waitForDraft = () => page.waitForFunction(()=>
      $("revision").textContent==="Draft "+revision && $("draftNote").textContent.includes("uncertainty"));
    await waitForDraft();
    await checkDraft();
    assert.match(await page.innerText("#command"),/--set hydroquinone=0 --set metol-sulfate=1.5 /);
    await page.setInputFiles("#curve",custom);
    await page.waitForFunction(()=>$("message").textContent.includes("does not match"));
    await checkDraft();
    const direct=JSON.parse(fs.readFileSync(uncertain,"utf8"));
    await page.setInputFiles("#curve",uncertain);
    await page.waitForFunction(()=>settings.mode==="custom");
    await compare();
    const shown = await page.evaluate(()=>[current.amounts,current.curve,
      table.times[current.s.time],current.s.custom.integrity,current.local]);
    assert.deepEqual(shown,[direct.amounts,direct.curves[3],720,direct.integrity,null]);
    await page.click("#undo");
    await waitForDraft();
    await checkDraft();
    await page.selectOption("#time","1");
    await compare();
    assert.ok(await page.evaluate(()=>current.s.mode==="local" && current.local.record.refined &&
      current.s.met===1.5 && current.s.br===0 && current.local.record.seconds===480));
    console.log(backend,"matched a withheld 720 s edit exactly and returned to 480 s locally");
  }
  assert.deepEqual(errors,[]);
  await page.close();
}

(async () => {
  const [viewer,custom,photo,output,uncertain] = process.argv.slice(2);
  const html = fs.readFileSync(viewer,"utf8");
  fs.mkdirSync(output,{recursive:true});
  const browser = await chromium.launch({
    headless:true,executablePath:process.env.CHROMIUM,
    args:["--enable-unsafe-swiftshader","--use-angle=swiftshader"]
  });
  try {
    for (const cpu of [false,true]) await test(browser,cpu,html,custom,photo,output,uncertain);
    assert.ok(fs.readFileSync(path.join(output,"cpu.png")).equals(fs.readFileSync(path.join(output,"webgl.png"))));
  } finally {
    await browser.close();
  }
})().catch(e => {console.error(e);process.exitCode = 1;});
