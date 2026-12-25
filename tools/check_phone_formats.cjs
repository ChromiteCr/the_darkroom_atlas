"use strict";
// Actual 12 MP file inputs and downloads. Analyze each decoded raster
// independently in Python. No reference values are passed to the editor.
const fs = require("node:fs"), assert = require("node:assert/strict");
const {run, ready, pixels, save} = require("./phone_browser.cjs");

async function capture({page, open, name, info}) {
  await open();
  await page.click("#tryLocal");
  await ready(page);
  const state = await page.evaluate(async () => {
    const {id, local, src, s} = current;
    if (id !== revision || id !== src.visible || id !== local.revision ||
        local.cached || s.met !== 1.625 || s.br !== .25 || s.time !== 1 || s.ev !== 0 ||
        $("save").disabled || !$("size").textContent.endsWith(src.input.bits+"-bit input"))
      throw Error("Wrong first edit or missing input precision label");
    const digest = await crypto.subtle.digest("SHA-256", src.data);
    return {key:"requested", time:480, id, checksum:local.checksum, record:local.record,
      input:src.input, crc:src.crc, coarse:!$("coarse").hidden,
      rasterSha256:Array.from(new Uint8Array(digest),x=>x.toString(16).padStart(2,"0")).join("")};
  });
  const coarse=process.argv.includes("--rgba8");
  assert.equal(state.coarse,coarse);
  const preview=await pixels(page,name("preview.raw"));
  assert.equal(preview.revision,state.id);
  assert.equal(preview.storage,coarse ? "rgba8" : "rgba16f");
  const encoded=await page.evaluate(()=>$("photo").toDataURL("image/png").split(",")[1]);
  fs.writeFileSync(name("preview.png"),Buffer.from(encoded,"base64"));
  const file=await save(page,name("export.png"),"local");
  assert.equal(file.revision,state.id);
  assert.equal(file.checksum,state.checksum);
  await ready(page);
  assert.ok(await page.evaluate(id=>current.id>id && current.s.met===1.75 &&
    current.local.revision===revision && !current.local.cached,state.id));
  fs.writeFileSync(name("format.json"),JSON.stringify({...info,state,preview,sha256:file.sha256})+"\n");
}
run(capture).catch(error=>{console.error(error);process.exitCode=1;});
