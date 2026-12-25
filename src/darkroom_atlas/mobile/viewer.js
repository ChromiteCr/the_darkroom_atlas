"use strict";
const $ = id => document.getElementById(id);
const table = JSON.parse($("table").textContent);
const digest = "ATLAS_DIGEST";
const scan = ATLAS_SCAN;
const ingredients = ATLAS_INGREDIENTS;
const maxConcentration = ATLAS_MAX_CONCENTRATION;
const stock = {met: 2, hq: 5, br: 0, time: 1, ev: 0, mode: "grid", custom: null};
const historyStack = [];
let settings = stock, current, revision = 0, queued = 0, loading = 0, importing = 0;
let source, exporting = null, suspended = false;

/* ATLAS_TONE */
/* ATLAS_LOCAL */

// The same 16-bit sRGB lookup drives both paths. Where supported, keep
// the preview canvas in RGBA16F. Half-code conversion happens once, before
// upload, so the fragment shader cannot truncate instead of rounding.
const halfCodes = typeof Float16Array === "function" ?
  new Uint16Array(Float16Array.from({length:65536},(_,i)=>i/65535).buffer) : null;
function makeDisplay() {
  let canvas = $("photo");
  const gl = canvas.getContext("webgl2", {alpha:true,depth:false,antialias:false,preserveDrawingBuffer:true});
  if (gl) {
    try {
      const program = gl.createProgram();
      function shader(type, text) {
        const sh = gl.createShader(type);
        gl.shaderSource(sh, "#version 300 es\n" + text);
        gl.compileShader(sh);
        if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw Error(gl.getShaderInfoLog(sh));
        gl.attachShader(program, sh);
        gl.deleteShader(sh);
      }
      shader(gl.VERTEX_SHADER, "void main(){gl_Position=vec4(gl_VertexID==1?3.:-1.,gl_VertexID==2?3.:-1.,0.,1.);}");
      shader(gl.FRAGMENT_SHADER, [
        "precision highp float; precision highp int;",
        "uniform highp usampler2D inputY, lut; uniform bool fp; out vec4 pixel;",
        "void main(){ivec2 p=ivec2(gl_FragCoord.xy); p.y=textureSize(inputY,0).y-1-p.y;",
        "int v=int(texelFetch(inputY,p,0).r);",
        "uint q=texelFetch(lut,ivec2(v%256,v/256),0).r;",
        "float y=fp?unpackHalf2x16(q).x:float(q)/65535.;",
        "pixel=vec4(y,y,y,1.);}"
      ].join("\n"));
      gl.linkProgram(program);
      if (!gl.getProgramParameter(program, gl.LINK_STATUS)) throw Error(gl.getProgramInfoLog(program));
      gl.useProgram(program);
      gl.disable(gl.DITHER);
      gl.pixelStorei(gl.UNPACK_ALIGNMENT, 1);
      for (const [index, name] of ["inputY","lut"].entries()) {
        gl.activeTexture(gl.TEXTURE0 + index);
        gl.bindTexture(gl.TEXTURE_2D, gl.createTexture());
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
        gl.uniform1i(gl.getUniformLocation(program, name), index);
      }
      const fp = gl.getUniformLocation(program,"fp");
      const floating = halfCodes && gl.drawingBufferStorage &&
        (gl.getExtension("EXT_color_buffer_half_float") || gl.getExtension("EXT_color_buffer_float"));
      const upload = floating ? new Uint16Array(65536) : null;
      let last = null, high = false;
      canvas.addEventListener("webglcontextlost", event => {
        event.preventDefault();
        if (!canvas.isConnected) return;
        canvas.replaceWith(canvas.cloneNode());
        display = cpuDisplay($("photo"));
        refresh();
      });
      return (src, lut) => {
        if (src !== last) {
          canvas.width = src.pw;
          canvas.height = src.ph;
          if (floating) {
            try {
              gl.drawingBufferStorage(gl.RGBA16F,src.pw,src.ph);
              high = !gl.getError() && gl.getParameter(gl.RED_BITS) === 16;
            } catch { high = false; }
          }
          gl.uniform1i(fp,high);
          gl.viewport(0, 0, src.pw, src.ph);
          gl.activeTexture(gl.TEXTURE0);
          gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, src.pw, src.ph, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, src.preview);
          last = src;
        }
        if (high) for (let i=0; i<lut.length; ++i) upload[i] = halfCodes[lut[i]];
        gl.activeTexture(gl.TEXTURE1);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, 256, 256, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, high ? upload : lut);
        gl.drawArrays(gl.TRIANGLES, 0, 3);
        if (gl.isContextLost()) throw Error("Graphics context lost.");
        return {backend:"WebGL 2",high};
      };
    } catch (err) {
      console.warn(err);
      canvas.replaceWith(canvas.cloneNode());
      canvas = $("photo");
    }
  }
  return cpuDisplay(canvas);
}

function cpuDisplay(canvas) {
  let ctx;
  if (halfCodes) {
    try { ctx = canvas.getContext("2d",{alpha:false,colorType:"float16"}); }
    catch { /* Older 2D implementations can reject the storage option. */ }
  }
  ctx ||= canvas.getContext("2d",{alpha:false});
  const floating = halfCodes && ctx.getContextAttributes?.().colorType === "float16";
  let frame, rgba, high;
  return (src, lut) => {
    if (!frame || frame.width !== src.pw || frame.height !== src.ph) {
      canvas.width = src.pw;
      canvas.height = src.ph;
      frame = null;
      if (floating) {
        try { frame = ctx.createImageData(src.pw,src.ph,{pixelFormat:"rgba-float16"}); }
        catch { /* Keep a labeled 8-bit preview on older implementations. */ }
      }
      frame ||= ctx.createImageData(src.pw,src.ph);
      high = frame.pixelFormat === "rgba-float16";
      rgba = high ? new Uint16Array(frame.data.buffer) : frame.data;
      for (let i=3; i<rgba.length; i+=4) rgba[i] = high ? halfCodes[65535] : 255;
    }
    for (let i=0; i<src.preview.length; ++i) {
      const code = lut[src.preview[i]];
      const v = high ? halfCodes[code] : Math.round(code/257);
      rgba[4*i] = rgba[4*i+1] = rgba[4*i+2] = v;
    }
    ctx.putImageData(frame,0,0);
    return {backend:"CPU",high};
  };
}
let display = makeDisplay();

function loadSource(name, w, h, data) {
  const factor = Math.min(1, 1100 / Math.max(w,h));
  const pw = Math.max(1,Math.round(w*factor)), ph = Math.max(1,Math.round(h*factor));
  const preview = new Uint16Array(pw*ph);
  for (let y=0; y<ph; ++y) {
    const row = Math.floor((y+.5) * h/ph)*w;
    for (let x=0; x<pw; ++x) preview[y*pw+x] = data[row + Math.floor((x+.5)*w/pw)];
  }
  // The histogram and source checksum depend only on the decoded photo.
  const counts = new Uint32Array(65537);
  let c = 0xffffffff;
  for (let i=0; i<data.length; ++i) {
    const v = data[i];
    ++counts[v];
    c = crcTable[(c^(v>>>8))&255] ^ (c>>>8);
    c = crcTable[(c^v)&255] ^ (c>>>8);
  }
  for (let i=65534; i>=0; --i) counts[i] += counts[i+1];
  source = {name,w,h,data,pw,ph,preview,counts,visible:0,crc:(c^0xffffffff)>>>0};
  $("name").textContent = name;
  $("size").textContent = w + " × " + h;
  refresh();
}

function testChart() {
  const w = 960, h = 640, pixels = new Uint16Array(w*h);
  for (let y = 0; y < h; ++y) {
    for (let x = 0; x < w; ++x) {
      const t = x / w;
      let value = Math.floor(t*16)/15;
      if (y >= 200 && y < 320) value = t;
      if (y >= 320) {
        const r = Math.hypot(x%320-160,y-480);
        const theta = Math.atan2(y-480,x%320-160);
        value = 0.12 + Math.floor(x/320)*0.34;
        if (r < 135) value = r < 32 ? 0.5 : + (Math.sin(48*theta) > 0);
      }
      pixels[y*w+x] = 65535 * srgb[Math.round(value*255)];
    }
  }
  loadSource("Exposure test chart",w,h,pixels);
}

function status(text) { $("message").textContent = text; }
$("file").onchange = async event => {
  const file = event.target.files[0];
  if (!file) return;
  event.target.value = "";
  const ticket = ++loading;
  let bitmap;
  try {
    status("Reading photo locally…");
    bitmap = await createImageBitmap(file);
    if (ticket !== loading) return;
    const w = bitmap.width, h = bitmap.height;
    if (w*h > 13000000 || Math.max(w,h)>16384) throw Error("Choose an image of 13 MP or less.");
    const tmp = document.createElement("canvas");
    tmp.width = w;
    tmp.height = Math.min(h,128);
    const ctx = tmp.getContext("2d", {willReadFrequently:true});
    const data = new Uint16Array(w*h);
    for (let y = 0; y < h; y+=128) {
      const n = Math.min(128,h-y);
      ctx.clearRect(0,0,w,n);
      ctx.drawImage(bitmap,0,y,w,n,0,0,w,n);
      const a = ctx.getImageData(0,0,w,n).data;
      for (let i = 0; i < n*w; ++i) {
        if (a[4*i+3] !== 255) throw Error("Choose an opaque sRGB photo.");
        const v = .2126*srgb[a[4*i]] + .7152*srgb[a[4*i+1]] + .0722*srgb[a[4*i+2]];
        data[y*w+i] = Math.round(65535*v);
      }
    }
    loadSource(file.name,w,h,data);
    status("Photo ready. All processing stays on this device.");
  } catch (err) {
    if (ticket === loading) status("Photo unchanged. " + err.message);
  } finally { if (bitmap) bitmap.close(); }
};

// A response belongs to the complete composition. Only two axes may be interpolated.
function sameRecipe(a, b) {
  return Object.keys(a).length === Object.keys(b).length &&
    Object.entries(a).every(([id,v]) => b[id] === v);
}
function localFormula(met, br) {
  const amounts = {...table.stock, "metol-sulfate":met};
  delete amounts.hydroquinone;
  if (br !== 0) amounts["potassium-bromide"] = br;
  return amounts;
}
function formula(s) {
  if (s.mode === "local") return localFormula(s.met,s.br);
  if (s.mode === "draft") return s.draft;
  if (s.mode === "grid") return {...table.stock,"metol-sulfate":s.met,hydroquinone:s.hq};
  return (s.mode === "custom" ? s.custom : table.variants[s.mode]).amounts;
}
function formulaError(amounts) {
  const entries = Object.entries(amounts);
  if (!entries.every(([id,v]) => /^[a-z][a-z0-9-]+$/.test(id) &&
      Object.hasOwn(ingredients,id) && Number.isFinite(v) && v>0)) {
    return "Unknown ingredient or invalid concentration.";
  }
  if (!entries.some(([id])=>ingredients[id])) return "Add a developing agent to continue.";
  if (entries.reduce((sum,[,v])=>sum+v,0)>maxConcentration) {
    return "The model supports up to "+maxConcentration+" g/L total.";
  }
  return "";
}
function selectFormula(amounts) {
  const met = amounts["metol-sulfate"], hq = amounts.hydroquinone;
  if (met >= 1.5 && met <= 2.5 && hq >= 4 && hq <= 6 &&
      sameRecipe(amounts,formula({mode:"grid",met,hq}))) {
    return {mode:"grid",met,hq};
  }
  // Even the exact old HQ-removal preset must take the numerical path.
  const br = amounts["potassium-bromide"] ?? 0;
  if (met >= 1.5 && met <= 2.5 && br >= 0 && br <= .25 &&
      sameRecipe(amounts,localFormula(met,br))) {
    return {mode:"local",met,br};
  }
  for (const [mode,entry] of Object.entries(table.variants)) {
    if (sameRecipe(amounts,entry.amounts)) return {mode};
  }
  if (settings.custom && sameRecipe(amounts,settings.custom.amounts)) return {mode:"custom"};
  return {mode:"draft",draft:amounts};
}
function solveCommand(amounts) {
  const keys = [...new Set([...Object.keys(table.stock),...Object.keys(amounts)])].sort();
  const edits = keys.filter(k=>amounts[k]!==table.stock[k]).map(k=>" --set "+k+"="+(amounts[k]||0));
  return "uv run atlas mobile-curve --start docs/research/d1/d1-start-values.json"+
    edits.join("")+" > curve.json";
}
for (const id of Object.keys(ingredients)) $("species").add(new Option(id,id));
$("species").value = "metol-sulfate";
let enteringAmount = false;
function fillAmount() {
  const value = formula(settings)[$("species").value];
  enteringAmount = false;
  $("amount").value = value ? value * ($("units").value==="mg/L" ? 1000 : 1) : "";
  $("remove").disabled = !value;
}
$("species").onchange = fillAmount;
$("amount").oninput = () => { enteringAmount = true; };
$("units").onchange = () => { if (!enteringAmount) fillAmount(); };
function editAmount(value) {
  const id = $("species").value;
  const amounts = {...formula(settings)};
  if (value === 0) delete amounts[id];
  else amounts[id] = value;
  change(selectFormula(amounts));
}
$("mixForm").onsubmit = event => {
  event.preventDefault();
  const raw = $("amount").valueAsNumber;
  const value = $("units").value==="mg/L" ? raw/1000 : raw;
  if (!Number.isFinite(value) || value<0 || (raw>0 && !value)) {
    $("mixInfo").textContent = "Enter a finite, nonnegative concentration.";
    return;
  }
  editAmount(value);
};
$("remove").onclick = () => editAmount(0);

// Match mobile/integrity.py. Protocol keys are ASCII. Encode each finite
// number as a tagged binary64 so 20.0, 20 and 2e1 have one representation.
function hex(bytes) {
  return Array.from(bytes, x=>x.toString(16).padStart(2,"0")).join("");
}
function canonical(value) {
  if (typeof value === "number") {
    if (!Number.isFinite(value)) throw Error("Nonfinite response.");
    const bytes = new Uint8Array(8);
    new DataView(bytes.buffer).setFloat64(0,value,false);
    return "d"+hex(bytes);
  }
  if (Array.isArray(value)) return "["+value.map(canonical).join(",")+"]";
  if (value !== null && typeof value === "object") {
    return "{"+Object.keys(value).sort().map(k=>JSON.stringify(k)+":"+canonical(value[k])).join(",")+"}";
  }
  return JSON.stringify(value);
}

function freezeResponse(value) {
  if (value !== null && typeof value === "object") {
    Object.values(value).forEach(freezeResponse);
    Object.freeze(value);
  }
}

async function checkImported(data) {
  const {stock,variants,validation,grid,optics,...required} = table;
  const {integrity,...payload} = data;
  const {amounts,curves,pH,warning,...metadata} = payload;
  if (canonical(metadata) !== canonical(required)) throw Error("Incompatible curve metadata.");
  if (!Array.isArray(curves) || curves.length !== 4) throw Error("Expected four curves.");
  curves.forEach(validateCurve);
  const error = formulaError(amounts || {});
  if (error) throw Error(error);
  if ((settings.mode === "draft" || settings.mode === "local") &&
      !sameRecipe(amounts,formula(settings))) {
    throw Error("Curve does not match this edit or draft. Restore stock before loading another formula.");
  }
  if (!Number.isFinite(pH) || typeof warning !== "string" || !warning ||
      integrity?.format !== "atlas-strip-v1" || Object.keys(integrity).length !== 2 ||
      typeof integrity.sha256 !== "string" || !/^[0-9a-f]{64}$/.test(integrity.sha256)) {
    throw Error("Missing or invalid curve integrity record.");
  }
  if (!crypto.subtle) throw Error("Open the local HTML file in a browser with Web Crypto.");
  freezeResponse(data);
  const bytes = encode(integrity.format+"\n"+canonical(payload));
  const hash = await crypto.subtle.digest("SHA-256",bytes);
  if (hex(new Uint8Array(hash)) !== integrity.sha256) throw Error("Curve checksum mismatch.");
  return data;
}

$("curve").onchange = async event => {
  const file = event.target.files[0];
  if (!file) return;
  event.target.value = "";
  const ticket = ++importing, requested = revision;
  try {
    if (file.size > 65536) throw Error("Choose a single Atlas response file.");
    const data = await checkImported(JSON.parse(await file.text()));
    if (ticket !== importing || requested !== revision) return;
    if (!$("mode").querySelector("[value=custom]")) $("mode").add(new Option("Imported strip", "custom"));
    change({mode:"custom",custom:data});
    status("Loaded an experimental curve.");
  } catch (err) {
    if (ticket === importing && requested === revision) status("Recipe unchanged. " + err.message);
  }
};

function plot(lut) {
  const ctx = $("chart").getContext("2d");
  ctx.clearRect(0,0,640,128);
  for (let i=0; i<640; ++i) {
    const y = lut[Math.round(65535*(i/639)**3)] / 65535;
    ctx.fillStyle = "#ffad6a";
    ctx.fillRect(i,91-y*88,1,4);
    const v = Math.round(255*y);
    ctx.fillStyle = "rgb("+v+","+v+","+v+")";
    ctx.fillRect(i,106,1,22);
  }
}
function draft(id,mix,reason) {
  current = null;
  source.visible = 0;
  $("save").disabled = true;
  $("photo").hidden = $("chart").hidden = true;
  $("draftNote").hidden = false;
  if (settings.mode === "draft") $("mix").open = true;
  const error = formulaError(mix);
  $("revision").textContent = "Draft " + id;
  $("white").textContent = "Unavailable";
  $("solverInfo").textContent = error ? "No preview or export for this edit." :
    "Preview paused. See Edit ingredients for a desktop command.";
  $("draftNote").textContent = error || reason || "This formula needs a new curve.";
  $("mixInfo").textContent = error ||
    "Run this in the project on a computer. If the chemistry passes, use Load curve to open curve.json.";
  $("command").textContent = error ? "" : solveCommand(mix);
}

function refresh() {
  const id = ++revision, s = settings, src = source;
  cancelAnimationFrame(queued);
  phoneSolver.cancel();
  current = null;
  $("save").disabled = true;
  if (suspended) return;
  const local = s.mode === "local", mix = formula(s);
  $("undo").disabled = !historyStack.length;
  for (const key of ["mode","met","hq","br","time","ev"]) $(key).value = s[key];
  $("tryLocal").hidden = s.mode !== "grid";
  $("met").disabled = !local && s.mode !== "grid";
  $("hq").disabled = s.mode !== "grid";
  $("br").disabled = !local;
  $("brRow").hidden = !local;
  $("hqRow").hidden = local;
  $("evVal").textContent = (s.ev>0?"+":"") + s.ev.toFixed(1) + " EV";
  fillAmount();
  $("metVal").textContent = (mix["metol-sulfate"] || 0) + " g/L";
  $("hqVal").textContent = (mix.hydroquinone || 0) + " g/L";
  $("brVal").textContent = (mix["potassium-bromide"] || 0) + " g/L";
  $("recipe").textContent = Object.entries(mix).map(([k,v])=>k+"   "+v+" g/L").join("\n");
  $("mixInfo").textContent = "Set the total concentration in stock. Zero removes the ingredient.";
  $("command").textContent = "";
  if (s.mode === "draft") return draft(id,mix);
  $("photo").hidden = $("chart").hidden = !src.visible;
  $("draftNote").hidden = true;
  $("white").textContent = "Updating…";
  $("revision").textContent = (src.visible ? "Showing " + src.visible + " · " : "") + "Updating " + id;
  $("solverInfo").textContent = local ? "Solving without hydroquinone on this device…" :
    s.mode === "grid" ? "D-76 table · The local example removes hydroquinone and solves a new strip." :
    s.mode === "custom" ? "Imported desktop curve" : "Stock variant · Fixed recipe";
  const active = () => id === revision && settings === s && source === src && !suspended;
  function draw(curve,reply) {
    const lut = cachedLookup(curve,s.ev);
    const {backend,high} = display(src,lut);
    const preview = {width:src.pw,height:src.ph,storage:high ? "rgba16f" : "rgba8"};
    const white = lut.indexOf(65535);
    const whiteCount = white < 0 ? 0 : src.counts[white];
    $("white").textContent = (100 * whiteCount / src.data.length).toFixed(1) + "% white";
    plot(lut);
    $("photo").hidden = $("chart").hidden = false;
    $("revision").textContent = backend + (high ? " · 16F" : " · 8-bit") + " · Edit " + id;
    if (reply) {
      const r = reply.record;
      $("solverInfo").textContent = (reply.cached ? "Cached local solve" : "Local solve") +
        (r.refined ? " · Refined" : "") + " · No hydroquinone · Estimated numerical error " +
        r.estimatePct.toPrecision(3) + "%";
    }
    src.visible = id;
    current = {id,src,lut,s,amounts:mix,curve,whiteCount,preview,local:reply};
    $("save").disabled = !!exporting;
  }
  if (local) {
    // The broker verifies the exact key, build, screen, curve and digest.
    // Check the UI revision again after that asynchronous verification.
    phoneSolver.solve(mix,table.times[s.time],id).then(reply => {
      if (!active() || reply.revision !== id) return;
      if (reply.kind !== "curve") return draft(id,mix,reply.reason);
      draw(reply.record.curve,reply);
    }).catch(err => { if (active()) draft(id,mix,err.message); });
  } else {
    queued = requestAnimationFrame(() => {
      if (!active()) return;
      try { draw(response(s).curve,null); }
      catch (err) { draft(id,mix,err.message); }
    });
  }
}
function change(patch, remember=true) {
  ++importing;
  if (remember) {
    historyStack.push(settings);
    if (historyStack.length>50) historyStack.shift();
  }
  // This menu item starts from stock. It is never a shortcut to a stored strip.
  if (patch.mode === "off") patch = {...patch,mode:"local",met:stock.met,br:0};
  settings = {...settings,...patch};
  refresh();
}
for (const key of ["met","hq","br","ev"]) {
  const el = $(key);
  let previous = false;
  el.oninput = () => {
    const scale = {met:200,hq:100,br:1000,ev:10}[key];
    const value = Math.round(+el.value * scale) / scale;
    change({[key]:value === 0 ? 0 : value}, !previous);
    previous = true;
  };
  el.onchange = el.onblur = () => {previous = false;};
}
$("time").onchange = e => change({time:+e.target.value});
function tryLocal() {
  change({mode:"local",met:1.625,br:.25,time:1});
}
$("tryLocal").onclick = tryLocal;
$("mode").onchange = e => {
  const mode = e.target.value;
  if (mode === "local") tryLocal();
  else if (mode === "grid") change({mode,met:stock.met,hq:stock.hq});
  else change({mode});
};
$("undo").onclick = () => {
  if (!historyStack.length) return;
  const last = historyStack.pop();
  // Retain an imported response as a menu choice after undoing its selection.
  change({...last,custom:last.custom || settings.custom},false);
};
$("reset").onclick = () => change({...stock,custom:settings.custom});
function release() {
  if (!source) return;
  ++importing;
  ++loading;
  toneCache.clear();
  phoneSolver.close();
  source.visible = 0;
  refresh();
}
function suspend() {
  if (suspended) return;
  suspended = true;
  if (exporting) exporting.abort();
  release();
}
function resume() {
  if (!suspended) return;
  suspended = false;
  if (source) refresh();
}
window.addEventListener("pagehide",suspend);
document.addEventListener("freeze",suspend);
window.addEventListener("pageshow",e => { if (e.persisted) resume(); });
document.addEventListener("resume",resume);
document.addEventListener("visibilitychange",()=>document.hidden ? suspend() : resume());
// A memory warning, if delivered, invalidates both caches and the worker.
window.addEventListener("memorypressure",release);

// PNG grayscale, 16-bit big endian, sRGB and a self-contained run record.
// Compress in strips so a full-resolution RGBA output buffer is unnecessary.
const crcTable = Uint32Array.from({length:256},(_,i)=>{
  for (let j=0;j<8;++j) i = (i>>>1) ^ ((i&1) ? 0xedb88320 : 0);
  return i;
});
function u32(n) {return Uint8Array.of(n>>>24,n>>>16,n>>>8,n);}
const encode = s => new TextEncoder().encode(s);
function chunk(type, data) {
  const name = encode(type);
  let crc = 0xffffffff;
  for (const part of [name,data]) {
    for (let i=0;i<part.length;++i) crc = crcTable[(crc^part[i])&255] ^ (crc>>>8);
  }
  return [u32(data.length),name,data,u32(crc ^ 0xffffffff)];
}
// On high-entropy photographs DEFLATE can be expensive for a small saving.
// Probe 16 evenly spaced rows of actual output. The choice affects file size
// and timing only. Both strategies emit the identical unfiltered 16-bit rows.
async function useStored({w,h,data},lut,signal) {
  if (w*h < 1000000) return false;
  const sample = new Uint8Array(16*(1+2*w));
  let pos = 0, compressed = 0;
  for (let j=0; j<16; ++j) {
    const row = Math.floor((j+.5)*h/16)*w;
    ++pos;
    for (let x=0; x<w; ++x) {
      const code = lut[data[row+x]];
      sample[pos++] = code>>>8;
      sample[pos++] = code;
    }
  }
  await new Blob([sample]).stream().pipeThrough(new CompressionStream("deflate"))
    .pipeTo(new WritableStream({write(b){ compressed += b.length; }}),{signal});
  return compressed > .8*sample.length;
}

// RFC 1950 zlib stream with RFC 1951 stored blocks. The final empty block
// terminates the stream. Adler-32 covers bytes including the PNG filter byte.
function storedStream() {
  let a=1, b=0;
  return new TransformStream({
    start(controller) { controller.enqueue(Uint8Array.of(0x78,1)); },
    transform(bytes,controller) {
      const out = new Uint8Array(bytes.length + 5*Math.ceil(bytes.length/65535));
      let pos=0;
      for (let i=0; i<bytes.length; i+=65535) {
        const n = Math.min(65535,bytes.length-i);
        out[pos++]=0;
        out[pos++]=n;
        out[pos++]=n>>>8;
        out[pos++]=~n;
        out[pos++]=(~n)>>>8;
        out.set(bytes.subarray(i,i+n),pos);
        pos+=n;
        for (let j=i; j<i+n; ++j) {
          a+=bytes[j];
          b+=a;
        }
        a%=65521;
        b%=65521;
      }
      if (pos) controller.enqueue(out);
    },
    flush(controller) {
      controller.enqueue(Uint8Array.of(1,0,0,255,255,...u32((b<<16)|a)));
    }
  });
}

const editorScript = document.currentScript.textContent;
async function sha256(text) {
  if (!crypto.subtle) throw Error("Use a browser with Web Crypto to save a checked run.");
  return hex(new Uint8Array(await crypto.subtle.digest("SHA-256",encode(text))));
}
async function png(run,signal) {
  const {id,src,lut,s,amounts,curve,local} = run;
  const {w,h,data} = src;
  const stored = await useStored(src,lut,signal);
  signal.throwIfAborted();
  const record = {
    encoding:stored ? "deflate-stored" : "deflate",
    version:3,status:"experimental",tableSha256:digest,revision:id,
    editorSha256:await sha256(editorScript),preview:run.preview,scan,seed:null,
    interpolation:table.interpolation,precision:table.precision,
    solverHash:table.solverHash,inputHash:table.inputHash,startHash:table.startHash,
    exposureHash:table.exposureHash,illuminant:table.illuminant,exposureSeconds:table.exposureSeconds,
    film:table.film,format:table.format,temperatureC:table.temperature,volumeML:table.volumeML,
    dilution:table.dilution,agitation:table.agitation,seconds:table.times[s.time],
    amounts,units:"g/L",mode:s.mode,ev:s.ev,base:table.base,curve,logH:table.logH,
    width:w,height:h,whitePixels:run.whiteCount,readout:"sRGB gray, 16 bit, tone only",grain:false,
    luminanceCRC32:src.crc
  };
  if (s.mode === "custom") record.strip = s.custom;
  if (local) {
    record.local = {manifest:phoneSolver.manifest,record:local.record,checksum:local.checksum};
  }
  const format = "atlas-png-run-v3";
  record.integrity = {format,sha256:await sha256(format+"\n"+canonical(record))};
  // PNG tEXt is Latin-1. Escape non-ASCII characters in imported warnings.
  const text = JSON.stringify(record).replace(/[\u007f-\uffff]/g,
    x=>"\\u"+x.charCodeAt(0).toString(16).padStart(4,"0"));
  signal.throwIfAborted();
  const parts=[Uint8Array.of(137,80,78,71,13,10,26,10),
    ...chunk("IHDR",Uint8Array.of(...u32(w),...u32(h),16,0,0,0,0)),
    ...chunk("sRGB",Uint8Array.of(0)),
    ...chunk("tEXt",encode("Atlas\0"+text))];
  const stream = stored ? storedStream() : new CompressionStream("deflate");
  const writer = stream.writable.getWriter();
  const sink = stream.readable.pipeTo(new WritableStream({
    write(block) { parts.push(new Blob(chunk("IDAT",block))); }
  }),{signal});
  // Observe pipe errors immediately, even if a write is still pending.
  sink.catch(()=>{});
  let last = performance.now();
  try {
    for (let y=0; y<h; y+=64) {
      signal.throwIfAborted();
      const n = Math.min(64,h-y);
      const bytes = new Uint8Array((2*w+1)*n);
      let pos = 0;
      for (let r=y;r<y+n;++r) {
        ++pos;
        for (let x=0;x<w;++x) {
          const v = lut[data[r*w+x]];
          bytes[pos++] = v>>>8;
          bytes[pos++] = v;
        }
      }
      await writer.write(bytes);
      if (performance.now()-last > 14) {
        // Allow edits and cancellation even on browsers that buffer the pipe.
        if (window.scheduler?.yield) await window.scheduler.yield();
        else await new Promise(resolve=>setTimeout(resolve,0));
        last = performance.now();
      }
    }
    await writer.close();
    await sink;
  } catch (error) {
    // Closing an errored writer can obscure the original sink failure.
    const [,result] = await Promise.allSettled([writer.abort(error),sink]);
    throw result.status === "rejected" ? result.reason : error;
  }
  signal.throwIfAborted();
  return new Blob([...parts,...chunk("IEND",new Uint8Array())],{type:"image/png"});
}
$("cancelExport").onclick = () => exporting?.abort();
$("save").onclick = async () => {
  if (exporting || !current || current.id !== revision) return;
  const run = current;
  exporting = new AbortController();
  const {signal} = exporting;
  $("save").disabled = true;
  $("cancelExport").hidden = false;
  status("Encoding edit " + run.id + "…");
  try {
    const blob = await png(run,signal);
    signal.throwIfAborted();
    const link = document.createElement("a");
    link.href = URL.createObjectURL(blob);
    link.download = "tri-x-experimental-" + run.id + ".png";
    try { link.click(); }
    finally { setTimeout(()=>URL.revokeObjectURL(link.href),1000); }
    status("Download requested for edit " + run.id + ".");
  } catch (err) {
    status(signal.aborted ? "Export cancelled." : "Export failed. " + err.message);
  } finally {
    exporting = null;
    $("cancelExport").hidden = true;
    $("save").disabled = !current || current.id !== revision;
  }
};

async function startEditor() {
  try {
    // The table is a separate, non-executable element outside the CSP script
    // hash. Check the actual bytes before *any* preview or desktop import.
    if (!globalThis.crypto?.subtle) throw Error("Open this file in a browser with Web Crypto.");
    if (await sha256($("table").textContent) !== digest ||
        phoneSolver.manifest.files["trix.json"] !== digest) {
      throw Error("Response table mismatch. Rebuild the matching offline editor.");
    }
    for (const value of [table,ingredients,scan,stock]) freezeResponse(value);
    testChart();
    $("editor").inert = false;
  } catch (err) {
    $("draftNote").hidden = false;
    $("draftNote").textContent = err.message;
    $("revision").textContent = "Unavailable";
    $("save").disabled = true;
    status("Offline build unavailable.");
  }
}
startEditor();
