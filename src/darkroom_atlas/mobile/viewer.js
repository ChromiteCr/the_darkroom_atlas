"use strict";
const $ = id => document.getElementById(id);
const table = JSON.parse($("table").textContent);
const digest = "ATLAS_DIGEST";
const scan = ATLAS_SCAN;
const ingredients = ATLAS_INGREDIENTS;
const maxConcentration = ATLAS_MAX_CONCENTRATION;
const stock = {met: 2, hq: 5, time: 1, ev: 0, mode: "grid", custom: null};
const historyStack = [];
let settings = stock, current, revision = 0, queued = 0, loading = 0, importing = 0;
let source, exporting = false;

/* ATLAS_TONE */
/* ATLAS_LOCAL */

// The GPU only applies the tone response. Both paths index the same 16-bit
// lookup table, avoiding shader math and texture filtering differences.
function makeDisplay() {
  let canvas = $("photo");
  const gl = canvas.getContext("webgl2", {alpha: false, antialias: false, preserveDrawingBuffer: true});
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
        "uniform highp usampler2D inputY, lut; out vec4 pixel;",
        "void main(){ivec2 p=ivec2(gl_FragCoord.xy); p.y=textureSize(inputY,0).y-1-p.y;",
        "int v=int(texelFetch(inputY,p,0).r);",
        "float y=float(texelFetch(lut,ivec2(v%256,v/256),0).r)/65535.;",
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
      let last = null;
      canvas.addEventListener("webglcontextlost", event => {
        event.preventDefault();
        canvas.replaceWith(canvas.cloneNode());
        display = cpuDisplay($("photo"));
        refresh();
      });
      return (src, lut) => {
        if (src !== last) {
          canvas.width = src.pw;
          canvas.height = src.ph;
          gl.viewport(0, 0, src.pw, src.ph);
          gl.activeTexture(gl.TEXTURE0);
          gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, src.pw, src.ph, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, src.preview);
          last = src;
        }
        gl.activeTexture(gl.TEXTURE1);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, 256, 256, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, lut);
        gl.drawArrays(gl.TRIANGLES, 0, 3);
        return "WebGL 2";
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
  const ctx = canvas.getContext("2d");
  let frame;
  return (src, lut) => {
    if (!frame || frame.width !== src.pw || frame.height !== src.ph) {
      canvas.width = src.pw;
      canvas.height = src.ph;
      frame = ctx.createImageData(src.pw, src.ph);
    }
    const rgba = frame.data;
    for (let i = 0; i < src.preview.length; ++i) {
      const v = Math.round(lut[src.preview[i]] / 257);
      rgba[4*i] = rgba[4*i+1] = rgba[4*i+2] = v;
      rgba[4*i+3] = 255;
    }
    ctx.putImageData(frame, 0, 0);
    return "CPU";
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
  // Cumulative histogram gives an exact full-image clipping count per edit.
  const counts = new Uint32Array(65537);
  for (let i=0; i<data.length; ++i) counts[data[i]]++;
  for (let i=65534; i>=0; --i) counts[i] += counts[i+1];
  source = {name,w,h,data,pw,ph,preview,counts};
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
function formula(s) {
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
  if (settings.mode === "draft" && !sameRecipe(amounts,settings.draft)) {
    throw Error("Curve does not match this draft. Restore stock before loading another formula.");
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
function refresh() {
  const id = ++revision, s = settings, src = source;
  cancelAnimationFrame(queued);
  $("save").disabled = true;
  $("undo").disabled = !historyStack.length;
  for (const key of ["mode","met","hq","time","ev"]) $(key).value = s[key];
  $("met").disabled = $("hq").disabled = s.mode !== "grid";
  $("evVal").textContent = (s.ev>0?"+":"") + s.ev.toFixed(1) + " EV";
  const mix = formula(s);
  fillAmount();
  $("metVal").textContent = (mix["metol-sulfate"] || 0) + " g/L";
  $("hqVal").textContent = (mix.hydroquinone || 0) + " g/L";
  $("recipe").textContent = Object.entries(mix).map(([k,v])=>k+"   "+v+" g/L").join("\n");
  const draft = s.mode === "draft";
  $("photo").hidden = $("chart").hidden = draft;
  $("draftNote").hidden = !draft;
  $("command").textContent = "";
  $("mixInfo").textContent = "Set the total concentration in stock. Zero removes the ingredient.";
  if (draft) {
    current = null;
    $("mix").open = true;
    const error = formulaError(mix);
    $("revision").textContent = "Draft " + id;
    $("white").textContent = "Unavailable";
    $("draftNote").textContent = error || "This formula needs a new curve before preview or export.";
    $("mixInfo").textContent = error || "Run this in the project on a computer. If the chemistry passes, use Load curve to open curve.json.";
    if (!error) $("command").textContent = solveCommand(mix);
    return;
  }
  $("revision").textContent = "Updating " + id;
  queued = requestAnimationFrame(() => {
    if (id !== revision) return;
    try {
      const {amounts,curve} = response(s);
      const lut = cachedLookup(curve,s.ev);
      const backend = display(src,lut);
      const white = lut.indexOf(65535);
      const whiteCount = white < 0 ? 0 : src.counts[white];
      $("white").textContent = (100 * whiteCount / src.data.length).toFixed(1) + "% white";
      plot(lut);
      $("revision").textContent = backend + " · Edit " + id;
      current = {id, src, lut, s, amounts, curve, whiteCount};
      $("save").disabled = exporting;
    } catch (err) {
      current = null;
      $("revision").textContent = "Stale preview";
      status(err.message);
    }
  });
}
function change(patch, remember=true) {
  ++importing;
  if (remember) {
    historyStack.push(settings);
    if (historyStack.length>50) historyStack.shift();
  }
  settings = {...settings,...patch};
  refresh();
}
for (const key of ["met","hq","ev"]) {
  const el = $(key);
  let previous = false;
  el.oninput = () => {
    const scale = key === "met" ? 200 : key === "hq" ? 100 : 10;
    change({[key]:Math.round(+el.value * scale) / scale}, !previous);
    previous = true;
  };
  el.onchange = el.onblur = () => {previous = false;};
}
$("time").onchange = e => change({time:+e.target.value});
$("mode").onchange = e => change({mode:e.target.value});
$("undo").onclick = () => {
  if (!historyStack.length) return;
  const last = historyStack.pop();
  // Retain an imported response as a menu choice after undoing its selection.
  change({...last,custom:last.custom || settings.custom},false);
};
$("reset").onclick = () => change({...stock,custom:settings.custom});
window.addEventListener("pagehide", () => toneCache.clear());
window.addEventListener("pageshow", e => {if (e.persisted) refresh();});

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
async function png(run) {
  const {id,src,lut,s,amounts,curve} = run;
  const {w,h,data} = src;
  const record = {
    version:2,status:"experimental",tableSha256:digest,revision:id,
    interpolation:table.interpolation,precision:table.precision,
    solverHash:table.solverHash,inputHash:table.inputHash,startHash:table.startHash,
    exposureHash:table.exposureHash,strip:s.mode === "custom" ? s.custom : undefined,
    film:table.film,format:table.format,temperatureC:20,volumeML:table.volumeML,
    dilution:table.dilution,agitation:table.agitation,seconds:table.times[s.time],
    amounts,units:"g/L",mode:s.mode,ev:s.ev,base:table.base,curve,logH:table.logH,
    width:w,height:h,whitePixels:run.whiteCount,readout:"sRGB gray, 16 bit, tone only",grain:false,
    luminanceCRC32:luminanceCRC(data)
  };
  const parts=[Uint8Array.of(137,80,78,71,13,10,26,10),
    ...chunk("IHDR",Uint8Array.of(...u32(w),...u32(h),16,0,0,0,0)),
    ...chunk("sRGB",Uint8Array.of(0)),
    ...chunk("tEXt",encode("Atlas\0"+JSON.stringify(record)))];
  const stream = new CompressionStream("deflate");
  const writer = stream.writable.getWriter();
  const sink = stream.readable.pipeTo(new WritableStream({
    write(block) { parts.push(...chunk("IDAT",block)); }
  }));
  for (let y=0; y<h; y+=64) {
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
  }
  await writer.close();
  await sink;
  return new Blob([...parts,...chunk("IEND",new Uint8Array())],{type:"image/png"});
}
function luminanceCRC(data) {
  let c = 0xffffffff;
  for (let i=0;i<data.length;++i) {
    c = crcTable[(c^(data[i]>>>8))&255] ^ (c>>>8);
    c = crcTable[(c^data[i])&255] ^ (c>>>8);
  }
  return (c ^ 0xffffffff)>>>0;
}
$("save").onclick = async () => {
  if (exporting || !current || current.id !== revision) return;
  const run = current;
  exporting = true;
  $("save").disabled = true;
  status("Encoding edit " + run.id + "…");
  try {
    const blob = await png(run);
    if (settings.mode === "draft") return;
    const link = document.createElement("a");
    link.href = URL.createObjectURL(blob);
    link.download = "tri-x-experimental-" + run.id + ".png";
    link.click();
    setTimeout(()=>URL.revokeObjectURL(link.href),60000);
    status("Download requested for edit " + run.id + ".");
  } catch (err) {
    status("Export failed. " + err.message);
  } finally {
    exporting = false;
    $("save").disabled = !current || current.id !== revision;
  }
};
testChart();
