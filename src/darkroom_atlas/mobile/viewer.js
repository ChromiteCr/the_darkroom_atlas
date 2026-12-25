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
let decoding;

/* ATLAS_TONE */
/* ATLAS_LOCAL */

// Both backends consume the same 16-bit sRGB lookup. Convert to the
// selected storage precision before upload so the shader never truncates
// a half-float value that should have been rounded up.
// A binary16 framebuffer can be present even when the JS runtime lacks
// Float16Array. The normalized denominator 65535 is odd, so 16-bit input
// codes never land halfway between adjacent positive binary16 numbers.
const halfCodes = Uint16Array.from({length:65536},(_,i)=>{
  const exponent=Math.max(-14,15-Math.clz32(i));
  return (exponent+14)*1024 + Math.round(i*(1<<(10-exponent))/65535);
});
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
        "uniform highp usampler2D inputY; uniform highp sampler2D lut; out vec4 pixel;",
        "void main(){ivec2 p=ivec2(gl_FragCoord.xy); p.y=textureSize(inputY,0).y-1-p.y;",
        "int v=int(texelFetch(inputY,p,0).r);",
        "float y=texelFetch(lut,ivec2(v%256,v/256),0).r;",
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

      const floating = gl.drawingBufferStorage &&
        (gl.getExtension("EXT_color_buffer_half_float") || gl.getExtension("EXT_color_buffer_float"));
      let upload;
      let last = null, high = false;
      canvas.addEventListener("webglcontextlost", event => {
        event.preventDefault();
        if (!canvas.isConnected) return;
        canvas.replaceWith(canvas.cloneNode());
        display = cpuDisplay($("photo"));
        source.visible = 0;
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
          if (!high) {
            // A higher-precision CPU surface takes precedence over an
            // 8-bit GPU canvas. Keep WebGL when neither offers float16.
            const candidate=canvas.cloneNode();
            const cpu=cpuDisplay(candidate);
            if (cpu.floating) {
              canvas.replaceWith(candidate);
              display=cpu;
              return cpu(src,lut);
            }
          }
          // The tone texture has a fixed 256 x 256 layout. Allocate it
          // once per input and update its contents for each new revision.
          upload = high ? new Uint16Array(65536) : new Uint8Array(65536);
          gl.activeTexture(gl.TEXTURE1);
          gl.texImage2D(gl.TEXTURE_2D,0,high ? gl.R16F : gl.R8,256,256,0,gl.RED,
            high ? gl.HALF_FLOAT : gl.UNSIGNED_BYTE,null);
          gl.viewport(0, 0, src.pw, src.ph);
          gl.activeTexture(gl.TEXTURE0);
          gl.texImage2D(gl.TEXTURE_2D, 0, gl.R16UI, src.pw, src.ph, 0, gl.RED_INTEGER, gl.UNSIGNED_SHORT, src.preview);
          last = src;
        }
        if (high) for (let i=0; i<lut.length; ++i) upload[i] = halfCodes[lut[i]];
        else for(let i=0; i<lut.length; ++i) upload[i]=Math.round(lut[i]/257);
        gl.activeTexture(gl.TEXTURE1);
        gl.texSubImage2D(gl.TEXTURE_2D,0,0,0,256,256,gl.RED,high ? gl.HALF_FLOAT : gl.UNSIGNED_BYTE,upload);
        gl.drawArrays(gl.TRIANGLES, 0, 3);
        // An allocation or upload can fail without a context-lost event.
        // Never attach the new revision to old pixels. Redraw the very
        // same lookup on a fresh CPU surface or fail the whole draw.
        if (gl.isContextLost() || gl.getError()!==gl.NO_ERROR) {
          const candidate=canvas.cloneNode();
          canvas.replaceWith(candidate);
          display=cpuDisplay(candidate);
          return display(src,lut);
        }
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
  try { ctx = canvas.getContext("2d",{alpha:false,colorType:"float16"}); }
  catch { /* Older 2D implementations can reject the storage option. */ }
  ctx ||= canvas.getContext("2d",{alpha:false});
  if (!ctx) return ()=>{ throw Error("Preview surface unavailable."); };
  const floating = ctx.getContextAttributes?.()?.colorType === "float16";
  canvas.addEventListener("contextlost",()=>{
    if (!canvas.isConnected || !source) return;
    source.visible=0;
    refresh();
  });
  canvas.addEventListener("contextrestored",()=>{
    if (canvas.isConnected && source) refresh();
  });
  let frame,pixels,gray,high;
  const render = (src,lut)=>{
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
      // Copy one aligned RGBA pixel at a time. A word holds four channel
      // codes in platform order. RGBA16F values are in [0,1] and opaque,
      // so neither byte order can produce a NaN in the 64-bit view.
      const Word = high ? Float64Array : Uint32Array;
      pixels = new Word(frame.data.buffer);
      gray = new Word(65536);
      const packed = high ? new Uint16Array(gray.buffer) : new Uint8Array(gray.buffer);
      for (let k=0; k<65536; ++k) {
        const v=high ? halfCodes[k] : Math.round(k/257);
        packed[4*k]=packed[4*k+1]=packed[4*k+2]=v;
        packed[4*k+3]=high ? halfCodes[65535] : 255;
      }
    }
    const preview = src.preview;
    for(let i=0;i<preview.length;++i) pixels[i]=gray[lut[preview[i]]];
    ctx.putImageData(frame,0,0);
    if (ctx.isContextLost?.()) throw Error("Preview surface lost. Waiting for recovery.");
    return {backend:"CPU",high};
  };
  render.floating=floating;
  return render;
}
let display = makeDisplay();

function loadSource(name, w, h, data, input) {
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
  source = {name,w,h,data,pw,ph,preview,counts,visible:0,crc:(c^0xffffffff)>>>0,
    input:Object.freeze(input)};
  $("name").textContent = name;
  $("size").textContent = w + " × " + h + " · " + input.bits + "-bit input";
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
  loadSource("Exposure test chart",w,h,pixels,{decoder:"chart",bits:8});
}

// Decode non-interlaced opaque sRGB PNGs before any canvas can quantize them.
// Only two unfiltered rows and the final 16-bit linear Y raster are retained.
// Other 8-bit color profiles and formats still use browser color management.
function dimensions(w,h) {
  if (!w || !h || w*h>13000000 || Math.max(w,h)>16384)
    throw Error("Choose an image of 13 MP or less, up to 16,384 pixels per side.");
}

function crcBytes(c,bytes) {
  for (let i=0; i<bytes.length; ++i) c=crcTable[(c^bytes[i])&255] ^ (c>>>8);
  return c;
}

// Drop scratch buffers as soon as their consumer has taken a copy. Neither
// correctness nor the memory limit depends on a forced garbage collection.
function releaseBytes(bytes) {
  const buffer=bytes.buffer;
  if (buffer.transfer && bytes.byteLength===buffer.byteLength) {
    try { buffer.transfer(0); } catch { /* Platform-owned backing store. */ }
  }
}

let srgb16;
function pngRows(w,h,bits,type) {
  const rgb=type===2 || type===6, alpha=type===4 || type===6;
  const bytes=bits/8, stride=bytes*((rgb?3:1)+Number(alpha));
  const data=new Uint16Array(w*h);
  let row=new Uint8Array(stride*w), prev=new Uint8Array(stride*w);
  let y=0, pos=-1, filter=0;
  if (bits===16 && !srgb16) {
    srgb16=Float64Array.from({length:65536},(_,i)=>{
      const u=i/65535;
      return u<=.04045 ? u/12.92 : ((u+.055)/1.055)**2.4;
    });
  }
  const linear=bits===16 ? srgb16 : srgb;
  function component(i) {
    return bits===8 ? row[i] : row[i]*256+row[i+1];
  }
  function finishRow() {
    if (filter) {
      for (let i=0; i<row.length; ++i) {
        const left=i>=stride ? row[i-stride] : 0, above=prev[i];
        if (filter===1) row[i]+=left;
        else if (filter===2) row[i]+=above;
        else if (filter===3) row[i]+=(left+above)>>>1;
        else {
          const corner=i>=stride ? prev[i-stride] : 0;
          const p=left+above-corner;
          const a=Math.abs(p-left), b=Math.abs(p-above), c=Math.abs(p-corner);
          row[i]+=a<=b && a<=c ? left : b<=c ? above : corner;
        }
      }
    }
    for (let x=0,i=0; x<w; ++x,i+=stride) {
      if (alpha && component(i+stride-bytes)!==linear.length-1)
        throw Error("Choose an opaque sRGB photo.");
      const r=linear[component(i)];
      const value=rgb ? .2126*r+.7152*linear[component(i+bytes)]+.0722*linear[component(i+2*bytes)] : r;
      data[y*w+x]=Math.round(65535*value);
    }
    const tmp=prev; prev=row; row=tmp;
    ++y;
    pos=-1;
  }
  function write(block) {
    for (let i=0; i<block.length;) {
      if (y===h) throw Error("Too many PNG rows.");
      if (pos===-1) {
        filter=block[i++];
        if (filter>4) throw Error("Invalid PNG row filter.");
        pos=0;
      }
      const n=Math.min(row.length-pos,block.length-i);
      row.set(block.subarray(i,i+n),pos);
      i+=n;
      pos+=n;
      if (pos===row.length) finishRow();
    }
    releaseBytes(block);
  }
  function close() {
    if (pos!==-1 || y!==h) throw Error("Incomplete PNG rows.");
  }
  return {data,write,close};
}

async function readPng(file,signal) {
  signal.throwIfAborted();
  const leading=new Uint8Array(await file.slice(0,33).arrayBuffer());
  const signature=[137,80,78,71,13,10,26,10];
  if (!signature.every((v,i)=>leading[i]===v)) return null;
  const fail=()=>{ throw Error("Incomplete or damaged PNG."); };
  function get(bytes,i) {
    return new DataView(bytes.buffer,bytes.byteOffset).getUint32(i);
  }
  if (leading.length!==33 || get(leading,8)!==13 || get(leading,12)!==0x49484452 ||
      get(leading,29)!==(crcBytes(0xffffffff,leading.subarray(12,29))^0xffffffff)>>>0) fail();
  const w=get(leading,16), h=get(leading,20), bits=leading[24], type=leading[25];
  dimensions(w,h);
  function unsupported() {
    if (bits===16)
      throw Error("Use a non-interlaced, opaque sRGB 16-bit PNG without an embedded profile or orientation tag.");
    return null;
  }
  if (leading[26] || leading[27] || leading[28]>1) fail();
  if (![8,16].includes(bits) || ![0,2,4,6].includes(type) || leading[28] ||
      typeof DecompressionStream!=="function") return unsupported();
  const reader=file.slice(33).stream().getReader();
  let input=new Uint8Array(), offset=0;
  async function available() {
    signal.throwIfAborted();
    if (offset===input.length) {
      releaseBytes(input);
      const part=await reader.read();
      if (part.done) fail();
      input=part.value;
      offset=0;
    }
    return input.length-offset;
  }
  async function small(n) {
    const result=new Uint8Array(n);
    for (let i=0; i<n;) {
      const take=Math.min(await available(),n-i);
      result.set(input.subarray(offset,offset+take),i);
      offset+=take;
      i+=take;
    }
    return result;
  }
  let rows,writer,sink,ended=false,remaining=file.size-33;
  const seen=new Set();
  try {
    // Read contiguous IDAT chunks as one zlib stream, regardless of whether
    // a PNG chunk, file-system read or inflate block happens to end at a row.
    for (;;) {
      const header=await small(8);
      const n=get(header,0), tag=String.fromCharCode(...header.subarray(4));
      if (!/^[A-Za-z]{2}[A-Z][A-Za-z]$/.test(tag) || n>0x7fffffff || n+12>remaining) fail();
      remaining-=n+12;
      if (tag==="IDAT") {
        if (ended) fail();
        if (!writer) {
          rows=pngRows(w,h,bits,type);
          const inflate=new DecompressionStream("deflate");
          writer=inflate.writable.getWriter();
          sink=inflate.readable.pipeTo(new WritableStream(rows),{signal});
          sink.catch(()=>{});
        }
      } else if (writer) ended=true;
      if (tag==="IEND" && (n || remaining || !writer)) fail();
      if (tag==="IHDR" || (tag[0]===tag[0].toUpperCase() &&
          !["PLTE","IDAT","IEND"].includes(tag))) fail();
      if (tag==="PLTE") {
        if (writer || seen.has(tag) || !n || n%3 || n>768 || type===0 || type===4) fail();
        seen.add(tag);
      }
      if (["tRNS","iCCP","cICP","eXIf","acTL"].includes(tag)) return unsupported();
      const size={gAMA:4,cHRM:32,sRGB:1}[tag];
      if (size && (writer || seen.has("PLTE") || n!==size || seen.has(tag))) fail();
      let crc=crcBytes(0xffffffff,header.subarray(4));
      if (size) {
        seen.add(tag);
        const value=await small(n);
        if (tag==="sRGB" && value[0]>3) fail();
        if (tag==="gAMA" && get(value,0)!==45455) return unsupported();
        if (tag==="cHRM" && ![31270,32900,64000,33000,30000,60000,15000,6000]
              .every((v,i)=>v===get(value,i*4))) return unsupported();
        crc=crcBytes(crc,value);
      } else {
        for (let left=n;left;) {
          const take=Math.min(await available(),left,65536);
          const part=input.subarray(offset,offset+take);
          crc=crcBytes(crc,part);
          if (tag==="IDAT") await writer.write(part);
          left-=take;
          offset+=take;
        }
      }
      if (get(await small(4),0)!==((crc^0xffffffff)>>>0)) fail();
      if (tag==="IEND") break;
    }
    await writer.close();
    await sink;
    signal.throwIfAborted();
    return {w,h,data:rows.data,input:{decoder:"png-srgb",bits,type}};
  } finally {
    await reader.cancel().catch(()=>{});
    if (writer) await Promise.allSettled([writer.abort(),sink]);
  }
}

// Decode off the UI thread and transfer just the finished Y raster.
// The short-lived worker owns the stream buffers. Its entire source comes
// from this CSP-pinned script. File bytes are always structured-cloned data.
async function decodePng(file,signal) {
  signal.throwIfAborted();
  if (typeof Worker!=="function") return readPng(file,signal);
  const code=[dimensions,crcBytes,releaseBytes,pngRows,readPng].map(f=>f.toString());
  const script=['"use strict";',...code,"let crcTable,srgb,srgb16;",`
    self.onmessage=async ({data})=>{
      crcTable=data.crcTable;
      srgb=data.srgb;
      try {
        const result=await readPng(data.file,new AbortController().signal);
        self.postMessage({result},result ? [result.data.buffer] : []);
      } catch (error) {
        self.postMessage({error:error.message});
      }
    };`].join("\n");
  const url=URL.createObjectURL(new Blob([script],{type:"text/javascript"}));
  let worker,stop;
  try { worker=new Worker(url,{name:"atlas-png"}); }
  catch { return readPng(file,signal); }
  finally { URL.revokeObjectURL(url); }
  try {
    return await new Promise((resolve,reject)=>{
      stop=()=>reject(signal.reason);
      signal.addEventListener("abort",stop,{once:true});
      worker.onerror=worker.onmessageerror=()=>reject(Error("Cannot read local PNG."));
      worker.onmessage=({data})=>data.error ? reject(Error(data.error)) : resolve(data.result);
      worker.postMessage({file,crcTable,srgb});
    });
  } finally {
    signal.removeEventListener("abort",stop);
    worker.terminate();
  }
}

function status(text) { $("message").textContent = text; }
$("file").onchange = async event => {
  const file = event.target.files[0];
  if (!file) return;
  event.target.value = "";
  const ticket = ++loading;
  decoding?.abort();
  decoding=new AbortController();
  let bitmap;
  try {
    status("Reading photo locally…");
    const direct=await decodePng(file,decoding.signal);
    if (ticket !== loading) return;
    if (direct) {
      loadSource(file.name,direct.w,direct.h,direct.data,direct.input);
      status("Photo ready. Decoded locally at "+direct.input.bits+" bits per channel.");
      return;
    }
    bitmap = await createImageBitmap(file);
    if (ticket !== loading) return;
    const w = bitmap.width, h = bitmap.height;
    dimensions(w,h);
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
      releaseBytes(a);
    }
    loadSource(file.name,w,h,data,{decoder:"browser-rgba8",bits:8});
    status("Photo ready. Browser decoding uses 8-bit sRGB channels.");
  } catch (err) {
    if (ticket === loading) status("Photo unchanged. " + err.message);
  } finally {
    if (bitmap) bitmap.close();
    if (ticket===loading) decoding=null;
  }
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

// A small software canvas avoids enqueuing over a thousand separate
// draw commands for the curve and gray ramp on every completed edit.
const plotContext=$("chart").getContext("2d",{willReadFrequently:true});
const plotFrame=plotContext.createImageData(640,128);
const plotGray=new Uint32Array(plotFrame.data.buffer);
const plotIndex=Uint16Array.from({length:640},(_,i)=>Math.round(65535*(i/639)**3));
function plot(lut){
  plotGray.fill(0);
  const data=plotFrame.data;
  for(let x=0;x<640;++x) {
    const y=lut[plotIndex[x]]/65535;
    const r=Math.round(91-y*88),v=Math.round(y*255);
    for(let i=0;i<4;++i) {
      const k=4*((r+i)*640+x);
      data[k]=255;data[k+1]=173;data[k+2]=106;data[k+3]=255;
    }
    const k=4*(106*640+x);
    data[k]=data[k+1]=data[k+2]=v;
    data[k+3]=255;
  }
  for(let i=107;i<128;++i)plotGray.copyWithin(640*i,640*106,640*107);
  plotContext.putImageData(plotFrame,0,0);
}

function draft(id,mix,reason) {
  current = null;
  source.visible = 0;
  $("save").disabled = true;
  $("photo").hidden = $("chart").hidden = true;
  $("draftNote").hidden = false;
  $("coarse").hidden=true;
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
    $("coarse").hidden=!!high;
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
  decoding?.abort();
  decoding=null;
  clearTone();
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
// Slice the PNG CRC by four bytes for long output blocks. The parser
// uses the independent byte-at-a-time recurrence, including short tails.
const crcSlices=[crcTable];
for(let j=1; j<=3; ++j)
  crcSlices.push(Uint32Array.from(crcSlices[j-1],v=>crcTable[v&255]^(v>>>8)));
function crcOutput(crc,data) {
  const [c0,c1,c2,c3]=crcSlices;
  const words=new DataView(data.buffer,data.byteOffset,data.byteLength);
  let i=0;
  for(;i+4<=data.length;i+=4) {
    const v=crc^words.getUint32(i,true);
    crc=c3[v&255]^c2[(v>>>8)&255]^c1[(v>>>16)&255]^c0[v>>>24];
  }
  return crcBytes(crc,data.subarray(i));
}

function chunk(type, data) {
  const name = encode(type);
  const crc = crcOutput(crcBytes(0xffffffff,name),data);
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

// Reduce the Adler-32 sums at most 5552 bytes apart. Even starting
// at 65520 with every byte 255, the larger sum stays below 2^32.
function adler(bytes,i,end,a,b) {
  while (i<end) {
    const stop=Math.min(end,i+5552);
    for (;i+8<=stop;i+=8) {
      a+=bytes[i]; b+=a;
      a+=bytes[i+1]; b+=a;
      a+=bytes[i+2]; b+=a;
      a+=bytes[i+3]; b+=a;
      a+=bytes[i+4]; b+=a;
      a+=bytes[i+5]; b+=a;
      a+=bytes[i+6]; b+=a;
      a+=bytes[i+7]; b+=a;
    }
    for(;i<stop;++i) { a+=bytes[i]; b+=a; }
    a%=65521;
    b%=65521;
  }
  return [a,b];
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
        [a,b]=adler(bytes,i,i+n,a,b);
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
    version:4,status:"experimental",tableSha256:digest,revision:id,input:src.input,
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
  const format = "atlas-png-run-v4";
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
    write(block) {
      parts.push(new Blob(chunk("IDAT",block)));
    }
  }),{signal});
  // Observe pipe errors immediately, even if a write is still pending.
  sink.catch(()=>{});
  // writer.write resolves once the compressor has consumed the original
  // input. Reuse one scratch slab, including the zero filter byte per row.
  const slab=new Uint8Array((2*w+1)*Math.min(64,h));
  let last = performance.now();
  try {
    for (let y=0; y<h; y+=64) {
      signal.throwIfAborted();
      const n = Math.min(64,h-y);
      const bytes = slab.subarray(0,(2*w+1)*n);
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
    // Give the browser a task boundary for the download handoff. Keeping
    // successive 24 MB object URLs alive for seconds multiplies peak memory.
    finally { setTimeout(()=>URL.revokeObjectURL(link.href),150); }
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
    phoneSolver.prepare();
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
