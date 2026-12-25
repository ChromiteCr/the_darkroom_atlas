"use strict";

// Dedicated, offline worker. The selected computation module has no imports.
// No cached response or recipe examples are included in the initial state.
let boot, latest = 0;
const cache = new Map();
const MORE = 9, CANCELLED = Symbol("cancelled");
const channel = new MessageChannel();
const waiting = [];
channel.port1.onmessage = () => waiting.shift()();
function yieldToMessages() {
  return new Promise(resolve => {
    waiting.push(resolve);
    channel.port2.postMessage(0);
  });
}
async function sha(bytes) {
  const digest = await crypto.subtle.digest("SHA-256", bytes);
  return Array.from(new Uint8Array(digest), n => n.toString(16).padStart(2,"0")).join("");
}
const stamp = value => sha(new TextEncoder().encode(JSON.stringify(value)));

async function initialize({identity, build, wasm, moduleName}) {
  if (await sha(build) !== identity) throw Error("Invalid local build identity.");
  const manifest = JSON.parse(new TextDecoder().decode(build));
  if (manifest.version !== 2 || !["strip.wasm","strip-simd.wasm"].includes(moduleName) ||
      manifest.model.precision !== "binary64" ||
      manifest.model.interpolation !== "logH-pchip-linear-fog-v1" ||
      manifest.model.temperature !== 20 || manifest.model.status !== "experimental" ||
      !manifest.gate || manifest.gate.version !== 2 || !manifest.gate.highlights ||
      await sha(wasm) !== manifest.files[moduleName]) throw Error("Local solver build mismatch.");
  const module = await WebAssembly.compile(wasm);
  if (WebAssembly.Module.imports(module).length) throw Error("Local module has host dependencies.");
  const {exports:api} = await WebAssembly.instantiate(module, {});
  api._initialize();
  return {identity, manifest, api, moduleName};
}

function invalid(reason) {
  throw Object.assign(Error(reason),{invalid:true});
}

function formula(manifest, amounts) {
  if (!amounts || typeof amounts !== "object" || Array.isArray(amounts))
    invalid("Expected a complete working formula.");
  for (const [name, value] of Object.entries(amounts)) {
    if (!manifest.ingredients.includes(name)) invalid("Unsupported ingredient: " + name);
    if (!Number.isFinite(value) || value < 0) invalid("Invalid concentration for " + name);
  }
  return manifest.ingredients.map(k => Object.hasOwn(amounts, k) ? amounts[k] : 0);
}

// Leave-one-out prediction at every interior positive knot. The held-out
// x is halfway across a doubled interval on the fixed log-exposure grid.
function exposureDefect(d, x, gradient) {
  let maximum = 0;
  for (let i = 1; i < x.length - 1; ++i) {
    const gap = x[i+1] - x[i-1], v = (d[i+2]-d[i])/gap;
    function slope(side) {
      const j = i + side, k = j + side;
      if (k < 0 || k >= x.length) {
        const a = i-side, b = a-side;
        const h = Math.abs(x[b]-x[a]), w = (d[b+1]-d[a+1])/(x[b]-x[a]);
        return Math.max(0,Math.min(3*v,((2*gap+h)*v-gap*w)/(gap+h)));
      }
      const h = Math.abs(x[k]-x[j]), w = (d[k+1]-d[j+1])/(x[k]-x[j]);
      return v && w ? 3*(gap+h)/((2*gap+h)/w + (gap+2*h)/v) : 0;
    }
    const t=(x[i]-x[i-1])/gap;
    const predicted=d[i]+t*t*(3-2*t)*(d[i+2]-d[i]) +
      gap*t*(1-t)*((1-t)*slope(-1)-t*slope(1));
    maximum=Math.max(maximum,100*Math.abs(10**((predicted-d[i+1])/gradient)-1));
  }
  return maximum;
}

function validate(values, manifest, seconds) {
  if (values.length !== 212 || !values.every(Number.isFinite))
    throw Error("Incomplete numerical result.");
  const curve = [values[35], ...values.slice(0,35)];
  const bulk = Array.from(values.slice(180,188));
  const stats = Object.fromEntries(manifest.statistics.map((k,i)=>[k,values[196+i]]));
  if (!curve.every((d,i) => d>=0 && (!i || d>=curve[i-1])) ||
      !values.slice(36,187).every(v=>v>=0) || !values.slice(188,196).every(v=>Math.abs(v)<=1e-7) ||
      !(stats.min_concentration >= 0 && stats.min_fraction >= 0 && stats.max_fraction <= 1 &&
        stats.max_proton_residual <= 4e-13 && stats.max_balance <= 1e-7 &&
        stats.max_silver_error <= 1e-12 && stats.max_depletion <= 0.5 &&
        stats.max_curvature <= manifest.tolerance && stats.steps > 0 && stats.steps <= 20000 &&
        stats.discontinuities === seconds/30 && Math.abs(stats.charge) < 1e-9 &&
        Math.abs(stats.ionic_residual) < 1e-6 && stats.ph >= 0 && stats.ph <= 14.5))
    throw Error("Local numerical checks failed.");
  const exposurePct=exposureDefect(curve,manifest.model.logH,manifest.scanGradient);
  const indicator=exposurePct+100*stats.max_curvature*Math.sqrt(stats.steps);
  if (!(indicator>0 && Number.isFinite(indicator))) throw Error("Invalid error indicator.");
  return {curve,bulk,stats,exposurePct,indicator};
}

// If the local relative error is strictly below 1%, then Y < 0.99
// rules out a true white pixel. Monotonicity extends the check through
// the first knot covering every input up to +3 EV. Protect each remaining
// weighted knot too. Intermediate probes are still assessed independently.
function highlightSafe(curve,rule) {
  if (!rule || !Array.isArray(curve) || curve.length!==36 ||
      !Number.isInteger(rule.cover) || rule.cover<1 || rule.cover>=curve.length) return false;
  for(let i=0;i<curve.length;++i) {
    const y=rule.grey*10**((curve[i]-rule.base)/rule.gradient);
    if (!(Number.isFinite(y) && y>0 && (y<.99 || (i>rule.cover && y>1.01)))) return false;
  }
  return true;
}

function screen(result, gate, refined) {
  const limits = refined ? gate.refined : gate.primary;
  const estimatePct = 1.75*Math.max(limits.maxPct,limits.maxRatio*result.indicator);
  const safe = highlightSafe(result.curve,gate.highlights);
  const accepted = safe && estimatePct >= 0 && estimatePct < 1 &&
    result.indicator <= 1.25*limits.maxIndicator &&
    result.stats.max_depletion <= (refined ? 1.1 : 1)*limits.maxConsumption;
  return {estimatePct,accepted,highlightSafe:safe};
}

async function integrate(engine, vector, seconds, refined, active, pause, primaryLimit) {
  const {api,manifest} = engine;
  new Float64Array(api.memory.buffer,api.strip_inputs(),7).set(vector);
  let status=api.strip_begin(seconds,refined ? 1 : 0), events=0;
  while (status===MORE) {
    if (!active()) throw CANCELLED;
    status=api.strip_advance();
    ++events;
    // Max consumption is monotone over accepted steps. Once it exceeds
    // the primary screen, no later event can rescue that trial. Restart
    // the original bath at the finer cap. Never expose a partial result.
    // Numerical audits omit primaryLimit and always run both caps in full.
    if (status===MORE && !refined && primaryLimit!==undefined &&
        api.strip_consumption()>primaryLimit) return null;
    // Yield between agitation periods. No SharedArrayBuffer, timer polling
    // or cross-origin isolation is required for cancellation.
    if (status===MORE && events%2===0) await pause();
  }
  if (!active()) throw CANCELLED;
  if (status) {
    const err=Error(manifest.errors[status] || "Local solve failed");
    err.invalid=status<=4;
    throw err;
  }
  const address=api.strip_result();
  if (!address || events!==seconds/30) throw Error("Interrupted local solve.");
  const values = new Float64Array(api.memory.buffer,address,212).slice();
  return {values,...validate(values,manifest,seconds)};
}

async function resolveRequest(engine,msg) {
  const {id,revision,amounts,seconds}=msg;
  const active=()=>id===latest;
  if (!active()) throw CANCELLED;
  const {manifest,identity,moduleName}=engine;
  const vector=formula(manifest,amounts);
  if (!manifest.model.times.includes(seconds) || !Number.isSafeInteger(revision) || revision<0)
    invalid("Unsupported time or revision.");
  // The identity hashes the complete model, optics, mesh, process, policy,
  // worker and Wasm build. The vector contains every ingredient, even zeros.
  const key=JSON.stringify([identity,moduleName,seconds,vector]);
  const stored=cache.get(key);
  if (stored) {
    const valid=await stamp(stored.record)===stored.checksum;
    if (!active()) throw CANCELLED;
    cache.delete(key);
    if (valid && stored.record.key===key && stored.record.identity===identity &&
        stored.record.moduleName===moduleName) {
      cache.set(key,stored);
      return {kind:"curve",record:stored.record,checksum:stored.checksum,cached:true};
    }
  }
  let whiteRisk=false;
  for (const refined of [false,true]) {
    let result;
    try {
      result=await integrate(engine,vector,seconds,refined,active,yieldToMessages,
        manifest.gate.primary.maxConsumption);
    } catch(err) {
      if (err===CANCELLED || err.invalid || refined) throw err;
      continue;
    }
    if (!active()) throw CANCELLED;
    if (!result) continue;
    const gate=screen(result,manifest.gate,refined);
    if (!gate.accepted) {
      whiteRisk ||= !gate.highlightSafe;
      continue;
    }
    const {curve,bulk,stats,exposurePct,indicator}=result;
    const record={identity,moduleName,key,seconds,curve,bulk,stats,refined,exposurePct,indicator,
      estimatePct:gate.estimatePct,status:"experimental",precision:manifest.model.precision,
      interpolation:manifest.model.interpolation};
    const checksum=await stamp(record);
    if (!active()) throw CANCELLED;
    cache.set(key,{record,checksum});
    if (cache.size>8) cache.delete(cache.keys().next().value);
    return {kind:"curve",record,checksum,cached:false};
  }
  return {kind:"draft",reason:whiteRisk ?
    "Local highlight uncertainty near white. Load a matching desktop curve." :
    "Local uncertainty is too high. Load a matching desktop curve."};
}

self.onmessage=({data:msg})=>{
  if (msg.type==="init" && !boot) {
    boot=initialize(msg);
    boot.then(()=>self.postMessage({kind:"ready"}),()=>self.postMessage({kind:"unavailable"}));
    return;
  }
  if (!Number.isSafeInteger(msg.id) || msg.id<=latest) return;
  latest=msg.id;
  if (msg.type==="clear") cache.clear();
  if (msg.type!=="solve" || !boot) return;
  const start=performance.now();
  const send=payload=>{
    if (msg.id===latest) self.postMessage({...payload,id:msg.id,revision:msg.revision,
      workerMs:performance.now()-start});
  };
  boot.then(engine=>resolveRequest(engine,msg)).then(send,err=>{
    if (err !== CANCELLED) send({kind:err.invalid ? "rejected" : "draft",reason:err.message});
  });
};
