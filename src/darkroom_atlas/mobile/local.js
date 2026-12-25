// This broker never chooses a nearby formula and never persists responses.
// All promises, including superseded requests, settle exactly once.
const phoneSolver = (() => {
  const identity = "ATLAS_LOCAL_ID";
  // Avoid allocating one transient array entry per character of the
  // embedded module. The decoded bytes still go through the same hashes.
  function bytes(id) {
    const text = $(id).textContent;
    if (Uint8Array.fromBase64) return Uint8Array.fromBase64(text);
    const binary = atob(text), data = new Uint8Array(binary.length);
    for (let i=0; i<data.length; ++i) data[i] = binary.charCodeAt(i);
    return data;
  }
  const encodeText = value => new TextEncoder().encode(value);
  const build = bytes("atlas-build");
  const manifest = JSON.parse(new TextDecoder().decode(build));
  const failure = "Local solver unavailable. Load a matching desktop curve.";
  let worker, starting, pending, seq=0, generation=0;
  let completed=0, cancelled=0, hits=0, discarded=0;
  async function hash(bytes) {
    const buffer = await crypto.subtle.digest("SHA-256", bytes);
    return Array.from(new Uint8Array(buffer),n=>n.toString(16).padStart(2,"0")).join("");
  }
  function freeze(value) {
    if (value && typeof value==="object") {
      Object.values(value).forEach(freeze);
      Object.freeze(value);
    }
    return value;
  }
  freeze(manifest);

  function finish(payload) {
    const task=pending;
    if (!task) return;
    pending=null;
    clearTimeout(task.timer);
    task.resolve({...payload, revision:task.revision});
  }
  function cancel() {
    if (!pending) return;
    ++cancelled;
    if (worker) worker.postMessage({type:"cancel",id:++seq});
    finish({kind:"cancelled"});
  }
  function close() {
    cancel();
    ++generation;
    if (worker) worker.terminate();
    worker=starting=null;
  }
  function unavailable() {
    finish({kind:"draft",reason:failure});
    close();
  }
  async function receive(data,epoch) {
    if (epoch!==generation) return;
    if (data.kind==="ready") return;
    if (data.kind==="unavailable") return unavailable();
    const task=pending;
    if (!task || data.id!==task.id || data.revision!==task.revision) {
      ++discarded;
      return;
    }
    try {
      if (data.kind==="curve") {
        const r=data.record;
        if (r.key!==task.key || r.moduleName!==task.moduleName || r.identity!==identity ||
            r.seconds!==task.seconds ||
            r.status!=="experimental" || r.interpolation!==table.interpolation ||
            r.precision!==table.precision || !(r.estimatePct>=0 && r.estimatePct<1) ||
            await hash(encodeText(JSON.stringify(r)))!==data.checksum) {
          throw Error("Local response integrity mismatch.");
        }
        validateCurve(r.curve);
        freeze(r);
        if (pending!==task || epoch!==generation) {
          ++discarded;
          return;
        }
        if (data.cached) ++hits;
        ++completed;
      } else if (!["draft","rejected"].includes(data.kind)) {
        throw Error("Unknown solver result.");
      }
      finish(data);
    } catch {
      if (pending===task && epoch===generation) unavailable();
    }
  }
  async function start(epoch) {
    const source=bytes("atlas-worker"), scalar=bytes("atlas-wasm"), simd=bytes("atlas-simd");
    const [actual,script,tableHash,scalarHash,simdHash] = await Promise.all([
      hash(build),hash(source),hash(encodeText($("table").textContent)),hash(scalar),hash(simd)
    ]);
    // A capability fallback is allowed only for a complete, matching build.
    // Never interpret corruption of either module as a feature limitation.
    const rule=manifest.gate?.highlights;
    if (actual!==identity || manifest.version!==2 || manifest.gate?.version!==2 || !rule ||
        rule.grey!==scan.grey || rule.base!==table.base+scan.density || rule.gradient!==scan.gradient ||
        rule.maxExposure!==10/400*2**3/.18 ||
        rule.cover!==1+table.logH.findIndex(x=>10**x>=rule.maxExposure) || rule.cover<1 ||
        script!==manifest.files["worker.js"] ||
        scalarHash!==manifest.files["strip.wasm"] || simdHash!==manifest.files["strip-simd.wasm"] ||
        tableHash!==digest || tableHash!==manifest.files["trix.json"] ||
        manifest.model.solverHash!==table.solverHash || manifest.model.exposureHash!==table.exposureHash ||
        manifest.model.interpolation!==table.interpolation || manifest.scanGradient!==scan.gradient)
      throw Error("Local bundle mismatch.");
    if (epoch!==generation) return;
    const paired=WebAssembly.validate(simd);
    const moduleName=paired ? "strip-simd.wasm" : "strip.wasm";
    const wasm=paired ? simd : scalar;
    const url=URL.createObjectURL(new Blob([source],{type:"text/javascript"}));
    try { worker=new Worker(url,{name:"atlas-strip"}); }
    finally { URL.revokeObjectURL(url); }
    worker.onmessage=({data})=>receive(data,epoch);
    worker.onerror=worker.onmessageerror=()=>{ if (epoch===generation) unavailable(); };
    worker.postMessage({type:"init",identity,build,wasm,moduleName},[wasm.buffer]);
    return moduleName;
  }
  // Verification and compilation only. No formula or response exists yet.
  function prepare() {
    const epoch=generation;
    if (!starting) starting=start(epoch).catch(()=>{
      if (epoch===generation) unavailable();
    });
    return starting;
  }
  function solve(amounts,seconds,revision) {
    cancel();
    const id=++seq, epoch=generation;
    const input={...amounts};
    const vector=manifest.ingredients.map(k=>Object.hasOwn(input,k) ? input[k] : 0);
    return new Promise(resolve=>{
      const timer=setTimeout(()=>{ if (pending?.id===id) unavailable(); },15000);
      pending={id,revision,seconds,resolve,timer};
      prepare().then(moduleName=>{
        if (epoch!==generation || pending?.id!==id) return;
        pending.moduleName=moduleName;
        pending.key=JSON.stringify([identity,moduleName,seconds,vector]);
        worker.postMessage({type:"solve",amounts:input,seconds,revision,id});
      }).catch(()=>{ if (epoch===generation && pending?.id===id) unavailable(); });
    });
  }
  return Object.freeze({
    identity, manifest, solve, cancel, close, prepare,
    clear() {
      cancel();
      if (worker) worker.postMessage({type:"clear",id:++seq});
    },
    diagnostics() { return {completed,cancelled,hits,discarded,active:!!pending}; }
  });
})();
