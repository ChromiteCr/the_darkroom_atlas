// This broker never chooses a nearby formula and never persists responses.
// All promises, including superseded requests, settle exactly once.
const phoneSolver = (() => {
  const identity = "ATLAS_LOCAL_ID";
  const bytes = id => Uint8Array.from(atob($(id).textContent), ch=>ch.charCodeAt(0));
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
        if (r.key!==task.key || r.identity!==identity || r.seconds!==task.seconds ||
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
    const source=bytes("atlas-worker"), wasm=bytes("atlas-wasm");
    const [actual,script,tableHash] = await Promise.all([
      hash(build),hash(source),hash(encodeText($("table").textContent))
    ]);
    if (actual!==identity || script!==manifest.files["worker.js"] ||
        tableHash!==digest || tableHash!==manifest.files["trix.json"] ||
        manifest.model.solverHash!==table.solverHash || manifest.model.exposureHash!==table.exposureHash ||
        manifest.model.interpolation!==table.interpolation || manifest.scanGradient!==scan.gradient)
      throw Error("Local bundle mismatch.");
    if (epoch!==generation) return;
    const url=URL.createObjectURL(new Blob([source],{type:"text/javascript"}));
    try { worker=new Worker(url,{name:"atlas-strip"}); }
    finally { URL.revokeObjectURL(url); }
    worker.onmessage=({data})=>receive(data,epoch);
    worker.onerror=worker.onmessageerror=()=>{ if (epoch===generation) unavailable(); };
    worker.postMessage({type:"init",identity,build,wasm},[wasm.buffer]);
  }
  function solve(amounts,seconds,revision) {
    cancel();
    const id=++seq, epoch=generation;
    const input={...amounts};
    const key=JSON.stringify([identity,seconds,
      manifest.ingredients.map(k=>Object.hasOwn(input,k) ? input[k] : 0)]);
    return new Promise(resolve=>{
      const timer=setTimeout(()=>{ if (pending?.id===id) unavailable(); },15000);
      pending={id,revision,seconds,resolve,key,timer};
      if (!starting) starting=start(epoch);
      starting.then(()=>{
        if (epoch===generation && pending?.id===id)
          worker.postMessage({type:"solve",amounts:input,seconds,revision,id});
      }).catch(()=>{ if (epoch===generation) unavailable(); });
    });
  }
  return Object.freeze({
    identity, manifest, solve, cancel, close,
    clear() {
      cancel();
      if (worker) worker.postMessage({type:"clear",id:++seq});
    },
    diagnostics() { return {completed,cancelled,hits,discarded,active:!!pending}; }
  });
})();
