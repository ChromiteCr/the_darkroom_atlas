function weights(x) {
  if (!(x >= 0 && x <= 4)) throw Error("This concentration needs a new strip solve.");
  const first = x < 2 ? 0 : 1, w = new Float64Array(5);
  for (let i = first; i < first + 4; ++i) {
    w[i] = 1;
    for (let j = first; j < first + 4; ++j) {
      if (j !== i) w[i] *= (x - j) / (i - j);
    }
  }
  return w;
}

function response(s) {
  if (s.mode !== "grid") {
    const exact = s.mode === "custom" ? s.custom : table.variants[s.mode];
    if (!exact) throw Error("Select a valid curve first.");
    return {amounts: exact.amounts, curve: exact.curves[s.time]};
  }
  const a = weights((s.met - 1.5) * 4), b = weights((s.hq - 4) * 2);
  const curve = new Array(36).fill(0);
  for (let i = 0; i < 5; ++i) {
    for (let j = 0; j < 5; ++j) {
      const d = table.grid[i][j][s.time];
      for (let k = 0; k < curve.length; ++k) curve[k] += a[i] * b[j] * d[k];
    }
  }
  return {
    amounts: {...table.stock, "metol-sulfate": s.met, hydroquinone: s.hq}, curve
  };
}

function validateCurve(curve) {
  if (!Array.isArray(curve) || curve.length !== 36 ||
      !curve.every((d, i) => Number.isFinite(d) && d >= 0 && (!i || d >= curve[i-1]))) {
    throw Error("The exposure curve is missing or reverses. A new solve is needed.");
  }
}

// Shape-preserving cubic Hermite in log10 H, with a separate linear-H
// fog interval. Match the weighted harmonic slopes and one-sided end limits
// of scipy.interpolate.PchipInterpolator. No log of zero or extrapolation.
function pchipShape(curve) {
  validateCurve(curve);
  const x = table.logH, n = x.length;
  if (table.interpolation !== "logH-pchip-linear-fog-v1" || n !== curve.length - 1 ||
      !x.every((v,i) => Number.isFinite(v) && (!i || v > x[i-1]))) {
    throw Error("Unknown interpolation or invalid exposure grid.");
  }
  const width = new Float64Array(n-1), delta = new Float64Array(n-1);
  const slope = new Float64Array(n);
  for (let i=0; i<n-1; ++i) {
    width[i] = x[i+1] - x[i];
    delta[i] = (curve[i+2] - curve[i+1]) / width[i];
  }
  function end(i,j) {
    const d = ((2*width[i]+width[j])*delta[i] - width[i]*delta[j]) /
      (width[i]+width[j]);
    // Secants are nonnegative by construction.
    return Math.max(0,Math.min(3*delta[i],d));
  }
  slope[0] = end(0,1);
  slope[n-1] = end(n-2,n-3);
  for (let i=1; i<n-1; ++i) {
    if (!delta[i-1] || !delta[i]) continue;
    const w1 = 2*width[i]+width[i-1], w2 = width[i]+2*width[i-1];
    slope[i] = (w1+w2) / (w1/delta[i-1]+w2/delta[i]);
  }
  const first = 10 ** x[0], last = 10 ** x[n-1];
  if (!(first > 0 && Number.isFinite(last))) throw Error("Invalid exposure grid.");
  return {x,n,first,last,width,slope};
}

function cubic(a,b,t,width,left,right) {
  return a + t*t*(3-2*t)*(b-a) + width*t*(1-t)*((1-t)*left-t*right);
}

function exposureDensity(curve) {
  const {x,n,first,last,width,slope}=pchipShape(curve);
  let j = 0; // Usually a sorted LUT sweep. Also support queries in any order.
  return h => {
    if (!Number.isFinite(h) || h<0 || h>last) throw Error("Exposure exceeds the modeled range.");
    if (h < first) return curve[0] + h/first * (curve[1]-curve[0]);
    const u = Math.log10(h);
    while (j+2<n && u>x[j+1]) ++j;
    while (j && u<x[j]) --j;
    const a = curve[j+1], b = curve[j+2], w = width[j];
    const t = Math.min(1,Math.max(0,(u-x[j])/w));
    return cubic(a,b,t,w,slope[j],slope[j+1]);
  };
}

// Linear luminance is cached once per photo. 18% gray receives 10 / ISO lux seconds.
// Node zero is the independently modeled unexposed density.
const srgb = new Float64Array(256);
for (let i = 0; i < 256; ++i) {
  const x = i / 255;
  srgb[i] = x <= 0.04045 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4;
}

// Cache the one current exposure geometry, never a curve approximation.
// Cell zero spans fog to the first exposure in linear H. The rest carry
// the fractional log-H position between consecutive positive exposures.
let toneGeometry, thresholds;
function exposureLayout(shape,ev) {
  const {x,n,first,last,width} = shape;
  const key = JSON.stringify([table.interpolation,x,ev]);
  if (toneGeometry?.key === key) return toneGeometry;
  const scale = 10 / 400 * 2 ** ev / (0.18 * 65535);
  if (!(scale>0 && 65535*scale<=last)) throw Error("Exposure exceeds the modeled range.");
  const cell = new Uint8Array(65536), t = new Float64Array(65536);
  let j = 0;
  for (let i=0; i<65536; ++i) {
    const h = i*scale;
    if (h<first) { t[i]=h/first; continue; }
    const u = Math.log10(h);
    while (j+2<n && u>x[j+1]) ++j;
    cell[i] = j+1;
    t[i] = Math.min(1,Math.max(0,(u-x[j])/width[j]));
  }
  toneGeometry = {key,cell,t};
  return toneGeometry;
}

// Invert the scan and sRGB transfer once at every half-code transition.
// A monotone density sweep crosses each boundary at most once.
function codeBoundaries() {
  const base = table.base + scan.density;
  const key = JSON.stringify([table.base,scan]);
  if (thresholds?.key === key) return thresholds;
  if (!Number.isFinite(base) || !(scan.grey>0 && scan.gradient>0) ||
      !Number.isFinite(scan.grey) || !Number.isFinite(scan.gradient))
    throw Error("Invalid scan transform.");
  const bounds = new Float64Array(65535);
  for (let i=0; i<bounds.length; ++i) {
    const v = (i+.5)/65535;
    const y = v<=.04045 ? v/12.92 : ((v+.055)/1.055)**2.4;
    bounds[i] = base + scan.gradient*Math.log10(y/scan.grey);
  }
  thresholds = {key,bounds,base};
  return thresholds;
}

function lookup(curve,ev) {
  if (!Number.isFinite(ev) || Math.abs(ev)>3) throw Error("Invalid exposure.");
  const shape = pchipShape(curve), {width,slope} = shape;
  const {cell,t} = exposureLayout(shape,ev);
  const {bounds,base} = codeBoundaries();
  const a = Float64Array.from(curve), lut = new Uint16Array(65536);
  let k = 0;
  for (let i=0; i<lut.length; ++i) {
    const j = cell[i];
    const d = j ? cubic(a[j],a[j+1],t[i],width[j-1],slope[j-1],slope[j]) :
      a[0]+t[i]*(a[1]-a[0]);
    if (!Number.isFinite(d)) throw Error("Invalid interpolated density.");
    while (k<65535 && d>=bounds[k]) ++k;
    // The inverse and forward transfer can round differently at a tie.
    // Near either boundary use the original forward transform, including
    // its exact order of operations and clipping decision.
    if ((k && d-bounds[k-1]<1e-12) || (k<65535 && bounds[k]-d<1e-12)) {
      const y = Math.min(1,scan.grey*10**((d-base)/scan.gradient));
      lut[i] = Math.round(65535*(y<=.0031308 ? 12.92*y : 1.055*y**(1/2.4)-.055));
    } else lut[i] = k;
  }
  return lut;
}

// The exposure raster lives on the photo object. These four 128 KiB lookups
// are independent of frame dimensions because they map scalar luminance only.
// Use every numerical input, including the direct curve for an imported recipe.
const toneCache = new Map();
function clearTone() {
  toneCache.clear();
  toneGeometry = thresholds = undefined;
}
function cachedLookup(curve, ev) {
  validateCurve(curve);
  if (!Number.isFinite(ev) || Math.abs(ev)>3) throw Error("Invalid exposure.");
  const key = JSON.stringify([digest,table.interpolation,scan,curve,ev]);
  let lut = toneCache.get(key);
  if (lut) toneCache.delete(key);
  else lut = lookup(curve,ev);
  toneCache.set(key,lut);
  if (toneCache.size>4) toneCache.delete(toneCache.keys().next().value);
  return lut;
}
