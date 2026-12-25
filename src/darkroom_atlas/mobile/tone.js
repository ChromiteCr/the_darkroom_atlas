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

// Linear luminance is cached once per photo. 18% gray receives 10 / ISO lux seconds.
// Node zero is the independently modeled unexposed density.
const srgb = new Float64Array(256);
for (let i = 0; i < 256; ++i) {
  const x = i / 255;
  srgb[i] = x <= 0.04045 ? x / 12.92 : ((x + 0.055) / 1.055) ** 2.4;
}
function lookup(curve, ev) {
  validateCurve(curve);
  const result = new Uint16Array(65536), scale = 10 / 400 * 2 ** ev / (0.18 * 65535);
  const first = 10 ** table.logH[0];
  if (65535 * scale > 10 ** table.logH.at(-1)) throw Error("Exposure exceeds the modeled range.");
  const base = table.base + scan.density;
  for (let i = 0; i < result.length; ++i) {
    const h = i * scale;
    const pos = h < first ? h / first : 1 + (Math.log10(h) - table.logH[0]) / 0.15;
    const j = Math.min(Math.floor(pos), 34);
    const d = curve[j] + (curve[j+1] - curve[j]) * (pos - j);
    const y = Math.min(1, scan.grey * 10 ** ((d - base) / scan.gradient));
    result[i] = Math.round(65535 * (y <= 0.0031308 ? 12.92 * y : 1.055 * y ** (1 / 2.4) - 0.055));
  }
  return result;
}


// The exposure raster lives on the photo object. These four 128 KiB lookups
// are independent of frame dimensions because they map scalar luminance only.
// Use every numerical input, including the direct curve for an imported recipe.
const toneCache = new Map();
function cachedLookup(curve, ev) {
  validateCurve(curve);
  if (!Number.isFinite(ev) || Math.abs(ev)>3) throw Error("Invalid exposure.");
  const key = JSON.stringify([digest,scan,curve,ev]);
  let lut = toneCache.get(key);
  if (lut) toneCache.delete(key);
  else lut = lookup(curve,ev);
  toneCache.set(key,lut);
  if (toneCache.size>4) toneCache.delete(toneCache.keys().next().value);
  return lut;
}
