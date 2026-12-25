"""Every optimized half-code decision must match the original forward transform."""

import json
import shutil
import subprocess

import pytest

from darkroom_atlas.mobile.response import TABLE
from darkroom_atlas.readout.scan import SCAN_D_REF, SCAN_G_REF, SCAN_Y_REF

NODE = shutil.which("node")


def replay(body):
    scan = {"grey": SCAN_Y_REF, "density": SCAN_D_REF, "gradient": SCAN_G_REF}
    script = (
        '"use strict";const assert=require("node:assert/strict");\n'
        + f"const scan={json.dumps(scan)},table={TABLE.read_text()},digest='test';\n"
        + TABLE.with_name("tone.js").read_text()
        + """
        // Original per-pixel evaluation with two powers, no inverse thresholds.
        function forward(curve,ev,actual) {
          const density=exposureDensity(curve),base=table.base+scan.density;
          const scale=10/400*2**ev/(.18*65535);
          for(let i=0;i<65536;++i) {
            const d=density(i*scale);
            const y=Math.min(1,scan.grey*10**((d-base)/scan.gradient));
            const code=Math.round(65535*(y<=.0031308?12.92*y:1.055*y**(1/2.4)-.055));
            if(code!==actual[i]) assert.fail([ev,i,code,actual[i]].join(" "));
          }
        }
        """
        + body
    )
    subprocess.run([NODE, "-"], input=script, text=True, check=True, timeout=60)


@pytest.mark.skipif(not NODE, reason="requires Node")
def test_exact_forward_scan_all_ev_settings_and_exposure_knots():
    replay(
        """
        const curves=table.grid.flat(2).concat(Object.values(table.variants).flatMap(x=>x.curves));
        for(const curve of curves) {
          Object.freeze(curve);
          forward(curve,0,lookup(curve,0));
        }
        const a=toneGeometry,b=thresholds;
        for(let i=-30;i<=30;i++) {
          const curve=curves[i+30],ev=i/10;
          forward(curve,ev,cachedLookup(curve,ev));
          assert.equal(thresholds,b);
        }
        assert.notEqual(toneGeometry,a);
        const c=toneGeometry;
        const custom=response({mode:"grid",met:1.863641,hq:5.43,time:2}).curve;
        forward(custom,3,cachedLookup(custom,3));
        assert.equal(toneGeometry,c);
        assert.equal(toneCache.size,4);
        assert.throws(()=>lookup(custom,NaN),/exposure/);
        assert.throws(()=>lookup(custom,3.1),/exposure/);
        assert.throws(()=>lookup(custom.slice().reverse(),0),/reverses/);
        clearTone();
        assert.equal(toneCache.size,0);
        assert.equal(toneGeometry,undefined);
        assert.equal(thresholds,undefined);
        """
    )


@pytest.mark.skipif(not NODE, reason="requires Node")
def test_ties_plateaus_clipping_and_changed_layout():
    replay(
        """
        // Use plateaus of exactly the inverse midpoint density, including
        // values on either side of the sRGB transfer transition and white.
        for(const k of [2650,2651,4096,32768,50000,65534]) {
          const q=(k+.5)/65535,y=q<=.04045?q/12.92:((q+.055)/1.055)**2.4;
          const d=table.base+scan.density+scan.gradient*Math.log10(y/scan.grey);
          if(d<0)continue;
          for(const offset of [-1e-14,0,1e-14]) {
            const flat=new Array(36).fill(d+offset);
            forward(flat,0,lookup(flat,0));
          }
        }
        const curve=table.grid[2][2][1];
        forward(curve,0,lookup(curve,0));
        const initial=thresholds,layout=toneGeometry;
        scan.gradient*=1.018;
        forward(curve,0,lookup(curve,0));
        assert.notEqual(thresholds,initial);
        assert.equal(toneGeometry,layout);
        table.logH[2]+=.001;
        forward(curve,0,lookup(curve,0));
        assert.notEqual(toneGeometry,layout);
        table.logH[3]=table.logH[2];
        assert.throws(()=>lookup(curve,0),/grid/);
        """
    )
