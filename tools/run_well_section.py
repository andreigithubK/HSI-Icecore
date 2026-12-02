#!/usr/bin/env python3
"""General-well calibrated section runner. Requires independently reviewed calibration inputs."""
import argparse,csv,hashlib,json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from rc4_general.planner import prepare,load_metadata,number

def sha(p):return hashlib.file_digest(Path(p).open("rb"),"sha256").hexdigest()
def replace_once(p,old,new):
    s=p.read_text()
    if s.count(old)!=1:raise RuntimeError("Unexpected upstream source "+str(p))
    p.write_text(s.replace(old,new))
def stage(source,dest):
    subprocess.run(["sha256sum","-c","package.sha256"],cwd=source,check=True,stdout=subprocess.DEVNULL)
    shutil.copytree(source,dest,ignore=shutil.ignore_patterns("__pycache__"))
    # Only generic identity and benchmark-specific checks change.
    replace_once(dest/"science.py","sample=root/'ALHIC-2501'/did","sample=root/r.CoreDir/did")
    replace_once(dest/"science.py","if did=='HSIUM-2216' and sat.sum()!=12488:",
                 "if r.CoreID=='ALHIC-2501' and did=='HSIUM-2216' and sat.sum()!=12488:")
    replace_once(dest/"parallel.py","if did=='HSIUM-2216' and sat.sum()!=12488:",
                 "if r.CoreID=='ALHIC-2501' and did=='HSIUM-2216' and sat.sum()!=12488:")
    p=dest/"src/rc4_native_rerun.py"
    replace_once(p,"def inspect_outputs(root,did,geometry,require_marker=True):\n    sample=root/'ALHIC-2501'/did",
                 "def inspect_outputs(root,did,geometry,require_marker=True,core_dir='ALHIC-2501'):\n    sample=root/core_dir/did")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config",type=Path,required=True)
    p.add_argument("--scan",required=True)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--execute",action="store_true")
    a=p.parse_args();cfg=json.loads(a.config.read_text());cal=cfg["calibration"]
    def absolute(v):
        if not Path(v).expanduser().is_absolute():p.error("Inputs must be absolute")
        return Path(v).expanduser().resolve()
    root=absolute(cfg["hsi_root"]);meta=absolute(cfg["metadata"]);out=a.out.resolve()
    basefile=absolute(cal["standards"]);coeffdir=absolute(cal["coefficients_dir"])
    noisefile=absolute(cal["noise_params"]);template=absolute(cal["native_config"])
    source=ROOT/"upstream/v13_fullwell"
    for x in (root,meta,basefile,coeffdir,noisefile,template,source):
        if not x.exists():p.error("Missing input: "+str(x))
        if out==x or out in x.parents or x in out.parents:p.error("Output overlaps input: "+str(x))
    if out.exists():p.error("Output already exists")
    rows=load_metadata(meta)
    plan=prepare(rows,cfg["well_id"],root,cfg.get("selection"),True,"metadata")
    rows=[r for r in plan if r.get("DataID")==a.scan]
    if len(rows)!=1 or rows[0]["status"]!="READY":p.error("Scan not READY: use approved explicit PxDimensions and strict depth markers")
    row=rows[0];coefpath=coeffdir/a.scan/"coefficients.csv"
    if not coefpath.is_file():p.error("Missing measured per-scan calibration coefficients")
    pitch=number(cfg["pixel_size_um"],"pixel_size_um")
    if pitch<=0:p.error("Pixel pitch must be positive")
    # No implicit calibration from the ALHIC-2501 benchmark.
    import pandas as pd,numpy as np
    base=pd.read_csv(basefile).sort_values("band")
    coef=pd.read_csv(coefpath).sort_values("band")
    if "DataID" not in coef or set(coef.DataID.astype(str))!={a.scan}:p.error("Coefficient scan identity differs")
    if len(base)!=224 or len(coef)!=224:p.error("Expected measured 224-band calibration")
    if not np.array_equal(base.band.to_numpy(),coef.band.to_numpy()) or not np.allclose(base.wavelength_nm,coef.wavelength_nm,rtol=0,atol=1e-8):p.error("Calibration grid mismatch")
    native=json.loads(template.read_text())
    for k in ("detector","profile","shape"):
        if not isinstance(native.get(k),dict):p.error("Missing native settings: "+k)
    if float(native["detector"].get("threshold_mad",-1))!=.7:p.error("Expected RC4 MAD 0.70")
    print("[GENERAL WELL PREFLIGHT]",cfg["well_id"],a.scan,"READY",flush=True)
    if not a.execute:return 0
    out.mkdir(parents=True)
    (out/"provenance.json").write_text(json.dumps({"scan":a.scan,"well":cfg["well_id"],"metadata_sha256":sha(meta),"standards_sha256":sha(basefile),"coefficients_sha256":sha(coefpath),"noise_sha256":sha(noisefile),"native_template_sha256":sha(template)},indent=2))
    os.environ.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",NUMEXPR_NUM_THREADS="1",MPLBACKEND="Agg")
    with tempfile.TemporaryDirectory(prefix="rc4-general-") as t:
        code=Path(t)/"v13";stage(source,code);sys.path.insert(0,str(code))
        import parallel as engine
        import science
        r=SimpleNamespace(**row)
        cfgpath=out/"native_config.json";metapath=out/"metadata.csv"
        pd.DataFrame([dict(row,DataDir=str(root),DirName=r.DirName)]).to_csv(metapath,index=False)
        child={k:native[k] for k in ("detector","shape","profile")}
        child.update(metadata_csv=str(metapath),output_root=str(out/r.CoreDir),hsi_root=str(root),python=sys.executable,
                     core_id=r.CoreID,core_dir=r.CoreDir,allow_bottom_aligned_fallback=False)
        det=child["detector"]
        for k in ("roi_rows","roi_cols","reference_data_id","no_metadata_roi"):det.pop(k,None)
        det.update(pixel_size_um=pitch,core_aoi_mode="metadata",no_core_mask_auto=True,allow_core_aoi_full_frame_fallback=False,reference_select="current")
        child["profile"].update(window_m=.01,step_m=.005);child["shape"]["coord_mode"]="image"
        engine.write(cfgpath,child)
        panel=out/"panels"/a.scan;panel.mkdir(parents=True);shutil.copy2(coefpath,panel/"coefficients.csv")
        engine.prepare_cube(r,base,coef,out)
        geom=engine.Geometry(a.scan,float(row["TopDepth"]),float(row["BottomDepth"]),r.RC4_physical_y0,r.RC4_physical_y1,r.r0,r.r1,r.c0,r.c1)
        geom.validate()
        env=engine.native.native_roi_environment(os.environ.copy(),geom);env["RC4_V11_SHARED"]=str(out/"shared"/a.scan)
        cmd=[sys.executable,str(code/"engine/run_new_core_workflow_rc3.py"),"--config",str(cfgpath),"--dataid",a.scan,"--noise-params-json",str(noisefile),"--allow-manual-detector-window","--skip-overview","--skip-preview"]
        with (out/"native.log").open("w") as log:subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        hashes=engine.native.inspect_outputs(out,a.scan,geom,require_marker=False,core_dir=r.CoreDir)
        marker=out/r.CoreDir/a.scan/"logs/.rc3_done";marker.write_text("General RC4 native outputs verified\n");hashes[marker.name]=sha(marker)
        engine.write(out/"_batch/rc4/scan_states"/(a.scan+".json"),dict(status="completed",fingerprint=dict(geometry=list(geom.roi_tuple())),products_sha256=hashes))
        product=out/"scans"/a.scan;product.mkdir(parents=True)
        science.copy_bubbles(r,out,product)
        science.run_scan(r,base,coef,out,product)
        # Search measured linear layer signal, not ALHIC-specific guided benchmark.
        from joint_layers import search_layers,FIELDS
        shared=out/"shared"/a.scan;cube=np.load(shared/"calibrated.npy",mmap_mode="r")
        q=np.load(shared/"quality.npz");sat=q["sat"];indices=json.loads((shared/"contract.json").read_text())["layer_band_indices"]
        lum=np.empty(cube.shape[:2],np.float32);valid=np.empty(cube.shape[:2],bool)
        for i in range(0,len(cube),128):
            block=np.asarray(cube[i:i+128,...,indices]);valid[i:i+128]=np.isfinite(block).all(-1)&~sat[i:i+128];lum[i:i+128]=block.mean(-1)
        step=(r.d1-r.d0)/(r.r1-r.r0);records,lc=search_layers(lum,valid,step)
        layers=pd.DataFrame(records,columns=FIELDS);layers["DataID"]=a.scan;layers["section"]=r.Tube_Section
        layers["depth_center_m"]=r.d0+layers.intercept_y_px*step
        layers.to_csv(product/"tilted_layer_candidates_topbottom.csv",index=False)
        engine.write(product/"layer_config.json",lc)
        # Actual measured image and native tables are retained for QA.
        import base64,html
        from PIL import Image
        import io
        with Image.open(product/"HDR.png") as img:
            img.thumbnail((430,3600));buf=io.BytesIO();img.convert("RGB").save(buf,format="JPEG",quality=90)
        enc=base64.b64encode(buf.getvalue()).decode()
        (out/"measured_section.html").write_text(f'<!doctype html><meta charset="utf-8"><title>RC4 measured section</title><h1>{html.escape(r.CoreID)} · {html.escape(a.scan)}</h1><p>Calibrated measured HDR; depth {r.d0:.6f}–{r.d1:.6f} m. Provisional general-well integration.</p><img alt="Measured hyperspectral HDR section" src="data:image/jpeg;base64,{enc}">')
        engine.write(out/"complete.json",dict(status="COMPLETE_REVIEW_REQUIRED",well=r.CoreID,scan=a.scan))
    return 0
if __name__=="__main__":raise SystemExit(main())
