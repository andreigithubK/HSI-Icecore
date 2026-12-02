"""Reuse the archived RC3 automatic AOI algorithm on real full-frame ENVI DN."""
import base64
import html
import json
import sys
from pathlib import Path

def detector(engine,qa_dir):
    engine=Path(engine).resolve()
    sys.path.insert(0,str(engine))
    from hsi_bubble_detector_rc3.core_aoi_detector_rc3 import (
        CoreAOIConfig, detect_core_aoi_from_cube, save_core_aoi_qa)
    from hsi_bubble_detector_rc3.hsi_bubble_detector_core_rc3 import BottomDetectorConfig, choose_bands
    import numpy as np
    import spectral
    spectral.settings.envi_support_nonlowercase_params=True
    qa_dir=Path(qa_dir)
    def detect(scan,stem,did):
        im=spectral.open_image(str(scan/"capture"/(stem+".hdr")))
        sys.path.insert(0,str(engine.parent))
        from render_gamma_pilot import wavelengths_nm
        w=wavelengths_nm(im)
        # Same RC3 selected bands; avoid loading the full 224-band cube.
        if float(getattr(im,"scale_factor",1))!=1:raise ValueError("Nonunit ENVI scale")
        cfg=BottomDetectorConfig()
        bands=choose_bands(np.empty((0,0,im.shape[2])),w,cfg)
        mm=im.open_memmap(interleave="bip",writable=False)
        cube=np.empty((*im.shape[:2],len(bands)),dtype=np.float32)
        for start in range(0,im.shape[0],64):
            cube[start:start+64]=mm[start:start+64,:,bands]
        cube[~np.isfinite(cube)]=np.nan
        # selected spectral bands are exactly the RC3 broadband band inventory
        bounds,mask,src,info=detect_core_aoi_from_cube(cube,w[bands],cfg,CoreAOIConfig(mode="auto"))
        info["aoi_selected_band_indices"]=bands.tolist()
        del cube
        qa_dir.mkdir(parents=True,exist_ok=True)
        png=qa_dir/(did+".png")
        save_core_aoi_qa(src,mask,info,png)
        (qa_dir/(did+".json")).write_text(json.dumps(info,indent=2,default=str)+"\n")
        if info.get("status")!="ok":
            raise ValueError("Automatic ROI failed; measured QA retained, no full-frame fallback")
        candidate=tuple(int(x) for v in bounds for x in v.split(":"))
        return candidate,str(png)
    return detect

def write_review(plan,out):
    """Embed only measured QA files generated during this run."""
    cards=[]
    for row in plan:
        path=row.get("roi_qa")
        if not path or not Path(path).is_file():continue
        data=base64.b64encode(Path(path).read_bytes()).decode()
        desc=html.escape(str(row.get("DataID"))+" · "+str(row.get("status"))+" · "+str(row.get("auto_roi_candidate")))
        anchor=html.escape("Physical Y markers: "+str(row.get("RC4_physical_y0",row.get("Ytop_X","missing")))+" / "+str(row.get("RC4_physical_y1",row.get("Ybottom_X","missing"))))
        cards.append(f'<section><h2>{desc}</h2><p>{anchor}</p><p>{html.escape(row.get("reason",""))}</p><img alt="Measured HSI broadband source with automatic ROI overlay" src="data:image/png;base64,{data}"></section>')
    if cards:
        Path(out).write_text('<!doctype html><meta charset="utf-8"><title>Measured ROI review</title><style>body{font:16px system-ui;max-width:1000px;margin:auto}section{border-top:1px solid #aaa;padding:1em}img{max-width:100%;max-height:1000px}</style><h1>RC3 automatic ROI · measured review</h1><p>Red rectangle: detected ROI. Review before science processing; no full-frame fallback.</p>'+''.join(cards))
