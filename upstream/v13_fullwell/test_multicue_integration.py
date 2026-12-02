import unittest,tempfile,json,ast
from pathlib import Path
from types import SimpleNamespace
import numpy as np,pandas as pd
from scipy.ndimage import gaussian_filter
from PIL import Image
from joint_layers import search_layers as search_coherent,benchmark,FIELDS
from run_layers_only import job,sha
from coherent_review import build

class Tests(unittest.TestCase):
 def test_coherent_and_edges(self):
    rng=np.random.default_rng(6);h,w=3000,233;y,x=np.indices((h,w));d=y-1500-3.3*(x-(w-1)/2);s=1+gaussian_filter(rng.normal(0,.08,(h,w)),(2,1))-.045*np.exp(-.5*(d/20)**2);v=np.ones_like(s,bool);v[1400:1500,112:117]=False
    rows,_=search_coherent(s,v,.000155,progress=False);a=rows[0];self.assertEqual(a['polarity'],'dark_band');self.assertLess(abs(a['intercept_y_px']-1500),10);self.assertLess(abs(a['angle_image_deg']-np.degrees(np.arctan(3.3))),2);self.assertGreaterEqual(a['score'],3.5)
    self.assertEqual(search_coherent(np.ones_like(s),v,.000155,progress=False)[0],[])
    for z in rows:self.assertGreaterEqual(min(z['y0_px'],z['y1_px'])*.000155,.025);self.assertLess(max(z['y0_px'],z['y1_px'])*.000155,h*.000155-.025)
    print('Synthetic weak tilted dark band detected; constant control returns zero; excluded edges verified')
 def test_actual_layers_function_and_read_only_job(self):
    # Execute the actual integrated layers function without importing the unrelated spectral dependency.
    tree=ast.parse(Path(__file__).with_name('parallel.py').read_text());fn=next(x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name=='layers');ns=dict(np=np,pd=pd,search_coherent=search_coherent,benchmark=benchmark,FIELDS=FIELDS,read=lambda p:json.loads(p.read_text()),write=lambda p,o:p.write_text(json.dumps(o)))
    exec(compile(ast.Module(body=[fn],type_ignores=[]),'parallel.layers','exec'),ns)
    with tempfile.TemporaryDirectory() as t:
        t=Path(t);root=t/'v11';did='HSIUM-TEST';d=root/'shared'/did;d.mkdir(parents=True);o=root/'scans'/did;o.mkdir(parents=True);h,w=1800,160;y,x=np.indices((h,w));s=(1-.1*np.exp(-.5*((y-900-2*(x-79.5))/15)**2)).astype(np.float32);cube=np.stack([s,s,s],axis=-1);sat=np.zeros((h,w),bool);sat[800,80]=True;np.save(d/'calibrated.npy',cube);np.savez(d/'quality.npz',sat=sat);(d/'contract.json').write_text(json.dumps({'layer_band_indices':[0,1,2]}));r=SimpleNamespace(DataID=did,Tube_Section='section-test',r0=50,r1=1850,d0=310.,d1=310.+h*.000155)
        ns['layers'](r,root,o);df=pd.read_csv(o/'tilted_layer_candidates_topbottom.csv');self.assertIn('depth_center_m',df.columns);self.assertTrue((o/'layer_linear_source.npz').exists());np.testing.assert_allclose(df.depth_center_m,r.d0+df.intercept_y_px*.000155)
        dp=pd.DataFrame([dict(DataID=did,RC4_section_id='section-test',image_height_px=h,image_width_px=w,image_depth_top_m=310.,depth_m_per_pixel=.000155)]);dp.to_csv(o/'strict_depth_map_rc3.csv',index=False);Image.fromarray(sat.astype(np.uint8)).save(o/'native_flags.png');im=np.repeat(np.uint8(s*110)[...,None],3,axis=2);im[sat]=[255,0,0];Image.fromarray(im).save(o/'HDR_flags.png');files={str(p.relative_to(root)):sha(p) for p in o.iterdir() if p.is_file()};(o/'complete.json').write_text(json.dumps({'files':files}));
        out=t/'layer_only';res=job(root,out,did);self.assertEqual(res['status'],'OK');p=build(out,[res],'Synthetic integration test only');self.assertIn('data:image/jpeg;base64',p.read_text());self.assertEqual(files,{str(p.relative_to(root)):sha(p) for p in o.iterdir() if p.is_file() and p.name!='complete.json'})
        (o/'layer_linear_source.npz').write_bytes(b'corrupt');self.assertTrue(job(root,t/'changed',did)['status'].startswith('HOLD'))
        print('Actual integrated layers function, layer-only verified replay, report and tampered-source rejection passed')
if __name__=='__main__':unittest.main(verbosity=2)
