"""ALHIC-2501 RC4 metadata/coordinate contract; no silent corrections."""
from __future__ import annotations
import math
from dataclasses import dataclass

@dataclass(frozen=True)
class Geometry:
    dataid: str
    d0: float
    d1: float
    y0: float
    y1: float
    rt: int
    rb: int
    xl: int
    xr: int
    @classmethod
    def from_audit(cls, row):
        def f(col): return float(row[col])
        def i(col):
            x=f(col)
            if not math.isfinite(x) or x != int(x): raise ValueError('Noninteger coordinate: '+col)
            return int(x)
        if str(row['Geometry snapshot']) != 'GEOMETRY_PASS':
            raise ValueError(f"Geometry blocked: {row['DataID']} {row['Geometry snapshot']}")
        obj=cls(str(row['DataID']), f('TopDepth (m)'), f('BottomDepth (m)'),
                f('Physical Ytop (px)'), f('Physical Ybottom (px)'),
                i('ROI Ytop (px)'), i('ROI Ybottom (px)'),
                i('ROI Xleft (px)'), i('ROI Xright (px)'))
        obj.validate()
        return obj
    def validate(self):
        if not (math.isfinite(self.d0) and math.isfinite(self.d1) and self.d1>self.d0
                and self.y1>self.y0 and self.y0<=self.rt<self.rb<=self.y1
                and 0<=self.xl<self.xr):
            raise ValueError('ROI outside physical endpoints or invalid coordinates '+self.dataid)
    @property
    def scale_m_px(self): return (self.d1-self.d0)/(self.y1-self.y0)
    @property
    def roi_height(self): return self.rb-self.rt
    @property
    def roi_width(self): return self.xr-self.xl
    def depth_from_original_row(self, y): return self.d0+(y-self.y0)*self.scale_m_px
    def depth_from_crop_row(self, k):
        if not 0<=k<self.roi_height: raise ValueError('Crop row outside PxDimensions')
        return self.depth_from_original_row(self.rt+k)
    def roi_depth_bounds(self): return self.depth_from_original_row(self.rt),self.depth_from_original_row(self.rb)
    def roi_tuple(self): return (self.rt,self.rb,self.xl,self.xr)


def is_topbottom(row):
    return float(row['TopLight'])>0 and float(row['BottomLight'])>0
