"""Shared contrast curve, independent of scan identity; no scientific data changes."""
import numpy as np
LUMA=np.array([.2126,.7152,.0722],np.float32)
def decode(s):
    s=np.clip(s,0,1)
    return np.where(s<=.04045,s/12.92,((s+.055)/1.055)**2.4)
def encode(x):
    x=np.clip(x,0,1)
    return np.where(x<=.0031308,12.92*x,1.055*x**(1/2.4)-.055)
def gamma_tone(rgb, gamma, anchor=1.0274677276611328, target_dn=80.):
    """Calibrated linear RGB -> float sRGB. Fixed physical anchor and gamma."""
    if not gamma>0 or not anchor>0 or not 0<target_dn<255: raise ValueError('invalid shared tone parameters')
    rgb=np.asarray(rgb,dtype=np.float32)
    y=rgb@LUMA
    p=decode(target_dn/255.)
    # Stable generalized Reinhard: p/(1-p) * (y/anchor)^gamma in odds space.
    z=np.power(np.maximum(y,0)/anchor,gamma)*p/(1-p)
    yd=z/(1+z)
    lin=rgb*np.divide(yd,y,out=np.zeros_like(y),where=y>0)[...,None]
    lin/=np.maximum(1,np.max(lin,axis=-1,keepdims=True))
    return encode(lin)
def from_v4_png(im,gamma,target_dn=80.):
    """Approximate preview based on quantized v4 PNG; cannot undo gamut limiting."""
    lin=decode(np.asarray(im,np.float32)/255.)
    y=lin@LUMA; p=decode(target_dn/255.)
    # Invert original gamma=1 curve in displayed luminance, then apply same pivot.
    q=np.divide(y,1-y,out=np.full_like(y,1e8),where=y<1)
    z=(q/(decode(80/255)/(1-decode(80/255))))**gamma*p/(1-p)
    yd=z/(1+z)
    lin*=np.divide(yd,y,out=np.zeros_like(y),where=y>0)[...,None]
    lin/=np.maximum(1,np.max(lin,axis=-1,keepdims=True))
    return np.rint(encode(lin)*255).astype(np.uint8)
def overlay_flags(srgb,saturated,rejected):
    out=np.rint(np.nan_to_num(srgb,nan=0.)*255).astype(np.uint8)
    out[rejected & ~saturated]=[255,0,255]
    out[saturated]=[255,0,0]
    return out
