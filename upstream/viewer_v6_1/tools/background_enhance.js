// Display-only enhancement of the archived 8-bit Telea preview.
function quantile(a,q) {
  const stride=Math.max(1,Math.floor(a.length/50000));
  const v=[];for(let i=0;i<a.length;i+=stride)v.push(a[i]);
  v.sort((x,y)=>x-y);
  return v[Math.floor(q*(v.length-1))];
}
function boxAxis(a,w,h,r,vertical) {
  const out=new Float32Array(a.length), n=vertical?h:w, lines=vertical?w:h;
  r=Math.min(Math.max(0,r),n-1);
  const idx=(l,i)=>vertical?i*w+l:l*w+i;
  for(let l=0;l<lines;l++){
    let sum=0;
    for(let i=0;i<=r;i++)sum+=a[idx(l,i)];
    for(let i=0;i<n;i++){
      const lo=Math.max(0,i-r),hi=Math.min(n-1,i+r);
      out[idx(l,i)]=sum/(hi-lo+1);
      if(i-r>=0)sum-=a[idx(l,i-r)];
      if(i+r+1<n)sum+=a[idx(l,i+r+1)];
    }
  }
  return out;
}
function enhanceValues(a,w,h,depthMm,nativeW,mode,gamma) {
  let signal=a;
  if(mode==="layers"){
    const ry=Math.max(1,Math.round(h/depthMm*0.75));
    const rx=Math.max(1,Math.round(w/(nativeW*0.1)*2.5));
    signal=boxAxis(boxAxis(a,w,h,rx,false),w,h,ry,true);
    const trend=boxAxis(signal,w,h,Math.max(1,Math.round(h/depthMm*30)),true);
    signal=signal.map((v,i)=>v-trend[i]);
    // Opposite polarities use the very same contrast scale.
    const scale=Math.max(1,quantile(signal.map(Math.abs),.97));
    return signal.map(v=>Math.round(127.5+127.5*Math.max(-1,Math.min(1,v/scale))));
  }
  const lo=quantile(signal,.02), hi=quantile(signal,.98);
  if(hi<=lo)return a;
  return signal.map(v=>Math.round(255*Math.pow(Math.max(0,Math.min(1,(v-lo)/(hi-lo))),gamma)));
}
let backgroundEnhancedCache=null;
function displayedBackground(id,g,image) {
  const mode=byId("background-mode").value, gamma=Number(byId("background-gamma").value);
  if(mode==="original")return image;
  const key=[id,mode,gamma].join(":");
  if(backgroundEnhancedCache?.key===key)return backgroundEnhancedCache.canvas;
  const canvas=document.createElement("canvas");
  canvas.width=image.naturalWidth;canvas.height=image.naturalHeight;
  const c=canvas.getContext("2d",{willReadFrequently:true});
  c.drawImage(image,0,0);
  const data=c.getImageData(0,0,canvas.width,canvas.height);
  const a=new Float32Array(canvas.width*canvas.height);
  for(let i=0;i<a.length;i++)a[i]=data.data[i*4];
  const enhanced=enhanceValues(a,canvas.width,canvas.height,(g[2]-g[1])*1000,g[3],mode,gamma);
  for(let i=0;i<a.length;i++)data.data[i*4]=data.data[i*4+1]=data.data[i*4+2]=enhanced[i];
  c.putImageData(data,0,0);
  backgroundEnhancedCache={key,canvas};
  return canvas;
}
for(const control of ["background-mode","background-gamma"]){
  byId(control).addEventListener("change",()=>{
    byId("background-gamma").disabled=byId("background-mode").value!=="stretch";
    if(linkedView)drawLinkedSection(linkedView.id,linked.geometry[linkedView.id]);
  });
}
