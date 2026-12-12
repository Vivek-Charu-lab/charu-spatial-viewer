export function extent(xy, rows) {
  let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity;
  for(let i=0;i<xy.length/2;i++){
    if(rows && !rows[i]) continue;
    const x=xy[2*i],y=xy[2*i+1];
    if(!Number.isFinite(x)||!Number.isFinite(y))continue;
    x0=Math.min(x0,x);x1=Math.max(x1,x);y0=Math.min(y0,y);y1=Math.max(y1,y);
  }
  return Number.isFinite(x0)?[x0,y0,x1,y1]:[0,0,1,1];
}
export function inside(x,y,p){
  let hit=false;
  for(let i=0,j=p.length-1;i<p.length;j=i++){
    const [a,b]=p[i],[c,d]=p[j];
    if((b>y)!==(d>y)&&x<(c-a)*(y-b)/(d-b)+a)hit=!hit;
  }
  return hit;
}
export function contains(ring,x,y){
  let hit=false;
  for(let i=0,j=ring.length-2;i<ring.length;j=i,i+=2){
    const a=ring[i],b=ring[i+1],c=ring[j],d=ring[j+1];
    if((b>y)!==(d>y)&&x<(c-a)*(y-b)/(d-b)+a)hit=!hit;
  }
  return hit;
}
// A redraw under this many milliseconds keeps up with the pointer.
const SMOOTH=24;
export class Pane{
  constructor(id,paint,select){
    this.canvas=document.querySelector('#'+id+'Plot canvas');this.id=id;this.paint=paint;this.select=select;this.box=[0,0,1,1];this.mode='Pan';this.scale=1;this.center=[0,0];
    const bar=document.querySelector('[data-panel="'+id+'"]');
    for(const name of ['Pan','Lasso','Fit','−','+']){
      const b=document.createElement('button');b.textContent=name;b.setAttribute('aria-label',name==='+'?'Zoom in':name==='−'?'Zoom out':name);
      if(name==='Pan')b.className='active';
      b.onclick=()=>{if(name==='Fit')this.fit();else if(name==='+'||name==='−')this.zoom(name==='+'?1.4:1/1.4);else{this.mode=name;bar.querySelectorAll('button').forEach(el=>el.classList.toggle('active',el===b));this.canvas.style.cursor=name==='Pan'?'grab':'crosshair'}};bar.append(b);
    }
    const c=this.canvas, point=e=>{const r=c.parentElement.getBoundingClientRect();return [e.clientX-r.left,e.clientY-r.top]};
    c.onpointerdown=e=>{c.setPointerCapture(e.pointerId);this.last=point(e);this.path=this.mode==='Lasso'?[this.last]:null};
    c.onpointermove=e=>{if(!this.last)return;const p=point(e);if(this.path)this.path.push(p);else{this.beginMotion();this.center[0]-=(p[0]-this.last[0])/this.scale;this.center[1]-=(p[1]-this.last[1])/this.scale*this.sign}this.last=p;this.refresh()};
    c.onpointerup=()=>{if(this.path?.length>2)this.select(this.path.map(p=>this.world(p)));this.path=this.last=null;this.endMotion()};
    c.onpointercancel=()=>{this.path=this.last=null;this.endMotion()};
    c.addEventListener('wheel',e=>{e.preventDefault();this.zoom(Math.exp(Math.max(-1,Math.min(1,-e.deltaY*.003))),point(e))},{passive:false});
    this.sign=id==='embedding'?-1:1;
    new ResizeObserver(()=>{
      if(!c.clientWidth||!c.clientHeight)return;
      const zoom=this.base?this.scale/this.base:1, center=this.center;
      this.fit();this.scale*=zoom;this.center=center;
    }).observe(c);
  }
  world([x,y]){return [this.center[0]+(x-this.canvas.clientWidth/2)/this.scale,this.center[1]+(y-this.canvas.clientHeight/2)/this.scale*this.sign]}
  // Cheap views are redrawn on every frame while moving, at screen (not retina) density when the
  // full drawing is costly. Views that are still too slow follow the pointer as a stretched copy
  // of the last drawing and are redrawn a few times a second. A sharp redraw follows when motion ends.
  beginMotion(){
    if(!this.moving){this.moving=true;this.motionCost=this.heavy?this.cost/3:this.cost||0}
    clearTimeout(this.settle);this.settle=setTimeout(()=>this.endMotion(),180);
  }
  endMotion(){clearTimeout(this.settle);const was=this.moving||this.preview;this.moving=false;this.preview=null;if(was)this.refresh()}
  zoom(f,p){this.beginMotion();const before=p&&this.world(p);this.scale=Math.min(this.base*500,Math.max(this.base*.25,this.scale*f));if(p){const after=this.world(p);this.center[0]+=before[0]-after[0];this.center[1]+=before[1]-after[1]}this.refresh()}
  fit(box=this.box){this.preview=null;this.box=box;const [a,b,c,d]=box;this.center=[(a+c)/2,(b+d)/2];this.scale=this.base=.91*Math.min(this.canvas.clientWidth/Math.max(c-a,1e-6),this.canvas.clientHeight/Math.max(d-b,1e-6));this.refresh()}
  paintNow(){cancelAnimationFrame(this.frame);this.frame=0;this.render()}
  refresh(){if(!this.frame)this.frame=requestAnimationFrame(()=>{this.frame=0;this.render()})}
  render(){const c=this.canvas,w=c.clientWidth,h=c.clientHeight,full=Math.min(devicePixelRatio||1,2),r=this.moving&&this.heavy?1:full;if(!w||!h)return;
    if(this.moving&&this.motionCost>SMOOTH){
      const old=this.preview;
      if(old&&performance.now()-this.painted<Math.max(120,3*this.motionCost)){
        const ratio=this.scale/old.scale;
        const x=w/2*(1-ratio)+(old.center[0]-this.center[0])*this.scale;
        const y=h/2*(1-ratio)+(old.center[1]-this.center[1])*this.scale*this.sign;
        c.style.transformOrigin='0 0';c.style.transform='translate('+x+'px,'+y+'px) scale('+ratio+')';return;
      }
      this.preview={center:[...this.center],scale:this.scale};
    }else this.preview=null;
    const began=performance.now();
    c.style.transform='';
    if(c.width!==Math.round(w*r)||c.height!==Math.round(h*r)){c.width=Math.round(w*r);c.height=Math.round(h*r)}
    const ctx=c.getContext('2d');ctx.setTransform(r,0,0,r,0,0);ctx.clearRect(0,0,w,h);
    ctx.save();ctx.translate(w/2,h/2);ctx.scale(this.scale,this.scale*this.sign);ctx.translate(-this.center[0],-this.center[1]);const [x0,y0]=this.world([0,0]),[x1,y1]=this.world([w,h]);
    this.paint(ctx,this.scale,[x0,Math.min(y0,y1),x1,Math.max(y0,y1)]);ctx.restore();this.overlay?.(ctx,w,h);this.painted=performance.now();const cost=this.painted-began;if(this.moving)this.motionCost=cost;else{this.cost=cost;this.heavy=full>1&&cost>SMOOTH}c.dataset.r=r;c.dataset.ms=cost.toFixed(1);
    if(this.path?.length){ctx.beginPath();this.path.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.closePath();ctx.fillStyle='#30745c26';ctx.strokeStyle='#245f4c';ctx.fill();ctx.stroke()}
  }
}

// Bin cell centers once per coordinate array so hover queries stay local.
export function pointPicker(coords){
  const [left,top,right,bottom]=extent(coords);
  const step=Math.max(right-left,bottom-top,1)/256;
  const bins=new Map();
  for(let i=0;i<coords.length/2;i++){
    const x=coords[i*2],y=coords[i*2+1];
    if(!Number.isFinite(x)||!Number.isFinite(y))continue;
    const key=Math.floor((x-left)/step)+512*Math.floor((y-top)/step);
    if(!bins.has(key))bins.set(key,[]);
    bins.get(key).push(i);
  }
  return (x,y,r,mask,spatial,region)=>{
    let best=-1,distance=r*r,selected=false;
    const column=v=>Math.floor((v-left)/step),row=v=>Math.floor((v-top)/step);
    for(let j=Math.max(0,row(y-r));j<=Math.min(256,row(y+r));j++)
      for(let k=Math.max(0,column(x-r));k<=Math.min(256,column(x+r));k++)
        for(const i of bins.get(k+j*512)||[]){
          if(spatial&&(!mask[i]||region&&!region[i]))continue;
          const d=(x-coords[2*i])**2+(y-coords[2*i+1])**2;
          if(d>r*r||selected&&!mask[i])continue;
          if(d<=distance||mask[i]&&!selected){best=i;selected=!!mask[i];distance=d}
        }
    return best;
  };
}

export function drawLabels(ctx,groups,pane,w,h,dark=false){
  const placed=[];
  ctx.save();ctx.font='600 15px "Source Sans",sans-serif';ctx.textAlign='center';ctx.textBaseline='middle';
  for(const group of groups){
    const ax=w/2+(group.x-pane.center[0])*pane.scale,ay=h/2-(group.y-pane.center[1])*pane.scale;
    if(ax<0||ax>w||ay<0||ay>h)continue;
    const width=ctx.measureText(group.name).width+12,height=23;
    for(let i=0;i<100;i++){
      const radius=7*Math.sqrt(i),angle=i*2.4;
      const x=ax+radius*Math.cos(angle),y=ay+radius*Math.sin(angle);
      const box=[x-width/2,y-height/2,x+width/2,y+height/2];
      if(box[0]<1||box[1]<1||box[2]>w-1||box[3]>h-1)continue;
      if(placed.some(b=>box[0]<b[2]+3&&box[2]>b[0]-3&&box[1]<b[3]+2&&box[3]>b[1]-2))continue;
      if(radius>12){ctx.beginPath();ctx.moveTo(ax,ay);ctx.lineTo(x,y);ctx.strokeStyle=dark?'#a9b8b1':'#56645e';ctx.lineWidth=1;ctx.stroke()}
      ctx.lineWidth=4;ctx.lineJoin='round';ctx.strokeStyle=dark?'#0e1518':'white';ctx.strokeText(group.name,x,y);
      ctx.fillStyle=dark?'#f1f4ef':'#1d3531';ctx.fillText(group.name,x,y);placed.push(box);break;
    }
    if(placed.length>=Math.min(100,w*h/900))break;
  }
  ctx.restore();
}

// The pixel value of a CSS colour, remembered so each colour is resolved once.
const inkPalette=new Map();let inkPen=null;
export function inkValue(css){
  let value=inkPalette.get(css);
  if(value===undefined){
    if(!inkPen){const swatch=document.createElement('canvas');swatch.width=swatch.height=1;inkPen=swatch.getContext('2d',{willReadFrequently:true})}
    inkPen.clearRect(0,0,1,1);inkPen.fillStyle=css;inkPen.fillRect(0,0,1,1);
    value=new Uint32Array(inkPen.getImageData(0,0,1,1).data.buffer)[0];inkPalette.set(css,value);
  }
  return value;
}
// Rasterize large point layers once per camera. One putImageData replaces per-cell canvas calls.
export function pointRaster(ctx, bounds, scale, diameter, visit, resolution) {
  scale*=resolution??1;
  const w=Math.max(1,Math.ceil((bounds[2]-bounds[0])*scale));
  const h=Math.max(1,Math.ceil((bounds[3]-bounds[1])*scale));
  const bitmap=document.createElement('canvas');bitmap.width=w;bitmap.height=h;
  const brush=bitmap.getContext('2d'),image=brush.createImageData(w,h),pixels=new Uint32Array(image.data.buffer);
  const ink=inkValue;
  const offsets=[],r=Math.max(0,Math.floor(diameter/2));
  if(resolution){
    const width=Math.max(1,Math.round(diameter*resolution)),center=(width-1)/2;
    for(let y=0;y<width;y++)for(let x=0;x<width;x++){
      if((x-center)**2+(y-center)**2<=(width/2)**2)offsets.push([x-Math.floor(center),y-Math.floor(center)]);
    }
  }else{
    for(let dy=-r;dy<=r;dy++)for(let dx=-r;dx<=r;dx++)if(dx*dx+dy*dy<=r*r)offsets.push([dx,dy]);
  }
  // Hot loop: flat offsets, the last colour remembered, and no edge tests for dots fully inside.
  const flat=Int32Array.from(offsets.flat()),count=flat.length,x0=bounds[0],y0=bounds[1];
  let low=0,high=0,down=0,up=0;
  for(let k=0;k<count;k+=2){low=Math.min(low,flat[k]);high=Math.max(high,flat[k]);down=Math.min(down,flat[k+1]);up=Math.max(up,flat[k+1])}
  const steps=new Int32Array(count>>1);for(let k=0;k<count;k+=2)steps[k>>1]=flat[k+1]*w+flat[k];
  let lastCss=null,value=0;
  const stamp=(x,y,value)=>{
    const col=Math.floor((x-x0)*scale),row=Math.floor((y-y0)*scale);
    if(!(col>=0&&col<w&&row>=0&&row<h))return;
    if(col+low>=0&&col+high<w&&row+down>=0&&row+up<h){const at=row*w+col;for(let k=0;k<steps.length;k++)pixels[at+steps[k]]=value}
    else for(let k=0;k<count;k+=2){const i=col+flat[k],j=row+flat[k+1];if(i>=0&&i<w&&j>=0&&j<h)pixels[j*w+i]=value}
  };
  const plot=(x,y,css)=>{if(css!==lastCss){value=ink(css);lastCss=css}stamp(x,y,value)};
  // plot.raw takes a pixel value from inkValue, for callers that keep one per point.
  plot.raw=stamp;
  visit(plot);
  brush.putImageData(image,0,0);
  return bitmap;
}
