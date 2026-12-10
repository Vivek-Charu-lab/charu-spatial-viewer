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
  beginMotion(){
    if(!this.preview&&this.canvas.width&&this.base){
      this.preview={center:[...this.center],scale:this.scale};
      this.canvas.style.transformOrigin='0 0';this.canvas.style.willChange='transform';
    }
    clearTimeout(this.settle);this.settle=setTimeout(()=>this.endMotion(),100);
  }
  endMotion(){clearTimeout(this.settle);this.preview=null;this.refresh()}
  zoom(f,p){this.beginMotion();const before=p&&this.world(p);this.scale=Math.min(this.base*500,Math.max(this.base*.25,this.scale*f));if(p){const after=this.world(p);this.center[0]+=before[0]-after[0];this.center[1]+=before[1]-after[1]}this.refresh()}
  fit(box=this.box){this.preview=null;this.box=box;const [a,b,c,d]=box;this.center=[(a+c)/2,(b+d)/2];this.scale=this.base=.91*Math.min(this.canvas.clientWidth/Math.max(c-a,1e-6),this.canvas.clientHeight/Math.max(d-b,1e-6));this.refresh()}
  paintNow(){cancelAnimationFrame(this.frame);this.frame=0;this.render()}
  refresh(){if(!this.frame)this.frame=requestAnimationFrame(()=>{this.frame=0;this.render()})}
  render(){const c=this.canvas,w=c.clientWidth,h=c.clientHeight,r=Math.min(devicePixelRatio||1,2);if(!w||!h)return;
    if(this.preview){
      const old=this.preview,ratio=this.scale/old.scale;
      const x=w/2*(1-ratio)+(old.center[0]-this.center[0])*this.scale;
      const y=h/2*(1-ratio)+(old.center[1]-this.center[1])*this.scale*this.sign;
      c.style.transform='translate('+x+'px,'+y+'px) scale('+ratio+')';return;
    }
    c.style.transform='';c.style.willChange='';
    if(c.width!==Math.round(w*r)||c.height!==Math.round(h*r)){c.width=Math.round(w*r);c.height=Math.round(h*r)}
    const ctx=c.getContext('2d');ctx.setTransform(r,0,0,r,0,0);ctx.clearRect(0,0,w,h);
    ctx.save();ctx.translate(w/2,h/2);ctx.scale(this.scale,this.scale*this.sign);ctx.translate(-this.center[0],-this.center[1]);const [x0,y0]=this.world([0,0]),[x1,y1]=this.world([w,h]);
    this.paint(ctx,this.scale,[x0,Math.min(y0,y1),x1,Math.max(y0,y1)]);ctx.restore();this.overlay?.(ctx,w,h);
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

// Rasterize large point layers once per camera. One putImageData replaces per-cell canvas calls.
export function pointRaster(ctx, bounds, scale, diameter, visit, resolution) {
  scale*=resolution??1;
  const w=Math.max(1,Math.ceil((bounds[2]-bounds[0])*scale));
  const h=Math.max(1,Math.ceil((bounds[3]-bounds[1])*scale));
  const bitmap=document.createElement('canvas');bitmap.width=w;bitmap.height=h;
  const brush=bitmap.getContext('2d'),image=brush.createImageData(w,h),pixels=new Uint32Array(image.data.buffer);
  const palette=new Map(),swatch=document.createElement('canvas');swatch.width=swatch.height=1;
  const color=swatch.getContext('2d',{willReadFrequently:true});
  const ink=css=>{
    if(!palette.has(css)){
      color.clearRect(0,0,1,1);color.fillStyle=css;color.fillRect(0,0,1,1);
      palette.set(css,new Uint32Array(color.getImageData(0,0,1,1).data.buffer)[0]);
    }
    return palette.get(css)
  };
  const offsets=[],r=Math.max(0,Math.floor(diameter/2));
  if(resolution){
    const width=Math.max(1,Math.round(diameter*resolution)),center=(width-1)/2;
    for(let y=0;y<width;y++)for(let x=0;x<width;x++){
      if((x-center)**2+(y-center)**2<=(width/2)**2)offsets.push([x-Math.floor(center),y-Math.floor(center)]);
    }
  }else{
    for(let dy=-r;dy<=r;dy++)for(let dx=-r;dx<=r;dx++)if(dx*dx+dy*dy<=r*r)offsets.push([dx,dy]);
  }
  visit((x,y,css)=>{
    const col=Math.floor((x-bounds[0])*scale),row=Math.floor((y-bounds[1])*scale);
    if(!(col>=0&&col<w&&row>=0&&row<h))return;
    const value=ink(css);
    for(const [dx,dy] of offsets){const i=col+dx,j=row+dy;if(i>=0&&i<w&&j>=0&&j<h)pixels[j*w+i]=value}
  });
  brush.putImageData(image,0,0);
  return bitmap;
}
