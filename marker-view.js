// Transform measured vectors into display colors. Source vectors remain available for export and hover.
export const ramps = {
  Viridis:['#440154','#3b528b','#21918c','#5ec962','#fde725'],
  Magma:['#120d31','#51127c','#b53679','#fb8861','#fcfdbf'],
  Lagoon:['#d5f5ea','#83dabf','#36a9a9','#22708f','#1e315d'],
  Ember:['#fff0c5','#fac174','#e77b55','#bd4357','#742c54'],
  Reds:['#fde0d2','#fb9d7f','#ef5a41','#c2181c','#67000d'],
  Blues:['#d6e6f4','#94c4df','#4a98c9','#1764ab','#08306b']
};
export const channels=['#08a7b7','#d44589','#e6a029'];
const rgb=hex=>[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16));
export function colorStops(palette,custom){
  if(!custom)return ramps[palette];
  const [r,g,b]=rgb(custom);
  const start=(.2126*r+.7152*g+.0722*b)>155?'#192026':'#f5f6f5';
  return [start,custom];
}
const css=values=>'rgb('+values.map(x=>Math.round(x)).join(',')+')';
export function markerData(name,values){
  const positives=[];
  for(const v of values)if(v>0&&Number.isFinite(v))positives.push(v);
  positives.sort((a,b)=>a-b);
  const quantile=p=>positives[Math.max(0,Math.ceil(p*positives.length)-1)]||0;
  return {name,values,max:quantile(1),p95:quantile(.95),p99:quantile(.99)};
}
export function composeMarkers(markers,settings,focus=''){
  const solo=markers.find(m=>m.name===focus)||(markers.length===1?markers[0]:null);
  const displayed=solo?[solo]:markers;
  const n=markers[0].values.length,blend=displayed.length>1;
  const transform=settings.transform==='linear'?x=>x:settings.transform==='sqrt'?Math.sqrt:Math.log1p;
  const cap=m=>settings.limit==='fixed'?settings.fixed:m[settings.limit];
  const shared=Math.max(...markers.map(cap));
  const caps=displayed.map(m=>settings.domain==='shared'?shared:cap(m));
  const den=caps.map(c=>transform(c)||1);
  const scale=colorStops(settings.palette,solo&&settings.geneColors?.[solo.name]);
  const stops=scale.map(rgb);
  const colors=[];
  if(!blend){
    for(let k=0;k<128;k++){
      const t=k*(stops.length-1)/127,j=Math.min(stops.length-2,Math.floor(t));
      colors.push(css(stops[j].map((v,c)=>v+(t-j)*(stops[j+1][c]-v))));
    }
  }else{
    const hues=displayed.map((m,i)=>rgb(settings.geneColors?.[m.name]||channels[i]));
    const bases=displayed.map(m=>settings.geneColors?.[m.name]?rgb(colorStops(settings.palette,settings.geneColors[m.name])[0]):[255,255,255]);
    for(let code=0;code<8**displayed.length;code++){
      const weights=displayed.map((_,j)=>Math.floor(code/8**j)%8),sum=weights.reduce((a,b)=>a+b,0)||1;
      const strength=.42+.58*Math.max(...weights)/7;
      colors.push(css([0,1,2].map(c=>weights.reduce((v,w,j)=>v+w*((1-strength)*bases[j][c]+strength*hues[j][c]),0)/sum)));
    }
  }
  const codes=new Uint16Array(n),on=new Uint8Array(n),values=blend?new Float32Array(n):solo.values;
  const buckets=Array.from({length:128},()=>[]);
  for(let i=0;i<n;i++){
    let code=0,positive=0,peak=0,missing=false;
    for(let j=0;j<displayed.length;j++){
      const v=displayed[j].values[i];if(!Number.isFinite(v)){missing=true;continue}
      if(v<=0)continue;
      positive++;
      const t=Math.min(1,transform(v)/den[j]);peak=Math.max(peak,t);
      code+=blend?Math.max(1,Math.round(7*t))*8**j:Math.round(127*t);
    }
    const visible=!missing&&positive>0&&(!blend||settings.match!=='all'||positive===displayed.length);
    if(blend)values[i]=missing?NaN:Number(visible);
    if(visible){codes[i]=code;on[i]=1;buckets[Math.round(127*peak)].push(i)}
  }
  return {name:solo?.name||markers.map(m=>m.name).join(' + '),markers,focus:solo?.name||'',values,
    rows:buckets.flat(),codes,on,colors,caps,displayed,blend,scale};
}

// Neighborhood mean for display. Dropout leaves most cells at zero even where a gene is expressed, so
// each cell takes the kernel-weighted mean of the cells around it in the given coordinates (tissue
// position or embedding). Cells are binned on a grid of `radius` and blurred with a 3x3 kernel, which
// keeps this linear in the number of cells. `groups` keeps separate tissue regions apart.
export function smoothField(values,xy,radius,groups){
  const n=values.length,out=new Float32Array(n);
  let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity,planes=1;
  for(let i=0;i<n;i++){
    const x=xy[2*i],y=xy[2*i+1];if(!Number.isFinite(x)||!Number.isFinite(y))continue;
    if(x<x0)x0=x;if(x>x1)x1=x;if(y<y0)y0=y;if(y>y1)y1=y;
    if(groups&&groups[i]>=planes)planes=groups[i]+1;
  }
  if(!(x1>=x0)){out.fill(NaN);return out}
  let step=radius>0?radius:1;
  // Keep the grid bounded for very large extents.
  while((Math.ceil((x1-x0)/step)+3)*(Math.ceil((y1-y0)/step)+3)*planes>6e6)step*=1.5;
  const gw=Math.ceil((x1-x0)/step)+3,gh=Math.ceil((y1-y0)/step)+3,size=gw*gh;
  const sum=new Float32Array(size*planes),count=new Float32Array(size*planes),bin=new Int32Array(n).fill(-1);
  for(let i=0;i<n;i++){
    const x=xy[2*i],y=xy[2*i+1],v=values[i];
    if(!Number.isFinite(x)||!Number.isFinite(y)||!Number.isFinite(v)||(groups&&groups[i]<0))continue;
    const b=(groups?groups[i]:0)*size+(Math.floor((y-y0)/step)+1)*gw+Math.floor((x-x0)/step)+1;
    bin[i]=b;sum[b]+=v;count[b]++;
  }
  const blur=field=>{
    const pass=new Float32Array(field.length);
    for(let p=0;p<planes;p++)for(let r=0;r<gh;r++){const o=p*size+r*gw;for(let c=1;c<gw-1;c++)pass[o+c]=field[o+c-1]+2*field[o+c]+field[o+c+1]}
    for(let p=0;p<planes;p++)for(let r=1;r<gh-1;r++){const o=p*size+r*gw;for(let c=0;c<gw;c++)field[o+c]=pass[o+c-gw]+2*pass[o+c]+pass[o+c+gw]}
  };
  blur(sum);blur(count);
  for(let i=0;i<n;i++)out[i]=bin[i]<0?NaN:count[bin[i]]>0?sum[bin[i]]/count[bin[i]]:0;
  return out;
}
