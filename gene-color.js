// A hue/saturation plane bounded by a regular hexagon; value is set independently.
const turn=Math.PI*2,sector=turn/6;
const edge=h=>Math.cos(sector/2)/Math.cos((h%sector)-sector/2);
function components(h,s,v){
  const wedge=h/sector,i=Math.floor(wedge)%6,f=wedge-Math.floor(wedge);
  const low=v*(1-s),down=v*(1-s*f),up=v*(1-s*(1-f));
  return [[v,up,low],[down,v,low],[low,v,up],[low,down,v],[up,low,v],[v,low,down]][i];
}
function fromHex(hex){
  const [r,g,b]=[1,3,5].map(i=>parseInt(hex.slice(i,i+2),16)/255);
  const v=Math.max(r,g,b),d=v-Math.min(r,g,b);
  let hue=0;
  if(d)hue=v===r?(g-b)/d:v===g?(b-r)/d+2:(r-g)/d+4;
  return {h:((hue+6)%6)*sector,s:v?d/v:0,v};
}
export function geneColorDialog(apply){
  const el=id=>document.getElementById(id);
  const dialog=el('geneColorDialog'),plane=el('colorHexagon'),hex=el('geneHex'),brightness=el('colorBrightness');
  const ctx=plane.getContext('2d'),background=document.createElement('canvas');
  const side=plane.width,mid=side/2,radius=mid-6;
  background.width=background.height=side;
  let ready=false,state,name;
  function buildPlane(){
    const brush=background.getContext('2d'),img=brush.createImageData(side,side);
    for(let y=0;y<side;y++)for(let x=0;x<side;x++){
      const h=(Math.atan2(mid-y,x-mid)+turn)%turn;
      const s=Math.hypot(x-mid,mid-y)/(radius*edge(h));if(s>1)continue;
      const k=(y*side+x)*4;
      components(h,s,1).forEach((c,j)=>img.data[k+j]=Math.round(255*c));img.data[k+3]=255;
    }
    brush.putImageData(img,0,0);ready=true;
  }
  function render(){
    if(!ready)buildPlane();
    const {h,s,v}=state;
    ctx.clearRect(0,0,side,side);ctx.drawImage(background,0,0);
    ctx.globalCompositeOperation='source-atop';ctx.fillStyle='rgba(0,0,0,'+(1-v)+')';ctx.fillRect(0,0,side,side);ctx.globalCompositeOperation='source-over';
    const distance=radius*edge(h)*s;
    ctx.beginPath();ctx.arc(mid+distance*Math.cos(h),mid-distance*Math.sin(h),4,0,turn);
    ctx.strokeStyle='#fff';ctx.lineWidth=3;ctx.stroke();ctx.strokeStyle='#242424';ctx.lineWidth=1;ctx.stroke();
    brightness.value=Math.round(v*255);
    hex.value='#'+components(h,s,v).map(c=>Math.round(255*c).toString(16).padStart(2,'0')).join('');
    hex.setCustomValidity('');el('geneColorSample').style.background=hex.value;
  }
  function point(event){
    const box=plane.getBoundingClientRect(),x=(event.clientX-box.left)*side/box.width-mid,y=mid-(event.clientY-box.top)*side/box.height;
    state.h=(Math.atan2(y,x)+turn)%turn;state.s=Math.min(1,Math.hypot(x,y)/(radius*edge(state.h)));render();
  }
  plane.onpointerdown=e=>{plane.setPointerCapture(e.pointerId);point(e)};
  plane.onpointermove=e=>{if(plane.hasPointerCapture(e.pointerId))point(e)};
  brightness.oninput=()=>{state.v=Number(brightness.value)/255;render()};
  hex.oninput=()=>{
    const value=hex.value.trim();
    if(!/^#?[0-9a-f]{6}$/i.test(value)){hex.setCustomValidity('Enter six hexadecimal digits, for example #42b883.');return}
    state=fromHex('#'+value.replace('#',''));render();
  };
  el('geneColorForm').onsubmit=e=>{e.preventDefault();if(!hex.reportValidity())return;const value=hex.value;dialog.close();apply(name,value)};
  el('cancelGeneColor').onclick=()=>dialog.close();
  el('resetGeneColor').onclick=()=>{dialog.close();apply(name,null)};
  return (gene,initial)=>{name=gene;state=fromHex(initial);el('geneColorTitle').textContent=gene+' expression color';render();dialog.showModal()};
}
