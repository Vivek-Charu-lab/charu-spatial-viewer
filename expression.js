// Molecule positions stay in the native coordinates of their named shape region.
function splitRecord(line,separator){
  const fields=[];let field='',quoted=false;
  for(let i=0;i<line.length;i++){
    const c=line[i];
    if(c==='"'){
      if(quoted&&line[i+1]==='"'){field+='"';i++}else quoted=!quoted;
    }else if(c===separator&&!quoted){fields.push(field.trim());field=''}
    else field+=c
  }
  if(quoted)throw Error('Each transcript record must occupy one line.');
  fields.push(field.trim());return fields;
}
export async function readMolecules(file,regions){
  const reader=file.stream().pipeThrough(new TextDecoderStream()).getReader();
  const genes=new Map();let pending='',header,sep,lineNumber=0;
  function parse(line){
    lineNumber++;if(!line.trim())return;
    if(!header){
      sep=line.includes('\t')?'\t':',';header=splitRecord(line.replace(/^\uFEFF/,''),sep);
      if(!['gene','region','x','y'].every(k=>header.includes(k)))throw Error('Include gene, region, x and y columns in the transcript file.');
      return
    }
    const fields=splitRecord(line,sep),get=k=>fields[header.indexOf(k)];
    const gene=get('gene'),region=get('region'),x=Number(get('x')),y=Number(get('y'));
    if(!gene||!regions.has(region)||!get('x')||!get('y')||!Number.isFinite(x)||!Number.isFinite(y))throw Error('Check the gene, region and coordinates on line '+lineNumber+'.');
    if(!genes.has(gene))genes.set(gene,new Map());
    const points=genes.get(gene);
    if(!points.has(region))points.set(region,[]);
    points.get(region).push(x,y)
  }
  try{
    while(true){
      const {value,done}=await reader.read();if(done)break;
      const lines=(pending+value).split('\n');pending=lines.pop();
      for(const line of lines)parse(line)
    }
    if(pending)parse(pending);
    if(!genes.size)throw Error('No transcript records were found.');
    return genes;
  }finally{await reader.cancel();reader.releaseLock()}
}
export function expressionScale(values){
  let max=0;
  const rows=[];
  for(let i=0;i<values.length;i++)if(Number.isFinite(values[i])&&values[i]>0){max=Math.max(max,values[i]);rows.push(i)}
  rows.sort((a,b)=>values[a]-values[b]);
  return {rows,max,values}
}
