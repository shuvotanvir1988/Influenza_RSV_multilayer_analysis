import fs from "node:fs/promises";
import path from "node:path";
import {Workbook,SpreadsheetFile} from "@oai/artifact-tool";
const [specfile,output,preview]=process.argv.slice(2);
const spec=JSON.parse(await fs.readFile(specfile,"utf8"));
const wb=Workbook.create();
const lineCount=(v,w)=>String(v??"").split("\n").reduce((n,l)=>n+Math.max(1,Math.ceil(l.length/Math.max(8,Math.floor(w*.76)))),0);
for(const cfg of spec.sheets){
 const {name,matrix}=cfg; const isReadme = /^(S[0-9]+_)?README$/.test(name); const s=wb.worksheets.add(name), nr=matrix.length, nc=matrix[0].length;
 const all=s.getRangeByIndexes(0,0,nr,nc);
 for(let i=0;i<nr;i+=250){
   const block=matrix.slice(i,i+250);
   s.getRangeByIndexes(i,0,block.length,nc).values=block;
 }
 all.format.font.name="Arial"; all.format.font.size=10;
 all.format.verticalAlignment="center";
 const header=s.getRangeByIndexes(0,0,1,nc);
 header.format.fill="#DFE8EE";header.format.font.bold=true;header.format.font.color="#173B50";
 header.format.wrapText=true;
 s.freezePanes.freezeRows(1);
 const widths=[],wrapped=[];
 for(let j=0;j<nc;j++){
   const col=s.getRangeByIndexes(0,j,nr,1), values=matrix.slice(1).map(r=>r[j]).filter(x=>x!==null);
   const lens=values.map(x=>String(x).length).sort((a,b)=>a-b);
   const maxString=values.reduce((m,v)=>typeof v==="string"?Math.max(m,v.length):m,0);
   let width=Math.min(43,Math.max(12, Math.min(String(matrix[0][j]).length+3,38), (lens[Math.floor(lens.length*.85)]||9)+2));
   if(maxString>55)width=Math.max(width,Math.min(60,Math.ceil(maxString*.7)));
   if(isReadme)width=[32,57,85][j];
   col.format.columnWidth=width; widths.push(width);
   let wrap=isReadme||values.some(v=>typeof v==="string"&&(v.includes("\n")||v.length>Math.floor(width*.76)));
   wrapped.push(wrap);
   if(nr>1){
    const body=s.getRangeByIndexes(1,j,nr-1,1), nums=values.filter(v=>typeof v==='number');
    if(wrap)body.format.wrapText=true;
    if(nums.some(v=>!Number.isInteger(v))){
      const h=String(matrix[0][j]);
      body.setNumberFormat((/(^|_)(p|pval|pvalue|fdr|qvalue|padj|p_value)(_|$)|FDR|Pval/i.test(h)||nums.some(v=>v!==0&&Math.abs(v)<.0001)) ? "0.000E+00":"0.0000");
    }
   }
 }
 header.format.rowHeight=Math.max(32,Math.min(110,13*(1+Math.max(...matrix[0].map((v,j)=>lineCount(v,widths[j]))))));
 for(let i=1;i<nr;i++){
   let lines=1;
   for(let j=0;j<nc;j++)if(wrapped[j]&&typeof matrix[i][j]==="string")lines=Math.max(lines,lineCount(matrix[i][j],widths[j]));
   if(isReadme||lines>1)s.getRangeByIndexes(i,0,1,nc).format.rowHeight=Math.min(409,Math.max(isReadme?25:18,13*(lines+1)));
   if(isReadme&&(i===6||matrix[i][0]==="Definitions and interpretation")){
     const section=s.getRangeByIndexes(i,0,1,nc);section.format.fill="#DFE8EE";section.format.font.bold=true;section.format.font.color="#173B50";
   }
 }
}
wb.recalculate();
const file=await SpreadsheetFile.exportXlsx(wb);
await file.save(path.join(output,spec.filename));
if(preview){
 try{
  const readme=spec.sheets[0];
  const last=readme.matrix.length;
  const p=await wb.render({sheetName:"README",range:`A${Math.max(1,last-5)}:C${last}`,scale:0.75,format:"png"});
  await fs.writeFile(preview,new Uint8Array(await p.arrayBuffer()));
  // A narrow representative view of the longest data cell.
  let best={len:55};
  for(const s of spec.sheets.slice(1))for(let i=1;i<s.matrix.length;i++)for(let j=0;j<s.matrix[i].length;j++){
   const v=s.matrix[i][j];if(typeof v==="string"&&v.length>best.len)best={len:v.length,sheet:s.name,i,j};
  }
  const col=n=>{let r="";for(n++;n>0;n=Math.floor((n-1)/26))r=String.fromCharCode(65+(n-1)%26)+r;return r};
  if(best.sheet){const a=col(best.j),p2=await wb.render({sheetName:best.sheet,range:`${a}${best.i+1}:${a}${best.i+1}`,scale:0.9,format:"png"});await fs.writeFile(preview.replace(/\.png$/,"_long.png"),new Uint8Array(await p2.arrayBuffer()));}
 }catch(e){console.error("Preview error:",String(e));}
}
console.log(spec.filename,spec.sheets.length);
