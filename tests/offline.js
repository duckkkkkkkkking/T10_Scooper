// Exercise the shipped offline document in a local JS context. The canvas,
// event queue and download APIs are in-memory stubs, not a browser engine.
const assert=require('node:assert/strict'),fs=require('node:fs'),vm=require('node:vm')
const path=require('node:path')
const dir=path.resolve(__dirname,'..')
const read=f=>fs.readFileSync(path.join(dir,f))
const html=read('web/T10_V5.html').toString()
function preview(width=520,height=395){
 const controls={},downloads=[]
 let frame
 const ctx={createImageData:(w,h)=>({data:new Uint8ClampedArray(w*h*4),width:w,height:h}),
            putImageData:d=>{frame=d}}
 const element=()=>({
   get valueAsNumber(){return this.value===''?NaN:Number(this.value)},
   checkValidity(){return Number.isFinite(this.valueAsNumber)&&this.valueAsNumber>=this.min&&this.valueAsNumber<=this.max},
   clientWidth:width,clientHeight:height,getContext:()=>ctx,remove(){},appendChild(){},
   click(){downloads.push([this.download,this.href])}
 })
 for(const m of html.matchAll(/<\w+ [^>]*id="([^"]+)"[^>]*>/g)){
  const t=controls[m[1]]=element()
  t.min=Number(m[0].match(/min="([^"]+)"/)?.[1]??-Infinity)
  t.max=Number(m[0].match(/max="([^"]+)"/)?.[1]??Infinity)
 }
 const document={body:element(),getElementById:id=>controls[id],querySelectorAll:()=>[],createElement:element}
 const context=vm.createContext({document,window:{devicePixelRatio:1},
   ResizeObserver:class{observe(){}},requestAnimationFrame:fn=>fn(),
   cancelAnimationFrame:()=>{},URL:{createObjectURL:obj=>obj},Blob,setTimeout:()=>{}})
 vm.runInContext(html.match(/<script>([\s\S]+)<\/script>/)[1],context)
 return {controls,downloads,frame:()=>frame,run:src=>vm.runInContext(src,context)}
}
async function test(){
 const {controls:c,downloads,frame}=preview()
 assert.ok(frame().data.some(v=>v>0))
 for(const [kind,file] of [['duct','T10_V5.stl'],['base','T10_V5_fit.stl']]){
   c.kind.value=kind;c.kind.oninput()
   assert.ok(!c.stl.disabled,c.error.textContent)
   c.stl.onclick()
   const [name,obj]=downloads.pop()
   assert.equal(name,file)
   assert.ok(Buffer.from(await obj.arrayBuffer()).equals(read('print/'+name)))
   console.log('Offline export matches',name)
 }
 c.length.value=77;c.length.oninput()
 assert.ok(c.stl.disabled&&c.scad.disabled)
 c.reset.onclick();assert.equal(c.run.textContent,'85.50')
 c.length.value=84.5;c.length.oninput();assert.equal(c.run.textContent,'84.50')
 assert.ok(!c.stl.disabled)
 console.log('Canvas render, size guard, reset and manual length passed')
}
if(require.main===module)test().catch(e=>{console.error(e);process.exitCode=1})
module.exports={preview}
