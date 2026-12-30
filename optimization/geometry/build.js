// Reuse the exact released V5 CAD kernel. Only these six parameters can vary.
'use strict'
const fs=require('node:fs'),path=require('node:path')
const root=path.resolve(__dirname,'../..')
const g=require(path.join(root,'src/shape'))
const vars=JSON.parse(process.argv[2]), dest=process.argv[3]
const ranges=JSON.parse(fs.readFileSync(path.join(root,'optimization/constraints/bounds.json')))
for (const k of Object.keys(vars)){
 if(!(k in ranges)||vars[k]<ranges[k][0]||vars[k]>ranges[k][1])throw Error('Variable outside search domain '+k)
}
const p={...g.V5,...vars}
g.validate(p)
const duct=g.build(p)
let area=Infinity
for(let j=0;j<=342;j++){
 const next=g.area(g.section(p,j*.25))
 if(next>area+.001)throw Error('non-monotone contraction at '+j*.25)
 area=next
}
fs.writeFileSync(dest+'.stl',Buffer.from(g.stl(duct)))
if(process.argv[4]==='release'){
 if(dest!=='T10_V6')throw Error('unexpected output stem')
 const {vertices,faces}=g.indexed(g.build(p,'air'))
 const lines=['# T10 V6 | metres | internal air only | +Z downstream']
 for(const v of vertices)lines.push('v '+v.map(x=>(x/1000).toFixed(11)).join(' '))
 for(const [zone,label] of [[1,'inlet'],[2,'wall'],[3,'outlet']]){
  lines.push('g '+label)
  for(const [a,b,c,id] of faces)if(id===zone)lines.push('f '+[a+1,b+1,c+1].join(' '))
 }
 fs.writeFileSync('T10_V6_air_m.obj',lines.join('\n')+'\n')
 const read=n=>fs.readFileSync(path.join(root,'src',n),'utf8')
 const shape=read('shape.js').replace(/const V5=Object.freeze\(\{[^]*?\}\)/, 'const V5=Object.freeze('+JSON.stringify(p)+')')
 const js=[shape,read('viewer.js'),read('app.js')].join('\n').replaceAll('V5','V6')
 fs.writeFileSync('T10_V6.html',read('template.html').replaceAll('V5','V6')
   .replace('只计算了几何尺寸。','气流为假设工况估算，尚未装机。').replace('/*BUNDLE*/',()=>js))
}
