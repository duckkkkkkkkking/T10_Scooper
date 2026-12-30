// Node.js >=18, no npm dependencies.
'use strict'
const fs=require('node:fs'),path=require('node:path')
const {V5,build,indexed,stl,asScad,stations,section,area}=require('./shape')
const root=path.resolve(__dirname,'..')
const read=name=>fs.readFileSync(path.join(__dirname,name),'utf8')
function write(file,bytes){
 const target=path.join(root,file)
 fs.mkdirSync(path.dirname(target),{recursive:true})
 fs.writeFileSync(target,bytes)
 console.log('Wrote',file)
}
function cavityObj(triangles){
 const {vertices,faces}=indexed(triangles)
 const rows=['# T10 V5 | units: metres | internal air only | +Z downstream',
  '# Faces face out of the air volume. No fan, heatsink, case or leaks.']
 for(const xyz of vertices) rows.push('v '+xyz.map(v=>(v/1000).toFixed(11)).join(' '))
 for(let [tag,name] of [[1,'inlet'],[2,'wall'],[3,'outlet']]){
   rows.push('g '+name)
   for(const [a,b,c,g] of faces)if(g===tag)rows.push('f '+[a+1,b+1,c+1].join(' '))
 }
 return rows.join('\n')+'\n'
}
const duct=build(V5),base=build(V5,'base')
write('print/T10_V5.stl',Buffer.from(stl(duct)))
write('print/T10_V5_fit.stl',Buffer.from(stl(base)))
write('geometry/T10_V5_air_m.obj',cavityObj(build(V5,'air')))
write('geometry/parameters.json',JSON.stringify(V5,null,2)+'\n')
if(process.argv.includes('--scad'))write('geometry/T10_V5_fixed.scad',asScad(duct,V5,'duct'))
const js=['shape.js','viewer.js','app.js'].map(read).join('\n')
write('web/T10_V5.html',read('template.html').replace('/*BUNDLE*/',()=>js))
console.log('Inlet mm²',area(section(V5,0)).toFixed(1),'outlet mm²',area(section(V5,V5.length)).toFixed(1))
console.log('Fit sample length mm',stations(V5).find(z=>z>=9).toFixed(2))
