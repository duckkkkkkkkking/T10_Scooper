let current={...V5},part='duct'
const fields=['length','dx','bore','lip','sata','hole']
function reset(){
 for(const key of fields)$(key).value=V5[key]
 $('kind').value='duct';$('plug').checked=true
 yaw=-132;pit=20;update()
}
function update(){
 try{
  const p={...V5}
  for(const key of fields){
    if(!$(key).checkValidity()||!Number.isFinite($(key).valueAsNumber))throw Error('请按标示范围填写所有尺寸。')
    p[key]=$(key).valueAsNumber
  }
  p.powerStart=Math.min(V5.powerStart,p.length-49.5)
  let candidate=build(p,$('kind').value)
  current=p;mesh=candidate;part=$('kind').value;showPlug=$('plug').checked
  $('plug').disabled=part!=='duct'
  $('area').textContent=Math.round(area(section(p,0))).toLocaleString('zh-CN')
  $('run').textContent=(part==='duct'?p.length:stations(p).find(z=>z>=9)).toFixed(2)
  $('max').textContent=Math.max(...mesh.filter(([a,b,c])=>Math.max(a[2],b[2],c[2])>0)
    .map(([a,b,c])=>Math.asin(-normal(a,b,c)[2])*180/Math.PI)).toFixed(1)
  const custom=fields.some(k=>p[k]!==V5[k])
  $('state').textContent=(custom?'已改尺寸 · 请重新试配':'默认尺寸')+' / '+(part==='duct'?'整件':'入口试片')
  $('hint').textContent=part==='duct'?'大口朝下，橙色插头只用于示意。':'只检查贴框、走线和孔位，不装入成品。'
  $('error').textContent=''
  $('stl').disabled=$('scad').disabled=false
  schedule()
 }catch(e){
  $('error').textContent=e.message+' 预览保留上一次的有效尺寸。'
  $('stl').disabled=$('scad').disabled=true
 }
}
function save(kind){
 const name='T10_V5'+(part==='duct'?'':'_fit')+(fields.some(k=>current[k]!==V5[k])?'_custom':'')
 const url=URL.createObjectURL(new Blob([kind==='stl'?stl(mesh):asScad(mesh,current,part)],
    {type:kind==='stl'?'model/stl':'text/plain'}))
 const a=document.createElement('a');a.download=name+'.'+kind;a.href=url
 document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),5000)
}
for(const key of fields.concat('kind','plug'))$(key).oninput=update
$('reset').onclick=reset
$('stl').onclick=()=>save('stl')
$('scad').onclick=()=>save('scad')
reset()
