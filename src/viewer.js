let showPlug=true
// 供电插头仅供可视化。网格和 SCAD 始终只含风道。
function ring(z,fn,n=N) {
  return Array.from({length:n},(_,i)=>[...fn(Math.cos(i*TAU/n),Math.sin(i*TAU/n)),z])
}
function plugGlyph(p) {
 const X=p.dx+4, Y=-16, Z=86,A=50,out=[]
 const q=(a,b,c,d,g)=>out.push([a,b,c,g],[a,c,d,g])
 const box=(x,y,z,w,h,l,g)=>{
   const t=[[x,y,z],[x+w,y,z],[x+w,y+h,z],[x,y+h,z]].map(a=>a.slice())
   const s=t.map(([i,j,k])=>[i,j,k+l])
   q(t[0],t[3],t[2],t[1],g);q(...s,g)
   for(let i=0;i<4;i++){let j=(i+1)%4;q(t[i],t[j],s[j],s[i],g)}
 }
 const length=Math.min(16,A*.5),free=Math.max(0,Math.min(20,A-length-14))
 box(X-5.8,Y-18,Z-length,11.6,18,length,4)
 box(X-7.6,Y-11.8,Z-length+1,2.2,5.6,length-1,5)
 box(X-9,Y-12.2,Z-length+1,2.6,6.4,4,4)
 for(let j=0;j<4;j++)for(let i=0;i<2;i++){
   const radius=Math.min(A-length-free-1.5,14)-j*Math.min(3.2,(A-length-free-2)/4)
   let prev
   function seg(z,y,a){
     const ring3=ring(0,(x,dy)=>[X-2.1+4.2*i+1.32*x,y+1.32*dy*Math.cos(a)],12).map(([x,t,_],l)=>[x,t,z-1.32*Math.sin(l*TAU/12)*Math.sin(a)])
     if(prev)for(let k=0;k<12;k++){let l=(k+1)%12;q(prev[l],prev[k],ring3[k],ring3[l],j%2?5:4)}
     prev=ring3
   }
   const v=Y-2.6-4.2*j
   if(free>.0001)seg(Z-length,v,0)
   for(let k=0;k<=10;k++){let a=k*Math.PI/20;seg(Z-length-free-radius*Math.sin(a),v-radius*(1-Math.cos(a)),a)}
   seg(Z-length-free-radius,Math.min(-53,v-radius-4),Math.PI/2)
 }
 return out
}

const $=id=>document.getElementById(id)
let yaw=-132,pit=20,mesh=[],raf=0
const can=$('model'),ctx=can.getContext('2d',{alpha:true})
function schedule(){cancelAnimationFrame(raf);raf=requestAnimationFrame(draw)}
function draw(){
 const ratio=Math.min(2,window.devicePixelRatio),W=can.width=Math.round(can.clientWidth*ratio),H=can.height=Math.round(can.clientHeight*ratio)
 if(!mesh.length||W===0||H===0)return
 const a=yaw*TAU/360,b=pit*TAU/360,c=Math.cos(a),s=Math.sin(a),u=Math.cos(b),v=Math.sin(b)
 function rot([x,y,z]){let d=z*c-x*s;return [x*c+z*s,y*u-d*v,y*v+d*u]}
 const pix=ctx.createImageData(W,H),zbuf=new Float32Array(W*H);zbuf.fill(Infinity)
 const light=[-.48,-.65,-.59],color=[[54,87,110],[49,120,143],[35,64,83],[12,183,142],[232,133,53],[157,72,26]]
 const display=showPlug&&part==='duct'?mesh.concat(plugGlyph(current)):mesh
 let x0=Infinity,y0=Infinity,x1=-Infinity,y1=-Infinity
 let pts=new Map()
 for(let tri of display)for(let j=0;j<3;j++){
   let key=tri[j];if(pts.has(key)) continue
   let p=rot(key);pts.set(key,p)
   x0=Math.min(x0,p[0]);y0=Math.min(y0,p[1]);x1=Math.max(x1,p[0]);y1=Math.max(y1,p[1])
 }
 const sc=Math.min((W-56*ratio)/(x1-x0),(H-65*ratio)/(y1-y0))
 for(let p of pts.values()){p[0]=W/2+sc*(p[0]-(x1+x0)/2);p[1]=H/2-6*ratio+sc*(p[1]-(y1+y0)/2);p[2]*=sc}
 for(let [A,B,C,g] of display){
    let p=pts.get(A),q=pts.get(B),r=pts.get(C)
    let dx=q[0]-p[0],dy=q[1]-p[1],ex=r[0]-p[0],ey=r[1]-p[1],det=dx*ey-dy*ex
    if(det>=-1e-10)continue
    let n=normal(p,q,r)
    let bright=.65+.5*Math.max(0,n[0]*light[0]+n[1]*light[1]+n[2]*light[2])+.09*(1+n[2])
    let col=color[g].map(k=>Math.min(255,Math.round(k*bright+7)))
    let minx=Math.max(0,Math.floor(Math.min(p[0],q[0],r[0]))),maxx=Math.min(W-1,Math.ceil(Math.max(p[0],q[0],r[0]))),miny=Math.max(0,Math.floor(Math.min(p[1],q[1],r[1]))),maxy=Math.min(H-1,Math.ceil(Math.max(p[1],q[1],r[1])))
    for(let y=miny;y<=maxy;y++)for(let x=minx;x<=maxx;x++){
       let j=((x-p[0])*ey-(y-p[1])*ex)/det,k=((y-p[1])*dx-(x-p[0])*dy)/det
       if(j<-.000001||k<-.000001||j+k>1.000001)continue
       let Z=p[2]+j*(q[2]-p[2])+k*(r[2]-p[2]),i=y*W+x
       if(Z>=zbuf[i])continue
       zbuf[i]=Z;i*=4;pix.data[i]=col[0];pix.data[i+1]=col[1];pix.data[i+2]=col[2];pix.data[i+3]=255
    }
 }
 ctx.putImageData(pix,0,0)
}
let drag=null
can.onpointerdown=e=>{can.setPointerCapture(e.pointerId);drag=[e.clientX,e.clientY,yaw,pit]}
can.onpointermove=e=>{if(!drag)return
 yaw=drag[2]+.48*(e.clientX-drag[0]);pit=Math.max(-89.9,Math.min(89.9,drag[3]+.48*(e.clientY-drag[1])));schedule()}
can.onpointerup=can.onlostpointercapture=()=>{drag=null}
for(let el of document.querySelectorAll('[data-view]'))el.onclick=()=>{[yaw,pit]=el.dataset.view.split(',').map(Number);schedule()}
new ResizeObserver(schedule).observe(can)
