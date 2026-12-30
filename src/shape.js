// All geometry uses millimetres. +X CPU, +Y board, +Z downstream.
// The same functions drive the offline UI, release prints and fluid boundary.
'use strict'
const V5=Object.freeze({
 length:85.5, dx:-11, dy:-18, W:10, H:58,
 wall:2, neck:3, bore:112, hole:4.6, lip:1.8,
 sata:5, clearance:10, reach:50, powerStart:36,
 ease:11, sideEase:12, start:15, shape:1.2, fill:.8
})
const N=160, TAU=2*Math.PI, outerRadius=59.6, pitch=105, earRadius=7.1
const clamp=x=>Math.max(0,Math.min(1,x)),mix=(a,b,t)=>a+(b-a)*t
function smooth(t){t=clamp(t);return t*t*t*(10+t*(6*t-15))}
function integral(t){return t*t*t*(1-t/2)}
// Integral of two cubic velocity ramps plus a constant-rate middle.
// Zero first and second derivative at the end of each contraction.
function travel(z,len,start,end,first=0) {
 if(z<=0)return 0
 if(z>=len)return 1
 let d=len-end/2-start*(1-first)/2
 if(z<start)return (first*z+(1-first)*start*integral(z/start))/d
 if(z>len-end)return 1-end*integral((len-z)/end)/d
 return (z-start*(1-first)/2)/d
}
// C2 join to a flat clearance boundary. Outside the band each argument is exact.
function smax(a,b,w) {
 if(w<=1e-10||Math.abs(a-b)>=w)return Math.max(a,b)
 return b+2*w*integral(.5+(a-b)/(2*w))
}
function validate(p) {
 for(const k in V5) if(!Number.isFinite(p[k]))throw Error('请填写数字 '+k)
 const ranges={length:[76,106],dx:[-19,-3],dy:[-25,-11],W:[7,15],H:[48,66],
   wall:[1.8,2.4],neck:[2,7],bore:[104,113],hole:[4,5.5],lip:[1.2,2.6],
   sata:[0,10],clearance:[10,14],reach:[40,58],powerStart:[30,40],ease:[8,18],sideEase:[10,26],start:[8,22],shape:[1.0,2.4],fill:[0,1]}
 for(let [k,[a,b]] of Object.entries(ranges))if(p[k]<a||p[k]>b)throw Error(k+' 需在 '+a+' 至 '+b+' 之间')
 if(-p.dy-p.H/2-p.wall < -13-1e-8)throw Error('上壁侵入供电预留区。请核对 dy、H 和壁厚。')
 if(-p.dy+p.H/2+p.wall>55)throw Error('出口下沿过低，请核对 dy、H 和壁厚。')
 if(p.length-p.neck-p.reach<15)throw Error('底部过渡过短，请核对总长、直段和 SATA 范围。')
 if(p.powerStart>p.length-49.5+1e-6)throw Error('接线预留不足 49.5 mm。请提前完成降顶或调整总长。')
}
function profile(p,z) {
 const {length,wall,neck,dx,dy,W,H,reach,bore,powerStart,ease,sideEase,shape}=p
 const R=bore/2,stop=length-neck, cap=60-p.sata-p.clearance-wall
 const f=travel(z,stop,p.start,sideEase,.30),g=f**shape
 const top=mix(-R,-dy-H/2,travel(z,powerStart,6,ease,.88))
 const bottom=mix(cap,-dy+H/2,smooth((z-reach)/(stop-reach)))
 const thick=wall+1.35*(1-smooth((z-powerStart+ease)/ease))
 return {R,cap,f,g,top,bottom,thick}
}
function section(p,z,outer=false) {
 const {dx,dy,W,H,wall}=p
 const {R,cap,f,g,top,bottom,thick}=profile(p,z)
 const w=outer?wall:0,r=R+w
 return Array.from({length:N},(_,i)=>{
   const a=i*TAU/N, c=Math.cos(a),s=Math.sin(a)
   // Each intermediate cross-section blends a cropped circle into a rounded
   // rectangle. The corner blending band vanishes only at the straight neck.
   const den=smax(Math.abs(c),Math.abs(s),.58*(1-f))
   const u=c/den,v=s/den
   const y0=-smax(-r*s,-cap-w,7)
   const h=mix((y0+r)/(r+cap+w),.5*(v+1),g)
   // Bring the section corners out progressively without increasing its
   // overall width or changing the physical fan and card interfaces.
   const fullness=p.fill*(1-(1-f)**4)
   const x=mix(r*mix(c,u,fullness),dx+(W/2+w)*u,f)
   const y=mix(top-(outer?thick:0),bottom+w,h)
   return [Math.abs(x)<1e-10?0:x,Math.abs(y)<1e-10?0:y,z]
 })
}
function stations(p){
 const stop=p.length-p.neck
 const knots=[0,4,6,p.start,p.powerStart-p.ease,p.powerStart,p.reach,stop-p.sideEase,stop,p.length]
 const sorted=Array.from(new Set(knots)).sort((a,b)=>a-b)
 const z=[0]
 for(let i=1;i<sorted.length;i++){
   const a=sorted[i-1], b=sorted[i]
   if(b-a<.0001)continue
   const k=b===p.length?1:Math.ceil((b-a)/(b<=p.powerStart?.88:1.3))
   for(let j=1;j<=k;j++)z.push(j===k?b:mix(a,b,j/k))
 }
 return z
}
// Two circular ears with tangent circular fillets to the circular sealing rim.
// Draw the contours in a local coordinate system centred on a hole's radial line.
function rim(p){
 const R=outerRadius, r=earRadius, d=pitch/Math.SQRT2
 const span=N/20,alpha=TAU*span/N,C=Math.cos(alpha),S=Math.sin(alpha)
 const fillet=(R*R+d*d-2*d*R*C-r*r)/(2*(d*C+r-R))
 const cx=(R+fillet)*C,cy=(R+fillet)*S
 const beta=Math.atan2(cy,cx-d)
 const ears=[5*N/8,7*N/8]
 const rear=[],front=[]
 for(let i=0;i<N;i++){
  const a=i*TAU/N
  let x=R*Math.cos(a), y=R*Math.sin(a)
  for(let mid of ears){
    const j=Math.abs(i-mid)
    if(j>span)continue
    let X,Y
    if(j<=span/2){
      const t=beta*2*j/span;X=d+r*Math.cos(t);Y=r*Math.sin(t)
    }else{
      const t=mix(beta,alpha,2*j/span-1);X=cx-fillet*Math.cos(t);Y=cy-fillet*Math.sin(t)
    }
    const ang=mid*TAU/N
    Y*=Math.sign(i-mid)
    x=X*Math.cos(ang)-Y*Math.sin(ang);y=X*Math.sin(ang)+Y*Math.cos(ang)
  }
  const depth=mix(p.lip,4,smooth((-Math.sin(a)+.05)/.45))
  if(Math.abs(x)<1e-10)x=0
  if(Math.abs(y)<1e-10)y=0
  front.push([x,y,0]);rear.push([x,y,depth])
 }
 return {front,rear,ears,span}
}
function build(p=V5,part='duct') {
 validate(p)
 if(!['duct','air','base'].includes(part))throw Error('未知零件 '+part)
 const zs=stations(p), mesh=[]
 let zone=0
 const tri=(a,b,c,rev=false)=>mesh.push(rev?[a,c,b,zone]:[a,b,c,zone])
 function bridge(a,b,rev=false) {
   for(let i=0;i<a.length;i++){
     const j=(i+1)%a.length
     tri(a[i],a[j],b[j],rev);tri(a[i],b[j],b[i],rev)
   }
 }
 const ins=zs.map(z=>section(p,z))
 // Capped internal flow domain. Surface tags: 1 inlet, 2 wall, 3 outlet.
 if(part==='air'){
   zone=2;for(let j=1;j<ins.length;j++)bridge(ins[j-1],ins[j])
   for(let i=0;i<N;i++){
     const j=(i+1)%N
     zone=1;tri([0,0,0],ins[0][j],ins[0][i])
     zone=3;tri([p.dx,-p.dy,p.length],ins.at(-1)[i],ins.at(-1)[j])
   }
   return mesh
 }
 const {front,rear,ears,span}=rim(p)
 const cache=new Map()
 const outerStart=rear.map((v,i)=>{
   if(!cache.has(v[2]))cache.set(v[2],section(p,v[2],true))
   return cache.get(v[2])[i]
 })
 function plate(inside,outside,frontSide){
  for(let i=0;i<N;i++){
    if(ears.some(mid=>i>=mid-span&&i<mid+span))continue
    const j=(i+1)%N
    tri(inside[i],outside[i],outside[j],frontSide);tri(inside[i],outside[j],inside[j],frontSide)
  }
  for(let mid of ears){
    const a=mid-span,b=mid+span
    const border=outside.slice(a,b+1).concat(inside.slice(a,b+1).reverse())
    const cx=mid===ears[0]?-pitch/2:pitch/2,cy=-pitch/2
    const start=mid*TAU/N
    const hole=z=>Array.from({length:48},(_,k)=>[cx+p.hole/2*Math.cos(start+k*TAU/48),cy+p.hole/2*Math.sin(start+k*TAU/48),z])
    const h=hole(frontSide?0:4)
    // Open the polygon along the radial segment from ear tip to screw bore.
    // The curved shoulder is concave, so angular zipper triangulation folds.
    const poly=border.slice(span).concat(border.slice(0,span+1),[h[0]],h.slice().reverse())
    const side=(a,b,c)=>(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
    const sq=(a,b)=>(a[0]-b[0])**2+(a[1]-b[1])**2
    while(poly.length>=3){
      let at=-1,best=0
      for(let i=0,m=poly.length;i<m;i++){
        const a=poly[(i+m-1)%m],b=poly[i],c=poly[(i+1)%m]
        const quality=side(a,b,c)/(sq(a,b)+sq(b,c)+sq(a,c))
        if(!(quality>best))continue
        if(poly.some(d=>d!==a&&d!==b&&d!==c&&side(a,b,d)>=-1e-9&&
          side(b,c,d)>=-1e-9&&side(c,a,d)>=-1e-9))continue
        best=quality;at=i
      }
      if(at<0)throw Error('无法构造螺丝耳')
      const m=poly.length
      tri(poly[(at+m-1)%m],poly[at],poly[(at+1)%m],frontSide)
      poly.splice(at,1)
    }
    if(frontSide)bridge(h,hole(4),true)
  }
 }
 plate(ins[0],front,true);plate(outerStart,rear,false);bridge(front,rear)
 const last=part==='base'?zs.findIndex(z=>z>=9):zs.length-1
 let outside=outerStart
 // First regular exterior ring must be beyond all four-mm ear seats.
 for(let j=1;j<=last;j++){
   zone=2;bridge(ins[j-1],ins[j],true)
   if(zs[j]<=4)continue
   const next=section(p,zs[j],true)
   zone=1;bridge(outside,next);outside=next
 }
 zone=3;bridge(outside,ins[last])
 return mesh
}
function area(loop){
 return .5*loop.reduce((sum,[x,y],i)=>{const v=loop[(i+1)%loop.length];return sum+x*v[1]-y*v[0]},0)
}
function normal(a,b,c){
 const [x,y,z]=b.map((v,i)=>v-a[i]),[u,v,w]=c.map((v,i)=>v-a[i])
 let n=[y*w-z*v,z*u-x*w,x*v-y*u],m=Math.hypot(...n)
 if(m<1e-10)throw Error('零面积三角面')
 return n.map(e=>e/m)
}
function stl(tris){
 let buffer=new ArrayBuffer(84+50*tris.length),view=new DataView(buffer),i=84
 view.setUint32(80,tris.length,true)
 for(let [a,b,c] of tris){
    for(let v of [...normal(a,b,c),...a,...b,...c]){view.setFloat32(i,v,true);i+=4}
    i+=2
 }
 return buffer
}

// A fixed native polyhedron for assembly in OpenSCAD. Adjust before export.
function indexed(triangles) {
 const vertices=[], ids=new Map(),faces=[]
 function id(a){
  const key=a.join(',')
  if(!ids.has(key)){ids.set(key,vertices.length);vertices.push(a)}
  return ids.get(key)
 }
 for(let [a,b,c,g] of triangles)faces.push([id(a),id(b),id(c),g])
 return {vertices,faces}
}
function asScad(mesh,p,part) {
 const {vertices,faces}=indexed(mesh)
 const pts=vertices.map(a=>'['+a.map(v=>Number(v.toFixed(7))).join(',')+']').join(',\n')
 const fs=faces.map(([a,b,c])=>'['+a+','+c+','+b+']').join(',\n')
 return '// T10 V5 | mm | '+part+' | fixed mesh, edit in T10_V5.html before export\n// '+JSON.stringify(p)+
  '\nmodule T10_V5(){\npolyhedron(points=[\n'+pts+'\n], faces=[\n'+fs+'\n],convexity=12);\n}\nT10_V5();\n'
}
if(typeof module!=='undefined')module.exports={V5,N,profile,validate,stations,rim,section,area,build,normal,stl,indexed,asScad}
