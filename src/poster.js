// Optional companion drawing. Requires sharp and Noto Sans CJK SC.
const fs=require('node:fs'),sharp=require('sharp')
const {preview}=require('../tests/offline')
const {V5,rim,section}=require('./shape')
const view=preview(1190,1000)
const dark='#0d3044',teal='#007766',muted='#45657a',orange='#ab5316',edge='#d6e3e9'
const T=(x,y,t,size=16,color=dark,w=500,anchor='start')=>
 '<text x="'+x+'" y="'+y+'" font-size="'+size+'" font-weight="'+w+'" fill="'+color+'" text-anchor="'+anchor+'">'+t+'</text>'
const rect=(x,y,w,h,c='white',s='none',r=0)=>'<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'" rx="'+r+'" fill="'+c+'" stroke="'+s+'"/>'
const line=(x,y,X,Y,c=edge,w=1,d='none')=>'<path d="M'+x+' '+y+' L'+X+' '+Y+'" stroke="'+c+'" stroke-width="'+w+'" stroke-dasharray="'+d+'"/>'
const poly=(points,c,s='none',w=1,closed=true)=>'<path d="M'+points.map(p=>p.join(' ')).join('L')+(closed?'Z':'')+'" fill="'+c+'" stroke="'+s+'" stroke-linejoin="round" stroke-width="'+w+'"/>'
const circle=(x,y,r,c,s='none')=>'<circle cx="'+x+'" cy="'+y+'" r="'+r+'" stroke="'+s+'" fill="'+c+'"/>'
const mid=(x,y,t,s=15,c=muted,w=500)=>T(x,y,t,s,c,w,'middle')
function inlet(){
 const X=601,Y=323,k=2.14
 const place=r=>r.map(([x,y])=>[X+k*x,Y+k*y])
 const R=rim(V5),inn=section(V5,0)
 let s=rect(X-60*k,Y-60*k,120*k,120*k,'#f4f7f9',edge,5)
 s+=poly(place(R.front),'#34566b')+poly(place(inn),'#edf9f6',teal,1.5)
 const old=fs.readFileSync('reference/T10_V4_duct_trial.stl'),a=new Map()
 for(let j=84;j<old.length;j+=50)for(let i=0;i<3;i++){
   let v=j+12+i*12,x=old.readFloatLE(v),y=old.readFloatLE(v+4),z=old.readFloatLE(v+8)
   if(z===0&&y<=41.81&&Math.hypot(x,y)<=56.01)a.set(x+','+y,[x,y])
 }
 const oldMouth=Array.from(a.values()).sort((a,b)=>Math.atan2(a[1],a[0])-Math.atan2(b[1],b[0]))
 s+=poly(place(oldMouth),'white','#93adba',1.1)
 for(const sign of [-1,1])s+=circle(X+k*sign*52.5,Y-k*52.5,2.3*k,'white')
 s+=line(X-52.5*k,Y-52.5*k-10,X-52.5*k,166,muted)+line(X+52.5*k,Y-52.5*k-10,X+52.5*k,166,muted)
 s+=line(X-52.5*k,170,X-24,170,muted)+line(X+52.5*k,170,X+24,170,muted)+mid(X,175,'105',15,dark,600)
 s+=line(X-102,Y,X+102,Y,'#9bb1bc',1,'4 4')+line(X,Y-78,X,Y+78,'#9bb1bc',1,'4 4')
 s+=rect(X-18*k,Y-13*k,14*k,62*k,teal)+rect(X-16*k,Y-11*k,10*k,58*k,'#ddf8f0')
 s+=line(X-11*k,Y+18*k,X+22,Y+18*k,teal,1.4)+T(X+26,Y+18*k+6,'10 × 58',14,teal,600)
 s+=mid(X,227,'新增开口',12,teal,600)
 s+=mid(X,438,'封边',12,'#fff',600)
 return s
}
function graph(){
 const data=fs.readFileSync('docs/sections.csv','utf8').trim().split('\n').slice(1).map(r=>r.split(',').map(Number))
 const x=z=>91+z*6.17, y=a=>748-a*.014
 let s=''
 for(let a of [0,3000,6000,9000]){
   s+=line(x(0),y(a),x(85.5),y(a))+T(x(0)-10,y(a)+5,a,13,muted,500,'end')
 }
 for(let z of [0,20,40,60,85.5])s+=mid(x(z),769,z,13,muted)
 s+=poly(data.filter(a=>a[1]>0).map(r=>[x(r[0]),y(r[1])]),'none','#9bafbc',2.5,false)
 s+=poly(data.map(r=>[x(r[0]),y(r[2])]),'none',teal,2.7,false)
 s+=circle(x(0),y(data[0][2]),3,teal)+circle(x(85.5),y(580),3,teal)
 s+=T(104,620,'9,200',14,teal,700)+T(575,730,'580',14,teal,700)
 s+=line(425,634,450,634,'#9bafbc',2.5)+T(457,639,'V4',14,muted)+line(507,634,532,634,teal,2.5)+T(539,639,'V5',14,teal)
 return s
}
async function main(){
 let svg='<svg xmlns="http://www.w3.org/2000/svg" width="2400" height="1672" viewBox="0 0 1200 836" font-family="Noto Sans CJK SC">'
 svg+=rect(0,0,1200,836,'#eff5f7')+T(32,51,'T10 单卡导风罩',29,dark,700)+T(282,50,'V5',27,teal,700)
 svg+=T(1165,49,'厚尚 4U410　 /　 科脑 X99 T8D　 /　 120 mm 前扇　　　单位 mm',16,muted,500,'end')
 for(const x of [28,415,802])svg+=rect(x,83,370,445,'white',edge,14)
 svg+=T(50,121,'01   显卡端',19,dark,700)+T(50,148,'出口加长 1 mm，橙色为供电示意',15,muted)
 svg+=T(437,121,'02   风扇端',19,dark,700)+T(437,148,'从风扇朝显卡看，浅绿色为新增开口',15,muted)
 svg+=T(824,121,'03   侧面轮廓',19,dark,700)+T(824,148,'气流从左向右，上方为机盖',15,muted)
 svg+=inlet()
 svg+=mid(213,501,'出口向硬盘侧偏 11，向主板偏 18')+mid(600,501,'上排双孔 Ø4.6，底部贴框封边厚 1.8')
 svg+=line(887,460,1087,460,muted)+line(887,454,887,466,muted)+line(1087,454,1087,466,muted)+rect(953,448,68,22)+mid(987,465,'85.5',15,dark,700)
 svg+=mid(987,501,'上壁在距风扇 36 mm 处转平，避让 8-pin')
 svg+=rect(28,545,626,263,'white',edge,14)+rect(671,545,501,263,'white',edge,14)
 svg+=T(50,580,'04   沿风向的净截面积',19,dark,700)+T(634,580,'mm²',15,muted,500,'end')
 svg+=graph()+mid(345,794,'距风扇出风框的距离（mm）',13,muted)
 svg+=T(696,580,'05   打印与试配',19,dark,700)
 for(const [i,label,note] of [[0,'大口着床，打印一件','建议 0.4 喷嘴，0.12–0.16 层高，至少 3 道墙。'],[1,'先核对风扇下方的线束','前 1.8 mm 封边需贴框，之后保留 SATA 上方净空。'],[2,'开口面积增加约 13%','风量和温度需要在相同转速和负载下另行验证。']]){
   svg+=T(696,618+i*67,label,16,i===2?orange:teal,700)+T(696,642+i*67,note,14,muted)
 }
 const parts=[]
 for(let [yaw,pit,cx,cy,w,h] of [[125,19,213,321,320,307],[90,0,987,312,300,278]]){
   view.run('yaw='+yaw+';pit='+pit+';showPlug=true;draw()')
   let {data,width,height}=view.frame()
   const out=await sharp(Buffer.from(data),{raw:{width,height,channels:4}}).trim({threshold:1}).resize({width:w*2,height:h*2,fit:'inside'}).png().toBuffer({resolveWithObject:true})
   parts.push({input:out.data,top:Math.round(2*cy-out.info.height/2),left:Math.round(2*cx-out.info.width/2)})
 }
 await sharp(Buffer.from(svg+'</svg>')).composite(parts).png().toFile('docs/T10_V5.png')
}
main().catch(e=>{console.error(e);process.exitCode=1})
