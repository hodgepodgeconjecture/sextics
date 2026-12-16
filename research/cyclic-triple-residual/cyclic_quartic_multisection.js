// A trigonal multisection with positive trace and its local deformation obstruction.
// All binary coefficients are in ascending order on the chart (1,t).
// Arithmetic is modulo 5 except for the one explicitly divided congruence.
"use strict"
function check(c) { if (!c) throw Error("Failed multisection check") }
const seed = [[2,0,0,0,0,0,2],[3,0,0,0,4,0,3],[1,1,2,4,1,1,1],[1,4,2,1,1,4,1]]
const R=[[0,1,1,3],[1,0,0,0],[0,1,2,4],[0,3,4,1]]
const [v,p,x,y]=R.map(row=>seed[0].map((_,i)=>row.reduce((s,a,j)=>s+a*seed[j][i],0)%5))
const u=[0,1,0], l=[1,0,1,0,1], d=[0,1,0,0,0,1,0]
function mul(...fs) {
 return fs.reduce((a,b)=>{
  const c=Array(a.length+b.length-1).fill(0);
  a.forEach((q,i)=>b.forEach((r,j)=>c[i+j]=(c[i+j]+q*r)%5))
  return c
 },[1])
}
const add=(a,b,r=1)=>a.map((c,i)=>(c+r*b[i])%5)
function trim(f) {let a=f.slice();while(a.length&&!a.at(-1))a.pop();return a}
function gcd(f,g) {
 let a=trim(f), b=trim(g)
 const infinity=Math.min(f.length-a.length,g.length-b.length)
 while(b.length) {
   while(a.length>=b.length) {
      let factor=(4*a.at(-1)*(b.at(-1)**3))%5
      b.forEach((v,i)=>{let j=i+a.length-b.length;a[j]=(a[j]+factor*v)%5})
      a=trim(a)
   }
   let c=b;b=a;a=c
 }
 return [infinity,a]
}
const X=mul(d,u,u,u), Y=mul(l,l,l), J=add(mul(p,p,p),mul(v,x,y))
const deriv=f=>f.slice(1).map((c,i)=>c*(i+1)%5)
const h1=add(X,Y),h2=add(X,Y,4)
// First derivatives of F0 and of the two moving evaluations.
const rev = a=>a.slice().reverse()
const plus=n=>Array.from({length:n/2+1},(_,i)=>Array.from({length:n+1},(_,j)=>Number(j===i||n-j===i)))
const vars=[v,p,x,y,l,u,d], mov=[]
for(const j of [0,1,2,4,5,6]) {
 for(const b of (j===2?Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>Number(i===j))):plus(vars[j].length-1))) {
   const change=vars.map(w=>w.map(()=>0));change[j]=b;if(j===2)change[3]=rev(b)
   const [V,P,Q,S,L,U,D]=change
   const f=add(add(add(mul(v,v,v,v,v,V),mul(p,p,p,p,p,P)),add(mul(x,x,x,x,x,Q),mul(y,y,y,y,y,S))),add(add(mul(d,d,d,d,u,u,u,u,u,U),mul(d,d,l,l,l,l,l,L)),add(mul(d,d,d,u,u,u,u,u,u,D).map(w=>4*w%5),mul(d,l,l,l,l,l,l,D),2)))
   const j0=(3*p[0]**2*P[0]+V[0]*x[0]*y[0]+v[0]*(Q[0]*y[0]+S[0]*x[0])+4*D[0])%5
   const u0=(U[0]+4*D[0])%5
   mov.push(f.slice(0,19).concat([j0,u0]))
 }
}
function rank(rows) {
 const a=rows.map(r=>r.slice())
 let h=0
 for(let j=0;j<a[0].length;j++){
   let i=a.findIndex((r,k)=>k>=h&&r[j])
   if(i===-1)continue
   let b=a[i];a[i]=a[h];a[h]=b
   for(let k=h+1;k<a.length;k++){
     let w=4*a[k][j]*(b[j]**3)%5
     a[k]=add(a[k],b,w)
   }
   h++
 }
 return h
}

// Cech computation of N(-12) with a degree-24 restriction.
const H=mul(h1,h2), base=[v,p,x,y], rr=mul(d,u,l)
const zero=n=>Array(n).fill(0)
function modH(f) {
 const r=f.concat(zero(24))
 for(let i=r.length-1;i>=24;--i){
  let q=4*(H[24]**3)*r[i]%5
  H.forEach((x,j)=>r[i-24+j]=(r[i-24+j]+q*x)%5)
 }
 return r.slice(0,24)
}
const grad=base.map(f=>mul(u,f,f,f,f,f)).concat([mul(d,l,l,l,l,l)])
function pair(row) {
 return grad.map((g,i)=>modH(mul(g,row[i]))).reduce((a,b)=>add(a,b))
}
function dx(f,j) {return j?deriv(f):f.slice(0,-1).map((c,i)=>(f.length-1-i)*c%5)}
const rows=[]
for(let j=0;j<2;j++)for(let k=1;k<=10;k++){
 let pol=base.concat([rr]).map(f=>dx(f,j))
 let obs=pol.slice(0,4).flatMap(f=>Array.from({length:5},(_,i)=>f[k-1-i]||0))
 let row=pol.map(f=>f.slice(k))
 rows.push(obs.concat(pair(row)))
}
rows.push(zero(20).concat(modH(grad[4])))

// Evaluate F_I/5 modulo five at the integer seed representatives.
function big(...fs) {
 return fs.reduce((a,b)=>{let c=zero(a.length+b.length-1);a.forEach((x,i)=>b.forEach((y,j)=>c[i+j]=(c[i+j]+x*y)%25));return c},[1])
}
const sixth=f=>big(f,f,f,f,f,f)
const lift=[...base.map(sixth),big(d,d,d,d,sixth(u)),big(d,d,sixth(l))]
const mixed=[mul(d,d,u,u,u,J),mul(rr,rr,x,y),mul(rr,v,x,x,x),mul(rr,v,y,y,y),mul(rr,p,p,p,x),mul(rr,p,p,p,y),mul(v,p,p,p,x,y)]
const residual=zero(37).map((_,i)=>lift.reduce((s,r)=>s+r[i],0)/5+3*mixed.reduce((s,r)=>s+r[i],0)).map(x=>x%5)

// Full 43-variable Jacobian at the Fermat point.
const jac=[]
for(let j=0;j<vars.length;j++)for(let i=0;i<vars[j].length;i++) {
  const f=vars[j].map((c,k)=>Number(i===k))
  if(j<4)jac.push(mul(f,...Array(5).fill(vars[j])))
  if(j===4)jac.push(mul(f,d,d,...Array(5).fill(l)))
  if(j===5)jac.push(mul(f,d,d,d,d,...Array(5).fill(u)))
  if(j===6)jac.push(add(mul(f,d,d,d,...Array(6).fill(u)).map(c=>4*c%5),mul(f,d,...Array(6).fill(l)),2))
}

function coprime(f,g) {
 const [n,h]=gcd(f,g)
 return n===0 && h.length===1
}
function evenDerivative(f) {return f.slice(0,-1).map((c,i)=>c*(f.length-1-i)%5)}
const shift=mul(x,add(mul(v,x,x),mul(p,p,p)))
check(H[24] && H[0] && coprime(X,Y) && coprime(h1,h2))
check(coprime(h1,deriv(h1)))
check(gcd(h2,deriv(h2))[1].join(",")==="4,0,1")
check(coprime(H,mul(rr,J,shift)))
check(coprime(d,l) && coprime(l,u) && coprime(l,deriv(l)))
check(coprime(evenDerivative(d),deriv(d)))
check(gcd(d,J)[0]===1 && gcd(d,J)[1].join(",")==="0,1")
check(d[1]===1 && J[1]===1 && u[1]===1)
check([v,p,l,u,d].every(f=>String(f)===String(rev(f))) && String(x)===String(rev(y)))
// Immersion and birationality of the base projection.
const minor=(f,g)=>add(mul(dx(f,0),dx(g,1)),mul(dx(f,1),dx(g,0)),4)
check(coprime(minor(v,p),minor(v,x)))
const atOne=f=>f.reduce((a,b)=>(a+b)%5,0)
const wedge=f=>add(f.map(t=>t*atOne(v)%5),v,4*atOne(f))
const fiber=gcd(wedge(p),wedge(x))
check(atOne(v) && !fiber[0] && fiber[1].length===2)
// Pivot in the reflection-fixed chart, variation of J at the moving root,
// and the first forced change of u at that root.
const fixed=mov.map(r=>r.slice(0,19))
const augmentedU=mov.map(r=>r.slice(0,19).concat(r[20]))
check(mov.length===24 && rank(fixed)===19)
check(rank(mov.map(r=>r.slice(0,20)))===20)
check(residual.every(Number.isInteger) && String(residual)===String(rev(residual)))
check(rank(augmentedU)===19 && rank(augmentedU.concat([residual.slice(0,19).concat(0)]))===20)
// In the normal bundle computation the two derivatives pair to zero mod H.
check([0,1].every(j=>pair(base.concat([rr]).map(f=>dx(f,j))).every(c=>c===0)))
check(rank(rows.map(r=>r.slice(0,20)))===19 && rank(rows)===21)
check(rank(jac)===36 && rank(jac.concat([mul(rr,shift)]))===37)
console.log("Discriminant and lift checks passed. Normal ranks 19/21, map ranks 36/37.")
