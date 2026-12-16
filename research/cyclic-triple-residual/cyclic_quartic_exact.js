// Exact-target genus-16 multisection, using the genus-four seed.
// Binary coefficients in increasing second exponent. All residues modulo five.
"use strict"
function check(c) {if (!c) throw Error("Failed exact-target check")}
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

// The conic m^2 = 3(a^2-b^2).
const a=[1,0,3],b=[1,0,2],m=[0,1,0]
const times=(f,j)=>f.map(c=>c*j%5), A=mul(a,a),B=mul(b,b)
const D=add(times(mul(a,a,b),2),mul(b,b,b),4),Y=mul(m,m,m)
const v=add(times(add(A,B),2),mul(a,b)),p=add(times(add(A,B),2),mul(a,b),4)
const x=mul(m,a), y=mul(m,b), rr=mul(m,D)
const J=add(mul(p,p,p),mul(v,x,y))
const h1=add(D,Y),h2=add(D,Y,4)
const deriv=f=>f.slice(1).map((c,i)=>c*(i+1)%5)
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
// The degree-12 collision divisor, up to a unit, and normal motion tests.
const H=mul(h1,h2), base=[v,p,x,y]
const zero=n=>Array(n).fill(0)
function modH(f) {
 const r=f.concat(zero(12))
 for(let i=r.length-1;i>=12;--i){
  let q=4*(H[12]**3)*r[i]%5
  H.forEach((x,j)=>r[i-12+j]=(r[i-12+j]+q*x)%5)
 }
 return r.slice(0,12)
}
const grad=base.map(f=>mul(f,f,f,f,f)).concat([mul(D,m,m,m,m,m)])
function pair(row) {
 return grad.map((g,i)=>modH(mul(g,row[i]))).reduce((a,b)=>add(a,b))
}
function dx(f,j) {return j?deriv(f):f.slice(0,-1).map((c,i)=>(f.length-1-i)*c%5)}
const rows=[]
for(let j=0;j<2;j++)for(let k=1;k<=6;k++){
 let pol=base.concat([rr]).map(f=>dx(f,j))
 let obs=pol.slice(0,4).flatMap(f=>Array.from({length:3},(_,i)=>f[k-1-i]||0))
 let row=pol.map(f=>f.slice(k))
 rows.push(obs.concat(pair(row)))
}
rows.push(zero(12).concat(modH(grad[4])))

// Four quartics, a quadratic and a sextic substituted into the Fermat equation.
const jac=[]
for(const [j,g] of base.concat([m,D]).entries())for(let i=0;i<g.length;i++){
 const w=g.map((a,h)=>Number(i===h))
 if(j<4) jac.push(mul(w,g,g,g,g,g))
 if(j===4) jac.push(mul(w,D,D,m,m,m,m,m))
 if(j===5) jac.push(add(times(mul(w,D,D,D),4),mul(w,D,m,m,m,m,m,m),2))
}

function coprime(f,g) {
 const [n,h]=gcd(f,g)
 return n===0 && h.length===1
}
check(String(mul(m,m))===String(times(add(A,B,4),3)))
check(String(v)==="0,0,0,0,2" && String(p)==="3,0,0,0,0")
check(String(x)==="0,1,0,3,0" && String(y)==="0,1,0,2,0")
check(String(D)==="1,0,0,0,0,0,3")
check(coprime(D,m) && coprime(D,J) && coprime(D,deriv(D)))
check(coprime(H,mul(rr,J)) && coprime(H,deriv(H)))
const sixth=f=>mul(f,f,f,f,f,f)
const residual=base.map(sixth).reduce((r,w)=>add(r,w),add(mul(D,D,D,D),mul(D,D,Y,Y)))
check(residual.every(c=>!c))
check([0,1].every(j=>pair(base.concat([rr]).map(f=>dx(f,j))).every(c=>!c)))
check(rank(rows.map(r=>r.slice(0,12)))===12 && rank(rows)===13)
check(jac.length===30 && rank(jac)===25)
console.log("Genus-16 exact seed, normal ranks 12/13, binary rank 25 on 30 variables.")
