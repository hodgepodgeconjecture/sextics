// Exact finite-field replay for cyclic-quartic-limit.md. Run with Node.js.
// No dependencies. The encoding a+5b represents a+b sqrt(2) over F5.
"use strict"

function check(condition) {
    if (!condition) throw Error("Failed exact check")
}
const field = Array.from({length: 25}, (_, i) => i)
const table = f => field.map(i => Uint8Array.from(field, j => f(i%5, (i/5)|0, j%5, (j/5)|0)))
const sum = table((a,b,c,d) => (a+c)%5 + 5*((b+d)%5))
const mul = table((a,b,c,d) => (a*c+2*b*d)%5 + 5*((b*c+a*d)%5))
const inv = field.map(i => field.find(j => mul[i][j] === 1))
const times = (...args) => args.reduce((x,y) => mul[x][y], 1)
const neg = x => mul[4][x]
const sub = (x,y) => sum[x][neg(y)]
const pow = (x,n) => times(...Array(n).fill(x))
check(inv.slice(1).every(Boolean))

// Sparse polynomials with three exponents in base 32, total degree below 32.
const mono = (i,v=1) => new Map(v ? [[i,v]] : [])
const C = v => mono(0,v)
function addTerm(p, i, v) {
    const r = sum[p.get(i) || 0][v]
    if (r) p.set(i,r)
    else p.delete(i)
}
function add(...ps) {
    const r = new Map()
    for (const p of ps) for (const [i,v] of p) addTerm(r,i,v)
    return r
}
function prod(...ps) {
    let p = C(1)
    for (const q of ps) {
        const r = new Map()
        for (const [i,x] of p) for (const [j,y] of q) addTerm(r,i+j,mul[x][y])
        p = r
    }
    return p
}
const scale = (v,p) => prod(C(v),p)
const diff = (p,q) => add(p,scale(4,q))
const degree = p => Math.max(...Array.from(p.keys(), i => (i%32)+((i>>5)%32)+(i>>10)))
function scalar(p) {
    check(!p.size || (p.size===1 && p.has(0)))
    return p.get(0) || 0
}

// Products of binary forms, stored with increasing exponent on m.
function forms(...fs) {
    let row = [C(1)]
    for (const f of fs) {
        const next = Array.from({length: row.length+f.length-1}, () => C(0))
        row.forEach((p,i) => f.forEach((q,j) => next[i+j] = add(next[i+j],prod(p,q))))
        row = next
    }
    return row
}
const power = (f,n) => forms(...Array(n).fill(f))

// Find 1 in the span of monomial multiples of the equations through the bound.
// Each stored row is monic in its largest surviving column. Column 0 is 1.
function unit(eqs, variables, bound) {
    check(bound<32 && [1,2,3].includes(variables))
    const levels = [], cols = []
    let n=0
    for (let d=0; d<=bound; ++d) {
        const level=[]
        for (let i=0; i<=d; ++i) for (let j=0; j<=d-i; ++j) {
            const k=d-i-j
            if ((variables<3 && k) || (variables<2 && j)) continue
            const key=i+32*j+1024*k
            cols[key]=n++
            level.push(key)
        }
        levels.push(level)
    }
    const basis = []
    let rank = 0
    for (let d=0; d<=bound; ++d) for (const eq of eqs) {
        if (!eq.size) continue
        for (const shift of levels[d-degree(eq)] || []) {
            const v = new Uint8Array(n)
            let p = -1
            for (const [i,w] of eq) {
                const pos = cols[i+shift]
                check(pos!==undefined)
                v[pos]=w
                p=Math.max(p,pos)
            }
            for (; p>=0; --p) {
                if (!v[p]) continue
                if (p===0) return [d,rank+1]
                if (!basis[p]) {
                    const m=mul[inv[v[p]]]
                    for (let j=0; j<=p; ++j) v[j]=m[v[j]]
                    basis[p]=v
                    ++rank
                    break
                }
                const m=mul[neg(v[p])], b=basis[p]
                for (let j=0; j<=p; ++j) v[j]=sum[v[j]][m[b[j]]]
            }
        }
    }
    throw Error("No constant pivot")
}

const x=5, y=6
const s=[C(1),C(1)], t=[C(x),C(y)], H=[C(0),C(1),C(0)]
const ss=power(s,2), tt=power(t,2)
const A=ss.map((p,i)=>diff(p,tt[i]))
const a=scalar(A[0]), c=scalar(A[2])
const D=forms(ss,tt,ss.map((p,i)=>add(p,tt[i])))
const D0=scalar(D[0]), D6=scalar(D[6])
const V=[mono(1),mono(32),mono(1024)]
const I=[0,1,2,3,4,8,9,10,11,12]

function quadrics(U) {
    const out=[]
    for (const u of [U,U.slice().reverse()]) {
        out.push(add(prod(u[0],u[3]),prod(u[1],u[2])))
        out.push(add(prod(u[2],u[2]),scale(2,add(prod(u[0],u[4]),prod(u[1],u[3])))))
    }
    return out
}

function boundary() {
    check(a && c && D0 && D6 && x!==y)
    check(times(x,c)!==times(y,a))
    check(times(y,sum[1][pow(x,2)])!==times(x,sum[1][pow(y,2)]))
    check(times(pow(x,4),c,D6)!==times(pow(y,4),a,D0))
    const E=forms(D,power([C(1),mono(1),mono(32)],3))
    const test1=unit([diff(scale(a,E[2]),scale(c,E[0])),
                      diff(scale(pow(a,5),E[10]),scale(pow(c,5),E[0])),
                      diff(scale(pow(a,6),E[12]),scale(pow(c,6),E[0]))],2,12)
    function row(F) {
        const r=[0,1,2].map(i=>diff(scale(pow(a,5),F[10+i]),scale(pow(c,5),F[i])))
        return r.concat([F[3],F[9]])
    }
    const k=row(forms(H,H,power(A,4))).map(scalar)
    check(k[0]===times(pow(a,5),pow(c,4)))
    const test3=[]
    for (const B of [[C(1),mono(1),mono(32)],[C(0),mono(1),C(1)],[C(0),C(1),C(0)]]) {
        const e=row(forms(D,power(B,3)))
        test3.push(unit([1,2,3,4].map(i=>diff(scale(k[0],e[i]),scale(k[i],e[0]))),
                        B[0].size ? 2 : 1,12))
    }
    return {test1,test3}
}

function affine() {
    check(quadrics(power(V,3)).every(p => !p.size))
    const v6=power(V,6), v3=forms(A,H,H,power(V,3))
    const last=forms(ss,tt,power(H,4)), a6=power(A,6)
    const Q=I.map(i=>add(v6[i],v3[i],last[i]))
    // D U + (-d) A^6 = Q. First solve for the seven entries of U and -d.
    const M=I.map(i=>Array.from({length:7},(_,j)=>D[i-j] ? scalar(D[i-j]) : 0)
                            .concat([scalar(a6[i])]))
    for (let i=0; i<8; ++i) {
        const j=M.findIndex((row,k)=>k>=i && row[i])
        check(j>=i)
        const tmp=M[i], old=Q[i]
        M[i]=M[j]
        Q[i]=Q[j]
        M[j]=tmp
        Q[j]=old
        const v=inv[M[i][i]]
        M[i]=M[i].map(x=>mul[v][x])
        Q[i]=scale(v,Q[i])
        for (let k=0; k<10; ++k) if (k!==i) {
            const f=M[k][i]
            M[k]=M[k].map((x,j)=>sub(x,mul[f][M[i][j]]))
            Q[k]=diff(Q[k],scale(f,Q[i]))
        }
    }
    check(M.every((row,i)=>row.every((v,j)=>v===Number(i===j))))
    const eq=Q.slice(8).concat(quadrics(Q.slice(0,7)))
    check(eq.map(degree).join(",")==="6,6,12,12,12,12")
    const pivot=unit(eq,3,18)
    check(pivot[0]===18 && pivot[1]===1128)
    return pivot
}

console.log({boundary:boundary(), affine:affine()})
