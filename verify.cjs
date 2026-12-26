"use strict";
// Exact coefficient check for the scalar inequality in Section 5.
// Run with "node verify.cjs". No packages, files, or network access are needed.
// Coordinates are [u,h,x,y,z], with physical variables in the chart u=1.
const assert = require("node:assert/strict");
const [u,h,x,y,z] = Array.from({length:5}, (_,i) =>
    Array.from({length:5}, (_,j) => Number(i === j)));
const ds = [x,y,z];
const plus = (a,b) => a.map((v,i) => v+b[i]);
const sub = (a,...bs) => a.map((v,i) => v-bs.reduce((s,b) => s+b[i],0));
const mul = (a,t) => a.map(v => v*t);
const dot = (a,b) => a.reduce((r,v,i) => r+v*b[i],0);
const gcd = (a,b) => b ? gcd(b,a%b) : Math.abs(a);
const hs = ds.map(d => sub(h,d));
const ts = ds.map(d => sub(plus(h,d),u));
const cs = ds.map(d => sub(u,d));
const cuts = [
    ...ts, sub(plus(h,y),u,x), sub(h,x,z), sub(h,y,z),
    sub(h,cs[0],cs[2]), sub(h,cs[1],cs[2])
];

// Subdivision uses small integers. Nonnegative coordinates are bounded
// by u <= 16. Each cut has L1 norm at most 5, so even before taking a
// gcd, coordinates of new rays are bounded by 2 * 80 * 16.
function* subdivide(V,i=0) {
    for (const v of V) {
        assert(0 < v[0] && v[0] <= 16);
        assert(v.every(t => Number.isInteger(t) && t >= 0 && t <= v[0]));
        assert(v[2] <= v[3]);
    }
    for (; i<cuts.length; i++) {
        const a = V.map(v => dot(cuts[i],v));
        const p = a.indexOf(Math.min(...a)), q = a.indexOf(Math.max(...a));
        if (a[p] >= 0 || a[q] <= 0) continue;
        const w = plus(mul(V[p],a[q]), mul(V[q],-a[p]));
        const g = w.reduce(gcd), v = w.map(t => t/g);
        assert.equal(dot(cuts[i],v),0);
        for (const j of [p,q]) {
            const child = V.slice();
            child[j] = v;
            yield* subdivide(child,i);
        }
        return;
    }
    yield V;
}
function* permute(a) {
    if (!a.length) yield [];
    for (const i of a)
        for (const p of permute(a.filter(j => j !== i))) yield [i,...p];
}
function* simplices() {
    for (const order of permute([1,2,3,4])) {
        if (order.indexOf(2) < order.indexOf(3)) continue;
        const V = [u];
        for (const i of order) {
            const w = V.at(-1).slice();
            w[i] = 1;
            V.push(w);
        }
        yield* subdivide(V);
    }
}

// Homogeneous polynomials in five lambda variables. In degree n the
// fifth exponent is n-i-j-k-l, so the first four give an additive
// monomial key in radix 20. All exponents are at most 18.
const keys = [], index = [], cache = [];
for (let n=0; n<=18; n++) {
    const row = [];
    for (let i=0; i<=n; i++)
        for (let j=0; j<=n-i; j++)
            for (let k=0; k<=n-i-j; k++)
                for (let l=0; l<=n-i-j-k; l++)
                    row.push(i+20*j+400*k+8000*l);
    keys.push(row);
    index.push(new Map(row.map((key,i) => [key,i])));
    cache.push([]);
}
function targets(a,b) {
    if (cache[a][b]) return cache[a][b];
    const m = index[a+b];
    assert(m && m.size <= 65535);
    cache[a][b] = keys[a].map(r => Uint16Array.from(keys[b].map(s => {
        const j = m.get(s+r);
        assert(j !== undefined);
        return j;
    })));
    return cache[a][b];
}
function blank(n) {
    const p = new Array(keys[n].length).fill(0n);
    p.degree = n;
    return p;
}
function prod(p,q,...more) {
    if (q === undefined) return p;
    if (q.degree < p.degree) [p,q] = [q,p];
    const T = targets(p.degree,q.degree), r = blank(p.degree+q.degree);
    for (let i=0; i<p.length; i++) {
        const t = p[i], row = T[i];
        if (t) for (let j=0; j<q.length; j++) r[row[j]] += t*q[j];
    }
    return more.length ? prod(r,...more) : r;
}
function pow(p,n) {
    assert(n >= 1);
    let r = p;
    for (let i=1; i<n; i++) r = prod(p,r);
    return r;
}
// sum(c1,p1,c2,p2,...) is the linear combination of polynomials pi.
function sum(...args) {
    const r = blank(args[1].degree);
    for (let i=0; i<args.length; i+=2) {
        const q = args[i+1], s = BigInt(args[i]);
        assert.equal(q.degree,r.degree);
        for (let j=0; j<r.length; j++) r[j] += s*q[j];
    }
    return r;
}

function polynomial(rays) {
    // Degree-one keys occur in reverse variable order.
    function L(v) {
        const r = blank(1);
        for (let i=0; i<5; i++) r[4-i] = BigInt(dot(v,rays[i]));
        return r;
    }
    function pos(v) {
        const p = L(v);
        if (p.some(t => t<0n)) {
            assert(!p.some(t => t>0n));
            return blank(1);
        }
        return p;
    }
    const U=L(u), H=L(h), D=ds.map(L), B=cs.map(L);
    const A=hs.map(pos), T=ts.map(pos);
    const V=sum(5,pow(U,2),-5,prod(U,H),1,pow(H,2));
    const H3=pow(H,3), H4=prod(H3,H), H5=prod(H4,H), U2=pow(U,2);
    const HH=[];
    for (let i=0; i<3; i++) {
        const Q = sum(2,prod(H3,D[i],B[i]));
        const R = sum(2,Q,-1,prod(U,sum(1,H4,-1,pow(A[i],4),-1,pow(T[i],4))));
        const J = sum(5,prod(U,R),-5,prod(H,Q),
                      2,prod(U,sum(1,H5,-1,pow(A[i],5),-1,pow(T[i],5))));
        HH.push(sum(20,prod(V,Q,R),-1,prod(J,J)));
    }
    const K = sum(1,prod(H3,B[0],B[0]),-1,prod(pow(A[0],3),U2));
    // These are the numerators of f or g with denominator 2 h^3 b_i b_j.
    function F(i,j,opposite) {
        const P = sum(2,prod(H3,B[i],B[j]));
        const Z = opposite ?
            sum(1,H3,-1,pow(T[i],3),-1,pow(T[j],3),
                1,pow(pos(sub(h,ds[i],ds[j])),3),
                1,pow(pos(sub(h,cs[i],cs[j])),3)) :
            sum(1,pow(A[i],3),1,pow(A[j],3),
               -1,pow(pos(sub(plus(h,ds[j]),u,ds[i])),3));
        return sum(1,P,-1,prod(Z,U2));
    }
    // Twice the mixed inequality, multiplied by M:
    // 3Hx+3Hy+2Hz + (x-y)kx - 2(x+z)fxy - 2x gyz - 2y gxz.
    const [X,Y,Z]=D, [l,r,s]=B;
    const R=sum(1,prod(sum(1,X,-1,Y),K,r,r,s,s),
               -1,prod(sum(1,X,1,Z),F(0,1,false),l,r,s,s),
               -1,prod(X,F(1,2,true),l,l,r,s),
               -1,prod(Y,F(0,2,true),l,r,r,s));
    return sum(3,prod(HH[0],Y,r,r,Z,s,s),
               3,prod(HH[1],X,l,l,Z,s,s),
               2,prod(HH[2],X,l,l,Y,r,r),
              80,prod(R,X,Y,Z,V,H3));
}

let count=0, positive=0, lists=0, height=0;
for (const rays of simplices()) {
    const P=polynomial(rays);
    assert.equal(P.degree,18);
    assert.equal(P.length,7315);
    assert(!P.some(n => n<0n));
    assert(P.some(n => n>0n));
    count += P.length;
    positive += P.filter(n => n>0n).length;
    height = Math.max(height,...rays.map(v => v[0]));
    lists++;
}
assert.deepEqual([lists,height,count,positive],[799,16,5844685,5353515]);
console.log("Final lists:",lists);
console.log("Largest ray height:",height);
console.log("Total coefficients:",count);
console.log("Positive:",positive);
console.log("Zero:",count-positive);
console.log("Negative: 0");
