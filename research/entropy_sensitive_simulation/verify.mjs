// Standalone exact finite controls, Node.js 18+. No implementation of the published contractor.
function assert(x,msg="assertion failed"){if(!x)throw Error(msg)}

function rng(seed){let s=seed>>>0;return n=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return (s>>>8)%n}}

function cart(arr){let out=[[]];for(const a of arr){const next=[];for(const x of out)for(const y of a)next.push([...x,y]);out=next}return out}

function range(n){return Array.from({length:n},(_,i)=>i)}

function binom(n,k){if(k<0||k>n)return 0n;let c=1n;for(let j=1;j<=k;j++)c=c*BigInt(n-j+1)/BigInt(j);return c}

function ways(n,k,A,exact=false){if(k<0)return 0n;if(exact)return binom(n,k)*BigInt(A-1)**BigInt(k);let z=0n;for(let j=0;j<=Math.min(n,k);j++)z+=binom(n,j)*BigInt(A-1)**BigInt(j);return z}

function distance(x,y){return x.reduce((z,a,i)=>z+Number(a!==y[i]),0)}

function encode(word,base,k,A,exact=false){let rank=0n,rem=k;for(let i=0;i<word.length;i++){for(let a=0;a<word[i];a++)rank+=ways(word.length-i-1,rem-Number(a!==base[i]),A,exact);rem-=Number(word[i]!==base[i]);assert(rem>=0,"word outside codec")}assert(!exact||rem===0,"incorrect exact weight");return rank}

function decode(rank,base,k,A,exact=false){assert(rank>=0n&&rank<ways(base.length,k,A,exact),"invalid code");let rem=k,out=[];for(let i=0;i<base.length;i++){let got=false;for(let a=0;a<A;a++){const d=Number(a!==base[i]),n=ways(base.length-i-1,rem-d,A,exact);if(rank<n){out.push(a);rem-=d;got=true;break}rank-=n}assert(got)}assert(rank===0n&&(!exact||rem===0));return out}

function addPoly(a,b,mod=null){const c=new Map(a);for(const [i,v] of b){let z=(c.get(i)||0n)+v;if(mod)z=((z%mod)+mod)%mod;if(z)c.set(i,z);else c.delete(i)}return c}

function mulPoly(a,b,mod=null){const c=new Map();for(const [i,x] of a)for(const [j,y] of b){let z=(c.get(i+j)||0n)+x*y;if(mod)z=((z%mod)+mod)%mod;if(z)c.set(i+j,z);else c.delete(i+j)}return c}

function evalPoly(p){let z=0n;for(const [i,v] of p)z+=v*(1n<<BigInt(i));return z}

function signedBits(x,shift=0){let a=x<0n?-x:x,sgn=x<0n?-1n:1n,i=0;const out=new Map();while(a){if(a&1n)out.set(shift+i,sgn);a>>=1n;i++}return out}

function tensorCheck(edges,tab,B,D){let W=edges.length,vertices=tab.length;const ports=tab.map((_,v)=>edges.map((e,i)=>e.includes(v)?i:-1).filter(i=>i>=0));const stride=1+vertices*(B-1);let P=BigInt(W+2);for(let v=0;v<vertices;v++)P+=BigInt(Math.ceil(Math.log2(B*(D+1))));const modulus=1n<<P;let direct=new Map(),packed=new Map();for(let mask=0;mask<2**W;mask++){let a=new Map([[0,1n]]),b=new Map([[0,1n]]);for(let v=0;v<vertices;v++){let idx=0;for(const e of ports[v])idx=idx*2+((mask>>e)&1);const coeffs=tab[v][idx];let f=new Map(),g=new Map();for(let j=0;j<coeffs.length;j++){let x=coeffs[j];assert(x>-(1n<<BigInt(B))&&x<(1n<<BigInt(B)));if(x)f.set(j,x);g=addPoly(g,signedBits(x,j*stride))}a=mulPoly(a,f);b=mulPoly(b,g,modulus)}direct=addPoly(direct,a);packed=addPoly(packed,b,modulus)}const recovered=new Map();for(const [j,c0] of packed){let c=c0>=modulus/2n?c0-modulus:c0;assert((c<0n?-c:c)<modulus/2n);let cost=Math.floor(j/stride),bit=j%stride;assert(cost<=vertices*D);recovered.set(cost,(recovered.get(cost)||0n)+c*(1n<<BigInt(bit)))}for(let j=0;j<=vertices*D;j++)assert((direct.get(j)||0n)===(recovered.get(j)||0n),"digit contraction mismatch");return {terms:packed.size,P:P.toString(),bits:vertices*B,values:direct}}

function buildPattern(p,b){const windows=p.map(row=>row.flatMap((h,j)=>[-1,0,1].map(x=>`${j}:${h+x}`))),links=[],last=new Map();for(let i=0;i<windows.length;i++)for(const key of windows[i]){if(last.has(key))links.push({id:links.length,key,from:last.get(key),to:i});last.set(key,i)}return {p,b,windows,links}}

function coarse(pos,b){return pos.map(x=>Math.floor(x/b))}

function same(a,b){return a.length===b.length&&a.every((x,i)=>x===b[i])}

function baseline(m,j,x){return m.init[j][x]??0}

function read(m,tapes,j,x){return tapes[j].has(x)?tapes[j].get(x):baseline(m,j,x)}

function blockWord(m,tapes,key,b){const [j,h]=key.split(":").map(Number);return range(b).map(i=>read(m,tapes,j,h*b+i))}

function blockBase(m,key,b){const [j,h]=key.split(":").map(Number);return range(b).map(i=>baseline(m,j,h*b+i))}

function moves(m,state,reads){if(state===m.accept||state===m.reject)return [{q:state,w:reads,m:Array(m.D).fill(0)}];return m.table[`${state}:${reads.join("")}`]}

function branches(m,c,n,visitor,local=false){if(!n){visitor(c);return}const r=c.pos.map((x,j)=>{if(local)assert(c.tapes[j].has(x),"head left epoch window");return read(m,c.tapes,j,x)});const ts=moves(m,c.q,r);for(const z of ts){let a=c.tapes.map(t=>new Map(t)),p=c.pos.map((x,j)=>x+z.m[j]);for(let j=0;j<m.D;j++)a[j].set(c.pos[j],z.w[j]);branches(m,{q:z.q,pos:p,tapes:a,guesses:c.guesses+Number(ts.length===2)},n-1,visitor,local)}}

function initial(m){return {q:0,pos:Array(m.D).fill(0),tapes:Array.from({length:m.D},()=>new Map()),guesses:0}}

function addCount(map,key,n){map.set(key,(map.get(key)||0n)+n)}

function histEq(a,b){return [...new Set([...a.keys(),...b.keys()])].every(k=>(a.get(k)||0n)===(b.get(k)||0n))}

function countHist(a){let n=0n;for(const x of a.values())n+=x;return n}

function brute(m,T,b,cap,V=Infinity,J=Infinity){const r=Math.ceil(T/b),hist=new Map();let all=0n,excluded=0n;
 function go(c,i,starts,ends){if(i===r){if(c.q!==m.accept)return;all++;const p=starts.map(x=>coarse(x,b));let moves=0;for(let k=1;k<p.length;k++)moves+=distance(p[k],p[k-1]);let sum=0,ok=moves<=J;for(let tape=0;tape<m.D;tape++){const previous=new Map();for(let i=0;i<r;i++){const head=p[i][tape];for(let h=head-1;h<=head+1;h++){if(previous.has(h)){let k=0;for(let j=0;j<b;j++){const pos=h*b+j,t=ends[previous.get(h)][tape];if((t.has(pos)?t.get(pos):baseline(m,tape,pos))!==baseline(m,tape,pos))k++}sum+=k;ok=ok&&k<=cap}previous.set(h,i)}}}if(ok&&sum<=V)addCount(hist,c.guesses,1n);else excluded++;return}branches(m,c,Math.min(b,T-i*b),z=>go(z,i+1,[...starts,c.pos],[...ends,z.tapes]))}
 go(initial(m),0,[],[]);return {hist,all,excluded}}

function allPatterns(D,r,J=Infinity){const out=[],ds=cart(Array.from({length:D},()=>[-1,0,1]));function go(p,j){if(p.length===r){out.push(p);return}for(const v of ds){let k=j+v.filter(x=>x).length;if(k<=J)go([...p,p.at(-1).map((x,i)=>x+v[i])],k)}}go([Array(D).fill(0)],0);return out}

function frontierKey(q,offs,msgs,guesses,v){return JSON.stringify([q,offs,Object.entries(msgs).sort((a,b)=>Number(a[0])-Number(b[0])),guesses,v])}

function contractPattern(m,T,B,cap,V=Infinity,profile=null){const {p,b,windows,links}=B,r=p.length;let F=new Map([[frontierKey(0,Array(m.D).fill(0),{},0,0),{q:0,offs:Array(m.D).fill(0),msgs:{},guesses:0,v:0,n:1n}]]);let states=0;
 for(let i=0;i<r;i++){const next=new Map(),incoming=new Map(links.filter(l=>l.to===i).map(l=>[l.key,l])),outgoing=links.filter(l=>l.from===i);
 for(const f of F.values()){states++;let tapes=Array.from({length:m.D},()=>new Map()),msgs={...f.msgs};for(const key of windows[i]){const l=incoming.get(key),base=blockBase(m,key,b),[j,h]=key.split(":").map(Number);let word=base;if(l){assert(Object.hasOwn(msgs,l.id));word=decode(BigInt(msgs[l.id]),base,profile?profile[l.id]:cap,m.A,!!profile);delete msgs[l.id]}word.forEach((a,z)=>tapes[j].set(h*b+z,a))}
 const c={q:f.q,pos:f.offs.map((x,j)=>p[i][j]*b+x),tapes,guesses:f.guesses};
 branches(m,c,Math.min(b,T-i*b),z=>{if(i+1<r&&!same(coarse(z.pos,b),p[i+1]))return;if(i+1===r&&z.q!==m.accept)return;let ns={...msgs},v=f.v;for(const l of outgoing){let base=blockBase(m,l.key,b),word=blockWord(m,z.tapes,l.key,b),k=distance(word,base);if(k>cap||(profile&&k!==profile[l.id]))return;v+=k;if(v>V)return;ns[l.id]=encode(word,base,profile?profile[l.id]:cap,m.A,!!profile).toString()}const off=i+1<r?z.pos.map((x,j)=>x-p[i+1][j]*b):Array(m.D).fill(0);const key=frontierKey(z.q,off,ns,z.guesses,v);if(next.has(key))next.get(key).n+=f.n;else next.set(key,{q:z.q,offs:off,msgs:ns,guesses:z.guesses,v,n:f.n})},true)}
 F=next}
 const hist=new Map();for(const f of F.values()){assert(Object.keys(f.msgs).length===0);addCount(hist,f.guesses,f.n)}return {hist,states}}

function compiled(m,T,b,cap,V=Infinity,J=Infinity,profileMode=false){let hist=new Map(),count=0,states=0,profiles=0;for(const p of allPatterns(m.D,Math.ceil(T/b),J)){count++;const B=buildPattern(p,b),ps=profileMode?cart(B.links.map(()=>range(cap+1))).filter(x=>x.reduce((a,b)=>a+b,0)<=V):[null];for(const prof of ps){profiles++;const x=contractPattern(m,T,B,cap,V,prof);states+=x.states;for(const [k,v] of x.hist)addCount(hist,k,v)}}return {hist,count,states,profiles}}

function randomMachine(D,A,seed){const r=rng(seed),table={};for(let q=0;q<2;q++)for(const read of cart(Array.from({length:D},()=>range(A)))){const n=1+r(2),ts=[];for(let i=0;i<n;i++)ts.push({q:r(4),w:range(D).map(()=>r(A)),m:range(D).map(()=>r(3)-1)});if(n===2&&r(4)===0)ts[1]={...ts[0],w:[...ts[0].w],m:[...ts[0].m]};table[`${q}:${read.join("")}`]=ts}const init=range(D).map(()=>Object.fromEntries(range(3).map(x=>[x-1,r(A)])));return {D,A,accept:2,reject:3,table,init}}

function writeMachine(){const table={};for(let q=0;q<4;q++)for(let x=0;x<2;x++)table[`${q}:${x}`]=[{q:q+1,w:[1],m:[1]}];return {D:1,A:2,accept:4,reject:5,table,init:[{}]}}

function duplicateMachine(){return {D:1,A:2,accept:1,reject:2,init:[{}],table:{"0:0":[{q:1,w:[0],m:[0]},{q:1,w:[0],m:[0]}],"0:1":[{q:1,w:[1],m:[0]}]}}}

function residueContract(edges,tab,p){
 const ports=tab.map((_,v)=>edges.map((e,i)=>e.includes(v)?i:-1).filter(i=>i>=0));
 let out=new Map();
 for(let mask=0;mask<2**edges.length;mask++){
  let prod=new Map([[0,1n]]);
  for(let v=0;v<tab.length;v++){
   let idx=0;for(const e of ports[v])idx=idx*2+((mask>>e)&1);
   const f=new Map(tab[v][idx].map((c,k)=>[k,((c%p)+p)%p]));
   prod=mulPoly(prod,f,p);
  }
  out=addPoly(out,prod,p);
 }
 return out;
}

function run(){const out=[];let words=0,invalid=0,codecCases=0;for(const A of [2,3])for(let b=1;b<=5;b++)for(let k=0;k<=b;k++){let base=range(b).map(i=>i%A);for(const exact of [false,true]){let good=cart(range(b).map(()=>range(A))).filter(x=>exact?distance(x,base)===k:distance(x,base)<=k);assert(BigInt(good.length)===ways(b,k,A,exact));for(let i=0;i<good.length;i++){assert(encode(good[i],base,k,A,exact)===BigInt(i));assert(same(decode(BigInt(i),base,k,A,exact),good[i]));words++}let bad=false;try{decode(BigInt(good.length),base,k,A,exact)}catch(e){bad=true}assert(bad);invalid++;codecCases++}}
out.push(`CODECS: ${codecCases} parameter cases, ${words} lexicographic rank/unrank checks, ${invalid} invalid codes rejected.`);
const r=rng(20261129);let wt=0,coeffs=0,largest=0,modTests=0;for(let z=0;z<40;z++){const V=2+r(4),E=1+r(5),D=z%3,B=z<32?5+r(13):129+z;let edges=[];for(let i=0;i<E;i++){const x=r(V),y=(x+1+r(V-1))%V;edges.push([x,y])}const tab=range(V).map(v=>range(2**edges.filter(e=>e.includes(v)).length).map(()=>range(D+1).map(()=>{let a=0n;for(let j=0;j<3;j++)a|=1n<<BigInt(r(B));return r(4)===0?0n:r(2)?a:-a})));const x=tensorCheck(edges,tab,B,D);wt++;coeffs+=x.terms;largest=Math.max(largest,x.bits);for(const p of [3n,17n,65537n]){const m=residueContract(edges,tab,p);for(let k=0;k<=V*D;k++){const y=x.values.get(k)||0n;assert((m.get(k)||0n)===((y%p)+p)%p,"residue contraction mismatch");modTests++}}}
assert(coeffs>1000&&modTests>100,"vacuous weighted fixture");out.push(`WEIGHTED: ${wt} signed marked tensor checks, ${coeffs} modular digit coefficients, up to ${largest} combined input-weight bits; ${modTests} residue checks.`);
let tc=tensorCheck([[0,1]],[[[1n<<128n],[1n<<128n]],[[1n],[1n]]],129,0);assert(tc.values.get(0)===1n<<129n&&tc.values.get(0)%256n===0n);out.push("PRECISION CONTROL: nonzero count 2^129 is zero modulo 256; exact marked reconstruction succeeds.");
let cases=0,patterns=0,states=0,profileBranches=0,excluded=0n,accepted=0n;for(let z=0;z<24;z++){let m=randomMachine(1+z%2,2+(z%3===0),200+z),T=3+z%3,b=2+z%2;if(z%7===0&&m.D===1)b=1;for(const [cap,V,J] of [[b,Infinity,Infinity],[0,Infinity,Infinity],[Math.min(1,b),2,2]]){let a=brute(m,T,b,cap,V,J),x=compiled(m,T,b,cap,V,J);assert(histEq(a.hist,x.hist),`compiler ${z},${cap}`);cases++;patterns+=x.count;states+=x.states;excluded+=a.excluded;accepted+=countHist(x.hist);if(z<5&&b>=2&&Math.ceil(T/b)<=2){let y=compiled(m,T,b,cap,Number.isFinite(V)?V:2,J,true),aa=brute(m,T,b,cap,Number.isFinite(V)?V:2,J);assert(histEq(aa.hist,y.hist),"profile partition mismatch");profileBranches+=y.profiles}}}
const m=writeMachine(),a=brute(m,4,2,1),x=compiled(m,4,2,1);assert(a.all===1n&&a.excluded===1n&&countHist(x.hist)===0n);const d=duplicateMachine(),b0=brute(d,3,2,0),x0=compiled(d,3,2,0);assert(b0.all===2n&&histEq(b0.hist,x0.hist)&&x0.hist.get(1)===2n);
const last=brute(m,4,4,0),lastC=compiled(m,4,4,0);assert(last.all===1n&&countHist(lastC.hist)===1n);
assert(accepted>0n&&excluded>0n);out.push(`EPOCHS: ${cases} independent full-tape / compiled-frontier comparisons, ${patterns} coarse patterns, ${states} frontier states, ${profileBranches} exact-weight profile branches; ${accepted} accepted paths across tests, ${excluded} excluded by guards.`);
out.push("CONTROLS: duplicate labeled transitions counted twice; a live block with two changes fails cap one; final dead writes do not trigger cap zero.");
// Verify the new root precision term against the source's minimum active scale.
// Ratios use exact integers after normalizing M>=s/sqrt(lambda). These are
// tests of this inequality only, not feasible executions of the contractor.
let precision=0,fail=0;for(const n of [18,20,22,24,26,28,30]){let lam=2**n,sqrt=Math.ceil(Math.sqrt(lam)),u0=Math.floor(lam/131072),etaExp=Math.floor(lam/262144),a=0,ok=true;for(let d=0;d<=Math.floor(n/6);d++){const u=Math.floor(u0/2**d);if(!u)continue;a+=2*u;const num=BigInt(sqrt)*BigInt(u)*(1n<<BigInt(etaExp)),den=1n<<BigInt(a-u);if(num>den)ok=false;precision++}if(!ok)fail++}
out.push(`PARAMETERS: ${precision} normalized exact root-precision comparisons; ${fail} finite log-size settings fail the sufficient bound (retained). No contraction recursion executed.`);
out.push("All completed assertions passed.");return out.join("\n")}

console.log(run());
