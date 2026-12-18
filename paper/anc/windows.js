// Independent recognizer for the Section 5 tables. No generator imports.
// Run node --max-old-space-size=320 windows.js
'use strict';
const fs = require('node:fs'), path = require('node:path');
const assert = require('node:assert/strict');
const rows = name => fs.readFileSync(path.join(__dirname, name+'.tsv'), 'ascii')
  .trimEnd().split(/\r?\n/).map(x => x.split('\t'));
const bits = ['00','01','10','11'], refs = bits.map(x=>'R'+x);
const F = ['Fo','Fh','Fx','Fz'], T = ['_', '0','1','#'], tape = T.concat(F);
const alph = new Set(['Z','W','A','[','D','C+','C-','P+','P-','.','E',...refs,...tape]);
assert.deepEqual(rows('onsite'),[['exchange','same-label','distinct-copies'],
  ['X','non-anchor','data'],['Z','non-anchor','data'],['Z','all','each-classical-bit']]);
const table = rows('rules'), program = new Map(), controls = new Set();
for (const [q,...args] of rows('machine')) {
  assert(!program.has(q));
  program.set(q,args);
}
assert.equal(program.size,88);
for (const [q,[op,...args]] of program) {
  const n = {push:2,pop:1,mode:0,test:0,read:1,finish:1,stop:0}[op];
  const m = {push:1,pop:4,mode:4,test:3,read:4,finish:0,stop:0}[op];
  assert.equal(args.length,n+m);
  for (const dest of args.slice(n)) assert(program.has(dest));
  controls.add(q);
  if (op==='push'||op==='pop') {
    assert('PQJXYT'.includes(args[0]));
    for(let i=0;i<6;i++) {
      controls.add(q+'.o'+i);
      if(op==='pop') controls.add(q+'.i'+i);
    }
    for(const dest of args.slice(2)) controls.add('ret.'+dest);
  }
  if(op==='finish') {
    assert(bits.includes(args[0]));
    controls.add('sweep'+args[0]);
    controls.add('clean'+args[0]);
  }
}
for(const q of controls) for(const a of tape) alph.add(q+'@'+a);
assert.equal(alph.size,5471);

// Whole-factor recognition with shortest continuations. b is the bracket,
// h a headed ordinary cell, g a headed flag, c any incidental credit.
const word = 'bt*(?:ht*f|g)W', addr = 'c*(?:p*|n*)D';
const scopes = [
  ['Z|(?:A|'+word+')'+addr, ['','b','bh','bg','A','Ap','An'],
    ['','gWD','fWD','WD','D','pD','nD'], /$^/g],
  ['Z|[AW]'+addr, ['','A','Ap','An'], ['','D','pD','nD'], /[bthfg]/g],
  ['Z|A|'+word, ['','b','bh','bg'], ['','gW','fW','W'], /[cpnD]/g]
].map(([re,l,r,drop])=>[new RegExp('^(?:'+re+')$'),l,r,drop]);
function letter(a) {
  if (refs.includes(a)||a==='.'||a==='E') return '';
  if (['A','W','Z','D'].includes(a)) return a;
  if (a==='[') return 'b';
  if (a[0]==='C') return 'c';
  if (a[0]==='P') return a==='P+'?'p':'n';
  const x = a.split('@');
  assert(tape.includes(x.at(-1)));
  return F.includes(x.at(-1)) ? (x.length===2?'g':'f') : (x.length===2?'h':'t');
}
const seenContexts = new Set();
let completions=0, intersects=0, directed=0;
function protect(u,v) {
  directed++;
  // Canonicalize equivalent tape states and reference values only here.
  const key = [u,v].map(w=>w.map(a=>refs.includes(a)?'r':letter(a)).join('')).join('/');
  if(seenContexts.has(key)) return;
  seenContexts.add(key);
  const x=u.map(letter).join(''), y=v.map(letter).join('');
  assert.equal(!x,!y);
  const count=(s,re)=>(s.match(re)||[]).length;
  const balance=w=>{
    const k=w.findIndex(a=>['A','W','Z'].includes(a));
    return (k<0?0:w.slice(0,k).filter(a=>refs.includes(a)).length)
       + w.filter(a=>['C-','P-'].includes(a)).length
       - w.filter(a=>['C+','P+'].includes(a)).length;
  };
  for(const [re,L,R,drop] of scopes) {
    for(let i=0;i<x.length;i++) for(let j=i+1;j<=x.length;j++)
      for(const l of L) for(const r of R) {
        if ((i && l)||(j<x.length && r)) continue;
        const part=x.slice(i,j);
        completions++;
        if(!re.test(l+part+r)) continue;
        intersects++;
        assert.equal(part,x.replace(drop,''),key);
        const next=y.replace(drop,'');
        assert(next && re.test(l+next+r),key);
        assert.equal(count(part,/[AWZ]/g),count(next,/[AWZ]/g));
        assert.equal(balance(u),balance(v),key);

        // A clipped window can drop work symbols only at a free left
        // boundary, and suffix symbols only at a free right boundary.
        if(l) assert(y.startsWith(next),key);
        if(r) assert(y.endsWith(next),key);
      }
  }
}

// Derive the exact actions of each possible headed cell from its instruction.
// Missing neighbours, other heads and unrelated symbols produce no match.
const width=6, suffix=['D','P+','P-'];
const expected = new Set();
function requireRow(k,x,y,e='00') {
  const key=[k,x.join(' '),y.join(' '),e].join('\t');
  assert(!expected.has(key),key);
  expected.add(key);
}
let guards=0;
function execute(q,a) {
  guards++;
  const head=q+'@'+a, flag=F.includes(a);
  const at=(p,b=a)=>p+'@'+b;
  const change=(kind,p)=>requireRow(kind,[head],[at(p)]);
  function left(p,ext=true) {
    for(const b of T) requireRow(ext?'out':'sweep',[b,head],[at(p,b),a]);
    if(ext) requireRow('grow',['.','[',head],['[',at(p,'_'),a]);
  }
  function right(p,write=a) {
    assert(!flag);
    for(const b of tape) requireRow('in',[head,b],[write,at(p,b)]);
  }
  if(q.startsWith('ret.')) return flag?change('return',q.slice(4)):right(q);
  if(q.startsWith('sweep')) {
    left(q,false);
    return requireRow('turn',['[',head],['[',at('clean'+q.slice(5))]);
  }
  if(q.startsWith('clean')) {
    if(flag) return requireRow('terminal',['[',head,'W','D'],['.','.','A','D'],q.slice(5));
    for(const b of tape) requireRow('shrink',['[',head,b],['.','[',at(q,b)]);
    return;
  }
  const [base,step]=q.split('.');
  const [op,...args]=program.get(base);
  if(step) {
    const k=Number(step[1]);
    if(step[0]==='o') {
      if(flag) return;
      if(k||a!=='_') return left(base+'.o'+((k+width-1)%width));
      if(op==='push') return right('ret.'+args[2],args[1]);
      return right(base+'.i5');
    }
    assert.equal(op,'pop');
    if(flag) return change('empty',args[1]);
    if(k) return right(base+'.i'+(k-1));
    if(a!=='_') return right('ret.'+args[1+T.indexOf(a)],'_');
    return;
  }
  if(!flag || op==='stop') return;
  switch(op) {
    case 'pop': case 'push': return left(q+'.o'+'PQJXYT'.indexOf(args[0]));
    case 'finish': return change('finish','sweep'+args[0]);
    case 'mode': return change('mode',args[F.indexOf(a)]);
    case 'test':
      for(const [i,z] of suffix.entries()) requireRow('test',[head,'W',z],[at(args[i]),'W',z]);
      return;
    case 'read':
      // Partition by old signed offset, with 2 standing for all >=2.
      for(const [i,r] of refs.entries()) for(let p=-2;p<=2;p++) {
        const d=args[0]==='+'?1:-1, dest=at(args[1+i]);
        const credit=n=>n===0?'D':n>0?'P+':'P-';
        const push=Math.abs(p+d)>Math.abs(p);
        if(push && Math.abs(p)===2) continue; // same top as at magnitude 1
        const z=credit(push?p:p+d);
        const start=d===1?['W',r]:[r,'W'];
        requireRow('read'+args[0],[head,...start,push?'.':credit(p),z],
          [dest,...start.reverse(),push?credit(p+d):'.',z]);
      }
      return;
    default: throw Error(q);
  }
}
for(const q of controls) for(const a of tape) execute(q,a);
const work=expected.size;
for(const x of alph) {
  if(x!=='.') requireRow('slide',['.',x],[x,'.']);
  if(!['.','E'].includes(x)) requireRow('slide',['E',x],[x,'E']);
  if(!['.','E','A','W','Z',...refs].includes(x))
    for(const r of refs) requireRow('pass',[r,x],[x,r]);
}
requireRow('pack',['Z','.'],['A','D']);
for(const x of ['A','W']) for(const r of refs) {
  requireRow('incident',[x,r,'.'],[r,x,'C+']);
  requireRow('incident',[r,x,'.'],[x,r,'C-']);
}
for(const row of table) {
  assert(expected.delete(row.join('\t')),row.join('\t'));
  const [u,v]=row.slice(1,3).map(x=>x.split(' '));
  assert(u.length===v.length && u.length<=5);
  for(const x of u.concat(v)) assert(alph.has(x));
  assert.deepEqual(u.filter(x=>refs.includes(x)),v.filter(x=>refs.includes(x)));
  const sizes=w=>w.map(x=>['A','Z','W'].includes(x)?1:2).reduce((s,t)=>s+t);
  assert.equal(sizes(u),sizes(v));
  protect(u,v); protect(v,u);
}
assert.equal(expected.size,0);
assert.equal(directed,99812);
console.log({guards,work,rows:table.length,directed,shapes:seenContexts.size,completions,intersects});
console.log('PASS completed windows and instruction dispatch');

