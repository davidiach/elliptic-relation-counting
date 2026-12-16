"""Audit the *statement* in Zhang's ec-dlog-lean-v1 linked proof export.

Read-only, Python 3.10+ and standard library only. Work on the exact pinned
linked export. The companion kernel replay checks typing. This pass recovers
the terms behind the specification and compares their reviewed logical shapes.
"""
import argparse
import hashlib
import json
import mmap
from array import array
from functools import lru_cache
from pathlib import Path

PROOF = "9ec8e4e727cb78c4f54355247d0fa53e0b2e96f1da54b1da8c4c60fe865ebdf9"
PREFIX = "a0a9ca9b79c7cf7ebbc5c5102301bbd0358e1afe3882faf00ca9544620f8ef79"

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for buf in iter(lambda: f.read(1 << 20), b''):
            h.update(buf)
    return h.hexdigest()

class Reader:
    def __init__(self, path):
        require(digest(path) == PROOF, "unexpected linked export")
        with path.open('rb') as f:
            self.data = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
        self.names, self.decls = [''], {}
        self.expr = array('I')
        i = 0
        # The file is pinned byte-for-byte, with one JSON object per line.
        for line in iter(self.data.readline, b''):
            k = line[2:line.index(b'"', 2)]
            if k in {b'app', b'ie', b'forallE', b'const', b'bvar'}:
                self.expr.append(i)
            elif k == b'in':
                r = json.loads(line)
                v = r.get('str', r.get('num'))
                pre = self.names[v['pre']]
                self.names.append((pre + '.' if pre else '') + str(v.get('str', v.get('i'))))
            elif k not in {b'il', b'meta'}:
                rec = json.loads(line)[k.decode()]
                entries = [rec] if k != b'inductive' else [d for ds in rec.values() for d in ds]
                for d in entries:
                    self.decls[self.names[d['name']]] = d
            i += len(line)
        require(len(self.expr) == 12063981, 'unexpected expression count')

    @lru_cache(maxsize=20000)
    def get(self, i):
        self.data.seek(self.expr[i])
        r = json.loads(self.data.readline())
        require(r.pop('ie') == i, 'bad expression index')
        return next(iter(r.items()))

    @lru_cache(maxsize=20000)
    def term(self, i):
        kind, d = self.get(i)
        args = []
        while kind == 'app':
            args.append(self.term(d['arg']))
            kind, d = self.get(d['fn'])
        if kind == 'const':
            x = self.names[d['name']]
        elif kind == 'bvar':
            x = '$' + str(d)
        elif kind == 'sort':
            x = 'Sort@' + str(d)
        elif kind in {'lam', 'forallE'}:
            x = (kind, self.term(d['type']), self.term(d['body']))
        elif kind == 'proj':
            x = ('proj', self.names[d['typeName']], str(d['idx']), self.term(d['struct']))
        elif kind == 'letE':
            x = ('let', self.term(d['type']), self.term(d['value']), self.term(d['body']))
        elif kind in ('natVal', 'strVal'):
            x = repr(d)
        else:
            raise ValueError((kind, d))
        return (x, *reversed(args)) if args else x

    def decl(self, name, field='value'):
        return self.term(self.decls[name][field])

def show(x):
    return '(' + ' '.join(map(show,x)) + ')' if isinstance(x,tuple) else x

S = 'ECSolve.Specification.'
P = 'ECSolve.Primary.'
I = P + 'CurveInput'
F = P + 'Presentation'
R = 'ECSolve.TraceCRT.BinaryCircle.Rabin.Modulus'
M = 'Turing.TM0.'
W = 'WeierstrassCurve.'
E = 'ECSolve.Expected.'
L = 'ECSolve.Links.'

# Names in output use shorter namespaces. $0 is the innermost binder.
TAILS = {
    'Eq':2, 'Ne':2, 'HDiv.hDiv':2, 'HAdd.hAdd':2, 'HMul.hMul':2, 'HPow.hPow':2,
    'HAppend.hAppend':2, 'LE.le':2, 'LT.lt':2, 'HSMul.hSMul':2, 'Nat.cast':1,
    'Filter.Tendsto':3, 'Filter.Eventually':2, 'Filter.atTop':0, 'nhds':1,
    'Option.bind':2, 'Option.some':1, 'Option.none':0, 'Nat.iterate':3,
    'Turing.Tape.mk₁':1,'List.map':2, 'List.cons':2, 'List.nil':0,
    'Polynomial.Monic':1, 'Polynomial.natDegree':1, 'Irreducible':1, 'List.length':1,
    'ECSolve.TraceCRT.BinaryTwo.Synthetic.poly':1,
    M+'Cfg.mk':2, S+'tape':1, S+'halts':4, R+'.cs':1, S+'residues':1, S+'point':1,
    W+'Δ':1, W+'Affine.Point':1, W+'Affine':1,
    **{W+'a'+i:1 for i in '₁₂₃₄₆'},
}
def simple(x):
    """Project application spines onto relevant arguments, ignoring universes and most implicit data."""
    if isinstance(x,str):
        return x.replace(S,'S.').replace(P,'P.').replace(M,'TM.').replace(W,'W.').replace(R,'Modulus')
    head, *args = x
    if head == 'OfNat.ofNat':
        return args[1].strip("'")
    if head == 'Exists':
        require(args[1][0:2] == ('lam',args[0]), 'existential type')
        args = [args[0],args[1][2]]
    elif head=='ite':
        args = [args[1],*args[-2:]]
    elif head == M+'Machine':
        args = args[:2]
    elif head == M+'step':
        args = args[4:]
    elif head == 'HSMul.hSMul':
        require(args[0]=='Nat','scalar is not Nat')
        instance = args[-3]
        for op in ('instHSMul','AddMonoid.toNSMul','SubNegMonoid.toAddMonoid',
                   'AddGroup.toSubNegMonoid','AddCommGroup.toAddGroup',
                   W+'Affine.Point.instAddCommGroup'):
            require(instance[0]==op, 'unexpected scalar instance '+str(instance[0]))
            instance = instance[-1]
        args = args[-2:]
    elif head in TAILS:
        n = TAILS[head]
        args = args[-n:] if n else []
    return (simple(head),*map(simple,args)) if args else simple(head)

def semantic_checks(r, verbose=False):
    """Build expected logical shapes from named variables, check actual de Bruijn bindings."""
    def ex(n,t,body): return ('Exists',n,t,body)
    def all_(n,t,body): return ('forallE',n,t,body)
    def fun(n,t,body): return ('lam',n,t,body)
    def let(n,t,v,body): return ('let',n,t,v,body)
    def plus(u,v): return ('HAdd.hAdd',u,v)
    def eq(u,v): return ('Eq',u,v)
    def le(u,v): return ('LE.le',u,v)
    def both(u,v): return ('And',u,v)
    def iff(u,v): return ('Iff',u,v)
    def cast(x): return ('Nat.cast',x)
    def log(x): return ('Real.log',x)
    def mul(x,y): return ('HMul.hMul',x,y)
    def div(x,y): return ('HDiv.hDiv',x,y)
    def pos(x): return ('LT.lt','0',x)
    def some(x): return ('Option.some',x)
    def pair(x,y): return ('S.pair',x,y)
    def number(x): return ('S.number',x)
    def telescope(binder,domain,body):
        for n,t in reversed(domain):
            body = binder(n,t,body)
        return body
    def resolve(x, bound=()):
        if isinstance(x,str):
            if x in bound:
                return '$'+str(bound.index(x))
            return x
        if x[0] in ('Exists','forallE','lam','let'):
            return (x[0],*(resolve(j,bound) for j in x[2:-1]),resolve(x[-1],(x[1],)+bound))
        return tuple(resolve(j,bound) for j in x)
    def check(key,expected,field='value'):
        actual=simple(r.decl(key,field))
        require(actual==resolve(expected),f"{key} {field} mismatch\n{show(actual)}\n{show(resolve(expected))}")
        if verbose: print(key,field,show(expected))

    nat,real,bits,curve,pres='Nat','Real','S.Bits','P.CurveInput','P.Presentation'
    modpol='ECSolve.TraceCRT.BinaryTwo.Synthetic.poly'
    check(R+'.mk',telescope(all_,[
        ('K','Sort@11'),('F',('Field','K')),('m',nat),('xs',('List','K')),
        ('monic',('Polynomial.Monic',(modpol,'xs'))),
        ('irr',('Irreducible',(modpol,'xs'))),
        ('deg',eq(('Polynomial.natDegree',(modpol,'xs')),'m')),
        ('len',eq(('List.length','xs'),plus('m','1')))],
        ('Modulus','K','F','m')),'type')
    check(F+'.mk',telescope(all_,[
        ('p',nat),('h',('Fact',('Nat.Prime','p'))),('m',nat),
        ('f',('Modulus',('ZMod','p'),('ZMod.instField','p','h'),'m'))],pres),'type')
    check(I+'.mk',telescope(all_,[
        ('F',pres),('W',('W.Affine',('P.Presentation.K','F'))),
        ('hd',('Ne',('W.Δ','W'),'0')),('P',('W.Affine.Point','W')),('Q',('W.Affine.Point','W'))],curve),'type')
    check(F+'.q',fun('F',pres,('HPow.hPow',('P.Presentation.p','F'),('P.Presentation.degree','F'))))
    check(I+'.q',fun('D',curve,('P.Presentation.q',('P.CurveInput.presentation','D'))))
    print("PASS  Constructors for field, modulus and smooth curve input. Field size p^m.")

    base=('P.CurveInput.P','D')
    target=('P.CurveInput.Q','D')
    fp=('P.CurveInput.presentation','D')
    coeffs=[('e',('W.a'+n,'W')) for n in '₁₂₃₄₆']
    encoded=coeffs[-1]
    for v in reversed(coeffs[:-1]): encoded=pair(v,encoded)
    body=pair('field',pair('equation',pair(('S.point',base),('S.point',target))))
    body=let('equation',bits,encoded,body)
    body=let('field',bits,pair(number(('P.Presentation.p','F')),
        ('S.residues',('Modulus.cs',('P.Presentation.modulus','F')))),body)
    body=let('e',all_('x',('P.Presentation.K','F'),bits),('S.element','F'),body)
    body=let('W',('W.Affine',('P.Presentation.K',fp)),('P.CurveInput.W','D'),body)
    check(S+'input',fun('D',curve,let('F',pres,fp,body)))
    ans=('Option',nat)
    check(S+'output',fun('z',ans,('S.output.match_1',fun('v',ans,bits),'z',
        fun('u','Unit',number('0')),fun('n',nat,pair(number('n'),number('0'))))))
    check(S+'number',fun('n',nat,('S.digits',('Nat.bits','n'))))
    check(S+'pair',fun('x',bits,fun('y',bits,('List.cons','Bool.false',
        ('List.cons','Bool.true',('HAppend.hAppend','x','y'))))))
    check(S+'tape',fun('a',nat,fun('w',bits,('Turing.Tape.mk₁',
        ('List.map',fun('b','Bool',('ite',eq('b','Bool.true'),'2','1')),'w')))))
    print("PASS  Input field, coefficients and both points. Output branches and tape symbols.")

    def hit(j): return eq(('HSMul.hSMul',j,base),target)
    failure=iff(eq('z','Option.none'),('Not',ex('j',nat,hit('j'))))
    minimal=all_('i',nat,all_('h',hit('i'),le('j','i')))
    success=all_('j',nat,iff(eq('z',some('j')),both(hit('j'),minimal)))
    check(S+'correct',fun('D',curve,fun('z',ans,both(failure,success))))
    print("PASS  Nonmembership iff none. Least solution via the elliptic-point additive group.")

    alphabet=('Fin',plus('a','3'))
    states=('Fin',plus('s','1'))
    machine=('TM.Machine',alphabet,states)
    prefix=[('a',nat),('s',nat),('M',machine)]
    cfg=('TM.Cfg',alphabet,states,('Fin.instInhabited',plus('a','3'),('S.tape._proof_1','a')))
    start=('TM.Cfg.mk','0',('S.tape','w'))
    final=('TM.Cfg.mk','state',('S.tape','v'))
    advance=fun('u',('Option',cfg),('Option.bind','u',('TM.step','M')))
    run=eq(('Nat.iterate',advance,'j',some(start)),some(final))
    halted=eq(('TM.step','M',final),'Option.none')
    check(S+'halts',telescope(fun,prefix+[('w',bits),('v',bits),('t',nat)],
        ex('j',nat,both(le('j','t'),ex('state',states,both(run,halted))))))
    check(M+'Machine',telescope(fun,[('G','Sort@11'),('A','Sort@14'),('h',('Inhabited','A'))],
        all_('state','A',all_('symbol','G',('Option',('Prod','A',('TM.Stmt','G')))))))
    print("PASS  A fixed finite machine iterates TM0.step from state zero and halts on a clean tape.")

    clock=all_('n',nat,nat)
    top='Filter.atTop'
    scale=('Real.sqrt',mul(log(cast('q')),log(log(cast('q')))))
    def limit(v,at):
        return ('Filter.Tendsto',fun('q',nat,v),top,('nhds',at))
    def every_eps(prop): return all_('eps',real,all_('pos',pos('eps'),prop))
    cost=cast(('t','q'))
    lmt=limit(div(log(cost),scale),'c')
    upper=every_eps(('Filter.Eventually',fun('q',nat,le(cost,
        ('Real.exp',mul(plus('c','eps'),scale)))),top))
    subpower=every_eps(limit(div(cost,('HPow.hPow',cast('q'),'eps')),'0'))
    check(S+'rate',fun('t',clock,fun('c',real,both(lmt,upper))))
    def all_inputs(condition): return all_('D',curve,ex('z',ans,condition))
    solves=('S.halts','M',('S.input','D'),('S.output','z'),('t',('P.CurveInput.q','D')))
    program=prefix+[('t',clock)]
    check(S+'SearchAt',fun('c',real,telescope(ex,program,
        both(('S.rate','t','c'),all_inputs(both(('S.correct','D','z'),solves))))))
    print("PASS  Clock depends on q alone. Machine and clock precede universal input quantification.")

    search=ex('c',real,both(pos('c'),('S.SearchAt','c')))
    single=telescope(ex,[('c',real),('h',pos('c'))]+program,
        both(lmt,both(upper,both(subpower,all_inputs(both(failure,both(success,solves)))))))
    for suffix,target_name,term in [('search','elliptic_discrete_logarithm',search),('single','single_tape',single)]:
        check(E+suffix,term)
        root='ECSolve.'+target_name
        check(root,term,'type')
        require(r.decl(L+suffix,'type')==E+suffix and r.decl(L+suffix)==root,
                'wrong direct link '+root)
        print('PASS  Direct binding and theorem type for '+root)
    print("Scope: selected exported expressions, with universes and many implicit arguments omitted.")
    print("This check covers neither kernel typing nor a source-to-export rebuild.")

if __name__ == '__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',type=Path,help='directory containing statement.ndjson and solve.ndjson')
    ap.add_argument('--verbose',action='store_true',help='show named logical shapes used for comparison')
    args=ap.parse_args()
    statement=args.directory/'statement.ndjson'
    solve=args.directory/'solve.ndjson'
    require(digest(statement)==PREFIX,'unexpected statement digest')
    with statement.open('rb') as s, solve.open('rb') as v:
        for buf in iter(lambda:s.read(1 << 20),b''):
            require(buf==v.read(len(buf)),'statement is not a byte prefix')
    reader=Reader(solve)
    print("PASS  Pinned linked export and statement digests, exact prefix of",statement.stat().st_size,"bytes.")
    semantic_checks(reader,args.verbose)
