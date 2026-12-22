"""Cross-check the third jet and exercise negative controls without altering evidence."""
from certificate import *
import certificate, contextlib, io
def check():
    q,box=load('final3.dat')
    alt,X=load('alternate.dat')
    assert X==box and alt.keys()==q.keys()
    for k,v in q.items():assert not (alt[k]<v or alt[k]>v),k
    orig=certificate.load
    def replay(replacement):
        def patched(name):
            d,xi=orig(name)
            return replacement(name,d),xi
        try:
            certificate.load=patched
            with contextlib.redirect_stdout(io.StringIO()):return certificate.verify()
        finally:certificate.load=orig
    # The order-18 CAPD time integrator gives a broader interval than
    # order 15. Keep the primary accuracy checks and compare signs separately.
    other,bb=load('final2.dat')
    assert bb==box
    alt.update(other)
    with contextlib.redirect_stdout(io.StringIO()):
        vals=calculate(alt,[I(c)+symmetric(r) for c,r in box])
    assert vals['A']>0 and vals['B']<0 and vals['C']>0
    primary=replay(lambda name,d:d)
    result=dict(coefficients={k:bounds(v) for k,v in vals.items()})
    for k,(lo,hi) in result['coefficients'].items():
        a,b=primary['coefficients'][k]
        assert a<=hi and lo<=b
    def reject(target,key,error):
        def change(name,data):
            if name==target:data[key]+=I(error)
            return data
        try:replay(change)
        except AssertionError:return True
        raise ValueError('unexpected acceptance')
    checks=[reject('final0.dat','3',1e-7),reject('final3.dat','22',.01),reject('final3.dat','3000',100)]
    Path('controls.json').write_text(json.dumps(dict(overlap=len(q),alternate=result,negative_controls=checks),indent=2)+'\n')
    print('PASS',result['coefficients'])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    check()
