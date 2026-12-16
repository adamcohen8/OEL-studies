"""Blind companion replay: fixed 2-Myr steps, several plausible interpretations."""
import json
import sys
from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar

import seasonal_transit as base

END, START = 1., 1.52
METHODS = ('euler', 'midpoint', 'rk4')
GEOMETRY = {'native': (base.AU, base.FLUX),
            'rounded_AU': (base.SRC_AU, base.FLUX*(base.SRC_AU/base.AU)**2)}


def step(f, a, h, scheme):
    k1 = f(a)
    if scheme == 'euler':
        return a+h*k1
    k2 = f(a+h*k1/2)
    if scheme == 'midpoint':
        return a+h*k2
    k3 = f(a+h*k2/2)
    k4 = f(a+h*k3)
    return a+h*(k1+2*k2+2*k3+k4)/6


def transit(f, h, scheme):
    a = START
    for j in range(10000):
        b = step(f, a, h, scheme)
        assert b < a
        if b <= END:
            linear = h*(a-END)/(a-b)
            fractional = brentq(lambda d: step(f,a,d,scheme)-END, 0., h, xtol=1e-12)
            return [(j+1)*h, j*h+linear, j*h+fractional]
        a = b
    raise RuntimeError('no crossing')


def direct_rate(R, geom, nphi=16):
    length, flux = GEOMETRY[geom]
    p = base.plan(base.configuration(R, flux=flux))
    def rate(x):
        a = x*length/1000
        at, _, _ = base.orbit_mean(p, a, nphi, base.KEY)
        return base.CORRECTION*(2/3)*2*at/np.sqrt(base.MU/a**3)*base.MYR/(length/1000)
    return rate


@lru_cache(maxsize=512)
def grid_rate(R, geom, intervals=64):
    # Padding permits final-step stages just inside 1 AU without extrapolation.
    x = np.linspace(.98, START, intervals+1)
    direct = direct_rate(R, geom)
    vals = [direct(a) for a in x]
    assert max(vals) < 0
    return CubicSpline(x, vals, extrapolate=False)


def validate():
    orig = base.validation()
    assert orig['stage_key'] == base.KEY
    k, b = .005, 2.
    f = lambda a: -k*(b-a)
    exact = np.log((b-END)/(b-START))/k
    euler_steps = int(np.ceil(np.log((b-END)/(b-START))/np.log1p(k*2.)))
    test = {s:transit(f,2.,s) for s in METHODS}
    assert test['euler'][0] == 2*euler_steps
    assert abs(test['euler'][1]-test['euler'][2]) < 1e-10
    assert abs(test['rk4'][2]-exact) < 1e-6
    for t in test.values():
        assert t[0]-2 <= min(t[1:]) <= max(t[1:]) <= t[0]
    return {'validated':True,'native_component':base.KEY,'synthetic_exact_Myr':float(exact),
            'synthetic_step_results':test}


def optimize(g, h, scheme, index, intervals=64):
    def f(r):
        return transit(grid_rate(float(r),g,intervals),h,scheme)[index]
    # Sample all of the original basin, then refine every sampled local minimum.
    x = np.linspace(4.47,8.24,39)
    y = [f(r) for r in x]
    loc = [i for i in range(1,len(x)-1) if min(y[i-1],y[i+1])>=y[i]]
    assert loc and min(y)<min(y[0],y[-1])
    opts = [minimize_scalar(f,bounds=(x[i-1],x[i+1]),method='bounded',
                            options={'xatol':2e-7}) for i in loc]
    assert all(o.success for o in opts)
    o = min(opts,key=lambda z:z.fun)
    return [float(o.x),float(o.fun)]


def run():
    validate()
    results = {}
    for g,(length, flux) in GEOMETRY.items():
        ref = base.optimum(4.47,8.24,32,16,base.KEY,length,flux)
        rows = []
        for r in [3.,4.,5.,6.,7.,8.,9.,ref[0]]:
            tref = base.travel(r,32,16,base.KEY,length,flux)
            rows.append([r,tref]+[transit(grid_rate(r,g),2.,s) for s in METHODS])
        minima = {}
        for s in METHODS:
            lin = optimize(g,2.,s,1)
            # For continuous time, a full-step hit is ceil(T/h)*h for
            # either crossing interpolant. Bracket its tied-minimum band.
            win = transit(grid_rate(lin[0],g),2.,s)[0]
            def offset(r):
                return transit(grid_rate(float(r),g),2.,s)[1]-win
            lo = brentq(offset,3.,lin[0]); hi = brentq(offset,lin[0],9.)
            minima[s] = {'2Myr_linear_R_T':lin,'2Myr_fractional_R_T':optimize(g,2.,s,2),
                         'first_hit_Myr':win,'first_hit_tied_radius_bounds_m':[lo,hi],
                         'first_hit_tied_integer_radii_m':[row[0] for row in rows[:-1]
                                                          if row[2+METHODS.index(s)][0]==win]}
        refinements = {}
        for h in [2.,1.,.5,.25]:
            refinements[str(h)] = {s:transit(grid_rate(ref[0],g),h,s) for s in METHODS}
        checks = []
        for r in [4.,ref[0],8.]:
            d = direct_rate(r,g,32)
            spl = grid_rate(r,g)
            xm = np.linspace(.98,START,65); xm = (xm[1:]+xm[:-1])/2
            err = float(np.max([abs(spl(x)/d(x)-1) for x in xm]))
            t_d = np.array([transit(d,2.,s) for s in METHODS])
            t_64 = np.array([transit(spl,2.,s) for s in METHODS])
            t_32 = np.array([transit(grid_rate(r,g,32),2.,s) for s in METHODS])
            checks.append([r,err,float(np.max(abs(t_d-t_64))),float(np.max(abs(t_64-t_32)))])
        endpoints = direct_rate(ref[0],g)
        euler_estimate = float(np.log(endpoints(END)/endpoints(START)))  # h/2=1 Myr
        results[g] = {'quadrature_min_R_T':ref,'integer_and_reference_rows':rows,'minima':minima,
                      'refinement_at_quadrature_min':refinements,'rate_checks':checks,
                      'estimated_leading_2Myr_euler_lag_Myr':euler_estimate}
    return {'time_unit':'Myr (365.25-day year)','native_component':base.KEY,
            'row_columns':['radius_m','quadrature_Myr',*METHODS],
            'step_result_columns':['first_hit_Myr','linear_crossing_Myr','fractional_step_crossing_Myr'],
            'rate_check_columns':['R_m','max_midcell_relative_rate_error','max_direct_vs_64_time_diff_Myr',
                                  'max_64_vs_32_time_diff_Myr'], 'geometries':results}


if __name__ == '__main__':
    args = sys.argv[1:]
    if args == ['validate']:
        output = validate()
    elif args == ['run']:
        output = run()
    else:
        raise SystemExit('usage: seasonal_step_check.py validate|run')
    print(json.dumps(output,allow_nan=False,separators=(',',':')))
