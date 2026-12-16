"""Blinded seasonal transit reproduction. Usage: python seasonal_transit.py validate|run."""
import json
import sys
from functools import lru_cache

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize_scalar, least_squares
from scipy.special import spherical_in
from sim.api import sample_planetary_forces
from sim.config.scenario_yaml import scenario_config_from_dict
from sim.dynamics.planetary.preparation import prepare_environment, planetary_model_catalog
from sim.dynamics.planetary.runtime import create_runtime

RHO, CP, K, FLUX = 3500., 750., 2.40, 1378.
SRC_AU, SRC_C, SRC_SIG = 1.5e11, 3e8, 5.67e-8
AU, C, SIG = 149597870700., 299792458., 5.670374419e-8
MU = 132712440041.27942  # km^3/s^2, documented native Sun point mass
MYR = 1e6 * 365.25 * 86400
CORRECTION = 0.75
KEY = 'seasonal_yarkovsky'


def state(a, f):
    co, si = np.cos(f), np.sin(f)
    v = np.sqrt(MU/a)
    return np.array([a*co, a*si, 0., -v*si, v*co, 0.])


def configuration(R, u=0., flux=FLUX):
    return scenario_config_from_dict({
        'scenario_name': 'blinded circular seasonal transit',
        'simulator': {'central_body': 'sun', 'initial_jd_utc': 2451545.,
                      'dt_s': 60., 'duration_s': 120.,
                      'planetary': {'yarkovsky': {'rock': {
                          'radius_m': R, 'specific_heat_j_kg_k': CP,
                          'conductivity_w_m_k': K, 'rotation_period_s': 21600.,
                          'spin_axis_j2000': [float(np.sqrt(1-u*u)), 0., float(u)],
                          'absorptivity': 1., 'emissivity': 1., 'solar_flux_1au_w_m2': flux,
                          'seasonal': True, 'diurnal': False}}}},
        'objects': {'rock': {'kind': 'satellite',
                             'specs': {'mass_kg': 4*np.pi/3*RHO*R**3},
                             'initial_state': {'position_inertial_km': state(AU/1000, 0.)[:3].tolist(),
                                               'velocity_inertial_km_s': state(AU/1000, 0.)[3:].tolist()}}}})


def plan(cfg):
    return create_runtime('rock', cfg.objects['rock'], cfg, prepare_environment(cfg)).dynamics.orbit_propagator.plan


def stage_force(p, st, key):
    _, d = p.stage(0., st)
    return np.asarray(d['forces_km_s2'][key], dtype=float)


def api_force(cfg, st, frame):
    resp = sample_planetary_forces(cfg, 'rock', state_j2000=st, frame=frame)
    return np.asarray(resp['components'][KEY]['acceleration_km_s2']), list(resp['components'])


def validation():
    # Two radii, inclinations and separations test API/stage identity and projection.
    found, names, scales, errors, gravity_errors = [], [], [], [], []
    for R, u, a, f in [(2., 0., 1.1, .63), (20., -.6, 1.48, 1.87)]:
        cfg = configuration(R, u)
        st = state(a*AU/1000, f)
        xyz, keys = api_force(cfg, st, 'J2000')
        rtn, _ = api_force(cfg, st, 'RTN')
        assert not any('diurnal' in x for x in keys), keys
        assert np.linalg.norm(xyz) > 0
        basis = np.array([[np.cos(f), np.sin(f), 0.], [-np.sin(f), np.cos(f), 0.], [0., 0., 1.]])
        assert np.allclose(basis @ xyz, rtn, rtol=1e-9, atol=1e-21)
        p = plan(cfg)
        total, diagnostics = p.stage(0., st)
        errors.append(float(np.linalg.norm(basis@xyz-rtn)/np.linalg.norm(xyz)))
        # Force inventory is also emitted; test total minus native thermal against point gravity.
        try:
            acc = np.asarray(total, dtype=float).ravel()[-3:]
            g = -MU*st[:3]/np.linalg.norm(st[:3])**3
            gravity_errors.append(float(np.linalg.norm(acc-xyz-g)/np.linalg.norm(xyz)))
        except (TypeError, ValueError):
            pass
        forces = diagnostics['forces_km_s2']
        matches = [k for k in (KEY, 'yarkovsky') if k in forces and np.allclose(forces[k], xyz, rtol=1e-9, atol=1e-21)]
        assert matches, list(forces)
        found.append(matches[0]); names.append(keys); scales.append(xyz.tolist())
    assert found[0] == found[1]
    return {'validated': True, 'native_component': KEY, 'stage_key': found[0], 'api_inventories': names,
            'nonzero_test_vectors_km_s2': scales, 'rtn_relative_errors': errors,
            'point_gravity_residual_in_thermal_units': gravity_errors,
            'catalog': planetary_model_catalog()}


@lru_cache(None)
def nodes(n):
    return leggauss(n)


def orbit_mean(p, a_km, nphi, key):
    at, aw = [], []
    for f in (np.arange(nphi)+.31)*2*np.pi/nphi:
        st = state(a_km, f)
        acc = stage_force(p, st, key)
        at.append(float(np.dot(acc, st[3:])/np.linalg.norm(st[3:])))
        aw.append(float(2*a_km**2/MU*np.dot(st[3:], acc)))
    return float(np.mean(at)), float(np.mean(aw)), float(np.ptp(at))


def benchmark(R, a, flux, h_factor=1., amp_factor=1.):
    # SI independent solution of the l=1 heat equation with linear radiative boundary.
    S = flux*(AU/(a*1000))**2
    n = np.sqrt(MU/a**3)
    q = (1+1j)*np.sqrt(n*RHO*CP/(2*K))
    z = q*R
    logderiv = (1+1/(z-1)-2/z if abs(z)>40 else spherical_in(1, z, True)/spherical_in(1, z))
    h = h_factor*4*SIG*(S/(4*SIG))**.75
    H = h/(h+K*q*logderiv)
    return amp_factor*S/(6*RHO*C*R)*H.imag/1000  # mean transverse km/s^2, equatorial pole


def travel(R, na, nphi, key, length=AU, flux=FLUX, details=False):
    p = plan(configuration(R, flux=flux))
    xs, ws = nodes(na)
    half = .26*length/1000
    times, errs, drifts = [], [], []
    for x in xs:
        a = 1.26*length/1000+half*x
        at, energy, _ = orbit_mean(p, a, nphi, key)
        gauss = 2*at/np.sqrt(MU/a**3)
        assert gauss < 0, (R, a, at)
        errs.append(abs(energy/gauss-1))
        rate = CORRECTION*(2/3)*gauss
        times.append(-1/rate)
        drifts.append(rate*MYR/(length/1000))
    t = float(half*np.dot(ws, times)/MYR)
    return (t, max(errs), [min(drifts), max(drifts)]) if details else t


def optimum(lo, hi, na, nphi, key, length=AU, flux=FLUX):
    opt = minimize_scalar(lambda x: travel(float(np.exp(x)), na, nphi, key, length, flux),
                          bounds=(np.log(lo), np.log(hi)), method='bounded', options={'xatol': 1e-7})
    assert opt.success
    return [float(np.exp(opt.x)), float(opt.fun)]


def run():
    v = validation(); key = v['stage_key']
    radii = np.geomspace(.01, 2000., 41)
    grid = [[float(r), travel(float(r), 12, 8, key)] for r in radii]
    idx = [i for i in range(1,len(grid)-1) if grid[i][1]<min(grid[i-1][1],grid[i+1][1])]
    assert idx and min(grid, key=lambda row:row[1])[0] not in (grid[0][0],grid[-1][0])
    brackets = [(grid[i-1][0],grid[i+1][0]) for i in idx]
    coarse = min((optimum(*b, 12, 8, key) for b in brackets), key=lambda row:row[1])
    mid = min((optimum(*b, 24, 16, key) for b in brackets), key=lambda row:row[1])
    fine = min((optimum(*b, 48, 32, key) for b in brackets), key=lambda row:row[1])
    bracket = brackets[idx.index(min(idx, key=lambda i:grid[i][1]))]
    src_flux = FLUX*(SRC_AU/AU)**2
    src = min((optimum(*b, 24, 16, key, SRC_AU, src_flux) for b in brackets),key=lambda row:row[1])
    r0 = fine[0]
    poles, ux, uw = [], *nodes(6)
    for af in [1.,1.26,1.52]:
        a = af*AU/1000
        base = orbit_mean(plan(configuration(r0)), a, 32, key)[0]
        ratios = [orbit_mean(plan(configuration(r0,float(u))),a,32,key)[0]/base for u in ux]
        aligned = orbit_mean(plan(configuration(r0,1.)),a,32,key)[0]/base
        poles.append([af, float(np.dot(uw,ratios)*.5), float(np.max(np.abs(ratios-(1-ux**2)))),float(aligned)])
    cross = []
    for R in [.03,.3,1.,r0,15.,100.,1000.]:
        p = plan(configuration(R))
        for af in [1.,1.26,1.52]:
            a = af*AU/1000
            at, _, spread = orbit_mean(p,a,32,key)
            ref=benchmark(R,a,FLUX)
            cross.append([R,af,at,ref,at/ref,spread/abs(at)])
    fit = least_squares(lambda y: [np.log(benchmark(r,af*AU/1000,FLUX,*np.exp(y))/at)
                                  for r,af,at,*_ in cross], [0.,0.],gtol=1e-13)
    selected = [[r,travel(r,24,16,key),travel(r,24,16,key,SRC_AU,src_flux)]
                for r in [.01,.03,.1,.3,1.,2.,3.,5.,10.,20.,50.,100.,300.,1000.,2000.]]
    slopes = [float(np.log(grid[j][1]/grid[i][1])/np.log(grid[j][0]/grid[i][0]))
              for i,j in [(0,1),(-2,-1)]]
    s = { 'native_component':KEY, 'stage_key':key, 'primary_AU_m':AU, 'primary_flux_parameter':FLUX,
          'source_geometry_AU_m':SRC_AU,'source_geometry_flux_parameter':src_flux,
          'correction_on_rate':CORRECTION,'grid_columns':['R_m','T_Myr'],'grid':grid,'global_brackets_m':brackets,
          'best_R_m_T_Myr_coarse_mid_fine':[coarse,mid,fine],
          'source_geometry_best_R_m_T_Myr':src,'best_detail_T_Myr_energy_relative_residual_rate_bounds_AU_Myr':travel(r0,48,32,key,details=True),
          'pole_columns':['a_AU','mean_T_accel_ratio','max_error_sin_squared','aligned_ratio'], 'pole_checks':poles,
          'cross_columns':['R_m','a_AU','OEL_mean_T_km_s2','diffusion_mean_T_km_s2','ratio','phase_peak_to_peak_over_mean'],
          'cross_checks':cross,'fitted_h_and_amp_factors_relative_modern':np.exp(fit.x).tolist(),
          'fit_max_abs_log_resid':float(np.max(np.abs(fit.fun))),
          'benchmark_modern_constants':[AU,C,SIG], 'source_constants':[SRC_AU,SRC_C,SRC_SIG],
          'table_columns':['R_m','T_Myr_native_AU','T_Myr_rounded_AU'],'table':selected,'end_log_slopes':slopes}
    return s


if __name__ == '__main__':
    if sys.argv[1:] == ['validate']:
        result = validation()
    elif sys.argv[1:] == ['run']:
        result = run()
    else:
        raise SystemExit('usage: seasonal_transit.py validate|run')
    print(json.dumps(result, allow_nan=False, separators=(',',':')))
