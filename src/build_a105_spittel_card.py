"""Build and check a C22.8 Hensel–Spittel research flow table for DEFORM."""

import argparse
from bisect import bisect_right
import csv
import itertools
import json
import math
from pathlib import Path
import warnings


DOI = 'https://doi.org/10.21741/9781644903599-100'
COEFFICIENTS = (2443.17, -0.0028402, 0.0477092, -0.0531006, -0.0022666,
                -0.0009753, 0.462005, 0.000166, -0.0005199)
OLD_TEMPERATURES = tuple(sorted(set(range(800, 1251, 25)) | {1190}))
TEMPERATURES = (*range(500, 800, 25), *OLD_TEMPERATURES)
RATES = (.001, .01, .1, .2, .5, 1, 1.6, 2, 5, 8, 10, 20, 40, 60, 80, 100, 125, 150, 200, 250)
OLD_STRAINS = (0., .002, .005, .01, .02, .03, .04, .05, .06, .08, .1, .12, .15, .18,
           .2, .25, .3, .35, .4, .45, .5, .55, .6, .65, .7, .75, .8, .9, 1., 1.1,
           1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.)
STRAINS = (*OLD_STRAINS, *(i / 10 for i in range(21, 51)))
GRID_SHAPE = (len(STRAINS), len(RATES), len(TEMPERATURES))
LOW_T_SOURCE = 'https://doi.org/10.13374/j.issn1001-053x.2001.03.035'
COOLING_OFFSETS = (0, 100, 200, 250, 300)
PEAK_500 = 531.1 + 300380/(8.314*.03342)*(1/773.15-1/823.15)
CASE_FIELDS = ('temperature_C', 'strain_rate_s_inv', 'true_plastic_strain', 'flow_stress_MPa')


def original_stress(t, rate, e, coefficients=COEFFICIENTS):
    a, m1, m2, m3, m4, m5, m6, m7, m8 = coefficients
    return math.exp(math.log(a) + m1*t + m8*math.log(t) + m2*math.log(e) + m4/e +
                    m6*e + m5*t*math.log1p(e) + (m3 + m7*t)*math.log(rate))


def transition(t, rate, coefficients=COEFFICIENTS):
    h = .02
    a, b = (original_stress(t, rate, e, coefficients) for e in (.005, h))
    _, _, m2, _, m4, m5, m6, _, _ = coefficients
    return a, (b-a)/h, b*(m2/h-m4/h**2+m6+m5*t/(1+h))


def old_stress(t, rate, strain, coefficients=COEFFICIENTS):
    if rate == 0:
        return 0.
    if rate < RATES[0]:
        warnings.warn('FSTRES 1 2: logarithmic extrapolation below 0.001 s^-1', RuntimeWarning, stacklevel=2)
        lo, hi = (old_stress(t, r, strain, coefficients) for r in RATES[:2])
        exponent = math.log(hi/lo)/math.log(RATES[1]/RATES[0])
        return lo*math.exp(exponent*(math.log(rate)-math.log(RATES[0])))
    if rate < .1:
        return old_stress(t, .1, strain, coefficients)*(rate/.1)**(coefficients[3]+coefficients[7]*t)
    if strain >= .02:
        return original_stress(t, rate, strain, coefficients)
    a, s, d = transition(t, rate, coefficients)
    u = strain/.02
    return a+s*strain+(s-d)*.02*u**2*(1-u)


def cooling_slope(rate, q, coefficients=COEFFICIENTS):
    _, m1, _, _, _, m5, _, m7, m8 = coefficients

    def log_derivative(e):
        return m1 + m8/800 + m5*math.log1p(e) + m7*math.log(rate)

    if q >= .02:
        return -log_derivative(q)
    h = .02
    a, s, d = transition(800, rate, coefficients)
    b = original_stress(800, rate, h, coefficients)
    a_derivative, b_derivative = a*log_derivative(.005), b*log_derivative(h)
    s_derivative = (b_derivative-a_derivative)/h
    d_derivative = d*log_derivative(h) + b*m5/(1+h)
    u = q/h
    blend = h*u*u*(1-u)
    return -(a_derivative + s_derivative*q + (s_derivative-d_derivative)*blend)/(a+s*q+(s-d)*blend)


PEAK_800 = old_stress(800, 1, 2)
COOLING_LOGS = tuple(math.log(p/PEAK_800) for p in (PEAK_800, 314.1, 428.2, 531.1, PEAK_500))
SECANTS = tuple((b-a)/(v-u) for a,b,u,v in zip(COOLING_LOGS, COOLING_LOGS[1:],
                                             COOLING_OFFSETS, COOLING_OFFSETS[1:]))
COOLING_TAIL_SLOPES = (*(2/(1/a+1/b) for a,b in zip(SECANTS, SECANTS[1:])), SECANTS[-1])


def stress(t, rate, strain, coefficients=COEFFICIENTS):
    if not (500 <= t <= 1250 and 0 <= rate <= 250 and 0 <= strain <= 5):
        raise ValueError('Point is outside the research table')
    if t >= 800:
        return old_stress(t, rate, min(strain, 2.), coefficients)
    if rate == 0:
        return 0.
    if rate < RATES[0]:
        warnings.warn('FSTRES 1 2: logarithmic extrapolation below 0.001 s^-1', RuntimeWarning, stacklevel=2)
        lo, hi = (stress(t, r, strain, coefficients) for r in RATES[:2])
        exponent = math.log(hi/lo)/math.log(RATES[1]/RATES[0])
        return lo*math.exp(exponent*(math.log(rate)-math.log(RATES[0])))
    q = min(strain, 2.)
    x = 800-t
    i = min(3, bisect_right(COOLING_OFFSETS, x)-1)
    z = (x-COOLING_OFFSETS[i])/(COOLING_OFFSETS[i+1]-COOLING_OFFSETS[i])
    w = z*(1-z)
    slopes = (cooling_slope(rate, q, coefficients), *COOLING_TAIL_SLOPES)
    a, b = slopes[i]/SECANTS[i], slopes[i+1]/SECANTS[i]
    y = COOLING_LOGS[i]+(COOLING_LOGS[i+1]-COOLING_LOGS[i])*(z*z+a*w)/(1+(a+b-2)*w)
    return old_stress(800, rate, q, coefficients)*math.exp(y)


def lines(values):
    values = list(values)
    return '\n'.join(''.join(f'{x:20.10E}' for x in values[i:i + 8]) for i in range(0, len(values), 8))


def check_shape():
    for t, rate in itertools.product(OLD_TEMPERATURES, RATES):
        _, s, d = transition(t, rate)
        if not (s > 0 and .448 < d/s < .469):
            raise ValueError('Low-strain transition slope failed')
        curve = [stress(t, rate, s) for s in STRAINS]
        if any(not math.isfinite(x) or x <= 0 for x in curve):
            raise ValueError('Nonpositive or nonfinite flow stress')
        if any(b <= a for a, b in zip(curve[:4], curve[1:5])):
            raise ValueError('Low-strain curve is not increasing')
        if rate >= .1 and any(stress(t, rate, e) != original_stress(t, rate, e) for e in OLD_STRAINS[4:]):
            raise ValueError('Original strain/rate grid changed')
    for t, rate in itertools.product(TEMPERATURES, RATES):
        curve = [stress(t, rate, e) for e in STRAINS]
        if not all(math.isfinite(x) and x > 0 for x in curve):
            raise ValueError('Nonpositive or nonfinite flow stress')
        if any(v != curve[len(OLD_STRAINS)-1] for v in curve[len(OLD_STRAINS):]):
            raise ValueError('High-strain platform differs from strain 2')
    for t in TEMPERATURES:
        if any(stress(t, hi, e) <= stress(t, lo, e) for lo, hi in zip(RATES, RATES[1:]) for e in STRAINS):
            raise ValueError('Rate order failed')
    for t1, t2 in zip(TEMPERATURES, TEMPERATURES[1:]):
        if any(stress(t2, rate, e) >= stress(t1, rate, e) for rate, e in itertools.product(RATES, STRAINS)):
            raise ValueError('Thermal order failed')


def verification_cases():
    old = itertools.product((800, 900, 1100, 1190, 1250),
        RATES[:3]+(1, 10, 100, 200, 250), (.002, .005, .01, .02, .05, .2, .6, 1.0, 1.8))
    extended = itertools.product((500,550,600,700,725,775,800,825),
        (.001,.1,1,10,250), (.01,.02,1.9,2,2.1,3,4.5,5))
    return sorted(set(old) | set(extended))


def independent_grid_error():
    def hot(t,r,e):
        a,m1,m2,m3,m4,m5,m6,m7,m8 = COEFFICIENTS

        def power(q):
            return a*math.exp(m1*t+m4/q+m6*q)*t**m8*q**m2*(1+q)**(m5*t)*r**(m3+m7*t)

        if e>=.02:
            return power(e)
        start,end = power(.005),power(.02)
        u = e/.02
        slope = end*(m2/.02-m4/.02**2+m6+m5*t/1.02)
        return start+(end-start)*(u+u*u-u*u*u)-.02*slope*u*u*(1-u)

    def expected(t,r,e):
        q = min(e,2.)
        if t>=800:
            return hot(t,r,q)
        h = .02
        f0,f1,f2,f3,f4 = (math.log(hot(800+j*h,r,q)) for j in range(5))
        slope = (25*f0-48*f1+36*f2-16*f3+3*f4)/(12*h)
        y = [math.log(peak/hot(800,1,2)) for peak in
             (hot(800,1,2),314.1,428.2,531.1,616.034045173352)]
        x = 800-t
        for i,(start,end) in enumerate(zip(COOLING_OFFSETS,COOLING_OFFSETS[1:])):
            if x<=end:
                break
        sec = [(v-u)/dt for u,v,dt in zip(y,y[1:],(100,100,50,50))]
        slope_table = [slope,*[2*a*b/(a+b) for a,b in zip(sec,sec[1:])],sec[-1]]
        z = (x-start)/(end-start)
        w = z*(1-z)
        numerator = sec[i]*z*z+slope_table[i]*w
        denominator = sec[i]*(1-2*w)+(slope_table[i]+slope_table[i+1])*w
        return math.exp(f0+y[i]+(y[i+1]-y[i])*numerator/denominator)

    return max(abs(stress(t,r,e)/expected(t,r,e)-1)
               for t,r,e in itertools.product(TEMPERATURES,RATES,STRAINS))


def dry_run(reference):
    check_shape()
    expected = (40.770339, 42.848212, 46.229862, 52.028923, 60.571193)
    if any(abs(stress(1190, 1, e)-value) > 5.1e-7 for e, value in zip(STRAINS[:5], expected)):
        raise ValueError('1190 C / 1 s^-1 ruling points differ')
    with warnings.catch_warnings(record=True) as notices:
        warnings.simplefilter('always')
        if not 0 < stress(1190, .0001, 0) < stress(1190, .001, 0) or stress(1190, 0, 0) != 0 or len(notices) != 1:
            raise ValueError('Sub-table rate and zero-rate regression failed')
    old_points = list(itertools.product(OLD_TEMPERATURES, RATES, OLD_STRAINS))
    if any(stress(*point) != old_stress(*point) for point in old_points):
        raise ValueError('Original 15,600 grid points changed')
    independent_error = independent_grid_error()
    if independent_error >= 1e-9:
        raise ValueError(f'Independent formula differs: {independent_error:.12g}')
    result = dict(status='PASS', shape=GRID_SHAPE, unchanged_old_points=len(old_points),
                  independent_points=math.prod(GRID_SHAPE),independent_relative_error=independent_error,
                  qualification_points=len(verification_cases()))
    if reference:
        import cloud_a105_complete_and_verify as native

        shape, values = native.flow_values(native.rows(reference))
        old_rates = {18: RATES[2:], 20: RATES}.get(shape[1], ())
        if shape != (39, len(old_rates), 20) or values[:sum(shape)] != (*OLD_STRAINS, *old_rates, *OLD_TEMPERATURES):
            raise ValueError('Diagnostic FSTRES axes differ')
        calculated = (stress(t,r,e) for t,r,e in itertools.product(OLD_TEMPERATURES, old_rates, OLD_STRAINS))
        maximum = max(abs(a/b-1) for a,b in zip(calculated,values[sum(shape):]))
        if maximum >= 1e-9:
            raise ValueError(f'Diagnostic FSTRES error {maximum:.12g} exceeds 1e-9')
        result.update(diagnostic_curves=len(old_rates)*len(OLD_TEMPERATURES), max_relative_error=maximum)
    return result


def emit(output):
    check_shape()
    output.mkdir(parents=True, exist_ok=False)
    key = output / 'C22_8_SPITTEL_RESEARCH_FLOW_ONLY.KEY'
    curves = (lines(stress(t, r, e) for e in STRAINS) for t, r in itertools.product(TEMPERATURES, RATES))
    key.write_text('\n'.join([
        '* DEFORM MATERIAL KEYWORD FILE', '* RESEARCH FLOW TABLE ONLY / HOLD', f'* {DOI} Eq. (1), Table 3',
        'UNIT         1', 'MTNAME       1', 'C22.8 SPITTEL RESEARCH HOLD', 'FSTRES       1       2',
        f'{len(STRAINS):8d}{len(RATES):8d}{len(TEMPERATURES):8d}',
        lines(STRAINS), lines(RATES), lines(TEMPERATURES), *curves, '*', '']), encoding='ascii')
    with (output / 'single_element_expected.csv').open('x', encoding='ascii', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(CASE_FIELDS)
        writer.writerows((*point, round(stress(*point), 9)) for point in verification_cases())
    record = {
        'status': 'RESEARCH_HOLD', 'material': 'C22.8 (1.0460), candidate proxy for ASTM A105',
        'source': {'authors': 'Gerke et al.', 'year': 2025, 'title': 'Forging of hybrid gears with wear-resistant surfaces using deposition-welded semi-finished products',
            'journal': 'Materials Research Proceedings 54, 936–945', 'doi': DOI,
            'coefficient_locator': 'pp. 939–940, Eq. (1), Table 3',
            'Gleeble_3800_GTC_test_temperatures_C': [900, 1050, 1200], 'test_rates_s_inv': [.1, 1, 10],
            'published_holdout': {'temperature_C': 1100, 'strain_rate_s_inv': 1, 'force_rmse_kN': 0.6396}},
        'temperature_input': 'Celsius', 'stress_output': 'MPa',
        'coefficients': dict(zip(('A', *(f'm{i}' for i in range(1, 9))), COEFFICIENTS)),
        'table_axis_order': ['strain', 'rate_s_inv', 'temperature_C'],
        'grid': {'temperature_C': TEMPERATURES, 'rate_s_inv': RATES, 'strain': STRAINS},
        'extrapolated_domain': '500–<900 °C, >1200–1250 °C, 0.001–<0.1 and >10–250 s^-1 and any strain beyond measured curves',
        'low_temperature_proxy': {'source': LOW_T_SOURCE, 'steel': 'Q235', 'mapped_peak_500_MPa': PEAK_500,
                                  'model': 'Monotone rational quadratic, C1 at 800 C, no phase kinetics'},
        'low_strain_regularization': 'C1 cubic from H(0.005) at zero to H(0.02), preserving the analytic slope at 0.02',
        'low_rate_extension': 'Rate power law to 0.001 s^-1, then FSTRES first two rates logarithmically with warning',
        'monotonic_axes': ['increasing with strain rate', 'decreasing with temperature'],
        'strain_behavior': 'Published hardening and softening retained through strain 2, then isostress through strain 5',
        'missing_release_evidence': ['same heat compression and high-rate holdout',
            'material thermal properties and damage card', 'v14.0.1 native import and single-element readback'],
    }
    (output / 'A105-source.json').write_text(json.dumps(record, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    return key


def check_native_csv(path, tolerance):
    expected = set(verification_cases())
    seen, maximum, failures, extras = set(), 0., [], 0
    with path.open(encoding='utf-8-sig', newline='') as stream:
        for row in csv.DictReader(stream):
            raw = tuple(float(row[name]) for name in CASE_FIELDS[:3])
            point = (round(raw[0], 3), round(raw[1], 6), round(raw[2], 6))
            if point not in expected:
                extras += 1
                continue
            if point in seen:
                raise ValueError(f'Duplicate single-element test point: {point}')
            seen.add(point)
            observed = float(row[CASE_FIELDS[3]])
            calculated = stress(*point)
            error = abs(observed / calculated - 1) if math.isfinite(observed) else math.inf
            if math.isfinite(error):
                maximum = max(maximum, error)
            if error >= tolerance:
                failures.append(point)
    return dict(status='PASS_NUMERICAL_ONLY' if seen == expected and not failures else 'HOLD',
                max_finite_relative_error=maximum, failed=failures, ignored_extra_rows=extras,
                missing=sorted(expected - seen), material_release=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group(required=True)
    actions.add_argument('--output-dir', type=Path)
    actions.add_argument('--verify-native-csv', type=Path)
    actions.add_argument('--dry-run', action='store_true')
    parser.add_argument('--diagnostic-reference', type=Path)
    parser.add_argument('--relative-error', type=float, default=.02)
    args = parser.parse_args()
    if args.output_dir:
        print(emit(args.output_dir))
        return 0
    if args.dry_run:
        print(json.dumps(dry_run(args.diagnostic_reference)))
        return 0
    if not 0 < args.relative_error < 1:
        parser.error('--relative-error must be between 0 and 1')
    result = check_native_csv(args.verify_native_csv, args.relative_error)
    print(json.dumps(result))
    return 0 if result['status'] == 'PASS_NUMERICAL_ONLY' else 2


if __name__ == '__main__':
    raise SystemExit(main())
