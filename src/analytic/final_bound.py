from band_bound import verify_band
from analytic import *
from tail_refined import one_tail,large_power_error
import strip_certificate as sc
def verify(path, return_details=False):
    BOUNDARY_CERTIFICATES.clear()
    sc.run()
    parameters = json.loads(Path(path).read_text())
    cutoff = parameters['cutoff_power']
    must(cutoff == 42 and not parameters.get('inner'), 'single rectangle and cutoff')
    ctx.prec = 192
    shifts, numerators = parameters['shifts'], parameters['weights']
    must(len(shifts) == len(numerators) and all(s > 0 for s in shifts), 'positive shifts')
    weights = [(Q(s, parameters['shift_den']), Q(n, parameters['den']))
               for s, n in zip(shifts, numerators)]
    must(sum(w for _, w in weights) == 1, 'unit total weight')
    boundaries = verify_band(weights)
    print('certified boundary values', boundaries, flush=True)
    rows, counts = readrows(cutoff)
    components, mass = log_components(weights, rows)
    horizon = int(parameters.get('norm_horizon', 240))
    must(horizon >= 16, 'Euler-weight interval')
    maximum_weight = norms(weights, horizon, 0)
    derivative_factor = norms(weights, horizon, 1)
    tail = one_tail(weights, cutoff)
    finite = sum((v*ball(w) for v, (_, w) in zip(components, weights)), arb(0))
    error = 3*maximum_weight*large_power_error() + derivative_factor*mass/8192
    log_bound = finite + tail + error
    residue = log_bound.exp()
    print('cutoff', limit_value(cutoff), 'counts', counts, 'finite', finite,
          'tail', tail, 'remaining error', error, 'log bound', log_bound,
          'residue bound', residue, flush=True)
    if return_details:
        return residue, counts, tail, finite, error, log_bound, boundaries
    return residue


if __name__ == '__main__':
    verify(sys.argv[1])
