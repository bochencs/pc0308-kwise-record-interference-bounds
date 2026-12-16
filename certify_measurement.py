"""Offline certificates for the operational interference bounds in PROOF.md."""
import json
import math
import os
import warnings
from functools import lru_cache
from pathlib import Path

for setting in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
                'VECLIB_MAXIMUM_THREADS', 'RAYON_NUM_THREADS'):
    os.environ[setting] = '1'

import cvxpy as cp
import numpy as np
import sympy as sp
from scipy.optimize import brentq
from sympy.functions.combinatorial.numbers import stirling


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def finite_certificate():
    rational = sp.Rational
    grid = [rational(index, 4) for index in range(5)]
    scores = [2 * node - 1 for node in grid]
    law = [sp.S.Zero] * len(grid)
    law[1], law[2], law[3] = rational(1, 20), rational(1, 2), rational(9, 20)
    mean = sum(prob * score for prob, score in zip(law, scores))
    second = sum(prob * score**2 for prob, score in zip(law, scores))
    affinity = sum(sp.sqrt(prob * rev) for prob, rev in zip(law, reversed(law)))
    check((mean, second, affinity) == (rational(1, 5), rational(1, 8), rational(4, 5)), 'witness')
    slope = rational(8, 3)
    check(1 + slope * second - slope * mean == affinity, 'dual equality')
    for score in scores:
        check((1 + slope * score**2)**2 >= 1 + slope**2 * score**2, 'dual on n=4')
    check((1 + slope / 16)**2 < 1 + slope**2 / 16, 'lattice matters')
    amplitudes = sp.Matrix([sp.sqrt(prob) for prob in law])
    reverse = amplitudes[::-1, :]
    reduced = sp.Matrix.vstack(amplitudes.T, reverse.T)
    reduced = reduced * reduced.T / 2
    check(set((reduced - sp.eye(2)/2).eigenvals()) == {-affinity/2, affinity/2}, 'trace distance')
    continuous = sp.sqrt(1 - mean**2 / second)
    check(affinity < continuous == sp.sqrt(17)/5, 'strict separation')
    return dict(n=4, a=str(mean), q=str(second), discrete=str(affinity), continuous=str(continuous))


def binomial_moment(size, degree, center, scale):
    raw = [sum(stirling(power, order, kind=2) * sp.ff(size, order) * sp.Rational(3, 4)**order
               for order in range(power + 1)) for power in range(degree + 1)]
    return sum(sp.binomial(degree, power) * (-center)**(degree-power) * value
               for power, value in enumerate(raw)) / scale**degree


def sparse_witness(order, stretch):
    half = order // 2
    size, center, scale = 192 * stretch**2, 144 * stretch**2, 6 * stretch
    nodes = [-2, -1, 0, 1, 2] if half == 1 else [-2, -1, -sp.S.Half, sp.S.Half, 1, 2]
    fraction = 1 - sp.Rational(1, math.isqrt(stretch))
    targets = ([1, 0, 1-fraction, 0, 2*(1-fraction)] if half == 1 else
               [1, 0, 1, 0, 3-2*fraction, 0])
    matrix = sp.Matrix([[node**power for node in nodes] for power in range(len(nodes))])
    base = matrix.inv() * sp.Matrix(targets)
    check(min(base) > 0, 'limiting central masses')
    factor = sp.Rational(1, 3) if order % 2 else sp.S.One
    constant = sp.factorial(half) * sp.Rational(3, 4)**half * factor
    rare = fraction * constant / size**half
    counts = [int(center + scale * node) for node in nodes]
    check(all(count == center + scale * node for count, node in zip(counts, nodes)), 'integer support')
    check(size > max(counts) and min(counts) > size // 2, 'separated clusters')
    law = {size - count: rare * mass for count, mass in zip(counts, base)}
    if order % 2:
        law[size] = rare * 2**order
    moments = [binomial_moment(size, power, center, scale) for power in range(order + 1)]
    residual = sp.Matrix([target - sum(mass * sp.Rational(count-center, scale)**power
                                        for count, mass in law.items())
                          for power, target in enumerate(moments)])
    adjusted = base.copy()
    width = order + 1
    adjusted[:width, 0] += matrix[:width, :width].inv() * (residual - matrix[:width, :] * base)
    law.update(zip(counts, adjusted))
    check(min(law.values()) > 0, 'finite positivity')
    for power in range(order + 1):
        factorial = sum(mass * sp.ff(count, power) for count, mass in law.items())
        check(factorial == sp.ff(size, power) * sp.Rational(3, 4)**power, 'k-wise marginal')
    affinity = sum(sp.sqrt(mass * law.get(size-count, 0)) for count, mass in law.items())
    return float(affinity / (2 * sp.sqrt(constant / size**half)))


def quantum(size):
    dim = 2**size
    prior, phase = 0.31, np.exp(0.73j)
    rng = np.random.default_rng(308 + size)
    laws = rng.dirichlet(np.ones(dim), size=2)
    target = math.sqrt(prior * (1-prior)) * np.sqrt(laws.prod(axis=0)).sum()
    for copied in (False, True):
        width = dim if copied else 1
        branches = []
        for index, law in enumerate(laws):
            amplitudes = np.diag(np.sqrt(law)) if copied else np.sqrt(law)
            vector = np.kron(np.eye(2)[index], amplitudes.ravel())
            branches.append(vector)
            matrix = vector.reshape(2*width, dim)
            if copied:
                np.testing.assert_allclose(matrix.T @ matrix, np.diag(law), rtol=0, atol=1e-14)

        def reduce_lab(vector):
            density = np.outer(vector, vector.conj())
            return density.reshape(2*width, dim, 2*width, dim).trace(axis1=1, axis2=3)

        plus, minus = branches
        state = reduce_lab(math.sqrt(prior)*plus + phase*math.sqrt(1-prior)*minus)
        mixture = prior*reduce_lab(plus) + (1-prior)*reduce_lab(minus)
        swap = np.kron([[0, phase.conjugate()], [phase, 0]], np.eye(width))
        distance = np.linalg.svd(state-mixture, compute_uv=False).sum()/2
        np.testing.assert_allclose([distance, np.linalg.norm(swap, 2), np.trace(swap @ state),
                                    np.trace(swap @ mixture)], [target, 1, 2*target, 0], rtol=0, atol=1e-13)
    return dict(n=size, distance=round(float(target), 10), witnesses=['pure', 'copied'])


def finite(size):
    scores = np.arange(-size, size+1, 2)/size
    grid = np.unique(abs(scores))**2
    plus, minus = cp.Variable(size+1, nonneg=True), cp.Variable(size+1, nonneg=True)
    mean, second = cp.Parameter(), cp.Parameter()
    affinity = cp.Variable(size+1)
    cones = [value <= cp.geo_mean(cp.hstack([left, right]))
             for value, left, right in zip(affinity, plus, minus)]
    problem = cp.Problem(cp.Maximize(cp.sum(affinity)), cones + [cp.sum(plus) == 1, cp.sum(minus) == 1,
        scores @ (plus-minus) == 2*mean, scores**2 @ (plus+minus) == 2*second])
    errors, statuses = [], set()
    rejected = 0
    for moment in [*grid, *(0.37*grid[:-1] + 0.63*grid[1:])]:
        second.value = moment
        limit = np.interp(moment, grid, np.sqrt(grid))
        for fraction in ([0, .31, .93, 1] if limit else [0]):
            mean.value = fraction*limit
            if fraction == 1:
                expected = np.interp(moment, grid, grid == 0)
            else:
                def derivative(slope):
                    return np.interp(moment, grid, slope*grid/np.sqrt(1+slope**2*grid))-mean.value

                slope = brentq(derivative, 0, 1e5)
                expected = np.interp(moment, grid, np.sqrt(1+slope**2*grid))-slope*mean.value
            with warnings.catch_warnings():
                warnings.filterwarnings('ignore', message='Solution may be inaccurate.*')
                problem.solve(solver='CLARABEL', max_threads=1, warm_start=False,
                              tol_gap_rel=1e-10, tol_gap_abs=1e-10, tol_feas=1e-10)
            statuses.add(problem.status)
            assert problem.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
            assert max(float(con.violation()) for con in problem.constraints[-4:]) < 1e-7
            assert np.max(affinity.value.clip(0)**2-plus.value*minus.value) < 1e-7
            errors.append(abs(problem.value-expected))
        mean.value = limit + .01
        problem.solve(solver='CLARABEL', max_threads=1, warm_start=False)
        assert problem.status == cp.INFEASIBLE
        rejected += 1
    mean.value, second.value = 0, grid[0]-.001
    problem.solve(solver='CLARABEL', max_threads=1, warm_start=False)
    assert problem.status == cp.INFEASIBLE
    assert max(errors) < 1e-6
    return dict(n=size, feasible=len(errors), infeasible=rejected+1,
                max_error=float(f'{max(errors):.3g}'), statuses=sorted(statuses))


@lru_cache(None)
def quadrature(order):
    variable = sp.Symbol('z')
    poly = sp.Poly(sp.hermite_prob(order, variable), variable)
    result = []
    for (lower, upper), multiplicity in poly.intervals(eps=sp.Rational(1, 10**100)):
        assert multiplicity == 1
        low = high = 0
        for coeff in poly.diff().all_coeffs():
            products = [value*node for value in (low, high) for node in (lower, upper)]
            low, high = min(products)+coeff, max(products)+coeff
        assert low*high > 0
        bounds = sorted(sp.factorial(order)/value**2 for value in (low, high))
        result.append(((lower, upper), bounds))
    assert len(result) == order
    return result


def witness(order, bias, size, delta):
    half = order//2
    probability = (1+bias)/2
    variance = 1-bias**2
    constant = sp.factorial(half)*(variance/(4*bias**2))**half
    if order % 2:
        constant *= (1-bias)/(1+bias)
    rare = delta*constant/size**half
    nodes = {}
    for degree, factor in [(order+1, 1-delta), (half, delta)]:
        for interval, bounds in quadrature(degree):
            counts = [int(sp.floor(size*probability + sp.sqrt(size*variance)*root/2 + sp.S.Half))
                      for root in interval]
            count = counts[0]
            assert count == counts[1] and size//2 < count < size
            if count in nodes:
                assert interval == (0, 0)
            nodes[count] = [old+factor*new for old, new in zip(nodes.get(count, [0, 0]), bounds)]
    width = order+1
    basis = sp.eye(len(nodes)+1)
    unit = basis[0, :]
    law = {count: basis[index, :] for index, count in enumerate(nodes, 1)}
    law.update({size-count: rare*law[count] for count in nodes})
    if order % 2:
        law[size] = rare*(2*bias/(1-bias))**order*unit

    def marginal(count, degree):
        return sp.ff(count, degree)/sp.ff(size, degree)

    def residual():
        return sp.Matrix.vstack(*(probability**degree*unit - sum(
            (marginal(count, degree)*row for count, row in law.items()), 0*unit)
            for degree in range(width)))

    selected = list(nodes)[:width]
    matrix = sp.Matrix([[marginal(count, degree) for count in selected] for degree in range(width)])
    correction = matrix.inv()*residual()
    for index, count in enumerate(selected):
        law[count] += correction[index, :]
    assert residual().is_zero_matrix
    bounds = [(1, 1), *nodes.values()]
    masses = {}
    for count, row in law.items():
        lower = sum(min(coeff*left, coeff*right) for coeff, (left, right) in zip(row, bounds))
        upper = sum(max(coeff*left, coeff*right) for coeff, (left, right) in zip(row, bounds))
        assert lower > 0 and upper-lower < lower/sp.Integer(10)**30, (order, bias, size, count)
        masses[count] = float(lower)
    affinity = sum(math.sqrt(mass*masses.get(size-count, 0)) for count, mass in masses.items())
    return affinity/(2*math.sqrt(float(constant/size**half)))


def hermite_checks():
    cases = [(power, sp.S.Half) for power in (8, 10, 12, 20)]
    cases.extend([(32, sp.Rational(99, 100)), (48, sp.Rational(9999, 10000))])
    rows, errors = [], []
    for order in range(2, 7):
        for bias in (sp.Rational(1, 3), sp.S.Half, sp.Rational(3, 4)):
            ratios = [witness(order, bias, 10**power, delta) for power, delta in cases]
            errors.append([abs(value-math.sqrt(.5)) for value in ratios[:3]])
            assert ratios[3] < ratios[4] < ratios[5]
            assert abs(ratios[-1] - math.sqrt(.9999)) < 1e-12
            rows.append(dict(k=order, b=str(bias), ratios=[f'{value:.10f}' for value in ratios]))
    worst = np.max(errors, axis=0)
    assert worst[0] > worst[1] > worst[2] and worst[2] < 1e-10
    assert len(rows)*len(cases) == 90
    return dict(cases=[dict(n=10**power, delta=str(delta)) for power, delta in cases],
                witnesses=len(rows)*len(cases), rows=rows,
                fixed_delta_max_errors=[float(f'{value:.3g}') for value in worst])


def main():
    if not __debug__:
        raise RuntimeError('Assertions required')
    exact = finite_certificate()
    quantum_checks = [quantum(size) for size in (3, 4)]
    cones = [finite(size) for size in (2, 3, 4, 5, 7, 10)]
    assert sum(row['feasible'] for row in cones) == 127
    assert sum(row['infeasible'] for row in cones) == 40
    sparse = []
    for order in range(2, 6):
        for stretch in (100, 10000, 1000000):
            ratio = sparse_witness(order, stretch)
            if stretch == 1000000:
                assert abs(ratio-1) < .001
            sparse.append(dict(k=order, n=192*stretch**2, b='1/2', ratio=round(ratio, 10)))
    results = dict(exact=exact, quantum=quantum_checks, socp=cones, sparse=sparse,
                   hermite=hermite_checks())
    output = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    output.parent.mkdir(exist_ok=True)
    output.write_text(json.dumps(results, indent=2, sort_keys=True, allow_nan=False)+'\n',
                      encoding='utf-8', newline='\n')
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
