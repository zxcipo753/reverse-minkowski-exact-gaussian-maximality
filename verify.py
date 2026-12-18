#!/usr/bin/env python3
"""Verify the Gaussian mass paper offline with a deterministic replay.

EXACT denotes integer or rational checks; displayed numbers can be rounded.
DEC denotes non-rigorous Decimal diagnostics. Sampled lattices are tests,
not part of the proof of the general statements. Equation numbers refer
to the accompanying manuscript. No data files or third-party packages are needed.
"""

import argparse
import random
from collections import Counter, defaultdict
from decimal import Decimal as Dec, Inexact, getcontext, localcontext
from fractions import Fraction as Rat
from functools import lru_cache
from itertools import combinations, product
from math import ceil, factorial, gcd, isqrt


getcontext().prec = 112
UNIT = 10**96
GRID = 10**18
EPS = Dec('1e-65')


def check(condition, detail='verification failed'):
    if not condition:
        raise AssertionError(detail)


def decimal(number):
    if isinstance(number, Rat):
        return Dec(number.numerator) / number.denominator
    return Dec(number)


def ceil_div(top, bottom):
    return -(-top // bottom)


@lru_cache(maxsize=8192)
def q_bounds(value):
    """Enclose UNIT exp(-value) for nonnegative rationals, allowing a zero lower bound."""
    value = Rat(value)
    check(value >= 0)
    shifts = max(0, (8 * value.numerator // value.denominator).bit_length())
    bottom = value.denominator << shifts
    low_term = high_term = low = high = UNIT
    for index in range(1, 61):
        low_term = low_term * value.numerator // (index * bottom)
        high_term = ceil_div(high_term * value.numerator, index * bottom)
        if index % 2:
            low -= high_term
            high -= low_term
        else:
            low += low_term
            high += high_term
    low -= ceil_div(high_term * value.numerator, 61 * bottom)
    low, high = max(0, low), min(UNIT, high)
    check(0 < low <= high <= UNIT)
    for _ in range(shifts):
        low = low * low // UNIT
        high = ceil_div(high * high, UNIT)
    check(0 <= low <= high <= UNIT)
    return low, high


def exp_pair(value):
    """Invert only when the enclosure of exp(-value) is strictly positive."""
    low, high = q_bounds(Rat(value))
    if not low:
        raise ValueError('cannot invert an exponential enclosure containing zero')
    return Rat(UNIT, high), Rat(UNIT, low)


def exponential_fixtures():
    check(q_bounds(0) == (UNIT, UNIT) and exp_pair(0) == (1, 1))
    tiny = Rat(1, 10**100)
    low, high = q_bounds(tiny)
    check(0 < low <= UNIT*(1-tiny) < high == UNIT)
    low, high = q_bounds(Rat(1,16))
    for power in range(7):
        cutoff = Rat(2**power, 8)
        low, high = low*low//UNIT, ceil_div(high*high, UNIT)
        check(q_bounds(cutoff) == (low, high), cutoff)
    check(q_bounds(222) == (0, 1))
    try:
        exp_pair(222)
    except ValueError:
        return
    raise AssertionError('accepted a zero lower endpoint for inversion')


def atan_pair(denom):
    partial = sum(Rat((-1)**idx, (2*idx+1)*denom**(2*idx+1)) for idx in range(90))
    return partial, partial + Rat(1, 181 * denom**181)


PI_LO = 16 * atan_pair(5)[0] - 4 * atan_pair(239)[1]
PI_HI = 16 * atan_pair(5)[1] - 4 * atan_pair(239)[0]
PI = decimal(PI_LO)
EULER = Dec(1).exp()
BASE = PI * EULER


def constants():
    lower, upper = exp_pair(1)
    check(Rat('3.14159') < PI_LO < PI_HI < Rat('3.14160'))
    check(PI_LO**2 > Rat('9.869') and PI_HI*upper < Rat('8.54'))
    check(Rat('2.71828') < lower < upper < Rat('2.71829'))
    for arg, start, end in [(2, '.693147', '.693148'), (3, '1.098612', '1.098613'),
                            (6, '1.79', '1.80'), (110, '4.70', '4.71'),
                            (320, '5.7', '5.8'), (5, '1.60', '1.61')]:
        check(exp_pair(start)[1] < arg < exp_pair(end)[0])
    check(13*Rat('.693147') > 2 and 13*Rat('4.7') > 61 > 56)
    check(exp_pair(Rat(125,26))[1] < 123 and exp_pair(Rat(126,26))[0] > 124)
    check(exp_pair('4.2')[0] > 13*Rat('4.71'))
    check(1-Rat('4.2')*(Rat(1,60)+Rat(1,110)) > Rat('.88'))
    check(exp_pair('.88')[0] > Rat('2.4') > 322/(26*Rat('5.7')))
    start = Rat('5.7')
    check(start/(13*start-1)+Rat('5.8')/320 < Rat('.1'))
    check(exp_pair('4.4')[0] > 13*start and Rat('.44')/start < Rat('.08'))
    check(exp_pair('.92')[0] > Rat('2.5') and 6*49 < 320)
    check(Rat('4.46')*start > 1)
    check(exp_pair('8.2')[0] > 2400*Rat(7,6)**2)
    check(Rat('8.2') + 18/(1-Rat(18,320)) < 28)
    check(Rat('12.1') < Rat('4.46')*lower < Rat('4.46')*upper < Rat('12.2'))
    check(Rat('8.54')*Rat('2.5')*Rat('1.79')-1 > 37)
    minimum = Rat('1.22')/Rat('.05')
    check(minimum == Rat('24.4') and 13*minimum < exp_pair(6)[0])
    check(9+Rat('.05')*minimum-6*Rat('1.22') > 0)
    check(8*(exp_pair(Rat(1,31))[1]-1) < Rat(1,2))
    check(1/(Rat(1,40)**2)*Rat(3,2) == 2400)
    print('EXACT constants (12),(17)-(25) and cutoff crossover at rank 124 passed')


def transition_probes():
    for rank in (2, 4, 5, 26, 27, 109, 110, 111, 123, 124, 319, 320, 321, 800, 2048):
        log_rank = Dec(rank).ln()
        cutoff = 13*log_rank
        check((cutoff >= Dec(rank+2)/2) == (rank <= 123))
        moment = -sum(((index+(rank-index)/cutoff)/rank).ln() for index in range(1,rank+1))/rank
        check(1-cutoff.ln()/(cutoff-1)-cutoff.ln()/rank < moment < 1)
        if 110 <= rank <= 320:
            check(moment > Dec('.88') and 2*cutoff*moment.exp() > rank+2)
        if rank >= 320:
            interp = BASE*(log_rank-Dec(6).ln())
            root = (Dec(6)/rank).sqrt()
            upper_mass = Dec(2400).ln()-root.ln()/10-2*(1-root).ln()-rank*(1-3*root**2).ln()
            lower_mass = Dec(2*rank).ln()-cutoff+(cutoff-interp)*moment.exp()-moment
            check(moment > Dec('.92') and upper_mass < 28+log_rank/20)
            check(lower_mass > 37+log_rank/10-Dec('1.22')*cutoff.ln() > upper_mass)
    for log_rank in map(Dec, ('5.77','24.4','1e3','1e9','1e30','1e100')):
        check(9+log_rank/20-Dec('1.22')*(13*log_rank).ln() > 0)
    print('DEC transition and extreme log-rank probes passed')


def scalar_t(nom):
    check(0 < nom <= Rat('.14'))
    return 2*(nom+4*nom**4/(1-Rat(9,4)*nom**5))/(1+2*nom)


def scalar_m(nom):
    check(0 < nom <= Rat('.14'))
    return 1+12*nom**3/(1-6*nom**5)


def rounded_q(value, upper):
    low, high = q_bounds(value)
    return Rat(ceil_div(high*GRID, UNIT) if upper else low*GRID//UNIT, GRID)


def check_grid(value, rounded, upper):
    low, high = q_bounds(value)
    distance = rounded-Rat(high, UNIT) if upper else Rat(low, UNIT)-rounded
    check((rounded*GRID).denominator == 1 and 0 <= distance < Rat(1, GRID),
          ('outward rounding', value, rounded, upper))


def interval_certificate():
    at_five = rounded_q(5, True)
    check_grid(5, at_five, True)
    check(scalar_t(at_five) < Rat('.0134') and scalar_m(at_five) < Rat('1.00001'))
    for first, last in ((3,5),(6,26)):
        bound = 1-Rat('1.61')*(Rat(1,4)+Rat(1,first))
        check(exp_pair(bound)[0] > Rat('1.00001')+(last-1)*Rat('.0134'))
    margins = {}
    cells = set()
    for index in range(628,1000):
        start, end = Rat(index,200), Rat(index+1,200)
        dual = Rat('9.869')/end
        check((200*start, 200*end) == (index, index+1) and dual*end == Rat(9869,1000))
        primal_q = rounded_q(start, True)
        dual_q = rounded_q(dual, True)
        right_q = rounded_q(end, False)
        check_grid(start, primal_q, True)
        check_grid(dual, dual_q, True)
        check_grid(end, right_q, False)
        primal_t = scalar_t(primal_q)
        slope, offset = scalar_t(dual_q)+1/dual, scalar_m(dual_q)
        check(right_q > 0)
        factor = 1/(1+2*right_q)
        for rank in range(2,27):
            slack = 1-factor**rank-primal_t*((rank-1)*slope+offset)
            check(10**7*slack > 29174, (index, rank, slack))
            check((index,rank) not in cells, ('duplicate cell', index, rank))
            cells.add((index,rank))
            margins[rank] = min(margins.get(rank,(1,0)), (slack,index))
    check(cells == set(product(range(628,1000), range(2,27))), 'incorrect (41) grid')
    endpoints = sum(rank in (2,26) for _,rank in cells)
    intervals = len({index for index,_ in cells})
    check((len(cells), endpoints, intervals) == (9300, 744, 372))
    for rank in (2,26):
        slack, index = margins[rank]
        print('EXACT (41) n=%d minimum %.12g at k=%d' % (rank, slack, index))
    check(min(margins, key=margins.get) == 2 and margins[2][1] == 999)
    check(margins[2][0] > Rat('.0029174') and margins[26][0] > Rat('.0095442'))
    check(margins[26][1] == 628)
    print('EXACT %d cells (%d endpoints), %d width intervals; a>=5 both groups passed' %
          (len(cells), endpoints, intervals))
    high_q = rounded_q(PI_LO, True)
    check_grid(PI_LO, high_q, True)
    theta_upper = 1+2*high_q/(1-high_q**3)
    left_lower = (26*Rat(5,4)/PI_HI+1)/(4*PI_HI)
    check(1-theta_upper**(-27)-left_lower < Rat('-.009'))
    print('EXACT n=27 at pi: (39) RHS-LHS < -0.009; scalar exclusion stops')


def theta_stats(width):
    terms = [(index**2, (-width*index**2).exp()) for index in range(1,23)]
    moments = [2*sum(radius**power*weight for radius,weight in terms if weight)
               for power in range(3)]
    total = 1+moments[0]
    return total, moments[1]/total, moments[2]/moments[1]


def hessian():
    delta = Dec('1e-25')
    for width in (PI, Dec('3.145'), Dec(4), Dec(5), Dec(9)):
        dual = PI**2/width
        total, mean, ratio = theta_stats(width)
        other, second, fourth = theta_stats(dual)
        variance = mean*(ratio-mean)
        check(abs(total-(PI/width).sqrt()*other) < EPS)
        check(abs(width*mean+dual*second-Dec('.5')) < EPS)
        check(abs((theta_stats(width+delta)[1]-theta_stats(width-delta)[1])/(2*delta)+variance) < Dec('1e-45'))
        if width == PI:
            check(abs(mean-1/(4*PI)) < EPS)
            for rank in (26,27):
                slack = 1-total**(-rank)-mean*((rank-1)*(second+1/dual)+fourth)
                check((slack > 0) == (rank == 26))
                print('DEC (39) RHS-LHS at rounded pi n=%d: %+.12g' % (rank, slack))
        for spectrum in ((1,1,1),(-1,0,1),(-2,1,4),(1,0,0)):
            size = len(spectrum)
            trace = Dec(sum(spectrum))
            squares = sum(entry**2 for entry in spectrum)
            def reference(step):
                logdet = sum((width+step*entry).ln() for entry in spectrum)
                return size*theta_stats((logdet/size).exp())[0].ln()
            minus, center, plus = (reference(step) for step in (-delta,0,delta))
            check(abs((plus-minus)/(2*delta)+mean*trace) < Dec('1e-42'))
            predicted = mean/width*(squares-trace**2/size)+variance*trace**2/size
            check(abs((plus+minus-2*center)/delta**2-predicted) < Dec('1e-42'))
        for rank in (2,8,24,26):
            check(abs((rank*variance+(rank*mean)**2)/(rank*mean)-ratio-(rank-1)*mean) < EPS)
            check(abs((1-1/Dec(rank))/dual+second+(fourth-second)/rank-
                       ((rank-1)*(second+1/dual)+fourth)/rank) < EPS)
            check(fourth >= 1 and mean > 0)
    print('DEC theta duality and finite differences of the scalar reference term in (35)-(36) passed')


def solve(matrix, target):
    rows = [list(row)+[Rat(rhs)] for row,rhs in zip(matrix,target)]
    for col in range(len(rows)):
        pivot = next(idx for idx in range(col,len(rows)) if rows[idx][col])
        rows[col], rows[pivot] = rows[pivot], rows[col]
        rows[col] = [entry/rows[col][col] for entry in rows[col]]
        for idx, row in enumerate(rows):
            if idx != col and row[col]:
                rows[idx] = [entry-row[col]*unit for entry,unit in zip(row,rows[col])]
    return [row[-1] for row in rows]


def interpolation(certificates_only=False):
    targets = range(1,9)
    scales = [Rat(1,3**idx-1) for idx in targets]
    nodes = [(scale-1)/(scale+1) for scale in scales]
    gram = [[(1-left)*(1-right)/(1-left*right) for right in nodes] for left in nodes]
    check(gram == [[2/(left+right) for right in scales] for left in scales])
    coeff = solve(gram, targets)
    residues = [entry*(1-node) for entry,node in zip(coeff,nodes)]
    values = [(1-point)*sum(res/(1-point*node) for res,node in zip(residues,nodes))
              for point in nodes]
    check(values == list(targets))
    energy = sum(entry*value for entry,value in zip(coeff,values))
    total = sum(scales)
    tails = [res*(node-1) for node,res in zip(nodes,residues)]
    norm_g = sum(residues)**2+sum(left*right/(1-first*second)
                                 for first,left in zip(nodes,tails) for second,right in zip(nodes,tails))
    correlations = [tail*value for tail,value in zip(tails,values)]
    check(norm_g/2 + sum(term/(1-node) for term,node in zip(correlations,nodes)) == 0)
    check(-sum(term/(1-node)**2 for term,node in zip(correlations,nodes)) == energy)
    check(0 < energy < Rat('.693147')/Rat('1.098613')**2)
    check(Rat('.693148')/Rat('1.098612')**2 < Rat('.842')*total)
    low, high = exp_pair(1)
    upper = Rat('.842')*PI_HI*high
    check(upper < Rat('7.191') and (high*upper-1)/(low-1) < Rat('10.8'))
    fixed, target = Rat('7.192'), Rat('10.8')
    check(1-target+low*(target-fixed) > Rat('.007'))
    check((Rat('7.2')-fixed)*125004000 > fixed*5*Rat('.693148')+10**6)
    check(Rat('2.372') < 2*PI_LO*low/Rat('7.2') < 2*PI_HI*high/Rat('7.2') < Rat('2.373'))
    print('EXACT (28)-(29),(34) E=%.14g S=%.14g ratio=%.14g' % (energy,total,energy/total))
    if not certificates_only:
        kappa = BASE*decimal(energy/total)
        print('DEC K0=%.14g transfer=%.14g crude upper=%.14g' %
              (kappa, (EULER*kappa-1)/(EULER-1), (high*upper-1)/(low-1)))
    radius = Rat(1,6561)
    check(all(1-abs(node) >= 2*radius for node in nodes))
    check(all(abs(left-right) >= 4*radius for left,right in combinations(nodes,2)))
    check(16*(2/radius)**8 < exp_pair(40)[0]**2)
    check(8*Rat('8.54')/radius < 449000)
    check(Rat(1,2*7192) > Rat(1,15000) and total > Rat(1,2))
    check(64*18 < 35**2)
    check(36*15000 < exp_pair(14)[0] and 2*(80*9+449000+14+1) < 10**6)
    for order in (1,2,3,8):
        degree = order*len(nodes)
        jets = [[Rat(factorial(power), factorial(power-deriv))*node**(power-deriv)
                 if power >= deriv else Rat(0) for power in range(degree+1)]
                for node in nodes for deriv in range(order)]
        remainder = solve([row[:-1] for row in jets],[row[-1] for row in jets])
        monic = [Rat(1)]
        denominator = [Rat(1)]
        for node in nodes*order:
            monic = [left-node*right for left,right in zip([0]+monic,monic+[0])]
            denominator = [left-node*right for left,right in zip(denominator+[0],[0]+denominator)]
        check(monic == [-entry for entry in remainder]+[1])
        check(sum(monic) == sum(denominator) != 0)
        derivative = sum(index*(top-bottom) for index,(top,bottom) in enumerate(zip(monic,denominator)))
        check(derivative/sum(monic) == order*total)
        quotient = [sum(remainder[idx+1:]) for idx in range(degree-1)]
        reconstructed = [left-right for left,right in zip(quotient+[0], [0]+quotient)]
        check(reconstructed == [sum(remainder)-remainder[0]]+[-entry for entry in remainder[1:]])
        check(sum(entry**2 for entry in quotient) <= degree**2*sum(entry**2 for entry in remainder))
    print('EXACT monomial jets, (P(1)-P)/(1-z) and Blaschke derivative at orders 1,2,3,8')
    print('EXACT (31)-(33) witness C_7.192=1000000')
    print('EXACT fixed K=7.192: bounded-mass allowance and transfer slack > 0.007 at C=10.8')


def analytic_fixtures():
    kappa = 2*PI/EULER
    def period(precision, shift):
        terms = [(shift+idx, (-precision*(shift+idx)**2/2).exp()) for idx in range(-16,17)]
        mass = sum(weight for _,weight in terms)
        mean = sum(point*weight for point,weight in terms)/mass
        var = sum((point-mean)**2*weight for point,weight in terms)/mass
        return mass, precision**2*var
    low, high = kappa, PI
    check(period(low,0)[1] < kappa < period(high,0)[1])
    check(period(kappa,0)[0].ln() > Dec('.5'))
    for _ in range(260):
        mid = (low+high)/2
        if period(mid,0)[1] < kappa:
            low = mid
        else:
            high = mid
    centered, curvature = period(mid,0)
    check(abs(curvature-kappa) < EPS)
    for index in range(21):
        point = Dec(index)/40
        mass, hess = period(mid,point)
        check(hess+EPS >= curvature)
        for step in (Dec('.01'),Dec('.13'),Dec('.23'),Dec('.5')):
            check(period(mid,point+step)[0]*period(mid,point-step)[0]*centered**2+EPS >= mass**2*period(mid,step)[0]**2)
    for tilt in (Dec('.01'),Dec('1.7'),Dec(7)):
        mgf = sum(period(mid,Dec(idx)/40-tilt/mid)[0]/period(mid,Dec(idx)/40)[0]
                  for idx in range(40))*(tilt**2/(2*mid)).exp()/40
        check(mgf <= (tilt**2/(2*kappa)).exp())
    print('DEC (1)-(9) one-dimensional stationary precision %.14g; curvature, parity, MGF passed' % mid)
    sums = [Dec(0)]*44
    radii = (Dec('.01'),Dec('.21'),Dec('.57'))
    cutoff_hits = Counter()
    for freq in range(1,9):
        lam = PI*freq
        cost = BASE*freq**2
        cutoff = ceil(cost+Dec('.05'))-1
        moments = [Dec(0)]
        bessel = [Dec(0), Dec((-1)**(freq+1))/lam]
        for degree in range(1,44):
            boundary = (-1)**(freq+(degree+1)//2) if degree%2 else 0
            moments.append((boundary+degree*moments[-1])/lam)
            if degree > 1:
                bessel.append((2*degree-1)*bessel[-1]/lam-bessel[-2])
        projection = partial = defect = Dec(0)
        weights = [Dec(0)]*len(radii)
        for degree in range(44):
            increment = (2*degree+1)*bessel[degree]**2
            projection += increment
            sums[degree] += 2*increment
            check(0 <= projection <= 1+Dec('1e-45'))
            partial += (-cost/2).exp()*sum((cost/2)**pair/factorial(pair)*lam**(degree-2*pair)*
                                           moments[degree-2*pair]/factorial(degree-2*pair)
                                           for pair in range(degree//2+1))
            defect += (1-partial)**2
            check(defect <= cost+EPS)
            for idx, root in enumerate(radii):
                weight = 3*root**2
                weights[idx] += increment*weight**degree
                check(weights[idx]+EPS >= weight**degree*projection)
                check(partial**2*root**(2*degree) <= Dec('1.5')*weights[idx]+EPS)
                if degree == cutoff:
                    check(weights[idx] >= (1-root)**2*root**(2*cost+Dec('.1'))/2400)
                    cutoff_hits[freq,degree] += 1
        check(projection > Dec('.999999999'))
    check(sums[0] == 0 and all(0 <= value <= 1 for value in sums))
    check(cutoff_hits == {(1,8):3, (2,34):3}, cutoff_hits)
    print('DEC uniform interval: 8 positive frequencies (negative by symmetry), degrees 0-43, 3 radii')
    for (freq,degree),hits in sorted(cutoff_hits.items()):
        print('DEC cutoff frequency %d, degree %d: %d radius checks' % (freq,degree,hits))


def determinant(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**idx*entry*determinant([row[:idx]+row[idx+1:] for row in rows[1:]])
               for idx,entry in enumerate(rows[0]) if entry)


def determinant_fixture():
    roots = [point for point in product((-1,0,1), repeat=4) if sum(val**2 for val in point)==2]
    check(len(roots)==24)
    for left,right in product(range(4),repeat=2):
        check(sum(point[left]*point[right] for point in roots)==12*(left==right))
    for indices in product(range(4), repeat=4):
        first,second,third,fourth = indices
        count = ((first==second and third==fourth)+(first==third and second==fourth)+
                 (first==fourth and second==third))
        check(sum(point[first]*point[second]*point[third]*point[fourth] for point in roots)==4*count)
    check(2**2*2 < 3**2)
    marginal = Counter()
    first = second = 0
    for basis in combinations(range(24),4):
        square = determinant([roots[idx] for idx in basis])**2
        if square:
            check(square >= 4)
            first += square
            second += square**2
            for idx in basis:
                marginal[idx] += square
    check(len(marginal)==24 and len(set(marginal.values()))==1)
    check(Rat(24*first,16*24**4)==Rat(24,4**4))
    bound = Rat(1)
    for rank in range(1,5):
        fraction = Rat(rank,4)
        fourth_moment = Rat(rank*(rank+2),24)
        check(fourth_moment <= fraction**2+fraction*(1-fraction)/2)
        bound *= fraction+(1-fraction)/2
    check(Rat(second,16*first) <= bound and 4*bound >= 1)
    for rank in (2,8,26,320):
        width = 13*Dec(rank).ln()
        other = width-2
        total, mean, _ = theta_stats(width)
        first_sum = rank*mean*total**rank
        check(first_sum > 2*rank*(-width).exp())
        check((theta_stats(other)[0]**rank-1).ln() >= (first_sum).ln()+2)
    print('EXACT (15)-(21) normalized D4 root-shell fixture; DEC first-shell/Jensen checks')


def shell_certificate():
    check(Rat(8,3)**12/Rat(8,5)**20 > 21/Rat(21,20)**20)
    check(exp_pair(Rat(40,21))[1] < 21)
    print('EXACT (48) strict concavity endpoint and derivative bounds passed')


def shell_probes():
    for rank in range(2,257):
        size = rank+1
        base = size**rank
        for degree in range(rank+1):
            check(size**degree*(size-degree)**rank >= base)
        check(rank**rank*size > base)
    for rank in (20,21,26,100,1000,10**6,10**20):
        size = Dec(rank+1)
        frac = Dec(1)/rank
        log_radius = frac*size.ln()-(1+frac).ln()
        check(abs(log_radius.exp()-(size**frac)*rank/size)<EPS)
        check(1 < log_radius.exp() < 4 and abs((1+frac)*rank-rank-1)<EPS)
    for groups in range(1,6):
        for copies in range(2,17):
            columns = groups*copies
            count = copies**groups
            ordered = 1
            for step in range(groups):
                ordered *= columns-step*copies
            check(ordered == factorial(groups)*count)
    print('EXACT (44)-(50) endpoints, A* minors bound through n=256; DEC threshold probes to 10^20')


LIMIT = 180


def multiply(left, right, limit):
    result = defaultdict(int)
    for power,coeff in left.items():
        for shift,value in right.items():
            if power+shift <= limit:
                result[power+shift] += coeff*value
    return {power:value for power,value in result.items() if value}


def poly_power(poly, count, limit):
    result = {0:1}
    while count:
        if count%2:
            result = multiply(result,poly,limit)
        count //= 2
        if count:
            poly = multiply(poly,poly,limit)
    return result


def root_series():
    dist = {(0,0):1}
    for length in range(1,28):
        updated = defaultdict(int)
        for (total,power),count in dist.items():
            bound = isqrt(LIMIT-power)
            for entry in range(-bound,bound+1):
                updated[total+entry,power+entry**2] += count
        dist = updated
        if length in (3,4,6,9,17,21,25,27):
            series = {power:count for (total,power),count in dist.items() if not total}
            check(series[2]==length*(length-1))
            yield 'A%d'%(length-1),length-1,length,series


def golay_weights():
    generator = sum(1<<idx for idx in (11,9,7,6,5,1,0))
    whole,section = Counter(),Counter()
    for message in range(4096):
        word = 0
        for idx in range(12):
            if message & (1<<idx):
                word ^= generator<<idx
        weight = bin(word).count('1')
        weight += weight%2
        whole[weight,None] += 1
        if word%4 in (0,3):
            section[weight,word%2] += 1
    check(whole == {(0,None):1,(8,None):759,(12,None):2576,(16,None):759,(24,None):1})
    check(sum(section.values()) == 2048)
    return whole,section


def affine_weights(length):
    """Affine functions on four bits, shortened at zero for length 15."""
    weights = Counter()
    for mask in range(16):
        weight = sum(bin(mask & point).count('1')%2 for point in range(16))
        weights[weight,None] += 1
        if length == 16:
            weights[16-weight,None] += 1
    return weights


@lru_cache(maxsize=None)
def coordinate_power(shift, parity, signed, paired, count):
    polys = Counter()
    bound = isqrt(8*LIMIT)+1
    for entry in range(-bound,bound+1):
        if entry%2==parity:
            power = (2*entry+shift)**2*(1+paired)
            if power <= 8*LIMIT:
                polys[power] += (-1)**((entry-parity)//2%2) if signed and not paired else 1
    return poly_power({power:count for power,count in polys.items() if count}, count, 8*LIMIT)


def code_series(length, weights, shifts):
    """Sum (2u+shift)/sqrt(8), with u mod 2 in the code and sum(u) = 2*shift mod 4."""
    result = Counter()
    for shift, signed in product(shifts, (0,1)):
        for (weight,pair),count in weights.items():
            ones = weight-(2*pair if pair is not None else 0)
            zeros = length-ones-(2 if pair is not None else 0)
            term = multiply(coordinate_power(shift,0,signed,False,zeros),
                            coordinate_power(shift,1,signed,False,ones),8*LIMIT)
            if pair is not None:
                term = multiply(term,coordinate_power(shift,pair,signed,True,1),8*LIMIT)
            for power,coeff in term.items():
                result[power] += (-1)**(shift*signed)*count*coeff
    check(all(not value or (power%8==0 and value>0 and value%2==0) for power,value in result.items()))
    return {power//8:value//2 for power,value in result.items() if value}


def named_series():
    yield from root_series()
    integer = {idx**2:2 if idx else 1 for idx in range(isqrt(LIMIT)+1)}
    for rank in (3,4,5,8,16,20,23,24,26,27,32,48,64):
        series = {power:value for power,value in poly_power(integer,rank,LIMIT).items() if not power%2}
        check(series[2] == 2*rank*(rank-1))
        yield 'D%d'%rank,rank,4,series
    eisenstein = {0:1}
    for index in range(1,LIMIT//2+1):
        eisenstein[2*index] = 240*sum(div**3 for div in range(1,index+1) if not index%div)
    odd = {(2*idx+1)**2:2 for idx in range(isqrt(LIMIT)+1)}
    coset = poly_power(odd,8,4*LIMIT)
    integers = poly_power(integer,8,LIMIT)
    check(all(eisenstein[idx] == integers[idx]+coset.get(4*idx,0)//2 for idx in range(0,LIMIT+1,2)))
    yield 'E8',8,1,eisenstein
    for length,weights,kissing,det_sq in ((16,(1,30,1),4320,256),(15,(1,15),2340,512)):
        inventory = affine_weights(length)
        check(inventory == {(8*idx,None):count for idx,count in enumerate(weights)})
        check(det_sq*sum(inventory.values())**2 == 2**(length+2))
        series = code_series(length,inventory,(0,))
        check(series[4]==kissing)
        yield ('BW16' if length==16 else 'Lambda15'),length,det_sq,series
    whole, section = golay_weights()
    leech = code_series(24,whole,(0,1))
    laminated = code_series(24,section,(0,1))
    check(leech[4]==196560 and leech[6]==16773120 and laminated[4]==93150)
    delta = {2:1}
    for power in range(2,LIMIT+1,2):
        delta = multiply(delta,poly_power({0:1,power:-1},24,LIMIT),LIMIT)
    cube = poly_power(eisenstein,3,LIMIT)
    check(all(leech.get(power,0)==cube.get(power,0)-720*delta.get(power,0) for power in range(LIMIT+1)))
    yield 'Lambda23',23,4,laminated
    yield 'Leech',24,1,leech


def normalization(rank, det_sq):
    if det_sq == 1:
        return Rat(1),Rat(1)
    scale = 10**52
    low, high = 0,scale
    target = scale**rank
    while high-low > 1:
        mid = (low+high)//2
        if mid**rank*det_sq <= target:
            low = mid
        else:
            high = mid
    check(low**rank*det_sq <= target < high**rank*det_sq)
    return Rat(low,scale),Rat(high,scale)


@lru_cache(maxsize=1024)
def z_mass(rank, width):
    """Include squares below 144; the one-dimensional remainder is at most 4q^144."""
    low,high = q_bounds(width)
    check(high < UNIT//2)
    lower,upper = 0,4*UNIT
    for power in range(144,0,-1):
        if power<144 and isqrt(power)**2==power:
            lower += 2*UNIT
            upper += 2*UNIT
        lower = lower*low//UNIT
        upper = ceil_div(upper*high,UNIT)
    return (UNIT+lower)**rank//UNIT**(rank-1)-UNIT,ceil_div((UNIT+upper)**rank,UNIT**(rank-1))-UNIT


def named_mass(rank, series, scale, width):
    """Assume a complete integer-shell prefix and spacing at least one before scaling."""
    lower = q_bounds(width*scale[1])[0]
    upper = q_bounds(width*scale[0])[1]
    low = high = 0
    for power in range(LIMIT,0,-1):
        low = (low+series.get(power,0)*UNIT)*lower//UNIT
        high = ceil_div((high+series.get(power,0)*UNIT)*upper,UNIT)
    check(rank<=64 and upper*3 < UNIT and exp_pair(Rat(64,2*(LIMIT+1)))[1] < Rat(3,2))
    count = (1+2*(1+isqrt(LIMIT+2)))**rank
    tail = ceil_div(2*count*upper**(LIMIT+1),UNIT**LIMIT)
    return low,high+tail


def adversarial_lattices():
    cases = 0
    labels, pairs, models = set(), set(), set()
    for name,rank,det_sq,series in named_series():
        check(name not in labels, name)
        labels.add(name)
        models.add((rank,det_sq,tuple(sorted(series.items()))))
        scale = normalization(rank,det_sq)
        first = min(power for power in series if power)
        check(series[0]==1 and first*scale[0]>=1)
        log_rank = Dec(rank).ln()
        threshold = Rat(int(13*log_rank*10**52),10**52)
        widths = [Rat(2),Rat('2.9'),Rat('3.14'),Rat('3.145'),Rat(PI),Rat('3.3'),Rat(4),
                  Rat(5),Rat(7),Rat(10),Rat(rank+2,2),threshold,
                  Rat(Dec('7.2')*log_rank),Rat(Dec('10.8')*log_rank)]
        benchmark = None
        for width in widths:
            low,high = named_mass(rank,series,scale,width)
            ref_low,ref_high = z_mass(rank,width)
            check(0 < low <= high < ref_low <= ref_high, (name,width,low,high,ref_low))
            if width == Rat(PI):
                benchmark = Rat(high,ref_low)
            if width == threshold:
                check(rank**12*high < 2*UNIT < rank**12*ref_low)
            if width == Rat(Dec('7.2')*log_rank):
                check(2*high < UNIT)
            cases += 1
            pairs.add((name,width))
        if name in ('A2','A26','D3','D26','D64','E8','BW16','Lambda15','Lambda23','Leech'):
            print('EXACT %-9s n=%d Nmin=%d F/F_Z upper at rounded pi %.12g (display rounded)' %
                  (name,rank,series[first],benchmark))
    check((len(labels), cases, len(pairs), len(models)) == (26,364,360,25))
    print('EXACT %d labels, %d visits, %d distinct label-exponent pairs, %d distinct series keys' %
          (len(labels), cases, len(pairs), len(models)))
    print('EXACT named comparisons with tails at rational inputs (pi and log scales are surrogates)')


def extremes():
    correction_bound = Dec('1e-430')
    check(0 < Dec(-1000).exp() < correction_bound)
    guarded = 0
    for rank in (320,10**4,10**6,10**10,10**12,10**24):
        with localcontext() as ctx:
            ctx.prec = 50+27*len(str(rank))
            log_rank = Dec(rank).ln()
            scale = (-2*Dec(2).ln()/rank).exp()
            for width in (PI,Dec('7.2')*log_rank,Dec('10.8')*log_rank,13*log_rank):
                def logtheta(arg, sign):
                    return (1+2*sum(sign**idx*(-arg*idx**2).exp() for idx in range(1,30))).ln()
                plus = rank*logtheta(width*scale,1)
                minus = rank*logtheta(width*scale,-1)
                compare = rank*logtheta(width,1)
                if minus-plus < -1000:
                    baseline = plus-Dec(2).ln()
                    with localcontext() as guard:
                        guard.traps[Inexact] = True
                        gap = compare-baseline
                    check(gap > correction_bound, (rank, width, gap))
                    check(ctx.prec+gap.adjusted()-compare.adjusted() >= 50)
                    guarded += 1
                else:
                    actual = plus+((1+(minus-plus).exp())/2).ln()
                    check(0 < actual < compare)
                    if width != PI:
                        check(actual < Dec('1.5').ln())
    check(guarded == 5)
    print('DEC normalized D_n samples n=320..10^24 at rounded pi and log scales; %d guarded gaps' % guarded)


@lru_cache(maxsize=None)
def progression_bounds(width, remainder, step):
    """Both omitted rays start at distance at least 12 and have gaps at least one."""
    low = high = 0
    check(width>=2 and 0<=remainder<7 and step in (1,7))
    for index in range(-12,13):
        point = index*step+(remainder if step==7 else Rat(remainder,7))
        lower,upper = q_bounds(width*point**2)
        low += lower
        high += upper
    return low,high+4*q_bounds(144*width)[1]


def boundary_cases(seed):
    rng = random.Random(seed)
    cases = 0
    for rank in (8,16,23,24,26,27,110,124,320,666):
        twist = [rng.randrange(1,7) for _ in range(rank-1)]
        for width in (Rat(2),Rat(PI),Rat(5),Rat(13*Dec(rank).ln())):
            upper = 0
            for residue in range(7):
                term = progression_bounds(width,residue,7)[1]
                for entry in twist:
                    term = ceil_div(term*progression_bounds(width,residue*entry%7,1)[1],UNIT)
                upper += term
            check(upper-UNIT < z_mass(rank,width)[0], (rank,width))
            cases += 1
    for side_lengths in ((1,3,7),(3,3,3),(2,4,5,7)):
        largest = max(side_lengths)
        rank = len(side_lengths)
        square = sum(entry**2 for entry in side_lengths)
        check(Rat(square,4) <= Rat(square,3) < 2*exp_pair(1)[0]*rank*largest**2/PI_HI)
        low = high = UNIT
        for side in side_lengths:
            first,last = z_mass(1,Rat(5*largest**2,side**2))
            low = low*(UNIT+first)//UNIT
            high = ceil_div(high*(UNIT+last),UNIT)
        ref_low,ref_high = z_mass(rank,Rat(5))
        if len(set(side_lengths))==1:
            check(low-UNIT <= ref_high and high-UNIT >= ref_low)
        else:
            check(high-UNIT < ref_low)
    print('EXACT (26) %d shear comparisons up to n=666; (42)-(43) boxes incl. equality overlap' % cases)


def check_gram(gram):
    rank = len(gram)
    check(rank in (2,3) and all(len(row) == rank for row in gram), 'expected a square rank-2 or rank-3 matrix')
    check(all(isinstance(entry, (int,Rat)) for row in gram for entry in row), 'expected rational entries')
    check(all(gram[row][col] == gram[col][row] for row,col in combinations(range(rank),2)),
          'expected a symmetric Gram matrix')


def stable_small(gram):
    """Sufficient stability filter in the strict spectral window I/2 < G < 2I."""
    check_gram(gram)
    rank = len(gram)
    check(determinant(gram)==1, 'expected determinant one')
    for length in range(1,rank+1):
        minor = [[gram[row][col]-(Rat(1,2) if row==col else 0) for col in range(length)]
                 for row in range(length)]
        if determinant(minor)<=0:
            return False
        complement = [[(2 if row==col else 0)-gram[row][col] for col in range(length)]
                      for row in range(length)]
        if determinant(complement)<=0:
            return False
    for idx in range(rank):
        if gram[idx][idx]<1:
            return False
        cofactor = [row[:idx]+row[idx+1:] for num,row in enumerate(gram) if num!=idx]
        if determinant(cofactor)<1:
            return False
    return True


def gram_sample(rng,index):
    rank = 2 if index%3==0 else 3
    denominator = 10**(rng.randint(7,16) if index%13==0 else 3)
    shear = Rat(rng.randint(1,170)*rng.choice((-1,1)),denominator)
    skew = Rat(rng.randint(1,170)*rng.choice((-1,1)),denominator)
    other = Rat(rng.randint(1,170)*rng.choice((-1,1)),denominator)
    share = Rat(rng.randint(1,4),10) if index%5 else Rat(0)
    top = 1+share*shear**2
    if rank==2:
        return [[top,shear],[shear,(1+shear**2)/top]]
    middle = 1+share*other**2
    bottom = (1+middle*skew**2+top*other**2-2*shear*other*skew)/(top*middle-shear**2)
    return [[top,shear,skew],[shear,middle,other],[skew,other,bottom]]


@lru_cache(maxsize=None)
def shell_terms(rank, start, stop):
    bound = isqrt(stop-1)
    terms = []
    for point in product(range(-bound,bound+1), repeat=rank):
        if not start<=sum(entry**2 for entry in point)<stop:
            continue
        if next(entry for entry in point if entry)<0:
            continue
        terms.append(tuple(left*right for left in point for right in point))
    return terms


def refine(gram,width):
    """Test strict mass separation; the tail needs G >= I/2, not stability."""
    check_gram(gram)
    rank = len(gram)
    width = Rat(width)
    check(width>=Rat('3.14'))
    for size in range(1,rank+1):
        for indices in combinations(range(rank),size):
            minor = [[2*gram[row][col]-(row==col) for col in indices] for row in indices]
            check(determinant(minor) >= 0, 'tail bound requires G >= I/2')
    flat = [entry for row in gram for entry in row]
    denom = 1
    for entry in flat:
        denom *= entry.denominator//gcd(denom,entry.denominator)
    numerators = [int(entry*denom) for entry in flat]
    ref_low,ref_high = z_mass(rank,width)
    start,low,high = 1,0,0
    for stop in (2,6,12,24,48,96,160):
        radii = Counter(sum(integral*coeff for integral,coeff in zip(numerators,term))
                        for term in shell_terms(rank,start,stop))
        for radius,count in radii.items():
            lower,upper = q_bounds(width*Rat(radius,denom))
            low += 2*count*lower
            high += 2*count*upper
        tail = 2*(1+2*(1+isqrt(stop+1)))**rank*q_bounds(width*stop/2)[1]
        if high+tail<ref_low:
            return 'below',stop,Rat(ref_low-high-tail,ref_low)
        if low>ref_high:
            return 'above',stop,Rat(ref_high-low,ref_high)
        start = stop
    return 'unresolved',stop,Rat(0)


def cegar(seed, trials):
    """Refine overlapping mass intervals by adding exact coordinate shells."""
    rng = random.Random(seed)
    check(exp_pair(Rat('3.14')/2-Rat(3,4))[0]>2)
    unstable = [[Rat(2,3),Rat(0)],[Rat(0),Rat(3,2)]]
    check(not stable_small(unstable) and refine(unstable,Rat(PI))[0]=='above')
    print('CONTROL det-one diag(2/3,3/2) fails stability and beats Z^2 as expected')
    plane = [[1,Rat(1,2),0],[Rat(1,2),1,0],[0,0,Rat(4,3)]]
    check(not stable_small(plane) and determinant([row[:2] for row in plane[:2]]) == Rat(3,4))
    for width in (Rat(PI),Rat(5),Rat(9)):
        check(refine(plane,width)[:2] == ('above',6))
    print('CONTROL det-one rank 3, minimum 1, plane covolume sqrt(3)/2: above at rounded pi, 5, 9')
    identity = [[1,0],[0,1]]
    check(stable_small(identity) and refine(identity,Rat(PI)) == ('unresolved',160,Rat(0)))
    print('CONTROL Z^2 equality: intervals overlap at stop 160, not a strict comparison')
    fixed = [Rat('3.14'),Rat(PI),Rat('3.145'),Rat(5),Rat(9),Rat(13),Rat(26),Rat(40)]
    counts,levels = Counter(),Counter()
    samples = set()
    rejected = 0
    closest = (Rat(1),0,0)
    for index in range(trials):
        gram = gram_sample(rng,index)
        rank = len(gram)
        if not stable_small(gram):
            rejected += 1
        else:
            width = rng.choice(fixed) if index%2 else Rat(rng.randint(3140,9000),1000)
            status,stop,gap = refine(gram,width)
            if status!='below':
                raise AssertionError((status,'REPLAY',seed,index,gram,width,stop,gap))
            closest = min(closest,(gap,index,rank))
            samples.add((tuple(map(tuple,gram)),width))
            counts[rank] += 1
            levels[stop] += 1
    distinct = len({gram for gram,_ in samples})
    check(sum(counts.values()) + rejected == trials)
    if (seed, trials) == (261029238, 44570):
        check(counts == {2: 14857, 3: 6823} and rejected == 22890)
        check((distinct, len(samples)) == (9617, 20199))
        check(levels == {6: 14613, 12: 5847, 24: 703, 48: 512, 96: 5})
        check(closest[1:] == (5343, 2))
    print('CEGAR seed=%d attempted=%d retained=%s filtered=%d stops=%s' %
          (seed,trials,dict(sorted(counts.items())),rejected,dict(sorted(levels.items()))))
    if counts:
        print('CEGAR %d retained trials, %d distinct Gram matrices, %d distinct matrix-exponent pairs' %
              (sum(counts.values()), distinct, len(samples)))
        print('CEGAR smallest certified relative lower gap %.8g at index %d (n=%d); unresolved=0' % closest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--certificates-only', action='store_true',
                        help='check the rational inequalities without the Decimal or lattice probes')
    parser.add_argument('--seed', type=int, default=261029238, help='fixed random seed (default: 261029238)')
    parser.add_argument('--trials', type=int, default=44570, help='Gram proposals (default: 44570; 0 skips proposals)')
    args = parser.parse_args()
    if args.trials < 0:
        parser.error('--trials must be nonnegative')
    exponential_fixtures()
    constants()
    interval_certificate()
    interpolation(args.certificates_only)
    shell_certificate()
    if args.certificates_only:
        print('PASS. Rational certificates only; no lattice sampling or Decimal probes.')
        return
    transition_probes()
    hessian()
    analytic_fixtures()
    determinant_fixture()
    shell_probes()
    adversarial_lattices()
    extremes()
    boundary_cases(args.seed)
    cegar(args.seed, args.trials)
    print('PASS. Finite certificates and diagnostics only; the general proofs are in the manuscript.')


if __name__ == '__main__':
    main()
