"""Calculate the TIP4P/2005 energy of an isolated water cluster."""
import argparse
import json
import sys
from decimal import Decimal as D, localcontext
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'checker'))
from water_energy import E, ceil_div, energy, read_json, validate

MARGINS = {90: D('0.04'), 123: D('0.05'), 293: D('0.10'), 600: D('0.25')}
SIZES = {f'free-{n}': n for n in MARGINS}
MATCH = D('0.001')


def decimal(v, up=False):
    denom = E // 10**12
    i = ceil_div(v, denom) if up else v // denom
    sign = '-' if i < 0 else ''
    whole, part = divmod(abs(i), 10**12)
    return f'{sign}{whole}.{part:012d}'


def check(name, data):
    if name not in SIZES:
        raise ValueError('unknown instance')
    n = SIZES[name]
    validate(data, n)
    low, high = energy(data)
    return dict(valid=True, instance=name, units='kJ/mol of clusters',
                lower=decimal(low), upper=decimal(high, True), score=decimal(high, True),
                category='challenge')


def compare_intervals(n, old, new):
    # Compare intervals calculated by the checker.
    with localcontext() as ctx:
        ctx.prec = 70
        lo, hi = D(old['lower']), D(old['upper'])
        l, h = D(new['lower']), D(new['upper'])
        if lo > hi or l > h:
            raise ValueError('inverted interval')
        gain_min, gain_max = lo - h, hi - l
        margin = MARGINS[n]
        if max(abs(gain_min), abs(gain_max)) <= MATCH:
            label = 'match'
        elif gain_min > 0:
            label = 'improved' if gain_min >= margin else 'below_margin'
        elif gain_max < 0:
            label = 'worse'
        else:
            label = 'unresolved'
        return dict(comparison=label, improved=(label == 'improved'),
                    minimum_gain_kJ=str(gain_min), maximum_gain_kJ=str(gain_max),
                    required_gain_kJ=str(margin),
                    match_tolerance_kJ=str(MATCH))


def compare_to_reference(result):
    name = result['instance']
    reference = json.loads((ROOT / 'records.json').read_text(encoding='ascii'))['records'][name]
    same = compare_intervals(SIZES[name], reference, result)
    return dict(reference_file=reference['file'], target_upper=reference['target_upper'], reference_lower=reference['lower'],
                reference_upper=reference['upper'], **same)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('instance', choices=tuple(SIZES))
    parser.add_argument('submission', type=Path)
    parser.add_argument('--compare', action='store_true')
    parser.add_argument('--require-improvement', action='store_true',
                        help='Exit with code 2 if the structure is valid but misses the target.')
    args = parser.parse_args()
    try:
        result = check(args.instance, read_json(args.submission))
        if args.compare or args.require_improvement:
            result.update(compare_to_reference(result))
    except (ValueError, RecursionError, OSError) as exc:
        print(json.dumps(dict(valid=False, error=('input or manifest unavailable' if isinstance(exc, OSError) else str(exc)))))
        return 1
    print(json.dumps(result))
    return 2 if args.require_improvement and not result['improved'] else 0


if __name__ == '__main__':
    sys.exit(main())
