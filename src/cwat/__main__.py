"""Command-line entry point for reproducible certificate computation."""
import argparse
import json
import sys
from pathlib import Path
from .io import read_json, compute, verify


def main():
    p=argparse.ArgumentParser(description='Verify a rational finite wave model.')
    sub=p.add_subparsers(dest='action',required=True)
    gen=sub.add_parser('certify',help='compute exact certificate')
    gen.add_argument('problem')
    gen.add_argument('--output',help='write JSON certificate; otherwise print it')
    chk=sub.add_parser('verify',help='recompute and check a certificate')
    chk.add_argument('problem')
    chk.add_argument('certificate')
    args=p.parse_args()
    try:
        problem=read_json(args.problem)
        if args.action=='verify':
            verify(problem,read_json(args.certificate))
            print('PASS: entire certificate recomputed and matched')
        else:
            result=json.dumps(compute(problem),indent=2,sort_keys=True)+'\n'
            if args.output:
                Path(args.output).write_text(result,encoding='utf-8')
            else:
                print(result,end='')
    except (ValueError, TypeError, ArithmeticError, OSError, KeyError, IndexError) as exc:
        print(f'FAIL: {exc}',file=sys.stderr)
        return 1
    return 0


if __name__=='__main__':
    sys.exit(main())
