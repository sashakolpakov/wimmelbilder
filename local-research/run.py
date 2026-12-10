#!/usr/bin/env python3
"""Run the organized local research tools from any working directory."""
import argparse
import os
import runpy
import sys
import unittest
from pathlib import Path


HERE=Path(__file__).resolve().parent
REPO=HERE.parent
SRC=HERE/'src'
BENCHMARKS=HERE/'benchmarks'
TESTS=HERE/'tests'


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    sub=parser.add_subparsers(dest='command',required=True)
    tests=sub.add_parser('test',help='run the full local test suite')
    tests.add_argument('--pattern',default='test_*.py')
    bench=sub.add_parser('benchmark',help='run a benchmark by file name')
    bench.add_argument('name')
    bench.add_argument('args',nargs=argparse.REMAINDER)
    module=sub.add_parser('module',help='run a module inside src')
    module.add_argument('name')
    module.add_argument('args',nargs=argparse.REMAINDER)
    script=sub.add_parser('script',help='run an individual source script')
    script.add_argument('name')
    script.add_argument('args',nargs=argparse.REMAINDER)
    args=parser.parse_args()
    os.chdir(REPO)
    sys.path[:0]=[str(SRC),str(BENCHMARKS)]
    if args.command=='test':
        suite=unittest.defaultTestLoader.discover(str(TESTS),pattern=args.pattern)
        result=unittest.TextTestRunner(verbosity=1).run(suite)
        return 0 if result.wasSuccessful() else 1
    if args.command=='module':
        if not (args.name.startswith('five_hypotheses.') or args.name.startswith('relation_study.')):
            parser.error('module must belong to five_hypotheses or relation_study')
        sys.argv=[args.name,*args.args]
        runpy.run_module(args.name,run_name='__main__')
        return 0
    root=BENCHMARKS if args.command=='benchmark' else SRC
    name=args.name if args.name.endswith('.py') else args.name+'.py'
    if Path(name).name!=name:
        parser.error('use a file name, not a path')
    path=root/name
    if not path.is_file():parser.error('file not found: '+str(path))
    sys.argv=[str(path),*args.args]
    runpy.run_path(str(path),run_name='__main__')
    return 0


if __name__=='__main__':
    raise SystemExit(main())
