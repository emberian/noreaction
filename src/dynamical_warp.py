"""Coupled axisymmetric Einstein–scalar rest releases. Run --help for entry points."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys


def smoke():
    # Independent analytic divergence of the York operator at off-axis points.
    from math import exp, pi
    for x,z in [(0.3,-0.7),(1.9,0.5),(0.,0.)]:
        r2 = x*x+z*z
        e = exp(-r2/2)
        A, B, C = .055, .036, .002
        p = -C/(8*pi*A)*e*(4*r2-20/3)
        q = (A*z*p-C/(8*pi)*4*z*e/3)/B
        px, pz = -A*x*z*e, A*(1-z*z)*e
        cx, cz = -B*x*e, -B*z*e
        for lhs,rhs in ((-p*px+q*cx,C*e*e*4*z*x/3),
                        (-p*pz+q*cz,C*e*e*(4*r2-20/3+4*z*z/3))):
            assert abs(8*pi*lhs-rhs)<1e-17
    print("York source identity holds at the axis and off axis.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    p = parser.add_subparsers(dest="cmd",required=True)
    p.add_parser("smoke",help="check analytic pulse sources using the standard library")
    ell = p.add_parser("initial",help="solve isolated spectral constraints")
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--build-dir",type=Path,default=Path("build"))
    p.add_parser("build",parents=[common],help="generate and compile OpenMP C kernels")
    run = p.add_parser("run",parents=[common],help="integrate one Cauchy problem")
    for sub in (ell,run):
        sub.add_argument("--case",choices=["positive","screened","pulse"],default="positive")
    run.add_argument("--nr",type=int,default=160,help="radial cells; axial cells = 2 nr")
    run.add_argument("--length",type=float,default=32,help="radial extent and axial half-length")
    run.add_argument("--end",type=float,default=15)
    run.add_argument("--radii",type=float,nargs="+",default=[6,8])
    run.add_argument("--cadence",type=float,default=.125)
    run.add_argument("--gauge",choices=["shock","log"],default="shock")
    run.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    if args.cmd=="smoke":
        return smoke()
    # Write the PID of the actual Python process, including during code generation.
    pid = args.output.with_suffix(".pid") if args.cmd=="run" else Path(args.cmd+".pid")
    pid.parent.mkdir(parents=True,exist_ok=True)
    pid.write_text(str(os.getpid())+"\n")
    if args.cmd=="build":
        from warp_nr.codegen import generate
        generate(args.build_dir)
        source = Path(__file__).resolve().parent/"warp_nr/cartoon.c"
        subprocess.run([os.environ.get("CC","gcc"),"-std=gnu11","-O3","-march=native",
            "-fopenmp","-shared","-fPIC","-I",str(args.build_dir),str(source),
            "-o",str(args.build_dir/"warp.so"),"-lm"],check=True)
    elif args.cmd=="initial":
        from warp_nr.initial import initial_data
        print(json.dumps(initial_data(args.case).info,indent=2))
    else:
        from warp_nr.evolve import run
        run(args)


if __name__=="__main__":
    main()
