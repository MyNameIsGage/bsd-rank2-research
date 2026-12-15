#!/usr/bin/env python3
"""Ordinary cyclotomic coefficients modulo p^2 and p^3 over Q."""
import argparse
import json
from math import isqrt
import os
from pathlib import Path
import sys
from time import perf_counter

from fricke import fricke_rows
from integrate import control, depth_shift, integrate, valuation
from pari import Pari, facts, model_vector, peak_kib, require, resolve
from rows import exact_rows

SCHEMA = "hecke-row/1"
ENGINES = ("auto", "exact", "fricke")


def choose_engine(engine,curve,p,n):
    if engine!="auto":
        return engine
    # The batched Fricke grid is quadratic in the final denominator.
    squarefree = all(e==1 for _,e in curve["factors"])
    if squarefree and (curve["torsion"]*curve["isogeny_lcm"])%p and p**(n+1)<=2500:
        return "fricke"
    return "exact"


def statement(data,curve,checks,out,p,r,k):
    """The analytic Sha estimate is diagnostic only. It supplies no upper bound."""
    bsd = {"available":False}
    v = valuation(out["c_r"],p) if out["c_r"] else None
    result = dict(status="inconclusive",sha_p_primary_trivial_certified=False,
                  valuation=v, valuation_at_least=k if v is None else v,
                  upper_bound=None, reasons=[])
    failed = result["reasons"]
    if v is None:
        result["status"] = "vanishing_modulus"
        failed.append("coefficient_zero_at_requested_precision")
    if data["rank"][:2]!=[r,r]:
        failed.append("degree_does_not_match_proven_rank")
    if not (out["lower_moments_zero"] and out["lower_coefficients_zero"]):
        failed.append("lower_terms_nonzero")
    for name in ("p_at_least_five","nonanomalous","tamagawa_unit","torsion_unit",
                 "residual_surjectivity_witness"):
        if not checks[name]:
            failed.append(name+"_not_verified")
    if "heights" not in data:
        failed.append("no_full_p_saturated_height_data")
        return bsd,result
    alpha,(ve,ue),(vr,ur),target = data["heights"]
    require(alpha==out["alpha"], "ordinary root disagreement")
    bsd.update(available=target>=0, analytic_rank=data["analytic_rank"],
               real_bsd_quotient=data["quotient"], sha_analytic_estimate=data["sha"] or None,
               v_epsilon=ve,epsilon_unit_mod_p3=ue,v_R_gamma=vr,R_gamma_unit_mod_p3=ur,
               product=target if target>=0 else None,
               agrees=target==out["c_r"] if target>=0 else None,
               precisions=[12+2*r,17+2*r], saturation_below=max(16,p+1),
               basis_rational_pairs=data["basis"])
    if target>=0 and target!=out["c_r"]:
        failed.append("numerical_BSD_disagreement")
    if not failed:
        bound = v-ve-vr-valuation(curve["finite_tamagawa"],p)+2*valuation(curve["torsion"],p)
        require(bound>=0,"negative leading-term bound, check normalization")
        result["upper_bound"] = bound
        if bound==0:
            result.update(status="certified",sha_p_primary_trivial_certified=True)
        else:
            failed.append("positive_upper_bound")
    return bsd,result


def compute(gp,model,p,k,want,engine,verify_direct=False,expected_N=None,baseline=False):
    model_vector(model)
    require(type(p) is int and p>2 and p%2,"expected an odd prime p")
    # Bound trial division on large CLI or replay inputs.
    prime = (all(p%d for d in range(3,isqrt(p)+1,2)) if p.bit_length()<=32
             else gp.run(f"print(isprime({p}));")==["1"])
    require(prime,"expected an odd prime p")
    require(type(want) is int and want>=-1,"invalid degree")
    require(type(k) is int and k in (2,3) and engine in ENGINES, "bad mode")
    require(type(verify_direct) is bool, "invalid direct flag")
    data,curve,checks = facts(gp,model,p,k,want)
    require(expected_N in (None,curve["conductor"]),"label/model conductor mismatch")
    request = dict(model=curve["model"],p=p,k=k,degree=want,engine=engine,direct=verify_direct)
    result = dict(schema=SCHEMA,request=request,pari=data["version"],curve=curve,
                  hypotheses=checks, image_witness=data.get("image",[]))
    if not checks["ordinary"]:
        return unsupported(result,"bad_reduction" if not checks["good"] else "supersingular")
    lo,hi,r = data["rank"]
    result.update(rank_bounds=[lo,hi] if lo>=0 else None,degree=r,modulus=p**k)
    if baseline:
        return control(gp,curve,p,k,r)
    m = depth_shift(r,p)
    method = choose_engine(engine,curve,p,m+k)
    try:
        provider = fricke_rows if method=="fricke" else exact_rows
        row,stats = provider(gp,curve,p,k,m)
    except ValueError as exc:
        if "nonintegral plus symbol" in str(exc) or "nonintegral row" in str(exc):
            return unsupported(result,"nonintegral_plus_symbol")
        raise
    out = integrate(row,curve,p,k,r)
    if verify_direct:
        out["direct"] = control(gp,curve,p,k,r)
        require(out["direct"]==out["coefficients"],"direct integral mismatch")
    bsd,claim = statement(data,curve,checks,out,p,r,k)
    result.update(symbols=stats,integral=out,bsd=bsd,conclusion=claim)
    return result


def unsupported(result,reason):
    result["conclusion"] = dict(status="unsupported",sha_p_primary_trivial_certified=False,
                                reasons=[reason])
    return result


def replay(gp,certificate):
    require(isinstance(certificate,dict) and certificate.get("schema")==SCHEMA,"unknown certificate")
    req = certificate["request"]
    require(isinstance(req,dict),"malformed request")
    result = compute(gp,req["model"],req["p"],req["k"],req["degree"],req["engine"],req["direct"])
    require(json.dumps(result,sort_keys=True)==json.dumps(certificate,sort_keys=True),
            "certificate differs from recomputation")
    return result


def report(cert):
    p = cert["request"]["p"]
    status = cert["conclusion"]
    print(f'N = {cert["curve"]["conductor"]}   p = {p}   a_p = {cert["curve"]["trace"]}')
    print("  ".join(f'{key}={value}' for key,value in cert["hypotheses"].items()))
    if "integral" in cert:
        out,b = cert["integral"],cert["bsd"]
        print(f'{cert["symbols"]["method"]}   c_{cert["degree"]} = {out["c_r"]} mod {cert["modulus"]}')
        print(f'Connected moments {out["moments"]}   lower zero={out["lower_moments_zero"]}')
        print("Stirling checks passed in both directions")
        print(f'BSD product {b["product"]}   agrees={b["agrees"]}' if b["available"]
              else "BSD comparison unavailable for this degree or basis")
    print("Sha[p^infinity] = 0 certified" if status["sha_p_primary_trivial_certified"]
          else status["status"]+"  "+", ".join(status["reasons"]))


def parser():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("curve",nargs="?",help="Cremona or LMFDB label, or five rational coefficients [a1,a2,a3,a4,a6]")
    ap.add_argument("--curve",dest="named_curve")
    ap.add_argument("-p","--prime","--p",type=int)
    ap.add_argument("-r","--rank",default="auto",help="degree, default auto via ellrank")
    ap.add_argument("--mod",choices=("p2","p3"),default="p2")
    ap.add_argument("--engine",choices=ENGINES,default="auto")
    ap.add_argument("--gp",help="GP executable, default BSD_GP or gp on PATH")
    ap.add_argument("--stack-mb",type=int,default=512)
    ap.add_argument("--timeout",type=int,default=80,help="seconds per GP subprocess")
    ap.add_argument("--ecdata",type=Path,default=os.getenv("ECDATA"),help="Cremona ecdata checkout")
    ap.add_argument("--fetch-label",action="store_true",
                    help="allow HTTPS lookup of a missing label in pinned public ecdata")
    ap.add_argument("--direct",action="store_true",help="also build full PARI symbol space and sum at frozen depth")
    ap.add_argument("--output","--certificate","-o",type=Path,help="write JSON certificate")
    ap.add_argument("--json",action="store_true",help="print JSON instead of text")
    ap.add_argument("--replay",type=Path,help="recompute certificate using its embedded minimal model")
    ap.add_argument("--profile",action="store_true",help=argparse.SUPPRESS)
    ap.add_argument("--baseline",action="store_true",help=argparse.SUPPRESS)
    return ap


def main():
    ap = parser()
    args = ap.parse_args()
    require(args.stack_mb>0 and args.timeout>0,"stack size and timeout must be positive")
    gp = Pari(args.gp,args.stack_mb,args.timeout,args.profile)
    start = perf_counter()
    if args.replay:
        require(not any((args.curve,args.named_curve,args.prime,args.output,args.baseline)),
                "use --replay without a curve, output or prime")
        result = replay(gp,json.loads(args.replay.read_text(encoding="utf8")))
    else:
        curve = args.curve or args.named_curve
        if not curve or not args.prime or args.curve and args.named_curve:
            ap.error("supply one curve and -p, or use --replay")
        want = -1 if args.rank=="auto" else int(args.rank)
        require(want>=0 or args.rank=="auto","rank must be nonnegative or auto")
        model,N = resolve(curve,gp,args.ecdata,args.fetch_label)
        result = compute(gp,model,args.prime,int(args.mod[1]),want,
                         args.engine,args.direct,N,args.baseline)
    if args.profile:
        print(json.dumps(dict(seconds=perf_counter()-start,python_peak_kib=peak_kib(),
                              gp_peak_kib=gp.peak,result=result)))
        return 0
    require(not args.baseline,"baseline is internal to the benchmark")
    payload = json.dumps(result,indent=2,allow_nan=False)
    if args.output:
        args.output.write_text(payload+"\n",encoding="utf8",newline="\n")
    if args.json:
        print(payload)
    else:
        if args.replay:
            print("Replay matched")
        report(result)
    return 2 if result["conclusion"]["status"]=="unsupported" else 0


if __name__=="__main__":
    try:
        sys.exit(main())
    except (ValueError,TypeError,KeyError,OSError,ZeroDivisionError) as exc:
        print(f"hecke_row: {exc}",file=sys.stderr)
        sys.exit(2)
