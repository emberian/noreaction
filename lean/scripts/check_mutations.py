"""Check public theorem axioms and require seven localized proof failures.

Run after lake build, from any working directory. --runner optionally supplies
an executable prefix for each Lake subprocess (e.g. a resource controller).
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import re
import shlex
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
MUTATIONS = (
    ("MomentumLedger", "zero_adm_mass_steady_cruise",
     "(bounded : ∀ t, 0 ≤ t → (s t).negative ≤ cap)", "(bounded : True)", "negative-energy cap"),
    ("MomentumLedger", "positive_energy_diameter",
     "(ha : s₀.negative = 0) (hb : s₁.negative = 0)", "(ha : True) (hb : True)", "energy sign"),
    ("MomentumLedger", "positive_energy_diameter",
     "(h : Closed s₀ s₁ t₀ t₁)", "(h : True)", "boundary closure"),
    ("FTLTrilemma", "subluminal_invariant",
     "(hq : Admissible q)", "(hq : True)", "boost admissibility"),
    ("FieldTails", "first_moment_integrable_iff", "↔ 4 < p", "↔ 3 < p", "moment exponent"),
    ("TractorGeometry", "zero_tide_tractor_bound_3d",
     "3 * (∑ i", "4 * (∑ i", "tractor coefficient"),
    ("PayloadDelivery", "payload_delivery_mass_bound",
     "(causal : ‖P_rem‖ ≤ E_rem)", "(causal : True)", "remnant causality"),
)


def run_lean(path, runner):
    proc = subprocess.run([*runner, "lake", "env", "lean", "-j1", "-DwarningAsError=true", str(path)],
                          cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return proc.returncode, proc.stdout


def check_axioms(directory, runner):
    names = []
    for file in sorted((ROOT / "NoReaction").glob("*.lean")):
        namespace = ""
        for line in file.read_text().splitlines():
            if line.startswith("namespace "):
                namespace = line.split()[1]
            if match := re.match(r"^theorem ([\w.']+)", line):
                names.append(namespace + "." + match[1])
    path = directory / "Axioms.lean"
    path.write_text("module\nimport NoReaction\n" + "".join(f"#print axioms {n}\n" for n in names))
    code, output = run_lean(path, runner)
    if code:
        raise RuntimeError(output)
    observed = set()
    for name in names:
        found = re.search(r"'" + re.escape(name) +
                          r"' (?:does not depend on any axioms|depends on axioms:\s*\[([^\]]*)\])", output)
        if not found:
            raise RuntimeError(f"No axiom report for {name}")
        axioms = {s.strip() for s in (found[1] or "").split(",") if s.strip()}
        if axioms - ALLOWED:
            raise RuntimeError(f"{name} depends on {sorted(axioms - ALLOWED)}")
        observed.update(axioms)
    print(f"{len(names)} public theorems: {', '.join(sorted(observed))}", flush=True)


def check_mutation(directory, runner, module, theorem, old, new, label):
    source = (ROOT / "NoReaction" / (module + ".lean")).read_text()
    start = source.index("theorem " + theorem + " ")
    proof = source.index(":= by", start)
    signature = source[start:proof]
    if signature.count(old) != 1:
        raise RuntimeError(f"Ambiguous mutation in {theorem}")
    mutant = source[:start] + signature.replace(old, new) + source[proof:]
    path = directory / (module + ".lean")
    path.write_text(mutant)
    code, output = run_lean(path, runner)
    proof_line = mutant[:mutant.index(":= by", start)].count("\n") + 1
    remaining = mutant.splitlines()[proof_line:]
    end_line = proof_line + next((i for i, line in enumerate(remaining) if line and
                                   not line.startswith((" ", "\t"))), len(remaining))
    errors = re.findall(r":(\d+):\d+: error(?:\([^)]*\))?: ([^\n]*)", output)
    proof_errors = [msg for n, msg in errors if proof_line <= int(n) <= end_line
                    and not any(term in msg.lower() for term in
                                ("unused", "timeout", "heartbeat", "unexpected", "unknown identifier"))]
    if code != 1 or not proof_errors:
        raise RuntimeError(f"{label}: expected a proof error in {theorem}, exit={code}\n{output}")
    return f"rejected {label} ({module}.{theorem})"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--runner", default="")
    ap.add_argument("--jobs", type=int, default=1, help="concurrent Lean processes")
    args = ap.parse_args()
    if args.jobs < 1:
        ap.error("--jobs must be positive")
    runner = shlex.split(args.runner)
    with tempfile.TemporaryDirectory(prefix="mutations_", dir=ROOT) as temp:
        directory = Path(temp)
        check_axioms(directory, runner)
        def check(case):
            number, mutation = case
            scratch = directory / f"case{number}"
            scratch.mkdir()
            return check_mutation(scratch, runner, *mutation)

        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            for result in pool.map(check, enumerate(MUTATIONS)):
                print(result, flush=True)


if __name__ == "__main__":
    main()
