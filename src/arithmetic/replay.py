"""Replay field, local descent, relation-lattice and regulator certificates."""
from array import array
import gc
import json
import os
from pathlib import Path
import subprocess
from flint import arb, ctx
import compact
import finite
import half_dependency
import half_subgroup
import hecke
import ordinary_generators
import signed
import unit

ROOT = Path(__file__).resolve().parents[2]


def run(claim):
    gp = subprocess.run([os.environ.get("GP", "gp"), "-fq", "-s", "128M",
                         "src/arithmetic/verify_field.gp"], cwd=ROOT, text=True,
                        stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    finite.need(gp.returncode == 0 and not gp.stderr.strip() and
                "rank-18 half-ideal Artin matrix" in gp.stdout, "PARI field or local descent check")
    print(gp.stdout.strip(), flush=True)
    finite.need(ordinary_generators.verify() == (1082, 6988), "ordinary elimination")
    labels = compact.verify()
    finite.need(len(labels) == claim["certified_prime_ideals"], "distinct admitted ideals")
    norms = array("I", (key >> compact.SHIFT for key in labels))
    del labels
    gc.collect()
    # The positive endpoint and interval minima are independent of the comparison scale selector.
    best, _ = hecke.prove(norms)
    _, power, endpoint, minimum, cells = best
    finite.need(2**power == claim["scale"] and cells == claim["positive_grid_cells"] and
                str(endpoint) == claim["endpoint_numerator"] and
                str(minimum) == claim["minimum_numerator"], "Hecke mesh and endpoint")
    lower = arb(endpoint) / (hecke.FIX * (2**power - 1))
    size = signed.verify()
    finite.need(size == 2**20 and claim["ordinary_subgroup_type"] == [2]*18+[4], "ordinary subgroup")
    floor = int(claim["unit_log_floor"])
    finite.need((arb(floor)+1)*size/lower < 12076, "all possible regulator index factors covered")
    regulator = unit.verify(12075)
    finite.need(floor < regulator and regulator < floor+1, "fundamental regulator")
    dependency, sign = half_dependency.verify()
    finite.need(dependency == claim["half_ideal_dependency"] and sign == 1, "exact square identity")
    row = json.loads((finite.DATA/"character_certificate.json").read_text())["dyadic_obstruction"]
    finite.need(sum(row[i-1] for i in dependency)%2 == 1, "ramified positive unit")
    half_subgroup.verify()
    ctx.prec = 192
    quantum = 2*arb.pi()*size*regulator/arb(hecke.D).sqrt()
    finite.need(quantum > arb(claim["quantum_lower"]), "class-number quantum")
    print("Certified ordinary subgroup, unit saturation, all half ideals and k0 =", quantum, flush=True)
    return quantum
