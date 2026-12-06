"""Regenerate the auxiliary tables of directed balls from the rational test."""
import argparse
import json
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src/analytic"))
from analytic import BOUNDARY_CERTIFICATES
from strip_certificate import ORDINATE_CERTIFICATES
from final_bound import verify

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--output",type=Path,help="write the freshly computed interval tables")
args=parser.parse_args()
cap,counts,tail,finite,error,log_cap,nb=verify(ROOT/"certificates/analytic_residue/weights.json",True)
result={"precision_note":"Values are printed as enclosing Arb balls; proofs use full internal precision.",
        "ordinate_cells":ORDINATE_CERTIFICATES,"kernel_edges":BOUNDARY_CERTIFICATES,
        "finite_boundary_evaluations":nb,"frobenius_counts":counts,"components":{
        "finite":str(finite),"tail":str(tail),"remaining_error":str(error),
        "log_residue_upper_bound":str(log_cap),"residue_upper_bound":str(cap)}}
if not (len(ORDINATE_CERTIFICATES)==29 and len(BOUNDARY_CERTIFICATES)==5 and nb==23):
    raise ArithmeticError("incomplete boundary domains")
if args.output:
    args.output.write_text(json.dumps(result,indent=2)+"\n")
else:
    saved=json.loads((ROOT/"certificates/analytic_residue/intervals.json").read_text())
    if saved != result:
        raise ArithmeticError("saved interval witness differs from the regenerated table")
    print("All saved ordinate cells, kernel edges and bound components agree.")
