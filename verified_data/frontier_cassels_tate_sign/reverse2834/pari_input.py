"""Print exact PARI/GP definitions for the reduced norm equation."""
import json
from pathlib import Path

def definitions():
    d=json.loads((Path(__file__).resolve().parent/"small.json").read_text())
    return (f"base=Polrev({d['polynomial']},y);\n"
            f"relative=Polrev({d['relative_norm_polynomial']},x);\n"
            f"target=Mod(Polrev({d['numerator_polynomial']},y),base)/"
            f"({d['scalar_denominator']}*Mod(deriv(base,y),base));\n")

if __name__=="__main__":
    print(definitions(),end="")
