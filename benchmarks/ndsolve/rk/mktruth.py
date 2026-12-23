"""Write truth.m (the end-point truth of every problem, 17 digits) for the
Mathilda and reference scripts."""
import os, sys
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from problems import PROBLEMS, truth
HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "truth.m"), "w") as f:
    for name in PROBLEMS:
        try: v = truth(name)
        except KeyError: continue
        f.write('truth["%s"] = {%s};\n' % (name, ", ".join(("%.17e" % x).replace("e", "*^") for x in v)))
print("ok")
