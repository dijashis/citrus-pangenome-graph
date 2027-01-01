"""Run another figure script with the fonts of the folder fonts/ (Liberation Sans, same metrics as Arial),
and save a vector PDF next to every PNG that it writes (text stays text, not outlines).
Usage: python3 with_fonts.py script.py [arguments of script.py]"""
import glob
import os
import runpy
import sys

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
from matplotlib.figure import Figure

here = os.path.dirname(os.path.abspath(__file__))
for f in sorted(glob.glob(os.path.join(here, "fonts", "*.ttf"))):
    font_manager.fontManager.addfont(f)
_savefig = Figure.savefig


def savefig(self, fname, *args, **kwargs):
    _savefig(self, fname, *args, **kwargs)
    if str(fname).endswith(".png"):
        matplotlib.rcParams["pdf.fonttype"] = 42  # embedded TrueType, editable
        _savefig(self, str(fname)[:-4] + ".pdf", *args, **kwargs)


Figure.savefig = savefig
script = sys.argv[1]
sys.argv = sys.argv[1:]
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name="__main__")
