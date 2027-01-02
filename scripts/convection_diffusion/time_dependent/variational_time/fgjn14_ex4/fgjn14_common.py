"""Shared settings of the FGJN14 Example 4 study (ParMooN example 15): the rotating three bodies of
de Frutos, Garcia-Archilla, John, Novo, CMAME 273 (2014), clockwise b = (y - 1/2, 1/2 - x), constant
angular speed 1, T = 2 pi (one revolution), eps = 1e-6.

Importing this module makes the plotting modules of the parent folder (written for example 20,
counterclockwise with the variable speed s(t)) use the exact solution of this example: the bodies
are rotated by the angle -t.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PARENT = os.path.dirname(HERE)
sys.path.insert(0, PARENT)

import ex20_solution_plots as S      # noqa: E402

T = 2 * math.pi
TIMES = [0.0, math.pi / 2, math.pi, 3 * math.pi / 2, T]      # times of the VTK files (Fig. 8 of FGJN14)
NAME = {"dg1": "dG(1)", "dg2": "dG(2)", "cgp2": "cGP(2)", "cgp3": "cGP(3)"}
EXAMPLE = "FGJN14 Example 4"


def theta(t):
    """rotation angle of the clockwise flow at time t (counterclockwise positive)"""
    return -float(t)


def revolutions(t):
    return float(t) / (2 * math.pi)


S.theta = theta          # S.exact and S.cuts look the name up at call time


def patch(module, name="theta", value=theta):
    """for modules that imported theta by name"""
    setattr(module, name, value)
    return module
