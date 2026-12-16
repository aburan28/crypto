"""Public incidence fixtures shared with G19 and G20."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'g20'))
from panel20 import Curve, Pool, hashed, rank, run
from families import controls, factor, threshold, weights
from weighted import key, netrank


def mask(row):
    return sum(1 << j for j,x in enumerate(row) if x)


def overlap(rows):
    ms = list(map(mask,rows))
    return sum((a&b).bit_count()**2 for i,a in enumerate(ms) for j,b in enumerate(ms) if i!=j)
