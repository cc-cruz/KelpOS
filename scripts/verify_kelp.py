"""Check a compacted kelp file against its source, value for value, and print what each variable holds.

usage: verify_kelp.py SOURCE.nc COMPACT.nc
"""
import sys
import numpy as np
import netCDF4 as nc

a = nc.Dataset(sys.argv[1]); a.set_auto_maskandscale(False)
b = nc.Dataset(sys.argv[2]); b.set_auto_maskandscale(False)
assert list(a.variables) == list(b.variables), "variable lists differ"
ok = True
for name in a.variables:
    x, y = a.variables[name][:], b.variables[name][:]
    # One station in the source has no coordinates (NaN), so floats are compared with NaN equal to NaN.
    same = x.shape == y.shape and bool(np.array_equal(x, y, equal_nan=x.dtype.kind == "f"))
    ok &= same
    if x.ndim == 2:
        print(f"{name}: identical={same}  missing(-1) {np.mean(x == -1):.1%}  zero {np.mean(x == 0):.1%}  positive {np.mean(x > 0):.1%}")
    else:
        print(f"{name}: identical={same}")
    del x, y
print("ALL IDENTICAL" if ok else "MISMATCH")
