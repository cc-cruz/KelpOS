"""Rewrite the SBC LTER Landsat kelp file as a compressed, lossless copy.

The published file stores every 2-D variable as uncompressed int32 (2.4 GB). All values fit in int16, so this
writes the same numbers as int16 with zlib compression, chunked so one stretch of coast can be read on its own.
Nothing is dropped or rounded; verify_kelp.py checks the copy against the source value for value.

usage: compact_kelp.py SOURCE.nc OUT.nc
"""
import sys
import numpy as np
import netCDF4 as nc

src = nc.Dataset(sys.argv[1])
src.set_auto_maskandscale(False)
out = nc.Dataset(sys.argv[2], "w", format="NETCDF4")
out.setncatts({k: src.getncattr(k) for k in src.ncattrs()})
out.setncattr("history", "Lossless int16 + zlib rewrite of LandsatKelpBiomass_2026_Q3_withmetadata.nc (knb-lter-sbc.74.35) by scripts/compact_kelp.py")
for name, dim in src.dimensions.items():
    out.createDimension(name, len(dim))

for name, v in src.variables.items():
    data = v[:]
    attrs = {k: v.getncattr(k) for k in v.ncattrs() if k != "_FillValue"}
    fill = v.getncattr("_FillValue") if "_FillValue" in v.ncattrs() else None
    if v.ndim == 2:
        lo, hi = int(data.min()), int(data.max())
        dtype = np.int16 if -32768 <= lo and hi <= 32767 else v.dtype
        w = out.createVariable(name, dtype, v.dimensions, zlib=True, complevel=5, shuffle=True,
                               chunksizes=(len(src.dimensions["time"]), 4096),
                               fill_value=None if fill is None else dtype(fill))
        w.set_auto_maskandscale(False)
        w.setncatts(attrs)
        w[:] = data.astype(dtype)
        print(f"{name}: {v.dtype} -> {np.dtype(dtype).name}  min {lo}  max {hi}", flush=True)
    else:
        w = out.createVariable(name, v.dtype, v.dimensions, zlib=True, complevel=5, fill_value=fill)
        w.set_auto_maskandscale(False)
        w.setncatts(attrs)
        w[:] = data
    del data
out.close()
src.close()
