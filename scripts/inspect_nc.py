"""Print the structure of a NetCDF file: dimensions, variables, types, storage and attributes."""
import sys
import netCDF4 as nc

ds = nc.Dataset(sys.argv[1])
print("format", ds.data_model)
print("global attrs:")
for k in ds.ncattrs():
    print("  ", k, "=", str(ds.getncattr(k))[:300])
print("dims:", {k: len(v) for k, v in ds.dimensions.items()})
print("groups:", list(ds.groups))
for name, v in ds.variables.items():
    f = v.filters() or {}
    print(f"- {name} {v.dtype} {v.dimensions} {v.shape} chunks={v.chunking()} zlib={f.get('zlib')} lvl={f.get('complevel')}")
    for k in v.ncattrs():
        print("     ", k, "=", str(v.getncattr(k))[:200])
