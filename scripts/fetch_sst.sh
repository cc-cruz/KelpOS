#!/bin/bash
# NOAA OISST v2.1 daily sea surface temperature for the whole kelp range of the dataset
# (26.625-48.875N, 125.625-113.875W), one file per year, from NOAA PSL's THREDDS subset service.
# (The CoastWatch ERDDAP aggregation ncdcOisst21Agg_LonPM180 was tried first and has gaps, mostly 1992-1998.)
# usage: fetch_sst.sh OUT_DIR
out="$1"; mkdir -p "$out"
for y in $(seq 1984 2026); do
  f="$out/oisst_$y.nc"
  [ -s "$f" ] && continue
  url="https://psl.noaa.gov/thredds/ncss/grid/Datasets/noaa.oisst.v2.highres/sst.day.mean.$y.nc?var=sst&north=48.875&south=26.625&west=234.375&east=246.125&horizStride=1&time_start=$y-01-01T00:00:00Z&time_end=$y-12-31T23:59:59Z&accept=netcdf4"
  for try in 1 2 3; do
    curl -sS -f -m 300 -o "$f.part" "$url" && mv "$f.part" "$f" && break
    rm -f "$f.part"; sleep 10
  done
  [ -s "$f" ] && echo "ok $y $(stat -f%z "$f")" || echo "FAILED $y"
done
echo finished
