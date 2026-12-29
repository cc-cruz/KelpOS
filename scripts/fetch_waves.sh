#!/bin/sh
# Fetch daily maximum significant wave height for the buoys named in plans/storm_test.md, from NOAA's buoy archive on the
# CoastWatch ERDDAP server. One CSV per buoy (station, time of the day's highest reading, WVHT in metres). Files already
# on disk are skipped, so a broken run can be repeated.
#
# usage: fetch_waves.sh OUT_DIR
set -eu
out=$1; mkdir -p "$out"
base=https://coastwatch.pfeg.noaa.gov/erddap/tabledap/cwwcNDBCMet.csv
for s in 46087 46041 46029 46089 46050 46015 46027 46022 46014 46013 46026 46012 46042 46028 46011 46023 46054 46053 46025 46069 46086 46047; do
  f=$out/buoy_${s}_daily_max.csv
  [ -s "$f" ] && continue
  curl -sS -g --fail --max-time 300 -o "$f.part" "$base?station,time,WVHT&station=%22$s%22&time%3E=1984-07-01&WVHT%3E0&orderByMax(%22station,time/1day,WVHT%22)"
  mv "$f.part" "$f"; echo "$s $(wc -c < "$f") bytes"
done
