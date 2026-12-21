#!/bin/bash
# Fetch today's catalogues into a new directory. The snapshots of 21 December 2026 are in inputs/.
# Usage: tools/fetch_inputs.sh NEW_DIR EUMEMIC_DIR   (from dr4-ephemeris-lock/)
set -eu
D=$1; mkdir -p "$D/tap"
U=https://exoplanetarchive.ipac.caltech.edu/TAP/sync
get() { curl -sSf -m 200 -G "$U" --data-urlencode "query=$1" --data-urlencode format=csv -o "$2"; }
get "select * from toi" "$D/toi.csv"
get "select pl_name,hostname,tic_id,gaia_dr3_id,gaia_dr2_id,discoverymethod,disc_year,rv_flag,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_tranmid_systemref,pl_rvamp,pl_rvamperr1,pl_bmassj,pl_bmassprov,pl_radj,pl_orbeccen,st_mass,st_rad,st_teff,sy_gaiamag,ra,dec,pl_controv_flag from pscomppars where tran_flag=1" "$D/pscp.csv"
get "select pl_name,tic_id,gaia_dr3_id,pl_orbper,pl_orbpererr1,pl_tranmid,pl_tranmiderr1,pl_rvamp,pl_rvamperr1,pl_orbeccen,default_flag,pl_refname,soltype from ps where tran_flag=1" "$D/ps.csv"
curl -sSfL -m 200 "https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv" -o "$D/exofop.csv"
python3 tools/tic.py "$D" "$2"
python3 tools/votable.py "$D"
python3 tools/tap.py queries/dr2_to_dr4.adql "$D/tap/x2.csv" dr2="$D/tap/dr2.vot"
python3 tools/tap.py queries/dr3_to_dr4.adql "$D/tap/x3.csv" dr3="$D/tap/dr3.vot"
