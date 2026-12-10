# Build the quicklook batch for the NASA Exoplanet Archive targets (precession search).
# Uses ql_window.py so the fit window is 6 x T14 (half-window 3.0) instead of the default 3 x T14,
# to avoid overfitting. Run with PRECESSION_HALF_WINDOW=3.0 and PYTHONPATH set to a frozen quicklook copy.
fpout="precession_nexsci.batch"
frac=0.05
wrapper=~/github/research/project/tql-gallery/gallery/precession/ql_window.py

awk -F, -v f="$frac" -v w="$wrapper" '{
    name=$2; gsub(/[^A-Za-z0-9-]/, "_", name)
    printf "python %s run --name \"TIC%s\" --sector all --exptime 120 --period-limits %.5f %.5f --precession-search --verbose --save --overwrite 2>&1 | tee %s.log\n", w, $1, $3*(1-f), $3*(1+f), name
}' targets.csv > "$fpout"
echo "Saved: $fpout"
