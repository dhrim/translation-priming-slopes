# Choose the orderNorm transformation (sourced by run_all.sh and quick_check.sh; needs REPO).
# data/orderNorm_original.rds is used if present; otherwise a substitute is fitted to public RTs.
if [ -z "${ORDERNORM:-}" ]; then
  if [ -f "$REPO/data/orderNorm_original.rds" ]; then
    ORDERNORM=$REPO/data/orderNorm_original.rds
  else
    ORDERNORM=$REPO/data/orderNorm_substitute.rds
    [ -f "$ORDERNORM" ] || Rscript "$REPO/src/substitute_ordernorm.R" "$REPO/data/co2021/ldtset.csv" "$ORDERNORM"
    echo "NOTE: using the SUBSTITUTE transformation fitted to public data."
    echo "      T1 and T2 are not affected; slopes (T3 and the L1-L2 slope) are approximate. See README.md."
  fi
fi
export ORDERNORM; echo "transformation: $ORDERNORM"
