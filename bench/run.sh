#!/bin/zsh
# Usage: bench/run.sh <R library path (with jaba and libjaba)> <output tsv> [case ...]
# One Rscript per case, run one after another (not in parallel, so that they do not affect each other's time)
lib=$1; out=$2; shift 2
pkg=${0:A:h:h}
(( $# == 0 )) && set -- load ecm_2pl gibbs_2pl ecm_pcm ecm_gpcm ecm_grm ecm_nrm ecm_tppcm cml_rasch bcml_pcm
cases=($@)
echo "case\tsec\tr_heap_mb\tn\tobjective\tmax_rss_mb" > $out
for c in $cases; do
  line=$( { /usr/bin/time -l env R_LIBS=$lib Rscript $pkg/bench/bench.R $c $pkg 2>$out.err.$c; } 2>&1 )
  rss=$(grep "maximum resident set size" $out.err.$c | awk '{printf "%.1f", $1 / 1048576}')
  row=$(echo "$line" | grep "^$c")
  echo "$row\t$rss" >> $out
  echo "$row\t$rss"
done
